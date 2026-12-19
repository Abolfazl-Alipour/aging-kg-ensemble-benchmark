#!/usr/bin/env python
"""gwas_loci_build: PD/AD GWAS loci from the GWAS Catalog bulk TSVs.

Port of the original m2c_gwas_loci_build.py. Input is the EBI GWAS Catalog
ontology-annotated bulk associations, year-split parts:
  https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-associations_ontology-annotated-split.zip
Download + unzip with --download (into --tsv-dir), or unzip manually so the
parts gwas-catalog-download-associations-alt.{pre2023,2023,2024,2025,2026}.tsv
sit in --tsv-dir (default <downloads>/gwas). Output:
<work>/temporal/gwas/gwas_loci_mondo__{0005180,0004975}.json with per-gene
first-reported years (gene_first_year_all / gene_first_year_direct) used by
the temporal completion analyses, plus chr/pos-grouped loci.

Gene resolution: SNP_GENE_IDS / UPSTREAM_GENE_ID / DOWNSTREAM_GENE_ID are
already Ensembl. MAPPED_GENE / REPORTED GENE(S) symbols need a symbol map:
pass --symbol-map (JSON {symbol: ENSG...} or TSV symbol<TAB>ENSG) or
--ot-raw-dir containing raw_mondo__*.jsonl Open Targets pulls. Without a
symbol map those symbols are recorded as unresolved and the first-year sets
can differ from the shipped artifacts/gwas/ files; a warning is printed.

Usage:
  python3 code/temporal_completion/gwas_loci_build.py --work work --downloads downloads --download
  python3 code/temporal_completion/gwas_loci_build.py --tsv-dir downloads/gwas --out-dir work/temporal/gwas
"""
import argparse
import csv
import os
import json
import re
import time
from collections import defaultdict
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
BULK_URL = ("https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/"
            "gwas-catalog-associations_ontology-annotated-split.zip")

UNITS = {"mondo__0005180": "MONDO_0005180", "mondo__0004975": "MONDO_0004975"}
PARTS = ["pre2023", "2023", "2024", "2025", "2026"]
P_GWAS = 5e-8
LOCUS_WINDOW = 500_000  # same-chr associations within +/-500kb merge


def utcnow_iso() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def load_symbol_map(symbol_map=None, ot_raw_dir=None) -> dict:
    sym2ens = {}
    if symbol_map:
        text = Path(symbol_map).read_text(encoding="utf-8")
        if text.lstrip().startswith("{"):
            for sym, ens in json.loads(text).items():
                sym2ens[sym] = ens if ens.startswith("ENSG") else "ENSG" + ens
        else:
            for line in text.splitlines():
                parts = line.split("\t")
                if len(parts) >= 2:
                    ens = parts[1].strip().removeprefix("ensembl:")
                    sym2ens[parts[0].strip()] = ens if ens.startswith("ENSG") else "ENSG" + ens
        return sym2ens
    if not ot_raw_dir:
        return sym2ens
    for unit in UNITS:
        path = Path(ot_raw_dir) / f"raw_{unit}.jsonl"
        if not path.is_file():
            continue
        with path.open(encoding="utf-8") as f:
            for line in f:
                row = json.loads(line)
                tgt = row.get("target") or {}
                s, i = tgt.get("approvedSymbol"), tgt.get("id")
                if s and i:
                    if not i.startswith("ENSG"):
                        i = "ENSG" + i
                    sym2ens.setdefault(s, i)
    return sym2ens


def split_genes(cell: str) -> list:
    if not cell:
        return []
    parts = re.split(r"[;,]| - | x | / ", cell)
    return [p.strip() for p in parts if p.strip() and p.strip() not in {"NR", "NA", "-"}]


def parse_pval(cell: str):
    try:
        return float(cell)
    except (TypeError, ValueError):
        return None


def parse_year(cell: str):
    m = re.match(r"(\d{4})-\d{2}-\d{2}", (cell or "").strip())
    return int(m.group(1)) if m else None


def download_bulk(tsv_dir: Path) -> None:
    import urllib.request
    import zipfile
    tsv_dir.mkdir(parents=True, exist_ok=True)
    zip_path = tsv_dir / "gwas-catalog-associations_ontology-annotated-split.zip"
    if not zip_path.is_file():
        print(f"downloading {BULK_URL} -> {zip_path}", flush=True)
        urllib.request.urlretrieve(BULK_URL, zip_path)
    with zipfile.ZipFile(zip_path) as zf:
        for name in zf.namelist():
            if name.endswith(".tsv"):
                dest = tsv_dir / Path(name).name
                if not dest.is_file():
                    dest.write_bytes(zf.read(name))
                    print(f"extracted {dest}", flush=True)

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path,
                    default=Path(os.environ.get("BENCH_WORK", REPO_ROOT / "work")))
    ap.add_argument("--downloads", type=Path,
                    default=Path(os.environ.get("BENCH_DOWNLOADS", REPO_ROOT / "downloads")))
    ap.add_argument("--tsv-dir", type=Path, default=None,
                    help="default <downloads>/gwas")
    ap.add_argument("--out-dir", type=Path, default=None,
                    help="default <work>/temporal/gwas")
    ap.add_argument("--symbol-map", type=Path, default=None)
    ap.add_argument("--ot-raw-dir", type=Path, default=None)
    ap.add_argument("--pinned", type=Path,
                    default=REPO_ROOT / "artifacts" / "pinned_genes_17448.txt")
    ap.add_argument("--download", action="store_true",
                    help=f"download + unzip the EBI bulk file ({BULK_URL}) into --tsv-dir first")
    ap.add_argument("--p-thresh", type=float, default=P_GWAS)
    args = ap.parse_args()
    args.tsv_dir = args.tsv_dir or args.downloads / "gwas"
    args.out_dir = args.out_dir or args.work / "temporal" / "gwas"
    if args.download:
        download_bulk(args.tsv_dir)
    present = [part for part in PARTS
               if (args.tsv_dir / f"gwas-catalog-download-associations-alt.{part}.tsv").is_file()]
    if not present:
        raise FileNotFoundError(
            f"no GWAS Catalog bulk TSV parts in {args.tsv_dir}. Download "
            f"{BULK_URL} and unzip there, or rerun with --download.")

    sym2ens = load_symbol_map(args.symbol_map, args.ot_raw_dir)
    print(f"symbol map: {len(sym2ens)} symbols", flush=True)
    if not sym2ens:
        print("WARNING: no symbol map (--symbol-map/--ot-raw-dir); MAPPED_GENE "
              "and REPORTED GENE(S) symbols will be unresolved, so first-year "
              "gene sets can differ from the shipped artifacts/gwas/ files.",
              flush=True)
    pinned = set(args.pinned.read_text(encoding="utf-8").strip().split())
    assert len(pinned) == 17448

    rows_by_unit = defaultdict(list)
    for part in PARTS:
        path = args.tsv_dir / f"gwas-catalog-download-associations-alt.{part}.tsv"
        if not path.exists():
            print(f"missing part {part}, skipping", flush=True)
            continue
        with path.open(encoding="utf-8", newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                uri = row.get("MAPPED_TRAIT_URI") or ""
                for unit, mondo in UNITS.items():
                    if mondo in uri:
                        rows_by_unit[unit].append((part, row))

    for unit, rows in rows_by_unit.items():
        print(f"{unit}: {len(rows)} trait rows", flush=True)
        assocs = []
        unresolved = defaultdict(int)
        for part, row in rows:
            pval = parse_pval((row.get("P-VALUE") or "").strip())
            year_pub = parse_year(row.get("DATE"))
            year_added = parse_year(row.get("DATE ADDED TO CATALOG"))
            year = year_pub or year_added
            try:
                pos = int((row.get("CHR_POS") or "").strip())
            except ValueError:
                pos = None
            genes = {}  # ensembl token -> role set
            for cell in split_genes(row.get("SNP_GENE_IDS") or ""):
                tok = cell if cell.startswith("ENSG") else None
                if tok:
                    genes.setdefault("ensembl:" + tok, set()).add("snp_gene")
            for role, col in (("upstream", "UPSTREAM_GENE_ID"),
                              ("downstream", "DOWNSTREAM_GENE_ID")):
                for cell in split_genes(row.get(col) or ""):
                    if cell.startswith("ENSG"):
                        genes.setdefault("ensembl:" + cell, set()).add(role)
            try:
                up_d = int((row.get("UPSTREAM_GENE_DISTANCE") or "").strip())
            except ValueError:
                up_d = None
            try:
                dn_d = int((row.get("DOWNSTREAM_GENE_DISTANCE") or "").strip())
            except ValueError:
                dn_d = None
            sym_genes = []
            for sym in split_genes(row.get("MAPPED_GENE") or ""):
                if sym in sym2ens:
                    genes.setdefault("ensembl:" + sym2ens[sym], set()).add("mapped")
                    sym_genes.append(sym)
                else:
                    unresolved[sym] += 1
            rep_genes = []
            for sym in split_genes(row.get("REPORTED GENE(S)") or ""):
                base = re.sub(r"\s*[\(\[].*$", "", sym).strip()
                if base in sym2ens:
                    genes.setdefault("ensembl:" + sym2ens[base], set()).add("reported")
                    rep_genes.append(base)
                else:
                    unresolved[sym] += 1
            trait_uris = [u.strip() for u in (row.get("MAPPED_TRAIT_URI") or "").split(",")
                          if u.strip()]
            unit_uri = "http://purl.obolibrary.org/obo/" + UNITS[unit]
            assocs.append({
                "part": part, "pvalue": pval,
                "trait_uris": trait_uris,
                "direct_trait": trait_uris == [unit_uri],
                "genomewide": pval is not None and pval <= args.p_thresh,
                "year_pub": year_pub, "year_added": year_added, "year": year,
                "chr": (row.get("CHR_ID") or "").strip(), "pos": pos,
                "snps": (row.get("SNPS") or "").strip(),
                "pubmed": (row.get("PUBMEDID") or "").strip(),
                "study_acc": (row.get("STUDY ACCESSION") or "").strip(),
                "mapped_symbols": sym_genes, "reported_symbols": rep_genes,
                "upstream_id": (row.get("UPSTREAM_GENE_ID") or "").strip(),
                "upstream_dist": up_d,
                "downstream_id": (row.get("DOWNSTREAM_GENE_ID") or "").strip(),
                "downstream_dist": dn_d,
                "intergenic": (row.get("INTERGENIC") or "").strip(),
                "genes": {g: sorted(r) for g, r in genes.items()},
            })

        # Locus grouping: same chr, positions chained within +/-500kb.
        gw = [a for a in assocs if a["genomewide"] and a["pos"] is not None]
        gw.sort(key=lambda a: (a["chr"], a["pos"]))
        loci = []
        for a in gw:
            placed = False
            for loc in loci:
                if loc["chr"] == a["chr"] and abs(loc["pos_max"] - a["pos"]) <= LOCUS_WINDOW \
                        and a["pos"] >= loc["pos_min"] - LOCUS_WINDOW:
                    loc["members"].append(a)
                    loc["pos_min"] = min(loc["pos_min"], a["pos"])
                    loc["pos_max"] = max(loc["pos_max"], a["pos"])
                    placed = True
                    break
            if not placed:
                loci.append({"chr": a["chr"], "pos_min": a["pos"],
                             "pos_max": a["pos"], "members": [a]})
        for i, loc in enumerate(loci):
            genes = defaultdict(set)
            years = []
            pmin = None
            for a in loc["members"]:
                for g, roles in a["genes"].items():
                    genes[g].update(roles)
                if a["year"]:
                    years.append(a["year"])
                if a["pvalue"] is not None:
                    pmin = a["pvalue"] if pmin is None else min(pmin, a["pvalue"])
            loc["id"] = f"{unit}_locus{i:03d}"
            loc["n_assoc"] = len(loc["members"])
            loc["genes"] = {g: sorted(r) for g, r in genes.items()}
            loc["genes_pinned"] = sorted(g for g in genes if g in pinned)
            loc["year_min"] = min(years) if years else None
            loc["year_max"] = max(years) if years else None
            loc["p_min"] = pmin
            for a in loc["members"]:
                a["genes"] = {g: sorted(r) for g, r in a["genes"].items()}

        # Temporal gene sets: first-reported year per mapped/reported/snp gene,
        # twice — direct-trait rows only (sole MONDO id in MAPPED_TRAIT_URI) and
        # all rows (incl. proxy/biomarker traits). Each assoc records its trait set.
        first_year_direct = {}
        first_year_all = {}
        for a in assocs:
            if a["year"] is None or not a["genomewide"]:
                continue
            for g in a["genes"]:
                if g not in pinned:
                    continue
                if g not in first_year_all or a["year"] < first_year_all[g]:
                    first_year_all[g] = a["year"]
                if a["direct_trait"] and (g not in first_year_direct
                                          or a["year"] < first_year_direct[g]):
                    first_year_direct[g] = a["year"]

        out = {"unit": unit, "generated_at": utcnow_iso(),
               "source": "EBI GWAS Catalog bulk " + BULK_URL,
               "p_thresh": args.p_thresh, "locus_window": LOCUS_WINDOW,
               "n_trait_rows": len(rows),
               "n_genomewide": sum(1 for a in assocs if a["genomewide"]),
               "n_loci": len(loci),
               "n_unresolved_symbols": len(unresolved),
               "unresolved_top": sorted(unresolved.items(), key=lambda kv: -kv[1])[:20],
               "gene_first_year_direct": first_year_direct,
               "gene_first_year_all": first_year_all,
               "loci": loci}
        args.out_dir.mkdir(parents=True, exist_ok=True)
        opath = args.out_dir / f"gwas_loci_{unit}.json"
        opath.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n",
                         encoding="utf-8")
        n_pinned_genes = len(first_year_all)
        print(f"{unit}: {len(loci)} loci, {n_pinned_genes} pinned genes with years, "
              f"unresolved symbols {len(unresolved)}, wrote {opath}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
