#!/usr/bin/env python3
"""Build the donor-arm input cache locally from work/exports + baselines.

Replaces the original remote-streaming version: every input is a local file
in the contract layout:
  <work>/exports/<unit>_keep_disphe/{train1,train2,valid,test}.txt
  <work>/exports/<unit>_keep_disphe/{strip_list.json,entity_names.txt}
  <work>/outputs/baselines/<unit>_keep_disphe.{npz,json}
    (fallback: shipped artifacts/baselines/, recorded in the manifest)
Cache layout (what donor_audit.py reads), default <work>/outputs/donor/cache:
  cache/<unit>_keep_disphe/{train2,valid,test}.txt, strip_list.json,
  baseline.{npz,json}, phenotype_present.tsv, donor_names.tsv
plus cache/fetch_manifest.json with per-file sha256 and source paths.
"""
import argparse
import hashlib
import json
import os
import shutil
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
UNITS = [
    "mondo:0010196", "mondo:0008310", "mondo:0011913", "mondo:0012853",
    "mondo:0014157", "mondo:0957576", "mondo:0008199", "mondo:0007669",
    "mondo:0010785", "mondo:0012192", "mondo:0012522", "mondo:0100164",
    "mondo:0100165",
]


def record(dest: Path, source: str, cache: Path) -> dict:
    data = dest.read_bytes()
    return {"path": str(dest.relative_to(cache)), "bytes": len(data),
            "sha256": hashlib.sha256(data).hexdigest(), "source": source}


def build_cache(work: Path, cache: Path, units=UNITS) -> dict:
    exports = work / "exports"
    baselines = work / "outputs" / "baselines"
    shipped_baselines = REPO_ROOT / "artifacts" / "baselines"
    manifest = {"built_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                "work": str(work), "files": []}
    for unit in units:
        export = unit.replace(":", "__") + "_keep_disphe"
        exp = exports / export
        if not exp.is_dir():
            raise FileNotFoundError(
                f"export dir missing: {exp}; run the exports stage "
                "(code/exports/build_exports.py --downloads downloads "
                f"--work {work}) first")
        out = cache / export
        out.mkdir(parents=True, exist_ok=True)
        for fn in ("train2.txt", "valid.txt", "test.txt", "strip_list.json"):
            src = exp / fn
            if not src.is_file():
                raise FileNotFoundError(f"missing export file {src}")
            shutil.copyfile(src, out / fn)
            info = record(out / fn, str(src), cache)
            info["unit"] = unit
            manifest["files"].append(info)
        for ext, dest_name in (("npz", "baseline.npz"), ("json", "baseline.json")):
            src = baselines / f"{export}.{ext}"
            source_note = str(src)
            if not src.is_file():
                src = shipped_baselines / f"{export}.{ext}"
                source_note = f"{src} (shipped artifacts/baselines fallback)"
            if not src.is_file():
                raise FileNotFoundError(
                    f"baseline {export}.{ext} not found in {baselines} or "
                    f"{shipped_baselines}; run the baselines stage first")
            shutil.copyfile(src, out / dest_name)
            info = record(out / dest_name, source_note, cache)
            info["unit"] = unit
            manifest["files"].append(info)
        # Deployable similarity uses only PHENOTYPE_PRESENT rows of train1.
        train1 = exp / "train1.txt"
        if not train1.is_file():
            raise FileNotFoundError(f"missing export file {train1}")
        with open(train1, encoding="utf-8") as fh, \
                open(out / "phenotype_present.tsv", "w", encoding="utf-8") as dst:
            for line in fh:
                if "\tPHENOTYPE_PRESENT\t" in line:
                    dst.write(line)
        info = record(out / "phenotype_present.tsv",
                      f"{train1} PHENOTYPE_PRESENT rows", cache)
        info["unit"] = unit
        manifest["files"].append(info)
        # Names for train2 donor sources plus the target, from entity_names.
        donors = set()
        with open(exp / "train2.txt", encoding="utf-8") as fh:
            for line in fh:
                donors.add(line.split("\t", 1)[0])
        donors.add(unit)
        names = exp / "entity_names.txt"
        if not names.is_file():
            raise FileNotFoundError(f"missing export file {names}")
        with open(names, encoding="utf-8") as fh, \
                open(out / "donor_names.tsv", "w", encoding="utf-8") as dst:
            for line in fh:
                if line.split("\t", 1)[0] in donors:
                    dst.write(line)
        info = record(out / "donor_names.tsv", str(names), cache)
        info["unit"] = unit
        manifest["files"].append(info)
        print(unit, "cache built", flush=True)
    cache.mkdir(parents=True, exist_ok=True)
    (cache / "fetch_manifest.json").write_text(
        json.dumps(manifest, indent=1), encoding="utf-8")
    print("files", len(manifest["files"]), "cache", cache)
    return manifest


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", "--work", dest="work", type=Path,
                    default=Path(os.environ.get("BENCH_WORK", REPO_ROOT / "work")),
                    help="work tree holding exports/ and outputs/baselines/")
    ap.add_argument("--out", type=Path, default=None,
                    help="cache dir; default <work>/outputs/donor/cache")
    ap.add_argument("--units", default=None,
                    help="comma-separated subset of the 13 primary units")
    args = ap.parse_args(argv)
    cache = args.out or args.work / "outputs" / "donor" / "cache"
    units = args.units.split(",") if args.units else UNITS
    build_cache(args.work.resolve(), cache.resolve(), units)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
