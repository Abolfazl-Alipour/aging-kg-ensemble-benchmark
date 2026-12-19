#!/usr/bin/env python3
"""Temporal completion pipeline: build missing inputs, then grade.

Contract layout:
  <work>/temporal/completion_exports/<unit>/   mondo__0005180 / mondo:0005180
  <work>/temporal/score_vectors/               BioPathNet score JSONs
  <work>/temporal/gwas/                        GWAS loci JSONs
  <work>/checkpoints/completion_noana/<unit>/epoch_001.pth
  <work>/outputs/temporal_completion_clean/    results.json, results_primary.json

Input resolution, stated honestly at each step:
1. Completion exports: reused if present; else built from the trimmed
   supervision/brg parquet (searched under <work>/trimmed and
   <work>/processed/...). If no parquet, this fails with the searched paths:
   run the exports stage first.
2. BioPathNet scores: reused if present; else generated from the completion
   checkpoints (release v1.0 checkpoints-completion.tar);
   else adapted from the shipped results/temporal_completion_clean/
   scores_*.npz vectors (biopathnet array extracted, ensemble cache copied),
   with provenance recorded. Adapted scores are the released vectors, not a
   regeneration. --require-checkpoints turns the fallback into an error.
3. GWAS loci: reused if present; else built from EBI bulk TSVs in
   <downloads>/gwas when present; else copied from shipped artifacts/gwas/
   with provenance. --require-gwas-build turns the fallback into an error.
Then run_clean.py, regrade_primary.py, recount.py.
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
UNITS = ["mondo:0005180", "mondo:0004975"]
GWAS_BULK_URL = ("https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/"
                 "gwas-catalog-associations_ontology-annotated-split.zip")


def log(msg):
    print(f"[temporal] {msg}", flush=True)


def unit_dir(exports: Path, unit: str):
    for name in dict.fromkeys([unit, unit.replace(":", "__")]):
        cand = exports / name
        if cand.is_dir():
            return cand
    return None


def exports_ready(exports: Path) -> bool:
    have_train1 = False
    for unit in UNITS:
        d = unit_dir(exports, unit)
        if d is None:
            return False
        for fn in ("train2.txt", "valid.txt", "test.txt"):
            if not (d / fn).is_file():
                return False
        have_train1 = have_train1 or (d / "train1.txt").is_file()
    return have_train1  # same background graph; sibling copy is enough


def parquet_candidates(work: Path):
    sup = [work / "trimmed" / "supervision.parquet",
           work / "processed" / "trimmed" / "supervision.parquet",
           work / "processed" / "m2" / "trimmed" / "supervision.parquet",
           work / "processed" / "supervision.parquet"]
    brg = [work / "trimmed" / "brg.parquet",
           work / "processed" / "trimmed" / "brg.parquet",
           work / "processed" / "m2" / "trimmed" / "brg.parquet",
           work / "processed" / "brg.parquet"]
    nodes = [work / "trackd" / "nodes.parquet",
             work / "processed" / "m1" / "trackd" / "nodes.parquet",
             work / "processed" / "nodes.parquet"]
    return sup, brg, nodes


def run(cmd, dry_run=False):
    log(" ".join(str(c) for c in cmd))
    if not dry_run:
        subprocess.run([str(c) for c in cmd], check=True)


def ensure_exports(args, state):
    exports = args.work / "temporal" / "completion_exports"
    if exports_ready(exports) and not args.force_exports:
        state["exports"] = f"reused {exports}"
        log(state["exports"])
        return
    sup, brg, nodes = parquet_candidates(args.work)
    found = [any(c.is_file() for c in group) for group in (sup, brg, nodes)]
    if not all(found):
        searched = [str(c) for group in (sup, brg, nodes) for c in group]
        raise SystemExit(
            "ERROR: completion exports missing and trimmed parquet inputs "
            f"not all present. Searched: {searched}. Run the exports stage "
            "first: python3 code/exports/build_exports.py --downloads "
            f"{args.downloads} --work {args.work}")
    state["exports"] = "built from trimmed parquet"
    run([sys.executable,
         REPO_ROOT / "code/temporal_completion/m2_build_completion_exports.py",
         "--work", args.work, "--downloads", args.downloads], args.dry_run)


def checkpoint_for(work: Path, unit: str):
    base = work / "checkpoints" / "completion_noana"
    for name in dict.fromkeys([unit.replace(":", "__"), unit]):
        cand = base / name / "epoch_001.pth"
        if cand.is_file():
            return cand
    return None


def ensure_scores(args, state):
    score_dir = args.work / "temporal" / "score_vectors"
    out = args.work / "outputs" / "temporal_completion_clean"
    score_dir.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    for unit in UNITS:
        safe = unit.replace(":", "__")
        dest = score_dir / f"{safe}__epoch_001.scores.json"
        if dest.is_file() and not args.force_scores:
            state[f"scores_{safe}"] = f"reused {dest}"
            log(state[f"scores_{safe}"])
            continue
        ckpt = checkpoint_for(args.work, unit)
        if ckpt is not None:
            state[f"scores_{safe}"] = f"generated from checkpoint {ckpt}"
            # Completion scoring loads torch checkpoints: checkpoint env.
            run([os.environ.get("BENCH_CHECKPOINT_PYTHON", sys.executable),
                 REPO_ROOT / "code/temporal_completion/score_completion.py",
                 "--work", args.work, "--downloads", args.downloads,
                 "--unit", unit], args.dry_run)
            continue
        shipped = (REPO_ROOT / "results" / "temporal_completion_clean"
                   / f"scores_{safe}.npz")
        if args.require_checkpoints or not shipped.is_file():
            raise SystemExit(
                f"ERROR: no completion checkpoint for {unit} at "
                f"{args.work}/checkpoints/completion_noana/{safe}/epoch_001.pth "
                "(release v1.0 checkpoints-completion.tar; run the checkpoints stage) and "
                + ("--require-checkpoints forbids the shipped-vector fallback."
                   if args.require_checkpoints else
                   f"shipped vector {shipped} is missing."))
        state[f"scores_{safe}"] = (
            f"adapted shipped vector {shipped} (checkpoint not available; "
            "released scores, not regenerated)")
        log(state[f"scores_{safe}"])
        if args.dry_run:
            continue
        import numpy as np
        z = np.load(shipped)
        scores = [float(x) for x in z["biopathnet"]]
        assert len(scores) == 17448, f"{shipped}: {len(scores)} scores"
        dest.write_text(json.dumps({
            "unit": safe, "checkpoint": None, "ckpt_sha256": None,
            "epoch": 1, "pinned_order": "pinned_genes_17448.txt line order",
            "provenance": "adapted from shipped results/"
                          f"temporal_completion_clean/scores_{safe}.npz "
                          "biopathnet array; completion checkpoint not "
                          "found locally",
            "scores": scores}), encoding="utf-8")
        # Ensemble cache so run_clean reuses the released ensemble vectors
        # instead of refitting GBM/MF; degree/ppr/counting/biopathnet are
        # still recomputed/regraded from the exports and scores above.
        shutil.copyfile(shipped, out / f"scores_{safe}.npz")


def ensure_gwas(args, state):
    gwas_dir = args.work / "temporal" / "gwas"
    gwas_dir.mkdir(parents=True, exist_ok=True)
    missing = [u for u in UNITS
               if not (gwas_dir / f"gwas_loci_{u.replace(':', '__')}.json").is_file()]
    if not missing and not args.force_gwas:
        state["gwas"] = f"reused {gwas_dir}"
        log(state["gwas"])
        return
    tsv_dir = args.downloads / "gwas"
    parts = list(tsv_dir.glob("gwas-catalog-download-associations-alt.*.tsv")) \
        if tsv_dir.is_dir() else []
    if parts:
        state["gwas"] = f"built from EBI bulk TSVs in {tsv_dir}"
        run([sys.executable,
             REPO_ROOT / "code/temporal_completion/gwas_loci_build.py",
             "--work", args.work, "--downloads", args.downloads], args.dry_run)
        return
    shipped = {u: REPO_ROOT / "artifacts" / "gwas"
               / f"gwas_loci_{u.replace(':', '__')}.json" for u in UNITS}
    if args.require_gwas_build or not all(p.is_file() for p in shipped.values()):
        raise SystemExit(
            f"ERROR: GWAS loci missing in {gwas_dir} and no EBI bulk TSVs "
            f"in {tsv_dir}. Download {GWAS_BULK_URL} or run "
            "code/temporal_completion/gwas_loci_build.py --download "
            f"--work {args.work} --downloads {args.downloads}"
            + (" (--require-gwas-build forbids the shipped fallback)"
               if args.require_gwas_build else ""))
    state["gwas"] = ("copied shipped artifacts/gwas/ files (no bulk TSVs "
                     "present; not rebuilt)")
    log(state["gwas"])
    if not args.dry_run:
        for unit, src in shipped.items():
            shutil.copyfile(src, gwas_dir / src.name)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path,
                    default=Path(os.environ.get("BENCH_WORK", REPO_ROOT / "work")))
    ap.add_argument("--downloads", type=Path,
                    default=Path(os.environ.get("BENCH_DOWNLOADS",
                                                REPO_ROOT / "downloads")))
    ap.add_argument("--force-exports", action="store_true")
    ap.add_argument("--force-scores", action="store_true")
    ap.add_argument("--force-gwas", action="store_true")
    ap.add_argument("--require-checkpoints", action="store_true",
                    help="fail instead of adapting shipped score vectors")
    ap.add_argument("--require-gwas-build", action="store_true",
                    help="fail instead of copying shipped GWAS loci")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args(argv)
    args.work = args.work.resolve()
    args.downloads = args.downloads.resolve()
    state = {"started_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
             "work": str(args.work), "downloads": str(args.downloads)}
    ensure_exports(args, state)
    ensure_scores(args, state)
    ensure_gwas(args, state)
    run([sys.executable, HERE / "run_clean.py",
         "--work", args.work, "--downloads", args.downloads], args.dry_run)
    run([sys.executable, HERE / "regrade_primary.py",
         "--work", args.work, "--downloads", args.downloads], args.dry_run)
    run([sys.executable, HERE / "recount.py", "--work", args.work],
        args.dry_run)
    state["outputs"] = str(args.work / "outputs" / "temporal_completion_clean")
    if not args.dry_run:
        out = Path(state["outputs"])
        out.mkdir(parents=True, exist_ok=True)
        (out / "run_all_state.json").write_text(
            json.dumps(state, indent=2) + "\n", encoding="utf-8")
    log(json.dumps(state, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
