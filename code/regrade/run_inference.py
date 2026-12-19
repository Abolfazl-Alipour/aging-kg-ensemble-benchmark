#!/usr/bin/env python3
"""Parallel, resumable driver for the 61 benchmark regrade inference passes.

Paths follow the reproduction contract:
  exports     $BENCH_WORK/exports/<unit>_keep_disphe (+ shuffle exports)
  checkpoints $BENCH_WORK/checkpoints/persist/checkpoints_*/*.pth
  outputs     $BENCH_WORK/outputs/score_vectors/<key>.npz (+ .json)
  logs        $BENCH_WORK/logs/inference_<key>.log
$BENCH_WORK defaults to <repo>/work. BioPathNet comes from $BIOPATHNET_DIR
(default <repo>/downloads/BioPathNet), handled by regrade_model.py.
Completed passes (both .npz and .json present) are skipped, so rerunning
resumes where a previous run stopped; pass --force to redo everything.
"""
import argparse
import concurrent.futures
import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
WORK = Path(os.environ.get("BENCH_WORK", REPO / "work")).expanduser()
if not WORK.is_absolute():
    WORK = (Path.cwd() / WORK).resolve()
EXPORTS = WORK / "exports"
CKPT = WORK / "checkpoints" / "persist"
OUT = WORK / "outputs"
LOGS = WORK / "logs"

sys.path.insert(0, str(HERE))
from regrade_grade import inventory  # noqa: E402


def run_one(row, threads=2, force=False):
    out = OUT / "score_vectors" / f"{row['key']}.npz"
    meta = out.with_suffix(".json")
    if not force and out.exists() and meta.exists():
        return {"key": row["key"], "status": "skip_existing"}
    export_dir = EXPORTS / row["export_dir"]
    checkpoint = CKPT / row["checkpoint"]
    missing = [str(p) for p in (export_dir, checkpoint) if not p.exists()]
    if missing:
        result = {"key": row["key"], "status": "failed",
                  "error": f"missing input(s): {missing}"}
        print(json.dumps(result), flush=True)
        return result
    out.parent.mkdir(parents=True, exist_ok=True)
    LOGS.mkdir(parents=True, exist_ok=True)
    log_path = LOGS / f"inference_{row['key']}.log"
    env = dict(os.environ)
    env.setdefault("BENCH_WORK", str(WORK))
    for var, sub in (("TMPDIR", "tmp"), ("PYTHONPYCACHEPREFIX", "pycache"),
                     ("XDG_CACHE_HOME", "cache"),
                     ("TORCH_EXTENSIONS_DIR", "torch_extensions")):
        path = WORK / sub
        path.mkdir(parents=True, exist_ok=True)
        env.setdefault(var, str(path))
    env["PATH"] = str(Path(sys.executable).parent) + os.pathsep + env.get("PATH", "")  # ninja for torch C++ extensions
    env.setdefault("OMP_NUM_THREADS", str(threads))
    env.setdefault("MKL_NUM_THREADS", str(threads))
    cmd = [
        sys.executable, "-u",
        str(HERE / "regrade_model.py"), "inference",
        "--export-dir", str(export_dir),
        "--checkpoint", str(checkpoint),
        "--unit", row["unit"], "--out-npz", str(out),
        "--threads", str(threads),
    ]
    t0 = time.perf_counter()
    with open(log_path, "w") as log:
        proc = subprocess.run(cmd, cwd=REPO, env=env,
                              stdout=log, stderr=subprocess.STDOUT)
    result = {
        "key": row["key"],
        "status": "done" if proc.returncode == 0 else "failed",
        "returncode": proc.returncode,
        "wall_sec": time.perf_counter() - t0,
        "log": str(log_path),
    }
    if meta.exists():
        try:
            result["meta"] = json.loads(meta.read_text())
        except (OSError, json.JSONDecodeError):
            pass
    print(json.dumps(result), flush=True)
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workers_pos", nargs="?", type=int, default=None,
                        help="parallel workers (positional, legacy form)")
    parser.add_argument("only_pos", nargs="?", default="",
                        help="only run keys containing this substring (legacy form)")
    parser.add_argument("--workers", type=int, default=None,
                        help="parallel workers (default 2)")
    parser.add_argument("--only", default="",
                        help="only run keys containing this substring")
    parser.add_argument("--threads", type=int, default=2,
                        help="torch threads per worker (default 2)")
    parser.add_argument("--force", action="store_true",
                        help="rerun even if score vector and metadata exist")
    args = parser.parse_args(argv)
    workers = args.workers if args.workers is not None else (
        args.workers_pos if args.workers_pos is not None else 2)
    if workers < 1:
        parser.error("--workers must be at least 1")
    only = args.only or args.only_pos
    rows = [r for r in inventory() if not only or only in r["key"]]
    t0 = time.perf_counter()
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        results = list(pool.map(
            lambda r: run_one(r, threads=args.threads, force=args.force), rows))
    summary = {
        "workers": workers, "n": len(rows),
        "done": sum(r["status"] == "done" for r in results),
        "skipped": sum(r["status"] == "skip_existing" for r in results),
        "failed": [r for r in results if r["status"] == "failed"],
        "wall_sec": time.perf_counter() - t0,
        "results": results,
    }
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "inference_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n")
    print(json.dumps({k: summary[k]
                      for k in ("workers", "n", "done", "skipped", "wall_sec")}))
    if summary["failed"]:
        print(json.dumps({"failed_keys": [r["key"] for r in summary["failed"]]}))
    return 1 if summary["failed"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
