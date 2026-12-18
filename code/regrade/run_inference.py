#!/usr/bin/env python3
"""Parallel driver for 61 benchmark regrade inference passes on Beast."""
import concurrent.futures
import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from regrade_grade import inventory  # noqa: E402


def run_one(row):
    out = ROOT / "outputs/score_vectors" / f"{row['key']}.npz"
    meta = out.with_suffix(".json")
    if out.exists() and meta.exists():
        return {"key": row["key"], "status": "skip_existing"}
    out.parent.mkdir(parents=True, exist_ok=True)
    log_path = ROOT / "logs" / f"inference_{row['key']}.log"
    env = dict(os.environ)
    env.update({
        "PATH": str(Path.home() / "miniconda3/envs/biopathnet/bin") + ":" + env.get("PATH", ""),
        "TMPDIR": str(ROOT / "tmp"),
        "PYTHONPYCACHEPREFIX": str(ROOT / "pycache"),
        "XDG_CACHE_HOME": str(ROOT / "cache"),
        "TORCH_EXTENSIONS_DIR": str(ROOT / "torch_extensions"),
        "OMP_NUM_THREADS": "2",
        "MKL_NUM_THREADS": "2",
    })
    cmd = [
        str(Path.home() / "miniconda3/envs/biopathnet/bin/python"), "-u",
        str(ROOT / "scripts/regrade_model.py"), "inference",
        "--export-dir", str(ROOT / "extract/persist/data_processed/m2/lodo_exports" / row["export_dir"]),
        "--checkpoint", str(ROOT / "extract/persist" / row["checkpoint"]),
        "--unit", row["unit"], "--out-npz", str(out), "--threads", "2",
    ]
    t0 = time.perf_counter()
    with open(log_path, "w") as log:
        proc = subprocess.run(cmd, cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT)
    result = {
        "key": row["key"], "status": "done" if proc.returncode == 0 else "failed",
        "returncode": proc.returncode, "wall_sec": time.perf_counter() - t0,
        "log": str(log_path),
    }
    if meta.exists():
        result["meta"] = json.loads(meta.read_text())
    print(json.dumps(result), flush=True)
    return result


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    only = sys.argv[2] if len(sys.argv) > 2 else ""
    rows = [r for r in inventory() if not only or only in r["key"]]
    t0 = time.perf_counter()
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        results = list(pool.map(run_one, rows))
    summary = {
        "workers": workers, "n": len(rows),
        "done": sum(r["status"] == "done" for r in results),
        "skipped": sum(r["status"] == "skip_existing" for r in results),
        "failed": [r for r in results if r["status"] == "failed"],
        "wall_sec": time.perf_counter() - t0,
        "results": results,
    }
    out = ROOT / "outputs/inference_summary.json"
    out.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({k: summary[k] for k in ("workers", "n", "done", "skipped", "wall_sec")}))
    return 1 if summary["failed"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
