#!/usr/bin/env python3
"""Run the five-seed ensemble, optionally split across worker processes.

Units are independent: training-row sampling uses a per-(seed, unit,
training disease) random stream, and GBM/MF random states equal the seed,
so splitting units across processes does not change the design. Each unit
runs in its own robust_method.py subprocess writing
work/outputs/ensemble_units/<unit>.json; completed unit files are reused
on rerun (delete them to force recomputation). Unit rows are merged back
in the original unit order into one ensemble_results.json with the same
structure as a single-process run.

Usage: run_ensemble.py [--workers N] [--out PATH]
WORKERS env var is honoured when --workers is not given.
"""
import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
WORK = Path(os.environ.get("BENCH_WORK", REPO / "work")).expanduser()
if not WORK.is_absolute():
    WORK = (Path.cwd() / WORK).resolve()

UNITS = [
    "mondo:0010196", "mondo:0008310", "mondo:0011913", "mondo:0012853",
    "mondo:0014157", "mondo:0957576", "mondo:0008199", "mondo:0007669",
    "mondo:0010785", "mondo:0012192", "mondo:0012522", "mondo:0100164",
    "mondo:0100165",
]


def unit_part(parts_dir, unit):
    return parts_dir / (unit.replace(":", "__") + ".json")


def part_ok(path, unit):
    if not path.is_file():
        return False
    try:
        data = json.loads(path.read_text())
    except (OSError, json.JSONDecodeError):
        return False
    units = data.get("units") or []
    return len(units) == 1 and units[0].get("unit") == unit


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int,
                    default=int(os.environ.get("WORKERS", "2")))
    ap.add_argument("--out", type=Path,
                    default=WORK / "outputs" / "ensemble_results.json")
    args = ap.parse_args()
    workers = max(1, min(args.workers, len(UNITS)))
    parts_dir = WORK / "outputs" / "ensemble_units"
    parts_dir.mkdir(parents=True, exist_ok=True)
    logs_dir = WORK / "logs"
    logs_dir.mkdir(parents=True, exist_ok=True)

    todo = [u for u in UNITS if not part_ok(unit_part(parts_dir, u), u)]
    done = [u for u in UNITS if u not in todo]
    if done:
        print(f"[ensemble] reusing {len(done)} completed units: "
              f"{' '.join(done)}", flush=True)

    t0 = time.time()
    running = {}  # proc -> (unit, log_file)
    queue = list(todo)
    failed = []
    while queue or running:
        while queue and len(running) < workers:
            unit = queue.pop(0)
            part = unit_part(parts_dir, unit)
            log_path = logs_dir / f"ensemble_{unit.replace(':', '__')}.log"
            cmd = [sys.executable,
                   str(REPO / "code" / "ensemble" / "robust_method.py"),
                   "--units", unit, "--out", str(part)]
            print(f"[ensemble] start {unit} -> {part}", flush=True)
            log_f = open(log_path, "w")
            proc = subprocess.Popen(cmd, stdout=log_f,
                                    stderr=subprocess.STDOUT,
                                    env=os.environ.copy())
            running[proc] = (unit, log_f)
        time.sleep(2)
        for proc in list(running):
            rc = proc.poll()
            if rc is None:
                continue
            unit, log_f = running.pop(proc)
            log_f.close()
            print(f"[ensemble] {unit} exit {rc} "
                  f"({time.time() - t0:.0f}s elapsed)", flush=True)
            if rc != 0 or not part_ok(unit_part(parts_dir, unit), unit):
                failed.append(unit)
    if failed:
        print(f"[ensemble] ERROR: units {failed} failed; see "
              f"{logs_dir}/ensemble_mondo__*.log", file=sys.stderr)
        return 1

    merged = None
    rows_by_unit = {}
    for unit in UNITS:
        data = json.loads(unit_part(parts_dir, unit).read_text())
        if merged is None:
            merged = data
        rows_by_unit[unit] = data["units"][0]
    merged["units"] = [rows_by_unit[u] for u in UNITS]
    merged["total_sec"] = time.time() - t0
    merged["parallel_workers"] = workers
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(merged, indent=1, sort_keys=True) + "\n")
    print(json.dumps({"ensemble_output": str(args.out),
                      "n_units": len(merged["units"]),
                      "workers": workers,
                      "total_sec": merged["total_sec"]}), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
