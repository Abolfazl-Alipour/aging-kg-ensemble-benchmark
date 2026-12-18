#!/usr/bin/env python3
"""Rerun baseline audit scripts in isolation and compare every JSON value."""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import time
from pathlib import Path

from audit_common import EXT_DIR, REPORT_DIR, ROOT, sha256_file, write_json

BASE_COMMIT = "77a0a2a"
SCRIPT_NAMES = [
    "01_leakage_audit.py",
    "02_run_nulls.py",
    "03_supplementary_evals.py",
    "04_generate_report.py",
]
ARTIFACTS = [
    "step1_leakage_audit.json",
    "step2_null_scores.json",
    "step3_supplementary_evals.json",
]


def original_text(path: str) -> str:
    result = subprocess.run(
        ["git", "show", f"{BASE_COMMIT}:{path}"], cwd=ROOT, check=True, capture_output=True
    )
    return result.stdout.decode("utf-8")


def compare_values(left, right, path="") -> list[dict]:
    differences = []
    if isinstance(left, dict) and isinstance(right, dict):
        for key in sorted(set(left) | set(right)):
            if key not in left or key not in right:
                differences.append({"path": f"{path}.{key}", "issue": "missing_key"})
            else:
                differences.extend(compare_values(left[key], right[key], f"{path}.{key}"))
    elif isinstance(left, list) and isinstance(right, list):
        if len(left) != len(right):
            differences.append(
                {
                    "path": path,
                    "issue": "length",
                    "left": len(left),
                    "right": len(right),
                }
            )
        for index, (a, b) in enumerate(zip(left, right, strict=False)):
            differences.extend(compare_values(a, b, f"{path}[{index}]"))
    elif isinstance(left, (int, float)) and isinstance(right, (int, float)):
        if not math.isclose(float(left), float(right), rel_tol=1e-9, abs_tol=1e-9):
            differences.append({"path": path, "left": left, "right": right})
    elif left != right:
        differences.append({"path": path, "left": left, "right": right})
    return differences


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", choices=[name[:2] for name in SCRIPT_NAMES])
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    isolated_reports = EXT_DIR / "baseline_regression" / "reports"
    isolated_scripts = EXT_DIR / "baseline_regression" / "scripts"
    isolated_scripts.mkdir(parents=True, exist_ok=True)
    isolated_reports.mkdir(parents=True, exist_ok=True)
    selected = [name for name in SCRIPT_NAMES if args.only is None or name.startswith(args.only)]
    if args.dry_run:
        print(json.dumps({"scripts": selected, "output": str(isolated_reports)}, indent=2))
        return
    original_hashes = {
        name: sha256_file(REPORT_DIR / name) for name in ARTIFACTS if (REPORT_DIR / name).exists()
    }
    runtimes = {}
    for name in selected:
        source = (ROOT / "scripts" / "biopathnet_audit" / name).read_text(encoding="utf-8")
        source = source.replace(
            'REPORT_DIR = ROOT / "reports" / "biopathnet_audit"',
            f'REPORT_DIR = Path({str(isolated_reports)!r})',
        )
        source = source.replace(
            'OUT_MD = ROOT / "reports" / "biopathnet_null_audit_2026.md"',
            f'OUT_MD = Path({str(isolated_reports / "biopathnet_null_audit_2026.md")!r})',
        )
        target = isolated_scripts / name
        target.write_text(source, encoding="utf-8")
        python = "/path/to/home/miniconda3/bin/python"
        if not Path(python).exists():
            python = os.environ.get("PYTHON", "python")
        start = time.time()
        subprocess.run([python, str(target)], cwd=ROOT, check=True)
        runtimes[name] = time.time() - start
    comparisons = {}
    for name in ARTIFACTS:
        original = json.loads(original_text(f"reports/biopathnet_audit/{name}"))
        rerun_path = isolated_reports / name
        if not rerun_path.exists():
            comparisons[name] = {"status": "not_rerun"}
            continue
        rerun = json.loads(rerun_path.read_text(encoding="utf-8"))
        differences = compare_values(original, rerun)
        comparisons[name] = {
            "status": "exact" if not differences else "different",
            "n_differences": len(differences),
            "differences": differences[:1000],
        }
    report_original = original_text("reports/biopathnet_null_audit_2026.md")
    report_rerun = isolated_reports / "biopathnet_null_audit_2026.md"
    report_comparison = {"status": "not_rerun"}
    if report_rerun.exists():
        rerun_text = report_rerun.read_text(encoding="utf-8")
        report_comparison = {
            "status": "exact" if rerun_text == report_original else "different",
            "original_sha256": sha256_file(REPORT_DIR.parent / "biopathnet_null_audit_2026.md"),
            "rerun_sha256": sha256_file(report_rerun),
        }
    result = {
        "baseline_commit": BASE_COMMIT,
        "isolated_output": str(isolated_reports),
        "original_hashes": original_hashes,
        "runtimes_seconds": runtimes,
        "json_comparisons": comparisons,
        "report_comparison": report_comparison,
    }
    write_json(REPORT_DIR / "step4_baseline_regression.json", result)
    print(json.dumps({"comparisons": comparisons, "runtimes": runtimes}, indent=2))


if __name__ == "__main__":
    main()
