#!/usr/bin/env python3
"""Independent recount of benchmark regrade aggregates from per-run metrics."""
import json
import os
import statistics
from pathlib import Path

import numpy as np
from scipy import stats

REPO = Path(__file__).resolve().parents[2]
WORK = Path(os.environ.get("BENCH_WORK", REPO / "work")).expanduser()
if not WORK.is_absolute():
    WORK = (Path.cwd() / WORK).resolve()
OUT = WORK / "outputs"
per_run = json.loads((OUT / "per_run_metrics.json").read_text())
summary = json.loads((OUT / "summary.json").read_text())


def recount(universe):
    out = {}
    for set_name in ("primary", "secondary", "shuffle"):
        grouped = {}
        for r in per_run:
            if r["set"] == set_name:
                grouped.setdefault((r["unit"], r.get("mode", "")), []).append(r)
        units = []
        for (unit, mode), runs in grouped.items():
            model = statistics.fmean(r[universe]["model"]["mrr"] for r in runs)
            degree = runs[0][universe]["degree"]["mrr"]
            ppr = runs[0][universe]["ppr"]["mrr"]
            units.append({
                "unit": unit, "mode": mode, "model": model,
                "degree": degree, "ppr": ppr, "best": max(degree, ppr),
            })
        block = {"n_units": len(units), "units": units}
        for method in ("model", "degree", "ppr", "best"):
            block[f"{method}_mean"] = statistics.fmean(u[method] for u in units)
        for method in ("degree", "ppr", "best"):
            diffs = [u["model"] - u[method] for u in units]
            # scipy exact signed-rank, independent of the enumeration in regrade_grade
            if all(d == 0 for d in diffs):
                p = 1.0
            else:
                p = float(stats.wilcoxon(
                    [u["model"] for u in units], [u[method] for u in units],
                    alternative="two-sided", method="exact",
                ).pvalue)
            block[f"vs_{method}"] = {
                "wins": sum(d > 0 for d in diffs),
                "mean_diff": statistics.fmean(diffs),
                "p_scipy_exact": p,
            }
        out[set_name] = block
    return out


result = {
    "primary_universe": recount("primary"),
    "sensitivity_17448": recount("sensitivity_17448"),
}
checks = []
for universe_key in ("primary_universe", "sensitivity_17448"):
    for set_name in ("primary", "secondary", "shuffle"):
        a = result[universe_key][set_name]
        b = summary[universe_key][set_name]
        for method in ("model", "degree", "ppr", "best"):
            checks.append(abs(a[f"{method}_mean"] - b[f"{method}_mrr_mean"]))
        for method in ("degree", "ppr", "best"):
            checks.append(abs(a[f"vs_{method}"]["p_scipy_exact"] - b[f"vs_{method}"]["wilcoxon_p_exact"]))
            checks.append(abs(a[f"vs_{method}"]["mean_diff"] - b[f"vs_{method}"]["mean_paired_difference"]))
            assert a[f"vs_{method}"]["wins"] == b[f"vs_{method}"]["wins"]
result["max_abs_difference_vs_summary"] = max(checks)
result["matches_summary_within_1e-12"] = bool(max(checks) <= 1e-12)
(OUT / "independent_recount.json").write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps(result, indent=2))
