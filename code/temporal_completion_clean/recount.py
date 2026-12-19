#!/usr/bin/env python3
"""Recount primary MRR/Hits10 from ranks_primary.csv vs results_primary.json."""
import argparse, csv, json, collections, os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path,
                    default=Path(os.environ.get("BENCH_WORK", REPO_ROOT / "work")))
    ap.add_argument("--dir", type=Path, default=None,
                    help="default <work>/outputs/temporal_completion_clean")
    args = ap.parse_args(argv)
    d = args.dir or args.work / "outputs" / "temporal_completion_clean"
    rows = list(csv.DictReader(open(d / "ranks_primary.csv")))
    res = json.load(open(d / "results_primary.json"))
    maxdiff = 0
    groups = collections.defaultdict(list)
    for r in rows:
        groups[(r["unit"], r["analysis"])].append(r)
    for (unit, analysis), grp in groups.items():
        for m in ["biopathnet", "degree", "ppr", "consensus", "counting",
                  "ensemble_mean_score"]:
            ranks = [int(r[m + "_rank"]) for r in grp]
            mrr = sum(1 / x for x in ranks) / len(ranks)
            ref = res["units"][unit]["analyses"][analysis]["metrics"][m]["mrr"]
            maxdiff = max(maxdiff, abs(mrr - ref))
            assert sum(x <= 10 for x in ranks) == \
                res["units"][unit]["analyses"][analysis]["metrics"][m]["hits10_count"]
    print("recount groups", len(groups), "max_mrr_diff", maxdiff)

if __name__ == "__main__":
    main()
