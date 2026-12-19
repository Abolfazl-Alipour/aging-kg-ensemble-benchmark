#!/usr/bin/env python3
"""Merge Werner sanity shards and compare with committed bidirectional metrics."""
import glob
import json
import os
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
WORK = Path(os.environ.get("BENCH_WORK", REPO / "work")).expanduser()
if not WORK.is_absolute():
    WORK = (Path.cwd() / WORK).resolve()
OUT = WORK / "outputs"
committed = {
    "valid": {"mr": 1601.5992063492063, "mrr": 0.002692530044384064,
              "hits@1": 0.0, "hits@3": 0.0, "hits@10": 0.0, "hits@20": 0.0,
              "hits@50": 0.011904761904761904, "hits@100": 0.023809523809523808,
              "auroc": 0.5997023809523809, "ap": 0.6609083783058893},
    "test": {"mr": 1462.3390410958905, "mrr": 0.007878089505120194,
             "hits@1": 0.003424657534246575, "hits@3": 0.004794520547945206,
             "hits@10": 0.005479452054794521, "hits@20": 0.01643835616438356,
             "hits@50": 0.03219178082191781, "hits@100": 0.050684931506849315,
             "auroc": 0.6050513698630137, "ap": 0.6594825014676133},
}
shards = [json.loads(Path(p).read_text()) for p in sorted(glob.glob(str(OUT / "sanity_shards/shard_*.json")))]
result = {"n_shards": len(shards), "splits": {}}
for split in ("valid", "test"):
    ranks_tail, ranks_head = [], []
    # Reconstruct original triple order: shard s holds batches s, s+6, ...;
    # within a shard, batches are in order, each with up to 4 triples.
    # For exact metrics order does not matter; keep shard concatenation and
    # also verify total counts.
    streaming_sum, streaming_count = {}, 0
    wall = 0.0
    peak = 0.0
    for shard in shards:
        block = shard["splits"][split]
        ranks_tail.extend(block["ranks_tail"])
        ranks_head.extend(block["ranks_head"])
        for k, v in block["streaming_sum"].items():
            streaming_sum[k] = streaming_sum.get(k, 0.0) + v
        streaming_count += block["streaming_count"]
        wall = max(wall, block["wall_sec"])
        peak = max(peak, block["peak_rss_mb"])
    ranks = np.asarray(ranks_tail + ranks_head, dtype=np.float64)
    exact = {"mr": float(ranks.mean()), "mrr": float((1.0 / ranks).mean())}
    for k in (1, 3, 10, 20, 50, 100):
        exact[f"hits@{k}"] = float((ranks <= k).mean())
    streaming = {k: v / streaming_count for k, v in streaming_sum.items()}
    diffs = {k: abs(exact[k] - committed[split][k]) for k in exact}
    diffs["auroc"] = abs(streaming["auroc"] - committed[split]["auroc"])
    diffs["ap"] = abs(streaming["ap"] - committed[split]["ap"])
    blocking_pass = (
        diffs["mrr"] <= 5e-4 and diffs["mr"] <= 5.0
        and all(diffs[f"hits@{k}"] <= 2e-3 for k in (1, 3, 10, 20, 50, 100))
    )
    result["splits"][split] = {
        "triples": streaming_count, "rankings": int(ranks.size),
        "committed": committed[split], "exact": exact, "streaming_batch4": streaming,
        "abs_diffs": diffs, "blocking_pass": bool(blocking_pass),
        "max_shard_wall_sec": wall, "max_shard_peak_rss_mb": peak,
    }
result["blocking_pass"] = all(result["splits"][s]["blocking_pass"] for s in ("valid", "test"))
result["load_sec_by_shard"] = [s["load_sec"] for s in shards]
(OUT / "sanity_gate.json").write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps(result, indent=2))
