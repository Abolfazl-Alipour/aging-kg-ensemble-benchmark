#!/usr/bin/env python3
"""Phenotype-similarity votes in Parkinson and Alzheimer completion.

Run after `./reproduce.sh --stage temporal` has built the completion
exports under work/temporal/completion_exports:

    python code/completion-similarity/run.py

Inputs are repository-relative: completion exports from the temporal
stage and released score vectors in results/temporal_completion_clean/.
Override with --exports, --scores, and --out.
"""
import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "code" / "temporal_completion_clean"))
from ensemble_core import Background, UnitData, train1_path  # noqa: E402
from run_clean import counting_scores  # noqa: E402
from regrade_primary import grade, metrics  # noqa: E402

UNITS = {"mondo:0005180": "Parkinson disease",
         "mondo:0004975": "Alzheimer disease"}


def main():
    work = Path(os.environ.get("BENCH_WORK", REPO / "work"))
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--exports", type=Path,
                    default=Path(os.environ.get(
                        "BENCH_COMPLETION_EXPORTS",
                        work / "temporal" / "completion_exports")))
    ap.add_argument("--scores", type=Path,
                    default=REPO / "results" / "temporal_completion_clean")
    ap.add_argument("--out", type=Path,
                    default=Path(__file__).with_name("results.json"))
    args = ap.parse_args()

    bg = Background(train1_path(args.exports, "mondo:0005180"))
    out = {}
    for unit, name in UNITS.items():
        ud = UnitData(bg, unit, exports=args.exports)
        z = np.load(args.scores / f"scores_{unit.replace(':', '__')}.npz")
        vote = z["donor_vote"].astype(float)
        sim = ud.sim_cosine_raw[-1].astype(float).copy()
        sim[ud.disease_index[unit]] = 0.0
        top = np.argsort(-sim)[:10]
        sim10 = np.zeros_like(sim)
        sim10[top] = sim[top]
        ynorm = ud.Y.multiply(
            (1 / np.sqrt(np.maximum(ud.disease_size, 1)))[:, None]).tocsr()
        vote10 = np.asarray(sim10 @ ynorm).ravel().astype(float)
        methods = {
            "biopathnet": z["biopathnet"],
            "counting": counting_scores(ud),
            "ensemble_mean_score": z["ensemble_mean_score"],
            "phenotype_vote": vote,
            "top10_phenotype_vote": vote10,
        }
        for i in range(5):
            methods[f"ensemble_seed{i + 1}"] = z[f"ensemble_seed{i + 1}"]
        test = sorted(set(ud.test))
        known = set(ud.train_known) | set(ud.valid)
        met = {m: metrics(grade(s, ud.genes, known, test, False))
               for m, s in methods.items()}
        seed = {k: float(np.mean([met[f"ensemble_seed{i + 1}"][k]
                                  for i in range(5)]))
                for k in ["mrr", "hits10", "hits100",
                          "hits10_count", "hits100_count"]}
        out[unit] = {"name": name, "n_test": len(test),
                     "top10_diseases": [ud.diseases[i] for i in top],
                     "top10_similarities": [float(sim[i]) for i in top],
                     "metrics": met, "ensemble_seed_mean": seed}
        print(name, {m: (round(met[m]["mrr"], 6), met[m]["hits10_count"],
                         met[m]["hits100_count"])
                     for m in ["biopathnet", "counting", "phenotype_vote",
                               "top10_phenotype_vote"]},
              "ensemble_seed_mean", seed)
    args.out.write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
