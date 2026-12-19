#!/usr/bin/env python3
"""Recompute the equal rank-average consensus baseline.

Reads exports and baseline score vectors from the work directory
($BENCH_WORK, default <repo>/work):

    python3 recompute_consensus.py --root work \
        --output work/outputs/consensus_results.json

The consensus score is the equal average of the degree percentile rank and
the personalized PageRank percentile rank within each unit candidate
universe. Tied scores receive average ranks. Grading follows the locked
common protocol: disease to gene only, export-gene candidates, identical
known-positive filtering, and pessimistic ties.
"""

import argparse
import csv
import itertools
import json
import os
import statistics
from pathlib import Path

import numpy as np


PRIMARY_CLUSTERS = {
    "progeria": ["mondo:0010196", "mondo:0008310", "mondo:0012853"],
    "familial_alzheimer": ["mondo:0011913"],
    "parkinson": ["mondo:0008199", "mondo:0957576"],
    "maturity_onset_diabetes_of_the_young": ["mondo:0007669"],
    "neonatal_diabetes": [
        "mondo:0012192",
        "mondo:0012522",
        "mondo:0100164",
        "mondo:0100165",
    ],
    "singleton_mondo_0014157": ["mondo:0014157"],
    "singleton_mondo_0010785": ["mondo:0010785"],
}


def average_ranks(values, descending=False):
    """Return 1-based average ranks. Rank 1 is smallest unless descending."""
    values = np.asarray(values, dtype=float)
    order = np.argsort(-values if descending else values, kind="mergesort")
    ranks = np.empty(len(values), dtype=float)
    sorted_values = values[order]
    start = 0
    while start < len(values):
        end = start + 1
        while end < len(values) and sorted_values[end] == sorted_values[start]:
            end += 1
        ranks[order[start:end]] = (start + 1 + end) / 2.0
        start = end
    return ranks


def percentile_ranks(values):
    """Higher scores get higher percentiles, scaled from 0 to 1."""
    if len(values) == 1:
        return np.ones(1, dtype=float)
    return (average_ranks(values) - 1.0) / (len(values) - 1.0)


def read_triples(path):
    with path.open(newline="") as handle:
        return [tuple(row[:3]) for row in csv.reader(handle, delimiter="\t") if len(row) >= 3]


def known_and_test(export_dir, unit):
    known = set()
    for filename in ("train2.txt", "valid.txt", "test.txt"):
        for source, relation, target in read_triples(export_dir / filename):
            if source == unit and relation == "ASSOCIATED_WITH" and target.startswith("ensembl:"):
                known.add(target)
    test = [
        target
        for source, relation, target in read_triples(export_dir / "test.txt")
        if source == unit and relation == "ASSOCIATED_WITH"
    ]
    return known, test


def grade(genes, scores, known, test):
    """Grade with known-positive filtering and pessimistic ties."""
    scores = np.asarray(scores, dtype=float)
    positions = {gene: index for index, gene in enumerate(genes)}
    nonknown_scores = np.sort(
        np.array(
            [scores[index] for index, gene in enumerate(genes) if gene not in known],
            dtype=float,
        )
    )
    ranks = []
    for target in test:
        target_score = scores[positions[target]]
        count_ge = len(nonknown_scores) - int(
            np.searchsorted(nonknown_scores, target_score, side="left")
        )
        ranks.append(1 + count_ge)
    ranks = np.asarray(ranks, dtype=float)
    return {
        "mrr": float(np.mean(1.0 / ranks)),
        "hits10": float(np.mean(ranks <= 10)),
        "hits100": float(np.mean(ranks <= 100)),
        "mean_rank": float(np.mean(ranks)),
        "n_test": int(len(test)),
    }


def exact_wilcoxon(differences):
    """Two-sided exact Wilcoxon signed-rank test by sign enumeration."""
    differences = [float(value) for value in differences if value != 0.0]
    if not differences:
        return {"n_nonzero": 0, "statistic": 0.0, "p_exact": 1.0}
    ranks = average_ranks(np.abs(differences))
    observed = float(
        sum(rank for rank, difference in zip(ranks, differences) if difference > 0)
    )
    total = float(np.sum(ranks))
    center = total / 2.0
    extreme = 0
    assignments = 0
    for signs in itertools.product((0, 1), repeat=len(differences)):
        statistic = float(sum(rank for rank, sign in zip(ranks, signs) if sign))
        assignments += 1
        if abs(statistic - center) >= abs(observed - center) - 1e-12:
            extreme += 1
    return {
        "n_nonzero": len(differences),
        "statistic": observed,
        "p_exact": extreme / assignments,
    }


def summarize(rows, model_key="model"):
    methods = ["model", "degree", "ppr", "consensus", "rrf60", "oracle"]
    aggregate = {}
    for method in methods:
        key = model_key if method == "model" else method
        aggregate[method] = {
            metric: float(statistics.mean(row[key][metric] for row in rows))
            for metric in ("mrr", "hits10", "hits100")
        }
    comparisons = {}
    for method in methods[1:]:
        differences = [row[model_key]["mrr"] - row[method]["mrr"] for row in rows]
        comparisons[method] = {
            "model_wins": int(sum(value > 0 for value in differences)),
            "ties": int(sum(value == 0 for value in differences)),
            "model_losses": int(sum(value < 0 for value in differences)),
            "mean_paired_mrr_difference": float(statistics.mean(differences)),
            "wilcoxon": exact_wilcoxon(differences),
        }
    return {"aggregate": aggregate, "comparisons": comparisons}


def main():
    parser = argparse.ArgumentParser()
    repo = Path(__file__).resolve().parents[2]
    parser.add_argument(
        "--root",
        default=os.environ.get("BENCH_WORK", str(repo / "work")),
        help="Work root containing exports/ and outputs/ (default $BENCH_WORK or <repo>/work).",
    )
    parser.add_argument(
        "--output",
        default=None,
        help="Output JSON (default <root>/outputs/consensus_results.json; '-' for stdout).",
    )
    args = parser.parse_args()

    root = Path(args.root).expanduser()
    if not root.is_absolute():
        root = (Path.cwd() / root).resolve()
    exports = root / "exports"
    summary = json.loads((root / "outputs/summary.json").read_text())["primary_universe"]
    per_run = json.loads((root / "outputs/per_run_metrics.json").read_text())
    runs = {
        (row["set"], row["unit"], row["seed"]): row["primary"]["model"]
        for row in per_run
        if row["set"] in ("primary", "secondary")
    }

    result = {
        "method": {
            "consensus": (
                "Equal average of degree percentile rank and personalized "
                "PageRank percentile rank within each export-gene universe; "
                "tied scores receive average ranks."
            ),
            "grading": (
                "Disease to gene only; export-gene candidates; identical "
                "known-positive filtering; pessimistic ties."
            ),
            "rrf60": "Reciprocal rank fusion with constant 60 and average ranks for ties.",
            "oracle": (
                "Per-unit best of degree and personalized PageRank by test MRR; "
                "Hits values come from the selected rule."
            ),
        },
        "groups": {},
        "verification": {},
    }

    max_differences = {
        "degree": 0.0,
        "ppr": 0.0,
        "oracle": 0.0,
        "model": 0.0,
        "model_seed1337_mrr": 0.0,
    }

    for group in ("primary", "secondary"):
        rows = []
        for unit_summary in summary[group]["units"]:
            unit = unit_summary["unit"]
            export_name = unit.replace(":", "__") + "_keep_disphe"
            baseline_path = root / "outputs/baselines" / f"{export_name}.npz"
            with np.load(baseline_path, allow_pickle=False) as baseline:
                genes = [str(gene) for gene in baseline["export_genes"]]
                degree_scores = baseline["degree_export"].astype(float)
                ppr_scores = baseline["ppr_export"].astype(float)

            known, test = known_and_test(exports / export_name, unit)
            consensus_scores = (
                percentile_ranks(degree_scores) + percentile_ranks(ppr_scores)
            ) / 2.0
            rrf_scores = 1.0 / (60.0 + average_ranks(degree_scores, descending=True)) + 1.0 / (
                60.0 + average_ranks(ppr_scores, descending=True)
            )

            degree = grade(genes, degree_scores, known, test)
            ppr = grade(genes, ppr_scores, known, test)
            consensus = grade(genes, consensus_scores, known, test)
            rrf60 = grade(genes, rrf_scores, known, test)
            oracle = degree if degree["mrr"] >= ppr["mrr"] else ppr
            oracle_method = "degree" if degree["mrr"] >= ppr["mrr"] else "ppr"

            seeds = (1337, 1339, 5027) if group == "primary" else (1337,)
            model_by_seed = {}
            for seed in seeds:
                run = runs[(group, unit, seed)]
                model_by_seed[str(seed)] = {
                    "mrr": float(run["mrr"]),
                    "hits10": float(run["hits@10"]),
                    "hits100": float(run["hits@100"]),
                    "mean_rank": float(run["mr"]),
                    "n_test": int(run["n_test"]),
                }
            model = {
                metric: float(
                    statistics.mean(model_by_seed[str(seed)][metric] for seed in seeds)
                )
                for metric in ("mrr", "hits10", "hits100", "mean_rank")
            }
            model["n_test"] = int(unit_summary["n_test"])

            row = {
                "unit": unit,
                "export_dir": export_name,
                "n_export_genes": len(genes),
                "n_known_positives": len(known),
                "n_test": len(test),
                "model": model,
                "model_by_seed": model_by_seed,
                "degree": degree,
                "ppr": ppr,
                "consensus": consensus,
                "rrf60": rrf60,
                "oracle": oracle,
                "oracle_method": oracle_method,
            }
            rows.append(row)

            checks = {
                "degree": (degree, "degree"),
                "ppr": (ppr, "ppr"),
                "oracle": (oracle, "best"),
                "model": (model, "model"),
            }
            for label, (computed, summary_prefix) in checks.items():
                for metric, summary_suffix in (
                    ("mrr", "mrr"),
                    ("hits10", "hits10"),
                    ("hits100", "hits100"),
                ):
                    expected = float(unit_summary[f"{summary_prefix}_{summary_suffix}"])
                    max_differences[label] = max(
                        max_differences[label], abs(computed[metric] - expected)
                    )
            max_differences["model_seed1337_mrr"] = max(
                max_differences["model_seed1337_mrr"],
                abs(
                    model_by_seed["1337"]["mrr"]
                    - float(unit_summary["model_mrr_by_seed"]["1337"])
                ),
            )

        group_result = {"units": rows, **summarize(rows)}
        if group == "primary":
            seed_rows = []
            for row in rows:
                seed_row = dict(row)
                seed_row["model_seed1337"] = row["model_by_seed"]["1337"]
                seed_rows.append(seed_row)
            group_result["seed1337"] = summarize(seed_rows, model_key="model_seed1337")

            by_unit = {row["unit"]: row for row in rows}
            cluster_rows = []
            for cluster, unit_ids in PRIMARY_CLUSTERS.items():
                cluster_row = {"cluster": cluster, "units": unit_ids}
                for method in ("model", "degree", "ppr", "consensus", "rrf60", "oracle"):
                    cluster_row[method] = {
                        metric: float(
                            statistics.mean(by_unit[unit][method][metric] for unit in unit_ids)
                        )
                        for metric in ("mrr", "hits10", "hits100")
                    }
                cluster_rows.append(cluster_row)
            group_result["seven_group_cluster_sensitivity"] = {
                "grouping_source": (
                    "Supplementary Table S3 clusters, with the two primary "
                    "singleton-labelled diseases kept separate."
                ),
                "groups": cluster_rows,
                **summarize(cluster_rows),
            }

        result["groups"][group] = group_result

    result["verification"] = {
        "summary_json": str(root / "outputs/summary.json"),
        "max_absolute_difference_by_method": max_differences,
        "degree_and_ppr_reproduce_summary": bool(
            max_differences["degree"] < 1e-12 and max_differences["ppr"] < 1e-12
        ),
    }

    text = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.output == "-":
        print(text, end="")
    else:
        output = Path(args.output) if args.output else root / "outputs" / "consensus_results.json"
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(text)
        print(json.dumps({"consensus_output": str(output)}))


if __name__ == "__main__":
    main()
