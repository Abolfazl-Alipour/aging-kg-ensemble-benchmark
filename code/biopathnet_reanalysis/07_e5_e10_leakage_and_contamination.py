#!/usr/bin/env python3
"""Run E5 construction and stratification checks plus E10 BRG contamination."""

from __future__ import annotations

import argparse
import csv
import json

import numpy as np
from audit_common import (
    DRUG_RELATIONS,
    EXT_DIR,
    PRIMEKG_SPLITS,
    REPORT_DIR,
    ROW_DIR,
    SEEDS,
    PrimeKGSimilarity,
    TaskData,
    append_jsonl_gz,
    disease_metrics,
    evaluate_triples,
    relation_drug_candidates,
    write_json,
)
from audit_splits import DATA_DIR, ensure_all

PART_DIR = REPORT_DIR / "step7_parts"
PUBLISHED_MRR = {
    "adrenal_gland": 0.83,
    "anemia": 0.458,
    "cardiovascular": 0.23,
    "cell_proliferation": 0.61,
    "mental_health": 0.361,
}


def connected_within_two(adjacency, head: int, tail: int) -> bool:
    if tail in adjacency[head].indices:
        return True
    head_neighbors = set(adjacency[head].indices)
    tail_neighbors = set(adjacency[tail].indices)
    return bool(head_neighbors & tail_neighbors)


def construction_counts(task: TaskData) -> dict:
    train1_nodes = {node for head, _, tail in task.train1 for node in (head, tail)}
    train2_nodes = {node for head, _, tail in task.train2 for node in (head, tail)}
    output = {"relations": {}}
    for relation in DRUG_RELATIONS:
        test = [triple for triple in task.test if triple[1] == relation]
        if not test:
            continue
        diseases = sorted({tail for _, _, tail in test})
        pair_flags = []
        for head, _, tail in test:
            head_id = task.node2id[head]
            tail_id = task.node2id[tail]
            pair_flags.append(
                {
                    "h": head,
                    "t": tail,
                    "train1_2hop": connected_within_two(task.adj_train1, head_id, tail_id),
                    "all_2hop": connected_within_two(task.adj_all, head_id, tail_id),
                }
            )
        output["relations"][relation] = {
            "n_test": len(test),
            "n_diseases": len(diseases),
            "diseases_in_train1": sum(node in train1_nodes for node in diseases),
            "diseases_in_train2": sum(node in train2_nodes for node in diseases),
            "leaked_diseases": [node for node in diseases if node in train2_nodes],
            "train1_2hop_pairs": sum(row["train1_2hop"] for row in pair_flags),
            "all_2hop_pairs": sum(row["all_2hop"] for row in pair_flags),
            "pair_flags": pair_flags,
        }
    return output


def stratified_metrics(task: TaskData, split: str, counts: dict) -> tuple[dict, list[dict]]:
    output = {}
    raw_rows = []
    for relation in DRUG_RELATIONS:
        if relation not in counts["relations"]:
            continue
        test = [triple for triple in task.test if triple[1] == relation]
        flags = counts["relations"][relation]["pair_flags"]
        leaked = set(counts["relations"][relation]["leaked_diseases"])
        strata = {
            "leaked_diseases": [triple for triple in test if triple[2] in leaked],
            "clean_diseases": [triple for triple in test if triple[2] not in leaked],
        }
        for key in ("train1_2hop", "all_2hop"):
            positive = {(row["h"], row["t"]) for row in flags if row[key]}
            strata[f"{key}_yes"] = [
                triple for triple in test if (triple[0], triple[2]) in positive
            ]
            strata[f"{key}_no"] = [
                triple for triple in test if (triple[0], triple[2]) not in positive
            ]
        relation_output = {}
        for feature in ("genes", "neighbors"):
            similarity = PrimeKGSimilarity(task, relation=relation, feature=feature)
            score_tail, score_head = similarity.scorers(similarity.weights(k=10))
            for stratum, subset in strata.items():
                if not subset:
                    relation_output[f"{feature}_{stratum}"] = {"status": "empty_stratum"}
                    continue
                candidates = relation_drug_candidates(task, split, relation)
                triple_result, triple_rows = evaluate_triples(
                    task, subset, score_tail, score_head
                )
                disease_result, disease_rows = disease_metrics(
                    task, subset, score_head, candidates, filtered=True
                )
                relation_output[f"{feature}_{stratum}"] = {
                    "n_test": len(subset),
                    "triple": triple_result,
                    "disease": disease_result,
                }
                for row in triple_rows:
                    raw_rows.append(
                        {
                            "kind": "triple",
                            "feature": feature,
                            "stratum": stratum,
                            **row,
                        }
                    )
                for row in disease_rows:
                    raw_rows.append(
                        {
                            "kind": "disease_filtered",
                            "feature": feature,
                            "stratum": stratum,
                            "relation": relation,
                            **row,
                        }
                    )
        output[relation] = relation_output
    return output, raw_rows


def trace_first_leak() -> dict:
    for split in PRIMEKG_SPLITS[1:]:
        task = TaskData(EXT_DIR / "primekg" / f"{split}_42")
        train2_nodes = {node for head, _, tail in task.train2 for node in (head, tail)}
        test_diseases = sorted({tail for _, _, tail in task.test})
        leaked = next((node for node in test_diseases if node in train2_nodes), None)
        if leaked is None:
            continue
        trace = {
            "split": split,
            "seed": 42,
            "node_id": leaked,
            "node_name": task.name(task.node2id[leaked]),
            "train2_examples": [
                triple for triple in task.train2 if leaked in (triple[0], triple[2])
            ][:5],
            "test_examples": [
                triple for triple in task.test if leaked in (triple[0], triple[2])
            ][:5],
            "cached_csv_examples": {},
        }
        split_dir = DATA_DIR / f"{split}_42"
        for filename in ("train.csv", "valid.csv", "test.csv"):
            examples = []
            with (split_dir / filename).open("r", encoding="utf-8", newline="") as handle:
                for row in csv.DictReader(handle):
                    node_ids = {
                        row.get("x_idx"),
                        row.get("y_idx"),
                        row.get("x_index"),
                        row.get("y_index"),
                    }
                    if leaked in node_ids:
                        examples.append(row)
                        if len(examples) == 3:
                            break
            trace["cached_csv_examples"][filename] = examples
        trace["mechanism"] = {
            "create_fold": (
                "Disease-area branch selects cached train_val and test, then "
                "random_fold resplits only train_val."
            ),
            "random_fold": (
                "Relation-wise sampling can retain other edges touching a test "
                "disease in train or validation."
            ),
            "process_disease_area_split": (
                "Filters reverse test edges by disease list but does not purge "
                "train2 disease nodes."
            ),
        }
        return trace
    return {"status": "no leaked disease found"}


def correlation_summary(x: list[float], y: list[float]) -> dict:
    point = float(np.corrcoef(x, y)[0, 1])
    rng = np.random.default_rng(42)
    values = []
    for _ in range(1000):
        indices = rng.integers(0, len(x), size=len(x))
        if np.std(np.asarray(x)[indices]) == 0 or np.std(np.asarray(y)[indices]) == 0:
            continue
        values.append(float(np.corrcoef(np.asarray(x)[indices], np.asarray(y)[indices])[0, 1]))
    low, high = np.percentile(values, [2.5, 97.5])
    return {
        "pearson": point,
        "ci_lo": float(low),
        "ci_hi": float(high),
        "n_bootstrap": len(values),
    }


def run_e5(only: str | None, resume: bool, dry_run: bool) -> dict:
    jobs = [(split, seed) for split in PRIMEKG_SPLITS[1:] for seed in SEEDS]
    if only:
        jobs = [job for job in jobs if f"{job[0]}:{job[1]}" == only]
    if dry_run:
        return {"stage": "e5", "jobs": [{"split": s, "seed": seed} for s, seed in jobs]}
    combined = {"stage": "e5", "jobs": [], "named_leak_trace": trace_first_leak()}
    for split, seed in jobs:
        part_path = PART_DIR / f"e5_{split}_{seed}.json"
        row_path = ROW_DIR / f"e5_{split}_{seed}.jsonl.gz"
        if resume and part_path.exists() and row_path.exists():
            combined["jobs"].append(json.loads(part_path.read_text(encoding="utf-8")))
            continue
        task = TaskData(EXT_DIR / "primekg" / f"{split}_{seed}")
        counts = construction_counts(task)
        strata, rows = stratified_metrics(task, split, counts)
        result = {"split": split, "seed": seed, "construction": counts, "strata": strata}
        write_json(part_path, result)
        append_jsonl_gz(row_path, rows)
        combined["jobs"].append(result)
        print(f"E5 {split} seed={seed} complete", flush=True)
    correlations = {}
    for measure in ("diseases_in_train2", "train1_2hop_pairs", "all_2hop_pairs"):
        x = []
        y = []
        for split in PUBLISHED_MRR:
            split_jobs = [job for job in combined["jobs"] if job["split"] == split]
            values = []
            for job in split_jobs:
                relation = job["construction"]["relations"]["indication"]
                if measure == "diseases_in_train2":
                    values.append(relation[measure] / relation["n_diseases"])
                else:
                    values.append(relation[measure] / relation["n_test"])
            if values:
                x.append(float(np.mean(values)))
                y.append(PUBLISHED_MRR[split])
        if len(x) >= 2:
            correlations[measure] = {
                "x": x,
                "published_mrr": y,
                **correlation_summary(x, y),
                "n_areas": len(x),
            }
    combined["leakage_correlations"] = correlations
    return combined


def run_e10(dry_run: bool) -> dict:
    if dry_run:
        return {"stage": "e10", "tasks": ["synleth", "primekg", "PC_KEGG_0602"]}
    output = {"stage": "e10", "synleth": {}, "primekg": {}, "gene_function": {}}
    for threshold in ("00", "03"):
        task = TaskData(EXT_DIR / "synleth" / f"transductive_thr{threshold}")
        train1_sl = [triple for triple in task.train1 if triple[1] == "SL_GsG"]
        train2_pairs = {(head, tail) for head, _, tail in task.train2}
        exact = sum((head, tail) in train2_pairs for head, _, tail in train1_sl)
        reciprocal = sum((tail, head) in train2_pairs for head, _, tail in train1_sl)
        output["synleth"][f"thr{threshold}"] = {
            "train1_sl_edges": len(train1_sl),
            "train2_sl_edges": len(task.train2),
            "exact_duplicates": exact,
            "reciprocal_duplicates": reciprocal,
            "exact_or_reciprocal_fraction": (exact + reciprocal) / len(train1_sl),
        }
    for split in PRIMEKG_SPLITS:
        for seed in SEEDS:
            task = TaskData(EXT_DIR / "primekg" / f"{split}_{seed}")
            contaminated = [triple for triple in task.train1 if triple[1] in DRUG_RELATIONS]
            output["primekg"][f"{split}_{seed}"] = {
                "train1_drug_disease_edges": len(contaminated),
                "relation_counts": {
                    relation: sum(triple[1] == relation for triple in contaminated)
                    for relation in DRUG_RELATIONS
                },
            }
    task = TaskData(EXT_DIR / "PC_KEGG_0602")
    train2_exact = set(task.train2)
    train2_pairs = {(head, tail) for head, _, tail in task.train2}
    exact = sum(triple in train2_exact for triple in task.train1)
    pair_overlap = sum((head, tail) in train2_pairs for head, _, tail in task.train1)
    output["gene_function"] = {
        "train1_edges": len(task.train1),
        "train2_edges": len(task.train2),
        "exact_duplicates": exact,
        "same_pair_duplicates": pair_overlap,
        "same_pair_fraction_of_train2": pair_overlap / len(task.train2),
    }
    return output


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", choices=["e5", "e10", "all"], default="all")
    parser.add_argument("--only")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    if not args.dry_run:
        ensure_all(dry_run=False)
    outputs = {}
    for stage in ("e5", "e10") if args.stage == "all" else (args.stage,):
        result = run_e5(args.only, args.resume, args.dry_run) if stage == "e5" else run_e10(
            args.dry_run
        )
        if args.dry_run:
            outputs[stage] = result
        else:
            path = REPORT_DIR / f"step7_{stage}_leakage_contamination.json"
            write_json(path, result)
            outputs[stage] = str(path)
    print(json.dumps(outputs, indent=2), flush=True)


if __name__ == "__main__":
    main()
