#!/usr/bin/env python3
"""Construct and evaluate the KR4SL inductive synthetic-lethality benchmarks."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from audit_common import (
    EXT_DIR,
    REPORT_DIR,
    ROW_DIR,
    TaskData,
    append_jsonl_gz,
    compute_ppr,
    degree_scorers,
    evaluate_synleth,
    evaluate_triples,
    sha256_file,
    write_json,
)

KR4SL_DIR = EXT_DIR / "KR4SL" / "data" / "inductive"
OUTPUT_ROOT = EXT_DIR / "synleth"
EXPECTED = {
    "00": {
        "training_train1": 223709,
        "training_train2": 3314,
        "training_valid": 3319,
        "inference_train1": 156446,
        "inference_test": 4014,
    },
    "03": {
        "training_train1": 223171,
        "training_train2": 2873,
        "training_valid": 2876,
        "inference_train1": 156175,
        "inference_test": 3652,
    },
}


def load_space_triples(path: Path) -> list[tuple[str, str, str]]:
    triples = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            parts = line.rstrip("\r\n").split(" ")
            if len(parts) >= 3:
                triples.append((parts[0], parts[1], parts[2]))
    return triples


def deduplicate_reciprocal(triples: list[tuple[str, str, str]]) -> list[tuple[str, str, str]]:
    seen = set()
    output = []
    for head, relation, tail in triples:
        key = tuple(sorted([head, tail, relation]))
        if key in seen:
            continue
        seen.add(key)
        output.append((head, relation, tail))
    return output


def low_confidence_pairs() -> dict[str, set[str]]:
    path = EXT_DIR / "synleth" / "Human_SL.csv"
    listed = set()
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            if float(row["r.statistic_score"]) < 0.3:
                listed.add(f"{row['n1.name']}_{row['n2.name']}")
    both = listed | {f"{tail}_{head}" for head, tail in (pair.split("_", 1) for pair in listed)}
    return {"listed": listed, "both": both}


def filter_threshold(triples, threshold: str, low_pairs: dict[str, set[str]], listed_only=False):
    if threshold == "00":
        return list(triples)
    pairs = low_pairs["listed"] if listed_only else low_pairs["both"]
    return [
        (head, relation, tail)
        for head, relation, tail in triples
        if relation != "SL_GsG" or f"{head}_{tail}" not in pairs
    ]


def write_tsv(path: Path, triples) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "".join("\t".join(triple) + "\n" for triple in triples), encoding="utf-8"
    )


def write_entities(directory: Path, entity_path: Path) -> None:
    types = set()
    rows = []
    with entity_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            parts = line.rstrip("\r\n").split(" ")
            if len(parts) >= 3:
                rows.append(parts)
                types.add(parts[2])
    type_ids = {node_type: index for index, node_type in enumerate(sorted(types))}
    (directory / "entity_names.txt").write_text(
        "".join(f"{row[0]}\t{row[0]}\n" for row in rows), encoding="utf-8"
    )
    (directory / "entity_types.txt").write_text(
        "".join(f"{row[0]}\t{type_ids[row[2]]}\n" for row in rows), encoding="utf-8"
    )


def build_one(threshold: str, low_pairs: dict[str, set[str]]) -> dict:
    training_dir = OUTPUT_ROOT / f"inductive_thr{threshold}_training"
    inference_dir = OUTPUT_ROOT / f"inductive_thr{threshold}_inference"
    marker = inference_dir / "complete.json"
    if marker.exists():
        return json.loads(marker.read_text(encoding="utf-8"))
    train_graph = filter_threshold(
        load_space_triples(KR4SL_DIR / "SL" / "train.txt"), threshold, low_pairs
    )
    # KR4SL load_data.py assigns valid_filtered to tra_train and test_filtered to validation.
    supervision = deduplicate_reciprocal(
        filter_threshold(
            load_space_triples(KR4SL_DIR / "SL" / "valid_filtered.txt"),
            threshold,
            low_pairs,
        )
    )
    valid = deduplicate_reciprocal(
        filter_threshold(
            load_space_triples(KR4SL_DIR / "SL" / "test_filtered.txt"),
            threshold,
            low_pairs,
        )
    )
    inference_graph = filter_threshold(
        load_space_triples(KR4SL_DIR / "SL_ind" / "train.txt"), threshold, low_pairs
    )
    test = filter_threshold(
        load_space_triples(KR4SL_DIR / "SL_ind" / "test_filtered.txt"),
        threshold,
        low_pairs,
    )
    inference_valid = filter_threshold(
        load_space_triples(KR4SL_DIR / "SL_ind" / "valid_filtered.txt"),
        threshold,
        low_pairs,
    )
    for directory, train1, train2, valid_rows, test_rows in (
        (training_dir, train_graph, supervision, valid, []),
        (inference_dir, inference_graph, [], inference_valid, test),
    ):
        write_tsv(directory / "train1.txt", train1)
        write_tsv(directory / "train2.txt", train2)
        write_tsv(directory / "valid.txt", valid_rows)
        write_tsv(directory / "test.txt", test_rows)
    write_entities(training_dir, KR4SL_DIR / "SL" / "entities.txt")
    write_entities(inference_dir, KR4SL_DIR / "SL_ind" / "entities.txt")
    counts = {
        "training_train1": len(train_graph),
        "training_train2": len(supervision),
        "training_valid": len(valid),
        "inference_train1": len(inference_graph),
        "inference_valid": len(inference_valid),
        "inference_test": len(test),
    }
    mismatches = []
    for key, expected in EXPECTED[threshold].items():
        if counts[key] != expected and key != "inference_test":
            raise AssertionError(f"{threshold} {key}: got {counts[key]}, expected {expected}")
        if counts[key] != expected:
            mismatches.append({"field": key, "actual": counts[key], "expected": expected})
    manifest = {
        "threshold": threshold,
        "counts": counts,
        "expected_counts": EXPECTED[threshold],
        "count_mismatches": mismatches,
        "construction_status": "count_mismatch" if mismatches else "verified",
        "training_dir": str(training_dir),
        "inference_dir": str(inference_dir),
        "inputs": {
            str(path): sha256_file(path)
            for path in (
                KR4SL_DIR / "SL" / "train.txt",
                KR4SL_DIR / "SL" / "test_filtered.txt",
                KR4SL_DIR / "SL" / "valid_filtered.txt",
                KR4SL_DIR / "SL_ind" / "train.txt",
                KR4SL_DIR / "SL_ind" / "test_filtered.txt",
                KR4SL_DIR / "SL_ind" / "valid_filtered.txt",
            )
        },
    }
    write_json(marker, manifest)
    return manifest


def evaluate_one(threshold: str) -> tuple[dict, list[dict]]:
    manifest = build_one(threshold, low_confidence_pairs())
    task = TaskData(OUTPUT_ROOT / f"inductive_thr{threshold}_inference")
    sources = {task.node2id[node] for head, _, tail in task.test for node in (head, tail)}
    ppr = compute_ppr(task.adj_all, sources)
    shared = {node: (task.adj_all[node] @ task.adj_all).toarray().ravel() for node in sources}
    methods = {
        "degree_train1_only": degree_scorers(task.degree_train1),
        "degree_train2_only_unseen_zero": degree_scorers(task.degree_train2),
        "ppr_alpha015": (
            lambda head, relation: ppr[head],
            lambda tail, relation: ppr[tail],
        ),
        "shared_neighbors": (
            lambda head, relation: shared[head],
            lambda tail, relation: shared[tail],
        ),
    }
    output = {"threshold": threshold, "manifest": manifest, "methods": {}}
    raw_rows = []
    for method_name, (score_tail, score_head) in methods.items():
        triple_result, triple_rows = evaluate_triples(task, task.test, score_tail, score_head)
        sl_result, sl_rows = evaluate_synleth(
            task, lambda query, fn=score_tail: fn(query, "SL_GsG")
        )
        output["methods"][method_name] = {"triple": triple_result, "synleth": sl_result}
        raw_rows.extend({"method": method_name, "kind": "triple", **row} for row in triple_rows)
        raw_rows.extend({"method": method_name, "kind": "synleth", **row} for row in sl_rows)
    return output, raw_rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", choices=["00", "03"])
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    thresholds = [args.only] if args.only else ["00", "03"]
    if args.dry_run:
        print(json.dumps({"thresholds": thresholds, "expected_counts": EXPECTED}, indent=2))
        return
    low_pairs = low_confidence_pairs()
    for threshold in thresholds:
        manifest = build_one(threshold, low_pairs)
        print(json.dumps(manifest["counts"], sort_keys=True), flush=True)
        result, rows = evaluate_one(threshold)
        write_json(REPORT_DIR / f"step10_e11_inductive_thr{threshold}.json", result)
        append_jsonl_gz(ROW_DIR / f"step10_e11_inductive_thr{threshold}.jsonl.gz", rows)


if __name__ == "__main__":
    main()
