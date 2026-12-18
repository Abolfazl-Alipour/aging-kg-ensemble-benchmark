#!/usr/bin/env python3
"""Run E1 multi-seed PrimeKG nulls and the E2 top-k robustness sweep."""

from __future__ import annotations

import argparse
import json
import time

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
    compute_ppr,
    degree_scorers,
    disease_metrics,
    evaluate_triples,
    relation_drug_candidates,
    write_json,
)
from audit_splits import ensure_all

PART_DIR = REPORT_DIR / "step5_parts"


def evaluate_method(
    task: TaskData,
    split: str,
    relation: str,
    score_tail,
    score_head,
) -> tuple[dict, list[dict], dict[str, list[dict]]]:
    test = [triple for triple in task.test if triple[1] == relation]
    triple_result, triple_rows = evaluate_triples(task, test, score_tail, score_head)
    candidates = relation_drug_candidates(task, split, relation)
    filtered_result, filtered_rows = disease_metrics(
        task, test, score_head, candidates, filtered=True
    )
    unfiltered_result, unfiltered_rows = disease_metrics(
        task, test, score_head, candidates, filtered=False
    )
    result = {
        "triple": triple_result,
        "disease_filtered": filtered_result,
        "disease_unfiltered": unfiltered_result,
    }
    row_sets = {"filtered": filtered_rows, "unfiltered": unfiltered_rows}
    return result, triple_rows, row_sets


def evaluate_primekg(
    split: str,
    seed: int,
    topk_specs: list[dict] | None,
    include_core: bool,
) -> tuple[dict, list[dict]]:
    task_path = EXT_DIR / "primekg" / f"{split}_{seed}"
    task = TaskData(task_path, name=f"{split}_{seed}")
    results = {"split": split, "seed": seed, "relations": {}}
    raw_rows = []
    all_sources = set()
    for head, _, tail in task.test:
        all_sources.update([task.node2id[head], task.node2id[tail]])
    ppr = compute_ppr(task.adj_all, all_sources) if include_core else {}
    for relation in DRUG_RELATIONS:
        test = [triple for triple in task.test if triple[1] == relation]
        if not test:
            continue
        relation_results = {}
        methods = []
        if include_core:
            methods.extend(
                [
                    ("degree_train1_plus_train2", *degree_scorers(task.degree_all)),
                    ("degree_train1_only", *degree_scorers(task.degree_train1)),
                    ("degree_train2_only", *degree_scorers(task.degree_train2)),
                    (
                        "degree_train1_plus_train2_raw_multiedge",
                        *degree_scorers(task.degree_all_raw),
                    ),
                    (
                        "ppr_alpha015",
                        lambda head, rel: ppr[head],
                        lambda tail, rel: ppr[tail],
                    ),
                ]
            )
        similarities = {}
        for spec in topk_specs or []:
            feature = spec["feature"]
            if feature not in similarities:
                similarities[feature] = PrimeKGSimilarity(task, relation=relation, feature=feature)
            similarity = similarities[feature]
            weights = similarity.weights(k=spec["k"], binary=spec.get("binary", False))
            methods.append((spec["name"], *similarity.scorers(weights)))
        for method_name, score_tail, score_head in methods:
            start = time.time()
            result, triple_rows, disease_rows = evaluate_method(
                task, split, relation, score_tail, score_head
            )
            result["runtime_seconds"] = time.time() - start
            relation_results[method_name] = result
            for row in triple_rows:
                raw_rows.append(
                    {
                        "kind": "triple",
                        "split": split,
                        "seed": seed,
                        "relation": relation,
                        "method": method_name,
                        **row,
                    }
                )
            for filter_mode, rows in disease_rows.items():
                for row in rows:
                    raw_rows.append(
                        {
                            "kind": f"disease_{filter_mode}",
                            "split": split,
                            "seed": seed,
                            "method": method_name,
                            **row,
                        }
                    )
            print(
                f"{split} seed={seed} {relation} {method_name} "
                f"finished in {result['runtime_seconds']:.1f}s",
                flush=True,
            )
        results["relations"][relation] = relation_results
    return results, raw_rows


def baseline_comparison(split: str, results: dict) -> dict:
    baseline_path = REPORT_DIR / "step2_null_scores.json"
    if seed_is_not_baseline(results) or not baseline_path.exists():
        return {}
    baseline = json.loads(baseline_path.read_text(encoding="utf-8"))
    key = f"primekg_{split}_indication"
    if key not in baseline:
        return {}
    method_map = {
        "degree_train2_only": "null_a_degree_train2_only",
        "ppr_alpha015": "null_b_ppr_alpha015",
        "top10_genes_weighted": "null_c_top10_similar_diseases_shared_train1_genes",
        "top10_neighbors_weighted": "null_c_top10_similar_diseases_shared_train1_neighbors",
    }
    comparison = {}
    indication = results["relations"].get("indication", {})
    for new_name, old_name in method_map.items():
        if new_name not in indication or old_name not in baseline[key]:
            continue
        new_value = indication[new_name]["triple"]["filtered"]["head_pred_t_to_h"]["mrr"]["pt"]
        old_value = baseline[key][old_name]["filtered"]["head_pred_t_to_h"]["mrr"]["pt"]
        comparison[new_name] = {
            "baseline_mrr": old_value,
            "corrected_mrr": new_value,
            "difference": new_value - old_value,
        }
    return comparison


def seed_is_not_baseline(results: dict) -> bool:
    return results["seed"] != 42


def run_stage(stage: str, only: str | None, resume: bool, dry_run: bool) -> dict:
    jobs = []
    for split in PRIMEKG_SPLITS:
        seeds = SEEDS if stage == "e1" else [42, 2011]
        for seed in seeds:
            if only and f"{split}:{seed}" != only:
                continue
            jobs.append((split, seed))
    if dry_run:
        return {"stage": stage, "jobs": [{"split": split, "seed": seed} for split, seed in jobs]}
    combined = {"stage": stage, "jobs": []}
    for split, seed in jobs:
        part_path = PART_DIR / f"{stage}_{split}_{seed}.json"
        row_path = ROW_DIR / f"{stage}_{split}_{seed}.jsonl.gz"
        if resume and part_path.exists() and row_path.exists():
            part = json.loads(part_path.read_text(encoding="utf-8"))
            combined["jobs"].append(part)
            print(f"Resume: loaded {part_path}", flush=True)
            continue
        if stage == "e1":
            specs = [
                {"name": "top10_genes_weighted", "feature": "genes", "k": 10},
                {"name": "top10_neighbors_weighted", "feature": "neighbors", "k": 10},
            ]
            part, raw_rows = evaluate_primekg(split, seed, specs, include_core=True)
        else:
            specs = []
            for feature in ("genes", "neighbors"):
                for k in (5, 10, 20, 50, "all"):
                    specs.append(
                        {
                            "name": f"top{k}_{feature}_weighted",
                            "feature": feature,
                            "k": k,
                            "binary": False,
                        }
                    )
                    specs.append(
                        {
                            "name": f"top{k}_{feature}_binary",
                            "feature": feature,
                            "k": k,
                            "binary": True,
                        }
                    )
            part, raw_rows = evaluate_primekg(split, seed, specs, include_core=False)
        if stage == "e1":
            part["baseline_comparison"] = baseline_comparison(split, part)
        write_json(part_path, part)
        append_jsonl_gz(row_path, raw_rows)
        combined["jobs"].append(part)
    return combined


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", choices=["e1", "e2", "all"], default="all")
    parser.add_argument("--only", help="One job in split:seed form")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    if not args.dry_run:
        ensure_all(dry_run=False)
    stages = ["e1", "e2"] if args.stage == "all" else [args.stage]
    outputs = {}
    for stage in stages:
        result = run_stage(stage, args.only, args.resume, args.dry_run)
        if not args.dry_run:
            output = REPORT_DIR / f"step5_{stage}_multiseed_topk.json"
            write_json(output, result)
            outputs[stage] = str(output)
        else:
            outputs[stage] = result
    print(json.dumps(outputs, indent=2), flush=True)


if __name__ == "__main__":
    main()
