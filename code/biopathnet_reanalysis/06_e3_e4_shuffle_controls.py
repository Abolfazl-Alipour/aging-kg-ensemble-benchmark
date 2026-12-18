#!/usr/bin/env python3
"""Run E3 PrimeKG graph controls and E4 negative controls on other tasks."""

from __future__ import annotations

import argparse
import json
import time

from audit_common import (
    BIOPATHNET_DIR,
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
    degree_signature,
    disease_metrics,
    double_edge_shuffle,
    evaluate_synleth,
    evaluate_triples,
    relation_drug_candidates,
    write_json,
)
from audit_splits import ensure_all

PART_DIR = REPORT_DIR / "step6_parts"
BASE_SEED = 20261102


def primekg_method(task, split, relation, score_tail, score_head):
    test = [triple for triple in task.test if triple[1] == relation]
    triple_result, triple_rows = evaluate_triples(task, test, score_tail, score_head)
    candidates = relation_drug_candidates(task, split, relation)
    disease_result, disease_rows = disease_metrics(
        task, test, score_head, candidates, filtered=True
    )
    unfiltered_result, unfiltered_rows = disease_metrics(
        task, test, score_head, candidates, filtered=False
    )
    result = {
        "triple": triple_result,
        "disease_filtered": disease_result,
        "disease_unfiltered": unfiltered_result,
    }
    return result, triple_rows, disease_rows, unfiltered_rows


def evaluate_primekg_control(
    original: TaskData,
    split: str,
    seed: int,
    control: str,
    replicate: int,
) -> tuple[dict, list[dict]]:
    control_seed = BASE_SEED + seed * 1000 + replicate * 10
    if control == "train2_shuffle":
        shuffled, audit = double_edge_shuffle(
            original.train2, DRUG_RELATIONS, seed=control_seed + 1
        )
        task = original.with_training(original.train1, shuffled)
        before = degree_signature(original.train2, DRUG_RELATIONS)
        after = degree_signature(task.train2, DRUG_RELATIONS)
        assert before == after
    elif control == "train1_disease_protein_shuffle":
        shuffled, audit = double_edge_shuffle(
            original.train1, ["disease_protein"], seed=control_seed + 2
        )
        task = original.with_training(shuffled, original.train2)
        before = degree_signature(original.train1, ["disease_protein"])
        after = degree_signature(task.train1, ["disease_protein"])
        assert before == after
    elif control == "random_donor":
        task = original
        audit = {"seed": control_seed + 3, "random_donor_count": 10}
    else:
        raise ValueError(f"Unknown control {control}")
    output = {
        "split": split,
        "seed": seed,
        "control": control,
        "replicate": replicate,
        "audit": audit,
        "relations": {},
    }
    raw_rows = []
    for relation in DRUG_RELATIONS:
        if not any(triple[1] == relation for triple in task.test):
            continue
        relation_results = {}
        for feature in ("genes", "neighbors"):
            similarity = PrimeKGSimilarity(task, relation=relation, feature=feature)
            if control == "random_donor":
                if feature == "neighbors":
                    weights = similarity.random_weights(seed=control_seed + 3, k=10)
                    method_name = "random10_donors"
                else:
                    continue
            else:
                weights = similarity.weights(k=10)
                method_name = f"top10_{feature}_weighted"
            score_tail, score_head = similarity.scorers(weights)
            result, triple_rows, disease_rows, unfiltered_rows = primekg_method(
                task, split, relation, score_tail, score_head
            )
            relation_results[method_name] = result
            for row in triple_rows:
                raw_rows.append(
                    {
                        "kind": "triple",
                        "control": control,
                        "replicate": replicate,
                        "relation": relation,
                        "method": method_name,
                        **row,
                    }
                )
            for mode, rows in (("filtered", disease_rows), ("unfiltered", unfiltered_rows)):
                for row in rows:
                    raw_rows.append(
                        {
                            "kind": f"disease_{mode}",
                            "control": control,
                            "replicate": replicate,
                            "method": method_name,
                            **row,
                        }
                    )
        output["relations"][relation] = relation_results
    return output, raw_rows


def run_e3(only: str | None, resume: bool, dry_run: bool, seeds: list[int] | None = None) -> dict:
    jobs = [(split, seed) for split in PRIMEKG_SPLITS for seed in SEEDS]
    if seeds:
        jobs = [job for job in jobs if job[1] in seeds]
    if only:
        jobs = [job for job in jobs if f"{job[0]}:{job[1]}" == only]
    if dry_run:
        return {"stage": "e3", "jobs": [{"split": s, "seed": seed} for s, seed in jobs]}
    combined = {"stage": "e3", "jobs": []}
    for split, seed in jobs:
        part_path = PART_DIR / f"e3_{split}_{seed}.json"
        row_path = ROW_DIR / f"e3_{split}_{seed}.jsonl.gz"
        if resume and part_path.exists() and row_path.exists():
            combined["jobs"].append(json.loads(part_path.read_text(encoding="utf-8")))
            continue
        original = TaskData(EXT_DIR / "primekg" / f"{split}_{seed}")
        job_result = {"split": split, "seed": seed, "controls": []}
        job_rows = []
        for control in ("train2_shuffle", "train1_disease_protein_shuffle", "random_donor"):
            for replicate in range(5):
                start = time.time()
                result, rows = evaluate_primekg_control(
                    original, split, seed, control, replicate
                )
                result["runtime_seconds"] = time.time() - start
                job_result["controls"].append(result)
                job_rows.extend(rows)
                print(
                    f"E3 {split} seed={seed} {control} rep={replicate} "
                    f"finished in {result['runtime_seconds']:.1f}s",
                    flush=True,
                )
        write_json(part_path, job_result)
        append_jsonl_gz(row_path, job_rows)
        combined["jobs"].append(job_result)
    return combined


def generic_method(task, method_name, ppr=None):
    if method_name == "degree_train1_plus_train2":
        return degree_scorers(task.degree_all)
    if method_name == "degree_train1_only":
        return degree_scorers(task.degree_train1)
    if method_name == "degree_train2_only":
        return degree_scorers(task.degree_train2)
    if method_name == "ppr_alpha015":
        return lambda head, relation: ppr[head], lambda tail, relation: ppr[tail]
    raise ValueError(method_name)


def run_e4_task(task_name: str, task: TaskData, resume: bool) -> tuple[dict, list[dict]]:
    relations = sorted({relation for _, relation, _ in task.train2})
    output = {"task": task_name, "replicates": []}
    all_rows = []
    is_sl = task_name.startswith("synleth")
    for replicate in range(5):
        part_path = PART_DIR / f"e4_{task_name}_{replicate}.json"
        if resume and part_path.exists():
            output["replicates"].append(json.loads(part_path.read_text(encoding="utf-8")))
            continue
        start = time.time()
        shuffled, audit = double_edge_shuffle(
            task.train2, relations, seed=BASE_SEED + 500000 + replicate
        )
        controlled = task.with_training(task.train1, shuffled)
        assert degree_signature(task.train2, relations) == degree_signature(
            controlled.train2, relations
        )
        sources = {
            controlled.node2id[node]
            for head, _, tail in controlled.test
            for node in (head, tail)
        }
        ppr = compute_ppr(controlled.adj_all, sources)
        replicate_result = {
            "replicate": replicate,
            "audit": audit,
            "methods": {},
        }
        for method_name in (
            "degree_train1_plus_train2",
            "degree_train1_only",
            "degree_train2_only",
            "ppr_alpha015",
        ):
            score_tail, score_head = generic_method(controlled, method_name, ppr)
            triple_result, triple_rows = evaluate_triples(
                controlled, controlled.test, score_tail, score_head
            )
            method_result = {"triple": triple_result}
            if is_sl:
                sl_result, sl_rows = evaluate_synleth(
                    controlled, lambda query, fn=score_tail: fn(query, "SL_GsG")
                )
                method_result["synleth"] = sl_result
                for row in sl_rows:
                    all_rows.append(
                        {
                            "kind": "synleth",
                            "replicate": replicate,
                            "method": method_name,
                            **row,
                        }
                    )
            for row in triple_rows:
                all_rows.append(
                    {
                        "kind": "triple",
                        "replicate": replicate,
                        "method": method_name,
                        **row,
                    }
                )
            replicate_result["methods"][method_name] = method_result
        replicate_result["runtime_seconds"] = time.time() - start
        write_json(part_path, replicate_result)
        output["replicates"].append(replicate_result)
        print(f"E4 {task_name} rep={replicate} complete", flush=True)
    return output, all_rows


def run_original_task(task_name: str, task: TaskData) -> tuple[dict, list[dict]]:
    sources = {task.node2id[node] for head, _, tail in task.test for node in (head, tail)}
    ppr = compute_ppr(task.adj_all, sources)
    output = {"task": task_name, "methods": {}}
    rows = []
    for method_name in (
        "degree_train1_plus_train2",
        "degree_train1_only",
        "degree_train2_only",
        "ppr_alpha015",
    ):
        score_tail, score_head = generic_method(task, method_name, ppr)
        triple_result, triple_rows = evaluate_triples(task, task.test, score_tail, score_head)
        output["methods"][method_name] = {"triple": triple_result}
        rows.extend({"method": method_name, "kind": "triple", **row} for row in triple_rows)
        if task_name.startswith("synleth"):
            sl_result, sl_rows = evaluate_synleth(
                task, lambda query, fn=score_tail: fn(query, "SL_GsG")
            )
            output["methods"][method_name]["synleth"] = sl_result
            rows.extend({"method": method_name, "kind": "synleth", **row} for row in sl_rows)
    return output, rows


def run_e4(only: str | None, resume: bool, dry_run: bool) -> dict:
    tasks = {
        "PC_KEGG_0602": EXT_DIR / "PC_KEGG_0602",
        "synleth_transductive_thr00": EXT_DIR / "synleth" / "transductive_thr00",
        "synleth_transductive_thr03": EXT_DIR / "synleth" / "transductive_thr03",
        "lnctardppi": BIOPATHNET_DIR / "data" / "lnctardppi",
    }
    if only:
        tasks = {only: tasks[only]}
    if dry_run:
        return {"stage": "e4", "tasks": list(tasks)}
    combined = {"stage": "e4", "tasks": [], "baseline_tasks": []}
    for task_name, path in tasks.items():
        baseline_path = PART_DIR / f"e4_original_{task_name}.json"
        baseline_rows_path = ROW_DIR / f"e4_original_{task_name}.jsonl.gz"
        if resume and baseline_path.exists() and baseline_rows_path.exists():
            baseline = json.loads(baseline_path.read_text(encoding="utf-8"))
        else:
            baseline, baseline_rows = run_original_task(task_name, TaskData(path))
            write_json(baseline_path, baseline)
            append_jsonl_gz(baseline_rows_path, baseline_rows)
        combined["baseline_tasks"].append(baseline)
        row_path = ROW_DIR / f"e4_{task_name}.jsonl.gz"
        result, rows = run_e4_task(task_name, TaskData(path), resume)
        if not resume or not row_path.exists():
            append_jsonl_gz(row_path, rows)
        combined["tasks"].append(result)
    return combined


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", choices=["e3", "e4", "all"], default="all")
    parser.add_argument("--only")
    parser.add_argument("--seeds", type=int, nargs="+")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    if not args.dry_run:
        ensure_all(dry_run=False)
    outputs = {}
    for stage in ("e3", "e4") if args.stage == "all" else (args.stage,):
        result = (
            run_e3(args.only, args.resume, args.dry_run, args.seeds)
            if stage == "e3"
            else run_e4(args.only, args.resume, args.dry_run)
        )
        if args.dry_run:
            outputs[stage] = result
        else:
            path = REPORT_DIR / f"step6_{stage}_shuffle_controls.json"
            write_json(path, result)
            outputs[stage] = str(path)
    print(json.dumps(outputs, indent=2), flush=True)


if __name__ == "__main__":
    main()
