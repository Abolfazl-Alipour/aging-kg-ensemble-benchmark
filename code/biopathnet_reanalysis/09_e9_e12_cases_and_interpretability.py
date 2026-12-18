#!/usr/bin/env python3
"""Run E9 case studies and E12 interpretability and connectivity tests."""

from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from functools import lru_cache

import numpy as np
from audit_common import (
    DRUG_RELATIONS,
    EXT_DIR,
    PRIMEKG_SPLITS,
    REPORT_DIR,
    ROW_DIR,
    PrimeKGSimilarity,
    TaskData,
    append_jsonl_gz,
    compute_ppr,
    degree_scorers,
    disease_metrics,
    evaluate_synleth,
    evaluate_triples,
    normalize_node_id,
    relation_drug_candidates,
    write_json,
)
from audit_splits import DATA_DIR, ensure_all

FDA_AD_DRUGS = [
    "Donepezil",
    "Rivastigmine",
    "Galantamine",
    "Tacrine",
    "Memantine",
    "Lecanemab",
    "Aducanumab",
]
HIGHLIGHTED_CASE_GENES = ["BDNF", "RBP1", "AICDA", "DUX4", "BCR"]
SL_HUBS = ["KRAS", "NRAS", "HRAS", "REX1BD", "KLHL38"]


def full_graph_path(split: str):
    if split in {"random", "alzheimers"}:
        return DATA_DIR / "kg_directed.csv"
    return DATA_DIR / f"{split}_kg" / "kg_directed.csv"


@lru_cache(maxsize=8)
def graph_drug_nodes(split: str) -> set[str]:
    """Return drug IDs with at least one edge in the full graph."""
    with (DATA_DIR / "nodes.csv").open("r", encoding="utf-8", newline="") as handle:
        id_to_node = {
            normalize_node_id(row["node_id"]): normalize_node_id(row["node_index"])
            for row in csv.DictReader(handle)
        }
    drugs = set()
    with full_graph_path(split).open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            for prefix in ("x", "y"):
                if row[f"{prefix}_type"] == "drug":
                    drugs.add(id_to_node[normalize_node_id(row[f"{prefix}_id"])])
    return drugs


def known_case_drugs(task: TaskData, split: str, disease: str, relation: str) -> set[str]:
    known = set()
    with full_graph_path(split).open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            if row["relation"] != relation:
                continue
            for disease_prefix, drug_prefix in (("y", "x"), ("x", "y")):
                disease_id = normalize_node_id(row[f"{disease_prefix}_id"])
                expected_id = task.node_to_node_id.get(disease)
                if (
                    row[f"{disease_prefix}_type"] == "disease"
                    and row[f"{drug_prefix}_type"] == "drug"
                    and disease_id == expected_id
                ):
                    drug_id = normalize_node_id(row[f"{drug_prefix}_id"])
                    known.add(task.node_id_to_node[drug_id])
    return known


def drug_by_name(task: TaskData, name: str) -> str | None:
    matches = [
        node
        for node in task.nodes
        if task.name(task.node2id[node]).casefold() == name.casefold()
    ]
    return sorted(matches)[0] if matches else None


def case_methods(task: TaskData, relation: str):
    methods = {
        "degree_train2_only": degree_scorers(task.degree_train2),
        "degree_train1_plus_train2": degree_scorers(task.degree_all),
    }
    for feature in ("genes", "neighbors"):
        similarity = PrimeKGSimilarity(task, relation=relation, feature=feature)
        methods[f"top10_{feature}_weighted"] = similarity.scorers(similarity.weights(k=10))
    return methods


def rank_case(
    task: TaskData,
    split: str,
    disease: str,
    relation: str,
) -> tuple[dict, list[dict]]:
    candidates = task.ids(sorted(graph_drug_nodes(split)))
    known = known_case_drugs(task, split, disease, relation)
    known_ids = {task.node2id[node] for node in known if node in task.node2id}
    disease_id = task.node2id[disease]
    output = {
        "split": split,
        "disease": disease,
        "disease_name": task.name(disease_id),
        "relation": relation,
        "n_candidates": len(candidates),
        "n_known": len(known_ids),
        "methods": {},
    }
    raw_rows = []
    for method_name, (_, score_head) in case_methods(task, relation).items():
        scores = np.asarray(score_head(disease_id, relation), dtype=np.float64)
        truth = np.array([node in known_ids for node in candidates], dtype=np.int64)
        candidate_scores = scores[candidates]
        order = np.lexsort((truth, -candidate_scores))
        ranked = []
        for rank, position in enumerate(order, start=1):
            node = int(candidates[position])
            ranked.append(
                {
                    "rank": rank,
                    "node": task.nodes[node],
                    "name": task.name(node),
                    "score": float(scores[node]),
                    "known": bool(node in known_ids),
                }
            )
        method_result = {
            "top50": ranked[:50],
            "known_ranks": [row for row in ranked if row["known"]],
            "top20_unknown": [row for row in ranked if not row["known"]][:20],
            "named_drugs": {},
        }
        names = [
            "Aprostadil",
            "Alprostadil",
            "Dasatinib",
            "Bosutinib",
            "Acitretin",
            "Nicotine",
            "Bupropion",
            "Everolimus",
            "Pramiracetam",
            "Memantine",
            "Lecanemab",
            "Aducanumab",
            *FDA_AD_DRUGS,
        ]
        for name in sorted(set(names)):
            node = drug_by_name(task, name)
            if node is None or task.node2id[node] not in candidates:
                method_result["named_drugs"][name] = {"status": "absent_from_candidates"}
                continue
            method_result["named_drugs"][name] = next(
                (row for row in ranked if row["node"] == node),
                {"status": "not_ranked"},
            )
        output["methods"][method_name] = method_result
        for row in ranked:
            raw_rows.append(
                {
                    "disease": disease,
                    "relation": relation,
                    "method": method_name,
                    **row,
                }
            )
    return output, raw_rows


def run_e9(dry_run: bool) -> tuple[dict, list[dict]]:
    if dry_run:
        return {"stage": "e9", "cases": ["ALL", "gastric", "AD roster"]}, []
    output = {"stage": "e9", "cases": []}
    raw_rows = []
    task = TaskData(EXT_DIR / "primekg" / "cell_proliferation_42")
    for disease in ("33621", "29945"):
        for relation in ("indication", "contraindication"):
            result, rows = rank_case(task, "cell_proliferation", disease, relation)
            output["cases"].append(result)
            raw_rows.extend(rows)
    ad_task = TaskData(EXT_DIR / "primekg" / "alzheimers_42")
    for disease in ("28780", "83960", "29296", "28473", "37573"):
        for relation in ("indication", "contraindication"):
            result, rows = rank_case(ad_task, "alzheimers", disease, relation)
            result["fda_drugs"] = FDA_AD_DRUGS
            output["cases"].append(result)
            raw_rows.extend(rows)
    return output, raw_rows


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
    return {"pearson": point, "ci_lo": float(low), "ci_hi": float(high), "n_bootstrap": len(values)}


def connectivity() -> dict:
    source = json.loads((REPORT_DIR / "step5_e1_multiseed_topk.json").read_text(encoding="utf-8"))
    published = {
        "adrenal_gland": 0.83,
        "anemia": 0.458,
        "cardiovascular": 0.23,
        "cell_proliferation": 0.61,
        "mental_health": 0.361,
    }
    x = []
    method_values = {"published": [], "top10_genes": [], "top10_neighbors": [], "degree": []}
    for split in published:
        task = TaskData(EXT_DIR / "primekg" / f"{split}_42")
        test_drugs = {head for head, relation, _ in task.test if relation == "indication"}
        x.append(float(np.mean([task.degree_train2[task.node2id[node]] for node in test_drugs])))
        job = next(job for job in source["jobs"] if job["split"] == split and job["seed"] == 42)
        methods = job["relations"]["indication"]
        method_values["published"].append(published[split])
        for key, method in (
            ("top10_genes", "top10_genes_weighted"),
            ("top10_neighbors", "top10_neighbors_weighted"),
            ("degree", "degree_train2_only"),
        ):
            method_values[key].append(
                methods[method]["triple"]["filtered"]["head_pred_t_to_h"]["mrr"]["pt"]
            )
    return {
        "mean_test_drug_train2_degree": x,
        "correlations": {
            method: correlation_summary(x, values) for method, values in method_values.items()
        },
        "published_r": 0.81,
        "source": "Discussion and Supplementary Figure 8",
    }


def path_census() -> dict:
    output = {"cases": [], "synleth": {}}
    case_specs = [
        ("cell_proliferation", "33621", ["Dasatinib", "Bosutinib"]),
        ("cell_proliferation", "29945", ["Acitretin"]),
        ("alzheimers", "28780", ["Nicotine", "Bupropion", "Everolimus"]),
    ]
    for split, disease, drug_names in case_specs:
        task = TaskData(EXT_DIR / "primekg" / f"{split}_42")
        similarity = PrimeKGSimilarity(task, relation="indication", feature="neighbors")
        weights = similarity.weights(k=10).tocsr()
        disease_id = task.node2id[disease]
        query_neighbors = set(task.adj_train1[disease_id].indices)
        donor_paths = Counter()
        for donor_position in weights[disease_id].indices:
            donor = similarity.donor_ids[donor_position]
            shared = query_neighbors & set(task.adj_train1[donor].indices)
            for drug_id in similarity.treatment[:, donor_position].indices:
                for intermediate in shared:
                    donor_paths[(task.nodes[intermediate], task.nodes[drug_id])] += 1
        genes = {}
        for gene_name in HIGHLIGHTED_CASE_GENES:
            node = drug_by_name(task, gene_name)
            genes[gene_name] = {
                "node": node,
                "degree": float(task.degree_train1[task.node2id[node]]) if node else None,
                "case_drug_paths": [],
            }
            if node is None:
                continue
            for drug_name in drug_names:
                drug = drug_by_name(task, drug_name)
                if drug is None:
                    continue
                genes[gene_name]["case_drug_paths"].append(
                    {
                        "drug": drug_name,
                        "donor_path_count": donor_paths[(node, drug)],
                        "direct_drug_neighbor": (
                            task.node2id[drug]
                            in task.adj_train1[task.node2id[node]].indices
                        ),
                    }
                )
        output["cases"].append({"split": split, "disease": disease, "genes": genes})
    for threshold in ("00", "03"):
        task = TaskData(EXT_DIR / "synleth" / f"transductive_thr{threshold}")
        usage = Counter()
        pair_scores = []
        for head, relation, tail in task.test:
            if relation != "SL_GsG":
                continue
            shared = set(task.adj_all[task.node2id[head]].indices) & set(
                task.adj_all[task.node2id[tail]].indices
            )
            pair_scores.append((len(shared), head, tail, shared))
        pair_scores.sort(reverse=True, key=lambda row: row[0])
        for _, _, _, shared in pair_scores[: max(1, len(pair_scores) // 100)]:
            usage.update(shared)
        degree_order = sorted(task.nodes, key=lambda node: -task.degree_all[task.node2id[node]])
        degree_ranks = {node: rank for rank, node in enumerate(degree_order, start=1)}
        output["synleth"][f"thr{threshold}"] = {
            "n_top_pairs": max(1, len(pair_scores) // 100),
            "hubs": {
                hub: {
                    "node_present": hub in task.node2id,
                    "degree_rank": degree_ranks.get(hub),
                    "intermediate_path_count": (
                        usage[task.node2id[hub]] if hub in task.node2id else 0
                    ),
                }
                for hub in SL_HUBS
            },
        }
    return output


def removed_training(task: TaskData) -> tuple[TaskData, dict]:
    count = max(1, int(np.ceil(task.n_nodes * 0.05)))
    ranked = sorted(range(task.n_nodes), key=lambda node: -task.degree_train1[node])
    removed = set(ranked[:count])
    train1 = [
        triple
        for triple in task.train1
        if task.node2id[triple[0]] not in removed and task.node2id[triple[2]] not in removed
    ]
    return task.with_training(train1, task.train2), {
        "n_removed_nodes": count,
        "n_remaining_train1_edges": len(train1),
        "n_original_train1_edges": len(task.train1),
    }


def hub_removal_primekg(split: str) -> tuple[dict, list[dict]]:
    original = TaskData(EXT_DIR / "primekg" / f"{split}_42")
    task, audit = removed_training(original)
    sources = {task.node2id[node] for head, _, tail in task.test for node in (head, tail)}
    ppr = compute_ppr(task.adj_all, sources)
    output = {"split": split, "audit": audit, "relations": {}}
    raw_rows = []
    for relation in DRUG_RELATIONS:
        test = [triple for triple in task.test if triple[1] == relation]
        if not test:
            continue
        methods = {
            "degree_train2_only": degree_scorers(task.degree_train2),
            "ppr_alpha015": (
                lambda head, rel: ppr[head],
                lambda tail, rel: ppr[tail],
            ),
        }
        for feature in ("genes", "neighbors"):
            similarity = PrimeKGSimilarity(task, relation=relation, feature=feature)
            methods[f"top10_{feature}_weighted"] = similarity.scorers(similarity.weights(k=10))
        relation_output = {}
        for method_name, (score_tail, score_head) in methods.items():
            triple_result, triple_rows = evaluate_triples(task, test, score_tail, score_head)
            candidates = relation_drug_candidates(task, split, relation)
            disease_result, disease_rows = disease_metrics(
                task, test, score_head, candidates, filtered=True
            )
            relation_output[method_name] = {"triple": triple_result, "disease": disease_result}
            for row in triple_rows:
                raw_rows.append({"relation": relation, "method": method_name, **row})
            for row in disease_rows:
                raw_rows.append({"relation": relation, "method": method_name, **row})
        output["relations"][relation] = relation_output
    return output, raw_rows


def hub_removal_other(task_name: str, task: TaskData) -> tuple[dict, list[dict]]:
    controlled, audit = removed_training(task)
    sources = {
        controlled.node2id[node]
        for head, _, tail in controlled.test
        for node in (head, tail)
    }
    ppr = compute_ppr(controlled.adj_all, sources)
    output = {"task": task_name, "audit": audit, "methods": {}}
    raw_rows = []
    for method_name, (score_tail, score_head) in {
        "degree_train1_plus_train2": degree_scorers(controlled.degree_all),
        "degree_train2_only": degree_scorers(controlled.degree_train2),
        "ppr_alpha015": (
            lambda head, rel: ppr[head],
            lambda tail, rel: ppr[tail],
        ),
    }.items():
        triple_result, triple_rows = evaluate_triples(
            controlled, controlled.test, score_tail, score_head
        )
        output["methods"][method_name] = {"triple": triple_result}
        if task_name.startswith("synleth"):
            sl_result, _ = evaluate_synleth(
                controlled, lambda query, fn=score_tail: fn(query, "SL_GsG")
            )
            output["methods"][method_name]["synleth"] = sl_result
        raw_rows.extend({"method": method_name, **row} for row in triple_rows)
    return output, raw_rows


def run_e12(stage: str, dry_run: bool) -> tuple[dict, list[dict]]:
    if dry_run:
        return {"stage": stage, "status": "ready"}, []
    if stage == "connectivity":
        return {"connectivity": connectivity()}, []
    if stage == "paths":
        return {"path_census": path_census()}, []
    output = {"stage": "hub_removal", "primekg": [], "other": []}
    raw_rows = []
    for split in PRIMEKG_SPLITS:
        result, rows = hub_removal_primekg(split)
        output["primekg"].append(result)
        raw_rows.extend({"split": split, **row} for row in rows)
    tasks = {
        "PC_KEGG_0602": EXT_DIR / "PC_KEGG_0602",
        "synleth_transductive_thr00": EXT_DIR / "synleth" / "transductive_thr00",
        "synleth_transductive_thr03": EXT_DIR / "synleth" / "transductive_thr03",
        "lnctardppi": EXT_DIR / "third_party_missing",
    }
    from audit_common import BIOPATHNET_DIR

    tasks["lnctardppi"] = BIOPATHNET_DIR / "data" / "lnctardppi"
    for name, path in tasks.items():
        result, rows = hub_removal_other(name, TaskData(path))
        output["other"].append(result)
        raw_rows.extend({"task": name, **row} for row in rows)
    return output, raw_rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--stage",
        choices=["e9", "connectivity", "paths", "hub_removal", "all"],
        default="all",
    )
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    if not args.dry_run:
        ensure_all(dry_run=False)
    stages = (
        ("e9", "connectivity", "paths", "hub_removal")
        if args.stage == "all"
        else (args.stage,)
    )
    outputs = {}
    for stage in stages:
        result, rows = run_e12(stage, args.dry_run) if stage != "e9" else run_e9(args.dry_run)
        if args.dry_run:
            outputs[stage] = result
            continue
        path = REPORT_DIR / f"step9_{stage}_cases_interpretability.json"
        write_json(path, result)
        append_jsonl_gz(ROW_DIR / f"step9_{stage}.jsonl.gz", rows)
        outputs[stage] = str(path)
    print(json.dumps(outputs, indent=2), flush=True)


if __name__ == "__main__":
    main()
