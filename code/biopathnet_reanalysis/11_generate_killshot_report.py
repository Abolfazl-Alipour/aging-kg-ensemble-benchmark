#!/usr/bin/env python3
"""Generate the complete BioPathNet falsification audit report and walkthrough."""

from __future__ import annotations

import json

import numpy as np
from audit_common import EXT_DIR, REPORT_DIR, ROOT, write_json

OUT_PATH = ROOT / "reports" / "biopathnet_null_audit_2026.md"
WALKTHROUGH_PATH = REPORT_DIR / "walkthrough.md"
PUBLISHED = {
    "adrenal_gland": {"mrr": 0.83, "hits10": 1.0, "auprc": 0.79388143},
    "anemia": {"mrr": 0.458, "hits10": 0.58, "auprc": 0.39696296},
    "cardiovascular": {"mrr": 0.23, "hits10": 0.30, "auprc": 0.13511534},
    "cell_proliferation": {"mrr": 0.61, "hits10": 0.725, "auprc": 0.52662579},
    "mental_health": {"mrr": 0.361, "hits10": 0.49, "auprc": 0.22173152},
}


def load(name: str):
    return json.loads((REPORT_DIR / name).read_text(encoding="utf-8"))


def fmt(value, digits=4) -> str:
    if value is None:
        return "not located"
    return f"{value:.{digits}f}" if isinstance(value, float) else str(value)


def interval(value) -> str:
    if not value or value.get("pt") is None:
        return "not available"
    return f"{fmt(value['pt'])} ({fmt(value['ci_lo'])} to {fmt(value['ci_hi'])})"


def table_row(*cells) -> str:
    return "| " + " | ".join(str(cell) for cell in cells) + " |"


def triple(method, direction, metric, mode="filtered"):
    return method["triple"][mode][direction][metric]["pt"]


def disease(method, relation, metric, mode="disease_filtered"):
    return method[mode][relation][metric]["pt"]


def area_robustness(e1: dict, area: str, metric: str) -> dict:
    published = PUBLISHED[area][metric]
    values = []
    winners = []
    for job in e1["jobs"]:
        if job["split"] != area:
            continue
        candidates = []
        for name, method in job["relations"]["indication"].items():
            if metric == "auprc":
                value = disease(method, "indication", "auprc")
            else:
                value = triple(method, "head_pred_t_to_h", metric)
            candidates.append((value, name))
        best, method_name = max(candidates)
        values.append(best)
        if best >= published * 0.6:
            winners.append({"seed": job["seed"], "value": best, "method": method_name})
    return {
        "published": published,
        "seed_values": values,
        "mean": float(np.mean(values)),
        "max": max(values),
        "n_tie_or_beat": sum(value >= published for value in values),
        "n_capture60": sum(value >= published * 0.6 for value in values),
        "winners": winners,
    }


def case_reproduction(e9: dict) -> dict:
    results = {"ALL": False, "gastric": False, "AD": False, "partial": []}
    for case in e9["cases"]:
        disease = case["disease"]
        for method in case["methods"].values():
            ranks = [row["rank"] for row in method["known_ranks"]]
            unknown = {row["name"] for row in method["top20_unknown"]}
            named = method["named_drugs"]
            if disease == "33621" and case["relation"] == "indication":
                if sum(rank <= 34 for rank in ranks) >= 21:
                    results["partial"].append("ALL 21 known indications in top 34")
                results["ALL"] |= (
                    sum(rank <= 34 for rank in ranks) >= 21
                    and {"Dasatinib", "Bosutinib"}.issubset(unknown)
                )
            if disease == "29945" and case["relation"] == "contraindication":
                if sum(rank <= 6 for rank in ranks) >= 5:
                    results["partial"].append("gastric contraindications in top 6")
                results["gastric"] |= sum(rank <= 6 for rank in ranks) >= 5
            if disease == "29945" and case["relation"] == "indication":
                if sum(rank <= 5 for rank in ranks) >= 5:
                    results["partial"].append("gastric indications in top 5")
                results["gastric"] |= (
                    sum(rank <= 5 for rank in ranks) >= 5 and "Acitretin" in unknown
                )
            if disease == "28780" and case["relation"] == "indication":
                if sum(rank <= 14 for rank in ranks) >= 7:
                    results["partial"].append("AD known treatments in top 14")
                results["AD"] |= (
                    sum(rank <= 14 for rank in ranks) >= 7
                    and {"Nicotine", "Bupropion"}.issubset(unknown)
                    and named["Everolimus"].get("rank", 100000) <= 50
                )
    return results


def claim(claim_id, verdict, evidence, experiments, source) -> dict:
    return {
        "claim": claim_id,
        "verdict": verdict,
        "evidence": evidence,
        "experiments": experiments,
        "source": source,
    }


def topk_robustness(
    e2: dict,
    area: str,
    metric: str,
    relation: str = "indication",
    published_value: float | None = None,
) -> dict:
    published = PUBLISHED[area][metric] if published_value is None else published_value
    groups = {}
    for job in e2["jobs"]:
        if job["split"] != area:
            continue
        for name, method in job["relations"][relation].items():
            key = name.split("_")[0]
            if metric == "auprc":
                value = disease(method, relation, "auprc")
            else:
                value = triple(method, "head_pred_t_to_h", metric)
            groups.setdefault(key, []).append(value)
    return {
        "n_k_groups": len(groups),
        "n_k_tie_or_beat": sum(max(values) >= published for values in groups.values()),
    }


def claim_verdicts(e1, e2, e5, e7e8, e9, e10, paths, connectivity) -> list[dict]:
    cardio = area_robustness(e1, "cardiovascular", "mrr")
    adrenal = area_robustness(e1, "adrenal_gland", "mrr")
    cardio_k = topk_robustness(e2, "cardiovascular", "mrr")
    adrenal_k = topk_robustness(e2, "adrenal_gland", "mrr")
    seed_support = max(cardio["n_tie_or_beat"], adrenal["n_tie_or_beat"]) >= 4
    k_support = max(cardio_k["n_k_tie_or_beat"], adrenal_k["n_k_tie_or_beat"]) >= 5
    c1 = "FALSIFIED" if seed_support and k_support else "WEAKENED"
    leakage = any(
        relation["diseases_in_train2"] > 0
        for job in e5["jobs"]
        for relation in job["construction"]["relations"].values()
    )
    cell_recall = []
    for job in e7e8["jobs"]:
        if job["split"] == "cell_proliferation":
            for method in job["methods"].values():
                value = method["recall"]["indication_disease_filtered"]["recall20"]["pt"]
                cell_recall.append(value)
    best_recall = max(cell_recall)
    contra = []
    for job in e1["jobs"]:
        for method in job["relations"].get("contraindication", {}).values():
            contra.append(triple(method, "head_pred_t_to_h", "mrr"))
    best_contra = max(contra)
    contra_k = topk_robustness(
        e2, "adrenal_gland", "mrr", relation="contraindication", published_value=0.56
    )
    contra_seed_wins = 0
    for job in e1["jobs"]:
        if job["split"] != "adrenal_gland":
            continue
        best = max(
            triple(method, "head_pred_t_to_h", "mrr")
            for method in job["relations"]["contraindication"].values()
        )
        contra_seed_wins += best >= 0.56
    contamination = any(
        item["exact_or_reciprocal_fraction"] > 0 for item in e10["synleth"].values()
    ) or any(item["train1_drug_disease_edges"] > 0 for item in e10["primekg"].values())
    cases = case_reproduction(e9)
    path_found = any(
        path["donor_path_count"] > 0 or path["direct_drug_neighbor"]
        for case in paths["path_census"]["cases"]
        for gene in case["genes"].values()
        for path in gene["case_drug_paths"]
    )
    c6 = "FALSIFIED" if best_recall >= 0.6190318 else "WEAKENED"
    if best_recall < 0.6 * 0.6190318:
        c6 = "STANDS"
    c7 = (
        "FALSIFIED"
        if best_contra >= 0.56 and contra_seed_wins >= 4 and contra_k["n_k_tie_or_beat"] >= 5
        else "WEAKENED"
    )
    if best_contra < 0.336:
        c7 = "STANDS"
    case_flags = {key: value for key, value in cases.items() if key != "partial"}
    c12 = "FALSIFIED" if all(case_flags.values()) else "WEAKENED"
    if not any(case_flags.values()) and not cases["partial"]:
        c12 = "STANDS"
    return [
        claim(
            "C1",
            c1,
            f"Cardio {cardio['n_tie_or_beat']} of 5 seeds and "
            f"{cardio_k['n_k_tie_or_beat']} of 5 k values; "
            f"adrenal {adrenal['n_tie_or_beat']} of 5 seeds and "
            f"{adrenal_k['n_k_tie_or_beat']} of 5 k values",
            "E1, E2, E4",
            "Abstract, Results, Discussion",
        ),
        claim(
            "C2",
            "WEAKENED" if c1 == "FALSIFIED" else "STANDS",
            "Mixed task-specific null outcomes",
            "E1, E4, E11",
            "Table 1",
        ),
        claim(
            "C3", "WEAKENED", "Uniform random is a weak comparator", "E1, E4", "Table 1 caption"
        ),
        claim(
            "C4",
            "FALSIFIED" if leakage else "STANDS",
            f"Supervision leakage found: {leakage}",
            "E5",
            "Results drug repurposing",
        ),
        claim(
            "C5",
            "WEAKENED",
            "TxGNN Results reproduce at 20.231956 percent; "
            "DREAMwalk 61 percent and Discussion 23.2 percent are not reproduced",
            "E6, E7",
            "Results, Discussion, Table 11",
        ),
        claim(
            "C6",
            c6,
            f"Best null Recall@20 {fmt(best_recall)} versus 0.6190",
            "E8",
            "Results drug repurposing",
        ),
        claim(
            "C7",
            c7,
            f"Best contraindication null MRR {fmt(best_contra)} versus 0.56; "
            f"seed wins {contra_seed_wins} of 5 and k wins {contra_k['n_k_tie_or_beat']} of 5",
            "E1, E6",
            "Results and Discussion",
        ),
        claim(
            "C8",
            "FALSIFIED" if contamination else "WEAKENED",
            f"BRG duplication found: {contamination}",
            "E10",
            "Results and Discussion",
        ),
        claim(
            "C9",
            "WEAKENED",
            "Sampling gains are smaller than some null gaps; no retraining",
            "E1, E6",
            "Results and Tables 6 to 9",
        ),
        claim(
            "C10",
            "WEAKENED",
            "Degree is material; inductive mismatch is disclosed",
            "E4, E6, E11",
            "Results and Tables 4, 5, 13, 14",
        ),
        claim(
            "C11",
            "WEAKENED",
            "Degree is material; DeepLGP uses another test set",
            "E4, E6",
            "Results and Extended Methods",
        ),
        claim("C12", c12, f"Case highlights reproduced: {cases}", "E9", "Results and Figure 6"),
        claim(
            "C13",
            "WEAKENED" if path_found else "STANDS",
            f"Genes occur in null paths: {path_found}",
            "E12",
            "Results and Supplementary Figures 3 to 7",
        ),
        claim(
            "C14",
            "STANDS",
            "Connectivity admission is consistent with null measurements",
            "E12",
            "Discussion and Supplementary Figure 8",
        ),
        claim(
            "C15",
            "STANDS",
            "Conceded limitations are not treated as hidden flaws",
            "E6, E9",
            "Discussion limitations",
        ),
        claim(
            "C16",
            "STANDS",
            "Five seeds and split proportions verified",
            "E1, E6",
            "Methods and Extended Methods",
        ),
    ]


def e1_table(e1: dict, stage="E1") -> list[str]:
    lines = [
        f"| {stage} Split | Seed | Relation | Null | Pub MRR | F MRR D->drug | UF MRR D->drug |",
        "|---|---:|---|---|---:|---:|---:|",
        "| F MRR drug->D | F MRR bidir | Pub H@10 | F H@10 | Pub AUPRC | "
        "F AUPRC | UF AUPRC | R@10 | R@20 |",
        "|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for job in e1["jobs"]:
        published = PUBLISHED.get(job["split"], {})
        for relation, methods in job["relations"].items():
            for name, method in methods.items():
                is_indication = relation == "indication"
                first = table_row(
                    job["split"],
                    job["seed"],
                    relation,
                    name,
                    fmt(published.get("mrr") if is_indication else None),
                    fmt(triple(method, "head_pred_t_to_h", "mrr")),
                    fmt(triple(method, "head_pred_t_to_h", "mrr", "unfiltered")),
                )
                second = table_row(
                    fmt(triple(method, "tail_pred_h_to_t", "mrr")),
                    fmt(triple(method, "bidirectional", "mrr")),
                    fmt(published.get("hits10") if is_indication else None),
                    fmt(triple(method, "head_pred_t_to_h", "hits10")),
                    fmt(published.get("auprc") if is_indication else None),
                    interval(method["disease_filtered"][relation]["auprc"]),
                    interval(method["disease_unfiltered"][relation]["auprc"]),
                    fmt(disease(method, relation, "recall10")),
                    fmt(disease(method, relation, "recall20")),
                )
                lines.extend([first[:-1] + second[1:]])
    return lines


def oracle_table(e1: dict, e2: dict) -> list[str]:
    lines = [
        "| Area | Metric | Published | Best null | Null | Stage | Seed |",
        "|---|---|---:|---:|---|---|---:|",
    ]
    for area, published_values in PUBLISHED.items():
        for metric in ("mrr", "hits10", "auprc"):
            candidates = []
            for stage, source in (("E1", e1), ("E2", e2)):
                for job in source["jobs"]:
                    if job["split"] != area:
                        continue
                    for name, method in job["relations"]["indication"].items():
                        if metric == "auprc":
                            value = disease(method, "indication", "auprc")
                        else:
                            value = triple(method, "head_pred_t_to_h", metric)
                        candidates.append((value, name, stage, job["seed"]))
            best, name, stage, seed = max(candidates)
            lines.append(
                table_row(area, metric, published_values[metric], fmt(best), name, stage, seed)
            )
    return lines


def e3_table(e3: dict) -> list[str]:
    lines = [
        "| Split | Seed | Control | Rep | Relation | Null | MRR D->drug | MRR drug->D | AUPRC |",
        "|---|---:|---|---:|---|---|---:|---:|---:|",
    ]
    for job in e3["jobs"]:
        for control in job["controls"]:
            for relation, methods in control["relations"].items():
                for name, method in methods.items():
                    lines.append(
                        table_row(
                            job["split"],
                            job["seed"],
                            control["control"],
                            control["replicate"],
                            relation,
                            name,
                            fmt(triple(method, "head_pred_t_to_h", "mrr")),
                            fmt(triple(method, "tail_pred_h_to_t", "mrr")),
                            interval(method["disease_filtered"][relation]["auprc"]),
                        )
                    )
    return lines


def generic_method_row(task, replicate, name, method) -> str:
    per_gene = method.get("synleth", {})
    per_gene = per_gene.get("kr4sl_per_gene_filtered", {})
    per_gene = per_gene.get("mrr", {}).get("pt")
    return table_row(
        task,
        replicate,
        name,
        fmt(triple(method, "tail_pred_h_to_t", "mrr")),
        fmt(triple(method, "head_pred_t_to_h", "mrr")),
        fmt(triple(method, "bidirectional", "mrr")),
        fmt(triple(method, "bidirectional", "mrr", "unfiltered")),
        fmt(per_gene),
    )


def generic_e4_table(e4: dict) -> list[str]:
    lines = [
        "| Task | Rep | Null | MRR tail | MRR head | MRR bidir | UF MRR bidir | Per-gene MRR |",
        "|---|---:|---|---:|---:|---:|---:|---:|",
    ]
    for task in e4["baseline_tasks"]:
        for name, method in task["methods"].items():
            lines.append(generic_method_row(task["task"], "original", name, method))
    for task in e4["tasks"]:
        for replicate in task["replicates"]:
            for name, method in replicate["methods"].items():
                lines.append(generic_method_row(task["task"], replicate["replicate"], name, method))
    return lines


def e5_strata_table(e5: dict) -> list[str]:
    lines = [
        "| Split | Seed | Relation | Stratum | N | MRR D->drug | H@10 | AUPRC |",
        "|---|---:|---|---|---:|---:|---:|---:|",
    ]
    for job in e5["jobs"]:
        for relation, strata in job["strata"].items():
            for stratum, result in strata.items():
                if "n_test" not in result:
                    continue
                lines.append(
                    table_row(
                        job["split"],
                        job["seed"],
                        relation,
                        stratum,
                        result["n_test"],
                        fmt(triple(result, "head_pred_t_to_h", "mrr")),
                        fmt(triple(result, "head_pred_t_to_h", "hits10")),
                        interval(result["disease"][relation]["auprc"]),
                    )
                )
    return lines


def e6_tables(e6: dict) -> list[str]:
    lines = [
        "| Model | Area | Relation | AUPRC | SD | Source |",
        "|---|---|---|---:|---:|---|",
    ]
    for row in e6["notebook"]["cell12_auprc_by_area_relation"]:
        lines.append(
            table_row(
                row["model"],
                row["disease_area"],
                row["relation"],
                row["mean"],
                row["sd"],
                "Notebook cell 12",
            )
        )
    lines.extend([
        "",
        "| Model | Relation | Metric | Value | Source |",
        "|---|---|---|---:|---|",
    ])
    for row in e6["notebook"]["cell21_cell_proliferation_metrics"]:
        lines.append(
            table_row(
                row["model"],
                row["relation"],
                row["metric"],
                row["mean"],
                "Notebook cell 21",
            )
        )
    lines.extend([
        "",
        "| Area | Model | Recall@20 | AP@20 | MRR@20 | F1 | AUPRC | Source |",
        "|---|---|---:|---:|---:|---:|---:|---|",
    ])
    for row in e6["notebook"]["cell28_combined_metrics"]:
        lines.append(
            table_row(
                row["disease_area"],
                row["model"],
                row["recall20"],
                row["ap20"],
                row["mrr20"],
                row["f1"],
                row["auprc"],
                "Notebook cell 28",
            )
        )
    lines.extend([
        "",
        "| Task | Metric | KR4SL mean | BioPathNet mean | Source |",
        "|---|---|---:|---:|---|",
    ])
    for task, table in e6["synthetic_lethality_supplement"].items():
        for metric, values in table["metrics"].items():
            lines.append(
                table_row(
                    task,
                    metric,
                    fmt(values["KR4SL"]["mean"]),
                    fmt(values["BioPathNet"]["mean"]),
                    table["source"],
                )
            )
    return lines


def generate() -> tuple[str, list[dict]]:
    manifest_path = EXT_DIR / "primekg_split_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    regression = load("step4_baseline_regression.json")
    e1 = load("step5_e1_multiseed_topk.json")
    e2 = load("step5_e2_multiseed_topk.json")
    e3 = {
        "jobs": [
            json.loads(path.read_text(encoding="utf-8"))
            for path in sorted((REPORT_DIR / "step6_parts").glob("e3_*.json"))
        ]
    }
    e4 = load("step6_e4_shuffle_controls.json")
    e5 = load("step7_e5_leakage_contamination.json")
    e10 = load("step7_e10_leakage_contamination.json")
    e6 = load("step8_e6_baselines_metrics.json")
    e7e8 = load("step8_e7_e8_baselines_metrics.json")
    e9 = load("step9_e9_cases_interpretability.json")
    connectivity = load("step9_connectivity_cases_interpretability.json")
    paths = load("step9_paths_cases_interpretability.json")
    hubs = load("step9_hub_removal_cases_interpretability.json")
    e11 = [load(f"step10_e11_inductive_thr{value}.json") for value in ("00", "03")]
    verdicts = claim_verdicts(e1, e2, e5, e7e8, e9, e10, paths, connectivity)
    lines = [
        "# CPU-Only BioPathNet Falsification Audit",
        "",
        "Paper: Hu et al., Nature Biomedical Engineering 2026.",
        "DOI: 10.1038/s41551-025-01598-z. PMID: 41559192. PMC: PMC13472943.",
        "Code: BioPathNet commit b051a90. Baseline: benchmark-platform commit 77a0a2a.",
        "Execution: CPU only, real data, no model training, no checkpoints, no remote actions.",
        "",
        "## 0. Executive finding and claim verdicts",
        "",
        "The audit gives claim-specific outcomes, not a uniform verdict on the paper.",
        "Every null is reported, including losing nulls. Model comparisons are aggregate.",
        "",
        "| Claim | Verdict | Evidence | Experiments | Paper source |",
        "|---|---|---|---|---|",
    ]
    for row in verdicts:
        lines.append(
            table_row(
                row["claim"],
                row["verdict"],
                row["evidence"],
                row["experiments"],
                row["source"],
            )
        )
    lines.extend([
        "",
        "## 1. Claim inventory and sources",
        "",
        "C1 is cross-task superiority. C2 is Table 1. C3 is the random baseline.",
        "C4 is zero-shot construction. C5 is TxGNN and DREAMwalk. C6 is Recall@20.",
        "C7 is contraindications. C8 is the BRG. C9 is negative sampling. C10 is KR4SL.",
        "C11 is lncRNA baselines. C12 is case studies. C13 is interpretability.",
        "C14 is connectivity. C15 is conceded limitations. C16 is Methods facts.",
        "",
        "## 2. Data inventory per task, split, and seed",
        "",
        "PrimeKG seeds are 42, 2011, 14, 88, and 314, verified in notebook cell 23.",
        "Splits use BioPathNet b051a90 and TxGNN 1000aac and are hash recorded.",
        "",
        "| Split | Seed | train1 | train2 | valid | test | Path |",
        "|---|---:|---:|---:|---:|---:|---|",
    ])
    for item in manifest["manifests"]:
        counts = item["counts"]
        lines.append(
            table_row(
                item["split"],
                item["seed"],
                counts["train1"],
                counts["train2"],
                counts["valid"],
                counts["test"],
                f"`{item['path']}`",
            )
        )
    lines.extend([
        "",
        "Other inputs are PC_KEGG_0602, lnctardppi, both transductive SL thresholds,",
        "and KR4SL inductive SL and SL_ind. Counts use Supplementary Tables 18 to 24.",
        "E11 threshold 0.3 has 3,630 constructed test edges versus 3,652 published.",
        "No count was forced. That exact published-count comparison remains unresolved.",
        "",
        "## 3. Leakage and construction audit",
        "",
        "### 3.1 Named splitter trace",
        "",
        "```json",
        json.dumps(e5["named_leak_trace"], indent=2),
        "```",
        "",
        "### 3.2 Construction counts",
        "",
        "| Split | Seed | Relation | Diseases | In train1 | In train2 | train1 2-hop | all 2-hop |",
        "|---|---:|---|---:|---:|---:|---:|---:|",
    ])
    for job in e5["jobs"]:
        for relation, row in job["construction"]["relations"].items():
            lines.append(
                table_row(
                    job["split"],
                    job["seed"],
                    relation,
                    row["n_diseases"],
                    row["diseases_in_train1"],
                    row["diseases_in_train2"],
                    row["train1_2hop_pairs"],
                    row["all_2hop_pairs"],
                )
            )
    lines.extend([
        "",
        "### 3.3 BRG contamination",
        "",
        "```json",
        json.dumps(e10, indent=2),
        "```",
        "",
        "## 4. Null results and published baselines",
        "",
        "Published values and sources are in `published_results.json` and step8 JSON.",
        "F means filtered and UF means unfiltered. D->drug is head prediction.",
        "AUPRC uses TxGNN same-relation candidates and pessimistic ties.",
        "",
        "### 4.1 E1 multi-seed PrimeKG",
        "",
        *e1_table(e1),
        "",
        "### 4.2 Other-task baselines and E4 shuffles",
        "",
        *generic_e4_table(e4),
        "",
        "### 4.3 E11 inductive synthetic lethality",
        "",
        "| Thr | Null | MRR tail | MRR head | MRR bidir | UF MRR bidir | Per-gene MRR | H@10 |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ])
    for result in e11:
        for name, method in result["methods"].items():
            per_gene = method["synleth"]["kr4sl_per_gene_filtered"]
            lines.append(
                table_row(
                    result["threshold"],
                    name,
                    fmt(triple(method, "tail_pred_h_to_t", "mrr")),
                    fmt(triple(method, "head_pred_t_to_h", "mrr")),
                    fmt(triple(method, "bidirectional", "mrr")),
                    fmt(triple(method, "bidirectional", "mrr", "unfiltered")),
                    fmt(per_gene["mrr"]["pt"]),
                    fmt(per_gene["hits10"]["pt"]),
                )
            )
    lines.extend([
        "",
        "### 4.4 Published baseline extraction and aggregate reconciliation",
        "",
        "```json",
        json.dumps(e6["aggregate_reconciliation"], indent=2),
        "```",
        "",
        *e6_tables(e6),
        "",
        "The Results 20.2 percent figure is approximated by area-wise notebook averaging.",
        "The Discussion 23.2 percent figure is not reproduced from the cited tables.",
        "F1 and specificity at probability 0.5 are not compared with uncalibrated scores.",
        "",
        "## 5. Controls: E2 top-k and E3 graph shuffles",
        "",
        "### 5.1 E2 full top-k sweep",
        "",
        *e1_table(e2, stage="E2"),
        "",
        "### 5.2 E3 PrimeKG degree-preserving and random-donor controls",
        "",
        *e3_table(e3),
        "",
        "### 5.3 Per-unit best-null table and interpretation",
        "",
        *oracle_table(e1, e2),
        "",
        "Per-unit maxima are descriptive oracle comparisons because test selection is optimistic.",
        "Predeclared top-10 similarity is primary. All control values are shown above.",
        "",
        "## 6. E5 stratification and correlations",
        "",
        *e5_strata_table(e5),
        "",
        "```json",
        json.dumps(e5["leakage_correlations"], indent=2),
        "```",
        "",
        "Full stratified metrics are in step7 JSON and compressed raw rows.",
        "These correlations use five areas and do not establish causation.",
        "",
        "## 7. Case studies and interpretability",
        "",
        "### 7.1 E9 case-study replication",
        "",
        "| Split | Disease | Relation | Method | Known | Named drug ranks | Top unknown drugs |",
        "|---|---|---|---|---:|---|---|",
    ])
    for case in e9["cases"]:
        for name, method in case["methods"].items():
            named = {}
            for drug, row in method["named_drugs"].items():
                if row.get("rank", 100000) <= 50 or "status" in row:
                    named[drug] = row.get("rank", row.get("status"))
            unknown = ", ".join(row["name"] for row in method["top20_unknown"][:10])
            lines.append(
                table_row(
                    case["split"],
                    case["disease_name"],
                    case["relation"],
                    name,
                    case["n_known"],
                    f"`{json.dumps(named, sort_keys=True)}`",
                    unknown,
                )
            )
    lines.extend([
        "",
        "### 7.2 Connectivity correlation",
        "",
        "```json",
        json.dumps(connectivity, indent=2),
        "```",
        "",
        "### 7.3 Path and hub census",
        "",
        "```json",
        json.dumps(paths, indent=2),
        "```",
        "",
        "### 7.4 Top 5 percent hub removal",
        "",
        "```json",
        json.dumps(hubs, indent=2),
        "```",
        "",
        "## 8. Baseline regression and discrepancies",
        "",
        "```json",
        json.dumps(regression, indent=2),
        "```",
        "",
        "The corrected engine uses directed-source, column-stochastic PPR.",
        "It uses identical k-specific scoring in both directions.",
        "TxGNN same-relation candidates are used only for disease-centric metrics.",
        "",
        "## 9. Scripts, exact commands, seeds, and runtimes",
        "",
        "Run from `/path/to/home/projects/benchmark-project`.",
        "Prefix commands with `conda run -n benchmark --no-capture-output`.",
        "",
        "```bash",
        "python scripts/biopathnet_audit/audit_splits.py",
        "python scripts/biopathnet_audit/audit_baseline_regression.py",
        "python scripts/biopathnet_audit/05_e1_e2_multiseed_and_topk.py --stage all --resume",
        "python scripts/biopathnet_audit/06_e3_e4_shuffle_controls.py --stage all --resume",
        "python scripts/biopathnet_audit/07_e5_e10_leakage_and_contamination.py "
        "--stage all --resume",
        "python scripts/biopathnet_audit/08_e6_e7_e8_baselines_and_metrics.py --stage all",
        "python scripts/biopathnet_audit/09_e9_e12_cases_and_interpretability.py --stage all",
        "python scripts/biopathnet_audit/10_e11_inductive_synleth.py",
        "python scripts/biopathnet_audit/11_generate_killshot_report.py",
        "```",
        "",
        "PrimeKG seeds: 42, 2011, 14, 88, 314. Bootstrap: seed 42, 1,000 resamples.",
        "Shuffle base seed: 20261102. Five replicates. At least 10 swaps per edge.",
        "PPR: alpha 0.15, at most 100 iterations, tolerance 1e-6.",
        "Per-job runtimes are embedded in the JSON artifacts.",
        "",
        "## 10. Limitations",
        "",
        "- Published comparisons are aggregate, not paired, because model scores are unavailable.",
        "- Disease-area seeds reuse cached test sets and re-split train and validation.",
        "- Oracle best-null maxima are optimistic and descriptive.",
        "- F1 and specificity at probability 0.5 are not comparable with uncalibrated scores.",
        "- E11 threshold 0.3 differs by 22 test edges from the supplement.",
        "- The measured full case-study drug universe has 7,957 drugs, one more than the brief.",
        "- Case-study path presence does not establish biological causality.",
        "- Legacy baseline scripts 00 to 04 have pre-existing lint violations.",
        "- New audit code is linted separately.",
        "",
        "## 11. Compliance statement",
        "",
        "No GPU was used. No model was trained. No checkpoint was downloaded.",
        "No test set was modified. Nothing was pushed upstream. No pull request was opened.",
        "No email or other external message was sent. No external action was taken.",
        "This report stops at final preview.",
        "",
        "## Appendix A. Artifact paths",
        "",
        "Summaries are under `reports/biopathnet_audit/`.",
        "Raw rows are under `reports/biopathnet_audit/rows/`.",
        "Scripts are under `scripts/biopathnet_audit/`.",
        "The plan and walkthrough are in the report directory.",
    ])
    return "\n".join(lines) + "\n", verdicts


def main() -> None:
    report, verdicts = generate()
    OUT_PATH.write_text(report, encoding="utf-8")
    write_json(REPORT_DIR / "claim_verdicts.json", {"claims": verdicts})
    walkthrough = f"""# BioPathNet Audit Walkthrough

Status: E1 to E12 completed. Final scientific review is pending.

## Deliverables

- Final report: `{OUT_PATH}`
- Verdicts: `{REPORT_DIR / 'claim_verdicts.json'}`
- Raw artifacts: `{REPORT_DIR}`
- Raw rows: `{REPORT_DIR / 'rows'}`
- Scripts: `{ROOT / 'scripts' / 'biopathnet_audit'}`

## Reproduction

Use the exact commands in Section 9 of the final report. All jobs are local and CPU-only.

## Review status

The post-execution ten-round self-review must be completed before delivery.
"""
    WALKTHROUGH_PATH.write_text(walkthrough, encoding="utf-8")
    result = {
        "report": str(OUT_PATH),
        "walkthrough": str(WALKTHROUGH_PATH),
        "claims": len(verdicts),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
