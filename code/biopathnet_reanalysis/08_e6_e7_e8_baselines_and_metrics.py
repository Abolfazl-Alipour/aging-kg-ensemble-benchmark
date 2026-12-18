#!/usr/bin/env python3
"""Extract published baselines and collate E7 AUPRC and E8 recall metrics."""

from __future__ import annotations

import argparse
import gzip
import json
import re
from pathlib import Path

import numpy as np
from audit_common import (
    BIOPATHNET_DIR,
    EXT_DIR,
    REPORT_DIR,
    ROW_DIR,
    bootstrap_ci,
    write_json,
)

PUBLISHED_PATH = Path(__file__).with_name("published_results.json")
NOTEBOOK_PATH = BIOPATHNET_DIR / "reproduce" / "primekg" / "02_comparison_txgnn.ipynb"
PAPER_DIR = EXT_DIR / "paper"
SL_TABLES = {
    4: "synleth_transductive_thr00",
    5: "synleth_transductive_thr03",
    13: "synleth_inductive_thr00",
    14: "synleth_inductive_thr03",
}


def notebook_cell_text(notebook: dict, cell_index: int) -> str:
    chunks = []
    for output in notebook["cells"][cell_index].get("outputs", []):
        if "text" in output:
            chunks.extend(output["text"])
        data = output.get("data", {})
        if "text/plain" in data:
            value = data["text/plain"]
            chunks.extend(value if isinstance(value, list) else [value])
    return "".join(chunks)


def extract_notebook() -> dict:
    notebook = json.loads(NOTEBOOK_PATH.read_text(encoding="utf-8"))
    cell12_rows = []
    pattern = re.compile(
        r"^\d+\s+(\S+)\s+(\S+)\s+([0-9.]+)\s+([0-9.]+)\s+(.+)$",
        re.MULTILINE,
    )
    for model, relation, mean, sd, area in pattern.findall(notebook_cell_text(notebook, 12)):
        cell12_rows.append(
            {
                "model": model,
                "relation": relation.replace("\\n", ""),
                "mean": float(mean),
                "sd": float(sd),
                "disease_area": area.strip().replace(" ", "_"),
            }
        )
    cell21_rows = []
    pattern21 = re.compile(
        r"^\d+\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+([0-9.]+)\s*$",
        re.MULTILINE,
    )
    for model, area, relation, metric, value in pattern21.findall(
        notebook_cell_text(notebook, 21)
    ):
        if model not in {"TxGNN", "BioKGC"}:
            continue
        cell21_rows.append(
            {
                "model": model,
                "disease_area": area,
                "relation": relation.replace("\\n", ""),
                "metric": metric,
                "mean": float(value),
            }
        )
    cell28_rows = []
    pattern28 = re.compile(
        r"^\d+\s+(\S+)\s+(\S+)\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)\s+"
        r"([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)$",
        re.MULTILINE,
    )
    for row in pattern28.findall(notebook_cell_text(notebook, 28)):
        cell28_rows.append(
            {
                "disease_area": row[0],
                "model": row[1],
                "recall20": float(row[2]),
                "ap20": float(row[3]),
                "mrr20": float(row[4]),
                "f1": float(row[5]),
                "auprc_1to1": float(row[6]),
                "auprc": float(row[7]),
            }
        )
    seed_rows = []
    pattern23 = re.compile(
        r"^\d+\s+\d+\s+\d+\s+AUPRC\s+([0-9.]+)\s+([0-9.]+)\s+BioKGC\s+"
        r"indication\s+AUPRC\s+NA\s+(\d+)\s*$",
        re.MULTILINE,
    )
    for mean, std, seed in pattern23.findall(notebook_cell_text(notebook, 23)):
        seed_rows.append({"seed": int(seed), "mean": float(mean), "std": float(std)})
    return {
        "cell12_auprc_by_area_relation": cell12_rows,
        "cell21_cell_proliferation_metrics": cell21_rows,
        "cell23_biokgc_seed_values": seed_rows,
        "cell28_combined_metrics": cell28_rows,
        "cell32_mean_relative_auprc_gain": 20.23196,
    }


def extract_sl_supplement() -> dict:
    text_path = PAPER_DIR / "supplementary.txt"
    if not text_path.exists():
        from pypdf import PdfReader

        reader = PdfReader(str(PAPER_DIR / "supplementary.pdf"))
        text_path.write_text(
            "\n\n".join(
                f"PAGE {index + 1}\n{page.extract_text() or ''}"
                for index, page in enumerate(reader.pages)
            ),
            encoding="utf-8",
        )
    lines = text_path.read_text(encoding="utf-8").splitlines()
    output = {}
    for table_number, task_name in SL_TABLES.items():
        start = next(
            index
            for index, line in enumerate(lines)
            if re.match(rf"2\.\d+ Supplementary Table {table_number}\s*$", line)
        )
        end = next(
            (
                index
                for index in range(start + 1, len(lines))
                if re.match(r"2\.\d+ Supplementary Table \d+", lines[index])
            ),
            len(lines),
        )
        metrics = {}
        for line in lines[start:end]:
            match = re.match(r"^(MRR|NDCG@\d+|Precision@\d+|Recall@\d+)\s+(.+)$", line)
            if not match:
                continue
            values = [float(value) for value in match.group(2).split()]
            if len(values) != 10:
                continue
            kr4sl = values[0::2]
            biopathnet = values[1::2]
            metrics[match.group(1)] = {
                "KR4SL": {
                    "per_seed": kr4sl,
                    "mean": float(np.mean(kr4sl)),
                    "sd": float(np.std(kr4sl, ddof=1)),
                },
                "BioPathNet": {
                    "per_seed": biopathnet,
                    "mean": float(np.mean(biopathnet)),
                    "sd": float(np.std(biopathnet, ddof=1)),
                },
            }
        output[task_name] = {
            "source": f"Supplementary Table {table_number}",
            "seeds": [1234, 1235, 1236, 1237, 1238],
            "metrics": metrics,
        }
    return output


def aggregate_reconciliation(notebook: dict, published: dict) -> dict:
    rows = notebook["cell12_auprc_by_area_relation"]
    biopathnet = [row["mean"] for row in rows if row["model"] == "BioKGC"]
    txgnn = [row["mean"] for row in rows if row["model"] == "TxGNN"]
    pooled_ratio = (np.mean(biopathnet) - np.mean(txgnn)) / np.mean(txgnn) * 100
    per_area = []
    for area in sorted({row["disease_area"] for row in rows}):
        bio = np.mean(
            [
                row["mean"]
                for row in rows
                if row["model"] == "BioKGC" and row["disease_area"] == area
            ]
        )
        tx = np.mean(
            [
                row["mean"]
                for row in rows
                if row["model"] == "TxGNN" and row["disease_area"] == area
            ]
        )
        per_area.append(float((round(bio, 3) - round(tx, 3)) / round(tx, 3) * 100))
    per_area_relation = []
    for area, relation in sorted({(row["disease_area"], row["relation"]) for row in rows}):
        bio = next(
            row["mean"]
            for row in rows
            if row["model"] == "BioKGC"
            and row["disease_area"] == area
            and row["relation"] == relation
        )
        tx = next(
            row["mean"]
            for row in rows
            if row["model"] == "TxGNN"
            and row["disease_area"] == area
            and row["relation"] == relation
        )
        per_area_relation.append(float((bio - tx) / tx * 100))
    dream_ratios = []
    dream_pooled_numerator = []
    dream_pooled_denominator = []
    for area, models in published["supplementary_table11"].items():
        if area == "source":
            continue
        bio = models["BioPathNet"]["auprc"]
        best_dream = max(models["dreamwalk_IC"]["auprc"], models["dreamwalk_OC"]["auprc"])
        dream_ratios.append(float((bio - best_dream) / best_dream * 100))
        dream_pooled_numerator.append(bio)
        dream_pooled_denominator.append(best_dream)
    dream_pooled_ratio = (
        (np.mean(dream_pooled_numerator) - np.mean(dream_pooled_denominator))
        / np.mean(dream_pooled_denominator)
        * 100
    )
    return {
        "dreamwalk_mean_of_area_relative_gains_percent": float(np.mean(dream_ratios)),
        "dreamwalk_per_area_relative_gains_percent": dream_ratios,
        "dreamwalk_pooled_ratio_percent": float(dream_pooled_ratio),
        "txgnn_notebook_pooled_ratio_percent": float(pooled_ratio),
        "txgnn_notebook_mean_of_area_relative_gains_percent": float(np.mean(per_area)),
        "txgnn_notebook_mean_of_area_relation_relative_gains_percent": float(
            np.mean(per_area_relation)
        ),
        "txgnn_notebook_per_area_relation_relative_gains_percent": per_area_relation,
        "txgnn_notebook_per_area_relative_gains_percent": per_area,
        "results_claim": published["aggregate_auprc_claims"]["results"],
        "discussion_claim": published["aggregate_auprc_claims"]["discussion"],
        "discussion_arithmetic_status": (
            "not reproduced from notebook cell 12 or Supplementary Table 11 alone"
        ),
    }


def load_raw_disease_rows(split: str, seed: int) -> list[dict]:
    path = ROW_DIR / f"e1_{split}_{seed}.jsonl.gz"
    rows = []
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            row = json.loads(line)
            if row["kind"] == "disease_filtered":
                rows.append(row)
    return rows


def collate_e7_e8() -> dict:
    source_path = REPORT_DIR / "step5_e1_multiseed_topk.json"
    source = json.loads(source_path.read_text(encoding="utf-8"))
    output = {"stage": "e7_e8", "jobs": []}
    for job in source["jobs"]:
        split = job["split"]
        seed = job["seed"]
        raw_rows = load_raw_disease_rows(split, seed)
        job_output = {"split": split, "seed": seed, "methods": {}}
        for method in job["relations"]["indication"]:
            method_output = {"auprc": {}, "recall": {}}
            for relation, relation_result in job["relations"].items():
                result = relation_result[method]
                for filter_mode in ("disease_filtered", "disease_unfiltered"):
                    metrics = result[filter_mode]
                    method_output["auprc"][f"{relation}_{filter_mode}"] = {
                        "per_disease": metrics[relation]["auprc"],
                        "pooled": metrics["pooled_auprc"],
                    }
                    method_output["recall"][f"{relation}_{filter_mode}"] = {
                        "recall10": metrics[relation]["recall10"],
                        "recall20": metrics[relation]["recall20"],
                    }
            method_rows = [row for row in raw_rows if row["method"] == method]
            method_output["auprc"]["supplementary_table11_combined"] = bootstrap_ci(
                [row["auprc"] for row in method_rows]
            )
            for k in (10, 20):
                numerator = sum(row[f"recall{k}"] * row["n_positive"] for row in method_rows)
                denominator = sum(row["n_positive"] for row in method_rows)
                method_output["recall"][f"pooled_recall{k}"] = (
                    numerator / denominator if denominator else None
                )
            job_output["methods"][method] = method_output
        output["jobs"].append(job_output)
    return output


def run_e6() -> dict:
    published = json.loads(PUBLISHED_PATH.read_text(encoding="utf-8"))
    notebook = extract_notebook()
    return {
        "stage": "e6",
        "published": published,
        "notebook": notebook,
        "synthetic_lethality_supplement": extract_sl_supplement(),
        "aggregate_reconciliation": aggregate_reconciliation(notebook, published),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", choices=["e6", "e7_e8", "all"], default="all")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    outputs = {}
    stages = ("e6", "e7_e8") if args.stage == "all" else (args.stage,)
    for stage in stages:
        if args.dry_run:
            outputs[stage] = {"status": "ready", "published_source": str(PUBLISHED_PATH)}
            continue
        result = run_e6() if stage == "e6" else collate_e7_e8()
        path = REPORT_DIR / f"step8_{stage}_baselines_metrics.json"
        write_json(path, result)
        outputs[stage] = str(path)
    print(json.dumps(outputs, indent=2), flush=True)


if __name__ == "__main__":
    main()
