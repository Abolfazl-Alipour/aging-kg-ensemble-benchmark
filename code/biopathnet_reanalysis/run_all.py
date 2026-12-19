#!/usr/bin/env python3
"""Minimal published-split reanalysis: 00, 01, 02, 05 (e1) + margins.json.

Contract layout:
  downloads/{BioPathNet,TxGNN,primekg}   scripts/download_sources.py output
  <work>/published/external/             prepared splits (PrimeKG etc.)
  <work>/published/reports/              step0/1/2/5 JSON outputs
  <work>/published/margins.json          aggregated margins + leakage

Stages (all CPU; 02 and 05 are the long ones):
  00_inventory_and_fetch.py --primekg-only   PrimeKG/TxGNN splits, seed 42
  01_leakage_audit.py --primekg-only         leakage checks per split
  02_run_nulls.py --primekg-only             trivial-null scores, seed 42
  05_e1_e2_multiseed_and_topk.py --stage e1 --resume
                                             multi-seed (5 seeds x 6 splits
                                             + Alzheimer split build) nulls
Then margins.json is extracted from step1/step2/step5 outputs plus the
published values in published_results.json. Similarity-rule margins are
reported from both step2 (seed 42, top-10 similar diseases by shared train1
neighbors) and step5 e1 (mean across seeds, top10_neighbors_weighted),
labelled by source; published BioPathNet MRR is Table 1 indication MRR.
"""
import argparse
import json
import os
import shutil
import statistics
import subprocess
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
AREAS = ["adrenal_gland", "anemia", "cardiovascular", "cell_proliferation",
         "mental_health", "random"]


def log(msg):
    print(f"[published] {msg}", flush=True)


def preflight(downloads: Path):
    missing = []
    if not (downloads / "BioPathNet" / "reproduce" / "primekg"
            / "01_get_datasplit.py").is_file():
        missing.append(str(downloads / "BioPathNet"))
    if not (downloads / "TxGNN").is_dir():
        missing.append(str(downloads / "TxGNN"))
    if not (downloads / "primekg" / "kg.csv").is_file():
        missing.append(str(downloads / "primekg" / "kg.csv"))
    if missing:
        raise SystemExit(
            "ERROR: published-split inputs missing: "
            + ", ".join(missing)
            + ". Run: python3 scripts/download_sources.py "
              f"--only biopathnet,txgnn,primekg --out {downloads}")


def pt(node):
    """Metric node may be {'pt': x, 'ci_lo': ..} or a plain number."""
    if isinstance(node, dict):
        return node.get("pt")
    return node


def aggregate(published_work: Path) -> dict:
    reports = published_work / "reports"
    out = {"source_files": {}, "leakage": {}, "margins": {}}
    step1 = step2 = step5 = None
    for name, key in (("step1_leakage_audit.json", "step1"),
                      ("step2_null_scores.json", "step2"),
                      ("step5_e1_multiseed_topk.json", "step5_e1")):
        path = reports / name
        out["source_files"][key] = str(path) if path.is_file() else None
        if path.is_file():
            if key == "step1":
                step1 = json.loads(path.read_text(encoding="utf-8"))
            elif key == "step2":
                step2 = json.loads(path.read_text(encoding="utf-8"))
            else:
                step5 = json.loads(path.read_text(encoding="utf-8"))
    if step5 is None:
        parts = sorted((reports / "step5_parts").glob("e1_*_*.json"))
        if parts:
            step5 = {"jobs": [json.loads(f.read_text(encoding="utf-8"))
                              for f in parts]}
            out["source_files"]["step5_e1"] = (
                f"{len(parts)} cached parts in step5_parts/")
    published = json.loads((HERE / "published_results.json")
                           .read_text(encoding="utf-8"))
    pub_ind = (published.get("biopathnet_table1", {})
               .get("primekg_indication", {}))

    # Leakage: exact/inverse overlap + zero-shot BRG leakage per area.
    if step1:
        for area in AREAS:
            entry = step1.get(f"primekg_{area}_indication")
            if not entry:
                continue
            check1 = entry.get("check1_exact_overlap", {})
            check2 = entry.get("check2_inverse_duplicates", {})
            check4 = entry.get("check4_zeroshot_brg_leakage", {})
            out["leakage"][area] = {
                "n_test_evaluated": entry.get("n_test_evaluated"),
                "verbatim_in_any_train": check1.get("verbatim_in_any_train"),
                "undirected_pair_in_any_train":
                    check1.get("undirected_pair_in_any_train"),
                "transpose_same_rel_in_any_train":
                    check2.get("transpose_same_rel_in_any_train"),
                "test_tails_in_train1": check4.get("test_tails_in_train1"),
                "test_tails_in_train2_all":
                    check4.get("test_tails_in_train2_all"),
                "unique_test_tails_diseases":
                    check4.get("unique_test_tails_diseases"),
                "frac_test_pairs_len_le2_in_train1":
                    check4.get("frac_test_pairs_len_le2_in_train1"),
                "train2_supervision_leakage":
                    bool(check4.get("test_tails_in_train2_all")),
            }
        areas_with = [a for a, v in out["leakage"].items()
                      if v["train2_supervision_leakage"] and a != "random"]
        out["leakage_summary"] = {
            "areas_with_train2_supervision_leakage": areas_with,
            "n_areas_with_leakage_of_5_zero_shot": len(areas_with),
        }

    # Margins: similarity rule vs published BioPathNet, per area.
    step5_by_area = {}
    if step5:
        for job in step5.get("jobs", []):
            split = job.get("split")
            rel = (job.get("relations", {}).get("indication", {})
                   .get("top10_genes_weighted", {}))
            if split and rel:
                step5_by_area.setdefault(split, []).append(rel)
    for area in AREAS:
        entry = {"published_biopathnet_mrr":
                 (pub_ind.get(area) or {}).get("mrr"),
                 "published_biopathnet_hits10":
                 (pub_ind.get(area) or {}).get("hits10")}
        if step2:
            null = (step2.get(f"primekg_{area}_indication", {})
                    .get("null_c_top10_similar_diseases_shared_train1_neighbors"))
            if null:
                entry["similarity_step2_seed42"] = {
                    "method": "null_c_top10_similar_diseases_shared_train1_neighbors",
                    "per_disease_first_hit_mrr": pt(
                        null.get("per_disease_eval", {})
                        .get("per_disease_first_hit_mrr")),
                    "filtered_head_pred_mrr": pt(
                        null.get("filtered", {}).get("head_pred_t_to_h", {})
                        .get("mrr")),
                    "filtered_bidirectional_mrr": pt(
                        null.get("filtered", {}).get("bidirectional", {})
                        .get("mrr")),
                }
        jobs = step5_by_area.get(area)
        if jobs:
            def mean_of(getter):
                vals = [getter(j) for j in jobs]
                vals = [v for v in vals if isinstance(v, (int, float))]
                return float(statistics.mean(vals)) if vals else None
            entry["similarity_step5_e1_multiseed"] = {
                "method": "top10_genes_weighted",
                "n_seeds": len(jobs),
                "disease_filtered_mrr10_mean": mean_of(
                    lambda j: pt(j.get("disease_filtered", {}).get("mrr10"))),
                "disease_filtered_auprc_mean": mean_of(
                    lambda j: pt(j.get("disease_filtered", {}).get("auprc"))),
                "triple_filtered_head_pred_mrr_mean": mean_of(
                    lambda j: pt(j.get("triple", {}).get("filtered", {})
                                 .get("head_pred_t_to_h", {}).get("mrr"))),
            }
        sim = None
        if "similarity_step5_e1_multiseed" in entry:
            sim = entry["similarity_step5_e1_multiseed"][
                "triple_filtered_head_pred_mrr_mean"]
            entry["similarity_mrr_source"] = \
                "step5 e1 top10_genes_weighted triple filtered head_pred mrr, seed mean"
        elif "similarity_step2_seed42" in entry:
            sim = entry["similarity_step2_seed42"]["per_disease_first_hit_mrr"]
            entry["similarity_mrr_source"] = \
                "step2 seed42 top10 neighbors per-disease first-hit MRR"
        entry["similarity_mrr"] = sim
        entry["similarity"] = {
            "mrr_mean_multiseed_top10_indication": sim,
            "source": entry.get("similarity_mrr_source"),
        }
        if sim is not None and entry["published_biopathnet_mrr"] is not None:
            entry["margin_similarity_minus_published"] = \
                sim - entry["published_biopathnet_mrr"]
        out["margins"][area] = entry
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path,
                    default=Path(os.environ.get("BENCH_WORK", REPO_ROOT / "work")))
    ap.add_argument("--downloads", type=Path,
                    default=Path(os.environ.get("BENCH_DOWNLOADS",
                                                REPO_ROOT / "downloads")))
    ap.add_argument("--stages", default="00,01,02,05",
                    help="comma list subset of 00,01,02,05,aggregate")
    ap.add_argument("--primekg-only", action="store_true", default=True,
                    help="default and only mode of this wrapper (kept for "
                         " symmetry with stage 00)")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--force", action="store_true",
                    help="rerun stages 01/02 even if their outputs exist")
    args = ap.parse_args(argv)
    work = args.work.resolve()
    downloads = args.downloads.resolve()
    published_work = work / "published"
    stages = [s.strip() for s in args.stages.split(",") if s.strip()]
    env = dict(os.environ,
               BENCH_WORK=str(work),
               BENCH_DOWNLOADS=str(downloads),
               BENCH_PUBLISHED_WORK=str(published_work))
    commands = {
        "00": [sys.executable, HERE / "00_inventory_and_fetch.py",
               "--primekg-only", "--work", work, "--downloads", downloads],
        "01": [sys.executable, HERE / "01_leakage_audit.py", "--primekg-only"],
        "02": [sys.executable, HERE / "02_run_nulls.py", "--primekg-only"],
        # Paper-reported values only: five disease areas, seed 42.
        # The similarity rule uses train1 only, so its indication values
        # are identical across seeds; rerunning every seed, relation,
        # and area reproduces no additional paper number.
        "05": None,
    }
    unknown = [s for s in stages if s not in commands and s != "aggregate"]
    if unknown:
        ap.error(f"unknown stages {unknown}; choose from 00,01,02,05,aggregate")
    if any(s in commands for s in stages):
        preflight(downloads)
    stage_outputs = {
        "01": published_work / "reports" / "step1_leakage_audit.json",
        "02": published_work / "reports" / "step2_null_scores.json",
    }
    for stage in stages:
        if stage == "aggregate":
            continue
        if (not args.force and stage in stage_outputs
                and stage_outputs[stage].is_file()):
            log(f"stage {stage}: skip, {stage_outputs[stage]} exists "
                "(--force to rerun)")
            continue
        if stage == "05":
            cmds = [[sys.executable,
                     HERE / "05_e1_e2_multiseed_and_topk.py",
                     "--stage", "e1", "--resume", "--only", f"{area}:42"]
                    for area in AREAS if area != "random"]
        else:
            cmds = [commands[stage]]
        for cmd in cmds:
            cmd = [str(c) for c in cmd]
            log(" ".join(cmd))
            if not args.dry_run:
                t0 = time.time()
                subprocess.run(cmd, check=True, cwd=HERE, env=env)
                log(f"stage {stage} done in {time.time() - t0:.0f}s")
    margins = aggregate(published_work)
    margins_path = published_work / "margins.json"
    log(f"margins -> {margins_path}")
    log(json.dumps({"leakage_summary": margins.get("leakage_summary"),
                    "margins": {a: {"similarity_mrr": m.get("similarity_mrr"),
                                    "published": m.get("published_biopathnet_mrr"),
                                    "margin": m.get("margin_similarity_minus_published")}
                                for a, m in margins["margins"].items()}},
                   indent=2))
    if not args.dry_run:
        published_work.mkdir(parents=True, exist_ok=True)
        margins_path.write_text(json.dumps(margins, indent=2) + "\n",
                                encoding="utf-8")
        # Mirror into work/outputs so the compare stage (which scans
        # work/outputs) sees the published-split results.
        mirror = work / "outputs" / "biopathnet_reanalysis"
        mirror.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(margins_path, work / "outputs" / "published_margins.json")
        for step_file in (published_work / "reports").glob("step*.json"):
            shutil.copyfile(step_file, mirror / step_file.name)
        log(f"mirrored margins + step JSONs to {mirror}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
