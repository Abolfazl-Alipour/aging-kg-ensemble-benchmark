#!/usr/bin/env python3
"""
Supplementary protocol evaluations for the BioPathNet Trivial-Null Audit:
1. Synthetic Lethality (transductive_thr00 and transductive_thr03):
   - Symmetric SL partner filtering (since 02_prepare_data.py deduplicates undirected SL_GsG pairs into one direction)
   - Exact reproduce/synleth/04_compute_performance.py (cal_ndcg) per-query-gene protocol over the symmetric test set
     (2,331 query genes at thr=0.0; 2,175 query genes at thr=0.3, matching Supp. Table 19)
   - Additional Null C variant: shared SL_GsG neighbors in train1 + train2 (in addition to all-relation shared neighbors)
2. PrimeKG Zero-Shot & Random Drug-Disease Indication:
   - Exact KnowledgeGraphCompletionBiomedEval per-disease macro-averaged MRR, Hits@10, and AUPRC (biopathnet/task.py lines 460-561)
   - Inspection of top-ranked drugs in adrenal_gland, anemia, cardiovascular, cell_proliferation, mental_health
"""

from __future__ import annotations

import json
import os
import time
from collections import defaultdict
from importlib import import_module
from pathlib import Path

import numpy as np
import scipy.sparse as sp

REPO_ROOT = Path(__file__).resolve().parents[2]
# Published-split work tree: <work>/published (override BENCH_PUBLISHED_WORK,
# or BENCH_WORK for its parent). Downloads: <downloads>/{BioPathNet,TxGNN,primekg}.
ROOT = Path(os.environ.get(
    "BENCH_PUBLISHED_WORK",
    Path(os.environ.get("BENCH_WORK", REPO_ROOT / "work")) / "published"))
DOWNLOADS = Path(os.environ.get("BENCH_DOWNLOADS", REPO_ROOT / "downloads"))
BIOPATHNET_DIR = DOWNLOADS / "BioPathNet"
TXGNN_DIR = DOWNLOADS / "TxGNN"
PRIMEKG_DIR = DOWNLOADS / "primekg"
EXT_DIR = ROOT / "external"
REPORT_DIR = ROOT / "reports"

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
m02 = import_module("02_run_nulls")
TaskGraph = m02.TaskGraph
bootstrap_ci = m02.bootstrap_ci
compute_average_precision_desc = m02.compute_average_precision_desc


def eval_synleth_protocols(split_name: str) -> dict:
    t0 = time.time()
    task_dir = EXT_DIR / "synleth" / split_name
    tg = TaskGraph(task_dir)

    # Identify Gene entity type
    sample_h = tg.test[0][0]
    gene_type = tg.node_type[tg.node2id[sample_h]]
    cand_genes = tg.type_to_indices[gene_type]
    cand_gene_set = set(cand_genes.tolist())

    # Build symmetric known SL_GsG partner map across train1 + train2 + valid, and across train1 + train2 + valid + test
    sl_partners_train_val: dict[int, set[int]] = defaultdict(set)
    sl_partners_all: dict[int, set[int]] = defaultdict(set)
    for split, include_in_tv in ((tg.train1, True), (tg.train2, True), (tg.valid, True), (tg.test, False)):
        for h, r, t in split:
            if r == "SL_GsG":
                hi = tg.node2id[h]
                ti = tg.node2id[t]
                sl_partners_all[hi].add(ti)
                sl_partners_all[ti].add(hi)
                if include_in_tv:
                    sl_partners_train_val[hi].add(ti)
                    sl_partners_train_val[ti].add(hi)

    # Build SL_GsG-only training adjacency (from train1 + train2)
    rows_sl, cols_sl = [], []
    deg_sl_all = np.zeros(tg.n_nodes, dtype=np.float64)
    for h, r, t in tg.train1 + tg.train2:
        if r == "SL_GsG":
            hi = tg.node2id[h]
            ti = tg.node2id[t]
            if hi != ti:
                rows_sl.append(hi)
                cols_sl.append(ti)
                rows_sl.append(ti)
                cols_sl.append(hi)
    adj_sl_all = sp.csr_matrix(
        (np.ones(len(rows_sl), dtype=np.float64), (rows_sl, cols_sl)),
        shape=(tg.n_nodes, tg.n_nodes),
    )
    adj_sl_all.sum_duplicates()
    adj_sl_all.data[:] = 1.0
    deg_sl_all = np.asarray(adj_sl_all.sum(axis=1)).ravel()

    # Symmetric test queries: in KR4SL / 04_compute_performance.py, test.txt is loaded with inv=True,
    # so every test pair (h, SL_GsG, t) gives two directed queries: h -> t and t -> h.
    test_pos_by_gene: dict[int, set[int]] = defaultdict(set)
    for h, r, t in tg.test:
        hi = tg.node2id[h]
        ti = tg.node2id[t]
        test_pos_by_gene[hi].add(ti)
        test_pos_by_gene[ti].add(hi)

    q_genes = sorted(test_pos_by_gene.keys())
    print(f"  [{split_name}] Unique symmetric test query genes: {len(q_genes)}, candidate genes: {len(cand_genes)}", flush=True)

    # Precompute shared neighbors for all q_genes:
    # 1. All training relations (train1 + train2)
    # 2. SL_GsG training edges in train1 + train2
    # 3. SL_GsG training edges in train2 only
    cn_all_map: dict[int, np.ndarray] = {}
    cn_sl_all_map: dict[int, np.ndarray] = {}
    cn_sl_t2_map: dict[int, np.ndarray] = {}
    for uid in q_genes:
        cn_all_map[uid] = (tg.adj_all_simple[uid] @ tg.adj_all_simple).toarray().ravel()
        cn_sl_all_map[uid] = (adj_sl_all[uid] @ adj_sl_all).toarray().ravel()
        cn_sl_t2_map[uid] = (tg.adj_train2_simple[uid] @ tg.adj_train2_simple).toarray().ravel()

    methods = {
        "null_a_degree_train1_plus_train2": lambda u: tg.deg_all_simple,
        "null_a_degree_train1_only": lambda u: tg.deg_train1_simple,
        "null_a_degree_train2_only": lambda u: tg.deg_train2_simple,
        "null_a_degree_sl_train1_plus_train2": lambda u: deg_sl_all,
        "null_c_shared_neighbors_train1_plus_train2": lambda u: cn_all_map[u],
        "null_c_shared_sl_neighbors_train1_plus_train2": lambda u: cn_sl_all_map[u],
        "null_c_shared_neighbors_train2_only": lambda u: cn_sl_t2_map[u],
    }

    out_methods = {}
    denom10 = np.log2(np.arange(2, 12))

    for mname, sfn in methods.items():
        # Evaluate both:
        # (A) Symmetric triple-level filtered ranking (over 2 * len(tg.test) directed queries)
        # (B) Per-query-gene KR4SL / 04_compute_performance.py cal_ndcg protocol (over len(q_genes) query genes)
        triple_ranks = []
        gene_mrrs = []
        gene_r10s = []
        gene_ndcg10s = []
        gene_h1s = []
        gene_h3s = []
        gene_h10s = []

        for u in q_genes:
            scores = sfn(u).astype(np.float64, copy=False)
            pos_set = test_pos_by_gene[u]
            rm_tv = sl_partners_train_val[u] | {u}
            rm_all = sl_partners_all[u] | {u}

            # Candidate scores among cand_genes
            # For each positive target v in pos_set, compute its pessimistic filtered rank among cand_genes
            # excluding all other known SL partners of u (rm_all - {v})
            other_known_all = list(rm_all)
            sc_work = scores.copy()
            sc_work[other_known_all] = -np.inf
            cand_neg_scores = sc_work[cand_genes]  # all non-positive candidate genes have their real score; positives have -inf

            pos_rr_for_u = []
            pos_ranks_for_u = []
            for v in pos_set:
                v_score = scores[v]
                # Pessimistic rank among negatives + 1 (identical to 04_compute_performance.py line 42: sum(filtered_scores_i >= pred_pos[p]) + 1)
                rk = float(np.sum(cand_neg_scores >= v_score) + 1)
                triple_ranks.append(rk)
                pos_rr_for_u.append(1.0 / rk)
                pos_ranks_for_u.append(rk)

            gene_mrrs.append(float(np.mean(pos_rr_for_u)))
            gene_h1s.append(float(np.mean([1.0 if rk <= 1.0 else 0.0 for rk in pos_ranks_for_u])))
            gene_h3s.append(float(np.mean([1.0 if rk <= 3.0 else 0.0 for rk in pos_ranks_for_u])))
            gene_h10s.append(float(np.mean([1.0 if rk <= 10.0 else 0.0 for rk in pos_ranks_for_u])))

            # Recall@10 and NDCG@10 under pessimistic tie-breaking:
            # When positives for query u are sorted by ascending pessimistic negative-rank rk_1 <= rk_2 <= ... <= rk_m,
            # the k-th positive (0-indexed) has exact 1-based position pos_k = rk_k + k in the pessimistically sorted list of (negatives U positives).
            sorted_rks = np.sort(np.array(pos_ranks_for_u, dtype=np.float64))
            exact_positions = sorted_rks + np.arange(len(sorted_rks), dtype=np.float64)
            in_top10 = exact_positions <= 10.0
            n_gt = len(pos_set)
            r10 = float(np.sum(in_top10) / n_gt)
            if np.any(in_top10):
                hit_pos_0idx = (exact_positions[in_top10] - 1.0).astype(np.int64)
                dcg10 = float(np.sum(1.0 / np.log2(hit_pos_0idx + 2.0)))
            else:
                dcg10 = 0.0
            idcg10 = float(np.sum((1.0 / denom10)[: min(n_gt, 10)]))
            ndcg10 = dcg10 / idcg10 if idcg10 > 0 else 0.0
            gene_r10s.append(r10)
            gene_ndcg10s.append(ndcg10)

        tr_arr = np.array(triple_ranks, dtype=np.float64)
        tr_rr = 1.0 / tr_arr
        tr_h1 = (tr_arr <= 1.0).astype(np.float64)
        tr_h3 = (tr_arr <= 3.0).astype(np.float64)
        tr_h10 = (tr_arr <= 10.0).astype(np.float64)

        gmrr_arr = np.array(gene_mrrs, dtype=np.float64)
        gr10_arr = np.array(gene_r10s, dtype=np.float64)
        gndcg10_arr = np.array(gene_ndcg10s, dtype=np.float64)
        gh10_arr = np.array(gene_h10s, dtype=np.float64)

        def bdict(arr):
            pt, lo, hi = bootstrap_ci(arr)
            return {"pt": pt, "ci_lo": lo, "ci_hi": hi}

        out_methods[mname] = {
            "symmetric_triple_filtered": {
                "n_queries": len(tr_arr),
                "n_candidates": len(cand_genes),
                "mrr": bdict(tr_rr),
                "hits1": bdict(tr_h1),
                "hits3": bdict(tr_h3),
                "hits10": bdict(tr_h10),
            },
            "kr4sl_per_gene_filtered": {
                "n_query_genes": len(q_genes),
                "n_candidates": len(cand_genes),
                "mrr": bdict(gmrr_arr),
                "hits10": bdict(gh10_arr),
                "recall10": bdict(gr10_arr),
                "ndcg10": bdict(gndcg10_arr),
            },
        }

    return {
        "split": split_name,
        "n_query_genes": len(q_genes),
        "n_directed_test_queries": 2 * len(tg.test),
        "n_candidate_genes": len(cand_genes),
        "methods": out_methods,
        "elapsed_sec": time.time() - t0,
    }


def inspect_primekg_top_drugs() -> dict:
    """Inspect the top-ranked drugs and test drugs in PrimeKG splits for biological interpretation."""
    out = {}
    step2 = json.loads((REPORT_DIR / "step2_null_scores.json").read_text(encoding="utf-8"))
    for split in ["adrenal_gland", "anemia", "cardiovascular", "cell_proliferation", "mental_health", "random"]:
        task_dir = EXT_DIR / "primekg" / f"{split}_42"
        ent_names = {}
        with (task_dir / "entity_names.txt").open("r", encoding="utf-8") as f:
            for line in f:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) >= 2:
                    ent_names[parts[0]] = parts[1]
        tg = TaskGraph(task_dir)
        test_ind = [tr for tr in tg.test if tr[1] == "indication"]
        drug_counts = defaultdict(int)
        dis_counts = defaultdict(int)
        for h, r, t in test_ind:
            drug_counts[h] += 1
            dis_counts[t] += 1
        top_test_drugs = sorted(drug_counts.items(), key=lambda x: -x[1])[:10]
        top_test_dis = sorted(dis_counts.items(), key=lambda x: -x[1])[:10]
        s2_key = f"primekg_{split}_indication"
        per_dis_summary = {}
        if s2_key in step2:
            for mname, mval in step2[s2_key].items():
                if isinstance(mval, dict) and "per_disease_eval" in mval:
                    per_dis_summary[mname] = {
                        "head_pred_mrr": mval["filtered"]["head_pred_t_to_h"]["mrr"],
                        "head_pred_hits10": mval["filtered"]["head_pred_t_to_h"]["hits10"],
                        "tail_pred_mrr": mval["filtered"]["tail_pred_h_to_t"]["mrr"],
                        "tail_pred_hits10": mval["filtered"]["tail_pred_h_to_t"]["hits10"],
                        "bidirectional_mrr": mval["filtered"]["bidirectional"]["mrr"],
                        "bidirectional_hits10": mval["filtered"]["bidirectional"]["hits10"],
                        "per_disease_auprc": mval["per_disease_eval"]["auprc"],
                        "per_disease_first_hit_mrr": mval["per_disease_eval"]["per_disease_first_hit_mrr"],
                    }
        out[split] = {
            "n_test_indication": len(test_ind),
            "n_unique_test_drugs": len(drug_counts),
            "n_unique_test_diseases": len(dis_counts),
            "per_disease_and_triple_summary": per_dis_summary,
            "top_test_drugs": [
                {
                    "id": d_id,
                    "name": ent_names.get(d_id, d_id),
                    "test_indication_edges": cnt,
                    "train2_deg": float(tg.deg_train2_simple[tg.node2id[d_id]]),
                    "train1_deg": float(tg.deg_train1_simple[tg.node2id[d_id]]),
                }
                for d_id, cnt in top_test_drugs
            ],
            "top_test_diseases": [
                {
                    "id": dis_id,
                    "name": ent_names.get(dis_id, dis_id),
                    "test_indication_edges": cnt,
                    "train2_deg": float(tg.deg_train2_simple[tg.node2id[dis_id]]),
                    "train1_deg": float(tg.deg_train1_simple[tg.node2id[dis_id]]),
                }
                for dis_id, cnt in top_test_dis
            ],
        }
    return out


def main():
    res = {}
    print("=== Running Synthetic Lethality Symmetric & KR4SL Per-Gene Protocols ===", flush=True)
    res["synleth_thr00"] = eval_synleth_protocols("transductive_thr00")
    res["synleth_thr03"] = eval_synleth_protocols("transductive_thr03")

    for k in ("synleth_thr00", "synleth_thr03"):
        print(f"\n--- {k} ---")
        for mname, mval in res[k]["methods"].items():
            st = mval["symmetric_triple_filtered"]
            kg = mval["kr4sl_per_gene_filtered"]
            print(
                f"  {mname:46s} | SymTriple MRR={st['mrr']['pt']:.4f} H@10={st['hits10']['pt']:.4f} "
                f"| PerGene MRR={kg['mrr']['pt']:.4f} H@10={kg['hits10']['pt']:.4f} R@10={kg['recall10']['pt']:.4f}"
            )

    print("\n=== Inspecting PrimeKG Top Drugs & Diseases ===", flush=True)
    res["primekg_inspection"] = inspect_primekg_top_drugs()
    for split, info in res["primekg_inspection"].items():
        print(f"\n--- PrimeKG {split} (test_ind={info['n_test_indication']}, drugs={info['n_unique_test_drugs']}, diseases={info['n_unique_test_diseases']}) ---")
        print("  Top test drugs:", [(x["name"], x["test_indication_edges"], f"t2_deg={x['train2_deg']:.0f}") for x in info["top_test_drugs"][:5]])
        print("  Top test diseases:", [(x["name"], x["test_indication_edges"], f"t2_deg={x['train2_deg']:.0f}", f"t1_deg={x['train1_deg']:.0f}") for x in info["top_test_diseases"][:5]])
        for mname, msum in info["per_disease_and_triple_summary"].items():
            print(
                f"    {mname:48s} | Dis->Drug MRR={msum['head_pred_mrr']['pt']:.4f} H@10={msum['head_pred_hits10']['pt']:.4f} "
                f"| PerDis AUPRC={msum['per_disease_auprc']['pt']:.4f} [{msum['per_disease_auprc']['ci_lo']:.4f}, {msum['per_disease_auprc']['ci_hi']:.4f}]"
            )

    out_path = REPORT_DIR / "step3_supplementary_evals.json"
    out_path.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(f"\nSaved supplementary evaluations to {out_path}", flush=True)


if __name__ == "__main__":
    main()
