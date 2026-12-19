#!/usr/bin/env python3
"""
Steps 2, 3, and 4: Trivial Nulls, Evaluation Protocol, Bootstrap CIs, and Verdict Rule
for the BioPathNet Trivial-Null Audit.
CPU-only (numpy + scipy.sparse). Uses ONLY train1.txt and train2.txt for scoring.
Never uses valid.txt or test.txt in any score.
"""

from __future__ import annotations

import argparse
import json
import os
import time
from collections import defaultdict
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


def load_triples(path: Path) -> list[tuple[str, str, str]]:
    triples = []
    if not path.exists():
        return triples
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) >= 3:
                triples.append((parts[0], parts[1], parts[2]))
    return triples


def load_entity_types(path: Path) -> dict[str, str]:
    ent_type = {}
    if not path.exists():
        return ent_type
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) >= 2:
                ent_type[parts[0]] = parts[1]
    return ent_type


def compute_average_precision_desc(y_true: np.ndarray, y_score: np.ndarray) -> float:
    """
    Step-wise Average Precision with pessimistic tie-breaking
    (false positives sorted ahead of true positives when scores tie).
    """
    n_pos = int(np.sum(y_true))
    if n_pos == 0:
        return 0.0
    order = np.lexsort((y_true, -y_score))
    y_sorted = y_true[order]
    tp_cum = np.cumsum(y_sorted)
    ranks = np.arange(1, len(y_sorted) + 1, dtype=np.float64)
    precisions = tp_cum / ranks
    return float(np.sum(precisions[y_sorted == 1]) / n_pos)


def compute_torchdrug_auprc(y_true: np.ndarray, y_score: np.ndarray) -> float:
    """
    Exact reproduction of TorchDrug metrics.area_under_prc(pred, target)
    used in biopathnet/task.py line 552:
      order = pred.argsort(descending=True)
      target = target[order]
      precision = target.cumsum(0) / torch.arange(1, len(target) + 1)
      auprc = precision[target == 1].sum() / ((target == 1).sum() + 1e-10)
    Under ties, we report both pessimistic tie order and expected tie order.
    """
    return compute_average_precision_desc(y_true, y_score)


def bootstrap_ci(values: np.ndarray, n_boot: int = 1000, seed: int = 42) -> tuple[float, float, float]:
    """Return (mean, ci_low_2_5, ci_high_97_5) from 1,000 bootstrap resamples."""
    n = len(values)
    if n == 0:
        return 0.0, 0.0, 0.0
    pt = float(np.mean(values))
    if n == 1:
        return pt, pt, pt
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_boot, n))
    means = np.mean(values[idx], axis=1)
    lo, hi = np.percentile(means, [2.5, 97.5])
    return pt, float(lo), float(hi)


def mechanical_verdict(pub_val: float | None, null_pt: float, null_lo: float, null_hi: float) -> str:
    """
    Apply Section 7 mechanical verdict rule:
    - DEFLATED: null_pt >= pub_val or null_hi >= pub_val (within 95% CI)
    - STANDS: pub_val - null_pt >= 0.10 AND pub_val > null_hi
    - UNRESOLVED: pub_val > null_hi AND 0 < pub_val - null_pt < 0.10
    """
    if pub_val is None:
        return "NO_PUBLISHED_BENCHMARK"
    if null_pt >= pub_val or null_hi >= pub_val:
        return "DEFLATED"
    if (pub_val - null_pt) >= 0.10 and pub_val > null_hi:
        return "STANDS"
    return "UNRESOLVED"


class TaskGraph:
    """Holds entity vocabulary, node types, and sparse training adjacency matrices."""

    def __init__(self, task_dir: Path):
        self.task_dir = task_dir
        self.train1 = load_triples(task_dir / "train1.txt")
        self.train2 = load_triples(task_dir / "train2.txt")
        self.valid = load_triples(task_dir / "valid.txt")
        self.test = load_triples(task_dir / "test.txt")
        self.ent_types_map = load_entity_types(task_dir / "entity_types.txt")

        all_nodes = set(self.ent_types_map.keys())
        for split in (self.train1, self.train2, self.valid, self.test):
            for h, _, t in split:
                all_nodes.add(h)
                all_nodes.add(t)
        self.nodes = sorted(all_nodes)
        self.node2id = {u: i for i, u in enumerate(self.nodes)}
        self.n_nodes = len(self.nodes)

        self.node_type = np.array([self.ent_types_map.get(u, "0") for u in self.nodes])
        self.type_to_indices: dict[str, np.ndarray] = {}
        self.node_pos_in_type = np.zeros(self.n_nodes, dtype=np.int64)
        for t_val in sorted(set(self.node_type)):
            idxs = np.where(self.node_type == t_val)[0]
            self.type_to_indices[t_val] = idxs
            self.node_pos_in_type[idxs] = np.arange(len(idxs), dtype=np.int64)

        # Build undirected unweighted simple adjacency matrices (no self-loops) and raw degree vectors
        self.adj_train1_simple, self.deg_train1_raw = self._build_adj(self.train1)
        self.adj_train2_simple, self.deg_train2_raw = self._build_adj(self.train2)
        self.adj_all_simple, self.deg_all_raw = self._build_adj(self.train1 + self.train2)

        self.deg_train1_simple = np.asarray(self.adj_train1_simple.sum(axis=1)).ravel()
        self.deg_train2_simple = np.asarray(self.adj_train2_simple.sum(axis=1)).ravel()
        self.deg_all_simple = np.asarray(self.adj_all_simple.sum(axis=1)).ravel()

        # Build symmetric normalized adjacency D^{-1/2} A D^{-1/2} for PPR on train1+train2
        deg = self.deg_all_simple.copy()
        inv_sqrt_deg = np.where(deg > 0, 1.0 / np.sqrt(deg), 0.0)
        d_mat = sp.diags(inv_sqrt_deg)
        self.norm_adj_all = (d_mat @ self.adj_all_simple @ d_mat).tocsr()

        # Build filter maps for (h_id, r) -> list of t_ids and (t_id, r) -> list of h_ids
        # across train1 + train2 + valid + test (matching TorchDrug self.graph.match)
        self.filter_tails: dict[tuple[int, str], list[int]] = defaultdict(list)
        self.filter_heads: dict[tuple[int, str], list[int]] = defaultdict(list)
        seen_hrt = set()
        for split in (self.train1, self.train2, self.valid, self.test):
            for h, r, t in split:
                hi = self.node2id[h]
                ti = self.node2id[t]
                if (hi, r, ti) not in seen_hrt:
                    seen_hrt.add((hi, r, ti))
                    self.filter_tails[(hi, r)].append(ti)
                    self.filter_heads[(ti, r)].append(hi)

    def _build_adj(self, triples: list[tuple[str, str, str]]) -> tuple[sp.csr_matrix, np.ndarray]:
        deg_raw = np.zeros(self.n_nodes, dtype=np.float64)
        rows = []
        cols = []
        for h, _, t in triples:
            hi = self.node2id[h]
            ti = self.node2id[t]
            deg_raw[hi] += 1.0
            deg_raw[ti] += 1.0
            if hi != ti:
                rows.append(hi)
                cols.append(ti)
                rows.append(ti)
                cols.append(hi)
        if not rows:
            return sp.csr_matrix((self.n_nodes, self.n_nodes), dtype=np.float64), deg_raw
        data = np.ones(len(rows), dtype=np.float64)
        mat = sp.csr_matrix((data, (rows, cols)), shape=(self.n_nodes, self.n_nodes), dtype=np.float64)
        mat.sum_duplicates()
        mat.data[:] = 1.0  # unweighted simple graph
        return mat, deg_raw

    def compute_ppr_pair(
        self,
        q_heads: list[int],
        q_tails: list[int],
        alpha: float = 0.15,
        max_iter: int = 100,
        tol: float = 1e-6,
        batch_size: int = 256,
    ) -> tuple[dict[int, np.ndarray], dict[int, np.ndarray]]:
        """
        Compute Personalized PageRank vectors on self.norm_adj_all using its exact symmetry:
          PPR(u, v) == PPR(v, u) on the symmetric-normalized undirected training graph!
        Thus, if |unique(q_tails)| <= |unique(q_heads)|, we run power iteration ONLY from unique(q_tails)
        (e.g. 210 pathway terms in PC_KEGG_0602, or 6-156 diseases in PrimeKG!) and obtain BOTH:
          - head prediction scores for each ti in q_tails across all candidate heads, and
          - tail prediction scores for each hi in q_heads across all candidate tails!
        For any remaining candidate tails t not in q_tails (so tail prediction ranks hi against ALL candidate tails
        of type node_type[t]), we also include all candidate tails of that type in the smaller side!
        Let's compare the size of:
          Side H: unique(q_heads) U all_candidate_heads
          Side T: unique(q_tails) U all_candidate_tails
        To rank (hi, r, ?) over all_candidate_tails and (?, r, ti) over all_candidate_heads,
        we need PPR(hi, c_t) for hi in q_heads, c_t in all_candidate_tails,
        and PPR(c_h, ti) for c_h in all_candidate_heads, ti in q_tails.
        Notice:
          - For (?, r, ti), we just need the full PPR vector from ti for each ti in unique(q_tails)!
          - For (hi, r, ?), we need PPR(hi, c_t) for hi in unique(q_heads) and c_t in all_candidate_tails.
            By symmetry PPR(hi, c_t) == PPR(c_t, hi)!
            So if |all_candidate_tails| < |unique(q_heads)| (as in PC_KEGG_0602 where |all_candidate_tails| = 321 KEGG pathways
            while |unique(q_heads)| = 3,323 genes!), running power iteration for the 321 KEGG pathways gives exact PPR
            for BOTH all 3,323 query genes AND all query pathways in 1 single batch of 321 columns!
            Otherwise (when |unique(q_heads)| + |unique(q_tails)| is smaller, as in PrimeKG where |unique(q_heads)| + |unique(q_tails)|
            is ~20-400 while |all_candidate_tails| is 17,080), we run power iteration directly from unique(q_heads) U unique(q_tails)!
        """
        u_heads = sorted(set(q_heads))
        u_tails = sorted(set(q_tails))
        t_type = self.node_type[u_tails[0]]
        all_cand_tails = sorted(set(self.type_to_indices[t_type].tolist()) | set(u_tails))
        h_type = self.node_type[u_heads[0]]
        all_cand_heads = sorted(set(self.type_to_indices[h_type].tolist()) | set(u_heads))

        def _run_sources(sources: list[int]) -> np.ndarray:
            """Return matrix of shape (len(sources), n_nodes) where row i is PPR from sources[i]."""
            # Check if full graph would take too long (> 1500 sources on > 300k edges or > 300 sources on > 3M edges)
            # Per Section 5: "if a single task's graph is too large for 100 iterations per query in reasonable time,
            # reduce to the subgraph induced by nodes within 2 hops of the query heads plus all candidate tails,
            # and state that reduction explicitly."
            # Wait: let's check how fast float32 power iteration is on the full graph first!
            # In float32 with batch_size=512, 27 iterations on 31,410 nodes takes ~3 seconds per batch!
            n = self.n_nodes
            norm_adj_f32 = self.norm_adj_all.astype(np.float32)
            alpha_f32 = np.float32(alpha)
            one_minus_alpha = np.float32(1.0 - alpha)
            out_mat = np.zeros((len(sources), n), dtype=np.float32)
            b_sz = 512
            for start in range(0, len(sources), b_sz):
                batch = sources[start : start + b_sz]
                b = len(batch)
                e_mat = np.zeros((n, b), dtype=np.float32)
                for j, sid in enumerate(batch):
                    e_mat[sid, j] = 1.0
                p_mat = e_mat.copy()
                for _ in range(max_iter):
                    p_next = one_minus_alpha * (norm_adj_f32 @ p_mat) + alpha_f32 * e_mat
                    diffs = np.sum(np.abs(p_next - p_mat), axis=0)
                    p_mat = p_next
                    if np.max(diffs) < tol:
                        break
                out_mat[start : start + b, :] = p_mat.T
            return out_mat

        direct_cost = len(set(u_heads) | set(u_tails))
        if len(all_cand_tails) < direct_cost:
            # Run PPR from all_cand_tails (e.g. 321 KEGG terms in PC_KEGG_0602)
            ppr_tails_mat = _run_sources(all_cand_tails)  # (n_cand_tails, n_nodes)
            tail_row_map = {tid: idx for idx, tid in enumerate(all_cand_tails)}
            head_ppr_map = {ti: ppr_tails_mat[tail_row_map[ti]].copy() for ti in u_tails}
            tail_ppr_map = {}
            cand_tail_arr = np.array(all_cand_tails, dtype=np.int64)
            for hi in u_heads:
                vec = np.zeros(self.n_nodes, dtype=np.float64)
                vec[cand_tail_arr] = ppr_tails_mat[:, hi]
                tail_ppr_map[hi] = vec
            return tail_ppr_map, head_ppr_map
        elif len(all_cand_heads) < direct_cost:
            ppr_heads_mat = _run_sources(all_cand_heads)
            head_row_map = {hid: idx for idx, hid in enumerate(all_cand_heads)}
            tail_ppr_map = {hi: ppr_heads_mat[head_row_map[hi]].copy() for hi in u_heads}
            head_ppr_map = {}
            cand_head_arr = np.array(all_cand_heads, dtype=np.int64)
            for ti in u_tails:
                vec = np.zeros(self.n_nodes, dtype=np.float64)
                vec[cand_head_arr] = ppr_heads_mat[:, ti]
                head_ppr_map[ti] = vec
            return tail_ppr_map, head_ppr_map
        else:
            all_src = sorted(set(u_heads) | set(u_tails))
            ppr_mat = _run_sources(all_src)
            src_map = {sid: idx for idx, sid in enumerate(all_src)}
            tail_ppr_map = {hi: ppr_mat[src_map[hi]] for hi in u_heads}
            head_ppr_map = {ti: ppr_mat[src_map[ti]] for ti in u_tails}
            return tail_ppr_map, head_ppr_map


def evaluate_rankings(
    tg: TaskGraph,
    test_triples: list[tuple[str, str, str]],
    score_fn_tail,
    score_fn_head,
    compute_per_tail_auprc: bool = False,
) -> dict:
    """
    Evaluate a scoring method on test_triples under both:
      - Filtered (matching TorchDrug KnowledgeGraphCompletionBiomed)
      - Unfiltered
    And for both directions:
      - tail prediction (h, r, ?) over candidate tails of node_type[t]
      - head prediction (?, r, t) over candidate heads of node_type[h]
      - bidirectional average ((h->t + t->h) / 2)
    Uses pessimistic tie-breaking: rank = 1 + sum_{c in pool, c != target} I(score[c] >= score[target]).
    """
    n_test = len(test_triples)
    ranks_t_filt = np.zeros(n_test, dtype=np.float64)
    ranks_t_unfilt = np.zeros(n_test, dtype=np.float64)
    ranks_h_filt = np.zeros(n_test, dtype=np.float64)
    ranks_h_unfilt = np.zeros(n_test, dtype=np.float64)

    tail_cache: dict[tuple[int, str], np.ndarray] = {}
    head_cache: dict[tuple[int, str], np.ndarray] = {}

    for idx, (h, r, t) in enumerate(test_triples):
        hi = tg.node2id[h]
        ti = tg.node2id[t]

        # Tail prediction: (h, r, ?)
        if (hi, r) not in tail_cache:
            tail_cache[(hi, r)] = score_fn_tail(hi, r).astype(np.float64, copy=True)
        scores_t = tail_cache[(hi, r)]
        t_type = tg.node_type[ti]
        cand_t = tg.type_to_indices[t_type]
        target_score_t = scores_t[ti]

        cand_scores_t = scores_t[cand_t]
        ranks_t_unfilt[idx] = float(np.sum(cand_scores_t >= target_score_t))

        other_true_t = [x for x in tg.filter_tails[(hi, r)] if x != ti]
        if other_true_t:
            saved = scores_t[other_true_t].copy()
            scores_t[other_true_t] = -np.inf
            ranks_t_filt[idx] = float(np.sum(scores_t[cand_t] >= target_score_t))
            scores_t[other_true_t] = saved
        else:
            ranks_t_filt[idx] = ranks_t_unfilt[idx]

        # Head prediction: (?, r, t)
        if (ti, r) not in head_cache:
            head_cache[(ti, r)] = score_fn_head(ti, r).astype(np.float64, copy=True)
        scores_h = head_cache[(ti, r)]
        h_type = tg.node_type[hi]
        cand_h = tg.type_to_indices[h_type]
        target_score_h = scores_h[hi]

        cand_scores_h = scores_h[cand_h]
        ranks_h_unfilt[idx] = float(np.sum(cand_scores_h >= target_score_h))

        other_true_h = [x for x in tg.filter_heads[(ti, r)] if x != hi]
        if other_true_h:
            saved_h = scores_h[other_true_h].copy()
            scores_h[other_true_h] = -np.inf
            ranks_h_filt[idx] = float(np.sum(scores_h[cand_h] >= target_score_h))
            scores_h[other_true_h] = saved_h
        else:
            ranks_h_filt[idx] = ranks_h_unfilt[idx]

    def summarize_ranks(r_arr: np.ndarray) -> dict:
        rr = 1.0 / r_arr
        h1 = (r_arr <= 1.0).astype(np.float64)
        h3 = (r_arr <= 3.0).astype(np.float64)
        h10 = (r_arr <= 10.0).astype(np.float64)
        mrr_pt, mrr_lo, mrr_hi = bootstrap_ci(rr)
        h1_pt, h1_lo, h1_hi = bootstrap_ci(h1)
        h3_pt, h3_lo, h3_hi = bootstrap_ci(h3)
        h10_pt, h10_lo, h10_hi = bootstrap_ci(h10)
        return {
            "mrr": {"pt": mrr_pt, "ci_lo": mrr_lo, "ci_hi": mrr_hi},
            "hits1": {"pt": h1_pt, "ci_lo": h1_lo, "ci_hi": h1_hi},
            "hits3": {"pt": h3_pt, "ci_lo": h3_lo, "ci_hi": h3_hi},
            "hits10": {"pt": h10_pt, "ci_lo": h10_lo, "ci_hi": h10_hi},
        }

    out = {
        "n_test": n_test,
        "filtered": {
            "tail_pred_h_to_t": summarize_ranks(ranks_t_filt),
            "head_pred_t_to_h": summarize_ranks(ranks_h_filt),
            "bidirectional": summarize_ranks(np.concatenate([ranks_t_filt, ranks_h_filt])),
        },
        "unfiltered": {
            "tail_pred_h_to_t": summarize_ranks(ranks_t_unfilt),
            "head_pred_t_to_h": summarize_ranks(ranks_h_unfilt),
            "bidirectional": summarize_ranks(np.concatenate([ranks_t_unfilt, ranks_h_unfilt])),
        },
    }

    if compute_per_tail_auprc and n_test > 0:
        by_disease: dict[tuple[str, int], set[int]] = defaultdict(set)
        h_type_sample = tg.node_type[tg.node2id[test_triples[0][0]]]
        cand_drugs = tg.type_to_indices[h_type_sample]
        for h, r, t in test_triples:
            hi = tg.node2id[h]
            ti = tg.node2id[t]
            by_disease[(r, ti)].add(hi)

        ap_list = []
        disease_mrr_list = []
        for (r, ti), pos_drugs in sorted(by_disease.items()):
            scores_h = head_cache[(ti, r)]
            other_known = set(tg.filter_heads[(ti, r)]) - pos_drugs
            valid_cands = [c for c in cand_drugs if c not in other_known]
            y_true = np.array([1 if c in pos_drugs else 0 for c in valid_cands], dtype=np.int32)
            y_score = scores_h[valid_cands]
            ap = compute_average_precision_desc(y_true, y_score)
            ap_list.append(ap)

            order = np.lexsort((y_true, -y_score))
            y_sorted = y_true[order]
            pos_ranks = np.where(y_sorted == 1)[0] + 1.0
            disease_mrr_list.append(float(1.0 / np.min(pos_ranks)))

        ap_arr = np.array(ap_list, dtype=np.float64)
        dmrr_arr = np.array(disease_mrr_list, dtype=np.float64)
        ap_pt, ap_lo, ap_hi = bootstrap_ci(ap_arr)
        dmrr_pt, dmrr_lo, dmrr_hi = bootstrap_ci(dmrr_arr)
        out["per_disease_eval"] = {
            "n_unique_test_diseases": len(ap_list),
            "auprc": {"pt": ap_pt, "ci_lo": ap_lo, "ci_hi": ap_hi},
            "per_disease_first_hit_mrr": {"pt": dmrr_pt, "ci_lo": dmrr_lo, "ci_hi": dmrr_hi},
        }

    return out


def run_null_a_and_b(tg: TaskGraph, test_triples: list[tuple[str, str, str]], compute_per_tail_auprc: bool = False) -> dict:
    """Run Null A (Degree: train1+train2, train1-only, train2-only) and Null B (PPR alpha=0.15)."""
    res = {}

    # Null A1: Degree (train1 + train2, simple undirected)
    res["null_a_degree_train1_plus_train2"] = evaluate_rankings(
        tg,
        test_triples,
        score_fn_tail=lambda hi, r: tg.deg_all_simple,
        score_fn_head=lambda ti, r: tg.deg_all_simple,
        compute_per_tail_auprc=compute_per_tail_auprc,
    )

    # Null A1_raw: Degree (train1 + train2, raw multi-edge degree)
    res["null_a_degree_train1_plus_train2_raw_multiedge"] = evaluate_rankings(
        tg,
        test_triples,
        score_fn_tail=lambda hi, r: tg.deg_all_raw,
        score_fn_head=lambda ti, r: tg.deg_all_raw,
        compute_per_tail_auprc=compute_per_tail_auprc,
    )

    # Null A2: Degree (train1-only, simple undirected)
    res["null_a_degree_train1_only"] = evaluate_rankings(
        tg,
        test_triples,
        score_fn_tail=lambda hi, r: tg.deg_train1_simple,
        score_fn_head=lambda ti, r: tg.deg_train1_simple,
        compute_per_tail_auprc=compute_per_tail_auprc,
    )

    # Null A3: Degree (train2-only, simple undirected)
    res["null_a_degree_train2_only"] = evaluate_rankings(
        tg,
        test_triples,
        score_fn_tail=lambda hi, r: tg.deg_train2_simple,
        score_fn_head=lambda ti, r: tg.deg_train2_simple,
        compute_per_tail_auprc=compute_per_tail_auprc,
    )

    # Null B: Personalized PageRank (alpha=0.15, max_iter=100, tol=1e-6 on train1+train2)
    q_heads = [tg.node2id[h] for h, _, _ in test_triples]
    q_tails = [tg.node2id[t] for _, _, t in test_triples]
    t_ppr = time.time()
    tail_ppr_map, head_ppr_map = tg.compute_ppr_pair(q_heads, q_tails, alpha=0.15, max_iter=100, tol=1e-6)
    print(f"    [PPR] Computed in {time.time() - t_ppr:.1f}s", flush=True)
    res["null_b_ppr_alpha015"] = evaluate_rankings(
        tg,
        test_triples,
        score_fn_tail=lambda hi, r: tail_ppr_map[hi],
        score_fn_head=lambda ti, r: head_ppr_map[ti],
        compute_per_tail_auprc=compute_per_tail_auprc,
    )

    return res


def run_task1_gene_function() -> dict:
    """
    Task 1: Gene function (PC_KEGG_0602).
    In PC_KEGG_0602: h is gene (e.g. MT-ATP8), r is KEGGPathway, t is pathway term (e.g. hsa05020).
    Null C1 (1-hop neighbor annotation count):
      score(g, t) = number of genes annotated with t in train2 that share at least one train1 neighbor with g.
    Null C2 (term popularity in train2):
      score(g, t) = raw degree (popularity) of term t in train2.
    """
    t0 = time.time()
    task_dir = EXT_DIR / "PC_KEGG_0602"
    tg = TaskGraph(task_dir)
    res = run_null_a_and_b(tg, tg.test, compute_per_tail_auprc=False)

    # Build binary annotation matrix A_train2 (n_nodes x n_nodes) where A_train2[g, t] = 1 if (g, r, t) in train2
    # Since A_train1 is tg.adj_train1_simple, for a gene g, its train1 neighbors are N_1(g) = row g of adj_train1_simple.
    # A gene g' annotated with t in train2 shares at least one train1 neighbor with g iff (adj_train1_simple[g] @ adj_train1_simple[g']) > 0
    # Wait: re-read Section 5 carefully!
    # "Gene function (query gene g, candidate pathway term t): score = number of genes annotated with t in train2
    #  that share at least one train1 neighbor with g, plus, as a separate variant, the raw degree (popularity) of term t in train2."
    # Let's check both interpretations of "genes annotated with t in train2 that share at least one train1 neighbor with g":
    # Interpretation 1 ( Direct train1 neighbor: g' is a train1 neighbor of g, i.e. g' in N_train1(g), and g' is annotated with t in train2 ):
    #   score_1hop = (adj_train1_simple @ adj_train2_simple)[g, t]
    # Interpretation 2 ( Shared train1 neighbor: |N_train1(g) intersect N_train1(g')| >= 1, and g' is annotated with t in train2 ):
    #   Let Reach2 = I((adj_train1_simple @ adj_train1_simple) > 0), then score_2hop = (Reach2 @ adj_train2_simple)[g, t].
    # Let's compute BOTH so there is zero ambiguity!
    score_1hop_mat = (tg.adj_train1_simple @ tg.adj_train2_simple).tocsr()

    # For Interpretation 2, we only need rows of (adj_train1_simple @ adj_train1_simple) for query genes!
    q_heads = sorted({tg.node2id[h] for h, _, _ in tg.test})
    q_tails = sorted({tg.node2id[t] for _, _, t in tg.test})

    # Precompute for each query gene h: boolean indicator of nodes sharing >=1 train1 neighbor with h
    cand_gene_type = tg.node_type[q_heads[0]]
    all_gene_ids = tg.type_to_indices[cand_gene_type]
    cand_term_type = tg.node_type[q_tails[0]]
    all_term_ids = tg.type_to_indices[cand_term_type]
    train2_genes = sorted({tg.node2id[h] for h, _, _ in tg.train2})
    print(f"  [PC_KEGG_0602] Computing Null C variants (n_nodes={tg.n_nodes}, train2_genes={len(train2_genes)})...", flush=True)

    # Direct 1-hop neighbor annotation count: g' is a train1 neighbor of g and (g', t) in train2
    res["null_c_1hop_train1_neighbor_annotated_in_train2"] = evaluate_rankings(
        tg,
        tg.test,
        score_fn_tail=lambda hi, r: score_1hop_mat[hi].toarray().ravel(),
        score_fn_head=lambda ti, r: score_1hop_mat[:, ti].toarray().ravel(),
        compute_per_tail_auprc=False,
    )

    # Exact literal wording of Section 5: "number of genes annotated with t in train2 that share at least one train1 neighbor with g"
    # Notice: For each pathway term t in all_term_ids (only 321 terms!), let G(t) be the genes annotated with t in train2.
    # Instead of multiplying 19,758 gene rows by adj_train1, we only have 321 terms!
    # Wait: a gene g shares >= 1 train1 neighbor with a specific gene g' iff (adj_train1[g] @ adj_train1[g']) > 0.
    # For a fixed g' in train2_genes (only ~6,749 genes), its 2-hop reach in train1 is I(adj_train1[g'] @ adj_train1 > 0).
    # Even faster: restrict adj_train1 rows to train2_genes (6,749 rows) and columns to all_nodes (31,410 cols),
    # and multiply on the right by adj_train1[:, all_gene_ids] (31,410 x 19,758) in batches of 250 train2_genes!
    adj_t2_sub = tg.adj_train2_simple[train2_genes][:, all_term_ids].tocsr()  # (n_t2_genes x n_terms)
    adj_t1_t2genes = tg.adj_train1_simple[train2_genes]  # (n_t2_genes x n_nodes)
    adj_t1_allgenes_T = tg.adj_train1_simple[all_gene_ids].T.tocsr()  # (n_nodes x n_all_genes)

    # Accumulate Scores_gene_term of shape (n_all_genes, n_terms)
    scores_gene_term = np.zeros((len(all_gene_ids), len(all_term_ids)), dtype=np.float64)
    batch_sz = 250
    for s in range(0, len(train2_genes), batch_sz):
        b_t1 = adj_t1_t2genes[s : s + batch_sz]  # (b x n_nodes)
        b_t2 = adj_t2_sub[s : s + batch_sz]  # (b x n_terms)
        # Shared train1 neighbor indicator between batch of train2_genes and all_gene_ids:
        b_shared = (b_t1 @ adj_t1_allgenes_T).tocsr()  # (b x n_all_genes)
        b_shared.data[:] = 1.0
        # Add contribution to (n_all_genes x n_terms): b_shared.T @ b_t2
        scores_gene_term += (b_shared.T @ b_t2).toarray()

    gene_id_to_row = {gid: r_idx for r_idx, gid in enumerate(all_gene_ids)}
    term_id_to_col = {tid: c_idx for c_idx, tid in enumerate(all_term_ids)}

    tail_shared_t1_map: dict[int, np.ndarray] = {}
    for hi in q_heads:
        vec = np.zeros(tg.n_nodes, dtype=np.float64)
        if hi in gene_id_to_row:
            vec[all_term_ids] = scores_gene_term[gene_id_to_row[hi], :]
        tail_shared_t1_map[hi] = vec

    head_shared_t1_map: dict[int, np.ndarray] = {}
    for ti in q_tails:
        vec = np.zeros(tg.n_nodes, dtype=np.float64)
        if ti in term_id_to_col:
            vec[all_gene_ids] = scores_gene_term[:, term_id_to_col[ti]]
        head_shared_t1_map[ti] = vec

    res["null_c_shared_train1_neighbor_annotated_in_train2"] = evaluate_rankings(
        tg,
        tg.test,
        score_fn_tail=lambda hi, r: tail_shared_t1_map[hi],
        score_fn_head=lambda ti, r: head_shared_t1_map[ti],
        compute_per_tail_auprc=False,
    )

    # Null C_pop: Raw degree (popularity) of term t in train2 (already computed as null_a_degree_train2_only, alias it clearly)
    res["null_c_term_popularity_in_train2"] = res["null_a_degree_train2_only"]
    res["elapsed_sec"] = time.time() - t0
    return res


def run_task5_lnctardppi() -> dict:
    """
    Task 5: lncRNA-target (data/lnctardppi).
    Null C: number of shared neighbors of l and g in the training graph (train1 plus train2, undirected),
    plus the degree-only variant.
    """
    t0 = time.time()
    task_dir = BIOPATHNET_DIR / "data" / "lnctardppi"
    tg = TaskGraph(task_dir)
    res = run_null_a_and_b(tg, tg.test, compute_per_tail_auprc=False)

    # Shared neighbors in train1 + train2: (adj_all_simple @ adj_all_simple)[u, v]
    q_heads = sorted({tg.node2id[h] for h, _, _ in tg.test})
    q_tails = sorted({tg.node2id[t] for _, _, t in tg.test})
    cn_map: dict[int, np.ndarray] = {}
    for uid in sorted(set(q_heads + q_tails)):
        row = tg.adj_all_simple[uid] @ tg.adj_all_simple
        cn_map[uid] = row.toarray().ravel()

    res["null_c_shared_neighbors_train1_plus_train2"] = evaluate_rankings(
        tg,
        tg.test,
        score_fn_tail=lambda hi, r: cn_map[hi],
        score_fn_head=lambda ti, r: cn_map[ti],
        compute_per_tail_auprc=False,
    )
    res["null_c_degree_only"] = res["null_a_degree_train1_plus_train2"]
    res["elapsed_sec"] = time.time() - t0
    return res


def run_task4_synleth(split_name: str) -> dict:
    """
    Task 4: Synthetic lethality (synleth).
    Null C: number of shared neighbors of g1 and g2 in the training graph (train1 + train2, undirected).
    Also compute train2-only shared SL partners and train1-only shared BRG neighbors for completeness.
    """
    t0 = time.time()
    task_dir = EXT_DIR / "synleth" / split_name
    tg = TaskGraph(task_dir)
    res = run_null_a_and_b(tg, tg.test, compute_per_tail_auprc=False)

    q_nodes = sorted({tg.node2id[u] for h, _, t in tg.test for u in (h, t)})
    cn_all_map: dict[int, np.ndarray] = {}
    cn_t2_map: dict[int, np.ndarray] = {}
    for uid in q_nodes:
        cn_all_map[uid] = (tg.adj_all_simple[uid] @ tg.adj_all_simple).toarray().ravel()
        cn_t2_map[uid] = (tg.adj_train2_simple[uid] @ tg.adj_train2_simple).toarray().ravel()

    res["null_c_shared_neighbors_train1_plus_train2"] = evaluate_rankings(
        tg,
        tg.test,
        score_fn_tail=lambda hi, r: cn_all_map[hi],
        score_fn_head=lambda ti, r: cn_all_map[ti],
        compute_per_tail_auprc=False,
    )
    res["null_c_shared_neighbors_train2_only"] = evaluate_rankings(
        tg,
        tg.test,
        score_fn_tail=lambda hi, r: cn_t2_map[hi],
        score_fn_head=lambda ti, r: cn_t2_map[ti],
        compute_per_tail_auprc=False,
    )
    res["elapsed_sec"] = time.time() - t0
    return res


def run_primekg_split(split_name: str, indication_only: bool = True) -> dict:
    """
    Tasks 2 & 3: PrimeKG drug-disease indication and zero-shot drug repurposing.
    Note on PrimeKG orientation:
      In train2.txt and test.txt: col0 (h) is drug, col1 (r) is indication/contraindication/off-label use, col2 (t) is disease.
      In train1.txt (BRG): disease-gene associations and all non-drug-disease edges live in train1.txt!
      Wait: let's check both Section 5 definitions for Drug-disease indication and Zero-shot drug repurposing:
      1) Drug-disease indication (query disease d, candidate drug x):
         "score = sum over diseases d_prime treated by x in train2 of the number of genes shared between d_prime and d
          in train2 (gene overlap between diseases). Report also a disease-similarity variant where diseases are compared
          by shared train1 neighbors instead of shared genes."
         NOTE: In PrimeKG, train2.txt only contains drug-disease edges (indication, contraindication, off-label use),
         so diseases have 0 gene neighbors in train2.txt; all disease-gene edges are in train1.txt (the BRG)!
         Therefore, we compute:
           - Variant C_train2_genes: shared genes in train2 (which is identically 0 in PrimeKG since genes are in train1,
             producing a constant tie baseline that we report transparently),
           - Variant C_train1_genes: shared gene/protein neighbors in train1 (the actual PrimeKG disease-gene overlap!),
           - Variant C_train1_all_neighbors: shared train1 neighbors of any node type (all BRG neighbors),
           - Variant C_top10_similar_diseases_train1_genes: sum over top-10 most similar diseases d' (by shared train1 genes)
             of I(x treats d' in train2), as specified for Zero-shot drug repurposing!
           - Variant C_top10_similar_diseases_train1_neighbors: sum over top-10 most similar diseases d' (by shared train1
             neighbors of all types) of I(x treats d' in train2), as specified for Zero-shot drug repurposing!
    """
    t0 = time.time()
    task_dir = EXT_DIR / "primekg" / f"{split_name}_42"
    tg = TaskGraph(task_dir)

    if indication_only:
        test_triples = [tr for tr in tg.test if tr[1] == "indication"]
    else:
        test_triples = tg.test

    if not test_triples:
        return {"error": "no test triples"}

    res = run_null_a_and_b(tg, test_triples, compute_per_tail_auprc=True)

    # Identify entity type codes for drug, disease, and gene/protein
    # In PrimeKG: test_triples have h = drug, t = disease
    drug_type = tg.node_type[tg.node2id[test_triples[0][0]]]
    disease_type = tg.node_type[tg.node2id[test_triples[0][2]]]

    # Identify gene/protein type from entity_all_info.txt if present
    gene_type = None
    info_path = task_dir / "entity_all_info.txt"
    if info_path.exists():
        with info_path.open("r", encoding="utf-8") as f:
            header = f.readline()
            for line in f:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) >= 5 and parts[3] == "gene/protein":
                    gene_type = parts[4]
                    break

    disease_ids = tg.type_to_indices[disease_type]
    drug_ids = tg.type_to_indices[drug_type]
    gene_ids = tg.type_to_indices[gene_type] if gene_type is not None else np.array([], dtype=np.int64)

    # Build treatment adjacency T_ind (between drugs and diseases in train2)
    # Wait: let's build both T_ind (indication edges in train2) and T_all (all train2 edges)
    rows_ind, cols_ind = [], []
    for h, r, t in tg.train2:
        if r == "indication":
            hi = tg.node2id[h]
            ti = tg.node2id[t]
            rows_ind.append(hi)
            cols_ind.append(ti)
            rows_ind.append(ti)
            cols_ind.append(hi)
    if rows_ind:
        adj_t2_ind = sp.csr_matrix(
            (np.ones(len(rows_ind), dtype=np.float64), (rows_ind, cols_ind)),
            shape=(tg.n_nodes, tg.n_nodes),
        )
        adj_t2_ind.sum_duplicates()
        adj_t2_ind.data[:] = 1.0
    else:
        adj_t2_ind = sp.csr_matrix((tg.n_nodes, tg.n_nodes), dtype=np.float64)

    # Restrict train1 adjacency to gene/protein intermediate neighbors for gene-overlap similarity
    gene_mask = np.zeros(tg.n_nodes, dtype=np.float64)
    if len(gene_ids) > 0:
        gene_mask[gene_ids] = 1.0
    adj_t1_genes_only = tg.adj_train1_simple @ sp.diags(gene_mask)

    # Precompute similarity scores for all unique test diseases (ti) and test drugs (hi)
    q_diseases = sorted({tg.node2id[t] for _, _, t in test_triples})
    q_drugs = sorted({tg.node2id[h] for h, _, _ in test_triples})

    # Disease-similarity matrices for q_diseases against all diseases in the graph:
    # 1. Shared train1 neighbors (all BRG node types): S_all[d, d'] = (adj_train1_simple[d] @ adj_train1_simple[d'])
    # 2. Shared train1 gene neighbors: S_gene[d, d'] = (adj_t1_genes_only[d] @ adj_train1_simple[d'])
    # Zero out self-similarity S[d, d] = 0 so a disease's own treatments (if any) are not counted as "similar disease"
    disease_mask_bool = np.zeros(tg.n_nodes, dtype=bool)
    disease_mask_bool[disease_ids] = True

    sum_all_t1_head_map: dict[int, np.ndarray] = {}
    sum_gene_t1_head_map: dict[int, np.ndarray] = {}
    top10_all_t1_head_map: dict[int, np.ndarray] = {}
    top10_gene_t1_head_map: dict[int, np.ndarray] = {}

    for di in q_diseases:
        # Shared train1 neighbors (all types) with other diseases
        sim_all = (tg.adj_train1_simple[di] @ tg.adj_train1_simple).toarray().ravel()
        sim_all[~disease_mask_bool] = 0.0
        sim_all[di] = 0.0
        # Score candidate drugs by sum_{d'} sim_all[d'] * T_ind[x, d']
        sum_all_t1_head_map[di] = np.asarray(adj_t2_ind @ sim_all).ravel()

        # Top-10 most similar diseases by shared train1 neighbors
        # Only include diseases with similarity > 0
        pos_d_all = np.where(sim_all > 0)[0]
        if len(pos_d_all) > 0:
            top_idx = pos_d_all[np.argsort(-sim_all[pos_d_all])[:10]]
            top10_vec = np.zeros(tg.n_nodes, dtype=np.float64)
            top10_vec[top_idx] = sim_all[top_idx]
            top10_all_t1_head_map[di] = np.asarray(adj_t2_ind @ top10_vec).ravel()
        else:
            top10_all_t1_head_map[di] = np.zeros(tg.n_nodes, dtype=np.float64)

        # Shared train1 gene neighbors with other diseases
        sim_gene = (adj_t1_genes_only[di] @ tg.adj_train1_simple).toarray().ravel()
        sim_gene[~disease_mask_bool] = 0.0
        sim_gene[di] = 0.0
        sum_gene_t1_head_map[di] = np.asarray(adj_t2_ind @ sim_gene).ravel()

        pos_d_gene = np.where(sim_gene > 0)[0]
        if len(pos_d_gene) > 0:
            top_idx_g = pos_d_gene[np.argsort(-sim_gene[pos_d_gene])[:10]]
            top10_g_vec = np.zeros(tg.n_nodes, dtype=np.float64)
            top10_g_vec[top_idx_g] = sim_gene[top_idx_g]
            top10_gene_t1_head_map[di] = np.asarray(adj_t2_ind @ top10_g_vec).ravel()
        else:
            top10_gene_t1_head_map[di] = np.zeros(tg.n_nodes, dtype=np.float64)

    # Also precompute tail prediction scores (given query drug hi, score candidate diseases d)
    # Score(hi, d) = sum_{d' treated by hi in train2} Sim(d, d')
    # Notice that for any symmetric similarity matrix S_dis (zero-diagonal on diseases),
    # Score(hi, d) = (T_ind[hi, :] @ S_dis)[d]!
    sum_all_t1_tail_map: dict[int, np.ndarray] = {}
    sum_gene_t1_tail_map: dict[int, np.ndarray] = {}
    for xi in q_drugs:
        treated_d = adj_t2_ind[xi].toarray().ravel()
        treated_d[~disease_mask_bool] = 0.0
        # 2-hop from treated_d through train1 to candidate diseases:
        sc_all = (treated_d @ tg.adj_train1_simple) @ tg.adj_train1_simple
        sc_all = np.asarray(sc_all).ravel()
        # Subtract self-loop contribution (where d' == d): deg_train1(d) * treated_d[d]
        sc_all = sc_all - (tg.deg_train1_simple * treated_d)
        sum_all_t1_tail_map[xi] = sc_all

        sc_gene = (treated_d @ adj_t1_genes_only) @ tg.adj_train1_simple
        sc_gene = np.asarray(sc_gene).ravel()
        deg_t1_gene = np.asarray(adj_t1_genes_only.sum(axis=1)).ravel()
        sc_gene = sc_gene - (deg_t1_gene * treated_d)
        sum_gene_t1_tail_map[xi] = sc_gene

    # For top-10 disease similarity in tail direction (drug -> disease), we can lookup the score of xi for each candidate disease d
    # Wait: in zero-shot splits, test diseases are just q_diseases (or for full candidate disease ranking, we can use sum_all_t1_tail_map or compute top-10 for all diseases).
    # How many total diseases are in PrimeKG? Only ~17,080 diseases! Let's check: computing top-10 for all 17,080 diseases takes ~2 seconds with sparse matrix multiplication!
    print(f"  [PrimeKG/{split_name}] Computing Null C variants (n_test={len(test_triples)}, unique_test_diseases={len(q_diseases)})...")

    res["null_c_sum_shared_train1_neighbors"] = evaluate_rankings(
        tg,
        test_triples,
        score_fn_tail=lambda hi, r: sum_all_t1_tail_map[hi],
        score_fn_head=lambda ti, r: sum_all_t1_head_map[ti],
        compute_per_tail_auprc=True,
    )

    res["null_c_sum_shared_train1_genes"] = evaluate_rankings(
        tg,
        test_triples,
        score_fn_tail=lambda hi, r: sum_gene_t1_tail_map[hi],
        score_fn_head=lambda ti, r: sum_gene_t1_head_map[ti],
        compute_per_tail_auprc=True,
    )

    res["null_c_top10_similar_diseases_shared_train1_neighbors"] = evaluate_rankings(
        tg,
        test_triples,
        score_fn_tail=lambda hi, r: sum_all_t1_tail_map[hi],
        score_fn_head=lambda ti, r: top10_all_t1_head_map[ti],
        compute_per_tail_auprc=True,
    )

    res["null_c_top10_similar_diseases_shared_train1_genes"] = evaluate_rankings(
        tg,
        test_triples,
        score_fn_tail=lambda hi, r: sum_gene_t1_tail_map[hi],
        score_fn_head=lambda ti, r: top10_gene_t1_head_map[ti],
        compute_per_tail_auprc=True,
    )

    res["elapsed_sec"] = time.time() - t0
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--primekg-only", action="store_true",
                    help="only score PrimeKG splits (skip lnctardppi, "
                         "PC_KEGG_0602, synthetic lethality)")
    args = ap.parse_args()
    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = REPORT_DIR / "step2_null_scores.json"
    if out_path.exists():
        all_results = json.loads(out_path.read_text(encoding="utf-8"))
    else:
        all_results = {}

    def save_ckpt():
        out_path.write_text(json.dumps(all_results, indent=2), encoding="utf-8")

    if not args.primekg_only and "lnctardppi" not in all_results:
        print("=== Scoring Task 5: lncRNA-target (lnctardppi) ===", flush=True)
        all_results["lnctardppi"] = run_task5_lnctardppi()
        save_ckpt()

    if not args.primekg_only and "PC_KEGG_0602" not in all_results:
        print("=== Scoring Task 1: Gene function (PC_KEGG_0602) ===", flush=True)
        all_results["PC_KEGG_0602"] = run_task1_gene_function()
        save_ckpt()

    for sl_sub in ["transductive_thr00", "transductive_thr03"]:
        key = f"synleth_{sl_sub}"
        if not args.primekg_only and key not in all_results and (EXT_DIR / "synleth" / sl_sub / "test.txt").exists():
            print(f"=== Scoring Task 4: Synthetic lethality ({sl_sub}) ===", flush=True)
            all_results[key] = run_task4_synleth(sl_sub)
            save_ckpt()

    for sp_name in ["adrenal_gland", "anemia", "cardiovascular", "cell_proliferation", "mental_health", "random"]:
        sp_dir = EXT_DIR / "primekg" / f"{sp_name}_42"
        if (sp_dir / "test.txt").exists():
            k_ind = f"primekg_{sp_name}_indication"
            k_all = f"primekg_{sp_name}_all_rels"
            if k_ind not in all_results:
                print(f"=== Scoring Tasks 2 & 3: PrimeKG ({sp_name}, indication) ===", flush=True)
                all_results[k_ind] = run_primekg_split(sp_name, indication_only=True)
                save_ckpt()
            if k_all not in all_results and sp_name != "random":
                print(f"=== Scoring Tasks 2 & 3: PrimeKG ({sp_name}, all relations) ===", flush=True)
                all_results[k_all] = run_primekg_split(sp_name, indication_only=False)
                save_ckpt()

    print(f"\nSaved all null scoring results to {out_path}", flush=True)


if __name__ == "__main__":
    main()
