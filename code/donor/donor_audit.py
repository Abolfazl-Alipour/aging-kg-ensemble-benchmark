#!/usr/bin/env python3
"""Corrected donor-transfer ORACLE ceiling + deployable donor comparator.

Frozen protocol: ../PROTOCOL_FROZEN.md (2026-12-16). Inputs are built
locally into <work>/outputs/donor/cache/ by fetch_inputs.py from
<work>/exports + <work>/outputs/baselines (built automatically here when
missing); consensus reference is <work>/outputs/consensus_results.json.
Outputs go to --out (default <work>/outputs/donor).

Score family:
    s(g) = sum_d w_d * I[g in G_d] / sqrt(|G_d|),   w_d >= 0
where G_d is eligible donor d's train2 gene set restricted to the export-gene
candidate universe. The 1/sqrt(|G_d|) factor is the stated normalization:
between a raw vote (large donors dominate) and a mean (1/|G_d|).

ORACLE arm: greedy forward selection of eligible donors (re-selection
allowed, so total weights are sums of increments in {0.125, 0.25, 0.5, 1, 2, 4}), primary
objective test MRR, then coordinate-ascent refinement of the selected
donors' total weights, still maximizing test MRR. Test labels are used only
to select and weight eligible donors. This is a greedy lower bound on the
best score in the family, not a proven optimum. Sensitivity arm repeats
greedy + refinement with Hits10 as primary objective (MRR tie-break).

Deployable arm: w_d = cosine similarity between target and donor
PHENOTYPE_PRESENT sets from train1 (0 if either set is empty or disjoint).
No test labels, no top-k, no tuning.

Grading: disease to gene; candidates = saved export_genes; known positives
(valid + test target genes) other than the graded gene are filtered out;
pessimistic ties: rank = 1 + #{unfiltered non-known-positive candidates
with score >= target score}. Donor scores use a 1e-12 tie tolerance so
structural ties count pessimistically despite floating-point summation
order. Saved degree/PageRank/consensus vectors are graded with tolerance 0
for exact reproduction.
"""
import argparse
import csv
import json
import os
import sys
import math
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import rankdata

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
# Set by main() from CLI args.
CACHE = None
CONSENSUS = None
OUT = None
UNITS = [
    "mondo:0010196", "mondo:0008310", "mondo:0011913", "mondo:0012853",
    "mondo:0014157", "mondo:0957576", "mondo:0008199", "mondo:0007669",
    "mondo:0010785", "mondo:0012192", "mondo:0012522", "mondo:0100164",
    "mondo:0100165",
]
DELTAS = (0.125, 0.25, 0.5, 1.0, 2.0, 4.0)
MAX_SELECTIONS = 100
GAIN_TOL = 1e-7
TIE_EPS = 1e-12


# ---------------------------------------------------------------- grading
def metrics_from_ranks(ranks: np.ndarray) -> dict:
    return {
        "mrr": float(np.mean(1.0 / ranks)),
        "hits10": float(np.mean(ranks <= 10)),
        "hits100": float(np.mean(ranks <= 100)),
        "mean_rank": float(np.mean(ranks)),
        "median_rank": float(np.median(ranks)),
    }


def ranks_pessimistic(scores, test_idx, blocker_mask, eps=0.0):
    """rank = 1 + #{blockers with score >= target score - eps}."""
    sorted_block = np.sort(scores[blocker_mask])
    n_block = len(sorted_block)
    pos = np.searchsorted(sorted_block, scores[test_idx] - eps, side="left")
    return (1 + (n_block - pos)).astype(float)


def grade(scores, test_idx, blocker_mask, eps=0.0):
    return metrics_from_ranks(ranks_pessimistic(scores, test_idx, blocker_mask, eps))


def toy_tests():
    """Hand-checkable arithmetic for direction, ties, and filtering.

    Candidates 0..5. Known positives = {4 (valid), 5 (test)}; graded gene 5.
    Blockers are therefore {0,1,2,3}. Scores: [3, 2, 2, 0, 99, 2].
    Blockers with score >= 2: genes 0,1,2 -> rank 4 (pessimistic tie).
    Gene 4 (score 99) is filtered and must not block. Higher is better:
    if gene 5 scored 4 instead, no blocker reaches it -> rank 1.
    """
    scores = np.array([3.0, 2.0, 2.0, 0.0, 99.0, 2.0])
    blocker = np.array([True, True, True, True, False, False])
    r = ranks_pessimistic(scores, np.array([5]), blocker)
    assert r[0] == 4.0, r
    scores2 = scores.copy(); scores2[5] = 4.0
    assert ranks_pessimistic(scores2, np.array([5]), blocker)[0] == 1.0
    # Two graded genes, other test gene filtered: test {4,5}, blockers {0..3}
    # scores [3,2,2,0,2,1]: gene4 rank 4 (blockers >=2: three), gene5 rank 5
    # (blockers >=1: three? scores 3,2,2 are >=1, 0 is not -> 3 -> rank 4).
    s3 = np.array([3.0, 2.0, 2.0, 0.0, 2.0, 1.0])
    r3 = ranks_pessimistic(s3, np.array([4, 5]), blocker)
    assert list(r3) == [4.0, 4.0], r3
    m = metrics_from_ranks(np.array([4.0, 4.0]))
    assert abs(m["mrr"] - 0.25) < 1e-15 and m["hits10"] == 1.0


# ---------------------------------------------------------------- loading
def load_unit(unit):
    export = unit.replace(":", "__") + "_keep_disphe"
    d = CACHE / export
    z = np.load(d / "baseline.npz", allow_pickle=True)
    genes = [str(g) for g in z["export_genes"]]
    gene_idx = {g: i for i, g in enumerate(genes)}
    strip = json.loads((d / "strip_list.json").read_text())

    def target_genes(fname):
        out, sources = [], set()
        for line in open(d / fname):
            a, _r, b = line.rstrip("\n").split("\t")
            sources.add(a)
            out.append(b)
        return out, sources

    test_genes, test_src = target_genes("test.txt")
    valid_genes, valid_src = target_genes("valid.txt")
    assert test_src == {unit} and valid_src == {unit}, (test_src, valid_src)
    assert not (set(test_genes) & set(valid_genes)), "valid/test overlap"
    assert len(test_genes) == len(set(test_genes))
    assert len(valid_genes) == len(set(valid_genes))
    known = set(test_genes) | set(valid_genes)
    missing_known = sorted(g for g in known if g not in gene_idx)
    test_idx = np.array([gene_idx[g] for g in test_genes if g in gene_idx],
                        dtype=int)
    known_idx = {gene_idx[g] for g in known if g in gene_idx}
    blocker_mask = np.ones(len(genes), dtype=bool)
    blocker_mask[list(known_idx)] = False

    # Donors from train2.
    donor_genes = defaultdict(set)
    train2_rows = 0
    dropped_gene_rows = 0
    for line in open(d / "train2.txt"):
        a, _r, b = line.rstrip("\n").split("\t")
        train2_rows += 1
        if b in gene_idx:
            donor_genes[a].add(gene_idx[b])
        else:
            dropped_gene_rows += 1
    exclusions = set(strip["cluster_mates_withheld"]) | {unit}
    exclusions |= {x["curie"] for x in strip["ancestors_stripped"]}
    exclusions |= {x["curie"] for x in strip["siblings_stripped"]}
    excluded_in_train2 = sorted(set(donor_genes) & exclusions)
    eligible = sorted(set(donor_genes) - exclusions)
    assert not (set(eligible) & exclusions)
    disclosed = {x["curie"] for x in strip.get("disclosed_band", [])}

    names = {}
    for line in open(d / "donor_names.tsv"):
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 2:
            names[parts[0]] = parts[1]

    # Phenotype sets from train1 PHENOTYPE_PRESENT rows.
    pheno = defaultdict(set)
    for line in open(d / "phenotype_present.tsv"):
        a, r, b = line.rstrip("\n").split("\t")
        assert r == "PHENOTYPE_PRESENT"
        pheno[a].add(b)

    test_pos = {int(g): i for i, g in enumerate(test_idx)}
    donors = []
    for donor in eligible:
        gidx = np.array(sorted(donor_genes[donor]), dtype=int)
        donors.append({
            "id": donor,
            "name": names.get(donor, ""),
            "genes": gidx,
            "blocker_genes": gidx[blocker_mask[gidx]],
            "test_positions": np.array(
                [test_pos[int(g)] for g in gidx if int(g) in test_pos], dtype=int),
            "size": int(len(gidx)),
            "scale": 1.0 / math.sqrt(len(gidx)),
            "in_disclosed_band": donor in disclosed,
        })
    return {
        "unit": unit, "export": export, "strip": strip, "genes": genes,
        "degree": z["degree_export"].astype(float),
        "ppr": z["ppr_export"].astype(float),
        "test_idx": test_idx, "blocker_mask": blocker_mask,
        "n_known": len(known), "missing_known": missing_known,
        "n_test_raw": len(test_genes), "n_valid_raw": len(valid_genes),
        "train2_rows": train2_rows, "dropped_gene_rows": dropped_gene_rows,
        "donors": donors, "exclusions": exclusions,
        "excluded_in_train2": excluded_in_train2,
        "n_train2_sources": len(donor_genes),
        "pheno": pheno, "names": names,
        "input_paths": {
            "export_dir": f"work/exports/{export}",
            "baseline_npz": f"work/outputs/baselines/{export}.npz",
            "cache_dir": str(d),
        },
    }


# ---------------------------------------------------------------- oracle
class GreedyOracle:
    def __init__(self, unit_data):
        self.u = unit_data
        self.test_idx = unit_data["test_idx"]
        self.blocker_mask = unit_data["blocker_mask"]
        self.n_cand = len(unit_data["genes"])
        self.donors = unit_data["donors"]

    def trial_ranks(self, scores, donor, delta_w, sorted_block,
                    donor_block_scores):
        """Exact pessimistic ranks if donor weight increases by delta_w.

        Uses blocker-score order statistics instead of rebuilding the full
        score vector for every donor. Verified against brute force in
        run_unit for the first donor at step 0.
        """
        a = delta_w * donor["scale"]
        s_test = scores[self.test_idx]
        n_block = len(sorted_block)

        def total_ge(x):
            return n_block - np.searchsorted(sorted_block, x - TIE_EPS, side="left")

        n_db = len(donor_block_scores)

        def donor_ge(x):
            return n_db - np.searchsorted(donor_block_scores, x - TIE_EPS,
                                          side="left")
        base = total_ge(s_test)
        count = base + donor_ge(s_test - a) - donor_ge(s_test)
        if len(donor["test_positions"]):
            pos = donor["test_positions"]
            count[pos] = (total_ge(s_test[pos] + a)
                          - donor_ge(s_test[pos] + a)
                          + donor_ge(s_test[pos]))
        return (count + 1).astype(float)

    def greedy(self, objective="mrr"):
        scores = np.zeros(self.n_cand)
        weights = defaultdict(float)
        curve = []
        cur = grade(scores, self.test_idx, self.blocker_mask, eps=TIE_EPS)
        curve.append({"step": 0, "donor": "", "delta_w": 0.0,
                      "distinct_donors": 0, **cur})
        stop_reason = "max_selections"
        best_rejected_gain = None
        for step in range(1, MAX_SELECTIONS + 1):
            best = None
            sorted_block = np.sort(scores[self.blocker_mask])
            for donor in self.donors:
                donor_block_scores = np.sort(scores[donor["blocker_genes"]])
                for delta in DELTAS:
                    ranks = self.trial_ranks(scores, donor, delta,
                                             sorted_block, donor_block_scores)
                    m = metrics_from_ranks(ranks)
                    if objective == "mrr":
                        key = (m["mrr"], m["hits100"], m["hits10"], -delta)
                    else:
                        key = (m["hits10"], m["mrr"], m["hits100"], -delta)
                    cand = (key, donor, delta, m)
                    if best is None or key > best[0]:
                        best = cand
            _key, donor, delta, m = best
            if objective == "mrr":
                gain = m["mrr"] - cur["mrr"]
                improved = gain > GAIN_TOL
            else:
                gain = m["hits10"] - cur["hits10"]
                improved = (gain > 0) or (m["mrr"] - cur["mrr"] > GAIN_TOL)
            if not improved:
                stop_reason = "no_improving_donor"
                best_rejected_gain = gain
                break
            scores = scores.copy()
            scores[donor["genes"]] += delta * donor["scale"]
            weights[donor["id"]] += delta
            # Recompute from the score vector; must match the trial metrics.
            cur = grade(scores, self.test_idx, self.blocker_mask, eps=TIE_EPS)
            assert abs(cur["mrr"] - m["mrr"]) < 1e-9, (cur, m)
            curve.append({"step": step, "donor": donor["id"],
                          "donor_name": donor["name"], "delta_w": delta,
                          "cumulative_weight": weights[donor["id"]],
                          "distinct_donors": len(weights),
                          "donor_size": donor["size"],
                          "donor_test_overlap": int(len(donor["test_positions"])),
                          **cur})
        return {"scores": scores, "weights": dict(weights), "curve": curve,
                "metrics": cur, "stop_reason": stop_reason,
                "best_rejected_gain": best_rejected_gain}

    def refine(self, greedy_result, objective="mrr", passes=3):
        """Coordinate ascent on selected donors' total weights (ORACLE)."""
        scores = greedy_result["scores"].copy()
        weights = dict(greedy_result["weights"])
        donor_by_id = {d["id"]: d for d in self.donors}
        order = []
        for row in greedy_result["curve"][1:]:
            if row["donor"] not in order:
                order.append(row["donor"])
        cur = grade(scores, self.test_idx, self.blocker_mask, eps=TIE_EPS)
        log = []
        for p in range(1, passes + 1):
            changed = False
            for donor_id in order:
                donor = donor_by_id[donor_id]
                w_cur = weights[donor_id]
                candidates = {0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0}
                candidates |= {w_cur * f for f in
                               (0.25, 0.5, 0.75, 0.9, 1.1, 1.25, 1.5, 2.0, 3.0)}
                best_w, best_m, best_scores = w_cur, cur, scores
                for w_new in sorted(candidates):
                    if abs(w_new - w_cur) < 1e-12:
                        continue
                    trial = scores.copy()
                    trial[donor["genes"]] += (w_new - w_cur) * donor["scale"]
                    m = grade(trial, self.test_idx, self.blocker_mask,
                              eps=TIE_EPS)
                    if objective == "mrr":
                        better = m["mrr"] > best_m["mrr"] + 1e-9
                    else:
                        better = ((m["hits10"], m["mrr"]) >
                                  (best_m["hits10"], best_m["mrr"] + 1e-9))
                    if better:
                        best_w, best_m, best_scores = w_new, m, trial
                if best_w != w_cur:
                    log.append({"pass": p, "donor": donor_id,
                                "weight_before": w_cur, "weight_after": best_w,
                                **best_m})
                    weights[donor_id] = best_w
                    scores, cur = best_scores, best_m
                    changed = True
            if not changed:
                break
        weights = {k: v for k, v in weights.items() if v > 0}
        return {"scores": scores, "weights": weights, "metrics": cur,
                "refinement_log": log, "passes_run": p}


def score_from_weights(unit_data, weights):
    scores = np.zeros(len(unit_data["genes"]))
    donor_by_id = {d["id"]: d for d in unit_data["donors"]}
    for donor_id, w in weights.items():
        d = donor_by_id[donor_id]
        scores[d["genes"]] += w * d["scale"]
    return scores


# ---------------------------------------------------------------- per unit
def run_unit(unit, consensus_units):
    t_start = time.time()
    u = load_unit(unit)
    strip = u["strip"]
    test_idx, blocker = u["test_idx"], u["blocker_mask"]

    # Saved-vector reproduction (tolerance 0).
    # Percentile rank (average_rank - 1) / (N - 1): reproduces the saved
    # consensus metrics exactly, including floating-point tie behaviour.
    pct = lambda v: (rankdata(v, method="average") - 1.0) / (len(v) - 1.0)
    consensus_scores = 0.5 * (pct(u["degree"]) + pct(u["ppr"]))
    saved = {
        "degree": grade(u["degree"], test_idx, blocker),
        "ppr": grade(u["ppr"], test_idx, blocker),
        "consensus": grade(consensus_scores, test_idx, blocker),
    }
    ref = consensus_units[unit]
    reproduction = {}
    for method in ("degree", "ppr", "consensus"):
        reproduction[method] = {
            k: abs(saved[method][k] - ref[method][k])
            for k in ("mrr", "hits10", "hits100", "mean_rank")}

    # Brute-force check of the fast trial-rank formula at zero scores.
    oracle = GreedyOracle(u)
    d0 = u["donors"][0]
    zero = np.zeros(len(u["genes"]))
    fast = oracle.trial_ranks(zero, d0, 1.0, np.sort(zero[blocker]),
                              np.sort(zero[d0["blocker_genes"]]))
    brute_scores = np.zeros(len(u["genes"]))
    brute_scores[d0["genes"]] += d0["scale"]
    brute = ranks_pessimistic(brute_scores, test_idx, blocker, eps=TIE_EPS)
    assert np.array_equal(fast, brute), "trial_ranks mismatch"

    # Deployable phenotype-cosine comparator (no test labels).
    t_dep = time.time()
    target_pheno = u["pheno"].get(unit, set())
    dep_weights = {}
    for donor in u["donors"]:
        dp = u["pheno"].get(donor["id"], set())
        if target_pheno and dp:
            overlap = len(target_pheno & dp)
            if overlap:
                dep_weights[donor["id"]] = overlap / math.sqrt(
                    len(target_pheno) * len(dp))
    dep_scores = score_from_weights(u, dep_weights)
    dep_metrics = grade(dep_scores, test_idx, blocker, eps=TIE_EPS)
    # Descriptive secondary: unweighted vote of all eligible donors.
    vote_scores = score_from_weights(u, {d["id"]: 1.0 for d in u["donors"]})
    vote_metrics = grade(vote_scores, test_idx, blocker, eps=TIE_EPS)
    dep_seconds = time.time() - t_dep

    # ORACLE greedy MRR + refinement.
    t_or = time.time()
    greedy_mrr = oracle.greedy("mrr")
    greedy_mrr_seconds = time.time() - t_or
    t_ref = time.time()
    refined_mrr = oracle.refine(greedy_mrr, "mrr", passes=10)
    refine_mrr_seconds = time.time() - t_ref

    # Sensitivity: greedy Hits10 + refinement.
    t_h = time.time()
    greedy_h10 = oracle.greedy("hits10")
    refined_h10 = oracle.refine(greedy_h10, "hits10", passes=10)
    hits10_seconds = time.time() - t_h

    # Coverage diagnostics.
    covered = np.zeros(len(u["genes"]), dtype=bool)
    for donor in u["donors"]:
        covered[donor["genes"]] = True
    selected_covered = np.zeros(len(u["genes"]), dtype=bool)
    donor_by_id = {d["id"]: d for d in u["donors"]}
    for donor_id in refined_mrr["weights"]:
        selected_covered[donor_by_id[donor_id]["genes"]] = True

    def donor_rows(weights, curve=None):
        order = {}
        if curve:
            for row in curve[1:]:
                order.setdefault(row["donor"], row["step"])
        rows = []
        for donor_id, w in sorted(weights.items(),
                                  key=lambda kv: order.get(kv[0], 10**9)):
            d = donor_by_id[donor_id]
            rows.append({
                "donor": donor_id, "name": d["name"],
                "first_selected_step": order.get(donor_id),
                "weight": w, "donor_size": d["size"],
                "donor_test_overlap": int(len(d["test_positions"])),
                "in_disclosed_band": d["in_disclosed_band"],
                "phenotype_cosine_weight": dep_weights.get(donor_id, 0.0),
            })
        return rows

    result = {
        "unit": unit,
        "name": strip.get("name", ""),
        "cluster": strip.get("cluster", ""),
        "n_candidates": len(u["genes"]),
        "n_known": u["n_known"],
        "n_test": int(len(test_idx)),
        "n_valid": u["n_valid_raw"], "n_test_raw": u["n_test_raw"],
        "missing_known_genes": u["missing_known"],
        "exclusions_count": len(u["exclusions"]),
        "excluded_sources_found_in_train2": u["excluded_in_train2"],
        "n_train2_sources": u["n_train2_sources"],
        "eligible_donor_count": len(u["donors"]),
        "eligible_in_disclosed_band": int(
            sum(d["in_disclosed_band"] for d in u["donors"])),
        "train2_rows": u["train2_rows"],
        "train2_rows_gene_not_in_candidates": u["dropped_gene_rows"],
        "input_paths": u["input_paths"],
        "saved_vector_reproduction": {"metrics": saved,
                                      "abs_diff_vs_consensus_file": reproduction},
        "reference_model": ref["model"],
        "reference_consensus": ref["consensus"],
        "deployable_phenotype_cosine": {
            "method": "w_d = |P_target cap P_d|/sqrt(|P_target||P_d|) from "
                      "train1 PHENOTYPE_PRESENT; s(g)=sum w_d I[g in G_d]/sqrt(|G_d|)",
            **dep_metrics,
            "n_target_phenotypes": len(target_pheno),
            "n_donors_with_phenotypes": int(
                sum(1 for d in u["donors"] if u["pheno"].get(d["id"]))),
            "n_donors_positive_weight": len(dep_weights),
            "weight_sum": float(sum(dep_weights.values())),
            "top_donors": donor_rows(
                dict(sorted(dep_weights.items(), key=lambda kv: -kv[1])[:10])),
        },
        "descriptive_all_donor_vote": {"method": "w_d=1 for all eligible donors",
                                       **vote_metrics},
        "oracle_greedy_mrr": {
            "label": "ORACLE",
            **greedy_mrr["metrics"],
            "n_selections": len(greedy_mrr["curve"]) - 1,
            "n_distinct_donors": len(greedy_mrr["weights"]),
            "stop_reason": greedy_mrr["stop_reason"],
            "best_rejected_gain": greedy_mrr["best_rejected_gain"],
            "gain_curve": greedy_mrr["curve"],
            "donors": donor_rows(greedy_mrr["weights"], greedy_mrr["curve"]),
        },
        "oracle_refined_mrr": {
            "label": "ORACLE",
            **refined_mrr["metrics"],
            "n_distinct_donors": len(refined_mrr["weights"]),
            "donors": donor_rows(refined_mrr["weights"], greedy_mrr["curve"]),
            "refinement_log": refined_mrr["refinement_log"],
            "refinement_passes_run": refined_mrr["passes_run"],
        },
        "oracle_greedy_hits10_sensitivity": {
            "label": "ORACLE",
            **greedy_h10["metrics"],
            "n_selections": len(greedy_h10["curve"]) - 1,
            "n_distinct_donors": len(greedy_h10["weights"]),
            "stop_reason": greedy_h10["stop_reason"],
            "gain_curve": greedy_h10["curve"],
            "donors": donor_rows(greedy_h10["weights"], greedy_h10["curve"]),
        },
        "oracle_refined_hits10_sensitivity": {
            "label": "ORACLE",
            **refined_h10["metrics"],
            "n_distinct_donors": len(refined_h10["weights"]),
            "donors": donor_rows(refined_h10["weights"], greedy_h10["curve"]),
            "refinement_log": refined_h10["refinement_log"],
        },
        "coverage": {
            "frac_test_in_any_eligible_donor":
                float(np.mean(covered[test_idx])),
            "frac_blockers_in_any_eligible_donor":
                float(np.mean(covered[blocker])),
            "frac_test_in_selected_oracle_donors":
                float(np.mean(selected_covered[test_idx])),
            "frac_test_zero_oracle_score":
                float(np.mean(refined_mrr["scores"][test_idx] == 0)),
            "frac_test_zero_deployable_score":
                float(np.mean(dep_scores[test_idx] == 0)),
        },
        "timing_seconds": {
            "deployable": round(dep_seconds, 3),
            "oracle_greedy_mrr": round(greedy_mrr_seconds, 3),
            "oracle_refine_mrr": round(refine_mrr_seconds, 3),
            "oracle_hits10_total": round(hits10_seconds, 3),
            "unit_total": round(time.time() - t_start, 3),
        },
        "notes": "ORACLE results use test labels only to select/weight "
                 "eligible donors; greedy lower bound on the stated family.",
    }
    print(unit, "oracle_mrr", round(refined_mrr["metrics"]["mrr"], 6),
          "greedy", round(greedy_mrr["metrics"]["mrr"], 6),
          "deployable", round(dep_metrics["mrr"], 6),
          "sel", len(greedy_mrr["curve"]) - 1,
          "distinct", len(refined_mrr["weights"]),
          "sec", result["timing_seconds"]["unit_total"], flush=True)
    return result


def macro(results, path):
    out = {}
    for k in ("mrr", "hits10", "hits100", "mean_rank"):
        vals = []
        for r in results:
            node = r
            for p in path:
                node = node[p]
            if k in node:
                vals.append(node[k])
        if vals:
            out[k] = float(np.mean(vals))
    return out


def main(argv=None):
    global CACHE, CONSENSUS, OUT
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", "--work", dest="work", type=Path,
                    default=Path(os.environ.get("BENCH_WORK", REPO_ROOT / "work")),
                    help="work tree holding exports/ and outputs/")
    ap.add_argument("--out", type=Path, default=None,
                    help="default <work>/outputs/donor")
    ap.add_argument("--consensus", type=Path, default=None,
                    help="default <work>/outputs/consensus_results.json")
    ap.add_argument("--cache", type=Path, default=None,
                    help="default <out>/cache; built by fetch_inputs.py if missing")
    args = ap.parse_args(argv)
    work = args.work.resolve()
    OUT = (args.out or work / "outputs" / "donor").resolve()
    CACHE = (args.cache or OUT / "cache").resolve()
    CONSENSUS = (args.consensus
                 or work / "outputs" / "consensus_results.json").resolve()
    OUT.mkdir(parents=True, exist_ok=True)
    if not all((CACHE / (u.replace(":", "__") + "_keep_disphe")
                / "baseline.npz").is_file() for u in UNITS):
        sys.path.insert(0, str(HERE))
        from fetch_inputs import build_cache
        build_cache(work, CACHE)
    if not CONSENSUS.is_file():
        raise FileNotFoundError(
            f"consensus results not found: {CONSENSUS}; run the consensus "
            "stage (code/consensus/recompute_consensus.py) first or pass "
            "--consensus")
    toy_tests()
    t0 = time.time()
    consensus = json.loads(CONSENSUS.read_text())
    consensus_units = {u["unit"]: u for u in consensus["groups"]["primary"]["units"]}
    results = [run_unit(unit, consensus_units) for unit in UNITS]

    aggregates = {
        "degree_reproduced": macro(results, ["saved_vector_reproduction",
                                             "metrics", "degree"]),
        "ppr_reproduced": macro(results, ["saved_vector_reproduction",
                                          "metrics", "ppr"]),
        "consensus_reproduced": macro(results, ["saved_vector_reproduction",
                                                "metrics", "consensus"]),
        "model_reference": macro(results, ["reference_model"]),
        "deployable_phenotype_cosine": macro(
            results, ["deployable_phenotype_cosine"]),
        "descriptive_all_donor_vote": macro(
            results, ["descriptive_all_donor_vote"]),
        "oracle_greedy_mrr": macro(results, ["oracle_greedy_mrr"]),
        "oracle_refined_mrr": macro(results, ["oracle_refined_mrr"]),
        "oracle_greedy_hits10": macro(
            results, ["oracle_greedy_hits10_sensitivity"]),
        "oracle_refined_hits10": macro(
            results, ["oracle_refined_hits10_sensitivity"]),
    }
    expected = {"degree_mrr": 0.003737, "ppr_mrr": 0.006650,
                "consensus_mrr": 0.012066, "model_mrr": 0.012229}
    summary = {
        "protocol": "../PROTOCOL_FROZEN.md",
        "score_family": "s(g) = sum_d w_d * I[g in G_d] / sqrt(|G_d|), w_d >= 0",
        "aggregates_macro_13": aggregates,
        "expected_aggregates_protocol_rounded": expected,
        "units": results,
        "total_seconds": round(time.time() - t0, 3),
    }
    (OUT / "donor_results.json").write_text(json.dumps(summary, indent=1))

    # Per-unit summary CSV (protocol output schema).
    rows = []
    methods = [
        ("degree_reproduced", lambda r: r["saved_vector_reproduction"]["metrics"]["degree"]),
        ("ppr_reproduced", lambda r: r["saved_vector_reproduction"]["metrics"]["ppr"]),
        ("consensus_reproduced", lambda r: r["saved_vector_reproduction"]["metrics"]["consensus"]),
        ("model_reference", lambda r: r["reference_model"]),
        ("deployable_phenotype_cosine", lambda r: r["deployable_phenotype_cosine"]),
        ("descriptive_all_donor_vote", lambda r: r["descriptive_all_donor_vote"]),
        ("ORACLE_greedy_mrr", lambda r: r["oracle_greedy_mrr"]),
        ("ORACLE_refined_mrr", lambda r: r["oracle_refined_mrr"]),
        ("ORACLE_greedy_hits10_sensitivity", lambda r: r["oracle_greedy_hits10_sensitivity"]),
        ("ORACLE_refined_hits10_sensitivity", lambda r: r["oracle_refined_hits10_sensitivity"]),
    ]
    for r in results:
        for method, get in methods:
            m = get(r)
            rows.append({
                "unit": r["unit"], "name": r["name"], "cluster": r["cluster"],
                "n_candidates": r["n_candidates"], "n_known": r["n_known"],
                "n_test": r["n_test"], "method": method,
                "mrr": m["mrr"], "hits10": m["hits10"], "hits100": m["hits100"],
                "mean_rank": m.get("mean_rank", ""),
                "exclusions_count": r["exclusions_count"],
                "eligible_donor_count": r["eligible_donor_count"],
                "input_paths": r["input_paths"]["export_dir"],
                "notes": r["notes"],
            })
    with open(OUT / "donor_per_unit.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)

    # Gain curves and donor selections.
    curve_rows, donor_rows_all = [], []
    for r in results:
        for arm in ("oracle_greedy_mrr", "oracle_greedy_hits10_sensitivity"):
            for c in r[arm]["gain_curve"]:
                curve_rows.append({"unit": r["unit"], "arm": arm, **c})
        for arm in ("oracle_refined_mrr", "oracle_refined_hits10_sensitivity",
                    "deployable_phenotype_cosine"):
            donors = (r[arm]["donors"] if "donors" in r[arm]
                      else r[arm]["top_donors"])
            for drow in donors:
                donor_rows_all.append({"unit": r["unit"], "arm": arm, **drow})
    for fname, data in (("donor_gain_curves.csv", curve_rows),
                        ("donor_selections.csv", donor_rows_all)):
        fields = sorted({k for row in data for k in row})
        with open(OUT / fname, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields)
            w.writeheader(); w.writerows(data)

    print(json.dumps(aggregates, indent=1))
    print("total_seconds", summary["total_seconds"])


if __name__ == "__main__":
    main()
