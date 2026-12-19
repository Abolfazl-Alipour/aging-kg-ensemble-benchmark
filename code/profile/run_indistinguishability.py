#!/usr/bin/env python3
"""Indistinguishability profiles and equivalence-class ceilings.

Child 3 of the corrected ceiling audit, 2026-12-16.
Protocol: PROTOCOL_FROZEN.md in the parent directory. Followed exactly.

Inputs are the local exports only:
  <root>/exports/<unit>_keep_disphe/
  <root>/outputs/baselines/<unit>_keep_disphe.npz
(root = work tree) plus the consensus reference JSON
(default <root>/outputs/consensus_results.json when present).

Profiles are built from train1.txt (background), train2.txt (training
supervision), the saved degree and personalized PageRank vectors, and the
target disease phenotype links retained in train1.txt. Test and valid labels
are never used to build a profile. Test labels are used only to grade arms
and to order equivalence classes in the oracle ceiling construction, which
is the definition of that ceiling.

Bound scope, stated precisely: the ceiling bounds any scoring rule whose
score for a candidate gene depends only on the stated binned profile of that
gene, under the locked filtered grading. It does not bound models that use
finer features, exact neighbor identity, learned embeddings, text, or any
information outside the stated profile. A high ceiling therefore does not
prove a deployable method can reach it, and a low ceiling rules out only
profile-only rules of the stated form.
"""

import argparse
import csv
import itertools
import json
import os
import math
import statistics
import time
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse import csgraph
from scipy.optimize import linear_sum_assignment

PRIMARY_UNITS = [
    "mondo:0010196", "mondo:0008310", "mondo:0011913", "mondo:0012853",
    "mondo:0014157", "mondo:0957576", "mondo:0008199", "mondo:0007669",
    "mondo:0010785", "mondo:0012192", "mondo:0012522", "mondo:0100164",
    "mondo:0100165",
]

# ---------------------------------------------------------------- binning
# count_fine edges: exact 0..10, then widening intervals (ratio about 1.4).
COUNT_FINE_EDGES = np.array(
    [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 16, 21, 31, 46, 66, 91, 126,
     176, 251, 351, 501, 751, 1001, 1501, 2251, 3501, 6001, 10001],
    dtype=float)
# count_coarse edges: exact 0..5, then doubling intervals.
COUNT_COARSE_EDGES = np.array(
    [0, 1, 2, 3, 4, 5, 6, 11, 21, 41, 81, 161, 321, 641, 1281, 2561,
     5121, 10241], dtype=float)
# count_vcoarse edges for the coarse sensitivity ladder.
COUNT_VCOARSE_EDGES = np.array(
    [0, 1, 3, 11, 41, 161, 641, 2561, 10241], dtype=float)


def bin_values(x, kind, param=None):
    """Map raw feature values to integer bin codes. Exact definitions:

    count_fine:   bin = index of interval [edge[i], edge[i+1]) in
                  COUNT_FINE_EDGES; values at or above the last edge share
                  the top bin. Exact for counts 0 to 10.
    count_coarse: same with COUNT_COARSE_EDGES. Exact for counts 0 to 5.
    small_exact:  exact integer for 0..20, then count_fine bins shifted by
                  21 (so 21..30 is one bin, then widening intervals).
    log<w>:       0 maps to code -100000; positive x maps to
                  floor(log10(x) / w). w is in decades (dex).
    ratio<w>:     floor(x / w), x clipped to [0, 1.000001].
    exact_cap<c>: min(int(x), c); unreachable distance is coded 99 before
                  binning and stays 99.
    decile01:     floor(x / 0.1) for entropy-like values.
    pct2:         floor(percentile / 0.02), percentile in [0, 1].
    """
    x = np.asarray(x, dtype=float)
    if kind == "count_fine":
        return np.searchsorted(COUNT_FINE_EDGES, x, side="right") - 1
    if kind == "count_coarse":
        return np.searchsorted(COUNT_COARSE_EDGES, x, side="right") - 1
    if kind == "count_vcoarse":
        return np.searchsorted(COUNT_VCOARSE_EDGES, x, side="right") - 1
    if kind == "small_exact":
        fine = np.searchsorted(COUNT_FINE_EDGES, x, side="right") - 1
        return np.where(x <= 20, x.astype(int), 21 + np.maximum(fine - 13, 0))
    if kind.startswith("log"):
        w = float(kind[3:])
        out = np.full(x.shape, -100000, dtype=int)
        pos = x > 0
        out[pos] = np.floor(np.log10(x[pos]) / w).astype(int)
        return out
    if kind.startswith("ratio"):
        w = float(kind[5:])
        return np.floor(np.clip(x, 0, 1.000001) / w).astype(int)
    if kind.startswith("exact_cap"):
        cap = int(kind[9:])
        return np.where(x >= 99, 99, np.minimum(x.astype(int), cap))
    if kind == "decile01":
        return np.floor(x / 0.1).astype(int)
    if kind == "pct2":
        return np.minimum(np.floor(np.clip(x, 0, 1) / 0.02).astype(int), 50)
    if kind == "binary":
        return (x > 0).astype(int)
    raise ValueError(kind)


# Feature definitions: name -> (definition, primary bin kind)
FEATURE_DEFS = {
    "bg_degree_distinct": ("Distinct neighbors in train1 background graph, undirected, self-loop counts as one neighbor", "count_fine"),
    "bg_edge_incidence": ("Incident train1 edge endpoints, undirected, self-loop counts twice", "count_fine"),
    "supervision_degree_eligible": ("Distinct eligible training diseases in train2 linked to the gene", "small_exact"),
    "supervision_edge_count": ("Incident train2 edge endpoints for the gene", "small_exact"),
    "distance_combined": ("Shortest path hops from target disease to gene in undirected train1 plus train2 graph; 99 unreachable", "exact_cap7"),
    "distance_train1": ("Shortest path hops from target disease to gene in undirected train1 graph only; 99 unreachable", "exact_cap7"),
    "ppr_saved": ("Saved personalized PageRank score from baseline npz, ppr_export", "log0.25"),
    "degree_saved": ("Saved degree from baseline npz, degree_export, equal to train1 plus train2 edge incidence", "count_fine"),
    "hp_neighbor_count": ("Distinct phenotype (hp, entity type 9) neighbors in train1", "count_fine"),
    "shared_phenotype_target_count": ("Distinct phenotypes adjacent to both the gene and the target disease in train1", "small_exact"),
    "shared_phenotype_fraction_target": ("Shared phenotype count divided by number of target phenotypes in train1", "ratio0.05"),
    "go_total_count": ("Distinct Gene Ontology (go) neighbors in train1, entity types 1, 2 and 7", "count_fine"),
    "go_type1_count": ("Distinct go neighbors with entity type 1 in train1", "count_fine"),
    "go_type2_count": ("Distinct go neighbors with entity type 2 in train1", "count_fine"),
    "go_type7_count": ("Distinct go neighbors with entity type 7 in train1", "count_fine"),
    "reactome_count": ("Distinct pathway (reactome, entity type 8) neighbors in train1", "count_fine"),
    "gene_neighbor_count_bg": ("Distinct gene (ensembl, entity type 6) neighbors in train1, self excluded", "count_fine"),
    "disease_neighbor_count_bg": ("Distinct disease neighbors (entity type 3) in train1", "small_exact"),
    "mondo_neighbor_count_bg": ("Distinct mondo neighbors in train1", "small_exact"),
    "drug_neighbor_count_bg": ("Distinct drug or compound neighbors (entity type 4) in train1", "small_exact"),
    "other_neighbor_count_bg": ("Distinct train1 neighbors of all remaining entity types", "small_exact"),
    "interacts_incidence": ("Incident train1 INTERACTS_WITH edge endpoints", "count_fine"),
    "associated_incidence_bg": ("Incident train1 ASSOCIATED_WITH edge endpoints", "count_fine"),
    "phenotype_present_incidence": ("Incident train1 PHENOTYPE_PRESENT edge endpoints", "small_exact"),
    "parent_incidence": ("Incident train1 PARENT edge endpoints", "small_exact"),
    "drug_relation_incidence": ("Incident train1 edge endpoints with any other relation, mostly drug action relations", "small_exact"),
    "mean_neighbor_degree": ("Mean distinct-neighbor degree in train1 plus train2 over the gene neighbors in that graph", "log0.1"),
    "max_neighbor_degree": ("Maximum distinct-neighbor degree in train1 plus train2 over the gene neighbors", "count_fine"),
    "supervised_gene_neighbor_count": ("Distinct gene neighbors in train1 that appear in at least one eligible training disease gene set", "count_fine"),
    "supervised_neighbor_fraction": ("Supervised gene neighbor count divided by gene neighbor count in train1", "ratio0.05"),
    "sum_supervision_degree_gene_neighbors": ("Sum of eligible supervision degree over gene neighbors in train1", "count_fine"),
    "common_neighbors_target": ("Distinct nodes adjacent to both the gene and the target disease in train1 plus train2", "small_exact"),
    "adamic_adar_target": ("Sum over common neighbors with the target of 1 divided by log of that neighbor degree, train1 plus train2", "log0.25"),
    "phenotype_neighbor_diseases_containing": ("Eligible training diseases that share at least one phenotype with the target in train1 and contain the gene in train2", "small_exact"),
    "phenotype_weighted_vote": ("Sum over eligible diseases containing the gene of phenotype overlap with target divided by disease gene set size", "log0.25"),
    "phenotype_jaccard_vote": ("Sum over eligible diseases containing the gene of phenotype Jaccard with target divided by disease gene set size", "log0.25"),
    "max_phenotype_overlap_containing": ("Maximum phenotype overlap with target among eligible diseases containing the gene", "small_exact"),
    "eligible_inv_size_vote": ("Sum over eligible diseases containing the gene of 1 divided by disease gene set size", "log0.25"),
    "mean_eligible_set_size": ("Mean gene set size of eligible diseases containing the gene, 0 if none", "log0.1"),
    "max_eligible_set_size": ("Maximum gene set size of eligible diseases containing the gene, 0 if none", "count_fine"),
    "co_member_union_size": ("Distinct other candidate genes sharing at least one eligible training disease gene set with the gene", "count_fine"),
    "max_co_membership": ("Maximum number of eligible disease gene sets shared with any single other candidate gene", "small_exact"),
    "neighbor_in_eligible_set_max": ("Maximum over eligible diseases of the number of gene neighbors of the candidate inside that disease gene set", "small_exact"),
    "neighbor_in_eligible_set_mean": ("Mean over eligible diseases of the number of gene neighbors of the candidate inside that disease gene set", "log0.25"),
    "neighbor_in_eligible_set_n_ge1": ("Number of eligible disease gene sets containing at least one gene neighbor of the candidate", "count_fine"),
    "neighbor_in_eligible_set_n_ge3": ("Number of eligible disease gene sets containing at least three gene neighbors of the candidate", "count_fine"),
    "shared_annotation_max": ("Maximum over eligible diseases of shared Gene Ontology plus pathway terms between the candidate and the union annotation of that disease gene set", "count_fine"),
    "shared_annotation_mean": ("Mean over eligible diseases of that shared annotation count", "log0.25"),
    "triangle_count_gene": ("Triangles in the undirected gene to gene train1 graph containing the candidate, self-loops removed", "count_fine"),
    "clustering_coeff_gene": ("Gene graph clustering coefficient, 2 times triangles divided by gene degree times gene degree minus 1", "ratio0.05"),
    "neighbor_type_entropy": ("Shannon entropy in nats of the train1 neighbor entity type distribution", "decile01"),
    "two_hop_reachable": ("1 if distance to target in train1 plus train2 is at most 2 hops, else 0", "binary"),
    "supervision_fraction_of_degree": ("Supervision edge count divided by saved degree", "ratio0.05"),
    "ppr_percentile": ("Average-rank percentile of saved personalized PageRank within the candidate universe", "pct2"),
    "degree_percentile": ("Average-rank percentile of saved degree within the candidate universe", "pct2"),
}
FEATURE_NAMES = list(FEATURE_DEFS.keys())

# Moderate profile: subset of features, coarser bins.
MODERATE_SPEC = {
    "bg_degree_distinct": "count_coarse",
    "supervision_degree_eligible": "count_coarse",
    "distance_combined": "exact_cap7",
    "ppr_saved": "log0.5",
    "hp_neighbor_count": "count_coarse",
    "shared_phenotype_target_count": "small_exact",
    "go_total_count": "count_coarse",
    "reactome_count": "count_coarse",
    "gene_neighbor_count_bg": "count_coarse",
    "disease_neighbor_count_bg": "count_coarse",
    "drug_neighbor_count_bg": "count_coarse",
    "common_neighbors_target": "small_exact",
    "phenotype_neighbor_diseases_containing": "count_coarse",
    "phenotype_weighted_vote": "log0.5",
    "eligible_inv_size_vote": "log0.5",
    "co_member_union_size": "count_coarse",
    "neighbor_in_eligible_set_max": "count_coarse",
    "shared_annotation_max": "count_coarse",
    "mean_neighbor_degree": "log0.25",
    "supervised_neighbor_fraction": "ratio0.1",
}
# Core profile: distance, degree band, supervision band, PageRank band,
# shared phenotype, annotation counts. Coarsest sensitivity variant.
CORE_SPEC = {
    "distance_combined": "exact_cap7",
    "degree_saved": "count_coarse",
    "supervision_degree_eligible": "count_coarse",
    "ppr_saved": "log1.0",
    "shared_phenotype_target_count": "exact_cap5",
    "hp_neighbor_count": "count_coarse",
    "go_total_count": "count_coarse",
    "reactome_count": "count_coarse",
}

# Coarse sensitivity ladder. These are not the primary profile. They show
# how the ceiling changes as profile resolution falls, because a near
# injective profile gives a ceiling near 1 by construction and that bound
# is vacuous. No coarse variant is used to claim a low ceiling for richer
# profiles.
COARSE_LADDER_1_SPEC = {
    "distance_combined": "exact_cap7",
    "degree_saved": "count_vcoarse",
    "supervision_degree_eligible": "count_vcoarse",
    "ppr_saved": "log1.0",
    "shared_phenotype_target_count": "binary",
    "hp_neighbor_count": "count_vcoarse",
    "go_total_count": "count_vcoarse",
    "reactome_count": "count_vcoarse",
}
COARSE_LADDER_2_SPEC = {
    "distance_combined": "exact_cap7",
    "degree_saved": "count_vcoarse",
    "supervision_degree_eligible": "binary",
    "shared_phenotype_target_count": "binary",
}

PROFILES = {
    "primary_fine": {name: FEATURE_DEFS[name][1] for name in FEATURE_NAMES},
    "moderate": MODERATE_SPEC,
    "core": CORE_SPEC,
    "coarse_ladder_1": COARSE_LADDER_1_SPEC,
    "coarse_ladder_2": COARSE_LADDER_2_SPEC,
}

# ---------------------------------------------------------------- grading

def average_ranks(values, descending=False):
    values = np.asarray(values, dtype=float)
    order = np.argsort(-values if descending else values, kind="mergesort")
    ranks = np.empty(len(values), dtype=float)
    sv = values[order]
    start = 0
    while start < len(values):
        end = start + 1
        while end < len(values) and sv[end] == sv[start]:
            end += 1
        ranks[order[start:end]] = (start + 1 + end) / 2.0
        start = end
    return ranks


def percentile_ranks(values):
    if len(values) == 1:
        return np.ones(1)
    return (average_ranks(values) - 1.0) / (len(values) - 1.0)


def grade_pessimistic(scores, is_blocker, test_idx):
    """Locked grading. is_blocker: candidate is neither a test gene nor a
    non-target known positive. Rank = 1 + number of blockers with score
    greater than or equal to the target score."""
    scores = np.asarray(scores, dtype=float)
    blocker_scores = np.sort(scores[is_blocker])
    ranks = []
    for ti in test_idx:
        ge = len(blocker_scores) - int(
            np.searchsorted(blocker_scores, scores[ti], side="left"))
        ranks.append(1 + ge)
    ranks = np.asarray(ranks, dtype=float)
    return {
        "mrr": float(np.mean(1.0 / ranks)),
        "hits10": float(np.mean(ranks <= 10)),
        "hits100": float(np.mean(ranks <= 100)),
        "mean_rank": float(np.mean(ranks)),
        "median_rank": float(np.median(ranks)),
        "n_test": int(len(test_idx)),
    }


def class_rank(offset, blockers, tie):
    if tie == "average":
        return offset + 1.0 + np.asarray(blockers, dtype=float) / 2.0
    return offset + 1.0 + np.asarray(blockers, dtype=float)


def ordering_metrics(order, blockers, tests, tie):
    """Exact metrics for one ordering of test-containing classes."""
    b = np.asarray(blockers, dtype=float)[order]
    t = np.asarray(tests, dtype=float)[order]
    offsets = np.concatenate([[0.0], np.cumsum(b)[:-1]]) if len(b) else b
    rank = class_rank(offsets, b, tie)
    n_test = t.sum()
    return {
        "mrr": float(np.sum(t / rank) / n_test),
        "hits10": float(np.sum(t * (rank <= 10)) / n_test),
        "hits100": float(np.sum(t * (rank <= 100)) / n_test),
    }


def _contrib(rank, t, metric):
    if metric == "mrr":
        return t / rank
    k = 10 if metric == "hits10" else 100
    return t * (rank <= k)


def attainable_ordering(blockers, tests, metric, tie):
    """Best attainable oracle ordering found, a lower bound on the true
    profile ceiling. Starts from several deterministic sorting keys and a
    greedy next-class rule, then improves by adjacent swaps until no
    adjacent swap improves the stated metric. Test labels order classes;
    that is the oracle part of the ceiling construction."""
    idx = np.where(np.asarray(tests) > 0)[0]
    b_all = np.asarray(blockers, dtype=float)
    t_all = np.asarray(tests, dtype=float)
    b = b_all[idx]; t = t_all[idx]
    if len(idx) == 0:
        return idx, 0.0
    c = 1.0 + (b / 2.0 if tie == "average" else b)
    candidate_orders = []
    keys = [
        -t / (b + t),          # density descending
        -t / (b + 1.0),
        b / np.maximum(t, 1),  # blockers per test gene ascending
        b,                     # fewest blockers first
        -t,                    # most test genes first
        c / np.maximum(t, 1),
    ]
    for key in keys:
        candidate_orders.append(np.argsort(key, kind="mergesort"))
    # Greedy: repeatedly pick the remaining class with best marginal
    # metric gain per blocker spent, and a variant with raw gain.
    for per_blocker in (True, False):
        remaining = np.ones(len(b), dtype=bool)
        order = []
        offset = 0.0
        for _ in range(len(b)):
            gain = _contrib(offset + c, t, metric)
            score = gain / (b + 1.0) if per_blocker else gain
            score = np.where(remaining, score, -np.inf)
            pick = int(np.argmax(score))
            order.append(pick)
            remaining[pick] = False
            offset += b[pick]
        candidate_orders.append(np.asarray(order))
    best_order, best_val = None, -1.0
    for order in candidate_orders:
        val = ordering_metrics(idx[order], b_all, t_all, tie)[metric]
        if val > best_val:
            best_val, best_order = val, order.copy()
    # Adjacent-swap local search. Non-overlapping improving swaps in one
    # sweep are independent, because a swapped pair keeps the same total
    # blocker count and therefore the same starting offset for later pairs.
    order = best_order
    for _ in range(500):
        bo = b[order]; to = t[order]; co = c[order]
        offsets = np.concatenate([[0.0], np.cumsum(bo)[:-1]])
        cur = _contrib(offsets + co, to, metric)
        # Swap positions i and i+1: class i+1 moves to offset[i],
        # class i moves to offset[i] + b[i+1].
        swapped = (_contrib(offsets[:-1] + co[1:], to[1:], metric)
                   + _contrib(offsets[:-1] + bo[1:] + co[:-1], to[:-1], metric))
        delta = swapped - (cur[:-1] + cur[1:])
        improving = np.where(delta > 1e-12)[0]
        if len(improving) == 0:
            break
        used = np.zeros(len(order), dtype=bool)
        changed = False
        for i in improving:
            if not used[i] and not used[i + 1]:
                order[i], order[i + 1] = order[i + 1], order[i]
                used[i] = used[i + 1] = True
                changed = True
        if not changed:
            break
    val = ordering_metrics(idx[order], b_all, t_all, tie)[metric]
    return idx[order], float(val)


def assignment_upper_bound(blockers, tests, metric, tie):
    """Valid upper bound on the profile ceiling for one metric.

    In any ordering, the class at position p among test-containing classes
    has offset at least O_p, the sum of the p smallest blocker counts among
    test-containing classes, because the p classes before it are p distinct
    test-containing classes and non-test classes placed before it only add
    blockers. Its contribution is therefore at most the value computed with
    offset O_p. Maximizing the sum of those capped contributions over
    assignments of classes to positions, by the Hungarian algorithm, bounds
    every ordering. The first-place relaxation, offset zero for every
    class, is also computed and the smaller bound is returned.
    """
    b = np.asarray(blockers, dtype=float)
    t = np.asarray(tests, dtype=float)
    keep = t > 0
    b, t = b[keep], t[keep]
    if len(b) == 0:
        return 0.0
    n_test = t.sum()
    c = 1.0 + (b / 2.0 if tie == "average" else b)
    first_place = float(np.sum(_contrib(c, t, metric)) / n_test)
    sorted_b = np.sort(b)
    offsets_min = np.concatenate([[0.0], np.cumsum(sorted_b)[:-1]])
    rank = offsets_min[None, :] + c[:, None]
    if metric == "mrr":
        contrib = t[:, None] / rank
    else:
        k = 10 if metric == "hits10" else 100
        contrib = t[:, None] * (rank <= k)
    rows, cols = linear_sum_assignment(contrib, maximize=True)
    assignment = float(contrib[rows, cols].sum() / n_test)
    return min(first_place, assignment)


def density_order_metrics(blockers, tests, tie):
    """Attainable ordering: classes by test density t/(b+t) descending,
    ties by fewer blockers first. This attainable ordering is one
    candidate inside attainable_ordering."""
    idx = [i for i in range(len(tests)) if tests[i] > 0]
    idx.sort(key=lambda i: (-tests[i] / (blockers[i] + tests[i]),
                            blockers[i]))
    offset = 0
    sums = {"mrr": 0.0, "hits10": 0.0, "hits100": 0.0}
    n_test = int(sum(tests[i] for i in idx))
    for i in idx:
        b, t = int(blockers[i]), int(tests[i])
        rank = offset + 1 + (b / 2.0 if tie == "average" else b)
        sums["mrr"] += t / rank
        sums["hits10"] += t * (rank <= 10)
        sums["hits100"] += t * (rank <= 100)
        offset += b
    return {k: v / n_test for k, v in sums.items()}


def self_test():
    # Toy grading, hand-checkable. Candidates 0..4, test gene 3,
    # non-target known positive gene 1 (removed), blockers 0, 2, 4.
    # Scores: blocker scores 5, 3, 3; target score 3. Pessimistic rank
    # = 1 + 3 blockers with score >= 3 = 4. MRR 0.25, Hits10 1.
    scores = np.array([5.0, 100.0, 3.0, 3.0, 3.0])
    is_blocker = np.array([True, False, True, False, True])
    g = grade_pessimistic(scores, is_blocker, [3])
    assert g["mean_rank"] == 4.0 and abs(g["mrr"] - 0.25) < 1e-12, g
    assert g["hits10"] == 1.0 and g["hits100"] == 1.0, g
    # Distance direction: nearest first means score = -distance.
    dist = np.array([2.0, 1.0, 5.0, 3.0, 4.0])
    g2 = grade_pessimistic(-dist, np.array([True, True, True, False, True]), [3])
    # Blockers at distance 2, 1, 5, 4; those with -d >= -3 are d=2 and d=1,
    # so rank = 1 + 2 = 3.
    assert g2["mean_rank"] == 3.0, g2
    # Toy ceiling. Classes: A b=0 t=1, B b=9 t=1, C b=99 t=0.
    # Best order A then B. Average ranks: A rank 1, B rank 0+1+4.5=5.5.
    # MRR = (1 + 1/5.5)/2. Pessimistic ranks 1 and 10, MRR = (1+0.1)/2.
    b = np.array([0, 9, 99]); t = np.array([1, 1, 0])
    _, att = attainable_ordering(b, t, "mrr", "average")
    assert abs(att - (1 + 1 / 5.5) / 2) < 1e-12, att
    _, att = attainable_ordering(b, t, "mrr", "pessimistic")
    assert abs(att - 0.55) < 1e-12, att
    assert assignment_upper_bound(b, t, "mrr", "average") >= (1 + 1 / 5.5) / 2 - 1e-12
    assert assignment_upper_bound(b, t, "hits10", "average") == 1.0
    # Bracket against brute-force permutations on random small class sets:
    # attainable ordering value <= true optimum <= assignment upper bound.
    rng = np.random.default_rng(20261216)
    for _ in range(60):
        k = int(rng.integers(2, 8))
        bb = rng.integers(0, 30, size=k)
        tt = rng.integers(0, 4, size=k)
        if tt.sum() == 0:
            continue
        for metric in ("mrr", "hits10", "hits100"):
            for tie in ("average", "pessimistic"):
                best = 0.0
                for perm in itertools.permutations(range(k)):
                    offset = 0; total = 0.0
                    for i in perm:
                        if tt[i] == 0:
                            continue
                        rank = offset + 1 + (bb[i] / 2.0 if tie == "average"
                                             else bb[i])
                        if metric == "mrr":
                            total += tt[i] / rank
                        elif metric == "hits10":
                            total += tt[i] * (rank <= 10)
                        else:
                            total += tt[i] * (rank <= 100)
                        offset += bb[i]
                    best = max(best, total / tt.sum())
                _, att = attainable_ordering(bb, tt, metric, tie)
                upper = assignment_upper_bound(bb, tt, metric, tie)
                assert att <= best + 1e-9, (bb, tt, metric, tie, att, best)
                assert upper >= best - 1e-9, (bb, tt, metric, tie, upper, best)
    # Binning spot checks.
    assert bin_values([0, 10, 11, 15, 16], "count_fine").tolist() == [0, 10, 11, 11, 12]
    assert bin_values([20, 21, 30, 31], "small_exact").tolist() == [20, 21, 21, 22]
    assert bin_values([0, 0.001, 0.0018], "log0.25").tolist() == [-100000, -12, -11]
    print("self_test: all toy checks passed "
          "(pessimistic grading, distance direction, ceiling bracket vs "
          "brute force on 60 random class sets, binning)")


# ---------------------------------------------------------------- inputs

def read_edges(path, entity_index):
    src, rel, dst = [], [], []
    rel_index = {}
    with open(path, "rb") as fh:
        for line in fh:
            parts = line.rstrip(b"\n").split(b"\t")
            if len(parts) < 3:
                continue
            a, r, c = parts[0], parts[1], parts[2]
            if r not in rel_index:
                rel_index[r] = len(rel_index)
            src.append(entity_index[a])
            rel.append(rel_index[r])
            dst.append(entity_index[c])
    rel_names = [None] * len(rel_index)
    for name, i in rel_index.items():
        rel_names[i] = name.decode()
    return (np.asarray(src, dtype=np.int64), np.asarray(rel, dtype=np.int64),
            np.asarray(dst, dtype=np.int64), rel_names)


def binary_adjacency(src, dst, n):
    rows = np.concatenate([src, dst])
    cols = np.concatenate([dst, src])
    mat = sparse.coo_matrix((np.ones(len(rows)), (rows, cols)),
                            shape=(n, n)).tocsr()
    mat.data[:] = 1.0
    return mat


def exclusion_curies(strip):
    excl = set(strip.get("cluster_mates_withheld", []))
    for key in ("ancestors_stripped", "siblings_stripped"):
        for item in strip.get(key, []):
            if isinstance(item, dict) and "curie" in item:
                excl.add(item["curie"])
            elif isinstance(item, str):
                excl.add(item)
    return excl


# ---------------------------------------------------------------- per unit

def process_unit(root, unit, reference):
    t_start = time.time()
    stage = {}
    export_name = unit.replace(":", "__") + "_keep_disphe"
    export_dir = root / "exports" / export_name
    baseline_path = root / "outputs" / "baselines" / (export_name + ".npz")
    if not baseline_path.is_file():
        shipped = (Path(__file__).resolve().parents[2] / "artifacts"
                   / "baselines" / (export_name + ".npz"))
        if shipped.is_file():
            baseline_path = shipped
    if not export_dir.is_dir():
        raise FileNotFoundError(
            f"export dir missing: {export_dir}; run the exports stage "
            "(code/exports/build_exports.py) first")
    if not baseline_path.is_file():
        raise FileNotFoundError(
            f"baseline missing: {baseline_path}; run the baselines stage first")
    strip = json.loads((export_dir / "strip_list.json").read_text())

    entities, types = [], []
    with open(export_dir / "entity_types.txt", "rb") as fh:
        for line in fh:
            name, typ = line.rstrip(b"\n").split(b"\t")[:2]
            entities.append(name)
            types.append(int(typ))
    entity_index = {name: i for i, name in enumerate(entities)}
    types = np.asarray(types)
    prefixes = np.array([e.split(b":")[0].decode() for e in entities])
    n_ent = len(entities)
    target_idx = entity_index[unit.encode()]

    with np.load(baseline_path, allow_pickle=False) as z:
        genes = [str(g) for g in z["export_genes"]]
        degree_saved = z["degree_export"].astype(float)
        ppr_saved = z["ppr_export"].astype(float)
    cand_idx = np.array([entity_index[g.encode()] for g in genes])
    n_cand = len(genes)
    cand_pos = {g: i for i, g in enumerate(genes)}
    entity_to_cand = np.full(n_ent, -1, dtype=np.int64)
    entity_to_cand[cand_idx] = np.arange(n_cand)

    t0 = time.time()
    s1, r1, d1, rel1_names = read_edges(export_dir / "train1.txt", entity_index)
    s2, r2, d2, rel2_names = read_edges(export_dir / "train2.txt", entity_index)
    sv, rv, dv, _ = read_edges(export_dir / "valid.txt", entity_index)
    st, rt, dt_, _ = read_edges(export_dir / "test.txt", entity_index)
    stage["read_edges_sec"] = time.time() - t0

    # Known positives and test set, locked definition.
    def target_genes(src, dst):
        return [entities[d].decode() for s, d in zip(src, dst)
                if s == target_idx]
    train2_target = target_genes(s2, d2)
    valid_genes = target_genes(sv, dv)
    test_genes = target_genes(st, dt_)
    known = set(train2_target) | set(valid_genes) | set(test_genes)
    test_idx = np.array([cand_pos[g] for g in test_genes], dtype=int)
    is_test = np.zeros(n_cand, dtype=bool); is_test[test_idx] = True
    is_known_nontarget = np.array(
        [(g in known) and (g not in set(test_genes)) for g in genes])
    is_blocker = ~is_test & ~is_known_nontarget

    # Eligible donors: diseases with train2 rows, minus exclusions.
    train2_diseases = sorted(set(entities[s].decode() for s in s2))
    excl = exclusion_curies(strip)
    eligible = [d for d in train2_diseases
                if d != unit and d not in excl]
    eligible_set = set(eligible)
    donor_exclusion_overlap = [d for d in train2_diseases
                               if d in excl or d == unit]

    t0 = time.time()
    A1 = binary_adjacency(s1, d1, n_ent)
    A2 = binary_adjacency(s2, d2, n_ent)
    A = (A1 + A2).tocsr(); A.data[:] = 1.0
    A1_c = A1[cand_idx]
    A_c = A[cand_idx]
    deg_all = np.asarray(A.sum(axis=1)).ravel()
    stage["adjacency_sec"] = time.time() - t0

    # Distances from target.
    t0 = time.time()
    def distances(mat):
        dist = csgraph.shortest_path(mat, unweighted=True,
                                     indices=target_idx)
        out = dist[cand_idx].astype(float)
        out[~np.isfinite(out)] = 99.0
        return out
    dist_combined = distances(A)
    dist_train1 = distances(A1)
    stage["distance_sec"] = time.time() - t0

    # Neighbor counts by entity type and prefix.
    type_mat = sparse.csr_matrix(
        (np.ones(n_ent), (np.arange(n_ent), types)), shape=(n_ent, 10))
    type_counts = (A1_c @ type_mat).toarray() if sparse.issparse(A1_c @ type_mat) else np.asarray(A1_c @ type_mat)
    def prefix_count(pref):
        ind = (prefixes == pref).astype(float)
        return np.asarray(A1_c @ ind).ravel()
    mondo_count = prefix_count("mondo")

    # Relation incidence for candidate genes in train1.
    rel_cat = {}
    for i, name in enumerate(rel1_names):
        if name in ("INTERACTS_WITH", "ASSOCIATED_WITH",
                    "PHENOTYPE_PRESENT", "PARENT"):
            rel_cat[i] = name
        else:
            rel_cat[i] = "DRUG_OR_OTHER"
    cat_names = ["INTERACTS_WITH", "ASSOCIATED_WITH", "PHENOTYPE_PRESENT",
                 "PARENT", "DRUG_OR_OTHER"]
    cat_of_rel = np.array([cat_names.index(rel_cat[i])
                           for i in range(len(rel1_names))])
    rel_inc = np.zeros((n_cand, len(cat_names)))
    for endpoint in (s1, d1):
        pos = entity_to_cand[endpoint]
        keep = pos >= 0
        np.add.at(rel_inc, (pos[keep], cat_of_rel[r1[keep]]), 1.0)
    bg_edge_incidence = rel_inc.sum(axis=1)
    # Train2 incidence and saved degree check.
    sup_edge = np.zeros(n_cand)
    for endpoint in (s2, d2):
        pos = entity_to_cand[endpoint]
        keep = pos >= 0
        np.add.at(sup_edge, pos[keep], 1.0)
    degree_recomputed = bg_edge_incidence + sup_edge
    degree_max_abs_diff = float(np.abs(degree_recomputed - degree_saved).max())

    # Eligible disease gene sets.
    t0 = time.time()
    elig_pos = {d: i for i, d in enumerate(eligible)}
    d_rows, d_cols = [], []
    set_sizes_full = {}
    seen_pairs = set()
    for s, d in zip(s2, d2):
        dname = entities[s].decode()
        if dname not in eligible_set:
            continue
        set_sizes_full.setdefault(dname, set()).add(entities[d])
        cpos = entity_to_cand[d]
        if cpos >= 0 and (dname, int(cpos)) not in seen_pairs:
            seen_pairs.add((dname, int(cpos)))
            d_rows.append(elig_pos[dname]); d_cols.append(int(cpos))
    D = sparse.csr_matrix(
        (np.ones(len(d_rows)), (d_rows, d_cols)),
        shape=(len(eligible), n_cand))
    set_size = np.array([len(set_sizes_full.get(d, set()))
                         for d in eligible], dtype=float)
    supervision_degree = np.asarray(D.sum(axis=0)).ravel()
    inv_size_vote = np.asarray(D.T @ (1.0 / np.maximum(set_size, 1))).ravel()
    mean_set_size = np.zeros(n_cand); max_set_size = np.zeros(n_cand)
    if len(eligible):
        sums = np.asarray(D.T @ set_size).ravel()
        mean_set_size = np.where(supervision_degree > 0,
                                 sums / np.maximum(supervision_degree, 1), 0)
        scaled = D.T.multiply(set_size[None, :]) if False else None
        # max set size containing gene: D.T scaled by set_size per column
        Dt = D.T.tocsc()
        Dt_scaled = Dt.multiply(set_size[None, :]).tocsr()
        max_set_size = np.asarray(Dt_scaled.max(axis=1).todense()).ravel() \
            if Dt_scaled.nnz else np.zeros(n_cand)
    union_genes = supervision_degree > 0
    # Co-membership.
    co = (D.T @ D).tocsr()
    co_union = np.diff(co.indptr).astype(float) - (supervision_degree > 0)
    co_nodiag = co.copy(); co_nodiag.setdiag(0); co_nodiag.eliminate_zeros()
    max_co = np.asarray(co_nodiag.max(axis=1).todense()).ravel() \
        if co_nodiag.nnz else np.zeros(n_cand)
    stage["donor_sets_sec"] = time.time() - t0

    # Phenotype links of target and eligible diseases.
    hp_mask = (types == 9)
    target_row = A1[target_idx]
    target_pheno = np.zeros(n_ent)
    target_pheno[target_row.indices] = 1.0
    target_pheno = target_pheno * hp_mask
    n_target_pheno = float(target_pheno.sum())
    shared_pheno = np.asarray(A1_c @ target_pheno).ravel()
    elig_ent_idx = np.array([entity_index[d.encode()] for d in eligible])
    if len(eligible):
        pheno_overlap = np.asarray(A1[elig_ent_idx] @ target_pheno).ravel()
        disease_pheno_count = np.asarray(
            A1[elig_ent_idx] @ hp_mask.astype(float)).ravel()
        union_pheno = disease_pheno_count + n_target_pheno - pheno_overlap
        pheno_jaccard = np.where(union_pheno > 0,
                                 pheno_overlap / np.maximum(union_pheno, 1), 0)
        pheno_neighbor = (pheno_overlap > 0).astype(float)
        pheno_diseases_containing = np.asarray(D.T @ pheno_neighbor).ravel()
        pheno_weighted_vote = np.asarray(
            D.T @ (pheno_overlap / np.maximum(set_size, 1))).ravel()
        pheno_jaccard_vote = np.asarray(
            D.T @ (pheno_jaccard / np.maximum(set_size, 1))).ravel()
        Dt_scaled = D.T.tocsc().multiply(pheno_overlap[None, :]).tocsr()
        max_pheno_overlap = np.asarray(
            Dt_scaled.max(axis=1).todense()).ravel() if Dt_scaled.nnz \
            else np.zeros(n_cand)
    else:
        pheno_diseases_containing = np.zeros(n_cand)
        pheno_weighted_vote = np.zeros(n_cand)
        pheno_jaccard_vote = np.zeros(n_cand)
        max_pheno_overlap = np.zeros(n_cand)

    # Gene neighbor matrix, triangles, supervised neighbors.
    t0 = time.time()
    B = A1_c[:, cand_idx].tocsr()
    B.setdiag(0); B.eliminate_zeros(); B.data[:] = 1.0
    gene_deg = np.asarray(B.sum(axis=1)).ravel()
    supervised_gene_neighbors = np.asarray(B @ union_genes.astype(float)).ravel()
    sum_sup_neighbor = np.asarray(B @ supervision_degree).ravel()
    B2 = (B @ B).tocsr()
    triangles = np.asarray(B.multiply(B2).sum(axis=1)).ravel() / 2.0
    clustering = np.where(
        gene_deg > 1,
        2.0 * triangles / np.maximum(gene_deg * (gene_deg - 1), 1), 0)
    stage["gene_graph_sec"] = time.time() - t0

    # Shared neighbors with eligible disease gene sets, and shared annotation.
    t0 = time.time()
    if len(eligible):
        neigh_in_set = (B @ D.T).toarray().astype(float)
        nis_max = neigh_in_set.max(axis=1)
        nis_mean = neigh_in_set.mean(axis=1)
        nis_ge1 = (neigh_in_set >= 1).sum(axis=1).astype(float)
        nis_ge3 = (neigh_in_set >= 3).sum(axis=1).astype(float)
        del neigh_in_set
        ann_cols = np.where(np.isin(types, [1, 2, 7, 8]))[0]
        Ann = A1_c[:, ann_cols].tocsr()
        disease_ann_union = (D @ Ann).tocsr()
        disease_ann_union.data[:] = 1.0
        shared_ann = (Ann @ disease_ann_union.T).toarray().astype(float)
        sa_max = shared_ann.max(axis=1)
        sa_mean = shared_ann.mean(axis=1)
        del shared_ann
    else:
        nis_max = nis_mean = nis_ge1 = nis_ge3 = np.zeros(n_cand)
        sa_max = sa_mean = np.zeros(n_cand)
    stage["shared_neighbor_sec"] = time.time() - t0

    # Common neighbors with target, Adamic-Adar.
    target_nbr = np.zeros(n_ent)
    target_nbr[A[target_idx].indices] = 1.0
    common_nbr = np.asarray(A_c @ target_nbr).ravel()
    aa_weights = target_nbr / np.log(np.maximum(deg_all, 2.0))
    aa_weights[deg_all <= 1] = 0.0
    adamic = np.asarray(A_c @ aa_weights).ravel()

    # Neighbor degree summaries.
    cand_deg_combined = np.asarray(A_c.sum(axis=1)).ravel()
    mean_nbr_deg = np.where(
        cand_deg_combined > 0,
        np.asarray(A_c @ deg_all).ravel() / np.maximum(cand_deg_combined, 1),
        0)
    scaled = A_c.multiply(deg_all[None, :]).tocsr()
    max_nbr_deg = np.asarray(scaled.max(axis=1).todense()).ravel() \
        if scaled.nnz else np.zeros(n_cand)

    # Neighbor type entropy.
    tc = type_counts[:, 1:10]
    totals = tc.sum(axis=1, keepdims=True)
    p = np.where(totals > 0, tc / np.maximum(totals, 1), 0)
    entropy = -np.sum(np.where(p > 0, p * np.log(np.maximum(p, 1e-300)), 0),
                      axis=1)

    raw = {
        "bg_degree_distinct": np.asarray(A1_c.sum(axis=1)).ravel(),
        "bg_edge_incidence": bg_edge_incidence,
        "supervision_degree_eligible": supervision_degree,
        "supervision_edge_count": sup_edge,
        "distance_combined": dist_combined,
        "distance_train1": dist_train1,
        "ppr_saved": ppr_saved,
        "degree_saved": degree_saved,
        "hp_neighbor_count": type_counts[:, 9],
        "shared_phenotype_target_count": shared_pheno,
        "shared_phenotype_fraction_target": shared_pheno / max(n_target_pheno, 1),
        "go_total_count": type_counts[:, 1] + type_counts[:, 2] + type_counts[:, 7],
        "go_type1_count": type_counts[:, 1],
        "go_type2_count": type_counts[:, 2],
        "go_type7_count": type_counts[:, 7],
        "reactome_count": type_counts[:, 8],
        "gene_neighbor_count_bg": gene_deg,
        "disease_neighbor_count_bg": type_counts[:, 3],
        "mondo_neighbor_count_bg": mondo_count,
        "drug_neighbor_count_bg": type_counts[:, 4],
        "other_neighbor_count_bg": (np.asarray(A1_c.sum(axis=1)).ravel()
                                    - type_counts[:, 9] - type_counts[:, 1]
                                    - type_counts[:, 2] - type_counts[:, 7]
                                    - type_counts[:, 8] - type_counts[:, 6]
                                    - type_counts[:, 3] - type_counts[:, 4]),
        "interacts_incidence": rel_inc[:, 0],
        "associated_incidence_bg": rel_inc[:, 1],
        "phenotype_present_incidence": rel_inc[:, 2],
        "parent_incidence": rel_inc[:, 3],
        "drug_relation_incidence": rel_inc[:, 4],
        "mean_neighbor_degree": mean_nbr_deg,
        "max_neighbor_degree": max_nbr_deg,
        "supervised_gene_neighbor_count": supervised_gene_neighbors,
        "supervised_neighbor_fraction": np.where(
            gene_deg > 0, supervised_gene_neighbors / np.maximum(gene_deg, 1), 0),
        "sum_supervision_degree_gene_neighbors": sum_sup_neighbor,
        "common_neighbors_target": common_nbr,
        "adamic_adar_target": adamic,
        "phenotype_neighbor_diseases_containing": pheno_diseases_containing,
        "phenotype_weighted_vote": pheno_weighted_vote,
        "phenotype_jaccard_vote": pheno_jaccard_vote,
        "max_phenotype_overlap_containing": max_pheno_overlap,
        "eligible_inv_size_vote": inv_size_vote,
        "mean_eligible_set_size": mean_set_size,
        "max_eligible_set_size": max_set_size,
        "co_member_union_size": np.maximum(co_union, 0),
        "max_co_membership": max_co,
        "neighbor_in_eligible_set_max": nis_max,
        "neighbor_in_eligible_set_mean": nis_mean,
        "neighbor_in_eligible_set_n_ge1": nis_ge1,
        "neighbor_in_eligible_set_n_ge3": nis_ge3,
        "shared_annotation_max": sa_max,
        "shared_annotation_mean": sa_mean,
        "triangle_count_gene": triangles,
        "clustering_coeff_gene": clustering,
        "neighbor_type_entropy": entropy,
        "two_hop_reachable": (dist_combined <= 2).astype(float),
        "supervision_fraction_of_degree": sup_edge / np.maximum(degree_saved, 1),
        "ppr_percentile": percentile_ranks(ppr_saved),
        "degree_percentile": percentile_ranks(degree_saved),
    }
    assert set(raw.keys()) == set(FEATURE_NAMES), (
        set(FEATURE_NAMES) ^ set(raw.keys()))

    # Graph-proximity arms, locked pessimistic grading.
    consensus_scores = (percentile_ranks(degree_saved)
                        + percentile_ranks(ppr_saved)) / 2.0
    dist_score = np.where(dist_combined >= 99, -999.0, -dist_combined)
    arm_scores = {
        "degree": degree_saved,
        "pagerank_ppr": ppr_saved,
        "consensus_reproduction": consensus_scores,
        "shortest_path_distance": dist_score,
        "two_hop_reachability": (dist_combined <= 2).astype(float),
        "common_neighbor_count_extra": common_nbr,
        "adamic_adar_extra": adamic,
        "shared_phenotype_count_extra": shared_pheno,
        "phenotype_weighted_vote_extra": pheno_weighted_vote,
    }
    arms = {}
    for name, scores in arm_scores.items():
        arms[name] = grade_pessimistic(scores, is_blocker, test_idx)

    # Equivalence classes per profile variant.
    profiles_out = {}
    class_tables = {}
    for prof_name, spec in PROFILES.items():
        t0 = time.time()
        cols = [bin_values(raw[fname], kind) for fname, kind in spec.items()]
        mat = np.column_stack(cols)
        _, inverse = np.unique(mat, axis=0, return_inverse=True)
        inverse = np.asarray(inverse).ravel()
        n_classes = int(inverse.max()) + 1
        size_all = np.bincount(inverse, minlength=n_classes).astype(float)
        size_unfiltered = np.bincount(
            inverse[~is_known_nontarget], minlength=n_classes).astype(float)
        blockers = np.bincount(inverse[is_blocker],
                               minlength=n_classes).astype(float)
        tests_per_class = np.bincount(inverse[is_test],
                                      minlength=n_classes).astype(float)
        valid_per_class = np.bincount(inverse[is_known_nontarget],
                                      minlength=n_classes).astype(float)
        test_class_size_unfiltered = size_unfiltered[inverse[is_test]]
        test_class_size_all = size_all[inverse[is_test]]
        test_blockers = blockers[inverse[is_test]]
        ceilings = {}
        for tie in ("average", "pessimistic"):
            ceilings[tie] = {
                metric: assignment_upper_bound(
                    blockers, tests_per_class, metric, tie)
                for metric in ("mrr", "hits10", "hits100")
            }
            ceilings[tie + "_attainable"] = {
                metric: attainable_ordering(
                    blockers, tests_per_class, metric, tie)[1]
                for metric in ("mrr", "hits10", "hits100")
            }
            ceilings[tie + "_density_order"] = density_order_metrics(
                blockers, tests_per_class, tie)
            ceilings[tie + "_bracket_width"] = {
                metric: ceilings[tie][metric]
                - ceilings[tie + "_attainable"][metric]
                for metric in ("mrr", "hits10", "hits100")
            }
        # Class size distribution over all classes (unfiltered sizes).
        hist_edges = [1, 2, 3, 5, 10, 20, 50, 100, 500, 100000]
        hist = []
        for lo, hi in zip(hist_edges[:-1], hist_edges[1:]):
            hist.append({
                "lo": lo, "hi_exclusive": hi,
                "n_classes": int(np.sum((size_unfiltered >= lo)
                                        & (size_unfiltered < hi))),
                "n_test_genes": int(tests_per_class[
                    (size_unfiltered >= lo)
                    & (size_unfiltered < hi)].sum()),
            })
        profiles_out[prof_name] = {
            "n_features": len(spec),
            "features": list(spec.keys()),
            "binning": dict(spec),
            "n_classes_all_candidates": n_classes,
            "n_classes_with_test": int(np.sum(tests_per_class > 0)),
            "class_size_unfiltered": {
                "mean": float(size_unfiltered.mean()),
                "median": float(np.median(size_unfiltered)),
                "p90": float(np.percentile(size_unfiltered, 90)),
                "max": float(size_unfiltered.max()),
                "n_singleton_classes": int(np.sum(size_unfiltered == 1)),
            },
            "test_gene_class_size_unfiltered": {
                "median": float(np.median(test_class_size_unfiltered)),
                "mean": float(test_class_size_unfiltered.mean()),
                "p90": float(np.percentile(test_class_size_unfiltered, 90)),
                "max": float(test_class_size_unfiltered.max()),
                "fraction_gt20": float(np.mean(test_class_size_unfiltered > 20)),
                "fraction_gt100": float(np.mean(test_class_size_unfiltered > 100)),
                "fraction_singleton": float(np.mean(test_class_size_unfiltered == 1)),
            },
            "test_gene_class_size_all_candidates": {
                "median": float(np.median(test_class_size_all)),
                "fraction_gt20": float(np.mean(test_class_size_all > 20)),
            },
            "test_gene_blockers_in_class": {
                "median": float(np.median(test_blockers)),
                "mean": float(test_blockers.mean()),
                "fraction_gt20": float(np.mean(test_blockers > 20)),
            },
            "class_size_histogram_unfiltered": hist,
            "ceiling": ceilings,
            "timing_sec": time.time() - t0,
        }
        if prof_name == "primary_fine":
            class_tables[prof_name] = {
                "size_all": size_all, "size_unfiltered": size_unfiltered,
                "blockers": blockers, "tests": tests_per_class,
                "valid": valid_per_class,
            }

    ref = reference["units"].get(unit, {}) if reference else {}
    result = {
        "unit": unit,
        "name": strip.get("name"),
        "cluster": strip.get("cluster"),
        "export_dir": export_name,
        "input_paths": {
            "export": str(export_dir),
            "baseline_npz": str(baseline_path),
            "strip_list": str(export_dir / "strip_list.json"),
        },
        "n_candidates": n_cand,
        "n_entities": n_ent,
        "n_known": len(known),
        "n_known_nontarget_filtered": int(is_known_nontarget.sum()),
        "n_test": int(is_test.sum()),
        "n_valid": len(valid_genes),
        "n_train2_target_rows": len(train2_target),
        "n_train1_edges": int(len(s1)),
        "n_train2_edges": int(len(s2)),
        "n_target_phenotypes_train1": int(n_target_pheno),
        "exclusions_count": len(excl),
        "eligible_donor_count": len(eligible),
        "train2_disease_count": len(train2_diseases),
        "donor_exclusion_overlap_in_train2": donor_exclusion_overlap,
        "degree_recomputed_max_abs_diff_vs_saved": degree_max_abs_diff,
        "distance_distribution_test": {
            str(k): int(v) for k, v in zip(
                *np.unique(dist_combined[is_test], return_counts=True))},
        "distance_distribution_candidates": {
            str(k): int(v) for k, v in zip(
                *np.unique(dist_combined, return_counts=True))},
        "arms": arms,
        "profiles": profiles_out,
        "reference_model_consensus": ref,
        "stage_timing_sec": stage,
        "wall_sec": time.time() - t_start,
        "notes": ("Profiles built without test or valid labels. Ceiling "
                  "orders classes with test labels; ceiling is an assignment "
                  "upper bound with an attainable optimized ordering, "
                  "separately per metric and tie rule."),
    }
    return result, class_tables


def macro(rows, getter):
    vals = [getter(r) for r in rows]
    return float(statistics.mean(vals))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", "--work", dest="root",
                        default=os.environ.get(
                            "BENCH_WORK",
                            str(Path(__file__).resolve().parents[2] / "work")),
                        help="work tree holding exports/ and outputs/baselines/")
    parser.add_argument("--output-dir", "--out", dest="output_dir",
                        default=None,
                        help="default <root>/outputs/profile")
    parser.add_argument("--reference", default=None,
                        help="reference_consensus_primary.json path")
    parser.add_argument("--units", default=None,
                        help="comma separated subset, default all 13 primary")
    parser.add_argument("--self-test-only", action="store_true")
    args = parser.parse_args()

    self_test()
    if args.self_test_only:
        return
    root = Path(args.root)
    out = Path(args.output_dir) if args.output_dir else root / "outputs" / "profile"
    out.mkdir(parents=True, exist_ok=True)
    (out / "per_unit").mkdir(exist_ok=True)
    reference_path = Path(args.reference) if args.reference else \
        root / "outputs" / "consensus_results.json"
    reference = json.loads(reference_path.read_text()) \
        if reference_path.is_file() else {}
    if not reference:
        print(f"note: no consensus reference at {reference_path}; "
              "reproduction comparison skipped", flush=True)
    units = args.units.split(",") if args.units else PRIMARY_UNITS

    t_all = time.time()
    rows = []
    for unit in units:
        print(f"unit {unit} start", flush=True)
        result, class_tables = process_unit(root, unit, reference)
        rows.append(result)
        (out / "per_unit" / (unit.replace(":", "__") + ".json")).write_text(
            json.dumps(result, indent=2, sort_keys=True) + "\n")
        ct = class_tables["primary_fine"]
        with open(out / "per_unit" /
                  (unit.replace(":", "__") + "_primary_classes.csv"),
                  "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["class_id", "size_all_candidates",
                        "size_unfiltered", "blockers", "test_genes",
                        "valid_or_known_nontarget_genes"])
            for i in range(len(ct["size_all"])):
                w.writerow([i, int(ct["size_all"][i]),
                            int(ct["size_unfiltered"][i]),
                            int(ct["blockers"][i]), int(ct["tests"][i]),
                            int(ct["valid"][i])])
        print(f"unit {unit} done wall {result['wall_sec']:.1f}s "
              f"primary classes "
              f"{result['profiles']['primary_fine']['n_classes_all_candidates']} "
              f"ceiling avg MRR "
              f"{result['profiles']['primary_fine']['ceiling']['average']['mrr']:.4f}",
              flush=True)

    # Macro summary.
    summary = {"n_units": len(rows), "units": [r["unit"] for r in rows],
               "arms_macro": {}, "profiles_macro": {}}
    for arm in rows[0]["arms"]:
        summary["arms_macro"][arm] = {
            m: macro(rows, lambda r, a=arm, m=m: r["arms"][a][m])
            for m in ("mrr", "hits10", "hits100", "mean_rank")}
    for prof in PROFILES:
        entry = {}
        for tie in ("average", "pessimistic", "average_attainable",
                    "pessimistic_attainable", "average_density_order",
                    "pessimistic_density_order", "average_bracket_width",
                    "pessimistic_bracket_width"):
            entry["ceiling_" + tie] = {
                m: macro(rows, lambda r, p=prof, t=tie, m=m:
                         r["profiles"][p]["ceiling"][t][m])
                for m in ("mrr", "hits10", "hits100")}
        entry["median_test_class_size_unfiltered_macro"] = macro(
            rows, lambda r, p=prof: r["profiles"][p]
            ["test_gene_class_size_unfiltered"]["median"])
        entry["fraction_test_gt20_macro"] = macro(
            rows, lambda r, p=prof: r["profiles"][p]
            ["test_gene_class_size_unfiltered"]["fraction_gt20"])
        entry["fraction_test_singleton_macro"] = macro(
            rows, lambda r, p=prof: r["profiles"][p]
            ["test_gene_class_size_unfiltered"]["fraction_singleton"])
        entry["n_classes_macro"] = macro(
            rows, lambda r, p=prof: r["profiles"][p]
            ["n_classes_all_candidates"])
        summary["profiles_macro"][prof] = entry
    if reference:
        summary["reference_aggregate"] = reference.get("aggregate", {})
        summary["reproduction_max_abs_diff_vs_reference"] = {}
        for arm, refkey in (("degree", "degree"),
                            ("pagerank_ppr", "ppr"),
                            ("consensus_reproduction", "consensus")):
            diffs = []
            for r in rows:
                ref = r["reference_model_consensus"].get(refkey, {})
                for m in ("mrr", "hits10", "hits100"):
                    if m in ref:
                        diffs.append(abs(r["arms"][arm][m] - ref[m]))
            summary["reproduction_max_abs_diff_vs_reference"][arm] = \
                max(diffs) if diffs else None
    summary["total_wall_sec"] = time.time() - t_all
    summary["per_unit_wall_sec"] = {r["unit"]: r["wall_sec"] for r in rows}

    (out / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n")
    (out / "results_per_unit.json").write_text(
        json.dumps(rows, indent=2, sort_keys=True) + "\n")
    (out / "profile_definitions.json").write_text(json.dumps({
        "features": {k: {"definition": v[0], "primary_bin": v[1]}
                     for k, v in FEATURE_DEFS.items()},
        "profiles": PROFILES,
        "bin_edges": {
            "count_fine": COUNT_FINE_EDGES.tolist(),
            "count_coarse": COUNT_COARSE_EDGES.tolist(),
            "count_vcoarse": COUNT_VCOARSE_EDGES.tolist(),
        },
        "bound_scope": (
            "Bounds scoring rules whose score depends only on the stated "
            "binned profile, under locked filtered grading. Does not bound "
            "finer features, exact neighbor identity, embeddings, text, or "
            "outside knowledge."),
    }, indent=2, sort_keys=True) + "\n")
    (out / "timing.json").write_text(json.dumps({
        "total_wall_sec": summary["total_wall_sec"],
        "per_unit_wall_sec": summary["per_unit_wall_sec"],
        "per_unit_stage_sec": {r["unit"]: r["stage_timing_sec"]
                               for r in rows},
    }, indent=2, sort_keys=True) + "\n")

    # Combined CSVs.
    with open(out / "arms_per_unit.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["unit", "name", "cluster", "n_candidates", "n_known",
                    "n_test", "method", "mrr", "hits10", "hits100",
                    "mean_rank", "median_rank", "exclusions_count",
                    "eligible_donor_count", "input_export", "notes"])
        for r in rows:
            for method, vals in r["arms"].items():
                w.writerow([r["unit"], r["name"], r["cluster"],
                            r["n_candidates"], r["n_known"], r["n_test"],
                            method, vals["mrr"], vals["hits10"],
                            vals["hits100"], vals["mean_rank"],
                            vals["median_rank"], r["exclusions_count"],
                            r["eligible_donor_count"],
                            r["input_paths"]["export"], "pessimistic ties, filtered"])
    with open(out / "profiles_per_unit.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["unit", "name", "cluster", "n_candidates", "n_known",
                    "n_test", "profile", "n_features", "n_classes",
                    "n_classes_with_test", "median_test_class_size_unfiltered",
                    "mean_test_class_size_unfiltered",
                    "fraction_test_gt20", "fraction_test_gt100",
                    "fraction_test_singleton", "median_test_blockers",
                    "ceiling_average_mrr", "ceiling_average_hits10",
                    "ceiling_average_hits100", "ceiling_pessimistic_mrr",
                    "ceiling_pessimistic_hits10",
                    "ceiling_pessimistic_hits100",
                    "density_order_average_mrr",
                    "attainable_average_mrr", "attainable_pessimistic_mrr",
                    "bracket_width_average_mrr",
                    "exclusions_count", "eligible_donor_count",
                    "input_export", "notes"])
        for r in rows:
            for prof, vals in r["profiles"].items():
                w.writerow([
                    r["unit"], r["name"], r["cluster"], r["n_candidates"],
                    r["n_known"], r["n_test"], prof, vals["n_features"],
                    vals["n_classes_all_candidates"],
                    vals["n_classes_with_test"],
                    vals["test_gene_class_size_unfiltered"]["median"],
                    vals["test_gene_class_size_unfiltered"]["mean"],
                    vals["test_gene_class_size_unfiltered"]["fraction_gt20"],
                    vals["test_gene_class_size_unfiltered"]["fraction_gt100"],
                    vals["test_gene_class_size_unfiltered"]["fraction_singleton"],
                    vals["test_gene_blockers_in_class"]["median"],
                    vals["ceiling"]["average"]["mrr"],
                    vals["ceiling"]["average"]["hits10"],
                    vals["ceiling"]["average"]["hits100"],
                    vals["ceiling"]["pessimistic"]["mrr"],
                    vals["ceiling"]["pessimistic"]["hits10"],
                    vals["ceiling"]["pessimistic"]["hits100"],
                    vals["ceiling"]["average_density_order"]["mrr"],
                    vals["ceiling"]["average_attainable"]["mrr"],
                    vals["ceiling"]["pessimistic_attainable"]["mrr"],
                    vals["ceiling"]["average_bracket_width"]["mrr"],
                    r["exclusions_count"], r["eligible_donor_count"],
                    r["input_paths"]["export"],
                    "assignment upper bound ceiling, attainable ordering in JSON"])
    with open(out / "class_size_distribution.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["unit", "profile", "size_lo", "size_hi_exclusive",
                    "n_classes", "n_test_genes"])
        for r in rows:
            for prof, vals in r["profiles"].items():
                for h in vals["class_size_histogram_unfiltered"]:
                    w.writerow([r["unit"], prof, h["lo"], h["hi_exclusive"],
                                h["n_classes"], h["n_test_genes"]])

    write_report(out, rows, summary)
    print(json.dumps(summary, indent=2, sort_keys=True))


def fmt(x, nd=4):
    return f"{x:.{nd}f}"


def write_report(out, rows, summary):
    lines = []
    lines.append("# Indistinguishability profiles and equivalence-class ceilings")
    lines.append("")
    lines.append("Child 3, corrected ceiling audit, 2026-12-16. Protocol: "
                 "PROTOCOL_FROZEN.md. Exact local exports only. No paper edit, "
                 "submission, push, upload, posting, email, or external contact.")
    lines.append("")
    lines.append("## Bound scope, stated precisely")
    lines.append("")
    lines.append("1. The ceiling bounds any scoring rule whose score for a "
                 "candidate gene depends only on the stated binned profile "
                 "of that gene, under the locked filtered grading with the "
                 "stated tie rule.")
    lines.append("2. It does not bound models that use finer features, exact "
                 "neighbor identity, learned embeddings, gene text, or "
                 "knowledge outside the frozen graph and training supervision.")
    lines.append("3. Class ordering in the ceiling uses test labels. That is "
                 "the oracle part of the construction. No deployable method "
                 "is claimed to reach the ceiling.")
    lines.append("4. Profiles use train1 background, train2 supervision, "
                 "saved degree and personalized PageRank, and target "
                 "phenotype links retained in train1. Test and valid labels "
                 "never enter a profile.")
    lines.append("")
    lines.append("## Headline macro results, 13 primary units")
    lines.append("")
    lines.append("| Profile | Features | Classes per unit, mean | Median test class size, macro mean of medians | Test genes in class larger than 20, macro | Ceiling upper bound average-tie MRR | Attainable average MRR | Ceiling avg Hits10 | Ceiling avg Hits100 | Ceiling upper bound pessimistic-tie MRR | Attainable pessimistic MRR | Ceiling pess Hits10 | Ceiling pess Hits100 |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for prof in PROFILES:
        e = summary["profiles_macro"][prof]
        lines.append(
            f"| {prof} | {len(PROFILES[prof])} | {e['n_classes_macro']:.0f} | "
            f"{e['median_test_class_size_unfiltered_macro']:.1f} | "
            f"{e['fraction_test_gt20_macro']:.3f} | "
            f"{fmt(e['ceiling_average']['mrr'])} | "
            f"{fmt(e['ceiling_average_attainable']['mrr'])} | "
            f"{fmt(e['ceiling_average']['hits10'])} | "
            f"{fmt(e['ceiling_average']['hits100'])} | "
            f"{fmt(e['ceiling_pessimistic']['mrr'])} | "
            f"{fmt(e['ceiling_pessimistic_attainable']['mrr'])} | "
            f"{fmt(e['ceiling_pessimistic']['hits10'])} | "
            f"{fmt(e['ceiling_pessimistic']['hits100'])} |")
    lines.append("")
    lines.append("Reference macro values from the locked protocol and local "
                 "consensus file: model MRR 0.012229, Hits10 0.019993, "
                 "Hits100 0.088397; consensus MRR 0.012066, Hits10 0.025059, "
                 "Hits100 0.102006; degree MRR 0.003737; PageRank MRR 0.006650.")
    lines.append("")
    lines.append("## Graph-proximity arms, macro, pessimistic ties, filtered")
    lines.append("")
    lines.append("| Method | MRR | Hits10 | Hits100 | Mean rank |")
    lines.append("|---|---|---|---|---|")
    for arm, vals in summary["arms_macro"].items():
        lines.append(f"| {arm} | {fmt(vals['mrr'], 6)} | {fmt(vals['hits10'])} "
                     f"| {fmt(vals['hits100'])} | {vals['mean_rank']:.1f} |")
    lines.append("")
    if "reproduction_max_abs_diff_vs_reference" in summary:
        lines.append("Reproduction check against local consensus reference, "
                     "maximum absolute difference over 13 units and three "
                     "metrics: " + json.dumps(
                         summary["reproduction_max_abs_diff_vs_reference"]) + ".")
        lines.append("")
    lines.append("## Per-unit results, primary fine profile")
    lines.append("")
    lines.append("| Unit | Name | Cluster | Candidates | Known | Test | Eligible donors | Classes | Median test class size | Fraction test class larger than 20 | Ceiling avg MRR | Ceiling avg Hits10 | Ceiling avg Hits100 | Ceiling pess MRR | Model MRR ref | Consensus MRR reproduced | Degree MRR | PageRank MRR | Distance MRR | Two-hop MRR |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        p = r["profiles"]["primary_fine"]
        ref = r.get("reference_model_consensus", {})
        model_mrr = ref.get("model", {}).get("mrr", float("nan"))
        lines.append(
            f"| {r['unit']} | {r['name']} | {r['cluster']} | "
            f"{r['n_candidates']} | {r['n_known']} | {r['n_test']} | "
            f"{r['eligible_donor_count']} | "
            f"{p['n_classes_all_candidates']} | "
            f"{p['test_gene_class_size_unfiltered']['median']:.1f} | "
            f"{p['test_gene_class_size_unfiltered']['fraction_gt20']:.3f} | "
            f"{fmt(p['ceiling']['average']['mrr'])} | "
            f"{fmt(p['ceiling']['average']['hits10'])} | "
            f"{fmt(p['ceiling']['average']['hits100'])} | "
            f"{fmt(p['ceiling']['pessimistic']['mrr'])} | "
            f"{fmt(model_mrr, 6)} | "
            f"{fmt(r['arms']['consensus_reproduction']['mrr'], 6)} | "
            f"{fmt(r['arms']['degree']['mrr'], 6)} | "
            f"{fmt(r['arms']['pagerank_ppr']['mrr'], 6)} | "
            f"{fmt(r['arms']['shortest_path_distance']['mrr'], 6)} | "
            f"{fmt(r['arms']['two_hop_reachability']['mrr'], 6)} |")
    lines.append("")
    lines.append("## Per-unit sensitivity, moderate and core profiles")
    lines.append("")
    lines.append("| Unit | Moderate classes | Moderate median test class | Moderate fraction larger than 20 | Moderate ceiling avg MRR | Moderate ceiling avg Hits100 | Core classes | Core median test class | Core fraction larger than 20 | Core ceiling avg MRR | Core ceiling avg Hits100 |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        m = r["profiles"]["moderate"]; c = r["profiles"]["core"]
        lines.append(
            f"| {r['unit']} | {m['n_classes_all_candidates']} | "
            f"{m['test_gene_class_size_unfiltered']['median']:.1f} | "
            f"{m['test_gene_class_size_unfiltered']['fraction_gt20']:.3f} | "
            f"{fmt(m['ceiling']['average']['mrr'])} | "
            f"{fmt(m['ceiling']['average']['hits100'])} | "
            f"{c['n_classes_all_candidates']} | "
            f"{c['test_gene_class_size_unfiltered']['median']:.1f} | "
            f"{c['test_gene_class_size_unfiltered']['fraction_gt20']:.3f} | "
            f"{fmt(c['ceiling']['average']['mrr'])} | "
            f"{fmt(c['ceiling']['average']['hits100'])} |")
    lines.append("")
    lines.append("## Per-unit sensitivity, all profile variants")
    lines.append("")
    lines.append("| Unit | Profile | Classes | Median test class size | Fraction test class larger than 20 | Fraction test singleton | Ceiling upper avg MRR | Attainable avg MRR | Ceiling upper avg Hits10 | Ceiling upper avg Hits100 | Ceiling upper pess MRR |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        for prof, vals in r["profiles"].items():
            lines.append(
                f"| {r['unit']} | {prof} | {vals['n_classes_all_candidates']} | "
                f"{vals['test_gene_class_size_unfiltered']['median']:.1f} | "
                f"{vals['test_gene_class_size_unfiltered']['fraction_gt20']:.3f} | "
                f"{vals['test_gene_class_size_unfiltered']['fraction_singleton']:.3f} | "
                f"{fmt(vals['ceiling']['average']['mrr'])} | "
                f"{fmt(vals['ceiling']['average_attainable']['mrr'])} | "
                f"{fmt(vals['ceiling']['average']['hits10'])} | "
                f"{fmt(vals['ceiling']['average']['hits100'])} | "
                f"{fmt(vals['ceiling']['pessimistic']['mrr'])} |")
    lines.append("")
    lines.append("## Exact profile definitions")
    lines.append("")
    lines.append("1. Primary fine profile: all features in the table below, "
                 "each binned as stated. Two candidate genes are in the same "
                 "equivalence class only if every binned feature matches.")
    lines.append("2. Moderate profile: the subset and coarser bins listed in "
                 "profile_definitions.json.")
    lines.append("3. Coarse ladder profiles: sensitivity variants with "
                 "very coarse bins, listed in profile_definitions.json. "
                 "They show how the ceiling falls as profile resolution "
                 "falls. They do not bound richer profiles.")
    lines.append("4. Core profile: distance, saved degree, supervision "
                 "degree, personalized PageRank, shared phenotype count, "
                 "phenotype count, Gene Ontology count, and pathway count, "
                 "with coarse bins listed in profile_definitions.json.")
    lines.append("5. Bin kinds: count_fine is exact for counts 0 to 10, then "
                 "intervals starting 11, 16, 21, 31, 46, 66, 91, 126, 176, "
                 "251, 351, 501, 751, 1001, 1501, 2251, 3501, 6001, 10001. "
                 "count_coarse is exact 0 to 5, then intervals starting 6, "
                 "11, 21, 41, 81, 161, 321, 641, 1281, 2561, 5121, 10241. "
                 "count_vcoarse intervals start 0, 1, 3, 11, 41, 161, 641, 2561, 10241. "
                 "small_exact is exact 0 to 20, then count_fine widening. "
                 "logW bins positive values by floor of log10 value divided "
                 "by W, with zero as its own code. ratioW bins a fraction "
                 "by floor of value divided by W. exact_capC caps an exact "
                 "integer at C, with unreachable distance coded 99. pct2 "
                 "bins a percentile in steps of 0.02. decile01 bins entropy "
                 "in steps of 0.1 nats.")
    lines.append("6. Class size for test genes is reported on the unfiltered "
                 "candidate set, meaning candidates minus non-target known "
                 "positives. Blockers in a class are unfiltered candidates "
                 "that are not test genes. Only blockers can rank ahead of "
                 "a graded test gene under locked filtering.")
    lines.append("7. Ceiling computation: the true profile ceiling is the "
                 "best ordering of test-containing classes, separately for "
                 "MRR, Hits10, Hits100, and for average and pessimistic "
                 "ties. Average rank in a class placed after a given number "
                 "of earlier blockers is offset plus 1 plus half the class "
                 "blocker count. Pessimistic rank is offset plus 1 plus the "
                 "full class blocker count. The reported ceiling is a valid "
                 "assignment upper bound on that best ordering: the class at "
                 "position p has offset at least the sum of the p smallest "
                 "blocker counts, and the Hungarian assignment maximizes the "
                 "sum of contributions capped at those minimum offsets, "
                 "also capped by the first-place relaxation. An attainable "
                 "optimized ordering, from sorting keys and greedy starts "
                 "improved by adjacent swaps, is reported beside it. The "
                 "true ceiling lies in that bracket. Bracket widths are in "
                 "summary.json and results_per_unit.json.")
    lines.append("")
    lines.append("| Feature | Primary bin | Definition |")
    lines.append("|---|---|---|")
    for name in FEATURE_NAMES:
        definition, kind = FEATURE_DEFS[name]
        lines.append(f"| {name} | {kind} | {definition} |")
    lines.append("")
    lines.append("## Verification and timing")
    lines.append("")
    lines.append("1. Toy unit tests in the code check pessimistic grading, "
                 "distance direction with nearest first, the ceiling "
                 "bracket against brute-force permutations on 60 random small class "
                 "sets for all metrics and tie rules, and binning edges. "
                 "See self_test.log.")
    lines.append("2. Saved degree was recomputed as train1 plus train2 edge "
                 "incidence for every unit. Maximum absolute difference per "
                 "unit is in results_per_unit.json.")
    lines.append("3. Eligible donor exclusion overlap inside train2 is "
                 "reported per unit in results_per_unit.json. The protocol "
                 "expects an empty overlap.")
    lines.append(f"4. Total wall time {summary['total_wall_sec']:.1f} seconds "
                 "locally for the units in this run. Per-unit and per-stage "
                 "timing is in timing.json.")
    lines.append("")
    lines.append("## Interpretation limits for the coordinator")
    lines.append("")
    lines.append("1. A near injective profile gives a ceiling near 1 by "
                 "construction. Oracle ordering knows which singleton class "
                 "holds a test gene, and other test genes are filtered, so "
                 "that test gene ranks first. A high ceiling of that kind "
                 "is not evidence that deployable signal exists. A low "
                 "ceiling would have been strong evidence against "
                 "profile-only rules. The asymmetry matters.")
    lines.append("2. Read the primary fine ceiling as a bound on profile-only "
                 "rules with that rich binned profile. If it is high, this "
                 "arm does not show low signal. It shows the rich profile "
                 "separates genes enough that indistinguishability alone "
                 "cannot cap performance near the model.")
    lines.append("3. Read moderate, core, and coarse ladder ceilings as sensitivity to "
                 "profile richness. They bound only those coarser profiles.")
    lines.append("4. Graph-proximity arms are deployable scores with no test "
                 "labels, graded with pessimistic ties. Distance ranks "
                 "nearest first. Two-hop reachability is a binary score, so "
                 "pessimistic ties penalize it heavily by construction.")
    lines.append("")
    (out / "REPORT.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
