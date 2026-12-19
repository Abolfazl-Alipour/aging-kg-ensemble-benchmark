#!/usr/bin/env python3
"""Child 4 controls for the corrected ceiling audit (2026-12-16).

Frozen protocol: ../PROTOCOL_FROZEN.md. This file implements, exactly as
stated here (the donor-family definition used for every control in this
folder):

ORACLE donor family (label every result ORACLE; bounds similarity-transfer
methods of this family only):
  1. Eligible donors are diseases/sources with retained ASSOCIATED_WITH
     supervision rows in the unit train2.txt, after removing the target,
     cluster mates, ancestors stripped, and siblings/overlap-stripped
     diseases from strip_list.json. Disclosed-band diseases are retained
     (they were not stripped). Donor gene sets are restricted to the
     export-gene candidate universe; duplicate rows are deduplicated.
  2. For a graded gene set S (true test set, planted set, visible set, or
     one matched-random set), each donor d gets two similarities computed
     from S (this is the oracle label use):
       oc  = |D_d intersect S| / min(|D_d|, |S|)   (overlap coefficient)
       cos = |D_d intersect S| / sqrt(|D_d| * |S|) (cosine)
  3. Donors are ordered by similarity descending, then intersection size
     descending, then donor size ascending, then curie ascending.
  4. For K in {1,3,5,10,20,50,100,200,all}, score(g) =
     sum over the top-K donors of sim_d * 1[g in D_d]. Higher is better.
  5. The ORACLE-selected cell is the (similarity, K) cell with maximal
     MRR on S; ties broken by maximal Hits@100, then smallest K, then
     oc before cos. The full selection is repeated from scratch on every
     matched-random set. All 18 cells are also reported separately.

Grading (locked): disease-to-gene only; candidates are export_genes from
the saved baseline npz; non-target known positives are removed from the
ranking (filtered); pessimistic ties, rank = 1 + number of unfiltered
non-target candidates with score >= target score. Average-tie ranks are
implemented and unit-tested, and used only where explicitly labelled.

Matched-random negative controls: same size as the unit test set, sampled
without replacement from candidates that are not known positives
(train2 target rows, valid, or test), matching the test set exactly on
strata = degree band x graph-distance-to-target, where
  degree band = min(24, floor(2*log2(max(degree_export,1))))
    (half-log2 bands, each a factor sqrt(2) wide: band b covers
     degrees [2^(b/2), 2^((b+1)/2))), degree_export from the saved
     baseline npz;
  distance = undirected BFS distance from the target disease node in
    train1.txt, capped at 4 (distances 4 and above grouped; unreachable
    kept as its own group 99).
If a stratum pool is smaller than the need, the shortfall is filled from
the same distance group at the nearest degree band (then nearest
distance), and the number of non-exact matches is recorded per replicate.
For a random set S the known-positive filter is valid union S, so the
competitor count equals the true grading competitor count exactly.

Positive controls per unit:
  planted: synthetic set copied exactly from the eligible donor whose
    export gene count is closest to n_test (ties by curie); that donor
    stays eligible. Pass requires the top oc donor to be the source and
    ORACLE-selected MRR >= 0.99.
  visible: eligible donor whose export gene count is closest to 100
    (ties by curie), supervision retained. Two pass checks: self-score
    (indicator of own supervision) MRR >= 0.99, and ORACLE family with
    self eligible MRR >= 0.99. ORACLE excluding self is reported as a
    diagnostic only, not a pass gate.

Inputs: <root>/exports/<unit>_keep_disphe/ and
<root>/outputs/baselines/<unit>_keep_disphe.npz (root = work tree).
Run, e.g.:
  python3 code/controls/controls_audit.py --root work \
      --n-random 1000 --workers 12 --seed 20261216 --out work/outputs/controls
"""

import argparse
import collections
import json
import math
import multiprocessing as mp
import os
import random
import sys
import time
from pathlib import Path

import numpy as np

PRIMARY_UNITS = [
    "mondo:0010196", "mondo:0008310", "mondo:0011913", "mondo:0012853",
    "mondo:0014157", "mondo:0957576", "mondo:0008199", "mondo:0007669",
    "mondo:0010785", "mondo:0012192", "mondo:0012522", "mondo:0100164",
    "mondo:0100165",
]
KS = [1, 3, 5, 10, 20, 50, 100, 200, "all"]
SIMS = ["oc", "cos"]


# ---------------------------------------------------------------- grading
def ranks_from_scores(scores, target_idx, known_mask, tie="pessimistic"):
    """Filtered ranks of target_idx. known_mask marks known positives
    (targets plus non-target known positives); competitors are candidates
    outside known_mask. Higher score ranks first."""
    scores = np.asarray(scores, dtype=float)
    target_idx = np.asarray(target_idx, dtype=int)
    comp = np.sort(scores[~known_mask])
    ts = scores[target_idx]
    left = np.searchsorted(comp, ts, side="left")    # competitors < ts
    right = np.searchsorted(comp, ts, side="right")  # competitors <= ts
    n_comp = len(comp)
    if tie == "pessimistic":
        return 1.0 + (n_comp - left)                 # 1 + #(>= ts)
    if tie == "average":
        greater = n_comp - right
        equal = right - left
        return 1.0 + greater + equal / 2.0
    raise ValueError(tie)


def grade(scores, target_idx, known_mask, tie="pessimistic"):
    ranks = ranks_from_scores(scores, target_idx, known_mask, tie=tie)
    return {
        "mrr": float(np.mean(1.0 / ranks)),
        "hits10": float(np.mean(ranks <= 10)),
        "hits100": float(np.mean(ranks <= 100)),
        "mean_rank": float(np.mean(ranks)),
        "n_test": int(len(ranks)),
    }


# ---------------------------------------------------------------- donors
def exclusion_set(strip):
    excl = set(strip.get("cluster_mates_withheld", []))
    excl |= {x["curie"] for x in strip.get("ancestors_stripped", [])}
    excl |= {x["curie"] for x in strip.get("siblings_stripped", [])}
    excl.add(strip["unit"])
    return excl


def eligible_donor_names(train2_sources, strip):
    """Eligible donors: retained train2 sources minus every exclusion."""
    excl = exclusion_set(strip)
    return sorted(s for s in set(train2_sources) if s not in excl), excl


def donor_order(sim, inter, dsize):
    """Order donors: sim desc, intersection desc, size asc, index asc
    (donor names are pre-sorted, so index asc is curie asc)."""
    return np.lexsort((np.arange(len(sim)), dsize, -inter, -sim))


def oracle_cells(donor_arrays, dsize, inv, S, known_mask, n_genes, ks=KS):
    """All (sim, K) cells of the ORACLE family for graded set S.

    donor_arrays: list of np arrays of gene indices per donor.
    inv: gene index -> list of donor indices containing it.
    Returns (cells, top_donors) where cells maps "sim:K" to metrics and
    top_donors maps sim to the ordered donor indices (first 10)."""
    S = np.asarray(S, dtype=int)
    inter = np.zeros(len(donor_arrays), dtype=int)
    for g in S:
        for di in inv[g]:
            inter[di] += 1
    sims = {
        "oc": inter / np.minimum(dsize, len(S)),
        "cos": inter / np.sqrt(dsize * len(S)),
    }
    cells = {}
    tops = {}
    total = len(donor_arrays)
    for sim_name in SIMS:
        sim = sims[sim_name]
        order = donor_order(sim, inter, dsize)
        tops[sim_name] = order[:10]
        checkpoints = collections.defaultdict(list)
        for k in ks:
            checkpoints[total if k == "all" else min(int(k), total)].append(k)
        scores = np.zeros(n_genes, dtype=float)
        for rank_k, di in enumerate(order, start=1):
            if sim[di] > 0:
                scores[donor_arrays[di]] += sim[di]
            if rank_k in checkpoints:
                metrics = grade(scores, S, known_mask)
                for k_label in checkpoints[rank_k]:
                    cells[f"{sim_name}:{k_label}"] = metrics
            if rank_k >= max(checkpoints):
                break
    return cells, tops, inter, sims


def select_oracle_cell(cells):
    """ORACLE selection: max MRR, then max Hits@100, then smallest K,
    then oc before cos. Returns (cell_key, metrics)."""
    def key(item):
        cell_key, m = item
        sim_name, k_label = cell_key.split(":")
        k_num = 10 ** 9 if k_label == "all" else int(k_label)
        return (m["mrr"], m["hits100"], -k_num, 1 if sim_name == "oc" else 0)
    return max(cells.items(), key=key)


# ---------------------------------------------------------------- matching
def degree_band(degree):
    return min(24, int(math.floor(2.0 * math.log2(max(float(degree), 1.0)))))


def dist_group(dist):
    if dist < 0:
        return 99
    return min(int(dist), 4)


def sample_matched(rng, need, pool_by_stratum):
    """Sample sum(need.values()) genes matching strata counts.

    need: Counter[(band, dist_group)] -> count.
    pool_by_stratum: dict[(band, dist_group)] -> list of gene indices.
    Returns (sample list, n_exact_stratum_matches). Shortfalls fall back
    to nearest degree band within the same distance group, then nearest
    distance group; fallback picks count as non-exact."""
    sample = []
    sampled = set()
    n_exact = 0
    shortfalls = []  # (band, dist_group, count)
    for stratum, count in sorted(need.items()):
        pool = pool_by_stratum.get(stratum, [])
        take = min(count, len(pool))
        if take:
            picked = rng.sample(pool, take)
            sample.extend(picked)
            sampled.update(picked)
            n_exact += take
        if count > take:
            shortfalls.append((stratum[0], stratum[1], count - take))
    for band, dg, count in shortfalls:
        remaining = count
        # Expand search radius over (distance offset, band offset),
        # preferring same distance, then nearest band.
        for dist_off in range(0, 100):
            if remaining == 0:
                break
            cand_dgs = [dg] if dist_off == 0 else [dg - dist_off, dg + dist_off]
            for band_off in range(0, 30):
                if remaining == 0:
                    break
                if dist_off == 0 and band_off == 0:
                    continue  # exact stratum already exhausted
                cand_bands = [band] if band_off == 0 else [band - band_off, band + band_off]
                candidates = []
                for cdg in cand_dgs:
                    for cb in cand_bands:
                        for g in pool_by_stratum.get((cb, cdg), []):
                            if g not in sampled:
                                candidates.append(g)
                if candidates:
                    take = min(remaining, len(candidates))
                    picked = rng.sample(candidates, take)
                    sample.extend(picked)
                    sampled.update(picked)
                    remaining -= take
        if remaining:
            raise RuntimeError(f"matched sampling shortfall {remaining} for {(band, dg)}")
    return sample, n_exact


# ---------------------------------------------------------------- loading
def read_triples(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3:
                rows.append((parts[0], parts[1], parts[2]))
    return rows


def bfs_distances(export_dir, target, gene_pos):
    """Undirected BFS distance from target in train1.txt for export genes.
    Returns int array over export genes, -1 if unreachable, plus stats."""
    entities = [l.strip() for l in open(Path(export_dir) / "entities.txt") if l.strip()]
    eid = {e: i for i, e in enumerate(entities)}
    adj = [[] for _ in entities]
    n_edges = 0
    n_self = 0
    with open(Path(export_dir) / "train1.txt") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            a, b = parts[0], parts[2]
            n_edges += 1
            if a == b:
                n_self += 1
                continue
            ia, ib = eid.get(a), eid.get(b)
            if ia is None or ib is None:
                continue
            adj[ia].append(ib)
            adj[ib].append(ia)
    dist = np.full(len(entities), -1, dtype=int)
    start = eid[target]
    dist[start] = 0
    frontier = [start]
    while frontier:
        nxt = []
        for x in frontier:
            for y in adj[x]:
                if dist[y] < 0:
                    dist[y] = dist[x] + 1
                    nxt.append(y)
        frontier = nxt
    gene_dist = np.array([dist[eid[g]] for g in gene_pos], dtype=int)
    stats = {
        "train1_rows": n_edges,
        "train1_self_loops": n_self,
        "entities": len(entities),
        "target_in_entities": target in eid,
        "gene_distance_counts": {
            str(k): int(v) for k, v in sorted(collections.Counter(gene_dist.tolist()).items())
        },
    }
    return gene_dist, stats


def load_unit(root, unit):
    export_name = unit.replace(":", "__") + "_keep_disphe"
    export_dir = Path(root) / "exports" / export_name
    baseline_path = Path(root) / "outputs" / "baselines" / f"{export_name}.npz"
    if not baseline_path.is_file():
        shipped = (Path(__file__).resolve().parents[2] / "artifacts"
                   / "baselines" / f"{export_name}.npz")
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
    with np.load(baseline_path, allow_pickle=False) as z:
        genes = [str(g) for g in z["export_genes"]]
        degree = z["degree_export"].astype(float)
        ppr = z["ppr_export"].astype(float)
    pos = {g: i for i, g in enumerate(genes)}

    train2 = read_triples(export_dir / "train2.txt")
    valid_rows = read_triples(export_dir / "valid.txt")
    test_rows = read_triples(export_dir / "test.txt")
    test_genes = [t for s, r, t in test_rows if s == unit and r == "ASSOCIATED_WITH"]
    valid_genes = [t for s, r, t in valid_rows if s == unit and r == "ASSOCIATED_WITH"]
    train2_target_rows = sum(1 for s, r, t in train2 if s == unit)

    donor_names, excl = eligible_donor_names([s for s, r, t in train2], strip)
    donor_gene_sets = {d: set() for d in donor_names}
    n_train2_rows = 0
    n_train2_gene_not_export = 0
    n_train2_dup = 0
    for s, r, t in train2:
        n_train2_rows += 1
        if s not in donor_gene_sets:
            continue
        if t not in pos:
            n_train2_gene_not_export += 1
            continue
        if pos[t] in donor_gene_sets[s]:
            n_train2_dup += 1
        donor_gene_sets[s].add(pos[t])
    # Donors with zero export genes cannot score anything; keep them in
    # the count but they never enter the top-K with sim > 0. Drop them
    # from the arrays to avoid division by zero, and report the count.
    donor_names_all = donor_names
    donor_names = [d for d in donor_names if donor_gene_sets[d]]
    donor_arrays = [np.array(sorted(donor_gene_sets[d]), dtype=int) for d in donor_names]
    dsize = np.array([len(a) for a in donor_arrays], dtype=float)
    inv = [[] for _ in genes]
    for di, arr in enumerate(donor_arrays):
        for g in arr:
            inv[g].append(di)

    gene_dist, bfs_stats = bfs_distances(export_dir, unit, genes)
    return {
        "unit": unit,
        "export_name": export_name,
        "export_dir": str(export_dir),
        "baseline_path": str(baseline_path),
        "strip": strip,
        "genes": genes,
        "pos": pos,
        "degree": degree,
        "ppr": ppr,
        "test_idx": np.array([pos[g] for g in test_genes], dtype=int),
        "valid_idx": np.array([pos[g] for g in valid_genes], dtype=int),
        "train2_target_rows": train2_target_rows,
        "donor_names": donor_names,
        "donor_names_all_count": len(donor_names_all),
        "donor_zero_export_count": len(donor_names_all) - len(donor_names),
        "donor_arrays": donor_arrays,
        "dsize": dsize,
        "inv": inv,
        "exclusions": excl,
        "gene_dist": gene_dist,
        "bfs_stats": bfs_stats,
        "n_train2_rows": n_train2_rows,
        "n_train2_gene_not_export": n_train2_gene_not_export,
        "n_train2_dup_rows": n_train2_dup,
    }


# ---------------------------------------------------------------- summaries
def summarize_random(true_metrics, random_metrics):
    """random_metrics: list of metric dicts. Returns per-metric summary
    with mean, sd, 95th percentile (linear interpolation), true value,
    true percentile (mid-rank), and exceedance p-value."""
    out = {}
    for metric in ("mrr", "hits10", "hits100"):
        vals = np.array([m[metric] for m in random_metrics], dtype=float)
        true_v = true_metrics[metric]
        out[metric] = {
            "true": float(true_v),
            "random_mean": float(np.mean(vals)),
            "random_sd": float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0,
            "random_p95": float(np.percentile(vals, 95, method="linear")),
            "random_max": float(np.max(vals)),
            "true_percentile_midrank": float(
                100.0 * (np.sum(vals < true_v) + 0.5 * np.sum(vals == true_v)) / len(vals)
            ),
            "exceedance_p": float((1 + np.sum(vals >= true_v)) / (len(vals) + 1)),
            "n_random": int(len(vals)),
        }
    return out


# ---------------------------------------------------------------- per unit
def run_unit(task):
    root, unit, n_random, seed = task
    t_start = time.time()
    u = load_unit(root, unit)
    t_load = time.time() - t_start
    genes, pos = u["genes"], u["pos"]
    n_genes = len(genes)
    test_idx, valid_idx = u["test_idx"], u["valid_idx"]
    strip = u["strip"]

    known_mask = np.zeros(n_genes, dtype=bool)
    known_mask[valid_idx] = True
    known_mask[test_idx] = True

    # Instrument sanity: degree and PageRank grading vs known aggregates.
    degree_metrics = grade(u["degree"], test_idx, known_mask)
    ppr_metrics = grade(u["ppr"], test_idx, known_mask)

    # True-set ORACLE cells.
    true_cells, true_tops, true_inter, true_sims = oracle_cells(
        u["donor_arrays"], u["dsize"], u["inv"], test_idx, known_mask, n_genes
    )
    true_sel_key, true_sel = select_oracle_cell(true_cells)

    def donor_info(di, inter, sims):
        return {
            "donor": u["donor_names"][di],
            "intersection": int(inter[di]),
            "donor_export_size": int(u["dsize"][di]),
            "oc": float(sims["oc"][di]),
            "cos": float(sims["cos"][di]),
        }

    # ---- positive control: planted synthetic copied from eligible donor
    def pick_donor(target_size, exclude=None):
        best = None
        for di, name in enumerate(u["donor_names"]):
            if exclude is not None and di == exclude:
                continue
            cand = (abs(int(u["dsize"][di]) - target_size), name, di)
            if best is None or cand < best:
                best = cand
        return best[2]

    planted_di = pick_donor(len(test_idx))
    planted_S = u["donor_arrays"][planted_di]
    planted_known = np.zeros(n_genes, dtype=bool)
    planted_known[valid_idx] = True
    planted_known[planted_S] = True
    planted_cells, planted_tops, planted_inter, planted_sims = oracle_cells(
        u["donor_arrays"], u["dsize"], u["inv"], planted_S, planted_known, n_genes
    )
    planted_sel_key, planted_sel = select_oracle_cell(planted_cells)
    planted_top_oc = int(planted_tops["oc"][0])
    planted = {
        "source_donor": u["donor_names"][planted_di],
        "source_export_size": int(u["dsize"][planted_di]),
        "n_planted": int(len(planted_S)),
        "overlap_with_valid": int(len(set(planted_S.tolist()) & set(valid_idx.tolist()))),
        "overlap_with_test": int(len(set(planted_S.tolist()) & set(test_idx.tolist()))),
        "top_oc_donor": u["donor_names"][planted_top_oc],
        "top_oc_is_source": bool(planted_top_oc == planted_di),
        "oracle_selected_cell": planted_sel_key,
        "oracle_selected": planted_sel,
        "cells": planted_cells,
        "pass": bool(planted_top_oc == planted_di and planted_sel["mrr"] >= 0.99
                     and planted_sel["hits100"] >= 0.99),
    }

    # ---- positive control: visible disease, supervision retained
    visible_di = pick_donor(100)
    visible_S = u["donor_arrays"][visible_di]
    visible_known = np.zeros(n_genes, dtype=bool)
    visible_known[valid_idx] = True
    visible_known[visible_S] = True
    self_scores = np.zeros(n_genes)
    self_scores[visible_S] = 1.0
    visible_self = grade(self_scores, visible_S, visible_known)
    visible_cells, visible_tops, visible_inter, visible_sims = oracle_cells(
        u["donor_arrays"], u["dsize"], u["inv"], visible_S, visible_known, n_genes
    )
    visible_sel_key, visible_sel = select_oracle_cell(visible_cells)
    # Diagnostic only: oracle with self removed from the donor pool.
    keep = [di for di in range(len(u["donor_names"])) if di != visible_di]
    sub_arrays = [u["donor_arrays"][di] for di in keep]
    sub_dsize = u["dsize"][keep]
    sub_inv = [[] for _ in genes]
    for new_di, arr in enumerate(sub_arrays):
        for g in arr:
            sub_inv[g].append(new_di)
    excl_cells, _, _, _ = oracle_cells(
        sub_arrays, sub_dsize, sub_inv, visible_S, visible_known, n_genes
    )
    excl_sel_key, excl_sel = select_oracle_cell(excl_cells)
    visible = {
        "disease": u["donor_names"][visible_di],
        "export_size": int(u["dsize"][visible_di]),
        "overlap_with_valid": int(len(set(visible_S.tolist()) & set(valid_idx.tolist()))),
        "overlap_with_test": int(len(set(visible_S.tolist()) & set(test_idx.tolist()))),
        "self_score": visible_self,
        "oracle_including_self_selected_cell": visible_sel_key,
        "oracle_including_self": visible_sel,
        "top_oc_donor": u["donor_names"][int(visible_tops["oc"][0])],
        "oracle_excluding_self_selected_cell_DIAGNOSTIC": excl_sel_key,
        "oracle_excluding_self_DIAGNOSTIC": excl_sel,
        "pass": bool(visible_self["mrr"] >= 0.99 and visible_sel["mrr"] >= 0.99),
    }

    # ---- matched-random negative controls
    bands = np.array([degree_band(d) for d in u["degree"]], dtype=int)
    dgroups = np.array([dist_group(d) for d in u["gene_dist"]], dtype=int)
    need = collections.Counter(
        (int(bands[g]), int(dgroups[g])) for g in test_idx
    )
    pool_by_stratum = collections.defaultdict(list)
    for i in range(n_genes):
        if not known_mask[i]:
            pool_by_stratum[(int(bands[i]), int(dgroups[i]))].append(i)
    strata_table = [
        {
            "degree_band": b,
            "dist_group": dg,
            "need": int(c),
            "pool": int(len(pool_by_stratum.get((b, dg), []))),
        }
        for (b, dg), c in sorted(need.items())
    ]
    rng = random.Random(seed + PRIMARY_UNITS.index(unit) * 1000003)
    cell_keys = [f"{s}:{k}" for s in SIMS for k in KS]
    random_cells = {ck: [] for ck in cell_keys}
    random_selected = []
    random_selected_cell_counts = collections.Counter()
    exact_fractions = []
    random_degree_means = []
    random_dist2_fractions = []
    t_random_start = time.time()
    for rep in range(n_random):
        S_list, n_exact = sample_matched(rng, need, pool_by_stratum)
        S = np.array(sorted(S_list), dtype=int)
        assert len(S) == len(test_idx), (len(S), len(test_idx))
        exact_fractions.append(n_exact / len(S))
        random_degree_means.append(float(np.mean(u["degree"][S])))
        random_dist2_fractions.append(float(np.mean(u["gene_dist"][S] == 2)))
        rand_known = np.zeros(n_genes, dtype=bool)
        rand_known[valid_idx] = True
        rand_known[S] = True
        cells, _, _, _ = oracle_cells(
            u["donor_arrays"], u["dsize"], u["inv"], S, rand_known, n_genes
        )
        for ck in cell_keys:
            random_cells[ck].append(cells[ck])
        sel_key, sel = select_oracle_cell(cells)
        random_selected.append(sel)
        random_selected_cell_counts[sel_key] += 1
    t_random = time.time() - t_random_start

    summaries = {
        ck: summarize_random(true_cells[ck], random_cells[ck]) for ck in cell_keys
    }
    selected_summary = summarize_random(true_sel, random_selected)

    result = {
        "unit": unit,
        "name": strip.get("name"),
        "cluster": strip.get("cluster"),
        "export_name": u["export_name"],
        "input_paths": {
            "export_dir": u["export_dir"],
            "baseline_npz": u["baseline_path"],
            "train1": f"{u['export_dir']}/train1.txt",
            "train2": f"{u['export_dir']}/train2.txt",
            "valid": f"{u['export_dir']}/valid.txt",
            "test": f"{u['export_dir']}/test.txt",
            "strip_list": f"{u['export_dir']}/strip_list.json",
        },
        "n_candidates": n_genes,
        "n_known": int(known_mask.sum()),
        "n_valid": int(len(valid_idx)),
        "n_test": int(len(test_idx)),
        "train2_target_rows": int(u["train2_target_rows"]),
        "n_train2_rows": u["n_train2_rows"],
        "n_train2_gene_not_export": u["n_train2_gene_not_export"],
        "n_train2_dup_rows": u["n_train2_dup_rows"],
        "exclusions_count": int(len(u["exclusions"])),
        "exclusions_breakdown": {
            "cluster_mates_withheld": len(strip.get("cluster_mates_withheld", [])),
            "ancestors_stripped": len(strip.get("ancestors_stripped", [])),
            "siblings_stripped": len(strip.get("siblings_stripped", [])),
            "disclosed_band_retained": len(strip.get("disclosed_band", [])),
        },
        "eligible_donor_count": int(len(u["donor_names"])),
        "eligible_donor_count_before_zero_export_drop": int(u["donor_names_all_count"]),
        "donor_zero_export_count": int(u["donor_zero_export_count"]),
        "eligible_donor_in_exclusions": int(
            len(set(u["donor_names"]) & u["exclusions"])
        ),
        "target_is_eligible_donor": bool(unit in set(u["donor_names"])),
        "donor_export_size_min_median_max": [
            int(np.min(u["dsize"])), float(np.median(u["dsize"])), int(np.max(u["dsize"]))
        ],
        "bfs": u["bfs_stats"],
        "test_distance_counts": {
            str(k): int(v)
            for k, v in sorted(collections.Counter(u["gene_dist"][test_idx].tolist()).items())
        },
        "degree_sanity": degree_metrics,
        "ppr_sanity": ppr_metrics,
        "method": "ORACLE donor family as defined in controls_audit.py docstring",
        "true_oracle_cells": true_cells,
        "true_oracle_selected_cell": true_sel_key,
        "true_oracle_selected": true_sel,
        "true_top_donors_oc": [donor_info(int(di), true_inter, true_sims)
                               for di in true_tops["oc"][:5]],
        "true_top_donors_cos": [donor_info(int(di), true_inter, true_sims)
                                for di in true_tops["cos"][:5]],
        "planted_control": planted,
        "visible_control": visible,
        "random": {
            "n_random": n_random,
            "seed": seed + PRIMARY_UNITS.index(unit) * 1000003,
            "strata_table": strata_table,
            "exact_stratum_fraction_mean": float(np.mean(exact_fractions)),
            "exact_stratum_fraction_min": float(np.min(exact_fractions)),
            "test_degree_mean": float(np.mean(u["degree"][test_idx])),
            "random_degree_mean_of_means": float(np.mean(random_degree_means)),
            "test_dist2_fraction": float(np.mean(u["gene_dist"][test_idx] == 2)),
            "random_dist2_fraction_mean": float(np.mean(random_dist2_fractions)),
            "selected_cell_counts": dict(sorted(random_selected_cell_counts.items())),
            "selected_summary": selected_summary,
            "cell_summaries": summaries,
            "selected_replicates": random_selected,
            "cell_replicates_mrr_hits10_hits100": {
                ck: [[m["mrr"], m["hits10"], m["hits100"]] for m in random_cells[ck]]
                for ck in cell_keys
            },
        },
        "timing_sec": {
            "load_and_bfs": t_load,
            "random_loop": t_random,
            "random_per_replicate": t_random / max(n_random, 1),
            "unit_total": time.time() - t_start,
        },
        "notes": (
            "ORACLE: similarities and (sim,K) selection use the graded set "
            "labels. Random sets repeat the full selection. Known filter "
            "for random/planted/visible sets is valid union graded set."
        ),
    }
    return result


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", "--work", dest="root",
                    default=os.environ.get(
                        "BENCH_WORK",
                        str(Path(__file__).resolve().parents[2] / "work")),
                    help="work tree holding exports/ and outputs/baselines/")
    ap.add_argument("--n-random", type=int, default=1000)
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--seed", type=int, default=20261216)
    ap.add_argument("--units", default=",".join(PRIMARY_UNITS))
    ap.add_argument("--output", default=None,
                    help="output JSON file, or - for stdout")
    ap.add_argument("--out", default=None,
                    help="output directory (writes controls_summary.json) "
                         "or .json file; default <root>/outputs/controls")
    args = ap.parse_args()
    units = args.units.split(",")
    tasks = [(args.root, unit, args.n_random, args.seed) for unit in units]
    t0 = time.time()
    if args.workers > 1 and len(tasks) > 1:
        with mp.Pool(processes=min(args.workers, len(tasks))) as pool:
            results = pool.map(run_unit, tasks)
    else:
        results = [run_unit(t) for t in tasks]
    wall = time.time() - t0

    def macro(getter):
        return {
            metric: float(np.mean([getter(r)[metric] for r in results]))
            for metric in ("mrr", "hits10", "hits100")
        }

    aggregate = {
        "n_units": len(results),
        "degree_sanity_macro": macro(lambda r: r["degree_sanity"]),
        "ppr_sanity_macro": macro(lambda r: r["ppr_sanity"]),
        "true_oracle_selected_macro": macro(lambda r: r["true_oracle_selected"]),
        "random_selected_mean_macro": {
            metric: float(np.mean([
                r["random"]["selected_summary"][metric]["random_mean"] for r in results
            ]))
            for metric in ("mrr", "hits10", "hits100")
        },
        "random_selected_p95_macro_of_unit_p95": {
            metric: float(np.mean([
                r["random"]["selected_summary"][metric]["random_p95"] for r in results
            ]))
            for metric in ("mrr", "hits10", "hits100")
        },
        "planted_pass_all": bool(all(r["planted_control"]["pass"] for r in results)),
        "visible_pass_all": bool(all(r["visible_control"]["pass"] for r in results)),
        "known_aggregates_from_protocol": {
            "degree_mrr": 0.003737,
            "ppr_mrr": 0.006650,
            "model_mrr": 0.012229,
            "consensus_mrr": 0.012066,
        },
    }
    payload = {
        "protocol": "ceiling-audit-2026-12-16 PROTOCOL_FROZEN.md, child 4 controls",
        "oracle_family": (
            "Eligible train2 donors minus strip-list exclusions; sim in "
            "{oc=inter/min(|D|,|S|), cos=inter/sqrt(|D||S|)}; order sim "
            "desc, inter desc, |D| asc, curie asc; score=sum top-K sim * "
            "membership, K in {1,3,5,10,20,50,100,200,all}; ORACLE cell "
            "selected by max MRR on graded set (ties: Hits@100, smallest "
            "K, oc first). Full selection repeated per random set."
        ),
        "matching": (
            "Same size as test; strata degree band min(24,floor(2*log2 deg)) "
            "x BFS distance-to-target in train1 capped at 4 (unreachable "
            "=99); pool excludes known positives; fallback nearest band "
            "same distance, recorded."
        ),
        "n_random_per_unit": args.n_random,
        "seed": args.seed,
        "workers": args.workers,
        "wall_sec": wall,
        "aggregate": aggregate,
        "units": results,
    }
    text = json.dumps(payload, indent=1, sort_keys=True)
    output = args.output
    if output is None and args.out is not None:
        out_path = Path(args.out)
        output = str(out_path if out_path.suffix == ".json"
                     else out_path / "controls_summary.json")
    if output is None:
        output = str(Path(args.root) / "outputs" / "controls"
                     / "controls_summary.json")
    if output == "-":
        sys.stdout.write(text + "\n")
    else:
        Path(output).parent.mkdir(parents=True, exist_ok=True)
        Path(output).write_text(text + "\n")
        print(f"wrote {output}", file=sys.stderr)
    print(f"wall_sec={wall:.2f} units={len(results)} n_random={args.n_random}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
