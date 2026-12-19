#!/usr/bin/env python3
"""Paired multi-seed robustness follow-up for the strong-method check.

Derived from strong-method/strong_method.py (same frozen exports, same
features, same hyperparameters, same locked grading). Changes are only the
robustness design requested after the second AGY/Kimi reviews:

1. Paired RNG. Training rows are sampled with an independent random stream
   per (seed, unit, training disease). Shared training diseases therefore
   contribute byte-identical sampled positives and negatives to the primary,
   disclosed-band-removed (nodisc), no-gene-phenotype (nohp), and
   target-agnostic arms at the same seed. GBM random_state and MF SVD
   random_state equal the seed in every arm. Vote is deterministic.
   Consequence used as an instrument check: on zero-band units the primary
   and nodisc arms are the same data with the same rows and seeds, so their
   scores must be identical. The original run consumed one shared RNG
   stream through nested CV and then the primary arm before the nodisc arm,
   so zero-band units swung by sampling noise alone.
2. Multi-seed. Final deployable arm only, repeated over the seeds passed on
   the command line (5 seeds in the reported run). No nested CV and no
   pathway diagnostic are rerun; they are not part of this question.
3. No-gene-phenotype ablation (nohp). Every hp ASSOCIATED_WITH gene edge in
   train1 is removed before feature construction: the gene-by-hp matrix H
   is zero, so log_hp_count, phe_overlap_count, phe_overlap_idf,
   phe_cosine_idf, phe_max_idf_shared, phe_diffusion, and
   ppi_phe_diffusion are identically zero, and the hp-gene row count is
   subtracted from gene degree before log_degree. The disease phenotype
   profile Q (PHENOTYPE_PRESENT disease-to-hp edges, a different edge type)
   is retained unchanged, as is hp IDF, which is computed from disease
   phenotype profiles only. Vote and MF never read H in the original code:
   vote uses Q similarity and train2 supervision, MF uses Q for the ridge
   mapping and train2 supervision for the SVD. Their nohp scores are
   therefore identical to primary by construction; this script recomputes
   vote on the nohp unit data and MF on the nohp unit data for the first
   seed and asserts the identity instead of assuming it. Only the GBM (and
   hence the ensemble) can move under nohp. A nohp plus nodisc arm is also
   run so band removal is checked inside the ablation.
   Limit: this ablates direct hp-gene edges only. It does not ablate
   Gene Ontology or Reactome gene membership, protein interaction, drug,
   or supervision-count features, whose provenance could in principle carry
   related information. It also retains disease phenotype profiles, so it
   does not test whether phenotype profiles themselves are informative.
4. Target-agnostic sensitivity (ta). A GBM retrained on the same paired
   rows with only gene-only features plus log_supcount_excl (log_degree,
   log_hp_count, log_go_count, log_react_count, log_ppi_degree,
   log_chembl_count, log_supcount_excl). No query phenotype, vote, donor,
   or transfer feature enters training or scoring, so the target ranking
   cannot use target-specific information. A ta plus nohp variant removes
   the hp contribution from those gene-only features as well. A
   supervision-count-only ranking is reported as a deterministic reference.
   MF and vote have no target-agnostic form other than a constant vector,
   so no target-agnostic ensemble is defined.

Leakage rules are unchanged from strong_method.py: training diseases are
exactly the diseases with retained rows in that unit train2.txt, verified
disjoint from exclusions; valid and test labels are used only for final
grading; hyperparameters are the original fixed constants; no tuning on
valid or test. Candidate universe and grading copy the locked protocol:
disease to gene, known positives filtered, pessimistic ties.
"""

import argparse
import collections
import gc
import hashlib
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from sklearn.decomposition import TruncatedSVD
from sklearn.ensemble import HistGradientBoostingClassifier

REPO = Path(__file__).resolve().parents[2]
WORK = Path(os.environ.get("BENCH_WORK", REPO / "work")).expanduser()
if not WORK.is_absolute():
    WORK = (Path.cwd() / WORK).resolve()
ROOT = WORK
EXPORTS = WORK / "exports"
BASELINES = WORK / "outputs" / "baselines"
UNITS = [
    "mondo:0010196", "mondo:0008310", "mondo:0011913", "mondo:0012853",
    "mondo:0014157", "mondo:0957576", "mondo:0008199", "mondo:0007669",
    "mondo:0010785", "mondo:0012192", "mondo:0012522", "mondo:0100164",
    "mondo:0100165",
]
OVERLAP_MASK = 0.30
GBM_PARAMS = dict(
    loss="log_loss", max_iter=300, learning_rate=0.06, max_leaf_nodes=31,
    min_samples_leaf=40, l2_regularization=1.0, max_features=0.9,
    early_stopping=False,
)  # random_state set per seed, paired across arms
NEG_PER_POS = 5
POS_CAP = 300
MF_RANK = 64
MF_ALPHA = 1.0

FEATURE_NAMES = [
    "log_degree", "log_hp_count", "log_go_count", "log_react_count",
    "log_ppi_degree", "log_chembl_count",
    "phe_overlap_count", "phe_overlap_idf", "phe_cosine_idf",
    "phe_max_idf_shared", "phe_diffusion", "ppi_phe_diffusion",
    "phe_count_query",
    "log_supcount_excl", "vote_cosine", "vote_cosine_sq", "vote_top20",
    "donor_count_log", "max_donor_sim", "ppi_vote", "go_transfer",
    "react_transfer", "vote_per_sup", "log1p_vote_x100",
]
TA_FEATURES = [
    "log_degree", "log_hp_count", "log_go_count", "log_react_count",
    "log_ppi_degree", "log_chembl_count", "log_supcount_excl",
]
TA_IDX = [FEATURE_NAMES.index(n) for n in TA_FEATURES]
NOHHP_ZERO_FEATURES = [
    "log_hp_count", "phe_overlap_count", "phe_overlap_idf",
    "phe_cosine_idf", "phe_max_idf_shared", "phe_diffusion",
    "ppi_phe_diffusion",
]


def log(*a):
    print(*a, file=sys.stderr, flush=True)


# ---------------------------------------------------------------- grading
def grade(scores, gene_index, known, test):
    """Locked grading: pessimistic ties, known-positive filtering."""
    scores = np.asarray(scores, dtype=float)
    nonknown = np.sort(np.array(
        [scores[i] for g, i in gene_index.items() if g not in known]))
    ranks = []
    for g in test:
        s = scores[gene_index[g]]
        count_ge = len(nonknown) - int(np.searchsorted(nonknown, s, side="left"))
        ranks.append(1 + count_ge)
    ranks = np.asarray(ranks, dtype=float)
    return {
        "mrr": float(np.mean(1.0 / ranks)),
        "hits10": float(np.mean(ranks <= 10)),
        "hits100": float(np.mean(ranks <= 100)),
        "mean_rank": float(np.mean(ranks)),
        "n_test": int(len(test)),
    }


def percentile_ranks(values):
    values = np.asarray(values, dtype=float)
    order = np.argsort(values, kind="mergesort")
    ranks = np.empty(len(values), dtype=float)
    sv = values[order]
    start = 0
    while start < len(values):
        end = start + 1
        while end < len(values) and sv[end] == sv[start]:
            end += 1
        ranks[order[start:end]] = (start + 1 + end) / 2.0
        start = end
    if len(values) == 1:
        return np.ones(1)
    return (ranks - 1.0) / (len(values) - 1.0)


def disease_rng(seed, unit, disease):
    key = f"strong-robustness-v1|{seed}|{unit}|{disease}".encode()
    return np.random.default_rng(
        int.from_bytes(hashlib.sha256(key).digest()[:8], "little"))


def selftest():
    gi = {"a": 0, "b": 1, "c": 2, "d": 3}
    r = grade(np.array([1.0, 99.0, 0.5, 2.0]), gi, {"b"}, ["a", "c"])
    assert abs(r["mrr"] - (1 / 3 + 1 / 4) / 2) < 1e-12, r
    assert r["hits10"] == 1.0 and abs(r["mean_rank"] - 3.5) < 1e-12, r
    r2 = grade(np.ones(4), gi, set(), ["a"])
    assert r2["mean_rank"] == 5.0 and abs(r2["mrr"] - 0.2) < 1e-12, r2
    p = percentile_ranks(np.array([10.0, 10.0, 30.0]))
    assert np.allclose(p, [0.25, 0.25, 1.0]), p
    # paired stream: same (seed, unit, disease) gives the same draws in any
    # arm or process; a different seed gives a different stream
    a = disease_rng(7, "mondo:0000001", "mondo:0000002").integers(0, 10**6, 8)
    b = disease_rng(7, "mondo:0000001", "mondo:0000002").integers(0, 10**6, 8)
    c = disease_rng(8, "mondo:0000001", "mondo:0000002").integers(0, 10**6, 8)
    assert np.array_equal(a, b) and not np.array_equal(a, c)
    log("selftest OK: grading, pessimistic ties, percentile ranks, paired RNG")
    return {"selftest": "passed"}


# ---------------------------------------------------------------- loading
class Background:
    """train1.txt parsed once (identical across exports)."""

    def __init__(self, path):
        t0 = time.time()
        self.hp_genes = collections.defaultdict(set)
        self.go_genes = collections.defaultdict(set)
        self.react_genes = collections.defaultdict(set)
        self.ppi = collections.defaultdict(set)
        self.chembl_gene_count = collections.Counter()
        self.disease_phe = collections.defaultdict(set)
        self.parents = collections.defaultdict(set)
        self.gene_degree = collections.Counter()
        self.edges_touching = collections.defaultdict(list)
        self.hp_gene_row_count = collections.Counter()  # rows per gene
        self.hp_gene_rows = 0
        self.n_edges = 0
        self.disease_gene_assoc_in_train1 = 0
        with open(path) as fh:
            for line in fh:
                a, r, b = line.rstrip("\n").split("\t")
                self.n_edges += 1
                if r == "ASSOCIATED_WITH" and b.startswith("ensembl:"):
                    if a.startswith("hp:"):
                        self.hp_genes[a].add(b)
                        self.hp_gene_row_count[b] += 1
                        self.hp_gene_rows += 1
                    else:
                        self.disease_gene_assoc_in_train1 += 1
                elif r == "INTERACTS_WITH" and b.startswith("ensembl:"):
                    if a.startswith("go:"):
                        self.go_genes[a].add(b)
                    elif a.startswith("reactome:"):
                        self.react_genes[a].add(b)
                    elif a.startswith("ensembl:"):
                        if a != b:
                            self.ppi[a].add(b)
                            self.ppi[b].add(a)
                elif r == "PHENOTYPE_PRESENT":
                    self.disease_phe[a].add(b)
                elif r == "PARENT":
                    self.parents[a].add(b)
                elif a.startswith("chembl:") and b.startswith("ensembl:"):
                    self.chembl_gene_count[b] += 1
                for node in (a, b):
                    if node.startswith("ensembl:"):
                        self.gene_degree[node] += 1
                if not a.startswith("ensembl:") and b.startswith("ensembl:"):
                    self.edges_touching[a].append(b)
                if not b.startswith("ensembl:") and a.startswith("ensembl:"):
                    self.edges_touching[b].append(a)
        self.hp_gene_distinct_pairs = sum(len(v) for v in self.hp_genes.values())
        self.load_sec = time.time() - t0
        log(f"background: {self.n_edges} edges, hp={len(self.hp_genes)} "
            f"hp-gene rows={self.hp_gene_rows} distinct pairs="
            f"{self.hp_gene_distinct_pairs} go={len(self.go_genes)} "
            f"react={len(self.react_genes)} phe_diseases={len(self.disease_phe)} "
            f"disease-gene ASSOC in train1={self.disease_gene_assoc_in_train1} "
            f"({self.load_sec:.1f}s)")

    def ancestors(self, node):
        seen, stack = set(), list(self.parents.get(node, ()))
        while stack:
            x = stack.pop()
            if x in seen:
                continue
            seen.add(x)
            stack.extend(self.parents.get(x, ()))
        return seen


def read_pairs(path):
    out = []
    with open(path) as fh:
        for line in fh:
            a, r, b = line.rstrip("\n").split("\t")
            out.append((a, r, b))
    return out


# ---------------------------------------------------------------- features
class UnitData:
    def __init__(self, bg, unit, drop_disclosed=False, no_gene_hp=False,
                 prune_excluded=True):
        self.unit = unit
        self.drop_disclosed = drop_disclosed
        self.no_gene_hp = no_gene_hp
        # prune_excluded=True is the published construction: background
        # feature construction drops nodes in the exclusion list (cluster
        # mates, stripped ancestors, stripped siblings) from term matrices,
        # gene-degree subtraction, and phenotype IDF counts. The rev71
        # unpruned arm sets it False so feature construction reads the
        # exact same background graph as BioPathNet/PageRank; supervision
        # (train2 eligible diseases), candidate universe, and grading are
        # unchanged either way.
        self.prune_excluded = prune_excluded
        en = unit.replace(":", "__") + "_keep_disphe"
        self.export_name = en
        d = EXPORTS / en
        self.strip = json.loads((d / "strip_list.json").read_text())
        self.name = self.strip["name"]
        self.cluster = self.strip["cluster"]
        excl = set(self.strip["cluster_mates_withheld"])
        excl |= {x["curie"] for x in self.strip["ancestors_stripped"]}
        excl |= {x["curie"] for x in self.strip["siblings_stripped"]}
        self.exclusions = excl
        self.disclosed = {x["curie"] for x in self.strip["disclosed_band"]}
        self.drop_nodes = set(excl) if prune_excluded else set()
        if drop_disclosed:
            self.drop_nodes |= self.disclosed
        self.drop_nodes.discard(unit)

        with np.load(BASELINES / f"{en}.npz", allow_pickle=False) as z:
            genes = [str(g) for g in z["export_genes"]]
            degree = z["degree_export"].astype(float)
            ppr = z["ppr_export"].astype(float)
        # Canonical candidate order: the released baseline order. Rebuilt
        # exports can order genes differently (row-order drift), and GBM
        # training-row sampling indexes genes, so sampling must use the
        # original order to reproduce the paper numbers. Degree/PageRank
        # values are the regenerated ones, remapped by gene ID.
        artifact = REPO / "artifacts" / "baselines" / f"{en}.npz"
        if artifact.is_file():
            with np.load(artifact, allow_pickle=False) as z:
                canonical = [str(g) for g in z["export_genes"]]
            if set(canonical) == set(genes):
                pos = {g: i for i, g in enumerate(genes)}
                order = [pos[g] for g in canonical]
                genes = canonical
                degree = degree[order]
                ppr = ppr[order]
        self.genes = genes
        self.degree_saved = degree
        self.ppr_saved = ppr
        self.gene_index = {g: i for i, g in enumerate(self.genes)}
        self.n_genes = len(self.genes)

        train2 = collections.defaultdict(set)
        for a, r, b in read_pairs(d / "train2.txt"):
            if r == "ASSOCIATED_WITH":
                train2[a].add(b)
        self.target_train2_rows = len(train2.get(unit, ()))
        eligible = sorted(train2.keys())
        assert unit not in train2 or self.target_train2_rows == 0
        assert not (set(eligible) & excl), "eligible donor in exclusion list"
        if drop_disclosed:
            eligible = [x for x in eligible if x not in self.disclosed]
        self.diseases = eligible
        self.disease_index = {x: i for i, x in enumerate(eligible)}
        self.pos_sets = [train2[x] for x in eligible]
        self.pos_idx = [np.array(sorted(self.gene_index[g] for g in s
                                         if g in self.gene_index), dtype=int)
                        for s in self.pos_sets]

        self.known = set()
        for fn in ("train2.txt", "valid.txt", "test.txt"):
            for a, r, b in read_pairs(d / fn):
                if a == unit and r == "ASSOCIATED_WITH" and b.startswith("ensembl:"):
                    self.known.add(b)
        self.test = [b for a, r, b in read_pairs(d / "test.txt")
                     if a == unit and r == "ASSOCIATED_WITH"]
        self.valid = [b for a, r, b in read_pairs(d / "valid.txt")
                      if a == unit and r == "ASSOCIATED_WITH"]

        self._build_matrices(bg)

    def _term_matrix(self, term_genes):
        terms = sorted(t for t in term_genes if t not in self.drop_nodes)
        t_idx = {t: i for i, t in enumerate(terms)}
        rows, cols = [], []
        for t in terms:
            j = t_idx[t]
            for g in term_genes[t]:
                i = self.gene_index.get(g)
                if i is not None:
                    rows.append(i)
                    cols.append(j)
        mat = sp.csr_matrix((np.ones(len(rows), dtype=np.float32),
                             (rows, cols)), shape=(self.n_genes, len(terms)))
        mat.data[:] = 1.0
        return terms, mat

    def _build_matrices(self, bg):
        phe_vocab = set()
        for phes in bg.disease_phe.values():
            phe_vocab |= phes
        if self.no_gene_hp:
            # Ablation: every hp-gene edge removed. Vocabulary retained so
            # Q and hp IDF keep their original shape and values.
            hp_all = {t: set() for t in set(bg.hp_genes) | phe_vocab}
        else:
            hp_all = {t: bg.hp_genes.get(t, set())
                      for t in set(bg.hp_genes) | phe_vocab}
        self.hp_terms, self.H = self._term_matrix(hp_all)
        self.go_terms, self.GO = self._term_matrix(bg.go_genes)
        self.react_terms, self.REACT = self._term_matrix(bg.react_genes)
        hp_idx = {t: i for i, t in enumerate(self.hp_terms)}
        self.hp_idx = hp_idx

        rows, cols = [], []
        for g, nbrs in bg.ppi.items():
            i = self.gene_index.get(g)
            if i is None:
                continue
            for h in nbrs:
                j = self.gene_index.get(h)
                if j is not None:
                    rows.append(i)
                    cols.append(j)
        P = sp.csr_matrix((np.ones(len(rows), dtype=np.float32), (rows, cols)),
                          shape=(self.n_genes, self.n_genes))
        P.data[:] = 1.0
        self.ppi_degree = np.asarray(P.sum(axis=1)).ravel()
        dinv = 1.0 / np.sqrt(np.maximum(self.ppi_degree, 1.0))
        self.P_norm = sp.diags(dinv.astype(np.float32)) @ P @ sp.diags(dinv.astype(np.float32))
        self.P_norm = self.P_norm.tocsr()

        deg = np.array([bg.gene_degree.get(g, 0) for g in self.genes], dtype=float)
        for node in self.drop_nodes:
            for g in bg.edges_touching.get(node, ()):
                i = self.gene_index.get(g)
                if i is not None:
                    deg[i] -= 1.0
        self.hp_edges_per_gene = np.array(
            [bg.hp_gene_row_count.get(g, 0) for g in self.genes], dtype=float)
        if self.no_gene_hp:
            deg = deg - self.hp_edges_per_gene
            assert np.all(deg >= 0), "degree negative after hp ablation"
        self.gene_degree = deg
        self.chembl_count = np.array(
            [bg.chembl_gene_count.get(g, 0) for g in self.genes], dtype=float)

        queries = self.diseases + [self.unit]
        self.queries = queries
        rows, cols = [], []
        for qi, dis in enumerate(queries):
            for h in bg.disease_phe.get(dis, ()):
                j = hp_idx.get(h)
                if j is not None:
                    rows.append(qi)
                    cols.append(j)
        Q = sp.csr_matrix((np.ones(len(rows), dtype=np.float32), (rows, cols)),
                          shape=(len(queries), len(self.hp_terms)))
        Q.data[:] = 1.0
        self.Q = Q
        self.phe_count = np.asarray(Q.sum(axis=1)).ravel()

        df = collections.Counter()
        n_bg = 0
        for dis, phes in bg.disease_phe.items():
            if dis in self.drop_nodes:
                continue
            n_bg += 1
            for h in phes:
                if h in hp_idx:
                    df[h] += 1
        self.hp_idf_n_bg = n_bg
        self.hp_idf = np.array(
            [math.log((n_bg + 1.0) / (df.get(t, 0) + 1.0)) + 1.0
             for t in self.hp_terms], dtype=np.float32)

        rows, cols = [], []
        for di, idx in enumerate(self.pos_idx):
            rows.extend([di] * len(idx))
            cols.extend(idx.tolist())
        Y = sp.csr_matrix((np.ones(len(rows), dtype=np.float32), (rows, cols)),
                          shape=(len(self.diseases), self.n_genes))
        Y.data[:] = 1.0
        self.Y = Y
        self.supcount = np.asarray(Y.sum(axis=0)).ravel()
        self.disease_size = np.asarray(Y.sum(axis=1)).ravel()

        nd = len(self.diseases)
        inter = (Y @ Y.T).toarray().astype(float)
        sizes = self.disease_size
        denom = np.minimum(sizes[:, None], sizes[None, :])
        overlap = np.where(denom > 0, inter / np.maximum(denom, 1), 0.0)
        mask = overlap > OVERLAP_MASK
        for i, dis in enumerate(self.diseases):
            for a in bg.ancestors(dis):
                j = self.disease_index.get(a)
                if j is not None:
                    mask[i, j] = True
                    mask[j, i] = True
        np.fill_diagonal(mask, True)
        self.donor_mask = mask
        self.n_masked_pairs = int(mask.sum() - nd)

        Qidf = Q.multiply(self.hp_idf[None, :]).tocsr()
        qnorm = np.sqrt(np.asarray(Qidf.multiply(Qidf).sum(axis=1)).ravel())
        qnorm[qnorm == 0] = 1.0
        Qn = sp.diags((1.0 / qnorm).astype(np.float32)) @ Qidf
        self.Qn = Qn.tocsr()
        sim = (Qn @ Qn[:nd].T).toarray().astype(np.float32)
        self.sim_cosine_raw = sim
        inter_phe = (Q @ Q[:nd].T).toarray().astype(float)
        union = self.phe_count[:, None] + self.phe_count[None, :nd] - inter_phe
        self.sim_jaccard_raw = np.where(union > 0, inter_phe / np.maximum(union, 1),
                                        0.0).astype(np.float32)

    def static_features(self):
        nq = len(self.queries)
        hp_count = np.asarray(self.H.sum(axis=1)).ravel()
        go_count = np.asarray(self.GO.sum(axis=1)).ravel()
        react_count = np.asarray(self.REACT.sum(axis=1)).ravel()
        feats = {}
        feats["log_degree"] = np.log1p(np.maximum(self.gene_degree, 0))[None, :]
        feats["log_hp_count"] = np.log1p(hp_count)[None, :]
        feats["log_go_count"] = np.log1p(go_count)[None, :]
        feats["log_react_count"] = np.log1p(react_count)[None, :]
        feats["log_ppi_degree"] = np.log1p(self.ppi_degree)[None, :]
        feats["log_chembl_count"] = np.log1p(self.chembl_count)[None, :]

        overlap = (self.Q @ self.H.T).toarray().astype(np.float32)
        Qidf = self.Q.multiply(self.hp_idf[None, :]).tocsr()
        overlap_idf = (Qidf @ self.H.T).toarray().astype(np.float32)
        gene_hp_idf_norm = np.sqrt(np.asarray(
            self.H.multiply(self.hp_idf[None, :] ** 2).sum(axis=1)).ravel())
        q_idf_norm = np.sqrt(np.asarray(
            Qidf.multiply(Qidf).sum(axis=1)).ravel())
        denom = np.outer(np.maximum(q_idf_norm, 1e-9),
                         np.maximum(gene_hp_idf_norm, 1e-9))
        feats["phe_overlap_count"] = overlap
        feats["phe_overlap_idf"] = overlap_idf
        feats["phe_cosine_idf"] = (overlap_idf / denom).astype(np.float32)

        max_idf = np.zeros((nq, self.n_genes), dtype=np.float32)
        Hcsc = self.H.tocsc()
        for qi in range(nq):
            for j in self.Q.indices[self.Q.indptr[qi]:self.Q.indptr[qi + 1]]:
                genes_j = Hcsc.indices[Hcsc.indptr[j]:Hcsc.indptr[j + 1]]
                if len(genes_j):
                    np.maximum.at(max_idf[qi], genes_j, self.hp_idf[j])
        feats["phe_max_idf_shared"] = max_idf

        hp_gene_count = np.asarray(self.H.sum(axis=0)).ravel()
        w = self.hp_idf / np.sqrt(np.maximum(hp_gene_count, 1.0))
        diffusion = (self.Q.multiply(w[None, :]).tocsr() @ self.H.T).toarray()
        feats["phe_diffusion"] = diffusion.astype(np.float32)
        feats["ppi_phe_diffusion"] = (
            diffusion.astype(np.float32) @ self.P_norm.T).astype(np.float32)
        feats["phe_count_query"] = np.repeat(
            self.phe_count[:, None].astype(np.float32), self.n_genes, axis=1)
        return {k: np.asarray(v, dtype=np.float32) for k, v in feats.items()}

    def donor_features(self, donor_allowed):
        nd = len(self.diseases)
        sim = self.sim_cosine_raw.copy()
        sim_j = self.sim_jaccard_raw.copy()
        sim[:, ~donor_allowed] = 0.0
        sim_j[:, ~donor_allowed] = 0.0
        sim[:nd][self.donor_mask] = 0.0
        sim_j[:nd][self.donor_mask] = 0.0

        Ynorm = self.Y.multiply(
            (1.0 / np.sqrt(np.maximum(self.disease_size, 1.0)))[:, None]).tocsr()
        vote = (sim @ Ynorm).astype(np.float32)
        vote_sq = ((sim ** 2) @ Ynorm).astype(np.float32)
        vote_jaccard = (sim_j @ Ynorm).astype(np.float32)

        sim_top = sim.copy()
        if sim.shape[1] > 20:
            thresh = np.partition(sim, -20, axis=1)[:, -20:-19]
            sim_top = np.where(sim >= thresh, sim, 0.0).astype(np.float32)
        vote_top20 = (sim_top @ Ynorm).astype(np.float32)

        donor_count = ((sim > 0).astype(np.float32) @ self.Y).astype(np.float32)

        max_sim = np.zeros_like(vote)
        Ycsr = self.Y.tocsr()
        for dj in range(nd):
            if not donor_allowed[dj]:
                continue
            genes_j = Ycsr.indices[Ycsr.indptr[dj]:Ycsr.indptr[dj + 1]]
            if len(genes_j) == 0:
                continue
            col = sim[:, dj][:, None]
            cur = max_sim[:, genes_j]
            np.maximum(cur, col, out=cur)
            max_sim[:, genes_j] = cur

        pool_sup = np.asarray(self.Y[donor_allowed].sum(axis=0)).ravel() \
            if donor_allowed.any() else np.zeros(self.n_genes)
        sup_excl = np.repeat(pool_sup[None, :], len(self.queries), axis=0)
        masked_pool = self.donor_mask.copy()
        masked_pool[:, ~donor_allowed] = False
        sup_excl[:nd] -= (masked_pool.astype(np.float32) @ self.Y).astype(float)
        sup_excl = np.maximum(sup_excl, 0.0)

        ppi_vote = (vote @ self.P_norm.T).astype(np.float32)

        def transfer(mat):
            gene_term_count = np.asarray(mat.sum(axis=1)).ravel()
            term_gene_count = np.asarray(mat.sum(axis=0)).ravel()
            v = vote / np.sqrt(np.maximum(gene_term_count, 1.0))[None, :]
            prof = v @ mat
            prof = prof / np.sqrt(np.maximum(term_gene_count, 1.0))[None, :]
            return ((prof @ mat.T) /
                    np.sqrt(np.maximum(gene_term_count, 1.0))[None, :]).astype(np.float32)

        feats = {
            "log_supcount_excl": np.log1p(sup_excl).astype(np.float32),
            "vote_cosine": vote,
            "vote_cosine_sq": vote_sq,
            "vote_top20": vote_top20,
            "donor_count_log": np.log1p(donor_count),
            "max_donor_sim": max_sim,
            "ppi_vote": ppi_vote,
            "go_transfer": transfer(self.GO),
            "react_transfer": transfer(self.REACT),
            "vote_per_sup": (vote / (1.0 + sup_excl)).astype(np.float32),
            "log1p_vote_x100": np.log1p(vote * 100.0).astype(np.float32),
        }
        return feats, vote, vote_jaccard

    def feature_stack(self, static, donor_feats):
        nq = len(self.queries)
        out = []
        for name in FEATURE_NAMES:
            if name in static:
                a = static[name]
                if a.shape[0] == 1:
                    a = np.repeat(a, nq, axis=0)
                out.append(a)
            else:
                out.append(donor_feats[name])
        return out


# ---------------------------------------------------------------- models
def sample_training_rows_paired(ud, seed):
    """All eligible diseases. Per-disease RNG stream keyed by
    (seed, unit, disease), so shared diseases give identical rows in every
    arm. Returns q, g, y, and {disease: sha256 of sampled pos+neg tuples}."""
    q_idx, g_idx, y = [], [], []
    row_hashes = {}
    for qi, disease in enumerate(ud.diseases):
        pos_all = ud.pos_idx[qi]
        if len(pos_all) == 0:
            continue
        rng = disease_rng(seed, ud.unit, disease)
        pos = pos_all
        if len(pos) > POS_CAP:
            pos = rng.choice(pos, size=POS_CAP, replace=False)
        pos_set = set(pos_all.tolist())
        n_neg = NEG_PER_POS * len(pos)
        neg = []
        while len(neg) < n_neg:
            cand = rng.integers(0, ud.n_genes, size=2 * (n_neg - len(neg)))
            neg.extend(c for c in cand.tolist() if c not in pos_set)
        neg = np.array(neg[:n_neg], dtype=int)
        h = hashlib.sha256()
        h.update(np.asarray(pos, dtype=np.int64).tobytes())
        h.update(np.asarray(neg, dtype=np.int64).tobytes())
        row_hashes[disease] = h.hexdigest()
        q_idx.extend([qi] * (len(pos) + len(neg)))
        g_idx.extend(pos.tolist() + neg.tolist())
        y.extend([1] * len(pos) + [0] * len(neg))
    return (np.array(q_idx), np.array(g_idx), np.array(y, dtype=float),
            row_hashes)


def gather(stack, q_idx, g_idx, feature_idx=None):
    idx = feature_idx if feature_idx is not None else range(len(stack))
    return np.column_stack([stack[i][q_idx, g_idx] for i in idx]).astype(np.float32)


def fit_predict_gbm(stack, ud, seed, feature_idx=None):
    q, g, y, row_hashes = sample_training_rows_paired(ud, seed)
    X = gather(stack, q, g, feature_idx)
    clf = HistGradientBoostingClassifier(random_state=seed, **GBM_PARAMS)
    clf.fit(X, y)
    tqi = len(ud.diseases)
    idx = feature_idx if feature_idx is not None else range(len(stack))
    Xt = np.column_stack([stack[i][tqi] for i in idx]).astype(np.float32)
    return clf.predict_proba(Xt)[:, 1], len(y), int(y.sum()), row_hashes


def mf_scores_target(ud, seed):
    """Phenotype-mapped MF, all eligible diseases, target scored from its
    phenotype profile only. Same construction as strong_method.py."""
    train_rows = [r for r in range(len(ud.diseases)) if ud.disease_size[r] > 0]
    Y = ud.Y[train_rows].astype(np.float64)
    sup = np.asarray(Y.sum(axis=0)).ravel()
    idf = np.log((len(train_rows) + 1.0) / (sup + 1.0)) + 1.0
    Yn = Y.multiply((1.0 / np.sqrt(np.maximum(ud.disease_size[train_rows], 1.0)))[:, None])
    Yn = Yn.multiply(idf[None, :]).tocsr()
    k = min(MF_RANK, min(Yn.shape) - 1)
    svd = TruncatedSVD(n_components=k, random_state=seed)
    disease_factors = svd.fit_transform(Yn)
    gene_factors = svd.components_.T
    phe_rows = [i for i, r in enumerate(train_rows) if ud.phe_count[r] > 0]
    Xtr = ud.Qn[[train_rows[i] for i in phe_rows]]
    Ftr = disease_factors[phe_rows]
    K = (Xtr @ Xtr.T).toarray()
    coef = np.linalg.solve(K + MF_ALPHA * np.eye(len(phe_rows)), Ftr)
    tqi = len(ud.diseases)
    if ud.phe_count[tqi] == 0:
        return np.zeros(ud.n_genes)
    f_hat = (ud.Qn[tqi] @ Xtr.T).toarray().ravel() @ coef
    return f_hat @ gene_factors.T


# ---------------------------------------------------------------- per unit
ARMS = [
    # name, drop_disclosed, no_gene_hp, suffix, extra target-agnostic fit
    ("primary", False, False, "", "gbm_ta"),
    ("nodisc", True, False, "_nodisc", None),
    ("nohp", False, True, "_nohp", "gbm_ta_nohp"),
    ("nohp_nodisc", True, True, "_nohp_nodisc", None),
]


def run_unit(bg, unit, seeds):
    t_unit = time.time()
    timings = {}
    scores = {seed: {} for seed in seeds}       # seed -> method -> array
    row_hashes = {seed: {} for seed in seeds}   # seed -> arm -> {disease: hash}
    arm_info = {}
    checks = {}
    meta = None
    gene_index = known = test = None

    for arm_name, drop_disc, no_hp, suffix, ta_name in ARMS:
        t0 = time.time()
        ud = UnitData(bg, unit, drop_disclosed=drop_disc, no_gene_hp=no_hp)
        nd = len(ud.diseases)
        tqi = nd
        static = ud.static_features()
        donor_feats, vote, vote_j = ud.donor_features(np.ones(nd, dtype=bool))
        stack = ud.feature_stack(static, donor_feats)
        build_sec = time.time() - t0
        timings[f"{arm_name}_build_sec"] = build_sec

        if meta is None:
            meta = {
                "unit": unit, "name": ud.name, "cluster": ud.cluster,
                "export_dir": ud.export_name, "n_candidates": ud.n_genes,
                "n_known": len(ud.known), "n_test": len(ud.test),
                "n_valid": len(ud.valid),
                "target_train2_rows": ud.target_train2_rows,
                "exclusions_count": len(ud.exclusions),
                "n_disclosed_band": len(ud.disclosed),
                "eligible_donor_count": nd,
                "target_phenotype_count": int(ud.phe_count[tqi]),
                "hp_edges_per_gene_mean": float(ud.hp_edges_per_gene.mean()),
                "hp_edges_per_gene_max": float(ud.hp_edges_per_gene.max()),
                "frac_genes_with_hp_edge": float(np.mean(ud.hp_edges_per_gene > 0)),
                "H_nnz_primary": int(ud.H.nnz),
                "Q_nnz_primary": int(ud.Q.nnz),
                "input_paths": {
                    "export": str(EXPORTS / ud.export_name),
                    "baseline_npz": str(BASELINES / f"{ud.export_name}.npz"),
                },
            }
            gene_index, known, test = ud.gene_index, ud.known, ud.test
            deterministic = {
                "degree_recomputed": ud.degree_saved,
                "ppr_recomputed": ud.ppr_saved,
                "consensus_recomputed": (
                    percentile_ranks(ud.degree_saved) +
                    percentile_ranks(ud.ppr_saved)) / 2.0,
                "supcount_only": ud.supcount.astype(float),
            }
            checks["deterministic_methods"] = {
                m: grade(s, gene_index, known, test)
                for m, s in deterministic.items()}
        arm_info[arm_name] = {
            "n_training_diseases": nd,
            "n_donors_with_phenotype": int(np.sum(ud.phe_count[:nd] > 0)),
            "H_nnz": int(ud.H.nnz), "Q_nnz": int(ud.Q.nnz),
            "target_phenotype_count": int(ud.phe_count[tqi]),
        }
        if arm_name == "nodisc":
            meta["eligible_donor_count_nodisc"] = nd
            checks["supcount_only_nodisc"] = grade(
                ud.supcount.astype(float), gene_index, known, test)
        if no_hp:
            zero_max = {n: float(np.max(np.abs(static[n])))
                        for n in NOHHP_ZERO_FEATURES}
            checks[f"{arm_name}_zero_feature_max_abs"] = zero_max
            assert all(v == 0.0 for v in zero_max.values()), zero_max
            assert ud.H.nnz == 0
            assert int(ud.Q.nnz) == meta["Q_nnz_primary"] or drop_disc
            if arm_name == "nohp":
                # vote recomputed on nohp data must equal primary vote:
                # vote reads Q and train2 only, never H.
                dv = float(np.max(np.abs(
                    vote[tqi] - scores[seeds[0]]["vote_cosine"])))
                checks["vote_nohp_vs_primary_max_abs_diff"] = dv
                assert dv == 0.0, dv

        for seed in seeds:
            t_seed = time.time()
            gbm, n_rows, n_pos, hashes = fit_predict_gbm(stack, ud, seed)
            timings[f"{arm_name}_seed{seed}_gbm_sec"] = time.time() - t_seed
            row_hashes[seed][arm_name] = hashes
            t_mf = time.time()
            mf = mf_scores_target(ud, seed)
            timings[f"{arm_name}_seed{seed}_mf_sec"] = time.time() - t_mf
            if arm_name == "nohp" and seed == seeds[0]:
                dv = float(np.max(np.abs(mf - scores[seed]["mf_pheno"])))
                checks["mf_nohp_vs_primary_max_abs_diff_first_seed"] = dv
                assert dv == 0.0, dv
            scores[seed][f"gbm{suffix}"] = gbm
            scores[seed][f"mf_pheno{suffix}"] = mf
            scores[seed][f"vote_cosine{suffix}"] = vote[tqi]
            scores[seed][f"vote_jaccard{suffix}"] = vote_j[tqi]
            scores[seed][f"ensemble{suffix}"] = (
                percentile_ranks(gbm) + percentile_ranks(mf) +
                percentile_ranks(vote[tqi])) / 3.0
            if ta_name is not None:
                t_ta = time.time()
                ta, ta_rows, ta_pos, ta_hashes = fit_predict_gbm(
                    stack, ud, seed, feature_idx=TA_IDX)
                timings[f"{arm_name}_seed{seed}_ta_sec"] = time.time() - t_ta
                assert ta_hashes == hashes, "ta rows differ from arm rows"
                scores[seed][ta_name] = ta
                arm_info[arm_name].setdefault("ta_train_rows", ta_rows)
            arm_info[arm_name].setdefault("gbm_train_rows_by_seed", {})[str(seed)] = n_rows
            arm_info[arm_name].setdefault("gbm_train_pos_by_seed", {})[str(seed)] = n_pos
            timings[f"{arm_name}_seed{seed}_sec"] = time.time() - t_seed
        log(f"{unit} arm {arm_name}: eligible={nd} build={build_sec:.1f}s "
            f"ensemble_mrr_by_seed=" + ",".join(
                f"{grade(scores[s][f'ensemble{suffix}'], gene_index, known, test)['mrr']:.5f}"
                for s in seeds))
        del ud, static, donor_feats, stack, vote, vote_j
        gc.collect()

    # Paired-row verification: shared diseases identical hashes across arms.
    paired = {}
    for seed in seeds:
        base = row_hashes[seed]["primary"]
        for arm_name in ("nodisc", "nohp", "nohp_nodisc"):
            other = row_hashes[seed][arm_name]
            shared = set(base) & set(other)
            mism = sum(1 for d in shared if base[d] != other[d])
            paired[f"seed{seed}_{arm_name}"] = {
                "n_shared_diseases": len(shared), "n_hash_mismatch": mism}
            assert mism == 0, (seed, arm_name, mism)
    checks["paired_row_hashes"] = paired

    # Zero-band instrument check: primary and nodisc are the same arm.
    if meta["n_disclosed_band"] == 0:
        zb = {}
        for seed in seeds:
            for m in ("gbm", "mf_pheno", "vote_cosine", "ensemble"):
                dv = float(np.max(np.abs(
                    scores[seed][m] - scores[seed][f"{m}_nodisc"])))
                zb[f"seed{seed}_{m}"] = dv
                assert dv == 0.0, (unit, seed, m, dv)
        checks["zero_band_primary_vs_nodisc_max_abs_diff"] = zb

    methods_by_seed = {}
    for seed in seeds:
        methods_by_seed[str(seed)] = {
            m: grade(s, gene_index, known, test)
            for m, s in scores[seed].items()}
    timings["unit_total_sec"] = time.time() - t_unit
    meta.update({
        "methods_by_seed": methods_by_seed,
        "arm_info": arm_info,
        "checks": checks,
        "timings": timings,
        "notes": ("Paired multi-seed final-arm robustness. valid/test used "
                  "only for grading. No nested CV, no diagnostic, no tuning."),
    })
    return meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--units", nargs="*", default=UNITS)
    ap.add_argument("--seeds", nargs="*", type=int,
                    default=[20261216, 20261217, 20261218, 20261219, 20261220])
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--stream", action="store_true",
                    help="print config line, then one JSON line per completed unit, flushed")
    ap.add_argument("--out", "--output", dest="out", default=None,
                    help="output JSON (default $BENCH_WORK/outputs/ensemble_results.json; '-' for stdout)")
    args = ap.parse_args()
    if args.selftest:
        print(json.dumps(selftest()))
        return
    t0 = time.time()
    bg = Background(EXPORTS / "mondo__0010196_keep_disphe" / "train1.txt")
    assert bg.disease_gene_assoc_in_train1 == 0, \
        "train1 contains disease-gene supervision; stop and report"
    config = {
            "seeds": args.seeds,
            "gbm_params": GBM_PARAMS,
            "gbm_random_state": "seed, paired across arms",
            "mf_svd_random_state": "seed, paired across arms",
            "training_row_rng": ("per (seed, unit, training disease) sha256 "
                                 "stream; shared diseases identical rows "
                                 "across arms"),
            "neg_per_pos": NEG_PER_POS, "pos_cap_per_disease": POS_CAP,
            "mf_rank": MF_RANK, "mf_alpha": MF_ALPHA,
            "overlap_mask_threshold": OVERLAP_MASK,
            "feature_names": FEATURE_NAMES,
            "target_agnostic_features": TA_FEATURES,
            "nohp_zero_features": NOHHP_ZERO_FEATURES,
            "arms": [a[0] for a in ARMS],
            "thread_env": {k: os.environ.get(k) for k in (
                "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")},
        }
    background = {
            "train1_edges": bg.n_edges,
            "hp_gene_rows": bg.hp_gene_rows,
            "hp_gene_distinct_pairs": bg.hp_gene_distinct_pairs,
            "disease_gene_assoc_in_train1": bg.disease_gene_assoc_in_train1,
            "load_sec": bg.load_sec,
        }
    rows = []
    if args.stream:
        print(json.dumps({"config": config, "background": background}),
              flush=True)
        for u in args.units:
            row = run_unit(bg, u, args.seeds)
            rows.append(row)
            print(json.dumps({"unit_result": row}), flush=True)
    else:
        rows = [run_unit(bg, u, args.seeds) for u in args.units]
    out = {
        "protocol": ("ceiling-audit-2026-12-16 PROTOCOL_FROZEN.md; paired "
                     "multi-seed strong-method robustness follow-up"),
        "not_a_ceiling": True,
        "config": config,
        "background": background,
        "units": rows,
        "total_sec": time.time() - t0,
    }
    if args.out == "-":
        print(json.dumps(out, indent=1, sort_keys=True))
    else:
        out_path = Path(args.out) if args.out else WORK / "outputs" / "ensemble_results.json"
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
        print(json.dumps({"ensemble_output": str(out_path),
                          "n_units": len(rows),
                          "total_sec": out["total_sec"]}), flush=True)


if __name__ == "__main__":
    main()
