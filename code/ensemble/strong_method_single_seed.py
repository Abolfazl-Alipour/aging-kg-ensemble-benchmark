#!/usr/bin/env python3
"""Strong deployable method check for the corrected ceiling audit (child 5).

Runs against the exports in $BENCH_WORK/exports (default <repo>/work). This is NOT a
mathematical ceiling. It asks: how well do strong leakage-safe deployable
methods (gradient boosting on graph profiles, phenotype-mapped matrix
factorization, phenotype-similarity donor voting, and a predeclared
percentile ensemble) rank withheld target genes, compared with the saved
model and consensus aggregates?

Leakage rules implemented here (fixed before any target result was seen):
1. Outer fold = one primary unit. Training diseases are exactly the diseases
   with retained supervision rows in that unit train2.txt. Verified disjoint
   from cluster mates, ancestors stripped, and siblings/overlap-stripped
   diseases in strip_list.json. Target has zero train2 rows (verified).
2. train1.txt (identical md5 across exports, checked separately) contains no
   disease-to-gene ASSOCIATED_WITH supervision; disease subjects appear only
   as PHENOTYPE_PRESENT / PARENT. All train1 edges incident to an excluded
   disease/term (cluster, ancestor, sibling/overlap-stripped) are dropped
   from every feature, except the target disease's own PHENOTYPE_PRESENT
   edges, which are the retained deployable input (keep_disphe design, same
   input the PageRank baseline uses). Excluded diseases are never donors,
   never training rows, and their phenotype sets are never used.
3. valid.txt and test.txt labels are used only for final grading (and the
   clearly labelled pathway/GO diagnostic). Never for features, training,
   donor selection, weights, or tuning.
4. Disclosed-band diseases are retained supervision by the frozen design, so
   the primary arm keeps them as eligible training diseases. A sensitivity
   arm removes them from training, donors, and train1-derived features.
5. Nested validation is disease-level grouped 4-fold CV inside the eligible
   training diseases of each unit. In each nested fold the donor pool,
   supervision-count feature, matrix factorization, and phenotype mapping
   use training-fold diseases only. Features for any query disease exclude
   that disease itself as a donor (no self-vote). For eligible query
   diseases, donors with gene-set overlap coefficient > 0.30 with the query
   (the apparent strip threshold; disclosed band is 0.15 to 0.30) and
   ancestors/descendants of the query in the PARENT hierarchy are also
   masked, mimicking the frozen stripping. This masking uses the query
   disease's own training labels only to exclude donors, exactly as the
   frozen strip list was built for the target; it never enters features as
   a positive signal. Hyperparameters below are fixed a priori; nested CV
   is a validation estimate, not target tuning.
6. Candidate universe = export_genes from the saved baseline npz. Grading
   copies the locked protocol: known positives = target rows in
   train2+valid+test; rank = 1 + number of non-known candidates with score
   >= target score (pessimistic ties, filtered). Degree/PageRank/consensus
   are recomputed from the saved npz as a grading verification.
7. Training rows: positives are train2 disease-gene pairs, capped at 300
   sampled positives per disease so broad diseases do not dominate;
   negatives are 5 uniform candidate genes per positive that are not
   positives for that disease. Genes positive for other diseases may be
   negatives for this disease. At scoring time every export gene is scored;
   no candidate is removed except by the locked grading filter.

Methods (all predeclared, all reported; no best-on-target selection):
- gbm: HistGradientBoostingClassifier on graph-profile features.
- mf_pheno: truncated SVD (rank 64) of TF-IDF disease-gene matrix over
  eligible diseases; kernel ridge (alpha 1.0, unit-norm IDF phenotype
  vectors) maps a disease phenotype profile to its latent factor; score is
  the dot product with gene factors. Target disease is cold-start: only its
  phenotype profile is used.
- vote_cosine / vote_jaccard: phenotype-similarity donor voting over
  eligible donors with phenotypes.
- phe_diffusion: IDF-weighted target-phenotype to gene diffusion.
- ensemble: equal average of percentile ranks of gbm, mf_pheno, vote_cosine.
- Sensitivity arm repeats gbm/mf_pheno/vote_cosine/ensemble with the
  disclosed band removed (suffix _nodisc).
"""

import argparse
import collections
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
SEED = 20261216
OVERLAP_MASK = 0.30
GBM_PARAMS = dict(
    loss="log_loss", max_iter=300, learning_rate=0.06, max_leaf_nodes=31,
    min_samples_leaf=40, l2_regularization=1.0, max_features=0.9,
    early_stopping=False, random_state=SEED,
)
NEG_PER_POS = 5
POS_CAP = 300
MF_RANK = 64
MF_ALPHA = 1.0
N_FOLDS = 4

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
FOLD_FEATURE_IDX = list(range(13, 24))  # recomputed per donor pool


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


def selftest():
    # Hand-checkable toy: genes a,b,c,d; known={b}; test=[a,c];
    # scores a=1,b=99,c=0.5,d=2. Non-known scores sorted [0.5,1,2].
    # rank(a)=1+#{>=1}=3 ; rank(c)=1+#{>=0.5}=4 ; MRR=(1/3+1/4)/2.
    gi = {"a": 0, "b": 1, "c": 2, "d": 3}
    r = grade(np.array([1.0, 99.0, 0.5, 2.0]), gi, {"b"}, ["a", "c"])
    assert abs(r["mrr"] - (1 / 3 + 1 / 4) / 2) < 1e-12, r
    assert r["hits10"] == 1.0 and abs(r["mean_rank"] - 3.5) < 1e-12, r
    # Pessimistic tie: all scores equal, known empty, test=[a], 4 candidates
    # rank = 1 + 4 = 5.
    r2 = grade(np.ones(4), gi, set(), ["a"])
    assert r2["mean_rank"] == 5.0 and abs(r2["mrr"] - 0.2) < 1e-12, r2
    # Percentile ranks with ties: [10,10,30] -> avg ranks [1.5,1.5,3] -> [.25,.25,1]
    p = percentile_ranks(np.array([10.0, 10.0, 30.0]))
    assert np.allclose(p, [0.25, 0.25, 1.0]), p
    log("selftest OK: grading, pessimistic ties, percentile ranks")
    return {"selftest": "passed"}


# ---------------------------------------------------------------- loading
class Background:
    """train1.txt parsed once (identical across exports)."""

    def __init__(self, path):
        t0 = time.time()
        self.hp_genes = collections.defaultdict(set)      # hp -> genes
        self.go_genes = collections.defaultdict(set)
        self.react_genes = collections.defaultdict(set)
        self.ppi = collections.defaultdict(set)           # gene -> genes
        self.chembl_gene_count = collections.Counter()
        self.disease_phe = collections.defaultdict(set)   # disease -> hp
        self.parents = collections.defaultdict(set)       # child -> parents
        self.gene_degree = collections.Counter()
        self.edges_touching = collections.defaultdict(list)  # node -> gene endpoints
        self.n_edges = 0
        self.disease_gene_assoc_in_train1 = 0
        with open(path) as fh:
            for line in fh:
                a, r, b = line.rstrip("\n").split("\t")
                self.n_edges += 1
                if r == "ASSOCIATED_WITH" and b.startswith("ensembl:"):
                    if a.startswith("hp:"):
                        self.hp_genes[a].add(b)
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
                # record gene endpoints of edges incident to non-gene nodes,
                # so per-unit degree can drop excluded-node edges exactly
                if not a.startswith("ensembl:") and b.startswith("ensembl:"):
                    self.edges_touching[a].append(b)
                if not b.startswith("ensembl:") and a.startswith("ensembl:"):
                    self.edges_touching[b].append(a)
        self.load_sec = time.time() - t0
        log(f"background: {self.n_edges} edges, hp={len(self.hp_genes)} "
            f"go={len(self.go_genes)} react={len(self.react_genes)} "
            f"phe_diseases={len(self.disease_phe)} "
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
    def __init__(self, bg, unit, drop_disclosed=False):
        self.unit = unit
        self.drop_disclosed = drop_disclosed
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
        # nodes whose train1 edges are dropped from features
        self.drop_nodes = set(excl)
        if drop_disclosed:
            self.drop_nodes |= self.disclosed
        self.drop_nodes.discard(unit)  # target phenotype edges retained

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
        """genes x terms binary sparse, dropping excluded terms."""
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
        # Phenotype vocabulary = union of hp terms with gene associations and
        # hp terms appearing in any disease phenotype profile, so phenotype
        # similarity uses the full retained profile, not only gene-linked terms.
        phe_vocab = set()
        for phes in bg.disease_phe.values():
            phe_vocab |= phes
        hp_all = {t: bg.hp_genes.get(t, set())
                  for t in set(bg.hp_genes) | phe_vocab}
        self.hp_terms, self.H = self._term_matrix(hp_all)          # genes x hp
        self.go_terms, self.GO = self._term_matrix(bg.go_genes)
        self.react_terms, self.REACT = self._term_matrix(bg.react_genes)
        hp_idx = {t: i for i, t in enumerate(self.hp_terms)}
        self.hp_idx = hp_idx

        # PPI adjacency over candidate genes, symmetrized, sqrt-degree norm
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

        # gene degree in train1 minus edges incident to dropped nodes
        deg = np.array([bg.gene_degree.get(g, 0) for g in self.genes], dtype=float)
        for node in self.drop_nodes:
            for g in bg.edges_touching.get(node, ()):
                i = self.gene_index.get(g)
                if i is not None:
                    deg[i] -= 1.0
        self.gene_degree = deg
        self.chembl_count = np.array(
            [bg.chembl_gene_count.get(g, 0) for g in self.genes], dtype=float)

        # phenotype profiles: eligible diseases + target (last row)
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

        # IDF over background diseases with phenotypes, excluded removed.
        # Background graph statistic only; no gene labels involved.
        df = collections.Counter()
        n_bg = 0
        for dis, phes in bg.disease_phe.items():
            if dis in self.drop_nodes:
                continue
            n_bg += 1
            for h in phes:
                if h in hp_idx:
                    df[h] += 1
        self.hp_idf = np.array(
            [math.log((n_bg + 1.0) / (df.get(t, 0) + 1.0)) + 1.0
             for t in self.hp_terms], dtype=np.float32)

        # disease-gene supervision matrix Y (eligible diseases x genes)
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

        # donor mask for eligible queries: self, overlap>0.30, ancestor/descendant.
        # Target row (last) is unmasked over eligible donors: the frozen strip
        # already removed cluster/ancestor/overlap diseases from train2.
        nd = len(self.diseases)
        inter = (Y @ Y.T).toarray().astype(float)
        sizes = self.disease_size
        denom = np.minimum(sizes[:, None], sizes[None, :])
        overlap = np.where(denom > 0, inter / np.maximum(denom, 1), 0.0)
        mask = overlap > OVERLAP_MASK
        anc_cache = {}
        for i, dis in enumerate(self.diseases):
            anc = bg.ancestors(dis)
            anc_cache[dis] = anc
            for a in anc:
                j = self.disease_index.get(a)
                if j is not None:
                    mask[i, j] = True
                    mask[j, i] = True
        np.fill_diagonal(mask, True)
        self.donor_mask = mask  # nd x nd, True = donor forbidden for query
        self.n_masked_pairs = int(mask.sum() - nd)

        # phenotype similarity matrices (queries x eligible donors)
        Qidf = Q.multiply(self.hp_idf[None, :]).tocsr()
        qnorm = np.sqrt(np.asarray(Qidf.multiply(Qidf).sum(axis=1)).ravel())
        qnorm[qnorm == 0] = 1.0
        Qn = sp.diags((1.0 / qnorm).astype(np.float32)) @ Qidf
        self.Qn = Qn.tocsr()
        sim = (Qn @ Qn[:nd].T).toarray().astype(np.float32)  # queries x donors
        self.sim_cosine_raw = sim
        # jaccard
        inter_phe = (Q @ Q[:nd].T).toarray().astype(float)
        union = self.phe_count[:, None] + self.phe_count[None, :nd] - inter_phe
        self.sim_jaccard_raw = np.where(union > 0, inter_phe / np.maximum(union, 1),
                                        0.0).astype(np.float32)

    # ------------------------------------------------------------ features
    def static_features(self):
        """Query x gene feature arrays that do not depend on the donor pool.
        Returns dict name -> float32 array (n_queries, n_genes), gene-only
        features broadcast as (1, n_genes)."""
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

        # phenotype overlap features: Q (queries x hp) against H (genes x hp)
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

        # max IDF among shared phenotypes, per query
        max_idf = np.zeros((nq, self.n_genes), dtype=np.float32)
        Hcsc = self.H.tocsc()
        for qi in range(nq):
            for j in self.Q.indices[self.Q.indptr[qi]:self.Q.indptr[qi + 1]]:
                genes_j = Hcsc.indices[Hcsc.indptr[j]:Hcsc.indptr[j + 1]]
                if len(genes_j):
                    np.maximum.at(max_idf[qi], genes_j, self.hp_idf[j])
        feats["phe_max_idf_shared"] = max_idf

        # phenotype diffusion: sum over shared hp of idf / sqrt(genes per hp)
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
        """Fold-dependent features. donor_allowed: boolean array over eligible
        diseases forming the donor/training pool for this fold. Query rows are
        all eligible diseases + target; a query never uses itself or a masked
        donor (overlap/ancestor), and donors outside the pool are excluded."""
        nd = len(self.diseases)
        sim = self.sim_cosine_raw.copy()
        sim_j = self.sim_jaccard_raw.copy()
        sim[:, ~donor_allowed] = 0.0
        sim_j[:, ~donor_allowed] = 0.0
        sim[:nd][self.donor_mask] = 0.0
        sim_j[:nd][self.donor_mask] = 0.0
        # target row: donors are the pool (already stripped by frozen design)

        Ynorm = self.Y.multiply(
            (1.0 / np.sqrt(np.maximum(self.disease_size, 1.0)))[:, None]).tocsr()
        vote = (sim @ Ynorm).astype(np.float32)              # queries x genes
        vote_sq = ((sim ** 2) @ Ynorm).astype(np.float32)
        vote_jaccard = (sim_j @ Ynorm).astype(np.float32)

        # top-20 donor vote
        sim_top = sim.copy()
        if sim.shape[1] > 20:
            thresh = np.partition(sim, -20, axis=1)[:, -20:-19]
            sim_top = np.where(sim >= thresh, sim, 0.0).astype(np.float32)
        vote_top20 = (sim_top @ Ynorm).astype(np.float32)

        donor_count = ((sim > 0).astype(np.float32) @ self.Y).astype(np.float32)

        max_sim = np.zeros_like(vote)
        Ycsc = self.Y.tocsc()
        # iterate donors; update genes they contain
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

        # supervision count from pool, excluding the query disease itself and,
        # for eligible queries, every masked donor (overlap/ancestor), so no
        # stripped-equivalent supervision enters through popularity either
        pool_sup = np.asarray(self.Y[donor_allowed].sum(axis=0)).ravel() \
            if donor_allowed.any() else np.zeros(self.n_genes)
        sup_excl = np.repeat(pool_sup[None, :], len(self.queries), axis=0)
        masked_pool = self.donor_mask.copy()
        masked_pool[:, ~donor_allowed] = False
        sup_excl[:nd] -= (masked_pool.astype(np.float32) @ self.Y).astype(float)
        sup_excl = np.maximum(sup_excl, 0.0)

        ppi_vote = (vote @ self.P_norm.T).astype(np.float32)

        def transfer(mat):
            # vote -> term profile -> gene score, sqrt-normalized both ways
            gene_term_count = np.asarray(mat.sum(axis=1)).ravel()
            term_gene_count = np.asarray(mat.sum(axis=0)).ravel()
            v = vote / np.sqrt(np.maximum(gene_term_count, 1.0))[None, :]
            prof = v @ mat                                   # queries x terms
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
        """Return list of (n_queries, n_genes) float32 arrays in FEATURE_NAMES
        order; gene-only static features are broadcast."""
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
def sample_training_rows(ud, disease_rows, rng):
    """Positives capped per disease; uniform negatives not positive for the
    disease. Returns query row indices, gene indices, labels."""
    q_idx, g_idx, y = [], [], []
    for qi in disease_rows:
        pos = ud.pos_idx[qi]
        if len(pos) == 0:
            continue
        if len(pos) > POS_CAP:
            pos = rng.choice(pos, size=POS_CAP, replace=False)
        pos_set = set(ud.pos_idx[qi].tolist())
        n_neg = NEG_PER_POS * len(pos)
        neg = []
        while len(neg) < n_neg:
            cand = rng.integers(0, ud.n_genes, size=2 * (n_neg - len(neg)))
            neg.extend(c for c in cand.tolist() if c not in pos_set)
        neg = np.array(neg[:n_neg], dtype=int)
        q_idx.extend([qi] * (len(pos) + len(neg)))
        g_idx.extend(pos.tolist() + neg.tolist())
        y.extend([1] * len(pos) + [0] * len(neg))
    return np.array(q_idx), np.array(g_idx), np.array(y, dtype=float)


def gather(stack, q_idx, g_idx):
    return np.column_stack([a[q_idx, g_idx] for a in stack]).astype(np.float32)


def fit_gbm(stack, ud, disease_rows, rng):
    q, g, y = sample_training_rows(ud, disease_rows, rng)
    X = gather(stack, q, g)
    clf = HistGradientBoostingClassifier(**GBM_PARAMS)
    clf.fit(X, y)
    return clf, len(y), int(y.sum())


def predict_gbm(clf, stack, qi):
    X = np.column_stack([a[qi] for a in stack]).astype(np.float32)
    return clf.predict_proba(X)[:, 1]


def predict_gbm_rows(clf, stack, q_list):
    """Batched prediction for many query rows at once."""
    X = np.column_stack([a[q_list].ravel() for a in stack]).astype(np.float32)
    p = clf.predict_proba(X)[:, 1]
    n_genes = stack[0].shape[1]
    return {qi: p[i * n_genes:(i + 1) * n_genes]
            for i, qi in enumerate(q_list)}


def mf_scores(ud, train_rows, query_rows):
    """Phenotype-mapped matrix factorization. SVD and ridge mapping use
    train_rows diseases only; query_rows scored from phenotype profile."""
    train_rows = [r for r in train_rows if ud.disease_size[r] > 0]
    Y = ud.Y[train_rows].astype(np.float64)
    # TF-IDF: row 1/sqrt(size), column log idf over training diseases
    sup = np.asarray(Y.sum(axis=0)).ravel()
    idf = np.log((len(train_rows) + 1.0) / (sup + 1.0)) + 1.0
    Yn = Y.multiply((1.0 / np.sqrt(np.maximum(ud.disease_size[train_rows], 1.0)))[:, None])
    Yn = Yn.multiply(idf[None, :]).tocsr()
    k = min(MF_RANK, min(Yn.shape) - 1)
    svd = TruncatedSVD(n_components=k, random_state=SEED)
    disease_factors = svd.fit_transform(Yn)          # train x k (= U*S)
    gene_factors = svd.components_.T                 # genes x k (= V)
    # kernel ridge from unit-norm IDF phenotype vectors to disease factors;
    # only training diseases with phenotypes can teach the mapping
    phe_rows = [i for i, r in enumerate(train_rows) if ud.phe_count[r] > 0]
    Xtr = ud.Qn[[train_rows[i] for i in phe_rows]]
    Ftr = disease_factors[phe_rows]
    K = (Xtr @ Xtr.T).toarray()
    coef = np.linalg.solve(K + MF_ALPHA * np.eye(len(phe_rows)), Ftr)
    out = {}
    for qi in query_rows:
        if ud.phe_count[qi] == 0:
            out[qi] = np.zeros(ud.n_genes)
        else:
            f_hat = (ud.Qn[qi] @ Xtr.T).toarray().ravel() @ coef
            out[qi] = f_hat @ gene_factors.T
    return out


# ---------------------------------------------------------------- diagnostic
def go_diagnostic(ud, n_random=200, rng=None):
    """DIAGNOSTIC ONLY (uses test labels to define the set; never ranks).
    Within-set GO/reactome coherence of test genes vs degree-matched random
    gene sets of the same size."""
    rng = rng or np.random.default_rng(SEED)
    test_idx = np.array([ud.gene_index[g] for g in ud.test if g in ud.gene_index])
    degree = np.maximum(ud.gene_degree, 0)
    deciles = np.minimum((np.argsort(np.argsort(degree)) * 10) // ud.n_genes, 9)
    pools = [np.where(deciles == d)[0] for d in range(10)]
    need = collections.Counter(deciles[test_idx].tolist())

    def stats(idx, mat, gene_sets):
        sub = mat[idx]
        term_counts = np.asarray(sub.sum(axis=0)).ravel()
        shared_terms = term_counts >= 2
        if shared_terms.sum() == 0:
            frac_share = 0.0
        else:
            per_gene = np.asarray(sub[:, shared_terms].sum(axis=1)).ravel()
            frac_share = float(np.mean(per_gene > 0))
        # mean pairwise jaccard on sampled pairs
        sets = [gene_sets[i] for i in idx]
        n_pairs = min(1000, len(idx) * (len(idx) - 1) // 2)
        if n_pairs == 0:
            return frac_share, 0.0
        a = rng.integers(0, len(idx), size=n_pairs)
        b = rng.integers(0, len(idx), size=n_pairs)
        vals = []
        for x, y in zip(a, b):
            if x == y:
                continue
            u = len(sets[x] | sets[y])
            vals.append(len(sets[x] & sets[y]) / u if u else 0.0)
        return frac_share, float(np.mean(vals)) if vals else 0.0

    result = {"n_test_genes": int(len(test_idx)), "n_random": n_random,
              "matching": "same size, matched on train1 gene-degree decile"}
    for label, mat in (("go", ud.GO.tocsr()), ("reactome", ud.REACT.tocsr())):
        gene_sets = [set(mat.indices[mat.indptr[i]:mat.indptr[i + 1]].tolist())
                     for i in range(ud.n_genes)]
        true_share, true_jac = stats(test_idx, mat, gene_sets)
        rand_share, rand_jac = [], []
        for _ in range(n_random):
            idx = np.concatenate([
                rng.choice(pools[d], size=c, replace=False)
                for d, c in sorted(need.items())])
            s, j = stats(idx, mat, gene_sets)
            rand_share.append(s)
            rand_jac.append(j)
        for stat_name, true_v, rand_v in (
                ("frac_sharing_term", true_share, rand_share),
                ("mean_pairwise_jaccard", true_jac, rand_jac)):
            rand_v = np.array(rand_v)
            result[f"{label}_{stat_name}"] = {
                "true": float(true_v),
                "random_mean": float(rand_v.mean()),
                "random_sd": float(rand_v.std(ddof=1)),
                "random_p95": float(np.percentile(rand_v, 95)),
                "true_percentile": float(100.0 * np.mean(rand_v < true_v)),
            }
    return result


# ---------------------------------------------------------------- per unit
def run_unit(bg, unit):
    t_unit = time.time()
    timings = {}
    ud = UnitData(bg, unit, drop_disclosed=False)
    nd = len(ud.diseases)
    target_qi = nd  # last query row
    log(f"{unit} {ud.name}: candidates={ud.n_genes} eligible={nd} "
        f"exclusions={len(ud.exclusions)} disclosed={len(ud.disclosed)} "
        f"test={len(ud.test)} valid={len(ud.valid)} known={len(ud.known)} "
        f"target_phe={int(ud.phe_count[target_qi])} masked_pairs={ud.n_masked_pairs}")

    t0 = time.time()
    static = ud.static_features()
    timings["static_features_sec"] = time.time() - t0
    log(f"  static features {timings['static_features_sec']:.1f}s")

    rng = np.random.default_rng(SEED)

    # ---- nested disease-level CV (validation estimate only) ----
    t0 = time.time()
    order = rng.permutation(nd)
    folds = [sorted(order[i::N_FOLDS].tolist()) for i in range(N_FOLDS)]
    nested_rows = []  # per held-out disease metrics
    for fold_i, held in enumerate(folds):
        t_fold = time.time()
        held_set = set(held)
        train_rows = [i for i in range(nd) if i not in held_set]
        donor_allowed = np.zeros(nd, dtype=bool)
        donor_allowed[train_rows] = True
        donor_feats, vote, vote_j = ud.donor_features(donor_allowed)
        stack = ud.feature_stack(static, donor_feats)
        clf, n_rows, n_pos = fit_gbm(stack, ud, train_rows, rng)
        # MF nested: gene factors directly encode training gene sets, so for
        # each evaluated held-out disease the SVD and mapping must also drop
        # that disease's masked (overlap/ancestor) diseases, mirroring the
        # frozen stripping. Per-disease SVD is costly, so MF and the ensemble
        # are nested-evaluated on a deterministic subsample: up to 12 held
        # diseases per fold with phenotypes and at least 10 positives,
        # evenly spaced in sorted order. GBM and vote use all held diseases.
        mf_candidates = [qi for qi in sorted(held, key=lambda i: ud.diseases[i])
                         if ud.phe_count[qi] > 0 and len(ud.pos_idx[qi]) >= 10]
        if len(mf_candidates) > 12:
            pick = np.linspace(0, len(mf_candidates) - 1, 12).round().astype(int)
            mf_candidates = [mf_candidates[i] for i in sorted(set(pick.tolist()))]
        mf = {}
        for qi in mf_candidates:
            mf_train = [r for r in train_rows if not ud.donor_mask[qi, r]]
            mf[qi] = mf_scores(ud, mf_train, [qi])[qi]
        gbm_pred = predict_gbm_rows(clf, stack, held)
        for qi in held:
            if len(ud.pos_idx[qi]) == 0:
                continue
            known_q = set(ud.genes[i] for i in ud.pos_idx[qi])
            test_q = [ud.genes[i] for i in ud.pos_idx[qi]]
            scores = {
                "gbm": gbm_pred[qi],
                "vote_cosine": vote[qi],
                "vote_jaccard": vote_j[qi],
            }
            if qi in mf:
                scores["mf_pheno"] = mf[qi]
                scores["ensemble"] = (percentile_ranks(scores["gbm"]) +
                                      percentile_ranks(scores["mf_pheno"]) +
                                      percentile_ranks(scores["vote_cosine"])) / 3.0
            row = {"disease": ud.diseases[qi], "fold": fold_i,
                   "n_pos": int(len(ud.pos_idx[qi])),
                   "has_phenotype": bool(ud.phe_count[qi] > 0),
                   "mf_subsample": qi in mf}
            for m in ("gbm", "mf_pheno", "vote_cosine", "vote_jaccard", "ensemble"):
                row[m] = grade(scores[m], ud.gene_index, known_q, test_q) \
                    if m in scores else None
            nested_rows.append(row)
        log(f"  nested fold {fold_i}: train_diseases={len(train_rows)} "
            f"held={len(held)} gbm_rows={n_rows} pos={n_pos} "
            f"fold_sec={time.time() - t_fold:.1f}")
    timings["nested_cv_sec"] = time.time() - t0

    def nested_summary(rows):
        out = {"n_diseases": len(rows)}
        for m in ("gbm", "mf_pheno", "vote_cosine", "vote_jaccard", "ensemble"):
            sub = [r for r in rows if r[m] is not None]
            out[m] = {metric: float(np.mean([r[m][metric] for r in sub]))
                      for metric in ("mrr", "hits10", "hits100")} if sub else None
            out[f"n_{m}"] = len(sub)
        return out

    nested = {
        "all_eligible": nested_summary(nested_rows),
        "with_phenotype": nested_summary([r for r in nested_rows if r["has_phenotype"]]),
        "with_phenotype_min10pos": nested_summary(
            [r for r in nested_rows if r["has_phenotype"] and r["n_pos"] >= 10]),
        "mf_subsample": nested_summary([r for r in nested_rows if r["mf_subsample"]]),
        "fold_sizes": [len(f) for f in folds],
        "mf_nested_note": ("MF and ensemble nested values come from a "
                           "deterministic subsample of up to 12 held diseases "
                           "per fold with phenotypes and at least 10 positives; "
                           "for each, SVD and mapping training additionally "
                           "exclude that disease's overlap/ancestor-masked "
                           "diseases. GBM and vote nested values use all held "
                           "diseases in the named subset."),
    }

    # ---- final deployable models on all eligible diseases ----
    def final_arm(ud_arm, static_arm, suffix):
        nd_arm = len(ud_arm.diseases)
        tqi = nd_arm
        donor_allowed = np.ones(nd_arm, dtype=bool)
        donor_feats, vote, vote_j = ud_arm.donor_features(donor_allowed)
        stack = ud_arm.feature_stack(static_arm, donor_feats)
        clf, n_rows, n_pos = fit_gbm(stack, ud_arm, list(range(nd_arm)), rng)
        mf = mf_scores(ud_arm, list(range(nd_arm)), [tqi])[tqi]
        scores = {
            f"gbm{suffix}": predict_gbm(clf, stack, tqi),
            f"mf_pheno{suffix}": mf,
            f"vote_cosine{suffix}": vote[tqi],
            f"vote_jaccard{suffix}": vote_j[tqi],
        }
        scores[f"ensemble{suffix}"] = (
            percentile_ranks(scores[f"gbm{suffix}"]) +
            percentile_ranks(scores[f"mf_pheno{suffix}"]) +
            percentile_ranks(scores[f"vote_cosine{suffix}"])) / 3.0
        info = {"gbm_train_rows": n_rows, "gbm_train_pos": n_pos,
                "n_training_diseases": nd_arm,
                "n_donors_with_phenotype": int(np.sum(ud_arm.phe_count[:nd_arm] > 0))}
        if hasattr(clf, "feature_importances_"):
            info["gbm_feature_importances"] = {
                n: float(v) for n, v in zip(FEATURE_NAMES, clf.feature_importances_)}
        return scores, info

    t0 = time.time()
    scores, arm_info = final_arm(ud, static, "")
    scores["phe_diffusion"] = static["phe_diffusion"][target_qi]
    # grading verification from saved baselines
    scores["degree_recomputed"] = ud.degree_saved
    scores["ppr_recomputed"] = ud.ppr_saved
    scores["consensus_recomputed"] = (
        percentile_ranks(ud.degree_saved) + percentile_ranks(ud.ppr_saved)) / 2.0
    timings["final_primary_sec"] = time.time() - t0

    t0 = time.time()
    ud_nd = UnitData(bg, unit, drop_disclosed=True)
    static_nd = ud_nd.static_features()
    scores_nd, arm_info_nd = final_arm(ud_nd, static_nd, "_nodisc")
    scores.update(scores_nd)
    timings["final_nodisc_sec"] = time.time() - t0

    methods = {}
    for m, s in scores.items():
        methods[m] = grade(s, ud.gene_index, ud.known, ud.test)
    log(f"  target: " + " ".join(
        f"{m}={methods[m]['mrr']:.5f}" for m in
        ("gbm", "mf_pheno", "vote_cosine", "ensemble", "gbm_nodisc",
         "consensus_recomputed")))

    t0 = time.time()
    diagnostic = go_diagnostic(ud, rng=np.random.default_rng(SEED + 1))
    timings["go_diagnostic_sec"] = time.time() - t0
    timings["unit_total_sec"] = time.time() - t_unit

    return {
        "unit": unit,
        "name": ud.name,
        "cluster": ud.cluster,
        "export_dir": ud.export_name,
        "n_candidates": ud.n_genes,
        "n_known": len(ud.known),
        "n_test": len(ud.test),
        "n_valid": len(ud.valid),
        "target_train2_rows": ud.target_train2_rows,
        "exclusions_count": len(ud.exclusions),
        "n_cluster_mates": len(ud.strip["cluster_mates_withheld"]),
        "n_ancestors_stripped": len(ud.strip["ancestors_stripped"]),
        "n_siblings_stripped": len(ud.strip["siblings_stripped"]),
        "n_disclosed_band": len(ud.disclosed),
        "eligible_donor_count": nd,
        "eligible_donor_count_nodisc": len(ud_nd.diseases),
        "donors_with_phenotype": arm_info["n_donors_with_phenotype"],
        "target_phenotype_count": int(ud.phe_count[target_qi]),
        "nested_masked_donor_pairs": ud.n_masked_pairs,
        "methods": methods,
        "nested_cv": nested,
        "arm_info": arm_info,
        "arm_info_nodisc": arm_info_nd,
        "go_diagnostic": diagnostic,
        "timings": timings,
        "input_paths": {
            "export": str(EXPORTS / ud.export_name),
            "baseline_npz": str(BASELINES / f"{ud.export_name}.npz"),
        },
        "notes": ("Deployable strong-method check, not a ceiling. "
                  "valid/test labels used only for grading and the labelled "
                  "GO/reactome diagnostic."),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--units", nargs="*", default=UNITS)
    ap.add_argument("--selftest", action="store_true")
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
    rows = [run_unit(bg, u) for u in args.units]
    macro = {}
    if rows:
        for m in rows[0]["methods"]:
            macro[m] = {metric: float(np.mean([r["methods"][m][metric]
                                                for r in rows]))
                        for metric in ("mrr", "hits10", "hits100", "mean_rank")}
    out = {
        "protocol": "ceiling-audit-2026-12-16 PROTOCOL_FROZEN.md, child 5 strong-method",
        "not_a_ceiling": True,
        "config": {
            "gbm_params": {k: v for k, v in GBM_PARAMS.items()},
            "neg_per_pos": NEG_PER_POS, "pos_cap_per_disease": POS_CAP,
            "mf_rank": MF_RANK, "mf_alpha": MF_ALPHA,
            "nested_folds": N_FOLDS, "overlap_mask_threshold": OVERLAP_MASK,
            "seed": SEED, "feature_names": FEATURE_NAMES,
        },
        "background": {
            "train1_edges": bg.n_edges,
            "disease_gene_assoc_in_train1": bg.disease_gene_assoc_in_train1,
            "load_sec": bg.load_sec,
        },
        "units": rows,
        "macro": macro,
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
                          "macro_ensemble_mrr": macro.get("ensemble", {}).get("mrr"),
                          "total_sec": out["total_sec"]}), flush=True)


if __name__ == "__main__":
    main()
