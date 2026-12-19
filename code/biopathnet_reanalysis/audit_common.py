#!/usr/bin/env python3
"""Shared CPU-only scoring and control utilities for the BioPathNet audit."""

from __future__ import annotations

import gzip
import os
import hashlib
import json
import time
from collections import defaultdict
from collections.abc import Callable, Iterable
from pathlib import Path
from typing import Any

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
ROW_DIR = REPORT_DIR / "rows"
SEEDS = [42, 2011, 14, 88, 314]
PRIMEKG_SPLITS = [
    "random",
    "adrenal_gland",
    "anemia",
    "cardiovascular",
    "cell_proliferation",
    "mental_health",
]
DRUG_RELATIONS = ["indication", "contraindication", "off-label use"]


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_json(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, sort_keys=True), encoding="utf-8")


def append_jsonl_gz(path: Path, rows: Iterable[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        for row in rows:
            handle.write(json.dumps(row, sort_keys=True) + "\n")


def load_triples(path: Path) -> list[tuple[str, str, str]]:
    if not path.exists():
        return []
    triples = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) >= 3:
                triples.append((parts[0], parts[1], parts[2]))
    return triples


def load_two_columns(path: Path) -> dict[str, str]:
    result = {}
    if not path.exists():
        return result
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) >= 2:
                result[parts[0]] = parts[1]
    return result


def bootstrap_ci(
    values: Iterable[float], n_boot: int = 1000, seed: int = 42
) -> dict[str, float | int]:
    array = np.asarray(list(values), dtype=np.float64)
    if array.size == 0:
        return {"pt": None, "ci_lo": None, "ci_hi": None, "n": 0}
    point = float(np.mean(array))
    if array.size == 1:
        return {"pt": point, "ci_lo": point, "ci_hi": point, "n": 1}
    rng = np.random.default_rng(seed)
    indices = rng.integers(0, array.size, size=(n_boot, array.size))
    means = np.mean(array[indices], axis=1)
    low, high = np.percentile(means, [2.5, 97.5])
    return {"pt": point, "ci_lo": float(low), "ci_hi": float(high), "n": int(array.size)}


def sparse_adjacency(
    triples: list[tuple[str, str, str]], node2id: dict[str, int], n_nodes: int
) -> tuple[sp.csr_matrix, np.ndarray]:
    rows = []
    cols = []
    raw_degree = np.zeros(n_nodes, dtype=np.float64)
    for head, _, tail in triples:
        head_id = node2id[head]
        tail_id = node2id[tail]
        raw_degree[head_id] += 1
        raw_degree[tail_id] += 1
        if head_id != tail_id:
            rows.extend([head_id, tail_id])
            cols.extend([tail_id, head_id])
    if not rows:
        return sp.csr_matrix((n_nodes, n_nodes), dtype=np.float64), raw_degree
    matrix = sp.csr_matrix(
        (np.ones(len(rows), dtype=np.float64), (rows, cols)),
        shape=(n_nodes, n_nodes),
    )
    matrix.sum_duplicates()
    matrix.data[:] = 1.0
    return matrix, raw_degree


class TaskData:
    """Immutable task splits with derived training-graph indices."""

    def __init__(self, task_dir: Path, name: str | None = None):
        self.task_dir = task_dir
        self.task_name = name or task_dir.name
        self.train1 = load_triples(task_dir / "train1.txt")
        self.train2 = load_triples(task_dir / "train2.txt")
        self.valid = load_triples(task_dir / "valid.txt")
        self.test = load_triples(task_dir / "test.txt")
        self.entity_types = load_two_columns(task_dir / "entity_types.txt")
        self.entity_names = load_two_columns(task_dir / "entity_names.txt")
        self.node_id_to_node = {}
        self.node_to_node_id = {}
        full_nodes_path = EXT_DIR / "primekg_work" / "data" / "nodes.csv"
        if "primekg" in task_dir.parts and full_nodes_path.exists():
            import csv

            type_ids = {}
            info_path = task_dir / "entity_all_info.txt"
            if info_path.exists():
                with info_path.open("r", encoding="utf-8", newline="") as handle:
                    for row in csv.DictReader(handle, delimiter="\t"):
                        type_ids[row["node_type"]] = row["type_id"]
            with full_nodes_path.open("r", encoding="utf-8", newline="") as handle:
                for row in csv.DictReader(handle):
                    node = normalize_node_id(row["node_index"])
                    self.entity_types[node] = type_ids.get(row["node_type"], "unknown")
                    self.entity_names[node] = row["node_name"]
                    self.node_id_to_node[normalize_node_id(row["node_id"])] = node
                    self.node_to_node_id[node] = normalize_node_id(row["node_id"])
        nodes = set(self.entity_types)
        for split in (self.train1, self.train2, self.valid, self.test):
            for head, _, tail in split:
                nodes.update([head, tail])
        self.nodes = sorted(nodes)
        self.node2id = {node: index for index, node in enumerate(self.nodes)}
        self.n_nodes = len(self.nodes)
        self.node_type = np.array(
            [self.entity_types.get(node, "unknown") for node in self.nodes]
        )
        self.type_to_indices = {}
        for node_type in sorted(set(self.node_type)):
            self.type_to_indices[node_type] = np.where(self.node_type == node_type)[0]
        self.adj_train1, self.degree_train1_raw = sparse_adjacency(
            self.train1, self.node2id, self.n_nodes
        )
        self.adj_train2, self.degree_train2_raw = sparse_adjacency(
            self.train2, self.node2id, self.n_nodes
        )
        self.adj_all, self.degree_all_raw = sparse_adjacency(
            self.train1 + self.train2, self.node2id, self.n_nodes
        )
        self.degree_train1 = np.asarray(self.adj_train1.sum(axis=1)).ravel()
        self.degree_train2 = np.asarray(self.adj_train2.sum(axis=1)).ravel()
        self.degree_all = np.asarray(self.adj_all.sum(axis=1)).ravel()
        self.filter_tails = defaultdict(set)
        self.filter_heads = defaultdict(set)
        for split in (self.train1, self.train2, self.valid, self.test):
            for head, relation, tail in split:
                head_id = self.node2id[head]
                tail_id = self.node2id[tail]
                self.filter_tails[(head_id, relation)].add(tail_id)
                self.filter_heads[(tail_id, relation)].add(head_id)

    def with_training(
        self,
        train1: list[tuple[str, str, str]],
        train2: list[tuple[str, str, str]],
    ) -> TaskData:
        """Clone metadata and replace only training triples in memory."""
        import copy

        clone = copy.copy(self)
        clone.train1 = train1
        clone.train2 = train2
        clone.adj_train1, clone.degree_train1_raw = sparse_adjacency(
            train1, self.node2id, self.n_nodes
        )
        clone.adj_train2, clone.degree_train2_raw = sparse_adjacency(
            train2, self.node2id, self.n_nodes
        )
        clone.adj_all, clone.degree_all_raw = sparse_adjacency(
            train1 + train2, self.node2id, self.n_nodes
        )
        clone.degree_train1 = np.asarray(clone.adj_train1.sum(axis=1)).ravel()
        clone.degree_train2 = np.asarray(clone.adj_train2.sum(axis=1)).ravel()
        clone.degree_all = np.asarray(clone.adj_all.sum(axis=1)).ravel()
        clone.filter_tails = defaultdict(set)
        clone.filter_heads = defaultdict(set)
        for split in (train1, train2, self.valid, self.test):
            for head, relation, tail in split:
                head_id = self.node2id[head]
                tail_id = self.node2id[tail]
                clone.filter_tails[(head_id, relation)].add(tail_id)
                clone.filter_heads[(tail_id, relation)].add(head_id)
        return clone

    def ids(self, node_names: Iterable[str]) -> np.ndarray:
        normalized = [normalize_node_id(name) for name in node_names]
        return np.array([self.node2id[name] for name in normalized], dtype=np.int64)

    def name(self, node_id: int) -> str:
        return self.entity_names.get(self.nodes[node_id], self.nodes[node_id])


def normalize_node_id(value: str) -> str:
    """Match TxGNN CSV float IDs with BioPathNet TSV integer IDs."""
    try:
        numeric = float(value)
    except (TypeError, ValueError):
        return value
    return str(int(numeric)) if numeric.is_integer() else value


def normalized_adjacency(adjacency: sp.csr_matrix) -> sp.csr_matrix:
    """Return a column-stochastic random-walk transition matrix."""
    degree = np.asarray(adjacency.sum(axis=1)).ravel()
    inverse = np.zeros_like(degree)
    np.divide(1.0, degree, out=inverse, where=degree > 0)
    return (adjacency @ sp.diags(inverse)).tocsr()


def compute_ppr(
    adjacency: sp.csr_matrix,
    sources: Iterable[int],
    alpha: float = 0.15,
    max_iter: int = 100,
    tol: float = 1e-6,
    batch_size: int = 256,
) -> dict[int, np.ndarray]:
    """Compute PPR independently from every source node."""
    source_list = sorted(set(int(source) for source in sources))
    if not source_list:
        return {}
    transition = normalized_adjacency(adjacency).astype(np.float32)
    n_nodes = adjacency.shape[0]
    result = {}
    for start in range(0, len(source_list), batch_size):
        batch = source_list[start : start + batch_size]
        teleport = np.zeros((n_nodes, len(batch)), dtype=np.float32)
        for column, source in enumerate(batch):
            teleport[source, column] = 1.0
        ppr = teleport.copy()
        for _ in range(max_iter):
            updated = (1.0 - alpha) * (transition @ ppr) + alpha * teleport
            difference = np.sum(np.abs(updated - ppr), axis=0)
            ppr = updated
            if float(np.max(difference)) < tol:
                break
        for column, source in enumerate(batch):
            result[source] = np.asarray(ppr[:, column]).ravel()
    return result


def average_precision_pessimistic(y_true: np.ndarray, y_score: np.ndarray) -> float:
    positives = int(np.sum(y_true))
    if positives == 0:
        return 0.0
    order = np.lexsort((y_true, -y_score))
    sorted_truth = y_true[order]
    precision = np.cumsum(sorted_truth) / np.arange(1, len(sorted_truth) + 1)
    return float(np.sum(precision[sorted_truth == 1]) / positives)


def summarize_rank_array(ranks: Iterable[float]) -> dict[str, Any]:
    array = np.asarray(list(ranks), dtype=np.float64)
    return {
        "mrr": bootstrap_ci(1.0 / array),
        "hits1": bootstrap_ci(array <= 1),
        "hits3": bootstrap_ci(array <= 3),
        "hits10": bootstrap_ci(array <= 10),
        "median_rank": float(np.median(array)) if array.size else None,
    }


def evaluate_triples(
    task: TaskData,
    test_triples: list[tuple[str, str, str]],
    score_tail: Callable[[int, str], np.ndarray],
    score_head: Callable[[int, str], np.ndarray],
    candidate_heads: np.ndarray | None = None,
    candidate_tails: np.ndarray | None = None,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Evaluate both directions with pessimistic ties."""
    tail_cache = {}
    head_cache = {}
    raw_rows = []
    for test_index, (head, relation, tail) in enumerate(test_triples):
        head_id = task.node2id[head]
        tail_id = task.node2id[tail]
        if (head_id, relation) not in tail_cache:
            tail_cache[(head_id, relation)] = np.asarray(
                score_tail(head_id, relation), dtype=np.float64
            )
        if (tail_id, relation) not in head_cache:
            head_cache[(tail_id, relation)] = np.asarray(
                score_head(tail_id, relation), dtype=np.float64
            )
        row = {"test_index": test_index, "h": head, "r": relation, "t": tail}
        for direction, target, query, scores, known_map in (
            (
                "tail_pred_h_to_t",
                tail_id,
                head_id,
                tail_cache[(head_id, relation)],
                task.filter_tails,
            ),
            (
                "head_pred_t_to_h",
                head_id,
                tail_id,
                head_cache[(tail_id, relation)],
                task.filter_heads,
            ),
        ):
            if direction == "tail_pred_h_to_t":
                candidates = (
                    candidate_tails
                    if candidate_tails is not None
                    else task.type_to_indices[task.node_type[target]]
                )
            else:
                candidates = (
                    candidate_heads
                    if candidate_heads is not None
                    else task.type_to_indices[task.node_type[target]]
                )
            target_score = scores[target]
            unfiltered = float(np.sum(scores[candidates] >= target_score))
            other_positives = list(known_map[(query, relation)] - {target})
            if other_positives:
                work = scores.copy()
                work[other_positives] = -np.inf
                filtered = float(np.sum(work[candidates] >= target_score))
            else:
                filtered = unfiltered
            row[direction] = {"filtered_rank": filtered, "unfiltered_rank": unfiltered}
        raw_rows.append(row)

    result = {"n_test": len(test_triples)}
    for filter_mode, rank_key in (("filtered", "filtered_rank"), ("unfiltered", "unfiltered_rank")):
        result[filter_mode] = {}
        for direction in ("tail_pred_h_to_t", "head_pred_t_to_h"):
            result[filter_mode][direction] = summarize_rank_array(
                [row[direction][rank_key] for row in raw_rows]
            )
        for direction in ("tail_pred_h_to_t", "head_pred_t_to_h"):
            other = "head_pred_t_to_h" if direction == "tail_pred_h_to_t" else "tail_pred_h_to_t"
            combined = []
            for row in raw_rows:
                combined.extend([row[direction][rank_key], row[other][rank_key]])
            result[filter_mode]["bidirectional"] = summarize_rank_array(combined)
            break
    return result, raw_rows


def disease_metrics(
    task: TaskData,
    test_triples: list[tuple[str, str, str]],
    score_head: Callable[[int, str], np.ndarray],
    candidate_drugs: np.ndarray,
    filtered: bool = True,
    ks: tuple[int, ...] = (10, 20),
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """TxGNN-style per-disease ranking metrics."""
    by_group = defaultdict(set)
    for head, relation, tail in test_triples:
        by_group[(relation, task.node2id[tail])].add(task.node2id[head])
    score_cache = {}
    rows = []
    for (relation, disease_id), positives in sorted(by_group.items()):
        if (disease_id, relation) not in score_cache:
            score_cache[(disease_id, relation)] = np.asarray(
                score_head(disease_id, relation), dtype=np.float64
            )
        scores = score_cache[(disease_id, relation)]
        train_positives = set(task.filter_heads[(disease_id, relation)]) - positives
        if filtered:
            candidates = np.array(
                [node for node in candidate_drugs if node not in train_positives], dtype=np.int64
            )
        else:
            candidates = candidate_drugs
        truth = np.array([node in positives for node in candidates], dtype=np.int64)
        candidate_scores = scores[candidates]
        order = np.lexsort((truth, -candidate_scores))
        ordered_truth = truth[order]
        row = {
            "relation": relation,
            "disease": task.nodes[disease_id],
            "disease_name": task.name(disease_id),
            "n_positive": int(np.sum(truth)),
            "n_candidates": len(candidates),
            "auprc": average_precision_pessimistic(truth, candidate_scores),
        }
        for k in ks:
            top_truth = ordered_truth[:k]
            positive_positions = np.where(ordered_truth == 1)[0] + 1
            row[f"recall{k}"] = float(np.sum(top_truth) / np.sum(truth))
            row[f"mrr{k}"] = (
                float(1.0 / positive_positions[0])
                if positive_positions.size and positive_positions[0] <= k
                else 0.0
            )
            if np.sum(top_truth):
                precision = np.cumsum(top_truth) / np.arange(1, len(top_truth) + 1)
                row[f"ap{k}"] = float(np.sum(precision[top_truth == 1]) / np.sum(truth))
            else:
                row[f"ap{k}"] = 0.0
        rows.append(row)

    result = {"n_disease_relation_groups": len(rows)}
    metrics = ["auprc"]
    for k in ks:
        metrics.extend([f"recall{k}", f"mrr{k}", f"ap{k}"])
    for relation in sorted({row["relation"] for row in rows}):
        relation_rows = [row for row in rows if row["relation"] == relation]
        result[relation] = {
            metric: bootstrap_ci([row[metric] for row in relation_rows]) for metric in metrics
        }
    result["combined_relations"] = {
        metric: bootstrap_ci([row[metric] for row in rows]) for metric in metrics
    }
    pooled_truth = []
    pooled_scores = []
    for (relation, disease_id), positives in sorted(by_group.items()):
        scores = score_cache[(disease_id, relation)]
        train_positives = set(task.filter_heads[(disease_id, relation)]) - positives
        candidates = (
            np.array([node for node in candidate_drugs if node not in train_positives])
            if filtered
            else candidate_drugs
        )
        pooled_truth.extend([int(node in positives) for node in candidates])
        pooled_scores.extend(scores[candidates].tolist())
    result["pooled_auprc"] = average_precision_pessimistic(
        np.asarray(pooled_truth, dtype=np.int64), np.asarray(pooled_scores, dtype=np.float64)
    )
    return result, rows


class PrimeKGSimilarity:
    """Disease similarity with identical score construction in both directions."""

    def __init__(
        self,
        task: TaskData,
        relation: str = "indication",
        feature: str = "genes",
        adjacency_train1: sp.csr_matrix | None = None,
        train2: list[tuple[str, str, str]] | None = None,
    ):
        self.task = task
        self.relation = relation
        self.feature = feature
        self.adj_train1 = task.adj_train1 if adjacency_train1 is None else adjacency_train1
        train2 = task.train2 if train2 is None else train2
        sample = next((triple for triple in task.test if triple[1] == relation), None)
        if sample is None:
            sample = next((triple for triple in train2 if triple[1] == relation), None)
        if sample is None:
            raise ValueError(f"No relation {relation} in task {task.task_name}")
        self.drug_type = task.node_type[task.node2id[sample[0]]]
        self.disease_type = task.node_type[task.node2id[sample[2]]]
        self.drug_ids = task.type_to_indices[self.drug_type]
        self.disease_ids = task.type_to_indices[self.disease_type]
        self.donor_ids = np.array(
            sorted({task.node2id[tail] for head, rel, tail in train2 if rel == relation}),
            dtype=np.int64,
        )
        self.donor_position = {node: index for index, node in enumerate(self.donor_ids)}
        rows = []
        cols = []
        for head, rel, tail in train2:
            if rel == relation:
                rows.append(task.node2id[head])
                cols.append(self.donor_position[task.node2id[tail]])
        self.treatment = sp.csr_matrix(
            (np.ones(len(rows), dtype=np.float64), (rows, cols)),
            shape=(task.n_nodes, len(self.donor_ids)),
        )
        self.treatment.sum_duplicates()
        self.treatment.data[:] = 1.0
        background = self.adj_train1
        if feature == "genes":
            gene_type = self._gene_type(sample[0])
            gene_mask = np.zeros(task.n_nodes, dtype=np.float64)
            if gene_type is not None:
                gene_mask[task.type_to_indices[gene_type]] = 1.0
            background = background @ sp.diags(gene_mask)
        elif feature != "neighbors":
            raise ValueError(f"Unknown feature {feature}")
        self.background = background.tocsr()

    def _gene_type(self, sample_drug: str) -> str | None:
        info_path = self.task.task_dir / "entity_all_info.txt"
        if info_path.exists():
            with info_path.open("r", encoding="utf-8") as handle:
                next(handle, None)
                for line in handle:
                    parts = line.rstrip("\r\n").split("\t")
                    if len(parts) >= 5 and parts[3] == "gene/protein":
                        return parts[4]
        for head, _, tail in self.task.train1:
            if "protein" in head or "protein" in tail:
                continue
            del head, tail
        del sample_drug
        return None

    def weights(self, k: int | str = 10, binary: bool = False) -> sp.csr_matrix:
        """Return candidate-disease by donor-disease top-k weights."""
        if k == "all":
            k = len(self.donor_ids)
        if not isinstance(k, int) or k < 1:
            raise ValueError(f"Invalid k {k}")
        donor_background = self.background[self.donor_ids]
        rows = []
        cols = []
        data = []
        batch_size = 128
        for start in range(0, len(self.disease_ids), batch_size):
            candidate_batch = self.disease_ids[start : start + batch_size]
            overlap = (self.background[candidate_batch] @ donor_background.T).toarray()
            for local_row, disease_id in enumerate(candidate_batch):
                donor_column = self.donor_position.get(int(disease_id))
                if donor_column is not None:
                    overlap[local_row, donor_column] = 0.0
                positive = np.where(overlap[local_row] > 0)[0]
                if not positive.size:
                    continue
                if positive.size > k:
                    selected = positive[np.argsort(-overlap[local_row, positive])[:k]]
                else:
                    selected = positive
                rows.extend([int(disease_id)] * len(selected))
                cols.extend(selected.tolist())
                values = np.ones(len(selected)) if binary else overlap[local_row, selected]
                data.extend(values.tolist())
        matrix = sp.csr_matrix(
            (np.asarray(data, dtype=np.float64), (rows, cols)),
            shape=(self.task.n_nodes, len(self.donor_ids)),
        )
        return matrix

    def random_weights(self, seed: int, k: int = 10) -> sp.csr_matrix:
        rng = np.random.default_rng(seed)
        rows = []
        cols = []
        data = []
        for disease_id in self.disease_ids:
            own = self.donor_position.get(int(disease_id))
            choices = np.delete(self.donor_ids, own) if own is not None else self.donor_ids
            if not choices.size:
                continue
            selected_positions = rng.choice(
                len(choices), size=min(k, len(choices)), replace=False
            )
            selected = choices[selected_positions]
            rows.extend([int(disease_id)] * len(selected))
            cols.extend([self.donor_position[int(node)] for node in selected])
            data.extend([1.0] * len(selected))
        return sp.csr_matrix(
            (np.asarray(data), (rows, cols)),
            shape=(self.task.n_nodes, len(self.donor_ids)),
        )

    def scorers(self, weights: sp.csr_matrix) -> tuple[Callable, Callable]:
        head_matrix = (weights @ self.treatment.T).tocsr()
        tail_matrix = (self.treatment @ weights.T).tocsr()

        def score_head(disease_id: int, relation: str) -> np.ndarray:
            if relation != self.relation:
                return np.zeros(self.task.n_nodes, dtype=np.float64)
            return head_matrix[disease_id].toarray().ravel()

        def score_tail(drug_id: int, relation: str) -> np.ndarray:
            if relation != self.relation:
                return np.zeros(self.task.n_nodes, dtype=np.float64)
            return tail_matrix[drug_id].toarray().ravel()

        return score_tail, score_head


def degree_scorers(degree: np.ndarray) -> tuple[Callable, Callable]:
    return lambda head, relation: degree, lambda tail, relation: degree


def relation_drug_candidates(task: TaskData, split: str, relation: str) -> np.ndarray:
    """Read the full cached TxGNN graph for same-relation drug candidates."""
    import csv

    if split in {"random", "alzheimers"}:
        path = EXT_DIR / "primekg_work" / "data" / "kg_directed.csv"
    else:
        path = EXT_DIR / "primekg_work" / "data" / f"{split}_kg" / "kg_directed.csv"
    drugs = set()
    with path.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            if row["relation"] != relation:
                continue
            for prefix in ("x", "y"):
                if row[f"{prefix}_type"] == "drug":
                    node_id = normalize_node_id(row[f"{prefix}_id"])
                    node = task.node_id_to_node.get(node_id)
                    if node is not None:
                        drugs.add(node)
    return np.array(sorted(task.ids(drugs)), dtype=np.int64)


def double_edge_shuffle(
    triples: list[tuple[str, str, str]],
    relations: Iterable[str],
    seed: int,
    swap_multiplier: int = 10,
) -> tuple[list[tuple[str, str, str]], dict[str, Any]]:
    """Shuffle within relations while preserving directed endpoint degrees."""
    rng = np.random.default_rng(seed)
    relation_set = set(relations)
    result = list(triples)
    audit = {"seed": seed, "relations": {}}
    for relation in sorted(relation_set):
        indices = [index for index, triple in enumerate(result) if triple[1] == relation]
        edges = [(result[index][0], result[index][2]) for index in indices]
        edge_set = set(edges)
        target = swap_multiplier * len(edges)
        accepted = 0
        attempts = 0
        max_attempts = max(1000, target * 100)
        while accepted < target and attempts < max_attempts and len(edges) >= 2:
            attempts += 1
            first, second = rng.choice(len(edges), size=2, replace=False)
            head_a, tail_a = edges[first]
            head_c, tail_c = edges[second]
            new_a = (head_a, tail_c)
            new_c = (head_c, tail_a)
            if head_a == tail_c or head_c == tail_a:
                continue
            if new_a in edge_set or new_c in edge_set:
                continue
            edge_set.remove(edges[first])
            edge_set.remove(edges[second])
            edge_set.add(new_a)
            edge_set.add(new_c)
            edges[first] = new_a
            edges[second] = new_c
            accepted += 1
        if accepted < target:
            raise RuntimeError(
                f"Shuffle failed for {relation}: {accepted} accepted of {target} required"
            )
        for index, edge in zip(indices, edges, strict=True):
            result[index] = (edge[0], relation, edge[1])
        audit["relations"][relation] = {
            "edges": len(edges),
            "accepted_swaps": accepted,
            "attempts": attempts,
            "unique_edges": len(edge_set),
        }
    return result, audit


def degree_signature(triples: list[tuple[str, str, str]], relations: Iterable[str]) -> dict:
    relation_set = set(relations)
    out_degree = defaultdict(int)
    in_degree = defaultdict(int)
    for head, relation, tail in triples:
        if relation in relation_set:
            out_degree[(relation, head)] += 1
            in_degree[(relation, tail)] += 1
    return {"out": dict(out_degree), "in": dict(in_degree)}


def evaluate_synleth(
    task: TaskData,
    score_fn: Callable[[int], np.ndarray],
    ks: tuple[int, ...] = (10, 20, 50),
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Evaluate symmetric SL triples and the KR4SL per-query-gene protocol."""
    gene_type = task.node_type[task.node2id[task.test[0][0]]]
    candidates = task.type_to_indices[gene_type]
    candidate_set = set(candidates.tolist())
    known_all = defaultdict(set)
    for split in (task.train1, task.train2, task.valid, task.test):
        for head, relation, tail in split:
            if relation == "SL_GsG":
                head_id = task.node2id[head]
                tail_id = task.node2id[tail]
                known_all[head_id].add(tail_id)
                known_all[tail_id].add(head_id)
    test_positives = defaultdict(set)
    for head, relation, tail in task.test:
        if relation == "SL_GsG":
            head_id = task.node2id[head]
            tail_id = task.node2id[tail]
            test_positives[head_id].add(tail_id)
            test_positives[tail_id].add(head_id)
    raw_rows = []
    gene_rows = []
    for query in sorted(test_positives):
        scores = np.asarray(score_fn(query), dtype=np.float64)
        positives = sorted(test_positives[query])
        masked = list((known_all[query] | {query}) & candidate_set)
        work = scores.copy()
        work[masked] = -np.inf
        negative_scores = work[candidates]
        filtered_ranks = []
        unfiltered_ranks = []
        for positive in positives:
            filtered_rank = float(np.sum(negative_scores >= scores[positive]) + 1)
            unfiltered_rank = float(
                np.sum(scores[candidates[candidates != positive]] >= scores[positive]) + 1
            )
            filtered_ranks.append(filtered_rank)
            unfiltered_ranks.append(unfiltered_rank)
            raw_rows.append(
                {
                    "query": task.nodes[query],
                    "positive": task.nodes[positive],
                    "filtered_rank": filtered_rank,
                    "unfiltered_rank": unfiltered_rank,
                }
            )
        filtered_array = np.asarray(filtered_ranks)
        sorted_ranks = np.sort(filtered_array)
        gene_row = {
            "query": task.nodes[query],
            "n_positive": len(positives),
            "mrr": float(np.mean(1.0 / filtered_array)),
        }
        for k in ks:
            exact_positions = sorted_ranks + np.arange(len(sorted_ranks))
            in_top = exact_positions <= k
            gene_row[f"hits{k}"] = float(np.mean(filtered_array <= k))
            gene_row[f"recall{k}"] = float(np.sum(in_top) / len(positives))
            gene_row[f"precision{k}"] = float(np.sum(in_top) / k)
            if np.any(in_top):
                positions = exact_positions[in_top]
                dcg = float(np.sum(1.0 / np.log2(positions + 1.0)))
            else:
                dcg = 0.0
            ideal_count = min(len(positives), k)
            idcg = float(np.sum(1.0 / np.log2(np.arange(1, ideal_count + 1) + 1.0)))
            gene_row[f"ndcg{k}"] = dcg / idcg if idcg else 0.0
        gene_rows.append(gene_row)
    filtered_all = [row["filtered_rank"] for row in raw_rows]
    unfiltered_all = [row["unfiltered_rank"] for row in raw_rows]
    result = {
        "n_query_genes": len(gene_rows),
        "n_directed_test_queries": len(raw_rows),
        "n_candidates": len(candidates),
        "symmetric_triple_filtered": summarize_rank_array(filtered_all),
        "symmetric_triple_unfiltered": summarize_rank_array(unfiltered_all),
        "kr4sl_per_gene_filtered": {},
    }
    metric_names = ["mrr"] + [
        f"{prefix}{k}"
        for k in ks
        for prefix in ("hits", "recall", "precision", "ndcg")
    ]
    for metric in metric_names:
        result["kr4sl_per_gene_filtered"][metric] = bootstrap_ci(
            [row[metric] for row in gene_rows]
        )
    return result, raw_rows


def elapsed(start: float) -> float:
    return time.time() - start
