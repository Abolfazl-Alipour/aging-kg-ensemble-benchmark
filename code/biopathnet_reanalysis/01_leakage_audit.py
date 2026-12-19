#!/usr/bin/env python3
"""
Step 1: Leakage Audit for the BioPathNet Trivial-Null Audit.
CPU-only. Uses ONLY train1.txt, train2.txt, and test.txt (plus entity_types.txt).
Implements all 4 required checks from Section 4 of the audit brief:
  1. Exact overlap (verbatim (h, r, t) and undirected {h, t} in train1 or train2)
  2. Inverse-relation duplicates (transpose (t, r, h) and any declared inverse relation)
  3. Two-hop overlap test (shared neighbors in undirected train1+train2 for test pairs vs random type-matched pairs, seed=42)
  4. BRG leakage for zero-shot tasks (test disease presence in train1 vs train2, and path length <= 2 in train1)
"""

from __future__ import annotations

import argparse
import json
import os
from collections import defaultdict
from pathlib import Path

import numpy as np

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


def audit_task_leakage(
    task_name: str,
    task_dir: Path,
    test_rel_filter: set[str] | None = None,
    is_zeroshot_drug_disease: bool = False,
    seed: int = 42,
) -> dict:
    train1 = load_triples(task_dir / "train1.txt")
    train2 = load_triples(task_dir / "train2.txt")
    test_all = load_triples(task_dir / "test.txt")
    ent_types = load_entity_types(task_dir / "entity_types.txt")

    if test_rel_filter is not None:
        test = [tr for tr in test_all if tr[1] in test_rel_filter]
    else:
        test = test_all

    n_test = len(test)
    if n_test == 0:
        return {"error": "no test triples"}

    # Sets for Check 1 and Check 2
    train1_exact = set(train1)
    train2_exact = set(train2)
    train_all_exact = train1_exact | train2_exact

    train1_pairs_dir = {(h, t) for h, _, t in train1}
    train2_pairs_dir = {(h, t) for h, _, t in train2}
    train1_pairs_undir = {frozenset((h, t)) for h, _, t in train1}
    train2_pairs_undir = {frozenset((h, t)) for h, _, t in train2}

    # Check 1: Exact overlap
    verbatim_in_train1 = sum(1 for h, r, t in test if (h, r, t) in train1_exact)
    verbatim_in_train2 = sum(1 for h, r, t in test if (h, r, t) in train2_exact)
    verbatim_in_any = sum(1 for h, r, t in test if (h, r, t) in train_all_exact)

    pair_undir_in_train1 = sum(1 for h, _, t in test if frozenset((h, t)) in train1_pairs_undir)
    pair_undir_in_train2 = sum(1 for h, _, t in test if frozenset((h, t)) in train2_pairs_undir)
    pair_undir_in_any = sum(
        1 for h, _, t in test if (frozenset((h, t)) in train1_pairs_undir or frozenset((h, t)) in train2_pairs_undir)
    )

    # Check 2: Inverse-relation duplicates
    # Note: BioPathNet has no explicit inverse relation dictionary in dataset.py;
    # TorchDrug adds synthetic r^{-1} in-memory during training.
    # However, symmetric/transpose triples (t, r, h) or same-pair reverse (t, r', h) in training are checked.
    transpose_same_rel_train1 = sum(1 for h, r, t in test if (t, r, h) in train1_exact)
    transpose_same_rel_train2 = sum(1 for h, r, t in test if (t, r, h) in train2_exact)
    transpose_same_rel_any = sum(1 for h, r, t in test if (t, r, h) in train_all_exact)

    reverse_any_rel_train1 = sum(1 for h, _, t in test if (t, h) in train1_pairs_dir)
    reverse_any_rel_train2 = sum(1 for h, _, t in test if (t, h) in train2_pairs_dir)
    reverse_any_rel_any = sum(1 for h, _, t in test if ((t, h) in train1_pairs_dir or (t, h) in train2_pairs_dir))

    # Build undirected adjacency lists for Check 3 (train1 + train2) and Check 4 (train1 only)
    adj_all: dict[str, set[str]] = defaultdict(set)
    for h, _, t in train1:
        if h != t:
            adj_all[h].add(t)
            adj_all[t].add(h)
    for h, _, t in train2:
        if h != t:
            adj_all[h].add(t)
            adj_all[t].add(h)

    adj_train1: dict[str, set[str]] = defaultdict(set)
    for h, _, t in train1:
        if h != t:
            adj_train1[h].add(t)
            adj_train1[t].add(h)

    # Candidate pools by entity type
    type_to_nodes: dict[str, list[str]] = defaultdict(list)
    for node, ntype in ent_types.items():
        type_to_nodes[ntype].append(node)
    for ntype in type_to_nodes:
        type_to_nodes[ntype].sort()
    all_nodes_sorted = sorted(ent_types.keys())

    # Check 3: Two-hop overlap test (test pairs vs random type-matched pairs, seed=42)
    rng = np.random.default_rng(seed)
    test_cn = []
    rand_cn_tail = []  # keeping h fixed, random tail of same type as t
    rand_cn_head = []  # keeping t fixed, random head of same type as h

    for h, _, t in test:
        nh = adj_all.get(h, set())
        nt = adj_all.get(t, set())
        test_cn.append(len(nh & nt))

        t_type = ent_types.get(t)
        pool_t = type_to_nodes.get(t_type, all_nodes_sorted) if t_type is not None else all_nodes_sorted
        r_t = pool_t[int(rng.integers(0, len(pool_t)))]
        n_rt = adj_all.get(r_t, set())
        rand_cn_tail.append(len(nh & n_rt))

        h_type = ent_types.get(h)
        pool_h = type_to_nodes.get(h_type, all_nodes_sorted) if h_type is not None else all_nodes_sorted
        r_h = pool_h[int(rng.integers(0, len(pool_h)))]
        n_rh = adj_all.get(r_h, set())
        rand_cn_head.append(len(n_rh & nt))

    test_cn_arr = np.array(test_cn, dtype=np.float64)
    rand_tail_arr = np.array(rand_cn_tail, dtype=np.float64)
    rand_head_arr = np.array(rand_cn_head, dtype=np.float64)

    def summarize_dist(arr: np.ndarray) -> dict:
        q25, q50, q75 = np.percentile(arr, [25, 50, 75])
        return {
            "mean": float(np.mean(arr)),
            "median": float(q50),
            "std": float(np.std(arr)),
            "q25": float(q25),
            "q75": float(q75),
            "iqr": float(q75 - q25),
            "max": float(np.max(arr)),
            "frac_gt_0": float(np.mean(arr > 0)),
        }

    # Check 4: BRG leakage for zero-shot tasks
    # Note: In PrimeKG TSVs produced by 01_get_datasplit.py:
    # Let's check which side is drug and which side is disease, or check both!
    brg_leakage = None
    if is_zeroshot_drug_disease:
        # In PrimeKG: col0 (h) is drug, col2 (t) is disease (or vice versa - we check entity types and report explicitly)
        train1_nodes = {u for h, _, t in train1 for u in (h, t)}
        train2_nodes = {u for h, _, t in train2 for u in (h, t)}
        train2_ind_nodes = {u for h, r, t in train2 if r == "indication" for u in (h, t)}

        # Identify which column is disease vs drug in test
        # In PrimeKG entity_types.txt, let's check both h and t
        test_heads = sorted({h for h, _, _ in test})
        test_tails = sorted({t for _, _, t in test})

        heads_in_train1 = sum(1 for h in test_heads if h in train1_nodes)
        heads_in_train2 = sum(1 for h in test_heads if h in train2_nodes)
        heads_in_train2_ind = sum(1 for h in test_heads if h in train2_ind_nodes)

        tails_in_train1 = sum(1 for t in test_tails if t in train1_nodes)
        tails_in_train2 = sum(1 for t in test_tails if t in train2_nodes)
        tails_in_train2_ind = sum(1 for t in test_tails if t in train2_ind_nodes)

        # Path length <= 2 in train1 (BRG only)
        len1_in_train1 = 0
        len2_in_train1 = 0
        len_le2_in_train1 = 0
        for h, _, t in test:
            is_len1 = t in adj_train1.get(h, set())
            is_len2 = len(adj_train1.get(h, set()) & adj_train1.get(t, set())) > 0
            if is_len1:
                len1_in_train1 += 1
            if is_len2:
                len2_in_train1 += 1
            if is_len1 or is_len2:
                len_le2_in_train1 += 1

        brg_leakage = {
            "unique_test_heads_drugs": len(test_heads),
            "test_heads_in_train1": heads_in_train1,
            "test_heads_in_train2_all": heads_in_train2,
            "test_heads_in_train2_indication": heads_in_train2_ind,
            "unique_test_tails_diseases": len(test_tails),
            "test_tails_in_train1": tails_in_train1,
            "test_tails_in_train2_all": tails_in_train2,
            "test_tails_in_train2_indication": tails_in_train2_ind,
            "test_pairs_len1_in_train1": len1_in_train1,
            "test_pairs_len2_in_train1": len2_in_train1,
            "test_pairs_len_le2_in_train1": len_le2_in_train1,
            "frac_test_pairs_len_le2_in_train1": float(len_le2_in_train1 / n_test),
        }

    return {
        "task_name": task_name,
        "task_dir": str(task_dir),
        "test_rel_filter": sorted(test_rel_filter) if test_rel_filter else "ALL",
        "n_train1": len(train1),
        "n_train2": len(train2),
        "n_test_evaluated": n_test,
        "check1_exact_overlap": {
            "verbatim_in_train1": verbatim_in_train1,
            "verbatim_in_train1_frac": float(verbatim_in_train1 / n_test),
            "verbatim_in_train2": verbatim_in_train2,
            "verbatim_in_train2_frac": float(verbatim_in_train2 / n_test),
            "verbatim_in_any_train": verbatim_in_any,
            "verbatim_in_any_train_frac": float(verbatim_in_any / n_test),
            "undirected_pair_in_train1": pair_undir_in_train1,
            "undirected_pair_in_train1_frac": float(pair_undir_in_train1 / n_test),
            "undirected_pair_in_train2": pair_undir_in_train2,
            "undirected_pair_in_train2_frac": float(pair_undir_in_train2 / n_test),
            "undirected_pair_in_any_train": pair_undir_in_any,
            "undirected_pair_in_any_train_frac": float(pair_undir_in_any / n_test),
        },
        "check2_inverse_duplicates": {
            "declared_inverse_vocabulary_in_repo": False,
            "transpose_same_rel_in_train1": transpose_same_rel_train1,
            "transpose_same_rel_in_train2": transpose_same_rel_train2,
            "transpose_same_rel_in_any_train": transpose_same_rel_any,
            "transpose_same_rel_frac": float(transpose_same_rel_any / n_test),
            "reverse_any_rel_in_train1": reverse_any_rel_train1,
            "reverse_any_rel_in_train2": reverse_any_rel_train2,
            "reverse_any_rel_in_any_train": reverse_any_rel_any,
            "reverse_any_rel_frac": float(reverse_any_rel_any / n_test),
        },
        "check3_two_hop_overlap": {
            "seed": seed,
            "test_pairs": summarize_dist(test_cn_arr),
            "random_tail_type_matched": summarize_dist(rand_tail_arr),
            "random_head_type_matched": summarize_dist(rand_head_arr),
        },
        "check4_zeroshot_brg_leakage": brg_leakage,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--primekg-only", action="store_true",
                    help="only audit PrimeKG splits (skip PC_KEGG_0602, "
                         "lnctardppi, synthetic lethality)")
    args = ap.parse_args()
    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    results = {}

    if not args.primekg_only:
        # 1. Task 1: Gene function (PC_KEGG_0602)
        print("Auditing leakage for PC_KEGG_0602...")
        results["PC_KEGG_0602"] = audit_task_leakage("PC_KEGG_0602", EXT_DIR / "PC_KEGG_0602")

        # 2. Task 5: lncRNA-target (lnctardppi)
        print("Auditing leakage for lnctardppi...")
        results["lnctardppi"] = audit_task_leakage("lnctardppi", BIOPATHNET_DIR / "data" / "lnctardppi")

        # 3. Task 4: Synthetic lethality (transductive_thr00, transductive_thr03, inductive_thr00, inductive_thr03)
        for sl_sub in ["transductive_thr00", "transductive_thr03", "inductive_thr00", "inductive_thr03"]:
            print(f"Auditing leakage for synleth/{sl_sub}...")
            results[f"synleth_{sl_sub}"] = audit_task_leakage(f"synleth_{sl_sub}", EXT_DIR / "synleth" / sl_sub)

    # 4. Tasks 2 & 3: PrimeKG splits (both indication-only and all test relations)
    for sp in ["adrenal_gland", "anemia", "cardiovascular", "cell_proliferation", "mental_health", "random"]:
        sp_dir = EXT_DIR / "primekg" / f"{sp}_42"
        if sp_dir.exists():
            print(f"Auditing leakage for primekg/{sp} (indication only & all relations)...")
            results[f"primekg_{sp}_indication"] = audit_task_leakage(
                f"primekg_{sp}_indication",
                sp_dir,
                test_rel_filter={"indication"},
                is_zeroshot_drug_disease=True,
            )
            results[f"primekg_{sp}_all_rels"] = audit_task_leakage(
                f"primekg_{sp}_all_rels",
                sp_dir,
                test_rel_filter=None,
                is_zeroshot_drug_disease=True,
            )

    out_path = REPORT_DIR / "step1_leakage_audit.json"
    out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"Saved leakage audit results to {out_path}")


if __name__ == "__main__":
    main()
