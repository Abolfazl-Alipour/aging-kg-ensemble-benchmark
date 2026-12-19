#!/usr/bin/env python3
"""Rev71 CPU analysis: unpruned primary ensemble + frozen secondary ensemble.

Two single-arm evaluations reusing the published ensemble code
(code/ensemble/robust_method.py) with no setting changes:

1. unpruned_primary: the 13 primary units with prune_excluded=False.
   Feature construction reads the full background graph (train1.txt,
   1,431,945 edges, byte-identical across exports), the same graph
   BioPathNet and personalized PageRank read. The published ensemble
   dropped exclusion-list nodes (cluster mates, stripped ancestors,
   stripped siblings) from term matrices, gene-degree subtraction, and
   phenotype IDF counts. Supervision (train2 eligible training diseases),
   candidate universe, known-positive filtering, pessimistic-tie grading,
   hyperparameters, seeds, and the equal percentile-rank average of
   gradient boosting + matrix factorization + phenotype-similarity voting
   are unchanged.
2. frozen_secondary: the 16 secondary units with the published
   construction exactly as-is (prune_excluded=True).

A third mode, pruned_primary_check, reruns one primary unit with the
published construction through this single-arm path so its per-seed
values can be checked digit-for-digit against the released
results/ensemble/ tables before the unpruned numbers are trusted.

Inputs: rebuilt exports under $BENCH_WORK/exports (default repo/work,
created by ./reproduce.sh --stage exports) and degree/PageRank baseline
vectors under $BENCH_WORK/outputs/baselines (stage baselines) or, if
absent there, the released artifacts/baselines/ copies.

Usage:
  rev71_run_unit.py --mode unpruned_primary --unit mondo:0010196 --out unit.json
  rev71_run_unit.py --all --workers 2 --out-dir results/rev71/units
Completed unit JSON files are reused on rerun; delete to recompute.
"""
import argparse
import gc
import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import robust_method as rm  # noqa: E402

SEEDS = [20261216, 20261217, 20261218, 20261219, 20261220]
PRIMARY = [
    "mondo:0010196", "mondo:0008310", "mondo:0011913", "mondo:0012853",
    "mondo:0014157", "mondo:0957576", "mondo:0008199", "mondo:0007669",
    "mondo:0010785", "mondo:0012192", "mondo:0012522", "mondo:0100164",
    "mondo:0100165",
]
# Secondary order matches results/consensus/consensus_results.json.
SECONDARY = [
    "mondo:0007088", "mondo:0011150", "mondo:0014527", "mondo:0013523",
    "orphanet:75496", "mondo:0000828", "mondo:0017279", "mondo:0100087",
    "mondo:0015140", "mondo:0018911", "mondo:0020525", "mondo:0012480",
    "mondo:0030089", "efo:0005422", "mondo:0018203", "mondo:0019321",
]
MODES = {
    "unpruned_primary": (PRIMARY, False),
    "frozen_secondary": (SECONDARY, True),
    "pruned_primary_check": (PRIMARY, True),
}


def resolve_baselines():
    """Prefer regenerated baselines in $BENCH_WORK; fall back to artifacts."""
    probe = "mondo__0010196_keep_disphe.npz"
    if (rm.BASELINES / probe).is_file():
        return str(rm.BASELINES)
    artifacts = REPO / "artifacts" / "baselines"
    if (artifacts / probe).is_file():
        rm.BASELINES = artifacts
        return str(artifacts)
    raise SystemExit(
        f"baseline vectors not found in {rm.BASELINES} or {artifacts}; "
        "run ./reproduce.sh --stage baselines first")


def run_unit(bg, mode, unit, seeds=SEEDS):
    units, prune = MODES[mode]
    assert unit in units, (mode, unit)
    t0 = time.time()
    ud = rm.UnitData(bg, unit, drop_disclosed=False, no_gene_hp=False,
                     prune_excluded=prune)
    nd = len(ud.diseases)
    tqi = nd
    static = ud.static_features()
    donor_feats, vote, vote_j = ud.donor_features(
        np.ones(nd, dtype=bool))
    stack = ud.feature_stack(static, donor_feats)
    build_sec = time.time() - t0

    # Audit of what pruning would have removed for this unit, computed
    # from the background graph and the exclusion list either way.
    excl = set(ud.exclusions) - {unit}
    degree_subtractions = 0
    touching = {}
    for node in excl:
        genes = bg.edges_touching.get(node, ())
        if genes:
            touching[node] = len(genes)
            degree_subtractions += len(genes)
    excl_with_phe = [x for x in excl if bg.disease_phe.get(x)]
    audit = {
        "prune_excluded": prune,
        "n_exclusions_excl_target": len(excl),
        "n_drop_nodes_applied": len(ud.drop_nodes),
        "excluded_nodes_touching_genes": touching,
        "gene_degree_subtractions_if_pruned": degree_subtractions,
        "excluded_with_phenotype_profile": len(excl_with_phe),
        "phenotype_edges_excluded_from_idf_if_pruned": int(
            sum(len(bg.disease_phe[x]) for x in excl_with_phe)),
        "hp_idf_n_bg_applied": int(ud.hp_idf_n_bg),
        "diseases_with_phenotype_profile_total": len(bg.disease_phe),
        "H_nnz": int(ud.H.nnz), "GO_nnz": int(ud.GO.nnz),
        "REACT_nnz": int(ud.REACT.nnz), "Q_nnz": int(ud.Q.nnz),
        "n_hp_terms": len(ud.hp_terms), "n_go_terms": len(ud.go_terms),
        "n_react_terms": len(ud.react_terms),
        "gene_degree_sum": float(ud.gene_degree.sum()),
        "gene_degree_max": float(ud.gene_degree.max()),
    }

    deterministic = {
        "degree_saved": ud.degree_saved,
        "ppr_saved": ud.ppr_saved,
        "consensus_saved": (rm.percentile_ranks(ud.degree_saved)
                            + rm.percentile_ranks(ud.ppr_saved)) / 2.0,
        "supcount_only": ud.supcount.astype(float),
    }
    checks = {m: rm.grade(s, ud.gene_index, ud.known, ud.test)
              for m, s in deterministic.items()}

    methods_by_seed = {}
    row_hashes = {}
    timings = {"build_sec": build_sec}
    for seed in seeds:
        t_seed = time.time()
        gbm, n_rows, n_pos, hashes = rm.fit_predict_gbm(stack, ud, seed)
        mf = rm.mf_scores_target(ud, seed)
        ensemble = (rm.percentile_ranks(gbm) + rm.percentile_ranks(mf)
                    + rm.percentile_ranks(vote[tqi])) / 3.0
        scores = {
            "ensemble": ensemble, "gbm": gbm, "mf_pheno": mf,
            "vote_cosine": vote[tqi], "vote_jaccard": vote_j[tqi],
        }
        methods_by_seed[str(seed)] = {
            m: rm.grade(s, ud.gene_index, ud.known, ud.test)
            for m, s in scores.items()}
        row_hashes[str(seed)] = hashes
        timings[f"seed{seed}_sec"] = time.time() - t_seed
        timings[f"seed{seed}_train_rows"] = n_rows
        timings[f"seed{seed}_train_pos"] = n_pos
        rm.log(f"{mode} {unit} seed {seed} ensemble_mrr="
               f"{methods_by_seed[str(seed)]['ensemble']['mrr']:.6f} "
               f"({timings[f'seed{seed}_sec']:.1f}s)")

    meta = {
        "mode": mode, "unit": unit, "name": ud.name,
        "tier": ud.strip.get("tier"), "cluster": ud.cluster,
        "cluster_mates_withheld": ud.strip["cluster_mates_withheld"],
        "export_dir": ud.export_name, "n_candidates": ud.n_genes,
        "n_known": len(ud.known), "n_test": len(ud.test),
        "n_valid": len(ud.valid),
        "target_train2_rows": ud.target_train2_rows,
        "exclusions_count": len(ud.exclusions),
        "n_disclosed_band": len(ud.disclosed),
        "eligible_donor_count": nd,
        "target_phenotype_count": int(ud.phe_count[tqi]),
        "audit": audit,
        "deterministic_checks": checks,
        "methods_by_seed": methods_by_seed,
        "row_hashes": row_hashes,
        "timings": timings,
        "unit_total_sec": time.time() - t0,
    }
    del ud, static, donor_feats, stack, vote, vote_j
    gc.collect()
    return meta


def unit_path(out_dir, mode, unit):
    return Path(out_dir) / f"{mode}__{unit.replace(':', '__')}.json"


def part_ok(path, mode, unit):
    if not path.is_file():
        return False
    try:
        data = json.loads(path.read_text())
    except (OSError, json.JSONDecodeError):
        return False
    return data.get("mode") == mode and data.get("unit") == unit


def run_all(out_dir, workers, modes):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    logs_dir = out_dir / "logs"
    logs_dir.mkdir(exist_ok=True)
    jobs = [(mode, unit) for mode in modes for unit in MODES[mode][0]]
    todo = [(m, u) for m, u in jobs if not part_ok(unit_path(out_dir, m, u), m, u)]
    done = [j for j in jobs if j not in todo]
    if done:
        print(f"[rev71] reusing {len(done)} completed units", flush=True)
    t0 = time.time()
    running, queue, failed = {}, list(todo), []
    while queue or running:
        while queue and len(running) < workers:
            mode, unit = queue.pop(0)
            part = unit_path(out_dir, mode, unit)
            log_path = logs_dir / f"{mode}__{unit.replace(':', '__')}.log"
            cmd = [sys.executable, str(Path(__file__).resolve()),
                   "--mode", mode, "--unit", unit, "--out", str(part)]
            print(f"[rev71] start {mode} {unit}", flush=True)
            log_f = open(log_path, "w")
            proc = subprocess.Popen(cmd, stdout=log_f,
                                    stderr=subprocess.STDOUT,
                                    env=os.environ.copy())
            running[proc] = (mode, unit, log_f)
        time.sleep(2)
        for proc in list(running):
            rc = proc.poll()
            if rc is None:
                continue
            mode, unit, log_f = running.pop(proc)
            log_f.close()
            print(f"[rev71] {mode} {unit} exit {rc} "
                  f"({time.time() - t0:.0f}s elapsed)", flush=True)
            if rc != 0 or not part_ok(unit_path(out_dir, mode, unit), mode, unit):
                failed.append((mode, unit))
    print(json.dumps({"rev71_jobs": len(jobs), "failed": failed,
                      "total_sec": time.time() - t0}), flush=True)
    return 1 if failed else 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=sorted(MODES))
    ap.add_argument("--unit")
    ap.add_argument("--out")
    ap.add_argument("--all", action="store_true",
                    help="run unpruned_primary + frozen_secondary")
    ap.add_argument("--modes", nargs="*", default=None,
                    help="modes for --all (default both rev71 modes)")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--out-dir", default=str(REPO / "results" / "rev71" / "units"))
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        print(json.dumps(rm.selftest()))
        return 0
    if args.all:
        modes = args.modes or ["unpruned_primary", "frozen_secondary"]
        return run_all(args.out_dir, max(1, args.workers), modes)
    if not (args.mode and args.unit and args.out):
        ap.error("single-unit run needs --mode, --unit, --out")
    baselines = resolve_baselines()
    t0 = time.time()
    bg = rm.Background(rm.EXPORTS / "mondo__0010196_keep_disphe" / "train1.txt")
    assert bg.disease_gene_assoc_in_train1 == 0
    assert bg.n_edges == 1431945, bg.n_edges
    row = run_unit(bg, args.mode, args.unit)
    row["config"] = {
        "seeds": SEEDS, "gbm_params": rm.GBM_PARAMS,
        "neg_per_pos": rm.NEG_PER_POS, "pos_cap_per_disease": rm.POS_CAP,
        "mf_rank": rm.MF_RANK, "mf_alpha": rm.MF_ALPHA,
        "overlap_mask_threshold": rm.OVERLAP_MASK,
        "feature_names": rm.FEATURE_NAMES,
        "ensemble": "equal percentile-rank average of GBM, MF, vote_cosine",
        "exports_dir": str(rm.EXPORTS), "baselines_dir": baselines,
        "background_train1_edges": bg.n_edges,
        "background_load_sec": bg.load_sec,
        "thread_env": {k: os.environ.get(k) for k in (
            "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")},
    }
    row["total_sec"] = time.time() - t0
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(row, indent=1, sort_keys=True) + "\n")
    print(json.dumps({"rev71_output": str(out), "mode": args.mode,
                      "unit": args.unit, "total_sec": row["total_sec"]}),
          flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
