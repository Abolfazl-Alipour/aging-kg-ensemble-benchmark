#!/usr/bin/env python3
"""Baselines, grading, and aggregates for the benchmark common-protocol regrade."""
import argparse
import csv
import hashlib
import json
import os
import resource
import time
from collections import Counter
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy import stats as scipy_stats

REPO = Path(__file__).resolve().parents[2]
WORK = Path(os.environ.get("BENCH_WORK", REPO / "work")).expanduser()
if not WORK.is_absolute():
    WORK = (Path.cwd() / WORK).resolve()
ROOT = REPO
EXPORTS = WORK / "exports"
CKPT = WORK / "checkpoints" / "persist"
OUT = WORK / "outputs"
PINNED = REPO / "artifacts" / "pinned_genes_17448.txt"

PRIMARY = [
    "mondo:0010196", "mondo:0008310", "mondo:0011913", "mondo:0012853",
    "mondo:0014157", "mondo:0957576", "mondo:0008199", "mondo:0007669",
    "mondo:0010785", "mondo:0012192", "mondo:0012522", "mondo:0100164",
    "mondo:0100165",
]
SECONDARY = [
    "mondo:0007088", "mondo:0011150", "mondo:0014527", "mondo:0013523",
    "orphanet:75496", "mondo:0000828", "mondo:0017279", "mondo:0100087",
    "mondo:0015140", "mondo:0018911", "mondo:0020525", "mondo:0012480",
    "mondo:0030089", "efo:0005422", "mondo:0018203", "mondo:0019321",
]
SHUFFLE = [
    ("mondo:0010196", "across_disease"), ("mondo:0010196", "within_disease"),
    ("mondo:0008310", "across_disease"), ("mondo:0008310", "within_disease"),
    ("mondo:0007669", "across_disease"), ("mondo:0007669", "within_disease"),
]


def peak_rss_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def unit_dir(unit):
    return unit.replace(":", "__") + "_keep_disphe"


def inventory():
    rows = []
    for unit in PRIMARY:
        for seed in (1337, 1339, 5027):
            tag = "" if seed == 1337 else f"_seed{seed}"
            rows.append({
                "set": "primary", "unit": unit, "seed": seed, "mode": "",
                "export_dir": unit_dir(unit),
                "checkpoint": f"checkpoints_wave1/{unit.replace(':', '__')}_keep{tag}_pass1.pth",
                "key": f"primary__{unit.replace(':', '__')}__seed{seed}",
            })
    for unit in SECONDARY:
        d = unit_dir(unit)
        rows.append({
            "set": "secondary", "unit": unit, "seed": 1337, "mode": "",
            "export_dir": d,
            "checkpoint": f"checkpoints_wave2_secondary/{d}_pass1.pth",
            "key": f"secondary__{unit.replace(':', '__')}__seed1337",
        })
    for unit, mode in SHUFFLE:
        d = f"{unit.replace(':', '__')}_keep_shuffle_{mode}"
        rows.append({
            "set": "shuffle", "unit": unit, "seed": 1337, "mode": mode,
            "export_dir": d,
            "checkpoint": f"checkpoints_shuffle_controls/{d}_pass1.pth",
            "key": f"shuffle__{unit.replace(':', '__')}__{mode}__seed1337",
        })
    return rows


def read_triples(path):
    rows = []
    with open(path, newline="") as f:
        for parts in csv.reader(f, delimiter="\t"):
            if len(parts) >= 3:
                rows.append((parts[0], parts[1], parts[2]))
    return rows


def export_genes(export_dir):
    entities = export_dir / "entities.txt"
    if entities.exists():
        genes = []
        with open(entities) as f:
            for line in f:
                tok = line.strip()
                if tok.startswith("ensembl:"):
                    genes.append(tok)
        return genes
    # Shuffle exports have no entities.txt. Reconstruct dataset vocabulary
    # order exactly as the biomedical loader does: first appearance while
    # scanning train1, train2, valid, test in that order.
    seen = set()
    genes = []
    for fname in ("train1.txt", "train2.txt", "valid.txt", "test.txt"):
        for src, _, dst in read_triples(export_dir / fname):
            for tok in (src, dst):
                if tok.startswith("ensembl:") and tok not in seen:
                    seen.add(tok)
                    genes.append(tok)
    return genes


def compute_baselines(export_name, unit):
    t0 = time.perf_counter()
    export_dir = EXPORTS / export_name
    train = read_triples(export_dir / "train1.txt") + read_triples(export_dir / "train2.txt")
    degree = Counter()
    nodes_set = set()
    for s, _, d in train:
        degree[s] += 1
        degree[d] += 1
        nodes_set.add(s)
        nodes_set.add(d)
    nodes = sorted(nodes_set)
    idx = {n: i for i, n in enumerate(nodes)}
    src = np.fromiter((idx[s] for s, _, _ in train), dtype=np.int64, count=len(train))
    dst = np.fromiter((idx[d] for _, _, d in train), dtype=np.int64, count=len(train))
    n = len(nodes)
    rows = np.concatenate([src, dst])
    cols = np.concatenate([dst, src])
    data = np.ones(len(rows), dtype=np.float64)
    adj = sp.coo_matrix((data, (rows, cols)), shape=(n, n)).tocsr()
    deg = np.asarray(adj.sum(axis=1)).ravel()
    with np.errstate(divide="ignore"):
        d_inv_sqrt = np.power(deg, -0.5)
    d_inv_sqrt[np.isinf(d_inv_sqrt)] = 0.0
    d_mat = sp.diags(d_inv_sqrt)
    norm_adj = d_mat @ adj @ d_mat
    if unit not in idx:
        raise KeyError(f"query {unit} absent from training graph {export_name}")
    q = np.zeros(n)
    q[idx[unit]] = 1.0
    p = q.copy()
    iterations = 0
    final_l1 = None
    for iterations in range(1, 101):
        p_new = 0.5 * (norm_adj @ p) + 0.5 * q
        final_l1 = float(np.linalg.norm(p_new - p, ord=1))
        p = p_new
        if final_l1 < 1e-6:
            break
    genes = export_genes(export_dir)
    pinned = [x.strip() for x in PINNED.read_text().splitlines() if x.strip()]
    def scores(candidates):
        deg_scores = np.asarray([degree.get(g, 0) for g in candidates], dtype=np.float64)
        ppr_scores = np.asarray(
            [p[idx[g]] if g in idx else 0.0 for g in candidates], dtype=np.float64
        )
        return deg_scores, ppr_scores
    deg_e, ppr_e = scores(genes)
    deg_p, ppr_p = scores(pinned)
    out_dir = OUT / "baselines"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_npz = out_dir / f"{export_name}.npz"
    np.savez_compressed(
        out_npz,
        export_genes=np.asarray(genes), degree_export=deg_e, ppr_export=ppr_e,
        pinned_genes=np.asarray(pinned), degree_pinned=deg_p, ppr_pinned=ppr_p,
    )
    meta = {
        "export_dir": export_name, "unit": unit, "train_edges": len(train),
        "graph_nodes": n, "export_genes": len(genes), "pinned_genes": len(pinned),
        "ppr_iterations": iterations, "ppr_final_l1": final_l1,
        "wall_sec": time.perf_counter() - t0, "peak_rss_mb": peak_rss_mb(),
        "npz": str(out_npz), "npz_sha256": sha256(out_npz),
    }
    out_npz.with_suffix(".json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(meta), flush=True)
    return meta


def known_and_test(export_name, unit):
    export_dir = EXPORTS / export_name
    known = set()
    for fname in ("train2.txt", "valid.txt", "test.txt"):
        for s, r, d in read_triples(export_dir / fname):
            if s == unit and r == "ASSOCIATED_WITH" and d.startswith("ensembl:"):
                known.add(d)
    test = []
    for s, r, d in read_triples(export_dir / "test.txt"):
        if s == unit and r == "ASSOCIATED_WITH":
            test.append(d)
    return known, test


def grade_scores(candidates, scores, known, test, unscored_below=False):
    """Pessimistic ranks. scores may contain NaN for unscored sensitivity genes.

    Primary: every candidate scored. Sensitivity model: NaN means unscored and
    below every scored gene; a scored target is ranked only against scored
    non-known candidates. Test targets are always in the export, hence scored.
    """
    cand = list(candidates)
    score_map = {g: float(s) for g, s in zip(cand, scores)}
    nonknown_scored = np.asarray(
        [score_map[g] for g in cand if g not in known and np.isfinite(score_map[g])],
        dtype=np.float64,
    )
    nonknown_scored.sort()
    ranks = []
    for target in test:
        if target not in score_map or not np.isfinite(score_map[target]):
            raise KeyError(f"test target {target} unscored or absent from candidates")
        ts = score_map[target]
        # count non-known scored candidates with score >= target
        pos = np.searchsorted(nonknown_scored, ts, side="left")
        count_ge = len(nonknown_scored) - int(pos)
        ranks.append(1 + count_ge)
    ranks = np.asarray(ranks, dtype=np.float64)
    out = {
        "n_test": int(len(test)),
        "mr": float(ranks.mean()),
        "mrr": float((1.0 / ranks).mean()),
        "ranks": ranks.astype(int).tolist(),
        "targets": list(test),
    }
    for k in (1, 3, 10, 20, 50, 100):
        out[f"hits@{k}"] = float((ranks <= k).mean())
    return out


def grade_all():
    rows = inventory()
    per_run = []
    baseline_cache = {}
    for row in rows:
        export_name = row["export_dir"]
        if export_name not in baseline_cache:
            npz = np.load(OUT / "baselines" / f"{export_name}.npz", allow_pickle=False)
            known, test = known_and_test(export_name, row["unit"])
            baseline_cache[export_name] = {
                "known": known, "test": test,
                "export_genes": [str(x) for x in npz["export_genes"]],
                "degree_export": npz["degree_export"], "ppr_export": npz["ppr_export"],
                "pinned_genes": [str(x) for x in npz["pinned_genes"]],
                "degree_pinned": npz["degree_pinned"], "ppr_pinned": npz["ppr_pinned"],
            }
        base = baseline_cache[export_name]
        score_npz = np.load(OUT / "score_vectors" / f"{row['key']}.npz", allow_pickle=False)
        model_genes = [str(x) for x in score_npz["gene_ids"]]
        model_logits = score_npz["logits"]
        if set(model_genes) != set(base["export_genes"]) or len(model_genes) != len(base["export_genes"]):
            raise ValueError(f"gene set mismatch for {row['key']}")
        pinned = base["pinned_genes"]
        logit_map = {g: float(s) for g, s in zip(model_genes, model_logits)}
        model_pinned = np.asarray([logit_map.get(g, np.nan) for g in pinned], dtype=np.float64)
        graded = {
            **row,
            "n_export_genes": len(model_genes),
            "n_known_positives": len(base["known"]),
            "n_test": len(base["test"]),
            "primary": {
                "model": grade_scores(model_genes, model_logits, base["known"], base["test"]),
                "degree": grade_scores(base["export_genes"], base["degree_export"], base["known"], base["test"]),
                "ppr": grade_scores(base["export_genes"], base["ppr_export"], base["known"], base["test"]),
            },
            "sensitivity_17448": {
                "model": grade_scores(pinned, model_pinned, base["known"], base["test"], unscored_below=True),
                "degree": grade_scores(pinned, base["degree_pinned"], base["known"], base["test"]),
                "ppr": grade_scores(pinned, base["ppr_pinned"], base["known"], base["test"]),
            },
        }
        per_run.append(graded)
        print(json.dumps({
            "key": row["key"],
            "model_mrr": graded["primary"]["model"]["mrr"],
            "degree_mrr": graded["primary"]["degree"]["mrr"],
            "ppr_mrr": graded["primary"]["ppr"]["mrr"],
        }), flush=True)
    (OUT / "per_run_metrics.json").write_text(json.dumps(per_run, indent=2) + "\n")
    return per_run


def exact_wilcoxon(x, y):
    diffs = np.asarray(x, dtype=float) - np.asarray(y, dtype=float)
    diffs = diffs[diffs != 0]
    n = len(diffs)
    if n == 0:
        return 0.0, 1.0
    ranks = scipy_stats.rankdata(np.abs(diffs), method="average")
    obs = float(np.sum(ranks[diffs > 0]))
    total = 1 << n
    count_le = count_ge = 0
    for mask in range(total):
        s = float(sum(ranks[i] for i in range(n) if (mask >> i) & 1))
        if s <= obs:
            count_le += 1
        if s >= obs:
            count_ge += 1
    p = min(1.0, 2 * min(count_le, count_ge) / total)
    return obs, float(p)


def summarize_units(units):
    # units: list of dicts with model/degree/ppr/best mrr and hits
    out = {"n_units": len(units), "units": units}
    for method in ("model", "degree", "ppr", "best"):
        out[f"{method}_mrr_mean"] = float(np.mean([u[f"{method}_mrr"] for u in units]))
        out[f"{method}_hits10_mean"] = float(np.mean([u[f"{method}_hits10"] for u in units]))
        out[f"{method}_hits100_mean"] = float(np.mean([u[f"{method}_hits100"] for u in units]))
    model = [u["model_mrr"] for u in units]
    for method in ("degree", "ppr", "best"):
        other = [u[f"{method}_mrr"] for u in units]
        stat, p = exact_wilcoxon(model, other)
        out[f"vs_{method}"] = {
            "wins": int(sum(m > o for m, o in zip(model, other))),
            "ties": int(sum(m == o for m, o in zip(model, other))),
            "losses": int(sum(m < o for m, o in zip(model, other))),
            "mean_paired_difference": float(np.mean(np.asarray(model) - np.asarray(other))),
            "wilcoxon_stat": stat, "wilcoxon_p_exact": p,
        }
    return out


def aggregate(per_run, universe):
    def unit_rows(set_name):
        grouped = {}
        for r in per_run:
            if r["set"] != set_name:
                continue
            key = (r["unit"], r.get("mode", ""))
            grouped.setdefault(key, []).append(r)
        units = []
        for (unit, mode), runs in grouped.items():
            def mean_metric(method, metric):
                return float(np.mean([run[universe][method][metric] for run in runs]))
            degree_mrr = runs[0][universe]["degree"]["mrr"]
            ppr_mrr = runs[0][universe]["ppr"]["mrr"]
            best_method = "degree" if degree_mrr >= ppr_mrr else "ppr"
            units.append({
                "unit": unit, "mode": mode, "n_seeds": len(runs),
                "n_test": runs[0]["n_test"],
                "n_export_genes": runs[0]["n_export_genes"],
                "model_mrr": mean_metric("model", "mrr"),
                "model_mrr_by_seed": {str(run["seed"]): run[universe]["model"]["mrr"] for run in runs},
                "model_hits10": mean_metric("model", "hits@10"),
                "model_hits100": mean_metric("model", "hits@100"),
                "degree_mrr": degree_mrr,
                "degree_hits10": runs[0][universe]["degree"]["hits@10"],
                "degree_hits100": runs[0][universe]["degree"]["hits@100"],
                "ppr_mrr": ppr_mrr,
                "ppr_hits10": runs[0][universe]["ppr"]["hits@10"],
                "ppr_hits100": runs[0][universe]["ppr"]["hits@100"],
                "best_method": best_method,
                "best_mrr": max(degree_mrr, ppr_mrr),
                "best_hits10": runs[0][universe][best_method]["hits@10"],
                "best_hits100": runs[0][universe][best_method]["hits@100"],
            })
        order = {u: i for i, u in enumerate(PRIMARY + SECONDARY)}
        units.sort(key=lambda u: (order.get(u["unit"], 999), u["mode"]))
        return units
    return {
        "primary": summarize_units(unit_rows("primary")),
        "secondary": summarize_units(unit_rows("secondary")),
        "shuffle": summarize_units(unit_rows("shuffle")),
    }


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="cmd", required=True)
    sub.add_parser("inventory")
    p = sub.add_parser("baselines")
    p.add_argument("--only", default="")
    sub.add_parser("grade")
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    if args.cmd == "inventory":
        rows = inventory()
        for r in rows:
            r["export_exists"] = (EXPORTS / r["export_dir"]).is_dir()
            r["checkpoint_exists"] = (CKPT / r["checkpoint"]).is_file()
        print(json.dumps(rows, indent=2))
        (OUT / "inventory.json").write_text(json.dumps(rows, indent=2) + "\n")
    elif args.cmd == "baselines":
        seen = {}
        for r in inventory():
            seen[r["export_dir"]] = r["unit"]
        metas = []
        for export_name, unit in sorted(seen.items()):
            if args.only and args.only not in export_name:
                continue
            if (OUT / "baselines" / f"{export_name}.json").exists() and (OUT / "baselines" / f"{export_name}.npz").exists():
                print(json.dumps({"skip_existing": export_name}), flush=True)
                metas.append(json.loads((OUT / "baselines" / f"{export_name}.json").read_text()))
                continue
            metas.append(compute_baselines(export_name, unit))
        (OUT / "baselines_summary.json").write_text(json.dumps(metas, indent=2) + "\n")
    elif args.cmd == "grade":
        per_run = grade_all()
        summary = {
            "primary_universe": aggregate(per_run, "primary"),
            "sensitivity_17448": aggregate(per_run, "sensitivity_17448"),
        }
        (OUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
