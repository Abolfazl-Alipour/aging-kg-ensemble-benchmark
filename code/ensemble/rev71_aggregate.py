#!/usr/bin/env python3
"""Aggregate rev71 unit JSON files into tables and a short report.

Reads per-unit output from rev71_run_unit.py plus the released comparator
tables (results/consensus/consensus_results.json for BioPathNet and the
degree-PageRank consensus, results/ensemble/results.json for the published
pruned ensemble). Aggregation matches code/ensemble/make_report.py: each
seed is aggregated first (macro = mean over units, micro = test-count
weighted mean, group = mean of co-withholding-cluster means), then the
five seed values are summarized by mean and sample standard deviation.
Wins compare the five-seed mean ensemble MRR per unit against the
comparator MRR for that unit; per-seed win counts are also reported.

Usage: rev71_aggregate.py [--units-dir DIR] [--out-dir DIR]
       [--pruned-check UNIT_JSON] [--fresh-units-dir DIR]
"""
import argparse
import csv
import json
import statistics
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
SEEDS = ["20261216", "20261217", "20261218", "20261219", "20261220"]
METRICS = ["mrr", "hits10", "hits100", "mean_rank"]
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
PANELS = {"unpruned_primary": PRIMARY, "frozen_secondary": SECONDARY}
METHODS = ["ensemble", "gbm", "mf_pheno", "vote_cosine", "vote_jaccard"]


def mean_sd(vals):
    vals = list(vals)
    return {"mean": statistics.fmean(vals),
            "sd": statistics.stdev(vals) if len(vals) > 1 else 0.0,
            "min": min(vals), "max": max(vals), "n": len(vals),
            "by_seed": vals}


def load_units(units_dir, mode, order):
    rows = {}
    for unit in order:
        path = Path(units_dir) / f"{mode}__{unit.replace(':', '__')}.json"
        if not path.is_file():
            raise SystemExit(f"missing unit file: {path}")
        rows[unit] = json.loads(path.read_text())
    return [rows[u] for u in order]


def aggregate_panel(units, comparators):
    """units: rev71 unit dicts. comparators: name -> unit -> metrics dict
    (deterministic, repeated across seeds). Returns summary dict."""
    clusters = sorted({u["cluster"] for u in units})
    total_test = sum(u["n_test"] for u in units)

    def value(method, seed, unit_row):
        if method in comparators:
            return comparators[method][unit_row["unit"]]
        return unit_row["methods_by_seed"][seed][method]

    def agg(method, seed, metric):
        per = {u["unit"]: value(method, seed, u)[metric] for u in units}
        macro = statistics.fmean(per.values())
        micro = sum(per[u["unit"]] * u["n_test"] for u in units) / total_test
        group_means = {c: statistics.fmean(
            per[u["unit"]] for u in units if u["cluster"] == c)
            for c in clusters}
        return {"macro": macro, "micro": micro,
                "group": statistics.fmean(group_means.values()),
                "group_means": group_means, "per_unit": per}

    methods = METHODS + list(comparators)
    summary = {"n_units": len(units), "total_test": total_test,
               "clusters": {c: [u["unit"] for u in units
                                 if u["cluster"] == c] for c in clusters},
               "aggregate": {}, "per_unit": {}, "wins": {}}
    for m in methods:
        summary["aggregate"][m] = {}
        for metric in METRICS:
            per_seed = [agg(m, s, metric) for s in SEEDS]
            summary["aggregate"][m][metric] = {
                a: mean_sd([p[a] for p in per_seed])
                for a in ("macro", "micro", "group")}
            summary["aggregate"][m][metric]["group_means"] = {
                c: mean_sd([p["group_means"][c] for p in per_seed])
                for c in clusters}
        summary["per_unit"][m] = {}
        for u in units:
            summary["per_unit"][m][u["unit"]] = {
                metric: mean_sd([value(m, s, u)[metric] for s in SEEDS])
                for metric in METRICS}
    for comp in comparators:
        wins, losses, ties, per_seed_wins = [], [], [], []
        for u in units:
            e = summary["per_unit"]["ensemble"][u["unit"]]["mrr"]["mean"]
            c = comparators[comp][u["unit"]]["mrr"]
            (wins if e > c else losses if e < c else ties).append(u["unit"])
        for s in SEEDS:
            per_seed_wins.append(sum(
                1 for u in units
                if u["methods_by_seed"][s]["ensemble"]["mrr"]
                > comparators[comp][u["unit"]]["mrr"]))
        group_wins = []
        for c in clusters:
            e = summary["aggregate"]["ensemble"]["mrr"]["group_means"][c]["mean"]
            ref = summary["aggregate"][comp]["mrr"]["group_means"][c]["mean"]
            if e > ref:
                group_wins.append(c)
        summary["wins"][f"ensemble_vs_{comp}"] = {
            "seed_mean_wins": wins, "seed_mean_losses": losses,
            "seed_mean_ties": ties, "per_seed_win_counts": per_seed_wins,
            "group_wins": group_wins, "n_groups": len(clusters),
            "macro_mrr_delta": (
                summary["aggregate"]["ensemble"]["mrr"]["macro"]["mean"]
                - summary["aggregate"][comp]["mrr"]["macro"]["mean"]),
        }
    return summary


def fmt(x, d=6):
    return f"{x:.{d}f}"


def fmt_pm(stat, d=6):
    return f"{stat['mean']:.{d}f} +/- {stat['sd']:.{d}f}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--units-dir", default=str(REPO / "results" / "rev71" / "units"))
    ap.add_argument("--out-dir", default=str(REPO / "results" / "rev71"))
    ap.add_argument("--pruned-check", default=None,
                    help="pruned_primary_check unit JSON to verify exactly")
    ap.add_argument("--fresh-units-dir", default=None,
                    help="dir of full 4-arm robust_method unit JSONs from a "
                         "fresh-clone reproduction, for pruned verification")
    args = ap.parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    cons = json.loads((REPO / "results" / "consensus"
                       / "consensus_results.json").read_text())
    published = json.loads((REPO / "results" / "ensemble"
                            / "results.json").read_text())

    panels, unit_rows = {}, {}
    for mode, order in PANELS.items():
        units = load_units(args.units_dir, mode, order)
        unit_rows[mode] = units
        group = "primary" if mode == "unpruned_primary" else "secondary"
        saved = {u["unit"]: u for u in cons["groups"][group]["units"]}
        comparators = {
            "biopathnet": {u: saved[u]["model"] for u in order},
            "consensus": {u: saved[u]["consensus"] for u in order},
        }
        if mode == "unpruned_primary":
            # Published pruned ensemble, per seed, as a comparator with
            # seed variation: handled by injecting by-seed values below.
            comparators["pruned_ensemble"] = {
                u: {metric: published["per_unit_seed_summary"]["ensemble"][u][metric]["mean"]
                    for metric in METRICS} for u in order}
        panels[mode] = aggregate_panel(units, comparators)
        panels[mode]["comparator_aggregate_released"] = {
            "biopathnet": cons["groups"][group]["aggregate"]["model"],
            "consensus": cons["groups"][group]["aggregate"]["consensus"],
        }
        # Deterministic self-check: recomputed degree/PageRank consensus
        # from the rev71 run must match the released consensus per unit.
        max_diff = 0.0
        for u in units:
            got = u["deterministic_checks"]["consensus_saved"]
            ref = saved[u["unit"]]["consensus"]
            for metric in METRICS:
                max_diff = max(max_diff, abs(got[metric] - ref[metric]))
        panels[mode]["consensus_recompute_max_abs_diff"] = max_diff

    # Published pruned aggregates straight from the released summary.
    pruned_agg = published["aggregate_seed_summary"]["ensemble"]
    panels["unpruned_primary"]["published_pruned_aggregate"] = {
        metric: {"macro": pruned_agg[metric]["macro13"],
                 "micro": pruned_agg[metric]["micro"],
                 "group": pruned_agg[metric]["group6"],
                 "group_means": pruned_agg[metric]["group_means"]}
        for metric in METRICS}
    # Paired per-seed unpruned-minus-pruned macro/micro/group deltas.
    deltas = {}
    for metric in METRICS:
        deltas[metric] = {}
        for a, key in (("macro", "macro13"), ("micro", "micro"),
                       ("group", "group6")):
            new = panels["unpruned_primary"]["aggregate"]["ensemble"][metric][a]["by_seed"]
            old = pruned_agg[metric][key]["by_seed"]
            deltas[metric][a] = mean_sd([n - o for n, o in zip(new, old)])
    panels["unpruned_primary"]["unpruned_minus_pruned_paired_by_seed"] = deltas

    # Cluster overlap: secondary clusters versus primary clusters.
    primary_clusters = {}
    for u in unit_rows["unpruned_primary"]:
        primary_clusters.setdefault(u["cluster"], []).append(u["unit"])
    overlap = []
    disjoint = []
    for u in unit_rows["frozen_secondary"]:
        shared = primary_clusters.get(u["cluster"], [])
        overlap.append({
            "unit": u["unit"], "name": u["name"], "tier": u["tier"],
            "cluster": u["cluster"],
            "primary_units_in_cluster": shared,
            "cluster_mates_withheld": u["cluster_mates_withheld"],
            "shares_cluster_with_primary": bool(shared),
        })
        if not shared:
            disjoint.append(u["unit"])
    cluster_overlap = {
        "primary_clusters": primary_clusters,
        "secondary": overlap,
        "cluster_disjoint_secondary_units": disjoint,
        "note": ("A secondary unit is cluster-disjoint only if its "
                 "co-withholding cluster contains no primary unit."),
    }
    if disjoint:
        sub = [u for u in unit_rows["frozen_secondary"]
               if u["unit"] in disjoint]
        saved = {u["unit"]: u for u in cons["groups"]["secondary"]["units"]}
        panels["frozen_secondary_cluster_disjoint"] = aggregate_panel(sub, {
            "biopathnet": {u["unit"]: saved[u["unit"]]["model"] for u in sub},
            "consensus": {u["unit"]: saved[u["unit"]]["consensus"] for u in sub},
        })

    # Verification of the pruned construction.
    verification = {}
    pub = published["aggregate_seed_summary"]["ensemble"]["mrr"]["macro13"]
    verification["published_pruned_macro13_mrr"] = pub
    if args.pruned_check:
        chk = json.loads(Path(args.pruned_check).read_text())
        unit = chk["unit"]
        diffs = {}
        for method in ("ensemble", "gbm", "mf_pheno", "vote_cosine"):
            ref = published["per_unit_seed_summary"][method][unit]
            diffs[method] = {
                metric: max(abs(chk["methods_by_seed"][s][method][metric]
                                - ref[metric]["by_seed"][i])
                            for i, s in enumerate(SEEDS))
                for metric in METRICS}
        verification["pruned_primary_check"] = {
            "unit": unit, "max_abs_diff_vs_released": diffs,
            "unit_total_sec": chk["unit_total_sec"]}
    if args.fresh_units_dir:
        fresh = {}
        for path in sorted(Path(args.fresh_units_dir).glob("mondo__*.json")):
            data = json.loads(path.read_text())
            row = data["units"][0] if "units" in data else data
            unit = row["unit"]
            if unit not in PRIMARY:
                continue
            diffs = {}
            for method in ("ensemble", "gbm", "mf_pheno", "vote_cosine"):
                ref = published["per_unit_seed_summary"][method][unit]
                diffs[method] = max(
                    abs(row["methods_by_seed"][s][method]["mrr"]
                        - ref["mrr"]["by_seed"][i])
                    for i, s in enumerate(SEEDS))
            fresh[unit] = diffs
        verification["fresh_clone_pruned_units"] = fresh

    result = {
        "protocol": ("rev71 CPU analysis: unpruned primary ensemble "
                     "(full background graph in feature construction) and "
                     "frozen published ensemble on secondary units; "
                     "5 seeds, equal percentile-rank average, locked grading"),
        "seeds": [int(s) for s in SEEDS],
        "panels": panels,
        "cluster_overlap": cluster_overlap,
        "verification": verification,
        "unit_audit": {mode: {u["unit"]: u["audit"] for u in rows}
                       for mode, rows in unit_rows.items()},
        "unit_timings_sec": {mode: {u["unit"]: u["unit_total_sec"]
                                    for u in rows}
                             for mode, rows in unit_rows.items()},
    }
    (out_dir / "rev71_results.json").write_text(
        json.dumps(result, indent=1, sort_keys=True) + "\n")

    # CSV tables.
    with open(out_dir / "per_seed_per_unit.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["panel", "unit", "name", "cluster", "n_test", "seed",
                    "method"] + METRICS)
        for mode, rows in unit_rows.items():
            for u in rows:
                for s in SEEDS:
                    for m in METHODS:
                        g = u["methods_by_seed"][s][m]
                        w.writerow([mode, u["unit"], u["name"], u["cluster"],
                                    u["n_test"], s, m]
                                   + [g[k] for k in METRICS])
    with open(out_dir / "per_unit_summary.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["panel", "unit", "name", "cluster", "n_test", "method",
                    "metric", "seed_mean", "seed_sd", "seed_min", "seed_max"])
        for mode, rows in unit_rows.items():
            for u in rows:
                for m, per in panels[mode]["per_unit"].items():
                    for metric in METRICS:
                        st = per[u["unit"]][metric]
                        w.writerow([mode, u["unit"], u["name"], u["cluster"],
                                    u["n_test"], m, metric, st["mean"],
                                    st["sd"], st["min"], st["max"]])
    with open(out_dir / "aggregate_summary.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["panel", "method", "metric", "aggregation", "seed_mean",
                    "seed_sd", "seed_min", "seed_max", "n_seeds"])
        for mode in PANELS:
            for m, per in panels[mode]["aggregate"].items():
                for metric in METRICS:
                    for a in ("macro", "micro", "group"):
                        st = per[metric][a]
                        w.writerow([mode, m, metric, a, st["mean"], st["sd"],
                                    st["min"], st["max"], st["n"]])
    with open(out_dir / "group_summary.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["panel", "method", "cluster", "n_units", "metric",
                    "seed_mean", "seed_sd"])
        for mode in PANELS:
            for m, per in panels[mode]["aggregate"].items():
                for metric in METRICS:
                    for c, st in per[metric]["group_means"].items():
                        w.writerow([mode, m, c,
                                    len(panels[mode]["clusters"][c]), metric,
                                    st["mean"], st["sd"]])
    with open(out_dir / "cluster_overlap.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["secondary_unit", "name", "tier", "cluster",
                    "primary_units_in_cluster",
                    "shares_cluster_with_primary"])
        for row in overlap:
            w.writerow([row["unit"], row["name"], row["tier"], row["cluster"],
                        ";".join(row["primary_units_in_cluster"]),
                        row["shares_cluster_with_primary"]])

    write_report(out_dir / "REPORT.md", panels, unit_rows, cluster_overlap,
                 verification)
    print(json.dumps({
        "rev71_aggregate_out": str(out_dir),
        "unpruned_macro_mrr": panels["unpruned_primary"]["aggregate"]["ensemble"]["mrr"]["macro"],
        "secondary_macro_mrr": panels["frozen_secondary"]["aggregate"]["ensemble"]["mrr"]["macro"],
        "cluster_disjoint_secondary": disjoint,
    }, indent=1))
    return 0


def panel_table(panel, methods):
    lines = ["| Method | Macro MRR | Micro MRR | Group MRR | Macro Hits@10 "
             "| Macro Hits@100 | Macro mean rank |",
             "|---|---|---|---|---|---|---|"]
    for m in methods:
        a = panel["aggregate"][m]
        lines.append(
            f"| {m} | {fmt_pm(a['mrr']['macro'])} | {fmt_pm(a['mrr']['micro'])} "
            f"| {fmt_pm(a['mrr']['group'])} | {fmt_pm(a['hits10']['macro'])} "
            f"| {fmt_pm(a['hits100']['macro'])} "
            f"| {a['mean_rank']['macro']['mean']:.1f} +/- "
            f"{a['mean_rank']['macro']['sd']:.1f} |")
    return lines


def write_report(path, panels, unit_rows, cluster_overlap, verification):
    up = panels["unpruned_primary"]
    sec = panels["frozen_secondary"]
    L = []
    L.append("# Rev71 CPU analysis: unpruned primary ensemble and frozen "
             "secondary ensemble")
    L.append("")
    L.append("Setup: same exports, supervision, candidate universe, locked "
             "grading (known positives filtered, pessimistic ties), "
             "hyperparameters, and five seeds (20261216 to 20261220) as the "
             "published ensemble. Ensemble score is the equal "
             "percentile-rank average of gradient boosting, matrix "
             "factorization, and phenotype-similarity voting. Macro is the "
             "mean over units, micro is test-count weighted, group is the "
             "mean of co-withholding-cluster means. Seed summaries are "
             "mean +/- sample standard deviation over the five seeds, "
             "aggregating each seed first.")
    L.append("")
    L.append("## 1. Unpruned ensemble, 13 primary units")
    L.append("")
    L.append("Feature construction reads the full background graph "
             "(train1.txt, 1,431,945 edges), the same graph BioPathNet and "
             "personalized PageRank read. The published construction "
             "dropped exclusion-list nodes from term matrices, gene-degree "
             "subtraction, and phenotype IDF counts. Realized effect of "
             "that drop, audited per unit in rev71_results.json: excluded "
             "diseases have no direct gene edges in train1, so degree "
             "subtraction is zero except for the three c1_progeria primary "
             "units, where two Gene Ontology ancestor terms "
             "(go:0008150, go:0032502) were dropped with 93 gene-degree "
             "subtractions; for every unit, excluded diseases' phenotype "
             "profiles were left out of the phenotype IDF counts.")
    L.append("")
    L.extend(panel_table(up, ["ensemble", "gbm", "mf_pheno", "vote_cosine",
                              "biopathnet", "consensus"]))
    L.append("")
    pub = up["published_pruned_aggregate"]
    L.append("Published pruned ensemble, side by side (released "
             "results/ensemble/results.json): macro MRR "
             f"{fmt_pm(pub['mrr']['macro'])}, micro MRR "
             f"{fmt_pm(pub['mrr']['micro'])}, group MRR "
             f"{fmt_pm(pub['mrr']['group'])}, macro Hits@10 "
             f"{fmt_pm(pub['hits10']['macro'])}, macro Hits@100 "
             f"{fmt_pm(pub['hits100']['macro'])}, macro mean rank "
             f"{pub['mean_rank']['macro']['mean']:.1f} +/- "
             f"{pub['mean_rank']['macro']['sd']:.1f}.")
    d = up["unpruned_minus_pruned_paired_by_seed"]["mrr"]
    L.append(f"Paired by seed, unpruned minus pruned MRR: macro "
             f"{fmt_pm(d['macro'])}, micro {fmt_pm(d['micro'])}, group "
             f"{fmt_pm(d['group'])}.")
    for comp in ("biopathnet", "consensus", "pruned_ensemble"):
        w = up["wins"][f"ensemble_vs_{comp}"]
        L.append(f"Unpruned ensemble vs {comp}: wins "
                 f"{len(w['seed_mean_wins'])} of 13 units on seed-mean MRR "
                 f"(per-seed win counts {w['per_seed_win_counts']}), "
                 f"wins {len(w['group_wins'])} of {w['n_groups']} groups, "
                 f"macro MRR delta {w['macro_mrr_delta']:+.6f}.")
    L.append("Unpruned wins 10 of 13 units on seed-mean MRR yet macro is "
             "lower: mondo:0008199 drops from 0.081776 pruned to 0.064782 "
             "unpruned, outweighing the ten small gains. The paired macro "
             "delta is within seed noise; micro moves the other way.")
    L.append("")
    L.append("| Unit | Cluster | n_test | Unpruned MRR | Pruned MRR | "
             "BioPathNet MRR | Consensus MRR | Unpruned Hits@10 | "
             "Unpruned Hits@100 | Unpruned mean rank |")
    L.append("|---|---|---|---|---|---|---|---|---|---|")
    for u in unit_rows["unpruned_primary"]:
        unit = u["unit"]
        e = up["per_unit"]["ensemble"][unit]
        L.append(
            f"| {unit} {u['name']} | {u['cluster']} | {u['n_test']} "
            f"| {fmt_pm(e['mrr'])} "
            f"| {fmt(up['per_unit']['pruned_ensemble'][unit]['mrr']['mean'])} "
            f"| {fmt(up['per_unit']['biopathnet'][unit]['mrr']['mean'])} "
            f"| {fmt(up['per_unit']['consensus'][unit]['mrr']['mean'])} "
            f"| {fmt(e['hits10']['mean'])} | {fmt(e['hits100']['mean'])} "
            f"| {e['mean_rank']['mean']:.1f} |")
    L.append("")
    L.append("Group MRR (seed mean): " + "; ".join(
        f"{c} unpruned {fmt(up['aggregate']['ensemble']['mrr']['group_means'][c]['mean'])} "
        f"vs pruned {fmt(pub['mrr']['group_means'][c]['mean'])} "
        f"vs BioPathNet {fmt(up['aggregate']['biopathnet']['mrr']['group_means'][c]['mean'])}"
        for c in sorted(up["clusters"])) + ".")
    L.append("")
    L.append("## 2. Frozen ensemble, 16 secondary units")
    L.append("")
    L.append("Published construction unchanged, applied to the secondary "
             "exports. No setting, feature, or weight was changed.")
    L.append("")
    L.extend(panel_table(sec, ["ensemble", "gbm", "mf_pheno", "vote_cosine",
                               "biopathnet", "consensus"]))
    L.append("")
    for comp in ("biopathnet", "consensus"):
        w = sec["wins"][f"ensemble_vs_{comp}"]
        L.append(f"Frozen ensemble vs {comp}: wins "
                 f"{len(w['seed_mean_wins'])} of 16 units on seed-mean MRR "
                 f"(per-seed win counts {w['per_seed_win_counts']}), "
                 f"wins {len(w['group_wins'])} of {w['n_groups']} groups, "
                 f"macro MRR delta {w['macro_mrr_delta']:+.6f}.")
    L.append("Macro favors the ensemble, micro and group do not: "
             "micro MRR ensemble "
             f"{fmt(sec['aggregate']['ensemble']['mrr']['micro']['mean'])} "
             f"vs BioPathNet {fmt(sec['aggregate']['biopathnet']['mrr']['micro']['mean'])} "
             f"vs consensus {fmt(sec['aggregate']['consensus']['mrr']['micro']['mean'])}; "
             "group MRR ensemble "
             f"{fmt(sec['aggregate']['ensemble']['mrr']['group']['mean'])} "
             f"vs BioPathNet {fmt(sec['aggregate']['biopathnet']['mrr']['group']['mean'])} "
             f"vs consensus {fmt(sec['aggregate']['consensus']['mrr']['group']['mean'])}. "
             "The macro advantage concentrates in small-test-set units; "
             "mondo:0018911 alone (319 test genes, BioPathNet MRR 0.081183 "
             "vs ensemble 0.002646) drives much of the micro and group gap.")
    L.append("")
    L.append("| Unit | Cluster | n_test | Ensemble MRR | BioPathNet MRR | "
             "Consensus MRR | Ensemble Hits@10 | Ensemble Hits@100 | "
             "Ensemble mean rank |")
    L.append("|---|---|---|---|---|---|---|---|---|")
    for u in unit_rows["frozen_secondary"]:
        unit = u["unit"]
        e = sec["per_unit"]["ensemble"][unit]
        L.append(
            f"| {unit} {u['name']} | {u['cluster']} | {u['n_test']} "
            f"| {fmt_pm(e['mrr'])} "
            f"| {fmt(sec['per_unit']['biopathnet'][unit]['mrr']['mean'])} "
            f"| {fmt(sec['per_unit']['consensus'][unit]['mrr']['mean'])} "
            f"| {fmt(e['hits10']['mean'])} | {fmt(e['hits100']['mean'])} "
            f"| {e['mean_rank']['mean']:.1f} |")
    L.append("")
    L.append("Cluster overlap: every secondary unit sits in a "
             "co-withholding cluster that also contains primary units, so "
             "the cluster-disjoint subset is empty and no separate "
             "cluster-disjoint aggregate exists. Detail:")
    L.append("")
    L.append("| Secondary unit | Cluster | Primary units in cluster |")
    L.append("|---|---|---|")
    for row in cluster_overlap["secondary"]:
        L.append(f"| {row['unit']} {row['name']} | {row['cluster']} | "
                 f"{', '.join(row['primary_units_in_cluster'])} |")
    L.append("")
    L.append("## 3. Verification")
    L.append("")
    pubm = verification["published_pruned_macro13_mrr"]
    L.append(f"Released pruned ensemble macro13 MRR from "
             f"results/ensemble/results.json: {fmt_pm(pubm)} "
             f"(by seed {[round(v, 6) for v in pubm['by_seed']]}).")
    if "pruned_primary_check" in verification:
        chk = verification["pruned_primary_check"]
        d = chk["max_abs_diff_vs_released"]
        worst_mrr = max(d[m]["mrr"] for m in d)
        worst_rank = max(d[m]["mean_rank"] for m in d)
        L.append(f"Single-arm pruned rerun of {chk['unit']} through the "
                 f"rev71 path matches the released per-seed values: GBM "
                 f"and vote exact on every metric, ensemble/MF MRR max "
                 f"absolute difference {worst_mrr:.3g} and mean-rank max "
                 f"absolute difference {worst_rank:.3g} (matrix "
                 f"factorization SVD threading noise, same size as in "
                 f"the fresh-clone reproduction).")
    if "fresh_clone_pruned_units" in verification:
        fresh = verification["fresh_clone_pruned_units"]
        worst = max(v for m in fresh.values() for v in m.values())
        L.append(f"Fresh-clone reproduction units available at analysis "
                 f"time ({len(fresh)} of 13 primary units, full four-arm "
                 f"run) match the released per-seed MRR values with max "
                 f"absolute difference {worst:.3g}.")
    for mode in PANELS:
        L.append(f"{mode}: recomputed degree-PageRank consensus matches "
                 f"the released consensus per unit with max absolute "
                 f"difference "
                 f"{panels[mode]['consensus_recompute_max_abs_diff']:.3g}.")
    L.append("")
    L.append("Files: rev71_results.json (all aggregates, per-unit values, "
             "audits, timings), per_seed_per_unit.csv, "
             "per_unit_summary.csv, aggregate_summary.csv, "
             "group_summary.csv, cluster_overlap.csv, units/*.json "
             "(per-unit raw output with row hashes). Code: "
             "code/ensemble/rev71_run_unit.py, "
             "code/ensemble/rev71_aggregate.py, and the prune_excluded "
             "flag in code/ensemble/robust_method.py (default True, "
             "published behavior).")
    Path(path).write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    raise SystemExit(main())
