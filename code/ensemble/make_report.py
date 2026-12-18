#!/usr/bin/env python3
"""Local merge for paired multi-seed strong-method robustness.

Reads shard_*.jsonl from this folder, the saved model/consensus per-unit
values, and the original single-seed strong-method results for comparison.
Writes results.json, CSV tables, timing.json, and REPORT.md in this folder.
No Beast access, no tuning, no paper edit.
"""
import csv
import json
import math
import statistics
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
CONSENSUS = BASE.parent / "consensus-regrade" / "consensus_results.json"
ORIGINAL = BASE / "strong-method" / "strong_method_results.json"

UNITS = [
    "mondo:0010196", "mondo:0008310", "mondo:0011913", "mondo:0012853",
    "mondo:0014157", "mondo:0957576", "mondo:0008199", "mondo:0007669",
    "mondo:0010785", "mondo:0012192", "mondo:0012522", "mondo:0100164",
    "mondo:0100165",
]
CLUSTERS = ["c1_progeria", "c2_ad_familial", "c3_pd", "c4_mody",
            "c5_ndm", "c6_singletons"]
METRICS = ["mrr", "hits10", "hits100", "mean_rank"]
METHODS = [
    "ensemble", "gbm", "mf_pheno", "vote_cosine", "vote_jaccard",
    "ensemble_nodisc", "gbm_nodisc", "mf_pheno_nodisc", "vote_cosine_nodisc",
    "ensemble_nohp", "gbm_nohp", "mf_pheno_nohp", "vote_cosine_nohp",
    "ensemble_nohp_nodisc", "gbm_nohp_nodisc",
    "gbm_ta", "gbm_ta_nohp", "supcount_only", "supcount_only_nodisc",
    "model_saved", "consensus_saved", "degree_saved", "ppr_saved",
]
LABELS = {
    "ensemble": "ensemble, primary",
    "gbm": "GBM, primary",
    "mf_pheno": "MF, primary",
    "vote_cosine": "vote cosine, primary",
    "vote_jaccard": "vote Jaccard, primary",
    "ensemble_nodisc": "ensemble, band removed",
    "gbm_nodisc": "GBM, band removed",
    "mf_pheno_nodisc": "MF, band removed",
    "vote_cosine_nodisc": "vote cosine, band removed",
    "ensemble_nohp": "ensemble, no gene-hp",
    "gbm_nohp": "GBM, no gene-hp",
    "mf_pheno_nohp": "MF, no gene-hp (identical by construction)",
    "vote_cosine_nohp": "vote cosine, no gene-hp (identical by construction)",
    "ensemble_nohp_nodisc": "ensemble, no gene-hp and band removed",
    "gbm_nohp_nodisc": "GBM, no gene-hp and band removed",
    "gbm_ta": "GBM, target-agnostic",
    "gbm_ta_nohp": "GBM, target-agnostic and no gene-hp",
    "supcount_only": "supervision count only, primary",
    "supcount_only_nodisc": "supervision count only, band removed",
    "model_saved": "BioPathNet model, saved",
    "consensus_saved": "consensus, saved",
    "degree_saved": "degree, saved",
    "ppr_saved": "PageRank, saved",
}


def mean_sd(vals):
    vals = list(vals)
    return {
        "mean": statistics.fmean(vals),
        "sd": statistics.stdev(vals) if len(vals) > 1 else 0.0,
        "min": min(vals), "max": max(vals), "n": len(vals),
        "by_seed": vals,
    }


def fmt(x, digits=6):
    return f"{x:.{digits}f}"


def fmt_pm(stat, digits=6):
    return f"{stat['mean']:.{digits}f} +/- {stat['sd']:.{digits}f}"


def main():
    shards = []
    units = {}
    config = None
    background = None
    for i in range(4):
        shard_units = []
        shard_total = 0.0
        for line in (HERE / f"shard_{i}.jsonl").read_text().splitlines():
            if not line.strip():
                continue
            obj = json.loads(line)
            if "config" in obj:
                if config is None:
                    config = obj["config"]
                    background = obj["background"]
                assert obj["config"] == config
            elif "unit_result" in obj:
                u = obj["unit_result"]
                if u["unit"] in units:
                    continue  # resume duplicate guard, first copy wins
                units[u["unit"]] = u
                shard_units.append(u)
            elif "total_sec" in obj:
                shard_total += obj["total_sec"]
        shards.append({"units": shard_units, "total_sec": shard_total,
                       "config": config, "background": background})
    seeds = [str(s) for s in config["seeds"]]
    assert sorted(units, key=UNITS.index) == UNITS, sorted(units)
    ordered = [units[u] for u in UNITS]
    cluster_sizes = {c: sum(1 for u in ordered if u["cluster"] == c)
                     for c in CLUSTERS}
    assert cluster_sizes == {"c1_progeria": 3, "c2_ad_familial": 1,
                             "c3_pd": 2, "c4_mody": 1, "c5_ndm": 4,
                             "c6_singletons": 2}, cluster_sizes
    total_test = sum(u["n_test"] for u in ordered)
    assert total_test == 3303, total_test

    cons = json.loads(CONSENSUS.read_text())
    saved = {u["unit"]: u for u in cons["groups"]["primary"]["units"]}
    original = json.loads(ORIGINAL.read_text())
    orig_units = {u["unit"]: u for u in original["units"]}

    # value[method][seed][unit] = metrics dict
    value = {m: {seed: {} for seed in seeds} for m in METHODS}
    grading_max_diff = 0.0
    for u in ordered:
        unit = u["unit"]
        for seed in seeds:
            for m, metrics in u["methods_by_seed"][seed].items():
                if m in value:
                    value[m][seed][unit] = metrics
            value["supcount_only"][seed][unit] = \
                u["checks"]["deterministic_methods"]["supcount_only"]
            value["supcount_only_nodisc"][seed][unit] = \
                u["checks"]["supcount_only_nodisc"]
            for m, key in (("model_saved", "model"),
                           ("consensus_saved", "consensus"),
                           ("degree_saved", "degree"),
                           ("ppr_saved", "ppr")):
                value[m][seed][unit] = saved[unit][key]
        for m, key in (("consensus_recomputed", "consensus"),
                       ("degree_recomputed", "degree"),
                       ("ppr_recomputed", "ppr")):
            for metric in METRICS:
                grading_max_diff = max(
                    grading_max_diff,
                    abs(u["checks"]["deterministic_methods"][m][metric]
                        - saved[unit][key][metric]))
    for m in METHODS:
        for seed in seeds:
            assert len(value[m][seed]) == 13, (m, seed, len(value[m][seed]))

    # instrument checks
    hash_mismatch = 0
    hash_shared = 0
    zero_band_max = 0.0
    vote_seed_max_sd = 0.0
    nohp_identity_max = 0.0
    for u in ordered:
        for v in u["checks"]["paired_row_hashes"].values():
            hash_mismatch += v["n_hash_mismatch"]
            hash_shared += v["n_shared_diseases"]
        for v in u["checks"].get(
                "zero_band_primary_vs_nodisc_max_abs_diff", {}).values():
            zero_band_max = max(zero_band_max, v)
        for metric in METRICS:
            vote_seed_max_sd = max(vote_seed_max_sd, statistics.stdev(
                [value["vote_cosine"][s][u["unit"]][metric] for s in seeds]))
            for a, b in (("mf_pheno_nohp", "mf_pheno"),
                         ("vote_cosine_nohp", "vote_cosine")):
                for s in seeds:
                    nohp_identity_max = max(
                        nohp_identity_max,
                        abs(value[a][s][u["unit"]][metric]
                            - value[b][s][u["unit"]][metric]))
    assert hash_mismatch == 0 and zero_band_max == 0.0
    assert vote_seed_max_sd == 0.0 and nohp_identity_max == 0.0

    def aggregate(method, seed, metric):
        per_unit = {u["unit"]: value[method][seed][u["unit"]][metric]
                    for u in ordered}
        macro13 = statistics.fmean(per_unit.values())
        micro = sum(per_unit[u["unit"]] * u["n_test"] for u in ordered) \
            / total_test
        group_means = {}
        for c in CLUSTERS:
            group_means[c] = statistics.fmean(
                per_unit[u["unit"]] for u in ordered if u["cluster"] == c)
        return {"macro13": macro13, "micro": micro,
                "group6": statistics.fmean(group_means.values()),
                "group_means": group_means, "per_unit": per_unit}

    agg = {}          # agg[method][metric][aggregation] = seed stat
    agg_by_seed = {}  # agg_by_seed[method][seed][metric] = aggregate dict
    for m in METHODS:
        agg[m] = {}
        agg_by_seed[m] = {}
        for seed in seeds:
            agg_by_seed[m][seed] = {metric: aggregate(m, seed, metric)
                                    for metric in METRICS}
        for metric in METRICS:
            agg[m][metric] = {
                a: mean_sd([agg_by_seed[m][s][metric][a] for s in seeds])
                for a in ("macro13", "micro", "group6")}
            agg[m][metric]["group_means"] = {
                c: mean_sd([agg_by_seed[m][s][metric]["group_means"][c]
                            for s in seeds]) for c in CLUSTERS}

    per_unit_stat = {}
    for m in METHODS:
        per_unit_stat[m] = {}
        for u in ordered:
            per_unit_stat[m][u["unit"]] = {
                metric: mean_sd([value[m][s][u["unit"]][metric]
                                 for s in seeds]) for metric in METRICS}

    contrasts = [
        ("band_removed_minus_primary", "ensemble_nodisc", "ensemble"),
        ("band_removed_minus_primary", "gbm_nodisc", "gbm"),
        ("band_removed_minus_primary", "mf_pheno_nodisc", "mf_pheno"),
        ("band_removed_minus_primary", "vote_cosine_nodisc", "vote_cosine"),
        ("nohp_minus_primary", "ensemble_nohp", "ensemble"),
        ("nohp_minus_primary", "gbm_nohp", "gbm"),
        ("band_removed_minus_primary_within_nohp",
         "ensemble_nohp_nodisc", "ensemble_nohp"),
        ("band_removed_minus_primary_within_nohp",
         "gbm_nohp_nodisc", "gbm_nohp"),
        ("nohp_nodisc_minus_primary", "ensemble_nohp_nodisc", "ensemble"),
        ("target_agnostic_minus_gbm", "gbm_ta", "gbm"),
        ("ensemble_minus_model", "ensemble", "model_saved"),
        ("ensemble_nodisc_minus_model", "ensemble_nodisc", "model_saved"),
        ("ensemble_nohp_minus_model", "ensemble_nohp", "model_saved"),
        ("ensemble_nohp_nodisc_minus_model",
         "ensemble_nohp_nodisc", "model_saved"),
        ("ensemble_minus_consensus", "ensemble", "consensus_saved"),
        ("gbm_minus_model", "gbm", "model_saved"),
        ("gbm_nohp_minus_model", "gbm_nohp", "model_saved"),
    ]
    paired = {}
    paired_rows = []
    for name, a, b in contrasts:
        key = f"{name}:{a}"
        paired[key] = {}
        for metric in METRICS:
            paired[key][metric] = {}
            for aggregation in ("macro13", "micro", "group6"):
                paired[key][metric][aggregation] = mean_sd([
                    agg_by_seed[a][s][metric][aggregation]
                    - agg_by_seed[b][s][metric][aggregation] for s in seeds])
            paired[key][metric]["per_unit"] = {}
            for u in ordered:
                deltas = [value[a][s][u["unit"]][metric]
                          - value[b][s][u["unit"]][metric] for s in seeds]
                paired[key][metric]["per_unit"][u["unit"]] = mean_sd(deltas)
                for s, d in zip(seeds, deltas):
                    paired_rows.append({
                        "contrast": name, "method": a, "reference": b,
                        "unit": u["unit"], "cluster": u["cluster"],
                        "n_disclosed_band": u["n_disclosed_band"],
                        "seed": s, "metric": metric, "delta": d})

    def units_beating(a, b, metric="mrr"):
        per_seed = [sum(1 for u in ordered
                        if value[a][s][u["unit"]][metric]
                        > value[b][s][u["unit"]][metric]) for s in seeds]
        seed_mean = sum(1 for u in ordered
                        if per_unit_stat[a][u["unit"]][metric]["mean"]
                        > per_unit_stat[b][u["unit"]][metric]["mean"])
        groups = sum(1 for c in CLUSTERS
                     if agg[a][metric]["group_means"][c]["mean"]
                     > agg[b][metric]["group_means"][c]["mean"])
        return {"per_seed": per_seed, "seed_mean_units": seed_mean,
                "seed_mean_groups": groups}

    wins = {a: units_beating(a, "model_saved") for a in
            ("ensemble", "ensemble_nodisc", "ensemble_nohp",
             "ensemble_nohp_nodisc", "gbm", "gbm_nohp", "mf_pheno",
             "vote_cosine", "gbm_ta")}
    wins["ensemble_vs_consensus"] = units_beating("ensemble", "consensus_saved")

    # original single-seed comparison, recomputed from its per-unit file
    def orig_agg(method, metric):
        per_unit = {u["unit"]: orig_units[u["unit"]]["methods"][method][metric]
                    for u in ordered}
        return {
            "macro13": statistics.fmean(per_unit.values()),
            "micro": sum(per_unit[u["unit"]] * u["n_test"] for u in ordered)
                     / total_test,
            "per_unit": per_unit}
    orig = {m: {metric: orig_agg(m, metric) for metric in METRICS}
            for m in ("ensemble", "ensemble_nodisc", "gbm", "gbm_nodisc",
                      "mf_pheno", "vote_cosine")}

    shard_timing = []
    for i, s in enumerate(shards):
        line = (HERE / f"shard_{i}.timing").read_text().strip() \
            if (HERE / f"shard_{i}.timing").exists() else ""
        shard_timing.append({"shard": i, "units": [u["unit"] for u in s["units"]],
                             "beast_total_sec": s["total_sec"],
                             "launcher_line": line})
    timing = {
        "shards": shard_timing,
        "sum_beast_total_sec": sum(s["total_sec"] for s in shards),
        "per_unit_total_sec": {u["unit"]: u["timings"]["unit_total_sec"]
                               for u in ordered},
        "note": ("Wall times include contention from other Beast jobs "
                 "running at the same time. They are not clean benchmarks."),
    }

    results = {
        "config": config,
        "background": shards[0]["background"],
        "seeds": seeds, "total_test_genes": total_test,
        "cluster_sizes": cluster_sizes,
        "units": [{k: u[k] for k in (
            "unit", "name", "cluster", "n_candidates", "n_known", "n_test",
            "n_valid", "n_disclosed_band", "eligible_donor_count",
            "eligible_donor_count_nodisc", "target_phenotype_count",
            "hp_edges_per_gene_mean", "frac_genes_with_hp_edge",
            "input_paths")} for u in ordered],
        "checks": {
            "paired_row_hash_shared_comparisons": hash_shared,
            "paired_row_hash_mismatches": hash_mismatch,
            "zero_band_primary_vs_nodisc_max_abs_score_diff": zero_band_max,
            "vote_across_seed_max_sd": vote_seed_max_sd,
            "nohp_mf_vote_identity_max_abs_metric_diff": nohp_identity_max,
            "grading_recomputed_vs_saved_max_abs_diff": grading_max_diff,
            "per_unit_checks": {u["unit"]: u["checks"] for u in ordered},
        },
        "aggregate_seed_summary": agg,
        "per_unit_seed_summary": per_unit_stat,
        "paired_deltas": paired,
        "units_beating_model": wins,
        "original_single_seed": {
            m: {metric: {k: orig[m][metric][k] for k in ("macro13", "micro")}
                for metric in METRICS} for m in orig},
        "timing": timing,
    }
    (HERE / "results.json").write_text(json.dumps(results, indent=1, sort_keys=True))
    (HERE / "timing.json").write_text(json.dumps(timing, indent=1, sort_keys=True))

    with open(HERE / "per_seed_per_unit.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["unit", "name", "cluster", "n_test", "n_disclosed_band",
                    "seed", "method", "mrr", "hits10", "hits100", "mean_rank"])
        for u in ordered:
            for seed in seeds:
                for m in METHODS:
                    v = value[m][seed][u["unit"]]
                    w.writerow([u["unit"], u["name"], u["cluster"], u["n_test"],
                                u["n_disclosed_band"], seed, m,
                                v["mrr"], v["hits10"], v["hits100"],
                                v["mean_rank"]])
    with open(HERE / "aggregate_by_seed.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["method", "seed", "metric", "macro13", "micro", "group6"])
        for m in METHODS:
            for seed in seeds:
                for metric in METRICS:
                    a = agg_by_seed[m][seed][metric]
                    w.writerow([m, seed, metric, a["macro13"], a["micro"],
                                a["group6"]])
    with open(HERE / "aggregate_seed_summary.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["method", "metric", "aggregation", "seed_mean", "seed_sd",
                    "seed_min", "seed_max", "n_seeds"])
        for m in METHODS:
            for metric in METRICS:
                for aggregation in ("macro13", "micro", "group6"):
                    st = agg[m][metric][aggregation]
                    w.writerow([m, metric, aggregation, st["mean"], st["sd"],
                                st["min"], st["max"], st["n"]])
    with open(HERE / "per_unit_seed_summary.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["unit", "name", "cluster", "n_test", "n_disclosed_band",
                    "method", "metric", "seed_mean", "seed_sd", "seed_min",
                    "seed_max", "n_seeds"])
        for u in ordered:
            for m in METHODS:
                for metric in METRICS:
                    st = per_unit_stat[m][u["unit"]][metric]
                    w.writerow([u["unit"], u["name"], u["cluster"], u["n_test"],
                                u["n_disclosed_band"], m, metric, st["mean"],
                                st["sd"], st["min"], st["max"], st["n"]])
    with open(HERE / "paired_deltas.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(paired_rows[0].keys()))
        w.writeheader()
        w.writerows(paired_rows)
    with open(HERE / "group_summary.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["method", "cluster", "n_units", "metric", "seed_mean",
                    "seed_sd", "seed_min", "seed_max"])
        for m in METHODS:
            for c in CLUSTERS:
                for metric in METRICS:
                    st = agg[m][metric]["group_means"][c]
                    w.writerow([m, c, cluster_sizes[c], metric, st["mean"],
                                st["sd"], st["min"], st["max"]])

    # ------------------------------------------------------------ report
    def A(m, metric="mrr", aggregation="macro13"):
        return agg[m][metric][aggregation]

    def P(key, metric="mrr", aggregation="macro13"):
        return paired[key][metric][aggregation]

    ens, ens_nd = A("ensemble"), A("ensemble_nodisc")
    model, cons_a = A("model_saved"), A("consensus_saved")
    band_delta = P("band_removed_minus_primary:ensemble_nodisc")
    band_delta_micro = P("band_removed_minus_primary:ensemble_nodisc", "mrr", "micro")
    band_delta_g6 = P("band_removed_minus_primary:ensemble_nodisc", "mrr", "group6")
    nohp_delta = P("nohp_minus_primary:ensemble_nohp")
    ens_nohp = A("ensemble_nohp")
    ens_nohp_nd = A("ensemble_nohp_nodisc")
    every_seed_above_model = all(
        agg_by_seed["ensemble"][s]["mrr"]["macro13"] > model["mean"]
        for s in seeds)
    every_seed_nd_above_model = all(
        agg_by_seed["ensemble_nodisc"][s]["mrr"]["macro13"] > model["mean"]
        for s in seeds)
    zero_units = [u for u in ordered if u["n_disclosed_band"] == 0]
    bg = shards[0]["background"]

    lines = []
    add = lines.append
    add("# Strong-method robustness: paired multi-seed, band, and gene-hp ablation")
    add("")
    add("Date: 2026-12-16. Writes only under merged/strong-robustness/. "
        "Paper rev22 untouched. No submission, push, upload, posting, email, "
        "or external contact. This is a robustness follow-up to the "
        "strong-method deployable check, not a ceiling and not an oracle.")
    add("")
    add("Terms used below, in plain form:")
    add("")
    add("1. Macro13 is the unweighted mean of the 13 per-unit values. "
        "Micro is the mean over all 3,303 test genes, so large units weigh "
        "more. Group6 is the mean of the six co-withholding group means, "
        "so each group weighs one sixth.")
    add("2. The disclosed band is the set of training diseases retained by "
        "the frozen design although their gene-set overlap with the target "
        "is 0.15 to 0.30. Band removed means those diseases are removed "
        "from training, donors, and background features.")
    add("3. Gene-hp edges are hp ASSOCIATED_WITH gene rows in train1, where "
        "hp is a Human Phenotype Ontology term. No gene-hp means every "
        "such edge is removed before feature construction.")
    add("4. Paired means the same seed and the same sampled training rows "
        "for every shared training disease in every arm, so an arm "
        "difference cannot come from a different random draw.")
    add("")
    add("## Headline verdict")
    add("")
    add(f"1. Ensemble advantage over the saved model: "
        f"{'survives' if every_seed_above_model else 'does not survive in every seed'} "
        f"the paired multi-seed rerun on macro13 MRR. Seed mean ensemble "
        f"{fmt_pm(ens)} against model {fmt(model['mean'])} and consensus "
        f"{fmt(cons_a['mean'])}. Micro ensemble "
        f"{fmt_pm(A('ensemble', 'mrr', 'micro'))} against model "
        f"{fmt(A('model_saved', 'mrr', 'micro')['mean'])}. Group6 ensemble "
        f"{fmt_pm(A('ensemble', 'mrr', 'group6'))} against model "
        f"{fmt(A('model_saved', 'mrr', 'group6')['mean'])}. The ensemble "
        f"beats the model in {wins['ensemble']['seed_mean_units']} of 13 "
        f"units on seed-mean MRR and in "
        f"{wins['ensemble']['seed_mean_groups']} of 6 groups.")
    add(f"2. Band independence: paired band-removed minus primary ensemble "
        f"macro13 MRR delta is {fmt_pm(band_delta)}, micro delta "
        f"{fmt_pm(band_delta_micro)}, group6 delta {fmt_pm(band_delta_g6)}. "
        f"Band-removed ensemble macro13 is {fmt_pm(ens_nd)}, "
        f"{'above' if every_seed_nd_above_model else 'not above in every seed'} "
        f"the model in every seed, on macro13 and on micro. The advantage "
        f"survives band removal, but band independence in the strong "
        f"sense of barely changes does not: the paired drop is "
        f"{-100*band_delta['mean']/ens['mean']:.1f} percent of macro13 "
        f"MRR, {-100*band_delta_micro['mean']/A('ensemble', 'mrr', 'micro')['mean']:.1f} "
        f"percent of micro MRR, and "
        f"{-100*P('band_removed_minus_primary:ensemble_nodisc', 'hits100')['mean']/A('ensemble', 'hits100')['mean']:.1f} "
        f"percent of macro13 Hits@100, with Hits@100 negative in every "
        f"seed. Correct wording is partial band dependence, not "
        f"band-driven and not band-independent.")
    add(f"3. Gene-hp ablation: removing every hp-gene edge moves ensemble "
        f"macro13 MRR by {fmt_pm(nohp_delta)} to {fmt_pm(ens_nohp)}. "
        f"No gene-hp plus band removed is {fmt_pm(ens_nohp_nd)}. GBM alone "
        f"moves from {fmt_pm(A('gbm'))} to {fmt_pm(A('gbm_nohp'))}. Vote "
        f"and MF do not read hp-gene edges, so their no gene-hp values are "
        f"identical to primary by construction, verified in code. The "
        f"ensemble advantage does not depend on hp-gene edges, but the "
        f"GBM advantage does: GBM without gene-hp is below the saved "
        f"model on macro13 and micro, and hp-gene edges carry about "
        f"one third of GBM macro13 MRR. This ablation cannot tell "
        f"whether that share is legitimate background knowledge or a "
        f"provenance shortcut.")
    add(f"4. Target-agnostic GBM, which cannot use target-specific "
        f"information, reaches macro13 MRR {fmt_pm(A('gbm_ta'))}, and "
        f"{fmt_pm(A('gbm_ta_nohp'))} with gene-hp also removed. "
        f"Supervision count only is "
        f"{fmt(A('supcount_only')['mean'])}. Compare these with GBM "
        f"primary {fmt_pm(A('gbm'))} and model {fmt(model['mean'])} "
        f"before attributing the GBM gain to target-specific signal.")
    add("")
    add("## Design")
    add("")
    add(f"1. Seeds: {', '.join(seeds)}. Five seeds, final deployable arm "
        f"only. No nested validation and no pathway diagnostic were rerun.")
    add("2. Training rows: positives capped at 300 per disease, 5 uniform "
        "negatives per positive, sampled from a random stream keyed by "
        "seed, unit, and training disease. Shared diseases contribute "
        "identical sampled positives and negatives to primary, band "
        "removed, no gene-hp, no gene-hp plus band removed, and "
        "target-agnostic arms. GBM random_state and MF singular value "
        "decomposition random_state equal the seed in every arm. Vote is "
        "deterministic. Hyperparameters are the original fixed constants. "
        "No valid or test tuning. Valid and test labels are used only for "
        "final grading under the locked filtered pessimistic-tie rule.")
    add("3. Arms: primary; band removed; no gene-hp; no gene-hp plus band "
        "removed. Each arm reports GBM, phenotype-mapped matrix "
        "factorization (MF), phenotype-similarity donor vote cosine and "
        "Jaccard, and the predeclared ensemble, which is the equal "
        "average of percentile ranks of GBM, MF, and vote cosine. GBM "
        "features already include vote features, so the ensemble is not "
        "three independent methods.")
    add(f"4. No gene-hp exact definition: train1 has "
        f"{bg['hp_gene_rows']:,} hp-gene rows out of {bg['train1_edges']:,} "
        f"edges, all distinct pairs. The gene-by-hp matrix is set to zero, "
        f"so log_hp_count, phe_overlap_count, phe_overlap_idf, "
        f"phe_cosine_idf, phe_max_idf_shared, phe_diffusion, and "
        f"ppi_phe_diffusion are identically zero, and the hp-gene row "
        f"count is subtracted from gene degree before log_degree. Mean "
        f"hp edges per candidate gene run "
        f"{min(u['hp_edges_per_gene_mean'] for u in ordered):.1f} to "
        f"{max(u['hp_edges_per_gene_mean'] for u in ordered):.1f} by unit. "
        f"The disease phenotype profile, which is PHENOTYPE_PRESENT "
        f"disease-to-hp edges, a different edge type, is retained "
        f"unchanged, as is hp inverse document frequency, which is "
        f"computed from disease phenotype profiles only. The two are "
        f"clearly separable in the export and in code. Limit: this "
        f"ablates direct hp-gene edges only. Gene Ontology membership, "
        f"Reactome membership, protein interaction, drug counts, and "
        f"supervision counts remain, and disease phenotype profiles "
        f"remain, so a surviving score does not prove those inputs are "
        f"clean and a falling score does not prove hp-gene edges were "
        f"leakage rather than legitimate background knowledge.")
    add("5. Target-agnostic exact definition: GBM retrained on the same "
        "paired rows with only log_degree, log_hp_count, log_go_count, "
        "log_react_count, log_ppi_degree, log_chembl_count, and "
        "log_supcount_excl. No query phenotype, vote, donor, or transfer "
        "feature enters training or scoring. The no gene-hp variant uses "
        "the ablated degree and zero hp count. MF and vote have no "
        "target-agnostic form other than a constant vector, so no "
        "target-agnostic ensemble is defined.")
    add("6. The first seed equals the original seed value, but training "
        "rows differ from the original run because sampling is now "
        "per-disease paired and nested validation no longer consumes the "
        "stream first. Exact agreement with the original single-seed "
        "numbers is therefore not expected and is not a check.")
    add("")
    add("## Instrument checks")
    add("")
    add(f"1. Paired rows: {hash_shared:,} shared-disease row-hash "
        f"comparisons across arms and seeds, {hash_mismatch} mismatches.")
    add(f"2. Zero-band units ({', '.join(u['unit'] for u in zero_units)}): "
        f"primary and band-removed scores are identical for GBM, MF, "
        f"vote, and ensemble at every seed, maximum absolute score "
        f"difference {zero_band_max}. In the original unpaired run these "
        f"units swung by sampling noise alone: "
        + "; ".join(
            f"{u['unit']} ensemble {fmt(orig['ensemble']['mrr']['per_unit'][u['unit']], 5)} "
            f"to {fmt(orig['ensemble_nodisc']['mrr']['per_unit'][u['unit']], 5)}, "
            f"GBM {fmt(orig['gbm']['mrr']['per_unit'][u['unit']], 5)} to "
            f"{fmt(orig['gbm_nodisc']['mrr']['per_unit'][u['unit']], 5)}"
            for u in zero_units)
        + ". That swing is now exactly zero, as it must be when the band "
          "is empty.")
    add(f"3. No gene-hp: the seven zeroed GBM features have maximum "
        f"absolute value 0 in every unit, the gene-by-hp matrix has 0 "
        f"nonzeros, and vote and MF recomputed on no gene-hp unit data "
        f"match primary exactly, maximum absolute metric difference "
        f"{nohp_identity_max}. Vote across-seed standard deviation is "
        f"{vote_seed_max_sd}, as required for a deterministic method.")
    add(f"4. Grading: recomputed degree, PageRank, and consensus match "
        f"the saved consensus file per unit with maximum absolute "
        f"difference {grading_max_diff:.3e} across MRR, Hits@10, "
        f"Hits@100, and mean rank.")
    add("")
    add("## Aggregate MRR, seed mean +/- seed sd over 5 seeds")
    add("")
    add("| method | macro13 | micro | group6 |")
    add("|---|---:|---:|---:|")
    for m in METHODS:
        add(f"| {LABELS[m]} | {fmt_pm(A(m))} | "
            f"{fmt_pm(A(m, 'mrr', 'micro'))} | "
            f"{fmt_pm(A(m, 'mrr', 'group6'))} |")
    add("")
    add("## Aggregate Hits and mean rank, macro13 seed mean +/- seed sd")
    add("")
    add("| method | Hits@10 | Hits@100 | mean rank |")
    add("|---|---:|---:|---:|")
    for m in METHODS:
        add(f"| {LABELS[m]} | {fmt_pm(A(m, 'hits10'))} | "
            f"{fmt_pm(A(m, 'hits100'))} | "
            f"{A(m, 'mean_rank')['mean']:.1f} +/- "
            f"{A(m, 'mean_rank')['sd']:.1f} |")
    add("")
    add("## Per-seed macro13 MRR, key methods")
    add("")
    add("| seed | ensemble | ensemble band removed | ensemble no gene-hp | "
        "GBM | GBM no gene-hp | GBM target-agnostic | model |")
    add("|---|---:|---:|---:|---:|---:|---:|---:|")
    for s in seeds:
        row = [s]
        for m in ("ensemble", "ensemble_nodisc", "ensemble_nohp", "gbm",
                  "gbm_nohp", "gbm_ta", "model_saved"):
            row.append(fmt(agg_by_seed[m][s]["mrr"]["macro13"]))
        add("| " + " | ".join(row) + " |")
    add("")
    add("## Paired deltas, seed mean +/- seed sd of the per-seed delta")
    add("")
    add("| contrast | macro13 MRR | micro MRR | group6 MRR | macro13 "
        "Hits@10 | macro13 Hits@100 |")
    add("|---|---:|---:|---:|---:|---:|")
    delta_rows = [
        ("ensemble band removed minus primary",
         "band_removed_minus_primary:ensemble_nodisc"),
        ("GBM band removed minus primary",
         "band_removed_minus_primary:gbm_nodisc"),
        ("MF band removed minus primary",
         "band_removed_minus_primary:mf_pheno_nodisc"),
        ("vote band removed minus primary",
         "band_removed_minus_primary:vote_cosine_nodisc"),
        ("ensemble no gene-hp minus primary", "nohp_minus_primary:ensemble_nohp"),
        ("GBM no gene-hp minus primary", "nohp_minus_primary:gbm_nohp"),
        ("ensemble band removed minus primary, within no gene-hp",
         "band_removed_minus_primary_within_nohp:ensemble_nohp_nodisc"),
        ("ensemble no gene-hp and band removed minus primary",
         "nohp_nodisc_minus_primary:ensemble_nohp_nodisc"),
        ("ensemble minus model", "ensemble_minus_model:ensemble"),
        ("ensemble band removed minus model",
         "ensemble_nodisc_minus_model:ensemble_nodisc"),
        ("ensemble no gene-hp minus model",
         "ensemble_nohp_minus_model:ensemble_nohp"),
        ("ensemble no gene-hp and band removed minus model",
         "ensemble_nohp_nodisc_minus_model:ensemble_nohp_nodisc"),
        ("GBM target-agnostic minus GBM", "target_agnostic_minus_gbm:gbm_ta"),
    ]
    for label, key in delta_rows:
        add(f"| {label} | {fmt_pm(P(key))} | {fmt_pm(P(key, 'mrr', 'micro'))} | "
            f"{fmt_pm(P(key, 'mrr', 'group6'))} | "
            f"{fmt_pm(P(key, 'hits10'))} | {fmt_pm(P(key, 'hits100'))} |")
    add("")
    add(f"Original unpaired single-seed band delta for the ensemble was "
        f"macro13 MRR "
        f"{fmt(orig['ensemble_nodisc']['mrr']['macro13'] - orig['ensemble']['mrr']['macro13'])}, "
        f"micro MRR "
        f"{fmt(orig['ensemble_nodisc']['mrr']['micro'] - orig['ensemble']['mrr']['micro'])}, "
        f"macro13 Hits@10 "
        f"{fmt(orig['ensemble_nodisc']['hits10']['macro13'] - orig['ensemble']['hits10']['macro13'])}, "
        f"macro13 Hits@100 "
        f"{fmt(orig['ensemble_nodisc']['hits100']['macro13'] - orig['ensemble']['hits100']['macro13'])}. "
        f"Original ensemble macro13 MRR was "
        f"{fmt(orig['ensemble']['mrr']['macro13'])} and band removed was "
        f"{fmt(orig['ensemble_nodisc']['mrr']['macro13'])}.")
    add("")
    add("## Per-unit MRR, seed mean +/- seed sd")
    add("")
    add("| unit | group | band | n_test | ensemble | ensemble band "
        "removed | ensemble no gene-hp | GBM | GBM no gene-hp | model | "
        "consensus |")
    add("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for u in ordered:
        unit = u["unit"]
        cells = [unit, u["cluster"], str(u["n_disclosed_band"]),
                 str(u["n_test"])]
        for m in ("ensemble", "ensemble_nodisc", "ensemble_nohp", "gbm",
                  "gbm_nohp"):
            cells.append(fmt_pm(per_unit_stat[m][unit]["mrr"], 5))
        cells.append(fmt(per_unit_stat["model_saved"][unit]["mrr"]["mean"], 5))
        cells.append(fmt(per_unit_stat["consensus_saved"][unit]["mrr"]["mean"], 5))
        add("| " + " | ".join(cells) + " |")
    add("")
    add("Full per-unit seed mean and sd for every method and metric are in "
        "per_unit_seed_summary.csv. Per-seed per-unit values are in "
        "per_seed_per_unit.csv.")
    add("")
    add("## Six-group MRR, seed mean +/- seed sd")
    add("")
    add("| method | " + " | ".join(
        f"{c} ({cluster_sizes[c]})" for c in CLUSTERS) + " |")
    add("|---|" + "---:|" * len(CLUSTERS))
    for m in ("ensemble", "ensemble_nodisc", "ensemble_nohp",
              "ensemble_nohp_nodisc", "gbm", "gbm_nohp", "mf_pheno",
              "vote_cosine", "gbm_ta", "model_saved", "consensus_saved"):
        cells = [LABELS[m]] + [
            fmt_pm(agg[m]["mrr"]["group_means"][c], 5) for c in CLUSTERS]
        add("| " + " | ".join(cells) + " |")
    add("")
    add("## Reading")
    add("")
    ens_sd = ens["sd"]
    add(f"1. Seed noise scale: ensemble macro13 MRR seed sd is "
        f"{fmt(ens_sd)}, GBM macro13 seed sd is {fmt(A('gbm')['sd'])}, "
        f"MF macro13 seed sd is {fmt(A('mf_pheno')['sd'])}. Per-unit seed "
        f"sd is much larger on small units, which is why the original "
        f"single-seed per-unit values, and any band comparison built on "
        f"unpaired draws, were unreliable. Macro13 and micro seed means "
        f"over 5 paired seeds are the stable quantities here.")
    add(f"2. Ensemble against model by seed: units beating the model per "
        f"seed are {wins['ensemble']['per_seed']} of 13. Band removed: "
        f"{wins['ensemble_nodisc']['per_seed']} of 13. No gene-hp: "
        f"{wins['ensemble_nohp']['per_seed']} of 13. Mean rank remains "
        f"worse for the ensemble than for the model on macro13 "
        f"({A('ensemble', 'mean_rank')['mean']:.0f} against "
        f"{A('model_saved', 'mean_rank')['mean']:.0f}), so the advantage "
        f"is a top-of-list MRR and Hits advantage, not a uniform ranking "
        f"advantage.")
    add("3. Band reading: the paired ensemble drop on band removal is "
        "consistent in sign for Hits@100 in every seed and for MRR in "
        "4 of 5 seeds, and it repeats inside the no gene-hp arm. The "
        "original unpaired macro13 MRR delta understated the band "
        "effect because sampling noise moved the two arms in opposite "
        "directions. Band-removed ensemble still beats the model on "
        "macro13, micro, and group6 in every seed, so disclosed-band "
        "supervision is a contributor, not the source, of the ensemble "
        "advantage.")
    add("4. Component reading on micro MRR: GBM, MF, and vote are each "
        "below the saved model on micro in every seed, although GBM and "
        "MF are above the model on macro13. The ensemble is above the "
        "model on micro in every seed. The micro advantage is therefore "
        "a combination effect concentrated in smaller units, not a "
        "uniform per-gene advantage. On groups, the ensemble loses to "
        "the model in c1_progeria and c4_mody and wins in the other "
        "four groups. Any merged claim must keep the mixed per-group "
        "form.")
    add("5. Gene-hp reading: GBM macro13 MRR falls by about one third "
        "without hp-gene edges, in every seed, and GBM without gene-hp "
        "no longer beats the model. The ensemble falls much less, "
        "micro MRR does not fall at all on seed mean, and ensemble "
        "without gene-hp beats the model in 10 of 13 units in every "
        "seed. So the ensemble claim survives the ablation and the GBM "
        "claim does not. Remaining provenance surface is Gene Ontology, "
        "Reactome, protein interaction, drug counts, supervision "
        "counts, and disease phenotype profiles, none of which this "
        "ablation touches.")
    add("6. Target-agnostic reading: generic gene popularity and "
        "annotation richness alone reach macro13 MRR well below the "
        "model and the consensus, with or without gene-hp. Most of the "
        "GBM gain therefore needs target-specific features. The "
        "target-agnostic arm is a sensitivity bound, not a deployable "
        "method for a named disease, because it returns the same "
        "ranking for every target.")
    add("7. Single-seed comparison: the original ensemble macro13 MRR "
        "sits inside the paired seed range but above the seed mean, "
        "and the original GBM macro13 MRR sits above every paired "
        "seed. MF and vote reproduce their original values closely, "
        "vote exactly. Quote seed means with seed sd, not the original "
        "single-seed values, wherever robustness wording is used.")
    add("")
    add("## Limits and blockers")
    add("")
    add("1. Five seeds estimate seed noise; they do not estimate unit "
        "sampling uncertainty. The 13 units and six groups are fixed, "
        "and group6 still gives one sixth of the weight to single-unit "
        "groups.")
    add("2. Hyperparameters remain the original fixed constants. Their "
        "predeclaration timing is still unverifiable from artifacts, as "
        "the recount noted. This rerun does not fix that.")
    add("3. Nested validation was not rerun, so the nested ensemble "
        "below GBM alone point from the second AGY review is not "
        "addressed here. This follow-up covers the final arm only.")
    add("4. No gene-hp ablation covers direct hp-gene edges only, with "
        "the limit stated in the design section. Provenance of the "
        "remaining background edges is unablated.")
    add("5. Eligibility and stripping were built with overlap against "
        "the withheld key, as in the frozen design. Correct wording "
        "remains target-label-free conditional on that curation, not "
        "fully test-blind and not deployable in the clinical sense.")
    add("")
    add("## Timing and files")
    add("")
    add(f"1. Beast compute, sum of shard totals: "
        f"{timing['sum_beast_total_sec']:.1f} s across 4 parallel shards. "
        f"Shard launcher lines: "
        + "; ".join(s["launcher_line"] for s in shard_timing)
        + ". Other Beast jobs were running at the same time, so wall "
          "times are contention-inflated and are not clean benchmarks. "
          "Per-unit and per-arm timings are in results.json and "
          "timing.json.")
    add("2. robust_method.py: paired multi-seed code run on Beast through "
        "stdin, exact frozen inputs only, self-test included.")
    add("3. run_shards.sh: 4-shard launcher with the exact unit split "
        "and seeds.")
    add("4. shard_0.jsonl to shard_3.jsonl and shard_0.log to shard_3.log, shard_0.timing to shard_3.timing: "
        "raw Beast outputs, one flushed JSON line per completed unit. "
        "pilot.json and pilot.log: one-unit one-seed "
        "zero-band pilot run before the shards.")
    add("5. make_report.py: local merge into results.json, timing.json, "
        "per_seed_per_unit.csv, aggregate_by_seed.csv, "
        "aggregate_seed_summary.csv, per_unit_seed_summary.csv, "
        "paired_deltas.csv, group_summary.csv, and this report.")
    add("6. Rerun: ./run_shards.sh then python3 make_report.py, from "
        "this folder. The shard step needs the Beast route in "
        "PROTOCOL_FROZEN.md.")
    (HERE / "REPORT.md").write_text("\n".join(lines) + "\n")
    print(json.dumps({
        "ensemble_macro13": ens, "ensemble_nodisc_macro13": ens_nd,
        "band_delta_macro13": band_delta,
        "ensemble_nohp_macro13": ens_nohp,
        "nohp_delta_macro13": nohp_delta,
        "gbm_ta_macro13": A("gbm_ta"),
        "model_macro13": model["mean"],
        "wins": wins,
        "checks": results["checks"]["paired_row_hash_mismatches"],
        "sum_beast_total_sec": timing["sum_beast_total_sec"],
    }, indent=1))


if __name__ == "__main__":
    main()
