#!/usr/bin/env python3
"""Input and leakage audit for the 13 primary disease-held-out units.

Reads <root>/exports/<unit>_keep_disphe/ and
<root>/outputs/baselines/<unit>_keep_disphe.{npz,json} (root = work tree,
--root). Prints one JSON document to stdout, or writes it with --out.
Writes nothing else.

Frozen protocol: PROTOCOL_FROZEN.md, ceiling audit 2026-12-16, child 1 (inputs).
Exact inputs only. No substitution.
"""
import argparse
import hashlib
import json
import os
import statistics
import subprocess
import sys
from collections import Counter, defaultdict

REPO_ROOT = os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__))))
ROOT = os.environ.get("BENCH_WORK", os.path.join(REPO_ROOT, "work"))
EXPORTS = os.path.join(ROOT, "exports")
BASELINES = os.path.join(ROOT, "outputs", "baselines")
UNITS = [
    "mondo:0010196", "mondo:0008310", "mondo:0011913", "mondo:0012853",
    "mondo:0014157", "mondo:0957576", "mondo:0008199", "mondo:0007669",
    "mondo:0010785", "mondo:0012192", "mondo:0012522", "mondo:0100164",
    "mondo:0100165",
]
EXPECTED_TRAIN1_SHA256 = (
    "b8896bb43d1daf2b02ac6223cb249a871a7936cfdbf2a64a9cb79fbf69d99ef7"
)
EXPECTED_TRAIN1_ROWS = 1431945
STRIP_TRAIN1_FIELD = 1420095
DISEASE_PREFIXES = {"mondo", "efo", "orphanet", "doid", "otar", "oba"}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_of_sorted(items):
    return hashlib.sha256("\n".join(sorted(items)).encode()).hexdigest()


def prefix(curie):
    return curie.split(":", 1)[0] if ":" in curie else curie


def read_triples(path):
    rows = []
    malformed = 0
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                malformed += 1
                continue
            parts = line.split("\t")
            if len(parts) != 3:
                malformed += 1
                continue
            rows.append((parts[0], parts[1], parts[2]))
    return rows, malformed


def triple_summary(rows, malformed):
    distinct = set(rows)
    return {
        "rows": len(rows),
        "distinct_triples": len(distinct),
        "duplicate_rows": len(rows) - len(distinct),
        "malformed_rows": malformed,
        "relation_counts": dict(sorted(Counter(r for _, r, _ in rows).items())),
        "head_prefix_counts": dict(sorted(Counter(prefix(h) for h, _, _ in rows).items())),
        "tail_prefix_counts": dict(sorted(Counter(prefix(t) for _, _, t in rows).items())),
        "distinct_heads": len({h for h, _, _ in rows}),
        "distinct_tails": len({t for _, _, t in rows}),
        "self_loop_rows": sum(1 for h, _, t in rows if h == t),
    }


def main(argv=None):
    import numpy as np
    global ROOT, EXPORTS, BASELINES
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", "--work", dest="root", default=ROOT,
                    help="work tree holding exports/ and outputs/baselines/")
    ap.add_argument("--out", default=None,
                    help="write JSON here instead of stdout")
    args = ap.parse_args(argv)
    ROOT = args.root
    EXPORTS = os.path.join(ROOT, "exports")
    BASELINES = os.path.join(ROOT, "outputs", "baselines")
    if not os.path.isdir(EXPORTS):
        raise SystemExit(
            f"ERROR: exports dir missing: {EXPORTS}; run the exports stage "
            "(code/exports/build_exports.py) first")

    out = {
        "audit": "inputs and leakage audit, 13 primary units",
        "protocol": "PROTOCOL_FROZEN.md ceiling-audit-2026-12-16",
        "root_given": ROOT,
        "root_resolved": os.path.realpath(ROOT),
        "exports_dir": EXPORTS,
        "baselines_dir": BASELINES,
        "units_order": UNITS,
        "expected_train1_sha256": EXPECTED_TRAIN1_SHA256,
        "expected_train1_rows": EXPECTED_TRAIN1_ROWS,
        "strip_train1_field": STRIP_TRAIN1_FIELD,
        "units": [],
    }
    name_union = {}  # curie -> name, from the 13 primary entity_names.txt files

    for unit in UNITS:
        export_name = unit.replace(":", "__") + "_keep_disphe"
        edir = os.path.join(EXPORTS, export_name)
        npz_path = os.path.join(BASELINES, export_name + ".npz")
        bjson_path = os.path.join(BASELINES, export_name + ".json")
        rec = {
            "unit": unit,
            "export_name": export_name,
            "paths": {
                "export_dir": edir,
                "train1": os.path.join(edir, "train1.txt"),
                "train2": os.path.join(edir, "train2.txt"),
                "valid": os.path.join(edir, "valid.txt"),
                "test": os.path.join(edir, "test.txt"),
                "entities": os.path.join(edir, "entities.txt"),
                "entity_names": os.path.join(edir, "entity_names.txt"),
                "entity_types": os.path.join(edir, "entity_types.txt"),
                "strip_list": os.path.join(edir, "strip_list.json"),
                "baseline_npz": npz_path,
                "baseline_json": bjson_path,
            },
            "files": {},
            "checks": {},
        }
        for key, path in rec["paths"].items():
            if key == "export_dir":
                rec["files"][key] = {"exists": os.path.isdir(path)}
            else:
                rec["files"][key] = {
                    "exists": os.path.isfile(path),
                    "bytes": os.path.getsize(path) if os.path.isfile(path) else None,
                    "sha256": sha256_file(path) if os.path.isfile(path) else None,
                }
        if not all(v["exists"] for v in rec["files"].values()):
            rec["blocker"] = "missing exact input file"
            out["units"].append(rec)
            continue

        strip = json.load(open(rec["paths"]["strip_list"], encoding="utf-8"))
        rec["name"] = strip.get("name")
        rec["tier"] = strip.get("tier")
        rec["cluster"] = strip.get("cluster")
        rec["strip_list"] = strip

        # Entities, names, types.
        entities = [l.rstrip("\n") for l in open(rec["paths"]["entities"], encoding="utf-8") if l.strip()]
        names = {}
        name_order = []
        for line in open(rec["paths"]["entity_names"], encoding="utf-8"):
            curie, _, nm = line.rstrip("\n").partition("\t")
            names[curie] = nm
            name_order.append(curie)
            name_union.setdefault(curie, nm)
        types = {}
        type_order = []
        for line in open(rec["paths"]["entity_types"], encoding="utf-8"):
            curie, _, code = line.rstrip("\n").partition("\t")
            types[curie] = code
            type_order.append(curie)
        prefix_by_type = defaultdict(Counter)
        for curie, code in types.items():
            prefix_by_type[code][prefix(curie)] += 1
        rec["entities"] = {
            "rows": len(entities),
            "distinct": len(set(entities)),
            "duplicate_rows": len(entities) - len(set(entities)),
            "prefix_counts": dict(sorted(Counter(prefix(e) for e in entities).items())),
            "entity_names_rows": len(name_order),
            "entity_types_rows": len(type_order),
            "names_order_equals_entities": name_order == entities,
            "types_order_equals_entities": type_order == entities,
            "names_set_equals_entities": set(names) == set(entities),
            "types_set_equals_entities": set(types) == set(entities),
            "entity_type_code_counts": dict(sorted(Counter(types.values()).items())),
            "entity_type_code_prefix_composition": {
                code: dict(sorted(cnt.items()))
                for code, cnt in sorted(prefix_by_type.items())
            },
            "target_in_entities": unit in set(entities),
            "target_entity_type_code": types.get(unit),
            "target_entity_name": names.get(unit),
        }
        entity_set = set(entities)
        ensembl_entities = [e for e in entities if prefix(e) == "ensembl"]

        # Baseline candidate genes.
        baseline_json = json.load(open(bjson_path, encoding="utf-8"))
        z = np.load(npz_path, allow_pickle=True)
        export_genes = [str(g) for g in z["export_genes"].tolist()]
        rec["baseline"] = {
            "json": baseline_json,
            "npz_keys": list(z.files),
            "npz_shapes": {k: list(z[k].shape) for k in z.files},
            "candidate_genes_count": len(export_genes),
            "candidate_genes_distinct": len(set(export_genes)),
            "candidate_genes_sorted_sha256": sha256_of_sorted(export_genes),
            "candidate_set_equals_ensembl_entities": set(export_genes) == set(ensembl_entities),
            "candidate_order_equals_ensembl_entities_order": export_genes == ensembl_entities,
            "npz_sha256_matches_baseline_json": (
                rec["files"]["baseline_npz"]["sha256"] == baseline_json.get("npz_sha256")),
            "baseline_json_export_genes_count_matches_npz": (
                baseline_json.get("export_genes") == len(export_genes)),
            "baseline_json_graph_nodes_matches_entities": (
                baseline_json.get("graph_nodes") == len(entities)),
        }
        candidate_set = set(export_genes)

        # Triples.
        triples = {}
        for key in ("train1", "train2", "valid", "test"):
            rows, malformed = read_triples(rec["paths"][key])
            triples[key] = rows
            rec[key] = triple_summary(rows, malformed)
        rec["row_counts"] = {k: rec[k]["rows"] for k in ("train1", "train2", "valid", "test")}
        rec["row_counts"]["entities"] = len(entities)

        # Strip counts against actual rows.
        counts = strip.get("counts", {})
        rec["strip_counts_vs_actual"] = {
            "strip_counts": counts,
            "train1_actual_minus_strip_field": rec["train1"]["rows"] - counts.get("train1", 0),
            "train1_phenotype_present_rows": rec["train1"]["relation_counts"].get("PHENOTYPE_PRESENT", 0),
            "train1_rows_minus_phenotype_present": (
                rec["train1"]["rows"]
                - rec["train1"]["relation_counts"].get("PHENOTYPE_PRESENT", 0)),
            "train2_actual_equals_strip_field": rec["train2"]["rows"] == counts.get("train2"),
            "valid_actual_equals_strip_field": rec["valid"]["rows"] == counts.get("valid"),
            "test_actual_equals_strip_field": rec["test"]["rows"] == counts.get("test"),
            "baseline_train_edges": baseline_json.get("train_edges"),
            "baseline_train_edges_equals_train1_plus_train2_actual": (
                baseline_json.get("train_edges") == rec["train1"]["rows"] + rec["train2"]["rows"]),
        }

        # Exclusion lists.
        cluster_mates = list(strip.get("cluster_mates_withheld", []))
        ancestors = [x["curie"] for x in strip.get("ancestors_stripped", [])]
        siblings = [x["curie"] for x in strip.get("siblings_stripped", [])]
        band = [x["curie"] for x in strip.get("disclosed_band", [])]
        excl_union = set(cluster_mates) | set(ancestors) | set(siblings) | {unit}
        rec["exclusions"] = {
            "target": unit,
            "cluster": strip.get("cluster"),
            "cluster_mates_withheld": cluster_mates,
            "cluster_mates_count_including_target": len(cluster_mates),
            "target_in_cluster_mates": unit in cluster_mates,
            "ancestors_stripped_curies": ancestors,
            "ancestors_stripped_count": len(ancestors),
            "ancestors_with_supervision_edges_gt0": sum(
                1 for x in strip.get("ancestors_stripped", []) if x.get("supervision_edges", 0) > 0),
            "ancestors_supervision_edges_sum": sum(
                x.get("supervision_edges", 0) for x in strip.get("ancestors_stripped", [])),
            "siblings_overlap_stripped_curies": siblings,
            "siblings_overlap_stripped_count": len(siblings),
            "siblings_sources": dict(sorted(Counter(
                x.get("source", "missing") for x in strip.get("siblings_stripped", [])).items())),
            "siblings_supervision_edges_sum": sum(
                x.get("supervision_edges", 0) for x in strip.get("siblings_stripped", [])),
            "disclosed_band_curies": band,
            "disclosed_band_count": len(band),
            "unmapped_ancestors": strip.get("unmapped_ancestors", []),
            "zero_vector_genes_excluded": strip.get("zero_vector_genes_excluded", []),
            "overlap_cluster_ancestors": sorted(set(cluster_mates) & set(ancestors)),
            "overlap_cluster_siblings": sorted(set(cluster_mates) & set(siblings)),
            "overlap_ancestors_siblings": sorted(set(ancestors) & set(siblings)),
            "overlap_band_with_exclusions": sorted(set(band) & excl_union),
            "exclusion_union_including_target_count": len(excl_union),
            "exclusion_union_excluding_target_count": len(excl_union - {unit}),
            "exclusion_union_sorted": sorted(excl_union),
            "excluded_in_entities_count": len(excl_union & entity_set),
            "cluster_mates_in_entities": sorted(set(cluster_mates) & entity_set),
        }

        # Train2 donors and target rows.
        train2 = triples["train2"]
        donor_rows = Counter(h for h, _, _ in train2)
        donors = set(donor_rows)
        rec["train2_donors"] = {
            "eligible_donor_count_from_train2_sources": len(donors),
            "eligible_donors_sorted": sorted(donors),
            "eligible_donors_sorted_sha256": sha256_of_sorted(donors),
            "donor_prefix_counts": dict(sorted(Counter(prefix(d) for d in donors).items())),
            "donor_rows_min": min(donor_rows.values()) if donor_rows else None,
            "donor_rows_median": statistics.median(donor_rows.values()) if donor_rows else None,
            "donor_rows_max": max(donor_rows.values()) if donor_rows else None,
            "donors_in_entities_count": len(donors & entity_set),
            "target_train2_rows_head": sum(1 for h, _, _ in train2 if h == unit),
            "target_train2_rows_tail": sum(1 for _, _, t in train2 if t == unit),
            "target_train2_rows_either": sum(1 for h, _, t in train2 if h == unit or t == unit),
            "intersection_donors_target": sorted(donors & {unit}),
            "intersection_donors_cluster_mates": sorted(donors & set(cluster_mates)),
            "intersection_donors_ancestors": sorted(donors & set(ancestors)),
            "intersection_donors_siblings": sorted(donors & set(siblings)),
            "intersection_donors_exclusion_union": sorted(donors & excl_union),
            "disclosed_band_donors_retained_count": len(donors & set(band)),
            "disclosed_band_not_in_donors": sorted(set(band) - donors),
            "proof_no_eligible_donor_is_excluded": len(donors & excl_union) == 0,
        }

        # Valid, test, known positives.
        valid_genes = [t for _, _, t in triples["valid"]]
        test_genes = [t for _, _, t in triples["test"]]
        target_train2_genes = [t for h, _, t in train2 if h == unit]
        known = set(target_train2_genes) | set(valid_genes) | set(test_genes)
        zero_vec = set(strip.get("zero_vector_genes_excluded", []))
        rec["positives"] = {
            "valid_rows": len(valid_genes),
            "valid_distinct_genes": len(set(valid_genes)),
            "valid_heads": sorted({h for h, _, _ in triples["valid"]}),
            "valid_relations": dict(sorted(Counter(r for _, r, _ in triples["valid"]).items())),
            "test_rows": len(test_genes),
            "test_distinct_genes": len(set(test_genes)),
            "test_heads": sorted({h for h, _, _ in triples["test"]}),
            "test_relations": dict(sorted(Counter(r for _, r, _ in triples["test"]).items())),
            "valid_test_gene_overlap": sorted(set(valid_genes) & set(test_genes)),
            "target_train2_genes": sorted(set(target_train2_genes)),
            "known_positives_distinct_count": len(known),
            "known_positives_sorted": sorted(known),
            "known_positives_sorted_sha256": sha256_of_sorted(known),
            "test_genes_sorted": sorted(set(test_genes)),
            "test_genes_in_candidates_count": len(set(test_genes) & candidate_set),
            "test_genes_not_in_candidates": sorted(set(test_genes) - candidate_set),
            "valid_genes_in_candidates_count": len(set(valid_genes) & candidate_set),
            "valid_genes_not_in_candidates": sorted(set(valid_genes) - candidate_set),
            "known_positives_in_candidates_count": len(known & candidate_set),
            "strip_key_size": counts.get("key_size"),
            "key_size_minus_known_distinct": (
                counts.get("key_size", 0) - len(known) if counts.get("key_size") is not None else None),
            "zero_vector_excluded_count": len(zero_vec),
            "zero_vector_in_candidates": sorted(zero_vec & candidate_set),
            "zero_vector_in_valid_or_test": sorted(zero_vec & (set(valid_genes) | set(test_genes))),
            "zero_vector_in_entities": sorted(zero_vec & entity_set),
        }

        # Train1 target incidence and direct leakage checks.
        train1 = triples["train1"]
        incident = []
        for h, r, t in train1:
            if h == unit:
                incident.append({"direction": "out", "relation": r, "neighbor": t})
            elif t == unit:
                incident.append({"direction": "in", "relation": r, "neighbor": h})
        by_rel_dir = Counter((e["direction"], e["relation"]) for e in incident)
        by_rel = Counter(e["relation"] for e in incident)
        neighbor_prefix = Counter(prefix(e["neighbor"]) for e in incident)
        test_set = set(test_genes)
        valid_set = set(valid_genes)
        direct_test = [e for e in incident if e["neighbor"] in test_set]
        direct_valid = [e for e in incident if e["neighbor"] in valid_set]
        direct_known = [e for e in incident if e["neighbor"] in known]
        disease_to_gene = Counter()
        gene_to_disease = Counter()
        assoc_non_hp_head = 0
        for h, r, t in train1:
            if prefix(h) in DISEASE_PREFIXES and prefix(t) == "ensembl":
                disease_to_gene[r] += 1
            if prefix(h) == "ensembl" and prefix(t) in DISEASE_PREFIXES:
                gene_to_disease[r] += 1
            if r == "ASSOCIATED_WITH" and prefix(h) != "hp":
                assoc_non_hp_head += 1
        rec["train1_target"] = {
            "direct_background_edges_incident_to_target_total": len(incident),
            "distinct_neighbors": len({e["neighbor"] for e in incident}),
            "by_relation": dict(sorted(by_rel.items())),
            "by_direction_relation": {
                f"{d}:{r}": n for (d, r), n in sorted(by_rel_dir.items())
            },
            "neighbor_prefix_counts": dict(sorted(neighbor_prefix.items())),
            "incident_edges": sorted(
                incident, key=lambda e: (e["direction"], e["relation"], e["neighbor"])),
            "any_direct_target_to_test_gene_background_edge": len(direct_test) > 0,
            "direct_target_to_test_gene_edges": direct_test,
            "direct_target_to_valid_gene_edges": direct_valid,
            "direct_target_to_known_gene_edges": direct_known,
            "target_to_ensembl_rows": sum(
                1 for e in incident
                if e["direction"] == "out" and prefix(e["neighbor"]) == "ensembl"),
            "ensembl_to_target_rows": sum(
                1 for e in incident
                if e["direction"] == "in" and prefix(e["neighbor"]) == "ensembl"),
            "strip_ctx_edges_audit": counts.get("ctx_edges_audit"),
            "strip_ctx_edges_export": counts.get("ctx_edges_export"),
            "strip_ctx_edges_disphe_removed": counts.get("ctx_edges_disphe_removed"),
            "ctx_audit_equals_incident_total": counts.get("ctx_edges_audit") == len(incident),
            "ctx_disphe_removed_equals_phenotype_present_incident": (
                counts.get("ctx_edges_disphe_removed") == by_rel.get("PHENOTYPE_PRESENT", 0)),
            "ctx_export_equals_incident_minus_phenotype_present": (
                counts.get("ctx_edges_export")
                == len(incident) - by_rel.get("PHENOTYPE_PRESENT", 0)),
        }
        rec["train1_leakage_shape"] = {
            "disease_prefix_head_to_ensembl_tail_rows_by_relation": dict(sorted(disease_to_gene.items())),
            "ensembl_head_to_disease_prefix_tail_rows_by_relation": dict(sorted(gene_to_disease.items())),
            "associated_with_rows_with_non_hp_head": assoc_non_hp_head,
        }

        rec["checks"] = {
            "train1_sha256_equals_expected": (
                rec["files"]["train1"]["sha256"] == EXPECTED_TRAIN1_SHA256),
            "train1_rows_equals_expected": rec["train1"]["rows"] == EXPECTED_TRAIN1_ROWS,
            "strip_train1_field_equals_1420095": counts.get("train1") == STRIP_TRAIN1_FIELD,
            "candidate_set_equals_ensembl_entities": rec["baseline"]["candidate_set_equals_ensembl_entities"],
            "target_train2_rows_zero": rec["train2_donors"]["target_train2_rows_either"] == 0,
            "no_eligible_donor_excluded": rec["train2_donors"]["proof_no_eligible_donor_is_excluded"],
            "no_direct_target_test_gene_edge": not rec["train1_target"]["any_direct_target_to_test_gene_background_edge"],
            "valid_test_disjoint": len(rec["positives"]["valid_test_gene_overlap"]) == 0,
            "test_genes_all_in_candidates": len(rec["positives"]["test_genes_not_in_candidates"]) == 0,
            "known_equals_valid_plus_test_distinct": (
                len(known) == len(set(valid_genes)) + len(set(test_genes))),
        }
        out["units"].append(rec)

    # Six actual co-withholding groups from distinct cluster mate sets.
    groups = {}
    for rec in out["units"]:
        if "blocker" in rec:
            continue
        key = (rec["cluster"], tuple(sorted(rec["exclusions"]["cluster_mates_withheld"])))
        groups.setdefault(key, []).append(rec["unit"])
    out["co_withholding_groups"] = [
        {
            "cluster": cluster,
            "cluster_mates_withheld_sorted": list(mates),
            "cluster_mates_count": len(mates),
            "cluster_mate_names_from_primary_entity_names": {
                m: name_union.get(m) for m in mates
            },
            "mates_with_name_missing_in_primary_entity_names": [
                m for m in mates if m not in name_union
            ],
            "primary_units_in_group": primary,
            "primary_units_count": len(primary),
        }
        for (cluster, mates), primary in sorted(groups.items())
    ]
    out["global_checks"] = {
        "n_units": len(out["units"]),
        "n_co_withholding_groups": len(out["co_withholding_groups"]),
        "all_train1_sha256_equal_expected": all(
            u.get("checks", {}).get("train1_sha256_equals_expected", False)
            for u in out["units"]),
        "distinct_train1_sha256": sorted({
            u["files"]["train1"]["sha256"] for u in out["units"] if "files" in u}),
        "all_no_eligible_donor_excluded": all(
            u.get("checks", {}).get("no_eligible_donor_excluded", False)
            for u in out["units"]),
        "all_target_train2_rows_zero": all(
            u.get("checks", {}).get("target_train2_rows_zero", False)
            for u in out["units"]),
        "any_direct_target_test_gene_edge_units": [
            u["unit"] for u in out["units"]
            if u.get("train1_target", {}).get("any_direct_target_to_test_gene_background_edge")
        ],
        "train1_rows_minus_strip_field": EXPECTED_TRAIN1_ROWS - STRIP_TRAIN1_FIELD,
    }
    if args.out:
        os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
        with open(args.out, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=2, sort_keys=False)
            fh.write("\n")
        print(f"wrote {args.out}")
    else:
        json.dump(out, sys.stdout, indent=2, sort_keys=False)
        sys.stdout.write("\n")


if __name__ == "__main__":
    main()
