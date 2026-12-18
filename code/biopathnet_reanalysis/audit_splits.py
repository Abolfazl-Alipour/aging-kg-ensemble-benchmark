#!/usr/bin/env python3
"""Build immutable audit views using the pinned official split code."""

from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
from pathlib import Path

from audit_common import (
    EXT_DIR,
    PRIMEKG_SPLITS,
    SEEDS,
    load_triples,
    normalize_node_id,
    sha256_file,
    write_json,
)

WORK_DIR = EXT_DIR / "primekg_work"
DATA_DIR = WORK_DIR / "data"
SCRIPT_DIR = WORK_DIR / "scripts"
OUTPUT_DIR = EXT_DIR / "primekg"
SPLIT_PYTHON = (
    "/path/to/home/miniconda3/bin/python"
    if Path("/path/to/home/miniconda3/bin/python").exists()
    else sys.executable
)
CORE_FILES = [
    "train1.txt",
    "train2.txt",
    "valid.txt",
    "test.txt",
    "entity_types.txt",
    "entity_names.txt",
    "entity_all_info.txt",
]
AD_IDS = [28780, 83960, 29296, 28473, 37573]


def primekg_path(split: str, seed: int) -> Path:
    return OUTPUT_DIR / f"{split}_{seed}"


def link_official_split(split: str, seed: int) -> Path:
    official = DATA_DIR / f"{split}_{seed}" / "nfbnet"
    destination = primekg_path(split, seed)
    if destination.exists():
        return destination
    if not official.exists():
        raise FileNotFoundError(f"Official split missing: {official}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    os.symlink(official, destination)
    return destination


def run_primekg_split(split: str, seed: int, dry_run: bool = False) -> Path:
    destination = primekg_path(split, seed)
    if destination.exists():
        return destination
    official = DATA_DIR / f"{split}_{seed}" / "nfbnet"
    if official.exists():
        return link_official_split(split, seed)
    wrapper = SCRIPT_DIR / "run_01_get_datasplit.py"
    command = [
        SPLIT_PYTHON,
        str(wrapper),
        "--source",
        str(DATA_DIR) + "/",
        "--split",
        split,
        "--seed",
        str(seed),
    ]
    if dry_run:
        print(" ".join(command))
        return destination
    subprocess.run(command, cwd=SCRIPT_DIR, check=split != "random")
    return link_official_split(split, seed)


def ad_internal_ids() -> list[int]:
    with (DATA_DIR / "nodes.csv").open("r", encoding="utf-8", newline="") as handle:
        node_ids = {
            row["node_index"]: normalize_node_id(row["node_id"])
            for row in csv.DictReader(handle)
        }
    disease_indices = {}
    with (DATA_DIR / "kg_directed.csv").open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            if row["y_type"] == "disease":
                disease_indices.setdefault(normalize_node_id(row["y_id"]), set()).add(
                    row["y_idx"]
                )
    internal = []
    for node_index in AD_IDS:
        candidates = disease_indices[node_ids[str(node_index)]]
        if len(candidates) != 1:
            raise ValueError(f"AD node {node_index} has TxGNN indices {candidates}")
        internal.append(int(float(next(iter(candidates)))))
    return internal


def ad_wrapper_text() -> str:
    base_wrapper = SCRIPT_DIR / "run_01_get_datasplit.py"
    prefix = base_wrapper.read_text(encoding="utf-8").rsplit("runpy.run_path", 1)[0]
    from audit_common import BIOPATHNET_DIR

    biopathnet_script = BIOPATHNET_DIR / "reproduce" / "primekg" / "01_get_datasplit.py"
    source = str(DATA_DIR) + "/"
    return prefix + f"""
import importlib.util
spec = importlib.util.spec_from_file_location(
    'primekg_splitter', {str(biopathnet_script)!r}
)
splitter = importlib.util.module_from_spec(spec)
spec.loader.exec_module(splitter)
seed = 42
split = 'alzheimers'
disease_ids = {ad_internal_ids()!r}
data = TxData(data_folder_path={source!r})
data.prepare_split(split='disease_eval', disease_eval_idx=disease_ids, seed=seed)
df_train = data.df_train
df_valid = data.df_valid
df_test = data.df_test
test_indication = df_test[df_test.relation == 'rev_indication'].replace(
    'rev_indication', 'indication'
)
test_contra = df_test[df_test.relation == 'rev_contraindication'].replace(
    'rev_contraindication', 'contraindication'
)
test_off = df_test[df_test.relation == 'rev_off-label use'].replace(
    'rev_off-label use', 'off-label use'
)
for frame in (test_indication, test_contra, test_off):
    frame[['x_type', 'y_type']] = frame[['y_type', 'x_type']]
train1, train2, valid = splitter.remove_rev_relations(df_train, df_valid)
splitter.save_data(
    {source!r}, split, seed, train1, train2, valid,
    test_indication, test_contra, test_off
)
splitter.get_entity_info(
    train1, train2, valid, test_indication, test_contra, test_off,
    {source!r}, split, seed
)
"""


def run_ad_split(dry_run: bool = False) -> Path:
    destination = primekg_path("alzheimers", 42)
    if destination.exists() and load_triples(destination / "test.txt"):
        return destination
    official = DATA_DIR / "alzheimers_42" / "nfbnet"
    if not load_triples(official / "test.txt"):
        wrapper = SCRIPT_DIR / "run_ad_split.py"
        if dry_run:
            print(f"Write {wrapper} and run it with {SPLIT_PYTHON}")
            return destination
        wrapper.write_text(ad_wrapper_text(), encoding="utf-8")
        subprocess.run([SPLIT_PYTHON, str(wrapper)], cwd=SCRIPT_DIR, check=True)
    return link_official_split("alzheimers", 42)


def split_manifest(split: str, seed: int) -> dict:
    path = primekg_path(split, seed)
    files = {}
    for filename in CORE_FILES:
        file_path = path / filename
        if file_path.exists():
            files[filename] = {
                "bytes": file_path.stat().st_size,
                "sha256": sha256_file(file_path),
            }
    return {
        "split": split,
        "seed": seed,
        "path": str(path),
        "counts": {
            filename: len(load_triples(path / f"{filename}.txt"))
            for filename in ("train1", "train2", "valid", "test")
        },
        "files": files,
    }


def ensure_all(dry_run: bool = False) -> dict:
    manifests = []
    for split in PRIMEKG_SPLITS:
        for seed in SEEDS:
            run_primekg_split(split, seed, dry_run=dry_run)
            if not dry_run:
                manifests.append(split_manifest(split, seed))
    run_ad_split(dry_run=dry_run)
    if not dry_run:
        manifests.append(split_manifest("alzheimers", 42))
    return {
        "official_code": "BioPathNet b051a90 and TxGNN 1000aac",
        "seeds": SEEDS,
        "splits": [*PRIMEKG_SPLITS, "alzheimers"],
        "manifests": manifests,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = ensure_all(dry_run=args.dry_run)
    if not args.dry_run:
        output = args.output or EXT_DIR / "primekg_split_manifest.json"
        write_json(output, result)
        print(json.dumps({"output": str(output), "n_manifests": len(result["manifests"])}))


if __name__ == "__main__":
    main()
