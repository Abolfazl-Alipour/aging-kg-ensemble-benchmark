#!/usr/bin/env python3
"""
Step 0: Data Inventory and Acquisition for the BioPathNet Trivial-Null Audit.
CPU-only. Does NOT modify the BioPathNet clone (strictly read-only).
Inputs from <downloads>/{BioPathNet,TxGNN,primekg} (see
scripts/download_sources.py); prepared datasets go to
<work>/published/external/ and the inventory summary to
<work>/published/reports/step0_inventory.json.
--primekg-only prepares only the PrimeKG/TxGNN splits (the minimal
published-split pipeline); the full run also fetches PC_KEGG_0602 (Git LFS),
lnctardppi inventory, and synthetic-lethality splits (KR4SL clone).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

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


def parse_git_lfs_pointer(path: Path) -> tuple[str, int] | None:
    """Return (sha256_oid, size_bytes) if file is a Git LFS pointer, else None."""
    if not path.exists():
        return None
    with path.open("rb") as f:
        head = f.read(512)
    text = head.decode("utf-8", errors="ignore")
    if not text.startswith("version https://git-lfs.github.com/spec/v1"):
        return None
    oid = None
    size = None
    for line in text.splitlines():
        if line.startswith("oid sha256:"):
            oid = line.split("oid sha256:", 1)[1].strip()
        elif line.startswith("size "):
            size = int(line.split("size ", 1)[1].strip())
    if oid and size is not None:
        return oid, size
    return None


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while True:
            chunk = f.read(1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def fetch_lfs_objects(src_dir: Path, dst_dir: Path, repo_url: str) -> dict:
    """Download Git LFS objects via GitHub LFS Batch API and verify SHA-256."""
    dst_dir.mkdir(parents=True, exist_ok=True)
    pointers = {}
    for fname in ["entity_names.txt", "entity_types.txt", "train1.txt", "train2.txt", "valid.txt", "test.txt"]:
        fpath = src_dir / fname
        ptr = parse_git_lfs_pointer(fpath)
        if ptr is not None:
            pointers[fname] = {"oid": ptr[0], "size": ptr[1]}

    if not pointers:
        return {"status": "not_lfs"}

    all_verified = True
    for fname, meta in pointers.items():
        out_path = dst_dir / fname
        if not out_path.exists() or out_path.stat().st_size != meta["size"] or sha256_file(out_path) != meta["oid"]:
            all_verified = False
            break

    if not all_verified:
        batch_url = f"{repo_url.rstrip('/')}/info/lfs/objects/batch"
        payload = {
            "operation": "download",
            "transfers": ["basic"],
            "objects": [{"oid": m["oid"], "size": m["size"]} for m in pointers.values()],
        }
        req = urllib.request.Request(
            batch_url,
            data=json.dumps(payload).encode("utf-8"),
            headers={
                "Accept": "application/vnd.git-lfs+json",
                "Content-Type": "application/vnd.git-lfs+json",
                "User-Agent": "git-lfs/3.0.0",
            },
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=60) as resp:
            batch_resp = json.loads(resp.read().decode("utf-8"))

        oid_to_href = {}
        for obj in batch_resp.get("objects", []):
            href = obj.get("actions", {}).get("download", {}).get("href")
            if href:
                oid_to_href[obj["oid"]] = href

        for fname, meta in pointers.items():
            out_path = dst_dir / fname
            if out_path.exists() and out_path.stat().st_size == meta["size"] and sha256_file(out_path) == meta["oid"]:
                print(f"  [LFS] {fname} already verified ({meta['size']} bytes)")
                continue
            href = oid_to_href.get(meta["oid"])
            if not href:
                raise RuntimeError(f"Missing LFS download href for {fname} ({meta['oid']})")
            print(f"  [LFS] Downloading {fname} ({meta['size']} bytes)...")
            urllib.request.urlretrieve(href, out_path)
            actual_sha = sha256_file(out_path)
            if actual_sha != meta["oid"]:
                raise RuntimeError(f"SHA-256 mismatch for {fname}: expected {meta['oid']}, got {actual_sha}")
            print(f"  [LFS] Verified {fname} sha256={actual_sha[:16]}...")

    return {"status": "obtained_via_github_lfs_batch_api", "files": pointers}


def count_tsv_stats(task_dir: Path) -> dict:
    """Count lines, unique entities, relations, and node types in a BioPathNet task folder."""
    stats = {"path": str(task_dir)}
    all_edge_nodes = set()
    all_relations = set()
    for split in ["train1.txt", "train2.txt", "valid.txt", "test.txt"]:
        p = task_dir / split
        if p.exists():
            n_lines = 0
            rels = set()
            nodes = set()
            rel_counts = {}
            with p.open("r", encoding="utf-8") as f:
                for line in f:
                    line = line.rstrip("\r\n")
                    if not line:
                        continue
                    parts = line.split("\t")
                    if len(parts) >= 3:
                        n_lines += 1
                        nodes.add(parts[0])
                        rels.add(parts[1])
                        nodes.add(parts[2])
                        rel_counts[parts[1]] = rel_counts.get(parts[1], 0) + 1
            all_edge_nodes.update(nodes)
            all_relations.update(rels)
            stats[split] = {
                "edges": n_lines,
                "unique_nodes": len(nodes),
                "unique_relations_count": len(rels),
                "relation_counts": rel_counts,
            }
        else:
            stats[split] = None

    ent_types_path = task_dir / "entity_types.txt"
    if ent_types_path.exists():
        type_counts = {}
        total_ent = 0
        with ent_types_path.open("r", encoding="utf-8") as f:
            for line in f:
                line = line.rstrip("\r\n")
                if not line:
                    continue
                parts = line.split("\t")
                total_ent += 1
                t = parts[1] if len(parts) > 1 else "unknown"
                type_counts[t] = type_counts.get(t, 0) + 1
        stats["entity_types"] = {"total_entities": total_ent, "by_type": type_counts}
    else:
        stats["entity_types"] = None

    stats["total_unique_nodes_in_edges"] = len(all_edge_nodes)
    stats["total_unique_relations"] = len(all_relations)
    return stats


def setup_primekg_splits() -> dict:
    """Prepare PrimeKG splits using reproduce/primekg/01_get_datasplit.py on CPU."""
    primekg_work = EXT_DIR / "primekg_work"
    primekg_data = primekg_work / "data"
    primekg_out = EXT_DIR / "primekg"
    primekg_data.mkdir(parents=True, exist_ok=True)
    primekg_out.mkdir(parents=True, exist_ok=True)

    # 1. TxGNN clone from downloads (pinned 1000aac by download_sources.py);
    #    fall back to cloning into the work tree when absent.
    txgnn_dir = TXGNN_DIR
    if not txgnn_dir.exists():
        txgnn_dir = EXT_DIR / "TxGNN"
        if not txgnn_dir.exists():
            print("  [PrimeKG] TxGNN not in downloads; cloning mims-harvard/TxGNN...")
            subprocess.run(["git", "clone", "https://github.com/mims-harvard/TxGNN.git", str(txgnn_dir)], check=True)
        subprocess.run(["git", "-C", str(txgnn_dir), "checkout", "1000aac"], check=True)

    # 2. Symlink kg.csv from downloads/primekg and disease_files from
    #    wherever the downloads tree carries them.
    local_kg = PRIMEKG_DIR / "kg.csv"
    if not (primekg_data / "kg.csv").exists():
        if not local_kg.is_file():
            raise FileNotFoundError(
                f"PrimeKG kg.csv not found at {local_kg}; run "
                "scripts/download_sources.py --only primekg,txgnn,biopathnet "
                "--out downloads first")
        os.symlink(local_kg.resolve(), primekg_data / "kg.csv")

    if not (primekg_data / "disease_files").exists():
        df_candidates = [txgnn_dir / "data" / "disease_files",
                         txgnn_dir / "disease_files",
                         BIOPATHNET_DIR / "reproduce" / "primekg" / "disease_files",
                         PRIMEKG_DIR / "disease_files"]
        df_candidates += sorted(txgnn_dir.glob("**/disease_files")) if txgnn_dir.exists() else []
        df_candidates += sorted(BIOPATHNET_DIR.glob("**/disease_files")) if BIOPATHNET_DIR.exists() else []
        local_df = next((c for c in df_candidates if c.is_dir()), None)
        if local_df is None:
            raise FileNotFoundError(
                "TxGNN disease_files/ (per-area split CSVs) not found under "
                f"{txgnn_dir}, {BIOPATHNET_DIR}, or {PRIMEKG_DIR}. "
                "download_sources.py does not fetch them; they must come with "
                "the TxGNN/BioPathNet clone or be placed at "
                f"{PRIMEKG_DIR}/disease_files/.")
        os.symlink(local_df.resolve(), primekg_data / "disease_files")

    # 3. Download node.csv and edges.csv from Harvard Dataverse if not present
    node_csv = primekg_data / "node.csv"
    if (not node_csv.exists() or node_csv.stat().st_size == 0) and (PRIMEKG_DIR / "node.csv").is_file():
        os.symlink((PRIMEKG_DIR / "node.csv").resolve(), node_csv)
    if not node_csv.exists() or node_csv.stat().st_size == 0:
        print("  [PrimeKG] Downloading node.csv from Harvard Dataverse (6180617)...")
        subprocess.run(
            ["curl", "-sL", "https://dataverse.harvard.edu/api/access/datafile/6180617", "-o", str(node_csv)],
            check=True,
        )
    nodes_csv = primekg_data / "nodes.csv"
    if nodes_csv.is_symlink() or not nodes_csv.exists():
        if nodes_csv.is_symlink():
            nodes_csv.unlink()
        print("  [PrimeKG] Converting tab-separated node.csv to comma-separated nodes.csv...")
        df_node = pd.read_csv(node_csv, sep="\t", low_memory=False)
        df_node.to_csv(nodes_csv, sep=",", index=False)

    edges_csv = primekg_data / "edges.csv"
    if (not edges_csv.exists() or edges_csv.stat().st_size == 0) and (PRIMEKG_DIR / "edges.csv").is_file():
        os.symlink((PRIMEKG_DIR / "edges.csv").resolve(), edges_csv)
    if not edges_csv.exists() or edges_csv.stat().st_size == 0:
        print("  [PrimeKG] Downloading edges.csv from Harvard Dataverse (6180616)...")
        subprocess.run(
            ["curl", "-sL", "https://dataverse.harvard.edu/api/access/datafile/6180616", "-o", str(edges_csv)],
            check=True,
        )

    # 4. Create lightweight dgl and goatools stubs so TxData.prepare_split runs on CPU without DGL/goatools
    stub_dir = primekg_work / "dgl_stub"
    stub_pkg = stub_dir / "dgl"
    (stub_pkg / "data").mkdir(parents=True, exist_ok=True)
    (stub_pkg / "__init__.py").write_text(
        "class _DummyGraph:\n    ntypes = []\n    etypes = []\n    canonical_etypes = []\n    nodes = {}\ndef heterograph(*args, **kwargs):\n    return _DummyGraph()\n",
        encoding="utf-8",
    )
    (stub_pkg / "ops.py").write_text(
        "def edge_softmax(*args, **kwargs):\n    return None\n",
        encoding="utf-8",
    )
    (stub_pkg / "function.py").write_text("", encoding="utf-8")
    (stub_pkg / "data" / "__init__.py").write_text("", encoding="utf-8")
    (stub_pkg / "data" / "utils.py").write_text(
        "def save_graphs(*args, **kwargs):\n    return None\n",
        encoding="utf-8",
    )
    goa_pkg = stub_dir / "goatools" / "godag"
    goa_pkg.mkdir(parents=True, exist_ok=True)
    (stub_dir / "goatools" / "__init__.py").write_text("", encoding="utf-8")
    (goa_pkg / "__init__.py").write_text("", encoding="utf-8")
    (goa_pkg / "obo_optional_attributes.py").write_text(
        "class OboOptionalAttrs:\n    pass\n",
        encoding="utf-8",
    )
    (goa_pkg / "typedef.py").write_text(
        "class TypeDef:\n    def __init__(self):\n        self.item_id = ''\ndef add_to_typedef(*args, **kwargs):\n    pass\n",
        encoding="utf-8",
    )

    scripts_dir = primekg_work / "scripts"
    scripts_dir.mkdir(parents=True, exist_ok=True)
    wrapper_script = scripts_dir / "run_01_get_datasplit.py"
    wrapper_script.write_text(
        f"""import sys
sys.path.insert(0, {repr(str(stub_dir))})
sys.path.insert(0, {repr(str(txgnn_dir))})
import pandas as pd
if not hasattr(pd.DataFrame, 'append'):
    pd.DataFrame.append = lambda self, other, ignore_index=False, **kwargs: pd.concat([self, other], ignore_index=ignore_index)
import txgnn
import txgnn.utils as txutils
from txgnn import TxData
txutils.create_dgl_graph = lambda df_train, df: None
_orig_prep = TxData.prepare_split
def _patched_prep(self, *args, **kwargs):
    res = _orig_prep(self, *args, **kwargs)
    import os
    nodes_df = pd.read_csv(os.path.join(self.data_folder, 'nodes.csv'))
    nodes_df['id_str'] = nodes_df['node_id'].apply(txutils.convert2str)
    key2idx = dict(zip(zip(nodes_df['node_type'], nodes_df['id_str']), nodes_df['node_index']))
    for attr in ('df', 'df_train', 'df_valid', 'df_test'):
        d = getattr(self, attr, None)
        if d is not None and 'x_index' not in d.columns:
            x_id_s = d['x_id'].apply(txutils.convert2str)
            y_id_s = d['y_id'].apply(txutils.convert2str)
            x_idx_col = [key2idx.get((t, i)) for t, i in zip(d['x_type'], x_id_s)]
            y_idx_col = [key2idx.get((t, i)) for t, i in zip(d['y_type'], y_id_s)]
            is_rev = d['relation'].str.startswith('rev_')
            d['x_index'] = [y if r else x for x, y, r in zip(x_idx_col, y_idx_col, is_rev)]
            d['y_index'] = [x if r else y for x, y, r in zip(x_idx_col, y_idx_col, is_rev)]
    return res
TxData.prepare_split = _patched_prep
import runpy
runpy.run_path({repr(str(BIOPATHNET_DIR / 'reproduce' / 'primekg' / '01_get_datasplit.py'))}, run_name='__main__')
""",
        encoding="utf-8",
    )

    splits = ["adrenal_gland", "anemia", "cardiovascular", "cell_proliferation", "mental_health", "random"]
    results = {}
    conda_python = os.environ.get("BENCH_PYTHON", sys.executable)

    for sp in splits:
        nfbnet_dir = primekg_data / f"{sp}_42" / "nfbnet"
        sp_out = primekg_out / f"{sp}_42"
        if not (nfbnet_dir / "test.txt").exists() or not (nfbnet_dir / "train1.txt").exists():
            print(f"  [PrimeKG] Running 01_get_datasplit.py for split={sp}, seed=42...")
            # Create dummy random.csv if split=='random' so line 131 of 01_get_datasplit.py doesn't fail after saving
            rand_csv = primekg_data / "disease_files" / "random.csv"
            if sp == "random" and not rand_csv.exists():
                # Do not modify data/raw/txgnn/disease_files if it's a symlink; copy disease_files to a local dir if needed
                pass
            subprocess.run(
                [
                    conda_python,
                    str(wrapper_script),
                    "--source",
                    str(primekg_data) + "/",
                    "--split",
                    sp,
                    "--seed",
                    "42",
                ],
                cwd=str(scripts_dir),
                check=False if sp == "random" else True,
            )
        if not sp_out.exists() and nfbnet_dir.exists():
            os.symlink(nfbnet_dir, sp_out)
        if sp_out.exists():
            results[sp] = count_tsv_stats(sp_out)

    return results


def prepare_one_synleth_split(input_dir: Path, output_dir: Path, raw_df: pd.DataFrame | None, thr: float | None) -> dict:
    """Exact execution of reproduce/synleth/02_prepare_data.py lines 41-121."""
    output_dir.mkdir(parents=True, exist_ok=True)
    if not (output_dir / "test.txt").exists() or not (output_dir / "train1.txt").exists():
        facts = pd.read_csv(input_dir / "facts.txt", sep=" ", names=["h", "r", "t"], dtype=str)
        entities = pd.read_csv(input_dir / "entities.txt", sep=" ", names=["node", "index", "type"], dtype=str)
        train = pd.read_csv(input_dir / "train_filtered.txt", sep=" ", names=["h", "r", "t"], dtype=str)
        valid = pd.read_csv(input_dir / "valid_filtered.txt", sep=" ", names=["h", "r", "t"], dtype=str)
        test = pd.read_csv(input_dir / "test_filtered.txt", sep=" ", names=["h", "r", "t"], dtype=str)
        facts["split"] = "train1"
        train["split"] = "train2"
        valid["split"] = "valid"
        test["split"] = "test"
        data = pd.concat([train, valid, test], ignore_index=True)
        all_df = pd.concat([data, facts], ignore_index=True)
        all_df["ht"] = all_df["h"] + "_" + all_df["t"]

        all_sort = all_df.copy()
        all_sort[["x", "y", "z"]] = np.sort(all_sort[["h", "t", "r"]], axis=1)
        all_sort["dup"] = all_sort.duplicated(["x", "y", "z"])
        all_noRev = all_sort.drop_duplicates(["x", "y", "z"]).drop(columns=["x", "y", "z"], axis=1)

        if raw_df is not None and thr is not None and thr > 0.0:
            filtered = raw_df[raw_df["r.statistic_score"] < thr]
            todrop_1 = set(filtered["n1.name"].astype(str) + "_" + filtered["n2.name"].astype(str))
            all_noRev_filt = all_noRev[~all_noRev["ht"].isin(todrop_1)]
        else:
            all_noRev_filt = all_noRev

        all_noRev_filt.loc[all_noRev_filt.split == "train1"][["h", "r", "t"]].to_csv(
            output_dir / "train1.txt", index=False, header=False, sep="\t"
        )
        all_noRev_filt.loc[all_noRev_filt.split == "train2"][["h", "r", "t"]].to_csv(
            output_dir / "train2.txt", index=False, header=False, sep="\t"
        )
        all_noRev_filt.loc[all_noRev_filt.split == "valid"][["h", "r", "t"]].to_csv(
            output_dir / "valid.txt", index=False, header=False, sep="\t"
        )
        all_noRev_filt.loc[all_noRev_filt.split == "test"][["h", "r", "t"]].to_csv(
            output_dir / "test.txt", index=False, header=False, sep="\t"
        )

        entities.sort_values(by=["type"], inplace=True)
        entities["type_id"] = entities["type"].astype("category").cat.codes
        entities[["node", "node"]].to_csv(output_dir / "entity_names.txt", index=False, header=False, sep="\t")
        entities[["node", "type_id"]].to_csv(output_dir / "entity_types.txt", index=False, header=False, sep="\t")

    return count_tsv_stats(output_dir)


def setup_synleth_splits() -> dict:
    """Prepare Synthetic Lethality splits following reproduce/synleth/."""
    synleth_out = EXT_DIR / "synleth"
    synleth_out.mkdir(parents=True, exist_ok=True)

    # 1. Clone KR4SL at commit 61b5c84
    kr4sl_dir = EXT_DIR / "KR4SL"
    if not kr4sl_dir.exists():
        print("  [SynLeth] Cloning JieZheng-ShanghaiTech/KR4SL...")
        subprocess.run(["git", "clone", "https://github.com/JieZheng-ShanghaiTech/KR4SL.git", str(kr4sl_dir)], check=True)
    subprocess.run(["git", "-C", str(kr4sl_dir), "checkout", "61b5c84"], check=True)

    # 2. Check official SynLethDB URL status
    official_url = "https://synlethdb.sist.shanghaitech.edu.cn/v2/static/download/SL/Human_SL.csv"
    official_status = None
    try:
        req = urllib.request.Request(official_url, method="HEAD", headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=15) as resp:
            official_status = f"HTTP {resp.status}"
    except urllib.error.HTTPError as e:
        official_status = f"HTTP {e.code} {e.reason}"
    except Exception as e:
        official_status = f"Error: {e}"

    # 3. Download Human_SL.csv from public GitHub mirror for thr=0.3 verification
    human_sl_csv = synleth_out / "Human_SL.csv"
    mirror_url = "https://raw.githubusercontent.com/wyl20181914/MGHK4SL/main/Human_SL.csv"
    if not human_sl_csv.exists() or human_sl_csv.stat().st_size == 0:
        print("  [SynLeth] Downloading Human_SL.csv from mirror for thr=0.3 comparison...")
        urllib.request.urlretrieve(mirror_url, human_sl_csv)

    raw_df = pd.read_csv(human_sl_csv)

    print("  [SynLeth] Building transductive_thr00 (unthresholded KR4SL)...")
    trans_00 = prepare_one_synleth_split(kr4sl_dir / "data" / "transductive", synleth_out / "transductive_thr00", None, 0.0)

    print("  [SynLeth] Building transductive_thr03 (thresholded 0.3 via mirror Human_SL.csv)...")
    trans_03 = prepare_one_synleth_split(kr4sl_dir / "data" / "transductive", synleth_out / "transductive_thr03", raw_df, 0.3)

    return {
        "official_synlethdb_url": official_url,
        "official_synlethdb_status": official_status,
        "kr4sl_commit": "61b5c84",
        "mirror_url": mirror_url,
        "mirror_human_sl_sha256": sha256_file(human_sl_csv),
        "mirror_human_sl_bytes": human_sl_csv.stat().st_size,
        "transductive_thr00": trans_00,
        "transductive_thr03": trans_03,
        "inductive_note": "reproduce/synleth/02_prepare_data.py only defines transductive preparation (input_dir = ./KR4SL.../data/transductive/original/)",
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--primekg-only", action="store_true",
                    help="only prepare PrimeKG/TxGNN splits (skip PC_KEGG_0602, "
                         "lnctardppi, synthetic lethality)")
    ap.add_argument("--work", type=Path, default=None,
                    help="work tree; published outputs go to <work>/published "
                         "(default: BENCH_WORK or repo work/)")
    ap.add_argument("--downloads", type=Path, default=None,
                    help="downloads tree with BioPathNet/TxGNN/primekg "
                         "(default: BENCH_DOWNLOADS or repo downloads/)")
    args = ap.parse_args()
    global ROOT, EXT_DIR, REPORT_DIR, DOWNLOADS, BIOPATHNET_DIR, TXGNN_DIR, PRIMEKG_DIR
    if args.work is not None:
        ROOT = args.work / "published"
        EXT_DIR = ROOT / "external"
        REPORT_DIR = ROOT / "reports"
    if args.downloads is not None:
        DOWNLOADS = args.downloads
        BIOPATHNET_DIR = DOWNLOADS / "BioPathNet"
        TXGNN_DIR = DOWNLOADS / "TxGNN"
        PRIMEKG_DIR = DOWNLOADS / "primekg"
    EXT_DIR.mkdir(parents=True, exist_ok=True)
    REPORT_DIR.mkdir(parents=True, exist_ok=True)

    inventory = {}
    if not args.primekg_only:
        # 1. Task 5: lncRNA-target (data/lnctardppi)
        print("=== [1/4] Checking Task 5: lncRNA-target (data/lnctardppi) ===")
        lnctard_dir = BIOPATHNET_DIR / "data" / "lnctardppi"
        inventory["lnctardppi"] = {
            "status": "obtained_in_repo",
            "stats": count_tsv_stats(lnctard_dir),
        }

        # 2. Task 1: Gene function (data/PC_KEGG_0602)
        print("=== [2/4] Checking Task 1: Gene function (data/PC_KEGG_0602) ===")
        pckegg_repo_dir = BIOPATHNET_DIR / "data" / "PC_KEGG_0602"
        pckegg_ext_dir = EXT_DIR / "PC_KEGG_0602"
        lfs_res = fetch_lfs_objects(pckegg_repo_dir, pckegg_ext_dir, "https://github.com/emyyue/BioPathNet.git")
        inventory["PC_KEGG_0602"] = {
            "status": lfs_res["status"],
            "lfs_objects": lfs_res.get("files"),
            "stats": count_tsv_stats(pckegg_ext_dir),
        }

    # 3. Tasks 2 & 3: PrimeKG drug-disease splits
    print("=== [3/4] Preparing Tasks 2 & 3: PrimeKG splits ===")
    primekg_res = setup_primekg_splits()
    inventory["primekg"] = {
        "status": "obtained_via_01_get_datasplit",
        "splits": primekg_res,
    }

    if not args.primekg_only:
        # 4. Task 4: Synthetic lethality
        print("=== [4/4] Preparing Task 4: Synthetic lethality splits ===")
        synleth_res = setup_synleth_splits()
        inventory["synleth"] = synleth_res

    out_json = REPORT_DIR / "step0_inventory.json"
    out_json.write_text(json.dumps(inventory, indent=2), encoding="utf-8")
    print(f"\nSaved Step 0 inventory to {out_json}")


if __name__ == "__main__":
    main()
