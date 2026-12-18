# Reproduction tiers

## Tier 1: quick verification (this repository only)

```bash
python3 scripts/verify_headline.py
python3 -m pytest tests/ -q   # optional
```

Recomputes headline aggregates from per-unit and per-seed files, checks group results and published-split margins, and validates all 61 score vectors and 35 baseline vectors. No downloads. This tier does not retrain any model.

## Tier 2: score-level regrading (source download required)

1. Run `python3 scripts/download_sources.py` to fetch OptimusKG version 2.0, Mondo, BioPathNet (pinned commit b051a90), and TxGNN splits from their original sources.
2. Rebuild exact exports from source plus the published unit and cluster definitions. Verify each `train1.txt` is 76,344,023 bytes and 1,431,945 lines (`manifests/export_inventory.txt`).
3. Regrade `artifacts/score_vectors/` and `artifacts/baselines/` with `code/regrade/regrade_grade.py` and `code/consensus/recompute_consensus.py`.

Why the download step exists: OptimusKG and PrimeKG integrate sources with noncommercial and share-alike terms, so derived edge lists are not redistributed here.

## Tier 3: end-to-end rebuild and retraining

1. Tier 2 source download and export rebuild.
2. Train BioPathNet with `code/training/` and `code/configs/` (six layers, hidden 32, one pass, seeds in result filenames).
3. Run the ensemble with `code/ensemble/robust_method.py` (five seeds).
4. Run training-disease selection, controls, and profile analyses from `code/donor/`, `code/controls/`, `code/profile/`.

Checkpoints from the original runs (62 files, about 5.3 GB) and exact exports (about 2.9 GB) are release-archive material, identified by `manifests/checkpoint_sha256.txt`. The checkpoint archive is published as GitHub Release v1.0; see Checkpoints below.

## Environment

Quick verification needs only the standard library plus numpy and runs on Python 3.12. Checkpoint loading requires Python <3.11 because TorchDrug 0.2.1 requires it. Verified checkpoint-loading environment (2026-12-18, CPU): Python 3.10.22, torch 2.0.1+cpu, torchdrug 0.2.1, torch-scatter 2.1.1+pt20cpu, torch-cluster 1.6.3+pt20cpu, torch-sparse 0.6.18+pt20cpu, torch-spline-conv 1.2.2+pt20cpu, numpy 1.26.4, scipy 1.15.3, setuptools 80.9.0. See `requirements-checkpoint.txt`. Exact original environment locks were not preserved beside every analysis script; this is a stated limit, not a hidden one.

```bash
uv python install 3.10
uv venv --python 3.10 .venv-ckpt310
uv pip install --python .venv-ckpt310/bin/python --index-url https://download.pytorch.org/whl/cpu "torch==2.0.1+cpu"
uv pip install --python .venv-ckpt310/bin/python --find-links https://data.pyg.org/whl/torch-2.0.0+cpu.html torch-scatter==2.1.1 torch-cluster torch-sparse torch-spline-conv
uv pip install --python .venv-ckpt310/bin/python torchdrug==0.2.1 "numpy==1.26.4" "setuptools==80.9.0"
```

## Checkpoints (no GPU, no retraining)

All 62 BioPathNet checkpoints are packaged as GitHub Release v1.0 assets. Wave 1 (40 primary/probe checkpoints, 3.4 GB) is split into eight parts, `checkpoints-wave1.tar.part000` through `checkpoints-wave1.tar.part007`. Wave 2 secondary (16 checkpoints, 1.4 GB) is split into four parts, `checkpoints-wave2-secondary.tar.part000` through `checkpoints-wave2-secondary.tar.part003`. Shuffle controls (6 checkpoints, 513 MB) are `checkpoints-shuffle.tar`. Each split part is at most 450 MiB. Total 5.2 GB. Release asset hashes are in `SHA256SUMS-release.txt` and `manifests/checkpoint_release_sha256.txt`. Every extracted checkpoint is verified against `manifests/checkpoint_sha256.txt` (62 of 62).

Use `scripts/download_checkpoints.sh`, or manually:

```bash
sha256sum -c SHA256SUMS-release.txt
cat checkpoints-wave1.tar.part000 checkpoints-wave1.tar.part001 checkpoints-wave1.tar.part002 checkpoints-wave1.tar.part003 checkpoints-wave1.tar.part004 checkpoints-wave1.tar.part005 checkpoints-wave1.tar.part006 checkpoints-wave1.tar.part007 > checkpoints-wave1.tar
cat checkpoints-wave2-secondary.tar.part000 checkpoints-wave2-secondary.tar.part001 checkpoints-wave2-secondary.tar.part002 checkpoints-wave2-secondary.tar.part003 > checkpoints-wave2-secondary.tar
tar -xf checkpoints-wave1.tar
tar -xf checkpoints-wave2-secondary.tar
tar -xf checkpoints-shuffle.tar
sha256sum -c manifests/checkpoint_sha256.txt
```

Checkpoint format: PyTorch `.pth` state files, about 84 to 92 MB each. Loading code: `code/regrade/regrade_model.py` (CPU inference, `--threads` flag; original regrade ran 61 passes on CPU, about 45 seconds inference per primary unit). Score vectors from those checkpoints are already in `artifacts/score_vectors/`, so regrading needs no checkpoint loading at all. Checkpoint loading was re-executed on CPU on 2026-12-18 in the verified Python 3.10.22 environment above: `mondo__0000828_keep_disphe_pass1.pth` (SHA-256 `1e90c8d20a7159886d48d5a5fea90d93d2cde16edf4139a1ebe65d5a91b8113e`, matching `manifests/checkpoint_sha256.txt`) loaded with `torch.load(..., map_location="cpu", weights_only=False)` after importing torchdrug. It contains `model` and `optimizer`; the model state dict has 43 entries, 41 float32 tensors, 403,073 parameters, all finite. CPU inference was not re-executed from the public repository alone because exact exports are not redistributed and upstream BioPathNet code must be fetched separately. `.pth` is pickle-based; load only hash-verified release files.
