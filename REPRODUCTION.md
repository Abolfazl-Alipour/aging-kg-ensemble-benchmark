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

Checkpoints from the original runs (62 files, about 5.3 GB) and exact exports (about 2.9 GB) are release-archive material, identified by `manifests/checkpoint_sha256.txt`. Until that archive is published, Tier 3 retraining produces new checkpoints rather than byte-identical ones; seed-level variation is reported in the paper.

## Environment

Python 3.12. Quick verification needs only the standard library plus numpy. Full analyses used numpy, scipy, scikit-learn, pandas, matplotlib, and PyTorch for BioPathNet inference/training. See `requirements.txt` and `environment.yml`. Exact original environment locks were not preserved beside every analysis script; this is a stated limit, not a hidden one.

## Checkpoints (no GPU, no retraining)

All 62 BioPathNet checkpoints are packaged as GitHub Release assets: `checkpoints-wave1.tar.part00`, `checkpoints-wave1.tar.part01` (40 primary/probe checkpoints, 3.4 GB), `checkpoints-wave2-secondary.tar` (16 secondary, 1.4 GB), `checkpoints-shuffle.tar` (6 shuffle controls, 513 MB). Total 5.2 GB. Every checkpoint SHA256 verified against `manifests/checkpoint_sha256.txt` (62 of 62 OK). Release asset hashes are in `manifests/checkpoint_release_sha256.txt`.

```bash
cat checkpoints-wave1.tar.part00 checkpoints-wave1.tar.part01 > checkpoints-wave1.tar
tar -xf checkpoints-wave1.tar && tar -xf checkpoints-wave2-secondary.tar && tar -xf checkpoints-shuffle.tar
sha256sum -c manifests/checkpoint_sha256.txt
```

Checkpoint format: PyTorch `.pth` state files, about 84 to 92 MB each. Loading code: `code/regrade/regrade_model.py` (CPU inference, `--threads` flag; original regrade ran 61 passes on CPU, about 45 seconds inference per primary unit). Score vectors from those checkpoints are already in `artifacts/score_vectors/`, so regrading needs no checkpoint loading at all. Checkpoint loading was not re-executed in the packaging environment (no PyTorch installed; `.pth` is pickle-based, load only from the verified release hashes).
