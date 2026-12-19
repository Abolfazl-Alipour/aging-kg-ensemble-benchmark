# Reproduction

One command reproduces the whole project on CPU:

```bash
./reproduce.sh
```

Quick check of the released result files only, no downloads:

```bash
./reproduce.sh --quick
```

## Stages

Run one stage with `./reproduce.sh --stage NAME`. Stages are resumable; completed outputs are skipped. Set `WORKERS=N` for checkpoint-inference and ensemble parallelism (ensemble units are independent; per-seed/unit/disease random streams make the split design-identical). All fetched sources go to `downloads/`; all rebuilt and regenerated material goes to `work/`. Neither is in git.

1. `env`: installs `uv` into `.bootstrap/` if needed and creates two environments. `.venv-repro` is Python 3.10 with pinned `requirements.txt` and `requirements-checkpoint.txt` (PyTorch 2.0.1+cpu, TorchDrug 0.2.1, PyG wheels; TorchDrug requires Python below 3.11) and runs downloads, exports, baselines, inference, grading, consensus, and the published-split stage (TxGNN split generation imports torch). `.venv-analysis` is Python 3.12 with pinned `requirements-analysis.txt` (scikit-learn 1.9.1, which requires Python 3.11 or later) and runs the ensemble, temporal, and controls stages. The gradient-boosting numbers reproduce exactly only with scikit-learn 1.9.1: Werner seed 20261216 GBM mean reciprocal rank is 0.00897986621248657 with 1.9.1, matching the released per-seed table, and differs with 1.7.2 and 1.8.0. Ensemble candidate order is canonicalized to the released baseline gene order, because rebuilt exports can order genes differently and training-row sampling indexes genes.
2. `download`: `scripts/download_sources.py` fetches, version-pinned and checksum-verified, OptimusKG v2.0 (37 parquet files from Harvard Dataverse doi:10.7910/DVN/IYNGEV pinned to version 2.0; the DOI now resolves to a newer graph, so do not download unpinned), Mondo release v2026-07-06, BioPathNet at commit `b051a90`, TxGNN at commit `1000aac`, and PrimeKG tables. Provenance is written to `downloads/SOURCES.json`.
3. `exports`: `code/exports/build_exports.py` ingests OptimusKG, builds the trimmed background graph and supervision, computes the overlap audit, and writes the 35 exports (29 disease-held-out units plus 6 shuffle controls) to `work/exports/`. Verification gate: every `train1.txt` is 76,344,023 bytes and 1,431,945 lines, identical in every export, its edge set matches the recorded sorted-lines fingerprint, and per-unit train2/valid/test/entity/gene counts match `manifests/export_inventory.txt`. Row order in `train1.txt` can differ from the original build with polars version and thread count; the edge set is what is verified. Derived OptimusKG edge lists are built locally and not redistributed, because OptimusKG integrates sources with separate licenses.
4. `checkpoints`: `scripts/download_checkpoints.sh` downloads the GitHub Release v1.0 assets (62 disease-held-out checkpoints as split archives, plus the 2 seen-disease completion checkpoints), verifies every part against `manifests/checkpoint_release_sha256.txt`, extracts to `work/checkpoints/`, and verifies every checkpoint against `manifests/checkpoint_sha256.txt`. Checkpoint files are pickle-based; only hash-verified release files are loaded.
5. `baselines`: degree and personalized PageRank (restart 0.5) vectors for all 35 exports, to `work/outputs/baselines/`.
6. `inference`: all 61 BioPathNet score vectors regenerated from the checkpoints on CPU with the pinned BioPathNet code, to `work/outputs/score_vectors/`. Released vectors in `artifacts/` are compared against, never copied. Rebuilt export row order can differ from the original build, which changes first-appearance relation indices; the inference code therefore restores the rebuilt graph buffers after checkpoint loading and permutes the checkpoint relation parameters into the rebuilt relation vocabulary (original relation order is recorded in `code/regrade/regrade_model.py` and verified by per-relation edge counts). Gene-ID-aligned logits then match the released vectors to float aggregation order (max difference about 3e-4 on the first units checked).
7. `grade`: common-protocol grading of model, degree, and PageRank; per-run metrics and aggregates to `work/outputs/`.
8. `consensus`: degree-PageRank percentile-rank consensus recomputed from the regenerated baselines.
9. `ensemble`: five-seed target-label-free ensemble (gradient boosting, matrix factorization, phenotype-similarity voting) with disclosed-band, no-phenotype-gene-edge, and target-agnostic arms, to `work/outputs/ensemble_results.json`.
10. `temporal`: seen-disease completion and retrospective temporal test for Parkinson and Alzheimer disease. Completion exports are built from the trimmed parquet; BioPathNet completion scores are generated from the completion checkpoints; GWAS first-report years ship in `artifacts/gwas/` and can be rebuilt from EBI bulk files with `code/temporal_completion/gwas_loci_build.py`.
11. `published`: published BioPathNet split reanalysis. PrimeKG splits are generated with the pinned BioPathNet and TxGNN code, then leakage audit, nulls, and the paper-reported similarity rule for the five disease areas at seed 42 (the rule uses train1 only, so its indication values are identical across seeds); margins and leakage counts land in `work/published/margins.json`.
12. `controls`: optional appendix arms: training-disease selection, matched-random controls, profile ladder.
13. `compare`: `scripts/compare_results.py` checks every regenerated headline, table, and appendix number against the paper values within rounding tolerance and exits nonzero on mismatch.

## Expected headline output

1. BioPathNet macro13 MRR 0.012229, filtered Hits@10 0.019993, Hits@100 0.088397.
2. Degree MRR 0.003737; personalized PageRank MRR 0.006650; consensus MRR 0.012066.
3. Ensemble macro13 MRR 0.022720, micro MRR 0.014626, filtered Hits@10 0.040119, Hits@100 0.150932.
4. Secondary BioPathNet MRR 0.015980, consensus 0.012872.
5. Completion MRR: Parkinson BioPathNet 0.018870, counting 0.014838, ensemble 0.012072; Alzheimer BioPathNet 0.010610, counting 0.009744, ensemble 0.006759. Regenerated completion BioPathNet MRR matches to about 1e-4 (rebuilt export row order differs from the original build; Hits@10 counts match exactly), so the compare stage uses a 1.5e-4 tolerance for those two values and 2e-6 elsewhere.
6. Published-split similarity MRR: cardiovascular 0.3849, adrenal 0.8288, anemia 0.2192, cell proliferation 0.4618, mental health 0.1344, with test diseases in training supervision in 4 of 5 areas. Regenerated splits are rebuilt from PrimeKG and TxGNN rather than the original cached splits, so regenerated similarity values land within 0.03 of these paper values; the compare stage uses that tolerance for this stage only. Every other stage compares within rounding tolerance.

## Requirements and runtime

Linux or macOS, `git`, `curl`, about 45 GB free disk, 8 GB RAM recommended. Downloads are about 1.5 GB, exports about 2.9 GB, checkpoints about 5.2 GB plus archives, and PrimeKG split generation for the published stage is the largest disk consumer at about 26 GB. Runtime is dominated by the 61 CPU inference passes, the five-seed ensemble, and published-split generation; expect a few hours on 4 cores.

## Retraining

Numbers reproduce from the released checkpoints; no GPU and no retraining are needed. Training code and configurations are in `code/training/` and `code/configs/`.
