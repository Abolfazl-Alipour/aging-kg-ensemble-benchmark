# Disease-held-out gene benchmark

Code and data for: **A Phenotype-Guided Ensemble Beats a Six-Layer Graph Neural Network on Held-Out Aging Disease Genes** (Abolfazl Alipour, Kavox Labs).

## Reproduce everything

```bash
git clone https://github.com/Abolfazl-Alipour/aging-kg-ensemble-benchmark
cd aging-kg-ensemble-benchmark
./reproduce.sh
```

That one command, on CPU, with no other setup:

1. Creates two pinned environments, installing `uv` locally first if needed: `.venv-repro` (Python 3.10, PyTorch/TorchDrug for checkpoint inference) and `.venv-analysis` (Python 3.12, scikit-learn 1.9.1 for the ensemble and temporal gradient boosting, which reproduce the paper numbers exactly only with that version).
2. Downloads the source data from their original locations, version-pinned and checksum-verified: OptimusKG v2.0 (37 parquet files, Harvard Dataverse doi:10.7910/DVN/IYNGEV, pinned to version 2.0 because the DOI now resolves to a newer graph), Mondo Disease Ontology release v2026-07-06, BioPathNet code at commit `b051a90`, TxGNN at commit `1000aac`, and PrimeKG tables.
3. Rebuilds the 35 benchmark exports (29 disease-held-out units plus 6 shuffle controls) from OptimusKG and Mondo, and verifies every background graph file against its recorded SHA-256 and the per-unit inventory in `manifests/export_inventory.txt`.
4. Downloads the 62 BioPathNet checkpoints from GitHub Release v1.0, verifies every archive part and every checkpoint against `manifests/checkpoint_sha256.txt`.
5. Regenerates degree and personalized PageRank baseline vectors for all 35 exports.
6. Regenerates all 61 BioPathNet score vectors from the checkpoints on CPU. Released vectors in `artifacts/` are not copied; they are recomputed and then compared.
7. Grades every method under the common protocol, recomputes the degree-PageRank consensus, and reruns the five-seed target-label-free ensemble with its ablations.
8. Reruns the seen-disease completion and retrospective temporal test, and the published BioPathNet split reanalysis.
9. Compares every regenerated headline, table, and appendix number against the paper values and exits nonzero on any mismatch beyond rounding tolerance.

Stages are resumable: rerunning `./reproduce.sh` skips completed work. Run one stage with `./reproduce.sh --stage NAME` where NAME is one of `env`, `download`, `exports`, `checkpoints`, `baselines`, `inference`, `grade`, `consensus`, `ensemble`, `temporal`, `published`, `controls`, `compare`. Set `WORKERS=N` to parallelize checkpoint inference and the ensemble (units are independent; per-seed/unit/disease random streams make the split design-identical).

Requirements: Linux or macOS, `git`, `curl`, about 45 GB free disk (downloads about 1.5 GB, exports about 2.9 GB, checkpoints about 5.2 GB plus archives, and about 26 GB of PrimeKG splits for the published-split stage), and 8 GB RAM recommended. Runtime is dominated by checkpoint inference (61 CPU passes), the five-seed ensemble, and published-split generation; expect a few hours on a 4-core machine, less with more cores.

## Quick verification (no downloads)

```bash
./reproduce.sh --quick
```

This recomputes the headline numbers from the released per-unit and per-seed result files and checks every released score vector and baseline file. Expected output ends with `ALL CHECKS PASSED`.

Headline values: BioPathNet macro13 mean reciprocal rank (MRR) 0.012229; degree-PageRank consensus 0.012066; target-label-free ensemble 0.022720 (five-seed mean), winning 9 of 13 units and 4 of 6 groups.

## Layout

1. `reproduce.sh` one-command reproduction, stage by stage.
2. `code/` export builders, regrade and grading, consensus, ensemble, temporal completion, published-split reanalysis, training-disease selection, controls, profile, and training code.
3. `configs/` exact benchmark unit, cluster, and export definitions.
4. `results/` per-unit, per-seed, group, and aggregate result files for every analysis.
5. `artifacts/` 61 BioPathNet score vectors, 35 degree/PageRank baseline vectors, pinned 17,448-gene list, GWAS first-report years for the temporal test.
6. `manifests/` SHA-256 hashes for checkpoints, release assets, and code; exact export inventory.
7. `scripts/` source and checkpoint downloaders, headline verification, regenerated-versus-paper comparison.
8. `downloads/` and `work/` are created by `reproduce.sh` and hold fetched sources, rebuilt exports, checkpoints, and regenerated outputs. They are not in git.

`RESULTS.md` maps every paper claim and table to code, input, output, and verification command. `METHODS.md` defines the benchmark, grading protocol, and every method. `DATA_DICTIONARY.md` defines every released file format. `REPRODUCTION.md` gives stage details, expected outputs, and runtimes.

## Data notes

OptimusKG-derived export files are rebuilt locally by `reproduce.sh` from the version-pinned OptimusKG download, because OptimusKG integrates sources with separate licenses, including noncommercial and share-alike terms; the derived edge lists are therefore not redistributed in git. PrimeKG and TxGNN inputs are likewise fetched from their original sources. Checkpoints are GitHub Release v1.0 assets because they exceed practical git limits. Third-party data keeps its own terms; see `NOTICE.md`.

## Retraining

`reproduce.sh` reproduces every number from the released checkpoints, so no GPU and no retraining are needed. Training code and configurations are in `code/training/` and `code/configs/` for anyone who wants to retrain BioPathNet from the rebuilt exports.

## Licenses

Code in this repository is MIT (`LICENSE`). Result tables and score vectors are CC BY 4.0. Mondo Disease Ontology content is CC BY 4.0 (Monarch Initiative). BioPathNet code is MIT (emyyue/BioPathNet, pinned commit `b051a90`); it is fetched as a dependency, not vendored here.

## Citation

See `CITATION.cff`.

## Terminology note

Public text uses **training disease** for a disease whose known gene associations remained in retained supervision, **phenotype-similarity voting** for similarity-weighted voting by those diseases, and **transfer from training diseases** for the mechanism. Some code paths, identifiers, and result filenames retain the legacy word `donor` (for example `code/donor/` and `results/donor/`) to preserve exact reproduction paths; they mean the same training-disease concepts.
