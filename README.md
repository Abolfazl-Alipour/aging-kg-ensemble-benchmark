# Disease-held-out gene benchmark

Code and data for: **Ensemble Learning Outperforms BioPathNet in Knowledge Graph-Based Gene Prediction for Progeroid Aging Models, Neurodegenerative, and Monogenic Metabolic Disorders** (Abolfazl Alipour).

## Reproduce everything

```bash
git clone https://github.com/Abolfazl-Alipour/aging-kg-ensemble-benchmark
cd aging-kg-ensemble-benchmark
./reproduce.sh
```

That one command, on CPU, with no other setup, reproduces the paper numbers. The GNN itself is not reproduced: BioPathNet enters through its 61 released score vectors, with no checkpoint download and no GNN inference in the default path.

1. Creates one pinned environment, installing `uv` locally first if needed: `.venv-analysis` (Python 3.12, scikit-learn 1.9.1, which the ensemble and temporal gradient boosting need for exact paper numbers).
2. Downloads the source data from their original locations, version-pinned and checksum-verified: OptimusKG v2.0 (37 parquet files, Harvard Dataverse doi:10.7910/DVN/IYNGEV, pinned to version 2.0 because the DOI now resolves to a newer graph) and Mondo Disease Ontology release v2026-07-06.
3. Rebuilds the 35 benchmark exports (29 disease-held-out units plus 6 shuffle controls) from OptimusKG and Mondo, and verifies every background graph file against its recorded SHA-256 and the per-unit inventory in `manifests/export_inventory.txt`.
4. Copies the 61 released BioPathNet score vectors from `artifacts/` for grading. Checkpoint download and GNN inference are optional separate stages (`--stage checkpoints`, `--stage inference`), not part of the default path.
5. Regenerates degree and personalized PageRank baseline vectors for all 35 exports.
6. Grades every method under the common protocol, recomputes the degree-PageRank consensus, and reruns the five-seed target-label-free ensemble with its ablations, beside grade/consensus.
7. Reruns the seen-disease completion and retrospective temporal test (BioPathNet from its released completion vectors; ensemble refit), and aggregates the published-split reanalysis from released artifacts.
8. Compares every paper number against the regenerated or released-artifact values and exits nonzero on any mismatch beyond rounding tolerance (2e-6; published-split values are released rounded to 4 decimals).

Stages are resumable: rerunning `./reproduce.sh` skips completed work. Run one stage with `./reproduce.sh --stage NAME` where NAME is one of `env`, `download`, `exports`, `released`, `baselines`, `grade`, `consensus`, `ensemble`, `temporal`, `published`, `controls`, `compare`, plus optional `checkpoints`, `inference`, `published-regen`. Set `WORKERS=N` to parallelize the ensemble (default 2; units are independent).

Requirements: Linux or macOS, `git`, `curl`, about 10 GB free disk, and 8 GB RAM recommended. Runtime is dominated by the five-seed ensemble; grade/consensus run beside it.

## Quick verification (no downloads)

```bash
./reproduce.sh --quick
```

This recomputes the headline numbers from the released per-unit and per-seed result files and checks every released score vector and baseline file. Expected output ends with `ALL CHECKS PASSED`.

Headline values: BioPathNet macro13 mean reciprocal rank (MRR) 0.012229; degree-PageRank consensus 0.012066; target-label-free ensemble 0.022720 (five-seed mean), winning 9 of 13 units and 4 of 6 groups.

Rev71 checks (`results/rev71/REPORT.md`, code `code/ensemble/rev71_run_unit.py` and `rev71_aggregate.py`): with the full background graph in ensemble feature construction (unpruned, the same graph BioPathNet and PageRank read), ensemble macro13 MRR is 0.022261 +/- 0.002223, micro 0.015024, group 0.027564, winning 9 of 13 units against BioPathNet. The frozen published ensemble on the 16 secondary units gives macro MRR 0.022665 +/- 0.001548 (BioPathNet 0.015980, consensus 0.012872), winning 10 of 16 units against each; micro and group MRR favor BioPathNet there. Every secondary unit shares its co-withholding cluster with primary units, so no cluster-disjoint secondary subset exists.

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

Default `reproduce.sh` reproduces the paper numbers from released BioPathNet score vectors; no checkpoint download, GNN inference, GPU, or retraining is needed. Optional `--stage checkpoints` and `--stage inference` regenerate score vectors from the 62 released checkpoints. Training code and configurations are in `code/training/` and `code/configs/`.

## Licenses

Code in this repository is MIT (`LICENSE`). Result tables and score vectors are CC BY 4.0. Mondo Disease Ontology content is CC BY 4.0 (Monarch Initiative). BioPathNet code is MIT (emyyue/BioPathNet, pinned commit `b051a90`); it is fetched as a dependency, not vendored here.

## Citation

See `CITATION.cff`.

## Terminology note

Public text uses **training disease** for a disease whose known gene associations remained in retained supervision, **phenotype-similarity voting** for similarity-weighted voting by those diseases, and **transfer from training diseases** for the mechanism. Some code paths, identifiers, and result filenames retain the legacy word `donor` (for example `code/donor/` and `results/donor/`) to preserve exact reproduction paths; they mean the same training-disease concepts.


## Additional CPU analyses (appendix)

All run on CPU. No GPU, no BioPathNet retraining.

1. **Published-split adapted methods** (`code/published-split-ensemble/run.py`, `results/published-split-ensemble/`): counting, degree, PageRank, consensus, top-10 disease-similarity, and adapted ensembles on the five released BioPathNet drug-repurposing areas. Input: cached BioPathNet split directories named `{area}_{seed}` (each holding `train1.txt`, `train2.txt`, `valid.txt`, `test.txt`, `entity_types.txt`), not the raw PrimeKG download. Set `PRIMEKG_DIR` to their parent directory. Command: `PRIMEKG_DIR=/path/to/cached-splits python code/published-split-ensemble/run.py`. Expected: similarity rule wins cardiovascular mean reciprocal rank 0.385 against published 0.230, near-ties adrenal 0.829 against 0.830, adapted ensemble does not beat published BioPathNet overall. Limit: precision-recall area comparison is approximate because published supplementary values average indication and contraindication.
2. **Disease-similarity variants** (`code/similarity-consensus/run.py`, `results/similarity-consensus/`): phenotype-similarity vote, top-10 phenotype vote, and vote plus degree plus PageRank on 13 primary and 16 secondary units. Inputs: rebuilt exports in `work/` from `./reproduce.sh --stage exports` and rev71 ensemble code. Expected: top-10 vote primary mean reciprocal rank 0.023151, secondary 0.022291. Limit: top-10 cutoff was suggested after primary results were known and requires confirmation on new diseases.
3. **Completion similarity** (`code/completion-similarity/run.py`, `results/completion-similarity/`): phenotype vote and top-10 vote in Parkinson and Alzheimer seen-disease completion. Run `./reproduce.sh --stage temporal` first to build `work/temporal/completion_exports`, then `python code/completion-similarity/run.py`. Expected: top-10 vote 0.010692 Parkinson and 0.006232 Alzheimer, below BioPathNet and counting in both.

## For coding agents

1. Start with `./reproduce.sh --quick` and confirm `ALL CHECKS PASSED`.
2. For full CPU reproduction run `./reproduce.sh`. It downloads pinned sources, rebuilds exports, grades released BioPathNet vectors, and compares every paper number.
3. Do not retrain BioPathNet for the default path. Released score vectors in `artifacts/` are the BioPathNet input.
4. Expected headline numbers are listed above and in `RESULTS.md`. A mismatch beyond 2e-6 is a failure.
5. Limits: fresh-clone end-to-end runtime depends on download speed and ensemble workers. OptimusKG-derived exports are rebuilt locally and are not redistributed for licensing reasons.
