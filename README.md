# Disease-held-out gene benchmark

Reproducibility repository for: **A Phenotype-Guided Ensemble Beats a Six-Layer Graph Neural Network on Held-Out Aging Disease Genes** (Abolfazl Alipour, Kavox Labs).

## Quick verification (no downloads, under a minute)

```bash
python3 scripts/verify_headline.py
```

This recomputes the headline numbers from the released per-unit and per-seed result files and checks every released score vector and baseline file for shape and finite values. Expected output ends with `ALL CHECKS PASSED`.

Headline values verified:

1. BioPathNet macro13 mean reciprocal rank (MRR) 0.012229.
2. Degree-PageRank consensus macro13 MRR 0.012066.
3. Phenotype-guided ensemble macro13 MRR 0.022720 (five-seed mean), winning 9 of 13 units and 4 of 6 groups.
4. Published BioPathNet split reanalysis margins (cardiovascular, adrenal, anemia, cell proliferation, mental health).

## For coding agents

Start with `RESULTS.md`. It maps every paper claim and table to the exact code, input, output, and verification command. `METHODS.md` defines the benchmark, grading protocol, and every method. `DATA_DICTIONARY.md` defines every released file format. `REPRODUCTION.md` gives the three reproduction tiers and their exact limits.

## Repository map

1. `code/` regrade, consensus, ensemble, training-disease selection, controls, profile, training, and published-split reanalysis code.
2. `results/` per-unit, per-seed, group, and aggregate result files for every analysis.
3. `artifacts/` 61 BioPathNet score vectors, 35 degree/PageRank baseline vectors, pinned 17,448-gene list.
4. `manifests/` SHA256 hashes for checkpoints and code, exact export inventory.
5. `scripts/` verification and source-download scripts.
6. `tests/` unit tests for the controls analysis.

## What is not in this repository, and why

1. OptimusKG-derived background-graph exports, supervision files, and test-label edge lists are **not** redistributed. OptimusKG integrates 65 sources that keep their own licenses, including noncommercial and share-alike terms. Download OptimusKG version 2.0 from doi:10.7910/DVN/IYNGEV and rebuild the exports with the published unit definitions; verify against `manifests/export_inventory.txt` and the hashes in `manifests/`.
2. PrimeKG/TxGNN split edge lists are **not** redistributed for the same reason. `scripts/download_sources.py` fetches them from their original sources.
3. BioPathNet checkpoints (62 files, about 5.3 GB) and exact exports (about 2.9 GB) exceed practical git limits. Their SHA256 hashes are in `manifests/checkpoint_sha256.txt`. Checkpoints are published as split assets in GitHub Release v1.0; run `scripts/download_checkpoints.sh` or see `REPRODUCTION.md` for part names and concatenation order.
4. Large matched-random replicate files (about 470 MB) are summarized in `results/ceiling/` and `results/controls/`; full replicates are release-archive material.

## Licenses

Code in this repository is MIT (`LICENSE`). Result tables and score vectors are CC BY 4.0. Third-party data keeps its own terms; see `NOTICE.md`. Mondo Disease Ontology content is CC BY 4.0 (Monarch Initiative). BioPathNet code is MIT (emyyue/BioPathNet, pinned commit b051a90); it is a dependency, not vendored here.

## Citation

See `CITATION.cff`.

## Terminology note

Public text uses **training disease** for a disease whose known gene associations remained in retained supervision, **phenotype-similarity voting** for similarity-weighted voting by those diseases, and **transfer from training diseases** for the mechanism. Some code paths, identifiers, and result filenames retain the legacy word `donor` (for example `code/donor/` and `results/donor/`) to preserve exact reproduction paths; they mean the same training-disease concepts.
