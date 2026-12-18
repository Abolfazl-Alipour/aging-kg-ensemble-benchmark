# Data dictionary

## artifacts/score_vectors/*.npz (61 files)
BioPathNet disease-to-gene scores per run. Keys: `gene_ids` (candidate gene IDs), `gene_entity_indices`, `logits`, `sigmoid`. Sibling `.json` gives unit, disease index, relation, candidate count, timing, and logit range. Filename: `{primary|secondary|shuffle}__{unit}__seed{seed}.npz`.

## artifacts/baselines/*.npz (35 files)
Degree and personalized PageRank scores per unit. Keys: `export_genes`, `degree_export`, `ppr_export`, `pinned_genes` (17,448), `degree_pinned`, `ppr_pinned`. Sibling `.json` gives unit, graph size, PageRank iterations, and SHA256 of the npz.

## artifacts/pinned_genes_17448.txt
The pinned 17,448-gene candidate universe, one gene ID per line.

## results/regrade/per_run_metrics.json
Per-run metrics for all 61 inference passes under the common grading protocol.

## results/ensemble/per_seed_per_unit.csv
One row per unit, seed, and method. Columns: unit, name, cluster, n_test, n_disclosed_band, seed, method, mrr, hits10, hits100, mean_rank. This is the source for ensemble headline verification.

## results/ensemble/aggregate_seed_summary.csv
Seed mean and standard deviation by method, metric, and aggregation (macro13, micro, group6).

## results/ensemble/group_summary.csv
Seed-mean metrics by method and co-withholding group.

## results/ceiling/final_per_unit.csv
Per-unit model, consensus, single-seed ensemble, and oracle values with verdicts. Note: its ensemble column is the earlier single-seed run (macro 0.024724), not the five-seed headline (0.022720).

## results/biopathnet_reanalysis/step2_null_scores.json
Disease-similarity and other null-model scores on published BioPathNet splits, by task and disease area.

## manifests/
`checkpoint_sha256.txt`: SHA256 of all 62 checkpoints. `code_sha256.txt`: hashes of the original code set. `export_inventory.txt`: all 35 exports with train1 size and line count (76,344,023 bytes, 1,431,945 lines each).
