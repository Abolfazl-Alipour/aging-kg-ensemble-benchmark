# BioPathNet Falsification Audit Walkthrough

Status: E1 to E12 complete, report generated, final verification PASS
Date: 2026-11-02
Paper: Hu et al., Nature Biomedical Engineering 2026, DOI 10.1038/s41551-025-01598-z
Code under audit: BioPathNet commit b051a90
Baseline: benchmark-platform commit 77a0a2a

## 1. Deliverables

- Final report: `reports/biopathnet_null_audit_2026.md`
- Machine-readable verdicts: `reports/biopathnet_audit/claim_verdicts.json`
- Implementation plan with pre-execution review: `reports/biopathnet_audit/implementation_plan.md`
- Raw JSON artifacts: `reports/biopathnet_audit/`
- Compressed per-query and per-disease rows: `reports/biopathnet_audit/rows/`
- Scripts: `scripts/biopathnet_audit/`
- This walkthrough: `reports/biopathnet_audit/walkthrough.md`

The report is 27,949 lines and 1,528,305 bytes. Every null is included, including losing nulls. The report is not a claim of fraud, fabrication, or misconduct. Verdicts concern empirical support for specific claims.

## 2. Final claim outcomes

- C1: WEAKENED. Cardiovascular wins 5 of 5 seeds but only 3 of 5 k values. Adrenal wins 5 of 5 seeds but only 2 of 5 k values. The result is not robust enough for FALSIFIED under the brief.
- C2: STANDS. Table 1 has mixed task-specific null outcomes.
- C3: WEAKENED. Uniform random is a weak comparator.
- C4: FALSIFIED. Test diseases remain in train2 supervision. The named trace is Diamond-Blackfan anemia.
- C5: WEAKENED. Notebook cell 32 reproduces 20.231956 percent for TxGNN. DREAMwalk 61 percent and Discussion 23.2 percent are not reproduced.
- C6: WEAKENED. Best null Recall@20 is 0.5594 versus 0.6190.
- C7: WEAKENED. Best contraindication null MRR is 0.6809 versus 0.56, but robustness is only 3 of 5 k values despite 5 of 5 seed wins.
- C8: WEAKENED. No exact train1 and train2 duplication was found, so E10 does not falsify the unused-edge description.
- C9: WEAKENED. Negative-sampling gains are smaller than some null gaps. No model was retrained.
- C10: WEAKENED. Degree is material. Inductive construction has a disclosed mismatch.
- C11: WEAKENED. Degree is material. DeepLGP uses a different intersection test set.
- C12: WEAKENED. Nulls reproduce gastric and AD known-treatment highlights, but not every case-study highlight.
- C13: WEAKENED. BCR and RBP1 occur in the null mechanism.
- C14: STANDS. Connectivity also predicts null performance. Degree correlation is 0.9797, top-10 genes 0.6718, and top-10 neighbors 0.7398.
- C15: STANDS. Conceded limitations were not treated as hidden flaws.
- C16: STANDS. Seeds 42, 2011, 14, 88, and 314 and the 0.83 to 0.12 to 0.05 split description were verified.

## 3. Execution record

All computation used the local CPU and real staged data. No model fitting, GPU use, or checkpoint download occurred. Randomized controls were derived from real graphs and are labeled as controls.

PrimeKG split generation used the official BioPathNet and TxGNN code. The five paper seeds were recovered from notebook outputs. AD required mapping published PrimeKG node indices to TxGNN internal indices. The corrected AD split has 25 indications, 115 contraindications, and 3 off-label edges, matching Supplementary Table 15.

The full case-study graph has 7,957 drugs, one more than the brief states. This measured count is retained rather than forced.

### Main runtimes

- Official split generation: about 53 minutes.
- E1 and E2: 12,834 seconds, about 3 hours 34 minutes.
- E3 seed partitions: longest partition about 91 minutes. Seed 42, 2011, 14, 88, and 314 all completed.
- E4: 3,101 seconds, about 52 minutes.
- Isolated baseline regression: 2,635 seconds, about 44 minutes.
- E5: 4,130 seconds, about 69 minutes.
- E9 case studies: 407 seconds.
- E12 path census: 215 seconds.
- E12 connectivity: 259 seconds.
- E12 hub removal: 1,251 seconds.
- E11 unthresholded: 103 seconds. E11 thresholded: 63 seconds.

### Artifact counts

- E1: 30 split jobs and 30 raw row files.
- E2: 12 split jobs and 12 raw row files.
- E3: 30 split jobs and 30 raw row files.
- E4: 4 original tasks and 4 shuffled-task collections.
- E5: 25 split jobs and 25 raw row files.
- E6: 20 notebook AUPRC rows, 16 cell-proliferation rows, 10 combined-metric rows, 5 BioPathNet seed rows, and all four SL supplementary tables.
- E9: 14 case-relation evaluations across ALL, gastric cancer, and the five AD-roster diseases.
- E11: both thresholds, with a disclosed threshold-0.3 mismatch of 3,630 constructed test edges versus 3,652 published.

## 4. Baseline regression

The baseline scripts were rerun in isolated output directories. Leakage JSON is exact. Null-score JSON has 23 differences, all either runtimes or floating-point PPR noise below about 1e-6. Supplementary JSON has 2 runtime differences. The baseline Markdown report is byte-identical.

The corrected engine makes two methodological repairs:

1. PPR is computed independently from each source with a column-stochastic random-walk transition. The baseline incorrectly assumed PPR symmetry on an undirected symmetric-normalized graph.
2. Top-k similarity is computed identically in both directions. The baseline used an untruncated sum in one direction.

These corrections explain material baseline differences and are disclosed in the final report.

## 5. Exact reproduction commands

Run from `/path/to/home/projects/benchmark-project`.

```bash
conda run -n benchmark --no-capture-output python scripts/biopathnet_audit/audit_splits.py
conda run -n benchmark --no-capture-output python scripts/biopathnet_audit/audit_baseline_regression.py
conda run -n benchmark --no-capture-output python scripts/biopathnet_audit/05_e1_e2_multiseed_and_topk.py --stage all --resume
conda run -n benchmark --no-capture-output python scripts/biopathnet_audit/06_e3_e4_shuffle_controls.py --stage e3 --seeds 42 --resume
conda run -n benchmark --no-capture-output python scripts/biopathnet_audit/06_e3_e4_shuffle_controls.py --stage e3 --seeds 2011 --resume
conda run -n benchmark --no-capture-output python scripts/biopathnet_audit/06_e3_e4_shuffle_controls.py --stage e3 --seeds 14 --resume
conda run -n benchmark --no-capture-output python scripts/biopathnet_audit/06_e3_e4_shuffle_controls.py --stage e3 --seeds 88 --resume
conda run -n benchmark --no-capture-output python scripts/biopathnet_audit/06_e3_e4_shuffle_controls.py --stage e3 --seeds 314 --resume
conda run -n benchmark --no-capture-output python scripts/biopathnet_audit/06_e3_e4_shuffle_controls.py --stage e4 --resume
conda run -n benchmark --no-capture-output python scripts/biopathnet_audit/07_e5_e10_leakage_and_contamination.py --stage all --resume
conda run -n benchmark --no-capture-output python scripts/biopathnet_audit/08_e6_e7_e8_baselines_and_metrics.py --stage all
conda run -n benchmark --no-capture-output python scripts/biopathnet_audit/09_e9_e12_cases_and_interpretability.py --stage all
conda run -n benchmark --no-capture-output python scripts/biopathnet_audit/10_e11_inductive_synleth.py
conda run -n benchmark --no-capture-output python scripts/biopathnet_audit/11_generate_killshot_report.py
```

Seeds: PrimeKG 42, 2011, 14, 88, and 314. Bootstrap seed 42 with 1,000 resamples. Shuffle base seed 20261102 with five replicates and at least 10 accepted swaps per edge. PPR uses alpha 0.15, at most 100 iterations, and tolerance 1e-6.

## 6. Post-execution ten-round scientific review crucible

This is a structured self-review by the implementation agent, not independent external peer review. Each perspective was applied twice. Revisions are incorporated in the current artifacts.

### Round 1: Network Biologist, mechanism interpretation

Criticism: Similarity paths can reflect ontology, promiscuity, and annotation structure rather than biological mechanism. Path presence does not establish causality.

Disposition: The report limits path claims to empirical support. BCR and RBP1 are reported as present in the null mechanism, not as causal validation. Case-study novelty is evaluated only with full-graph labels.

### Round 2: Network Biologist, case-study completeness

Criticism: Initial ALL and gastric labels were empty because reverse MONDO lookup selected the wrong grouped disease. The first AD split was empty because node indices were passed where TxGNN internal indices were required.

Disposition: Forward ID mapping was implemented. ALL has 21 known indications, gastric has 6, and the AD split matches Supplementary Table 15. Case-study rankings were rerun. The full drug universe was used for case studies.

### Round 3: ML Benchmark Skeptic, protocol identity

Criticism: The baseline mixed candidate universes, PPR source directions, and top-k definitions. A win under a different protocol would not count.

Disposition: Directed-source PPR, identical top-k scoring, relation-specific TxGNN candidates for disease metrics, type-restricted triple candidates, and full-universe case-study ranking were implemented. Filtered and unfiltered results and both directions are retained.

### Round 4: ML Benchmark Skeptic, robustness and overclaiming

Criticism: The largest contraindication MRR initially looked FALSIFIED, but it was only robust at 3 of 5 k values. C1 also lacks full k robustness.

Disposition: C1 and C7 are both WEAKENED, not FALSIFIED. C4 is FALSIFIED by construction evidence, not by a score comparison. No model-equivalence claim is made.

### Round 5: Graph Theorist and Algorithmist, PPR correctness

Criticism: PPR is not generally symmetric on an undirected symmetric-normalized graph. The baseline used that false symmetry and a non-stochastic transition.

Disposition: Every source now gets an independent solve with column-stochastic transitions. Unit tests verify directionality and normalization. Baseline discrepancies are reported instead of hidden.

### Round 6: Graph Theorist and Algorithmist, shuffle validity

Criticism: Shuffling across relations or counting failed attempts would invalidate the null. Duplicate edges and stale filters can corrupt results.

Disposition: Relation-specific directed bipartite swaps were used. At least 10 times the edge count was accepted. Five replicates, no self-loops, no duplicates, fixed seeds, degree signatures, and recomputed filters were required. All 30 E3 splits completed.

### Round 7: Empirical Statistician, uncertainty and selection

Criticism: Per-unit maxima are optimistic, five-point correlations are unstable, and seed pooling would inflate sample size.

Disposition: Oracle best-null results are labeled descriptive. Seeds remain separate. Disease-level and query-level bootstraps use the correct aggregation unit. Five-point correlations carry small-sample warnings and no causal interpretation.

### Round 8: Empirical Statistician, metric robustness

Criticism: AUPRC, Recall@20, AP@20, MRR@20, and pessimistic ties measure different things. F1 at probability 0.5 is not defined for uncalibrated count scores.

Disposition: Three AUPRC forms, per-disease and pooled recall, truncated AP and MRR, and pessimistic ties are reported separately. No arbitrary probability calibration was introduced. Missing baseline values remain not located.

### Round 9: Reproducibility Auditor, immutable provenance

Criticism: Split caches determine results. Generated files could be mistaken for modified inputs, and report generation could overwrite the baseline.

Disposition: Splits are hash recorded and treated as immutable after official generation. Baseline regression used isolated outputs. The final baseline report is byte-identical. E3 reports merge per-split artifacts instead of relying on the last partition writer.

### Round 10: Reproducibility Auditor, completeness and disclosure

Criticism: Aggregate JSON can hide cherry-picking, construction mismatches can be buried, and report artifacts can omit raw rows.

Disposition: All required JSON files and raw row counts were validated. E11's 22-edge mismatch is explicit. No count was forced. The final report includes all nulls, losing controls, sources, commands, runtimes, and limitations.

## 7. Final verification status

The following checks are required before delivery and are recorded here after execution:

- New-code Ruff checks.
- Focused audit tests and the full unit suite.
- Integration tests.
- Report lint.
- Unicode scan for U+2013 and U+2014 on all new audit sources and the final report.
- JSON and raw-row completeness checks.

Final results:

- New-code Ruff: PASS.
- Full unit suite: PASS.
- Integration suite: 47 tests PASS.
- Report lint: 95 files scanned, 0 violations.
- Unicode scan: 16 files checked, 0 violations of U+2013 or U+2014.
- JSON and raw-row completeness: PASS.
- `git diff --check`: PASS.

The owner authorized commit and push to the existing private `origin/main` on 2026-11-04. No pull request, issue, email, submission, or other external action was taken. This report stops at final preview.
