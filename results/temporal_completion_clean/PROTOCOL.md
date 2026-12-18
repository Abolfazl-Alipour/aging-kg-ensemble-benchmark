# Clean seen-disease completion and retrospective temporal protocol

Date: 2026-12-18

## Common protocol
1. Direction disease to gene only.
2. Identical candidate universe for every method within each disease and analysis.
3. Identical test positives for every method.
4. Known positives retained in training or validation are removed from ranking for every method. Each graded test gene is retained.
5. Pessimistic ties: rank = 1 + number of unfiltered non-target candidates scoring at least as high as the test gene.
6. Metrics: MRR, filtered Hits@10, filtered Hits@100, counts, median rank.
7. Methods: BioPathNet completion checkpoint score vector, degree, personalized PageRank restart 0.5, equal percentile degree-PageRank consensus, supervision counting, ensemble.
8. Ensemble adaptation for seen disease: hidden test associations excluded from all training/features/donor votes. Retained target profile may be used because disease is seen. Gradient boosting, phenotype-mapped matrix factorization, and phenotype donor voting follow ceiling-audit definitions, with target retained associations handled explicitly and no hidden labels.
9. Temporal analysis is retrospective: GWAS Catalog first-reported year after 2020 defines clean queries absent from completion train2 and valid. Background graph is modern and may contain post-2020 information. This favors all graph methods and must be disclosed.
10. Uncertainty: bootstrap over test genes within disease; pooled and macro summaries. Small Parkinson temporal n=29 is descriptive.
