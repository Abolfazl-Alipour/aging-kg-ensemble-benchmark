# Clean seen-disease completion and retrospective temporal comparison

## Verdict
1. The clean common-protocol test was run. It does not kill BioPathNet through ensemble superiority.
2. In seen-disease completion, BioPathNet had the best MRR and Hits@100 in both diseases. Counting tied BioPathNet on Hits@10 in both diseases. Ensemble trailed BioPathNet and counting on MRR in both diseases.
3. In retrospective temporal clean queries first GWAS-reported in 2020 or later and absent from retained train/valid positives, every method was near zero on Hits@10. BioPathNet recovered 0/29 Parkinson and 2/239 Alzheimer genes. Ensemble recovered 0/29 and 1/239. Consensus recovered 0/29 and 1/239. Counting recovered 0/29 and 1/239.
4. The killer finding is therefore not ensemble beats BioPathNet in the easier setting. It is that even with seen-disease training, modern background graph, and modern supervision leakage favoring graph methods, future-gene shortlist recovery remained near zero for every method.

## Protocol
1. Candidates: 17,448 pinned genes for every method.
2. Retained target train2 plus valid positives filtered identically. Parkinson filtered 6,245, leaving 11,203 ranked candidates. Alzheimer filtered 11,793, leaving 5,655 ranked candidates.
3. Other test positives remained competitors. Removing them too is reported only as sensitivity because known positives cover 37.7% of the Parkinson universe and 71.2% of the Alzheimer universe; that filtering inflates completion MRR to 0.958 Parkinson and 0.371 Alzheimer for BioPathNet and does not represent an inspectable ranked list.
4. Pessimistic ties. Disease-to-gene only. Identical test positives for every method.
5. BioPathNet: saved epoch-001 completion score vectors, six layers, width 32, rank-loss objective, seed 1337. This objective differs from disease-held-out BCE training.
6. Degree and personalized PageRank: background train1 plus retained train2, duplicate edges summed, undirected symmetric normalization, PageRank restart 0.5.
7. Consensus: equal percentile-rank average of degree and PageRank.
8. Counting: sum over other diseases containing candidate of overlap between that disease gene set and retained target gene set.
9. Ensemble: gradient boosting, phenotype-mapped rank-64 matrix factorization, phenotype donor voting, equal percentile-rank average, five sampling seeds. Gradient boosting and matrix factorization trained on other diseases only. Donor vote excluded target itself. Hidden test labels were not used. Retained target profile entered counting and feature construction through retained supervision; target phenotype profile entered query features.
10. Temporal queries: GWAS Catalog all-trait first-reported year at least 2020, pinned, absent from retained train/valid positives. Parkinson n=29, Alzheimer n=239. Strictly after 2020 sensitivity: Parkinson n=28, Alzheimer n=239. Direct-trait sensitivity: n=19 each.
11. Temporal leakage: checkpoint, supervision, and background graph are modern. Clean queries were absent from target train/valid positives, but post-2020 information remained elsewhere. This favors graph methods.

## Completion results
| Disease | Method | MRR | Hits@10 | Hits@100 | Median rank |
|---|---|---:|---:|---:|---:|
| Parkinson, n=339 | BioPathNet | 0.018870 | 10 | 100 | 170 |
| Parkinson | Degree | 0.008280 | 4 | 34 | 1636 |
| Parkinson | PageRank | 0.006555 | 3 | 19 | 1613 |
| Parkinson | Consensus | 0.008046 | 4 | 29 | 1493 |
| Parkinson | Counting | 0.014838 | 10 | 69 | 698 |
| Parkinson | Ensemble | 0.012072 | 10 | 31 | 1812 |
| Alzheimer, n=621 | BioPathNet | 0.010610 | 10 | 100 | 395 |
| Alzheimer | Degree | 0.009046 | 10 | 76 | 768 |
| Alzheimer | PageRank | 0.006862 | 8 | 39 | 1161 |
| Alzheimer | Consensus | 0.008490 | 9 | 69 | 797 |
| Alzheimer | Counting | 0.009744 | 10 | 89 | 806 |
| Alzheimer | Ensemble | 0.006759 | 5 | 48 | 866 |

Macro MRR: BioPathNet 0.014740, counting 0.012291, ensemble 0.009415, degree 0.008663, consensus 0.008268, PageRank 0.006709.
Pooled Hits@10: BioPathNet 20/960, counting 20/960, ensemble 15/960, degree 14/960, consensus 13/960, PageRank 11/960.
Pooled Hits@100: BioPathNet 200/960, counting 158/960, degree 110/960, consensus 98/960, ensemble 79/960, PageRank 58/960.

## Temporal clean results, first reported 2020 or later
| Disease | Method | MRR | Hits@10 | Hits@100 | Median rank |
|---|---|---:|---:|---:|---:|
| Parkinson, n=29 | BioPathNet | 0.003726 | 0 | 1 | 5594 |
| Parkinson | Degree | 0.000546 | 0 | 0 | 4194 |
| Parkinson | PageRank | 0.000425 | 0 | 0 | 4278 |
| Parkinson | Consensus | 0.000488 | 0 | 0 | 4409 |
| Parkinson | Counting | 0.002022 | 0 | 2 | 5211 |
| Parkinson | Ensemble | 0.000808 | 0 | 0 | 5171 |
| Alzheimer, n=239 | BioPathNet | 0.003002 | 2 | 6 | 2283 |
| Alzheimer | Degree | 0.003530 | 1 | 8 | 2285 |
| Alzheimer | PageRank | 0.005963 | 2 | 8 | 2263 |
| Alzheimer | Consensus | 0.005825 | 1 | 8 | 2233 |
| Alzheimer | Counting | 0.002410 | 1 | 10 | 2723 |
| Alzheimer | Ensemble | 0.003286 | 1 | 5 | 2439 |

Macro MRR: BioPathNet 0.003364, PageRank 0.003194, consensus 0.003156, counting 0.002216, ensemble 0.002047, degree 0.002038.
Pooled Hits@10: BioPathNet 2/268, PageRank 2/268, degree 1/268, consensus 1/268, counting 1/268, ensemble 1/268.

## Sanity and recount
1. Old optimistic-tie protocol reproduced BioPathNet Parkinson MRR 0.018871, Hits@10 10/339, median rank 170; Alzheimer MRR 0.010610, Hits@10 10/621, median rank 395.
2. Independent recount from ranks_primary.csv matched all MRR values within 1.39e-17 and all Hits@10 counts exactly.

## Manuscript text
Abstract qualitative sentence: "In easier seen-disease completion, BioPathNet improved average ranking over simple rules but did not improve top-10 recovery over supervision counting, and retrospective recovery of genes first reported in 2020 or later remained near zero for every method despite a modern graph and supervision that favored graph methods."

Methods: "Seen-disease completion hid 5% of Parkinson disease and Alzheimer disease associations while retaining the remaining target profile. BioPathNet, degree, personalized PageRank, their equal percentile-rank consensus, supervision counting, and the ensemble were graded on the same 17,448 pinned genes, the same hidden associations, and the same retained-positive filter, with pessimistic ties. The ensemble excluded hidden associations from training, features, donor voting, weights, and tuning. A retrospective temporal check graded pinned genes first GWAS-reported in 2020 or later and absent from retained training and validation positives. The background graph and supervision were modern, so this check favored graph methods and is descriptive."

Results: "BioPathNet had higher completion MRR than counting in Parkinson disease (0.01887 versus 0.01484) and Alzheimer disease (0.01061 versus 0.00975), and higher Hits@100 in both diseases. Top-10 recovery tied counting exactly in both diseases (10/339 and 10/621). The ensemble trailed BioPathNet and counting on completion MRR in both diseases. For clean temporal queries, BioPathNet recovered 0/29 Parkinson and 2/239 Alzheimer genes in the top 10; ensemble, consensus, and counting each recovered 0/29 and 1/239."

Discussion: "The easier seen-disease setting therefore does not rescue a discovery claim. BioPathNet learned useful interpolation ranking, especially beyond the top 10, but simple counting matched its top-10 shortlist and no method recovered future-reported genes at a useful rate. Because the temporal check retained a modern graph and modern supervision, its near-zero shortlist recovery is a conservative failure signal, not a clean prospective estimate."

## Figure recommendation
Add one panel to results figure: completion MRR and temporal Hits@10 counts by method, split by disease. Do not use locked-filter completion MRR in figure. Label temporal panel retrospective, modern graph, descriptive.
