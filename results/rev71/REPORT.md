# Rev71 CPU analysis: unpruned primary ensemble and frozen secondary ensemble

Setup: same exports, supervision, candidate universe, locked grading (known positives filtered, pessimistic ties), hyperparameters, and five seeds (20261216 to 20261220) as the published ensemble. Ensemble score is the equal percentile-rank average of gradient boosting, matrix factorization, and phenotype-similarity voting. Macro is the mean over units, micro is test-count weighted, group is the mean of co-withholding-cluster means. Seed summaries are mean +/- sample standard deviation over the five seeds, aggregating each seed first.

## 1. Unpruned ensemble, 13 primary units

Feature construction reads the full background graph (train1.txt, 1,431,945 edges), the same graph BioPathNet and personalized PageRank read. The published construction dropped exclusion-list nodes from term matrices, gene-degree subtraction, and phenotype IDF counts. Realized effect of that drop, audited per unit in rev71_results.json: excluded diseases have no direct gene edges in train1, so degree subtraction is zero except for the three c1_progeria primary units, where two Gene Ontology ancestor terms (go:0008150, go:0032502) were dropped with 93 gene-degree subtractions; for every unit, excluded diseases' phenotype profiles were left out of the phenotype IDF counts.

| Method | Macro MRR | Micro MRR | Group MRR | Macro Hits@10 | Macro Hits@100 | Macro mean rank |
|---|---|---|---|---|---|---|
| ensemble | 0.022261 +/- 0.002223 | 0.015024 +/- 0.000591 | 0.027564 +/- 0.003972 | 0.039608 +/- 0.002587 | 0.150138 +/- 0.002446 | 3860.6 +/- 29.3 |
| gbm | 0.016264 +/- 0.000589 | 0.011562 +/- 0.000830 | 0.018771 +/- 0.001169 | 0.032712 +/- 0.001150 | 0.141505 +/- 0.007573 | 3407.8 +/- 13.8 |
| mf_pheno | 0.015564 +/- 0.000699 | 0.011273 +/- 0.000434 | 0.019052 +/- 0.001160 | 0.037339 +/- 0.001141 | 0.144271 +/- 0.004225 | 6359.9 +/- 85.9 |
| vote_cosine | 0.015523 +/- 0.000000 | 0.010335 +/- 0.000000 | 0.021062 +/- 0.000000 | 0.024253 +/- 0.000000 | 0.080969 +/- 0.000000 | 6105.7 +/- 0.0 |
| biopathnet | 0.012229 +/- 0.000000 | 0.012526 +/- 0.000000 | 0.013585 +/- 0.000000 | 0.019993 +/- 0.000000 | 0.088397 +/- 0.000000 | 3753.8 +/- 0.0 |
| consensus | 0.012066 +/- 0.000000 | 0.011287 +/- 0.000000 | 0.013216 +/- 0.000000 | 0.025059 +/- 0.000000 | 0.102006 +/- 0.000000 | 3552.9 +/- 0.0 |

Published pruned ensemble, side by side (released results/ensemble/results.json): macro MRR 0.022720 +/- 0.001873, micro MRR 0.014626 +/- 0.000322, group MRR 0.027989 +/- 0.002814, macro Hits@10 0.040119 +/- 0.003934, macro Hits@100 0.150932 +/- 0.005016, macro mean rank 3863.4 +/- 30.8.
Paired by seed, unpruned minus pruned MRR: macro -0.000459 +/- 0.001929, micro 0.000397 +/- 0.000815, group -0.000425 +/- 0.002401.
Unpruned ensemble vs biopathnet: wins 9 of 13 units on seed-mean MRR (per-seed win counts [10, 9, 9, 10, 9]), wins 4 of 6 groups, macro MRR delta +0.010032.
Unpruned ensemble vs consensus: wins 8 of 13 units on seed-mean MRR (per-seed win counts [9, 7, 8, 8, 8]), wins 5 of 6 groups, macro MRR delta +0.010195.
Unpruned ensemble vs pruned_ensemble: wins 10 of 13 units on seed-mean MRR (per-seed win counts [9, 6, 9, 8, 6]), wins 5 of 6 groups, macro MRR delta -0.000459.
Unpruned wins 10 of 13 units on seed-mean MRR yet macro is lower: mondo:0008199 drops from 0.081776 pruned to 0.064782 unpruned, outweighing the ten small gains. The paired macro delta is within seed noise; micro moves the other way.

| Unit | Cluster | n_test | Unpruned MRR | Pruned MRR | BioPathNet MRR | Consensus MRR | Unpruned Hits@10 | Unpruned Hits@100 | Unpruned mean rank |
|---|---|---|---|---|---|---|---|---|---|
| mondo:0010196 Werner syndrome | c1_progeria | 730 | 0.004855 +/- 0.000884 | 0.004537 | 0.009061 | 0.015984 | 0.011781 | 0.044658 | 3629.5 |
| mondo:0008310 Hutchinson-Gilford progeria syndrome | c1_progeria | 394 | 0.009617 +/- 0.001623 | 0.009290 | 0.017665 | 0.020006 | 0.008629 | 0.071574 | 3598.6 |
| mondo:0011913 Alzheimer disease 3 | c2_ad_familial | 68 | 0.065125 +/- 0.016415 | 0.063673 | 0.022284 | 0.023988 | 0.102941 | 0.367647 | 1693.7 |
| mondo:0012853 Fontaine progeroid syndrome | c1_progeria | 201 | 0.011313 +/- 0.001709 | 0.009171 | 0.008988 | 0.021335 | 0.010945 | 0.086567 | 3269.6 |
| mondo:0014157 mandibular hypoplasia-deafness-progeroid syndrome | c6_singletons | 52 | 0.012329 +/- 0.002655 | 0.011563 | 0.003564 | 0.012130 | 0.042308 | 0.153846 | 3052.5 |
| mondo:0957576 parkinson disease 25 autosomal recessive | c3_pd | 127 | 0.035287 +/- 0.007953 | 0.031350 | 0.002432 | 0.003014 | 0.051969 | 0.174803 | 4125.4 |
| mondo:0008199 late-onset Parkinson disease | c3_pd | 57 | 0.064782 +/- 0.014399 | 0.081776 | 0.030207 | 0.016802 | 0.157895 | 0.491228 | 2005.9 |
| mondo:0007669 renal cysts and diabetes syndrome | c4_mody | 258 | 0.012371 +/- 0.001890 | 0.011498 | 0.015922 | 0.007490 | 0.042636 | 0.124031 | 3841.6 |
| mondo:0010785 maternally-inherited diabetes and deafness | c6_singletons | 96 | 0.018666 +/- 0.000680 | 0.018516 | 0.004327 | 0.014835 | 0.027083 | 0.185417 | 3360.9 |
| mondo:0012192 permanent neonatal diabetes mellitus-pancreatic and cerebellar agenesis | c5_ndm | 281 | 0.005637 +/- 0.001112 | 0.005987 | 0.006099 | 0.006713 | 0.002847 | 0.100356 | 3744.9 |
| mondo:0012522 diabetes mellitus transient neonatal 3 | c5_ndm | 251 | 0.006793 +/- 0.001407 | 0.007215 | 0.005087 | 0.009045 | 0.007968 | 0.031076 | 6153.9 |
| mondo:0100164 permanent neonatal diabetes mellitus | c5_ndm | 459 | 0.034441 +/- 0.002800 | 0.032814 | 0.029056 | 0.003924 | 0.038780 | 0.067102 | 5813.0 |
| mondo:0100165 permanent neonatal diabetes mellitus 1 | c5_ndm | 329 | 0.008181 +/- 0.000914 | 0.007971 | 0.004289 | 0.001596 | 0.009119 | 0.053495 | 5898.3 |

Group MRR (seed mean): c1_progeria unpruned 0.008595 vs pruned 0.007666 vs BioPathNet 0.011905; c2_ad_familial unpruned 0.065125 vs pruned 0.063673 vs BioPathNet 0.022284; c3_pd unpruned 0.050035 vs pruned 0.056563 vs BioPathNet 0.016319; c4_mody unpruned 0.012371 vs pruned 0.011498 vs BioPathNet 0.015922; c5_ndm unpruned 0.013763 vs pruned 0.013497 vs BioPathNet 0.011133; c6_singletons unpruned 0.015498 vs pruned 0.015040 vs BioPathNet 0.003945.

## 2. Frozen ensemble, 16 secondary units

Published construction unchanged, applied to the secondary exports. No setting, feature, or weight was changed.

| Method | Macro MRR | Micro MRR | Group MRR | Macro Hits@10 | Macro Hits@100 | Macro mean rank |
|---|---|---|---|---|---|---|
| ensemble | 0.022665 +/- 0.001548 | 0.009294 +/- 0.001033 | 0.017951 +/- 0.001223 | 0.053372 +/- 0.004111 | 0.185730 +/- 0.002878 | 2947.2 +/- 15.5 |
| gbm | 0.015303 +/- 0.002195 | 0.007184 +/- 0.000759 | 0.012876 +/- 0.001659 | 0.027855 +/- 0.004335 | 0.147912 +/- 0.006366 | 2966.7 +/- 9.3 |
| mf_pheno | 0.019514 +/- 0.000841 | 0.005794 +/- 0.000149 | 0.014748 +/- 0.000690 | 0.041223 +/- 0.003724 | 0.140081 +/- 0.002655 | 11129.7 +/- 47.5 |
| vote_cosine | 0.004443 +/- 0.000000 | 0.002638 +/- 0.000000 | 0.003583 +/- 0.000000 | 0.004195 +/- 0.000000 | 0.051067 +/- 0.000000 | 11280.6 +/- 0.0 |
| biopathnet | 0.015980 +/- 0.000000 | 0.015961 +/- 0.000000 | 0.022797 +/- 0.000000 | 0.024988 +/- 0.000000 | 0.125704 +/- 0.000000 | 3068.8 +/- 0.0 |
| consensus | 0.012872 +/- 0.000000 | 0.010739 +/- 0.000000 | 0.013236 +/- 0.000000 | 0.027815 +/- 0.000000 | 0.114993 +/- 0.000000 | 3076.8 +/- 0.0 |

Frozen ensemble vs biopathnet: wins 10 of 16 units on seed-mean MRR (per-seed win counts [10, 8, 10, 9, 9]), wins 3 of 6 groups, macro MRR delta +0.006685.
Frozen ensemble vs consensus: wins 10 of 16 units on seed-mean MRR (per-seed win counts [11, 9, 11, 11, 10]), wins 4 of 6 groups, macro MRR delta +0.009793.
Macro favors the ensemble, micro and group do not: micro MRR ensemble 0.009294 vs BioPathNet 0.015961 vs consensus 0.010739; group MRR ensemble 0.017951 vs BioPathNet 0.022797 vs consensus 0.013236. The macro advantage concentrates in small-test-set units; mondo:0018911 alone (319 test genes, BioPathNet MRR 0.081183 vs ensemble 0.002646) drives much of the micro and group gap.

| Unit | Cluster | n_test | Ensemble MRR | BioPathNet MRR | Consensus MRR | Ensemble Hits@10 | Ensemble Hits@100 | Ensemble mean rank |
|---|---|---|---|---|---|---|---|---|
| mondo:0007088 Alzheimer disease type 1 | c2_ad_familial | 27 | 0.056050 +/- 0.005086 | 0.005415 | 0.017840 | 0.081481 | 0.333333 | 2116.5 |
| mondo:0011150 acroosteolysis-keloid-like lesions-premature aging syndrome | c6_singletons | 24 | 0.084243 +/- 0.007706 | 0.040412 | 0.012326 | 0.233333 | 0.608333 | 639.6 |
| mondo:0014527 progeroid features-hepatocellular carcinoma predisposition | c6_singletons | 26 | 0.012811 +/- 0.007587 | 0.003109 | 0.006427 | 0.015385 | 0.269231 | 1388.0 |
| mondo:0013523 Nestor-Guillermo progeria syndrome | c6_singletons | 32 | 0.050680 +/- 0.002826 | 0.032700 | 0.028062 | 0.156250 | 0.312500 | 1082.8 |
| orphanet:75496 Ehlers-Danlos syndrome progeroid type | c6_singletons | 41 | 0.067902 +/- 0.011867 | 0.009279 | 0.008406 | 0.209756 | 0.600000 | 1214.2 |
| mondo:0000828 juvenile-onset Parkinson disease | c3_pd | 170 | 0.008536 +/- 0.002474 | 0.011053 | 0.005135 | 0.014118 | 0.141176 | 2318.0 |
| mondo:0017279 young-onset Parkinson disease | c3_pd | 188 | 0.009630 +/- 0.002157 | 0.016288 | 0.005315 | 0.019149 | 0.161702 | 2194.9 |
| mondo:0100087 familial Alzheimer disease | c2_ad_familial | 336 | 0.009473 +/- 0.003769 | 0.006408 | 0.010056 | 0.021429 | 0.100595 | 2444.0 |
| mondo:0015140 early-onset autosomal dominant Alzheimer disease | c2_ad_familial | 144 | 0.014311 +/- 0.010087 | 0.008109 | 0.022220 | 0.016667 | 0.084722 | 2617.1 |
| mondo:0018911 maturity-onset diabetes of the young | c4_mody | 319 | 0.002646 +/- 0.000673 | 0.081183 | 0.020435 | 0.003135 | 0.045768 | 3578.5 |
| mondo:0020525 transient neonatal diabetes mellitus | c5_ndm | 498 | 0.000872 +/- 0.000095 | 0.001452 | 0.001406 | 0.000000 | 0.016867 | 6525.3 |
| mondo:0012480 diabetes mellitus transient neonatal 2 | c5_ndm | 178 | 0.014010 +/- 0.002329 | 0.003683 | 0.005049 | 0.031461 | 0.049438 | 6911.9 |
| mondo:0030089 diabetes mellitus permanent neonatal 4 | c5_ndm | 394 | 0.007612 +/- 0.000863 | 0.006851 | 0.004828 | 0.019797 | 0.043147 | 6754.7 |
| efo:0005422 skin aging | c1_progeria | 325 | 0.004987 +/- 0.001941 | 0.007702 | 0.024491 | 0.008000 | 0.091692 | 2438.1 |
| mondo:0018203 LMNA-related cardiocutaneous progeria syndrome | c1_progeria | 34 | 0.001977 +/- 0.000283 | 0.016912 | 0.020459 | 0.000000 | 0.041176 | 1869.4 |
| mondo:0019321 atypical Werner syndrome | c1_progeria | 25 | 0.016906 +/- 0.016260 | 0.005131 | 0.013506 | 0.024000 | 0.072000 | 3062.1 |

Cluster overlap: every secondary unit sits in a co-withholding cluster that also contains primary units, so the cluster-disjoint subset is empty and no separate cluster-disjoint aggregate exists. Detail:

| Secondary unit | Cluster | Primary units in cluster |
|---|---|---|
| mondo:0007088 Alzheimer disease type 1 | c2_ad_familial | mondo:0011913 |
| mondo:0011150 acroosteolysis-keloid-like lesions-premature aging syndrome | c6_singletons | mondo:0014157, mondo:0010785 |
| mondo:0014527 progeroid features-hepatocellular carcinoma predisposition | c6_singletons | mondo:0014157, mondo:0010785 |
| mondo:0013523 Nestor-Guillermo progeria syndrome | c6_singletons | mondo:0014157, mondo:0010785 |
| orphanet:75496 Ehlers-Danlos syndrome progeroid type | c6_singletons | mondo:0014157, mondo:0010785 |
| mondo:0000828 juvenile-onset Parkinson disease | c3_pd | mondo:0957576, mondo:0008199 |
| mondo:0017279 young-onset Parkinson disease | c3_pd | mondo:0957576, mondo:0008199 |
| mondo:0100087 familial Alzheimer disease | c2_ad_familial | mondo:0011913 |
| mondo:0015140 early-onset autosomal dominant Alzheimer disease | c2_ad_familial | mondo:0011913 |
| mondo:0018911 maturity-onset diabetes of the young | c4_mody | mondo:0007669 |
| mondo:0020525 transient neonatal diabetes mellitus | c5_ndm | mondo:0012192, mondo:0012522, mondo:0100164, mondo:0100165 |
| mondo:0012480 diabetes mellitus transient neonatal 2 | c5_ndm | mondo:0012192, mondo:0012522, mondo:0100164, mondo:0100165 |
| mondo:0030089 diabetes mellitus permanent neonatal 4 | c5_ndm | mondo:0012192, mondo:0012522, mondo:0100164, mondo:0100165 |
| efo:0005422 skin aging | c1_progeria | mondo:0010196, mondo:0008310, mondo:0012853 |
| mondo:0018203 LMNA-related cardiocutaneous progeria syndrome | c1_progeria | mondo:0010196, mondo:0008310, mondo:0012853 |
| mondo:0019321 atypical Werner syndrome | c1_progeria | mondo:0010196, mondo:0008310, mondo:0012853 |

## 3. Verification

Released pruned ensemble macro13 MRR from results/ensemble/results.json: 0.022720 +/- 0.001873 (by seed [0.025335, 0.02121, 0.02128, 0.021708, 0.024068]).
Single-arm pruned rerun of mondo:0008199 through the rev71 path matches the released per-seed values: GBM and vote exact on every metric, ensemble/MF MRR max absolute difference 3.74e-08 and mean-rank max absolute difference 0.491 (matrix factorization SVD threading noise, same size as in the fresh-clone reproduction).
Fresh-clone reproduction units available at analysis time (9 of 13 primary units, full four-arm run) match the released per-seed MRR values with max absolute difference 5.57e-07.
unpruned_primary: recomputed degree-PageRank consensus matches the released consensus per unit with max absolute difference 0.
frozen_secondary: recomputed degree-PageRank consensus matches the released consensus per unit with max absolute difference 0.

Files: rev71_results.json (all aggregates, per-unit values, audits, timings), per_seed_per_unit.csv, per_unit_summary.csv, aggregate_summary.csv, group_summary.csv, cluster_overlap.csv, units/*.json (per-unit raw output with row hashes). Code: code/ensemble/rev71_run_unit.py, code/ensemble/rev71_aggregate.py, and the prune_excluded flag in code/ensemble/robust_method.py (default True, published behavior).
