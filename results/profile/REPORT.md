# Indistinguishability profiles and equivalence-class ceilings

Child 3, corrected ceiling audit, 2026-12-16. Protocol: PROTOCOL_FROZEN.md. Exact Beast inputs only. No paper edit, submission, push, upload, posting, email, or external contact.

## Bound scope, stated precisely

1. The ceiling bounds any scoring rule whose score for a candidate gene depends only on the stated binned profile of that gene, under the locked filtered grading with the stated tie rule.
2. It does not bound models that use finer features, exact neighbor identity, learned embeddings, gene text, or knowledge outside the frozen graph and training supervision.
3. Class ordering in the ceiling uses test labels. That is the oracle part of the construction. No deployable method is claimed to reach the ceiling.
4. Profiles use train1 background, train2 supervision, saved degree and personalized PageRank, and target phenotype links retained in train1. Test and valid labels never enter a profile.

## Headline macro results, 13 primary units

| Profile | Features | Classes per unit, mean | Median test class size, macro mean of medians | Test genes in class larger than 20, macro | Ceiling upper bound average-tie MRR | Attainable average MRR | Ceiling avg Hits10 | Ceiling avg Hits100 | Ceiling upper bound pessimistic-tie MRR | Attainable pessimistic MRR | Ceiling pess Hits10 | Ceiling pess Hits100 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| primary_fine | 55 | 16537 | 1.0 | 0.001 | 0.9984 | 0.9984 | 0.9993 | 1.0000 | 0.9983 | 0.9983 | 0.9989 | 1.0000 |
| moderate | 20 | 15246 | 1.0 | 0.001 | 0.9626 | 0.9625 | 0.9805 | 0.9998 | 0.9611 | 0.9611 | 0.9805 | 0.9998 |
| core | 8 | 6206 | 2.2 | 0.075 | 0.5115 | 0.5094 | 0.5741 | 0.7935 | 0.5069 | 0.5061 | 0.5678 | 0.7854 |
| coarse_ladder_1 | 8 | 1254 | 38.9 | 0.573 | 0.1144 | 0.1065 | 0.2183 | 0.5566 | 0.1056 | 0.1021 | 0.1887 | 0.4945 |
| coarse_ladder_2 | 4 | 31 | 1893.8 | 0.997 | 0.0034 | 0.0032 | 0.0026 | 0.0532 | 0.0021 | 0.0020 | 0.0017 | 0.0456 |

Reference macro values from the locked protocol and local consensus file: model MRR 0.012229, Hits10 0.019993, Hits100 0.088397; consensus MRR 0.012066, Hits10 0.025059, Hits100 0.102006; degree MRR 0.003737; PageRank MRR 0.006650.

## Graph-proximity arms, macro, pessimistic ties, filtered

| Method | MRR | Hits10 | Hits100 | Mean rank |
|---|---|---|---|---|
| degree | 0.003737 | 0.0079 | 0.0574 | 4210.1 |
| pagerank_ppr | 0.006650 | 0.0141 | 0.0783 | 3483.4 |
| consensus_reproduction | 0.012066 | 0.0251 | 0.1020 | 3552.9 |
| shortest_path_distance | 0.000172 | 0.0000 | 0.0000 | 8314.5 |
| two_hop_reachability | 0.000170 | 0.0000 | 0.0000 | 8856.5 |
| common_neighbor_count_extra | 0.008076 | 0.0177 | 0.0633 | 6707.9 |
| adamic_adar_extra | 0.011552 | 0.0270 | 0.0915 | 6450.5 |
| shared_phenotype_count_extra | 0.007742 | 0.0167 | 0.0623 | 6719.0 |
| phenotype_weighted_vote_extra | 0.011272 | 0.0164 | 0.0599 | 6164.6 |

Reproduction check against local consensus reference, maximum absolute difference over 13 units and three metrics: {"degree": 0.0, "pagerank_ppr": 0.0, "consensus_reproduction": 0.0}.

## Per-unit results, primary fine profile

| Unit | Name | Cluster | Candidates | Known | Test | Eligible donors | Classes | Median test class size | Fraction test class larger than 20 | Ceiling avg MRR | Ceiling avg Hits10 | Ceiling avg Hits100 | Ceiling pess MRR | Model MRR ref | Consensus MRR reproduced | Degree MRR | PageRank MRR | Distance MRR | Two-hop MRR |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| mondo:0010196 | Werner syndrome | c1_progeria | 16954 | 856 | 730 | 616 | 16521 | 1.0 | 0.000 | 0.9989 | 1.0000 | 1.0000 | 0.9988 | 0.009061 | 0.015984 | 0.006212 | 0.003144 | 0.000152 | 0.000151 |
| mondo:0008310 | Hutchinson-Gilford progeria syndrome | c1_progeria | 16954 | 467 | 394 | 624 | 16502 | 1.0 | 0.000 | 0.9976 | 1.0000 | 1.0000 | 0.9970 | 0.017665 | 0.020006 | 0.006968 | 0.002227 | 0.000317 | 0.000314 |
| mondo:0011913 | Alzheimer disease 3 | c2_ad_familial | 16951 | 75 | 68 | 579 | 16501 | 1.0 | 0.000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 0.022284 | 0.023988 | 0.005705 | 0.015676 | 0.000243 | 0.000240 |
| mondo:0012853 | Fontaine progeroid syndrome | c1_progeria | 16954 | 230 | 201 | 625 | 16514 | 1.0 | 0.000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 0.008988 | 0.021335 | 0.012745 | 0.001724 | 0.000142 | 0.000142 |
| mondo:0014157 | mandibular hypoplasia-deafness-progeroid syndrome | c6_singletons | 17062 | 60 | 52 | 633 | 16572 | 1.0 | 0.000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 0.003564 | 0.012130 | 0.001845 | 0.001773 | 0.000134 | 0.000133 |
| mondo:0957576 | parkinson disease 25 autosomal recessive | c3_pd | 17045 | 151 | 127 | 547 | 16556 | 1.0 | 0.000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 0.002432 | 0.003014 | 0.000557 | 0.003136 | 0.000164 | 0.000160 |
| mondo:0008199 | late-onset Parkinson disease | c3_pd | 16953 | 66 | 57 | 548 | 16510 | 1.0 | 0.000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 0.030207 | 0.016802 | 0.001579 | 0.016974 | 0.000233 | 0.000231 |
| mondo:0007669 | renal cysts and diabetes syndrome | c4_mody | 17067 | 307 | 258 | 636 | 16580 | 1.0 | 0.000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 0.015922 | 0.007490 | 0.001483 | 0.013655 | 0.000101 | 0.000101 |
| mondo:0010785 | maternally-inherited diabetes and deafness | c6_singletons | 16977 | 110 | 96 | 626 | 16527 | 1.0 | 0.000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 0.004327 | 0.014835 | 0.001387 | 0.008215 | 0.000173 | 0.000172 |
| mondo:0012192 | permanent neonatal diabetes mellitus-pancreatic and cerebellar agenesis | c5_ndm | 16955 | 334 | 281 | 626 | 16513 | 1.0 | 0.004 | 0.9923 | 0.9964 | 1.0000 | 0.9915 | 0.006099 | 0.006713 | 0.007494 | 0.000878 | 0.000134 | 0.000133 |
| mondo:0012522 | diabetes mellitus transient neonatal 3 | c5_ndm | 17063 | 300 | 251 | 637 | 16558 | 1.0 | 0.000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 0.005087 | 0.009045 | 0.001271 | 0.001892 | 0.000155 | 0.000151 |
| mondo:0100164 | permanent neonatal diabetes mellitus | c5_ndm | 17063 | 529 | 459 | 637 | 16566 | 1.0 | 0.002 | 0.9962 | 0.9978 | 1.0000 | 0.9960 | 0.029056 | 0.003924 | 0.000659 | 0.014381 | 0.000146 | 0.000142 |
| mondo:0100165 | permanent neonatal diabetes mellitus 1 | c5_ndm | 17063 | 379 | 329 | 637 | 16559 | 1.0 | 0.003 | 0.9947 | 0.9970 | 1.0000 | 0.9944 | 0.004289 | 0.001596 | 0.000679 | 0.002773 | 0.000145 | 0.000141 |

## Per-unit sensitivity, moderate and core profiles

| Unit | Moderate classes | Moderate median test class | Moderate fraction larger than 20 | Moderate ceiling avg MRR | Moderate ceiling avg Hits100 | Core classes | Core median test class | Core fraction larger than 20 | Core ceiling avg MRR | Core ceiling avg Hits100 |
|---|---|---|---|---|---|---|---|---|---|---|
| mondo:0010196 | 15217 | 1.0 | 0.001 | 0.9765 | 1.0000 | 6704 | 2.0 | 0.041 | 0.5463 | 0.7356 |
| mondo:0008310 | 14922 | 1.0 | 0.000 | 0.9729 | 1.0000 | 5666 | 2.0 | 0.074 | 0.5350 | 0.7716 |
| mondo:0011913 | 14941 | 1.0 | 0.000 | 0.9748 | 1.0000 | 5806 | 1.0 | 0.015 | 0.8215 | 1.0000 |
| mondo:0012853 | 15299 | 1.0 | 0.000 | 0.9836 | 1.0000 | 6695 | 1.0 | 0.050 | 0.6309 | 0.9055 |
| mondo:0014157 | 15519 | 1.0 | 0.000 | 1.0000 | 1.0000 | 7047 | 2.0 | 0.019 | 0.5015 | 1.0000 |
| mondo:0957576 | 15385 | 1.0 | 0.000 | 0.9603 | 1.0000 | 5602 | 2.0 | 0.087 | 0.4621 | 0.8031 |
| mondo:0008199 | 15021 | 1.0 | 0.000 | 1.0000 | 1.0000 | 5881 | 1.0 | 0.018 | 0.7316 | 1.0000 |
| mondo:0007669 | 15643 | 1.0 | 0.000 | 0.9807 | 1.0000 | 7237 | 2.0 | 0.023 | 0.4653 | 0.7558 |
| mondo:0010785 | 15178 | 1.0 | 0.000 | 0.9811 | 1.0000 | 6185 | 1.0 | 0.073 | 0.6650 | 0.9167 |
| mondo:0012192 | 15198 | 1.0 | 0.007 | 0.9391 | 1.0000 | 6619 | 2.0 | 0.078 | 0.4682 | 0.7509 |
| mondo:0012522 | 15257 | 1.0 | 0.000 | 0.9317 | 1.0000 | 5488 | 4.0 | 0.163 | 0.2881 | 0.5618 |
| mondo:0100164 | 15325 | 1.0 | 0.004 | 0.9060 | 0.9978 | 5892 | 4.0 | 0.161 | 0.2752 | 0.5577 |
| mondo:0100165 | 15294 | 1.0 | 0.003 | 0.9070 | 1.0000 | 5851 | 4.0 | 0.167 | 0.2589 | 0.5562 |

## Per-unit sensitivity, all profile variants

| Unit | Profile | Classes | Median test class size | Fraction test class larger than 20 | Fraction test singleton | Ceiling upper avg MRR | Attainable avg MRR | Ceiling upper avg Hits10 | Ceiling upper avg Hits100 | Ceiling upper pess MRR |
|---|---|---|---|---|---|---|---|---|---|---|
| mondo:0010196 | primary_fine | 16521 | 1.0 | 0.000 | 0.993 | 0.9989 | 0.9989 | 1.0000 | 1.0000 | 0.9988 |
| mondo:0010196 | moderate | 15217 | 1.0 | 0.001 | 0.964 | 0.9765 | 0.9765 | 0.9863 | 1.0000 | 0.9760 |
| mondo:0010196 | core | 6704 | 2.0 | 0.041 | 0.466 | 0.5463 | 0.5383 | 0.6041 | 0.7356 | 0.5386 |
| mondo:0010196 | coarse_ladder_1 | 1264 | 35.0 | 0.619 | 0.052 | 0.1188 | 0.0975 | 0.2493 | 0.7000 | 0.1029 |
| mondo:0010196 | coarse_ladder_2 | 30 | 2078.0 | 0.997 | 0.000 | 0.0051 | 0.0047 | 0.0027 | 0.0726 | 0.0030 |
| mondo:0008310 | primary_fine | 16502 | 1.0 | 0.000 | 0.972 | 0.9976 | 0.9976 | 1.0000 | 1.0000 | 0.9970 |
| mondo:0008310 | moderate | 14922 | 1.0 | 0.000 | 0.931 | 0.9729 | 0.9727 | 0.9873 | 1.0000 | 0.9718 |
| mondo:0008310 | core | 5666 | 2.0 | 0.074 | 0.462 | 0.5350 | 0.5313 | 0.5787 | 0.7716 | 0.5301 |
| mondo:0008310 | coarse_ladder_1 | 1283 | 22.0 | 0.551 | 0.066 | 0.1142 | 0.0993 | 0.2893 | 0.6421 | 0.1043 |
| mondo:0008310 | coarse_ladder_2 | 37 | 1226.0 | 0.995 | 0.003 | 0.0085 | 0.0081 | 0.0051 | 0.1015 | 0.0057 |
| mondo:0011913 | primary_fine | 16501 | 1.0 | 0.000 | 1.000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| mondo:0011913 | moderate | 14941 | 1.0 | 0.000 | 0.956 | 0.9748 | 0.9748 | 1.0000 | 1.0000 | 0.9706 |
| mondo:0011913 | core | 5806 | 1.0 | 0.015 | 0.794 | 0.8215 | 0.8215 | 0.8824 | 1.0000 | 0.8164 |
| mondo:0011913 | coarse_ladder_1 | 1256 | 10.0 | 0.206 | 0.103 | 0.1614 | 0.1506 | 0.3529 | 0.6324 | 0.1481 |
| mondo:0011913 | coarse_ladder_2 | 34 | 1245.0 | 1.000 | 0.000 | 0.0030 | 0.0029 | 0.0000 | 0.0588 | 0.0016 |
| mondo:0012853 | primary_fine | 16514 | 1.0 | 0.000 | 1.000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| mondo:0012853 | moderate | 15299 | 1.0 | 0.000 | 0.975 | 0.9836 | 0.9836 | 1.0000 | 1.0000 | 0.9820 |
| mondo:0012853 | core | 6695 | 1.0 | 0.050 | 0.582 | 0.6309 | 0.6288 | 0.6816 | 0.9055 | 0.6264 |
| mondo:0012853 | coarse_ladder_1 | 1347 | 24.0 | 0.617 | 0.080 | 0.1156 | 0.1050 | 0.2289 | 0.6169 | 0.1056 |
| mondo:0012853 | coarse_ladder_2 | 30 | 2102.0 | 0.990 | 0.000 | 0.0076 | 0.0075 | 0.0100 | 0.1045 | 0.0044 |
| mondo:0014157 | primary_fine | 16572 | 1.0 | 0.000 | 1.000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| mondo:0014157 | moderate | 15519 | 1.0 | 0.000 | 1.000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| mondo:0014157 | core | 7047 | 2.0 | 0.019 | 0.442 | 0.5015 | 0.5015 | 0.6346 | 1.0000 | 0.4942 |
| mondo:0014157 | coarse_ladder_1 | 1293 | 56.0 | 0.788 | 0.038 | 0.0640 | 0.0629 | 0.1154 | 0.4808 | 0.0575 |
| mondo:0014157 | coarse_ladder_2 | 29 | 2410.0 | 1.000 | 0.000 | 0.0019 | 0.0018 | 0.0000 | 0.0577 | 0.0010 |
| mondo:0957576 | primary_fine | 16556 | 1.0 | 0.000 | 1.000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| mondo:0957576 | moderate | 15385 | 1.0 | 0.000 | 0.945 | 0.9603 | 0.9603 | 1.0000 | 1.0000 | 0.9576 |
| mondo:0957576 | core | 5602 | 2.0 | 0.087 | 0.402 | 0.4621 | 0.4618 | 0.5197 | 0.8031 | 0.4589 |
| mondo:0957576 | coarse_ladder_1 | 1220 | 15.0 | 0.457 | 0.126 | 0.1823 | 0.1771 | 0.2756 | 0.5354 | 0.1743 |
| mondo:0957576 | coarse_ladder_2 | 30 | 1273.0 | 1.000 | 0.000 | 0.0013 | 0.0009 | 0.0000 | 0.0236 | 0.0007 |
| mondo:0008199 | primary_fine | 16510 | 1.0 | 0.000 | 1.000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| mondo:0008199 | moderate | 15021 | 1.0 | 0.000 | 1.000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| mondo:0008199 | core | 5881 | 1.0 | 0.018 | 0.684 | 0.7316 | 0.7316 | 0.8421 | 1.0000 | 0.7250 |
| mondo:0008199 | coarse_ladder_1 | 1221 | 9.0 | 0.193 | 0.193 | 0.2759 | 0.2719 | 0.4211 | 0.6491 | 0.2643 |
| mondo:0008199 | coarse_ladder_2 | 30 | 1465.0 | 1.000 | 0.000 | 0.0010 | 0.0009 | 0.0000 | 0.0000 | 0.0006 |
| mondo:0007669 | primary_fine | 16580 | 1.0 | 0.000 | 0.992 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| mondo:0007669 | moderate | 15643 | 1.0 | 0.000 | 0.965 | 0.9807 | 0.9807 | 1.0000 | 1.0000 | 0.9794 |
| mondo:0007669 | core | 7237 | 2.0 | 0.023 | 0.434 | 0.4653 | 0.4637 | 0.5078 | 0.7558 | 0.4621 |
| mondo:0007669 | coarse_ladder_1 | 1201 | 55.0 | 0.651 | 0.043 | 0.0760 | 0.0694 | 0.1473 | 0.5349 | 0.0696 |
| mondo:0007669 | coarse_ladder_2 | 30 | 2627.0 | 0.988 | 0.000 | 0.0022 | 0.0020 | 0.0116 | 0.0426 | 0.0012 |
| mondo:0010785 | primary_fine | 16527 | 1.0 | 0.000 | 1.000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| mondo:0010785 | moderate | 15178 | 1.0 | 0.000 | 0.969 | 0.9811 | 0.9811 | 1.0000 | 1.0000 | 0.9781 |
| mondo:0010785 | core | 6185 | 1.0 | 0.073 | 0.615 | 0.6650 | 0.6650 | 0.7188 | 0.9167 | 0.6610 |
| mondo:0010785 | coarse_ladder_1 | 1317 | 16.0 | 0.417 | 0.083 | 0.1459 | 0.1376 | 0.3333 | 0.6250 | 0.1303 |
| mondo:0010785 | coarse_ladder_2 | 31 | 1968.0 | 1.000 | 0.000 | 0.0018 | 0.0017 | 0.0000 | 0.0417 | 0.0010 |
| mondo:0012192 | primary_fine | 16513 | 1.0 | 0.004 | 0.982 | 0.9923 | 0.9923 | 0.9964 | 1.0000 | 0.9915 |
| mondo:0012192 | moderate | 15198 | 1.0 | 0.007 | 0.922 | 0.9391 | 0.9391 | 0.9644 | 1.0000 | 0.9377 |
| mondo:0012192 | core | 6619 | 2.0 | 0.078 | 0.423 | 0.4682 | 0.4660 | 0.5053 | 0.7509 | 0.4647 |
| mondo:0012192 | coarse_ladder_1 | 1272 | 44.0 | 0.665 | 0.046 | 0.0878 | 0.0777 | 0.1673 | 0.5516 | 0.0801 |
| mondo:0012192 | coarse_ladder_2 | 31 | 2215.0 | 1.000 | 0.000 | 0.0040 | 0.0038 | 0.0000 | 0.0996 | 0.0021 |
| mondo:0012522 | primary_fine | 16558 | 1.0 | 0.000 | 1.000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| mondo:0012522 | moderate | 15257 | 1.0 | 0.000 | 0.920 | 0.9317 | 0.9317 | 0.9602 | 1.0000 | 0.9302 |
| mondo:0012522 | core | 5488 | 4.0 | 0.163 | 0.259 | 0.2881 | 0.2863 | 0.3426 | 0.5618 | 0.2849 |
| mondo:0012522 | coarse_ladder_1 | 1217 | 61.0 | 0.741 | 0.028 | 0.0439 | 0.0409 | 0.0876 | 0.4104 | 0.0407 |
| mondo:0012522 | coarse_ladder_2 | 28 | 1895.0 | 1.000 | 0.000 | 0.0015 | 0.0011 | 0.0000 | 0.0398 | 0.0009 |
| mondo:0100164 | primary_fine | 16566 | 1.0 | 0.002 | 0.996 | 0.9962 | 0.9962 | 0.9978 | 1.0000 | 0.9960 |
| mondo:0100164 | moderate | 15325 | 1.0 | 0.004 | 0.898 | 0.9060 | 0.9057 | 0.9216 | 0.9978 | 0.9050 |
| mondo:0100164 | core | 5892 | 4.0 | 0.161 | 0.235 | 0.2752 | 0.2704 | 0.3420 | 0.5577 | 0.2719 |
| mondo:0100164 | coarse_ladder_1 | 1216 | 75.0 | 0.752 | 0.048 | 0.0646 | 0.0603 | 0.1089 | 0.4619 | 0.0614 |
| mondo:0100164 | coarse_ladder_2 | 31 | 2052.0 | 0.996 | 0.000 | 0.0055 | 0.0051 | 0.0044 | 0.0283 | 0.0050 |
| mondo:0100165 | primary_fine | 16559 | 1.0 | 0.003 | 0.994 | 0.9947 | 0.9947 | 0.9970 | 1.0000 | 0.9944 |
| mondo:0100165 | moderate | 15294 | 1.0 | 0.003 | 0.897 | 0.9070 | 0.9070 | 0.9271 | 1.0000 | 0.9058 |
| mondo:0100165 | core | 5851 | 4.0 | 0.167 | 0.240 | 0.2589 | 0.2565 | 0.3040 | 0.5562 | 0.2560 |
| mondo:0100165 | coarse_ladder_1 | 1195 | 84.0 | 0.787 | 0.024 | 0.0369 | 0.0339 | 0.0608 | 0.3951 | 0.0342 |
| mondo:0100165 | coarse_ladder_2 | 29 | 2064.0 | 1.000 | 0.000 | 0.0011 | 0.0007 | 0.0000 | 0.0213 | 0.0007 |

## Exact profile definitions

1. Primary fine profile: all features in the table below, each binned as stated. Two candidate genes are in the same equivalence class only if every binned feature matches.
2. Moderate profile: the subset and coarser bins listed in profile_definitions.json.
3. Coarse ladder profiles: sensitivity variants with very coarse bins, listed in profile_definitions.json. They show how the ceiling falls as profile resolution falls. They do not bound richer profiles.
4. Core profile: distance, saved degree, supervision degree, personalized PageRank, shared phenotype count, phenotype count, Gene Ontology count, and pathway count, with coarse bins listed in profile_definitions.json.
5. Bin kinds: count_fine is exact for counts 0 to 10, then intervals starting 11, 16, 21, 31, 46, 66, 91, 126, 176, 251, 351, 501, 751, 1001, 1501, 2251, 3501, 6001, 10001. count_coarse is exact 0 to 5, then intervals starting 6, 11, 21, 41, 81, 161, 321, 641, 1281, 2561, 5121, 10241. count_vcoarse intervals start 0, 1, 3, 11, 41, 161, 641, 2561, 10241. small_exact is exact 0 to 20, then count_fine widening. logW bins positive values by floor of log10 value divided by W, with zero as its own code. ratioW bins a fraction by floor of value divided by W. exact_capC caps an exact integer at C, with unreachable distance coded 99. pct2 bins a percentile in steps of 0.02. decile01 bins entropy in steps of 0.1 nats.
6. Class size for test genes is reported on the unfiltered candidate set, meaning candidates minus non-target known positives. Blockers in a class are unfiltered candidates that are not test genes. Only blockers can rank ahead of a graded test gene under locked filtering.
7. Ceiling computation: the true profile ceiling is the best ordering of test-containing classes, separately for MRR, Hits10, Hits100, and for average and pessimistic ties. Average rank in a class placed after a given number of earlier blockers is offset plus 1 plus half the class blocker count. Pessimistic rank is offset plus 1 plus the full class blocker count. The reported ceiling is a valid assignment upper bound on that best ordering: the class at position p has offset at least the sum of the p smallest blocker counts, and the Hungarian assignment maximizes the sum of contributions capped at those minimum offsets, also capped by the first-place relaxation. An attainable optimized ordering, from sorting keys and greedy starts improved by adjacent swaps, is reported beside it. The true ceiling lies in that bracket. Bracket widths are in summary.json and results_per_unit.json.

| Feature | Primary bin | Definition |
|---|---|---|
| bg_degree_distinct | count_fine | Distinct neighbors in train1 background graph, undirected, self-loop counts as one neighbor |
| bg_edge_incidence | count_fine | Incident train1 edge endpoints, undirected, self-loop counts twice |
| supervision_degree_eligible | small_exact | Distinct eligible training diseases in train2 linked to the gene |
| supervision_edge_count | small_exact | Incident train2 edge endpoints for the gene |
| distance_combined | exact_cap7 | Shortest path hops from target disease to gene in undirected train1 plus train2 graph; 99 unreachable |
| distance_train1 | exact_cap7 | Shortest path hops from target disease to gene in undirected train1 graph only; 99 unreachable |
| ppr_saved | log0.25 | Saved personalized PageRank score from baseline npz, ppr_export |
| degree_saved | count_fine | Saved degree from baseline npz, degree_export, equal to train1 plus train2 edge incidence |
| hp_neighbor_count | count_fine | Distinct phenotype (hp, entity type 9) neighbors in train1 |
| shared_phenotype_target_count | small_exact | Distinct phenotypes adjacent to both the gene and the target disease in train1 |
| shared_phenotype_fraction_target | ratio0.05 | Shared phenotype count divided by number of target phenotypes in train1 |
| go_total_count | count_fine | Distinct Gene Ontology (go) neighbors in train1, entity types 1, 2 and 7 |
| go_type1_count | count_fine | Distinct go neighbors with entity type 1 in train1 |
| go_type2_count | count_fine | Distinct go neighbors with entity type 2 in train1 |
| go_type7_count | count_fine | Distinct go neighbors with entity type 7 in train1 |
| reactome_count | count_fine | Distinct pathway (reactome, entity type 8) neighbors in train1 |
| gene_neighbor_count_bg | count_fine | Distinct gene (ensembl, entity type 6) neighbors in train1, self excluded |
| disease_neighbor_count_bg | small_exact | Distinct disease neighbors (entity type 3) in train1 |
| mondo_neighbor_count_bg | small_exact | Distinct mondo neighbors in train1 |
| drug_neighbor_count_bg | small_exact | Distinct drug or compound neighbors (entity type 4) in train1 |
| other_neighbor_count_bg | small_exact | Distinct train1 neighbors of all remaining entity types |
| interacts_incidence | count_fine | Incident train1 INTERACTS_WITH edge endpoints |
| associated_incidence_bg | count_fine | Incident train1 ASSOCIATED_WITH edge endpoints |
| phenotype_present_incidence | small_exact | Incident train1 PHENOTYPE_PRESENT edge endpoints |
| parent_incidence | small_exact | Incident train1 PARENT edge endpoints |
| drug_relation_incidence | small_exact | Incident train1 edge endpoints with any other relation, mostly drug action relations |
| mean_neighbor_degree | log0.1 | Mean distinct-neighbor degree in train1 plus train2 over the gene neighbors in that graph |
| max_neighbor_degree | count_fine | Maximum distinct-neighbor degree in train1 plus train2 over the gene neighbors |
| supervised_gene_neighbor_count | count_fine | Distinct gene neighbors in train1 that appear in at least one eligible training disease gene set |
| supervised_neighbor_fraction | ratio0.05 | Supervised gene neighbor count divided by gene neighbor count in train1 |
| sum_supervision_degree_gene_neighbors | count_fine | Sum of eligible supervision degree over gene neighbors in train1 |
| common_neighbors_target | small_exact | Distinct nodes adjacent to both the gene and the target disease in train1 plus train2 |
| adamic_adar_target | log0.25 | Sum over common neighbors with the target of 1 divided by log of that neighbor degree, train1 plus train2 |
| phenotype_neighbor_diseases_containing | small_exact | Eligible training diseases that share at least one phenotype with the target in train1 and contain the gene in train2 |
| phenotype_weighted_vote | log0.25 | Sum over eligible diseases containing the gene of phenotype overlap with target divided by disease gene set size |
| phenotype_jaccard_vote | log0.25 | Sum over eligible diseases containing the gene of phenotype Jaccard with target divided by disease gene set size |
| max_phenotype_overlap_containing | small_exact | Maximum phenotype overlap with target among eligible diseases containing the gene |
| eligible_inv_size_vote | log0.25 | Sum over eligible diseases containing the gene of 1 divided by disease gene set size |
| mean_eligible_set_size | log0.1 | Mean gene set size of eligible diseases containing the gene, 0 if none |
| max_eligible_set_size | count_fine | Maximum gene set size of eligible diseases containing the gene, 0 if none |
| co_member_union_size | count_fine | Distinct other candidate genes sharing at least one eligible training disease gene set with the gene |
| max_co_membership | small_exact | Maximum number of eligible disease gene sets shared with any single other candidate gene |
| neighbor_in_eligible_set_max | small_exact | Maximum over eligible diseases of the number of gene neighbors of the candidate inside that disease gene set |
| neighbor_in_eligible_set_mean | log0.25 | Mean over eligible diseases of the number of gene neighbors of the candidate inside that disease gene set |
| neighbor_in_eligible_set_n_ge1 | count_fine | Number of eligible disease gene sets containing at least one gene neighbor of the candidate |
| neighbor_in_eligible_set_n_ge3 | count_fine | Number of eligible disease gene sets containing at least three gene neighbors of the candidate |
| shared_annotation_max | count_fine | Maximum over eligible diseases of shared Gene Ontology plus pathway terms between the candidate and the union annotation of that disease gene set |
| shared_annotation_mean | log0.25 | Mean over eligible diseases of that shared annotation count |
| triangle_count_gene | count_fine | Triangles in the undirected gene to gene train1 graph containing the candidate, self-loops removed |
| clustering_coeff_gene | ratio0.05 | Gene graph clustering coefficient, 2 times triangles divided by gene degree times gene degree minus 1 |
| neighbor_type_entropy | decile01 | Shannon entropy in nats of the train1 neighbor entity type distribution |
| two_hop_reachable | binary | 1 if distance to target in train1 plus train2 is at most 2 hops, else 0 |
| supervision_fraction_of_degree | ratio0.05 | Supervision edge count divided by saved degree |
| ppr_percentile | pct2 | Average-rank percentile of saved personalized PageRank within the candidate universe |
| degree_percentile | pct2 | Average-rank percentile of saved degree within the candidate universe |

## Verification and timing

1. Toy unit tests in the code check pessimistic grading, distance direction with nearest first, the ceiling bracket against brute-force permutations on 60 random small class sets for all metrics and tie rules, and binning edges. See self_test.log.
2. Saved degree was recomputed as train1 plus train2 edge incidence for every unit. Maximum absolute difference per unit is in results_per_unit.json.
3. Eligible donor exclusion overlap inside train2 is reported per unit in results_per_unit.json. The protocol expects an empty overlap.
4. Total wall time 91.1 seconds on Beast for the units in this run. Per-unit and per-stage timing is in timing.json.

## Interpretation limits for the coordinator

1. A near injective profile gives a ceiling near 1 by construction. Oracle ordering knows which singleton class holds a test gene, and other test genes are filtered, so that test gene ranks first. A high ceiling of that kind is not evidence that deployable signal exists. A low ceiling would have been strong evidence against profile-only rules. The asymmetry matters.
2. Read the primary fine ceiling as a bound on profile-only rules with that rich binned profile. If it is high, this arm does not show low signal. It shows the rich profile separates genes enough that indistinguishability alone cannot cap performance near the model.
3. Read moderate, core, and coarse ladder ceilings as sensitivity to profile richness. They bound only those coarser profiles.
4. Graph-proximity arms are deployable scores with no test labels, graded with pessimistic ties. Distance ranks nearest first. Two-hop reachability is a binary score, so pessimistic ties penalize it heavily by construction.

