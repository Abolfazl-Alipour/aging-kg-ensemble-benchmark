# Strong-method robustness: paired multi-seed, band, and gene-hp ablation

Date: 2026-12-16. Writes only under merged/strong-robustness/. Paper rev22 untouched. No submission, push, upload, posting, email, or external contact. This is a robustness follow-up to the strong-method deployable check, not a ceiling and not an oracle.

Terms used below, in plain form:

1. Macro13 is the unweighted mean of the 13 per-unit values. Micro is the mean over all 3,303 test genes, so large units weigh more. Group6 is the mean of the six co-withholding group means, so each group weighs one sixth.
2. The disclosed band is the set of training diseases retained by the frozen design although their gene-set overlap with the target is 0.15 to 0.30. Band removed means those diseases are removed from training, donors, and background features.
3. Gene-hp edges are hp ASSOCIATED_WITH gene rows in train1, where hp is a Human Phenotype Ontology term. No gene-hp means every such edge is removed before feature construction.
4. Paired means the same seed and the same sampled training rows for every shared training disease in every arm, so an arm difference cannot come from a different random draw.

## Headline verdict

1. Ensemble advantage over the saved model: survives the paired multi-seed rerun on macro13 MRR. Seed mean ensemble 0.022720 +/- 0.001873 against model 0.012229 and consensus 0.012066. Micro ensemble 0.014626 +/- 0.000322 against model 0.012526. Group6 ensemble 0.027989 +/- 0.002814 against model 0.013585. The ensemble beats the model in 9 of 13 units on seed-mean MRR and in 4 of 6 groups.
2. Band independence: paired band-removed minus primary ensemble macro13 MRR delta is -0.001201 +/- 0.001529, micro delta -0.001201 +/- 0.000816, group6 delta -0.001576 +/- 0.002424. Band-removed ensemble macro13 is 0.021519 +/- 0.003228, above the model in every seed, on macro13 and on micro. The advantage survives band removal, but band independence in the strong sense of barely changes does not: the paired drop is 5.3 percent of macro13 MRR, 8.2 percent of micro MRR, and 9.4 percent of macro13 Hits@100, with Hits@100 negative in every seed. Correct wording is partial band dependence, not band-driven and not band-independent.
3. Gene-hp ablation: removing every hp-gene edge moves ensemble macro13 MRR by -0.001482 +/- 0.002480 to 0.021238 +/- 0.001556. No gene-hp plus band removed is 0.019975 +/- 0.001410. GBM alone moves from 0.017557 +/- 0.001946 to 0.011860 +/- 0.000999. Vote and MF do not read hp-gene edges, so their no gene-hp values are identical to primary by construction, verified in code. The ensemble advantage does not depend on hp-gene edges, but the GBM advantage does: GBM without gene-hp is below the saved model on macro13 and micro, and hp-gene edges carry about one third of GBM macro13 MRR. This ablation cannot tell whether that share is legitimate background knowledge or a provenance shortcut.
4. Target-agnostic GBM, which cannot use target-specific information, reaches macro13 MRR 0.006842 +/- 0.001073, and 0.006673 +/- 0.001682 with gene-hp also removed. Supervision count only is 0.007998. Compare these with GBM primary 0.017557 +/- 0.001946 and model 0.012229 before attributing the GBM gain to target-specific signal.

## Design

1. Seeds: 20261216, 20261217, 20261218, 20261219, 20261220. Five seeds, final deployable arm only. No nested validation and no pathway diagnostic were rerun.
2. Training rows: positives capped at 300 per disease, 5 uniform negatives per positive, sampled from a random stream keyed by seed, unit, and training disease. Shared diseases contribute identical sampled positives and negatives to primary, band removed, no gene-hp, no gene-hp plus band removed, and target-agnostic arms. GBM random_state and MF singular value decomposition random_state equal the seed in every arm. Vote is deterministic. Hyperparameters are the original fixed constants. No valid or test tuning. Valid and test labels are used only for final grading under the locked filtered pessimistic-tie rule.
3. Arms: primary; band removed; no gene-hp; no gene-hp plus band removed. Each arm reports GBM, phenotype-mapped matrix factorization (MF), phenotype-similarity donor vote cosine and Jaccard, and the predeclared ensemble, which is the equal average of percentile ranks of GBM, MF, and vote cosine. GBM features already include vote features, so the ensemble is not three independent methods.
4. No gene-hp exact definition: train1 has 768,844 hp-gene rows out of 1,431,945 edges, all distinct pairs. The gene-by-hp matrix is set to zero, so log_hp_count, phe_overlap_count, phe_overlap_idf, phe_cosine_idf, phe_max_idf_shared, phe_diffusion, and ppi_phe_diffusion are identically zero, and the hp-gene row count is subtracted from gene degree before log_degree. Mean hp edges per candidate gene run 45.0 to 45.4 by unit. The disease phenotype profile, which is PHENOTYPE_PRESENT disease-to-hp edges, a different edge type, is retained unchanged, as is hp inverse document frequency, which is computed from disease phenotype profiles only. The two are clearly separable in the export and in code. Limit: this ablates direct hp-gene edges only. Gene Ontology membership, Reactome membership, protein interaction, drug counts, and supervision counts remain, and disease phenotype profiles remain, so a surviving score does not prove those inputs are clean and a falling score does not prove hp-gene edges were leakage rather than legitimate background knowledge.
5. Target-agnostic exact definition: GBM retrained on the same paired rows with only log_degree, log_hp_count, log_go_count, log_react_count, log_ppi_degree, log_chembl_count, and log_supcount_excl. No query phenotype, vote, donor, or transfer feature enters training or scoring. The no gene-hp variant uses the ablated degree and zero hp count. MF and vote have no target-agnostic form other than a constant vector, so no target-agnostic ensemble is defined.
6. The first seed equals the original seed value, but training rows differ from the original run because sampling is now per-disease paired and nested validation no longer consumes the stream first. Exact agreement with the original single-seed numbers is therefore not expected and is not a check.

## Instrument checks

1. Paired rows: 116,795 shared-disease row-hash comparisons across arms and seeds, 0 mismatches.
2. Zero-band units (mondo:0014157, mondo:0008199): primary and band-removed scores are identical for GBM, MF, vote, and ensemble at every seed, maximum absolute score difference 0.0. In the original unpaired run these units swung by sampling noise alone: mondo:0014157 ensemble 0.01094 to 0.02029, GBM 0.02955 to 0.02450; mondo:0008199 ensemble 0.08068 to 0.06705, GBM 0.09293 to 0.07187. That swing is now exactly zero, as it must be when the band is empty.
3. No gene-hp: the seven zeroed GBM features have maximum absolute value 0 in every unit, the gene-by-hp matrix has 0 nonzeros, and vote and MF recomputed on no gene-hp unit data match primary exactly, maximum absolute metric difference 0.0. Vote across-seed standard deviation is 0.0, as required for a deterministic method.
4. Grading: recomputed degree, PageRank, and consensus match the saved consensus file per unit with maximum absolute difference 0.000e+00 across MRR, Hits@10, Hits@100, and mean rank.

## Aggregate MRR, seed mean +/- seed sd over 5 seeds

| method | macro13 | micro | group6 |
|---|---:|---:|---:|
| ensemble, primary | 0.022720 +/- 0.001873 | 0.014626 +/- 0.000322 | 0.027989 +/- 0.002814 |
| GBM, primary | 0.017557 +/- 0.001946 | 0.011837 +/- 0.000579 | 0.020779 +/- 0.003101 |
| MF, primary | 0.015929 +/- 0.000668 | 0.011454 +/- 0.000369 | 0.019410 +/- 0.001178 |
| vote cosine, primary | 0.015552 +/- 0.000000 | 0.010648 +/- 0.000000 | 0.020955 +/- 0.000000 |
| vote Jaccard, primary | 0.011800 +/- 0.000000 | 0.005952 +/- 0.000000 | 0.017144 +/- 0.000000 |
| ensemble, band removed | 0.021519 +/- 0.003228 | 0.013425 +/- 0.000924 | 0.026414 +/- 0.005020 |
| GBM, band removed | 0.016005 +/- 0.002300 | 0.009477 +/- 0.000545 | 0.019116 +/- 0.002676 |
| MF, band removed | 0.015927 +/- 0.000526 | 0.011641 +/- 0.000245 | 0.019714 +/- 0.001258 |
| vote cosine, band removed | 0.015036 +/- 0.000000 | 0.010382 +/- 0.000000 | 0.019996 +/- 0.000000 |
| ensemble, no gene-hp | 0.021238 +/- 0.001556 | 0.014904 +/- 0.000615 | 0.025455 +/- 0.002609 |
| GBM, no gene-hp | 0.011860 +/- 0.000999 | 0.009800 +/- 0.000758 | 0.013257 +/- 0.001443 |
| MF, no gene-hp (identical by construction) | 0.015929 +/- 0.000668 | 0.011454 +/- 0.000369 | 0.019410 +/- 0.001178 |
| vote cosine, no gene-hp (identical by construction) | 0.015552 +/- 0.000000 | 0.010648 +/- 0.000000 | 0.020955 +/- 0.000000 |
| ensemble, no gene-hp and band removed | 0.019975 +/- 0.001410 | 0.013687 +/- 0.001031 | 0.024068 +/- 0.001923 |
| GBM, no gene-hp and band removed | 0.011550 +/- 0.001653 | 0.008834 +/- 0.001261 | 0.013574 +/- 0.002367 |
| GBM, target-agnostic | 0.006842 +/- 0.001073 | 0.004261 +/- 0.000409 | 0.008609 +/- 0.001851 |
| GBM, target-agnostic and no gene-hp | 0.006673 +/- 0.001682 | 0.003948 +/- 0.000580 | 0.008161 +/- 0.002346 |
| supervision count only, primary | 0.007998 +/- 0.000000 | 0.003326 +/- 0.000000 | 0.011913 +/- 0.000000 |
| supervision count only, band removed | 0.007430 +/- 0.000000 | 0.002976 +/- 0.000000 | 0.011087 +/- 0.000000 |
| BioPathNet model, saved | 0.012229 +/- 0.000000 | 0.012526 +/- 0.000000 | 0.013585 +/- 0.000000 |
| consensus, saved | 0.012066 +/- 0.000000 | 0.011287 +/- 0.000000 | 0.013216 +/- 0.000000 |
| degree, saved | 0.003737 +/- 0.000000 | 0.004224 +/- 0.000000 | 0.003507 +/- 0.000000 |
| PageRank, saved | 0.006650 +/- 0.000000 | 0.005628 +/- 0.000000 | 0.008621 +/- 0.000000 |

## Aggregate Hits and mean rank, macro13 seed mean +/- seed sd

| method | Hits@10 | Hits@100 | mean rank |
|---|---:|---:|---:|
| ensemble, primary | 0.040119 +/- 0.003934 | 0.150932 +/- 0.005016 | 3863.4 +/- 30.8 |
| GBM, primary | 0.030405 +/- 0.003458 | 0.142141 +/- 0.007719 | 3413.8 +/- 12.9 |
| MF, primary | 0.037668 +/- 0.001898 | 0.144303 +/- 0.003852 | 6376.5 +/- 99.4 |
| vote cosine, primary | 0.026208 +/- 0.000000 | 0.083547 +/- 0.000000 | 6105.1 +/- 0.0 |
| vote Jaccard, primary | 0.020066 +/- 0.000000 | 0.070634 +/- 0.000000 | 6143.5 +/- 0.0 |
| ensemble, band removed | 0.037393 +/- 0.002692 | 0.136817 +/- 0.003356 | 4098.6 +/- 26.3 |
| GBM, band removed | 0.029112 +/- 0.004680 | 0.116452 +/- 0.006605 | 3587.8 +/- 10.6 |
| MF, band removed | 0.035272 +/- 0.001275 | 0.136919 +/- 0.003505 | 7097.1 +/- 56.7 |
| vote cosine, band removed | 0.024997 +/- 0.000000 | 0.080454 +/- 0.000000 | 7113.0 +/- 0.0 |
| ensemble, no gene-hp | 0.037889 +/- 0.003042 | 0.142788 +/- 0.003684 | 4153.1 +/- 31.7 |
| GBM, no gene-hp | 0.024845 +/- 0.002774 | 0.124777 +/- 0.007844 | 3954.5 +/- 10.4 |
| MF, no gene-hp (identical by construction) | 0.037668 +/- 0.001898 | 0.144303 +/- 0.003852 | 6376.5 +/- 99.4 |
| vote cosine, no gene-hp (identical by construction) | 0.026208 +/- 0.000000 | 0.083547 +/- 0.000000 | 6105.1 +/- 0.0 |
| ensemble, no gene-hp and band removed | 0.033935 +/- 0.001874 | 0.132579 +/- 0.001846 | 4465.6 +/- 30.0 |
| GBM, no gene-hp and band removed | 0.023958 +/- 0.003473 | 0.110333 +/- 0.010205 | 4276.0 +/- 17.0 |
| GBM, target-agnostic | 0.010559 +/- 0.001488 | 0.066667 +/- 0.003297 | 3865.8 +/- 4.2 |
| GBM, target-agnostic and no gene-hp | 0.009644 +/- 0.002743 | 0.060511 +/- 0.005798 | 4125.0 +/- 10.0 |
| supervision count only, primary | 0.012813 +/- 0.000000 | 0.059974 +/- 0.000000 | 5406.5 +/- 0.0 |
| supervision count only, band removed | 0.011076 +/- 0.000000 | 0.055026 +/- 0.000000 | 6351.8 +/- 0.0 |
| BioPathNet model, saved | 0.019993 +/- 0.000000 | 0.088397 +/- 0.000000 | 3753.8 +/- 0.0 |
| consensus, saved | 0.025059 +/- 0.000000 | 0.102006 +/- 0.000000 | 3552.9 +/- 0.0 |
| degree, saved | 0.007897 +/- 0.000000 | 0.057360 +/- 0.000000 | 4210.1 +/- 0.0 |
| PageRank, saved | 0.014109 +/- 0.000000 | 0.078269 +/- 0.000000 | 3483.4 +/- 0.0 |

## Per-seed macro13 MRR, key methods

| seed | ensemble | ensemble band removed | ensemble no gene-hp | GBM | GBM no gene-hp | GBM target-agnostic | model |
|---|---:|---:|---:|---:|---:|---:|---:|
| 20261216 | 0.025335 | 0.026684 | 0.022676 | 0.019803 | 0.012481 | 0.005388 | 0.012229 |
| 20261217 | 0.021210 | 0.018782 | 0.021749 | 0.015665 | 0.012706 | 0.006478 | 0.012229 |
| 20261218 | 0.021280 | 0.019049 | 0.020606 | 0.018607 | 0.012469 | 0.006581 | 0.012229 |
| 20261219 | 0.021708 | 0.020702 | 0.022324 | 0.018345 | 0.011252 | 0.007619 | 0.012229 |
| 20261220 | 0.024068 | 0.022378 | 0.018834 | 0.015367 | 0.010393 | 0.008142 | 0.012229 |

## Paired deltas, seed mean +/- seed sd of the per-seed delta

| contrast | macro13 MRR | micro MRR | group6 MRR | macro13 Hits@10 | macro13 Hits@100 |
|---|---:|---:|---:|---:|---:|
| ensemble band removed minus primary | -0.001201 +/- 0.001529 | -0.001201 +/- 0.000816 | -0.001576 +/- 0.002424 | -0.002726 +/- 0.002431 | -0.014114 +/- 0.002840 |
| GBM band removed minus primary | -0.001552 +/- 0.001813 | -0.002359 +/- 0.000538 | -0.001662 +/- 0.003922 | -0.001293 +/- 0.002584 | -0.025689 +/- 0.005098 |
| MF band removed minus primary | -0.000002 +/- 0.000917 | 0.000186 +/- 0.000353 | 0.000304 +/- 0.001959 | -0.002396 +/- 0.002539 | -0.007383 +/- 0.002400 |
| vote band removed minus primary | -0.000516 +/- 0.000000 | -0.000266 +/- 0.000000 | -0.000959 +/- 0.000000 | -0.001211 +/- 0.000000 | -0.003092 +/- 0.000000 |
| ensemble no gene-hp minus primary | -0.001482 +/- 0.002480 | 0.000278 +/- 0.000786 | -0.002535 +/- 0.003251 | -0.002230 +/- 0.003383 | -0.008143 +/- 0.004791 |
| GBM no gene-hp minus primary | -0.005697 +/- 0.001789 | -0.002037 +/- 0.000741 | -0.007522 +/- 0.002564 | -0.005561 +/- 0.001632 | -0.017364 +/- 0.004039 |
| ensemble band removed minus primary, within no gene-hp | -0.001262 +/- 0.000997 | -0.001218 +/- 0.000566 | -0.001387 +/- 0.002298 | -0.003954 +/- 0.002756 | -0.010209 +/- 0.002209 |
| ensemble no gene-hp and band removed minus primary | -0.002745 +/- 0.002975 | -0.000940 +/- 0.001219 | -0.003921 +/- 0.004253 | -0.006184 +/- 0.004574 | -0.018352 +/- 0.005052 |
| ensemble minus model | 0.010491 +/- 0.001873 | 0.002100 +/- 0.000322 | 0.014405 +/- 0.002814 | 0.020126 +/- 0.003934 | 0.062535 +/- 0.005016 |
| ensemble band removed minus model | 0.009290 +/- 0.003228 | 0.000899 +/- 0.000924 | 0.012829 +/- 0.005020 | 0.017400 +/- 0.002692 | 0.048421 +/- 0.003356 |
| ensemble no gene-hp minus model | 0.009009 +/- 0.001556 | 0.002378 +/- 0.000615 | 0.011870 +/- 0.002609 | 0.017896 +/- 0.003042 | 0.054392 +/- 0.003684 |
| ensemble no gene-hp and band removed minus model | 0.007746 +/- 0.001410 | 0.001160 +/- 0.001031 | 0.010484 +/- 0.001923 | 0.013942 +/- 0.001874 | 0.044183 +/- 0.001846 |
| GBM target-agnostic minus GBM | -0.010716 +/- 0.002735 | -0.007576 +/- 0.000881 | -0.012170 +/- 0.004467 | -0.019847 +/- 0.004722 | -0.075474 +/- 0.010900 |

Original unpaired single-seed band delta for the ensemble was macro13 MRR -0.000247, micro MRR -0.001765, macro13 Hits@10 -0.007020, macro13 Hits@100 -0.022290. Original ensemble macro13 MRR was 0.024724 and band removed was 0.024476.

## Per-unit MRR, seed mean +/- seed sd

| unit | group | band | n_test | ensemble | ensemble band removed | ensemble no gene-hp | GBM | GBM no gene-hp | model | consensus |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| mondo:0010196 | c1_progeria | 63 | 730 | 0.00454 +/- 0.00079 | 0.00353 +/- 0.00079 | 0.00491 +/- 0.00037 | 0.00775 +/- 0.00139 | 0.00485 +/- 0.00116 | 0.00906 | 0.01598 |
| mondo:0008310 | c1_progeria | 30 | 394 | 0.00929 +/- 0.00156 | 0.00909 +/- 0.00058 | 0.00528 +/- 0.00075 | 0.01210 +/- 0.00192 | 0.00519 +/- 0.00230 | 0.01766 | 0.02001 |
| mondo:0011913 | c2_ad_familial | 23 | 68 | 0.06367 +/- 0.01140 | 0.05823 +/- 0.01862 | 0.05253 +/- 0.01459 | 0.04417 +/- 0.02054 | 0.02671 +/- 0.00685 | 0.02228 | 0.02399 |
| mondo:0012853 | c1_progeria | 16 | 201 | 0.00917 +/- 0.00083 | 0.01202 +/- 0.00124 | 0.01253 +/- 0.00102 | 0.01061 +/- 0.00128 | 0.00918 +/- 0.00105 | 0.00899 | 0.02134 |
| mondo:0014157 | c6_singletons | 0 | 52 | 0.01156 +/- 0.00255 | 0.01156 +/- 0.00255 | 0.00663 +/- 0.00056 | 0.01922 +/- 0.00614 | 0.00586 +/- 0.00093 | 0.00356 | 0.01213 |
| mondo:0957576 | c3_pd | 43 | 127 | 0.03135 +/- 0.00816 | 0.03002 +/- 0.01217 | 0.02796 +/- 0.00672 | 0.01257 +/- 0.00402 | 0.01146 +/- 0.00337 | 0.00243 | 0.00301 |
| mondo:0008199 | c3_pd | 0 | 57 | 0.08178 +/- 0.02837 | 0.08178 +/- 0.02837 | 0.07285 +/- 0.01463 | 0.06570 +/- 0.02946 | 0.02826 +/- 0.00836 | 0.03021 | 0.01680 |
| mondo:0007669 | c4_mody | 22 | 258 | 0.01150 +/- 0.00087 | 0.01074 +/- 0.00077 | 0.01457 +/- 0.00098 | 0.00547 +/- 0.00200 | 0.00569 +/- 0.00080 | 0.01592 | 0.00749 |
| mondo:0010785 | c6_singletons | 16 | 96 | 0.01852 +/- 0.00043 | 0.01569 +/- 0.00057 | 0.01850 +/- 0.00063 | 0.01388 +/- 0.00227 | 0.01479 +/- 0.00636 | 0.00433 | 0.01484 |
| mondo:0012192 | c5_ndm | 21 | 281 | 0.00599 +/- 0.00086 | 0.00546 +/- 0.00141 | 0.00651 +/- 0.00005 | 0.00687 +/- 0.00320 | 0.00799 +/- 0.00226 | 0.00610 | 0.00671 |
| mondo:0012522 | c5_ndm | 17 | 251 | 0.00721 +/- 0.00124 | 0.00606 +/- 0.00080 | 0.00836 +/- 0.00106 | 0.00323 +/- 0.00214 | 0.00287 +/- 0.00084 | 0.00509 | 0.00905 |
| mondo:0100164 | c5_ndm | 13 | 459 | 0.03281 +/- 0.00239 | 0.02847 +/- 0.00196 | 0.03853 +/- 0.00177 | 0.02258 +/- 0.00283 | 0.02763 +/- 0.00420 | 0.02906 | 0.00392 |
| mondo:0100165 | c5_ndm | 13 | 329 | 0.00797 +/- 0.00071 | 0.00710 +/- 0.00007 | 0.00693 +/- 0.00041 | 0.00410 +/- 0.00063 | 0.00372 +/- 0.00093 | 0.00429 | 0.00160 |

Full per-unit seed mean and sd for every method and metric are in per_unit_seed_summary.csv. Per-seed per-unit values are in per_seed_per_unit.csv.

## Six-group MRR, seed mean +/- seed sd

| method | c1_progeria (3) | c2_ad_familial (1) | c3_pd (2) | c4_mody (1) | c5_ndm (4) | c6_singletons (2) |
|---|---:|---:|---:|---:|---:|---:|
| ensemble, primary | 0.00767 +/- 0.00062 | 0.06367 +/- 0.01140 | 0.05656 +/- 0.01051 | 0.01150 +/- 0.00087 | 0.01350 +/- 0.00037 | 0.01504 +/- 0.00130 |
| ensemble, band removed | 0.00821 +/- 0.00070 | 0.05823 +/- 0.01862 | 0.05590 +/- 0.01194 | 0.01074 +/- 0.00077 | 0.01177 +/- 0.00056 | 0.01363 +/- 0.00125 |
| ensemble, no gene-hp | 0.00758 +/- 0.00043 | 0.05253 +/- 0.01459 | 0.05041 +/- 0.00633 | 0.01457 +/- 0.00098 | 0.01508 +/- 0.00063 | 0.01257 +/- 0.00056 |
| ensemble, no gene-hp and band removed | 0.00655 +/- 0.00057 | 0.04966 +/- 0.01208 | 0.05003 +/- 0.00645 | 0.01347 +/- 0.00159 | 0.01372 +/- 0.00123 | 0.01098 +/- 0.00037 |
| GBM, primary | 0.01015 +/- 0.00078 | 0.04417 +/- 0.02054 | 0.03913 +/- 0.01379 | 0.00547 +/- 0.00200 | 0.00919 +/- 0.00126 | 0.01655 +/- 0.00303 |
| GBM, no gene-hp | 0.00640 +/- 0.00073 | 0.02671 +/- 0.00685 | 0.01986 +/- 0.00322 | 0.00569 +/- 0.00080 | 0.01055 +/- 0.00152 | 0.01032 +/- 0.00301 |
| MF, primary | 0.00330 +/- 0.00005 | 0.03930 +/- 0.00565 | 0.03136 +/- 0.00089 | 0.01651 +/- 0.00064 | 0.01334 +/- 0.00044 | 0.01265 +/- 0.00168 |
| vote cosine, primary | 0.00330 +/- 0.00000 | 0.06143 +/- 0.00000 | 0.03607 +/- 0.00000 | 0.01239 +/- 0.00000 | 0.01062 +/- 0.00000 | 0.00193 +/- 0.00000 |
| GBM, target-agnostic | 0.00510 +/- 0.00099 | 0.02307 +/- 0.00946 | 0.01658 +/- 0.00625 | 0.00146 +/- 0.00028 | 0.00254 +/- 0.00057 | 0.00291 +/- 0.00144 |
| BioPathNet model, saved | 0.01190 +/- 0.00000 | 0.02228 +/- 0.00000 | 0.01632 +/- 0.00000 | 0.01592 +/- 0.00000 | 0.01113 +/- 0.00000 | 0.00395 +/- 0.00000 |
| consensus, saved | 0.01911 +/- 0.00000 | 0.02399 +/- 0.00000 | 0.00991 +/- 0.00000 | 0.00749 +/- 0.00000 | 0.00532 +/- 0.00000 | 0.01348 +/- 0.00000 |

## Reading

1. Seed noise scale: ensemble macro13 MRR seed sd is 0.001873, GBM macro13 seed sd is 0.001946, MF macro13 seed sd is 0.000668. Per-unit seed sd is much larger on small units, which is why the original single-seed per-unit values, and any band comparison built on unpaired draws, were unreliable. Macro13 and micro seed means over 5 paired seeds are the stable quantities here.
2. Ensemble against model by seed: units beating the model per seed are [9, 9, 8, 9, 10] of 13. Band removed: [10, 10, 9, 9, 8] of 13. No gene-hp: [10, 10, 10, 10, 10] of 13. Mean rank remains worse for the ensemble than for the model on macro13 (3863 against 3754), so the advantage is a top-of-list MRR and Hits advantage, not a uniform ranking advantage.
3. Band reading: the paired ensemble drop on band removal is consistent in sign for Hits@100 in every seed and for MRR in 4 of 5 seeds, and it repeats inside the no gene-hp arm. The original unpaired macro13 MRR delta understated the band effect because sampling noise moved the two arms in opposite directions. Band-removed ensemble still beats the model on macro13, micro, and group6 in every seed, so disclosed-band supervision is a contributor, not the source, of the ensemble advantage.
4. Component reading on micro MRR: GBM, MF, and vote are each below the saved model on micro in every seed, although GBM and MF are above the model on macro13. The ensemble is above the model on micro in every seed. The micro advantage is therefore a combination effect concentrated in smaller units, not a uniform per-gene advantage. On groups, the ensemble loses to the model in c1_progeria and c4_mody and wins in the other four groups. Any merged claim must keep the mixed per-group form.
5. Gene-hp reading: GBM macro13 MRR falls by about one third without hp-gene edges, in every seed, and GBM without gene-hp no longer beats the model. The ensemble falls much less, micro MRR does not fall at all on seed mean, and ensemble without gene-hp beats the model in 10 of 13 units in every seed. So the ensemble claim survives the ablation and the GBM claim does not. Remaining provenance surface is Gene Ontology, Reactome, protein interaction, drug counts, supervision counts, and disease phenotype profiles, none of which this ablation touches.
6. Target-agnostic reading: generic gene popularity and annotation richness alone reach macro13 MRR well below the model and the consensus, with or without gene-hp. Most of the GBM gain therefore needs target-specific features. The target-agnostic arm is a sensitivity bound, not a deployable method for a named disease, because it returns the same ranking for every target.
7. Single-seed comparison: the original ensemble macro13 MRR sits inside the paired seed range but above the seed mean, and the original GBM macro13 MRR sits above every paired seed. MF and vote reproduce their original values closely, vote exactly. Quote seed means with seed sd, not the original single-seed values, wherever robustness wording is used.

## Limits and blockers

1. Five seeds estimate seed noise; they do not estimate unit sampling uncertainty. The 13 units and six groups are fixed, and group6 still gives one sixth of the weight to single-unit groups.
2. Hyperparameters remain the original fixed constants. Their predeclaration timing is still unverifiable from artifacts, as the recount noted. This rerun does not fix that.
3. Nested validation was not rerun, so the nested ensemble below GBM alone point from the second AGY review is not addressed here. This follow-up covers the final arm only.
4. No gene-hp ablation covers direct hp-gene edges only, with the limit stated in the design section. Provenance of the remaining background edges is unablated.
5. Eligibility and stripping were built with overlap against the withheld key, as in the frozen design. Correct wording remains target-label-free conditional on that curation, not fully test-blind and not deployable in the clinical sense.

## Timing and files

1. Beast compute, sum of shard totals: 3915.4 s across 4 parallel shards. Shard launcher lines: shard 0 exit=0 wall_sec=1149 units= mondo:0010196 mondo:0014157 mondo:0010785 mondo:0100165; shard 1 exit=0 wall_sec=912 units= mondo:0008310 mondo:0957576 mondo:0012192; shard 2 exit=0 wall_sec=885 units= mondo:0011913 mondo:0008199 mondo:0012522; shard 3 exit=0 wall_sec=991 units= mondo:0012853 mondo:0007669 mondo:0100164. Other Beast jobs were running at the same time, so wall times are contention-inflated and are not clean benchmarks. Per-unit and per-arm timings are in results.json and timing.json.
2. robust_method.py: paired multi-seed code run on Beast through stdin, exact frozen inputs only, self-test included.
3. run_shards.sh: 4-shard launcher with the exact unit split and seeds.
4. shard_0.jsonl to shard_3.jsonl and shard_0.log to shard_3.log, shard_0.timing to shard_3.timing: raw Beast outputs, one flushed JSON line per completed unit. pilot.json and pilot.log: one-unit one-seed zero-band pilot run before the shards.
5. make_report.py: local merge into results.json, timing.json, per_seed_per_unit.csv, aggregate_by_seed.csv, aggregate_seed_summary.csv, per_unit_seed_summary.csv, paired_deltas.csv, group_summary.csv, and this report.
6. Rerun: ./run_shards.sh then python3 make_report.py, from this folder. The shard step needs the Beast route in PROTOCOL_FROZEN.md.
