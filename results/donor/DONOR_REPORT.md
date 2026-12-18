# Donor-transfer ORACLE ceiling and deployable comparator

Date: 2026-12-16. Protocol: `../PROTOCOL_FROZEN.md`, followed exactly. Paper rev22 untouched. No submission, push, upload, posting, email, or external contact.

## Method in one paragraph

Score family: `s(g) = sum_d w_d * I[g in G_d] / sqrt(|G_d|)`, `w_d >= 0`, where `G_d` is an eligible donor's `train2.txt` gene set restricted to the saved export-gene candidate universe. Eligible donors are `train2` sources excluding the target, cluster mates, ancestors stripped, and siblings or overlap-stripped diseases from `strip_list.json` (disclosed-band diseases were not stripped, so they stay eligible). The ORACLE arm greedily adds donors (increments 0.125 to 4; re-selection allowed) to maximize test MRR, up to 100 selections or until no donor improves MRR by more than 1e-7, then refines selected weights by coordinate ascent on test MRR (up to 10 passes, stopping when a pass changes nothing). Test labels are used only to select and weight eligible donors. Greedy plus refinement is a lower bound on the best score in this family, not a proven optimum, and it bounds similarity-transfer methods only. A sensitivity arm repeats the same procedure with Hits10 as the primary objective (MRR tie-break). The deployable comparator sets `w_d = |P_target cap P_d| / sqrt(|P_target| |P_d|)` from `train1.txt` PHENOTYPE_PRESENT sets, with no test labels, no top-k, and no tuning. Grading is disease to gene, filtered known positives (valid plus test, graded gene retained), pessimistic ties.

## Macro results (13 primary units)

| Method | MRR | Hits10 | Hits100 | Mean rank |
|---|---:|---:|---:|---:|
| Degree (reproduced from saved vector) | 0.003737 | 0.007897 | 0.057360 | 4210.1 |
| PageRank/PPR (reproduced from saved vector) | 0.006650 | 0.014109 | 0.078269 | 3483.4 |
| Consensus (reproduced from saved vectors) | 0.012066 | 0.025059 | 0.102006 | 3552.9 |
| Model (reference, consensus file) | 0.012229 | 0.019993 | 0.088397 | 3753.8 |
| Deployable phenotype-cosine donor votes | 0.010931 | 0.018444 | 0.071105 | 6144.7 |
| All eligible donors, w=1 (descriptive) | 0.009028 | 0.012813 | 0.058680 | 5107.8 |
| ORACLE greedy, MRR objective | 0.136172 | 0.137718 | 0.175404 | 9088.1 |
| ORACLE greedy + weight refinement, MRR objective | 0.141778 | 0.146510 | 0.195441 | 9068.4 |
| ORACLE greedy, Hits10 objective (sensitivity) | 0.110026 | 0.178037 | 0.197117 | 9110.2 |
| ORACLE greedy + refinement, Hits10 objective (sensitivity) | 0.124799 | 0.182624 | 0.204297 | 9104.5 |

ORACLE refined MRR 0.141778 is 11.59 times the model MRR 0.012229 and 11.75 times the consensus MRR 0.012066. Deployable phenotype-cosine MRR 0.010931 is 0.89 times the model and 0.91 times the consensus. Hits values in the MRR-objective rows come from the MRR-chosen ranking; Hits10-objective rows are the sensitivity arm.

Two cautions on reading the macro numbers. First, the ORACLE pinpoints a subset of test genes: macro Hits100 is only 0.1954 and macro mean rank is 9068, because test genes outside every selected donor score 0 and tie with the full blocker mass. Second, the deployable macro is concentrated: median per-unit deployable MRR is 0.001649, the top 3 units supply 84% of the summed MRR, and deployable beats the model in 3 of 13 units. The ORACLE beats the model in all 13 units, which is expected for an answer-guided search and is not by itself evidence of deployable signal; the matched-random controls arm decides how much of the ORACLE level the same search reaches without real test-set structure.

## Saved-vector reproduction check

Degree, PageRank, and consensus (equal average of average-rank percentiles) were recomputed from the saved `export_genes` vectors before any donor interpretation. Macro MRR: degree 0.003737, PageRank 0.006650, consensus 0.012066. Largest absolute per-unit difference against `consensus_results.json` across MRR, Hits10, Hits100, and mean rank: 0.000e+00.

## Per-unit results

| Unit | Name | n_test | Eligible donors | Model MRR | Consensus MRR | Deployable MRR / H10 / H100 | ORACLE refined MRR / H10 / H100 | ORACLE selections / distinct |
|---|---|---:|---:|---:|---:|---|---|---|
| mondo:0010196 | Werner syndrome | 730 | 616 | 0.009061 | 0.015984 | 0.001216 / 0.0000 / 0.0205 | 0.102160 / 0.1082 / 0.1425 | 35 / 35 |
| mondo:0008310 | Hutchinson-Gilford progeria syndrome | 394 | 624 | 0.017665 | 0.020006 | 0.001282 / 0.0000 / 0.0178 | 0.048835 / 0.0508 / 0.0939 | 10 / 10 |
| mondo:0011913 | Alzheimer disease 3 | 68 | 579 | 0.022284 | 0.023988 | 0.059393 / 0.1029 / 0.2647 | 0.356638 / 0.3676 / 0.4559 | 32 / 29 |
| mondo:0012853 | Fontaine progeroid syndrome | 201 | 625 | 0.008988 | 0.021335 | 0.003408 / 0.0100 / 0.0348 | 0.104045 / 0.1095 / 0.1493 | 28 / 27 |
| mondo:0014157 | mandibular hypoplasia-deafness-progeroid syndrome | 52 | 633 | 0.003564 | 0.012130 | 0.001192 / 0.0000 / 0.0000 | 0.155942 / 0.1538 / 0.1923 | 13 / 13 |
| mondo:0957576 | parkinson disease 25 autosomal recessive | 127 | 547 | 0.002432 | 0.003014 | 0.028938 / 0.0551 / 0.2205 | 0.235139 / 0.2441 / 0.2992 | 18 / 17 |
| mondo:0008199 | late-onset Parkinson disease | 57 | 548 | 0.030207 | 0.016802 | 0.031565 / 0.0526 / 0.2632 | 0.354593 / 0.3684 / 0.4737 | 10 / 10 |
| mondo:0007669 | renal cysts and diabetes syndrome | 258 | 636 | 0.015922 | 0.007490 | 0.006361 / 0.0078 / 0.0233 | 0.094284 / 0.1047 / 0.1279 | 22 / 22 |
| mondo:0010785 | maternally-inherited diabetes and deafness | 96 | 626 | 0.004327 | 0.014835 | 0.001080 / 0.0000 / 0.0104 | 0.149283 / 0.1458 / 0.2604 | 11 / 11 |
| mondo:0012192 | permanent neonatal diabetes mellitus-pancreatic and cerebellar agenesis | 281 | 626 | 0.006099 | 0.006713 | 0.001123 / 0.0000 / 0.0142 | 0.082311 / 0.0819 / 0.1281 | 13 / 13 |
| mondo:0012522 | diabetes mellitus transient neonatal 3 | 251 | 637 | 0.005087 | 0.009045 | 0.001649 / 0.0040 / 0.0080 | 0.055954 / 0.0598 / 0.0797 | 18 / 18 |
| mondo:0100164 | permanent neonatal diabetes mellitus | 459 | 637 | 0.029056 | 0.003924 | 0.003698 / 0.0044 / 0.0349 | 0.060065 / 0.0675 / 0.0741 | 15 / 15 |
| mondo:0100165 | permanent neonatal diabetes mellitus 1 | 329 | 637 | 0.004289 | 0.001596 | 0.001203 / 0.0030 / 0.0122 | 0.043859 / 0.0426 / 0.0638 | 17 / 17 |

## How many donors does the ORACLE need?

| Unit | Greedy selections | Distinct donors (refined, w>0) | Selections to 50% of greedy MRR gain | to 90% | to 95% | Stop reason |
|---|---:|---:|---:|---:|---:|---|
| mondo:0010196 | 35 | 35 | 7 (7 distinct) | 22 (22 distinct) | 25 (25 distinct) | no_improving_donor |
| mondo:0008310 | 10 | 10 | 6 (6 distinct) | 9 (9 distinct) | 10 (10 distinct) | no_improving_donor |
| mondo:0011913 | 32 | 29 | 9 (9 distinct) | 17 (17 distinct) | 19 (19 distinct) | no_improving_donor |
| mondo:0012853 | 28 | 27 | 9 (9 distinct) | 16 (16 distinct) | 22 (22 distinct) | no_improving_donor |
| mondo:0014157 | 13 | 13 | 2 (2 distinct) | 10 (10 distinct) | 10 (10 distinct) | no_improving_donor |
| mondo:0957576 | 18 | 17 | 4 (4 distinct) | 11 (11 distinct) | 15 (15 distinct) | no_improving_donor |
| mondo:0008199 | 10 | 10 | 4 (4 distinct) | 8 (8 distinct) | 9 (9 distinct) | no_improving_donor |
| mondo:0007669 | 22 | 22 | 8 (8 distinct) | 15 (15 distinct) | 17 (17 distinct) | no_improving_donor |
| mondo:0010785 | 11 | 11 | 2 (2 distinct) | 8 (8 distinct) | 9 (9 distinct) | no_improving_donor |
| mondo:0012192 | 13 | 13 | 5 (5 distinct) | 9 (9 distinct) | 10 (10 distinct) | no_improving_donor |
| mondo:0012522 | 18 | 18 | 7 (7 distinct) | 14 (14 distinct) | 15 (15 distinct) | no_improving_donor |
| mondo:0100164 | 15 | 15 | 2 (2 distinct) | 8 (8 distinct) | 10 (10 distinct) | no_improving_donor |
| mondo:0100165 | 17 | 17 | 7 (7 distinct) | 13 (13 distinct) | 16 (16 distinct) | no_improving_donor |

Full gain curves are in `donor_gain_curves.csv`; selection order, increments, and final weights are in `donor_results.json` and `donor_selections.csv`.

## Eligibility and coverage checks

| Unit | Candidates | Known | Exclusions listed | Excluded sources found in train2 | Eligible in disclosed band | Test genes in any eligible donor | Test genes in selected ORACLE donors |
|---|---:|---:|---:|---:|---:|---:|---:|
| mondo:0010196 | 16954 | 856 | 70 | 0 | 63 | 0.811 | 0.464 |
| mondo:0008310 | 16954 | 467 | 62 | 0 | 30 | 0.825 | 0.419 |
| mondo:0011913 | 16951 | 75 | 98 | 0 | 23 | 0.912 | 0.853 |
| mondo:0012853 | 16954 | 230 | 61 | 0 | 16 | 0.836 | 0.448 |
| mondo:0014157 | 17062 | 60 | 71 | 0 | 0 | 0.846 | 0.577 |
| mondo:0957576 | 17045 | 151 | 122 | 0 | 43 | 0.819 | 0.441 |
| mondo:0008199 | 16953 | 66 | 121 | 0 | 0 | 0.895 | 0.561 |
| mondo:0007669 | 17067 | 307 | 47 | 0 | 22 | 0.876 | 0.391 |
| mondo:0010785 | 16977 | 110 | 78 | 0 | 16 | 0.854 | 0.562 |
| mondo:0012192 | 16955 | 334 | 64 | 0 | 21 | 0.776 | 0.416 |
| mondo:0012522 | 17063 | 300 | 53 | 0 | 17 | 0.685 | 0.398 |
| mondo:0100164 | 17063 | 529 | 53 | 0 | 13 | 0.691 | 0.253 |
| mondo:0100165 | 17063 | 379 | 53 | 0 | 13 | 0.687 | 0.389 |

## Timing

| Unit | Deployable s | ORACLE greedy MRR s | Refine MRR s | Hits10 arm s | Unit total s |
|---|---:|---:|---:|---:|---:|
| mondo:0010196 | 0.005 | 16.358 | 1.983 | 8.827 | 27.321 |
| mondo:0008310 | 0.006 | 4.537 | 0.61 | 12.907 | 18.172 |
| mondo:0011913 | 0.005 | 9.877 | 1.052 | 9.334 | 20.361 |
| mondo:0012853 | 0.005 | 9.352 | 0.846 | 9.85 | 20.171 |
| mondo:0014157 | 0.004 | 3.81 | 0.459 | 3.781 | 8.205 |
| mondo:0957576 | 0.006 | 5.232 | 0.449 | 4.588 | 10.415 |
| mondo:0008199 | 0.005 | 2.83 | 0.366 | 8.842 | 12.142 |
| mondo:0007669 | 0.006 | 8.133 | 0.82 | 9.271 | 18.383 |
| mondo:0010785 | 0.005 | 3.363 | 0.274 | 11.351 | 15.129 |
| mondo:0012192 | 0.006 | 5.094 | 0.793 | 9.865 | 15.889 |
| mondo:0012522 | 0.005 | 6.274 | 1.651 | 8.715 | 16.808 |
| mondo:0100164 | 0.005 | 5.614 | 0.495 | 12.441 | 18.739 |
| mondo:0100165 | 0.005 | 6.124 | 0.295 | 6.823 | 13.455 |

Total compute time in `donor_audit.py`: 215.217 s. Input streaming time and SHA-256 hashes are in `cache/fetch_manifest.json`.

## Limits

1. The ORACLE number is a greedy lower bound inside one stated nonnegative donor-vote family with 1/sqrt(|G_d|) normalization. A different normalization, negative weights, or exact optimization could score higher. It is not a universal ceiling over all models.
2. The deployable comparator is one fixed phenotype-cosine rule. Its weakness or strength does not bound other deployable transfer rules.
3. Greedy selection is path dependent: the increment grid and tie-breaks change which donors are picked and the endpoint. The reported endpoint is the result of the stated grid {0.125, 0.25, 0.5, 1, 2, 4} with MRR, then Hits100, then Hits10, then smaller increment as tie-breaks.
4. Whether the ORACLE level is above what the same procedure achieves on profile-matched random gene sets is the controls child's arm; this report does not claim that comparison.

## Files

1. `fetch_inputs.py`: streams exact Beast inputs into `cache/` (read-only on Beast, nothing written there).
2. `donor_audit.py`: grading, toy tests, deployable comparator, ORACLE greedy and refinement, Hits10 sensitivity.
3. `donor_results.json`: full per-unit results, gain curves, donor selections and weights, refinement logs, timing.
4. `donor_per_unit.csv`: protocol-schema per-unit, per-method rows.
5. `donor_gain_curves.csv`, `donor_selections.csv`: flat gain curves and donor selections.
6. `cache/fetch_manifest.json`: Beast HEAD, remote commands, byte counts, SHA-256 for every streamed input.
7. `make_report.py`: builds this report from `donor_results.json`.
