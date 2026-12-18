# Child 4 controls report: positive, matched-random, ranking tests

Date: 2026-12-16. Protocol: `../PROTOCOL_FROZEN.md`. Paper rev22 untouched. No submission, push, upload, posting, email, or external contact.

## Verdict

1. PASS: all 16 hand-checkable unit tests pass (`unit_tests_output.txt`).
2. PASS: planted synthetic control recovers exactly in 13 of 13 units (ORACLE MRR 1.00000, Hits@100 1.00000, top overlap-coefficient donor is the planted source in every unit).
3. PASS: visible-disease control recovers exactly in 13 of 13 units (self-score MRR 1.00000 and ORACLE including self MRR 1.00000).
4. PASS: donor exclusion verified in 13 of 13 units. Zero eligible donors appear in any exclusion list, the target is never an eligible donor, and train2 target rows are zero in every primary export.
5. PASS: grading instrument reproduces the protocol aggregates exactly. Degree macro MRR 0.003737163 (protocol 0.003737), PageRank macro MRR 0.006649765 (protocol 0.006650), degree Hits@10 0.007897419, Hits@100 0.057360321.
6. No instrument failure. No blockers. 1,000 matched-random sets per unit were run, the full target, not the 200 minimum.

## Exact ORACLE donor family used here

This child implemented the oracle; the donor child may use a different family. Every number below is for this stated family only, and every oracle result is labelled ORACLE. It bounds similarity-transfer methods of this family only.

1. Eligible donors: sources with retained ASSOCIATED_WITH rows in the unit `train2.txt`, minus target, cluster mates, ancestors stripped, and siblings or overlap-stripped diseases from `strip_list.json`. Disclosed-band diseases stay eligible because they were not stripped. Donor gene sets are restricted to export genes and deduplicated.
2. For a graded set S, donor similarities use S labels (the oracle step): oc = |D intersect S| / min(|D|, |S|), and cos = |D intersect S| / sqrt(|D| times |S|).
3. Donor order: similarity descending, intersection descending, donor size ascending, curie ascending.
4. Score(g) = sum over top-K donors of sim times 1[g in D], for K in {1, 3, 5, 10, 20, 50, 100, 200, all}. Higher score ranks first.
5. ORACLE-selected cell: the (sim, K) cell with maximal MRR on S. Ties: maximal Hits@100, then smallest K, then oc before cos. The full selection is repeated from scratch on every random set. All 18 fixed cells are reported separately in `per_unit_random_cell_summary.csv`.

## Grading and matching

1. Disease-to-gene only. Candidates are `export_genes` from the saved baseline npz. Non-target known positives are removed before ranking (filtered). Pessimistic ties: rank = 1 + number of unfiltered non-target candidates with score greater than or equal to the target score. Average-tie ranks are implemented and unit-tested; they are not used for oracle or random numbers here.
2. Matched-random sets: same size as the unit test set, sampled without replacement from candidates that are not known positives, matching test counts on strata of degree band by graph distance to the target. Degree band = min(24, floor(2 log2 degree_export)), half-log2 bands a factor sqrt(2) wide. Distance is undirected BFS distance from the target node in `train1.txt`, capped at 4, unreachable as its own group. No test gene is unreachable or beyond distance 4 in any unit.
3. Shortfall fallback, recorded per replicate: nearest degree band at the same distance, then nearest distance. Exact-stratum fraction is 1.0000 in 11 units, 0.9849 for mondo:0010196, and 0.9873 for mondo:0008310.
4. For a random set S the known-positive filter is valid union S, so the competitor count equals the true grading competitor count exactly. True percentile is the mid-rank percentile of the true value in the 1,000 random values. Exceedance p = (1 + random values at or above true) / 1001. The 95th percentile uses linear interpolation.
5. Seed 20261216, per-unit seed offset by unit order. Beast, 12 workers, wall 44.55 s for 13 units times 1,000 random sets plus controls. A coarse log2 degree-band sensitivity run is in `sensitivity_coarse_degree_band_summary.json`; conclusions are the same and random MRR means move by at most 0.0024.

## Per-unit ORACLE result versus matched random

| Unit | Disease | n_test | Donors | Excl. | ORACLE cell | True MRR | Random MRR mean | Random MRR sd | Random MRR p95 | True MRR pct | True Hits@10 | Random Hits@10 mean/p95/pct | True Hits@100 | Random Hits@100 mean/p95/pct |
|---|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---|---:|---|
| mondo:0010196 | Werner syndrome | 730 | 616 | 70 | cos:10 | 0.03332 | 0.00869 | 0.00228 | 0.01253 | 100.0 | 0.0342 | 0.0145/0.0219/100.0 | 0.1041 | 0.0398/0.0658/100.0 |
| mondo:0008310 | Hutchinson-Gilford progeria syndrome | 394 | 624 | 62 | oc:50 | 0.01927 | 0.02195 | 0.00419 | 0.02937 | 28.4 | 0.0330 | 0.0308/0.0406/64.8 | 0.1015 | 0.0885/0.1142/79.2 |
| mondo:0011913 | Alzheimer disease 3 | 68 | 579 | 98 | oc:20 | 0.13053 | 0.02839 | 0.01232 | 0.04963 | 100.0 | 0.1912 | 0.0383/0.0735/100.0 | 0.3382 | 0.1003/0.1618/100.0 |
| mondo:0012853 | Fontaine progeroid syndrome | 201 | 625 | 61 | oc:50 | 0.04735 | 0.01542 | 0.00575 | 0.02550 | 100.0 | 0.0746 | 0.0232/0.0398/100.0 | 0.1443 | 0.0498/0.0799/100.0 |
| mondo:0014157 | mandibular hypoplasia-deafness-progeroid syndrome | 52 | 633 | 71 | oc:3 | 0.07824 | 0.02721 | 0.01459 | 0.05337 | 99.7 | 0.0769 | 0.0381/0.0769/95.9 | 0.0769 | 0.0686/0.1154/63.1 |
| mondo:0957576 | parkinson disease 25 autosomal recessive | 127 | 547 | 122 | oc:5 | 0.07879 | 0.01180 | 0.00660 | 0.02395 | 100.0 | 0.0787 | 0.0160/0.0315/100.0 | 0.0787 | 0.0241/0.0472/100.0 |
| mondo:0008199 | late-onset Parkinson disease | 57 | 548 | 121 | oc:10 | 0.10612 | 0.02619 | 0.01376 | 0.05364 | 100.0 | 0.3158 | 0.0380/0.0702/100.0 | 0.4912 | 0.0886/0.1579/100.0 |
| mondo:0007669 | renal cysts and diabetes syndrome | 258 | 636 | 47 | oc:20 | 0.03292 | 0.00955 | 0.00424 | 0.01726 | 100.0 | 0.0698 | 0.0131/0.0233/100.0 | 0.1473 | 0.0209/0.0388/100.0 |
| mondo:0010785 | maternally-inherited diabetes and deafness | 96 | 626 | 78 | cos:10 | 0.07079 | 0.01658 | 0.00818 | 0.03191 | 100.0 | 0.0938 | 0.0219/0.0417/100.0 | 0.2500 | 0.0393/0.0734/100.0 |
| mondo:0012192 | permanent neonatal diabetes mellitus-pancreatic and cerebellar agenesis | 281 | 626 | 64 | cos:20 | 0.03207 | 0.01549 | 0.00478 | 0.02409 | 99.8 | 0.0498 | 0.0221/0.0356/99.9 | 0.1459 | 0.0443/0.0747/100.0 |
| mondo:0012522 | diabetes mellitus transient neonatal 3 | 251 | 637 | 53 | cos:50 | 0.01531 | 0.00924 | 0.00408 | 0.01667 | 92.4 | 0.0159 | 0.0131/0.0239/69.8 | 0.0518 | 0.0210/0.0398/99.7 |
| mondo:0100164 | permanent neonatal diabetes mellitus | 459 | 637 | 53 | oc:10 | 0.04668 | 0.00668 | 0.00272 | 0.01158 | 100.0 | 0.0501 | 0.0104/0.0174/100.0 | 0.0501 | 0.0147/0.0261/100.0 |
| mondo:0100165 | permanent neonatal diabetes mellitus 1 | 329 | 637 | 53 | oc:20 | 0.01092 | 0.00717 | 0.00321 | 0.01306 | 87.7 | 0.0243 | 0.0111/0.0182/99.3 | 0.0578 | 0.0146/0.0243/100.0 |

Macro-average over 13 units: true ORACLE-selected MRR 0.05402, Hits@10 0.0852, Hits@100 0.1568. Matched-random ORACLE-selected mean of unit means: MRR 0.01572, Hits@10 0.0224, Hits@100 0.0473. Mean of unit random 95th percentiles: MRR 0.02789, Hits@10 0.0396, Hits@100 0.0784. Protocol reference macros: model MRR 0.012229, consensus MRR 0.012066.

Reading, bounded to this oracle family: the result is mixed per disease, as the frozen interpretation requires reporting. Ten units sit at or above the 99.7th percentile of their matched-random MRR distribution. mondo:0008310 sits at the 28.4th percentile, below its random mean. mondo:0012522 sits at the 92.4th percentile and mondo:0100165 at the 87.7th percentile. The random ORACLE mean itself is well above zero because answer-guided donor selection overfits random sets too; that is why the full selection is repeated on every random set.

Fixed-cell check, macro MRR true versus random mean, so the result does not rest only on selecting the best cell:

| Cell | True macro MRR | Random mean macro MRR | Units true pct >= 95 |
|---|---:|---:|---:|
| oc:1 | 0.01098 | 0.00404 | 5/13 |
| oc:3 | 0.02499 | 0.00722 | 7/13 |
| oc:5 | 0.03303 | 0.00855 | 8/13 |
| oc:10 | 0.03318 | 0.00962 | 5/13 |
| oc:20 | 0.03790 | 0.00993 | 9/13 |
| oc:50 | 0.03616 | 0.00940 | 9/13 |
| oc:100 | 0.02981 | 0.00802 | 10/13 |
| oc:200 | 0.02018 | 0.00578 | 6/13 |
| oc:all | 0.01574 | 0.00451 | 5/13 |
| cos:1 | 0.00742 | 0.00243 | 10/13 |
| cos:3 | 0.01534 | 0.00446 | 11/13 |
| cos:5 | 0.02336 | 0.00544 | 11/13 |
| cos:10 | 0.03755 | 0.00672 | 12/13 |
| cos:20 | 0.03849 | 0.00736 | 13/13 |
| cos:50 | 0.03138 | 0.00698 | 11/13 |
| cos:100 | 0.02322 | 0.00587 | 11/13 |
| cos:200 | 0.01622 | 0.00424 | 6/13 |
| cos:all | 0.01363 | 0.00368 | 4/13 |

## Positive controls

Planted donor rule: eligible donor with export size closest to n_test, ties by curie; synthetic set is an exact copy and the source stays eligible. Visible disease rule: eligible donor with export size closest to 100, ties by curie; the same disease, mondo:0008133 with 100 export genes, is selected in every unit, so the 13 visible rows are not 13 independent diseases. The excluding-self column is a diagnostic only, not a pass gate.

| Unit | Planted source | Planted n | Overlap valid/test | Planted ORACLE MRR | Visible disease | Visible self MRR | Visible ORACLE incl. self MRR | Visible ORACLE excl. self MRR (diagnostic) | Pass |
|---|---|---:|---|---:|---|---:|---:|---:|---|
| mondo:0010196 | mondo:0015150 | 741 | 11/66 | 1.00000 | mondo:0008133 | 1.00000 | 1.00000 | 0.3265 | PASS |
| mondo:0008310 | mondo:0018945 | 392 | 10/59 | 1.00000 | mondo:0008133 | 1.00000 | 1.00000 | 0.3268 | PASS |
| mondo:0011913 | efo:0007796 | 68 | 0/1 | 1.00000 | mondo:0008133 | 1.00000 | 1.00000 | 0.3376 | PASS |
| mondo:0012853 | mondo:0008692 | 203 | 0/7 | 1.00000 | mondo:0008133 | 1.00000 | 1.00000 | 0.3263 | PASS |
| mondo:0014157 | mondo:0007105 | 52 | 0/0 | 1.00000 | mondo:0008133 | 1.00000 | 1.00000 | 0.3263 | PASS |
| mondo:0957576 | mondo:0044720 | 126 | 7/30 | 1.00000 | mondo:0008133 | 1.00000 | 1.00000 | 0.3322 | PASS |
| mondo:0008199 | mondo:0007104 | 57 | 3/4 | 1.00000 | mondo:0008133 | 1.00000 | 1.00000 | 0.3410 | PASS |
| mondo:0007669 | mondo:0011638 | 259 | 3/8 | 1.00000 | mondo:0008133 | 1.00000 | 1.00000 | 0.3263 | PASS |
| mondo:0010785 | mondo:0010079 | 96 | 6/11 | 1.00000 | mondo:0008133 | 1.00000 | 1.00000 | 0.3376 | PASS |
| mondo:0012192 | mondo:0010747 | 284 | 0/11 | 1.00000 | mondo:0008133 | 1.00000 | 1.00000 | 0.3278 | PASS |
| mondo:0012522 | mondo:0010100 | 252 | 2/6 | 1.00000 | mondo:0008133 | 1.00000 | 1.00000 | 0.3263 | PASS |
| mondo:0100164 | mondo:0008310 | 468 | 7/22 | 1.00000 | mondo:0008133 | 1.00000 | 1.00000 | 0.3264 | PASS |
| mondo:0100165 | mondo:0017998 | 329 | 3/11 | 1.00000 | mondo:0008133 | 1.00000 | 1.00000 | 0.3264 | PASS |

## Matching diagnostics

| Unit | Exact stratum fraction | Test degree mean | Random degree mean | Test distance-2 fraction | Random distance-2 fraction | Random loop s | ms per replicate |
|---|---:|---:|---:|---:|---:|---:|---:|
| mondo:0010196 | 0.9849 | 273.0 | 268.5 | 0.838 | 0.838 | 27.2 | 27.2 |
| mondo:0008310 | 0.9873 | 315.5 | 312.6 | 0.640 | 0.640 | 28.3 | 28.3 |
| mondo:0011913 | 1.0000 | 301.9 | 298.4 | 0.647 | 0.647 | 19.1 | 19.1 |
| mondo:0012853 | 1.0000 | 336.9 | 326.7 | 0.910 | 0.910 | 24.6 | 24.6 |
| mondo:0014157 | 1.0000 | 204.3 | 202.1 | 0.942 | 0.942 | 23.0 | 23.0 |
| mondo:0957576 | 1.0000 | 146.0 | 145.4 | 0.417 | 0.417 | 23.7 | 23.7 |
| mondo:0008199 | 1.0000 | 236.1 | 236.2 | 0.737 | 0.737 | 20.1 | 20.1 |
| mondo:0007669 | 1.0000 | 187.7 | 186.8 | 0.907 | 0.907 | 26.7 | 26.7 |
| mondo:0010785 | 1.0000 | 213.2 | 212.5 | 0.771 | 0.771 | 22.8 | 22.8 |
| mondo:0012192 | 1.0000 | 282.3 | 278.7 | 0.786 | 0.786 | 25.8 | 25.8 |
| mondo:0012522 | 1.0000 | 153.4 | 154.8 | 0.450 | 0.450 | 26.1 | 26.1 |
| mondo:0100164 | 1.0000 | 134.0 | 133.8 | 0.479 | 0.479 | 26.3 | 26.3 |
| mondo:0100165 | 1.0000 | 135.9 | 135.0 | 0.492 | 0.492 | 10.8 | 10.8 |

## Unit tests

16 tests in `test_controls.py`, output in `unit_tests_output.txt`: ranking direction for higher-score-first and distance-ascending, pessimistic ties, average ties, filtered Hits@10 boundary, donor exclusion from every strip list with disclosed band retained, donor order tie-breaks, matched-random oracle repetition with different top donors per set, exact-strata sampling, nearest-band fallback, planted-copy recovery, visible self-score recovery, degree band and distance group values, and random-summary arithmetic. All expected values are hand-computed in the test comments.

## Caveats

1. The oracle family here is this child's stated definition. If the donor child uses a different family, compare against the fixed cells in `per_unit_random_cell_summary.csv` before merging numbers.
2. The oc similarity rewards small donors fully inside the graded set. Selected cells with small K can have high MRR from a few rank-1 genes and low Hits@100, for example mondo:0014157 oc:3 and mondo:0957576 oc:5. The cos cells and larger K cells are the smoother transfer reading.
3. Planted sets overlap the unit valid and test sets by the counts in the positive-control table. The known filter for planted and visible sets is valid union graded set.
4. This bounds similarity transfer from eligible train2 donors in this family. It is not a universal ceiling over all models or outside biological knowledge.

## Files and commands

1. `controls_audit.py`: core grading, oracle family, matching, controls, and runner.
2. `test_controls.py` and `unit_tests_output.txt`: 16 unit tests, all passing.
3. `controls_results.json`: full results with all 13,000 selected replicates and all per-cell replicate triples.
4. `controls_summary.json`: same results without replicate arrays.
5. `per_unit_summary.csv`: 13 rows, one per primary unit.
6. `per_unit_random_cell_summary.csv`: 247 rows, 13 units times 18 fixed cells plus ORACLE_SELECTED.
7. `oracle_selected_replicates.csv`: 13,000 rows, one per random set, with the reconstructed selected cell checked against stored MRR.
8. `sensitivity_coarse_degree_band_summary.json`: coarse log2 band sensitivity summaries.
9. `run_timing.log`: Beast wall time for the primary run.
10. `make_tables.py`: builds the CSVs, summary JSON, and this report from `controls_results.json`.

Primary run command, executed on Beast through the home SSH helper with the script on stdin, output redirected into this folder:

```
~/workspace/tools/home-ssh.sh beast 'python3 - --root /path/to/regrade --n-random 1000 --workers 12 --seed 20261216 --output -' < controls_audit.py > controls_results.json
python3 -m unittest test_controls -v
python3 make_tables.py
```
