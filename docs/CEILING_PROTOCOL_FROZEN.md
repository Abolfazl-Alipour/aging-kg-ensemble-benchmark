# Corrected ceiling audit: frozen shared protocol

Date: 2026-12-16. Paper rev22 remains untouched. No submission, push, upload, posting, email, or external contact.

## Question
For 13 primary disease-held-out units, how much recoverable signal exists in the frozen reduced OptimusKG background graph plus training supervision, after correcting the old ceiling errors?

## Exact inputs
1. Beast route: `~/workspace/tools/home-ssh.sh beast <command>`. Verified HEAD `04bb3da`. Beast is not deeprig.
2. Regrade root: `/path/to/regrade` on Beast, symlink to `/path/to/regrade`.
3. Exact exports: `extract/persist/data_processed/m2/lodo_exports/<unit>_keep_disphe/` under regrade root.
4. Saved baselines: `outputs/baselines/<unit>_keep_disphe.npz` under regrade root.
5. Local consensus: `~/workspace/disease-held-out-benchmark/consensus-regrade/consensus_results.json`.
6. Primary units in order: mondo:0010196, mondo:0008310, mondo:0011913, mondo:0012853, mondo:0014157, mondo:0957576, mondo:0008199, mondo:0007669, mondo:0010785, mondo:0012192, mondo:0012522, mondo:0100164, mondo:0100165.
7. Export name replaces `:` with `__` and adds `_keep_disphe`.
8. `train1.txt` is the frozen reduced background graph export. `train2.txt` is training supervision retained for that unit. `valid.txt` and `test.txt` contain target withheld associations.
9. `strip_list.json` is the exact source for cluster mates, ancestors stripped, siblings or overlap-stripped diseases, disclosed band, split, and counts.
10. If an exact input cannot be recovered, stop that arm and report blocker. Do not substitute a similar graph, roster, or training-disease set.

## Locked grading
1. Direction: disease to gene only.
2. Candidate universe: export genes from saved baseline `export_genes`, identical to ensembl entities in exact export.
3. Known positives: target associations in train2 plus valid plus test. In primary exports train2 target rows should be zero. Remove non-target known positives from ranking. Retain each graded target.
4. Pessimistic ties for deployable and oracle rankings: rank = 1 + number of unfiltered non-target candidates with score greater than or equal to target score.
5. Metrics: mean reciprocal rank, filtered Hits at 10, filtered Hits at 100. Filtered means non-target known positives removed before ranking. These are not raw list precision.
6. Higher score always ranks first. Degree, PageRank, votes, and counting rank descending. Distance ranks ascending, nearest first.
7. Average-tie scoring only for indistinguishability ceiling. Also report pessimistic-tie version.
8. Report every primary disease separately before aggregation. Macro-average across 13 units. Six actual co-withholding groups must be recovered exactly from strip lists and rev22 grouping before use.
9. Known primary aggregates: model MRR 0.012229, Hits10 0.019993, Hits100 0.088397; consensus MRR 0.012066, Hits10 0.025059, Hits100 0.102006; degree MRR 0.003737; PageRank MRR 0.006650.

## Training-disease eligibility
1. Eligible training diseases are diseases with retained supervision rows in that unit `train2.txt`.
2. Exclude target, cluster mates, ancestors stripped, siblings or overlap-stripped diseases, and any disease whose supervision was removed for that unit.
3. Verify no eligible training disease appears in any exclusion list.
4. Oracle may use test labels only to select and weight eligible training diseases. Label every oracle result ORACLE. It bounds similarity-transfer methods only.
5. Deployable training-disease comparator must not use test labels for similarity, weights, training-disease selection, or tuning.

## Controls and random matching
1. Positive controls: planted synthetic disease copied from a real eligible training disease, and visible-disease control with supervision retained. If controls fail, stop interpretation and report instrument failure.
2. Negative controls: profile-matched random gene sets, same size as test set, matched on degree band and graph-distance profile. Repeat full oracle training-disease selection on every random set.
3. Target 1,000 random sets per primary disease. Minimum 200 only with timing evidence.
4. Report random mean, standard deviation, 95th percentile, and true-set percentile for MRR, Hits10, Hits100 where applicable.
5. Unit-test ranking direction, pessimistic ties, average ties, filtered Hits, training-disease exclusion, and matched-random oracle repetition with hand-checkable toy arithmetic.

## Indistinguishability profiles
1. Profiles must be leakage-safe and built without test labels.
2. Allowed features: background degree, supervision degree, distance to target, PageRank, phenotype-link counts, pathway and Gene Ontology membership summaries, neighbor-type counts, shared-neighbor counts with eligible training disease gene sets, and other exact graph features available without test labels.
3. Use fine bins. Report exact profile definition and binning.
4. Group identical profiles. Report class sizes, fraction of test genes in classes larger than 20, average-tie ceiling, pessimistic-tie ceiling.
5. This bounds models using those profiles only, not every conceivable function.

## Interpretation fixed before results
1. Low training-disease oracle and low indistinguishability ceiling near matched random: little usable signal in these inputs.
2. High ceilings and weak BioPathNet: signal exists and model or training failed to extract it.
3. High oracle but weak deployable transfer: signal accessible only with answer-guided training-disease selection.
4. Mixed per disease: report mixed. Do not force one global verdict.
5. No universal ceiling claim over all models or outside biological knowledge.

## Parallel ownership
1. Inputs child writes only `inputs/`.
2. Training-disease child writes only `code/donor/` (legacy path).
3. Indistinguishability child writes only `indistinguishability/`.
4. Controls child writes only `controls/`.
5. Strong-method child writes only `strong-method/`.
6. Recount child writes only `recount/`.
7. AGY child writes only `agy/`.
8. Kimi child writes only `kimi/`.
9. Coordinator alone writes `merged/` and final report.
10. Each child returns exact files, commands, row counts, blockers, and headline numbers. No shared-file edits.

## Output schema per unit
Each machine-readable per-unit result should include: unit, name, cluster, n_candidates, n_known, n_test, method, mrr, hits10, hits100, mean_rank where applicable, exclusions count, eligible training disease count where applicable, control or random summary where applicable, input paths, and notes.
