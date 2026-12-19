# Results index: every paper claim mapped to code, inputs, outputs

Verification command for all headline rows: `python3 scripts/verify_headline.py`.

| Paper item | Claim | Code | Inputs | Outputs |
|---|---|---|---|---|
| Abstract, Table 1, Fig 1C, Fig 4B | BioPathNet macro13 MRR 0.012229, Hits@10 0.019993, Hits@100 0.088397 | `code/regrade/` | `artifacts/score_vectors/` (61 runs) | `results/regrade/summary.json`, `per_run_metrics.json` |
| Abstract, Table 1, Fig 1C, Fig 4B | Consensus macro13 MRR 0.012066, Hits@10 0.025059, Hits@100 0.102006 | `code/consensus/recompute_consensus.py` | `artifacts/baselines/` (35 units) | `results/consensus/consensus_results.json` |
| Abstract, Table 1, Fig 1C, Fig 3E, Fig 4B | Ensemble macro13 MRR 0.022720 +/- 0.001873, micro 0.014626, group6 0.027989 | `code/ensemble/robust_method.py` | exact exports (rebuild, see REPRODUCTION.md) | `results/ensemble/per_seed_per_unit.csv`, `aggregate_seed_summary.csv`, `results.json` |
| Results, Fig 4C | Ensemble wins 9 of 13 units, 4 of 6 groups; loses progeria and maturity-onset diabetes | `code/ensemble/make_report.py` | `results/ensemble/per_seed_per_unit.csv` | `results/ensemble/group_summary.csv`, `REPORT.md` |
| Fig 3F | Ablations: no-band 0.021519, no phenotype-gene edges 0.021238, popularity-only 0.006842 | `code/ensemble/robust_method.py` | exact exports | `results/ensemble/aggregate_seed_summary.csv` |
| Results, Appendix B | Answer-guided training-disease oracle 0.141778 vs rich random 0.098785; 9 of 13 units at/above 95th percentile | `code/donor/donor_audit.py`, `code/controls/controls_audit.py` | exact exports, training-disease cache definitions | `results/ceiling/final_summary.json`, `final_per_unit.csv`, `results/donor/`, `results/controls/` |
| Appendix A | Input and leakage checks: no direct target background edge, training-disease overlap zero | `code/inputs/audit_inputs.py` | exact exports | `results/inputs/INPUTS_REPORT.md` and CSVs |
| Appendix C, Table | Profile ladder: fine 0.998442, moderate 0.962585, core 0.511504, coarse 0.114406, coarsest 0.003414 | `code/profile/run_indistinguishability.py` | exact exports | `results/profile/summary.json`, `arms_per_unit.csv` |
| Appendix D | Pathway diagnostic: Reactome sharing above degree-matched random in 12 of 13 units | `code/controls/controls_audit.py` | exact exports | `results/controls/REPORT.md` |
| Abstract, Fig 1D, Appendix E | Published-split reanalysis: leakage 4 of 5 areas; cardiovascular similarity MRR 0.3849 vs 0.2300; adrenal 0.8288 vs 0.8300; anemia 0.4580 vs 0.2192; cell proliferation 0.6100 vs 0.4618; mental health 0.3610 vs 0.1344 | `code/biopathnet_reanalysis/02_run_nulls.py`, `05_e1_e2_multiseed_and_topk.py` | PrimeKG/TxGNN splits via `scripts/download_sources.py` | `results/biopathnet_reanalysis/step1_leakage_audit.json`, `step2_null_scores.json` |
| Supplementary Table S1 | Per-unit MRR/Hits for model, consensus, degree, PageRank | `code/regrade/`, `code/consensus/` | score and baseline vectors | `results/ceiling/final_per_unit.csv`, `results/regrade/per_run_metrics.json` |
| Supplementary Table S2 | 30 withheld cluster members, 29 evaluated | benchmark construction | Mondo IDs | `results/inputs/inputs_groups.csv` |
| Methods | Multi-epoch: epoch 1 best (0.0195), epochs 2 to 4 lower; second pass mixed | `code/training/` | checkpoints (release archive) | `results/regrade/REGRADE_REPORT.md` |

## Rev71: unpruned primary ensemble and frozen secondary ensemble

Full report: `results/rev71/REPORT.md`. Code: `code/ensemble/rev71_run_unit.py`, `code/ensemble/rev71_aggregate.py`, and the `prune_excluded` flag in `code/ensemble/robust_method.py` (default True is the published construction). Outputs: `results/rev71/rev71_results.json`, per-seed and per-unit CSVs, `units/*.json`.

1. Unpruned ensemble (13 primary units, full 1,431,945-edge background graph in feature construction, five seeds): macro13 MRR 0.022261 +/- 0.002223, micro 0.015024 +/- 0.000591, group6 0.027564 +/- 0.003972, macro Hits@10 0.039608, Hits@100 0.150138, mean rank 3860.6. Published pruned ensemble: macro13 0.022720 +/- 0.001873, micro 0.014626, group6 0.027989. Paired by seed, unpruned minus pruned macro MRR is -0.000459 +/- 0.001929. Unpruned wins 9 of 13 units and 4 of 6 groups against BioPathNet (0.012229), and 8 of 13 units against consensus (0.012066). The realized pruning effect was narrow: excluded diseases have no direct gene edges in the background graph, so only phenotype IDF counts changed for every unit, plus two Gene Ontology ancestor terms and 93 gene-degree subtractions for the three c1_progeria units.
2. Frozen ensemble (16 secondary units, published construction unchanged): macro MRR 0.022665 +/- 0.001548, micro 0.009294 +/- 0.001033, group 0.017951 +/- 0.001223, macro Hits@10 0.053372, Hits@100 0.185730, mean rank 2947.2. BioPathNet secondary macro 0.015980, micro 0.015961, group 0.022797; consensus macro 0.012872, micro 0.010739, group 0.013236. Ensemble wins 10 of 16 units against each comparator on seed-mean MRR; micro and group favor BioPathNet, driven by small-test-set units in the macro average and by mondo:0018911 in micro/group.
3. Cluster overlap: all 16 secondary units sit in co-withholding clusters that also contain primary units (see `results/rev71/cluster_overlap.csv`), so the cluster-disjoint secondary subset is empty.

## Known limits, stated plainly

1. Quick verification recomputes aggregates from released per-unit/per-seed files and validates score vectors. It does not retrain BioPathNet.
2. Score-level regrading needs test labels, which are OptimusKG-derived and therefore rebuilt from source, not bundled.
3. End-to-end retraining needs the source download, export rebuild, and checkpoint archive. See `REPRODUCTION.md`.

## Seen-disease completion and retrospective temporal check

These address the real-life argument that new connections are usually added to diseases already in the graph.

1. Completion hid part of the Parkinson and Alzheimer profiles while leaving the rest in training. Model MRR exceeded a supervision counting rule (Parkinson 0.01887 vs 0.01484; Alzheimer 0.01061 vs 0.00975), but top-10 recovery tied exactly: 10 of 339 Parkinson and 10 of 621 Alzheimer associations. Filtering differed between arms, so this is not a common-protocol comparison and does not estimate the effect of split design alone. No matched random-edge split was run.
2. Temporal check: post-2020 associations absent from model training/validation supervision gave Hits@10 0 of 29 in Parkinson and 2 of 239 in Alzheimer. Counting recovered none of its larger, noncomparable post-2020 sets. The background graph included post-2020 information, so this check is descriptive only and leaks modern knowledge in the model's favor.
3. Artifacts: `results/temporal_completion/temporal_results.json` (per-gene ranks for model and counting null, intersection definitions, candidate counts), completion reports, and `code/temporal_completion/` export/baseline code. Exact temporal input construction code was not recovered as a standalone script; the JSON records source score files and definitions, and that gap is stated rather than hidden.

## Clean common-protocol completion and temporal test

Full report: `results/temporal_completion_clean/REPORT.md`. Protocol, code, per-gene ranks, scores, results, and manifest are included. Completion export edge lists are not redistributed (OptimusKG-derived); rebuild from source.

1. Completion: BioPathNet best MRR and Hits@100 in both diseases (Parkinson MRR 0.018870, Alzheimer 0.010610). Counting tied Hits@10 in both (10/339, 10/621). Ensemble trailed BioPathNet and counting on MRR in both.
2. Temporal clean queries first reported 2020 or later: Hits@10 near zero for every method. BioPathNet 0/29 Parkinson, 2/239 Alzheimer; ensemble, consensus, counting each 0/29 and 1/239.
3. Limitations: modern background graph and supervision favor graph methods; temporal check is descriptive, not prospective. Completion BioPathNet used rank-loss objective, unlike held-out BCE training.


## Additional CPU analyses

1. Published-split adapted methods: `PRIMEKG_DIR=/path/to/cached-splits python code/published-split-ensemble/run.py`, where the directory holds cached BioPathNet `{area}_{seed}` split folders, not the raw PrimeKG download. Output `results/published-split-ensemble/results.json`, expected cardiovascular similarity mean reciprocal rank 0.385 against published BioPathNet 0.230, no overall ensemble win.
2. Disease-similarity variants: `code/similarity-consensus/run.py`, output `results/similarity-consensus/results.json`, expected top-10 vote primary 0.023151 and secondary 0.022291, cutoff requires new-disease confirmation.
3. Completion similarity: run `./reproduce.sh --stage temporal` first, then `python code/completion-similarity/run.py`, output `results/completion-similarity/results.json`, expected top-10 vote Parkinson 0.010692 and Alzheimer 0.006232.
4. Rev71 unpruned and frozen secondary ensemble: `code/ensemble/rev71_run_unit.py`, `results/rev71/`, expected unpruned primary 0.022261 and frozen secondary 0.022665.
