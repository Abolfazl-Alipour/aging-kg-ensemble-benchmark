# benchmark common-protocol regrade — locked protocol (2026-12-12, stated before results)

Approved by Reza Dec 12, 2026. Executed on Beast (verified route
`~/workspace/tools/home-ssh.sh beast`, agescape-revision HEAD 04bb3da).
Root filesystem on Beast is 100% full (1.7G free), so the isolated folder
lives at /path/to/regrade/ with a symlink at
/path/to/regrade pointing to it.

## Locked protocol
1. Disease-to-gene direction only.
2. Primary candidate universe: genes present in each exact KEEP export
   (ensembl: entities in the export vocab). Count exactly per unit.
   For shuffle units, the export is that unit's shuffle export
   (*_keep_shuffle_*), which is the graph its checkpoint trained on.
3. Identical known-positive filtering for model, degree, PageRank:
   known positives = train2 + valid + test disease-gene associations for
   the target disease. Remove non-target known positives from ranking.
   Keep the target. Identical for every method.
   (For shuffle units the known-positive set is taken from that unit's own
   shuffle export splits, matching what its checkpoint was graded on
   originally; the target disease is the same curie.)
4. Pessimistic ties for every method:
   rank = 1 + #{unfiltered non-target candidates with score >= target score}.
5. Sensitivity: full reported 17,448-gene universe. Model genes absent
   from the export are unscored and placed below every scored gene, so
   they never count against a scored target. Baselines score the full
   universe. First reconstruct and verify the exact 17,448-gene list and
   hash it. If it cannot be reconstructed, sensitivity is reported
   blocked and the primary analysis still completes.
6. Baselines full precision, verified from original code
   (src/benchmark/baselines.py + scripts/m2_run_lodo_baselines.py,
   configs/m2_lodo_baselines_keep.yaml):
   - Graph: train1 + train2 of the unit export (same graph as model).
   - Degree: total degree = count of occurrences as src plus as dst over
     train1+train2, multi-edges counted with multiplicity.
   - Personalized PageRank: undirected adjacency (each directed edge
     added both ways, duplicates summed as weights), symmetric
     normalization D^-1/2 A D^-1/2, restart alpha = 0.5, power iteration
     p <- 0.5 * (A_norm p) + 0.5 * q, max 100 iterations, L1 tol 1e-6,
     query = target disease node. Original code only returned candidates
     present in the graph index; in this regrade every candidate in the
     universe gets a score, with genes absent from the graph scored 0.0
     (they are unreachable, so their true PPR value is 0). Degree of an
     absent gene is likewise 0.
   - Original baseline grading (for old-vs-new): candidates = gene pool
     from trackd nodes.parquet (node_type == gene), filtered known
     positives (train2+valid+test), optimistic ties
     (rank = 1 + #{score > target}, src/benchmark/metrics.py).
7. Reza's bar: best of degree and PageRank picked per unit after seeing
   test outcomes.

## Model scoring
score_all_genes path (scripts/pod/extract_paths.py lines 904-922,
verified in fresh clone): one Bellman-Ford pass, batch
[[disease_idx, 0, rel_idx]], pred[0,0] tail-direction scores for all
entities, restricted to gene (ensembl:) entities. Raw logits are saved;
ranking uses raw logits (sigmoid is monotone, ties identical except for
float rounding in sigmoid, so raw logits are the cleaner full-precision
choice; sigmoid scores also saved).

## Sanity gate (before any regrade inference)
Reproduce the committed bidirectional Werner mondo:0010196 seed 1337
result (reports/m2b/wave1_benchmark_results.json) from its checkpoint
and exact KEEP export, using the original evaluator path
(solver.evaluate, batch 4, both valid and test splits).
Committed precision: full float64 in JSON (float32-derived).
Pre-stated tolerance (CPU regrade vs original GPU run; AUROC/AP were
batch-averaged streaming approximations per wave1_benchmark.md):
- mrr: abs diff <= 5e-4
- hits@1/3/10/20/50/100: abs diff <= 2e-3 each
- mr: abs diff <= 5.0
- auroc, ap: reported for comparison, abs diff <= 4e-2 expected.
  Code inspection (biopathnet/task.py evaluate) shows auroc/ap use ONE
  randomly sampled negative per ranking (multinomial over the mask),
  computed per batch of 4 and triple-weighted (streaming patch). They
  are stochastic and cannot be reproduced exactly from a checkpoint;
  the RNG state after GPU training is not recoverable. They are
  therefore non-blocking; the exact rank metrics (mr, mrr, hits@k)
  are the blocking sanity criteria.
All blocking criteria must hold on both valid and test.
If any blocking criterion fails, stop and report.

## Aggregates
- Primary: per unit, model MRR averaged over 3 seeds (1337, 1339, 5027);
  degree/PageRank/best are seed-independent. Macro mean over 13 units.
  Wins vs degree, vs PageRank, vs bar. Paired differences.
  Exact Wilcoxon signed-rank (two-sided) on the 13 per-unit values
  (model 3-seed mean vs degree / PageRank / bar).
- Secondary: 16 units, seed 1337 only. Same summaries; Wilcoxon exact.
- Shuffle: 6 units, seed 1337. Same summaries.
- Hits@10 and Hits@100 reported alongside MRR per unit.
- Independent recount from saved per-unit outputs with a separate script.
