# benchmark common-protocol regrade report, 2026-12-12

## Sanity gate

Werner syndrome MONDO:0010196, seed 1337, original bidirectional evaluator semantics, six parallel shards.

1. Validation committed mean reciprocal rank 0.002692530044384064. Reproduced 0.00269253003752926. Absolute difference 6.85e-12.
2. Test committed mean reciprocal rank 0.007878089505120194. Reproduced 0.00787808885525615. Absolute difference 6.50e-10.
3. Mean rank differences were 0.0 validation and 0.000685 test.
4. Every Hits-at-k difference was 0.0 in both splits.
5. AUROC differences were 0.00794 validation and 0.01447 test. Average precision differences were 0.00142 and 0.00867. These were non-blocking because the original evaluator sampled negatives.
6. Blocking verdict: pass.
7. Longest shard wall time was 369.0 seconds for validation and 1,919.4 seconds for test. Peak resident memory was 2,062.6 MB per shard.

## Inference and baselines

1. First primary disease-to-gene pass, Werner seed 1337: load 1.56 seconds, inference 31.30 seconds, wall 32.90 seconds, peak resident memory 1,071.8 MB, two threads.
2. All 61 passes completed: 39 primary, 16 secondary, 6 shuffle. Sixty ran in the parallel batch and one was the first pass. Parallel batch wall time was 691.7 seconds with six workers.
3. Baselines completed for 35 exports: 29 exact KEEP exports and 6 shuffle exports.
4. Pinned 17,448-gene list SHA-256 is 9dee160847afd92753eb4dcc1d0ec36320fd5d99f6114bdc74c7e7d62d2e3f95. It matched the public-clone report and file. It is a strict subset of the 61,306 archive-era gene nodes. The union of export genes is 17,241, all inside the pinned list.
5. The 17,448-gene sensitivity changed no rank for model, degree, or PageRank in any of the 61 runs. All aggregates are identical to the primary export-gene universe.

## Common-protocol headline results

Primary, 13 units, model averaged over seeds 1337, 1339, and 5027:

1. Model mean reciprocal rank 0.012229233966945054.
2. Degree 0.003737163223710993. Model ahead in 11 of 13. Mean paired difference +0.00849207074323406. Exact Wilcoxon p = 0.006103515625.
3. Personalized PageRank 0.006649764536141333. Model ahead in 11 of 13. Mean paired difference +0.005579469430803722. Exact Wilcoxon p = 0.004638671875.
4. Per-unit best no-training rule 0.00861269531301394. Model ahead in 9 of 13. Mean paired difference +0.0036165386539311136.
5. Per-seed model means: seed 1337, 0.011927868106651855; seed 1339, 0.012481043699029064; seed 5027, 0.012278790095154238.
6. Mean Hits at 10: model 0.01999335049578364, degree 0.007897418761301574, PageRank 0.014109008429772958, per-unit best 0.020260931776744907.
7. Mean Hits at 100: model 0.08839654288109197, degree 0.05736032127888578, PageRank 0.07826884649464076, per-unit best 0.1100677313272857.
8. Seven-unit sensitivity: model ahead of aggregated bar in 6 of 7 groups. Descriptive exact Wilcoxon p = 0.109375 against the bar, 0.015625 against degree, and 0.078125 against PageRank.

Secondary, 16 units, seed 1337:

1. Model 0.01598043049119298. Degree 0.0047442480761481975. PageRank 0.012367543728738299. Per-unit best 0.014219678917181606.
2. Model ahead of degree in 13 of 16, PageRank in 12 of 16, and the bar in 10 of 16.
3. Exact Wilcoxon p = 0.01824951171875 against degree and 0.09344482421875 against PageRank.

Shuffle, 6 runs, seed 1337:

1. Model 0.002231980660035608. Degree 0.004910730918137301. PageRank 0.0043184632562355985. Per-unit best 0.0071973137074226095.
2. Relative to true seed-1337 probe values, across-disease shuffling reduced model mean reciprocal rank by 59.4% to 90.9%. Within-disease shuffling reduced it by 75.3% to 98.2%.

## Old versus common protocol

Old mismatched-protocol primary values were model 0.007751, degree 0.003754, PageRank 0.006654, per-unit best 0.008621, model minus bar -0.000870, and 5 of 13 units beating the bar.

Common-protocol primary values are model 0.012229, degree 0.003737, PageRank 0.006650, per-unit best 0.008613, model minus bar +0.003617, and 9 of 13 units beating the bar.

The baselines barely moved. The model value moved because the old model endpoint averaged disease-to-gene with gene-to-disease rankings, while the locked common protocol grades disease to gene only. The conclusion on mean reciprocal rank therefore reverses sign. The model still does not lead the per-unit best baseline on Hits at 10 or Hits at 100.

## Independent recount

The separate recount script recomputed every aggregate from per-run metrics and used SciPy exact Wilcoxon. Maximum absolute difference from the main summary was 1.73e-18. It matched within 1e-12.

## Artifacts

Beast isolated folder: /path/to/regrade/, linked as /path/to/regrade. Outputs total 39 MB: 61 score vectors, 35 baseline files, per-run metrics, summaries, sanity shards, and logs.

Local copies of summary, per-run metrics, sanity gate, inference summary, baselines summary, and independent recount are in this folder under outputs/.

No retraining, graphics-processor rental, spending, push, upload, release, submission, posting, email, or external contact occurred.
