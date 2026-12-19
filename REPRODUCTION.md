# Reproduction

One command reproduces the paper numbers on CPU:

```bash
./reproduce.sh
```

The GNN itself is not reproduced in the default path. BioPathNet enters
through its 61 released score vectors in `artifacts/score_vectors/`.
There is no checkpoint download and no GNN inference by default.
Checkpoint download and inference are optional separate stages:
`./reproduce.sh --stage checkpoints` and `./reproduce.sh --stage inference`.

Quick check of the released result files only, no downloads:

```bash
./reproduce.sh --quick
```

## Default stages

Stages are resumable. Run one with `./reproduce.sh --stage NAME`.
Set `WORKERS=N` for ensemble parallelism (default 2).
Downloads go to `downloads/`; rebuilt and regenerated material to `work/`.

1. `env`: one Python 3.12 environment (`.venv-analysis`, pinned
   `requirements-analysis.txt`; scikit-learn 1.9.1 is required for exact
   gradient-boosting numbers).
2. `download`: OptimusKG v2.0 (pinned; the DOI now resolves to a newer
   graph) and Mondo release v2026-07-06, checksum-verified.
3. `exports`: rebuild the 35 exports (29 units plus 6 shuffle controls)
   from OptimusKG and Mondo; verify background graph hashes and the
   per-unit inventory in `manifests/export_inventory.txt`. Derived
   OptimusKG edge lists are built locally, not redistributed, because
   OptimusKG integrates sources with separate licenses.
4. `released`: copy the 61 released BioPathNet score vectors for grading.
5. `baselines`: regenerate degree and personalized PageRank vectors.
6. `grade`: common-protocol grading of BioPathNet, degree, PageRank.
7. `consensus`: recompute degree-PageRank percentile-rank consensus.
8. `ensemble`: rerun the five-seed target-label-free ensemble with
   ablations. Runs in parallel with baselines/grade/consensus/temporal.
9. `temporal`: seen-disease completion and retrospective temporal test.
   BioPathNet completion scores come from the released completion
   vectors; degree, PageRank, counting, consensus, and the ensemble
   (refit) are regenerated. GWAS first-report years ship in
   `artifacts/gwas/`.
10. `published`: aggregate the published-split reanalysis from released
    artifacts (`artifacts/published_similarity.json` plus the released
    leakage audit). Full split regeneration is optional
    (`--stage published-regen`); regenerated PrimeKG/TxGNN splits differ
    from the original cached splits, so that path does not reproduce the
    paper similarity values exactly.
11. `compare`: exact gate. Every paper number must match within 2e-6
    (published-split values are released rounded to 4 decimals, tolerance
    6e-5), or the command exits nonzero.

Rev71 checks (not part of the default path): after the `exports` and
`baselines` stages, run
`OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 .venv-analysis/bin/python code/ensemble/rev71_run_unit.py --all --workers 2`
then `code/ensemble/rev71_aggregate.py`. This reruns the ensemble
single-arm on 29 units (13 primary unpruned, 16 secondary frozen, five
seeds each) and writes `results/rev71/`. Expected macro MRR: unpruned
primary 0.022261, frozen secondary 0.022665. Runtime was about 49
minutes at 2 workers on a 4-core, 8 GB machine.

Optional stages: `controls` (appendix arms), `checkpoints` (download the
62 release checkpoints), `inference` (regenerate BioPathNet score vectors
from checkpoints; builds a separate Python 3.10 PyTorch/TorchDrug
environment), `published-regen` (regenerate PrimeKG/TxGNN splits and the
similarity rule).

## Expected headline output

1. BioPathNet macro13 MRR 0.012229, filtered Hits@10 0.019993, Hits@100 0.088397.
2. Degree MRR 0.003737; personalized PageRank MRR 0.006650; consensus MRR 0.012066.
3. Ensemble macro13 MRR 0.022720, micro MRR 0.014626, filtered Hits@10 0.040119, Hits@100 0.150932.
4. Secondary BioPathNet MRR 0.015980, consensus 0.012872.
5. Completion MRR: Parkinson BioPathNet 0.018870, counting 0.014838, ensemble 0.012072; Alzheimer BioPathNet 0.010610, counting 0.009744, ensemble 0.006759.
6. Published-split similarity MRR: cardiovascular 0.3849, adrenal 0.8288, anemia 0.2192, cell proliferation 0.4618, mental health 0.1344, with test diseases in training supervision in 4 of 5 areas.

## Requirements and runtime

Linux or macOS, `git`, `curl`, about 10 GB free disk, 8 GB RAM
recommended. Runtime is dominated by the five-seed ensemble; grade/consensus run beside it.


## Additional CPU analyses

1. Published-split adapted methods: `PRIMEKG_DIR=/path/to/cached-splits python code/published-split-ensemble/run.py`, where the directory holds cached BioPathNet `{area}_{seed}` split folders, not the raw PrimeKG download. Output `results/published-split-ensemble/results.json`, expected cardiovascular similarity mean reciprocal rank 0.385 against published BioPathNet 0.230, no overall ensemble win.
2. Disease-similarity variants: `code/similarity-consensus/run.py`, output `results/similarity-consensus/results.json`, expected top-10 vote primary 0.023151 and secondary 0.022291, cutoff requires new-disease confirmation.
3. Completion similarity: run `./reproduce.sh --stage temporal` first, then `python code/completion-similarity/run.py`, output `results/completion-similarity/results.json`, expected top-10 vote Parkinson 0.010692 and Alzheimer 0.006232.
4. Rev71 unpruned and frozen secondary ensemble: `code/ensemble/rev71_run_unit.py`, `results/rev71/`, expected unpruned primary 0.022261 and frozen secondary 0.022665.
