# Export rebuild

Rebuilds the 35 disease-held-out exports (29 graded units plus 6 shuffle
controls) from the original public sources. Derived edge lists are not
redistributed in this repository because OptimusKG integrates sources with
noncommercial and share-alike terms; this chain regenerates them locally.

## Run

```bash
pip install -r requirements.txt
python3 scripts/download_sources.py --only optimuskg,mondo --out downloads
python3 code/exports/build_exports.py --downloads downloads --work work
```

`download_sources.py` fetches OptimusKG v2.0 (Harvard Dataverse
doi:10.7910/DVN/IYNGEV, the 37 stratified per-type Parquet files listed in
`configs/m1_trackd.yaml`, each size- and SHA-256-verified against pins in the config) into
`downloads/optimuskg/{nodes,edges}/` and Mondo v2026-07-06 into
`downloads/mondo/mondo.obo` (byte size verified). It can also fetch
BioPathNet (pinned commit b051a90), TxGNN (pinned commit 1000aac) and
PrimeKG (doi:10.7910/DVN/IXA7BM) for the reanalysis code; see `--help`.

`build_exports.py` runs five resumable stages and then verifies every
export against `manifests/export_inventory.txt` (train1 size, line
count and sorted-lines SHA-256 fingerprint, train2/valid/test counts,
entity and gene counts), exiting nonzero on any mismatch. Note on
`train1.txt` byte order: the original build's row order came from a
polars `unique()` without `maintain_order`, whose order varies between
identical runs, so the original raw SHA-256 (`b8896bb4...`) is not
reproducible even with the original code. The ported builder uses
`maintain_order=True` for a byte-stable order with the same edge set,
and verification pins the order-independent sorted-lines fingerprint.

1. `ingest` — `m1_ingest_trackd.py`: OptimusKG Parquet to canonical
   node/edge tables with CURIE ids and evidence-group ids. Exact count
   reconciliation against the published OptimusKG totals is asserted.
2. `trimmed` — `m2_build_trimmed_taskg.py`: trimmed background graph
   (BRG) plus the DIS-GEN supervision pool for the focused disease
   cluster. The older per-family export stage is skipped; it needs family
   split files the public rebuild does not use.
3. `overlap` — `overlap_audit.py`: pairwise answer-key overlap matrix
   (sibling-strip input) and the per-unit guard table (`key_size`,
   `brg_context_edges`), extracted from the original freeze-prep audits.
4. `exports` — `m2_build_lodo_exports.py`: one
   `work/exports/<unit>_keep_disphe/` directory per graded unit with
   `train1.txt` (BRG, DIS-PHE retained, identical across units),
   `train2.txt` (supervision minus co-holdout cluster, ancestor-strip and
   sibling-strip), `valid.txt`/`test.txt` (the unit key split 15/85 by
   evidence group), `entities.txt` (first column of `entity_types.txt`),
   `entity_types.txt`, `entity_names.txt` and `strip_list.json`.
5. `shuffles` — `m2_lodo_shuffles.py`: degree-preserving supervision
   shuffles for 3 units x 2 modes as `<unit>_keep_shuffle_<mode>/`.
   Shuffle exports carry no `entities.txt`, matching the original build
   and the blank entity counts in the inventory.

Intermediates, generated configs, reports and run manifests land under
`work/`; stage done-markers under `work/.markers/` make reruns resumable
(`--force` reruns everything, `--stages` runs a subset).

## Provenance and adaptations

The builders, the `sina/` helper package and the YAML configs in
`configs/` are ported from the original analysis codebase, with the
frozen roster, clusters, thresholds and strip decisions verbatim. The
adaptations are mechanical and do not change the exported text files:

1. Config paths are rewritten at run time into `downloads/` + `work/`
   (generated copies under `work/configs/`); shipped configs keep the
   original internal paths for reference.
2. Export directories are named `<unit>_keep_disphe` directly (the
   original build wrote `<unit>` and installed the KEEP variant under
   that suffix), and `entities.txt` is written beside `entity_types.txt`.
3. Small-machine memory adaptations: chunked edge ingest (500k-row
   chunks; every transform is row-local and parts are concatenated in
   file/row order), chunked validation, lazy column-subset scans in the
   trimmed stage, and column-subset reads in the export stage. Every
   column read downstream is kept and row order is preserved.
4. Stdlib replacements for structlog/psutil and an inlined SHA-256
   helper (`sina/logging.py`, `sina/manifests.py`), and Python 3.10
   compatibility fixes (`sina/config.py`, `sina/manifests.py`).
5. The overlap stage is a minimal extraction: the original pairwise
   overlap computation plus directly computed guard values, without the
   freeze-prep audits (BFS separation, coherence, PPR ablation, and so
   on) that only fed roster decisions already frozen in the configs.

Memory: the chain is chunked/lazy so it fits small machines (verified
in a 6 GB container); the largest single frames are the 1.43M-edge BRG
and the node table. Disk: downloads plus `work/`
(including 35 copies of the 76 MB `train1.txt`) need roughly 6 GB.
