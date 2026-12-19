#!/usr/bin/env python3
"""Minimal overlap + unit-audit extraction for the export rebuild.

The LODO export builder (m2_build_lodo_exports.py) needs two frozen audit
tables as inputs:

  overlap_matrix.parquet  pairwise answer-key overlap between every pair of
                          supervision diseases (sibling-strip rule input)
  unit_audit.parquet      per-unit key_size and brg_context_edges (guards)

In the original codebase both came from a much larger freeze-prep audit
script. This module ports only the needed computation:

  - run_overlap() below is the original pairwise-overlap computation
    (answer-key sets from the supervision pool; intersection matrix via a
    gene-to-diseases inverted index; overlap coefficient and Jaccard),
    minus its flag/focus side tables, which the export builder never read.
  - key_size and brg_context_edges are computed directly: key_size is the
    number of distinct answer genes in the supervision pool, and
    brg_context_edges is the number of trimmed-BRG edges touching the unit.
    These are exactly the values the original connectivity/ceiling audits
    recorded for the graded units, so the export builder's guards compare
    like with like. Rows are written for every supervision disease, a
    superset of the graded roster.

Usage (normally via build_exports.py):
  python code/exports/overlap_audit.py \
      --supervision work/trimmed/supervision.parquet \
      --brg work/trimmed/brg.parquet \
      --out-dir work/lodo_audits
"""

import argparse
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parent))

from sina.logging import configure_logging, get_logger  # noqa: E402

log = get_logger(__name__)


def answer_sets(supervision: pl.DataFrame) -> dict[str, set[str]]:
    """Disease CURIE -> set of answer-gene CURIEs in the supervision pool."""
    return {
        r["src_id"]: set(r["dst_id"])
        for r in supervision.group_by("src_id").agg(pl.col("dst_id")).to_dicts()
    }


def run_overlap(answers: dict[str, set[str]], out_dir: Path) -> pl.DataFrame:
    """Pairwise overlap matrix over all supervision diseases.

    Ported from the original audit's run_overlap: intersection counts for
    every disease pair from a gene-to-diseases inverted index, then
    overlap coefficient |A and B| / min(|A|, |B|) and Jaccard.
    """
    diseases = sorted(answers)
    n = len(diseases)
    didx = {d: i for i, d in enumerate(diseases)}
    sizes = np.array([len(answers[d]) for d in diseases], dtype=np.int64)

    inter = np.zeros((n, n), dtype=np.int64)
    gene_to_dis: dict[str, list[int]] = {}
    for d, gs in answers.items():
        for g in gs:
            gene_to_dis.setdefault(g, []).append(didx[d])
    for dis in gene_to_dis.values():
        ix = np.asarray(dis)
        np.add.at(inter, (ix[:, None], ix[None, :]), 1)

    ia, ib = np.triu_indices(n, k=1)
    inter_u = inter[ia, ib].astype(np.float64)
    sz_a, sz_b = sizes[ia].astype(np.float64), sizes[ib].astype(np.float64)
    oc = np.divide(inter_u, np.minimum(sz_a, sz_b))
    jac = np.divide(inter_u, sz_a + sz_b - inter_u)
    pairs = pl.DataFrame(
        {
            "disease_a": [diseases[i] for i in ia],
            "disease_b": [diseases[i] for i in ib],
            "size_a": sizes[ia],
            "size_b": sizes[ib],
            "intersection": inter[ia, ib],
            "overlap_coefficient": oc,
            "jaccard": jac,
        }
    )
    pairs.write_parquet(out_dir / "overlap_matrix.parquet")
    log.info("overlap_done", diseases=n, pairs=pairs.height)
    return pairs


def run_unit_audit(
    answers: dict[str, set[str]], brg: pl.DataFrame, out_dir: Path
) -> pl.DataFrame:
    """Per-unit guard values: key_size and brg_context_edges, computed directly."""
    diseases = set(answers)
    counts: Counter = Counter()
    for col in ("src_id", "dst_id"):
        counts.update(brg.filter(pl.col(col).is_in(diseases))[col].to_list())
    rows = [
        {
            "unit": d,
            "key_size": len(answers[d]),
            "brg_context_edges": counts.get(d, 0),
        }
        for d in sorted(answers)
    ]
    audit = pl.DataFrame(rows)
    audit.write_parquet(out_dir / "unit_audit.parquet")
    log.info("unit_audit_done", units=audit.height)
    return audit


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--supervision", required=True, type=Path)
    parser.add_argument("--brg", required=True, type=Path)
    parser.add_argument("--out-dir", required=True, type=Path)
    args = parser.parse_args()

    configure_logging()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    supervision = pl.read_parquet(args.supervision, columns=["src_id", "dst_id"])
    brg = pl.read_parquet(args.brg, columns=["src_id", "dst_id"])
    answers = answer_sets(supervision)
    run_overlap(answers, args.out_dir)
    run_unit_audit(answers, brg, args.out_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
