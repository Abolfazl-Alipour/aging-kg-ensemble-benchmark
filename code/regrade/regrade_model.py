#!/usr/bin/env python3
"""Benchmark common-protocol regrade: CPU sanity gate and disease-to-gene inference.

BioPathNet code comes from $BIOPATHNET_DIR (default <repo>/downloads/BioPathNet,
pinned b051a90 by the download stage). No network use.
"""
import argparse
import json
import os
import resource
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
WORK = Path(os.environ.get("BENCH_WORK", REPO / "work")).expanduser()
if not WORK.is_absolute():
    WORK = (Path.cwd() / WORK).resolve()
ROOT = REPO
CODE = REPO / "code"
BIOPATHNET_DIR = Path(
    os.environ.get("BIOPATHNET_DIR", REPO / "downloads" / "BioPathNet")
).expanduser()
if not BIOPATHNET_DIR.is_absolute():
    BIOPATHNET_DIR = (Path.cwd() / BIOPATHNET_DIR).resolve()
if (BIOPATHNET_DIR / "biopathnet").is_dir():
    sys.path.insert(0, str(BIOPATHNET_DIR))
elif (BIOPATHNET_DIR / "__init__.py").is_file():
    # BIOPATHNET_DIR points at the package directory itself.
    sys.path.insert(0, str(BIOPATHNET_DIR.parent))
else:
    raise SystemExit(
        f"BioPathNet not found at {BIOPATHNET_DIR}: expected a checkout "
        "containing biopathnet/ (pinned b051a90). Run the download stage "
        "or set BIOPATHNET_DIR."
    )

import numpy as np  # noqa: E402
import torch  # noqa: E402
from torch.utils import data as torch_data  # noqa: E402
from torchdrug import core  # noqa: E402
from biopathnet import dataset, layer, model, task, util  # noqa: E402,F401


def peak_rss_mb():
    # Linux ru_maxrss is KiB.
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


# Relation vocabulary order in the original exports the checkpoints were
# trained on. Rebuilt exports can order rows (hence first-appearance
# relation indices) differently, so checkpoint relation parameters are
# permuted into the rebuilt vocabulary and the rebuilt graph buffers are
# restored after loading. Verified by per-relation edge counts.
ORIGINAL_RELATIONS = [
    "INTERACTS_WITH", "ASSOCIATED_WITH", "PHENOTYPE_PRESENT", "TARGET",
    "PARENT", "CONTRAINDICATION", "INDICATION", "ENZYME", "AGONIST",
    "TRANSPORTER", "CARRIER", "BLOCKER", "POSITIVE_ALLOSTERIC_MODULATOR",
    "INHIBITOR", "NEGATIVE_ALLOSTERIC_MODULATOR", "ANTAGONIST",
    "ALLOSTERIC_ANTAGONIST", "INVERSE_AGONIST", "ACTIVATOR", "MODULATOR",
    "RELEASING_AGENT", "PARTIAL_AGONIST", "OFF_LABEL_USE", "OPENER",
    "POSITIVE_MODULATOR",
]

def _permute_relations(solver, dataset_obj):
    inv = dataset_obj.inv_relation_vocab
    if set(inv) != set(ORIGINAL_RELATIONS):
        raise ValueError(f"relation set mismatch: {sorted(inv)}")
    # perm[new_idx] = old_idx, for relations and their inverses (+25)
    perm = [ORIGINAL_RELATIONS.index(name) for name, _ in
            sorted(inv.items(), key=lambda kv: kv[1])]
    perm = perm + [p + len(ORIGINAL_RELATIONS) for p in perm]
    model = solver.model.model
    with torch.no_grad():
        q = model.query.weight.data
        model.query.weight.data = q[perm].clone()
        for layer in model.layers:
            w = layer.relation_linear.weight.data
            b = layer.relation_linear.bias.data
            blocks = w.reshape(len(perm), -1, w.shape[1])
            layer.relation_linear.weight.data = blocks[perm].reshape(w.shape).clone()
            layer.relation_linear.bias.data = b.reshape(len(perm), -1)[perm].reshape(b.shape).clone()
    return perm


def build_solver(export_dir: Path, checkpoint: Path, batch_size: int):
    cfg = util.load_config(
        str(CODE / "configs" / "m2b_trimmed_ad_long.yaml"), context={"gpus": None}
    )
    cfg.dataset.path = str(export_dir)
    scratch = WORK / "outputs" / "biopathnet_scratch"
    scratch.mkdir(parents=True, exist_ok=True)
    cfg.output_dir = str(scratch)
    cfg.engine.gpus = None
    cfg.engine.batch_size = batch_size
    cfg.task.sample_weight = False
    cfg.train.num_epoch = 1
    dataset_obj = core.Configurable.load_config_dict(cfg.dataset)
    solver = util.build_solver(cfg, dataset_obj)
    # Buffers built from the rebuilt export; checkpoint load would replace
    # them with the original-vocabulary graph, so save and restore.
    saved_buffers = {k: v.clone() if hasattr(v, "clone") else v
                     for k, v in solver.model.named_buffers()}
    solver.load(str(checkpoint), load_optimizer=False)
    for k, v in saved_buffers.items():
        parts = k.split(".")
        obj = solver.model
        for part in parts[:-1]:
            obj = getattr(obj, part)
        obj.register_buffer(parts[-1], v)
    _permute_relations(solver, dataset_obj)
    solver.model.eval()
    return solver, dataset_obj


def metrics_from_ranks(ranks):
    ranks = np.asarray(ranks, dtype=np.float64).reshape(-1)
    out = {"mr": float(ranks.mean()), "mrr": float((1.0 / ranks).mean())}
    for k in (1, 3, 10, 20, 50, 100):
        out[f"hits@{k}"] = float((ranks <= k).mean())
    out["n_rankings"] = int(ranks.size)
    return out


def sanity(export_dir: Path, checkpoint: Path, max_batches: int = 0, shard_index: int = 0, shard_count: int = 1, only_split: str = ""):
    t_all = time.perf_counter()
    t0 = time.perf_counter()
    solver, dataset_obj = build_solver(export_dir, checkpoint, batch_size=4)
    load_sec = time.perf_counter() - t0
    result = {
        "export_dir": str(export_dir),
        "checkpoint": str(checkpoint),
        "num_entity": int(dataset_obj.num_entity),
        "num_relation": int(dataset_obj.num_relation),
        "load_sec": load_sec,
        "splits": {},
    }
    print(json.dumps({"stage": "loaded", "load_sec": load_sec,
                      "num_entity": result["num_entity"],
                      "num_relation": result["num_relation"],
                      "peak_rss_mb": peak_rss_mb()}), flush=True)
    for split in (only_split,) if only_split else ("valid", "test"):
        solver.model.split = split
        split_set = getattr(solver, f"{split}_set")
        dataloader = torch_data.DataLoader(split_set, 4)
        ranks = []
        streaming_sum = {}
        streaming_count = 0
        batch_times = []
        t_split = time.perf_counter()
        with torch.no_grad():
            for i, batch in enumerate(dataloader):
                if i % shard_count != shard_index:
                    continue
                if max_batches and len(batch_times) >= max_batches:
                    break
                tb = time.perf_counter()
                pred, target = solver.model.predict_and_target(batch)
                mask, tgt = target
                pos_pred = pred.gather(-1, tgt.unsqueeze(-1).to(pred.device))
                ranking = (
                    torch.sum((pos_pred <= pred) & mask.to(pred.device), dim=-1) + 1
                ).float()
                ranks.append(ranking.cpu().numpy())
                batch_metric = solver.model.evaluate(pred, target)
                bs = len(pred)
                for k, v in batch_metric.items():
                    streaming_sum[k] = streaming_sum.get(k, 0.0) + float(v) * bs
                streaming_count += bs
                batch_times.append(time.perf_counter() - tb)
                if (i + 1) % 20 == 0:
                    print(json.dumps({
                        "stage": "sanity_progress", "split": split,
                        "batches_done": i + 1, "batches_total": len(dataloader),
                        "elapsed_sec": time.perf_counter() - t_split,
                        "peak_rss_mb": peak_rss_mb(),
                    }), flush=True)
        ranks_np = np.concatenate(ranks, axis=0) if ranks else np.empty((0, 2))
        streaming = {k: v / max(streaming_count, 1) for k, v in streaming_sum.items()}
        result["splits"][split] = {
            "triples": int(streaming_count),
            "exact": metrics_from_ranks(ranks_np),
            "streaming_batch4": streaming,
            "streaming_sum": streaming_sum,
            "streaming_count": streaming_count,
            "shard_index": shard_index,
            "shard_count": shard_count,
            "ranks_tail": ranks_np[:, 0].tolist() if ranks_np.size else [],
            "ranks_head": ranks_np[:, 1].tolist() if ranks_np.size else [],
            "wall_sec": time.perf_counter() - t_split,
            "batch_times_sec": batch_times,
            "peak_rss_mb": peak_rss_mb(),
        }
        print(json.dumps({"stage": "sanity_split_done", "split": split,
                          "exact": result["splits"][split]["exact"],
                          "streaming": streaming,
                          "wall_sec": result["splits"][split]["wall_sec"],
                          "peak_rss_mb": peak_rss_mb()}), flush=True)
    result["wall_sec"] = time.perf_counter() - t_all
    result["peak_rss_mb"] = peak_rss_mb()
    result["torch_threads"] = torch.get_num_threads()
    return result


def inference(export_dir: Path, checkpoint: Path, unit: str, out_npz: Path):
    t_all = time.perf_counter()
    t0 = time.perf_counter()
    solver, dataset_obj = build_solver(export_dir, checkpoint, batch_size=4)
    load_sec = time.perf_counter() - t0
    inv = dataset_obj.inv_entity_vocab
    if unit not in inv:
        raise KeyError(f"unit {unit} not in export vocab")
    disease_idx = int(inv[unit])
    rel_token = "ASSOCIATED_WITH"
    if rel_token not in dataset_obj.inv_relation_vocab:
        raise KeyError(f"relation {rel_token} not in export vocab")
    rel_idx = int(dataset_obj.inv_relation_vocab[rel_token])
    entity_vocab = list(dataset_obj.entity_vocab)
    gene_indices = [i for i, tok in enumerate(entity_vocab) if tok.startswith("ensembl:")]
    gene_ids = [entity_vocab[i] for i in gene_indices]
    batch = torch.tensor([[disease_idx, 0, rel_idx]], dtype=torch.long)
    t1 = time.perf_counter()
    with torch.no_grad():
        pred = solver.model.predict(batch)
    infer_sec = time.perf_counter() - t1
    logits_all = pred[0, 0].detach().cpu().numpy().astype(np.float64)
    logits = logits_all[gene_indices]
    sigmoid = 1.0 / (1.0 + np.exp(-logits))
    out_npz.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        out_npz,
        gene_ids=np.asarray(gene_ids),
        gene_entity_indices=np.asarray(gene_indices, dtype=np.int64),
        logits=logits,
        sigmoid=sigmoid,
    )
    meta = {
        "unit": unit,
        "export_dir": str(export_dir),
        "checkpoint": str(checkpoint),
        "disease_idx": disease_idx,
        "relation": rel_token,
        "relation_idx": rel_idx,
        "num_entity": int(dataset_obj.num_entity),
        "num_relation": int(dataset_obj.num_relation),
        "n_export_genes": int(len(gene_ids)),
        "load_sec": load_sec,
        "infer_sec": infer_sec,
        "wall_sec": time.perf_counter() - t_all,
        "peak_rss_mb": peak_rss_mb(),
        "torch_threads": torch.get_num_threads(),
        "logits_min": float(logits.min()),
        "logits_max": float(logits.max()),
        "logits_finite": bool(np.isfinite(logits).all()),
    }
    out_npz.with_suffix(".json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(meta), flush=True)
    return meta


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("sanity")
    p.add_argument("--export-dir", required=True, type=Path)
    p.add_argument("--checkpoint", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--max-batches", type=int, default=0)
    p.add_argument("--shard-index", type=int, default=0)
    p.add_argument("--shard-count", type=int, default=1)
    p.add_argument("--split", default="", choices=["", "valid", "test"])
    p.add_argument("--threads", type=int, default=0)
    p = sub.add_parser("inference")
    p.add_argument("--export-dir", required=True, type=Path)
    p.add_argument("--checkpoint", required=True, type=Path)
    p.add_argument("--unit", required=True)
    p.add_argument("--out-npz", required=True, type=Path)
    p.add_argument("--threads", type=int, default=0)
    args = parser.parse_args()
    if args.threads:
        torch.set_num_threads(args.threads)
    if args.cmd == "sanity":
        result = sanity(args.export_dir, args.checkpoint, args.max_batches, args.shard_index, args.shard_count, args.split)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(result, indent=2) + "\n")
    else:
        inference(args.export_dir, args.checkpoint, args.unit, args.out_npz)
    return 0


if __name__ == "__main__":
    _rc = main()
    # TorchDrug/torch worker threads occasionally hang interpreter exit
    # after outputs are written and flushed; exit hard with the real code.
    sys.stdout.flush()
    sys.stderr.flush()
    os._exit(_rc)
