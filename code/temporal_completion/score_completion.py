#!/usr/bin/env python3
"""Generate BioPathNet completion score vectors from epoch_001 checkpoints.

Port of the `score` subcommand of the original m2c_ot_panel_eval.py, minus
the Open Targets panel evaluation: one CPU forward per unit over the pinned
17,448 candidate genes, dumping the pinned-order score vector as
<work>/temporal/score_vectors/mondo__<id>__epoch_001.scores.json, which is
what code/temporal_completion_clean/run_clean.py reads.

The completion checkpoints (no-ANA, epoch 1) ship in release v1.0
(checkpoints-completion.tar). The checkpoints stage places them at:
  <work>/checkpoints/completion_noana/mondo__0005180/epoch_001.pth
  <work>/checkpoints/completion_noana/mondo__0004975/epoch_001.pth
(colon spelling mondo:0005180 also accepted), or pass --checkpoint.
Without them, run_all.py falls back to adapting the shipped
results/temporal_completion_clean/scores_*.npz vectors instead; that path
does not regenerate model scores.

Needs the BioPathNet clone at <downloads>/BioPathNet
(scripts/download_sources.py --only biopathnet) and the torch/torchdrug
environment from requirements-checkpoint.txt. Completion exports must exist
under <work>/temporal/completion_exports/<unit>/ (mondo__ or mondo: dirs);
if Alzheimer has no train1.txt, the Parkinson copy (same background graph)
is symlinked in.
"""
import argparse
import hashlib
import json
import os
import sys
import time
from pathlib import Path

# ninja (installed in the checkpoint env) is needed by torch C++ extensions.
os.environ["PATH"] = (str(Path(sys.executable).parent) + os.pathsep
                      + os.environ.get("PATH", ""))

REPO_ROOT = Path(__file__).resolve().parents[2]
UNITS = {"mondo:0005180": "Parkinson disease",
         "mondo:0004975": "Alzheimer disease"}

# Frozen model config (original configs/m2c_arm_e.yaml); dataset.path and
# engine.gpus are overridden below.
EMBEDDED_CONFIG = """\
output_dir: {output_dir}
dataset:
  class: biomedical
  path: {dataset_path}
  include_factgraph: True
task:
  class: KnowledgeGraphCompletionBiomed
  model:
    class: NBFNet
    input_dim: 32
    hidden_dims: [32, 32, 32, 32, 32, 32]
    message_func: distmult
    aggregate_func: pna
    short_cut: yes
    layer_norm: yes
    dependent: yes
    symmetric: no
  criterion: bce
  num_negative: 64
  strict_negative: yes
  adversarial_temperature: 1
  sample_weight: no
  heterogeneous_negative: yes
  heterogeneous_evaluation: yes
  full_batch_eval: True
optimizer:
  class: Adam
  lr: 1.0e-3
engine:
  gpus: {{ gpus }}
  batch_size: 32
train:
  num_epoch: 1
  batch_per_epoch: 50
metric: mrr
"""


# Relation vocabulary order in the original exports the completion
# checkpoints were trained on (same list as code/regrade/regrade_model.py).
# Rebuilt completion exports can order rows differently, changing
# first-appearance relation indices, so checkpoint relation parameters
# are permuted into the rebuilt vocabulary before scoring.
ORIGINAL_RELATIONS = [
    "INTERACTS_WITH", "ASSOCIATED_WITH", "PHENOTYPE_PRESENT", "TARGET",
    "PARENT", "CONTRAINDICATION", "INDICATION", "ENZYME", "AGONIST",
    "TRANSPORTER", "CARRIER", "BLOCKER", "POSITIVE_ALLOSTERIC_MODULATOR",
    "INHIBITOR", "NEGATIVE_ALLOSTERIC_MODULATOR", "ANTAGONIST",
    "ALLOSTERIC_ANTAGONIST", "INVERSE_AGONIST", "ACTIVATOR", "MODULATOR",
    "RELEASING_AGENT", "PARTIAL_AGONIST", "OFF_LABEL_USE", "OPENER",
    "POSITIVE_MODULATOR",
]


def permute_relations(model, dataset_obj, torch):
    inv = dataset_obj.inv_relation_vocab
    if set(inv) != set(ORIGINAL_RELATIONS):
        raise ValueError(f"relation set mismatch: {sorted(inv)}")
    perm = [ORIGINAL_RELATIONS.index(name) for name, _ in
            sorted(inv.items(), key=lambda kv: kv[1])]
    perm = perm + [p + len(ORIGINAL_RELATIONS) for p in perm]
    with torch.no_grad():
        q = model.query.weight.data
        model.query.weight.data = q[perm].clone()
        for layer in model.layers:
            w = layer.relation_linear.weight.data
            b = layer.relation_linear.bias.data
            blocks = w.reshape(len(perm), -1, w.shape[1])
            layer.relation_linear.weight.data = \
                blocks[perm].reshape(w.shape).clone()
            layer.relation_linear.bias.data = \
                b.reshape(len(perm), -1)[perm].reshape(b.shape).clone()


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def resolve_unit_dir(exports: Path, unit: str) -> Path:
    for name in dict.fromkeys([unit, unit.replace(":", "__"),
                               unit.replace("__", ":")]):
        cand = exports / name
        if cand.is_dir():
            return cand
    raise FileNotFoundError(
        f"completion export for {unit} not found under {exports} "
        f"(tried mondo:/mondo__ spellings); build it with "
        "code/temporal_completion_clean/run_all.py first")


def ensure_train1(exports: Path, unit_dir: Path) -> None:
    """Alzheimer needs train1.txt; it is the same background graph as
    Parkinson's, so symlink the sibling copy in when missing."""
    if (unit_dir / "train1.txt").is_file():
        return
    for other in UNITS:
        for name in dict.fromkeys([other, other.replace(":", "__")]):
            src = exports / name / "train1.txt"
            if src.is_file() and src.parent != unit_dir:
                (unit_dir / "train1.txt").symlink_to(src.resolve())
                print(f"linked {unit_dir}/train1.txt -> {src} "
                      "(same background graph for both units)", flush=True)
                return
    raise FileNotFoundError(
        f"no train1.txt in {unit_dir} or its sibling unit dir under "
        f"{exports}; rebuild completion exports")


def find_checkpoint(work: Path, unit: str, explicit: Path | None) -> Path:
    if explicit:
        if not explicit.is_file():
            raise FileNotFoundError(f"checkpoint not found: {explicit}")
        return explicit
    base = work / "checkpoints" / "completion_noana"
    for name in dict.fromkeys([unit.replace(":", "__"), unit]):
        cand = base / name / "epoch_001.pth"
        if cand.is_file():
            return cand
    raise FileNotFoundError(
        f"completion checkpoint for {unit} not found under {base}. They "
        "ship in release v1.0; run the checkpoints stage, place epoch_001.pth "
        f"at {base}/{unit.replace(':', '__')}/epoch_001.pth, pass "
        "--checkpoint, or let run_all.py adapt the shipped score vectors.")


def score_unit(unit: str, args) -> Path:
    import numpy as np
    import torch

    exports = args.exports or args.work / "temporal" / "completion_exports"
    out_dir = args.out_dir or args.work / "temporal" / "score_vectors"
    biopathnet_dir = args.biopathnet_dir or args.downloads / "BioPathNet"
    if not (biopathnet_dir / "biopathnet").is_dir():
        raise FileNotFoundError(
            f"BioPathNet clone not found at {biopathnet_dir}; run "
            "scripts/download_sources.py --only biopathnet --out downloads "
            "or pass --biopathnet-dir")
    sys.path.insert(0, str(biopathnet_dir))
    from biopathnet import dataset as bpn_dataset  # noqa: F401
    from biopathnet import model as bpn_model  # noqa: F401
    from biopathnet import task as bpn_task  # noqa: F401
    from biopathnet import util
    from torchdrug import core

    torch.set_num_threads(args.threads)
    pinned = args.pinned.read_text(encoding="utf-8").strip().split()
    assert len(pinned) == 17448, f"pinned list drifted: {len(pinned)}"
    unit_dir = resolve_unit_dir(exports, unit)
    ensure_train1(exports, unit_dir)
    ckpt_path = find_checkpoint(args.work, unit, args.checkpoint)

    out_dir.mkdir(parents=True, exist_ok=True)
    config_path = args.config
    if config_path is None:
        config_path = out_dir / f"score_config_{unit.replace(':', '__')}.yaml"
        config_path.write_text(
            EMBEDDED_CONFIG.format(output_dir=str(out_dir),
                                   dataset_path=str(unit_dir)),
            encoding="utf-8")
    cfg = util.load_config(str(config_path), context={"gpus": []})
    cfg.dataset.path = str(unit_dir)
    cfg.engine.gpus = []
    dataset_obj = core.Configurable.load_config_dict(cfg.dataset)
    task_cfg = cfg.task
    task_cfg.model.num_relation = dataset_obj.num_relation
    task_obj = core.Configurable.load_config_dict(task_cfg)
    train_set, valid_set, test_set = dataset_obj.split()
    task_obj.preprocess(train_set, valid_set, test_set)
    model = task_obj.model
    model.eval()
    fact_graph = task_obj.fact_graph
    inv_entity = dataset_obj.inv_entity_vocab

    def edges_of(subset):
        return [tuple(dataset_obj.graph.edge_list[i].tolist())
                for i in subset.indices]

    train2_edges = edges_of(train_set)
    valid_edges = edges_of(valid_set)
    test_edges = edges_of(test_set)
    rel_ids = {r for _, _, r in train2_edges}
    assert len(rel_ids) == 1, f"expected one train2 relation, got {rel_ids}"
    dis_gen_rel = next(iter(rel_ids))
    disease_idx = inv_entity[unit]
    test_tails = sorted(t for h, t, r in test_edges
                        if r == dis_gen_rel and h == disease_idx)
    assert len(test_tails) == len(test_edges), (
        f"test edges {len(test_edges)} but target-disease test tails "
        f"{len(test_tails)}; export does not match the completion design")
    train_pos = {t for h, t, r in train2_edges
                 if r == dis_gen_rel and h == disease_idx}
    valid_pos = {t for h, t, r in valid_edges
                 if r == dis_gen_rel and h == disease_idx}
    excluded = train_pos | valid_pos

    pinned_indices = [inv_entity[g] for g in pinned]
    h_index = torch.full((1, len(pinned)), disease_idx, dtype=torch.long)
    r_index = torch.full((1, len(pinned)), dis_gen_rel, dtype=torch.long)
    t_index = torch.tensor(pinned_indices, dtype=torch.long).unsqueeze(0)

    ckpt = torch.load(ckpt_path, map_location="cpu")
    model.load_state_dict(ckpt["model"])
    permute_relations(model, dataset_obj, torch)
    model.eval()
    with torch.no_grad():
        scores_t = model(fact_graph, h_index, t_index, r_index,
                         all_loss=None, metric=None)
    scores = scores_t[0].double().tolist()
    assert len(scores) == len(pinned)

    # Genome-wide filtered cross-check (same protocol as the original
    # evaluator): rank test tails among pinned genes excluding train2+valid
    # positives of the target disease.
    gw_positions = [i for i, g in enumerate(pinned_indices)
                    if g not in excluded]
    gw_sorted = sorted(gw_positions, key=lambda i: (-scores[i], pinned[i]))
    rank_of = {i: r1 for r1, i in enumerate(gw_sorted, start=1)}
    test_pos_set = set(test_tails)
    test_positions = [i for i, g in enumerate(pinned_indices)
                      if g in test_pos_set]
    gw_mrr = float(np.mean([1.0 / rank_of[i] for i in test_positions]))
    gw_hits10 = float(np.mean([1.0 if rank_of[i] <= 10 else 0.0
                               for i in test_positions]))
    print(f"{unit} genome-wide cross-check: test MRR {gw_mrr:.5f} "
          f"H@10 {gw_hits10:.5f} (n_test {len(test_positions)})", flush=True)

    safe = unit.replace(":", "__")
    dump = {"unit": safe, "checkpoint": str(ckpt_path),
            "ckpt_sha256": sha256_file(ckpt_path),
            "epoch": ckpt.get("epoch"),
            "pinned_order": "pinned_genes_17448.txt line order",
            "genomewide_test_mrr": gw_mrr,
            "genomewide_test_hits10": gw_hits10,
            "generated_at": time.strftime("%Y-%m-%dT%H:%M:%SZ",
                                          time.gmtime()),
            "scores": scores}
    dump_path = out_dir / f"{safe}__epoch_001.scores.json"
    dump_path.write_text(json.dumps(dump), encoding="utf-8")
    print(f"dumped score vector -> {dump_path}", flush=True)
    return dump_path


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path,
                    default=Path(os.environ.get("BENCH_WORK",
                                                REPO_ROOT / "work")))
    ap.add_argument("--downloads", type=Path,
                    default=Path(os.environ.get("BENCH_DOWNLOADS",
                                                REPO_ROOT / "downloads")))
    ap.add_argument("--unit", default=None,
                    help="mondo:0005180 or mondo:0004975 (mondo__ spelling "
                         "accepted); default both")
    ap.add_argument("--checkpoint", type=Path, default=None,
                    help="single-unit only; default "
                         "<work>/checkpoints/completion_noana/<unit>/epoch_001.pth")
    ap.add_argument("--exports", type=Path, default=None,
                    help="default <work>/temporal/completion_exports")
    ap.add_argument("--out-dir", type=Path, default=None,
                    help="default <work>/temporal/score_vectors")
    ap.add_argument("--biopathnet-dir", type=Path, default=None,
                    help="default <downloads>/BioPathNet")
    ap.add_argument("--config", type=Path, default=None,
                    help="BioPathNet solver YAML; default embedded frozen config")
    ap.add_argument("--pinned", type=Path,
                    default=REPO_ROOT / "artifacts" / "pinned_genes_17448.txt")
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args(argv)
    if args.unit:
        unit = args.unit.replace("__", ":")
        if unit not in UNITS:
            ap.error(f"unknown unit {args.unit}; expected one of {list(UNITS)}")
        units = [unit]
    else:
        if args.checkpoint:
            ap.error("--checkpoint needs a single --unit")
        units = list(UNITS)
    for unit in units:
        score_unit(unit, args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
