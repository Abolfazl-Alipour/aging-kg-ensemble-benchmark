#!/bin/bash
# One-command reproduction. Usage:
#   ./reproduce.sh              paper-numbers reproduction: downloads, exports,
#                               released BioPathNet score vectors (no checkpoint
#                               download, no GNN inference), regenerated
#                               baselines/consensus/ensemble/temporal/published,
#                               exact compare gate
#   ./reproduce.sh --quick      verify released result files only, no downloads
#   ./reproduce.sh --stage NAME run one stage: env|download|exports|released|baselines|grade|consensus|ensemble|temporal|published|compare|controls
#   Optional GNN stages: checkpoints|inference|published-regen (not in default path)
# Stages are resumable: completed outputs are skipped. Set WORKERS=N for ensemble parallelism.
set -euo pipefail
cd "$(dirname "$0")"
ROOT="$PWD"
WORK="${BENCH_WORK:-$ROOT/work}"
DOWNLOADS="${BENCH_DOWNLOADS:-$ROOT/downloads}"
VENV="$ROOT/.venv-repro"
PY="$VENV/bin/python"
AVENV="$ROOT/.venv-analysis"
APY="$AVENV/bin/python"
WORKERS="${WORKERS:-2}"  # 8 GB RAM: 4 ensemble workers OOM
export BENCH_WORK="$WORK" BENCH_DOWNLOADS="$DOWNLOADS"
export BENCH_CHECKPOINT_PYTHON="$PY"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}" MKL_NUM_THREADS="${MKL_NUM_THREADS:-2}"
mkdir -p "$WORK/logs" "$DOWNLOADS"

log() { echo "[reproduce] $*"; }

ensure_uv() {
  if ! command -v uv >/dev/null 2>&1; then
    log "env: installing uv into .bootstrap"
    mkdir -p "$ROOT/.bootstrap/bin"
    curl -LsSf https://astral.sh/uv/install.sh | UV_INSTALL_DIR="$ROOT/.bootstrap/bin" INSTALLER_NO_MODIFY_PATH=1 sh
    export PATH="$ROOT/.bootstrap/bin:$PATH"
  fi
}

stage_env() {
  # Default paper-numbers path: one Python 3.12 analysis environment.
  # No PyTorch/TorchDrug, no checkpoint download, no GNN inference.
  if [ -x "$APY" ] && [ -f "$WORK/.env-analysis-done" ]; then log "env: skip"; return; fi
  ensure_uv
  uv python install 3.12
  [ -x "$APY" ] || uv venv --python 3.12 "$AVENV"
  uv pip install --python "$APY" -r requirements-analysis.txt
  "$APY" -c "import sklearn, numpy, scipy, pandas, polars; print('analysis env ok', sklearn.__version__, numpy.__version__, scipy.__version__)"
  touch "$WORK/.env-analysis-done"
}

stage_env_checkpoint() {
  # Optional: only for --stage checkpoints / inference / published-regen.
  if [ -x "$PY" ] && [ -f "$WORK/.env-checkpoint-done" ]; then log "env-checkpoint: skip"; return; fi
  ensure_uv
  uv python install 3.10
  [ -x "$PY" ] || uv venv --python 3.10 "$VENV"
  uv pip install --python "$PY" --index-url https://download.pytorch.org/whl/cpu "torch==2.0.1+cpu"
  uv pip install --python "$PY" --find-links https://data.pyg.org/whl/torch-2.0.0+cpu.html \
    "torch-scatter==2.1.1" "torch-cluster==1.6.3" "torch-sparse==0.6.18" "torch-spline-conv==1.2.2"
  uv pip install --python "$PY" -r requirements.txt -r requirements-checkpoint.txt
  "$PY" -c "import torch, torchdrug, polars, scipy, numpy; print('checkpoint env ok', torch.__version__, torchdrug.__version__, polars.__version__)"
  touch "$WORK/.env-checkpoint-done"
}

stage_download() {
  "$APY" scripts/download_sources.py --out "$DOWNLOADS" --only optimuskg,mondo
}

stage_exports() {
  "$APY" code/exports/build_exports.py --downloads "$DOWNLOADS" --work "$WORK"
}

stage_released() {
  # Released BioPathNet score vectors: the GNN itself is not reproduced
  # in the default path. Copy the 61 shipped vectors for grading.
  mkdir -p "$WORK/outputs/score_vectors"
  cp artifacts/score_vectors/*.npz "$WORK/outputs/score_vectors/"
  n=$(ls "$WORK/outputs/score_vectors"/*.npz | wc -l)
  log "released: $n BioPathNet score vectors"
  [ "$n" -eq 61 ]
}

stage_checkpoints() {
  stage_env_checkpoint
  bash scripts/download_checkpoints.sh
}

stage_baselines() {
  "$APY" code/regrade/regrade_grade.py baselines
}

stage_inference() {
  stage_env_checkpoint
  "$PY" scripts/download_sources.py --out "$DOWNLOADS" --only biopathnet
  BIOPATHNET_DIR="$DOWNLOADS/BioPathNet" "$PY" code/regrade/run_inference.py "$WORKERS"
}

stage_grade() {
  "$APY" code/regrade/regrade_grade.py grade
}

stage_consensus() {
  "$APY" code/consensus/recompute_consensus.py --root "$WORK" --output "$WORK/outputs/consensus_results.json"
}

stage_ensemble() {
  WORKERS="$WORKERS" "$APY" scripts/run_ensemble.py --workers "$WORKERS" --out "$WORK/outputs/ensemble_results.json"
}

stage_temporal() {
  "$APY" code/temporal_completion_clean/run_all.py --work "$WORK" --downloads "$DOWNLOADS"
}

stage_published() {
  "$APY" scripts/published_released.py
}

stage_published-regen() {
  stage_env_checkpoint
  "$PY" scripts/download_sources.py --out "$DOWNLOADS" --only biopathnet,txgnn,primekg
  "$PY" code/biopathnet_reanalysis/run_all.py --work "$WORK" --downloads "$DOWNLOADS"
}

stage_controls() {
  "$APY" code/controls/controls_audit.py --root "$WORK" --out "$WORK/outputs/controls" --workers "$WORKERS"
  "$APY" code/profile/run_indistinguishability.py --root "$WORK" --out "$WORK/outputs/profile"
  "$APY" code/donor/donor_audit.py --root "$WORK" --out "$WORK/outputs/donor"
}

stage_compare() {
  "$APY" scripts/compare_results.py --work "$WORK" --stage all
}

run_stage() {
  log "stage: $1"
  local t0=$SECONDS
  "stage_$1"
  log "stage $1 done in $((SECONDS - t0))s"
}

if [ "${1:-}" = "--quick" ]; then
  python3 scripts/verify_headline.py
  exit 0
fi
if [ "${1:-}" = "--stage" ]; then
  [ "$2" = "env" ] || stage_env
  run_stage "$2"
  exit 0
fi
T0=$SECONDS
for s in env download exports released; do
  run_stage "$s"
done
# Independent branches in parallel: ensemble (WORKERS processes) beside
# grade/consensus and temporal (ensemble needs regenerated baselines).
run_stage baselines
run_stage ensemble > "$WORK/logs/stage-ensemble.log" 2>&1 &
ENS_PID=$!
run_stage grade
run_stage consensus
run_stage published
if ! wait "$ENS_PID"; then
  cat "$WORK/logs/stage-ensemble.log"
  log "ensemble stage FAILED"
  exit 1
fi
tail -5 "$WORK/logs/stage-ensemble.log"
run_stage temporal
run_stage compare
log "PAPER-NUMBERS REPRODUCTION DONE in $((SECONDS - T0))s"
