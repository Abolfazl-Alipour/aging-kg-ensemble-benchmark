#!/bin/bash
# One-command reproduction. Usage:
#   ./reproduce.sh              full reproduction (downloads, exports, inference, all analyses, compare)
#   ./reproduce.sh --quick      verify released result files only, no downloads
#   ./reproduce.sh --stage NAME run one stage: env|download|exports|checkpoints|baselines|inference|grade|consensus|ensemble|temporal|published|controls|compare
# Stages are resumable: completed outputs are skipped. Set WORKERS=N for inference parallelism.
set -euo pipefail
cd "$(dirname "$0")"
ROOT="$PWD"
WORK="${BENCH_WORK:-$ROOT/work}"
DOWNLOADS="${BENCH_DOWNLOADS:-$ROOT/downloads}"
VENV="$ROOT/.venv-repro"
PY="$VENV/bin/python"
AVENV="$ROOT/.venv-analysis"
APY="$AVENV/bin/python"
WORKERS="${WORKERS:-2}"
export BENCH_WORK="$WORK" BENCH_DOWNLOADS="$DOWNLOADS"
export BENCH_CHECKPOINT_PYTHON="$PY"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}" MKL_NUM_THREADS="${MKL_NUM_THREADS:-2}"
mkdir -p "$WORK/logs" "$DOWNLOADS"

log() { echo "[reproduce] $*"; }

stage_env() {
  if [ -x "$PY" ] && [ -x "$APY" ] && [ -f "$WORK/.env-done-v2" ]; then log "env: skip"; return; fi
  if ! command -v uv >/dev/null 2>&1; then
    log "env: installing uv into .bootstrap"
    mkdir -p "$ROOT/.bootstrap/bin"
    curl -LsSf https://astral.sh/uv/install.sh | UV_INSTALL_DIR="$ROOT/.bootstrap/bin" INSTALLER_NO_MODIFY_PATH=1 sh
    export PATH="$ROOT/.bootstrap/bin:$PATH"
  fi
  uv python install 3.10
  [ -x "$PY" ] || uv venv --python 3.10 "$VENV"
  uv pip install --python "$PY" --index-url https://download.pytorch.org/whl/cpu "torch==2.0.1+cpu"
  uv pip install --python "$PY" --find-links https://data.pyg.org/whl/torch-2.0.0+cpu.html \
    "torch-scatter==2.1.1" "torch-cluster==1.6.3" "torch-sparse==0.6.18" "torch-spline-conv==1.2.2"
  uv pip install --python "$PY" -r requirements.txt -r requirements-checkpoint.txt
  "$PY" -c "import torch, torchdrug, polars, scipy, numpy; print('checkpoint env ok', torch.__version__, torchdrug.__version__, polars.__version__)"
  # Analysis env: Python 3.12 + scikit-learn 1.9.1, which the ensemble
  # and temporal gradient boosting need for exact paper numbers.
  uv python install 3.12
  [ -x "$APY" ] || uv venv --python 3.12 "$AVENV"
  uv pip install --python "$APY" -r requirements-analysis.txt
  "$APY" -c "import sklearn, numpy, scipy, pandas, polars; print('analysis env ok', sklearn.__version__, numpy.__version__, scipy.__version__)"
  touch "$WORK/.env-done-v2"
}

stage_download() {
  "$PY" scripts/download_sources.py --out "$DOWNLOADS" --only optimuskg,mondo,biopathnet,txgnn,primekg
}

stage_exports() {
  "$PY" code/exports/build_exports.py --downloads "$DOWNLOADS" --work "$WORK"
}

stage_checkpoints() {
  bash scripts/download_checkpoints.sh
}

stage_baselines() {
  "$PY" code/regrade/regrade_grade.py baselines
}

stage_inference() {
  BIOPATHNET_DIR="$DOWNLOADS/BioPathNet" "$PY" code/regrade/run_inference.py "$WORKERS"
}

stage_grade() {
  "$PY" code/regrade/regrade_grade.py grade
}

stage_consensus() {
  "$PY" code/consensus/recompute_consensus.py --root "$WORK" --output "$WORK/outputs/consensus_results.json"
}

stage_ensemble() {
  WORKERS="$WORKERS" "$APY" scripts/run_ensemble.py --workers "$WORKERS" --out "$WORK/outputs/ensemble_results.json"
}

stage_temporal() {
  BIOPATHNET_DIR="$DOWNLOADS/BioPathNet" "$APY" code/temporal_completion_clean/run_all.py --work "$WORK" --downloads "$DOWNLOADS" --require-checkpoints
}

stage_published() {
  "$PY" code/biopathnet_reanalysis/run_all.py --work "$WORK" --downloads "$DOWNLOADS"
}

stage_controls() {
  "$APY" code/controls/controls_audit.py --root "$WORK" --out "$WORK/outputs/controls" --workers "$WORKERS"
  "$APY" code/profile/run_indistinguishability.py --root "$WORK" --out "$WORK/outputs/profile"
  "$APY" code/donor/donor_audit.py --root "$WORK" --out "$WORK/outputs/donor"
}

stage_compare() {
  "$PY" scripts/compare_results.py --work "$WORK" --stage all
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
for s in env download exports checkpoints baselines inference grade consensus ensemble temporal published compare; do
  run_stage "$s"
done
log "FULL REPRODUCTION DONE in $((SECONDS - T0))s"
