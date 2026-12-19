#!/bin/bash
# Download checkpoint release assets into $BENCH_WORK/checkpoint-assets
# (resumable), verify SHA-256, concatenate split archives in order, extract
# into $BENCH_WORK/checkpoints (yielding persist/checkpoints_*/*.pth), and
# verify every checkpoint against manifests/checkpoint_sha256.txt.
# $BENCH_WORK defaults to <repo>/work. Rerunning skips verified assets.
# Usage: download_checkpoints.sh [owner/repo] [release-tag]
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
WORK="${BENCH_WORK:-$REPO_DIR/work}"
ASSETS="$WORK/checkpoint-assets"
DEST="$WORK/checkpoints"
REPO="${1:-Abolfazl-Alipour/aging-kg-ensemble-benchmark}"
TAG="${2:-v1.0}"
RELEASE_MANIFEST="$REPO_DIR/manifests/checkpoint_release_sha256.txt"
CHECKPOINT_MANIFEST="$REPO_DIR/manifests/checkpoint_sha256.txt"

mkdir -p "$ASSETS" "$DEST"

sha256_of() {
  if command -v sha256sum >/dev/null 2>&1; then
    sha256sum "$1" | awk '{print $1}'
  else
    shasum -a 256 "$1" | awk '{print $1}'
  fi
}
sha256_check() { # run inside the directory the manifest paths are relative to
  if command -v sha256sum >/dev/null 2>&1; then
    sha256sum -c "$1"
  else
    shasum -a 256 -c "$1"
  fi
}
expected_sha() { # file name -> hash from the in-repo release manifest, or empty
  awk -v f="$1" '$2 == f {print $1}' "$RELEASE_MANIFEST"
}

FILES="checkpoints-wave1.tar.part000 checkpoints-wave1.tar.part001 checkpoints-wave1.tar.part002 checkpoints-wave1.tar.part003 checkpoints-wave1.tar.part004 checkpoints-wave1.tar.part005 checkpoints-wave1.tar.part006 checkpoints-wave1.tar.part007 checkpoints-wave2-secondary.tar.part000 checkpoints-wave2-secondary.tar.part001 checkpoints-wave2-secondary.tar.part002 checkpoints-wave2-secondary.tar.part003 checkpoints-shuffle.tar checkpoints-completion.tar SHA256SUMS-release.txt"

for f in $FILES; do
  want="$(expected_sha "$f")"
  if [ -n "$want" ] && [ -f "$ASSETS/$f" ] && [ "$(sha256_of "$ASSETS/$f")" = "$want" ]; then
    echo "[checkpoints] skip verified $f"
    continue
  fi
  echo "[checkpoints] downloading $f"
  # -C - resumes a partial file; a completed file can make curl fail with a
  # range error, which the hash check below then settles. The small
  # SHA256SUMS file has no manifest hash of its own, so fetch it fresh
  # without resume instead.
  RESUME="-C -"
  [ "$f" = "SHA256SUMS-release.txt" ] && RESUME=""
  if ! curl -fL $RESUME --retry 5 --retry-delay 5 \
        -o "$ASSETS/$f" \
        "https://github.com/$REPO/releases/download/$TAG/$f"; then
    if [ -z "$want" ] || [ ! -f "$ASSETS/$f" ] || [ "$(sha256_of "$ASSETS/$f")" != "$want" ]; then
      echo "[checkpoints] ERROR: download failed for $f" >&2
      exit 1
    fi
    echo "[checkpoints] $f already complete (hash verified)"
  fi
  if [ -n "$want" ] && [ "$(sha256_of "$ASSETS/$f")" != "$want" ]; then
    echo "[checkpoints] ERROR: SHA-256 mismatch for $f; delete $ASSETS/$f and rerun" >&2
    exit 1
  fi
done

# Verify release assets against both the downloaded and in-repo manifests.
(cd "$ASSETS" && sha256_check SHA256SUMS-release.txt)
(cd "$ASSETS" && sha256_check "$RELEASE_MANIFEST")

cat "$ASSETS"/checkpoints-wave1.tar.part000 "$ASSETS"/checkpoints-wave1.tar.part001 \
    "$ASSETS"/checkpoints-wave1.tar.part002 "$ASSETS"/checkpoints-wave1.tar.part003 \
    "$ASSETS"/checkpoints-wave1.tar.part004 "$ASSETS"/checkpoints-wave1.tar.part005 \
    "$ASSETS"/checkpoints-wave1.tar.part006 "$ASSETS"/checkpoints-wave1.tar.part007 \
    > "$ASSETS/checkpoints-wave1.tar"
cat "$ASSETS"/checkpoints-wave2-secondary.tar.part000 \
    "$ASSETS"/checkpoints-wave2-secondary.tar.part001 \
    "$ASSETS"/checkpoints-wave2-secondary.tar.part002 \
    "$ASSETS"/checkpoints-wave2-secondary.tar.part003 \
    > "$ASSETS/checkpoints-wave2-secondary.tar"

tar --no-same-owner -xf "$ASSETS/checkpoints-wave1.tar" -C "$DEST"
tar --no-same-owner -xf "$ASSETS/checkpoints-wave2-secondary.tar" -C "$DEST"
tar --no-same-owner -xf "$ASSETS/checkpoints-shuffle.tar" -C "$DEST"
tar --no-same-owner -xf "$ASSETS/checkpoints-completion.tar" -C "$DEST"

# Manifest paths are persist/... relative to $BENCH_WORK/checkpoints.
(cd "$DEST" && sha256_check "$CHECKPOINT_MANIFEST")
echo "[checkpoints] done: $DEST/persist"
