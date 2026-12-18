#!/bin/bash
# Download checkpoint release assets, verify hashes, concatenate split archives in order, and extract.
set -euo pipefail
REPO="${1:-Abolfazl-Alipour/aging-kg-ensemble-benchmark}"
TAG="${2:-v1.0}"
for f in checkpoints-wave1.tar.part000 checkpoints-wave1.tar.part001 checkpoints-wave1.tar.part002 checkpoints-wave1.tar.part003 checkpoints-wave1.tar.part004 checkpoints-wave1.tar.part005 checkpoints-wave1.tar.part006 checkpoints-wave1.tar.part007 checkpoints-wave2-secondary.tar.part000 checkpoints-wave2-secondary.tar.part001 checkpoints-wave2-secondary.tar.part002 checkpoints-wave2-secondary.tar.part003 checkpoints-shuffle.tar SHA256SUMS-release.txt; do
  curl -fL -o "$f" "https://github.com/$REPO/releases/download/$TAG/$f"
done
sha256sum -c SHA256SUMS-release.txt
cat checkpoints-wave1.tar.part000 checkpoints-wave1.tar.part001 checkpoints-wave1.tar.part002 checkpoints-wave1.tar.part003 checkpoints-wave1.tar.part004 checkpoints-wave1.tar.part005 checkpoints-wave1.tar.part006 checkpoints-wave1.tar.part007 > checkpoints-wave1.tar
cat checkpoints-wave2-secondary.tar.part000 checkpoints-wave2-secondary.tar.part001 checkpoints-wave2-secondary.tar.part002 checkpoints-wave2-secondary.tar.part003 > checkpoints-wave2-secondary.tar
tar -xf checkpoints-wave1.tar
tar -xf checkpoints-wave2-secondary.tar
tar -xf checkpoints-shuffle.tar
sha256sum -c manifests/checkpoint_sha256.txt
