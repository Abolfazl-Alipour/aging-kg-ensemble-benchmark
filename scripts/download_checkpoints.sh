#!/bin/bash
# Download checkpoint release assets and verify hashes.
set -euo pipefail
REPO="${1:-Abolfazl-Alipour/aging-kg-ensemble-benchmark}"
TAG="${2:-v1.0}"
for f in checkpoints-wave1.tar.part00 checkpoints-wave1.tar.part01 checkpoints-wave2-secondary.tar checkpoints-shuffle.tar; do
  curl -L -o "$f" "https://github.com/$REPO/releases/download/$TAG/$f"
done
cat checkpoints-wave1.tar.part00 checkpoints-wave1.tar.part01 > checkpoints-wave1.tar
tar -xf checkpoints-wave1.tar; tar -xf checkpoints-wave2-secondary.tar; tar -xf checkpoints-shuffle.tar
sha256sum -c manifests/checkpoint_sha256.txt
