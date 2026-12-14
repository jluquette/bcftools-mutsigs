#!/usr/bin/env bash
# Download and build a pinned bcftools release into ./bcftools-src
# Usage: scripts/get-bcftools.sh [VERSION]
set -euo pipefail
VER=${1:-1.25}
DEST=${DEST:-bcftools-src}
if [ -x "$DEST/bcftools" ]; then echo "$DEST already built"; exit 0; fi
tmp=$(mktemp -d)
curl -fsSL -o "$tmp/bcftools.tar.bz2" "https://github.com/samtools/bcftools/releases/download/$VER/bcftools-$VER.tar.bz2"
tar -xjf "$tmp/bcftools.tar.bz2" -C "$tmp"
rm -rf "$DEST"; mv "$tmp/bcftools-$VER" "$DEST"; rm -rf "$tmp"
cd "$DEST"
./configure --disable-libcurl --disable-gcs --disable-s3 >/dev/null
make -j"$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 2)" bcftools
