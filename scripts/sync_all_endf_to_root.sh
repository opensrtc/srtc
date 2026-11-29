#!/usr/bin/env bash
# Mirror all IAEA ENDF libraries from bulk storage into data/reference/endf/.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SRC="${SRTC_REFERENCE_DIR:-/mnt/storage/srtc-reference}/endf"
DEST="$ROOT/data/reference/endf"

if [[ ! -d "$SRC" ]]; then
  echo "Source not found: $SRC" >&2
  exit 1
fi

mkdir -p "$DEST"
for lib in tendl-2025 jeff-4.0 jendl-5 endf-b-viii.1; do
  echo "==> syncing $lib"
  rsync -a --info=stats2 "$SRC/$lib/" "$DEST/$lib/"
done

echo "==> $(date -Is) all libraries synced to $DEST"
du -sh "$DEST"/*
