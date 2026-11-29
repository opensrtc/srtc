#!/usr/bin/env bash
# Mirror ENDF-B-VIII.1 from bulk storage into repo data/reference/ for local dev.
#
# Source:  $SRTC_REFERENCE_DIR/endf/endf-b-viii.1/  (default: /mnt/storage/srtc-reference)
# Dest:    $ROOT/data/reference/endf/endf-b-viii.1/
#
# Usage:
#   ./scripts/sync_endf_default_to_root.sh          # one-shot rsync
#   ./scripts/sync_endf_default_to_root.sh --watch  # repeat every 5 minutes
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
STORAGE_REF="${SRTC_REFERENCE_DIR:-/mnt/storage/srtc-reference}"
SRC="$STORAGE_REF/endf/endf-b-viii.1"
DEST="$ROOT/data/reference/endf/endf-b-viii.1"
INTERVAL="${SRTC_ENDF_SYNC_INTERVAL_SEC:-300}"

sync_once() {
  if [[ ! -d "$SRC" ]]; then
    echo "Source not found: $SRC" >&2
    echo "Mount storage and start downloads first, or set SRTC_REFERENCE_DIR." >&2
    return 1
  fi

  mkdir -p "$DEST"
  rsync -a --info=stats2 "$SRC/" "$DEST/"
  echo "==> $(date -Is) synced ENDF-B-VIII.1 -> $DEST ($(du -sh "$DEST" | awk '{print $1}'))"
}

case "${1:-}" in
  --watch)
    while true; do
      sync_once || true
      sleep "$INTERVAL"
    done
    ;;
  -h | --help)
    cat <<EOF
Usage: $(basename "$0") [--watch]

One-shot or periodic rsync of ENDF-B-VIII.1 from bulk storage to:
  $DEST

Environment:
  SRTC_REFERENCE_DIR           Bulk reference root (default: /mnt/storage/srtc-reference)
  SRTC_ENDF_SYNC_INTERVAL_SEC  Watch interval (default: 300)
EOF
    ;;
  "")
    sync_once
    ;;
  *)
    echo "Unknown option: $1" >&2
    exit 1
    ;;
esac
