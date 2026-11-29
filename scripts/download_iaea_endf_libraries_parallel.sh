#!/usr/bin/env bash
# Start all IAEA ENDF library mirrors in parallel (background).
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
REF="${SRTC_REFERENCE_DIR:-$ROOT/data/reference}"
LOG_DIR="$REF/.download-logs"
mkdir -p "$LOG_DIR"

LIBS=(tendl-2025 jeff-4.0 jendl-5 endf-b-viii.1)

for lib in "${LIBS[@]}"; do
  nohup "$ROOT/scripts/download_iaea_endf_libraries.sh" "$lib" \
    > "$LOG_DIR/${lib}.nohup" 2>&1 &
  echo "started $lib (pid $!) — tail -f $LOG_DIR/${lib}.log"
done

echo
echo "Monitor: tail -f $LOG_DIR/*.log"
echo "Disk:    watch -n 30 du -sh $REF/endf/*"
