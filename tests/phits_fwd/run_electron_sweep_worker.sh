#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
source "$ROOT/scripts/phits_env.sh"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
OUT="${OUT:-tests/comparisons/electron_phits_forward}"
JOBS="${JOBS:-80}"
SRTC_HIST="${SRTC_HISTORIES:-5000}"
EXTRA=()
if [[ "${SKIP_PHITS:-0}" == "1" ]]; then
  EXTRA+=(--skip-phits)
fi
if [[ "${SKIP_SRTC:-0}" == "1" ]]; then
  EXTRA+=(--skip-srtc)
fi
mkdir -p "$OUT"
echo "Worker start $(date -Is) OUT=$OUT JOBS=$JOBS SRTC_HIST=$SRTC_HIST OMP=$OMP_NUM_THREADS EXTRA=${EXTRA[*]:-none}"
exec cargo run --release --features geometry_3d -- compare-electron-phits-forward \
  --phits-fwd tests/phits_fwd \
  --output "$OUT" \
  --jobs "$JOBS" \
  --srtc-histories "$SRTC_HIST" \
  "${EXTRA[@]}" \
  "$@"
