#!/usr/bin/env bash
# 5 MeV electron Al thickness sweep: PHITS + SRTC forward compare (brems photons).
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"

# shellcheck disable=SC1091
source "$ROOT/scripts/phits_env.sh"

OUT="${OUT:-tests/comparisons/electron_phits_forward}"
JOBS="${JOBS:-80}"

cargo build --release --features geometry_3d

cargo run --release --features geometry_3d -- compare-electron-phits-forward \
  --phits-fwd tests/phits_fwd \
  --output "$OUT" \
  --jobs "$JOBS" \
  "$@"

echo "Report: $OUT/electron_phits_forward.md"
