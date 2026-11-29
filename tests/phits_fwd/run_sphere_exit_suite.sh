#!/usr/bin/env bash
# Sphere exit-spectrum PHITS/SRTC suite (rustino void gate + 5 MeV electron Al sphere).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
source "$ROOT/scripts/phits_env.sh"
OUT="${OUT:-tests/comparisons/sphere_exit_spectrum}"
JOBS="${JOBS:-80}"
mkdir -p "$OUT"
cargo run --release --features geometry_3d -- compare-sphere-exit-spectrum \
  --suite \
  --output "$OUT" \
  --jobs "$JOBS" \
  "$@"
echo "Report: $OUT/sphere_exit_spectrum.md"
