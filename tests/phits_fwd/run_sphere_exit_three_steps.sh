#!/usr/bin/env bash
# Three-step sphere exit validation (run in order):
#   1. Rustino void gate (escape fraction ≈ 1)
#   2. 5 MeV electron Al sphere radius sweep
#   3. Archive legacy slab electron PHITS forward sweep
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
# shellcheck source=/dev/null
source scripts/phits_env.sh

cargo build --release --features geometry_3d -p srtc-rs

OUT_BASE="tests/comparisons/sphere_exit_spectrum"
SRTC_HIST="${SRTC_HISTORIES:-5000}"
PHITS_MAXCAS="${PHITS_MAXCAS:-5000}"
JOBS="${JOBS:-80}"

run_compare() {
  "$ROOT/target/release/srtc" compare-sphere-exit-spectrum --jobs "$JOBS" "$@"
}

echo "=== Step 1: Rustino void gate (100 MeV proton, R=1 cm) ==="
run_compare \
  --rustino-void \
  --particle proton \
  --energy-mev 100 \
  --radius-cm 1.0 \
  --srtc-histories "$SRTC_HIST" \
  --phits-maxcas "$PHITS_MAXCAS" \
  --output "${OUT_BASE}/01_rustino_void"

echo "=== Step 2: 5 MeV electron Al radius sweep ==="
run_compare \
  --radius-sweep \
  --particle electron \
  --energy-mev 5 \
  --srtc-histories "$SRTC_HIST" \
  --phits-maxcas "$PHITS_MAXCAS" \
  --output "${OUT_BASE}/02_al_electron_5mev_radius_sweep"

echo "=== Step 3: Archive slab electron PHITS forward sweep ==="
ARCHIVE="tests/comparisons/archive/electron_phits_forward_slab_2026-06"
if [[ -d tests/comparisons/electron_phits_forward ]]; then
  mkdir -p tests/comparisons/archive
  if [[ ! -d "$ARCHIVE" ]]; then
    mv tests/comparisons/electron_phits_forward "$ARCHIVE"
  fi
  cat > "$ARCHIVE/ARCHIVED.md" <<'EOF'
# Archived: slab electron PHITS forward sweep

Superseded by isotropic point-source sphere exit spectrum validation
(`compare-sphere-exit-spectrum`, `tests/phits_fwd/run_sphere_exit_three_steps.sh`).

Slab dose-depth compares showed large PHITS vs SRTC metric mismatches (multigroup vs continuous).
EOF
  echo "Moved to $ARCHIVE"
else
  echo "No tests/comparisons/electron_phits_forward to archive (already moved?)"
fi

echo "=== Done ==="
