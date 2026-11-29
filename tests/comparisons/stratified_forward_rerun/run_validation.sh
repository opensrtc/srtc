#!/usr/bin/env bash
# Stratified AP9 forward validation (partial re-run; cluster PHITS archived).
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"
OUT="$(cd "$(dirname "$0")" && pwd)"
PHITS_SH="${PHITS_SH:-${SRTC_PHITS_BIN:-phits.sh}}"   # resolved on PATH when unset
JOBS="${PHITS_JOBS:-${SRTC_JOBS:-$(nproc)}}"
MODE="${1:---srtc-only}"

cd "$ROOT"

case "$MODE" in
  --summarize-only)
    python3 "$OUT/summarize_stratified_rerun.py" --root "$OUT"
    exit 0
    ;;
  --srtc-only)
    echo "Note: cluster PHITS decks were removed; rerunning SRTC-only steps + summarize."
    ;;
  *)
    echo "Usage: $0 [--srtc-only|--summarize-only]" >&2
    echo "  Full cluster PHITS re-run is no longer supported (archived under $OUT)." >&2
    exit 1
    ;;
esac

echo "=== 1. Rustino preflight (zero-σ weighting gate) ==="
cargo test --release --features geometry_3d --test rustino_gate -- --nocapture 2>&1 | tee "$OUT/rustino_gate.log"

echo "=== 2. Rustino forward 1D/3D + PHITS void sphere (mono reference) ==="
cargo run --release --features geometry_3d -- compare-rustino-forward-1d-3d \
  --output "$OUT/rustino_forward_1d_3d" \
  --depths-mm 0.1,1,10 \
  --phits-sh "$PHITS_SH" \
  2>&1 | tee "$OUT/rustino_forward_compare.log"

echo "=== 3. SRTC forward 1D/3D (IRENE AP9/AE9) ==="
cargo run --release --features geometry_3d -- compare-forward-1d-3d \
  --output "$OUT/forward_1d_3d" \
  --jobs "$JOBS" \
  2>&1 | tee "$OUT/forward_1d_3d.log"

echo "=== 4. Summarize (includes archived cluster PHITS compare) ==="
python3 "$OUT/summarize_stratified_rerun.py" --root "$OUT"

echo "Done. Results in $OUT/"
