#!/bin/bash
# Sweep aluminum shell thickness in 1mm increments for dose-depth
# curve generation, using gen_deck.py to build a fresh, consistently
# importance-graded deck for each thickness.
#
# Usage: ./run_sweep.sh [start_mm] [end_mm] [step_mm]
#   defaults: 0 to 50mm in 1mm steps
#
# This assumes `phits` is on PATH and invocable as: phits <input file>
# Adjust PHITS_BIN below if your install uses a different launcher.

set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
# shellcheck disable=SC1091
source "$ROOT/scripts/phits_env.sh"

PHITS_BIN="${PHITS_SH:-phits}"
GEN_SCRIPT="phits_gen.py"
OUTDIR="runs"

START_MM="${1:-0}"
END_MM="${2:-50}"
STEP_MM="${3:-1}"

# Importance-grading knobs, passed through to gen_deck.py. See
# gen_deck.py --help for full descriptions. --auto-scale-al-sub
# keeps thin sweep points (e.g. 1mm) from being over-split relative
# to --min-al-sub-thickness-cm.
N_VOID_SHELLS=4
N_AL_SUB=6
MIN_AL_SUB_THICKNESS_CM=0.05
MAXCAS=1000000
MAXBCH=10

mkdir -p "$OUTDIR"

for mm in $(seq "$START_MM" "$STEP_MM" "$END_MM"); do
    talu_cm=$(python3 -c "print(${mm}/10.0)")
    run_dir="${OUTDIR}/talu_${mm}mm"
    mkdir -p "$run_dir"

    python3 "$GEN_SCRIPT" \
        --talu "$talu_cm" \
        --n-void-shells "$N_VOID_SHELLS" \
        --n-al-sub "$N_AL_SUB" \
        --auto-scale-al-sub \
        --min-al-sub-thickness-cm "$MIN_AL_SUB_THICKNESS_CM" \
        --maxcas "$MAXCAS" \
        --maxbch "$MAXBCH" \
        --out "${run_dir}/deck.inp"

    echo "=== Running talu = ${mm} mm (${talu_cm} cm) ==="
    (cd "$run_dir" && "$PHITS_BIN" deck.inp > phits_stdout.log 2>&1) || {
        echo "PHITS run failed for talu=${mm}mm, see ${run_dir}/phits_stdout.log"
        continue
    }
done

echo "Sweep complete. Results in ${OUTDIR}/talu_*mm/"
echo "Next: extract dose_Si_talu_*.out from each run dir and assemble the dose-depth curve."
