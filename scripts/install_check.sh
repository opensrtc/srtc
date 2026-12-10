#!/usr/bin/env bash
# Check an SRTC install: what scripts/install_linux.sh and scripts/install_mac.sh
# run as their last step, and what you can run any time afterwards.
#
#   ./scripts/install_check.sh           # library current, short 1D run
#   ./scripts/install_check.sh --endf    # ... and the raw evaluations are present
#
# Checks:
#   1. data/processed/jendl-5 reads `current`, every layer's content digest matches.
#   2. A short 1D forward run behind 1 g/cm2 of aluminium gives a physical dose
#      (0.065-0.088 rad/day; a seed fixture or a broken library lands far outside).
#   3. With --endf, the raw evaluations needed to build a material are on disk.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

WITH_ENDF=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --endf) WITH_ENDF=1; shift ;;
    -h|--help) sed -n '2,13p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "unknown option: $1 (see --help)" >&2; exit 2 ;;
  esac
done

say() { printf '\n==> %s\n' "$*"; }
die() { printf '\nerror: %s\n' "$*" >&2; exit 1; }

SRTC="$ROOT/target/release/srtc"
[[ -x "$SRTC" ]] || die "no srtc binary at $SRTC; the build did not finish (see the output above)"

say "Checking the physics library"
STATUS_JSON="$("$SRTC" data status --data-dir data/processed/jendl-5 2>/dev/null || echo '{}')"
read -r STATUS CONTENT CAN_REBUILD NMAT <<<"$(printf '%s' "$STATUS_JSON" | python3 -c '
import json, sys
try: d = json.load(sys.stdin)
except ValueError: d = {}
layers = d.get("layers") or []
content = "match" if layers and all(l.get("content") == "match" for l in layers) else "mismatch"
print(d.get("status", "unreadable"), content, "yes" if d.get("can_rebuild") else "no", end=" ")
try: print(len([m for m in open("data/processed/jendl-5/run_materials.txt").read().split(",") if m.strip()]))
except OSError: print(0)')"
echo "    data/processed/jendl-5: $STATUS (content digests: $CONTENT), $NMAT materials"
[[ "$STATUS" == "current" && "$CONTENT" == "match" ]] || die "the physics library is '$STATUS' (content $CONTENT), not current.
       Re-run ./scripts/refresh_physics_data.sh --download --no-deploy, or see the output above."
echo "    raw JENDL-5 evaluations (needed only to build materials): $CAN_REBUILD"
if [[ "$WITH_ENDF" == 1 && "$CAN_REBUILD" != "yes" ]]; then
  die "the raw JENDL-5 evaluations are missing from data/reference/endf/jendl-5.
       Run ./scripts/fetch_endf_elements.sh --all."
fi

say "Short 1D forward run (Al shield, Si detector, 1 g/cm2)"
LOG="$(mktemp "${TMPDIR:-/tmp}/srtc_install_check.XXXXXX")"
"$SRTC" run examples/fwd_transport/oltaris_al_si.toml --depth-g-cm2 1.0 --histories 2000 --seed 1 \
    > "$LOG" 2>&1 || { tail -20 "$LOG"; die "the 1D run failed (log: $LOG)"; }
SRTC_RUN_LOG="$LOG" python3 - <<'PY' || die "the 1D run gave an unphysical dose (log: $LOG)"
import os, sys
lines = open(os.environ["SRTC_RUN_LOG"]).read().splitlines()
hdr = next((i for i, l in enumerate(lines) if l.startswith("depth_g_cm2,")), None)
if hdr is None:
    sys.exit("    no dose table in the output")
cols = lines[hdr].split(","); vals = lines[hdr + 1].split(",")
dose = float(vals[cols.index("dose_rad_day")])
if not 0.065 <= dose <= 0.088:
    sys.exit(f"    dose {dose:.4g} rad/day, expected ~0.076")
print(f"    dose {dose:.4g} rad/day behind 1 g/cm2 Al (expected ~0.076)")
PY
rm -f "$LOG"
say "Install check passed"
