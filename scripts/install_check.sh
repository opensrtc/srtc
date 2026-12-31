#!/usr/bin/env bash
# Check an SRTC install: what scripts/install_linux.sh and scripts/install_mac.sh
# run as their last step, and what you can run any time afterwards.
#
#   ./scripts/install_check.sh                          # data/processed/jendl-5
#   ./scripts/install_check.sh --library endf-b-viii.1  # data/processed/endf-b-viii.1
#
# Checks:
#   1. The library reads `current`, every layer's content digest matches, and whether
#      it is the published library or another one (scripts/library_identity.py).
#   2. Reports whether the raw evaluations are on disk (needed only to ADD materials;
#      a downloaded library has none until you fetch them).
#   3. A short 1D forward run behind 1 g/cm2 of aluminium gives a physical dose
#      (0.065-0.088 rad/day; a seed fixture or a broken library lands far outside).
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

LIBRARY="jendl-5"
while [[ $# -gt 0 ]]; do
  case "$1" in
    --library) LIBRARY="$2"; shift 2 ;;
    --endf) shift ;;  # old spelling: the raw evaluations are now always checked
    -h|--help) sed -n '2,14p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "unknown option: $1 (see --help)" >&2; exit 2 ;;
  esac
done

say() { printf '\n==> %s\n' "$*"; }
die() { printf '\nerror: %s\n' "$*" >&2; exit 1; }

case "$LIBRARY" in
  jendl5|jendl) LIBRARY="jendl-5" ;;
  endf8|endf) LIBRARY="endf-b-viii.1" ;;
  tendl2025|tendl) LIBRARY="tendl-2025" ;;
esac
LIB_DIR="data/processed/$LIBRARY"
SRTC="$ROOT/target/release/srtc"
[[ -x "$SRTC" ]] || die "no srtc binary at $SRTC; the build did not finish (see the output above)"

say "Checking the physics library"
STATUS_JSON="$("$SRTC" data status --data-dir "$LIB_DIR" 2>/dev/null || echo '{}')"
read -r STATUS CONTENT CAN_REBUILD NMAT <<<"$(printf '%s' "$STATUS_JSON" | python3 -c '
import json, sys
try: d = json.load(sys.stdin)
except ValueError: d = {}
layers = d.get("layers") or []
content = "match" if layers and all(l.get("content") == "match" for l in layers) else "mismatch"
print(d.get("status", "unreadable"), content, "yes" if d.get("can_rebuild") else "no", end=" ")
try: print(len([m for m in open(sys.argv[1] + "/run_materials.txt").read().split(",") if m.strip()]))
except OSError: print(0)' "$LIB_DIR")"
echo "    $LIB_DIR: $STATUS (content digests: $CONTENT), $NMAT materials"
[[ "$STATUS" == "current" && "$CONTENT" == "match" ]] || die "the physics library is '$STATUS' (content $CONTENT), not current.
       $( [[ "$LIBRARY" == jendl-5 ]] && echo "Download it again: ./scripts/refresh_physics_data.sh --download --no-deploy
       or build it here:" || echo "Rebuild it:" ) ./scripts/fetch_physics_data.sh --library $LIBRARY"
if [[ "$LIBRARY" == jendl-5 ]]; then
  echo "    $(python3 scripts/library_identity.py --srtc "$SRTC" --dir "$LIB_DIR" || true)"
fi
echo "    raw $LIBRARY evaluations (to add materials): $CAN_REBUILD"
if [[ "$CAN_REBUILD" != "yes" ]]; then
  echo "    (fine for the materials installed; adding another first fetches them:"
  echo "     docs/DOWNLOADING_NUCLEAR_DATA.md)"
fi

say "Short 1D forward run (Al shield, Si detector, 1 g/cm2)"
LOG="$(mktemp "${TMPDIR:-/tmp}/srtc_install_check.XXXXXX")"
# The stock deck reads data/processed/jendl-5; point a copy at this library.
DECK_DIR="$(mktemp -d "${TMPDIR:-/tmp}/srtc_install_check.XXXXXX")"
DECK="$DECK_DIR/oltaris_al_si.toml"
sed -e "s#^data_dir *=.*#data_dir = \"$ROOT/$LIB_DIR\"#" \
    -e "s#\"\.\./\.\./#\"$ROOT/#g" examples/fwd_transport/oltaris_al_si.toml > "$DECK"
"$SRTC" run "$DECK" --depth-g-cm2 1.0 --histories 2000 --seed 1 \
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
rm -rf "$LOG" "$DECK_DIR"
say "Install check passed"
