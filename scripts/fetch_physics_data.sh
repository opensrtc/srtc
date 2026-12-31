#!/usr/bin/env bash
# Build a physics library on this machine, from evaluated nuclear data downloaded
# from the evaluator's own server. One command; the installer runs it.
#
#   1. scripts/fetch_evaluations.py fetches the raw evaluations into
#      data/reference/endf (checksum-pinned; a no-op once they are there). For
#      JENDL-5, the default, it asks you to download a few files in a web browser,
#      because JAEA's server refuses scripted downloads.
#   2. `srtc data process-run` and `srtc data build-multigroup` build both layers:
#        pointwise   hadronic.h5, em_*.h5, materials.h5  -> read by the 1D forward MC
#        multigroup  multigroup_coupled.h5               -> read by 3D forward + adjoint
#
# This is how to BUILD a library. The installers instead download the one prebuilt
# library SRTC publishes (charged particles, standard set:
# scripts/refresh_physics_data.sh --download); everything else is built here. Cite
# the evaluation in anything you publish; data/reference/endf/SOURCES.md says how.
#
# Two kinds of library:
#   charged-only (default for a new library) protons, electrons, photons and light
#        ions on evaluated data; neutrons made by proton reactions are NOT
#        transported, so their dose is not counted -- about 0.2% of trapped-proton
#        dose behind 10 g/cm2 Al, 2.5% behind 50 -- and neutron sources are refused.
#        JENDL-5 needs 4 browser downloads instead of 11, and no 4.4 GB neutron file.
#   --neutrons  adds evaluated neutron transport: for neutron environments, thick
#        or hydrogen-rich shielding, neutron SEE / displacement damage. What the
#        validation suite runs on.
# An existing library keeps its kind unless --neutrons / --charged-only says
# otherwise; changing it rebuilds every material it holds.
#
# Usage:
#   ./scripts/fetch_physics_data.sh                        # JENDL-5, standard set
#   ./scripts/fetch_physics_data.sh --neutrons             # ... with neutron transport
#   ./scripts/fetch_physics_data.sh --full                 # every compendium material
#   ./scripts/fetch_physics_data.sh --materials Kapton,Titanium
#   ./scripts/fetch_physics_data.sh --set ci               # data/library_sets/ci.txt
#   ./scripts/fetch_physics_data.sh --library endf-b-viii.1   # fully automatic download
#   ./scripts/fetch_physics_data.sh --downloads /media/usb    # where browser downloads are
#   ./scripts/fetch_physics_data.sh --check                # report, change nothing
#
# Libraries: jendl-5 (default; what SRTC is validated on), and EXPERIMENTAL
# endf-b-viii.1 / tendl-2025: downloaded automatically, but not validated -- SRTC
# cannot yet read the R-matrix-limited resonances of 16 ENDF/B-VIII.1 neutron files
# (Si, Cu, W, Fe-54/57, ...), and ENDF/B proton reaction results are further from
# Geant4 than JENDL-5's (30 MeV p in Al: 0.84). Use JENDL-5 for results.
# Each builds into data/processed/<library> unless --out says otherwise.
#
# The standard set (data/library_sets/standard.txt, 79 materials) takes about 20
# minutes on a 32-core workstation and correspondingly longer on a laptop; --full
# (411 materials) about 80 minutes there. Parallel jobs are capped by memory, so a
# smaller machine is slower but does not run out of RAM. Add a material later in a
# minute or two: ./target/release/srtc data add-material --materials <name>
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

LIBRARY="jendl-5"
OUT=""
SRTC_BIN="${SRTC_BIN:-./target/release/srtc}"
SET="standard"
MATERIALS=""
CHECK=0
NEUTRONS=""
FETCH_ARGS=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    --library)   LIBRARY="$2"; shift 2 ;;
    --materials) MATERIALS="$2"; SET=""; shift 2 ;;
    --set)       SET="$2"; MATERIALS=""; shift 2 ;;
    --full)      SET="full"; MATERIALS=""; shift ;;
    --out)       OUT="$2"; shift 2 ;;
    --downloads) FETCH_ARGS+=(--downloads "$2"); shift 2 ;;
    --no-wait)   FETCH_ARGS+=(--no-wait); shift ;;
    --check)     CHECK=1; shift ;;
    --neutrons)  NEUTRONS=yes; shift ;;
    --charged-only) NEUTRONS=no; shift ;;
    -h|--help)   sed -n '2,/^set -euo/p' "$0" | sed '$d'; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done

say() { printf '==> %s\n' "$*"; }
die() { printf 'error: %s\n' "$*" >&2; exit 1; }

case "$LIBRARY" in
  jendl-5|jendl5|jendl)        LIBRARY="jendl-5";       SELECTION="jendl5" ;;
  endf-b-viii.1|endf8|endf)    LIBRARY="endf-b-viii.1"; SELECTION="endf8" ;;
  tendl-2025|tendl2025|tendl)  LIBRARY="tendl-2025";    SELECTION="tendl2025" ;;
  *) die "unknown --library $LIBRARY (jendl-5, endf-b-viii.1 or tendl-2025)" ;;
esac
OUT="${OUT:-${SRTC_DATA_DIR:-data/processed/$LIBRARY}}"
if [[ "$LIBRARY" != jendl-5 && "$CHECK" == 0 ]]; then
  printf 'WARNING: %s is EXPERIMENTAL in SRTC and not validated (see --help); use jendl-5\n         for results. Continuing.\n' "$LIBRARY" >&2
fi

# The kind of library already at OUT (none / yes / no), and the kind to build.
EXISTING=none
if [[ -f "$OUT/pointwise_provider.toml" ]]; then
  if grep -qE '^[[:space:]]*neutron_data[[:space:]]*=[[:space:]]*"omitted"' "$OUT/pointwise_provider.toml"; then
    EXISTING=no
  else
    EXISTING=yes
  fi
fi
if [[ -z "$NEUTRONS" ]]; then
  if [[ "$EXISTING" == none ]]; then NEUTRONS=no; else NEUTRONS="$EXISTING"; fi
fi
SWITCH=0
[[ "$EXISTING" != none && "$EXISTING" != "$NEUTRONS" ]] && SWITCH=1
# Merging into a library whose files changed after they were built would stamp the
# damage as good, so that one is rebuilt from scratch too. (11 = damaged)
DAMAGED=0
if [[ "$EXISTING" != none && -x "$SRTC_BIN" ]]; then
  rc=0
  python3 scripts/library_identity.py --srtc "$SRTC_BIN" --dir "$OUT" >/dev/null 2>&1 || rc=$?
  [[ "$rc" == 11 ]] && { DAMAGED=1; SWITCH=1; }
fi
NEUTRON_ARGS=()
[[ "$NEUTRONS" == no ]] && NEUTRON_ARGS=(--charged-only)
KEPT=""
if [[ "$SWITCH" == 1 && -f "$OUT/run_materials.txt" ]]; then
  # Changing kind rebuilds from scratch, so every material the library holds
  # comes along (run_materials.txt records compendium ids; the builders take slugs).
  KEPT="$(python3 - "$OUT/run_materials.txt" <<'PY'
import csv, sys
ids = {s.strip() for s in open(sys.argv[1]).read().split(",") if s.strip()}
rows = csv.DictReader(open("data/compendium/materials.csv"))
print(",".join(r["slug"] for r in rows if r["id"] in ids))
PY
)"
fi

if [[ -z "$MATERIALS" ]]; then
  if [[ "$SET" == full ]]; then
    MATERIALS="$(python3 -c 'import csv,sys; print(",".join(r["slug"] for r in csv.DictReader(open("data/compendium/materials.csv"))))')"
  else
    [[ -f "data/library_sets/$SET.txt" ]] || die "no material set data/library_sets/$SET.txt"
    MATERIALS="$(grep -v '^#' "data/library_sets/$SET.txt" | sed '/^[[:space:]]*$/d' | paste -sd, -)"
  fi
fi
if [[ -n "$KEPT" ]]; then
  MATERIALS="$(tr ',' '\n' <<<"${MATERIALS},${KEPT}" | awk 'NF && !seen[$0]++' | paste -sd, -)"
fi
N_MATERIALS="$(tr ',' '\n' <<<"$MATERIALS" | grep -c .)"

if [[ "$CHECK" == 1 ]]; then
  python3 scripts/fetch_evaluations.py --library "$LIBRARY" --materials "$MATERIALS" ${NEUTRON_ARGS[@]+"${NEUTRON_ARGS[@]}"} --check || true
  if [[ -x "$SRTC_BIN" ]]; then "$SRTC_BIN" data status --data-dir "$OUT" 2>/dev/null || true; fi
  exit 0
fi

if [[ ! -x "${SRTC_BIN}" ]]; then
  say "building the srtc binary first"
  SRTC_SKIP_DATA_BUILD=1 cargo build --release --features geometry_3d --bin srtc \
    || die "cargo build failed; see README.md for the system packages (libhdf5-dev)"
fi

# The binary stamps the library with the source version baked into it. One older
# than the sources (a pull that re-pinned an evaluation, without a cargo build)
# would stamp the new data with the old version, and the next build of srtc would
# refuse it. Build with a binary that matches the sources.
if SOURCES="$(./scripts/data_version.sh 2>/dev/null)"; then
  BAKED="$("$SRTC_BIN" data status --data-dir "${OUT}" 2>/dev/null \
    | python3 -c 'import json,sys; print(json.load(sys.stdin).get("expected_version",""))' 2>/dev/null || true)"
  if [[ -n "$BAKED" && "$BAKED" != "$SOURCES" ]]; then
    if [[ "$SRTC_BIN" == ./target/release/srtc ]]; then
      say "the srtc binary predates the cross-section sources ($BAKED, sources $SOURCES); rebuilding it"
      SRTC_SKIP_DATA_BUILD=1 cargo build --release --features geometry_3d --bin srtc \
        || die "cargo build failed"
    else
      die "$SRTC_BIN was built from cross-section sources $BAKED, but this checkout is $SOURCES; rebuild it"
    fi
  fi
fi

# 1. Raw evaluations, from the evaluator. Exit 4 = some isotope is in no library
#    (reported above; its element is built from the rest), which is not fatal.
say "raw evaluations: $LIBRARY (data/reference/endf)"
rc=0
python3 scripts/fetch_evaluations.py --library "$LIBRARY" --materials "$MATERIALS" \
  ${NEUTRON_ARGS[@]+"${NEUTRON_ARGS[@]}"} ${FETCH_ARGS[@]+"${FETCH_ARGS[@]}"} || rc=$?
case "$rc" in
  0|4) ;;
  3) die "the browser downloads above are still needed; run this again once they have finished" ;;
  *) die "the raw evaluations could not be fetched (see above)" ;;
esac

# 2. Parallel jobs: every core, capped so the build stays inside memory (the 3D
#    build peaks near 0.5 GB per job, the 1D one near 0.7 GB on the full set).
if [[ -r /proc/meminfo ]]; then
  MEM_GB=$(( $(awk '/MemTotal/ {print $2}' /proc/meminfo) / 1024 / 1024 ))
  NCPU=$(nproc)
else
  MEM_GB=$(( $(sysctl -n hw.memsize) / 1024 / 1024 / 1024 ))
  NCPU=$(sysctl -n hw.ncpu)
fi
JOBS=$(( (MEM_GB - 2) * 2 / 3 ))
(( JOBS < 1 )) && JOBS=1
(( JOBS > NCPU )) && JOBS=$NCPU
(( JOBS > 32 )) && JOBS=32
export SRTC_DATA_JOBS="$JOBS"

# Build in a STAGING copy and swap it in only once it reads current: a failed or
# interrupted build never leaves the live library half-written.
LIVE="${OUT}"
STAGE="$(dirname "$LIVE")/.$(basename "$LIVE").building-$$"
rm -rf "$STAGE"
mkdir -p "$(dirname "$LIVE")"
if [[ "$SWITCH" == 1 ]]; then
  # A charged-only and a full library cannot be merged: rebuild every material
  # the live one holds, in the new kind, from scratch.
  [[ "$DAMAGED" == 1 ]] && say "$LIVE is damaged; rebuilding every material in it from scratch"
  say "$LIVE is $([[ $EXISTING == yes ]] && echo 'a full library' || echo 'charged-only'); rebuilding it $([[ $NEUTRONS == yes ]] && echo 'with neutrons' || echo 'charged-only')"
  mkdir -p "$STAGE"
elif [[ -d "$LIVE" ]]; then cp -a "$LIVE" "$STAGE"; else mkdir -p "$STAGE"; fi
trap 'rm -rf "${STAGE:-}"' EXIT

say "building $N_MATERIALS material(s) from $LIBRARY into $LIVE ($JOBS parallel jobs, ${MEM_GB} GB RAM)"
say "pointwise layer (1D forward MC reads this)"
"${SRTC_BIN}" data process-run --materials "${MATERIALS}" --out "${STAGE}" --library "$SELECTION" \
  ${NEUTRON_ARGS[@]+"${NEUTRON_ARGS[@]}"} \
  || die "pointwise build failed; ${LIVE} was not touched"

say "multigroup layer (3D forward + adjoint read this)"
"${SRTC_BIN}" --jobs "$JOBS" data build-multigroup --materials "${MATERIALS}" --out "${STAGE}" --library "$SELECTION" \
  ${NEUTRON_ARGS[@]+"${NEUTRON_ARGS[@]}"} \
  || die "multigroup build failed; ${LIVE} was not touched"

SRTC_STATUS_JSON="$("${SRTC_BIN}" data status --data-dir "$STAGE")" python3 - <<'PY' \
  || die "the rebuilt library does not read current; ${LIVE} was not touched"
import json, os, sys
d = json.loads(os.environ["SRTC_STATUS_JSON"])
sys.exit(0 if d["status"] == "current" and all(l.get("content") == "match" for l in d["layers"]) else 1)
PY
if [[ -e "$LIVE" ]]; then
  KEEP="${LIVE}.replaced-$(date +%Y%m%d-%H%M%S)"
  mv "$LIVE" "$KEEP"
  say "previous library kept as $KEEP (delete it once you are happy with the new one)"
fi
mv "$STAGE" "$LIVE"
STAGE=""

say "done: $LIVE ($(du -sh "$LIVE" | cut -f1), $([[ $NEUTRONS == yes ]] && echo 'with neutron transport' || echo 'charged particles only; --neutrons adds neutron transport'))"
if [[ "$LIBRARY" != jendl-5 ]]; then
  printf '\nThe examples read data/processed/jendl-5; point a deck at this library with\n    data_dir = "%s"\n' "$LIVE"
fi
printf 'Add a material later: %s data add-material --materials <name> --out %s\n' "$SRTC_BIN" "$LIVE"
