#!/usr/bin/env bash
# Bring a physics library up to date with the cross-section code, then push it to
# the deployed stack.
#
# Why this exists: the digest that decides "current" is a hash of the cross-section
# SOURCES (scripts/data_version.sh — srtc-data/src, data/manifests, data/compendium,
# data/reference/isotopes.csv, data/reference/stopping, data/reference/hadron_he,
# data/reference/ion_frag). Any edit under those paths — including one that
# changes no physics, like adding a `pub use` — disowns every built library, and the
# viewer then refuses transport runs with a 409. Recovering meant remembering which
# of two commands rebuilds which half, in which order, and how to get the result
# into the container's volume. That is this script.
#
# The two layers are independently built and independently stale-able:
#
#   pointwise    hadronic.h5, em_*.h5, materials.h5   `srtc data process-run`
#                read by 1D forward MC
#   multigroup   multigroup_coupled.h5                `srtc data build-multigroup`
#                read by 3D forward MC and 3D adjoint MC
#
# Only what is actually behind gets rebuilt. `build-multigroup` merges by default and,
# against a stale stamp, declines to reuse the existing tables and rebuilds every
# material the file holds — so a small --materials set recovers a whole library, and
# passing run_materials.txt would be wrong (it records the POINTWISE material set).
#
# Usage:
#   scripts/refresh_physics_data.sh                  # rebuild stale layers, then reload the volume
#   scripts/refresh_physics_data.sh --check          # report only, change nothing
#   scripts/refresh_physics_data.sh --no-deploy      # rebuild locally, leave the stack alone
#   scripts/refresh_physics_data.sh --dir data/processed/jendl-5 --materials Al,Si,Fe
#
# Rebuilding reads the raw evaluations in data/reference/endf; fetch them first with
# scripts/fetch_evaluations.py (scripts/fetch_physics_data.sh does both, and is the
# way to build a library from scratch). SRTC publishes no prebuilt libraries: the
# --download / --archive / --full options that fetched them are gone, and say so.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

DIR="data/processed/jendl-5"
MATERIALS="Al,Si"
MATERIALS_GIVEN=0
CHECK_ONLY=0
DEPLOY=1

while [[ $# -gt 0 ]]; do
  case "$1" in
    --check) CHECK_ONLY=1; shift ;;
    --no-deploy) DEPLOY=0; shift ;;
    --download|--force|--full|--archive)
      echo "$1: SRTC no longer publishes prebuilt libraries; build one here with" >&2
      echo "    ./scripts/fetch_physics_data.sh [--full]   (see its --help)" >&2
      exit 2 ;;
    --dir) DIR="$2"; shift 2 ;;
    --materials) MATERIALS="$2"; MATERIALS_GIVEN=1; shift 2 ;;
    -h|--help) sed -n '2,/^set -euo/p' "$0" | sed '$d'; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done

SRTC="${SRTC_BIN:-target/release/srtc}"
if [[ ! -x "$SRTC" ]]; then
  echo "==> building $SRTC"
  cargo build --release
fi

# `srtc data status` is the single reading of the stamp — the viewer asks the same
# binary the same question, so operator and GUI can never disagree about what is stale.
status_json() { "$SRTC" data status --data-dir "$DIR"; }

# The JSON travels in the environment rather than on stdin, so each helper below
# can be a quoted heredoc — no shell/Python quoting to get wrong.
export SRTC_STATUS_JSON
SRTC_STATUS_JSON="$(status_json)"

report() {
  python3 - <<'PY'
import json, os
d = json.loads(os.environ["SRTC_STATUS_JSON"])
print(f"physics library : {d['data_dir']}")
print(f"expects         : {d['expected_version']}")
print(f"overall         : {d['status']}")
for l in d["layers"]:
    found = l["found_version"] or "-"
    print(f"  {l['layer']:<11} {l['status']:<10} {found:<18} ({l['read_by']})")
PY
}
report

# Which layers need work. Empty output means nothing to do.
STALE_LAYERS="$(python3 - <<'PY'
import json, os
d = json.loads(os.environ["SRTC_STATUS_JSON"])
print(" ".join(l["layer"] for l in d["layers"] if l["status"] in ("stale", "unstamped", "absent")))
PY
)"

if [[ -z "$STALE_LAYERS" ]]; then
  echo "==> already current; nothing to rebuild"
else
  echo "==> stale layer(s): $STALE_LAYERS"
fi

if [[ "$CHECK_ONLY" == 1 ]]; then
  exit 0
fi

# Rebuild into a STAGING copy and swap it in only once it reads current. Building in
# place truncated em_stopping.h5 to 0 bytes on 2026-11-28 when another process held
# the library open (HDF5 file lock, errno 11): a failed or concurrent rebuild must
# never leave the directory a running viewer or test reads half-written.
LIVE_DIR="$DIR"
if [[ -n "$STALE_LAYERS" ]]; then
  STAGE_DIR="$(dirname "$LIVE_DIR")/.$(basename "$LIVE_DIR").building-$$"
  rm -rf "$STAGE_DIR"
  if [[ -d "$LIVE_DIR" ]]; then cp -a "$LIVE_DIR" "$STAGE_DIR"; else mkdir -p "$STAGE_DIR"; fi
  trap 'rm -rf "${STAGE_DIR:-}"' EXIT
  DIR="$STAGE_DIR"
  echo "==> building in staging copy $STAGE_DIR"
fi

# Pointwise first: `build-multigroup` synthesizes from the pointwise HDF5 in the same
# directory, so rebuilding multigroup against tables that are about to be replaced
# would produce a library whose two halves came from different evaluations.
if [[ " $STALE_LAYERS " == *" pointwise "* ]]; then
  # `process-run` REPLACES the pointwise set with exactly --materials. Every
  # material it leaves out falls back to a 4-point synthesized placeholder, and
  # `build-multigroup` then synthesizes those materials from the placeholder too.
  # So without an explicit --materials, rebuild what the library already holds
  # (run_materials.txt, compendium ids) plus Al,Si. Defaulting to Al,Si alone
  # silently stripped Fe/W/Cu/polyethylene to placeholders on 2026-11-25.
  POINTWISE_MATERIALS="$MATERIALS"
  if [[ "$MATERIALS_GIVEN" == 0 && -s "$DIR/run_materials.txt" ]]; then
    POINTWISE_MATERIALS="$(python3 - "$DIR/run_materials.txt" "$MATERIALS" <<'PY'
import csv, sys
ids = [i for i in open(sys.argv[1]).read().strip().split(",") if i]
slug = {r["id"]: r["slug"] for r in csv.DictReader(open("data/compendium/materials.csv"))}
missing = [i for i in ids if i not in slug]
if missing:
    sys.exit(f"run_materials.txt names ids not in the compendium: {missing}")
names = [slug[i] for i in ids] + sys.argv[2].split(",")
seen, out = set(), []
for n in names:
    if n.lower() not in seen:
        seen.add(n.lower()); out.append(n)
print(",".join(out))
PY
)"
  fi
  echo "==> rebuilding pointwise layer (materials: $POINTWISE_MATERIALS)"
  "$SRTC" data process-run --materials "$POINTWISE_MATERIALS" --out "$DIR"
fi
if [[ " $STALE_LAYERS " == *" multigroup "* ]]; then
  echo "==> rebuilding multigroup layer (merging; a stale stamp rebuilds every material present)"
  "$SRTC" data build-multigroup --materials "$MATERIALS" --out "$DIR"
fi

if [[ -n "$STALE_LAYERS" ]]; then
  echo "==> after rebuild:"
  SRTC_STATUS_JSON="$(status_json)"
  report
  python3 - <<'PY'
import json, os, sys
d = json.loads(os.environ["SRTC_STATUS_JSON"])
if d["status"] != "current":
    sys.exit("rebuild did not bring the library current — see the layer states above "
             "(the live library was not touched)")
PY
  # Swap: the old directory is kept beside it, the staged one takes its name.
  if [[ -e "$LIVE_DIR" ]]; then
    KEEP="${LIVE_DIR}.replaced-$(date +%Y%m%d-%H%M%S)"
    mv "$LIVE_DIR" "$KEEP"
    echo "==> previous library kept as $KEEP"
  fi
  mv "$STAGE_DIR" "$LIVE_DIR"
  STAGE_DIR=""
  DIR="$LIVE_DIR"
  echo "==> installed the rebuilt library into $LIVE_DIR"
fi

if [[ "$DEPLOY" == 0 ]]; then
  echo "==> --no-deploy: the compose volume still holds the old libraries"
  exit 0
fi

if ! docker compose ps >/dev/null 2>&1; then
  echo "==> no compose stack here; skipping the volume reload"
  exit 0
fi

# The container cannot do this for itself: its image carries the built libraries but
# not the source checkout the synthesis reads, so `data/compendium/materials.csv` is
# missing and every in-container rebuild fails. Copying the host-built tree in is the
# supported path, and `cp -a` carries the stamp that makes the server trust it.
echo "==> reloading the srtc-data volume from data/processed"
docker compose --profile init rm -f data-init >/dev/null 2>&1 || true
docker compose --profile init up data-init

if SRTC_HEALTH_JSON="$(curl -fsS --max-time 10 http://localhost:8080/api/health 2>/dev/null)"; then
  export SRTC_HEALTH_JSON
  python3 - <<'PY'
import json, os
h = json.loads(os.environ["SRTC_HEALTH_JSON"])
print(f"==> deployed stack reports: data_status={h.get('data_status')} version={h.get('data_version')}")
PY
else
  echo "==> could not reach http://localhost:8080/api/health; check 'docker compose ps'" >&2
fi
