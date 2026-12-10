#!/usr/bin/env bash
# Build a real physics library from evaluated nuclear data, in one command.
#
# WHY THIS EXISTS
#
# `cargo build` populates data/processed/ from the CSV seeds in data/xs_sample/.
# Those seeds are an engineering fixture so the build pipeline has something to
# run on; cross sections taken from them are not physics, and `srtc` says so
# loudly before transporting on them. This script replaces them with tables
# synthesized from evaluated data.
#
# It downloads a small JENDL-5 subset from the IAEA Nuclear Data Services (a
# handful of MB, ~1 minute on a normal connection), then builds both layers of a
# library:
#
#   pointwise   hadronic.h5, em_*.h5, materials.h5   -> read by the 1D forward MC
#   multigroup  multigroup_coupled.h5                -> read by 3D forward + adjoint
#
# Evaluated data is NOT redistributed by this repository; this fetches it from
# the evaluator's own mirror. Cite the evaluation in anything you publish --
# see THIRD_PARTY.md.
#
# Usage:
#   ./scripts/fetch_physics_data.sh                  # Al, Si, Fe (runs every example)
#   ./scripts/fetch_physics_data.sh --materials Al,Si,Iron,Tungsten
#   ./scripts/fetch_physics_data.sh --check          # report, change nothing
#
# For the complete multi-library mirror (~32 GB) see
# scripts/download_iaea_endf_libraries.sh and data/reference/README.md.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

OUT="${SRTC_DATA_DIR:-data/processed/jendl-5}"
SRTC_BIN="${SRTC_BIN:-./target/release/srtc}"
# Default set: Al and Si drive every committed example and most regressions; Fe
# is the secondary-neutron reference material. Tungsten and the compounds are
# opt-in because each needs its own ENDF evaluations.
MATERIALS="Al,Si,Iron"
CHECK=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --materials) MATERIALS="$2"; shift 2 ;;
    --out)       OUT="$2"; shift 2 ;;
    --check)     CHECK=1; shift ;;
    -h|--help)   sed -n '2,31p' "$0"; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done

say() { printf '==> %s\n' "$*"; }
die() { printf 'error: %s\n' "$*" >&2; exit 1; }

report() {
  printf '\n'
  say "library: ${OUT}"
  if [[ -f "${OUT}/hadronic.h5" ]]; then
    printf '    pointwise   present (%s)\n' "$(du -h "${OUT}/hadronic.h5" | cut -f1)"
  else
    printf '    pointwise   MISSING\n'
  fi
  if [[ -f "${OUT}/multigroup_coupled.h5" ]]; then
    printf '    multigroup  present (%s)\n' "$(du -h "${OUT}/multigroup_coupled.h5" | cut -f1)"
  else
    printf '    multigroup  MISSING\n'
  fi
  if [[ -f "${OUT}/pointwise_provider.toml" ]]; then
    printf '    provider    %s\n' \
      "$(grep -E '^pointwise_provider' "${OUT}/pointwise_provider.toml" | cut -d'"' -f2)"
  else
    printf '    provider    not recorded\n'
  fi
  if [[ -x "${SRTC_BIN}" ]]; then
    printf '\n'
    "${SRTC_BIN}" data status --data-dir "${OUT}" 2>/dev/null || true
  fi
}

if [[ "$CHECK" == "1" ]]; then
  report
  exit 0
fi

if [[ ! -x "${SRTC_BIN}" ]]; then
  say "building the srtc binary first (SRTC_SKIP_DATA_BUILD=1, so no seed build)"
  SRTC_SKIP_DATA_BUILD=1 cargo build --release --features geometry_3d \
    || die "cargo build failed; see README.md for the system packages (libhdf5-dev)"
fi
[[ -x "${SRTC_BIN}" ]] || die "no srtc binary at ${SRTC_BIN} (set SRTC_BIN)"

# Every element when the per-element release is reachable (any material then
# builds), else the 50-file CI subset (only materials of H B C O Al Si Fe Cu W).
say "fetching raw evaluations (every element, else the minimal JENDL-5 subset)"
./scripts/fetch_endf_elements.sh --all || ./scripts/ci_fetch_endf_minimal.sh

# Build in a STAGING copy and swap it in only once it reads current: both builders
# merge with what the library already holds, so on an existing library they also
# rebuild its other materials -- and one whose elements this store lacks (304
# stainless needs Mn, Cr, Ni, ... beyond the minimal subset) fails part way. A
# failed or interrupted build must never leave the live library half-written
# (refresh_physics_data.sh does the same).
LIVE="${OUT}"
STAGE="$(dirname "$LIVE")/.$(basename "$LIVE").building-$$"
rm -rf "$STAGE"
if [[ -d "$LIVE" ]]; then cp -a "$LIVE" "$STAGE"; else mkdir -p "$STAGE"; fi
trap 'rm -rf "${STAGE:-}"' EXIT

say "building the pointwise layer for ${MATERIALS} (1D forward MC reads this)"
"${SRTC_BIN}" data process-run --materials "${MATERIALS}" --out "${STAGE}" --library jendl5 \
  || die "pointwise build failed; ${LIVE} was not touched"

say "building the multigroup layer for ${MATERIALS} (3D forward + adjoint read this)"
"${SRTC_BIN}" data build-multigroup --materials "${MATERIALS}" --out "${STAGE}" \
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
  say "previous library kept as $KEEP"
fi
mv "$STAGE" "$LIVE"
STAGE=""

report
printf '\n'
say "done. Try it:"
printf '    %s run examples/fwd_transport/oltaris_al_si.toml --depth-g-cm2 1.0 --histories 100000 --seed 1\n' \
  "${SRTC_BIN}"
printf '\nTo add a material later, re-run with --materials; the multigroup build merges\nby default, so nothing already built is lost.\n'
