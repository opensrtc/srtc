#!/usr/bin/env bash
# Fresh-install test: install SRTC into an empty directory exactly as a new user
# would -- the platform's one-command installer (scripts/install_linux.sh or
# scripts/install_mac.sh) fed to bash on stdin, as `curl ... | bash` does -- then
# check that what it built actually works. Run it on each platform you support
# (Linux, macOS) before telling anyone "it builds".
#
#   ./scripts/fresh_install_test.sh                       # clone THIS checkout's HEAD
#   ./scripts/fresh_install_test.sh --repo https://github.com/opensrtc/srtc.git
#   ./scripts/fresh_install_test.sh --viewer --tests      # + web GUI, + lib unit tests
#   ./scripts/fresh_install_test.sh --dir /tmp/srtc-fresh --keep
#
# By default it clones the committed HEAD of the checkout it lives in (uncommitted
# edits are NOT tested; commit first), so it needs no network for the code. --repo
# tests what users actually get from GitHub. The clone gets its own target/ — the
# point is a cold build — so expect 10–30 minutes depending on the machine.
#
# Checks, in order (each step's log is in <dir>/logs/):
#   install    the installer: clone, packages, Rust, srtc build, the prebuilt
#              JENDL-5 library from the GitHub release, its own install check
#   data       `srtc data status` reports the library current, both layers
#   run-1d     the README's 1D example; dose at 1 g/cm² must be physical
#              (0.065–0.088 rad/day, measured 0.0761 — the seed fixture or a broken
#              library lands far outside)
#   mc3d       the README's 3D adjoint demo; detector dose > 0 with < 20% error
#   materials  a fast 1D + 3D transport check (scripts/check_materials.py --quick)
#              in six materials of the installed library, spread over light and
#              heavy elements, compounds and a gas
#   add        (--add-material <name>) `srtc data add-material` for a material the
#              library lacks: fetches the raw evaluations, builds it, and runs the
#              same transport check in it. Downloads raw data and rebuilds the 1D
#              layer, so it is slow; the scheduled CI run uses it
#   viewer     (--viewer) srtc-viewer serves /api/health with data_status current
#   tests      (--tests) cargo test --lib, the fast unit suite
#
# Exit status is 0 only if every step passed.
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
REPO="$HERE"
REF=""
DIR=""
KEEP=0
WITH_VIEWER=0
WITH_TESTS=0
ADD_MATERIAL=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --repo) REPO="$2"; shift 2 ;;
    --ref) REF="$2"; shift 2 ;;
    --dir) DIR="$2"; shift 2 ;;
    --keep) KEEP=1; shift ;;
    --viewer) WITH_VIEWER=1; shift ;;
    --tests) WITH_TESTS=1; shift ;;
    --add-material) ADD_MATERIAL="$2"; shift 2 ;;
    -h|--help) sed -n '2,38p' "$0"; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done

if [[ -z "$DIR" ]]; then
  DIR="$(mktemp -d "${TMPDIR:-/tmp}/srtc-fresh-XXXXXX")"
else
  [[ -e "$DIR" && -n "$(ls -A "$DIR" 2>/dev/null)" ]] && { echo "--dir $DIR is not empty" >&2; exit 2; }
  mkdir -p "$DIR"
fi
LOGS="$DIR/logs"
SRC="$DIR/srtc"
mkdir -p "$LOGS"

declare -a NAMES RESULTS TIMES NOTES
FAILED=0

# step <name> <command...>: run, time, log; record PASS/FAIL. The command's last
# stdout line (if any) becomes the note shown in the summary.
step() {
  local name="$1"; shift
  local log="$LOGS/$name.log" t0 t1 rc
  printf '==> %-10s ' "$name"
  t0=$(date +%s)
  "$@" >"$log" 2>&1
  rc=$?
  t1=$(date +%s)
  NAMES+=("$name"); TIMES+=("$(( t1 - t0 ))s")
  NOTES+=("$(grep -E '^(ok|FAIL):' "$log" | tail -1 | cut -c1-90)")
  if [[ $rc -eq 0 ]]; then
    RESULTS+=("PASS"); echo "PASS ($(( t1 - t0 ))s)"
  else
    RESULTS+=("FAIL"); FAILED=1; echo "FAIL ($(( t1 - t0 ))s) — see $log"
    tail -15 "$log" | sed 's/^/      /'
  fi
  return $rc
}

do_install() {
  local args=(--dir "$SRC" --repo "$REPO") installer
  [[ -n "$REF" ]] && args+=(--ref "$REF")
  [[ "$WITH_VIEWER" == 1 ]] && args+=(--viewer)
  if [[ "$(uname -s)" == "Darwin" ]]; then
    installer="$HERE/scripts/install_mac.sh"
    # A developer's own ~/.zprofile is not this test's to edit; a CI runner's is.
    [[ -z "${CI:-}" ]] && args+=(--no-profile)
  else
    installer="$HERE/scripts/install_linux.sh"
  fi
  # A clone of a local checkout has a filesystem path as its origin; point the
  # prebuilt-library download at the GitHub repo that checkout came from.
  if [[ -z "${SRTC_GITHUB_REPO:-}" && -d "$REPO/.git" ]]; then
    local url
    url="$(git -C "$REPO" remote get-url origin 2>/dev/null || true)"
    if [[ "$url" =~ github\.com[:/]([^/]+/[^/]+)$ ]]; then
      export SRTC_GITHUB_REPO="${BASH_REMATCH[1]%.git}"
    fi
  fi
  # On stdin, as `curl -fsSL .../install_<os>.sh | bash -s -- <args>` runs it: the
  # installer has no file of its own, so it takes the clone path.
  bash -s -- "${args[@]}" < "$installer" || return 1
  echo "ok: installed $(git -C "$SRC" rev-parse --short HEAD) from $REPO"
}

# macOS: the hdf5 crate and the binaries need the Homebrew keg.
mac_env() {
  if [[ "$(uname -s)" == "Darwin" ]] && command -v brew >/dev/null 2>&1; then
    HDF5_DIR="$(brew --prefix hdf5)"; export HDF5_DIR
    export DYLD_FALLBACK_LIBRARY_PATH="${HDF5_DIR}/lib:${DYLD_FALLBACK_LIBRARY_PATH:-}"
  fi
  export PATH="${HOME}/.cargo/bin:${PATH}"
}

do_data() {
  local json
  json="$("$SRC/target/release/srtc" data status --data-dir "$SRC/data/processed/jendl-5")" || return 1
  echo "$json"
  SRTC_STATUS_JSON="$json" python3 - <<'PY'
import json, os, sys
d = json.loads(os.environ["SRTC_STATUS_JSON"])
layers = {l["layer"]: l["status"] for l in d["layers"]}
if d["status"] != "current" or any(s != "current" for s in layers.values()):
    sys.exit(f"FAIL: library not current: overall={d['status']} {layers}")
print(f"ok: jendl-5 current ({d['expected_version']}), layers {layers}")
PY
}

do_run_1d() {
  local out
  out="$(cd "$SRC" && ./target/release/srtc run examples/fwd_transport/oltaris_al_si.toml \
          --depth-g-cm2 1.0 --histories 5000 --seed 1)" || return 1
  echo "$out"
  SRTC_RUN_OUT="$out" python3 - <<'PY'
import os, sys
lines = os.environ["SRTC_RUN_OUT"].splitlines()
hdr = next((i for i, l in enumerate(lines) if l.startswith("depth_g_cm2,")), None)
if hdr is None:
    sys.exit("FAIL: no dose table in the output")
cols = lines[hdr].split(","); vals = lines[hdr + 1].split(",")
dose = float(vals[cols.index("dose_rad_day")])
lo, hi = 0.065, 0.088
if not lo <= dose <= hi:
    sys.exit(f"FAIL: dose {dose:.4g} rad/day at 1 g/cm2 outside {lo}-{hi} (expected ~0.0761)")
print(f"ok: 1D dose {dose:.4g} rad/day at 1 g/cm2 (expected ~0.0761)")
PY
}

do_mc3d() {
  local out
  out="$(cd "$SRC" && ./target/release/srtc mc3d --config examples/mc3d_adjoint/mc3d_demo.toml 2>&1)" || { echo "$out"; return 1; }
  echo "$out"
  SRTC_RUN_OUT="$out" python3 - <<'PY'
import os, re, sys
m = re.findall(r"dose = ([0-9.eE+-]+) MeV/g \(±([0-9.]+)%\)", os.environ["SRTC_RUN_OUT"])
if not m:
    sys.exit("FAIL: no detector dose line in the mc3d output")
dose, err = float(m[-1][0]), float(m[-1][1])
if not (dose > 0 and err < 20):
    sys.exit(f"FAIL: detector dose {dose:.3g} MeV/g ±{err}%")
print(f"ok: 3D demo detector dose {dose:.3g} MeV/g per source (±{err}%)")
PY
}

# Materials the standard library holds, chosen to differ: a light compound, a
# polymer, a mid-Z metal, a high-Z metal, a semiconductor and a gas mixture.
CHECK_MATERIALS="water_liquid,kapton_polyimide_film,titanium,lead,germanium_high_purity,air_dry_near_sea_level"

do_materials() {
  ( cd "$SRC" && python3 scripts/check_materials.py --quick --materials "$CHECK_MATERIALS" ) || return 1
  echo "ok: transport runs in $(echo "$CHECK_MATERIALS" | tr ',' ' ' | wc -w | tr -d ' ') library materials"
}

do_add_material() {
  ( cd "$SRC" && ./target/release/srtc data add-material --materials "$ADD_MATERIAL" \
      && python3 scripts/check_materials.py --quick --materials "$ADD_MATERIAL" ) || return 1
  echo "ok: added '$ADD_MATERIAL' and transported through it"
}

do_viewer() {
  local port=$(( 20000 + RANDOM % 20000 )) pid health rc=1
  ( cd "$SRC" && SRTC_AUTH=off SRTC_WORK_DIR="$DIR/viewer-work" \
      ./target/release/srtc-viewer --host 127.0.0.1 --port "$port" --web-dir web/dist \
      --srtc-bin "$SRC/target/release/srtc" --data-dir "$SRC/data/processed/jendl-5" ) &
  pid=$!
  for _ in $(seq 1 60); do
    health="$(curl -fsS --max-time 2 "http://127.0.0.1:$port/api/health" 2>/dev/null)" && break
    sleep 1
  done
  kill "$pid" 2>/dev/null; wait "$pid" 2>/dev/null
  [[ -n "${health:-}" ]] || { echo "FAIL: srtc-viewer never answered /api/health on :$port"; return 1; }
  echo "$health"
  SRTC_HEALTH="$health" python3 - <<'PY' && rc=0
import json, os, sys
h = json.loads(os.environ["SRTC_HEALTH"])
if h.get("status") != "ok" or h.get("data_status") != "current":
    sys.exit(f"FAIL: health status={h.get('status')} data_status={h.get('data_status')}")
print(f"ok: viewer healthy, data_status current")
PY
  [[ -f "$SRC/web/dist/index.html" ]] || { echo "FAIL: web/dist/index.html missing"; return 1; }
  return $rc
}

do_tests() {
  ( cd "$SRC" && cargo test --release --features geometry_3d --lib ) || return 1
  echo "ok: lib unit tests pass"
}

echo "SRTC fresh-install test — $(uname -s) $(uname -m), into $DIR"
step install do_install
mac_env
if [[ -x "$SRC/target/release/srtc" ]]; then
  step data do_data
  step run-1d do_run_1d
  step mc3d do_mc3d
  step materials do_materials
  [[ -n "$ADD_MATERIAL" ]] && step add do_add_material
  [[ "$WITH_VIEWER" == 1 ]] && step viewer do_viewer
  [[ "$WITH_TESTS" == 1 ]] && step tests do_tests
fi

echo
echo "Summary ($(uname -s) $(uname -m)):"
for i in "${!NAMES[@]}"; do
  printf '  %-10s %-4s %7s  %s\n' "${NAMES[$i]}" "${RESULTS[$i]}" "${TIMES[$i]}" "${NOTES[$i]}"
done
if [[ "$FAILED" == 0 ]]; then
  echo "ALL PASSED"
  [[ "$KEEP" == 1 ]] || rm -rf "$DIR"
else
  echo "FAILED — logs kept in $LOGS"
fi
exit "$FAILED"
