#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# build_mac.sh — one-shot macOS setup for SRTC GUI development.
#
# Installs toolchain + build deps (Homebrew), builds the release `srtc` binary
# and the 3D-CSG web viewer frontend, seeds runtime physics tables, and launches
# the browser workflow GUI so you can iterate on the interface.
#
# The DEFAULT run is fast and fully offline-capable after deps install: it uses
# the seed/fixture-derived HDF5 tables that `cargo build` bakes into
# data/processed/, which are enough to drive every GUI tab (geometry, raytrace,
# adjoint MC). Point the viewer at that dir (this script does so automatically).
#
# Evaluated nuclear-data libraries (ENDF-B-VIII.1, JENDL-5, TENDL-2025, JEFF-4.0)
# are large multi-GB IAEA mirrors and are only needed for high-fidelity physics,
# not GUI work — fetch + rebuild them with --full-data when you want them.
#
# Geant4 (the optional adjoint reference engine) can be installed with --geant4;
# PHITS is NOT installable here and is intentionally left out.
#
# Usage:
#   ./build_mac.sh                 # deps + build + web + seed data + launch GUI
#   ./build_mac.sh --full-data     # also mirror ENDF/JENDL/TENDL/JEFF + rebuild MG
#   ./build_mac.sh --geant4        # also brew-install Geant4 + build adjoint engine
#   ./build_mac.sh --no-web        # skip the frontend (npm) build
#   ./build_mac.sh --no-run        # build only; don't launch the viewer
#   ./build_mac.sh --port 9000     # viewer port (default 8080)
#   ./build_mac.sh --deps-only     # install deps + set env, then stop
#   ./build_mac.sh -h | --help
# ---------------------------------------------------------------------------
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

# ---- options ---------------------------------------------------------------
FULL_DATA=0
WITH_GEANT4=0
BUILD_WEB=1
DO_RUN=1
DEPS_ONLY=0
PORT=8080
HOST="127.0.0.1"
LIBRARY="composite"          # used only with --full-data

usage() { sed -n '2,38p' "$0"; }

while [[ $# -gt 0 ]]; do
  case "$1" in
    --full-data) FULL_DATA=1 ;;
    --geant4)    WITH_GEANT4=1 ;;
    --no-web)    BUILD_WEB=0 ;;
    --no-run)    DO_RUN=0 ;;
    --deps-only) DEPS_ONLY=1 ;;
    --port)      PORT="${2:?--port needs a value}"; shift ;;
    --host)      HOST="${2:?--host needs a value}"; shift ;;
    --library)   LIBRARY="${2:?--library needs a value}"; shift ;;
    -h|--help)   usage; exit 0 ;;
    *) echo "unknown arg: $1 (see --help)" >&2; exit 2 ;;
  esac
  shift
done

say()  { printf '\n\033[1;36m==> %s\033[0m\n' "$*"; }
warn() { printf '\033[1;33mwarning: %s\033[0m\n' "$*" >&2; }
die()  { printf '\033[1;31merror: %s\033[0m\n' "$*" >&2; exit 1; }

[[ "$(uname -s)" == "Darwin" ]] || die "this script targets macOS; on Linux use scripts/bootstrap_linux.sh"

# ---- Homebrew --------------------------------------------------------------
if ! command -v brew >/dev/null 2>&1; then
  say "Homebrew not found — installing"
  /bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"
  # Make brew available in this shell (Apple Silicon vs Intel prefixes).
  for p in /opt/homebrew/bin/brew /usr/local/bin/brew; do
    [[ -x "$p" ]] && eval "$("$p" shellenv)" && break
  done
fi
command -v brew >/dev/null 2>&1 || die "Homebrew still not on PATH; open a new shell and re-run"
BREW_PREFIX="$(brew --prefix)"

# ---- build dependencies ----------------------------------------------------
say "Installing build dependencies via Homebrew"
BREW_PKGS=(hdf5 pkg-config cmake wget)
[[ "$BUILD_WEB" == 1 ]] && BREW_PKGS+=(node)
for pkg in "${BREW_PKGS[@]}"; do
  if brew list --versions "$pkg" >/dev/null 2>&1; then
    echo "    ok   $pkg"
  else
    echo "    brew install $pkg"
    brew install "$pkg"
  fi
done

# ---- Rust toolchain --------------------------------------------------------
if ! command -v cargo >/dev/null 2>&1; then
  say "Rust toolchain not found — installing via rustup"
  curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --default-toolchain stable
  # shellcheck disable=SC1091
  source "${HOME}/.cargo/env"
fi
command -v cargo >/dev/null 2>&1 || die "cargo not on PATH; run 'source \$HOME/.cargo/env' and re-run"

# ---- HDF5 build/link env (the hdf5 crate needs to find the keg) ------------
HDF5_PREFIX="$(brew --prefix hdf5)"
export HDF5_DIR="$HDF5_PREFIX"
export PKG_CONFIG_PATH="${HDF5_PREFIX}/lib/pkgconfig:${BREW_PREFIX}/lib/pkgconfig:${PKG_CONFIG_PATH:-}"
# Runtime dylib resolution for the built binaries (harmless if rpath already set).
export DYLD_FALLBACK_LIBRARY_PATH="${HDF5_PREFIX}/lib:${BREW_PREFIX}/lib:${DYLD_FALLBACK_LIBRARY_PATH:-}"
say "HDF5 from $HDF5_PREFIX (HDF5_DIR set)"

# ---- optional: Geant4 ------------------------------------------------------
G4_ENV=""
if [[ "$WITH_GEANT4" == 1 ]]; then
  say "Installing Geant4 via Homebrew (this can take a while + downloads datasets)"
  if ! brew list --versions geant4 >/dev/null 2>&1; then
    brew install geant4
  fi
  # brew ships a geant4.sh env script that exports the dataset paths.
  for cand in "$(brew --prefix geant4 2>/dev/null)/bin/geant4.sh" \
              "$(brew --prefix)/bin/geant4.sh"; do
    [[ -f "$cand" ]] && G4_ENV="$cand" && break
  done
  [[ -n "$G4_ENV" ]] && say "Geant4 env: $G4_ENV" || warn "geant4.sh not found; runtime datasets may be unset"
fi

if [[ "$DEPS_ONLY" == 1 ]]; then
  say "Dependencies installed (--deps-only). Re-run without the flag to build."
  exit 0
fi

# ---- build srtc (release, 3D) ----------------------------------------------
# `cargo build` runs build.rs, which synthesizes data/processed/*.h5 (incl.
# multigroup_coupled.h5) from the committed seed/fixture tables — no downloads.
say "Building srtc release binary (features: geometry_3d)"
cargo build --release --features geometry_3d

SRTC_BIN="$ROOT/target/release/srtc"
[[ -x "$SRTC_BIN" ]] || die "build reported success but $SRTC_BIN is missing"

say "Smoke test: srtc --version"
"$SRTC_BIN" --version || warn "version probe failed (non-fatal)"

# ---- build viewer backend + frontend --------------------------------------
say "Building srtc-viewer backend (release)"
cargo build --release -p viewer-server --bin srtc-viewer

if [[ "$BUILD_WEB" == 1 ]]; then
  say "Building web frontend (web/dist)"
  ( cd web && npm install && npm run build )
else
  warn "skipping frontend build (--no-web); viewer will 404 on the UI unless web/dist exists"
fi

# ---- optional: evaluated nuclear-data libraries ----------------------------
# Runtime data dir the viewer's Adjoint tab reads. Default to the seed-built
# data/processed (always present after cargo build). --full-data upgrades a
# per-library tree under data/processed/jendl-5 from real evaluated data.
DATA_DIR="$ROOT/data/processed"
if [[ "$FULL_DATA" == 1 ]]; then
  say "Mirroring evaluated libraries (ENDF-B-VIII.1, JENDL-5, TENDL-2025, JEFF-4.0)"
  warn "these are multi-GB IAEA mirrors; download can take a long time"
  "$ROOT/scripts/download_iaea_endf_libraries.sh" all

  DATA_DIR="$ROOT/data/processed/jendl-5"
  JOBS="$(sysctl -n hw.ncpu 2>/dev/null || echo 4)"
  say "Building evaluated pointwise + multigroup libraries (--library $LIBRARY, jobs $JOBS)"
  "$SRTC_BIN" data process-run    --materials Al,Si,Fe,W --out "$DATA_DIR" --library "$LIBRARY"
  "$SRTC_BIN" --jobs "$JOBS" data build-multigroup \
      --materials Al,Si,Fe,W --out "$DATA_DIR" --library "$LIBRARY"
fi
say "Physics data dir for the GUI: $DATA_DIR"

# ---- optional: build the Geant4 adjoint reference engine -------------------
G4_BIN=""
if [[ "$WITH_GEANT4" == 1 ]]; then
  say "Building Geant4 adjoint example (exampleRMC01)"
  if [[ -n "$G4_ENV" ]]; then set +u; source "$G4_ENV"; set -u; fi
  cmake -S "$ROOT/geant4/sphere_dose_adjoint" -B "$ROOT/geant4/sphere_dose_adjoint/build" \
        -DCMAKE_BUILD_TYPE=Release
  cmake --build "$ROOT/geant4/sphere_dose_adjoint/build" -j
  G4_BIN="$ROOT/geant4/sphere_dose_adjoint/build/exampleRMC01"
  [[ -x "$G4_BIN" ]] && say "Geant4 engine: $G4_BIN" || warn "exampleRMC01 not produced; GUI will offer SRTC only"
fi

# ---- launch the GUI --------------------------------------------------------
if [[ "$DO_RUN" != 1 ]]; then
  cat <<EOF

Build complete (--no-run). To launch the GUI later:

  export HDF5_DIR="$HDF5_PREFIX"
  export DYLD_FALLBACK_LIBRARY_PATH="${HDF5_PREFIX}/lib:\${DYLD_FALLBACK_LIBRARY_PATH:-}"
  "$ROOT/target/release/srtc-viewer" \\
      --host $HOST --port $PORT --web-dir web/dist \\
      --srtc-bin "$SRTC_BIN" --data-dir "$DATA_DIR"

EOF
  exit 0
fi

if [[ -n "$G4_BIN" && -x "$G4_BIN" ]]; then
  export SRTC_G4_BIN="$G4_BIN"
fi

say "Launching srtc-viewer on http://${HOST}:${PORT}  (Ctrl-C to stop)"
echo "    data-dir: $DATA_DIR"
echo "    srtc-bin: $SRTC_BIN"
echo "    note: the Geometry tab's 'Import STEP' needs the srtc-cad binary —"
echo "          build it separately with: cargo build --release -p srtc-cad  (heavy OCCT compile)"
exec "$ROOT/target/release/srtc-viewer" \
    --host "$HOST" --port "$PORT" --web-dir web/dist \
    --srtc-bin "$SRTC_BIN" --data-dir "$DATA_DIR"
