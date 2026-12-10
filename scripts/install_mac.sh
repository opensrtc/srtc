#!/usr/bin/env bash
# One-command SRTC install for macOS (Apple Silicon or Intel), from source.
#
# On a Mac with nothing installed:
#   curl -fsSL https://raw.githubusercontent.com/opensrtc/srtc/main/scripts/install_mac.sh | bash
#
# Or from a checkout you already have:
#   ./scripts/install_mac.sh [options]
#
# Options:
#   --dir <path>     where to clone when not run from a checkout (default ~/srtc)
#   --ref <ref>      branch or tag to check out on a fresh clone (default main)
#   --viewer         also build the web GUI (Node + srtc-viewer)
#   --endf           also fetch the raw evaluations for every element (needed only
#                    to BUILD materials, not to run on the prebuilt library;
#                    `srtc data add-material` fetches what one material needs)
#   --test           also run the fast test tier (unit + analytic tests)
#   --no-profile     do not write the build environment into ~/.zprofile
#   -h, --help       this text
#
# What it does:
#   1. Xcode command-line tools (clang, git, python3), then Homebrew if missing.
#   2. Clones opensrtc/srtc unless it is already running inside a checkout.
#   3. Runs scripts/bootstrap.sh: hdf5 + pkg-config from Homebrew, Rust, the release
#      `srtc` binary with the 3D engine and the prebuilt JENDL-5 physics library
#      (with --endf, also the raw evaluations it is built from).
#   4. Saves HDF5_DIR / PATH to ~/.zprofile, so a later `cargo build` in a new
#      terminal finds Homebrew's HDF5 (the usual first failure on a Mac).
#   5. Checks the result: the library reads `current` with matching content
#      digests, a short 1D run works, and with --endf the raw evaluations are present.
#
# Re-running is safe; it updates nothing it does not need to. The STEP-import
# converter (srtc-cad, static OpenCASCADE) is not built: `cargo build -p srtc-cad
# --release` when you need it.
set -euo pipefail

# Everything runs inside main(), called on the last line: under `curl | bash` the
# script arrives on stdin, and bash must read all of it before any command (brew,
# git) gets a chance to read stdin and swallow the rest.

REPO_URL="https://github.com/opensrtc/srtc.git"
DIR="${HOME}/srtc"
REF="main"
BOOT_ARGS=()
RUN_TESTS=0
WRITE_PROFILE=1
WITH_ENDF=0

main() {
while [[ $# -gt 0 ]]; do
  case "$1" in
    --dir) DIR="$2"; shift 2 ;;
    --ref) REF="$2"; shift 2 ;;
    --viewer) BOOT_ARGS+=(--viewer); shift ;;
    --endf) BOOT_ARGS+=(--endf); WITH_ENDF=1; shift ;;
    --no-endf) WITH_ENDF=0; shift ;;   # old spelling of the default
    --test) RUN_TESTS=1; shift ;;
    --no-profile) WRITE_PROFILE=0; shift ;;
    -h|--help) sed -n '2,33p' "${BASH_SOURCE[0]:-$0}" 2>/dev/null | sed 's/^# \{0,1\}//' \
                 || echo "see the header of scripts/install_mac.sh"; exit 0 ;;
    *) echo "unknown option: $1 (see --help)" >&2; exit 2 ;;
  esac
done

say()  { printf '\n==> %s\n' "$*"; }
die()  { printf '\nerror: %s\n' "$*" >&2; exit 1; }

[[ "$(uname -s)" == "Darwin" ]] || die "this installer is for macOS; on Linux run ./scripts/bootstrap.sh"
ARCH="$(uname -m)"
say "SRTC macOS install ($(sw_vers -productVersion 2>/dev/null || echo macOS), ${ARCH})"

# --- 1. Xcode command-line tools ---------------------------------------------
if ! xcode-select -p >/dev/null 2>&1; then
  xcode-select --install >/dev/null 2>&1 || true
  die "Apple's command-line tools are installing in a separate window.
       When that finishes, run this installer again."
fi

# Homebrew's installer needs an administrator password, and run through
# `curl | bash` it cannot ask for one itself. Ask once now, from the terminal.
if ! command -v brew >/dev/null 2>&1 && [[ ! -x /opt/homebrew/bin/brew && ! -x /usr/local/bin/brew ]]; then
  say "Homebrew is not installed; it needs your administrator password once"
  sudo -v < /dev/tty || die "an administrator account is needed to install Homebrew"
fi

# --- 2. The source tree ------------------------------------------------------
# Run from a checkout: use it. Run through curl: clone (or update) into --dir.
SELF="${BASH_SOURCE[0]:-}"
ROOT=""
if [[ -n "$SELF" && -f "$SELF" ]]; then
  CAND="$(cd "$(dirname "$SELF")/.." && pwd)"
  [[ -f "$CAND/scripts/bootstrap.sh" && -f "$CAND/Cargo.toml" ]] && ROOT="$CAND"
fi
if [[ -z "$ROOT" ]]; then
  if [[ -d "$DIR/.git" ]]; then
    say "Updating the existing checkout in $DIR"
    git -C "$DIR" pull --ff-only || echo "note: could not fast-forward $DIR; building it as it is"
  elif [[ -e "$DIR" ]]; then
    die "$DIR exists and is not an SRTC checkout; pass --dir <somewhere else>"
  else
    say "Cloning opensrtc/srtc ($REF) into $DIR"
    git clone --branch "$REF" "$REPO_URL" "$DIR"
  fi
  ROOT="$DIR"
fi
cd "$ROOT"
echo "    source: $ROOT ($(git rev-parse --short HEAD 2>/dev/null || echo 'not a git checkout'))"

# --- 3. Packages, Rust, build, physics library --------------------------------
./scripts/bootstrap.sh ${BOOT_ARGS[@]+"${BOOT_ARGS[@]}"} < /dev/null

# bootstrap.sh ran in a child shell; recreate its environment here.
for b in /opt/homebrew/bin/brew /usr/local/bin/brew; do
  [[ -x "$b" ]] && eval "$("$b" shellenv)" && break
done
export PATH="${HOME}/.cargo/bin:${PATH}"
HDF5_DIR="$(brew --prefix hdf5)"
export HDF5_DIR
export DYLD_FALLBACK_LIBRARY_PATH="${HDF5_DIR}/lib:${DYLD_FALLBACK_LIBRARY_PATH:-}"

# --- 4. Persist the build environment ---------------------------------------
if [[ "$WRITE_PROFILE" == 1 ]]; then
  PROFILE="${HOME}/.zprofile"
  BEGIN="# >>> srtc build environment >>>"
  END="# <<< srtc build environment <<<"
  touch "$PROFILE"
  # Replace our block if present, so re-runs never stack copies.
  if grep -qF "$BEGIN" "$PROFILE"; then
    awk -v b="$BEGIN" -v e="$END" '$0==b{skip=1} !skip{print} $0==e{skip=0}' "$PROFILE" > "$PROFILE.srtc.tmp"
    mv "$PROFILE.srtc.tmp" "$PROFILE"
  fi
  BREW_BIN="$(command -v brew)"
  cat >> "$PROFILE" <<EOF
$BEGIN
eval "\$(${BREW_BIN} shellenv)"
export PATH="\${HOME}/.cargo/bin:\${PATH}"
export HDF5_DIR="\$(brew --prefix hdf5)"
export DYLD_FALLBACK_LIBRARY_PATH="\${HDF5_DIR}/lib:\${DYLD_FALLBACK_LIBRARY_PATH:-}"
$END
EOF
  say "Saved the build environment to $PROFILE (applies to new terminals)"
fi

# --- 5. Check the install -----------------------------------------------------
say "Checking the physics library"
# One reading of the stamp: overall status, every layer's content digest, and
# whether the raw evaluations needed to build a material are on disk.
STATUS_JSON="$(./target/release/srtc data status --data-dir data/processed/jendl-5 2>/dev/null || echo '{}')"
read -r STATUS CONTENT CAN_REBUILD <<<"$(printf '%s' "$STATUS_JSON" | python3 -c '
import json, sys
try: d = json.load(sys.stdin)
except ValueError: d = {}
layers = d.get("layers") or []
content = "match" if layers and all(l.get("content") == "match" for l in layers) else "mismatch"
print(d.get("status", "unreadable"), content, "yes" if d.get("can_rebuild") else "no")')"
echo "    data/processed/jendl-5: $STATUS (content digests: $CONTENT)"
[[ "$STATUS" == "current" && "$CONTENT" == "match" ]] || die "the physics library is '$STATUS' (content $CONTENT), not current.
       Re-run ./scripts/refresh_physics_data.sh --download, or see the bootstrap output above."
echo "    raw JENDL-5 evaluations (needed to build materials): $CAN_REBUILD"
if [[ "$WITH_ENDF" == 1 && "$CAN_REBUILD" != "yes" ]]; then
  die "the raw JENDL-5 evaluations are missing from data/reference/endf/jendl-5.
       Run ./scripts/fetch_endf_elements.sh --all (or re-run without --endf to accept that)."
fi

say "Short 1D forward run (Al shield, Si detector, 1 g/cm2)"
./target/release/srtc run examples/fwd_transport/oltaris_al_si.toml \
    --depth-g-cm2 1.0 --histories 200 --seed 1 > /tmp/srtc_install_smoke.log 2>&1 \
  || { tail -20 /tmp/srtc_install_smoke.log; die "the smoke run failed (log: /tmp/srtc_install_smoke.log)"; }
echo "    ok ($(grep -c '' /tmp/srtc_install_smoke.log) lines of output, log: /tmp/srtc_install_smoke.log)"

if [[ "$RUN_TESTS" == 1 ]]; then
  say "Fast test tier (unit + analytic tests; CAD tests skipped)"
  SRTC_CI_SKIP_CAD=1 ./scripts/ci_run_tests.sh fast
fi

say "SRTC is installed in $ROOT"
cat <<EOF

  cd "$ROOT"
  ./target/release/srtc --help
  ./target/release/srtc mc3d --config examples/mc3d_adjoint/mc3d_demo.toml
  SRTC_CI_SKIP_CAD=1 ./scripts/ci_run_tests.sh fast      # unit + analytic tests

Open a new terminal (or 'source ~/.zprofile') before running cargo yourself.
EOF
}

main "$@"
