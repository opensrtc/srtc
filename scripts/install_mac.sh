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
#   --ref <ref>      branch or tag to check out on a fresh clone (default: main)
#   --repo <url>     repository to clone (default https://github.com/opensrtc/srtc.git)
#   --viewer         also build the web GUI (Node + srtc-viewer)
#
#   By default the physics library is DOWNLOADED prebuilt (charged particles, the
#   79 standard materials). These options BUILD one here instead, from nuclear data
#   you download in a browser (docs/DOWNLOADING_NUCLEAR_DATA.md lists every file):
#   --neutrons       the full library, with neutron transport (11 JENDL-5 browser
#                    downloads; needed for neutron environments, thick or
#                    hydrogen-rich shielding, neutron SEE / displacement damage)
#   --from-source    the charged-particle library, built rather than downloaded (4)
#   --full           every compendium material (411) instead of the standard 79
#   --materials <l>  just these materials (comma separated; add more later with
#                    `srtc data add-material`)
#   --library <lib>  EXPERIMENTAL endf-b-viii.1 / tendl-2025 (fully automatic, NOT
#                    validated: see docs/user-manual.md section 8)
#   --downloads <d>  where your browser saves downloads (default ~/Downloads)
#   Developers: docs/DEVELOPING.md.
#
#   --test           also run the fast test tier (unit + analytic tests)
#   --no-profile     do not write the build environment into ~/.zprofile
#   -h, --help       this text
#
# What it does:
#   1. Xcode command-line tools (clang, git, python3), then Homebrew if missing.
#   2. Clones opensrtc/srtc unless it is already running inside a checkout.
#   3. Runs scripts/bootstrap.sh: system packages (C toolchain, HDF5, OpenSSL,
#      pkg-config, curl, python3), Rust, the release `srtc` binary with the 3D
#      engine, and then the physics library: by default it DOWNLOADS the prebuilt
#      charged-particle JENDL-5 library published for this source version (SHA-256
#      and stamp checked). With --neutrons / --from-source / --full / --materials /
#      --library it BUILDS one here from evaluated data instead; for JENDL-5,
#      JAEA's server refuses scripted downloads, so the installer lists the files to
#      download in your browser and waits for them to land in ~/Downloads.
#   4. Saves HDF5_DIR / PATH to ~/.zprofile, so a later `cargo build` in a new
#      terminal finds Homebrew's HDF5 (the usual first failure on a Mac).
#   5. Checks the result (scripts/install_check.sh): the library reads `current`
#      with matching content digests and a short 1D run gives a physical dose.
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
REF=""
BOOT_ARGS=()
RUN_TESTS=0
WRITE_PROFILE=1
CHECK_ARGS=()

main() {
while [[ $# -gt 0 ]]; do
  case "$1" in
    --dir) DIR="$2"; shift 2 ;;
    --ref) REF="$2"; shift 2 ;;
    --repo) REPO_URL="$2"; shift 2 ;;
    --viewer) BOOT_ARGS+=(--viewer); shift ;;
    --full) BOOT_ARGS+=(--full); shift ;;
    --materials) BOOT_ARGS+=(--materials "$2"); shift 2 ;;
    --neutrons) BOOT_ARGS+=(--neutrons); shift ;;
    --from-source) BOOT_ARGS+=(--from-source); shift ;;
    --library) BOOT_ARGS+=(--library "$2"); CHECK_ARGS+=(--library "$2"); shift 2 ;;
    --downloads) BOOT_ARGS+=(--downloads "$2"); shift 2 ;;
    --no-wait) BOOT_ARGS+=(--no-wait); shift ;;
    --endf) shift ;;  # old spelling: raw data is now always fetched
    --no-endf) shift ;;   # old spelling of the default
    --test) RUN_TESTS=1; shift ;;
    --no-profile) WRITE_PROFILE=0; shift ;;
    -h|--help) sed -n '2,/^set -euo/p' "${BASH_SOURCE[0]:-$0}" | sed '$d' 2>/dev/null | sed 's/^# \{0,1\}//' \
                 || echo "see the header of scripts/install_mac.sh"; exit 0 ;;
    *) echo "unknown option: $1 (see --help)" >&2; exit 2 ;;
  esac
done

say()  { printf '\n==> %s\n' "$*"; }
die()  { printf '\nerror: %s\n' "$*" >&2; exit 1; }

[[ "$(uname -s)" == "Darwin" ]] || die "this installer is for macOS; on Linux run scripts/install_linux.sh"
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
    git -C "$DIR" pull --ff-only < /dev/null || echo "note: could not fast-forward $DIR; building it as it is"
  elif [[ -e "$DIR" && -n "$(ls -A "$DIR" 2>/dev/null)" ]]; then
    die "$DIR exists and is not an SRTC checkout; pass --dir <somewhere else>"
  else
    say "Cloning $REPO_URL${REF:+ ($REF)} into $DIR"
    git clone ${REF:+--branch "$REF"} "$REPO_URL" "$DIR" < /dev/null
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
./scripts/install_check.sh ${CHECK_ARGS[@]+"${CHECK_ARGS[@]}"} < /dev/null

if [[ "$RUN_TESTS" == 1 ]]; then
  say "Fast test tier (unit + analytic tests; CAD tests skipped)"
  SRTC_CI_SKIP_CAD=1 ./scripts/ci_run_tests.sh fast < /dev/null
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
