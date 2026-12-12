#!/usr/bin/env bash
# One-command SRTC install for Linux (x86_64 or aarch64), from source.
#
# On a machine with nothing installed:
#   curl -fsSL https://raw.githubusercontent.com/opensrtc/srtc/main/scripts/install_linux.sh | bash
#
# Or from a checkout you already have:
#   ./scripts/install_linux.sh [options]
#
# Options:
#   --dir <path>     where to clone when not run from a checkout (default ~/srtc)
#   --ref <ref>      branch or tag to check out on a fresh clone (default: main)
#   --repo <url>     repository to clone (default https://github.com/opensrtc/srtc.git)
#   --viewer         also build the web GUI (srtc-viewer + frontend; fetches Node 22
#                    if the system Node is older than the GUI build needs)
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
#   -h, --help       this text
#
# Supported: Debian/Ubuntu, Fedora/RHEL, Arch, Raspberry Pi OS 64-bit. Your
# password is asked for once, by sudo, only if system packages are missing.
#
# What it does:
#   1. git, if missing (the one package needed before the clone).
#   2. Clones opensrtc/srtc unless it is already running inside a checkout.
#   3. Runs scripts/bootstrap.sh: system packages (C toolchain, HDF5, OpenSSL,
#      pkg-config, curl, python3), Rust, the release `srtc` binary with the 3D
#      engine, and then the physics library: by default it DOWNLOADS the prebuilt
#      charged-particle JENDL-5 library published for this source version (SHA-256
#      and stamp checked). With --neutrons / --from-source / --full / --materials /
#      --library it BUILDS one here from evaluated data instead; for JENDL-5,
#      JAEA's server refuses scripted downloads, so the installer lists the files to
#      download in your browser and waits for them to land in ~/Downloads.
#   4. Checks the result (scripts/install_check.sh): the library reads `current`
#      with matching content digests and a short 1D run gives a physical dose.
#
# Re-running is safe; it updates nothing it does not need to. The STEP-import
# converter (srtc-cad, static OpenCASCADE) is not built: `cargo build -p srtc-cad
# --release` when you need it.
set -euo pipefail

# Everything runs inside main(), called on the last line: under `curl | bash` the
# script arrives on stdin, and bash must read all of it before any command (apt,
# git) gets a chance to read stdin and swallow the rest.

REPO_URL="https://github.com/opensrtc/srtc.git"
DIR="${HOME}/srtc"
REF=""
BOOT_ARGS=()
CHECK_ARGS=()
RUN_TESTS=0
WITH_VIEWER=0

main() {
while [[ $# -gt 0 ]]; do
  case "$1" in
    --dir) DIR="$2"; shift 2 ;;
    --ref) REF="$2"; shift 2 ;;
    --repo) REPO_URL="$2"; shift 2 ;;
    --viewer) BOOT_ARGS+=(--viewer); WITH_VIEWER=1; shift ;;
    --full) BOOT_ARGS+=(--full); shift ;;
    --materials) BOOT_ARGS+=(--materials "$2"); shift 2 ;;
    --neutrons) BOOT_ARGS+=(--neutrons); shift ;;
    --from-source) BOOT_ARGS+=(--from-source); shift ;;
    --library) BOOT_ARGS+=(--library "$2"); CHECK_ARGS+=(--library "$2"); shift 2 ;;
    --downloads) BOOT_ARGS+=(--downloads "$2"); shift 2 ;;
    --no-wait) BOOT_ARGS+=(--no-wait); shift ;;
    --endf) shift ;;  # old spelling: raw data is now always fetched
    --test) RUN_TESTS=1; shift ;;
    -h|--help) sed -n '2,/^set -euo/p' "${BASH_SOURCE[0]:-$0}" | sed '$d' 2>/dev/null | sed 's/^# \{0,1\}//' \
                 || echo "see the header of scripts/install_linux.sh"; exit 0 ;;
    *) echo "unknown option: $1 (see --help)" >&2; exit 2 ;;
  esac
done

say()  { printf '\n==> %s\n' "$*"; }
die()  { printf '\nerror: %s\n' "$*" >&2; exit 1; }

[[ "$(uname -s)" == "Linux" ]] || die "this installer is for Linux; on macOS run scripts/install_mac.sh"
say "SRTC Linux install ($(. /etc/os-release 2>/dev/null && echo "${PRETTY_NAME:-Linux}" || echo Linux), $(uname -m))"

SUDO=""
[[ "${EUID}" -ne 0 ]] && SUDO="sudo"

# --- 1. git ------------------------------------------------------------------
if ! command -v git >/dev/null 2>&1; then
  say "Installing git"
  [[ -n "$SUDO" ]] && ! command -v sudo >/dev/null 2>&1 && die "install git (or sudo) first, or run as root"
  if command -v apt-get >/dev/null 2>&1; then
    $SUDO apt-get update -qq < /dev/null
    $SUDO env DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends git ca-certificates < /dev/null
  elif command -v dnf >/dev/null 2>&1; then $SUDO dnf install -y git < /dev/null
  elif command -v yum >/dev/null 2>&1; then $SUDO yum install -y git < /dev/null
  elif command -v pacman >/dev/null 2>&1; then $SUDO pacman -Sy --needed --noconfirm git < /dev/null
  else die "install git with your package manager, then run this again"
  fi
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
export PATH="${HOME}/.cargo/bin:${PATH}"

# --- 4. Check the install -----------------------------------------------------
./scripts/install_check.sh ${CHECK_ARGS[@]+"${CHECK_ARGS[@]}"} < /dev/null

if [[ "$RUN_TESTS" == 1 ]]; then
  say "Fast test tier (unit + analytic tests; CAD tests skipped)"
  SRTC_CI_SKIP_CAD=1 ./scripts/ci_run_tests.sh fast < /dev/null
fi

say "SRTC is installed in $ROOT"
cat <<EOF

  cd "$ROOT"
  ./target/release/srtc --help
  ./target/release/srtc run examples/fwd_transport/oltaris_al_si.toml --depth-g-cm2 1.0 --histories 20000 --seed 1
  ./target/release/srtc mc3d --config examples/mc3d_adjoint/mc3d_demo.toml
EOF
if [[ "$WITH_VIEWER" == 1 ]]; then
  cat <<'EOF'
  ./target/release/srtc-viewer --web-dir web/dist --data-dir data/processed/jendl-5
      # then open http://localhost:8080
EOF
fi
cat <<'EOF'

If rustup was just installed, open a new terminal (or 'source ~/.cargo/env')
before running cargo yourself.
EOF
}

main "$@"
