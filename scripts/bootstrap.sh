#!/usr/bin/env bash
# Bootstrap SRTC from a fresh clone on Linux or macOS: system packages, the Rust
# toolchain, release binaries, a real physics library and (optionally) the web GUI.
#
#   ./scripts/bootstrap.sh                 # packages + Rust + srtc + JENDL-5 library
#   ./scripts/bootstrap.sh --viewer        # + web GUI (Node build + srtc-viewer)
#   ./scripts/bootstrap.sh --no-data       # skip the physics library (see warning)
#   ./scripts/bootstrap.sh --endf          # + the raw evaluations for every element (below)
#   ./scripts/bootstrap.sh --full          # every compendium material prebuilt (several GB)
#   ./scripts/bootstrap.sh --deps-only     # install packages + Rust, build nothing
#
# Supported: Debian/Ubuntu (apt), Fedora/RHEL (dnf/yum), Arch (pacman), macOS
# (Homebrew; installed if missing), x86_64 and aarch64 — including Raspberry Pi 5.
# Re-running is safe: installed packages are skipped and cargo only rebuilds what
# changed.
#
# The physics library is the evaluated JENDL-5 subset that
# scripts/fetch_physics_data.sh downloads from the IAEA (a few MB) and builds into
# data/processed/jendl-5 — the directory every example points at. Without it you
# have a binary and NO USABLE LIBRARY: `cargo build` fills data/processed/ from the
# CSV seeds in data/xs_sample/, an engineering fixture, not physics.
#
# The prebuilt library transports through the materials it holds and needs nothing
# else. BUILDING a material -- one the library lacks, a user-defined one, a rebuild
# after a cross-section code change (refresh_physics_data.sh), the physics test
# tier -- reads the raw evaluations in data/reference/endf, which are not fetched
# by default. Get them for the materials you need, when you need them:
#
#   ./target/release/srtc data add-material --materials <name>
#
# or pass --endf here to fetch every element up front, in its natural isotopic
# composition, from the release scripts/fetch_endf_elements.sh reads
# (endf-elements-jendl-5), or -- where that release is not reachable -- the 50-file
# JENDL-5 subset of scripts/ci_fetch_endf_minimal.sh (H B C O Al Si Fe Cu W only,
# W-184 alone for natural tungsten).
#
# The web GUI (--viewer) needs Node.js 20.19+ or 22.12+ (Vite 8). A system Node that
# old or older -- Ubuntu 24.04 and Debian 12 ship 18 -- is left alone and the
# official Node 22 build is unpacked, checksum-verified, under
# ~/.local/share/srtc/node instead; no sudo, nothing else on the machine changes.
#
# SRTC_LIBRARY_ARCHIVE=<path to srtc-data-jendl-5-<version>.tar.gz> installs that
# archive (with its .sha256 beside it) instead of downloading the published one:
# for a machine with no network, or for testing a library before it is published.
#
# Small machines: the build is memory-limited, so parallel jobs are capped when RAM
# is under 8 GB. The STEP-import converter (srtc-cad, static OpenCASCADE) is never
# built here — `cargo build -p srtc-cad --release` when you need it.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

WITH_DATA=1
WITH_VIEWER=0
WITH_ENDF=0
WITH_FULL=0
DEPS_ONLY=0
for arg in "$@"; do
  case "$arg" in
    --viewer) WITH_VIEWER=1 ;;
    --all) WITH_DATA=1; WITH_VIEWER=1 ;;
    --no-data) WITH_DATA=0 ;;
    --endf) WITH_ENDF=1 ;;
    --full) WITH_FULL=1 ;;
    # Old spelling: not fetching is now the default.
    --no-endf) WITH_ENDF=0 ;;
    --deps-only) DEPS_ONLY=1 ;;
    # Old spellings: the library is now built by default.
    --physics-data | --multigroup) WITH_DATA=1 ;;
    -h|--help) sed -n '2,44p' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) echo "unknown option: $arg (see --help)" >&2; exit 1 ;;
  esac
done

say()  { printf '\n==> %s\n' "$*"; }
die()  { printf 'error: %s\n' "$*" >&2; exit 1; }

OS="$(uname -s)"
say "SRTC bootstrap (root: $ROOT, $OS $(uname -m))"

# ---------------------------------------------------------------------------
# System packages: a C toolchain, pkg-config, HDF5 (the physics libraries are
# HDF5; the Rust hdf5 crate links the system libhdf5), OpenSSL headers, git,
# curl/unzip (data download) and python3 (helper scripts). Node for --viewer.
# ---------------------------------------------------------------------------
if [[ "$OS" == "Linux" ]]; then
  SUDO=""
  if [[ "${EUID}" -ne 0 ]]; then
    SUDO="sudo"
  fi
  if command -v apt-get >/dev/null 2>&1; then
    APT_PKGS=(build-essential pkg-config libssl-dev libhdf5-dev ca-certificates curl unzip git python3)
    # Only what is missing, so a provisioned machine never needs sudo.
    MISSING=()
    for p in "${APT_PKGS[@]}"; do
      dpkg-query -W -f='${Status}' "$p" 2>/dev/null | grep -q "install ok installed" || MISSING+=("$p")
    done
    if [[ ${#MISSING[@]} -gt 0 ]]; then
      say "Installing packages (apt): ${MISSING[*]}"
      [[ -n "$SUDO" ]] && ! command -v sudo >/dev/null 2>&1 && die "run as root or install sudo"
      $SUDO apt-get update -qq
      $SUDO env DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends "${MISSING[@]}"
    else
      say "System packages already installed (apt)"
    fi
  elif command -v dnf >/dev/null 2>&1; then
    say "Installing packages (dnf)"
    $SUDO dnf install -y gcc gcc-c++ make pkgconf-pkg-config openssl-devel hdf5-devel \
      ca-certificates curl unzip git python3
  elif command -v yum >/dev/null 2>&1; then
    say "Installing packages (yum)"
    $SUDO yum install -y gcc gcc-c++ make pkgconfig openssl-devel hdf5-devel \
      ca-certificates curl unzip git python3
  elif command -v pacman >/dev/null 2>&1; then
    say "Installing packages (pacman)"
    $SUDO pacman -Sy --needed --noconfirm base-devel pkgconf openssl hdf5 curl unzip git python
  else
    echo "note: unknown package manager — install a C toolchain, pkg-config, OpenSSL and"
    echo "      HDF5 headers, curl, unzip, git and python3 yourself if the build fails"
  fi
elif [[ "$OS" == "Darwin" ]]; then
  # Apple's command-line tools provide clang, git and python3.
  if ! xcode-select -p >/dev/null 2>&1; then
    xcode-select --install >/dev/null 2>&1 || true
    die "Xcode command-line tools are installing in a separate dialog; re-run this script when it finishes"
  fi
  if ! command -v brew >/dev/null 2>&1; then
    say "Installing Homebrew"
    NONINTERACTIVE=1 /bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"
  fi
  # Apple Silicon and Intel install to different prefixes.
  for p in /opt/homebrew/bin/brew /usr/local/bin/brew; do
    [[ -x "$p" ]] && eval "$("$p" shellenv)" && break
  done
  command -v brew >/dev/null 2>&1 || die "Homebrew is not on PATH; open a new terminal and re-run"
  say "Installing packages (Homebrew)"
  BREW_PKGS=(hdf5 pkg-config)
  [[ "$WITH_VIEWER" == 1 ]] && BREW_PKGS+=(node)
  for pkg in "${BREW_PKGS[@]}"; do
    brew list --versions "$pkg" >/dev/null 2>&1 || brew install "$pkg"
  done
  # The hdf5 crate's build script needs to be told where the Homebrew keg is.
  HDF5_DIR="$(brew --prefix hdf5)"
  export HDF5_DIR
  export DYLD_FALLBACK_LIBRARY_PATH="${HDF5_DIR}/lib:${DYLD_FALLBACK_LIBRARY_PATH:-}"
  echo "    HDF5_DIR=$HDF5_DIR"
else
  die "unsupported OS: $OS (Linux and macOS are supported; on Windows use WSL2)"
fi

# ---------------------------------------------------------------------------
# Rust (rustup, stable). Already-installed toolchains are left alone.
# ---------------------------------------------------------------------------
if ! command -v cargo >/dev/null 2>&1; then
  if [[ -x "${HOME}/.cargo/bin/cargo" ]]; then
    export PATH="${HOME}/.cargo/bin:${PATH}"
  else
    say "Installing the Rust toolchain (rustup)"
    curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --default-toolchain stable
    export PATH="${HOME}/.cargo/bin:${PATH}"
  fi
fi
echo "    $(cargo --version)"

if [[ "$DEPS_ONLY" == 1 ]]; then
  say "Dependencies installed (--deps-only)."
  exit 0
fi

# Cap parallel compile/link jobs on memory-limited machines (a rustc link wants
# ~2 GB; an 8 GB Pi 5 handles 4, a 4 GB board 2).
if [[ -z "${CARGO_BUILD_JOBS:-}" ]]; then
  if [[ -r /proc/meminfo ]]; then
    MEM_GB=$(( $(awk '/MemTotal/ {print $2}' /proc/meminfo) / 1024 / 1024 ))
    NCPU=$(nproc)
  else
    MEM_GB=$(( $(sysctl -n hw.memsize 2>/dev/null || echo 17179869184) / 1024 / 1024 / 1024 ))
    NCPU=$(sysctl -n hw.ncpu 2>/dev/null || echo 4)
  fi
  if (( MEM_GB < 8 )); then
    JOBS=$(( MEM_GB / 2 )); (( JOBS < 1 )) && JOBS=1; (( JOBS > NCPU )) && JOBS=$NCPU
    export CARGO_BUILD_JOBS=$JOBS
    say "${MEM_GB} GB RAM: capping cargo at ${JOBS} parallel job(s)"
  fi
fi

say "Building srtc (release, 1D + 3D)"
mkdir -p data/processed
# The build script's root-library step needs evaluated data a fresh clone does not
# have yet; fetch_physics_data.sh builds the real library right after, so skip it.
if [[ "$WITH_DATA" == 1 ]]; then
  SRTC_SKIP_DATA_BUILD=1 cargo build --release --features geometry_3d --bin srtc
else
  cargo build --release --features geometry_3d --bin srtc
fi

if [[ "$WITH_DATA" == 1 && "$WITH_ENDF" == 1 ]]; then
  # Every element (any material builds), else the CI subset (only materials of
  # H B C O Al Si Fe Cu W build). Not fatal: the prebuilt library below does not
  # need them, and the warning says what is lost.
  say "Fetching the raw evaluations for every element (data/reference/endf)"
  if ./scripts/fetch_endf_elements.sh --all; then
    :
  elif ./scripts/ci_fetch_endf_minimal.sh; then
    echo "warning: the per-element release was not available; fetched the minimal subset" >&2
    echo "         instead, so only materials of H B C O Al Si Fe Cu W can be built." >&2
    echo "         Retry later: ./scripts/fetch_endf_elements.sh --all" >&2
  else
    WITH_ENDF=0
    echo "warning: no raw evaluations fetched; the library below still works, but no" >&2
    echo "         material can be built until ./scripts/fetch_endf_elements.sh --all succeeds" >&2
  fi
fi

if [[ "$WITH_DATA" == 1 ]]; then
  # First choice: the prebuilt library published for exactly this code version
  # (GitHub release data-jendl-5-<xs_source_version>, ~60 MB, checksum- and
  # stamp-verified). Fallback: build it from the evaluated JENDL-5 files on the
  # IAEA's server — which since late 2026 sits behind a browser challenge that
  # refuses scripted downloads, so the fallback may fail there.
  DL_ARGS=(--download --no-deploy)
  if [[ -n "${SRTC_LIBRARY_ARCHIVE:-}" ]]; then
    # An archive already on disk (offline install, or testing an unpublished one):
    # the same checksum and stamp checks as a download.
    DL_ARGS=(--archive "$SRTC_LIBRARY_ARCHIVE" --no-deploy)
    say "Installing the JENDL-5 physics library from $SRTC_LIBRARY_ARCHIVE"
  elif [[ "$WITH_FULL" == 1 ]]; then
    DL_ARGS+=(--full)
    say "Installing the full JENDL-5 physics library (every compendium material, prebuilt)"
  else
    say "Installing the JENDL-5 physics library (prebuilt release)"
  fi
  if ./scripts/refresh_physics_data.sh "${DL_ARGS[@]}"; then
    :
  else
    say "No prebuilt library for this version; building one from the IAEA's JENDL-5 files"
    if ! ./scripts/fetch_physics_data.sh; then
      cat >&2 <<'EOF'

error: no physics library could be installed.
  - The prebuilt download failed. Most often this checkout's cross-section code
    (scripts/data_version.sh) has no published library YET -- an unreleased branch
    that changes srtc-data/src. Use a released commit (main), or wait for
    scripts/publish_physics_data.sh to run for this one. Otherwise: a private
    repository (run 'gh auth login'), or no network.
  - The local rebuild failed (the error above says which evaluation is missing).
    Any existing library was left untouched. Fetch what it names with
    ./scripts/fetch_endf_elements.sh --elements <X>, then ./scripts/fetch_physics_data.sh.
The srtc binary itself is built: ./target/release/srtc
EOF
      exit 1
    fi
  fi
fi

# Node.js for the web GUI: the one on PATH if it is new enough for Vite 8
# (20.19+ or 22.12+), else the official Node 22 build under ~/.local/share/srtc.
node_ok() {
  command -v node >/dev/null 2>&1 && command -v npm >/dev/null 2>&1 || return 1
  local v maj min
  v="$(node -v 2>/dev/null)"; v="${v#v}"; maj="${v%%.*}"; min="${v#*.}"; min="${min%%.*}"
  [[ "$maj" =~ ^[0-9]+$ && "$min" =~ ^[0-9]+$ ]] || return 1
  (( maj == 20 && min >= 19 )) || (( maj == 22 && min >= 12 )) || (( maj >= 23 ))
}
ensure_node() {
  local home="${HOME}/.local/share/srtc/node"
  [[ -x "$home/bin/node" ]] && export PATH="$home/bin:$PATH"
  if node_ok; then echo "    node $(node -v)"; return 0; fi
  if [[ "$OS" == "Darwin" ]]; then
    brew install node >/dev/null && node_ok && { echo "    node $(node -v)"; return 0; }
    die "Homebrew's node is not 20.19+/22.12+; run 'brew upgrade node' and re-run"
  fi
  local arch base sums file tmp
  case "$(uname -m)" in
    x86_64|amd64) arch=x64 ;;
    aarch64|arm64) arch=arm64 ;;
    *) die "no official Node.js build for $(uname -m); install Node 22 yourself and re-run" ;;
  esac
  base="https://nodejs.org/dist/latest-v22.x"
  say "Installing Node.js 22 (official build) under $home"
  [[ -n "$(command -v node 2>/dev/null)" ]] && echo "    (the system node $(node -v) is too old for the GUI build; it is left in place)"
  tmp="$(mktemp -d)"
  sums="$(curl -fsSL --retry 3 "$base/SHASUMS256.txt")" || die "could not reach nodejs.org"
  file="$(printf '%s\n' "$sums" | awk -v a="linux-${arch}.tar.gz" '$2 ~ a"$" {print $2; exit}')"
  [[ -n "$file" ]] || die "no Node 22 build for linux-${arch} listed at $base"
  curl -fsSL --retry 3 -o "$tmp/$file" "$base/$file" || die "Node.js download failed"
  ( cd "$tmp" && printf '%s\n' "$sums" | grep "  $file\$" | sha256sum -c - >/dev/null ) \
    || die "Node.js download failed its SHA-256 check"
  rm -rf "$home" && mkdir -p "$home"
  tar -xzf "$tmp/$file" -C "$home" --strip-components 1
  rm -rf "$tmp"
  export PATH="$home/bin:$PATH"
  node_ok || die "the unpacked Node.js does not run"
  echo "    node $(node -v) ($home/bin)"
}

if [[ "$WITH_VIEWER" == 1 ]]; then
  say "Building the web GUI (frontend + srtc-viewer)"
  ensure_node
  ( cd web && npm ci && npm run build )
  cargo build --release -p viewer-server --bin srtc-viewer
fi

say "Bootstrap complete."
cat <<EOF

  export PATH="\${HOME}/.cargo/bin:\${PATH}"     # in new shells, if rustup was just installed
EOF
if [[ "$OS" == "Darwin" ]]; then
  echo "  export HDF5_DIR=\"$HDF5_DIR\"          # before any later 'cargo build'"
fi
if [[ "$WITH_DATA" == 1 ]]; then
  cat <<'EOF'
  ./target/release/srtc run examples/fwd_transport/oltaris_al_si.toml \
      --depth-g-cm2 1.0 --histories 100000 --seed 1
  ./target/release/srtc mc3d --config examples/mc3d_adjoint/mc3d_demo.toml
EOF
else
  echo
  echo "  NOTE: no physics library was built (--no-data). data/processed holds the CSV"
  echo "  seed fixture, not physics. Build a real library with ./scripts/fetch_physics_data.sh"
fi
if [[ "$WITH_VIEWER" == 1 ]]; then
  [[ -x "${HOME}/.local/share/srtc/node/bin/node" ]] && \
    echo "  export PATH=\"\${HOME}/.local/share/srtc/node/bin:\${PATH}\"   # Node, to rebuild the GUI yourself"
  echo "  ./target/release/srtc-viewer --web-dir web/dist --data-dir data/processed/jendl-5"
  echo "      # then open http://localhost:8080"
fi
echo
echo "Check everything end to end in a clean clone: ./scripts/fresh_install_test.sh"
