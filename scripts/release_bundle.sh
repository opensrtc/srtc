#!/usr/bin/env bash
# Package SRTC as a SELF-CONTAINED, DOWNLOADABLE bundle: prebuilt Docker images
# saved to disk plus a one-command installer. The recipient needs Docker and
# nothing else — no registry account, no network, no source tree.
#
#   ./scripts/release_bundle.sh v0.9.0
#   → dist/srtc-v0.9.0-amd64.tar.gz
#
# The recipient runs:
#   tar xzf srtc-v0.9.0-amd64.tar.gz && ./srtc-v0.9.0-amd64/install.sh
#
# This is the offline sibling of scripts/release_docker.sh, which publishes the
# same three images to a registry (docker-compose.release.yml). Use that one when
# recipients can `docker login`; use this one to hand over a single file.
#
# Options:
#   --tag <tag>          version tag baked into the images and filename
#                        (default: git describe, else the short commit)
#   --platform <list>    comma-separated, e.g. linux/arm64 or linux/amd64,linux/arm64
#                        (default: this machine's architecture). One bundle per entry.
#   --data-libs <list>   which data/processed subdirectories to ship, or "all"
#                        (default: jendl-5 — the only library the server reads)
#   --other-library      ship a jendl-5 that is not the published one (with neutrons,
#                        extra materials, ...); refused otherwise
#   --out <dir>          output directory (default: dist)
#   --no-archive         leave the staged bundle directory, skip the final tar.gz
#
# Prerequisites:
#   - a populated data/processed (./scripts/bootstrap_linux.sh --multigroup);
#   - docker buildx (Docker >= 23 ships it);
#   - CROSS-ARCH ONLY: QEMU binfmt —
#       docker run --privileged --rm tonistiigi/binfmt --install arm64
#     Emulated builds compile static OpenCASCADE (srtc-cad) and take HOURS. For
#     regular arm64 releases, run this script natively on an arm64 machine.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

TAG=""
PLATFORMS=""
DATA_LIBS="jendl-5"
OTHER_LIBRARY=0
LIBRARY_KIND=""
OUT_DIR="dist"
ARCHIVE=1

while [[ $# -gt 0 ]]; do
  case "$1" in
    --tag) TAG="${2:?--tag needs a value}"; shift 2 ;;
    --platform|--platforms) PLATFORMS="${2:?--platform needs a value}"; shift 2 ;;
    --other-library) OTHER_LIBRARY=1; shift ;;
    --data-libs) DATA_LIBS="${2:?--data-libs needs a value}"; shift 2 ;;
    --out) OUT_DIR="${2:?--out needs a value}"; shift 2 ;;
    --no-archive) ARCHIVE=0; shift ;;
    -h|--help) sed -n '2,34p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    -*) echo "unknown option: $1 (try --help)" >&2; exit 2 ;;
    *) [[ -z "$TAG" ]] || { echo "unexpected argument: $1" >&2; exit 2; }; TAG="$1"; shift ;;
  esac
done

say()  { printf '==> %s\n' "$*"; }
warn() { printf 'warning: %s\n' "$*" >&2; }
die()  { printf 'error: %s\n' "$*" >&2; exit 1; }

command -v docker >/dev/null 2>&1 || die "docker is not installed"
docker buildx version >/dev/null 2>&1 || die "docker buildx is required (Docker >= 23)"

# ------------------------------------------------------------------ provenance
# The same two stamps scripts/deploy.sh sets: the commit the images were built
# from (served by /api/health) and the cross-section source digest the backend
# will require of the physics libraries it mounts.
commit="$(git rev-parse --short=12 HEAD 2>/dev/null || echo unknown)"
dirty=""
if [[ -n "$(git status --porcelain 2>/dev/null)" ]]; then
  dirty="-dirty"
  warn "the working tree is dirty; releasing ${commit}${dirty}"
fi
SRTC_GIT_COMMIT="${commit}${dirty}"

if [[ -z "$TAG" ]]; then
  TAG="$(git describe --tags --always --dirty 2>/dev/null || echo "$SRTC_GIT_COMMIT")"
  say "no --tag given; using ${TAG}"
fi
# The tag becomes a Docker tag and a filename component.
[[ "$TAG" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] \
  || die "tag '$TAG' is not a valid docker tag (letters, digits, . _ -)"

if xs="$(scripts/data_version.sh 2>/dev/null)"; then
  SRTC_XS_SOURCE_VERSION="$xs"
else
  SRTC_XS_SOURCE_VERSION=""
  warn "could not compute the cross-section source digest; the shipped backend
  will not be able to tell whether its physics libraries are stale"
fi

# ------------------------------------------------------------- physics data set
[[ -d data/processed ]] || die "data/processed is missing. Build it first:
  ./scripts/bootstrap_linux.sh --multigroup"

DATA_CONTEXT="$ROOT"
PRIMARY_LIB="jendl-5"
if [[ "$DATA_LIBS" == "all" ]]; then
  say "shipping ALL of data/processed ($(du -sh data/processed | cut -f1))"
else
  # Stage only the requested libraries. Hardlinks keep this instant and free;
  # it must therefore live on the same filesystem as data/processed, hence
  # target/ rather than /tmp.
  DATA_CONTEXT="$ROOT/target/release-bundle-data"
  rm -rf "$DATA_CONTEXT"
  mkdir -p "$DATA_CONTEXT/data/processed"
  PRIMARY_LIB=""
  for lib in ${DATA_LIBS//,/ }; do
    [[ -d "data/processed/$lib" ]] \
      || die "data/processed/$lib does not exist. Present: $(ls -d data/processed/*/ 2>/dev/null | xargs -n1 basename | tr '\n' ' ')"
    [[ -f "data/processed/$lib/multigroup_coupled.h5" ]] \
      || warn "$lib has no multigroup_coupled.h5 — adjoint and 3D runs will not work with it"
    # Without the stamp the shipped backend reports data_status "unstamped": it runs
    # the libraries as-is but cannot tell a recipient that they went stale.
    [[ -f "data/processed/$lib/data_version.toml" ]] \
      || warn "$lib carries no data_version.toml; rebuild it (srtc data build-multigroup
  --out data/processed/$lib) to ship libraries the backend can verify"
    cp -al "data/processed/$lib" "$DATA_CONTEXT/data/processed/$lib" 2>/dev/null \
      || cp -a "data/processed/$lib" "$DATA_CONTEXT/data/processed/$lib"
    [[ -n "$PRIMARY_LIB" ]] || PRIMARY_LIB="$lib"
  done
  # Ship what the installers download, not whatever this machine happens to hold: a
  # developer's full library here would make the bundle a different SRTC.
  if [[ " ${DATA_LIBS//,/ } " == *" jendl-5 "* ]]; then
    rc=0
    LIBRARY_KIND="$(python3 scripts/library_identity.py --dir data/processed/jendl-5)" || rc=$?
    say "jendl-5: ${LIBRARY_KIND:-could not be checked (needs target/release/srtc)}"
    if [[ "$rc" != 0 && "$OTHER_LIBRARY" == 0 ]]; then
      die "data/processed/jendl-5 is not the published library. Ship that one:
  ./scripts/refresh_physics_data.sh --download --force --no-deploy   (the old one is kept beside it)
or pass --other-library to ship this one on purpose"
    fi
  fi
  say "shipping physics libraries: ${DATA_LIBS} ($(du -shL "$DATA_CONTEXT/data/processed" | cut -f1))"
fi

# ------------------------------------------------------------------- platforms
host_arch="$(docker version --format '{{.Server.Arch}}' 2>/dev/null || echo amd64)"
[[ -n "$PLATFORMS" ]] || PLATFORMS="linux/${host_arch}"

# Cross-arch builds need a container-driver builder (the default docker driver
# cannot emulate) plus registered QEMU handlers. The NATIVE platform keeps using
# the default builder: it shares the daemon's layer cache with scripts/deploy.sh,
# so a native bundle is minutes rather than a from-scratch OpenCASCADE compile.
# Hence a per-platform choice (CURRENT_BUILDER), not one setting for the run.
XBUILDER=""
CURRENT_BUILDER=""
for platform in ${PLATFORMS//,/ }; do
  if [[ "$platform" != "linux/${host_arch}" ]]; then
    XBUILDER="srtc-release"
    docker buildx inspect "$XBUILDER" >/dev/null 2>&1 || docker buildx create --name "$XBUILDER" >/dev/null
    # Check emulation BEFORE starting: without a QEMU handler the build fails on
    # the first RUN of the foreign base image, and on a multi-platform run that is
    # after the native bundle has already spent its time building. Bootstrap in a
    # separate call — a freshly created builder has to pull moby/buildkit first,
    # and the platform list is not reported until it is up. Only a definite answer
    # is fatal; if the list cannot be read, let the build itself be the judge.
    docker buildx inspect --bootstrap "$XBUILDER" >/dev/null 2>&1 || true
    plats="$(docker buildx inspect "$XBUILDER" 2>/dev/null | sed -n 's/^Platforms: *//p')"
    if [[ -n "$plats" && "$plats" != *"$platform"* ]]; then
      die "the '$XBUILDER' builder cannot build ${platform} (it offers: ${plats}).
  Register QEMU first:
    docker run --privileged --rm tonistiigi/binfmt --install ${platform#linux/}"
    fi
    warn "cross-building ${platform} on ${host_arch}: this emulates the whole
  toolchain, including static OpenCASCADE, and can take HOURS. Building natively
  on a ${platform#linux/} machine is far faster."
  fi
done

# gzip is the one compressor `docker load` accepts everywhere; pigz just makes it
# quicker on a many-core build host.
if command -v pigz >/dev/null 2>&1; then
  compress() { pigz -6 -f "$1"; }
else
  compress() { gzip -6 -f "$1"; }
fi

build_image() {
  # build_image <image-name> <dockerfile> <context> <platform> <dest-tar> [build-args...]
  local name="$1" dockerfile="$2" context="$3" platform="$4" dest="$5"; shift 5
  local args=()
  [[ -z "$CURRENT_BUILDER" ]] || args+=(--builder "$CURRENT_BUILDER")
  say "building ${name}:${TAG} (${platform})"
  # ${args[@]+…} keeps `set -u` happy when the array is empty (bash < 4.4).
  docker buildx build \
    ${args[@]+"${args[@]}"} \
    --platform "$platform" \
    -f "$dockerfile" \
    -t "${name}:${TAG}" \
    "$@" \
    -o "type=docker,dest=${dest}" \
    "$context"
}

# ------------------------------------------------------------------ per-platform
built=()
for platform in ${PLATFORMS//,/ }; do
  arch="${platform#linux/}"
  # Native → default builder (warm daemon cache); foreign → the emulating one.
  if [[ "$platform" == "linux/${host_arch}" ]]; then CURRENT_BUILDER=""; else CURRENT_BUILDER="$XBUILDER"; fi
  stage="${OUT_DIR}/srtc-${TAG}-${arch}"
  say "staging ${stage}"
  rm -rf "$stage"
  mkdir -p "$stage/images"

  build_image srtc-backend Dockerfile "$ROOT" "$platform" "$stage/images/srtc-backend.tar" \
    --build-arg "SRTC_GIT_COMMIT=${SRTC_GIT_COMMIT}" \
    --build-arg "SRTC_XS_SOURCE_VERSION=${SRTC_XS_SOURCE_VERSION}"
  build_image srtc-frontend web/Dockerfile "$ROOT/web" "$platform" "$stage/images/srtc-frontend.tar"
  build_image srtc-data Dockerfile.data "$DATA_CONTEXT" "$platform" "$stage/images/srtc-data.tar"

  # Postgres, for `install.sh --multi-user`. Not built — pulled for the target
  # platform and saved, so the multi-user path stays as offline as the rest of
  # the bundle. A single-user install never loads it beyond the `docker load`.
  say "adding postgres:16-alpine (${platform}) for the multi-user option"
  if docker pull --quiet --platform "$platform" postgres:16-alpine >/dev/null; then
    # --platform on the SAVE as well as the pull. Without it the second arch of a
    # two-arch release ships both: by then the daemon holds both manifests under
    # the one tag, and `docker save <tag>` exports the whole index — the arm64
    # bundle came out 113 MB heavier than the amd64 one, all of it an x86 image
    # an Apple Silicon Mac would never load.
    docker save --platform "$platform" postgres:16-alpine -o "$stage/images/postgres.tar"
  else
    # Don't fail a release over it: the bundle is still complete for the default
    # single-user install, and install.sh --multi-user says exactly what to do.
    warn "could not pull postgres:16-alpine for ${platform}; this bundle will not
  support './install.sh --multi-user' offline"
  fi

  say "compressing images"
  for tar in "$stage"/images/*.tar; do compress "$tar"; done

  cp packaging/bundle/docker-compose.yml "$stage/docker-compose.yml"
  cp packaging/bundle/docker-compose.multiuser.yml "$stage/docker-compose.multiuser.yml"
  cp packaging/bundle/README.md "$stage/README.md"
  cp packaging/bundle/install.sh "$stage/install.sh"
  chmod +x "$stage/install.sh"

  # install.sh and compose both read this; --port rewrites SRTC_PORT in place.
  cat > "$stage/.env" <<EOF
SRTC_IMAGE_TAG=${TAG}
SRTC_DATA_LIB=${PRIMARY_LIB}
SRTC_BUNDLE_ARCH=${arch}
SRTC_PORT=8080
EOF

  cat > "$stage/VERSION" <<EOF
version      ${TAG}
commit       ${SRTC_GIT_COMMIT}
architecture ${arch}
xs_sources   ${SRTC_XS_SOURCE_VERSION:-unknown}
libraries    ${DATA_LIBS}
jendl-5      ${LIBRARY_KIND:-not checked}
EOF

  # Checksums over the images only — install.sh rewrites .env, and the compose
  # file and README are meant to be editable by the recipient.
  ( cd "$stage" && \
    if command -v sha256sum >/dev/null 2>&1; then sha256sum images/*; \
    else shasum -a 256 images/*; fi > SHA256SUMS )

  if [[ "$ARCHIVE" == 1 ]]; then
    say "archiving ${stage}.tar.gz"
    tar czf "${stage}.tar.gz" -C "$OUT_DIR" "srtc-${TAG}-${arch}"
    rm -rf "$stage"
    built+=("${stage}.tar.gz")
  else
    built+=("$stage")
  fi
done

[[ "$DATA_CONTEXT" == "$ROOT" ]] || rm -rf "$DATA_CONTEXT"

echo
say "done"
for b in "${built[@]}"; do
  printf '    %s  (%s)\n' "$b" "$(du -sh "$b" | cut -f1)"
done
cat <<'EOF'

Hand over the file below. The recipient needs Docker and nothing else — no
registry account, no network, no source. On macOS or Linux, one command:
EOF
for b in "${built[@]}"; do
  base="$(basename "$b")"
  if [[ "$ARCHIVE" == 1 ]]; then
    printf '\n    tar xzf %s && ./%s/install.sh\n' "$base" "${base%.tar.gz}"
  else
    printf '\n    ./%s/install.sh\n' "$base"
  fi
done
cat <<'EOF'

It verifies checksums, loads the images, seeds the physics-data volume, starts
the stack, and prints the URL (http://localhost:8080). Lifecycle afterwards:
install.sh --status | --stop | --start | --port N | --uninstall.
No source code is present in the images.
EOF
