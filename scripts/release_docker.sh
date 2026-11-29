#!/usr/bin/env bash
# Build and push the SRTC release images (binaries + data only — NO source in
# the final layers) for image-only distribution via docker-compose.release.yml.
#
# For recipients who should not need a registry account or a network at all, use
# scripts/release_bundle.sh instead: it builds the same three images, saves them
# to disk, and wraps them with a one-command installer in a single downloadable
# tar.gz. Both are documented in docs/DEPLOY_DOCKER.md.
#
#   ./scripts/release_docker.sh v0.9.0                 # push :v0.9.0 and :latest
#   SRTC_IMAGE_REPO=ghcr.io/myorg ./scripts/release_docker.sh v0.9.0
#   PLATFORMS=linux/arm64 ./scripts/release_docker.sh v0.9.0   # e.g. Pi-only
#
# Prerequisites:
#   - docker buildx (Docker ≥ 23 ships it) and a registry login
#     (`docker login ghcr.io` with a token that has package:write);
#   - for the data image: a completed host build so data/processed is populated
#     (cargo build --release --features geometry_3d, plus
#     `srtc data build-multigroup` for the adjoint/3D libraries);
#   - cross-arch builds (amd64 host → arm64 image) use QEMU:
#     `docker run --privileged --rm tonistiigi/binfmt --install arm64`.
#     The OpenCASCADE build under emulation is SLOW (hours); for frequent
#     arm64 releases, run this script natively on an arm64 box instead.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

TAG="${1:?usage: release_docker.sh <tag> (e.g. v0.9.0)}"
REPO="${SRTC_IMAGE_REPO:-ghcr.io/opensrtc}"
PLATFORMS="${PLATFORMS:-linux/amd64,linux/arm64}"

if [[ ! -f data/processed/multigroup_coupled.h5 && ! -f data/processed/jendl-5/multigroup_coupled.h5 ]]; then
  echo "warning: data/processed has no multigroup_coupled.h5 — the data image will" >&2
  echo "         not support adjoint/3D runs (build with scripts/bootstrap_linux.sh --multigroup)" >&2
fi

BUILDER="srtc-release"
docker buildx inspect "$BUILDER" >/dev/null 2>&1 || docker buildx create --name "$BUILDER"

push() {
  local name="$1" dockerfile="$2" context="$3"
  echo "==> ${REPO}/${name}:${TAG} (${PLATFORMS})"
  docker buildx build \
    --builder "$BUILDER" \
    --platform "$PLATFORMS" \
    -f "$dockerfile" \
    -t "${REPO}/${name}:${TAG}" \
    -t "${REPO}/${name}:latest" \
    --push \
    "$context"
}

push srtc-backend Dockerfile .
push srtc-frontend web/Dockerfile web
push srtc-data Dockerfile.data .

cat <<EOF

Pushed:
  ${REPO}/srtc-backend:${TAG}
  ${REPO}/srtc-frontend:${TAG}
  ${REPO}/srtc-data:${TAG}

Users need ONLY docker-compose.release.yml (plus registry credentials if the
packages are private):
  export SRTC_IMAGE_REPO=${REPO} SRTC_IMAGE_TAG=${TAG}
  docker compose -f docker-compose.release.yml --profile init up data-init
  docker compose -f docker-compose.release.yml up -d
EOF
