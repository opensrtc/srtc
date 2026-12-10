#!/usr/bin/env bash
# Publish a built physics library as a GitHub release asset, so a host without the
# 32 GB raw ENDF/JENDL store (a deploy box, a fresh clone) can fetch a library that
# matches its binary instead of rebuilding one:
#
#   scripts/refresh_physics_data.sh --download      # the consumer side
#
# The release is keyed by the library's xs_source_version — the same digest of the
# cross-section sources that every binary bakes in and `srtc data status` compares
# against — so a binary only ever downloads the library its own code would build:
#
#   tag    data-<lib>-<xs_source_version>            e.g. data-jendl-5-b2e9e971705d4fad
#   asset  srtc-data-<lib>-<xs_source_version>.tar.gz   (the library directory, stamp included)
#   asset  srtc-data-<lib>-<xs_source_version>.tar.gz.sha256
#
# It refuses to publish anything `srtc data status` would not call current with
# matching content digests: a stale or hand-edited library must never become the
# thing every other host trusts. Re-running for an already-published version is a
# no-op unless --replace is given.
#
# The release goes to the public repository (opensrtc/srtc) by default, tagged on its
# `main`, whatever remote this checkout has: that is where refresh_physics_data.sh
# --download looks. Override with --repo / SRTC_GITHUB_REPO (and --target).
#
# --full publishes the directory as the release's FULL library instead (every
# compendium material; `refresh_physics_data.sh --download --full`). It is uploaded
# beside the standard one, on the same tag, split into parts under GitHub's 2 GB
# per-file limit:
#
#   asset  srtc-data-<lib>-<xs_source_version>-full.tar.gz.part00, .part01, ...
#   asset  srtc-data-<lib>-<xs_source_version>-full.tar.gz.parts    (their names, in order)
#   asset  srtc-data-<lib>-<xs_source_version>-full.tar.gz.sha256   (of the joined archive)
#
# The directory must still be named for the library (<somewhere>/jendl-5). The
# release must already exist: publish the standard library first.
#
# Usage:
#   scripts/publish_physics_data.sh                          # data/processed/jendl-5
#   scripts/publish_physics_data.sh --dir /big/disk/jendl-5 --full
#   scripts/publish_physics_data.sh --dir data/processed/jendl-5 --replace
#   scripts/publish_physics_data.sh --repo myfork/srtc --target main
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

DIR="data/processed/jendl-5"
REPLACE=0
FULL=0
REPO="${SRTC_GITHUB_REPO:-opensrtc/srtc}"
TARGET="main"
while [[ $# -gt 0 ]]; do
  case "$1" in
    --dir) DIR="$2"; shift 2 ;;
    --replace) REPLACE=1; shift ;;
    --full) FULL=1; shift ;;
    --repo) REPO="$2"; shift 2 ;;
    --target) TARGET="$2"; shift 2 ;;
    -h|--help) sed -n '2,41p' "$0"; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done

SRTC="${SRTC_BIN:-target/release/srtc}"
[[ -x "$SRTC" ]] || { echo "missing $SRTC — build it first (cargo build --release)" >&2; exit 1; }
command -v gh >/dev/null || { echo "gh (GitHub CLI) is required" >&2; exit 1; }
gh auth status >/dev/null 2>&1 || { echo "gh is not logged in: run 'gh auth login'" >&2; exit 1; }
echo "==> publishing to $REPO (tag on $TARGET)"

export SRTC_STATUS_JSON
SRTC_STATUS_JSON="$("$SRTC" data status --data-dir "$DIR")"
VERSION="$(python3 - <<'PY'
import json, os, sys
d = json.loads(os.environ["SRTC_STATUS_JSON"])
bad = [f"{l['layer']}={l['status']}/content={l.get('content')}" for l in d["layers"]
       if l["status"] != "current" or l.get("content") not in ("match", None)]
if d["status"] != "current" or bad:
    sys.exit(f"refusing to publish {d['data_dir']}: overall={d['status']} {' '.join(bad)}")
print(d["expected_version"])
PY
)"

LIB="$(basename "$DIR")"
TAG="data-${LIB}-${VERSION}"
ASSET="srtc-data-${LIB}-${VERSION}.tar.gz"

WORK="$(mktemp -d "${TMPDIR:-/tmp}/srtc-publish-XXXXXX")"
trap 'rm -rf "$WORK"' EXIT

if [[ "$FULL" == 1 ]]; then
  ASSET="srtc-data-${LIB}-${VERSION}-full.tar.gz"
  gh release view "$TAG" -R "$REPO" >/dev/null 2>&1 \
    || { echo "release $TAG does not exist on $REPO: publish the standard library first" >&2; exit 1; }
  if [[ "$REPLACE" == 0 ]] && gh release view "$TAG" -R "$REPO" --json assets -q '.assets[].name' \
       | grep -qx "$ASSET.parts"; then
    echo "==> $ASSET is already on $TAG; nothing to do (--replace to re-upload)"
    exit 0
  fi
  echo "==> packing $DIR -> $ASSET (in parts)"
  # 1900 MiB parts: under the 2 GB cap with room to spare. The digest is of the
  # joined archive, which is what the consumer verifies after concatenating.
  tar -C "$(dirname "$DIR")" -cf - "$LIB" | gzip -6 | tee >(sha256sum | cut -d' ' -f1 > "$WORK/digest") \
    | split -b 1900M -d -a 2 - "$WORK/$ASSET.part"
  wait
  ( cd "$WORK" && ls "$ASSET".part* > "$ASSET.parts" && echo "$(cat digest)  $ASSET" > "$ASSET.sha256" )
  echo "    $(wc -l < "$WORK/$ASSET.parts") part(s), $(du -ch "$WORK/$ASSET".part* | tail -1 | cut -f1)  $(cat "$WORK/digest")"
  # One file per call, the .parts index LAST: `gh` uploads a multi-file call
  # concurrently, and with ~1.9 GB parts that failed (HTTP 404 from the uploads
  # endpoint) after the small index had landed — a release advertising parts it
  # did not hold, which a rerun then skipped as "already on $TAG".
  for f in "$WORK/$ASSET".part[0-9]* "$WORK/$ASSET.sha256" "$WORK/$ASSET.parts"; do
    gh release upload "$TAG" -R "$REPO" "$f" --clobber
  done
  first="$(head -1 "$WORK/$ASSET.parts")"
  echo "==> verifying anonymous download of $first"
  GOT="$(curl -fsSL "https://github.com/${REPO}/releases/download/${TAG}/${first}" | sha256sum | cut -d' ' -f1)" \
    || { echo "anonymous download failed (is $REPO public?)" >&2; exit 1; }
  [[ "$GOT" == "$(sha256sum "$WORK/$first" | cut -d' ' -f1)" ]] || { echo "hash mismatch on $first" >&2; exit 1; }
  echo "==> published the full library on $TAG ($(cat "$WORK/digest"))"
  exit 0
fi

if gh release view "$TAG" -R "$REPO" >/dev/null 2>&1 && [[ "$REPLACE" == 0 ]]; then
  echo "==> release $TAG already exists on $REPO; nothing to do (--replace to re-upload)"
  exit 0
fi
echo "==> packing $DIR -> $ASSET"
# Archive the directory under its own name so extraction recreates <lib>/.
tar -C "$(dirname "$DIR")" -cf - "$LIB" | gzip -9 > "$WORK/$ASSET"
( cd "$WORK" && sha256sum "$ASSET" > "$ASSET.sha256" )
echo "    $(du -h "$WORK/$ASSET" | cut -f1)  $(cut -d' ' -f1 "$WORK/$ASSET.sha256")"

# No commit id in the notes: a private checkout's commits do not exist publicly.
# The xs_source_version digest is what identifies the build inputs.
NOTES="Physics library \`${LIB}\` for xs_source_version \`${VERSION}\`.

Nuclear data: derived from the evaluated library named by \`${LIB}\` (for jendl-5:
JENDL-5, Japan Atomic Energy Agency; ENDF/B-VIII.1 only where JENDL-5 has no
evaluation, see THIRD_PARTY.md). Cite it in any publication: O. Iwamoto et al.,
\"Japanese evaluated nuclear data library version 5: JENDL-5\", J. Nucl. Sci.
Technol. 60(1), 1-60 (2023), doi:10.1080/00223131.2022.2141903.
Stopping powers and >200 MeV hadron / ion tables: Geant4 (see THIRD_PARTY.md).

Fetch with \`scripts/refresh_physics_data.sh --download\`; the script verifies the
SHA-256 and that \`srtc data status\` reports the unpacked library current before
swapping it in. Layers:

\`\`\`
$(python3 - <<'PY'
import json, os
d = json.loads(os.environ["SRTC_STATUS_JSON"])
for l in d["layers"]:
    print(f"{l['layer']:<11} {l['status']:<8} digest={l.get('digest', '-')}")
PY
)
\`\`\`"

if gh release view "$TAG" -R "$REPO" >/dev/null 2>&1; then
  echo "==> replacing assets on $TAG"
  gh release upload "$TAG" -R "$REPO" "$WORK/$ASSET" "$WORK/$ASSET.sha256" --clobber
else
  echo "==> creating release $TAG"
  # Data releases are not software releases: keep them out of "latest".
  gh release create "$TAG" -R "$REPO" "$WORK/$ASSET" "$WORK/$ASSET.sha256" \
    --title "Physics library ${LIB} (${VERSION})" --notes "$NOTES" \
    --target "$TARGET" --latest=false
fi

# Check what the world sees: an anonymous download whose hash matches.
URL="https://github.com/${REPO}/releases/download/${TAG}/${ASSET}"
echo "==> verifying anonymous download: $URL"
GOT="$(curl -fsSL "$URL" | sha256sum | cut -d' ' -f1)" \
  || { echo "anonymous download failed (is $REPO public?)" >&2; exit 1; }
WANT="$(cut -d' ' -f1 "$WORK/$ASSET.sha256")"
[[ "$GOT" == "$WANT" ]] || { echo "hash mismatch: got $GOT want $WANT" >&2; exit 1; }
echo "==> published $TAG ($WANT)"
