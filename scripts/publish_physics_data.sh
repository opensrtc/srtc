#!/usr/bin/env bash
# Publish the prebuilt CHARGED-PARTICLE physics library as a GitHub release, so a
# user installs SRTC without downloading or building any nuclear data:
#
#   scripts/refresh_physics_data.sh --download      # the consumer side (the installers
#                                                   # run it by default)
#
# The release is keyed by the library's xs_source_version -- the digest of the
# cross-section sources every binary bakes in and `srtc data status` compares
# against -- so a binary only ever downloads the library its own code would build:
#
#   tag    data-<lib>-<xs_source_version>               e.g. data-jendl-5-59851ae4d8407be7
#   asset  srtc-data-<lib>-<xs_source_version>.tar.gz   (the library directory, stamp included)
#   asset  srtc-data-<lib>-<xs_source_version>.tar.gz.sha256
#
# Only a charged-particle library (`neutron_data = "omitted"`) is published: the full
# library, with neutron transport, is built by whoever needs it from evaluations they
# download themselves (docs/DOWNLOADING_NUCLEAR_DATA.md). It refuses anything
# `srtc data status` would not call current with matching content digests: a stale
# or hand-edited library must never become the thing every install trusts.
# Re-running for an already-published version is a no-op unless --replace is given.
#
# WHEN TO RUN IT: after any change that moves xs_source_version (srtc-data/src,
# data/manifests, data/compendium, data/evaluations.json, data/reference/{isotopes.csv,
# stopping,hadron_he,ion_frag}), BEFORE that change merges: the installers and CI
# download the release matching the code, and there is none until this runs. Build
# the library first:
#
#   ./scripts/fetch_physics_data.sh --charged-only --out /some/dir/jendl-5
#   ./scripts/publish_physics_data.sh --dir /some/dir/jendl-5
#
# It then writes data/published_library.json, the content digests every install is
# compared with. COMMIT THAT FILE with the change: the clean-install check on Linux
# and macOS fails without it.
#
# JENDL-5 is (c) JAEA, which states a copyright and a citation request but no licence;
# the release notes carry the attribution and citation (see THIRD_PARTY.md).
#
# Usage:
#   scripts/publish_physics_data.sh                          # data/processed/jendl-5
#   scripts/publish_physics_data.sh --dir /big/disk/jendl-5 --replace
#   scripts/publish_physics_data.sh --repo myfork/srtc --target main
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

DIR="data/processed/jendl-5"
REPLACE=0
REPO="${SRTC_GITHUB_REPO:-opensrtc/srtc}"
TARGET="main"
while [[ $# -gt 0 ]]; do
  case "$1" in
    --dir) DIR="$2"; shift 2 ;;
    --replace) REPLACE=1; shift ;;
    --repo) REPO="$2"; shift 2 ;;
    --target) TARGET="$2"; shift 2 ;;
    -h|--help) sed -n '2,/^set -euo/p' "$0" | sed '$d'; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done

if command -v sha256sum >/dev/null 2>&1; then SHA256=(sha256sum); else SHA256=(shasum -a 256); fi

SRTC="${SRTC_BIN:-target/release/srtc}"
[[ -x "$SRTC" ]] || { echo "missing $SRTC -- build it first (cargo build --release)" >&2; exit 1; }
command -v gh >/dev/null || { echo "gh (GitHub CLI) is required" >&2; exit 1; }
gh auth status >/dev/null 2>&1 || { echo "gh is not logged in: run 'gh auth login'" >&2; exit 1; }
echo "==> publishing to $REPO (tag on $TARGET)"

export SRTC_STATUS_JSON
SRTC_STATUS_JSON="$("$SRTC" data status --data-dir "$DIR")"
VERSION="$(python3 - <<'PY'
import json, os, sys
d = json.loads(os.environ["SRTC_STATUS_JSON"])
bad = [f"{l['layer']}={l['status']}/content={l.get('content')}" for l in d["layers"]
       if l["status"] != "current" or l.get("content") != "match"]
if d["status"] != "current" or bad:
    sys.exit(f"refusing to publish {d['data_dir']}: overall={d['status']} {' '.join(bad)}")
if d.get("neutron_data") != "omitted":
    sys.exit(f"refusing to publish {d['data_dir']}: it is a full library (neutron_data="
             f"{d.get('neutron_data')!r}); only the charged-particle library is published. "
             "Build one with ./scripts/fetch_physics_data.sh --charged-only --out <dir>")
print(d["expected_version"])
PY
)"

LIB="$(basename "$DIR")"
TAG="data-${LIB}-${VERSION}"
ASSET="srtc-data-${LIB}-${VERSION}.tar.gz"

if gh release view "$TAG" -R "$REPO" >/dev/null 2>&1 && [[ "$REPLACE" == 0 ]]; then
  echo "==> release $TAG already exists on $REPO; nothing to do (--replace to re-upload)"
  exit 0
fi

WORK="$(mktemp -d "${TMPDIR:-/tmp}/srtc-publish-XXXXXX")"
trap 'rm -rf "$WORK"' EXIT

echo "==> packing $DIR -> $ASSET"
# Archive the directory under its own name so extraction recreates <lib>/. Only the
# library's own files: no staging leftovers.
tar -C "$(dirname "$DIR")" -cf - --exclude='.*' "$LIB" | gzip -9 > "$WORK/$ASSET"
( cd "$WORK" && "${SHA256[@]}" "$ASSET" > "$ASSET.sha256" )
echo "    $(du -h "$WORK/$ASSET" | cut -f1)  $(cut -d' ' -f1 "$WORK/$ASSET.sha256")"
NMAT="$(tr ',' '\n' < "$DIR/run_materials.txt" | grep -c .)"

NOTES="Prebuilt charged-particle physics library \`${LIB}\` for SRTC source version \`${VERSION}\` (${NMAT} materials).
The installers download it automatically; you do not need to fetch it by hand.

**What it is.** Protons, electrons, photons and light ions on evaluated nuclear data.
Neutrons made by proton reactions are not transported (about 0.2% of trapped-proton dose
behind 10 g/cm² Al, 2.5% behind 50) and neutron sources are refused. For neutron
transport, build the full library yourself: docs/DOWNLOADING_NUCLEAR_DATA.md.

**Nuclear data.** Derived from **JENDL-5**, © Japan Atomic Energy Agency (Nuclear Data
Center), with ENDF/B-VIII.1 and TENDL-2025 only where JENDL-5 has no evaluation
(THIRD_PARTY.md lists every case). JAEA's pages state the copyright and ask for a
citation; they give no explicit licence. This is a good-faith redistribution of processed
data with full attribution, and it will be withdrawn if the copyright holder asks.
**Cite JENDL-5 in any publication that uses SRTC results:** O. Iwamoto et al.,
\"Japanese evaluated nuclear data library version 5: JENDL-5\", J. Nucl. Sci. Technol.
60(1), 1-60 (2023), doi:10.1080/00223131.2022.2141903.
Stopping powers and the >200 MeV hadron and ion tables come from Geant4 (THIRD_PARTY.md).

**By hand:** \`scripts/refresh_physics_data.sh --download\` (or \`--archive <file>\` for a
copy on disk) verifies the SHA-256 and that \`srtc data status\` reads the unpacked
library current before swapping it in. Layers:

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
  gh release upload "$TAG" -R "$REPO" "$WORK/$ASSET" --clobber
  gh release upload "$TAG" -R "$REPO" "$WORK/$ASSET.sha256" --clobber
  gh release edit "$TAG" -R "$REPO" --notes "$NOTES" >/dev/null
else
  echo "==> creating release $TAG"
  # Data releases are not software releases: keep them out of "latest".
  gh release create "$TAG" -R "$REPO" "$WORK/$ASSET" "$WORK/$ASSET.sha256" \
    --title "Physics library ${LIB}, charged particles (${VERSION})" --notes "$NOTES" \
    --target "$TARGET" --latest=false
fi

# Check what the world sees: an anonymous download whose hash matches.
URL="https://github.com/${REPO}/releases/download/${TAG}/${ASSET}"
echo "==> verifying anonymous download: $URL"
GOT="$(curl -fsSL "$URL" | "${SHA256[@]}" | cut -d' ' -f1)" \
  || { echo "anonymous download failed (is $REPO public?)" >&2; exit 1; }
WANT="$(cut -d' ' -f1 "$WORK/$ASSET.sha256")"
[[ "$GOT" == "$WANT" ]] || { echo "hash mismatch: got $GOT want $WANT" >&2; exit 1; }
echo "==> published $TAG ($WANT)"

# What every install is compared with (scripts/library_identity.py).
SRTC_NMAT="$NMAT" SRTC_LIB="$LIB" python3 - <<'PY'
import json, os
d = json.loads(os.environ["SRTC_STATUS_JSON"])
digest = {l["layer"]: l["digest"] for l in d["layers"]}
with open("data/published_library.json", "w") as f:
    json.dump({"library": os.environ["SRTC_LIB"],
               "xs_source_version": d["expected_version"],
               "pointwise_digest": digest["pointwise"],
               "multigroup_digest": digest["multigroup"],
               "neutron_data": d["neutron_data"],
               "materials": int(os.environ["SRTC_NMAT"])}, f, indent=2)
    f.write("\n")
PY
echo "==> wrote data/published_library.json; commit it with the change"
