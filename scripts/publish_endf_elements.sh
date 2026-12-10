#!/usr/bin/env bash
# Publish the raw evaluated nuclear data for every element, in its natural
# isotopic composition, as ONE GitHub release holding one asset per element.
#
# Run on a host that has the full raw store (data/reference/endf/<library>/...,
# see scripts/download_iaea_endf_libraries.sh). The receiving side is
# scripts/fetch_endf_elements.sh, and scripts/data_transfer.sh carries the same
# assets to a host with no network.
#
# What goes into an element's asset is decided by the builder itself, not by
# this script: `srtc data endf-files` lists the files EndfCatalog::resolve_element
# picks for p / n / e / photo, the only sublibraries a library build reads,
# with the same JENDL-5 -> ENDF/B-VIII.1 -> TENDL-2025 fallback cascade. So a
# host that fetched an element builds any material containing it exactly as
# this host would, and compounds stay exact (each host mixes its own; built
# per-element tables could not reproduce a compound's self-shielding or its
# compound-specific stopping powers).
#
# Layout of the release (tag `endf-elements-<library>`, e.g. endf-elements-jendl-5):
#   Z007-N.tar.gz ...    one per element: <library>/<sublibrary>/<file>.zip paths,
#                        relative to data/reference/endf
#   manifest.json        per element: asset, its SHA-256, every file with its
#                        library / sublibrary / A / atom share / SHA-256, and any
#                        sublibrary with no evaluation (reported, never hidden)
#   SHA256SUMS           every asset above, `shasum -a 256 -c` format
#
# The tag is fixed, so the release list gains one entry, not one per element or
# per change. Re-running replaces assets only with --replace.
#
# Usage:
#   scripts/publish_endf_elements.sh --dry-run         # stage + report, upload nothing
#   scripts/publish_endf_elements.sh                   # publish (refuses if the tag exists)
#   scripts/publish_endf_elements.sh --replace         # update an existing release in place
#   scripts/publish_endf_elements.sh --elements N,Fe --dry-run
#
# Refuses when an element's natural isotopes are only partly evaluated on this
# host (an incomplete store; --allow-partial overrides, knowingly).
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

LIBRARY="jendl5"
ELEMENTS=""
REPLACE=0
DRY_RUN=0
ALLOW_PARTIAL=0
REPO="${SRTC_GITHUB_REPO:-opensrtc/srtc}"
TARGET="main"
STAGE=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --library) LIBRARY="$2"; shift 2 ;;
    --elements) ELEMENTS="$2"; shift 2 ;;
    --replace) REPLACE=1; shift ;;
    --dry-run) DRY_RUN=1; shift ;;
    --allow-partial) ALLOW_PARTIAL=1; shift ;;
    --repo) REPO="$2"; shift 2 ;;
    --target) TARGET="$2"; shift 2 ;;
    --stage) STAGE="$2"; shift 2 ;;
    -h|--help) sed -n '2,37p' "$0"; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done

SRTC="${SRTC_BIN:-target/release/srtc}"
[[ -x "$SRTC" ]] || { echo "missing $SRTC — build it first (cargo build --release)" >&2; exit 1; }
ENDF_ROOT="data/reference/endf"

# The on-disk library name (jendl-5) is the cascade's first entry; the tag uses it.
LIB_DIR="$(python3 -c '
import sys
m = {"jendl5":"jendl-5","jendl-5":"jendl-5","jendl":"jendl-5","jeff40":"jeff-4.0","jeff":"jeff-4.0",
     "tendl2025":"tendl-2025","tendl":"tendl-2025","endf8":"endf-b-viii.1","endf":"endf-b-viii.1"}
print(m.get(sys.argv[1].lower(), ""))' "$LIBRARY")"
[[ -n "$LIB_DIR" ]] || { echo "unsupported --library $LIBRARY (composite is not published)" >&2; exit 2; }
TAG="endf-elements-${LIB_DIR}"

if [[ -z "$STAGE" ]]; then
  STAGE="$(mktemp -d)"
  trap 'rm -rf "$STAGE"' EXIT
fi
mkdir -p "$STAGE"

echo "==> resolving evaluations (srtc data endf-files --library $LIBRARY)"
"$SRTC" data endf-files --library "$LIBRARY" ${ELEMENTS:+--elements "$ELEMENTS"} \
  > "$STAGE/resolved.json" 2> "$STAGE/resolve.log" \
  || { cat "$STAGE/resolve.log" >&2; exit 1; }

# One tarball per element, deterministic (sorted names, fixed mtime/owner) so an
# unchanged element re-publishes byte-identical. Then the manifest + sums.
echo "==> packaging into $STAGE"
python3 - "$STAGE" "$ENDF_ROOT" "$LIB_DIR" "$(git rev-parse HEAD 2>/dev/null || echo unknown)" <<'PY'
import hashlib, io, json, os, sys, tarfile, gzip
stage, endf_root, lib_dir, commit = sys.argv[1:5]
resolved = json.load(open(os.path.join(stage, "resolved.json")))

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

manifest = {"library": lib_dir, "source_commit": commit, "elements": []}
sums = []
total = 0
for el in resolved:
    if not el["files"]:
        print(f"    skip Z={el['z']:3d} {el['symbol']:<2}: no evaluation in any sublibrary", file=sys.stderr)
        manifest["elements"].append({"z": el["z"], "symbol": el["symbol"], "asset": None,
                                     "files": [], "missing": el["missing"]})
        continue
    asset = f"Z{el['z']:03d}-{el['symbol']}.tar.gz"
    out = os.path.join(stage, asset)
    files = []
    raw = io.BytesIO()
    with tarfile.open(fileobj=raw, mode="w", format=tarfile.PAX_FORMAT) as tar:
        for f in sorted(el["files"], key=lambda f: f["path"]):
            src = os.path.join(endf_root, f["path"])
            info = tar.gettarinfo(src, arcname=f["path"])
            info.mtime, info.uid, info.gid, info.uname, info.gname = 0, 0, 0, "", ""
            info.mode = 0o644
            with open(src, "rb") as fh:
                tar.addfile(info, fh)
            files.append({**f, "sha256": sha256(src), "bytes": os.path.getsize(src)})
    with open(out, "wb") as fh:
        # mtime=0 in the gzip header too, so the bytes depend only on content.
        with gzip.GzipFile(fileobj=fh, mode="wb", mtime=0, compresslevel=9) as gz:
            gz.write(raw.getvalue())
    digest = sha256(out)
    size = os.path.getsize(out)
    total += size
    sums.append(f"{digest}  {asset}")
    manifest["elements"].append({"z": el["z"], "symbol": el["symbol"], "asset": asset,
                                 "sha256": digest, "bytes": size,
                                 "files": files, "missing": el["missing"]})
    gaps = ",".join(m["sublibrary"] for m in el["missing"])
    print(f"    Z={el['z']:3d} {el['symbol']:<2} {len(files):3d} files {size/1e6:8.1f} MB"
          + (f"   (no {gaps} evaluation)" if gaps else ""), file=sys.stderr)

with open(os.path.join(stage, "manifest.json"), "w") as f:
    json.dump(manifest, f, indent=1, sort_keys=True)
    f.write("\n")
sums.append(f"{sha256(os.path.join(stage, 'manifest.json'))}  manifest.json")
with open(os.path.join(stage, "SHA256SUMS"), "w") as f:
    f.write("\n".join(sums) + "\n")
n = sum(1 for e in manifest["elements"] if e["asset"])
print(f"==> {n} element assets, {total/1e9:.2f} GB", file=sys.stderr)
PY

# Partial isotopic coverage means a natural isotope has no evaluation in ANY
# library of the cascade on this host. The resolver then renormalizes over the
# isotopes it found (e.g. a minimal store's W-184 standing in for all of natural
# tungsten), and every host fetching that element would inherit the gap. On a
# complete store (TENDL-2025 evaluates every stable nuclide) this never fires, so
# it is fatal: it means this host's store is incomplete, not the physics.
PARTIAL="$(grep -h 'cover .* of natural abundance' "$STAGE/resolve.log" | sort -u || true)"
if [[ -n "$PARTIAL" ]]; then
  echo "$PARTIAL" | sed 's/^/    partial: /' >&2
  if [[ "$ALLOW_PARTIAL" != 1 ]]; then
    echo "error: this store lacks natural isotopes (above); publish from a complete store," >&2
    echo "       or pass --allow-partial to publish the renormalized set knowingly" >&2
    exit 1
  fi
fi

if [[ "$DRY_RUN" == 1 ]]; then
  echo "==> --dry-run: nothing uploaded (staged in $STAGE)"
  trap - EXIT
  exit 0
fi

command -v gh >/dev/null || { echo "gh (GitHub CLI) is required" >&2; exit 1; }
gh auth status >/dev/null 2>&1 || { echo "gh is not logged in: run 'gh auth login'" >&2; exit 1; }

ASSETS=()
for f in "$STAGE"/Z*.tar.gz; do ASSETS+=("$f"); done
ASSETS+=("$STAGE/manifest.json" "$STAGE/SHA256SUMS")

if gh release view "$TAG" -R "$REPO" >/dev/null 2>&1; then
  [[ "$REPLACE" == 1 ]] || { echo "release $TAG already exists on $REPO; pass --replace to update it" >&2; exit 1; }
  echo "==> updating $TAG on $REPO (${#ASSETS[@]} assets)"
  gh release upload "$TAG" -R "$REPO" --clobber "${ASSETS[@]}"
else
  echo "==> creating $TAG on $REPO (${#ASSETS[@]} assets)"
  NOTES="Raw evaluated nuclear data, one asset per element in its natural isotopic composition (data/reference/isotopes.csv): the p / n / e / photo evaluations a library build reads, chosen by \`srtc data endf-files\` (${LIB_DIR} first, then ENDF/B-VIII.1, then TENDL-2025 where ${LIB_DIR} has none — every pick is listed in manifest.json).

Fetch with \`scripts/fetch_endf_elements.sh\` (\`--all\`, \`--elements N,Fe\` or \`--materials <compendium names>\`); every file is SHA-256 verified. Move to an offline host with \`scripts/data_transfer.sh\`.

Cite the evaluations you use: JENDL-5 — O. Iwamoto et al., J. Nucl. Sci. Technol. 60(1), 1-60 (2023), doi:10.1080/00223131.2022.2141903. ENDF/B-VIII.1 — National Nuclear Data Center, Brookhaven National Laboratory. TENDL-2025 — TALYS-based Evaluated Nuclear Data Library. See THIRD_PARTY.md."
  gh release create "$TAG" -R "$REPO" --target "$TARGET" --latest=false \
    --title "Raw nuclear data by element (${LIB_DIR})" --notes "$NOTES" "${ASSETS[@]}"
fi
echo "==> published $TAG"
