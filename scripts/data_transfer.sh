#!/usr/bin/env bash
# Carry SRTC's released data to a host with no network (or no GitHub access).
#
#   On a connected machine, in a checkout of the SAME commit the target will run:
#     scripts/data_transfer.sh export /media/usb/srtc-data
#   Copy the folder over, then on the target:
#     scripts/data_transfer.sh import /media/usb/srtc-data
#
#   Or as ONE file: `export <dir> --tar` also writes <dir>.tar and <dir>.tar.sha256
#   (uncompressed: everything inside is already gzipped), and import takes it:
#     scripts/data_transfer.sh import /media/usb/srtc-data.tar
#
# What the folder holds:
#   endf-elements-<lib>/   every asset of release endf-elements-<lib>: the raw
#                          evaluations by element (natural isotopic composition),
#                          manifest.json, SHA256SUMS — what lets the target BUILD
#                          any material (scripts/fetch_endf_elements.sh)
#   library/               the prebuilt physics library for this code version
#                          (release data-<lib>-<xs_source_version>) + its .sha256
#   TRANSFER.txt           source commit and version, for the import-side check
#
# A physics library is tied to the cross-section code that built it
# (xs_source_version, scripts/data_version.sh), so the target must run the same
# commit as the export — import checks and refuses otherwise. The raw evaluations
# do not depend on the code version.
#
# export resumes: assets already in the folder with the right SHA-256 are kept.
# Options:
#   --elements-only | --library-only     carry one half
#   --library <lib>                      default jendl-5
#   --tar                                export: also pack <dir>.tar (+ .sha256);
#                                        the folder is kept so a re-export resumes
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

usage() { sed -n '2,32p' "$0"; }
[[ $# -ge 2 ]] || { usage; exit 2; }
MODE="$1"; DIR="$2"; shift 2
LIB="jendl-5"
WITH_ELEMENTS=1
WITH_LIBRARY=1
TAR=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --elements-only) WITH_LIBRARY=0; shift ;;
    --library-only) WITH_ELEMENTS=0; shift ;;
    --library) LIB="$2"; shift 2 ;;
    --tar) TAR=1; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done

say() { printf '==> %s\n' "$*"; }
die() { printf 'error: %s\n' "$*" >&2; exit 1; }
sha_check() {  # run inside the directory holding the sums file
  if command -v sha256sum >/dev/null 2>&1; then sha256sum -c --quiet "$1"; else shasum -a 256 -c --quiet "$1"; fi
}
sha_of() {
  if command -v sha256sum >/dev/null 2>&1; then sha256sum "$1" | cut -d' ' -f1; else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

VERSION="$(./scripts/data_version.sh)"
COMMIT="$(git rev-parse HEAD 2>/dev/null || echo unknown)"
ELEM_TAG="endf-elements-${LIB}"
LIB_TAG="data-${LIB}-${VERSION}"
LIB_ASSET="srtc-data-${LIB}-${VERSION}.tar.gz"

github_repos() {  # same lookup order as refresh_physics_data.sh
  if [[ -n "${SRTC_GITHUB_REPO:-}" ]]; then echo "$SRTC_GITHUB_REPO"; return; fi
  local url first="opensrtc/srtc"
  url="$(git remote get-url origin 2>/dev/null || true)"
  if [[ "$url" =~ github\.com[:/]([^/]+/[^/]+)$ ]]; then first="${BASH_REMATCH[1]%.git}"; fi
  echo "$first"
  [[ "$first" != "opensrtc/srtc" ]] && echo "opensrtc/srtc"
  return 0
}

# download <tag> <asset> <dest-dir>: plain HTTPS, then gh (private repos).
download() {
  local tag="$1" asset="$2" dest="$3" repo
  for repo in $(github_repos); do
    if curl -fsSL --retry 3 -o "$dest/$asset.part" "https://github.com/${repo}/releases/download/${tag}/${asset}"; then
      mv "$dest/$asset.part" "$dest/$asset"; return 0
    fi
    rm -f "$dest/$asset.part"
    if command -v gh >/dev/null 2>&1 && gh auth status >/dev/null 2>&1 \
       && gh release download "$tag" -R "$repo" --pattern "$asset" --dir "$dest" --clobber >/dev/null 2>&1; then
      return 0
    fi
  done
  die "could not download $asset from release $tag (tried: $(github_repos | tr '\n' ' '))"
}

export_data() {
  mkdir -p "$DIR"
  if [[ "$WITH_ELEMENTS" == 1 ]]; then
    local d="$DIR/$ELEM_TAG"
    mkdir -p "$d"
    say "exporting release $ELEM_TAG into $d"
    download "$ELEM_TAG" SHA256SUMS "$d"
    download "$ELEM_TAG" manifest.json "$d"
    # Every asset SHA256SUMS names; keep any already here with the right digest.
    local want asset n=0 kept=0
    while read -r -u 3 want asset; do
      [[ "$asset" == manifest.json ]] && continue
      if [[ -f "$d/$asset" && "$(sha_of "$d/$asset")" == "$want" ]]; then
        kept=$((kept + 1)); continue
      fi
      echo "    $asset"
      download "$ELEM_TAG" "$asset" "$d"
      n=$((n + 1))
    done 3< "$d/SHA256SUMS"
    ( cd "$d" && sha_check SHA256SUMS ) || die "$d does not verify against its SHA256SUMS"
    say "elements: $n downloaded, $kept already present, all verified"
  fi
  if [[ "$WITH_LIBRARY" == 1 ]]; then
    local d="$DIR/library"
    mkdir -p "$d"
    say "exporting release $LIB_TAG into $d"
    download "$LIB_TAG" "$LIB_ASSET.sha256" "$d"
    if [[ -f "$d/$LIB_ASSET" ]] && ( cd "$d" && sha_check "$LIB_ASSET.sha256" ) 2>/dev/null; then
      echo "    $LIB_ASSET already present"
    else
      download "$LIB_TAG" "$LIB_ASSET" "$d"
      ( cd "$d" && sha_check "$LIB_ASSET.sha256" ) || die "$LIB_ASSET does not match its .sha256"
    fi
  fi
  cat > "$DIR/TRANSFER.txt" <<EOF
source_commit = $COMMIT
xs_source_version = $VERSION
library = $LIB
exported_utc = $(date -u +%Y-%m-%dT%H:%M:%SZ)
elements = $([[ "$WITH_ELEMENTS" == 1 ]] && echo "$ELEM_TAG" || echo none)
prebuilt_library = $([[ "$WITH_LIBRARY" == 1 ]] && echo "$LIB_ASSET" || echo none)
EOF
  say "export complete: $(du -sh "$DIR" | cut -f1) in $DIR"
  if [[ "$TAR" == 1 ]]; then
    local parent name
    parent="$(cd "$(dirname "$DIR")" && pwd)"
    name="$(basename "$DIR")"
    say "packing $parent/$name.tar"
    tar -C "$parent" -cf "$parent/$name.tar.part" "$name"
    mv "$parent/$name.tar.part" "$parent/$name.tar"
    ( cd "$parent" && { sha256sum "$name.tar" 2>/dev/null || shasum -a 256 "$name.tar"; } > "$name.tar.sha256" )
    say "single file: $parent/$name.tar ($(du -sh "$parent/$name.tar" | cut -f1)) + $name.tar.sha256"
    echo "    On the target, at commit ${COMMIT:0:12}:  scripts/data_transfer.sh import $name.tar"
  else
    echo "    On the target, at commit ${COMMIT:0:12}:  scripts/data_transfer.sh import <this folder>"
  fi
}

# import from <dir>.tar: verify it, unpack beside the libraries (same filesystem,
# gitignored, and not /tmp, which is often too small), and point DIR at the result.
unpack_tar() {
  local tarfile="$1" sums="$1.sha256" unpack
  if [[ -f "$sums" ]]; then
    say "verifying $(basename "$tarfile")"
    ( cd "$(dirname "$tarfile")" && sha_check "$(basename "$sums")" ) || die "$tarfile does not match $sums; re-copy it"
  else
    echo "note: no $(basename "$sums") beside it; relying on the checksums inside the archive" >&2
  fi
  mkdir -p data/processed
  unpack="$(mktemp -d "$ROOT/data/processed/.import-XXXXXX")"
  UNPACK_DIR="$unpack"
  trap 'rm -rf "${UNPACK_DIR:-}"' EXIT
  say "unpacking into $unpack"
  tar -C "$unpack" -xf "$tarfile"
  local found
  found="$(find "$unpack" -mindepth 1 -maxdepth 2 -name TRANSFER.txt | head -1)"
  [[ -n "$found" ]] || die "$tarfile holds no TRANSFER.txt — not a data_transfer.sh export"
  DIR="$(dirname "$found")"
}

import_data() {
  if [[ -f "$DIR" && "$DIR" == *.tar ]]; then
    unpack_tar "$DIR"
  fi
  [[ -f "$DIR/TRANSFER.txt" ]] || die "$DIR/TRANSFER.txt not found — not a data_transfer.sh export"
  local src_version src_commit elem_fail=0
  src_version="$(awk -F' = ' '$1 == "xs_source_version" {print $2}' "$DIR/TRANSFER.txt")"
  src_commit="$(awk -F' = ' '$1 == "source_commit" {print $2}' "$DIR/TRANSFER.txt")"
  if [[ "$WITH_ELEMENTS" == 1 && -d "$DIR/$ELEM_TAG" ]]; then
    say "verifying and installing raw evaluations from $DIR/$ELEM_TAG"
    ( cd "$DIR/$ELEM_TAG" && sha_check SHA256SUMS ) || die "$DIR/$ELEM_TAG does not verify; re-copy it"
    # Not fatal yet: a gap in the evaluations must not stop a library that
    # verifies from being installed. Reported again, and failed, at the end.
    ./scripts/fetch_endf_elements.sh --all --library "$LIB" --from-dir "$DIR/$ELEM_TAG" || elem_fail=1
  fi
  if [[ "$WITH_LIBRARY" == 1 && -d "$DIR/library" ]]; then
    # A library is only valid for the code that built it. Refuse before touching
    # anything, rather than let the swap fail half way.
    [[ "$src_version" == "$VERSION" ]] || die "the exported library is for cross-section code $src_version
       (commit ${src_commit:0:12}); this checkout is $VERSION (commit ${COMMIT:0:12}).
       Check out ${src_commit:0:12} here, or re-export from this commit. (--elements-only still works.)"
    say "installing the prebuilt library from $DIR/library"
    ./scripts/refresh_physics_data.sh --archive "$DIR/library/$LIB_ASSET" --dir "data/processed/$LIB" --no-deploy
  fi
  if [[ -x target/release/srtc ]]; then
    say "result"
    SRTC_STATUS_JSON="$(target/release/srtc data status --data-dir "data/processed/$LIB")" python3 - <<'PY'
import json, os
d = json.loads(os.environ["SRTC_STATUS_JSON"])
print(f"    library {d['data_dir']}: {d['status']}; can build new materials: {d.get('can_rebuild')}")
PY
  fi
  [[ "$elem_fail" == 0 ]] || die "the raw evaluations are incomplete (see the fetch report above); the rest was installed"
}

case "$MODE" in
  export) export_data ;;
  import) import_data ;;
  *) usage; exit 2 ;;
esac
