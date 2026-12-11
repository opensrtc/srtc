#!/usr/bin/env bash
# The raw JENDL-5 evaluations CI builds its libraries from, kept PRIVATE.
#
# A CI runner cannot fetch JENDL-5 itself (JAEA's server refuses scripted
# downloads), and SRTC redistributes no evaluated data. So the maintainer packs the
# part of their own store that CI needs — the elements of the CI, physics-tier and
# install-test materials, already unpacked and normalised by
# scripts/fetch_evaluations.py — into one archive on a PRIVATE repository's release,
# and CI downloads it with a token secret. Nothing here is public.
#
#   scripts/ci_data.sh pack                 # maintainer: pack, upload, update the pin
#   scripts/ci_data.sh fetch                # CI: download, verify, unpack, check coverage
#
# The pin (.github/ci-data.txt: repository, tag, asset, SHA-256) is committed, so a
# workflow always unpacks exactly the bytes the maintainer packed.
#
# Environment:
#   SRTC_CI_DATA_REPO   private repository holding the archive (default
#                       opensrtc/srtc-ci-data; must already exist for `pack`)
#   GH_TOKEN            for `fetch` in CI: a token that can read that repository
#                       (the workflows pass the SRTC_CI_DATA_TOKEN secret)
#   SRTC_REFERENCE_DIR  store root (default data/reference; the store is <root>/endf)
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
PIN_FILE=".github/ci-data.txt"
STORE="${SRTC_REFERENCE_DIR:-$ROOT/data/reference}/endf"
LIBS=(jendl-5 endf-b-viii.1 tendl-2025)   # JENDL-5's search order

say() { printf '==> %s\n' "$*"; }
die() { printf 'error: %s\n' "$*" >&2; exit 1; }
sha_of() { if command -v sha256sum >/dev/null 2>&1; then sha256sum "$1" | cut -d' ' -f1; else shasum -a 256 "$1" | cut -d' ' -f1; fi; }

# Every material CI builds: the CI and install-test sets plus the physics tier's lists.
ci_materials() {
  {
    grep -hv '^#' data/library_sets/ci.txt data/library_sets/install-test.txt
    eval "$(./scripts/ci_run_tests.sh print-materials)"
    printf '%s\n' "$POINTWISE_MATERIALS" "$MG_MATERIALS" | tr ',' '\n'
  } | sed '/^[[:space:]]*$/d' | sort -u | paste -sd, -
}

case "${1:-}" in
  pack)
    REPO="${SRTC_CI_DATA_REPO:-opensrtc/srtc-ci-data}"
    MATERIALS="$(ci_materials)"
    say "checking the local store covers every CI material"
    python3 scripts/fetch_evaluations.py --library jendl-5 --materials "$MATERIALS" --check \
      || die "the store at $STORE does not cover the CI materials; run scripts/fetch_evaluations.py first"
    WORK="$(mktemp -d)"; trap 'rm -rf "$WORK"' EXIT
    # The files for those materials' elements, every library in the search order,
    # plus each library's fetch marker and the SOURCES note.
    python3 - "$STORE" "$MATERIALS" "$WORK/files.txt" "${LIBS[@]}" <<'PY'
import importlib.util, os, sys
store, materials, out, *libs = sys.argv[1:]
spec = importlib.util.spec_from_file_location("fe", "scripts/fetch_evaluations.py")
fe = importlib.util.module_from_spec(spec); spec.loader.exec_module(fe)
elements = fe.material_elements(materials)
files = []
for lib in libs:
    if not os.path.isdir(os.path.join(store, lib)):
        continue
    if os.path.isfile(os.path.join(store, lib, fe.MARKER)):
        files.append(f"{lib}/{fe.MARKER}")
    for folder in fe.FOLDERS:
        d = os.path.join(store, lib, folder)
        if not os.path.isdir(d):
            continue
        for name in sorted(os.listdir(d)):
            key = fe.parse_store_name(name)
            if key and key[0] in elements:
                files.append(f"{lib}/{folder}/{name}")
if os.path.isfile(os.path.join(store, "SOURCES.md")):
    files.append("SOURCES.md")
open(out, "w").write("\n".join(files) + "\n")
print(f"    {len(files)} files for {len(elements)} elements")
PY
    TAG="ci-store-$(date -u +%Y%m%d-%H%M%S)"
    ASSET="srtc-ci-store-jendl-5.tar.gz"
    # Deterministic: sorted names, fixed owner and times, gzip without a timestamp.
    # GNU tar options: run pack on Linux (or with Homebrew gnu-tar first on PATH).
    tar --version 2>/dev/null | grep -q GNU || die "pack needs GNU tar (Linux, or brew install gnu-tar)"
    tar -C "$STORE" --owner=0 --group=0 --numeric-owner --mtime='2000-01-01 00:00:00Z' \
        -cf - -T "$WORK/files.txt" | gzip -n -9 > "$WORK/$ASSET"
    SHA="$(sha_of "$WORK/$ASSET")"
    say "packed $ASSET ($(du -h "$WORK/$ASSET" | cut -f1), sha256 $SHA)"
    gh release create "$TAG" -R "$REPO" --title "CI evaluation store $TAG" \
      --notes "Raw evaluations CI builds from (private; not for redistribution). Packed by scripts/ci_data.sh from $(git rev-parse --short HEAD)." \
      "$WORK/$ASSET"
    printf '%s %s %s %s\n' "$REPO" "$TAG" "$ASSET" "$SHA" > "$PIN_FILE"
    say "uploaded to $REPO $TAG; commit $PIN_FILE"
    ;;
  fetch)
    [[ -f "$PIN_FILE" ]] || die "no $PIN_FILE: the maintainer has not packed the CI data yet (scripts/ci_data.sh pack)"
    read -r REPO TAG ASSET SHA < "$PIN_FILE"
    [[ -n "${GH_TOKEN:-}" ]] || die "no GH_TOKEN: CI reads $REPO with the SRTC_CI_DATA_TOKEN secret"
    WORK="$(mktemp -d)"; trap 'rm -rf "$WORK"' EXIT
    say "downloading $ASSET ($TAG) from $REPO"
    gh release download "$TAG" -R "$REPO" --pattern "$ASSET" --dir "$WORK"
    [[ "$(sha_of "$WORK/$ASSET")" == "$SHA" ]] || die "$ASSET does not match the SHA-256 pinned in $PIN_FILE"
    mkdir -p "$STORE"
    tar -C "$STORE" -xzf "$WORK/$ASSET"
    say "unpacked into $STORE; checking it covers every CI material"
    python3 scripts/fetch_evaluations.py --library jendl-5 --materials "$(ci_materials)" --check
    ;;
  print-materials)
    ci_materials ;;
  *)
    sed -n '2,22p' "$0"; exit 2 ;;
esac
