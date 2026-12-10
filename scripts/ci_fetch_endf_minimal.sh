#!/usr/bin/env bash
# Fetch the smallest JENDL-5 ENDF subset the physics tier needs.
#
# The set is driven by what the gated tests transport through, NOT by what is
# cheap: a material missing here is built on demand at run time, and that rebuild
# rewrites em_stopping.h5 in place while other tests in the same target are
# reading it. See the POINTWISE_MATERIALS comment in scripts/ci_run_tests.sh.
#
# Full library mirrors: scripts/download_iaea_endf_libraries.sh
#
#   ./scripts/ci_fetch_endf_minimal.sh            # IAEA, falling back to the GitHub mirror
#   ./scripts/ci_fetch_endf_minimal.sh --publish  # create the mirror release from local files
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ENDF_ROOT="${SRTC_REFERENCE_DIR:-$ROOT/data/reference}/endf/jendl-5"
BASE="https://www-nds.iaea.org/public/download-endf/JENDL-5"

# Al + Si natural composition: proton, neutron, electron, and photo sublibraries.
# Fe: natural iron's four stable isotopes (Fe-54 5.8%, Fe-56 91.8%, Fe-57 2.1%,
# Fe-58 0.3%) for p/n plus the natural-element e/photo evaluations, so
# tests/reference_oltaris_spectra.rs can synthesize the Fe run library in CI and
# tests/reference_phits_neutron_iron.rs compares NATURAL iron with PHITS: with
# Fe-56 alone (until 2026-12) the iron's resonance windows and (n,p) channels
# differed enough to move its 10-20 MeV band and secondary protons off the
# full library's values.
FILES=(
  p/p_013-AL-27_1325.zip
  p/p_014-Si-28_1425.zip
  p/p_014-Si-29_1428.zip
  p/p_014-Si-30_1431.zip
  n/n_013-Al-27_1325.zip
  n/n_014-Si-28_1425.zip
  n/n_014-Si-29_1428.zip
  n/n_014-Si-30_1431.zip
  n/n_014-Si-31_1434.zip
  n/n_014-Si-32_1437.zip
  e/e_013-Al-0_1300.zip
  e/e_014-Si-0_1400.zip
  photo/photo_013-Al-0_1300.zip
  photo/photo_014-Si-0_1400.zip
  p/p_026-Fe-54_2625.zip
  p/p_026-Fe-56_2631.zip
  p/p_026-Fe-57_2634.zip
  p/p_026-Fe-58_2637.zip
  n/n_026-Fe-54_2625.zip
  n/n_026-Fe-56_2631.zip
  n/n_026-Fe-57_2634.zip
  n/n_026-Fe-58_2637.zip
  e/e_026-Fe-0_2600.zip
  photo/photo_026-Fe-0_2600.zip
  # Tungsten: deterministic_raytrace's Al/Fe/W multilayer, and the pinned W
  # electron deficit in dose_depth_materials.
  p/p_074-W-184_7437.zip
  n/n_074-W-184_7437.zip
  e/e_074-W-0_7400.zip
  photo/photo_074-W-0_7400.zip
  # Copper, and the carbon + hydrogen that polyethylene is made of. Both are
  # shield materials in dose_depth_materials, which covers the Z spread; they are
  # also the only COMPOUND in the pointwise set, and a pure element cannot detect
  # a mixture-weighting error because atom and weight fractions coincide there.
  p/p_029-Cu-63_2925.zip
  p/p_029-Cu-65_2931.zip
  n/n_029-Cu-63_2925.zip
  n/n_029-Cu-65_2931.zip
  e/e_029-Cu-0_2900.zip
  photo/photo_029-Cu-0_2900.zip
  p/p_006-C-12_0625.zip
  n/n_006-C-12_0625.zip
  e/e_006-C-0_0600.zip
  photo/photo_006-C-0_0600.zip
  p/p_001-H-1_0125.zip
  n/n_001-H-1_0125.zip
  e/e_001-H-0_0100.zip
  photo/photo_001-H-0_0100.zip
  # Oxygen, for the water arm of nist_photon_attenuation -- the one check against
  # an authoritative external number (NIST XCOM) with no modelling in between,
  # and the only one covering compounds.
  p/p_008-O-16_0825.zip
  n/n_008-O-16_0825.zip
  e/e_008-O-0_0800.zip
  photo/photo_008-O-0_0800.zip
  # Boron: every compendium carbon (the graphite of MG_MATERIALS among them)
  # carries a 1 ppm boron impurity, and build-multigroup refuses a material
  # with no photon evaluation for one of its elements. JENDL-5 has no proton
  # evaluation for boron; the build reports that and leaves its 1 ppm out of
  # the hadron block.
  n/n_005-B-10_0525.zip
  n/n_005-B-11_0528.zip
  e/e_005-B-0_0500.zip
  photo/photo_005-B-0_0500.zip
)

# Mirror: the same files as a GitHub release asset, for when the IAEA refuses
# scripted downloads (since late 2026 www-nds.iaea.org answers them with a
# Cloudflare browser challenge, HTTP 403). The tag carries a hash of FILES, so a
# changed list never silently reuses an old mirror; `--publish` creates it from a
# checkout that has the files. LC_ALL=C: `sort` orders these names differently
# under en_US.UTF-8 than under the runners' C locale, which gave a maintainer's
# machine and CI two different tags for the same list.
LIST_HASH="$(printf '%s\n' "${FILES[@]}" | LC_ALL=C sort | { sha256sum 2>/dev/null || shasum -a 256; } | cut -c1-12)"
MIRROR_TAG="endf-jendl-5-minimal-${LIST_HASH}"
MIRROR_ASSET="${MIRROR_TAG}.tar.gz"

github_repo() {
  if [[ -n "${SRTC_GITHUB_REPO:-}" ]]; then echo "$SRTC_GITHUB_REPO"; return; fi
  local url
  url="$(git -C "$ROOT" remote get-url origin 2>/dev/null || true)"
  if [[ "$url" =~ github\.com[:/]([^/]+/[^/]+)$ ]]; then echo "${BASH_REMATCH[1]%.git}"; else echo "opensrtc/srtc"; fi
}

# Mirror lookup order: the repo above, then the public project home (see
# refresh_physics_data.sh). SRTC_GITHUB_REPO, when set, is the only place tried.
github_repos() {
  local first
  first="$(github_repo)"
  echo "$first"
  [[ -z "${SRTC_GITHUB_REPO:-}" && "$first" != "opensrtc/srtc" ]] && echo "opensrtc/srtc"
  return 0
}

sha_check() {  # sha256sum on Linux, shasum on macOS
  if command -v sha256sum >/dev/null 2>&1; then sha256sum -c "$1"; else shasum -a 256 -c "$1"; fi
}

if [[ "${1:-}" == "--publish" ]]; then
  command -v gh >/dev/null || { echo "--publish needs gh" >&2; exit 1; }
  for rel in "${FILES[@]}"; do
    [[ -f "${ENDF_ROOT}/${rel}" ]] || { echo "missing ${ENDF_ROOT}/${rel}" >&2; exit 1; }
  done
  if gh release view "$MIRROR_TAG" -R "$(github_repo)" >/dev/null 2>&1; then
    echo "==> mirror $MIRROR_TAG already published"; exit 0
  fi
  work="$(mktemp -d)"; trap 'rm -rf "$work"' EXIT
  tar -C "$(dirname "$ENDF_ROOT")" -czf "$work/$MIRROR_ASSET" \
    $(printf 'jendl-5/%s ' "${FILES[@]}")
  ( cd "$work" && { sha256sum "$MIRROR_ASSET" 2>/dev/null || shasum -a 256 "$MIRROR_ASSET"; } > "$MIRROR_ASSET.sha256" )
  gh release create "$MIRROR_TAG" -R "$(github_repo)" "$work/$MIRROR_ASSET" "$work/$MIRROR_ASSET.sha256" \
    --title "Minimal JENDL-5 ENDF subset (${LIST_HASH})" --latest=false \
    --notes "Mirror of the ${#FILES[@]} JENDL-5 evaluations listed in scripts/ci_fetch_endf_minimal.sh, as published by IAEA NDS (${BASE}). Used when the IAEA refuses scripted downloads. JENDL-5 is the Japan Atomic Energy Agency's evaluation (c) JAEA; cite: O. Iwamoto et al., Japanese evaluated nuclear data library version 5: JENDL-5, J. Nucl. Sci. Technol. 60(1), 1-60 (2023), doi:10.1080/00223131.2022.2141903."
  echo "==> published $MIRROR_TAG"
  exit 0
fi

fetch_mirror() {
  local repo url work got=""
  work="$(mktemp -d)"
  for repo in $(github_repos); do
    url="https://github.com/${repo}/releases/download/${MIRROR_TAG}"
    echo "==> IAEA download refused or failed; using mirror ${repo}@${MIRROR_TAG}"
    if curl -fsSL --retry 3 -o "$work/$MIRROR_ASSET" "$url/$MIRROR_ASSET" \
       && curl -fsSL --retry 3 -o "$work/$MIRROR_ASSET.sha256" "$url/$MIRROR_ASSET.sha256"; then
      got="$repo"; break
    elif command -v gh >/dev/null 2>&1 && gh auth status >/dev/null 2>&1 \
       && gh release download "$MIRROR_TAG" -R "$repo" \
            --pattern "$MIRROR_ASSET" --pattern "$MIRROR_ASSET.sha256" --dir "$work" --clobber; then
      got="$repo"; break
    fi
  done
  [[ -n "$got" ]] || { echo "error: mirror ${MIRROR_TAG} unavailable (private repo? gh auth login)" >&2; rm -rf "$work"; exit 1; }
  ( cd "$work" && sha_check "$MIRROR_ASSET.sha256" )
  # Only fill in what is missing; never overwrite a file already in the store.
  # Unpack aside and move file by file: GNU tar's --skip-old-files does not exist
  # in macOS's bsdtar, and the flag both share (-k) is an error in GNU tar >= 1.28
  # when a file is already there.
  mkdir -p "$work/unpacked"
  tar -C "$work/unpacked" -xzf "$work/$MIRROR_ASSET"
  local rel
  for rel in "${FILES[@]}"; do
    [[ -f "${ENDF_ROOT}/${rel}" ]] && continue
    [[ -f "$work/unpacked/jendl-5/${rel}" ]] || { echo "error: mirror lacks ${rel}" >&2; rm -rf "$work"; exit 1; }
    mkdir -p "$(dirname "${ENDF_ROOT}/${rel}")"
    mv "$work/unpacked/jendl-5/${rel}" "${ENDF_ROOT}/${rel}"
  done
  rm -rf "$work"
}

echo "==> Fetching minimal JENDL-5 ENDF for CI into ${ENDF_ROOT}"
NEED_MIRROR=0
for rel in "${FILES[@]}"; do
  dest="${ENDF_ROOT}/${rel}"
  mkdir -p "$(dirname "$dest")"
  if [[ -f "$dest" ]]; then
    echo "    skip (exists) ${rel}"
    continue
  fi
  echo "    fetch ${rel}"
  if ! curl -fsSL --retry 3 --max-time 120 -o "$dest.part" "${BASE}/${rel}"; then
    rm -f "$dest.part"
    NEED_MIRROR=1
    break   # the IAEA refuses all or nothing; don't hammer it 40 times
  fi
  mv "$dest.part" "$dest"
done
if [[ "$NEED_MIRROR" == 1 ]]; then
  fetch_mirror
fi
for rel in "${FILES[@]}"; do
  [[ -f "${ENDF_ROOT}/${rel}" ]] || { echo "error: still missing ${rel}" >&2; exit 1; }
done

for sub in e photo; do
  if [[ ! -d "${ENDF_ROOT}/${sub}" ]]; then
    echo "error: missing required ENDF folder ${ENDF_ROOT}/${sub}" >&2
    exit 1
  fi
done

echo "==> Minimal ENDF ready (${#FILES[@]} files)"
