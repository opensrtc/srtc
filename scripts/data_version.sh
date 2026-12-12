#!/usr/bin/env bash
# Print a short digest of the cross-section SOURCES — the inputs whose edits change
# what the physics libraries contain.
#
# This is the single implementation of that digest. Three callers hash the same way
# by shelling out here rather than reimplementing it:
#   - build.rs (srtc-rs)            → bakes it into `srtc`, which stamps every
#                                     library it writes (see provenance::write_data_stamp)
#   - crates/viewer-server/build.rs → bakes it into `srtc-viewer` as the version it
#                                     EXPECTS the mounted library to carry
#   - scripts/deploy.sh             → reports it
#
# Comparing the stamp in the data volume against the one baked into the server is
# what turns "the libraries predate the code reading them" from a silent wrong-physics
# result into a visible error. Nothing else invalidates data/processed: cargo build
# writes the processed ROOT, not the per-library subdir, so a jendl-5 tree can sit
# unchanged across arbitrarily many cross-section changes.
#
# The path list is the same one scripts/ci_run_tests.sh uses for its staleness check
# (XS_SOURCE_PATHS) and must stay in sync with it. data/reference is deliberately
# NOT included wholesale: it is the raw ENDF tree, and hashing it would cost more
# than the rebuild this guards. data/evaluations.json stands in for it: it pins the
# SHA-256 of every raw file scripts/fetch_evaluations.py installs, so a re-pinned
# evaluation (a JENDL-5 update, say) disowns every library built from the old one.
#
# find -print0 / sort -z, and sha256sum or shasum. Callers treat a non-zero exit
# as "unknown" rather than failing the build.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

PATHS=(
  srtc-data/src
  data/manifests
  data/compendium
  data/reference/isotopes.csv
  data/reference/stopping
  data/reference/hadron_he
  data/reference/ion_frag
  data/evaluations.json
)

for p in "${PATHS[@]}"; do
  if [[ ! -e "$p" ]]; then
    echo "data_version: missing source path $p" >&2
    exit 1
  fi
done

# Hash file CONTENTS AND PATHS (sha256sum prints both), so a renamed or deleted
# source changes the digest as surely as an edited one. LC_ALL=C fixes the ordering
# across locales; without it the digest depends on the caller's environment.
# macOS has no sha256sum unless coreutils is installed; `shasum -a 256` prints the
# identical "<hash>  <path>" lines, so both give the same digest.
if command -v sha256sum >/dev/null 2>&1; then
  SHA256=(sha256sum)
else
  SHA256=(shasum -a 256)
fi
digest="$(
  find "${PATHS[@]}" -type f -print0 \
    | LC_ALL=C sort -z \
    | xargs -0 "${SHA256[@]}" \
    | "${SHA256[@]}" \
    | cut -d' ' -f1
)"

# 16 hex chars: collision-irrelevant here (this compares two builds of one repo,
# it is not a security boundary) and short enough to read in a log line or the UI.
echo "${digest:0:16}"
