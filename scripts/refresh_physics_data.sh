#!/usr/bin/env bash
# Bring a physics library up to date with the cross-section code, then push it to
# the deployed stack.
#
# Why this exists: the digest that decides "current" is a hash of the cross-section
# SOURCES (scripts/data_version.sh — srtc-data/src, data/manifests, data/compendium,
# data/reference/isotopes.csv, data/reference/stopping, data/reference/hadron_he,
# data/reference/ion_frag). Any edit under those paths — including one that
# changes no physics, like adding a `pub use` — disowns every built library, and the
# viewer then refuses transport runs with a 409. Recovering meant remembering which
# of two commands rebuilds which half, in which order, and how to get the result
# into the container's volume. That is this script.
#
# The two layers are independently built and independently stale-able:
#
#   pointwise    hadronic.h5, em_*.h5, materials.h5   `srtc data process-run`
#                read by 1D forward MC
#   multigroup   multigroup_coupled.h5                `srtc data build-multigroup`
#                read by 3D forward MC and 3D adjoint MC
#
# Only what is actually behind gets rebuilt. `build-multigroup` merges by default and,
# against a stale stamp, declines to reuse the existing tables and rebuilds every
# material the file holds — so a small --materials set recovers a whole library, and
# passing run_materials.txt would be wrong (it records the POINTWISE material set).
#
# Usage:
#   scripts/refresh_physics_data.sh                  # rebuild stale layers, then reload the volume
#   scripts/refresh_physics_data.sh --check          # report only, change nothing
#   scripts/refresh_physics_data.sh --no-deploy      # rebuild locally, leave the stack alone
#   scripts/refresh_physics_data.sh --dir data/processed/jendl-5 --materials Al,Si,Fe
#   scripts/refresh_physics_data.sh --download       # fetch the published library instead
#   scripts/refresh_physics_data.sh --download --force   # ... even when this one is current
#   scripts/refresh_physics_data.sh --archive <srtc-data-....tar.gz>   # same, from a local file
#
# --download fetches the GitHub release `data-<lib>-<expected version>` (published by
# scripts/publish_physics_data.sh) instead of rebuilding: the prebuilt CHARGED-PARTICLE
# library of the standard materials, which is what the installers give a new user.
# It needs no raw evaluations. It tries a plain HTTPS download (public repository),
# then `gh` (a private one needs `gh auth login`). The repository is SRTC_GITHUB_REPO,
# else this checkout's GitHub origin, else opensrtc/srtc. The archive's SHA-256 is
# verified, and the unpacked library must read `current` with matching content digests
# under THIS binary before it replaces anything; the old directory is kept beside it
# as <dir>.replaced-<timestamp>. A library that is current and intact is not downloaded
# again unless --force is given; one whose files changed after they were built is. The
# result is compared with data/published_library.json (scripts/library_identity.py), so
# a library that is current but is not the published one is named as such.
# Exit 3 means GitHub answered that no library is published for this version; a
# network failure is exit 1. There is no prebuilt FULL library (neutron transport):
# build that yourself, docs/DOWNLOADING_NUCLEAR_DATA.md.
#
# --archive <file> installs a release archive already on disk (with its .sha256
# beside it), for a host with no network. The same checks apply, and the archive
# must be for this binary's version.
#
# Rebuilding (no --download) reads the raw evaluations in data/reference/endf; fetch
# them first with scripts/fetch_evaluations.py (scripts/fetch_physics_data.sh does
# both, and is the way to build a library from scratch).
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

DIR="data/processed/jendl-5"
MATERIALS="Al,Si"
MATERIALS_GIVEN=0
CHECK_ONLY=0
DEPLOY=1
DOWNLOAD=0
FORCE=0
ARCHIVE=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --check) CHECK_ONLY=1; shift ;;
    --no-deploy) DEPLOY=0; shift ;;
    --download) DOWNLOAD=1; shift ;;
    --force) FORCE=1; shift ;;
    --full)
      echo "--full: there is no prebuilt full library; build one with" >&2
      echo "    ./scripts/fetch_physics_data.sh --full [--neutrons]   (see its --help)" >&2
      exit 2 ;;
    --archive) DOWNLOAD=1; ARCHIVE="$2"; shift 2 ;;
    --dir) DIR="$2"; shift 2 ;;
    --materials) MATERIALS="$2"; MATERIALS_GIVEN=1; shift 2 ;;
    -h|--help) sed -n '2,/^set -euo/p' "$0" | sed '$d'; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done

SRTC="${SRTC_BIN:-target/release/srtc}"
if [[ ! -x "$SRTC" ]]; then
  echo "==> building $SRTC"
  cargo build --release
fi

# `srtc data status` is the single reading of the stamp — the viewer asks the same
# binary the same question, so operator and GUI can never disagree about what is stale.
status_json() { "$SRTC" data status --data-dir "$DIR"; }

# The JSON travels in the environment rather than on stdin, so each helper below
# can be a quoted heredoc — no shell/Python quoting to get wrong.
export SRTC_STATUS_JSON
SRTC_STATUS_JSON="$(status_json)"

report() {
  python3 - <<'PY'
import json, os
d = json.loads(os.environ["SRTC_STATUS_JSON"])
print(f"physics library : {d['data_dir']}")
print(f"expects         : {d['expected_version']}")
print(f"overall         : {d['status']}")
for l in d["layers"]:
    found = l["found_version"] or "-"
    print(f"  {l['layer']:<11} {l['status']:<10} {found:<18} ({l['read_by']})")
PY
}
report

# Which layers need work. Empty output means nothing to do.
STALE_LAYERS="$(python3 - <<'PY'
import json, os
d = json.loads(os.environ["SRTC_STATUS_JSON"])
print(" ".join(l["layer"] for l in d["layers"] if l["status"] in ("stale", "unstamped", "absent")))
PY
)"

# Current by version, but not the bytes that were built (a truncated copy, a disk
# error). The version alone used to pass these, and --download left them in place.
DAMAGED_LAYERS="$(python3 - <<'PY'
import json, os
d = json.loads(os.environ["SRTC_STATUS_JSON"])
print(" ".join(l["layer"] for l in d["layers"] if l.get("content") == "mismatch"))
PY
)"

identity() { python3 "$ROOT/scripts/library_identity.py" --srtc "$SRTC" --dir "$1"; }

if [[ -n "$DAMAGED_LAYERS" ]]; then
  echo "==> DAMAGED layer(s): $DAMAGED_LAYERS (the files are not the ones that were built)"
elif [[ -z "$STALE_LAYERS" ]]; then
  echo "==> already current; nothing to rebuild"
  echo "==> $(identity "$DIR" || true)"
else
  echo "==> stale layer(s): $STALE_LAYERS"
fi

if [[ "$CHECK_ONLY" == 1 ]]; then
  exit 0
fi

# Fetch the published library for this binary's expected version and swap it in.
# GitHub "owner/repo" holding the data releases: SRTC_GITHUB_REPO, else this
# checkout's origin when it is a GitHub URL, else the project's home.
github_repo() {
  if [[ -n "${SRTC_GITHUB_REPO:-}" ]]; then echo "$SRTC_GITHUB_REPO"; return; fi
  local url
  url="$(git remote get-url origin 2>/dev/null || true)"
  if [[ "$url" =~ github\.com[:/]([^/]+/[^/]+)$ ]]; then
    echo "${BASH_REMATCH[1]%.git}"
  else
    echo "opensrtc/srtc"
  fi
}

# Where to look, in order: the repo above, then the public project home. A clone of
# a private repo (or a fork that publishes nothing) still gets the public library,
# without a `gh auth login`. SRTC_GITHUB_REPO, when set, is the only place tried.
github_repos() {
  local first
  first="$(github_repo)"
  echo "$first"
  [[ -z "${SRTC_GITHUB_REPO:-}" && "$first" != "opensrtc/srtc" ]] && echo "opensrtc/srtc"
  return 0
}

# One release asset into a directory: plain HTTPS first (a public repository needs
# nothing installed), then gh, which also reads a private one when authenticated.
# HTTP_CODE is left at what GitHub said, so "no such release" (404) can be told from
# a network that failed.
HTTP_CODE=""
fetch_asset() {
  local repo="$1" tag="$2" name="$3" dir="$4"
  HTTP_CODE="$(curl -fsSL --retry 3 -o "$dir/$name" -w '%{http_code}' \
      "https://github.com/${repo}/releases/download/${tag}/${name}")" && return 0
  rm -f "$dir/$name"
  command -v gh >/dev/null 2>&1 && gh auth status >/dev/null 2>&1 \
    && gh release download "$tag" -R "$repo" --pattern "$name" --dir "$dir" --clobber
}

download_library() {
  local version lib tag asset parent work repo
  version="$(python3 -c 'import json,os; print(json.loads(os.environ["SRTC_STATUS_JSON"])["expected_version"])')"
  lib="$(basename "$DIR")"
  tag="data-${lib}-${version}"
  asset="srtc-data-${lib}-${version}.tar.gz"
  parent="$(dirname "$DIR")"
  mkdir -p "$parent"
  # Stage beside the target so the final move is a same-filesystem rename.
  work="$(mktemp -d "$parent/.download-XXXXXX")"
  DL_WORK="$work"
  trap 'rm -rf "${DL_WORK:-}"' EXIT
  local got="" tried="" unreachable=""
  if [[ -n "$ARCHIVE" ]]; then
    [[ "$(basename "$ARCHIVE")" == "$asset" ]] \
      || { echo "$ARCHIVE is not $asset (the archive for this binary's version $version)" >&2; exit 1; }
    [[ -f "$ARCHIVE" && -f "$ARCHIVE.sha256" ]] \
      || { echo "need $ARCHIVE and $ARCHIVE.sha256" >&2; exit 1; }
    cp "$ARCHIVE" "$ARCHIVE.sha256" "$work/"
    got="local file"
  fi
  for repo in $( [[ -n "$got" ]] || github_repos ); do
    echo "==> downloading $tag from $repo"
    # Plain HTTPS first (works for a public repository, needs nothing installed);
    # then gh, which also reads a private one when authenticated.
    if fetch_asset "$repo" "$tag" "$asset" "$work" \
       && fetch_asset "$repo" "$tag" "$asset.sha256" "$work"; then
      got="$repo"; break
    fi
    [[ "$HTTP_CODE" == 404 ]] || unreachable="$repo (HTTP ${HTTP_CODE:-000})"
    tried="${tried:+$tried, }$repo"
  done
  # Only a 404 everywhere means there is nothing to download. Exit 3 sends the
  # installer off to BUILD a library, which a dropped connection must not do.
  if [[ -z "$got" && -n "$unreachable" ]]; then
    echo "the download of $tag from $unreachable failed. Check the network and" >&2
    echo "run this again; nothing was changed." >&2
    exit 1
  fi
  if [[ -z "$got" ]]; then
    echo "could not download release $tag (tried: $tried)." >&2
    echo "  - no library published for version $version? A checkout whose cross-section" >&2
    echo "    sources differ from a published one (a development branch) has none: build" >&2
    echo "    it with ./scripts/fetch_physics_data.sh, or publish one with" >&2
    echo "    scripts/publish_physics_data.sh" >&2
    echo "  - private repository? install gh and run 'gh auth login' first" >&2
    # 3 = nothing to download (the installer falls back to building); 1 = anything else.
    exit 3
  fi
  # sha256sum on Linux, shasum on macOS; same check-file format.
  if command -v sha256sum >/dev/null 2>&1; then
    ( cd "$work" && sha256sum -c "$asset.sha256" )
  else
    ( cd "$work" && shasum -a 256 -c "$asset.sha256" )
  fi
  mkdir "$work/unpacked"
  tar -C "$work/unpacked" -xzf "$work/$asset"
  [[ -d "$work/unpacked/$lib" ]] || { echo "archive does not contain $lib/" >&2; exit 1; }
  # The stamp travels inside the archive, so the server-side check is the real gate:
  # it must be current, with content digests matching, under this binary.
  SRTC_STATUS_JSON="$("$SRTC" data status --data-dir "$work/unpacked/$lib")" python3 - <<'PY'
import json, os, sys
d = json.loads(os.environ["SRTC_STATUS_JSON"])
bad = [l["layer"] for l in d["layers"] if l["status"] != "current" or l.get("content") != "match"]
if d["status"] != "current" or bad:
    sys.exit(f"downloaded library is not current under this binary: {d['status']} {bad}")
PY
  # And it must be the library the code names, not merely one that reads current:
  # that is what makes a Mac and a Linux install the same.
  local who rc=0
  who="$(identity "$work/unpacked/$lib")" || rc=$?
  echo "==> downloaded: $who"
  case "$rc" in
    0|13) ;;   # 13: a version whose record is not committed yet
    *) echo "refusing it: data/published_library.json records other content for this version" >&2
       exit 1 ;;
  esac
  if [[ -e "$DIR" ]]; then
    local keep="${DIR}.replaced-$(date +%Y%m%d-%H%M%S)"
    echo "==> keeping the old library as $keep"
    mv "$DIR" "$keep"
  fi
  mv "$work/unpacked/$lib" "$DIR"
  echo "==> installed $tag into $DIR"
}

if [[ "$DOWNLOAD" == 1 ]]; then
  if [[ -z "$STALE_LAYERS$DAMAGED_LAYERS" && "$FORCE" == 0 ]]; then
    echo "==> --download: library already current; not downloading (--force replaces it)"
  else
    download_library
    SRTC_STATUS_JSON="$(status_json)"
    report
  fi
  STALE_LAYERS=""   # nothing left for the rebuild path below
fi

# Rebuilding merges with what the library holds and stamps the result, which would
# certify the damaged tables. Replace such a library instead.
if [[ "$DOWNLOAD" == 0 && -n "$DAMAGED_LAYERS" ]]; then
  echo "error: not building on a damaged library. Replace it:" >&2
  echo "    ./scripts/refresh_physics_data.sh --download --no-deploy   # the published library" >&2
  echo "    ./scripts/fetch_physics_data.sh   # or rebuild it, same kind and materials" >&2
  exit 1
fi

# Rebuild into a STAGING copy and swap it in only once it reads current. Building in
# place truncated em_stopping.h5 to 0 bytes on 2026-11-28 when another process held
# the library open (HDF5 file lock, errno 11): a failed or concurrent rebuild must
# never leave the directory a running viewer or test reads half-written.
LIVE_DIR="$DIR"
if [[ -n "$STALE_LAYERS" ]]; then
  STAGE_DIR="$(dirname "$LIVE_DIR")/.$(basename "$LIVE_DIR").building-$$"
  rm -rf "$STAGE_DIR"
  if [[ -d "$LIVE_DIR" ]]; then cp -a "$LIVE_DIR" "$STAGE_DIR"; else mkdir -p "$STAGE_DIR"; fi
  trap 'rm -rf "${STAGE_DIR:-}"' EXIT
  DIR="$STAGE_DIR"
  echo "==> building in staging copy $STAGE_DIR"
fi

# Pointwise first: `build-multigroup` synthesizes from the pointwise HDF5 in the same
# directory, so rebuilding multigroup against tables that are about to be replaced
# would produce a library whose two halves came from different evaluations.
if [[ " $STALE_LAYERS " == *" pointwise "* ]]; then
  # `process-run` REPLACES the pointwise set with exactly --materials. Every
  # material it leaves out falls back to a 4-point synthesized placeholder, and
  # `build-multigroup` then synthesizes those materials from the placeholder too.
  # So without an explicit --materials, rebuild what the library already holds
  # (run_materials.txt, compendium ids) plus Al,Si. Defaulting to Al,Si alone
  # silently stripped Fe/W/Cu/polyethylene to placeholders on 2026-11-25.
  POINTWISE_MATERIALS="$MATERIALS"
  if [[ "$MATERIALS_GIVEN" == 0 && -s "$DIR/run_materials.txt" ]]; then
    POINTWISE_MATERIALS="$(python3 - "$DIR/run_materials.txt" "$MATERIALS" <<'PY'
import csv, sys
ids = [i for i in open(sys.argv[1]).read().strip().split(",") if i]
slug = {r["id"]: r["slug"] for r in csv.DictReader(open("data/compendium/materials.csv"))}
missing = [i for i in ids if i not in slug]
if missing:
    sys.exit(f"run_materials.txt names ids not in the compendium: {missing}")
names = [slug[i] for i in ids] + sys.argv[2].split(",")
seen, out = set(), []
for n in names:
    if n.lower() not in seen:
        seen.add(n.lower()); out.append(n)
print(",".join(out))
PY
)"
  fi
  echo "==> rebuilding pointwise layer (materials: $POINTWISE_MATERIALS)"
  "$SRTC" data process-run --materials "$POINTWISE_MATERIALS" --out "$DIR"
fi
if [[ " $STALE_LAYERS " == *" multigroup "* ]]; then
  echo "==> rebuilding multigroup layer (merging; a stale stamp rebuilds every material present)"
  "$SRTC" data build-multigroup --materials "$MATERIALS" --out "$DIR"
fi

if [[ -n "$STALE_LAYERS" ]]; then
  echo "==> after rebuild:"
  SRTC_STATUS_JSON="$(status_json)"
  report
  python3 - <<'PY'
import json, os, sys
d = json.loads(os.environ["SRTC_STATUS_JSON"])
if d["status"] != "current":
    sys.exit("rebuild did not bring the library current — see the layer states above "
             "(the live library was not touched)")
PY
  # Swap: the old directory is kept beside it, the staged one takes its name.
  if [[ -e "$LIVE_DIR" ]]; then
    KEEP="${LIVE_DIR}.replaced-$(date +%Y%m%d-%H%M%S)"
    mv "$LIVE_DIR" "$KEEP"
    echo "==> previous library kept as $KEEP"
  fi
  mv "$STAGE_DIR" "$LIVE_DIR"
  STAGE_DIR=""
  DIR="$LIVE_DIR"
  echo "==> installed the rebuilt library into $LIVE_DIR"
fi

if [[ "$DEPLOY" == 0 ]]; then
  echo "==> --no-deploy: the compose volume still holds the old libraries"
  exit 0
fi

if ! docker compose ps >/dev/null 2>&1; then
  echo "==> no compose stack here; skipping the volume reload"
  exit 0
fi

# The container cannot do this for itself: its image carries the built libraries but
# not the source checkout the synthesis reads, so `data/compendium/materials.csv` is
# missing and every in-container rebuild fails. Copying the host-built tree in is the
# supported path, and `cp -a` carries the stamp that makes the server trust it.
echo "==> reloading the srtc-data volume from data/processed"
docker compose --profile init rm -f data-init >/dev/null 2>&1 || true
docker compose --profile init up data-init

if SRTC_HEALTH_JSON="$(curl -fsS --max-time 10 http://localhost:8080/api/health 2>/dev/null)"; then
  export SRTC_HEALTH_JSON
  python3 - <<'PY'
import json, os
h = json.loads(os.environ["SRTC_HEALTH_JSON"])
print(f"==> deployed stack reports: data_status={h.get('data_status')} version={h.get('data_version')}")
PY
else
  echo "==> could not reach http://localhost:8080/api/health; check 'docker compose ps'" >&2
fi
