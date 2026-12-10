#!/usr/bin/env bash
# Fetch raw evaluated nuclear data by element (natural isotopic composition) into
# data/reference/endf, from the release scripts/publish_endf_elements.sh writes.
#
# With an element's evaluations on disk, `srtc` builds any material containing
# it — compendium or user-defined — exactly as the publishing host would. That
# is what an on-demand build needs when a run names a material the installed
# library lacks (e.g. "no photo evaluation for any naturally occurring isotope
# of Z=7": nitrogen, fixed by `--elements N`).
#
# Usage:
#   scripts/fetch_endf_elements.sh --all                       # every element
#   scripts/fetch_endf_elements.sh --elements N,Ca,82
#   scripts/fetch_endf_elements.sh --materials "Muscle Equivalent-Liquid, without sucrose",lead
#   scripts/fetch_endf_elements.sh --all --from-dir /media/usb/srtc-data/endf-elements
#   scripts/fetch_endf_elements.sh --list                      # what the release holds
#
# --materials takes compendium names, slugs or ids (data/compendium/materials.csv)
# and fetches their elements. --from-dir reads a folder holding the release's
# assets (as scripts/data_transfer.sh export writes them) instead of the network.
#
# Every asset is checked against SHA256SUMS and every unpacked file against the
# manifest. A file already in the store is never overwritten; one whose bytes
# differ from the manifest is reported and left alone.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

LIB_DIR="jendl-5"
SELECT=""
VALUE=""
FROM_DIR=""
LIST=0
ENDF_ROOT="${SRTC_REFERENCE_DIR:-$ROOT/data/reference}/endf"
while [[ $# -gt 0 ]]; do
  case "$1" in
    --all) SELECT=all; shift ;;
    --elements) SELECT=elements; VALUE="$2"; shift 2 ;;
    --materials) SELECT=materials; VALUE="$2"; shift 2 ;;
    --from-dir) FROM_DIR="$2"; shift 2 ;;
    --library) LIB_DIR="$2"; shift 2 ;;
    --list) LIST=1; shift ;;
    -h|--help) sed -n '2,25p' "$0"; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done
[[ -n "$SELECT" || "$LIST" == 1 ]] || { echo "choose --all, --elements, --materials or --list (see --help)" >&2; exit 2; }
TAG="endf-elements-${LIB_DIR}"

github_repos() {  # same lookup order as refresh_physics_data.sh
  if [[ -n "${SRTC_GITHUB_REPO:-}" ]]; then echo "$SRTC_GITHUB_REPO"; return; fi
  local url first="opensrtc/srtc"
  url="$(git remote get-url origin 2>/dev/null || true)"
  if [[ "$url" =~ github\.com[:/]([^/]+/[^/]+)$ ]]; then first="${BASH_REMATCH[1]%.git}"; fi
  echo "$first"
  [[ "$first" != "opensrtc/srtc" ]] && echo "opensrtc/srtc"
  return 0
}

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

# get <asset> -> $WORK/<asset>, from --from-dir or the release.
REPO_USED=""
get() {
  local asset="$1" repo
  if [[ -n "$FROM_DIR" ]]; then
    [[ -f "$FROM_DIR/$asset" ]] || { echo "error: $FROM_DIR/$asset not found" >&2; return 1; }
    cp "$FROM_DIR/$asset" "$WORK/$asset"
    return 0
  fi
  for repo in ${REPO_USED:-$(github_repos)}; do
    if curl -fsSL --retry 3 -o "$WORK/$asset" "https://github.com/${repo}/releases/download/${TAG}/${asset}"; then
      REPO_USED="$repo"; return 0
    fi
    if command -v gh >/dev/null 2>&1 && gh auth status >/dev/null 2>&1 \
       && gh release download "$TAG" -R "$repo" --pattern "$asset" --dir "$WORK" --clobber >/dev/null 2>&1; then
      REPO_USED="$repo"; return 0
    fi
  done
  echo "error: could not fetch $asset from release $TAG (tried: $(github_repos | tr '\n' ' '))" >&2
  return 1
}

sha_of() {  # sha256sum on Linux, shasum on macOS
  if command -v sha256sum >/dev/null 2>&1; then sha256sum "$1" | cut -d' ' -f1; else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

echo "==> reading $TAG manifest${FROM_DIR:+ from $FROM_DIR}"
get manifest.json
get SHA256SUMS
want="$(awk '$2 == "manifest.json" {print $1}' "$WORK/SHA256SUMS")"
[[ "$(sha_of "$WORK/manifest.json")" == "$want" ]] || { echo "error: manifest.json does not match SHA256SUMS" >&2; exit 1; }

if [[ "$LIST" == 1 ]]; then
  python3 - "$WORK/manifest.json" <<'PY'
import json, sys
m = json.load(open(sys.argv[1]))
tot = 0
for e in m["elements"]:
    gaps = ",".join(x["sublibrary"] for x in e["missing"])
    size = e.get("bytes") or 0
    tot += size
    print(f"Z={e['z']:3d} {e['symbol']:<2} {len(e['files']):3d} files {size/1e6:8.1f} MB" + (f"  (no {gaps})" if gaps else ""))
print(f"{sum(1 for e in m['elements'] if e['asset'])} elements, {tot/1e9:.2f} GB")
PY
  exit 0
fi

# Which elements, then which of them still lack a file -> the assets to fetch.
python3 - "$WORK/manifest.json" "$SELECT" "$VALUE" "$ENDF_ROOT" "$ROOT/data/compendium" "$WORK/problems.txt" > "$WORK/plan.txt" <<'PY'
import csv, hashlib, json, os, sys
manifest, select, value, endf_root, compendium, problems_path = sys.argv[1:7]
problems = open(problems_path, "w")
m = json.load(open(manifest))
by_z = {e["z"]: e for e in m["elements"]}
by_sym = {e["symbol"].lower(): e["z"] for e in m["elements"]}

if select == "all":
    zs = sorted(by_z)
elif select == "elements":
    zs = []
    for tok in [t.strip() for t in value.split(",") if t.strip()]:
        z = int(tok) if tok.isdigit() else by_sym.get(tok.lower())
        if z is None or z not in by_z:
            sys.exit(f"error: element {tok!r} is not in the release")
        zs.append(z)
else:  # materials -> their elements
    mats = list(csv.DictReader(open(os.path.join(compendium, "materials.csv"))))
    def find(name):
        n = name.strip().lower()
        for r in mats:
            keys = {r["id"], r["name"].lower(), r["slug"].lower()}
            keys |= {a.strip().lower() for a in r.get("aliases", "").split(";") if a.strip()}
            if n in keys:
                return r["id"]
        sys.exit(f"error: no compendium material named {name!r}")
    # Names may themselves contain commas ("Muscle Equivalent-Liquid, without
    # sucrose"): take the longest run of comma-joined tokens that names a material.
    toks, ids, i = value.split(","), [], 0
    while i < len(toks):
        for j in range(len(toks), i, -1):
            cand = ",".join(toks[i:j]).strip()
            try:
                ids.append(find(cand)); i = j; break
            except SystemExit:
                if j == i + 1:
                    raise
    zs = sorted({int(r["z"]) for r in csv.DictReader(open(os.path.join(compendium, "material_elements.csv")))
                 if r["material_id"] in ids})

def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()

for z in zs:
    e = by_z.get(z)
    if e is None or not e["asset"]:
        problems.write(f"Z={z}: not in the release (no evaluation in any library on the publishing host)\n")
        continue
    for gap in e["missing"]:
        print(f"note {e['symbol']}: no {gap['sublibrary']} evaluation in any library", file=sys.stderr)
    need = False
    for f in e["files"]:
        p = os.path.join(endf_root, f["path"])
        if not os.path.exists(p):
            need = True
        elif sha256(p) != f["sha256"]:
            problems.write(f"{p}: differs from the release's {f['library']} file (left as is; move it aside and re-run to replace it)\n")
    print(f"{e['z']} {e['symbol']} {e['asset']} {'fetch' if need else 'present'}")
PY

N_FETCH=$(grep -c ' fetch$' "$WORK/plan.txt" || true)
N_HAVE=$(grep -c ' present$' "$WORK/plan.txt" || true)
echo "==> $N_HAVE element(s) already complete, $N_FETCH to fetch into $ENDF_ROOT"

# fd 3, so nothing inside the loop (gh, curl) can consume the plan from stdin.
while read -r -u 3 z sym asset action; do
  [[ "$action" == fetch ]] || continue
  echo "    $sym (Z=$z): $asset"
  get "$asset"
  want="$(awk -v a="$asset" '$2 == a {print $1}' "$WORK/SHA256SUMS")"
  [[ -n "$want" && "$(sha_of "$WORK/$asset")" == "$want" ]] || { echo "error: $asset does not match SHA256SUMS" >&2; exit 1; }
  rm -rf "$WORK/unpack" && mkdir -p "$WORK/unpack"
  tar -C "$WORK/unpack" -xzf "$WORK/$asset"
  # Verify every file against the manifest, then move in only what is missing.
  python3 - "$WORK/manifest.json" "$z" "$WORK/unpack" "$ENDF_ROOT" <<'PY'
import hashlib, json, os, shutil, sys
manifest, z, unpack, endf_root = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
e = next(e for e in json.load(open(manifest))["elements"] if e["z"] == z)
def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()
for f in e["files"]:
    src = os.path.join(unpack, f["path"])
    if sha256(src) != f["sha256"]:
        sys.exit(f"error: {f['path']} in {e['asset']} does not match the manifest")
for f in e["files"]:
    dst = os.path.join(endf_root, f["path"])
    if not os.path.exists(dst):
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        shutil.move(os.path.join(unpack, f["path"]), dst)
PY
  rm -f "$WORK/$asset"
done 3< "$WORK/plan.txt"

if [[ -s "$WORK/problems.txt" ]]; then
  echo "error: the store is NOT complete for what was asked:" >&2
  sed 's/^/    /' "$WORK/problems.txt" >&2
  exit 1
fi
echo "==> done; evaluations in $ENDF_ROOT"
