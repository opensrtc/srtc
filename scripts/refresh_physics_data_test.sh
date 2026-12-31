#!/usr/bin/env bash
# Checks what scripts/refresh_physics_data.sh --download installs, keeps and refuses,
# in a throwaway tree with stand-ins for srtc, curl and gh. No network, no library,
# seconds; run by the fast test tier.
#
#   ./scripts/refresh_physics_data_test.sh
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
FAILS=0
check() { if eval "$2"; then printf '  ok    %s\n' "$1"; else printf '  FAIL  %s\n' "$1"; FAILS=$((FAILS + 1)); fi; }

T="$TMP/tree"
LIB="$T/data/processed/jendl-5"
BIN="$TMP/bin"
SERVED="$TMP/served"
mkdir -p "$T/scripts" "$T/data" "$BIN" "$SERVED" "$TMP/pack"
cp "$HERE/refresh_physics_data.sh" "$HERE/library_identity.py" "$T/scripts/"
cat > "$T/data/published_library.json" <<'J'
{"library": "jendl-5", "xs_source_version": "v1", "pointwise_digest": "good",
 "multigroup_digest": "mg", "neutron_data": "omitted", "materials": 2}
J

# A library here is `built` (the digest it was stamped with) and `bytes` (what it
# holds now); the stand-in srtc reports them as `srtc data status` does.
cat > "$BIN/srtc" <<'PY'
#!/usr/bin/env python3
import json, os, sys
d = sys.argv[sys.argv.index("--data-dir") + 1]
def read(n):
    try: return open(os.path.join(d, n)).read().strip()
    except OSError: return None
built, now = read("built"), read("bytes")
state = "current" if built else "absent"
content = ("match" if built == now else "mismatch") if built else "not_recorded"
def layer(n, digest, c):
    return {"layer": n, "status": state, "content": c, "digest": digest,
            "found_version": "v1" if built else None, "read_by": "test"}
print(json.dumps({"data_dir": d, "expected_version": "v1", "status": state,
                  "neutron_data": read("neutrons") or "omitted",
                  "layers": [layer("pointwise", now, content),
                             layer("multigroup", "mg", "match" if built else "not_recorded")]}))
PY
cat > "$BIN/curl" <<'SH'
#!/usr/bin/env bash
while [[ $# -gt 0 ]]; do
  case "$1" in -o) out="$2"; shift 2 ;; -w|--retry) shift 2 ;; http*) url="$1"; shift ;; *) shift ;; esac
done
[[ -n "${FAKE_HTTP:-}" ]] && { printf '%s' "$FAKE_HTTP"; exit 22; }
cp "$SERVED/$(basename "$url")" "$out" && printf 200
SH
printf '#!/bin/sh\nexit 1\n' > "$BIN/gh"
chmod +x "$BIN"/*
export SERVED PATH="$BIN:$PATH" SRTC_BIN="$BIN/srtc" SRTC_GITHUB_REPO=test/test

library() { rm -rf "$1"; mkdir -p "$1"; echo "$2" > "$1/built"; echo "$3" > "$1/bytes"; echo 1,2 > "$1/run_materials.txt"; }
serve() {
  local a=srtc-data-jendl-5-v1.tar.gz
  library "$TMP/pack/jendl-5" "$1" "$1"
  tar -C "$TMP/pack" -czf "$SERVED/$a" jendl-5
  if command -v sha256sum >/dev/null 2>&1; then ( cd "$SERVED" && sha256sum "$a" > "$a.sha256" )
  else ( cd "$SERVED" && shasum -a 256 "$a" > "$a.sha256" ); fi
}
run() { RC=0; OUT="$("$T/scripts/refresh_physics_data.sh" --no-deploy "$@" 2>&1)" || RC=$?; }
bytes() { cat "$LIB/bytes" 2>/dev/null || true; }
kept() { ls -d "$LIB".replaced-* 2>/dev/null | wc -l | tr -d ' '; }
fresh() { rm -rf "$T/data/processed"; mkdir -p "$T/data/processed"; }

echo "library download:"
serve good
fresh; run --download
check "an empty install gets the published library" '[[ $RC == 0 && $(bytes) == good && "$OUT" == *"the published library"* ]]'

run --download
check "an intact published library is left alone" '[[ $RC == 0 && $(kept) == 0 && "$OUT" == *"not downloading"* ]]'

fresh; library "$LIB" good torn; run --download
check "a damaged library is replaced, the old one kept" '[[ $RC == 0 && $(bytes) == good && $(kept) == 1 ]]'

fresh; library "$LIB" good torn; run
check "a damaged library is not built on" '[[ $RC == 1 && $(bytes) == torn && "$OUT" == *--download* ]]'

fresh; library "$LIB" mine mine; echo evaluated > "$LIB/neutrons"; run --download
check "a different current library is kept, and named as different" '[[ $RC == 0 && $(bytes) == mine && "$OUT" == *"NOT the published library"* ]]'
run --download --force
check "--force replaces it" '[[ $RC == 0 && $(bytes) == good && $(kept) == 1 ]]'

fresh; serve other; run --download
check "a release that is not the recorded library is refused" '[[ $RC == 1 && ! -e "$LIB" ]]'

fresh; serve good; export FAKE_HTTP=404; run --download
check "no such release is exit 3 (the installer then builds)" '[[ $RC == 3 ]]'
export FAKE_HTTP=000; run --download
check "a failed network is exit 1, never a reason to build" '[[ $RC == 1 && "$OUT" == *network* ]]'
unset FAKE_HTTP

[[ "$FAILS" == 0 ]] || { echo "$FAILS check(s) failed"; exit 1; }
echo "all passed"
