#!/usr/bin/env bash
# Superseded by scripts/fetch_evaluations.py, which fetches raw evaluated nuclear
# data from each evaluator's own server (SRTC no longer re-hosts any). Kept so the
# command older messages and notes name still works: it fetches every element of
# the library, which is what --all / --elements / --materials all need now (an
# evaluator's archive is unpacked whole).
#
#   scripts/fetch_endf_elements.sh [--library jendl-5] [--from-dir <downloads dir>]
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ARGS=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    --all) shift ;;
    --elements|--materials) shift 2 ;;
    --library) ARGS+=(--library "$2"); shift 2 ;;
    --from-dir) ARGS+=(--downloads "$2"); shift 2 ;;
    --list) ARGS+=(--check); shift ;;
    -h|--help) sed -n '2,9p' "$0"; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done
echo "note: scripts/fetch_endf_elements.sh is now scripts/fetch_evaluations.py" >&2
exec python3 "$ROOT/scripts/fetch_evaluations.py" ${ARGS[@]+"${ARGS[@]}"}
