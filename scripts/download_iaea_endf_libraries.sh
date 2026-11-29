#!/usr/bin/env bash
# Mirror IAEA NDS evaluated nuclear data libraries into data/reference/endf/.
# Contents are gitignored. Safe to re-run: wget -c resumes partial downloads.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
REF="${SRTC_REFERENCE_DIR:-$ROOT/data/reference}"
ENDF_ROOT="$REF/endf"
LOG_DIR="$REF/.download-logs"
BASE="https://www-nds.iaea.org/public/download-endf"

mkdir -p "$ENDF_ROOT" "$LOG_DIR"

download_library() {
  local slug="$1"
  local upstream="$2"
  local dest="$ENDF_ROOT/$slug"
  local log="$LOG_DIR/${slug}.log"

  mkdir -p "$dest"
  echo "==> $(date -Is) starting $slug -> $dest" | tee -a "$log"

  wget \
    --recursive \
    --no-parent \
    --no-host-directories \
    --cut-dirs=3 \
    --continue \
    --timestamping \
    --execute robots=off \
    --reject 'index.html?*' \
    --tries=0 \
    --timeout=60 \
    --directory-prefix="$dest" \
    "${BASE}/${upstream}/" \
    2>&1 | tee -a "$log"

  echo "==> $(date -Is) finished $slug" | tee -a "$log"
}

usage() {
  cat <<EOF
Usage: $(basename "$0") [all|tendl-2025|jeff-4.0|jendl-5|endf-b-viii.1]

Mirrors IAEA NDS libraries under:
  $ENDF_ROOT/

Logs:
  $LOG_DIR/

Environment:
  SRTC_REFERENCE_DIR  Override data/reference root (default: $ROOT/data/reference)
EOF
}

run_one() {
  case "$1" in
    tendl-2025) download_library tendl-2025 TENDL-2025 ;;
    jeff-4.0) download_library jeff-4.0 JEFF-4.0 ;;
    jendl-5) download_library jendl-5 JENDL-5 ;;
    endf-b-viii.1) download_library endf-b-viii.1 ENDF-B-VIII.1 ;;
    *) echo "Unknown library: $1" >&2; usage; exit 1 ;;
  esac
}

main() {
  local target="${1:-all}"
  case "$target" in
    all)
      run_one tendl-2025
      run_one jeff-4.0
      run_one jendl-5
      run_one endf-b-viii.1
      ;;
    tendl-2025 | jeff-4.0 | jendl-5 | endf-b-viii.1)
      run_one "$target"
      ;;
    -h | --help)
      usage
      ;;
    *)
      usage
      exit 1
      ;;
  esac
}

main "$@"
