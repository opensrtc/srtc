#!/usr/bin/env bash
# Render the white paper. Typst only -- no LaTeX toolchain.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

TYPST="${TYPST:-typst}"
if ! command -v "$TYPST" >/dev/null 2>&1; then
  if [[ -x "$HOME/.cargo/bin/typst" ]]; then
    TYPST="$HOME/.cargo/bin/typst"
  else
    echo "error: typst not found." >&2
    echo "  cargo install typst-cli --locked" >&2
    echo "  (or set TYPST=/path/to/typst)" >&2
    exit 1
  fi
fi

OUT="srtc-whitepaper.pdf"
if [[ "${1:-}" == "--html" ]]; then
  # For review in Google Docs: upload the .html to Drive and open it with Docs.
  HTML="srtc-whitepaper.html"
  "$TYPST" compile --features html --format html paper-html.typ "$HTML.tmp" 2>&1 \
    | grep -vE 'was ignored during (HTML|MathML) export|html export is under active development' || true
  python3 flatten_math.py "$HTML.tmp" "$HTML"
  rm -f "$HTML.tmp"
  echo "wrote $(pwd)/${HTML}"
  exit 0
fi
if [[ "${1:-}" == "--watch" ]]; then
  exec "$TYPST" watch paper.typ "$OUT"
fi

"$TYPST" compile paper.typ "$OUT"
echo "wrote $(pwd)/${OUT}"
