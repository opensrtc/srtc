#!/usr/bin/env bash
# Checks scripts/uninstall.sh against a throwaway HOME and a throwaway
# checkout: what it refuses, what it removes, and what it must leave alone.
# Touches nothing outside a temp directory. Seconds; run by the fast test tier.
#
#   ./scripts/uninstall_test.sh
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
UNINSTALL="$HERE/uninstall.sh"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
FAILS=0

ok()   { printf '  ok    %s\n' "$1"; }
bad()  { printf '  FAIL  %s\n' "$1"; FAILS=$((FAILS + 1)); }
check() { if eval "$2"; then ok "$1"; else bad "$1"; fi; }

# A fresh fake HOME holding a fake checkout, the installer's Node directory, a
# .zprofile with our block between the user's own lines, and bystanders.
setup() {
  rm -rf "$TMP/home"
  FAKE_HOME="$TMP/home"
  CO="$FAKE_HOME/srtc"
  mkdir -p "$CO/scripts" "$CO/srtc-data" "$CO/data/processed/jendl-5" "$CO/target/release" \
           "$FAKE_HOME/.local/share/srtc/node/bin" "$FAKE_HOME/.local/share/other" \
           "$FAKE_HOME/.cargo/bin" "$FAKE_HOME/keep"
  echo '[workspace]' > "$CO/Cargo.toml"
  echo '#!/bin/sh' > "$CO/scripts/bootstrap.sh"
  echo lib > "$CO/data/processed/jendl-5/hadronic.h5"
  echo mine > "$FAKE_HOME/keep/thesis.txt"
  ln -s "$FAKE_HOME/keep" "$CO/linked"          # a symlink out of the checkout
  cat > "$FAKE_HOME/.zprofile" <<'ZP'
export EDITOR=vi
# >>> srtc build environment >>>
export HDF5_DIR="/opt/homebrew/opt/hdf5"
# <<< srtc build environment <<<
alias ll='ls -l'
ZP
  ( cd "$CO" && git init -q . && git add -A \
      && git -c user.name=t -c user.email=t@example.invalid commit -qm init \
      && git remote add origin "$TMP/nowhere" \
      && git update-ref refs/remotes/origin/main HEAD )
}

# No docker and no pip in these runs: the script must not need either.
run() { HOME="$FAKE_HOME" PATH="/usr/bin:/bin" bash "$UNINSTALL" --keep-docker "$@" </dev/null; }

echo "uninstall.sh"

setup
out="$(run --dir "$CO" --dry-run 2>&1)"
check "a dry run lists the checkout"            'grep -qF "$CO" <<<"$out"'
check "a dry run removes nothing"               '[[ -f "$CO/Cargo.toml" && -d "$FAKE_HOME/.local/share/srtc" ]] && grep -q "srtc build environment" "$FAKE_HOME/.zprofile"'

# The confirmation is read from the terminal, not stdin (stdin is the script
# under `curl | bash`); SRTC_UNINSTALL_TTY stands in for the terminal here.
if SRTC_UNINSTALL_TTY="$TMP/no-such-tty" run --dir "$CO" >/dev/null 2>&1; then bad "without a terminal and without --yes it refuses"
else check "without a terminal and without --yes it refuses" '[[ -f "$CO/Cargo.toml" ]]'; fi

echo "yes" > "$TMP/answer"
if SRTC_UNINSTALL_TTY="$TMP/answer" run --dir "$CO" >/dev/null 2>&1; then bad "any answer but the word aborts"
else check "any answer but the word aborts" '[[ -f "$CO/Cargo.toml" && -d "$FAKE_HOME/.local/share/srtc" ]]'; fi

if run --dir "$FAKE_HOME/keep" --yes >/dev/null 2>&1; then bad "a directory that is not a checkout is refused"
else check "a directory that is not a checkout is refused" '[[ -f "$FAKE_HOME/keep/thesis.txt" ]]'; fi

mkdir -p "$FAKE_HOME/Cargo-home" && cp -r "$CO/." "$FAKE_HOME/Cargo-home/" 2>/dev/null
if HOME="$FAKE_HOME/Cargo-home" PATH="/usr/bin:/bin" bash "$UNINSTALL" --keep-docker --dir "$FAKE_HOME/Cargo-home" --yes --force </dev/null >/dev/null 2>&1
then bad "a home directory is never removed, even if it looks like a checkout"
else check "a home directory is never removed, even if it looks like a checkout" '[[ -f "$FAKE_HOME/Cargo-home/Cargo.toml" ]]'; fi

# The same home reached through a symlink (macOS: everything under /var is one).
ln -s "$FAKE_HOME/Cargo-home" "$TMP/home-link"
if HOME="$TMP/home-link" PATH="/usr/bin:/bin" bash "$UNINSTALL" --keep-docker --dir "$FAKE_HOME/Cargo-home" --yes --force </dev/null >/dev/null 2>&1
then bad "…nor when HOME is a symlink to it"
else check "…nor when HOME is a symlink to it" '[[ -f "$FAKE_HOME/Cargo-home/Cargo.toml" ]]'; fi
rm -f "$TMP/home-link"

echo scratch > "$CO/notes.txt"
if out="$(run --dir "$CO" --yes 2>&1)"; then bad "uncommitted work stops it"
else check "uncommitted work stops it, and says what" '[[ -f "$CO/notes.txt" ]] && grep -q "1 changed or untracked" <<<"$out"'; fi
check "…and nothing else was removed first"      '[[ -d "$FAKE_HOME/.local/share/srtc" ]]'

run --dir "$CO" --yes --force >/dev/null 2>&1 && rc=0 || rc=$?
check "--force removes it anyway (exit 0)"       '[[ "$rc" == 0 && ! -e "$CO" ]]'

setup
echo "uninstall" > "$TMP/answer"
SRTC_UNINSTALL_TTY="$TMP/answer" run --dir "$CO" >/dev/null 2>&1 && rc=0 || rc=$?
check "typing the word removes it"               '[[ "$rc" == 0 && ! -e "$CO" ]]'

setup
run --dir "$CO" --yes >/dev/null 2>&1 && rc=0 || rc=$?
check "a clean checkout is removed (exit 0)"     '[[ "$rc" == 0 && ! -e "$CO" ]]'
check "the private Node directory is removed"    '[[ ! -e "$FAKE_HOME/.local/share/srtc" ]]'
check "its neighbours are kept"                  '[[ -d "$FAKE_HOME/.local/share/other" ]]'
check "a symlink out of the checkout is not followed" '[[ -f "$FAKE_HOME/keep/thesis.txt" ]]'
check "only our block leaves .zprofile"          '[[ "$(cat "$FAKE_HOME/.zprofile")" == "export EDITOR=vi
alias ll='"'"'ls -l'"'"'" ]]'
check "Rust is left without --rust"              '[[ -d "$FAKE_HOME/.cargo" ]]'

out="$(run --dir "$CO" --yes 2>&1)" && rc=0 || rc=$?
check "a second run finds nothing and succeeds"  '[[ "$rc" == 0 ]] && grep -q "Nothing to remove" <<<"$out"'

# A viewer started the documented way, by a relative path from the checkout, is
# stopped; one from a checkout whose name only starts the same is not. bash under
# another name stands in for it, waiting on a pipe nobody writes to.
setup
mkfifo "$TMP/hold"; exec 9<>"$TMP/hold"
start_viewer() {   # <checkout>; sets PID
  mkdir -p "$1/target/release"
  cp "$(command -v bash)" "$1/target/release/srtc-viewer"
  ( cd "$1" && exec ./target/release/srtc-viewer -c 'read -r _' <&9 ) &
  PID=$!
}
gone() { for _ in 1 2 3 4 5 6 7 8 9 10; do kill -0 "$1" 2>/dev/null || return 0; sleep 0.2; done; return 1; }
start_viewer "$CO"; OURS=$PID
start_viewer "$FAKE_HOME/srtc-2"; THEIRS=$PID
trap 'kill "$OURS" "$THEIRS" 2>/dev/null || true; rm -rf "$TMP"' EXIT
sleep 0.5
run --dir "$CO" --yes --force >/dev/null 2>&1 && rc=0 || rc=$?
check "a viewer running from the checkout is stopped" '[[ "$rc" == 0 ]] && gone "$OURS"'
check "a viewer from another checkout is left alone"  'kill -0 "$THEIRS" 2>/dev/null'
kill "$THEIRS" 2>/dev/null || true
exec 9>&-

# The curl | bash path: the script arrives on stdin and removes ~/srtc.
setup
HOME="$FAKE_HOME" PATH="/usr/bin:/bin" bash -s -- --keep-docker --yes < "$UNINSTALL" >/dev/null 2>&1 && rc=0 || rc=$?
check "fed to bash on stdin it removes ~/srtc"   '[[ "$rc" == 0 && ! -e "$CO" ]]'

if [[ "$FAILS" -gt 0 ]]; then echo "uninstall_test: $FAILS check(s) FAILED"; exit 1; fi
echo "uninstall_test: OK"
