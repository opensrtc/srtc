#!/usr/bin/env bash
# Remove SRTC from this machine (Linux or macOS): the opposite of
# scripts/install_linux.sh / scripts/install_mac.sh.
#
# From the checkout:
#   ./scripts/uninstall.sh --dry-run     # show what would go; change nothing
#   ./scripts/uninstall.sh               # show it, ask once, then remove it
#
# Without one (it removes ~/srtc, or --dir):
#   curl -fsSL https://raw.githubusercontent.com/opensrtc/srtc/main/scripts/uninstall.sh | bash
#
# Options:
#   --dir <path>     the SRTC checkout to remove (default: the one this script
#                    is in, else ~/srtc)
#   --dry-run        list what would be removed and stop
#   --yes            do not ask (for scripts; --dry-run first)
#   --force          remove the checkout even though it holds work that exists
#                    nowhere else (uncommitted changes, unpushed commits)
#   --keep-docker    leave the Docker stack (containers, images, volumes) alone
#   --rust           also remove the Rust toolchain (rustup self uninstall).
#                    Off by default: other projects may use it.
#   -h, --help       this text
#
# What it removes — everything SRTC put on the machine:
#   1. A running srtc-viewer started from this checkout.
#   2. The Docker stack of this checkout, if there is one (scripts/deploy.sh):
#      its containers, its images and its volumes — the physics library, every
#      job, and with accounts on, every account and saved project.
#   3. The `srtc` Python package, if pip installed it from this checkout.
#   4. Node.js under ~/.local/share/srtc (the installer's private copy for --viewer).
#   5. The "srtc build environment" block in ~/.zprofile (macOS installer).
#   6. The checkout itself: source, built binaries, physics libraries, downloaded
#      nuclear data, work directories, results.
#
# What it leaves, and says so at the end: system packages (compilers, HDF5,
# OpenSSL, git, python3), Homebrew, and Rust unless --rust. Other software
# uses them, and the installer only added the ones that were missing.
#
# Installed from the offline Docker bundle instead? That has its own:
#   ./install.sh --uninstall      (in the unpacked bundle directory)
set -euo pipefail

# Everything runs inside main(), called on the last line: under `curl | bash`
# bash must have read the whole script before it deletes anything, and when run
# from the checkout the script deletes the file it is being read from.

DIR=""
DRY_RUN=0
ASSUME_YES=0
FORCE=0
KEEP_DOCKER=0
REMOVE_RUST=0

main() {
while [[ $# -gt 0 ]]; do
  case "$1" in
    --dir) DIR="$2"; shift 2 ;;
    --dry-run) DRY_RUN=1; shift ;;
    --yes|-y) ASSUME_YES=1; shift ;;
    --force) FORCE=1; shift ;;
    --keep-docker) KEEP_DOCKER=1; shift ;;
    --rust) REMOVE_RUST=1; shift ;;
    -h|--help) sed -n '2,/^set -euo/p' "${BASH_SOURCE[0]:-$0}" 2>/dev/null | sed '$d' | sed 's/^# \{0,1\}//' \
                 || echo "see the header of scripts/uninstall.sh"; exit 0 ;;
    *) echo "unknown option: $1 (see --help)" >&2; exit 2 ;;
  esac
done

say()  { printf '\n==> %s\n' "$*"; }
die()  { printf '\nerror: %s\n' "$*" >&2; exit 1; }
size() { du -sh "$1" 2>/dev/null | cut -f1; }

is_checkout() {
  [[ -f "$1/Cargo.toml" && -f "$1/scripts/bootstrap.sh" && -d "$1/srtc-data" ]]
}

# --- Which checkout -----------------------------------------------------------
if [[ -z "$DIR" ]]; then
  SELF="${BASH_SOURCE[0]:-}"
  if [[ -n "$SELF" && -f "$SELF" ]]; then
    CAND="$(cd "$(dirname "$SELF")/.." && pwd)"
    is_checkout "$CAND" && DIR="$CAND"
  fi
  [[ -z "$DIR" ]] && DIR="${HOME}/srtc"
fi
ROOT=""
if [[ -d "$DIR" ]]; then
  ROOT="$(cd "$DIR" && pwd -P)"
  is_checkout "$ROOT" || die "$ROOT is not an SRTC checkout (no Cargo.toml + scripts/bootstrap.sh + srtc-data); nothing removed. Pass --dir <the checkout>."
  # Never a home directory, a filesystem root, or something one level below /.
  # Both sides resolved: $ROOT is, and a home reached through a symlink, or
  # macOS's /tmp and /var (links into /private), would otherwise not match.
  for keep in / "$HOME" /home /Users /root /usr /opt /var /tmp /private; do
    resolved="$(cd "$keep" 2>/dev/null && pwd -P)" || resolved="$keep"
    [[ "$ROOT" != "$keep" && "$ROOT" != "$resolved" ]] || die "refusing to remove $ROOT"
  done
  [[ "$(printf '%s' "$ROOT" | tr -cd '/' | wc -c)" -ge 2 ]] || die "refusing to remove $ROOT"
fi

PLAN=()        # human-readable lines
STEPS=()       # what to run, in order

# --- 1. A running viewer ------------------------------------------------------
VIEWER_PIDS=""
# The working directory of process $1. macOS has no /proc; lsof is in /usr/sbin.
cwd_of() {
  if [[ -d /proc/self ]]; then
    readlink "/proc/$1/cwd" 2>/dev/null || true
  else
    { PATH="$PATH:/usr/sbin" lsof -a -p "$1" -d cwd -Fn 2>/dev/null || true; } | sed -n 's/^n//p'
  fi
}
if [[ -n "$ROOT" ]] && command -v pgrep >/dev/null 2>&1; then
  for pid in $(pgrep -x srtc-viewer 2>/dev/null || true); do
    exe="$(readlink "/proc/$pid/exe" 2>/dev/null || ps -o comm= -p "$pid" 2>/dev/null || true)"
    cwd="$(cwd_of "$pid")"
    # In this checkout, not one whose name merely starts the same (srtc, srtc-2).
    case "$exe" in "$ROOT"/*) VIEWER_PIDS="$VIEWER_PIDS $pid"; continue ;; esac
    case "$cwd" in "$ROOT"|"$ROOT"/*) VIEWER_PIDS="$VIEWER_PIDS $pid" ;; esac
  done
fi
if [[ -n "$VIEWER_PIDS" ]]; then
  PLAN+=("stop the running srtc-viewer (pid$VIEWER_PIDS)")
  STEPS+=(stop_viewer)
fi

# --- 2. The Docker stack of this checkout ---------------------------------------
DOCKER_ITEMS=""
dc() { (cd "$ROOT" && docker compose --profile init "$@"); }
if [[ "$KEEP_DOCKER" == 0 && -n "$ROOT" && -f "$ROOT/docker-compose.yml" ]] \
   && command -v docker >/dev/null 2>&1 && docker info >/dev/null 2>&1; then
  # (No `| head -1` here: under pipefail a closed pipe would end the script.)
  CONFIG="$(dc config --format json 2>/dev/null || true)"
  PROJECT="$(awk -F'"' '/^ *"name": *"/ {print $4; exit}' <<<"$CONFIG")"
  [[ -z "$PROJECT" ]] && PROJECT="$(basename "$ROOT" | tr '[:upper:]' '[:lower:]' | tr -cd 'a-z0-9_-')"
  CONTAINERS="$(docker ps -aq --filter "label=com.docker.compose.project=${PROJECT}" 2>/dev/null | wc -l | tr -d ' ')"
  VOLUMES="$(docker volume ls -q --filter "label=com.docker.compose.project=${PROJECT}" 2>/dev/null | tr '\n' ' ')"
  IMAGES="$(dc config --images 2>/dev/null | grep -E "^${PROJECT}[-_]|^srtc-" | sort -u | while read -r img; do
              docker image inspect "$img" >/dev/null 2>&1 && printf '%s ' "$img"; done || true)"
  if [[ "$CONTAINERS" != 0 || -n "$VOLUMES" || -n "$IMAGES" ]]; then
    DOCKER_ITEMS=1
    PLAN+=("the Docker stack '${PROJECT}': ${CONTAINERS} container(s)")
    [[ -n "$VOLUMES" ]] && PLAN+=("  its volumes, with ALL their data (physics library, jobs, accounts, saved projects): ${VOLUMES}")
    [[ -n "$IMAGES" ]] && PLAN+=("  its images: ${IMAGES}")
    STEPS+=(remove_docker)
  fi
fi

# --- 3. The Python package ------------------------------------------------------
PIP_PY=""
if [[ -n "$ROOT" ]]; then
  for py in python3 python; do
    command -v "$py" >/dev/null 2>&1 || continue
    info="$("$py" -m pip show -f srtc 2>/dev/null || true)"
    # Only OUR package: installed from this checkout, or carrying its summary.
    if printf '%s' "$info" | grep -qF "$ROOT" \
       || printf '%s' "$info" | grep -q '^Summary: Script the SRTC space-radiation transport code'; then
      PIP_PY="$py"
      PLAN+=("the srtc Python package ($("$py" -m pip --version 2>/dev/null | cut -d' ' -f1-2), $py)")
      STEPS+=(remove_python)
      break
    fi
  done
fi

# --- 4. The installer's private Node.js -----------------------------------------
SHARE="${HOME}/.local/share/srtc"
if [[ -d "$SHARE" ]]; then
  PLAN+=("$SHARE ($(size "$SHARE")): Node.js the installer fetched for the GUI build")
  STEPS+=(remove_share)
fi

# --- 5. The macOS build-environment block ---------------------------------------
PROFILE="${HOME}/.zprofile"
BEGIN="# >>> srtc build environment >>>"
END="# <<< srtc build environment <<<"
if [[ -f "$PROFILE" ]] && grep -qF "$BEGIN" "$PROFILE"; then
  PLAN+=("the 'srtc build environment' block in $PROFILE (the rest of the file is kept)")
  STEPS+=(remove_profile_block)
fi

# --- 6. The checkout ------------------------------------------------------------
UNSAVED=""
if [[ -n "$ROOT" ]]; then
  if [[ -d "$ROOT/.git" ]] && command -v git >/dev/null 2>&1; then
    changed="$(git -C "$ROOT" status --porcelain 2>/dev/null | wc -l | tr -d ' ')"
    unpushed="$(git -C "$ROOT" log --oneline --branches --not --remotes 2>/dev/null | wc -l | tr -d ' ')"
    stashed="$(git -C "$ROOT" stash list 2>/dev/null | wc -l | tr -d ' ')"
    [[ "$changed" != 0 ]] && UNSAVED="${UNSAVED}  ${changed} changed or untracked file(s) not committed\n"
    [[ "$unpushed" != 0 ]] && UNSAVED="${UNSAVED}  ${unpushed} commit(s) that are on no remote\n"
    [[ "$stashed" != 0 ]] && UNSAVED="${UNSAVED}  ${stashed} stash(es)\n"
  fi
  PLAN+=("$ROOT ($(size "$ROOT")): source, built binaries, physics libraries, downloaded nuclear data, work directories and results")
  STEPS+=(remove_checkout)
fi

# --- 7. Rust (only on request) --------------------------------------------------
if [[ "$REMOVE_RUST" == 1 ]]; then
  if [[ -x "${HOME}/.cargo/bin/rustup" ]]; then
    PLAN+=("the Rust toolchain: ~/.rustup and ~/.cargo ($(size "${HOME}/.rustup"), $(size "${HOME}/.cargo")) — every Rust project on this account loses it")
    STEPS+=(remove_rust)
  else
    echo "note: --rust given, but there is no rustup in ~/.cargo/bin; Rust is left as it is"
  fi
fi

# --- Show the plan --------------------------------------------------------------
if [[ ${#PLAN[@]} -eq 0 ]]; then
  say "Nothing to remove: no SRTC checkout at $DIR, and nothing of SRTC's elsewhere."
  exit 0
fi
say "This removes SRTC from this machine:"
for line in "${PLAN[@]}"; do printf '  - %s\n' "$line"; done
printf '\nLeft in place (other software may use them):\n'
[[ "$REMOVE_RUST" == 0 && -d "${HOME}/.cargo" ]] && printf '  - Rust (~/.cargo, ~/.rustup). Remove it too with --rust.\n'
printf '  - system packages the installer may have added (C toolchain, HDF5, OpenSSL, pkg-config, git, python3)\n'
[[ "$(uname -s)" == "Darwin" ]] && printf '  - Homebrew and what it installed (hdf5, openssl, pkg-config)\n'
[[ "$KEEP_DOCKER" == 1 ]] && printf '  - the Docker stack (--keep-docker)\n'
printf '  - nuclear-data files you downloaded yourself, if any are still in ~/Downloads\n'

if [[ -n "$UNSAVED" ]]; then
  printf '\nWARNING: %s holds work that exists nowhere else:\n' "$ROOT"
  printf '%b' "$UNSAVED"
  if [[ "$FORCE" == 0 && "$DRY_RUN" == 0 ]]; then
    die "not removing it. Commit and push (or copy out) what you want to keep, or pass --force to delete it too."
  fi
fi

if [[ "$DRY_RUN" == 1 ]]; then
  [[ -n "$UNSAVED" && "$FORCE" == 0 ]] && printf '\n(a real run would stop here unless given --force)\n'
  say "Dry run: nothing was changed."
  exit 0
fi

if [[ "$ASSUME_YES" == 0 ]]; then
  # Under `curl | bash` stdin is the script; ask the terminal itself.
  # (SRTC_UNINSTALL_TTY: what the test suite answers through.)
  if ! { exec 3<"${SRTC_UNINSTALL_TTY:-/dev/tty}"; } 2>/dev/null; then
    die "no terminal to confirm on. Re-run with --yes (after a --dry-run) to remove without asking."
  fi
  printf '\nNone of this can be undone. Type "uninstall" to go ahead: '
  read -r reply <&3 || reply=""
  exec 3<&-
  [[ "$reply" == "uninstall" ]] || { echo "aborted; nothing was changed"; exit 1; }
fi

# --- Do it ----------------------------------------------------------------------
FAILED=()

stop_viewer() {
  for pid in $VIEWER_PIDS; do kill "$pid" 2>/dev/null || true; done
  sleep 1
  for pid in $VIEWER_PIDS; do kill -9 "$pid" 2>/dev/null || true; done
}
remove_docker() {
  dc down -v --remove-orphans --rmi local || return 1
  for img in $IMAGES; do docker rmi "$img" >/dev/null 2>&1 || true; done
}
remove_python() { "$PIP_PY" -m pip uninstall -y srtc; }
remove_share() {
  rm -rf "$SHARE"
  rmdir "${HOME}/.local/share" "${HOME}/.local" 2>/dev/null || true   # only if now empty
}
remove_profile_block() {
  awk -v b="$BEGIN" -v e="$END" '$0==b{skip=1} !skip{print} $0==e{skip=0}' "$PROFILE" > "$PROFILE.srtc.tmp" \
    && mv "$PROFILE.srtc.tmp" "$PROFILE"
}
remove_checkout() {
  cd "${HOME}" 2>/dev/null || cd /
  # Root-owned files appear when a container once shared a work directory.
  rm -rf "$ROOT" 2>/dev/null || true
  if [[ -e "$ROOT" ]]; then
    echo "    some files in $ROOT are not yours to delete; finish with:  sudo rm -rf '$ROOT'"
    return 1
  fi
}
remove_rust() { "${HOME}/.cargo/bin/rustup" self uninstall -y; }

for step in "${STEPS[@]}"; do
  case "$step" in
    stop_viewer) say "Stopping srtc-viewer" ;;
    remove_docker) say "Removing the Docker stack" ;;
    remove_python) say "Removing the Python package" ;;
    remove_share) say "Removing $SHARE" ;;
    remove_profile_block) say "Removing the build-environment block from $PROFILE" ;;
    remove_checkout) say "Removing $ROOT" ;;
    remove_rust) say "Removing the Rust toolchain" ;;
  esac
  "$step" || FAILED+=("$step")
done

if [[ ${#FAILED[@]} -gt 0 ]]; then
  printf '\nSRTC is NOT fully removed; these steps failed: %s\n' "${FAILED[*]}" >&2
  exit 1
fi
say "SRTC is removed."
[[ "$REMOVE_RUST" == 0 ]] && echo "    Rust and the system packages were left in place (see --help)."
exit 0
}

main "$@"
