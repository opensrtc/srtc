#!/usr/bin/env bash
# Rebuild and restart a PRIVATE DEVELOPER instance of the SRTC web viewer.
#
# This is not a deployment. The shared server everyone on the network uses is
# scripts/deploy.sh (docker compose), and the two must not collide: this script
# therefore defaults to port 8081 and work dir `work-dev`, so it can never bind
# the shared port or write into the shared job/upload state. Overriding
# SRTC_PORT/SRTC_WORK_DIR back onto the deployed values re-creates exactly the
# split-brain this split exists to prevent — a native process and a container
# fighting over one directory, leaving files the other cannot read.
#
# Rebuilds the release binary and relaunches it from the repo root so the default
# source-spectra paths resolve. The frontend is served from $SRTC_WEB_DIR, which is
# read per-request, so a browser reload picks up the latest web/dist.
#
# Usage:
#   scripts/restart_viewer.sh                 # rebuild binary, restart on :8081
#   scripts/restart_viewer.sh --web           # also rebuild the frontend (web/dist)
#   scripts/restart_viewer.sh --no-build      # just restart the existing binary
#   scripts/restart_viewer.sh --port 9000 --host 127.0.0.1
#
# Env overrides: SRTC_HOST, SRTC_PORT, SRTC_WORK_DIR, SRTC_WEB_DIR, SRTC_DATA_DIR
# (passed through to the binary when set).
#
# Geant4 adjoint engine (optional): set SRTC_G4_ENV to the Geant4 install's geant4.sh
# so the subprocessed exampleRMC01 inherits the runtime libs + data, e.g.
#   SRTC_G4_ENV="$HOME"/geant4/geant4-v11.4.0-install/bin/geant4.sh \
#     scripts/restart_viewer.sh
# SRTC_G4_BIN defaults to the repo's built geant4/sphere_dose_adjoint/build/exampleRMC01
# when present; override it to point elsewhere. When neither the binary nor SRTC_G4_ENV
# is available the viewer's Adjoint tab simply offers SRTC only.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

HOST="${SRTC_HOST:-0.0.0.0}"
# 8081/work-dev, not 8080/work: the deployed stack owns those. See the header.
PORT="${SRTC_PORT:-8081}"
WORK_DIR="${SRTC_WORK_DIR:-work-dev}"
WEB_DIR="${SRTC_WEB_DIR:-web/dist}"
BUILD_BIN=1
BUILD_WEB=0
LOG="${TMPDIR:-/tmp}/srtc-viewer.log"
PIDFILE="${TMPDIR:-/tmp}/srtc-viewer.pid"
G4_ENV="${SRTC_G4_ENV:-}"
G4_BIN="${SRTC_G4_BIN:-}"
# Default the Geant4 adjoint binary to the repo's vendored ReverseMC01 build.
if [[ -z "$G4_BIN" && -x "$ROOT/geant4/sphere_dose_adjoint/build/exampleRMC01" ]]; then
  G4_BIN="$ROOT/geant4/sphere_dose_adjoint/build/exampleRMC01"
fi

while [[ $# -gt 0 ]]; do
  case "$1" in
    --web)      BUILD_WEB=1 ;;
    --no-build) BUILD_BIN=0 ;;
    --port)     PORT="$2"; shift ;;
    --host)     HOST="$2"; shift ;;
    -h|--help)  sed -n '2,17p' "$0"; exit 0 ;;
    *) echo "unknown arg: $1" >&2; exit 2 ;;
  esac
  shift
done

# Only ever touch OUR OWN viewers. The deployed backend runs containerised as uid
# 10001 but is visible in the host PID namespace, so an unfiltered pgrep matches it
# — and the sudo escalation this once had would have killed the shared server on
# every developer restart. Restricting to the invoking uid makes that impossible.
MINE=(-x -u "$(id -u)" srtc-viewer)

echo "==> Stopping any running srtc-viewer owned by $(id -un)"
if pids="$(pgrep "${MINE[@]}")"; then
  for pid in $pids; do kill "$pid" 2>/dev/null || true; done
  # Wait up to ~5s for a clean exit, then force-kill stragglers.
  for _ in $(seq 1 10); do pgrep "${MINE[@]}" >/dev/null || break; sleep 0.5; done
  if pids="$(pgrep "${MINE[@]}")"; then
    for pid in $pids; do kill -9 "$pid" 2>/dev/null || true; done
  fi
else
  echo "    (none running)"
fi

if [[ "$BUILD_WEB" == 1 ]]; then
  echo "==> Building frontend (web/dist)"
  (cd web && npm install --silent && npm run build)
fi

if [[ "$BUILD_BIN" == 1 ]]; then
  echo "==> Building srtc-viewer (release)"
  cargo build --release -p viewer-server --bin srtc-viewer
fi

BIN="$ROOT/target/release/srtc-viewer"
if [[ ! -x "$BIN" ]]; then
  echo "error: $BIN not found — drop --no-build to build it first" >&2
  exit 1
fi

# Geant4 transport engine (optional): source the Geant4 runtime env so the
# subprocessed exampleRMC01 finds its libraries + data, and export SRTC_G4_BIN (read
# by the clap `--geant4-bin` arg). Both are inherited by the nohup'd viewer below.
if [[ -n "$G4_ENV" ]]; then
  if [[ -f "$G4_ENV" ]]; then
    echo "==> Sourcing Geant4 env: $G4_ENV"
    set +u
    # shellcheck disable=SC1090
    source "$G4_ENV"
    set -u
  else
    echo "warning: SRTC_G4_ENV=$G4_ENV not found; Geant4 engine may fail to run" >&2
  fi
fi
if [[ -n "$G4_BIN" ]]; then
  export SRTC_G4_BIN="$G4_BIN"
  echo "==> Geant4 engine enabled: SRTC_G4_BIN=$G4_BIN"
else
  echo "==> Geant4 engine disabled (no exampleRMC01 build; SRTC_G4_BIN unset)"
fi

echo "==> Starting srtc-viewer on ${HOST}:${PORT} (web-dir: ${WEB_DIR}, work-dir: ${WORK_DIR})"
echo "    NOTE: developer instance. The shared stack is scripts/deploy.sh on :8080."
# Run from the repo root so default spectra/geometry paths resolve; log + record pid.
nohup "$BIN" --host "$HOST" --port "$PORT" --web-dir "$WEB_DIR" --work-dir "$WORK_DIR" \
  >"$LOG" 2>&1 &
NEW_PID=$!
disown "$NEW_PID" 2>/dev/null || true
echo "$NEW_PID" >"$PIDFILE"

sleep 1
if kill -0 "$NEW_PID" 2>/dev/null; then
  echo "==> Running (pid $NEW_PID); logs: $LOG"
  echo "    http://localhost:${PORT}  (LAN: http://<this-host-ip>:${PORT})"
else
  echo "error: srtc-viewer exited immediately — see $LOG" >&2
  tail -n 20 "$LOG" >&2 || true
  exit 1
fi
