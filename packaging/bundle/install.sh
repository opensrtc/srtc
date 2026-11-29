#!/usr/bin/env bash
# SRTC offline installer — loads the bundled Docker images and starts the stack.
#
#   ./install.sh                 load images, start, wait for healthy, print URL
#   ./install.sh --multi-user    same, but with accounts: per-user home dirs,
#                                sign-in required (for shared machines)
#   ./install.sh --add-user EMAIL  create an account (prompts for the password)
#   ./install.sh --list-users    show the accounts on this install
#   ./install.sh --port 9000     serve on a different host port (remembered)
#   ./install.sh --status        show container state and what the server reports
#   ./install.sh --stop          stop the stack (all data preserved)
#   ./install.sh --start         start it again without reloading images
#   ./install.sh --uninstall     stop and DELETE the containers, images, volumes
#
# No network, registry account, or source tree is required: every image is read
# from ./images and tagged locally. Runs on macOS (Docker Desktop, bash 3.2) and
# Linux (Docker Engine). Written for bash 3.2 — no associative arrays, no mapfile.
set -euo pipefail

BUNDLE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$BUNDLE"

[[ -f .env ]] || { echo "error: .env missing — this bundle is incomplete" >&2; exit 1; }
# shellcheck disable=SC1091
. ./.env
: "${SRTC_IMAGE_TAG:?.env does not define SRTC_IMAGE_TAG — this bundle is incomplete}"

ACTION=install
PORT_OVERRIDE=""
MULTIUSER_FLAG=""
ADD_USER_EMAIL=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --port) PORT_OVERRIDE="${2:?--port needs a number}"; shift 2 ;;
    --port=*) PORT_OVERRIDE="${1#*=}"; shift ;;
    --multi-user|--multiuser) MULTIUSER_FLAG=1; shift ;;
    --single-user) MULTIUSER_FLAG=0; shift ;;
    --add-user) ADD_USER_EMAIL="${2:?--add-user needs an email}"; ACTION=add_user; shift 2 ;;
    --add-user=*) ADD_USER_EMAIL="${1#*=}"; ACTION=add_user; shift ;;
    --list-users) ACTION=list_users; shift ;;
    --status) ACTION=status; shift ;;
    --stop|--down) ACTION=stop; shift ;;
    --start) ACTION=start; shift ;;
    --uninstall) ACTION=uninstall; shift ;;
    --no-start) ACTION=load; shift ;;
    -h|--help) sed -n '2,16p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "unknown argument: $1 (try --help)" >&2; exit 2 ;;
  esac
done

say()  { printf '==> %s\n' "$*"; }
warn() { printf 'warning: %s\n' "$*" >&2; }
die()  { printf 'error: %s\n' "$*" >&2; exit 1; }

# ---------------------------------------------------------------- prerequisites
command -v docker >/dev/null 2>&1 || die "Docker is not installed.
  macOS: install Docker Desktop — https://docs.docker.com/desktop/install/mac-install/
  Linux: curl -fsSL https://get.docker.com | sh"

docker info >/dev/null 2>&1 || die "the Docker daemon is not responding.
  macOS: start Docker Desktop and wait for the whale icon to settle.
  Linux: sudo systemctl start docker  (and add yourself to the 'docker' group)"

# ------------------------------------------------------------------ auth mode
# Single-user by default: one implicit local user, no database, no sign-in — the
# right shape for one person evaluating SRTC. `--multi-user` layers
# docker-compose.multiuser.yml on top, which adds Postgres and turns SRTC_AUTH
# on, giving every account its own home under /work/users/<uuid>.
#
# The choice is REMEMBERED in .env, because it has to hold for every later
# --start/--stop/--status: running those without the overlay would address a
# different stack, leave the db container orphaned, and (worse) bring the backend
# up single-user against a work dir full of per-user homes it can no longer see.
if [[ -n "$MULTIUSER_FLAG" ]]; then
  SRTC_MULTI_USER="$MULTIUSER_FLAG"
  tmp="$(mktemp)"
  grep -v '^SRTC_MULTI_USER=' .env > "$tmp" || true
  printf 'SRTC_MULTI_USER=%s\n' "$SRTC_MULTI_USER" >> "$tmp"
  mv "$tmp" .env
fi
MULTI_USER="${SRTC_MULTI_USER:-0}"

# One Postgres password, generated once and never regenerated: a new one makes
# the existing srtc-db volume unopenable and takes every account with it.
if [[ "$MULTI_USER" == "1" && -z "${SRTC_DB_PASSWORD:-}" ]]; then
  if command -v openssl >/dev/null 2>&1; then
    gen="$(openssl rand -hex 24)"
  else
    gen="$(head -c 32 /dev/urandom | od -An -tx1 | tr -d ' \n')"
  fi
  [[ -n "$gen" ]] || die "could not generate a database password (no openssl, no /dev/urandom)"
  printf 'SRTC_DB_PASSWORD=%s\n' "$gen" >> .env
  SRTC_DB_PASSWORD="$gen"
  export SRTC_DB_PASSWORD
  say "generated a database password into .env — keep this file; it cannot be recovered"
fi
export SRTC_DB_PASSWORD="${SRTC_DB_PASSWORD:-}"

# Compose v2 is a docker subcommand; v1 was a separate binary. Accept either.
# COMPOSE_FILES is empty in single-user mode, so the default file applies.
if [[ "$MULTI_USER" == "1" ]]; then
  set -- -f docker-compose.yml -f docker-compose.multiuser.yml
  COMPOSE_ARGS=("$@")
else
  COMPOSE_ARGS=()
fi
if docker compose version >/dev/null 2>&1; then
  dc() { docker compose ${COMPOSE_ARGS[@]+"${COMPOSE_ARGS[@]}"} "$@"; }
elif command -v docker-compose >/dev/null 2>&1; then
  dc() { docker-compose ${COMPOSE_ARGS[@]+"${COMPOSE_ARGS[@]}"} "$@"; }
  warn "using legacy docker-compose v1; v2 (the 'docker compose' plugin) is recommended"
else
  die "Docker Compose is not available. Install the Compose plugin:
  https://docs.docker.com/compose/install/"
fi

# ------------------------------------------------------------------ host port
if [[ -n "$PORT_OVERRIDE" ]]; then
  case "$PORT_OVERRIDE" in
    ''|*[!0-9]*) die "--port must be a number, got '$PORT_OVERRIDE'" ;;
  esac
  # Persist it so --start/--status/--stop keep addressing the same stack.
  tmp="$(mktemp)"
  grep -v '^SRTC_PORT=' .env > "$tmp" || true
  printf 'SRTC_PORT=%s\n' "$PORT_OVERRIDE" >> "$tmp"
  mv "$tmp" .env
  SRTC_PORT="$PORT_OVERRIDE"
fi
PORT="${SRTC_PORT:-8080}"

# --------------------------------------------------------------- sub-commands
show_status() {
  dc ps
  if health="$(fetch_health)"; then
    say "server reports: $health"
    printf '    http://localhost:%s\n' "$PORT"
  else
    warn "no answer on http://localhost:${PORT}/api/health — see 'docker compose logs'"
  fi
}

# The API is reachable through the frontend's /api proxy. curl ships with macOS
# and virtually every Linux; fall back to wget inside the frontend container so
# a bare minimal host still gets an answer.
fetch_health() {
  if command -v curl >/dev/null 2>&1; then
    curl -fsS --max-time 5 "http://localhost:${PORT}/api/health" 2>/dev/null
  else
    dc exec -T frontend wget -qO- http://localhost/api/health 2>/dev/null
  fi
}

wait_healthy() {
  say "waiting for the stack to become healthy (first start pulls nothing, but the"
  say "    physics libraries are large — allow a minute)"
  i=0
  while [[ $i -lt 90 ]]; do
    if health="$(fetch_health)"; then
      printf '\n'
      say "serving: $health"
      return 0
    fi
    # A long-running service that exited will never become healthy; fail fast on
    # that. Only backend/frontend count — data-init is a one-shot copy job whose
    # whole purpose is to exit 0, and treating that as a failure made every
    # install report a timeout while the stack was in fact up.
    if dc ps -a --status exited --format '{{.Service}}' 2>/dev/null \
         | grep -qE '^(backend|frontend)$'; then
      printf '\n'
      warn "a service container exited during startup"
      dc ps -a
      return 1
    fi
    printf '.'
    sleep 2
    i=$((i + 1))
  done
  printf '\n'
  return 1
}

# Accounts are created through the backend's own admin CLI, inside the running
# container — the same binary that serves the app, so there is no second place
# where a password could be hashed differently. `--password-stdin` keeps the
# password out of shell history, out of `ps`, and out of the compose logs.
require_multi_user() {
  [[ "$MULTI_USER" == "1" ]] || die "this install is single-user, so it has no accounts.
  Re-run './install.sh --multi-user' to switch it on (jobs and physics data are kept).
  Note that work already in /work belongs to no account once auth is on; adopt it with
  'docker compose exec backend srtc-viewer admin adopt-work --email you@example.com'."
}

case "$ACTION" in
  add_user)
    require_multi_user
    dc ps --status running --format '{{.Service}}' 2>/dev/null | grep -q '^backend$' \
      || die "the stack is not running — './install.sh --start' first"
    printf 'Password for %s (at least 12 characters, not echoed): ' "$ADD_USER_EMAIL"
    stty -echo 2>/dev/null || true
    read -r pw1; printf '\n'
    printf 'Repeat: '
    read -r pw2; printf '\n'
    stty echo 2>/dev/null || true
    [[ "$pw1" == "$pw2" ]] || die "the two passwords do not match"
    [[ ${#pw1} -ge 12 ]] || die "password must be at least 12 characters"
    printf '%s' "$pw1" | dc exec -T backend srtc-viewer admin add-user \
      --email "$ADD_USER_EMAIL" --password-stdin
    say "created $ADD_USER_EMAIL — they can sign in at http://localhost:${PORT}"
    exit 0
    ;;
  list_users)
    require_multi_user
    dc exec -T backend srtc-viewer admin list-users
    exit 0
    ;;
  status) show_status; exit 0 ;;
  stop)
    say "stopping (volumes and images are preserved)"
    dc --profile init down
    exit 0
    ;;
  start)
    say "starting on port ${PORT}"
    dc up -d
    wait_healthy || { dc logs --tail 30 backend; exit 1; }
    printf '    http://localhost:%s\n' "$PORT"
    exit 0
    ;;
  uninstall)
    printf 'This deletes the SRTC containers, images, and ALL job data and\n'
    printf 'physics libraries in the srtc-data / srtc-work volumes.\n'
    if [[ "$MULTI_USER" == "1" ]]; then
      printf 'It also deletes srtc-db: every account, session and saved project.\n'
    fi
    printf 'Type "delete" to confirm: '
    read -r reply
    [[ "$reply" == "delete" ]] || { echo "aborted"; exit 1; }
    dc --profile init down -v --remove-orphans || true
    for img in srtc-backend srtc-frontend srtc-data; do
      docker rmi "${img}:${SRTC_IMAGE_TAG}" >/dev/null 2>&1 || true
    done
    # Only the bundle's own copy; a postgres:16-alpine that was already on this
    # host for something else is left alone (rmi fails harmlessly if in use).
    docker rmi postgres:16-alpine >/dev/null 2>&1 || true
    say "removed"
    exit 0
    ;;
esac

# ----------------------------------------------------------- architecture check
# Loading an image built for the other CPU architecture "works" — Docker Desktop
# emulates it — but a Monte Carlo transport code under QEMU/Rosetta runs several
# times slower. Say so loudly rather than let it look like the code is slow.
host_arch="$(docker version --format '{{.Server.Arch}}' 2>/dev/null || echo unknown)"
if [[ "$host_arch" != "unknown" && -n "${SRTC_BUNDLE_ARCH:-}" && "$host_arch" != "$SRTC_BUNDLE_ARCH" ]]; then
  warn "this bundle holds ${SRTC_BUNDLE_ARCH} images but Docker here is ${host_arch}.
  It will run under emulation — correct, but several times slower. Ask for the
  ${host_arch} bundle for full speed."
fi

# ------------------------------------------------------------------- checksums
if [[ -f SHA256SUMS ]]; then
  if command -v sha256sum >/dev/null 2>&1; then
    say "verifying image checksums"
    sha256sum -c SHA256SUMS >/dev/null || die "checksum mismatch — the download is corrupt or truncated"
  elif command -v shasum >/dev/null 2>&1; then
    say "verifying image checksums"
    shasum -a 256 -c SHA256SUMS >/dev/null || die "checksum mismatch — the download is corrupt or truncated"
  else
    warn "no sha256sum/shasum found; skipping checksum verification"
  fi
fi

# ----------------------------------------------------------------- load images
for tar in images/*.tar.gz images/*.tar; do
  [[ -e "$tar" ]] || continue
  say "loading $(basename "$tar")"
  docker load -i "$tar"
done

for img in srtc-backend srtc-frontend srtc-data; do
  docker image inspect "${img}:${SRTC_IMAGE_TAG}" >/dev/null 2>&1 \
    || die "${img}:${SRTC_IMAGE_TAG} is missing after loading ./images — bundle is incomplete"
done
if [[ "$MULTI_USER" == "1" ]]; then
  docker image inspect postgres:16-alpine >/dev/null 2>&1 \
    || die "postgres:16-alpine is missing after loading ./images, so --multi-user cannot
  start offline. Either use this bundle single-user (./install.sh --single-user) or,
  on a machine with network access, 'docker pull postgres:16-alpine' first."
fi

if [[ "$ACTION" == "load" ]]; then
  say "images loaded; skipping start (--no-start). Run './install.sh --start' when ready."
  exit 0
fi

# ------------------------------------------------------------------- data + up
# Clear out anything from a previous install first: data-init rewrites the very
# HDF5 libraries a running backend holds open, and re-running install.sh to
# upgrade an existing bundle is the normal path here. Volumes survive `down`.
#
# `--profile init` is required on the down, not just the up: without it compose
# leaves the previous run's exited data-init container in place, still bound to
# the network that this same `down` deletes, and the next `up` fails with
# "network ... not found".
if dc ps --quiet 2>/dev/null | grep -q .; then
  say "stopping the running stack before refreshing its data (jobs are kept)"
fi
dc --profile init down --remove-orphans >/dev/null 2>&1 || true

# One-shot copy of the physics libraries into the shared volume. Rerunning it is
# how a newer bundle refreshes the data an existing install is using.
say "loading physics libraries into the srtc-data volume"
dc --profile init up --force-recreate --exit-code-from data-init data-init

say "starting SRTC on port ${PORT}"
dc up -d

if ! wait_healthy; then
  warn "the stack did not report healthy in time; recent backend logs:"
  dc logs --tail 30 backend
  exit 1
fi

lan_ip="$( (hostname -I 2>/dev/null || ipconfig getifaddr en0 2>/dev/null || true) | awk '{print $1}')"
if [[ "$MULTI_USER" == "1" ]]; then
cat <<EOF

  SRTC is running in MULTI-USER mode — sign-in required, one private home
  directory per account.

    http://localhost:${PORT}${lan_ip:+
    http://${lan_ip}:${PORT}   (same LAN)}

  There are no accounts yet. Create the first one:

    ./install.sh --add-user you@example.com

  ./install.sh --list-users  show the accounts
  ./install.sh --status      container state + what the server reports
  ./install.sh --stop        stop it (all data kept)
  ./install.sh --start       start it again
  ./install.sh --uninstall   remove everything, INCLUDING every account

  Back up .env (it holds the database password, unrecoverable) and the srtc-db
  volume. See README.md, "Multi-user", for what each account can and cannot see.

EOF
else
cat <<EOF

  SRTC is running (single-user — no sign-in, one shared workspace).

    http://localhost:${PORT}${lan_ip:+
    http://${lan_ip}:${PORT}   (same LAN)}

  ./install.sh --status      container state + what the server reports
  ./install.sh --stop        stop it (all data kept)
  ./install.sh --start       start it again
  ./install.sh --uninstall   remove everything, including saved jobs

  Sharing this machine? './install.sh --multi-user' switches on accounts, giving
  each person a private home directory. See README.md, "Multi-user".

EOF
fi
