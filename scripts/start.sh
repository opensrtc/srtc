#!/usr/bin/env bash
# Start SRTC from this checkout with Docker. Docker is the only prerequisite: no
# Rust, HDF5 or nuclear data on the host.
#
#   ./scripts/start.sh            # first run: fetch the physics library, build, start
#   ./scripts/start.sh --stop     # stop (accounts, runs and data are kept)
#   ./scripts/start.sh --status   # what is running
#   ./scripts/start.sh --logs     # follow the server logs
#
# Then open http://localhost:8080.
#
# What it does (each step is skipped when already done):
#   1. Checks Docker and the Compose plugin are installed and running.
#   2. Downloads the prebuilt JENDL-5 physics library that matches this code from
#      the GitHub release data-jendl-5-<version>, checks its SHA-256 and version
#      stamp, and unpacks it into data/processed/jendl-5.
#   3. Loads it into the stack's physics-data volume.
#   4. Asks for a password for SRTC's internal database (Enter generates one) and
#      saves it to .env; plain `docker compose up` fails without it. Then runs
#      scripts/deploy.sh: builds the images, starts the stack, waits until healthy.
#   5. On a fresh install, asks for an email and password for the first
#      (administrator) account, since sign-in is required.
#
# The first run builds the images from source, which takes a while (10-30 min on
# a laptop). Later runs reuse them. For prebuilt images instead, use the release
# bundle from https://github.com/opensrtc/srtc/releases.
set -euo pipefail
# Never stop silently: say where it failed.
trap 'echo "error: scripts/start.sh stopped at line $LINENO (exit $?)" >&2' ERR

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
REPO="${SRTC_GITHUB_REPO:-opensrtc/srtc}"
LIB_DIR="data/processed/jendl-5"

say() { printf '\n==> %s\n' "$*"; }
die() { printf '\nerror: %s\n' "$*" >&2; exit 1; }

case "${1:-}" in
  --stop)   exec docker compose down ;;
  --status) exec docker compose ps ;;
  --logs)   exec docker compose logs -f backend ;;
  -h|--help) sed -n '2,27p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
  "") ;;
  *) die "unknown option: $1 (see --help)" ;;
esac

# --- 1. Docker ----------------------------------------------------------------
command -v docker >/dev/null 2>&1 || die "Docker is not installed.
       macOS:  https://docs.docker.com/desktop/install/mac-install/
       Linux:  curl -fsSL https://get.docker.com | sh"
if ! docker info >/dev/null 2>&1; then
  if [[ "$(uname -s)" == "Darwin" ]]; then
    # On a Mac the daemon lives inside Docker Desktop (or Colima): start it and wait.
    if open -Ra Docker >/dev/null 2>&1; then
      say "Starting Docker Desktop"
      open -a Docker
    elif command -v colima >/dev/null 2>&1; then
      say "Starting Colima"
      colima start
    else
      die "the docker command is installed but there is no Docker engine to run it.
       Install Docker Desktop: https://docs.docker.com/desktop/install/mac-install/
       (or: brew install --cask docker), open it once, then re-run."
    fi
    printf '    waiting for the Docker engine'
    for _ in $(seq 1 90); do
      docker info >/dev/null 2>&1 && break
      printf '.'; sleep 2
    done
    echo
    docker info >/dev/null 2>&1 || die "Docker did not come up within 3 minutes. Finish any first-launch prompts in Docker Desktop, then re-run."
  else
    die "Docker is installed but not running. Start it ('sudo systemctl start docker') and re-run."
  fi
fi
docker compose version >/dev/null 2>&1 || die "the Docker Compose plugin is missing ('docker compose version' failed)."
command -v curl >/dev/null 2>&1 || die "curl is required"

# macOS ships shasum, not sha256sum; scripts/data_version.sh needs the latter.
if ! command -v sha256sum >/dev/null 2>&1; then
  SHIM="$(mktemp -d)"
  trap 'rm -rf "$SHIM"' EXIT
  printf '#!/bin/sh\nexec shasum -a 256 "$@"\n' > "$SHIM/sha256sum"
  chmod +x "$SHIM/sha256sum"
  export PATH="$SHIM:$PATH"
fi

# --- 2. Physics library --------------------------------------------------------
XS="$(scripts/data_version.sh)" || die "could not compute the physics-data version (scripts/data_version.sh)"
stamp_of() { sed -n 's/^xs_source_version = "\(.*\)"$/\1/p' "$1/data_version.toml" 2>/dev/null; }

if [[ "$(stamp_of "$LIB_DIR")" == "$XS" ]]; then
  say "Physics library is current ($XS)"
else
  TAG="data-jendl-5-${XS}"
  ASSET="srtc-data-jendl-5-${XS}.tar.gz"
  URL="https://github.com/${REPO}/releases/download/${TAG}/${ASSET}"
  say "Downloading the physics library $XS (~70 MB)"
  TMP="$(mktemp -d "${ROOT}/data/.srtc-dl.XXXXXX")"
  cleanup_tmp() { rm -rf "$TMP"; }
  trap 'cleanup_tmp; rm -rf "${SHIM:-}"' EXIT
  curl -fL --progress-bar -o "$TMP/$ASSET" "$URL" \
    || die "no physics library is published for version $XS at
       $URL
       (the maintainer publishes it with scripts/publish_physics_data.sh; or build it
       from the raw nuclear data with scripts/bootstrap.sh)"
  want="$(curl -fsSL "$URL.sha256" | cut -d' ' -f1)" || die "could not fetch $URL.sha256"
  got="$(sha256sum "$TMP/$ASSET" | cut -d' ' -f1)"
  [[ -n "$want" && "$got" == "$want" ]] || die "checksum mismatch for $ASSET (got $got, want $want)"
  echo "    SHA-256 ok: $got"
  tar -C "$TMP" -xzf "$TMP/$ASSET"
  [[ "$(stamp_of "$TMP/jendl-5")" == "$XS" ]] || die "the downloaded library is not stamped $XS"
  mkdir -p data/processed
  rm -rf "$LIB_DIR.old"
  [[ -e "$LIB_DIR" ]] && mv "$LIB_DIR" "$LIB_DIR.old"
  mv "$TMP/jendl-5" "$LIB_DIR"
  rm -rf "$LIB_DIR.old"
  echo "    installed $LIB_DIR"
fi

# --- Database password ---------------------------------------------------------
# Compose interpolates the whole file for every command, data-init included, so the
# password must exist before the first `docker compose` call. Kept in .env (gitignored,
# mode 600) and reused forever after: changing it would lock the existing srtc-db
# volume, and every account in it. deploy.sh sees it and leaves it alone.
# Postgres takes POSTGRES_PASSWORD only when its volume is first created. A database
# volume left by an earlier install (or a deleted .env) holds a password nobody has
# any more, and the backend then fails "password authentication failed" in a loop.
PROJECT="${COMPOSE_PROJECT_NAME:-$(basename "$ROOT" | tr '[:upper:]' '[:lower:]' | tr -cd 'a-z0-9_-')}"
db_volume() {
  docker volume ls -q --filter "label=com.docker.compose.project=${PROJECT}" \
                      --filter "label=com.docker.compose.volume=srtc-db" 2>/dev/null | head -n1 || true
}
reset_db_volume() {  # $1 = why
  local vol; vol="$(db_volume)"
  [[ -n "$vol" ]] || return 0
  say "Database volume $vol does not match this password ($1)"
  echo "    created $(docker volume inspect "$vol" --format '{{.CreatedAt}}' 2>/dev/null)"
  echo "    Its accounts and saved projects cannot be opened without the old password."
  echo "    Runs and physics data are in other volumes and are kept either way."
  local ans=""
  [[ -r /dev/tty ]] && read -r -p "    Delete it and start a fresh database? [y/N] " ans < /dev/tty
  [[ "$ans" == [yY]* ]] || die "left $vol alone. Put its old SRTC_DB_PASSWORD back in .env, or delete it:
       docker compose down && docker volume rm $vol"
  docker compose down >/dev/null 2>&1 || true
  docker volume rm "$vol" >/dev/null
  echo "    deleted $vol"
}

if ! { [[ -f .env ]] && grep -q '^SRTC_DB_PASSWORD=.' .env; }; then
  NEW_DB_PASSWORD=1
  pw=""
  if [[ -r /dev/tty ]]; then
    say "Choose a password for SRTC's internal database"
    echo "    Only the server uses it; you never type it again. It is saved in $ROOT/.env."
    echo "    Letters, digits and . _ ~ - only, at least 12 characters. Press Enter to generate one."
    while :; do
      read -r -s -p "    database password: " pw < /dev/tty; echo
      [[ -z "$pw" ]] && break
      if [[ ! "$pw" =~ ^[A-Za-z0-9._~-]{12,}$ ]]; then
        echo "    not accepted: use 12+ letters, digits or . _ ~ - (it goes into a connection URL)"
        continue
      fi
      read -r -s -p "    again:             " pw2 < /dev/tty; echo
      [[ "$pw" == "$pw2" ]] && break
      echo "    the two entries did not match; try again"
    done
    unset pw2
  fi
  if [[ -z "$pw" ]]; then
    # openssl, not `tr < /dev/urandom | head`: under pipefail that pipeline fails
    # (tr dies of SIGPIPE when head stops reading) and set -e ends the script silently.
    pw="$(openssl rand -hex 16)"
    echo "    generated a random database password"
  fi
  ( umask 077; printf 'SRTC_DB_PASSWORD=%s\n' "$pw" >> .env )
  chmod 600 .env
  unset pw
  echo "    saved to .env"
fi

# --- 3. Load it into the stack's data volume (only when it differs) ------------
vol_stamp="$(docker compose --profile init run --rm -T data-init \
               cat /dst/jendl-5/data_version.toml 2>/dev/null || true)"
if [[ "$vol_stamp" == "$(cat "$LIB_DIR/data_version.toml")" ]]; then
  say "Data volume already holds this library"
else
  say "Loading the physics library into the data volume"
  docker compose --profile init run --rm -T data-init >/dev/null
fi

# --- 4. Build and start ---------------------------------------------------------
# A brand-new password cannot open a database volume that already exists.
[[ "${NEW_DB_PASSWORD:-0}" == 1 ]] && reset_db_volume "the password was just created"

say "Building and starting the stack (the first build takes a while)"
if ! scripts/deploy.sh; then
  blog="$(docker compose logs --tail 40 backend 2>/dev/null || true)"
  if [[ "$blog" == *"password authentication failed"* ]]; then
    reset_db_volume "the backend's login was refused"
    say "Starting again with a fresh database"
    scripts/deploy.sh
  else
    die "the stack did not come up. See: docker compose logs --tail 80 backend"
  fi
fi

# --- 5. First account -----------------------------------------------------------
# Capture first: `cmd | grep -q` under pipefail can read as "no match" when grep
# exits early and cmd takes SIGPIPE.
users="$(docker compose exec -T backend srtc-viewer admin list-users 2>/dev/null || true)"
if [[ "$users" == *"no accounts yet"* && -r /dev/tty ]]; then
  say "Create the first (administrator) account"
  read -r -p "    email: " email < /dev/tty
  while :; do
    read -r -s -p "    password: " pw1 < /dev/tty; echo
    read -r -s -p "    again:    " pw2 < /dev/tty; echo
    [[ -n "$pw1" && "$pw1" == "$pw2" ]] && break
    echo "    passwords were empty or did not match; try again"
  done
  printf '%s\n' "$pw1" | docker compose exec -T backend \
    srtc-viewer admin add-user --email "$email" --password-stdin --admin
  unset pw1 pw2
fi

say "SRTC is running: http://localhost:8080"
echo "    stop with: ./scripts/start.sh --stop   (your data is kept)"
