#!/usr/bin/env bash
# Bring the shared SRTC web stack up (or up to date) on this server.
#
# This is the ONLY supported way to run the viewer for other people to use:
# frontend + backend go up and down together, all mutable state lives in named
# volumes, and the running code is stamped with the commit it was built from.
# scripts/restart_viewer.sh is a single-developer tool that deliberately binds a
# different port and work dir — it is not a deployment path.
#
# Usage:
#   scripts/deploy.sh              # build + (re)start, wait for healthy
#   scripts/deploy.sh --pull       # git pull first, then build + restart
#   scripts/deploy.sh --down       # stop the stack (volumes are preserved)
#
# One-time, before the first deploy: load the host-built physics libraries into
# the shared volume (see docker-compose.yml):
#   docker compose --profile init up data-init
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

PULL=0
case "${1:-}" in
  --pull) PULL=1 ;;
  --down) exec docker compose down ;;
  "") ;;
  -h|--help) sed -n '2,17p' "$0"; exit 0 ;;
  *) echo "unknown arg: $1" >&2; exit 2 ;;
esac

if [[ "$PULL" == 1 ]]; then
  echo "==> git pull"
  git pull --ff-only
fi

# Stamp the image with the commit it is built from. The build context excludes
# .git/ (see .dockerignore), so the build scripts cannot work this out themselves.
commit="$(git rev-parse --short=12 HEAD 2>/dev/null || echo unknown)"
if [[ -n "$(git status --porcelain 2>/dev/null)" ]]; then
  commit="${commit}-dirty"
  echo "==> WARNING: working tree is dirty; deploying ${commit}"
fi
export SRTC_GIT_COMMIT="$commit"

# Digest of the cross-section sources. Baked into the backend as the version it will
# require of the mounted physics libraries; `srtc data build-multigroup` stamps the
# libraries it writes with the same value.
if xs="$(scripts/data_version.sh 2>/dev/null)"; then
  export SRTC_XS_SOURCE_VERSION="$xs"
else
  echo "==> WARNING: could not compute the cross-section source digest;" >&2
  echo "    the backend will not be able to detect a stale data volume" >&2
fi
echo "==> Deploying ${SRTC_GIT_COMMIT} (xs sources ${SRTC_XS_SOURCE_VERSION:-unknown})"

# Database password for the accounts store. Generated once into .env and reused
# on every later deploy — regenerating it would leave the existing srtc-db volume
# unopenable, taking every account with it. .env is gitignored; compose reads it
# automatically.
if [[ -f .env ]] && grep -q '^SRTC_DB_PASSWORD=' .env; then
  :
else
  echo "==> Generating a database password into .env (first deploy)"
  umask 077
  printf 'SRTC_DB_PASSWORD=%s\n' "$(openssl rand -base64 24 | tr -d '/+=' | cut -c1-32)" >> .env
fi

docker compose up -d --build

# Compose returns as soon as the containers start; wait for the backend's own
# healthcheck so a failed deploy is reported here rather than discovered in a
# browser. The frontend depends_on backend being healthy, so this gates both.
echo "==> Waiting for the stack to become healthy"
for _ in $(seq 1 60); do
  state="$(docker compose ps --format '{{.Service}} {{.Health}}' 2>/dev/null || true)"
  if ! grep -qE '(starting|unhealthy)' <<<"$state"; then
    break
  fi
  sleep 2
done
docker compose ps

# Report what the running server says it is — the same fields the UI displays.
if ! health="$(curl -fsS http://localhost:8080/api/health 2>/dev/null)"; then
  echo "warning: /api/health did not answer through the frontend; check 'docker compose logs'" >&2
  exit 1
fi
echo "==> Serving: $health"
# macOS's hostname has no -I.
lan_ip="$( (hostname -I 2>/dev/null || ipconfig getifaddr en0 2>/dev/null || true) | awk '{print $1}')"
echo "    http://localhost:8080${lan_ip:+  (LAN: http://${lan_ip}:8080)}"

# Accounts are admin-created by default, so a fresh stack has none and the login
# screen is a dead end until somebody makes the first one. Say so here rather
# than leaving it to be discovered.
if docker compose exec -T backend srtc-viewer admin list-users 2>/dev/null \
     | grep -q 'no accounts yet'; then
  cat <<'MSG'

==> No accounts exist yet. Create the first one:

      docker compose exec backend srtc-viewer admin add-user \
          --email you@example.com --password-stdin --admin

    (reads the password from stdin so it stays out of shell history)
MSG
fi

# The physics libraries live in a volume loaded independently of this image, so a
# successful deploy says nothing about whether they match the code now reading them.
# Fail the deploy on a mismatch: every physics run would otherwise be refused at the
# point of use, and discovering that from the GUI is worse than discovering it here.
#
# The common case is not a stale HOST library but a stale VOLUME: the code moved to a
# new cross-section version, the host library was rebuilt for it, and only the volume
# still holds the old copy (the volume is loaded separately from the image). When the
# host library's stamp already matches what this deployment expects, reload the volume
# here and look again instead of failing a deploy that one command fixes.
host_lib="data/processed/jendl-5/data_version.toml"
if [[ "$health" == *'"data_status":"stale"'* && -n "${SRTC_XS_SOURCE_VERSION:-}" && -f "$host_lib" ]] \
   && grep -q "^xs_source_version = \"${SRTC_XS_SOURCE_VERSION}\"" "$host_lib"; then
  echo "==> Data volume is stale but the host library matches ${SRTC_XS_SOURCE_VERSION}; reloading the volume"
  docker compose --profile init rm -f data-init >/dev/null 2>&1 || true
  docker compose --profile init up data-init
  health="$(curl -fsS http://localhost:8080/api/health 2>/dev/null || echo '{}')"
  echo "==> Serving after reload: $health"
fi
case "$health" in
  *'"data_status":"stale"'*)
    cat >&2 <<'MSG'

error: the physics data volume was built from different cross-section sources than
       this deployment expects. Physics runs will be REFUSED until it is rebuilt.

       Rebuild on the host, then reload the volume:
         srtc data build-multigroup --materials Al,Si,... --out data/processed/jendl-5
         docker compose --profile init up data-init
MSG
    exit 1
    ;;
  *'"data_status":"unstamped"'*)
    echo "==> NOTE: physics libraries carry no version stamp (built before stamping" >&2
    echo "    existed). They are used as-is and cannot be checked; rebuild to stamp." >&2
    ;;
esac
