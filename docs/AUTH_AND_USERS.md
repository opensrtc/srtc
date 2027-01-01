# Accounts, sessions, and per-user storage

> This describes the local-password path, which is what is built. A design for
> layering Google-managed identity on top of it (email verification, password
> reset, TOTP) exists but is not implemented, and is not part of this repository.

The viewer can run two ways, and the difference is one environment variable:

| | `SRTC_AUTH=off` (default) | `SRTC_AUTH=on` |
|---|---|---|
| Who | one implicit local user | real accounts, sign-in required |
| Home directory | the work dir itself | `<work_dir>/users/<uuid>/` |
| Database | none | Postgres |
| Used by | `scripts/restart_viewer.sh`, the offline release bundle | `scripts/deploy.sh` (the shared server) |

Off is the default so a native development run needs no database and no login,
and an existing `work/` keeps behaving exactly as it did before accounts
existed.

## The one rule

Every request resolves to a `CurrentUser`, and every path it names is resolved
under `CurrentUser::home()` via `resolve_under`. That is the whole of the
isolation model:

```
SRTC_AUTH=off  →  home = <work_dir>
SRTC_AUTH=on   →  home = <work_dir>/users/<uuid>
```

The work dir is made absolute and its `.` / `..` components are resolved at startup,
so a home is always an absolute, normalised path. The server refuses to start on a
work dir whose path is not valid UTF-8 or has `..` inside a directory name (such as
`my..work`), and `CurrentUser::home` re-checks both every time it is read: every file
a request touches is opened under that path, and it is passed to the `srtc` helper as
an argument.

A home mirrors the old work-dir layout — `job-*/`, `step/`, `hi_env/`,
`niel_cache/`, `curves/`, `outputs/`, `user_materials.csv` — so run history,
materials and uploads are per-user without any of those subsystems knowing that
accounts exist. `SRTC_USER_MATERIALS_DIR`, the contract with the `srtc` child
process, points at the caller's home, which is why per-user materials work with
no change to the `srtc` binary.

Two things are shared and read-only: the shipped dose-depth curves
(`--curves-dir`) and heavy-ion environments (`--hi-env-dir`), and the material
compendium. A user's own copy of a curve or environment **shadows** a shipped
one of the same name; writes always land in the home.

## What is in Postgres

Identity and named metadata only — `users`, `sessions`, `projects`,
`mission_profiles`. User *files* stay on the filesystem in the `srtc-work`
volume, because a single run can produce multi-GB HDF5/CSV.

Run history is deliberately **not** in the database. It is derived by scanning
the home for `job-*` directories, which is what makes runs that predate any of
this first-class (see the header of `crates/viewer-server/src/results.rs`).

## Sessions

Server-side and opaque, not JWT, so they are revocable: changing a password
evicts every other browser, and disabling an account takes effect on the next
request rather than whenever a token happens to expire.

- Cookie `srtc_session`: `HttpOnly`, `SameSite=Lax`, `Path=/`, `Secure` only when
  `SRTC_COOKIE_SECURE=1`.
- Only the SHA-256 of the token is stored. A dump of the `sessions` table does
  not let the reader impersonate anyone.
- Expiry slides forward on activity (`SRTC_SESSION_TTL_HOURS`, default 12) up to
  an absolute cap from creation (`SRTC_SESSION_MAX_DAYS`, default 30). The cap is
  what eventually makes "your login has expired" true for a browser that is only
  polling job status. A future second factor (TOTP, OIDC) slots in at session
  creation without touching anything else.
- Passwords are Argon2id, hashed on the blocking pool. An unknown email is
  verified against a dummy hash so it costs the same time as a real account and
  cannot be used to enumerate who has one.
- `SRTC_MAX_LOGIN_ATTEMPTS` (default 10) failures locks the account for
  `SRTC_LOCKOUT_MINUTES` (default 15).

### `Secure` is off by default on purpose

The shared stack serves plain HTTP on the LAN. A `Secure` cookie would be
accepted by the browser and silently dropped, so nobody could sign in and the
symptom would be "login succeeds then immediately logs out". Set
`SRTC_COOKIE_SECURE=1` as soon as TLS terminates in front of the stack.

## CORS

`CorsLayer::permissive()` was removed. It answers every origin with `*`, and
browsers refuse to send credentials to a wildcard — simultaneously too open and
non-functional once the session is a cookie. Both real deployments are
same-origin (nginx proxies `/api` in production, Vite proxies it in dev), so the
default is to send no cross-origin headers at all. `SRTC_ALLOWED_ORIGINS` (comma
separated) relaxes it for a split-origin setup.

That plus `SameSite=Lax` and JSON-only request bodies is the CSRF story.

## Creating accounts

`SRTC_SIGNUP` defaults to `disabled`: accounts come from the CLI.

```bash
# On the shared server
docker compose exec backend srtc-viewer admin add-user \
    --email you@example.com --password-stdin --admin

docker compose exec backend srtc-viewer admin list-users
docker compose exec backend srtc-viewer admin disable-user --email x@y.com
docker compose exec backend srtc-viewer admin reset-password --email x@y.com --password-stdin
```

`--password-stdin` reads the password from a pipe so it stays out of shell
history and `ps` output. Passwords must be at least 12 characters — a floor, not
a composition policy.

Set `SRTC_SIGNUP=open` to allow self-service registration instead. There is no
invite-code mode; it would need an invites table and a way to mint codes, and is
deliberately absent rather than half-present.

### Switching an existing server to accounts

Everything already in the work dir belongs to nobody once `SRTC_AUTH=on`, and no
signed-in user can see it. Adopt it into an account:

```bash
docker compose exec backend srtc-viewer admin adopt-work --email you@example.com --dry-run
docker compose exec backend srtc-viewer admin adopt-work --email you@example.com
```

It moves `job-*`, `step/`, `hi_env/`, `niel_cache/`, `outputs/`, `curves/`,
`saved/` and the user-material CSVs, and leaves anything it does not recognise
alone. Both paths are inside the same volume, so each move is an instant rename
however large the run folder.

## Deployment

`scripts/deploy.sh` generates a Postgres password into `.env` on the first
deploy and reuses it after. **Never regenerate it** — the existing `srtc-db`
volume becomes unopenable and every account goes with it. `.env` is gitignored.

Volumes: `srtc-data` (physics, read-only), `srtc-work` (per-user homes),
`srtc-db` (accounts). Note `docker compose down -v` deletes all three, and
`srtc-db` is the one that cannot be rebuilt by re-running something.

The offline release bundle (`packaging/bundle/`) is single-user **by default** —
no Postgres, `SRTC_AUTH` unset — because its promise is "Docker and nothing else,
offline" and an evaluator on a laptop should not meet a credential prompt first.

Accounts are opt-in there, not absent: `install.sh --multi-user` layers
`docker-compose.multiuser.yml` on top, which adds a `db` service and turns
`SRTC_AUTH=on`. `postgres:16-alpine` is `docker save`d into the tarball by
`release_bundle.sh`, so the multi-user path is as offline as the rest; the
installer generates one Postgres password into `.env` and never regenerates it,
and `--add-user` / `--list-users` wrap the admin CLI inside the running backend.
The mode is remembered in `.env`, because a later `--start` without the overlay
would bring the backend up single-user against a work dir full of per-user homes
it can no longer see.

Sysadmin-facing versions of the same material: the bundle's own `README.md`
("Multi-user").

## Jobs

Job ids carry a random suffix and every job records its owner. Ids come from a
per-process counter, so without the ownership check `GET /api/jobs/raytrace-0003`
would be somebody else's run log, results and particle tracks.

`SRTC_MAX_CONCURRENT_JOBS` (default: half the cores) bounds how many transport
subprocesses run at once. Before this, every POST spawned one immediately with no
queue — fine for one person, a trivial way to bury a shared box. Queued jobs are
still reported as running, which the browser's existing poll already handles.

## Environment variables

| Variable | Default | Meaning |
|---|---|---|
| `SRTC_AUTH` | `off` | `on` requires accounts |
| `SRTC_DATABASE_URL` | — | Postgres URL; required when auth is on |
| `SRTC_DB_MAX_CONNECTIONS` | 10 | pool size |
| `SRTC_SIGNUP` | `disabled` | or `open` |
| `SRTC_COOKIE_SECURE` | `0` | set to 1 behind TLS |
| `SRTC_SESSION_TTL_HOURS` | 12 | inactivity expiry |
| `SRTC_SESSION_MAX_DAYS` | 30 | absolute expiry |
| `SRTC_MAX_LOGIN_ATTEMPTS` | 10 | before lockout |
| `SRTC_LOCKOUT_MINUTES` | 15 | lockout duration |
| `SRTC_ALLOWED_ORIGINS` | — | comma-separated cross-origin allowlist |
| `SRTC_MAX_CONCURRENT_JOBS` | cores/2 | concurrent transport subprocesses |
| `SRTC_SCRIPT_CONSOLE` | `local` | the Python script console; **always refused when `SRTC_AUTH=on`** (a script runs with the server's own access, and there is no per-user sandbox) |

## Testing

`crates/viewer-server/tests/api_smoke.rs` drives the real router in process. The
auth-off suite pins that no login is required and every route still answers; the
isolation test pins that the same relative path is a different file for each
user and that neither can traverse into the other's home.

Anything needing Postgres is verified by hand against a throwaway container:

```bash
docker run -d --name pg -e POSTGRES_PASSWORD=pw -e POSTGRES_DB=srtc \
    -e POSTGRES_USER=srtc -p 15432:5432 postgres:16-alpine
export SRTC_DATABASE_URL=postgres://srtc:pw@127.0.0.1:15432/srtc
echo -n 'a long enough password' | \
    ./target/release/srtc-viewer admin add-user --email me@example.com --password-stdin --admin
SRTC_AUTH=on ./target/release/srtc-viewer --host 127.0.0.1 --port 18099
```
