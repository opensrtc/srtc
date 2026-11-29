# SRTC — offline install bundle

Space Radiation Transport Code: 1D forward and 3D forward/adjoint Monte Carlo
transport with a browser workflow GUI. This bundle contains prebuilt Docker
images (binaries, web app, and physics libraries) — no source code, no registry
account, and no internet connection needed to install it.

## Install

```bash
tar xzf srtc-<version>-<arch>.tar.gz
cd srtc-<version>-<arch>
./install.sh
```

Then open **http://localhost:8080**.

`install.sh` loads the images, copies the physics libraries into a Docker
volume, starts the stack, and waits until the server reports healthy. Re-running
it is safe — it is how you upgrade to a newer bundle in place.

## Requirements

| | |
|---|---|
| **macOS** | Docker Desktop (Apple Silicon or Intel — match the bundle arch) |
| **Linux** | Docker Engine ≥ 20.10 with the Compose plugin: `curl -fsSL https://get.docker.com \| sh` |
| Disk | ~2 GB for the images plus room for job output |
| RAM | 8 GB minimum; transport runs scale with cores |

Pick the bundle matching your CPU: `arm64` for Apple Silicon Macs and ARM
servers, `amd64` for Intel/AMD. The wrong one still runs, under emulation,
several times slower — `install.sh` warns when it detects a mismatch.

## Managing the install

```bash
./install.sh --status       # container state + what the server reports
./install.sh --stop         # stop it; all jobs and data are kept
./install.sh --start        # start it again
./install.sh --port 9000    # serve on a different host port (remembered)
./install.sh --uninstall    # remove containers, images, and ALL data
```

Logs and lower-level control, from this directory:

```bash
docker compose logs -f backend
docker compose ps
```

## Multi-user: accounts and per-user profiles

By default SRTC installs **single-user**: no sign-in, one shared workspace. That
is the right shape for one person on a laptop, and it is what `./install.sh`
gives you.

On a **shared Linux machine**, switch on accounts:

```bash
./install.sh --multi-user               # first install, or convert an existing one
./install.sh --add-user alice@lab.gov   # prompts for a password, twice, not echoed
./install.sh --add-user bob@lab.gov
./install.sh --list-users
```

Everyone then signs in at the same URL and gets a **private profile**. The mode
is remembered in `.env`, so later `--start` / `--stop` / `--status` keep
addressing the same stack.

### What a profile is

Every request resolves to a signed-in account, and every path the server touches
is resolved under that account's home directory:

```
single-user   home = /work
multi-user    home = /work/users/<uuid>
```

That one rule is the whole isolation model. A home mirrors the single-user
layout, so each account gets its own:

| | |
|---|---|
| `job-*/` | run history — decks, logs, results, particle tracks |
| `curves/` | dose-depth curves they generate |
| `step/` | uploaded and converted CAD |
| `hi_env/` | uploaded heavy-ion environments |
| `outputs/`, `niel_cache/` | exports and computed NIEL curves |
| `user_materials.csv` | custom materials |
| saved projects, mission profiles | in the database, keyed by account |

**Shared and read-only** for everybody: the physics cross-section libraries, the
material compendium, and the *shipped* dose-depth curves and heavy-ion
environments. A user's own file **shadows** a shipped one of the same name;
writes always land in their own home. Nobody can read, list, or overwrite
another account's files, and job ids are checked against their owner — otherwise
guessing `raytrace-0003` would hand over someone else's run.

### What administrators should know

- **Accounts come from the CLI.** Self-service signup is off
  (`SRTC_SIGNUP=disabled`); `--add-user` is the only way in. Passwords must be
  at least 12 characters, are hashed with Argon2id, and are read from stdin so
  they never reach shell history, `ps`, or the container logs.
- **Sessions are server-side and revocable**, not JWTs. They expire after 12 h
  idle and 30 days absolute. Changing a password evicts that account's other
  browsers.
- **Plain HTTP by default.** The session cookie is not marked `Secure`, because
  a `Secure` cookie over plain HTTP is silently dropped by the browser and
  sign-in appears to succeed and instantly bounce. Put TLS in front of the stack
  and set `SRTC_COOKIE_SECURE=1` in `.env` before exposing it beyond a trusted
  LAN.
- **Concurrency is bounded.** `SRTC_MAX_CONCURRENT_JOBS` (default: half the
  cores) caps simultaneous transport subprocesses, so one person cannot bury a
  shared box. Add it to `.env` to change it.
- **Back up `.env` and the `srtc_srtc-db` volume.** `.env` holds the generated
  database password and cannot be recovered; `srtc-db` holds every account. It
  is the one volume that cannot be rebuilt by re-running something.

### Converting an existing single-user install

Switching to `--multi-user` keeps the physics data and the containers, but
everything already in `/work` belongs to **no account**, so no one sees it after
signing in. Adopt it into an account:

```bash
./install.sh --multi-user
./install.sh --add-user you@example.com
docker compose -f docker-compose.yml -f docker-compose.multiuser.yml \
  exec backend srtc-viewer admin adopt-work --email you@example.com --dry-run
# then re-run without --dry-run
```

Both paths are inside the same volume, so each move is an instant rename however
large the run folder.

### Other admin commands

Run from this directory, with both compose files:

```bash
alias srtcdc='docker compose -f docker-compose.yml -f docker-compose.multiuser.yml'
srtcdc exec backend srtc-viewer admin list-users
srtcdc exec backend srtc-viewer admin disable-user   --email x@y.com
srtcdc exec backend srtc-viewer admin reset-password --email x@y.com --password-stdin
```

## Where your data lives

Three Docker volumes, which survive `--stop` and bundle upgrades:

- `srtc_srtc-data` — the physics cross-section libraries (read-only at runtime).
- `srtc_srtc-work` — everything you create: saved geometry decks, uploaded STEP
  files, and run outputs.
- `srtc_srtc-curves` — the dose-depth curve library: the reference curves that
  ship with SRTC plus every curve you generate.
- `srtc_srtc-db` — **multi-user only**: accounts, sessions, saved projects and
  mission profiles. Back this one up; unlike the others it cannot be rebuilt.

Only `./install.sh --uninstall` (or `docker compose down -v`) deletes them. To
back up your work:

```bash
docker run --rm -v srtc_srtc-work:/work -v "$PWD":/out alpine \
  tar czf /out/srtc-work-backup.tar.gz -C /work .
```

## Command-line use

The backend image carries the `srtc` and `srtc-cad` binaries, so the full CLI is
available without the GUI. Put your input deck in the current directory:

```bash
docker compose run --rm -v "$PWD":/io backend srtc --help
docker compose run --rm -v "$PWD":/io backend \
  srtc run /io/mydeck.mcnp --data-dir /data/jendl-5
```

Outputs written to `/io` land in the current directory. On Linux they are owned
by uid 10001 (the container's unprivileged user); add `--user "$(id -u):$(id -g)"`
to `docker compose run` if you would rather own them yourself.

## Known limitation

Building multigroup data for a **new material** from the GUI ("make adjoint
ready") is disabled in this distribution: it needs the raw ENDF/JENDL nuclear
data and the source toolchain, neither of which ships here. Every material
already present in the bundled library works normally.

## Support

Report problems with the output of:

```bash
./install.sh --status
docker compose logs --tail 100 backend
```
