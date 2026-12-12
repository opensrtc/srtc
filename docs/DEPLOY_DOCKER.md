# Distributing SRTC as Docker images (no source access)

Three distribution modes exist side by side:

| mode | built by | what the recipient needs | accounts |
|---|---|---|---|
| **Developer** (build from source) | `docker-compose.yml` | the full repo | yes (Postgres) |
| **Registry release** (pull prebuilt images) | `scripts/release_docker.sh` → `docker-compose.release.yml` | that one file + registry access | yes (Postgres) |
| **Offline bundle** (one downloadable file) | `scripts/release_bundle.sh` → `dist/srtc-<tag>-<arch>.tar.gz` | Docker, and nothing else | no — single user |

The first two run multi-user: a `db` service holds accounts, everyone signs in,
and each user gets a home under `/work/users/<id>`. Accounts are created with
`srtc-viewer admin add-user`; see **`docs/AUTH_AND_USERS.md`**. The offline
bundle deliberately stays single-user with no database, because its whole promise
is "Docker and nothing else, offline".

The images are multi-stage builds: the final layers contain **binaries, the web
`dist`, examples, and physics data — no source code**. Keeping the GitHub repo
(and the registry packages, if desired) private is what actually gates access;
the compose file itself is safe to hand out.

> **The registry release and the offline bundle carry a built physics library**
> (the `srtc-data` image holds `data/processed`, which is derived from JENDL-5 by
> default). JENDL-5 has no explicit redistribution licence, so the SRTC project
> publishes neither (see `THIRD_PARTY.md`). They are for deploying within your own
> organisation from a library you built; do not post one publicly. Anyone else
> builds their own library (`scripts/fetch_physics_data.sh`) and runs
> `docker compose --profile init up data-init` to load it.

Pick the **offline bundle** when the recipient should not need a registry
account, a network connection, or any setup beyond installing Docker — it is one
file plus one command. Pick the **registry release** when you want `docker pull`
upgrades and the recipients can `docker login`.

## Offline bundle (one file, one command)

```bash
# 1. Populate data/processed on the host (the bundle packages it):
./scripts/bootstrap.sh --multigroup

# 2. Build the bundle for this machine's architecture:
./scripts/release_bundle.sh v0.9.0
# → dist/srtc-v0.9.0-amd64.tar.gz
```

Hand over the tarball. The recipient — macOS or Linux, Docker installed — runs:

```bash
tar xzf srtc-v0.9.0-amd64.tar.gz && ./srtc-v0.9.0-amd64/install.sh
# → http://localhost:8080
```

`install.sh` verifies checksums, `docker load`s the three images, copies the
physics libraries into the `srtc-data` volume, brings the stack up with
`pull_policy: never`, and waits for `/api/health`. It also handles the lifecycle:
`--status`, `--stop`, `--start`, `--port N`, `--uninstall`. Re-running it on a
newer bundle upgrades in place, keeping the recipient's jobs and geometry
(`srtc_srtc-work` volume).

What goes in the bundle, and the knobs:

- `--platform linux/arm64` (Apple Silicon) or `linux/amd64,linux/arm64` for one
  bundle each. Defaults to the build host's architecture. **Cross-arch builds
  emulate static OpenCASCADE and take hours** — build arm64 natively on an arm64
  machine instead (see the manifest-stitching note below, which applies equally).
- `--data-libs jendl-5` (the default) ships only the library the server actually
  reads — `SRTC_DATA_DIR` points at one library and every job path passes it
  explicitly, so the ~470 MB of alternate evaluations and root-level files in
  `data/processed` are dead weight. `--data-libs all` ships everything;
  `--data-libs jendl-5,endf-b-viii.1` ships a chosen set (the first is the one
  the server points at).
- `--out`, `--no-archive` (leave the staged directory for inspection).

The bundle sources live in `packaging/bundle/` (`install.sh`, the offline
`docker-compose.yml`, and the end-user `README.md`) — edit them there, not in a
generated `dist/` copy. The release script generates `.env` (tag, arch, port,
library), `VERSION` (tag, commit, xs digest), and `SHA256SUMS`.

One capability is deliberately absent from both image-only modes: building
multigroup data for a **new** material from the GUI needs the raw ENDF/JENDL
tree and the source toolchain, and the data volume is mounted read-only. The
end-user README says so.

## Publishing a release (maintainer)

One-time per machine:

```bash
docker login ghcr.io          # PAT with package:write
# only needed for cross-arch builds (amd64 host building the arm64/Pi images):
docker run --privileged --rm tonistiigi/binfmt --install arm64
```

Per release:

```bash
# 1. Populate data/processed on the host (the data image packages it):
./scripts/bootstrap.sh --multigroup

# 2. Build + push backend / frontend / data images for amd64 + arm64:
./scripts/release_docker.sh v0.9.0
# variants:
#   SRTC_IMAGE_REPO=ghcr.io/myorg ./scripts/release_docker.sh v0.9.0
#   PLATFORMS=linux/arm64 ./scripts/release_docker.sh v0.9.0     # Pi-only
```

Heads-up on arm64: the backend image compiles static OpenCASCADE (srtc-cad),
which takes hours under QEMU emulation. For regular arm64 releases, prefer
building natively: run `PLATFORMS=linux/arm64 ./scripts/release_docker.sh
v0.9.0-arm64` on an arm64 machine (a Pi 5 with 8 GB works) and
`PLATFORMS=linux/amd64 … v0.9.0-amd64` on an x86 host, then stitch the
per-arch tags into one multi-arch manifest:

```bash
docker buildx imagetools create -t $REPO/srtc-backend:v0.9.0 \
  $REPO/srtc-backend:v0.9.0-amd64 $REPO/srtc-backend:v0.9.0-arm64
```

(Pushing the same tag from two hosts does NOT merge — the second push
overwrites the manifest.)

Image access control: on GHCR, packages inherit repo visibility by default;
they can also be made private independently and shared per-user — recipients
`docker login ghcr.io` with a `read:packages` token.

## Running from images only (end user — e.g. a Raspberry Pi 5)

Prerequisite: Docker (`curl -fsSL https://get.docker.com | sh`), 64-bit OS.

```bash
docker login ghcr.io                                  # if packages are private
export SRTC_IMAGE_REPO=ghcr.io/opensrtc SRTC_IMAGE_TAG=v0.9.0
docker compose -f docker-compose.release.yml --profile init up data-init
docker compose -f docker-compose.release.yml up -d
# open http://<host>:8080
```

`data-init` is a one-shot copy of the physics libraries into the shared
`srtc-data` volume; rerun it after pulling a newer `srtc-data` image.

## Hosting on AWS (Elastic Beanstalk)

`scripts/deploy_aws_eb.sh` deploys the same three release images to an
Elastic Beanstalk **Docker Compose** environment — all parameters (region,
instance type, image repo/tag, GHCR credentials for private packages) sit at
the top of the script. It is idempotent: first run creates the standard EB IAM
roles, the application, and the environment; later runs deploy the new image
tag in place.

```bash
aws configure                       # once
GHCR_USERNAME=me GHCR_TOKEN=ghp_… ./scripts/deploy_aws_eb.sh
# → http://srtc-viewer.<region>.elasticbeanstalk.com
./scripts/deploy_aws_eb.sh --bundle-only   # inspect the EB zip without deploying
./scripts/deploy_aws_eb.sh --terminate     # tear down (stops billing)
```

Design choices, and what changes when you get a domain:

- **No domain needed**: the environment's `…elasticbeanstalk.com` CNAME is
  public. With a domain later: CNAME it to the environment, switch
  `ENVIRONMENT_TYPE=LoadBalanced`, attach an ACM certificate for HTTPS.
- **SingleInstance** by default (one EC2 box, no load balancer — the cheap
  configuration). Jobs run on this instance, so `INSTANCE_TYPE` is the knob
  that matters: `t3.large` is a demo, 8+ vCPU (`c7i.2xlarge`) makes adjoint
  runs pleasant.
- The bundle's `data-init` service refills the physics-data volume from the
  `srtc-data` image on every deploy, so data updates ship like code updates.
- Registry credentials are set as EB environment properties and used by a
  prebuild `docker login` hook — they are not stored in the bundle zip.

## Native install from source (developers, incl. Raspberry Pi 5)

```bash
git clone <repo> && cd srtc
./scripts/bootstrap.sh --all     # toolchain, deps, srtc + multigroup + viewer
./scripts/restart_viewer.sh            # http://<pi>:8081 (dev instance, work-dev/)
```

A native launch is a *developer* instance: port 8081, its own `work-dev/` state, so
it cannot collide with a compose stack on the same box. To serve a native build to
others instead of running containers, pass `--port 8080 --work-dir work` explicitly
and make sure no compose stack is running — the two must never share a work dir.

The script caps parallel jobs on <8 GB boards and skips the heavy srtc-cad
(OpenCASCADE) build — see its `--help`.
