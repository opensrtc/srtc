# Security

## Reporting a vulnerability

Please report security issues privately, using GitHub's **Report a vulnerability**
button on the Security tab of this repository, or by email to
jeff.t.clemens@gmail.com, rather than opening a public issue.
Include what you did, what happened, and the version or commit. We will confirm
receipt and keep you posted on the fix.

Please do not run intrusive testing against anyone else's deployment.

## What SRTC is, from a security point of view

Most of this repository is a batch physics code: it reads input files, computes,
and writes results. It makes **no network requests at transport time** —
`reqwest` appears only in `srtc-data/src/download.rs`, which fetches evaluated
nuclear data when you explicitly ask it to.

The web viewer is the part with a threat model, and the honest statement is:

> **The viewer is built for a trusted LAN or a single workstation. It is not
> hardened for exposure to the internet.**

Specifically, and by design:

- It **binds `0.0.0.0`** by default, so it is reachable from other machines on the
  network as soon as it starts. Pass `--host 127.0.0.1` to keep it local.
- `SRTC_AUTH` defaults to **off**, which gives a single implicit local user with
  no login at all. Accounts need `SRTC_AUTH=on`, a Postgres instance, and users
  created with `srtc-viewer admin add-user`. See
  [docs/AUTH_AND_USERS.md](docs/AUTH_AND_USERS.md).
- It **subprocesses the `srtc` binary** to run calculations, with arguments
  assembled from request data (`runspec.rs`, `jobs.rs`).
- It **accepts file uploads** — geometry decks, spectra, STEP CAD — and writes
  them under a per-user home directory.
- There is **no rate limiting and no job quota**. A transport run is deliberately
  expensive; anyone who can reach the API can consume the machine.

Path containment for per-user directories is asserted by
`crates/viewer-server/tests/api_smoke.rs`, which runs in the `unit` CI job.

## If you need to expose it

Put it behind something that does the parts it does not: a reverse proxy
terminating TLS, an authenticating gateway, and network-level access control.
Turn `SRTC_AUTH=on` so requests resolve to real accounts. Treat uploaded geometry
as untrusted input.

## Results are not a security property, but they are a trust property

A physics library built from the `data/xs_sample/` seed tables is an engineering
fixture, not evaluated nuclear data, and a run against it produces plausible
numbers that mean nothing. The CLI prints an unmissable banner, and the viewer
**refuses** physics jobs (HTTP 409) on a library that is stale, unstamped, or
whose content digest does not match its stamp. That refusal exists because a
deployment whose data volume was never reloaded once reported an air geometry's
dose after transporting it as aluminium. Please do not work around it.

## Supported versions

SRTC is pre-1.0 and fixes land on `main`. If you are running a tagged release and
cannot move, say so in the report and we will discuss a backport.
