# Open-source release plan — `opensrtc/srtc`

Written 2026-11-23 for a public announcement on 2026-11-25. Scope: what has to
change before the code is pushed to a public repository, what the commit-level
regression gate should be, and what is deliberately deferred.

The organising principle is the one thing this code has to get right in public:
**a reader must be able to tell what SRTC has been shown to reproduce, to what
tolerance, against which reference code — and must not be able to get a plausible
number out of it by accident.** Everything in P0 serves that or is a legal
requirement. Everything else waits.

Status legend: `[ ]` not started, `[~]` in progress, `[x]` done.

## Done in the 2026-11-23 session

Eight commits on `response-kernel`, tip builds, working tree clean.

| Item | What landed |
|---|---|
| P0.1 Licensing | `LICENSE` (MIT), `THIRD_PARTY.md`, `geant4/sphere_dose_adjoint/LICENSE` (Geant4 Software License v1.0). Data provenance, the OCCT/LGPL binary-distribution question, and the seed-table and NIEL caveats all written down. |
| P0.2 First run cannot lie | `pointwise_provider.toml` records what built each library; `srtc` prints a 16-line banner before transporting on seed tables; `scripts/fetch_physics_data.sh` is the one-command real-data path; `ci_run_tests.sh` and the CI physics job refuse a seed library. |
| P0.3 Portability | `RUST_TEST_THREADS=96` removed; PHITS path is `SRTC_PHITS_BIN`; `rust-toolchain.toml` pins 1.96.0; `rust-version` declared. **No tracked file contains `/home/jeff` any more** (was 2397 lines). |
| P0.4 Disclosure triage | 223 scratch files and the customer-named vehicle study untracked (kept on disk, gitignored). Every directory a test reads is kept. |
| P0.6 Validation statement | `docs/VALIDATION.md` is now authoritative: measured table, the detector-convention rule, known limitations with numbers, a "what is NOT validated" section, and the aluminium-adjoint certification caveat the website's table did not carry. |
| P0.7 Project files | README rewritten; `CONTRIBUTING.md`, `SECURITY.md`, `CODE_OF_CONDUCT.md`, `CITATION.cff`, PR template, three issue templates. |
| P0.8 In-flight branch | Response-kernel work committed and added to the physics tier. |
| P1.1 Pipeline on | `ci.yml` triggers on push and PR with four gates (lint / unit / web / physics) plus a path-filtered `cad` job; `nightly.yml` added. |
| P1.2 Green means something | Clippy passes with `-D warnings` across all five crate/feature configurations (one deny-level defect fixed); `cargo fmt --check` clean; `SRTC_REQUIRE_DATA=1` turns a missing-data skip into a failure, via `src/testsupport.rs`, which has unit tests of its own. |
| P1.4 Missing gates | `tests/reproducibility.rs` and `tests/examples_smoke.rs`. |
| P1.5 Infrastructure split | 20 files of srtc.space / Firebase / GCP / AWS infrastructure untracked, cross-references fixed. |

### Found while doing it

- **A run's answer depends on the job count.** `run_sequential` threads one RNG
  stream through all histories; `run_parallel` seeds per history from the flat
  index. Both unbiased, but the dispatch depends on `resolve_jobs()`, which
  defaults to the machine's own parallelism — so the same deck, same seed, same
  history count answers differently on a different box (0.8% in dose at 4000
  histories). Reproducing a published SRTC number currently needs the core count
  of the machine that produced it. Pinned, with the fix deferred because unifying
  the seeding re-measures every band whose run takes the sequential path.
- **The published aluminium adjoint ratio rests on an uncertified reference** —
  now footnoted in `docs/VALIDATION.md`.
- **Two vestigial viewer request fields**: `AdjointSpec::record_tracks` and
  `PureAdjointSpec::{shield_mm, inner_region, shield_region}` are accepted by the
  API and acted on by nothing. `shield_mm` has no serde default, so it is still
  *required* of a client and cannot be deleted without a wire-compatibility
  decision. Flagged in the source, not resolved.
- **Commits in this series are not individually buildable.** The response-kernel
  work was uncommitted when the series started and spans the same files as the
  formatting pass, so declarations and definitions could not be separated. Moot
  after the squash; noted so nobody bisects into it.

### Faults introduced during this session, and the pattern

Five, all in code the local gate or a workflow could not exercise until it ran.
Recorded because the pattern is more useful than the individual fixes: **every
one was in a check or a config that reads as correct and cannot be executed
locally.**

| Fault | Would have caused |
|---|---|
| `RUST_TEST_THREADS: ""` | every CI test job to panic before running a test (libtest rejects an empty value) |
| `SRTC_REQUIRE_DATA` set workspace-wide | the `unit` job to fail, since it deliberately has no library and `examples_smoke` skips for that reason |
| `cad` job gated on `github.event.commits` | the CAD gate to silently never run on a pull request (that field exists only for pushes) |
| W-184 ENDF filename guessed as MAT 7443 | the CI data fetch to 404 (7443 is W-186) |
| Seed-guard `grep -q 'xs_sample_seed'` | **every** physics run to be refused — it matched the legend comment in the marker it was reading, and did reject a real evaluated library |

The last is the instructive one: a guard that cannot tell the thing it guards
against from a *description* of that thing is worse than no guard, because it
teaches people to bypass it. All five are fixed and, where testable, verified in
both directions rather than only the direction that was broken.

Two follow-ups this suggests:

- [ ] **Have `srtc data status` report the provider**, so the shell greps in
      `ci_run_tests.sh` and `ci.yml` can ask the binary instead of parsing TOML.
      This is the pattern `CLAUDE.md` already praises for the data stamp — "the
      viewer asks the same binary the same question, so operator and GUI never
      disagree" — and it would have made the fault above impossible.
- [ ] Consider `actionlint` in the lint gate. It catches the `github.event`
      context mistake and several others statically, which is exactly the class
      of fault that cost four of the five above.

### Still open before Wednesday

### The push, exactly

Not run by anyone yet — an orphan branch is one-way, so read the tree first.
Order matters: make the repository public *before* the first push, or that push
spends ~70 minutes of a 2 000-minute private allowance and the checks cannot be
required anyway.

```bash
# 0. Gate must be green first.
./scripts/ci_run_tests.sh all

# 1. Public, before anything is pushed.
gh repo edit opensrtc/srtc --visibility public --accept-visibility-change-consequences

# 2. Squash: an orphan branch takes the current tree with no ancestry, so
#    nothing from 752 commits of history can arrive unintentionally.
git checkout --orphan public-main
git add -A
git commit -m "Initial public release"

# 3. The repository is empty, so whatever lands first becomes the default
#    branch. Push it as main.
git push opensrtc public-main:main

# 4. Back to the working branch; public-main is a throwaway.
git checkout response-kernel
```

Then, in the repository settings:

- **Settings → Branches → Add rule** for `main`: require status checks, and
  select `Lint (fmt + clippy)`, `Build and unit tests`, `Web (typecheck, unit,
  build)` and `Physics validation`. They only become selectable after they have
  run once, so push first, let CI complete, then add the rule.
- **Settings → Actions → General**: confirm workflows are allowed to run.

Verify the first run before announcing: the `physics` job log should print the
provider line (`pointwise_provider = "evaluated"`, `pointwise_source = "JENDL-5"`)
and the `validation-measurements` artifact should be attached to the run.

- [ ] **Make `opensrtc/srtc` PUBLIC before the CI workflows matter.** It is
      private today, and the org is on the Free plan, where that means a 2 000
      minute monthly Actions allowance and **no branch protection** (rulesets on
      private repositories need Team or Enterprise). One push through all four
      gates costs roughly 70 runner-minutes, so the allowance is ~28 pushes a
      month, and the gate that is supposed to protect `main` cannot be required.
      Public repositories get unlimited standard-runner minutes and branch
      protection at no cost. Everything in P1.1 assumes public.
- [ ] **Squash and push** to `opensrtc/srtc`. The repository is empty, so the
      default branch is whatever lands first — push `main`. Then set branch
      protection requiring `lint`, `unit`, `web`, `physics`.
- [x] Repository path wired into `README.md`, `CITATION.cff` and
      `.github/ISSUE_TEMPLATE/config.yml`.
- [ ] Confirm the MIT copyright holder line in `LICENSE` ("Jeffrey Clemens") is
      the attribution you want.
- [ ] Answer the JENDL redistribution question in P0.1 before publishing any
      prebuilt library as a release asset. Publishing the *builder* needs no
      answer; publishing a derived table does.
- [ ] Move the untracked `site/`, `cloud/` and GCP scripts into a private
      `srtc-site` repository, and decide whether the download gate survives at
      all now that the source is public.
- [ ] **P1.3 is not done**: the reference tests measure ratios and CI uploads the
      artifacts, but `docs/VALIDATION.md`'s table is still hand-maintained. Have
      the nightly job regenerate it so the public claim is a build output.

## Decisions taken (2026-11-23)

| Question | Decision |
|---|---|
| Repository scope | **Engine + viewer, not the operator infrastructure.** Ship `src/`, `crates/`, `srtc-data/`, `web/`, `examples/`, `tests/`, `docs/`, and the container/packaging files. `site/`, `cloud/download-gate/`, `firebase.json`, `.firebaserc` and the GCP/Firebase scripts move to a private `srtc-site` repository. |
| Git history | **Squash to one `Initial public release` commit.** The full 752-commit history stays in the existing private repository. |
| Licence | **MIT**, as `Cargo.toml` has declared all along. Add the missing text. The Geant4-derived subtree keeps the Geant4 Software License. |
| `response-kernel` work | **Commit it, and gate it** — add `response_kernel` to the physics tier. `docs/README.md` already advertises the feature. |

---

## Findings from the pre-release scan

Measured on commit `d1ddb4e`, branch `response-kernel`, 2026-11-23.

What is already in good shape, and should not be touched:

- **Git history is clean.** 752 commits, no blob over 1 MB anywhere in history,
  no secrets (the `.env` holding the Postgres password is gitignored and was
  never committed; every `password`/`secret` hit in history is documentation or
  argument-handling code). `.git` is 106 MB.
- **The test suite is real.** 55 integration targets, ~160 unit-test modules,
  and the reference-curve suite asserts banded ratios against committed
  Geant4 / PHITS / OLTARIS / Shield2Dose exports. `docs/REFERENCE_CURVES.md`
  records provenance and band rationale per curve. This is the asset.
- **Known-bad physics is pinned, not hidden.** 50 `#[ignore]`d tests, most of
  them either diagnostics or *flip-green targets* that fail when a known gap
  closes, paired with a pinned band at today's measured value that fails on
  drift. This is the right pattern and it is worth saying so in public.
- **No runtime network access.** `reqwest` appears only in
  `srtc-data/src/download.rs` (the ENDF fetcher). Transport never phones home.
- **Almost no technical debt markers.** 2 `TODO`s in `src/`, one `unsafe` block
  (the OpenCASCADE FFI, where it belongs).
- **The CI workflow already exists and encodes the hard-won runner setup** — it
  is only disabled.
- **The fast tier is green right now.** `./scripts/ci_run_tests.sh fast` run on
  this commit: **677 passed, 0 failed, 19 ignored**, exit 0 — including the
  `srtc-cad` STEP/CSG ray-parity target and the web transform tests.

What has to change, in priority order, is below.

---

## P0 — blocking the push

### P0.1 Licensing `[ ]`

- No `LICENSE` file exists. `Cargo.toml` declares `license = "MIT"`; the
  repository has never carried the text.
- **`geant4/sphere_dose_adjoint/` contains 29 files derived from Geant4's
  `exampleRMC01`**, each carrying the Geant4 Collaboration copyright header and
  the Geant4 Software License notice. That subtree is not ours to relicense.
  Required: keep the headers intact, add
  `geant4/sphere_dose_adjoint/LICENSE` with the Geant4 Software License text, and
  a top-level `THIRD_PARTY.md` naming the subtree, its licence, and the
  acknowledgement condition (the licence requires acknowledging Geant4 in
  resulting publications).
- Nuclear and atomic data provenance needs its own statement, separate from the
  code licence, because the repository ships *derived* tables:
  - committed inputs: `data/reference/isotopes.csv` (CIAAW/AME),
    `data/compendium/` (material compositions), `data/niel/` (NIEL curves),
    `data/fixtures/` (NIST PSTAR/ESTAR and XCOM extracts).
  - the HDF5 libraries are synthesised from JENDL-5 (JAEA) and NIST data.
  JENDL's terms must be read before any prebuilt library is published as a
  release asset (P1.2) — free use with citation is the expectation, but
  redistribution of a derived table is the question to answer, and it should be
  answered rather than assumed. Until it is answered, publish the *builder*, not
  the built library.
- Reference data committed under `geant4/`, `tests/comparisons/` and
  `test_spectrums/` are our own runs of Geant4, PHITS, OLTARIS and Shield2Dose.
  No PHITS or Geant4 source or binary is committed (verified: only `.inp`,
  `.out`, `.eps`, and our own scripts). Each reference directory should name the
  code, version and physics list that produced it — `geant4/GEANT4_PHYSICS.md`
  already does this for Geant4 and is the model.

### P0.2 First run must not be able to lie `[ ]`

This is the most serious issue found, and it is a trust issue rather than a bug.

- A fresh clone + `cargo build` populates the `data/processed` **root** from the
  engineering seed CSVs in `data/xs_sample/` — not from evaluated nuclear data.
  The root is left **unstamped**, and `srtc run` deliberately *allows* unstamped
  data (so the repo's own build output and the stock decks in `examples/` work).
- Running against it prints only this, and proceeds:
  `[data] note: the pointwise layer in … carries no recorded version, so it
  cannot be checked against this build.`
  Nothing in that sentence tells a new user that the hadronic tables they just
  transported on are a bootstrap fixture.
- Meanwhile every committed example points at `data/processed/jendl-5`, which a
  fresh clone does **not** have (gitignored; `cargo build` writes the root, never
  the per-library subdirectory). So the README's own quick-start command fails
  on a clean checkout.

Required, all three:
1. A loud, unmissable banner when the loaded pointwise library is seed-derived or
   unstamped — naming what it is ("engineering seed tables, not evaluated nuclear
   data; results are not physical") and the one command that fixes it. The
   precedent for taking this seriously is already in `CLAUDE.md`: a deployment
   whose data volume was never reloaded once reported an air geometry's dose
   after transporting it as aluminium.
2. A documented, single-command data acquisition path that a newcomer can
   actually run. `scripts/ci_fetch_endf_minimal.sh` already fetches 18 ENDF zips
   from IAEA in ~15 s and is the right basis; promote it to
   `scripts/fetch_physics_data.sh`, make it build the libraries too, and put it
   in the README as step 2 of install.
3. Make `cargo build` on a fresh clone either produce a *stamped* seed library
   that identifies itself as such, or produce nothing at all. Silently producing
   an unlabelled library is the failure mode.

### P0.3 Make the repository portable off Jeff's machine `[ ]`

- **`.cargo/config.toml` sets `RUST_TEST_THREADS = "96"`.** On a 2–4 core GitHub
  runner or a contributor's laptop this will thrash or OOM on the MC-heavy
  targets, and it will look like a flaky test suite rather than a config. Remove
  the `[env]` block; keep the `t`/`ts` aliases, and set the thread count in CI
  explicitly.
- Hardcoded `/home/jeff/phits/PHITS333_NEA/phits/bin/phits.sh` as a **clap
  `default_value`** in four `src/main.rs` subcommands and in
  `src/validation/phits_compare.rs:256`. Make it env-driven (`SRTC_PHITS_BIN`)
  with no default, and fail with a sentence that says what to set.
- `scripts/phits_env.sh` and `scripts/restart_viewer.sh` reference `/home/jeff`
  paths; make them overridable.
- No MSRV and no pinned toolchain. Add `rust-version` to the workspace manifest
  and a `rust-toolchain.toml` (currently building on 1.96.0). Without a pin,
  clippy's lint set shifts under the gate and CI goes red on a day nobody
  touched the code.

### P0.4 Disclosure triage of committed artifacts `[ ]`

8 MB and 553 files under `tests/comparisons/` — not a size problem, a disclosure
and clarity problem. Only ~23 of those directories are actually read by a test
(`git grep -ohE 'tests/comparisons/[^ ]+' tests/*.rs src/`).

- **`tests/comparisons/scania_truck_fe_vs_al/` (29 files) names a real company**
  and is a study of their vehicle. Decide explicitly whether that ships. If the
  study is worth keeping as a worked example, rename it to something generic and
  strip the identifying deck comments; otherwise drop it.
- `tests/comparisons/overnight_c35c0fe_20260706_220242/` (94 files),
  `postrun_*`, `archive/`, and the `dose_spectrum_report/production_run_*.log`
  files are dated run scratch, several carrying `/home/jeff` paths (2397 such
  lines across the tree, almost all in these logs). They are development
  history, not reference data. Move them out of the public repo.
- Keep, and label clearly, the directories a test reads — those are reference
  data and deleting them breaks the gate.

### P0.5 Decide the repository's history `[ ]`

The history is clean of secrets and large blobs, so carrying all 752 commits is
*safe*. But it carries the customer directory name, the `/home/jeff` logs, and
every superseded physics claim, in a form that cannot be withdrawn after the
push.

**Recommendation: squash to a single `Initial public release` commit in
`opensrtc/srtc`, and keep the full history in the existing private repository.** The
development narrative is valuable but it lives fine in private; what makes the
transport trustworthy in public is the reference-curve suite and the validation
table, not the commit log. A squash also lets P0.3's `cargo fmt` pass (1731 files
currently differ from rustfmt) land invisibly instead of as a 100k-line diff.

### P0.6 The public validation statement `[ ]`

`site/physics.html` already carries the best version of this: SRTC/reference
ratios for nine comparisons, each measured from a committed curve that the
regression suite asserts against, **plus** the paragraph on detector convention
that makes the ratios reproducible ("a ratio quoted without its detector
convention is not a result" — the same 2 mm aluminium problem reads 1.01 against
Geant4 with a point detector and 1.70 with a 1 mm silicon ball).

That belongs in the repository as the single authoritative source, not only on
the website:

- Create `docs/VALIDATION.md` holding the table, the detector-convention note,
  and the known-limitations list, each row naming the test that enforces it.
- Generate `site/physics.html`'s table from it (or at minimum add a check that
  they agree), so the public claim and the enforced band cannot drift apart.
- **One caveat the public table does not yet carry, and must.** Its headline
  adjoint row is aluminium (1.01 / 0.69), and commit `52d037d` established that
  **the Geant4 adjoint reference has no valid certification in aluminium at any
  depth**: `RMC01DetectorConstruction` nests the sensitive volume inside the
  shield orb with no overlap check, so the recorded `--sv-radius-mm 3`
  certification certified a silicon ball, and with a real shield aluminium
  diverges from 1 mm onward via rare enormous-weight histories whose rate rises
  with depth. The aluminium *dose* numbers are stable; the certificate is
  missing. Fe/Cu/W are sound (0.5%-converged at 2e7, reproducing their own
  forward to 1.5–3.9%). Either footnote the aluminium row or lead with Fe/Cu/W.
  Publishing an uncertified reference as the headline is precisely the kind of
  claim that costs trust once someone checks it.
- `docs/VALIDATION_REFERENCE.md` §7 is a *running log* that mixes "Fixed",
  "Open" and "Known gap" rows across eight months, and several of its figures are
  superseded by the 2026-07-31 S-ratio work and the 2026-08-31 re-measurement.
  It is the right document for a developer and the wrong one for a newcomer.
  Leave it in place, retitle it as a development log, and point the newcomer at
  `docs/VALIDATION.md`.

### P0.7 Project files a public repo needs `[ ]`

`README.md` still opens "SRTC-RS — 1D Monte Carlo Space Transport MVP / This
branch is a fresh Rust rewrite prototype for 1D Monte Carlo radiation
transport." The code is now three transport solvers, a CSG geometry engine, STEP
CAD import, a web workflow GUI and a multi-user deployment. The README is the
single most-read file in the repository and it currently undersells and
misdescribes the project.

- [ ] Rewrite `README.md`: what SRTC is, the three solvers, install (including
      the data step from P0.2), a quick start that works on a clean clone, a
      pointer to `docs/VALIDATION.md` above the fold, and the known gaps.
- [ ] `LICENSE`, `THIRD_PARTY.md` (P0.1).
- [ ] `CONTRIBUTING.md` — build, the local gate (`./scripts/ci_run_tests.sh`),
      and the rule that matters: **a physics change needs a reference-curve band
      or it does not land.**
- [ ] `SECURITY.md` — where to report, and the honest statement that the viewer
      binds `0.0.0.0` by default, defaults to `SRTC_AUTH=off` (one implicit local
      user), and subprocesses the `srtc` binary. It is built for a trusted LAN
      or a single workstation. Someone will expose it to the internet on day one
      unless this is stated plainly.
- [ ] `CODE_OF_CONDUCT.md`, issue templates, and a PR template whose first line
      is "which validation gate covers this change?"
- [ ] `CITATION.cff` — this is a scientific code; people will need to cite it.

### P0.8 Decide on the in-flight branch `[ ]`

`response-kernel` is level with `main` but carries ~2000 uncommitted lines:
`src/kernel.rs` (355), `tests/response_kernel.rs` (380),
`docs/RESPONSE_KERNEL.md` (184), `docs/SPAR_INTERFACE.md` (244), plus 855 lines
of edits across `src/main.rs`, `src/transport/mod.rs` and `src/raytrace/`.
`docs/README.md` already advertises both features. Either commit it (with
`response_kernel` added to the physics tier) or shelve it — but do not push a
repository whose documentation describes a feature the tree does not contain.

---

## P1 — before the announcement goes out

### P1.1 Turn the regression pipeline on `[ ]`

The single highest-leverage change available, and it is nearly free.
`.github/workflows/ci.yml` is complete, correct, and set to `workflow_dispatch`
only — for one reason, recorded in `docs/CI.md`: *"This account does not pay for
GitHub Actions minutes."* **A public repository gets unlimited Actions minutes on
standard runners, and branch protection, at no cost.** Going public removes the
only blocker. `docs/CI.md` even notes branch protection "needs GitHub Pro or a
public repo".

Proposed tier structure — see P1.2 for why the physics tier needs work before it
can be trusted as a gate:

| Gate | Trigger | Content | Budget |
|---|---|---|---|
| `lint` | every push + PR | `cargo fmt --check`; `cargo clippy --all-targets -D warnings` for both feature sets; `tsc --noEmit` | ~5 min |
| `unit` | every push + PR | today's `fast` tier minus `srtc-cad`; web unit tests + build | ~15 min |
| `physics` | every PR, push to `main` | cached ENDF + `build-multigroup` + the reference-curve suite | ~30 min |
| `cad` | PRs touching `crates/srtc-cad` or `crates/geometry`; nightly | `cargo test -p srtc-cad` (first run compiles static OCCT, ~15 min; cached after) | 2–15 min |
| `nightly` | schedule | the slow set at higher statistics: `dose_depth_materials` (~9 min), `electron_secondary_deep_shield`, `heavy_ion_oltaris*`, `reference_forward_3d` | ~2 h |

Then enable branch protection on `main` requiring `lint`, `unit` and `physics`.

### P1.2 Make a green badge mean something `[ ]`

Three gaps stand between the current suite and a gate an outsider should believe.
These matter more than adding any new test.

1. **Self-skips must fail in CI.** Many physics tests skip silently when a
   library is absent; `ci_run_tests.sh` only checks that
   `multigroup_coupled.h5` exists, not that each test actually *ran*. A green
   badge that means "nothing executed" is worse than a red one. Add
   `SRTC_REQUIRE_DATA=1`, honoured by every skip site, and set it in the physics
   job.
2. **Clippy cannot currently pass.** `srtc-data/src/hdf5/multigroup.rs:76` trips
   a deny-by-default lint — `(1, 1.min(m.n_total.max(1)), m.n_total.max(1))`,
   where `1.min(…)` is a constant `1`. Behaviourally harmless for an HDF5 chunk
   dimension, but it is a `min`/`max` combination that says something other than
   what it does, and it blocks the lint gate. ~17 other warnings across the
   workspace (10 in the `srtc` bin, 7 in `viewer-server`) must clear before
   `-D warnings`.
3. **The external data fetch is a flaky dependency inside the gate.** The
   physics tier downloads from `www-nds.iaea.org`. When IAEA is slow or down, CI
   goes red for a reason that has nothing to do with the change under test, and
   the first instinct will be to stop trusting the gate. Cache aggressively (the
   workflow already does) and add a fallback mirror of the minimal subset — or of
   the built library — as a release asset, subject to the licence answer in P0.1.

### P1.3 Publish the measurements, not just pass/fail `[ ]`

The reference tests already *measure* ratios and then assert a band. Have them
write the measured values to a JSON artifact, upload it from every physics run,
and have the nightly job regenerate `docs/VALIDATION.md`'s table from it. That
closes the loop P0.6 opens: the public validation claim becomes a build output
rather than a hand-maintained page, and it cannot drift from the code.

### P1.4 Two cheap regression gates that are missing `[ ]`

- **Determinism / `--jobs` invariance.** `src/transport/mod.rs:216` states the
  design property — "the per-history seeding is a pure function of the history's
  flat index, so the result does not depend on the schedule" — and nothing
  asserts it. Add: same seed and same `--jobs` is bit-identical across runs;
  `--jobs 1` and `--jobs 8` agree to float-merge-order tolerance. This catches
  the worst class of MC bug (thread-dependent RNG streams) for almost no runtime.
- **The stock examples run.** A smoke target that executes every deck in
  `examples/` at trivial statistics and asserts exit 0. The README's quick-start
  being broken on a clean clone (P0.2) is exactly what this catches, and it is
  the first thing every new user will do.

### P1.5 Deployment and website surface `[ ]`

Decide what ships. The repository currently contains `site/` (the srtc.space
Firebase site), `firebase.json`, `.firebaserc` (project `srtc-space`),
`cloud/download-gate/` (a Cloud Run password gate for a *private* release
bucket), `scripts/deploy*.sh`, `scripts/publish_release.sh`, `packaging/`, and
`scripts/setup_gcp_site.sh`.

None of it contains a secret, but it is all operator infrastructure for one
person's deployment, and the download gate's entire purpose — keeping a beta out
of general circulation — disappears the moment the source is public. Suggested:
keep `packaging/`, `Dockerfile*`, `docker-compose*.yml` and
`docs/DEPLOY_DOCKER.md` (users want these); move `site/`, `cloud/`, the Firebase
config and the GCP scripts to a separate private `srtc-site` repository.

---

## P2 — first weeks after launch

- [ ] **Docs triage.** 73 files in `docs/`, of which roughly half are dated
      internal artifacts — `SESSION_NOTES_*`, `*_SCOPE.md`, `*_PHASE0.md`,
      `phits-opus-handoff.md`, eight separate electron-adjoint investigation
      documents. They are genuinely valuable and should not be deleted; they
      should move under `docs/dev/` with an index that dates them, so
      `docs/README.md` can present a short public set. Several contain figures
      superseded by later work (P0.6) — the index should say so per document.
- [ ] `docs/CLAUDE_GETTING_STARTED.md` is listed first in `docs/README.md`'s
      contents table, above the human user manual. Reorder for a public reader.
- [ ] Split the 14 883-line `crates/viewer-server/src/lib.rs` and the
      ~6000-line `src/main.rs`. Not urgent, but the first external contributor
      will hit it.
- [ ] A worked end-to-end tutorial: CAD import → materials → detectors →
      adjoint run → dose, as a single page with committed inputs.
- [ ] Prebuilt physics-library release assets with digest verification, once
      P0.1's licence question is answered.
- [ ] `cargo deny` / `cargo audit` in the lint gate.
- [ ] Nightly coverage report.

---

## Deliberately deferred

**The adjoint electron transport gap stays open.** It is quantified, pinned by
regression tests, and documented; it is not being worked on for this release.
The handoff is `docs/DEFERRED_ADJOINT_ELECTRON.md`, which reconciles the
conflicting dates across the existing investigation documents and says what is
current. The public requirement is only that `docs/VALIDATION.md` state the gap
plainly, with the measured numbers and the recommended alternative.

Also deferred: out-of-core STEP parsing for very large assemblies; the AWS
Elastic Beanstalk deployment path (scripts merged, never run); thermal-neutron
mesh; an external neutron-benchmark anchor for the adjoint neutron pass.
