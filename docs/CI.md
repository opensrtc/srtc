# Continuous integration

Four gates run on **every push and pull request**, in rising cost:

| Job | What it checks | Typical duration |
|---|---|---|
| **lint** | `cargo fmt --check`, and `clippy -D warnings` for every feature combination that ships | ~5–10 min |
| **unit** | release build (1D and `geometry_3d`), `srtc-data` / `geometry` unit tests, analytic adjoint reciprocity (no nuclear data at all), the viewer's HTTP contract, and the committed-examples gate | ~15–25 min |
| **web** | viewer frontend: typecheck, unit tests, production build | ~5–10 min |
| **physics** | the reference-curve regressions, against a real evaluated library, as six parallel jobs behind one required check | ~20–25 min |

Others are conditional:

| Workflow | When | Why |
|---|---|---|
| **cad** (`cad.yml`) | pushes and PRs touching `crates/srtc-cad`, `crates/geometry` or `examples/step` | its first build compiles a static OpenCASCADE (~15 min), so it is not worth paying on every unrelated PR. A separate workflow rather than a job, because `on.<event>.paths` is the only path filter that works for pull requests — a job-level `if:` on `github.event.commits` looks equivalent and silently never fires on a PR, since that field exists only for pushes |
| **install** (`install.yml`) | PRs touching `scripts/`, the build files, `srtc-data/`, `data/`, `examples/` or the web lockfile; pushes to `main`; Mondays 07:00 UTC | a clean install on `ubuntu-24.04` and `macos-15`: `scripts/fresh_install_test.sh` feeds `install_linux.sh` / `install_mac.sh` to bash on stdin (the `curl \| bash` path) in an empty directory, then checks the library, the 1D and 3D examples, six materials and the GUI. Uncached on purpose — a new user has no cache. JENDL-5 on Linux and macOS takes the default path, DOWNLOADING the published charged-particle library for this source version; ENDF/B-VIII.1 on Linux BUILDS one from raw evaluations fetched from NNDC and TENDL (`data/library_sets/install-test.txt`, to fit the time budget), so the from-source path is covered too. The weekly run also adds a material with `srtc data add-material` on the ENDF/B leg |
| **macos** (`macos.yml`) | nightly; PRs touching `crates/srtc-cad`, the uninstaller, the script tests or `ci_run_tests.sh` | the fast tier, the CAD import tests and the whole Python suite on `macos-15`. Everything else but the clean install runs on Ubuntu, so a CAD import that crashed on exit and an uninstaller check that failed on every Mac both reached a release (issue #165) |
| **rerun-unstarted** (`rerun-unstarted.yml`) | an **install** or **macos** run ends red | GitHub sometimes never gives a macOS job a runner and cancels it after 15 minutes with no step run. This starts such a job again, at most twice; a job that ran and failed is left alone |
| **nightly** (`nightly.yml`) | 09:00 UTC daily | the slow set at raised statistics, a wider material set, the CAD gate unconditionally, and a run of the tests ignored for a known fault, with a warning for each that passes now |

Branch protection on `main` requires **lint**, **unit**, **web** and **physics**.

### How physics is split

Run end to end on one 4-core runner the tier took 87 of its 90 minutes
(2026-12-12): 20 in the Python engine tests, 37 in three Rust targets, 26 in the
other 63. It now runs as eight jobs side by side, and takes as long as the slowest:

| Job | Runs | Measured |
|---|---|---|
| Physics (shard 1 of 6) | `reference_thin_cell_ddd` | ~29 min |
| Physics (shard 2 of 6) | `reference_fe_w_dose_depth` | ~32 min |
| Physics (shard 3 of 6) | `dose_depth_materials`, `thin_slab_point_detector` and six more targets | ~22 min |
| Physics (shard 4 of 6) | `adjoint_electron_deep_dose`, `dose_depth_thin_shield`, `photon_wall_electrons_3d`, `heavy_ion_oltaris` | ~27 min |
| Physics (shard 5 of 6) | `reference_mono_spectra`, `adjoint_csd_toy` | not yet timed alone |
| Physics (shard 6 of 6) | every other target, and the backscatter guard | ~25 min |
| Physics (Python, docs examples) | `python/tests/test_docs.py` | ~10 min |
| Physics (Python, engine) | the rest of `python/tests` | ~10 min |

Each also pays about 3 minutes of setup (`.github/actions/physics-setup`:
toolchain, dependency cache, release build, library download).

Nothing was dropped and no statistics were lowered. The split is `shard_of` in
`scripts/ci_run_tests.sh`; a target it does not name runs in the last shard, and
a Python test file nobody names runs in the engine job, so a new test is never
left out. `./scripts/ci_run_tests.sh print-shard K` lists a shard's targets, and
`SRTC_CI_SHARD=K/6 ./scripts/ci_run_tests.sh physics` runs one locally. Without
that variable the tier runs whole, as before. Rebalance when a shard passes
about 30 minutes; its job fails at 45.

**Physics validation** is the one job branch protection requires for all of
them. It is green when every physics job passed, or when the tier was not needed
and none ran, and red otherwise.

A newer push to a pull request cancels the run before it, physics jobs included.
(They used to be uncancellable -- their condition contained `always()` -- so
every push waited out the previous run's physics job, up to 90 minutes.) A push
to `main` is never cancelled or queued behind another.

### What a green job means

`scripts/ci_run_tests.sh` checks the output of each test run, not only its status:

- A run that executes no test fails, so a renamed test or a wrong filter is noticed.
- With `SRTC_REQUIRE_DATA=1` (all physics jobs), a test that prints that it skipped
  itself fails the run, unless the script names it as an expected skip.
- What was left out is listed at the end of the log, under `NOT RUN`: the neutron tests
  (the published library has no neutrons), and the tests that read raw evaluations.
- Shard 5 also runs the library unit tests (`cargo test --lib`) on the published
  library. Without a library many of them have nothing to check, and the fast tier has
  only the small sample one that `cargo build` makes.

`./scripts/ci_run_tests.sh gaps` runs the tests that are ignored for a known fault. They
are expected to fail. One that passes is reported as a warning: un-ignore it. The rules
for writing a test are in [TEST_AUDIT.md](TEST_AUDIT.md).

### When physics is skipped

A pull request that changes only files the physics job neither compiles nor
reads skips it: the web app, `docs/`, top-level Markdown, the Dockerfiles and
compose files, `.github/` other than `ci.yml` and `actions/physics-setup/`, `packaging/` and
`crates/viewer-server/`. A dependency update confined to `web/` is the common
case. The rule is `scripts/ci_needs_physics.sh`, which lists what is safe and
runs physics for everything else, so a path nobody considered is validated
rather than skipped. `Cargo.lock` is not on the list: a crate update can move a
number, security fix or not.

A skipped job satisfies the required check. Three things keep that honest: the
job is skipped only on an explicit "not needed" (a failed or empty decision runs
it), every push to `main` runs it regardless, and **Validation ledger is
current** still runs on every pull request and fails if an engine or reference
file changed without its suites being re-recorded.

> Hosted CI was previously disabled (`workflow_dispatch` only) because GitHub
> Actions minutes were not paid for on a private repository. A **public**
> repository gets unlimited standard-runner minutes and branch protection at no
> cost, so going public is what turned this on.
>
> **This depends on the repository actually being public.** One push through all
> four gates costs roughly 70 runner-minutes. On a Free-plan *private*
> repository that is billed against a 2 000-minute monthly allowance — about 28
> pushes — and branch protection is unavailable there at all, so the gate cannot
> be required for a merge. Public is not a preference here; it is what makes the
> pipeline affordable and enforceable.

## Run the same gates locally

```bash
./scripts/ci_run_tests.sh fast      # build + unit + analytic; no nuclear data needed
./scripts/ci_run_tests.sh physics   # needs a real library
./scripts/ci_run_tests.sh all
```

```bash
cargo fmt --all -- --check
cargo clippy --release --features geometry_3d --all-targets -- -D warnings
cargo clippy --release -p srtc-rs --lib --bins -- -D warnings      # the 1D-only build
cargo clippy --release -p geometry --all-targets --features mesh_hdf5 -- -D warnings
cargo clippy --release -p srtc-data --all-targets -- -D warnings
cargo clippy --release -p viewer-server --all-targets -- -D warnings
```

The authoritative list of physics targets is the `tests` array in
`scripts/ci_run_tests.sh`, where each entry carries a comment saying what it
guards and, for several of them, the specific regression it was written after.

## The Python package

`python/` (the `srtc` scripting package, [docs/python](python/README.md)) is
tested in two places:

- **Python package (unit)** — no engine. Deck writing, spectrum and result
  parsing, response folding, and a check that `docs/python/reference.md`
  matches the docstrings (`python/tools/make_reference.py --check`).
  `test_api.py` calls every run function with a stand-in engine and checks the
  input files and command it makes, and fails when a public function or method
  is used by no test. `test_errors.py` checks that every error the package
  raises has a code from `srtc.CODES`, and that the accepted `config=` settings
  are those of `src/mc3d/config.rs`: a new setting must be added to
  `python/src/srtc/_check.py`.
- The two **Physics (Python, …)** jobs — with the release binary and the CI
  library: every run function, each script under `examples/python/`, and
  checks that a scripted run reproduces the engine's own report.
  `SRTC_REQUIRE_ENGINE=1` makes a missing engine a failure rather than a skip.

Locally:

```bash
pip install -e "./python[test]"
python -m pytest python/tests                    # engine tests run if target/release/srtc exists
python -m pytest python/tests -m "not engine"    # unit tests only
```

## Three things that make the gate mean something

These matter more than the number of tests.

### 1. A skipped physics test is a failure in CI

Most physics tests check for their HDF5 library and return early when it is
absent, so the suite stays runnable on a fresh clone. In a gate that is a hazard:
a test that skips still reports `ok`, so a job whose data step silently did
nothing goes green having asserted nothing.

`SRTC_REQUIRE_DATA=1` turns every such skip into a panic. CI sets it for the
physics tier. The mechanism is `src/testsupport.rs`, and it has its own unit
tests — the gate's own machinery is tested, because a broken "fail on skip" would
be invisible.

The same rule covers a missing binary. `step_csg_chord_equivalence` needs
`srtc-cad`, which the physics jobs do not build, and it reported `ok` there
without running (issue #166). It now runs in `./scripts/ci_run_tests.sh cad`,
which builds the binary and fails without it; `SRTC_REQUIRE_CAD=1` does the same
for `python/tests/test_cad.py`.

The physics tier runs every target even after one fails, and names all the
failures at the end.

Locally, leave it unset and keep the skips. Just remember that a skipped test did
not check your change.

### 2. A library built from seed tables is refused

`cargo build` populates `data/processed/` from the CSVs in `data/xs_sample/`,
which are an engineering fixture rather than physics. `srtc-data` records what
produced each library in `pointwise_provider.toml`, and both
`scripts/ci_run_tests.sh` and the CI physics job **hard-fail** on a library that
reports `xs_sample_seed`. Otherwise the reference bands would be measuring
fixtures, and the tier would pass on them.

The CI job also fetches the evaluated subset itself rather than ever building the
seed library: `SRTC_SKIP_DATA_BUILD=1` is set workspace-wide.

### 3. The external data fetch is cached hard

The physics tier downloads evaluated data from the IAEA Nuclear Data Services
mirror — an external dependency *inside the gate*. When it is slow or down, CI
goes red for a reason unrelated to the change under test, and the first instinct
is to stop trusting the gate.

Both the raw ENDF subset and the built libraries are cached. The key hashes
`srtc-data/src/**`, `data/manifests/**`, `data/compendium/**`,
`data/reference/isotopes.csv`, and the fetch script — so a cross-section code change
invalidates the cache and forces a rebuild, while an unrelated change does not.

Gap: the committed databases `data/reference/{stopping,hadron_he,ion_frag}` also
change what a library contains (they are in the data digest, `scripts/data_version.sh`),
but are **not yet in this cache key** (`.github/workflows/ci.yml`). An edit to them
alone restores a stale cached library; `ci_run_tests.sh`'s own staleness check
(`XS_SOURCE_PATHS`) does include them and rebuilds.

## Measurements, not just pass/fail

The reference tests measure a ratio and then assert a band around it. Both the PR
and nightly physics jobs upload everything written under `tests/comparisons/` as
a build artifact, so a run's actual agreement with Geant4 / PHITS / OLTARIS /
Shield2Dose is recoverable after the fact rather than collapsed into a green tick.

The published figures live in [`VALIDATION.md`](VALIDATION.md).

## Validation ledger

`tests/validation/ledger.json` holds, for each reference suite, the SRTC ÷
reference ratios of its last passing run and a digest of everything that run
depended on. `scripts/validation_ledger.py` is the only thing that writes it.

```bash
./scripts/validation_ledger.py status   # current / stale, and which input moved
./scripts/validation_ledger.py run      # rerun the stale suites, record on pass
./scripts/validation_ledger.py run --all
./scripts/validation_ledger.py run --all --no-skips   # the full check: a skipped test fails its suite
./scripts/validation_ledger.py table    # every recorded comparison, as Markdown
./scripts/validation_ledger.py check    # exit 1 if anything is stale (CI)
```

**Budget: 15 minutes for a full `run`** on the 96-core validation box, so a
complete rerun fits before every merge. `run` builds every test binary in one
cargo call, then runs the suites `--jobs` at a time (default 4, longest first),
splitting `RAYON_NUM_THREADS` (default: every core) between them, with the
library cache on (`SRTC_LIBRARY_CACHE=1`, one library load per test binary
instead of one per test). The run is CPU-bound, so its wall time is roughly the
summed suite time × threads ÷ cores: a new suite has to pay for its own minutes.
It prints the wall time at the end; keep it under the budget.

The suites come in three layers (`tests/validation/suites.toml`):

| Layer | What it checks | Cost |
|---|---|---|
| Structural | libraries load and rebuild reproducibly; weight, particle and energy conservation; rustino (zero-σ) closed forms; forward ↔ adjoint consistency; raytrace path integration vs closed-form geometry; committed inputs | seconds each |
| Production | thin-target secondary-species yields (`species_production`): the transport against its own library, 1D against 3D, and per-species fluence against Geant4. Localizes a nuclear-data or processing fault to one reaction | ~1 min |
| Integral | dose against Geant4, PHITS, OLTARIS and Shield2Dose, pinned; a few deep sentinels (Al to 300 mm, Fe 50 mm neutrons) rather than every deep row | the rest |

Deep-penetration rows are the most expensive and the least specific: they
integrate every fault along the path into one number. They were trimmed on
2026-12-04 (their last measured values are kept in the test comments); a fault
that only shows at depth should get a thin-target or structural test that
pinpoints it.

A suite's digest covers three things:

| Component | What is hashed |
|---|---|
| engine | the main crate (`src/`), the geometry crate, `Cargo.lock`, `rust-toolchain.toml`, the manifests |
| data | the cross-section source digest, `scripts/data_version.sh` |
| suite | the suite's test file, plus every tracked file it names in a string literal (reference curves, spectra) and any `inputs` listed in `tests/validation/suites.toml` |

Only **tracked** files are hashed, by working-tree content, so scratch output
cannot change a digest and an uncommitted edit does.

**What it is for.** Deciding what to skip. A docs, viewer, web or CAD change
leaves every digest alone and nothing reruns; a change to `src/` makes every
suite stale. The workflow is then: rerun on a machine with the cores and the
libraries, commit the ledger with the change, and the diff shows which numbers
moved. The hosted `ledger` job fails when that was not done — it costs seconds
and needs no build.

**What it is not.** Evidence that a result is right. Five limits:

- **One engine digest, not one per engine.** The 1D and 3D stacks import each
  other (`mc3d` uses `transport`, `io` uses `mc3d`), so a narrower scope could
  mark a changed result current. The per-engine digests are recorded beside
  each entry and `status` names the one that moved, but any of them moving
  invalidates everything.
- **The library on disk is not hashed** — `data/processed` is untracked. The
  ledger records the cross-section *source* digest; whether the library a run
  read was built from those sources is `srtc data status`'s question.
- **One seed.** Each suite runs at its default seed and statistics. A band that
  only holds on that seed passes here; a multi-seed run is still what finds it
  (the W 2 mm adjoint point read 0.7× to 18× across seeds before 2026-11-24).
- **Numbers are per machine.** `reproducibility` gates that a result does not
  depend on the job count, with one `#[ignore]`d sequential-vs-parallel
  difference, so a rerun elsewhere is expected to agree but the ledger does not
  assert it. Each entry records the core count it was measured on.

- **A test that skips still passes.** A test whose input is not on the machine
  (a gitignored CAD import, the full four-library ENDF store) prints
  `skip: <reason>` and returns, and the suite is recorded as passing.
  `scania_truck_all_parts` was recorded that way, with no comparison at all,
  from 2026-12-03 to 2026-12-15, while its ratios drifted out of band. The
  ledger now keeps each suite's skip reasons (`skipped` in its entry), `status`
  and `table` print them, and `status` ends with the list of suites that are
  current but partly unchecked. `run --no-skips` is the on-demand full check:
  a suite that skips anything is reported as failed and its entry is left
  alone. Use it by name after supplying the missing input, and before a
  release. The hosted `check` does not fail on a recorded skip, because the
  inputs involved cannot be redistributed.

`run` refuses to record while any run-altering `SRTC_*` variable is set, since
such a run would be stored under a digest that does not describe it.

To put a suite's ratios in the ledger, call
`srtc_rs::testsupport::record_comparison` (or `record_ratio`) beside its band
assertion. A suite without those calls is still tracked — digest, pass count,
duration — it just has no numbers in `table`.

## Toolchain

`rust-toolchain.toml` pins the version. Clippy's lint set changes between stable
releases, so without a pin the lint gate can turn red on a day nobody touched the
code. Bump it deliberately, in its own commit, fixing any new lints alongside.

Lint policy lives in `[workspace.lints.clippy]` in the root `Cargo.toml`. The
allow-list is short, and each entry documents why that lint's advice is wrong for
this code rather than merely inconvenient.

## Local reproduction of the physics tier from scratch

```bash
./scripts/fetch_physics_data.sh                  # evaluated subset + both layers
./scripts/ci_run_tests.sh physics
```

System packages on Debian/Ubuntu:

```bash
sudo apt-get install build-essential pkg-config libssl-dev libhdf5-dev ca-certificates wget
```

## Still out of CI (manual)

Long-running CLI comparisons that need an external code or a very large dataset:

- `compare-phits`, `compare-oltaris` full sweeps, `compare-shield2dose`
- full sphere-exit spectrum sweeps
- PHITS and Geant4 reference regeneration (`SRTC_PHITS_BIN`, a Geant4 install)

Reproduction commands are in [`VALIDATION_REFERENCE.md`](VALIDATION_REFERENCE.md).
