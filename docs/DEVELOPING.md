# Developing SRTC

This page sets up a machine to **change** SRTC: the source build, the full physics
library with neutron transport, the test tiers, the validation ledger, and the rules
for getting a change merged. To just **use** SRTC, run the one-line installer in the
[README](../README.md#install) instead. It downloads a prebuilt library and needs none
of this.

Works on Linux (x86_64, aarch64) and macOS (Apple Silicon, Intel). Budget about
30 GB of free disk: 11 GB for the JENDL-5 downloads (you can delete them once they
are unpacked), 2 GB for the unpacked evaluations, 5–15 GB for the build tree, and
under 1 GB for the standard library.

## 1. Tools

| Tool | Linux (Debian/Ubuntu) | macOS |
|---|---|---|
| C toolchain, pkg-config, OpenSSL, HDF5 | `sudo apt-get install build-essential pkg-config libssl-dev libhdf5-dev` | `xcode-select --install`, then `brew install hdf5 pkg-config` |
| Rust (the version in `rust-toolchain.toml`) | `curl https://sh.rustup.rs -sSf \| sh` | same |
| git, curl, python3 | usually installed | come with the Xcode tools |
| GitHub CLI `gh` (pull requests; publishing a library) | `sudo apt-get install gh` | `brew install gh` |
| Node.js 22 (only for the web GUI) | `./scripts/bootstrap.sh --viewer` fetches it | `brew install node` |

On macOS, also put `export HDF5_DIR="$(brew --prefix hdf5)"` in `~/.zprofile`. The
`hdf5` crate needs it, and a missing `HDF5_DIR` is the usual first build failure on a
Mac. `./scripts/bootstrap.sh --deps-only` installs everything in this table except
`gh` and does nothing else, on either OS (Fedora, Arch and Raspberry Pi OS too).

## 2. Clone and build

Fork [opensrtc/srtc](https://github.com/opensrtc/srtc) on GitHub if you are not a
maintainer, then:

```bash
git clone https://github.com/<you>/srtc.git && cd srtc
SRTC_SKIP_DATA_BUILD=1 cargo build --release --features geometry_3d
```

`geometry_3d` adds the 3D engine and every `compare-*` harness, so build with it.
`SRTC_SKIP_DATA_BUILD=1` skips the seed-table step, which is useless until the next
section gives you a real library. `crates/srtc-cad` (STEP import, static
OpenCASCADE, about 15 minutes the first time) builds only on
`cargo build -p srtc-cad --release`.

## 3. Download the nuclear data

A developer needs the **full library**, with neutron transport. That is what the
reference-curve suite and the validation ledger run on. Building it needs the raw
JENDL-5 evaluations, and JAEA's server refuses scripted downloads, so you download
them in a browser.

[DOWNLOADING_NUCLEAR_DATA.md](DOWNLOADING_NUCLEAR_DATA.md) lists the files, with direct
links, sizes and macOS/Linux notes. Download **both list A (4 files) and list B
(7 files)**, all 11, into `~/Downloads`. They total about 11 GB, of which
`jendl5-n.tar.gz` alone is 4.4 GB. Leave them as they are; the next step checks each one's SHA-256
against `data/evaluations.json`. The ENDF/B-VIII.1 and TENDL-2025 files that fill
JENDL-5's gaps download by themselves.

## 4. Build the full library

```bash
./scripts/fetch_physics_data.sh --neutrons
```

This unpacks the downloads into `data/reference/endf` (each file only once, and
only the parts SRTC reads), then builds both layers of the 79 standard materials into
`data/processed/jendl-5`:
- **pointwise**: `hadronic.h5`, `em_*.h5` and `materials.h5`, read by the 1D engine;
- **multigroup**: `multigroup_coupled.h5`, read by the 3D engine.

It takes about 20 minutes on a 32-core workstation and longer on a laptop. Parallel
jobs are capped by memory, so a small machine is slow but does not run out of RAM.

Useful afterwards:

```bash
./scripts/fetch_physics_data.sh --check          # what is built, and is it current
./target/release/srtc data status --data-dir data/processed/jendl-5   # the stamp, as JSON
./target/release/srtc data add-material --materials "<name>"          # one more material
./scripts/refresh_physics_data.sh --no-deploy    # rebuild whatever layer is stale
```

**Staleness.** A library is stamped with a digest of the cross-section sources:
`srtc-data/src`, `data/manifests`, `data/compendium`, `data/evaluations.json` and
`data/reference/{isotopes.csv,stopping,hadron_he,ion_frag}`
(`scripts/data_version.sh`). Any edit under those paths, even one that changes no
physics, makes every built library stale. `srtc run` and `srtc mc3d` then refuse it
until you rebuild with `refresh_physics_data.sh`. Avoid touching that tree for
conveniences.

## 5. Tests

```bash
./scripts/ci_run_tests.sh fast      # build + unit + analytic tests; no nuclear data (minutes)
./scripts/ci_run_tests.sh physics   # the reference-curve regressions on your library (~1 hour)
cargo fmt --all
cargo clippy --release --features geometry_3d --all-targets -- -D warnings
cargo clippy --release -p srtc-rs --lib --bins -- -D warnings   # the 1D-only build
```

Run `fast` and the lint before every push. Run `physics` before pushing anything
that touches transport, cross sections or tallies. `SRTC_REQUIRE_DATA=1` turns
every "skip: library unavailable" into a failure. CI sets it, and you should too
when you want to be sure a test really ran. One target on its own:

```bash
cargo test --release --features geometry_3d --test reference_dose_depth
```

**Your library vs CI's.** Hosted CI runs the physics tier on the *published*
charged-particle library (the one users download), with no raw evaluations on disk.
`ci_run_tests.sh` sees that, skips by name the 18 tests that need neutron transport
and the 4 that read the raw evaluations, and lists them at the end of the run. On
your full library, with the raw store, nothing is skipped. That is why the full tier
is yours to run, and why the ledger (next) records it.

[TEST_AUDIT.md](TEST_AUDIT.md) says what each integration test actually exercises,
[REFERENCE_CURVES.md](REFERENCE_CURVES.md) how a band is pinned, and [CI.md](CI.md)
what each hosted job runs.

## 6. The validation ledger

`tests/validation/ledger.json` records every reference suite's measured
SRTC/reference ratios under a digest of the inputs that can change them: the
engine sources, the cross-section sources, and the suite's own test and reference
files. After **any** change under `src/`, `crates/geometry/`, the cross-section
sources or a reference file:

```bash
./scripts/validation_ledger.py status   # which suites are stale, and why
./scripts/validation_ledger.py run      # rerun the stale ones on your full library; record on pass
./scripts/validation_ledger.py table    # every recorded comparison
git add tests/validation/ledger.json    # commit it with the change
```

A suite's limits are measured over seeds and kept beside the ledger
([TEST_AUDIT.md](TEST_AUDIT.md), "Limits measured over seeds"). A change that moves a
comparison on purpose needs them measured again: `./scripts/seed_bands.py run <suite>`.

The hosted check `Validation ledger is current` fails a pull request whose ledger
is stale, so this step is not optional. The ledger diff in the pull request shows
reviewers which numbers moved. Run it on the **full** library: the neutron suites
fail on a charged-particle one.

## 7. Changing the cross-section sources

Any change under the paths in §4 gives the code a new library version, and no
published library matches that version. Until one is published:
- the default install from that commit would have nothing to download (it falls
  back to building, which needs the browser downloads);
- the hosted `Physics validation` and `Clean install` JENDL-5 checks fail at
  "Download the published physics library".

That is deliberate: it stops a data change merging before users can install it. The
order of steps:

1. Make the change, rebuild your full library (`refresh_physics_data.sh --no-deploy`),
   run the physics tier and the ledger, and open the pull request.
2. **Maintainer:** build the charged-particle standard library at that commit and
   publish it:
   ```bash
   ./scripts/fetch_physics_data.sh --charged-only --out /some/dir/jendl-5
   ./scripts/publish_physics_data.sh --dir /some/dir/jendl-5
   ```
   That creates the GitHub release `data-jendl-5-<version>` on opensrtc/srtc, checks
   that an anonymous download hashes right, and refuses a stale library or one with
   neutrons. It also writes `data/published_library.json`, the content digests every
   install is compared with: **commit that file to the pull request**. Then re-run the
   failed checks.

Libraries are keyed by version, not by branch, so the same release serves the pull
request, `main` after the merge, and every later commit until the sources change
again.

## 8. Getting a change merged

- **Branch and pull request, always.** Never push to `main` and never force-push it.
- **Before you push:** the fast tier and the lint pass, and so does the physics tier
  if the change touches physics. A change to `src/`, `crates/`, the data sources or a
  reference file also needs `tests/validation/ledger.json` re-recorded and committed.
- **A change to transport physics needs a reference-curve band, or a written
  reason why none applies** ([CONTRIBUTING.md](../CONTRIBUTING.md#the-one-rule)).
- The maintainer reviews every pull request (`.github/CODEOWNERS`) and is the only
  one who merges.
- Stage files by name (`git add path/to/file`), not with `git add -A`.
  `tests/comparisons/` fills with scratch output that is untracked but not ignored.

## Where to read next

- [CONTRIBUTING.md](../CONTRIBUTING.md): the one rule, and things worth knowing
  before you start.
- [CLAUDE_GETTING_STARTED.md](CLAUDE_GETTING_STARTED.md): the cross-section
  architecture, regression commands and open issues, in reading order.
- [user-manual.md §8](user-manual.md#8-physics-data): the physics data, its layers
  and its stamp.
- [VALIDATION.md](VALIDATION.md): the measured agreement with OLTARIS, Geant4, PHITS
  and Shield2Dose.
