# Contributing to SRTC

Thanks for considering it. Bug reports, reference data and physics fixes are all
welcome, and a result that disagrees with a code you trust is the most useful
thing you can bring us.

## The one rule

**A change to transport physics needs a reference-curve band, or a documented
reason why none applies.**

This is the whole reason the code can be trusted, and it applies to the
maintainers too. A physics change that moves a number without a test holding that
number is how a code quietly stops being right — the repository has the scars to
prove it (see the comment blocks in `scripts/ci_run_tests.sh`, each of which
records a specific instance).

Concretely, for a change that touches transport, cross sections, or tallies:

- If a committed reference curve covers it, assert a **band** around the measured
  ratio. [`docs/REFERENCE_CURVES.md`](docs/REFERENCE_CURVES.md) shows the pattern
  and documents every existing one.
- If you are making a known gap smaller, **re-measure and tighten the pin**, and
  if the `#[ignore]`d target test now passes, un-ignore it.
- If no reference exists, assert an **invariant** instead: monotonic falloff,
  ordering by Z/A, exact additivity of a mixture, reciprocity between forward and
  adjoint. `tests/dose_depth_materials.rs` does this for polyethylene and copper.
- If none of that is possible, say so in the PR and explain what *would* test it.

Pinning a known-bad value is not a failure, and it is much better than leaving it
untested. The pattern is a pinned band at today's measurement (so it cannot get
worse) plus an `#[ignore]`d tight target (so it turns green when fixed).

## Build

```bash
sudo apt-get install build-essential pkg-config libssl-dev libhdf5-dev   # Debian/Ubuntu
cargo build --release --features geometry_3d
./scripts/fetch_physics_data.sh     # real nuclear data; see below
```

**The seed tables are not physics.** `cargo build` fills `data/processed/` from
the CSVs in `data/xs_sample/` so the build pipeline has something to run on.
Anything you measure against that is meaningless, and `srtc` prints a banner
saying so. Run `fetch_physics_data.sh` before measuring anything.

The toolchain is pinned in `rust-toolchain.toml`. `crates/srtc-cad` builds a
static OpenCASCADE on first compile (~15 min) and nothing depends on it, so a
plain `cargo build` never touches it.

## Run the gate before you push

```bash
./scripts/ci_run_tests.sh fast      # build + unit + analytic; no nuclear data
./scripts/ci_run_tests.sh physics   # the reference-curve regressions
./scripts/ci_run_tests.sh all
```

Plus the lint gate, which CI enforces with `-D warnings`:

```bash
cargo fmt --all
cargo clippy --release --features geometry_3d --all-targets -- -D warnings
cargo clippy --release -p srtc-rs --lib --bins -- -D warnings   # the 1D-only build
```

`SRTC_REQUIRE_DATA=1` turns every "skip: library unavailable" into a failure.
CI sets it, because a green run that silently asserted nothing is worse than a red
one. If a test skips for you locally, that is fine — but it means that test did
not check your change.

The workspace sets no `RUST_TEST_THREADS`; libtest uses the machine's
parallelism. On a big box, `cargo test --release -- --test-threads=96`.

## A few things worth knowing before you start

- **Editing `srtc-data/src/` invalidates every built physics library.** The
  content digest hashes that tree, so even a change with no physics in it disowns
  a 184 MB library and costs a rebuild. Prefer not to touch it for conveniences.
  `docs/CLAUDE_GETTING_STARTED.md` and the `CLAUDE.md` provenance section explain
  the two independent readings (source version and content digest) and why both
  exist.
- **Three cross-section paths are not interchangeable** — build-time multigroup,
  1D continuous-energy, and 3D multigroup. Comparing a 1D forward dose against a
  3D multigroup dose is comparing different physics fidelity, not validating
  either. `CLAUDE.md` has the map.
- **Detector convention changes a dose ratio by up to 2.5×.** Point vs volume is
  a different measurement. Never quote a ratio without saying which. See
  [`docs/VALIDATION.md`](docs/VALIDATION.md).
- **`tests/comparisons/` is partly untracked scratch and partly committed
  reference data**, and it is not fully gitignored. Stage explicit paths rather
  than `git add -A`.

## Pull requests

Open an issue first for anything large, so we can agree on the approach before
you spend the time.

In the PR, please say:

1. **Which validation gate covers this change** — the test name, or why none
   applies.
2. **What number moved**, if a physics number moved, with the before and after.
3. Whether any pinned band or `#[ignore]`d target needs re-measuring.

### How a change reaches `main`

These rules apply to everyone, maintainers and AI-assisted sessions included:

1. **Every change goes through a branch and a pull request.** Nothing is pushed
   to `main` directly — not docs, not one-line fixes.
2. **The maintainer approves it.** Every pull request needs Jeff Clemens's
   approval ([CODEOWNERS](.github/CODEOWNERS) requests it automatically).
3. **The full validation suite passes before merge.** That means all five CI checks
   — `Lint (fmt + clippy)`, `Build and unit tests`, `Web (typecheck, unit, build)`,
   `Physics validation` and `Validation ledger is current`. The last one is what
   makes it the *full* suite: it fails unless `tests/validation/ledger.json` was
   re-run (`./scripts/validation_ledger.py run`) on exactly the engine, data and
   reference files in the pull request, so a change that touches physics cannot
   merge without every reference suite it affects being re-measured.
4. **Only the maintainer merges**, for now.

Commit messages: say what changed and why it was wrong before. The existing log
is a good guide — it is unusually informative and we would like to keep it that
way.

## Reporting a result you do not believe

This is genuinely valuable. Please include:

- the deck or config, and the exact command;
- what SRTC gave and what you expected, with the reference code and version;
- the detector convention on both sides;
- `./target/release/srtc data status --data-dir <your library>` output, so we know
  which cross sections produced it.

## Contact

For fixes, questions about a result, or anything this guide does not cover:
Jeff Clemens, jeff.t.clemens@gmail.com. Bugs and results you do not believe are
best raised as an issue, so the discussion stays with the code.

## Security

See [SECURITY.md](SECURITY.md). Short version: the web viewer is built for a
trusted LAN or a single workstation, binds `0.0.0.0`, and defaults to no
accounts. Do not expose it to the internet as-is.

## Licence

Contributions are accepted under the MIT licence of this repository. Do not add
code under an incompatible licence without raising it first, and note that
`geant4/sphere_dose_adjoint/` is Geant4-licensed — leave those file headers
intact. See [THIRD_PARTY.md](THIRD_PARTY.md).
