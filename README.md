# SRTC — Space Radiation Transport Code

Monte Carlo radiation transport for spacecraft shielding analysis, in Rust.

Give it a spacecraft — a layer stack, a CSG model, or imported STEP CAD — and a
space radiation environment (AE9/AP9 trapped particles, GCR heavy ions, a plasma
spectrum, your own CSV), and it reports dose, particle spectra, displacement
damage and internal charging where you ask for them, with the agreement against
established codes stated up front.

**[What SRTC reproduces, and what it gets wrong →](docs/VALIDATION.md)**
Every figure there is measured against a reference curve committed to this
repository, with a regression test holding a band around it on every commit.
The known gaps are listed in the same place, pinned at their current values. Read
it before you quote a number.

---

## Three transport solvers

The same geometry and the same environment, solved three ways. They are not
interchangeable, and which one to use is a physics decision:

| Solver | Good for | How |
|---|---|---|
| **1D forward MC** | dose vs depth, layer stacks, shallow electrons, transmitted spectra | continuous-energy CSDA plus sampled nuclear reactions, over areal depth in g/cm² |
| **3D forward MC** | a real geometry with volumetric detectors, mesh tallies | multigroup MC on CSG geometry; MCNP F4/F6 analogues plus a Cartesian `fmesh` written as VTK |
| **3D adjoint MC** | a small part buried deep in a large spacecraft | reverse transport on the transposed operator — cheaper than a forward pass exactly when the part is small and the shield is thick |

**Surface coupling** composes the last two: pick the volume to score in, and its
own boundary becomes the coupling surface. Adjoint particles leave it for the
world sphere, get folded against the environment, and the resulting boundary flux
is transported forward back through the same volume. Results are absolute, in the
environment's own units.

Geometry comes from MCNP-subset CSG decks, or from **STEP CAD import** (a static
OpenCASCADE build converts parts to mesh solids that track identically to CSG).

There is also a **browser workflow GUI** — build geometry, plot environments,
place detectors, launch runs, inspect tracks and LET spectra.

## Install

### With Docker only — the web GUI in one command

If you have Docker (Docker Desktop on macOS), you need nothing else:

```bash
git clone https://github.com/opensrtc/srtc.git && cd srtc
./scripts/start.sh          # → http://localhost:8080
```

It downloads the prebuilt physics library, builds and starts the stack, and asks for
the first account's email and password. `./scripts/start.sh --stop` stops it (your
runs and accounts are kept). Plain `docker compose up` does not work on its own: it
needs the database password and physics data that the script sets up.

### From scratch — copy, paste, done

On **Linux** (Debian/Ubuntu, Fedora/RHEL, Arch, Raspberry Pi OS 64-bit) or **macOS**
(Apple Silicon or Intel), paste this into a terminal. It installs every dependency
(system packages, Homebrew on a Mac, the Rust toolchain, Node for the GUI), builds
SRTC, builds a real JENDL-5 physics library and the browser GUI, then runs a short
transport to prove it works:

```bash
# 1. git — on macOS this opens Apple's command-line-tools dialog: finish it, then paste again
if [ "$(uname -s)" = Darwin ] && ! xcode-select -p >/dev/null 2>&1; then
  xcode-select --install; echo ">>> Finish the Apple install dialog, then paste this block again."
elif ! command -v git >/dev/null 2>&1; then
  if command -v apt-get >/dev/null; then sudo apt-get update && sudo apt-get install -y git
  elif command -v dnf >/dev/null; then sudo dnf install -y git
  elif command -v pacman >/dev/null; then sudo pacman -Sy --noconfirm git; fi
fi
# 2. the code (skipped if already cloned), 3. packages + Rust + build + physics library
#    + web GUI (15–30 min), 4. prove it: 1D dose behind 1 g/cm² Al, expect ~0.076 rad/day
{ [ -d srtc ] || git clone https://github.com/opensrtc/srtc.git; } && cd srtc \
  && ./scripts/bootstrap.sh --viewer \
  && export PATH="$HOME/.cargo/bin:$PATH" \
  && ./target/release/srtc run examples/fwd_transport/oltaris_al_si.toml \
       --depth-g-cm2 1.0 --histories 20000 --seed 1
```

Then start the GUI with
`./target/release/srtc-viewer --web-dir web/dist --data-dir data/processed/jendl-5` and
open http://localhost:8080. Drop `--viewer` from step 3 if you only want the command-line
solvers. On macOS, export `HDF5_DIR="$(brew --prefix hdf5)"` in any shell where you run
`cargo build` yourself later; the bootstrap prints this reminder.

**On a Mac, one line does all of the above** and also saves the Homebrew HDF5 setting
to `~/.zprofile`, so a later `cargo build` in a new terminal just works:

```bash
curl -fsSL https://raw.githubusercontent.com/opensrtc/srtc/main/scripts/install_mac.sh | bash
```

It clones into `~/srtc` (`--dir` to change it; run it from inside a checkout to use that
one instead), and takes `--viewer` for the GUI and `--test` to run the fast test tier:
`curl -fsSL …/install_mac.sh | bash -s -- --viewer --test`.

`./scripts/fresh_install_test.sh` checks the whole procedure end to end: it clones into an
empty directory, runs the bootstrap, and verifies the library, the 1D and 3D examples and
the GUI (`--viewer`). A weekly CI job (`.github/workflows/fresh-install.yml`) runs it on
clean Ubuntu and macOS machines.

### By hand

Needs a Rust toolchain and HDF5. On Debian/Ubuntu
`sudo apt-get install build-essential pkg-config libssl-dev libhdf5-dev`; on macOS
`brew install hdf5 pkg-config` and `export HDF5_DIR="$(brew --prefix hdf5)"`.

```bash
git clone https://github.com/opensrtc/srtc.git && cd srtc
cargo build --release --features geometry_3d
```

### Then get real physics data — not optional (the bootstrap above does it for you)

```bash
./scripts/fetch_physics_data.sh
```

A plain `cargo build` has no physics library to give you: every material's data
comes from evaluated nuclear-data files, which a fresh clone does not have, so the
build prints a warning that `data/processed/` was not built and produces the binary
anyway. (Where some evaluated data is present it fills `data/processed/` from the CSV
**seed tables** in `data/xs_sample/` — an engineering fixture, **not physics**; `srtc`
prints an unmissable banner before transporting on one.)

The script downloads a small evaluated **JENDL-5** subset from the IAEA Nuclear
Data Services (a few MB, about a minute) and builds both layers of a real
library. **Since late 2026 the IAEA server answers scripted downloads with a
browser challenge**, so this can fail; the bootstrap therefore installs the
prebuilt library published for your exact code version instead
(`./scripts/refresh_physics_data.sh --download`, a ~60 MB GitHub release asset,
checksum- and version-verified) and only falls back to this script.

**The nuclear data is JENDL-5** (JAEA). Every SRTC physics library is built from it —
with ENDF/B-VIII.1 filling only evaluations JENDL-5 lacks (in the published library:
proton reactions on trace boron) — and JAEA asks that you cite it in anything you
publish: O. Iwamoto et al., "Japanese evaluated nuclear data library version 5:
JENDL-5", *J. Nucl. Sci. Technol.* 60(1), 1–60 (2023),
doi:[10.1080/00223131.2022.2141903](https://doi.org/10.1080/00223131.2022.2141903).
Details, the sublibraries used and every departure from JENDL-5:
[THIRD_PARTY.md](THIRD_PARTY.md#the-evaluated-library-srtc-uses-jendl-5).

Three Geant4-generated databases are committed and need no download:
stopping powers for every material (`data/reference/stopping`), proton and
neutron reactions above JENDL-5's 200 MeV ceiling (`data/reference/hadron_he`),
and ion reaction cross sections and fragments (`data/reference/ion_frag`). See
[user manual §8](docs/user-manual.md#8-physics-data). After pulling a change to
any cross-section source, `scripts/refresh_physics_data.sh --no-deploy` rebuilds
the stale library (without `--no-deploy` it also reloads the Docker stack's data
volume). On a host without the raw ENDF/JENDL store, `--download` fetches the
published library for the binary's version from the repository's GitHub releases
instead (`gh` must be authenticated); `scripts/publish_physics_data.sh` publishes one.

```bash
./scripts/fetch_physics_data.sh --check                      # what is built
./scripts/fetch_physics_data.sh --materials Al,Si,Iron,Tungsten
```

## Quick start

Dose behind 1 g/cm² of aluminium for a trapped-proton environment:

```bash
./target/release/srtc run examples/fwd_transport/oltaris_al_si.toml \
    --depth-g-cm2 1.0 --histories 100000 --seed 1
```

The same case as a NOVICE-style text deck — `MATERIAL`, `SPECTRUM`, `LAYER`,
`SHIELD`, `DETECTOR`, `PHYSICS`, `TRANSPORT` cards, with inline or file spectra:

```bash
./target/release/srtc run examples/fwd_transport/oltaris_al_si.deck \
    --depth-g-cm2 1.0 --histories 100000 --seed 1
```

A 3D adjoint run on a CSG model, and a dose-depth curve that also folds GCR heavy
ions into the same curve file:

```bash
./target/release/srtc mc3d --config examples/mc3d_adjoint/mc3d_demo.toml
./target/release/srtc dose-depth-curve --help
```

The browser GUI, on `http://localhost:8081`:

```bash
cd web && npm install && npm run build && cd ..
scripts/restart_viewer.sh
```

Full command reference, deck syntax, output columns and worked workflows:
**[docs/user-manual.md](docs/user-manual.md)**. For a shared multi-user
deployment on a LAN, see [docs/DEPLOY_DOCKER.md](docs/DEPLOY_DOCKER.md) and
[docs/AUTH_AND_USERS.md](docs/AUTH_AND_USERS.md).

## Tests

```bash
./scripts/ci_run_tests.sh fast      # build + unit + analytic; no nuclear data needed
./scripts/ci_run_tests.sh physics   # the reference-curve regressions
./scripts/ci_run_tests.sh all
```

The physics tier is the one that matters: it runs SRTC against committed Geant4,
PHITS, OLTARIS and Shield2Dose reference curves and asserts a band around each
measured ratio. The same tiers run in GitHub Actions on every push and pull
request — see [docs/CI.md](docs/CI.md).

## Documentation

| | |
|---|---|
| **[Validation status](docs/VALIDATION.md)** | **start here** — measured agreement, known limitations, what is not validated |
| [User manual](docs/user-manual.md) | build, run, deck syntax, workflows, outputs, troubleshooting |
| [Web viewer guide](docs/VIEWER_GUIDE.md) | every GUI feature, in detail |
| [Architecture and program flow](docs/architecture-and-flow.md) | module map, transport algorithm |
| [Physics and data references](docs/physics-references.md) | stopping power, reactions, models, data pipeline |
| [Input, output, and CLI](docs/input-and-output.md) | TOML/deck field reference, spectrum formats, output columns |
| [Scripting from Python](docs/python/README.md) | automate geometry, detectors, runs and post-processing with the `srtc` package |
| [3D Monte Carlo transport](docs/mc3d-3d-transport.md) | the `geometry_3d` solvers |
| [Adjoint multigroup transport](docs/adjoint-multigroup.md) | why adjoint, the transfer matrix and its transpose, dose normalization |
| [Reference curves](docs/REFERENCE_CURVES.md) | provenance and band rationale, per curve |
| [Contributing](CONTRIBUTING.md) | the one rule: a physics change needs a reference band |
| [Full index](docs/README.md) | everything else |

## Contributing

Bug reports, reference data and physics fixes are all welcome.
[CONTRIBUTING.md](CONTRIBUTING.md) has the build and the local gate; the rule
worth knowing before you start is that **a change to transport physics needs a
reference-curve band, or a documented reason why none applies.** That is the only
thing keeping this code trustworthy, and it applies to us too.

If you find a result that disagrees with a code you trust, please open an issue
with the deck — a disagreement we do not know about is worth more than one we do.

## Licence

MIT — see [LICENSE](LICENSE).

Parts of this repository are **not** MIT: `geant4/sphere_dose_adjoint/` is derived
from Geant4's `exampleRMC01` and stays under the Geant4 Software License, and
`crates/srtc-cad` statically links OpenCASCADE (LGPL-2.1 with exception) when
built. Nuclear and atomic data has its own provenance and citation expectations,
and the reference curves committed here are our own runs of Geant4, PHITS,
OLTARIS and Shield2Dose. All of it is recorded in
**[THIRD_PARTY.md](THIRD_PARTY.md)** — read it before redistributing anything or
publishing results.
