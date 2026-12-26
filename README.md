# SRTC — Space Radiation Transport Code

Monte Carlo radiation transport for spacecraft shielding analysis, in Rust.

Give it a spacecraft — a layer stack, a CSG model, or imported STEP CAD — and a
space radiation environment (AE9/AP9 trapped particles, GCR heavy ions, a plasma
spectrum, your own CSV), and it reports dose, particle spectra, displacement
damage and internal charging where you ask for them.

SRTC is compared with OLTARIS, Geant4, PHITS and Shield2Dose, and the regression
tests fail if any of those comparisons moves outside its band. The measured
agreement is in [docs/VALIDATION.md](docs/VALIDATION.md), and the
[known limitations](#known-limitations) are listed at the end of this page.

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

**Using SRTC?** Run the one-line installer below. It needs no nuclear data from you:
it downloads a prebuilt physics library and finishes with a transport run that must
give a physical dose.

**Need neutron transport, a library built from source, or developing SRTC?** See
[Building the physics library yourself](#building-the-physics-library-yourself) below,
and [docs/DEVELOPING.md](docs/DEVELOPING.md) for the developer setup.

SRTC is two things to install: the **code**, and a **physics library** built from
evaluated nuclear data. The code does not run physics without the library. Pick a row:

| You want | Do this | Physics library you get |
|---|---|---|
| The current code, built on your machine | [One command](#one-command-linux-and-macos) | prebuilt, downloaded: charged particles, 79 standard materials |
| A tagged release, or the GUI with nothing to compile | [A released version](#a-released-version) | the one built for that release |
| Neutron transport, every material, or another evaluated library | the installer with `--neutrons`, `--full` or `--library` ([details](#building-the-physics-library-yourself)) | built on your machine from raw data you download |
| Every step by hand | [Step by step](#step-by-step-by-hand) | your choice: download the prebuilt one or build it |
| The GUI in Docker from a clone | [From source with Docker](#from-source-with-docker--the-web-gui-in-one-command) | prebuilt, downloaded |

Which library is right:

| Library | Transports | Materials | Files you download by hand | Time |
|---|---|---|---|---|
| **Prebuilt** (default) | protons, electrons, photons, light ions | 79 standard | none | one download |
| Charged-particle, built here (`--from-source`) | the same | 79, or `--full` for all 411 | 4 JENDL-5 files | ~20 min (32 cores) |
| **Full** (`--neutrons`) | the same, plus neutrons | 79, or `--full` for all 411 | 11 JENDL-5 files, one of 4.4 GB | longer; `--full` ~80 min |
| ENDF/B-VIII.1 or TENDL-2025 (`--library`) | experimental, not validated | 79 | none, fetched automatically | a build, as above |

`./scripts/fetch_physics_data.sh --check` says which library a checkout has, and
`./target/release/srtc data status --data-dir data/processed/jendl-5` says whether it
matches the code.

### One command (Linux and macOS)

On **Linux** (Debian/Ubuntu, Fedora/RHEL, Arch, Raspberry Pi OS 64-bit; x86_64 or aarch64):

```bash
curl -fsSL https://raw.githubusercontent.com/opensrtc/srtc/main/scripts/install_linux.sh | bash
```

On **macOS** (Apple Silicon or Intel):

```bash
curl -fsSL https://raw.githubusercontent.com/opensrtc/srtc/main/scripts/install_mac.sh | bash
```

Each one installs what is missing — system packages (sudo asks for your password once,
only if any are), Homebrew on a Mac, the Rust toolchain — clones SRTC into `~/srtc`,
builds it, **downloads the prebuilt physics library** for exactly that version of the
code (SHA-256 checked), and finishes with a short transport run. Expect 10–30 minutes,
almost all of it compiling. On a Mac, the first run may stop to let Apple's
command-line-tools dialog finish; run the same line again afterwards. The Mac installer
also saves the Homebrew HDF5 setting to `~/.zprofile`, so a later `cargo build` in a
new terminal just works.

**The prebuilt library is the charged-particle library**: protons, electrons, photons
and light ions on evaluated JENDL-5 data, for the 79 standard materials. Neutrons that
proton reactions produce are *not transported*, so their dose is not counted, and every
run says so. For trapped-belt dose behind typical spacecraft shielding that is a small
omission (0.01% of the dose behind 1 g/cm² of aluminium, 0.3% behind 10, 3.6% behind 50,
for a LEO trapped-proton spectrum). A neutron source on this library is refused, never
run as zero. For neutron environments (albedo neutrons, RTGs), thick or hydrogen-rich
shielding, habitats, and neutron single-event or displacement-damage work, build the
full library: `--neutrons`, below.

Options go after `bash -s --`, e.g.
`curl -fsSL …/install_linux.sh | bash -s -- --viewer`:

| Option | |
|---|---|
| `--viewer` | also build the browser GUI (fetches Node 22 if the system one is too old) |
| `--test` | also run the fast test tier |
| `--dir <path>` | clone somewhere other than `~/srtc` |
| `--ref <branch-or-tag>` | install that branch or tag instead of `main` |
| `--neutrons` | **build** the full library, with neutron transport (below) |
| `--from-source` | **build** the charged-particle library instead of downloading it |
| `--full` | **build** every compendium material (411) instead of the standard 79 |
| `--materials <list>` | **build** just these materials |
| `--library <lib>` | **build** an experimental library: `endf-b-viii.1` / `tendl-2025` (below) |
| `--downloads <dir>` | where your browser saves files, if not `~/Downloads` (for a build) |

Already have a clone? Run `./scripts/install_linux.sh` or `./scripts/install_mac.sh` from
inside it; it installs that checkout instead of cloning. Re-running either is safe, and
`./scripts/install_check.sh` re-checks an install at any time.

**To remove SRTC again**, on Linux or macOS:

```bash
~/srtc/scripts/uninstall.sh --dry-run    # list what would go; change nothing
~/srtc/scripts/uninstall.sh              # list it, ask once, then remove it
```

It removes everything SRTC put on the machine: the checkout (source, binaries, physics
libraries, downloaded nuclear data, results), the installer's private Node.js under
`~/.local/share/srtc`, the build-environment block in `~/.zprofile` on a Mac, the `srtc`
Python package if pip installed it from that checkout, and that checkout's Docker stack
if it has one, with its volumes (jobs, accounts, saved projects). It stops rather than
delete a checkout holding uncommitted or unpushed work, unless given `--force`. System
packages, Homebrew and the Rust toolchain are left in place, because other software may
use them; `--rust` removes Rust too. `--help` lists the options. An install from the
offline Docker bundle is removed with that bundle's own `./install.sh --uninstall`.

Then:

```bash
cd ~/srtc
./target/release/srtc run examples/fwd_transport/oltaris_al_si.toml \
    --depth-g-cm2 1.0 --histories 20000 --seed 1          # ~0.076 rad/day
./target/release/srtc-viewer --web-dir web/dist --data-dir data/processed/jendl-5
                                                          # with --viewer; http://localhost:8080
```

**Materials.** The standard library holds the materials most models use — structural
metals, polymers, ceramics, detector and tissue materials, common gases
(`data/processed/jendl-5/run_materials.txt`). A run that names any other material stops
and says so; nothing is substituted. Add it with
`./target/release/srtc data add-material --materials "<name>"`, a few minutes on a
workstation. The first one asks you to download the 4 charged-particle JENDL-5 files in
your browser ([docs/DOWNLOADING_NUCLEAR_DATA.md](docs/DOWNLOADING_NUCLEAR_DATA.md),
list A), because adding a material builds it from the raw evaluations. See
[user manual §8.7](docs/user-manual.md#87-materials-outside-the-installed-library).

`./scripts/fresh_install_test.sh` checks the whole procedure end to end: it feeds the
installer to bash exactly as `curl | bash` does, into an empty directory, and verifies the
library, the 1D and 3D examples, transport in six materials and the GUI (`--viewer`). CI
runs it on clean Ubuntu and macOS machines for every pull request that touches the
install path, and weekly (`.github/workflows/install.yml`): the default install on both,
plus an ENDF/B-VIII.1 library built from source on Linux.

### A released version

Releases are listed at
[github.com/opensrtc/srtc/releases](https://github.com/opensrtc/srtc/releases). The
entries named `SRTC v…` are code releases; the `Physics library …` and `Raw nuclear
data …` entries are data the installers fetch for you, not something to download by
hand. There are two ways to install a code release.

**Build that release from source.** Give the installer the tag:

```bash
curl -fsSL https://raw.githubusercontent.com/opensrtc/srtc/main/scripts/install_linux.sh \
    | bash -s -- --ref <tag>          # install_mac.sh on a Mac
```

It checks out the tag, builds it, and downloads the prebuilt physics library published
for that tag's cross-section code. Every other option in the table above works with
`--ref`. This needs a release that contains the installers: v0.1.6-beta and earlier
predate them, so for those use the bundle below, or install `main`.

**Run the offline bundle: the GUI, nothing to compile.** Each code release carries
`srtc-<tag>-amd64.tar.gz` (Intel/AMD) and `srtc-<tag>-arm64.tar.gz` (Apple Silicon,
ARM), with `SHA256SUMS.txt`. A bundle holds Docker images with the binaries, the web
GUI **and the physics library**, so it needs Docker and nothing else: no source, no
nuclear data, no network after the download.

```bash
grep "$(uname -m | sed 's/x86_64/amd64/;s/aarch64/arm64/')" SHA256SUMS.txt | shasum -a 256 -c   # checks the one you downloaded
tar xzf srtc-<tag>-<arch>.tar.gz
cd srtc-<tag>-<arch>
./install.sh                                         # → http://localhost:8080
```

`./install.sh --stop`, `--start`, `--status`, `--port N` and `--uninstall` manage it;
`--multi-user` adds accounts for a shared machine. The bundle's library is fixed: to
add a material or neutron transport, install from source instead. See
[docs/DEPLOY_DOCKER.md](docs/DEPLOY_DOCKER.md).

### From source with Docker — the web GUI in one command

If you have Docker (Docker Desktop on macOS):

```bash
git clone https://github.com/opensrtc/srtc.git && cd srtc
./scripts/start.sh          # → http://localhost:8080
```

It needs a physics library on this machine first (`./scripts/bootstrap.sh`, which
downloads the prebuilt one), then builds and starts the stack and asks for the first
account's email and password. `./scripts/start.sh --stop` stops it (your runs and
accounts are kept). Plain `docker compose up` does not work on its own: it needs the
database password and physics data that the script sets up.

### Building the physics library yourself

Build it yourself for **neutron transport**, for **materials beyond the standard set**,
for **another evaluated library**, or when you are **developing** SRTC (a branch that
changes cross-section code has no prebuilt library). The library is built on your
machine from the raw evaluated nuclear data, which you download from its publisher:

```bash
./scripts/fetch_physics_data.sh                          # JENDL-5, standard set, charged particles
./scripts/fetch_physics_data.sh --neutrons               # ... with neutron transport
./scripts/fetch_physics_data.sh --library endf-b-viii.1  # experimental; fully automatic download
./scripts/fetch_physics_data.sh --check                  # what is built
```

(or the installer with `--neutrons`, `--from-source`, `--full`, `--materials` or
`--library`, which runs the same script). About 20 minutes for the standard set on a
32-core workstation, longer on a laptop; `--full` about 80 minutes there.

**One manual step, for JENDL-5.** JAEA's server refuses scripted downloads, so the
script stops and lists the JENDL-5 files to download in your browser (links to JAEA's
own server): 4 for the charged-particle library, 11 for the full one (one of them the
4.4 GB neutron file). Leave them in `~/Downloads` and press Enter; the script checks
each file's SHA-256, unpacks what it needs and carries on.
**[docs/DOWNLOADING_NUCLEAR_DATA.md](docs/DOWNLOADING_NUCLEAR_DATA.md) lists every
file, with links and macOS/Linux notes**, so you can download them before you start.
You can switch kinds later: `./scripts/fetch_physics_data.sh --neutrons` rebuilds the
library with every material it holds.

**Other evaluated libraries (experimental).** `--library endf-b-viii.1` (NNDC, with
TENDL-2025 for the gaps) and `--library tendl-2025` download everything by themselves,
but SRTC is not validated on them yet: it cannot read the R-matrix resonance format
several ENDF/B-VIII.1 neutron files use (silicon, copper, tungsten, Fe-54/57, …), and
ENDF/B proton results sit further from Geant4 than JENDL-5's. Use JENDL-5 for results.

`fetch_physics_data.sh` gets the raw evaluations with `scripts/fetch_evaluations.py`
— from each evaluator's own server, checked against the SHA-256 digests pinned in
`data/evaluations.json`, into `data/reference/endf` — and then builds both library
layers into `data/processed/<library>`. `data/reference/endf/SOURCES.md`, written by
the fetch, records where each file came from and how to cite it.

### Step by step, by hand

What the installers do, for when you want to run each step yourself.

1. **Install the build dependencies**: a Rust toolchain ([rustup.rs](https://rustup.rs))
   and HDF5.

   ```bash
   # Debian / Ubuntu
   sudo apt-get install build-essential pkg-config libssl-dev libhdf5-dev
   # macOS
   brew install hdf5 pkg-config && export HDF5_DIR="$(brew --prefix hdf5)"
   ```

2. **Get the code and build it.**

   ```bash
   git clone https://github.com/opensrtc/srtc.git && cd srtc     # add: git checkout <tag>
   cargo build --release --features geometry_3d
   ```

3. **Get a physics library.** This step is not optional. One of:

   ```bash
   ./scripts/refresh_physics_data.sh --download --no-deploy   # the prebuilt library
   ./scripts/fetch_physics_data.sh                            # build it here (add --neutrons, --full, …)
   ```

4. **Check it.**

   ```bash
   ./scripts/install_check.sh
   ```

**A plain `cargo build` has no physics library to give you.** Stop after step 2 and
`data/processed/` holds only the CSV **seed tables** from `data/xs_sample/` — an
engineering fixture, **not physics**; `srtc` prints an unmissable banner before
transporting on one.

### The nuclear data

**The nuclear data is JENDL-5** (JAEA) by default. A JENDL-5 library is built from it
— with ENDF/B-VIII.1 and TENDL-2025 filling only the 49 proton evaluations JENDL-5
lacks — and JAEA asks that you cite it in anything you publish: O. Iwamoto et al.,
"Japanese evaluated nuclear data library version 5: JENDL-5", *J. Nucl. Sci. Technol.*
60(1), 1–60 (2023),
doi:[10.1080/00223131.2022.2141903](https://doi.org/10.1080/00223131.2022.2141903).
The prebuilt charged-particle library is processed JENDL-5 data, redistributed in good
faith with that attribution (JAEA states a copyright and a citation request but no
licence); SRTC re-hosts no raw evaluated files. Details, the sublibraries used and
every departure from JENDL-5:
[THIRD_PARTY.md](THIRD_PARTY.md#the-evaluated-library-srtc-uses-jendl-5).

Three Geant4-generated databases are committed and need no download:
stopping powers for every material (`data/reference/stopping`), proton and
neutron reactions above JENDL-5's 200 MeV ceiling (`data/reference/hadron_he`),
and ion reaction cross sections and fragments (`data/reference/ion_frag`). See
[user manual §8](docs/user-manual.md#8-physics-data). After pulling a change to
any cross-section source, `./scripts/refresh_physics_data.sh --download --no-deploy`
fetches the matching prebuilt library, and `./scripts/refresh_physics_data.sh
--no-deploy` rebuilds yours from the raw evaluations (without `--no-deploy` either
also reloads the Docker stack's data volume).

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

## Known limitations

Every item here is an open gap, most with a regression test holding it at its
current value. Many are limits on a flux or a spectrum and matter less for dose. Numbers
like (#31) are [issues](https://github.com/opensrtc/srtc/issues). The measurement
history behind each figure is in [docs/VALIDATION.md](docs/VALIDATION.md).

**Electrons and photons**

- **The 3D adjoint depends on the detector's thickness behind heavy metals.** Against Geant4 under trapped electrons it reads 0.85–1.08 behind polyethylene, aluminium, iron and copper and 1.00–1.16 behind tungsten. A thin part there gets a higher dose than a thick one, so set the real thickness. The raytrace and the 1D engine use a kerma response and do not see this: for a thin detector the adjoint reads about 1.5× their dose behind 5 mm of iron and 2–4× behind tungsten. A silicon ball that fills a tungsten cavity reads 1.37 of Geant4.
- **Surface-coupled electron dose behind thick shields** reads low: 0.74 of Geant4 behind 8 mm of aluminium, against 0.96–1.00 to 5 mm. Use a point detector there.
- **Electrons behind thin tungsten read high in the 3D forward engine:** 1.18× Geant4 at 0.5 mm and 1.43× at 1 mm (#101).
- **The 1D electron dose is a point value.** It reads 0.89–1.17 of Geant4's point-detector rows for polyethylene, aluminium, iron, copper and tungsten at 0.2–3 mm, which puts it 1.1–1.9× above a finite silicon ball at the same depth. Behind tungsten, and past the primary electron range in polyethylene, it runs low for a reason not yet found.
- **Raytrace electrons are corrected for scattering along each ray, not transported with it.** Against Geant4 under a trapped-electron spectrum the raytrace reads 0.86–1.28 at 0.2–3 mm of polyethylene, aluminium, iron, copper and tungsten and 1.32 behind 8 mm of aluminium, and 0.88–1.26 when the wall stands off from the detector across a gap, but 0.48–0.53 behind 1–2 mm of tungsten and 1.85–2.00 behind 20–50 mm of polyethylene (#79). The default 1D geometry is still straight-ahead: its electron dose reads 1.4–3× the 1D spherical geometry behind 0.5–5 mm of aluminium. Protons agree within 5%.
- **Bremsstrahlung angles in tungsten are too wide** in the 3D engines: 50 MeV electrons on tungsten give 0.4–0.7× PHITS's photon flux forward and up to 1.8× backward (#45). The same beam on aluminium gives low-energy electrons at 0.2–0.3× and 10–100 MeV forward photons at 0.78× PHITS (#46).
- **Electrons leaving thin geometry** are under-predicted: about 7× below PHITS for a 1 MeV photon source in a 0.1–2 cm aluminium sphere. Dose versus depth in bulk shielding is unaffected.
- **Secondary electrons behind thick shields** are produced, but their accuracy has not been tested against a reference.
- **No fluorescence** photons are produced after photoabsorption (#28).
- **Electrons below about 100 keV under micrometres of shielding** read high: the trapped-electron dose in silicon behind 5–50 µm of aluminium is 1.1–1.4× Geant4 in the 1D engine and 1.1–1.3× in the 3D adjoint. Single-energy tests are worse (30 keV electrons behind 1–2 µm read 1.3–2.1×), and a shield close to the electron's range is not resolved at all. Under the worst-case geostationary plasma spectrum the raytrace electron dose reads 1.1× Geant4 behind 1 µm of aluminium, 1.3× at 10 µm, 2.4× at 100 µm and 4.4× at 200 µm (1.1–1.8× in the 3D adjoint); plasma protons agree within 0.92–1.16 at 0.1–2 µm. Protons agree to 7% over the same 1 µm – 1 mm range.

**Protons and ions**

- **Deep proton dose in the 3D adjoint** reads 1.04 / 1.06 / 1.16 of Geant4 behind 100 / 200 / 300 mm of aluminium, and 1.13 behind 500 mm of polyethylene. The 1D reads 0.96–1.09 in aluminium.
- **Secondary protons in the 3D forward engine** are still too concentrated on the beam axis: 10–100 MeV protons straight ahead of a 1 GeV proton beam read 2.3× PHITS from aluminium and 2.8× from tungsten (#44). 3D protons have no nuclear elastic scattering.
- **Proton stopping in graphite** reads 20–30% below NIST PSTAR at 10–100 keV and 4–12% below at 0.1–1 MeV (#43). Other materials agree to 3%.
- **Trapped-proton dose behind about 200 g/cm² and more** reads below OLTARIS in the 1D engine: 0.74 behind 197 g/cm² of iron and 0.96 behind 193 g/cm² of tungsten. Geant4 reads 0.72 and 0.91 there.
- **Light fragments from galactic cosmic rays** read 0.4–0.7 of OLTARIS behind 20 g/cm² of aluminium (²H 0.68, ³H 0.41, ³He 0.43), and ²⁸Si reads 0.84. The raytrace discards ion reaction products altogether.
- **No ions heavier than helium in the 3D engines;** use the 1D engine for those. The 3D adjoint does not transport light ions either: their dose comes from a 1D curve read at each ray's total areal density as if the shield were aluminium, and the dose of light ions made by protons is left out (about 1% in a 100 MeV proton test).
- **Very thin shields against Shield2Dose.** The 1D proton dose reads about 0.6× Shield2Dose at 0.1 mm of aluminium but 1.00 of OLTARIS at 0.1 g/cm², so this is most likely a difference in detector convention. Shield2Dose itself reads 9–11% above Geant4 for protons.

**Neutrons**

- **Neutrons of 10–200 keV** stream through iron's resonance windows too easily in the 3D engines: 1.4–1.6× PHITS behind 10 cm of iron (#31). For a narrow beam of 100 MeV neutrons, those of 10–50 MeV read 1.2–1.3× there and the beam itself, above 90 MeV, 1.4×. In an isotropic field the same energies read 0.98.
- **Thermal neutrons in hydrogenous materials** (water, polyethylene) are absorbed about 9× too fast (#41), and the thermal group has no upscatter or bound-atom scattering. Fast-neutron dose is unaffected.
- **Neutron dose in a thin layer reads high** in the 3D forward engine: the deuterons, alphas and recoil nuclei a neutron makes are deposited where they are born instead of being transported, so a 0.2 mm silicon layer reads 1.7–2.0× Geant4 for 100 MeV neutrons (#32).
- **Secondary-neutron production is uncertain to a factor of a few.** Against OLTARIS the 1D fast-neutron flux reads 0.76–0.87 in iron to 100 mm, but in tungsten it falls to 0.55 at 10 mm and 0.26 at 100 mm. Against Geant4 the 3D forward engine reads 1.6× behind 30 mm of aluminium.
- **The neutron group just below 20 MeV** reads 9–32% above the pointwise total cross section in every element (#42).
- **Very deep iron in 1D** (beyond about 150 g/cm²) over-produces 1–10 MeV neutrons, 1.8× OLTARIS, because straight-ahead transport keeps every secondary on the axis.
- **Protons above 2 GeV** are outside the 3D tables (a third of a cosmic-ray proton spectrum). Runs warn; the 1D engine carries them.
- **Displacement damage by neutrons** reads 1.2–1.8× Geant4 behind thick shields, whose own nuclear models differ by 20%. Damage by heavy ions is not calculated.

**General**

- **The built-in NIEL curves** have not been validated against SR-NIEL or OMERE.
- **Bone-equivalent plastic (B-110) cannot be used in a 3D run:** its material number is 0, which a geometry deck reads as void.
- **A run's answer can depend on the job count:** the same seed gives the same 3D adjoint answer for any `--jobs` above 1, but `--jobs 1`, and 3D forward runs on a different number of cores, sample differently. No answer is biased.
- **The 3D Monte Carlo runs every material at its own density.** A deck whose cell-card density differs from the material's by more than 0.5% is refused; the raytrace does use the cell's density (#39).

For a flight-hardware decision, use SRTC alongside an established code.

## Contributing

Bug reports, reference data and physics fixes are all welcome.
[docs/DEVELOPING.md](docs/DEVELOPING.md) sets up a development machine (the full
library, the tests, the validation ledger, publishing a library) and
[CONTRIBUTING.md](CONTRIBUTING.md) has the local gate; the rule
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
