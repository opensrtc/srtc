# SRTC User Manual

This manual explains how to build, configure, run, and interpret results from **SRTC**
(Space Radiation Transport Code — Rust prototype). It is written for analysts running
1D slab shielding studies, not for developers modifying the source tree.

For module internals and physics models, see [Architecture and program flow](architecture-and-flow.md)
and [Physics and data references](physics-references.md).

---

## 1. What SRTC does

SRTC transports primary space-radiation particles through a **1D stack of shielding layers**
defined in areal density (`g/cm²`). `srtc run` drives the **1D forward Monte Carlo**; the 3D
forward and adjoint Monte Carlo engines are driven by `srtc mc3d` (see
[3D Monte Carlo transport](mc3d-3d-transport.md)).

| Method | Deck / CLI | Shield transport | Detector scoring |
|--------|------------|------------------|------------------|
| **1D forward MC** (default) | *(default)* | Monte Carlo through layers | Forward MC in thin `DETECTOR` slab |
| **3D forward MC** | `srtc mc3d` (`workflow = pure_forward`) | Multigroup MC on CSG geometry | Forward MC in the detector cell |
| **3D adjoint MC** | `srtc mc3d` (`workflow = pure_adjoint`) | Multigroup MC on the transposed operator | Point detector anywhere in the geometry |

For each **1D forward MC** run the code:

1. Draws primary particle histories from input spectra (see [§5.9 History sampling](#59-history-sampling)).
2. Steps through shield layers (continuous energy loss + discrete nuclear/EM interactions).
3. Scores **dose** in a detector slab and **transmitted particle spectra**.

Supported primary sources today include **protons, electrons, neutrons, and heavy ions**
(any `Z`/`A`; nuclear reactions are tabulated for d, t, ³He, ⁴He and one isotope of each
Z = 3–28, see [§8.4](#85-ion-reactions)). **Photons are secondaries only** — they are produced
during transport (for example bremsstrahlung) and appear in output tallies, but cannot be
specified as a primary spectrum.

What SRTC has been shown to reproduce, and what it gets wrong, is stated in
[Validation status](VALIDATION.md). Read it before quoting a number.

Geometry is slab-equivalent (HZETRN-style), not full 3D Geant4 geometry.

---

## 2. Installation and build

### Requirements

- Rust toolchain (`cargo`, edition 2021)
- Repository checked out locally
- On Linux: C toolchain, `pkg-config`, and OpenSSL headers (`libssl-dev`) for `reqwest`

### Install (Linux and macOS)

One command, on a machine with nothing installed:

```bash
curl -fsSL https://raw.githubusercontent.com/opensrtc/srtc/main/scripts/install_linux.sh | bash
curl -fsSL https://raw.githubusercontent.com/opensrtc/srtc/main/scripts/install_mac.sh | bash
```

or `./scripts/install_linux.sh` / `./scripts/install_mac.sh` from a checkout. Each clones
into `~/srtc` when not run from a checkout, runs `scripts/bootstrap.sh` (below) and ends
with `scripts/install_check.sh`. Options (after `bash -s --` when piped): `--viewer`,
`--full`, `--materials`, `--library`, `--downloads`, `--test`, `--dir`, `--ref`; `--help`
lists them.

### Bootstrap

From the repository root, the step the installers run:

```bash
./scripts/bootstrap.sh            # add --viewer for the web GUI
```

The script installs the missing system packages (apt/dnf/yum/pacman on Linux, Homebrew on
macOS — installed if absent), the Rust toolchain via `rustup`, builds the release binary,
and then **downloads the prebuilt physics library** into `data/processed/jendl-5`: the
charged-particle JENDL-5 library of the standard materials, published as a GitHub release
for exactly this source version (`scripts/refresh_physics_data.sh --download`; SHA-256 and
stamp checked). It is **charged-particle only**: no neutron transport
([§8.8](#88-charged-particle-and-full-libraries)). The library holds the standard
material set (structural metals, polymers, ceramics, detector
and tissue materials, common gases; `data/processed/jendl-5/run_materials.txt` lists the
ids). A run through any of them needs nothing else. For a material outside the set, see
[§8.7](#87-materials-outside-the-installed-library).

`--neutrons` (the full library), `--from-source`, `--full` (every compendium material,
about 80 minutes on a 32-core workstation), `--materials` (a list of your own) or
`--library` instead **build** the library on this machine with
`scripts/fetch_physics_data.sh` into `data/processed/<library>`, from raw evaluations
downloaded from their publisher by `scripts/fetch_evaluations.py`, each checked against the
SHA-256 pinned in `data/evaluations.json`. JAEA refuses scripted downloads, so for JENDL-5
the script lists the files to download in a browser and waits for them in `~/Downloads`
([DOWNLOADING_NUCLEAR_DATA.md](DOWNLOADING_NUCLEAR_DATA.md) lists them, with links)
(`--downloads <dir>` for another folder); experimental `--library endf-b-viii.1` (NNDC,
with TENDL-2025 for the gaps) or `--library tendl-2025` is fully automatic but not
validated. A checkout whose cross-section sources have no published library (a
development branch) builds the same way. The raw evaluations then stay in
`data/reference/endf`, so adding a material later needs no further download. Developers:
[DEVELOPING.md](DEVELOPING.md).
`--no-data` skips the library, `--deps-only` stops after the dependencies.
`scripts/fresh_install_test.sh` runs the platform's installer in a clean directory and
checks the result (library current, the 1D and 3D examples, six materials, the GUI with
`--viewer`).

### Build

From the repository root:

```bash
cargo build --release
```

The executable is:

```text
./target/release/srtc
```

### Verify the build

```bash
cargo test
./target/release/srtc --help
```

**Important:** After pulling code changes, rebuild the release binary before running
`./target/release/srtc`. An old binary can produce confusing parse errors.

```bash
cargo build --release --bin srtc
```

---

## 3. Quick start

### 3.1 Single run (MCNP-style)

The recommended invocation uses `-i` for the input deck and `-o` for organized output:

```bash
./target/release/srtc \
  -i examples/fwd_transport/oltaris_al_si.deck \
  -o output/al_1gcm2/results.out \
  --depth-g-cm2 1.0 \
  --histories 100000 \
  --seed 1
```

This creates a folder (here `output/al_1gcm2/`) containing:

| File | Description |
|------|-------------|
| `results.out` | Human-readable run summary |
| `results_dose.out` | Machine-readable dose row |
| `results_spectrum.out` | Transmitted particle spectrum bins |

If `-o` is omitted, results go to `output/<deck_stem>/` by default and a CSV dose row is
also printed to stdout.

### 3.2 Development runs

During development you can use `cargo run` instead of the release binary:

```bash
cargo run --bin srtc -- \
  -i examples/fwd_transport/oltaris_al_si.deck \
  -o output/dev_run/results.out \
  --histories 10000 --seed 1
```

---

## 4. Command-line reference

### 4.1 Primary mode (no subcommand)

```bash
srtc -i <input.deck|input.toml> -o <output path> [options]
```

| Option | Default | Description |
|--------|---------|-------------|
| `-i`, `--input` | (required) | Input deck (`.deck`) or TOML config (`.toml`) |
| `-o`, `--output` | `output/<deck_stem>/` | Output file or directory (parent dirs created) |
| `--depth-g-cm2` | `1.0` | Thickness [g/cm²] of the `SHIELD` material slab when the deck has no `LAYER` cards |
| `--histories-per-bin` | `5000` | History count (meaning depends on `--sampling`; see below) |
| `--histories` | *(alias)* | Alias for `--histories-per-bin` |
| `--sampling` | *(from deck)* | Override deck: `fixed_per_bin` or `population` |
| `--seed` | `1` | Random number seed (forward MC only) |
| `--spectrum-csv` | — | Override external spectrum path (single-source TOML/deck only) |
| `--debug` | off | Physics debug: 100 histories/bin, dumps under `{output}_debug/` |
| `--progress` | off | Print one stderr line per completed MC history |
| `--jobs` | CPU count | Worker threads for parallel compare/data commands |

#### History count and `--sampling`

The CLI flag `--histories` (alias `--histories-per-bin`) sets the history **count**. Its
meaning depends on the sampling mode:

| Mode | Deck `SAMPLING=` | What `--histories N` means |
|------|------------------|----------------------------|
| **Fixed per bin** (default) | `FIXED_PER_BIN` | **`N` histories in each spectrum energy bin** — stratified sampling. Energy is sampled within the bin; weights normalize so the weighted sum estimates the bin integral. |
| **Population** | `POPULATION` | **`N` total histories per primary particle** — bins are chosen randomly with probability proportional to each bin's integrated fluence. |

Deck override (recommended for reproducible studies):

```text
TRANSPORT HISTORIES=100000 SAMPLING=FIXED_PER_BIN
TRANSPORT HISTORIES=1000000 SAMPLING=POPULATION
```

If the deck sets `HISTORIES=`, it overrides the CLI default. `--sampling` on the command line
overrides the deck sampling mode.

#### Output path behaviour

| `-o` value | Result |
|------------|--------|
| `folder/results.out` | Creates `folder/`; writes `results.out`, `results_dose.out`, `results_spectrum.out` inside |
| `folder/run1` (directory) | Writes `folder/run1/run1.out`, `run1_dose.out`, `run1_spectrum.out` |
| *(omitted)* | Writes to `output/<input_stem>/` |

When `--debug` is set, `_debug` is appended to the output **directory** name (e.g.
`output/al_1gcm2_debug/`) and debug artifacts are written there alongside the normal run files.

### 4.2 Analysis and validation subcommands

```bash
# OLTARIS dose-vs-depth sweep (forward MC)
srtc compare-oltaris --histories 100000 --seed 1

# OLTARIS BON2020 GCR heavy-ion transmitted flux, per species (forward MC)
srtc compare-oltaris-hi --histories 5000 --seed 1

# Shield2Dose vs SRTC forward MC (proton + electron), parallel depths
srtc compare-shield2dose --histories 100000 --jobs 48

# Shield2Dose vs forward MC, AP9 proton + AE9 electron depth sweep
srtc compare-all --histories 100000 --mg-data-dir data/processed/jendl-5

# 1D forward MC vs 3D adjoint MC on the same IRENE spectra (needs geometry_3d)
srtc compare-transport-modes --histories 100000 --jobs 12

# Finite vs semi-infinite slab geometry references vs forward MC
srtc compare-slab-geometries --mg-data-dir data/processed/jendl-5
```

| Subcommand | Default output | Purpose |
|------------|----------------|---------|
| `compare-oltaris` | `tests/comparisons/oltaris/1d/` | MC dose vs OLTARIS reference depths |
| `compare-oltaris-hi` | `tests/comparisons/oltaris/hi/` | 1D MC of the BON2020 GCR boundary flux through Al vs OLTARIS, per species; every species OLTARIS names is tallied, including ones (d, t, ³He, fragment isotopes) with no boundary flux |
| `compare-shield2dose` | `tests/comparisons/shield2dose/` | IRENE Shield2Dose vs SRTC MC |
| `compare-all` | `tests/comparisons/triple/` | Shield2Dose vs forward MC CSV |
| `compare-transport-modes` | `tests/comparisons/transport_modes/` | 1D forward MC vs 3D adjoint MC |
| `compare-slab-geometries` | `tests/comparisons/slab_geometries/` | Slab geometry benchmark table |

Common options: `--histories`, `--seed`, `--jobs`, `--data-dir`, `--mg-data-dir`.

### 4.3 Data pipeline subcommands

```bash
srtc data fetch   --manifest data/manifests/default.toml
srtc data process --manifest data/manifests/default.toml --out data/processed
srtc data run-library --materials Al,Si --out data/processed/jendl-5
srtc data build-multigroup --materials Al,Si --out data/processed/jendl-5
srtc data inspect --data-dir data/processed --particle proton --material Al
```

| Subcommand | Purpose |
|------------|---------|
| `data fetch` | Download manifest-listed source archives |
| `data process` | Build processed HDF5 libraries under `--out` |
| `data run-library` | Pointwise evaluated cross sections for run materials |
| `data build-multigroup` | Build `multigroup_coupled.h5` (required for the 3D MC engines) |
| `data inspect` | Print sample σ or stopping values from processed data |

### 4.4 Legacy run subcommand

```bash
srtc run examples/fwd_transport/oltaris_al_si.deck --histories 100000 --depth-g-cm2 1.0
```

Equivalent to `srtc -i …` with the same global options.

### 4.5 Many runs from one process: `srtc worker`

Every `srtc` command reads the physics libraries it needs before it starts,
about 4 s for a small 3D adjoint model on the standard library. `srtc worker`
stays running, keeps what it has read, and runs the commands it is sent, so a
script that makes many short runs reads each library once.

It reads one request per line on standard input and writes one answer per line
on standard output, both JSON:

```text
-> {"args": ["detector-report", "--config", "config.toml", "--output", "report.txt"],
    "cwd": "/runs/1", "stdout": "/runs/1/stdout.txt", "stderr": "/runs/1/stderr.txt"}
<- {"returncode": 0}
```

`args` is what would follow `srtc` on a command line and `cwd` the directory to
run it in. `stdout` and `stderr` name files that receive what the command
prints; a stream without a file goes to the worker's standard error.
`returncode` is the exit status a separate `srtc <args>` would have had, and
the results are the same as that separate run's. End of input stops the worker.

- Requests run one at a time. Start several workers to run several at once.
- Memory grows with the materials used (about 1 GB for a small model) and is
  held until the worker stops.
- A library rebuilt on disk is read again, and the stale-data checks run for
  every request. The material catalogue, user materials included, and the
  `SRTC_*` environment variables are read once: start a new worker after
  changing either.
- A command that ends the process (some `compare-*` harnesses on failure) ends
  the worker: the caller sees end of file instead of an answer.
- Unix only.

The Python package uses it through `srtc.Engine(keep_loaded=True)`
(`docs/python/guide.md`).

---

## 5. Input files

SRTC accepts **NOVICE-style `.deck` files** (recommended) or **TOML** configs. Decks support
multi-layer shields, inline spectra, and mixed proton/electron primaries.

### 5.1 Deck structure

A minimal deck contains:

```text
MATERIAL NAME=AL ...
MATERIAL NAME=SI ...
SPECTRUM PARTICLE=PROTON FILE=../test_spectrums/350kmx350kmx53deg_proton_0gcm2.csv ...
SHIELD MATERIAL=AL
DETECTOR MATERIAL=SI THICKNESS_CM=0.01 AREA_CM2=1.0
PHYSICS DATA_DIR=../data/processed
TRANSPORT EMIN_MEV=0.1 MAX_STEPS=20000 STEP_FRACTION=0.03
END
```

### 5.2 Deck cards

| Card | Purpose |
|------|---------|
| `TITLE` | Optional label (ignored by transport) |
| `MATERIAL` | Optional alias/density override for a compendium material (`NAME=`, optional `DENSITY_G_CM3=`) |
| `SPECTRUM` | One primary particle spectrum (see below); repeat for mixed sources |
| `SHIELD` | Default shield material when no `LAYER` cards are used |
| `LAYER` | One layer in a stack: `ORDER`, `MATERIAL`, thickness (`THICKNESS_G_CM2` or `THICKNESS_MM`) |
| `DETECTOR` | Scoring slab: `MATERIAL`, `THICKNESS_CM` or `THICKNESS_MM`, `AREA_CM2` |
| `PHYSICS` | Cross-section data directory and options |
| `TRANSPORT` | Energy cutoff, max steps, step-size fraction, geometry, **method**, **histories**, **sampling** |
| `END` | Optional terminator |

Comments start with `#`, `!`, or `*` at the beginning of a line.

The legacy **`SOURCE` card is not accepted**. Put particle type, units, and spectrum data on
each `SPECTRUM` card.

### 5.3 SPECTRUM cards

Each `SPECTRUM` line defines **one** primary particle and how its fluence is tabulated.

**Required field:** `PARTICLE` (`PROTON`, `ELECTRON`, `NEUTRON`, … — not `PHOTON`).

**Optional fields:** `UNIT`, `FORM`, `INTERP` (defaults: differential, log-linear energy bins).

#### File-backed spectrum (traceable external archive)

```text
SPECTRUM PARTICLE=PROTON \
  FILE=../test_spectrums/350kmx350kmx53deg_proton_0gcm2.csv \
  UNIT=PER_DAY_CM2_MEV FORM=DIFFERENTIAL INTERP=LOG_LINEAR
```

`FILE`, `SPECTRUM`, and `PATH` are equivalent field names for the CSV path.

#### Inline spectrum (self-contained in the deck)

```text
SPECTRUM PARTICLE=ELECTRON UNIT=PER_DAY_CM2_MEV FORM=DIFFERENTIAL INTERP=LOG_LINEAR
0.1 5.0e4
1.0 2.0e4
10.0 2.0e3
END_SPECTRUM
```

Each data line is `energy_MeV  value` (differential flux unless `FORM=INTEGRAL`).

#### Mixed proton + electron environment

Repeat `SPECTRUM` cards — see `examples/fwd_transport/proton_electron_mixed.deck`:

```text
SPECTRUM PARTICLE=PROTON FILE=../test_spectrums/350kmx350kmx53deg_proton_0gcm2.csv ...
SPECTRUM PARTICLE=ELECTRON ...
0.1 5.0e4
...
END_SPECTRUM
```

Histories and sampling are configured on the `TRANSPORT` card (or CLI). See
[§5.9 History sampling](#59-history-sampling).

### 5.9 History sampling

SRTC supports two ways to draw forward Monte Carlo primaries from a tabulated spectrum:

**Fixed per bin (`SAMPLING=FIXED_PER_BIN`, default)** — run a fixed number of histories in
**each** adjacent energy interval between tabulated points. Within each bin, energy is sampled
(log-linear or linear per `INTERP=`). Each history weight is

```text
w = φ(E) × (bin Jacobian) / histories_per_bin
```

so the weighted sum in a bin estimates that bin's contribution to the differential spectrum
integral. This gives **equal statistical effort per bin** regardless of flux magnitude.

**Population (`SAMPLING=POPULATION`)** — run a fixed **total** number of histories per primary
particle. Each history picks a bin with probability proportional to that bin's integrated
fluence, then samples energy within the bin. Weights correct for the bin selection probability
so the total weighted sum estimates the full spectrum integral.

Example deck lines:

```text
TRANSPORT EMIN_MEV=0.1 MAX_STEPS=20000 STEP_FRACTION=0.03 \
  HISTORIES=100000 SAMPLING=FIXED_PER_BIN

TRANSPORT HISTORIES=5000000 SAMPLING=POPULATION METHOD=MONTE_CARLO
```

CLI equivalents:

```bash
srtc -i case.deck --histories 100000 --sampling fixed_per_bin
srtc -i case.deck --histories 1000000 --sampling population
```

### 5.10 Transport methods

SRTC supports three transport methods:

| Method | Driven by | What it is |
|--------|-----------|------------|
| **1D forward MC** (default) | `srtc run` / `srtc -i case.deck` | Continuous-energy Monte Carlo through the 1D areal-density layer stack; dose scored in the `DETECTOR` slab behind the shield. |
| **3D forward MC** | `srtc mc3d`, `workflow = pure_forward` | Coupled multigroup Monte Carlo on CSG geometry. |
| **3D adjoint MC** | `srtc mc3d`, `workflow = pure_adjoint` | The same multigroup library run on the transposed transfer operator, sourced from the detector response. |

The 3D engines need the `geometry_3d` feature and `multigroup_coupled.h5` under
`PHYSICS DATA_DIR=` (built automatically for deck materials on first run, or via
`srtc data build-multigroup`). See [3D Monte Carlo transport](mc3d-3d-transport.md).

Setting `TRANSPORT METHOD=MC3D_FORWARD` or `MC3D_ADJOINT` in a 1D deck is accepted
but `srtc run` will point you at `srtc mc3d` rather than running it.

**Source species in the 3D engines.** Electrons, photons, protons and neutrons each have a
multigroup block; so do **alpha** and **³He** (multigroup schema 2) and **deuteron** and
**triton** (schema 3, both 2026-11-28) — `particle = "alpha"` / `"he3"` / `"deuteron"` /
`"triton"` in a `[forward_source]` or `[[forward_source.extra]]`, and in the viewer's
environments. Helium is slowed on the ASTAR alpha curve, deuterons and tritons on the PSTAR
proton curve at equal energy per nucleon; all four react per the Geant4 ion tables, as in the
1D MC, emit each other (and p, n, γ) as products, deposit their reactions' slow heavy remnants
locally, and get Highland multiple scattering. A library built before the block a source needs
still loads, and `srtc mc3d` refuses that source with a message naming
`srtc data build-multigroup` — it is never transported as a proton (which is what happened
before: a 100 MeV alpha in Al reached 3.3 g/cm² instead of ASTAR's 0.86, a 100 MeV deuteron
ranged like a 100 MeV proton). **z > 2 ions are refused by the 3D engines** (and by the
viewer's 3D job forms): there is no 3D heavy-ion transport — run them through the 1D MC
(`srtc run`, or the dose-depth / raytrace heavy-ion environment). A schema-3 library is
~1.25× the size of a schema-2 one (1000 coupled groups, not 800). Proton reactions make α,
³He, d and t in a FORWARD 3D run since schema 3; the 3D ADJOINT (and so surface coupling and
the viewer's adjoint jobs) leaves that channel out, so it omits the dose of light ions made by
protons — +1.2% of a 100 MeV proton beam's cell dose in Al (`docs/VALIDATION.md`). Light ions have no
nuclear reactions below 10 MeV/n in the 3D stack (the Geant4 tables start there).

Use the **1D forward MC** for dose-depth curves — the validated path for slab and
sphere-equivalent studies — and the **3D adjoint MC** for a detector buried in real
geometry, which is where adjoint pays off. The 3D engine reads
`multigroup_coupled.h5` from its `xs_path`. See the [viewer guide](VIEWER_GUIDE.md) to
drive the same engine from the browser GUI, which is the easier route for most adjoint
work.

### 5.11 Debug physics mode

```bash
srtc --debug -i examples/fwd_transport/electron_al_si.deck -o output/debug_run/results.out
```

- Forces **100 histories per spectrum bin** (forward MC only)
- Writes `{output_dir}_debug/` containing:
  - `multigroup/` — coupled multigroup cross-section CSVs per material (forward + transposed)
  - `physics_catalog.md` / `.csv` — expected interactions and data sources
  - `mc_interactions/` — sampled interaction counts from the short MC run
  - `spectrum/` — external input spectrum tabulation plus every MC primary sample for plotting

#### `spectrum/` debug files (plot sampled vs external)

| File | Purpose |
|------|---------|
| `sampling_metadata.csv` | `sampling_mode`, `history_count`, notes |
| `{particle}_external.csv` | Tabulated input spectrum: `energy_mev`, `differential_flux` |
| `{particle}_external_bins.csv` | Bin edges, midpoints, and bin integrals from the external spectrum |
| `{particle}_sampled.csv` | Every MC primary: `energy_mev`, `sample_weight`, `external_flux_at_energy` |
| `{particle}_sampled_scatter.csv` | Same samples in scatter-plot form (`energy_mev` vs flux) |
| `{particle}_binned_compare.csv` | Per-bin `external_bin_integral` vs `sampled_weight_sum` and `sample_count` |

Plot `{particle}_external.csv` as the expected spectrum and overlay `{particle}_sampled_scatter.csv`
(or histogram `{particle}_sampled.csv` weights) to verify sampling.

### 5.4 External spectrum CSV format

Two columns: energy in MeV, flux value. A header row is skipped automatically.

```csv
"Energy (EU*)","Particle = proton_Depth in aluminum = 0"
0.1040279,13773110
0.1596987,12515310
```

Reference spectra live under `test_spectrums/` (OLTARIS validation set).

### 5.5 Transport geometry mode

`TRANSPORT GEOMETRY=` controls electron angular/range corrections used after shield traversal:

```text
TRANSPORT EMIN_MEV=0.1 MAX_STEPS=20000 STEP_FRACTION=0.03 GEOMETRY=SPHERICAL_4PI
```

Supported values are:

- `STRAIGHT_AHEAD` — default legacy 1D areal-depth transport with no angular correction.
- `INFINITE_SLAB` — finite-thickness planar shield response with electron multiple-scattering
  transmission correction. Histories arrive with the cosine-law angles of an isotropic field on
  one side and cross both the shield and the (planar) detector obliquely. The spectrum is taken
  as the **one-sided current**: scale an omnidirectional fluence by 0.25 yourself.
- `SPHERICAL_4PI` — finite-thickness spherical shell / ray-tracing response approximation; same
  physics as `INFINITE_SLAB` with a depth-dependent blend so thin/medium Al matches Shield2Dose.

`SEMI_INFINITE_SLAB` is intentionally not a dose-depth mode here. It usually means a half-space
backscatter/albedo problem, not a finite rear-surface shielding response curve.

Behind a multi-material `LAYER` stack the electron range correction marches each layer through
**its own material's** range table (until 2026-11-27 it charged the whole stack as the last
layer's material, so an Al + W stack read as all tungsten).

### 5.6 Ray-trace sectoring (`TRANSPORT METHOD=RAYTRACE`)

Deterministic 4π ray grid from a point detector. Each ray's ordered material segments are
traced through the geometry, and the deck's `SPECTRUM` sources are transported along them
with **each material's own** range, removal and secondary-production tables (built once per
run for every material in the scene), then folded with the detector response and
solid-angle averaged. Multi-material paths (steel → Al → polyethylene) are handled
exactly. Method and physics: [RAYTRACE_DETERMINISTIC.md](RAYTRACE_DETERMINISTIC.md).

```text
SPECTRUM PARTICLE=PROTON FILE=../../test_spectrums/350kmx350kmx53deg_proton_0gcm2.csv
PHYSICS DATA_DIR=../../data/processed/jendl-5
RAYTRACE N_AZIMUTH=180 N_POLAR=90 GEOMETRY=SPHERE
TRANSPORT METHOD=RAYTRACE
```

Every material a ray crosses must be in the physics library; the run is refused otherwise
([Materials that are not built](#materials-that-are-not-built)).

A dose-depth curve is **optional** and no longer a dose method: when one is configured
(`RAYTRACE_CURVE NAME=… FILE=…` plus `RAYTRACE CURVE=name`, or `DOSE_CURVE=path`) its
lookup at each ray's total areal depth is reported as the `curve_dose_rad_day` cross-check
column only. Until 2026-11-27 that lookup *was* the dose, which read every material as
aluminium of equal g/cm². Curve files begin with a units header
(`depth (mm Aluminum), dose (Gy)`) followed by numeric rows.

**Spectrum mode**: `RAYTRACE MODE=SPECTRUM [SPECTRUM_PARTICLE=proton]` writes the
fan-averaged transmitted spectra of the deck's `SPECTRUM` sources, transported through
every ray's materials with each material's own tables (the same engine as dose mode).
The detector spectrum is the solid-angle sum S(E) = Σ wᵢ Sᵢ(E); the dose row, LET and
thickness distribution go to `.dose.csv` / `.let.csv` / `.thickness.csv` sidecars. The old
precomputed spectrum-vs-depth tables (`SPECTRUM_CURVE`, `SPECTRUM_FILE`, `RAYTRACE_SPECTRUM`)
are accepted but ignored; a run whose `RAYTRACE` card names one prints a note saying so. See [raytrace.md](raytrace.md).

Full reference: **[Ray-trace transport](raytrace.md)**. Example deck:
`examples/raytrace/spherical_al.deck`.

For a finite cubic shield, set `GEOMETRY=CUBE`; slant depth uses the analytic
τ = ρ·min(h/|n̂_i|) formula documented in [raytrace.md](raytrace.md).

Run:

```bash
cargo run --features geometry_3d -- raytrace \
  -i examples/raytrace/spherical_al.deck \
  -o output/raytrace/spherical.csv
```

### 5.6 Materials

SRTC includes the **411-material PNNL Materials Compendium**. Any compendium material name,
slug, or alias can be used directly in `MATERIAL`, `SHIELD`, `LAYER`, and `DETECTOR` cards.

Use quotes when the name contains spaces or punctuation:

```text
LAYER ORDER=1 MATERIAL="Aluminum, alloy 6061-O" THICKNESS_MM=2.0
LAYER ORDER=2 MATERIAL="Polyethylene, Borated" THICKNESS_MM=5.0
DETECTOR MATERIAL="Bone Equivalent Plastic, B-110" THICKNESS_MM=1.0 AREA_CM2=1.0
```

Slug forms also work and are convenient for unquoted decks:

```text
LAYER ORDER=1 MATERIAL=water_liquid THICKNESS_MM=2.0
```

Common short aliases are preserved: `AL`, `SI`, `SS`, `PE`, `FE`, `W`, and `WATER`.

The compendium provides material composition and density. Every material's physics comes
from its **own** data, never from another material's: stopping powers from
`data/reference/stopping` (see [§8.3](#83-stopping-powers)), photon and nuclear data from
its elements' evaluated files. (Until 2026-11-27 a material without data silently took
aluminium's tables scaled by Z/A; copper's proton stopping read 19–38% high.)

#### Materials that are not built

No run starts on a material the physics library has not been built for. `srtc run`,
`raytrace`, `dose-depth-curve`, `mc3d` and `detector-report` refuse it, name each such
material, and give the command that adds them:

```text
srtc data build-material --materials water_liquid,copper --out data/processed/jendl-5
```

A build takes several minutes for each material and needs the raw nuclear data. It changes
the library for every later run, so a run never does it unasked: `--build-missing` (or
`SRTC_BUILD_MISSING=1`) builds what is missing and then runs. (Up to v0.1.9 `run`,
`raytrace` and `mc3d` built on the way without asking.) One build at a time writes a
library; a second waits for the first.

`srtc data coverage --materials aluminum,copper` reports the same as JSON: what is missing,
in which layer, and whether this machine can build it.

A material of your own is known to the library by its number, so the library also records the
density and composition it was built from (`user_materials_built.toml`). If those no longer
match, because the number was reused or the material came from someone else, it counts as not
built. One built by v0.1.9 or earlier has no such record and is built once more.

User-defined materials (the viewer's periodic-table builder) are built from their elements
the same way.

Examples: `examples/fwd_transport/compendium_alloy_stack.deck` and
`examples/fwd_transport/compendium_tissue_detector.deck`.

### 5.7 Layered shield stacks

For spacecraft-style stacks, define layers instead of using `--depth-g-cm2`:

```text
LAYER ORDER=1 MATERIAL=STEEL THICKNESS_G_CM2=0.50
LAYER ORDER=2 MATERIAL=AL THICKNESS_G_CM2=2.00
LAYER ORDER=3 MATERIAL=PE THICKNESS_G_CM2=1.00
```

`ORDER=1` is the **entry face** (first material hit by incoming radiation). Example:
`examples/fwd_transport/spacecraft_stack.deck`.

#### Thickness in mm

You can specify geometric thickness in millimetres instead of areal density. SRTC converts to
`g/cm²` internally using:

```text
thickness_g_cm2 = DENSITY_G_CM3 × THICKNESS_MM / 10
```

When using `THICKNESS_MM` on a `LAYER`, `SHIELD`, or `DETECTOR` card, SRTC converts using the
compendium density. Add a `MATERIAL NAME=... DENSITY_G_CM3=...` card only when you need to
override the default density:

```text
MATERIAL NAME=AL DENSITY_G_CM3=2.698
LAYER ORDER=1 MATERIAL=AL THICKNESS_MM=10.0

MATERIAL NAME=SI DENSITY_G_CM3=2.33
DETECTOR MATERIAL=SI THICKNESS_MM=0.1 AREA_CM2=1.0
```

Do not combine `THICKNESS_MM` and `THICKNESS_G_CM2` on the same card. Areal thickness
(`THICKNESS_G_CM2`) does not require an explicit density on the `MATERIAL` card.

When `LAYER` cards are present, `--depth-g-cm2` does **not** change the shield geometry.

### 5.8 TOML configuration

TOML is supported for simple single-particle cases. Example: `examples/fwd_transport/oltaris_al_si.toml`.

Optional transport fields:

```toml
[transport]
method = "monte_carlo"          # or "mc3d_forward" / "mc3d_adjoint" / "raytrace"
histories = 100000
sampling = "fixed_per_bin"      # or "population"
min_energy_mev = 0.1
```

Layer stacks and mixed spectra are **deck-only** today. See [Input, output, and CLI](input-and-output.md)
for the full TOML schema.

---

## 6. Example workflows

### 6.1 OLTARIS Al/Si proton benchmark

Single aluminum slab, silicon detector, OLTARIS orbit spectrum:

```bash
./target/release/srtc \
  -i examples/fwd_transport/oltaris_al_si.deck \
  -o output/oltaris_1gcm2/results.out \
  --depth-g-cm2 1.0 \
  --histories 100000 --seed 1
```

### 6.2 Shielding thickness sweep

Vary areal thickness with repeated runs (single `SHIELD` slab):

```bash
for d in 0.5 1.0 2.0 5.0; do
  ./target/release/srtc \
    -i examples/fwd_transport/oltaris_al_si.deck \
    -o "output/al_${d}gcm2/results.out" \
    --depth-g-cm2 "$d" \
    --histories 100000 --seed 1
done
```

Compare the `*_dose.out` files or plot `dose_rad_day` vs `depth_g_cm2`.

### 6.3 Layered spacecraft stack

```bash
./target/release/srtc \
  -i examples/fwd_transport/spacecraft_stack.deck \
  -o output/spacecraft_stack/results.out \
  --histories 100000 --seed 1
```

Edit `THICKNESS_G_CM2` on each `LAYER` line to study design changes.

### 6.4 Mixed proton and electron primaries

```bash
./target/release/srtc \
  -i examples/fwd_transport/proton_electron_mixed.deck \
  -o output/mixed_env/results.out \
  --histories 100000 --seed 1
```

Check `results.out` for the file vs inline source listing and per-particle dose columns.

### 6.5 Compendium material names

```bash
./target/release/srtc \
  -i examples/fwd_transport/compendium_alloy_stack.deck \
  -o output/compendium_alloy/results.out \
  --histories 100000 --seed 1
```

This example uses quoted compendium material names and millimetre thicknesses without explicit
density cards.

### 6.7 3D adjoint Monte Carlo run

Adjoint dose comes from the 3D multigroup Monte Carlo engine:

```bash
./target/release/srtc mc3d --config examples/mc3d_adjoint/mc3d_demo.toml
```

That writes a `tally.json` (per-detector dose and spectra) next to the configured
`output_path`, and optional `tracks.json` for the viewer. See
[3D Monte Carlo transport](mc3d-3d-transport.md) for the TOML schema and the CSG
geometry format.

### 6.8 Debug physics verification

```bash
./target/release/srtc --debug \
  -i examples/fwd_transport/electron_al_si.deck \
  -o output/electron_debug/results.out
```

Output directory becomes `output/electron_debug_debug/` with multigroup CSVs, physics
catalog, MC interaction statistics, and `spectrum/` CSVs for comparing sampled primaries to the
external input spectrum.

### 6.9 Population sampling example

Equal total histories weighted by flux (contrast with default per-bin stratification):

```bash
./target/release/srtc \
  -i examples/fwd_transport/oltaris_al_si.deck \
  -o output/al_pop/results.out \
  --histories 1000000 \
  --sampling population
```

### 6.10 Full OLTARIS depth comparison

Automated sweep against reference dose-vs-depth data:

```bash
./target/release/srtc compare-oltaris --histories 100000 --seed 1
```

Output directory (default): `tests/comparisons/oltaris/1d/`

| File | Content |
|------|---------|
| `dose_comparison.csv` | OLTARIS vs SRTC dose, ratio, MC error |
| `particle_spectra.csv` | Combined spectra at all depths |
| `spectrum_<depth>gcm2.csv` | Per-depth spectrum files |

---

## 7. Understanding output

### 7.1 `results.out`

Text summary including:

- Input deck path and output directory
- Shield depth or layer stack description
- **Primary sources** (file path or inline point count per particle)
- Total and particle-resolved dose (`rad/day`) with absolute standard deviations
- Paths to `*_dose.out` and `*_spectrum.out`

### 7.2 `*_dose.out`

Single-row CSV with columns:

```text
depth_g_cm2,dose_rad_day,dose_std_dev_rad,
proton_dose_rad_day,proton_dose_std_dev_rad,
neutron_dose_rad_day,neutron_dose_std_dev_rad,
electron_dose_rad_day,electron_dose_std_dev_rad,
photon_dose_rad_day,photon_dose_std_dev_rad,
proton_peak_MeV,histories
```

- **`dose_std_dev_rad`** — absolute standard deviation of the run dose estimate in rad/day.
- **Particle columns** — energy deposited in the detector by each species; photons and neutrons
  appear when secondaries reach the detector.

### 7.3 `*_spectrum.out`

Transmitted fluence binned in energy, per particle type plus a `total` row:

```csv
shield_depth_g_cm2,particle,bin_low_MeV,bin_high_MeV,weighted_counts
```

### 7.4 `charging` in a 3D tally

A 3D run configured with a `[charging]` table adds an incident electron current
density to every detector that tallied a flux spectrum, in `--tally-output`:

```toml
[charging]
enabled = true
emin_mev = 0.1          # lower cut on the electron integral
averaging_days = 1.0    # span the current is averaged over
```

```json
"charging": {
  "current_pa_cm2": 4.388691601375314e-06,
  "electron_fluence_per_cm2": 2366673.850511461,
  "averaging_days": 1.0,
  "emin_mev": 0.1,
  "groups_used": 58,
  "note": "… × q_e ÷ (1 × 86400 s) → pA/cm² (factor 1.854371e-12 per #/(cm²·day)), over 1 day (per-day flux convention); electron groups below 0.1000 MeV excluded; …"
}
```

This is the **incident** current density that drives deep-dielectric charging — not a
net trapped-charge rate, and no threshold is applied.

⚠️ A current is a rate, so `averaging_days` matters. The default of 1 is correct for a
**flux** source, where SRTC's per-day convention already supplies the time base. For a
time-integrated **fluence** source it must be set to the real mission duration — a
5-year fluence left at 1 day overstates the current by ~1800×. Full treatment in
[`INTERNAL_CHARGING.md`](INTERNAL_CHARGING.md).

---

## 8. Physics data

### 8.1 Runtime libraries

Point `PHYSICS DATA_DIR=` at an evaluated library, normally `data/processed/jendl-5`
(built by `./scripts/fetch_physics_data.sh`; `cargo build` alone fills `data/processed/`
from seed tables that are **not physics**):

| File | Purpose |
|------|---------|
| `materials.h5` | Compendium (411 materials) |
| `em_stopping.h5` | Continuous energy loss (from `data/reference/stopping`) |
| `em_photon.h5` | Photon attenuation partials |
| `hadronic.h5` | Nuclear reactions: evaluated channels below 200 MeV, Geant4 tables above, ion reaction tables (~165 MB) |
| `fragmentation.h5` | Parameters of the analytic heavy-ion fallback (used only where no table exists) |
| `multigroup_coupled.h5` | Multigroup operator for the 3D engines |

See `data/README.md` for layout. Bootstrap seed CSVs remain under `data/xs_sample/` for the
build pipeline only.

### 8.2 Processing external libraries

To fetch and normalize manifest-driven data:

```bash
./target/release/srtc data fetch   --manifest data/manifests/default.toml
./target/release/srtc data process --manifest data/manifests/default.toml \
  --out data/processed
```

Then set `PHYSICS DATA_DIR=data/processed` in your deck.

Inspect loaded values:

```bash
./target/release/srtc data inspect \
  --data-dir data/processed \
  --particle proton --material Al
```

### 8.3 Stopping powers

Every material's stopping powers come from `data/reference/stopping`, written by
`geant4/stopping_tables` from Geant4's ICRU 49 / PSTAR / ASTAR (hadrons) and ESTAR
(electrons) for every element and all 411 compendium materials. A user-defined material is
built from its elements (Bragg additivity; electrons by the ESTAR compound method,
`srtc-data/src/stopping_db.rs`). Nothing is scaled from another material. Helium ions
(alpha, ³He) read the material's ASTAR alpha curve, ³He at the same velocity
(`S_He3(E) = S_α(E·m_α/m_He3)`); heavier ions use the proton curve at equal velocity,
`S_ion(E) = z²·S_p(E/A)`.

At load, `PhysicsTables` builds one CSDA range table per (particle, material), so every
range and residual-energy lookup in a multi-material stack reads that layer's own material.

### 8.4 Nuclear data above 200 MeV

The evaluated proton and neutron sublibraries (JENDL-5, ENDF/B, TENDL) stop at 200 MeV.
Above that, `hadronic.h5` carries Geant4-generated tables for p and n on every element
(`data/reference/hadron_he`, generator `geant4/hadron_tables`, ingest
`srtc-data/src/hadron_he.rs`): the inelastic cross section and the multiplicity and
spectrum of secondary n, p, d, t, ³He, α and γ per reaction, to 10 GeV, constant above.
Below 200 MeV the selected evaluated library is used unchanged.

Before 2026-11-28 protons above 200 MeV fell back to the heavy-ion model (cross section
10–40% high, nucleon absorbed with no fast secondaries) and neutrons above 200 MeV did not
interact. That was the cause of the old 1D deep-proton deficit (0.50 of OLTARIS at
100 g/cm² Al); current figures are in [VALIDATION.md](VALIDATION.md).

### 8.5 Ion reactions

Ion nuclear reactions in the 1D forward MC use Geant4-generated tables
(`data/reference/ion_frag`, generator `geant4/ion_tables`, ingest
`srtc-data/src/ion_frag.rs`) for d, t, ³He, ⁴He and the principal GCR isotope of each
Z = 3–28, from 10 MeV/n to 10 GeV/n: the inelastic cross section on every element, and per
reaction the light products (n, p, d, t, ³He, α, γ) and projectile-like fragments. One heavy
fragment is drawn per reaction (weighted to the summed yield). An isotope without its own
table — a fragment such as ⁵³Mn — uses the same-Z table at equal energy per nucleon. The
analytic Tripathi cross section and placeholder fragmentation survive only as a fallback
for a projectile/target pair with no table.

The **deterministic raytrace** engine (and so `dose-depth-curve --hi-environment`,
`hi-depth-sweep` and the heavy-ion half of `export-kernel`) uses the same ion cross sections
for attenuation but **discards the reaction products**: no fragments, no light ions. Heavy
primaries are removed at the right rate there (⁵⁶Fe tracks OLTARIS), but every species
misses what fragmentation of heavier species would add, and GCR protons miss their
ion-made secondaries. Measured agreement and the open light-fragment gap:
[VALIDATION.md](VALIDATION.md).

### 8.6 Refreshing a library and regenerating the Geant4 tables

A library is stamped with a digest of the cross-section sources (`scripts/data_version.sh`:
`srtc-data/src`, `data/manifests`, `data/compendium`, `data/reference/isotopes.csv` and
`data/reference/{stopping,hadron_he,ion_frag}` and `data/evaluations.json`, which pins
every raw evaluation file). Any edit under those paths makes every
built library stale, and `srtc run` / `srtc mc3d` / the viewer refuse it until it is
rebuilt. `scripts/refresh_physics_data.sh` rebuilds whichever layer is behind and then
reloads the Docker stack's data volume (`--no-deploy` skips the reload, `--check` only
reports).

A rebuild reads the raw evaluations in `data/reference/endf` (`scripts/fetch_evaluations.py`;
see §8.7). Without them, `scripts/refresh_physics_data.sh --download --no-deploy` fetches
the published charged-particle library for the new version instead; there is none for a
version nobody has published (a development branch), and no prebuilt full library.

The three `data/reference` databases are committed, so a normal build needs no Geant4.
To regenerate them you need a Geant4 11.4 installation (physics list FTFP_BERT_EMZ). The
build-and-run commands for the hadron and ion tables are in
`data/reference/hadron_he/README.md` and `data/reference/ion_frag/README.md` (each
generator has a `merge.py` that writes the CSVs); the stopping generator's usage is in the
header of `geant4/stopping_tables/stopping_tables.cc`. Regenerating changes the digest, so
refresh the library afterwards.

---

### 8.7 Materials outside the installed library

The installed library holds the standard set, not all 411 compendium materials. A run
that names another material stops and says so; nothing is substituted. There are two
ways to get it, and both are commands you run: a transport run never goes online.

**One material at a time.** In a source checkout:

```bash
./target/release/srtc data add-material --materials "Kapton Polyimide Film"
```

This first runs `scripts/fetch_evaluations.py` for the library's evaluations, then builds
the material. On the **downloaded** (prebuilt) library the first one asks for the 4
charged-particle JENDL-5 browser downloads ([DOWNLOADING_NUCLEAR_DATA.md](DOWNLOADING_NUCLEAR_DATA.md),
list A) and unpacks them; after that, and on a library built here, every natural isotope
is already on disk and nothing is downloaded (an ENDF/B-VIII.1 install fetches any
TENDL-2025 files the new elements need). It builds the material into
both library layers. The 1D layer is rewritten whole when a material is added; its materials are computed
in parallel (`SRTC_DATA_JOBS`, default every core up to 32), about 3.5 minutes for the
79-material standard set on a 32-core workstation. The 3D layer builds only the new
material and copies the others across unchanged (under 0.5 GB of memory); one material
builds on a single core, from about a minute for light ones to about ten for materials of
heavy multi-isotope elements (bronze: 9 minutes). `--from-dir <folder>` says where the
JENDL-5 browser downloads are, and `--fetch-only` stops before building.

**All of them.** `./scripts/fetch_physics_data.sh --full` rebuilds the library with
every compendium material (about 80 minutes on a 32-core workstation; peak memory is
about 0.45 GB per job, and the job count follows the machine's memory). The old library
is kept as `<dir>.replaced-<timestamp>` until the new one reads `current`.

### 8.8 Charged-particle and full libraries

A library is one of two kinds, recorded as `neutron_data` in its `pointwise_provider.toml`
and reported by `srtc data status`:

| | charged-particle (the prebuilt download, and the default for a new build) | full (`--neutrons`) |
|---|---|---|
| Evaluations read | JENDL-5 `p` (with updates), `e`, `photo` | adds `n` and its updates |
| JENDL-5 browser downloads | 4 | 11 (one is the 4.4 GB neutron file) |
| Raw store | about 0.7 GB | about 1.7 GB |
| Neutrons produced by proton reactions | made, NOT transported: they deposit nothing, in 1D and 3D, forward and adjoint | transported on evaluated data |
| Neutron sources and environments | refused | supported |

Every run on a charged-particle library prints a `[data] CHARGED-PARTICLE LIBRARY` line
saying what it leaves out. What the omission costs depends on the problem. For a LEO
trapped-proton spectrum on silicon behind aluminium (1D) it is 0.01% of the dose at
1 g/cm², 0.3% at 10 and 3.6% at 50. It grows with thickness, with hydrogen content
(neutrons make recoil protons efficiently in hydrogenous material: the `mc3d_demo`
water sphere loses about half its dose) and with spectrum hardness (GCR). Use the full
library for neutron environments (albedo neutrons, RTGs, reactors), thick shielding and
habitats, neutron single-event effects and displacement damage, and any result you want
to compare with the validation suite, which runs on the full library.

`./scripts/fetch_physics_data.sh --neutrons` turns a charged-particle library into a full
one (and `--charged-only` the reverse), rebuilding every material it holds: the two kinds
are never mixed in one library. `srtc data add-material` and `build-material` keep the
kind of the library they add to.

## 9. Example decks in the repository

| File | Description |
|------|-------------|
| `examples/fwd_transport/oltaris_al_si.deck` | OLTARIS proton benchmark, file spectrum |
| `examples/fwd_transport/oltaris_al_si.toml` | Same case in TOML |
| `examples/fwd_transport/spacecraft_stack.deck` | Steel/Al/PE layer stack, inline proton spectrum |
| `examples/fwd_transport/proton_electron_mixed.deck` | Proton file + electron inline spectra |
| `examples/fwd_transport/electron_al_si.deck` | Electron primary, Al shield, Si detector |
| `examples/fwd_transport/electron_water.deck` | Electron primary, water detector |
| `examples/fwd_transport/compendium_alloy_stack.deck` | Quoted compendium material names in a layered stack |
| `examples/fwd_transport/compendium_tissue_detector.deck` | Compendium aliases/slugs and tissue-equivalent detector material |

---

## 10. Troubleshooting

### Deck parse errors

Errors use the form **`line N (SECTION): message`**, for example:

```text
Error: parsing deck file examples/my_case.deck

Caused by:
    line 12 (SPECTRUM): missing END_SPECTRUM before 'SHIELD'
```

Common fixes:

| Message | Fix |
|---------|-----|
| `deprecated; use SPECTRUM` | Replace `SOURCE` cards with `SPECTRUM` |
| `missing field PARTICLE` | Add `PARTICLE=PROTON` or `PARTICLE=ELECTRON` on the `SPECTRUM` line |
| `missing END_SPECTRUM` | Close inline spectra with `END_SPECTRUM` before the next deck card |
| `photons cannot be used as a primary source` | Use proton or electron; photons are tallied as secondaries |
| `unknown MATERIAL` | Add a `MATERIAL NAME=...` line or check spelling |

Paths in `FILE=` are resolved **relative to the deck file's directory**.

### Stale executable

If behaviour does not match this manual after an update:

```bash
cargo build --release --bin srtc
./target/release/srtc --help
```

### Low statistics / large error bars

Increase `--histories` (for example 500000 or 1000000) and/or check that spectrum integrals
are reasonable (very small flux → few useful histories).

### Layer stack vs `--depth-g-cm2`

- **Single slab:** `SHIELD MATERIAL=AL` + `--depth-g-cm2`
- **Multi-layer:** `LAYER` cards only; CLI depth is a label in spectrum output, not extra shielding

---

## 11. Further reading

| Document | When to read it |
|----------|-----------------|
| [Input, output, and CLI](input-and-output.md) | Full deck/TOML field reference |
| [Capabilities by command](capabilities.md) | What each subcommand does internally |
| [Architecture and program flow](architecture-and-flow.md) | Code module map |
| [Physics and data references](physics-references.md) | Models, tables, and limitations |
