# Input, Output, and CLI

For a task-oriented walkthrough (build, run, examples, troubleshooting), see the
**[User manual](user-manual.md)**.

## Command summary

### Recommended: MCNP-style run

```bash
cargo build --release

./target/release/srtc \
  -i examples/fwd_transport/oltaris_al_si.deck \
  -o output/run1/results.out \
  --depth-g-cm2 1.0 \
  --histories 100000 \
  --seed 1
```

Creates `output/run1/results.out`, `results_dose.out`, and `results_spectrum.out`.

### Legacy subcommands

```bash
cargo run --bin srtc -- run examples/fwd_transport/oltaris_al_si.deck --histories 100000
cargo run --bin srtc -- compare-oltaris --histories 100000
cargo run --bin srtc -- data process --manifest data/manifests/default.toml
```

---

## CLI options (primary mode)

| Option | Default | Description |
|--------|---------|-------------|
| `-i`, `--input` | (required) | Path to `.deck` or `.toml` |
| `-o`, `--output` | `output/<deck_stem>/` | Output file or directory |
| `--depth-g-cm2` | `1.0` | Thickness [g/cm²] of the `SHIELD` material slab when no `LAYER` cards |
| `--histories` | `100000` | Number of Monte Carlo histories |
| `--seed` | `1` | RNG seed |
| `--spectrum-csv` | — | Override external spectrum file (single-source cases) |

When `-o` is omitted, a CSV dose row is also printed to stdout.

Legacy `run` subcommand options:

| Option | Default | Description |
|--------|---------|-------------|
| `config` | (required) | Path to `.toml` or `.deck` |
| `--spectrum-output` | — | Additional spectrum CSV path |

### Stdout dose row (when `-o` is omitted)

```text
depth_g_cm2,dose_rad_day,dose_std_dev_rad,proton_dose_rad_day,proton_dose_std_dev_rad,neutron_dose_rad_day,neutron_dose_std_dev_rad,electron_dose_rad_day,electron_dose_std_dev_rad,photon_dose_rad_day,photon_dose_std_dev_rad,proton_peak_MeV,histories
```

---

## TOML configuration

Example: `examples/fwd_transport/oltaris_al_si.toml`

```toml
[source]
particle = "proton"
spectrum_csv = "../test_spectrums/350kmx350kmx53deg_proton_0gcm2.csv"
spectrum_unit = "per_day_cm2_mev"

[geometry]
shield_material = "al"
detector_material = "si"
detector_thickness_cm = 0.01

[scoring]
detector_area_cm2 = 1.0

[physics]
data_dir = "../data/processed"
provider = "sample"
stopping_mode = "total"

[transport]
min_energy_mev = 0.1
max_steps_per_history = 20000
step_fraction = 0.03
```

Layer stacks are deck-only today; use a `.deck` file for ordered multi-material shields.

---

## NOVICE-style deck

Example: `examples/fwd_transport/spacecraft_stack.deck`

### Card reference

| Card | Purpose |
|------|---------|
| `TITLE` | Optional run label |
| `MATERIAL` | Optional alias/density override for a compendium material (`NAME=`, optional `DENSITY_G_CM3=`) |
| `SPECTRUM` … `END_SPECTRUM` | Primary particle spectrum (file path or inline points) |
| `SHIELD` | Default shield material (required if no layers define it) |
| `LAYER` | One layer: `ORDER`, `MATERIAL`, `THICKNESS_G_CM2` or `THICKNESS_MM` |
| `DETECTOR` | Scoring slab: `MATERIAL`, `THICKNESS_CM` or `THICKNESS_MM`, `AREA_CM2` |
| `PHYSICS` | Data directory and provider options |
| `TRANSPORT` | Cutoffs and step controls |
| `RAYTRACE` | Ray-trace sector grid, output mode and optional cross-check curve (see [raytrace.md](raytrace.md)) |
| `RAYTRACE_CURVE` | Named dose-depth CSV for the `curve_dose_rad_day` cross-check (never the dose) |
| `END` | Optional terminator |

Comments: `#`, `!`, or `*` at line start.

### SPECTRUM fields

Each `SPECTRUM` card defines one primary particle and its fluence tabulation. Repeat the card
for mixed proton/electron (or other) environments.

| Field | Values | Meaning |
|-------|--------|---------|
| `PARTICLE` | `PROTON`, `ELECTRON`, `NEUTRON`, … | Primary type (`PHOTON` rejected — secondaries only) |
| `FILE` / `SPECTRUM` / `PATH` | file path | External CSV (mutually exclusive with inline block) |
| `UNIT` | `PER_DAY_CM2_MEV`, `PER_DAY_CM2`, … | Flux units label |
| `FORM` | `DIFFERENTIAL`, `INTEGRAL` | Tabulated quantity type |
| `INTERP` | `LOG_LINEAR`, `LINEAR` | Energy sampling and interpolation |

The legacy `SOURCE` card is no longer accepted; put all source information on `SPECTRUM`.

### Inline spectrum block

```text
SPECTRUM PARTICLE=PROTON UNIT=PER_DAY_CM2_MEV FORM=DIFFERENTIAL INTERP=LOG_LINEAR
0.1040279 13773110
0.1596987 12515310
...
END_SPECTRUM
```

Each line: `energy_MeV  value` or `E_MEV=... VALUE=...`.

Repeat `SPECTRUM` cards to combine multiple primary particles. Each spectrum is either:

| Form | Deck syntax | Traceability |
|------|-------------|--------------|
| **File** | `SPECTRUM PARTICLE=PROTON FILE=path.csv` | Path recorded in deck and `results.out` |
| **Inline** | `SPECTRUM PARTICLE=ELECTRON` + energy rows + `END_SPECTRUM` | Points live in the deck file |

`FILE`, `SPECTRUM`, and `PATH` are equivalent field names for an external CSV. When several
primaries are present, history counts are mixed in proportion to each spectrum's integral.

Example mixed deck: `examples/fwd_transport/proton_electron_mixed.deck`.

### Integral spectrum example (electrons)

```text
SPECTRUM PARTICLE=ELECTRON UNIT=PER_DAY_CM2 FORM=INTEGRAL INTERP=LOG_LINEAR
1.0 100.0
10.0 10.0
100.0 1.0
END_SPECTRUM
```

Integral points must be monotonic in energy; the code differences adjacent intervals to obtain
differential bin fluxes.

### Photons as secondaries

Photons are **not** accepted as a primary source. Specify `PROTON` or `ELECTRON` (or other
charged/hadronic primaries where supported). Photons appear during transport from bremsstrahlung
and other EM interactions, and are tallied separately in the output spectrum and dose columns.

`PHOTON` remains the particle name for secondary neutral EM quanta in outputs; no separate
gamma keyword is used.

### Layer ordering

```text
LAYER ORDER=1 MATERIAL=STEEL THICKNESS_G_CM2=0.50
LAYER ORDER=2 MATERIAL=AL THICKNESS_G_CM2=2.00
LAYER ORDER=3 MATERIAL=PE THICKNESS_G_CM2=1.00
```

`ORDER=1` is the **entry face** — radiation enters steel first, then aluminum, then polyethylene.

Layers are sorted by `ORDER` before transport. If `ORDER` is omitted, declaration order is used.

### Compendium materials

SRTC includes the 411-material PNNL Materials Compendium. Use a compendium name, slug, or alias
directly in material fields:

```text
LAYER ORDER=1 MATERIAL="Aluminum, alloy 6061-O" THICKNESS_MM=2.0
LAYER ORDER=2 MATERIAL=water_liquid THICKNESS_MM=2.0
DETECTOR MATERIAL="Bone Equivalent Plastic, B-110" THICKNESS_MM=1.0 AREA_CM2=1.0
```

Quotes are required for names containing spaces or punctuation. Common short aliases still work:
`AL`, `SI`, `SS`, `PE`, `FE`, `W`, and `WATER`.

See `examples/fwd_transport/compendium_alloy_stack.deck` and
`examples/fwd_transport/compendium_tissue_detector.deck`.

#### Thickness in millimetres

```text
LAYER ORDER=1 MATERIAL=AL THICKNESS_MM=10.0
```

Conversion: `thickness_g_cm2 = DENSITY_G_CM3 × THICKNESS_MM / 10`. The same rule applies to
`DETECTOR THICKNESS_MM=`. SRTC uses the compendium density by default; add a `MATERIAL`
card with `DENSITY_G_CM3` only when you need to override that density. Do not combine
`THICKNESS_MM` and `THICKNESS_G_CM2` on one card.

---

## Outputs

With `-o`, results are written using the selected output stem, for example `results.out`,
`results_dose.out`, and `results_spectrum.out`. See the [User manual](user-manual.md) for details.

### Spectrum column conventions

Four commands write a spectrum column and three of them name it some variant of
*fluence*. They do **not** share a convention — read this table before dividing
anything by a bin width.

| Written by | File / section | Column | Convention |
|---|---|---|---|
| `dose-depth-curve --spectra` | `# SPECTRA` section | `fluence` | **differential**, `#/cm²/MeV/day` — already divided by the bin width |
| `hi-depth-sweep` | `flux_vs_depth.csv` | `fluence_per_cm2_day` | bin-integrated, per species |
| `hi-depth-sweep` | `let_vs_depth.csv` | `flux_per_cm2_day` | bin-integrated over the LET bin |
| `hi-depth-sweep` | `let_vs_depth.csv` | `integral_flux_above_per_cm2_day` | integral at or above the bin's **lower** edge |
| legacy `--spectrum-output` | `*_spectrum.csv` | `weighted_counts` | bin-integrated |

Getting the first row wrong is silent: the bins are log-spaced, so an extra division
by the width is a clean 1/E tilt — about 58× too high at 0.1 MeV and 0.02× at
500 MeV — rather than anything that reads as broken. Both this repository's plotting
scripts (the site-plot generators, kept outside this repository) and SPAR's importer
([SPAR_INTERFACE.md](SPAR_INTERFACE.md)) have made it.

The control that catches it: run a curve at essentially no shield (0 or 0.01 g/cm²)
and check the transmitted spectrum reproduces the incident one bin for bin.

### Legacy `--spectrum-output`

`output/spacecraft_stack_spectrum.csv`:

```csv
shield_depth_g_cm2,particle,bin_low_MeV,bin_high_MeV,weighted_counts
1,proton,0.1,0.111,...
1,neutron,0.1,0.111,...
```

For layered decks without a single depth parameter, the CLI `--depth-g-cm2` value (default 1.0)
is written in the first column as a label only.

### OLTARIS comparison (`compare-oltaris`)

Written to `tests/comparisons/oltaris/1d/` (default):

| File | Content |
|------|---------|
| `dose_comparison.csv` | OLTARIS vs SRTC dose, ratio, peak energies, MC dose standard deviation |
| `particle_spectra.csv` | All depths, protons + neutrons |
| `spectrum_{depth}gcm2.csv` | Per-depth spectrum |

`rust_mc_dose_std_dev_rad` is the absolute standard deviation of the SRTC dose estimate in rad/day.

`compare-oltaris` options:

| Option | Default |
|--------|---------|
| `--config` | `examples/fwd_transport/oltaris_al_si.toml` |
| `--depths` | `test_spectrums/350x350x53deg_Dose_vs_Depth.csv` |
| `--spectra-dir` | `test_spectrums` |
| `--histories` | `100000` |
| `--seed` | `1` |
| `--output` | `tests/comparisons/oltaris/1d` |

---

## Machine-readable outputs

Two outputs exist for programs rather than people. Both carry a `schema`
field; a field is only ever added to a schema, and the number changes if an
existing field changes meaning. The [Python package](python/README.md) reads
both.

### `srtc info`

```bash
srtc info [--data-dir data/processed/jendl-5] [--no-materials]
```

Prints one JSON object (schema `srtc.info/1`): `srtc_version`, `srtc_commit`,
compiled `features`, the `schemas` this build writes, the material catalogue
(`materials`: id, name, slug, density) and `material_aliases` — every name the
engine resolves, after normalisation, mapped to its material id. With
`--data-dir`, `library.multigroup_material_ids` lists the materials that
library holds for 3D transport (`null` if it cannot be read).

### `srtc detector-report --json <file>`

Alongside the text report, writes the same run as JSON (schema
`srtc.detector_report/1`):

| Field | Content |
|---|---|
| `groups` | the coupled energy mesh: `energy_mev` (centres), `lower_mev`, `upper_mev`, and `blocks` — the half-open group range of each species |
| `response` | the silicon response the run was scored with: `mev_cm2_per_g` per group, and `areal_g_cm2` |
| `detectors` | `id`, `name`, `position_cm` of every point detector |
| `sources` | `label`, `particle`, `region_id` of every source |
| `scores` | one entry per (detector, source): `score_mev_per_g`, the adjoint score per birth group, and `score_var`, its variance per group; `photon_made_mev_per_g` and `photon_made_var`, the same for electrons that photons set moving, which are not in the score |
| `adjoint_neutrons` | whether neutrons were transported (off by default; `--adjoint-neutrons`). If `false`, the neutron block of every score and of the response is 0 because nothing was calculated |
| `warnings`, `neutron_advice` | caveats for people, and the shielding (10th percentile, minimum, mean g/cm²) seen from each detector with a proton source |
| `rad_per_mev_per_g` | conversion from the score's unit to rad |

`score[g]` is the dose contribution of the particles arriving at the detector
in group `g`. Its sum times `rad_per_mev_per_g` is the dose in the text report.
`(score[g] + photon_made[g]) / response[g]` is the fluence in group `g` (per cm²,
integrated over the group), over which any other response can be folded without
a new run. Photon-made electrons are kept out of the dose because the photon
groups' kerma already holds their energy; in the `srtc mc3d` tally they are
`adjoint_spectrum_photon_made`, beside `adjoint_spectrum`.

## External spectrum CSV format

Used by OLTARIS test files and optional `SPECTRUM=path.csv`:

```csv
"Energy (EU*)","Particle = proton_Depth in aluminum = 0"
0.1040279,13773110
...
```

Two columns: energy (MeV), differential flux. Header row is skipped automatically if present.

The deck reader accepts comma- and whitespace-separated columns. The web viewer's
**Load CSV** goes further: it opens an import prompt where the delimiter (comma, tab,
space, semicolon, any whitespace, or auto-detect) and the file's convention (flux vs
fluence, differential vs integral-above, and a flux's time base) are declared and
validated before the points are accepted — see the viewer guide, §4.

---

## Heavy-ion tracking cut

`TRANSPORT ION_EMIN_MEV_PER_NUCLEON=<MeV/u>` (alias `ION_EMIN_MEV_U`, default **10**)
drops ions below that kinetic energy **per nucleon** from transport and from every LET
tally. Applies to ions with A ≥ 2; protons keep `EMIN_MEV`.

It is a transport cut, not a tally filter — the ion leaves the state rather than being
ground down to the floor and discarded at scoring. An ion below it has a residual range
too small to cross anything (Fe-56 at 10 MeV/u: ~0.03 g/cm²) but a very high LET, so
without the cut those stopped-in-place tracks pile into the top of the LET spectrum,
where SEE rate integrals are most sensitive. 10 MeV/u is CREME96's convention.

```text
TRANSPORT METHOD=RAYTRACE ION_EMIN_MEV_PER_NUCLEON=10
```

---

## Response kernels (`export-kernel`)

Writes the transport **operator** rather than one answer, so a consumer can fold an
arbitrary source spectrum with a matrix multiply. Full format and rationale in
[RESPONSE_KERNEL.md](RESPONSE_KERNEL.md).

```bash
srtc export-kernel \
  --spectrum-csv <proton spectrum.csv> \
  --environment <bon2020-or-creme96 file> \
  --material AL --depths-g-cm2 0,1,2,5,10,20,50,100 \
  --histories-per-bin 5000 --out kernel.h5
```

Either leg may be omitted. The proton half is an `[depth][E_in][E_out]` response
matrix from the 1D forward MC; the heavy-ion half is an exit-energy/survival
transmission table from the deterministic engine, which is all an ion needs there
because that engine discards ion reaction products (attenuation uses the Geant4 ion
cross sections; the 1D MC's fragments are not in the kernel).

| Option | Default | Description |
|--------|---------|-------------|
| `--spectrum-csv` | — | proton source; sets the energy axis, not the answer |
| `--unit` | `PER_DAY_CM2_MEV` | flux unit card for that CSV |
| `--environment` | — | heavy-ion environment file |
| `--format`, `--species` | detected / all | as `hi-depth-sweep` |
| `--material` | `AL` | shield |
| `--depths-g-cm2` | 21-point ladder, 0–100 | shield depths |
| `--ion-min-energy-mev-per-nucleon` | `10` | heavy-ion tally cut |
| `--detector-material`, `--detector-thickness-cm` | `SI`, `0.01` | scoring slab |
| `--histories-per-bin` | `5000` (global) | **per source bin**, and each column carries its own statistics |
| `--out` | (required) | HDF5 path |

---

## Heavy-ion (GCR) environment files

`srtc hi-environment`, `srtc hi-depth-sweep` and `srtc dose-depth-curve
--hi-environment` all read the same two formats, **detected from the file's content**
(override with `--format oltaris|creme96`):

| Format | Recognised by | Energy axis | Flux units as written |
|---|---|---|---|
| OLTARIS **BON2020** | `… array dimensions and data` header cards | MeV/amu | #/(cm²·day·EU\*) |
| **CREME96** | anything else | MeV/nucleon | #/(m²·s·sr·MeV/nuc) |

Both are converted to SRTC's native **#/(cm²·day·MeV) against total ion MeV** — the
per-nucleon axis is multiplied by A and the differential divided by A. A CREME96 flux
additionally picks up 4π sr × 1e-4 (m²→cm²) × 86400 (s→day) ≈ 108.6; that assumption is
read from the file's header when it states different units and is always reported back
(`flux_note` in the JSON, and in the viewer's environment panel).

CREME96 files may be written either way:

```text
! Energy (MeV/nucleon)   Flux (#/m2-s-sr-MeV/nuc)
Z = 26                       # or a bare `26`, `Fe`, `Fe56`, `ION 26 56`
  1.000E+01  1.200E-05
  1.000E+02  5.200E-05
```

```text
# Energy   H       He      Fe
1.0e1  1.0e-1  1.0e-2  1.0e-6
```

Data rows before any species header are an error, not a guess. CREME96 tabulates per
**element**, so each Z transports as its most abundant isotope (Z=26 → Fe-56, Z=28 →
Ni-58). `test_spectrums/creme96/format_example.flx` is a runnable layout example —
illustrative numbers, not a physics reference.

---

## Physics data directory

Runtime loads HDF5 libraries from `physics.data_dir` (default: `data/processed/`):

| File | Role |
|------|------|
| `materials.h5` | Compendium definitions |
| `em_stopping.h5` | Stopping powers (from `data/reference/stopping`) |
| `em_photon.h5` | Photon interaction partials |
| `hadronic.h5` | Reaction σ, products, MF6 law rows; Geant4 p/n tables above 200 MeV and ion reaction tables (~165 MB) |
| `fragmentation.h5` | Analytic heavy-ion fallback parameters (only where no table exists) |
| `index.toml` | Library index |

Built automatically by `cargo build` from seed tables that are not physics; build a real
(evaluated) library with `./scripts/fetch_physics_data.sh` and point runs at
`data/processed/jendl-5`. Data sources and refresh: [user manual §8](user-manual.md#8-physics-data).
`cargo build` output: see `data/README.md`. Gitignored. Requires
`libhdf5-dev`. Set `SRTC_SKIP_DATA_BUILD=1` to skip regeneration.
