# Capabilities by Command

This page walks through each user-facing capability: what it does, the program flow, inputs,
outputs, and known caveats.

---

## 1. Single-case transport (`run`)

### Purpose

Transport a primary spectrum through shielding into a detector slab. Report total dose plus
proton/neutron/electron/photon dose components, proton spectrum peak, and optionally write full
transmitted spectra.

### Example

```bash
cargo run --bin srtc -- run examples/fwd_transport/spacecraft_stack.deck \
  --histories 100000 --seed 1 \
  --spectrum-output output/stack_spectrum.csv
```

### Flow

1. **Parse config** — TOML or deck → `SimulationConfig`.
2. **Load physics** — `PhysicsTables::load(data_dir)`.
3. **Build source** — file CSV, inline `SPECTRUM` block, differential or integral.
4. **Build layer stack** — either one slab at `--depth-g-cm2` or ordered `LAYER` cards.
5. **Loop histories** — sample primary, transport, tally.
6. **Print** — total dose, per-particle dose components, proton peak, history count.
7. **Optional** — write spectrum CSV with proton, neutron, electron, photon, and total rows.

### When to use

- Spacecraft stack studies with steel / Al / PE ordering.
- Single-depth Al slab runs matching OLTARIS geometry (with TOML + `--depth-g-cm2`).
- Quick sensitivity studies varying `--histories` and `--seed`.

### Caveats

- Layered decks ignore `--depth-g-cm2` for shielding (only affects spectrum CSV label).
- Low history counts give noisy spectra; use ≥ 10⁵ for stable dose ratios.

---

## 2. OLTARIS benchmark (`compare-oltaris`)

### Purpose

Sweep aluminum shield depth against NASA OLTARIS reference dose and proton peak energy.

### Example

```bash
cargo run --bin srtc -- compare-oltaris --histories 100000 --seed 1
```

### Flow

1. Load `examples/fwd_transport/oltaris_al_si.toml` (default).
2. Read depth list from `test_spectrums/350x350x53deg_Dose_vs_Depth.csv`.
3. For each depth > 0:
   - Run transport with `shield_depth_g_cm2 = depth`.
   - Load matching OLTARIS proton spectrum for peak comparison (if file exists).
   - Append rows to `dose_comparison.csv` and `particle_spectra.csv`.
   - Write `spectrum_{depth}gcm2.csv`.
4. Print formatted table to stdout.

### Outputs

- **Dose ratio** — SRTC rad/day divided by OLTARIS dose converted to rad/day.
- **Peak energy** — highest bin in transmitted proton spectrum vs OLTARIS spectrum peak.
- **Particle-resolved dose and spectra** — proton, neutron, electron, photon, and total rows/columns.

### When to use

- Regression testing after physics or normalization changes.
- Validating that dose normalization (1 cm² Si slab mass) is correct.

### Caveats

- Agreement is approximate until production σ and secondary models are in place.
- OLTARIS uses its own physics list; exact peak energy match is not expected at all depths.

---

## 3. OLTARIS BON2020 heavy-ion transport (`compare-oltaris-hi`)

### Purpose

Compare 1D forward Monte Carlo transport of the OLTARIS GCR-style heavy-ion boundary flux
through aluminum against OLTARIS transmitted flux spectra at depth (0.1–20 g/cm²).

Reference spectra live in `test_spectrums/oltaris_bon2020_hi/spectrums/` (copied from
`OLTARIS_BON2020_Transport/OLTARIS_Spectrums/` at repo root).

### Example

```bash
cargo run --release -- compare-oltaris-hi --histories 5000 --seed 1
# Optional space-environment incidence (cosine-weighted slab or blended 4π):
cargo run --release -- compare-oltaris-hi --histories 5000 --transport-geometry infinite-slab
```

### Flow

1. Parse `hi_flux_boundary.dat` as a multi-species primary source (59 OLTARIS isotopes;
   muons/pions/positrons skipped).
2. For each reference depth file, run forward MC through an Al slab of matching areal density
   (`--transport-geometry straight-ahead` default; `infinite-slab` or `spherical-4pi` for
   oblique incidence via path-length cosθ sampling).
3. Score transmitted spectra on a 125-bin log grid (0.01–1e8 MeV) for every species OLTARIS
   names — populated in the boundary flux or not — plus d, t, ³He and α, which reactions in
   the shield make but BON2020 carries no boundary flux for (they used to read as zero).
4. Compare trapezoidal integrals [#/(cm²·day)] species-by-species against OLTARIS.
5. Write `oltaris_hi_flux_comparison.csv`, `.md`, and per-depth `srtc_spectrum_*.csv`.

### When to use

- Debugging heavy-ion transport, fragmentation, and secondary production vs OLTARIS.
- Regression after stopping-power, hadronic, or normalization changes.

### Caveats

- Default geometry is straight-ahead 1D (no lateral scattering); use `--transport-geometry
  infinite-slab` or `spherical-4pi` for oblique path-length sampling in a space environment.
- Ion reactions use the Geant4 ion tables (`data/reference/ion_frag`: cross sections, light
  products, projectile fragments) and protons/neutrons above 200 MeV the Geant4 hadron tables
  (`data/reference/hadron_he`). Light ions (²H, ³H, ³He) are still under-produced at depth;
  current per-species ratios are in [VALIDATION.md](VALIDATION.md) (committed run:
  `tests/comparisons/oltaris_hi_1d`).
- OLTARIS uses HZETRN-family transport; exact agreement is not expected at all depths/species.
- Low statistics on rare fragments require high `--histories` counts.

---

## 4. IRENE/Shield2Dose benchmark (`compare-shield2dose`)

### Purpose

Run SRTC against IRENE AP9/AE9 fluence exports and Shield2Dose accumulated-dose files for the
same aluminum shield depths.

### Example

```bash
cargo run --bin srtc -- compare-shield2dose \
  --export-dir test_spectrums/350x350x53_export \
  --transport-geometry spherical_4pi \
  --histories 100000 --seed 1 --jobs 48
```

### Flow

1. Read AP9 proton and AE9 electron IRENE mean fluence interval exports.
2. Read matching Shield2Dose accumulated dose interval exports.
3. Convert aluminum thickness from `mm` to `g/cm²` using 2.6989 g/cm³.
4. Run SRTC at each matching depth with an inline source spectrum and `SPHERICAL_4PI`
   electron angular correction. Depths run in parallel (`--jobs N`, default CPU count capped at 96).
5. Write `shield2dose_comparison.csv` and print a compact error table.

### Outputs

- `abs_error_rad` — `srtc_rad - shield2dose_rad`.
- `rel_error_vs_shield2dose_pct` — absolute error divided by Shield2Dose dose.
- `srtc_std_dev_rad` — Monte Carlo standard deviation of SRTC dose.
- `srtc_rel_std_dev_pct` — SRTC standard deviation divided by SRTC dose.

### Caveats

- This is still an approximate 1D radial response, not full 3D electron condensed-history
  transport.
- Use `--transport-geometry straight_ahead` or `--transport-geometry infinite_slab` to compare
  geometry assumptions with the same AP9/AE9 source spectra.
- Large thick-shield proton and electron discrepancies still indicate physics model gaps, not just
  Monte Carlo noise.

---

## 5. Layered spacecraft shielding

### Purpose

Model sequential shield materials with explicit entry order (e.g. structure, tank wall, MLI/HBD).

### Example deck

`examples/fwd_transport/spacecraft_stack.deck` — steel → Al → PE with inline GCR-like proton spectrum.

### Flow

1. Deck parser reads `LAYER ORDER=n` cards and sorts by `ORDER`.
2. Transport starts in layer 1; particles step and react until exiting each layer.
3. Secondaries continue in the layer where the reaction occurred.
4. Transmitted protons/neutrons/electrons/photons scored after exiting the last layer.
5. All transmitted particles deposit dose in the Si detector.

```text
Space → [ORDER=1 STEEL] → [ORDER=2 AL] → [ORDER=3 PE] → [Si detector]
```

### When to use

- Trade studies on material ordering and thickness.
- Neutron production in hydrogenous layers behind high-Z structure.

### Caveats

- Material names map to effective compositions (SS ≈ Fe, PE ≈ C).
- No bond/ovelap geometry; layers are abutting slabs in areal density only.

---

## 6. Inline and integral spectra

### Purpose

Keep the entire problem definition in one deck without external spectrum files.

### Differential (log-linear sampling)

- Points define φ(E) between energies.
- MC samples uniformly in log(E) within each interval.
- Weight includes interval Jacobian and interpolated flux.

### Integral

- Points define cumulative I(E) (protons or electrons).
- Converted to differential bins before sampling.
- Useful when the environment model provides integral fluence vs energy.

### Flow

```text
SPECTRUM block → SpectrumPoint list → (optional integral→differential)
                 → Spectrum::sample_linear_bin → primary Particle
```

### Caveats

- Integral points should be monotonic decreasing in cumulative flux.
- Very sparse spectra need enough intervals for stable MC convergence.

---

## 7. Transmitted particle spectra

### Purpose

Record energy distributions of protons, neutrons, electrons, and photons exiting the shield stack
(or slab), plus summed all-particle spectrum rows.

### Scoring

- 96 log-spaced bins from 0.1 to 1747.5 MeV.
- Weighted by particle history weight (preserves differential flux units).
- Written per run or aggregated over OLTARIS depth sweep.

### Flow

```text
Particle exits all layers → match kind (p/n/e-/photon)
                         → SpectrumTally::score(E, weight)
                         → CSV rows with shield_depth_g_cm2 label
```

### When to use

- Compare spectral hardness behind shielding.
- Separate primary proton attenuation from neutron buildup.

### Caveats

- Secondary angular distribution not modeled; 1D forward transmission only.
- The summed spectrum is useful for quick debugging, but particle-resolved rows should be used
  when diagnosing a specific process.

---

## 8. Physics data pipeline (`data`)

### Purpose

Download, parse, and normalize external libraries into multi-file HDF5 under
`data/processed/`. `cargo build` runs the same pipeline via `build.rs`; `srtc data process`
is the manual equivalent.

### Subcommands

| Command | Action |
|---------|--------|
| `data fetch` | Download enabled sources from manifest to `data/cache/` |
| `data process` | Parse cached files → HDF5 libraries in `data/processed/` |
| `data inspect` | Print stopping power and σ at sample energies |

### Flow (process)

```text
manifest → bootstrap from data/xs_sample/
         → overlay enabled sources (NIST, XCOM, TENDL, JENDL)
         → synthesize all compendium materials
         → stopping from data/reference/stopping (no material borrows another's)
         → p/n above 200 MeV from data/reference/hadron_he, ions from data/reference/ion_frag
         → write materials.h5, em_stopping.h5, em_photon.h5, hadronic.h5, fragmentation.h5
```

Set `SRTC_SKIP_DATA_BUILD=1` to skip `build.rs` regeneration when libraries already exist.
Requires system `libhdf5-dev`.

### When to use

- Moving from fixture tables to evaluated NIST/TENDL/JENDL data.
- Inspecting processed tables before long transport runs.

### Caveats

- Default manifest sources are **disabled** until URLs and checksums are configured.
- ENDF parser is MVP scope (MF/MT σ only, not full secondary laws).
- Point `physics.data_dir` at `data/processed/` (default after `cargo build`).

---

## 9. Analytic heavy-ion fallback

### Purpose

Provide non-zero reaction cross sections when no table covers a projectile/target pair.
Since 2026-11-28 that is rare: protons and neutrons have evaluated data below 200 MeV and
Geant4 tables above, and d, t, ³He, ⁴He and one isotope of each Z = 3–28 have Geant4 ion
tables (other isotopes read the same-Z table at equal energy per nucleon). Before that the
fallback handled every proton above 200 MeV and every ion reaction.

### Flow

```text
total_sigma_mass_cm2_g:
  if tabulated σ sum > 0 → use tables
  else if light ion     → Tripathi total σ
  else                  → 0

sample_reaction:
  if no channels → approximate_fragment_yields (heavy ions)
```

### When to use

- Automatically active when reaction tables are incomplete.
- Future: explicit model selection in deck/TOML.

### Caveats

- Fragmentation yields are placeholders, not validated NUCFRG/EPAX — reached only for
  ions beyond Z = 28 or pairs with no table.

---

## 10. Spherical 4π benchmark (`compare-spherical-4pi`) — requires `geometry_3d`

### Purpose

Compare **Shield2Dose** (AE9 electrons), **OLTARIS** (350 km protons), and **OLTARIS BON2020**
heavy-ion transmitted flux against SRTC **1D Spherical4Pi** forward transport and **3D CSG
adjoint Monte Carlo** in a solid aluminum spherical shell with a central point detector.

### Example

```bash
cargo run --release --features geometry_3d -- compare-spherical-4pi \
    --histories-per-bin 5000 --mc3d-histories 10000 --jobs 4
```

Use `--all-depths` for all 24 Shield2Dose electron depths (default: 5-point summary).

### Flow

1. Load IRENE AE9 export and OLTARIS proton dose-vs-depth CSV.
2. **1D:** `TransportEngine` with `TransportGeometry::Spherical4Pi` at each depth.
3. **3D:** `build_spherical_al_shell_geometry` → `WorkflowRunner` pure adjoint →
   `SourceSpectrum::from_irene_fluence`, isotropic launch from central detector.
4. **HI:** OLTARIS HI flux integrals via 1D only (3D multigroup has no full HI species set).
5. Write `tests/comparisons/spherical_4pi/spherical_4pi_compare.{csv,md}`.

See [mc3d-3d-transport.md](mc3d-3d-transport.md) for geometry layout and program flow diagrams.

### Caveats

- 3D column is **adjoint multigroup MC**, not forward 3D MC.
- Proton agreement is good at operational depths (~10 g/cm² Al); thin shields and electrons
  still diverge.
- HI rows have no 3D column.

---

## 11. Transport mode comparison (`compare-transport-modes`) — requires `geometry_3d`

### Purpose

At each Shield2Dose aluminum depth, compare two SRTC methods on the same IRENE 350 km spectra:

1. **1D forward Monte Carlo** (`TransportEngine`)
2. **3D adjoint CSG MC** (slab stack or spherical shell, depending on `--transport-geometry`)

### Example

```bash
cargo run --release --features geometry_3d -- compare-transport-modes \
    --transport-geometry spherical_4pi \
    --mc3d-histories 5000 --jobs 4
```

### Outputs

`tests/comparisons/transport_modes/transport_modes_compare.{csv,md}` with percent differences
3D vs forward and adjoint MG vs forward.

---

## Capability matrix

| Capability | Command / input | Primary output |
|------------|-----------------|----------------|
| Single slab dose | `run` + TOML + `--depth-g-cm2` | dose, proton peak |
| Layer stack dose | `run` + `.deck` with `LAYER` | dose, proton peak |
| Transmitted spectra | `run --spectrum-output` | p/n/e-/photon + total CSV |
| OLTARIS validation | `compare-oltaris` | dose_comparison.csv |
| Spherical 4π 1D+3D | `compare-spherical-4pi` (feature) | spherical_4pi_compare.csv |
| Transport mode triplet | `compare-transport-modes` (feature) | transport_modes_compare.csv |
| Inline spectrum | `.deck` `SPECTRUM` block | (same as run) |
| Integral spectrum | `FORM=INTEGRAL` | (same as run) |
| Production data | `cargo build` or `data process` | HDF5 libraries in `data/processed/` |
| Neutron secondaries | automatic in transport | neutron spectrum rows |
