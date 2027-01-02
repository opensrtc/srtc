# Ray-trace sectoring transport

Ray-trace mode is a **deterministic** alternative to Monte Carlo for a point
detector in a shielded geometry. Rays are cast over 4π with uniform azimuth and
cosine (μ) polar spacing; each ray's ordered material segments are traced, and the
deck's `SPECTRUM` sources are transported along them with **each material's own**
range, removal and secondary-production tables, built once per run for every
material in the scene. The detector dose and transmitted spectra are the
solid-angle average over the fan. Method, physics and measured agreement:
[RAYTRACE_DETERMINISTIC.md](RAYTRACE_DETERMINISTIC.md).

Requires `PHYSICS DATA_DIR=` pointing at a physics library that holds every
material the rays cross; the run is refused otherwise (see
[Materials that are not built](user-manual.md#materials-that-are-not-built)). A dose-depth curve is optional
and only a cross-check: until 2026-11-27 the dose *was* a curve lookup at each
ray's total areal depth, which read every material as aluminium of equal g/cm².

See also: [examples/raytrace/README.md](../examples/raytrace/README.md) for
worked deck files.

---

## CLI

```bash
cargo run --features geometry_3d -- raytrace \
  -i examples/raytrace/spherical_al.deck \
  -o output/raytrace/spherical.csv
```

A deck with `TRANSPORT METHOD=RAYTRACE` can also be run through the primary
`-i` / `-o` interface; the `raytrace` subcommand is equivalent.

### Output CSV

| Column | Description |
|--------|-------------|
| `dose_rad_day` | Solid-angle-averaged dose [rad/day], per-material deterministic transport |
| `dose_unit` | Always `rad/day` (internal convention) |
| `n_rays`, `mean_depth_g_cm2`, `min_depth_g_cm2`, `max_depth_g_cm2` | Ray path statistics |
| `n_azimuth`, `n_polar` | Grid resolution |
| `geometry` | `Sphere`, `SlabStack`, `LayeredStack`, `Cube`, `Csg`, or `Mcnp` |
| `method` | `deterministic` |
| `curve_dose_rad_day` | Curve lookup on the same rays (cross-check; empty without a curve) |
| `curve_depth_unit`, `curve_dose_unit` | Labels from the curve's CSV header |
| `dose_proton` … `dose_neutron`, `dose_ion` | Per-species dose (ions summed) |
| `unique_paths` | Distinct material stacks actually propagated |
| `frac_below_1mm_al`, `min_al_equiv_mm`, `p05_al_equiv_mm`, `p50_al_equiv_mm`, `mean_al_equiv_mm` | Shielding-distribution summary (aluminium-equivalent mm, for reporting only) |
| `mixed_shield_dose_share` | Share of the dose that electrons deliver through layers of light and heavy materials, whose order this engine does not see; above 0.1 the run warns and the 3D adjoint should be used (`docs/RAYTRACE_DETERMINISTIC.md`) |

Sidecars beside the output: `.spectra.csv` (transmitted spectra per species),
`.let.csv` (silicon LET spectrum, when anything charged arrives) and
`.thickness.csv` (the solid-angle thickness distribution).

---

### Materials

Every cell must have a material before a run starts. `srtc raytrace`, `srtc mc3d` and
`srtc detector-report` refuse a deck with a material number nothing defines and name each
such cell. A cell is empty space only if its card says material `0`; the command warns
before it runs and lists those cells, leaving out the space around the model. See
[mcnp-geometry.md](mcnp-geometry.md#materials-and-void).

## Deck cards

### `RAYTRACE`

Sector grid, geometry model, output mode and (optional) cross-check curve.

```text
RAYTRACE N_AZIMUTH=180 N_POLAR=90 GEOMETRY=SPHERE CURVE=AL_PROTON
```

| Field | Default | Meaning |
|-------|---------|---------|
| `N_AZIMUTH` / `AZIMUTH` | 180 | Number of azimuth bins |
| `N_POLAR` / `POLAR` | 90 | Number of polar (μ) bins |
| `GEOMETRY` | `SPHERE` | `SPHERE`, `SLAB_STACK`, `LAYERED_STACK`, `CUBE`, `CSG`, `MCNP` |
| `DOSE_CURVE` | — | Path to a dose-depth CSV (cross-check only) |
| `CURVE` / `CURVE_NAME` | — | Named cross-check curve (see `RAYTRACE_CURVE`) |
| `DEPTH_UNIT` | g/cm² | `MM` when CSV has no header and depths are mm |
| `INTERP` | linear | `LOG` / `LOG_LOG` for log-log interpolation of the curve |
| `DETECTOR_X`, `DETECTOR_Y`, `DETECTOR_Z` | 0 | Detector origin [cm] |
| `DETECTOR_NORMAL_X`, `_Y`, `_Z` | unset | Normal of a **flat** detector layer (a solar cell, a film). Each ray then crosses `DETECTOR THICKNESS_CM` / \|cos θ\| of detector, θ being its angle to the normal. Unset: a compact detector, one thickness in every direction. Matters only for particles that stop in the detector; see `docs/PLASMA_SPECTRA.md` |
| `SOURCE_EXTENT_CM` | 50 | Outer radius for CSG sphere builds |

Neither `DOSE_CURVE=path` nor `CURVE=name` is required: without one the
`curve_dose_rad_day` column is simply empty. When both are present, `CURVE` takes
precedence. `DETERMINISTIC=1` is accepted and redundant (every mode is deterministic).

### Spectrum mode

Fan-averaged transmitted spectra at the detector, from the same per-material
deterministic transport as dose mode (`docs/RAYTRACE_DETERMINISTIC.md`): the
deck's `SPECTRUM` source blocks are carried along every ray through each
material segment with that material's own range, removal and secondary tables,
and the transmitted spectra are averaged over the ray solid angles,
`S(E) = Σᵢ wᵢ · Sᵢ(E)`.

```text
SPECTRUM PARTICLE=PROTON
  ...
END_SPECTRUM
RAYTRACE MODE=SPECTRUM SPECTRUM_PARTICLE=PROTON GEOMETRY=SPHERE
```

| Field | Meaning |
|-------|---------|
| `MODE` / `RAYTRACE_MODE` | `DOSE` (default) or `SPECTRUM` |
| `SPECTRUM_PARTICLE` / `SPECTRUM=proton` | Write only this species (default: every species that arrives, ions included) |

Output CSV columns: `particle`, `bin_low_MeV`, `bin_high_MeV`, `fluence`, plus
the ray-fan statistics on each row. The dose row, LET spectrum and thickness
distribution are written beside it (`.dose.csv`, `.let.csv`, `.thickness.csv`).

Until 2026-11-28 spectrum mode instead read a precomputed spectrum-vs-depth
table (`SPECTRUM_CURVE`, `SPECTRUM_FILE`, `RAYTRACE_SPECTRUM`, normally made in
aluminium) at each ray's **total** areal depth, which treats every material in
the scene as the table's material. Those fields are still accepted but no longer
used; a run that sets them says so.

### `RAYTRACE_CURVE`

Register a named dose-depth curve for the `curve_dose_rad_day` cross-check
(different materials, particles, or environments). The curve never sets the dose:
it is read at each ray's **total** areal depth, so it treats every material as the
curve's own.

```text
RAYTRACE_CURVE NAME=AL_PROTON FILE=curves/ap9_proton_al.csv
RAYTRACE_CURVE NAME=AL_ELECTRON FILE=curves/ae9_electron_al.csv
RAYTRACE N_AZIMUTH=180 N_POLAR=90 CURVE=AL_PROTON GEOMETRY=SPHERE
```

Curve names are case-insensitive. Paths are relative to the deck file directory.

---

## Dose-depth CSV format

### Units header (recommended)

The **first non-comment line** is a read-only units/metadata header with two
comma- or whitespace-separated column labels. Data rows follow.

```csv
depth (mm Aluminum), dose (Gy)
0.0,1.0e-3
1.0,5.0e-4
2.0,2.5e-4
```

#### Depth column syntax

Recognized depth labels (case-insensitive, parentheses optional):

| Example header | Interpretation |
|----------------|----------------|
| `depth (g/cm²)` | Areal density [g/cm²], used directly |
| `depth (mm Aluminum)` | Al thickness [mm] → g/cm² via ρ/10 |
| `depth (mm Al)` | Same as mm Aluminum |
| `depth (mm)` | mm with default Al density |
| `depth_g_cm2` | Legacy: g/cm² |
| `depth_mm` | Legacy: mm with default density |

mm → g/cm² conversion:

```text
depth_g_cm2 = depth_mm × ρ_g_cm3 / 10
```

Default ρ is the Al compendium value (2.699 g/cm³). Override with
`MATERIAL NAME=AL DENSITY_G_CM3=2.7` in the deck.

#### Dose column syntax

| Example header | Conversion to internal rad/day |
|----------------|-------------------------------|
| `dose (rad/day)` | none |
| `dose (rad)` | none (same scale) |
| `dose (Gy)` | × 100 (1 Gy = 100 rad) |
| `dose_rad_day` | legacy, no conversion |
| `dose_gy` | × 100 |

Ray-trace output and interpolation always use **rad/day** internally.

### Backward compatibility

Files **without** a units header are parsed as numeric rows with:

- depth in **g/cm²** (or mm when `RAYTRACE DEPTH_UNIT=MM`)
- dose in **rad/day**

Legacy column-name headers (`depth_g_cm2,dose_rad_day`) are skipped automatically.

Shield2Dose export format (`# Shielding depths (mm):` …) remains supported.

---

## Geometry models

| `GEOMETRY` | Use case |
|------------|----------|
| `SPHERE` | Concentric shell; detector at centre sees constant chord depth |
| `SLAB_STACK` | 1-D layer stack; slant depth scaled by 1/|cos θ| |
| `LAYERED_STACK` | Multi-material layer stack (same slant rules as `SLAB_STACK`) |
| `CUBE` | Cubic block centered on detector; analytic slant depth τ = ρ·min(h/|n̂_x|, h/|n̂_y|, h/|n̂_z|) |
| `CSG` | 3D spherical Al shell via CSG ray trace (`geometry_3d` feature) |
| `MCNP` | MCNP cell/surface CSG from deck (`MCNP_GEOMETRY`, `SURFACES`/`CELLS`); see [mcnp-geometry.md](mcnp-geometry.md) |

### Multi-material path depth

Each `SHIELD` / `LAYER` card contributes a face-normal areal thickness [g/cm²].
Ray tracing returns a [`RayPathDepth`](../src/raytrace/path.rs) with per-material
segments and total τ. Slab and layered stacks scale each layer by 1/|μ| (μ = cos θ
relative to +z). Spherical shells sum layer thicknesses (constant for all rays).
Single-material cubes use the analytic slant formula; multi-layer cubes use a
z-stacked model (see `cube_layered_z_path`).

Implementation: `src/raytrace/path.rs`, `src/raytrace/runner.rs`.
Verified in `tests/raytrace_multi_material.rs`.

---

### Cube analytic thickness

A cube of half-width `h = L/2` [cm] and uniform density ρ [g/cm³] is centered on
the detector. For an outward unit direction n̂ = (sin θ cos φ, sin θ sin φ, cos θ)
the path to the first face exit is

```text
t(θ, φ) = min( h/|sin θ cos φ|, h/|sin θ sin φ|, h/|cos θ| )
τ(θ, φ) = ρ · t                     [g/cm²]
```

At face-normal directions (±x, ±y, ±z), τ = ρh — the minimum. Along body
diagonals, τ = ρh√3 — the maximum. The solid-angle distribution of τ is **not
uniform**: it peaks at τ = ρh because face-normal directions occupy a finite
fraction of 4π (polar bins at μ = ±1 on the cosine grid), while oblique rays
spread τ over [ρh, ρh√3]. The weighted mean τ exceeds ρh.

Implementation: `src/raytrace/analytic.rs` (`cube_slant_thickness_g_cm2`,
`cube_thickness_histogram`). Verified in `tests/raytrace_cube_analytic.rs`.

---

## Related documentation

- [Input, output, and CLI](input-and-output.md) — general deck reference
- [3D Monte Carlo transport](mc3d-3d-transport.md) — CSG geometry feature
- [Validation reference](VALIDATION_REFERENCE.md) — Shield2Dose curve sources
