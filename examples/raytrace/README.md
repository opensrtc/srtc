# Ray-trace sectoring examples

Deterministic 4π ray grid (uniform azimuth, cosine polar spacing) from a point
detector. The deck's `SPECTRUM` sources are transported along each ray through its
own material segments with each material's own tables, then solid-angle averaged
(`docs/RAYTRACE_DETERMINISTIC.md`). Every deck needs a `SPECTRUM` block and a
`PHYSICS DATA_DIR=` library holding every material the rays cross.

A dose-depth curve is **optional** and only fills the `curve_dose_rad_day`
cross-check column (a lookup at each ray's total areal depth, which treats every
material as the curve's own). Until 2026-11-27 that lookup was the dose.

Full reference: **[Ray-trace transport](../../docs/raytrace.md)**.

| Deck | What it shows |
|------|---------------|
| `spherical_al.deck` | Al shell, AP9 protons; two registered curves |
| `cube_proton_spectrum.deck` | `MODE=SPECTRUM`: transmitted proton spectrum through a cube |
| `gcr_ion_let.deck` | GCR-like ions, dose plus silicon LET spectrum |
| `mcnp_layered.deck` | Two-material (Al/Cu) MCNP cell stack |

## Spectrum mode

```text
RAYTRACE MODE=SPECTRUM SPECTRUM_PARTICLE=PROTON GEOMETRY=CUBE
```

Writes the fan-averaged transmitted spectra (only `SPECTRUM_PARTICLE` when given)
from the same per-material engine; the dose row, LET and thickness go to
`.dose.csv` / `.let.csv` / `.thickness.csv` sidecars. `RAYTRACE_SPECTRUM` /
`SPECTRUM_CURVE` tables are accepted but ignored.

## Cross-check curves

### Single curve (inline path)

```text
RAYTRACE N_AZIMUTH=180 N_POLAR=90 GEOMETRY=SPHERE DOSE_CURVE=sample_curve.csv
TRANSPORT METHOD=RAYTRACE
```

### Multiple named curves

Define curves once, then select by name on the `RAYTRACE` card:

```text
RAYTRACE_CURVE NAME=AL_PROTON FILE=curves/ap9_proton_al.csv
RAYTRACE_CURVE NAME=AL_ELECTRON FILE=curves/ae9_electron_al.csv
RAYTRACE N_AZIMUTH=180 N_POLAR=90 GEOMETRY=SPHERE CURVE=AL_PROTON
TRANSPORT METHOD=RAYTRACE
```

| Card | Field | Description |
|------|-------|-------------|
| `RAYTRACE_CURVE` | `NAME` | Curve identifier (case-insensitive) |
| `RAYTRACE_CURVE` | `FILE` | Path to CSV (relative to deck directory) |
| `RAYTRACE` | `CURVE` | Named curve from `RAYTRACE_CURVE` |
| `RAYTRACE` | `DOSE_CURVE` | Direct path to CSV (alternative to `CURVE`) |

## Dose-depth CSV format

First line is a **read-only units header** (not interpolated). Following lines
are numeric depth/dose pairs.

```csv
depth (mm Aluminum), dose (Gy)
0.0,1.0e-3
1.0,5.0e-4
2.0,2.5e-4
```

Supported depth units in the header:

| Header text | Conversion |
|-------------|------------|
| `g/cm²`, `g/cm2` | Used directly |
| `mm Aluminum`, `mm Al` | mm × Al density / 10 → g/cm² (default ρ = 2.699 g/cm³, overridable via `MATERIAL DENSITY_G_CM3=`) |
| `mm` | Same as mm Al with default shield density |

Supported dose units:

| Header text | Internal storage |
|-------------|------------------|
| `rad/day`, `rad` | rad/day (no conversion) |
| `Gy`, `gray` | × 100 → rad/day (1 Gy = 100 rad) |

**Backward compatibility:** CSV files without a units header are treated as
g/cm² depth and rad/day dose. Legacy column names (`depth_g_cm2,dose_rad_day`) are
still accepted. Deck `DEPTH_UNIT=MM` applies when no header is present.


## Cube analytic slant depth (`GEOMETRY=CUBE`)

A cubic Al block centered on the detector uses closed-form path length to the first
face exit. With half-width `h` [cm] and density ρ [g/cm³], outward direction n̂ gives
τ(θ, φ) = ρ · min(h/|n̂_x|, h/|n̂_y|, h/|n̂_z|) [g/cm²]. Face-normal rays give τ = ρh;
body diagonals reach τ = ρh√3. The solid-angle distribution of τ peaks at ρh (see
[Ray-trace transport](../../docs/raytrace.md#cube-analytic-thickness)).

Example: `cube_3d_parity.deck` (ray-trace vs 3D MC cube).

## MCNP CSG geometry (`GEOMETRY=MCNP`)

Cartesian cell/surface definitions (RPP cube, layered planes, etc.) via
`MCNP_GEOMETRY`, `SURFACES`, or `CELLS` deck cards. See
[MCNP geometry](../../docs/mcnp-geometry.md).

Examples: `mcnp_cube.deck`, `mcnp_layered.deck`.

## RAYTRACE card fields

| Field | Default | Description |
|-------|---------|-------------|
| `N_AZIMUTH` | 180 | Azimuth bins (uniform φ) |
| `N_POLAR` | 90 | Polar bins (uniform μ = cos θ) |
| `GEOMETRY` | `SPHERE` | `SPHERE`, `SLAB_STACK`, `CUBE`, `CSG`, or `MCNP` (3D, needs `geometry_3d`) |
| `MODE` | `DOSE` | `DOSE` or `SPECTRUM` |
| `SPECTRUM_PARTICLE` | all | Species written in spectrum mode |
| `DOSE_CURVE` | — | Cross-check CSV path (if both set, `CURVE` wins) |
| `CURVE` | — | Named cross-check curve from `RAYTRACE_CURVE` |
| `DEPTH_UNIT` | g/cm² | Set `MM` when depths are Al mm and CSV has no header |
| `INTERP` | linear | `LOG` for log-log interpolation |
| `DETECTOR_X/Y/Z` | 0 | Detector origin [cm] |
| `SOURCE_EXTENT_CM` | 50 | Outer void radius for `CSG` sphere |

## Run

```bash
# Subcommand
cargo run --features geometry_3d -- raytrace \
  -i examples/raytrace/spherical_al.deck \
  -o output/raytrace/spherical.csv

# Deck shortcut (`TRANSPORT METHOD=RAYTRACE`)
cargo run --features geometry_3d -- \
  -i examples/raytrace/spherical_al.deck \
  -o output/raytrace/spherical.csv
```

Output CSV columns include `dose_rad_day` (the per-material transport),
per-species doses, `curve_dose_rad_day` with `curve_depth_unit` / `curve_dose_unit`
when a curve is configured, and ray-fan statistics; `.spectra.csv`, `.let.csv` and
`.thickness.csv` are written beside it. Full column list in
[raytrace.md](../../docs/raytrace.md#output-csv).

## Tests

```bash
cargo test --features geometry_3d raytrace
cargo test --features geometry_3d --test raytrace_sphere_parity
cargo test --features geometry_3d --test raytrace_cube_analytic
cargo test --features geometry_3d --test raytrace_mcnp_geometry
```
