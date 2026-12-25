# 3D Monte Carlo Transport (`geometry_3d`)

Example inputs live under [`examples/mc3d_adjoint/`](../examples/mc3d_adjoint/) (adjoint)
and [`examples/mc3d_forward/`](../examples/mc3d_forward/) (forward environment source).
See [`examples/README.md`](../examples/README.md).

SRTC’s 3D path is a **multigroup forward and adjoint Monte Carlo** transport layer built on the CSG
[`geometry`](../crates/geometry/) crate. It is compiled only when the Cargo feature
`geometry_3d` is enabled. The **1D forward Monte Carlo** is unchanged when the feature is off.

This document covers module layout, end-to-end program flow, geometry models, physics
normalization, validation commands, and known gaps. Implementation status and the
transition from stubs to real physics are also recorded in
[`PHYSICS_TRANSITION.md`](../PHYSICS_TRANSITION.md) at the repo root.

---

## Building and running

```bash
# All 3D tests
cargo test --features geometry_3d

# Interactive MC + track export for the web viewer (adjoint Workflow B)
cargo run --features geometry_3d -- mc3d \
    --config examples/mc3d_adjoint/mc3d_demo.toml \
    --track-output out/mc3d_demo/tracks.json \
    --debug --max-tracks 2000

# 3D forward: isotropic white-boundary source in space void (slab geometry)
cargo run --features geometry_3d -- mc3d \
    --config examples/mc3d_forward/slab_space.toml \
    --histories 5000 --seed 42

# 4π benchmark: OLTARIS + Shield2Dose vs 1D Spherical4Pi + 3D sphere
cargo run --release --features geometry_3d -- compare-spherical-4pi \
    --histories-per-bin 5000 --mc3d-histories 10000 --jobs 4

# Mode comparison: 1D forward MC vs 3D adjoint MC (slab or spherical)
cargo run --release --features geometry_3d -- compare-transport-modes \
    --transport-geometry spherical_4pi --mc3d-histories 5000
```

Requires multigroup libraries under `data/processed/jendl-5/` (built by `cargo build` or
`srtc data process`).

---

## Module map

| Module | Path | Role |
|--------|------|------|
| `geometry` | `crates/geometry/` | CSG surfaces/regions, ray–region queries, MCNP parse |
| `mc3d::config` | `src/mc3d/config.rs` | Workflow/mode/weight config |
| `mc3d::mgxs` | `src/mc3d/mgxs.rs` | `CrossSections` trait; `MultigroupXs`, `AnalyticXs` |
| `mc3d::track` | `src/mc3d/track.rs` | Multigroup MC loop, CSD, adjoint source scoring |
| `mc3d::detector` | `src/mc3d/detector.rs` | Point/surface/volumetric detectors, next-event |
| `mc3d::source` | `src/mc3d/source.rs` | Adjoint birth, `SourceSpectrum`, IRENE fluence |
| `mc3d::forward_source` | `src/mc3d/forward_source.rs` | Forward primaries: environment sphere, white-boundary (slab), beams |
| `mc3d::workflow` | `src/mc3d/workflow.rs` | Pure adjoint / forward / Workflow B / surface-coupled orchestration |
| `geometry::surface_sample` | `crates/geometry/src/surface_sample.rs` | Uniform-by-area sampling on closed surfaces (sphere, RPP/BOX, RCC, MESH) + birth nudge |
| `mc3d::slab` | `src/mc3d/slab.rs` | Slab + spherical CSG builders |
| `mc3d::spherical_run` | `src/mc3d/spherical_run.rs` | 3D spherical adjoint dose API |
| `validation::spherical_4pi_compare` | `src/validation/spherical_4pi_compare.rs` | Unified 4π benchmarks |
| `validation::transport_modes_compare` | `src/validation/transport_modes_compare.rs` | Three-way mode comparison |

Type aliases reuse 1D physics: `mc3d::ParticleType` = `ParticleKind`, `XsDatabase` =
`PhysicsTables`.

---

## Program flow — `mc3d` command

End-to-end path from CLI to dose/tally output:

```mermaid
flowchart TD
    A["CLI: srtc mc3d --config …"] --> B[Parse TOML TransportConfig]
    B --> C[parse_geometry MCNP deck]
    C --> D[MultigroupData::load]
    D --> E[MultigroupXs::new]
    E --> F[PhysicsTables::load stopping]
    F --> G[Build DetectorBank from FC cards]
    G --> H[WorkflowRunner::new]
    H --> I{workflow mode}
    I -->|PureAdjoint| J[run_pure_adjoint]
    I -->|PureForward| K[run_pure_forward + WhiteBoundarySource]
    I -->|AdjointSurfaceForward| L[Workflow B: adjoint → surface HDF5 → forward]
    I -->|SurfaceCoupled| L2[Surface coupling: reverse to environment → boundary flux → forward inward]
    J --> M[For each history]
    M --> N[Sample birth group ∝ detector response R_g]
    N --> O[AdjointSource::sample_particle at point detector]
    O --> P["Set w₀ = Σ R (importance sampling)"]
    P --> Q[track_particle_3d]
    Q --> R[Score at source region OR next-event at detector]
    R --> S[WeightDiagnostics + DetectorBank tallies]
    S --> T[Optional tracks.json + tally.json]
```

### `track_particle_3d` inner loop

```mermaid
flowchart TD
    A[Born in region] --> B{is_world?}
    B -->|yes| Z[Kill]
    B -->|no| C[Σ_t, distance to boundary, collision distance]
    C --> D{Boundary or collision first?}
    D -->|boundary| E[Continuous slowing CSD on segment]
    E --> F[Advance position; boundary weight adjustment]
    F --> G{Adjoint + SourceSpectrum?}
    G -->|first entry to source region| H["Score += W · J(E)"]
    G -->|no| I[Continue]
    H --> I
    D -->|collision| J[CSD on collision step]
    J --> K[Implicit capture W *= Σ_s/Σ_t]
    K --> L[Sample outgoing group from t_forward or t_adjoint]
    L --> M[Rotate direction by μ, φ]
    M --> B
```

**Void regions** stream with Σ_t = 0 (they are not kill regions). Only **world** regions
terminate a history.

**Adjoint scoring (production):** when `SourceSpectrum` is supplied, score once on **first
entry** into the configured source region (`adjoint_score_at_source`: `W · J(E)`). Reciprocity
tests use point-detector **next-event** scoring instead (no `SourceSpectrum`).

---

## Program flow — spherical 4π validation

`compare-spherical-4pi` runs three benchmark blocks against the same IRENE / OLTARIS inputs
used by 1D validation, adding a **3D CSG adjoint** column:

```mermaid
flowchart LR
    subgraph inputs
        I1[IRENE AE9 export]
        I2[OLTARIS dose vs depth]
        I3[OLTARIS HI spectrums]
    end
    subgraph srtc_1d
        T1[TransportEngine Spherical4Pi]
    end
    subgraph srtc_3d
        G[build_spherical_al_shell_geometry]
        W[WorkflowRunner PureAdjoint]
        G --> W
    end
    I1 --> T1
    I1 --> W
    I2 --> T1
    I2 --> W
    I3 --> T1
    T1 --> O[spherical_4pi_compare.csv/.md]
    W --> O
```

### 3D geometry model (solid Al sphere)

| Region | Description |
|--------|-------------|
| 0 | Central void (point detector at origin) |
| 1 | Solid Al shell, radial thickness = shield depth |
| 2 | External void = **physical source region** (4π environment) |
| 3 | World (kill) |

Adjoint particles are born **isotropically** at the central point detector. They traverse
the Al shell outward and score when entering region 2, contracting the adjoint weight with
the IRENE/OLTARIS group source `J(E)` from `SourceSpectrum::from_irene_fluence`.

Dose conversion:

```text
dose [rad/day] = mean(score) × MEV_TO_J × 1000 × J_PER_KG_TO_RAD
```

where `mean(score)` is the per-history adjoint source-region score averaged over histories.

---

## Forward sources, cell tallies and mesh tallies

### Source kinds (`[forward_source]`)

`kind` selects the primary source; `region` is the default so a config written
before the beam kinds existed keeps its meaning.

| `kind` | Geometry | Energy | Required keys |
|---|---|---|---|
| `region` | isotropic, filling a void region | spectrum (`fluence_file` or `source_path` HDF5) | `region_id` |
| `point` | isotropic 4π from a point | monoenergetic | `energy_mev` |
| `pencil` | monodirectional beam | monoenergetic | `energy_mev`, `direction` |
| `surface` | a surface **in the model**, by deck id | monoenergetic | `energy_mev`, `surface_id` |

A `surface` source samples uniformly in area: a bounded disc of `radius_cm` on a
plane (PX/PY/PZ/P), or the whole sphere for SO/S. `hemisphere` is `cosine`
(Lambert, default) or `isotropic`; `along_normal = false` fires inward, which is
how a sphere illuminates its own centre.

Optional Gaussian smearing, each independent and exact when omitted:

```toml
[forward_source.spread]
spatial_sigma_cm  = 0.25   # beam spot, ⊥ the axis (isotropic blob if no axis)
energy_sigma_mev  = 1.0    # resampled until positive
angular_sigma_deg = 1.0    # divergence about the axis
```

Missing keys are rejected at parse time naming the key — a source that silently
births no primaries and reports a confident zero is the failure mode this
guards against.

### Units: everything is per source particle

Flux and dose are reported **per source particle**, the PHITS convention, so a
run is directly comparable to `[T-Track] mesh=reg unit=2` and `[T-Deposit]
mesh=reg` without an intermediate scale factor:

| Tally | MCNP analogue | Estimator | Units |
|---|---|---|---|
| Volumetric detector flux | **F4** | `Σ w·ℓ / V` | 1/cm²/source |
| Volumetric detector dose | **F6** | `Σ w·ΔE / m` | MeV/g/source |
| Mesh flux | `fmesh` | `Σ w·ℓ_voxel / V_voxel` | 1/cm²/source |
| Mesh dose | — | `Σ w·ΔE_voxel / m_voxel` | MeV/g/source |

**Environment (`[forward_source]` region) runs.** The environment is launched
inward from a sphere of radius `R` just enclosing every material region (cosine
law, the source the Geant4 sphere comparisons use), so "per source particle" is
per particle crossing that sphere, and `× πR²` — printed by the run and written to
`tally.json` as `environment_area_cm2` — turns any tally into its value per unit
environment fluence (rad/day after MeV/g → rad, for a per-day spectrum). Until
2026-11-27 this source birthed uniformly through the named void's volume: the
result then depended on how large a void the deck had, only a ±50 cm box about
the origin was sampled, and in a CAD assembly — whose one void cell also fills
the gaps between parts — part of the environment started inside the shielding.
`tests/forward_environment_source.rs` pins the closed form (empty ball: flux ×
πR² = fluence) and the layout invariance. `transport_geometry = "infinite_slab"`
keeps the volume source; `SRTC_FWD_REGION_VOLUME=1` restores it anywhere (A/B).

`V` and `m` come from `Geometry::region_volume`, a Monte-Carlo estimate over the
region's **own** AABB (the model-wide estimator is hopeless for a small scoring
cell). Its relative error travels with the tally in `tally.json` and the summary
CSV: a tally normalized by a poorly-resolved volume is only as good as that
volume, and the run warns above 5%.

The density used for F6 is read from `CrossSections::material_density_g_cm3` —
the same value the transport multiplied by. Note deck material numbers are
**compendium ids, not atomic numbers** (Al is 182, Si is 88).

Closed-form gates in `tests/forward_3d_normalization.rs` pin this: an isotropic
point source at the centre of a void ball gives `3/(4πR²)`, a pencil beam
`2R/V`, and a pencil through a mesh `1/h²` — each to within 0.03%.

### Volumetric detectors

Bound to a region by `FC<id> [NAME <label>] TYPE VOLUME region_id=N` in the
geometry deck. Users typically add a cube or sphere purely as a scoring cell.

### Mesh tallies

A global axis-aligned Cartesian box, independent of the CSG geometry:

```toml
[[mesh_tally]]
name   = "beam_flux"
origin = [-3.0, -3.0, -3.0]
size   = [6.0, 6.0, 6.0]
bins   = [40, 40, 40]
score  = ["flux", "dose"]
particles = ["proton", "neutron"]   # optional; omitted = all species
```

Each flight segment is split at voxel boundaries by a DDA walk and its path
length deposited per voxel, so the estimate stays unbiased however coarse the
mesh is — depositing at the segment midpoint biases as soon as a segment is
longer than a voxel, which is the normal case. Segments are clipped to the box,
and one that misses entirely contributes nothing.

Dose needs a per-voxel mass, so each voxel's material is resolved once at setup
from `which_region` at the voxel centre. A voxel straddling an interface takes
whichever material owns its centre; refine the mesh where that matters.

`srtc mc3d --vtk-dir <dir>` writes one `<name>.vti` (VTK ImageData) per mesh,
with `flux_per_source` / `dose_per_source` and companion `*_rel_err` arrays in
`CellData`. Open in ParaView. A `forward_summary.csv` lands next to
`--tally-output` with per-detector volume, mass, average flux and average dose.

```bash
srtc mc3d --config examples/mc3d_forward/mesh.toml \
          --tally-output out/mesh/tally.json --vtk-dir out/mesh
```

Worked examples: `examples/mc3d_forward/{point,pencil,surface,gaussian,mesh}.toml`.

### Several runs in one process

`srtc mc3d-batch <folder>...` runs the `config.toml` in each folder and writes
`tally.json` beside it (`--tracks` adds `tracks.json`), with the same results as
`srtc mc3d` run inside each folder. Runs with the same geometry deck and physics
library read them once. On a CAD model that is several seconds per run, often more
than the transport. The first failure stops the batch.

---

## Cross-section normalization (critical)

On disk, multigroup libraries store **mass macroscopic** cross sections [cm²/g], which is the
natural form for **areal** path lengths [g/cm²] (`τ = Σ × h`) and keeps a library independent
of the density assigned to a material.

3D Monte Carlo steps in **centimetres**, so `MultigroupXs` converts at query time:

```text
Σ_volume [1/cm] = Σ_mass [cm²/g] × ρ [g/cm³]
```

Collision distances use **transport-corrected** `sigma_transport` when present. Scatter
sampling uses the `l = 0` forward or transposed-adjoint transfer matrix.

---

## Continuous slowing (CSD)

Tabulated stopping power from `PhysicsTables` is applied during geometric segments:

| Species | Behavior |
|---------|----------|
| **Electron** | Range exhaustion kills the history (`ΔE ≥ E`) |
| **Proton** | On **boundary** segments only: `W *= (E − ΔE)/E`, `E -= ΔE`; kill if `E → 0` |
| **Other** | Multigroup collisions only (no double-count with CSD) |

This gives depth-dependent proton attenuation in thick Al shells without duplicating removal
already represented in discrete multigroup collisions on collision substeps.

---

## Validation commands

| Command | Compares |
|---------|----------|
| `compare-spherical-4pi` | Shield2Dose electrons + OLTARIS protons + OLTARIS HI flux (1D only for HI) |
| `compare-transport-modes` | 1D forward MC vs 3D adjoint MC (slab or spherical) |

Default output: `tests/comparisons/spherical_4pi/` and `tests/comparisons/transport_modes/`.

### Typical OLTARIS proton agreement (3D vs reference, after normalization fixes)

| Al depth | OLTARIS | 3D sphere (approx.) |
|---------:|--------:|--------------------:|
| 0.1 g/cm² | 0.55 rad/day | ~0.38 |
| 1 g/cm² | 0.079 | ~0.039 |
| 10 g/cm² | 0.017 | ~0.015 (−10%) |

Electrons in 3D remain less accurate than protons at intermediate shield depths (multigroup +
CSD coupling still evolving).

---

## Tests

| Test file | Purpose |
|-----------|---------|
| `tests/adjoint_verification.rs` | Analytic reciprocity, Workflow B, source-region scoring, spherical attenuation |
| `tests/spherical_adjoint_debug.rs` | σ unit conversion, IRENE proton depth trend |
| `crates/geometry/tests/spec.rs` | CSG membership, boundaries, kill semantics |

Run: `cargo test --features geometry_3d`

---

## Known gaps

See [`PHYSICS_TRANSITION.md`](../PHYSICS_TRANSITION.md) § REMAINING TODO. Highlights:

- Anisotropic scatter (`l > 0` Legendre moments)
- Full coupled lepton cascade secondaries in 3D MC
- Electron 3D vs Shield2Dose at intermediate Al depths
- Heavy-ion 3D (multigroup MC has no full HI species set; HI benchmarks are 1D-only)
- HDF5 `source_spectrum.h5` environment source loader for forward primaries

---

## Related files

| Path | Role |
|------|------|
| `examples/mc3d_demo.toml` / `.mcnp` | Demo geometry + workflow config |
| `viewer/` | Web track/tally viewer (`tracks.json`) |
| `PHYSICS_TRANSITION.md` | Wired vs remaining physics checklist |
| `docs/architecture-and-flow.md` | Overall SRTC architecture (1D + 3D overview) |
