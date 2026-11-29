# Architecture and Program Flow

## Module map

| Module | File(s) | Responsibility |
|--------|---------|----------------|
| CLI | `src/main.rs` | Subcommands: `run`, `compare-*`, `mc3d` (feature `geometry_3d`), `data fetch/process/inspect` |
| I/O | `src/io/mod.rs` | TOML + NOVICE deck parsing, spectrum construction, OLTARIS CSV readers |
| Transport (1D) | `src/transport/mod.rs` | Monte Carlo engine, layer traversal, reactions, detector scoring |
| Multigroup data | `src/adjoint/data.rs` | Coupled multigroup library loader, group sources, detector response (shared by the 3D MC) |
| **3D MC** | `src/mc3d/`, `crates/geometry/` | CSG geometry + multigroup adjoint/forward MC (`geometry_3d` feature) |
| Physics | `src/physics/mod.rs` | Runtime HDF5 table loader (`PhysicsTables::load`) |
| Hadronic physics | `src/physics/hadronic/*` | Nuclear reaction tables, products, analytic total-reaction and fragmentation fallbacks |
| Lepton/EM physics | `src/physics/lepton/*` | Electron stopping helpers and photon attenuation/process tables |
| Tally | `src/tally/mod.rs` | Particle-resolved dose accumulation and log-binned spectrum scoring |
| Data pipeline | `src/data/*`, `srtc-data/` | Manifests, fetch/process CLI; HDF5 build and I/O crate |

## End-to-end execution (`run`)

```mermaid
flowchart TD
    A[CLI: srtc run config.deck] --> B[read_config]
    B --> C{Format?}
    C -->|TOML| D[toml deserialize]
    C -->|.deck| E[parse_novice_deck]
    D --> F[SimulationConfig]
    E --> F
    F --> G[TransportEngine::new]
    G --> H[PhysicsTables::load]
    G --> I[Spectrum::from_source]
    H --> J[TransportEngine::run]
    I --> J
    J --> K[For each history]
    K --> L[Sample primary energy + weight]
    L --> M[transport_history]
    M --> N[DoseTally + spectrum tallies]
    N --> O[RunResult]
    O --> P[stdout / optional spectrum CSV]
```

### Step 1 — Configuration load

`read_config()` accepts either:

- **TOML** — files like `examples/fwd_transport/oltaris_al_si.toml`
- **NOVICE-style deck** — files like `examples/fwd_transport/spacecraft_stack.deck`

Deck detection: extension `.toml`, or content starting with `[`, uses TOML; otherwise the deck
parser runs.

Relative paths in `spectrum_csv` and `data_dir` are resolved against the config file directory.

### Step 2 — Engine construction

`TransportEngine::new()`:

1. Loads runtime HDF5 libraries from `physics.data_dir` (`data/processed/` by default).
2. Builds a `Spectrum` from the source configuration (file, inline deck block, differential or
   integral form).

### Step 3 — History loop

For each Monte Carlo history:

1. Draw `(energy, weight)` from the source spectrum.
2. Create a primary `Particle { kind, energy_mev, weight }`.
3. Call `transport_history()` with the shield layer stack.

Random number generation uses `ChaCha8Rng` seeded from `--seed`.

### Step 4 — Layer stack resolution

`layers_for_request(depth_g_cm2)` chooses geometry:

| Config | Behavior |
|--------|----------|
| No `LAYER` cards | Single slab: `shield_material` with thickness = `--depth-g-cm2` |
| One or more `LAYER` cards | Layers sorted by `ORDER`; `--depth-g-cm2` is ignored |

This is how OLTARIS slab sweeps (`compare-oltaris`) and spacecraft stacks use the same engine.

## Transport algorithm

The transport model is **1D in areal density** (`g/cm²`). Each particle carries:

- `kind` — proton, neutron, electron, photon, alpha, etc.
- `energy_mev`
- `weight` — history weight from the sampled differential flux

Particles move through a **stack** (LIFO) to support reaction secondaries.

```mermaid
flowchart TD
    A[Pop particle from stack] --> B{More layers?}
    B -->|no| C{Transmitted?}
    C -->|yes| D[Score particle spectrum]
    D --> E[Score detector dose]
    B -->|yes| F[Step in current layer]
    F --> G[Compute reaction path length]
    F --> H[Compute continuous step from dE/dx]
    G --> I[actual_step = min of both]
    H --> I
    I --> J[Apply continuous energy loss]
    J --> K{Reaction before step end?}
    K -->|yes| L[Sample reaction channel]
    L --> M[Push secondaries on stack]
    K -->|no| N[Continue in layer]
    N --> B
    M --> A
    E --> A
```

### Continuous processes (charged particles)

For charged projectiles, energy loss uses tabulated mass stopping power (each material's own
curve from `data/reference/stopping`; helium ions read the ASTAR alpha curve at equal
velocity, ions with z > 2 use `z²·S_p(E/A)`; CSDA range lookups read a
per-(particle, material) range table built once at load):

```text
ΔE = (dE/dx) × Δx     [MeV]
```

where `dE/dx` is in `MeV·cm²/g` and `Δx` is areal path in `g/cm²`.

Step size is limited by:

- remaining areal depth in the current layer
- a fraction of the particle energy (`transport.step_fraction`, default 3%)
- optional minimum step clamp (`1e-5 g/cm²`)

Neutrons do not lose energy continuously in shield material; they take geometric steps up to
`min(remaining_layer, 1.0 g/cm²)` until a discrete reaction occurs.

### Discrete processes (nuclear reactions)

Macroscopic cross section per mass:

```text
Σ/ρ = σ_micro × N_A / A     [cm²/g]
```

where `σ_micro` is summed over reaction channels in barns.

Reaction path length is sampled exponentially:

```text
path = -ln(ξ) / (Σ/ρ)
```

If `path ≤ actual_step`, a reaction channel is chosen proportional to partial cross sections
and its products are spawned (`spawn_products`, `src/physics/hadronic/tabulated/products.rs`)
from the channel's yields and emission spectra in `hadronic.h5`:

- **p, n below 200 MeV** — the evaluated library's channels (MF6 yields and spectra where
  present, fixed fractions otherwise).
- **p, n above 200 MeV** — one Geant4-table channel per material (`*_g4he`,
  `data/reference/hadron_he`): σ_inel and n/p/d/t/³He/α/γ yields and spectra to 10 GeV.
- **Ions** — one Geant4-table channel per projectile and material (`*_g4ion`,
  `data/reference/ion_frag`), spectra in velocity ratio x = (E′/A′)/(E/A); light products are
  sampled independently and one heavy fragment is drawn per reaction. An isotope without a
  table uses the same-Z one at equal E/A (`HadronicTables::resolve`).

Only a projectile/target pair with no table at all falls back to the analytic
**Tripathi** total reaction cross section and placeholder fragmentation
(`src/physics/hadronic/analytic/fallback.rs`).

### Layer transitions

When a particle exits a layer without reacting:

- `layer_index` increments
- `remaining_g_cm2` resets to the next layer thickness

Secondaries from a reaction continue in the **same layer** at the reaction location (same
`layer_index`, same `remaining_g_cm2`).

### Transmitted particle scoring

A particle is scored as transmitted when:

- it completes all layers without reacting (`!reacted`)
- energy remains above `transport.min_energy_mev`

Transmitted **protons** and **neutrons** are binned into log-spaced energy spectra (96 bins,
0.1–1747.5 MeV). Other species contribute to dose only.

### Detector dose scoring

After shield transport, each transmitted particle enters a thin **silicon slab detector**:

- Charged: deposit energy via stopping power through detector areal thickness
- Neutral: Bernoulli interaction with macroscopic cross section; on interaction, deposit
  `0.2 × E` (placeholder model)

Dose normalization:

```text
dose [rad/day] = (Σ weighted ΔE [MeV] / histories) × 1.602e-13 J/MeV / m_detector [kg] × 100
```

Detector mass defaults to a **1 cm² slab**:

```text
m = ρ × thickness × area × 1e-3   [kg]
```

This matches the per-`cm²` differential source spectrum convention.

## Tally modules

### `DoseTally`

Accumulates weighted energy deposition in MeV, then converts to rad/day per history.

### `SpectrumTally`

Log-uniform bins in energy. Each transmitted particle adds its weight to one bin. Peak energy
is reported as the geometric mean of the highest bin edges.

## Data flow for `compare-oltaris`

```mermaid
flowchart LR
    A[oltaris_al_si.toml] --> B[TransportEngine]
    C[Dose_vs_Depth.csv] --> D[Depth list]
    D --> B
    B --> E[Run at each depth]
    E --> F[dose_comparison.csv]
    E --> G[particle_spectra.csv]
    E --> H[spectrum_DEPTH.csv per depth]
    I[test_spectrums/] --> J[OLTARIS peak lookup]
    J --> F
```

For each positive depth in the OLTARIS dose table:

1. Run transport with `shield_depth_g_cm2 = depth`.
2. Compare Rust dose to OLTARIS dose.
3. Compare proton peak energy to OLTARIS spectrum peak (when spectrum file exists).
4. Write combined and per-depth spectrum outputs.

## Data pipeline flow (`data fetch` / `data process`)

```mermaid
flowchart TD
    A[data/manifests/default.toml] --> B[data fetch]
    B --> C[data/cache/]
    A --> D[data process]
    C --> D
    D --> E[synthesize compendium]
    E --> G[data/processed/*.h5]
    G --> K[PhysicsTables::load]
```

Point `physics.data_dir` at `data/processed/`. Libraries are also built automatically by
`cargo build` via `build.rs` (see `data/README.md`).

---

## 3D Monte Carlo transport (`geometry_3d`)

Compiled only with `--features geometry_3d`. Full detail, mermaid flows, and validation
commands: **[mc3d-3d-transport.md](mc3d-3d-transport.md)**.

### High-level 3D flow

```mermaid
flowchart TD
    A[CLI: mc3d / compare-spherical-4pi / compare-transport-modes] --> B[Load CSG or build spherical/slab geometry]
    B --> C[MultigroupData + MultigroupXs + PhysicsTables]
    C --> D[WorkflowRunner]
    D --> E[PureAdjoint / PureForward / Workflow B]
    E --> F[track_particle_3d per history]
    F --> G[Adjoint: score at source region or next-event]
    F --> H[Forward: detector tallies]
    G --> I[Dose / CSV / tracks.json]
    H --> I
```

### Relation to 1D

| Aspect | 1D `TransportEngine` | 3D `mc3d` |
|--------|----------------------|-----------|
| Geometry | Areal layers (g/cm²) | CSG regions (cm) |
| Physics | Continuous + discrete σ tables | Multigroup MC + CSD |
| Adjoint | *(not available)* | Monte Carlo (transposed operator) |
| Typical validation | `compare-oltaris`, `compare-shield2dose` | `compare-spherical-4pi`, `compare-transport-modes` |

The 1D and 3D stacks share `PhysicsTables`, `MultigroupData`, and `ParticleKind`; they do
not share particle types or geometry representations.

### Species blocks

The coupled multigroup space is electron | photon | proton | neutron | alpha | ³He |
deuteron | triton (`srtc_data::multigroup::matrices::CoupledLayout`; the helium blocks since
multigroup schema 2, the deuteron and triton blocks since schema 3, both 2026-11-28). One
function maps a species to its block, `mc3d::coupled::species_range` — source placement
(`MultigroupData::species_block`, `SourceSpectrum`), energy→group lookup
(`MultigroupXs::group_of_energy_for`), detector response masks and adjoint pass lists all go
through it, and `species_of_group` is its inverse (what a history born in a group, or a
cross-species secondary, is transported as). It returns `None` for a light ion on a library
without its block and for every z > 2 ion, and every caller refuses rather than fall back to
the proton block (`srtc mc3d` before the first history; the viewer's job builders in
`runspec::ensure_3d_species` before a job is written). The light-ion blocks reuse the proton
machinery in `track.rs`: operator-split continuous slowing down (`apply_proton_mg_csd`, on the
species' own stopping), the forward nuclear split (a reaction removes the ion and emits one
sampled product weighted by the multiplicity, and deposits the reaction's slow z ≥ 3 remnant
energy locally — `deposit_light_ion_local_nuclear`), the adjoint CSD climb with its
energy-measure weight, and a Highland multiple-scattering deflection with correlated lateral
displacement on every CSD step (`apply_light_ion_msc`). Forward births from a merged
multi-species source are born as the species of their group (`forward_source::birth_species`).
The light-ion blocks are always part of the FORWARD operator (since schema 3 the proton block
produces α / ³He / d / t), but take part in the ADJOINT only when the run has a light-ion
source (`MultigroupXs::light_ions_live`): otherwise the transposed ion→p/n columns would turn
adjoint protons into adjoint ions that fold against nothing, draining the proton's own
continuation (it read +4% median, +20% at 22 g/cm², raytrace/adjoint in the truck gate). The
adjoint also never carries p → light-ion production (`mgxs::p_to_light_ion_in`): its transpose
banks adjoint protons from adjoint ions at weights `w·X/σ_coll` with `X` summed over every proton
group, and leaving it out keeps a proton environment, a light-ion environment and their sum
consistent (each adjoint omits exactly the dose of light ions made by protons). In a
light-ion run the adjoint hadron collision banks its cross-block transfer as an expected-value
daughter (`adj_hadron_branch_fix` in `track.rs`) instead of the sampled-and-boosted branch,
whose same-block continuation is drained by `S/(S+X)` and whose cross branch is overweighted.
