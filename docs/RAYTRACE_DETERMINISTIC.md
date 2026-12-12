# Deterministic raytrace: per-ray spectrum transport

`srtc raytrace` computes dose by a deterministic transport of the external
differential spectrum along **each ray's actual material stack**, with each
material's own tables interpolated through each segment's thickness.
Multi-material paths (e.g. steel → Al → polyethylene) are handled exactly, which
a single "Al-equivalent depth" curve cannot do. **This is the only dose method
since 2026-11-27**: the dose-depth-curve lookup read every material as aluminium
of equal g/cm² and was removed (the viewer's checkbox with it). `DETERMINISTIC=1`
on a deck is accepted and redundant. A configured curve still rides along in
`curve_dose_rad_day` as a cross-check on the same rays. Every material a ray
crosses must have its own data in the library (`PhysicsTables::require_material`);
an evaluated library in a source checkout builds missing ones on demand.

Engine: `src/raytrace/deterministic.rs`. Fan assembly + path deduplication:
`RaytraceRunner::run_deterministic` (`src/raytrace/runner.rs`).

The per-material tables (range, removal optical depth, photon and neutron cross
sections, proton product kernel, one range/removal table per ion species) are built
**once per run for every material in the scene** and shared by every ray, layer and
depth. `RAYTRACE MODE=SPECTRUM` runs the same engine and writes the fan-averaged
transmitted spectra as its primary output (`docs/raytrace.md`); since 2026-11-28
there is no raytrace mode that reads a single-material table.

## Method

Per ray (from each detector over the 4π solid-angle grid):

1. The geometry trace yields the ordered material segments
   (`RayPathDepth.segments`, any geometry incl. STEP/CAD mesh scenes).
   Contiguous same-material segments merge; the fan is collapsed to
   **distinct material stacks** (0.25 % areal-density quantisation), each
   propagated once — a spherical shell costs one propagation, CAD scenes reuse
   repeated stacks.
2. **Primaries as characteristics**: the source spectrum is finely sampled into
   ~512 log-spaced initial energies weighted by the external differential
   spectrum (`per_day_cm2_mev`). Each characteristic advances through the stack
   by exact per-material CSDA **range algebra** (`E_out = R⁻¹(R(E_in) − τ)`),
   with proton nuclear-removal survival taken from a precomputed optical-depth
   table `λ(E) = ∫ Σ_rem/S dE` (two lookups per segment, no stepping error).
3. **Secondaries as binned states** (proton / electron / photon / neutron
   spectra on a 256-bin log grid) marched in substeps (~128 across the path):
   conservative semi-Lagrangian advection for charged states, exponential
   attenuation + process redistribution for photons.
4. At the detector, per-species spectra fold with a thin-slab response and sum
   to dose [rad/day]; the solid-angle-weighted fan average is reported together
   with per-species doses and the transmitted spectra
   (`<out>.spectra.csv`).

## Physics: a deterministic mirror of the 1D forward MC

Every mechanism is the expectation value of the corresponding
`transport::TransportEngine` (StraightAhead) sampler, on the same tables:

| Mechanism | MC sampler | Deterministic counterpart |
|---|---|---|
| Charged slowing | CSDA steps, total stopping (`em_stopping.h5`) | range tables (fine ∫dE/S at build) |
| Proton nuclear removal | MFP vs `reaction_sigma_total_barn` | cumulative removal optical depth λ(E) |
| Reaction products | `hadronic::sample_reaction` (evaluated channels + MF6 yields/emission below 200 MeV, Geant4 tables above — `data/reference/hadron_he`) | fixed-seed average of the SAME sampler (48 coarse bins × 512 samples per material) |
| δ-rays | 1 e⁻ per 3 %-loss step, w=0.025·w_p | same rate/energy as an expectation |
| Bremsstrahlung | radiative split (material radiative / total stopping) + energy-conserving 1/k spectrum | identical analytic injection, endpoint tracks the falling electron energy |
| Photon transport | free flight vs `photon_total_cm2_g`; PE absorbs, Compton (Klein–Nishina ε sampling) downgrades, pair → 2e⁻ + 2 × 0.511 MeV γ at the vertex | same process mix; Compton redistribution kernel = Klein–Nishina in ε integrated exactly per fine bin (`compton::klein_nishina_epsilon_probability`); pair injects 2e⁻ and two 0.511 MeV photons (both since 2026-11-28; Compton was isotropic-cosθ and pair had no annihilation photons before) |
| Electron cuts | energy cut + 1 µm range cut | per-material energy floor solved from the range cut |
| Detector | `interaction::detector::score_particle` | charged `min(S·ρt,E)/ρt`, photon `μ·⟨edep⟩`, neutron `σ·0.2E` (same recipe as `adjoint::Data::detector_response`); any compendium/user detector material |

Sources: the deck's `SPECTRUM` block(s) (proton, electron and `PARTICLE=ION Z=.. A=..`;
multiple blocks propagate together). Requires `PHYSICS DATA_DIR=<data/processed>`.

## Electron dose reads high (measured 2026-12-12)

The engine carries electrons **straight ahead**: no scattering, no path-length
detour. Electrons that would in reality scatter out or stop are transmitted, so
the electron dose is an over-estimate that grows with the shield's atomic number
and with depth. Against the Geant4 point rows under AE9 electrons
(`geant4/sphere_dose/reference/point_ae9`: the centre of a sphere behind exactly
R of shield, which is what a ray through R computes), deterministic ÷ Geant4:

| Shield | Depth (mm) | Ratio |
|---|---|---|
| Polyethylene | 3 / 5 | 1.17 / 1.11 |
| Aluminium | 0.5 / 1 / 2 / 3 | 1.46 / 1.76 / 1.74 / 2.62 |
| Iron | 0.3 / 0.5 / 1 | 2.83 / 3.19 / 3.94 |
| Copper | 0.3 / 0.5 / 1 | 3.09 / 3.34 / 5.50 |
| Tungsten | 0.2 / 0.3 | 8.87 / 11.32 |

Deeper, with a softer spectrum (exponential, 0.4 MeV e-fold), it reads 48× Geant4
behind 1 mm of tungsten and about 10× a 3D forward run behind Al 1 mm + Fe 1 mm +
W 1 mm.

The 1D `Spherical4Pi` engine reads 0.89–1.17 on the same rows: it applies a
material-aware correction fitted to them, and this engine does not. **Protons are
not affected** (0.99 on the multilayer stack). Until the correction is ported,
treat a raytrace electron dose as an upper bound, and use the 1D engine or a 3D
run for an electron dose behind anything heavier than polyethylene.

Gated by `electron_dose_vs_geant4_point_rows_is_pinned_high` (each row pinned at
±10%); `electron_dose_vs_geant4_point_rows_target` is the `#[ignore]`d 0.85–1.22
band to meet. The electron comparisons in the table above are against the 1D
engine pinned to its own straight-path model, so they share this error and do not
bound it.

## Known v1 approximations

- **Straight-ahead** transport (no angular redistribution) — the same class of
  approximation as the 1D MC it mirrors and FASTRAD-style sector analysis. For
  electrons this is not a small approximation: see the section above.
- **Neutrons** attenuate by removal but are not re-injected from their own
  reactions (the 1D MC transports them fully); scored with the detector
  material's kerma factor (`PhysicsTables::neutron_kerma`), the response the
  1D detector and the 3D adjoint use.
- **Light-ion reaction products** (d/t/³He/α) are dropped (short-ranged, small
  dose share); secondary protons/neutrons/photons/electrons are kept.
- Production placement within a substep is midpoint-order accurate; the
  segment-splitting invariance test bounds the error at <1 %.
- Ion reaction products are discarded (see *Heavy ions and LET* below); the 1D
  forward MC produces them.

## Measured agreement (2026-07-19, tests/deterministic_raytrace.rs)

| Comparison | Species | Ratio (det / reference) |
|---|---|---|
| 1D forward MC, Al sphere 0.5–5 g/cm² | proton | 0.93–1.02 |
| 1D forward MC, Al sphere 1–5 mm | electron | 0.97–0.99 |
| 1D forward MC, Al 1 mm + Fe 1 mm + W 1 mm | proton | 0.99 |
| 1D forward MC, same stack | electron | 1.19 (brems-dominated) |
| 3D MG adjoint, same shells (Si centre) | proton | 1.16–1.19 |
| 3D MG adjoint, same shells | electron | ~17× pooled, single runs 8–170× (**the deterministic engine is the one that is high**, see below; the harness also scores only the electron-response pass) |

These ratios were measured before the 2026-11 data changes (database stopping
powers, the >200 MeV proton tables) and have not been re-tabulated here; the
current published figures are in [VALIDATION.md](VALIDATION.md).

Bands are enforced in `tests/deterministic_raytrace.rs` (CI `physics` tier;
`SRTC_DET_RT_HIST` / `SRTC_DET_RT_ADJ_HIST` size the MC references). The
adjoint proton comparison clips the source spectrum to the multigroup hadron
group range (~50 MeV top) so both engines see the same transportable source.

## Performance (Scania 8x4 CAD scene, 5.15 M triangles, 48 threads)

72×36 fan (2592 rays → 976 distinct stacks): **7.9 s wall**, of which ~6 s is
mesh loading + ray tracing (identical in the old curve mode) and **~1.9 s is the
deterministic transport**. Distinct-stack deduplication plus a dead-weight
early exit keep deep chords (up to ~850 g/cm² through the engine block) cheap.
Simple shell scenes collapse to one propagation (<0.1 s).

## Heavy ions and LET

Heavy ions are the species this engine suits best: lateral straggle is
negligible, so straight-ahead transport along a chord is close to exact.

`SPECTRUM PARTICLE=ION Z=.. A=..` blocks (any number, alongside proton/electron)
put ions on their own characteristic track beside the light-species one. Ions
only slow and deplete, so unlike protons they carry no binned state:

| Mechanism | Treatment |
|---|---|
| Slowing | Same CSDA range algebra as protons, on per-(ion, material) range tables. Helium reads the material's own ASTAR alpha curve (³He at equal velocity, `S_He3(E) = S_α(E·m_α/m_He3)`; since 2026-11-28). Ions with z > 2 use `S_ion(E) = z²·S_p(E/A)`, so `R_ion(E) = (A/z²)·R_p(E/A)` — Fe-56 at 1 GeV/n ranges ~30 g/cm² of Al. |
| Attenuation | `λ(E) = ∫Σ_R/S dE` with Σ_R the Geant4 ion inelastic cross section (`data/reference/ion_frag`, since 2026-11-28; an isotope without a table reads its same-Z neighbour at equal E/A, and only a pair with no table at all falls back to Tripathi), giving `exp(-Δλ)` survival — the same machinery as proton nuclear removal. |
| Fragments | **Not produced.** Removed weight is discarded, so each species misses what fragmentation of heavier species would add (and GCR protons their ion-made secondaries). The 1D forward MC does produce fragments and light ions from the same tables. |

Tables are built only for the ion species a run's sources actually carry, since a
GCR environment is ~28 species.

**LET** (`src/raytrace/let_spectrum.rs`) is unrestricted electronic stopping power
in **silicon**, regardless of detector material — the SEE convention, so the
spectra fold directly against device cross-section curves. `LET[keV/µm] =
S[MeV·cm²/g] × ρ_Si × 0.1`. Restricted LET (δ-rays leaving a small sensitive
volume) is not modelled, so these are an upper bound for thin volumes.
Contributions come from ions and protons; photons and neutrons carry no LET.

Anchors (published values, not derived from our own scaling): 1 MeV proton 40.9
keV/µm; 5.5 MeV Am-241 alpha 136 keV/µm against ~140; Fe-56 at 1 GeV/n 1.218
MeV·cm²/mg against ~1.1.

Validated against OLTARIS BON2020 through Al at seven depths in
`tests/heavy_ion_oltaris.rs`. The 0.1 g/cm² case pins the ingestion chain
(0.99–1.00 for every species). With the Geant4 ion cross sections ⁵⁶Fe now tracks
OLTARIS at every depth (it over-predicted to 1.26× at 20 g/cm² on Tripathi); GCR
protons and the light ions stay under-predicted because the products are dropped.
Current ratios: [VALIDATION.md](VALIDATION.md).

## Outputs

- Dose CSV row: `dose_rad_day` (deterministic), `method=deterministic`,
  `curve_dose_rad_day` (when a curve is configured), per-species
  `dose_proton/electron/photon/neutron`, `dose_ion` (all ion species summed),
  `unique_paths`.
- `<out>.spectra.csv`: transmitted per-species differential spectra
  (`particle,bin_low_MeV,bin_high_MeV,fluence` — bin-integrated
  particles/cm²/day), plotted per detector in the viewer. Ion rows use the same
  schema with the species name in the particle column (`Fe56`, `alpha`, …).
- `<out>.let.csv`: silicon LET spectrum —
  `let_low_keV_um,let_high_keV_um,flux_per_cm2_day,integral_flux_above_per_cm2_day`
  on a 24-bins-per-decade grid from 10⁻² to 10⁵ keV/µm. Written only when
  something charged arrives. The integral column is the form SEE rate
  calculations consume.

`examples/raytrace/gcr_ion_let.deck` exercises Fe/O/He/H through 2.7 g/cm² Al.
