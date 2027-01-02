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

## Electron exit correction (2026-12-12)

The march carries electrons **straight ahead**: no scattering, no path-length
detour. Left at that, electrons that would scatter out or stop are transmitted
and the electron dose reads 1.1× (polyethylene) to 11× (tungsten) Geant4 at
0.2–3 mm, and 5–44× deeper (issue #79). `srtc raytrace` therefore runs the
engine with the 1D `Spherical4Pi` exit correction on every ray
(`DeterministicEngine::with_exit_geometry`, `physics::geometry::spherical_4pi`):

- a **source electron** reaching the detector with energy E is weighted by the
  electron transmission of the whole ray path at E: Gaussian angular acceptance
  × range/detour factor, blended by the material-aware ramp s(X, Z_s) fitted to
  the Geant4 point rows;
- an **electron made in the shield** (a proton's δ-ray) is weighted the same way
  for the path still ahead of it;
- **photon-made electrons are kept out of the dose**: the photon response is
  the kerma, which under charged-particle equilibrium already is the dose those
  electrons deliver, and counting both counts it twice. They are still real
  flux at the detector, so they are carried in a state of their own (with the
  photon cone factor and the same transmission) and written into the electron
  **spectrum** — which therefore folds to more than the electron dose reported
  beside it. The 3D point adjoint no longer assumes that equilibrium (it scores a
  detector of finite size, `mc3d::finite_detector`), so behind iron and tungsten
  it reads higher than this engine for a thin detector: 1.5 and 2–4 times;
- an electron made in a substep is counted only if it is within its range of
  the substep's end, min(1, R/Δτ). Without that, a 20 keV electron made
  anywhere in the last substep was counted at the detector and the spectrum
  below 0.1 MeV read 9–46× Geant4;
- **photons** reaching the detector take the flat 0.35 cone factor.

Protons, neutrons and ions are untouched. `DeterministicEngine::build` alone
still gives the straight-ahead engine, which is what the parity tests against
the straight-ahead 1D Monte Carlo use; `SRTC_RAYTRACE_STRAIGHT_AHEAD=1` gives it
to `srtc raytrace` for diagnosis.

Deterministic ÷ Geant4 under AE9 electrons, exact for a library (no random
numbers). Point rows (`reference/point_ae9`, centre of a sphere behind R):

| Shield | Depth (mm) | Corrected | Straight ahead |
|---|---|---|---|
| Polyethylene | 3 / 5 | 1.06 / 1.01 | 1.36 / 1.41 |
| Aluminium | 0.5 / 1 / 2 / 3 | 0.95 / 0.89 / 0.82 / 1.07 | 1.63 / 2.01 / 2.08 / 3.14 |
| Iron | 0.3 / 0.5 / 1 | 0.89 / 0.92 / 1.01 | 3.03 / 3.51 / 5.13 |
| Copper | 0.3 / 0.5 / 1 | 0.94 / 0.96 / 0.99 | 3.53 / 4.08 / 6.09 |
| Tungsten | 0.2 / 0.3 / 0.5 | 1.06 / 1.05 / 0.86 | 9.05 / 11.83 / 24.4 |

Rows and correction strength of 2027-01-01: single scattering, and the 1D's refit to
it, which this engine shares. The strength is fitted to single materials and does
not see the order of layers.

### Layers of different materials (2027-01-01): use the 3D adjoint

The correction takes a path's total radiation lengths and scattering charge. It
cannot see which layer faces the detector, and that matters: Geant4 gives a stack and
its reverse doses up to 2.2 times apart. AE9 electrons at the centre of layered
spheres, ratio to Geant4 single scattering (`reference/layered_ae9`, ±6–8%; the 3D
adjoint is compared inside Geant4's own 0.1 mm ball):

| Layers, outside in (mm) | Geant4 (rad/day) | 3D adjoint | 1D | Raytrace |
|---|---|---|---|---|
| Al 1 + W 0.1 | 67.9 | 1.12 | 0.72 | 0.69 |
| W 0.1 + Al 1 | 38.4 | 1.12 | 1.28 | 1.19 |
| Al 1 + Cu 0.3 | 57.8 | 1.03 | 0.71 | 0.69 |
| Cu 0.3 + Al 1 | 35.7 | 1.17 | 1.16 | 1.16 |
| PE 2 + W 0.2 | 23.7 | 1.12 | 0.81 | 0.77 |
| W 0.2 + PE 2 | 11.0 | 1.00 | 1.78 | 1.72 |
| Al 0.5 + PE 2 + W 0.1 | 44.1 | 1.21 | 0.70 | 0.67 |
| W 0.1 + PE 2 + Al 0.5 | 35.9 | 0.96 | 0.87 | 0.80 |
| Al 0.5 + Al 0.5 (check) | 276 | 1.03 | 0.90 | 0.88 |

`srtc run` and `srtc raytrace` warn about such shields and the viewer repeats it. The
raytrace's `mixed_shield_dose_share` is the share of the dose affected; the warning
starts at 0.1. Nothing was fitted to these rows: a fourth or fifth constant would
only hold for stacks like these. The remedy is to follow the scattering layer by layer,
which the 3D engines do.

### Walls that stand off from the detector (2026-12-22)

The ramp is fitted to solid balls. Behind a gap, which is what an electronics box
is, more is lost: the wall is nearly flat on the scale of its own thickness, so a
scattered electron has further to go to get out than one in a ball that curves
away around the detector. Geant4 gives 0.2–0.5 of the solid dose with the wall far
away. The raytrace ignored the gap and read 1.2–4.3× Geant4.

Each ray now carries a **standoff** (`raytrace::path::standoff`): c / (c + t) for a
wall of thickness t behind a gap c, and the areal-density average over the pieces
of a longer path. A hairline gap between touching parts, or cutting a part in two,
does not change it. The strength s of the ramp becomes

    s + (1 − s)(0.60 + 0.34 s) w,   w = (1 − e^(−1.5 h)) / (1 − e^(−1.5)),   h = standoff

fitted to the twenty rows of `reference/cavity_ae9`. Since 2027-01-01 that formula, on
the solid strength of its day, gives the far-wall limit (h = 1), and w blends from the
refitted solid strength to it: the rows then read 0.84–1.21. Those rows are still
condensed history and may read high. The table is of 2026-12-22. Raytrace ÷ Geant4 (1–10%
standard error):

| Wall | Gap (mm) | Before | Now |
|---|---|---|---|
| Aluminium 0.5 mm | 1 / 10 / 29 | 1.60 / 1.78 / 1.78 | 0.95 / 0.91 / 0.89 |
| Aluminium 1 mm | 0.3 / 1 / 10 / 29 | 1.16 / 1.65 / 1.97 / 1.98 | 0.91 / 1.02 / 0.91 / 0.88 |
| Aluminium 2 mm | 1 / 10 / 29 | 1.41 / 2.62 / 2.71 | 0.96 / 1.10 / 1.05 |
| Aluminium 3 mm | 29 | 3.27 | 1.06 |
| Polyethylene 3 mm | 3 / 29 | 1.54 / 1.94 | 1.06 / 1.08 |
| Polyethylene 5 mm | 29 | 2.29 | 1.19 |
| Iron 0.5 mm | 0.5 / 29 | 1.74 / 2.56 | 0.99 / 0.94 |
| Iron 1 mm | 29 | 4.28 | 1.16 |
| Copper 0.5 mm | 29 | 2.82 | 0.99 |
| Tungsten 0.2 / 0.3 mm | 29 | 2.95 / 3.51 | 1.00 / 1.15 |

These are fitted, so they show the form is adequate, not that it predicts. Two
checks do: refitted without one material it gives that material's rows at
0.83–1.03 (Al), 0.94–1.16 (Fe), 0.99 (Cu), 1.03–1.20 (W) and 1.16–1.39 (PE); and
in a flat-walled aluminium box (0.5 / 1 / 2 mm, 40 mm inside), which the fit never
saw, the raytrace reads 0.90 / 0.85 / 0.83 of the 3D adjoint, where the adjoint
itself reads 0.80 / 0.80 / 0.90 of Geant4 in the spherical cavity.

Not covered: walls thick enough for the dose to be carried by photons, and a
detector near one wall of a large box. The 1D `Spherical4Pi` engine still computes
the solid ball, so its curve reads 2–4× a hollow box for electrons.

### Deeper

Photon-carried, against the shell rows (`reference/shell_ae9`, a Si ball
of radius R/10 behind R):

| Shield | Depth (mm) | Corrected | Straight ahead |
|---|---|---|---|
| Aluminium | 8 | 1.32 | 7.7 |
| Iron | 5 / 10 | 0.97 / 1.05 | 16.8 / 31.2 |
| Copper | 5 | 1.01 | 18.4 |
| Tungsten | 5 / 10 | 0.81 / 0.93 | 9.3 / 13.6 |
| Tungsten | 1 / 2 | **0.48 / 0.53** | 16.6 / 4.8 |
| Polyethylene | 20 / 50 | **2.00 / 1.85** | 5.8 / 10.4 |

### Several materials

`tests/layered_shields.rs` holds the raytrace to the 1D Monte Carlo through the same
layers, in both orders, `Spherical4Pi`, AE9 electrons and AP9 protons (2026-12-22):

| Shield, outside in (mm) | Electrons | Protons |
|---|---|---|
| Al 1 + W 0.1 / W 0.1 + Al 1 | 0.99 / 1.08 | 0.99 / 0.99 |
| Al 2 + PE 3 / PE 3 + Al 2 | 1.00 / 0.99 | 1.02 / 0.98 |
| Al 1 + Cu 0.2 + PE 2 | 1.03 | 0.99 |

Not gated: electrons past their range, where bremsstrahlung carries the dose. There
the two part ways (Al 2 + W 0.5: 1.39, W 0.5 + Al 2: 0.63, Al 3 + W 1 + Al 1: 0.39) and
neither is a reference for the other.

Open, and pinned in the gates:

- **Tungsten 1–2 mm reads about half.** The photon flux there is 1.3–1.6×
  Geant4's; what is missing is the electrons a tungsten wall feeds a silicon
  detector, which a kerma response cannot see (and the march makes no
  photoelectrons: its electron flux behind tungsten is 0.3–0.8 of Geant4's).
- **Polyethylene 20–50 mm reads about double.** At 20 mm source electrons still
  get through and are over-transmitted 2–4×; the 10–30 keV photon band, which
  polyethylene barely absorbs, reads 1.5×.
- **Source electrons near the end of their range** are over-transmitted (Al
  8 mm electron flux 2–2.6× at 0.1–1 MeV): the march has no energy straggling.
- Against the ball shell rows at 0.5–5 mm (where the ball is not a point) the
  engine reads 1.3–2.1, as the 1D engine does (1.1–1.9).
- With a soft spectrum (exponential, 0.4 MeV e-fold) behind W 1 mm it reads 1.13
  of Geant4 (was 48×); behind Al 1 mm + Fe 1 mm + W 1 mm it reads 5.0e-5 rad/day
  against a 3D forward run's 2.6e-5 ± 26% / 3.2e-5 ± 3% and the 3D adjoint's
  4.4e-5 (was 2.9e-4).

### Spectra at the detector

Raytrace ÷ Geant4, flux in the detector by energy band, AE9 electrons (Geant4
track-length spectra in the embedded ball of the solid-sphere runs; a one-off
measurement, 2026-12-12, not a committed reference). Straight-ahead in brackets.

| Shield | Photons 0.03–3 MeV | Electrons 0.1–3 MeV |
|---|---|---|
| Polyethylene 20 mm | 0.69–0.96 (2.0–2.7) | 2.4–3.8 (3.2–5.6) |
| Aluminium 8 mm | 0.85–1.08 (2.4–3.1) | 0.90–2.6 (3.3–11) |
| Iron 10 mm | 1.01–1.43 (2.9–4.1) | 0.91–1.05 (2.9–6.9) |
| Tungsten 2 mm | 1.27–1.63 (3.6–4.7) | 0.37–0.47 (2.1–2.5) |
| Tungsten 5 mm | 1.17–1.54 (3.3–4.4) | 0.69–0.80 (2.7–4.9) |

Below 0.1 MeV the electron spectrum reads 0.2–0.6 of Geant4 behind metal (an
electron that crosses a substep boundary is entered at its birth energy, not
its slowed one), and the photon spectrum below 30 keV behind iron and tungsten
is statistics-limited in the reference.

Gates in `tests/deterministic_raytrace.rs`:
`electron_dose_matches_geant4_point_rows` (14 rows, 0.82–1.33),
`deep_electron_dose_against_geant4_thin_detector_rows`,
`deep_electron_dose_pinned_against_geant4_ball_rows`, and
`straight_ahead_electron_dose_overreads_geant4_point_rows`, which keeps the
uncorrected error a measured number. The electron comparisons in the table above
are of the straight-ahead engine against the 1D engine pinned to its own
straight-path model: they check the march, not the dose.

## Known v1 approximations

- **Straight-ahead** transport (no angular redistribution) — the same class of
  approximation as the 1D MC it mirrors and FASTRAD-style sector analysis. For
  electrons this is not a small approximation; `srtc raytrace` corrects it at
  the detector (section above).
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
| 3D MG adjoint, same shells | electron | ~17× pooled, single runs 8–170× (the STRAIGHT-AHEAD engine is the one that is high, see below; the harness also scores only the electron-response pass) |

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
