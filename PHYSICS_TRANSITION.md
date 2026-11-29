# Physics Transition Plan — 3D Monte Carlo (`geometry_3d`)

Phase 2 built the **structure** of 3D Monte Carlo transport (tracking loop,
geometry queries, variance reduction, detectors, HDF5 I/O, workflow
orchestration, ray-trace dose coupling) with the collision/scatter physics
stubbed.

**Phase 3 wired the real physics** into that structure as a **multigroup Monte
Carlo** using the project's existing coupled multigroup matrices
(`crate::adjoint::MultigroupData` / `srtc_data`) and stopping-power tables
(`crate::physics::PhysicsTables`). The 1D forward and S\_N adjoint physics are
untouched, and the no-feature build/test is unchanged.

The key consistency property — the adjoint transfer operator is the **transpose**
of the forward operator (`t_adjoint` vs `t_forward`, the same data the S\_N
solver relies on) — is what makes the forward and adjoint Monte Carlo
cross-section-consistent and is why reciprocity holds.

This document records what is now **wired**, and the remaining honest TODO list.

---

## WIRED in Phase 3

### W1. Cross sections — `mc3d::mgxs`
New module with a `CrossSections` trait and two implementations:

* **`MultigroupXs`** — On-disk libraries store **mass macroscopic** σ [cm²/g] (the natural
  form for areal paths in g/cm²). The 3D MC converts to **volume macroscopic**
  σ [1/cm] = σ_mass × ρ at query time. Collision distances prefer `sigma_transport`
  (transport-corrected removal). `Σ_s` is the `l=0` row
  sum (forward) or column sum (transposed → adjoint) of the transfer matrix; outgoing-group
  sampling uses the (forward / transposed) `l=0` transfer matrix; energy↔group mapping from
  coupled group energies.
* **`AnalyticXs`** — a self-contained uniform isotropic single-/multi-group model
  used by the verification tests so they need no on-disk HDF5.

Scattering follows the **P₀ collapsed transport-corrected** scheme the library is
built with: l=0 transfer weights (with within-group self-scatter
corrected by the diagonal l=1 moment already in `sigma_transport`), and
isotropic post-collision μ. Direction rotation
`u' = μu + √(1−μ²)(cosφ a + sinφ b)` is in `mgxs::rotate_direction`.
[`sample_mu_from_moments`] is retained for tests and future full-Legendre mode.

### W2. Collision physics — `mc3d::track::track_particle_3d`
The verbatim scatter stub is gone. The loop now:
* samples the collision distance from the real `Σ_t(group, material)` in [1/cm] (infinite
  in void, so the particle streams to the boundary);
* applies **continuous slowing** from `PhysicsTables` on each segment (electrons: range
  kill; protons: weight × `(E−ΔE)/E` on boundary segments only) **only when not using
  multigroup cross sections** — with `MultigroupXs`, in-flight CSD is disabled so removal
  is not double-counted against `Σ_tr` and group-to-group collisions;
* survival-biases the weight by the mode-appropriate `Σ_s/Σ_t` (implicit
  capture; `weight::implicit_capture`);
* samples the outgoing group from the forward operator (forward mode) or the
  transposed operator (adjoint mode), then samples `(μ, φ)` and rotates;
* forward uses `t_forward`, adjoint uses `t_adjoint`.

**Void regions** stream (Σ_t = 0); only **world** regions kill (geometry crate fix).

### W3. Point-detector next-event estimator — `mc3d::detector::PointDetector`
`contribution = weight · (1/4π) · exp(−τ) / r² · R(E)` with the **real optical
depth** `τ = Σ Σ_t·ℓ` accumulated by ray-casting through the geometry
(`trace_ray` with `Σ_t(group, material)` as the per-region "density"), **clipped
at the detector distance**. In vacuum this reduces to the analytic `1/(4πr²)`.

### W4. Volumetric dose / LET — `mc3d::detector::VolumetricDetector` + `track::deposit_volume`
`energy_loss = S_mass(E, particle, material)·ρ·step` from `PhysicsTables`
stopping power; dose = `weight·energy_loss / region_mass`; LET in MeV·cm²/mg =
`S_mass / 1000`, binned into the log-LET spectrum. Track-length flux is real.

### W5. Adjoint source scoring — `mc3d::source::adjoint_score_at_source`
Real `Score = W† · J(E, position)`: the particle energy selects the source group
and its position selects the (optional) source region. Forward and adjoint use
the same `SourceSpectrum` definition. Production spherical/slab benchmarks score on
**first entry** into the physical source region (`SourceSpectrum::from_irene_fluence`).

### W5b. Forward multigroup source sampling — `mc3d::forward_source`, `TransportConfig::source_sampling`
Reuses 1D [`HistorySamplingMode`]: **`fixed_per_bin`** fires `n_histories` primaries in
each nonzero multigroup bin of the primary particle block (proton/electron/photon hadron
block separately), with birth weight `current[g] / n_histories` so the weighted sum
estimates `Σ_g current[g]`. **`population`** (default) draws group ∝ `current[g]` with
weight = `current[g]`. IRENE compare harnesses (`compare-forward-1d-3d`, PHITS cluster)
use `fixed_per_bin` to match 1D Shield2Dose `FixedPerBin` and PHITS band fractions.
The reciprocity benchmark uses point-detector **next-event** scoring on both passes.

### W6. Surface-source position/direction sampling — `mc3d::detector::SurfaceSource::sample`
**DONE.** Uniform by area on any closed surface — sphere, `RPP`/`BOX`, `RCC` and `MESH`
(STEP) — via `geometry::SurfaceSampler`, with the polar cosine sampled *within* its bin
rather than pinned at the midpoint, and the birth nudged clear of the surface (a point at
`f == 0` belongs to no region and is killed before its first step). Unbounded surfaces
have no uniform distribution and are refused rather than approximated.

### W7. Track options & debug output — `mc3d::track::TrackOptions`, `mc3d::workflow`, CLI
`TrackOptions { record_tracks, max_track_points, max_collisions }` is plumbed
through `track_particle_3d` and the `WorkflowRunner`. Recording is **off by
default**; `WorkflowRunner::enable_tracking(max_tracks, max_points)` turns it on
and caps the number of recorded tracks. Tracks carry `adjoint_detector_id` (so
adjoint tracks render dashed) and event markers; Workflow B records both the
adjoint and forward passes. A feature-gated `srtc mc3d` subcommand
(`src/main.rs`) drives it end-to-end (see "Generating tracks for the viewer").

### W8. Spherical 4π validation — `validation::spherical_4pi_compare`, `mc3d::spherical_run`
CSG geometry: central void + solid Al shell + external source void + world kill
(`mc3d::slab::build_spherical_al_shell_geometry`). CLI: `compare-spherical-4pi`
(Shield2Dose electrons, OLTARIS protons, OLTARIS HI flux integrals 1D-only).
See `docs/mc3d-3d-transport.md` for program flow.

### W9. Transport mode comparison — `validation::transport_modes_compare`
CLI: `compare-transport-modes` — 1D forward MC vs 3D adjoint MC at each Shield2Dose
depth (slab or `Spherical4Pi` geometry flag).

---

## REMAINING TODO (honest gaps)

| # | Area | Current | Real physics still needed |
| - | ---- | ------- | ------------------------- |
| R1 | **Anisotropic scatter** | P₀ collapsed + isotropic μ; `sample_mu_from_moments` kept for tests / future full-Legendre mode | Optional `FullLegendre` angular sampling for 3D-only benchmarks; validate vs PHITS at intermediate Al depths |
| E1 | **Weight-window Russian roulette** | ✅ Applied in `track_particle_3d` when `w < weight_min`; survival to `ww_survival_multiplier × threshold` | Tune `ww_lo` / `ww_survival_multiplier` per benchmark; optional per-region windows |
| E2 | **Splitting with daughter histories** | ✅ Geometry-importance and upper-window splits enqueue `n−1` daughters on the secondary stack; weight conserved | Deep-shield electron runs: combine with R5 exit correction so splits are not the primary fix |
| R2 | **Environment source spectrum** | `SourceSpectrum` from IRENE CSV or **`source_spectrum.h5`**; white-boundary forward in void region; **`transport_geometry`** sets fluence scale (slab 0.25 / 4π 1.0); spherical forward example in `examples/mc3d_forward/spherical_space.toml` | Per-surface **area samplers** for non-spherical launch surfaces. |
| R3 | **Non-spherical surface sources** | ✅ **DONE** — `geometry::SurfaceSampler` covers sphere / `RPP` / `BOX` / `RCC` / `MESH` by area; `AdjointSource::AtSurfaceDetector` and `AtVolumetricDetector` sample for real (area-uniform / volume-uniform by rejection) instead of returning the origin | Unbounded surfaces (planes, infinite cylinders/cones) still need the caller to bound them — they have no finite area to be uniform over. |
| R4 | **Secondaries** | ✅ Forward/adjoint cross-species enqueue coupled secondaries (brems, Compton, nuclear γ via `HadronsWithPhotons`); forward discrete hadronic products from `PhysicsTables` compete with multigroup collisions | Finer hadronic product angular distributions; explicit neutron block in multigroup layout. |
| R5 | **Coupled lepton/photon & heavy-ion transport** | `CoupledMask` + cross-species secondaries; **Spherical4π exit correction**; HI/light ions in hadron MG block + tabulated ion stopping in 3D CSD; OLTARIS HI cluster via flux-weighted per-species 3D forward; **`--max-secondary-stack`** + periodic tally HDF5 checkpoints for long jobs | Dedicated HI multigroup layout; AE9 cluster PHITS normalization gap (~10⁵× at 0.1 mm — EGS secondary / source-weight physics) |
| R6 | **Detector energy binning & spatial map** | ✅ Tallies use `CrossSections::group_of_energy`; volumetric spatial map bins via region AABB (`geometry::Aabb`) | Finer spatial grids / non-AABB mesh tally (future). |
| R7 | **Ray-trace dose-vs-depth supplier** | geometry/solid-angle averaging real; `dose_vs_depth` is a caller closure | Wire `mc3d::raytrace_dose` to the existing 1D `TransportEngine`/`PhysicsTables` depth-dose response. |

Grep `src/mc3d` for `TODO` / the `R*` notes to find the exact sites.

---

## Generating tracks for the viewer

```bash
cargo run --features geometry_3d -- mc3d \
    --config examples/mc3d_adjoint/mc3d_demo.toml \
    --track-output out/mc3d_demo/tracks.json \
    --debug --max-tracks 2000
```

This parses the CSG geometry (`examples/mc3d_adjoint/mc3d_demo.mcnp`), loads the coupled
multigroup matrices + stopping power from `data/processed/jendl-5`, builds a
`DetectorBank` from the geometry's `FC` detector cards, runs the configured
`WorkflowRunner`, and writes `tracks.json` (+ `tally.json` next to it). Load
`tracks.json` in the `viewer/` to inspect forward (solid) and adjoint (dashed)
tracks. Track recording is off unless `--track-output` or `--debug` is given.

---

## Rustino weighting preflight

Before running real-particle 1D/3D compare experiments, run the **rustino**
(zero-σ, scoring-only) preflight gate to validate source normalization and
geometry weighting:

```bash
cargo run --features geometry_3d -- compare-mono-forward-1d-3d --particle proton --energy-mev 100
cargo run --features geometry_3d -- compare-transport-modes
```

Preflight runs automatically (first three depths) unless `--skip-rustino-preflight`
is set. Forward checks 1D corrected transmission ≈ 1 and 3D track length > 0;
adjoint checks 1D rustino exit response vs 3D adjoint MC with `AnalyticXs`
(zero σ). Standalone harness: `compare-rustino-forward-1d-3d`.

---

## Test status

| Test | File | Status | Tolerance / reason |
| --- | --- | --- | --- |
| `test_point_detector_next_event` | `tests/adjoint_verification.rs` | **passes** | next-event vs analytic `1/(4πr²)` within **1%** (vacuum) and `exp(−Σt r)` attenuation within 1% |
| `test_adjoint_forward_reciprocity_3d` | `tests/adjoint_verification.rs` | **passes** | forward (source→detector) vs adjoint (detector→origin) agree within **3σ** over 20 000 histories each, same (transposed) cross sections |
| `test_workflow_b_consistency` | `tests/adjoint_verification.rs` | **passes** | surface source collected on r=10, HDF5 round-tripped, restarted forward → downstream track-length flux within **5%** of pure-forward |
| `test_adjoint_source_region_scoring` | `tests/adjoint_verification.rs` | **passes** | slab adjoint scores `W·J` on first entry into source void |
| `test_spherical_adjoint_attenuates_with_thickness` | `tests/adjoint_verification.rs` | **passes** | analytic spherical shell: mean score drops with Al thickness |
| `multigroup_sigma_uses_volume_macroscopic` | `tests/spherical_adjoint_debug.rs` | **passes** | `MultigroupXs` returns σ [1/cm] = σ_mass × ρ |
| `irene_proton_dose_decreases_with_spherical_shield` | `tests/spherical_adjoint_debug.rs` | **passes** | full IRENE proton fluence: 3D dose decreases with depth |
| `test_surface_detector_export_import` | `tests/adjoint_verification.rs` | **passes** | HDF5 round-trip; total weight preserved, spectrum L1 < 0.01 |

### Notes on the benchmarks

* The verification tests use `AnalyticXs` (a uniform isotropic model), so they
  run with **no dependency on the on-disk HDF5 libraries** and are deterministic
  (fixed seeds). For a single group the forward and adjoint operators coincide
  (a 1×1 matrix is its own transpose), giving an exact reciprocal pair; the mode
  flag still threads through `Σ_s`, the group sampler, and `implicit_capture`, so
  both code paths are exercised.
* `test_workflow_b_consistency` validates the **surface-source collection / write
  / restart** machinery that Workflow B is built on (forward → collect on r=10 →
  HDF5 → restart forward), comparing downstream track-length flux to a pure
  forward calc. The full adjoint-importance surface-source variant uses the same
  machinery; with stopping-power tables the track-length flux becomes absorbed
  dose (W4).

| `test_surface_detector_export_import` | `tests/adjoint_verification.rs` | **passes** | HDF5 round-trip; total weight preserved, spectrum L1 < 0.01 |

Full 3D program flow and validation command reference: **`docs/mc3d-3d-transport.md`**.

**Phase 1 validation (harnesses, benchmarks, reproduction):** see
[`docs/VALIDATION_REFERENCE.md`](docs/VALIDATION_REFERENCE.md) for the validation matrix,
Rustino preflight workflow, adjoint validation ladder, dose-depth results (CSD fix, thin-shield offsets), PHITS void
checks, transport-mode reciprocity findings, CLI invocations, and open items for the next
model pass.

**Adjoint 1D vs 3D debug ladder:** When proton adjoint gaps appear (e.g. ~33% at thin Al),
run the ordered checks in [`docs/adjoint-validation-strategy.md`](docs/adjoint-validation-strategy.md)
before attributing the gap to scattering angle. **Initial finding:** Rustino (σ=0) agrees
to <1% at 0.1–10 mm; 1D and 3D both use isotropic μ after P₀ collapse — inter-solver angular
mismatch is not the primary thin-Al driver. Tests: `adjoint_rustino_conservation`,
`scatter_angular_validation`.

