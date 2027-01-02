# Test audit — transport code coverage

This document maps automated tests to the production code they exercise. Use it to
distinguish **production transport tests** from **helper math**, **geometry-only**
checks, or **standalone duplicates** that should not replace real entry points.

Last updated: 2026-12-31 — every test's inputs, bounds and conditions were reviewed
(PR #179); see "What a test must do" below.

## What a test must do

- **Compare with something SRTC did not compute**: a closed form, an evaluation, a
  measurement or another code. A test that repeats the formula it checks passes when
  both are wrong: the bremsstrahlung angle test did.
- **Have a limit that comes from a source**: the sampling error (4σ, σ measured over
  seeds), the reference's own error, or a stated model difference. Not "what it read
  last time, and some room".
- **Fail if the code is broken**: count what was compared, and fail on zero. No
  `return` on missing data without `note_skip`.
- **Say when it holds a known error**: a test that pins a wrong value has `pinned` in
  its name or `PINNED` in its text. The right answer is a second test, with
  `#[ignore = "known fault: …"]`.

`./scripts/ci_run_tests.sh gaps` runs the tests of known faults; the nightly run warns
about each that passes, so that it is switched on.

### Limits measured over seeds

A suite that records its comparisons (`testsupport::record_ratio` and
`record_comparison`) asserts the limits that call returns. They come from
`tests/validation/seeds/<suite>.tsv`: each comparison's mean and standard deviation over
eight independent seeds, and the limits set from them, mean ± 4σ and at least 2%. A
comparison that claims agreement may always move closer to its reference; a known gap
is held on both sides. `scripts/seed_bands.py` measures them and states the whole rule.
The limits written in the test are the ones a reviewer allowed before any seed was run.
They hold for a comparison that has no statistics, and for checks of stored data.

After a change that moves a comparison on purpose, measure the suites that moved and
commit their tables with it:

```bash
./scripts/seed_bands.py run reference_deep_proton dose_depth_materials
```

A limit wider than the test's own is listed when the table is written. Look for the
reason first: more histories are better than a wider limit, and a lost particle is a
fault, not scatter.

## Categories

| Category | Meaning |
|----------|---------|
| **PRODUCTION** | Calls shipped transport entry points with real multigroup HDF5 (`TransportEngine`, `MultigroupXs`, `WorkflowRunner`, validation harness exports). |
| **PRODUCTION-HELPER** | Uses analytic / zero-σ cross sections (`AnalyticXs`, rustino gate) but still runs the real 3D track loop, detectors, and weight logic — not a duplicate implementation. |
| **VALIDATION-HARNESS** | Integration test wrapping a `src/validation/*` function also used by CLI `compare-*` commands. |
| **UNIT-HELPER** | Standalone math or I/O invariants (quadrature, variance, ENDF parse, CSG roots). OK when documented; does not replace transport regression. |
| **GEOMETRY-ONLY** | CSG ray tracing / path integration without full MG collision physics. |
| **STANDALONE-DUPLICATE** | Reimplements production logic inline without calling the production API — remove or rewrite. |
| **CLI-ONLY** | Reproducible via `srtc compare-*` but no dedicated `cargo test` wrapper yet. |
| **GATE-INTEGRITY** | Checks a property of the suite or the shipped inputs rather than the physics: reproducibility of a run, that every committed example still works. These fail for reasons no physics test can detect, which is why they are listed rather than folded into another category. |

## Integration tests (`tests/`)

| File | Category | Production entry points / notes |
|------|----------|----------------------------------|
| `production_transport_entrypoints.rs` | PRODUCTION | `TransportEngine::run` — explicit smoke tests for audit |
| `mono_forward_1d_3d.rs` | VALIDATION-HARNESS | `compare_mono_forward_1d_3d` |
| `reference_adjoint_dose.rs` | VALIDATION-HARNESS | 3D adjoint dose pinned vs the Geant4 adjoint reference |
| `species_production.rs` | PRODUCTION + VALIDATION-HARNESS | `WorkflowRunner` (3D forward pencil, `SurfaceDetector` leakage + species dose meshes) vs the multigroup library's own `T_forward`; `TransportEngine` 1D neutron yield; `validation::sphere_spectrum_dump::slab_species_spectra` per-species Si fluence vs Geant4 `thin_*` references. Pinned deficits with `#[ignore]`d targets |
| `electron_coupling.rs` | PRODUCTION | `MultigroupXs::sample_collision`, cross-species production |
| `electron_sphere_brems.rs` | PRODUCTION | 3D MC brems flag via sphere exit harness |
| `spherical_adjoint_debug.rs` | PRODUCTION | `MultigroupXs`, `spherical_adjoint_dose_g_cm2` |
| `scatter_angular_validation.rs` | PRODUCTION | `MultigroupXs::sample_collision`, HDF5 Legendre survey; P₀/self-scatter unit tests live in `mgxs.rs` |
| `adjoint_surface_coupling.rs` | PRODUCTION-HELPER | real `track_particle_3d` + `WorkflowRunner` with `AnalyticXs`; two ABSOLUTE gates against closed forms (Lambertian sphere `I/(pi R^2)`, vacuum `A*J/4`) rather than against another estimator, plus surface-placement invariance, volume→point convergence and the stated error against the scatter of 400 seeds |
| `adjoint_verification.rs` | PRODUCTION-HELPER | `track_particle_3d`, `AnalyticXs`, detector banks; `test_workflow_b_consistency` uses manual loops (not `WorkflowRunner`) |
| `adjoint_rustino_conservation.rs` | PRODUCTION-HELPER + UNIT-HELPER | `track_particle_3d` weight conservation; the tracker's isotropic scatter cosine; also `gauss_legendre` checks (UNIT-HELPER) |
| `rustino_gate.rs` | PRODUCTION-HELPER | `validation::rustino_gate::run_rustino_weighting_check` |
| `rustino_forward_1d_3d.rs` | PRODUCTION-HELPER | `validation::rustino_forward_1d_3d_compare`; PHITS deck writer smoke |
| `rustino_power_law_spectrum.rs` | PRODUCTION-HELPER | `validation::rustino_power_law::run_rustino_power_law_checks` |
| `raytrace_cube_analytic.rs` | GEOMETRY-ONLY | `RaytraceRunner`, analytic slant-depth formula |
| `raytrace_chord_distributions.rs` | GEOMETRY-ONLY | CSG ray trace of a sphere and a cube: off-centre chords, chord distributions, 4V/S |
| `raytrace_cube_3d_parity.rs` | GEOMETRY-ONLY + PRODUCTION | raytrace mean depth; one test vs 3D adjoint MC |
| `raytrace_curve_deck.rs` | GEOMETRY-ONLY | deck/curve I/O resolution |
| `raytrace_mcnp_geometry.rs` | GEOMETRY-ONLY | MCNP CSG parse + `RaytraceRunner` |
| `raytrace_multi_material.rs` | GEOMETRY-ONLY | layered slab path integration |
| `raytrace_sphere_1d_parity.rs` | GEOMETRY-ONLY | sphere raytrace vs 1D dose-depth curve |
| `raytrace_sphere_parity.rs` | GEOMETRY-ONLY + PRODUCTION | raytrace vs curve; one test uses `TransportEngine` |
| `raytrace_spectrum_parity.rs` | GEOMETRY-ONLY | spectrum raytrace vs 1D reference |
| `response_kernel.rs` | PRODUCTION | `srtc export-kernel`: folding a spectrum through the exported HDF5 operator must reproduce transporting that spectrum through `TransportEngine`. A kernel that disagrees with the engine it came from gives fast, confident, wrong answers, and nothing downstream of the export can catch it |
| `reproducibility.rs` | GATE-INTEGRITY | `TransportEngine::run` twice over, and across job counts. Same seed and same `--jobs` must be bit-identical; the parallel path must not depend on the chunking (`run_one_history` seeds from `seed + flat_index * 1_000_003`). A schedule-dependent RNG stream passes every physics band in this table while making results unreproducible. Carries an `#[ignore]`d target for the open sequential-vs-parallel seeding difference |
| `examples_smoke.rs` | GATE-INTEGRITY | Every committed input under `examples/` parses — by either schema, since the two stacks take different loaders — and every file it names exists. Needs no physics library, so it asserts unconditionally. The README quick start is run for real at trivial statistics, because that is the first command every new user types and nothing used to read the `examples/` tree at all |

### `crates/geometry/tests/spec.rs`

| Category | Notes |
|----------|-------|
| UNIT-HELPER | CSG surface/region integration spec tests |

## In-crate unit tests (`src/`)

Grouped by module; all live under `#[cfg(test)]` unless noted.

| Module | Category | Notes |
|--------|----------|-------|
| `transport/mod.rs` (12) | PRODUCTION | `TransportEngine` histories, geometry modes, paired ratio stats |
| `adjoint/data.rs` (3) | PRODUCTION | multigroup load / material lookup |
| `mc3d/mgxs.rs` (12) | PRODUCTION | `MultigroupXs`, `transfer_p0_coupling`, `sample_collision`, isotropic moments |
| `mc3d/track.rs` (4) | PRODUCTION | 3D history loop edge cases |
| `mc3d/workflow.rs` (6) | PRODUCTION | `WorkflowRunner` A/C workflows |
| `mc3d/detector.rs` (4) | PRODUCTION | surface/point/volumetric scoring |
| `mc3d/forward_source.rs` (10) | PRODUCTION | source normalization |
| `mc3d/source.rs` (5) | PRODUCTION | spectrum stratification |
| `mc3d/slab.rs` (7) | PRODUCTION | slab geometry builders |
| `mc3d/weight.rs` (11) | PRODUCTION | variance reduction weights |
| `mc3d/coupled.rs` (3) | PRODUCTION | cross-species coupling rules |
| `mc3d/config.rs` (5) | UNIT-HELPER | config parse defaults |
| `mc3d/diagnostics.rs` (5) | PRODUCTION | batch diagnostics |
| `mc3d/limits.rs` (3) | UNIT-HELPER | cutoffs |
| `mc3d/spherical_correction.rs` (2) | PRODUCTION | 4π correction factors |
| `mc3d/raytrace_dose.rs` (3) | GEOMETRY-ONLY | raytrace dose integration |
| `validation/convergence_tests.rs` (3) | PRODUCTION | cosine-weighted slab incidence quadrature |
| `validation/sphere_exit_spectrum_compare.rs` (2) | VALIDATION-HARNESS | parallel MC compare |
| `validation/slab_compare.rs` (4) | VALIDATION-HARNESS | slab dose compare |
| `validation/triple_compare.rs` (3) | VALIDATION-HARNESS | Shield2Dose vs 1D forward MC compare |
| `validation/shield2dose.rs` (7) | VALIDATION-HARNESS | IRENE file parse |
| `validation/oltaris_hi.rs` (8) | VALIDATION-HARNESS | OLTARIS regression |
| `validation/rustino_gate.rs` | PRODUCTION-HELPER | rustino preflight (via module tests if any) |
| `validation/rustino_forward_1d_3d_compare.rs` | PRODUCTION-HELPER | 1D/3D rustino compare |
| `validation/rustino_power_law.rs` | PRODUCTION-HELPER | power-law normalization |
| `raytrace/runner.rs` (6) | GEOMETRY-ONLY | raytrace runner |
| `raytrace/analytic.rs` (3) | GEOMETRY-ONLY | analytic depth |
| `raytrace/curve.rs` (6) | GEOMETRY-ONLY | curve load/interp |
| `raytrace/grid.rs` (3) | UNIT-HELPER | angular grid weights |
| `raytrace/path.rs` (2) | GEOMETRY-ONLY | path integration |
| `raytrace/spectrum.rs` (2) | GEOMETRY-ONLY | spectrum raytrace |
| `raytrace/mcnp.rs` (4) | GEOMETRY-ONLY | MCNP deck parse |
| `physics/geometry/*.rs` | PRODUCTION / UNIT-HELPER | slab/spherical geometry for 1D MC |
| `physics/tables.rs` (8) | UNIT-HELPER | table interpolation |
| `physics/interpolate.rs` (1) | UNIT-HELPER | interpolation |
| `physics/mod.rs` (4) | UNIT-HELPER | physics loader smoke |
| `physics/cuts.rs` (3) | UNIT-HELPER | energy cuts |
| `physics/ion.rs` (5) | UNIT-HELPER | ion stopping |
| `physics/hadronic/*` | UNIT-HELPER | channel IDs, fragmentation, fallback |
| `physics/lepton/.../bremsstrahlung.rs` (1) | UNIT-HELPER | brems sampling |
| `io/mod.rs` (32) | UNIT-HELPER | deck/TOML parse, spectrum I/O |
| `tally/mod.rs` (5) | PRODUCTION | dose tally math |
| `variance.rs` (2) | UNIT-HELPER | SEM used by MC scoring |
| `parallel.rs` (2) | UNIT-HELPER | rayon chunking |
| `data/*.rs` | UNIT-HELPER | ENDF/XCOM/NIST pipeline |
| `main.rs` (6) | UNIT-HELPER | CLI arg parse smoke |

## `srtc-data` crate tests

| Module | Category | Notes |
|--------|----------|-------|
| `multigroup/mixing.rs` (4) | UNIT-HELPER | material mixing invariants |
| `multigroup/matrices.rs` (5) | UNIT-HELPER | transfer matrix assembly |
| `multigroup/kernels.rs` (5) | UNIT-HELPER | group-collapse kernels |
| `multigroup/groups.rs` (6) | UNIT-HELPER | energy group mesh |
| `multigroup/energy_spec.rs` (9) | UNIT-HELPER | spectrum integration |
| `multigroup/legendre.rs` (4) | UNIT-HELPER | Pₙ scattering moments |
| `multigroup/stopping_lookup.rs` (1) | UNIT-HELPER | stopping table lookup |
| `endf6.rs` (1) | UNIT-HELPER | ENDF parse |
| `electron_endf.rs` (1) | UNIT-HELPER | electron ENDF |

## `crates/geometry` in-crate tests

| Module | Category | Notes |
|--------|----------|-------|
| `surface.rs` (9) | UNIT-HELPER | surface eval |
| `roots.rs` (6) | UNIT-HELPER | quadratic/cubic roots |
| `raytrace.rs` (5) | GEOMETRY-ONLY | CSG ray march |
| `parser.rs` (3) | UNIT-HELPER | deck parse |
| `geometry.rs` (2) | UNIT-HELPER | region tree |
| `region.rs` (3) | UNIT-HELPER | region containment |
| `bounds.rs` (3) | UNIT-HELPER | AABB |

## Removed / consolidated duplicates

Previously `scatter_angular_validation.rs` had **STANDALONE-DUPLICATE** tests:

- `mc_sample_mu_from_transfer_is_isotropic_by_design` — inline RNG, not `MultigroupXs::sample_collision`
- `transport_corrected_self_scatter_matches_sn_self0` — duplicated formula from `mgxs.rs` without calling `transfer_p0_coupling`

Both removed. Coverage now:

- `scatter_angular_validation::one_d_and_three_d_share_isotropic_p0_angular_model` (production `sample_collision`)
- `mc3d::mgxs::isotropic_moments_near_zero_mean`
- `mc3d::mgxs::transport_corrected_self_scatter_matches_sn_self0` (calls `transfer_p0_coupling`)

## Known follow-ups (not regressions)

- `adjoint_verification::test_workflow_b_consistency` — manual track loops instead of `WorkflowRunner` for Workflow B.
- `adjoint_rustino_conservation` — `sn_gauss_legendre_*` is UNIT-HELPER; acceptable but not transport regression.

## CLI-only validation (no dedicated `cargo test`)

| CLI command | Harness module |
|-------------|----------------|
| `compare-phits` | `validation::phits_compare` |
| `compare-transport-modes` | `validation::transport_modes_compare` |
| `compare-all` | `validation::triple_compare` |
| `compare-shield2dose` | `validation::shield2dose` |
| `compare-oltaris` | `validation::oltaris_hi` |

## A skipped test covers nothing

Most tests in the PRODUCTION and VALIDATION-HARNESS rows check for their HDF5
library and return early when it is absent, so the suite stays runnable on a
fresh clone. They still report `ok` when they do that, so this table overstates
coverage for any run where the data was missing.

`SRTC_REQUIRE_DATA=1` turns every such skip into a panic (`src/testsupport.rs`).
CI sets it for the physics tier. Locally, leave it unset — but a test that
printed `skip:` did not exercise the entry point this table credits it with.

## Running production-focused tests

```bash
# Fast analytic 3D reciprocity (no HDF5)
cargo test --release --features geometry_3d --test adjoint_verification

# Production entry-point smoke (needs processed JENDL data)
cargo test --release --features geometry_3d --test production_transport_entrypoints

# Scatter angular (production MultigroupXs::sample_collision)
cargo test --release --features geometry_3d --test scatter_angular_validation

# 3D adjoint dose vs the Geant4 adjoint reference (slow)
cargo test --release --features geometry_3d --test reference_adjoint_dose
```

See also `docs/VALIDATION_REFERENCE.md` and `docs/CLAUDE_GETTING_STARTED.md`.
