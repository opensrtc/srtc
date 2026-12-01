# Light ions in the 3D adjoint: 1D curves + sector analysis

Status: implemented 2026-11-29 (`src/mc3d/light_ion_curve.rs`); its gate against
forward 3D pinned 2026-11-30 (curve/fwd 0.953 at 1 mm, 1.136 at 5 mm Al).

## Why

The 3D adjoint used to transport alphas, ³He, deuterons and tritons. For
spacecraft they are a very small share of dose and flux, and they barely
straggle laterally. Protons, electrons, photons and, to a lesser extent,
neutrons carry most of the dose. Transporting light ions in the adjoint made
the operator more expensive and the estimator heavy-tailed (the transposed
ion-table production, the expected-value hadron branch, light-ion local
kerma), and the residual alpha forward ↔ adjoint mismatch (+9% at 5 mm Al) was
never explained. A 1D transport curve covers what these species need.

## What changed

**Adjoint (every route).** The light-ion environments are stripped from the
adjoint source (`strip_light_ion_groups` on the source current and on the
detector response, so no adjoint history is born in a light-ion group), and
`MultigroupXs::light_ions_live` stays false. The affected routes are:

| Route | Change |
|---|---|
| `srtc mc3d` pure adjoint (`src/main.rs`) | Source and response light-ion groups zeroed. A light-ion *primary* hands the transport primary to the first non-light environment. With only light-ion environments there is no transport, just the curve |
| Full-species passes (`adjoint_species::adjoint_passes_for`) | A light-ion source has no passes |
| Surface coupling (`workflow::boundary_flux_birth_groups`) | No stage-1 births in light-ion groups, so stage 2 carries no light-ion boundary flux. Forward light ions *made by protons* in stage 2 remain, as in any forward run |
| Sphere harness (`spherical_run::run_adjoint_material`) | A light-ion source returns the curve-sector dose. The multilayer harness refuses one |
| `detector-report` | Light-ion sources are skipped, with a warning (that report has no light-ion columns) |

**Forward 3D is unchanged.** Light ions are still transported, and p → light-ion
production is still on.

`SRTC_ADJ_LIGHT_IONS_3D=1` brings back the old adjoint behaviour, for
diagnostics only.

## The curve path

1. For each light-ion environment (a `[forward_source]` region source or a
   `[[forward_source.extra]]`), the 1D forward MC (`TransportEngine`) runs in
   `Spherical4Pi` with an Al shield. The detector is a thin slab of the run's
   `detector_response_material` (Si by default) with the run's
   `detector_areal_g_cm2` (1e-3 by default), which is the same thin-detector
   response the adjoint folds. The ion cut is lowered from the 1D default
   10 MeV/n to 1 MeV/n, so SPE alphas behind thin shields are kept. The depth
   ladder is log-spaced from 0.01 to 100 g/cm² with 6 points per decade.
   Sampling is FixedPerBin, so the high-energy tail is sampled. The curve is
   seeded from the run seed.
2. For each scored detector, a Fibonacci 4π fan (1024 rays) is traced through
   the mc3d `Geometry` (`slant_depths_from_point`, the code under
   `raytrace_dose`). The detector's light-ion dose is the solid-angle mean of
   `curve.dose_at(Σρℓ)`, interpolated log-log, using material densities from
   the transport's own cross-section object.
   * **Point detector:** one fan from the point.
   * **Volume detector** (surface coupling's scoring volume, or a volume-born
     pure adjoint): fans from 32 points sampled uniformly in the region, by
     rejection in its bounding box with the `which_region` tie-break, then
     averaged. This gives the volume-averaged dose that the F6-style tally
     reports.
3. The result is added into the detector's `dose` and into the
   `dose_by_species` alpha / he3 / deuteron / triton columns (pure adjoint).
   It is reported as `light_ion_dose` (per detector and run-level, with the
   curves and settings) and flagged `light_ion_method = "1d_curve_sector"`,
   with a log line per detector.

Knobs (environment variables):

| Variable | Sets | Default |
|---|---|---|
| `SRTC_LIGHT_ION_CURVE_EMIN` | ion cut [MeV/n] | 1 |
| `SRTC_LIGHT_ION_CURVE_HISTORIES` | histories per bin per depth | 200 |
| `SRTC_LIGHT_ION_CURVE_PER_DECADE` | depth-ladder points per decade | 6 |
| `SRTC_LIGHT_ION_CURVE_RAYS` | rays per fan | 1024 |
| `SRTC_LIGHT_ION_CURVE_VOLUME_POINTS` | sample points per volume detector | 32 |

## Units

The adjoint source is `SourceSpectrum::from_irene_fluence`:
`J_g = ∫_g φ dE × fluence_scale`, where φ is the omnidirectional IRENE
differential fluence per unit time. The adjoint dose is
`mean score × MEV_TO_J·1e3·J_PER_KG_TO_RAD`, which is rad per the spectrum's
time unit (rad/day for a per-day file). Unshielded, it is `Σ J_g R_g · conv`.

The curve takes the same fluence points × the same `fluence_scale`.
`Spherical4Pi` has `fluence_scale()` = 1, which is the
`shield2dose_config` / `spherical_4pi_compare` configuration that sets the 1D
next to `spherical_adjoint_dose_mm` on one IRENE file against one rad/day
reference. `RunResult::dose_rad_day` is Σ(weight × MeV)/mass with the weights
summing to ∫φ dE, so it is in the same unit. **No conversion factor is
applied.** `tests/light_ion_curve_adjoint.rs::curve_is_in_the_adjoint_normalization`
pins this: a flat 200–800 MeV alpha band at 0.01 g/cm² must read
Σ J_g R_g · conv within 5% (measured 0.9993).

## Limitations

* **Al-equivalent.** Each ray is read as aluminium of its total g/cm², as in
  the raytrace's `curve_dose_rad_day` cross-check. The result is not
  material-aware.
* **Reaction products.** Products of light-ion reactions appear only as far as
  the 1D engine transports them, in 1D. None is transported through the 3D
  geometry.
* **No flux or spectra.** The adjoint reports no light-ion flux or spectra,
  only dose.
* **No uncertainty.** The curve's MC noise is not propagated into `dose_unc`.
* **Light ions made by protons** are absent from every adjoint, as before
  (`mgxs::p_to_light_ion_in`).
* **Region sources only.** Beam or HDF5 sources get no curve. A warning says
  so, and their light-ion strength is still stripped.
* **Workflow B** (`adjoint_surface_forward`) has no absolute dose to add the
  curve to. A warning says so.
* **Viewer point mode** sums only the e/γ/p/n blocks of `adjoint_spectrum` into
  its per-run total, so the point-mode panel does not yet show the curve dose
  (it is in `detectors[].dose` and `light_ion_dose`). Surface-coupled jobs read
  the volume detector's `dose`, which includes it.

## Validation

`tests/helium_3d.rs::alpha_curve_sector_vs_forward_3d` compares the
curve-sector dose with forward 3D on the 80–600 MeV flat alpha band at 1 and
5 mm Al. First validation run (2026-11-30, seeds 21 / 22, 16 000 forward
histories): curve/fwd **0.953** at 1 mm (forward ± 0.7%) and **1.136** at 5 mm
(forward ± 3.4%) — the same direction as the retired 3D adjoint's 0.955 / 1.087.
Pinned bands, about ±3σ of the forward run: 0.91–1.00 at 1 mm, 1.03–1.25 at 5 mm.
Open: the 5 mm excess (+14%); light ions are a small share of a spacecraft dose.
The retired gates were `alpha_source_forward_adjoint_reciprocity`,
`helium_columns_are_live_only_with_a_helium_source` and the ignored
`alpha_reciprocity_by_species_diagnostic`.
