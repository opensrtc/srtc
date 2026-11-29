# Known issues — sphere_dose 3D forward MC

## 3D forward isotropic-boundary-source dose had a geometry-dependent normalization error

**Status: FIXED** (`exterior_source_area_factor`, `src/mc3d/spherical_forward_run.rs`).
The 3D-forward dose omitted the isotropic-boundary-source area factor `π R_s²`
(R_s = `forward_exterior_radius`). A cosine/solid-angle exterior source of radius
`R_s` produces interior fluence `Φ = N/(π R_s²)`, so the per-source-particle dose
must be multiplied by `π R_s²` to be an absolute dose — matching the Geant4
normalization `dose = edep/mass · Φ · π R_s² / N`. The fix multiplies the dose by
`π R_s²` in `solid_sphere_forward_core` (solid) and `run_forward` (cluster).

**Validated:** the detector-size sweep (100 MeV, 1 mm, vary detector) went from
`dose_3d` varying 8× to **flat**; the depth sweep went from `3d/1d` varying ~71×
to **flat ~0.30**; and applying `π·al_outer²` to the committed spectrum baseline
collapses the `3d/1d` crossover `22.7 → 10.1 → 0.41` to a flat **~1.6×**.

**Remaining residual — mostly NOT physics (corrected 2026-11-23):** the ~2–3×
absolute offset vs the 1D forward recorded here was largely two harness faults,
both now fixed at source (docs/ELECTRON_ADJOINT_CHMS_LOG.md, M5):
(1) in `FixedPerBin` mode every absolute was divided by N twice (stratified birth
weight `current/hpg`, then `/N` again) — results scaled as 1/N; (2) the exterior
source birthed uniform-μ while this normalization (and Geant4) assume cosine —
half the centre fluence. Closed-form check after the fix: unshielded-limit photon
flux 1.02 per unit incident fluence, N-independent. `SRTC_SPHERE_COSINE_SOURCE=0`
restores the old uniform-μ law as a diagnostic. The earlier note that cosine
"hurt depth-flatness" was measured against the 1D stack with both faults in place.

### Original symptom (pre-fix)
The 3D forward MC center-dose in a solid Al sphere (`solid_si_sphere_forward_mm`
/ `spherical_forward_dose_mm`, `src/mc3d/spherical_forward_run.rs`) does not match
the absolute Geant4 / 1D-Spherical4Pi reference, and the error **flips sign and
magnitude with detector/geometry scale**:

| geometry (1 mm Al, proton AP9) | 3D forward | reference | error |
|---|---|---|---|
| committed `forward_1d_3d` (Si detector r≈0.134 cm) | 46.8 rad/day | 1D 4.63 / S2D 5.23 | **+900%** |
| Geant4-faithful (Si detector r = R/10 = 0.01 cm) | ~2.5e-3 rad/day | Geant4 4.48 | **~4000× low** |

Shrinking the Si detector radius 0.134 cm → 0.01 cm swings the dose ~47000× — but
dose is energy-per-**mass** and should be nearly detector-size-independent. So the
absolute normalization is wrong, geometry-dependently, in **both** directions.

### Root cause (localized, not yet fixed)
- Dose scoring itself is correct and per-mass:
  `dose_contrib = weight × energy_loss / region_mass` (`src/mc3d/detector.rs`).
- The exit correction is a **no-op for protons** (`transmission` returns 1.0 for
  hadrons; `src/mc3d/spherical_correction.rs`), so it is not involved here.
- The source is a `SphericalExteriorSource` (`src/mc3d/forward_source.rs`): births
  on a sphere of radius `R_s = forward_exterior_radius`, cosine-inward, with
  `weight = group fluence`. The dose is `Σ(weight·edep/mass)/N` with **no source-
  area (`π R_s²`) factor**, and `R_s` differs per path (solid uses `al_outer`;
  cluster uses `al_outer + source_extent`). A cosine boundary source gives
  interior fluence `Phi = N/(π R_s²)`, so the estimator is missing a
  geometry-dependent area factor. Getting it right requires deriving the correct
  boundary-source dose normalization and re-validating the 3D forward against the
  1D Spherical4Pi (which *does* match Shield2Dose/Geant4 to a few %).

### What is NOT the cause
- **Not flux vs fluence.** The `geant4/sphere_dose/spectra/*.txt` differential-
  fluence values are byte-identical to the IRENE export the validated path uses
  (e.g. AP9 0.1 MeV → `3.914661e8` in both), and `from_irene_fluence` integrates
  them identically.
- **Not the STEP mesh.** STEP ≡ CSG at the dose level (3.8e-3 vs 2.5e-3 at 1 mm),
  consistent with the geometry-level raytrace + mass parity (PRs #94, #95). The
  imported mesh reproduces the analytic sphere; this normalization issue is a
  property of the forward-MC estimator, independent of the geometry source.

### Reproduce
```
python3 geant4/sphere_dose/scripts/compare_step_spheres.py --particle proton
```
Emits `out/ap9_proton_step_vs_geant4.csv` with `srtc_step_rad_day`,
`srtc_csg_rad_day`, `geant4_rad_day` — note `srtc_step ≈ srtc_csg` (the valid
result) while both diverge from `geant4` (the normalization issue above).
