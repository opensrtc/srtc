# CSD transpose — Phase 0 result (Option A refuted; problem reframed)

Phase 0 tested Option A of `docs/CSD_TRANSPOSE_SCOPE.md` — "the matrix CSDA is reciprocal, so
refine it to correct range and use it for electrons." Two surprises, both from measurement.

## Surprise 1 — the matrix CSDA is *already* correct-range at 200 groups

Forward pencil-beam CSDA-range check (`tests/electron_csd_range_phase0.rs`,
`electron_range_in_al`), mean stopped-path / ESTAR CSDA range, 200-group `jendl-5`:

| E (MeV) | matrix CSD | operator-split (production) |
|---|---|---|
| 0.5 | **0.97** | 0.83 |
| 1.0 | **0.98** | 0.88 |
| 2.0 | **0.93** | 0.91 |

So the `electron_range_diag` docstring was **stale** (it claimed operator-split over-ranges 3×,
matrix correct). Current reality: the **matrix CSD range is correct (0.93–0.98)** and the
**operator-split under-ranges 10–17 %**. No group refinement is needed for range — Option A's
premise ("refine to fix range") was already satisfied at 200 groups.

## Surprise 2 — but matrix CSD makes the *dose* far worse (Option A refuted)

End-to-end SRTC electron adjoint dose on the Spherical4Pi Al sphere
(`srtc compare-library-selection`, 300 histories) vs the Shield2Dose ≈ Geant4 reference:

| depth | op-split (rad) | matrix (rad) | S2D ref | op-split/ref | matrix/ref |
|---|---|---|---|---|---|
| 1 mm | 869 | 38.3 | 290 | 3.0× | **0.13×** |
| 2 mm | 189 | 1.37 | 58.7 | 3.2× | **0.02×** |
| 10 mm | 1.0e-3 | 4.2e-7 | 0.136 | 0.008× | **3e-6×** |

Switching to matrix CSD trades op-split's shallow **over**-prediction (3×) for a massive **under**-
prediction (0.13× shallow) and collapses the deep dose even harder. **Option A does not fix the
electron dose.**

## Why: reciprocity is necessary but not sufficient

The matrix adjoint faithfully reproduces the matrix **forward**, and the matrix forward
dose-depth is too **steep / front-loaded**. Direct forward slab dose-depth (1 MeV e⁻, per
electron):

| depth mm | op-split | matrix | matrix/op |
|---|---|---|---|
| 0.1 | 5.24e-2 | 1.35e-1 | 2.57 |
| 0.5 | 5.57e-2 | 4.01e-2 | 0.72 |
| 1.0 | 4.09e-2 | 2.17e-3 | 0.05 |
| 1.5 | 1.75e-2 | 0 | 0 |

Matrix dumps 2.6× more dose at the surface and reaches ~0 by 1 mm; the reciprocal adjoint
therefore under-predicts everywhere behind a shield. Correct *range* (stopped path length) does
**not** imply a correct *depth-dose* — the depth reached depends on the angular scattering (both
modes back-scatter ~45 % vs the physical ~5–10 %, a known separate over-diffusion), which
distributes energy in depth differently for the two energy-loss schemes.

## Re-confirmed real (2026-07-12, current production config)
After resolving that the electron forward "over-diffusion" was a `matrix_csd=true` diagnostic
artifact (production forward is physical, `docs/ELECTRON_BACKSCATTER_DIAG.md`), re-ran
`electron_reciprocity` in the production config (operator-split CSD, true mono source). The break
is real and clean: shape_ratio 1.000 @0.1 mm → **0.593 @0.3 mm** — the adjoint dose *grows* with
depth (adj_norm 1.0→1.17) while the forward attenuates (fwd_norm→0.69). So the **CSD transpose
(root cause C) is the single remaining real electron issue** — the forward is fine. The fix below
(a transposed continuous CSD) is genuinely needed and is research-level.

**Levers RULED OUT (do not re-try):** (1) the S-evaluation energy — midpoint (proton `9a4f1f6`) and
destination (`SRTC_E_CSD_EXACT_ADJ`, electron: shape_ratio 0.364→0.368) both negligible; (2) the
`σ_csd` free-flight subtraction is **mode-symmetric** (`electron_mg_csd_cm1(track.rs:289)` is
mode-independent — subtracted identically in forward and adjoint — so `sigma_collision = σ_t − σ_csd`
is the same in both legs; NOT the asymmetry); (3) per-step angular shape (CLT, `06d03f4`).
(4) the **flow-Jacobian weight** — the adjoint importance transports in advection form
(value-conserving) but count-conserving MC particles omit the drift Jacobian; multiplying the
adjoint by the one-step Jacobian `S(E_high)/S(E_low)` (`SRTC_E_CSD_JACOBIAN=1`, <1 below the
stopping-power minimum so it attenuates the climb) is the right *idea* but ~10× too weak
(shape_ratio @0.3 mm 0.593 → 0.611 only; the per-step ratio is ≈0.99 vs the ~40% attenuation
needed). **The break is the transpose of the operator-split energy DRIFT coupled to the stochastic
free-flight in the multigroup structure** — the forward drifts DOWN into the (denser, lower-E)
groups while the adjoint drifts UP, and the deterministic-drift transpose that holds in the
continuum does not survive the stochastic multigroup discretization. The concrete fix is a
**transposed continuous-CSD kernel** (sample the adjoint energy gain from the exact transpose of the
forward per-step energy-loss kernel, or a fine-sub-grouped transposed CSD matrix that keeps correct
range) — a dedicated implementation, gated on `electron_reciprocity` shape_ratio→1 and the 3-engine
comparison.

## Matrix-CSD family DEFINITIVELY ruled out for the transpose (clean re-measurement)
The transposed-continuous-CSD kernel cannot be matrix-based. Re-measured the forward SLAB
dose-depth (5 MeV e⁻, `matrix_vs_opsplit_slab_dose_depth`) now that the config confounders are
understood — matrix CSD (which IS reciprocal) vs operator-split (which the 3-engine comparison
shows ≈ Geant4):

| depth mm | op-split | matrix | **mx/op** |
|---|---|---|---|
| 0.5 | 6.59e-2 | 9.68e-2 | **1.47** |
| 2.0 | 6.01e-2 | 2.73e-2 | 0.45 |
| 3.0 | 5.65e-2 | 7.47e-3 | **0.13** |
| 5.0 | 3.52e-2 | 2.63e-4 | **0.007** |
| 8.0 | 7.98e-3 | 0 | 0 |

Matrix CSD **front-loads** (over-deposits shallow, collapses deep) — it loses energy at every
scatter-collision, so electrons don't penetrate in depth. Operator-split subtracts `σ_csd` from the
collision rate (energy loss DECOUPLED from scatter), so electrons scatter less and penetrate
correctly. **So matrix CSD is reciprocal but has the wrong forward dose-depth; the whole
sub-grouped-transposed-CSD-MATRIX family (scope Option A/B-matrix) is out.** The transposed
continuous-CSD kernel must preserve the operator-split's energy-loss/scatter DECOUPLING (correct
forward) while being an exact transpose — and it's precisely that decoupling (the `σ_csd`
subtraction) whose transpose in the stochastic multigroup breaks. That is the open research core.

## Reframed conclusion

A transposed CSD (Option A **or** B) makes the adjoint match the forward, but that only helps if
the **forward electron dose-depth is itself correct** — and today neither CSD mode's forward
matches Geant4 (op-split ≈0.85× PHITS but front-loads in the sphere adjoint; matrix too steep).
So the electron dose error is **entangled**: the CSD transpose and the **forward dose-depth shape
(the ~45 % backscatter / elastic-scatter transport-correction over-diffusion)** must be fixed
*together*. Fixing CSD reciprocity alone (any option) will not land the electron dose.

## Recommended re-plan
1. **First fix the forward electron dose-depth** vs Geant4/PHITS — the angular over-diffusion
   (`project-electron-mg-overdiffusion`, the ~45 % backscatter). Gate: forward slab/sphere
   depth-dose shape ≈ Geant4 for a mono electron.
2. **Then** re-open the CSD transpose (Option B, the reciprocal continuous CSD) on top of a
   correct forward — only then does reciprocity deliver a correct adjoint.
3. Option A (matrix CSD / group refinement) is **shelved** — it is reciprocal and correct-range
   but its forward dose-depth is too steep; refining groups changes neither the steepness nor the
   backscatter, so it cannot land the dose.

Geant4 stays the electron reference. Proton path unaffected (separate, validated).
