# Session notes — electron adjoint validation & fix attempts (2026-07-12)

Durable record of a long session that validated the SRTC 3D adjoint against Geant4, resolved the
electron "over-diffusion" as a diagnostic artifact, ruled out a large family of transpose-fix
approaches, added regression guards, and defaulted the viewer to the Geant4 engine. **The single
remaining electron defect is the adjoint CSD transpose (root cause C); the forward is correct.**
Start from `docs/ELECTRON_PHYSICS_HANDOFF.md` §0.

## Outcome in one paragraph
The SRTC 3D **forward** electron transport is correct (matches Geant4/1D-forward). The 3D **adjoint**
electron dose over-predicts (2.9–5.4× shallow → collapse deep) because the operator-split CSD does
not transpose in the stochastic multigroup. Extensive investigation resolved every other candidate
and ruled out every tractable fix; the remaining core is a derivation problem. Geant4 (G4Adjoint) is
validated and is now the default adjoint engine.

## What was RESOLVED
- **Electron "angular over-diffusion" (η≈0.46) was a DIAGNOSTIC-CONFIG ARTIFACT** (`f5d0b23`). The
  backscatter/range diagnostics defaulted to `matrix_csd=true` (operator-split CSD off), which
  decouples energy loss from scattering on CH-MS soft-only steps → electrons wander at full energy.
  Production (operator-split) gives physical η≈0.15–0.21, stop%≈80%. Guarded by
  `production_electron_backscatter_is_physical`.
- **Sphere spectral "pinning"** is the tiny-central-target point-detector artifact, not transport
  (the slab de-confounds); the "mono" reciprocity source was a flat-spectrum harness bug (fixed).

## What is OPEN
- **Adjoint CSD transpose (root cause C).** `electron_reciprocity` shape_ratio 1.0 → 0.593 @0.3 mm
  (adjoint dose grows with depth). The operator-split forward is correct *because* it decouples
  energy loss from the scatter rate (subtracts `σ_csd`); that same decoupling's transpose in the
  stochastic multigroup breaks reciprocity. This is a derivation problem — a novel *non-matrix*
  transposed continuous-CSD kernel — not more code-and-measure.

## RULED OUT (with evidence — do not re-try)
| approach | result | commit |
|---|---|---|
| End-of-range stopping "bug" | slab flux collapses past range — no bug | `1880025` |
| Geometric chord correction | sphere ⟨E⟩ > any physical chord (estimator artifact) | `1c002de` |
| Option-A group refinement / matrix CSD | reciprocal but FRONT-LOADS the forward (mx/op 1.47→0.007) | `244dd25`, `f82b35a` |
| MS sub-stepping / magnitude scaling / per-step Wentzel | per-step shape doesn't matter (CLT) | `06d03f4` |
| GS-of-the-soft-core | η unchanged — backscatter is the hard tail, not the core | `fa07bc0` |
| CSD S-evaluation (midpoint/destination) | negligible | `1fd8adb` |
| σ_csd subtraction asymmetry | mode-symmetric | `9455298` |
| Flow-Jacobian adjoint weight | right idea, ~10× too weak | `59f7310` |

## DELIVERABLES landed this session
- **3-engine comparison** (`docs/ELECTRON_PHYSICS_HANDOFF.md`) and **adjoint dose-depth curve**
  (`docs/ADJOINT_DOSE_DEPTH_CURVE.md` + Artifact): proton 0.37→0.93 (under, converging); electron
  2.9–5.4× over → collapse.
- **Geant4 forward references** committed (`geant4/sphere_dose/reference/`, PR #59): dose + depth-
  resolved spectra, electron/proton, mono + IRENE.
- **GS core** (`sample_gs_mu`, unit-tested) + full diagnostic toolkit
  (`tests/electron_{backscatter,transport_xs_check,reciprocity_per_group}.rs`,
  `tests/mono_e5_forward_spectrum.rs`).
- **Adjoint regression guards** (`tests/adjoint_regression.rs`) wired into CI physics tier:
  matrix transpose exactness, σ_scatter convention, true-mono source; `#[ignore]`d
  `electron_reciprocity_shape_ratio_is_flat` is the target that flips green when C is fixed.
- **Geant4 default engine** (viewer Adjoint tab + backend, PR #77; SRTC opt-in, safe fallback).

## META-LESSON (worth remembering)
Multiple turns chased artifacts of the diagnostic *configuration* (`matrix_csd=true`, flat mono
source, tiny-target sphere estimator), not real defects. The fix each time was to run the diagnostic
in the **production config** and/or the **clean geometry (slab)**. Hence the regression guards assert
the *production* behaviour, and the rule going forward: validate transport changes in the production
config + slab first (`cargo test … --test adjoint_regression --test adjoint_verification --test electron_backscatter`).

## PR trail
#54 proton default-on · #56 proton merge · #57 reciprocity instrumentation · #58 CSD diagnosis ·
#59 Geant4 references · #60/#61 mono_e5 spectral harness + slab de-confound · #62 convention factor ·
#63 chord feasibility · #64 sphere estimator · #65 end-of-range premise correction ·
#66 σ_transport / GS scoping · #67 handoff · #68 Step-1 course-correction · #69 GS core ·
#70 GS wiring · #71 over-diffusion artifact · #72 regression test + transpose confirm ·
#73 regression guards + curve · #74 CI wiring · #75 Jacobian attempt · #76 matrix ruled out ·
#77 Geant4 default engine.
