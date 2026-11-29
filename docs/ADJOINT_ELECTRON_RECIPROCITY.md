# Adjoint Electron Reciprocity — Residual Decomposition

**Diagnostic:** `cargo test --release --features geometry_3d --test electron_reciprocity`
(`electron_reciprocity_sweep`, mono e0 = 1 MeV, depths 0.1–2.0 mm Al).

`shape_ratio = fwd_norm / adj_norm` (each leg normalized to the shallowest depth).
`shape_ratio ≈ 1` across depth ⇒ the adjoint tracks the forward attenuation
(transpose reciprocity holds). A declining `shape_ratio` means the **adjoint
under-attenuates** (over-penetrates) relative to the (Bug-A-fixed, slab-validated)
forward.

## Bisection (shape_ratio vs depth)

Two diagnostic knobs isolate the causes: `SRTC_FORCE_ISO_SCATTER=1` (both legs
isotropic — bisects the angular transpose) and `SRTC_DISABLE_E_CSD=1` (matrix
slowdown instead of operator-split CSD — bisects the CSD).

| depth | baseline | +isotropic | +matrix CSD | +both |
|------:|---------:|-----------:|------------:|------:|
| 0.1 mm | 1.000 | 1.000 | 1.000 | 1.000 |
| 0.3 mm | 0.779 | 0.786 | 0.816 | 0.815 |
| 0.5 mm | 0.695 | 0.730 | 0.749 | 0.792 |
| 1.0 mm | 0.575 | 0.621 | 0.690 | 0.751 |
| 2.0 mm | **0.480** | 0.536 | 0.656 | 0.712 |

## Decomposition of the gap at 2 mm (1.000 − 0.480 = 0.520)

- **CSD operator-split non-reciprocity — ~0.18 (dominant, real).** The forward CSD
  kills the electron at end-of-range (`apply_electron_mg_csd` Forward: `weight = 0`
  below the cut), but the Adjoint branch is bare `energy += de` — no along-step
  weight correction and no range-limited attenuation, so adjoint pseudo-electrons
  gain energy indefinitely and over-contribute. Matrix CSD (transpose) recovers
  most of this (+0.18) but **over-attenuates the forward** (fwd_norm@2mm 0.308 →
  0.163, ~2×) via coarse discrete group jumps — so it is not a drop-in.
- **Angular scatter transpose — ~0.06 (minor, real).** The anisotropic cross-group
  transfer is not perfectly self-transposing; forcing isotropic recovers +0.06.
- **Irreducible remainder — ~0.29 (real adjoint under-attenuation, NOT a harness
  artifact — hypothesis tested and rejected).** Even with matrix CSD + isotropic
  scatter, `shape_ratio@2mm = 0.712`. *Initial hypothesis:* the two legs use
  different estimators — forward volumetric Si dose vs adjoint response estimator
  (`adjoint_score_at_source` = weight × J) — so a Bug-C-style harness mismatch.
  *Test:* the forward was changed to fold its per-group flux with the **same**
  `si_detector_response` the adjoint seeds with (`forward_electron_si_dose`), making
  both legs measure ∫φ·R_Si. *Result:* `fwd_norm` was essentially unchanged
  (0.308 → 0.302 @2mm) and `shape_ratio@2mm` went 0.480 → 0.470 — i.e. the
  volumetric and areal estimators give the **same** normalized depth shape, so the
  estimator was **not** the confounder. The residual is a genuine **adjoint
  under-attenuation** (adj_norm 0.642 vs forward 0.30 @2mm): the adjoint leg simply
  does not fall off fast enough with depth. The de-confounded (flux-fold) estimator
  is kept because it is the more consistent functional, but it does not move the
  reciprocity — the fix must be on the transport (CSD reciprocity), not the harness.

## Recommended path

1. ~~De-confound the harness first.~~ **Done and rejected** — folding the forward
   flux with the adjoint's `si_detector_response` left `shape_ratio` unchanged
   (0.480 → 0.470), so the estimator mismatch was not the confounder. The residual
   is a real adjoint under-attenuation. (The consistent flux-fold estimator is
   kept.)
2. **Fix the CSD — but NOT via "straggling" (that premise was tested and rejected).**
   The operator-split CSD is non-reciprocal; matrix CSD (transpose) is reciprocal and
   improves `shape_ratio` (0.480 → 0.656). BUT matrix CSD **over-attenuates the
   forward** — and the cause is **angular over-diffusion, not energy straggling**:
   - Matrix-CSD range diagnostic (2 MeV e⁻ in Al): stopped path ≈ 3.16 mm (≈ CSDA,
     energy loss **correct**) but **51 % backscatter** (op-split 23 %, physical ~8 %).
   - Matrix-CSD clean slab depth-dose collapses to ~0 by 2.5 mm (op-split reaches
     4 mm) — the electrons scatter out before penetrating.
   - Two angular sources: the `slowdown` emission carries a spurious μ̄ = 0.95
     deflection (`matrices.rs` line ~255, despite the comment "energy loss preserves
     direction"), *and* the elastic transport XS is the ~16×-too-strong `σ_transport`
     (the Bug B over-diffusion, in the matrix). Matrix backscatter 51 % vs op-split
     23 % is the extra deflection the slowdown adds on top.
   So the real fix is **matrix CSD (for reciprocity) + fix the matrix angular
   over-diffusion**: (a) make the `slowdown` emission forward-directed (μ = 1); (b)
   recalibrate the matrix elastic transport XS to the Highland/Molière scale (the
   Bug B fix, moved into the matrix so the transpose stays reciprocal). Both need a
   multigroup rebuild; (b) feeds every multigroup stack, so it must be validated
   there too. Energy straggling / finer groups is **not** the lever — matrix energy
   loss is already correct.
   *(An op-split adjoint along-step weight correction is the alternative but two prior
   forms failed — `exp(-σ_csd·step)` over-shoots; the S-ratio is ~no-op since S(E) is
   flat near 1–2 MeV — consistent with the non-reciprocity being structural: forward
   range-death ↔ adjoint birth, not a per-step factor.)*
3. **Angular transpose is a minor, later cleanup** (~0.06).

See `docs/CONDENSED_HISTORY_MS_SCOPE.md` and the memory note
`project-srtc-electron-error-geant4` for the full forward-transport trail (Bugs A/B
fixed, Bug C ruled out as a harness artifact).
