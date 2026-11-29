# Electron adjoint over-prediction — characterization

The matched-geometry (Spherical4Pi) dose harness shows the SRTC **electron adjoint dose
over-predicts Geant4 by ~1.6–3.5×** (worst at mid depth), the opposite sign of the proton
deficit. This localizes and characterizes it; a full fix is deferred (hard, multi-part).

## It is adjoint-specific

- SRTC **forward** electron dose ≈ 0.85× PHITS (slight under, roughly correct) —
  `project-electron-mg-overdiffusion`.
- SRTC **adjoint** electron dose ≈ **2×** the forward → the adjoint fails to reproduce its
  own forward (a transpose-consistency problem), not a forward-physics error.

## Reciprocity sweep (slab, 1 MeV e⁻, `tests/electron_reciprocity.rs`)

`shape_ratio = fwd_norm/adj_norm ≈ 1` ⇒ adjoint tracks the forward attenuation; a drift
below 1 means the adjoint **under-attenuates** (retains too much dose at depth → over-predicts).

| depth mm | baseline | `SRTC_DISABLE_E_CSD=1` | `SRTC_E_CHMS=1` |
|---|---|---|---|
| 0.1 | 1.000 | 1.000 | 1.000 |
| 0.5 | 0.726 | 0.772 | **0.869** |
| 1.0 | 0.606 | 0.680 | 0.713 |
| 2.0 | **0.470** | **0.660** | 0.606 |

**No single lever fixes it, and they help at different depths** — CH-MS is best shallow
(0.5 mm 0.726→0.869), disable-CSD is best deep (2 mm 0.47→0.66), none reaches 1.0. So the
electron adjoint under-attenuation is **multi-part** (below), not one bug.

## Partial causes (each helps, none suffices)

1. **Operator-split CSD transpose (partial).** The electron CSD is applied by operator
   splitting *outside* the multigroup transfer matrix (`apply_electron_mg_csd`: forward
   `E −= S·ρ·step`, adjoint `E += S·ρ·step`), while the adjoint operator is the transpose
   of the *matrix only*. If the reverse CSD isn't the exact transpose of the forward CSD,
   the transpose identity breaks. Disabling it improves shape_ratio 0.47→0.66 @2 mm — so
   it **contributes**, but the test is **confounded**: disabling the operator-split CSD
   also breaks the *forward* physics (the discrete matrix CSDA over-ranges electrons ~3×,
   per the `track.rs` comment), so both legs change. Not a clean isolation.
   - Note: the analogous proton midpoint-`S` refinement (destination-energy evaluation)
     changed nothing (`9a4f1f6`), so the break is not simply the `S`-evaluation energy.
2. **Isotropic within-group scatter transport correction (partial).** `SRTC_E_CHMS=1`
   replaces it with a mode-symmetric forward-peaked deflection and improves shape_ratio
   most at shallow depth (0.5 mm 0.726→0.869), confirming the transport-corrected
   isotropic scatter is part of the reverse under-attenuation — but the deep drift
   returns (2 mm 0.606).
3. **A residual none of the three configs removes** (shape_ratio still 0.6–0.66 @2 mm):
   an MC transpose/attenuation residual (candidates: implicit-capture survival fraction
   in reverse, or the source/response weighting).

## Decisive diagnostic — the residual is REAL transport, not a harness artifact

The prior session's open question: is the ~29% residual a real transport bug or a harness
observable mismatch (forward volumetric physical-Si `Transport` vs adjoint void-point
`Thin`)? Test (`SRTC_RECIP_FWD_THIN=1`): make the forward measure the flux in the SAME void
cavity as the adjoint (shared observable), with iso + CSD-off (transport-transpose
differences removed):

| depth mm | iso+CSD-off, fwd Transport | iso+CSD-off, **fwd Thin (shared obs)** |
|---|---|---|
| 1.0 | ~0.68 | 0.631 |
| 2.0 | ~0.712 | **0.637** |

**Sharing the observable did NOT bring shape_ratio → 1** (it stayed ~0.64, if anything
slightly lower). So the ~30% residual under-attenuation is a **genuine transport-transpose
asymmetry**, not a harness/observable artifact. The remaining suspects are therefore both
in the multigroup transport transpose:
- the **within-group `sigma_transport` transport-correction** transpose (the P₁ correction
  that shortens the MFP and short-circuits to isotropic self-scatter), and/or
- the **`Σ_s/Σ_t` implicit-capture survival-biasing** transpose (`weight::implicit_capture`).

Neither is guaranteed to be the exact adjoint of its forward form; making them so is the
concrete (research-level) fix.

## Further localization (`feat/electron-adjoint-transpose`)

Traced the dominant residual to the **implicit-capture survival biasing** vs the
**transport-corrected total**, and ruled out one candidate:

- `MultigroupXs::sigma_total` returns `sigma_transport` (= `sigma_total −` the within-group
  P₁ diagonal — a self-transpose diagonal), used as both the free-flight MFP and the
  survival denominator.
- `sigma_scatter` is correctly mode-aware: **out-scatter** `Σ_g' T[g→g']` (forward) vs
  **in-scatter** `Σ_g' T[g'→g]` (adjoint), from the **full P₀** matrix.
- `implicit_capture` = `(σ_s/σ_t).clamp(0,1)`.

**Clamp RULED OUT.** Experiment `SRTC_ADJ_MULTIPLY=1` (allow adjoint survival > 1, the
exact transpose's multiplication) left the adjoint dose **byte-identical** — so
`σ_s^in ≤ σ_t` always here; the clamp is never active and is not the break.

**The break is the σ_t / σ_s inconsistency.** `σ_t = sigma_transport` is *reduced* (P₁
correction) while `σ_s` is the *full* P₀ scatter, so `σ_s` can approach or exceed `σ_t`,
and the implied absorption `σ_a = σ_t − σ_s` differs between the two directions
(`σ_t − σ_s^out` forward vs `σ_t − σ_s^in` adjoint, with `σ_s^out ≠ σ_s^in`). The
transport-corrected denominator with an *un-corrected* P₀ scatter total is not a
transpose-consistent pair.

**The "obvious" survival fix is ALREADY in place** — `transfer_p0_coupling` (`mgxs.rs:236`)
subtracts Δ for the within-group self-scatter (`from == to`) in **both** modes, so `σ_s` is
already the transport-corrected `σ_s·(1−μ̄)`. So there is no missing Δ correction; the code
already implements the exact transpose of the transport-corrected operator `L_tr`, yet
reciprocity still fails ~30%. The break is subtler than the survival denominator.

**MC-vs-XS localization — RESOLVED: the core MC multi-group transpose is CORRECT.**
- `adjoint_verification` only tested the **single-group** case (a 1×1 matrix is trivially
  self-transpose) — the **multi-group** transpose was unverified.
- The point-flux next-event probe was heavy-tailed (1/r² singular; unstable mean 0.76→1.55).
  Rebuilt it with a **volumetric/track-length estimator + uniform region sources**
  (`test_reciprocity_multigroup_volumetric`, now a passing regression test): 2-group
  `AnalyticXs` forward↔adjoint reciprocity **holds to ~0.2% (ratio 1.0017, 0.3σ)**.
- **Conclusion:** the multi-group MC transpose (survival biasing + transposed sampling) is
  correct. So the electron ~30% break is **MultigroupXs-SPECIFIC** — the multigroup
  **transport correction** (`sigma_transport`/Δ interacting with the real cross-group
  matrices) or the **`t_adjoint` matrix construction** (whether `t_adjoint == t_forwardᵀ`
  exactly), NOT the core MC.

**Fundamentals all exonerated (three passing diagnostics):**
1. **Core MC multi-group transpose** — 2-group AnalyticXs volumetric reciprocity **1.0017**.
2. **Matrix construction** `t_adjoint == t_forwardᵀ` — `diag_t_adjoint_is_transpose` on the
   built h5: worst |Δ| = **0.000** (machine-exact transpose).
3. **Within-group transport correction** — `diag_reciprocity_multigroup_transport_corrected`
   (2-group AnalyticXs with a symmetric within-group Δ reduction): **1.0034**, still reciprocal.

So the ~30% electron break is **NOT** the MC, the matrix transpose, or the transport-correction
concept. It must be a **real-electron-specific feature** absent from the clean 2-group case:
- **cross-species brems coupling** (electron→photon in forward, photon→electron in adjoint) —
  the cross-block transpose (there is a `zero_electron_brems` in `mgxs.rs`; test reciprocity
  with brems zeroed), **or**
- the **multi-group CSD** interaction (though `SRTC_DISABLE_E_CSD` only moved 0.47→0.66), **or**
- a **many-group** accumulation the 2-group case doesn't exercise.

**Two more eliminations (both ruled out):**
- **Cross-species brems** — electron reciprocity with `SRTC_ZERO_BREMS=1` (electron→photon
  zeroed) is **identical** to baseline (2 mm: 0.468 vs 0.470, every depth within noise). The
  electron↔photon cross-block transpose is NOT the cause.
- **Many-group accumulation** — `diag_reciprocity_ngroup_cascade` (downscatter cascade,
  volumetric): ratio ≈ 1.0 for N = 2/5/10 (N=20 is statistical noise — fully-downscattered
  flux is exponentially rare). The error does NOT accumulate with group count.

**The striking pattern: every clean `AnalyticXs` toy is reciprocal (MC 1.0017, transport-corr
1.0034, cascade ~1.0), the matrix is the exact transpose (0.000), and brems has no effect —
yet the REAL electron multigroup drifts to 0.47.** So the break is a specific feature of the
real electron cross sections not captured by any toy: candidates now are the **operator-split
CSD** (partial — `SRTC_DISABLE_E_CSD` moved 0.47→0.66, leaving a ~0.34 residual with matrix
CSDA), the **energy-cutoff / lowest-group boundary** handling (adjoint electron gains energy
off the cut, like the proton `at_top_hadron_in_adjoint`), or the specific **stopping-power
CSDA downscatter values / non-uniform group mesh**.

**Next approach — instrument, don't bisect with toys.** The toys all pass, so the next step is
to instrument the *real* electron reciprocity directly: log the per-group forward vs adjoint
flux/weight (or the per-collision survival) and find WHICH groups/energies the two legs
diverge at. That localizes the real-XS feature responsible, rather than trying to reproduce it
in an AnalyticXs (which hasn't worked).

## RESOLVED localization — per-group instrumentation (`feat/electron-adjoint-instrument`)

Built the per-group forward-vs-adjoint decomposition the "instrument, don't bisect" step called
for (`electron_reciprocity_per_group` / `tests/electron_reciprocity_per_group.rs`): both legs are
decomposed by the detector/response group `g` — forward `φ(det,g)·R(g)`, adjoint
`adjoint_spectrum[g]` (response-weighted birth score) — so per group they must be reciprocal.

**First, a harness bug this exposed (now fixed).** The "mono 1 MeV" reciprocity source was **not
mono**: `from_irene_fluence` with a *single* spectrum point runs `interp_loglin_mev`, whose
`e ≤ points[0]` / `e ≥ points[last]` clamps both return the point value — so the "line" is a **flat
1 keV–100 MeV fluence**, and the E·du lethargy weighting makes **50–97 MeV electrons dominate**.
Every earlier electron-reciprocity result here (the shape_ratio→0.47, the "front-loaded 1 MeV
depth-dose") was computed for that flat spectrum, not a 1 MeV electron. Fixed both legs to
`SourceSpectrum::mono_per_history` (a true single populated group). Diagnostic confirms: forward
dose fraction from E>1.5 MeV went 100% → 0%.

**The decisive result (true 1 MeV e⁻, depths inside the ~2 mm range).** The adjoint dose does not
merely under-attenuate — it **grows with shield depth** (anti-attenuation) while the forward falls:

| depth mm | fwd (norm) | adj (norm) | shape_ratio |
|---|---|---|---|
| 0.05 | 1.000 | 1.000 | 1.00 |
| 0.10 | 0.854 | 0.982 | 0.87 |
| 0.20 | 0.701 | 1.059 | 0.66 |
| 0.35 | 0.554 | 1.162 | 0.48 |
| 0.50 | 0.436 | **1.197** | 0.36 |

Per-group, the growth is **concentrated entirely in the electron groups just below the 1 MeV
source line (0.49–0.73 MeV)**, where individual groups grow 15–20× over 0.5 mm.

**Mechanism (named).** With a mono 1 MeV source, an adjoint pseudo-particle only scores if it
climbs *back up* to the 1 MeV group via reverse energy-gain (adjoint CSD). A thicker shield = a
longer path = **more opportunity to gain energy and reach the source line**, so the adjoint score
*rises* with depth. The reverse continuous-energy-gain is not paired with a corresponding
attenuation — adjoint particles "charge up" with path length instead of dying off. This is
**candidate #2 (the operator-split CSD transpose), now confirmed by direct instrumentation as the
dominant mechanism** — not the ~1/3 the broadband `SRTC_DISABLE_E_CSD` test implied (that test was
diluted by the mislabeled source). It also explains why **every clean `AnalyticXs` toy was
reciprocal**: none of them has CSD energy-transport, the one operator living outside the transposed
matrix.

## CSD confirmed as the cause; energy-map transpose ruled out as the mechanism (`feat/electron-adjoint-instrument`)

Two A/B runs on the per-group mono harness (depths 0.05–0.5 mm, inside the ~2 mm range):

| config | adj_norm 0.05→0.5 mm | shape_ratio 0.05→0.5 mm |
|---|---|---|
| CSD on, old adjoint (`E += S(E_low)·ρ·step`) | 1.00 → 1.20 | 1.00 → 0.36 |
| CSD on, **exact energy-map transpose** (`SRTC_E_CSD_EXACT_ADJ=1`) | 1.00 → 1.18 | 1.00 → 0.37 |
| **CSD off both legs** (`SRTC_DISABLE_E_CSD=1`) | 1.00 → **0.17** | **1.00 → 0.96** |

**Decisive:** with the operator-split CSD disabled, reciprocity is *restored* — the adjoint
attenuates like the forward (adj_norm 1.00→0.17) and shape_ratio is flat ~1.0. So the
operator-split electron CSD is *the* cause, definitively (no longer a suspicion).

**But the exact energy-map transpose is not the fix.** Evaluating the stopping power at the
destination (post-gain) energy — the exact transpose of the forward step
`E_high → E_high − S(E_high)·ρ·step`, solved by fixed point — moved the 0.5 mm shape_ratio only
0.364 → 0.368. So the depth-growing over-prediction is **not** the stopping-power evaluation
energy (mirrors the proton midpoint-`S` null result, `9a4f1f6`). The machinery is kept
flag-gated (`SRTC_E_CSD_EXACT_ADJ`, default OFF) for the eventual full fix.

**The real mechanism** is the operator-split CSD's coupling with the *stochastic free-flight*:
energy shifts by `S·ρ·L` with a random `L ~ Exp(Σ_t)` sampled in *opposite* energy directions
per mode (forward loses, adjoint gains). The clean continuous-operator transpose (a weightless
pullback) does not survive the random step lengths, so adjoint pseudo-particles born below the
1 MeV source line accumulate energy-gain ∝ path length and reach the source line ever more
easily as the shield thickens — hence the dose *grows* with depth. The matrix (CSD-off)
slowdown is reciprocal precisely because it is a genuinely transposed operator (`Cᵀ`), but it
over-ranges electrons ~3× (wrong physics). **The full fix must be a continuous CSD that is
*also* a transposed operator** — a sub-grouped transposed CSD matrix (fine enough not to
over-range), or a stochastic-consistent adjoint CSD weight — which is the scoped research task.

## Recommended next steps (not yet done)

- **Derive the exact transpose of the operator-split CSD** and make `apply_electron_mg_csd`
  (adjoint) implement it, so the CSD operator + matrix together form an exact transpose
  pair. This is the primary lever but needs a careful derivation (the naive `E += S·ρ·step`
  is not exact).
- **Isolate the residual** with a CSD-consistent test: enable electron CH-MS
  (`SRTC_E_CHMS=1`) in both legs and re-run the reciprocity — CH-MS replaces the isotropic
  within-group scatter with a mode-symmetric forward-peaked deflection, so if the residual
  is the scatter transport correction, shape_ratio should flatten toward 1.
- Meanwhile **Geant4 remains the electron reference**; the proton work (forward-peaking +
  continuous dE/dx) is validated and separate.

Cross-refs: `project-adjoint-electron-reciprocity` (the ~0.48 shape_ratio),
`project-srtc-electron-error-geant4` (front-loaded depth-dose),
`project-electron-mg-overdiffusion`.
