# Sub-grouped transposed CSD matrix — scope

> **Phase 0 result (`docs/CSD_TRANSPOSE_PHASE0.md`): Option A is shelved.** Measurement showed the
> matrix CSDA is *already* correct-range at 200 groups (no refinement needed) **and** reciprocal —
> yet switching electrons to it makes the sphere adjoint dose *under*-predict Geant4 (0.13× shallow,
> collapses deep), because its forward dose-depth is too steep. Reciprocity is necessary but not
> sufficient: the forward electron dose-depth shape (the ~45 % backscatter over-diffusion) must be
> fixed first. Re-plan is in the Phase 0 doc; the Option B design below is retained for *after* the
> forward is correct.

Goal: an electron continuous-slowing-down (CSD) operator that is **both** correct-range **and**
an exact transpose, so the 3D multigroup adjoint reproduces the forward electron dose-depth
(fixing the front-loaded over-prediction) without regressing the forward range vs Geant4/ESTAR.

## Why this is needed (established, not speculative)

Per-group reciprocity instrumentation (`tests/electron_reciprocity_per_group.rs`,
`docs/ELECTRON_ADJOINT_OVERPREDICTION.md`) proved, on a true mono 1 MeV e⁻ in Al:

| config | adjoint attenuation 0.05→0.5 mm | shape_ratio |
|---|---|---|
| operator-split continuous CSD (production) | 1.00 → **1.20** (grows) | → 0.36 |
| operator-split + exact energy-map transpose | 1.00 → 1.18 | → 0.37 |
| **matrix CSDA, CSD off both legs** | 1.00 → 0.17 | **→ 0.96 (reciprocal)** |

Two hard facts fall out:
1. **The matrix CSDA is exactly reciprocal** (shape_ratio flat ~1.0) — because energy loss is a
   genuinely transposed per-collision operator (`Cᵀ`), like every `AnalyticXs` toy that passed.
2. **The operator-split continuous CSD is not** — the energy shift `S·ρ·L` (with `L~Exp(Σ_t)`, a
   random free-flight length, applied in opposite energy directions per mode) is not a clean
   matrix transpose, so adjoint particles below the source line accumulate energy-gain ∝ path
   length and reach the source ever more easily as the shield thickens (dose grows with depth).

So the reciprocal operator already exists; its only defect is **range fidelity**.

## Why the matrix CSDA has the wrong range (the thing to fix)

Electron groups are **200 log-uniform bins over 1 keV–100 MeV (~6 %/group)**
(`srtc-data/.../energy_spec.rs`: `log_uniform(1.0e-3, Some(100.0), 200)`). The CSDA is carried as
a within-block downscatter in the transfer matrix; energy loss is therefore **quantized to
collision events × group width**, decoupled from `∫ S ρ dx`. `track.rs:869` records this: snapping
to the group-representative energy makes the electron "lose only ~one group per scatter instead of
`S·ρ·path`" — a ~3× range error (the operator-split was introduced precisely to dodge it, at the
cost of the transpose). The rate helper `mg_csd_cm1` = `S·ρ/ΔE_group` sets the *mean* dE/dx right,
but the discrete ~6 % jump at physical-collision times does not integrate to the correct range.

**Refining the energy granularity on which CSD downscatter is represented shrinks ΔE per jump →
range converges to `∫dE/S`, while the transpose stays exact.** That is the whole idea.

## Two implementations

### Option A — global electron group refinement (low-risk, reuses proven machinery)
Increase the electron group count (e.g. 200 → 500–1000 log bins), keep the existing **reciprocal**
matrix CSDA, and **disable the operator-split** (`disable_electron_csd` becomes the default for
electrons). Finer groups → smaller per-jump ΔE → range converges; reciprocity is already proven.

- **Where:** `srtc-data/.../energy_spec.rs` (electron mesh), rebuild `multigroup_coupled.h5`;
  set electron CSD to the matrix path in `track.rs`.
- **Pro:** minimal new code; guaranteed reciprocal (it's the CSD-off path that already scored
  0.96); reuses the build pipeline and the exact `t_adjoint == t_forwardᵀ` construction.
- **Con:** cost scales with group count — the adjoint sweep is `n_groups × histories`
  (200→600 triples adjoint runtime), plus larger `h5`, and the photon/coupled blocks ride along.
  Must confirm range actually converges (and how many groups it takes) and that the coupled
  e/γ/hadron transport isn't disturbed.

### Option B — runtime CSD sub-grid, fixed-rate transposed (surgical, production form)
Keep the coarse 200 transport groups for scatter/absorption/scoring, but replace the operator-split
continuous shift with a **fixed-rate, fine-ΔE, discrete CSD process** that is a clean transposed
operator:

- CSD becomes its own Poisson process with rate `σ_csd = S·ρ/ΔE_sub` (the `sigma_csd` already
  subtracted from the free flight in `track.rs:280`), firing **independently** of transport
  collisions. Each firing moves energy by one fine sub-bin `ΔE_sub` on an auxiliary fine grid:
  **forward → down one sub-bin, adjoint → up one sub-bin** (the exact transpose of a shift).
- Expected loss over a path = `σ_csd · path · ΔE_sub = S·ρ·path` (correct range); a fine `ΔE_sub`
  (≈0.5–1 %) makes single-bin jumps approximate continuous slowing.
- The transpose is exact because the process is a per-event discrete-bin operator with the **same
  event rate in both modes** — the property the current continuous shift lacks (its shift amount
  is coupled to the random `L`, not a fixed-rate matrix event).

- **Where:** `apply_electron_mg_csd` / the `sigma_csd` handling in `track.rs`; add an auxiliary fine
  electron energy grid (runtime, not in the h5).
- **Pro:** decouples CSD fidelity from transport cost (no group explosion, no `h5` growth);
  targets exactly the broken operator; keeps coarse-group scoring/adjoint sweep cost unchanged.
- **Con:** must get **measure-preservation** right so the shift is exactly reciprocal — on a
  log/lethargy grid the bin widths vary, so either use a uniform-lethargy sub-grid (shift is
  measure-preserving) or carry the bin-width Jacobian; needs a careful transpose derivation and
  interaction check with the group-snap clamp (`track.rs:885–890`).

## Recommended plan (phased)

1. **Phase 0 — prototype Option A to test the hypothesis.** Bump the electron mesh (try 400/600/
   800), rebuild, run electron CSD on the matrix path. Two gates, both on existing harnesses:
   - **Reciprocity:** `electron_reciprocity_per_group` shape_ratio flat ~1.0 across depth (expected —
     it was 0.96 at 200 groups already).
   - **Range/forward fidelity:** forward 1 MeV e⁻ range and dose-depth vs Geant4/ESTAR
     (`docs/ELECTRON_ADJOINT_OVERPREDICTION.md` "forward ≈0.85× PHITS" as the pre-existing bar) —
     confirm the ~3× range error collapses and find the group count where it plateaus.
   If a tractable group count (≤ ~600) gives both, **Option A may be the whole fix** — ship it.
2. **Phase 1 — Option B only if Option A's cost is prohibitive.** Implement the fixed-rate
   transposed sub-grid; re-run the same two gates plus a forward-range regression, and A/B its
   cost against Option A.
3. **Phase 2 — end-to-end.** Re-run the Spherical4Pi SRTC↔Geant4 electron dose harness
   (`docs/SRTC_VS_GEANT4_ADJOINT_RESULTS.md`): the electron SRTC/G4 should move from
   2.5–3.5×(shallow)/0.007(deep) toward ~1.0 at all depths. Confirm the proton path is untouched.

## Validation (must pass all)
- `test_reciprocity_multigroup_volumetric` (regression) still passes.
- `electron_reciprocity_per_group` shape_ratio flat ~1.0 (no depth growth).
- Forward 1 MeV e⁻ CSDA range within a few % of ESTAR/Geant4 (the range gate — the whole point).
- Forward electron dose-depth still ≈ PHITS (no regression from the group change).
- Spherical4Pi electron SRTC/G4 → ~1.0 across depth.
- Proton dose/range unchanged (proton CSD is a separate, validated path).

## Risks / honest notes
- **Option A range convergence is unproven** — the ~3× error *should* shrink with finer groups,
  but Phase 0 must measure it; if it converges slowly, groups get expensive fast (adjoint is
  linear in group count).
- **Option B measure-preservation** is the subtle part; get the sub-grid Jacobian/transpose wrong
  and it will look reciprocal on a uniform toy but drift on the real (log) mesh — validate on the
  real electron harness, not a toy (the toys never exercised CSD, which is how we got here).
- The exact energy-map transpose (`SRTC_E_CSD_EXACT_ADJ`, `1fd8adb`) is **orthogonal** and
  insufficient on its own; it can stay off. Do **not** re-litigate the energy-map/midpoint-`S`
  angle — ruled out for both e⁻ and p.
- Geant4 remains the electron reference until Phase 2 passes.
