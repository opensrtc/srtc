# Scope — continuous-energy dE/dx for the charged-particle dose (3D MG)

> **STATUS: forward proton done (`f407055`).** With #2b (forward-peaking) landed first,
> the proton single-track range vs Geant4 went **0.86→1.01× (30 MeV)** and **0.47→1.01×
> (60 MeV)**; transmission is now a sharp Bragg cutoff at the range. Env `SRTC_P_CSD`
> (pairs with `SRTC_P_CHMS`), default off, gated on `proton_csd && Proton`.
> **As-built note:** the operator-split subtraction of σ_CSD from the free flight
> (Option A below) was NOT used — it desyncs the survival-biasing `sigma_scatter` and
> kills protons at real collisions. Instead the proton free-flights on the full σ_t,
> loses energy continuously via `apply_proton_mg_csd`, and the discrete CSDA group-jump
> is skipped (no-op). A new **energy-fraction step cap** (ΔE ≤ 2%·E) resolves the Bragg
> rise — essential, since the proton MS step cap alone can be ≫ the range. Remaining:
> adjoint-mode validation (reciprocity) + electron path unification (deferred).


Issue #2 of `docs/DOSE_FIDELITY_ISSUES.md`. Goal: remove the multigroup group-jump
coarseness from the **proton/hadron** energy loss so the range, Bragg peak, and the dose
that depends on them are physically correct, validated against Geant4.

## Precise current state (not what the one-liner implied)

Reading `src/mc3d/track.rs` + `srtc-data/src/multigroup/matrices.rs`:

| piece | how it works now | continuous? |
|---|---|---|
| **Electron energy loss** | operator-split CSD: `apply_electron_mg_csd` subtracts `σ_CSD` from `σ_t` and steps `E −= S·ρ·step` (adjoint `+=`) | ✅ already continuous |
| **Forward volumetric dose** | `deposit_volume` → `score_volume` with `energy_loss = S_mass·ρ·step` | ✅ already continuous (track-length × dE/dx) |
| **Proton/hadron energy loss** | **discrete** transfer-matrix CSDA: `h_xs.csda = S(E)/ΔE` "catastrophic downscatter to next group" (`matrices.rs` ~L123, applied on collision) | ❌ **group-jump, coarse** |
| **Adjoint point-detector dose** | `Φ_adjoint · si_detector_response` (response uses continuous `dE/dx`, but the transported proton fluence carries the group-jump error) | ❌ inherits the proton coarseness |

So the target is narrow and well-defined: **give protons/hadrons the same operator-split
continuous CSD that electrons already have.** The dose-scoring and electron paths are fine.

This also contributes to the known "3D MG proton 100% escape in Al" gap (`CLAUDE.md`,
`project-3d-proton-stopping`).

> **Phase-0 update (`docs/PROTON_RANGE_PHASE0.md`):** the single-track SRTC-vs-Geant4
> comparison shows continuous dE/dx is **necessary but not sufficient**. The *dominant*
> proton error is **angular** — SRTC protons diffuse (projected/path ≈ 0.3–0.5) vs
> Geant4's nearly-straight ≈ 1.0, collapsing the projected range to ~0.25× Geant4. The
> energy-loss discretization this doc fixes is the *secondary* error (path length
> 0.86× at 30 MeV, 0.47× at 60 MeV). **Do the angular-scattering fix (new issue #2b:
> proton forward-peaking / transport correction) first**, then this one.

## The change

Mirror the electron operator split for the hadron block, in `src/mc3d/track.rs`:

1. **Free-flight rate:** compute `σ_proton_CSD = mg_csd_cm1(Proton, …)` (the helper is
   already species-generic, L956) and subtract it from `σ_t`, so free flight samples only
   the **reactive** (nuclear elastic/inelastic) rate — exactly as `sigma_csd` does for
   electrons at L222–247.
2. **Continuous energy step:** add proton handling to `apply_electron_mg_csd` (rename to
   `apply_mg_csd`, or add a sibling) — forward `E −= S·ρ·step`, adjoint `E += S·ρ·step`,
   using continuous `stopping_power(Proton, …)`. Call it on both the boundary and
   collision substeps (L343, L496) like electrons.
3. **Collision must not re-apply CSDA:** on a proton collision, sample only the
   **reactive** transfer (`reactive_macroscopic_cm1` / `sample_cross_out_group`, already
   used by the electron CH-MS path L520–527), **not** the CSDA downscatter — otherwise
   the group-jump is double-counted on top of the continuous step.
4. **Stop `apply_continuous_energy_loss` from skipping protons in MG mode:** the current
   early-return for charged hadrons (L1134–1139) is what defers to the transfer matrix;
   once (1)–(3) are in, that deferral is replaced by the operator-split path.

### Two ways to keep CSDA out of the collision (pick A)

- **(A) Runtime operator-split — recommended, no MG rebuild.** Keep `h_xs.csda` in the
  file but never sample it: free flight uses `σ_t − σ_CSD`, and collisions draw from the
  reactive-only transfer (`reactive_macroscopic_cm1`). This is exactly the electron
  pattern; lowest risk; reversible; no `multigroup_coupled.h5` rebuild.
- **(B) Rebuild the matrix without hadron CSDA** (`matrices.rs`, zero `h_xs.csda` in the
  transfer, keep it only as a stopping table). Cleaner separation but requires rebuilding
  `multigroup_coupled.h5` — the **risky rebuild** that was deliberately avoided before
  (`project-electron-mg-overdiffusion`: the straggling-rebuild was rejected). Keep as a
  fallback only if (A) shows residual double-counting that can't be masked at runtime.

## Two correctness pitfalls (the whole risk)

1. **Double-counting** the CSDA (continuous step *and* matrix downscatter). Mitigation:
   (3) above — reactive-only collision transfer. Verify with a mono-energetic proton
   range check: total energy lost to ionization must equal `∫S dx`, not `∫S dx +
   group-jumps`.
2. **Adjoint reversibility.** Proton adjoint must **gain** energy continuously (`E +=`),
   symmetric to the forward loss, and be bounded at the top hadron group (the existing
   `at_top_hadron_in_adjoint` absorptive cap, L688, already handles the ceiling). The
   forward↔adjoint reciprocity test must still pass.

## New control needed: proton CSD step cap

Electrons cap the step via CH-MS soft-scatter (`CHMS_ANG_STEP`, L307). Protons have no
such cap — with CSDA removed from the collision rate, the reactive mean free path is
**long** at low energy, so a single free flight could burn a large ΔE continuously and
overshoot the range. Add an **energy-fraction step cap** (e.g. limit `step` so
`S·ρ·step ≤ f·E`, `f ≈ 0.02–0.05`, or a fraction of the local CSDA range), analogous to
`chms_soft_only`. This is essential for range accuracy and is a small addition next to the
existing step-capping logic (L304–316).

## Touch-points

- `src/mc3d/track.rs`:
  - L222–247 free-flight rate (add proton `σ_CSD` subtraction);
  - L956 `mg_csd_cm1` (already generic — use for Proton);
  - L1005 `apply_electron_mg_csd` → generalize to hadrons (forward −, adjoint +);
  - L1119 `apply_continuous_energy_loss` (remove the hadron MG early-return, L1134);
  - L304–316 step cap (add the proton energy-fraction cap);
  - L478+ collision handling (reactive-only transfer for protons).
- `src/mc3d/mgxs.rs`: `reactive_macroscopic_cm1` (L483), `mg_csd_cm1` support, ensure the
  hadron CSDA is excluded from the collision sampling path.
- (Option B only) `srtc-data/src/multigroup/matrices.rs` (~L123 `csda`) + rebuild.

## Optional Phase 2 — energy-loss straggling

Continuous **mean** dE/dx gives a sharp (deterministic) range; real protons have range
straggling (~1% of range) that rounds the Bragg peak. Add Gaussian/Vavilov straggling to
the CSD step (sample `ΔE` around `S·ρ·step`). Lower priority than the mean-dE/dx fix; do
it only after (A) matches Geant4's peak *position*, to then match its *width*.

## Validation plan

1. **Mono-energetic proton range/Bragg** in 3D MG forward vs Geant4 forward
   (`geant4/sphere_dose`, `PARTICLE=proton`) and PSTAR CSDA range, at e.g. 10/30/60/100
   MeV. Range must match PSTAR to a few %; the "100% escape in Al" gap must close.
2. **Forward↔adjoint reciprocity** (existing electron test, extend to protons): the
   adjoint proton dose must reproduce the forward within statistics.
3. **The SRTC↔Geant4 harness** (`compare_srtc_vs_geant4_adjoint.py`): proton SRTC/G4 ratio
   should move from ~0.05 toward 1.0 across depths.

## Phasing & effort

| phase | deliverable | effort |
|---|---|---|
| 0 | mono-energetic proton range/Bragg diagnostic vs Geant4/PSTAR (baseline the error) | low |
| 1 | forward proton operator-split continuous CSD + step cap + reactive-only collision (Option A) | medium |
| 2 | adjoint proton continuous CSD (energy gain) + reciprocity | medium |
| 3 | validate via harness; iterate to proton SRTC/G4 → 1 | low |
| 4 | (optional) energy-loss straggling for peak width | low–medium |

Net: **medium**, low-risk if Option A holds (no MG rebuild). The electron operator-split
is the working template — this is largely "apply the same pattern to the hadron block,"
with the step cap and reactive-only collision as the two new pieces to get right.
