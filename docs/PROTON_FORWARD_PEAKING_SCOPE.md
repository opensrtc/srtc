# Scope — proton forward-peaking / angular scattering fix (issue #2b)

Phase 0 (`docs/PROTON_RANGE_PHASE0.md`) showed this is the **dominant** proton-dose error:
SRTC protons diffuse (projected/path ≈ 0.3–0.5) vs Geant4's nearly-straight ≈ 1.0,
collapsing the projected range to ~0.25× Geant4. Do this **before** continuous dE/dx (#2).

## Root cause (exact)

`src/mc3d/mgxs.rs:169` in `sample_mu_from_transfer`:

```rust
if from == to {                       // within-group scatter (the dominant proton channel)
    // "the transport correction folds forward-peaked elastic into a longer mean free
    //  path; the residual scatter source is isotropic (P₀)."
    return sample_mu_isotropic(rng);  // <-- isotropic for EVERY species, incl. protons
}
```

The transport-correction (TC) model — replace forward-peaked elastic with **isotropic**
scatter at a reduced rate (`sigma_transport = σ_t·(1−μ̄)`) — is valid in the diffusion
limit (many scatters, optically thick). Protons are the opposite: weakly scattering and
strongly forward-peaked (μ̄ ≈ 0.99+), so a handful of *isotropic* TC scatters makes them
random-walk sideways instead of penetrating. This is the **same** failure the electron
CH-MS already fixed (the comment at mgxs.rs:194 notes electrons had the identical TC
mismatch); protons never got the equivalent treatment.

## The fix: proton condensed-history MS (reuse the electron machinery)

Give the proton within-group elastic a **physical forward-peaked** angular distribution
instead of isotropic, mirroring the electron CH-MS in `src/mc3d/track.rs` /
`src/mc3d/electron_msc.rs`:

- **Shape** from the multigroup within-group mean cosine: `within_group_mu_bar(group,
  material)` (mgxs.rs:502) already returns `T[1,g,g]/T[0,g,g]` and works for hadron
  groups (the l=1 diagonal moment exists). Feeds the screened-Rutherford η
  (`electron_msc::sr_eta_from_mubar`).
- **Magnitude** from a physically-anchored MS cross section, **not** `sigma_transport`
  (which the electron path found "~16× too strong for MS"). Protons: the Highland /
  Lynch–Dahl formula `G₁ = (13.6 MeV / βpc)² / X₀` with **proton** kinematics
  (`βpc` from the proton energy + mass), the exact analog of the electron Highland term
  already in `track.rs` (~L272). Reuse `electron_msc::msc_split(μ̄, G₁, μ_cut)`.
- Result: a continuous soft small-angle deflection each step (`apply_soft_msc`) plus a
  rare hard-elastic tail — replacing the single isotropic within-group scatter.

### Critical: don't double-count the transport correction
The current code shortens the proton MFP via `sigma_transport` *because* it assumed
isotropic residual scatter. If we restore physical forward-peaking we must drive the
scatter magnitude from the physical MS XS (Highland) and **not** also apply the TC MFP
shortening — otherwise scattering is removed twice. The electron CH-MS path already does
this (it bypasses `sigma_transport` for MS and routes only production/hard-tail through
the matrix); the proton path should follow the same split (`reactive_macroscopic_cm1`
for the discrete channels, CH-MS for the soft angle).

## Touch-points

- `src/mc3d/mgxs.rs:169` — stop returning isotropic for the proton within-group case
  (electrons already diverted to CH-MS upstream; protons must be too).
- `src/mc3d/track.rs` — extend the CH-MS gate (currently `opts.electron_chms` +
  `particle_type == Electron`, ~L256) to protons: compute the proton `G₁_highland` with
  proton `βpc`, call `msc_split`, apply `apply_soft_msc` + hard-tail, cap the step
  (`chms_soft_only`, ~L306). The proton radiation length `X₀` → use the nuclear/elastic
  scattering length analog, or the Highland `X₀` for the material (already available via
  `radiation_length_g_cm2`, but for protons the relevant scale is the **elastic**
  scattering length — verify the magnitude against Geant4 in Phase-0, tune if needed).
- `src/mc3d/electron_msc.rs` — reusable as-is (`sr_eta_from_mubar`, `msc_split`,
  `sample_soft_mu`, `sample_hard_mu`); rename electron-specific references if it becomes
  shared, or add a thin `proton_msc` wrapper.

## Forward vs adjoint

Elastic scattering is **mode-symmetric** (the electron CH-MS is already applied in both
modes), so the proton MS applies identically forward and adjoint — no reverse-energy
subtlety (that's the CSD/energy concern of #2, not this). Reciprocity must still hold.

## Relationship to #2 (continuous dE/dx)

They pair naturally: the electron path does **both** angle (CH-MS) and energy
(operator-split CSD) together, bypassing the transfer matrix for both. For protons,
**#2b (angle) is the bigger dose lever and can land first** (energy loss stays on the
transfer matrix meanwhile), but the cleanest end state is a single proton
condensed-history doing angle + energy, exactly like electrons. Recommend: #2b first
(validate proj/path → 1.0), then fold in #2 (validate range → PSTAR).

## Validation

Reuse the Phase-0 single-track diagnostic (`src/validation/proton_range_track.rs`):
1. **Single history:** proj/path → 1.0 and projected range → Geant4/PSTAR (the primary
   metric — directly measures the angular fix).
2. **Small history:** transmitted-spectrum shape + stopped fraction vs Geant4 per
   thickness.
3. **Dose harness:** proton SRTC/G4 ratio from ~0.05 toward 1.0 across depths, with the
   Geant4 adjoint self-consistency pre-check confirming the reference each run.

Also re-run the forward ↔ adjoint reciprocity and the electron regressions — the
mgxs.rs:169 change touches the shared within-group path, so guard electrons/photons
(they must stay on their current isotropic/CH-MS behavior; only protons change).

## Phasing & effort

| phase | deliverable | status |
|---|---|---|
| 1 | proton CH-MS forward-peaking + step cap; magnitude vs Geant4 single-track | ✅ done (`3343965`) |
| 2 | adjoint mode (symmetric) + reciprocity | pending |
| 3 | validate: proj/path → 1.0, dose harness proton SRTC/G4 → toward 1.0 | ✅ done |
| 4 | fold in #2 (continuous dE/dx) for range | ✅ done (`f407055`, range 1.01×) |

### Phase 3 result — adjoint reciprocity + dose harness
- **Reciprocity** (`src/validation/proton_reciprocity.rs`, 30 MeV, both fixes on): shape_ratio
  **1.00 @0.5–1 mm** (reverse CH-MS + reverse CSD validated), drifting to 0.86/0.77 @2–3 mm.
  Required an adjoint-CSD upper-energy bound (`4197bf8`, else unbounded gain). The deep drift
  is the **pre-existing general adjoint under-attenuation** (a midpoint-S refinement changed
  nothing, `9a4f1f6`), not the new proton physics.
- **Dose harness** (`SRTC_P_CHMS=1 SRTC_P_CSD=1`): proton **SRTC/G4 0.057→0.127 @1 mm (2.2×)**,
  now flat with depth (0.13–0.16 @1/2/5 mm). Protons now sit at the **same ceiling as electrons**
  (~0.13–0.16); the remaining ~6–8× to Geant4 (validated, S2D/G4≈1.0) is the **cross-species
  general adjoint bug**, not proton-specific. #2b + #2 are complete and effective.

### Phase 1 result (`3343965`)
Single-track vs Geant4 (env `SRTC_P_CHMS=1`): **proj/path 0.31→1.00 (30 MeV), 0.51→1.00
(60 MeV)** — protons now travel straight, matching Geant4 exactly. **Highland+X₀ needed
no tuning** (the earlier concern was unfounded — radiation length is the correct MS scale
for protons too). Projected range 0.26→**0.86×** Geant4 at 30 MeV. The residual shortfall
is now purely the **energy-loss discretization** (path is straight, so path SRTC/G4 =
proj SRTC/G4 = 0.86@30 / 0.47@60) → issue #2 (continuous dE/dx). Implementation was the
minimal design: separate `proton_msc` (not on the electron `msc`/`sigma_sample` path),
per-step soft deflection + step cap, matrix direction change neutralised for protons,
energy on the transfer matrix. Zero blast radius (gated on `proton_chms && Proton`).

**Medium, moderate risk.** The electron CH-MS is the working template; the new pieces are
the proton MS **magnitude** (Highland with proton βpc + the right scattering length —
must be tuned/validated against the Geant4 single-track, since proton MS ≠ electron
radiation-length scaling) and guarding the shared mgxs.rs:169 path so only protons change.
