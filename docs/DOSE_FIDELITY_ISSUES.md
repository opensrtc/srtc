# Dose-in-electronics fidelity: ranked improvement list

Goal: make SRTC's dose (TID in a small sensitive volume behind shielding) as physically
correct as possible, with **Geant4 as the reference** (the adjoint has known bugs, so
Geant4 is truth for now). Ranked by impact on the dose number. Each item lists the
physics, the current SRTC behavior, the concrete change + code touch-points, and how to
validate it with the SRTC↔Geant4 harness
(`geant4/sphere_dose_adjoint/scripts/compare_srtc_vs_geant4_adjoint.py`).

Cross-refs: `docs/VALIDATION_REFERENCE.md` §7 (master open items), `PHYSICS_TRANSITION.md`
(R1–R7 feature gaps), and the per-physics memory notes.

---

## P1 — Transport correctness (fix before anything else)

The detector model is second-order; if the charged-particle **fluence at depth** is
wrong, no scoring saves it. The harness already quantifies this: SRTC/G4 ≈ 0.05 for
protons, and electrons over-attenuate with depth.

### 1. Validate & fix the multigroup adjoint against Geant4
- **Physics:** the adjoint dose = ⟨response, adjoint fluence⟩; correctness requires the
  adjoint operator to be the exact transpose of the forward operator, and the group
  structure to resolve the stopping regime.
- **Current:** adjoint under-predicts (proton ~20× low; electron over-attenuates);
  historically the adjoint "didn't attenuate with depth" (commit `bc6beee`). See
  `project-srtc-electron-error-geant4`, `project-adjoint-electron-reciprocity`.
- **Change / touch-points:**
  - `src/mc3d/adjoint_species.rs` — per-species pure-adjoint scoring (response masking,
    birth group sampling).
  - `src/mc3d/track.rs` — adjoint-mode transport (`TransportMode::Adjoint` branches:
    cross-species conversion, `at_top_hadron_in_adjoint` upper-boundary handling ~L680).
  - `src/mc3d/mgxs.rs` — `t_adjoint` = transpose of `t_forward`; verify the l=1 transport
    correction (`sigma_transport`, `moment_to_group` ~L225) is transposed consistently.
- **Validate:** the harness dose-vs-depth ratios should approach 1.0 vs Geant4 per
  species; add per-depth reciprocity checks.
- **Effort:** high (this is the core debug), but highest payoff.

### 2b. Proton angular scattering / forward-peaking  *(Phase-0 promoted this above #2; scoped in `docs/PROTON_FORWARD_PEAKING_SCOPE.md`)*
- **Root cause (exact):** `src/mc3d/mgxs.rs:169` returns `sample_mu_isotropic` for every
  within-group scatter (the dominant proton channel) — a diffusion-limit transport
  correction that breaks for forward-peaked protons. Fix = proton condensed-history MS
  reusing the electron CH-MS machinery (`within_group_mu_bar` + Highland with proton βpc).
- **Physics:** protons are forward-peaked; multigroup elastic without a transport
  correction scatters them ~isotropically, so they diffuse instead of penetrating.
- **Phase-0 evidence** (`docs/PROTON_RANGE_PHASE0.md`): single-track proj/path ≈ 0.3–0.5
  (SRTC) vs ≈ 1.0 (Geant4); projected range ~0.25× Geant4. This **dominates** the proton
  dose deficit and the "100% escape" gap — more than the energy-loss discretization (#2).
- **Change / touch-points:** `src/mc3d/track.rs` — a proton transport correction /
  forward-peaked μ̄ or a proton CH-MS analogous to the electron path (`electron_msc`,
  `within_group_mu_bar`); `src/mc3d/mgxs.rs` hadron elastic moment.
- **Validate:** single-track proj/path → 1.0 and projected range → PSTAR vs Geant4.
- **Effort:** medium. **Do before #2.**

### 2. Continuous-energy dE/dx for the charged-particle dose in 3D  *(forward proton DONE `f407055`; `docs/CONTINUOUS_DEDX_SCOPE.md`)*
- **Status:** forward proton continuous CSD implemented (env `SRTC_P_CSD`) — single-track
  range vs Geant4 **0.86→1.01× (30 MeV), 0.47→1.01× (60 MeV)**; sharp Bragg cutoff. With
  #2b, proton fully matches Geant4 (proj/path=1.0 AND range=1.01×). Remaining: adjoint
  reciprocity + electron unification.
- **Physics:** electronics dose is overwhelmingly charged-particle **ionization
  (dE/dx)**. Multigroup group-averages the stopping power and flattens the Bragg peak —
  exactly the quantity that *is* the dose and where its gradient is steepest.
- **Current:** the 3D MG path **disables continuous slowing-down** to avoid
  double-counting `sigma_transport` (`src/mc3d/track.rs` `disable_electron_csd`,
  operator-split CSD ~L218; protons use discrete downscatter `T[g,g+1]` ~L220). The 1D
  forward already does continuous CSDA correctly — the 3D path is the regression.
- **Change / touch-points:**
  - `src/mc3d/track.rs` — carry a **continuous** dE/dx for energy loss + dose deposition,
    decoupled from the multigroup scattering kernel (multigroup for angular/reaction
    physics, continuous for energy loss), without double-counting `sigma_transport`.
  - `src/mc3d/mgxs.rs` — ensure the transfer matrix's CSDA downscatter isn't also
    depositing the same energy the continuous term does.
  - `src/mc3d/detector.rs` — score dose from the continuous local energy deposit.
- **Validate:** Bragg-peak shape + integral dose vs the Geant4 *forward* app
  (`geant4/sphere_dose`) at several proton energies; the 3D MG "100% proton escape in Al"
  gap should close.
- **Effort:** high (architectural), but this is the single biggest fidelity ceiling.

---

## P2 — Scoring & secondary physics

### 3. Track-length fluence-to-dose estimator to the *real* sensitive volume + material
- **Physics:** the shape/angle-independent, CPE-consistent dose is
  `D = (1/m) Σ ℓ_i (dE/dx)|_{E_i} = Φ · S_col/ρ`. And TID damage is in the **gate oxide
  (SiO₂)**, not bulk Si — rad(SiO₂) ≠ rad(Si); for SEE the quantity is the **LET
  spectrum**, not integral dose.
- **Current:** the response is a fixed **0.1 g/cm² Si slab**:
  `(dE/dx·areal).min(E)/areal` in `Data::si_detector_response`
  (`src/adjoint/data.rs:160`) / `particle_si_response` (`src/mc3d/spherical_run.rs:34`).
  `MaterialKind` has Si/Al/Iron/Tungsten/Water — **no SiO₂**; `detector_response_material`
  (`src/mc3d/config.rs:52`) only supports `"silicon"`.
- **Change / touch-points:**
  - Add **SiO₂** (and optionally GaAs) to `MaterialKind` (`src/physics/…`) with stopping
    tables, and let `detector_response_material` select it.
  - Generalize the response from a fixed areal density to the **actual sensitive-volume**
    thickness/material so the stopping cap is physical (`si_detector_response`).
  - Keep/emit the **LET spectrum** already scored in `src/mc3d/detector.rs` for SEE use.
- **Validate:** harness with a matched thin SiO₂ vs Si detector (the G4 app's
  `DET_GEOMETRY`/material) — confirm rad(SiO₂)/rad(Si) matches the stopping-power ratio.
- **Effort:** medium.

### 4. CPE breakdown / interface dose enhancement
- **Physics:** at high-Z (Ta/W lid, metallization) → Si/SiO₂ interfaces, charged-particle
  equilibrium fails; secondary electrons stream out of the high-Z layer into the oxide,
  giving real **dose-enhancement factors of ~1.5–3×**. Relevant for real parts with
  high-Z shielding right at the die.
- **Current:** multigroup electron transport under-resolves local secondary-electron
  ranges near boundaries; the fixed-slab response has no interface awareness.
- **Change / touch-points:**
  - `src/mc3d/track.rs` — local secondary-electron transport across region boundaries
    (δ-ray/knock-on already stubbed, gated off — see `project-electron-mg-overdiffusion`).
  - Geometry boundary crossing in `crates/geometry/` + `src/mc3d/` for material-adjacent
    scoring.
- **Validate:** Geant4 forward with a high-Z layer adjacent to the Si detector; compare
  the enhancement factor.
- **Effort:** medium–high; only pursue if high-Z-at-die is in scope.

### 5. Secondary-production fidelity (per-channel vs Geant4 forward)
- **Physics:** protons > ~10 MeV → nuclear secondaries (p/n/fragments) that deposit dose
  beyond the primary range; electrons → bremsstrahlung → photon dose at depth; δ-rays for
  small-volume LET.
- **Current:** `try_hadronic_reaction` in `src/mc3d/track.rs` (~L633) handles hadronic
  channels; the "3D MG proton 100% escape" gap suggests the stopping+reaction balance is
  off. Brem cascade handled via the photon adjoint pass; δ-rays gated off.
- **Change / touch-points:** `src/mc3d/track.rs` (`try_hadronic_reaction`, secondary
  stacking), `src/mc3d/mgxs.rs` (reaction transfer), δ-ray Møller feature (currently
  gated).
- **Validate:** isolate each channel (primary vs secondary vs brem dose) against
  `geant4/sphere_dose` forward with per-species flux spectra.
- **Effort:** medium.

---

## P3 — Refinements

### 6. Group structure & straggling; neutron Si kerma
- **Physics:** coarse energy groups smear the range endpoint (straggling); a proper Si
  neutron kerma coefficient improves neutron dose.
- **Current:** neutron response is `σ_reaction·E` (approximate — TODO for a real Si
  neutron kerma coefficient, `src/adjoint/data.rs:193`). Group mesh set at multigroup
  build time (`srtc-data/src/multigroup/`).
- **Change / touch-points:** finer groups near range endpoints in the multigroup build;
  replace the neutron kerma approximation in `si_detector_response`.
- **Validate:** harness at fine depth steps near proton/electron range endpoints.
- **Effort:** low–medium.

---

## Suggested order

1. **#2 continuous dE/dx** and **#1 adjoint validation** in tandem — together they close
   most of the SRTC↔Geant4 dose gap (the fluence and its conversion).
2. **#3 real-volume/SiO₂ scoring** — makes the number mean *rad(SiO₂) to your part*.
3. **#5 secondary channels**, then **#4 interface effects** (if high-Z-at-die matters),
   then **#6 refinements**.

The harness is the regression at every step: each change should move the per-species,
per-depth SRTC/Geant4 ratio toward 1.0.
