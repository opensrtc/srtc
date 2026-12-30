# Electron (and proton) physics — 3-engine comparison + multistep fix plan

**Signed: commit `06d03f4` (main, 2026-07-12).** Handoff for a dedicated multistep-fix session.
Geant4 11.4 (`FTFP_BERT_EMZ`) is the reference; Shield2Dose (IRENE) is an independent cross-check.

## 0. FINAL STATUS & DECISION (2026-07-12) — read this first

**The electron problem reduced to ONE open defect: the adjoint CSD transpose (root cause C).**
Everything else was resolved or ruled out over the investigation:
- **Forward transport is CORRECT** — the "over-diffusion η≈0.46" was a `matrix_csd=true` diagnostic
  artifact (production operator-split gives physical η≈0.15–0.21, `docs/ELECTRON_BACKSCATTER_DIAG.md`).
  Guarded by `production_electron_backscatter_is_physical`.
- **σ_transport-too-strong / angular over-diffusion (root causes A, B): MOOT for production.**
- **The adjoint CSD transpose (C) is real and open** — `electron_reciprocity` shape_ratio 1.0→0.593
  by 0.3 mm (adjoint dose grows with depth). Sixth+ attempt still open.

**Approaches RULED OUT (with evidence — do not re-try):** the S-evaluation (midpoint/destination);
the σ_csd free-flight subtraction (mode-symmetric); per-step angular shape (CLT); the flow-Jacobian
adjoint weight (right idea, ~10× too weak); **and the entire matrix-CSD / sub-grouped-transposed-CSD
family** (matrix CSD is reciprocal but FRONT-LOADS the forward, mx/op 1.47→0.007 with depth — PR #76).
**Remaining core:** the σ_csd energy-loss/scatter *decoupling* (which gives the correct
operator-split forward) has a transpose in the stochastic multigroup that breaks reciprocity — a
**derivation problem** (a novel non-matrix transposed continuous-CSD kernel), not more code-and-measure.

**DECISION (reversed 2026-12-30: the Geant4 engine was removed from the viewer): use Geant4 as the default adjoint engine for now.** The viewer Adjoint tab defaults to
the Geant4 G4Adjoint engine (`web/src/AdjointTab.tsx`; backend falls back to SRTC if `SRTC_G4_BIN`
unset). Geant4 is validated (S2D/G4≈1.0); the SRTC 3D adjoint stays available (opt-in) and is correct
for protons at depth and for relative screening, but over-predicts electrons until C is fixed. The
regression target `electron_reciprocity_shape_ratio_is_flat` (`tests/adjoint_regression.rs`, `#[ignore]`)
flips green when the transpose lands. Dose-depth curve: `docs/ADJOINT_DOSE_DEPTH_CURVE.md`.

## 1. Three-engine comparison (dose in Si, Spherical4Pi Al sphere, AE9/AP9)

Engines: **Geant4** (`geant4/sphere_dose/reference/`), **Shield2Dose**, **SRTC 1D forward MC**
(continuous-energy CSDA + NIST/JENDL, `compare-shield2dose`), **SRTC 3D multigroup adjoint**
(`docs/SRTC_VS_GEANT4_ADJOINT_RESULTS.md`).

### Electron (AE9)

| depth | Geant4 | S2D | SRTC 1D fwd | SRTC 3D adj | **1Dfwd/G4** | **3Dadj/G4** |
|---|---|---|---|---|---|---|
| 1 mm | 314.4 | 290.5 | 297.5 | 781.4 | **0.95** | **2.49** |
| 2 mm | 52.3 | 58.7 | 59.9 | 181.0 | **1.14** | **3.46** |
| 10 mm | 0.123 | 0.136 | 0.073 | 9.0e-4 | **0.59** | **0.007** |

(1D-fwd mid-depth falls off physically: e⁻ 4 mm = 3.90, 8 mm = 0.107 rad.)

### Proton (AP9)

| depth | Geant4 | S2D | SRTC 1D fwd | SRTC 3D adj | **1Dfwd/G4** | **3Dadj/G4** |
|---|---|---|---|---|---|---|
| 1 mm | 5.253 | 5.231 | 4.563 | 1.280 | **0.87** | **0.24** |
| 2 mm | 2.752 | 2.880 | 2.655 | 1.051 | **0.97** | **0.38** |
| 10 mm | 1.033 | 1.088 | 1.040 | 0.547 | **1.01** | **0.53** |

### The decisive takeaway
- **Geant4 ≈ Shield2Dose** (0.92–1.12) — the reference is validated.
- **SRTC 1D forward is GOOD** — within 0.6–1.14× of Geant4 for both species (slight e⁻ deep
  under-count at 10 mm). The **continuous-energy forward physics is sound.**
- **SRTC 3D multigroup adjoint is the problem** — e⁻ over-predicts 2.5–3.5× shallow then
  collapses (0.007 @10 mm); p under-predicts 0.24–0.53.

**So the defect is in the 3D MULTIGROUP path, not the underlying physics.** The 1D forward
(continuous-energy) already matches Geant4; the multigroup transport (used by the 3D forward and
the adjoint) is where it breaks. Every root cause found this session is multigroup-specific.

## 2. Root causes found this session (all multigroup)

| # | root cause | evidence (commit / test) | status |
|---|---|---|---|
| A | **Electron σ_transport 10–2000× too strong** (wrong energy dep., doesn't ∝1/E²) | `06d03f4`, `electron_transport_xs_check.rs` (σ_tr/G₁ = 2098×@97 MeV … 12×@1.3 MeV) | build-time XS bug |
| B | **Angular over-diffusion η≈0.46** (vs physical ~0.12); per-step shape ruled out (CLT→isotropic) | `06d03f4`, `electron_backscatter.rs`; Gaussian↔Wentzel <1% | needs direct GS sampling |
| C | **Operator-split CSD breaks the adjoint transpose** (CSD-off → reciprocal; energy-map transpose insufficient) | `1fd8adb`, `electron_reciprocity_per_group.rs` | needs transposed continuous CSD |
| D | **Sphere point-detector pinning** (⟨E⟩ ≫ E_csda; not brems, ~5% exit-corr; halo at a POINT) | `2e29957`, `sphere_estimator_brems_localization` | separate; use the slab |

Ruled out (do **not** re-try): end-of-range stopping bug (slab flux collapses past range,
`1880025`); geometric chord correction (sphere ⟨E⟩ > any physical chord, `1c002de`); MS
sub-stepping / magnitude scaling / per-step Wentzel (`06d03f4`); Option-A group refinement
(matrix CSDA under-predicts, `244dd25`); brems coupling; the MC multi-group transpose itself
(`test_reciprocity_multigroup_volumetric` passes).

## 3. Multistep fix plan (do in order — each gates the next)

### Step 1 — Electron transport XS (root cause A) — REFINED after starting the fix
**Course-correction (do NOT blindly force Highland).** Tracing the build
(`srtc-data/src/electron_endf.rs` `elastic_transport` = `σ_el·(1−μ̄)` from JENDL MF23/MF26
MT525 → `matrices.rs:240` → h5 `sigma_transport`) shows the stored `sigma_transport` is the
**full first transport moment** (includes the large-angle single-scatter tail). Highland's
`(13.6/βpc)²/X₀` is the Gaussian **core** value — so the ENDF value is *legitimately* larger,
and the "10–2000× vs Highland" is partly full-vs-core, **not a pure over-strength bug**.
Replacing it with Highland would UNDER-count the true transport XS.
- **Two separable issues to resolve:** (1) a likely **real bug** — the high-E energy scaling is
  too flat (the full screened-Rutherford transport XS must fall ~1/E²·ln; confirm whether the
  μ̄ table / MF26 moments are clamped by `interp_loglin` above their range, or whether
  `sigma_transport` is picking up a non-MS contribution). (2) the low/mid-E magnitude is the
  *correct* full transport XS — the over-diffusion there is the **transport approximation
  (isotropic scatter) being invalid** for electrons, which is Step 2, not a σ_transport error.
- **Therefore Steps 1 and 2 MERGE:** the real angular fix is the GS distribution built from the
  **already-parsed `ElectronEndf.angular_moments`** (the `G_l` series), keyed on the ENDF data —
  NOT a Highland reduction of σ_transport. Keep the ENDF σ_transport (fix only the high-E scaling
  bug if confirmed); do the shape via GS below.
- **Gate:** `electron_transport_xs_check.rs` (confirm/fix the high-E scaling), then the GS gates.

### Step 2 — Direct Goudsmit–Saunderson angular sampling over large steps (root cause B) [PHYSICS]

**LANDED (GS core, unit-tested):** `src/mc3d/electron_msc.rs`
- `sample_gs_mu(g_l, s_cm, rng)` — samples `p(μ,s)=Σ(2l+1)/2·exp(−s·Gₗ)·Pₗ(μ)` by tabulated
  inverse-CDF; test `gs_sampler_reproduces_moments` confirms ⟨Pₗ⟩ = exp(−s·Gₗ). **GS composes
  exactly** (per-step samples convolve to GS(total)) — the reason it works where per-step
  Gaussian/Wentzel don't.
- `wentzel_moments(μ̄, l_max)` — synthesizes ⟨Pₗ⟩ from the first moment when the full parsed
  moments aren't available (`Gₗ = G₁·(1−⟨Pₗ⟩)/(1−μ̄)`); test `wentzel_moments_first_is_mubar`.

**REMAINING (wiring + validation):**
1. **Plumb the parsed ⟨Pₗ⟩ into the h5 + runtime** (the true "from the parsed moments"):
   `ElectronEndf.angular_moments` → store per electron group in `multigroup_coupled.h5` →
   load in `MultigroupXs` → build `Gₗ` per group. (Fallback until then: `wentzel_moments`
   from `within_group_mu_bar`.)
2. **Wire `sample_gs_mu` into `apply_soft_msc`** (replace the Gaussian; neutralise matrix
   scatter already done), stepping at ~one transport MFP so `G₁·s = O(1)` (smooth, resolvable).
3. **Resolve the Gₗ MAGNITUDE question** empirically (env-gate ENDF `σ_transport` vs Highland
   G₁ as the source, measure η): the ENDF `σ_transport` implies ⟨μ⟩≈0 over the range (isotropic,
   η≈0.5) while Highland implies ⟨μ⟩≈0.53 (forward, η≈0.12). Physical η≈0.12 ⇒ **the ENDF
   `σ_transport` magnitude is likely still too strong** (revisit the Step-1 course-correction:
   a μ̄ precision/parsing issue is plausible given the sensitive `σ_el·(1−μ̄)`). Whichever source
   gives η→0.10–0.15 AND the `mono_e5` slab depth-dose is the correct one.

Original scope (retained):
Sample the GS multiple-scattering distribution **directly over one transport-MFP step**
(`G₁·s = O(1)`), NOT by accumulating small per-step deflections (that central-limits to
isotropic — proven). Use Kawrakow/EGSnrc-style analytic GS sampling, or a tabulated GS
inverse-CDF from the screened-Rutherford `G_l` moments. **Head start: the moments are ALREADY
PARSED** — `srtc-data/src/electron_endf.rs` `ElectronEndf.angular_moments` (⟨P₁..P₁₆⟩ from MF26
MT525), so build `p(μ,s) = Σₗ (2l+1)/2·exp(−s·Gₗ)·Pₗ(μ)` directly from them (no new data). Key on
the ENDF `Gₗ` (Step 1: keep the full ENDF transport XS, fix only the high-E scaling if it's a
confirmed bug). Neutralise the matrix within-group scatter (already done under `electron_chms`).
- **Gate:** `electron_backscatter.rs` η → 0.10–0.15 **AND** beam-spread preserved **AND**
  the committed `mono_e5` slab depth-dose shape ≈ Geant4 (η alone is under-constrained).

### Step 3 — Verify the corrected 3D FORWARD vs Geant4 [VALIDATE]
Re-run the 3D multigroup forward electron/proton dose-depth (slab and sphere) vs the Geant4
references. The 3D forward should now match the 1D forward (≈Geant4). Only proceed when it does.
- **Gate:** 3D forward slab depth-dose ≈ Geant4 `mono_e5`; sphere via the SLAB estimator (the
  sphere point detector is confounded — cause D).

### Step 4 — Transposed continuous CSD for the adjoint (root cause C) [PHYSICS]
On the corrected forward, make the operator-split electron CSD a genuine transposed operator so
the adjoint reproduces the forward (reciprocity). Options: a sub-grouped transposed CSD matrix
fine enough not to over-range, or a stochastic-consistent adjoint CSD weight
(`docs/CSD_TRANSPOSE_PHASE0.md`, `docs/CSD_TRANSPOSE_SCOPE.md`).
- **Gate:** `electron_reciprocity_per_group.rs` shape_ratio flat ~1.0;
  `test_reciprocity_multigroup_volumetric` still passes.

### Step 5 — Re-run this 3-engine comparison [CONFIRM]
Reproduce §1 with the fixes. Target: **3D adjoint / G4 → ~1.0 at all depths** for both species,
matching the 1D forward. Then the sphere point-detector pinning (cause D) can be addressed
separately or sidestepped by scoring on a thin planar/shell detector.

## 4. Reproduce §1
```
# SRTC 1D forward (continuous-energy) vs Shield2Dose:
srtc compare-shield2dose --export-dir test_spectrums/350x350x53_export \
  --data-dir data/processed/jendl-5 --output <out>
# SRTC 3D adjoint vs Geant4 vs S2D: docs/SRTC_VS_GEANT4_ADJOINT_RESULTS.md
#   (geant4/sphere_dose_adjoint/scripts/compare_srtc_vs_geant4_adjoint.py)
# Geant4 forward references: geant4/sphere_dose/reference/ (README.md)
```

## 5. Diagnostic tooling in place (all committed)
`tests/electron_transport_xs_check.rs`, `tests/electron_backscatter.rs` (η, channel isolation,
scale calibration), `tests/electron_reciprocity_per_group.rs`, `tests/mono_e5_forward_spectrum.rs`
(sphere/slab spectra, convention factor, chord feasibility, sphere-estimator localization,
end-of-range penetration); env toggles `SRTC_E_MSC_{HARD,SOFT}_SCALE`, `SRTC_E_MSC_WENTZEL`,
`SRTC_E_CSD_EXACT_ADJ`, `SRTC_DISABLE_E_CSD`, `SRTC_SPHERE_NO_EXIT_CORR`; Geant4 references under
`geant4/sphere_dose/reference/`. Geant4 stays the reference throughout.
