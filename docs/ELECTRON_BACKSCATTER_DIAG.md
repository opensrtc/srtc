# Electron forward backscatter / over-diffusion — diagnosis

Phase 0 of the CSD-transpose work (`docs/CSD_TRANSPOSE_PHASE0.md`) found the electron dose error
is entangled with a **forward** over-diffusion: too much backscatter distorts the depth-dose so
neither CSD mode matches Geant4. This diagnoses that over-diffusion. Tooling:
`tests/electron_backscatter.rs` (mono e⁻ pencil beam on Al, backscatter coefficient η).

## The target is real and large

η = fraction exiting back through the entry face, matrix CSD (correct range), 5000 histories:

| model | η @0.5 MeV | η @1 MeV | η @2 MeV |
|---|---|---|---|
| isotropic within-group (production) | 0.44 | 0.46 | 0.48 |
| CH-MS (`SRTC_E_CHMS=1`, current) | 0.73 | 0.62 | 0.47 |
| **physical (Al, measured)** | **~0.15** | **~0.13** | **~0.11** |

Production over-produces backscatter **~3–4×**, and the existing CH-MS makes it *worse*.

## Channel isolation (1 MeV, `SRTC_E_MSC_{HARD,SOFT}_SCALE` knobs)

CH-MS now neutralises the isotropic within-group matrix scatter (this change, the proton
`forward_peaking` analog) and lets the soft/hard MS carry the angle:

| hard | soft | η |
|---|---|---|
| 0 | 0 | **0.000** (matrix neutralised + no MS ⇒ straight — neutralisation verified) |
| 1 | 0 | 0.45 (hard Wentzel tail alone) |
| 0 | 1 | 0.57 (soft Fermi–Eyges Gaussian alone) |
| 1 | 1 | 0.62 |

**Both CH-MS channels over-scatter ~5–8×.** The isotropic matrix scatter (production) and both
CH-MS channels all land at η ≈ 0.45–0.62.

## Root cause — it is not the angular model alone

- **Sub-stepping the soft deflection changed η < 2 %** — so it is not a single-step large-angle
  over-rotation. The soft Gaussian genuinely diffuses that much: Highland `G1 ≈ 12 cm⁻¹` × range
  `≈ 0.18 cm` ⇒ `G1·range ≈ 2.2`, which randomises the direction over the range.
- **The electrons do not range out**: in a 10 mm slab where 1.8 mm-range electrons should all
  stop, `stop% ≈ 1–7 %`. They take *far more scatters than energy-loss steps* and wander (an
  **inflated path**), so the accumulated `2·g1_soft·path` over-diffuses and they leak back out.
- This ties the over-diffusion to the **collision count / end-of-range absorption** (memory
  residual "end-of-range over-escape: MG electron loss/absorption too weak"), not purely the
  per-collision angular law. The number of angular scatters is set by how many collisions the
  electron survives before ranging out — and it survives too many.

## What changed here (kept, correct, gated)
- **Electron CH-MS now neutralises the isotropic within-group scatter** (`track.rs`, the proton
  `forward_peaking` analog) — verified: with the MS also off, η → 0. Previously CH-MS *added* a
  deflection on top of the isotropic scatter. Gated under `electron_chms` (off by default).
- **Diagnostic knobs** `SRTC_E_MSC_HARD_SCALE` / `SRTC_E_MSC_SOFT_SCALE` (default 1.0, no-op) to
  calibrate the two channels.
- Sub-stepping was tried and reverted (no benefit).

## It is NOT a collision-budget artifact (decisive)
Raising `SRTC_MAX_COLL` 256 → 30000 lifted the electron **stop% from 1 % → 54 %** (they now range
out) but left **η unchanged (0.46)** and the backscatter count identical. So the 46 % that reverse
do so genuinely, early, before ranging out — the over-diffusion is real, not a truncation artifact.

## It is NOT the condensed-history *stepper* (it already exists)
The CH-MS path already **is** a condensed-history stepper: the step is capped to
`CHMS_ANG_STEP / g1_soft` (`track.rs`), so each step is a small-angle soft deflection + CSD energy
loss, decoupled from the elastic collision rate. Sub-stepping it further changed η < 2 %. The
accumulated soft transport diffusion is `2·g1_soft·range` (path-additive, step-independent) and it
equals Highland `G1·range ≈ 2.2`, which drives the direction to near-isotropic (η ≈ 0.57).

## The real defect: distribution SHAPE, not magnitude (calibration sweep)
Scaling both MS channels together (`SRTC_E_MSC_{HARD,SOFT}_SCALE`), 1 MeV e⁻:

| MS scale | η | dose d(0.7mm)/d(0.3mm) |
|---|---|---|
| 0.05 | **0.118** (physical) | 1.04 |
| 0.2 | 0.370 | 1.21 |
| 1.0 | 0.615 | 0.62 |

Physical η (~0.10–0.15) is reached **only at scale 0.05** — electrons nearly straight. So the model
**cannot deliver correct backscatter and correct beam-spread at once**: its Gaussian-soft +
Wentzel-hard angular *shape* produces too much reversal per unit angular spread. Scaling to fix η
just makes the beam too straight (the 2026-06-28 "E_peak too straight" symptom). **The fix is the
angular distribution SHAPE, not its magnitude.**

## Two quantified root causes (2026-07-12)

**(A) The multigroup electron σ_transport is 10–2000× too strong**
(`tests/electron_transport_xs_check.rs`). vs the physically-anchored Highland
`G₁ = (13.6/βpc)²/X₀`: σ_tr/G₁ = 2098× @97 MeV, 50× @7 MeV, 23× @3 MeV, 12× @1.3 MeV —
and with the *wrong energy dependence* (σ_tr barely falls with E while G₁ ∝ 1/E²). So the
isotropic within-group scatter fires far too often; at the physical Highland rate
`G₁·range ≈ 0.64` at 5 MeV — *less than one* transport scatter over the whole range, which
is why real electrons stay forward. A build-time transport-XS error.

**(B) Per-step angular shape does NOT fix η — the fix needs the true GS distribution.**
Swapping the soft-MS per-step law Gaussian → **Wentzel** (`SRTC_E_MSC_WENTZEL=1`, physical
forward-skewed single-scatter shape, same first moment) changed η by <1 % (0.727→0.731,
0.615→0.615). Reason: accumulating many independent per-step deflections → central-limit →
Gaussian-on-sphere → isotropic, *regardless of the per-step shape*. The physical
Goudsmit–Saunderson distribution at the same ⟨μ⟩ is forward-skewed (η≈0.12) but is **not**
the random-walk result — it must be sampled **directly over few large steps**, not
accumulated from small ones. (Sub-stepping, magnitude scaling, and per-step Wentzel are all
ruled out.)

## RESOLVED — the over-diffusion was a DIAGNOSTIC-CONFIG ARTIFACT, not a transport bug
The η measurements above all used `matrix_csd=true` (operator-split CSD **OFF**), the config the
range/backscatter diagnostics default to. In that config the CH-MS "soft-only" steps deflect the
electron but the matrix downscatter (energy loss) is skipped on those steps — so the electron
**scatters at full energy and wanders** (stop% ≈ few %), inflating η to ~0.46. With the **production**
config (operator-split CSD, `disable_electron_csd=false`, `SRTC_BSC_MATRIX_CSD=0`) the electron
loses energy on **every** step, so it slows *as* it scatters, stops within range (stop% ≈ 80 %), and
backscatters physically:

| model | η @0.5/1/2 MeV | stop% |
|---|---|---|
| matrix CSD (diagnostic) — isotropic | 0.44 / 0.46 / 0.48 | 1–3 % |
| **operator-split (production) — isotropic** | **0.15 / 0.19 / 0.21** | ~80 % |
| operator-split — CH-MS | 0.23 / 0.13 / 0.06 | ~85 % |

Physical η(Al) ≈ 0.15. **The production electron forward transport (isotropic within-group +
operator-split CSD) has near-physical backscatter — there is no angular over-diffusion bug.** The
whole "over-diffusion / GS / σ_transport-too-strong" thread was chasing a `matrix_csd=true`
diagnostic artifact (root causes A and B are MOOT for production). The GS sampler and the
σ_transport diagnostic remain, flag-gated/inert, but are **not** needed. The real remaining electron
issue is the **3D adjoint over-prediction = the CSD transpose (root cause C)** — the forward is fine.

## GS wired + measured — GS-of-the-soft-core does NOT fix backscatter (decisive)
The GS sampler (`sample_gs_mu`) was wired into `apply_soft_msc` (`SRTC_E_MSC_GS=1`, large step
`G₁·s≈0.5`, `G_l` from `wentzel_moments`). **η(0.5 MeV) = 0.717 vs Gaussian 0.727 — no change.**

**Why (important):** backscatter is carried by the **rare hard single-scatter tail** (a separate
Poisson process at rate `σ_hard`), NOT the soft core. Channel isolation: hard-tail-only η=0.45.
The GS distribution smooths the *core*; the tail corresponds to very high `G_l`, whose
`exp(−s·G_l)→0` over a step — so **GS-over-a-step cannot represent the hard tail**, and GS-ing the
soft part leaves η unchanged. Replacing the *soft* shape (Gaussian↔Wentzel↔GS) is a dead end for η.

**Therefore the backscatter fix is the HARD/elastic RATE**, i.e. root cause A — the electron
`σ_transport`/elastic cross section is ~10× too strong (`electron_transport_xs_check.rs`; the scale
sweep needs ~0.05 to reach η≈0.12; hard-only=0.45). **This REVERSES the Step-1 course-correction**
(which argued the ENDF full transport XS was legitimately larger and should be kept): the ENDF
electron elastic rate really is too strong, and the fix is to correct it (likely a μ̄
precision/parsing issue in the sensitive `σ_el·(1−μ̄)`, or the `σ_hard` derivation), NOT a soft-shape
change. GS remains valid for the soft core (beam-spread / dose-depth), kept flag-gated (off).

## Recommended path
1. **Sample the Goudsmit–Saunderson multiple-scattering distribution DIRECTLY over a large step**
   (one transport MFP ≈ `1/G₁`, so `G₁·s = O(1)` and only ~1 sample spans the range), NOT by
   accumulating small per-step deflections — the accumulation central-limits to isotropic
   regardless of the per-step shape (ruled out above). Use the Kawrakow/EGSnrc-style analytic GS
   sampling (or a tabulated GS inverse-CDF from the screened-Rutherford `G_l` moments), keyed on the
   physical **Highland `G₁`** (root cause A: the multigroup `σ_transport` is 10–2000× too strong, so
   do NOT drive the MS strength from it). Gate on η (`electron_backscatter.rs`) **and** the
   committed **`mono_e5` slab depth-dose** reference (η alone is under-constrained).
2. Separately, **fix the build-time electron `σ_transport`** so its magnitude/energy-dependence
   match Highland (root cause A) — it governs the spatial diffusion / dose-depth even once the
   angular *shape* is right.
3. Only after the forward is correct does the CSD transpose (Option B, `docs/CSD_TRANSPOSE_PHASE0.md`)
   deliver a correct adjoint.

Tooling in place: `tests/electron_backscatter.rs` (η, channel isolation, scale calibration),
`SRTC_E_MSC_{HARD,SOFT}_SCALE` knobs, electron matrix-scatter neutralisation under `electron_chms`.
Geant4 stays the electron reference.
