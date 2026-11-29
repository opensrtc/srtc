# Deferred: the adjoint electron transport gap

**Written 2026-11-23, at the open-source release of `opensrtc/srtc`. This work is
deliberately not being done for that release.** The gap is quantified, pinned by
regression tests, and honestly described to users; closing it is a separate
campaign.

This file exists because the investigation is spread across eight documents
written between 2026-07-12 and 2026-08-31, and **the earlier ones carry figures
that later work superseded.** A session picking this up and reading them in
directory order will chase numbers that are no longer true. Read this page first;
it says which document is current for what, and what the next experiment is.

---

## One paragraph

A 3D multigroup adjoint electron dose behind a shield is right at shallow depth
and falls short as the shield thickens: roughly **1.0 at 0.5 g/cm² of aluminium
and 0.69 at 1.35 g/cm²**, and markedly worse behind high-Z material
(**0.38 in tungsten** at matched areal depth). The response function is
exonerated and the scoring machinery is exonerated; the deficit is adjoint
histories **failing to arrive back at the source**, because the reverse walk
over-scatters. The named term is the multigroup `σ_transport`, which `track.rs`
states is "~16× too strong for MS" for electrons. A Highland-anchored
condensed-history branch already exists for exactly this and is gated
`electron_chms`, **default false for electrons** while `proton_chms` defaults
true. The obstruction to simply turning it on is that the adjoint of the
continuous-CSD operator is a derivation problem, not a code change — see
"ruled out" below.

## What is current, and what is superseded

| Claim | Status |
|---|---|
| Shallow adjoint electrons over-predict ~2.5–3.5× (`ELECTRON_PHYSICS_HANDOFF.md` §1, 2026-07-12) | **Superseded.** Closed 2026-07-31 by the electron S-ratio climb toll, default-on. Shallow went 1.39 → 0.96; reciprocity 0.40 → 0.90. |
| Deep adjoint electrons collapse to 0.007 at 10 mm (same table) | **Superseded in magnitude.** The shallow fix unmasked the deep deficit at its true size, ~0.47–0.69 depending on depth, not 10⁻³. |
| "The electron problem reduced to ONE open defect: the adjoint CSD transpose" (2026-07-12) | **Still the best single-sentence statement of the core**, but the 2026-08 work localised it further — to the arrival flux, with over-scattering named as the mechanism. |
| Response function is the suspect | **Ruled out**, 2026-08-30. Folding the forward's own arrival flux through the adjoint's own response reproduces the forward dose to **0.90×**; the residual is flux below the 0.1 MeV tally floor. |
| The viewer warns users about adjoint electron accuracy | **Removed** 2026-08-31. The answer depends on detector convention by up to 2.5×, and a one-line banner cannot say that. The numbers live in the validation table instead. |
| "Geant4 adjoint self-certifies to 1–2% at 1–5 mm in aluminium" | **False, and load-bearing.** `RMC01DetectorConstruction` nests the sensitive volume inside the shield orb with no overlap check; the recorded certification used `--sv-radius-mm 3`, so every shield ≤ 3 mm had its material entirely displaced by silicon — it certified a silicon ball. With a real shield, aluminium diverges at 1 mm (rare enormous-weight histories whose rate rises with depth; 6.5–7.0 mm read 0.5%-converged at 3e5 histories and blow up at 4e6). **Aluminium has no valid Geant4-adjoint certification at any depth.** Fe/Cu/W are sound: geometrically valid, 0.5%-converged at 2e7, and reproducing their own forward to 1.5–3.9%. |

Consequence of that last row: **do not treat the aluminium adjoint ratio as the
figure of merit.** Use the Fe/Cu/W rows, or compare against the Geant4 *forward*,
which is certified. Aluminium's measured dose numbers are stable (2e6 vs 2e7
histories: 50.18 vs 51.37 rad at 0.54 g/cm²) — it is the certificate that is
missing, not the number.

## Current measurements

Geant4 adjoint reference, AE9 electrons, Si point detector at SRTC's own
0.0233 g/cm², depths matched in areal density, SRTC's e→e + γ→e sum (Geant4 does
not decompose into channels). Raw reference values:
`tests/comparisons/g4_adjoint_materials.csv`.

| Shield | 0.54 g/cm² | 1.35 g/cm² |
|---|---|---|
| Aluminium | 1.01 | 0.69 |
| Iron | 0.77 | 0.25–0.29 |
| Copper | 0.56 | 0.25–0.29 |
| Tungsten | 0.38 | 0.53 |

Tungsten breaking the monotone trend in Z at the deeper row is **flagged and not
explained**.

Energy-resolved, on a 1.08 g/cm² Al sphere, adjoint ÷ 1D forward MC in the
`spherical_4pi` convention, indexed by that energy's ESTAR range as a multiple of
the shield thickness:

| Source energy | Range / shield | Ratio |
|---|---|---|
| 1.5 MeV | 0.83× | **0.03** |
| 2.5 MeV | 1.44× | 0.88 |
| 3.5 MeV | 2.02× | 1.68 |
| 5.0 MeV | 2.86× | 1.50 |

**The deficit is confined to electrons whose range falls short of the shield** —
dose carried by the straggling and bremsstrahlung tail. Above ~1.2× range the
adjoint is sound and mildly hot. Over a soft trapped environment the net is
0.49× the forward.

## Why it is over-scattering

From `ELECTRON_ADJOINT_CAMPAIGN_STATUS.md` (2026-08-29), the entry point for
detail:

- **The deficit is histories not arriving — but half of that was the harness,
  and that half is closed.** The first measurements had SRTC's arrival fraction
  at 0.315 against Geant4's 0.545 for 2 mm Al at 0.3 MeV. **P4 (2026-08-29)
  showed the sub-1-MeV part of that was the slab harness**, which sets
  `importance: 0.0` behind the detector and so kills any reverse history that
  turns around — where a sphere, and Geant4's sphere, let it carry on through
  material and come back. With sphere-faithful backing (`--backing-mm 2`) the
  0.3 MeV ratio goes 0.58 → **0.96**, and CH-MS changes nothing there. Above
  ~1 MeV the deficit is real and is the scattering term: 2 MeV goes 0.71 → 0.78
  with backing and → **0.96** with CH-MS as well. With both, the reverse walk
  reaches the source within 4–17% of Geant4 across 0.3–2 MeV. *That observable is
  closed — there is no third mechanism left in it.*
- **The detour ratio is a near-constant multiplier.** Path ÷ straight-line
  displacement is 1.43–1.71× Geant4's across a 13× range of energy and an 8× range
  of thickness. A near-constant factor points at one over-strong term rather than
  an energy-dependent kernel error.
- **An independent line on the same conclusion, needing no adjoint/forward
  comparison at all** (2026-08-31): going from a point detector to a 1 mm silicon
  sphere at 2 mm Al costs Geant4 a factor 2.45 and SRTC only 1.46. A thick
  detector is diluted by exactly the electrons that *stop* inside it, so a smaller
  penalty means SRTC's arriving spectrum is **too hard**. This is cheap to measure
  and is probably the best progress gauge for any attempted fix.

## Ruled out — do not re-try

Each of these was tried with evidence; the reasons are in
`ELECTRON_PHYSICS_HANDOFF.md` §0 and `ADJOINT_FIX_STRATEGY.md`.

- The S-evaluation (midpoint and destination variants).
- The σ_csd free-flight subtraction — mode-symmetric, so it cannot break the tie.
- Per-step angular shape via the central limit theorem.
- The flow-Jacobian adjoint weight — right idea, measured ~10× too weak. The
  retired `SRTC_E_CSD_JACOBIAN` implementation was also broken, and was the cause
  of an overnight hang.
- **The entire matrix-CSD / sub-grouped-transposed-CSD family** (PR #76). Matrix
  CSD is reciprocal but front-loads the forward: mx/op goes 1.47 → 0.007 with
  depth.
- The condensed-history multiple-scattering rewrite as a *replacement* for the
  multigroup operator (reverted; see the electron-MG-forward notes).

**That framing is from 2026-07-12 and the August work moved past it.** The
"derivation problem" description — a novel non-matrix transposed continuous-CSD
kernel — was written before P0–P4. What P2 found instead is that the dominant
term is named and a fix for it already exists in the tree: the multigroup
`σ_transport` is far too strong for multiple scattering, and the
Highland-anchored condensed-history branch (`SRTC_E_CHMS=1`,
`TrackOptions::electron_chms`) addresses exactly that. It is **measured, and it
works**:

| | CH-MS off | CH-MS on |
|---|---|---|
| AE9 vs Geant4 sphere, 3 mm | 0.57 | **0.76** |
| AE9 vs Geant4 sphere, 5 mm | 0.46 | **0.84** |
| Geometry-matched adj/fwd, 1.08 g/cm² | 0.50 | **0.80** |

It is still `default = false` for electrons, and P3 named exactly three things
that would settle flipping it. One of them — separating the sub-MeV residual from
the harness artifact — was done by P4 the same day. **Two remain**, and they are
the open work:

1. The full physics tier's electron arm green with `SRTC_E_CHMS=1`.
2. An explanation for the mid-energy band overshoot. Narrow bands at
   1.08 g/cm² move the *wrong* way: adjoint/forward goes 0.88 → **1.83** at
   2.5 MeV and 1.68 → **2.77** at 3.5 MeV, while 1.5 MeV and 5.0 MeV barely
   move. A full trapped spectrum improves while its mid-energy bands
   over-predict by 1.8–2.8×, so CH-MS is *redistributing where dose is credited
   across energy*, not scaling it. An environment weighted differently from AE9
   could land on the bad side of that, which is why the switch is not yet the
   default.

This is a much more tractable position than "derive a new kernel", and anyone
picking the problem up should start from it rather than from the July framing.

## Open leads, in the order worth trying

1. **Measure before deriving.** Re-run the point-vs-volume detector dilution
   ratio as the primary instrument. It isolates the hardness of the arriving
   spectrum without any adjoint/forward normalisation, so it cannot be confounded
   by the convention mismatch that has cost this campaign twice.
2. **Explain the mid-energy band overshoot**, which is blocker 2 above and the
   real intellectual content. CH-MS replaces one scattering treatment with
   another; the question is why that redistributes dose across source energy
   rather than scaling it, and whether the overshoot is CH-MS over-correcting or
   a second error that CH-MS merely uncovers.
3. **Attack `σ_transport` at its source.** The comment in `track.rs` asserts ~16×
   too strong for multiple scattering. Confirm that independently against the
   library's own stored moments (`forward_3d_angular_distributions` is the
   instrument), then decide whether the defect is in the collapse
   (`srtc-data/src/multigroup/matrices.rs`) or in how `mgxs.rs` consumes it. A
   data-side error there would be cheaper to fix than any kernel work, and would
   make CH-MS a workaround rather than the fix.
4. **Only if all of that fails**, the transposed continuous-CSD derivation.
4. **Separately, and independently useful:** the high-Z electron gap shows in the
   1D *forward* too (tungsten 0.07–0.09 of Geant4, pinned in
   `dose_depth_materials.rs`), and copper is low in both legs at once, which
   agree with each other and depart from Geant4 together. That signature is
   data-side, not transport-side, and it may share a root with item 2.

## What enforces this today

Do not close any of these without re-measuring; several bands are pinned at
known-bad values precisely so that drift fails loudly.

| Test | Role |
|---|---|
| `tests/adjoint_regression.rs::electron_reciprocity_shape_ratio_is_flat` | `#[ignore]`d flip-green target for the CSD transpose |
| `tests/reference_adjoint_dose.rs` | pinned band for the Al adjoint electron case + `#[ignore]`d target |
| `tests/reference_fe_w_dose_depth.rs` | pinned Fe deep-electron collapse and W brems-buildup gap |
| `tests/dose_depth_materials.rs` | the Z spread; pins the tungsten forward deficit at 0.02–0.30, target `#[ignore]`d |
| `tests/deterministic_raytrace.rs` | pins the raytrace-vs-adjoint electron deficit |
| `src/validation/response_fold.rs::fold_1d_closure_vs_section7` | reproduces the 0.90 response-function closure |

## What to tell users in the meantime

- The **1D forward** continuous-energy solver is the better electron path at
  shallow depth — 1.01–1.07 of Shield2Dose at 1–2 mm Al, and 0.95 of the Geant4
  forward at 0.5 mm — and it carries no adjoint transpose. It is **not** a way
  around the deep-electron problem: against the Geant4 forward sphere it also
  degrades with depth, 0.95 → 0.47 over 0.5–5 mm Al. Prefer it for shallow
  electron dose; treat deep electron dose as uncertain in either solver.
- The viewer's Adjoint tab **defaults to the Geant4 `G4Adjoint` engine** when
  `SRTC_G4_BIN` is set, falling back to SRTC otherwise. That default was chosen
  for this reason and should stay until the gap closes.
- SRTC's 3D adjoint remains sound for **protons** at depth (measured 0.86–1.01
  over the adjoint fix campaign) and is useful for **relative** shield screening
  in electrons, where a consistent bias largely cancels. It is a ratio tool for
  electrons, not an absolute one.
- **Always quote the detector convention with the ratio.** The same 2 mm
  aluminium problem reads 1.01 against Geant4 with a point detector and 1.70 with
  a 1 mm silicon ball. A ratio without its convention is not a result.

## Document map

| Document | Read it for | Caution |
|---|---|---|
| `ADJOINT_ELECTRON_SINGLE_TRACK.md` | **Start here.** The track-level instrument and P1–P4 in order. P3 names what blocks flipping CH-MS; P4 closes one of the three | the most current document in the set |
| `ELECTRON_ADJOINT_CAMPAIGN_STATUS.md` | P0–P3 findings, what is settled, the detour-ratio tables | current as of 2026-08-30; its arrival-fraction table predates P4's harness finding |
| `ADJOINT_ELECTRON_SINGLE_TRACK.md` | the track-level instrument and every measurement it produced | — |
| `ADJOINT_ELECTRON_RECIPROCITY.md` | the forward↔adjoint dose-depth harness | early tally-convention offsets since reconciled |
| `ELECTRON_PHYSICS_HANDOFF.md` | the ruled-out list, and the decision to default to Geant4 | **§1's ratio table is superseded** |
| `ADJOINT_FIX_STRATEGY.md` | the attempted fixes and why each failed | — |
| `CSD_TRANSPOSE_SCOPE.md`, `CSD_TRANSPOSE_PHASE0.md` | the transpose derivation attempts | — |
| `ELECTRON_DOSE_SNAPSHOT.md` | the 3-way Geant4 / Shield2Dose / SRTC comparison | superseded by the 2026-08-31 re-measurement |
| `SRTC_VS_GEANT4_ADJOINT_RESULTS.md` | the Geant4 adjoint comparison harness and results | predates the certification finding |
| `VALIDATION_REFERENCE.md` §7 | the running open-items log | mixes eight months of Fixed/Open rows; not a status page |
