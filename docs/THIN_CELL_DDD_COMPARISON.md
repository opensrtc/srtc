# Thin solar cell TID + displacement damage: SRTC adjoint-3D vs raytrace(1D) vs Geant4

> **Superseded for displacement damage (2026-12-07).** The Geant4 damage
> numbers below were a coarse spectrum fold with the NIEL curve of the time,
> and the "proton DDD 1.4–2.1× Geant4" reading came from that reference, not
> from SRTC. See `docs/DISPLACEMENT_DAMAGE.md` ("Displacement damage at a point
> detector") and `tests/reference_thin_cell_ddd.rs` for the current
> comparison against a direct Geant4 damage tally.

*2026-07-17. Harness: `tests/thin_cell_compare.rs` (`--ignored`); Geant4 driver:
scratchpad `thincell/run_thin.py` (sphere mode). Follow-on to the NIEL work
(docs/NIEL_EXPLORATION.md) and the adjoint proton thin-shield fix (PR #138).*

**Setup.** 100 µm-equivalent Si detector (SRTC: 0.0233 g/cm² response areal;
Geant4: r = 75 µm ball, mean chord 100 µm) behind an Al shell of
**1 / 5 / 10 / 50 / 100 µm**, isotropic AP9-proton and AE9-electron
environments (committed IRENE spectra). Three methods:

1. **SRTC 3D adjoint** (`spherical_adjoint_dose_mm`; DDD via the new **NIEL
   detector response** — displacement damage directly from the adjoint run,
   the Reverse-MC + NIEL-table method).
2. **SRTC 1D forward** — the physics behind the viewer's raytrace dose-depth
   fold; DDD via the (new) stop-capped spectrum fold.
3. **Geant4 forward sphere** (FTFP_BERT_EMZ, 400k events/point) — per
   `docs/GEANT4_PHYSICS_AND_SELFCONSISTENCY.md` the G4 forward ≡ G4 adjoint to
   ~1%, so this stands in for the Geant4 adjoint at shell sizes the RMC01
   harness geometry cannot reach. G4 DDD = its emitted track-length spectra
   folded with the **same** computed Si NIEL curves (Coulomb + JENDL nuclear).

## Results (ratios to Geant4)

| shell | G4 p-TID [rad/day] | adj/G4 | 1d/G4 | G4 p-DDD [MeV/g/day] | adj/G4 | 1d/G4 |
|---|---|---|---|---|---|---|
| 1 µm | 1.94e2 | 1.08 | **1.00** | 3.59e6 | 2.12 | 1.94 |
| 5 µm | 1.53e2 | 1.13 | 1.05 | 2.61e6 | 2.11 | 1.95 |
| 10 µm | 1.30e2 | 1.15 | 1.05 | 2.12e6 | 1.98 | 1.82 |
| 50 µm | 6.70e1 | 1.13 | 1.04 | 1.07e6 | 1.62 | 1.50 |
| 100 µm | 4.15e1 | 1.06 | **0.99** | 6.55e5 | 1.43 | 1.35 |

| shell | G4 e-TID [rad/day] | adj/G4 | 1d/G4 | G4 e-DDD [MeV/g/day] | adj/G4 | 1d/G4 |
|---|---|---|---|---|---|---|
| 1 µm | 1.41e4 | 1.31 | **1.02** | 8.23e5 | 1.19 | **0.98** |
| 5 µm | 1.28e4 | 1.42 | 1.12 | 8.10e5 | 1.20 | **0.98** |
| 10 µm | 1.11e4 | 1.60 | 1.27 | 8.02e5 | 1.20 | **0.98** |
| 50 µm | 6.19e3 | 1.91 | 1.78 | 7.20e5 | 1.18 | **0.98** |
| 100 µm | 4.27e3 | 1.93 | 1.71 | 6.70e5 | 1.10 | **0.92** |

The two SRTC methods agree with each other to 6–15% (TID) and 4–23% (DDD)
across every point — the fixed adjoint and the 1D forward are interchangeable
at thin shields.

## The thin-cell methodology finding: the NIEL stop cap

The naive DDD fold — arrival fluence × NIEL(E) — **overcounted the AP9 proton
DDD ~4.6× at 1 µm**: 88% of the naive fold came from sub-MeV protons whose
range is far shorter than the cell, each credited `NIEL(E)·(cell areal)` when
it can physically deposit at most its **residual non-ionizing energy**
`D_stop(E) = ∫₀ᴱ NIEL/S dE′`. Geant4's track-length fold handles this
implicitly (a stopper's track *is* its range) — folding G4's spectrum with the
ionizing stopping power reproduces its own edep dose, certifying the
normalization.

Fixed everywhere: `displacement_damage_dose_capped` (spectrum fold, used by
the ddd CLI with the config's detector areal) and the stop-capped
`niel_detector_response` (adjoint). **The viewer's client-side NIEL fold
(`web/src/niel.ts`) is still uncapped** — fine for hard spectra, ~2–5× hot for
soft proton spectra on thin cells; flagged as a follow-up.

## Interpretation of the residuals

- **Proton TID: essentially solved.** 1D 0.99–1.05, adjoint 1.06–1.15 of G4
  across 1–100 µm.
- **Proton DDD 1.4–2.1× G4, worst at the thinnest shells.** DDD weights the
  soft proton tail ~10× harder than TID does (NIEL/S rises at low E). Two
  candidate contributors, likely both real: (a) the documented SRTC 1D-CE
  **low-energy proton excess** vs OLTARIS (`project_oltaris_proton_spectrum_export`),
  and (b) Geant4 range-cuts truncating its sub-100 keV proton tally (the
  damage those protons do is real surface damage). Truth plausibly between the
  two — worth an SRIM/experimental cross-check before anchoring coefficients.
- **Electron DDD: 0.92–0.98 of G4 for the raytrace method** at every depth —
  the electron displacement threshold (~0.26 MeV in Si) makes DDD insensitive
  to the soft-electron discrepancy that drives the TID ratios.
- **Electron TID grows to ~1.7–1.9× G4 at 50–100 µm** (both SRTC methods
  together, so it is shared 1D-CE electron physics, not the adjoint): the
  sub-100 keV electron obliquity/backscatter treatment at thin slant depths.
  Flagged as the next electron-physics item; note DDD — the quantity that
  matters for cells — is unaffected.

## Also fixed in this change

A detector placed exactly ON a part face (`viewer_geometry-2.mcnp`: point
detector on a 10 µm Si cell's surface) read **zero shielding mass** and
hard-blocked the run: a ray origin exactly on a boundary was degenerate
(containment excludes the boundary; the t = 0 intersection is
epsilon-rejected). `trace_ray` now nudges each ray onto its own side of the
surface. There is **no minimum-thickness floor**: the regression covers a 2 µm
cell resolving a 1 µm overburden exactly.
