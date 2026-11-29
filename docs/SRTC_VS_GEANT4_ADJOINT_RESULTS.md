# SRTC vs Geant4 adjoint dose — comparison snapshot

Absorbed dose in Si vs Al shield depth, **Spherical4Pi** (4π solid Al sphere, central Si
detector) — SRTC 3D multigroup adjoint vs the Geant4 adjoint app (`exampleRMC01`), with
Shield2Dose (IRENE) as an independent cross-check. **Geant4 = reference.**

Reproduce:
```
source geant4.sh; export SRTC_G4_BIN=…/exampleRMC01
python3 geant4/sphere_dose_adjoint/scripts/compare_srtc_vs_geant4_adjoint.py \
  --depths-mm 1,2,5,10 --mc3d-histories 100 --g4-histories 40000 --no-self-check
```
(Proton forward-peaking + continuous dE/dx are **default-on**; Spherical4Pi is the sweep
geometry, matching the sphere references — see `docs/PROTON_FORWARD_PEAKING_SCOPE.md`,
`docs/GEANT4_PHYSICS_AND_SELFCONSISTENCY.md`.)

## Result (2026-08-30, converged)

`--mc3d-histories 8000 --g4-histories 1000000`. The statistics matter more than
anything else on this page: at the 40k/100 settings the earlier snapshots used, the
Geant4 deep-electron point was a 2x high fluctuation and the SRTC one was 4x low, and
the two errors compounded into conclusions that did not survive convergence. Every
number below is quoted with the run that produced it.

| species | depth mm | G4 rad | G4 unc | SRTC rad | **SRTC/G4** | CH-MS | S2D/G4 |
|---|---|---|---|---|---|---|---|
| proton | 1 | 5.2630e0 | 0.99% | 4.6821e0 | **0.890** | 0.888 | 0.994 |
| proton | 2 | 2.7651e0 | 0.99% | 2.5745e0 | **0.931** | 0.931 | 1.042 |
| proton | 5 | 1.5637e0 | 0.99% | 1.5755e0 | **1.008** | 1.003 | — |
| proton | 10 | 1.0328e0 | 0.99% | 1.0192e0 | **0.987** | 0.983 | 1.053 |
| electron | 1 | 3.0768e2 | 0.99% | 2.6931e2 | **0.875** | 0.739 | 0.944 |
| electron | 2 | 5.2123e1 | 0.99% | 4.5469e1 | **0.872** | 0.917 | 1.126 |
| electron | 5 | 1.1353e0 | 1.10% | 5.7107e-1 | **0.503** | 0.927 | — |
| electron | 10 | 6.1461e-2 | 8.82% | 2.6304e-2 | *0.428* | *0.476* | **2.207** |

> **2026-08-30 — the 10 mm column is dead, and the reason is the reference.**
> `compare_g4_forward_vs_adjoint.py` (electron, 0.05–100 MeV power law, 2e6
> forward / 1e6 adjoint) checks the Geant4 adjoint against the Geant4 *forward*
> in the same binary with the same physics list:
>
> | shield | fwd·πR² | adjoint | adj/fwd |
> |---|---|---|---|
> | 1 mm | 3.0273e-2 | 3.0624e-2 | **1.012** |
> | 2 mm | 1.2960e-1 | 1.3162e-1 | **1.016** |
> | 5 mm | 2.2654e-1 | 2.2525e-1 | **0.994** |
> | 10 mm | 1.8737e-1 | **2.8151e+69** | 1.5e+69 |
>
> The Geant4 adjoint self-certifies to 1–2% at 1–5 mm and **diverges by 69 orders
> of magnitude at 10 mm** (53.6% reported error). So the deep reference is not a
> reference. This explains the S2D/G4 = 2.21 anomaly below and the 2× move in the
> Geant4 10 mm value between 40k and 1M histories — both are the same divergence.
> **No 10 mm ratio on this page means anything**, in either direction, and an
> SRTC "overshoot" measured against it is measured against nothing.
>
> It also reframes SRTC's own deep instability: adjoint weight divergence at
> depth is a property of the method in this geometry, not an SRTC defect. The
> reference has it worse.

> **2026-08-31 — retracting the block above. The self-check was measuring a
> silicon ball.** `RMC01DetectorConstruction` places the Si sensitive volume as a
> **daughter of the shield orb** (`G4PVPlacement(..., logicShield, ...)`), with no
> overlap check. Every number in the table above was taken at `--sv-radius-mm 3`,
> so for the 1, 2 and 3 mm shields the 3 mm silicon daughter displaced the entire
> shield: there was no aluminium in the problem. The tell is that the shield
> material stops mattering — at a 3 mm shield, `G4_Al` and `G4_W` agree to 0.2%
> (2.1029e-1 vs 2.1072e-1), while nested at `--sv-radius-mm 0.5` the same two
> differ by **137×** (7.1677e-4 vs 5.2415e-6). "Self-certifies to 1–2% at 1–5 mm"
> certified the adjoint method in solid silicon.
>
> **With a real shield, aluminium diverges everywhere, not at depth.** Nested at
> `--sv-radius-mm 0.3` inside 1 mm of Al, 4e6 adjoint histories give **3.41e+67**
> against a forward leg measured to 0.91% (2.3351e-4). The box detector the dose
> harness uses does the same (9.1e66 at 1 mm, 7.0e66 at 2 mm), so detector shape
> is not the cause. And the divergence is a **rare enormous-weight history whose
> rate rises with depth**, not a threshold: 6.5 and 7.0 mm Al read 0.111 and 0.096
> at 0.50% precision with 3e5 histories and both blow up to 1.4e+69 at 4e6.
> Apparent convergence at low statistics is not evidence of health.
>
> **It needs both the power-law spectrum and aluminium.** Fe, Cu and W stay finite
> and 0.5%-converged at 2e7 histories out to 12 mm (9.4–23 g/cm²), and the
> **file-spectrum** dose runs the comparisons actually use are stable in aluminium
> too — 2e6 vs 2e7 histories give 50.18 vs 51.37 rad at 0.54 g/cm² and 1.084 vs
> 1.111 at 1.35. So the divergence belongs to
> `SetPowerLawPrimSpectrumForAdjointSim` in a low-Z (long reverse-walk) shield, not
> to the adjoint method as exercised by this page's dose numbers.
>
> **What is certified, geometrically validly and converged** (1e8 forward / 2e7
> adjoint, `--sv-radius-mm 3` nested inside a thicker shield, both legs at 0.5%):
>
> | shield | Fe | Cu | W |
> |---|---|---|---|
> | 3.5 mm | 1.037 | 1.039 | 1.023 |
> | 4.0 mm | 1.033 | 1.029 | 1.015 |
>
> Fe/Cu/W reproduce their own forward to **1.5–3.9%** — real, and looser than the
> retracted 1–2%. **Aluminium has no valid certification at any depth**, because
> every geometrically valid Al point diverges once the statistics are sufficient to
> find the tail. The `#[guard]`s that would have caught both defects are now in
> `compare_g4_forward_vs_adjoint.py` (refuses `SV radius >= shield`) and
> `compare_srtc_vs_geant4_adjoint.py` (refuses a detector whose corner does not fit
> inside the shield orb).

**The 10 mm electron row is not usable, for two independent reasons.** SRTC has not
converged there — the absolute dose reads 8.33e-3 / 3.26e-2 / 2.63e-2 at 100 / 2000 /
8000 histories with CH-MS off, and 6.14e-2 / 1.82e-1 / 2.92e-2 with it on, a 6x swing
between adjacent settings. And the reference disagrees with itself: S2D/G4 = **2.21**
there, against 0.94-1.13 at 1-5 mm, and it got *worse* as Geant4 converged (1.11 at 40k
-> 2.21 at 1M), which is the opposite of a statistics problem. Either the Geant4 adjoint
has its own deep-electron issue or the two references genuinely diverge. Until that is
settled, nothing should be concluded from 10 mm.

### Convergence (electron, absolute rad, SRTC adjoint histories)

| depth | n=100 | n=2000 | n=8000 |
|---|---|---|---|
| 1 mm off | 2.608e2 | 2.645e2 | 2.693e2 |
| 2 mm off | 3.470e1 | 4.409e1 | 4.547e1 |
| 5 mm off | 6.336e-1 | 4.983e-1 | 5.711e-1 |
| 10 mm off | 8.333e-3 | 3.261e-2 | 2.630e-2 |
| 10 mm on | 6.139e-2 | 1.816e-1 | 2.921e-2 |

## Reading it

- **Geant4 is validated at 1-5 mm**: S2D/G4 = 0.94-1.13. It is NOT validated at 10 mm
  (2.21) — see above.
- **Proton: closed.** 0.89-1.01 across a 10x depth range, both with and without CH-MS
  (the switch is electron-only; the proton rows are identical to 3 s.f., which is the
  check that it is scoped correctly).
- **Electron, default: 0.87 at 1-2 mm, falling to 0.50 at 5 mm.** A monotonic
  attenuation deficit — dose falls off too fast with depth. The 2.5-3.5x shallow
  *over*-prediction the 2026-07-11 snapshot reported is **gone**; anything reasoning from
  a "front-loaded depth-dose" is reasoning from a fixed bug.
- **CH-MS: costs shallow, pays at depth.** 1 mm 0.875 -> 0.739, 2 mm 0.872 -> 0.917,
  5 mm 0.503 -> **0.927**. The 5 mm gain is the substantive one and it is well converged
  on both sides. This does not settle the flip: the mid-energy overshoot that blocks it
  was measured on narrow bands against forward references, and nothing here tests that.
- **Consistent with the response-fold work.** `src/validation/response_fold.rs`
  exonerates the response operator (0.90 closure against the 1D stack, reproduced), so
  the residual electron deficit has to sit in the arrival flux — which is what the
  track-level Geant4-adjoint comparison measures directly (escape fraction 0.25-0.82 of
  Geant4's, detour 1.43-1.71x too tortuous).

Reproduce (both columns):
```
source /path/to/geant4.sh; export SRTC_G4_BIN=…/exampleRMC01
python3 geant4/sphere_dose_adjoint/scripts/compare_srtc_vs_geant4_adjoint.py \
  --depths-mm 1,2,5,10 --mc3d-histories 8000 --g4-histories 1000000 --no-self-check
# and again with SRTC_E_CHMS=1 for the CH-MS column
```
Do not use the older `--mc3d-histories 100 --g4-histories 40000` settings: they are what
produced the retracted numbers above.

Full CSV: `tests/comparisons/geant4_adjoint_compare_final/srtc_vs_geant4_adjoint.csv`
(gitignored).
