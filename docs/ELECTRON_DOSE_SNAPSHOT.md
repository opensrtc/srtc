# Electron Dose Snapshot — Geant4 vs Shield2Dose vs SRTC 3D adjoint

Point-in-time comparison of the electron dose vs Al depth, **before further tweaks**.
Case: AE9 electron spectrum (IRENE 350 km), solid-Al sphere / Spherical4Pi geometry.

- **Geant4** 11.4 solid-Al-sphere forward reference (`geant4/sphere_dose/out/ae9_geant4.csv`, `geant4_rad_day`).
- **Shield2Dose** reference (same file, `shield2dose_rad_day`).
- **SRTC 3D adjoint MC** — `srtc compare-transport-modes --all-depths` (`srtc_3d_adjoint_mc_rad`, 20k histories/depth, scaled at depth).

Data: `tests/comparisons/electron_dose_snapshot/ae9_electron_three_way.csv` (regenerate
with `compare-transport-modes`; the comparisons dir is gitignored).

| Al mm | Geant4 [rad/day] | Shield2Dose | SRTC 3D adj | SRTC/G4 | S2D/G4 |
|------:|-----------------:|------------:|------------:|--------:|-------:|
| 0.5 | 1.027e+03 | 1.140e+03 | 3.010e+03 | 2.93 | 1.11 |
| 0.6 | 8.218e+02 | 8.239e+02 | 2.204e+03 | 2.68 | 1.00 |
| 0.7 | 5.912e+02 | 6.129e+02 | 1.736e+03 | 2.94 | 1.04 |
| 0.8 | 4.372e+02 | 4.676e+02 | 1.363e+03 | 3.12 | 1.07 |
| 0.9 | 3.247e+02 | 3.648e+02 | 1.071e+03 | 3.30 | 1.12 |
| 1.0 | 2.786e+02 | 2.905e+02 | 8.541e+02 | 3.07 | 1.04 |
| 1.5 | 9.745e+01 | 1.178e+02 | 3.684e+02 | 3.78 | 1.21 |
| 2.0 | 6.110e+01 | 5.866e+01 | 1.850e+02 | 3.03 | 0.96 |
| 3.0 | 1.391e+01 | 1.590e+01 | 3.967e+01 | 2.85 | 1.14 |
| 4.0 | 4.012e+00 | 4.440e+00 | 6.644e+00 | 1.66 | 1.11 |
| 8.0 | 3.918e-02 | 1.995e-01 | 1.546e-02 | 0.39 | 5.09 |
| 10.0 | 1.120e-01 | 1.356e-01 | 4.482e-03 | 0.04 | 1.21 |
| 15.0 | 6.446e-02 | 9.491e-02 | 1.028e-05 | 0.00 | 1.47 |
| 20.0 | 4.601e-02 | 7.632e-02 | 7.252e-06 | 0.00 | 1.66 |
| 30.0 | 5.940e-02 | 5.452e-02 | 2.402e-06 | 0.92 | 0.92 |
| 40.0 | 3.543e-02 | 4.166e-02 | 5.024e-07 | 0.00 | 1.18 |
| 50.0 | 1.725e-02 | 3.297e-02 | 7.732e-08 | 0.00 | 1.91 |

## Where we are

- **Shallow (0.5–3 mm): SRTC 3D adjoint over-predicts Geant4 by a ~3× nearly-flat
  factor** (2.7–3.8×). A near-constant multiplicative offset — consistent with the
  adjoint under-attenuation seen in the reciprocity sweep manifesting as an
  over-prediction, plus a possible normalization component.
- **Transition ~4 mm** (1.66×), crossover ~4–6 mm.
- **Deep (≥8 mm): SRTC collapses** — 0.39× at 8 mm, then 5–6 orders too low by
  15 mm+ (the adjoint does not build the deep bremsstrahlung / plural-scatter tail).
- **Geant4 vs Shield2Dose** agree well shallow (0.96–1.21×); deep, Shield2Dose runs
  higher than Geant4 (over-predicts the deep brem tail — a known separate finding;
  the 8 mm Geant4 point looks statistically low).

## Progress vs the prior baseline

Earlier (pre-Bug-A) the 3D adjoint over-predicted **5–160×** shallow and collapsed
beyond ~15 mm. After the forward-transport work (Bug A energy-loss fix; Bug B
condensed-history MSC available but adjoint stays on the transport correction), the
shallow over-prediction is down to **~3×** and the crossover has moved inward to
~4–6 mm. The two open adjoint issues are the **~3× shallow over-prediction** (adjoint
under-attenuation — see `docs/ADJOINT_ELECTRON_RECIPROCITY.md`, CSD reciprocity is
the dominant lever) and the **deep collapse** (missing brem/plural-scatter tail).
