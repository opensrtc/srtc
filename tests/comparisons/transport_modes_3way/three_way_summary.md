# Three-way dose–depth + spectrum-peak summary (2026-07-26)

Solid Al sphere, central Si detector (radius = depth/10, floored 0.1 mm),
IRENE 350×350 km 53° environment (AE9 electron / AP9 proton), all doses
rad/day per the shared normalization. Default physics (branch
`phase5/discrete-brems-straggling`, `SRTC_E_DISCRETE_BREMS` **off** — i.e.
pre-P5 production behavior).

Engines:
- **SRTC 1D fwd** — continuous-energy 1D forward MC (Spherical4Pi), 115k
  histories/depth (`compare-transport-modes --all-depths`,
  `transport_modes_compare.csv`).
- **SRTC 3D adj** — 3D multigroup adjoint MC, 4 000 histories, seed 1
  (`ae9_sphere_spectrum_dump::dump_adjoint_dose_at_depths`).
- **G4 adjoint** — committed reference
  `geant4/sphere_dose_adjoint/reference/adjoint_dose_depth.csv` (400k, ±13 %
  class uncertainties at depth).

## Electron (AE9)

| depth | SRTC 1D fwd | SRTC 3D adj | G4 adjoint | 1D/G4 | 3Dadj/G4 |
|---|---|---|---|---|---|
| 1 mm  | 2.958e+02 | 3.699e+02 | 3.095e+02 | 0.96 | 1.20 |
| 2 mm  | 7.313e+01 | 5.573e+01 | 5.264e+01 | 1.39 | 1.06 |
| 5 mm  | – ¹ | 5.336e-01 | 1.140e+00 | – | 0.47 |
| 10 mm | 7.730e-02 | 3.751e-02 | 6.585e-02 | 1.17 | 0.57 |

¹ 5 mm is not on the Shield2Dose depth grid; 1D brackets: 4 mm = 8.813,
8 mm = 0.161 rad/day.

Notes: the 3D-adjoint deep values here are single-seed 4 000-history draws of
a heavy-tailed estimator — the converged multi-seed state is 0.65–0.86 vs G4
at 10 mm (docs/ADJOINT_FIX_STRATEGY.md), and `SRTC_E_DISCRETE_BREMS=1`
(Phase 5, PR #163) moves the 10 mm mean 0.65 → 0.77.

## Proton (AP9)

| depth | SRTC 1D fwd | SRTC 3D adj | G4 adjoint | 1D/G4 | 3Dadj/G4 |
|---|---|---|---|---|---|
| 1 mm  | 4.570e+00 | 4.669e+00 | 5.207e+00 | 0.88 | 0.90 |
| 2 mm  | 2.659e+00 | 2.579e+00 | 2.727e+00 | 0.97 | 0.95 |
| 5 mm  | – ¹ | 1.597e+00 | 1.543e+00 | – | 1.03 |
| 10 mm | 1.045e+00 | 1.065e+00 | 1.027e+00 | 1.02 | 1.04 |

¹ 1D brackets: 4 mm = 1.758, 8 mm = 1.200 rad/day.

## Spectrum peaks at the detector — electrons and photons (AE9 run)

SRTC = 3D MG **forward** (40 k histories, per-history track-length flux,
`tests/comparisons/ae9_sphere_spectra/`); G4 = committed **forward**
reference spectra (`geant4/sphere_dose/reference/ae9_electron/`,
track-length mm per source). The two ADJOINT engines are dose-only — no
adjoint spectra exist on the G4 side, so the forward engines carry the
spectral comparison. Peak search windows: e⁻ > 0.1 MeV (the sub-0.1 MeV
slowing-down pile-up otherwise dominates the differential), γ > 0.02 MeV.
Peak energies are cross-comparable; fluence magnitudes are engine-normalized
(different units).

| depth | species | SRTC E_peak (MeV) | SRTC peak dφ/dE (/hist/MeV) | SRTC Σφ (/hist) | G4 E_peak (MeV) | G4 peak dφ/dE (mm/src/MeV) | G4 Σ (mm/src) |
|---|---|---|---|---|---|---|---|
| 1 mm | e⁻    | 0.122 | 1.22e+06 | 1.83e+05 | 0.346 | 4.32e-05 | 1.15e-05 |
| 1 mm | γ     | 0.034 | 6.69e+04 | 4.14e+02 | 0.040 | 1.56e-04 | 2.65e-06 |
| 2 mm | e⁻    | 0.115 | 2.12e+05 | 3.42e+04 | – ² | – | – |
| 2 mm | γ     | 0.033 | 2.16e+04 | 1.72e+02 | 0.082 | 3.92e-04 | 9.72e-06 |
| 5 mm | e⁻    | 0.103 | 1.69e+04 | 2.73e+03 | – ² | – | – |
| 5 mm | γ     | 0.027 | 1.35e+03 | 1.95e+01 | 0.069 | 4.01e-04 | 1.07e-05 |
| 8 mm | e⁻    | 0.115 | 4.60e+03 | 8.51e+02 | – ² | – | – |
| 8 mm | γ     | 0.024 | 1.51e+03 | 2.00e+01 | 0.033 | 5.76e-04 | 5.76e-04 |

² The committed G4 e⁻ spectra beyond 1 mm are statistically empty (the same
zero-stat rows visible in that reference's dose_depth.csv at 2/8 mm) — only
the 1 mm electron spectrum is usable on the G4 side.

### Observations flagged for follow-up

1. **SRTC transmitted-e⁻ peak softer than G4** at 1 mm: 0.12 vs 0.35 MeV.
   Consistent with the known low-energy secondary pile-up (1 keV floor) and
   the missing-straggling soft-⟨E⟩ bias; re-measure under
   `SRTC_E_DISCRETE_BREMS=1` once P5 defaults on.
2. **γ:e⁻ fluence ratio mismatch ~100×** at 1 mm (SRTC 0.2 % vs G4 23 % in
   the >0.02 / >0.1 MeV windows). Needs a units/normalization audit before
   physics interpretation (per-species estimator conventions differ between
   the engines), but sits in the same family as the σ_brems×⟨k⟩ provenance
   question from Phase 5 — the absolute photon number rate has never been
   compared, only spectral shapes.
3. **SRTC γ peak pinned low (0.024–0.034 MeV) vs G4 (0.033–0.082 MeV
   hardening with depth)**: the MG photon model omits photoelectric
   absorption, so soft photons accumulate instead of being absorbed —
   relevant to internal-charging dose fields behind thick shields.

Reproduce:
```
./target/release/srtc compare-transport-modes --all-depths --mc3d-histories 4000 \
  --output tests/comparisons/transport_modes_3way
cargo test --release --features geometry_3d --test ae9_sphere_spectrum_dump -- --ignored --nocapture
```
