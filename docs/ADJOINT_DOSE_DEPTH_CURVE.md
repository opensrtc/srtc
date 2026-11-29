# Adjoint dose-depth curve — Geant4 vs SRTC 3D multigroup adjoint

Dose in Si vs Al shield depth, Spherical4Pi (solid Al sphere + central Si detector), IRENE
AP9 proton / AE9 electron fields. **Geant4 11.4 = reference** (`geant4/sphere_dose/reference/`,
`FTFP_BERT_EMZ`); **SRTC = 3D multigroup adjoint** (`srtc compare-library-selection`, 400 hist).
Signed: run on commit `9455298` (main, 2026-07-12).

## Proton (AP9) — dose [rad/day]

| depth mm | Geant4 | SRTC 3D adj | **SRTC/G4** |
|---|---|---|---|
| 1  | 4.478 | 1.662 | **0.37** |
| 2  | 3.616 | 1.643 | **0.45** |
| 5  | 1.523 | 1.084 | **0.71** |
| 10 | 1.165 | 0.872 | **0.75** |
| 20 | 0.670 | 0.626 | **0.93** |

SRTC proton adjoint **under**-predicts, converging toward Geant4 with depth (0.37 → 0.93). The
shallow deficit is the known AP9 thin-shield under-prediction.

## Electron (AE9) — dose [rad/day]

| depth mm | Geant4 | SRTC 3D adj | **SRTC/G4** |
|---|---|---|---|
| 0.5 | 1052 | 3071 | **2.92** |
| 1   | 196.9 | 878.3 | **4.46** |
| 3   | 7.003 | 38.08 | **5.44** |
| 5   | 0.620 | 1.243 | **2.00** |
| 8   | (stat 0)† | 0.0175 | — |
| 10  | ~0.12‡ | 9.0e-4 | ~0.007 |

SRTC electron adjoint **over**-predicts 2.9–5.4× shallow/mid, then **collapses** deep (0.007 @10 mm)
— the "front-loaded" depth-dose. This is the open **CSD transpose** issue (root cause C,
`docs/CSD_TRANSPOSE_PHASE0.md`): the adjoint dose grows with depth (reciprocity break) before the
deep collapse. †Geant4 AE9 2/8 mm are statistically thin (100k events). ‡10 mm from the 20-depth
Geant4 sweep / Shield2Dose ≈ 0.12–0.14.

## Reading the curve
- **Proton**: shape roughly right, magnitude low shallow → converges (adjoint attenuation residual).
- **Electron**: the over-prediction-then-collapse is the single remaining electron defect — the
  forward transport is correct (`docs/ELECTRON_PHYSICS_HANDOFF.md`), only the adjoint CSD transpose
  is broken. The regression guard `electron_reciprocity_shape_ratio_is_flat`
  (`tests/adjoint_regression.rs`, `#[ignore]`) is the target to un-ignore when the transpose is fixed.

## Reproduce
```
srtc compare-library-selection --libraries jendl5 \
  --export-dir test_spectrums/350x350x53_export --data-dir data/processed/jendl-5 \
  --output <out> --mc3d-histories 400 --depths-mm 0.5,1,2,3,5,8,10,20
# Geant4: geant4/sphere_dose/reference/{ap9_proton,ae9_electron}/dose_depth.csv
```
