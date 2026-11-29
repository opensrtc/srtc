# OLTARIS BON2020 heavy-ion transport reference

Reference flux spectra from OLTARIS 5.01 (`Job Name: 1gcm_Al_HI`) for 1D aluminum
shielding transport of a GCR-style heavy-ion boundary source.

## Files

| File | Shield depth [g/cm²] | Role |
|------|---------------------:|------|
| `hi_flux_boundary.dat` | 0 (incident) | Primary source for SRTC transport |
| `hi_Flux_0p1gcm2.dat` | 0.1 | Transmitted flux reference |
| `hi_Flux_0p4gcm2.dat` | 0.4 | Transmitted flux reference |
| `hi_Flux_1_gcm2.dat` | 1.0 | Transmitted flux reference |
| `hi_Flux_2_gcm2.dat` | 2.0 | Transmitted flux reference |
| `hi_Flux_5_gcm2.dat` | 5.0 | Transmitted flux reference |
| `hi_Flux_10_gcm2.dat` | 10.0 | Transmitted flux reference |
| `hi_Flux_20_gcm2.dat` | 20.0 | Transmitted flux reference |

Each file is the OLTARIS 3D flux format: Energy (EU*) × Isotope, differential
`#/(EU*·day·cm²)`. For ions, EU* is MeV/amu; for photons and leptons it is MeV.

Original download location: `OLTARIS_BON2020_Transport/OLTARIS_Spectrums/` at repo root.

## Comparison command

```bash
cargo run --release -- compare-oltaris-hi --histories 5000 --seed 1
```

Writes `tests/comparisons/oltaris/hi/oltaris_hi_flux_comparison.csv` and `.md`.

SRTC runs 1D straight-ahead forward MC through aluminum with the boundary flux as
a multi-species primary source, then compares transmitted species integrals to the
OLTARIS depth spectra.

Unsupported OLTARIS secondaries (muons, pions, positrons) are skipped.
