# Mono-energetic 1D vs 3D forward comparison

| Parameter | Value |
|-----------|-------|
| Primary | `proton` |
| Energy | 100.0000 MeV |
| Spectrum note | Primary energy exceeds hadron mesh E_max (19.64 MeV); L1 compares degraded hadron-block deposits only |
| 1D geometry | `Spherical4Pi` transport engine |
| 3D geometry | Solid Si sphere (r = 0.133650 cm) + Al shell + isotropic exterior source at Al outer surface |
| Si target | Slab-equivalent sphere from detector thickness 0.01 cm (1 cm² face) |

## Dose comparison (interactive physics)

| Al mm | Al g/cm² | 1D dose rad/day | 3D dose rad/day | 3D/1D − 1 [%] | Spectrum L1 [%] |
|------:|---------:|----------------:|----------------:|----------------:|------------------:|
| 0.1 | 0.0270 | 7.6939e-9 | 5.8323e-7 | +7480.4 | n/a |
| 1.0 | 0.2700 | 7.7385e-9 | 2.2726e-7 | +2836.7 | n/a |

## Void isotropic source check (Rustino 3D vs PHITS)

| PHITS void | PHITS inner void (`mat=0`); `s-type=9` + `dir=iso`; totfact=0.115 |
| PHITS transport | skipped (`--skip-phits` or missing launcher) |
| SRTC analogue | Rustino 3D `SphericalExteriorSource` track length in Si sphere (geometry/source only) |

| Al mm | Rustino 3D track/hist | PHITS track/hist | PHITS/Rustino3D − 1 [%] |
|------:|----------------------:|-----------------:|------------------------:|
| 0.1 | NaN | n/a | n/a |
| 1.0 | NaN | n/a | n/a |
