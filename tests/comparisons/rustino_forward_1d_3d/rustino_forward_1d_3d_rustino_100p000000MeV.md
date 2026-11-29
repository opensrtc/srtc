# Rustino 1D vs 3D forward comparison

| Parameter | Value |
|-----------|-------|
| Primary | `rustino` (zero σ, no stopping) |
| Energy | 100.0000 MeV |
| 1D geometry | `Spherical4Pi` (hadron transmission = 1) |
| 3D geometry | Solid Si sphere (r = 0.133650 cm, V = 2.330000e-5 cm³) + Al shell + isotropic exterior source |
| Metrics | 1D: spectrum sum (source-corrected ≈ transmission); 3D: track-length/chord ≈ hit fraction; dose ~0 |
| PHITS void | PHITS inner void (`mat=0`, no density field); `s-type=9` + `dir=iso` at Al outer radius; totfact=0.115 |
| PHITS assumptions | Mono `e0` on isotropic shell; dummy `m1` in `[Material]` (cells use inner void); track tally `[T-Track]` unit=2 integrated over Si volume |
| PHITS icntl=8 | Geometry diagnostic decks in `phits_decks/geo_check_*` (no transport tallies) |
| PHITS launcher | `$SRTC_PHITS_BIN` (a PHITS 3.33 install; recorded run used a local path) |
| PHITS transport | ran |

| Al mm | Al g/cm² | 1D trans (corr) | 3D trans est | 3D/1D − 1 [%] | Spec L1 [%] | 3D track/hist | PHITS track/hist | PHITS/3D [%] |
|------:|---------:|----------------:|-------------:|----------------:|------------:|--------------:|-----------------:|-------------:|
| 0.1 | 0.0270 | 1.0005e0 | 4.0124e-4 | -100.0 | n/a | 1.0725e-4 | 1.2323e-2 | +11389.9 |
| 1.0 | 0.2700 | 1.0005e0 | 1.5293e-4 | -100.0 | n/a | 4.0877e-5 | 2.2242e-3 | +5341.2 |
| 10.0 | 2.7000 | 1.0005e0 | 7.3075e-6 | -100.0 | n/a | 1.9533e-6 | 2.3044e-4 | +11697.5 |
