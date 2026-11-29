# Stratified AP9 forward rerun

Validation order: rustino gate → PHITS void (mat=0) → SRTC/PHITS forward.

Rustino gate (cargo test rustino_gate): **pass**

SRTC mc3d uses proportional multigroup sampling from the full IRENE histogram; PHITS decks use stratified multi-`<source>` bands (≤2 decades, ~96%/4% for AP9).

| depth mm | rustino gate | PHITS void track/cm/src | rustino 3D track/hist | SRTC fwd dose rad/day | PHITS fwd dose rad/day | PHITS/SRTC |
|---------:|:------------:|------------------------:|----------------------:|----------------------:|-----------------------:|-----------:|
| 0.1 | pass | 1.5921e+02 | 1.0827e-04 | 9.3300e+02 | 4.3226e+01 | 4.6330e-02 |
| 1 | pass | 9.5016e+00 | 4.1104e-05 | 4.1472e+01 | 4.3720e-01 | 1.0542e-02 |
| 10 | pass | 1.2325e-01 | 1.8766e-06 | 0 | 0 | n/a |
| 50 | pass | 0 | n/a | 2.0383e-01 | 0 | 0 |
| 100 | pass | 0 | n/a | 0 | 0 | n/a |
