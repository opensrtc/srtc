# Phase 0 — proton range/Bragg baseline: SRTC vs Geant4

Baseline of the current 3D-MG proton transport error before implementing continuous
dE/dx (`docs/CONTINUOUS_DEDX_SCOPE.md`). Method per the validation philosophy: **single
history first** (trace one proton; if the track characteristics differ, Geant4 is
correct), then small-history dose/spectra. Geant4 11.4 (`FTFP_BERT_EMZ`) is the reference.

Reproduce:
```
# SRTC single-track + transmitted spectrum
SRTC_OUT=tests/comparisons/proton_range_phase0 SRTC_E_MEV=30,60 \
  cargo test --release --features geometry_3d --lib proton_range_phase0 -- --ignored --nocapture
# Geant4 single-track (per energy): GEOMETRY=box, N_EVENTS=1, TRACK_DUMP=<csv>
```
(`src/validation/proton_range_track.rs`; `geant4/sphere_dose` `TRACK_DUMP`.)

## Single-history result (one mono-energetic proton, normal incidence, Al slab)

| E₀ | code | max projected-z | path length | proj/path |
|---|---|---|---|---|
| 30 MeV | **Geant4 (truth)** | 4.30 mm | 4.30 mm | **1.00** |
| 30 MeV | SRTC | 1.13 mm | 3.69 mm | **0.31** |
| 60 MeV | **Geant4 (truth)** | 14.72 mm | 14.74 mm | **1.00** |
| 60 MeV | SRTC | 3.53 mm | 6.96 mm | **0.51** |

(PSTAR CSDA range: 4.86 / 17.28 mm; Geant4 path ≈ PSTAR.)

## Two distinct errors — and the dominant one is *not* energy loss

The SRTC track (30 MeV) enters at z≈1.1 mm then **scatters backward** — z oscillates
1.13→0.86→0.83 mm while energy bleeds off in discrete group-width `Collision` steps. So:

1. **Angular scattering is far too strong (dominant).** Geant4 protons are nearly
   straight (proj/path ≈ 1.00); SRTC protons diffuse (proj/path ≈ 0.31–0.51). This
   collapses the **projected** range to ~0.25× Geant4 — the proton wanders sideways
   instead of penetrating. The multigroup proton elastic scatter is ~isotropic with no
   forward-peaking / transport correction (the analog of the electron problem that CH-MS
   fixed). **This is the primary driver of the proton dose deficit and the "100% escape"
   gap**, and continuous dE/dx does *not* address it.
2. **Energy loss per path is too high (secondary, worsens with energy).** SRTC path
   length is 0.86× Geant4 at 30 MeV but only 0.47× at 60 MeV — the discrete
   transfer-matrix group-jump CSDA over-removes energy, more so where groups are coarse.
   **This is what `docs/CONTINUOUS_DEDX_SCOPE.md` fixes.**

## Small-history transmitted spectrum (SRTC, 2000 histories)

At thicknesses below the range, SRTC's **mean exit energy** is roughly physical (30 MeV:
~2.5 MeV/mm), but the **stopped fraction is far too high** (18% already at 1.2 mm, where
PSTAR range is 4.86 mm) — a direct consequence of the diffusion in (1): wandering protons
fail to reach the back face and are miscounted as stopped. The Geant4 transmitted-spectrum
comparison per thickness is the next sub-step to overlay the spectral shapes.

## Implication for the plan

Continuous dE/dx (issue #2) is necessary but **not sufficient** for proton dose. Phase 0
promotes a companion fix:

> **Issue #2b — proton angular scattering / forward-peaking.** Give the multigroup proton
> elastic a transport correction (forward-peaked μ̄, or a proton CH-MS analogous to the
> electron path in `src/mc3d/track.rs`) so proj/path → 1.0 vs Geant4.

Recommended sequencing: **fix the angular scattering first** (it dominates the projected
range and dose), then continuous dE/dx to tighten the path-length energy loss, validating
each with this single-track diagnostic (proj/path and range vs Geant4) before moving to
the small-history dose/spectrum overlays and the SRTC↔Geant4 dose harness.
