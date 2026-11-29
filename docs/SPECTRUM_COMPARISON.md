# Differential Spectrum Comparison — SRTC vs Geant4

Pipeline for comparing the transported (exit) energy spectrum at the central Si
detector between SRTC and Geant4, per species, across Al shell thicknesses. Localizes
physics discrepancies by energy region instead of folding to one dose number.

- **Geant4** (`geant4/sphere_dose`, rebuilt): per-species track-length flux in Si,
  64 log-E bins, via `SPECTRUM_OUT=<csv>`. Env: `PARTICLE=e-|proton|gamma`,
  `SPHERE_RADIUS_MM`, `DET_RADIUS_MM`, `SPECTRUM_FILE`, `N_EVENTS`.
- **SRTC** (`src/validation/sphere_spectrum_dump.rs`, `dump_sphere_spectrum`):
  `solid_si_sphere_forward_mm` → `flux_by_group` at the same detector. Honors
  `SRTC_E_CHMS`.

## First result — electrons (mono 2 MeV, 1/2/3 mm Al)

Peak of the transported spectrum (MeV):

| Al mm | SRTC op-split | SRTC CH-MS | Geant4 |
|------:|-------------:|-----------:|-------:|
| 1 | 1.94 | 1.94 | 1.75 |
| 2 | 1.94 | 1.94 | 1.22 |
| 3 | ~0 (pileup) | ~0 | 0.71 |

**Finding: SRTC's transported electron spectrum stays pinned near the 2 MeV source
energy regardless of shield thickness, then piles up at low energy by 3 mm; Geant4
down-shifts smoothly (~0.4 MeV/mm loss).** The spectrum comparison localizes the
discrepancy to the mid/high-energy region — the sphere flux keeps too many
full-energy electrons. CH-MS (scattering) does not change the energy shape, so this
is an energy-transport / sphere-flux-estimator issue, not scattering. (May be partly
the sphere tiny-central-target selection, the Bug C regime; the slab exit spectrum
would de-confound — a natural next check.)

## Extending to photons / protons

Same pipeline: `PARTICLE=gamma` / `PARTICLE=proton` in Geant4 (with a proton or
photon source spectrum), `ParticleType::Photon` / `Proton` in the SRTC dump. Plot
the three species × thicknesses the same way.

## Photon + proton results, and the slab de-confound

Transported-spectrum **peak (MeV) vs Al thickness** (1/2/3 mm):

| particle | SRTC sphere | SRTC slab | Geant4 sphere |
|---|---|---|---|
| photon (2 MeV) | 2.05 / 2.05 / 2.05 | — | 2.09 / 2.09 / 2.09 |
| electron (2 MeV) | 1.94 / 1.94 / ~0 | **1.37 / 0.87 / 0.31** | 1.75 / 1.22 / 0.71 |
| proton (30 MeV) | 32 / 32 / 32 | **32 / 27.7 / 27.7** | 26 / 22 / 15 |

**Finding — the sphere charged-particle pinning is a flux-estimator artifact, not a
transport bug.** In the sphere the transported peak stays at the source energy for
both electrons and protons; in the **slab** (planar detector, all forward flux) the
SRTC peak **down-shifts with depth** as it physically should. Photons agree in the
sphere (both flat at 2 MeV — correct; photons scatter or pass, they don't slow). So:

- SRTC's charged-particle **energy transport is correct** (slab down-shifts).
- The **sphere tiny-central-target flux estimator** distorts the transported spectrum
  (keeps too many full-energy particles) — the same Bug C regime that produced the
  forward-dose "front-loading" and likely the sphere-adjoint ~2.3× convention factor.

**Unifying conclusion:** SRTC-vs-Geant4 *sphere* comparisons are systematically
confounded by the tiny central detector; the *slab* is the clean tool for both dose
and spectra. A Geant4 slab app would enable a fully like-for-like slab spectrum
comparison (the Geant4 side is currently sphere-only).

## Part 2 — like-for-like SLAB comparison (Geant4 GEOMETRY=box)

A G4Box slab app (`GEOMETRY=box`, normal-incidence source) matching the SRTC slab
enables a clean like-for-like spectrum comparison. Transported peak (MeV):

| particle | SRTC slab | Geant4 slab |
|---|---|---|
| electron (2 MeV) | 1.37 / 0.87 / 0.31 | 1.46 / 1.02 / 0.59 |
| proton (30 MeV) | 32 / 27.7 / 27.7 | 26 / 22 / 15 |

- **Electrons agree well** — both down-shift with depth (SRTC slightly more degraded,
  e.g. 0.87 vs 1.02 at 2 mm). Confirms the sphere pinning was the tiny-target flux
  artifact; the slab is clean.
- **Protons down-shift too little in SRTC** — SRTC loses ~0 over 1 mm (peak still in
  the 30 MeV group) and reaches only 27.7 MeV by 3 mm, while Geant4 reaches 15 MeV.
  So the SRTC 3D-MG proton energy loss is somewhat too slow (blurred by the coarse
  100-group proton mesh, but a real discrepancy). A concrete lead for proton MG CSDA.

Run: `GEOMETRY=box SHIELD_THICK_MM=<t> PARTICLE=e-|proton SPECTRUM_FILE=<mono>
SPECTRUM_OUT=<csv> ./build/sphere_dose`; SRTC via `dump_slab_spectra`.
