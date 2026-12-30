# Geant4 forward dose-depth + depth-resolved spectrum references

Ground-truth **Geant4 11.4** forward references for SRTC electron/proton validation, in the
**Spherical4Pi** geometry (Al sphere, central Si detector). Note which sphere: every directory
except `shell_ap9/` and `shell_ae9/` embeds the Si ball inside the R sphere (detector behind
R − r_det); the `shell_*` ones put R of shield outside the ball (detector behind exactly R),
which is what SRTC's 1D `Spherical4Pi`, the 3D point adjoint and Shield2Dose's
"Spherical4pi" centre-of-sphere dose mean. Use the shell rows for those, the solid rows for
anything that models the embedded ball (surface coupling, `SRTC_PROBE_MATCH_G4_GEOM`).
Each case gives **dose vs shield depth** *and* the **degraded particle energy spectrum at each
depth** — so both dose-depth *and* spectral shape can be compared against SRTC.

Physics: `FTFP_BERT_EMZ` (Geant4 option-4 EM, full nuclear), isotropic boundary source, generated
by `../scripts/run_sweep.py --spectrum-out-dir`. Geant4 is the reference.

## Cases

| dir | particle | incident spectrum | depths (mm Al) | note |
|---|---|---|---|---|
| `ae9_electron/` | e⁻ | AE9 (IRENE, operational) | 0.5,1,2,3,5,8 | matches SRTC AE9 harness; deep points low-stats |
| `mono_e5/`      | e⁻ | 5 MeV line | 0.5,1,2,3,5,8,10 | **clean electron depth-dose/spectrum** (range ~10 mm) |
| `mono_e1/`, `mono_e2/` | e⁻ | 1 MeV, 2 MeV lines | 0.3,0.6,1,1.4,1.8 · 0.5,1,2,3,4 | **electron transport at the energies that carry AE9 dose**, out to 0.88 of the CSDA range; 3M events/depth (2026-11-24). `geant4_rad_day` is per the line in each dir's `source_spectrum.txt` — width 2e-5 and 4e-5 MeV against `mono_e5`'s 1e-4, so divide by the width before comparing absolutes across energies. SRTC 3D within 8% except 1 MeV at 1.8 mm (docs/ELECTRON_ADJOINT_CHMS_LOG.md, M9) |
| `mono_e1_ss/`, `mono_e2_ss/` | e⁻ | the same lines | the same depths | **every elastic scatter followed** (`FTFP_BERT__SS`: partial-wave cross sections, no condensed multiple scattering), 3M events/depth, `sem_rad_day` per row, `run_sweep_parallel.py --physlist FTFP_BERT__SS --events-depth-cap 1 --chunk-events 30000 --seed 9300` / `9400` (2026-12-29). The dose is 0.94–1.00 (1 MeV) and 0.89–0.97 (2 MeV) of the `FTFP_BERT_EMZ` rows above, so those are not the better reference for scattering (issue #142). Gated by `tests/reference_mono_spectra.rs`, beside the EMZ rows |
| `ap9_proton/`   | p  | AP9 (IRENE, operational) | 1,2,5,10,20 | matches SRTC AP9 harness (G4/S2D 0.93–1.01; pre-2026-07-31 low-stats refs read 0.86–1.26 — the old 2 mm point was +25%, a thin-detector stopping-proton outlier at 150k events) |
| `shell_ap9/`    | p  | AP9 (IRENE, operational) | Fe 0.3–10, W 0.5–10, Cu 0.3–5, Al 1–20, PE 3–50 | **shell convention** (`GEOMETRY=shell`): R of shield outside the Si ball, so the detector sits behind exactly R — what a 1D / point-detector calculation means. Every other sphere case here embeds the ball inside the R sphere (detector behind R − r_det, +7% on a proton curve at ≥ 1 mm, +15–30% at 0.3–0.5 mm). 4e7 events per depth, `sem_rad_day` per row (2026-11-28). `shell_ap9/ap9_proton_deep.csv`: Al 37–300 mm, 4e7–5e8 events, the shell counterpart of `ap9_proton_deep/`. `shell_ap9/ap9_proton_pe_deep.csv`: polyethylene 200 and 500 mm, 1.6–4e8 events (2026-12-25) |
| `shell_ae9/`    | e⁻ | AE9 (IRENE, operational) | Al 0.5–8, Fe 0.5–10, Cu 0.3–5, W 0.5–10, PE 3–50 | **shell convention**, the AE9 counterpart of `shell_ap9/` (ball radius max(0.1 mm, R/10), as the solid electron rows). Same spectrum and physics list as the solid rows, serial 1e6-event chunks with per-chunk seeds and standard error in each file's header (2026-11-28). For AE9 electrons the embedded ball matters far more than for protons: the shell dose is 0.47 (Cu 0.3 mm) to 0.86 of the solid row. Deep rows past the primary range (Fe ≥ 2, W ≥ 1, Cu ≥ 2 mm) are a handful of bremsstrahlung hits — read `nonzero_chunks` |
| `deep_damage.csv` | p, e⁻ | AP9, AE9 | Al 1–200, Fe 50, PE 200 | **displacement damage** (and dose) in 100 µm of Si in a cavity, protons, electrons and shield-made neutrons apart; `scripts/run_deep_damage.py` (2026-12-25) |
| `hard_protons.csv` | p | GCR-like, 10–1600 MeV | 50 g/cm² of Al, Fe | the same scoring under a HARD spectrum, where secondaries carry a third of the dose (2026-12-25) |
| `mono_p30/`     | p  | 30 MeV line | 1,2,3,4,5 | **clean proton Bragg peak** (dose peaks ~4 mm, degraded spectrum 6–11 MeV) |
| `mono_g1/`, `mono_g0p1/` | γ | 1 MeV, 0.1 MeV lines | 2,10,30 | **photon transport alone** (no brems production in it); 2M events, `run_sweep_parallel.py --particle gamma --events-depth-cap 1 --seed 7000`. SRTC 3D matches the total photon flux within 2% (docs/ELECTRON_ADJOINT_CHMS_LOG.md, M5) |
| `thin_p100_al/`, `thin_p400_al/`, `thin_p100_fe/`, `thin_p100_w/`, `thin_n100_al/`, `thin_n100_fe/`, `thin_n100_w/` | p, n | 100 / 400 MeV lines | Al 4, Fe 1.3, W 0.5 (~1 g/cm²) | **thin-target secondary species** (`GEOMETRY=box`, 0.2 mm Si behind, 200 mm wide): per-species Si track length per source (e⁻, γ, p, n, d, t, ³He, α and recoils) and Si edep in `species_totals.csv` with the chunk-to-chunk standard error, chunk-mean spectra in `spectrum.csv`; 10 × 10⁶ events, seeds 1–10, `scripts/run_thin_species.py` (command in each header). Gated by `tests/species_production.rs` (2026-12-03) |
| `cavity_ae9/`   | e⁻ | AE9 (IRENE, operational) | Al 0.5–3, PE 3/5, Fe 0.5/1, Cu 0.5, W 0.2/0.3 | **hollow shield**: the centre of an evacuated cavity of radius 0.3–29 mm inside the wall (`GEOMETRY=cavity`), track-length deposit in a low-density Si ball, sem per row (2026-12-22). Gated by `tests/deterministic_raytrace.rs` |
| `thin_detector_ae9.csv` | e⁻ | AE9 (IRENE, operational) | Al 2/8, PE 20, Fe 1/5, W 2/5 | **thin detector, deep shield**: dose in 100 µm of Si (mean chord 0.0233 g/cm²) in a 10 mm cavity, sem per row (2026-12-25, `scripts/run_thin_detector_reference.py`). Gated by `tests/adjoint_electron_deep_dose.rs` |
| `thin_al_dose/` | p, e⁻ | AP9, AE9, and lines: e⁻ 10 / 30 / 100 keV, p 0.3 / 1 / 3 MeV | Al 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000 µm | **ionising dose under micrometres of shielding** (`GEOMETRY=shell`, Si ball of radius max(r_min, shell/10), r_min 7.5 µm for protons and 25 µm for electrons; meets `shell_ap9/` and `shell_ae9/` at 1 mm). One file, `thin_al_dose.csv`: trapped spectra in rad/day, lines in rad per unit fluence, chunk-to-chunk standard error, 16 chunks. Production cut 1 µm (`PROD_CUT_UM=1`); the default 700 µm moves the spectra by under 1% and the electron lines by 2–4%. A line stops within a few rows: the rows past its range hold only bremsstrahlung (read `nonzero_chunks`). `scripts/run_thin_dose.py` (commands in the header). Trapped rows gated by `tests/dose_depth_thin_shield.rs` (2026-12-08) |
| `thin_al_dose/` (plasma) | p, e⁻ | worst-case GEO bi-Maxwellian plasma, ECSS-E-ST-10-04C Table 8-1, from 1 keV (`spectra/plasma_geo_*.txt`, written by `scripts/make_plasma_spectra.py`) | Al 1, 2, 5, 10, 20, 50, 100, 200 µm (e⁻); 0.1, 0.2, 0.5, 1, 2 µm (p) | **the environment that carries the dose under 1–100 µm**: same geometry and settings as the row above, file `thin_al_plasma.csv`, rad/day. Electrons at 500 / 1000 µm and protons at 5 µm are left out (the analog run does not resolve them). Gate: `tests/dose_depth_thin_shield.rs` |
| `thin_al_dose/` (finite slab) | p, e⁻ | the plasma above, AP9, AE9 | Al 1 – 1000 µm (0.1 – 5 µm for plasma protons) | **a flat sheet, not a shell**: aluminium over 10 µm of silicon, vacuum behind, laterally infinite, isotropic field on the aluminium side only (`GEOMETRY=box SOURCE_ANGULAR=cosine`; `scripts/run_thin_slab_dose.py`). File `thin_al_slab.csv`, rad/day with Φ the 4π fluence. Plasma electrons at 500 / 1000 µm (±28% / ±61%) and plasma protons at 5 µm (no deposit) are in the file and not gated. Gate: `raytrace_matches_geant4_behind_a_flat_thin_sheet` |

## Files per case

- **`dose_depth.csv`** — `particle, shield_mm, geant4_rad_day, edep_MeV, n_events, det_mm,
  shield2dose_rad_day, ratio_g4_over_s2d`. For IRENE cases `geant4_rad_day` is absolute
  (normalised by the incident differential-fluence integral); for **mono** cases the absolute
  scale follows the one-line spectrum file — **use the depth *shape***, not the absolute value.
- **`spectrum_<mm>mm.csv`** — the degraded flux at that depth: `species, e_lo_MeV, e_hi_MeV,
  e_mid_MeV, tracklen_mm_per_src`. `tracklen_mm_per_src` is the **track-length flux** (Σ step
  length in the Si detector, per source particle) in each of 64 log-E bins (1 keV–100 MeV), the
  same estimator as SRTC's `flux_by_group`. All secondary species are recorded (e⁻, γ, proton,
  neutron, recoils) so brem/secondary cascades can be compared too.

## Using them

- **Dose-depth**: compare SRTC forward or (reciprocal) adjoint dose vs `geant4_rad_day` (IRENE)
  or the normalised depth shape (mono).
- **Spectral comparison at depth**: overlay the SRTC per-depth degraded spectrum against
  `spectrum_<mm>mm.csv` for the matching species — e.g. `mono_p30/spectrum_4mm.csv` is the
  Bragg-region proton spectrum (6–11 MeV); `mono_e5/spectrum_*mm.csv` is the electron slowing-down
  spectrum used to calibrate the forward over-diffusion / MS-shape fix
  (`docs/ELECTRON_BACKSCATTER_DIAG.md`).

## Regenerate

```bash
cd geant4/sphere_dose
# Set G4_INSTALL to your own Geant4 install prefix, e.g.
# export G4_INSTALL="$HOME/geant4/geant4-v11.4.0-install"
source "$G4_INSTALL"/bin/geant4.sh
python3 scripts/run_sweep.py --particle e- --spectrum spectra/mono_e5.txt \
  --thicknesses 0.5,1,2,3,5,8,10 --events 100000 --events-depth-cap 4 \
  --out reference/mono_e5/dose_depth.csv --spectrum-out-dir reference/mono_e5
```

Caveats: AE9 electron dose at 2 mm / 8 mm is statistically thin (few primaries penetrate at
100k events) — prefer `mono_e5` for clean electron physics. Forward `FTFP_BERT_EMZ` differs from
the adjoint app's standard-EM list; that is expected (see `docs/GEANT4_PHYSICS_AND_SELFCONSISTENCY.md`).
