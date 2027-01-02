# Geant4 solid-sphere dose reference

Ground-truth Geant4 (11.4) reference for the SRTC 1D forward MC and Shield2Dose:
**dose at the centre of a solid Al sphere under an isotropic proton/electron field**,
as a function of sphere radius (= Al shield depth). Matches the SRTC `Spherical4Pi`
and Shield2Dose "solid sphere" geometry.

**Time unit of the AP9/AE9 doses.** `geant4/sphere_dose/spectra/ap9_proton.txt` and
`ae9_electron.txt` hold the fluence of a 31.5-day IRENE run (the last row of
`test_spectrums/350x350x53_export`). Until 2026-12-30 their header said per day, so the
reference tables made from them, columns such as `geant4_rad_day` and older notes in
`docs/` call their doses rad/day. They are 31.5-day totals: divide by 31.5 for a
daily dose. Both sides of every comparison use the same files, so no ratio changes. The
OLTARIS spectra really are per day.

## Physics setup

- **Geometry**: Al sphere of radius `R` with a small central Si detector sphere.
  The detector radius scales with `R` (default `R/10`, min 0.1 mm) so the point
  detector keeps usable statistics for penetrating particles.
  **This does bias the result** (corrected 2026-11-28; the claim here used to be
  that it did not): in the default `GEOMETRY=sphere` the ball is embedded inside
  the R sphere, so its surface sits behind R − R/10 — 0.9 R from 1 mm up and only
  0.2 mm of a "0.3 mm" shield under the 0.1 mm floor. On the AP9 proton curve that
  reads +7% at every depth ≥ 1 mm and +15–30% at 0.3–0.5 mm against a detector
  behind exactly R; electron curves are steeper still. `GEOMETRY=shell` puts R of
  shield outside the ball instead, which is what a 1D / point-detector calculation
  means by "R mm"; `reference/shell_ap9/` and `reference/shell_ae9/` are generated
  that way (for AE9 electrons the shell dose is 0.47–0.86 of the solid row at
  0.3–5 mm, so the convention dominates every shallow electron comparison).
- **Isotropic field**: standard boundary-source method — primaries launched from a
  source sphere of radius `R_s = R + gap` with a **cosine-law inward** angular
  distribution give a uniform isotropic interior fluence `Phi = N/(pi R_s^2)`.
- **Spectrum**: primary energies sampled from the tabulated differential fluence
  (`spectra/*.txt`, columns `energy_MeV  flux`), extracted from the same IRENE
  AP9/AE9 export SRTC/Shield2Dose use.
- **Normalization** (in `scripts/run_sweep.py`):
  `dose_rad_day = (edep_MeV/mass_g) * (Phi_total * pi R_s^2 / N) * 1.602176634e-8`,
  where `Phi_total` is the incident differential-fluence integral [1/cm²/day].
- **Physics list**: `FTFP_BERT_EMZ` by default (env `PHYSLIST`).

## Slab mode, source sampling and spectrum tally

Further environment variables (all optional; defaults reproduce the committed
references):

| Variable | Default | Meaning |
|---|---|---|
| `GEOMETRY` | `sphere` | `sphere`: solid shield of radius `SPHERE_RADIUS_MM` with the Si ball **embedded** at its centre, so the detector surface sits behind only R − `DET_RADIUS_MM`. `shell`: R of shield **outside** the Si ball (shield from `DET_RADIUS_MM` to `DET_RADIUS_MM` + R) — the question a 1D solid-sphere / point-detector code asks (SRTC `Spherical4Pi`, the 3D point adjoint, OLTARIS, Shield2Dose). `box`: normal-incidence pencil on a slab (`SHIELD_THICK_MM`, `SLAB_LATERAL_MM`, default 200) with a Si plane of `DET_THICK_MM` behind it — the OLTARIS / SRTC straight-ahead convention |
| `SHIELD_MATERIAL` | `G4_Al` | Any Geant4 NIST material |
| `PROD_CUT_UM` | unset (Geant4's 700 µm) | Secondary production cut [µm]. At the default, delta electrons and bremsstrahlung photons with a range under 0.7 mm are not made and their energy is deposited on the spot. `reference/thin_al_dose/` uses 1 µm: against the default it moves the trapped-spectrum doses in a 7.5–25 µm ball by under 1%, and 10–100 keV electron lines by 2–4% |
| `SOURCE_ANGULAR` | normal | `cosine` (`box` only): cosine-law incidence on the slab front face — an isotropic field on one side, the finite-slab geometry (`scripts/run_thin_slab_dose.py`) |
| `SOURCE_SAMPLING` | analog | `loguniform`: draw E log-uniformly over the spectrum table and weight each primary by φ(E)·E·ln(E_max/E_min)/Φ. Unbiased, launches the **full** spectrum at every depth, and gives the high-energy tail that dominates deep dose as many histories as the soft bulk. Slab (`box`) mode only |
| `SPEC_EMAX_MEV`, `SPEC_NBINS` | 100, 64 | Range and resolution of the per-species track-length spectrum in the detector (`SPECTRUM_OUT`), from 1 keV. Anything at or above `SPEC_EMAX_MEV` lands in the last bin, so a trapped-proton spectrum (to ~2 GeV) needs `SPEC_EMAX_MEV=10000` |

`tests/comparisons/oltaris_3way` runs `GEOMETRY=box SOURCE_SAMPLING=loguniform
SLAB_LATERAL_MM=10000 SPEC_EMAX_MEV=10000 SPEC_NBINS=128` (see its README); the
range-truncated source it used before 2026-11-28 biased Geant4 low at depth.

## Build

```bash
cd geant4/sphere_dose
# Set G4_INSTALL to your own Geant4 install prefix, e.g.
# export G4_INSTALL="$HOME/geant4/geant4-v11.4.0-install"
cmake -S . -B build -DGeant4_DIR="$G4_INSTALL"/lib/cmake/Geant4
cmake --build build -j
```

## Run a sweep

```bash
# proton (AP9)
python3 scripts/run_sweep.py --particle proton --spectrum spectra/ap9_proton.txt \
  --events 1000000 \
  --shield2dose-dose ../../test_spectrums/350x350x53_export/350x350x53.AP9.output_mean_doseaccumIntv.txt \
  --out out/ap9_geant4.csv

# electron (AE9)
python3 scripts/run_sweep.py --particle e- --spectrum spectra/ae9_electron.txt \
  --events 1000000 \
  --shield2dose-dose ../../test_spectrums/350x350x53_export/350x350x53.AE9.output_mean_doseaccumIntv.txt \
  --out out/ae9_geant4.csv
```

Output CSV columns: `particle, shield_mm, geant4_rad_day, edep_MeV, n_events,
det_mm, shield2dose_rad_day, ratio_g4_over_s2d`.

## Statistics note

Penetrating fluence falls steeply with depth, so **thick shields need many
events** (the central detector catches few penetrating particles). Guidance:
`≤2 mm` ~3e5, `2–10 mm` ~1e6, `>10 mm` ~5e6+. Under-sampled points show up as
noisy `ratio_g4_over_s2d`.

## Validation (proton, AP9)

| Al (mm) | Shield2Dose | Geant4 | SRTC 1D |
|---|---|---|---|
| 0.5 | 9.17 | 9.0 | 7.90 |
| 1 | 5.23 | 5.29 | 4.56 |
| 2 | 2.88 | 3.0 | 2.65 |
| 10 | 1.09 | 1.11 | 1.04 |

Geant4 tracks Shield2Dose within a few %; SRTC is systematically ~5–13% low for
protons in this range. **Most of that is the geometry, not SRTC** (2026-11-28):
these Geant4 rows embed the detector ball inside the R sphere. With R of shield
outside the ball (`GEOMETRY=shell`, `reference/shell_ap9/ap9_proton_al.csv`) Geant4
reads 4.70 / 2.58 / 1.54 / 1.00 / 0.60 rad/day at 1 / 2 / 5 / 10 / 20 mm — 6–10%
below both the solid rows and Shield2Dose — and the SRTC 1D reads 0.93–0.98 of it.

## Parallel high-statistics sweeps

Deep electron points are bremsstrahlung-tail dominated and need huge statistics
(the tiny central detector catches very few penetrating quanta). `scripts/
run_sweep_parallel.py` splits each depth's events across independent seeds and
runs all chunks over the box's cores (exact: dose is linear in edep and 1/N):

```bash
python3 scripts/run_sweep_parallel.py --particle e- --spectrum spectra/ae9_electron.txt \
  --events 10000000 --events-depth-cap 20 --chunk-events 5000000 --jobs 80 \
  --shield2dose-dose ../../test_spectrums/350x350x53_export/350x350x53.AE9.output_mean_doseaccumIntv.txt \
  --out out/ae9_geant4_hi.csv
```

## Validation (electron, AE9) — 930M-event parallel sweep

| Al (mm) | Shield2Dose | Geant4 | ratio |
|---|---|---|---|
| 0.5 | 1140 | 1118 | 0.98 |
| 1 | 290.5 | 296.7 | 1.02 |
| 2 | 58.66 | 63.9 | 1.09 |
| 4 | 4.44 | 4.28 | 0.97 |
| 8 | 0.1995 | 0.105 | 0.53 |
| 10 | 0.1356 | 0.059 | 0.44 |
| 20 | 0.0763 | 0.049 | 0.64 |
| 50 | 0.0330 | 0.024 | 0.73 |

Shallow (≤4 mm, primary-electron dominated): Geant4 tracks Shield2Dose within
~10%. **Deep (≥8 mm, past the ~electron range → bremsstrahlung tail): Geant4 is
systematically 0.4–0.8× Shield2Dose** — a real discrepancy in the deep electron
dose (Shield2Dose over-predicts, or its brem model differs), now resolved with
high statistics rather than noise. This is the motivation for the adjoint
cross-check below.

**Those Geant4 rows are the solid (embedded-ball) convention.** Shield2Dose's
`Spherical4pi` is the dose at the centre of a solid sphere of radius R — a
detector behind exactly R, i.e. the shell convention — so its agreement with
them is not like-with-like. Against the shell rows (`reference/shell_ae9/`,
2026-11-28) Shield2Dose reads 18–49% above Geant4 at 0.5–3 mm Al, and
9–11% above it for AP9 protons at 1–20 mm (`reference/shell_ap9/`). For
AE9 electrons the embedded ball is worth far more than for protons: 0.4 mm of a
"0.5 mm" shield is a different shield.

## Adjoint (reverse Monte Carlo) cross-check — `../sphere_dose_adjoint/`

The deep points are exactly the rare-event regime the Geant4 **adjoint/reverse
MC** (`G4AdjointSimManager`) is built for: reverse-track from the detector so no
histories are wasted on showers that miss it. `../sphere_dose_adjoint/` adapts
the `ReverseMC01` extended example to the **solid Al sphere + central Si
detector** geometry. It builds and runs (EM adjoint: e⁻/γ ionisation,
bremsstrahlung, Compton, MS) and emits an energy-response matrix
(`Edep_rmatrix_vs_electron_prim_energy`). Scope: EM only (no hadronic/neutron
adjoint).

`../sphere_dose_adjoint/scripts/run_adjoint_sweep.py` runs the adjoint per depth,
folds the response matrix with the AE9 spectrum (`raw = Σ R(E)·φ(E) / m_det`),
and calibrates the single opaque adjoint normalization constant `C` on the
shallow depths against forward Geant4:

```bash
cd ../sphere_dose_adjoint
python3 scripts/run_adjoint_sweep.py --events 3000000 --jobs 17 --out out/ae9_adjoint.csv
```

**Validation (3M adjoint events/depth).** The calibration constant is
depth-independent across the shallow fit region (max/min = **1.15**), i.e. the
adjoint reproduces the forward *depth-shape* — an independent-method check:

| Al (mm) | adjoint | forward | adj/fwd | adj/S2D |
|---|---|---|---|---|
| 0.5 | 1133 | 1118 | 1.01 | 0.99 |
| 1 | 286 | 297 | 0.97 | 0.99 |
| 2 | 56.8 | 63.9 | 0.89 | 0.97 |
| 4 | 4.30 | 4.28 | 1.00 | 0.97 |
| 10 | 0.091 | 0.059 | 1.54 | 0.67 |
| 20 | 0.052 | 0.049 | 1.07 | 0.68 |
| 50 | 0.027 | 0.024 | 1.12 | 0.82 |

Shallow (≤4 mm): adjoint ≈ forward ≈ Shield2Dose within ~10%. **Deep (≥8 mm):
adjoint and forward *both* land at 0.62–0.82× Shield2Dose** — two independent
Geant4 transport methods agree, confirming the deep electron-dose discrepancy is
physical (Shield2Dose over-predicts the bremsstrahlung tail), not a forward
statistics artifact.

## SRTC electron transport vs the Geant4 baseline

`scripts/compare_electron_all.py` joins Geant4 (forward + adjoint) with SRTC's
1D forward MC (`srtc compare-shield2dose`, `srtc_electron_rad`/`srtc_photon_rad`
split) and Shield2Dose. With **Geant4 as ground truth**:

| Al (mm) | G4 | SRTC | SRTC/G4 | γ-frac (SRTC) | region |
|---|---|---|---|---|---|
| 0.5 | 1118 | 1259 | **1.13** | 0.00 | surface: SRTC **over** |
| 0.8 | 460 | 477 | 1.03 | 0.00 | |
| 1 | 297 | 261 | 0.91 | 0.00 | end-of-range: SRTC **under** |
| 2 | 63.9 | 47.3 | **0.83** | 0.00 | |
| 4 | 4.28 | 3.43 | 0.80 | 0.02 | |
| 8 | 0.15* | 0.076 | 0.50 | 0.62 | |
| 20 | 0.052* | 0.042 | 0.81 | 0.50 | deep brem: SRTC ≈ G4 |
| 50 | 0.027* | 0.029 | 1.08 | 0.39 | |

(*deep G4 = adjoint, the smoother validated baseline.)

**Error localization.** The dose here is pure primary-electron up to ~8 mm
(γ-frac ≈ 0), so this is the **electron depth-dose profile**, not brems:
SRTC **over-deposits at the entry surface (+3–13% ≤0.8 mm)** and then
**under-deposits through the electron mid/end-of-range (−15 to −30%, 1–8 mm)** —
a *front-loaded* profile. In the deep bremsstrahlung tail (≥15 mm, γ-frac ≈ 0.5)
SRTC tracks Geant4 to ~0.8–1.1×, so SRTC's photon/brem deep transport is fine.
The primary-electron range/deposition profile is the SRTC error to fix.

### Recalibration outcome + 3D adjoint

Recalibrating the `correction_strength` ramp against the Geant4 electron curve
(`src/physics/geometry/spherical_4pi.rs`: PEAK 0.012→0.006, PEAK_STRENGTH
0.58→0.52, MID 0.04→0.03, MID_STRENGTH 0.42→0.30, FULL 0.09→0.14; each env-
overridable via `SRTC_CS_*`) removes the front-loading: **SRTC 1D now tracks
Geant4 across 0.5–50 mm (0.71–1.13×)**, RMS log-ratio 1.205→~1.04.

*Superseded:* the ramp has since been refit on the shell rows (2026-11-28) and
then, with a material term, on the point rows (`reference/point_ae9/`,
2026-12-01, and again on their single-scattering replacements, 2027-01-01); its knobs are now `SRTC_CS_RISE`, `SRTC_CS_M13`, `SRTC_CS_ZPOW`
and `SRTC_CS_FULL` (`src/physics/geometry/spherical_4pi.rs`).

Three-way electron check (SRTC 1D vs Geant4 adjoint vs SRTC 3D adjoint MC,
`srtc compare-transport-modes --all-depths`): SRTC 1D ≈ Geant4, but the **SRTC 3D
MG adjoint electron dose is badly broken** — over-predicts 5–160× through ~10 mm
then collapses to ~0 beyond 15 mm (crossover ~10–15 mm). Separate open issue in
the 3D multigroup electron adjoint, not the 1D transport.

## Cavity rows — `reference/cavity_ae9/`

`scripts/run_cavity_reference.py` produces the electron dose at the centre of an
evacuated cavity inside the shield (GEOMETRY=cavity), the electronics-box case. The
detector is silicon at 10⁻³ of its density, so it can be a tenth of the cavity
across without shielding itself. Twenty rows under AE9: PE, Al, Fe, Cu and W walls
behind gaps of 0.3–29 mm, 1–10% standard error. With the wall far away the dose is
0.2–0.5 of the solid row of the same thickness.

## Point rows — `reference/point_ae9/`

The dose a point engine computes (SRTC 1D `Spherical4Pi`, the 3D point adjoint,
OLTARIS, Shield2Dose): the centre of a sphere behind exactly R of shield, AE9
electrons. `scripts/run_point_ss_reference.py` runs GEOMETRY=shell with every
elastic collision simulated (`FTFP_BERT__SS`) and scores the track-length deposit in
Si balls of 0.1, 0.05 and 0.025 mm radius. Rows: PE 3 / 5, Al 0.5 / 1 / 2 / 3, Fe 0.3 /
0.5 / 1, Cu 0.3 / 0.5 / 1, W 0.2 / 0.3 / 0.5 mm, 3–4% standard error (W 0.3: 9%, its
balls disagree; W 0.5: 7%).

The step from a ball to the point is SRTC's: each ball is multiplied by the 3D
adjoint's centre ÷ ball-mean dose, and the balls are averaged. Extrapolating the
balls alone to r = 0 gives 0.85–1.11 of that (6–9% errors), except W 0.2 and 0.5 mm
(0.84, 0.73), where the dose is too steep for a straight line.

*Replaced 2027-01-01.* The earlier rows used `FTFP_BERT_EMZ`. Its
condensed-history scattering reads high in a ball much smaller than the wall: 3 MeV
electrons cannot stop in 1 mm of Al, so the primary fluence inside must equal the
field outside, and EMZ gives 1.20 / 1.43 / 1.85 of it at 0.1 / 0.05 / 0.025 mm where
single scattering gives 1.00. Those rows were 1.03–1.32 of these. The same may hold
for the other EMZ rows with small detectors (`shell_ae9`, `cavity_ae9`); they have not
been rerun.

`RANGE_ROULETTE` and the energy bands only move computing time to where it counts.
A band's variance is pooled over the balls of its wall and never taken below one
unseen hit: a band without hits otherwise looks exactly known and is starved.
`--layered` runs shields of several materials (`SHIELD_LAYERS`).

```bash
python3 scripts/run_point_ss_reference.py --app build/sphere_dose --out ~/ss --hours 5
python3 scripts/run_point_ss_reference.py --layered --app build/sphere_dose --out ~/ssl --hours 1
```

`reference/layered_ae9/` holds eight shields of two or three materials and, as a check, 1 mm of
aluminium cut in two (276 ± 17 against 271 uncut). Each is one 0.1 mm ball at 6%.
