# Plasma spectra (eV–100s keV) on thin shielding: readiness and limits

*2026-07-17. Follow-on to docs/THIN_CELL_DDD_COMPARISON.md; changes landed with
the `feat/plasma-spectrum-readiness` PR.*

Plasma populations (solar wind, magnetospheric/GEO plasma: Maxwellian/kappa
distributions with kT ~ eV–tens of keV) sit at or below the floors a
trapped-radiation transport code normally assumes. This audit found and fixed
four of them; the remaining limits are stated at the end.

## Fixed

1. **Phantom spectral tails (multigroup source).** The group-source
   interpolation clamped to the endpoint values outside a spectrum's tabulated
   range: a plasma Maxwellian ending at ~200 keV grew a flat, dose-dominating
   phantom tail up to 2 GeV, and AP9/AE9 files grew a constant plateau below
   their 0.1 MeV cutoffs. Now **zero outside the tabulated support** — a
   measured spectrum defines its own range. (Same bug family as the flat
   "mono" probe spectra found during the proton thin-shield campaign.)
2. **Real low-energy stopping data.** The committed proton stopping tables
   were flat-clamped below 0.3 MeV (missing the ~550 MeV·cm²/g Bragg peak at
   ~55 keV in Si entirely), and the electron tables had 4 points that ran
   ~30% above NIST at 1 MeV (a known queued item). **Replaced with real NIST
   PSTAR/ESTAR data (1 keV–2 GeV protons, 10 keV–100 MeV electrons) for
   Al/Si/Fe/W**; all derived data (pointwise + multigroup) rebuilt. Fallout
   handled: the 1D deep-electron tail now overshoots Shield2Dose at 2–4 mm
   (the old inflated stopping acted as an implicit detour correction; the 3D
   adjoint with real angular transport sits at 0.97 of Geant4 with the same
   tables) — re-banded with a model-item note.
3. **Transport floors.** `dose-depth-curve` hardcoded `EMIN_MEV=0.1`,
   silently cutting everything below 100 keV — a 30 keV Maxwellian proton
   plasma lost **two-thirds of its surface dose** (0.31 → 0.10 rad/day at
   0.1 µm in the smoke test). Now 1 keV (the new table floor). The 1D engine
   additionally **warns with the lost-fluence percentage** whenever a source
   spectrum extends below `min_energy_mev`, and the multigroup source warns
   when spectrum fluence falls outside the transportable group range.
4. **keV-proton NIEL (the plasma damage regime).** Below ~100 keV the
   Wentzel–Molière screening treatment over-predicts NIEL 1.5–1.7×. The
   low-energy branch is now **ZBL universal nuclear stopping × the LSS
   damage efficiency ξ(ε)** (material-universal in reduced energy, calibrated
   to the Jun et al. 2003 Si anchors), log-blended into the screened
   relativistic form above 0.5 MeV. Validated: 0.86/0.91/0.93 of the Jun
   anchors at 1/10/100 keV; ZBL S_n itself matches the PSTAR nuclear-stopping
   column to 5–14%.

## A plasma environment and its reference (2026-12-12)

The repository now carries one: the **worst-case geostationary bi-Maxwellian of
ECSS-E-ST-10-04C Table 8-1** (electrons 0.2 cm⁻³ at 0.4 keV + 1.2 cm⁻³ at
27.5 keV; protons 0.6 cm⁻³ at 0.2 keV + 1.3 cm⁻³ at 28 keV), tabulated from 1 keV
by `geant4/sphere_dose/scripts/make_plasma_spectra.py` as
`test_spectrums/geo_worst_case_plasma_{electron,proton}.csv`.
`examples/fwd_transport/geo_plasma_thin_al.deck` runs it.

Against Geant4 (silicon ball behind an aluminium shell,
`reference/thin_al_dose/thin_al_plasma.csv`) it is 2300 times the AE9 electron
dose at 1 µm, 180 times at 100 µm and 20 times at 200 µm. SRTC ÷ Geant4, gated in
`tests/dose_depth_thin_shield.rs`:

| | raytrace | 1D | 3D adjoint |
|---|---|---|---|
| protons 0.1 / 0.2 / 0.5 / 1 / 2 µm | 1.03 / 1.03 / 1.00 / 0.99 / 1.02 | 1.08 / – / – / 1.04 / – | 0.99–1.02 / 1.00–1.05 / 0.96–1.00 / 0.92–1.04 / 1.11–1.16 |
| electrons 1 / 2 / 5 / 10 µm | 1.11 / 1.14 / 1.21 / 1.29 | 1.19 / – / – / 1.39 | 1.11–1.24 / 1.16–1.27 / 1.19–1.34 / 1.26–1.48 |
| electrons 20 / 50 / 100 / 200 µm | 1.43 / 1.82 / 2.44 / 4.35 | – / – / 2.71 / – | 1.38–1.56 / 1.66–1.82 / 1.34–1.63 / 1.12–1.48 |

Protons agree. **Electrons read high in every engine, and the 1D engine and the
raytrace increasingly so with depth** (pinned, not fixed): what crosses 100 µm is
the far tail of a 27.5 keV Maxwellian, where a few percent of range is tens of
percent of dose.

One thing the comparison needs: under micrometres of shielding the detector's
size matters. A ball of radius r behind a shell t ≪ r is reached along slant
paths up to √(2rt), not t. The 1D engine and a single raytrace path model a point
behind t and read the protons 1.3–3.7 times high until the slant paths are folded
in, which is what `srtc raytrace` does with its rays over a real geometry.

## Flat sheets: solar cells, covers, blankets (2026-12-12)

Two questions, two gates.

**Does a very thin flat part cause geometry artefacts?** No.
`tests/thin_slab_point_detector.rs` runs `srtc raytrace` and the `srtc mc3d`
point adjoint, through the CLI as the viewer does, on a 5 cm × 5 cm × 1 µm
aluminium sheet with detector points at the centre, 0.2 µm under the top face and
1 µm from a side face. The raytrace matches the closed-form path distribution of
a box to 0.2% for plasma electrons, plasma protons, AE9 and AP9. The adjoint
agrees with the raytrace to 1–3%, and reads 11% higher for AP9 protons at all
three points alike (an engine difference, not geometry).

**Is the dose behind a flat sheet right?** Against Geant4 in the finite-slab
geometry (a sheet over 10 µm of silicon, field on the sheet side only;
`reference/thin_al_dose/thin_al_slab.csv`), raytrace ÷ Geant4 with the detector
treated as the planar layer it is:

| | 1 µm | 10 µm | 100 µm | 1 mm |
|---|---|---|---|---|
| plasma protons (0.1 / 0.5 / 2 µm) | 1.02 / 1.00 / 0.99 | | | |
| AP9 protons | 0.90 | 0.90 | 0.94 | 1.01 |
| plasma electrons | 0.95 | 1.25 | 3.29 | – |
| AE9 electrons | 0.86 | 1.16 | 1.50 | 1.71 |

Protons agree. Electrons read high with depth, more than behind a shell (AE9 at
1 mm: 1.71 flat, 1.20 shell), because the electron exit correction is fitted to a
point at the centre of a sphere. Pinned, not fixed.

**Say when the detector is flat.** By default a point detector's `detector
thickness` is one chord in every direction. That suits a compact detector. For a
FLAT one (a solar cell) it over-counts particles that stop in it: plasma protons
read 1.61 at 0.1 µm, 1.27 at 0.5 µm and 1.11 at 2 µm of Geant4. Give the raytrace
the cell's normal and each ray crosses thickness / |cos θ| of detector instead:

```text
DETECTOR MATERIAL=SI THICKNESS_CM=1.0e-3 X=0 Y=0 Z=0
RAYTRACE GEOMETRY=MCNP DETECTOR_NORMAL_Z=1
```

That is the planar detector of the table above, and it is gated through the
command line (`flat_detector_option_matches_the_geant4_finite_slab`: plasma
protons 0.98–1.03, AP9 0.90–1.02, electrons 0.86–1.10 to 5 µm). Energetic
particles that cross the detector are unaffected by the choice. The option is
the raytrace's; the 3D point adjoint still uses one chord, and the viewer does
not expose it yet. Scoring in a volume (a region detector) needs neither.

**The 1D `infinite_slab` mode** had two bugs here, fixed 2026-12-12. Every
history arriving steeper than 60° from the normal ran to `MAX_STEPS` and was
dropped (a quarter of the current), and the detector was scored at its nominal
thickness whatever the angle. Against a closed form (protons that cross: twice
the straight-ahead dose) it read 0.38 and now reads 0.99
(`slab_1d_crossing_protons_match_the_closed_form`). Against the Geant4 rows
(`slab_1d_matches_geant4_behind_a_flat_thin_sheet`): plasma protons 1.04–1.07,
AP9 0.90–1.01 from 1 µm to 1 mm (was 0.53–0.60), electrons 0.88–1.21 to 5 µm.
Deeper electrons read high, more than the raytrace's (AE9 1.23 / 1.84 / 3.2 at
10 µm / 100 µm / 1 mm): not gated.

The mode's source is the **one-sided current**: give it a quarter of an
omnidirectional fluence (`TransportGeometry::fluence_scale`). `srtc run` does not
apply that factor for you.

## How to run plasma cases

- **Use the 1D / raytrace path** (dose-depth curves at µm depths — the
  Environment tab accepts g/cm² ladders; 1e-4 mm entries work in the viewer's
  numeric fields). keV particles have sub-µm ranges: transport is
  line-of-sight surface deposition, and 3D MC adds nothing.
- Set `min_energy_mev` (TOML) / rely on the new 1 keV curve floor; watch for
  the lost-fluence warning.
- Give the spectrum explicit coverage: it is now **zero outside its table** —
  include the low-energy rise and let it end where the data ends.
- Displacement damage: plasma **electrons produce no displacement damage in
  Si** (threshold ≈ 260 keV) — only TID/charging. Plasma **protons** sit at
  the NIEL peak; use the computed curves (`srtc data build-niel`) and the
  stop-capped folds (automatic in the ddd CLI and the adjoint NIEL response).

## Remaining limits (out of scope for transport)

- **Sub-keV populations** (plasma thermal core): sputtering, surface
  chemistry, and *surface* charging physics — not particle transport. The
  warnings report exactly how much of the spectrum is in that regime; a
  spacecraft-charging tool (NASCAP-class) is the right instrument there.
  This exclusion is about **surface** charging only. *Internal*
  (deep-dielectric) charging is driven by MeV electrons that penetrate
  shielding — squarely inside this transport's validated range — and SRTC
  reports its driver, the incident electron current density in pA/cm²; see
  [`INTERNAL_CHARGING.md`](INTERNAL_CHARGING.md).
- **3D multigroup** floors remain at ~1 keV (groups) and 100 keV proton
  tracking — by design; use the 1D path for plasma.
- keV **electron** dose below ~10 keV uses ESTAR's lowest tabulated points;
  CSDA at those energies is approximate (real transport is diffusive over nm).
