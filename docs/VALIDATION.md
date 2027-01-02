# Validation status

**What SRTC has been shown to reproduce, against which reference code, to what
tolerance — and what it gets wrong.** This file is the authoritative statement.
Anywhere else these figures appear — a website, a release note, a slide — is a
copy, and this is the original.

Two things make these numbers more than a claim:

1. Every ratio below is **measured from a reference curve committed to this
   repository**, and a regression test asserts a band around it on every change.
   The numbers cannot drift silently. Per-curve provenance, the exact command
   that measured each one, and the rationale for each band width are in
   [`REFERENCE_CURVES.md`](REFERENCE_CURVES.md).
2. Known-bad physics is **pinned at today's value rather than excused**. Each gap
   has a test that fails if it gets worse, paired with an `#[ignore]`d target test
   that turns green when it is fixed. Nothing in the list below is a surprise to
   us, and none of it can quietly deteriorate.

Every comparison was last re-run on **2026-12-29** (rows carrying a date were measured then). These reflect the specific cases listed, not a
general accuracy guarantee. **Treat SRTC results as one input alongside an
established code for any flight-hardware decision.**

---

## Read the detector convention with the ratio

A dose ratio quoted without its detector convention is not a result.

SRTC scores dose on a **point detector with a thin-detector response**
(dose ∝ dE/dx under charged-particle equilibrium) — the same convention
Shield2Dose uses. A finite **volume** detector is a different measurement: an
electron that stops inside it deposits its whole energy instead of contributing a
dE/dx sample, and the dose is then diluted by the volume's mass.

The difference is worth up to 2.5× in the verdict. On a 2 mm aluminium sphere,
moving from a point detector to a 1 mm silicon ball costs Geant4 a factor 2.45 and
SRTC only 1.46 — so the *same problem* reads SRTC/Geant4 = **1.01** with a point
detector and **1.70** with the ball.

**Every figure on this page is point-detector**, except the 3D adjoint rows
against the Geant4 shell references: since 2026-12-04 those score the
reference's own Si ball, with the thin-detector response inside the modelled
ball (`dose_depth_materials`, `reference_fe_w_dose_depth`). That asymmetry is itself a
diagnostic, and a useful one: because a thick detector is diluted by exactly the
electrons that *stop* in it, a smaller penalty means SRTC's arriving electron
spectrum is too hard. See [`DEFERRED_ADJOINT_ELECTRON.md`](DEFERRED_ADJOINT_ELECTRON.md).

---

## Measured agreement

| Reference | Case | SRTC / reference | Enforced by |
|---|---|---|---|
| **OLTARIS** (primary reference; same input, same geometry, 2026-11-28) | **1D forward**, AP9 trapped-proton dose in thin Si behind an Al slab (straight-ahead), all three codes fed OLTARIS's own 350 km × 53° spectrum and checked at 0 g/cm² (SRTC 0.999, Geant4 0.997 of the input): 0.1–5 / 10 / 20 / 50 / 100 g/cm² | **1.01 – 1.03 / 1.04 / 1.06 / 1.07 / 1.12** (0.83 / 0.50 at 50 / 100 before the >200 MeV proton tables; 100 g/cm² is noise-dominated below 3 MeV) | `tests/comparisons/oltaris_3way` |
| Geant4 forward slab (same input and geometry; full spectrum, weighted log-uniform source, 10 m slab) | Geant4 ÷ OLTARIS, same depths | **1.01 – 1.02 / 1.03 / 1.04 / 1.04 / 1.01** | `tests/comparisons/oltaris_3way` |
| OLTARIS (same method, iron spheres, 2026-11-28) | **1D forward**, AP9 proton dose in thin Si at the centre of solid Fe spheres (straight-ahead to ρR), 0.8–8 / 16–39 / 79 / 197 g/cm²; Geant4 (full spectrum, 10 m slab) ÷ OLTARIS in brackets | **1.01 – 1.03 / 1.04 – 1.05 / 1.00 / 0.81** (Geant4 1.01 / 1.02 – 1.03 / 0.97 / 0.72); was 0.78 at 79 before the >200 MeV proton tables | `tests/comparisons/oltaris_3way/comparison_spheres.csv` |
| OLTARIS (same method, tungsten spheres) | Same, solid W spheres, 0.2–10 / 19–39 / 97 / 193 g/cm² | **1.01 – 1.02 / 1.05 – 1.06 / 1.04 / 0.89** (Geant4 1.01 – 1.05 / 1.04 / 0.98 / 0.87); was 0.67 at 193; Fe 394 and W 965 g/cm² are noise-limited in both codes | `tests/comparisons/oltaris_3way/comparison_spheres.csv` |
| Shield2Dose (IRENE AP9/AE9, 350 km × 53°) | Proton dose vs aluminium depth, 0.5–10 mm | **0.87 – 0.96** — Shield2Dose itself reads 9–11% above the shell-convention Geant4 rows (same geometry: a detector behind exactly R); see *Very thin shields* below | `reference_dose_depth` |
| Shield2Dose | Electron dose vs aluminium depth, 1 / 2 / 4 mm (2027-01-01, after the ramp was refitted to single-scattering point rows) | **0.79 / 0.77 / 1.09** — was 0.97 / 0.95 / 1.22; Shield2Dose reads 18 / 26% above the shell Geant4 rows at 1 / 2 mm | `reference_dose_depth` |
| Geant4 forward slab | 100 MeV proton pencil beam, silicon energy deposition, 1–30 mm Al | **0.99 – 1.05** | `reference_slab_spectra` |
| PHITS 3.33 forward cell tallies | 100 MeV proton pencil, Si sphere behind 1 cm Al — F4 cell flux / F6 cell dose | **1.00 / 0.98** (2026-12-26) | `reference_forward_3d` |
| PHITS 3.33 forward cell tallies (2026-12-06) | **3D forward**, 100 MeV neutrons on a 10 cm iron sphere, cell flux in a 1 cm Si sphere at its centre, pencil / isotropic incidence, by energy band | neutrons above 200 keV **0.91–1.29 / 0.88–1.13** (2026-12-26), secondary protons **0.95–1.05 / 0.75–0.89**, photons **1.01–1.02 / 0.92–0.94**; 10–200 keV **1.09 / 0.98** (2026-12-29; was 1.40 / 1.59, issue #31), pencil 50–90 MeV 1.29. Was 0.34–0.72 / ≈0.17 for the scattered neutrons, photons 0.16 / 0.07 | `reference_phits_neutron_iron` |
| Its own operator (no external code) | **3D forward**, infinite iron, the tracker's group fluxes against the deterministic P0 solution of the multigroup operator it reads; 1 / 14 / 100 MeV neutron sources, and the photons a 14 MeV source makes | **0.990 / 0.989 / 0.979**; photons 0.99–1.07 (was 0.81 at 14 MeV, 1.28 at 100 MeV, photons 0.63–0.72) | `neutron_transport_consistency` |
| Geant4 adjoint sphere | AE9 electron dose in central Si, solid Al sphere, 0.54 / 1.35 g/cm² | **1.01 / 0.69** — but see the caveat below | `reference_adjoint_dose` |
| Geant4 adjoint sphere | Same, shield material at matched areal depth: Fe / Cu / W at 0.54 g/cm² | **0.77 / 0.56 / 0.38** | `reference_fe_w_dose_depth`, `dose_depth_materials` |
| Geant4 forward sphere, **point** rows (AE9, GEOMETRY=shell, detector radius 0.1 / 0.05 / 0.025 mm extrapolated to r = 0; new 2026-11-29 – 12-01, ±2.9–4.9%) | **1D forward**, AE9 electron dose (`Spherical4Pi`, material-aware ramp fitted to these rows 2026-12-01; seeds 1–4): PE 3 / 5, Al 0.5 / 1 / 2 / 3, Fe 0.3 / 0.5 / 1, Cu 0.3 / 0.5 / 1, W 0.2 / 0.3 mm | **1.12 / 1.00, 1.00 / 0.98 / 0.92 / 1.06, 1.05 / 0.99 / 0.91, 1.01 / 0.91 / 1.02, 1.15 / 0.97** — gated 0.85–1.22. The X-only ramp read Al 0.76–0.88, Fe/Cu 0.98–1.24, PE 0.60–0.77, W 1.65–2.03 of them. PE 7 mm (1.51) is left out: its extrapolation runs the wrong way | `dose_depth_materials` |
| Geant4 forward sphere, **shell convention** (AE9, new 2026-11-28, 5×10⁷–4×10⁸ events per depth, ±2–8%; Si ball of radius max(0.1 mm, R/10)) | **1D forward**, same runs: Al 1 / 2 / 3 / 5, PE 3 / 5 / 10, Fe 0.5 / 1, Cu 0.3 / 0.5 / 1, W 0.5 / 2 mm | **1.12 / 1.11 / 1.43 / 1.44, 1.42 / 1.44 / 1.91, 1.33 / 1.41, 1.43 / 1.27 / 1.52, 0.73 / 0.85** — pinned: the point-calibrated 1D reads above a ball tally by about the point ÷ ball factor (1.2–1.9 where both exist; W 2 mm row ±47%) | `dose_depth_materials` |
| same | **3D forward** (sphere harness, energy tallied in the Si ball of the shell geometry, `sphere_forward_electron_probe`), Al 0.5 / 1, Fe 0.5 / 1, Cu 0.3 / 0.5 / 1, PE 3 / 5 / 20 / 50 mm (2026-11-28, seed 1) | **0.97 / 0.92, 1.00 / 1.02, 0.98 / 0.95 / 0.95, 1.02 / 1.02 / 1.20 / 1.46** — the independent check of the shell rows (the deep PE pair is photon-carried, where the 3D forward runs high; reference ±9.5 / 4.6%) | probe, not a gated test |
| Geant4 forward sphere (solid rows) | **3D adjoint** (production chain, as `srtc mc3d` runs it), AE9 electron dose, Al 0.5–5 mm / 8 mm (2026-11-27) | **0.81 – 0.85 / 1.30** — against the embedded-ball rows; the point adjoint behind exactly R reads high against the shell rows (next rows) | site CSV |
| Geant4 forward sphere (solid rows) | **3D adjoint** (production chain), AE9 electron dose at matched areal depth: Fe 0.39–1.6 / Cu 0.27–4.5 / W 1.9–9.7 g/cm² (2026-11-27) | **0.76 – 0.92 / 0.66 – 1.05 / 0.50** — Cu was 0.57–0.79 on Z/A-scaled aluminium stopping. Against the shell rows (2026-11-28, four base seeds): PE 1.09 / 1.17 at 3 / 5 mm, Cu 1.36 / 1.32 at 0.3 / 0.5 mm with a point adjoint; **scoring the rows' Si ball (2026-12-04): PE 0.94 / 0.94, Cu 1.00 / 1.01** | `dose_depth_materials` |
| Geant4 forward sphere, **shell convention** (R of shield outside the Si detector; new 2026-11-28, 4×10⁷ events per depth, 1.5–3% standard error) | **1D forward**, AP9 proton dose, five materials: iron 0.3–10 mm / tungsten 0.5–10 / copper 0.3–5 / aluminium 1–20 / polyethylene 3–50 mm (2026-11-28, seeds 1–4) | **0.95 – 0.98 / 0.92 – 1.00 / 0.95 – 0.99 / 0.93 – 0.98 / 0.93 – 0.96** — against the old solid-sphere rows iron read 0.78 / 0.86 / 1.16 at 0.5 / 2 / 5 mm, tungsten 0.59–0.83, copper 0.75–0.95; see *Shallow high-Z proton dose* below | `dose_depth_materials` |
| same | **3D adjoint**, AP9 proton dose: iron 0.5–10 mm / tungsten 0.5–10 / copper 0.3–5 / polyethylene 3–50 mm (2026-11-28, base seeds 1–4) | **0.97 – 1.00 / 0.90 – 1.01 / 0.96 – 1.01 / 0.96 – 1.01** — the adjoint scoring the rows' Si ball with the thin-detector response, 100 000 histories (2026-12-04); a point behind R read 0.94 – 0.98 / 0.90 – 0.99 / 0.92 – 0.96 / 0.88 – 0.94, and the ball with a 4/3·r slab cap 4–15% low. Was iron 0.68–1.08, tungsten 0.57–1.49, copper 0.73–0.90, polyethylene 0.83–0.94 against the solid rows | `reference_fe_w_dose_depth`, `dose_depth_materials` |
| Geant4 forward sphere | **Surface-coupled**, AE9 electron dose, Al 0.5 / 1 / 2 / 3 / 5 / 8 mm; AP9 proton 1–20 mm (2026-11-27) | **0.99 / 0.96 / 0.96 / 1.00 / 0.98 / 0.74** (2026-12-26, 120 000 histories)**; protons 0.96 – 1.04** (2026-11-27) — the 8 mm electron point is seed-sensitive (0.58–1.04 across runs), like every deep-electron adjoint figure | `scripts/compare_surface_coupled.py` (not a gated test) |
| Geant4 forward sphere | **3D forward**, AE9 electron dose vs aluminium depth, 0.5 / 1 / 2 / 3 / 5 / 8 mm (2026-11-28, 200 000 histories, `SRTC_PROBE_MATCH_G4_GEOM=1`) | **0.98 / 0.96 / 0.94 / 1.00 / 1.04 / 1.26 ± 15%** — was 1.15 / 1.09 / 1.04 / 1.10 / 1.13 / 2.2 ± 43% on the same settings before the CSD-loss electron step dose and the γ→e fixes (`ADJOINT_FIX_STRATEGY.md` Phase 7); 8 mm is noise-limited | `sphere_forward_electron_probe` (probe, not a gated test) |
| Geant4 forward slab | **3D forward**, 5 MeV electron pencil, silicon energy deposition behind 1 / 5 mm Al (2026-11-28, seeds 1–4) | **1.03 / 1.04** (was 1.10 / 1.08: the electron step dose scored S(E_after)·ρ·ℓ for a step that lost S(E_before)·ρ·ℓ) | `reference_slab_spectra` |
| Geant4 forward sphere | **3D adjoint** (sphere harness, two-step photon estimator), AE9 electron dose, Al 3 / 5 / 8 mm (2026-11-24) | **0.84 / 0.81 / 0.99–1.18** | `sphere_forward_electron_probe` (probe, not a gated test) |
| Geant4 adjoint sphere | **3D adjoint** (same), AE9 electron dose, Al 1 / 10 mm (2026-11-24) | **0.74–0.80 / 1.06–1.17** (2026-12-06, bremsstrahlung at the Tsai angle; 10 mm was 1.49–1.65, and 1.37–1.69 until 2026-12-05, when the photon pass got ≥ 128 000 histories) — the 10 mm reference row is itself 2.06× below Shield2Dose; see the caveat below | `reference_adjoint_dose` |
| Geant4 forward sphere (regenerated 2026-11-24, 1.5e8–3e8 events) | **3D adjoint** (sphere harness, two-step photon estimator), AE9 electron dose, Fe 0.5 / 1 / 2 / 10 mm; W 0.5 / 2 mm | **0.81 / 0.89 / 0.72 / 1.38–1.49; 0.93–0.95 / 0.49–0.60** (W 2 mm reference ± 34%) — solid rows. **Against the shell rows** (2026-11-28, four base seeds): **1.30 / 1.34 / 1.34 / 1.32; 2.45 / 0.52** (references ±2.5 / 3.4 / 22 / 29%; ±6.5 / 47%) — the point adjoint reads high where the 3D forward reads 1.00 / 1.02 (Fe 0.5 / 1 mm). **Scoring the rows' Si ball, thin-detector response (2026-12-04): Fe 1.01 / 1.00 at 0.5 / 1 mm, W 1.40 at 0.5 mm** (W 1–2 mm 0.5–0.6). **With wall electrons in the photon pass (2026-12-05): Fe unchanged (1.005 / 1.008), W 0.5 / 2 / 5 mm 1.89 / 1.66 / 1.46** — the photon-carried W dose now counted in full, carrying the shared excess of issue #23. **With the Tsai emission angle (2026-12-06): Fe 0.98–1.03 / 0.98–1.02, W 0.5 mm 1.75–1.82** (seeds 1–4) | `reference_fe_w_dose_depth` |
| same | **3D forward**, AE9 electron dose, solid Fe / W spheres — **solid convention** (Si ball of radius max(0.1 mm, R/10) embedded, behind R − r_det, exactly as the Geant4 reference); 2026-11-28, seeds 1–4, 200k/bin, after the γ→e, step-dose and birth-roulette fixes | **Fe 0.5 / 1 / 2 mm: 0.980 ± 0.004 / 1.007 ± 0.015 / 0.93 ± 0.13**; W 0.5 / 1 mm: 1.18 ± 0.03 / 1.43 ± 0.16 (W rows ±8% / ±28% in Geant4). Deep, photon-carried points are unusable per seed or high: Fe 5 mm 1.01 ± 0.72, **Fe 10 mm 1.76 ± 0.49** (photon-carried part alone 1.66× Geant4's total, steady across seeds; the 3D adjoint reads 1.38–1.49 there), W 2 / 5 mm 1.96 ± 1.16 / 0.70 ± 0.23 (Geant4 ±35% / ±33%). Was 1.05 / 1.10 / 0.91; 1.08 before the fixes | `reference_fe_w_forward_3d` (gated: Fe 0.5 / 1 mm), `sphere_forward_electron_probe::ae9_material_sphere_forward_and_adjoint` (probe, all points; log M15) |
| OLTARIS | **1D forward**, secondary fast-neutron flux (> 1 MeV) at the centre of iron spheres, 1–100 / 250 / 500 mm (2026-11-28) | **0.77 – 0.84 / 0.93 / 1.30** (0.72 – 0.79 before the >200 MeV tables) | `reference_oltaris_spectra`; full table `tests/comparisons/oltaris_neutron/fe` |
| OLTARIS | **1D forward**, same, tungsten spheres 0.1–5 / 10–20 / 50 / 100 mm (2026-11-28) | **0.81 – 0.94 / 0.52 – 0.55 / 0.39 / 0.20** (was 0.68 – 0.71 / 0.36 – 0.40 / 0.25 / 0.12) — high-Z secondary-neutron production gap, pinned | `reference_oltaris_spectra`; full table `tests/comparisons/oltaris_neutron/w` |
| Geant4 forward slab | **3D forward**, 100 MeV proton pencil, neutron intensity in Si behind 30 mm Al | **1.52** | `reference_slab_spectra` |
| OLTARIS BON2020 (GCR) | Transmitted helium, Al slabs and Fe / W spheres to ~39 g/cm² | **0.95 – 1.05** | `heavy_ion_oltaris` |
| OLTARIS BON2020 (GCR) | Transmitted ⁵⁶Fe, same shields (deterministic engine) | Al: **0.98 – 1.02** at every depth to 20 g/cm² since the Geant4 ion cross sections (2026-11-28; was 1.00 → 1.26) | `heavy_ion_oltaris` |
| OLTARIS BON2020 (GCR, 2026-11-28) | **1D forward MC** with Geant4 ion reaction tables (fragments + light products), Al straight-ahead, transmitted integral flux per species at 20 g/cm²: ⁴He / ¹²C / ¹⁶O / ⁵⁶Fe | **1.04 / 0.96 / 0.93 / 0.99** (⁵⁶Fe 1.25 with the old placeholder ion model) | `tests/comparisons/oltaris_hi_1d` |
| OLTARIS BON2020 (GCR) | Same, ⁷Li / ²⁸Si at 20 g/cm² | **1.12 / 0.84** | `tests/comparisons/oltaris_hi_1d` |
| OLTARIS BON2020 (GCR) | Same, GCR protons / ²H / ³H / ³He at 20 g/cm² | **0.94 / 0.68 / 0.42 / 0.43** (0.79 / 0.15 / 0.07 / 0.03 before light-fragment production); open | `tests/comparisons/oltaris_hi_1d` |
| NIST XCOM | Multigroup photon σ_total, elements **and compounds** | within band, sub-percent | `nist_photon_attenuation` |
| NIST XCOM | **Pointwise** (1D) photon μ/ρ at 1 MeV, elements and compounds; compounds weight-additive over 1 keV–1 GeV (2026-11-25) | 0.96–1.00; additive to 0.2% | `nist_photon_attenuation` |
| Geant4 forward sphere (regenerated 2026-11-25, 3e7–3e8 events) | **1D forward**, AE9 electron dose behind polyethylene, 3 / 5 / 10 / 20 / 50 mm (2026-11-27) | **1.03 / 1.01 / 1.24 / 1.10 / 1.24** — was 1.46 / 1.20 / 1.17 / 1.00 / 1.33 on a 4-point placeholder electron stopping curve, and 1.47 / 1.20 / 1.19 / 2.28 / 3.57 before the 11-25 photon fix. **Against the shell rows** (2026-11-28, mean-chord Si slab, after the ramp recalibration): **1.01 / 0.91 / 1.10 / 0.50 / 0.56** — the deep two are the 1D's photon-carried dose in a 2.7 / 6.7 mm slab, half its 0.1 mm-slab value (the 3D forward shows no such drop) | `dose_depth_materials` |
| SRTC 3D adjoint (internal consistency) | **Raytrace** (per-material transport, 180 × 90 rays) vs 3D adjoint in all 409 sited parts of an all-aluminium STEP truck, AP9 (2026-11-28) | **1.026** median (10–90 % 1.007–1.063); 1.02 behind < 2 g/cm², 1.03–1.07 behind 10–81 g/cm² (was 0.67–0.84 before the > 200 MeV Geant4 tables) | `scania_truck_all_parts` |
| Geant4 forward sphere, **shell convention** (new 2026-11-28, 4×10⁷–5×10⁸ events, 2.4–3.0%) | AP9 proton dose behind 100 / 200 / 300 mm Al, Si detector slab of the reference ball's mean chord: **3D adjoint** (seeds 1–4) / **1D forward** (two seeds) | **1.04 / 1.06 / 1.16** (2026-12-25; 0.90 / 0.87 / 0.89 before the secondary-hadron fixes) **· 0.97 / 0.96 / 1.09** — the 3D adjoint from 2026-12-04, after the MF6 LAW=7 integration fix (was 0.96 / 0.95 / 1.04; see *Deep proton dose* below); the 1D not re-measured since. Against the solid rows with a thin 0.43 mm slab they read 1.10 / 1.28 / 1.81 and 0.89 / 0.77 / 0.77; see *Deep proton dose* below | `reference_deep_proton` |
| Geant4 forward sphere, **shell convention, thin shields** (new 2026-12-08, production cut 1 µm, ±0.1–3.5%; Si ball of radius max(7.5 µm protons / 25 µm electrons, shell/10)) | Dose in silicon behind 1 / 2 / 5 / 10 / 20 / 50 / 100 / 200 / 500 / 1000 µm of aluminium, **1D forward** · **3D adjoint**. AP9 protons (from 0.1 MeV) and AE9 electrons (from 0.04 MeV); neither spectrum holds a plasma population | Protons **0.98 / 1.00 / 1.01 / 0.99 / 0.96 / 0.95 / 0.97 / 0.98 / 0.99 / 0.93 · 1.00 / 1.00 / 1.00 / 1.00 / 1.00 / 0.99 / 0.98 / 1.00 / 1.01 / 0.96**. Electrons **1.05 / 1.06 / 1.14 / 1.29 / 1.43 / 1.25 / 1.15 / 1.18 / 1.15 / 1.24** (since 2027-01-01 1.05 / 1.29 / 1.11 / 1.01 at the gated 1 / 10 / 100 / 1000 µm) **· 1.04 / 1.07 / 1.10 / 1.19 / 1.22 / 1.12 / 1.01 / 0.97 / 0.90 / 0.95** — both legs read high where electrons under about 100 keV carry the dose; pinned | `dose_depth_thin_shield` (1, 10, 100, 1000 µm gated; every row in `tests/comparisons/site_plots/thin_al_dose.csv`) |
| Geant4 forward sphere, shell convention, thin shields, **plasma environment** (new 2026-12-12; worst-case GEO bi-Maxwellian, ECSS-E-ST-10-04C Table 8-1, from 1 keV; same geometry and settings as the row above) | Dose in silicon behind aluminium: protons at 0.1 / 0.2 / 0.5 / 1 / 2 µm, electrons at 1 / 2 / 5 / 10 / 20 / 50 / 100 / 200 µm. **raytrace** · **3D adjoint** (1D on a subset), the raytrace and 1D with the ball's slant paths folded in | Protons **1.03 / 1.03 / 1.00 / 0.99 / 1.02 · 0.99–1.02 / 1.00–1.05 / 0.96–1.00 / 0.92–1.04 / 1.11–1.16**; 1D 1.08 at 0.1 µm, 1.04 at 1 µm. Electrons **1.11 / 1.14 / 1.20 / 1.27 / 1.40 / 1.74 / 2.26 / 3.86** (raytrace, 2027-01-01) **· 1.11–1.24 / 1.16–1.27 / 1.19–1.34 / 1.26–1.48 / 1.38–1.56 / 1.66–1.82 / 1.34–1.63 / 1.12–1.48**; 1D 1.19 / 1.38 / 2.52 at 1 / 10 / 100 µm — every engine reads the soft electrons high, the raytrace and 1D increasingly with depth; pinned | `dose_depth_thin_shield` (`plasma_matches_geant4_behind_thin_aluminium`) |
| Geant4 **finite slab** (new 2026-12-12): a flat aluminium sheet over 10 µm of silicon, vacuum behind, isotropic field on the sheet side only; plasma, AP9 and AE9; production cut 1 µm, ±0.1–1% (plasma electrons ±6% at 200 µm) | Dose in the silicon layer, **raytrace** with the detector as a planar layer | Plasma protons at 0.1 / 0.2 / 0.5 / 1 / 2 µm **1.02 / 1.03 / 1.00 / 0.98 / 0.99**. AP9 at 1 / 10 / 100 / 1000 µm **0.90 / 0.90 / 0.94 / 1.01**. Plasma electrons at 1 / 10 / 100 / 200 µm **0.95 / 1.23 / 3.02 / 5.05**; AE9 at 1 / 10 / 100 / 1000 µm **0.86 / 1.14 / 1.40 / 1.36** (2027-01-01) — electrons pinned high. Under the point-detector convention plasma protons read 1.61–1.11 | `dose_depth_thin_shield` (`raytrace_matches_geant4_behind_a_flat_thin_sheet`) |
| Same Geant4 finite-slab rows | **1D `infinite_slab`** (one-sided current, ¼ of the fluence), and the raytrace's flat-detector option through the command line (`RAYTRACE DETECTOR_NORMAL_Z=1`) | 1D: plasma protons **1.04–1.07**, AP9 at 1 / 10 / 100 / 1000 µm **0.90 / 0.92 / 0.93 / 1.01**, electrons to 5 µm **0.88–1.21**; against a closed form for crossing protons **0.99** (was 0.38 before two fixes of 2026-12-12: oblique histories dropped, detector slant ignored). Deeper 1D electrons read high (AE9 1.84 at 100 µm), not gated. Flat-detector CLI: plasma protons **0.98–1.03**, AP9 **0.90–1.02**, electrons to 5 µm **0.86–1.10** | `dose_depth_thin_shield` (`slab_1d_*`), `thin_slab_point_detector` (`flat_detector_option_matches_the_geant4_finite_slab`) |
| Closed form: path distribution from a point inside a box (new 2026-12-12) | `srtc raytrace` and the `srtc mc3d` point adjoint on a 5 cm × 5 cm × 1 µm aluminium sheet, detector points at the centre, 0.2 µm under a face, 1 µm from an edge; plasma, AP9, AE9 | Raytrace ÷ closed form **1.000–1.002** at every point and source. Adjoint ÷ raytrace **1.01–1.03**; AP9 protons 1.11–1.12 (pinned, the same at all three points) | `thin_slab_point_detector` |
| same, **single-energy lines**, dose per unit fluence | Rows where the shield is well inside the particle's range. Protons 1 MeV behind 1–5 µm, 3 MeV behind 1–50 µm; electrons 100 keV behind 1–20 µm, 30 keV behind 1–2 µm | Protons: 3D adjoint **0.96–1.00** (1 MeV), **0.82–1.12** (3 MeV, one 16%-wide energy group); 1D **0.75–0.81** (1 MeV, where the 10 µm silicon chord is most of the residual range) and **0.90–0.98** (3 MeV). Electrons: 100 keV **0.66–0.78** (1D) and **0.65–1.29** (adjoint); 30 keV **1.6–2.1** and **1.3–1.5**. Near the end of a line's range neither engine is usable (30 keV electrons behind 5 µm read 6–10×; 10 keV electrons behind 1 µm 0.001 and 6.7×) | site CSV, not gated |

**Which "sphere" a Geant4 forward-sphere row means.** Every *Geant4 forward
sphere* row except the shell-convention ones is the `sphere_dose` default: a solid
shield of radius R with the Si detector ball (radius max(0.1 mm, R/10)) embedded
at its centre, so the detector sits behind R − r_det, not R. The 1D forward and
the 3D point adjoint score a point behind exactly R, so against those rows they
start a few percent (protons, ≥ 1 mm) to a factor 1.2–2.6 (AE9 electrons) low
before any physics enters; the surface-coupled and `SRTC_PROBE_MATCH_G4_GEOM` 3D
forward rows model the embedded ball and stay on the solid rows. Since 2026-11-28
both species have shell-convention references (`reference/shell_ap9/`,
`reference/shell_ae9/`, plus `shell_ap9/ap9_proton_deep.csv`), and every 1D and
point-adjoint gate compares against them, with the SRTC detector a Si slab of the
reference ball's mean chord (4/3 r_det). Shield2Dose's `Spherical4pi` is also a
detector behind exactly R (the dose at the centre of a solid sphere), yet it
tracks the solid rows — see *Very thin shields* below.

The two **Geant4 adjoint sphere** rows above (aluminium 1.01 / 0.69, and Fe / Cu /
W 0.77 / 0.56 / 0.38) were measured before the 2026-11-24 electron changes
(bremsstrahlung table, Molière + Mott scattering on by default, log-log source
interpolation). Their pinned bands still pass, but the suite does not print the
ratios and they have **not been re-measured**; the dated 3D rows are the current
figures. Full all-species table: [`ELECTRON_ADJOINT_CHMS_LOG.md`](ELECTRON_ADJOINT_CHMS_LOG.md) M10.

Two rows carry invariants rather than a curve, because no reference exists for
them: polyethylene and copper dose-depth are held to monotonic falloff in areal
depth and to proton transmission ordered by shield Z/A (PE 0.570 → W 0.403),
which is what catches a material wired to the wrong composition.

### Caveat on the aluminium adjoint row

**The Geant4 adjoint reference has no valid certification in aluminium at any
depth.** Established 2026-08-31 (commit `52d037d`), and it matters because that
row is the one most people will read first:

- `RMC01DetectorConstruction` nests the sensitive volume inside the shield orb
  with no overlap check. The recorded certification used `--sv-radius-mm 3`, so
  every shield ≤ 3 mm had its material **entirely displaced by silicon** — the
  tell being that the shield material stopped mattering (G4_Al and G4_W agreed to
  0.2% at 3 mm, and differ by 137× when the geometry is fixed). "Self-certifies to
  1–2%" certified a silicon ball.
- With a real shield, aluminium **diverges from 1 mm onward**: a rare
  enormous-weight history whose rate rises with depth. 6.5 and 7.0 mm read
  0.5%-converged at 3×10⁵ histories and blow up at 4×10⁶. Apparent convergence at
  low statistics is not evidence of health.

What survives: the divergence needs both a power-law primary spectrum and a
low-Z, long-reverse-walk shield. **Fe / Cu / W are sound** — geometrically valid,
0.5%-converged at 2×10⁷ histories out to 12 mm, and reproducing their own forward
to 1.5–3.9%. Aluminium's *dose* numbers are stable (50.18 vs 51.37 rad at
0.54 g/cm² for 2×10⁶ vs 2×10⁷ histories); it is the certificate that is missing,
not the number. Prefer the Fe/Cu/W rows, or the Geant4 **forward** comparison,
as the figure of merit.

---

## Known limitations

Open, documented gaps rather than surprises. Each is pinned by a regression test
at its current value so it cannot quietly get worse.

Most are limits on a **flux or spectrum**, which is not the same as a limit on
**dose**: a species can be badly under-predicted and still carry a negligible
share of the answer. Where the dose impact is known it is stated rather than left
to inference.

- **Material data borrowed from aluminium — fixed 2026-11-27.** Every material
  without hand-entered seed data took aluminium's stopping powers, photon cross
  sections and nuclear reactions scaled by Z/A, in the library builds, at run time,
  and (for a missing material) in the multigroup operator. Copper's proton stopping
  read 19–38% high, which was most of its proton deficit (above); polyethylene and
  water had 4-point placeholder electron curves. Every material's stopping now
  comes from `data/reference/stopping` (Geant4's ICRU 49 / PSTAR / ESTAR, within
  1.5% of NIST for Al, Si, Fe, W) and its photon and nuclear data from its own
  evaluated files; a material without them is refused, not substituted. Any
  result for a shield other than Al, Si, Fe, W before that date carries it. The
  raytrace's dose became the per-material transport at the same time: the
  dose-depth-curve lookup it replaced read every material as aluminium of equal
  g/cm².
- **Shallow high-Z proton dose "low in both solvers" — the reference, not the
  transport (resolved 2026-11-28).** Iron read **0.69–0.86**, tungsten
  **0.56–0.84** and copper **0.73–0.95** of Geant4 at 0.3–2 mm, with iron's 1D
  curve the wrong shape (0.785 / 0.857 / 1.16 at 0.5 / 2 / 5 mm). Two faults in
  the Geant4 sphere references, neither in SRTC:
  1. **Detector convention.** `sphere_dose` embeds its Si ball (radius
     max(0.1 mm, R/10)) *inside* the R sphere, so the detector surface sits behind
     R − r_det: 0.2 mm of a "0.3 mm" shield, 0.9 R from 1 mm up. Both SRTC legs
     (and OLTARIS) score a point behind exactly R. A geometry calculation puts the
     offset at +29% / +15% / +7% at 0.3 / 0.5 / ≥ 1 mm on a proton curve; re-run
     in Geant4 with R of shield *outside* the ball (`GEOMETRY=shell`), the AP9
     iron dose falls by 18% / 16% / 6% / 7% / 6% / 8% at 0.3 / 0.5 / 1 / 2 / 5 /
     10 mm. It is shared by the 1D and 3D legs because it is in the reference
     they share; the surface-coupled workflow, which models the embedded ball
     exactly, read 0.96–1.04 throughout.
  2. **Statistics.** The iron and tungsten proton rows were single 2×10⁵-event
     runs (±25% per row); at 2×10⁷ events in the same geometry iron moves −3 /
     −27 / −9 / +21 / +10% and tungsten −2 / −31 / −39 / −17 / +60% at 0.5 / 1 /
     2 / 5 / 10 mm. That noise was the wrong shape on the iron curve and the
     "high-Z roughness" pinned in the 3D adjoint (W 0.57–1.49).
  Against the new shell-convention references (`reference/shell_ap9/`, 4×10⁷
  events per depth) the 1D forward reads iron **0.95–0.98** at 0.3–10 mm and
  tungsten **0.92–1.00** at 0.5–10 mm, the 3D adjoint iron 0.94–0.98 and tungsten
  0.90–0.99 (rows above; 0.97–1.00 and 0.90–1.01 since it scores the ball,
  2026-12-04). Residuals: tungsten 10 mm 0.92 (1D) / 0.90 (3D), and
  the comparison now matches the detector size too (a Si slab of the ball's mean
  chord; the suite's fixed 0.1 mm slab read 0.90 against a 0.03 mm ball behind
  0.3 mm of iron because protons stop in it).
  **Electrons, resolved the same day.** The AE9 references were regenerated in
  the shell geometry too (`reference/shell_ae9/`: Al 0.5–8, Fe 0.5–10, Cu 0.3–5,
  W 0.5–10, PE 3–50 mm; 2×10⁷–7.5×10⁸ events per depth, 1.5–3.8% standard error
  at every gated depth before the primary range ends; 6.5% at W 0.5 and 7.5% at Al 5 mm). For electrons the
  embedded ball is worth far more than for protons — the shell dose is 0.72 /
  0.84 / 0.79 / 0.70 / 0.71 of the solid row at Al 0.5 / 1 / 2 / 3 / 5 mm, 0.61 /
  0.67 at Fe 0.5 / 1 mm, 0.47 / 0.57 / 0.71 at Cu 0.3 / 0.5 / 1 mm, 0.39 at W
  0.5 mm. The SRTC 3D **forward** MC, tallied in the Si ball of the same shell
  geometry, reads 0.97 / 0.92 (Al 0.5 / 1 mm), 1.00 / 1.02 (Fe), 0.98 / 0.95 /
  0.95 (Cu) and 1.02 / 1.02 (PE 3 / 5 mm) of them — an independent check of the
  new rows. A ball, though, is not what the 1D `Spherical4Pi` computes: its
  detector sits behind exactly R. The Geant4 **point** rows (`point_ae9/`,
  `scripts/run_point_reference.py`: the shell geometry tallied at detector radii
  0.1 / 0.05 / 0.025 mm by track length, ln D extrapolated linearly to r = 0)
  are that quantity, 1.25–1.9× the 0.1 mm ball. (Replaced 2027-01-01, see *Point
  rows with single scattering* below.)
- **Point rows with single scattering, and the ramp refitted (2027-01-01).** The
  Geant4 point rows were made with `FTFP_BERT_EMZ`, whose condensed-history scattering
  reads high in a silicon ball much smaller than the wall: for 3 MeV electrons, which
  cannot stop in 1 mm of Al, 1.20 / 1.43 / 1.85 of the exact fluence at 0.1 / 0.05 /
  0.025 mm radius. They are replaced by single-scattering runs
  (`FTFP_BERT__SS`, `scripts/run_point_ss_reference.py`), which give 1.00. The old rows
  were 1.03–1.32 of the new. The step from ball to point is the 3D adjoint's, so a point
  value is not Geant4 alone; the balls are in the same files. The four ramp numbers
  are refitted to them (X_r 0.0084, m₁₃ 0.622, p 0.622, X_f 0.174). Dose ÷ new rows:

| Wall (mm) | 1D until now | loss fix only | 1D now | Raytrace until now | Raytrace now |
|---|---|---|---|---|---|
| PE 3 / 5 | 1.30 / 1.31 | 1.33 / 1.29 | 1.08 / 1.04 | 1.29 / 1.28 | 1.06 / 1.01 |
| Al 0.5 / 1 / 2 / 3 | 1.11 / 1.14 / 1.11 / 1.25 | 1.13 / 1.16 / 1.14 / 1.35 | 0.97 / 0.92 / 0.88 / 1.07 | 1.13 / 1.12 / 1.04 / 1.38 | 0.95 / 0.89 / 0.82 / 1.07 |
| Fe 0.3 / 0.5 / 1 | 1.12 / 1.09 / 1.22 | 1.15 / 1.12 / 1.39 | 0.92 / 0.91 / 1.12 | 1.12 / 1.16 / 1.27 | 0.90 / 0.92 / 1.01 |
| Cu 0.3 / 0.5 / 1 | 1.11 / 1.15 / 1.15 | 1.16 / 1.20 / 1.41 | 0.95 / 0.97 / 1.12 | 1.18 / 1.21 / 1.23 | 0.94 / 0.96 / 0.99 |
| W 0.2 / 0.3 / 0.5 | 1.16 / 1.03 / 0.43 | 1.36 / 1.32 / 0.82 | 1.11 / 1.14 / 1.03 | 1.31 / 1.25 / 0.71 | 1.06 / 1.05 / 0.86 |

  "Loss fix only" is the 1D with bremsstrahlung losses drawn as separate photons and the
  old ramp. The Gaussian before it was cut off at zero, which made electrons lose too much,
  most in tungsten. "Now" is the mean of eight seeds, the other 1D columns one seed
  (sd 1–3%). W 0.3 mm (1.03 to 1.14) and Al 2 mm (1.11 to 0.88) moved
  away from Geant4.

  It is a fit to single materials. Leaving a wall out of the fit predicts it at
  0.81–1.15, except W 0.5 mm (0.35). The spectrum behind the dose is still wrong: mostly
  1.2–2.7 times high below 0.2 MeV and 0.6–0.8 at 0.5–1.2 MeV. Behind layers of light and
  heavy materials the 1D and the raytrace read 0.67–1.8 of Geant4, where the 3D adjoint
  reads 0.96–1.21, and both warn: `docs/RAYTRACE_DETERMINISTIC.md`, "Layers of different
  materials". The rows behind a gap (`cavity_ae9`) are still condensed history and may
  read high.
- **The `Spherical4Pi` electron ramp has a material term (2026-12-01).** Against
  the point rows a ramp in radiation lengths alone (last fitted to the aluminium
  shell rows) read Al 0.76–0.88, Fe/Cu 0.98–1.24, PE 0.60–0.77 and W 1.65–2.03:
  the strength each row needs rises with Z at equal radiation lengths (PE ~0.2,
  Al ~0.5, Fe/Cu ~0.72, W ~0.91). The strength is now
  s = min(1, √(min(X, X_r)/X_r)·(m + (1 − m)·min(1, X/X_f))) with plateau
  m = 1 − (1 − m₁₃)(Z_s/13)^−p, where Z_s = Σ w Z(Z+1)/A ÷ Σ w Z/A − 1 is the
  shield's scattering-to-stopping charge (the element's Z; 4.75 for
  polyethylene; a stack's from its layers' sums), fitted by weighted least
  squares on all point rows but PE 7 mm (X_r 0.0096, m₁₃ 0.48, p 0.61, X_f
  0.155; refitted 2027-01-01, above). Every gated row read 0.89–1.17 over four seeds. Radiation lengths are
  now composition-derived (1/X₀ = Σ wᵢ/X₀ᵢ): the single atom-averaged Z gave
  polyethylene 66 g/cm² and water ~59 for the PDG's 44.8 and 36.1, which moved
  the deep PE 20 mm photon-carried dose from 0.50 to 0.63 of Geant4; the electron
  step's bremsstrahlung share from each material's own radiative / total stopping
  (2026-12-02, was the 800 rule at the atom-averaged Z, 29% low in PE at 10 MeV)
  moved it on to 0.74, and 50 mm 0.56 → 0.72. Against the
  ball rows the point-calibrated 1D now reads high by the point ÷ ball factor
  (table above), and against Shield2Dose 0.97 / 0.95 / 1.21 at Al 1 / 2 / 4 mm (0.79 / 0.77 / 1.09 since 2027-01-01)
  — there is no point row past Al 3 mm (1.06), so the 4 mm value is unchecked.
- **Tungsten**, 1D forward, reads 0.73 of the 0.5 mm ball row (1.69 since 2027-01-01, and 1.03 of the point; it read 0.34 while
  the ramp saturated at X = 0.14) and 0.85 at 2 mm (a 7-hit reference row,
  ±47%). The 3D **adjoint** reads Fe 1.30 / 1.34, Cu 1.36 / 1.32, W 2.45 at
  0.5 mm, PE 1.09 / 1.17 of the ball rows, where it read
  "deficits" (Fe 0.81, Cu 0.66) against the solid rows; since the 3D forward on
  the same multigroup data agrees with Geant4, the excess is in the adjoint
  electron leg (open). But the point adjoint is a point too: against the Fe
  0.5 mm point row it reads 0.88 (`ELECTRON_ADJOINT_CHMS_LOG.md` M17), so most
  of that "excess" is the ball. Scoring the ball itself with the thin-detector
  response (2026-12-04) the adjoint reads PE 0.94 / 0.94, Al 0.89–0.95, Fe
  0.96–1.06, Cu 1.00–1.17 and W 1.47 at 0.5 mm; W 1–2 mm reads 0.5–0.6 either
  way. A Si slab cap on top of the modelled ball counts stopping twice and read
  every row 4–20% low. The 3D forward's own track-length fold with the
  stopping power read 7–19% above its deposit; that was the forward's long CSD
  step (S at the pre-step energy, and no step limit at all below the CH-MS
  range), not the adjoint. Since 2026-12-17 (issue #26) a forward
  multigroup electron step below the CH-MS range (0.1 MeV) is capped at a 5%
  energy loss: the fold reads 1.002 / 1.006 of the deposit at PE 3 mm / Al 2 mm
  (gated, `forward_electron_csd_step`; uncapped 1.14 / 1.11). Capping the CH-MS
  range too cost 6–10% of the 0° flux in `reference_phits_angular`, so it is
  left to the angular cap there. Against the Geant4 solid rows it was the
  DEPOSIT that was right: the forward dose moved by about its seed spread
  (Al 0.5–3 mm 0.92–0.99, PE 3 / 5 mm 1.03 / 1.09, Fe 0.5 / 1 mm 0.98 / 1.01;
  uncapped 0.95–1.00, 1.03 / 1.09, 0.98 / 0.98), so the cap is a correction to
  the transported spectra and everything folded from them. The overrun was
  largest at the bottom of the range: 98 keV electrons entering a bare 0.2 mm
  Si ball tracked 9.2e-3 cm uncapped against a CSDA range of 7.5e-3 (capped
  6.7e-3; the shortfall that leaves is a separate double count). It had lifted the 100 keV photon beam's electron flux to 1.29 / 1.33
  of Geant4 at 10 / 30 mm (now 0.87 / 0.99) and, over eight seeds, to
  1.36 ± 0.12 at 2 mm (now 0.98 ± 0.08). One seed at 2 mm reads anywhere in
  0.58–1.24, so `reference_mono_spectra` gates that row on a four-seed mean.
  **Follow-up (2026-12-18), the larger error below 0.1 MeV:** a collision in
  the matrix path could draw the CSDA neighbour element as its outcome, a
  whole group jump (3–6% of the energy) on top of the continuous step that
  already carries that loss. For the same 97% of its energy deposited, a
  98 keV electron's track in silicon read 0.85–0.95 of its CSDA range
  depending on the step cap; with that element kept out of the outcome (both
  modes), the mean loss taken at the mid-step stopping power, and each step's
  track length scored in the groups it slowed through, it reads 0.970 at any
  cap from 1% to 20% (gated, `forward_electron_csd_step`). Forward dose
  against the Geant4 solid rows is unchanged (Al 0.5–3 mm 0.95–1.02, PE 3 / 5
  mm 1.01 / 1.07, Fe 0.5 / 1 mm 0.99 / 1.00). The 100 keV photon beam's
  electron flux now reads 1.12–1.16 of Geant4: its photoelectric rate is the
  group average over 94–100 keV, ~9% above the 100 keV line's own. Two
  cautions for these rows: Geant4 scores each step at its PRE-step energy, so
  its electron mean energy reads high (SRTC 0.83–0.90 of it); and the
  end-of-range mono-electron rows are ±5% even at four seeds. Those rows,
  pinned low until now, read dose 0.94 / 0.94 and electron flux 0.91 / 0.92
  of Geant4 at 1 MeV 1.8 mm / 2 MeV 4 mm and are gated on four seeds
  (0.75–1.15). The mid-step rule scales the radiative rate carried by the
  discrete bremsstrahlung forks to the mid-step energy: holding it at its
  pre-step value took collisional loss off with it at high energy and raised
  the 50 MeV Al electron flux at 0° from 1.07 to 1.13 of PHITS (1.09 ± 0.02
  as shipped, 1.6M histories). The adjoint W 0.5 mm electron row moves
  1.80–1.82 → 1.73 with the neighbour element out of the outcome.
  **Open:** the 3D adjoint's plasma-electron rows depend on the step size
  below 0.1 MeV. With the 5% cap forced on the adjoint
  (`SRTC_E_CSD_E_FRAC=0.05`) the 20–200 µm rows read 0.97–1.16 of Geant4
  (default 1.23–1.59) but the 1–5 µm rows 1.32–1.84 (default 1.07–1.20), so
  the cap is not applied there; neither the CSDA fix nor the cap closes it.
- **The adjoint electron operator was not the transpose of the forward one
  behind high-Z shields or near the end of range (fixed 2026-12-20, issue
  #27).** Three differences, each found by switching one piece of physics off
  in both directions and reading adjoint ÷ forward for a mono-energetic line
  onto a 0.1 mm Si ball:
  1. *Bremsstrahlung.* The forward electron radiates at the bremsstrahlung row
     rate and carries on at E − k. The adjoint ran its transpose and the
     transposed γ→e production through one event at the γ→e column rate,
     which is 10–20× lower at 0.5–4 MeV in every material (tungsten at 2 MeV:
     1.3 against 28 per cm). So adjoint electrons climbed at the
     collision-only stopping power and all but skipped the radiative loss,
     which is ~20% of the stopping in tungsten at 2 MeV and 2–4% in aluminium.
     The channel-by-channel transpose that existed as an opt-in
     (`SRTC_ADJ_CHMS_TRANSPOSE`) is now the default.
  2. *Straggling.* The forward step carries zero-mean collision straggling;
     the adjoint was the mean-loss operator. Past half the range the forward
     dose is carried by electrons that lost less than the mean, and the
     adjoint read low. The adjoint step now gains the same fluctuation.
  3. *The climb toll.* The adjoint weight carries S_c(arrival)/S_c(birth),
     built as a product over steps, with S_c the stopping less the radiative
     rate carried by the discrete events. That rate is tabulated per group and
     the pre-step group's value was used at both ends of a step, so the
     product skipped the step in S_c at every group boundary: the weight came
     out high by about Δrad/S_c, 10% for a climb to 2 MeV in tungsten and 25%
     to 4 MeV. The upper end now takes the rate of the group it lands in.

  The first two had been cancelling near the end of range. Adjoint ÷ forward,
  before → after (eight seeds, ± 1–4%; W 0.5 mm ± 6%):

  | Row | Before | After |
  |---|---|---|
  | Al 1 MeV, 0.7 / 1.4 mm | 1.01 / 0.85 | 1.01 / 1.00 |
  | Fe 2 MeV, 0.5 / 1 mm | 1.04 / 1.03 | 0.99 / 0.97 |
  | Cu 2 MeV, 0.5 mm | — | 1.00 |
  | W 2 MeV, 0.25 / 0.5 mm | 1.34 / 0.85 | 0.98 / 0.90 |
  | W 4 MeV, 0.5 mm | 1.23 (with 1 and 2 only) | 0.99 |

  `reciprocity_absolute_3d` gates Al 0.7 / 1.4 mm, Fe 0.5 mm and W 0.25 mm at
  ± 8% (Al 1.4 mm ± 18%, its four-seed noise); the tungsten and the aluminium
  1.4 mm rows had been pinned open gaps. Against Geant4 under AE9 the adjoint
  behind 0.5 mm of tungsten reads 1.27 (was 1.92), close to the 3D forward's
  1.18 on the solid row, so what is left there is shared forward physics; Fe
  0.5 / 1 mm read 1.00 / 0.97. Other rows that moved, all inside their bands:
  Cu 0.3 / 0.5 mm 0.91 / 0.96 → 0.95 / 0.91, PE 5 mm 0.97 → 1.04, plasma
  electrons behind 2 / 20 / 200 µm Al 1.17 / 1.43 / 1.16 → 1.11 / 1.49 / 1.35
  (already pinned high). Not re-measured: the Cu 1–2 mm and W 1–2 mm adjoint
  rows of issue #27, and the production mesh estimator.
- **The raytrace and the 3D adjoint disagreed 2.5× on electrons behind a hollow
  wall (fixed 2026-12-22).** A detector inside a 1 mm aluminium shell with a gap
  around it read 273 rad under AE9 (31.5 days) in `srtc raytrace` and 110 in the point
  adjoint. New Geant4 rows for a detector in a cavity
  (`geant4/sphere_dose/reference/cavity_ae9`) give 138 ± 3. Two separate errors:
  1. *Raytrace, high.* Its electron correction is fitted to solid balls and did not
     know about the gap. Twenty rows (PE, Al, Fe, Cu, W; gaps 0.3–29 mm) read
     1.16–4.28 and now read 0.88–1.19 (gated, `deterministic_raytrace`; table and
     limits in `RAYTRACE_DETERMINISTIC.md`). Solid rows are unchanged.
  2. *Adjoint, low, in `srtc mc3d` and the viewer.* A config with `shield_mm`
     applied the 1D exit correction on top of the scattering the adjoint already
     transports. The validated sphere harness had dropped it; production had not.
     Whether it acted depended on the order of the regions in the deck: the
     viewer's example shell got it, a shell drawn in the viewer did not. Behind
     0.5 / 1 / 2 mm of aluminium it took the electron dose to 0.75 / 0.63 / 0.54 of
     the uncorrected run (10 mm cavity). Without it the point adjoint reads
     0.80–0.95 of the cavity rows, and 0.78–0.79 of the solid point rows.
     `SRTC_ADJ_EXIT_CORR=1` restores it for diagnosis.
- **Photo-electrons carried the photon's full energy (fixed 2026-12-21, issue
  #101).** The multigroup γ→e row ignored atomic binding. A photo-electron
  leaves with the photon energy less the binding energy of the subshell that
  absorbed it: negligible in iron or copper (K edges 7–9 keV), not in tungsten
  (69.5 keV, four fifths of the absorptions above it). The builder now reads
  each subshell's cross section and edge from the evaluation (JENDL-5 MF23
  MT534–572) and the forward tracker deposits the binding energy where the
  photon collided (fluorescence photons are emitted since 2026-12-29). Dose from
  photon lines in a 0.1 mm Si ball behind a 0.2 mm wall, SRTC 3D forward ÷
  Geant4 (`photon_wall_electrons_3d`):

  | Photon | W before | W after | Cu before | Cu after |
  |---|---|---|---|---|
  | 100 keV | 9.78 | 1.94 | 1.56 | 1.27 |
  | 150 keV | 3.58 | 1.70 | 1.12 | 1.08 |
  | 300 keV | 1.38 | 1.02 | 0.95 | 0.93 |
  | 600 keV | 1.04 | 0.96 | 0.95 | 0.95 |
  | 1.25 MeV | 0.96 | 0.94 | 0.94 | 0.94 |

  Gated from 300 keV up and for copper at 150 keV; tungsten at 150 keV is
  pinned high and the 100 keV rows are not run. This was the photon-carried
  excess behind tungsten under AE9: the 3D ball adjoint against the Geant4
  shell rows (four seeds, thin-detector response) reads

  | W shield | 0.5 mm | 1 mm | 2 mm | 5 mm |
  |---|---|---|---|---|
  | before | 1.34 ± 0.02 | 1.62 ± 0.06 | 1.17 ± 0.07 | 1.09 ± 0.11 |
  | after | 1.18 ± 0.02 | 1.28 ± 0.09 | 1.14 ± 0.12 | 1.06 ± 0.18 |

  and the gated W 0.5 mm row (`reference_fe_w_dose_depth`) 1.27 → 1.11, its
  band moved from a pin at 1.10–1.45 to 0.98–1.24. Copper 1 / 2 mm read 0.98 /
  0.98 and iron 0.5 / 2 mm 0.98 / 0.97 (two seeds), which closes the Cu 1–2 mm
  rows of issue #27 (1.12–1.17 before the adjoint fix of #100). Open: the
  sub-200 keV residual in tungsten, W 1 mm at 1.28, and the photon-carried
  Fe / Cu 5 mm rows at 0.80 / 0.85. The 1D engine and the deterministic
  raytrace do not read this row and are unchanged.
- **The adjoint photon operator was not the transpose of the forward one
  (fixed 2026-12-19, issue #25).** Two differences. The adjoint multiplies a
  photon's weight by in-scatter ÷ σ_t at each collision and clamped that
  ratio at 1; it exceeds 1 where forward photons pile up (every high-energy
  photon backscatters into 0.2–0.26 MeV: 1.25 at 0.27 MeV in iron). And the
  adjoint scattered photons isotropically where the forward uses the
  Klein–Nishina moments. For a ±10% photon line onto a Si ball, adjoint ÷
  forward photon kerma read 0.922 / 0.963 / 0.941 at 300 keV behind Fe 10 mm /
  Al 8 mm / W 5 mm and 0.997 / 1.003 / 0.974 at 1 MeV; it now reads 0.993 /
  0.998 at 300 keV (Fe, Al) and 0.996 / 1.001 / 1.000 at 1 MeV, ± 0.004–0.010
  (gated at ± 5%, `photon_reciprocity_3d`). With the clamp gone, isotropic
  adjoint scatter alone reads 0.974 behind Fe at 300 keV. The issue's 15–25%
  was mostly noise: with a narrow source line, adjoint births in proportion
  to the response fall almost all in keV groups that never reach the line
  (± 5% for the histories that give ± 0.7% stratified by group). Adjoint
  births that cannot reach the source through the operator are no longer
  born, which changes no expectation; it showed two pins to be
  under-converged draws of a heavy-tailed estimator, which reads low when
  short: AE9 behind 100 µm / 1 mm Al, 0.90 / 0.90 at 2 000 histories and
  1.05 / 1.00 at 64 000 (now 1.06 / 1.03 at 2 000), and the Fe 5 mm
  neutron share of an AP9 adjoint, 1e-5 at 2 000 and 1.5e-4–2e-4 at 64 000.
  Rows that moved with it, all inside their bands: adjoint W 0.5 mm electrons
  1.80 → 1.94 of Geant4 (already pinned high), Fe 0.5 mm 0.99 → 1.04, Cu
  0.5 mm 0.97 → 0.92, PE 5 mm 0.92 → 0.96, plasma electrons behind 10–200 µm
  Al 1.12–1.38 → 1.24–1.57 (already pinned high). Not checked: the production
  mesh estimator (`SRTC_ADJ_BREMS_MESH`) and the wall-electron response under
  a narrow line, which is too noisy to gate (0.85 ± 0.10 at 6M histories).
- **The photon-carried electron dose in the 3D adjoint depended on the
  shield's Z (fixed 2026-12-06, issue #23 — bremsstrahlung emission angle;
  next item).** Converged — the adjoint photon pass at
  ≥ 128 000 histories, four seeds, ±1–4% — the deep, bremsstrahlung-carried
  rows read PE 1.64 / 1.66 at 20 / 50 mm, Al 1.32 at 8 mm, Fe 1.03 / 1.14 at
  5 / 10 mm, Cu 1.06 at 5 mm and W 0.53 / 0.44 / 0.72 / 0.83 at 1–10 mm of
  the Geant4 shell rows: high in light shields, low in tungsten. At 2 000
  photon histories the same rows ran ±13–44% and 10–15% low (a heavy tail
  under-sampled), which hid the trend. The excess is NOT the adjoint
  estimator: the 3D forward reads the same (adjoint / forward photon-carried
  dose 0.9–1.1 at PE 20 / 50, Al 5, Fe 5 / 10, Cu 2 / 5, W 2 / 5 mm, eight
  forward seeds), and against the photon kerma in the ball from fresh Geant4
  and PHITS runs (16 seeds each, 2026-12-05) the forward photon-carried dose
  reads 1.2–1.8×, falling with Z — while Geant4 and PHITS agree to ±5–10% on
  it. The multigroup bremsstrahlung strength matches NIST ESTAR within 1–5%
  and photon transport behind PE / Al matches the forward, so the suspects
  are the emitted spectrum, angle and electron penetration (issue #23). The
  W rows read low for a separate reason until 2026-12-05, photon kerma
  missing the electrons photons knock out of the wall (issue #24, next
  item); with those scored they read high like the rest. (An earlier
  12-seed forward at PE 20 mm read 1.10 ± 0.08: a heavy-tailed low draw.)
- **Bremsstrahlung leaves at an angle to its electron (fixed 2026-12-06,
  issue #23).** Every bremsstrahlung photon was emitted exactly along its
  electron (the multigroup e→γ block carries no usable angular moment). In a
  shell the electrons near the outer surface head inward, so collinear
  emission beamed their photons at the detector; the excess was largest
  below 100 keV of photon energy (1.6–1.8× in PE) and in light shields,
  where the radiating electrons are soft and should radiate over tens of
  degrees. Photon transport itself matches Geant4 (photon-only source:
  PE 1.01, Fe 1.00). The polar angle is now Geant4's default generator
  (G4ModifiedTsai; `G4Generator2BS` since 2027-01-01, see log M20) in the forward tracker (condensed-history fork and
  matrix path), the adjoint γ→e conversion, the adjoint skin source (a
  sampled μ-bin transfer) and the production bremsstrahlung mesh (L = 1, 2
  moments scaled by ⟨P₁⟩, ⟨P₂⟩, Funk–Hecke). `SRTC_BREMS_ANGLE=collinear`
  restores the old emission. Total electron-environment dose in the Si
  ball, 3D adjoint over the fresh Geant4 shell rows (16 seeds; PHITS / Geant4
  in brackets): PE 20 / 50 mm 1.57 / 1.59 → **1.08 / 1.05** (0.88 / 1.05),
  Al 5 / 8 mm 0.94 / 1.19 → **0.88 / 0.90** (0.84 / 1.01), Fe 5 / 10 mm
  1.18 / 1.18 → **0.93 / 0.80** (1.15 / 1.07), Cu 2 / 5 mm 1.10 / 1.10 →
  **1.12 / 0.87** (1.14 / 1.00), W 2 / 5 / 10 mm 0.45 / 0.75 / 0.95 →
  **1.27 / 1.28 / 1.20** (1.01 / 1.03 / 1.19) — before is main without the
  wall electrons of the next item, after includes them. Forward and adjoint
  photon-carried doses agree with the angle on (PE 20 mm 1.08 ± 0.10, Fe
  10 mm 0.99 ± 0.06). Open: tungsten 20–28% high, Fe 10 mm 20% low.
- **Electrons from the shield wall in the adjoint photon pass (fixed
  2026-12-05, issue #24).** The photon pass scored photon kerma in the Si
  ball (charged-particle equilibrium). Behind tungsten that is far off: in a
  forward photon run behind W 5 mm the kerma is 0.22 of the ball's deposit
  at 300 keV and 0.74 at 1 MeV, the rest electrons knocked out of the wall.
  With a Si ball the pass now scores the electron response on a lepton
  operator (bremsstrahlung masked where the skin source carries it), so an
  adjoint electron born in the Si converts to an adjoint photon wherever
  the forward electron was made. Photon environment, adjoint / forward
  under a 1/k spectrum: W 5 mm 0.66 → 1.08, Fe 10 mm 0.91 → 0.96, PE 20 mm
  1.02 → 1.02. The pass uses the two-stage (pilot + Neyman) birth
  allocator: per-run spread 2.6% → 0.5% at W 5 mm. A point detector (in a
  void) keeps the kerma response. `SRTC_ADJ_WALL_ELECTRONS=0` restores the
  old pass. Not yet in the production `srtc mc3d` mesh path, whose photon
  pass still scores kerma.
- **Electron scattering at 0.3–2 MeV and proton angles (fixed 2026-12-30, issues #142, #44).**
  - *Electrons*: 1 and 2 MeV electrons in aluminium read 0.85–0.98 of Geant4's dose. Two
    causes. The reference: Geant4's condensed scattering (`FTFP_BERT_EMZ`) reads up to 11%
    above Geant4 following every scatter (`mono_e1_ss`, `mono_e2_ss`, now committed and gated
    beside it). SRTC: scattering now uses the partial-wave cross sections, lets atomic
    electrons recoil, and follows the energy along the step. Against single scattering, dose
    at 1 MeV (0.3–1.8 mm) 1.01 / 1.01 / 1.01 / 0.96 / 0.85 → 1.01 / 1.00 / 1.02 / 1.03 / 0.97,
    at 2 MeV (0.5–4 mm) 1.03 / 1.00 / 1.01 / 0.96 / 0.93 → 1.04 / 1.00 / 1.01 / 1.04 / 1.06
    (`docs/ELECTRON_ADJOINT_CHMS_LOG.md`, M19).
    **Open:** AE9 electrons behind thin walls, 3D adjoint against `FTFP_BERT_EMZ`: 2 mm Al
    0.94 → 1.05 and 1 mm Fe 0.99 → 1.09 (thin detector), 2 mm Al 0.93 → 1.02 (ball). Iron is
    further off than before. The excess is source electrons near the end of their range; the
    limits in `adjoint_electron_deep_dose` were moved to hold these values, not because they
    are explained (same log entry).
  - *Protons and neutrons made above 200 MeV* leave at the mean angle Geant4 gives their
    energy; they had kept the angles of 200 MeV reactions. Reactions that leave a proton close
    to its energy had been skipped with the slowing-down element, and now happen. Protons above
    100 MeV at 15° from a 1 GeV beam: 1.07 (Al) and 1.00 (W) of Geant4 in the same geometry
    (0.73 and 0.72 with the angles alone). **Open:** neutrons above 100 MeV straight ahead,
    1.41 (Al) and 1.24 (W): a mean angle cannot hold their shape.
- **The 2026-12-29 round of fixes** (one pull request for the open physics issues).
  - *Resonance windows (#31)*: neutrons keep their place inside a group. 10–200 keV
    behind 10 cm of iron 1.40 / 1.59 → 1.09 / 0.98 of PHITS (pencil / isotropic).
  - *20 MeV seam (#42)*: a reaction that stops at 20 MeV was joined by a line to its next
    point far above, in both libraries. The group below 20 MeV read 1.09–1.32 of the
    pointwise total and is now gated at 2%. The error had also spread a 100 MeV beam in
    iron; without it the pencil's 50–90 MeV band reads 1.29 (was 1.13), which is the
    angular model's own excess.
  - *Graphite stopping (#43)*: the table for reactor graphite had been matched to the
    wrong Geant4 material over 1 ppm of boron. It reproduces PSTAR to about 0.1%.
  - *Neutron products given in MF5 (#33)*: oxygen, carbon, nitrogen, magnesium and others
    use their evaluated spectra instead of nominal ones.
  - *Fluorescence (#28)*: K and L X-rays are emitted after photoabsorption.
  - *Cell density (#39)*: a 3D cell is transported at the density written in its cell
    card. A slab at a tenth of the density and ten times the thickness gives the same
    dose to 1 in 10⁴ (`mc3d_cell_density`).
  - *Electron scattering (#46, #45, #101)*: single histories followed against Geant4 showed
    three faults, all fixed: coarse scattering below 100 keV, a step's deflection applied
    at its end, and one 26° boundary between condensed and single scatters. What moved,
    SRTC ÷ Geant4: 3D adjoint under geostationary plasma electrons behind 1–100 µm Al
    1.1–1.8 → 0.8–1.0; trapped electrons at 1–10 µm 1.04–1.28 → 0.97–0.98; 150 keV
    photons through 0.2 mm W 1.70 → 1.19; forward AE9 dose at W 0.5 mm 1.18 → 1.14 (the
    1 mm row spreads 0.3–4.6 over four seeds and says nothing). **The cost:** electrons
    in the middle of their range now read low. 1 MeV electrons behind 0.6 / 1 / 1.4 /
    1.8 mm Al went from 0.98 / 0.99 / 0.98 / 0.95 to 0.95 / 0.95 / 0.94 / 0.85 of Geant4's
    dose (eight seeds, ± 1–4%), and trapped electrons behind 2 mm Al from 0.97 to 0.94.
    The step size accounts for 1.5% of it; the rest is open. W bremsstrahlung
    reads 0.75–1.19 of PHITS at every angle (#45). CPU time: a forward
    50 MeV electron run takes 1.6× as long, a trapped-electron adjoint behind 5 mm W 1.2×.
  - *Knock-on electrons (#46)*: `SRTC_ELECTRON_DELTA=1` had put knock-ons into the
    bremsstrahlung branch. It works now and brings 0.1–1 MeV electrons behind 5 cm of Al
    from 0.3–0.45 to 0.6–0.75 of PHITS, at about three times the run time. Off by default;
    the adjoint has no counterpart.
  - *GCR dose and LET*: behind 0.1–10 g/cm² of Al the silicon dose of all ions reads
    0.97–1.00 of OLTARIS and 0.90 at 20 g/cm²; the flux above 1 MeV·cm²/mg 0.96–1.01
    (`gcr_silicon_dose_and_let_flux_match_oltaris`).
  - *Not fixed*: angles of nucleons above 200 MeV (#44, since fixed, above), the raytrace's W 1–2 mm and PE
    20–50 mm electrons (#79), JENDL-5's silicon tritons (7× measurement, #32), and
    thermal absorption in carbon and oxygen, 1.4–1.6× on a few tenths of a millibarn
    to a few millibarns.
- **Trapped-electron dose behind thick shields from the production adjoint (fixed
  2026-12-25, issue #114).** `srtc mc3d`, `detector-report` and the viewer added a
  photon kerma to the electrons those photons set moving, which counted them
  twice, and single histories carried most of some runs. The sphere harness did
  not, so no suite saw it. The dose now follows the detector's own size
  (`detector_areal_g_cm2`; `mc3d::finite_detector`). Dose over Geant4, now gated by
  `adjoint_electron_deep_dose`:

  | shield | before, Si ball | 100 µm Si (`thin_detector_ae9.csv`) | Si ball (`shell_ae9`) |
  |---|---|---|---|
  | Al 2 mm | 1.02 | 0.97 | 0.95 |
  | Al 8 mm | 1.29 | 0.90 | 1.00 |
  | PE 20 mm | 2.52 | 0.93 | 0.96 |
  | Fe 1 mm | 0.98 | 1.00 | — |
  | Fe 5 mm | 2.54 | 0.98 | 0.93 |
  | Fe 10 mm | 1.96 | — | 0.97 |
  | W 2 mm | — | 1.02 | 1.37 |
  | W 5 mm | 2.47 | 1.05 | 1.37 |
  A ball that touches a tungsten wall reads 1.37 and is not gated: tungsten turns
  electrons back across an empty cavity many times, and a ball that fills it stops
  them, which a point cannot represent.
- **Angles after a collision, and proton scattering (fixed 2026-12-25, issues #38,
  #44, #117).** Found by following single histories in SRTC and Geant4
  (`scripts/single_history_physics.py`). (1) Clipping a negative Legendre series
  kept 0.65 of a proton transfer's forward peak and sent photon-made electrons 30%
  less forward than Geant4 at 0.5–3 MeV. (2) Negative moments read as zero, so
  photons that lose most of their energy no longer went back. (3) Protons left
  nuclear reactions straight ahead. (4) Proton Coulomb scattering went through a
  nuclear table entry: sideways spread 0.04–0.5 of Geant4, now 0.95–1.0 of
  Highland's. Point doses under isotropic protons moved by 0.3% or less. Against
  PHITS (`reference_phits_angular`), W bremsstrahlung goes from 0.2–0.8 to about
  0.7–1.2 and 1 GeV protons at 15° from nothing to 1.6 (1.0–1.1 of Geant4 since 2026-12-30). **Open:**
  nuclear elastic scattering, and photo-electrons 15–50% too forward below
  0.5 MeV (the stored moments).
- **Very thin shields — against Shield2Dose only.** Below roughly 0.5 mm aluminium,
  the 1D proton dose reads about **0.6× Shield2Dose at 0.1 mm**. Against OLTARIS with a
  matched input, geometry and thin-silicon dose it reads **1.00 at 0.1 g/cm²** (0.37 mm),
  so this is most likely the detector convention (SRTC's finite silicon slab, in which
  low-energy protons stop, against Shield2Dose's thin-detector response), not
  transport. Not yet proven against Shield2Dose itself.
  **Shield2Dose's geometry convention** (2026-11-28): the IRENE export's input
  (`350x350x53.{AP9,AE9}.input.txt`) says `DoseGeometry: Spherical4pi`,
  `DoseDetector: Silicon` — ShieldDose-2's small silicon detector at the centre of a
  solid aluminium sphere, i.e. a detector behind exactly R, the shell convention. Yet
  it tracks the *solid* (embedded-ball) Geant4 rows — G4/S2D 0.93–1.01 for protons,
  0.98–1.01 for electrons at 0.5–2 mm — and sits above the matching shell rows: AP9
  by 9–11% at 1–20 mm, AE9 by 18 / 26 / 49% at 1 / 2 / 3 mm (41% at 0.5 mm). OLTARIS,
  the primary reference, agrees with Geant4 to 1–4% for protons. So the 1D/S2D
  proton band (0.87–0.92 at 0.5–2 mm) is mostly Shield2Dose reading high: the same
  1D reads 0.95–0.98 of the shell Geant4 rows. `reference_dose_depth` keeps its
  Shield2Dose bands as a regression pin, annotated as such; no Shield2Dose data was
  changed.
- **Compound photon attenuation in the 1D stack — fixed 2026-11-25.** The
  pointwise photon table mixed elements by atom fraction on disjoint energy
  grids: polyethylene was 1.4–1.5x XCOM above 50 keV and its photoelectric ~0
  above 30 keV, so PE barely absorbed soft bremsstrahlung (deep PE electron dose
  2.3–3.6x Geant4). Any 1D result for a compound shield before that date carries
  it; single-element shields (Al, Fe, W, Si, Cu) were unaffected.
- **Electron dose behind tungsten, 1D forward solver.** **0.16** of Geant4 at
  0.5 mm and about **1.6×** at 2 mm (2026-11-27; was 2.1×). The figure published here until 2026-11-24,
  "0.07–0.09 at both depths", was measured against Geant4 rows generated with
  too few events — a handful of hits each, 2× and 20× too high. Use SRTC
  tungsten electron results qualitatively only.
- **Deep electron dose in production 3D adjoint runs — fixed 2026-12-24 (issue
  #114).** `srtc mc3d`, `detector-report`, the viewer and Python scored kerma for
  photons and then the same electrons again, reading up to **2.5×** Geant4 behind
  thick shields. The dose now stands for a detector of finite size and reads
  **0.85–1.03** of Geant4 behind PE 20, Al 2–8, Fe 1–10 and W 2–5 mm
  (`adjoint_electron_deep_dose`). A silicon ball filling a tungsten cavity reads
  1.37 and is not gated. The optional mesh estimator (`SRTC_ADJ_BREMS_MESH=1`,
  `ELECTRON_ADJOINT_CHMS_LOG.md` M12–M14) predates this and is no longer needed.
- **Deep bremsstrahlung dose behind iron read high.** With the estimator above
  the adjoint was **1.38–1.49** of Geant4 at 10 mm iron, and the 3D forward
  engine itself about 2× there. Since the Tsai emission angle (2026-12-06)
  the adjoint reads 0.80 ± 0.06 of the fresh 16-seed Geant4 shell row
  (PHITS 1.07 ± 0.10 of it).
- **A geometry fault fixed 2026-11-24 could affect earlier 3D results.** How
  often outside the validation spheres has not been measured; every gated
  suite passes unchanged with the fix. A particle clipping a region on a chord
  shorter than the 1e-10 cm surface tolerance kept that region's label and
  crossed what lay beyond as if it were that region. In the tungsten sphere it
  was one history in 30 000, each large enough to move the electron adjoint
  dose at 2 mm by an order of magnitude — the reason that point previously
  read anywhere from 0.7× to 18×.
- **Electron dose behind high-Z shields falls further short than behind
  aluminium** in the production 3D adjoint — at matched areal depth against the
  Geant4 forward sphere, copper **0.66–1.05** and tungsten **0.50** past
  1.9 g/cm², where aluminium reads 0.81–0.85 (2026-11-27; copper was 0.57–0.79 on
  aluminium-scaled stopping, and 0.77 Fe, 0.56 Cu, 0.38 W against the Geant4
  adjoint before the November electron changes).
- **Light fragments from GCR ions are under-produced; the deterministic engine
  makes none.** Since 2026-11-28 ion reactions in the 1D Monte Carlo use
  Geant4-generated tables (`data/reference/ion_frag`: cross sections, light
  products and projectile fragments), which fixed the old over-survival of heavy
  primaries (⁵⁶Fe 1.25 → 0.99 of OLTARIS at 20 g/cm² Al) and the missing light
  ions (²H / ³H / ³He 0.15 / 0.07 / 0.03 → 0.68 / 0.42 / 0.43). The light-ion
  flux is still short at depth, and ²⁸Si reads 0.84. The deterministic engine
  takes the new cross sections (its ⁵⁶Fe is 0.98–1.02 at every Al depth) but
  still discards the reaction products, so its light ions and GCR protons stay
  under-predicted (protons 0.79 at 20 g/cm²).
  Helium stopping is not the cause. Since 2026-11-28 α and ³He read the ASTAR
  alpha curve (³He at equal velocity) instead of 4·S_p(E/A), which was only
  0.5–0.7% high above the 10 MeV/n ion cut (1.4× high at 0.1 MeV/n, below it).
  Measured with `compare-oltaris-hi` (default seed, 20 000 histories) on the
  commit before and after, at 20 g/cm² Al: ⁴He 1.051 → 1.051, ²H / ³H / ³He
  0.697 / 0.455 / 0.468 → 0.698 / 0.456 / 0.475 — within run-to-run noise; the
  deterministic engine's ⁴He moved by < 3e-4 at every Al, Fe and W depth.
  (The 1.04 / 0.68 / 0.42 / 0.43 in the table were recorded at an earlier
  commit; the same build reads 1.05 / 0.70 / 0.46 / 0.47 today.)
- **Light ions in the 3D stack — helium added 2026-11-28 (multigroup schema 2),
  deuterons and tritons the same day (schema 3).** Alpha and ³He sources used to go
  into the proton block of the multigroup operator: a 100 MeV alpha pencil in Al
  reached R80 = 3.30 g/cm² (ASTAR CSDA 0.865) with a 30% high entrance dose; d, t
  and z > 2 sources rode the proton block too (a 100 MeV deuteron ranged like a
  100 MeV proton). Now (`tests/helium_3d.rs`, schema-3 library, 2026-11-28):
  R80 / CSDA = 1.004 (100 MeV α), 1.005 (400 MeV α), 1.004 (100 MeV ³He), 1.005
  (100 MeV d, PSTAR at equal E/A) and 1.008 (150 MeV t); the 1D MC reads 1.007 /
  1.009 / – / 1.012 / 1.012; depth-dose shape 3D / 1D at 0.5 R / 0.8 R within
  2–5%. z > 2 sources are refused by `srtc mc3d` and the viewer (use the 1D).
  - Distal tail behind the 400 MeV alpha Bragg peak (1.05–1.32 R, plateau-
    normalised, laterally integrated): 3D / 1D 0.64 / 0.68 / 0.66 (three seeds),
    was 0.1–0.3 before d / t had blocks. The remaining third is open.
  - Multiple scattering: a 400 MeV α through 1 mm Al and a 200 MeV d through
    2 mm leave with projected-angle rms 1.007 / 1.006 of the closed-form Highland
    θ₀ and lateral rms 0.988 / 0.991 of θ₀·x/√3 (before: no deflection at all).
  - p → α (JENDL-5 MF6 MT5 ≤ 200 MeV, Geant4 above): a 150 MeV proton pencil's
    alpha dose in Al is 0.96 of the library's α energy production. Forward only;
    on the PHITS 100 MeV proton cell (`reference_forward_3d`) it moves the 3D
    dose +1.2% (SRTC/PHITS 1.008 → 1.020; flux unchanged). Every 3D adjoint
    leaves it out (docs/adjoint-multigroup.md §4), so proton adjoint suites are
    bit-identical (truck gate median 1.030).
  - Adjoint: **since 2026-11-29 the 3D adjoint no longer transports light ions.**
    Their dose in every adjoint route is a 1D `Spherical4Pi` forward-MC
    dose-depth curve read at each ray's total areal density over a 4π ray fan
    (Al-equivalent; `src/mc3d/light_ion_curve.rs`, docs/ADJOINT_LIGHT_IONS_1D.md),
    flagged `light_ion_method = "1d_curve_sector"`. Gate: curve-sector vs FORWARD
    3D, 80–600 MeV alpha band, Al-shell sphere at 1 / 5 mm
    (`alpha_curve_sector_vs_forward_3d`) — band to be pinned after the first
    validation run. (The retired transported-adjoint gate read adj / fwd 0.955 /
    1.087 at 1 / 5 mm with 256 000 adjoint histories, the proton on the same band
    0.928 / 1.038.)
- **Deep proton dose — fixed 2026-11-25 through 200 mm, residual at 300 mm.**
  The 3D adjoint used to read AP9 dose behind a solid Al sphere at 1.13 / 1.54
  / 1.81 of Geant4 at 100 / 200 / 300 mm. Two faults:
  (1) the multigroup proton block modelled a nuclear non-elastic reaction as
  the proton surviving one group down, which the continuous slowing-down split
  then discarded — primaries were never removed, and the forward removed them
  only through the p→n production branch (none above ~210 MeV, 2–5x too fast
  below). Now a non-elastic reaction removes the primary and emits the
  evaluated (p,xp) secondaries, consistently in both modes; a 300 MeV pencil's
  primaries survive 24 g/cm² Al at 0.81 (expected ~0.79; was 0.96).
  (2) Adjoint hadron energy *jumps* — nuclear transfers and p↔n conversions —
  carried no energy-measure factor (**wrong, removed 2026-12-25**: it cancelled an
  older branching error and starved every secondary below 100 MeV; see
  `docs/adjoint-multigroup.md`, "Exact branching"), so a 1 MeV adjoint neutron converting to a
  300 MeV adjoint proton was over-weighted ~300x and the p→n→p lineage alone
  read 0.5–2.9 of the Geant4 dose. Now **1.05 / 1.13** at 100 / 200 mm
  (gated) and 1.64 at 300 mm (converged at 2.6e5 histories; pinned), where the
  p→n→p lineage still adds ~0.46 that the forward engine does not. Every
  previously validated band still passes; four comparisons moved >3%, all
  within band (W 10 mm adjoint 1.55→1.47, slab p100 mean energy 0.94→0.98).
  The 1D forward still reads 0.89 / 0.77 / 0.77 at these depths.
  **Resolved 2026-11-28: the 300 mm residual was the detector, not the
  lineage.** The reference's Si ball has radius R/10 — 10 / 20 / 30 mm of
  silicon at 100 / 200 / 300 mm — and the adjoint scored a thin 0.43 mm slab;
  protons that range out in a ball that size are diluted by its mass, and the
  deep spectrum is soft enough for that to be worth 13 / 35 / 74%. Re-run in
  the shell geometry (`shell_ap9/ap9_proton_deep.csv`, detector behind exactly
  R, ≤ 3% standard error) and scored in a Si slab of the ball's mean chord, the
  adjoint reads **0.96 / 0.95 / 1.04** and the 1D forward **0.97 / 0.96 / 1.09**
  at 100 / 200 / 300 mm (thin slab: 1.08 / 1.28 / 1.81 and 1.18 / 1.31 / 1.45).
  The 1D's old "deep deficit" was the solid sphere's embedded ball: 10% less
  aluminium in front of its detector. `reference_deep_proton` gates all three
  depths now.
  **Moved 2026-12-04 by the MF6 LAW=7 fix** (commit "MF6 LAW=7 spectra:
  integrate over the file's cosine grid, not its points"): the adjoint now reads
  **0.90 / 0.87 / 0.89** at 100 / 200 / 300 mm (seeds 1–4, sd ≤ 0.02), where
  the code just before read 0.97 / 0.99 / 1.08. A per-commit rebuild puts the
  whole shift on that one commit. The library's light-ion multiplicities are
  unchanged to 0.05%; their emission spectra are softer — the α energy
  produced by a 150 MeV proton in Al is 0.82× what it was, with the same number
  of alphas (`helium_3d`) — and the offset is flat with depth, as a change in
  what deposits at the detector would be, not growing along the path as a
  change in primary attenuation would. The thin-target deuteron fluence behind
  1 g/cm² Al moved from 4.4× to 3.0× Geant4 (`species_production`). Integrating
  over the cosine grid is the correct reading of LAW=7; whether JENDL-5's
  light-ion spectra or Geant4's evaporation is nearer the truth at 100 MeV is
  for a third reference to settle.
  Measurement caveat: before 2026-11-25 `detector-report` ignored `--seed`
  (every seed reproduced one stream), so no earlier spread through it was real.
- **Proton stopping in the 3D multigroup forward solver — the "100% escape"
  claim is retired (2026-11-25).** It was recorded in `CLAUDE.md` and
  `docs/VALIDATION_REFERENCE.md` §7 with no test behind it. Two gated measurements
  now contradict it: `reference_slab_spectra` runs a 100 MeV pencil through 30 mm
  of aluminium — 81% of the 37 mm CSDA range — and the 3D forward's transmitted
  mean energy reads **0.976** and its silicon deposit **1.010** of Geant4, which a
  solver whose protons escaped could not do; and the 3D forward AP9 dose behind
  a solid aluminium sphere reads 1.07–1.17 of Geant4 from 37 to 300 mm
  (`ap9_deep_forward_vs_adjoint` probe against `ap9_proton_deep`). The
  sphere-forward on-surface-birth defect fixed in PR #177 is the likely cause of
  the original observation.
- **Thin-geometry electron exit spectra.** The transport-corrected multigroup
  model is diffusion-limited, so electron leakage from geometry thinner than an
  electron range is under-predicted (~7× below PHITS for a 1 MeV photon source in
  a 0.1–2 cm Al sphere). A model limitation, not a defect; bulk dose-vs-depth is
  unaffected.
- **Secondary electrons behind thick shields are present but unquantified.**
  Beyond a primary's CSDA range the transmitted electron field is entirely
  secondary — brems photons penetrate far further than any electron and
  regenerate electrons throughout the shield, including at the exit face. That
  channel *was* being deleted outright: `spherical_4pi`'s exit correction charged
  every electron for the full stack thickness, including secondaries born a
  fraction of a millimetre from the exit, putting the transmitted flux 8500×
  below Geant4 while the photon field creating it agreed to within 2×. **That is
  fixed** (ratio 3.9e-5 → ~1.9e-2), and
  `electron_secondary_deep_shield::secondary_electrons_survive_beyond_the_primary_range`
  exists to catch its return. But that test is a **floor, not a band** — it
  requires the electron field to stay commensurate with the photon field
  producing it, and asserts nothing about accuracy. Deep secondary-electron
  spectral fidelity is therefore untested, not known-bad.
- **Secondary neutron magnitudes are uncertain to a factor of a few.** Production
  runs about 1.5–3.7× above Geant4 in the sphere geometry at these depths, while
  the 1D fast-neutron integral sits *below* OLTARIS (iron 0.77–0.84 to 100 mm; tungsten 0.8–0.9 shallow, 0.39 at 50 mm). The two
  references disagree in direction.
- **Deep straight-ahead iron over-produces 1–10 MeV neutrons.** Before the
  neutron-data fix (2026-12-03), n+Fe from 20 to 200 MeV had no evaluated
  product data: the MF6 MT5 extraction read protons only, and the neutron
  channel fell back to a synthetic "one neutron at 0.55 E" product. With
  evaluated MF6 for every channel, two-body elastic/inelastic kinematics and
  resolved resonances, the AP9 1D straight-ahead proton fold at the centre of
  the OLTARIS iron spheres reads, over seeds 1–4:
  - 197 g/cm² (250 mm): **0.77 ± 0.03** × OLTARIS. It was 0.67 ± 0.01 with the
    step-cap fix alone; Geant4 reads 0.72.
  - 394 g/cm² (500 mm): **0.69 ± 0.26** × OLTARIS. It was 0.30 ± 0.06; Geant4
    reads 0.33. One seed in four reads 1.07.

  The 500 mm fold is heavy-tailed. The neutron spectrum there is
  1.8× OLTARIS between 1 and 10 MeV, and 0.81× / 0.87× in the 10–100 MeV and
  above-100 MeV bands. Straight-ahead 1D transport keeps every secondary neutron
  on axis, so the 1–10 MeV neutrons that a 3D shield scatters out of the line of
  sight all stay in it and keep feeding the proton field at depth. This is a
  1D-geometry limitation, not a data error. It matters only beyond ~150 g/cm² of
  high-density metal, where the dose is already below 10⁻⁵ of the unshielded value.
  Known data items left open: the proton MT2 nuclear + interference term can go
  negative, TENDL proton MT50–91 labels, MF6 LAW 2 level
  angles, d / t / ³He /
  α from MT5 dropped in 1D, and resonance aliasing from index decimation.
- **3D neutron transport (fixed 2026-12-06).** Against PHITS (100 MeV
  neutrons through 10 cm of iron) the scattered neutron field read 0.17–0.72,
  photons 0.07–0.16 and protons 0.25–0.45. Causes, each fixed and gated:
  - the forward tracker clamped σ_s/σ_t to 1, deleting every (n,xn) neutron;
    applying the multiplicity before the weight window then cloned neutrons
    that never scattered;
  - a neutron's photon and proton products carried the neutron's own weight
    (same/(same+cross) of the operator);
  - below 20 MeV every non-elastic reaction moved the neutron one group down,
    (n,2n) emitted one neutron, n→γ was essentially absent and capture was one
    7 MeV line: the neutron block now collapses the same evaluated channel rows
    the pointwise library writes (two-body elastic and levels, MF6 per MT, MF6
    ZAP=0 photons with discrete and primary lines);
  - the lab mean cosine of forward-peaked elastic scattering was cut to about
    half (a clamped two-term CM reconstruction);
  - neutrons shared the 100-group proton mesh down to 1 keV; they now have
    260 groups to a Maxwellian thermal group, self-shielded (1/(E·Σ_t)) over
    the evaluation's own points instead of 32 aliased samples per group;
  - histories slowing down to thermal hit a 256-collision cap and a 1 keV
    secondary floor and were dropped;
  - a surface source lost about half its births to the point-on-surface test.
  10–200 keV read 1.3–1.6× PHITS behind iron until 2026-12-29, when the
  library gained σ_t inside each group (issue #31, below). Light ions made by
  neutrons above 20 MeV are transported since 2026-12-28; a 0.2 mm Si layer
  still reads 1.6–1.9× Geant4 for 100 MeV neutrons in `species_production`,
  and measurement sides with neither code (`neutron_light_ion_measurements`,
  issue #32). The thermal group has no upscatter or
  S(α,β); capture there uses a 293 K Maxwellian.
- **A run's answer depends on the job count.** Same seed and same job count is
  bit-identical, and the parallel path is schedule-independent — both pinned by
  `tests/reproducibility.rs`. But `TransportEngine::run` dispatches between a
  sequential arm that threads one RNG stream through all histories and a parallel
  arm that seeds per history from the flat index, so the two sample differently:
  0.8% apart in dose at 4000 histories. Since the job count defaults to the
  machine's own parallelism, reproducing a published SRTC number currently needs
  the core count of the machine that produced it. Unbiased either way, so this is
  a reproducibility defect rather than a physics error. Target test is `#[ignore]`d
  pending unification.

---

## What is NOT validated

Stated explicitly, because absence of a row above is easy to miss:

- The **neutron share** of an adjoint dose has no benchmark of its own: the Geant4
  rows are total dose. With neutrons on the total reads 1.04 / 1.06 / 1.16 of Geant4
  behind 100 / 200 / 300 mm of aluminium under AP9, 1.01 / 1.13 behind 200 / 500 mm of
  polyethylene, and 1.01 / 0.98 behind 50 g/cm² of aluminium / iron under a hard proton
  spectrum. Neutron *damage*, which is separable, reads 1.3–1.5 of FTFP_BERT, against a
  20% spread between Geant4's own nuclear models.
- **Protons above 2 GeV** are outside the 3D tables: a third of a cosmic-ray proton
  spectrum's fluence. Runs say so in their warnings.
- The built-in **NIEL** curves are order-of-magnitude reference data, not
  validated against SR-NIEL or OMERE. See `data/niel/README.md`.
- The `data/xs_sample/` **seed tables are not physics**. A library built from them
  alone is an engineering fixture; `srtc` prints an unmissable banner before
  transporting on one. See [`THIRD_PARTY.md`](../THIRD_PARTY.md).

---

## Reproducing any of this

```bash
# Build a real physics library first (seed tables are not physics)
./scripts/fetch_physics_data.sh

# The whole gated suite, exactly as CI runs it
./scripts/ci_run_tests.sh all

# One row at a time
cargo test --release --features geometry_3d --test reference_dose_depth
cargo test --release --features geometry_3d --test reference_adjoint_dose

# The known-gap targets, which are expected to fail until the gap closes
cargo test --release --features geometry_3d --test dose_depth_materials -- --ignored
```

Set `SRTC_REQUIRE_DATA=1` to turn every "skip: library unavailable" into a
failure — what CI does, so a green run cannot mean nothing ran.

Longer-form material: [`REFERENCE_CURVES.md`](REFERENCE_CURVES.md) (provenance
and band rationale), [`TEST_AUDIT.md`](TEST_AUDIT.md) (which tests hit production
transport rather than helpers), [`VALIDATION_REFERENCE.md`](VALIDATION_REFERENCE.md)
(the development log — eight months of findings, including superseded ones), and
[`geant4/GEANT4_PHYSICS.md`](../geant4/GEANT4_PHYSICS.md) (the reference physics
statement).
