# SRTC 1D forward vs OLTARIS vs Geant4 — one input, one geometry

OLTARIS is the primary reference. All three codes take OLTARIS's own 350 km × 53°
trapped-proton spectrum at 0 g/cm² (`test_spectrums/350kmx350kmx53deg_proton_0gcm2.csv`),
unchanged, in OLTARIS's geometry convention: straight-ahead through an aluminium slab.

```bash
python3 tests/comparisons/oltaris_3way/run_3way.py            # g4, srtc, compare
python3 tests/comparisons/oltaris_3way/run_3way.py --steps compare
```

1. **Source check at 0 g/cm².** Each code's transported spectrum against the input
   table: SRTC 0.999, Geant4 0.997 (median over bins). Source sampling is equivalent.
2. **Transmitted proton spectra** at OLTARIS's ten depths, 0.1–100 g/cm².
3. **Dose** = each spectrum folded with one thin-silicon response, Σ Φ(E)·S_Si(E)
   (stopping from `data/reference/stopping`). This is OLTARIS's convention: the fold of
   its own spectra reproduces its published dose (`350x350x53deg_Dose_vs_Depth.csv`) to 2–4%.

Geant4 (`geant4/sphere_dose`, `GEOMETRY=box`): normal-incidence pencil on a slab 10 m
wide (`SLAB_LATERAL_MM=10000`, so nothing leaks out the sides), track length in a 0.1 µm Si
plane (a thicker detector shields itself at low energy), spectrum tally to 10 GeV in 128
bins (`SPEC_EMAX_MEV=10000`, `SPEC_NBINS=128`; the default 100 MeV piles everything above
into its last bin). The **full** input spectrum is launched at every depth with
`SOURCE_SAMPLING=loguniform`: energies drawn log-uniformly over the table, each primary
weighted by φ(E)·E·ln(E_max/E_min)/Φ, which restores the spectrum without truncating any
part of it — the deep-penetrating high-energy tail gets as many histories as the soft
bulk, and the secondaries of every primary are kept. (Until 2026-11-28 Geant4 at depth
launched only protons whose CSDA range exceeded 0.9 × depth on a 200 mm slab; that dropped
the secondaries of the excluded protons and biased Geant4 low at depth, 0.91 of OLTARIS at
100 g/cm², against 1.01 now.) `run_3way_spheres.py` uses the same mode for the
Fe / W sphere series (`comparison_spheres.csv`).

Result (`comparison.csv`, ratios of the folded doses): SRTC 1D ÷ OLTARIS is 1.01–1.07
from 0.1 to 50 g/cm², and Geant4 ÷ OLTARIS 1.01–1.04 at every depth; the current
figures, and the Fe / W sphere ratios, are in [docs/VALIDATION.md](../../../docs/VALIDATION.md).
The old SRTC deep deficit (0.83 at 50, 0.50 at 100 g/cm²) was the 1D engine's
above-200 MeV proton fallback, replaced on 2026-11-28 by Geant4 proton/neutron tables
(`data/reference/hadron_he`).

`work/` holds each code's raw output, so `--steps compare` reruns without Geant4.
