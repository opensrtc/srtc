# High-energy proton and neutron nuclear data (above 200 MeV)

The JENDL-5 (and ENDF/B, TENDL) proton and neutron sublibraries stop at
200 MeV. This directory supplies the region above, for p and n on every
element Z = 1–92, from 150 MeV to 10 GeV. `srtc-data` (`src/hadron_he.rs`)
mixes it into one `<projectile>_<material>_g4he` channel per material,
starting just above 200 MeV, in `hadronic.h5`. Above 10 GeV the 10 GeV
values continue flat.

Before this existed the 1D engine fell back above 200 MeV to the heavy-ion
model (Tripathi σ, 10–40% high for nucleons, with abrasion fragmentation that
absorbs the nucleon and emits no fast secondaries) and neutrons above 200 MeV
had no interactions at all. That was the root cause of the 1D deep-proton
deficit against OLTARIS (0.50 at 100 g/cm² Al).

| file | contents |
|---|---|
| `xs.csv` | inelastic cross section per atom [barn] |
| `yields.csv` | mean multiplicity and mean kinetic energy per inelastic reaction of n, p, d, t, he3, alpha, gamma; `pion` and `other` (residual nuclei) rows give the untransported energy budget |
| `spectra.csv` | per product, dN/dE′ per reaction [1/MeV] on 50 log bins, 0.1 MeV – 10 GeV (10 per decade), space-separated |
| `cosines.csv` | mean lab cosine of the products in each `spectra.csv` bin, from the same reactions (issue #44) |

Incident grid: 150 MeV, then 200 MeV – 10 GeV in 24 log steps.

## Generation

Geant4 11.4, physics list FTFP_BERT_EMZ (the list every Geant4 reference in
this repository uses). Cross sections from the inelastic process's registered
data set (BGG / Glauber–Gribov); products from the model that process selects
(Bertini cascade below ~12 GeV), called directly on a nucleus sampled from the
element's natural isotopes, 4000 reactions per point.

```
cmake -S geant4/hadron_tables -B geant4/hadron_tables/build && make -C geant4/hadron_tables/build
source <geant4>/bin/geant4.sh
seq 92 -1 1 | xargs -P 46 -I{} geant4/hadron_tables/build/hadron_tables <out> {} {} 4000
python3 geant4/hadron_tables/merge.py <out>
```

Checks (`cargo test -p srtc-data hadron_he`): p + Al σ joins JENDL-5 at
200 MeV (0.404 vs 0.407 b) and reaches the measured ~0.455 b at 1 GeV; the
light products carry 0.45–1.0 of the incident energy (the rest is binding,
recoil and, above ~400 MeV, pions — about 10% at 1 GeV — which the 1D engine
does not transport).
