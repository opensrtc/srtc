# Light-ion and heavy-ion nuclear reactions

Inelastic cross sections, light-product spectra and projectile-fragment
yields for SRTC's 1D ion transport. `srtc-data` (`src/ion_frag.rs`) builds one
`<projectile>_<material>_g4ion` channel per projectile and material in
`hadronic.h5`; the runtime samples light products independently and draws
one heavy fragment per reaction (`spawn_products`).

Before this the 1D ion model was a placeholder: an ad-hoc cross section, a
fixed 0.75 leading fragment + 0.15 α + 0.10 p per reaction, and every light
ion (d, t, ³He, ⁴He) absorbed outright. It made no ²H, ³H or ³He, so the GCR
light-ion flux behind aluminium read 0.03–0.15 of OLTARIS at 20 g/cm².

Projectiles: d, t, ³He, ⁴He and the principal GCR isotope of each Z = 3–28
(⁷Li ⁹Be ¹¹B ¹²C ¹⁴N ¹⁶O ¹⁹F ²⁰Ne ²³Na ²⁴Mg ²⁷Al ²⁸Si ³¹P ³²S ³⁵Cl ⁴⁰Ar ³⁹K
⁴⁰Ca ⁴⁵Sc ⁴⁸Ti ⁵¹V ⁵²Cr ⁵⁵Mn ⁵⁶Fe ⁵⁹Co ⁵⁸Ni). Any other isotope reads the
same-Z table at equal energy per nucleon. Energy grid: 10 MeV/n – 10 GeV/n,
16 log points; values continue flat above.

| file | contents |
|---|---|
| `xs.csv` | inelastic cross section per atom [barn] on every element Z = 1–92 |
| `yields.csv` | per reaction on each target element: multiplicity and mean velocity ratio of n, p, d, t, he3, alpha, photon; `pion_energy_mev` and `slow_remnant_energy_mev` rows give the untransported energy |
| `spectra.csv` | dN/dx per reaction, x = (E′/A′)/(E/A) (photon: E′/(E/A)), 60 log bins 10⁻⁴ – 10, space-separated |
| `frags.csv` | yield and mean x of each projectile-like fragment (x > 0.5) heavier than ⁴He, as `ion:Z:A` |

Target elements for the product tables: H, C, O, Al, Fe, Cu, W, Pb; any other
element is interpolated between the two that bracket it in A^(1/3).
Slow target remnants (x ≤ 0.5, Z ≥ 3) are not tabulated: they range out
where they are made.

## Generation

Geant4 11.4, FTFP_BERT_EMZ. Cross sections from the inelastic process's
data set (Glauber–Gribov nucleus–nucleus); products from the model it selects
(binary light-ion cascade / FTF), called directly on a target nucleus sampled
from the element's natural isotopes. 2000 reactions per point for d/t/³He/α,
1000 to A = 20, 600 above.

```
cmake -S geant4/ion_tables -B geant4/ion_tables/build && make -C geant4/ion_tables/build
source <geant4>/bin/geant4.sh
geant4/ion_tables/build/ion_tables <out> <Z> <A> <events>    # per projectile
python3 geant4/ion_tables/merge.py <out>
```
