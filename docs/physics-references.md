# Physics and Data References

This document describes the physics models implemented in SRTC-RS, their intended data
sources, and the references or conventions they follow. Where the implementation is a
placeholder or approximation, that is stated explicitly.

## Coordinate system and units

| Quantity | Unit |
|----------|------|
| Energy | MeV |
| Shield depth / path | g/cm² (areal density) |
| Linear thickness | cm (detector only, converted via ρ) |
| Stopping power | MeV·cm²/g (mass stopping power, dE/dx) |
| Cross section | barn (1 b = 10⁻²⁴ cm²) |
| Macroscopic cross section | cm²/g (per mass) |
| Dose | rad/day |
| Source spectrum | differential fluence per cm² per MeV per day (when `UNIT=PER_DAY_CM2_MEV`) |

## Supported particles

| Particle | Charge | Notes |
|----------|--------|-------|
| Proton | +1 | Primary validation particle |
| Neutron | 0 | Transported discretely; produced as secondary |
| Electron | −1 | Stopping from tables; integral spectrum supported |
| Photon | 0 | Neutral EM particle; attenuation and coupled electron production |
| Alpha | +2 | Light ion; Geant4 ion reaction tables. Own multigroup block in the 3D stack (schema 2) |
| He3 | +2 | Light ion; Geant4 ion reaction tables. Own multigroup block in the 3D stack (schema 2) |
| Deuteron, Triton | +1 | Light ions; Geant4 ion reaction tables. Own multigroup blocks in the 3D stack (schema 3; before that they rode the proton block as sources and were dropped as products) |
| Heavy ion `ion:Z:A` | +Z | 1D only: Geant4 ion reaction tables for one isotope of each Z = 3–28 (others use the same-Z table at equal E/A); analytic fallback beyond. The 3D stack refuses z > 2 sources |

## Supported materials

SRTC includes the 411-material PNNL Materials Compendium as a runtime material registry. Each
entry stores the compendium name, aliases, density, elemental weight/atom fractions, atom
densities, and effective composition values.

Common short aliases are preserved for existing decks: `AL`, `SI`, `SS`, `PE`, `FE`, `W`, and
`WATER`.

The compendium defines composition and density, not cross-section libraries. Every material's
tables are its own: stopping powers from `data/reference/stopping` (below), photon and nuclear
data mixed from its elements' evaluated files. A material the library does not contain is
refused (`PhysicsTables::require_material`), never substituted. Until 2026-11-27 such a
material took aluminium's tables scaled by Z/A.

---

## Continuous energy loss (electromagnetic)

### Model

Charged-particle transport uses **continuous slowing down** with tabulated mass stopping power:

```text
ΔE = (dE/dx)(E) × Δx
```

Steps are limited to a configurable fraction of the particle kinetic energy
(`transport.step_fraction`, default 0.03).

### Data sources

Stopping powers come from **`data/reference/stopping`**, written by `geant4/stopping_tables`
with Geant4's implementation of the databases below — ICRU 49 / PSTAR / ASTAR for hadrons,
ESTAR (Berger–Seltzer collision + Seltzer–Berger radiative) for electrons — for every element
Z = 1–98 and all 411 compendium materials (each matched to the Geant4 NIST material with its
measured mean excitation energy where one exists; `material_match.csv`). Within 1.5% of the
NIST curves for Al, Si, Fe and W over 1 keV – 2 GeV. A user-defined material is built from
its elements (Bragg additivity; electron collision stopping by the ESTAR compound method),
`srtc-data/src/stopping_db.rs`.

Helium ions read the material's own ASTAR alpha curve; another helium isotope reads it at
the same velocity, `S_He3(E) = S_α(E·m_α/m_He3)` (`PhysicsTables::helium_stopping_power`,
since 2026-11-28 — before that helium was `4·S_p(E/A)`, 1.4× high at 0.1 MeV/n in Si).
A material without an alpha curve is refused, never given a scaled proton curve. Ions with
z > 2 use the proton curve at equal velocity, `S_ion(E) = z²·S_p(E/A)`, so
`R_ion(E) = (A/z²)·R_p(E/A)` (bare-ion charge; high below ~1 MeV/n, where the ion is no
longer fully stripped).

| Library | Particles | Reference |
|---------|-----------|-----------|
| **NIST ESTAR** | Electrons | [NIST ESTAR database](https://physics.nist.gov/PhysRefData/Star/Text/ESTAR.html) |
| **NIST PSTAR** | Protons | [NIST PSTAR database](https://physics.nist.gov/PhysRefData/Star/Text/PSTAR.html) |
| **NIST ASTAR** | Alphas | [NIST ASTAR database](https://physics.nist.gov/PhysRefData/Star/Text/ASTAR.html) |
| **NIST XCOM** | Photons (validation reference) | [NIST XCOM database](https://physics.nist.gov/PhysRefData/Xcom/html/xcom1.html) |

A NIST text-export parser also exists — `src/data/nist.rs` (build-time: `srtc-data/src/nist.rs`) — normalizing exports to:

```text
particle, material, energy_MeV, collision_MeV_cm2_g,
radiative_or_nuclear_MeV_cm2_g, total_MeV_cm2_g, range_g_cm2
```

Runtime tables currently use the simplified legacy column `dEdx_MeV_cm2_g` (total stopping).

Electrons use the same continuous-slowing-down machinery and may emit bremsstrahlung photons
using an expected-value radiative-loss estimate. Each step's loss is split into collision and
radiative parts (`split_continuous_loss`) by the material's own radiative / total stopping
(`PhysicsTables::electron_radiative_fraction`). The library carries each material's radiative
stopping (`em_stopping.h5` `<id>/electron_radiative`) as the weight-fraction sum of its
elements' Seltzer–Berger radiative stopping — how ESTAR builds a compound — so it agrees with
ESTAR's radiative/total to within 2% for Al/Si/Fe/W at 25 keV – 1 GeV
(`tests/electron_radiative_split.rs`). Until 2026-12-02 it was Rossi's "800 rule"
r = (Z_eff + 1.2)·E/800 at the atom-averaged Z: +22% in Al at 1 MeV, −53% in W at 0.1 MeV,
and −36% / −29% in water / polyethylene at 10 MeV, whose mean Z (3.3 / 2.7) is not how
bremsstrahlung scales in a compound. The radiative part is emitted as one lower-weight photon per step, its energy sampled
log-uniformly between the photon cut and the electron energy (the Bethe–Heitler dN/dk ∝ 1/k
shape) with a weight that conserves the step's radiative energy. This improves thick-shield
photon buildup compared with rare emission roulette, but it is still not a detailed
bremsstrahlung angular or spectral law.

## Photon interactions

Photons use tabulated mass attenuation coefficients (`em_photon.h5`, built from the JENDL-5
photo-atomic sublibrary MF23 — photoelectric MT522, Compton MT504, pair MT516 — by
`build_photon_rows` in `srtc-data/src/evaluated.rs`; NIST XCOM is the validation reference,
`nist_photon_attenuation`) in:

```csv
material,energy_MeV,photoelectric_cm2_g,compton_cm2_g,pair_cm2_g,total_cm2_g
```

The transport samples an exponential attenuation path from `total_cm2_g`, then selects
photoelectric, Compton, or pair production in proportion to the partial coefficients. Pair
production is disabled below 1.022 MeV.

- **Compton** (`mechanisms/compton.rs`): the scattered fraction ε = E′/E is drawn from the
  free-electron Klein–Nishina distribution by the Butcher–Messel composition–rejection method
  (as in Geant4's `G4KleinNishinaCompton`); binding effects are neglected. The deterministic
  raytrace bins the same distribution exactly, from its closed-form antiderivative. Until
  2026-11-28 cosθ was uniform, which gave the recoil electron 1.3× too much energy at 1 MeV.
- **Pair** (`mechanisms/pair_production.rs`): two electrons share E − 1.022 MeV, and the
  positron's two 0.511 MeV annihilation photons are emitted at the vertex (positron range ≪
  0.511 MeV photon mean free path; in-flight annihilation neglected). Added 2026-11-28 to the
  1D forward MC, the deterministic raytrace and the multigroup (3D) stack, forward and
  adjoint. The multigroup library carries them as a production vector `2·Σ_pair` per photon
  group beside the transfer matrix (format 2), and the 3D tracker banks them as
  expected-value secondaries at each photon collision — back to back, isotropic, at the
  vertex — with the transposed column for adjoint photons in the 0.511 MeV group
  (`docs/adjoint-multigroup.md` §4, `docs/ADJOINT_FIX_STRATEGY.md` Phase 7).
- **Photon → electron in the multigroup (3D) stack**: the γ→e row holds the Compton recoil,
  the photo-electron and both pair leptons. The photo-electron leaves with the photon
  energy less the binding energy of the subshell that absorbed it, from the evaluation's
  own subshell photoionization sections (MF23 MT534–572, each with its edge energy).
  Since 2026-12-29 the K and L vacancies this leaves emit their fluorescence photons, the
  whole cascade included, as expected-value isotropic photons at the vertex
  (`fluorescence_gamma` in the library; line energies and yields from EADL,
  `srtc-data/src/multigroup/fluorescence_lines.csv`). The rest of the binding energy, the
  Auger electrons' share among it, is deposited on the spot (`photoelectric_binding`). Until
  2026-12-20 the electron carried the full photon energy, which in tungsten (K edge
  69.5 keV) over-read the dose photons deliver through a wall 3.6× at 150 keV
  (`tests/photon_wall_electrons_3d.rs`). Since
  2026-11-28 each forward photon collision banks one electron from that row at
  `w·cross/σ_t` (weight before implicit capture), so each channel's electrons carry their
  own rate, and the photon scores no local `E − E′` beside them — the electrons deposit it
  by transport. The forward electron's step dose is the energy its continuous-slowing-down
  step actually removed. Together these close the coupled energy budget: a monoenergetic
  photon or electron source in a large ball deposits + leaks E0 to ≤ 3.5% (photons, from
  group-representative energies) and 0.1% (electrons), where it read 0.71–2.05
  (`tests/photon_electron_production_3d.rs`).

Compound tables (since 2026-11-25) mix each element's mass cross section by its **weight
fraction**, Σ wᵢ σᵢ N_A / Aᵢ, after interpolating every element and channel onto the union of
their energy grids with log-log interpolation (`mix_element_curves`). Atom-fraction weighting
had put polyethylene's total 1.4–1.5× over XCOM above 50 keV; compounds are now weight-additive
to 0.2% over 1 keV–1 GeV (`docs/VALIDATION.md`). `PHOTON` names neutral EM secondaries in transport and
output tallies; it cannot be specified as a primary source in deck/TOML input.

### Interpolation

Stopping powers and cross sections use **log-energy, linear-value** interpolation between
tabulated points at run time (`interpolate_logx_linear_y` in `src/physics/interpolate.rs`,
re-exported from `src/physics/mod.rs`). The log-log interpolation above is build-time only.

CSDA ranges are not re-integrated per call: `PhysicsTables` builds one `RangeTable` per
(particle, material) stopping curve at load (50 points per decade from 1 keV, 4 trapezoids
each) with an exact inverse, `energy_after_g_cm2` = R⁻¹(R(E) − t). A multi-material stack
uses each layer's own table — including the 1D electron range correction behind a `LAYER`
stack, which until 2026-11-27 used the last layer's material for the whole stack, and the 1D
exit transmission of a secondary electron born inside the stack, which crosses the actual
layers between its birth point and the detector (`detector_side_tail`; until 2026-11-28 one
layer of the last layer's material). Ions with
z ≥ 2 integrate their scaled range directly. The deterministic raytrace builds its own
per-material range/removal tables once per run for every material in the scene.

### References

- Berger, M.J. et al., NIST stopping-power databases (ESTAR/PSTAR/ASTAR).
- ICRU Report 49 / 73 — stopping powers for protons and heavier charged particles (conceptual
  basis for PSTAR/ASTAR usage).

---

## Discrete nuclear reactions

### Model

Transport uses a **track-length / exponential collision** formulation in 1D:

1. Sample distance to next collision from total macroscopic cross section.
2. Compare with continuous step from energy loss.
3. On collision, select channel proportional to partial σ.
4. Emit secondaries for the channel (`spawn_products`,
   `src/physics/hadronic/tabulated/products.rs`).

Two ENDF MF6 refinements apply where the library carries them — currently the proton
non-elastic channel (MT5) and its neutron (p,xn) and secondary-proton (p,xp) products
(`build_mf6_yield_rows` / `build_mf6_spectrum_rows`, `srtc-data/src/evaluated.rs`):

- **Yield** y(E): the product is emitted with weight `parent_weight × y(E)` — a true,
  energy-dependent multiplicity that can exceed 1.
- **Emission spectrum**: the secondary energy is sampled from the MF6 LAW=7
  angle-integrated distribution at the incident energy.

Products without MF6 data fall back to the tabulated relative multiplicity (a weight-conserving
split) and

```text
E_secondary = max(E_min, f × E_projectile)
```

where `f` is the tabulated `energy_fraction` (placeholder, not a full ENDF law).

### Data sources

| Library | Projectiles | Targets | Reference |
|---------|-------------|---------|-----------|
| **JENDL-5** (default, ENDF/B-VIII.1 fallback) | p, n (to 200 MeV), photo-atomic, electro-atomic | ENDF-6 sublibraries | [JENDL](https://wwwndc.jaea.go.jp/ftpnd/jendl/) |
| **TENDL / TALYS**, JEFF-4.0 | selectable (`LibrarySelection`, `srtc-data/src/endf_catalog.rs`) | Evaluated ENDF-6 | [TENDL](https://tendl.imperial.ac.uk/) |
| **Geant4 11.4 tables** (`data/reference/hadron_he`) | p, n, 200 MeV – 10 GeV | Z = 1–92 | FTFP_BERT_EMZ: BGG / Glauber–Gribov σ_inel, Bertini cascade products |
| **Geant4 11.4 tables** (`data/reference/ion_frag`) | d, t, ³He, ⁴He, one isotope of each Z = 3–28; 10 MeV/n – 10 GeV/n | σ on Z = 1–92; products on H, C, O, Al, Fe, Cu, W, Pb (interpolated in A^(1/3)) | FTFP_BERT_EMZ: Glauber–Gribov σ, binary light-ion cascade / FTF products |

### Nuclear data above 200 MeV

The evaluated p and n sublibraries stop at 200 MeV. Above it `srtc-data/src/hadron_he.rs`
mixes the Geant4 tables into one `<projectile>_<material>_g4he` channel per material:
σ_inel atom-fraction mixed, and per reaction the multiplicity and dN/dE′ of n, p, d, t, ³He,
α and γ (Bertini, 4000 reactions per point). Values at 10 GeV continue flat above. The light
products carry 0.45–1.0 of the incident energy; the rest (binding, recoil and, above
~400 MeV, pions — not transported) is not followed. Before 2026-11-28 protons above
200 MeV fell back to the heavy-ion model and neutrons there did not interact.

### Ion reactions

`srtc-data/src/ion_frag.rs` writes one `<projectile>_<material>_g4ion` channel per projectile
and material: σ_inel, the multiplicity and spectrum of n, p, d, t, ³He, α and γ, and the yield
of every projectile-like fragment heavier than ⁴He. Spectra are in velocity ratio
x = (E′/A′)/(E/A) and scaled to the actual incident energy at sampling. The 1D MC samples the
light products independently and draws **one** heavy fragment per reaction, weighted by the
summed fragment yield (same mean counts, no fractional-track explosion). An isotope without a
table (a fragment such as ⁵³Mn) reads the same-Z table at equal energy per nucleon. Slow
target remnants (x ≤ 0.5) are not tabulated. The deterministic raytrace uses the same σ for
attenuation but discards the products (`RAYTRACE_DETERMINISTIC.md`).

### Light ions in the multigroup (3D) stack

Since 2026-11-28 `multigroup_coupled.h5` carries an alpha (⁴He) and a ³He block (schema 2)
and a deuteron and a triton block (schema 3) after the neutron block, built by
`srtc-data/src/multigroup/helium.rs` from the same databases the 1D stack reads:

| Quantity | Source | Notes |
|---|---|---|
| Group mesh | the proton mesh per nucleon | ⁴He bounds = 4 × proton bounds, ³He / t = 3 ×, d = 2 ×, stored in total kinetic energy (1 keV/n – 2 GeV/n in the shipped library) |
| Stopping, helium | ASTAR alpha curve (`data/reference/stopping`) | ³He at equal velocity, `S_He3(E) = S_α(E·m_α/m_He3)` — the 1D rule |
| Stopping, d / t | PSTAR proton curve | equal energy per nucleon, `S_d(E) = S_p(E/2)`, `S_t(E) = S_p(E/3)` (z = 1) — the 1D `ion_stopping_from_proton` rule |
| Slowing down | CSDA neighbour element `S/ΔE` | carried continuously at run time (`apply_proton_mg_csd`), floor A × 0.1 MeV |
| Nuclear removal | Geant4 ion σ_inel (`data/reference/ion_frag`) | atom-fraction mixed, 1/E group average; **zero below the tables' first point (10 MeV/n)** — the 1D holds that point flat, under its own 10 MeV/n ion cut; held flat to 1 keV/n in the multigroup it put sub-barrier reactions whose transposed production columns gave low-energy adjoint protons cross-block rates ~10³ × their collision rate (alpha adjoint n_eff ≈ 5 of 16 000). A 10 MeV/n α (d) has ≈ 0.5% (1%) reaction probability left in Al |
| Production | ion-table yields and velocity-ratio spectra | n, p, ⁴He, ³He, d, t and γ, each into its own block, x mapped to `E′ = x·(E/A)·A′` |
| Heavier fragments | ion-table `slow_remnant_energy_mev` (`nuclear_local_mev`) | the tables make no projectile-like fragment heavier than ⁴He for these projectiles; the slow (x ≤ 0.5) z ≥ 3 target remnants' kinetic energy per reaction (≈ 3–9 MeV on Al, 10 MeV/n – 1 GeV/n) is deposited at the reaction site; pions (`pion_energy_mev`, above ~400 MeV/n) are not, as in 1D |
| Multiple scattering | Highland (Lynch–Dahl form) | per CSD step the exact increment `θ₀²(x₁) − θ₀²(x₀)` (x = path since birth in X₀, from the range table, βcp at the step's mid energy), with the lateral offset drawn correlated to the angle (Fermi–Eyges moments), so the summed width is the Highland θ₀ and θ₀·x/√3 (`apply_highland_msc` in `track.rs`; validated in a thin slab to 1%) |
| Detector response | `PhysicsTables::stopping_power` | capped thin-detector response on the species' own stopping, plus the detector material's local nuclear kerma `σ_in·E_local` (the transpose of the forward remnant deposit; `MultigroupData::detector_response_in`) |

The ion tables carry no angles: products faster than half the projectile velocity (x ≥ 0.5)
get mean cosine 0.9, slower ones and photons are isotropic — the one non-database
approximation in the blocks. A light-ion source against a library without its block, and any
z > 2 source, is refused (`mc3d::coupled::require_species_range`), never transported in the
proton block as it was before.

**Range of the locally deposited remnants.** A slow remnant has x ≤ 0.5 by construction, and
the bulk of the energy is in the heavy residual nucleus (A ≈ 20–60 on Al–Fe) at ~0.1–0.3 MeV/u
— a few MeV, which ranges out in ≈ 3–6 µm of Al (SRIM-scale Mg/Na stopping ≈ 1 MeV/µm). Even a
light target fragment at the generous end (a 15 MeV ⁷Li) stops within ≈ 40 µm of Al. Every
geometry scale and tally voxel the 3D stack is used at (≥ 0.1 mm) is far larger, so local
deposition is exact to tally resolution.

**Proton → light ions (schema 3).** The proton block now emits α, ³He, d and t: the JENDL-5
proton MF6 MT5 products ZAP 2004 / 2003 / 1002 / 1003 (LAW 7, with emission cosines) up to the
evaluation top (200 MeV), the Geant4 `hadron_he` multiplicities and dN/dE′ above it (cosine of
the evaluation's top row). On Al-27 that is 0.22 / 0.44 / 0.40 α per non-elastic reaction at
20 / 100 / 180 MeV from JENDL-5 and 0.11 at 200 MeV from Geant4 (`hadron_he/yields.csv`) — the
two databases disagree by ~3.6× at the join, which the 1D stack inherits too. It is FORWARD
only: the adjoint leaves p → light-ion production out in every run (`mgxs::p_to_light_ion_in`;
docs/adjoint-multigroup.md §4 gives the reason and the forward size of what is omitted).
Neutron → light-ion production is NOT added (open).

Processors (build time, `srtc-data/src/`):

- `endf6.rs`, `endf.rs` — ENDF-6 MF/MT cross-section parsing
- `endf_mf6.rs` — MF6 product yields and LAW=7 emission spectra
- `endf_mf4.rs` — MF4 elastic angular distributions (mean cosine)
- `endf_catalog.rs`, `evaluated.rs` — per-element library resolution and per-material mixing
- `tendl.rs` — charged-particle channel extraction

Internal normalized schema:

```csv
projectile,target,energy_MeV,channel,sigma_barn
channel,product,multiplicity,energy_fraction
```

### Macroscopic conversion

```text
(Σ/ρ) [cm²/g] = σ [barn] × 10⁻²⁴ × N_A / A [g/mol]
```

### References

- ENDF-6 format: Cross Section Evaluation Working Group, ENDF-6 formats manual.
- Koning, A.J. et al., TENDL evaluated data (TALYS-based).
- Shibata, K. et al., JENDL-4.0/5.0 (neutron data).

### Current MVP limitations

- Secondary **energy** distributions and yields come from MF6 for the proton non-elastic
  products below 200 MeV and from the Geant4 tables for p/n above 200 MeV and for ions; every
  other evaluated-channel product uses fixed fractions and multiplicities.
  Secondary **angular** distributions are not used (the stack is 1D).
- No cascade/evaporation physics beyond tabulated products.
- `data/xs_sample/` is a **small fixture**, not production evaluated data.

---

## Analytic heavy-ion fallback

Only when no table covers a projectile/target pair (an ion beyond Z = 28, say) does the code
use the semi-empirical models in `src/physics/hadronic/heavy_ion/` via
`src/physics/hadronic/analytic/fallback.rs`.

### Total reaction cross section

Two models (Tripathi is the one the fallback uses):

**Tripathi-style transparency**

Geometric cross section with energy- and charge-dependent transparency term:

```text
R = 1.1 × (A_p^(1/3) + A_t^(1/3)) + T(E/A, Z_p, Z_t)
σ = π R²  (converted barn ← fm²)
```

**Kox-style transparency**

Alternative energy-dependent transparency for total reaction σ.

### Fragmentation (NUCFRG/EPAX-like placeholder)

`approximate_fragment_yields()` returns a small set of projectile-like fragments with
conservative yields for A > 4. This is **not** a validated NUCFRG or EPAX implementation; it
provides a modular hook for future replacement.

### References

- Tripathi, R.K., Cucinotta, F.A., Wilson, J.W. — total reaction cross sections for heavy
  ions (NASA Langley semi-empirical systematics).
- Kox, S. et al. — energy-dependent total reaction cross sections.
- NUCFRG: Wilson, J.W. et al. — fragment cross sections for heavy-ion transport.
- EPAX: Sümmerer, K., Blank, B. — empirical parameterization of projectile fragmentation.

---

## Source spectrum physics

### Differential form (`FORM=DIFFERENTIAL`)

Tabulated points define φ(E) in user units (typically `#/cm²/MeV/day`). Transport runs a
fixed number of histories in **each adjacent energy bin** and assigns each history a weight

```text
w = φ(E) × (bin Jacobian) / histories_per_bin
```

so the sum of weights in a bin estimates that bin's contribution to the external differential
spectrum integral. The dose tally uses that weighted sum directly (it is **not** divided again
by the total history count). Flux between points uses **log-linear interpolation** in energy.

### Integral form (`FORM=INTEGRAL`)

Tabulated points define cumulative integral flux I(E) (decreasing with energy). Adjacent
points are converted to differential bins:

```text
φ ≈ (I(E_i) - I(E_{i+1})) / (E_{i+1} - E_i)
```

assigned at the geometric mean energy of the interval. Supported for proton and electron
sources via the same deck/TOML fields.

### References

- OLTARIS/AP-8/AE-8 style orbit proton spectra (validation dataset in `test_spectrums/`).
- Standard Monte Carlo source sampling: Carter & Cashwell; analogous to MCNP/Geant4 differential
  source bin sampling.

---

## Electron geometry corrections

The transport remains 1D in areal depth, but `TRANSPORT GEOMETRY=` can apply an electron-only
angular/range correction after shield traversal:

- `STRAIGHT_AHEAD` keeps the legacy no-angle correction.
- `INFINITE_SLAB` approximates a finite planar shield response using Highland multiple scattering,
  a radiation-length estimate, and residual CSDA range.
- `SPHERICAL_4PI` applies the same Highland/range estimate and π/2 acceptance as
  `INFINITE_SLAB`, but blends correction strength with radiation depth: rising through ~1 mm Al,
  easing by ~3 mm, then reaching full strength by ~8 mm where thick-shield Shield2Dose curves match.

`INFINITE_SLAB` ramps its correction in linearly between 2% and 5% of a radiation length so thin
foils stay unmodified while mm-scale Al shields receive a partial correction.

Bremsstrahlung photons are transported through remaining shield with XCOM attenuation, then receive
an isotropic solid-angle factor at exit (`0.5` for `INFINITE_SLAB`, `0.35` for `SPHERICAL_4PI`) so
they are not counted at full 4π weight in the 1D detector line.

Detector scoring discards particles that escape the Si slab; they are not re-queued for another
detector pass (which previously inflated thick-shield photon dose).

`SEMI_INFINITE_SLAB` is not implemented as a dose-depth mode because it usually denotes a
half-space backscatter/albedo response, not transmission through a finite shield thickness.

## Detector response (dose)

### Charged particles

Energy deposited in the Si slab via the same stopping-power tables used in transport.

### Photons

Detector photon interactions are sampled from the detector material attenuation coefficients.
Photoelectric deposits all photon energy, Compton deposits a recoil fraction, and pair production
deposits kinetic energy above the rest-mass threshold.

### Neutrons

Interaction probability:

```text
P = 1 - exp(-(Σ/ρ) × x)
```

On interaction, deposit `0.2 × E` (engineering placeholder, not a full recoil/proton-production
model).

### Dose definition

```text
D = (dE_dep / m_detector) × 100   [rad]
```

per history, scaled to rad/day when source weights carry daily fluence units.

### References

- ICRU Report 57 — absorbed dose definitions.
- Si detector dosimetry in space: standard practice of scoring energy per unit mass in a
  sensitive volume; OLTARIS uses validated depth-dose curves for benchmark comparison.

---

## OLTARIS validation reference

OLTARIS (Online Tool for the Assessment of Radiation in Space) provides reference proton
dose-vs-depth in aluminum and transmitted spectra for a 350 km × 350 km × 53° orbit.

| Data | Location |
|------|----------|
| Dose vs depth | `test_spectrums/350x350x53deg_Dose_vs_Depth.csv` |
| Proton spectra | `test_spectrums/350kmx350kmx53deg_proton_*gcm2.csv` |

SRTC-RS compares:

- Dose at Si detector behind Al slab of varying areal thickness
- Peak energy of transmitted proton spectrum

OLTARIS includes nuclear physics and validated space-environment models; SRTC-RS MVP should
be expected to agree only approximately until production data and secondary models are complete.

Reference: [OLTARIS](https://oltaris.nasa.gov/) — NASA Langley space radiation tool.

---

## HZETRN lineage (design context)

SRTC-RS is **inspired by** 1D space transport codes such as HZETRN (NASA Langley deterministic
Boltzmann/single-set transport for GCR and SPE), but replaces deterministic multi-group
solution with **Monte Carlo sampling** from evaluated cross sections.

| Aspect | HZETRN-like | SRTC-RS MVP |
|--------|-------------|-------------|
| Geometry | 1D slab / shield depth | 1D layer stack in g/cm² |
| Nuclear data | Parameterized / multi-group | Tabulated σ + MC sampling |
| Secondaries | Built into deterministic solver | Explicit particle stack |
| Validation | Badhwar, CREME, etc. | OLTARIS Al/Si protons (initial) |

References:

- Wilson, J.W. et al., HZETRN documentation, NASA/TP series.
- Badhwar-O'Neill galactic cosmic ray model (environment context).

---

## Data pipeline references

The pipeline lives in the build-time crate `srtc-data/src/` (also reached through `srtc data`).
`src/data/` in the main crate holds thin wrappers and re-exports of it (`download.rs`,
`manifest.rs`, `pipeline.rs`), the runtime NIST/XCOM text readers (`nist.rs`, `xcom.rs`), and
older CSV-era modules (`endf.rs`, `tendl.rs`, `jendl.rs`, `normalize.rs`) that no production
path calls.

| Component | File | Purpose |
|-----------|------|---------|
| Manifest | `data/manifests/default.toml`, `srtc-data/src/manifest.rs` | Source URLs, cache paths |
| Download | `srtc-data/src/download.rs` | Fetch with optional SHA-256 check |
| NIST | `srtc-data/src/nist.rs` | ESTAR/PSTAR/ASTAR parsing |
| XCOM | `srtc-data/src/xcom.rs` | Photon attenuation parsing |
| ENDF | `srtc-data/src/endf6.rs`, `endf.rs`, `endf_mf4.rs`, `endf_mf6.rs` | MF/MT tables, MF4 angular, MF6 yields/spectra |
| Library selection | `srtc-data/src/endf_catalog.rs` | JENDL-5 / JEFF / ENDF-B / TENDL per element |
| Pointwise libraries | `srtc-data/src/evaluated.rs`, `srtc-data/src/hdf5/` | Per-material mixing; `hadronic.h5`, `em_*.h5` |
| Multigroup | `srtc-data/src/multigroup/` | `multigroup_coupled.h5` |

Large libraries stay in `data/cache/` (gitignored). Only manifests, fixtures, and schemas are
committed.

Fixtures for offline tests: `data/fixtures/`.
