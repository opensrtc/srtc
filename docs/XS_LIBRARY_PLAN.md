# Proper Cross-Section Library Construction — Plan

Status: **proposed** (2026-07-28). Prerequisite for trusting compendium-material
runs beyond the seven historically-validated materials.

## Motivation

The materials compendium now covers 412 materials over 67 distinct elements
(Z = 1–95), and `srtc` builds multigroup data on demand for any of them
(commits `18205ca`, `7eec2f0`). The cross sections backing those builds are
not correct for most of that range.

### Data granularity on disk

| Sublibrary | Granularity | Files (JENDL-5) |
|---|---|---|
| `n` | **isotopic only** — no A=0 natural evaluations | 796 |
| `p` | **isotopic only** — no A=0 natural evaluations | 240 |
| `e` | elemental (A=0) | 101 |
| `photo` | elemental (A=0) | 101 |

All 67 compendium elements resolve in all four sublibraries across the
JENDL-5 / JEFF-4.0 / ENDF-B-VIII.1 / TENDL-2025 cascade. The raw data is
present; the build does not use it correctly.

### Defect 1 — multigroup transports the lightest isotope as the element

`multigroup/mixing.rs` requests `catalog.resolve_zip(folder, element.z, 0)`.
No A=0 file exists for `n`/`p`, so `EndfCatalog::find_in_library`
(`endf_catalog.rs:150-155`) falls through to `candidates.first()` — the lowest
mass number present.

**47 of 67 compendium elements get the wrong isotope.** Representative picks:

| Element | MG picks | Reality |
|---|---|---|
| **Al** | **Al-26** | **natural Al is 100% Al-27; Al-26 is a cosmogenic radionuclide, t½ 717 kyr** |
| Fe | Fe-54 | 5.85% abundant; Fe-56 is 91.75% |
| Pb | Pb-200 | t½ 21 h — not naturally occurring |
| W | W-178 | t½ 21.6 d — not naturally occurring |
| Gd | Gd-146 | t½ 48 d — not naturally occurring |
| U | U-230 | t½ 20.8 d — not naturally occurring |
| Ti, Cr, Ni, Zn, Zr, Sn, Xe, Ba, Ta, Pt, Au, Hg, Bi, Th, Pu | lowest-A | mostly short-lived activation evaluations |

Those files are activation evaluations, not transport evaluations.

**Aluminium is the important case.** It is the most-used material in the entire
validation campaign (3D MG forward, adjoint, Shield2Dose and Geant4
comparisons), and the neutron multigroup block has been built from Al-26 — a
nuclide that does not occur in bulk matter. Natural Al is monoisotopic Al-27,
so this is a pure substitution error with no abundance subtlety to it.

Proton Al is correct by luck: JENDL-5 ships only `p_013-AL-27`, so the
lowest-mass fallback has just one candidate to pick. Proton Fe is not so lucky
— JENDL-5 has Fe-54/56/57/58 and the build takes Fe-54. Measured by
`srtc data xs-provenance --materials Al,Si,Fe,W`:

```text
sublibrary n                      sublibrary p
El      A_nat   MG   pointwise    El      A_nat   MG   pointwise
Al     26.982   26   27  <==      Al     26.982   27   27
Si     28.085   28   28           Si     28.085   28   28
Fe     55.845   54   56  <==      Fe     55.845   54   56  <==
W     183.840  178  184  <==      W     183.840  180  184  <==
```

`e` and `photo` resolve to A=0 for all four, as expected.

### Why existing validation cannot see either defect

The nine elements tabled in the multigroup mass table — H, C, N, O, Al, Si, Fe,
Cu, W, Pb — are almost exactly the historically validated material set. So
Defect 2 is invisible everywhere the suite currently looks, and only shows up
once the compendium is exercised. Defect 1 *is* visible in Al (Al-26) and Fe/W
(Fe-54, W-178) and is a live suspect for open items in
`docs/VALIDATION_REFERENCE.md`.

### Defect 2 — a second, wrong atomic-mass table in the multigroup path

`multigroup/mixing.rs:831` defines its own `element_atomic_mass` with nine
tabled elements (H, C, N, O, Al, Si, Fe, Cu, W, Pb) and a `2.0 * z` fallback.
It feeds `barn_to_cm2_g`:

```text
sigma[cm^2/g] = sigma_barn * 1e-24 * N_A / A
```

so the mass error propagates 1:1 into every macroscopic multigroup cross
section. Measured `A_used / A_true - 1` for the untabled elements:

| Band | Error in A | Direction of sigma error |
|---|---|---|
| Light (Li–Ca) | −1% to −13% | +1% to +15% |
| 3d/4d (Ti–Mo) | −8% to −13% | +9% to +15% |
| 5d/6p (Ta–Bi) | −19% to −21% | +23% to +26% |
| Actinides (Th–Am) | −22% to −23% | +28% to +30% |

`srtc-data/src/evaluated.rs:601` already carries the correct 99-element CIAAW
table, exported as `srtc_data::element_atomic_mass` and already consumed by
`src/damage/niel_calc.rs`. The multigroup path simply does not call it.

### Defect 3 — "dominant isotope" is also wrong in the 1D pointwise path

`evaluated.rs:354` uses `round(A_natural)` as the isotope hint. That lands on
non-natural nuclides (Ni-59, Tl-204, Ag-105, Eu-152, Se-79, Br-76, Zn-65,
Cu-64) or minor ones (Ge-73 at 7.7%, Zr-91 at 11%, Sn-119 at 8.6%, Ba-137 at
11%, Pb-207 at 22%, Mo-96 at 16%, Gd-157 at 15.7%). All of those evaluations
exist on disk, so the hint resolves to them silently.

Even a correct dominant-isotope pick discards physics that lives only in the
minor isotopes — B-10 (19.9% of natural B, carries essentially all of its
thermal absorption), Gd-155/157 (sigma ~1e5 b), Li-6 (n,alpha), Cd-113. With
the neutron adjoint pass live, those are the reactions that matter most.

### Defect 4 — no isotopic layer exists at all

No abundance table, no per-nuclide resolution, no way to express enrichment.
B4C with enriched B-10, borated polyethylene, depleted U, Li-6 targets and Gd
shields are all standard shielding materials that cannot currently be stated.

### Defect 5 — no caching, and the read set is about to multiply

`read_dat_from_zip` + `parse_mf3_sections` run inside the per-element loop of
`build_one_material`, with no cache, for every material. The `n` sublibrary is
4.2 GB. Going nuclide-resolved multiplies the read count by isotope
multiplicity (Sn 18 files, Xe 17, Gd 15, W 11, Pb 10). Without a nuclide-level
cache the full-compendium build becomes unusable.

### Defect 6 — failures are silent

`charged_hadron_group_xs` (`mixing.rs:669`) `continue`s past a missing
evaluation, dropping that element's contribution and quietly lowering the
macroscopic cross section. Nothing records which nuclide, library, or file
backed any material.

Measured across the compendium: **ten elements have no proton evaluation in
any of the four libraries** — Ne, S, La, Ce, Eu, Gd, Lu, Pt, Tl, Th — and
**114 of 412 materials (28%) contain at least one of them**. Sulfur alone
appears in 83 materials (asphalt, soils, propellants, sulfates). Their proton
reaction cross sections are silently absent today.

**Fixed 2026-12.** The count above was the *default* cascade (JENDL-5, then
ENDF/B-VIII.1), not all four libraries: TENDL-2025 has a proton evaluation for
every stable nuclide, and it now closes every cascade. Every element of every
material resolves to its full natural mixture, guarded by
`tests/xs_provenance.rs::every_element_resolves_its_full_natural_mixture`. The
1D pointwise build also stopped taking each element's most abundant isotope
alone (Defect 3): its MF3 cross sections and its MF6 MT5 yields and spectra are
now sums over every nuclide, the yields and spectra weighted by each nuclide's
own reaction rate.

---

## Plan

### Phase 0 — Instrument and pin (no physics change)

1. Add `srtc data xs-provenance`: for each material x particle, dump the
   nuclide / library / file / abundance actually used, plus the resulting
   group cross sections. Baseline it.
2. Snapshot `multigroup_coupled.h5` group cross sections for a witness set
   (Al, Si, Fe, W, Pb, polyethylene, water, one alloy, one tissue) so every
   later phase reports a **measured** delta.
3. Assert `mixing::element_atomic_mass == evaluated::element_atomic_mass` on
   the nine tabled Z, so Phase 1 is provably a pure widening.

**Exit:** a before/after harness exists; no numbers have moved.

### Phase 1 — Correct the scalar defects (small diff, large effect)

1. Delete `multigroup::mixing::element_atomic_mass`; use
   `srtc_data::element_atomic_mass` (99-element CIAAW). Closes Defect 2.
2. Stop `find_in_library` from returning the lowest-A file when A=0 is
   requested and no natural evaluation exists — return `None` and make callers
   state what they mean. Closes the mechanism behind Defect 1.
3. Replace the silent `continue` on a missing evaluation with a recorded,
   reported coverage gap. Closes Defect 6 for the build path.
4. Note: `parse_mass_number` fails on metastable names (`Ag-106M`) and buckets
   them at 999; make that explicit rather than incidental.

**Exit:** every mid/high-Z material moves by the tabulated mass correction;
the witness set diff matches prediction to within rounding.

### Phase 2 — Natural-abundance isotopic expansion (the core work)

Scope note: this touches `n` and `p` only. The `e` and `photo` sublibraries
are genuinely elemental evaluations and need nothing beyond the Phase 1 mass
fix.

1. **Abundance + mass table.** New `data/reference/isotopes.csv` (auditable,
   diffable, citable) loaded by a new `srtc-data/src/isotopes.rs`:
   `(Z, A, natural_atom_fraction, atomic_mass_amu)` for ~290 stable nuclides,
   IUPAC/CIAAW abundances and AME2020 masses. Self-check at load:
   `sum_i f_i * A_i` must reproduce the CIAAW standard atomic weight to
   < 0.1% for every element, else fail the build.
2. **Nuclide expansion in mixing.** An element fraction expands to a nuclide
   list; macroscopic mixing becomes

   ```text
   sigma_mass(E) = sum_i sum_j  atom_frac_i * abundance_ij
                                * sigma_ij(E) * 1e-24 * N_A / A_ij
   ```

   with the **nuclide's** mass in the conversion, not the element's.
3. **Availability policy.** Resolve each (sublibrary, Z, A) through the
   four-library cascade. If a naturally occurring isotope has no evaluation
   anywhere, renormalize the surviving abundances *and record it*. Track the
   covered abundance fraction per element; hard-fail below a threshold
   (proposed 95%) rather than silently under-predicting.
4. **Nuclide cache.** Key parsed tables (not raw text) by
   `(library, folder, Z, A)` in a concurrent map shared across the whole
   build. This is the difference between minutes and hours for 412 materials.
5. **Cross-block production.** `proton_neutron_production` and
   `neutron_proton_production` carry the same A=0 call and need the identical
   treatment — per-nuclide MF6 yields and LAW=7 spectra, abundance-weighted.

**Exit:** natural-element sigma_total for Fe, W, Pb reproduces a public
natural-element reference; full-compendium build wall time measured and
recorded.

### Phase 3 — Isotopic overrides and enrichment

1. Optional `data/compendium/material_isotopes.csv`
   `(material_id, z, a, atom_fraction)` overriding natural abundance for that
   element in that material. Same `SRTC_USER_MATERIALS_DIR` merge contract as
   `user_materials.csv`.
2. Viewer "New material..." builder gains an optional isotopics section.

**Exit:** B4C (enriched B-10), borated polyethylene, depleted U, Li-6 and Gd
shields are expressible and build.

### Phase 4 — Neutron completeness (decision points, not automatic work)

Isotopic resolution is only worth as much as the reaction coverage behind it.
Two questions to settle explicitly:

0. **Resonance reconstruction from MF2 — DONE.** See `srtc-data/src/endf_mf2.rs`.
   SLBW / MLBW / Reich-Moore reconstruction, added to the MF3 background (which
   is a *correction*, not a fallback — Fe-56's is negative). Covers 216 of the
   221 nuclides the resolver uses; LRF=7 and energy-dependent scattering radii
   are reported and fall back to MF3. Aluminium's 31 empty neutron groups
   (1-90 keV) are gone and its median neutron cross section doubled, 0.807 ->
   1.624 barn. Validated against the 2200 m/s capture cross sections: Al-27
   ratio 1.0000, Fe-56 ratio 1.0022. Pinned by
   `srtc-data/tests/resonance_reconstruction.rs`.
1. **Thermal.** The hadron mesh does not currently reach thermal (deferred
   thermal mesh, `project_neutron_adjoint`). JENDL-5 ships 63 TSL files
   (H in H2O, polyethylene, graphite, Al-27, Fe-56). Options: (a) extend the
   mesh to ~1e-5 eV with free-gas scattering, (b) wire S(alpha,beta) for the
   hydrogenous moderators. This is where B-10 and Gd isotopics actually pay
   off — without it, the isotopic build is correct but the payoff is muted.
2. **Resonance self-shielding.** Only meaningful after item 0. At ~100
   log-spaced groups, infinite-dilution 1/E collapse over-absorbs in resolved
   resonances for thick Fe/W. Options: Bondarenko f-factors, or narrow-resonance
   flux weighting per nuclide in place of 1/E.

### Phase 5 — Provenance and validation

1. **Provenance manifest** written alongside (or into) `multigroup_coupled.h5`:
   per material, the exact nuclide / library / file / checksum list plus
   abundance coverage. This is what makes a result defensible.
2. **Sharp physics checks** — cheap and unambiguous. Natural-element 2200 m/s
   absorption cross sections: B 767 b, Gd 49 700 b, Cd 2520 b, Li 70.5 b.
   These are impossible to hit without correct isotopics and impossible to
   fake; they fail loudly today.
3. **Cost regression** on full-compendium build wall time.

### The dose-depth gate (OLTARIS + Geant4)

Because natural abundance changes the transport cross sections themselves, the
primary acceptance evidence is **dose vs depth against both external
references**, measured at the same two points in the sequence so the mass fix
and the isotopic fix stay separately attributable:

> baseline (Phase 0) -> after Phase 1 (mass only) -> after Phase 2 (isotopics)

**Geant4** — `geant4/sphere_dose/reference/`, Geant4 11.4 `FTFP_BERT_EMZ`,
Spherical4Pi (solid sphere, central Si detector), the same geometry SRTC and
Shield2Dose use:

| Case | Particle | Why it is in the gate |
|---|---|---|
| `fe_w_curves/ap9_proton_fe.csv`, `_w.csv` | p | **Primary.** Fe/W are where the isotope substitution is largest (Fe-54, W-178) and the proton sublibrary is isotopic. |
| `fe_w_curves/ae9_electron_fe.csv`, `_w.csv` | e- | Electron block is elemental, so this isolates the **Phase 1 mass fix** — the `e` cross sections move only through `barn_to_cm2_g`. |
| `mono_p30/` | p | Clean 30 MeV Bragg peak, depth *shape* (absolute scale follows the one-line spectrum). Peak position is a sharp stopping/transport check. |
| `mono_e5/` | e- | Clean 5 MeV electron depth-dose, range ~10 mm. |
| `ap9_proton/`, `ae9_electron/` | p, e- | Al baseline — the Al-26 -> Al-27 correction lands here. |

Per-depth degraded spectra (`spectrum_<mm>mm.csv`, 64 log-E bins, track-length
flux, all secondary species) are compared alongside the dose, so a dose
agreement reached with a wrong spectral shape is caught.

**OLTARIS** — `srtc compare-oltaris` and the committed Fe sphere references
behind `tests/reference_oltaris_spectra.rs`. Neutron production in Fe is the
most isotope-sensitive quantity in the suite (Fe-54 vs Fe-56 differ
substantially in threshold reaction structure), so it is the sharpest OLTARIS
signal for Phase 2.

**Caveat carried into this gate:** `srtc_1d_fast_neutron_production_matches_oltaris_fe`
is **already failing on `main`** (Fe 5 mm 0.193, 50 mm 0.211 against a
0.55–1.05 band; reproduces to the digit on `main` with the same local data
library, so it predates this work). Its sibling `..._target_...` is ignored at
"~0.75x", so something dropped Fe fast-neutron production by ~3.5x
independently. That must be understood before the OLTARIS neutron number can be
read as evidence for or against isotopics — otherwise the isotopic change will
be credited or blamed for a pre-existing shift. Tracked separately.

4. **Regression sweep.** Re-run `adjoint_regression`, `reference_dose_depth`,
   `reference_adjoint_dose`, `reference_oltaris_spectra`,
   `reference_slab_spectra`, `neutron_adjoint`, `thin_cell_compare`,
   `bench_fom`. Re-band every pin that moves, recording the measured delta and
   its attribution.

---

## Regression protection: what is guarded, and what is not

Every fix above needs a check that fails if it is reverted. Current state:

| Fix | Guard | In CI |
|---|---|---|
| Nuclide resolution (Al-27, Fe-56, W-184) | `xs_provenance.rs` asserts exact mass numbers | yes |
| Full natural mixture for every element (no element dropped, no renormalization) | `xs_provenance.rs::every_element_resolves_its_full_natural_mixture` (needs the full ENDF store) | no (local ledger) |
| Isotope table correctness | `isotopes::validate` — abundances sum to 1 and reproduce the CIAAW standard atomic weight to 0.1% | yes (fast tier) |
| Single atomic-mass table | indirectly, via the NIST photon comparison | yes |
| Weight-fraction mixing, photon block | NIST XCOM at 1 MeV (external) **and** exact Bragg additivity vs elemental builds (internal) | yes |
| Fe/W multigroup transport | `reference_fe_w_dose_depth.rs` vs Geant4 | yes |
| Al multigroup transport | `reference_adjoint_dose.rs` vs Geant4 | yes |
| Undecimated grids into the collapse | `tab1_grid_fidelity.rs` — evaluated NP per MT, Fe-56 capture at 1.2 keV | yes |
| **Multigroup neutron transport** | **none — see the open section below** | **no** |

### Hadron mixing for compounds — closed

Phase 1.5 changed the **photon and hadron** blocks from atom- to weight-fraction
mixing. The photon half is pinned two ways (NIST XCOM, and exact Bragg
additivity). The hadron half initially had no coverage at all: every other test
touching that block uses a pure element — Al, Si, Fe, W — where atom and weight
fractions coincide (`a = w = 1`) and the conventions are indistinguishable by
construction.

The invariant could not be asserted on the *library*: measured Bragg-additivity
error in `sigma_total` for water is photon **0.0**, electron ~3%, hadron
**78% mean / 5.6x worst**, because the hadron `sigma_total` is dominated by the
CSD term that `generate.rs` fills per material from NIST stopping rather than
mixing from elements.

`srtc-data/tests/hadron_mixing_additivity.rs` asserts it one level down instead,
on what `proton_group_xs` / `neutron_group_xs` return — where `csda` is still
zero and the rest is directly mixed. Measured for water against pure H and
pure O:

| Quantity | Result |
|---|---|
| proton elastic | exact, 1.7e-15 over 100 groups |
| proton inelastic | exact, 8.9e-16 over 41 groups |
| neutron elastic | exact, 8.9e-16 over 100 groups |
| neutron capture | exact, 5.6e-16 over 100 groups |
| neutron inelastic | 88 of 100 groups exact (7.6e-12), 12 clamp-affected |

Neutron `inelastic` is derived as `max(total - elastic, 0)`, and that clamp is
non-linear: hydrogen has no inelastic neutron channel over most of the range, so
`total_H - elastic_H` sits at ~0 and dips slightly negative, which clamps to
zero in the pure-H build but is summed with oxygen's positive term *before*
clamping in the mixture. The 88 exact groups are asserted rather than the
quantity being skipped — a mixing regression deviates in every group, so the
exact count collapses instead of drifting.

The file also carries a **negative control**: mixing water by atom fraction
must break the invariant, measured at 4.47x. Without it, weakening the positive
assertions could go unnoticed.

## Open decisions

1. **Unify or not.** Should the 1D pointwise path (`evaluated.rs`) move onto
   the same nuclide resolver and abundance table as the multigroup path?
   Recommendation: yes — one resolver, one table, one provenance record.
   Otherwise Defect 3 persists and the two stacks disagree about what "Fe"
   means, which undermines every forward-vs-adjoint comparison.
2. **Thermal scope** (Phase 4.1) — in or out?
3. **Self-shielding** (Phase 4.2) — is infinite dilution acceptable for now?
4. **Abundance source format** — committed CSV under `data/reference/`
   (recommended: auditable, diffable) vs an embedded static table.

## Follow-up found during resonance work: MF3 interpolation law — CLOSED

`parse_mf3_sections` used to discard the TAB1 interpolation law, and consumers
interpolated linearly (`endf_mf2::interp`) or log-linear
(`mixing.rs::interp_loglin`). Neither is right for a sparse power-law segment.

Al-27's MF3 **capture** background is three points over eight decades —
`(1e-5, 5.4323)`, `(0.0253, 0.108955)`, `(1e3, 0.000309)` — and its first
segment has an ln-ln slope of **-0.4989**, i.e. the 1/v law to four figures.
Interpolating that linearly put 0.86 barn just below thermal where the truth is
0.24, and inflated reconstructed Al-27 thermal capture by 18%.

Both paths are fixed. `endf6::interp_tab1` implements the ENDF-102 laws
(1 histogram, 2 lin-lin, 3 lin-log, 4 log-lin, 5 log-log), falling back to
lin-lin where a law would need the log of a non-positive value — cross sections
contain zeros and backgrounds contain negatives. `XsTable` carries the law
alongside the points, `Tab1Section::table()` hands both to the caller, and
`mixing.rs` collapses through `XsTable::at()`, so `interp_loglin` is gone from
that file.

Audited 2026-07-29 on the MF2-augmented tables the collapse actually sees, over
the production hadron mesh (100 groups, 1 keV–2 GeV), counting only groups where
sigma exceeds 1% of its own channel peak. Declared law vs the old lin-log:

| Channel | Delta | Where |
|---|---|---|
| Al-27 n total | 27.0% | 28–33 keV |
| W-184 n total | 16.3% | 1.5–1.8 keV |
| Al-27 n capture | 13.8% | 4.9–5.7 keV |
| Fe-56 p elastic, W-184 p elastic | ~10% | ~1 MeV |
| Fe-56 n total / elastic / capture | 3.9 / 1.2 / 1.2% | 0.8–1.2 MeV |

Note what those numbers are *not*: the thermal 1/v segment above sits **below**
this mesh (`e_min_h` = 1e-3 MeV), so it cannot reach the multigroup library at
all. The gains are from resonance-region and MeV segments. The thermal case
still matters to the 1D pointwise path and to any future thermal mesh
(Phase 4.1).

One law gap remains, deliberately: `electron_endf` does not extract the TAB1
law, so `mixing.rs` tags the electron tables with an explicit lin-log marker
(`LIN_LOG`) reproducing the historical behaviour exactly. Measured exposure over
the electron mesh for Al/Fe/W — elastic ≤1.9%, bremsstrahlung ≤0.3%, `mu_bar`
≤0.1% (lin-log vs log-log). Those tables are dense (widest adjacent-energy ratio
1.26x elastic, 2.07x brems), which is why the missing law costs so little.
`mu_bar` is the thin one — 15–16 points with a 1509x gap at the bottom end — and
still moved only 0.4–0.7%. Reading the real law out of the electron sublibrary
is the remaining piece, and it is a small one.

## Follow-up found during that audit: the 400-point TAB1 cap — CLOSED

`subsample_tab1` thinned every MF3 table to 400 points (`endf6.rs`) **before**
anything interpolated it, by taking every `len/400`-th point. That manufactures
exactly the sparse segments the law fix above exists to survive, and it starves
the resonance mesh as well: `reconstruction_grid` feeds MF3 nodes into the grid
it reconstructs on (`endf_mf2.rs`), so thinning the background also coarsened
the reconstruction. Fe-56's assembled table dropped from 23 062 points to 4 588.

The mechanism is sharper than "the background got coarse". JENDL-5 Fe-56
declares NP = 19 349 for MT1, 19 004 for MT2, **435** for MT102 — so capture's
own table was barely clipped, yet it moved most. `augment_with_resonances`
builds its reconstruction grid from the **total** table's energies, so cutting
MT1 by 48x coarsened the reconstructed elastic and capture curves too.

Declared-law group values at cap = 400 against the uncapped grid:

| Channel | Worst group | Aggregate sum abs delta / sum | Detail |
|---|---|---|---|
| Fe-56 n capture | 380% | 28.1% | g98 (1.16–1.34 keV): 0.148 b capped vs 0.031 b |
| Fe-56 n total | 132% | 9.0% | g0 (1.7–2 GeV): 2.48 vs 1.07 b |
| Fe-56 n elastic | 120% | 6.2% | same group |
| Al-27 n elastic | 59% | 7.0% | 186–214 keV: 10.7 vs 6.7 b |
| Si-28 n total/elastic | 57% | 6.2 / 7.0% | ~1.5 MeV: 4.74 vs 3.01 b |

The capped values are biased **high**, consistent with coarse sampling smearing
narrow resonances. W-184 is unaffected — its MF3 tables are already under 400
points. Measured cost of lifting the cap on those four elements: 1.69 s /
166 MB uncapped against 1.70 s / 166 MB capped, i.e. nothing; parse and
reconstruction dominate, point storage does not register.

Fixed 2026-07-29. Parsing keeps every tabulated point; the budget moved to
where a point list becomes rows in a runtime HDF5 library
(`STORED_TAB1_POINTS`, applied in `evaluated.rs` for `hadronic.h5` and
`em_photon.h5`), which is what it was protecting in the first place. Same
function, same value, so all six pointwise libraries regenerate
**bit-identical** — the 1D continuous-energy path is provably untouched, and
whether 400 is the right budget *for that path* stays a separate question from
whether the build-time physics should have been decimated at all. Cost on the
identical `build-multigroup` command over 9 materials: 13.38 s / 988 MB before,
13.82 s / 974 MB after.

What moved in `multigroup_coupled.h5`, measured against a rebuild-vs-rebuild
noise floor of exactly zero across all 90 datasets:

| Block | Change |
|---|---|
| neutron | Iron 55% max / 15% mean over 73 of 100 groups; Al 37%, Si 34%, O 11%, water 8.8%, graphite 3.8%, PE 3.0% |
| neutron, W | **0.00%** — its MF3 tables were already under 400 points |
| proton | **0.00%** — every proton MF3 table is 40–100 points |
| photon | isolated groups: Al 26%, W 25%, Fe 17%, Si 14% max, means 0.1–0.4%; still matches XCOM |
| electron | unchanged — that block does not go through the TAB1 parser |

Guarded by `srtc-data/tests/tab1_grid_fidelity.rs` in the physics tier: evaluated
point counts per MT, Fe-56 capture in the 1.16–1.34 keV group (0.031 barn
faithful, banded 0.023–0.039, with a negative control below the 0.148 barn the
cap produced), and that storage thinning still thins.

## Open: the multigroup neutron block has no transport-level pin

The tier was green before and after the cap fix, and that is not the
endorsement it looks like. The fix changed multigroup **neutron** cross sections
by up to 55% for iron, and no test in the suite measures them:

- The 1D pins (`reference_oltaris_spectra`, `reference_dose_depth`,
  `reference_slab_spectra`) ride `hadronic.h5`, which is bit-identical by
  construction. The Fe fast-neutron ratio sat at 0.754 at 5 mm and 0.734 at
  50 mm both before and after — it *cannot* respond to this change.
- The 3D multigroup pins (`reference_fe_w_dose_depth`,
  `reference_adjoint_dose`, `deterministic_raytrace`) are proton- and
  electron-driven. Neutrons are a secondary channel there and no assertion
  isolates them.
- `tab1_grid_fidelity` and `resonance_reconstruction` pin the *library*, not
  what transport does with it.

So the neutron path from `multigroup_coupled.h5` through 3D MC is currently
unpinned end to end, which is uncomfortably close to the known neutron-driven
Fe 3D dose deficit (see `project_neutron_fe_sphere` and
`VALIDATION_REFERENCE.md` §7). Anything that moves the neutron block — this
fix, thermal scope (Phase 4.1), self-shielding (Phase 4.2), a library swap —
lands unmeasured.

What would close it, cheapest first:

1. **Group-XS pin** (hours). Assert a handful of Fe/Al neutron `sigma_total`
   and capture groups in the built library against values derived from the
   evaluation. Catches library regressions, says nothing about transport.
2. **Forward neutron-spectrum harness** (already listed as pending in
   `project_neutron_fe_sphere`). Fe sphere, 3D MG forward, exit neutron
   spectrum against the committed Geant4 or OLTARIS reference. This is the one
   that would have caught a 55% cross-section change.
3. **Neutron dose-depth arm** in `reference_fe_w_dose_depth`, so the neutron
   contribution is asserted separately rather than buried in a total.

Recommendation: 2, and treat 1 as a stopgap if the harness slips. Until one of
them exists, changes to the neutron block should carry their own before/after
measurement in the commit message, as this one does.
