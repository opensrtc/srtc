# Phase 0 baseline — before any cross-section change

Commit: `047a698` (branch `feat/isotopic-xs`), 2026-07-28.
Data library: `data/processed/jendl-5` (rebuilt 2026-07-26).

Everything below is measured **before** the Phase 1 mass fix and the Phase 2
isotopic expansion, so both can be attributed separately. See
`docs/XS_LIBRARY_PLAN.md`.

## Which path each defect actually reaches

This is the part that decides which comparison can see which fix. The two
transport stacks read different libraries and resolve nuclides differently:

| Path | Library | Nuclide resolution | Defects present |
|---|---|---|---|
| 1D continuous-energy forward | `hadronic.h5` (pointwise) | rounded-mass hint -> dominant isotope | Defect 3 only |
| 3D multigroup forward | `multigroup_coupled.h5` | `A = 0` -> **lowest mass number** | Defects 1 + 2 |
| 3D adjoint | `multigroup_coupled.h5` (transpose) | same as above | Defects 1 + 2 |

Consequences for the gate:

- The committed Fe/W Geant4 curves (`geant4/sphere_dose/reference/fe_w_curves/`)
  were produced with `dose-depth-curve --material FE|W`, which is **1D CE**.
  They therefore do **not** exercise the Al-26 / Fe-54 multigroup defect at
  all. They only move under Phase 2 if the pointwise path is unified onto the
  same resolver (open decision 1 in the plan).
- The isotope-sensitive gate must run on the **3D MG / adjoint** side.
  `tests/reference_adjoint_dose.rs` covers that today, but only for **Al**.
- **Aluminium is a weak probe of Defect 1.** Proton Al already resolves Al-27
  (JENDL-5 ships only that one), and `e`/`photo` are elemental. The Al-26
  substitution reaches the **neutron block only**, so Al proton/electron
  dose-depth should barely move under Phase 1. That makes Al a useful control,
  not the headline case.
- **Fe and W are the headline cases**: both the `n` and `p` sides resolve wrong
  nuclides (Fe-54 on both; W-178 for `n`, W-180 for `p`), so proton dose in
  Fe/W through the multigroup path is where Phase 2 should show up.

**Gap to close:** there is no 3D-MG Fe/W dose-depth harness. `dose-depth-curve`
is 1D-forward only. Building one is a prerequisite for the Fe/W arm of the
gate.

## 3D adjoint vs Geant4 — Al (multigroup path, isotope-sensitive)

`cargo test --release --features geometry_3d --test reference_adjoint_dose`

| Test | Particle | Depth | SRTC adj | Geant4 | Ratio | Band |
|---|---|---|---|---|---|---|
| electron_shallow_target | e- | 1.0 mm | 3.5579e2 | 3.0945e2 | **1.150** | 0.850–1.400 |
| electron_pinned | e- | 1.0 mm | 3.7865e2 | 3.0945e2 | **1.224** | 0.900–1.400 |
| electron_pinned | e- | 10.0 mm | 3.8410e-2 | 6.5845e-2 | **0.583** | 0.400–1.600 |
| electron_deep_pinned_converged | e- | 10.0 mm | 4.4220e-2 | 6.5845e-2 | **0.672** | 0.600–1.100 |
| proton_pinned | p | 1.0 mm | 4.3250e0 | 5.2068e0 | **0.831** | 0.700–1.150 |
| proton_pinned | p | 10.0 mm | 9.9594e-1 | 1.0269e0 | **0.970** | 0.750–1.200 |
| proton_target | p | 1.0 mm | 4.5224e0 | 5.2068e0 | **0.869** | 0.800–1.250 |
| proton_target | p | 10.0 mm | 9.8232e-1 | 1.0269e0 | **0.957** | 0.800–1.250 |

`srtc_3d_adjoint_electron_deep_target_vs_geant4` remains ignored (mean 0.79,
seeds 0.67–0.94, 3/5 inside).

## 1D CE vs Geant4 — Fe / W (pointwise path, NOT isotope-sensitive today)

From `docs/VALIDATION_REFERENCE.md`, measured 2026-07-15. Carried here as the
comparison baseline; these should be **unchanged** by Phase 1 and by Phase 2
unless the pointwise path is unified.

AP9 protons, ratio SRTC/G4: Fe 0.77 / 0.68 / 0.85 / 1.15 / 1.03 and
W 0.79 / 0.61 / 0.58 / 0.81 / 1.55 at 0.5 / 1 / 2 / 5 / 10 mm.

AE9 electrons, ratio SRTC/G4: Fe 1.58 / 2.68 / 0.97 / — / 0.87 and
W 2.47 / — / **0.05** / — / — (G4 "hole" rows scored zero events; the W 2 mm
0.05 is the known high-Z brems buildup gap).

## OLTARIS

`tests/reference_oltaris_spectra.rs::srtc_1d_fast_neutron_production_matches_oltaris_fe`
is **failing on `main` before this work starts**:

```
Fe  5 mm (3.94 g/cm2): fast(>1MeV) SRTC/OLTARIS = 0.193 (band 0.55-1.05)
Fe 50 mm (39.37 g/cm2): fast(>1MeV) SRTC/OLTARIS = 0.211 (band 0.50-1.00)
```

Reproduces to the digit on `main` with the identical local data library, so it
predates PR #167 / #168. The sibling `..._target_...` test is ignored at
"~0.75x", so Fe fast-neutron production dropped by roughly 3.5x at some earlier
point. **This must be understood before the OLTARIS neutron number can be read
as evidence about isotopics** — otherwise Phase 2 gets credited or blamed for a
pre-existing shift. Tracked as its own item.

## Phase 1 result (measured 2026-07-28)

Unified resolver + single atomic-mass table. Nuclide picks now:

```
        n            p
Al   26 -> 27     27 -> 27
Si   28 -> 28     28 -> 28     (control: unchanged, was already correct)
Fe   54 -> 56     54 -> 56
W   178 -> 184   180 -> 184
```

Multigroup cross-section change, mean |new/old − 1| over all groups:

| Material | sigma_total | sigma_transport |
|---|---|---|
| Al | 0.069 | 0.069 |
| Fe | 0.096 | 0.097 |
| W | 0.018 | 0.018 |
| **Si** | **0 (bit-identical)** | **0** |

Si being bit-identical is the control working as designed: Si-28 was already
the correct pick and silicon's mass was one of the nine in the old table, so
neither defect touched it.

3D adjoint vs Geant4 (Al) — baseline -> Phase 1:

| Case | Baseline | Phase 1 |
|---|---|---|
| e- 1 mm (shallow_target / pinned) | 1.150 / 1.224 | 1.150 / 1.224 |
| e- 10 mm (pinned / deep_converged) | 0.583 / 0.672 | 0.639 / 0.660 |
| p 1 mm (pinned / target) | 0.831 / 0.869 | 0.831 / 0.869 |
| p 10 mm (pinned / target) | 0.970 / 0.957 | 0.970 / 0.957 |

Al is essentially unmoved, which is what the sensitivity map predicted: proton
Al already resolved Al-27 and `e`/`photo` are elemental, so Al-26 only ever
reached the neutron block. The deep-electron pair (0.583 -> 0.639, 0.672 ->
0.660) moves within seed-to-seed spread and should not be over-read.

Full physics tier: all green except the pre-existing OLTARIS Fe test, which is
**unchanged at 0.193 / 0.211** — Phase 1 neither fixed nor worsened it,
confirming that failure is not nuclide-selection related (the 1D pointwise path
already resolved Fe-56).

**Still outstanding for a real verdict:** Fe and W move by 1.8–9.7% in the
multigroup cross sections, but nothing exercises them through the 3D MG path
against Geant4. The Fe/W dose-depth harness remains the gap.

## Phase 2 result (measured 2026-07-28)

Full natural-abundance mixtures for `n` and `p`.

Nuclide counts: **neutron 221 nuclides over 67 elements, 100% abundance
coverage everywhere**. Proton 175 nuclides, with four elements partially
covered and reported at build time:

| Element | p coverage | Missing |
|---|---|---|
| B | 19.90% | B-11 (80.1%) |
| Cd | 26.18% | Cd-114, 112, 113, 116, 106 |
| Ba | 28.30% | Ba-138 (71.7%) |
| Te | 58.85% | Te-130, 125 |

Boron is the one to watch: only B-10 has a proton evaluation, so 80% of natural
boron's proton reactions are renormalized onto the wrong nucleus. That matters
for borated shielding.

Multigroup change, Phase 1 -> Phase 2 (mean / max relative):

| Material | sigma_total |
|---|---|
| **Al** | **0 (bit-identical — monoisotopic, the control)** |
| Si | 0.007 / 0.078 |
| Fe | 0.015 / 0.290 |
| Water | 0.0001 / 0.0016 |
| Polyethylene | 0.0001 / 0.0012 |
| W | see below |

Aluminium is bit-identical because natural Al is 100% Al-27 — there is no
mixture to form. That is the cleanest possible control on the change.

**Tungsten's neutron block had eight holes, now filled.** The apparent
"2.4e6 mean relative change" is an artifact of dividing by near-zero: W had 8
of 100 neutron groups sitting below 1e-3 barn (one read 5.99e-11 cm^2/g ~ 2e-8
barn, physically absurd) where the mixture now gives 1.33e-2 cm^2/g ~ 4 barn.
Median is unchanged (6.23 -> 6.20 barn), so the bulk is stable and only the
holes moved. Single-isotope W-184 left gaps its siblings fill.

Dose-depth gates: **unchanged**. Fe/W proton ratios identical to three
decimals (Fe 0.783 / 0.635 / 0.897 / 1.168 / 1.090; W 0.855 / 0.575 / 0.624 /
0.887 / 1.710), and the electron control arm identical (Fe 0.604 / 0.348 /
0.089 / 0.069; W 0.072 / 0.074) — as designed, since `e` and `photo` are
elemental and Phase 2 touches only `n` and `p`. Bragg additivity still exact
(1e-15) with full mixtures.

Build cost: 9 materials in 13.4 s (~1.5 s each) with a `(Z,A) -> path`
directory index replacing the per-lookup `read_dir` scan.

### Found while validating Phase 2: resonance cross sections are missing

Not caused by Phase 2, but surfaced by it. Aluminium's multigroup **neutron**
cross section is effectively zero across 31 contiguous groups spanning
**1 keV to 90 keV**.

The cause is that the pipeline reads **MF3 only**. In the resolved resonance
region an ENDF evaluation carries the cross section as *resonance parameters in
MF2*, and MF3 holds only a small background — verified directly in the raw
files:

```text
Al-27  MF2 resonance parameters: present
       MF3 MT1  @ 10 keV = 0.000143 barn   @ 100 keV = 0.000134 barn
                @  1 MeV = 5.379 barn      (above the RRR, MF3 is real)
       MF3 MT2  @ 10 keV = 0                @ 100 keV = 0
Fe-56  MF3 MT1  @  1 keV = -0.001079 barn  (negative — a background correction)
```

The true Al-27 total there is order 1-3 barn, so epithermal neutrons currently
stream through aluminium essentially unattenuated. Aluminium shows it most
starkly because it is monoisotopic — there are no sibling isotopes whose
evaluations might paper over the gap, which is also why Phase 2 could not
change it.

This is a prerequisite for trusting the neutron adjoint pass at sub-MeV
energies, and it subsumes the "resonance self-shielding" item in the plan's
Phase 4: the resonances are not merely unshielded, they are absent.

## Provenance

Full compendium dump: `baseline_7a51e94.csv` (7292 rows, 412 materials).
Regenerate with `srtc data xs-provenance --out <path>`.

| Sublibrary | Elements | MG vs pointwise differ | Missing |
|---|---|---|---|
| `n` | 67 | 53 | 0 |
| `p` | 67 | 28 | 10 |
| `e` | 67 | 0 | 0 |
| `photo` | 67 | 0 | 0 |
