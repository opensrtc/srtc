# Working log: making CH-MS defensible

Branch `fix/electron-adjoint-chms`. Started 2026-11-23.

Brief: [`ADJOINT_ELECTRON_FABLE_BRIEF.md`](ADJOINT_ELECTRON_FABLE_BRIEF.md).
Two blockers stand between `SRTC_E_CHMS=1` and making it the default — the
physics tier's electron arm green with it on, and an explanation for the
mid-energy band overshoot.

Everything here was measured on this branch with the current tree. Where a figure
disagrees with an earlier document, the earlier document predates the
2026-08-31 detector-convention and geometry fix and this one does not.

Fixed across every comparison below: `SRTC_JOBS=32`, because
`TransportEngine::run` seeds differently on its sequential and parallel arms and
the default job count follows the machine (`tests/reproducibility.rs`).

---

## M1 — The 3D response-fold closure is ~1.37, not ~0.90

`response_fold_closure_grid`, 4.0 mm Al (1.08 g/cm²) solid sphere, Si point
detector, 600 000 forward histories per cell.

Closure is the forward's own arrival flux folded through the adjoint's response,
divided by the forward's deposited dose. An exact response operator gives 1.

| E₀ [MeV] | range ÷ shield | closure OFF | closure ON | ON ÷ OFF |
|---|---|---|---|---|
| 1.5 | 0.83 | 0.262 | 0.297 | 1.134 |
| 2.5 | 1.44 | 1.095 | 1.269 | 1.159 |
| 3.5 | 2.02 | 1.370 | 1.566 | 1.143 |
| 5.0 | 2.86 | 1.380 | 1.626 | 1.178 |

Stability: the OFF column at 200 000 histories reads 1.410 and 1.392 for the two
deepest rows against 1.370 and 1.380 here, so cell-to-cell noise is a few per
cent and every move below is outside it.

**The campaign's "the response operator is exonerated" result is a 1D result.**
`fold_1d_closure_vs_section7` gives 0.864–0.906, and that is the number quoted
in the summary documents. In 3D, handed the forward's own arrival flux, the
response **over**-credits by ~37% above the primary range. Those are different
operators and only the 1D one is exonerated. Anything that reasons from "the
response is sound, therefore the deficit is all arrival flux" needs re-deriving
in 3D.

**The closure move is nearly uniform: 1.13–1.18 across four bands** spanning a
2000× range in deposited dose and both sides of the range/shield boundary. The
adjoint response function `R(g)` is a fixed table that CH-MS does not touch, so a
flat multiplier here is a statement about the forward's flux-to-dose
relationship, not about the reverse walk.

## M2 — The forward moves, and band-dependently

Same runs, forward deposited dose (the closure's denominator):

| E₀ [MeV] | fwd OFF | fwd ON | ON ÷ OFF |
|---|---|---|---|
| 1.5 | 5.109e-4 | 4.582e-4 | **0.897** |
| 2.5 | 1.028e-1 | 9.004e-2 | **0.876** |
| 3.5 | 3.346e-1 | 5.606e-1 | **1.676** |
| 5.0 | 8.564e-1 | 9.451e-1 | 1.104 |

Two things follow.

*Blocker 1 is not bookkeeping.* CH-MS is mode-symmetric, and a +68% move in the
3D forward at 3.5 MeV is large enough that forward electron bands in
`dose_depth_materials` and `reference_slab_spectra` must be re-measured against
Geant4, not merely re-run. Some may move out of band in the wrong direction.

*The band-dependence lives in transport, not in the weight toll.* The closure
multiplier is flat (M1) while the forward dose multiplier runs 0.88 to 1.68. The
per-step climb tolls (`e_csd_measure`, `e_s_measure`) are a weight-per-arrival
mechanism and would show as a closure move that varies with band; they do not.
That redirects away from the tolls, which is where the harness's own doc comment
points, and towards the forward transport operator.

## M3 — Against Geant4, forward only: CH-MS halves the shape error

The sharpest test available, because it involves **no adjoint, no transpose and
no reverse walk** — and because the Geant4 *forward* is certified where its
aluminium adjoint is not (`52d037d`).

`sphere_forward_electron_probe::mono_electron_sphere_forward_dose_depth`,
mono 5 MeV electrons, solid Al sphere, against
`geant4/sphere_dose/reference/mono_e5/dose_depth.csv` at the reference's own
depths and detector convention (`det_mm = shield_mm / 10`).

Run with `SRTC_SPHERE_NO_EXIT_CORR=1`, so **absolute dose is not comparable** —
only shape is. Each curve is normalised to its own 1 mm value. 400 000
histories per depth.

| mm | ÷ range | Geant4 | OFF | ON | OFF ÷ G4 | ON ÷ G4 |
|---|---|---|---|---|---|---|
| 0.5 | 0.05 | 0.909 | 0.965 | 0.967 | 1.062 | 1.063 |
| 1.0 | 0.10 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 2.0 | 0.21 | 1.059 | 1.052 | 1.021 | 0.993 | 0.964 |
| 3.0 | 0.31 | 1.034 | 1.050 | 1.075 | 1.016 | 1.040 |
| 5.0 | 0.52 | 1.156 | 0.780 | 1.387 | **0.674** | **1.199** |
| 8.0 | 0.83 | 0.931 | 0.164 | 0.560 | **0.176** | **0.601** |
| 10.0 | 1.04 | 0.287 | 0.019 | 0.060 | 0.064 | 0.210 |

RMS log-shape deviation from Geant4: **1.236 OFF → 0.625 ON.**

A 5 MeV electron's CSDA range in aluminium is ~2.6 g/cm² (~9.6 mm); the third
column gives each depth as a fraction of it.

Read across the rows, CH-MS does something specific rather than uniform. **Out to
~0.3 of the range both settings track Geant4 within 6%** — the operator is not in
question there. Past that, CH-MS off **collapses** (0.674, 0.176, 0.064) while
CH-MS on **overshoots at the transition and then under-predicts** (1.199 at half
range, 0.601 at 0.83, 0.210 past it).

So CH-MS is not simply adding dose at depth. It converts a collapse into an
overshoot-then-shortfall with a crossing near half the primary range.

> **A claim in the first draft of this log was noise.** At 20 000 histories per
> depth the over-correction appeared at 3 mm (1.192) and 5 mm looked exact
> (1.004). At 400 000 it is 1.040 at 3 mm and 1.199 at 5 mm — the feature is at
> half the range, not a third. The two deepest points moved by up to 1.27×
> between the two runs. The deep end of a mono dose-depth curve has the fewest
> survivors and dominates a log-shape statistic, which is why
> `SRTC_PROBE_HISTORIES` was added before trusting any of this. The headline
> halving of the RMS survived (1.187 → 1.236 off, 0.679 → 0.625 on).

**CH-MS improves the forward transport operator against an independent, certified
external reference**, and it does so without the adjoint being involved anywhere.
That is the strongest evidence so far that it is the right direction rather than
a compensating error.

## What this reframes

The **over-correction shows up here too** — 1.199 of Geant4 at half the primary
range, with CH-MS on, where the same depth reads 0.674 with it off. Forward-only,
mono-energetic, against a certified reference, with no reverse walk anywhere in
it.

So blocker 2 — "explain the mid-energy band overshoot" — is very likely **not an
adjoint problem**. If the same over-correction appears in a forward mono run with
no reverse walk anywhere in it, then it can be chased with cheap forward runs
against a reference that is trustworthy, instead of expensive adjoint runs
against an aluminium reference that is not.

That is the next thing to establish: map the forward over-correction across
energy and depth, and check whether its shape accounts for the 1.8–2.8× adjoint
band overshoot P3 recorded.

## Next

- [x] Confirm M3 at 400 000 histories/depth. Done; it moved the feature from 3 mm to 5 mm.
- [ ] Map the forward CH-MS over-correction across (E₀, depth) against `mono_e5`
      and the Fe/W mono references, to see whether the mid-depth bump is a
      surface in its own right.
- [ ] Only then return to the adjoint, and test whether the forward surface
      predicts P3's band overshoot.
- [ ] Blocker 1 remains: the physics tier with `SRTC_E_CHMS=1`, re-measuring
      rather than re-running. Budget ~25 min per pass (reciprocity gate ~22 min,
      `electron_backscatter` 36 s → 203 s).

## Open questions this raised

1. Why is the 3D closure 1.37 where the 1D closure is 0.90? Same response table,
   different transport. That gap is itself a measurement nobody has explained.
2. Is the flat ~1.15 closure multiplier a single scalar effect? It is suspiciously
   uniform across a 2000× dose range.


---

## M4 — The branch-fix hypothesis is refuted, and why

Four configurations, mono 5 MeV electrons, solid Al sphere, against the committed
Geant4 forward reference. 400 000 histories per depth, `NO_EXIT_CORR` so shape
only. `SRTC_E_CSD_BRANCH_FIX` makes the same-block/cross-species branch use the
cross sections the free flight actually flew on; see `mgxs::sample_collision_csd_excluded`.

**Electron dose-depth shape** (each curve normalised to its own 1 mm):

| config | 0.5 | 1 | 2 | 3 | 5 | 8 | 10 | RMS log |
|---|---|---|---|---|---|---|---|---|
| baseline | 1.062 | 1.000 | 0.993 | 1.016 | 0.674 | 0.176 | 0.064 | 1.236 |
| +branch fix | 1.103 | 1.000 | 0.966 | 0.986 | 0.758 | 0.597 | 0.930 | **0.227** |
| +CH-MS | 1.063 | 1.000 | 0.964 | 1.040 | 1.199 | 0.601 | 0.210 | 0.625 |
| +both | 1.057 | 1.000 | 0.985 | 1.109 | 1.172 | 0.593 | 0.172 | 0.699 |

**Photon, γ/e⁻ flux ratio, SRTC ÷ Geant4** (Geant4's own γ/e⁻ runs 0.037 at
0.5 mm to 1.52 at 10 mm):

| config | 0.5 | 1 | 2 | 3 | 5 | 8 | 10 | geo-mean |
|---|---|---|---|---|---|---|---|---|
| baseline | 1.107 | 1.218 | 0.805 | 0.902 | 1.034 | 2.871 | 8.254 | **1.574** |
| +branch fix | 8.812 | 10.020 | 10.429 | 9.924 | 14.891 | 20.385 | 18.389 | **12.621** |
| +CH-MS | 2.578 | 3.179 | 2.575 | 2.482 | 2.771 | 5.123 | 16.546 | 3.840 |
| +both | 2.556 | 3.175 | 2.600 | 2.783 | 3.596 | 6.316 | 24.910 | 4.425 |

**The hypothesis was wrong.** It predicted the baseline under-produces
bremsstrahlung 4–6× and that the branch fix corrects it. The baseline's γ/e⁻ is
within **1.6×** of Geant4 — approximately right — and the fix takes it to
**12.6×**. The reason is the one complication flagged and not resolved before
theorising: `SRTC_E_DISCRETE_BREMS` is **default on** and is evidently the main
photon producer, so raising the cross-species collision branch stacks photons on
top of an already-correct channel.

The structural observation survives — the flight excludes `σ_csd` and the branch
does not — but it is not a 4–6× brems deficit and must not be "fixed" in
isolation. The flag stays default-off, as a measured negative result rather than
a candidate.

**What is worth keeping.** The branch fix produces by far the best electron
dose-depth shape (0.227 against 1.236) *by over-producing photons 12×*. That is a
compensating error, and it localises the deficit: deep dose past the primary
range is photon-carried, and the baseline's collapse to 0.064 at 10 mm is
repaired by adding photons however they are added. CH-MS at 0.625 remains the
best physically-motivated configuration.

## The instrument has to change: flux, not dose

Everything above is dose, and dose folds species together. The γ/e⁻ *ratio*
normalises away the absolute, so it cannot separate "electrons too low" from
"photons too high" — and the baseline column shows exactly that ambiguity, flat
near 1.0 to 5 mm and then 2.9 and 8.3 deeper, which is consistent with both
species being low in absolute terms with electrons lower.

The campaign should be run on **species-resolved flux at the detector point**,
across an energy scan, on all four engines available here: Geant4, SRTC 3D,
SRTC 1D and PHITS.

### The decomposition this buys

Running **photon** sources as well as electron sources separates production from
transport, which no electron-source measurement can do:

| source | what reaches the detector | what it tests |
|---|---|---|
| mono **photon** | photons (+ their secondaries) | photon transport **alone** — no bremsstrahlung production anywhere in it |
| mono **electron** | electrons + bremsstrahlung photons | electron transport **and** brems production **and** photon transport |

If SRTC matches Geant4 on mono-photon flux and not on the photon flux from a
mono-electron source, the defect is **production**. If it misses on mono-photon
too, it is **transport**. The present measurements cannot tell those apart, which
is why the branch-fix result was ambiguous until the photon column arrived.

SRTC 1D is the control that matters most: it shares the nuclear data with the 3D
stack but not the multigroup operator, so a deficit present in 3D and absent in
1D is operator-side, and one present in both is data-side.

### What already exists

| piece | covers |
|---|---|
| `scripts/dose_spectrum_report.py` | SRTC 1D, SRTC 3D adjoint, Geant4, Shield2Dose — dose and spectral peak |
| `tests/mono_e5_forward_spectrum.rs` | SRTC 3D forward mono spectrum |
| `src/validation/sphere_spectrum_dump.rs` | sphere exit spectrum dumps |
| `docs/SPECTRUM_COMPARISON.md` | SRTC vs Geant4 differential spectra, electrons / photons / protons, with a slab de-confound |
| `tests/phits_fwd/phits_sphere_point_gen.py` | PHITS deck generator, isotropic mono point source in a sphere, per-species exit spectra |
| `geant4/sphere_dose/reference/*/spectrum_*mm.csv` | Geant4 per-species track-length spectra at depth |

So all four engines are reachable and a mono-photon PHITS comparison already
exists in `tests/comparisons/sphere_exit_spectrum/`. What is missing is one
harness that puts species-resolved flux from all four on the same axis over an
energy scan.

### Proposed scan

- **Electron sources**: 0.5, 1, 2, 3.5, 5, 8 MeV.
- **Photon sources**: 0.1, 0.5, 1, 2, 5 MeV.
- Depths as fractions of each energy's CSDA range for electrons; mean free paths
  for photons — so the energies are comparable rather than arbitrary.
- Report differential flux per species at the detector point, plus integrals
  above a stated floor, with every number carrying its engine and its convention.

### The mono-photon arm needs no new engine work

Checked rather than assumed:

- **Geant4** — `sphere_dose.cc:230` passes the `PARTICLE` environment variable
  straight to `FindParticle`, so `PARTICLE=gamma` works. The header comment says
  "proton | e-" but the code does not restrict it. No C++ change.
- **PHITS** — `phits_sphere_point_gen.py` already accepts `--particle photon`
  and emits a per-species flux tally.
- **SRTC 3D / 1D** — photon sources are first-class in both.

### ...but the two existing comparison families use DIFFERENT tally conventions

This is the trap to avoid, and it is the same class of error that has cost this
campaign twice already.

| family | quantity | where |
|---|---|---|
| `tests/comparisons/sphere_exit_spectrum/` (PHITS) | **outward current at the sphere surface** — PHITS `[T-Cross]`, `reg` mesh, `output = flux` | at the boundary |
| `geant4/sphere_dose/reference/*/spectrum_*mm.csv` | **track length per source in the detector** | at the centre |

Exit current through a surface and track-length flux in a volume are not the same
measurement, and neither is a normalisation of the other. The known "electron
exit ~7× below PHITS for a 1 MeV photon source" limitation is a *surface current*
result; every figure in M1–M4 above is *detector flux*.

**The four-engine scan must fix one convention and state it on every number.**
Detector track-length flux is the better choice here: it is what the Geant4
references already hold, it is what SRTC's probes already emit, it is the
quantity dose is actually built from, and it is what the campaign cares about —
the deficit is at the detector, not at the boundary. That means PHITS needs a
region tally (`[T-Track]`) rather than its existing `[T-Cross]`, which is a deck
change in `phits_sphere_point_gen.py`, not a physics change.

Carrying both conventions is also defensible, and arguably better — surface
current and interior flux disagreeing would itself localise the problem to
transport *through* the shield rather than response *at* the detector. But they
must never be put in the same column.

---

## M5 — Three faults in the sphere harness, and what M3/M4 look like without them

Building the absolute flux instrument the section above asked for exposed three
faults in `solid_si_sphere_forward_mm` / the probes that drive it. Each was
measured, not inferred.

**1. The FixedPerBin result is divided by N twice.** `run_spherical_exterior_forward`
gives each stratified birth weight `current[g] / hpg`, so the weighted tally sum
is already the per-source estimate; `tally_from_volumetric` then divides by N
again. Every absolute the harness returns — `dose_rad_day` and `flux_by_group`,
exit correction on or off, mono or spectrum path — scales as 1/N: 4× the
histories gives ÷3.94 (flux) and ÷4.03 (spectrum-path flux). `Population` mode
weights `current[g]` and its single /N is right, which is why `rustino_gate`
never saw it. Shape-normalised results (M3, M4) and same-run ratios (M1's
closure, the reciprocity slopes) cancel it; nothing on this branch rests on the
absolute. The CLI's `srtc mc3d` does not use this source.

**2. The exterior source is uniform-μ; the normalization and Geant4 are cosine.**
`SphericalExteriorSource` births with `HemisphereDistribution::Isotropic`.
`exterior_source_area_factor` assumes a cosine-law source (uniform interior field,
Φ = N/πR_s²), and Geant4's `sphere_dose` uses cosine. Closed form, 1 MeV photons
through 0.5–2 mm Al, total detector photon flux per unit incident fluence (expect
≈1): **0.50 uniform-μ, 0.97–1.02 cosine**. `SRTC_SPHERE_COSINE_SOURCE=1` switches
it (default off, pending the regression audit below). This is most of the
"3D forward ~2–3× off 1D in absolute" residual that
`geant4/sphere_dose/KNOWN_ISSUES.md` attributes to MG-vs-CE physics.

**3. The probe's depth is not Geant4's depth.** The first argument of
`solid_si_sphere_forward_mm` is the Al *thickness outside* the detector; the
Geant4 reference's `shield_mm` is the Al sphere *radius* with the detector inside.
`mono_electron_sphere_forward_dose_depth` passed `mm` straight through, so every
SRTC point had `det = R/10` more aluminium than the reference — 10% at every
depth, on exactly the steep end-of-range points. `step_sphere_dose_compare`
already passes `R − det`; the probe now does under `SRTC_PROBE_MATCH_G4_GEOM=1`
(off reproduces M3).

### M3 redone, one confound at a time

Mono 5 MeV e⁻, `NO_EXIT_CORR`, 400 000 histories/depth, SRTC_JOBS=32. Shape
(÷ own 1 mm) ÷ Geant4 shape:

| config | 0.5 | 1 | 2 | 3 | 5 | 8 | 10 | RMS log |
|---|---|---|---|---|---|---|---|---|
| A uniform-μ, as-was (= M3 OFF) | 1.062 | 1.000 | 0.993 | 1.016 | 0.674 | 0.176 | 0.064 | 1.236 |
| B uniform-μ, geometry matched | 0.999 | 1.000 | 0.976 | 1.037 | 0.751 | 0.291 | 0.208 | 0.762 |
| C cosine, as-was | 1.168 | 1.000 | 0.955 | 0.940 | 0.607 | 0.163 | 0.062 | 1.272 |
| D cosine, matched | 1.096 | 1.000 | 0.949 | 0.978 | 0.676 | 0.257 | 0.179 | 0.843 |
| **E cosine, matched, CH-MS** | 1.093 | 1.000 | 0.966 | 1.007 | **1.062** | **0.866** | **0.650** | **0.177** |

A reproduces M3's OFF row to the digit, so the instrument is unchanged. Geometry
is the large confound (deep points ×3); the source law barely moves the shape.

**Absolute** dose per unit incident fluence, SRTC ÷ Geant4 — the first absolute
comparison this harness has been able to make:

| config | 0.5 | 1 | 2 | 3 | 5 | 8 | 10 |
|---|---|---|---|---|---|---|---|
| D cosine, matched | 1.456 | 1.329 | 1.262 | 1.300 | 0.898 | 0.341 | 0.238 |
| **E cosine, matched, CH-MS** | **1.130** | **1.034** | **0.998** | **1.041** | **1.098** | **0.895** | **0.672** |

### What this changes

- **M3's "overshoot at half the range" was mostly the geometry mismatch.**
  CH-MS at 5 mm reads 1.062 in shape and 1.098 absolute, not 1.199. Blocker 2 —
  "explain the mid-energy overshoot" — must be re-measured on matched geometry
  before anything is built on it; the forward half of it is now ≤10%.
- **CH-MS on matched geometry tracks Geant4 within 10% in absolute dose out to
  0.8 of the CSDA range**, and the deep deficit shrinks to 0.67 at 1.04 range
  (brems-carried). Without CH-MS the shallow dose is 30–46% hot and the deep end
  collapses (0.24) — CH-MS fixes both ends.
- **Photon transport is exonerated.** The mono-photon arm (Geant4 vs SRTC 3D,
  cosine source, matched geometry, absolute detector photon flux): 1 MeV
  0.997 / 1.019 / 0.992 at R = 2 / 10 / 30 mm; 0.1 MeV 0.988 / 1.017 / 1.000,
  including 0.1 MeV at 30 mm where the field is attenuated to 0.72 (SRTC 0.7209,
  Geant4 0.7210). Photon-induced electrons agree at 1 MeV (0.93–1.07); at
  0.1 MeV they drift 1.22 → 0.70 with depth, a 5e-4 photoelectron flux that is
  immaterial here. So by the decomposition above, any photon-flux miss from an
  electron source is **production or electron transport**, not photon transport.

### Owed before any default changes

Faults 1 and 2 are in a harness that many validation modules and tests call
(`mono_forward_1d_3d`, `phits_compare`, `response_fold`, `step_sphere_dose_compare`,
`reference_slab_spectra`, `electron_backscatter`, …). Fixing them moves absolute
numbers those may pin. The probes correct for them locally; the harness fix
needs an audit of which pins read absolutes from the FixedPerBin path first.

## M6 — Species flux settles M4's ambiguity: CH-MS fixes electrons and over-produces brems ~2.3×

Same instrument as the photon arm (`species_flux_at_detector`, cosine source,
matched geometry, absolute φ per unit incident fluence), mono 5 MeV e⁻ against the
committed `mono_e5` Geant4 spectra, 400 000 histories/depth.
`python3 scripts/species_flux_compare.py --g4 geant4/sphere_dose/reference/mono_e5 --srtc <dir> --depths 0.5,1,2,3,5,8,10`.

SRTC ÷ Geant4, total detector flux per species:

| R mm | 0.5 | 1 | 2 | 3 | 5 | 8 | 10 |
|---|---|---|---|---|---|---|---|
| e⁻, CH-MS off | 0.947 | 0.848 | 0.877 | 0.958 | 0.706 | 0.272 | 0.187 |
| γ,  CH-MS off | 0.709 | 0.865 | 0.757 | 0.715 | 0.661 | 0.403 | 0.419 |
| e⁻, **CH-MS on** | 0.935 | 0.865 | 0.853 | 0.924 | 0.988 | 0.840 | 0.612 |
| γ,  **CH-MS on** | **2.000** | **2.434** | **2.196** | **2.316** | **2.612** | **2.388** | **2.292** |

M4 could only see the γ/e⁻ ratio and could not tell "electrons low" from "photons
high". Absolute flux separates them:

- **CH-MS fixes electron transport.** Electron flux is within 15% of Geant4 out
  to 0.8 of the CSDA range (off: collapses to 0.27 there).
- **CH-MS over-produces bremsstrahlung by ~2.3×, flat from the first half
  millimetre.** Photon transport is exonerated (M5), so this is production. Flat
  in depth and present at 0.5 mm, where the electron field is barely degraded, it
  is a yield-per-path-length error, not something that accumulates.
- **CH-MS off under-produces by ~0.75×** shallow, where its electron flux is
  right — a separate, smaller production deficit in the baseline.
- M5's ≤10% absolute dose agreement with CH-MS is therefore partly compensated:
  correct electrons plus 2.3× photons. Photons carry little dose shallow, so the
  compensation matters mainly past the range (10 mm: e⁻ 0.61, γ 2.3, dose 0.67).

### Next

- [x] Brems yield per unit electron path length — done single-particle, M7.
- [ ] Re-measure blocker 2 (adjoint mid-energy overshoot) on matched geometry.
- [x] Audit the pins that read FixedPerBin absolutes, then fix faults 1–2 in the
      harness itself — done, M7.
- [ ] Electron-source arm of the scan at other energies, and SRTC 1D / PHITS
      (PHITS needs a `[T-Track]` region tally, not `[T-Cross]`).

## M7 — Single-particle: the brems TABLES are 2.4–4.6× ESTAR; CH-MS just realises them

`brems_yield_single_electron` (single-particle debug mode: one pencil electron
per history into 3 cm Al via `track_particle_3d` with waypoint recording and the
workflow's own `TrackOptions`; 20 000 histories, 5 MeV). No sphere, detector or
normalization anywhere in it. `tab/E` = matrix-implied radiative rate ÷ ESTAR
S_rad; `nmc/tab` = photons actually emitted ÷ matrix cross-species rate.

| config | yield ÷ ESTAR Y | `tab/E` (all bins) | `nmc/tab` (≥0.1 MeV) | backscatter |
|---|---|---|---|---|
| CH-MS off, discrete brems off | 0.577 | 2.45–4.55 | 0.13–0.26 | 23.7% |
| CH-MS off, discrete brems on (default) | 0.787 | 2.45–4.55 | 0.17–0.36 | 30.5% |
| CH-MS on, discrete brems off | 2.311 | 2.45–4.55 | 1.06–1.17 | 2.3% |
| CH-MS on, discrete brems on | 2.589 | 2.45–4.55 | 1.06–1.18 | 2.8% |

ESTAR Y(5 MeV, Al) = 0.0368 (trapezoid on `data/fixtures/estar_electron_stopping.csv`).
Per bin (CH-MS on, discrete brems on):

| E bin MeV | ESTAR S_rad | rad_tab | S_rad_mc | mc/E | tab/E |
|---|---|---|---|---|---|
| 0.10–0.30 | 8.08e-3 | 2.78e-2 | 3.32e-2 | 4.11 | 3.44 |
| 0.30–0.50 | 1.07e-2 | 3.34e-2 | 3.67e-2 | 3.45 | 3.14 |
| 0.50–1.0 | 1.57e-2 | 4.56e-2 | 4.79e-2 | 3.04 | 2.90 |
| 1.0–2.0 | 2.99e-2 | 8.37e-2 | 8.52e-2 | 2.85 | 2.80 |
| 2.0–3.0 | 5.48e-2 | 0.141 | 0.137 | 2.51 | 2.57 |
| 3.0–4.0 | 8.19e-2 | 0.200 | 0.190 | 2.32 | 2.44 |
| 4.0–5.0 | 0.111 | 0.271 | 0.248 | 2.24 | 2.45 |

(MeV cm²/g.) Three findings, in order of consequence:

1. **The e→γ block of `multigroup_coupled.h5` radiates 2.4–4.6× what ESTAR
   says**, at every electron energy. Build-time data, not transport. Suspect and
   confirmation recipe in [`ELECTRON_BREMS_FABLE_NOTE.md`](ELECTRON_BREMS_FABLE_NOTE.md).
   This reverses `ADJOINT_FIX_STRATEGY.md`'s "σ_brems provenance RESOLVED":
   that judgement was made on a path that realises a third of the table.
2. **CH-MS emits exactly at the table rate** (n_mc/n_tab ≈ 1.1), so its 2.3–2.6×
   yield IS the table error — the same factor as M6's 2.3× photon flux excess.
   CH-MS is not mis-charging brems.
3. **The default path realises 15–36% of the table** (M4's diluted branch), and
   lands at 0.79 of ESTAR by cancellation. Correcting the table alone, with
   CH-MS still off, would drop the default to ~0.3 — the two must ship together.

### The harness fix (faults 1, 2, plus a fourth)

Applied in `src/mc3d/spherical_forward_run.rs` / `forward_source.rs`:
- `stratified_sum_scale`: FixedPerBin results multiplied back by the history
  count, on both the solid and cluster paths (flux, dose, dose-by-group).
- Exterior source is cosine by default; `SRTC_SPHERE_COSINE_SOURCE=0` restores
  uniform-μ.
- **Fault 4**, found in the audit: `Population` mode drew the group ∝ strength
  AND weighted by `current[g]` — estimating Σc_g²⟨x⟩_g/C. Now weights the total
  strength. Mono sources (every current caller) are unchanged.
- The probes' local corrections are removed; the geometry match stays a probe
  flag (it is a property of how the probe maps Geant4's R, not of the harness).

Closed form after the fix, from the harness alone: 1 MeV photons, 2 mm,
φ_γ = 1.022 (50k) / 1.018 (200k) — N-independent.

**Audit:** every test file that reaches the harness (12 files, via
`mono_forward_1d_3d_compare`, `forward_1d_3d_compare`, `sphere_spectrum_dump`,
`electron_range_diag`, `rustino_gate`) run before and after: identical pass/fail;
`--lib mc3d::` 141/141. Three fail on the clean tree for unrelated reasons
(`mono_forward_1d_3d`, `rustino_forward_1d_3d`: CSV `UnequalLengths` at line 2;
`raytrace_cube_3d_parity`: no rows in `examples/raytrace/curves/al_si_1d_dose_depth.csv`).
No test pinned a harness absolute — which is how two ~N- and 2×-sized errors
survived.

---

## M8 — The fix: three causes, each confirmed single-particle before it was changed

Fable session, 2026-11-23 night, working from
[`ELECTRON_BREMS_FABLE_NOTE.md`](ELECTRON_BREMS_FABLE_NOTE.md). Every step below
was measured with `brems_yield_single_electron` (one pencil electron per history,
waypoint-recorded) before and after, then on the sphere against Geant4.

> **Correction to M3–M6.** The CSDA range of a 5 MeV electron in aluminium is
> **3.08 g/cm² = 11.4 mm**, not "~2.6 g/cm² (~9.6 mm)". The 10 mm point is at 0.88
> of the range, not past it; its deficit is primaries falling short, not a
> bremsstrahlung-tail effect. The `÷ range` column of M3 should be read × 0.84.

### Cause 1 (data) — MT527 counts photons the mesh does not carry

Read straight from the JENDL-5 electro-atomic file for Al
(`e_013-Al-0_1300.zip`, MF23/MF26 MT527):

| E MeV | σ·⟨k⟩ ÷ ESTAR S_rad | photon NUMBER fraction k > 1 keV | energy fraction k > 1 keV |
|---|---|---|---|
| 0.014 | 0.983 | 0.198 | 0.912 |
| 0.25 | 0.977 | 0.310 | 0.991 |
| 1 | 0.980 | 0.363 | 0.997 |
| 6 | 0.979 | 0.441 | 1.000 |
| 10 | 0.977 | 0.460 | 1.000 |

The evaluation is right (0.98 of ESTAR) but its spectra run down to **0.1 eV**,
and only 20–46 % of the photons MT527 counts are above 1 keV. The build
deposited the FULL σ over `[k_min, E]`, inflating the block by 1/fraction =
5.0 → 2.2 — the note's `tab/E` column (4.55 → 2.45) to the digit. No second
contributor was needed.

**Fix:** `mixing::brems_number_fraction_above` scales each element's MT527 table
by its MF26 number fraction above the photon mesh's lower bound, before the
group collapse (`srtc-data/src/multigroup/mixing.rs`, `generate.rs`). After the
rebuild the table is **0.95–1.07 of ESTAR S_rad** at every electron energy.

### Cause 2 (transport) — the diluted branch, and why its fix "failed" in M4

With the table right, the default (non-CH-MS) path dropped to 0.26 of the ESTAR
radiation yield, as the note predicted. `SRTC_E_CSD_BRANCH_FIX` was the existing
correction, and M4 had "refuted" it. It had a **units bug**:
`sample_collision_csd_excluded` subtracted the excluded rate in 1/cm from `same`
in cm²/g. At ρ = 2.7 that clamps `same` to zero and makes nearly every collision
a bremsstrahlung event — 4–1500× the table rate single-particle, and M4's
"12.6× photons". M4 measured a bug, not the hypothesis.

**Fix:** divide by density (`src/mc3d/mgxs.rs`); default ON for electrons
(`SRTC_E_CSD_BRANCH_FIX=0` restores). Non-electron species keep the historical
branch behind `SRTC_P_CSD_BRANCH_FIX=1` — the proton bands were validated with it
and it is unmeasured there. This also repairs CH-MS below 0.1 MeV, which falls
back to this path.

| 5 MeV e⁻ in Al, single-particle | emitted ÷ table (≥0.1 MeV) | yield ÷ ESTAR |
|---|---|---|
| start of night: CH-MS off / on | 0.17–0.36 / 1.06–1.18 | 0.79 / 2.59 |
| table fixed: CH-MS off / on | 0.11–0.26 / 1.06–1.24 | 0.26 / 1.06 |
| + branch fix (units corrected): off / on | 1.06–1.19 / 1.06–1.26 | 1.15 / 1.06 |

("emitted ÷ table" reads ~1.1 rather than 1.0 because the probe's path is the
chord between recorded waypoints, ~10 % short of the true path under CH-MS.)

### Cause 3 (transport) — Highland is not a transport cross section

With photons right, the 10 mm sphere point fell to 0.40 of Geant4. Geant4's
single-primary stopping depth for the same pencil beam (box geometry,
`TRACK_DUMP`, 5000 events) showed CH-MS electrons stopping **8–9 % shallow at
every quantile**, with path length and backscatter right — angular detour, not
energy loss and not missing straggling.

CH-MS took its magnitude from the Highland width `(13.6/βpc)²/X₀`. Against the
Molière-screened Rutherford first transport cross section, Highland is 12 % too
strong in Al at 5 MeV and 42 % at 1 MeV. (The evaluated transport cross section
in `em_electron_scatter.h5` cannot be used: its μ̄ loses precision near 1 and the
table drops 13× between 5 and 10 MeV where physics gives ~3.7×.)

**Fix:** `electron_msc::moliere_msc_split` builds the whole soft/hard split from
the Molière-screened Wentzel law, summed over the material's elements, with the
first-order Mott (McKinley–Feshbach) correction averaged analytically over each
part. No fitted parameter, no dependence on the library's μ̄.
`SRTC_E_MSC_HIGHLAND=1` is the A/B switch (`SRTC_E_MSC_NO_MOTT=1`, the other one, went with M19).

Single-particle vs Geant4, CH-MS, stopping depth (SRTC ÷ Geant4) and backscatter
fraction (Geant4 → SRTC), 6000 / 4000 histories:

| material | E MeV | mean | p50 | p90 | p99 | backscatter |
|---|---|---|---|---|---|---|
| Al | 0.5 / 1 / 2 / 5 / 10 | 0.98 / 0.97 / 0.99 / 0.99 / 1.00 | 0.95–1.00 | 0.98–1.00 | 0.98–0.99 | .117→.123 / .087→.093 / .064→.058 / .020→.016 / .005→.008 |
| Si | 0.5 / 1 / 2 / 5 / 10 | 0.97 / 0.97 / 0.99 / 1.00 / 1.00 | 0.95–1.01 | 0.97–1.00 | 0.98–1.03 | .136→.136 / .102→.102 / .064→.064 / .024→.019 / .007→.009 |
| Fe | 0.5 / 1 / 2 / 5 / 10 | 0.99 / 0.97 / 0.96 / 0.97 / 1.00 | 0.95–0.99 | 0.97–1.05 | 0.97–1.08 | .254→.251 / .220→.207 / .155→.153 / .070→.063 / .025→.022 |
| W | 0.5 / 1 / 2 / 5 / 10 | 1.04 / 1.02 / 1.00 / 1.02 / 1.01 | 0.99–1.03 | 1.01–1.08 | 1.01–1.11 | .507→.475 / .450→.421 / .378→.344 / .234→.205 / .114→.093 |
| graphite | 0.5–10 | 0.99–1.04 † | | | | .035→.045 … .001→.002 |

† after correcting the Geant4 density used in the conversion (G4_GRAPHITE is
2.21 g/cm³). For reference, Highland in Al gave mean 0.915 at 5 MeV and 0.811 at
1 MeV, with 14.9 % backscatter at 1 MeV against Geant4's 8.7 %; pure Molière
without Mott left W 5–12 % deep with backscatter 6 points low.

**Residuals, named:**
- **W** backscatter is ~3 points low and the deep tail 5–10 % long: the
  McKinley–Feshbach term is first order in αZ and under-states the Mott ratio at
  Z = 74. A tabulated Mott correction is the follow-up.
- **Water and polyethylene** stop 7–15 % shallow above 1 MeV. This is not the
  scattering model: SRTC's own CSDA range for water is 2.18 g/cm² at 5 MeV and
  4.29 at 10 MeV against ESTAR's 2.55 and 4.98 (it agrees at 1 MeV) — the
  stopping power for non-ESTAR-anchored compounds is ~14 % high above a few MeV,
  the signature of a missing density-effect correction. Pre-existing, separate.

### Defaults

`SRTC_E_CHMS` is now **default ON**, read in one place
(`track::electron_chms_enabled`) by the workflow, `TrackOptions::default` and
every validation harness. `SRTC_E_CHMS=0` restores the matrix-elastic walk.

### Al sphere vs Geant4 on the new defaults (5 MeV e⁻, absolute, 400k/depth)

| R mm | e⁻ flux off | e⁻ flux CH-MS | γ flux off | γ flux CH-MS | dose off | dose CH-MS |
|---|---|---|---|---|---|---|
| 0.5 | 0.941 | 0.930 | 0.896 | 0.935 | 1.337 | **1.123** |
| 1 | 0.863 | 0.867 | 1.150 | 1.027 | 1.181 | **1.036** |
| 2 | 0.844 | 0.849 | 0.979 | 0.994 | 1.126 | **0.982** |
| 3 | 0.929 | 0.904 | 0.995 | 0.909 | 1.183 | **1.017** |
| 5 | 0.803 | 0.942 | 0.932 | 1.078 | 0.988 | **1.031** |
| 8 | 0.528 | 0.911 | 0.710 | 1.000 | 0.614 | **0.967** |
| 10 | 0.540 | 0.620 | 0.638 | 0.935 | 0.648 | **0.676** |

At the start of this branch the 8 mm dose read 0.176 and the 10 mm 0.064 (M3).
Photon flux is within 9 % everywhere (it was 2.0–2.6× under CH-MS). Electron
*flux* sits ~10 % below Geant4 at shallow depth while dose agrees: Geant4 tracks
δ-ray electrons that SRTC (δ-rays off) deposits locally. The 10 mm point is the
steepest of the curve, where the residual ~2 % shortfall in the stopping-depth
tail (p90/p99 0.98) is amplified ~15×.

## M9 — AE9, a fourth fault in the source, and where the adjoint stands

M8 closed on a mono 5 MeV sphere. The environment spectrum did not follow:
forward AE9 against Geant4 read **1.26 / 1.18 / 1.17 / 1.27 / 1.38 / 0.99** at
0.5–8 mm. The same probe with the *old* Highland width read 0.98–0.81, which
looked like evidence against Molière+Mott and was the opposite.

### Mono 1 and 2 MeV: the transport is right, so the excess is not transport

New Geant4 sphere references at 1 and 2 MeV (3 M events/depth, committed as
`geant4/sphere_dose/reference/mono_e1` and `mono_e2`) against SRTC on the M8
defaults:

| E₀ | R mm | e⁻ flux M+M | e⁻ flux Highland | dose M+M | dose Highland |
|---|---|---|---|---|---|
| 1 MeV | 0.3 | 0.99 | 1.02 | 1.01 | 1.04 |
| 1 MeV | 0.6 | 1.00 | 1.08 | 1.04 | 1.16 |
| 1 MeV | 1.0 | 0.97 | 0.88 | 1.08 | 1.05 |
| 1 MeV | 1.4 | 0.83 | 0.37 | 0.95 | 0.46 |
| 2 MeV | 0.5 | 0.94 | 0.95 | 1.00 | 1.01 |
| 2 MeV | 1.0 | 0.87 | 0.93 | 0.92 | 1.00 |
| 2 MeV | 2.0 | 0.99 | 1.06 | 1.04 | 1.14 |
| 2 MeV | 3.0 | 1.08 | 0.84 | 1.13 | 0.91 |

Molière+Mott holds to ~10% through 0.7 of the range at both energies; Highland
loses 55% by 1.4 mm at 1 MeV. So Highland's "agreement" on AE9 was two errors
cancelling: a transport deficit against a source excess.

### Fault 4 (source) — the spectrum was interpolated linearly in value

`adjoint::data::interp_loglin_mev` interpolated the tabulated fluence *value*
linearly (in ln E). AE9 is tabulated at 20 nodes and falls 3.4× between its 1.5
and 2 MeV nodes; a straight line across that manufactures fluence:

| band MeV | 0.3–0.5 | 0.5–0.75 | 0.75–1 | 1–1.5 | 1.5–2 | 2–3 | 3–4 | 4–5 | 5–7 |
|---|---|---|---|---|---|---|---|---|---|
| linear ÷ log-log | 1.23 | 1.15 | 1.09 | 1.15 | 1.13 | 1.15 | 1.12 | 1.08 | 1.06 |

weighted toward the penetrating top of every interval. Geant4's `sphere_dose`
sampler, Shield2Dose, and SRTC's own 1D stack (`io::Spectrum`) all read these
tables log-log; only the 3D group-source fold did not. It is now log-log
wherever both ends are positive. This is shared by forward and adjoint and by
every species, so it moves proton sources too (AP9 is far less steep; the
proton bands did not need re-pinning).

### Fault 5 (source) — a mono source launched at the group's energy, not its own

`SourceSpectrum::mono_per_history` put unit strength in the right group and
left the launch energy at that group's representative value: 5 MeV was born at
4.870 MeV (group [4.732, 5.012]). ~3% of range — invisible mid-range, most of
the 10 mm residual M8 ended on. It now launches at the energy asked for.

Mono spheres vs Geant4 near the end of range, before → after (200k/depth; the
tables above this point were taken before this fix):

| E₀ | R mm | R / CSDA | dose before | dose after | e⁻ flux after | γ flux after |
|---|---|---|---|---|---|---|
| 1 MeV | 1.4 | 0.68 | 0.95 | **1.03** | 0.93 | 1.18 |
| 1 MeV | 1.8 | 0.87 | 0.57 | **1.25** | 1.05 | 0.84 |
| 2 MeV | 3 | 0.66 | 1.13 | **1.07** | 1.00 | 1.03 |
| 2 MeV | 4 | 0.88 | 1.34 | **1.06** | 0.94 | 1.07 |
| 5 MeV | 5 | 0.44 | 1.03 | **1.03** | 0.93 | 1.15 |
| 5 MeV | 8 | 0.70 | 0.97 | **1.08** | 1.03 | 1.05 |
| 5 MeV | 10 | 0.88 | 0.68 | **0.98** | 0.92 | 1.03 |

Every point to 0.88 of the CSDA range is within 8% except 1 MeV at 1.8 mm
(+25%), where the dose falls an order of magnitude per 0.4 mm.

### AE9 forward vs Geant4, all fixes (matched geometry, 20k/bin)

| R mm | before M9 | now |
|---|---|---|
| 0.5 | 1.263 | **1.102** ± 0.007 |
| 1 | 1.182 | **1.048** ± 0.015 |
| 2 | 1.171 | **0.998** ± 0.012 |
| 3 | 1.271 | **1.057** ± 0.014 |
| 5 | 1.384 | **0.992** ± 0.032 |
| 8 | 0.988 | **1.051** ± 0.20 |

`tests/reference_slab_spectra.rs`' 5 MeV electron slab **target** test — ignored
since it was written, at 1.66× (1 mm) and 0.79× (5 mm) — now passes and is live:
edep 1.108 / 1.086, mean energy 1.091 / 1.011, photon intensity 0.953.

### The adjoint: what moved, what did not, and what is not known

The forward engine is the result of this campaign. The adjoint is better at
shallow and mid depth and **still wrong deep**, and the earlier deep "agreement"
(0.30–0.85 at 10 mm Al) was the inflated brems table masking it.

AE9 adjoint ÷ Geant4, final defaults, seed spread in brackets:

| case | before the campaign | now |
|---|---|---|
| Al 1 mm | 0.84–0.88 | 0.76–0.89 |
| Al 10 mm (5000 hist) | 0.40–0.61 | 0.24–0.66 |
| Fe 0.5 mm | 0.59 | 0.64–0.65 |
| Fe 1 mm | 0.39 | 0.93–0.96 |
| Fe 2 mm | 0.11 | 0.29–0.30 |
| Fe 10 mm | 0.12 | 0.011–0.013 |
| W 0.5 mm | 0.06 | 0.53–0.67 |
| W 2 mm | 0.09 | 0.38–0.61 |

What was established, each by measurement:

1. **The electron leg is reciprocal.** Mono 5 MeV, forward vs adjoint through
   the same code: adj/fwd 0.960 (3 mm) and 0.965 (5 mm).
2. **The bremsstrahlung chain is not.** Mono 2 MeV at 6 mm Al (past the range,
   so every count is photon-carried): adj/fwd **0.044** at 400k histories. A
   photon *source* through the same harness reads 0.70–0.75, so photon birth
   and transport are not where it is lost.
3. **One cause found and fixed — the γ†→e† conversion angle.** The forward
   CH-MS fork emits its photon along the electron; the adjoint sampled the
   return angle from the matrix, which for this block is isotropic (measured
   ⟨μ⟩ = −0.01). Half the converted electrons were sent back at the detector.
   Collinear, matching the forward: 2 MeV/6 mm 0.044 → 0.084; AE9 Al 10 mm
   0.19 → 0.24–0.30; Fe and W in the table above. `SRTC_ADJ_CONV_MATRIX_MU=1` restores the old angle.
4. **The rest is dominated by a sampling pathology, and may hide a bias.** In
   that 400k-history run a third of all converted-electron weight came from 156
   conversions — adjoint photons that up-scattered (transposed Compton, column
   sum ≫ σ_t near the backscatter edge) to weights of 6–300 against a typical
   0.06. The reported σ does not see this tail; the typical run reads low. The
   single-particle adjoint tracker (`srtc debug-adjoint-track`, 3000 tracks)
   cleared the reverse energy gain: 0.46–0.50 MeV/mm against 0.41–0.45 from the
   stopping power, the excess being rare brems up-jumps.

Two things were tried and are **not** the default, both left as switches so the
question can be settled rather than re-derived:

- `SRTC_ADJ_CHMS_TRANSPOSE=1` — the channel-by-channel transpose of the forward
  CH-MS discrete processes (remove the adjoint electron at the brems row rate
  and up-jump it at the column rate; fork, not consume, at the transposed γ→e
  rate). The default instead runs both through one event at the γ→e rate, which
  is not the transpose of anything. Yet against the references the clean form
  is no better in Al and Fe and **12× worse** on the Al/Fe/W multilayer of
  `tests/deterministic_raytrace.rs` (ratio 175 against 14.7). Either the
  derivation is missing a term or it exposes a larger deficit the legacy form
  partly cancels. Unresolved.
- `SRTC_E_S_MEASURE=0` — dropping the S_arr/S_birth leg of the climb toll moves
  Al 1 mm from 0.78 to 1.06 and Fe 0.5/1 mm to 0.78/1.02, i.e. onto the
  forward. The derivation for that leg (dE_arr/dE_birth = S_arr/S_birth under
  CSDA) is sound and mono 5 MeV reciprocity is 0.96 with it on, so it stays on;
  but it was landed (2026-07-31) against a source that fault 4 had inflated,
  and the shallow AE9 adjoint is now 20–25% under the forward. The clean test
  is a mono 0.5–1 MeV reciprocity run with a forward detector that matches the
  adjoint's point geometry — the existing probe's 0.5 mm Si sphere is too big
  for that depth and reads 1.0–2.6.

### State of the suite

Fast + physics tiers: all pass on the rebuilt library, with four files
re-banded to the measured state (`reference_adjoint_dose`,
`reference_fe_w_dose_depth`, `reference_slab_spectra`, and the comments in
them). `deterministic_raytrace`'s pinned electron band needed no change.
Pre-existing failures unrelated to this work, unchanged: `mono_forward_1d_3d`,
`rustino_forward_1d_3d` (CSV `UnequalLengths`), `raytrace_cube_3d_parity`.

**The physics library must be rebuilt** — `srtc-data/src` changed. Done locally
(`scripts/refresh_physics_data.sh --no-deploy`, then the tier materials); the
shared compose volume was deliberately not reloaded and will report `stale`
until `scripts/refresh_physics_data.sh` is run for it.

## M10 — Conversion splitting on the deep adjoint, and the all-species table

### Does splitting the γ†→e† conversion fix the deep adjoint? Partly, in Al only

`SRTC_ADJ_CONV_SPLIT=k` (already in `track.rs`: every adjoint photon collision
emits `k` conversion daughters deterministically and the photon continues)
against the reference suites, AE9 adjoint ÷ Geant4:

| case | k = 0 (default) | k = 4 | k = 16 |
|---|---|---|---|
| Al 1 mm | 0.76–0.79 | 0.77–0.78 | 0.77–0.80 |
| Al 10 mm (5k / 50k hist) | 0.27 / 0.30 | 0.50 / 0.47 | 0.39 / 0.46 |
| Fe 0.5 mm | 0.65 | 0.65 | 0.65 |
| Fe 1 mm | 0.93 | 0.95 | 0.93 |
| Fe 2 mm | 0.30 | 0.29 | 0.29 |
| Fe 10 mm | 0.011 | 0.157 | 0.023 |
| W 0.5 mm | 0.55 | 0.68 | 0.60 |
| W 2 mm | 0.61 | 0.095 | 0.98 |

Reading:

- **Al 10 mm settles near 0.4–0.5** under splitting, from 0.27–0.30. So about
  half of the Al deep deficit was the undersampled conversion, and a ~2×
  shortfall remains that splitting does not touch.
- **Fe 10 mm and W 2 mm do not converge in k** (14× and 10× swings). The
  estimate is still decided by a few histories, so the heavy tail is upstream
  of the conversion — in the adjoint photon's own weight (transposed Compton
  up-scatter). Splitting after the weight jump cannot sample the jump itself.
- **Fe 2 mm (0.29–0.30) is identical at every k.** That point is not noise; it
  is a bias, and the cleanest one to chase.
- Shallow points are untouched, as expected: they are electron-leg dose.

Not made default: no setting of k is right for all three materials.

### All-species comparison, final state of this branch (2026-11-24)

Run from the suites named, on the rebuilt library.

| species / engine | case | reference | SRTC ÷ ref | suite |
|---|---|---|---|---|
| e⁻ 3D forward | AE9, Al sphere 0.5 / 1 / 2 / 3 / 5 / 8 mm | Geant4 | 1.10 / 1.05 / 1.00 / 1.06 / 0.99 / 1.05 | `sphere_forward_electron_probe` |
| e⁻ 3D forward | mono 1 MeV, 0.3–1.8 mm (to 0.87 range) | Geant4 | 1.01–1.08, 1.25 at 1.8 mm | same |
| e⁻ 3D forward | mono 2 MeV, 0.5–4 mm | Geant4 | 0.92–1.07 | same |
| e⁻ 3D forward | mono 5 MeV, 0.5–10 mm | Geant4 | 0.98–1.12 | same |
| e⁻ 3D forward | 5 MeV slab, Si edep 1 / 5 mm; mean E; γ intensity | Geant4 | 1.11 / 1.09; 1.09 / 1.01; 0.95 | `reference_slab_spectra` |
| e⁻ single-particle | stopping depth (mean), 0.5–10 MeV: Al, Si, Fe | Geant4 | 0.96–1.00 | `brems_yield_single_electron` + G4 `TRACK_DUMP` |
| e⁻ single-particle | same: W / graphite / water / polyethylene | Geant4 | 1.00–1.04 / 0.99–1.04 / 0.89–1.01 / 0.94–1.08 | same |
| e⁻ single-particle | brems yield, Al Si Fe (W) | ESTAR | 0.93–1.08 (0.71–1.07) | same |
| e⁻ 1D forward | AE9 Al 1 / 2 / 4 / 10 mm | Shield2Dose | 1.02 / 0.92 / 1.05 / 0.78 | `reference_dose_depth` |
| e⁻ 3D adjoint | AE9 Al 1 / 10 mm | Geant4 | 0.76–0.79 / 0.27–0.30 | `reference_adjoint_dose` |
| e⁻ 3D adjoint | AE9 Fe 0.5 / 1 / 2 / 10 mm | Geant4 | 0.65 / 0.93 / 0.30 / 0.011 | `reference_fe_w_dose_depth` |
| e⁻ 3D adjoint | AE9 W 0.5 / 2 mm | Geant4 | 0.55 / 0.61 | same |
| p 1D forward | AP9 Al 0.1 / 0.5 / 1 / 2 / 10 mm | Shield2Dose | 0.60 / 0.88 / 0.87 / 0.92 / 0.96 | `reference_dose_depth` |
| p 3D forward | 100 MeV pencil, 1 cm Al: F4 flux / F6 dose | PHITS | 0.997 / 1.025 | `reference_forward_3d` |
| p 3D forward | 100 MeV slab, Si edep 5 / 30 mm; mean E | Geant4 | 1.03 / 1.04; 0.97 / 0.94 | `reference_slab_spectra` |
| p 3D adjoint | AP9 Al 1 / 10 mm | Geant4 | 0.80–0.84 / 0.94–0.95 | `reference_adjoint_dose` |
| p 3D adjoint | AP9 Fe 0.5 / 1 / 2 / 5 / 10 mm | Geant4 | 0.77 / 0.67 / 0.85 / 1.09 / 0.99 | `reference_fe_w_dose_depth` |
| p 3D adjoint | AP9 W 0.5 / 1 / 2 / 5 / 10 mm | Geant4 | 0.83 / 0.63 / 0.59 / 0.81 / 1.55 | same |
| γ | σ_total: PE / Al / Si / Fe / W | NIST XCOM | 0.985 / 0.984 / 0.984 / 0.978 / 0.940 | `nist_photon_attenuation` |
| γ 3D forward | mono 0.1, 1 MeV detector flux, 2–30 mm Al | Geant4 | within 2% (M5, not re-run) | `species_flux_at_detector` |
| n (secondary) | fast (>1 MeV) flux, Fe 5 / 50 mm | OLTARIS | 0.75 / 0.73 | `reference_oltaris_spectra` |
| n (secondary) | same, W 5 / 20 / 50 mm | OLTARIS | 0.72 / 0.36 / 0.25 | same |
| n (secondary) | 100 MeV p slab 30 mm, neutron intensity | Geant4 | 1.42 | `reference_slab_spectra` |
| GCR ⁴He | transmitted, Al 0.1 → 20 g/cm² | OLTARIS | 0.99 → 0.95 | `heavy_ion_oltaris` |
| GCR ⁵⁶Fe | same | OLTARIS | 1.00 → 1.26 | same |
| GCR p | same | OLTARIS | 0.99 → 0.56 | same |
| deterministic raytrace | e⁻ / p vs 1D MC, 0.27–5 g/cm² | SRTC 1D MC | 0.93–1.02 (e⁻ multilayer 1.19) | `deterministic_raytrace` |

Proton rows did not need re-pinning after the log-log source change (M9).
The GCR-proton row falls with depth because SRTC makes no fragments or
secondary protons from heavier ions, which OLTARIS counts.

## M11 — The Fe/W Geant4 references were wrong, and what the adjoint deficit actually is

### The reference, not the engine, was the largest error in the Fe/W table

`geant4/sphere_dose/reference/fe_w_curves/ae9_electron_{fe,w}.csv` had been
generated at 4e5–3e6 events per depth. The Si detector is a 0.1–1 mm ball at the
centre of a high-Z sphere; one million AE9 events at Fe 2 mm score **nothing**.
Each committed row was a handful of hits (Fe 2 mm: 0.22 MeV total; Fe 5 mm:
zero, while 10 mm was not). Regenerated at 1.5e8–3e8 events per depth as
independent 1e6-event chunks, with a standard error over chunks:

| case | old row (rad/day) | regenerated | old ÷ new |
|---|---|---|---|
| Fe 0.5 mm | 145.3 | 115.7 ± 1.3 | 1.26 |
| Fe 1 mm | 12.45 | 13.26 ± 0.65 | 0.94 |
| Fe 2 mm | 1.186 | 0.541 ± 0.073 | 2.19 |
| Fe 5 mm | 0 (hole) | 0.0439 ± 0.012 | — |
| Fe 10 mm | 0.1262 | 0.0212 ± 0.0037 | 5.95 |
| W 0.5 mm | 7.644 | 3.67 ± 0.30 | 2.08 |
| W 1 mm | 0 (hole) | 0.253 ± 0.071 | — |
| W 2 mm | 1.444 | 0.073 ± 0.025 | 19.9 |
| W 5 mm | 0 (hole) | 0.062 ± 0.020 | — |

Consequences for things previously written down:

- M9/M10's "Fe 2 mm reads 0.30 at every k, a real bias" was 0.66 against the
  true reference.
- The 1D forward "tungsten electron dose is 0.07–0.09 of Geant4" known gap
  (`dose_depth_materials`, `docs/VALIDATION.md`) was measured against rows 2×
  and 20× too high: it is **0.15 at 0.5 mm and 2.1× at 2 mm**.
- W 5 mm > W 2 mm within errors is physical here: both are flat bremsstrahlung
  tail, and the detector radius grows with R.

### A forward ⇄ adjoint instrument in one detector convention

`ae9_material_sphere_forward_and_adjoint` (in `sphere_forward_electron_probe`)
runs the 3D forward and the 3D adjoint through the same Al/Fe/W sphere and
prints, beside the forward Si-ball energy deposit, the forward **flux folded
with the adjoint's own thin-detector response**, split into the electron and
photon blocks. That fold is the quantity the adjoint estimates. (40k/bin
forward, 5000-history adjoint; `ball` is what Geant4's reference measures.)

| case | fwd ball | fwd fold e⁻ | fwd fold γ | adjoint | adj ÷ fold | fold ÷ ball |
|---|---|---|---|---|---|---|
| Al 0.5 mm | 1251 | 966 | 1.6 | 894 | 0.92 | 0.77 |
| Al 1 mm | 318 | 263 | 0.86 | 240 | 0.91 | 0.83 |
| Al 2 mm | 60.1 | 52.0 | 0.41 | 48.7 | 0.93 | 0.87 |
| Al 5 mm | 1.34 | 1.09 | 0.196 | 0.926 | 0.72 | 0.96 |
| Al 10 mm | 0.096 ± 0.05 | 0.0094 | 0.130 | 0.0073 | 0.05 | — |
| Fe 0.5 mm | 121 | 107 | 0.29 | 93.5 | 0.87 | 0.88 |
| Fe 1 mm | 14.6 | 13.2 | 0.15 | 11.6 | 0.87 | 0.91 |
| Fe 2 mm | 0.49 | 0.385 | 0.089 | 0.321 | 0.68 | 0.97 |
| Fe 5 mm | 0.18 ± 0.05 | 0.026 | 0.059 | 0.0010 | 0.012 | — |
| W 0.5 mm | 3.97 | 3.55 | 0.14 | 3.69 | 1.00 | 0.93 |
| W 1 mm | 0.17 ± 0.10 | 0.148 | 0.081 | 0.085 | 0.37 | — |

What this settles:

1. **The electron leg is reciprocal to ~10%** in all three materials (adj ÷ fold
   0.87–1.00 wherever the photon block is negligible). M9's "shallow adjoint is
   20–25% under the forward" was mostly the detector convention: a thin-detector
   fold is 0.77–0.88 of a Si-ball energy deposit at shallow depth. The S-ratio
   toll therefore stays on — without it the shallow adjoint would sit 15–30%
   *above* its own forward fold.
2. **The adjoint delivers almost none of the photon-carried dose.** In every row
   the adjoint equals ~0.9 × the forward electron fold plus approximately zero:
   Al 5 mm 0.926 against 0.9 × 1.09; Fe 2 mm 0.321 against 0.87 × 0.385; and
   where the electron fold is gone (Al 10 mm, Fe 5 mm) the adjoint is 1–5% of
   the forward. The "deficit that grows with depth" is the photon share of the
   dose growing with depth, multiplied by a chain that returns ~0.
3. It is **a bias, not only variance**: Al 10 mm reads 0.0073–0.020 rad/day at
   5000 and 50 000 histories and 0.026–0.033 with conversion splitting, against
   a forward photon fold of 0.13.

### The forward engine in Fe and W

Against the regenerated rows, the 3D forward Si-ball dose: Fe 0.5 / 1 / 2 mm =
**1.05 / 1.10 / 0.91 ± 0.13** (three 200k-per-bin seeds at 2 mm), W 0.5 mm =
**1.08**. Deep, where it is all bremsstrahlung, the forward reads high: Fe 5 mm
0.10 ± 0.02 against 0.044 ± 0.012 and Fe 10 mm ~0.05 against 0.021 ± 0.004 —
about 2×, on few-σ evidence each. Not investigated.

## M12 — The photon-carried dose by a two-step estimator, and a geometry fault that was the "heavy tail"

### Why the analog chain returned ~0

The photon-carried dose behind a shield is `∫ q(x, k) ψ†(x, k) dV dk` — the
bremsstrahlung emission density times the adjoint photon flux. The analog
adjoint samples it by converting an adjoint photon to an adjoint electron and
walking that electron out to the environment. The conversion only scores if it
lands within an electron range of the outer surface: a millimetre skin on a
path centimetres long. About one history in 5000 decided the answer.

`brems_skin_adjoint_dose` (`spherical_run.rs`) evaluates the same integral in
two cheap halves:

1. a **forward electron run** tallies the electron flux against depth below the
   surface and against `μ = −Ω·r̂` (`shell_flux_forward`, 16 depth bins × 10 μ
   bins), which times the e→γ production block is `q`. Cheap because electrons
   do not go deep;
2. a **photon-only adjoint pass** from the detector scores `w · ∫ q ds` on every
   flight segment (`SkinPhotonSource::track_integral`), so every photon that
   crosses the skin contributes.

The electron-response pass then runs on `CoupledMask::ElectronsOnly`, so the
dose from photon-produced electrons is not counted a second time. It is the
default for an electron environment in the sphere harness;
`SRTC_ADJ_BREMS_SKIN=0` restores the analog chain.

The angular resolution is not optional. Tabulated isotropic, the estimator read
0.34–0.53 of the forward: skin electrons are heading inward and the photon
leaves along its electron.

### The Compton mean energy transfer was not Klein–Nishina

`compton::expected_edep_mev` used `α/(1+α)`, labelled "isotropic scattering".
Against Klein–Nishina that is 1.19× at 0.1 MeV, 1.37× at 0.3 MeV, 1.50× at
1 MeV. Every photon dose response is built on it (adjoint and deterministic
photon kerma, the 1D photon deposit). Replaced with the closed-form
`1 − σ_s/σ` (8-point quadrature below α = 0.2, where the closed form cancels).
The silicon response `μ·⟨E_dep⟩/E` against NIST μ_en/ρ is now 0.99–1.01 from
30 keV to 1 MeV, 0.96 at 2 MeV and 0.92 at 5 MeV.

### The "heavy-tailed photon weights" were one electron crossing the shield as vacuum

M10 and M11 attributed the W 2 mm instability (0.7× to 12× across runs) to
adjoint photon weights. Splitting the estimate by pass says otherwise, at
30 000 histories and six seeds:

| pass | W 2 mm, rad/day |
|---|---|
| photon-carried (two-step) | 0.032 – 0.043, every seed |
| electron-carried | 6e-5 in one seed; **0.9 – 2.9 in the other five**, n_eff = 1 |

No photon is involved in the second row. Each spike is a single adjoint
electron born at ~0.12 MeV that arrives at the outer surface having gained
0.03 MeV, through 2 mm of tungsten. Its track: scatter in the tungsten beside
the centre, re-enter the harness's 1 µm central void on a near-tangent chord
shorter than `geometry::EPSILON` (1e-10 cm), and from then on carry the void's
label while sitting in tungsten. Every surface filters its own intersections
to `t > EPSILON`, so the next boundary search cannot see the exit it has
already passed and returns the outer surface instead.

Fixed at the crossing: `Geometry::region_ahead` probes `2·EPSILON` along the
flight, and the tracker takes that region over the reported one (no crossing
at all if it is the region just left). One point-in-region query per boundary
crossing. After it, all six seeds read 6.2e-5 – 8.1e-5.

This is not specific to the adjoint or to electrons: any particle clipping a
region on a sub-tolerance chord was exposed. The sphere harness is unusually
sensitive because every history starts beside a 1 µm sphere. It is the same
family as the on-surface birth fault of PR #177.

### Forward ⇄ adjoint, photon block (AE9; 100k/bin forward, 50 000 adjoint)

| case | fwd fold γ | adjoint photon-carried | ratio |
|---|---|---|---|
| Al 5 mm | 0.179 | 0.151 ± 0.013 | 0.84 |
| Al 10 mm | 0.111 | 0.091 ± 0.009 | 0.82 |
| Fe 5 mm | 0.0505 | 0.041 ± 0.005 | 0.82 |
| Fe 10 mm | 0.0373 | 0.0286 ± 0.0036 | 0.77 |

From ~0 (M11) to a steady ~0.8. At 5000 histories the same points read
0.45–0.73: the estimate is still skewed, low more often than high, and needs
~30 000 histories to settle. Shallow, where it is 0.2–0.5% of the dose, the
photon part reads 1.4–1.5 of the forward fold in Al (0.5–1 mm). Neither
residual is explained.

### Against Geant4

| case | before (M11) | now | reference |
|---|---|---|---|
| Al 3 / 5 / 8 mm | — | 0.84 / 0.81 / 0.99–1.18 | Geant4 forward |
| Al 10 mm | 0.27–0.30 | 1.37–1.69 (5 seeds) | Geant4 **adjoint** |
| Fe 0.5 / 1 / 2 mm | 0.81 / 0.87 / 0.66 | 0.81 / 0.89 / 0.72 | Geant4 forward, regenerated |
| Fe 10 mm | 0.07 | 1.38–1.49 | same |
| W 0.5 mm | 1.14–1.31 (contaminated) | 0.93–0.95 | same |
| W 2 mm | 0.7 – 18 | 0.49–0.60 | same, ± 34% |

Two readings to keep straight:

- **Al 10 mm above 1 is not an established over-read.** That reference row is
  the Geant4 adjoint (0.066 ± 0.008), which is 2.06× below Shield2Dose at the
  same depth and uncertified in aluminium. SRTC now sits between the two. On
  the forward Geant4 reference the adjoint is 0.81–1.18 through 8 mm. A forward
  Geant4 AE9 point at 10 mm Al would settle it.
- **Fe 10 mm at ~1.4 follows the forward engine**, whose own deep
  bremsstrahlung dose in Fe is ~2× Geant4 (M11, not investigated), times the
  0.8 above.

### Scope, and what is not done

- In the sphere harness the two-step estimator is the default. In production
  (`srtc mc3d` adjoint, the viewer's SRTC adjoint engine) it is **opt-in** —
  see M13. The surface-coupled workflow does not have it.
- The `region_ahead` fix is in the shared tracker and applies everywhere.
- Photon emission is taken collinear with the electron, and 10 μ bins average
  the top bin over a cone much wider than the detector subtends.
- Bands re-set to the measured state in `reference_adjoint_dose` and
  `reference_fe_w_dose_depth`; W 2 mm is pinned for the first time. The three
  deep target tests stay ignored, with reasons rewritten.

## M13 — The two-step estimator in arbitrary geometry (opt-in)

`SRTC_ADJ_BREMS_MESH=1` switches `adjoint_point_species_spectrum` — the engine
behind `srtc mc3d` full-species adjoint dose, `detector-report` and the viewer —
to the two-step estimator for an electron environment:

1. `adjoint_species::brems_emission_mesh` launches the environment's electrons
   from a sphere about the origin just outside every material region (it must
   lie in the source region; if it does not, or a region has no finite bounds,
   the analog chain runs and says so) and tallies
   `brems_mesh::ElectronMomentMesh`: `Σ w·ℓ·Y_lm(Ω)` per voxel, per material,
   in 8-per-decade energy bins, real spherical harmonics to `L = 2`. Sparse —
   only voxels an electron reached exist.
2. The electron-response pass runs electrons-only; the photon-response pass
   runs photons-only and scores `BremsEmissionMesh::track_integral` on every
   flight segment.

Knobs: `SRTC_ADJ_SKIN_FWD` (forward histories per source bin, default 2000),
`SRTC_ADJ_BREMS_MESH_BINS` (voxels along the longest axis, default 48).

### Checked against the harness on the same sphere

`production_adjoint_emission_mesh_vs_harness` (in
`sphere_forward_electron_probe`), AE9, 30 000 adjoint histories, photon-carried
dose in rad/day. The electron-carried part is identical to the harness to five
figures in every row.

| case | production, mesh | harness (μ bins) | forward fold γ | mesh ÷ forward |
|---|---|---|---|---|
| Al 5 mm | 0.239 | 0.156 ± 0.017 | 0.179 | 1.34 |
| Al 10 mm | 0.133 | 0.081 ± 0.010 | 0.111 | 1.20 |
| Fe 5 mm | 0.063 | 0.039 ± 0.006 | 0.0505 | 1.25 |
| Fe 10 mm | 0.044 | 0.026 ± 0.004 | 0.0373 | 1.18 |
| W 2 mm | 0.042 | 0.032 ± 0.004 | — | — |

The two angular representations bracket the forward value, and for a reason
that can be worked by hand. The detector looks along the inward radial, the
pole of the electron angular distribution. An `L = 2` expansion of a
hemisphere-like distribution overshoots at its pole — +25% for a step, +6% for
a cosine — while the harness's top bin averages `μ ∈ [0.8, 1]` and so
undershoots a distribution that peaks at `μ = 1`.

Insensitive to the rest: dropping the clamp at zero moves it −6%, doubling the
mesh to 96 bins +0–6%, five times the forward histories nothing outside noise.

### Why it is not the default

- A 20–35% over-read is a large improvement on the analog chain (which returns
  a few percent, on n_eff ≈ 1) but it is a known bias of one sign, measured in
  one geometry.
- It has only been run through the test entry point. `srtc mc3d` and the
  viewer call the same function but that path has not been exercised.
  (Since done for `srtc mc3d` — M14.)
- Memory: each forward worker thread holds its own sparse tally, 324 doubles
  per (voxel, material) reached. Fine for the validation spheres; not measured
  on a spacecraft model.
- On a large model the default 48-voxel mesh is far coarser than the electron
  skin. Total emission is still conserved (the tally and the lookup both
  integrate over whole voxels), but the adjoint photon flux is then assumed
  flat across a voxel centimetres wide.

Next, in order of value: a non-negative angular basis for the mesh (direction
bins on a cube map) and finer `μ` bins near the pole in the harness, which
should pull the two together onto the forward value; then a run through
`srtc mc3d` on a real deck against a forward 3D dose.

## M14 — The mesh estimator through `srtc mc3d` on real decks

`SRTC_ADJ_BREMS_MESH=1 srtc mc3d --config …`, pure adjoint, full species, AE9
electrons, 2000 histories per response bin (the viewer's own config shape).
Decks are not committed; the electronics box is described below and the CAD
deck is `examples/step/as1_scene.mcnp` plus one `FC` point.

Reference: `forward_fold_on_deck` (in `sphere_forward_electron_probe`), the
same environment transported forward from a sphere around the deck, flux scored
in a small cell at the detector and folded with the same thin-Si response. Its
normalisation was checked on a 5 mm Al sphere first (photon fold 0.179 ± 0.021
against 0.186 from the sphere probe).

### Spheres, as a deck

Solid Al sphere, point detector at the centre, one seed. Photon-carried dose,
rad/day:

| radius | analog | mesh | forward fold γ |
|---|---|---|---|
| 1 mm | 0.108 | 1.07 | 0.85 |
| 5 mm | 0.085 | 0.187 | 0.186 |
| 10 mm | 0.059 | 0.108 | 0.122 |

Total at 10 mm: analog 0.085, mesh 0.115 (Shield2Dose 0.136). The analog chain
through `srtc mc3d` (fixed-per-bin sampling with adaptive allocation) returns
about half the photon-carried dose, not the few percent the sphere harness
measured under population sampling; the "0.27–0.30 of Geant4" figure for
production runs was a harness number and is not what this entry point gives.

### Electronics box

10 × 8 × 6 cm Al housing with 5 mm walls, a 1 mm W spot shield over a
5 × 5 mm, 200 µm Si die, and a 2 × 2 × 2 cm Fe block. Two detectors: the die
(under the W) and an open point in the cavity. rad/day; the forward column is
526 M histories pooled from two runs.

| detector | part | forward | analog | mesh, 48 bins (default) | mesh, 96–192 bins |
|---|---|---|---|---|---|
| die | photon | 0.108 ± 0.010 | 0.055 | 0.118 | 0.101–0.108 |
| die | electron | 0.143 ± 0.005 | 0.154 | 0.124 | 0.123 |
| open | photon | 0.152 ± 0.010 | 0.074 | 0.188 | 0.150–0.153 |
| open | electron | 0.189 ± 0.013 | 0.197 | 0.164 | 0.163 |

Seed-to-seed spread of the adjoint numbers over four seeds is under 2% for the
mesh and about 8% for the analog photon part. The forward electron value at the
open point is from the first run only: the second had one batch with a
heavy-weight history (0.48 ± 0.24).

Read with the resolved mesh the photon-carried dose is 0.93–1.00 of forward at
both detectors, where the analog chain is 0.49–0.51. The electron-carried part
is 0.87 of forward at both, the same deficit the sphere suites show at 5 mm.

### What the real decks turned up

- **The default mesh is not converged.** Die photon dose by voxels along the
  longest axis: 24 → 0.155, 48 → 0.114–0.119, 96 → 0.105, 192 → 0.101–0.108.
  Open point: 0.257, 0.188, 0.151, 0.153. The emission is averaged over whole
  voxels, so a voxel wider than the electron skin moves emission deeper into
  the wall (or into the cavity) and the soft photons skip attenuation they
  would have had. About 1 mm voxels are needed here; the default gives 2.1 mm.
  A count along the longest axis is the wrong knob — it should be a length.
- **Memory grows fast with resolution.** Peak RSS on the box: 1.4 GB at 24
  bins, 11 GB at 96, 27 GB at 192, and 94 GB at 192 bins with 100 000 forward
  histories per bin. It scales with histories as well as voxels, so the
  per-worker tallies dominate, not the merged mesh.
- **The source sphere was centred on the origin** and so missed the source
  region on the CAD deck, whose parts sit around (9, 7.5, 3.8): the estimator
  reported itself unavailable and ran the analog chain. Fixed — the sphere is
  now centred on the material bounds
  (`SphericalExteriorSource::centered_at`, `forward_exterior_center`). With
  that the CAD deck runs in 7.7 s at 0.8 GB (analog: 22 s) and the photon dose
  at an unshielded point below the plate goes 0.043 → 2.2 rad/day, beside
  21 000 from electrons. There is no forward reference for that point and
  nothing in that assembly is shielded enough for the photon part to matter.

Still not the default: resolution has to be set by hand to get the right
answer, and the memory that takes does not scale to a spacecraft model.
Next: voxel size as a length with a per-material or per-region refinement,
tallies in `f32` shared across workers, and the viewer path.

## M15 — The 3D forward AE9 dose in Fe, W and Al after the γ→e fixes (2026-11-28)

Re-measured after f534c5c (photon→electron production at the full γ→e rate, no double-counted
photon E−E′, electron step dose = realized CSD loss) and d61490f (conversion-daughter birth
roulette), with `sphere_forward_electron_probe::ae9_material_sphere_forward_and_adjoint`,
`SRTC_SPHERE_NO_EXIT_CORR=1` (the exit correction is Al-calibrated), 200k histories per bin,
seeds 1–4.

**Convention: solid.** The harness builds Geant4's default geometry — shield R − r_det around a
Si ball of radius max(0.1 mm, R/10) — so it is compared with the solid references
(`fe_w_curves/`, `ae9_electron/dose_depth.csv`), not the shell references of 170a890.

| Material | 0.5 mm | 1 mm | 2 mm | 3 mm | 5 mm | 10 mm |
|---|---|---|---|---|---|---|
| Fe | 0.980 ± 0.004 | 1.007 ± 0.015 | 0.93 ± 0.13 | – | 1.01 ± 0.72 | 1.76 ± 0.49 |
| W | 1.18 ± 0.03 | 1.43 ± 0.16 | 1.96 ± 1.16 | – | 0.70 ± 0.23 | – |
| Al | 0.983 ± 0.002 | 0.961 ± 0.009 | 0.953 ± 0.004 | 1.012 ± 0.013 | 1.083 ± 0.020 | – |

(mean ± seed sd of SRTC/Geant4). Before the fixes the row read Fe 1.05 / 1.10 / 0.91, W 1.08.

- Shallow Fe now agrees to 2%; Al to 0.95–1.08 (the earlier 0.94–1.04 was one seed of the Al
  probe with `SRTC_PROBE_MATCH_G4_GEOM`; the difference is at 5 mm).
- **Fe 10 mm reads high on the photon-carried part.** The thin-detector fold splits it steadily
  across seeds: photon-carried 0.0351–0.0354 rad/day = 1.66× Geant4's total, electron-carried
  0.22×. The 3D adjoint reads 1.38–1.49 at the same point, so the two SRTC engines agree in
  direction: either the Geant4 row is low or the forward bremsstrahlung yield in Fe is high.
  Open.
- Fe 5 mm and W 2 mm are heavy-tailed per seed (0.49–2.06; 0.69–3.5, one seed's
  electron-carried part alone 2.8× Geant4's total); W rows carry ±28–35% in Geant4. Not usable as
  validation points.
- Gated: `tests/reference_fe_w_forward_3d.rs` holds Fe 0.5 / 1 mm at 10k/bin (bands
  0.913–1.089 / 0.694–1.205, mean ± max(4σ, 5%) over seeds 1–4).

## M16 — The analog chain's heavy tail was where conversions are sampled, not a weight

After the pre-capture daughter fix (`docs/ADJOINT_FIX_STRATEGY.md` Phase 7, item 4) the
production analog chain (`adjoint_point_species_spectrum`, no mesh) reads the right mean,
but behind Al 10 mm its photon-carried dose was carried by single histories: 24 seeds ×
20 000 of `adjoint_production_shell_fom` (`tests/conv_daughter_roulette_probe.rs`) gave
0.003–0.17 rad/day and one seed 2.06 (seed-to-seed rel. SD 3.3).

### The instrument

`SRTC_ADJ_LINEAGE_TRACE=<score>` (diagnostic, `workflow.rs`): every particle of an adjoint
history carries its ancestry (species, birth energy, birth weight); any particle whose own
score exceeds the threshold prints it. `SRTC_FOM_SEED_LIST` in the probe re-runs one seed.

What it showed, Al 10 mm:

- **No weight grows.** Adjoint photons keep their source weight (117 in this run) along the
  whole flight; the forced γ†→e† daughter takes `w·cross/σ_coll`, which is ≤ 4.3 (median
  0.32) — the transposed bremsstrahlung row can exceed the photon's own σ_t at low energy.
  The energy-measure factor (`SRTC_ADJ_CONV_MEASURE`) is off by default and
  `adj_conv_boost` belongs to the sampled path, not the forced one. Daughters above the
  parent's window are not the issue either: nothing is split or rouletted in the
  offending lineages.
- **The 2.06 seed is one history**: a 65 keV source photon converts to a 69 keV adjoint
  electron (×2.1) within that electron's ~40 µm range of the outer surface, escapes at
  80 keV and is folded against the soft end of AE9 — 94% of the seed's photon-carried dose.
  Over six ordinary seeds the ten largest photon-lineage scores were half of the total.

The collision estimator places conversions only at photon collision sites, so the escape
skin (tens of µm for the soft electrons that dominate the fold) is hit once in thousands
of histories — the same skin problem as M12, now in the analog chain.

### The fix

`SRTC_ADJ_TL_CONV` (default on, `track.rs::bank_adjoint_photon_track_conversion`): an
adjoint photon banks its conversion along every flight segment, one daughter per segment
at a point drawn from a uniform + exit-exponential mixture (`importance::
exit_biased_point`; exponential scale the daughter's CSDA range, only on segments that end
on a surface, half the samples), with weight `w·cross/q(s)`. Unbiased for any `q`
(expectation `w·cross·ℓ`, exactly the collision estimator's per-cm rate) and bounded by
`2·w·cross·ℓ`. It costs nothing measurable (idle box, 24 × 20 000: Al 10 mm 14.4 → 14.3 s,
Fe 2 mm 16.3 → 16.0 s), so the FOM gain is the variance ratio. 24 seeds × 20 000, γ-carried rad/day, against the two-step mesh (default
resolution, 8 seeds):

| case | collision | track-length | FOM γ | mesh | TL ÷ mesh |
|---|---|---|---|---|---|
| Al 10 mm | 0.127 ± 0.085 | 0.107 ± 0.008 | ×77 | 0.111 ± 0.007 | 0.97 ± 0.09 |
| Al 5 mm | 0.127 ± 0.031 | 0.178 ± 0.016 | ×7.4 | 0.193 ± 0.007 | 0.92 ± 0.09 |
| Fe 2 mm | 0.088 ± 0.023 | 0.071 ± 0.008 | ×5.6 | 0.080 ± 0.004 | 0.89 ± 0.11 |
| Fe 10 mm | 0.033 ± 0.015 | 0.033 ± 0.005 | ×8.3 | 0.036 ± 0.002 | 0.91 ± 0.15 |

Al 10 mm per seed is now 0.045–0.187 (rel. SD 0.37). At 4× the histories (8 seeds × 80 000)
it is 0.084–0.158, rel. SD 0.24 against the 0.19 a finite-variance estimator would give
(the 8-seed SD is itself uncertain by ~25%), mean 0.109 ± 0.009 against the mesh's 0.111:
the scatter now shrinks as 1/√N, which the collision estimator's did not. The same 80 000-
history run shows one seed of the ELECTRON-carried part at 3× the others (0.032 vs 0.010) —
a separate, electron-only lineage tail, not looked at here.

### What this changes in the reading of earlier entries

- The analog chain and the mesh now agree within statistics in Fe too (Phase 7 quoted
  0.72 / 0.68 at Fe 2 / 10 mm for the collision estimator); since the mesh is itself
  10–25% high at default resolution (M13–M14), the analog chain is no longer known to
  under-read the photon-carried dose by more than its noise.
- At Al 10 mm the analog chain's γ FOM (4.5) is now comparable to the mesh's (3.3, both on the loaded box),
  with no resolution knob and no memory cost.
- Open: Fe 10 mm is still the widest (per seed 0.002–0.08). Most Fe photon flights end in
  a collision before the surface, and those segments are sampled uniformly; an
  expected-track-to-boundary form (one daughter per flight over `[0, D]`, weight
  `w·cross·e^{−σs}/q(s)`) would cover them at one boundary query per flight.

## M17 — The "high-Z adjoint over-read" was a point compared with a ball (2026-11-29)

Against the shell-convention Geant4 rows the 3D point adjoint read Fe 1.30 / 1.34
(0.5 / 1 mm), Cu ~1.3 and W 0.5 mm 2.45, while the 3D forward in the same shell
geometry read 1.00 / 1.02. The excess was taken to be in the adjoint electron leg.
It was not.

**Instrument.** `sphere_forward_electron_probe::ae9_material_sphere_forward_and_adjoint`
gained `SRTC_PROBE_SHELL` (R of shield outside the ball), `SRTC_PROBE_E0` (a ±2% line
in place of AE9), `SRTC_PROBE_DET_MM`, `SRTC_PROBE_ADJ_BALL`, `SRTC_FOLD_OUT`, and the
fold's source area now uses the true outer radius (R + ball in shell mode; it used R,
1.21–1.44× low). Library diagnostics: `SRTC_ADJ_SPECTRUM_OUT` (adjoint score by birth
group), `SRTC_FWD_DET_IN_SHIELD` (fill the forward's ball with the shield material),
`SRTC_CHMS_E_MIN`, `SRTC_E_CSD_E_FRAC` (an electron ΔE ≤ f·E step cap, soft-only).

**What was ruled out** (Fe 0.5 mm, 1 MeV line, point adjoint ÷ forward fold 2.35):
forward straggling off 3.37; S-ratio climb toll off 3.86; E-measure toll off 35.5 (it
carries the normalisation); discrete brems off 2.84; `SRTC_ADJ_CHMS_TRANSPOSE` 2.08;
exact transposed CSD step 2.43; CH-MS floor 0.1 → 0.02 MeV 1.96; hard elastic off
2.38. With ALL angular scattering off and an energy step cap (without the cap the
step spans the shield and the test is void), the point read **1.068**: the climb and
its tolls are right; the excess appears with scattering.

**The cause.** The adjoint scores at a point behind exactly R; the forward and Geant4
tally a 0.1 mm Si ball, and a chord that reaches the ball off-axis crosses more than R
(0.59 mm to graze it behind 0.5 mm). Where the dose falls by e every ~0.1–0.25 mm —
range-end electrons, which is what AE9 is behind high Z — the ball average sits far
below the centre point. With the forward's ball shrunk to 0.02 mm the forward fold was
4.03e-10 (Fe ball) / 4.11e-10 (Si ball) against the point adjoint's 3.31e-10 (0.82):
reciprocal, and the ball's material irrelevant at that size.

**Fix (harness, not physics).** `spherical_adjoint_dose_ball_cm` models the Geant4
shell geometry — a Si core of the row's `det_mm` inside R of shield
(`build_spherical_shell_geometry_with_core`), the adjoint born uniformly over it
(`adjoint_volume_detector_id`) — and `reference_fe_w_dose_depth` uses it for both
species. AE9 against the shell rows, ball adjoint (forward in brackets):

| row | ball adjoint ÷ G4 | (forward) | point adjoint, before |
|---|---|---|---|
| Fe 0.5 / 1 mm | 0.961 / 1.000 (sd 0.007 / 0.009, 4×4 seeds) | 0.99 / 0.98 | 1.30 / 1.34 |
| Cu 0.3 / 0.5 / 1 mm | 0.94 / 0.95 / 1.02 | 0.96 / 0.94 / 0.98 | — / 1.36 / 1.32 |
| W 0.5 mm | 1.397 (sd 0.008; reference 6.5% RSD, report-only) | 1.36 ± 0.15 | 2.45 |
| Al 1 / 2 mm | 0.83 / 0.84 | 0.92 / 0.91 | 1.00 |

Tungsten's remaining excess is shared by the forward (physics, open). Aluminium now
reads low: the adjoint matches its fold (0.98 / 1.00), the thin-Si response falls ~8%
short of the ball's energy deposit, and the forward itself reads 0.92. The old Al 1.00
was the point/ball factor (1.20 at 1 mm, below) hiding both.

**Consequences.**
- The point is still the right production quantity: the dose at the centre behind R
  is what Shield2Dose and OLTARIS define. Neither Geant4 convention is that point —
  the solid rows read it low, the shell rows high — so a point engine must be compared
  through a model of the ball, or against a point reference.
- The 1D `Spherical4Pi` is a point engine. Its Fe/Cu 1.45–1.75 against the shell rows
  carries the same factor (point/ball ≈ 1.36 at Fe 0.5 mm), and its electron ramp was
  refit on the aluminium shell rows on 2026-11-28 — i.e. to a ball average. Not
  changed here; it needs a point reference first.
- `solid_si_sphere_forward_material_mm` applied the ALUMINIUM exit correction to any
  shield unless `SRTC_SPHERE_NO_EXIT_CORR=1` was set (it misled this investigation's
  first forward number). It now applies it to aluminium shells only;
  `solid_si_sphere_forward_material_mm_with(.., exit_correction)` makes it explicit.

**New gates** (`tests/reciprocity_absolute_3d.rs`, ledger suite
`reciprocity_absolute_3d`):
1. Absolute forward ↔ adjoint reciprocity, ball geometry, mono lines at ~⅓ and ~⅔
   range. The old `electron_reciprocity` compares depth shape only, in Al only, and
   passed while the point read 2–3× its fold. Measured adjoint ÷ forward fold: Al 1 MeV
   0.7 / 1.4 mm 1.016 / **0.848**; Fe 2 MeV 0.5 / 1 mm 1.079 / 1.054; W 2 MeV 0.25 /
   0.5 mm **1.304** / 0.915 ± 0.12. Two open gaps, pinned: W at a third of the range
   30% high, Al at two thirds 15% low.
2. Every `shell_*` reference declares `GEOMETRY=shell` with a small ball, and no
   harness reads those rows with the point adjoint (1D files listed as known).
3. Point ÷ ball factor under AE9: Al 1 mm 1.198 ± 0.005, Fe 0.5 mm 1.357 ± 0.011.

**Re-pinned** (`reference_fe_w_dose_depth`, four base seeds × 4): every Fe/W band
moved to the ball adjoint, protons included (the ball moves them 1–4% down, Fe
0.91–0.96, W 0.86–0.95). Rows whose Geant4 RSD is ≥ 5% (Fe 2 / 10 mm, both W
electron rows) are printed, not gated, and an SRTC estimate above 5% RSD on a gated
row fails. The Fe ±35% target test is no longer ignored; W's stays ignored because
both its reference rows are report-only.

**First Geant4 point row** (`scripts/run_point_reference.py`, track-length
estimator, ln D linear in r_det over 0.1 / 0.05 / 0.025 mm): Fe 0.5 mm point
103.6 ± 3.1 rad/day, point/ball(0.1 mm) 1.384 — SRTC's own point/ball there is
1.357. Against it the 3D point adjoint (91.3) reads 0.88 and the 1D `Spherical4Pi`
(1.47 × 70.97 ≈ 104) about 1.0: the 1D Fe "over-read" was the ball as well.


## M18 — The 1D `Spherical4Pi` ramp against the point rows, with a material term (2026-12-01)

**Point rows.** `run_point_reference.py` was run on PE 3 / 5 / 7, Al 0.5 / 1 / 2 / 3,
Fe 0.3 / 0.5 / 1, Cu 0.3 / 0.5 / 1 and W 0.2 / 0.3 mm (`reference/point_ae9/`;
Al 3 and Cu 1 mm topped up with an independent seed, `merge_point_topup.py`), all at
2.9–4.9% standard error but PE 7 mm (10.3%, and its 0.05 mm radius reads below the
0.1 mm one: slope +0.22/mm where every other low-Z row is −2.2 to −2.9/mm).

**Required strength.** The 1D dose is exactly linear in the ramp strength s
(transmission 1 − s(1 − full)), so the s each row needs follows from two runs at s = 0
and s = 1: PE ~0.2, Al 0.37–0.60, Fe 0.71–0.76, Cu 0.71–0.83, W 0.90–0.92 — rising with
Z at equal radiation lengths (Al 2 mm and Cu 0.3 mm: both X ≈ 0.021, s 0.51 vs 0.71),
and only slowly with X inside one material. No function of X alone fits; neither does
one of areal depth (Al 1 mm and Cu 0.3 mm: both 0.27 g/cm², s 0.51 vs 0.71).

**Fit.** s(X, Z_s) = min(1, √(min(X, X_r)/X_r)·(m + (1 − m)·min(1, X/X_f))),
m = 1 − (1 − m₁₃)(Z_s/13)^−p, with Z_s = Σ w Z(Z+1)/A ÷ Σ w Z/A − 1 (multiple
scattering over stopping; Z for an element). Weighted least squares on ln(1D/G4), Geant4
and a 2% 1D error in quadrature, PE 7 mm out: X_r 0.0096, m₁₃ 0.48, p 0.61, X_f 0.155,
χ² 29 / 10 dof. A variant rising in areal depth instead of X fitted the same (χ² 25).
Seeds 1–4: every gated row 0.89–1.17 (was Al 0.76–0.88, PE 0.60–0.77, W 1.65–2.03).

**Radiation lengths.** `radiation_length_g_cm2` took Dahl's single-element formula at
the compendium's atom-averaged Z and A — PE X₀ 66 g/cm² (PDG 44.8), water ~59 (36.1).
It is now 1/X₀ = Σ wᵢ/X₀ᵢ from the element rows (`materials::ElectronConstants`,
unit-tested against the PDG table); elements are unchanged. That alone moved the deep
PE 20 mm photon-carried 1D dose from 0.50 to 0.63 of Geant4, and it also feeds the 3D
light-ion / electron Highland steps in compounds.

**Consequences.** Against the r ≥ 0.1 mm ball rows the 1D now reads the point ÷ ball
factor high (Al 1.11–1.44, PE 1.42–1.91, Fe 1.33 / 1.41, Cu 1.27–1.52), re-pinned in
`dose_depth_materials`; W 0.5 mm 0.34 → 0.73 (X 0.143 is no longer past saturation);
Shield2Dose 0.97 / 0.95 / 1.21 at Al 1 / 2 / 4 mm (4 mm has no point row).

## M19 — Scattering from partial-wave cross sections, and a better reference (2026-12-29, issue #142)

**Symptom.** 1 and 2 MeV electrons in Al read 0.85–0.98 of the `FTFP_BERT_EMZ` sphere rows.

**Reference.** Geant4 was rerun with every elastic scatter followed (`FTFP_BERT__SS`, the
same spheres and 3M events: `reference/mono_e1_ss`, `mono_e2_ss`). Its dose is 0.94–1.00
(1 MeV) and 0.89–0.97 (2 MeV) of the EMZ rows, so most of the shallow deficit was the
condensed scattering of the reference. The deficit near the end of the range was SRTC's.

**SRTC.** Three errors in `electron_msc`:

- atomic electrons counted as fixed charges, Z(Z+1); they recoil, so an electron
  scatters off them only to 35–40° (`recoil_transport_loss`, Møller);
- strength and angles came from Molière screening with the McKinley–Feshbach factor, which
  has half of tungsten's large-angle scattering, and hard scatters took plain Rutherford
  angles. Both now come from the ELSEPA partial-wave cross sections Geant4 carries
  (`src/mc3d/elastic_partial_wave.csv`, written by `geant4/elastic_tables/extract.py`);
- the strength was held at its value at the start of a step. It now grows along the path as
  the electron slows (falls, for an adjoint one): `exp(growth · s)`, integrated over the
  distance travelled for the hard flight, the angular cap and the soft deflection
  (`strength_growth`). A first version took the energy at a nominal step length instead;
  at 50 MeV that length is centimetres, scattering came out about four times too strong,
  and `reference_phits_angular` caught it.

Cost: 1.37 times the CPU on a forward electron run (3 MeV band, 1 mm Fe sphere), 1.3 on an adjoint one.

No fitted parameter. `SRTC_E_MSC_NO_MOTT` is gone with the factor it switched off.

Sphere dose, SRTC ÷ Geant4 single scattering (16 seeds; before: 2 MeV 8 seeds):

| | 1 MeV, 0.3 / 0.6 / 1 / 1.4 / 1.8 mm | 2 MeV, 0.5 / 1 / 2 / 3 / 4 mm |
|---|---|---|
| before | 1.01 / 1.01 / 1.01 / 0.96 / 0.85 | 1.03 / 1.00 / 1.01 / 0.96 / 0.93 |
| after | 1.01 / 1.00 / 1.02 / 1.03 / 0.97 | 1.04 / 1.00 / 1.01 / 1.04 / 1.06 |

Single electrons at normal incidence, 48 000 histories, Geant4 single scattering → SRTC:

| | backscatter | depth at 50% energy (cm) | depth at 20% energy (cm) |
|---|---|---|---|
| Al 0.3 MeV | .125 → .123 | .01439 → .01443 | .01595 → .01606 |
| Al 1 MeV | .093 → .089 | .07382 → .07445 | .08521 → .08622 |
| W 1 MeV | .439 → .442 | .00655 → .00657 | .00730 → .00741 |

**Open: thin walls under trapped electrons.** Behind the walls of `adjoint_electron_deep_dose`
the adjoint moved from 0.94 / 0.99 / 0.93 to 1.05 / 1.09 / 1.02 of Geant4 (Al 2 mm and Fe 1 mm
with the thin detector, Al 2 mm with the ball). Iron got worse. Narrow bands of source energy
through the same walls, thin detector, SRTC ÷ `FTFP_BERT_EMZ` (errors about 1–2%), before → after:

| | Al 1.7–2 MeV | Al 2.5–3 | Al 4–5 | Fe 1.9–2.2 | Fe 2.8–3.2 | Fe 4.5–5.5 |
|---|---|---|---|---|---|---|
| forward | 1.01 → 1.01 | 1.00 → 1.00 | 0.95 → 0.95 | 1.01 → 1.07 | 1.01 → 1.05 | 1.00 → 1.00 |
| adjoint | 0.95 → 1.03 | 0.98 → 1.00 | 0.87 → 0.86 | 1.00 → 1.12 | 1.01 → 1.06 | 0.94 → 0.95 |

- Geant4 single scattering does not close it: ÷ EMZ 1.005 ± 0.008 (Al), 0.972 ± 0.012 (Fe),
  0.958 ± 0.014 (Al, ball).
- Not the detector: Geant4's arriving electrons × `finite_detector`'s response give Geant4's
  dose to 0.96–0.995.
- Not the step: a cap of 1% of the energy per step leaves Fe at 1.12 / 1.06.
- What moved iron: the angles of hard scatters. Forward Fe 1.9–2.2 MeV, electrons arriving,
  ÷ before (± 0.007): all changes 1.05; with Rutherford angles put back 1.01; without the
  growth along the step 1.07; without electron recoil 1.04. Rutherford angles scatter too
  much at large angles, and 3% more scattering is worth 7% here, so the 1.00 before was
  most likely that error cancelling an excess whose own cause is not found.
- The low Al 4–5 MeV row was there before. Forward, it is the knock-on electrons that are
  off by default: 0.95 → 1.06 with `SRTC_ELECTRON_DELTA=1`, and electrons of 0.2–1 MeV from
  0.59 to 1.02. The adjoint has no counterpart and loses 7–9% more, unexplained.

**Open.** Al stops about 1% deep, and its 1 MeV backscatter is 4% low. Against the EMZ rows
2 MeV at 1 mm still reads 0.89: that row is 11% above single scattering.

## M20 — Engine faults, and an exit ramp fitted to single scattering (2027-01-01)

**Bremsstrahlung angle.** The code meant `G4ModifiedTsai` but divided by its constant, so
angles were almost twice too wide. Geant4's most accurate electromagnetic physics, which
every reference here uses, has the newer `G4Generator2BS`; all four places that emit now
use it. Deep photon-carried dose behind Fe and W rises by about 10%, away from Geant4 in
most `adjoint_electron_deep_dose` rows: the wide angle was hiding part of an excess.

**Other faults.** Splitting by importance or weight now keeps the mean weight for any
ratio (`weight.rs`). A white boundary source no longer weights a group twice
(`forward_source.rs`). The 1D draws radiative loss as single photons instead of a Gaussian
cut at zero, which lost 5 MeV electrons a third more energy than the tables. The raytrace
makes reaction products evenly along a step.

**The 1D and raytrace ramp.** Refitted to the single-scattering point rows
(`VALIDATION.md`, "Point rows with single scattering"). Compared one electron at a time
(0.05–1 MeV, Al, Fe and W, 18 cases), the 3D forward engine agrees with Geant4 single
scattering: depth 0.97–1.03, sideways spread 0.96–1.02; backscatter from Al below 0.3 MeV is
10% low. The 1D spectrum's excess below 0.2 MeV is the ramp's, which has one strength for all
energies. A term for arrival energy removes much of it but was not added: it would be one
more fitted number without physics in it.

**Open.** Behind W 0.5 mm the 3D adjoint reads 1.44 of the new point row and 2–3 times
Geant4 below 0.1 MeV, although single electrons scatter correctly. Not explained. Next: the
forward 3D spectrum beside the adjoint's, and source electrons apart from photon-made ones.
