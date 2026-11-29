# Single Adjoint-Electron Track — SRTC vs Geant4

A track-level comparison of the reverse (adjoint) electron walk, to isolate the
three ingredients: **CSD** (energy gain along the path), **scattering** (angular
diffusion), and **scoring** (reaching the source). Same geometry: 2 mm Al shield,
1 mm detector.

## Running it

Both engines emit the **same JSON schema**, so the walks can be put side by side
without either one's text format in the way:

```bash
# SRTC: one history (or many), JSONL on stdout or --output
./target/release/srtc debug-adjoint-track --seed-energy 0.3 --source-energy 1.0 \
    --shield-mm 2 --n 200 --summary-only

# Geant4: the app's own /tracking/verbose 1 output
cd geant4/sphere_dose_adjoint && ./build/exampleRMC01 single_track_adjoint_electron.mac

# side by side (accepts Geant4 verbose text or JSONL on either side)
python3 scripts/adjoint_track_diff.py --run-srtc --n 200 \
    --geant4 geant4/sphere_dose_adjoint/reference/adjoint_electron_tracks.jsonl
```

`scripts/adjoint_track_sweep.py` runs the same comparison over a grid of seed
energies and shield thicknesses, pinning Geant4 to each energy with a generated
macro — that is what produced the P1 tables at the end of this document.

`scripts/adjoint_track_diff.py` prints the three-ingredient table below and exits
non-zero when an ingredient is outside `--tolerance`, so a fix can be gated on it
rather than eyeballed. It parses multithreaded Geant4 output (workers interleave;
tracks are demultiplexed per worker) and filters to `adj_e-` by default — the app
also emits `adj_gamma` tracks, which are near-straight and would dilute the
electron detour. `geant4/sphere_dose_adjoint/reference/adjoint_electron_tracks.jsonl` is
a committed reference run, so the comparison works without Geant4 installed.

The older entry points still exist: the SRTC dump as an `#[ignore]`d test
(`cargo test --release --features geometry_3d adjoint_electron_single_tracks --
--nocapture --ignored`), and the trimmed example track at
`geant4/sphere_dose_adjoint/out/single_adj_electron_track_example.txt` (in a
gitignored directory, so it may not be present) — which is an **excerpt**, so the differ reports its scoring row as INCONCLUSIVE rather than
letting a truncated track read as a history that failed to score.

## Geant4 adjoint electron (reference)

```
Step   Z(mm)  KinE(MeV)  TrackLeng  Process
 0    -0.396    2.03      0         initStep
 1    -0.496    2.26      0.17      Inv_eIon     (reverse CSD)
 2    -0.691    2.35      0.387     Inv_eIon
 3    -1.06     2.54      0.841     msc          (multiple scattering)
 4    -1.37     2.67      1.25      msc
 5    -1.53     2.72      1.47      Transportation → World  (exits shield → scores)
```

The adjoint electron **penetrates the shield forward** (Z: −0.40 → −1.53
monotonically), gaining energy via `Inv_eIon` (~0.5 MeV/mm) with small-angle `msc`.
Straight-line displacement ≈ 1.42 mm for a 1.47 mm track — **detour ≈ 1.04**
(nearly straight). It exits the shield to the external source surface and scores.

## SRTC adjoint electron (op-split, seed 0.3 MeV → 1 MeV source)

```
i   z(mm)   E(MeV)   cosSrc   event
3   1.912   0.349    1.000    Collision
5   1.277   0.930    0.491    Collision      scattering, cosSrc dropping
7   1.270   1.352   -0.370    Collision      TURNED AROUND
8   1.957   1.752   -0.891    Collision      heading back to the detector
9   2.000   1.785            DetectorCrossing
12  2.001   1.785            Death           never reached source, NO score
```

The adjoint electron **over-diffuses and turns around** — cosSrc (deflection
cosine to the source axis) goes negative and it heads back to the detector. It
never reaches the source region, so it **never scores**. Its energy gain is tied
to the long wiggly path, so it overshoots the 1 MeV source energy.

## Diagnosis

| ingredient | Geant4 | SRTC | verdict |
|---|---|---|---|
| **CSD** (energy gain) | ~0.5 MeV/mm, `Inv_eIon` | ~0.5 MeV/mm | **OK** — rate matches |
| **Scattering** | `msc`, detour ≈ 1.04 (near-straight) | over-diffuses, **turns around** | **BROKEN** |
| **Scoring** | exits shield → scores | dies at detector → no score | broken *because of* scattering |

**The adjoint's problem is the scattering (Bug B over-diffusion), not the CSD.** The
energy-gain rate matches Geant4; the electron simply cannot stay pointed at the
source because it over-scatters, so it never reaches the source to score — which
concretely produces both the ~3× shallow over-prediction and the deep collapse.

## Fix direction

CH-MS (the condensed-history multiple-scattering fix, Bug B) is currently
**forward-only** (`track.rs` gates `msc` on `mode == Forward`). Geant4 applies
`msc` to the adjoint electron too. So the fix is to **extend CH-MS to adjoint
electrons** — the same screened-Rutherford condensed history, on the reverse walk.
This is a runtime change (no multigroup rebuild), unlike the matrix-transpose route,
and it directly addresses what the track comparison shows. The energy-gain (reverse
CSD) already matches Geant4 and needs no change.

## Outcome — CH-MS extended to adjoint electrons (commit 9b627a1)

The `msc` gate was opened to both modes (elastic scatter is mode-symmetric; the
reverse-CSD energy gain is untouched and already matched Geant4). Cross-species made
mode-aware (forward brems / adjoint conversion).

**Single-track (validated):** seed 2.0 MeV → 1 MeV source, 2 mm Al:
detour to source **1.41 (op-split) → 1.08 (CH-MS)**, vs Geant4 1.04. The adjoint
electron now penetrates near-straight and scores like Geant4 — the reverse
over-diffusion is fixed.

**Ensemble adjoint dose vs Geant4 (AE9, real but PARTIAL improvement):**

| Al mm | Geant4 | SRTC no-CHMS | SRTC CH-MS | CHMS/G4 (was) |
|------:|-------:|-------------:|-----------:|--------------:|
| 1.0 | 2.79e2 | 8.54e2 | 6.44e2 | **2.31× (3.07×)** |
| 10 | 1.12e-1 | 4.48e-3 | 4.12e-3 | 0.037 |
| 50 | 1.73e-2 | 7.7e-8 | 4.6e-5 | 0.003 (less collapsed) |

Shallow over-prediction 3.07× → 2.31× (~25 % better); deep collapse eased (electrons
penetrate deeper) but still 2–3 orders low. **CH-MS-for-adjoint helps but does not
fully fix the adjoint** — a residual ~2.3× shallow over-prediction remains, so there
is a further cause beyond over-diffusion (candidates: the mono-source energy-at-source
scoring / overshoot, adjoint birth-weight normalization, or the missing deep brem
tail). The reciprocity `shape_ratio@2mm` also improved (0.470 → 0.606), though its
`adj_norm` flattened — the reciprocity proxy is less trustworthy than the direct dose
comparison here.

## Chasing the residual — it is normalization, not single-track physics

Using the harness to compare energy-at-source and scoring against a batch of Geant4
adjoint tracks (`/tracking/verbose`, birth→exit energy):

- **Energy gain (reverse CSD) matches.** Geant4 adj_e- gain rate 0.47–0.65 MeV/mm;
  SRTC (CH-MS) 0.54 MeV/mm. Similar.
- **Low-energy turn-around is physical in BOTH.** Geant4's 0.03–0.04 MeV adjoint
  electrons scatter heavily (6–27 `msc`) and go back to the `SensitiveVolume`
  (detector) without reaching the source — exactly like SRTC's low-E seeds. Not a bug.
- **High-energy tracks penetrate and score in both**, near-straight (Geant4 detour
  1.04, SRTC CH-MS 1.08).

So with CH-MS the **single-track physics matches Geant4**. The residual ~2.3×
over-prediction is therefore in the **ensemble weighting/normalization**, not the
per-track physics. Two pieces of evidence pin it as **normalization**:

1. The over-prediction is **depth-constant** — SRTC/Geant4 ≈ 2.9–3.1× (no-CHMS) /
   ~2.3× (CH-MS) across 0.5–3 mm, then it rolls off. A constant multiplicative offset
   is a normalization signature; an *along-step* weight correction (∫(σ_adj−σ_fwd)dl)
   would grow with depth.
2. SRTC applies **no along-step adjoint weight correction** — the adjoint weight is
   set once at birth (`adjoint_initial_weight` = `detector_response(E)`) and stays
   fixed (single-track weight = 1.0 throughout); `adjoint_collision_weight` is ~1 for
   electrons (σ_s/σ_t ≈ 1). Geant4 carries the adjoint weight corrections in its
   framework.

**Next target: the adjoint birth-weight / dose normalization chain** (detector
response seeding → per-history → source fluence fold → rad/day), audited against
Geant4's adjoint normalization — a bounded normalization check, not a physics
rabbit hole. The **deep collapse** (≥8 mm, 2–3 orders low) is separate: the missing
bremsstrahlung / plural-scatter tail.

## Normalization audit (commit pending)

Traced the sphere-adjoint dose chain (`run_adjoint_material`): birth ∝ R(E), score =
w·fluence(E_src), ×conv → rad/day.

- **Birth-weight normalization is CORRECT.** The Population path overrides the birth
  weight to `w = ΣR` with `p(g) ∝ R(g)` (workflow.rs ~575), so `E[score] = Σ R(g)·I(g)`
  — proper importance sampling, no double-count. Ruled out.
- **`SphericalExitCorrection` (semi-analytic `spherical_4pi::electron_transmission`
  weight at the void→shield crossing)** is NOT the shallow over-prediction: dropping
  it (`SRTC_NO_EXIT_CORR=1`) makes 1 mm *worse* (2.31× → 4.11×). BUT it **double-counts
  the attenuation deep** now that CH-MS does the scattering in the MC — dropping it
  eases the deep collapse (10 mm 0.037× → 0.20×; 50 mm 4.6e-5 → 5.2e-4). It was
  calibrated for the *under-scattering* non-CH-MS transport; with CH-MS it should be
  reduced/removed for the deep tail. Diagnostic toggle `SRTC_NO_EXIT_CORR` kept.
- **The shallow ~2.3× survives both** — not birth-weight, not exit-correction. It is a
  depth-constant factor, most likely a **geometry/scoring convention** difference in
  the sphere comparison (4π isotropic adjoint launch vs Geant4's surface-source
  normalization), echoing the Bug C forward sphere-harness artifact. The clean way to
  settle it is the differential **exit-spectrum** comparison vs Geant4 (next), which
  localizes discrepancies by energy region rather than folding to one dose number.

## Measured, 2026-08-29 (200 SRTC histories vs 6 Geant4 adj_e⁻ tracks, 2 mm Al)

The hand-written diagnosis above, now as numbers the tooling produces:

| ingredient | SRTC | Geant4 | ratio | verdict |
|---|---|---|---|---|
| reverse gain [MeV/mm] (CSD) | 0.521 | 0.551 | 0.95 | **OK** |
| detour path/displacement (scattering) | 1.71 | 1.14 | **1.50** | **DIVERGES** |
| reached the source (scoring) | **0.000** | 0.667 | 0.00 | DIVERGES |

Per seed energy through the same shield (SRTC, n=200 each):

| seed | reverse gain [MeV/mm] | detour | left the shield | scored |
|---|---|---|---|---|
| 0.3 MeV | 0.542 | 2.45 | 63/200 | 0/200 |
| 1.0 MeV | 0.503 | 2.06 | 103/200 | 0/200 |
| 2.0 MeV | 0.521 | 1.71 | 133/200 | 0/200 |

Three things this settles, and one it opens.

**CSD is not the bug.** The reverse gain is ~0.5 MeV/mm at every seed energy,
within 5% of Geant4 — the rate the original hand comparison reported. It only
looked broken (0.22, ratio 0.40) while the free flight to the world boundary was
included in the path; see `summarize_track_in_shield`.

**Scattering is.** The detour ratio is 1.5–2.4× Geant4's, worst at low energy,
and it never approaches Geant4's near-straight 1.04–1.14 walk.

**Escaping and scoring are different failures.** A third to two thirds of
histories *do* leave the shield — and none of them score. That is new: the
original single-track dump showed a walk that turned around and died at the
detector, but in bulk most walks get out and still register nothing.

**The scoring row was an artifact — resolved below.** This harness gave the
source region a single mono-energetic line, and scoring is `weight × J(arrival
group)`, so only a walk landing in that one group could register at all.

## P1: distributions (2026-08-29)

`scripts/adjoint_track_sweep.py` runs the grid, pinning both engines to the same
seed energy — SRTC directly, Geant4 by narrowing `/adjoint/SetAdjSourceEmin|Emax`
in a generated macro. SRTC's source region gets a wide flat band
(`--source-lo/--source-hi`), which is what makes the score fraction a transport
measurement rather than a test of group-matching luck.

**1. The scoring machinery is fine.** With a band instead of a line, every
history that reaches the source region scores:

| seed | reached the source | scored (mono line) | scored (band) |
|---|---|---|---|
| 0.3 MeV | 63/200 | 0/200 | 63/200 |
| 1.0 MeV | 103/200 | **0/200** | 102/200 |
| 2.0 MeV | 133/200 | 0/200 | 133/200 |

So "reached the source" is the observable, and the P0 scoring row said nothing
about transport.

**2. Reaching the source falls off exactly where the dose deficit does.**
Fraction of adjoint histories that get back to the source region, n=200 per cell:

| 2 mm Al, seed | SRTC | Geant4 | SRTC/G4 | SRTC detour | G4 detour |
|---|---|---|---|---|---|
| 0.3 MeV | 0.315 | 0.545 | **0.58** | 2.45 | 1.59 |
| 0.5 MeV | 0.390 | 0.655 | 0.60 | 2.29 | 1.53 |
| 1.0 MeV | 0.515 | 0.870 | 0.59 | 2.06 | 1.21 |
| 2.0 MeV | 0.665 | 0.940 | 0.71 | 1.71 | 1.06 |
| 4.0 MeV | 0.795 | 0.965 | **0.82** | 1.49 | 1.04 |

| 1 MeV, shield | SRTC | Geant4 | SRTC/G4 | SRTC detour | G4 detour |
|---|---|---|---|---|---|
| 1 mm | 0.710 | 1.000 | **0.71** | 1.57 | 1.00 |
| 4 mm | 0.355 | 0.805 | 0.44 | 2.41 | 1.33 |
| 8 mm | 0.190 | 0.755 | **0.25** | 2.74 | 1.41 |

That is the same two-way dependence the dose-level deficit has — worse for softer
electrons, much worse for thicker shields (`VALIDATION_REFERENCE.md` §7: arrival
flux 0.31 at 0.15 MeV rising to ~1.2 at 5 MeV). **The dose deficit is the reverse
walk failing to get back to the source**, not the response function (already
exonerated at 0.90 closure) and not the scoring.

**3. The lead for P2: the detour excess is roughly constant.** SRTC's detour is
1.43–1.71× Geant4's across a 13× range of seed energy and an 8× range of
thickness — while Geant4's own detour is *not* the 1.04 of the original
single-track dump (that was one high-energy track); it runs 1.0–1.6 and grows
with thickness, as it should. A near-constant multiplier on the tortuosity points
at one over-strong scattering term rather than an energy-dependent kernel error.

**Secondary:** SRTC's reverse energy gain runs 0.48–0.75 MeV/mm against Geant4's
0.42–0.49 — matching at 2 MeV but 1.5× fast at 4 MeV. Worth a look once the
scattering term is settled, since gain and path length are coupled.

## P2: which term (2026-08-29)

**The over-scattering is the multigroup σ_transport being used as a
multiple-scattering angle**, and the fix already exists in the tree but is off.
`track.rs` says so in passing — *"the multigroup σ_transport is ~16× too strong
for MS"* — in the branch that replaces it with a Highland-anchored
screened-Rutherford condensed history (`electron_msc.rs`). That branch is gated on
`TrackOptions::electron_chms`, which defaults to **false** for electrons while
`proton_chms` defaults to **true**.

Turning it on (`SRTC_E_CHMS=1`) at 2 mm Al, n=200/cell, both engines pinned to the
same seed energy:

| seed | G4 detour | default | CH-MS | | G4 reached | default | CH-MS |
|---|---|---|---|---|---|---|---|
| 0.3 MeV | 1.588 | 2.447 | 2.086 | | 0.545 | 0.315 | 0.235 |
| 0.5 MeV | 1.528 | 2.285 | **1.529** | | 0.655 | 0.390 | 0.400 |
| 1.0 MeV | 1.205 | 2.057 | **1.256** | | 0.870 | 0.515 | 0.645 |
| 2.0 MeV | 1.060 | 1.706 | **1.059** | | 0.940 | 0.665 | 0.875 |
| 4.0 MeV | 1.038 | 1.486 | **1.008** | | 0.965 | 0.795 | 0.995 |

and across thickness at 1 MeV:

| shield | G4 detour | default | CH-MS | | G4 reached | default | CH-MS |
|---|---|---|---|---|---|---|---|
| 1 mm | 1.000 | 1.572 | 1.157 | | 1.000 | 0.710 | 0.760 |
| 4 mm | 1.327 | 2.412 | **1.334** | | 0.805 | 0.355 | 0.495 |
| 8 mm | 1.412 | 2.739 | **1.356** | | 0.755 | 0.190 | 0.430 |

The detour lands on Geant4's within a few percent everywhere from 0.5 MeV up,
including the thick shields where the default is 2× too tortuous. The escape
ratio goes from 0.58–0.82 to 0.93–1.03 above 2 MeV, and the deep deficit at 8 mm
halves (0.19 → 0.43 against Geant4's 0.755). It also closes the secondary gain
discrepancy: 0.48–0.75 MeV/mm by default, 0.40–0.49 with CH-MS, against Geant4's
0.42–0.49.

**The residual is below ~1 MeV, and it is a different failure.** At 0.3 MeV,
117 of 150 histories die at **z = 2.00 mm — the detector plane** — immediately
after a boundary crossing, with median weight 0.31 and having climbed 0.3 → 0.78
MeV. They turn around and leave through the far side. Straightening the walk
further does not recover them: with `SRTC_E_MSC_HARD_SCALE=0.1` the detour falls
to 1.14 (*below* Geant4's 1.588) while the escape fraction stays at 0.31.

**Read that residual with care — the harness penalises it.** The slab's far side
is `importance: 0.0` (`slab.rs`), so a backward excursion is killed on leaving the
detector face. The production geometry is a point detector at the centre of a
solid sphere, where the same excursion passes through the centre and out the other
side and can still reach the source; Geant4's sphere behaves the same way. So an
unknown part of the low-energy gap is geometric, not physics.

### Where P3 starts

1. Default `electron_chms` on and re-validate at dose level — the arrival-flux
   ratios, AE9 at 3/5 mm vs Geant4 (0.64/0.48 today), and the band table. The
   track-level evidence says this is the single highest-value change available.
2. Re-run the sweep in a sphere before attributing the sub-MeV residual to
   physics, so the backward-kill artifact is out of the measurement.

## P3: does it hold at dose level? (2026-08-29)

P2 named the term from track statistics. Whether to act on that is a dose
question, and the production path reads the same switch (`workflow.rs:205`), so
it can be answered without changing code. Solid Al sphere, Si point detector,
`SRTC_E_CHMS` off vs on:

**Against the external anchor** — AE9 electrons vs the committed Geant4 sphere
reference:

| shield | Geant4 [rad/day] | CH-MS off | ratio | CH-MS on | ratio |
|---|---|---|---|---|---|
| 3 mm | 15.180 | 8.672 | 0.57 | 11.607 | **0.76** |
| 5 mm | 1.346 | 0.622 | 0.46 | 1.136 | **0.84** |

**Against the geometry-matched forward** — the `550_53_5y` mission's electron leg
behind 1.08 g/cm², where the 1D forward (`spherical_4pi`) gives 478.9 rad:

| | electron | photon | total | adj/fwd |
|---|---|---|---|---|
| CH-MS off | 231.4 | 9.9 | 241.3 | 0.50 |
| CH-MS on | 368.9 | 14.3 | 383.2 | **0.80** |

The deep point gains most, which is what the track-level work predicted: the
histories CH-MS recovers are the ones that used to wander off before reaching the
source.

**But it is not uniformly better.** Narrow near-monoenergetic bands at the same
depth move the wrong way:

| band | forward | CH-MS off | CH-MS on |
|---|---|---|---|
| 1.5 MeV | 42.7 | 0.03 | 0.02 |
| 2.5 MeV | 1310 | 0.88 | **1.83** |
| 3.5 MeV | 2803 | 1.68 | **2.77** |
| 5.0 MeV | 6659 | 1.50 | 1.47 |

A full trapped spectrum improves while its mid-energy bands over-predict by
1.8–2.8×, so CH-MS is shifting where dose is credited across energy, not simply
scaling it up. That needs understanding before the switch becomes the default —
an environment weighted differently from AE9 could land on the bad side of it.

**Forward-side safety.** The switch is mode-symmetric (reciprocity needs the same
operator both ways), so flipping it moves forward results too.
`electron_backscatter` (4 guards, including the production-config one),
`electron_coupling`, and `electron_reciprocity` (the forward↔adjoint smoke gate,
which is the one that would catch an operator that stopped being its own
transpose) all pass with it on. It costs speed: the backscatter suite runs 36 s
off and 203 s on (~6×), and the reciprocity gate takes 22 minutes.

### Recommendation

Not flipped here. Three things would settle it: the full physics tier's electron
arm green with it on, an explanation for the mid-energy band overshoot, and the
sub-MeV residual separated from the harness artifact below. Until then
`SRTC_E_CHMS=1` is the documented lever, and on this evidence it is the right
setting for a deep-shield electron adjoint dose.

### The sphere check is still open

P2 left the sub-MeV residual unattributable because the slab kills backward
excursions (`importance: 0.0` behind the detector) where a sphere would not.
Reading it off production sphere runs does not work: the track recorder fills
with the first histories the adjoint launches, which are the top response group
(97 MeV births), so the energies that matter are never sampled. Neither existing
`SiDetectorMode` helps — `Thin` and `Transport` both leave vacuum behind the
detector. Separating it needs a harness geometry with shield material on both
sides of the detector, which is the next concrete piece of work.

## P4: the harness was half of it (2026-08-29)

P2 could not attribute the sub-MeV residual because the slab kills any reverse
history that turns around and crosses the detector plane — the region behind it
is `importance: 0.0`, while the production sphere and Geant4's sphere both let
that excursion carry on through material and come back.
`build_shield_slab_geometry_backed` puts the same shield material behind the
detector; `srtc debug-adjoint-track --backing-mm` selects it, and 0 reproduces
the original geometry exactly (pinned by `zero_backing_is_the_unbacked_slab`).

Escape fraction through 2 mm Al with 2 mm of backing — what a sphere of the same
shield gives on the far side — n=200 per cell:

| seed | Geant4 | original | +backing | +backing +CH-MS |
|---|---|---|---|---|
| 0.3 MeV | 0.545 | 0.315 (0.58) | 0.525 (**0.96**) | 0.525 (0.96) |
| 1.0 MeV | 0.870 | 0.515 (0.59) | 0.635 (0.73) | 0.720 (0.83) |
| 2.0 MeV | 0.940 | 0.665 (0.71) | 0.735 (0.78) | 0.905 (**0.96**) |

The two effects separate cleanly and neither is a second bug:

- **Below ~1 MeV the deficit was the harness.** At 0.3 MeV geometry alone takes
  the ratio from 0.58 to 0.96, and CH-MS changes nothing there (0.525 either
  way). The 117-of-150 deaths at the detector plane were the measurement, not
  the physics.
- **Above ~1 MeV it is the scattering term.** At 2 MeV backing alone gives 0.78
  and CH-MS carries it to 0.96.

With both, the reverse walk reaches the source within 4–17% of Geant4 across
0.3–2 MeV. That closes the escape observable: there is no third mechanism to
find in it, and what remains at dose level is the mid-energy overshoot P3
recorded, not a transport hole.

A generous 10 mm backing gives 0.680 at 0.3 MeV (1.25× Geant4), i.e. more
material behind the detector than a sphere would provide over-recovers — which is
why the table above uses the sphere-faithful 2 mm.
