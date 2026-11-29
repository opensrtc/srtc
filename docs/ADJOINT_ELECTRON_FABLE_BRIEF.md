# Brief: close the adjoint electron gap

Written 2026-11-23 for a dedicated session on this one problem. Read
[`DEFERRED_ADJOINT_ELECTRON.md`](DEFERRED_ADJOINT_ELECTRON.md) first — it says
which of the eight investigation documents are current and which carry figures
later work superseded. Reading them in directory order will cost hours.

## The job

SRTC's 3D adjoint under-predicts electron dose, worsening with depth and with
atomic number: against the Geant4 adjoint on a solid aluminium sphere with a Si
point detector it reads 1.01 at 0.54 g/cm² and 0.69 at 1.35, and at matched areal
depth 0.77 in iron, 0.56 in copper, 0.38 in tungsten. The target is a default
configuration whose electron arm is defensible against Geant4 across that range,
with the regression bands re-measured to match.

## Where this actually stands

Not at "derive a new kernel". That framing is from 2026-07-12 and the August
track-level work moved past it.

The dominant term is named — the multigroup `σ_transport` is far too strong for
multiple scattering — and a fix for it already exists in the tree: a
Highland-anchored condensed-history branch, `SRTC_E_CHMS=1`
(`TrackOptions::electron_chms`, read at `src/mc3d/workflow.rs`). It is measured
and it works:

| | CH-MS off | CH-MS on |
|---|---|---|
| AE9 vs Geant4 sphere, 3 mm | 0.57 | **0.76** |
| AE9 vs Geant4 sphere, 5 mm | 0.46 | **0.84** |
| Geometry-matched adjoint ÷ forward, 1.08 g/cm² | 0.50 | **0.80** |

It is still `default = false` for electrons (`proton_chms` defaults true). P3
named three conditions for flipping it; P4 closed one the same day. **Two
remain, and they are the work.**

### Blocker 1 — the physics tier's electron arm, green with CH-MS on

Mechanical but not free. The switch is **mode-symmetric** — reciprocity requires
the same operator in both directions — so turning it on moves *forward* results
too, and every electron band in `scripts/ci_run_tests.sh` has to be re-measured,
not just re-run. It is also slow: `electron_backscatter` goes 36 s → 203 s (~6×)
and the reciprocity gate takes ~22 minutes.

Several bands are pinned at known-bad values that CH-MS should *improve*. Those
pins must move, and their `#[ignore]`d flip-green targets re-checked — a pin left
at the old value will fail in the good direction and read as a regression.

### Blocker 2 — explain the mid-energy band overshoot

This is the real content. At 1.08 g/cm², adjoint ÷ forward by narrow source band:

| band | CH-MS off | CH-MS on |
|---|---|---|
| 1.5 MeV | 0.03 | 0.02 |
| 2.5 MeV | 0.88 | **1.83** |
| 3.5 MeV | 1.68 | **2.77** |
| 5.0 MeV | 1.50 | 1.47 |

A full trapped spectrum improves while its mid-energy bands over-predict by
1.8–2.8×. CH-MS is **redistributing where dose is credited across source energy,
not scaling it** — so an environment weighted differently from AE9 could land on
the wrong side of the switch. That is why it is not yet the default, and
shipping it without an explanation would be trading a known deficit for an
unknown bias.

The question to answer: is the overshoot CH-MS over-correcting, or a second error
that CH-MS merely uncovers by fixing the first? Note the 1.5 MeV band is pinned at
0.02–0.03 under both settings — that band's range falls short of the shield, so
its dose is carried by the straggling and bremsstrahlung tail, and CH-MS does not
touch it. Whatever explains 2.5 and 3.5 MeV probably has to explain why 1.5 and
5.0 MeV do not move.

## Instruments on this machine

Four independent references, which matters because any two can agree for a shared
wrong reason:

| | What it gives | How |
|---|---|---|
| **SRTC 1D forward** | geometry-matched forward, continuous-energy, no multigroup operator and no transpose | `srtc run`, `compare-shield2dose` |
| **Geant4 11.4.1** | forward *and* adjoint, committed references plus runnable apps | `geant4/sphere_dose{,_adjoint}/`; `scripts/run_*_sweep.py` |
| **PHITS 3.33** | independent forward | `SRTC_PHITS_BIN`, `tests/phits_fwd/` |
| **Shield2Dose (IRENE)** | committed dose-depth export | `test_spectrums/350x350x53_export/` |

> Geant4's adjoint has **no valid certification in aluminium at any depth**
> (commit `52d037d`): the sensitive volume nests inside the shield orb with no
> overlap check, and with a real shield aluminium diverges from 1 mm onward on
> rare enormous-weight histories. Fe/Cu/W are sound — 0.5%-converged at 2×10⁷ out
> to 12 mm, reproducing their own forward to 1.5–3.9%. **Anchor on the Geant4
> *forward*, or on Fe/Cu/W, not on the aluminium adjoint.**

### Single-history track comparison — the sharpest tool here

Both engines emit the **same JSON schema**, so reverse walks compare step for
step without either text format in the way.

```bash
# SRTC: single adjoint histories, JSONL; --n adds population statistics
./target/release/srtc debug-adjoint-track --seed-energy 0.3 --source-energy 1.0 \
    --shield-mm 2 --n 200 --summary-only

# Geant4: the app's own /tracking/verbose 1 output
cd geant4/sphere_dose_adjoint && ./build/exampleRMC01 single_track_adjoint_electron.mac

# side by side; accepts Geant4 verbose text or JSONL on either side
python3 scripts/adjoint_track_diff.py --run-srtc --n 200 \
    --geant4 geant4/sphere_dose_adjoint/reference/adjoint_electron_tracks.jsonl
```

Three things make this better than it looks. The differ separates the **three
ingredients a dose number folds together** — energy-gain rate (CSD), detour ratio
(scattering), and score fraction (whether the walk reaches the source at all) —
and exits non-zero outside `--tolerance`, so a fix can be *gated* rather than
eyeballed. `scripts/adjoint_track_sweep.py` runs it over a grid of seed energies
and shield thicknesses, generating the matching Geant4 macro per energy. And
`geant4/sphere_dose_adjoint/reference/adjoint_electron_tracks.jsonl` is committed,
so the comparison works without Geant4 installed.

**Use `--backing-mm`.** The unbacked slab harness sets `importance: 0.0` behind
the detector and kills any reverse history that turns around, where a sphere
would not. That artifact *was* most of the sub-1-MeV deficit (0.58 → 0.96 at
0.3 MeV with 2 mm backing). `--backing-mm 0` reproduces the original geometry
exactly, pinned by `zero_backing_is_the_unbacked_slab`. A generous 10 mm
over-recovers (1.25× Geant4), so 2 mm is the sphere-faithful choice for a 2 mm
shield.

One independent observable worth more than its cost, because it needs no
adjoint/forward normalisation at all and so cannot be confounded by the
convention mismatch that has cost this campaign twice: **point vs volume detector
dilution.** A thick detector is diluted by exactly the electrons that *stop*
inside it, so the size of the penalty measures how soft the arriving spectrum is.
Geant4 loses 2.45× going from a point to a 1 mm silicon ball at 2 mm Al; SRTC
loses only 1.46×. Closing that gap is a direct test of the arrival spectrum.

## Ruled out — do not re-derive these

Each was tried with evidence (`ELECTRON_PHYSICS_HANDOFF.md` §0,
`ADJOINT_FIX_STRATEGY.md`):

- The S-evaluation, midpoint and destination variants.
- The σ_csd free-flight subtraction — mode-symmetric, so it cannot break the tie.
- Per-step angular shape via the central limit theorem.
- The flow-Jacobian adjoint weight — right idea, measured ~10× too weak. The
  retired `SRTC_E_CSD_JACOBIAN` implementation was also broken and caused an
  overnight hang.
- **The entire matrix-CSD / sub-grouped-transposed-CSD family** (PR #76). Matrix
  CSD is reciprocal but front-loads the forward: mx/op goes 1.47 → 0.007 with
  depth. A fresh session will re-derive this within the hour if it does not read
  this list.
- Condensed-history MS as a wholesale *replacement* for the multigroup operator
  (reverted). CH-MS as a gated branch is a different thing and is live.

## Traps

**Quote the detector convention and the transport geometry with every ratio.**
Point vs volume is worth up to 2.5×; `straight_ahead` vs `spherical_4pi` is worth
2.53× at 3 mm and 3.64× at 5 mm for electrons. Together that is more than a
factor of eight — larger than the discrepancy being chased. The references were
generated in `spherical_4pi`; the CLI default is `straight_ahead`.

**The job count changes the answer.** `TransportEngine::run` seeds differently on
its sequential and parallel arms — 0.8% apart in dose at 4000 histories — and the
default job count comes from the machine's parallelism. Fix `--jobs` across any
A/B, or the comparison carries that noise. Pinned in `tests/reproducibility.rs`.

**Editing `srtc-data/src/` invalidates every built physics library**, even for a
change with no physics in it. A rebuild is ~1 minute via
`./scripts/fetch_physics_data.sh`, but it will surprise you mid-session.

**`SRTC_REQUIRE_DATA=1` turns a skipped test into a failure.** Worth setting
while measuring, so a silently-skipped electron test cannot read as a pass.

**Check figures against a live test before trusting them.** Two claims in
`docs/VALIDATION.md` were found unsupported on 2026-11-23 while writing the white
paper; both are corrected, and one — 3D multigroup forward proton stopping — is
still marked unconfirmed.

## Done looks like

1. A default configuration whose electron arm is defensible against Geant4 across
   0.5–10 mm aluminium and across the Z spread, with `./scripts/ci_run_tests.sh
   all` green and the bands re-measured rather than widened.
2. An explanation for the mid-energy behaviour that predicts which other
   environments are affected — not just a setting that improves AE9.
3. `tests/adjoint_regression.rs::electron_reciprocity_shape_ratio_is_flat`
   un-`#[ignore]`d, or a written argument for why it is the wrong target.
4. The `#[ignore]`d flip-green targets across `reference_adjoint_dose`,
   `reference_fe_w_dose_depth`, `dose_depth_materials` and
   `deterministic_raytrace` re-checked — some should now pass.
5. `docs/VALIDATION.md` and `docs/DEFERRED_ADJOINT_ELECTRON.md` updated, and the
   superseded documents marked.

A result that says "CH-MS cannot be the default, and here is the measurement that
shows why" is a good outcome. So is finding that the mid-energy overshoot is a
second defect with its own fix. The bad outcome is flipping the switch because
AE9 improved.

## On approach

The ordering in `DEFERRED_ADJOINT_ELECTRON.md` is one person's guess, and six
serious attempts say the obvious orderings are exhausted. Take the evidence, the
ruled-out list and the constraint that the forward operator must not regress, and
choose the attack. Where this brief is more specific than the evidence supports,
the evidence wins.
