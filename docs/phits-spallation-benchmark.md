# PHITS thick-target spallation benchmark

> **2026-12:** the multigroup build no longer has the Phase 3 spallation
> extension this benchmark calibrated (linear multiplicity growth to A/4, a 15%
> hard-cascade fraction) nor the 40% evaporation blend of the (p,xn) spectrum.
> Above 200 MeV every hadron production table now comes from the Geant4 tables
> (`srtc-data/src/multigroup/g4_region.rs`); below, from the evaluations alone.
> The benchmark stays a comparison, not a calibration.

Reference benchmark for **validating and calibrating** the SRTC multigroup
proton→neutron source — Phase 2 (≤200 MeV, JENDL MF6) and especially the **Phase 3
spallation extension** above the ~200 MeV evaluation cap. The AP9/Shield2Dose
comparisons cannot exercise Phase 3: only ~0.8% of AP9 protons exceed 200 MeV, so
the GeV spallation regime (which dominates GCR) is untested there. This benchmark
fills that gap.

## Setup

`tests/phits_fwd/phits_spallation_gen.py` writes a PHITS 3.33 deck: a
mono-energetic **proton pencil beam** into a thick **Fe** (or W) cylinder — long
enough to stop the beam and contain the cascade — with a `[T-Track]` neutron
energy spectrum in the target.

```bash
python3 tests/phits_fwd/phits_spallation_gen.py \
    --energy-mev 500 --material Fe --maxcas 20000 --out decks/spall/fe_500.inp
source scripts/phits_env.sh          # resolves PHITS_SH (set PHITS_ROOT if yours differs)
cd decks/spall && "$PHITS_SH" fe_500.inp   # → neutron_track.out
```

PHITS uses its default intranuclear-cascade + evaporation event generator above
the tabulated data range, so its neutron spectrum is the trusted reference for the
full 1 MeV → GeV range.

## Reference result (500 MeV proton on Fe, first look)

Neutron spectrum in the target — the classic spallation shape:
- **evaporation peak ~2.75 MeV** (soft, isotropic — dominates the flux),
- **hard cascade/pre-equilibrium tail to ~230 MeV** (the deep-penetrating component
  the Phase-3 extension exists to reproduce).

Run at higher `maxcas` for the high-energy tail statistics; scan
`--energy-mev 100 200 500 1000` to map the yield-vs-energy curve.

## SRTC comparison

The SRTC counterpart is the **multigroup p→n source** built by
`proton_neutron_production` (`srtc-data/src/multigroup/mixing.rs`) and written into
`t_forward`:

- **Neutron yield** per proton group `g_p`: `Σ_gn t_forward[p(g_p)][n(g_n)]` /
  (proton nonelastic). Compare to PHITS neutrons/proton vs incident energy — this
  validates the Phase-2 multiplicity and the **Phase-3 linear-growth slope + A/4
  cap**.
- **Emission spectrum** shape: `emission[g_p][g_n]` vs the PHITS neutron spectrum —
  validates the evaporation peak (from JENDL LAW=7) and the **Phase-3 cascade tail
  hardness** (the log-uniform `(E_cap, E_p]` extension).

Probe the SRTC side directly from `multigroup_coupled.h5` (proton block
`[n_e+n_g, +n_h)` → neutron block rows), as in the Phase-3 verification:
a 504 MeV proton emits neutrons to 504 MeV and total p→n production grows
8.8e-3 (102 MeV) → 8.6e-2 (1.86 GeV).

### `compare-phits-spallation` subcommand

Wired end-to-end (`src/validation/phits_spallation_compare.rs`):

```bash
source scripts/phits_env.sh
srtc compare-phits-spallation --energy-mev 500 --material Fe --histories 50000 \
    --output tests/comparisons/phits_spallation
```

It generates the deck, runs PHITS, extracts the SRTC multigroup p→n production
(`srtc_pn_production`: `Σ_gn t_forward[p][n]` differential over neutron groups),
normalizes both, prints cascade-tail band fractions (>1 / >20 / >100 MeV), and
writes `spallation_overlay.csv`.

**Production-vs-production (aligned):** the comparison uses PHITS `[T-Product]` with
**`output = nuclear`** (neutrons created in nuclear reactions — the spallation
source), which is like-for-like with SRTC's multigroup p→n production. (`output =
source` is the *primary beam* — protons — and yields zero neutrons; that was the
earlier zero-result bug.)

### What the aligned benchmark found (Fe)

PHITS spallation production is **evaporation-peaked (~0.1 MeV) and softens with
energy** (fraction >20 MeV: 0.13 at 150 MeV → 0.11 at 500 MeV). SRTC's p→n was
*hardening* with energy — the **Phase-3 cascade tail was qualitatively wrong**.

Diagnostic (fraction >20 / >100 MeV, SRTC vs PHITS):
- **150 MeV (base only, JENDL LAW=7):** 0.293 / — vs 0.134 / — → ~2× too hard.
- **500 MeV (with Phase 3, before recal):** 0.595 / 0.499 vs 0.113 / 0.036 → ~5–14×.

**Phase-3 recalibration** (`HARD_CASCADE_FRACTION = 0.15` in
`proton_neutron_production`): the extra neutrons above the cap are dominantly
additional *evaporation* (more excitation → more soft neutrons), so only ~15% form
the hard direct/cascade tail; the rest follows the evaluated soft base shape. After
recal, 500 MeV >100 MeV dropped **0.499 → 0.165** (PHITS 0.036). The AP9 Fe-sphere
dose is unchanged (>200 MeV is 0.8% of AP9), and reciprocity/gate hold.

**Remaining calibration target:** the **base JENDL LAW=7 emission is itself ~2×
harder than PHITS** at 150 MeV — an evaluation-vs-model difference that caps how
close Phase 3 tuning alone can get. Softening the base (or scaling it toward the
PHITS evaporation shape) is the next step, ideally with T-Product runs at
100/200/500/1000 MeV to fit the growth exponent, `HARD_CASCADE_FRACTION`, and the
base shape together.

## Calibration targets (Phase 3)

The Phase-3 parameters in `proton_neutron_production` are first-cut and meant to be
tuned against this benchmark:
- multiplicity growth exponent (currently linear, `E/E_cap`),
- multiplicity cap (currently `A/4`),
- cascade-tail shape (currently log-uniform over `(E_cap, E_p]`).
