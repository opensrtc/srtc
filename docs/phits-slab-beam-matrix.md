> **Archived (2026-06):** Slab-beam matrix decks and generators under `tests/comparisons/phits_fwd/` were removed. This document is kept for historical reference only.

# Slab-beam test matrix (PHITS ↔ SRTC)

Mono-energetic **pencil beams** through a **pure-element shield slab** of areal thickness
`X` [g/cm²], with dose and transmitted spectrum scored in a **downstream Si detector slab**.
This is the systematic 4-D cross-check called out for high-energy beam validation.

**Machine-readable spec:** [`tests/comparisons/phits_fwd/slab_beam_matrix.toml`](../tests/comparisons/phits_fwd/slab_beam_matrix.toml)

**Generate decks:**

```bash
python3 tests/comparisons/phits_fwd/gen_slab_beam_decks.py --tier smoke
python3 tests/comparisons/phits_fwd/gen_slab_beam_matrix.py --tier core --csv tests/comparisons/phits/adhoc/slab_beam_core.csv
```

---

## Four test axes

| Axis | Values | Count |
|------|--------|------:|
| **Energy** | 100 keV, 1, 10, 100 MeV, 1 GeV, 10 GeV | 6 |
| **Particle** | proton, electron, photon | 3 |
| **Thickness** | 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100 g/cm² (log-spaced) | 10 |
| **Material** | Primary elements **Z = 1 … 26** (H … Fe) | 26 |

**Full Cartesian product:** 6 × 3 × 10 × 26 = **4,680** cases.

### Geometry (both codes)

```text
  beam (−z) ──► [ void ] ──► [ shield: element X, ρ, thickness_cm = X/ρ ] ──► [ Si detector ] ──► void
```

- Shield: single pure element at tabulated density (see TOML `[[elements]]`).
- Detector: 1 mm Si (`0.233 g/cm²`), fixed for all cases.
- Beam: `s-type=1` pencil, `dir=+z`, radius 0.25 cm (PHITS); 1D forward slab (SRTC).

### Comparison metrics

| Metric | PHITS | SRTC (target) |
|--------|-------|---------------|
| **Dose in Si** | `[T-Deposit]` reg=detector, `part=all`, `output=dose` | Forward MC detector slab dose [rad/source] |
| **Exit spectrum** | `[T-Track]` in **Si detector only** (reg 30), log energy bins | Transmitted spectrum tally (log bins) |

No spectrum or dose tallies in the shield material — comparison is entirely in the downstream Si slab.

Primary **and secondary** dose in Si (`part=all` in PHITS; coupled secondaries in SRTC transport).

---

## Element axis (Z = 1 … 26)

Each row in `slab_beam_matrix.toml` defines:

| Field | Meaning |
|-------|---------|
| `symbol` / `slug` | Periodic identity (`Fe` / `fe`) |
| `density_g_cm3` | Converts areal thickness → slab length [cm] |
| `phits_material` | PHITS `[Material]` line (e.g. `Fe 1.0`) |
| `srtc_material` | Compendium slug when 1D SRTC can run (optional) |
| `phase` | `solid`, `gas`, or `engineering` |

**Notes:**

- **Gases** (H STP, He, N, O, …): physical slab thickness grows very large at 100 g/cm²; kept in **`full`** tier for PHITS but flagged `phase=gas`.
- **H row** uses an **engineering** density (1 g/cm³) as a compact hydrogen reference, not STP gas.
- Some mid-Z solids (P, S, K, …) are **PHITS-only** until compendium entries exist (`srtc_material` omitted).

---

## Rollout tiers

Start small, then expand. Counts are exact products of the tier filters.

| Tier | Elements | Energies | Thicknesses | Particles | **Cases** | SRTC-ready* |
|------|----------|----------|-------------|-----------|----------:|------------:|
| **smoke** | Al (1) | 1, 100, 1000 MeV (3) | 0.1, 1, 10 g/cm² (3) | all (3) | **27** | 18 |
| **core** | 9 solids† | all (6) | all (10) | all (3) | **1,620** | 1,080 |
| **full** | Z=1…26 (26) | all (6) | all (10) | all (3) | **4,680** | 1,800 |

\* SRTC-ready = compendium material present **and** particle ≠ photon (see below).  
† Li, Be, B, C, Na, Mg, Al, Si, Fe.

Recommended workflow:

1. **`smoke`** — generator + one PHITS deck + SRTC path sanity check on Al.
2. **`core`** — production PHITS vs SRTC grid for solids with compendium data.
3. **`full`** — complete element sweep (PHITS); add SRTC materials as compendium grows.

---

## Case ID convention

```text
slab_{particle}_{energy}_{element}_{thickness}
```

Examples:

- `slab_proton_100MeV_al_1gcm2`
- `slab_electron_1MeV_fe_10gcm2`
- `slab_photon_10GeV_si_0p1gcm2`

Deck path: `tests/comparisons/phits_fwd/slab_beam/{tier}/{case_id}.inp`

### Dynamic world sphere

The reference template used a fixed `so 100` cm world, which is too small when areal thickness
maps to long slabs (especially low-ρ elements and gases). `gen_slab_beam_decks.py` sets
`cWorld` from `[geometry]` in the TOML:

```text
c14 = max( pad × (c13 + c10 + c11 + margin), world_min_cm, 4 × beam_radius )
```

(`c10` shield thickness, `c11` detector, `c12` beam radius, `c13` upstream standoff, `c14` world — PHITS `set:` names must be `c` + digits.)

Cases whose computed radius exceeds `world_max_cm` are skipped with a warning (typical for
STP gas at 100 g/cm²). Tune `beam_upstream_cm`, `downstream_margin_cm`, and limits in
`slab_beam_matrix.toml` `[geometry]`.

---

## SRTC coverage gaps (current)

| Particle | PHITS | SRTC 1D forward | Notes |
|----------|-------|-----------------|-------|
| Proton | yes | yes | Baseline; matches existing slab transport |
| Electron | yes | yes | JENDL-5 lepton tables + brems secondaries |
| Photon | yes | **blocked** | Deck parser rejects photon primaries today; needs `io` + transport hook-up or mc3d slab forward |

Until photon primaries are enabled, **`srtc_ready=0`** for all photon rows in the CSV export.

---

## PHITS deck parameters

Per `slab_beam_matrix.toml`:

- **`[phits]`** — `maxcas`, `maxbch`, per-species `dmax_*_mev`
- **`[geometry]`** — beam standoff, world padding, void material (`H 1.0e-12`)
- **`[ttrack]`** — Si-only `[T-Track]`: log mesh (`e-type=3`), `unit=2` [#/cm²/MeV/source], `part=all`

Tallies:

- `[T-Deposit]` on Si reg 30 → `deposit_si.out` (dose, `part=all`)
- `[T-Track]` on Si reg 30 → `track_si.out` (fluence spectrum)
- No tallies in the shield (Al or any element)

Template reference: [`dose/proton_al_slab.inp`](../tests/comparisons/phits_fwd/dose/proton_al_slab.inp).
Generator: [`gen_slab_beam_decks.py`](../tests/comparisons/phits_fwd/gen_slab_beam_decks.py).

---

## Next implementation steps

1. **`compare-phits-slab-beam`** (or extend `compare-phits`) — run matrix tier, parse dose + spectrum.
2. **Enable SRTC photon primary** — remove `validate_primary_source` block for photon in slab-beam mode.
3. **Add missing compendium elements** (P, S, K, Ca, …) for `core`/`full` SRTC parity.

---

## Related docs

- [`phits-verification.md`](phits-verification.md) — existing PHITS workflow
- [`phits-opus-handoff.md`](phits-opus-handoff.md) — cluster / IRENE cases
