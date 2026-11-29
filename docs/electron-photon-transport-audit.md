# Electron–photon transport audit

Audit reference: coupled e–γ transport data sources, known gaps, and resolution
status. Related validation ladder: [`adjoint-validation-strategy.md`](adjoint-validation-strategy.md).

---

## Coupled e–γ transport summary

SRTC couples electrons and photons in both **continuous MC** (stepwise CSDA +
discrete processes) and **multigroup MC forward/adjoint** (group transfer
matrices). The split is:

| Process | Multigroup source | Continuous MC source |
|---------|-------------------|----------------------|
| Electron elastic σ, μ̄ | JENDL electro-atomic (MF23/MF26) | JENDL via `electron_scatter` / evaluated library |
| Electron bremsstrahlung σ | JENDL MF3 | JENDL + sampled secondaries |
| Photon Compton / pair / PE | JENDL MF23 | JENDL / evaluated photon tables |
| **Continuous energy loss (e⁻)** | **NIST stopping → group slowdown** | **NIST stopping (`em_stopping.h5`)** |

Integral cross sections (elastic, brems, photon channels) remain on **JENDL**
evaluated data. JENDL does not supply stopping-power tables in this pipeline.

---

## Data sources: JENDL vs NIST vs analytic

| Quantity | Source | Notes |
|----------|--------|-------|
| σ_elastic, σ_brems, μ̄ (e⁻) | JENDL | Weight-/atom-fraction mixing in `mixing.rs` |
| Photon σ | JENDL MF23 | Atom-fraction mixing |
| Stopping power (all charged species in MC) | **NIST ESTAR/PSTAR** (+ xs_sample seed) | Parsed in `nist.rs`, merged in `pipeline.rs` |
| Materials without NIST rows | **Al scaling** | `synthesize.rs::charged_stopping_scale` (Z/A ratio) |
| ~~Multigroup e⁻ slowdown (pre-fix)~~ | ~~Berger–Seltzer analytic~~ | Removed — see rec #6 below |

Processed tables live under `data/processed/…` as `em_stopping.h5` (same rows
loaded by `PhysicsTables::stopping_power`).

---

## Audit gaps (selected)

| # | Gap | Status |
|---|-----|--------|
| 1 | Multigroup e⁻ energy loss used Berger–Seltzer, not NIST tables wired at build time | **Resolved** (with #6) |
| 6 | Stopping power everywhere should use NIST manifest + Al scaling, not JENDL/analytic | **Resolved** (this change) |

Other audit items (hadron block, kernel fidelity, etc.) are unchanged.

---

## Recommendation #6 — implementation

**Goal:** Multigroup electron catastrophic slowdown uses the **same NIST-based
lookup** as continuous transport, collapsed onto the electron group mesh.

### Code changes

1. **`srtc-data/src/pipeline.rs`**
   - `collect_stopping_table` — xs_sample + manifest NIST + `synthesize_all`
   - `load_stopping_table` — read `em_stopping.h5` when present, else rebuild

2. **`srtc-data/src/multigroup/stopping_lookup.rs`** (new)
   - `ElectronStoppingLookup` — per-material electron `(E, dE/dx)` curves
   - `electron_slowdown_groups` — 1/E group average of stopping, then
     `Σ_down(g) = ⟨S⟩_g / ΔE_g`

3. **`srtc-data/src/multigroup/mixing.rs`**
   - `electron_group_xs` takes `material_id` + `ElectronStoppingLookup`
   - Removed `electron_collision_stopping` (Berger–Seltzer)

4. **`srtc-data/src/multigroup/generate.rs`**
   - Loads stopping once per build via `load_stopping_table`

### Behaviour

- **Explicit NIST rows** (manifest ESTAR/PSTAR or xs_sample) are used directly.
- **Other materials** receive electron stopping via Al **Z/A scaling** in
  `synthesize_all` before multigroup build — same rule as continuous MC proton
  fallback scaling family.
- **JENDL** is still used for σ_elastic, σ_brems, and photon channels only.

---

## Tests

```bash
cargo test -p srtc-data
```

| Test | What it checks |
|------|----------------|
| `multigroup::stopping_lookup::tests::electron_slowdown_matches_nist_group_collapse_for_al` | Al xs_sample electron stopping → group `slowdown` matches manual 1/E collapse |
| Existing `mixing` / `groups` / `matrices` unit tests | Unchanged mixing and transfer-matrix invariants |

**Result (2026-06-18):** `cargo test -p srtc-data` — **36 passed**, 0 failed.

---

## References

- NIST ESTAR/PSTAR: collision stopping in manifest pipeline (`SourceKind::NistStopping`)
- JENDL electro-atomic: `srtc-data/src/electron_endf.rs`, `evaluated.rs`
- Multigroup build: `srtc-data/src/multigroup/generate.rs`
- Continuous stopping lookup: `src/physics/tables.rs`
