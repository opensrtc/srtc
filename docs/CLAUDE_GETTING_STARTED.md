# Getting started for Claude — SRTC code exploration

Handoff document for AI-assisted development on **srtc-rs**. Read this first, then follow
links into the detailed references. The user’s current focus (2026-06) is **1D baseline
regression** (OLTARIS, Shield2Dose) and **suspected cross-section / multigroup consistency**
between forward and adjoint paths.

---

## 1. What this repo is

**SRTC-RS** is a Rust space-radiation transport code with two major stacks:

| Stack | Feature flag | Entry | Physics model |
|-------|--------------|-------|---------------|
| **1D forward MC** | *(default)* | `src/transport/mod.rs`, `srtc run` / `-i deck` | Continuous-energy MC: database stopping (`data/reference/stopping`) + tabulated σ (JENDL-derived HDF5 below 200 MeV, Geant4 tables above and for ions) |
| **3D CSG MC** (forward + adjoint) | `geometry_3d` | `src/mc3d/`, `srtc mc3d`, `compare-*` harnesses | Multigroup MC on `multigroup_coupled.h5`; adjoint uses the transposed operator |

Human-oriented docs: [`user-manual.md`](user-manual.md) (CLI), [`architecture-and-flow.md`](architecture-and-flow.md) (modules).

---

## 2. Build and data (do this once)

```bash
# From repo root
cargo build --release
cargo build --release --features geometry_3d   # 3D + validation harnesses

# Runtime physics (gitignored; built by cargo build / build.rs)
ls data/processed/jendl-5/multigroup_coupled.h5
ls data/processed/jendl-5/em_stopping.h5
```

- Bootstrap / pipeline: `data/README.md`, `srtc-data/`
- Rebuild multigroup after changing `[energy_groups]` or spectrum caps:
  `srtc data build-multigroup --materials Al,Si --out data/processed/jendl-5`
- Mesh docs: [`energy-groups.md`](energy-groups.md)

---

## 3. 1D regression compares (OLTARIS + Shield2Dose)

These are the commands the user runs to confirm the **1D baseline has not drifted**.

### 3.1 Forward MC vs OLTARIS (proton, Al slab → Si detector)

```bash
./target/release/srtc compare-oltaris \
  --histories 100000 --seed 1 \
  --output tests/comparisons/oltaris/1d
```

| Output | Check |
|--------|--------|
| `dose_comparison.csv` | `ratio` = SRTC / OLTARIS dose; expect ~1.0–1.3 at thin Al, closer at depth |
| `particle_spectra.csv`, `spectrum_*.csv` | Transmitted proton peak vs OLTARIS |

**Latest local run (2026-06-24):** `dose_comparison.csv` shows ratios ~1.00–1.37 at
0.05–10 g/cm² with **nonzero** `rust_mc_dose_std_dev_rad` (variance fix landed on branch
`3d-phase-2-verification`).

### 3.2 Forward MC vs Shield2Dose (IRENE AP9 proton + AE9 electron)

```bash
./target/release/srtc compare-shield2dose \
  --histories 100000 --seed 1 --jobs 48 \
  --export-dir test_spectrums/350x350x53_export \
  --transport-geometry spherical_4pi \
  --output tests/comparisons/shield2dose
```

| Output | Check |
|--------|--------|
| `shield2dose_comparison.csv` | `rel_error_vs_shield2dose_pct`, `ratio_srtc_to_shield2dose` |

**Known pattern (not a recent regression):** thin Al (0.1 mm) AP9 proton can be **~40% low**
vs Shield2Dose; agreement improves by ~0.4–1 mm. See stored CSV under
`tests/comparisons/shield2dose/` (may be older than OLTARIS run).

### 3.3 Adjoint + forward + Shield2Dose (triple)

```bash
./target/release/srtc compare-all \
  --histories 100000 --seed 1 --jobs 48 \
  --mg-data-dir data/processed/jendl-5 \
  --transport-geometry spherical_4pi \
  --output tests/comparisons/triple
```

Writes `triple_compare.csv` / `.md` with 1D forward MC vs Shield2Dose.

### 3.4 1D forward MC vs 3D adjoint MC (no external reference)

```bash
./target/release/srtc compare-transport-modes \
  --transport-geometry spherical_4pi --mc3d-histories 5000
```

Two independent transport methods on the same IRENE spectra: disagreement localizes a
bug or a method-fidelity gap.

### 3.5 Automated regression tests (recommended after physics changes)

```bash
cargo test --release --features geometry_3d --test adjoint_regression
cargo test --release --features geometry_3d --test reference_adjoint_dose
```

`reference_adjoint_dose` pins the 3D adjoint MC against the committed Geant4 adjoint
sphere reference (`geant4/sphere_dose_adjoint/reference/`); see
[`REFERENCE_CURVES.md`](REFERENCE_CURVES.md).

**Artifact layout:** [`tests/comparisons/README.md`](../tests/comparisons/README.md)

---

## 4. Cross-section architecture (likely bug area)

There are **three different ways** cross sections enter transport. They are *intended* to be
consistent for multigroup paths but **1D forward MC uses a separate continuous library**.

```text
                    ┌─────────────────────────────────────┐
                    │  srtc-data multigroup build         │
                    │  srtc-data/src/multigroup/          │
                    │    mixing.rs   → per-group σ, μ̄    │
                    │    stopping_lookup.rs → e⁻ slowdown │
                    │    matrices.rs → build_coupled()    │
                    └──────────────┬──────────────────────┘
                                   │ multigroup_coupled.h5
                                   ▼
                          src/mc3d/mgxs.rs
                          MultigroupXs 3D MC
                          σ_vol = σ_mass × ρ
                          P₀ collapse + isotropic μ
                          t_forward (fwd) / t_adjoint (adj)
```

### 4.1 Build-time multigroup (`srtc-data`)

| File | Role |
|------|------|
| [`srtc-data/src/multigroup/mixing.rs`](../srtc-data/src/multigroup/mixing.rs) | JENDL evaluated σ for e⁻ elastic/brems, photon channels, hadrons; atom-fraction mix |
| [`srtc-data/src/multigroup/stopping_lookup.rs`](../srtc-data/src/multigroup/stopping_lookup.rs) | NIST stopping → electron group **slowdown** (must match continuous MC) |
| [`srtc-data/src/multigroup/matrices.rs`](../srtc-data/src/multigroup/matrices.rs) | `build_coupled`: `t_forward`, `t_adjoint`, `sigma_total`, `sigma_transport` |
| [`srtc-data/src/multigroup/generate.rs`](../srtc-data/src/multigroup/generate.rs) | CLI / build entry, parallel per material |
| [`srtc-data/src/types.rs`](../srtc-data/src/types.rs) | `MultigroupMatrices` layout (e, γ, hadron blocks) |

Transport correction: **diagonal l=1 only** on within-group removal — documented in
[`adjoint-multigroup.md`](adjoint-multigroup.md) §3. Wrong correction breaks electron
sub-criticality (`electron_slowing_down_cascade_is_subcritical` test).

### 4.2 1D forward MC (`src/transport/`)

| File | Role |
|------|------|
| [`src/physics/mod.rs`](../src/physics/mod.rs) | `PhysicsTables::load` → `em_stopping.h5`, `hadronic.h5`, `em_photon.h5` |
| [`src/transport/mod.rs`](../src/transport/mod.rs) | Stepwise CSDA + discrete reactions; **not** multigroup collisions |

Forward MC does **not** read `t_forward` for collisions. Comparing 1D forward MC dose to
3D multigroup dose tests **different physics fidelity**, not just normalization.

### 4.3 Multigroup data loader (`src/adjoint/data.rs`)

| File | Role |
|------|------|
| [`src/adjoint/data.rs`](../src/adjoint/data.rs) | `MultigroupData::load`, block accessors (`electron/photon/hadron/neutron_structure`), `group_source`, `si_detector_response` / `detector_response` |

### 4.4 3D multigroup MC (`src/mc3d/mgxs.rs`)

| Topic | Behavior | Risk |
|-------|----------|------|
| Units | Mass σ [cm²/g] × ρ → volume σ [1/cm] | Must match geometry density |
| Removal | `sigma_transport` for mean free path | Must match the transport correction baked into the library |
| Scatter sampling | **P₀ row/column sums** + isotropic μ | Full `l=1…l_max` moments stored but **not** used in production (R1) |
| Adjoint | Transposed scatter weights | Reciprocity tests pass with `AnalyticXs`; real MG gaps at thin Al |
| CSD | Disabled when `MultigroupXs` active | Prevents double-counting vs `sigma_transport` |
| Secondaries | `CrossSpeciesProduction` + discrete hadronics from `PhysicsTables` | Competes with MG; ordering matters |

Deep dive: [`PHYSICS_TRANSITION.md`](../PHYSICS_TRANSITION.md) W1–W9, [`electron-photon-transport-audit.md`](electron-photon-transport-audit.md).

### 4.5 Investigation checklist for XS bugs

1. **Same material, same groups?** — `MultigroupData::load` material id and `n_total` must match what `MultigroupXs::for_species` expects.
2. **Transport correction aligned?** — 3D MC defaults to transport-corrected removal; `--no-transport-correction` only on some harnesses.
3. **1D forward MC vs 3D adjoint MG** — expect differences; use `compare-transport-modes` and `tests/reference_adjoint_dose.rs`, not OLTARIS alone.
4. **Hadron stopping in 3D MG forward** — sphere exit shows **100% proton escape** while PHITS shows zero; likely missing continuous/stopping treatment for hadrons in MG mode (see §5.3).
5. **Rebuild multigroup** after changing `[energy_groups]` in deck/TOML — stale HDF5 silently wrong.
6. **Rustino preflight** — run before interpreting real-particle 3D gaps: [`adjoint-validation-strategy.md`](adjoint-validation-strategy.md).

---

## 5. Known open work and errors

### 5.1 Index (canonical)

| Doc | Contents |
|-----|----------|
| [`VALIDATION_REFERENCE.md`](VALIDATION_REFERENCE.md) §7 | **Master open-items table** (PHITS totfact, thin-shield adjoint, electron coupling, …) |
| [`PHYSICS_TRANSITION.md`](../PHYSICS_TRANSITION.md) § REMAINING TODO | R1–R7 feature gaps (angular, sources, secondaries, ray-trace dose) |
| [`adjoint-validation-strategy.md`](adjoint-validation-strategy.md) | Debug ladder: Rustino → angular → real proton |
| [`electron-photon-transport-audit.md`](electron-photon-transport-audit.md) | e/γ data-source audit (NIST vs JENDL) |
| [`phits-verification.md`](phits-verification.md) | PHITS compare workflow |

### 5.2 1D baseline (OLTARIS / Shield2Dose)

| Issue | Status | Notes |
|-------|--------|-------|
| AP9 thin-shield under-prediction vs Shield2Dose | **Known** | ~44% at 0.1 mm Al; improves with depth |
| OLTARIS dose ratio drift at thin Al | **Monitor** | Recent run: ratio up to ~1.37 at 0.1 g/cm² |
| 1D forward MC vs adjoint MG under IRENE | **Known gap** | Documented in VALIDATION_REFERENCE §7 |
| MC uncertainty was zero in diagnostics | **Fixed** (branch `3d-phase-2-verification`) | Per-history variance in `src/variance.rs` |

### 5.3 3D / multigroup forward (active investigation)

| Issue | Symptom | Likely area |
|-------|---------|-------------|
| **Proton stopping in MG 3D forward** | 100% escape in Al sphere; PHITS ≈ 0 | `mgxs.rs`, hadron block, CSD policy in `track.rs` |
| **e⁻ 5 MeV brems cascade** | Huge PHITS vs SRTC γ flux; slow runs | `coupled.rs`, brems rows, secondary roulette |
| **n 14 MeV thick sphere** | PHITS J drops faster than SRTC | Hadronic MG vs continuous products |
| **γ 1 MeV** | Best agreement (~few–10%) | Use as sanity anchor |
| **PHITS exterior `totfact`** | Calibrated at 0.1 mm only | `phits_compare.rs`, cluster cases |
| **AE9 electron adjoint 3D** | Large under-prediction &gt; 1 mm Al | MG e/γ coupling |

Partial sphere sweep (incomplete): `tests/comparisons/sphere_exit_spectrum/03_species_thickness_sweep/` (run scratch, not committed)

### 5.4 Code TODOs worth grepping

```bash
rg 'TODO|FIXME|R[0-9]' src/mc3d src/adjoint srtc-data/src/multigroup
```

Notable sites: `src/mc3d/raytrace_dose.rs` (wire 1D dose supplier), `src/mc3d/source.rs` (non-spherical samplers).

---

## 6. Validation matrix (3D feature)

Full command table: [`VALIDATION_REFERENCE.md`](VALIDATION_REFERENCE.md) §2.

Quick reference:

| Goal | Command |
|------|---------|
| 1D fwd vs 3D fwd (IRENE) | `compare-forward-1d-3d` |
| 1D fwd MC vs 3D adjoint MC | `compare-transport-modes` |
| 1D forward MC vs Shield2Dose | `compare-all` |
| PHITS vs SRTC 3D | `compare-phits` |
| Sphere exit spectrum | `compare-sphere-exit-spectrum --species-thickness-sweep` |
| Rustino weighting gate | automatic on gated compares; `cargo test rustino_gate` |

All require `--features geometry_3d` except pure 1D compares (`compare-oltaris`, `compare-shield2dose`, `compare-all`, `compare-slab-geometries`).

---

## 7. Suggested reading order for Claude

1. This file
2. [`architecture-and-flow.md`](architecture-and-flow.md) — module map
3. [`adjoint-multigroup.md`](adjoint-multigroup.md) — how `t_forward` / `t_adjoint` are meant to work
4. [`PHYSICS_TRANSITION.md`](../PHYSICS_TRANSITION.md) — what 3D MC actually uses
5. [`VALIDATION_REFERENCE.md`](VALIDATION_REFERENCE.md) — numbers, tolerances, open items
6. Target subsystem:
   - **XS build:** `srtc-data/src/multigroup/{mixing,matrices,stopping_lookup}.rs`
   - **3D collisions:** `src/mc3d/mgxs.rs`, `src/mc3d/track.rs`, `src/mc3d/coupled.rs`
   - **1D forward:** `src/transport/mod.rs`, `src/physics/`
   - **Multigroup data loading:** `src/adjoint/data.rs`

---

## 8. Branch and recent commits

Active verification branch: **`3d-phase-2-verification`**

Recent themes:
- Sphere exit PHITS/SRTC validation harness
- Per-history MC variance (`src/variance.rs`)
- Secondary energy cut at 1 keV (removed arbitrary stack caps)
- PHITS spectrum rebinning onto multigroup mesh

Do **not** treat old `species_thickness_sweep_summary.md` as current for e⁻ brems (pre stack-cap fix).

---

## 9. Tests to run after XS / multigroup changes

```bash
# Multigroup build invariants
cargo test -p srtc-data

# 3D adjoint dose vs the committed Geant4 adjoint reference
cargo test --release --features geometry_3d --test reference_adjoint_dose

# 3D reciprocity / workflow (no HDF5 for analytic tests)
cargo test --release --features geometry_3d --test adjoint_verification

# Scatter angular alignment
cargo test --release --test scatter_angular_validation

# Full compare (slow)
./target/release/srtc compare-oltaris --histories 100000 --seed 1
./target/release/srtc compare-shield2dose --histories 100000 --seed 1 --jobs 48
```

---

*Last updated: 2026-06-24 — post OLTARIS regression run and uncertainty fix on `3d-phase-2-verification`.*
