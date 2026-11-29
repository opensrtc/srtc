# Adjoint solver performance analysis

Static code review of the adjoint path (June 2026). No profiler runs yet — ordering is
estimated from structure. Use this as a backlog for optimization work.

> This review originally covered two engines. The 1D deterministic S_N solver it also
> analysed was retired on 2026-06-29; only the 3D multigroup MC adjoint sections below
> remain live.

## Scope

| Path | Location | Used for |
|------|----------|----------|
| **3D multigroup MC adjoint** | `src/mc3d/workflow.rs`, `src/mc3d/track.rs`, `src/mc3d/mgxs.rs` | Spherical/slab 3D benchmarks, `spherical_adjoint_dose_mm` |

Wall-clock slowness in benchmarks is often **orchestration** (repeated setup per depth) rather than a single hot inner loop.

---

## 1. Benchmark orchestration (likely largest wall-clock factor)

Validation commands (`compare-spherical-4pi`, `compare-transport-modes`, `compare-slab-geometries`) do much more work than one production adjoint solve.

### `spherical_adjoint_dose_mm` (`src/mc3d/spherical_run.rs`)

Called **sequentially per depth** in compare loops. Every call:

- `build_spherical_al_shell_geometry`
- `MultigroupXs::for_species`
- `PhysicsTables::load(data_dir)` (disk + parse)
- `WorkflowRunner::new` + `tables.clone()` for exit correction
- Full MC run for `n_histories`

Nothing cached between depths.

### History scaling (`scaled_mc3d_histories` in `src/validation/shield2dose.rs`)

Electron 3D history count multipliers on base `--mc3d-histories` (default 20_000):

| Shield depth | Multiplier | Example @ 20k base |
|--------------|------------|-------------------|
| ≥ 1 mm | ×4 | 80_000 |
| ≥ 10 mm | ×10 | 200_000 |
| ≥ 100 mm | ×20 | 400_000 |

Thick-shield electron benchmarks dominate runtime.

---

## 3. 3D MC adjoint per-history hot path (`track_particle_3d`)

Main loop: sample collision distance → boundary vs collision → weight/energy updates → scatter.

| Hotspot | File | Issue |
|---------|------|--------|
| **`reactive_mass`** | `mgxs.rs` | Scans all hadron groups on every `sigma_scatter` and `sample_collision` |
| **`sample_out_group`** | `mgxs.rs` | Allocates `Vec` of channel weights **every collision** |
| **`sample_mu_from_transfer`** | `mgxs.rs` | Up to 64 rejection iterations; `legendre_max` does ~34 Legendre evals when anisotropic |
| **`group_of_energy`** | `mgxs.rs` | Linear scan over groups **every step** |
| **`distance_to_boundary`** | `crates/geometry/src/geometry.rs` | All surfaces; each hit candidate calls `which_region` (linear region scan + CSG) |
| **`deposit_volume`** | `track.rs` | Scans `volumetric_detectors` every segment even when empty |
| **`dyn CrossSections`** | `track.rs` | Trait dispatch on every xs lookup |
| **Stopping / exit correction** | `track.rs` | `stopping_power` lookup on boundary steps; `electron_transmission` + full `PhysicsTables` on void→shield crossing |

### Not a major cost (spherical pure adjoint)

`score_next_event` / point-detector NEE (`detector.rs` → `trace_ray` up to 256 segments) is **skipped** when `source_spectrum` is set — scoring only at source-region crossing.

### Minor per-history waste (`workflow.rs`)

In `run_pure_adjoint`, `r_sum` over `detector_response` is recomputed **every history**; it is constant for a given run.

### Progress I/O

`maybe_progress` prints every 10% of histories (`println!`) — minor but noisy on large runs.

---

## 4. What is already in good shape

- Depth sweeps parallelize **across depths** (within each depth: still full rebuild)
- Track waypoint recording off by default (`TrackOptions::record_tracks = false`)

---

## 5. Recommended fix priority (backlog)

Ordered by expected impact; confirm with `cargo flamegraph` on representative workloads.

### P1 — Cache across depths in benchmarks

- Reuse `MultigroupXs`, `PhysicsTables`, geometry templates between `spherical_adjoint_dose_mm` calls
- Reuse or incrementally update `Operator` / `group_ops` when only slab thickness changes
- Parallelize 3D depth calls in `spherical_4pi_compare.rs` / `transport_modes_compare.rs`

### P2 — Precompute 3D collision tables

- Cached `(material, group, mode) → (σ_scatter, same/cross CDFs)` for `sample_out_group`
- Binary search or lookup table for `group_of_energy` (sorted energies)
- Reuse buffers for Legendre sampling; avoid per-collision `Vec` alloc in `sample_out_group`

### P4 — Reduce 3D history count via variance reduction

- Tune weight windows / implicit capture before raising `scaled_mc3d_histories` multipliers
- Consider Russian roulette thresholds for thick-shield electrons

### P6 — Remove hot-path `dyn` dispatch

- Monomorphize 3D tracking to `MultigroupXs` where possible (production path always uses it)

### P7 — Minor cleanups

- Hoist `r_sum` out of per-history loop in `run_pure_adjoint`
- Avoid repeated `PhysicsTables::load` inside `run_adjoint` when caller already has tables
- `deposit_volume`: early exit if `volumetric_detectors` is empty (single flag on `DetectorBank`)

---

## 6. Suggested profiling commands

```bash
# 3D spherical one depth (geometry_3d)
cargo flamegraph --release --features geometry_3d -- \
  compare-spherical-4pi --mc3d-histories 10000 --jobs 4
```

Compare flamegraphs for: `reactive_mass`, `sample_collision`, `distance_to_boundary`, `MultigroupData::load`, `PhysicsTables::load`.

---

## 7. Key file reference

| Area | Files |
|------|--------|
| 3D workflow / history loop | `src/mc3d/workflow.rs` |
| 3D tracking | `src/mc3d/track.rs` |
| 3D cross sections / scatter | `src/mc3d/mgxs.rs` |
| Spherical 3D entry | `src/mc3d/spherical_run.rs` |
| Compare orchestration | `src/validation/spherical_4pi_compare.rs`, `transport_modes_compare.rs` |
| History scaling | `src/validation/shield2dose.rs` (`scaled_mc3d_histories`) |
| Geometry queries | `crates/geometry/src/geometry.rs`, `raytrace.rs` |
| Multigroup data layout | `srtc-data/src/types.rs` (`MultigroupMatrices::forward` / `adjoint`) |

---

*Generated from static analysis; no code changes applied.*
