# Adjoint Validation Strategy

Ordered ladder for debugging **3D adjoint MC** disagreements against the 1D forward MC
and external references. Start with **Rustino** (zero cross section) to isolate transport,
weighting, and geometry from nuclear physics. Only after L0–L6 pass should
real-proton/electron gaps be interpreted.

Related: [`VALIDATION_REFERENCE.md`](VALIDATION_REFERENCE.md), [`PHYSICS_TRANSITION.md`](../PHYSICS_TRANSITION.md),
[`electron-photon-transport-audit.md`](electron-photon-transport-audit.md) (e–γ data sources, NIST stopping).

---

## Decision tree

```
L0 weight conserved? --no--> track.rs / CSD / collision loop
        |
       yes
L1 rustino source norm? --no--> source weights, fluence scale
        |
       yes
L2 angular weights = 4pi? --no--> RayGrid / Gauss-Legendre quadrature
        |
       yes
L3 mu sampling normalized? --no--> mgxs.rs scatter kernel
        |
       yes
L4 P0 self-scatter consistent? --no--> transport correction
        |
       yes
L5 adjoint transpose? --no--> mgxs transpose / reciprocity
        |
       yes
L6 rustino 1D forward ~ 3D adjoint? --no--> geometry / detector birth
        |
       yes
L7 real proton gap --> multigroup, Si detector, spectrum grid
```

---

## Validation ladder

| Level | Check | Rustino? | Pass criterion | Test / command |
|-------|-------|----------|----------------|----------------|
| **L0** | Weight and energy conserved (no collisions) | Yes | w_out = w_in | `adjoint_rustino_conservation` weight tests |
| **L1** | Source / birth normalization | Yes | rustino gate PASS | `cargo test --test rustino_gate` |
| **L1.5** | Power-law spectrum (stratified adjoint + forward) | Yes | flat pre-norm; power-law post-norm | `cargo test --test rustino_power_law_spectrum` |
| **L2** | Solid-angle quadrature | Yes | GL weights sum to 4pi | `sn_gauss_legendre_*` in `adjoint_rustino_conservation` |
| **L3** | Isotropic mu second moment | Yes | E[mu^2] ~ 1/3 | `isotropic_scatter_cosine_has_the_isotropic_moments` |
| **L4** | P0 self-scatter | MG data | 3D self0 matches the transport-corrected library value | `scatter_angular_validation` |
| **L5** | Adjoint transpose | Analytic | reciprocity test | `adjoint_forward_reciprocity_3d` |
| **L6** | Rustino 1D forward vs 3D adjoint slab | Yes | abs(delta) < 5% | `rustino_adjoint_1d_vs_3d_tight_at_thin_depths` |
| **L7** | Real proton IRENE sweep | No | document gap | `compare-transport-modes` |

---

## Initial findings

### Rustino isolates the thin-Al gap

| Case | Rustino 1D vs 3D | Proton AP9 1D vs 3D |
|------|------------------|---------------------|
| 0.1 mm Al | **< 1%** | **-33%** |
| 10 mm Al | **< 1%** | **~ -2%** |
| 50 mm Al | **< 1%** | **~ +/-1%** |

With sigma = 0, 1D and 3D adjoint agree. The ~33% thin-shield proton gap is **not** a
weight-conservation or source-normalization bug.

### Scattering angle hypothesis

3D MC uses **isotropic mu** after P0 collapsed coupling (`mgxs.rs`).
Inter-solver angular mismatch is **~0 by construction**. Al Legendre anisotropy alone
cannot explain a 33% gap when rustino agrees to <1%.

**Thin-Al contributors (updated after L7):**

| Suspect | Status |
|---------|--------|
| Si detector geometry | **Ruled out** — `SiDetectorMode::Thin` (void cavity at Al exit, point birth) leaves gap unchanged (~-33% at 0.1 mm; was -32.8% with transport Si) |
| Slab vs 3D finite stack / adjoint birth direction | Open |
| Multigroup hadron grid / spectrum truncation | Open |
| Electron coupling (AE9) | Separate issue (electron rows still diverge at depth) |

### L7 Si detector fix (landed, gap unchanged)

Adjoint compares now use `SiDetectorMode::Thin` via `build_shield_slab_geometry_with_mode`
(`rustino_gate`, `transport_modes_compare`). Legacy forward-MC
tests keep `build_shield_slab_geometry` → `SiDetectorMode::Transport`.

Post-fix proton sweep (`tests/comparisons/adjoint_si_geometry_fix/`):

| Al (mm) | 3D−1D % (thin Si) | Pre-fix (transport Si) |
|--------:|------------------:|-----------------------:|
| 0.1 | -32.9 | -32.8 |
| 1.0 | -29.3 | -29.7 |
| 10.0 | -1.9 | -1.8 |
| 50.0 | +2.4 | -0.1 |

Mono 100 MeV proton (`mono_adjoint_proton_100MeV.md`): -32.4% at 0.1 mm, -4.1% at 10 mm.

### CSD fix (landed)

Removing in-flight CSD under MultigroupXs fixed the prior 83-99% under-prediction.
Residual ~33% at thin Al remains.

---

## Commands

```bash
cargo test --features geometry_3d --test adjoint_rustino_conservation
cargo test --features geometry_3d --test rustino_power_law_spectrum
cargo test --features geometry_3d --test scatter_angular_validation
cargo test --features geometry_3d --test rustino_gate
cargo test --features geometry_3d --test reference_adjoint_dose
cargo run --release --features geometry_3d -- compare-transport-modes \
  --output tests/comparisons/transport_modes --mc3d-histories 10000
```

---

*Tests: `tests/adjoint_rustino_conservation.rs`, `tests/rustino_power_law_spectrum.rs`, `tests/scatter_angular_validation.rs`, `tests/reference_adjoint_dose.rs`*

---

## Electron transport ladder (E0–E7)

Ordered checks for **electron** adjoint / multigroup coupling gaps (AE9 depth
collapse, bremsstrahlung sampling). Run after the Rustino hadron ladder (L0–L6)
passes — electron issues are separate from thin-Al proton gaps.

| Level | Check | Zero σ? | Pass criterion | Test / command |
|-------|-------|---------|----------------|----------------|
| **E0** | Electron weight conserved (AnalyticXs, no CSD) | Yes | w_out = w_in | `electron_adjoint_weight_conserved_*` in `adjoint_rustino_conservation` |
| **E1** | Electron zero-σ 1D forward vs 3D adjoint | Yes | abs(Δ) < 5% | `electron_adjoint_1d_vs_3d_*` in `adjoint_rustino_conservation` |
| **E1.5** | Electron power-law spectrum (stratified) | Yes | flat pre-norm; power-law post-norm | `electron_power_law_spectrum_suite` |
| **E3** | CrossSpeciesProduction in 3D electron transport | No | ESTAR radiative yield, and sampled as often as the matrix says | `electron_bremsstrahlung_rate_matches_estar_and_is_sampled` |
| **E4** | Brems-off eliminates cross-species channel | Mock | cross = 0 | `brems_off_eliminates_cross_species_production` (`cargo test -p srtc-rs mgxs`) |
| **E5** | Out-group histogram vs transfer row (brems) | No | max bin err < 8% | `electron_cross_species_sampling_matches_transfer_row` |
| **E6** | Continuous 1D forward vs MG adjoint 1D | No | finite doses; MG fwd/adj identity | `mono_electron_10mev_forward_1d_vs_mg_adjoint_1d` |
| **F1–F2** | Mono e⁻ forward exit spectrum (MG vs continuous 1D) | No | MG Φ_γ↑ with E₀ at ≥10 g/cm²; both Φ_γ > 0 | `electron_forward_exit_spectrum_suite` / `compare-electron-forward-spectrum` |
| **F3** | Dose attribution D_γ/D_tot at thick Al | No | D_γ/D_tot↑ with E₀; >5% at 50 MeV / 10 g/cm² | `f3_dose_gamma_fraction_increases_with_energy_at_thick_depth` |
| **F4** | Brems production closure (Σ φT vs exit Φ_γ) | No | P_γ > Φ_γ exit; P_γ↑ with E₀; exit/P ∈ (0,1) | `f4_brems_production_exceeds_exit_and_scales_with_energy` |
| **F5** | 3D forward MC exit spectrum | Yes | thin Al: 3D Φ_e>0, Φ_γ>0; split parallel tests | `f5_thin_exit_10mev` / `f5_photon_energy_trend_thin_al` |
| **E7** | Real AE9 electron IRENE sweep | No | document gap | `reference_adjoint_dose` / `compare-transport-modes` |

### F5 note (3D forward exit spectrum)

Brems photons were previously tallied in the **electron** group block because
`group_of_energy` always searched the primary-species range. Fixed via
species-aware `group_of_energy_for` in tracking and surface detectors. Thick-shield
Φ_γ parity remains an open item (implicit capture / leakage).

### Commands

```bash
cargo test --features geometry_3d --test adjoint_rustino_conservation
cargo test --features geometry_3d --test rustino_power_law_spectrum
cargo test --features geometry_3d --test electron_coupling
cargo test --features geometry_3d --test electron_reciprocity
# Parallel libtest (default via .cargo/config.toml): RUST_TEST_THREADS=96; serial: cargo ts
cargo test -p srtc-rs mgxs --features geometry_3d
```

### L1.5 — Rustino power-law spectrum (stratified)

With σ = 0, adjoint histories are born **stratified per multigroup bin** with uniform
detector response (`R(g) = 1`, birth weight 1). Scores at the external source with
**uniform** `J(g) = 1` should be **flat** across groups (Green's function only).
With **`J(g) ∝ ∫ E^(−α) dE`** over each group, post-normalization scores should match
the input power law within MC tolerance. Forward 3D (+z slab) and forward 1D
(`FixedPerBin`) repeat the flat-transmission / power-law-shape checks.

Formula: φ(E) = A · E^(−α) [#/cm²/MeV]; defaults α = 2, E ∈ [1, 1000] MeV, A = 1.
Implementation: [`SourceSpectrum::power_law_fluence`](../src/mc3d/source.rs),
[`SourceSpectrum::from_power_law`](../src/mc3d/source.rs),
harness [`rustino_power_law`](../src/validation/rustino_power_law.rs).
