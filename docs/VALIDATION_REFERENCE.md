# 3D Phase 1 Validation Reference

Durable record of validation work on branch `3D-phase-1` for PR reviewers and future
developers. Summarizes harnesses, physics fixes, benchmark numbers, reproduction commands,
and open items. For transport architecture and wired physics, see
[`PHYSICS_TRANSITION.md`](../PHYSICS_TRANSITION.md) and [`mc3d-3d-transport.md`](mc3d-3d-transport.md).

---

## 1. Purpose

This document answers:

- **What was validated** — forward/adjoint 1D vs 3D consistency, PHITS void geometry,
  transport-mode reciprocity, dose-depth curves. Ray-trace CSV curve format and named deck
  curves: [`raytrace.md`](raytrace.md).
- **How to reproduce** — copy-paste CLI invocations with default output paths under
  `tests/comparisons/`.
- **What passed vs what remains open** — CSD/multigroup alignment, thin-shield Si
  detector geometry, PHITS `totfact` calibration, electron coupling.
- **Where the code lives** — module index for infrastructure, physics, and harnesses.

Artifact layout for all compare subcommands: [`tests/comparisons/README.md`](../tests/comparisons/README.md).

Multigroup energy meshes for space spectra: [`energy-groups.md`](energy-groups.md)

Adjoint debug ladder (Rustino-first conservation → angular → real proton):
[`adjoint-validation-strategy.md`](adjoint-validation-strategy.md) (`GROUPS ilog` /
`[energy_groups]`; rebuild `multigroup_coupled.h5` when changing the grid).

Electron–photon data audit (JENDL vs NIST stopping, multigroup slowdown):
[`electron-photon-transport-audit.md`](electron-photon-transport-audit.md).

---

## 2. Validation matrix

All new 1D/3D harnesses require `--features geometry_3d`. Default data:
`data/processed/jendl-5`, IRENE export `test_spectrums/350x350x53_export`.

| Harness | Geometry | Particles | What it validates | CLI command |
|---------|----------|-----------|-------------------|-------------|
| **Rustino preflight gate** | Slab or Spherical4Pi (mode-dependent) | `rustino` (zero σ) | Source normalization, geometry weighting, adjoint CSD/normalization before real physics | *(automatic)* — runs at start of gated compares unless `--skip-rustino-preflight` |
| **Rustino forward 1D/3D** | Spherical4Pi 1D vs solid Si sphere + Al shell + isotropic exterior source | `rustino` | Geometry/source weighting only; PHITS void track-length cross-check | `compare-rustino-forward-1d-3d` |
| **Mono forward 1D/3D** | Same as rustino forward, real multigroup physics | proton (default 100 MeV) | Spherical4Pi 1D vs 3D forward dose; PHITS void track check | `compare-mono-forward-1d-3d` |
| **IRENE forward 1D/3D** | Spherical4Pi 1D vs 3D spherical forward MC | AP9 proton, AE9 electron | Full-spectrum forward consistency vs Shield2Dose reference | `compare-forward-1d-3d` |
| **Transport modes** | Configurable (`straight_ahead` or `spherical_4pi`) | AP9 proton, AE9 electron | 1D forward MC vs 3D adjoint MC | `compare-transport-modes` |
| **PHITS forward** | Manifest cases (slab, sphere, cluster) | proton, electron, photon | SRTC mc3d vs PHITS 3.33 reference | `compare-phits` |
| **Ray-trace cube analytic** | Cubic Al block at detector | — | Closed-form τ(θ, φ) vs grid + `RaytraceRunner`; 3D MC cube parity | `cargo test --features geometry_3d --test raytrace_cube_analytic` |
| **Adjoint rustino conservation** | Slab / cube | `rustino` | L0–L6 weight, angular, 3D adjoint normalization | `cargo test --test adjoint_rustino_conservation` |
| **3D adjoint vs Geant4** | Solid Al sphere, central Si | AP9 proton, AE9 electron | 3D adjoint MC dose vs committed Geant4 adjoint reference | `cargo test --features geometry_3d --test reference_adjoint_dose` |
| **Scatter angular diagnostics** | Al multigroup | proton | P₀ isotropic alignment; thin-Al gap vs angular mismatch | `cargo test --test scatter_angular_validation` |
| **Spherical 4π** | OLTARIS + Shield2Dose vs 1D/3D | proton, electron | Legacy 4π geometry mode checks | `compare-spherical-4pi` |

**Rustino-gated compares** (preflight runs by default): `compare-mono-forward-1d-3d`.

---

## 3. Workflow — run Rustino preflight first

Compare harnesses that touch 3D adjoint or mono forward run a **Rustino preflight gate**
(`src/validation/rustino_gate.rs`) before real-particle transport:

1. **Forward gate** — `ParticleKind::Rustino` (zero σ everywhere, no stopping): checks
   1D corrected transmission ≈ 1 and 3D track length per history above threshold.
2. **Adjoint gate** — 1D forward exit response vs 3D adjoint MC with `AnalyticXs` (zero σ):
   confirms normalization/weighting without multigroup removal bugs.

Default tolerances: 1D transmission ±5%; adjoint 1D vs 3D ±35% (geometry-dominated at
thin shields).

```bash
# Preflight is automatic; skip only for debugging:
cargo run --release --features geometry_3d -- compare-mono-forward-1d-3d \
  --skip-rustino-preflight ...

# Standalone gate logic is also unit-tested:
cargo test --features geometry_3d rustino_gate
```

If preflight **FAIL**s, fix source normalization or CSD/weighting before interpreting
real-particle gaps.

---

## 4. Key findings by category

### 4.1 Infrastructure / safety

| Item | Location | Behavior |
|------|----------|----------|
| Secondary filtering | `src/mc3d/limits.rs`, `workflow.rs`, `track.rs` | Default: drop secondaries **below 1 keV** only; stack/per-track caps **unlimited** (`UNLIMITED_COUPLED_SECONDARIES`); optional explicit caps via CLI |
| Tally checkpoints | `workflow.rs`, `run_options.rs` | Periodic HDF5 detector dumps during long cluster runs |
| Runtime options | `Mc3dRuntimeOptions` | `with_max_secondary_stack`, `with_tally_checkpoints(dir, interval)` applied via `apply_to_runner` |
| CLI flags | `compare-phits`, `mc3d` subcommand | `--max-secondary-stack`, `--tally-checkpoint-dir`, `--tally-checkpoint-interval` (default interval 5000 when dir set) |

Prevents runaway RAM on coupled lepton/hadron cascades and allows incremental monitoring of
cluster cases.

### 4.2 Physics improvements (E1 / E2 / R1 / CSD)

| ID | Feature | Module | Notes |
|----|---------|--------|-------|
| **E1** | Weight-window Russian roulette | `mc3d/weight.rs`, `track.rs` | After weight updates; `apply_weight_window` → `weight::russian_roulette` |
| **E2** | Splitting with daughter histories | `track.rs` | `split_daughter` clones phase space; daughters enqueued on workflow LIFO stack |
| **R1** | P₀ collapsed alignment / isotropic μ | `mc3d/mgxs.rs` | Transport-corrected P₀ cross-group coupling; `sample_mu_from_transfer` uses isotropic μ (not full Legendre stack) |
| **CSD** | No in-flight CSD when multigroup XS active | `mc3d/track.rs` | `apply_continuous_energy_loss` returns early when `multigroup_mode`; prevents double-counting removal against `sigma_transport` |

**Major adjoint fix (historical):** in-flight CSD under `MultigroupXs` double-counted removal
against `sigma_transport`, which drove thin-shield 3D adjoint dose to **83–99%
under-prediction** (effectively zero dose scaling). Disabling it left a **~33% thin-Al
offset** converging to **±2% at Al ≥ 20 mm**. Those figures were measured against the 1D
deterministic S<sub>N</sub> solver, which has since been retired; the live gate for 3D
adjoint dose is now the committed Geant4 adjoint reference
(`tests/reference_adjoint_dose.rs`, see [`REFERENCE_CURVES.md`](REFERENCE_CURVES.md)).
Rustino adjoint preflight confirms normalization is sound.

### 4.3 Test particle — Rustino

- `ParticleKind::Rustino` in `src/physics/types.rs` — zero cross section, no stopping, no reactions.
- Used in forward 1D/3D compare harness and preflight gate.
- Validates geometry and source normalization decoupled from physics model error.

### 4.4 Forward validation

- **Mono Spherical4Pi 1D vs 3D** (`compare-mono-forward-1d-3d`): large 1D/3D dose gaps at
  mono 100 MeV (orders of magnitude) — expected while forward fluence normalization between
  analytic 1D Spherical4Pi and 3D solid-Si-sphere + exterior source remains an open item (§7).
- **Rustino forward** (`compare-rustino-forward-1d-3d`): 1D transmission ≈ 1; 3D hit fraction
  ≪ 1 (geometry-limited solid angle). PHITS void track/hist **10³–10⁴× higher** than SRTC 3D
  rustino — **`totfact=0.115` calibration gap** (§7).
- **PHITS void convention:** inner void `mat=0`, exterior source `s-type=9` + `dir=iso`,
  `totfact=0.115` (`PHITS_EXTERIOR_ISO_CALIB` in `rustino_forward_1d_3d_compare.rs`).

### 4.5 Adjoint validation

The 3D adjoint MC is gated against the committed **Geant4 adjoint** solid-sphere reference
(`geant4/sphere_dose_adjoint/reference/adjoint_dose_depth.csv`, AP9 proton + AE9 electron at
1/2/5/10 mm Al) by `tests/reference_adjoint_dose.rs`. Bands and their provenance are in
[`REFERENCE_CURVES.md`](REFERENCE_CURVES.md) row 2.

### 4.6 Transport mode comparison

`compare-transport-modes` runs **1D forward MC** and **3D adjoint MC** on the same IRENE
spectra. The two share no sampling, no solver, and no normalization, so agreement is real
evidence and disagreement localizes a bug or a method-fidelity gap.

### 4.7 PHITS

- **`compare-phits`:** 13 manifest cases; see the per-run validation summary (run scratch, not committed).
- **Good:** `pencil_beam_void` (0%), `cluster_ap9_0p1mm` (−1.3%).
- **Open:** `cluster_ap9_1mm` PHITS ~9× low vs SRTC (−89%); `totfact` tuned at 0.1 mm only.
  For deep shields (10 mm+), regenerate AP9 decks with
  `gen_cluster_decks.py --stratified-sources` (multi-`<source>` bands, ≤2 decades each).
  SRTC mc3d now mirrors this via **`source_sampling = fixed_per_bin`** (stratified
  multigroup bins; `n_histories` = histories per group, weight = `current[g]/N`) — used by
  `compare-forward-1d-3d` and `compare-phits` cluster cases. Default remains `population`.
- **AE9 outlier:** `cluster_ae9_0p1mm` — PHITS ~1500× higher than SRTC (normalization / EGS tally).

---

## 5. Results snapshots

Numbers from checked-in artifacts under `tests/comparisons/`. Not exhaustive.

### 5.1 Rustino forward + PHITS void (100 MeV, 20k 3D hist)

Source: [`rustino_forward_1d_3d/rustino_forward_1d_3d_rustino_100p000000MeV.md`](../tests/comparisons/rustino_forward_1d_3d/rustino_forward_1d_3d_rustino_100p000000MeV.md)

| Al (mm) | 1D trans (corr) | 3D track/hist | PHITS track/hist | PHITS/3D |
|--------:|----------------:|--------------:|-----------------:|---------:|
| 0.1 | 1.000 | 1.07e−4 | 1.23e−2 | +11 390% |
| 1.0 | 1.000 | 4.09e−5 | 2.22e−3 | +5 342% |

### 5.2 Photon 1 MeV sphere exit — PHITS vs SRTC (2026-06, after brem/survival fixes)

Command: `srtc compare-sphere-exit-spectrum --particle photon --energy-mev 1.0 --radius-sweep --radii-cm 0.1,0.3,2.0 --srtc-histories 300000`

| R [cm] | Species | PHITS J [/src] | SRTC J [/src] | Ratio |
|--------|---------|---------------|---------------|-------|
| 0.1 | photon | 1.003 | 1.001 | 0.998 |
| 0.3 | photon | 1.010 | 1.003 | 0.993 |
| 2.0 | photon | 1.061 | 1.012 | 0.954 |
| 0.1 | electron | 8.67e-3 | 1.30e-3 | 0.150 (TC model gap) |
| 0.3 | electron | 8.32e-3 | 1.27e-3 | 0.153 (TC model gap) |
| 2.0 | electron | 8.28e-3 | 1.13e-3 | 0.137 (TC model gap) |

Photon J is excellent (0.2–5%). Electron J is ~7× below PHITS — see §7 "Electron exit spectrum" for the TC model explanation.

---

## 6. Reproduction commands

Build all 3D compares with:

```bash
cargo build --release --features geometry_3d
```

### Rustino / forward

```bash
# Zero-σ geometry check + PHITS void decks
cargo run --release --features geometry_3d -- compare-rustino-forward-1d-3d \
  --energy-mev 100 --mc3d-histories 20000 \
  --output tests/comparisons/rustino_forward_1d_3d

# Mono 100 MeV proton forward (runs rustino preflight first)
cargo run --release --features geometry_3d -- compare-mono-forward-1d-3d \
  --particle proton --energy-mev 100 --mc3d-histories 20000 \
  --depths-mm 0.1,1,10,50,100 \
  --output tests/comparisons/mono_forward_1d_3d

# IRENE full-spectrum forward 1D vs 3D
cargo run --release --features geometry_3d -- compare-forward-1d-3d \
  --mc3d-histories 20000 \
  --output tests/comparisons/forward_1d_3d
```

### Adjoint

```bash
# 3D adjoint dose vs the committed Geant4 adjoint solid-sphere reference
cargo test --release --features geometry_3d --test reference_adjoint_dose

# 3D adjoint workflow / reciprocity (analytic XS, no HDF5 needed)
cargo test --release --features geometry_3d --test adjoint_verification
cargo test --release --features geometry_3d --test adjoint_rustino_conservation
```

### Transport modes / PHITS / mc3d runtime knobs

```bash
# 1D forward MC vs 3D adjoint MC (StraightAhead)
cargo run --release --features geometry_3d -- compare-transport-modes \
  --transport-geometry straight_ahead \
  --mc3d-histories 10000 \
  --output tests/comparisons/transport_modes_straight

# PHITS vs SRTC with safety knobs
export PHITS_SH=/path/to/phits/bin/phits.sh
cargo run --release --features geometry_3d -- compare-phits \
  --max-secondary-stack 128 \
  --tally-checkpoint-dir tests/comparisons/phits/checkpoints \
  --output tests/comparisons/phits/compare

# Direct 3D MC run with same runtime options
cargo run --release --features geometry_3d -- mc3d \
  --config transport_config.toml \
  --max-secondary-stack 128 \
  --tally-checkpoint-dir output/checkpoints \
  --tally-checkpoint-interval 5000
```

### CLI reference — new/updated subcommands

| Subcommand | Feature | Notable flags |
|------------|---------|---------------|
| `compare-rustino-forward-1d-3d` | `geometry_3d` | `--energy-mev`, `--depths-mm`, `--phits-sh`, `--skip-phits` |
| `compare-mono-forward-1d-3d` | `geometry_3d` | `--particle`, `--energy-mev`, `--skip-rustino-preflight`, `--skip-phits` |
| `compare-forward-1d-3d` | `geometry_3d` | `--mc3d-histories`, `--all-depths`, `--tables-only` |
| `compare-transport-modes` | `geometry_3d` | `--transport-geometry`, `--mc3d-histories`, `--all-depths` |
| `compare-phits` | `geometry_3d` | `--max-secondary-stack`, `--tally-checkpoint-dir`, `--case`, `--skip-phits`, `--srtc-only` |
| `mc3d` | `geometry_3d` | `--max-secondary-stack`, `--tally-checkpoint-dir`, `--mc-histories`, `--track-output` |

Global flags (all subcommands): `--jobs`, `--seed`, `--histories-per-bin`, `--progress`.

---

## 7. Known limitations / next steps

| Item | Status | Notes |
|------|--------|-------|
| Neutron adjoint transport + display | **Landed** (2026-07-27, `feat/neutron-adjoint`) | Adjoint neutron pass (proton sources: `(Neutron, Proton)` via transposed (p,xn); neutron sources incl. `(Proton, Neutron)` via the new n→p return channel); elastic-recoil kerma response; `tally.json`/`detector-report`/viewer neutron rows live. Tests: `tests/neutron_adjoint.rs`. Open: thermal mesh (Phase 4), one-group-down neutron kernel fidelity, external neutron-benchmark anchor (currently self-consistency only) |
| PHITS exterior source `totfact` | **Open** | `0.115` calibrates 0.1 mm only; rustino/PHITS track ratio 10³–10⁴×; `cluster_ap9_1mm` −89% |
| Thin-shield Si detector (1D vs 3D adjoint) | **Open** | ~33% under-prediction at Al < 2 mm; not CSD (rustino gate passes) — likely angular/path-length / thin-detector response |
| Mono forward per_history vs adjoint fluence normalization | **Open** | Spherical4Pi 1D vs 3D exterior source dose scales differ by orders of magnitude |
| Electron coupling in adjoint 3D | **Open** | Large 3D under-prediction beyond ~1 mm Al; AE9 PHITS cluster outlier |
| **3D forward electron dose vs Geant4** | **Closed** (2026-11-24) | AE9 sphere 0.99–1.10 at 0.5–8 mm Al; mono 1/2/5 MeV within ~10% to 0.7–0.8 of range; single-particle stopping depth within 5% in Al, Si, Fe, graphite and W (W backscatter 3 points low). Causes: brems block 2.2–5× ESTAR (MT527 sub-cut photons), diluted cross-species branch, Highland used as a transport cross section, linear source-spectrum interpolation. `docs/ELECTRON_ADJOINT_CHMS_LOG.md` M8–M9. Open: adjoint brems chain (next row), water/PE stopping ~14% high. |
| **Deep-electron adjoint deficit — energy resolved** | **Open, quantified** (2026-08-29) | Measured on a 1.08 g/cm² Al sphere (Si point detector), adjoint ÷ 1D forward MC **in the `spherical_4pi` convention**, by source energy vs that energy's ESTAR range as a multiple of the shield: 1.5 MeV (0.83×) **0.03**; 2.5 MeV (1.44×) **0.88**; 3.5 MeV (2.02×) **1.68**; 5.0 MeV (2.86×) **1.50**. The deficit is confined to electrons whose range falls short of the shield — dose carried by the straggling/brems tail; above ~1.2× range the adjoint is sound and mildly hot. Over a soft trapped environment the net is **0.49×** the forward, consistent with the AE9 sphere reference (0.64 @3 mm, 0.48 @5 mm vs Geant4). **The response operator is exonerated**: folding the forward's own arrival flux through the adjoint's response function reproduces the forward dose to **0.90×** (the residual is flux below the 0.1 MeV tally floor — the spectrum tally's own `spectrum_tally_emin_mev` default), so the gap is the *arrival flux* the reverse walk delivers — 0.3–0.8 of forward across 0.15–3 MeV, ~1.2 at 5 MeV. Mechanism already isolated at track level in [`ADJOINT_ELECTRON_SINGLE_TRACK.md`](ADJOINT_ELECTRON_SINGLE_TRACK.md) (over-diffusion → turn-around → no score). Viewer no longer flags the regime (the banner and `electron_range.rs` were removed 2026-08-31: the answer depends on detector convention by up to 2.5× and a one-line warning cannot say that — see `ELECTRON_ADJOINT_CAMPAIGN_STATUS.md`). **Reproduced 2026-08-30** by `src/validation/response_fold.rs::fold_1d_closure_vs_section7` (0.864–0.906 over 1–4 mm), which also pins what the closure IS: the **1D** forward's spectrum folded against the 1D run's dose. `SRTC_E_CHMS` is a 3D multigroup track option and cannot move it — the 3D-forward fold is a separate quantity, baseline 1.41–1.46 above range rather than 0.90 (see [`ELECTRON_ADJOINT_CAMPAIGN_STATUS.md`](ELECTRON_ADJOINT_CAMPAIGN_STATUS.md)) |
| **1D `straight_ahead` vs `spherical_4pi` for electrons** | **Open** (2026-08-29) | For a solid sphere with a central detector, `spherical_4pi` matches the Geant4 AE9 reference (**0.99** @3 mm, **1.11** @5 mm) while the default `straight_ahead` reads **2.53×** @3 mm and **3.64×** @5 mm — a straight chord skips the detour a real electron takes near end-of-range. The **deterministic raytrace** transports straight along each ray and tracks `straight_ahead` to 1%, so it inherits the same over-prediction for electrons in this geometry (protons are insensitive: identical to 4 s.f. at 4 mm). Comparing an adjoint dose against a `straight_ahead` forward therefore exaggerates the adjoint deficit ~3×. Not yet pinned by a test |
| AE9 cluster vs PHITS | **Open** | `cluster_ae9_0p1mm` ~1500× gap — totfact / EGS tally / secondary physics |
| Spherical4Pi adjoint mono benchmark | **Misaligned** | Use StraightAhead slab for adjoint 1D/3D; spherical mode inverts at thick shields |
| 1D forward MC reciprocity | **Known gap** | Slab forward MC not aligned with adjoint MG/MC under IRENE scoring |
| MC uncertainty reporting | **Fixed** (2026-06) | Per-history batch variance (`src/variance.rs`); was 0% rel err in weight diagnostics |
| Secondary stack caps | **Changed** (2026-06) | Default: 1 keV energy cut only; unlimited stack (see §4.1) |
| Sphere exit species sweep | **In progress** | Partial PHITS/SRTC results; p/n/e/γ gaps in `tests/comparisons/sphere_exit_spectrum/03_species_thickness_sweep/` (run scratch, not committed) |
| Proton MG stopping (3D forward) | **Retired 2026-11-25** | the "100% escape" claim had no test; `reference_slab_spectra` (100 MeV, 30 mm Al = 81% of range: mean energy 0.976, deposit 1.010 of Geant4) and the deep AP9 sphere probe (1.07–1.17 of Geant4 to 300 mm) contradict it — see `docs/VALIDATION.md` |
| **Bremsstrahlung secondary weight** | **Fixed** (2026-06) | `track.rs`: e→γ fork was boosted by reactive/cross ≈ 1000×, inflating J_photon 100×. Fixed: Compton (γ→e) gets reactive/cross boost (fork compensation); bremsstrahlung (e→γ) and all other cross-species use `particle.weight` (exclusive rate already encoded in selection probability). See `src/mc3d/track.rs`. |
| **Photon σ_scatter survival biasing** | **Fixed** (2026-06) | `mgxs.rs`: σ_scatter included cross-block production (Compton electrons), making photon survival ≈ 0.95 instead of ≈ 0.9995. Fixed: `sigma_scatter` uses same-block only. |
| **Electron exit spectrum (thin sphere)** | **Model limitation** | J_electron ≈ 7× below PHITS for 1 MeV photon source in 0.1–2 cm Al sphere. PHITS CSDA model gives nearly straight-line electron paths (effective range L ≈ 0.13 cm > R). TC multigroup model gives L_eff ≈ 0.07 cm (diffusion-limited, from L_tr = mfp_tc/(1−μ_eff) = 0.025 cm and decreasing mfp at low E), so P(exit) ≈ 10% vs PHITS 55%. This is a fundamental TC-P0 model limitation for thin geometries — not a bug. Dose-depth and bulk transport quantities are correctly reproduced. |
| Accidental `slab_beam` deletions | **Excluded** | Not part of this phase's commits — do not rely on missing slab_beam matrix files |
| **Deterministic raytrace engine** | **Guarded** (2026-07) | Per-ray spectrum transport (`RAYTRACE DETERMINISTIC=1`) vs 1D forward MC: proton 0.93–1.02, electron 0.97–1.19 (Al + Al/Fe/W multilayer); vs 3D MG adjoint: proton 1.16–1.19, electron pinned at the known ~20× deep-electron adjoint deficit (flip-green tight target `#[ignore]`d). `tests/deterministic_raytrace.rs`, [`RAYTRACE_DETERMINISTIC.md`](RAYTRACE_DETERMINISTIC.md). |

**AI / onboarding handoff:** [`CLAUDE_GETTING_STARTED.md`](CLAUDE_GETTING_STARTED.md) — 1D regression commands, cross-section pipeline map, open-issue index.

---

## 8. Files touched — major modules

### Infrastructure / workflow

| Path | Role |
|------|------|
| `src/mc3d/limits.rs` | Default secondary stack caps |
| `src/mc3d/run_options.rs` | `Mc3dRuntimeOptions` builder + `apply_to_runner` |
| `src/mc3d/workflow.rs` | Stack enforcement, tally checkpoints, VR diagnostics |
| `src/main.rs` | CLI subcommands and runtime flag wiring |

### Physics / transport

| Path | Role |
|------|------|
| `src/mc3d/mgxs.rs` | `MultigroupXs`, P₀ collapsed coupling, isotropic μ |
| `src/mc3d/track.rs` | Multigroup collision loop, CSD policy, E1/E2 weight window |
| `src/mc3d/weight.rs` | Russian roulette, splitting, implicit capture |
| `src/physics/types.rs` | `ParticleKind::Rustino` |
| `src/mc3d/coupled.rs` | Cross-species secondary production |

### Validation harnesses

| Path | Role |
|------|------|
| `src/validation/rustino_gate.rs` | Preflight gate (forward + adjoint) |
| `src/validation/rustino_forward_1d_3d_compare.rs` | Rustino 1D/3D + PHITS void decks |
| `src/validation/mono_forward_1d_3d_compare.rs` | Mono forward 1D/3D + PHITS cross-check |
| `src/validation/forward_1d_3d_compare.rs` | IRENE forward 1D/3D |
| `src/validation/transport_modes_compare.rs` | 1D forward MC vs 3D adjoint MC matrix |
| `src/validation/phits_compare.rs` | PHITS manifest compare + runtime options |
| `tests/rustino_gate.rs` | Unit tests for gate tolerances |

### Geometry / 3D runners

| Path | Role |
|------|------|
| `src/mc3d/slab.rs` | Slab CSG stack builder |
| `src/mc3d/spherical_forward_run.rs` | Solid Si sphere + exterior source forward |
| `src/mc3d/spherical_run.rs` | Spherical adjoint dose helper |
| `src/mc3d/spherical_correction.rs` | Spherical4Pi exit correction (forward/adjoint 3D) |

### Ray-trace (phase 2)

| Path | Role |
|------|------|
| `src/raytrace/analytic.rs` | Cube slant depth τ(θ, φ) and histogram helpers |
| `src/raytrace/runner.rs` | 4π sectoring dose integration |
| `tests/raytrace_cube_analytic.rs` | Pointwise and grid verification vs analytic τ |
| `tests/raytrace_chord_distributions.rs` | Sphere and cube chords vs closed forms: off-centre detector, distribution from the centre, isotropic field (mean 4V/S, 4th moment) |
| `tests/comparisons/raytrace_validation/` | Ray-trace vs 1D/3D parity notes |

### Artifacts / logs

| Path | Role |
|------|------|
| `tests/comparisons/transport_modes_straight/` | Transport mode benchmark |
| `tests/comparisons/rustino_forward_1d_3d/` | Rustino + PHITS void runs |
| `tests/comparisons/logs/validation_summary.md` | PHITS catalog + 1D regression summary |

---

*Last updated: 2026-06-26 — bremsstrahlung weight fix (J_photon), sigma_scatter survival fix, adjoint cross-species kill fix, electron TC model gap documented.*

## Fe / W shielding curves vs Geant4 (2026-07-15, Phase-3d PR)

Geant4 11.4.1 forward `sphere_dose` (FTFP_BERT_EMZ, `SHIELD_MATERIAL` env — new)
solid-sphere dose-depth references for **iron and tungsten** shields, IRENE
350×350 km AE9 electron + AP9 proton sources, committed under
`geant4/sphere_dose/reference/fe_w_curves/`. SRTC side = trusted 1D
continuous-energy forward (`dose-depth-curve --material FE|W`), run with the
Phase-3d Bethe–Heitler brems kernel. Doses in rad/day (Si).

### AP9 protons

> **Superseded 2026-11-28.** These proton rows were single 2×10⁵-event runs
> (±25% per row) in the embedded-detector geometry (detector surface behind
> R − r_det). Regenerated at 2×10⁷ events they move by up to −39% / +60%, and in
> the shell convention a 1D calculation actually answers (`reference/shell_ap9/`)
> the 1D forward reads Fe 0.95–0.98 and W 0.92–1.00. The "thin-shield deficit"
> and "high-Z roughness" read off this table were the reference. See
> `docs/VALIDATION.md`, *Shallow high-Z proton dose*.

| depth | G4 Fe | SRTC Fe | ratio | G4 W | SRTC W | ratio |
|---|---|---|---|---|---|---|
| 0.5 mm | 5.019 | 3.868 | 0.77 | 3.395 | 2.699 | 0.79 |
| 1 mm | 3.440 | 2.340 | 0.68 | 2.894 | 1.766 | 0.61 |
| 2 mm | 1.856 | 1.571 | 0.85 | 2.060 | 1.186 | 0.58 |
| 5 mm | 0.760 | 0.872 | 1.15 | 0.726 | 0.589 | 0.81 |
| 10 mm | 0.501 | 0.517 | 1.03 | 0.204 | 0.316 | 1.55 |

Fe protons track G4 within the same thin-shield deficit pattern as Al
(0.68–0.85 shallow, ~1.0–1.15 at depth). W protons are rougher (0.58–1.55):
high-Z stopping/straggling and nuclear data — flagged for follow-up.

### AE9 electrons

> **Superseded 2026-11-28.** These rows are the embedded-detector geometry too,
> and for AE9 electrons that matters far more than for protons: with R of
> shield outside the ball (`reference/shell_ae9/`) Geant4's iron dose is 0.61 /
> 0.67 of the solid rows at 0.5 / 1 mm and tungsten's 0.39 at 0.5 mm. Against
> them the 1D forward reads iron 1.47 / 1.50 and tungsten 0.34 (2 mm: 0.96, a
> 7-hit reference row), after the `Spherical4Pi` ramp was recalibrated on the
> aluminium shell rows. See `docs/VALIDATION.md`.
> Since 2026-12-01 the 1D ramp has a material term fitted to the Geant4 POINT
> rows (`reference/point_ae9/`), against which it reads Fe 1.05 / 0.99 / 0.91
> at 0.3 / 0.5 / 1 mm and W 1.15 / 0.97 at 0.2 / 0.3 mm. Since 2027-01-01 those rows
> are single scattering and the ramp is refitted: `docs/VALIDATION.md`.

| depth | G4 Fe | SRTC Fe | ratio | G4 W | SRTC W | ratio |
|---|---|---|---|---|---|---|
| 0.5 mm | 145.3 | 229.9 | 1.58 | 7.644 | 18.90 | 2.47 |
| 1 mm | 12.45 | 33.31 | 2.68 | 0 (hole) | 0.440 | — |
| 2 mm | 1.186 | 1.153 | 0.97 | 1.444 | 0.069 | **0.05** |
| 5 mm | 0 (hole) | 0.210 | — | 0 (hole) | 0.041 | — |
| 10 mm | 0.126 | 0.110 | 0.87 | 0 (hole) | 0.018 | — |

- G4 "hole" rows scored zero events in the tiny central detector even at 3M
  events (forward MC is inefficient for γ-carried deep dose) — treat as upper
  bounds, not zeros; regenerate with the adjoint app if tighter numbers are
  needed.
- **Fe electrons**: shallow over-prediction (1.6–2.7×) matches the known
  Spherical4Pi front-loading (root-cause-D); at 2 and 10 mm SRTC tracks G4
  well (0.97 / 0.87) — the Phase-3d brems shape carries the γ-dominated
  regime correctly in Fe.
- **W electrons**: G4 shows the Z² brems regeneration clearly (W 2 mm dose
  EXCEEDS Fe 2 mm despite 2.5× the areal density); SRTC's 1D-CE electron
  model under-predicts W at 2 mm by ~20× — the high-Z bremsstrahlung
  buildup is missing from the semi-analytic electron transmission path.
  **Known gap, now measured and pinned** (same family as the then-missing
  positron-annihilation γ, which is also first-order in W; that γ is emitted
  by the 1D MC, the raytrace and the 3D multigroup stack since 2026-11-28).
