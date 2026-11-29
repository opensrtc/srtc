# PHITS forward baseline (`tests/phits_fwd`)

Canonical PHITS reference decks for **sphere exit-spectrum** forward validation (PHITS vs SRTC).

## Recommended workflow (2026)

**Geometry:** isotropic **point source at the center** of a **solid sphere** (Al or rustino void). Score **outward current vs energy** at the spherical boundary; report **surface flux** Φ = J/(4πr²) [#/(cm²·source)] for peak-flux comparisons across radius.

**Not recommended:** slab pencil-beam dose-depth forward compares (small Si targets, poor statistics).

| File | Purpose |
|------|---------|
| `phits_sphere_point_gen.py` | Solid-sphere + point isotropic source + T-Cross exit spectra |
| `manifest.toml` | `compare-phits` registry |
| `run_sphere_exit_suite.sh` | Rustino void gate + 5 MeV electron Al sphere |

```bash
source scripts/phits_env.sh

# Default suite: rustino void (100 MeV p) + 5 MeV e⁻ in 1 cm Al sphere
cargo run --release --features geometry_3d -- compare-sphere-exit-spectrum --suite

# Rustino normalization only (expect escape fraction ≈ 1)
cargo run --release --features geometry_3d -- compare-sphere-exit-spectrum \
  --rustino-void --particle proton --energy-mev 100 --skip-srtc

./tests/phits_fwd/run_sphere_exit_suite.sh
```

Outputs: `tests/comparisons/sphere_exit_spectrum/sphere_exit_spectrum.{csv,md}`.

Parallelism: pass global `--jobs N` (default capped at 80 / `SRTC_JOBS_MAX`). Case-level workers run PHITS/SRTC cases concurrently; remaining threads split histories within each SRTC case (`jobs / case_workers`). Use `--species-thickness-sweep` to batch all 24 species×radius cases in one run instead of four sequential sweeps.

Runtime: SRTC uses default secondary caps (not unlimited brems cascade); PHITS defaults to 5000 histories/case. Typical SRTC case ≈30s at 5000 histories.

## Legacy (deprecated for forward PHITS)

| File | Notes |
|------|-------|
| `phits_slab_gen.py` / `run_electron_sweep.sh` | Slab dose-depth electron sweep — kept for regression only |
| `phits_3d_sphere.inp` | Old exterior-shell AP9 template — superseded by `phits_sphere_point_gen.py` |

## Scoring smoke (`compare-phits`)

```bash
cargo run --release --features geometry_3d -- compare-phits --jobs 80
```

Run artifacts are gitignored under `tests/comparisons/`.
