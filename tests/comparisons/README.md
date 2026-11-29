# Cross-code comparison tests

All SRTC validation comparisons against **PHITS**, **OLTARIS**, **Shield2Dose**, and related
baselines live under this tree. **Input decks and scripts are tracked**; **run artifacts are
gitignored** (see root `.gitignore`).

## Layout

| Path | Command / workflow | Contents |
|------|-------------------|----------|
| `tests/phits_fwd/` | PHITS decks, manifest, generators | Tracked `.inp`, `.toml`, scripts |
| `phits/compare/` | `compare-phits` | CSV/MD reports, `phits_runs/` |
| `phits/adhoc/` | manual PHITS runs | Single-deck artifacts |
| `oltaris/1d/` | `compare-oltaris` | MC vs OLTARIS 1D reference |
| `oltaris/hi/` | `compare-oltaris-hi` | Heavy-ion boundary flux |
| `shield2dose/` | `compare-shield2dose` | IRENE Shield2Dose vs SRTC |
| `triple/` | `compare-all` | Shield2Dose vs 1D forward MC |
| `sphere_exit_spectrum/` | `compare-sphere-exit-spectrum` | PHITS vs SRTC exit currents (see `03_species_thickness_sweep/` partial results) |
| `spherical_4pi/` | `compare-spherical-4pi` | 4π geometry modes |
| `transport_modes/` | `compare-transport-modes` | Transport mode matrix |
| `forward_1d_3d/` | `compare-forward-1d-3d` | 1D vs 3D forward |
| `slab_geometries/` | `compare-slab-geometries` | Slab geometry benchmark |
| `viewer_adjoint_vs_1d/` | `scripts/compare_viewer_adjoint_vs_1d.py` | 3D adjoint (viewer HTTP API) vs 1D forward, Al sphere sweep |
| `scania_truck_fe_vs_al/` | `run_study.py` (see its `README.md`) | Deterministic raytrace vs 3D adjoint on a 560-instance STEP truck, Fe and Al arms, 10 raytrace-gated Si detectors |

## PHITS quick start

```bash
source scripts/phits_env.sh

./tests/phits_fwd/run_electron_sweep.sh
cargo run --release --features geometry_3d -- compare-phits --jobs "$(nproc)"
```

See [`../phits_fwd/README.md`](../phits_fwd/README.md).

## General compare commands

All `compare-*` subcommands default to `--output tests/comparisons/<name>/`. Ad-hoc transport
runs still use `output/<deck_stem>/` (not comparisons).

### 1D baseline regression (OLTARIS + Shield2Dose)

```bash
./target/release/srtc compare-oltaris --histories 100000 --seed 1
./target/release/srtc compare-shield2dose --histories 100000 --seed 1 --jobs 48
./target/release/srtc compare-all --histories 100000 --seed 1 --jobs 48 \
  --mg-data-dir data/processed/jendl-5
./target/release/srtc compare-transport-modes --histories 100000 --jobs 12
cargo test --release --features geometry_3d --test reference_adjoint_dose
```

See [`docs/CLAUDE_GETTING_STARTED.md`](../docs/CLAUDE_GETTING_STARTED.md) for interpretation and open issues.
