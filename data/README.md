# Cross-Section And EM Data

Runtime physics libraries live under `data/processed/` as HDF5 files (gitignored).
They are built automatically during `cargo build` from the compendium, bundled sample
tables, and manifest sources.

## Build

```bash
# Requires libhdf5-dev (Debian/Ubuntu: sudo apt install libhdf5-dev)
cargo build
```

Set `SRTC_SKIP_DATA_BUILD=1` to skip regeneration when libraries already exist.

## Output layout

| File | Role |
|------|------|
| `materials.h5` | Compendium (411 materials + element fractions) |
| `em_stopping.h5` | Stopping powers (all materials × particles, from `data/reference/stopping`) |
| `em_photon.h5` | Photon partial cross sections |
| `hadronic.h5` | Reaction σ, channel products and spectra; p/n above 200 MeV from `data/reference/hadron_he`, ions from `data/reference/ion_frag` (~165 MB in an evaluated library) |
| `fragmentation.h5` | Tripathi / EPAX / NUCFRG parameter grids (analytic fallback only) |

The three committed `data/reference/{stopping,hadron_he,ion_frag}` databases are
Geant4-generated (see each one's README, and `geant4/stopping_tables`); they are part of
the data digest, so editing them makes built libraries stale
(`scripts/refresh_physics_data.sh`).
| `index.toml` | Library index |

## Manifests

- `data/manifests/build.toml` — used by `build.rs` (offline: xs_sample + synthesis)
- `data/manifests/default.toml` — upstream URLs for `srtc data fetch/process`
- `data/manifests/local.toml` — local reference tree (`data/reference/`, `file://` URLs)

## Local reference libraries

Download full evaluated sets into `data/reference/` for offline use (gitignored except
`data/reference/README.md`). See that file for directory layout and the path to swap in
your own FTP/HTTP mirror URLs later.

```bash
cargo run --release -- data fetch  --manifest data/manifests/local.toml
cargo run --release -- data process --manifest data/manifests/local.toml --out data/processed
```

`data/xs_sample/` remains a small CSV bootstrap seed for builds when reference data is absent.
