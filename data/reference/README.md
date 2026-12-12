# Local reference libraries

Use this directory for **full evaluated libraries** downloaded for offline reference.
Downloaded contents are gitignored. Tracked here: this README, `isotopes.csv`, and three
Geant4-generated databases every library is built from — `stopping/` (stopping powers for
every element and compendium material, `geant4/stopping_tables`), `hadron_he/` (p and n
above 200 MeV, `geant4/hadron_tables`) and `ion_frag/` (ion reactions,
`geant4/ion_tables`); see their READMEs. All are in the data digest
(`scripts/data_version.sh`).

## Raw evaluations (the usual way to get them)

`scripts/fetch_evaluations.py` downloads the evaluations a library build reads from each
evaluator's own server, checks every file against the SHA-256 pinned in
`data/evaluations.json`, and writes them here as `endf/<library>/<folder>/<folder>_<ZZZ>-<Sym>-<A>_<MAT>.zip`
(one unmodified ENDF-6 file per zip; the layout `srtc-data`'s catalog reads). Only the
`p` / `n` / `e` / `photo` sublibraries, and only naturally occurring isotopes
(`isotopes.csv`), are written. SRTC re-hosts none of it.

```bash
./scripts/fetch_evaluations.py                          # JENDL-5 (browser step: it lists the files)
./scripts/fetch_evaluations.py --library endf-b-viii.1  # NNDC + TENDL-2025, fully automatic
./scripts/fetch_evaluations.py --downloads /media/usb   # where the JENDL-5 browser downloads are
./scripts/fetch_evaluations.py --check                  # what the store covers
```

JENDL-5 cannot be fetched by a script (JAEA's and the IAEA's servers both answer with a
bot challenge), so its base sublibraries and every published update are downloaded in a
browser and picked up from `~/Downloads`; updates are applied newest first. A store this
script fetched records its pins in `<library>/.fetch.json` and is fetched again when the
pins change; a store copied here by hand (no marker) is only ever added to.
`endf/SOURCES.md` records where each library came from and how to cite it.

To a host with no network: carry the browser downloads (and, for ENDF/B-VIII.1 or
TENDL-2025, the `endf/` tree itself) and pass `--downloads <dir>`.

CI keeps no copy of the raw files: it runs on the published charged-particle library
(`scripts/refresh_physics_data.sh --download`; docs/CI.md).

## IAEA ENDF mirrors (complete libraries, for development)

The IAEA's server has refused scripted downloads since late 2026, so these scripts now
only work where that challenge does not apply. They mirror complete libraries into
`data/reference/endf/`:

| Directory | Upstream | Notes |
|-----------|----------|-------|
| `endf/tendl-2025/` | [TENDL-2025](https://www-nds.iaea.org/public/download-endf/TENDL-2025/) | Proton / ion / neutron TENDL |
| `endf/jeff-4.0/` | [JEFF-4.0](https://www-nds.iaea.org/public/download-endf/JEFF-4.0/) | JEFF evaluated data |
| `endf/jendl-5/` | [JENDL-5](https://www-nds.iaea.org/public/download-endf/JENDL-5/) | JENDL-5 |
| `endf/endf-b-viii.1/` | [ENDF-B-VIII.1](https://www-nds.iaea.org/public/download-endf/ENDF-B-VIII.1/) | **Default** US evaluated library |

Each mirror preserves the upstream nested folders (`n/`, `p/`, `d/`, … and per-nuclide `.zip` files).

### Download scripts

```bash
# All four libraries sequentially (safest for disk)
./scripts/download_iaea_endf_libraries.sh all

# One library
./scripts/download_iaea_endf_libraries.sh tendl-2025

# All four in parallel (faster; needs ~100+ GB free)
./scripts/download_iaea_endf_libraries_parallel.sh
```

Logs: `data/reference/.download-logs/*.log`  
Resume: re-run the same command (`wget -c` continues partial files).

**Disk:** these sets are very large (often 100+ GB combined). Ensure adequate free space before starting.

Sync all libraries from bulk storage to the repo tree:

```bash
./scripts/sync_all_endf_to_root.sh
```

### Default library on root (for development)

Bulk mirrors can live on external storage (`SRTC_REFERENCE_DIR`, e.g. `/mnt/storage/srtc-reference`).
All four libraries fit on root (~33 GB when complete).

Keep a working copy of **ENDF-B-VIII.1** in the repo tree for build/dev:

```bash
# One-shot copy from storage
./scripts/sync_endf_default_to_root.sh

# Keep in sync while storage download continues
./scripts/sync_endf_default_to_root.sh --watch
```

Target: `data/reference/endf/endf-b-viii.1/` (~tens of GB when complete).

### JENDL evaluated HDF5 for a run

Build cross sections for materials in a deck or benchmark (no transmutation; natural
`Z-0` ENDF files when available, otherwise dominant isotope for that element):

```bash
./target/release/srtc data process-run --materials Al,Si --out data/processed/jendl-5
```

Point transport at the library (`PHYSICS DATA_DIR=data/processed/jendl-5 PROVIDER=jendl`
in a deck, or `--data-dir data/processed/jendl-5` on `compare-shield2dose`). The engine
builds the library automatically on first run when `PROVIDER=jendl`.

Default evaluated library: **JENDL-5**, fallback: **ENDF-B-VIII.1**.

## Other libraries (EM, fragmentation)

```text
data/reference/
  endf/             # IAEA mirrors (above)
  nist/             # ESTAR / PSTAR / ASTAR stopping
  xcom/             # photon attenuation
  epax/             # heavy-ion fragmentation (optional)
  nucfrg/           # NUCFRG parameters (optional)
```

Working copies used by the pipeline still land in `data/cache/` after `srtc data fetch`.
Point `data/manifests/local.toml` at files here with `file://` URLs.

## Workflow (local reference)

```bash
# 1. Mirror ENDF libraries (see above)

# 2. Fetch into pipeline cache from local files
cargo run --release -- data fetch --manifest data/manifests/local.toml

# 3. Process into HDF5 (future: separate HDF5 per library choice)
cargo run --release -- data process --manifest data/manifests/local.toml \
  --out data/processed
```

## Future: private FTP / HTTP mirror

When libraries are hosted on your own server, replace `file://` or IAEA URLs in the manifest
with stable `https://` or `ftp://` URLs (same relative paths under a base URL). Example:

```toml
# url = "https://your-host.example/srtc-data/endf/endf-b-viii.1/n/n_013-Al-27_1325.zip"
```

Keep `cache_file` paths unchanged so processed HDF5 layout stays stable across mirrors.
