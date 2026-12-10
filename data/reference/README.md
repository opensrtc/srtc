# Local reference libraries

Use this directory for **full evaluated libraries** downloaded for offline reference.
Downloaded contents are gitignored. Tracked here: this README, `isotopes.csv`, and three
Geant4-generated databases every library is built from — `stopping/` (stopping powers for
every element and compendium material, `geant4/stopping_tables`), `hadron_he/` (p and n
above 200 MeV, `geant4/hadron_tables`) and `ion_frag/` (ion reactions,
`geant4/ion_tables`); see their READMEs. All are in the data digest
(`scripts/data_version.sh`).

## Raw evaluations by element (the usual way to get them)

The IAEA refuses scripted downloads (HTTP 403), so the evaluations a library build reads
are published as one GitHub release, `endf-elements-jendl-5`, with one asset per element
in its natural isotopic composition (`isotopes.csv`): the `p` / `n` / `e` / `photo` files
`srtc data endf-files` resolves (JENDL-5 first, then ENDF/B-VIII.1, then TENDL-2025),
plus `manifest.json` and `SHA256SUMS`. With an element's files here, any material
containing it builds exactly as on the publishing host.

```bash
./scripts/fetch_endf_elements.sh --all                        # every element
./scripts/fetch_endf_elements.sh --elements N,Ca              # what a failed build names
./scripts/fetch_endf_elements.sh --materials "Lead",water_liquid
./scripts/fetch_endf_elements.sh --list                       # sizes, gaps
```

To a host with no network: `scripts/data_transfer.sh export <dir>` on a connected checkout
of the same commit, copy `<dir>`, then `scripts/data_transfer.sh import <dir>` (carries
the prebuilt library for that code version too). `export <dir> --tar` also writes one
file, `<dir>.tar` + `.sha256`, and `import <dir>.tar` takes it directly.

Publishing (maintainer, from a host with the complete store below):
`scripts/publish_endf_elements.sh --dry-run`, then without `--dry-run` (`--replace` to
update). It refuses when an element's natural isotopes are only partly evaluated on that
host — a minimal store's W-184 standing in for all of natural tungsten, for example.

## IAEA ENDF mirrors (evaluated nuclear data)

Download all four libraries from IAEA NDS into `data/reference/endf/`:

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
