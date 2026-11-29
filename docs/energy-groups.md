# User-defined multigroup energy groups

Space-radiation spectra (AP9/AE9, GCR, mono-energetic primaries to GeV) need hadron meshes
that span keV–GeV. SRTC uses **log-spaced** (`ilog`) multigroup bins by default for all
particle blocks.

## Syntax

### Deck (`GROUPS` card)

One particle block per line (whitespace-separated):

```text
GROUPS hadron  ilog  1.0    2000.0  100
GROUPS electron ilog  1e-3   100.0   200
GROUPS photon   ilog  1e-3   100.0   200
GROUPS hadron   ilin  1.0    500.0   50
```

Short MCNP-like form (block id `1` = hadron, default `e_min = 1 keV` for all blocks):

```text
GROUPS hadron ilog 2000 100
GROUPS electron ilog 100 200
GROUPS 1 ilog 2000 100
```

| Keyword | Meaning |
|---------|---------|
| `ilog` | Log-uniform groups: **equal lethargy width** (uniform in ln E, natural log) |
| `ilin` | Linear groups: equal ΔE |

Particle aliases: `hadron`/`proton`/`neutron`/`h`/`1`, `electron`/`e`/`2`, `photon`/`gamma`/`g`/`3`.

**Two-argument form** (`ilog E_max N`): `e_min` defaults to **1 keV** for all particle blocks;
`e_max` is explicit in the deck line.

**Three-argument form** (`ilog E_min E_max N`): explicit range (overrides defaults).

### TOML (`[energy_groups]`)

```toml
[energy_groups.hadron]
kind = "log_uniform"
e_min_mev = 0.001
n_groups = 100
# e_max_mev omitted → proton spectrum maximum at build time

[energy_groups.electron]
kind = "log_uniform"
e_min_mev = 0.001
n_groups = 200
# e_max_mev omitted → electron/photon spectrum maximum at build time
```

## Automatic E_max from spectrum (species-specific)

When `e_max_mev` is omitted (TOML `null`/absent), the multigroup build uses **species-specific**
maximum energies from the run source spectra (`spectrum_energy_caps` over inline points and
spectrum CSV files):

| Block | E_max source |
|-------|----------------|
| Electron / photon | Maximum energy in **electron** and **photon** source spectra (AE9 leptons, γ lines) |
| Hadron (proton/neutron block) | Maximum energy in **proton**, **neutron**, **ion**, and **heavy-ion** source spectra (AP9, GCR, HI primaries) |

Electron and proton caps are resolved independently — a deck with separate AP9 proton and AE9
electron spectra will get different default upper bounds for the hadron vs lepton blocks.

Fallback defaults when no spectrum is available for a species:

| Block | Default E_max |
|-------|----------------|
| Hadron | 2000 MeV |
| Electron / photon | 100 MeV |

Default **E_min** for all blocks when omitted: **1 keV** (`1e-3` MeV).

## Default meshes (no `GROUPS` / `[energy_groups]`)

When no custom mesh is specified, SRTC builds:

| Block | Mesh |
|-------|------|
| Hadron | 100 `ilog` groups, 1 keV – 2000 MeV (or spectrum cap) |
| Electron | 200 `ilog` groups, 1 keV – 100 MeV (or spectrum cap) |
| Photon | 200 `ilog` groups, 1 keV – 100 MeV (or spectrum cap) |

Specify `GROUPS` or `[energy_groups]` when you need a different range or resolution.

## Heavy-ion secondary tallies (debug)

When `separate_hi_secondary_tally = true` (default in deck/TOML `TRANSPORT`), secondaries spawned
from **heavy-ion primary histories** are scored into a separate debug tally bucket instead of the
main electron/photon/hadron spectrum rows (`hi_secondary = true` on slab MC spectrum rows; separate
`hi_secondary_detectors` bank in mc3d). This keeps very-high-energy HI fragmentation products from
polluting the main lepton/hadron tallies during OLTARIS HI cluster debugging. Set
`separate_hi_secondary_tally = false` to merge HI-derived secondaries back into the primary tallies.

## Build vs runtime

| Component | Custom groups |
|-----------|----------------|
| `srtc data build-multigroup` | Full σ tables collapsed onto the requested mesh; writes `multigroup_coupled.h5` |
| `ensure_multigroup_libraries_for_ids` | Rebuilds HDF5 when group counts or materials change |
| `MultigroupData::group_source` | Uses group boundaries stored in HDF5 (no separate runtime mesh) |
| mc3d forward/adjoint | Uses the same HDF5 boundaries via `MultigroupData` |

**Changing the energy mesh requires rebuilding `multigroup_coupled.h5`** (`srtc data build-multigroup`
or automatic rebuild on first adjoint/mc3d run when `[energy_groups]` / `GROUPS` cards are present).

### CLI example

```bash
srtc data build-multigroup \
  --materials Al,Si \
  --e-min-h 0.001 --e-max-h 2000 --n-groups-hadron 100 \
  --out data/processed/jendl-5
```

Recommended starting point for AP9-style runs: ~100 hadron `ilog` groups spanning 1 keV – 2 GeV.
