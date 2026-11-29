# Response kernels — transport once, fold forever

`srtc export-kernel` writes the transport **operator** rather than one transport
**answer**, so a consumer can evaluate an arbitrary source spectrum with a matrix
multiply instead of a Monte Carlo run.

## Why

A mission analysis wants the environment at every point of a trajectory — 100 000+
samples for a year at one-minute cadence. Measured on this machine:

| workload | cost |
|---|---|
| `dose-depth-curve`, 99 source bins × 5 depths, 5 000 hist/bin | 1.26 s |
| `hi-depth-sweep`, 28 species × 10 depths | 1.88 s |
| **`export-kernel`, 8 depths, protons + 27 ion species** | **6.6 s, 3.2 MB** |
| **folding 100 000 trajectory points × 8 depths from that file** | **0.015 s** |

Re-running transport per trajectory point is about **7.6 days** for that ladder.
Folding the kernel is fifteen milliseconds, and it agrees with the direct run to
**2.8 × 10⁻⁷** — far below any Monte Carlo error.

## Why it is allowed

Transport is **linear in the source spectrum**. A history born in source bin `i`
knows nothing about the other bins, so a run whose tallies are kept separated by
birth bin is not one answer, it is the operator that produces every answer:

```text
rate(depth) = ⟨σ, R[depth]·S⟩ = ⟨R[depth]ᵀ·σ, S⟩ = ⟨K, S⟩
```

`K` is a vector over source energy. Collapsing `R` to it costs one matvec **per
response** — not per trajectory point — after which each point is a dot product.

This is also why the export is a matrix and not a pre-collapsed dose kernel: a
consumer with its own device cross-sections (one per part in a reliability model,
say) folds each of them against the same `R` without re-running physics.

## The two legs are different objects

**Protons need a real matrix.** The 1D continuous-energy Monte Carlo makes nuclear
secondaries and straggles energy, so one source bin feeds many exit bins.

**Ions need only a transmission table.** With no fragment production an ion merely
slows and depletes — `DeterministicEngine::propagate_segments` says so in its own
comment — so one characteristic in is exactly one characteristic out, and the
operator is diagonal in a transformed coordinate. Per (species, depth, entry
energy) the whole answer is an exit energy and a surviving fraction. That is
exact, far smaller than a matrix, and carries **no output binning**, so the LET
axis can be rebinned — or recomputed for a non-silicon detector — without
re-transporting.

If fragment production is ever added this stops being true. The file records the
assumption in its `assumptions` attribute rather than leaving it implicit.

## Usage

```bash
srtc export-kernel \
  --spectrum-csv test_spectrums/350kmx350kmx53deg_proton_0gcm2.csv \
  --environment hi_flux_boundary.dat \
  --material AL --depths-g-cm2 0,1,2,5,10,20,50,100 \
  --histories-per-bin 5000 --seed 1 \
  --out kernel.h5
```

Either leg may be omitted: `--spectrum-csv` alone gives a proton-only kernel,
`--environment` alone an ion-only one.

Each column carries its **own** statistics rather than sharing the whole run's, so
this wants noticeably more histories per bin than a summed answer at the same
precision. `proton/rel_error` reports what each column actually achieved.

## File layout

```
attrs: srtc_version, command, shield_material, detector_material,
       flux_note, assumptions, ion_min_energy_mev_per_nucleon,
       histories_per_bin, seed

/axes/depth_g_cm2                      [n_d]
/axes/proton_energy_in_mev             [n_i]     bin midpoints, geometric
/axes/proton_energy_in_edges_mev       [n_i+1]
/axes/proton_energy_out_edges_mev      [n_o+1]
/proton/response                       [n_d][n_i][n_o]   transmitted protons
/proton/response_neutron               [n_d][n_i][n_o]   spallation secondaries
/proton/dose_si_rad_day                [n_d][n_i]        collapsed, the common case
/proton/rel_error                      [n_d][n_i]        per-column MC error
/proton/reference_source               [n_i]             see "self-test" below

/axes/ion_species                      [n_s]  names
/axes/ion_z, /axes/ion_a               [n_s]
/ion/depth_g_cm2, /ion/species         [n_rows]
/ion/entry_energy_mev                  [n_rows]
/ion/exit_energy_mev                   [n_rows]
/ion/survival                          [n_rows]
/ion/exit_let_si_kev_um                [n_rows]
```

**Normalisation.** Proton columns are per unit **integrated** source flux in the
bin, which is what makes the matrix independent of the spectrum it was built
with:

```text
dose(depth) = Σᵢ dose_si_rad_day[depth][i] · Sᵢ      Sᵢ = ∫ φ dE over bin i
```

**The ion table is long, not rectangular**, because an ion that stopped inside the
shield has no exit energy and a dense array would have to invent one. Rows exist
only for characteristics that survived above the per-nucleon cut.

## Folding it

```python
import h5py, numpy as np

f = h5py.File("kernel.h5")
K = f["proton/dose_si_rad_day"][:]          # [n_d][n_i]
S = f["proton/reference_source"][:]         # [n_i]

# one trajectory point
dose_vs_depth = K @ S

# a hundred thousand of them, in one GEMM
orbit = ...                                 # [n_points][n_i] integrated flux per bin
dose = orbit @ K.T                          # [n_points][n_d]
```

For heavy ions the geomagnetic cutoff is usually the only thing that varies along
an orbit, and it is a threshold on the **entry** energy axis. Sorting the rows by
`entry_energy_mev` and taking a cumulative sum from the top turns each trajectory
point into a single lookup.

### Self-test before trusting a file

`proton/reference_source` is the spectrum the matrix was built from. Folding it
back must reproduce a direct `dose-depth-curve` of the same environment on the
same ladder — the cheapest check a consumer can run, and the one that catches a
normalisation slip:

```python
folded = f["proton/dose_si_rad_day"][:] @ f["proton/reference_source"][:]
```

## What is asserted, and where

| property | test |
|---|---|
| folding the source back reproduces a direct run | `tests/response_kernel.rs` |
| the fold is linear, and doubling the source doubles the answer | `tests/response_kernel.rs` |
| columns are a response, not this spectrum's answer | `tests/response_kernel.rs` |
| the file survives the round trip to disk | `tests/response_kernel.rs` |
| the ion table reproduces the folded LET spectrum **to round-off** | `raytrace::deterministic::tests` |
| ion survival does not depend on the source weight riding it | `raytrace::deterministic::tests` |
| `dose-depth-curve` and `hi-depth-sweep` output is **byte-identical** | manual A/B, see below |

The last one is the accuracy contract in `EFFICIENCY_CAMPAIGN.md`: this change
moves no physics, so both existing commands must produce byte-identical output at
a fixed seed. They do. Gate a future change the same way — a same-code A/B against
the reverted tree, not against the stale committed `bench_fom/*.json`.

## Limits

- **Electrons are not in the kernel.** They cost ~26× a proton history and
  `adjoint-multigroup.md` records deep-electron transport as the largest open
  accuracy gap.
- **Heavy-ion flux at depth is a lower bound** — no fragment production — and LET
  is unrestricted, an upper bound for thin sensitive volumes. Both are properties
  of the engine underneath, not of the kernel.
- **The proton matrix is Monte Carlo**, so a column sampled with few histories is
  noisy in a way a deterministic table is not. `rel_error` is there to be read.
- **Nothing yet turns a kernel into a SPAR bundle.** The kernel writes the operator;
  `spar-environment` wants a differential proton spectrum and an integral-above-LET
  table. The conversion is a fold plus a rebin, and it belongs in `export-spar` — see
  [SPAR_INTERFACE.md](SPAR_INTERFACE.md).
- **The ion table's entry-energy axis is the source environment's own.** `survival` is a
  ratio, so the table rescales and re-cuts freely — a geomagnetic cutoff is exactly a
  threshold on that axis — but it does not re-grid onto a different GCR model without
  interpolation.
- **The 3D adjoint would also answer "one detector, many spectra"** and is the
  textbook fit for it, but it yields the collapsed vector rather than the matrix,
  and its own docs record a proton fidelity gap. The kernel is built from the 1D
  forward MC because that is the validated proton engine.
