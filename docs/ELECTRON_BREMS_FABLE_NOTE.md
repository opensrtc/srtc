# Note for Fable: where the remaining electron discrepancies live

> **RESOLVED 2026-11-24 — read [`ELECTRON_ADJOINT_CHMS_LOG.md`](ELECTRON_ADJOINT_CHMS_LOG.md)
> M8 and M9 instead.** Suspects 1–4 below were each confirmed single-particle
> and fixed: (1) the brems block is scaled by the MF26 number fraction above
> the photon cut; (2) the diluted branch had a units bug in its fix, now
> default on; (3)/(4) Highland replaced by a Molière + Mott transport cross
> section and CH-MS made the default. Two source faults this note did not
> anticipate turned up on the way (linear spectrum interpolation, mono launch
> energy). Forward AE9 is 0.99–1.10 of Geant4 at 0.5–8 mm Al. What is still
> open is the **adjoint** bremsstrahlung chain — M9's last section.
> The text below is kept as the record of the hand-off.

Written 2026-11-23, after M5–M7 of
[`ELECTRON_ADJOINT_CHMS_LOG.md`](ELECTRON_ADJOINT_CHMS_LOG.md). Read that log's
M5 onward first; this note is the hand-off: suspect locations, ranked, each with
the measurement that points at it and the measurement that would confirm it.
Companion to [`ADJOINT_ELECTRON_FABLE_BRIEF.md`](ADJOINT_ELECTRON_FABLE_BRIEF.md),
which predates all of this and whose blocker-2 framing M5 changes.

## What is settled (do not re-litigate)

- **Photon transport is right.** Mono-photon sources, absolute detector photon
  flux vs Geant4: within 2% at 0.1 and 1 MeV, 2–30 mm Al (M5).
- **CH-MS electron transport is right to ~0.8 of the range.** Absolute electron
  detector flux 0.84–0.99 of Geant4 (M6); backscatter 24–31% → 2–3%; absolute
  dose within 10% to 0.8 range (M5).
- **The sphere harness now returns absolutes.** Three faults fixed at source on
  2026-11-23 (FixedPerBin double /N, uniform-μ source, Population weight); the
  probe geometry mismatch is behind `SRTC_PROBE_MATCH_G4_GEOM=1`. Any absolute
  quoted from `spherical_forward_run` before that date is wrong by ~N and ~2×.

## The single-particle debug mode — use it first

`brems_yield_single_electron` in `tests/sphere_forward_electron_probe.rs`: one
pencil electron at a time into thick Al via `track_particle_3d` with waypoint
recording and the workflow's own `TrackOptions`. No sphere, detector, source
normalization or cross-engine convention — the instrument that cleared M4's
ambiguity. Per electron-energy bin it prints ESTAR S_rad, the table rate
(`rad_tab`), the realised emission (`S_rad_mc`), and table-vs-realised photon
counts. Extend it rather than writing another harness: path-to-stop and
energy-at-depth distributions come from the same waypoints. Geant4's twin is
`sphere_dose` with `TRACK_DUMP=<csv> N_EVENTS=1` (primary steps only).

```
SRTC_E_CHMS=1 SRTC_PROBE_E0=5 SRTC_PROBE_HISTORIES=20000 \
cargo test --release --features geometry_3d --test sphere_forward_electron_probe \
  brems_yield_single_electron -- --ignored --nocapture
```

## Suspects, ranked

### 1. The multigroup brems production block is 2.4–4.6× ESTAR — DATA

**Evidence (M7):** `rad_tab / S_rad(ESTAR)` = 2.45 at 4–5 MeV rising to 4.55 at
10–30 keV, at every energy. CH-MS realises the table faithfully (n_mc/n_tab
1.06–1.18), so its yield is 2.3–2.6× ESTAR — the same factor as the 2.3× photon
flux excess vs Geant4 in M6, flat across photon energy 0.01–10 MeV.

**Where:**
- `srtc-data/src/multigroup/matrices.rs:366–409` — the e→γ block is deposited
  with `deposit_block_cross(..., e_xs.bremsstrahlung[ge], ...)`, which
  renormalises the kernel to the FULL σ_brems.
- `srtc-data/src/electron_endf.rs:63` — σ_brems is MF23 **MT527**, a photon
  NUMBER cross section integrated down to the evaluation's own low-k bound.
- `srtc-data/src/multigroup/kernels.rs:187` (`bremsstrahlung_emissions_tabulated`)
  — spreads that σ over [`k_min`, E] only; `k_min` is the lowest photon group
  bound (`matrices.rs:328`).

**Hypothesis:** every photon MT527 counts below `k_min` is re-spread above it.
The inflation then goes as 1 / (fraction of the MF26 spectrum above `k_min`),
which grows toward low E — the observed trend. A flat-in-lethargy estimate gives
~1.5× at 5 MeV and ~2.3× at 30 keV for a 10 eV bound vs 1 keV `k_min`: right
direction, short of the full factor, so expect a second contributor (check the
MF26 LAW=1 normalisation convention and the 3-sub-point averaging in
`matrices.rs:375`, which pushes three emission sets and relies on the deposit
to renormalise).

**Confirm:** compute ∫_{k_min/E}^1 p(y) dy / ∫_{y_lo}^1 p(y) dy from the MF26
rows per electron group; if its reciprocal reproduces the `tab/E` column, done.
The pin `mgxs::tests::discrete_brems_tables_are_consistent` only asserts
`rad_matrix < S_total` — tighten it to `rad_matrix ≈ S_rad` (ESTAR fixture).

**Reverses an earlier conclusion.** `docs/ADJOINT_FIX_STRATEGY.md:777`
("σ_brems provenance RESOLVED… no data change needed") found the same 2.4×
energy excess and judged it harmless because transported >0.1 MeV photons were
only 1.2–1.6× Geant4. That was measured on the non-CH-MS path, which realises
15–36% of the table (suspect 2). The excess is not "almost entirely below
100 keV": under CH-MS it is 2–3× in every band above 0.1 MeV too (M6).

**Cost:** any edit under `srtc-data/src` disowns every built library; the
multigroup layer must be rebuilt (`srtc data build-multigroup`, merges by
default) and `scripts/refresh_physics_data.sh` run.

### 2. The non-CH-MS cross-species branch is diluted — TRANSPORT, coupled to 1

**Evidence:** default path realises 0.15–0.36 of the table emission rate (M7);
yield 0.79 of ESTAR only because 2.4× table × ~0.3 realisation ≈ 0.8. M4's
`SRTC_E_CSD_BRANCH_FIX` (12.6× photons) removed the dilution on top of the
over-high table — consistent, not mysterious.

**Where:** `src/mc3d/track.rs` — flight sampled at σ_t − σ_csd, branch fraction
taken from the full `same` (which contains σ_csd); see the comment at
`track.rs:58` and `mgxs::sample_collision_csd_excluded`.

**The coupling to get right:** fixing the table (1) ALONE, with CH-MS still
default-off, drops the default yield from 0.79 to ~0.3 of ESTAR — a regression.
Ship 1 together with either the CH-MS default flip or the branch fix, and
re-measure the yield with the single-particle probe in each configuration.

### 3. CH-MS is inactive below 0.1 MeV — TRANSPORT

`CHMS_E_MIN_MEV = 0.1` (`track.rs:169`). Below it the electron reverts to the
diluted branch (rows < 0.1 MeV in M7 realise 0.13–0.19 of the table). Small in
dose; matters for the low-energy photon and photoelectron tails.

### 4. Residual deep electron deficit with CH-MS — past ~0.8 of the range

**Evidence:** with CH-MS, electron flux 0.84 at 8 mm (0.83 range) and 0.61 at
10 mm (1.04 range); absolute dose 0.90 / 0.67 (M5–M6). The photon excess partly
masks this in dose, so fix 1 first and re-measure — the deficit will grow.

**Where to look:** energy-loss straggling in the MG electron CSD
(`apply_electron_mg_csd`, `landau_fluctuation_mev` in `track.rs`) — an
end-of-range deficit is the signature of too little range straggling; and the
low-energy electron group widths (group snapping near the cut). Ruled out:
`max_collisions = 256` truncation (single-particle probe: 0 truncated of 20 000).

**Confirm:** single-particle path-to-stop and projected-depth-at-stop
distributions vs Geant4 `TRACK_DUMP`, at 5 MeV: compare widths, not means.

### 5. Minor / known

- Photon-induced electrons at 0.1 MeV drift 1.22 → 0.70 of Geant4 with depth
  (5e-4 flux, photoelectrons) — low priority.
- Without CH-MS the shallow absolute dose is 30–46% hot — over-diffusion
  (24–31% backscatter vs a few % physical). CH-MS fixes it; no separate work.
- Three tests fail on a clean tree, unrelated to physics: `mono_forward_1d_3d`
  and `rustino_forward_1d_3d` (CSV parse, `UnequalLengths` at line 2) and
  `raytrace_cube_3d_parity` (no data rows in
  `examples/raytrace/curves/al_si_1d_dose_depth.csv`).

## Re-measure on the corrected harness before trusting

- The brief's blocker-2 table (adjoint ÷ forward by band at 1.08 g/cm²) was
  measured through the old harness: the forward denominator carried the
  uniform-μ source and, where the probe set the depth, the geometry mismatch.
  Re-run it before explaining it.
- `geant4/sphere_dose/KNOWN_ISSUES.md` "3D forward still ~2–3× off 1D" was
  mostly fault 2 and is updated; any committed `forward_1d_3d` baseline that
  quotes harness absolutes predates the fix.
