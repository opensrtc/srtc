# Adjoint neutron transport for spallation in space — implementation plan

**Status (2026-07-27): Phases 1–3 LANDED; Phase-2 adjoint COMPLETED on
`feat/neutron-adjoint`.** History: Phase 1a/1b separate neutron block
(`67a21ec`, `e7fb1bc`, `3f25e94`); Phase 2 p→n (p,xn) coupling (`694f914`);
Phase 3 >200 MeV parameterized spallation + PHITS benchmark (`ac1a074`,
`2416968`). The `feat/neutron-adjoint` branch adds what Phase 2 left open:
- the **n→p RETURN channel** (`neutron_proton_production` in
  `srtc-data/src/multigroup/mixing.rs`: MF6 MT5 ZAP=1001 ≥20 MeV + MF3 MT103
  kinematic first cut below; cross-block deposit in `matrices.rs`; rebuilt
  jendl-5 Al/Si/Fe/W — Al n→p Σ 0.86 cm²/g over 1000 entries);
- the **adjoint neutron pass** in the validated batch/viewer path
  (`adjoint_species::adjoint_passes_for`: proton sources schedule
  `(Neutron, Proton)`; neutron sources `[(N,N), (P,N), (γ,N)]`), with the
  `HadronsWithPhotons` mask for neutron primaries, the top-neutron-group
  adjoint absorptive boundary, per-group birth species in the surface-forward
  path, and neutron-block source binning;
- **kerma** in the neutron detector response: first an elastic/non-elastic
  split (elastic `2A/(A+1)²·E` at the mean A, non-elastic the full E); since
  2026-12 the material's kerma factor, built per nuclide from each reaction's
  kinematics (`srtc_data::kerma`, `PhysicsTables::neutron_kerma`);
- display: `tally.json dose_by_species.neutron`, `compare-shield2dose`
  proton/neutron columns; the viewer + `detector-report` were already
  neutron-ready and light up once nonzero.
Tests: `tests/neutron_adjoint.rs` (passes, recoil split, forward n→p,
neutron-source adjoint, proton-source neutron dose). Sections below are the
ORIGINAL design (kept for reference; §1's "single coarse hadron species" gap
description is now historical). Phase 4 (thermal mesh/S(α,β)) remains open.

This document scopes the work to give SRTC a
*true* neutron species in the coupled multigroup transport (forward **and**
adjoint), plus the high-energy spallation source needed for the space proton
environment (trapped + GCR protons to GeV).

> Companion reading: `docs/adjoint-multigroup.md` (coupled operator + transpose),
> `docs/adjoint-validation-strategy.md` (reciprocity), `PHYSICS_TRANSITION.md`
> (R1–R7 gaps), and `project_neutron_fe_sphere` findings in the neutron memory.

---

## 1. Motivation & the current gap

SRTC's multigroup stack (3D CSG MC in `src/mc3d/`) runs on a coupled
**e / γ / hadron** group structure. The "hadron"
block is a **single coarse species**, not a proton/neutron pair:

- `srtc-data/src/multigroup/matrices.rs` — `MultigroupMatrices { n_e, n_g, n_h }`;
  the doc header states *"Phase-1 hadrons are treated as a single coarse species
  (isotropic + P1)."*
- `srtc-data/src/multigroup/generate.rs:273` builds that block from
  `neutron_group_xs(...)` (neutron nuclear cross sections) **and then adds proton
  CSDA stopping** on top (ionization "Dominates nuclear XS by ~100× at proton
  energies < 100 MeV").
- `src/mc3d/coupled.rs:66` — `species_of_group` returns `Proton` for **every**
  hadron group; `from_primary(Neutron)` and `from_primary(Proton)` both map to the
  same `HadronsWithPhotons` mask.

**Consequence:** a neutron in the multigroup is transported with **proton
ionization loss it should not have** (neutrons are neutral), and there is no way to
separate a neutron flux/dose from a proton one. The adjoint is the per-moment
transpose of this forward operator (`matrices.rs:56` `TransferMatrix::transpose`),
so it inherits the same defect. The continuous-energy **1D forward** MC
(`src/transport/`, JENDL `hadronic.h5`) *does* transport neutrons as a distinct
`ParticleKind` and is correct to ~200 MeV — but it is forward-only and not the
deterministic/adjoint path.

Net: there is **no true neutron transport** in the deterministic or MC-multigroup
path, and **no spallation source above ~200 MeV** (JENDL proton evaluations cap
there; `src/physics/hadronic/analytic/fallback.rs` supplies only an
evaporation-soft analytic model beyond it — adequate for AP9, where >200 MeV is
0.8% of the flux, but **not** for GCR/trapped protons that run to GeV).

---

## 2. Target capability

1. A distinct **neutron block** in the coupled multigroup: neutron nuclear cross
   sections, **no ionization stopping**, elastic downscatter, (n,xn) multiplication,
   capture, and (optionally) thermal upscatter.
2. Cross-block transfers `p→n` (spallation production), `n→p` ((n,p)), `n→n`,
   coexisting with the existing e↔γ coupling.
3. A **spallation source** valid to multi-GeV incident proton energy (the space
   environment), replacing the >200 MeV analytic fallback.
4. Forward **and** adjoint neutron transport in the 3D MC, with the adjoint obtained
   by the existing transpose machinery.
5. Validation: forward↔adjoint reciprocity for neutron dose; OLTARIS/PHITS neutron
   spectra; a thick-target spallation-yield benchmark.

---

## 3. Architecture: current → target

| Aspect | Current | Target |
|---|---|---|
| Species blocks | e / γ / hadron (p+n lumped) | e / γ / **p** / **n** |
| Neutron energy loss | proton CSDA stopping (wrong) | none (neutral); collisional downscatter only |
| Group mesh (hadron) | ~100 groups, 0.1 MeV floor | neutron: meV → GeV; proton: keV → GeV |
| p→n production | implicit within one block | explicit `t_forward[p_group][n_group]` |
| >200 MeV source | analytic fallback (soft) | INC / high-E library / parameterized spallation |
| Adjoint | transpose(forward) — free once forward is right | unchanged mechanism |

---

## 4. Phase 1 — Separate neutron block (enabler)

Highest-value, well-bounded structural change. Unlocks a proper **3D forward
neutron spectrum** (currently blocked — see `compare-oltaris-neutron`) even before
the spallation model lands.

**Build side (`srtc-data/src/multigroup/`):**
- `matrices.rs`: extend `MultigroupMatrices` with `n_n` and neutron group bounds;
  `n_total = n_e + n_g + n_p + n_n`. Keep `TransferMatrix` shape general.
- `generate.rs` / `mixing.rs`: emit **two** hadron blocks —
  - proton block: proton nuclear XS + proton CSDA stopping (as today, minus neutron
    XS contamination),
  - neutron block: `neutron_group_xs` **with no stopping**, plus elastic
    downscatter and (n,xn)/(n,γ) reactive transfers.
- `energy_spec.rs`: allow independent proton/neutron group meshes (neutron mesh
  extended down to thermal, up to the source max).

**Runtime side:**
- `src/mc3d/coupled.rs`: 4-block `block_range`/`species_of_group`; `CoupledMask`
  gains a neutron variant; `from_primary(Neutron)` selects it.
- `src/mc3d/mgxs.rs`: `for_species(Neutron)` returns the neutron `primary_group_range`;
  neutron transport uses no stopping term.
- Detector scoring (`src/mc3d/detector.rs`) tallies the neutron block separately.

**Exit test:** a 3D **forward** solid-Fe-sphere run reports a neutron flux block
distinct from protons; `compare-oltaris-neutron` gains a `--mode 3d` that reads it.

---

## 5. Phase 2 — Cross-block transfers + adjoint

- Assemble `p→n` (from the MF6 (p,xn) yields + LAW=7 emission already parsed by
  `srtc-data/src/endf_mf6.rs`, verified hard to 200 MeV), `n→p`, and `n→n` into
  `t_forward`.
- `t_adjoint = t_forward.transpose()` **already exists** — the adjoint neutron
  operator comes for free once the forward blocks + transfers are correct. Confirm
  the electron↔photon block-swap logic in `matrices.rs` generalizes to the new
  blocks.
- Adjoint source: neutron dose response at the detector; importance propagates back
  through the transposed `n→n`, `p→n`, `n→p` couplings.

**Exit test:** forward↔adjoint **reciprocity** on a mono-energetic neutron dose
point (extend the electron-reciprocity harness pattern to neutrons).

---

## 6. Phase 3 — Spallation source above ~200 MeV (the physics crux)

This is what makes the capability meaningful for *space* (GCR/trapped protons to
GeV), and the largest unknown. Options, roughly increasing accuracy/cost:

1. **Parameterized spallation** — Silberberg-Tsao / Sihver systematics for (p,xn)
   yields + a Kalbach-Mann systematics emission spectrum. Pure-Rust, no external
   deps; moderate accuracy; fastest to land.
2. **High-energy evaluated library** — JENDL/HE-2007, TENDL, or HEAD-2009 proton
   sublibraries extended above 200 MeV; reuse the existing MF6 pipeline
   (`endf_mf6.rs`) — the parser already handles LAW=7; add **LAW=1 (Kalbach-Mann
   continuum)** extraction (currently a "planned follow-on") for evaluations that
   encode the pre-equilibrium tail there.
3. **Intranuclear cascade** — INCL++ or Bertini (external C++), highest fidelity,
   largest integration cost (FFI + build).

Recommended first cut: **Option 1** (parameterized) to get a physically-scaled
GeV source, with **Option 2** (LAW=1 + high-E library) as the accuracy upgrade.
Feed the result into the Phase-2 `p→n` transfer matrix across the full energy mesh.

**Exit test:** thick-target neutron yield vs PHITS / measured spallation data at
several proton energies (100 MeV, 500 MeV, 1 GeV).

---

## 7. Phase 4 — Thermal neutrons & upscatter

Needed if thermal capture / capture-γ dose matters (it does for thick shields).

- Extend the neutron mesh to thermal (meV) and add S(α,β) **upscatter** transfers.
- Upscatter breaks the strictly-downscattering assumption: adjoint MC needs matching
  weight handling. Lower the 0.1 MeV transport floor.

**Exit test:** thermal-neutron flux + capture-γ dose vs OLTARIS/PHITS at large Fe/W
sphere radii (where the current all-neutron ratio collapses to the thermal regime).

---

## 8. Phase 5 — Validation & benchmarks

- **Reciprocity:** forward↔adjoint neutron dose within statistics (dose-depth
  parity test, mirroring `adjoint_regression`).
- **Spectra:** `compare-oltaris-neutron` (1D + new 3D) and `compare-phits` neutron
  channels.
- **Spallation yield:** thick-target benchmark (Phase 3 exit test) into CI physics
  tier.
- **Regression:** confirm proton/e/γ results are unchanged by the block split
  (the proton block must reproduce today's hadron results once neutron XS
  contamination is removed).

---

## 9. Physics data requirements

- **Neutron transport XS** (elastic w/ angular, inelastic, (n,xn), (n,γ), thermal):
  JENDL neutron sublibrary — already present (`neutron_*_mt*` channels in
  `hadronic.h5`); needs multigroup collapse with proper downscatter/upscatter.
- **(p,xn) production ≤200 MeV:** JENDL proton MF6 MT5 yields + LAW=7 emission —
  present and verified hard (mean 42 MeV at 200 MeV incident).
- **(p,xn) production >200 MeV:** Phase-3 source (parameterized / high-E lib / INC).
- **Group meshes:** thermal→GeV neutron mesh; keV→GeV proton mesh.

---

## 10. Risks & open questions

- **Group-count / memory:** a meV→GeV neutron mesh (≥150–250 groups) plus the
  proton block enlarges the coupled matrices and MC lookup; watch `hadronic`/
  multigroup file size and adjoint tracking cost (`docs/adjoint-performance.md`).
- **Upscatter convergence:** adjoint weight stability in MC needs care with thermal
  upscatter.
- **High-energy data provenance:** JENDL/HE vs TENDL vs parameterized — different
  yields; pick one and document, validate against PHITS.
- **Adjoint physicality at GeV:** the transpose is exact for the multigroup
  operator, but the *forward* spallation model's accuracy bounds the adjoint's — a
  poor source model makes a mathematically-consistent but physically-wrong adjoint.
- **Reciprocity scope:** cross-species (p→n→dose) reciprocity is a stronger test
  than same-species; build it explicitly.

---

## 11. Sequencing & effort

| Phase | Scope | Nature | Relative effort |
|---|---|---|---|
| 1 | Separate neutron block | structural, well-bounded | **medium** — highest value/unblocks 3D fwd neutron |
| 2 | Cross-block transfers + adjoint | mostly free (transpose exists) | small–medium |
| 3 | Spallation >200 MeV source | physics, uncertain | **large** — the real research cost |
| 4 | Thermal + upscatter | iterative solve | medium |
| 5 | Validation & benchmarks | additive | medium |

**Critical path:** Phase 1 → 2 deliver correct neutron transport to ~200 MeV
(forward + adjoint) and unblock the 3D forward neutron comparison — a shippable
increment on its own. Phase 3 is what elevates it to *spallation in space* and
carries the genuine physics risk; it can proceed in parallel once the Phase-1
neutron mesh/blocks exist. **The adjoint half is nearly free** — the cost is all in
the forward physics: mechanically splitting neutrons from protons, then building a
credible GeV spallation source.

---

## 12. References

- `docs/adjoint-multigroup.md`, `docs/adjoint-performance.md`,
  `docs/adjoint-validation-strategy.md`
- Code anchors: `src/mc3d/coupled.rs`, `src/mc3d/mgxs.rs`,
  `srtc-data/src/multigroup/{matrices.rs,generate.rs,mixing.rs,energy_spec.rs}`,
  `srtc-data/src/endf_mf6.rs`, `src/physics/hadronic/analytic/fallback.rs`,
  `src/transport/`
- Validation harnesses: `compare-oltaris-neutron`, `compare-phits`,
  `adjoint_regression`
- Physics: JENDL-5 (n, p sublibraries); JENDL/HE-2007, TENDL, HEAD-2009 (high-E);
  Silberberg-Tsao / Kalbach-Mann systematics; INCL++ / Bertini (INC)
