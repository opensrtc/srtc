# Phase 1b — Populate the neutron block + de-contaminate the proton block (PR scope)

Second PR of Phase 1 (`docs/NEUTRON_ADJOINT_SPALLATION_PLAN.md`), building on the
Phase 1a scaffolding (PR #33). Where 1a was behavior-preserving plumbing, **1b is
the data/physics PR**: it generates a real neutron block and gives protons their
own nuclear cross sections. It therefore **changes proton physics** and requires
validation — it is not behavior-preserving.

## What 1b fixes

Today `generate.rs:273` builds the single "hadron" block from
`neutron_group_xs(...)` **and** adds proton CSDA stopping. Two defects:

1. **Protons are transported with neutron nuclear cross sections** (wrong Coulomb /
   inelastic behavior).
2. **Neutrons (once they exist) would get proton ionization stopping** they must
   not have.

1b splits this into a **proton block** (proton nuclear XS + CSDA stopping) and a
**neutron block** (neutron nuclear XS, *no* stopping — slowing only by elastic
downscatter).

## Already in place (reduces the lift)

- `mixing.rs`: `proton_group_xs` (projectile `"p"`) and `neutron_group_xs`
  (projectile `"n"`) both exist via `charged_hadron_group_xs`, with graceful
  per-element skip when an evaluation is absent.
- 1a scaffolding: `n_n()`/`neutron_base()`, `group_bounds_neutron`, 4-block
  `coupled.rs`, `CoupledLayout.n_n`, HDF5 read/write of the neutron dataset.
- `build_coupled` block-assembly machinery (`kernels` emission + `deposit_block` +
  `csda`/`slowdown` downscatter) generalizes to a 4th block.

## Changes (file by file)

### 1. `srtc-data/src/multigroup/generate.rs` — block assembly
- **Proton block:** replace `neutron_group_xs` with `proton_group_xs` for the
  proton XS; keep `h_xs.csda = electron_slowdown_groups(gs_h, proton_points)`.
- **Neutron block:** build `n_xs = neutron_group_xs(catalog, &fractions, gs_n)` and
  **force `n_xs.csda = vec![0.0; gs_n.n_groups()]`** (neutral — the core fix).
- Pass both blocks (and `gs_n`) into `build_coupled`.

### 2. `srtc-data/src/multigroup/matrices.rs` — `build_coupled`
- Add `gs_n: &GroupStructure` + `n_xs: &HadronGroupXS` params; set
  `layout.n_n = gs_n.n_groups()`.
- Assemble the neutron block: `sigma_total`, elastic in-scatter, and **n→n elastic
  downscatter** (the *only* neutron slowing mechanism — no CSDA term). Write
  `group_bounds_neutron = gs_n.bounds_ev.clone()`.
- Leave `p→n` and `n→p` off-block transfers **zero** (Phase 2). The per-moment
  transpose (`t_adjoint`) and the `verify_transfer_matrix` gate already generalize
  to the enlarged operator.

### 3. Neutron elastic downscatter kinematics — the physics crux
Protons slow by CSDA; **neutrons slow only by elastic downscatter**. Confirm the
existing elastic kernel reproduces the neutron energy-loss-per-collision (mean
logarithmic decrement ξ ≈ 2/(A + 2/3)); if it was tuned for the proton-stopping-
dominated block, add a neutron-specific elastic downscatter so neutrons actually
lose energy between groups. **Without this, neutrons never slow down.**

### 4. `srtc-data/src/multigroup/energy_spec.rs` — neutron mesh
- Add a neutron `EnergyGroupSpec` (`gs_n`) that **defaults to the hadron mesh**
  (`gs_h`) for this cut. Thermal extension (meV) is deferred to Phase 4; keep the
  0.1 MeV floor here.

### 5. Regen + gate
- Rebuild `multigroup_coupled.h5` for Al/Si/Fe/W with the neutron block; the
  build-time `verify_transfer_matrix` self-consistency gate (budget, μ̄ range,
  adjoint-is-transpose, reciprocity sum rule) must pass for the enlarged operator.

## Validation (required — physics changed)
- **Proton dose** vs OLTARIS + Shield2Dose: the proton block switched neutron→proton
  nuclear XS; must not regress (watch the 3D Fe-sphere deficit — ideally it
  *improves*). Re-baseline `BASELINE`.
- **Reciprocity**: `adjoint_regression` + the build gate for the enlarged
  matrix.
- **Neutron-primary smoke** (new capability): an external neutron source traverses
  shielding by elastic downscatter with **no ionization loss** — assert a neutron
  penetrates a shield a proton of equal energy would not.
- **3D neutron block readout**: add `compare-oltaris-neutron --mode 3d` reading the
  neutron block. NB: with no `p→n` yet (Phase 2), a proton run produces no
  neutrons, so this only exercises a neutron *source* until Phase 2.

## Key decisions / risks
- **Proton physics shift**: `proton_group_xs` changes nuclear scattering; validate
  no proton-dose regression. Thin proton-evaluation coverage for some element →
  graceful skip drops nuclear reactions; check per-material.
- **Neutron slowing-down correctness** is the crux — a wrong/absent elastic
  downscatter means neutrons don't thermalize.
- **No source into the neutron block yet** (`p→n` is Phase 2): 1b's proton-facing
  value is the de-contaminated proton block; the neutron block is validated via a
  neutron source, not a proton cascade.
- **Matrix growth**: adding `n_n` groups enlarges the coupled matrices and MC
  lookup; watch `multigroup_coupled.h5` size and adjoint sweep cost.

## Possible split
1b-i (proton de-contamination, `proton_group_xs`) and 1b-ii (neutron block +
`build_coupled` extension) are separable; ship together only if the regen +
validation stay manageable, otherwise land 1b-i first (isolates the proton physics
shift) then 1b-ii.

## Non-goals (later PRs)
- **Phase 2:** `p→n` / `n→p` / `n→n` *cross-block* production/return transfers.
- **Phase 3:** spallation source >200 MeV.
- **Phase 4:** thermal mesh (meV) + S(α,β) upscatter.
