# Phase 1a — "Make room for the neutron block" (first PR scope)

Concrete, **behavior-preserving** first PR toward Phase 1 of
`docs/NEUTRON_ADJOINT_SPALLATION_PLAN.md`. It lands the structural scaffolding for
a distinct neutron species in the coupled multigroup **without generating any
neutron physics yet**, so the follow-up data PR is an isolated diff and existing
results are provably unchanged.

## Guiding constraint

With **no neutron groups present (`n_n = 0`)**, every code path must reduce
*exactly* to today's behavior. Existing `multigroup_coupled.h5` files (which have
no neutron dataset) must load, run, and produce identical dose/flux. This is the
acceptance bar.

## Current shape (confirmed)

- Serializable type `srtc-data/src/types.rs::MultigroupMatrices`: block sizes are
  **derived from bounds lengths** — `n_e()`/`n_g()`/`n_h()` = `group_bounds_*.len()-1`;
  combined space is `[e | γ | hadron]`, `n_total = n_e+n_g+n_h`; `hadron_base() =
  n_e()+n_g()`.
- HDF5 uses **explicit named datasets** (`srtc-data/src/hdf5/multigroup.rs`
  `write_multigroup`/`read_multigroup`): `group_bounds_e/g/hadron`, `t_forward`,
  `t_adjoint`, `sigma_total`, `sigma_transport`.
- Runtime block model `src/mc3d/coupled.rs`: `species_of_group` (3-way, hadron→
  `Proton`), `block_range`, `same_block`, `CoupledMask{Leptons,Hadrons,
  HadronsWithPhotons,All}`, `from_primary`.
- `src/mc3d/mgxs.rs`: `for_species(particle)` → `CoupledMask::from_primary` +
  `primary_group_range`.
- Build: `srtc-data/src/multigroup/matrices.rs` `CoupledLayout{n_e,n_g,n_h}` +
  `build_coupled` + `to_multigroup`.

The neutron block is appended **after** the hadron/proton block, so `n_n = 0`
leaves the layout byte-identical.

## Changes (file by file)

### 1. `srtc-data/src/types.rs`
- Add `#[serde(default)] pub group_bounds_neutron: Vec<f64>`.
- Add `pub fn n_n(&self) -> usize { self.group_bounds_neutron.len().saturating_sub(1) }`
  and `pub fn neutron_base(&self) -> usize { self.n_e()+self.n_g()+self.n_h() }`.
- Extend `group_energies()` to append neutron-group midpoints (no-op when empty).
- Keep `n_total = n_e+n_g+n_h+n_n`; unchanged when `n_n = 0`. Leave the existing
  `group_bounds_hadron`/`n_h()` names as the **proton** block (a rename to
  `_proton` is deferred to avoid churn; document "hadron block == proton block").

### 2. `srtc-data/src/hdf5/multigroup.rs`
- **Write:** always emit a `group_bounds_neutron` dataset (empty array when
  `n_n = 0`), so new files are self-describing.
- **Read:** back-compat fallback — `dataset("group_bounds_neutron")` missing →
  `Vec::new()` (`n_n() = 0`). Old libraries load unchanged.

### 3. `src/mc3d/coupled.rs`
- `block_range` / `species_of_group` / `same_block`: 4 blocks
  (`e | γ | proton | neutron`); `species_of_group` returns `Neutron` for
  `g ≥ neutron_base`.
- `CoupledMask`: add a neutron-inclusive variant (mirror `HadronsWithPhotons`);
  `allows_group` handles it; `from_primary(ParticleType::Neutron)` selects it.
  With `n_n = 0` the neutron block is empty, so `allows_group` is unchanged for all
  existing groups.
- Audit for hardcoded 3-block assumptions (`n_e()+n_g()+n_h()` as "total").

### 4. `src/mc3d/mgxs.rs`
- `for_species(Neutron)`: `from_primary(Neutron)` + neutron `primary_group_range`
  (empty when `n_n = 0`). **Guard the empty range** so callers don't panic; return
  `Ok` with an empty range and document that neutron transport is inert until the
  data PR.

### 5. `srtc-data/src/multigroup/matrices.rs`
- `CoupledLayout` gains `n_n: usize` (default 0); `total()` includes it; add a
  `neutron(g)` index helper.
- `build_coupled` accepts an **optional** neutron `GroupStructure` (`None` → 0).
- `to_multigroup` writes `group_bounds_neutron` (empty when `n_n = 0`).

## Tests
- `coupled.rs`: extend the toy matrix with a synthetic neutron block; assert the
  4-block `block_range`/`species_of_group` partition covers `[0, n_total)` and
  labels each block; assert that with `n_n = 0` the results are identical to the
  3-block path (explicit regression case).
- HDF5 round-trip: write with a non-empty `group_bounds_neutron`, read back, fields
  preserved; **and** read a fixture without the dataset → `n_n() == 0`.
- Green existing suite: `adjoint_regression`, `scatter_angular_validation`,
  and the mc3d/adjoint unit tests must pass unchanged.

## Acceptance / exit criteria
- `cargo build --release --features geometry_3d` and the full test suite green.
- An existing `multigroup_coupled.h5` loads with `n_n() == 0` and a small
  mc3d run reproduces pre-PR dose within statistics
  (behavior-preserving proof).
- No neutron physics present — purely structural.

## Explicit non-goals (later PRs)
- **Phase 1b (data):** neutron group mesh (thermal→GeV), neutron nuclear XS with
  **no stopping**, elastic downscatter / (n,xn) / capture; regen
  `multigroup_coupled.h5` with a real neutron block; strip neutron XS contamination
  from the proton block.
- **Phase 2:** `p→n` / `n→p` / `n→n` transfer matrices (adjoint via the existing
  transpose).
- **Phases 3–5:** spallation source >200 MeV, thermal upscatter, reciprocity +
  PHITS/OLTARIS validation.

## Risk notes
- `for_species(Neutron)` empty-range must not panic — guard it.
- `from_primary(Neutron)` must not alter what proton/hadron transport sees
  (guaranteed while `n_n = 0` since the neutron block is empty and the proton block
  is untouched).
- Any consumer assuming exactly three blocks needs the neutron term added; grep
  `hadron_base`, `n_e() + n_g() + n_h()`, and `n_total` usages.
