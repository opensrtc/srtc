# PHITS ↔ SRTC verification — OPUS handoff

Index for the **consolidated** PHITS forward baseline under [`tests/phits_fwd/`](../tests/phits_fwd/).
Workflow details: [`phits-verification.md`](phits-verification.md).

> **2026-06:** Bulk cluster/slab-beam decks under `tests/comparisons/phits_fwd/` were removed.
> Historical cluster AP9 results live in
> [`tests/comparisons/stratified_forward_rerun/`](../tests/comparisons/stratified_forward_rerun/).

## Quick start

```bash
source scripts/phits_env.sh

# Scoring + slab dose smoke (5 manifest cases)
cargo run --release --features geometry_3d -- compare-phits --jobs "$(nproc)"

# 5 MeV electron Al thickness sweep (bremsstrahlung forward compare)
./tests/phits_fwd/run_electron_sweep.sh
# or:
cargo run --release --features geometry_3d -- compare-electron-phits-forward --jobs "$(nproc)"
```

## Case registry

Source of truth: [`tests/phits_fwd/manifest.toml`](../tests/phits_fwd/manifest.toml)

| Category | Cases | Command |
|----------|-------|---------|
| Scoring (void transport) | `pencil_beam_void`, `void_slab_isotropic`, `void_slab_cosine` | `compare-phits` |
| Slab dose smoke | `proton_al_slab`, `electron_al_slab_1gcm2` | `compare-phits` |
| Electron Al sweep | generated `decks/electron_5mev/al_*.inp` | `compare-electron-phits-forward` |

## Key files

| Path | Role |
|------|------|
| `tests/phits_fwd/manifest.toml` | `compare-phits` registry |
| `tests/phits_fwd/phits_slab_gen.py` | Slab pencil deck generator |
| `tests/phits_fwd/run_electron_sweep.sh` | 5 MeV electron sweep driver |
| `scripts/phits_env.sh` | Intel MPI + PHITS environment |
| `src/validation/electron_phits_forward_compare.rs` | Electron sweep harness |
| `src/validation/phits_compare.rs` | `compare-phits` implementation |

## Outputs (gitignored)

| Path | Contents |
|------|----------|
| `tests/comparisons/phits/compare/` | `compare-phits` CSV/MD + `phits_runs/` |
| `tests/comparisons/electron_phits_forward/` | Electron sweep CSV/MD + runs |

## SRTC settings (electron forward)

`compare-electron-phits-forward` applies `Mc3dRuntimeOptions::unlimited_coupled_secondaries()`
so bremsstrahlung secondaries are not capped during PHITS cross-checks.

## Archived cluster baseline

Pre-consolidation IRENE AP9 cluster cases (`cluster_ap9_*`, AE9, photon, HI) and the
1700-deck slab-beam matrix are **not** in the current manifest. Frozen reruns:
[`tests/comparisons/stratified_forward_rerun/`](../tests/comparisons/stratified_forward_rerun/).
