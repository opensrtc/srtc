# Stratified AP9 forward rerun (archived)

Historical validation from the pre-consolidation PHITS cluster baseline. Deck
generators under `tests/comparisons/phits_fwd/` were removed; **this directory
keeps frozen PHITS outputs and comparison CSVs only.**

## View archived results

```bash
python3 tests/comparisons/stratified_forward_rerun/summarize_stratified_rerun.py
```

Outputs: `stratified_forward_rerun.csv`, `stratified_forward_rerun.md`.

## What still runs

Steps 2–5 of the old protocol (rustino gate, rustino forward 1D/3D, SRTC forward
1D/3D) do not depend on deleted cluster decks:

```bash
./tests/comparisons/stratified_forward_rerun/run_validation.sh --srtc-only
```

## What no longer runs

- Cluster deck regeneration (`gen_cluster_decks.py`)
- PHITS void cluster reruns (`void/cluster_ap9_void_*.inp`)
- `compare-phits --case cluster_ap9_*` (cases removed from `tests/phits_fwd/manifest.toml`)

For current PHITS work use [`tests/phits_fwd/README.md`](../../phits_fwd/README.md)
and `srtc compare-electron-phits-forward`.
