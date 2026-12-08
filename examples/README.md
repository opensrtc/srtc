# Example inputs

Examples are grouped by transport engine so 1D forward and 3D MC cases stay easy
to compare.

## Layout

| Folder | Engine | How to run |
|--------|--------|------------|
| [`fwd_transport/`](fwd_transport/) | 1D forward Monte Carlo | `srtc -i examples/fwd_transport/oltaris_al_si.deck …` |
| [`mc3d_adjoint/`](mc3d_adjoint/) | 3D multigroup MC adjoint | `cargo run --features geometry_3d -- mc3d --config examples/mc3d_adjoint/mc3d_demo.toml` |
| [`mc3d_forward/`](mc3d_forward/) | 3D multigroup MC forward (isotropic environment) | `cargo run --features geometry_3d -- mc3d --config examples/mc3d_forward/slab_space.toml` |
| [`mc3d_forward/`](mc3d_forward/) beam sources | point / pencil / surface / Gaussian / mesh | `cargo run --features geometry_3d -- mc3d --config examples/mc3d_forward/pencil.toml` |
| [`raytrace/`](raytrace/) | Solid-angle ray-trace dose from tabulated depth curves (named curves, CSV units headers) | `cargo run --features geometry_3d -- raytrace -i examples/raytrace/spherical_al.deck` — see [docs/raytrace.md](../docs/raytrace.md) |
| [`python/`](python/) | Any, scripted | `pip install -e ./python && python examples/python/01_detector_grid.py` — see [docs/python](../docs/python/README.md) |
PHITS cross-check decks live under [`tests/phits_fwd/`](../tests/phits_fwd/) — see [`docs/phits-opus-handoff.md`](../docs/phits-opus-handoff.md), `srtc compare-phits`, and `srtc compare-electron-phits-forward`.

Deck files use `../../data/` and `../../test_spectrums/` relative paths.

## Transport methods (decks)

| `TRANSPORT METHOD=` | Meaning |
|---------------------|---------|
| *(omit)* / `MC` | 1D forward MC (`fwd_transport/`) |
| `MC3D_FORWARD` | Redirects to `srtc mc3d` + `mc3d_forward/` (see error hint) |
| `MC3D_ADJOINT` | Redirects to `srtc mc3d` + `mc3d_adjoint/` |
| `RAYTRACE` | Deterministic 4π ray-trace dose from tabulated depth curves (`raytrace/`) |

3D runs use TOML + MCNP geometry under `mc3d_*` folders.

## White-boundary forward source (3D)

Space radiation is modeled as an **isotropic environment**: primaries are
launched inward (cosine law) from a sphere just enclosing every material region,
with energies from the same IRENE fluence file used in 1D/adjoint benchmarks.
`region_id` names the void the environment fills; that sphere must lie in void
inside the world, and the run refuses otherwise. Tallies are per source particle;
multiply by `environment_area_cm2` (πR² of the launch sphere, printed and written
to `tally.json`) for dose per unit environment fluence. An `infinite_slab` run has
no such sphere and keeps the older volume source (uniform births in the void).

Configure in TOML:

```toml
mode = "forward"
workflow = "pure_forward"

[forward_source]
region_id = 0
particle = "proton"
fluence_file = "test_spectrums/350kmx350kmx53deg_proton_0gcm2.csv"
fluence_scale = 1.0
```

See [`docs/mc3d-3d-transport.md`](../docs/mc3d-3d-transport.md) for physics
notes and validation commands.

## Phased roadmap

1. **Done** — folder split, `MC3D_FORWARD` / `MC3D_ADJOINT` method labels,
   white-boundary forward sampling + unit tests.
2. **Done** — spherical 3D forward example (`spherical_space.toml`); fluence scale from
   `transport_geometry` (slab 0.25 vs 4π 1.0); HDF5 `source_spectrum.h5` loader.
3. **Later** — deck-driven `srtc mc3d` (geometry path in deck); per-surface area samplers.
