# Example input layout

See also [`examples/README.md`](../examples/README.md).

## Directory structure

```
examples/
  fwd_transport/       # 1D forward MC (.deck / .toml)
  mc3d_adjoint/        # 3D MC adjoint (TOML + MCNP)
  mc3d_forward/         # 3D MC forward + white-boundary source (TOML + MCNP)
```

## Comparison workflow

To compare the same OLTARIS proton case across engines:

```bash
# 1D forward
srtc -i examples/fwd_transport/oltaris_al_si.deck -o output/fwd/results.out

# 3D forward (white boundary in source void)
cargo run --features geometry_3d -- mc3d \
  --config examples/mc3d_forward/slab_space.toml --histories 5000

# 3D adjoint (Workflow B demo geometry)
cargo run --features geometry_3d -- mc3d \
  --config examples/mc3d_adjoint/mc3d_demo.toml --histories 500
```

## 3D forward transport option

3D forward is selected in TOML:

- `mode = "forward"`
- `workflow = "pure_forward"`
- `[forward_source]` table → [`WhiteBoundarySource`](../src/mc3d/forward_source.rs)

Deck keyword `TRANSPORT METHOD=MC3D_FORWARD` is recognized but routes to the
`mc3d` subcommand (see `run_case` in `src/main.rs`).

## Tests

- `mc3d::forward_source::tests::*` — white-boundary sampling
- `io` — `TransportMethod::Mc3dForward` / `Mc3dAdjoint` parsing
- `mc3d::config` — `[forward_source]` TOML parsing
