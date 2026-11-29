# Ray-trace validation: sphere and cube parity

Si thin detector, Al shield, mono **100 MeV proton** spectrum.

## Step 1 — Generate dose-depth curve

```bash
cargo run --release --features geometry_3d -- dose-depth-curve \
  --out examples/raytrace/curves/al_si_1d_dose_depth.csv
```

Output: `examples/raytrace/curves/al_si_1d_dose_depth.csv` with header  
`depth (g/cm²), dose (rad/day)` (log-spaced depths, StraightAhead fluence scale 0.25).

## Step 2 — Sphere ray-trace vs 1D curve

```bash
cargo test --features geometry_3d raytrace_sphere_1d_parity -- --nocapture
```

**Expectation:** detector at sphere centre + uniform Al shell → every ray sees the same
g/cm² → ray-trace dose equals curve lookup at shell depth (rel err < 0.01%).

Deck: `examples/raytrace/sphere_1d_parity.deck`

## Step 3 — Cube ray-trace vs 3D adjoint

```bash
cargo test --features geometry_3d raytrace_cube_3d_parity -- --ignored --nocapture
```

**Expectation:** 1 cm Al cube, Si point at centre — slant depths vary with direction;
ray-trace sectoring averages the 1D curve; 3D adjoint MC uses full cube CSG geometry.
Results written to `cube_raytrace_vs_3d.md` in this directory.

Deck: `examples/raytrace/cube_3d_parity.deck`

## Geometry models

| Test | `GEOMETRY` | Path length |
|------|------------|-------------|
| Sphere | `SPHERE` | Constant shell g/cm² |
| Cube | `CUBE` | `depth_normal / max(|n̂·x̂|, |n̂·ŷ|, |n̂·ẑ|)` |
