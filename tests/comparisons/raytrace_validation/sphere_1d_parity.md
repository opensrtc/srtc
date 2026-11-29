# Sphere ray-trace vs 1D dose-depth curve

## Setup

- **Spectrum:** mono 100 MeV proton (1D dose-depth curve, StraightAhead fluence scale 0.25)
- **Detector:** Si thin slab (0.01 cm) at sphere centre
- **Shield:** uniform Al shell; chord depth constant for all 4π rays
- **Ray grid:** 180 azimuth × 90 polar (cosine μ bins)

## Expected result

For spherical symmetry, solid-angle-averaged ray-trace dose equals the tabulated
1D dose at the shell areal depth:

```text
D_raytrace = D_1D(depth_g_cm2)
```

## Test

```bash
cargo test --features geometry_3d raytrace_sphere_1d_parity -- --nocapture
```

Tolerance: relative error < 0.01% vs curve lookup at depths 0.027–27 g/cm² and
0.5 cm radius shell (depth ≈ 1.35 g/cm²).

## Pass criteria

| Case | Criterion |
|------|-----------|
| Multiple shell depths | `|RT − curve| / curve < 1e-4` |
| 0.5 cm radius shell | same |
| Mean slant depth | equals shell depth g/cm² |
