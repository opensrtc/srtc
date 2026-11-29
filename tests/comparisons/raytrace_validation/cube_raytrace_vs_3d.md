# Cube ray-trace vs 3D adjoint

| Quantity | Value |
|----------|------:|
| Al cube side | 1.0 cm |
| Half side | 0.5 cm |
| Face-normal depth | 1.3495 g/cm² |
| Ray-trace dose | 8.7799e-7 rad/day |
| 3D adjoint dose (4π source) | 7.8415e-7 ± 6.97e-8 rad/day |
| 3D adj × fluence scale (0.25/1) | 1.9604e-7 rad/day |
| Relative diff (raw) | 12.0% |
| Relative diff (fluence-scaled) | 347.9% |
| Mean slant depth (RT) | 1.6484 g/cm² |
| Min / max slant depth | 1.3497 / 2.3162 g/cm² |

## Interpretation

1. **Same input fluence:** both methods consume the identical mono unit fluence, so they compare directly — raw doses agree to ~12% (ratio 0.89×). No slab fluence-scale applies here.
2. **Residual gap** is expected: ray-trace averages a **1D slab depth-dose curve** over cube slant paths, while 3D adjoint resolves angular transport in the cube CSG geometry (corner rays see longer paths; no spherical symmetry).
3. **Context:** the StraightAhead half-space scale (0.25) and the 4π scale (1) matter only for spectrum-integrated omni-environment comparisons, not this mono test (fluence-scaled diff 348% shown for reference).
4. **Pass criterion:** raw relative difference < 35%.
