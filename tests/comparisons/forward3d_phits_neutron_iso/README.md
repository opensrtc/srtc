# Isotropic 100 MeV neutrons on a 10 cm iron sphere — SRTC vs PHITS

The space-environment geometry for the neutron field: an isotropic field
outside a 10 cm iron sphere, cell flux by species in a 1 cm Si sphere at its
centre. The pencil-beam case (`../forward3d_phits_neutron/`) weighs
small-angle scattering heavily; this one measures the neutron energy physics
with the angular detail averaged out.

## Geometry and normalisation

PHITS `s-type=9, r1=r2=10.5, dir=-all` (Lambert-inward source on a 10.5 cm
sphere in void; inside an empty sphere the fluence is 1/(πr²) per source)
and SRTC `kind = "surface"`, `hemisphere = "cosine"`, `along_normal = false`
on the same 10.5 cm void sphere (`geom_srtc.mcnp`). Both per source particle;
no scale factor. SRTC's source reproduces 1/(πr²) in an empty sphere to 0.1%.

## Reproduce

```bash
# PHITS (OpenMP, ~35 min on 40 threads; 600 000 histories)
"$PHITS_ROOT"/bin/phits333_lin_openmp.exe < neutron_100mev_iso.inp
# SRTC (from this directory, with data/processed reachable as ./data/processed)
srtc mc3d --config srtc_match.toml --tally-output srtc_tally.json
```

The gate is `tests/reference_phits_neutron_iron.rs`.
