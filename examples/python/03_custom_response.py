"""Fold your own response functions over a finished run.

The run keeps the particle fluence at each detector per energy group, so any
response — a NIEL curve, a cross section, a damage coefficient — is a fold over
that fluence. No new transport.

Three responses on one run, for a solar cell behind coverglass:

  1. displacement-damage dose in silicon (the repository's NIEL curves),
  2. the fluence of protons above 10 MeV (a step function),
  3. a made-up device response written as a plain Python function.

    python examples/python/03_custom_response.py
"""

import numpy as np

import srtc
from common import HISTORIES, NIEL, trapped_environment

# A cell behind 100 um, 300 um and 1 mm of cover (aluminium stands in for the
# coverglass here). One geometry per thickness: the cell sits at the centre.
thicknesses_um = [100, 300, 1000]

# 1. NIEL: MeV cm2/g per particle, so the fold is displacement-damage dose in MeV/g.
niel = srtc.Response.from_csv(
    {"proton": NIEL / "si_proton.csv", "electron": NIEL / "si_electron.csv"},
    name="Si NIEL", unit="MeV cm2/g",
)

# 2. A step: count protons above 10 MeV. The fold is a fluence, 1/cm2.
hard_protons = srtc.Response.from_function(
    lambda energy_mev, particle: (energy_mev > 10.0) * 1.0,
    particles=("proton",), name="protons > 10 MeV",
)


# 3. Any function of energy and particle. This one is illustrative only.
def upset_cross_section_cm2(energy_mev, particle):
    if particle != "proton":
        return np.zeros_like(energy_mev)
    return 1.0e-12 * (1.0 - np.exp(-np.maximum(energy_mev - 20.0, 0.0) / 30.0))


upsets = srtc.Response.from_function(upset_cross_section_cm2, particles=("proton",), name="upsets")

print(f"{'cover':>8} {'TID rad/day':>12} {'DDD MeV/g/day':>14} {'p>10MeV /cm2/day':>17} {'upsets/day':>11}")
for t_um in thicknesses_um:
    geo = srtc.Geometry(f"cell behind {t_um} um")
    geo.add_shell(inner_radius=0.05, thickness=t_um * 1e-4, material="aluminum")
    geo.add_detector((0, 0, 0), name="cell")
    run = srtc.adjoint(geo, trapped_environment(), histories=HISTORIES)
    print(
        f"{t_um:6d}um {run.dose('rad')[0]:12.3f} {run.fold(niel)[0]:14.4e} "
        f"{run.fold(hard_protons)[0]:17.4e} {run.fold(upsets)[0]:11.3e}"
    )

# The split of the last run's damage dose by arriving particle:
by_species = run.fold(niel, by_species=True)
print("\ndamage dose behind 1 mm by arriving particle (MeV/g/day):",
      {k: float(f"{v[0]:.4g}") for k, v in by_species.items()})
