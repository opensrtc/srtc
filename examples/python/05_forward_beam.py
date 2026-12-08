"""A beam test: 3D forward Monte Carlo with a volume tally and a mesh map.

A 100 MeV proton pencil beam through 2 cm of aluminium onto a silicon block.
The forward engine scores volumes (the adjoint scores points), so this is the
tool for beam-line and test-fixture questions.

    python examples/python/05_forward_beam.py
"""

import srtc
from common import HISTORIES, out_dir

geo = srtc.Geometry("beam test")
geo.add(srtc.Box((-5, -5, 0), (5, 5, 2.0)), "aluminum", name="degrader")
device = geo.add(srtc.Box((-0.5, -0.5, 3.0), (0.5, 0.5, 3.05)), "silicon", name="device")
geo.add_volume_detector(device, name="device")

beam = srtc.Beam("proton", energy_mev=100.0, position=(0, 0, -10), direction=(0, 0, 1),
                 spread={"spatial_sigma_cm": 0.2})

# The mesh map is written as a VTK file (open it in ParaView); keep the run
# directory so the file survives.
workdir = out_dir("05_forward_beam")
result = srtc.forward(
    geo, beam, histories=HISTORIES,
    mesh_tallies=[srtc.MeshTally("dose_map", origin=(-2, -2, -1), size=(4, 4, 5), bins=(20, 20, 25),
                                 score=("flux", "dose"))],
    workdir=workdir,
)

d = result.detector("device")
print(f"dose in the device : {d.dose:.4e} +- {d.dose_se:.1e} {d.units['dose']}")
for species, (flux, se) in result.species_flux("device").items():
    print(f"  {species:9s} flux {flux:.4e} +- {se:.1e} {d.units['flux']}")

energy, flux, _ = result.flux("device", "proton")
peak = energy[flux.argmax()]
print(f"protons reach the device at about {peak:.0f} MeV (100 MeV at the source)")
print("mesh map:", result.mesh_files["dose_map"])
