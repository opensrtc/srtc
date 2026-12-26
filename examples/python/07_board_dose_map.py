"""Dose map of a circuit board, by ray trace and by 3D adjoint, saved as one study.

A board faces space on one side and an aluminium plate on the other. The parts
sit on the plate side, each a small aluminium sphere with a detector at its
centre. Both methods score every part; each writes its doses as a matrix and a colour map, and
the whole study goes into one file.

    python examples/python/07_board_dose_map.py
"""

import srtc
from common import HISTORIES, out_dir, trapped_environment

BOARD, PLATE = 6.0, 8.0        # edge lengths [cm]
THICKNESS, GAP = 0.3, 1.1      # board and plate thickness; space between them [cm]
STANDOFF, RADIUS = 0.05, 0.025  # part centre above the board; part radius [cm]
SILICON_UM = 100.0             # score both methods in the same thickness of silicon

# The board fills z = 0 .. THICKNESS and space is above it. A laminate with a
# density of its own is a srtc.CustomMaterial; see docs/python/guide.md.
geo = srtc.Geometry("board with a backing plate")
geo.add(srtc.Box((-BOARD / 2, -BOARD / 2, 0), (BOARD / 2, BOARD / 2, THICKNESS)), "fiberglass_type_e", "board")
geo.add(srtc.Box((-PLATE / 2, -PLATE / 2, -GAP - THICKNESS), (PLATE / 2, PLATE / 2, -GAP)), "aluminum", "plate")
sites = srtc.points.grid((-BOARD / 2, -BOARD / 2, -STANDOFF), (BOARD / 2, BOARD / 2, -STANDOFF), spacing=(2, 2, 1))
for i, site in enumerate(sites):
    geo.add(srtc.Sphere(RADIUS, site), "aluminum", f"part{i + 1:03d}")
geo.add_detectors(sites, prefix="part")

study = srtc.Study("board dose map", geo, trapped_environment(), duration=(5, "years"))

# One curve for both environments, from the thinnest path (a part's own wall)
# to the thickest (edge-on through the plate).
study.curve = srtc.dose_depth_curve(
    study.sources, material="al", transport_geometry="spherical_4pi", histories_per_bin=min(HISTORIES, 2000),
    depths_g_cm2=[0.05, 0.1, 0.2, 0.4, 0.7, 1, 1.5, 2.5, 4, 7, 12, 20, 40])
study.raytrace = srtc.raytrace_detectors(geo, study.sources, curve=study.curve, n_azimuth=90, n_polar=45,
                                         detector_thickness_cm=SILICON_UM * 1e-4)
study.adjoint = srtc.adjoint(geo, study.sources, histories=HISTORIES,
                             detector_areal_g_cm2=SILICON_UM * 1e-4 * 2.33)
study.settings = {"histories": HISTORIES, "silicon_um": SILICON_UM}

out = out_dir("07_board_dose_map")
ray, adj = study.raytrace.dose_map(), study.adjoint.dose_map(by_source=True)
ray.to_csv(out / "dose_raytrace.csv", comment=f"{study.name}: ray trace, per day")
adj.to_csv(out / "dose_adjoint.csv", comment=f"{study.name}: 3D adjoint, per day; rsd is the relative standard error")
# The same colour scale on both, so the pictures compare.
low = min(ray["curve dose"].min(), adj["dose"].min())
high = max(ray["curve dose"].max(), adj["dose"].max())
ray.color_map(out / "dose_raytrace.svg", title="Ray trace, per day", limits=(low, high))
adj.color_map(out / "dose_adjoint.svg", title="3D adjoint, per day", limits=(low, high))
study.save(out / "board.srtcstudy.json.gz")
study.write_viewer_files(out)

print(f"{'method':22s} {'min':>10} {'max':>10}   rad/day over {len(sites)} parts")
for name, grid in (*ray.layers.items(), ("adjoint dose", adj["dose"])):
    print(f"{name:22s} {grid.min():10.4g} {grid.max():10.4g}")
print(f"largest adjoint rsd: {adj['rsd'].max():.1%}")
print("wrote", out)
