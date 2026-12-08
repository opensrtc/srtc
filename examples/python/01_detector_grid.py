"""Place detectors automatically and map the dose inside a box.

An electronics box: 2 mm aluminium walls, with a tungsten spot shield on one
face. Detectors are generated on a grid through the interior — no hand-placed
points — and the dose map is written as a CSV.

    python examples/python/01_detector_grid.py
"""

import numpy as np

import srtc
from common import HISTORIES, out_dir, trapped_environment

geo = srtc.Geometry("electronics box")
box = geo.add(srtc.Box.centered((10, 8, 4)), "aluminum", name="walls")
interior = geo.add(srtc.Box.centered((9.6, 7.6, 3.6)), None, name="interior")
# A 1 mm tungsten patch outside the +z wall, over one corner of the board.
geo.add(srtc.Box((1.0, 0.0, 2.0), (4.0, 3.0, 2.1)), "tungsten", name="spot_shield")

# A 3 x 3 grid of points on the board plane, kept only where they fall inside
# the interior (and 1 um clear of any surface).
board = srtc.points.grid((-4, -3, 1.0), (4, 3, 1.0), shape=(3, 3, 1))
detectors = geo.add_detectors(board, prefix="board", inside=interior)
print(f"{len(detectors)} detectors placed")

result = srtc.adjoint(geo, trapped_environment(), histories=HISTORIES)

dose = result.dose("rad")                       # rad per day, per detector
for det, d in zip(detectors, dose):
    print(f"  {det.name}  ({det.position[0]:5.1f}, {det.position[1]:5.1f})  {d:8.3f} rad/day")

under_patch = [i for i, d in enumerate(detectors) if 1.0 <= d.position[0] <= 4.0 and 0.0 <= d.position[1] <= 3.0]
print(f"under the tungsten patch: {dose[under_patch].mean():.3f} rad/day; "
      f"elsewhere: {np.delete(dose, under_patch).mean():.3f} rad/day")

path = out_dir("01_detector_grid") / "dose_map.csv"
result.to_csv(path)
print("wrote", path)
