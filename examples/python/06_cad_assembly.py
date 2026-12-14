"""Work on an imported CAD assembly: read its design tree, give every instance
of a part the same material, and put a detector in every instance of a part.

The assembly is the 18-piece AS1 test model (`examples/step/as1_assembly.stp`):
a plate, two L-brackets, a rod, and nuts and bolts that each appear many times.

    python examples/python/06_cad_assembly.py

Converting the STEP file needs the `srtc-cad` binary
(`cargo build --release -p srtc-cad`); without it the script says so and stops.
"""

import sys

import srtc
from common import HISTORIES, REPO, out_dir, trapped_environment

out = out_dir("06_cad_assembly")
try:
    asm = srtc.Assembly.import_cad(REPO / "examples" / "step" / "as1_assembly.stp", out=out / "as1.geo")
except srtc.EngineNotFound as err:
    print(f"skipped: {err}")
    sys.exit(0)

# 1. Read the model before touching it. Repeated parts are collapsed (x6), and
#    each line carries the part id that selects it.
print(asm.tree_text())
print()

# 2. Materials belong to the part, so one line covers every instance. Rules are
#    patterns on part names; later rules win. Always look at what was missed.
matched = asm.assign_materials({"nut": "iron", "bolt": "iron", "rod": "iron"}, default="aluminum")
for rule, parts in matched.items():
    print(f"{rule:12s} -> {[p.name for p in parts]}")
for line in asm.problems():
    print("note:", line)
print("mass [g]:", {k: round(v, 1) for k, v in asm.mass_table().items()})
print()

# 3. One detector in EVERY instance of the bolt. The point is given in the
#    bolt's own frame (default: the centre of its bounding box) and placed by
#    each instance's transform.
detectors = asm.add_detectors("bolt")

run = srtc.adjoint(asm, trapped_environment(), histories=HISTORIES, seed=1)
dose = run.dose("rad")

print(f"{'detector':10s} {'tree path':48s} {'rad/day':>9}")
rows = ["detector,path,x_cm,y_cm,z_cm,dose_rad_day"]
for (instance, det), d in zip(detectors.items(), dose):
    print(f"{det.name:10s} {instance.path:48s} {d:9.4f}")
    rows.append(f"{det.name},{instance.path},{det.position[0]},{det.position[1]},{det.position[2]},{d}")
print(f"\nworst-case bolt: {dose.max():.4f} rad/day; spread max/min {dose.max() / dose.min():.2f}")
(out / "bolt_dose.csv").write_text("\n".join(rows) + "\n")
print(f"wrote {out / 'bolt_dose.csv'}")
