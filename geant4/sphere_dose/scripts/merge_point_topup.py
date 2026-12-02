#!/usr/bin/env python3
"""Pool an independent-seed top-up run into one row of a point-reference CSV.

    merge_point_topup.py <base.csv> <topup.csv> <depth_mm> <topup_seed_base>

The top-up is a run_point_reference.py output for the same material and depth
(usually only the noisy 0.05 / 0.025 mm radii, with a different --seed). Per radius: pooled (event-weighted) mean of the two runs (all chunks are the same size,
so this equals the mean over every chunk); se combined as sqrt(sum (n_i/N)^2 se_i^2).
Then ln D = a + b r is refitted over all three radii, exactly as run_point_reference.py."""
import math, os, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run_point_reference import fit_extrapolate
if len(sys.argv) != 5:
    sys.exit(__doc__)
base, topup, depth = sys.argv[1], sys.argv[2], float(sys.argv[3])

def rows(path):
    lines = open(path).read().splitlines()
    hdr_i = next(i for i, l in enumerate(lines) if l.startswith("particle,"))
    hdr = lines[hdr_i].split(",")
    radii = [float(c[5:-8]) for c in hdr if c.startswith("ball_") and c.endswith("_rad_day")]
    out = {}
    for l in lines[hdr_i + 1:]:
        f = l.split(",")
        pts = {r: (float(f[5+3*k]), float(f[6+3*k]), int(f[7+3*k])) for k, r in enumerate(radii)}
        out[float(f[1])] = pts
    return lines, hdr_i, radii, out

lines, hdr_i, radii, old = rows(base)
_, _, _, new = rows(topup)
pts = []
for r in radii:
    m0, s0, n0 = old[depth][r]
    if r in new[depth]:
        m1, s1, n1 = new[depth][r]
        N = n0 + n1
        m = (n0*m0 + n1*m1) / N
        s = math.sqrt((n0/N)**2*s0**2 + (n1/N)**2*s1**2)
        print(f"r {r}: old {m0:.4e}±{100*s0/m0:.2f}% ({n0:.3g}) new {m1:.4e}±{100*s1/m1:.2f}% ({n1:.3g}) "
              f"-> {m:.4e}±{100*s/m:.2f}% ({N:.3g})")
    else:
        m, s, N = m0, s0, n0
    pts.append((r, m, s, N))
d0, se0, slope = fit_extrapolate(pts)
print(f"R {depth} mm merged: point {d0:.5g} ± {se0:.2g} rad/day (RSD {100*se0/d0:.2f}%), d ln D/dr {slope:.3g}/mm")
row = f"e-,{depth},{d0:.6e},{se0:.3e},{slope:.4g}" + "".join(f",{m:.6e},{s:.3e},{n}" for _, m, s, n in pts)
shutil.copy(base, base + ".pre-topup")
out = []
for i, l in enumerate(lines):
    if i > hdr_i and float(l.split(",")[1]) == depth:
        l = row
    out.append(l)
out.insert(hdr_i, f"# R = {depth} mm: pooled with an independent-seed top-up (seed base {sys.argv[4]}) of the 0.05/0.025 mm radii.")
open(base, "w").write("\n".join(out) + "\n")
print("updated", base, "(previous copy: .pre-topup)")
