#!/usr/bin/env python3
"""Geant4 POINT reference: the dose at the centre of a sphere behind exactly R.

SUPERSEDED for reference/point_ae9 by run_point_ss_reference.py: with FTFP_BERT_EMZ the
small balls used here read high. Kept because run_cavity_reference.py uses its chunks.

Why: the shell-convention rows (reference/shell_*) tally a Si ball of radius
max(0.1, R/10) mm inside R of shield. A chord that reaches that ball off-axis
crosses MORE than R of shield (0.59 mm to graze a 0.1 mm ball behind 0.5 mm),
so where the dose falls steeply with depth -- range-end electrons behind high
Z -- the ball average reads well below the centre point. A point engine (the 1D
Spherical4Pi, the 3D point adjoint, OLTARIS, Shield2Dose) must be compared with
the point (docs/ELECTRON_ADJOINT_CHMS_LOG.md M17).

How: GEOMETRY=shell runs at several detector radii r, scoring the track-length
estimator of the energy deposit (edep_tl: len x unrestricted electronic dE/dx,
on every crossing -- far less variance than the edep tally in a tiny ball).
The grazing-chord excess shrinks linearly in r, so ln D(r) is fitted as
a + b r (weighted least squares over the radii) and extrapolated to r = 0. Each
radius is run in independent seed chunks until its relative standard error is
below --target-rsd (or --max-events is reached); the extrapolated standard
error propagates the fit covariance.

    python3 scripts/run_point_reference.py --material G4_Fe --depths 0.5,1 \
        --out reference/point_ae9/ae9_electron_fe.csv
"""
import argparse
import math
import os
import re
import statistics as st
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor

MEV_PER_G_TO_RAD = 1.602176634e-8


def run_chunk(app, env):
    e = dict(os.environ)
    e.update({k: str(v) for k, v in env.items()})
    out = subprocess.run([app], env=e, capture_output=True, text=True).stdout
    phi, res = None, None
    for line in out.splitlines():
        if line.startswith("SPECTRUM"):
            phi = float(re.search(r"phi_total_per_cm2=([0-9.eE+\-]+)", line).group(1))
        elif line.startswith("RESULT"):
            res = {k: float(v) for k, v in re.findall(r"(\w+)=([0-9.eE+\-]+)", line)}
    return phi, res


def chunk_dose(phi, r):
    """Dose [rad/day] of one chunk from the track-length deposit."""
    per_fluence = r["edep_tl_MeV"] / r["si_mass_g"] / r["n"] * math.pi * r["r_source_cm"] ** 2
    return per_fluence * phi * MEV_PER_G_TO_RAD


def measure_radius(args, pool, depth, rdet, seed0):
    """Run chunks at one (depth, radius) until RSD < target; return (mean, se, n_events)."""
    doses, seed, events = [], seed0, 0
    while True:
        batch = [
            dict(
                GEOMETRY="shell",
                SHIELD_MATERIAL=args.material,
                SPHERE_RADIUS_MM=depth,
                DET_RADIUS_MM=rdet,
                PARTICLE=args.particle,
                SPECTRUM_FILE=args.spectrum,
                N_EVENTS=args.chunk,
                SEED=seed + i,
                PHYSLIST=args.physlist,
            )
            for i in range(args.jobs)
        ]
        seed += args.jobs
        for phi, res in pool.map(lambda env: run_chunk(args.app, env), batch):
            if res is None:
                raise SystemExit("a Geant4 chunk produced no RESULT line")
            doses.append(chunk_dose(phi, res))
            events += int(res["n"])
        m = st.mean(doses)
        se = st.stdev(doses) / math.sqrt(len(doses)) if m > 0 else float("inf")
        rsd = se / m if m > 0 else float("inf")
        print(f"  R {depth} mm r_det {rdet} mm: {events:.3g} events, {m:.5g} rad/day, RSD {100*rsd:.2f}%", flush=True)
        if rsd < args.target_rsd or events >= args.max_events:
            return m, se, events, seed


def fit_extrapolate(points):
    """Weighted LSQ of ln D = a + b r; returns (D0, se_D0, b)."""
    xs = [p[0] for p in points]
    ys = [math.log(p[1]) for p in points]
    ws = [1.0 / (p[2] / p[1]) ** 2 for p in points]  # var(ln D) = RSD^2
    sw = sum(ws)
    sx = sum(w * x for w, x in zip(ws, xs))
    sy = sum(w * y for w, y in zip(ws, ys))
    sxx = sum(w * x * x for w, x in zip(ws, xs))
    sxy = sum(w * x * y for w, x, y in zip(ws, xs, ys))
    det = sw * sxx - sx * sx
    a = (sxx * sy - sx * sxy) / det
    b = (sw * sxy - sx * sy) / det
    var_a = sxx / det
    d0 = math.exp(a)
    return d0, d0 * math.sqrt(var_a), b


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--app", default="build/sphere_dose")
    ap.add_argument("--material", required=True, help="NIST name, e.g. G4_Fe")
    ap.add_argument("--particle", default="e-")
    ap.add_argument("--spectrum", default="spectra/ae9_electron.txt")
    ap.add_argument("--physlist", default="FTFP_BERT_EMZ")
    ap.add_argument("--depths", required=True, help="comma-separated shield thicknesses [mm]")
    ap.add_argument("--radii", default="0.1,0.05,0.025", help="detector radii [mm]")
    ap.add_argument("--chunk", type=int, default=200_000)
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 8)
    ap.add_argument("--target-rsd", type=float, default=0.02, help="per-radius RSD target")
    ap.add_argument("--max-events", type=float, default=4e9, help="per-radius event cap")
    ap.add_argument("--seed", type=int, default=9_100_000)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    radii = [float(x) for x in args.radii.split(",")]
    rows = []
    seed = args.seed
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for depth in [float(x) for x in args.depths.split(",")]:
            pts = []
            for rdet in radii:
                m, se, n, seed = measure_radius(args, pool, depth, rdet, seed)
                pts.append((rdet, m, se, n))
            d0, se0, slope = fit_extrapolate(pts)
            ball = next((p for p in pts if abs(p[0] - max(0.1, depth / 10)) < 1e-9), pts[0])
            print(f"R {depth} mm: point {d0:.5g} ± {se0:.2g} rad/day (RSD {100*se0/d0:.2f}%), "
                  f"point/ball({ball[0]}) {d0/ball[1]:.3f}, d ln D/dr {slope:.3g}/mm", flush=True)
            rows.append((depth, d0, se0, slope, pts))

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as f:
        f.write(f"# POINT reference: {args.particle} dose at the centre of a {args.material} sphere,\n")
        f.write("# behind exactly R of shield -- the quantity of a point engine (SRTC 1D Spherical4Pi,\n")
        f.write("# the 3D point adjoint, OLTARIS, Shield2Dose). Geant4 11.4 sphere_dose GEOMETRY=shell,\n")
        f.write(f"# {args.physlist}, spectrum {args.spectrum}; track-length energy-deposit estimator\n")
        f.write("# (edep_tl) at detector radii " + ", ".join(str(r) for r in radii) + " mm, ln D fitted\n")
        f.write("# linear in r and extrapolated to r = 0 (scripts/run_point_reference.py).\n")
        f.write(f"# Generated {time.strftime('%Y-%m-%d')} in {time.time()-t0:.0f} s; per-radius columns: dose, se, events.\n")
        hdr = "particle,shield_mm,geant4_point_rad_day,sem_rad_day,dlnD_dr_per_mm"
        for r in radii:
            hdr += f",ball_{r}_rad_day,ball_{r}_sem,ball_{r}_events"
        f.write(hdr + "\n")
        for depth, d0, se0, slope, pts in rows:
            line = f"{args.particle},{depth},{d0:.6e},{se0:.3e},{slope:.4g}"
            for _, m, se, n in pts:
                line += f",{m:.6e},{se:.3e},{n}"
            f.write(line + "\n")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
