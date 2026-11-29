#!/usr/bin/env python3
"""Adjoint (reverse MC) sphere-dose sweep + AE9 fold, validated against forward.

For each Al shield radius the adjoint app is run once (pseudo-particles born on
the Si detector, reverse-tracked to the shield surface). It writes an energy
response matrix R(E) = edep response per unit primary fluence (histogram
'electron RM vs e- primary energy' in adjoint_sim.ascii). We fold that with the
AE9 differential fluence phi(E):  raw(depth) = sum_i R(E_i) * phi(E_i).

The adjoint absolute normalization (adjoint-source area, 1/E sampling, per-N) is
opaque, so we calibrate ONE constant C = forward/raw on the shallow depths where
forward MC is trustworthy, then check C is depth-independent (that validates the
adjoint depth-shape) and apply it to the deep points where forward is starved.
"""
import argparse
import math
import os
import re
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor

DEFAULT_THICK = [0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.5, 2, 3, 4, 8, 10, 15, 20, 30, 40, 50]

MAC = """/RMC01/geometry/SetSensitiveVolumeRadius {det} mm
/RMC01/geometry/SetShieldingThickness {rad} mm
/adjoint_physics/UseProtonIonisation false
/adjoint_physics/UseGammaConversion false
/adjoint_physics/UseBremsstrahlung true
/adjoint_physics/UseCompton true
/adjoint_physics/UseMS true
/adjoint_physics/UsePEEffect true
/adjoint_physics/SetEminForAdjointModels 1. keV
/adjoint_physics/SetEmaxForAdjointModels 10. MeV
/run/initialize
/run/setCut 1.000e-02 mm
/adjoint/DefineExtSourceOnExtSurfaceOfAVolume Shielding
/adjoint/SetExtSourceEmax 10. MeV
/adjoint/DefineAdjSourceOnExtSurfaceOfAVolume SensitiveVolume
/adjoint/SetAdjSourceEmin 1. keV
/adjoint/SetAdjSourceEmax 10. MeV
/RMC01/analysis/SetExponentialSpectrumForAdjointSim e- 1. cm-2 1. 1e-3 10. MeV
/RMC01/analysis/SetExpectedPrecisionOfResults 0.
/adjoint/start_run {events}
"""


def load_spectrum(path):
    E, F = [], []
    for line in open(path):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        a = line.split()
        E.append(float(a[0]))
        F.append(float(a[1]))
    return E, F


def interp_loglog(E, F, e):
    if e <= E[0]:
        return F[0] if e == E[0] else 0.0
    if e >= E[-1]:
        return 0.0
    lo = 0
    while lo < len(E) - 1 and E[lo + 1] < e:
        lo += 1
    e0, e1, f0, f1 = E[lo], E[lo + 1], F[lo], F[lo + 1]
    if f0 > 0 and f1 > 0:
        t = (math.log(e) - math.log(e0)) / (math.log(e1) - math.log(e0))
        return math.exp(math.log(f0) + t * (math.log(f1) - math.log(f0)))
    t = (e - e0) / (e1 - e0)
    return f0 + t * (f1 - f0)


def parse_response_matrix(ascii_path):
    """Return [(E, R)] from the 'electron RM vs e- primary energy' histogram."""
    rows, inh = [], False
    for line in open(ascii_path):
        if "electron RM vs e- primary energy" in line:
            inh = True
            continue
        if inh and "histogram" in line and "RM vs e-" not in line:
            break
        m = re.match(r"\s*\d+\s+([0-9.eE+\-]+)\s+([0-9.eE+\-]+)\s*$", line)
        if inh and m:
            rows.append((float(m.group(1)), float(m.group(2))))
    return rows


SI_DENSITY = 2.33  # g/cm^3


def run_depth(app, r, det_divisor, events, specE, specF):
    det = max(0.1, r / det_divisor)  # mm
    with tempfile.TemporaryDirectory() as d:
        mac = os.path.join(d, "run.mac")
        open(mac, "w").write(MAC.format(det=det, rad=r, events=events))
        subprocess.run([app, mac], cwd=d, capture_output=True, text=True)
        rows = parse_response_matrix(os.path.join(d, "adjoint_sim.ascii"))
    fold = sum(R * interp_loglog(specE, specF, E) for E, R in rows)
    # Dose ~ edep / mass, so divide the folded (edep-like) response by the Si
    # detector mass (the detector size varies with depth), leaving only a single
    # depth-independent adjoint normalization constant to calibrate.
    r_cm = det / 10.0  # mm -> cm
    mass_g = (4.0 / 3.0) * math.pi * r_cm ** 3 * SI_DENSITY
    return r, det, fold / mass_g


def read_forward_csv(path):
    out = {}
    for line in open(path):
        if line.startswith("particle") or not line.strip():
            continue
        c = line.split(",")
        out[float(c[1])] = (float(c[2]), float(c[6]))  # geant4_rad_day, s2d
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--app", default=os.path.abspath("build/exampleRMC01"))
    ap.add_argument("--spectrum", default="../sphere_dose/spectra/ae9_electron.txt")
    ap.add_argument("--forward-csv", default="../sphere_dose/out/ae9_geant4_hi.csv")
    ap.add_argument("--events", type=int, default=1_000_000)
    ap.add_argument("--det-divisor", type=float, default=10.0)
    ap.add_argument("--jobs", type=int, default=17)
    ap.add_argument("--calib-max-mm", type=float, default=4.0,
                    help="fit the normalization constant on depths <= this (forward-trusted)")
    ap.add_argument("--thicknesses", default=None)
    ap.add_argument("--out", default="out/ae9_adjoint.csv")
    a = ap.parse_args()

    thick = ([float(x) for x in a.thicknesses.split(",")] if a.thicknesses else DEFAULT_THICK)
    specE, specF = load_spectrum(a.spectrum)
    fwd = read_forward_csv(a.forward_csv) if os.path.exists(a.forward_csv) else {}

    print(f"[adjoint sweep] {len(thick)} depths, {a.events} events each, jobs={a.jobs}", flush=True)
    results = {}
    with ThreadPoolExecutor(max_workers=a.jobs) as ex:
        for r, det, raw in ex.map(
            lambda rr: run_depth(a.app, rr, a.det_divisor, a.events, specE, specF), thick
        ):
            results[r] = (det, raw)
            print(f"  {r:6.1f} mm  raw_fold={raw:.4e}", flush=True)

    # Calibrate C on shallow depths against forward Geant4.
    cs = [fwd[r][0] / results[r][1] for r in thick
          if r <= a.calib_max_mm and r in fwd and results[r][1] > 0]
    cs.sort()
    C = cs[len(cs) // 2] if cs else 1.0
    spread = (max(cs) / min(cs)) if cs else float("nan")
    print(f"\n[calibration] C(shallow<= {a.calib_max_mm}mm) median={C:.4e}  "
          f"spread(max/min)={spread:.2f}  (=> depth-shape agreement)", flush=True)

    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with open(a.out, "w") as f:
        f.write("shield_mm,adjoint_rad_day,forward_rad_day,shield2dose_rad_day,"
                "adj_over_fwd,adj_over_s2d\n")
        print(f"\n{'mm':>6} {'adjoint':>11} {'forward':>11} {'s2d':>11} "
              f"{'adj/fwd':>8} {'adj/s2d':>8}")
        for r in thick:
            det, raw = results[r]
            adj = C * raw
            g4, s2d = fwd.get(r, (float('nan'), float('nan')))
            aof = adj / g4 if g4 == g4 and g4 else float('nan')
            aos = adj / s2d if s2d == s2d and s2d else float('nan')
            f.write(f"{r},{adj:.6e},{g4:.6e},{s2d:.6e},{aof:.4f},{aos:.4f}\n")
            print(f"{r:6.1f} {adj:11.4e} {g4:11.4e} {s2d:11.4e} {aof:8.3f} {aos:8.3f}")
    print(f"\nwrote {a.out}")


if __name__ == "__main__":
    main()
