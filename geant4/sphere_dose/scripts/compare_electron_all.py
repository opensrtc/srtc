#!/usr/bin/env python3
"""Combined electron dose-vs-depth comparison: Geant4 (forward + adjoint) as the
validated baseline, vs SRTC 1D forward MC and Shield2Dose.

Inputs (all gitignored run outputs):
  geant4/sphere_dose/out/ae9_geant4_hi.csv          (Geant4 forward)
  geant4/sphere_dose_adjoint/out/ae9_adjoint.csv    (Geant4 adjoint)
  tests/comparisons/shield2dose/shield2dose_comparison.csv  (SRTC, `srtc compare-shield2dose`)

Geant4 11.4 is the ground truth; the SRTC/G4 ratio localizes the SRTC error.
"""
import csv
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
FWD = os.path.join(ROOT, "geant4/sphere_dose/out/ae9_geant4_hi.csv")
ADJ = os.path.join(ROOT, "geant4/sphere_dose_adjoint/out/ae9_adjoint.csv")
S2D = os.path.join(ROOT, "tests/comparisons/shield2dose/shield2dose_comparison.csv")
DEPTHS = [0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.5, 2, 3, 4, 8, 10, 15, 20, 30, 40, 50]


def main():
    for p in (FWD, ADJ, S2D):
        if not os.path.exists(p):
            sys.exit(f"missing input: {p}")
    fwd = {float(r["shield_mm"]): r for r in csv.DictReader(open(FWD))}
    adj = {float(r["shield_mm"]): r for r in csv.DictReader(open(ADJ))}
    srows = [r for r in csv.DictReader(l for l in open(S2D) if not l.startswith("#"))
             if r["particle"] == "electron"]
    srtc = {float(r["shield_mm_al"]): r for r in srows}

    print(f"{'mm':>5} {'G4_fwd':>9} {'G4_adj':>9} {'SRTC':>9} {'S2D':>9} | "
          f"{'SRTC/G4a':>8} {'SRTC/S2D':>8} | {'SRTC e-':>9} {'SRTC γ':>9} {'γfrac':>5}")
    for d in DEPTHS:
        if d not in srtc:
            continue
        g4f = float(fwd[d]["geant4_rad_day"]) if d in fwd else float("nan")
        g4a = float(adj[d]["adjoint_rad_day"]) if d in adj else float("nan")
        s = srtc[d]
        sr, s2d = float(s["srtc_rad"]), float(s["shield2dose_rad"])
        e, g = float(s["srtc_electron_rad"]), float(s["srtc_photon_rad"])
        print(f"{d:5.1f} {g4f:9.3e} {g4a:9.3e} {sr:9.3e} {s2d:9.3e} | "
              f"{sr/g4a:8.3f} {sr/s2d:8.3f} | {e:9.3e} {g:9.3e} {g/(e+g):5.2f}")


if __name__ == "__main__":
    main()
