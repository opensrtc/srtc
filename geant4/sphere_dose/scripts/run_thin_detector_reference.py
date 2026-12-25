#!/usr/bin/env python3
"""Dose in a THIN silicon detector inside a hollow shield, trapped electrons.

The other AE9 references put a silicon ball of a tenth of the wall against it:
millimetres of silicon behind a deep shield. A real device is nearer 100 um, and
behind iron or tungsten it gets a different dose, because electrons knocked out
of the wall reach all of it. Here the ball is large (3 mm radius in a 10 mm
cavity, so it is hit) at a density that makes its mean chord --areal.

    source geant4.sh; cd geant4/sphere_dose
    python3 scripts/run_thin_detector_reference.py --out reference/thin_detector_ae9.csv
"""
import argparse
import csv
import math
import os
import statistics as st
import subprocess

MATERIAL = {"al": "G4_Al", "fe": "G4_Fe", "w": "G4_W", "pe": "G4_POLYETHYLENE", "cu": "G4_Cu"}
RHO_SI = 2.33

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--app", default="build/sphere_dose")
ap.add_argument("--spectrum", default="spectra/ae9_electron.txt")
ap.add_argument("--rows", default="al:2,al:8,pe:20,fe:1,fe:5,w:2,w:5")
ap.add_argument("--areal", type=float, default=0.0233, help="mean chord [g/cm2]; 0.0233 = 100 um Si")
ap.add_argument("--cavity", type=float, default=10.0, help="cavity radius [mm]")
ap.add_argument("--det", type=float, default=3.0, help="detector radius [mm]")
ap.add_argument("--events", type=int, default=4_000_000, help="per chunk (all cores)")
ap.add_argument("--chunks", type=int, default=10)
ap.add_argument("--out", required=True)
a = ap.parse_args()

rows = []
for tag, wall in (r.split(":") for r in a.rows.split(",")):
    doses = []
    for chunk in range(a.chunks):
        env = dict(
            os.environ, GEOMETRY="cavity", CAVITY_RADIUS_MM=str(a.cavity), SPHERE_RADIUS_MM=wall,
            DET_RADIUS_MM=str(a.det), DET_DENSITY_SCALE=str(a.areal / (4 / 3 * a.det * 0.1 * RHO_SI)),
            SHIELD_MATERIAL=MATERIAL[tag], PARTICLE="e-", SPECTRUM_FILE=a.spectrum,
            SOURCE_SAMPLING="loguniform", BREM_SPLIT="100", N_EVENTS=str(a.events),
            SEED=str((chunk + 1) * 7919))
        # Judged by its RESULT line, not its exit code: a crash while the worker
        # threads shut down comes after the result.
        text = subprocess.run([a.app], env=env, capture_output=True, text=True).stdout
        phi = float(next(l for l in text.splitlines() if l.startswith("SPECTRUM phi_total")).split("=")[1])
        result = next(l for l in text.splitlines() if l.startswith("RESULT"))
        q = dict(f.split("=") for f in result.split()[1:])
        per_source = float(q["edep_MeV"]) / float(q["n"]) / float(q["si_mass_g"])
        doses.append(per_source * phi * math.pi * float(q["r_source_cm"]) ** 2 * 1.602176634e-8)
    mean, sem = st.mean(doses), st.stdev(doses) / math.sqrt(len(doses))
    rows.append([tag, wall, a.cavity, a.areal, f"{mean:.4e}", f"{sem:.1e}", a.events * a.chunks])
    print(*rows[-1], flush=True)

with open(a.out, "w", newline="") as f:
    f.write("# AE9 electron dose in a thin Si detector at the centre of a hollow shield.\n"
            "# Geant4 11.4.1 sphere_dose GEOMETRY=cavity, FTFP_BERT_EMZ, SOURCE_SAMPLING=loguniform,\n"
            f"# BREM_SPLIT=100; Si ball of {a.det:g} mm radius, density scaled to a mean chord of areal_g_cm2.\n"
            "# Isotropic IRENE 350x350 km spectrum spectra/ae9_electron.txt. sem: chunk to chunk.\n"
            "# Written by scripts/run_thin_detector_reference.py, 2026-12-25.\n")
    w = csv.writer(f, lineterminator="\n")
    w.writerow("material,wall_mm,cavity_mm,areal_g_cm2,geant4_rad_day,sem_rad_day,events".split(","))
    w.writerows(rows)
