#!/usr/bin/env python3
"""Geant4 CAVITY reference: electron dose at the centre of a hollow shield.

GEOMETRY=cavity: vacuum inside CAVITY_RADIUS_MM, then the wall, then the source
sphere. The detector is a silicon ball at 1e-3 of its density, so it can be large
enough to be hit without shielding itself.

    python3 scripts/run_cavity_reference.py --material G4_Al --wall 1 --cavity 29 --det 2.9
"""
import argparse
import math
import os
import statistics as st
from concurrent.futures import ThreadPoolExecutor

from run_point_reference import chunk_dose, run_chunk

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--app", default="build/sphere_dose")
ap.add_argument("--material", required=True, help="NIST name, e.g. G4_Fe")
ap.add_argument("--wall", type=float, required=True, help="wall thickness [mm]")
ap.add_argument("--cavity", type=float, required=True, help="cavity radius [mm]")
ap.add_argument("--det", type=float, required=True, help="detector radius [mm], about a tenth of the cavity")
ap.add_argument("--spectrum", default="spectra/ae9_electron.txt")
ap.add_argument("--chunk", type=int, default=200_000)
ap.add_argument("--chunks", type=int, default=180)
ap.add_argument("--jobs", type=int, default=os.cpu_count() or 8)
ap.add_argument("--seed", type=int, default=7_300_000)
args = ap.parse_args()

envs = [
    dict(
        GEOMETRY="cavity",
        SHIELD_MATERIAL=args.material,
        SPHERE_RADIUS_MM=args.wall,
        CAVITY_RADIUS_MM=args.cavity,
        DET_RADIUS_MM=args.det,
        DET_DENSITY_SCALE=1e-3,
        PARTICLE="e-",
        SPECTRUM_FILE=args.spectrum,
        N_EVENTS=args.chunk,
        SEED=args.seed + i,
        PHYSLIST="FTFP_BERT_EMZ",
    )
    for i in range(args.chunks)
]
with ThreadPoolExecutor(args.jobs) as pool:
    doses = [chunk_dose(*r) for r in pool.map(lambda e: run_chunk(args.app, e), envs)]
sem = st.stdev(doses) / math.sqrt(len(doses))
print(f"{args.material} wall {args.wall:g} mm cavity {args.cavity:g} mm: {st.mean(doses):.4g} +- {sem:.2g} rad/day")
