#!/usr/bin/env python3
"""Displacement damage in a thin silicon part behind millimetres to decimetres of shield.

`run_thin_cell_ddd.py` covers 1-500 um. Here the part is a large ball at a density
that makes its mean chord --areal (as `run_thin_detector_reference.py`), in a cavity
inside the shield, so deep shields still score. Damage is track length x NIEL with the
curves SRTC folds, including the neutrons protons make in the shield, so SRTC / Geant4
compares transport and not the NIEL evaluation.

    source geant4.sh; cd geant4/sphere_dose
    python3 scripts/run_deep_damage.py --out reference/deep_damage.csv
"""
import argparse
import math
import os
import statistics as st
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
NIEL = os.path.join(HERE, "..", "..", "..", "data", "niel")
SHIELD = {"al": "G4_Al", "fe": "G4_Fe", "pe": "G4_POLYETHYLENE"}
SOURCE = {"proton": ("proton", "ap9_proton"), "electron": ("e-", "ae9_electron")}
RHO_SI = 2.33

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--app", default="build/sphere_dose")
# particle:shield:wall mm:cavity mm:ball mm:chunks
ap.add_argument("--rows", default=(
    "proton:al:1:10:3:40,proton:al:3:10:3:40,proton:al:10:20:10:80,proton:al:30:50:30:80,"
    "proton:al:100:100:60:80,proton:al:200:150:100:120,proton:fe:50:50:30:120,proton:pe:200:150:100:80,"
    "electron:al:1:10:3:40,electron:al:2:10:3:80,electron:al:4:10:3:120"))
ap.add_argument("--areal", type=float, default=0.0233, help="mean chord [g/cm2]; 0.0233 = 100 um Si")
ap.add_argument("--spectrum", help="spectra/<name>.txt instead of the trapped-belt one")
ap.add_argument("--chunk-events", type=int, default=1_000_000)
ap.add_argument("--jobs", type=int, default=90)
ap.add_argument("--out", required=True)
a = ap.parse_args()


def neutron_curve(z, path):
    with open(os.path.join(NIEL, "neutron_elements.csv")) as f, open(path, "w") as out:
        lines = [l.strip().split(",") for l in f if not l.startswith("#")]
        col = lines[0].index(f"Z{z}")
        out.writelines(f"{l[0]},{l[col]}\n" for l in lines[1:])


def chunk(job):
    row, seed, curve = job
    particle, shield, wall, cavity, ball, _ = row
    name, spectrum = SOURCE[particle]
    env = dict(
        os.environ, GEOMETRY="cavity", CAVITY_RADIUS_MM=cavity, SPHERE_RADIUS_MM=wall,
        DET_RADIUS_MM=ball, DET_DENSITY_SCALE=str(a.areal / (4 / 3 * float(ball) * 0.1 * RHO_SI)),
        SHIELD_MATERIAL=SHIELD[shield], PARTICLE=name,
        SPECTRUM_FILE=os.path.join(HERE, "..", "spectra", (a.spectrum or spectrum) + ".txt"),
        SOURCE_SAMPLING="loguniform", N_EVENTS=str(a.chunk_events), SEED=str(seed),
        NIEL_PROTON_CSV=os.path.join(NIEL, "si_proton.csv"),
        NIEL_ELECTRON_CSV=os.path.join(NIEL, "si_electron.csv"),
        NIEL_NEUTRON_CSV=curve, G4FORCENUMBEROFTHREADS="1")
    text = subprocess.run([a.app], env=env, capture_output=True, text=True).stdout
    # Judged by the RESULT line, not the exit code: a crash while the worker
    # threads shut down comes after the result.
    phi = float(next(l for l in text.splitlines() if l.startswith("SPECTRUM phi_total")).split("=")[1])
    q = dict(f.split("=") for f in next(
        l for l in text.splitlines() if l.startswith("RESULT")).split()[1:])
    scale = phi * math.pi * float(q["r_source_cm"]) ** 2 / float(q["n"])
    vol = float(q["det_volume_cm3"])
    return [float(q["edep_MeV"]) / float(q["si_mass_g"]) * scale * 1.602176634e-8] + [
        float(q[f"niel_{p}_MeV_cm3_per_g"]) / vol * scale for p in "pen"]


with tempfile.TemporaryDirectory() as tmp, open(a.out, "w") as f:
    curve = os.path.join(tmp, "n.csv")
    neutron_curve(14, curve)
    f.write("# Ionising dose and displacement damage in a thin Si part inside a hollow shield.\n"
            "# Geant4 11.4.1 sphere_dose GEOMETRY=cavity, FTFP_BERT_EMZ, SOURCE_SAMPLING=loguniform.\n"
            f"# Si ball, density scaled to a mean chord of {a.areal} g/cm2 (100 um at 0.0233). Damage is\n"
            "# track length x NIEL: data/niel/si_{proton,electron}.csv and the Z14 column of\n"
            "# neutron_elements.csv. Spectra spectra/{ap9_proton,ae9_electron}.txt. *_se: chunk to\n"
            "# chunk. Written by scripts/run_deep_damage.py.\n"
            "particle,shield,wall_mm,cavity_mm,ball_mm,tid_rad_day,tid_se,"
            "ddd_p_mev_g_day,ddd_p_se,ddd_e_mev_g_day,ddd_e_se,ddd_n_mev_g_day,ddd_n_se,events\n")
    seed = 1_700_000
    for row in (r.split(":") for r in a.rows.split(",")):
        n = int(row[5])
        with ThreadPoolExecutor(a.jobs) as ex:
            got = list(ex.map(chunk, [(row, seed + i, curve) for i in range(n)]))
        seed += n
        cols = [f"{st.mean(c):.4e},{st.stdev(c) / math.sqrt(n):.1e}" for c in zip(*got)]
        line = ",".join(row[:5] + cols + [str(n * a.chunk_events)])
        print(line, flush=True)
        f.write(line + "\n")
        f.flush()
