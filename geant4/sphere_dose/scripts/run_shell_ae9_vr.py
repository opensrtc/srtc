#!/usr/bin/env python3
"""Regenerate reference/shell_ae9/ with variance reduction.

Deep electron dose behind heavy metals is carried by rare bremsstrahlung photons
and rare high-energy primaries, so analog runs score a handful of hits (SE 20-95%
behind >= 2 mm Fe/Cu/W). This driver reruns every row with
  SOURCE_SAMPLING=loguniform  primary energies log-uniform, weight f(E) E ln(Emax/Emin)/Phi
  BREM_SPLIT=N                each eBrem interaction emits N photons of weight w/N
Both are unbiased: sphere_dose scores every deposit with the track weight. The
same app, physics list, geometry (GEOMETRY=shell, det = max(0.1, R/10) mm) and
source as the analog rows.

usage: run_shell_ae9_vr.py [--materials pe,al,fe,cu,w] [--events 4e7] [--jobs 50]
       [--app build/sphere_dose] [--out-dir reference/shell_ae9]
(run from geant4/sphere_dose with geant4.sh sourced)
"""
import argparse, csv, datetime, os, subprocess, sys

MAT = {  # tag: (name, NIST material, density g/cm3, depths mm)
    "pe": ("polyethylene", "G4_POLYETHYLENE", 0.94, [3, 5, 10, 20, 50]),
    "al": ("aluminium", "G4_Al", 2.699, [0.5, 1, 2, 3, 5, 8]),
    "fe": ("iron", "G4_Fe", 7.874, [0.5, 1, 2, 5, 10]),
    "cu": ("copper", "G4_Cu", 8.96, [0.3, 0.5, 1, 2, 5]),
    "w": ("tungsten", "G4_W", 19.3, [0.5, 1, 2, 5, 10]),
}

ap = argparse.ArgumentParser()
ap.add_argument("--materials", default="pe,al,fe,cu,w")
ap.add_argument("--events", type=float, default=4e7)
ap.add_argument("--chunk-events", type=int, default=1_000_000)
ap.add_argument("--brem-split", type=int, default=100)
ap.add_argument("--jobs", type=int, default=50)
ap.add_argument("--app", default="build/sphere_dose")
ap.add_argument("--out-dir", default="reference/shell_ae9")
ap.add_argument("--seed", type=int, default=9_300_000)
a = ap.parse_args()

env = dict(os.environ, SOURCE_SAMPLING="loguniform", BREM_SPLIT=str(a.brem_split))
for i, tag in enumerate(a.materials.split(",")):
    name, nist, rho, depths = MAT[tag]
    seed0 = a.seed + 100_000 * list(MAT).index(tag)
    raw = os.path.join(a.out_dir, f".raw_{tag}.csv")
    subprocess.run([sys.executable, "scripts/run_sweep_parallel.py", "--app", a.app,
                    "--particle", "e-", "--spectrum", "spectra/ae9_electron.txt",
                    "--events", str(int(a.events)), "--events-depth-cap", "1",
                    "--chunk-events", str(a.chunk_events), "--jobs", str(a.jobs),
                    "--geometry", "shell", "--material", nist,
                    "--thicknesses", ",".join(f"{d:g}" for d in depths),
                    "--seed", str(seed0), "--out", raw], env=env, check=True)
    rows = list(csv.DictReader(l for l in open(raw) if not l.startswith("#")))
    nch = -(-int(a.events) // a.chunk_events)
    out = os.path.join(a.out_dir, f"ae9_electron_{tag}.csv")
    with open(out, "w") as f:
        f.write(f"""# AE9 electron dose behind a {name} ({nist}, {rho} g/cm3) shell
# Geant4 11.4.1 forward sphere_dose, FTFP_BERT_EMZ (G4EMLOW 8.8 / G4NDL 4.7.1 /
# G4PARTICLEXS 4.2; full statement geant4/GEANT4_PHYSICS.md), serial run manager.
# GEOMETRY=shell: R (shield_mm) of shield OUTSIDE a Si ball of radius det_mm =
# max(0.1 mm, R/10), so every radial ray crosses exactly R before the detector --
# what the 1D Spherical4Pi and the 3D point adjoint mean by "R mm". The solid-sphere
# references (fe_w_curves/) embed the same ball INSIDE the R sphere instead (detector
# behind R - det_mm).
# Isotropic boundary source (cosine-law from a sphere SOURCE_GAP_MM = 0.5 mm outside
# the shield), IRENE 350x350 km export: spectra/ae9_electron.txt.
# Generated {datetime.date.today()} by scripts/run_shell_ae9_vr.py with variance reduction:
# SOURCE_SAMPLING=loguniform (weighted log-uniform primary energies) and
# BREM_SPLIT={a.brem_split} (eBrem secondary splitting, weight w/{a.brem_split}); both unbiased, all
# scoring uses track weights. {nch} independent {a.chunk_events:.0e}-event chunks per row, seeds from
# {seed0} in row order. geant4_rad_day is the dose over all chunks, sem_rad_day its
# standard error over chunks, nonzero_chunks the chunks that scored.
""")
        f.write("particle,shield_mm,geant4_rad_day,edep_MeV,n_events,det_mm,sem_rad_day,nonzero_chunks\n")
        for r in rows:
            f.write(f"e-,{float(r['shield_mm']):g},{r['geant4_rad_day']},{r['edep_MeV']},"
                    f"{r['n_events']},{r['det_mm']},{r['sem_rad_day']},{r['nonzero_chunks']}\n")
    os.remove(raw)
    print(f"wrote {out}", flush=True)
