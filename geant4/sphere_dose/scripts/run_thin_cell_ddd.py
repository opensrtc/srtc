#!/usr/bin/env python3
"""Thin-cell displacement-damage reference: Geant4 `sphere_dose`, GEOMETRY=shell.

A small detector ball (the "cell": mean chord 4r/3) of a chosen semiconductor
behind a thin Al shell, in an isotropic trapped-proton or trapped-electron
field. Per case the app scores, in the ball,

  * the ionising dose (energy deposit / mass), and
  * the displacement-damage dose: track length x NIEL, averaged over each
    step's energy interval, with the NIEL curve SRTC itself folds
    (`data/niel/<material>_{proton,electron}.csv`), so SRTC / Geant4 compares
    transport, not the NIEL evaluation.

Each case runs `--chunks` independent seeds; the standard error is chunk to
chunk. Writes `<out-dir>/thin_cell_ddd.csv`:

  particle,det_material,det_radius_um,shell_um,tid_rad_day,tid_se,
  ddd_mev_g_day,ddd_se,ddd_proton_mev_g_day,ddd_electron_mev_g_day

Normalisation as `run_sweep.py`: per-day = per-source x Phi_total x pi R_s^2.

Usage:
  source "$G4_INSTALL"/bin/geant4.sh
  python3 scripts/run_thin_cell_ddd.py --out-dir reference/thin_cell_ddd --jobs 48
"""
import argparse
import math
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

MEV_PER_G_TO_RAD = 1.602176634e-8
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))

SPECTRA = {
    "proton": ("proton", "spectra/ap9_proton.txt"),
    "electron": ("e-", "spectra/ae9_electron.txt"),
}
# SRTC NIEL slug -> Geant4 NIST detector material.
MATERIALS = {"si": "G4_Si", "gaas": "G4_GALLIUM_ARSENIDE", "ge": "G4_Ge"}


def run_chunk(app, env):
    e = dict(os.environ)
    e.update({k: str(v) for k, v in env.items()})
    out = subprocess.run([app], env=e, capture_output=True, text=True).stdout
    phi, res = None, {}
    for line in out.splitlines():
        if line.startswith("SPECTRUM"):
            phi = float(re.search(r"phi_total_per_cm2=([0-9.eE+\-]+)", line).group(1))
        elif line.startswith("RESULT"):
            for k, v in re.findall(r"(\w+)=([0-9.eE+\-]+)", line):
                res[k] = float(v)
    if phi is None or res.get("n", 0) <= 0:
        raise RuntimeError(f"no RESULT for {env}")
    scale = phi * math.pi * res["r_source_cm"] ** 2 / res["n"]  # per day per source
    return (
        res["edep_MeV"] / res["si_mass_g"] * scale * MEV_PER_G_TO_RAD,
        res["niel_p_MeV_cm3_per_g"] / res["det_volume_cm3"] * scale,
        res["niel_e_MeV_cm3_per_g"] / res["det_volume_cm3"] * scale,
    )


def mean_se(xs):
    m = sum(xs) / len(xs)
    if len(xs) < 2:
        return m, 0.0
    return m, math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - 1) / len(xs))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--app", default=os.path.join(HERE, "..", "build", "sphere_dose"))
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--particles", default="proton,electron")
    ap.add_argument("--materials", default="si,gaas,ge")
    ap.add_argument("--det-radius-um", default="75,7.5", help="proton cases")
    # Electrons: no ball under ~25 um. With the Goudsmit-Saunderson multiple
    # scattering of FTFP_BERT_EMZ (and _LIV) a 7.5 um ball behind 100 um of Al
    # reads 0.95 of the unshielded fluence above 0.25 MeV, where the energy lost
    # crossing the shell alone allows 0.76; _EMY, the standard EM list and a
    # 25 um ball under _EMZ all read 0.76-0.82 (2026-12-07).
    ap.add_argument("--electron-det-radius-um", default="75,25")
    ap.add_argument("--shell-um", default="1,5,10,50,100,500")
    ap.add_argument("--events-per-chunk", type=int, default=400_000)
    ap.add_argument("--chunks", type=int, default=8)
    ap.add_argument("--jobs", type=int, default=24)
    ap.add_argument("--physlist", default="FTFP_BERT_EMZ")
    a = ap.parse_args()

    cases = [
        (p, m, float(r), float(t))
        for p in a.particles.split(",")
        for m in a.materials.split(",")
        for r in (a.electron_det_radius_um if p == "electron" else a.det_radius_um).split(",")
        for t in a.shell_um.split(",")
    ]

    def one(case, chunk):
        p, m, r_um, t_um = case
        g4p, spec = SPECTRA[p]
        return run_chunk(
            a.app,
            {
                "GEOMETRY": "shell",
                "SPHERE_RADIUS_MM": t_um * 1e-3,
                "DET_RADIUS_MM": r_um * 1e-3,
                # Source sphere close to the shell: every primary crosses it, so
                # the hit fraction is (r / R_s)^2.
                "SOURCE_GAP_MM": max(0.2 * r_um, 2.0) * 1e-3,
                "DET_MATERIAL": MATERIALS[m],
                "PARTICLE": g4p,
                "SPECTRUM_FILE": os.path.join(HERE, "..", spec),
                "NIEL_PROTON_CSV": os.path.join(ROOT, "data", "niel", f"{m}_proton.csv"),
                "NIEL_ELECTRON_CSV": os.path.join(ROOT, "data", "niel", f"{m}_electron.csv"),
                "N_EVENTS": a.events_per_chunk,
                "PHYSLIST": a.physlist,
                "SEED": 1 + chunk,
                "G4FORCENUMBEROFTHREADS": 1,
            },
        )

    jobs = [(c, k) for c in cases for k in range(a.chunks)]
    with ThreadPoolExecutor(a.jobs) as pool:
        out = list(pool.map(lambda j: one(*j), jobs))
    os.makedirs(a.out_dir, exist_ok=True)
    path = os.path.join(a.out_dir, "thin_cell_ddd.csv")
    with open(path, "w") as f:
        f.write(
            "# Geant4 thin-cell TID + displacement-damage reference: detector ball of radius r\n"
            "# (mean chord 4r/3) behind an Al shell, isotropic AP9 proton / AE9 electron field\n"
            "# (spectra/ap9_proton.txt, spectra/ae9_electron.txt), GEOMETRY=shell.\n"
            "# DDD = track length x NIEL (data/niel/<material>_{proton,electron}.csv) / volume.\n"
            f"# physics list {a.physlist}; {a.chunks} chunks x {a.events_per_chunk} events"
            " (seeds 1..); se = chunk-to-chunk standard error\n"
            f"# Geant4 install: {os.environ.get('G4INSTALL', 'unknown')}\n"
            f"# command: python3 scripts/run_thin_cell_ddd.py {' '.join(sys.argv[1:])}\n"
            "particle,det_material,det_radius_um,shell_um,tid_rad_day,tid_se,"
            "ddd_mev_g_day,ddd_se,ddd_proton_mev_g_day,ddd_electron_mev_g_day\n"
        )
        for i, (p, m, r, t) in enumerate(cases):
            rows = out[i * a.chunks : (i + 1) * a.chunks]
            tid, tid_se = mean_se([x[0] for x in rows])
            ddd, ddd_se = mean_se([x[1] + x[2] for x in rows])
            dp, _ = mean_se([x[1] for x in rows])
            de, _ = mean_se([x[2] for x in rows])
            f.write(
                f"{p},{m},{r:g},{t:g},{tid:.5e},{tid_se:.3e},{ddd:.5e},{ddd_se:.3e},"
                f"{dp:.5e},{de:.5e}\n"
            )
    print("wrote", path)


if __name__ == "__main__":
    main()
