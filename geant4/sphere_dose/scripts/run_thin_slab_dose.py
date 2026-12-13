#!/usr/bin/env python3
"""Thin-sheet ionising dose reference: Geant4 `sphere_dose`, GEOMETRY=box with
SOURCE_ANGULAR=cosine -- the FINITE-SLAB geometry.

A laterally infinite aluminium sheet with a thin silicon layer behind it and
vacuum behind that, in an isotropic field on the aluminium side only: the top of
a solar cell under its cover. Dose is the energy deposited in the silicon layer
per unit mass, for the spectrum as tabulated (rad/day).

This is the planar counterpart of `run_thin_dose.py` (a silicon ball inside an
aluminium shell, field from all sides). Same sources, same shield ladder, same
physics list and production cut. The field crosses the sheet along every slant
path from the thickness upward, so less gets through than behind the same
thickness of shell, and the dose carries the one-sided factor.

Normalisation: an isotropic field of fluence Phi drives a current Phi/4 through
a plane. A pencil at one point of an infinite slab scores over the whole
detector plane what uniform illumination scores per unit area, so

    dose = (edep / N) * (Phi / 4) / (rho_Si * d).

Usage:
  source "$G4_INSTALL"/bin/geant4.sh
  python3 scripts/run_thin_slab_dose.py --out-dir reference/thin_al_dose --jobs 48
"""
import argparse
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run_thin_dose import HERE, MEV_PER_G_TO_RAD, SOURCES, mean_se  # noqa: E402

LATERAL_MM = 200.0
# Shell ladder per source [um]. The plasma protons stop within micrometres.
LADDER = {
    "plasma_p": "0.1,0.2,0.5,1,2,5",
    None: "1,2,5,10,20,50,100,200,500,1000",
}


def run_chunk(app, env, det_um):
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
    # Areal mass of the detector layer [g/cm2], from the app's own mass.
    areal = res["si_mass_g"] / (LATERAL_MM / 10.0) ** 2
    if abs(areal / (2.33 * det_um * 1e-4) - 1.0) > 0.01:
        raise RuntimeError(f"detector areal mass {areal} g/cm2 is not {det_um} um of Si")
    return res["edep_MeV"] / res["n"] * 0.25 / areal * MEV_PER_G_TO_RAD * phi


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--app", default=os.path.join(HERE, "..", "build", "sphere_dose"))
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--out-name", default="thin_al_slab.csv")
    ap.add_argument("--sources", default="plasma_e,plasma_p,ae9,ap9")
    ap.add_argument("--det-um", type=float, default=10.0, help="silicon layer thickness")
    ap.add_argument("--events", type=int, default=4_000_000)
    ap.add_argument("--chunks", type=int, default=16)
    ap.add_argument("--jobs", type=int, default=24)
    ap.add_argument("--physlist", default="FTFP_BERT_EMZ")
    ap.add_argument("--prod-cut-um", type=float, default=1.0)
    a = ap.parse_args()

    cases = []
    for s in a.sources.split(","):
        g4p, particle, spec, mono = SOURCES[s]
        if mono:
            raise SystemExit(f"{s}: lines are not run in slab geometry")
        for t in LADDER.get(s, LADDER[None]).split(","):
            cases.append((s, g4p, particle, spec, float(t)))

    def one(case, chunk):
        _s, g4p, _particle, spec, t_um = case
        env = {
            "GEOMETRY": "box",
            "SOURCE_ANGULAR": "cosine",
            "SHIELD_THICK_MM": t_um * 1e-3,
            "DET_THICK_MM": a.det_um * 1e-3,
            "SLAB_LATERAL_MM": LATERAL_MM,
            "DET_MATERIAL": "G4_Si",
            "SHIELD_MATERIAL": "G4_Al",
            "PARTICLE": g4p,
            "SPECTRUM_FILE": os.path.join(HERE, "..", spec),
            "N_EVENTS": a.events // a.chunks,
            "PHYSLIST": a.physlist,
            "PROD_CUT_UM": a.prod_cut_um,
            "SEED": 1 + chunk,
            "G4FORCENUMBEROFTHREADS": 1,
        }
        return run_chunk(a.app, env, a.det_um)

    jobs = [(c, k) for c in cases for k in range(a.chunks)]
    with ThreadPoolExecutor(a.jobs) as pool:
        out = list(pool.map(lambda j: one(*j), jobs))

    os.makedirs(a.out_dir, exist_ok=True)
    path = os.path.join(a.out_dir, a.out_name)
    with open(path, "w") as f:
        f.write(
            "# Geant4 thin-sheet ionising dose reference, FINITE-SLAB geometry: an\n"
            f"# aluminium sheet, {a.det_um:g} um of silicon behind it, vacuum behind that;\n"
            "# laterally infinite; isotropic field on the aluminium side only\n"
            "# (GEOMETRY=box, SOURCE_ANGULAR=cosine). Dose in the silicon layer.\n"
            "# unit rad_per_day: the spectrum as tabulated, with Phi its 4-pi fluence\n"
            "#   (the one-sided field drives a current Phi/4 through the sheet).\n"
            f"# physics list {a.physlist}; production cut {a.prod_cut_um:g} um; "
            f"{a.chunks} chunks (seeds 1..);\n"
            "# se = chunk-to-chunk standard error; nonzero_chunks = chunks with any deposit\n"
            f"# command: python3 scripts/run_thin_slab_dose.py {' '.join(sys.argv[1:])}\n"
            "source,particle,shell_um,det_thick_um,n_events,dose,se,unit,nonzero_chunks\n"
        )
        for i, case in enumerate(cases):
            s, _g4p, particle, _spec, t_um = case
            rows = out[i * a.chunks:(i + 1) * a.chunks]
            m, se = mean_se(rows)
            nz = sum(1 for d in rows if d > 0)
            f.write(f"{s},{particle},{t_um:g},{a.det_um:g},{(a.events // a.chunks) * a.chunks},"
                    f"{m:.5e},{se:.3e},rad_per_day,{nz}\n")
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
