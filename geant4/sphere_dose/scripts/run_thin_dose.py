#!/usr/bin/env python3
"""Thin-shield ionising dose reference: Geant4 `sphere_dose`, GEOMETRY=shell.

Dose in a small silicon ball behind 1 um - 1 mm of aluminium, in an isotropic
field. Two kinds of source:

  * the trapped spectra the other references use (AP9 protons from 0.1 MeV, AE9
    electrons from 0.04 MeV), in rad/day;
  * single-energy lines at the energies that decide the dose under micrometres
    of shielding (electrons 10, 30, 100 keV; protons 0.3, 1, 3 MeV), in
    rad per unit fluence [rad cm2]. A line is a two-row spectrum file
    (`spectra/mono_*.txt`); the dose is divided by the file's own integral, so
    nothing depends on the width written there.

The trapped spectra hold no plasma population (nothing under 40 keV for
electrons or 100 keV for protons); the lines test the transport there, and the
plasma sources below are the environment itself:

  * `plasma_e`, `plasma_p`: the worst-case geostationary bi-Maxwellian of
    ECSS-E-ST-10-04C Table 8-1 from 1 keV (`scripts/make_plasma_spectra.py`), in
    rad/day. It carries the dose under 1 - 100 um of aluminium. Written to its
    own file (`--out-name thin_al_plasma.csv`), the protons on a sub-micrometre
    ladder: their hot population is 28 keV, and 5 um of aluminium stops 450 keV.

Geometry, per row: a Si ball of radius max(r_min, shell/10) with `shell` of Al
outside it (the `shell_ap9/`, `shell_ae9/` convention, which this curve meets
at 1 mm). r_min is 7.5 um for protons and 25 um for electrons, as in
`run_thin_cell_ddd.py` (the reason for the electron floor is recorded there).

Each row runs `--chunks` independent seeds; `se` is chunk to chunk. Events per
row are chosen so about `--hits` primaries cross the ball, within
[`--min-events`, `--max-events`].

Usage:
  source "$G4_INSTALL"/bin/geant4.sh
  python3 scripts/run_thin_dose.py --out-dir reference/thin_al_dose --jobs 48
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

# name -> (Geant4 particle, column value, spectrum file, is a single-energy line)
SOURCES = {
    "ap9": ("proton", "proton", "spectra/ap9_proton.txt", False),
    "ae9": ("e-", "electron", "spectra/ae9_electron.txt", False),
    "e_10kev": ("e-", "electron", "spectra/mono_e0p01.txt", True),
    "e_30kev": ("e-", "electron", "spectra/mono_e0p03.txt", True),
    "e_100kev": ("e-", "electron", "spectra/mono_e0p1.txt", True),
    "p_300kev": ("proton", "proton", "spectra/mono_p0p3.txt", True),
    "p_1mev": ("proton", "proton", "spectra/mono_p1.txt", True),
    "p_3mev": ("proton", "proton", "spectra/mono_p3.txt", True),
    # Worst-case GEO bi-Maxwellian plasma (ECSS-E-ST-10-04C Table 8-1), from
    # 1 keV: scripts/make_plasma_spectra.py.
    "plasma_e": ("e-", "electron", "spectra/plasma_geo_electron.txt", False),
    "plasma_p": ("proton", "proton", "spectra/plasma_geo_proton.txt", False),
}
R_MIN_UM = {"proton": 7.5, "electron": 25.0}


def ball_radius_um(particle, shell_um):
    return max(R_MIN_UM[particle], shell_um / 10.0)


def source_gap_um(r_um):
    # Source sphere close to the shell: every primary crosses it, so the
    # fraction that reaches the ball's cross-section is (r / R_s)^2.
    return max(0.2 * r_um, 2.0)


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
    # Dose per unit incident fluence [rad cm2]: an isotropic fluence Phi is
    # N / (pi R_s^2) primaries from the cosine-law source sphere.
    per_fluence = (
        res["edep_MeV"] / res["si_mass_g"] * math.pi * res["r_source_cm"] ** 2 / res["n"]
        * MEV_PER_G_TO_RAD
    )
    return per_fluence, phi


def mean_se(xs):
    m = sum(xs) / len(xs)
    if len(xs) < 2:
        return m, 0.0
    return m, math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - 1) / len(xs))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--app", default=os.path.join(HERE, "..", "build", "sphere_dose"))
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--out-name", default="thin_al_dose.csv")
    ap.add_argument("--sources", default=",".join(SOURCES))
    ap.add_argument("--shell-um", default="1,2,5,10,20,50,100,200,500,1000")
    ap.add_argument("--hits", type=float, default=2.0e5)
    ap.add_argument("--min-events", type=int, default=4_000_000)
    ap.add_argument("--max-events", type=int, default=64_000_000)
    ap.add_argument("--chunks", type=int, default=16)
    ap.add_argument("--jobs", type=int, default=24)
    ap.add_argument("--physlist", default="FTFP_BERT_EMZ")
    ap.add_argument("--prod-cut-um", type=float, default=0.0,
                    help="secondary production cut [um]; 0 = Geant4 default (700 um)")
    a = ap.parse_args()

    cases = []
    for s in a.sources.split(","):
        g4p, particle, spec, mono = SOURCES[s]
        for t in a.shell_um.split(","):
            t_um = float(t)
            r_um = ball_radius_um(particle, t_um)
            r_src = r_um + t_um + source_gap_um(r_um)
            want = a.hits * (r_src / r_um) ** 2
            n = int(min(max(want, a.min_events), a.max_events))
            cases.append((s, g4p, particle, spec, mono, t_um, r_um, n // a.chunks))

    def one(case, chunk):
        s, g4p, particle, spec, mono, t_um, r_um, n_chunk = case
        env = {
            "GEOMETRY": "shell",
            "SPHERE_RADIUS_MM": t_um * 1e-3,
            "DET_RADIUS_MM": r_um * 1e-3,
            "SOURCE_GAP_MM": source_gap_um(r_um) * 1e-3,
            "DET_MATERIAL": "G4_Si",
            "SHIELD_MATERIAL": "G4_Al",
            "PARTICLE": g4p,
            "SPECTRUM_FILE": os.path.join(HERE, "..", spec),
            "N_EVENTS": n_chunk,
            "PHYSLIST": a.physlist,
            "SEED": 1 + chunk,
            "G4FORCENUMBEROFTHREADS": 1,
        }
        if a.prod_cut_um > 0:
            env["PROD_CUT_UM"] = a.prod_cut_um
        return run_chunk(a.app, env)

    jobs = [(c, k) for c in cases for k in range(a.chunks)]
    with ThreadPoolExecutor(a.jobs) as pool:
        out = list(pool.map(lambda j: one(*j), jobs))

    os.makedirs(a.out_dir, exist_ok=True)
    path = os.path.join(a.out_dir, a.out_name)
    cut = f"{a.prod_cut_um:g} um" if a.prod_cut_um > 0 else "Geant4 default (700 um)"
    with open(path, "w") as f:
        f.write(
            "# Geant4 thin-shield ionising dose reference: Si ball of radius\n"
            "# max(r_min, shell/10) behind an Al shell, isotropic field, GEOMETRY=shell.\n"
            "# r_min: 7.5 um (protons), 25 um (electrons).\n"
            "# unit rad_per_day: a spectrum as tabulated (spectra/ap9_proton.txt,\n"
            "#   spectra/ae9_electron.txt, spectra/plasma_geo_*.txt). unit rad_cm2: a\n"
            "#   single-energy line, dose per unit isotropic fluence (spectra/mono_*.txt).\n"
            f"# physics list {a.physlist}; production cut {cut}; {a.chunks} chunks (seeds 1..);\n"
            "# se = chunk-to-chunk standard error; nonzero_chunks = chunks with any deposit\n"
            f"# Geant4 install: {os.environ.get('G4INSTALL', 'unknown')}\n"
            f"# command: python3 scripts/run_thin_dose.py {' '.join(sys.argv[1:])}\n"
            "source,particle,shell_um,det_radius_um,n_events,dose,se,unit,nonzero_chunks\n"
        )
        for i, case in enumerate(cases):
            s, _g4p, particle, _spec, mono, t_um, r_um, n_chunk = case
            rows = out[i * a.chunks:(i + 1) * a.chunks]
            scale = 1.0 if mono else rows[0][1]
            m, se = mean_se([d * scale for d, _phi in rows])
            nz = sum(1 for d, _phi in rows if d > 0)
            unit = "rad_cm2" if mono else "rad_per_day"
            f.write(f"{s},{particle},{t_um:g},{r_um:g},{n_chunk * a.chunks},"
                    f"{m:.5e},{se:.3e},{unit},{nz}\n")
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
