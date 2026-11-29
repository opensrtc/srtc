#!/usr/bin/env python3
"""Sweep the Geant4 sphere_dose reference over Al shield radii and compute dose.

For each radius the app is run with the isotropic boundary source; the reported
edep in the central Si detector is converted to absolute rad/day using the
cosine-sphere fluence normalization:

    Phi(interior) = N / (pi * R_source^2)                 [1/cm^2]  (launched)
    dose_rad_day  = (edep_MeV / mass_g)
                    * (Phi_total * pi * R_source^2 / N)    [MeV/g/day]
                    * 1.602176634e-8                       [rad per MeV/g]

where Phi_total = integral of the incident differential fluence [1/cm^2/day].

Detector radius scales with the shield (R/DET_DIVISOR, min 0.1 mm) so the tiny
central detector keeps usable statistics for penetrating particles. The dose at
the centre has a small gradient, so this averaging does not bias the result
(validated against Shield2Dose at 1 mm).

Usage:
  run_sweep.py --particle proton --spectrum spectra/ap9_proton.txt \
      --out out/ap9_geant4.csv [--events 1000000] [--thicknesses 0.5,1,2,...] \
      [--shield2dose-dose <IRENE dose file>]
"""
import argparse
import os
import re
import subprocess
import sys

MEV_PER_G_TO_RAD = 1.602176634e-8
PI = 3.141592653589793

DEFAULT_THICK = [0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.5, 2, 3, 4, 8, 10, 15, 20, 30, 40, 50]


def run_app(app, env):
    e = dict(os.environ)
    e.update({k: str(v) for k, v in env.items()})
    out = subprocess.run([app], env=e, capture_output=True, text=True).stdout
    phi = None
    res = {}
    for line in out.splitlines():
        if line.startswith("SPECTRUM"):
            phi = float(re.search(r"phi_total_per_cm2=([0-9.eE+\-]+)", line).group(1))
        elif line.startswith("RESULT"):
            for k, v in re.findall(r"(\w+)=([0-9.eE+\-]+)", line):
                res[k] = float(v)
    return phi, res


def dose_rad_day(phi_total, res):
    n = res["n"]
    if n <= 0 or res["si_mass_g"] <= 0:
        return 0.0
    rs = res["r_source_cm"]
    fluence_scale = phi_total * PI * rs * rs / n
    return (res["edep_MeV"] / res["si_mass_g"]) * fluence_scale * MEV_PER_G_TO_RAD


def parse_irene_dose(path):
    """Return {shield_mm: dose} from an IRENE doseaccum export (mm header + last row)."""
    txt = open(path).read()
    m = re.search(r"Shielding depths \(mm\):\s*([0-9.eE+\-\s]+)", txt)
    if not m:
        m = re.search(r"depths \(mm\):\s*([0-9.eE+\-\s]+)", txt, re.I)
    depths = [float(x) for x in m.group(1).split()] if m else []
    rows = [l for l in txt.splitlines() if l and not l.startswith("#")]
    vals = [float(x) for x in rows[-1].split(",")]
    doses = vals[4:4 + len(depths)]
    return dict(zip(depths, doses))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--app", default="build/sphere_dose")
    ap.add_argument("--particle", default="proton")
    ap.add_argument("--material", default="G4_Al",
                    help="NIST shield material (G4_Al, G4_Fe, G4_W)")
    ap.add_argument("--spectrum", required=True)
    ap.add_argument("--events", type=int, default=1_000_000)
    ap.add_argument("--events-depth-cap", type=float, default=1.0,
                    help="scale events by min(cap, max(1, r/2)) — >1 gives deep shields "
                         "more histories (penetrating/brem fluence is rare deep)")
    ap.add_argument("--physlist", default="FTFP_BERT_EMZ")
    ap.add_argument("--det-divisor", type=float, default=10.0)
    ap.add_argument("--source-gap-mm", type=float, default=0.5)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--thicknesses", default=None, help="comma list mm; default built-in")
    ap.add_argument("--shield2dose-dose", default=None, help="IRENE dose file for reference column")
    ap.add_argument("--out", required=True)
    ap.add_argument("--spectrum-out-dir", default=None,
                    help="if set, save the per-depth degraded flux spectrum "
                         "(track-length per source, per species) to DIR/spectrum_<mm>mm.csv "
                         "for future spectral comparisons")
    a = ap.parse_args()

    thick = ([float(x) for x in a.thicknesses.split(",")] if a.thicknesses else DEFAULT_THICK)
    ref = parse_irene_dose(a.shield2dose_dose) if a.shield2dose_dose else {}

    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with open(a.out, "w") as f:
        f.write("particle,shield_mm,geant4_rad_day,edep_MeV,n_events,det_mm,"
                "shield2dose_rad_day,ratio_g4_over_s2d\n")
        for r in thick:
            det = max(0.1, r / a.det_divisor)
            ev = int(a.events * min(a.events_depth_cap, max(1.0, r / 2.0)))
            env = {
                "SPHERE_RADIUS_MM": r, "DET_RADIUS_MM": det,
                "SOURCE_GAP_MM": a.source_gap_mm, "PARTICLE": a.particle,
                "SPECTRUM_FILE": a.spectrum, "N_EVENTS": ev,
                "PHYSLIST": a.physlist, "SEED": a.seed,
                "SHIELD_MATERIAL": a.material,
            }
            if a.spectrum_out_dir:
                os.makedirs(a.spectrum_out_dir, exist_ok=True)
                rtag = f"{r:g}".replace(".", "p")
                env["SPECTRUM_OUT"] = os.path.join(
                    a.spectrum_out_dir, f"spectrum_{rtag}mm.csv")
            phi, res = run_app(a.app, env)
            if not res:
                print(f"  {r} mm: app produced no RESULT", file=sys.stderr)
                continue
            d = dose_rad_day(phi, res)
            s2d = ref.get(r, float("nan"))
            ratio = (d / s2d) if s2d and s2d == s2d else float("nan")
            f.write(f"{a.particle},{r},{d:.6e},{res['edep_MeV']:.6e},"
                    f"{int(res['n'])},{det:.4g},{s2d:.6e},{ratio:.4f}\n")
            print(f"  {r:6.1f} mm  geant4={d:.4g}  s2d={s2d:.4g}  ratio={ratio:.3f}")
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
