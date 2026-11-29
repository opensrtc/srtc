#!/usr/bin/env python3
"""Sweep the Geant4 sphere_dose app in GEOMETRY=box (slab) mode over Al thicknesses.

Slab layout matches the SRTC slab and the PHITS slab decks: normal-incidence
pencil at the Al front face (z = 0), Al [0, T], thin Si detector [T, T + d].
Pencil-beam quantities are naturally *per source particle*, so no fluence
normalization is applied:

    edep_mev_per_src      = edep_MeV / N
    dose_mev_per_g_per_src = edep_MeV / si_mass_g / N

Per-depth all-species spectra (track-length per source in the Si detector) are
written via SPECTRUM_OUT to <spectrum-out-dir>/spectrum_<mm>mm.csv — the same
schema as the sphere references (species,e_lo_MeV,e_hi_MeV,e_mid_MeV,
tracklen_mm_per_src).

Usage:
  run_slab_sweep.py --particle proton --spectrum spectra/mono_p100.txt \
      --thicknesses 1,5,10,20,30 --events 200000 \
      --out reference/slab_p100/dose_depth.csv \
      --spectrum-out-dir reference/slab_p100
"""
import argparse
import os
import re
import subprocess
import sys


def run_app(app, env):
    e = dict(os.environ)
    e.update({k: str(v) for k, v in env.items()})
    out = subprocess.run([app], env=e, capture_output=True, text=True).stdout
    res = {}
    for line in out.splitlines():
        if line.startswith("RESULT"):
            for k, v in re.findall(r"(\w+)=([0-9.eE+\-]+)", line):
                res[k] = float(v)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--app", default="build/sphere_dose")
    ap.add_argument("--particle", default="proton")
    ap.add_argument("--spectrum", required=True, help="mono spectrum file (two-line)")
    ap.add_argument("--events", type=int, default=200_000)
    ap.add_argument("--physlist", default="FTFP_BERT_EMZ")
    ap.add_argument("--det-thick-mm", type=float, default=0.2)
    ap.add_argument("--slab-lateral-mm", type=float, default=200.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--thicknesses", required=True, help="comma list of Al thicknesses [mm]")
    ap.add_argument("--out", required=True)
    ap.add_argument("--spectrum-out-dir", default=None)
    a = ap.parse_args()

    thick = [float(x) for x in a.thicknesses.split(",")]
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with open(a.out, "w") as f:
        f.write("particle,shield_mm,edep_mev_per_src,dose_mev_per_g_per_src,"
                "n_events,det_thick_mm,si_mass_g,physlist\n")
        for t in thick:
            env = {
                "GEOMETRY": "box", "SHIELD_THICK_MM": t,
                "DET_THICK_MM": a.det_thick_mm, "SLAB_LATERAL_MM": a.slab_lateral_mm,
                "PARTICLE": a.particle, "SPECTRUM_FILE": a.spectrum,
                "N_EVENTS": a.events, "PHYSLIST": a.physlist, "SEED": a.seed,
            }
            if a.spectrum_out_dir:
                os.makedirs(a.spectrum_out_dir, exist_ok=True)
                ttag = f"{t:g}".replace(".", "p")
                env["SPECTRUM_OUT"] = os.path.join(
                    a.spectrum_out_dir, f"spectrum_{ttag}mm.csv")
            res = run_app(a.app, env)
            if not res or res.get("n", 0) <= 0:
                print(f"  {t} mm: app produced no RESULT", file=sys.stderr)
                continue
            n = res["n"]
            edep_per_src = res["edep_MeV"] / n
            dose_per_src = (res["edep_MeV"] / res["si_mass_g"] / n
                            if res.get("si_mass_g", 0) > 0 else 0.0)
            f.write(f"{a.particle},{t:g},{edep_per_src:.6e},{dose_per_src:.6e},"
                    f"{int(n)},{a.det_thick_mm:g},{res.get('si_mass_g', 0):.6e},{a.physlist}\n")
            f.flush()
            print(f"  {t:6.1f} mm  edep/src={edep_per_src:.4e} MeV  "
                  f"dose/src={dose_per_src:.4e} MeV/g")
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
