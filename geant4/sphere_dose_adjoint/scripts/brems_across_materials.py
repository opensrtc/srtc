#!/usr/bin/env python3
"""Geant4 ADJOINT reference for the brems-channel-vs-Z question, across materials.

SRTC measured the bremsstrahlung share of an adjoint electron dose climbing with Z
(`brems_channel_across_materials` in `src/validation/response_fold.rs`: 2.1% in Al,
10.4% in Fe, 17.8% in Cu at 1.35 g/cm^2). Nothing could be held against it, because
the Geant4 adjoint app hardcoded aluminium. It no longer does (SHIELD_MATERIAL), so
this produces the missing reference column: the Geant4 adjoint's TOTAL absorbed dose
in the Si detector, same AE9 electron environment, same areal depths.

Geant4's total includes every channel at once -- it does not decompose into
"primary ionisation" and "bremsstrahlung" the way SRTC's per-species passes do. So
the comparison is against SRTC's SUM (e->e + g->e), and the question it answers is
"does SRTC's total land on Geant4's once the brems channel is included, and does it
stay there as Z rises", not "is SRTC's brems share the same number".

Depths are matched in AREAL DENSITY, so every material gets the same amount of
shielding rather than the same geometry -- the same convention the SRTC test uses.

Certify first: the Geant4 adjoint method reproduces its own forward to 0.4-1.9% in
all four materials at these depths (compare_g4_forward_vs_adjoint.py
--shield-material ... --shields-g-cm2 0.54,1.35), which is what makes it usable as a
reference off aluminium.

  source ~/geant4/geant4-v11.4.0-install/bin/geant4.sh
  export SRTC_G4_BIN=$PWD/geant4/sphere_dose_adjoint/build/exampleRMC01
  python3 geant4/sphere_dose_adjoint/scripts/brems_across_materials.py \
      --histories 500000 --areal-g-cm2 0.54,1.35
"""
import argparse
import math
import os
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_srtc_vs_geant4_adjoint import (  # noqa: E402
    REPO, parse_irene_fluence, run_geant4,
)

# (NIST name, label, Z, density g/cm^3) -- the four the SRTC test walks. Densities
# are Geant4's NIST values, used only to turn an areal density into a radius; the
# app echoes the material it actually built.
MATERIALS = [
    ("G4_Al", "Al", 13, 2.699),
    ("G4_Fe", "Fe", 26, 7.874),
    ("G4_Cu", "Cu", 29, 8.96),
    ("G4_W", "W", 74, 19.3),
]

# SRTC's `brems_channel_across_materials` scores on a Si point detector of areal
# density rho_Si * 0.01 cm. Matching it is what makes the two absolute doses
# comparable rather than merely proportional.
SRTC_DET_AREAL_G_CM2 = 2.33 * 0.01


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--g4-bin", default=os.environ.get("SRTC_G4_BIN", ""))
    ap.add_argument("--export-dir", type=Path,
                    default=REPO / "test_spectrums/350x350x53_export")
    ap.add_argument("--areal-g-cm2", default="0.54,1.35")
    ap.add_argument("--histories", type=int, default=500_000)
    ap.add_argument("--det-areal-g-cm2", type=float, default=SRTC_DET_AREAL_G_CM2)
    ap.add_argument("--det-lateral-mm", type=float, default=0.1,
                    help="Si box half-width. SRTC scores on a POINT detector, so "
                         "smaller is the truer match; it also has to fit inside the "
                         "shield orb, which at areal-matched high-Z depths is small "
                         "(0.54 g/cm2 of W is a 0.280 mm radius)")
    ap.add_argument("--no-shield-adds-detector", action="store_true",
                    help="keep the orb radius at the nominal thickness. Default is to "
                         "grow it by the detector's extent so the transported "
                         "thickness matches SRTC's point detector at the centre")
    ap.add_argument("--det-sphere-radius-mm", type=float, default=None,
                    help="use a Si SPHERE volume detector of this radius instead of "
                         "the thin box; matching SRTC areal is rho_Si*4r/3")
    ap.add_argument("--materials", default="",
                    help="comma-separated NIST names; default is Al,Fe,Cu,W")
    ap.add_argument("--output", type=Path,
                    default=REPO / "tests/comparisons/g4_adjoint_materials.csv")
    args = ap.parse_args()

    if not args.g4_bin or not Path(args.g4_bin).exists():
        raise SystemExit("set SRTC_G4_BIN (and source geant4.sh)")

    mats = MATERIALS
    if args.materials:
        want = {m.strip() for m in args.materials.split(",")}
        mats = [m for m in MATERIALS if m[0] in want]
        if not mats:
            raise SystemExit(f"no known material in {args.materials!r}")

    fl = next(args.export_dir.glob("*.AE9.output_mean_fluenceIntv.txt"))
    pts = parse_irene_fluence(fl)
    areals = [float(x) for x in args.areal_g_cm2.split(",")]

    print(f"# Geant4 adjoint, AE9 electrons ({fl.name}), Si detector "
          f"{args.det_areal_g_cm2:.4f} g/cm2, {args.histories} histories/point")
    print(f"{'mat':>4} {'Z':>3} {'g/cm2':>7} {'mm':>7} {'g4_rad':>12} {'unc%':>7}")
    rows = []
    with tempfile.TemporaryDirectory() as td:
        wd = Path(td)
        for g_cm2 in areals:
            for nist, label, z, rho in mats:
                mm = 10.0 * g_cm2 / rho
                dose, unc = run_geant4(str(args.g4_bin), "electron", mm, pts,
                                       args.histories, wd,
                                       det_areal_g_cm2=args.det_areal_g_cm2,
                                       det_lateral_mm=args.det_lateral_mm,
                                       material=nist,
                                       det_sphere_radius_mm=args.det_sphere_radius_mm,
                                       shield_adds_detector=not args.no_shield_adds_detector)
                pct = 100.0 * unc / dose if dose else math.nan
                print(f"{label:>4} {z:3d} {g_cm2:7.2f} {mm:7.3f} {dose:12.4e} "
                      f"{pct:7.2f}", flush=True)
                rows.append((label, z, g_cm2, mm, dose, unc))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w") as f:
        f.write("# Geant4 adjoint AE9 electron dose in Si vs shield material\n")
        f.write(f"# histories={args.histories} det_areal_g_cm2={args.det_areal_g_cm2}\n")
        f.write("material,z,areal_g_cm2,thickness_mm,g4_rad,g4_unc\n")
        for r in rows:
            f.write("{},{},{},{:.6f},{:.6e},{:.6e}\n".format(*r))
    print(f"\nwrote {args.output}")


if __name__ == "__main__":
    main()
