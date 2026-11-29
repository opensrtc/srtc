#!/usr/bin/env python3
"""STEP-sphere forward dose vs the committed Geant4 solid-sphere reference.

For each depth in a Geant4 reference `dose_depth.csv`, generate a STEP Al sphere
of that radius via `srtc-cad primitive` (OCCT), import it to a mesh, then run
`srtc compare-step-sphere-dose` to transport the 3D forward MC through the
imported mesh and compare center-Si dose to `geant4_rad_day`.

This is the dose-level analog of the geometry-level raytrace parity test
(crates/srtc-cad/tests/raytrace_csg_vs_step.rs): it checks that a STEP-imported
sphere reproduces the Geant4 dose-vs-depth curve (within the known SRTC-vs-Geant4
offset plus the <0.1% mesh-vs-CSG geometry difference).

Usage:
    python3 geant4/sphere_dose/scripts/compare_step_spheres.py --particle proton
    python3 geant4/sphere_dose/scripts/compare_step_spheres.py --particle electron
"""

import argparse
import csv
import subprocess
import sys
from pathlib import Path

# repo root = three levels up from this script (geant4/sphere_dose/scripts/).
ROOT = Path(__file__).resolve().parents[3]
SPHERE_DOSE = ROOT / "geant4" / "sphere_dose"

FIELD = {
    "proton": ("ap9_proton", "spectra/ap9_proton.txt"),
    "electron": ("ae9_electron", "spectra/ae9_electron.txt"),
}


def read_depths(reference: Path):
    """shield_mm values from a Geant4 dose_depth.csv, in file order."""
    depths = []
    with open(reference) as f:
        for row in csv.DictReader(f):
            depths.append(float(row["shield_mm"]))
    return depths


def fmt_mm(v: float) -> str:
    """Match Rust's `{}` f64 formatting: 1.0->'1', 0.5->'0.5', 20.0->'20'."""
    return f"{v:g}"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--particle", choices=["proton", "electron"], required=True)
    ap.add_argument("--srtc", default=str(ROOT / "target/release/srtc"))
    ap.add_argument("--srtc-cad", default=str(ROOT / "target/release/srtc-cad"))
    ap.add_argument("--histories", type=int, default=200_000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--geo-dir", default=str(SPHERE_DOSE / "out" / "step_spheres"))
    ap.add_argument("--data-dir", default=str(ROOT / "data/processed/jendl-5"))
    args = ap.parse_args()

    field_dir, spectrum_rel = FIELD[args.particle]
    reference = SPHERE_DOSE / "reference" / field_dir / "dose_depth.csv"
    spectrum = SPHERE_DOSE / spectrum_rel
    geo_dir = Path(args.geo_dir)
    out_csv = SPHERE_DOSE / "out" / f"{field_dir}_step_vs_geant4.csv"
    geo_dir.mkdir(parents=True, exist_ok=True)
    out_csv.parent.mkdir(parents=True, exist_ok=True)

    depths = read_depths(reference)
    print(f"# STEP spheres for {args.particle}: R(mm) = {depths}")

    # 1) Generate + import one STEP Al sphere per depth (radius R mm).
    for r in depths:
        out = geo_dir / f"sphere_{fmt_mm(r)}mm.geo"
        if (out / "geometry.h5").is_file():
            continue  # reuse
        cmd = [args.srtc_cad, "primitive", "--kind", "sphere",
               "--outer", repr(r), "--out", str(out)]
        print("  " + " ".join(cmd))
        subprocess.run(cmd, check=True)

    # 2) Run the SRTC forward-dose comparison over all depths.
    cmd = [
        args.srtc, "--seed", str(args.seed), "compare-step-sphere-dose",
        "--reference", str(reference),
        "--spectrum", str(spectrum),
        "--particle", args.particle,
        "--geo-dir", str(geo_dir),
        "--data-dir", args.data_dir,
        "--mg-data-dir", args.data_dir,
        "--mc3d-histories", str(args.histories),
        "--out", str(out_csv),
    ]
    print("# " + " ".join(cmd))
    subprocess.run(cmd, check=True)
    print(f"# wrote {out_csv}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
