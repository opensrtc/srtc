#!/usr/bin/env python3
"""Species-resolved detector flux: SRTC 3D forward vs Geant4 sphere_dose.

Both sides are put in ONE convention before anything is compared:

    phi_norm = (track length in the detector / detector volume) per source
               x pi R_s^2

i.e. detector track-length flux per unit incident isotropic fluence. An
unshielded field gives sum(phi_norm) = 1 for the primary species, so the
numbers are absolute, not ratios.

  * Geant4 `spectrum_<R>mm.csv`: `tracklen_mm_per_src`, detector radius R/10
    (min 0.1 mm), source radius R_s = R + gap (`run_sweep*.py` default 0.5 mm).
  * SRTC  `spectrum_<R>mm.csv` from `species_flux_at_detector`
    (tests/sphere_forward_electron_probe.rs): already phi_norm.

This is DETECTOR flux. It is not the surface current that
tests/comparisons/sphere_exit_spectrum/ (PHITS [T-Cross]) holds; never put the
two in one column (docs/ELECTRON_ADJOINT_CHMS_LOG.md).

  python3 scripts/species_flux_compare.py --g4 DIR --srtc DIR --depths 2,10,30
"""
import argparse
import csv
import math
import os

BANDS = [1e-3, 1e-2, 1e-1, 1.0, 10.0, 100.0]


def tag(mm):
    return f"{mm:g}".replace(".", "p")


def overlap_fraction(lo, hi, a, b):
    """Fraction of log-bin [lo,hi] inside [a,b] (log-uniform within the bin)."""
    l, h = max(lo, a), min(hi, b)
    if h <= l:
        return 0.0
    return math.log(h / l) / math.log(hi / lo)


def load_g4(path, mm, gap_mm, det_div):
    det_mm = max(0.1, mm / det_div)
    vol_cm3 = 4.0 / 3.0 * math.pi * (det_mm / 10.0) ** 3
    area = math.pi * ((mm + gap_mm) / 10.0) ** 2
    rows = []
    for r in csv.DictReader(open(path)):
        tl_cm = float(r["tracklen_mm_per_src"]) / 10.0
        rows.append((r["species"], float(r["e_lo_MeV"]), float(r["e_hi_MeV"]),
                     tl_cm / vol_cm3 * area))
    return rows


def load_srtc(path):
    return [(r["species"], float(r["e_lo_MeV"]), float(r["e_hi_MeV"]), float(r["phi_norm"]))
            for r in csv.DictReader(open(path))]


def bands(rows, species):
    out = []
    for a, b in zip(BANDS[:-1], BANDS[1:]):
        out.append(sum(v * overlap_fraction(lo, hi, a, b)
                       for sp, lo, hi, v in rows if sp == species and hi > lo))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--g4", required=True)
    ap.add_argument("--srtc", required=True)
    ap.add_argument("--depths", required=True)
    ap.add_argument("--gap-mm", type=float, default=0.5)
    ap.add_argument("--det-divisor", type=float, default=10.0)
    a = ap.parse_args()
    hdr = "  ".join(f"{lo:g}-{hi:g}" for lo, hi in zip(BANDS[:-1], BANDS[1:]))
    for mm in [float(x) for x in a.depths.split(",")]:
        g4p = os.path.join(a.g4, f"spectrum_{tag(mm)}mm.csv")
        srp = os.path.join(a.srtc, f"spectrum_{tag(mm)}mm.csv")
        if not (os.path.exists(g4p) and os.path.exists(srp)):
            print(f"{mm:g} mm: missing {g4p if not os.path.exists(g4p) else srp}")
            continue
        g4 = load_g4(g4p, mm, a.gap_mm, a.det_divisor)
        sr = load_srtc(srp)
        print(f"\n== R = {mm:g} mm  (phi per unit incident fluence; bands MeV: {hdr})")
        for sp in ("gamma", "e-"):
            bg, bs = bands(g4, sp), bands(sr, sp)
            tg, ts = sum(bg), sum(bs)
            ratio = ts / tg if tg > 0 else float("nan")
            print(f"  {sp:5s} total  G4 {tg:.4e}  SRTC {ts:.4e}  SRTC/G4 {ratio:.3f}")
            print("        band   " + "  ".join(
                f"{(s / g if g > 0 else float('nan')):7.3f}" for g, s in zip(bg, bs))
                + "   (SRTC/G4)")
            print("        G4     " + "  ".join(f"{g:7.1e}" for g in bg))


if __name__ == "__main__":
    main()
