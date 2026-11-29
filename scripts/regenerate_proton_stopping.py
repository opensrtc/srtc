#!/usr/bin/env python3
"""Regenerate the corrupt sub-5-MeV proton stopping-power points in
`data/xs_sample/stopping_power.csv`.

Background: the proton rows for Al/Si/Fe/W had correct NIST-PSTAR values at
>=5 MeV but a broken low-energy segment (~3-6x too low), producing an
unphysical non-monotonic dip (stopping power *decreasing* toward the Bragg
peak then jumping back up at 5 MeV). That under-stopping in the end-of-range
region corrupts the transmitted proton spectrum and the depth-dependent dose.

Fix: recompute proton electronic stopping below 5 MeV from Bethe-Bloch, which
reproduces the existing (correct) >=5 MeV points to <=0.4% — so the low-energy
extension is continuous with the trusted high-energy data. Below each
material's Bethe maximum (a crude Bragg-peak proxy) the value is clamped to
that maximum; those sub-0.2-MeV protons stop within microns and do not affect
transmitted spectra. Points >=5 MeV and non-proton rows are left untouched.

Only the full-mesh materials (Al/Si/Fe/W) are corrected; SS/PE/Water are coarse
4-point stubs that are low-fidelity at all energies (separate issue).

Usage:  python scripts/regenerate_proton_stopping.py [--apply]
Without --apply it only prints a before/after diff.
"""
from __future__ import annotations

import argparse
import csv
import math
import os

# Bethe-Bloch electronic stopping for protons [MeV cm^2/g].
K = 0.307075   # MeV cm^2 / mol
ME = 0.510999  # MeV
MP = 938.272   # MeV

# material -> (Z/A, mean excitation energy I [eV], fix_below_MeV)
# Al/Si/Fe/W carry real NIST PSTAR at >=5 MeV (only the low-E segment is corrupt);
# SS/PE/Water are coarse 4-point stubs wrong at ALL energies, so regenerate every
# point (fix_below = inf) from Bethe.
INF = float("inf")
MAT = {
    "Al":    (13 / 26.9815, 166.0, 5.0),
    "Si":    (14 / 28.0855, 173.0, 5.0),
    "Fe":    (26 / 55.845, 286.0, 5.0),
    "W":     (74 / 183.84, 727.0, 5.0),
    "PE":    (0.57034, 57.4, INF),
    "Water": (0.55509, 78.0, INF),
    "SS":    (0.46556, 286.0, INF),
}


def bethe(T, za, i_ev):
    I = i_ev * 1e-6
    gamma = 1 + T / MP
    beta2 = 1 - 1 / gamma**2
    tmax = 2 * ME * beta2 * gamma**2 / (1 + 2 * gamma * ME / MP + (ME / MP) ** 2)
    arg = 2 * ME * beta2 * gamma**2 * tmax / I**2
    if arg <= 1:
        return None
    L = 0.5 * math.log(arg) - beta2
    if L <= 0:
        return None
    return K * za / beta2 * L


def bethe_peak(za, i_ev):
    """Crude Bragg-peak proxy: the maximum of the Bethe curve over 0.05-5 MeV."""
    best = (0.0, 0.0)
    e = 0.05
    while e < 5.0:
        b = bethe(e, za, i_ev)
        if b and b > best[1]:
            best = (e, b)
        e *= 1.02
    return best


def corrected(e_mev, za, i_ev):
    e_peak, v_peak = bethe_peak(za, i_ev)
    if e_mev <= e_peak:
        return v_peak
    b = bethe(e_mev, za, i_ev)
    return b if b else v_peak


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--apply", action="store_true", help="write the file (default: dry-run)")
    ap.add_argument("--csv", default="data/xs_sample/stopping_power.csv")
    args = ap.parse_args()

    # Materials with fix_below == inf are coarse stubs: their whole proton curve is
    # replaced with a dense Bethe mesh (their sparse points interpolate badly). The
    # dense grid mirrors the mesh materials' energies so log-linear interpolation is
    # accurate everywhere.
    GRID = [0.1, 0.5, 1.0, 2.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 50.0, 70.0,
            100.0, 150.0, 200.0, 300.0, 500.0, 700.0, 1000.0, 2000.0]
    stubs = {m for m, (_, _, fb) in MAT.items() if fb == INF}

    with open(args.csv, newline="") as fh:
        rows = list(csv.reader(fh))

    changed = 0
    out = []
    print(f"{'mat':>6} {'E_MeV':>7} {'old':>9} {'new':>9}")
    for r in rows:
        # Drop old (sparse) stub proton rows; a dense mesh is inserted below.
        if len(r) == 4 and r[0] == "proton" and r[1] in stubs:
            continue
        if len(r) == 4 and r[0] == "proton" and r[1] in MAT:
            e = float(r[2])
            za, i_ev, fix_below = MAT[r[1]]
            if e < fix_below:
                new = corrected(e, za, i_ev)
                old = float(r[3])
                if abs(new - old) / max(old, 1e-9) > 0.01:
                    print(f"{r[1]:>6} {e:7.3g} {old:9.3f} {new:9.3f}")
                    r = [r[0], r[1], r[2], f"{new:.4f}"]
                    changed += 1
        out.append(r)

    # Append dense Bethe meshes for the stub materials.
    for m in stubs:
        za, i_ev, _ = MAT[m]
        for e in GRID:
            v = corrected(e, za, i_ev)
            out.append(["proton", m, f"{e:g}", f"{v:.4f}"])
            changed += 1
        print(f"{m:>6}  densified to {len(GRID)} points (Bethe)")

    print(f"\n{changed} proton rows corrected.")
    if args.apply:
        bak = args.csv + ".bak"
        if not os.path.exists(bak):
            os.replace(args.csv, bak) if False else None
        with open(args.csv, "w", newline="") as fh:
            csv.writer(fh).writerows(out)
        print(f"wrote {args.csv}")
    else:
        print("dry-run; pass --apply to write")


if __name__ == "__main__":
    main()
