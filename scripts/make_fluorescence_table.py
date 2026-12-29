#!/usr/bin/env python3
"""Fluorescence X-rays per K / L vacancy -> srtc-data/src/multigroup/fluorescence_lines.csv

    scripts/make_fluorescence_table.py $G4LEDATA

Input: the EADL (Evaluated Atomic Data Library, LLNL) transition probabilities in
Geant4's G4EMLOW layout, fluor/fl-tr-pr-Z.dat (radiative) and auger/au-tr-pr-Z.dat
(non-radiative). For a vacancy in K, L1, L2 or L3 the whole cascade is followed: a
radiative transition emits a photon and moves the vacancy out, an Auger transition
leaves two. The output is the mean number of photons per initial vacancy in every
line above 1 keV (the photon mesh's floor) with at least 1e-4 photons.
"""
import sys
from collections import defaultdict
from pathlib import Path

SHELLS = {1: 534, 3: 535, 5: 536, 6: 537}  # EADL designator -> ENDF MT (K, L1, L2, L3)
FLOOR_MEV = 1.0e-3
MIN_YIELD = 1.0e-4


def blocks(path, columns):
    """{shell designator: [rows]} of one transition file."""
    out, shell = {}, None
    for line in path.read_text().splitlines():
        v = [float(x) for x in line.split()]
        if not v or v[0] < 0:
            shell = None if v and v[0] == -1 else shell
            continue
        if shell is None:
            shell = int(v[0])
            out[shell] = []
        else:
            assert len(v) == columns, (path, line)
            out[shell].append(v)
    return out


def main():
    root = Path(sys.argv[1])
    out = Path(__file__).resolve().parent.parent / "srtc-data/src/multigroup/fluorescence_lines.csv"
    rows = []
    for z in range(6, 99):
        fluor = blocks(root / f"fluor/fl-tr-pr-{z}.dat", 3)
        auger_file = root / f"auger/au-tr-pr-{z}.dat"
        auger = blocks(auger_file, 4) if auger_file.is_file() else {}
        for start, mt in SHELLS.items():
            if start not in fluor and start not in auger:
                continue
            holes = defaultdict(float, {start: 1.0})
            lines = defaultdict(float)
            # Transitions only move vacancies outwards (to a larger designator).
            for shell in range(1, 60):
                n = holes[shell]
                if n <= 0:
                    continue
                for to, p, e in fluor.get(shell, []):
                    lines[round(e * 1e6)] += n * p
                    holes[int(to)] += n * p
                for a, b, p, _ in auger.get(shell, []):
                    holes[int(a)] += n * p
                    holes[int(b)] += n * p
            for e_ev, y in sorted(lines.items()):
                if e_ev >= FLOOR_MEV * 1e6 and y >= MIN_YIELD:
                    rows.append(f"{z},{mt},{e_ev},{y:.5g}")
    out.write_text(
        "# Fluorescence photons per K/L vacancy, whole cascade: scripts/make_fluorescence_table.py\n"
        "# from EADL (LLNL) as distributed in Geant4's G4EMLOW 8.8. MT534 = K, 535-537 = L1-L3.\n"
        "z,shell_mt,line_ev,photons_per_vacancy\n" + "\n".join(rows) + "\n"
    )
    print(f"{out}: {len(rows)} lines")


if __name__ == "__main__":
    main()
