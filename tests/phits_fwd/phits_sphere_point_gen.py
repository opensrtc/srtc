#!/usr/bin/env python3
"""Solid sphere with isotropic point source at center; exit spectrum at outer surface.

Generates PHITS decks for SRTC sphere-exit benchmarks:
  - rustino void sphere (mat=0): normalization / 4π escape check
  - Al (or other) solid sphere: physics exit spectrum by particle type

Usage:
  python3 phits_sphere_point_gen.py --rustino-void --energy-mev 100 --particle proton \\
      --radius-cm 1.0 --out scoring/sphere_point_void_proton.inp
  python3 phits_sphere_point_gen.py --energy-mev 5 --particle electron --radius-cm 1.0 \\
      --material Al --out dose/sphere_point_al_electron_5mev.inp
"""

from __future__ import annotations

import argparse
import math
import sys

RHO = {"Al": 2.70, "Si": 2.33, "Fe": 7.874, "W": 19.30}


def cross_tally(part: str, emin: float, emax: float, ne: int, fname: str) -> list[str]:
    return [
        "[ T - Cross ]",
        f"    title = Outward current at sphere surface ({part})",
        "     mesh =  reg",
        "      reg =  1",
        "      non     r-in   r-out    area",
        "        1      10     20     4*pi*c10**2",
        "   output = flux",
        "   e-type =    3",
        f"     emin = {emin:.6e}",
        f"     emax = {emax:.6e}",
        f"       ne = {ne}",
        "     unit =    1",
        "     axis =  eng",
        f"     part = {part}",
        f"     file = {fname}",
        "   epsout =    1",
        "",
    ]


def build_deck(
    *,
    particle: str,
    energy_mev: float,
    radius_cm: float,
    rustino_void: bool,
    material: str = "Al",
    maxcas: int = 20_000,
    negs: int | None = None,
    eng_bins: int = 40,
) -> str:
    proj = particle.lower()
    if proj not in ("electron", "photon", "proton", "neutron"):
        raise ValueError(f"unsupported particle {particle!r}")
    if negs is None:
        negs = 2 if proj in ("electron", "photon") else 1
    # T-Cross energy range: enough headroom for brems tails without huge void decks.
    if proj == "electron":
        emax = max(energy_mev * 4.0, 20.0)
    elif proj == "neutron":
        emax = max(energy_mev * 2.0, 20.0)
    else:
        emax = max(energy_mev * 2.0, 20.0)
    emin = 1e-3
    rho = 0.0 if rustino_void else RHO.get(material, 2.70)
    r_kill = radius_cm + 50.0
    mat_line = "m1  H  1.0e-12" if rustino_void else f"m1  {material}  1.0"
    cell_mat = "0" if rustino_void else f"1  -{rho:.2f}"
    title = (
        f"Rustino void sphere R={radius_cm} cm; isotropic point {energy_mev} MeV {proj}"
        if rustino_void
        else f"Solid {material} sphere R={radius_cm} cm; isotropic point {energy_mev} MeV {proj}"
    )
    lines = [
        "[ T i t l e ]",
        title,
        "",
        "[ P a r a m e t e r s ]",
        " icntl    =           0",
        f" maxcas   =       {maxcas}",
        " maxbch   =          10",
        " file(6)  = phits.out",
        f" negs     =          {negs}",
        f" dmax(1)  =  {emax:.1f}",
        " emin(12) =  1.00000000E-03",
        " emin(13) =  1.00000000E-03",
        " emin(14) =  1.00000000E-03",
        "",
        f"set: c10[{radius_cm:.8f}]",
        f"set: c11[{r_kill:.8f}]",
        "",
        "[ S o u r c e ]",
        "  totfact =   1.0000",
        "   s-type =   1",
        f"     proj =  {proj}",
        f"       e0 =  {energy_mev:g}",
        "       x0 =   0.0000",
        "       y0 =   0.0000",
        "       z0 =   0.0000",
        "      dir =  iso",
        "",
        "[ M a t e r i a l ]",
        mat_line,
        "",
        "[ S u r f a c e ]",
        "   1   so   c10",
        "  99   so   c11",
        "",
        "[ C e l l ]",
        f"  10  {cell_mat}  -1",
        "  20   0   1  -99",
        " 100  -1   99",
        "",
    ]
    if proj in ("electron", "photon") or negs >= 2:
        lines.extend(cross_tally("electron", emin, emax, eng_bins, "cross_exit_electron.out"))
        lines.extend(cross_tally("photon", emin, emax, eng_bins, "cross_exit_photon.out"))
    if proj == "proton" or rustino_void:
        lines.extend(cross_tally("proton", emin, emax, eng_bins, "cross_exit_proton.out"))
    if proj == "neutron":
        lines.extend(cross_tally("neutron", emin, emax, eng_bins, "cross_exit_neutron.out"))
    lines.append("[ E n d ]")
    return "\n".join(lines) + "\n"


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--energy-mev", type=float, required=True)
    p.add_argument("--particle", default="electron")
    p.add_argument("--radius-cm", type=float, default=1.0)
    p.add_argument("--material", default="Al")
    p.add_argument("--rustino-void", action="store_true")
    p.add_argument("--maxcas", type=int, default=20_000)
    p.add_argument("--eng-bins", type=int, default=40)
    p.add_argument("--out", required=True)
    args = p.parse_args()
    deck = build_deck(
        particle=args.particle,
        energy_mev=args.energy_mev,
        radius_cm=args.radius_cm,
        rustino_void=args.rustino_void,
        material=args.material,
        maxcas=args.maxcas,
        eng_bins=args.eng_bins,
    )
    with open(args.out, "w", encoding="utf-8") as f:
        f.write(deck)
    area = 4.0 * math.pi * args.radius_cm ** 2
    print(f"wrote {args.out} (4πR²={area:.4f} cm²)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
