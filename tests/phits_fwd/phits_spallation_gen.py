#!/usr/bin/env python3
"""Generate thick-target spallation PHITS decks: a mono-energetic proton pencil
beam into a thick Fe (or W) cylinder, tallying the secondary-neutron **yield**
(neutrons/proton) and the neutron leakage spectrum.

This is the reference for validating (and calibrating) the SRTC multigroup
proton→neutron source — Phase 2 (≤200 MeV) and especially the Phase 3 spallation
extension above the ~200 MeV JENDL evaluation cap, which the AP9 trapped-proton
benchmarks cannot exercise (only ~0.8% of AP9 protons exceed 200 MeV).

The SRTC counterpart is the multigroup p→n multiplicity `Σ_gn t_forward[p][n]`
per proton group (see docs/phits-spallation-benchmark.md).

Usage:
  python3 phits_spallation_gen.py --energy-mev 1000 --material Fe \
      --out decks/spallation/fe_1000mev.inp
  # then: source scripts/phits_env.sh && "$PHITS_SH" fe_1000mev.inp
"""
from __future__ import annotations
import argparse

# Target: thick enough to fully stop the beam + contain most of the cascade.
DENSITY = {"Fe": 7.874, "W": 19.30, "Al": 2.70}
ZAID = {"Fe": "26000", "W": "74000", "Al": "13000"}
# Proton CSDA range (g/cm²) rough upper bound at 1 GeV: Fe ~ 330, so use a
# generous target length; radius contains lateral neutron spread.
def target_len_cm(material: str, energy_mev: float) -> float:
    rho = DENSITY[material]
    # ~ range at energy (g/cm²) with a safety factor, floored for low E.
    range_gcm2 = max(20.0, 0.0022 * energy_mev ** 1.77)  # crude PSTAR-ish fit
    return max(5.0, 1.5 * range_gcm2 / rho)


def build_deck(*, material: str, energy_mev: float, maxcas: int, maxbch: int) -> str:
    rho = DENSITY[material]
    zaid = ZAID[material]
    length = target_len_cm(material, energy_mev)
    radius = max(10.0, 0.5 * length)  # contain lateral cascade
    emax = max(energy_mev * 1.1, 20.0)
    lines = [
        "[Title]",
        f"Thick-target spallation: {energy_mev:g} MeV proton on {material} "
        f"cyl (L={length:.1f} cm, R={radius:.1f} cm); phits_spallation_gen.py",
        "",
        "[Parameters]",
        " icntl    = 0",
        f" maxcas   = {maxcas}",
        f" maxbch   = {maxbch}",
        " negs     = 1",
        " emin(2)  = 1.0e-3   $ neutron cutoff [MeV]",
        " dmax(2)  = 1000.0   $ neutron data max [MeV]",
        " file(6)  = spallation.out",
        "",
        "[Source]",
        " s-type   = 1        $ cylindrical/pencil beam",
        " proj     = proton",
        f" e0       = {energy_mev:g}",
        " x0       = 0.0",
        " y0       = 0.0",
        " z0       = -0.1     $ just upstream of the front face",
        " r0       = 0.0      $ pencil (point) beam",
        " dir      = 1.0      $ +z into the target",
        "",
        "[Material]",
        f"M1   {material}  1.0",
        f"$ {material} ZA {zaid}, natural composition",
        "",
        "[Surface]",
        f"1   RCC  0.0 0.0 0.0  0.0 0.0 {length:.4f}  {radius:.4f}   $ {material} target",
        f"2   SO   {radius + length + 50.0:.4f}   $ world boundary",
        "",
        "[Cell]",
        f"10   1  -{rho:.4f}   -1        $ {material} target (material 1)",
        "20   0             1 -2    $ surrounding void",
        "999 -1             2       $ graveyard (outside)",
        "",
        "$ ---- Secondary-neutron production per source proton ----",
        "$ T-Track neutron flux integrated over the target = production proxy;",
        "$ the energy spectrum below is the primary comparison to SRTC's p→n.",
        "[T-Track]",
        "  mesh     = reg",
        "  reg      = 10",
        "  part     = neutron",
        "  e-type   = 2",
        "   ne      = 100",
        "   emin    = 1.0e-3",
        f"   emax    = {emax:g}",
        "  unit     = 1        $ 1/(source·MeV) [track length / volume]",
        "  axis     = eng",
        "  file     = neutron_track.out",
        "",
        "$ ---- Secondary-neutron PRODUCTION spectrum (neutrons at birth) ----",
        "$ output=nuclear → neutrons created in nuclear reactions (the spallation",
        "$ source); apples-to-apples with SRTC's multigroup p→n production. Note",
        "$ output=source is the PRIMARY beam (protons) and yields zero neutrons.",
        "[T-Product]",
        "  mesh     = reg",
        "  reg      = 10",
        "  part     = neutron",
        "  e-type   = 2",
        "   ne      = 100",
        "   emin    = 1.0e-3",
        f"   emax    = {emax:g}",
        "  output   = nuclear",
        "  unit     = 1        $ neutrons/(source·MeV)",
        "  axis     = eng",
        "  file     = neutron_product.out",
        "",
    ]
    return "\n".join(lines) + "\n"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--energy-mev", type=float, required=True)
    ap.add_argument("--material", default="Fe", choices=sorted(DENSITY))
    ap.add_argument("--maxcas", type=int, default=20000)
    ap.add_argument("--maxbch", type=int, default=10)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    deck = build_deck(
        material=args.material,
        energy_mev=args.energy_mev,
        maxcas=args.maxcas,
        maxbch=args.maxbch,
    )
    import os
    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w") as f:
        f.write(deck)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
