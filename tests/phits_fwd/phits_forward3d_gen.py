#!/usr/bin/env python3
"""Generate matched PHITS decks for the SRTC Forward 3D validation.

The pair under test is deliberately the simplest thing that exercises the whole
chain and nothing else:

  * a **pencil beam** along +z, monoenergetic, from outside the model — so the
    source normalization is one particle per history with no angular or spectral
    weighting to get wrong;
  * an **Al shell** thin enough that the beam clears it (a 100 MeV proton has a
    ~3.6 cm CSDA range in Al), so the scoring cell actually sees the beam;
  * a **Si sphere** at the centre as the scoring cell.

PHITS `mesh = reg` region tallies are the analogues SRTC implements:

  [T-Track]   unit=2  ->  MCNP F4, cell flux   [1/cm^2/source]
  [T-Deposit] output=dose -> MCNP F6, cell dose

Both are per source particle, which is why SRTC reports that convention: the
comparison is then a direct number-to-number check rather than one through an
unvalidated scale factor.

Usage:
    python3 tests/phits_fwd/phits_forward3d_gen.py --out tests/phits_fwd/forward3d
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

# Geometry shared with examples/mc3d_forward/beam_target.mcnp.
R_SI = 1.0          # Si scoring sphere radius [cm]
R_AL = 2.0          # Al shell outer radius [cm]
R_WORLD = 50.0      # kill boundary [cm]
RHO_SI = 2.33
RHO_AL = 2.70
Z_SOURCE = -20.0    # beam start [cm]


def deck(energy_mev: float, particle: str, maxcas: int, maxbch: int) -> str:
    si_volume = 4.0 / 3.0 * math.pi * R_SI**3
    return f"""[ T i t l e ]
SRTC Forward 3D cross-check: {particle} pencil beam -> Al shell -> Si sphere.
Region tallies only: [T-Track] mesh=reg is the F4 analogue, [T-Deposit] the F6.

[ P a r a m e t e r s ]
 icntl    =           0
 maxcas   = {maxcas:>11}
 maxbch   = {maxbch:>11}
 file(6)  = phits.out
 negs     =           1
 emin(12) =   1.0e-3
 emin(13) =   1.0e-3
 emin(14) =   1.0e-3
 dmax(1)  =  {energy_mev * 2:.1f}

[ S o u r c e ]
  totfact =   1.0000
   s-type =   1
     proj =  {particle}
       e0 =  {energy_mev}
       r0 =  0.0
       z0 =  {Z_SOURCE}
       z1 =  {Z_SOURCE}
      dir =   1.0000

[ M a t e r i a l ]
m1   Al 1.0
m2   Si 1.0

[ S u r f a c e ]
   1   so   {R_SI}
   2   so   {R_AL}
  99   so   {R_WORLD}

[ C e l l ]
  10   2  -{RHO_SI}     -1               $ Si scoring sphere
  20   1  -{RHO_AL}      1  -2           $ Al shell
  30   0                 2  -99          $ surrounding void
 100  -1                99               $ outside world

[ T - T r a c k ]
    title = Cell flux in the Si sphere (F4 analogue)
     mesh =  reg
      reg = 10
   volume
   non     reg      vol
    1      10   {si_volume:.8f}
   e-type =    3
     emin =  0.001
     emax =  {energy_mev * 2:.1f}
       ne =  120
     unit =    2
     axis =  eng
     file = track_si.out
     part = all
   epsout =    0

[ T - D e p o s i t ]
    title = Dose in the Si sphere (F6 analogue)
     mesh =  reg
      reg = 10
   volume
   non     reg      vol
    1      10   {si_volume:.8f}
     unit =    1
 material =  all
   output = dose
     axis = reg
     file = deposit_si.out
     part = all
   epsout =    0

[ E n d ]
"""


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--energy-mev", type=float, default=100.0)
    ap.add_argument("--particle", default="proton")
    ap.add_argument("--maxcas", type=int, default=20000)
    ap.add_argument("--maxbch", type=int, default=10)
    a = ap.parse_args()

    a.out.mkdir(parents=True, exist_ok=True)
    name = f"{a.particle}_{a.energy_mev:g}mev.inp"
    path = a.out / name
    path.write_text(deck(a.energy_mev, a.particle, a.maxcas, a.maxbch))
    print(f"wrote {path}")
    print(f"  Si sphere volume = {4.0/3.0*math.pi*R_SI**3:.8f} cm^3")
    print(f"  run: source scripts/phits_env.sh && \"$PHITS_SH\" {name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
