#!/usr/bin/env python3
"""SRTC surface-coupled vs PHITS, AP9 protons above 50 MeV.

Replaces the monoenergetic attempt (kept in this directory as
`proton_iso_100mev*.inp` and documented in the README): a delta source makes
SRTC's adjoint fold heavy-tailed — `score = weight * J[arrival group]` with J a
spike — and the SRTC side would not settle. A broad spectrum is also the real
use case; AP9, AE9 and the GCR models are all broad.

Two decisions worth stating, because both would be silent errors if wrong:

**The spectrum is truncated at 50 MeV, identically on both sides.** A proton
needs ~2.7 g/cm2 to cross the 1 cm Al shell, which is about 60 MeV, so the 98%
of AP9 flux below 50 MeV cannot reach the Si and only costs PHITS histories.
Truncating changes the problem, but changes it the same way for both codes, so
the comparison stays exact — and it buys roughly 50x on the PHITS side.

**The comparison is a ratio.** Each code is run twice, with the Al shell and with
it replaced by void, and only the ratio is compared, so each side's source
normalisation cancels instead of being reconciled. That is where this kind of
comparison goes wrong quietly, and this solver has already lost two bugs to it (a
4pi and a history-count dilution).

PHITS takes the differential spectrum directly via `e-type=21`
(manual 5.3.19.2: "energy bins e(i) and differential probabilities dphi/dE(i)"),
so no rebinning is invented on the way in. Each bin's value is the mean of its
two tabulated endpoints, which makes the bin integral the trapezoid — the same
integral SRTC's group projection performs.

    python3 make_broad_case.py --run-phits     # decks, PHITS, SRTC, compare
    python3 make_broad_case.py                 # reuse existing PHITS output
"""

import argparse
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "../../.."))
DATA = os.environ.get("SRTC_DATA_DIR", os.path.join(ROOT, "data/processed/jendl-5"))
SRTC = os.environ.get("SRTC_BIN", os.path.join(ROOT, "target/release/srtc"))
PHITS = os.environ.get(
    "PHITS_BIN", os.path.expanduser("~/phits/PHITS333_NEA/phits/bin/phits333_lin_openmp.exe")
)
EMIN = 50.0
SI, AL = 88, 182


def spectrum():
    """AP9 differential flux above EMIN, as (energy, dphi/dE) pairs."""
    rows = []
    with open(os.path.join(ROOT, "geant4/sphere_dose/spectra/ap9_proton.txt")) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            p = line.split()
            e, v = float(p[0]), float(p[1])
            if e >= EMIN:
                rows.append((e, v))
    if len(rows) < 3:
        raise SystemExit("too few AP9 points above the cut")
    return rows


def phits_deck(rows, with_al):
    shell = (
        "  20   1  -2.7       1  -2            $ Al shell"
        if with_al
        else "  20   0             1  -2            $ VOID in place of the Al shell"
    )
    ne = len(rows) - 1
    # (e(i), dphi/dE(i), i=1..ne), e(ne+1). The differential for a bin is the mean
    # of its endpoints, so the bin integral equals the trapezoid SRTC uses.
    lines = []
    for i in range(ne):
        mid = 0.5 * (rows[i][1] + rows[i + 1][1])
        lines.append(f"      {rows[i][0]:.6e}  {mid:.6e}")
    lines.append(f"      {rows[-1][0]:.6e}")
    edist = "\n".join(lines)
    tag = "Al shell" if with_al else "VOID control"
    return f"""[ T i t l e ]
SRTC surface-coupled vs PHITS: AP9 protons above {EMIN:g} MeV, isotropic boundary
source into an Al shell around a Si scoring sphere. {tag}.

Isotropic field by PHITS's own recommended recipe (s-type=9, dir=iso,
totfact=pi*r^2), the same normalisation convention the Geant4 sphere app uses.
Only the Al/void RATIO is compared with SRTC, so this normalisation cancels.

[ P a r a m e t e r s ]
 icntl    =           0
 maxcas   =       50000
 maxbch   =          20
 file(6)  = phits.out
 negs     =           1
 emin(12) =   1.0e-3
 emin(13) =   1.0e-3
 emin(14) =   1.0e-3
 dmax(1)  =  2000.0

[ S o u r c e ]
  totfact =  pi*3.0**2
   s-type =   9
     proj =  proton
       x0 =   0.0
       y0 =   0.0
       z0 =   0.0
       r1 =   3.0
       r2 =   3.0
      dir =  iso
   e-type =  21
       ne =  {ne}
{edist}

[ M a t e r i a l ]
m1   Al 1.0
m2   Si 1.0

[ S u r f a c e ]
   1   so   1.0
   2   so   2.0
   3   so   3.0
  99   so   50.0

[ C e l l ]
  10   2  -2.33     -1                $ Si scoring sphere
{shell}
  30   0             2  -99           $ surrounding void (source shell at r=3)
 100  -1            99                $ outside world

[ T - D e p o s i t ]
    title = Si cell dose
     mesh =  reg
      reg = 10
   volume
   non     reg      vol
    1      10   4.18879020
   unit =    1
   output = dose
     axis =  reg
     file = {"deposit_broad_al.out" if with_al else "deposit_broad_void.out"}
   epsout =    0

[ E n d ]
"""


def srtc_geometry(with_al):
    shell = f"20 {AL} -2.70 1 -2 imp=1.0" if with_al else "20 0 1 -2 imp=1.0"
    return (
        "c SRTC surface-coupled vs PHITS, AP9 protons above the Al cutoff.\n"
        "1 so 1.0\n2 so 2.0\n3 so 3.0\n"
        f"10 {SI} -2.33 -1 imp=1.0\n{shell}\n"
        "30 0 2 -3 imp=1.0\n40 0 3 imp=0.0\n"
        "FC1 NAME si_detector TYPE VOLUME region_id=0\n"
        "FC2 NAME coupling_surface TYPE SURFACE surf_id=1\n"
    )


def srtc_config(histories):
    return f"""mode = "adjoint"
workflow = "surface_coupled"
n_histories = {histories}
seed = 1
output_path = "results.h5"
geometry_path = "geom.mcnp"
xs_path = "{DATA}"
source_path = "{DATA}"

[workflow_params]
surface_detector_id = 2
volume_detector_id = 1
surface_source_path = "boundary_flux.h5"
forward_per_adjoint = 4
reuse_surface_source = false

[forward_source]
region_id = 2
particle = "proton"
fluence_file = "source.csv"
transport_geometry = "spherical_4pi"

[weight]
weight_diagnostics = false
detector_response_material = "silicon"
"""


def phits_dose(path):
    for line in open(os.path.join(HERE, path)):
        parts = line.split()
        if len(parts) != 5 or parts[0] != "1" or parts[1] != "10":
            continue
        try:
            return float(parts[3]), float(parts[4])
        except ValueError:
            continue
    raise SystemExit(f"no region-10 data row in {path}")


def run_srtc(rows, tag, with_al, histories):
    work = os.path.join(HERE, f"srtc_broad_{tag}")
    os.makedirs(work, exist_ok=True)
    open(os.path.join(work, "geom.mcnp"), "w").write(srtc_geometry(with_al))
    open(os.path.join(work, "config.toml"), "w").write(srtc_config(histories))
    open(os.path.join(work, "source.csv"), "w").write(
        "\n".join(f"{e:.6e},{v:.6e}" for e, v in rows) + "\n"
    )
    proc = subprocess.run(
        [SRTC, "mc3d", "--config", "config.toml", "--tally-output", "tally.json"],
        cwd=work, capture_output=True, text=True,
    )
    tally = os.path.join(work, "tally.json")
    if proc.returncode != 0 or not os.path.isfile(tally):
        sys.stderr.write(proc.stdout[-3000:] + proc.stderr[-3000:])
        raise SystemExit(f"srtc mc3d failed ({tag})")
    for d in json.load(open(tally)).get("detectors", []):
        if d.get("detector_name") == "si_detector":
            return (d.get("dose") or 0.0), (d.get("dose_unc") or 0.0)
    raise SystemExit(f"no si_detector ({tag})")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-phits", action="store_true")
    ap.add_argument("--histories", type=int, default=120000)
    args = ap.parse_args()

    rows = spectrum()
    print(f"AP9 above {EMIN:g} MeV: {len(rows)} points, {len(rows) - 1} PHITS bins\n")
    for with_al, name in ((True, "proton_ap9_al.inp"), (False, "proton_ap9_void.inp")):
        open(os.path.join(HERE, name), "w").write(phits_deck(rows, with_al))

    if args.run_phits:
        for name in ("proton_ap9_al.inp", "proton_ap9_void.inp"):
            print(f"  PHITS {name} ...")
            with open(os.path.join(HERE, name)) as fh:
                p = subprocess.run([PHITS], stdin=fh, cwd=HERE,
                                   capture_output=True, text=True)
            log = os.path.join(HERE, f"{name}.log")
            open(log, "w").write(p.stdout + p.stderr)
            if "Error Message" in p.stdout:
                sys.stderr.write(p.stdout[-2500:])
                raise SystemExit(f"PHITS rejected {name}")

    p_al, p_al_e = phits_dose("deposit_broad_al.out")
    p_void, p_void_e = phits_dose("deposit_broad_void.out")
    phits_ratio = p_al / p_void
    phits_err = phits_ratio * (p_al_e**2 + p_void_e**2) ** 0.5

    s_al, s_al_e = run_srtc(rows, "al", True, args.histories)
    s_void, s_void_e = run_srtc(rows, "void", False, args.histories)
    srtc_ratio = s_al / s_void
    srtc_err = srtc_ratio * (
        (s_al_e / max(s_al, 1e-300)) ** 2 + (s_void_e / max(s_void, 1e-300)) ** 2
    ) ** 0.5

    print(f"PHITS  Al {p_al:.4e}  void {p_void:.4e}  MeV/cm3/source")
    print(f"SRTC   Al {s_al:.4e}  void {s_void:.4e}  rad/day (own normalisation)\n")
    print(f"PHITS  Al/void  {phits_ratio:.4f} +/- {phits_err:.4f}")
    print(f"SRTC   Al/void  {srtc_ratio:.4f} +/- {srtc_err:.4f}")
    print(f"SRTC / PHITS    {srtc_ratio / phits_ratio:.4f}")

    out = os.path.join(HERE, "results_broad.json")
    json.dump(
        {
            "emin_mev": EMIN, "histories": args.histories,
            "phits": {"al": p_al, "void": p_void, "ratio": phits_ratio, "err": phits_err},
            "srtc": {"al": s_al, "void": s_void, "ratio": srtc_ratio, "err": srtc_err},
            "srtc_over_phits": srtc_ratio / phits_ratio,
        },
        open(out, "w"), indent=2,
    )
    print(f"\nwrote {out}")


if __name__ == "__main__":
    sys.exit(main())
