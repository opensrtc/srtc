#!/usr/bin/env python3
"""SRTC surface-coupled vs PHITS: isotropic 100 MeV protons, Al shell, Si sphere.

The pencil-beam case next door (`../forward3d_phits_species`) cannot exercise the
coupled solver, which takes an isotropic environment. This is the same geometry
with PHITS's own recommended isotropic boundary source (s-type=9, dir=iso,
totfact=pi*r^2).

**The comparison is a ratio, on purpose.** Reconciling absolute normalisation
across two codes is where this kind of comparison goes wrong quietly, so instead
each code is run twice — with the Al shell, and with it replaced by void — and
only the ratio is compared. Whatever each code's source normalisation is, it
cancels exactly.

The ratio is not a trivial quantity. At 100 MeV a proton's range in Al is
~3.6 g/cm2 and the shell is 2.7 g/cm2, so protons arrive at the Si slowed and
depositing *more* per unit path: the shell RAISES the dose. A transport error
that merely attenuated would miss this, and so would one that ignored secondaries.

    PHITS   attenuated 1.8461e1  void 1.5450e1  MeV/cm3/source
    ratio   1.195

Run:  python3 compare_coupled.py
"""

import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "../../.."))
DATA = os.environ.get("SRTC_DATA_DIR", os.path.join(ROOT, "data/processed/jendl-5"))
SRTC = os.environ.get("SRTC_BIN", os.path.join(ROOT, "target/release/srtc"))
HISTORIES = int(os.environ.get("HISTORIES", "120000"))

SI, AL = 88, 182

# SRTC source band [MeV] standing in for PHITS's 100 MeV delta.
BAND = (99.0, 101.0)


def phits_dose(path):
    """MeV/cm^3/source from a [T-Deposit] region tally.

    The header echoes the input's `non reg vol` table, which starts with the same
    two columns, so the row is identified by every numeric field parsing rather
    than by its first two entries.
    """
    for line in open(os.path.join(HERE, path)):
        parts = line.split()
        if len(parts) != 5 or parts[0] != "1" or parts[1] != "10":
            continue
        try:
            _vol, dose, err = float(parts[2]), float(parts[3]), float(parts[4])
        except ValueError:
            continue
        return dose, err
    raise SystemExit(f"no region-10 data row in {path}")


def geometry(with_al):
    shell = f"20 {AL} -2.70 1 -2 imp=1.0" if with_al else "20 0 1 -2 imp=1.0"
    return (
        "c SRTC surface-coupled vs PHITS, isotropic 100 MeV protons.\n"
        "c Si sphere r=1 inside an Al shell r=1..2 (or void), source void r=2..3.\n"
        "1 so 1.0\n2 so 2.0\n3 so 3.0\n"
        f"10 {SI} -2.33 -1 imp=1.0\n"
        f"{shell}\n"
        "30 0 2 -3 imp=1.0\n"
        "40 0 3 imp=0.0\n"
        "FC1 NAME si_detector TYPE VOLUME region_id=0\n"
        "FC2 NAME coupling_surface TYPE SURFACE surf_id=1\n"
    )


CONFIG = f"""mode = "adjoint"
workflow = "surface_coupled"
n_histories = {HISTORIES}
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


def run(tag, with_al, band=None):
    global BAND
    if band is not None:
        BAND = band
    work = os.path.join(HERE, f"srtc_{tag}")
    os.makedirs(work, exist_ok=True)
    open(os.path.join(work, "geom.mcnp"), "w").write(geometry(with_al))
    open(os.path.join(work, "config.toml"), "w").write(CONFIG)
    # PHITS is a delta at 100 MeV; SRTC needs a band. A line narrower than the
    # multigroup width integrates to nothing ("no energy group carries source
    # strength"), so the narrowest usable band is used and the residual
    # band-vs-delta difference is BOUNDED by re-running wider — see main().
    lo, hi = BAND
    open(os.path.join(work, "source.csv"), "w").write(
        f"{lo:.6e},1.0\n{hi:.6e},1.0\n"
    )

    proc = subprocess.run(
        [SRTC, "mc3d", "--config", "config.toml", "--tally-output", "tally.json"],
        cwd=work, capture_output=True, text=True,
    )
    tally = os.path.join(work, "tally.json")
    if proc.returncode != 0 or not os.path.isfile(tally):
        sys.stderr.write(proc.stdout[-3000:] + proc.stderr[-3000:])
        raise SystemExit(f"srtc mc3d failed for {tag}")
    res = json.load(open(tally))
    for d in res.get("detectors", []):
        if d.get("detector_name") == "si_detector":
            return (d.get("dose") or 0.0), (d.get("dose_unc") or 0.0)
    raise SystemExit(f"no si_detector in {tag}")


def main():
    if not os.path.isfile(SRTC):
        raise SystemExit(f"missing {SRTC} — cargo build --release --features geometry_3d")

    p_al, p_al_err = phits_dose("deposit_si.out")
    p_void, p_void_err = phits_dose("deposit_si_void.out")
    phits_ratio = p_al / p_void
    # Independent runs; relative errors add in quadrature.
    phits_ratio_err = phits_ratio * (p_al_err**2 + p_void_err**2) ** 0.5

    s_al, s_al_e = run("al", True)
    s_void, s_void_e = run("void", False)
    srtc_ratio = s_al / s_void
    srtc_ratio_err = srtc_ratio * (
        (s_al_e / max(s_al, 1e-300)) ** 2 + (s_void_e / max(s_void, 1e-300)) ** 2
    ) ** 0.5

    print(f"histories = {HISTORIES}\n")
    print(f"PHITS  Al shell {p_al:.4e}  void {p_void:.4e}  MeV/cm3/source")
    print(f"SRTC   Al shell {s_al:.4e}  void {s_void:.4e}  MeV/g/day (own normalisation)\n")
    print(f"PHITS  dose ratio (Al / void)  {phits_ratio:.4f} +/- {phits_ratio_err:.4f}")
    print(f"SRTC   dose ratio (Al / void)  {srtc_ratio:.4f} +/- {srtc_ratio_err:.4f}")
    print(f"SRTC / PHITS                   {srtc_ratio / phits_ratio:.4f}")

    out = os.path.join(HERE, "results.json")
    json.dump(
        {
            "histories": HISTORIES,
            "phits": {"al": p_al, "al_rel_err": p_al_err,
                      "void": p_void, "void_rel_err": p_void_err,
                      "ratio": phits_ratio, "ratio_err": phits_ratio_err},
            "srtc_coupled": {"al": s_al, "void": s_void,
                             "ratio": srtc_ratio, "ratio_err": srtc_ratio_err},
            "srtc_over_phits": srtc_ratio / phits_ratio,
        },
        open(out, "w"),
        indent=2,
    )
    # Bound the band-vs-delta difference rather than asserting it is small: if
    # the ratio barely moves when the band is widened 5x, the residual from
    # PHITS's true delta is smaller still.
    print("\nband sensitivity (SRTC source band standing in for PHITS's delta):")
    for band in [(99.0, 101.0), (95.0, 105.0), (90.0, 110.0)]:
        a, _ = run(f"al_b{band[0]:g}", True, band)
        v, _ = run(f"void_b{band[0]:g}", False, band)
        r = a / v if v else float("nan")
        print(f"  {band[0]:g}-{band[1]:g} MeV   ratio {r:.4f}   "
              f"SRTC/PHITS {r / phits_ratio:.4f}")

    print(f"\nwrote {out}")


if __name__ == "__main__":
    sys.exit(main())
