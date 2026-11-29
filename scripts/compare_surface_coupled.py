#!/usr/bin/env python3
"""SRTC surface-coupled adjoint vs the committed Geant4 sphere references.

The coupled solver has so far been validated only against itself and against two
closed forms. Those catch a lot — a 4pi and a history-count dilution were both
found that way — but they cannot catch a shared misunderstanding of the physics,
because every check is computed by the same code. This is the first external
reference for it.

The comparison is exact by construction, not approximate: the Geant4 reference
(`geant4/sphere_dose/`) is a solid Al sphere of radius `shield_mm` with a Si
detector sphere of radius `det_mm` at its centre, under an isotropic external
field. That is precisely the geometry the coupled solver's one-selection model
describes — score in the Si sphere, collect the boundary flux on its own surface
— so no geometry is being approximated on either side, and both report absolute
rad/day for the same IRENE environment.

That is why this script keeps the SOLID-sphere (embedded-ball) references
`reference/{ae9_electron,ap9_proton}/dose_depth.csv` and must not be pointed at
`reference/shell_ap9/` or `reference/shell_ae9/`: those put R of shield OUTSIDE
the ball (a detector behind exactly R), the question the 1D `Spherical4Pi` and
the 3D point adjoint ask, and a different geometry from the one modelled here.
Like is compared with like on both sides.

    ┌ source sphere (isotropic AP9 / AE9) ─────────────┐
    │   ┌ Al, det_mm < r < shield_mm ──────────────┐   │
    │   │            ( Si, r < det_mm )            │   │
    │   └──────────────────────────────────────────┘   │
    └──────────────────────────────────────────────────┘

Usage:

    python3 scripts/compare_surface_coupled.py                # both cases
    python3 scripts/compare_surface_coupled.py --case ap9_proton --histories 40000

Writes `tests/comparisons/surface_coupled_geant4/<case>.csv`, which
the site-plot generator (kept outside this repository) reads for its chart.
"""

import argparse
import csv
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
REF = os.path.join(ROOT, "geant4/sphere_dose/reference")
SPECTRA = os.path.join(ROOT, "geant4/sphere_dose/spectra")
OUT = os.path.join(ROOT, "tests/comparisons/surface_coupled_geant4")
DATA = os.environ.get("SRTC_DATA_DIR", os.path.join(ROOT, "data/processed/jendl-5"))
SRTC = os.environ.get("SRTC_BIN", os.path.join(ROOT, "target/release/srtc"))

# Compendium material ids, matching tests/comparisons/forward3d_phits_species/geom.mcnp.
SI, AL = 88, 182

CASES = {
    "ap9_proton": {"particle": "proton", "spectrum": "ap9_proton.txt"},
    "ae9_electron": {"particle": "electron", "spectrum": "ae9_electron.txt"},
}


def geometry(det_cm, shield_cm, source_cm):
    """Si sphere inside a solid Al sphere inside the source void.

    Region ids are positional: 0 Si, 1 Al, 2 source void, 3 world. Surface 1 is
    the Si sphere's own boundary — the coupling surface, and the only surface the
    solver is told about.
    """
    return (
        "c SRTC surface-coupled vs Geant4 sphere_dose reference geometry.\n"
        "c Si detector sphere inside a solid Al sphere, isotropic external field.\n"
        f"1 so {det_cm:.6g}\n"
        f"2 so {shield_cm:.6g}\n"
        f"3 so {source_cm:.6g}\n"
        f"10 {SI} -2.33 -1 imp=1.0\n"
        f"20 {AL} -2.70 1 -2 imp=1.0\n"
        "30 0 2 -3 imp=1.0\n"
        "40 0 3 imp=0.0\n"
        "FC1 NAME si_detector TYPE VOLUME region_id=0\n"
        "FC2 NAME coupling_surface TYPE SURFACE surf_id=1\n"
        # The direct-adjoint control needs somewhere to hang its result: the
        # adjoint dose is attached to a point detector regardless of where the
        # adjoint source was born (src/main.rs). The source itself still fills
        # the Si volume, set by `adjoint_volume_detector_id` below.
        "FC3 NAME centre TYPE POINT pos=0,0,0\n"
    )


def config(particle, histories, seed, forward_per_adjoint):
    return f"""# SRTC surface-coupled run matched to the Geant4 sphere reference.
mode = "adjoint"
workflow = "surface_coupled"
n_histories = {histories}
seed = {seed}

output_path = "results.h5"
geometry_path = "geom.mcnp"
xs_path = "{DATA}"
source_path = "{DATA}"

[workflow_params]
surface_detector_id = 2
volume_detector_id = 1
surface_source_path = "boundary_flux.h5"
forward_per_adjoint = {forward_per_adjoint}
reuse_surface_source = false

[forward_source]
region_id = 2
particle = "{particle}"
fluence_file = "source.csv"
# Isotropic 4pi field, matching the Geant4 boundary-source normalisation
# (Phi = N / pi R_s^2). Getting this wrong rescales every point equally, which
# is exactly the error an internal consistency check cannot see.
transport_geometry = "spherical_4pi"

[weight]
weight_diagnostics = false
detector_response_material = "silicon"
"""


def direct_config(particle, histories, seed):
    """The one-step control: adjoint born throughout the Si sphere, transported
    all the way to the environment, folded there.

    This is the same quantity the coupled run estimates, by a path that shares no
    coupling machinery — so it separates "the coupling is wrong" from "SRTC's
    adjoint physics for this species is wrong", which a Geant4 ratio alone cannot.
    """
    return f"""# SRTC direct (one-step) adjoint control for the coupled comparison.
mode = "adjoint"
workflow = "pure_adjoint"
n_histories = {histories}
seed = {seed}

output_path = "results.h5"
geometry_path = "geom.mcnp"
xs_path = "{DATA}"
source_path = "{DATA}"

[forward_source]
region_id = 2
particle = "{particle}"
fluence_file = "source.csv"
transport_geometry = "spherical_4pi"

[weight]
weight_diagnostics = false
detector_response_material = "silicon"
# Births fill the SCORING VOLUME, not a point — the adjoint source has to match
# the tally it answers for, and the coupled run's does.
adjoint_volume_detector_id = 1
"""


def write_spectrum(src, dst):
    """Geant4's spectra are whitespace-separated; SRTC's reader wants commas."""
    n = 0
    with open(src) as fh, open(dst, "w") as out:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.replace(",", " ").split()
            if len(parts) < 2:
                continue
            try:
                e, v = float(parts[0]), float(parts[1])
            except ValueError:
                continue
            out.write(f"{e:.6e},{v:.6e}\n")
            n += 1
    if n < 2:
        raise SystemExit(f"{src}: fewer than 2 usable spectrum points")
    return n


def run_point(case, particle, det_mm, shield_mm, histories, seed, fpa, keep_dir=None):
    det_cm, shield_cm = det_mm / 10.0, shield_mm / 10.0
    # The Geant4 app puts its source sphere 0.5 mm outside the shield; the exact
    # radius does not matter to SRTC (the adjoint leg folds on ENTRY to the void,
    # not on where in it the history lands), but keeping it close keeps the two
    # geometries visibly the same thing.
    source_cm = shield_cm + 0.05
    work = keep_dir or tempfile.mkdtemp(prefix=f"srtc_sc_{case}_")
    os.makedirs(work, exist_ok=True)
    with open(os.path.join(work, "geom.mcnp"), "w") as fh:
        fh.write(geometry(det_cm, shield_cm, source_cm))
    with open(os.path.join(work, "config.toml"), "w") as fh:
        fh.write(config(particle, histories, seed, fpa))
    write_spectrum(
        os.path.join(SPECTRA, CASES[case]["spectrum"]), os.path.join(work, "source.csv")
    )

    def run(cfg_text, cfg_name, tally_name):
        with open(os.path.join(work, cfg_name), "w") as fh:
            fh.write(cfg_text)
        proc = subprocess.run(
            [SRTC, "mc3d", "--config", cfg_name, "--tally-output", tally_name],
            cwd=work,
            capture_output=True,
            text=True,
        )
        path = os.path.join(work, tally_name)
        if proc.returncode != 0 or not os.path.isfile(path):
            sys.stderr.write(proc.stdout[-3000:] + proc.stderr[-3000:])
            raise SystemExit(f"{case} {shield_mm} mm: srtc mc3d ({cfg_name}) failed")
        with open(path) as fh:
            return json.load(fh)

    def detector(result, name):
        for d in result.get("detectors", []):
            if d.get("detector_name") == name:
                return d
        raise SystemExit(f"{case} {shield_mm} mm: no '{name}' in the tally")

    coupled = detector(
        run(config(particle, histories, seed, fpa), "config.toml", "tally.json"),
        "si_detector",
    )
    # rad/day. The coupled workflow converts its volume tally out of MeV/g before
    # export, so both columns here are the same unit and neither is scaled by
    # this script — an earlier version applied the conversion here instead, which
    # is why the mislabelled GUI export went unnoticed for as long as it did.
    dose = coupled.get("dose") or 0.0
    unc = coupled.get("dose_unc") or 0.0

    # The adjoint control already reports rad/day (src/main.rs applies `conv`),
    # so it is NOT converted again — mixing the two units here would be a clean
    # factor of 1.6e-8 and would look like a catastrophic disagreement.
    ctrl = detector(
        run(direct_config(particle, histories, seed + 1), "direct.toml", "direct.json"),
        "centre",
    )
    direct = ctrl.get("dose") or 0.0

    if keep_dir is None:
        shutil.rmtree(work, ignore_errors=True)
    return dose, unc, direct


def compare(case, histories, seed, fpa, keep, only=None):
    ref_path = os.path.join(REF, case, "dose_depth.csv")
    if not os.path.isfile(ref_path):
        raise SystemExit(f"missing Geant4 reference {ref_path}")
    rows = []
    with open(ref_path, newline="") as fh:
        for r in csv.DictReader(fh):
            g4 = float(r["geant4_rad_day"])
            if not math.isfinite(g4) or g4 <= 0:
                continue
            rows.append(
                {
                    "shield_mm": float(r["shield_mm"]),
                    "det_mm": float(r["det_mm"]),
                    "geant4_rad_day": g4,
                }
            )
    if only:
        rows = [r for r in rows if any(abs(r["shield_mm"] - o) < 1e-9 for o in only)]
    rows.sort(key=lambda r: r["shield_mm"])

    out_rows = []
    for r in rows:
        keep_dir = (
            os.path.join(OUT, f"{case}_{r['shield_mm']:g}mm") if keep else None
        )
        srtc, srtc_unc, direct = run_point(
            case,
            CASES[case]["particle"],
            r["det_mm"],
            r["shield_mm"],
            histories,
            seed,
            fpa,
            keep_dir,
        )
        ratio = srtc / r["geant4_rad_day"]
        ratio_direct = direct / r["geant4_rad_day"] if direct > 0 else float("nan")
        coupling = srtc / direct if direct > 0 else float("nan")
        out_rows.append(
            {
                **r,
                "srtc_coupled_rad_day": srtc,
                "srtc_coupled_unc_rad_day": srtc_unc,
                "srtc_direct_rad_day": direct,
                "ratio_coupled_over_g4": ratio,
                "ratio_direct_over_g4": ratio_direct,
                "ratio_coupled_over_direct": coupling,
            }
        )
        print(
            f"  {case:13s} {r['shield_mm']:5.1f} mm Al  "
            f"G4 {r['geant4_rad_day']:.3e}  coupled {srtc:.3e} ({ratio:.3f})  "
            f"direct {direct:.3e} ({ratio_direct:.3f})  coupled/direct {coupling:.3f}"
        )

    os.makedirs(OUT, exist_ok=True)
    dst = os.path.join(OUT, f"{case}.csv" if not only else f"{case}_partial.csv")
    with open(dst, "w", newline="") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=[
                "shield_mm",
                "det_mm",
                "geant4_rad_day",
                "srtc_coupled_rad_day",
                "srtc_coupled_unc_rad_day",
                "srtc_direct_rad_day",
                "ratio_coupled_over_g4",
                "ratio_direct_over_g4",
                "ratio_coupled_over_direct",
            ],
        )
        w.writeheader()
        w.writerows(out_rows)
    print(f"wrote {dst}")
    return out_rows


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--case", choices=sorted(CASES), action="append")
    ap.add_argument("--histories", type=int, default=60000,
                    help="leg-1 budget, spread over (group x angle) cells")
    ap.add_argument("--forward-per-adjoint", type=int, default=4)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--shield", type=float, action="append",
                    help="restrict to these shield thicknesses [mm]")
    ap.add_argument("--keep", action="store_true",
                    help="keep each run's work dir under the output dir")
    args = ap.parse_args()

    if not os.path.isfile(SRTC):
        raise SystemExit(f"missing {SRTC} — cargo build --release --features geometry_3d")
    if not os.path.isdir(DATA):
        raise SystemExit(f"missing physics data {DATA}")

    for case in args.case or sorted(CASES):
        print(f"== {case}")
        compare(case, args.histories, args.seed, args.forward_per_adjoint, args.keep,
                only=args.shield)


if __name__ == "__main__":
    sys.exit(main())
