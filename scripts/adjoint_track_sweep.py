#!/usr/bin/env python3
"""Sweep the adjoint reverse walk over seed energy and shield, in both engines.

P0 (`adjoint_track_diff.py`) compares one pair of runs. This runs the grid, which
is what turns the three ingredients into a curve that can be held against the
dose-level deficit: the adjoint under-delivers arrival flux by 0.3-0.8 across
0.15-3 MeV (docs/VALIDATION_REFERENCE.md §7), and if that is the reverse walk
failing to reach the source, the escape fraction must fall the same way.

Both sides are pinned to the same seed energy: SRTC is launched at it directly,
Geant4 by narrowing `/adjoint/SetAdjSourceEmin|Emax` around it in a generated
macro. Geant4 is optional — with `--skip-geant4` (or no Geant4 install) the SRTC
column is still produced.

    python3 scripts/adjoint_track_sweep.py --energies 0.3,1,2,4 --shields 2 --n 400

Note on the SRTC source: the sweep gives the source region a wide flat band, not
a line. Scoring is `weight x J(arrival group)`, so a mono line measures whether a
walk happened to land in one group rather than whether it got there at all.
"""
import argparse
import csv
import json
import os
import statistics
import subprocess
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from adjoint_track_diff import parse_g4_verbose  # noqa: E402

# Verbatim from geant4/sphere_dose_adjoint/single_track_adjoint_electron.mac,
# with only the shield, the adjoint source band and the event count substituted.
# Inventing commands here does not fail loudly: an unknown command aborts the
# batch with a *warning*, and the run simply produces no tracks.
MACRO = """/RMC01/geometry/SetSensitiveVolumeHeight 1. mm
/RMC01/geometry/SetSensitiveVolumeRadius 1. mm
/RMC01/geometry/SetShieldingThickness {shield_mm} mm

/adjoint_physics/UseProtonIonisation false
/adjoint_physics/UseGammaConversion false
/adjoint_physics/UseBremsstrahlung true
/adjoint_physics/UseCompton true
/adjoint_physics/UseMS true
/adjoint_physics/UsePEEffect true
/adjoint_physics/SetEminForAdjointModels 1. keV
/adjoint_physics/SetEmaxForAdjointModels 10. MeV

/run/initialize
/run/setCut 1.000e-02 mm

/adjoint/DefineExtSourceOnExtSurfaceOfAVolume  Shielding
/adjoint/SetExtSourceEmax 10. MeV

# The adjoint source fixes where the reverse walk starts: narrowed to a band
# around the swept energy so both engines launch from the same place.
/adjoint/DefineAdjSourceOnExtSurfaceOfAVolume SensitiveVolume
/adjoint/SetAdjSourceEmin {emin} MeV
/adjoint/SetAdjSourceEmax {emax} MeV

/RMC01/analysis/SetExponentialSpectrumForAdjointSim e- 1. cm-2 1. 1e-3 10. MeV
/RMC01/analysis/SetExpectedPrecisionOfResults 1.

/run/verbose 0
/tracking/verbose 1
/adjoint/start_run {n}
"""


def run_geant4(app, macro_dir, out_dir, energy, shield_mm, n, band, env_script):
    """Write a macro pinned to `energy`, run the app, return parsed primaries.

    The app aborts in its visualization teardown *after* the run completes, so a
    non-zero exit is expected and the log is parsed regardless.
    """
    tag = f"e{energy:g}_s{shield_mm:g}"
    # Absolute: the app runs in its own directory, so a path relative to the
    # repo root would resolve against the wrong place — and Geant4 reports that
    # as a *warning* whose only visible effect is a cell with no tracks.
    macro = os.path.abspath(os.path.join(out_dir, f"sweep_{tag}.mac"))
    log = os.path.abspath(os.path.join(out_dir, f"sweep_{tag}.log"))
    with open(macro, "w") as f:
        f.write(MACRO.format(shield_mm=f"{shield_mm:g}.", n=n,
                             emin=f"{energy * (1 - band):.6g}",
                             emax=f"{energy * (1 + band):.6g}"))
    cmd = f'. "{env_script}" >/dev/null 2>&1; "{app}" "{macro}"' if env_script else f'"{app}" "{macro}"'
    with open(log, "w") as fh:
        subprocess.run(["bash", "-lc", cmd], cwd=macro_dir, stdout=fh,
                       stderr=subprocess.STDOUT, check=False)
    text = open(log, errors="replace").read()
    if "COMMAND NOT FOUND" in text or "Can not open a macro file" in text:
        bad = [l for l in text.splitlines()
               if "COMMAND NOT FOUND" in l or "Can not open a macro file" in l]
        raise SystemExit(
            f"Geant4 rejected a macro command (the batch aborts with only a warning, "
            f"so this would otherwise look like an empty result):\n  "
            + "\n  ".join(bad or ["batch interrupted"]) + f"\n  see {log}")
    tracks = [t for t in parse_g4_verbose(log)
              if t["particle"] == "adj_e-" and t.get("parent_id", 0) == 0]
    return tracks, log


def run_srtc(binary, energy, shield_mm, n, seed, data_dir, out_dir, band_lo, band_hi,
              extra_env=None, label=""):
    tag = f"{label}_" if label else ""
    out = os.path.join(out_dir, f"srtc_{tag}e{energy:g}_s{shield_mm:g}.jsonl")
    env = dict(os.environ)
    env.update(extra_env or {})
    subprocess.run([
        binary, "debug-adjoint-track",
        "--seed-energy", str(energy), "--shield-mm", str(shield_mm),
        "--source-lo", str(band_lo), "--source-hi", str(band_hi),
        "--n", str(n), "--seed", str(seed), "--data-dir", data_dir,
        "--output", out, "--summary-only",
    ], cwd=ROOT, check=True, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    with open(out) as f:
        return [json.loads(l) for l in f if l.strip()]


def frac(tracks, key):
    return (sum(1 for t in tracks if t.get(key)) / len(tracks)) if tracks else float("nan")


def mean(tracks, key):
    vals = [t[key] for t in tracks if t.get(key) is not None]
    return statistics.fmean(vals) if vals else float("nan")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--energies", default="0.3,1,2,4",
                    help="Comma-separated adjoint seed energies [MeV]")
    ap.add_argument("--shields", default="2", help="Comma-separated Al thicknesses [mm]")
    ap.add_argument("--n", type=int, default=400, help="Histories per cell, per engine")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--band", type=float, default=0.05,
                    help="Geant4 adjoint source half-width as a fraction of the energy")
    ap.add_argument("--source-lo", type=float, default=0.01,
                    help="SRTC source band low edge [MeV] (wide on purpose — see module docstring)")
    ap.add_argument("--source-hi", type=float, default=20.0)
    ap.add_argument("--srtc-bin", default=os.path.join(ROOT, "target/release/srtc"))
    ap.add_argument("--data-dir", default=os.path.join(ROOT, "data/processed/jendl-5"))
    ap.add_argument("--g4-app", default=os.path.join(ROOT, "geant4/sphere_dose_adjoint/build/exampleRMC01"))
    ap.add_argument("--g4-env", default=os.path.expanduser("~/geant4/geant4-v11.4.0-install/bin/geant4.sh"))
    ap.add_argument("--skip-geant4", action="store_true")
    ap.add_argument("--srtc-env", action="append", default=[], metavar="KEY=VAL",
                    help="Environment for the SRTC runs, e.g. SRTC_E_CHMS=1 — the "
                         "physics variant under test. Recorded in the CSV so a "
                         "result is never ambient")
    ap.add_argument("--label", default="",
                    help="Names this variant in the output file names and CSV")
    ap.add_argument("--out", default=os.path.join(ROOT, "tests/comparisons/adjoint_track"))
    args = ap.parse_args()

    args.out = os.path.abspath(args.out)
    os.makedirs(args.out, exist_ok=True)
    energies = [float(x) for x in args.energies.split(",") if x.strip()]
    shields = [float(x) for x in args.shields.split(",") if x.strip()]
    use_g4 = not args.skip_geant4 and os.path.exists(args.g4_app)
    if not use_g4 and not args.skip_geant4:
        print(f"note: {args.g4_app} not found — SRTC column only", file=sys.stderr)

    extra_env = {}
    for kv in args.srtc_env:
        k, _, v = kv.partition("=")
        extra_env[k] = v
    if extra_env:
        print(f"SRTC variant: {extra_env}", file=sys.stderr)

    rows = []
    for shield in shields:
        for e in energies:
            srtc = run_srtc(args.srtc_bin, e, shield, args.n, args.seed,
                            args.data_dir, args.out, args.source_lo, args.source_hi,
                            extra_env, args.label)
            row = {
                "variant": args.label or "default",
                "srtc_env": ";".join(f"{k}={v}" for k, v in sorted(extra_env.items())),
                "shield_mm": shield, "seed_mev": e, "n_srtc": len(srtc),
                "srtc_reached": frac(srtc, "escaped_shield"),
                "srtc_scored": frac(srtc, "scored"),
                "srtc_detour": mean(srtc, "detour"),
                "srtc_gain": mean(srtc, "gain_mev_per_mm"),
            }
            if use_g4:
                g4, log = run_geant4(args.g4_app,
                                     os.path.dirname(os.path.dirname(args.g4_app)),
                                     args.out, e, shield, args.n, args.band, args.g4_env)
                row.update({
                    "n_g4": len(g4), "g4_reached": frac(g4, "scored"),
                    "g4_detour": mean(g4, "detour"), "g4_gain": mean(g4, "gain_mev_per_mm"),
                    "g4_log": os.path.basename(log),
                })
                if not g4:
                    print(f"  ! no Geant4 primaries parsed for {e} MeV / {shield} mm "
                          f"(see {log})", file=sys.stderr)
            rows.append(row)
            print(f"  done: {e} MeV, {shield} mm", file=sys.stderr)

    name = f"adjoint_track_sweep{'_' + args.label if args.label else ''}.csv"
    path = os.path.join(args.out, name)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=sorted({k for r in rows for k in r}))
        w.writeheader()
        w.writerows(rows)

    print(f"\n{'shield':>7} {'seed':>7} | {'reached the source':^25} | {'detour':^17} | {'gain [MeV/mm]':^17}")
    print(f"{'mm':>7} {'MeV':>7} | {'SRTC':>8}{'G4':>8}{'ratio':>9} | {'SRTC':>8}{'G4':>8} | {'SRTC':>8}{'G4':>8}")
    print("-" * 82)
    for r in rows:
        g4r, g4d, g4g = r.get("g4_reached"), r.get("g4_detour"), r.get("g4_gain")
        ratio = (r["srtc_reached"] / g4r) if g4r else None
        f2 = lambda v: f"{v:8.3f}" if v is not None and v == v else "       -"
        print(f"{r['shield_mm']:7.1f} {r['seed_mev']:7.2f} | {f2(r['srtc_reached'])}{f2(g4r)}"
              f"{f2(ratio)} | {f2(r['srtc_detour'])}{f2(g4d)} | {f2(r['srtc_gain'])}{f2(g4g)}")
    print(f"\nwrote {path}")


if __name__ == "__main__":
    main()
