#!/usr/bin/env python3
"""Compare SRTC 3D adjoint vs Geant4 adjoint absorbed dose in Si, vs Al shield depth.

Both engines are driven with the SAME environment spectrum (IRENE AP9 proton / AE9
electron differential fluence) and the SAME solid-Al-sphere geometry, and both report
absorbed dose in the central Si detector (rad), so the ratio is a clean physics
comparison. Geant4 is the reference; the SRTC adjoint is known to under-attenuate with
depth (commit bc6beee), which this harness quantifies.

  SRTC side : `srtc compare-library-selection --libraries jendl5` (existing 3D adjoint
              dose-vs-depth sweep) -> library_compare_{proton,electron_primary}.csv
              (columns jendl5_rad, shield2dose_rad per depth_mm_al).
  Geant4 side: the vendored ReverseMC01 adjoint app (SRTC_G4_BIN), one run per
              (species, depth) with SetFileSpectrumForAdjointSim on the IRENE spectrum.

Prereqreqs: source the Geant4 env (geant4.sh) so the adjoint app finds its libs/data,
export SRTC_G4_BIN to the built exampleRMC01, and build `srtc` with --features
geometry_3d. Example:

  source ~/geant4/geant4-v11.4.0-install/bin/geant4.sh
  export SRTC_G4_BIN=$PWD/geant4/sphere_dose_adjoint/build/exampleRMC01
  python3 geant4/sphere_dose_adjoint/scripts/compare_srtc_vs_geant4_adjoint.py \
      --depths-mm 0.5,1,2,5,10 --g4-histories 40000
"""
import argparse
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]


# ----------------------------------------------------------------- IRENE spectra
def parse_irene_fluence(path: Path):
    """Return [(E_MeV, diff_flux)] from an IRENE 1PtDiff fluence export (last data row,
    first 4 comma fields skipped: datetime,x,y,z), matching SRTC parse_irene_fluence."""
    energies, last = None, None
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith("#"):
            key = "Energy levels (MeV):"
            if key in s:
                energies = [float(x) for x in s.split(key, 1)[1].split()]
            continue
        last = s  # keep the last data row (mean over the sweep)
    if energies is None or last is None:
        raise SystemExit(f"could not parse energies/data from {path}")
    vals = [float(x) for x in last.replace(",", " ").split()][4:]
    pts = [(e, v) for e, v in zip(energies, vals) if e > 0 and v > 0]
    if len(pts) < 2:
        raise SystemExit(f"{path}: <2 positive (E,flux) points")
    return pts


def write_spectrum(pts, path: Path):
    path.write_text(
        "# E_MeV  diff_flux (IRENE)\n"
        + "".join(f"{e:.6e} {v:.6e}\n" for e, v in pts)
    )


def trapz_integral(pts):
    return sum(
        0.5 * (pts[i][1] + pts[i - 1][1]) * (pts[i][0] - pts[i - 1][0])
        for i in range(1, len(pts))
    )


# ----------------------------------------------------------------- Geant4 side
def g4_macro(particle, depth_mm, spec_file, omni, e_max, histories, sv_radius_mm=1.0):
    p = {"electron": "e-", "photon": "gamma", "gamma": "gamma", "proton": "proton"}[particle]
    use_pi = "true" if particle == "proton" else "false"
    return f"""/RMC01/geometry/SetSensitiveVolumeHeight {sv_radius_mm} mm
/RMC01/geometry/SetSensitiveVolumeRadius {sv_radius_mm} mm
/RMC01/geometry/SetShieldingThickness {depth_mm} mm
/adjoint_physics/UseProtonIonisation {use_pi}
/adjoint_physics/UseBremsstrahlung true
/adjoint_physics/UseCompton true
/adjoint_physics/UseMS true
/adjoint_physics/UsePEEffect true
/adjoint_physics/SetEminForAdjointModels 1. keV
/adjoint_physics/SetEmaxForAdjointModels {e_max} MeV
/run/initialize
/run/setCut 1.000e-02 mm
/adjoint/DefineExtSourceOnExtSurfaceOfAVolume Shielding
/adjoint/SetExtSourceEmax {e_max} MeV
/adjoint/DefineAdjSourceOnExtSurfaceOfAVolume SensitiveVolume
/adjoint/SetAdjSourceEmin 1. keV
/adjoint/SetAdjSourceEmax {e_max} MeV
/RMC01/analysis/SetFileSpectrumForAdjointSim {p} {spec_file} {omni:.6e}
/RMC01/analysis/SetExpectedPrecisionOfResults 1.
/run/verbose 0
/tracking/verbose 0
/adjoint/start_run {histories}
"""


SI_DENSITY_G_CM3 = 2.33


def run_geant4(g4_bin, particle, depth_mm, pts, histories, workdir,
               det_areal_g_cm2=0.1, det_lateral_mm=0.3, material="",
               det_sphere_radius_mm=None, shield_adds_detector=False):
    """Absorbed dose in the Si detector [rad].

    Two detector conventions, and they are not the same measurement:

    * `det_sphere_radius_mm=None` (default) — a thin Si BOX whose areal density
      matches SRTC's thin-detector response. Dose ~ dE/dx under charged-particle
      equilibrium, the convention SRTC's POINT detector and Shield2Dose both use.
    * `det_sphere_radius_mm=r` — a Si SPHERE of radius r, i.e. a genuine VOLUME
      detector: Geant4 scores edep/mass over it, so an electron that stops inside
      deposits its whole energy instead of a dE/dx sample. The matching SRTC areal
      is rho_Si * 4r/3 (a sphere's mean chord), set via SRTC_DET_AREAL_G_CM2.

    `shield_adds_detector` fixes a geometry mismatch that biases every comparison
    against a POINT detector. The SV is a daughter of the shield orb, so a
    detector of outer extent `d` inside an orb of radius `R` leaves only `R - d`
    of shield in front of it, while SRTC's point at the centre sees the full `R`.
    With it True the orb is grown to `R + d`, so both engines transport the same
    thickness. It matters most where the detector is a large fraction of the
    shield: a 1 mm SV sphere in a nominal 2 mm Al orb is transporting 1 mm, and
    reads 1.6x the dose for that reason alone, not because of its size.
    """
    spec = workdir / "adjoint_spectrum.dat"
    write_spectrum(pts, spec)
    omni = trapz_integral(pts)
    top = pts[-1][0] * 1.05
    e_max = max(top, 50.0 if particle == "proton" else 5.0)
    mac = workdir / "adjoint.mac"
    sv_r = det_sphere_radius_mm if det_sphere_radius_mm else 1.0
    if det_sphere_radius_mm:
        orb_mm = depth_mm + det_sphere_radius_mm if shield_adds_detector else depth_mm
    mac.write_text(g4_macro(particle, depth_mm, spec.name, omni, e_max, histories,
                            sv_radius_mm=sv_r))
    if det_sphere_radius_mm:
        if det_sphere_radius_mm >= orb_mm:
            print(f"  [skip] SV sphere r={det_sphere_radius_mm} mm does not fit "
                  f"inside a {orb_mm:.3f} mm shield orb", file=sys.stderr, flush=True)
            return (math.nan, math.nan)
        env = dict(os.environ, GEOMETRY="sphere", SHIELD_RADIUS_MM=str(orb_mm),
                   PARTICLE=particle, G4_TALLY_OUT="tally.json",
                   DET_GEOMETRY="sphere")
        env["SHIELD_MATERIAL"] = material
        subprocess.run([g4_bin, mac.name], cwd=workdir, env=env,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
        tally = workdir / "tally.json"
        if not tally.exists():
            return (math.nan, math.nan)
        d = json.loads(tally.read_text())["detectors"][0]
        return (float(d.get("dose", math.nan)), float(d.get("dose_unc", math.nan)))
    # Thin Si SLAB detector matching the SRTC/Shield2Dose areal density: a box whose
    # HALF-thickness gives areal = 2*hz*rho. A thin detector scores dose ∝ dE/dx (the
    # thin-detector / CPE convention S2D uses) instead of the sphere's stopping
    # over-count, so absolute doses become comparable, not just proportional.
    hz_mm = (det_areal_g_cm2 / SI_DENSITY_G_CM3) * 10.0 / 2.0   # cm→mm, half-thickness
    # The shield is a solid orb of radius `depth_mm` and the detector sits at its
    # centre, so the detector's FARTHEST CORNER has to be inside it. If it is not,
    # part of the adjoint source surface is generated in vacuum and the run reports
    # an unattenuated dose that looks like physics: an areal-matched W shield at
    # 0.54 g/cm² is only 0.280 mm of radius against a 0.428 mm corner, and read 62×
    # ALUMINIUM's dose rather than below it. Refuse rather than return that.
    corner_mm = math.sqrt(2.0 * det_lateral_mm ** 2 + hz_mm ** 2)
    orb_mm = depth_mm + corner_mm if shield_adds_detector else depth_mm
    if corner_mm >= orb_mm:
        print(f"  [skip] detector corner {corner_mm:.3f} mm does not fit inside a "
              f"{orb_mm:.3f} mm shield orb — shrink --det-lateral-mm or use a "
              f"thicker shield", file=sys.stderr, flush=True)
        return (math.nan, math.nan)
    env = dict(os.environ, GEOMETRY="sphere", SHIELD_RADIUS_MM=str(orb_mm),
               PARTICLE=particle, G4_TALLY_OUT="tally.json",
               DET_GEOMETRY="box",
               DET_HX_MM=str(det_lateral_mm), DET_HY_MM=str(det_lateral_mm),
               DET_HZ_MM=f"{hz_mm:.6f}")
    # Empty keeps the app's own default (its locally-defined "Aluminum"), so every
    # existing caller of this function is unchanged.
    env["SHIELD_MATERIAL"] = material
    subprocess.run([g4_bin, mac.name], cwd=workdir, env=env,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
    tally = workdir / "tally.json"
    if not tally.exists():
        return (math.nan, math.nan)
    d = json.loads(tally.read_text())["detectors"][0]
    return (float(d.get("dose", math.nan)), float(d.get("dose_unc", math.nan)))


# ----------------------------------------------------------------- SRTC side
def geant4_self_check(g4_bin, particle, shield_mm, fwd_histories):
    """Pre-check: certify the Geant4 adjoint METHOD against its own forward (same
    RMC01 binary + physics list) before trusting it as the SRTC reference. Returns the
    adj/fwd ratio (→1) or NaN. Reuses the validated sibling harness.

    The SV radius is derived from the shield rather than fixed. It used to be a flat
    3 mm, which for every shield ≤3 mm put a sensitive volume at least as big as its
    own mother volume: the Si daughter displaced the entire shield, so the check
    certified the adjoint method in a solid silicon ball. The tell was that the shield
    material stopped mattering — at 3 mm, Al and W agreed to 0.2%, and nested at
    0.5 mm they differ by 137×. A nesting SV is far more expensive for the FORWARD
    leg (a small target is exactly what adjoint exists to avoid), so this pre-check is
    now genuinely costly and its forward precision should be read, not assumed.
    """
    script = Path(__file__).with_name("compare_g4_forward_vs_adjoint.py")
    if not script.exists():
        return math.nan
    sv_mm = min(3.0, 0.4 * shield_mm)
    cmd = [sys.executable, str(script), "--g4-bin", str(g4_bin),
           "--particle", particle, "--shields-mm", f"{shield_mm:g}",
           "--fwd-histories", str(fwd_histories), "--adj-histories", "200000",
           "--sv-radius-mm", f"{sv_mm:g}", "--emin-mev", "0.05", "--emax-mev", "60"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    # Data row: shield_mm ... adj/fwd (last column).
    for line in r.stdout.splitlines():
        parts = line.split()
        if len(parts) == 7 and parts[0].replace(".", "", 1).isdigit():
            try:
                return float(parts[-1])
            except ValueError:
                pass
    return math.nan


def run_srtc_sweep(srtc_bin, export_dir, data_dir, depths, histories, out_dir):
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [str(srtc_bin), "compare-library-selection",
           "--libraries", "jendl5",
           "--export-dir", str(export_dir),
           "--data-dir", str(data_dir),
           "--output", str(out_dir),
           "--mc3d-histories", str(histories),
           "--depths-mm", ",".join(str(d) for d in depths)]
    print("srtc:", " ".join(cmd), flush=True)
    subprocess.run(cmd, cwd=REPO, check=True)


def parse_srtc_csv(path: Path):
    """depth_mm -> (jendl5_rad, shield2dose_rad)."""
    if not path.exists():
        return {}
    rows = [l for l in path.read_text().splitlines() if l and not l.startswith("#")]
    hdr = rows[0].split(",")
    di = hdr.index("depth_mm_al")
    s2 = hdr.index("shield2dose_rad")
    # Library dose column is "<libname>_rad" (e.g. jendl-5_rad) — first *_rad that
    # isn't the standard-error or Shield2Dose column.
    si = next(i for i, h in enumerate(hdr)
              if h.endswith("_rad") and h != "shield2dose_rad" and not h.endswith("_se_rad"))
    out = {}
    for r in rows[1:]:
        c = r.split(",")
        try:
            out[round(float(c[di]), 4)] = (float(c[si]), float(c[s2]))
        except (ValueError, IndexError):
            pass
    return out


# ----------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--export-dir", type=Path,
                    default=REPO / "test_spectrums/350x350x53_export")
    ap.add_argument("--data-dir", type=Path, default=REPO / "data/processed/jendl-5")
    ap.add_argument("--srtc-bin", type=Path, default=REPO / "target/release/srtc")
    ap.add_argument("--g4-bin", type=Path,
                    default=Path(os.environ.get("SRTC_G4_BIN", "")))
    ap.add_argument("--depths-mm", default="0.5,1,2,5,10")
    ap.add_argument("--mc3d-histories", type=int, default=100,
                    help="SRTC adjoint histories per energy bin")
    ap.add_argument("--g4-histories", type=int, default=40000)
    ap.add_argument("--det-areal-g-cm2", type=float, default=0.1,
                    help="G4 thin Si slab detector areal density (match SRTC/S2D; 0.1)")
    ap.add_argument("--output", type=Path,
                    default=REPO / "tests/comparisons/geant4_adjoint_compare")
    ap.add_argument("--skip-srtc", action="store_true",
                    help="reuse an existing SRTC sweep in --output/srtc")
    ap.add_argument("--no-self-check", action="store_true",
                    help="skip the Geant4 forward-vs-adjoint self-consistency pre-check")
    ap.add_argument("--self-check-fwd", type=int, default=3_000_000,
                    help="forward histories for the self-check (fast; larger = tighter)")
    args = ap.parse_args()

    depths = [float(x) for x in args.depths_mm.split(",")]
    if not args.g4_bin or not args.g4_bin.exists():
        sys.exit("SRTC_G4_BIN not set / not found — build exampleRMC01 and export it, "
                 "and source geant4.sh so it can run.")
    args.output.mkdir(parents=True, exist_ok=True)
    srtc_out = args.output / "srtc"

    # Pre-check: certify the Geant4 adjoint reproduces its own forward (method sanity)
    # before holding SRTC to it. A gate, not a hard fail.
    if not args.no_self_check:
        r = geant4_self_check(args.g4_bin, "proton", 1.0, args.self_check_fwd)
        if math.isfinite(r):
            flag = "OK" if abs(r - 1.0) < 0.1 else "WARN — Geant4 adjoint off its forward!"
            print(f"[self-check] Geant4 adj/fwd @1mm proton = {r:.3f}  [{flag}]", flush=True)
        else:
            print("[self-check] could not run (skipping); use --no-self-check to silence",
                  flush=True)

    # IRENE spectra: AP9 proton, AE9 electron.
    exp = args.export_dir
    stem = next(exp.glob("*.AE9.output_mean_fluenceIntv.txt")).name.split(".AE9")[0]
    species = {
        "proton":   (exp / f"{stem}.AP9.output_mean_fluenceIntv.txt", "library_compare_proton.csv"),
        "electron": (exp / f"{stem}.AE9.output_mean_fluenceIntv.txt", "library_compare_electron_primary.csv"),
    }
    spectra = {sp: parse_irene_fluence(f) for sp, (f, _) in species.items()}

    # SRTC sweep (or reuse).
    if not args.skip_srtc:
        run_srtc_sweep(args.srtc_bin, exp, args.data_dir, depths,
                       args.mc3d_histories, srtc_out)
    srtc = {sp: parse_srtc_csv(srtc_out / csv) for sp, (_, csv) in species.items()}

    # Geant4 per (species, depth) + merge.
    rows = []
    with tempfile.TemporaryDirectory() as td:
        wd = Path(td)
        for sp in ("proton", "electron"):
            pts = spectra[sp]
            for d in depths:
                g4_dose, g4_unc = run_geant4(str(args.g4_bin), sp, d, pts,
                                             args.g4_histories, wd,
                                             det_areal_g_cm2=args.det_areal_g_cm2)
                s_rad, s2d = srtc.get(sp, {}).get(round(d, 4), (math.nan, math.nan))
                rows.append(dict(species=sp, depth_mm=d, srtc_rad=s_rad,
                                 s2d_rad=s2d, g4_rad=g4_dose, g4_unc=g4_unc))
                print(f"  {sp:8s} {d:6.2f} mm  "
                      f"SRTC {s_rad:.3e}  G4 {g4_dose:.3e}  S2D {s2d:.3e}", flush=True)

    # Report table + CSV.
    def ratio(a, b):
        return a / b if (b and math.isfinite(a) and math.isfinite(b) and b != 0) else math.nan

    out_csv = args.output / "srtc_vs_geant4_adjoint.csv"
    with out_csv.open("w") as f:
        f.write("species,depth_mm,srtc_rad,geant4_rad,geant4_unc,shield2dose_rad,"
                "srtc_over_g4,s2d_over_g4\n")
        for r in rows:
            f.write("{species},{depth_mm},{srtc_rad:.6e},{g4_rad:.6e},{g4_unc:.6e},"
                    "{s2d_rad:.6e},{sog:.4f},{s2g:.4f}\n".format(
                        sog=ratio(r["srtc_rad"], r["g4_rad"]),
                        s2g=ratio(r["s2d_rad"], r["g4_rad"]), **r))

    print("\n=== SRTC vs Geant4 adjoint (absorbed dose in Si, Geant4 = reference) ===")
    print(f"{'species':9s}{'depth_mm':>9s}{'SRTC_rad':>13s}{'G4_rad':>13s}"
          f"{'S2D_rad':>13s}{'SRTC/G4':>9s}{'S2D/G4':>9s}")
    for r in rows:
        print(f"{r['species']:9s}{r['depth_mm']:9.2f}{r['srtc_rad']:13.3e}"
              f"{r['g4_rad']:13.3e}{r['s2d_rad']:13.3e}"
              f"{ratio(r['srtc_rad'], r['g4_rad']):9.3f}"
              f"{ratio(r['s2d_rad'], r['g4_rad']):9.3f}")
    print(f"\nwrote {out_csv}")

    # Optional plot.
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
        for ax, sp in zip(axes, ("proton", "electron")):
            rs = [r for r in rows if r["species"] == sp]
            ds = [r["depth_mm"] for r in rs]
            ax.plot(ds, [r["g4_rad"] for r in rs], "o-", label="Geant4 (ref)")
            ax.plot(ds, [r["srtc_rad"] for r in rs], "s--", label="SRTC adjoint")
            ax.plot(ds, [r["s2d_rad"] for r in rs], "^:", label="Shield2Dose")
            ax.set_yscale("log"); ax.set_xlabel("Al depth [mm]")
            ax.set_ylabel("dose in Si [rad/source]"); ax.set_title(sp)
            ax.legend(); ax.grid(True, which="both", alpha=0.3)
        fig.tight_layout()
        png = args.output / "srtc_vs_geant4_adjoint.png"
        fig.savefig(png, dpi=130)
        print(f"wrote {png}")
    except Exception as e:  # noqa: BLE001
        print(f"(plot skipped: {e})")


if __name__ == "__main__":
    main()
