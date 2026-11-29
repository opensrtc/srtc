#!/usr/bin/env python3
"""Geant4 forward-vs-adjoint SELF-CONSISTENCY check for the RMC01 adjoint app.

Both modes are the SAME binary (`SRTC_G4_BIN` / exampleRMC01) with the SAME
`G4AdjointPhysicsList`, so this isolates the adjoint *method* (does the reverse MC
reproduce the forward MC?) rather than any physics-list difference. It certifies — or
bounds the error of — the Geant4 adjoint before it is used as the SRTC reference.

For each shield thickness it runs, on a solid shield sphere with a central Si detector
(aluminium unless `--shield-material` names another; `--shields-g-cm2` gives the
thicknesses in areal density so two materials get the same amount of shielding):
  - FORWARD  : GPS surface source on a sphere of radius `R_s`, cosine (Lambertian)
               inward, matched energy spectrum -> `/run/beamOn`; scores edep directly.
               Reports "edep per event [MeV]" = edep per emitted source particle.
  - ADJOINT  : same spectrum via SetPowerLawPrimSpectrumForAdjointSim -> `/adjoint/
               start_run`; reports "normalised edep [MeV]" = edep per unit fluence.

An isotropic cosine surface source of N particles on a sphere of radius R_s gives a
uniform interior fluence Phi = N/(pi R_s^2), so
    forward edep per unit fluence = (edep per event) * pi * R_s^2 ,
which should equal the adjoint normalised edep. The self-consistency metric is the
ratio of the two -> 1 (within the forward statistics).

Prereqs: source geant4.sh; export SRTC_G4_BIN. Forward is expensive (rare central-SV
hits) — that's exactly why adjoint exists; use thin shields / more histories / a larger
SV for the check.
"""
import argparse
import math
import os
import re
import subprocess
import tempfile
from pathlib import Path

R_S_CM = 3.0  # GPS source-sphere radius (encloses the shield; smaller = better fwd stats)


def macro(mode, particle, shield_mm, histories, sv_radius_mm, e_min_mev, e_max_mev):
    p = {"electron": "e-", "photon": "gamma", "proton": "proton"}[particle]
    gps = {"e-": "e-", "gamma": "gamma", "proton": "proton"}[p]
    use_pi = "true" if particle == "proton" else "false"
    head = f"""/RMC01/geometry/SetSensitiveVolumeHeight 1. mm
/RMC01/geometry/SetSensitiveVolumeRadius {sv_radius_mm} mm
/RMC01/geometry/SetShieldingThickness {shield_mm} mm
/adjoint_physics/UseProtonIonisation {use_pi}
/adjoint_physics/UseGammaConversion false
/adjoint_physics/SetEminForAdjointModels {e_min_mev} MeV
/adjoint_physics/SetEmaxForAdjointModels {e_max_mev} MeV
/run/initialize
/run/setCut 1.000e-02 mm
/RMC01/analysis/SetExpectedPrecisionOfResults 0.5
"""
    if mode == "forward":
        return head + f"""/gps/particle {gps}
/gps/pos/type Surface
/gps/pos/shape Sphere
/gps/pos/radius {R_S_CM:.4f} cm
/gps/pos/centre 0 0 0 cm
/gps/ene/type Pow
/gps/ene/alpha -1.
/gps/ene/min {e_min_mev} MeV
/gps/ene/max {e_max_mev} MeV
/gps/ang/type cos
/run/verbose 0
/tracking/verbose 0
/run/beamOn {histories}
"""
    return head + f"""/adjoint/DefineExtSourceOnExtSurfaceOfAVolume Shielding
/adjoint/SetExtSourceEmax {e_max_mev} MeV
/adjoint/DefineAdjSourceOnExtSurfaceOfAVolume SensitiveVolume
/adjoint/SetAdjSourceEmin {e_min_mev} MeV
/adjoint/SetAdjSourceEmax {e_max_mev} MeV
/RMC01/analysis/SetPowerLawPrimSpectrumForAdjointSim {p} 1. cm-2 1. {e_min_mev} {e_max_mev} MeV
/run/verbose 0
/tracking/verbose 0
/adjoint/start_run {histories}
"""


# NIST densities [g/cm^3] for the shield materials this harness can areal-match.
# Only used to convert an areal density to a thickness for --shields-g-cm2; the
# app is the authority on what it actually builds and echoes the name it chose.
# "" is the app's own default, the locally-defined "Aluminum" at 2.700.
DENSITY_G_CM3 = {"": 2.700, "G4_Al": 2.699, "G4_Fe": 7.874, "G4_Cu": 8.96,
                 "G4_W": 19.3, "G4_POLYETHYLENE": 0.94}


def run(g4_bin, mode, particle, shield_mm, histories, sv_mm, emin, emax, wd,
        material=""):
    mac = wd / f"{mode}.mac"
    mac.write_text(macro(mode, particle, shield_mm, histories, sv_mm, emin, emax))
    env = dict(os.environ, GEOMETRY="sphere", SHIELD_RADIUS_MM=str(shield_mm),
               PARTICLE=particle)
    # Both legs are the same binary and the same geometry code, so one variable
    # moves both: the self-check stays a check of the METHOD, not of a material
    # mismatch between the two modes.
    env["SHIELD_MATERIAL"] = material
    r = subprocess.run([g4_bin, mac.name], cwd=wd, env=env,
                       capture_output=True, text=True)
    txt = r.stdout + r.stderr
    key = "edep per event" if mode == "forward" else "normalised edep"
    m = re.search(rf"{key} \[MeV\] = ([0-9.eE+-]+)", txt)
    e = re.search(r"precision\[MeV\] = ([0-9.eE+-]+)", txt)
    val = float(m.group(1)) if m else math.nan
    err = float(e.group(1)) if e else math.nan
    return val, err


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--g4-bin", default=os.environ.get("SRTC_G4_BIN", ""))
    ap.add_argument("--particle", default="proton", choices=["proton", "electron"])
    ap.add_argument("--shields-mm", default="1,2,5")
    ap.add_argument("--fwd-histories", type=int, default=20_000_000)
    ap.add_argument("--adj-histories", type=int, default=200_000)
    ap.add_argument("--sv-radius-mm", type=float, default=3.0,
                    help="larger SV -> more forward hits (both modes use it)")
    ap.add_argument("--emin-mev", type=float, default=0.05)
    ap.add_argument("--emax-mev", type=float, default=100.0)
    ap.add_argument("--shield-material", default="",
                    help="NIST name (G4_Al, G4_Fe, G4_Cu, G4_W, G4_POLYETHYLENE); "
                         "empty = the app's own Aluminum default")
    ap.add_argument("--shields-g-cm2", default="",
                    help="areal densities instead of --shields-mm, so a run in one "
                         "material is the same amount of shielding as in another")
    args = ap.parse_args()
    if not args.g4_bin or not Path(args.g4_bin).exists():
        raise SystemExit("set SRTC_G4_BIN (and source geant4.sh)")

    factor = math.pi * R_S_CM ** 2  # cm^2 : edep/event -> edep per unit fluence
    mat = args.shield_material
    if args.shields_g_cm2:
        if mat not in DENSITY_G_CM3:
            raise SystemExit(f"no density known for {mat!r}; use --shields-mm")
        rho = DENSITY_G_CM3[mat]
        shields = [10.0 * float(x) / rho for x in args.shields_g_cm2.split(",")]
    else:
        shields = [float(x) for x in args.shields_mm.split(",")]
    print(f"# Geant4 forward-vs-adjoint self-consistency ({args.particle}, "
          f"E {args.emin_mev}-{args.emax_mev} MeV, Pow a=-1, SV r={args.sv_radius_mm} mm)")
    print(f"# shield material: {mat or 'Aluminum (app default)'}"
          + (f"  rho={DENSITY_G_CM3[mat]} g/cm3" if args.shields_g_cm2 else ""))
    print(f"# fluence factor pi*R_s^2 = {factor:.3f} cm^2 (R_s={R_S_CM} cm)")
    print(f"{'shield_mm':>9} {'g/cm2':>7} {'fwd/evt':>12} {'fwd*fac':>12} {'fwd_err%':>9} "
          f"{'adjoint':>12} {'adj_err%':>9} {'adj/fwd':>9}")
    with tempfile.TemporaryDirectory() as td:
        wd = Path(td)
        for t in shields:
            # The Si sensitive volume is placed as a DAUGHTER of the shield orb
            # (RMC01DetectorConstruction: G4PVPlacement(..., logicShield, ...)) with
            # no overlap check, so an SV at least as large as the shield silently
            # replaces every bit of shield material with silicon. The run still
            # completes and the forward and adjoint legs still agree with each
            # other -- it certifies the METHOD in a solid silicon ball and says
            # nothing about the shielded geometry. The tell is that the shield
            # material stops mattering: at 3 mm with --sv-radius-mm 3, Al and W
            # agree to 0.2%; nested at 0.5 mm they differ by 137x.
            if args.sv_radius_mm >= t:
                print(f"{t:9.3f} {'':7} SKIP: SV radius {args.sv_radius_mm} mm >= "
                      f"shield {t:g} mm — the SV would displace the whole shield",
                      flush=True)
                continue
            fv, fe = run(args.g4_bin, "forward", args.particle, t,
                         args.fwd_histories, args.sv_radius_mm, args.emin_mev,
                         args.emax_mev, wd, mat)
            av, ae = run(args.g4_bin, "adjoint", args.particle, t,
                         args.adj_histories, args.sv_radius_mm, args.emin_mev,
                         args.emax_mev, wd, mat)
            fwd_norm = fv * factor
            fpct = 100 * fe / fv if fv else math.nan
            apct = 100 * ae / av if av else math.nan
            ratio = av / fwd_norm if fwd_norm else math.nan
            areal = t * DENSITY_G_CM3.get(mat, float("nan")) / 10.0
            print(f"{t:9.3f} {areal:7.3f} {fv:12.4e} {fwd_norm:12.4e} {fpct:9.2f} "
                  f"{av:12.4e} {apct:9.2f} {ratio:9.3f}", flush=True)
    print("\nadj/fwd -> 1 (within forward stats) certifies the Geant4 adjoint method.")


if __name__ == "__main__":
    main()
