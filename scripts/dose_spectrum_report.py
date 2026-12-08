#!/usr/bin/env python3
"""Dose-vs-depth and spectral-peak comparison for an Al sphere under AE9
trapped electrons / AP9 trapped protons.

Compares four things at each shield depth:
  - SRTC 1D forward MC       (`srtc dose-depth-curve`, run live)
  - SRTC 3D adjoint MC       (`srtc detector-report`, run live per depth)
  - Geant4 11.4              (static reference, geant4/sphere_dose/reference/)
  - Shield2Dose              (dose only, embedded in the Geant4 reference CSV)

Prints dose-vs-depth and primary-species spectral-peak (energy, value at peak)
tables to the terminal. See --help for options.

Example:
    python3 scripts/dose_spectrum_report.py
    python3 scripts/dose_spectrum_report.py --species ap9 --mc3d-histories 50000
"""
import argparse
import csv
import math
import os
import subprocess
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
AL_DENSITY_G_CM3 = 2.6989
AL_MATERIAL_ID = 182

SPECIES = {
    "ae9": {
        "label": "AE9 electron",
        "particle": "electron",
        "geant4_species_field": "e-",
        "spectrum_label": "Electron",
        "geant4_dir": os.path.join(ROOT, "geant4/sphere_dose/reference/ae9_electron"),
        "geant4_spectrum_txt": os.path.join(ROOT, "geant4/sphere_dose/spectra/ae9_electron.txt"),
        "irene_fluence": os.path.join(
            ROOT, "test_spectrums/350x350x53_export/350x350x53.AE9.output_mean_fluenceIntv.txt"
        ),
    },
    "ap9": {
        "label": "AP9 proton",
        "particle": "proton",
        "geant4_species_field": "proton",
        "spectrum_label": "Proton",
        "geant4_dir": os.path.join(ROOT, "geant4/sphere_dose/reference/ap9_proton"),
        "geant4_spectrum_txt": os.path.join(ROOT, "geant4/sphere_dose/spectra/ap9_proton.txt"),
        "irene_fluence": os.path.join(
            ROOT, "test_spectrums/350x350x53_export/350x350x53.AP9.output_mean_fluenceIntv.txt"
        ),
    },
}


def fmt_mm(depth_mm):
    if abs(depth_mm - round(depth_mm)) < 1e-9:
        return f"{int(round(depth_mm))}"
    return f"{depth_mm:g}".replace(".", "p")


def run(cmd, **kwargs):
    print(f"  $ {' '.join(str(c) for c in cmd)}", file=sys.stderr)
    subprocess.run(cmd, cwd=ROOT, check=True, **kwargs)


# --------------------------------------------------------------------------
# Geant4 static reference
# --------------------------------------------------------------------------

def read_geant4_dose_depth(path):
    out = {}
    with open(path) as f:
        for row in csv.DictReader(f):
            mm = float(row["shield_mm"])
            out[mm] = {
                "geant4_rad_day": float(row["geant4_rad_day"]),
                "shield2dose_rad_day": float(row["shield2dose_rad_day"]),
            }
    return out


def incident_fluence_integral(txt_path):
    """Trapezoid integral of the incident differential fluence [1/cm^2/day]."""
    pts = []
    with open(txt_path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            pts.append((float(parts[0]), float(parts[1])))
    return sum(0.5 * (f0 + f1) * (e1 - e0)
               for (e0, f0), (e1, f1) in zip(pts, pts[1:]))


# Geometry constants baked into geant4/sphere_dose/scripts/run_sweep.py.
G4_DET_DIVISOR = 10.0
G4_DET_MIN_MM = 0.1
G4_SOURCE_GAP_MM = 0.5
G4_FLUX_EMAX_MEV = 100.0  # FluxAccum overflow ceiling in sphere_dose.cc


def read_geant4_spectrum_peak(geant4_dir, depth_mm, species_field, phi_total):
    """Peak of the Geant4 degraded spectrum, converted to absolute differential
    flux [1/cm^2/MeV/day]:

        flux = (tracklen_cm / V_det) / dE * Phi_total * pi * R_s^2

    (track-length flux estimator over the Si detector sphere, normalized per
    source particle, times the cosine-sphere source fluence scale). The tally's
    last bin is an OVERFLOW bin — everything >= 100 MeV is clamped into it
    (sphere_dose.cc FluxAccum) — so it is excluded from the peak search.
    """
    path = os.path.join(geant4_dir, f"spectrum_{fmt_mm(depth_mm)}mm.csv")
    if not os.path.exists(path):
        return None
    det_r_cm = max(G4_DET_MIN_MM, depth_mm / G4_DET_DIVISOR) / 10.0
    v_det_cm3 = 4.0 / 3.0 * math.pi * det_r_cm ** 3
    rs_cm = (depth_mm + G4_SOURCE_GAP_MM) / 10.0
    scale = phi_total * math.pi * rs_cm ** 2
    best = None
    with open(path) as f:
        for row in csv.DictReader(f):
            if row["species"] != species_field:
                continue
            e_hi = float(row["e_hi_MeV"])
            if e_hi >= G4_FLUX_EMAX_MEV:
                continue  # overflow bin: holds the whole >=100 MeV tail
            e_lo = float(row["e_lo_MeV"])
            tl_cm = float(row["tracklen_mm_per_src"]) / 10.0
            flux = tl_cm / v_det_cm3 / (e_hi - e_lo) * scale
            if best is None or flux > best[1]:
                best = (float(row["e_mid_MeV"]), flux)
    return best


# --------------------------------------------------------------------------
# SRTC 1D forward MC (dose-depth-curve)
# --------------------------------------------------------------------------

def convert_geant4_spectrum_to_csv(txt_path, out_csv):
    rows = []
    with open(txt_path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            rows.append((float(parts[0]), float(parts[1])))
    with open(out_csv, "w") as f:
        f.write("energy_MeV,flux\n")
        for e, v in rows:
            f.write(f"{e:.6e},{v:.6e}\n")


def run_srtc_1d(srtc_bin, spectrum_csv, particle, depths_mm, data_dir,
                histories_per_bin, seed, out_csv):
    run([
        srtc_bin, "dose-depth-curve",
        "--spectrum-csv", spectrum_csv,
        "--particle", particle,
        "--material", "AL",
        "--density", str(AL_DENSITY_G_CM3),
        "--data-dir", data_dir,
        "--depths-mm", ",".join(f"{d:g}" for d in depths_mm),
        "--transport-geometry", "spherical_4pi",
        "--histories-per-bin", str(histories_per_bin),
        "--seed", str(seed),
        "--spectra",
        "--out", out_csv,
    ])


def parse_srtc_1d_csv(path, depths_mm, particle):
    with open(path) as f:
        lines = f.read().splitlines()

    dose_by_mm = {}
    i = 1  # skip header
    while i < len(lines) and lines[i].strip():
        parts = lines[i].split(",")
        dose_by_mm[float(parts[0])] = float(parts[1])
        i += 1

    spectra_by_mm = {}
    for line in lines[i:]:
        if not line.strip() or line.startswith("# SPECTRA"):
            continue
        depth_g_cm2, part, lo, hi, fluence = line.split(",")
        if part != particle:
            continue
        depth_g_cm2 = float(depth_g_cm2)
        mm = depth_g_cm2 / AL_DENSITY_G_CM3 * 10.0
        match = min(depths_mm, key=lambda d: abs(d - mm))
        if abs(match - mm) > 0.05:
            continue
        spectra_by_mm.setdefault(match, []).append((float(lo), float(hi), float(fluence)))

    peak_by_mm = {}
    for mm, bins in spectra_by_mm.items():
        lo, hi, fluence = max(bins, key=lambda b: b[2])
        peak_by_mm[mm] = (math.sqrt(lo * hi), fluence)

    return dose_by_mm, peak_by_mm


# --------------------------------------------------------------------------
# SRTC 3D adjoint MC (detector-report, one sphere geometry per depth)
# --------------------------------------------------------------------------

SPHERE_MCNP_TEMPLATE = """c Solid Al sphere, Si point detector at centre (auto-generated, {depth_mm} mm Al).
c regions: 0 = cavity (detector), 1 = Al shield, 2 = source shell, 3 = world (kill).
c surfaces
1 SO {r_inner:.6f}
2 SO {r_outer:.6f}
3 SO {r_kill:.6f}
c cells
10 0 -1 imp=1.0
20 {material_id} -{density:.6f} 1 -2 imp=1.0
25 0 2 -3 imp=1.0
30 0 3 imp=0.0
c detectors
FC1 TYPE POINT 0 0 0
"""

# Si detector: 0.01 cm thick, matching the 1D harness, `compare-shield2dose`,
# and the Geant4 reference detector scale. The detector-report default
# (1e-3 g/cm^2, ~4 um Si) inflates the soft-electron response ~1.35x because
# the stopper cap (min(dE/dx*areal, E)) never binds for a thin detector.
SI_DETECTOR_AREAL_G_CM2 = 2.33 * 0.01

REPORT_TOML_TEMPLATE = """# Auto-generated by scripts/dose_spectrum_report.py
mode = "adjoint"
workflow = "pure_adjoint"
n_histories = {n_histories}
output_path = "{output_path}"
geometry_path = "{geometry_path}"
xs_path = "{xs_path}"
source_path = "{xs_path}"

[weight]
region_importances = [1.0, 1.0, 1.0, 0.0]
detector_response_material = "silicon"
detector_areal_g_cm2 = {detector_areal_g_cm2}
weight_diagnostics = false
"""


def scaled_histories(particle, depth_mm, base):
    if particle != "electron":
        return base
    if depth_mm >= 100.0:
        return base * 20
    if depth_mm >= 10.0:
        return base * 10
    if depth_mm >= 1.0:
        return base * 4
    return base


def make_sphere_geometry(depth_mm, work_dir, tag):
    r_inner = 1.0e-4
    r_outer = r_inner + depth_mm / 10.0
    r_kill = r_outer + 50.0
    mcnp_path = os.path.join(work_dir, f"sphere_{tag}.mcnp")
    with open(mcnp_path, "w") as f:
        f.write(SPHERE_MCNP_TEMPLATE.format(
            depth_mm=depth_mm, r_inner=r_inner, r_outer=r_outer, r_kill=r_kill,
            material_id=AL_MATERIAL_ID, density=AL_DENSITY_G_CM3,
        ))
    return mcnp_path


def make_report_toml(mcnp_path, n_histories, data_dir, work_dir, tag):
    toml_path = os.path.join(work_dir, f"report_{tag}.toml")
    h5_path = os.path.join(work_dir, f"det_{tag}.h5")
    with open(toml_path, "w") as f:
        f.write(REPORT_TOML_TEMPLATE.format(
            n_histories=n_histories, output_path=h5_path,
            geometry_path=mcnp_path, xs_path=data_dir,
            detector_areal_g_cm2=SI_DETECTOR_AREAL_G_CM2,
        ))
    return toml_path


def run_detector_report(srtc_bin, config_toml, label, particle, fluence_path, seed, output_txt):
    run([
        srtc_bin, "detector-report",
        "--config", config_toml,
        "--source", f"{label}:{particle}:{fluence_path}",
        "--seed", str(seed),
        "--output", output_txt,
    ])


SPECIES_ORDER = ["proton", "electron", "neutron", "photon"]


def parse_detector_report(path, spectrum_label):
    with open(path) as f:
        lines = f.read().splitlines()

    total_dose = None
    spectrum = []
    section = None
    current_species = None
    for line in lines:
        stripped = line.strip()
        if stripped.startswith("#Detectors Total Dose:"):
            section = "total"
            continue
        if stripped.startswith("#Detector Dose By Source"):
            section = "by_source"
            continue
        if stripped.startswith("#Spectrum Results"):
            section = "spectra"
            continue
        if section == "total" and stripped.startswith("Det1,"):
            vals = [float(v) for v in stripped.split(",")[1:]]
            total_dose = dict(zip(SPECIES_ORDER, vals))
        elif section == "spectra":
            if stripped == f"{spectrum_label} Spectrum":
                current_species = spectrum_label
                continue
            if stripped.endswith("Spectrum"):
                current_species = None
                continue
            if current_species == spectrum_label and "," in stripped:
                e, v = stripped.split(",")
                spectrum.append((float(e), float(v)))

    peak = max(spectrum, key=lambda p: p[1]) if spectrum else None
    return total_dose, peak


# --------------------------------------------------------------------------
# Terminal tables
# --------------------------------------------------------------------------

def print_table(title, headers, rows):
    widths = [len(h) for h in headers]
    for row in rows:
        for i, cell in enumerate(row):
            widths[i] = max(widths[i], len(cell))
    print(f"\n{title}")
    print("-" * len(title))
    print("  ".join(h.rjust(widths[i]) for i, h in enumerate(headers)))
    print("  ".join("-" * w for w in widths))
    for row in rows:
        print("  ".join(cell.rjust(widths[i]) for i, cell in enumerate(row)))


def ratio_str(value, reference):
    if reference in (None, 0.0) or value is None or not math.isfinite(reference):
        return "n/a"
    return f"{value / reference:.2f}"


def fnum(x, fmt="{:.3e}"):
    return "n/a" if x is None else fmt.format(x)


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--species", choices=["ae9", "ap9", "both"], default="both",
                    help="Which source environment(s) to compare (default: both)")
    ap.add_argument("--srtc-bin", default=os.path.join(ROOT, "target/release/srtc"),
                    help="Path to the srtc binary (built with --features geometry_3d)")
    ap.add_argument("--data-dir", default=os.path.join(ROOT, "data/processed/jendl-5"),
                    help="Processed physics library directory")
    ap.add_argument("--depths-mm", default=None,
                    help="Comma-separated shield depths in mm; default = that "
                         "species' native Geant4 reference depths")
    ap.add_argument("--histories-per-bin", type=int, default=5000,
                    help="SRTC 1D forward MC histories per spectrum energy bin (default: 5000)")
    ap.add_argument("--mc3d-histories", type=int, default=20000,
                    help="Base SRTC 3D adjoint MC histories per depth; scales up "
                         "automatically for deep electron shields (default: 20000)")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--work-dir", default=os.path.join(ROOT, "tests/comparisons/dose_spectrum_report"),
                    help="Scratch directory for generated decks/CSVs")
    ap.add_argument("--skip-1d", action="store_true", help="Skip the SRTC 1D forward MC run")
    ap.add_argument("--skip-3d", action="store_true", help="Skip the SRTC 3D adjoint MC run")
    args = ap.parse_args()

    if not os.path.exists(args.srtc_bin):
        sys.exit(f"srtc binary not found at {args.srtc_bin} — "
                  f"build with: cargo build --release --features geometry_3d")

    os.makedirs(args.work_dir, exist_ok=True)

    species_keys = ["ae9", "ap9"] if args.species == "both" else [args.species]

    for key in species_keys:
        cfg = SPECIES[key]
        print(f"\n{'=' * 72}\n{cfg['label']}\n{'=' * 72}")

        g4_dose = read_geant4_dose_depth(os.path.join(cfg["geant4_dir"], "dose_depth.csv"))
        depths_mm = (
            sorted(float(d) for d in args.depths_mm.split(","))
            if args.depths_mm else sorted(g4_dose.keys())
        )

        # --skip-1d / --skip-3d suppress the MC re-run but still parse any
        # outputs a previous run left in the work dir (cheap table re-render).
        srtc1d_dose, srtc1d_peak = {}, {}
        out_csv = os.path.join(args.work_dir, f"{key}_srtc_1d.csv")
        if not args.skip_1d:
            src_csv = os.path.join(args.work_dir, f"{key}_source_spectrum.csv")
            convert_geant4_spectrum_to_csv(cfg["geant4_spectrum_txt"], src_csv)
            run_srtc_1d(args.srtc_bin, src_csv, cfg["particle"], depths_mm,
                        args.data_dir, args.histories_per_bin, args.seed, out_csv)
        if os.path.exists(out_csv):
            srtc1d_dose, srtc1d_peak = parse_srtc_1d_csv(out_csv, depths_mm, cfg["particle"])

        srtc3d_dose, srtc3d_peak = {}, {}
        for mm in depths_mm:
            tag = f"{key}_{fmt_mm(mm)}mm"
            out_txt = os.path.join(args.work_dir, f"det_{tag}.txt")
            if not args.skip_3d:
                mcnp_path = make_sphere_geometry(mm, args.work_dir, tag)
                n_hist = scaled_histories(cfg["particle"], mm, args.mc3d_histories)
                toml_path = make_report_toml(mcnp_path, n_hist, args.data_dir, args.work_dir, tag)
                run_detector_report(args.srtc_bin, toml_path, cfg["label"], cfg["particle"],
                                    cfg["irene_fluence"], args.seed, out_txt)
            if os.path.exists(out_txt):
                total_dose, peak = parse_detector_report(out_txt, cfg["spectrum_label"])
                if total_dose is not None:
                    srtc3d_dose[mm] = sum(total_dose.values())
                if peak is not None:
                    srtc3d_peak[mm] = peak

        dose_rows = []
        for mm in depths_mm:
            g4 = g4_dose.get(mm, {})
            g4_val = g4.get("geant4_rad_day")
            s2d_val = g4.get("shield2dose_rad_day")
            d1 = srtc1d_dose.get(mm)
            d3 = srtc3d_dose.get(mm)
            dose_rows.append([
                f"{mm:g}",
                fnum(d1), fnum(d3), fnum(g4_val), fnum(s2d_val),
                ratio_str(d1, g4_val), ratio_str(d3, g4_val), ratio_str(s2d_val, g4_val),
            ])
        print_table(
            f"Dose vs depth [rad/day] — {cfg['label']}",
            ["Al mm", "SRTC 1D", "SRTC 3D adj", "Geant4", "Shield2Dose",
             "1D/G4", "3D/G4", "S2D/G4"],
            dose_rows,
        )

        phi_total = incident_fluence_integral(cfg["geant4_spectrum_txt"])
        spec_rows = []
        for mm in depths_mm:
            g4_peak = read_geant4_spectrum_peak(
                cfg["geant4_dir"], mm, cfg["geant4_species_field"], phi_total)
            s1 = srtc1d_peak.get(mm)
            s3 = srtc3d_peak.get(mm)
            flux_ratio = (
                f"{g4_peak[1] / s1[1]:.2f}" if g4_peak and s1 and s1[1] > 0 else "n/a"
            )
            spec_rows.append([
                f"{mm:g}",
                fnum(g4_peak[0], "{:.4g}") if g4_peak else "n/a",
                fnum(g4_peak[1]) if g4_peak else "n/a",
                fnum(s1[0], "{:.4g}") if s1 else "n/a",
                fnum(s1[1]) if s1 else "n/a",
                flux_ratio,
                fnum(s3[0], "{:.4g}") if s3 else "n/a",
                fnum(s3[1]) if s3 else "n/a",
            ])
        print_table(
            f"Spectral peak, primary species ({cfg['particle']}) — {cfg['label']}\n"
            f"  Geant4 + SRTC 1D flux in [1/cm^2/MeV/day] (Geant4 tracklen converted; "
            f"overflow bin >=100 MeV excluded).\n"
            f"  Caveats: SRTC 1D tally floor is 0.1 MeV (peaks below that are invisible "
            f"to it); Geant4 tally ceiling is 100 MeV.\n"
            f"  SRTC-3D value = adjoint dose-contribution by source energy [rad/day per "
            f"group] — a different quantity, shown for shape only.",
            ["Al mm", "G4 peak E (MeV)", "G4 flux@pk", "1D peak E (MeV)", "1D flux@pk",
             "G4pk/1Dpk", "3D peak E (MeV)", "3D val"],
            spec_rows,
        )

    print(f"\nGenerated artifacts (decks, CSVs, detector-report text) under: {args.work_dir}")


if __name__ == "__main__":
    main()
