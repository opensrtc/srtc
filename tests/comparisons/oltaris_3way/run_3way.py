#!/usr/bin/env python3
"""SRTC 1D forward vs OLTARIS vs Geant4 on ONE input and ONE geometry.

Input: OLTARIS's own 350 km x 53 deg trapped-proton spectrum at 0 g/cm2
(test_spectrums/350kmx350kmx53deg_proton_0gcm2.csv), fed unchanged to all
three codes. Geometry: OLTARIS's convention, straight-ahead through an Al slab
(SRTC `straight_ahead`; Geant4 normal-incidence pencil on a 10 m wide slab, track
length in a 0.1 um Si plane behind it).

Steps
  1. Source check at 0 g/cm2: each code's transported spectrum against the
     OLTARIS input table (equivalence of source sampling).
  2. Transmitted proton spectra at OLTARIS's ten depths, 0.1-100 g/cm2.
  3. Dose: every code's spectrum folded with ONE thin-silicon response,
     D = sum Phi(E) S_Si(E) dE (the convention OLTARIS reports; its own
     0 g/cm2 dose is reproduced to 4% this way), plus OLTARIS's dose-vs-depth.

Geant4 launches the FULL input spectrum at every depth, sampled log-uniformly
with weights (SOURCE_SAMPLING=loguniform), so every energy and its secondaries
are present. An earlier version launched only protons whose CSDA range exceeded
0.9 x depth on a 200 mm slab; that dropped the secondaries of the excluded
protons and let the rest leak sideways, biasing Geant4 low at depth
(0.91 instead of 0.98 of OLTARIS at 100 g/cm2).

    python3 tests/comparisons/oltaris_3way/run_3way.py [--steps g4,srtc,compare]
"""
import argparse
import csv
import json
import math
import os
import pathlib
import subprocess

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
OLT_DIR = ROOT / "test_spectrums"
OLT_INPUT = OLT_DIR / "350kmx350kmx53deg_proton_0gcm2.csv"
OLT_DOSE = OLT_DIR / "350x350x53deg_Dose_vs_Depth.csv"
DEPTHS = [0.1, 0.3, 0.5, 1.0, 3.0, 5.0, 10.0, 20.0, 50.0, 100.0]  # g/cm2, OLTARIS spectrum files
AL_RHO = 2.6989
G4_APP = ROOT / "geant4/sphere_dose/build/sphere_dose"
G4_DET_MM = 1.0e-4
STOP = ROOT / "data/reference/stopping/materials.csv"


def olt_tag(d):
    return f"{d:g}".replace(".", "p") if d != int(d) else f"{int(d)}p0"


def read_olt_spectrum(path):
    rows = []
    for line in open(path, encoding="utf-8-sig"):
        p = line.strip().split(",")
        try:
            e, f = float(p[0]), float(p[1])
        except (ValueError, IndexError):
            continue
        if f > 0:
            rows.append((e, f))
    return rows


def loglog(rows, e):
    for (e0, f0), (e1, f1) in zip(rows, rows[1:]):
        if e0 <= e <= e1:
            t = math.log(e / e0) / math.log(e1 / e0)
            return math.exp(math.log(f0) + t * math.log(f1 / f0))
    return 0.0


def stopping(mid):
    c = [(float(r["energy_mev"]), float(r["dedx_mev_cm2_g"]))
         for r in csv.DictReader(open(STOP)) if r["particle"] == "proton" and int(r["material_id"]) == mid]
    return lambda e: loglog(c, e)


S_SI = stopping(88)
S_AL = stopping(182)


def csda_range_al(e):
    """CSDA range in Al [g/cm2] by integrating 1/S on a log grid."""
    n, lo, r = 400, 1e-3, 0.0
    for k in range(n):
        a = lo * (e / lo) ** (k / n)
        b = lo * (e / lo) ** ((k + 1) / n)
        m = math.sqrt(a * b)
        r += (b - a) / S_AL(m)
    return r


def emin_for_depth(d):
    lo, hi = 0.1, 2000.0
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        if csda_range_al(mid) < 0.9 * d:
            lo = mid
        else:
            hi = mid
    return lo


def fold_si(spec):
    """Thin-Si dose [rad/day] from a differential spectrum [(E, phi/MeV)]."""
    tot = 0.0
    for (e0, f0), (e1, f1) in zip(spec, spec[1:]):
        if f0 <= 0 or f1 <= 0:
            continue
        for k in range(20):
            a = e0 * (e1 / e0) ** (k / 20)
            b = e0 * (e1 / e0) ** ((k + 1) / 20)
            m = math.sqrt(a * b)
            t = math.log(m / e0) / math.log(e1 / e0)
            f = math.exp(math.log(f0) + t * math.log(f1 / f0))
            tot += f * S_SI(m) * (b - a)
    return tot * 1.602176634e-8


# ----------------------------------------------------------------- Geant4
def run_g4(out, events, threads):
    out.mkdir(parents=True, exist_ok=True)
    base = read_olt_spectrum(OLT_INPUT)
    env0 = dict(os.environ, GEOMETRY="box", DET_THICK_MM=str(G4_DET_MM), SLAB_LATERAL_MM="10000", SOURCE_SAMPLING="loguniform",
                PARTICLE="proton", PHYSLIST="FTFP_BERT_EMZ", SPEC_EMAX_MEV="10000", SPEC_NBINS="128",
                G4FORCENUMBEROFTHREADS=str(threads), N_EVENTS=str(events))
    for d in [0.0] + DEPTHS:
        tag = olt_tag(d) if d else "0"
        # Full input at every depth, weighted log-uniform source, 10 m slab (see
        # run_3way_spheres.py: the old range cut biased Geant4 low at depth).
        emin = 0.0
        rows = [(e, f) for e, f in base if e >= emin]
        if emin > base[0][0]:
            rows = [(emin, loglog(base, emin))] + rows
        sp = out / f"input_{tag}.txt"
        with open(sp, "w") as fh:
            fh.write(f"# OLTARIS 350 km input, full range, weighted log-uniform source, {d} g/cm2\n")
            for e, f in rows:
                fh.write(f"{e:.7g}\t{f:.7e}\n")
        mm = max(d / AL_RHO * 10.0, 1.0e-4)
        env = dict(env0, SHIELD_THICK_MM=f"{mm:.6g}", SPECTRUM_FILE=str(sp), SEED=str(int(d * 10) + 1),
                   SPECTRUM_OUT=str(out / f"spectrum_{tag}.csv"))
        log = subprocess.run([str(G4_APP)], env=env, capture_output=True, text=True).stdout
        phi = float([l for l in log.splitlines() if l.startswith("SPECTRUM")][0].split("=")[1])
        (out / f"phi_{tag}.txt").write_text(f"{phi}\n{emin}\n")
        print(f"[geant4] {d:>6} g/cm2: {mm:.4g} mm Al, protons > {emin:.3g} MeV, phi {phi:.4g}", flush=True)


def g4_spectrum(out, d):
    tag = olt_tag(d) if d else "0"
    phi = float((out / f"phi_{tag}.txt").read_text().split()[0])
    spec = []
    for r in csv.DictReader(open(out / f"spectrum_{tag}.csv")):
        if r["species"] != "proton":
            continue
        lo, hi = float(r["e_lo_MeV"]), float(r["e_hi_MeV"])
        v = float(r["tracklen_mm_per_src"]) / G4_DET_MM * phi / (hi - lo)
        spec.append((math.sqrt(lo * hi), v))
    return [s for s in spec if s[1] > 0]


# ------------------------------------------------------------------- SRTC
def run_srtc(out, hist):
    out.mkdir(parents=True, exist_ok=True)
    depths_mm = ",".join(f"{max(d, 1e-5) / AL_RHO * 10:.6g}" for d in [0.0] + DEPTHS)
    subprocess.run([str(ROOT / "target/release/srtc"), "dose-depth-curve",
                    "--spectrum-csv", str(OLT_INPUT), "--particle", "proton",
                    "--material", "AL", "--density", str(AL_RHO),
                    "--data-dir", str(ROOT / "data/processed/jendl-5"),
                    "--detector-material", "SI", "--transport-geometry", "straight_ahead",
                    "--depths-mm", depths_mm, "--histories-per-bin", str(hist), "--seed", "1",
                    "--spectra", "--out", str(out / "srtc_curve.csv")], check=True)


def srtc_spectra(out):
    per = {}
    sec = False
    for line in open(out / "srtc_curve.csv"):
        if line.startswith("# SPECTRA"):
            sec = True
            continue
        if sec and line.strip() and not line.startswith("#"):
            d, p, lo, hi, f = line.strip().split(",")
            if p != "proton":
                continue
            lo, hi, f = float(lo), float(hi), float(f)
            # The SPECTRA section's fluence is already differential (per MeV):
            # at 0 g/cm2 it reproduces the OLTARIS input table value for value.
            per.setdefault(round(float(d), 4), []).append((math.sqrt(lo * hi), f))
    return {k: [s for s in v if s[1] > 0] for k, v in per.items()}


# ---------------------------------------------------------------- compare
def compare(g4dir, srdir):
    olt_dose = {}
    for line in open(OLT_DOSE, encoding="utf-8-sig"):
        p = line.strip().split(",")
        try:
            olt_dose[round(float(p[0]), 4)] = float(p[1]) * 0.1  # mGy -> rad
        except (ValueError, IndexError):
            pass
    sr = srtc_spectra(srdir)
    keys = sorted(sr)
    rows = []
    for i, d in enumerate([0.0] + DEPTHS):
        olt = read_olt_spectrum(OLT_INPUT if d == 0 else OLT_DIR / f"350kmx350kmx53deg_proton_{olt_tag(d)}gcm2.csv")
        g4 = g4_spectrum(g4dir, d)
        s = sr[keys[i]]
        emin = float((g4dir / f"phi_{olt_tag(d) if d else '0'}.txt").read_text().split()[1])

        def ratio_band(spec, lo, hi):
            v = [f / loglog(olt, e) for e, f in spec if lo <= e <= hi and loglog(olt, e) > 0]
            v.sort()
            return v[len(v) // 2] if v else float("nan")
        band_lo = 0.15
        rows.append({
            "depth_g_cm2": d,
            "oltaris_dose_file_rad_day": olt_dose.get(round(d, 4), float("nan")),
            "oltaris_fold_rad_day": fold_si(olt),
            "srtc_fold_rad_day": fold_si(s),
            "geant4_fold_rad_day": fold_si(g4),
            "srtc_spectrum_median_ratio": ratio_band(s, band_lo, 1000.0),
            "geant4_spectrum_median_ratio": ratio_band(g4, band_lo, 1000.0),
            "geant4_proton_cut_mev": emin,
        })
    with open(HERE / "comparison.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
    # Per-depth spectra, all three, for plotting.
    with open(HERE / "spectra.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["depth_g_cm2", "code", "energy_MeV", "flux_per_cm2_MeV_day"])
        for i, d in enumerate([0.0] + DEPTHS):
            olt = read_olt_spectrum(OLT_INPUT if d == 0 else OLT_DIR / f"350kmx350kmx53deg_proton_{olt_tag(d)}gcm2.csv")
            for e, f in olt:
                w.writerow([d, "oltaris", e, f])
            for e, f in sr[keys[i]]:
                w.writerow([d, "srtc_1d", e, f])
            for e, f in g4_spectrum(g4dir, d):
                w.writerow([d, "geant4", e, f])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--steps", default="g4,srtc,compare")
    ap.add_argument("--work", default=str(HERE / "work"))
    ap.add_argument("--g4-events", type=int, default=4_000_000)
    ap.add_argument("--g4-threads", type=int, default=48)
    ap.add_argument("--srtc-histories", type=int, default=20000)
    a = ap.parse_args()
    work = pathlib.Path(a.work)
    steps = set(a.steps.split(","))
    if "g4" in steps:
        run_g4(work / "geant4", a.g4_events, a.g4_threads)
    if "srtc" in steps:
        run_srtc(work / "srtc", a.srtc_histories)
    if "compare" in steps:
        compare(work / "geant4", work / "srtc")


if __name__ == "__main__":
    main()
