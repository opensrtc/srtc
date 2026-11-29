#!/usr/bin/env python3
"""Iron and tungsten: SRTC 1D forward vs OLTARIS vs Geant4, one input, one geometry.

Same method as `run_3way.py` (aluminium), on OLTARIS's solid-sphere cases
(test_spectrums/OLTARIS/{Fe,W}_solid_spheres): every radius OLTARIS published.

  Input     OLTARIS's own boundary proton flux (`li_flux.dat`, identical for every
            radius), fed unchanged to SRTC and Geant4; checked at 0 g/cm2.
  Geometry  OLTARIS transports straight-ahead along each ray, and every ray from
            the centre of a solid sphere sees the radius, so the centre point is
            a straight-ahead slab at areal depth rho*R for all three codes.
  Dose      thin silicon, sum Phi(E) S_Si(E) dE, from each code's PROTON
            spectrum at the centre (OLTARIS: `li_flux3D.dat`, particle 9 of 66).
            OLTARIS publishes no dose for these runs; the same fold of its
            aluminium spectra reproduces its published aluminium dose to 2-4%.

    python3 tests/comparisons/oltaris_3way/run_3way_spheres.py [--materials Fe,W]
"""
import argparse
import csv
import math
import os
import pathlib
import re
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_3way as base  # noqa: E402  (loglog, fold_si, stopping, G4 constants)

ROOT = base.ROOT
MATERIALS = {
    "Fe": {"rho": 7.874, "id": 271, "g4": "G4_Fe", "srtc": "FE"},
    "W": {"rho": 19.3, "id": 269, "g4": "G4_W", "srtc": "W"},
}
TARIS_PROTON = 8  # 0-based index into the 66-particle list


def taris_values(path):
    """All numeric tokens after the header comments."""
    out = []
    for line in open(path):
        s = line.strip()
        if not s or s.startswith("C"):
            continue
        for tok in s.split():
            try:
                out.append(float(tok))
            except ValueError:
                pass
    return out


def taris_energies(path):
    v = taris_values(path)
    i = v.index(100.0)  # "1 100" dimension line
    return v[i + 1:i + 101]


def taris_block(path, n_particles, idx):
    """Particle `idx` (0-based) of an n-particle 100-energy block."""
    v = taris_values(path)
    marker = [1.0, 100.0, 1.0, float(n_particles)]
    for k in range(len(v) - 3):
        if v[k:k + 4] == marker:
            data = v[k + 4:]
            return data[idx * 100:(idx + 1) * 100]
    raise SystemExit(f"no data block in {path}")


def cases(mat):
    out = []
    for d in sorted((ROOT / f"test_spectrums/OLTARIS/{mat}_solid_spheres").iterdir()):
        m = re.match(rf"{mat}_([0-9p.]+)mm", d.name)
        if m and (d / "LIGHT_ION_TRANSPORT/li_flux3D.dat").is_file():
            out.append((float(m.group(1).replace("p", ".")), d / "LIGHT_ION_TRANSPORT"))
    return sorted(out)


def stopping_range(mid):
    s = base.stopping(mid)

    def rng(e):
        n, lo, r = 400, 1e-3, 0.0
        for k in range(n):
            a = lo * (e / lo) ** (k / n)
            b = lo * (e / lo) ** ((k + 1) / n)
            r += (b - a) / s(math.sqrt(a * b))
        return r
    return rng


G4_LATERAL_MM = "10000"


def run(mat, work, g4_events, threads, hist):
    spec = MATERIALS[mat]
    rho = spec["rho"]
    cs = cases(mat)
    out = work / mat.lower()
    out.mkdir(parents=True, exist_ok=True)
    e = taris_energies(cs[0][1] / "li_flux.dat")
    f = taris_block(cs[0][1] / "li_flux.dat", 2, 1)
    boundary = [(x, y) for x, y in zip(e, f) if y > 0]
    with open(out / "boundary_proton.csv", "w") as fh:
        fh.write("energy_MeV,flux_per_cm2_MeV_day\n")
        for x, y in boundary:
            fh.write(f"{x:.7g},{y:.7e}\n")
    # ---- SRTC 1D forward, straight-ahead slab at rho*R
    radii = [r for r, _ in cs]
    depths_mm = ",".join(f"{max(r, 1e-5):.6g}" for r in [0.0] + radii)
    subprocess.run([str(ROOT / "target/release/srtc"), "dose-depth-curve",
                    "--spectrum-csv", str(out / "boundary_proton.csv"), "--particle", "proton",
                    "--material", spec["srtc"], "--density", str(rho),
                    "--data-dir", str(ROOT / "data/processed/jendl-5"),
                    "--detector-material", "SI", "--transport-geometry", "straight_ahead",
                    "--depths-mm", depths_mm, "--histories-per-bin", str(hist), "--seed", "1",
                    "--spectra", "--out", str(out / "srtc_curve.csv")], check=True)
    sr = {}
    sec = False
    for line in open(out / "srtc_curve.csv"):
        if line.startswith("# SPECTRA"):
            sec = True
            continue
        if sec and line.strip() and not line.startswith("#"):
            d, p, lo, hi, fl = line.strip().split(",")
            if p == "proton" and float(fl) > 0:
                sr.setdefault(round(float(d), 5), []).append((math.sqrt(float(lo) * float(hi)), float(fl)))
    sr_keys = sorted(sr)
    # ---- Geant4, normal-incidence pencil on a slab of the shield material
    env0 = dict(os.environ, GEOMETRY="box", DET_THICK_MM=str(base.G4_DET_MM), SLAB_LATERAL_MM=G4_LATERAL_MM, SOURCE_SAMPLING="loguniform",
                PARTICLE="proton", PHYSLIST="FTFP_BERT_EMZ", SPEC_EMAX_MEV="10000", SPEC_NBINS="128",
                G4FORCENUMBEROFTHREADS=str(threads), N_EVENTS=str(g4_events),
                SHIELD_MATERIAL=spec["g4"])
    rows, spectra = [], []
    for i, r in enumerate([0.0] + radii):
        depth = r / 10.0 * rho
        # The full boundary spectrum at every depth, sampled log-uniformly with
        # weights (SOURCE_SAMPLING=loguniform), on a 10 m wide slab: an earlier
        # version launched only protons that could range through 0.9x the depth
        # on a 200 mm slab, which drops the secondaries of every lower-energy
        # primary and lets the rest leak sideways (Al 100 g/cm2: 0.91 vs 0.98).
        emin = 0.0
        src = [(x, y) for x, y in boundary if x >= emin]
        if emin > boundary[0][0]:
            src = [(emin, base.loglog(boundary, emin))] + src
        tag = f"{r:g}".replace(".", "p")
        sp = out / f"g4_input_{tag}.txt"
        with open(sp, "w") as fh:
            fh.write(f"# OLTARIS {mat} boundary protons above {emin:.4g} MeV\n")
            for x, y in src:
                fh.write(f"{x:.7g}\t{y:.7e}\n")
        env = dict(env0, SHIELD_THICK_MM=f"{max(r, 1e-4):.6g}", SPECTRUM_FILE=str(sp),
                   SEED=str(i + 1), SPECTRUM_OUT=str(out / f"g4_spectrum_{tag}.csv"))
        log = subprocess.run([str(base.G4_APP)], env=env, capture_output=True, text=True).stdout
        phi = float([l for l in log.splitlines() if l.startswith("SPECTRUM")][0].split("=")[1])
        g4 = []
        for row in csv.DictReader(open(out / f"g4_spectrum_{tag}.csv")):
            if row["species"] != "proton":
                continue
            lo_, hi_ = float(row["e_lo_MeV"]), float(row["e_hi_MeV"])
            v = float(row["tracklen_mm_per_src"]) / base.G4_DET_MM * phi / (hi_ - lo_)
            if v > 0:
                g4.append((math.sqrt(lo_ * hi_), v))
        # ---- OLTARIS
        if r == 0.0:
            olt = boundary
        else:
            path = dict(cs)[r] / "li_flux3D.dat"
            olt = [(x, y) for x, y in zip(taris_energies(path), taris_block(path, 66, TARIS_PROTON)) if y > 0]
        s = sr[sr_keys[i]]

        def med(spec_):
            v = sorted(fl / base.loglog(olt, x) for x, fl in spec_ if 0.15 <= x <= 1000 and base.loglog(olt, x) > 0)
            return v[len(v) // 2] if v else float("nan")
        od = base.fold_si(olt)
        rows.append({"material": mat, "radius_mm": r, "depth_g_cm2": depth,
                     "oltaris_fold_rad_day": od, "srtc_fold_rad_day": base.fold_si(s),
                     "geant4_fold_rad_day": base.fold_si(g4),
                     "srtc_spectrum_median_ratio": med(s), "geant4_spectrum_median_ratio": med(g4),
                     "geant4_proton_cut_mev": emin})
        for code, data in (("oltaris", olt), ("srtc_1d", s), ("geant4", g4)):
            for x, y in data:
                spectra.append([mat, r, depth, code, x, y])
        print(f"[{mat}] R {r:>6g} mm ({depth:.3g} g/cm2): OLTARIS {od:.4g} rad/day, "
              f"SRTC/OLT {base.fold_si(s) / od:.3f}, G4/OLT {base.fold_si(g4) / od:.3f}", flush=True)
    return rows, spectra


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--materials", default="Fe,W")
    ap.add_argument("--work", default=str(HERE / "work"))
    ap.add_argument("--g4-events", type=int, default=4_000_000)
    ap.add_argument("--g4-threads", type=int, default=48)
    ap.add_argument("--srtc-histories", type=int, default=20000)
    a = ap.parse_args()
    allrows, allspec = [], []
    for m in a.materials.split(","):
        r, s = run(m, pathlib.Path(a.work), a.g4_events, a.g4_threads, a.srtc_histories)
        allrows += r
        allspec += s
    with open(HERE / "comparison_spheres.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(allrows[0]))
        w.writeheader()
        w.writerows(allrows)
    with open(HERE / "spectra_spheres.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["material", "radius_mm", "depth_g_cm2", "code", "energy_MeV", "flux_per_cm2_MeV_day"])
        w.writerows(allspec)


if __name__ == "__main__":
    main()
