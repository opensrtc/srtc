#!/usr/bin/env python3
"""Parallel high-statistics sweep of the Geant4 sphere_dose reference.

Same physics/normalization as run_sweep.py, but each shield depth's events are
split into independent seed chunks and ALL chunks (across every depth) are run
through a pool of `--jobs` workers, so the 96-core box is used and deep shields
(where penetrating/brem fluence is rare) can afford far more histories.

Per depth: total_events = events * min(cap, max(1, r/2)); split into ceil(total/
chunk) chunks with distinct seeds. Chunk edep + n are summed before computing
dose, which is exact (dose is linear in edep and 1/n).
"""
import argparse
import math
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

MEV_PER_G_TO_RAD = 1.602176634e-8
PI = 3.141592653589793
DEFAULT_THICK = [0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.5, 2, 3, 4, 8, 10, 15, 20, 30, 40, 50]


def run_chunk(app, env):
    e = dict(os.environ)
    e.update({k: str(v) for k, v in env.items()})
    out = subprocess.run([app], env=e, capture_output=True, text=True).stdout
    phi, res = None, {}
    for line in out.splitlines():
        if line.startswith("SPECTRUM"):
            phi = float(re.search(r"phi_total_per_cm2=([0-9.eE+\-]+)", line).group(1))
        elif line.startswith("RESULT"):
            for k, v in re.findall(r"(\w+)=([0-9.eE+\-]+)", line):
                res[k] = float(v)
    return phi, res


def parse_irene_dose(path):
    txt = open(path).read()
    m = re.search(r"Shielding depths \(mm\):\s*([0-9.eE+\-\s]+)", txt)
    if not m:
        m = re.search(r"depths \(mm\):\s*([0-9.eE+\-\s]+)", txt, re.I)
    depths = [float(x) for x in m.group(1).split()] if m else []
    rows = [l for l in txt.splitlines() if l and not l.startswith("#")]
    vals = [float(x) for x in rows[-1].split(",")]
    doses = vals[4:4 + len(depths)]
    return dict(zip(depths, doses))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--app", default="build/sphere_dose")
    ap.add_argument("--particle", default="e-")
    ap.add_argument("--spectrum", required=True)
    ap.add_argument("--events", type=int, default=10_000_000,
                    help="base events per depth (before depth scaling)")
    ap.add_argument("--events-depth-cap", type=float, default=20.0)
    ap.add_argument("--chunk-events", type=int, default=5_000_000)
    ap.add_argument("--jobs", type=int, default=80)
    ap.add_argument("--physlist", default="FTFP_BERT_EMZ")
    ap.add_argument("--det-divisor", type=float, default=10.0)
    ap.add_argument("--det-min-mm", type=float, default=0.1,
                    help="floor on the detector radius max(det_min, r/det_divisor)")
    ap.add_argument("--material", default="G4_Al",
                    help="NIST shield material (SHIELD_MATERIAL), e.g. G4_Fe, G4_W")
    ap.add_argument("--geometry", default="sphere", choices=["sphere", "shell"],
                    help="sphere: solid shield of radius r with the detector embedded "
                         "(detector surface behind r - det); shell: r of shield "
                         "OUTSIDE the detector, the 1D solid-sphere / point-detector "
                         "convention (see sphere_dose.cc)")
    ap.add_argument("--source-gap-mm", type=float, default=0.5)
    ap.add_argument("--seed", type=int, default=1000)
    ap.add_argument("--thicknesses", default=None)
    ap.add_argument("--shield2dose-dose", default=None)
    ap.add_argument("--out", required=True)
    ap.add_argument("--spectrum-out-dir", default=None,
                    help="if set, each chunk writes its own spectrum CSV and the "
                         "chunks are merged (n-weighted) into DIR/spectrum_<mm>mm.csv, "
                         "same format as run_sweep.py")
    a = ap.parse_args()

    thick = ([float(x) for x in a.thicknesses.split(",")] if a.thicknesses else DEFAULT_THICK)
    ref = parse_irene_dose(a.shield2dose_dose) if a.shield2dose_dose else {}

    # Build the (depth -> list of chunk jobs) plan with globally-unique seeds.
    plan = {}
    seed = a.seed
    total_events = 0
    for r in thick:
        det = max(a.det_min_mm, r / a.det_divisor)
        total = int(a.events * min(a.events_depth_cap, max(1.0, r / 2.0)))
        nchunks = max(1, math.ceil(total / a.chunk_events))
        base = total // nchunks
        jobs = []
        rtag = f"{r:g}".replace(".", "p")
        for i in range(nchunks):
            ev = base + (total - base * nchunks if i == nchunks - 1 else 0)
            job = {
                "SPHERE_RADIUS_MM": r, "DET_RADIUS_MM": det,
                "SOURCE_GAP_MM": a.source_gap_mm, "PARTICLE": a.particle,
                "SPECTRUM_FILE": a.spectrum, "N_EVENTS": ev,
                "PHYSLIST": a.physlist, "SEED": seed,
                "SHIELD_MATERIAL": a.material, "GEOMETRY": a.geometry,
            }
            if a.spectrum_out_dir:
                job["SPECTRUM_OUT"] = os.path.join(
                    a.spectrum_out_dir, ".chunks", f"spectrum_{rtag}mm_seed{seed}.csv")
            jobs.append(job)
            seed += 1
            total_events += ev
        plan[r] = {"det": det, "jobs": jobs, "edep": 0.0, "n": 0.0, "chunk_doses": [],
                   "phi": None, "rs": None, "mass": None, "done": 0}
    if a.spectrum_out_dir:
        os.makedirs(os.path.join(a.spectrum_out_dir, ".chunks"), exist_ok=True)

    njobs = sum(len(p["jobs"]) for p in plan.values())
    print(f"[plan] {len(thick)} depths, {njobs} chunks, {total_events/1e6:.0f}M events, "
          f"jobs={a.jobs}", flush=True)

    t0 = time.time()
    done_chunks = 0
    with ThreadPoolExecutor(max_workers=a.jobs) as ex:
        fut = {ex.submit(run_chunk, a.app, job): r
               for r, p in plan.items() for job in p["jobs"]}
        for f in as_completed(fut):
            r = fut[f]
            phi, res = f.result()
            p = plan[r]
            if res:
                p["edep"] += res["edep_MeV"]
                p["n"] += res["n"]
                p["phi"], p["rs"], p["mass"] = phi, res["r_source_cm"], res["si_mass_g"]
                if res["n"] > 0:
                    p["chunk_doses"].append(
                        (res["edep_MeV"] / res["si_mass_g"]) * phi * PI
                        * res["r_source_cm"] ** 2 / res["n"] * MEV_PER_G_TO_RAD)
            p["done"] += 1
            done_chunks += 1
            if p["done"] == len(p["jobs"]):
                print(f"  [{done_chunks}/{njobs}] {r:6.1f} mm done "
                      f"(n={int(p['n'])}, edep={p['edep']:.4g} MeV, "
                      f"{time.time()-t0:.0f}s)", flush=True)

    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with open(a.out, "w") as fo:
        fo.write(f"# GEOMETRY={a.geometry} SHIELD_MATERIAL={a.material} "
                 f"PHYSLIST={a.physlist}; sem_rad_day = standard error over the "
                 f"equal-size seed chunks, nonzero_chunks = chunks that scored\n")
        fo.write("particle,shield_mm,geant4_rad_day,edep_MeV,n_events,det_mm,"
                 "shield2dose_rad_day,ratio_g4_over_s2d,sem_rad_day,nonzero_chunks\n")
        for r in thick:
            p = plan[r]
            if p["n"] <= 0 or not p["mass"]:
                print(f"  {r} mm: no result", file=sys.stderr)
                continue
            scale = p["phi"] * PI * p["rs"] * p["rs"] / p["n"]
            dose = (p["edep"] / p["mass"]) * scale * MEV_PER_G_TO_RAD
            s2d = ref.get(r, float("nan"))
            ratio = (dose / s2d) if s2d and s2d == s2d else float("nan")
            cd = p["chunk_doses"]
            k = len(cd)
            if k > 1:
                m = sum(cd) / k
                sem = math.sqrt(sum((x - m) ** 2 for x in cd) / (k - 1) / k)
            else:
                sem = float("nan")
            nz = sum(1 for x in cd if x > 0)
            fo.write(f"{a.particle},{r},{dose:.6e},{p['edep']:.6e},{int(p['n'])},"
                     f"{p['det']:.4g},{s2d:.6e},{ratio:.4f},{sem:.3e},{nz}\n")
            print(f"  {r:6.1f} mm  geant4={dose:.4g}  s2d={s2d:.4g}  ratio={ratio:.3f}", flush=True)
    if a.spectrum_out_dir:
        # Merge chunk spectra: per (species, bin), sum absolute track length
        # (per_src × n_chunk) over chunks, then re-normalize by total n.
        import csv as _csv
        for r in thick:
            p = plan[r]
            if p["n"] <= 0:
                continue
            acc = {}  # (species, lo, hi, mid) -> summed tracklen_mm
            for job in p["jobs"]:
                path = job.get("SPECTRUM_OUT")
                if not path or not os.path.exists(path):
                    continue
                n_chunk = float(job["N_EVENTS"])
                with open(path) as f:
                    for row in _csv.DictReader(f):
                        key = (row["species"], row["e_lo_MeV"],
                               row["e_hi_MeV"], row["e_mid_MeV"])
                        acc[key] = acc.get(key, 0.0) + \
                            float(row["tracklen_mm_per_src"]) * n_chunk
            if not acc:
                continue
            rtag = f"{r:g}".replace(".", "p")
            merged = os.path.join(a.spectrum_out_dir, f"spectrum_{rtag}mm.csv")
            with open(merged, "w") as f:
                f.write("species,e_lo_MeV,e_hi_MeV,e_mid_MeV,tracklen_mm_per_src\n")
                for (sp, lo, hi, mid), tl in sorted(
                        acc.items(), key=lambda kv: (kv[0][0], float(kv[0][1]))):
                    f.write(f"{sp},{lo},{hi},{mid},{tl / p['n']}\n")
            print(f"  merged spectrum -> {merged}", flush=True)
    print(f"wrote {a.out}  ({time.time()-t0:.0f}s total)", flush=True)


if __name__ == "__main__":
    main()
