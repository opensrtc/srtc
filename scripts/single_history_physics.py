#!/usr/bin/env python3
"""Compare SRTC and Geant4 single histories, one physics step at a time.

A dose folds every process together. This follows the same mono-energetic particle
into a thick slab in both codes, reads each history step by step, and reduces them
to one number per process:

  photon    depth of the first collision; electrons it makes (number, energy, angle)
  electron  path length and scattering while losing half its energy; bremsstrahlung
            photons (number, energy, angle); fraction and energy coming back out
  proton    path length and Coulomb scattering to half energy; protons lost to
            reactions (histories with a nuclear elastic collision are left out)

SRTC side: `srtc mc3d --trace-histories` (the production forward tracker). Geant4
side: `geant4/sphere_dose` with STEP_LOG. Statistical errors are from the spread
between histories; a row is flagged when it is off by more than 5% and 3 sigma.

    source geant4.sh
    python3 scripts/single_history_physics.py --srtc target/release/srtc \\
        --geant4 geant4/sphere_dose/build/sphere_dose --materials w,fe --out out/hist
"""
import argparse
import csv
import json
import math
import os
import subprocess
import zlib
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

MATERIALS = {  # tag: (SRTC compendium id, density, Geant4 name)
    "w": (269, 19.3, "G4_W"),
    "fe": (271, 7.874, "G4_Fe"),
    "al": (182, 2.6989, "G4_Al"),
    "si": (88, 2.33, "G4_Si"),
}
CASES = {
    "photon": [0.1, 0.3, 0.5, 1.0, 3.0],
    "electron": [0.2, 0.5, 1.0, 3.0],
    "proton": [50.0, 200.0],
}
G4_NAME = {"photon": "gamma", "electron": "e-", "proton": "proton"}
E_MIN = 0.02  # MeV: secondaries below this are treated differently on purpose


def slab_cm(particle):
    return 60.0 if particle == "proton" else 40.0


def seed(tag, particle, e0):
    """A different stream per case, so one unlucky draw does not repeat in all."""
    return 1 + zlib.crc32(f"{tag}{particle}{e0}".encode()) % 1_000_000


def dist(a, b):
    return math.dist(a, b)


def to_half(points, e0):
    """Path length [cm], depth and sideways distance where the energy has fallen
    to e0/2, from (x, y, z, E) points [cm, MeV]; None if it never does."""
    path = 0.0
    for p, q in zip(points, points[1:]):
        step = dist(p[:3], q[:3])
        if q[3] <= 0.5 * e0 < p[3]:
            f = (p[3] - 0.5 * e0) / (p[3] - q[3])
            x, y, z = (a + f * (b - a) for a, b in zip(p[:3], q[:3]))
            return path + f * step, z, math.hypot(x, y)
        path += step
    return None


def geant4_histories(app, tag, particle, e0, n, out):
    spec, log = f"{out}.spec", f"{out}.g4.csv"
    with open(spec, "w") as f:
        f.write(f"{e0 * 0.9999} 1\n{e0 * 1.0001} 1\n")
    env = dict(
        os.environ, GEOMETRY="box", SHIELD_THICK_MM=str(10 * slab_cm(particle)),
        SLAB_LATERAL_MM="4000", SHIELD_MATERIAL=MATERIALS[tag][2], PARTICLE=G4_NAME[particle],
        SPECTRUM_FILE=spec, N_EVENTS=str(n), PROD_CUT_UM="10", STEP_LOG=log,
        SEED=str(seed(tag, particle, e0)), G4RUN_MANAGER_TYPE="Serial")
    subprocess.run([app], env=env, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    events = defaultdict(lambda: defaultdict(list))
    with open(log) as f:
        for r in csv.DictReader(f):
            events[int(r["event"])][int(r["track"])].append(r)
    os.remove(log)
    for ev in events.values():
        primary, secondaries = None, []
        for tid, rows in ev.items():
            rows.sort(key=lambda r: int(r["step"]))
            a = rows[0]
            start = tuple(float(a[k]) / 10 for k in ("x0_mm", "y0_mm", "z0_mm"))
            pts = [(*start, float(a["e_pre"]))]
            path = [0.0]
            for r in rows:
                pts.append((*(float(r[k]) / 10 for k in ("x_mm", "y_mm", "z_mm")), float(r["e_post"])))
                path.append(path[-1] + float(r["length_mm"]) / 10)
            t = dict(kind=a["particle"], creator=a["creator"], parent=int(a["parent"]), pts=pts,
                     path=path, uz=float(a["uz0"]), e=float(a["e_pre"]), w=float(a["weight"]),
                     proc=[r["process"] for r in rows])
            if tid == 1:
                primary = t
            else:
                secondaries.append(t)
        if primary:
            yield primary, secondaries


def srtc_histories(app, lib, tag, particle, e0, n, out):
    d = os.path.abspath(out + ".srtc")
    os.makedirs(d, exist_ok=True)
    mid, rho, _ = MATERIALS[tag]
    with open(f"{d}/deck.mcnp", "w") as f:
        f.write(f"c slab\n1 PZ 0\n2 PZ {slab_cm(particle)}\n3 SO 300\n10 {mid} -{rho} 1 -2 -3 imp=1.0\n"
                "20 0 -1 -3 imp=1.0\n25 0 2 -3 imp=1.0\n30 0 3 imp=0.0\nFC1 NAME s TYPE VOLUME region_id=0\n")
    with open(f"{d}/c.toml", "w") as f:
        f.write(f'mode = "forward"\nworkflow = "pure_forward"\nn_histories = {n}\nseed = {seed(tag, particle, e0)}\n'
                f'output_path = "o.h5"\ngeometry_path = "deck.mcnp"\nxs_path = "{lib}"\nsource_path = "{lib}"\n'
                f'[forward_source]\nkind = "pencil"\nparticle = "{particle}"\nenergy_mev = {e0}\n'
                "position = [0.0, 0.0, -0.001]\ndirection = [0.0, 0.0, 1.0]\n")
    subprocess.run([app, "mc3d", "--config", "c.toml", "--track-output", "t.json", "--trace-histories", str(n),
                    "--max-tracks", "5000000", "--jobs", "1"], cwd=d, check=True, stdout=subprocess.DEVNULL)
    with open(f"{d}/t.json") as f:
        tracks = json.load(f)["tracks"]
    os.remove(f"{d}/t.json")
    history = None
    for t in tracks:
        p = t["track_points"]
        pts = [(*q["pos"], q["energy"]) for q in p]
        rec = dict(kind=t["particle_type"], pts=pts, uz=p[0]["dir"][2], e=pts[0][3], w=p[0]["weight"],
                   events=[q["event"] for q in p])
        if p[0]["event"] == "Source" and abs(pts[0][2] + 0.001) < 1e-9 and rec["kind"] == particle:
            if history:
                yield history
            history = (rec, [])
        elif history:
            history[1].append(rec)
    if history:
        yield history


def reduce(histories, particle, e0, code):
    """{quantity: [per-history values]}; None entries are left out of the mean."""
    q = defaultdict(list)
    electron, photon = ("e-", "gamma") if code == "g4" else ("electron", "photon")
    for primary, secondaries in histories:
        pts = primary["pts"]
        if particle == "photon":
            if code == "g4":
                k = next((i for i, p in enumerate(primary["proc"]) if p not in ("Transportation", "Rayl")), None)
                first = pts[k + 1] if k is not None else None
            else:
                k = next((i for i, e in enumerate(primary["events"]) if e in ("Collision", "Death") and pts[i][2] > 0), None)
                first = pts[k] if k is not None else None
            if first is None or not 0 < first[2] < slab_cm(particle) * 0.999:
                continue
            q["first collision depth [cm]"].append(first[2])
            made = [s for s in secondaries
                    if s["kind"] in (electron, "e+") and s["e"] > E_MIN and dist(s["pts"][0][:3], first[:3]) < 1e-7]
            q["electrons per collision"].append(sum(s["w"] for s in made))
            q["electron energy per collision [MeV]"].append(sum(s["w"] * s["e"] for s in made))
            q["electron energy x forward cosine [MeV]"].append(sum(s["w"] * s["e"] * s["uz"] for s in made))
            continue
        if code == "g4" and "Inelastic" in primary["proc"][-1]:
            pts = pts[:-1]  # lost to a reaction, not slowed down
        half = to_half(pts, e0)
        if code == "g4" and "hadElastic" in primary["proc"]:
            continue  # nuclear elastic scattering, which SRTC's 3D engine leaves out
        if particle == "electron" and half:
            # SRTC logs the ends of its steps, not the curved path between them,
            # so path length is compared for protons only.
            half = (None, *half[1:])
        elif code == "g4" and half:
            for i in range(1, len(pts)):
                if pts[i][3] <= 0.5 * e0 < pts[i - 1][3]:
                    f = (pts[i - 1][3] - 0.5 * e0) / (pts[i - 1][3] - pts[i][3])
                    half = (primary["path"][i - 1] + f * (primary["path"][i] - primary["path"][i - 1]), *half[1:])
                    break
        came_back = pts[-1][2] <= 0 and len(pts) > 2
        if half:
            if half[0] is not None:
                q["path to half energy [cm]"].append(half[0])
            q["depth at half energy [cm]"].append(half[1])
            q["sideways at half energy [cm]"].append(half[2])
        if particle == "electron":
            q["fraction coming back out"].append(float(came_back))
            q["energy coming back out [MeV]"].append(pts[-1][3] if came_back else 0.0)
            brems = [s for s in secondaries if s["kind"] == photon and s["e"] > E_MIN
                     and (code != "g4" or s["creator"] in ("eBrem", "annihil"))]
            q["bremsstrahlung photons"].append(sum(s["w"] for s in brems))
            q["bremsstrahlung energy [MeV]"].append(sum(s["w"] * s["e"] for s in brems))
            q["bremsstrahlung sum E cos [MeV]"].append(sum(s["w"] * s["e"] * s["uz"] for s in brems))
        else:
            q["fraction reaching half energy"].append(float(half is not None))
    return q


def mean(v):
    m = sum(v) / len(v)
    return m, math.sqrt(sum((x - m) ** 2 for x in v) / max(len(v) - 1, 1) / len(v))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--srtc", required=True)
    ap.add_argument("--geant4", required=True, help="geant4/sphere_dose/build/sphere_dose")
    ap.add_argument("--library", default="data/processed/jendl-5")
    ap.add_argument("--materials", default="w,fe,al")
    ap.add_argument("--particles", default="photon,electron,proton")
    ap.add_argument("--histories", type=int, default=3000)
    ap.add_argument("--jobs", type=int, default=12)
    ap.add_argument("--out", default="out/single_history")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    app, g4, lib = (os.path.abspath(p) for p in (a.srtc, a.geant4, a.library))

    def case(c):
        tag, particle, e0 = c
        n = a.histories // 10 if particle == "proton" else a.histories
        out = os.path.join(a.out, f"{tag}_{particle}_{e0:g}")
        return (c, reduce(srtc_histories(app, lib, tag, particle, e0, n, out), particle, e0, "srtc"),
                reduce(geant4_histories(g4, tag, particle, e0, n, out), particle, e0, "g4"))

    cases = [(t, p, e) for p in a.particles.split(",") for t in a.materials.split(",") for e in CASES[p]]
    rows = []
    with ThreadPoolExecutor(a.jobs) as pool:
        for (tag, particle, e0), s, g in pool.map(case, cases):
            print(f"\n{particle} {e0:g} MeV in {tag}")
            for name in g:
                if name not in s or not s[name]:
                    print(f"  {name:48s} no SRTC value")
                    continue
                (ms, es), (mg, eg) = mean(s[name]), mean(g[name])
                if mg == 0:
                    continue
                r, dr = ms / mg, math.hypot(es, ms / mg * eg) / abs(mg)
                off = abs(r - 1) > 0.05 and abs(r - 1) > 3 * dr
                print(f"  {name:48s} {ms:10.4g} {mg:10.4g}   {r:6.3f} +- {dr:.3f}{'   <--' if off else ''}", flush=True)
                rows.append([tag, particle, e0, name, ms, es, mg, eg, r, dr, int(off)])
    with open(os.path.join(a.out, "summary.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow("material,particle,energy_mev,quantity,srtc,srtc_se,geant4,geant4_se,ratio,ratio_se,flagged".split(","))
        w.writerows(rows)
    print(f"\n{sum(r[-1] for r in rows)} of {len(rows)} quantities flagged; wrote {a.out}/summary.csv")


if __name__ == "__main__":
    main()
