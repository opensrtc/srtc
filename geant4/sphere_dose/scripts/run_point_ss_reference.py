#!/usr/bin/env python3
"""Single-scattering reference: electron dose and spectrum in small Si balls behind R of shield.

Why: FTFP_BERT_EMZ's condensed-history scattering reads high in a ball much smaller
than the wall. 3 MeV electrons cannot stop in 1 mm Al, so the primary fluence inside
must equal the field outside; EMZ gives 1.20 / 1.43 / 1.85 of it in a 0.1 / 0.05 /
0.025 mm ball. With every elastic collision simulated (FTFP_BERT__SS) it is 1.00 (Al)
and 1.03-1.05 (Cu).

How: GEOMETRY=shell, track-length deposit. The source spectrum is cut into energy
bands run separately (each normalised by its own fluence, so the bands add); a
scheduler gives the next chunk to the case furthest from its target error, and inside
it to the band that lowers the variance most per second. RANGE_ROULETTE spares the
tracking of electrons that can no longer arrive. Both leave the mean unchanged.

Every chunk is one line of <out>/chunks.jsonl; rerunning continues from there.

    python3 scripts/run_point_ss_reference.py --app build/sphere_dose --out ~/ss --hours 3
"""
import argparse
import collections
import json
import math
import os
import re
import subprocess
import time
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait

HERE = os.path.dirname(os.path.abspath(__file__))
RAD = 1.602176634e-8
EDGES = [0.0, 0.3, 0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0, 5.6, 1e9]
# material: {shield mm: ball radii mm}
WALLS = {
    "G4_POLYETHYLENE": {3: (0.1, 0.05), 5: (0.1, 0.05)},
    "G4_Al": {0.5: (0.1, 0.05, 0.025), 1: (0.1, 0.05), 2: (0.1, 0.05), 3: (0.1, 0.05)},
    "G4_Fe": {0.3: (0.1, 0.05, 0.025), 0.5: (0.1, 0.05), 1: (0.1, 0.05)},
    "G4_Cu": {0.3: (0.1, 0.05, 0.025), 0.5: (0.1, 0.05), 1: (0.1, 0.05)},
    "G4_W": {0.2: (0.1, 0.05, 0.025), 0.3: (0.1, 0.05, 0.025), 0.5: (0.1, 0.05)},
}
# --layered: shields of several materials, listed from the outside in {total mm: radii}
LAYERED = {
    "G4_Al:1,G4_W:0.1": {1.1: (0.1,)},
    "G4_W:0.1,G4_Al:1": {1.1: (0.1,)},
    "G4_Al:1,G4_Cu:0.3": {1.3: (0.1,)},
    "G4_Cu:0.3,G4_Al:1": {1.3: (0.1,)},
    "G4_POLYETHYLENE:2,G4_W:0.2": {2.2: (0.1,)},
    "G4_W:0.2,G4_POLYETHYLENE:2": {2.2: (0.1,)},
    "G4_Al:0.5,G4_POLYETHYLENE:2,G4_W:0.1": {2.6: (0.1,)},
    "G4_W:0.1,G4_POLYETHYLENE:2,G4_Al:0.5": {2.6: (0.1,)},
    "G4_Al:0.5,G4_Al:0.5": {1.0: (0.1,)},  # must equal Al 1 mm
}
TARGET = {0.1: 0.03, 0.05: 0.04, 0.025: 0.06}
PILOT = 6
S_SI = 1.6  # MeV cm2/g, typical electron stopping in Si: the size of one unseen hit


def read_spectrum(path):
    rows = [l.split()[:2] for l in open(path) if l.strip() and l[0] != "#"]
    return [(float(a), float(b)) for a, b in rows]


def band_files(spectrum, out):
    """One table per band, cut at the table's own nodes so the bands add up exactly."""
    t, files, i = read_spectrum(spectrum), [], 0
    for hi in EDGES[1:]:
        j = i
        while j < len(t) - 1 and t[j][0] < hi:
            j += 1
        if j > i:
            f = f"{out}/band{len(files)}.txt"
            open(f, "w").write("".join(f"{e!r} {v!r}\n" for e, v in t[i : j + 1]))
            files.append(f)
        i = j
    return files


def run_chunk(app, key, n, seed, files, out):
    mat, mm, r, band = key
    spec = f"{out}/tmp.{seed}.csv"
    env = dict(
        os.environ, G4RUN_MANAGER_TYPE="Serial", PARTICLE="e-", SPECTRUM_FILE=files[band],
        SOURCE_SAMPLING="loguniform", SPEC_NBINS="40", SPEC_EMAX_MEV="10", PHYSLIST="FTFP_BERT__SS",
        GEOMETRY="shell", SHIELD_MATERIAL=mat, SPHERE_RADIUS_MM=str(mm), DET_RADIUS_MM=str(r),
        N_EVENTS=str(n), SEED=str(seed), RANGE_ROULETTE="20", SPECTRUM_OUT=spec,
    )  # fmt: skip
    if ":" in mat:
        env["SHIELD_LAYERS"] = mat
    t0 = time.time()
    p = subprocess.run(["nice", "-n", "15", app], env=env, capture_output=True, text=True)
    res = next((l for l in p.stdout.splitlines() if l.startswith("RESULT")), None)
    phi = re.search(r"phi_total_per_cm2=(\S+)", p.stdout)
    if res is None or phi is None:
        raise SystemExit(f"Geant4 failed for {key} seed {seed}: {p.stderr[-400:]}")
    v = {k: float(x) for k, x in re.findall(r"(\w+)=([0-9.eE+\-]+)", res)}
    unit = float(phi[1]) * math.pi * v["r_source_cm"] ** 2
    h = [0.0] * 40
    for l in open(spec):
        c = l.split(",")
        if c[0] == "e-":
            i = round((math.log10(float(c[1])) + 3) * 10)
            h[i] += float(c[4]) * 0.1 / v["det_volume_cm3"] * unit  # e-/cm2/day in the bin
    os.remove(spec)
    return dict(
        key=key, seed=seed, n=n, sec=time.time() - t0, flux=h,
        dose=v["edep_tl_MeV"] / v["si_mass_g"] / n * unit * RAD,
    )  # fmt: skip


def stats(chunks):
    """Mean and variance of the mean, chunks weighted by their events."""
    n = sum(c["n"] for c in chunks)
    m = sum(c["n"] * c["dose"] for c in chunks) / n
    k = len(chunks)
    return m, sum((c["n"] / n) ** 2 * (c["dose"] - m) ** 2 for c in chunks) * k / max(k - 1, 1)


def band_fluence(path):
    t = read_spectrum(path)
    return sum(0.5 * (v0 + v1) * (e1 - e0) for (e0, v0), (e1, v1) in zip(t, t[1:]))


def case_stats(data, phi, case):
    """Per band of one wall and ball: [mean, variance of the mean, events, seconds per event].

    A chunk set with few or no hits underestimates its own variance, and a band that
    looks known gets no more events, so its dose would stay low. The variance per event
    therefore comes from all balls of the wall (it goes as 1/r^2), and is never below
    that of one hit not seen yet: 1/(pi r^2) of fluence for pi R^2 * phi / n per event.
    """
    mat, mm, r = case
    out = []
    for b, f in enumerate(phi):
        own = data[(*case, b)]
        n = sum(c["n"] for c in own)
        num = den = 0.0
        for q in WALLS[mat][mm]:
            d = data[(mat, mm, q, b)]
            if len(d) > 1:
                m = sum(c["n"] for c in d)
                num += m * stats(d)[1] * m * (q / r) ** 2
                den += m
        hit = f * ((mm + r) / r) ** 2 * S_SI * RAD / n
        out.append([stats(own)[0], max(num / den / n, hit**2), n, sum(c["sec"] for c in own) / n])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--app", default="build/sphere_dose")
    ap.add_argument("--spectrum", default=f"{HERE}/../spectra/ae9_electron.txt")
    ap.add_argument("--out", required=True)
    ap.add_argument("--jobs", type=int, default=(os.cpu_count() or 8) - 8)
    ap.add_argument("--hours", type=float, default=3.0)
    ap.add_argument("--chunk-seconds", type=float, default=45.0)
    ap.add_argument("--layered", action="store_true", help="the LAYERED stacks instead of WALLS")
    a = ap.parse_args()
    if a.layered:
        WALLS.clear()
        WALLS.update(LAYERED)
    os.makedirs(a.out, exist_ok=True)
    files = band_files(a.spectrum, a.out)
    phi = [band_fluence(f) for f in files]
    log = f"{a.out}/chunks.jsonl"
    data = collections.defaultdict(list)
    seed = 3_000_000
    if os.path.exists(log):
        for l in open(log):
            c = json.loads(l)
            data[tuple(c["key"])].append(c)
            seed = max(seed, c["seed"] + 1)
    cases = [(m, mm, r) for m, w in WALLS.items() for mm, rs in w.items() for r in rs]
    flying = collections.Counter()

    def pick():
        for i in range(PILOT):  # pilots first
            for c in cases:
                for b in range(len(files)):
                    k = (*c, b)
                    if len(data[k]) + flying[k] <= i:
                        return k, 1500
        best = (0, None)
        for c in cases:
            if any(len(data[(*c, b)]) < PILOT for b in range(len(files))):
                return None
            tot = var = 0.0
            gain = []
            for b, (m, v, n, sec) in enumerate(case_stats(data, phi, c)):
                size = max(1500, int(a.chunk_seconds / sec))
                n_all = n + size * flying[(*c, b)]
                v *= n / n_all
                tot += m
                var += v
                gain.append((v / (n_all + size) / sec, (*c, b), size))
            need = math.sqrt(var) / max(tot, 1e-99) / TARGET[c[2]]
            if need > max(best[0], 1):
                best = (need, max(gain))
        return (best[1][1], best[1][2]) if best[1] else None

    end = time.time() + 3600 * a.hours
    with ThreadPoolExecutor(a.jobs) as pool, open(log, "a") as f:
        fut = {}
        while True:
            while len(fut) < a.jobs and time.time() < end and (p := pick()):
                flying[p[0]] += 1
                fut[pool.submit(run_chunk, a.app, *p, seed, files, a.out)] = p[0]
                seed += 1
            if not fut:
                break
            for d in wait(fut, return_when=FIRST_COMPLETED)[0]:
                flying[fut.pop(d)] -= 1
                c = d.result()
                data[tuple(c["key"])].append(c)
                f.write(json.dumps(c) + "\n")
                f.flush()
    for c in cases:
        if all(len(data[(*c, b)]) > 1 for b in range(len(files))):
            s = case_stats(data, phi, c)
            d = sum(x[0] for x in s)
            print(*c, f"{d:.5g} rad/day, {100 * math.sqrt(sum(x[1] for x in s)) / max(d, 1e-99):.1f}%")


if __name__ == "__main__":
    main()
