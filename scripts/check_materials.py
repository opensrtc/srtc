#!/usr/bin/env python3
"""Post-install check: a fast transport run in EVERY material of a physics library.

For each material, through the installed `srtc` binary and library:

  1D forward MC   proton + electron spectrum through 1 g/cm2 of the material onto a
                  Si detector. Must run, with finite, positive total and proton dose.
  3D forward MC   point source at the centre of a sphere of the material, radius
                  5 g/cm2, one run per species (p 30 MeV, e 1 MeV, gamma 1 MeV,
                  n 14 MeV, alpha 100 MeV). Energy conservation, per source:
                    E_dep = dose [MeV/g] x region mass [g]  must not exceed E0;
                  and p / e / alpha, which stop well inside 5 g/cm2, must leave
                  most of it (lower bounds below). A broken table -- NaN, a unit
                  error, an empty block, a cross-section a decade off -- moves
                  these, where "the run finished" would not notice.

The bounds are physics, not fits: a 30 MeV proton stops in < 2 g/cm2 of any material
and loses only its nonelastic share (~3%, carried out by neutrons and photons); a
1 MeV electron loses to escaping bremsstrahlung at most ~10% even in W; a 25 MeV/n
alpha stops in < 0.5 g/cm2. Photons and neutrons mostly escape 5 g/cm2, so only the
upper bound applies to them.

Usage:
  scripts/check_materials.py                               # every material in the library
  scripts/check_materials.py --materials iron,water_liquid,1
  scripts/check_materials.py --material "Muscle Equivalent-Liquid, without sucrose"
  scripts/check_materials.py --compendium                  # all 411; unbuilt ones listed
  scripts/check_materials.py --compendium --build-missing  # build them first (needs raw data)
  scripts/check_materials.py --quick                       # fewer histories

Exit status 0 only when every tested material passes. --report writes the full
per-material results as JSON.
"""
import argparse
import resource
import concurrent.futures as cf
import csv
import json
import math
import os
import subprocess
import sys
import tempfile
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# (particle, E0 MeV, minimum deposited fraction or None)
SPECIES_3D = [
    ("proton", 30.0, 0.90),
    ("electron", 1.0, 0.85),
    ("photon", 1.0, None),
    ("neutron", 14.0, None),
    ("alpha", 100.0, 0.90),
]
SHORT = {"proton": "p", "electron": "e", "photon": "gamma", "neutron": "n"}
SPHERE_G_CM2 = 5.0
SLAB_G_CM2 = 1.0
# Upper bound on E_dep/E0: 1 + UPPER_SLACK + K_SIGMA sigma. The slack is NOT only
# statistics: the 3D forward tracker deposits slightly MORE than a stopped charged
# particle brings in (found by this check, 2026-12-09; same on main with the
# published library): 30 MeV p in Fe 1.0078 +- 0.0005 at 4000 histories, 10 MeV p
# 1.005, alpha up to ~1.015 -- where ~0.97 is expected for 30 MeV p. Open. And
# single histories can deposit several times E0 (a proton collision can multiply
# the weight ~6x), while the tally's error adds the energy groups as if they were
# independent and reads about 3x low. At 1% slack 3% of runs failed (six
# materials, p and alpha, 40 seeds, 2026-12-25; water averages 1.011); at 2% none
# of 5760 did. Tighten UPPER_SLACK once those are fixed.
K_SIGMA = 4.0
UPPER_SLACK = 0.02


def compendium():
    mats = list(csv.DictReader(open(os.path.join(ROOT, "data/compendium/materials.csv"))))
    return {m["id"]: m for m in mats}


def resolve(names, comp):
    out = []
    for n in names:
        key = n.strip().lower()
        hit = None
        for m in comp.values():
            keys = {m["id"], m["name"].lower(), m["slug"].lower()}
            keys |= {a.strip().lower() for a in m.get("aliases", "").split(";") if a.strip()}
            if key in keys:
                hit = m["id"]
                break
        if hit is None:
            sys.exit(f"error: no compendium material named {n!r}")
        out.append(hit)
    return out


def library_ids(data_dir):
    path = os.path.join(data_dir, "run_materials.txt")
    if not os.path.exists(path):
        sys.exit(f"error: {path} not found -- is {data_dir} a physics library?")
    return [i for i in open(path).read().strip().split(",") if i]


def run(cmd, cwd, timeout):
    t0 = time.time()
    try:
        p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout)
        return p.returncode, p.stdout, p.stderr, time.time() - t0
    except subprocess.TimeoutExpired:
        return -1, "", f"timed out after {timeout}s", time.time() - t0


def tail(text, n=4):
    lines = [l for l in text.strip().splitlines() if l.strip()]
    return " | ".join(lines[-n:])


def check_1d(srtc, data_dir, m, work, hpb, timeout):
    rho = float(m["density_g_cm3"])
    thick_mm = SLAB_G_CM2 / rho * 10.0
    name = m["name"].replace('"', "")
    deck = os.path.join(work, "slab.deck")
    with open(deck, "w") as f:
        f.write(f"""TITLE CHECK {m['slug']}
SPECTRUM PARTICLE=PROTON UNIT=PER_DAY_CM2_MEV FORM=DIFFERENTIAL INTERP=LOG_LINEAR
10 1e4
100 1e3
200 1e2
END_SPECTRUM
SPECTRUM PARTICLE=ELECTRON UNIT=PER_DAY_CM2_MEV FORM=DIFFERENTIAL INTERP=LOG_LINEAR
0.5 1e5
5 1e3
END_SPECTRUM
LAYER ORDER=1 MATERIAL="{name}" THICKNESS_MM={thick_mm:.6g}
DETECTOR MATERIAL=Silicon THICKNESS_MM=0.1 AREA_CM2=1.0
PHYSICS DATA_DIR={data_dir} PROVIDER=JENDL STOPPING=TOTAL
TRANSPORT EMIN_MEV=0.1
END
""")
    rc, out, err, dt = run([srtc, "run", deck, "--histories-per-bin", str(hpb), "--seed", "1",
                            "--jobs", "1"], work, timeout)
    res = {"seconds": round(dt, 2)}
    if rc != 0:
        res.update(ok=False, why=f"exit {rc}: {tail(err or out)}")
        return res
    lines = out.strip().splitlines()
    try:
        i = next(k for k, l in enumerate(lines) if l.startswith("depth_g_cm2,"))
        row = dict(zip(lines[i].split(","), lines[i + 1].split(",")))
        total = float(row["dose_rad_day"])
        proton = float(row["proton_dose_rad_day"])
    except (StopIteration, KeyError, ValueError, IndexError):
        res.update(ok=False, why=f"no dose row in output: {tail(out)}")
        return res
    res.update(dose_rad_day=total, proton_dose_rad_day=proton)
    bad = [k for k, v in (("total", total), ("proton", proton)) if not (math.isfinite(v) and v > 0)]
    res.update(ok=not bad, why=f"non-finite or zero {', '.join(bad)} dose" if bad else "")
    return res


def check_3d(srtc, data_dir, m, work, histories, timeout):
    rho = float(m["density_g_cm3"])
    radius = SPHERE_G_CM2 / rho
    geo = os.path.join(work, "sphere.mcnp")
    with open(geo, "w") as f:
        f.write(f"""c post-install check: {m['slug']} sphere, {SPHERE_G_CM2} g/cm2
1 so {radius:.8g}
10 {m['id']} -{rho:.8g} -1 imp=1.0
20 0 1 imp=0.0
FC1 TYPE VOLUME region_id=0
""")
    results = {}
    for particle, e0, floor in SPECIES_3D:
        cfg = os.path.join(work, f"{particle}.toml")
        tally = os.path.join(work, f"{particle}.json")
        with open(cfg, "w") as f:
            f.write(f"""mode = "forward"
workflow = "pure_forward"
n_histories = {histories}
seed = 1
output_path = "{os.path.join(work, particle + '.h5')}"
geometry_path = "{geo}"
xs_path = "{data_dir}"
source_path = "{data_dir}"

[forward_source]
kind = "point"
particle = "{particle}"
energy_mev = {e0}
position = [0.0, 0.0, 0.0]
""")
        rc, out, err, dt = run([srtc, "mc3d", "--config", cfg, "--tally-output", tally,
                                "--jobs", "1"], work, timeout)
        r = {"seconds": round(dt, 2), "e0_mev": e0}
        if rc != 0:
            r.update(ok=False, why=f"exit {rc}: {tail(err or out)}")
            results[particle] = r
            continue
        try:
            d = json.load(open(tally))["detectors"][0]
            dose, unc, mass = float(d["dose"]), float(d["dose_unc"]), float(d["region_mass_g"])
        except (OSError, KeyError, IndexError, ValueError, TypeError) as e:
            r.update(ok=False, why=f"unreadable tally: {e}")
            results[particle] = r
            continue
        frac = dose * mass / e0
        frac_unc = unc * mass / e0
        r.update(deposited_fraction=frac, deposited_fraction_unc=frac_unc)
        why = []
        if not (math.isfinite(frac) and frac >= 0):
            why.append(f"deposited fraction {frac}")
        else:
            if frac > 1.0 + UPPER_SLACK + K_SIGMA * frac_unc:
                why.append(f"deposits {frac:.3f} of E0 (> 1: energy created)")
            if floor is not None and frac + K_SIGMA * frac_unc < floor:
                why.append(f"deposits only {frac:.3f} of E0 (< {floor}: it should stop inside)")
        r.update(ok=not why, why="; ".join(why))
        results[particle] = r
    return results


def check_material(srtc, data_dir, m, args):
    with tempfile.TemporaryDirectory(prefix=f"srtc-check-{m['id']}-") as work:
        one = check_1d(srtc, data_dir, m, work, args.histories_per_bin, args.timeout)
        three = check_3d(srtc, data_dir, m, work, args.histories, args.timeout)
    ok = one["ok"] and all(r["ok"] for r in three.values())
    return {"id": m["id"], "slug": m["slug"], "name": m["name"], "density_g_cm3": m["density_g_cm3"],
            "ok": ok, "1d": one, "3d": three}


def memory_budget_bytes():
    """Memory the parallel runs may use together: half of what is installed, and on
    Linux no more than 70% of what is free right now. Every `srtc` process loads the
    library for itself, so the cores alone are not the limit: 79 materials on a
    96-core, 125 GB machine once started 79 processes of 1.5-2 GB each and took the
    machine down."""
    try:
        total = os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE")
    except (ValueError, OSError, AttributeError):
        return None
    budget = total // 2
    try:
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith("MemAvailable:"):
                    budget = min(budget, int(line.split()[1]) * 1024 * 7 // 10)
    except OSError:
        pass
    return budget


def child_peak_bytes():
    """Largest resident size any finished child process reached."""
    peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    return peak if sys.platform == "darwin" else peak * 1024   # macOS reports bytes


def jobs_for(peak, cores, budget):
    """Parallel runs that fit: cores less one, and `budget` at 1.5x the measured peak."""
    n = max(1, cores - 1)
    if budget and peak:
        n = min(n, max(1, int(budget // (peak * 1.5))))
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument("--data-dir", default=os.path.join(ROOT, "data/processed/jendl-5"))
    ap.add_argument("--srtc", default=os.path.join(ROOT, "target/release/srtc"))
    ap.add_argument("--materials", help="comma-separated slugs or ids")
    ap.add_argument("--material", action="append", default=[], help="one name (may contain commas); repeatable")
    ap.add_argument("--compendium", action="store_true", help="every compendium material, not just the library's")
    ap.add_argument("--build-missing", action="store_true", help="build unbuilt materials first (needs raw data)")
    ap.add_argument("--quick", action="store_true", help="fewer histories (smoke test)")
    ap.add_argument("--histories", type=int, help="3D histories per species (default and quick 400)")
    ap.add_argument("--histories-per-bin", type=int, help="1D histories per spectrum bin (default 200, quick 50)")
    ap.add_argument("--jobs", type=int,
                    help="materials in parallel (default: as many as the cores and the memory allow, "
                         "from the first material's measured peak)")
    ap.add_argument("--timeout", type=int, default=900, help="seconds per run")
    ap.add_argument("--report", help="write per-material results as JSON")
    args = ap.parse_args()
    args.histories = args.histories or 400
    args.histories_per_bin = args.histories_per_bin or (50 if args.quick else 200)
    data_dir = os.path.abspath(args.data_dir)
    srtc = os.path.abspath(args.srtc)
    if not os.access(srtc, os.X_OK):
        sys.exit(f"error: no srtc binary at {srtc} (build it, or pass --srtc)")

    # The library must be what this binary would build; a stale one is not tested.
    st = json.loads(subprocess.run([srtc, "data", "status", "--data-dir", data_dir],
                                   capture_output=True, text=True, check=True).stdout)
    bad = [l["layer"] for l in st["layers"] if l["status"] != "current" or l.get("content") != "match"]
    if st["status"] != "current" or bad:
        sys.exit(f"error: {data_dir} is {st['status']} ({', '.join(bad) or 'see srtc data status'}); "
                 "rebuild it first (scripts/refresh_physics_data.sh --no-deploy)")

    # A charged-particle library has no neutron data by design, and the engine
    # refuses neutron sources on it: check the species it does carry.
    if st.get("neutron_data") == "omitted":
        SPECIES_3D[:] = [s for s in SPECIES_3D if s[0] != "neutron"]
        print("==> charged-particle library: neutrons not checked (no neutron data by design)", flush=True)

    comp = compendium()
    built = library_ids(data_dir)
    if args.materials or args.material:
        wanted = resolve([t for t in (args.materials or "").split(",") if t.strip()] + args.material, comp)
    elif args.compendium:
        wanted = sorted(comp, key=int)
    else:
        wanted = built
    missing = [i for i in wanted if i not in built]
    if missing and args.build_missing:
        print(f"==> building {len(missing)} material(s) into {data_dir} (srtc data build-material)", flush=True)
        slugs = ",".join(comp[i]["slug"] for i in missing)
        p = subprocess.run([srtc, "data", "build-material", "--materials", slugs, "--out", data_dir])
        if p.returncode != 0:
            sys.exit("error: build-material failed; see above (raw evaluations missing? "
                     "scripts/fetch_evaluations.py --materials ...)")
        built = library_ids(data_dir)
        missing = [i for i in wanted if i not in built]
    tested = [i for i in wanted if i in built]
    print(f"==> {len(tested)} material(s) to test in {data_dir}"
          + (f"; {len(missing)} not built (pass --build-missing)" if missing else "")
          + f"; 3D {args.histories} histories/species", flush=True)

    t0 = time.time()
    results = []
    species = [s for s, _, _ in SPECIES_3D]
    hdr = f"{'id':>4} {'material':<44} {'1D dose':>10} " + " ".join(f"{s[:5]:>6}" for s in species) + "  result"
    print(hdr)

    # The first material runs alone, which measures what one run of this library
    # costs in memory; the rest then run as many at a time as fit.
    first = [check_material(srtc, data_dir, comp[tested[0]], args)] if tested else []
    peak, budget = child_peak_bytes(), memory_budget_bytes()
    fit = jobs_for(peak, os.cpu_count() or 2, budget)
    jobs = fit
    if args.jobs:
        jobs = max(1, args.jobs)
        if jobs > fit and budget and len(tested) - 1 > fit:
            print(f"warning: --jobs {jobs} at {peak / 1e9:.2f} GB each is more than the "
                  f"{budget / 1e9:.0f} GB memory budget holds ({fit})", file=sys.stderr, flush=True)

    with cf.ThreadPoolExecutor(max_workers=jobs) as ex:
        futs = {ex.submit(check_material, srtc, data_dir, comp[i], args): i for i in tested[1:]}
        for n, fut in enumerate([None] + list(cf.as_completed(futs))):
            if n == 0:
                if not first:
                    continue
                r = first[0]
                print(f"     (one run peaks at {peak / 1e9:.2f} GB; {jobs} in parallel)", flush=True)
            else:
                r = fut.result()
            results.append(r)
            d1 = r["1d"].get("dose_rad_day")
            cells = []
            for s in species:
                x = r["3d"][s]
                f = x.get("deposited_fraction")
                cells.append(f"{f:6.3f}" if f is not None and x["ok"] else ("  FAIL" if f is None else f"!{f:5.3f}"))
            why = "; ".join(([f"1D: {r['1d']['why']}"] if not r["1d"]["ok"] else [])
                            + [f"{s}: {r['3d'][s]['why']}" for s in species if not r["3d"][s]["ok"]])
            print(f"{r['id']:>4} {r['slug'][:44]:<44} {('%.3e' % d1) if d1 else '      FAIL':>10} "
                  + " ".join(cells) + ("  ok" if r["ok"] else f"  FAIL  {why}"), flush=True)

    results.sort(key=lambda r: int(r["id"]))
    failed = [r for r in results if not r["ok"]]
    print(f"\n==> {len(results) - len(failed)}/{len(results)} passed in {time.time() - t0:.0f} s"
          + (f"; FAILED: {', '.join(r['slug'] for r in failed)}" if failed else ""))
    print("    3D columns: energy deposited per source / E0 in a 5 g/cm2 sphere "
          "(" + ", ".join(f"{SHORT.get(p, p)} {e0:g} MeV" for p, e0, _ in SPECIES_3D) + ")")
    if missing:
        print(f"    not built, not tested: {len(missing)} ({', '.join(comp[i]['slug'] for i in missing[:8])}"
              + (", ..." if len(missing) > 8 else "") + ")")
    if args.report:
        with open(args.report, "w") as f:
            json.dump({"data_dir": data_dir, "library_status": st["status"],
                       "expected_version": st["expected_version"], "missing": missing,
                       "results": results}, f, indent=1)
        print(f"    report: {args.report}")
    # Materials asked for BY NAME that the library lacks are a failure: the
    # fresh-install test names materials the standard library must hold, and an
    # install that silently fell back to a smaller library otherwise passed with
    # nothing tested ("0/0 passed").
    named_missing = missing if (args.materials or args.material) else []
    if named_missing:
        print(f"FAIL: {len(named_missing)} named material(s) are not in the library", flush=True)
    sys.exit(1 if failed or named_missing else 0)


if __name__ == "__main__":
    main()
