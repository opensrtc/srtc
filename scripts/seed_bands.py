#!/usr/bin/env python3
"""Measure how far the validation comparisons move from seed to seed, and set
their limits from that (`tests/validation/seeds/<suite>.tsv`).

    scripts/seed_bands.py run [suite ...]     build, run 8 seeds, write the tables
    scripts/seed_bands.py table [suite ...]   write the tables from runs already made

Run it after a change that moves a comparison on purpose, for the suites that
moved, and commit the tables with the change. All suites take about 3.5 hours on
96 threads and 90 GB. A finished run is kept in the work directory and not
repeated: delete it there (or use another `--work`) after changing the engine.

Each seed is a whole run of the suite with every `seed_from_u64` in it moved by
the same number, through a patched copy of `rand_core` in the work directory. The
checkout is not changed.

The rule. m and s are the mean and standard deviation over the seeds, and s is
taken 30% larger because eight seeds only know it that well. r = max(4 s / m, 2%).
  - The test's own limits contain 1 (it claims agreement): from min(m, 1) / (1+r)
    to max(m, 1) * (1+r), so a move towards the reference never fails.
  - They do not (a known gap): m / (1+r) to m * (1+r), so a move either way is seen.
  - They run from 0 to less than 1 (a shape distance): 0 to m + max(4 s, 0.01).
  - Limits wider than the test's own are used only where the seeds need them, and
    are listed: look at why before committing one.
  - s over half of m (no useful statistics), or the test wants one exact value:
    it keeps its own.
A comparison whose seeds all read the same is exact; it gets the 2%.
"""
import argparse
import concurrent.futures as cf
import json
import math
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import validation_ledger as ledger  # noqa: E402

ROOT = ledger.ROOT
TABLES = ROOT / "tests/validation/seeds"
MIN_SEEDS = 6
# Checks of stored data against a table: no seed in them, and their limits are
# what the evaluated data are believed to.
DATA_SUITES = {
    "electron_radiative_split",
    "hadron_xs_collapse",
    "neutron_light_ion_measurements",
    "neutron_thermal_absorption",
    "nist_photon_attenuation",
    "xs_reference_nist",
}
SHIFT_CALL = "        state = state.wrapping_add(srtc_seed_shift());\n"
SHIFT_FN = """
/// SRTC_SEED_SHIFT=k moves every seed by a fixed 64-bit number; 0 or unset: none.
fn srtc_seed_shift() -> u64 {
    extern crate std;
    static SHIFT: std::sync::OnceLock<u64> = std::sync::OnceLock::new();
    *SHIFT.get_or_init(|| {
        let k: u64 = std::env::var("SRTC_SEED_SHIFT").ok().map_or(0, |v| v.parse().expect("SRTC_SEED_SHIFT"));
        if k == 0 { return 0; }
        let mut z = k.wrapping_mul(0x9E37_79B9_7F4A_7C15);
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    })
}
"""


def patched_rand_core(work):
    """A copy of the locked `rand_core` whose `seed_from_u64` takes the shift."""
    meta = json.loads(subprocess.run(
        ["cargo", "metadata", "--format-version=1", "--locked"],
        cwd=ROOT, check=True, capture_output=True, text=True).stdout)
    src = [Path(p["manifest_path"]).parent for p in meta["packages"]
           if p["name"] == "rand_core" and p["version"].startswith("0.6.")]
    if len(src) != 1:
        sys.exit(f"seed_bands: expected one rand_core 0.6, found {src}")
    out = work / "rand_core"
    if not out.exists():
        shutil.copytree(src[0], out)
        lib = out / "src/lib.rs"
        text = lib.read_text()
        at = "        let mut seed = Self::Seed::default();\n        let mut iter"
        if text.count(at) != 1:
            sys.exit("seed_bands: rand_core's seed_from_u64 is not as expected")
        lib.write_text(text.replace(at, SHIFT_CALL + at) + SHIFT_FN)
    return out


def build(suites, work):
    """Build the suites in a copy of the tracked files, so the patch leaves the
    checkout's Cargo.lock alone."""
    tree = work / "tree"
    tree.mkdir(parents=True, exist_ok=True)
    files = subprocess.run(["git", "ls-files", "-z"], cwd=ROOT, check=True, capture_output=True).stdout
    subprocess.run(["rsync", "-a", "--from0", "--files-from=-", "--ignore-missing-args", f"{ROOT}/", f"{tree}/"],
                   input=files, check=True)
    data = tree / "data/processed"
    if not data.exists():
        data.symlink_to((ROOT / "data/processed").resolve())
    cmd = ["cargo", "--config", f"patch.crates-io.rand_core.path='{patched_rand_core(work)}'",
           "test", "--release", "--features", "geometry_3d", "--no-run", "--message-format=json"]
    for s in suites:
        cmd += ["--test", s["name"]]
    env = dict(os.environ, CARGO_TARGET_DIR=str(work / "target"), SRTC_SKIP_DATA_BUILD="1")
    p = subprocess.run(cmd, cwd=tree, env=env, stdout=subprocess.PIPE, text=True)
    if p.returncode:
        sys.exit("seed_bands: the build failed")
    exes = {}
    for line in p.stdout.splitlines():
        msg = json.loads(line) if line.startswith("{") else {}
        if msg.get("executable"):
            exes[msg["target"]["name"]] = msg["executable"]
    return tree, exes


def run(suites, args):
    tree, exes = build(suites, args.work)
    out = args.work / "out"
    recorded = ledger.load_ledger()["suites"]
    threads = max(1, (os.cpu_count() or 1) // args.jobs)
    suites = sorted(suites, key=lambda s: -(recorded.get(s["name"], {}).get("duration_s") or 60))
    todo = [(s, k) for k in range(1, args.seeds + 1) for s in suites
            if not (out / s["name"] / f"{k}.json").exists()]
    print(f"==> {len(todo)} runs, {args.jobs} at a time, {threads} threads each", flush=True)

    def one(job):
        suite, k = job
        d = out / suite["name"]
        d.mkdir(parents=True, exist_ok=True)
        rec = d / f"{k}.jsonl"
        rec.unlink(missing_ok=True)
        env = dict(os.environ, SRTC_VALIDATION_RECORD=str(rec), SRTC_REQUIRE_DATA="1", SRTC_LIBRARY_CACHE="1",
                   SRTC_SEED_STUDY="1", SRTC_SEED_SHIFT=str(k), RAYON_NUM_THREADS=str(threads))
        cmd = [exes[suite["name"]], "--show-output"] + ([suite["filter"]] if suite.get("filter") else [])
        t0 = time.time()
        with open(d / f"{k}.log", "w") as log:
            rc = subprocess.run(cmd, cwd=tree, env=env, stdout=log, stderr=subprocess.STDOUT).returncode
        print(f"{suite['name']:36} seed {k} exit {rc} {time.time() - t0:6.0f} s", flush=True)
        if rc >= 0:  # killed by a signal is not a result
            (d / f"{k}.json").write_text(json.dumps({"rc": rc}))

    with cf.ThreadPoolExecutor(args.jobs) as pool:
        list(pool.map(one, todo))


def outward(v, rounding):
    """`v` at four significant digits, rounded with `math.floor` or `math.ceil`."""
    if v <= 0:
        return 0.0
    unit = 10.0 ** (3 - math.floor(math.log10(v)))
    return rounding(v * unit) / unit


def limits(x, lo, hi):
    """(lo, hi, mean, sd, wider than the test's own) by the rule above."""
    n = len(x)
    m = sum(x) / n
    sd = math.sqrt(sum((a - m) ** 2 for a in x) / (n - 1))
    s = 1.3 * sd
    if lo == hi:
        return None, None, m, sd, False
    lo = 0.0 if lo is None else lo
    hi = math.inf if hi is None else hi
    if lo == 0 and hi < 1:
        top = outward(max(min(m + max(4 * s, 0.01), hi), m + 4 * s), math.ceil)
        return 0.0, top, m, sd, top > hi + 1e-4
    if m <= 0 or sd > 0.5 * m:
        return None, None, m, sd, False
    spread = 1 + 4 * s / m
    r = max(spread, 1.02)
    agrees = lo <= 1 <= hi
    a = (min(m, 1) if agrees else m) / r
    b = (max(m, 1) if agrees else m) * r
    # Past the test's own limits only as far as the seeds themselves reach.
    a = outward(max(a, min(lo, m / spread)), math.floor)
    b = outward(min(b, max(hi, m * spread)), math.ceil)
    return a, b, m, sd, a < lo - 0.002 or b > hi + 0.002


def table(suites, args):
    TABLES.mkdir(exist_ok=True)
    for suite in suites:
        name = suite["name"]
        if name in DATA_SUITES:
            continue
        x, own = {}, {}
        seeds = 0
        for f in sorted((args.work / "out" / name).glob("*.jsonl")):
            if not f.with_suffix(".json").exists():
                continue
            seeds += 1
            for line in f.read_text().splitlines():
                r = json.loads(line)
                if r["ratio"] is None:
                    sys.exit(f"seed_bands: {name}: a run has no value for: {r['case']}")
                if own.setdefault(r["case"], (r["lo"], r["hi"])) != (r["lo"], r["hi"]):
                    sys.exit(f"seed_bands: {name}: two different comparisons are called: {r['case']}")
                x.setdefault(r["case"], []).append(r["ratio"])
        if not x:
            continue
        # A test that stops at its first failed comparison leaves the later ones
        # without that seed.
        few = [c for c, v in x.items() if len(v) < MIN_SEEDS]
        if few:
            sys.exit(f"seed_bands: {name}: fewer than {MIN_SEEDS} seeds for: {few[0]}")
        rows = []
        for case, v in sorted(x.items()):
            lo, hi, m, sd, wider = limits(v, *own[case])
            rows.append("\t".join(["-" if lo is None else f"{lo:.4g}", "-" if hi is None else f"{hi:.4g}",
                                   f"{m:.4g}", f"{sd:.2g}", str(len(v)), case]))
            if wider:
                print(f"{name}: {case}: seeds {m:.3f} ± {sd:.3f} need [{lo:.3g}, {hi:.3g}], "
                      f"the test allows {list(own[case])}")
        (TABLES / f"{name}.tsv").write_text(
            "# Written by scripts/seed_bands.py, which states the rule. Ratios over independent seeds.\n"
            "lo\thi\tmean\tsd\tseeds\tcase\n" + "\n".join(rows) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["run", "table"])
    ap.add_argument("suites", nargs="*")
    ap.add_argument("--seeds", type=int, default=8)
    ap.add_argument("--jobs", type=int, default=4, help="runs at once; a 3D suite needs 10 to 25 GB each")
    ap.add_argument("--work", type=Path, default=ROOT / "target/seed-bands")
    args = ap.parse_intermixed_args()
    args.work = args.work.resolve()
    suites = [s for s in ledger.load_manifest() if not s.get("package")]
    unknown = set(args.suites) - {s["name"] for s in suites}
    if unknown:
        sys.exit(f"seed_bands: not in {ledger.MANIFEST.name}: {', '.join(sorted(unknown))}")
    if args.suites:
        suites = [s for s in suites if s["name"] in args.suites]
    if args.command == "run":
        run(suites, args)
    table(suites, args)


if __name__ == "__main__":
    main()
