#!/usr/bin/env python3
"""Validation ledger: skip a comparison suite whose inputs have not changed.

A suite's result is a function of the transport code, the cross-section
sources, the suite's own test file and the reference files it reads. This
script digests those, and keeps the measured SRTC/reference ratios of the last
passing run under that digest in tests/validation/ledger.json (committed).

    status   which suites are current, which are stale and why
    check    exit 1 if any suite is stale (the hosted-CI gate; seconds, no build)
    run      run the stale suites (or --all / named ones), record on pass
    table    the recorded comparisons as a Markdown table

What the digest is for: deciding what to SKIP. It is not evidence a result is
right. A stale suite must be rerun on a machine that can afford it and the
ledger committed with the change, so the diff shows which numbers moved.

What it deliberately does not cover:
  - The built library's bytes (data/processed is untracked). The cross-section
    SOURCE digest is hashed; `srtc data status` is the check that the library
    on disk was built from it.
  - Seeds other than each suite's default. A result that only passes on its
    seed is still caught only by a multi-seed run.

Engine scope is one digest for the whole main crate plus the geometry crate.
The 1D and 3D stacks import each other (mc3d uses transport, io uses mc3d), so
a narrower per-suite scope could mark a changed result current. The per-engine
digests are recorded beside it for information: they say WHICH engine moved.
"""
import argparse
import concurrent.futures
import datetime
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
import time
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MANIFEST = ROOT / "tests/validation/suites.toml"
LEDGER = ROOT / "tests/validation/ledger.json"
SCHEMA = 1

# Everything that can change what a transport run computes.
ENGINE_PATHS = [
    "src",
    "crates/geometry/src",
    "crates/geometry/Cargo.toml",
    "srtc-data/Cargo.toml",
    "build.rs",
    "Cargo.toml",
    "Cargo.lock",
    "rust-toolchain.toml",
]
# Informational split of the same files.
ENGINE_PARTS = {
    "transport_1d": ["src/transport"],
    "mc3d": ["src/mc3d", "src/adjoint"],
    "geometry": ["crates/geometry/src"],
    "physics": ["src/physics"],
}
# Environment that changes a run without changing a file. Recording refuses
# to store a result produced with any of these set.
NEUTRAL_ENV = {
    "SRTC_VALIDATION_RECORD",
    "SRTC_DATA_DIR",
    "SRTC_REQUIRE_DATA",
    "SRTC_BIN",
    "SRTC_CAD_BIN",
    "SRTC_WORK_DIR",
    "SRTC_GIT_COMMIT",
    "SRTC_SKIP_DATA_BUILD",
    "SRTC_CI_SKIP_CAD",
    "SRTC_CI_SKIP_WEB",
    # Caches loaded libraries within a process; the bytes read are the same.
    "SRTC_LIBRARY_CACHE",
}


def git(*args):
    return subprocess.run(
        ["git", *args], cwd=ROOT, check=True, capture_output=True, text=True
    ).stdout


def tracked(paths):
    """Tracked files under `paths`, sorted bytewise. Untracked scratch is
    ignored, so a stray output file cannot change a digest."""
    out = subprocess.run(
        ["git", "ls-files", "-z", "--", *paths],
        cwd=ROOT, check=True, capture_output=True,
    ).stdout
    return sorted(p for p in out.decode().split("\0") if p)


def digest(paths):
    """SHA-256 over (path, working-tree bytes) of every tracked file."""
    h = hashlib.sha256()
    for rel in tracked(paths):
        f = ROOT / rel
        h.update(rel.encode() + b"\0")
        if f.is_file():
            data = f.read_bytes()
            h.update(str(len(data)).encode() + b"\0" + data)
        else:
            h.update(b"<deleted>\0")
    return h.hexdigest()[:16]


def data_digest():
    r = subprocess.run(
        ["bash", str(ROOT / "scripts/data_version.sh")],
        cwd=ROOT, capture_output=True, text=True,
    )
    if r.returncode != 0 or not r.stdout.strip():
        sys.exit(f"validation_ledger: scripts/data_version.sh failed: {r.stderr.strip()}")
    return r.stdout.strip()


def suite_inputs(suite):
    """The suite's test file, any `inputs` the manifest names, and every
    tracked path the test file mentions in a string literal (its reference
    curves and spectra)."""
    name = suite["name"]
    pkg_dir = suite.get("dir", "tests")
    test_file = f"{pkg_dir}/{name}.rs"
    if not (ROOT / test_file).is_file():
        sys.exit(f"validation_ledger: {test_file} does not exist (suite '{name}')")
    paths = {test_file, *suite.get("inputs", [])}
    # Its limits as measured over several seeds (scripts/seed_bands.py).
    seeds = f"tests/validation/seeds/{name}.tsv"
    if tracked([seeds]):
        paths.add(seeds)
    text = (ROOT / test_file).read_text()
    for lit in set(re.findall(r'"([A-Za-z0-9_.\-]+(?:/[A-Za-z0-9_.\-]+)+)"', text)):
        if (ROOT / lit).exists() and tracked([lit]):
            paths.add(lit)
    return sorted(paths)


def load_manifest():
    with open(MANIFEST, "rb") as f:
        return tomllib.load(f)["suite"]


def load_ledger():
    if LEDGER.is_file():
        return json.loads(LEDGER.read_text())
    return {"schema": SCHEMA, "suites": {}}


def save_ledger(ledger):
    ledger["suites"] = dict(sorted(ledger["suites"].items()))
    LEDGER.write_text(json.dumps(ledger, indent=1, sort_keys=False) + "\n")


class Keys:
    def __init__(self):
        self.engine = digest(ENGINE_PATHS)
        self.data = data_digest()
        self.parts = {k: digest(v) for k, v in ENGINE_PARTS.items()}

    def for_suite(self, suite):
        inputs = suite_inputs(suite)
        comp = {"engine": self.engine, "data": self.data, "suite": digest(inputs)}
        key = hashlib.sha256(json.dumps(comp, sort_keys=True).encode()).hexdigest()[:16]
        return key, comp, inputs


def why_stale(entry, comp, parts):
    if entry is None:
        return "never recorded"
    old = entry.get("components", {})
    reasons = []
    if old.get("engine") != comp["engine"]:
        moved = [k for k, v in parts.items() if entry.get("engine_parts", {}).get(k) != v]
        reasons.append("engine" + (f" ({', '.join(moved)})" if moved else " (shared code)"))
    if old.get("data") != comp["data"]:
        reasons.append("cross-section sources")
    if old.get("suite") != comp["suite"]:
        reasons.append("test or reference files")
    return ", ".join(reasons) or "key mismatch"


def statuses(selected=None):
    keys = Keys()
    ledger = load_ledger()
    rows = []
    for suite in load_manifest():
        if selected and suite["name"] not in selected:
            continue
        key, comp, inputs = keys.for_suite(suite)
        entry = ledger["suites"].get(suite["name"])
        current = entry is not None and entry.get("key") == key
        rows.append({
            "suite": suite, "key": key, "comp": comp, "inputs": inputs,
            "entry": entry, "current": current,
            "why": None if current else why_stale(entry, comp, keys.parts),
        })
    if selected:
        unknown = set(selected) - {r["suite"]["name"] for r in rows}
        if unknown:
            sys.exit(f"validation_ledger: not in {MANIFEST.name}: {', '.join(sorted(unknown))}")
    return keys, ledger, rows


def cmd_status(args):
    _, _, rows = statuses(args.suites)
    for r in rows:
        e = r["entry"]
        if r["current"]:
            n = len(e.get("results", []))
            print(f"current  {r['suite']['name']:<36} {e['recorded_at'][:10]}  "
                  f"{n} comparison{'s' * (n != 1)}, {e['duration_s']:.0f} s saved")
            for why in e.get("skipped", []):
                print(f"         ^ SKIPPED when recorded: {why}")
        else:
            print(f"STALE    {r['suite']['name']:<36} {r['why']}")
    stale = [r for r in rows if not r["current"]]
    print(f"\n{len(rows) - len(stale)} current, {len(stale)} stale")
    partial = [r["suite"]["name"] for r in rows if r["current"] and r["entry"].get("skipped")]
    if partial:
        print(
            f"{len(partial)} current suite{'s' * (len(partial) != 1)} skipped part of "
            f"{'themselves' if len(partial) != 1 else 'itself'} when recorded, so that part is "
            f"unchecked: {', '.join(partial)}\n"
            "Supply the missing input and rerun them by name with --no-skips."
        )
    return 1 if (args.fail_on_stale and stale) else 0


def cmd_check(args):
    args.fail_on_stale = True
    rc = cmd_status(args)
    if rc:
        print(
            "\nA stale suite's recorded result no longer describes this tree.\n"
            "Rerun on a machine with the physics libraries and commit the ledger:\n"
            "    ./scripts/validation_ledger.py run",
            file=sys.stderr,
        )
    return rc


def cargo_base(package):
    cmd = ["cargo", "test", "--release"]
    if package:
        cmd += ["-p", package]
    else:
        cmd += ["--features", "geometry_3d"]
    return cmd


def build_test_binaries(suites):
    """Compile every suite's test binary in one cargo call per package (cargo
    links them in parallel) and return {suite name: executable}. Running the
    executables directly lets several suites run at once without contending
    for cargo's build lock."""
    exes = {}
    by_pkg = {}
    for s in suites:
        by_pkg.setdefault(s.get("package"), []).append(s["name"])
    for pkg, names in by_pkg.items():
        cmd = cargo_base(pkg) + ["--no-run", "--message-format=json"]
        for n in names:
            cmd += ["--test", n]
        p = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
        if p.returncode != 0:
            sys.exit(f"validation_ledger: building test binaries failed:\n{p.stderr[-3000:]}")
        for line in p.stdout.splitlines():
            if not line.startswith("{"):
                continue
            msg = json.loads(line)
            if msg.get("executable") and msg.get("target", {}).get("name") in names:
                exes[msg["target"]["name"]] = msg["executable"]
    missing = [s["name"] for s in suites if s["name"] not in exes]
    if missing:
        sys.exit(f"validation_ledger: no test executable for {', '.join(missing)}")
    return exes


def skip_reasons(output):
    """The distinct `skip: <reason>` lines a suite printed, in first-seen order.

    Every test that returns early for a missing input prints one
    (`testsupport::note_skip`, or `eprintln!("skip: ...")` for inputs the
    physics library does not guarantee, such as a gitignored CAD import). Such
    a test still PASSES, so without this the ledger recorded "2 passed" for a
    suite that had compared nothing: `scania_truck_all_parts` did exactly that
    from 2026-12-03 to 2026-12-15 while its ratios drifted out of band.
    """
    seen = []
    for line in output.splitlines():
        m = re.match(r"\s*skip: (.+)", line)
        if m and m.group(1).strip() not in seen:
            seen.append(m.group(1).strip())
    return seen


def run_one(suite, exe, threads):
    """Run one suite's binary; return (returncode, stdout+stderr, results, seconds)."""
    with tempfile.TemporaryDirectory() as tmp:
        record = Path(tmp) / "record.jsonl"
        env = dict(
            os.environ,
            SRTC_VALIDATION_RECORD=str(record),
            SRTC_REQUIRE_DATA="1",
            SRTC_LIBRARY_CACHE="1",
            RAYON_NUM_THREADS=str(threads),
        )
        # --show-output: a passing test's "skip: ..." line is otherwise captured
        # and thrown away, and a suite that skipped everything looks like a pass.
        cmd = [exe, "--show-output"] + ([suite["filter"]] if suite.get("filter") else [])
        pkg_dir = ROOT / suite["dir"].rsplit("/tests", 1)[0] if suite.get("package") else ROOT
        t0 = time.time()
        p = subprocess.run(cmd, cwd=pkg_dir, env=env, capture_output=True, text=True)
        dt = time.time() - t0
        results = []
        if p.returncode == 0 and record.is_file():
            results = [json.loads(l) for l in record.read_text().splitlines() if l.strip()]
        return p.returncode, p.stdout + p.stderr, results, dt


def cmd_run(args):
    stray = sorted(k for k in os.environ if k.startswith("SRTC_") and k not in NEUTRAL_ENV)
    if stray:
        sys.exit(
            "validation_ledger: refusing to record with these set, since they "
            f"change a run without changing a file: {', '.join(stray)}"
        )
    keys, ledger, rows = statuses(args.suites)
    todo = [r for r in rows if args.all or args.suites or not r["current"]]
    if not todo:
        print("every suite is current; nothing to run")
        return 0
    commit = git("rev-parse", "--short", "HEAD").strip()
    t_start = time.time()
    print(f"==> building {len(todo)} test binaries", flush=True)
    exes = build_test_binaries([r["suite"] for r in todo])
    # Longest first (last recorded duration), so the long poles start at once
    # and the short suites fill in around them.
    todo.sort(key=lambda r: -((r["entry"] or {}).get("duration_s") or 60.0))
    jobs = max(1, min(args.jobs, len(todo)))
    budget = int(os.environ.get("RAYON_NUM_THREADS") or os.cpu_count() or 1)
    threads = max(1, budget // jobs)
    print(f"==> running {len(todo)} suites, {jobs} at a time, {threads} threads each", flush=True)
    failed = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = {pool.submit(run_one, r["suite"], exes[r["suite"]["name"]], threads): r for r in todo}
        for fut in concurrent.futures.as_completed(futures):
            r = futures[fut]
            suite = r["suite"]
            name = suite["name"]
            rc, out, results, dt = fut.result()
            if rc != 0:
                tail = "\n".join(out.splitlines()[-25:])
                print(f"==> {name}\n    FAILED after {dt:.0f} s — ledger entry left as it was\n{tail}", flush=True)
                failed.append(name)
                continue
            # Tests in one binary run on parallel threads, so sort for a
            # stable diff.
            results.sort(key=lambda x: (x["case"], x["lo"], x["hi"]))
            counts = re.findall(r"test result: ok\. (\d+) passed; 0 failed; (\d+) ignored", out)
            # Inputs may have been edited while the suite ran; a key computed
            # before the run would then describe a tree that was never tested.
            key_after, _, _ = Keys().for_suite(suite)
            if key_after != r["key"]:
                print(f"==> {name}\n    inputs changed during the run — not recorded", flush=True)
                failed.append(name)
                continue
            skipped = skip_reasons(out)
            if skipped and args.no_skips:
                print(f"==> {name}\n    SKIPPED part of itself (--no-skips) — ledger entry left as it was", flush=True)
                for why in skipped:
                    print(f"      skip: {why}", flush=True)
                failed.append(name)
                continue
            ledger["suites"][name] = {
                "key": r["key"],
                "components": r["comp"],
                "engine_parts": keys.parts,
                "inputs": r["inputs"],
                "recorded_at": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                "commit": commit,
                "cores": os.cpu_count(),
                "threads": threads,
                "duration_s": round(dt, 1),
                "passed": sum(int(a) for a, _ in counts),
                "ignored": sum(int(b) for _, b in counts),
                "results": results,
            }
            # Only when there is something to say, so an entry that skipped
            # nothing reads exactly as it did before this key existed.
            if skipped:
                ledger["suites"][name]["skipped"] = skipped
            save_ledger(ledger)
            print(f"==> {name}\n    ok in {dt:.0f} s, {len(results)} comparison(s) recorded", flush=True)
            for why in skipped:
                print(f"    SKIPPED: {why}", flush=True)
    print(f"\nwall {time.time() - t_start:.0f} s for {len(todo)} suites", flush=True)
    if failed:
        print(f"\nfailed: {', '.join(sorted(failed))}", file=sys.stderr)
        return 1
    return 0


def fmt(x):
    return "—" if x is None else f"{x:.3g}"


def cmd_table(args):
    _, _, rows = statuses(args.suites)
    print("| Suite | Case | SRTC | Reference | Ratio | Band | Recorded |")
    print("|---|---|---|---|---|---|---|")
    for r in rows:
        e = r["entry"]
        name = r["suite"]["name"]
        if e is None:
            print(f"| `{name}` | — | | | | | never |")
            continue
        when = e["recorded_at"][:10] + ("" if r["current"] else " **(stale)**")
        for why in e.get("skipped", []):
            print(f"| `{name}` | **skipped:** {why} | | | | | {when} |")
        if not e["results"]:
            print(f"| `{name}` | {e['passed']} tests passed, no ratios recorded | | | | | {when} |")
        for x in e["results"]:
            print(f"| `{name}` | {x['case']} | {fmt(x['srtc'])} | {fmt(x['reference'])} | "
                  f"**{fmt(x['ratio'])}** | {fmt(x['lo'])}–{fmt(x['hi'])} | {when} |")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name, fn in [("status", cmd_status), ("check", cmd_check), ("run", cmd_run), ("table", cmd_table)]:
        p = sub.add_parser(name)
        p.add_argument("suites", nargs="*")
        p.set_defaults(fn=fn, fail_on_stale=False, all=False, no_skips=False)
        if name == "run":
            p.add_argument("--all", action="store_true", help="rerun current suites too")
            p.add_argument("--no-skips", action="store_true",
                           help="treat a suite that skipped any test for a missing input as failed, "
                                "and leave its entry alone (the on-demand full check)")
            p.add_argument("--jobs", type=int, default=4,
                           help="suites run at once; RAYON_NUM_THREADS (default: all cores) is split between them")
    args = ap.parse_args()
    sys.exit(args.fn(args))


if __name__ == "__main__":
    main()
