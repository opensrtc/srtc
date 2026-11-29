#!/usr/bin/env python3
"""Record and read which solver produced a comparison's SRTC data.

Every published comparison chart carries a footnote naming the solver that
produced its SRTC series: the engine digest (the same digest of the transport
sources the validation ledger keys on, tests/validation/ledger.json
`components.engine`) and the date the `srtc` binary was built. The data files
themselves record neither, so this stamps a `provenance.json` beside them
right after the runs, and the plot scripts read it back.

    python3 scripts/site_provenance.py stamp DIR [DIR ...]   # after the runs
    python3 scripts/site_provenance.py check DIR [DIR ...]   # exit 1 if stale

`stamp` refuses when the binary was not built from the sources in the working
tree — its baked-in commit (`srtc data status` → `srtc_commit`) must have the
same engine digest as the tree, and a `-dirty` binary is accepted only when the
tree's engine sources match HEAD, the commit it was built on. Otherwise the
footnote would name sources the data did not come from.

`check` (and `load`, which the plot scripts call) refuses when the engine
sources have changed since the stamp: the data then predates the solver the
page would claim, and has to be rerun before it is published.
"""
import argparse
import datetime as dt
import hashlib
import json
import os
import subprocess
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import validation_ledger as V  # noqa: E402  (one definition of the engine digest)

NAME = "provenance.json"
SRTC = os.path.join(ROOT, "target/release/srtc")
DATA_DIR = os.path.join(ROOT, "data/processed/jendl-5")


def engine_digest():
    """The ledger's engine digest of the working tree."""
    return V.digest(V.ENGINE_PATHS)


def engine_digest_at(commit):
    """The same digest, of the engine sources as committed at `commit`.

    Byte-for-byte the ledger's scheme (path NUL, length NUL, bytes, over the
    sorted tracked files), read from git objects instead of the working tree.
    """
    names = subprocess.run(
        ["git", "ls-tree", "-r", "-z", "--name-only", commit, "--", *V.ENGINE_PATHS],
        cwd=ROOT, check=True, capture_output=True,
    ).stdout.decode().split("\0")
    names = sorted(n for n in names if n)
    batch = subprocess.run(
        ["git", "cat-file", "--batch"], cwd=ROOT, check=True, capture_output=True,
        input="".join(f"{commit}:{n}\n" for n in names).encode(),
    ).stdout
    h, pos = hashlib.sha256(), 0
    for n in names:
        eol = batch.index(b"\n", pos)
        size = int(batch[pos:eol].split()[2])
        data = batch[eol + 1:eol + 1 + size]
        pos = eol + 1 + size + 1
        h.update(n.encode() + b"\0" + str(len(data)).encode() + b"\0" + data)
    return h.hexdigest()[:16]


def binary_info(srtc):
    out = subprocess.run(
        [srtc, "data", "status", "--data-dir", DATA_DIR],
        cwd=ROOT, check=True, capture_output=True, text=True,
    ).stdout
    status = json.loads(out)
    built = dt.datetime.fromtimestamp(os.path.getmtime(srtc), dt.timezone.utc)
    return status.get("srtc_commit", "unknown"), status.get("expected_version"), built


def stamp(dirs, srtc):
    tree = engine_digest()
    commit, xs_version, built = binary_info(srtc)
    base = commit.removesuffix("-dirty")
    if base == "unknown":
        sys.exit(f"{srtc} carries no commit stamp; cannot tie it to the sources")
    at_commit = engine_digest_at(base)
    if at_commit != tree:
        sys.exit(
            f"{srtc} was built at {commit}, whose engine digest is {at_commit}; the "
            f"working tree's is {tree}. Rebuild (cargo build --release --features "
            f"geometry_3d) and rerun before stamping."
        )
    record = {
        "solver": tree,
        "srtc_commit": commit,
        "srtc_built": built.strftime("%Y-%m-%d"),
        "xs_source_version": xs_version,
        "stamped_at": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    }
    for d in dirs:
        path = os.path.join(ROOT, d, NAME)
        with open(path, "w") as fh:
            json.dump(record, fh, indent=1)
            fh.write("\n")
        print(f"stamped {os.path.relpath(path, ROOT)}: solver {tree}, built {record['srtc_built']}")


def load(d):
    """The stamp for `d`, refusing one the current sources have outdated."""
    path = os.path.join(ROOT, d, NAME)
    if not os.path.isfile(path):
        raise SystemExit(
            f"{os.path.relpath(path, ROOT)} is missing: rerun that comparison, then "
            f"python3 scripts/site_provenance.py stamp {d}"
        )
    rec = json.load(open(path))
    tree = engine_digest()
    if rec["solver"] != tree:
        raise SystemExit(
            f"{d} was produced by solver {rec['solver']}, but the engine sources are "
            f"now {tree}: rerun it and stamp again before publishing"
        )
    return rec


def footnote(rec, tag="figcaption"):
    """One line of HTML for under a chart or table: a <figcaption> inside a
    <figure>, or tag="p" anywhere else."""
    return (
        f'<{tag} class="fig-foot">SRTC solver <code>{rec["solver"][:8]}</code>'
        f' &middot; built {rec["srtc_built"]}</{tag}>'
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("stamp", help="record the solver beside freshly run data")
    s.add_argument("dirs", nargs="+")
    s.add_argument("--srtc", default=SRTC)
    c = sub.add_parser("check", help="exit 1 if any stamp is missing or stale")
    c.add_argument("dirs", nargs="+")
    a = ap.parse_args()
    if a.cmd == "stamp":
        stamp(a.dirs, a.srtc)
    else:
        for d in a.dirs:
            rec = load(d)
            print(f"current  {d}: solver {rec['solver']}, built {rec['srtc_built']}")


if __name__ == "__main__":
    main()
