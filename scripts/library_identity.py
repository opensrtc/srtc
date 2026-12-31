#!/usr/bin/env python3
"""Is this physics library the one SRTC publishes, byte for byte?

`srtc data status` says a library was built by this version of the code and has not
changed since. That still allows several different libraries: the published one, one
built with neutrons, one with a material added. data/published_library.json (written
by scripts/publish_physics_data.sh, committed) records the content digests of the
published one, so every install can be compared with it, on any platform.

    ./scripts/library_identity.py                      # data/processed/jendl-5
    ./scripts/library_identity.py --dir <library>

Prints one line. The exit status is the answer:
    0   the published library
    10  intact and current, but a different library (neutrons, other materials, ...)
    11  damaged: the files are not the ones its stamp describes
    12  missing, or not current for this code
    13  data/published_library.json is for another version of the code: cannot tell
    2   the check itself could not run
"""
import argparse
import json
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PUBLISHED, DIFFERENT, DAMAGED, NOT_CURRENT, NO_RECORD = 0, 10, 11, 12, 13


def materials_in(library_dir):
    try:
        with open(os.path.join(library_dir, "run_materials.txt")) as f:
            return len([m for m in f.read().split(",") if m.strip()])
    except OSError:
        return None


def judge(status, record, materials):
    """(exit status, sentence) for one `srtc data status` reading."""
    layers = {l["layer"]: l for l in status.get("layers", [])}
    damaged = [n for n, l in layers.items() if l.get("content") == "mismatch"]
    if damaged:
        return DAMAGED, f"damaged: the {' and '.join(damaged)} files changed after they were built"
    if status.get("status") != "current" or any(l["status"] != "current" for l in layers.values()):
        return NOT_CURRENT, f"not usable with this code: {status.get('status', 'unreadable')}"

    neutrons = status.get("neutron_data")
    kind = "charged particles only" if neutrons == "omitted" else "with neutron transport"
    if materials is not None:
        kind += f", {materials} materials"
    version = status.get("expected_version")
    if record.get("xs_source_version") != version:
        return NO_RECORD, (f"{kind}; cannot be compared, data/published_library.json is for "
                           f"{record.get('xs_source_version')} and this code is {version}")
    differs = [n for n in ("pointwise", "multigroup")
               if layers.get(n, {}).get("digest") != record[f"{n}_digest"]]
    if not differs:
        return PUBLISHED, f"the published library ({kind})"
    return DIFFERENT, f"NOT the published library: this one is {kind}; {' and '.join(differs)} differ"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--dir", default="data/processed/jendl-5")
    p.add_argument("--srtc", default=os.environ.get("SRTC_BIN", os.path.join(ROOT, "target/release/srtc")))
    p.add_argument("--record", default=os.path.join(ROOT, "data/published_library.json"))
    a = p.parse_args()
    try:
        out = subprocess.run([a.srtc, "data", "status", "--data-dir", a.dir],
                             capture_output=True, text=True, check=True).stdout
        status = json.loads(out)
        with open(a.record) as f:
            record = json.load(f)
    except (OSError, ValueError, subprocess.CalledProcessError) as e:
        print(f"could not check {a.dir}: {e}", file=sys.stderr)
        return 2
    code, sentence = judge(status, record, materials_in(a.dir))
    print(sentence)
    return code


if __name__ == "__main__":
    sys.exit(main())
