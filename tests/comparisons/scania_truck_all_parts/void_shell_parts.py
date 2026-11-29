#!/usr/bin/env python3
"""Void CAD parts whose mesh encloses far more volume than their B-rep solid.

Automotive and aerospace CAD routinely models sheet metal as zero-thickness
*surfaces* rather than solids. OCCT cannot form a solid from such a body, so the
import marks it `degraded` with a null B-rep volume, and SRTC's runtime falls
back to generalized-winding-number containment — which classifies the entire
enclosed cavity as solid material.

On the Scania-8x4 that turns the hollow cab (`Scania topline`, 374,057 cm2 of
~1 mm skin) into a 14.3 million cm3 metal billet: 98% of the whole model's
mesh-vs-B-rep volume excess, and a ~96,000x overstatement of dose behind it.

This rewrites the offending cells to material 0 (void). Voiding a real 1 mm skin
understates shielding slightly; leaving it in overstates it by five orders of
magnitude. Every other part in this model is within 1.0-1.9x of its true volume
and is left untouched.

Usage:
    python3 void_shell_parts.py --geo <artifact.geo> \
        --deck truck_al.mcnp --out truck_al_voided.mcnp
"""

import argparse
import json
import pathlib
import re
import sys

# Void a part when its mesh volume exceeds its B-rep volume by more than this,
# or when the B-rep has no volume at all (an unclosable surface body).
DEFAULT_RATIO = 3.0


def pathological_parts(report, ratio_limit):
    """-> {part_id: (name, brep_cm3, mesh_cm3, reason)}"""
    bad = {}
    for p in report["parts"]:
        brep = p["brep"].get("volume_cm3")
        mesh = p["mesh"].get("volume_cm3") or 0.0
        if not brep or brep <= 0.0:
            if mesh > 0.0:
                bad[p["id"]] = (p["name"], brep, mesh, "no B-rep solid (surface body)")
        elif mesh / brep > ratio_limit:
            bad[p["id"]] = (p["name"], brep, mesh,
                            f"mesh/B-rep volume = {mesh / brep:.1f}x")
    return bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--geo", required=True, type=pathlib.Path)
    ap.add_argument("--deck", required=True, type=pathlib.Path)
    ap.add_argument("--out", required=True, type=pathlib.Path)
    ap.add_argument("--ratio", type=float, default=DEFAULT_RATIO)
    args = ap.parse_args()

    report = json.loads((args.geo / "import_report.json").read_text())
    bad = pathological_parts(report, args.ratio)
    if not bad:
        print("no pathological parts found", file=sys.stderr)

    # instance index -> prototype part id, in the order emit-deck wrote cells.
    parts = report["parts"]
    by_id = {p["id"]: p for p in parts}
    proto_of = []
    for inst in report["assembly"]["instances"]:
        pr = inst["prototype"]
        proto_of.append(pr if isinstance(pr, str) else parts[pr]["id"])

    for pid, (name, brep, mesh, reason) in bad.items():
        brep_s = f"{brep:,.0f}" if brep else "null"
        n = sum(1 for p in proto_of if p == pid)
        print(f"voiding {pid} {name!r}: {reason} "
              f"(B-rep {brep_s} cm3, mesh {mesh:,.0f} cm3, {n} instance(s))",
              file=sys.stderr)

    # emit-deck writes one cell per instance, numbered 1..N in instance order.
    cell_re = re.compile(r"^(\d+)\s+(\d+)\s+(-?[\d.eE+-]+)\s+(-\d+)\s+(imp=.*)$")
    out_lines = []
    voided = 0
    for line in args.deck.read_text().splitlines():
        m = cell_re.match(line)
        if m:
            cell = int(m.group(1))
            if 1 <= cell <= len(proto_of) and proto_of[cell - 1] in bad:
                pid = proto_of[cell - 1]
                comment = line.split("$", 1)[1].strip() if "$" in line else ""
                out_lines.append(
                    f"{cell} 0 {m.group(4)} {m.group(5).split('$')[0].strip()} "
                    f"$ VOIDED surface-body shell ({pid}) — {comment}"
                )
                voided += 1
                continue
        out_lines.append(line)

    header = [
        "c Shell parts voided by void_shell_parts.py: CAD surface bodies whose",
        "c winding-number containment would otherwise fill their cavity with metal.",
    ]
    args.out.write_text("\n".join(out_lines[:1] + header + out_lines[1:]) + "\n")
    print(f"wrote {args.out} ({voided} cell(s) voided of {len(proto_of)})", file=sys.stderr)


if __name__ == "__main__":
    main()
