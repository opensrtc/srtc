#!/usr/bin/env python3
"""Site one silicon point detector INSIDE every placed part of a STEP import.

For each prototype mesh in `<geo>/geometry.h5`, casts a grid of axis-aligned
rays through its bounding box, collects the inside segments (entry/exit pairs
along each ray), and keeps the segment midpoint with the most clearance to the
surface — the distance to the nearest hit along the six axis directions from
that point. The point is found once per prototype, in prototype coordinates,
and mapped through every instance's placement transform, so each of the
assembly's placed instances gets a point inside its own copy of the part.

Containment here is a ray-parity estimate on the tessellation. The engine is
the arbiter: `run_study.py` checks that the adjoint run resolves every
detector to its own instance's cell and reports any that do not (an
overlapping neighbour, or a non-watertight part whose parity misleads).

Usage:
    python3 site_all_parts.py --geo ../../../test_geometry/scania_coarse.geo \
        --out detectors_all_parts.csv
"""
import argparse
import csv
import json
import pathlib

import h5py
import numpy as np

EPS = 1e-9


def ray_hits(orig, d, v0, e1, e2):
    """Distances t > 0 along ray (orig, unit axis d) to every triangle hit
    (Möller–Trumbore, vectorised over triangles)."""
    p = np.cross(d, e2)
    det = np.einsum("ij,ij->i", e1, p)
    ok = np.abs(det) > 1e-14
    inv = np.zeros_like(det)
    inv[ok] = 1.0 / det[ok]
    s = orig - v0
    u = np.einsum("ij,ij->i", s, p) * inv
    q = np.cross(s, e1)
    v = (q @ d) * inv
    t = np.einsum("ij,ij->i", e2, q) * inv
    m = ok & (u >= 0) & (v >= 0) & (u + v <= 1) & (t > EPS)
    ts = np.sort(t[m])
    # A ray through a shared edge or vertex hits both triangles at the same t.
    if ts.size:
        ts = ts[np.concatenate([[True], np.diff(ts) > 1e-7])]
    return ts


def interior_point(verts, tris, grid=9):
    """(point, clearance_cm, n_candidates) for one prototype mesh, or None."""
    v0 = verts[tris[:, 0]]
    e1 = verts[tris[:, 1]] - v0
    e2 = verts[tris[:, 2]] - v0
    lo, hi = verts.min(0), verts.max(0)
    span = hi - lo
    pad = 1e-3 + 1e-3 * span.max()
    axes = np.eye(3)
    cands = []
    for ax in range(3):
        a, b = [k for k in range(3) if k != ax]
        # Offset the grid off-centre so rays avoid symmetric edges and seams.
        fa = (np.arange(grid) + 0.5 + 0.137) / (grid + 0.5)
        fb = (np.arange(grid) + 0.5 + 0.291) / (grid + 0.5)
        for ua in fa:
            for ub in fb:
                o = np.empty(3)
                o[ax] = lo[ax] - pad
                o[a] = lo[a] + ua * span[a]
                o[b] = lo[b] + ub * span[b]
                ts = ray_hits(o, axes[ax], v0, e1, e2)
                for i in range(0, len(ts) - 1, 2):
                    cands.append((ts[i + 1] - ts[i], o + axes[ax] * 0.5 * (ts[i] + ts[i + 1])))
    if not cands:
        return None
    cands.sort(key=lambda c: -c[0])
    best = None
    for _, pt in cands[:24]:
        # Clearance: nearest hit along ±x, ±y, ±z. An odd hit count along +x
        # (parity) confirms the point is inside a closed surface.
        dists, inside = [], True
        for ax in range(3):
            for sgn in (1.0, -1.0):
                ts = ray_hits(pt, sgn * axes[ax], v0, e1, e2)
                if sgn > 0 and ax == 0 and len(ts) % 2 == 0:
                    inside = False
                dists.append(ts[0] if ts.size else 0.0)
        if not inside:
            continue
        clr = min(dists)
        if best is None or clr > best[1]:
            best = (pt, clr)
    if best is None:
        return None
    return best[0], best[1], len(cands)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--geo", type=pathlib.Path, required=True)
    ap.add_argument("--out", type=pathlib.Path, required=True)
    ap.add_argument("--grid", type=int, default=9, help="rays per side per axis")
    a = ap.parse_args()

    report = json.loads((a.geo / "import_report.json").read_text())
    names = {p["id"]: p["name"] for p in report["parts"]}
    outcome = {p["id"]: p["outcome"] for p in report["parts"]}
    with h5py.File(a.geo / "geometry.h5", "r") as h5:
        keys = sorted(h5["parts"].keys())
        paths = [p.decode() if isinstance(p, bytes) else p for p in h5["instances/path"][:]]
        protos = h5["instances/prototype"][:]
        transforms = h5["instances/transform"][:]
        local = {}
        for k in keys:
            g = h5["parts"][k]
            got = interior_point(g["vertices"][:], g["triangles"][:].astype(np.int64), a.grid)
            local[k] = got
            if got is None:
                print(f"  {k} {names.get(k, '')!r}: no interior point found")

    rows, unsited = [], 0
    for i, (path, proto, t) in enumerate(zip(paths, protos, transforms)):
        key = keys[proto]
        got = local[key]
        cell = i + 1  # emit-deck: cell k is instance k-1
        if got is None:
            unsited += 1
            continue
        m = np.asarray(t, float).reshape(3, 4)
        p = m[:, :3] @ got[0] + m[:, 3]
        rows.append({
            "detector": f"inst{i:03d}", "instance": i, "cell": cell, "part": key,
            # Commas replaced so the CSV reads with a plain split (the gated
            # Rust test does): a few CAD part names carry them.
            "part_name": names.get(key, "").replace(",", ";"),
            "mesh_outcome": outcome.get(key, ""),
            "path": path.replace(",", ";"), "x_cm": f"{p[0]:.5f}", "y_cm": f"{p[1]:.5f}", "z_cm": f"{p[2]:.5f}",
            "clearance_cm": f"{got[1]:.5f}",
        })
    with a.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} of {len(paths)} instances sited ({unsited} without an interior "
          f"point) -> {a.out}")


if __name__ == "__main__":
    main()
