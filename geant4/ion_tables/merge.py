#!/usr/bin/env python3
"""Merge ion_tables' per-projectile outputs into data/reference/ion_frag.

Usage: merge.py <generator_out_dir> [repo_root]
Writes xs.csv, yields.csv, spectra.csv, frags.csv (sorted, with headers).
"""
import pathlib
import sys

src = pathlib.Path(sys.argv[1])
repo = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else pathlib.Path(__file__).resolve().parents[2]
dst = repo / "data/reference/ion_frag"
dst.mkdir(parents=True, exist_ok=True)

HEAD = {
    "xs": "projectile,z,energy_mev_per_nucleon,sigma_inelastic_barn",
    "yields": "projectile,target_z,energy_mev_per_nucleon,product,multiplicity_per_reaction,mean_velocity_ratio",
    "spectra": "projectile,target_z,energy_mev_per_nucleon,product,dn_dx_on_log_x_1e-4_to_10_12_per_decade",
    "frags": "projectile,target_z,energy_mev_per_nucleon,fragment,yield_per_reaction,mean_velocity_ratio",
}


def proj_key(tag):
    order = {"deuteron": (1, 2), "triton": (1, 3), "he3": (2, 3), "alpha": (2, 4)}
    if tag in order:
        return order[tag]
    _, z, a = tag.split(":")
    return (int(z), int(a))


for kind, head in HEAD.items():
    rows = []
    for f in sorted(src.glob(f"{kind}_*.csv")):
        rows += [ln.rstrip("\n") for ln in open(f) if ln.strip()]
    if not rows:
        sys.exit(f"no {kind}_*.csv in {src}")

    def key(ln):
        c = ln.split(",")
        return (proj_key(c[0]), int(c[1]), float(c[2]), c[3] if len(c) > 3 else "")

    rows.sort(key=key)
    with open(dst / f"{kind}.csv", "w") as out:
        out.write(head + "\n")
        out.write("\n".join(rows) + "\n")
    projs = {r.split(",")[0] for r in rows}
    print(f"{kind}.csv: {len(rows)} rows, {len(projs)} projectiles")
