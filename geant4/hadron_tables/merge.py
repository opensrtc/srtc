#!/usr/bin/env python3
"""Merge hadron_tables' per-element outputs into data/reference/hadron_he.

Usage: merge.py <generator_out_dir> [repo_root]
Writes xs.csv, yields.csv, spectra.csv, cosines.csv (sorted, with headers).
"""
import pathlib
import sys

src = pathlib.Path(sys.argv[1])
repo = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else pathlib.Path(__file__).resolve().parents[2]
dst = repo / "data/reference/hadron_he"
dst.mkdir(parents=True, exist_ok=True)

HEAD = {
    "xs": "projectile,z,energy_mev,sigma_inelastic_barn",
    "yields": "projectile,z,energy_mev,product,multiplicity_per_reaction,mean_energy_mev",
    "spectra": "projectile,z,energy_mev,product,dn_de_per_mev_on_log_grid_0.1MeV_to_10GeV_10_per_decade",
    "cosines": "projectile,z,energy_mev,product,mean_lab_cosine_on_the_grid_of_spectra_csv",
}
for kind, head in HEAD.items():
    rows = []
    for f in sorted(src.glob(f"{kind}_z*.csv")):
        rows += [ln.rstrip("\n") for ln in open(f) if ln.strip()]
    if not rows:
        sys.exit(f"no {kind}_z*.csv in {src}")

    def key(ln):
        c = ln.split(",")
        return (c[0], int(c[1]), float(c[2]), c[3] if len(c) > 3 else "")

    rows.sort(key=key)
    with open(dst / f"{kind}.csv", "w") as out:
        out.write(head + "\n")
        out.write("\n".join(rows) + "\n")
    zs = sorted({int(r.split(",")[1]) for r in rows})
    print(f"{kind}.csv: {len(rows)} rows, Z {zs[0]}-{zs[-1]} ({len(zs)} elements)")
