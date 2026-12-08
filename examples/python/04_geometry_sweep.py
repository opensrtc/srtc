"""Generate geometry in a loop: a shield trade study.

Dose at the centre of a spherical shell for every combination of material and
thickness, compared at equal mass. The geometry is built by a function, so the
study is a table of parameters rather than a folder of hand-edited decks.

    python examples/python/04_geometry_sweep.py
"""

import srtc
from common import HISTORIES, out_dir, trapped_environment

engine = srtc.default_engine()
environment = trapped_environment()
INNER_RADIUS_CM = 2.0


def shield(material: str, areal_g_cm2: float) -> srtc.Geometry:
    """A shell of ``material`` of the given areal density around a detector."""
    density = engine.materials.resolve(material).density_g_cm3
    geo = srtc.Geometry(f"{material} {areal_g_cm2} g/cm2")
    geo.add_shell(INNER_RADIUS_CM, areal_g_cm2 / density, material, name="shield")
    geo.add_detector((0, 0, 0), name="centre")
    return geo


def case(material: str, areal_g_cm2: float) -> dict:
    run = srtc.adjoint(shield(material, areal_g_cm2), environment, histories=HISTORIES)
    by_source = run.dose_by_source("rad")
    return {"total": run.dose("rad")[0], "protons": by_source["AP9"][0], "electrons": by_source["AE9"][0]}


table = srtc.sweep(case, {"material": ["polyethylene", "aluminum", "copper"],
                          "areal_g_cm2": [0.25, 0.5, 1.0]})

print(f"{'material':14s} {'g/cm2':>6} {'total':>10} {'protons':>10} {'electrons':>10}   rad/day")
rows = ["material,areal_g_cm2,total_rad_day,proton_rad_day,electron_rad_day"]
for params, dose in table:
    print(f"{params['material']:14s} {params['areal_g_cm2']:6.2f} {dose['total']:10.3f} "
          f"{dose['protons']:10.3f} {dose['electrons']:10.3f}")
    rows.append(f"{params['material']},{params['areal_g_cm2']},{dose['total']},{dose['protons']},{dose['electrons']}")

path = out_dir("04_geometry_sweep") / "trade_study.csv"
path.write_text("\n".join(rows) + "\n")
print("wrote", path)
