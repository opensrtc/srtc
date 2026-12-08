"""Turn a run into the numbers a design review asks for.

One transport run gives dose per day. From it, without running again:
mission totals, a design margin, the split by source and by arriving particle,
and an error bar from repeated seeds.

    python examples/python/02_transform_results.py
"""

import srtc
from common import HISTORIES, out_dir, trapped_environment

geo = srtc.Geometry("shielded die")
geo.add_shell(inner_radius=0.05, thickness=0.3, material="aluminum", name="shield")
geo.add_detector((0, 0, 0), name="die")

# Four seeds -> one result with a standard error from the spread between them.
per_day = srtc.replicate(
    lambda seed: srtc.adjoint(geo, trapped_environment(), histories=HISTORIES, seed=seed),
    seeds=4,
)

mission_days = 5 * 365.25
margin = 2.0
mission = per_day * mission_days            # results scale like numbers
design = mission * margin

print(f"per day      : {per_day.dose('rad')[0]:10.3f} +- {per_day.dose_se('rad')[0]:.3f} rad")
print(f"5-year total : {mission.dose('krad')[0]:10.3f} +- {mission.dose_se('krad')[0]:.3f} krad")
print(f"with x{margin:g} RDM: {design.dose('krad')[0]:10.3f} krad")

print("\nby source (5 years):")
for label, dose in mission.dose_by_source("krad").items():
    print(f"  {label:10s} {dose[0]:10.4f} krad")

print("\nby particle arriving at the die (5 years):")
for species, dose in mission.dose_by_species("krad").items():
    print(f"  {species:10s} {dose[0]:10.4f} krad")

# The same numbers as a table: CSV here, or mission.to_dataframe() with pandas.
path = out_dir("02_transform_results") / "mission_dose.csv"
mission.to_csv(path, unit="krad")
print("\nwrote", path)
