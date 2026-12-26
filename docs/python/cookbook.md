# Cookbook

Complete, runnable recipes. Each one is a script under
[`examples/python/`](../../examples/python/); run it from the repository root:

```bash
pip install -e ./python
python examples/python/01_detector_grid.py
```

The examples use the AP9 proton and AE9 electron spectra bundled under
`geant4/sphere_dose/spectra/` (350 km, 53°), scaled to one day. Set
`SRTC_EXAMPLE_HISTORIES=2000` for a quick, noisier run.

- [Place detectors automatically](#place-detectors-automatically)
- [Transform results](#transform-results)
- [Custom response functions](#custom-response-functions)
- [Automate geometry](#automate-geometry)
- [A beam test](#a-beam-test)
- [A dose map of a board](#a-dose-map-of-a-board)
- [Shorter recipes](#shorter-recipes)

## Place detectors automatically

[`01_detector_grid.py`](../../examples/python/01_detector_grid.py) — map the
dose over a board inside a box, with a spot shield over one corner.

```python
geo = srtc.Geometry("electronics box")
box = geo.add(srtc.Box.centered((10, 8, 4)), "aluminum", name="walls")
interior = geo.add(srtc.Box.centered((9.6, 7.6, 3.6)), None, name="interior")
geo.add(srtc.Box((1.0, 0.0, 2.0), (4.0, 3.0, 2.1)), "tungsten", name="spot_shield")

board = srtc.points.grid((-4, -3, 1.0), (4, 3, 1.0), shape=(3, 3, 1))
detectors = geo.add_detectors(board, prefix="board", inside=interior)

result = srtc.adjoint(geo, trapped_environment(), histories=20000)
result.to_csv("dose_map.csv")
```

The grid is generated, filtered to the points that really are inside the
interior, and named `board001`…; the result comes back in the same order with
each detector's position, so a dose map is one `to_csv` away.

Variations:

```python
# a depth-dose line under the +z face of a slab
geo.add_detectors(srtc.points.depths_below((0, 0, 2.0), (0, 0, -1), [0.01, 0.05, 0.1, 0.5]),
                  inside=slab)

# one detector at the centre of every silicon body
for body in geo.bodies:
    if body.material == "silicon":
        geo.add_detector(body.shape.centroid, name=body.name)

# detectors on an existing deck
geo = srtc.DeckGeometry.from_file("spacecraft.mcnp")
geo.add_detectors(srtc.points.line((0, 0, -5), (0, 0, 5), 21))
```

## Transform results

[`02_transform_results.py`](../../examples/python/02_transform_results.py) —
from one run to mission totals, margins and breakdowns, with an error bar.

```python
per_day = srtc.replicate(
    lambda seed: srtc.adjoint(geo, trapped_environment(), histories=20000, seed=seed),
    seeds=4,
)
mission = per_day * (5 * 365.25)        # five years
design = mission * 2.0                  # x2 radiation design margin

mission.dose("krad"), mission.dose_se("krad")
mission.dose_by_source("krad")          # AP9 / AE9
mission.dose_by_species("krad")         # proton / electron / photon / neutron at the die
```

Results scale and add like numbers, and the statistical error follows along.
Anything beyond scaling is ordinary numpy on the arrays the result hands you:

```python
dose = run.dose("krad")                         # numpy array, one per detector
worst = run.detector_names[int(dose.argmax())]
passing = dose * 2.0 < 100.0                    # 100 krad part, x2 margin
```

Combining environments that were run separately (same geometry and sources
layout):

```python
total = quiet_time + flare_events * 3           # three flare events over the mission
```

## Custom response functions

[`03_custom_response.py`](../../examples/python/03_custom_response.py) — three
different responses folded over one run, for a solar cell behind three cover
thicknesses.

```python
niel = srtc.Response.from_csv(
    {"proton": "data/niel/si_proton.csv", "electron": "data/niel/si_electron.csv"},
    name="Si NIEL", unit="MeV cm2/g")

hard_protons = srtc.Response.from_function(
    lambda energy_mev, particle: (energy_mev > 10.0) * 1.0, particles=("proton",))

def upset_cross_section_cm2(energy_mev, particle):
    return 1.0e-12 * (1.0 - np.exp(-np.maximum(energy_mev - 20.0, 0.0) / 30.0))
upsets = srtc.Response.from_function(upset_cross_section_cm2, particles=("proton",))

run = srtc.adjoint(geo, trapped_environment(), histories=20000)
run.dose("rad")          # ionising dose, rad/day
run.fold(niel)           # displacement-damage dose, MeV/g/day
run.fold(hard_protons)   # protons above 10 MeV, 1/cm²/day
run.fold(upsets)         # upsets per day
```

A response function receives a numpy array of energies in MeV and the particle
name, and returns the response per unit fluence. Folding costs nothing: the
transport is already done.

The repository ships NIEL curves for Si, GaAs, Ge, SiC and SiO₂ under
`data/niel/` (see [DISPLACEMENT_DAMAGE.md](../DISPLACEMENT_DAMAGE.md)); any
two-column `energy_mev,value` file works the same way.

Because the fold reuses histories sampled for dose, check its statistical
error when the response is very unlike a dose response:

```python
value, error = run.fold(upsets), run.fold_se(upsets)
```

## Automate geometry

[`04_geometry_sweep.py`](../../examples/python/04_geometry_sweep.py) — a
shield trade study at equal mass: three materials by three areal densities.

```python
def shield(material, areal_g_cm2):
    density = engine.materials.resolve(material).density_g_cm3
    geo = srtc.Geometry()
    geo.add_shell(2.0, areal_g_cm2 / density, material)
    geo.add_detector((0, 0, 0))
    return geo

def case(material, areal_g_cm2):
    run = srtc.adjoint(shield(material, areal_g_cm2), environment, histories=20000)
    return run.dose("rad")[0]

table = srtc.sweep(case, {"material": ["polyethylene", "aluminum", "copper"],
                          "areal_g_cm2": [0.25, 0.5, 1.0]})
```

Geometry built by a function is geometry you can loop over, optimise, or
generate from another tool's output. A few more patterns:

```python
# a stack of layers from a list
z = 0.0
for material, thickness in [("aluminum", 0.1), ("polyethylene", 0.5), ("aluminum", 0.05)]:
    geo.add(srtc.Box((-5, -5, z), (5, 5, z + thickness)), material)
    z += thickness

# an array of identical parts
for i in range(4):
    for j in range(3):
        geo.add(srtc.Box.centered((1.0, 1.0, 0.2), (2.5 * i, 2.5 * j, 0)), "silicon", name=f"chip_{i}_{j}")

# find the thinnest shell that meets a dose limit
lo, hi = 0.05, 2.0
for _ in range(8):
    mid = (lo * hi) ** 0.5
    if case("aluminum", mid * 2.6989) > limit_rad_per_day:
        lo = mid
    else:
        hi = mid
```

To see what was built, write the deck and open it in the viewer:
`geo.write("check.mcnp")`.

## A beam test

[`05_forward_beam.py`](../../examples/python/05_forward_beam.py) — a 100 MeV
proton beam through an aluminium degrader onto a silicon device, with a volume
tally and a 3D dose map.

```python
geo.add(srtc.Box((-5, -5, 0), (5, 5, 2.0)), "aluminum", name="degrader")
device = geo.add(srtc.Box((-0.5, -0.5, 3.0), (0.5, 0.5, 3.05)), "silicon", name="device")
geo.add_volume_detector(device)

beam = srtc.Beam("proton", 100.0, position=(0, 0, -10), direction=(0, 0, 1),
                 spread={"spatial_sigma_cm": 0.2})
result = srtc.forward(geo, beam, histories=20000, workdir="out/beam",
                      mesh_tallies=[srtc.MeshTally("dose_map", (-2, -2, -1), (4, 4, 5), (20, 20, 25),
                                                   score=("flux", "dose"))])
d = result.detector("device")
d.dose, d.dose_se, d.units["dose"]          # MeV/g per source proton
energy, flux, flux_se = result.flux("device", "proton")
```

## A CAD assembly: materials and detectors by part

Script: [`06_cad_assembly.py`](../../examples/python/06_cad_assembly.py)

An imported model has hundreds of placements of a few dozen parts. Work at the
level of the part: one line gives all six bolts a material, another puts a
detector in each of them.

```python
asm = srtc.Assembly.import_cad("examples/step/as1_assembly.stp")
print(asm.tree_text())
```

```text
as1/  (18 instance(s))
  rod-assembly/  (3 instance(s))
    nut [p0000] ×2  material=UNSET
    rod [p0001]  material=UNSET
  l-bracket-assembly/  (7 instance(s)) ×2
    nut-bolt-assembly/  (2 instance(s)) ×3
      bolt [p0002]  material=UNSET
      nut [p0000]  material=UNSET
    l-bracket [p0003]  material=UNSET
  plate [p0004]  material=UNSET
```

```python
matched = asm.assign_materials({"nut": "iron", "bolt": "iron", "rod": "iron"}, default="aluminum")
detectors = asm.add_detectors("bolt")                 # six detectors, one per placement
run = srtc.adjoint(asm, environment, histories=20000)
for (instance, det), dose in zip(detectors.items(), run.dose("rad")):
    print(det.name, instance.path, dose)
```

Read `×2` and `×3` as multipliers down the tree: two L-bracket assemblies, each
with three nut-and-bolt pairs, so six bolts. The nut also sits in the rod
assembly; `"nut"` reaches all eight because the material is the part's, not the
branch's.

## A dose map of a board

[`07_board_dose_map.py`](../../examples/python/07_board_dose_map.py) — a circuit board
with an aluminium plate behind it and a grid of parts between the two, each part a small
aluminium sphere with a detector at its centre. The parts are scored by ray trace, with
one dose-depth curve for protons and electrons, and by 3D adjoint; each method writes a
matrix, and the study is saved whole.

```python
study.curve = srtc.dose_depth_curve(study.sources, transport_geometry="spherical_4pi", depths_g_cm2=[...])
study.raytrace = srtc.raytrace_detectors(geo, study.sources, curve=study.curve)
study.adjoint = srtc.adjoint(geo, study.sources, histories=20000, detector_areal_g_cm2=0.0233)

study.raytrace.dose_map().to_csv("dose_raytrace.csv")   # layers: curve dose, transport dose
study.adjoint.dose_map().to_csv("dose_adjoint.csv")     # layers: dose, rsd
study.adjoint.dose_map().color_map("dose_adjoint.svg")  # smooth colours and contour lines
study.save("board.srtcstudy.json.gz")
```

## Shorter recipes

**Depth-dose curve for a material**

```python
curve = srtc.dose_depth_curve(protons, material="polyethylene",
                              depths_g_cm2=[0.1, 0.3, 1, 3, 10],
                              transport_geometry="spherical_4pi")
```

**Shielding distribution at a point** (how much of 4π sees less than 1 mm of
aluminium equivalent):

```python
rt = srtc.raytrace(geo, [protons], detector=(0, 0, 0))
rt["frac_below_1mm_al"][0], rt["p05_al_equiv_mm"][0]
thickness = rt.sections["thickness"]        # full distribution
```

**Plot a spectrum at a detector** (matplotlib):

```python
energy, flux = run.flux("proton")
plt.loglog(energy, flux[run.detector_index("cpu")])
plt.xlabel("Energy (MeV)"); plt.ylabel("Flux (1/cm²/MeV/day)")
```

**Keep a run for the record**

```python
run = srtc.adjoint(geo, spectra, workdir="runs/2026-12-07_boxA")
# runs/2026-12-07_boxA/ now holds the deck, config, spectra, command line and outputs
```

**Run a batch overnight with limited threads**

```python
engine = srtc.Engine(jobs=16)
results = srtc.sweep(lambda name: srtc.adjoint(decks[name], spectra, engine=engine),
                     {"name": list(decks)}, parallel=4)
```
