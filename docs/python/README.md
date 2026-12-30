# Scripting SRTC from Python

The `srtc` Python package lets you automate anything you would otherwise do by
editing input files and running commands: build geometry, place detectors,
run transport, and turn results into the numbers you need.

It is a thin layer over the engine. Every function writes the same input files
a person would write and runs the same `srtc` command, so **a scripted run
gives the same numbers as that run from the command line** — and the files it
wrote can be kept and rerun by hand.

| Page | What it covers |
|---|---|
| This page | Install, connect to the engine, a first run, three more short examples |
| [Guide](guide.md) | Geometry, spectra, the run functions, results, responses |
| [Cookbook](cookbook.md) | Worked recipes: detector grids, result transforms, custom responses, geometry sweeps, CAD assemblies |
| [Reference](reference.md) | Every class and function, with a [one-line list](reference.md#at-a-glance) of them all |
| [`examples/python/`](../../examples/python/) | The recipes as runnable scripts |

## Install

Python 3.10 or newer, and numpy. From a checkout of this repository:

```bash
pip install ./python            # or: pip install -e ./python   (editable)
pip install "./python[pandas]"  # optional: result tables as DataFrames
```

The package is installed from the repository; it is not on PyPI.

## Connect to the engine

The package needs two things: the `srtc` binary and a physics library (the
directory holding `multigroup_coupled.h5`, normally `data/processed/jendl-5`).

**From a source checkout** nothing needs configuring. After
`cargo build --release --features geometry_3d`, the package finds
`target/release/srtc` and `data/processed/jendl-5` on its own.

**Elsewhere**, point it at them with environment variables or in code:

```bash
export SRTC_BIN=/opt/srtc/bin/srtc
export SRTC_DATA_DIR=/opt/srtc/data/jendl-5
```

```python
import srtc
engine = srtc.Engine("/opt/srtc/bin/srtc", data_dir="/opt/srtc/data/jendl-5")
srtc.set_default_engine(engine)          # or pass engine=... to each call
```

**With the Docker release bundle** the engine lives in the backend image.
Python stays on the host and runs each command in a short-lived container.
Give the image with its version tag, as `docker image ls srtc-backend` shows it:

```python
engine = srtc.Engine.docker(image="srtc-backend:v0.1.9-beta", data_volume="srtc_srtc-data")
srtc.set_default_engine(engine)
```

(or set `SRTC_DOCKER_IMAGE=srtc-backend:v0.1.9-beta`). The run directory is mounted into
the container; files elsewhere on the host are not visible to it, so pass
spectra as `srtc.Spectrum` objects rather than as paths. The library volume is
mounted read-only.

Check the connection:

```python
>>> engine = srtc.default_engine()
>>> engine.version, engine.commit
('0.1.4', '37b75ce00563')
>>> engine.materials.resolve("aluminium")
Material(id=182, name='Aluminum', slug='aluminum', density_g_cm3=2.6989)
```

The package checks the engine's output formats when it connects. An engine
older than the package fails with a message saying so rather than with a
confusing parse error.

## A first run

Dose at the centre of a 2 mm aluminium shell, from trapped protons and
electrons:

```python
import srtc

geo = srtc.Geometry("first run")
geo.add_shell(inner_radius=5.0, thickness=0.2, material="aluminum")   # cm
geo.add_detector((0, 0, 0), name="centre")

# These two files are the fluence of a 31.5-day AP9/AE9 run; make them daily.
protons = srtc.Spectrum.from_file("geant4/sphere_dose/spectra/ap9_proton.txt", "proton") * (1 / 31.5)
electrons = srtc.Spectrum.from_file("geant4/sphere_dose/spectra/ae9_electron.txt", "electron") * (1 / 31.5)

run = srtc.adjoint(geo, [protons, electrons], histories=20000)

print(run.dose("rad"))            # [rad/day] per detector
print(run.dose_by_source())       # split by source spectrum
print(run.dose_by_species())      # split by the particle arriving at the detector
```

The run warns that the inside of the shell is empty; here that is intended.
Lengths are centimetres, energies MeV. The spectra are now per day, so the
dose is per day; multiply the result to get a mission total
(`run * 365.25 * 5`).

## Three more short examples

These carry on from the script above (`geo`, `protons` and `electrons`).

**A shield trade study.** Dose behind three materials at three thicknesses:

```python
def dose(material, thickness_cm):
    box = srtc.Geometry()
    box.add_shell(inner_radius=5.0, thickness=thickness_cm, material=material)
    box.add_detector((0, 0, 0))
    return srtc.adjoint(box, [protons, electrons], histories=5000).dose("rad")[0]

for case, rad_per_day in srtc.sweep(dose, {"material": ["aluminum", "polyethylene", "copper"],
                                           "thickness_cm": [0.1, 0.2, 0.4]}):
    print(case["material"], case["thickness_cm"], "cm:", round(rad_per_day, 3), "rad/day")
```

**Dose against depth**, by the faster 1D transport:

```python
curve = srtc.dose_depth_curve([protons, electrons], material="aluminum",
                              depths_g_cm2=[0.1, 0.3, 1, 3], transport_geometry="spherical_4pi")
print(curve["depth (mm Aluminum)"])
print(curve["dose (rad/day)"])
```

**An error bar and a mission total.** Repeat the run with different seeds, then scale:

```python
per_day = srtc.replicate(
    lambda seed: srtc.adjoint(geo, [protons, electrons], histories=5000, seed=seed), seeds=4)
mission = per_day * (5 * 365.25)                      # five years
print(mission.dose("krad"), "+/-", mission.dose_se("krad"))
```

Next: the [guide](guide.md) explains each piece, and the
[cookbook](cookbook.md) has complete worked examples.

## For AI agents driving this package

The package is meant to be scripted by an agent as well as by a person. What
an agent should know that is not obvious from the signatures:

1. **Look before acting.** `engine.info()`, `engine.materials.search(text)`,
   and for CAD models `asm.tree_text()`, `asm.parts_table()` and
   `asm.problems()` are cheap and describe the real state. Do not guess a
   material name or a part name; search for it.
2. **Errors are instructions.** Every refusal says what is wrong and what to
   call instead (`UnknownMaterial`, `MissingLibraryMaterial`, `GeometryError`,
   `CadImportError`). Read the message; do not retry unchanged.
3. **Work on parts, not instances.** In a CAD assembly a material or a detector
   request names a part and reaches every placement of it
   ([guide](guide.md#cad-assemblies)). Check `assign_materials(...)["(unmatched)"]`
   and `asm.unassigned()` rather than assuming a rule covered the model.
4. **A material choice is an engineering claim.** Part names suggest materials
   ("DIN 933 - M24" is a steel bolt); they do not prove them. Report the rules
   you applied and `asm.mass_table()` so a person can check them against the
   mass budget.
5. **Nothing is substituted silently.** A material missing from the physics
   library stops the run; building it (`engine.build_materials`) changes the
   library on disk and is a decision for the user.
6. **Keep the files.** Pass `workdir=` to any run function to keep the deck,
   config and log; they rerun by hand with the command in `command.txt`.
7. **Statistics.** A Monte Carlo dose from few histories is noisy.
   `srtc.replicate` gives an error bar; quote one with any number that matters.
8. **Many short runs.** Each run reads the physics libraries (about 4 s).
   For a sweep or repeated seeds use `srtc.Engine(keep_loaded=True)` in a
   `with` block ([guide](guide.md#many-short-runs-keep-the-engine-loaded)):
   same numbers, libraries read once.
9. **Units.** Lengths cm, energies MeV; a dose is per the time unit of the
   spectrum you passed.

## What it does not do

- It does not talk to the web viewer or a remote server. It runs the engine on
  the machine it is on.
- It does not contain physics. Limits of the engine are limits here too: see
  the known limitations in the [release notes](../RELEASE_NOTES.md).
