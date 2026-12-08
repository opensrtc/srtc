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
| This page | Install, connect to the engine, a first run |
| [Guide](guide.md) | Geometry, spectra, the run functions, results, responses |
| [Cookbook](cookbook.md) | Worked recipes: detector grids, result transforms, custom responses, geometry sweeps |
| [Reference](reference.md) | Every class and function |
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
Python stays on the host and runs each command in a short-lived container:

```python
engine = srtc.Engine.docker(image="srtc-backend", data_volume="srtc_srtc-data")
srtc.set_default_engine(engine)
```

(or set `SRTC_DOCKER_IMAGE=srtc-backend`). The run directory is mounted into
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

protons = srtc.Spectrum.from_file("geant4/sphere_dose/spectra/ap9_proton.txt", "proton")
electrons = srtc.Spectrum.from_file("geant4/sphere_dose/spectra/ae9_electron.txt", "electron")

run = srtc.adjoint(geo, [protons, electrons], histories=20000)

print(run.dose("rad"))            # [rad/day] per detector
print(run.dose_by_source())       # split by source spectrum
print(run.dose_by_species())      # split by the particle arriving at the detector
```

Lengths are centimetres, energies MeV. The spectra here are per day, so the
dose is per day; multiply the result to get a mission total
(`run * 365.25 * 5`).

Next: the [guide](guide.md) explains each piece, and the
[cookbook](cookbook.md) has complete worked examples.

## What it does not do

- It does not talk to the web viewer or a remote server. It runs the engine on
  the machine it is on.
- It does not contain physics. Limits of the engine are limits here too: see
  the known limitations in the [release notes](../RELEASE_NOTES.md).
