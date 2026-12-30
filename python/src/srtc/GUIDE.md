# SRTC for AI agents

SRTC computes radiation dose inside spacecraft: a model, a space environment, and
the dose at chosen points. The `srtc` Python package builds the model, runs the
engine and returns the numbers. This page is for an AI agent (Claude, Codex or
another) that writes those scripts for someone, and is short enough to read whole.

## Start here

```bash
python -m srtc check            # is it installed and usable? add --json for one line of JSON
python -m srtc guide            # this page
python -m srtc errors CODE      # what an error code means and what to do
```

If `check` fails, do what its `Fix:` line says before writing anything else. With
the Docker release, set `SRTC_DOCKER_IMAGE` to the image and version that
`docker image ls srtc-backend` shows, for example `srtc-backend:v0.1.10-beta`.

Use `help(srtc.adjoint)` and the like for the full arguments of a function. Do not
invent one: a name that is not in the help does not exist.

## Units

| Quantity | Unit |
|---|---|
| Length, position | cm (CAD files are converted for you) |
| Energy | MeV |
| Density | g/cm³ |
| Flux | per cm² per MeV, per the time unit of the data |
| Dose | rad unless you ask otherwise, over that same time unit |

SRTC does not know the time unit. A daily flux gives a dose per day; a mission
fluence gives a mission dose. Some results are labelled `rad/day` whatever the
spectrum was. A file's header can be wrong, so **ask the user what time their spectrum
covers** before you give a dose per day or per year, and say it beside every dose.

Known case: the AP9 and AE9 files that come with SRTC (`ap9_proton.txt`, whose first
row is `0.1 3.914661e+08`, and `ae9_electron.txt`, whose first row is
`0.04 4.836356e+12`) hold a total over 31.5 days. Copies from v0.1.9 and earlier say per
day in their header, which was wrong. Divide them by 31.5 for a daily flux
(`spectrum / 31.5`).

## A complete run

```python
import srtc

# A made-up environment, so that this script runs as it stands. Use the user's own
# with srtc.Spectrum.from_file("ap9.csv", "proton").
protons = srtc.Spectrum.from_function(lambda e: 1e6 * e**-2, 1.0, 400.0, particle="proton")
electrons = srtc.Spectrum.from_function(lambda e: 1e9 * 2.718 ** (-e / 0.5), 0.05, 7.0, particle="electron")

geo = srtc.Geometry("electronics box")
geo.add(srtc.Box.centered((20, 20, 10)), "aluminum", name="walls")
inside = geo.add(srtc.Box.centered((19.4, 19.4, 9.4)), None, name="inside")    # None is void
geo.add(srtc.Box.centered((16, 16, 0.16)), "silicon", name="board")
geo.add_detector((0, 0, 1.0), name="above board")

run = srtc.adjoint(geo, [protons, electrons], histories=2000)
for name, dose, error in zip(run.detector_names, run.dose("rad"), run.dose_se("rad")):
    print(f"{name}: {dose:.3g} +/- {error:.2g} rad per day")
print(run.dose_by_source())
```

A shape added later takes the space it overlaps from the shapes added before it, so
build from the outside in. The run warns (`SRTC-GEO-102`) that `inside` is void. That is
expected for a space you left empty on purpose; check that it names nothing else.

`dose_by_source()` is keyed by the spectrum's label, which for a file is its name
without the ending; pass `label="AP9"` to `from_file` to choose it.

## A beam test

```python
import srtc

geo = srtc.Geometry("wafer test")
geo.add(srtc.Box((-5, -5, 0.0), (5, 5, 0.2)), "copper", name="degrader")
wafer = geo.add(srtc.Box((-5, -5, 0.3), (5, 5, 0.4)), "silicon", name="wafer")
geo.add_volume_detector(wafer, name="wafer")

run = srtc.forward(geo, srtc.Beam("proton", 60, position=(0, 0, -5), direction=(0, 0, 1)), histories=2000)
per_proton = run.detector("wafer").dose_rad       # averaged over the whole 10 x 10 cm wafer
area = 10 * 10                                    # cm2, facing the beam
print(f"{per_proton * area * 1e10:.3g} rad for 1e10 protons/cm2")
```

A dose per proton depends on the size of the part it is averaged over, so report the dose
for a fluence: multiply by the area facing the beam and by the particles per cm².

## Which function

| The user wants | Call |
|---|---|
| Dose at points inside a model | `srtc.adjoint(geo, sources)` |
| A quick estimate, or how much shielding surrounds a point | `srtc.raytrace(geo, sources, detector=(x, y, z))` |
| Dose against shield thickness | `srtc.dose_depth_curve(sources, material="al", depths_mm=[...], transport_geometry="spherical_4pi")` |
| A beam test, or flux and dose averaged over a volume | `srtc.forward(geo, srtc.Beam(...))` with `geo.add_volume_detector(body)` |
| A CAD model (STEP or IGES) | `srtc.Assembly.import_cad("model.step")`, then any of the above |
| The same run over many designs | `srtc.sweep(function, {"thickness_cm": [0.1, 0.2]})` |
| Which part a point is in | `geo.locate([(x, y, z)])` (not for CAD models) |
| An error bar from repeated runs | `srtc.replicate(lambda seed: srtc.adjoint(..., seed=seed), seeds=4)` |

## When something fails

Every error has a code, the line of the script, and usually a `Fix:` line:

```text
SRTC-MAT-001: unknown material 'alumnium'; did you mean: aluminum? (study.py, line 12)
  Fix: Search the catalogue with engine.materials.search("text"); do not guess a name.
```

Change what it names; the same call again gives the same error. In code, catch
`srtc.SrtcError` and read `err.code`, `err.hint`, `err.argument`, `err.line`, or
`err.to_json()`. Codes from 101 up are warnings: the run finished, and the warning
says what to check. Do not silence them, and pass on any that affects the result.

## Rules that keep results honest

1. **Look, do not guess.** `srtc.default_engine().materials.search("steel")` finds
   materials, and `materials.in_library(name)` says which can be run today. A short name
   can mean something definite (`"steel"` is stainless 304): print
   `materials.resolve(name)` and tell the user. For CAD, read `asm.tree_text()`, `asm.parts_table()` and
   `asm.problems()` before touching a part.
2. **A material is the user's decision.** A part's name suggests one ("M24 bolt" is
   probably steel) but does not prove it. List the materials you chose and ask for them
   to be checked. `asm.mass_table()` gives masses to compare with the real ones.
3. **Never swap in another material** because the first is missing from the library
   (`SRTC-MAT-002`). Tell the user. Adding it with `engine.build_materials` changes the
   library on disk, so ask first.
4. **Quote the error with the dose.** 2,000 histories is a first look. If
   `run.dose_se()` is more than a few percent of the dose, raise `histories`.
   `dose_depth_curve` gives no error: run it again with another `seed` and compare.
   Statistical error is not accuracy: SRTC's known limitations are in its README.
5. **Set the detector's thickness** to the real part's when it sits behind iron, copper
   or tungsten: a thin detector there gets several times the electron dose of a thick
   one. `adjoint` takes it in g/cm² of silicon (cm × 2.33) and assumes 4.3 µm; `raytrace`
   takes it in cm and assumes 100 µm. To compare the two, give both the same:
   `detector_areal_g_cm2=0.0233` and `detector_thickness_cm=0.01`.
6. **Neutrons are off in `adjoint`** unless you pass `neutrons=True`. Turn them on
   behind more than about 20 g/cm².
7. **Keep the evidence.** `workdir="runs/case1"` keeps the input files, the log and the
   command, so that a person can repeat the run.
8. **Know where a CAD detector lands.** `asm.add_detectors(part)` uses the centre of the
   part's bounding box. For a nut, a ring or a bracket that is in the hole, or in the
   bolt through it: pass `local_point=` to move it. The dose is to silicon at that point.
9. **Check one number another way** before reporting a study: `raytrace` at the same
   point, or a sphere of the same thickness. Behind heavy metals electron doses differ
   between the methods for known reasons (rule 5); elsewhere, find out why a large
   difference is there before reporting either number.

## Speed

Each run spends about 4 s reading the physics library. For many short runs keep it
loaded (not with Docker):

```python
import srtc

protons = srtc.Spectrum.from_function(lambda e: 1e6 * e**-2, 1.0, 400.0, particle="proton")

def dose(thickness_cm):
    geo = srtc.Geometry()
    geo.add_shell(inner_radius=5.0, thickness=thickness_cm, material="aluminum")
    geo.add_detector((0, 0, 0))
    return srtc.adjoint(geo, {"proton": protons}, histories=500, engine=engine).dose("rad")[0]

with srtc.Engine(keep_loaded=True) as engine:
    for case, rad in srtc.sweep(dose, {"thickness_cm": [0.1, 0.3]}):
        print(case["thickness_cm"], "cm:", rad)
```

Start with few histories and one detector to see that the model is right, then raise
them. A run uses every core; do not start several at once.

## More

- Full documentation: <https://srtc.space/docs/python.html>
- Example scripts: <https://github.com/opensrtc/srtc/tree/main/examples/python>
- Something is wrong or missing: <https://github.com/opensrtc/srtc/issues>
