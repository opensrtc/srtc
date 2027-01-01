# Error codes

Generated from `python/src/srtc/errors.py` by `python/tools/make_reference.py`; edit that file, not this one.

Every error and warning of the `srtc` package has a code that keeps its meaning. The text
gives the code, what is wrong, the line of your script, and what to do:

```text
SRTC-MAT-001: unknown material 'alumnium'; did you mean: aluminum? (study.py, line 12)
  Fix: Search the catalogue with engine.materials.search("text"); do not guess a name.
```

Numbers from 101 up are warnings: the run went ahead, and the message says what to check.
`python -m srtc errors SRTC-MAT-001` prints an entry of this page.

In a script:

```python
try:
    run = srtc.adjoint(geo, sources)
except srtc.SrtcError as err:
    print(err.code, err.argument, err.value, err.line, err.hint)
    print(err.to_json())        # the same as one line of JSON
```

An argument name that does not exist (`history=` for `histories=`) is reported by Python
itself, as a `TypeError` without a code.

## The engine, the physics library and Docker

| Code | Meaning | What to do |
|---|---|---|
| `SRTC-ENG-001` | The srtc program was not found | Pass Engine(binary=...), set SRTC_BIN, or use Engine.docker(image=...) with the release bundle. |
| `SRTC-ENG-002` | Docker is not installed or not on PATH | Install Docker, or pass docker= with the full path of the program. |
| `SRTC-ENG-003` | Docker could not start the SRTC image | Give the image with its version tag, as `docker image ls srtc-backend` lists it. |
| `SRTC-ENG-004` | The srtc program and this Python package are from different versions | Update whichever is older; compare srtc.__version__ with `srtc --version`. |
| `SRTC-ENG-005` | No physics library was found | Pass Engine(data_dir=...) or set SRTC_DATA_DIR to the directory holding multigroup_coupled.h5, normally data/processed/jendl-5. |
| `SRTC-ENG-006` | The engine stopped with an error | Read the engine's message above. Pass workdir= to keep the input files and rerun command.txt by hand. |
| `SRTC-ENG-007` | The physics library was built by a different version of SRTC | Install the library that belongs to this version (scripts/refresh_physics_data.sh in a checkout). Do not pass allow_stale_data to get past this unless you accept results from old data. |
| `SRTC-ENG-008` | The engine was killed before it finished | This is usually lack of memory. Use fewer jobs (Engine(jobs=...)), or run fewer things at once. |
| `SRTC-ENG-009` | Not possible with a Docker engine | Do this step with an engine from a source checkout. |
| `SRTC-ENG-010` | The srtc-cad program was not found | Pass cad_binary=... or set SRTC_CAD_BIN. It is built from source; the CAD section of docs/python/guide.md says how. |
| `SRTC-ENG-011` | The directory is in use for something other than a physics library | Give an empty or new directory. |

## Geometry and detectors

| Code | Meaning | What to do |
|---|---|---|
| `SRTC-GEO-001` | A position or direction is not three numbers | Give x, y, z as numbers in cm, e.g. (0, 0, 2.5). |
| `SRTC-GEO-002` | A shape has an impossible size | Give lengths in cm, greater than zero. |
| `SRTC-GEO-003` | The wrong kind of object was given as a geometry or shape | A geometry is a Geometry, an Assembly, a DeckGeometry or a path to a deck; a shape is a Sphere, Box, Cylinder or OrientedBox. |
| `SRTC-GEO-004` | A name is already used, or has no usable characters | Give each body and each detector its own name, with letters or digits in it. |
| `SRTC-GEO-005` | No such body in this geometry | Use the Body that add() returned, or a name from [b.name for b in geo.bodies]. |
| `SRTC-GEO-006` | The geometry is empty | Add at least one body with geo.add(shape, material). |
| `SRTC-GEO-007` | There is no point detector to compute a dose at | Place one with geo.add_detector((x, y, z)). |
| `SRTC-GEO-008` | A forward run has no volume to score in | Call geo.add_volume_detector(body), or pass mesh_tallies=[srtc.MeshTally(...)]. |
| `SRTC-GEO-009` | The world sphere does not enclose the whole model | Leave geometry.world unset, or give it a larger radius. |
| `SRTC-GEO-010` | A set of detector positions cannot be made from these arguments | Check spacing, shape and counts: all must be positive, and spacing= and shape= exclude each other. |
| `SRTC-GEO-101` | A detector lies outside every body | Check the position and its unit (cm). If the detector is meant to be unshielded, ignore this. |
| `SRTC-GEO-102` | Parts of the model are void and shield nothing | Give them a material, or ignore this if they are meant to be empty. |

## Materials

| Code | Meaning | What to do |
|---|---|---|
| `SRTC-MAT-001` | Unknown material | Search the catalogue with engine.materials.search("text"); do not guess a name. |
| `SRTC-MAT-002` | The material is known, but the physics library has no data for it | Choose a material that is in the library, or add this one with engine.build_materials([...]). That changes the library and needs the raw nuclear data. |
| `SRTC-MAT-003` | A custom material is not defined correctly | Give a name, a density in g/cm3, and the composition as weight={"Al": 1.0} or atoms={"Si": 1, "O": 2}. |
| `SRTC-MAT-004` | The material name is already taken | Give the new material another name. |
| `SRTC-MAT-005` | The library's custom materials could not be read or built | Check the files in the library's custom_materials directory, and the engine's output. |

## Spectra and sources

| Code | Meaning | What to do |
|---|---|---|
| `SRTC-SRC-001` | A file was not found | Check the path. A relative path is taken from the directory the script is started in. |
| `SRTC-SRC-002` | A file holds no usable numbers | A spectrum file is two columns, energy [MeV] and differential flux, or an IRENE export. |
| `SRTC-SRC-003` | A spectrum's values are not usable | Give two or more points with positive energy [MeV] and flux, none negative or nan, and no energy twice. |
| `SRTC-SRC-004` | Unknown particle | Use proton, electron, neutron or photon. |
| `SRTC-SRC-005` | A spectrum does not say which particle it is | Pass {"proton": spectrum}, or make it with Spectrum(..., particle="proton"). |
| `SRTC-SRC-006` | The source is missing or is the wrong kind of object | Give spectra as {"proton": spectrum_or_path}; forward() takes a Beam, a PointSource or an Environment. |
| `SRTC-SRC-007` | The region the environment fills is not known | Pass Environment(..., region_id=...) when the geometry is a deck file. |

## Run arguments

| Code | Meaning | What to do |
|---|---|---|
| `SRTC-RUN-001` | An argument is not a number, or is out of range | Give a number in the range the message names. |
| `SRTC-RUN-002` | An argument is not one of the allowed choices | Use one of the choices the message lists. |
| `SRTC-RUN-003` | Two arguments exclude each other, or one of them is missing | Give exactly the arguments the message names. |
| `SRTC-RUN-004` | Unknown engine setting in config= | The engine refuses a setting it does not know, so the run was not started. Correct the name, or take the setting out. |
| `SRTC-RUN-005` | The dose-depth curve cannot be used | Pass curve= the result of dose_depth_curve(), or a path to a curve file it wrote. |
| `SRTC-RUN-006` | A value cannot be written to the engine's input file | Use plain numbers, text, lists and dictionaries in config=. |
| `SRTC-RUN-101` | The engine attached a warning to the result | Read the message; it says what the result leaves out. |
| `SRTC-RUN-102` | The dose-depth curve does not cover every path through the model | Make the curve over the range of depths the message gives. |

## CAD models

| Code | Meaning | What to do |
|---|---|---|
| `SRTC-CAD-001` | The CAD file was not found | Check the path to the STEP or IGES file. |
| `SRTC-CAD-002` | The directory is not a converted CAD model | Convert the CAD file first with Assembly.import_cad(path). |
| `SRTC-CAD-003` | The CAD file could not be converted | Read srtc-cad's message above; export the model again if the file is damaged. |
| `SRTC-CAD-004` | A part name matches no part, or more than one | List the parts with asm.parts_table() or asm.tree_text(), and use a name or id from there. |
| `SRTC-CAD-005` | Some parts have no material | Set each one with asm.set_material(part, material). asm.set_material("*", ...) sets a default; None makes a part void. |
| `SRTC-CAD-006` | The model has no geometry that can be transported | See asm.problems() for the parts that failed to convert. |
| `SRTC-CAD-007` | The path of the converted model contains a space or '$' | Move it to a path without them. |

## Results

| Code | Meaning | What to do |
|---|---|---|
| `SRTC-RES-001` | The result has nothing by that name | Use one of the names the message lists. |
| `SRTC-RES-002` | Unknown unit or method | Use one of the choices the message lists. |
| `SRTC-RES-003` | These results cannot be combined | Combine two or more runs with the same detectors, sources and settings. |
| `SRTC-RES-004` | The run did not compute this | Run again with the option the message names. |
| `SRTC-RES-005` | The result file is not one this package can read | Check the path, and that the engine and this package are from the same version. |
| `SRTC-RES-006` | An optional Python package is missing | Install it with the command the message gives. |
| `SRTC-RES-007` | The points or values do not make a dose map | A map needs detectors on a flat grid, for example from srtc.points.grid, with one value each. |
| `SRTC-RES-008` | A response function is not defined correctly | Give a function per particle, or a table with matching energy and value columns. |

## Saved studies

| Code | Meaning | What to do |
|---|---|---|
| `SRTC-STU-001` | The study is not defined correctly | Check the argument the message names. |
| `SRTC-STU-002` | The study file cannot be read | Check that the file was written by Study.save(). |
| `SRTC-STU-003` | This physics library numbers the study's custom materials differently | Edit the material numbers in the deck's cells to match. |
| `SRTC-STU-101` | The viewer does not know this study's custom materials | Create them in the viewer first, and check that the ids match. |
| `SRTC-STU-102` | The viewer cannot show one of the spectra | Add that source another way; it is left out of the viewer's files. |
