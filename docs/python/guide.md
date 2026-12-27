# Guide

How the pieces of the `srtc` package fit together. For installation see the
[overview](README.md); for complete scripts see the [cookbook](cookbook.md).

Units throughout: lengths in **cm**, energies in **MeV**, densities in g/cm³.

- [The engine](#the-engine)
- [Materials](#materials)
- [Geometry](#geometry)
- [CAD assemblies](#cad-assemblies)
- [Detectors](#detectors)
- [Spectra](#spectra)
- [Running](#running)
- [Results](#results)
- [Custom responses](#custom-responses)
- [Sweeps and error bars](#sweeps-and-error-bars)
- [Keeping the files of a run](#keeping-the-files-of-a-run)
- [Anything else the engine can do](#anything-else-the-engine-can-do)

## The engine

An `Engine` is one `srtc` binary plus one physics library. Functions use the
default engine unless given `engine=`:

```python
engine = srtc.default_engine()              # found automatically (see the overview)
engine = srtc.Engine(binary, data_dir=...)  # or explicit
engine = srtc.Engine(jobs=8)                # limit worker threads per run
```

`engine.info()` is the engine's own description of itself (`srtc info`):
version, commit, output formats, the material catalogue, and which materials
the library holds.

## Materials

Materials are the engine's 411-material compendium. Refer to one by name,
alias, slug or id, exactly as in a deck:

```python
m = engine.materials
m.resolve("Aluminium")           # Material(id=182, slug='aluminum', density 2.6989)
m.resolve("al"); m.resolve(182)  # the same material
m.search("steel")                # every material with "steel" in its name
m.in_library("copper")           # can the 3D engines transport it today?
```

A 3D run needs each material to be in the physics library. If one is missing,
the run stops before it starts with a `MissingLibraryMaterial` error naming it.
`engine.build_materials(["gold"])` adds materials to the library; it changes
the library on disk and needs the raw nuclear-data store, so it is never done
for you. A material of your own also counts as missing when the library's data was built
from another density or composition than the one now defined.

A part is void only if you pass `None`. Each run warns first and names those parts, so one
left empty by mistake is seen before the time is spent.

### Materials of your own

A material is a composition and a density. Define one with a name, a density and
its elements, by weight or by atoms:

```python
laminate = srtc.CustomMaterial("Board laminate", 2.0, weight={"Si": 0.27, "O": 0.42, "C": 0.27, "H": 0.04})
engine = srtc.default_engine().with_library_copy("libraries/board")   # leave the shared library alone
engine.add_custom_material(laminate)                                   # builds its data: some minutes
srtc.set_default_engine(engine)
geo.add(srtc.Box((0, 0, 0), (10, 10, 0.2)), "Board laminate")
```

You also need one to change a density: the 3D Monte Carlo transports a material at
its own density and refuses a cell that asks for another, so the same composition at
two densities is two materials. The definition is kept in the library
(`custom_materials/`), because the library stores the data under the material's
number. Building needs the raw nuclear-data store, as for `build_materials`.

## Geometry

A `Geometry` is an ordered list of solid shapes, each filled with one material
or left void. One rule covers overlaps:

> **A shape added later takes the space it overlaps from shapes added earlier.**

So you build outside-in, like painting:

```python
geo = srtc.Geometry("spacecraft box")
walls   = geo.add(srtc.Box.centered((30, 20, 10)), "aluminum", name="walls")
inside  = geo.add(srtc.Box.centered((29.6, 19.6, 9.6)), None, name="inside")   # None = void
board   = geo.add(srtc.Box((-10, -8, 0), (10, 8, 0.16)), "silicon", name="board")
```

Shapes:

| Shape | Arguments |
|---|---|
| `Sphere(radius, center=(0,0,0))` | |
| `Box(lower, upper)` | two opposite corners; `Box.centered(size, center)` |
| `Cylinder(base, axis, radius)` | `axis` is a vector; its length is the height |
| `OrientedBox(corner, edge1, edge2, edge3)` | a rotated box; edges mutually perpendicular |

`geo.add_shell(inner_radius, thickness, material)` is shorthand for a solid
sphere followed by a void one, and returns `(shell, interior)`.

You never define the surrounding space or the outer boundary: when the deck is
written, a void "space" region is put around everything (this is where the
environment comes from) and a kill region outside that. Set `geo.world =
(center, radius)` only if you need a specific outer sphere.

Useful queries:

```python
geo.locate([(0, 0, 0), (50, 0, 0)])   # which body each point is in (None = space)
geo.inside(inside, points, margin=0.01)   # mask: in this body, >= 0.1 mm from its surfaces
geo.bounds()                          # bounding box of all bodies
print(geo.to_deck())                  # the deck text that will be run
```

### Geometry that already exists

A deck written by hand, saved from the viewer, or imported from CAD with
`srtc-cad` is used as it is:

```python
geo = srtc.DeckGeometry.from_file("spacecraft.mcnp")
geo.add_detectors(points)            # appended as FC cards
run = srtc.adjoint(geo, spectra)     # a path works too: srtc.adjoint("spacecraft.mcnp", ...)
```

A `DeckGeometry` can have detectors added but its bodies are not known to
Python, so `locate`, `inside` and automatic space-region handling are not
available for it. See [mcnp-geometry.md](../mcnp-geometry.md) for the deck
format.

## CAD assemblies

An `Assembly` is an imported CAD model (STEP or IGES). It is accepted by
`adjoint`, `forward` and `raytrace` exactly as a `Geometry` is.

```python
asm = srtc.Assembly.import_cad("satellite.step")   # converts once; reopens after that
asm = srtc.Assembly.load("satellite.geo")          # an artifact converted earlier
```

Converting needs the `srtc-cad` binary (`cargo build --release -p srtc-cad`,
or `SRTC_CAD_BIN`). The result is an *artifact* directory, `satellite.geo`,
beside the CAD file. The written deck refers to it by absolute path, so leave
it where it is (and with a Docker engine it must be inside the run directory's
mount, which in practice means: convert and run on the same host).

Two words, used as CAD systems use them:

- A **part** is one piece of geometry: *the* M3 screw. `asm.parts`.
- An **instance** is one placement of a part: each of the forty M3 screws.
  `asm.instances`, and `part.instances` for one part's placements.

**Read the model first.**

```python
print(asm.tree_text())       # the design tree; identical siblings shown once with a count (×3)
print(asm.parts_table())     # one line per part: id, name, count, size, volume, outcome, material
asm.problems()               # failed / open parts, suspect volumes, parts without a material
asm.tree()                   # the same tree as TreeNode objects, to walk in code
```

**Select parts** by `Part`, id (`"p0007"`), exact name, or a shell pattern on
the name, without regard to case (`"*bolt*"`). A pattern that matches nothing
raises. `asm.find_instances("*/left wing/*")` selects by position in the tree
instead.

**Materials belong to the part**, so one call covers every instance:

```python
asm.set_material("*", "aluminum")            # everything first
asm.set_material("*bolt*", "iron")           # then the exceptions; later calls win
asm.set_material("harness", None)            # None is void

# or as ordered rules, with a report of what each matched
matched = asm.assign_materials({"*bolt*": "iron", "*heatsink*": "copper"}, default="aluminum")
matched["(unmatched)"]                       # parts only the default reached: check them

asm.set_instance_material(asm.find_instances("*/tank_2/*"), "iron")   # one branch only
```

A run refuses to start while any part has no material; `asm.unassigned()`
lists them. `asm.mass_table()` gives grams per material, a quick sanity check
against the real mass budget.

**Detectors in every instance of a part:**

```python
dets = asm.add_detectors("FPGA*")            # {Instance: PointDetector}
run = srtc.adjoint(asm, spectra)
for (instance, det), dose in zip(dets.items(), run.dose("rad")):
    print(instance.path, det.name, dose)
```

The point is given once in the part's own frame and carried through each
instance's transform, so it is the same spot of the part however that copy is
turned. The default is the centre of the part's bounding box, which for a
hollow or L-shaped part can be outside its material: pass `local_point=` (and
`offset=`) there. `asm.add_volume_detectors(parts)` does the same with volume
tallies for a forward run, and `asm.add_detector(xyz)` adds one point in the
assembly's frame.

What the import can and cannot give you:

- STEP keeps the design tree and part names. IGES keeps what the file has:
  subfigures become shared parts and tree levels, named where the file names
  them and `group_N` / `body_N` otherwise. An IGES file with no subfigures is a
  flat list of parts, each placed once.
- `degraded` parts have a surface that does not close. They are transported
  with a slower, tolerant inside test; treat their dose contribution with care.
- `failed` parts have no geometry and are left out. `asm.problems()` names them.
- Parts that overlap in the CAD model overlap in the run; the result there is
  undefined. The package does not check for it.

## Detectors

**Point detectors** score dose at a point; the adjoint solver reads them.

```python
geo.add_detector((0, 0, 0), name="cpu")
geo.add_detectors(points, prefix="board", inside=board)   # many at once
```

`points` is any `(N, 3)` array. The `srtc.points` module generates common
layouts:

| Function | Layout |
|---|---|
| `points.grid(lower, upper, spacing=… \| shape=…)` | a lattice filling a box |
| `points.line(start, end, n)` | evenly spaced along a segment |
| `points.depths_below(surface_point, inward, depths_cm)` | a depth-dose line under a face |
| `points.circle(center, radius, n, normal)` | a ring |
| `points.sphere_surface(center, radius, n)` | spread over a sphere |

With `inside=body`, only points that lie in that body are kept, at least
`margin` (default 1 µm) from its surfaces. Use it: a detector exactly on a
material boundary can read zero.

**Volume detectors** score the average flux and dose in a body; the forward
solver reads them: `geo.add_volume_detector(body)`.

## Spectra

A `Spectrum` is differential flux against energy for one particle.

```python
s = srtc.Spectrum.from_file("ap9.csv", "proton")        # 2-column table or IRENE export
s = srtc.Spectrum(energy_mev, flux, "electron")         # from arrays
s = srtc.Spectrum.from_function(lambda e: 1e6 * e**-2, 1.0, 500.0, particle="proton")

s.integral(10.0, None)      # integral flux above 10 MeV
s * 365.25                  # scaled copy (per day -> per year)
s.clipped(e_min_mev=1.0)    # drop points below 1 MeV
s(25.0)                     # interpolated value
```

Flux is per cm² per MeV per *time unit of your data*. The bundled AP9/AE9
files are not per day, whatever their header says: they are the fluence of a
31.5-day run, so divide by 31.5 for a daily dose. Give a mission-integrated
fluence instead and the result is a mission total.

Wherever a function takes sources, these forms all work:

```python
{"proton": protons, "electron": "ae9.csv"}     # by particle; a path is read for you
[protons, electrons]                           # spectra that carry their particle
{"solar flare": flare, "trapped": trapped}     # labelled; several of one particle
```

## Running

| Function | Solver | Scores | Use it for |
|---|---|---|---|
| `srtc.adjoint(geometry, sources)` | 3D adjoint Monte Carlo | dose at point detectors | dose at many points inside a real geometry |
| `srtc.forward(geometry, source)` | 3D forward Monte Carlo | flux and dose in volumes, mesh maps | beams, test fixtures, volume averages |
| `srtc.raytrace(geometry, sources, detector)` | sector analysis | dose at one point, shielding distribution | fast estimates, shielding thickness statistics |
| `srtc.dose_depth_curve(spectrum, …)` | 1D forward Monte Carlo | dose against shield depth | depth-dose curves, material comparisons |

### `adjoint`

```python
run = srtc.adjoint(geo, [protons, electrons], histories=20000, seed=1)
```

One adjoint pass is run per detector and source. `histories` is the number of
adjoint histories for each pass. Dose is scored in silicon;
`detector_areal_g_cm2` sets the silicon thickness (default 1e-3 g/cm², a thin
die). Set it to your part's: behind iron or tungsten a thin detector gets several
times the electron dose of a thick one, from electrons the wall sends in. For dose in another material, or any other quantity, fold a
[custom response](#custom-responses) over the result.

The environment is isotropic and enters from the space around the geometry.

Neutrons are **not** transported unless you ask: `neutrons=True`. Without them
`dose_by_species()` has no `"neutron"` entry and the total leaves out what
neutrons carry: 1–5% behind 20 g/cm² of aluminium, 17–20% behind 100.
See
[Neutrons in the adjoint](../adjoint-multigroup.md#neutrons-are-off-by-default).

### `forward`

```python
geo.add_volume_detector(device)
beam = srtc.Beam("proton", energy_mev=100, position=(0, 0, -10), direction=(0, 0, 1))
run = srtc.forward(geo, beam, histories=50000,
                   mesh_tallies=[srtc.MeshTally("map", origin, size, bins, score=("flux", "dose"))],
                   workdir="out/beam")
```

Sources: `Beam` (pencil), `PointSource` (isotropic point), `Environment`
(isotropic, arriving from all around the geometry, with a spectrum).

Detector results are **per source particle** for a beam or point source, and
**per time unit of the spectrum** for an environment — the same units as an
adjoint run, so the two can be compared directly. `detector.units` says which.
Mesh tallies are written as VTK `.vti` files in the run directory (pass
`workdir=` to keep them) and are always per source particle.

### `raytrace`

```python
rt = srtc.raytrace(geo, [protons], detector=(0, 0, 0), n_azimuth=180, n_polar=90)
rt["dose_rad_day"][0], rt["min_al_equiv_mm"][0]
rt.sections["thickness"]        # the shielding distribution over 4π
```

`raytrace_detectors` does the same for every point detector of the geometry. Give it
a dose-depth curve and it also looks that curve up on the same rays:

```python
curve = srtc.dose_depth_curve([protons, electrons], material="al", transport_geometry="spherical_4pi",
                              depths_g_cm2=[0.05, 0.1, 0.3, 1, 3, 10, 30])
rt = srtc.raytrace_detectors(geo, [protons, electrons], curve=curve)
rt.dose(method="curve")         # the curve, at each ray's areal depth
rt.dose(method="transport")     # the engine's own, through each ray's materials
```

The curve must reach from the thinnest path to the thickest: beyond its ends the
engine uses the end value, and Python warns.

A thin detector and a thick one read different doses from particles that stop in
them. The ray trace and the curve score in 100 µm of silicon and `adjoint` in 4.3 µm
unless told otherwise. To compare them, set `detector_thickness_cm=0.01` and
`detector_areal_g_cm2=0.0233`, which are the same thickness.

### `dose_depth_curve`

```python
curve = srtc.dose_depth_curve(protons, material="al", depths_mm=[0.5, 1, 2, 5, 10],
                              transport_geometry="spherical_4pi")
curve["depth (mm Aluminum)"], curve["dose (rad/day)"]
```

Several sources make one curve with a column for each particle:
`dose_depth_curve([protons, electrons], ...)`. Spectra that are totals over a mission
take `fluence=True`, which labels the dose `rad`.

`damage_material="si"` (or `"gaas"`, `"ge"`, any material in the library) adds the
displacement damage at every depth in a part of that material, `damage_thickness_um`
thick: `niel_proton`, `niel_electron`, `niel_neutron` and `niel_total`, in MeV/g. The
neutrons are those the shield makes, and need a library with neutron data; without it
there is no neutron column. The curve assumes a part touching its shield. For one inside
a hollow box electrons read 1.5–2.5 times high: use `adjoint`.

Every run function also takes `engine=`, `workdir=` and `echo=True` (show the
engine's progress). `adjoint` and `forward` take `config={...}`: extra engine
settings laid over the config file the function writes, for anything it has no
argument for.

## Results

`srtc.adjoint` returns an `AdjointResult`. Its values are arrays with one
entry per detector, in the order the detectors were added.

```python
run.dose("rad")                       # total; units: rad, krad, Gy, MeV/g
run.dose("krad", source="AP9")        # one source (by label or particle)
run.dose_by_source()                  # {label: array}
run.dose_by_species()                 # {arriving particle: array}
run.detector_names, run.detector_positions
```

"Species" is the particle *arriving at the detector*, not the source: the
photon part of an electron run is the bremsstrahlung dose.

Results behave like numbers where that makes sense:

```python
mission = run * (365.25 * 5)          # per day -> five years
design  = mission * 2.0               # radiation design margin
total   = trapped + flare             # two runs over the same detectors and sources
subset  = run.select(["cpu", "fpga"]) # some of the detectors
```

Spectra at the detector:

```python
energy, flux = run.flux("proton")     # flux[detector, group], 1/cm²/MeV per time unit
fluence = run.fluence("electron")     # per group, not divided by the group width
```

Tables:

```python
run.rows()                 # list of dicts, one per detector
run.to_csv("dose.csv")     # the same as CSV
run.to_dataframe()         # pandas, if installed
```

`srtc.forward` returns a `ForwardResult` (`.detector(name)`, `.flux(detector,
species)`, `.species_flux(detector)`, `.fold(response)`), with the engine's
statistical errors. `raytrace` and `dose_depth_curve` return a `TableResult`:
the engine's CSV as named columns.

### Dose maps

For detectors on a flat grid, `dose_map()` arranges the doses as matrices:

```python
m = run.dose_map(by_source=True)      # layers "dose", "rsd", and the same for each source
m["dose"], m["rsd"]                   # [row, column] arrays; m.rows_cm, m.columns_cm
m.to_csv("dose_map.csv")              # one block per layer; srtc.DoseMap.from_csv reads it back
rt.dose_map().to_csv("raytrace.csv")  # "curve dose" and "transport dose"
```

`rsd` is the standard error divided by the dose.

`color_map` draws a layer as a smooth colour map with labelled contour lines:

```python
m.color_map("dose.svg", title="Dose behind the board")
m.color_map("rsd.svg", "rsd")
rt.dose_map().color_map("raytrace.svg", limits=(1e3, 5e4))   # one colour scale for several maps
```

The SVG opens in any browser; rest on a dot to read that detector. Colours between the
detectors are interpolated. They pass through every detector and stay within the values
around it, so they show roughly what the dose does. They cannot show a feature narrower
than the grid: put detectors closer together where the shielding changes quickly.

## Custom responses

A transport run gives the particle fluence at each detector as a function of
energy. A *response* turns fluence into a number — dose in some material,
displacement damage, an upset rate, a counting rate. The result keeps the
fluence per energy group, so **any response can be folded over a finished
run**; there is no new transport.

```python
# from a function of energy and particle
r = srtc.Response.from_function(lambda e, particle: (e > 10) * 1.0, particles=("proton",))

# from tables
r = srtc.Response.from_table({"proton": (energy, value), "electron": (energy2, value2)})

# from two-column CSV files, e.g. the NIEL curves under data/niel/
niel = srtc.Response.from_csv({"proton": "data/niel/si_proton.csv",
                               "electron": "data/niel/si_electron.csv"})

run.fold(niel)                        # one value per detector
run.fold(niel, by_species=True)       # split by arriving particle
run.fold(niel, source="AP9")          # one source only
```

The unit of the fold is the unit of your response times 1/cm² per time unit:
a NIEL curve in MeV·cm²/g gives MeV/g; a cross section in cm² gives events per
target.

Two things to know:

- **Statistics.** An adjoint run samples its histories where the *dose*
  response is large. A response that weights very different energies (a hard
  threshold, say) is estimated from fewer histories and is noisier than the
  dose from the same run. `run.fold_se(response)` tells you how much.
- **Group averaging.** A response is averaged over each energy group before
  folding, so features narrower than a group are smoothed.

`srtc.spectrum_weighted(response, spectrum)` folds a response over an
unshielded spectrum — the zero-shield limit, useful for checking a response
against a hand calculation.

## Sweeps and error bars

```python
table = srtc.sweep(case, {"material": ["aluminum", "copper"], "thickness_cm": [0.1, 0.2, 0.5]})
for params, value in table: ...
```

`sweep` calls your function for every combination and returns `(parameters,
result)` pairs. Each engine run already uses every core; `parallel=N` runs
several cases at once and is worth it only for small cases.

Every adjoint result carries the engine's statistical error, estimated from
the spread between histories:

```python
run.dose(), run.dose_se()             # value and standard error, per detector
run.fold(niel), run.fold_se(niel)     # and for any custom response
```

For an error bar that assumes nothing about the estimator — or simply a
smaller one — repeat the run with different seeds. The result is the mean,
with the standard error taken from the spread between the runs:

```python
run = srtc.replicate(lambda seed: srtc.adjoint(geo, spectra, seed=seed), seeds=8)
```

### Many short runs: keep the engine loaded

Every run is its own `srtc` process, and a process reads the physics libraries
before its first history: about 4 s for a small model on the standard library.
A sweep or a `replicate` of short runs can spend most of its time there.
`keep_loaded=True` keeps one engine process running between runs, so the
libraries are read once:

```python
with srtc.Engine(keep_loaded=True) as engine:
    run = srtc.replicate(lambda seed: srtc.adjoint(geo, spectra, seed=seed, engine=engine), seeds=12)
```

Twelve 200-history adjoint runs of a small shell took 40 s as separate
processes and 12 s this way. The numbers are the same to the last digit: it is
the same engine running the same commands.

- The process holds what it has read (about 1 GB, more with more materials)
  until the `with` block ends, `engine.close()` is called or the script ends.
- `SRTC_KEEP_LOADED=1` turns it on for every `Engine` that does not say
  otherwise, the default engine included, so an existing script needs no edit.
- With `parallel=N` each case running at the same moment has its own process.
- A rebuilt `srtc`, a newly defined custom material or a changed `SRTC_*`
  environment variable starts a fresh process, and a library rebuilt on disk is
  read again. Commands that change the library (`srtc data ...`) and runs given
  environment variables of their own always run as separate processes.
- A warning the engine prints once per process shows only in the log of the
  first run that raises it. The warnings a result carries (`result.warnings`)
  are complete for every run.
- Not available with `Engine.docker`.

## Keeping the files of a run

By default a run's files are written to a temporary directory and deleted.
With `workdir="some/dir"` they are kept:

| File | |
|---|---|
| `geometry.mcnp` | the deck |
| `config.toml` | the engine configuration |
| `source_*.csv` | the spectra |
| `command.txt` | the exact command line that was run |
| `engine.log` | what the engine printed |
| `report.json`, `report.txt`, `tally.json`, … | the engine's outputs |

Running `command.txt` in that directory repeats the run without Python.

## Saving a study

`srtc.Study` keeps the model, detectors, spectra, custom materials, settings and
results in one file:

```python
study = srtc.Study("board", geo, [protons, electrons], duration=(5, "years"), spectra="total")
study.curve, study.raytrace, study.adjoint = curve, rt, run
study.save("board.srtcstudy.json.gz")

again = srtc.Study.load("board.srtcstudy.json.gz")
again.adjoint.dose_map()                                         # the results, without running
again.install_materials(engine)                                  # its custom materials, if any
srtc.adjoint(again.geometry, again.sources, histories=100000)    # the same model again
```

`spectra="total"` records that the spectra are a fluence over the whole duration; the
default is per day. `study.write_viewer_files("out")` writes the model and spectra as a
viewer project, and the spectra, duration and curve as a mission profile. The viewer
does not take custom materials from them; create those there first.

## Anything else the engine can do

The run functions cover the common calculations. For everything else —
heavy-ion sweeps, kernels, data management — `srtc.cli` runs any command:

```python
out = srtc.cli("data", "status", "--data-dir", engine.data_dir)
print(out.stdout)

srtc.run_deck("examples/fwd_transport/spacecraft_stack.deck", "out/stack/results.out")
```

A non-zero exit raises `EngineError` carrying the engine's own message.
