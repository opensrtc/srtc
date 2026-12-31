# Reference

Every public class and function of the `srtc` package, generated from its
docstrings by `python/tools/make_reference.py` — edit the docstrings, not this file.
For how the pieces fit together, read the [guide](guide.md).

- [At a glance](#at-a-glance)
- [Engine](#engine)
- [Geometry](#geometry)
- [CAD assemblies](#cad-assemblies)
- [Detector positions (`srtc.points`)](#detector-positions-srtcpoints)
- [Spectra](#spectra)
- [Running](#running)
- [Results](#results)
- [Responses](#responses)
- [Saving a study](#saving-a-study)
- [Sweeps](#sweeps)
- [Errors](#errors)

## At a glance

**Engine**

| Name | What it is | Methods and properties |
|---|---|---|
| [`Engine`](#engine-1) | A handle on one `srtc` binary and one physics library. | `docker`, `run`, `close`, `common_args`, `info`, `materials`, `build_materials`, `custom_materials_dir`, `custom_materials`, `with_library_copy`, `add_custom_material` |
| [`srtc.default_engine`](#srtcdefault_engine) | The engine used when a function is not given one. |  |
| [`srtc.set_default_engine`](#srtcset_default_engine) | Make `engine` the one every function uses by default (`None` resets). |  |
| [`CompletedRun`](#completedrun) | What one engine invocation printed. | `command_line`, `log` |
| [`Materials`](#materials) | Lookup of materials by name, alias, slug or id. | `resolve`, `search`, `in_library` |
| [`Material`](#material) | One catalogue material. |  |
| [`CustomMaterial`](#custommaterial) | A material of your own: a name, a density and an elemental composition. | `slug`, `atom_fractions`, `weight_fractions` |

**Geometry**

| Name | What it is | Methods and properties |
|---|---|---|
| [`Geometry`](#geometry-1) | An ordered set of bodies and detectors. | `add`, `add_shell`, `bounds`, `locate`, `inside`, `add_detector`, `add_detectors`, `add_volume_detector`, `detector_positions`, `world_sphere`, `space_region_id`, `build`, `to_deck` |
| [`DeckGeometry`](#deckgeometry) | A geometry that already exists as a deck file (hand-written, exported from the viewer, or made by `srtc-cad`). |  |
| [`Sphere`](#sphere) | A sphere of `radius` centred at `center`. | `card`, `bounds`, `signed_distance_bound` |
| [`Box`](#box) | An axis-aligned box from corner `lower` to corner `upper`. | `centered`, `card`, `bounds`, `signed_distance_bound` |
| [`Cylinder`](#cylinder) | A right circular cylinder: `base` centre, `axis` vector (its length is the height), `radius`. | `card`, `bounds`, `signed_distance_bound` |
| [`OrientedBox`](#orientedbox) | A rotated box: `corner` plus three mutually perpendicular edge vectors. | `card`, `bounds`, `signed_distance_bound` |
| [`Body`](#body) | One shape filled with one material. | `region_id` |
| [`PointDetector`](#pointdetector) | A point where dose is scored. |  |
| [`VolumeDetector`](#volumedetector) | A body whose volume-averaged flux and dose a forward run scores. |  |

**CAD assemblies**

| Name | What it is | Methods and properties |
|---|---|---|
| [`Assembly`](#assembly) | An imported CAD assembly, ready to be given materials and detectors. | `load`, `import_cad`, `part`, `find_parts`, `find_instances`, `instances_of`, `tree`, `tree_text`, `parts_table`, `problems`, `set_material`, `assign_materials`, `set_instance_material`, `unassigned`, `materials_used`, `mass_table`, `add_detector`, `add_detectors`, `add_volume_detectors`, `detector_positions`, `bounds`, `world_sphere`, `space_region_id`, `build`, `to_deck` |
| [`Part`](#part) | One piece of CAD geometry; every placement of it is an `Instance`. | `usable`, `size_cm`, `local_center` |
| [`Instance`](#instance) | One placement of a `Part`. | `region_id`, `material`, `to_world`, `center`, `bounds` |
| [`TreeNode`](#treenode) | One level of the design tree. | `walk`, `instances` |

**Detector positions (`srtc.points`)**

| Name | What it is | Methods and properties |
|---|---|---|
| [`srtc.points.grid`](#srtcpointsgrid) | A regular lattice filling the box `lower`..`upper`. |  |
| [`srtc.points.line`](#srtcpointsline) | `n` evenly spaced points from `start` to `end`. |  |
| [`srtc.points.depths_below`](#srtcpointsdepths_below) | Points at the given depths along `inward` from `surface_point` — a depth-dose line under a face. |  |
| [`srtc.points.circle`](#srtcpointscircle) | `n` points evenly spaced on a circle around `normal`. |  |
| [`srtc.points.sphere_surface`](#srtcpointssphere_surface) | `n` points spread nearly uniformly over a sphere (Fibonacci lattice). |  |

**Spectra**

| Name | What it is | Methods and properties |
|---|---|---|
| [`Spectrum`](#spectrum) | A differential spectrum: `flux` [1/cm²/MeV per time unit] at `energy_mev`. | `from_file`, `from_function`, `scaled`, `clipped`, `integral`, `write`, `write_csv` |

**Running**

| Name | What it is | Methods and properties |
|---|---|---|
| [`srtc.adjoint`](#srtcadjoint) | Dose at every point detector of `geometry` from an isotropic environment outside it, by 3D adjoint Monte Carlo. |  |
| [`srtc.forward`](#srtcforward) | Flux and dose in the volume detectors of `geometry`, by 3D forward Monte Carlo. |  |
| [`Beam`](#beam) | A mono-energetic pencil beam from `position` along `direction`. |  |
| [`PointSource`](#pointsource) | A mono-energetic isotropic point source at `position`. |  |
| [`Environment`](#environment) | An isotropic environment filling the space around the geometry, with the energy spectrum of `spectrum`. |  |
| [`MeshTally`](#meshtally) | A Cartesian mesh tally, written by the run as a VTK `.vti` file. |  |
| [`srtc.raytrace`](#srtcraytrace) | Sector-analysis (ray-trace) dose at one point: rays from `detector` through the geometry, each path's shielding transported in 1D. |  |
| [`srtc.raytrace_detectors`](#srtcraytrace_detectors) | `raytrace` at every point detector of `geometry`. |  |
| [`srtc.dose_depth_curve`](#srtcdose_depth_curve) | Dose behind a range of shield thicknesses, by 1D forward Monte Carlo. |  |
| [`srtc.run_deck`](#srtcrun_deck) | Run an existing input deck or TOML config: `srtc -i deck -o output`. |  |
| [`srtc.cli`](#srtccli) | Run any engine command: `srtc.cli("data", "status", "--data-dir", d)`. |  |

**Results**

| Name | What it is | Methods and properties |
|---|---|---|
| [`AdjointResult`](#adjointresult) | Dose at point detectors from an adjoint run (`adjoint`). | `from_json`, `detector_index`, `dose`, `dose_se`, `dose_by_source`, `dose_by_species`, `fluence`, `flux`, `fold`, `fold_se`, `scaled`, `select`, `combine`, `dose_map`, `rows`, `to_csv` |
| [`ForwardResult`](#forwardresult) | Volume-detector tallies of a 3D forward run (`forward`). | `from_json`, `per_unit_fluence`, `flux`, `species_flux`, `fold` |
| [`ForwardDetector`](#forwarddetector) | One volume detector of a forward run. | `dose_rad` |
| [`RaytraceResult`](#raytraceresult) | Ray-trace doses at every detector (`raytrace_detectors`): one row per detector of the columns `raytrace` returns. | `has_curve`, `dose`, `dose_map` |
| [`TableResult`](#tableresult) | A CSV the engine wrote, as columns. |  |
| [`DoseMap`](#dosemap) | Values on a flat grid of points: one matrix per layer. | `from_points`, `to_csv`, `color_map`, `from_csv` |
| [`Groups`](#groups) | The engine's energy groups. |  |

**Responses**

| Name | What it is | Methods and properties |
|---|---|---|
| [`Response`](#response) | A response per unit fluence, by particle, as a function of energy. | `from_function`, `from_table`, `from_csv`, `group_average` |
| [`srtc.spectrum_weighted`](#srtcspectrum_weighted) | Fold a response over an *unshielded* spectrum: `∫ R(E) φ(E) dE`. |  |

**Saving a study**

| Name | What it is | Methods and properties |
|---|---|---|
| [`Study`](#study) | A model with its environment, run settings and results, in one file. | `save`, `load`, `install_materials`, `write_viewer_files` |

**Sweeps**

| Name | What it is | Methods and properties |
|---|---|---|
| [`srtc.sweep`](#srtcsweep) | Call `fn(**case)` for every combination of `parameters`. |  |
| [`srtc.replicate`](#srtcreplicate) | Run `fn(seed)` for several seeds and combine the results into one with a standard error from the spread between runs. |  |

**Errors**

| Name | What it is | Methods and properties |
|---|---|---|
| [`SrtcError`](#srtcerror) | Base class for every error this package raises. | `as_dict`, `to_json` |
| [`SrtcWarning`](#srtcwarning) | A caveat about a result, raised as a Python warning. |  |
| [`EngineNotFound`](#enginenotfound) | No usable `srtc` program, image or physics library could be located. |  |
| [`EngineTooOld`](#enginetooold) | The `srtc` binary lacks something this package needs. |  |
| [`EngineError`](#engineerror) | The engine ran and exited with an error. |  |
| [`GeometryError`](#geometryerror) | A geometry cannot be written as a deck, or was built inconsistently. |  |
| [`UnknownMaterial`](#unknownmaterial) | A material name or id is not in the engine's catalogue. |  |
| [`MissingLibraryMaterial`](#missinglibrarymaterial) | A material is in the catalogue but not in the physics library. |  |
| [`CadImportError`](#cadimporterror) | `srtc-cad import` failed, or its artifact cannot be read. |  |
| [`InputError`](#inputerror) | An argument has a value that cannot be used. |  |
| [`MissingFile`](#missingfile) | A file the script names does not exist. |  |
| [`UnknownName`](#unknownname) | A result has no column or layer of that name. |  |

## Engine

### `Engine`

```python
Engine(binary: str | os.PathLike | None = None, data_dir: str | os.PathLike | None = None, *, jobs: int | None = None, allow_stale_data: bool = False, keep_loaded: bool | None = None)
```

A handle on one `srtc` binary and one physics library.

**Parameters**

- `binary`:
  Path to the `srtc` executable. Default: `$SRTC_BIN`, then `srtc`
  on `PATH`, then `target/release/srtc` of the checkout this package
  is installed from.
- `data_dir`:
  The physics library (the directory holding `multigroup_coupled.h5`,
  normally `data/processed/jendl-5`). Default: `$SRTC_DATA_DIR`, then
  the checkout's library.
- `jobs`:
  Worker threads for each run (default: the engine's own default, every
  core).
- `allow_stale_data`:
  Pass `--allow-stale-data`: run against a library built by different
  cross-section code than this binary. Off by default, as in the engine.
- `keep_loaded`:
  Keep an engine process running between runs (`srtc worker`), so the
  physics libraries are read once instead of once per run: about 4 s
  saved on every run after the first. Worth it for sweeps, repeated
  seeds and any script that makes many short runs; the results are the
  same. The process holds the libraries in memory (about 1 GB, more as
  more materials are used) until `close`, the end of a `with`
  block, or the end of the script. Default: on if `$SRTC_KEEP_LOADED`
  is set to anything but `0`, else off. Not available with
  `docker`.

**`docker(image: str = 'srtc-backend', data_volume: str = 'srtc_srtc-data', *, data_dir: str = '/data/jendl-5', docker: str = 'docker', jobs: int | None = None, allow_stale_data: bool = False) -> Engine`**

> An engine that runs inside the SRTC Docker image (the release bundle).
>
> Each command is one `docker run --rm`: the run's working directory is
> mounted at the same path inside the container, and the physics library
> volume is mounted read-only at `/data`. Files outside the working
> directory are not visible to the engine, so pass spectra as
> `Spectrum` objects (which are written into the run
> directory) rather than as paths.
>
> `image` needs the version tag of the installed bundle, as
> `docker image ls srtc-backend` shows it: `srtc-backend:v1.2.3`.
> `data_volume` defaults to the volume the bundle creates.

**`run(args: Sequence[str | os.PathLike], *, cwd: str | os.PathLike | None = None, check: bool = True, echo: bool = False, timeout: float | None = None, env: dict[str, str] | None = None) -> CompletedRun`**

> Run `srtc <args>` and return what it printed.
>
> This is the escape hatch: any engine command works, including ones this
> package has no function for. `echo=True` streams the engine's
> progress to the terminal instead of capturing it. `env` adds
> environment variables for the engine.

**`close() -> None`**

> Stop the engine processes `keep_loaded` left running and free
> their memory. The engine stays usable: the next run starts a new one.

**`common_args() -> list[str]`**

> Global options every transport command of this engine should get.

**`info() -> dict`**

> The engine's own description of itself (`srtc info`), cached.

**`materials`** (property)

> The material catalogue, with which materials the library holds.

**`build_materials(names: Sequence[str | int], *, echo: bool = False) -> CompletedRun`**

> Add materials to the physics library (`srtc data build-material`).
>
> This changes the library on disk and needs the raw nuclear-data store,
> so it is never done implicitly.

**`custom_materials_dir`** (property)

> Where this library's custom materials are defined:
> `$SRTC_USER_MATERIALS_DIR` if set, else `custom_materials` inside
> the library.

**`custom_materials() -> dict[int, CustomMaterial]`**

> `{id: material}` for every custom material defined for this library.

**`with_library_copy(directory: str | os.PathLike) -> Engine`**

> This engine on its own copy of the physics library in `directory`.
>
> Adding a material changes the library on disk. Work on a copy to leave
> a shared one as it is. A copy that already exists is used as it stands,
> so a script can be run again.

**`add_custom_material(material: CustomMaterial, *, build: bool = True, echo: bool = False) -> Material`**

> Define `material` for this library and build its cross sections.
>
> Building takes several minutes, changes the library on disk (see
> `with_library_copy`) and needs the raw nuclear-data store. A
> material that is already there is not built again. The name of an
> existing material cannot be reused for a different one: the library
> keeps cross sections, not the recipe, so a changed composition would
> silently run on the old data.

### `srtc.default_engine`

```python
srtc.default_engine() -> Engine
```

The engine used when a function is not given one. Created on first use.

### `srtc.set_default_engine`

```python
srtc.set_default_engine(engine: Engine | None) -> None
```

Make `engine` the one every function uses by default (`None` resets).

### `CompletedRun`

```python
CompletedRun(args: list[str], returncode: int, stdout: str, stderr: str, env: dict[str, str] = <factory>) -> None
```

What one engine invocation printed.

**`command_line`** (property)

> The command as a shell would take it, with the variables it needs.

**`log`** (property)

> Standard error followed by standard output.

### `Materials`

```python
Materials(materials: Iterable[Material], aliases: dict[str, int], library_ids: Iterable[int] | None = None)
```

Lookup of materials by name, alias, slug or id.

Built from `srtc info`, so a name resolves here exactly as it does in a
deck. `in_library` says which materials the physics library can transport
in 3D today; the rest need `Engine.build_materials` first.

**`resolve(key: str | int | Material) -> Material`**

> The material a name, alias, slug or id refers to.

**`search(text: str, limit: int | None = None) -> list[Material]`**

> Materials whose name or slug contains `text` (case-insensitive).

**`in_library(key) -> bool`**

> Whether the physics library holds this material for 3D transport.

### `Material`

```python
Material(id: int, name: str, slug: str, density_g_cm3: float) -> None
```

One catalogue material.

### `CustomMaterial`

```python
CustomMaterial(name: str, density_g_cm3: float, weight: dict[str, float] | None = None, atoms: dict[str, float] | None = None) -> None
```

A material of your own: a name, a density and an elemental composition.

Give the composition by weight or by atoms; it is normalised, so parts,
percentages and fractions all work.

>>> srtc.CustomMaterial("Board laminate", 1.85, weight={"Si": 0.27, "O": 0.42, "C": 0.27, "H": 0.04})
>>> srtc.CustomMaterial("Silica", 2.2, atoms={"Si": 1, "O": 2})

Make it usable with `Engine.add_custom_material`. The density is
part of the material: a `Geometry` gives every body its material's own
density, so the same composition at two densities is two materials.

**`slug`** (property)

> The name as the engine looks it up.

**`atom_fractions() -> dict[str, float]`**

> `{symbol: atom fraction}`, summing to 1.

**`weight_fractions() -> dict[str, float]`**

> `{symbol: weight fraction}`, summing to 1.

## Geometry

### `Geometry`

```python
Geometry(title: str | None = None)
```

An ordered set of bodies and detectors.

>>> geo = Geometry()
>>> hull = geo.add(Sphere(10.0), "aluminum", name="hull")
>>> cavity = geo.add(Sphere(9.5), None, name="cavity")      # hollow it out
>>> det = geo.add_detector((0, 0, 0), name="centre")

**`add(shape: Shape, material: str | int | None, name: str | None = None) -> Body`**

> Add a solid. `material=None` makes it void (a cavity).
>
> Where it overlaps bodies added before it, the new body wins.

**`add_shell(inner_radius: float, thickness: float, material: str | int, center: Vec = (0.0, 0.0, 0.0), name: str | None = None, inside: str | int | None = None) -> tuple[Body, Body]`**

> A spherical shell: returns `(shell, interior)`.
>
> `inside` is the material filling the interior (default void).

**`bounds() -> tuple[ndarray, ndarray]`**

> Bounding box of every body.

**`locate(points) -> list[Body | None]`**

> The body each point is in (`None` = the space outside every body).

**`inside(body: Body, points, margin: float = 0.0) -> ndarray`**

> Which points lie in `body` itself — not in a later body that
> overlaps it — and at least `margin` cm from any of its surfaces.

**`add_detector(position: Vec, name: str | None = None) -> PointDetector`**

> Add one point detector at `position` [cm].

**`add_detectors(points, prefix: str = 'det', inside: Body | None = None, margin: float = 0.0001) -> list[PointDetector]`**

> Add a point detector at every row of `points` (an `(N, 3)` array).
>
> With `inside=body`, only the points that lie in that body — at least
> `margin` cm from its surfaces — are kept. A detector exactly on a
> material boundary can read zero, so the default margin is 1 µm.

**`add_volume_detector(body: Body, name: str | None = None) -> VolumeDetector`**

> Score the volume-averaged flux and dose of `body` in a forward run.

**`detector_positions() -> ndarray`**

> `(N, 3)` array of the point-detector positions, in order.

**`world_sphere() -> tuple[ndarray, float]`**

> The sphere bounding the space region: `self.world` if set, else
> centred on the bodies with a radius of their largest extent.

**`space_region_id`** (property)

> Region id of the void around the bodies — where the environment is.

**`build(materials: Materials) -> _Deck`**

> Write the deck text, resolving material names through `materials`.

**`to_deck(materials: Materials | None = None) -> str`**

> The deck text. Needs the material catalogue to turn names into ids
> (default: the default engine's).

### `DeckGeometry`

```python
DeckGeometry(text: str, source: str | None = None)
```

A geometry that already exists as a deck file (hand-written, exported
from the viewer, or made by `srtc-cad`).

The deck's own cells and surfaces are used as they are. Point detectors can
still be added from Python; they are appended as `FC` cards.

### `Sphere`

```python
Sphere(radius: float, center: Vec = (0.0, 0.0, 0.0)) -> None
```

A sphere of `radius` centred at `center`.

**`card() -> str`**

> The surface card body (without the id) that defines this solid.

**`bounds()`**

> Axis-aligned bounding box `(lower, upper)`.

**`signed_distance_bound(points)`**

> Negative inside, positive outside; magnitude is a lower bound on the
> distance to the surface (exact for spheres and axis-aligned boxes).

### `Box`

```python
Box(lower: Vec, upper: Vec) -> None
```

An axis-aligned box from corner `lower` to corner `upper`.

**`centered(size: Vec, center: Vec = (0.0, 0.0, 0.0)) -> Box`**

> A box of full widths `size` centred at `center`.

**`card() -> str`**

> The surface card body (without the id) that defines this solid.

**`bounds()`**

> Axis-aligned bounding box `(lower, upper)`.

**`signed_distance_bound(points)`**

> Negative inside, positive outside; magnitude is a lower bound on the
> distance to the surface (exact for spheres and axis-aligned boxes).

### `Cylinder`

```python
Cylinder(base: Vec, axis: Vec, radius: float) -> None
```

A right circular cylinder: `base` centre, `axis` vector (its length
is the height), `radius`.

**`card() -> str`**

> The surface card body (without the id) that defines this solid.

**`bounds()`**

> Axis-aligned bounding box `(lower, upper)`.

**`signed_distance_bound(points)`**

> Negative inside, positive outside; magnitude is a lower bound on the
> distance to the surface (exact for spheres and axis-aligned boxes).

### `OrientedBox`

```python
OrientedBox(corner: Vec, edge1: Vec, edge2: Vec, edge3: Vec) -> None
```

A rotated box: `corner` plus three mutually perpendicular edge vectors.

**`card() -> str`**

> The surface card body (without the id) that defines this solid.

**`bounds()`**

> Axis-aligned bounding box `(lower, upper)`.

**`signed_distance_bound(points)`**

> Negative inside, positive outside; magnitude is a lower bound on the
> distance to the surface (exact for spheres and axis-aligned boxes).

### `Body`

```python
Body(shape: Shape, material: str | int | None, name: str, index: int) -> None
```

One shape filled with one material. Returned by `Geometry.add`.

**`region_id`** (property)

> The id the engine knows this body by (config files, tallies).

### `PointDetector`

```python
PointDetector(id: int, name: str, position: tuple[float, float, float]) -> None
```

A point where dose is scored. `id` is the deck's `FC` number.

### `VolumeDetector`

```python
VolumeDetector(id: int, name: str, body: Body) -> None
```

A body whose volume-averaged flux and dose a forward run scores.

## CAD assemblies

### `Assembly`

```python
Assembly(artifact: str | os.PathLike)
```

An imported CAD assembly, ready to be given materials and detectors.

Make one with `import_cad` (converts a STEP or IGES file) or
`load` (opens an artifact already converted). It is accepted wherever
a `Geometry` is: `srtc.adjoint`, `srtc.forward`, `srtc.raytrace`.

Selecting parts. Every method that takes `parts` accepts a `Part`,
a part id (`"p0007"`), a name or shell-style pattern matched without
regard to case against part names (`"*bolt*"`), or a list of those. A
pattern that matches nothing is an error, never a silent no-op.

**`load(artifact: str | os.PathLike) -> Assembly`**

> Open an artifact directory written earlier by `srtc-cad import`.

**`import_cad(cad_file: str | os.PathLike, out: str | os.PathLike | None = None, *, lin_defl_mm: float | None = None, ang_defl_deg: float | None = None, max_hole_perimeter_mm: float | None = None, reuse: bool = True, cad_binary: str | os.PathLike | None = None, timeout: float | None = None) -> Assembly`**

> Convert a STEP (`.step` / `.stp`) or IGES (`.igs` / `.iges`)
> file and open the result.
>
> `out` is the artifact directory (default: `<file stem>.geo` beside
> the CAD file). With `reuse=True` an artifact that is already there
> and newer than the CAD file is opened without converting again — a
> large assembly takes minutes to convert and a second to reopen.
>
> `lin_defl_mm` / `ang_defl_deg` set how finely curved faces are
> meshed (smaller is finer and slower; the importer's defaults suit most
> models). A STEP file keeps its design tree and part names. An IGES file
> keeps what it has: subfigures become shared parts and tree levels, named
> where the file names them (`group_N` / `body_N` otherwise); one with
> no subfigures is a flat list of parts, each placed once.

**`part(key: str | Part) -> Part`**

> Exactly one part, by id, exact name or pattern.

**`find_parts(parts='*', *, missing_ok: bool = False) -> list[Part]`**

> The parts a selector names (see the class notes), in file order.

**`find_instances(pattern: str) -> list[Instance]`**

> Instances whose tree path matches a pattern (`"*/left wing/*"`).
>
> Use this to act on one branch of the tree; use `find_parts` to act
> on every placement of a part wherever it sits.

**`instances_of(parts) -> list[Instance]`**

> Every placement of the parts a selector names.

**`tree() -> TreeNode`**

> The design tree, built from the instances' paths.

**`tree_text(max_depth: int | None = None) -> str`**

> The design tree as indented text. Identical siblings are shown once
> with a count (`bolt [p0004] ×6`, `bracket/ ×2`); counts multiply
> down the tree. Read this first to learn a model.

**`parts_table() -> str`**

> One line per part: id, name, how many times it is placed, size,
> volume, import outcome and material. Sorted by total volume.

**`problems() -> list[str]`**

> What a careful user should know before trusting a run: parts that
> failed to import (left out), parts with an open surface, parts whose
> mesh volume is suspect, and parts with no material yet.

**`set_material(parts, material: str | int | None) -> list[Part]`**

> Give every instance of the selected parts one material.
>
> `material` is a name or id from the engine's catalogue, or `None`
> for void. Later calls override earlier ones, so set the common
> material first and the exceptions after. Returns the parts changed.

**`assign_materials(rules: dict[str, str | int | None] | Sequence[tuple], default: 'object' = UNSET) -> dict[str, list[Part]]`**

> Apply `{pattern: material}` rules in order; later rules win.
>
> `default` is given first to every part. Returns what each rule
> matched, with the parts no rule touched under `"(unmatched)"` — check
> that list rather than assuming the rules covered the model. A rule
> that matches nothing is reported as an empty list, not an error.

**`set_instance_material(instances: Instance | Iterable[Instance], material) -> None`**

> Give some placements a material of their own, leaving the part's
> other instances alone. `UNSET` returns them to the part's material.

**`unassigned() -> list[Part]`**

> Usable parts that still have an instance with no material.

**`materials_used() -> list`**

> The distinct materials assigned, in first-use order.

**`mass_table(materials: Materials | None = None) -> dict`**

> Mass in grams per material, from mesh volumes and densities. Parts
> that are not watertight contribute their (unreliable) mesh volume.

**`add_detector(position, name: str | None = None) -> PointDetector`**

> Add one point detector at `position` [cm], in the assembly's frame.

**`add_detectors(parts, *, local_point=None, offset=(0.0, 0.0, 0.0), prefix: str | None = None)`**

> Add a point detector in EVERY instance of the selected parts.
>
> The point is given once, in the part's own frame, and carried to each
> placement by that instance's transform — so it sits at the same spot of
> the part wherever and however the part is placed. Default: the centre
> of the part's bounding box, moved by `offset` (part frame, cm).
>
> The centre of a hollow or L-shaped part can lie outside its material;
> pass `local_point` for those. Returns `{Instance: PointDetector}` in
> instance order. Detectors are named `<part name>_<k>` (`k` counts
> that part's instances from 1) unless `prefix` is given.

**`add_volume_detectors(parts, prefix: str | None = None) -> dict`**

> Score the volume-averaged flux and dose of EVERY instance of the
> selected parts in a forward run. Returns `{Instance: VolumeDetector}`.

**`detector_positions() -> ndarray`**

> `(N, 3)` array of the point-detector positions, in order.

**`bounds() -> tuple[ndarray, ndarray]`**

> Bounding box of every placed instance.

**`world_sphere() -> tuple[ndarray, float]`**

> The sphere bounding the space region: `self.world` if set, else
> the assembly's bounding sphere with half as much again.

**`space_region_id`** (property)

> Region id of the void around the parts — where the environment is.

**`build(materials: Materials) -> _Deck`**

> Write the deck text, resolving material names through `materials`.

**`to_deck(materials: Materials | None = None) -> str`**

> The deck text (it refers to the artifact's `geometry.h5` by
> absolute path, so the artifact must stay where it is).

### `Part`

```python
Part(id: str, name: str, outcome: str, watertight: bool, volume_cm3: float, bbox_min: ndarray | None, bbox_max: ndarray | None, warnings: list[str], material: 'object' = UNSET, instances: list[Instance] = <factory>) -> None
```

One piece of CAD geometry; every placement of it is an `Instance`.

`outcome` is the importer's verdict: `clean` and `healed` parts are
closed solids; `degraded` parts have an open or inconsistent surface and
are transported with a slower, tolerant inside test; `failed` parts have
no geometry and are left out of every run.

**`usable`** (property)

> Whether the part has geometry to transport.

**`size_cm`** (property)

> Extent of the part's own bounding box, `(dx, dy, dz)`.

**`local_center`** (property)

> Centre of the part's bounding box, in the part's own frame.

### `Instance`

```python
Instance(index: int, path: str, part: Part, transform: ndarray, own_material: 'object' = UNSET, _selector: str = '', _levels: tuple = ()) -> None
```

One placement of a `Part`.

`path` is its place in the design tree (`truck/axle/wheel`);
`transform` the 3×4 matrix taking the part's own frame to the assembly's,
translations in cm.

**`region_id`** (property)

> The id the engine knows this instance by (tallies, volume detectors).

**`material`** (property)

> The material in force: this instance's own, else its part's.

**`to_world(local_points) -> ndarray`**

> Take points from the part's own frame to the assembly's.

**`center`** (property)

> The centre of the part's bounding box, placed in the assembly.

**`bounds() -> tuple[ndarray, ndarray]`**

> Axis-aligned box around this placement (of the part's own box, so
> it is generous for a rotated part).

### `TreeNode`

```python
TreeNode(name: str, path: str, children: list[TreeNode] = <factory>, instance: Instance | None = None) -> None
```

One level of the design tree. Leaves hold an `Instance`.

**`walk() -> Iterable[TreeNode]`**

> This node and everything under it, depth first.

**`instances() -> list[Instance]`**

> Every instance at or under this node.

## Detector positions (`srtc.points`)

### `srtc.points.grid`

```python
srtc.points.grid(lower: Vec, upper: Vec, spacing: float | Vec | None = None, shape: Sequence[int] | None = None) -> ndarray
```

A regular lattice filling the box `lower`..`upper`.

Give either `spacing` (cm; one number or one per axis) or `shape`
(points per axis). With `spacing` the lattice is centred in the box, so
no point sits on a face. With `shape` a count of 1 puts the point at the
middle of that axis.

### `srtc.points.line`

```python
srtc.points.line(start: Vec, end: Vec, n: int, endpoints: bool = True) -> ndarray
```

`n` evenly spaced points from `start` to `end`.

`endpoints=False` insets them by half a step — useful when the ends sit
on a material boundary.

### `srtc.points.depths_below`

```python
srtc.points.depths_below(surface_point: Vec, inward: Vec, depths_cm: Sequence[float]) -> ndarray
```

Points at the given depths along `inward` from `surface_point` —
a depth-dose line under a face.

### `srtc.points.circle`

```python
srtc.points.circle(center: Vec, radius: float, n: int, normal: Vec = (0.0, 0.0, 1.0)) -> ndarray
```

`n` points evenly spaced on a circle around `normal`.

### `srtc.points.sphere_surface`

```python
srtc.points.sphere_surface(center: Vec, radius: float, n: int) -> ndarray
```

`n` points spread nearly uniformly over a sphere (Fibonacci lattice).

## Spectra

### `Spectrum`

```python
Spectrum(energy_mev, flux, particle: str | None = None, label: str | None = None)
```

A differential spectrum: `flux` [1/cm²/MeV per time unit] at `energy_mev`.

The time unit is whatever the source data uses: per day for a daily flux,
the whole mission for a fluence. Doses come back per the same unit. Points
are kept sorted by energy. A point at zero energy or flux is left out, as the
engine leaves it out; a negative or non-finite one is refused, because
leaving it out would change the dose.

**`from_file(path: str | os.PathLike, particle: str | None = None, label: str | None = None)`**

> Read a spectrum file.
>
> Two layouts are recognised: the two-column `energy, flux` table
> (comma or whitespace separated, `#`/`!` comments, optional header
> row), and the wide IRENE/Shield2Dose export with an
> `Energy levels (MeV):` header line.
>
> Of a wide export the last row is read. IRENE's accumulated fluence
> grows from row to row, so that is the total over the whole run, not
> one day: divide by the run's length for a daily flux. A file does not
> reliably say what time its flux covers, so ask whoever made it.

**`from_function(fn: Callable[[ndarray], ndarray], e_min_mev: float, e_max_mev: float, n: int = 200, particle: str | None = None, label: str | None = None)`**

> Tabulate `fn(energy_mev)` on `n` log-spaced points.

**`scaled(factor: float) -> Spectrum`**

> The same spectrum times `factor` (unit change, mission length, margin).

**`clipped(e_min_mev: float | None = None, e_max_mev: float | None = None) -> Spectrum`**

> Only the points inside `[e_min_mev, e_max_mev]`.

**`integral(e_min_mev: float | None = None, e_max_mev: float | None = None) -> float`**

> Integral flux [1/cm² per time unit] over an energy window.
>
> Integrated piecewise as a power law between points (log-log
> interpolation).

**`write(path: str | os.PathLike) -> Path`**

> Write the wide layout every engine command reads.

**`write_csv(path: str | os.PathLike) -> Path`**

> Write a plain two-column `energy_mev,flux` table.

## Running

### `srtc.adjoint`

```python
srtc.adjoint(geometry, sources, *, histories: int = 2000, seed: int = 1, detector_areal_g_cm2: float | None = None, sampling: str | None = None, source_region: int | None = None, neutrons: bool | None = None, config: dict | None = None, engine: Engine | None = None, workdir: str | os.PathLike | None = None, echo: bool = False) -> AdjointResult
```

Dose at every point detector of `geometry` from an isotropic
environment outside it, by 3D adjoint Monte Carlo.

**Parameters**

- `geometry`:
  A `Geometry`, an `Assembly` (imported CAD), a
  `DeckGeometry`, or a path to a deck.
- `sources`:
  The environment: `{"proton": spectrum, "electron": spectrum}`, a list
  of `Spectrum` objects that carry their particle, or
  `{label: spectrum}` for several spectra of one particle. A spectrum
  may also be a path to a spectrum file.
- `histories`:
  Adjoint histories per detector and source. The engine's `n_histories`.
- `seed`:
  Random seed.
- `detector_areal_g_cm2`:
  Thickness of the silicon the dose is scored in (default: the engine's,
  1e-3 g/cm², i.e. 4.3 µm). For a thickness in cm multiply by 2.33.
- `sampling`:
  `"fixed_per_bin"` or `"population"` — how histories are spread over
  the detector's energy groups (default: the engine's).
- `source_region`:
  Region id the environment enters from. Default: the space around the
  geometry.
- `neutrons`:
  Transport neutrons. Default: only if a source is a neutron spectrum.
  They add run time and carry little dose behind ordinary shielding; turn
  them on behind more than about 20 g/cm². A run without them warns
  (`SrtcWarning`) when a detector is behind more than that. Needs a
  physics library built with neutron data.
- `config`:
  Extra engine config, laid over what this function writes — for any
  setting it has no argument for, e.g. `{"weight": {...}}`.
- `workdir`:
  Keep the run's files here instead of a deleted temporary directory.
- `echo`:
  Show the engine's progress in the terminal.

**Returns**

- `AdjointResult`:
  Silicon dose per detector, per source and per arriving species, each
  with its statistical error, and the per-group fluence needed to fold
  other responses.

### `srtc.forward`

```python
srtc.forward(geometry, source: Beam | PointSource | Environment, *, histories: int = 20000, seed: int = 1, mesh_tallies: Sequence[MeshTally] = (), config: dict | None = None, engine: Engine | None = None, workdir: str | os.PathLike | None = None, echo: bool = False) -> ForwardResult
```

Flux and dose in the volume detectors of `geometry`, by 3D forward
Monte Carlo.

The geometry needs at least one volume detector
(`Geometry.add_volume_detector`) or mesh tally.

Detector results are per source particle for a `Beam` or
`PointSource`, and per time unit of the spectrum for an
`Environment` (so they compare directly with `adjoint`).
Mesh tally files are always per source particle.

### `Beam`

```python
Beam(particle: str, energy_mev: float, position: Sequence[float], direction: Sequence[float], spread: dict = <factory>) -> None
```

A mono-energetic pencil beam from `position` along `direction`.

`spread` widens it, with Gaussian widths under any of the keys
`spatial_sigma_cm`, `energy_sigma_mev` and `angular_sigma_deg`.

A result is per particle of the beam, averaged over the whole scoring
volume. For the dose from a wide, even beam of a given fluence, multiply it
by the area of the scoring volume facing the beam [cm²] and by the fluence
[particles/cm²].

### `PointSource`

```python
PointSource(particle: str, energy_mev: float, position: Sequence[float]) -> None
```

A mono-energetic isotropic point source at `position`.

### `Environment`

```python
Environment(spectrum: Spectrum | str | os.PathLike, particle: str | None = None, region_id: int | None = None) -> None
```

An isotropic environment filling the space around the geometry, with the
energy spectrum of `spectrum`.

### `MeshTally`

```python
MeshTally(name: str, origin: Sequence[float], size: Sequence[float], bins: Sequence[int], score: Sequence[str] = ('flux',), particles: Sequence[str] = ()) -> None
```

A Cartesian mesh tally, written by the run as a VTK `.vti` file.

### `srtc.raytrace`

```python
srtc.raytrace(geometry, sources, detector: Sequence[float] = (0.0, 0.0, 0.0), *, curve: TableResult | str | os.PathLike | None = None, n_azimuth: int = 180, n_polar: int = 90, detector_material: str = SI, detector_thickness_cm: float = 0.01, engine: Engine | None = None, workdir: str | os.PathLike | None = None, echo: bool = False) -> TableResult
```

Sector-analysis (ray-trace) dose at one point: rays from `detector`
through the geometry, each path's shielding transported in 1D.

Faster than Monte Carlo and exact for the shielding distribution, but it
ignores scattering between paths. The result's columns are the engine's
summary row (`dose_rad_day`, `dose_proton`, `min_depth_g_cm2` ...);
`result.sections` holds the `thickness` distribution, the transmitted
`spectra` and the `let` spectrum when the engine wrote them.

`curve` is a dose-depth curve (from `dose_depth_curve`, or a curve
file) to look up on the same rays: its dose is `curve_dose_rad_day`,
beside the engine's own. See `raytrace_detectors` for every detector
of a geometry at once.

### `srtc.raytrace_detectors`

```python
srtc.raytrace_detectors(geometry, sources, *, curve: TableResult | str | os.PathLike | None = None, n_azimuth: int = 180, n_polar: int = 90, detector_material: str = SI, detector_thickness_cm: float = 0.01, parallel: int = 8, engine: Engine | None = None, workdir: str | os.PathLike | None = None) -> RaytraceResult
```

`raytrace` at every point detector of `geometry`.

With `curve`, a dose-depth curve covering all the sources
(`dose_depth_curve([protons, electrons], ...)`), each detector gets two
doses from the same rays: the curve looked up at each ray's areal depth,
and the engine's own transport of the spectra through each ray's materials.
Warns when a path is thinner or thicker than the curve covers.

`parallel` points are traced at once, sharing the cores between them.

### `srtc.dose_depth_curve`

```python
srtc.dose_depth_curve(spectrum, *, particle: str | None = None, material: str = 'al', depths_mm: Sequence[float] | None = None, depths_g_cm2: Sequence[float] | None = None, histories_per_bin: int = 2000, seed: int = 1, transport_geometry: str | None = None, detector_material: str | None = None, spectra: bool = False, damage_material: str | None = None, damage_thickness_um: float = 100.0, fluence: bool = False, extra_args: Sequence[str] = (), engine: Engine | None = None, workdir: str | os.PathLike | None = None, echo: bool = False) -> TableResult
```

Dose behind a range of shield thicknesses, by 1D forward Monte Carlo.

`spectrum` is one spectrum (or a path to its file), or several sources
in any form `adjoint` takes, e.g. `[protons, electrons]` — one curve
for the whole environment, with a column for each particle's share.

The dose column is labelled per day. If the spectra are totals over a
mission, `fluence=True` labels it `rad` instead; the numbers are the
same. `result.text` is the curve file itself, which `raytrace` and
`raytrace_detectors` take as `curve=`.

Give `depths_mm` or `depths_g_cm2`. The result's columns are the
engine's curve table. `transport_geometry` is `"straight_ahead"` (the
default: particles meet the shield head on), `"infinite_slab"` (a flat
plate in an isotropic environment) or `"spherical_4pi"` (the centre of a
solid sphere: use this to compare with a part inside a spacecraft). The
table has no error column: repeat with another `seed` to see the
statistical scatter. With `spectra=True` the transmitted spectra are in
`result.sections["spectra"]`. `damage_material` (`"si"`, `"gaas"`,
... or any material in the library) adds displacement-damage columns in
MeV/g for a part of that material, `damage_thickness_um` thick:
`niel_proton`, `niel_electron`, `niel_neutron` (only when the library
has neutron data) and `niel_total`. `extra_args` passes any further
`srtc dose-depth-curve` options through unchanged.

### `srtc.run_deck`

```python
srtc.run_deck(deck: str | os.PathLike, output: str | os.PathLike, *, extra_args: Sequence[str] = (), engine: Engine | None = None, echo: bool = False) -> CompletedRun
```

Run an existing input deck or TOML config: `srtc -i deck -o output`.

### `srtc.cli`

```python
srtc.cli(*args, engine: Engine | None = None, cwd=None, echo: bool = False) -> CompletedRun
```

Run any engine command: `srtc.cli("data", "status", "--data-dir", d)`.

## Results

### `AdjointResult`

```python
AdjointResult(score: ndarray, groups: Groups, born_response: ndarray, detector_names: Sequence[str], detector_positions: ndarray, source_labels: Sequence[str], source_particles: Sequence[str], *, score_var: ndarray | None = None, rad_per_mev_per_g: float = 1.602176634e-08, response_material: str = 'silicon', detector_areal_g_cm2: float | None = None, neutrons: bool = True, warnings: Sequence[str] = (), meta: dict | None = None)
```

Dose at point detectors from an adjoint run (`adjoint`).

The primary data is `score[detector, source, group]`: the dose
contribution, in MeV/g per source time unit, of each energy group of the
particles *arriving at the detector*. Everything else is derived from it.

Results support `*` and `+`: multiply by a number to change units or
scale to a mission, add two results of the same run layout to combine
environments.

**`from_json(path: str | os.PathLike) -> AdjointResult`**

> Read the JSON written by `srtc detector-report --json`.

**`detector_index(detector) -> int`**

> Index of a detector given its name, its index, or a detector object.

**`dose(unit: str = 'rad', source=None, species: str | None = None) -> ndarray`**

> Dose at each detector, summed over sources, per source time unit.
>
> `unit`: `"rad"`, `"krad"`, `"Gy"` or `"MeV/g"`.
> `source`: restrict to one source label/particle (or a list of them).
> `species`: restrict to the particles *arriving at the detector* —
> e.g. `species="photon"` is the bremsstrahlung part of an electron run.

**`dose_se(unit: str = 'rad', source=None) -> ndarray | None`**

> Statistical standard error of `dose`: from the engine's
> per-history variance, or, after `combine`, from the spread
> between repeated runs. `None` only for a result built without
> variances.

**`dose_by_source(unit: str = 'rad') -> dict`**

> `{source label: dose per detector}`.

**`dose_by_species(unit: str = 'rad', source=None) -> dict`**

> `{arriving species: dose per detector}`. No `"neutron"` entry if
> the run did not transport neutrons.

**`fluence(species: str, source=None) -> ndarray`**

> Fluence of `species` arriving at each detector, per energy group:
> `[detector, group]` in 1/cm² per source time unit (integrated over
> each group, not divided by its width).
>
> Recovered from the dose score by dividing out the response the run was
> scored with.

**`flux(species: str, source=None) -> tuple[ndarray, ndarray]`**

> Differential spectrum at each detector: `(energy_mev, flux)` with
> `flux[detector, group]` in 1/cm²/MeV per source time unit — the
> quantity to plot against another code's transmitted spectrum.

**`fold(response: Response, source=None, by_species: bool = False)`**

> Fold a custom `Response` over the fluence at each detector.
>
> Returns one value per detector, in the response's unit times 1/cm² per
> source time unit — or, with `by_species=True`, a dict of those per
> arriving species.
>
> The fluence comes from the finished run, so this costs nothing. The run
> sampled its histories for the dose response; a response that weights
> very different energies will have a larger statistical error than the
> dose does.

**`fold_se(response: Response, source=None) -> ndarray | None`**

> Standard error of `fold`, when per-group variances are known.

**`scaled(factor: float) -> AdjointResult`**

> Everything times `factor`: per-day to per-mission, a design margin.

**`select(detectors: Iterable) -> AdjointResult`**

> A result holding only the given detectors (names, indices or objects).

**`combine(results: Sequence[AdjointResult]) -> AdjointResult`**

> Average repeated runs of one case (different seeds).
>
> The mean replaces the score, and the spread between the runs gives a
> standard error per group — an error bar that assumes nothing about the
> estimator. Needs two or more runs.

**`dose_map(unit: str = 'rad', by_source: bool = False) -> DoseMap`**

> The doses as a grid, for detectors laid out on one. Layers `dose`
> and `rsd` (standard error / dose); `by_source=True` adds the same
> pair for each source.

**`rows(unit: str = 'rad') -> list[dict]`**

> One row per detector: name, position, total dose, dose per source
> and per arriving species.

**`to_csv(path=None, unit: str = 'rad') -> str`**

> The rows as CSV text; also written to `path` if given.

### `ForwardResult`

```python
ForwardResult(detectors: list[ForwardDetector], groups: Groups, meta: dict | None = None)
```

Volume-detector tallies of a 3D forward run (`forward`).

`flux` is the track-length flux in each energy group, in the unit given
by `detector.units`: per source particle for a beam or point source; per
time unit of the spectrum for an `Environment` (per day for a
per-day spectrum), like an adjoint run.

**`from_json(path: str | os.PathLike) -> ForwardResult`**

> Read a `tally.json` written by `srtc mc3d`.

**`per_unit_fluence() -> ForwardResult`**

> An environment run's tallies in absolute units.
>
> The engine tallies per source particle. For an environment source it
> also records the area that converts those to per unit environment
> fluence; this applies it, so dose is MeV/g and flux 1/cm² per time unit
> of the spectrum. `forward` calls this for you.

**`flux(detector, species: str) -> tuple[ndarray, ndarray, ndarray]`**

> `(energy_mev, flux, flux_se)` of one species in one detector, per
> energy group (integrated over the group).

**`species_flux(detector) -> dict`**

> Total flux of each species in a detector: `{species: (value, se)}`.

**`fold(response: Response, detector=None)`**

> Fold a custom response over the flux in a detector (all detectors
> if none is named). Returns `(value, se)` or a dict of them by name.

### `ForwardDetector`

```python
ForwardDetector(id: int, name: str, dose: float, dose_se: float, flux: ndarray, flux_se: ndarray, flux_total: float, flux_total_se: float, volume_cm3: float | None, mass_g: float | None, units: dict) -> None
```

One volume detector of a forward run.

**`dose_rad`** (property)

> The dose in rad (per whatever `units["dose"]` is per).

### `RaytraceResult`

```python
RaytraceResult(columns: dict, detector_names: Sequence[str], detector_positions)
```

Ray-trace doses at every detector (`raytrace_detectors`): one
row per detector of the columns `raytrace` returns.

The columns carry the engine's names, which say "per day"; the doses are per
the time unit of the spectra, like every other result.

**`has_curve`** (property)

> Whether the run was given a dose-depth curve.

**`dose(unit: str = 'rad', method: str = 'transport') -> ndarray`**

> Dose per detector. `method="transport"` is the engine's own, through
> each ray's materials; `"curve"` is the dose-depth curve looked up on
> the same rays.

**`dose_map(unit: str = 'rad') -> DoseMap`**

> The doses as a grid, for detectors laid out on one: layer
> `curve dose` first if the run had a curve, then `transport dose`.

### `TableResult`

```python
TableResult(columns: dict, sections: dict | None = None, comments: list[str] | None = None)
```

A CSV the engine wrote, as columns. Used by `raytrace` and
`dose_depth_curve`.

`result["column"]` is a numpy array (floats where the column is numeric).
`sections` holds any further named tables from the same run.

### `DoseMap`

```python
DoseMap(columns_cm, rows_cm, layers: Mapping[str, ndarray], units: Mapping[str, str] | None = None, axes: tuple[str, str, str] = ('x', 'y', 'z'), plane_cm: float = 0.0)
```

Values on a flat grid of points: one matrix per layer.

Made by `AdjointResult.dose_map` and `RaytraceResult.dose_map`.
`layers[name][row, column]` is the value at `rows_cm[row]`,
`columns_cm[column]`; grid places with no detector are `nan`.

>>> m = result.dose_map()
>>> m["dose"].max(), m["rsd"].max()
>>> m.to_csv("dose_map.csv")

**`from_points(positions, layers: Mapping[str, ndarray], units: Mapping[str, str] | None = None) -> DoseMap`**

> Arrange one value per point into matrices. The points must share one
> coordinate (the plane of the grid); any order works.

**`to_csv(path: str | os.PathLike | None = None, comment: str = '') -> str`**

> Write the matrices, one block per layer: a `# name [unit]` line, a
> header row of column coordinates, then one line per row starting with
> its coordinate. `comment` adds lines of your own at the top.

**`color_map(path: str | os.PathLike | None = None, layer: str | None = None, *, title: str | None = None, subtitle: str | None = None, levels=None, limits: tuple[float, float] | None = None, log: bool | None = None) -> str`**

> Draw one layer as a smooth colour map with labelled contour lines.
>
> Writes an SVG file, which any browser opens; rest on a dot to read that
> detector's value. The colours between detectors are interpolated: they
> pass through every detector and never go beyond the detectors around
> them, so they show roughly what the dose does, and cannot show a feature
> narrower than the grid. Nothing is drawn outside the outermost detectors
> or next to a missing one.
>
> `layer` defaults to the first. `levels` chooses the contour values
> (`[]` for none; an `rsd` layer has none unless you give some, since
> they would only trace the noise);
> `limits=(low, high)` fixes the colour scale, so that several maps can
> be compared. `log` sets a logarithmic scale; by default it is used
> when the values span more than a factor of five.
>
> >>> result.dose_map().color_map("dose.svg", title="Dose behind the board")

**`from_csv(path: str | os.PathLike) -> DoseMap`**

> Read a file `to_csv` wrote.

### `Groups`

```python
Groups(energy_mev: ndarray, lower_mev: ndarray, upper_mev: ndarray, blocks: dict) -> None
```

The engine's energy groups. Every per-group array is indexed like these.

## Responses

### `Response`

```python
Response(functions: Mapping[str, Callable[[ndarray], ndarray]], name: str = 'response', unit: str = '')
```

A response per unit fluence, by particle, as a function of energy.

Units are yours: if a function returns MeV·cm²/g, folding it gives MeV/g;
if it returns cm² (a cross section), folding gives events per target.
Particles the response does not mention contribute nothing.

**`from_function(fn: Callable[[ndarray, str], ndarray], particles=('proton', 'electron'), name: str = 'response', unit: str = '') -> Response`**

> From `fn(energy_mev, particle)`. `energy_mev` is a numpy array;
> return an array of the same shape (or a scalar).

**`from_table(tables: Mapping[str, tuple], name: str = 'response', unit: str = '', interpolation: str = 'loglog', below: str = 'zero', above: str = 'hold') -> Response`**

> From tabulated `{particle: (energy_mev, value)}`.
>
> `interpolation` is `"loglog"` or `"linear"`. Outside the table,
> `below`/`above` are `"zero"` or `"hold"` (keep the end value).
> The defaults suit a NIEL curve: nothing below threshold, flat above the
> last point.

**`from_csv(files: Mapping[str, str | os.PathLike], **kwargs) -> Response`**

> From two-column `energy_mev,value` files, one per particle — the
> layout of the NIEL curves under `data/niel/`.

**`group_average(lower_mev, upper_mev, particle: str) -> ndarray`**

> The response averaged over each energy group `[lower, upper]` in
> lethargy (flat in log E), which is how the engine averages its own.

### `srtc.spectrum_weighted`

```python
srtc.spectrum_weighted(response: Response, spectrum: Spectrum) -> float
```

Fold a response over an *unshielded* spectrum: `∫ R(E) φ(E) dE`.

A quick check of a response against a hand calculation, or the zero-shield
limit of a run.

## Saving a study

### `Study`

```python
Study(name: str, geometry: Geometry | DeckGeometry, sources: list[Spectrum], duration: tuple[float, str] | None = None, spectra: str = 'per_day', description: str = '', settings: dict = <factory>, custom_materials: list[CustomMaterial] = <factory>, curve: TableResult | None = None, raytrace: RaytraceResult | None = None, adjoint: AdjointResult | None = None) -> None
```

A model with its environment, run settings and results, in one file.

>>> study = srtc.Study("board", geo, [protons, electrons], duration=(5, "years"), spectra="total")
>>> study.curve = srtc.dose_depth_curve(study.sources, ...)
>>> study.adjoint = srtc.adjoint(study.geometry, study.sources, ...)
>>> study.save("board.srtcstudy.json.gz")
>>> again = srtc.Study.load("board.srtcstudy.json.gz")

`spectra` says what the spectra are: `"per_day"`, or `"total"` for a
fluence over the whole `duration`. It is recorded, and tells the viewer
how to read them; results stay per the spectra's own time unit.

`custom_materials` is filled in from the engine's library when the study
is saved. `settings` is a free place for anything else worth keeping
(histories, seeds). `geometry` may be a `Geometry` or a
`DeckGeometry`; an imported CAD assembly stays in its own artifact
and is not supported here.

**`save(path: str | os.PathLike, engine: Engine | None = None) -> Path`**

> Write the study as JSON; a name ending in `.gz` is compressed.
>
> Besides everything needed to `load` it, the file holds the deck
> the engine runs, so the model can be read without this package.

**`load(path: str | os.PathLike) -> Study`**

> Read a study back, results included. To run it again in a library
> that lacks its custom materials, call `install_materials` first.

**`install_materials(engine: Engine | None = None, *, echo: bool = False) -> list[Material]`**

> Define and build this study's custom materials in the engine's
> library (`Engine.add_custom_material`).

**`write_viewer_files(directory: str | os.PathLike, engine: Engine | None = None) -> tuple[Path, Path]`**

> Write `<name>.srtcproj.json` (geometry, detectors, spectra) and
> `<name>.srtcmission.json` (spectra, duration, dose-depth curve) for
> the web viewer: open the first with Project → Load and the second with
> File → Mission profiles → Import.
>
> The viewer keeps its own custom materials, numbered in its own order;
> it cannot take them from these files. Warns when the model uses one.

## Sweeps

### `srtc.sweep`

```python
srtc.sweep(fn: Callable, parameters: Mapping[str, Sequence], *, parallel: int = 1) -> list[tuple[dict, object]]
```

Call `fn(**case)` for every combination of `parameters`.

Returns `[(case, result), ...]` in order. `parallel` runs that many
cases at once; each engine run already uses every core, so raise it only
for small cases or after limiting `Engine(jobs=...)`.

>>> def case(thickness_cm, material):
...     geo = build(thickness_cm, material)       # your function
...     return srtc.adjoint(geo, spectra).dose()[0]
>>> table = srtc.sweep(case, {"thickness_cm": [0.1, 0.2, 0.5], "material": ["aluminum", "tungsten"]})

### `srtc.replicate`

```python
srtc.replicate(fn: Callable[[int], AdjointResult], seeds: int | Sequence[int] = 4, *, parallel: int = 1) -> AdjointResult
```

Run `fn(seed)` for several seeds and combine the results into one with
a standard error from the spread between runs.

`seeds` is a count (seeds 1..N) or an explicit list.

>>> result = srtc.replicate(lambda seed: srtc.adjoint(geo, spectra, seed=seed), 8)
>>> result.dose(), result.dose_se()

## Errors

### `SrtcError`

Base class for every error this package raises.

`str(err)` is the whole story: the code, what is wrong, the line of your
script, and what to do. The same as fields: `code` (`"SRTC-MAT-001"`,
see :data:`srtc.CODES`), `message`, `hint`, `argument` and `value`
(the argument at fault and what it was, where one is), `file` and
`line`. `as_dict` and `to_json` give them together.

**`as_dict() -> dict`**

> The error as plain values.

**`to_json() -> str`**

> The error as one line of JSON, for a program or an agent to read.

### `SrtcWarning`

A caveat about a result, raised as a Python warning. It has a `code`
and a `hint` like an error; the run went ahead.

### `EngineNotFound`

No usable `srtc` program, image or physics library could be located.

### `EngineTooOld`

The `srtc` binary lacks something this package needs.

### `EngineError`

The engine ran and exited with an error.

`stderr` and `stdout` hold what it printed; `args_run` the command
line and `returncode` the exit status.

### `GeometryError`

A geometry cannot be written as a deck, or was built inconsistently.

### `UnknownMaterial`

A material name or id is not in the engine's catalogue.

### `MissingLibraryMaterial`

A material is in the catalogue but not in the physics library.

### `CadImportError`

`srtc-cad import` failed, or its artifact cannot be read.

### `InputError`

An argument has a value that cannot be used.

### `MissingFile`

A file the script names does not exist.

### `UnknownName`

A result has no column or layer of that name.
