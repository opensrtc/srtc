"""Run the engine: one function per kind of calculation.

Each function writes its input files into a working directory, runs one
``srtc`` command there, and reads the outputs back. The directory is a
temporary one, removed afterwards, unless ``workdir=`` names a place to keep
it — in which case every file a person would need to repeat the run by hand
is in it, with the command line in ``command.txt``.
"""

from __future__ import annotations

import os
import re
import shutil
import tempfile
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import Mapping, Sequence

import numpy as np

from . import _toml
from .engine import DETECTOR_REPORT_SCHEMA, CompletedRun, Engine, default_engine
from . import _check
from .errors import GeometryError, SrtcError, warn
from .cad import Assembly
from .geometry import DeckGeometry, Geometry, _vec
from .results import AdjointResult, ForwardResult, RaytraceResult, TableResult, _columns
from .spectrum import PARTICLES, Spectrum, particle_name


class _Workdir:
    """A run directory: kept if the caller named it, else temporary."""

    def __init__(self, workdir: "str | os.PathLike | None"):
        self.keep = workdir is not None
        if self.keep:
            self.path = Path(workdir).resolve()
            self.path.mkdir(parents=True, exist_ok=True)
        else:
            self.path = Path(tempfile.mkdtemp(prefix="srtc-"))
        #: Pass on the engine's list of void cells: for a deck this package did
        #: not write, only the engine knows them.
        self.relay_void_warning = False

    def record(self, done: CompletedRun) -> None:
        if self.relay_void_warning:
            for line in done.log.splitlines():
                if line.startswith("srtc: warning:") and " void " in line:
                    warn(line.removeprefix("srtc: warning:").strip(), "SRTC-GEO-102")
        (self.path / "command.txt").write_text(done.command_line + "\n")
        (self.path / "engine.log").write_text(done.log)

    def finish(self, result, done: CompletedRun):
        result.log = done.log
        if self.keep:
            result.workdir = self.path
        else:
            shutil.rmtree(self.path, ignore_errors=True)
        return result

    def abandon(self) -> None:
        if not self.keep:
            shutil.rmtree(self.path, ignore_errors=True)


def _as_spectrum(value, particle: str | None) -> Spectrum:
    if isinstance(value, Spectrum):
        return value if particle is None or value.particle == particle else value.with_particle(particle)
    if isinstance(value, (str, os.PathLike)):
        return Spectrum.from_file(value, particle)
    raise SrtcError(f"expected a Spectrum or a path to a spectrum file, got {type(value).__name__}", code="SRTC-SRC-006")


def _normalise_sources(sources) -> list[tuple[str, Spectrum]]:
    """``[(label, spectrum-with-particle), ...]`` from the forms the API takes."""
    items: list[tuple[str | None, Spectrum]] = []
    if isinstance(sources, Spectrum):
        sources = [sources]
    if isinstance(sources, Mapping):
        for key, value in sources.items():
            try:
                particle = particle_name(key)
                label = None
            except SrtcError:
                particle, label = None, str(key)
            spec = _as_spectrum(value, particle)
            items.append((label, spec))
    else:
        for value in sources:
            if isinstance(value, tuple):
                label, spec = value
                items.append((str(label), _as_spectrum(spec, None)))
            else:
                items.append((None, _as_spectrum(value, None)))
    if not items:
        raise SrtcError("at least one source spectrum is needed", code="SRTC-SRC-006")
    out, seen = [], set()
    for label, spec in items:
        if spec.particle is None:
            raise SrtcError(
                f"source {label or spec.label!r} does not say which particle it is"
                f"{_check.closest(label, PARTICLES) if label else ''}",
                code="SRTC-SRC-005",
            )
        label = label or spec.label or spec.particle
        # `label:particle:file` is split on ':' by the engine.
        label = "".join(ch if ch not in ":\n\r" else "_" for ch in label).strip() or spec.particle
        base, n = label, 2
        while label in seen:
            label, n = f"{base}_{n}", n + 1
        seen.add(label)
        out.append((label, spec))
    return out


def _write_geometry(geometry, engine: Engine, path: Path):
    if isinstance(geometry, (str, os.PathLike)):
        geometry = DeckGeometry.from_file(geometry)
    if not isinstance(geometry, (Geometry, Assembly, DeckGeometry)):
        raise GeometryError(
            "geometry must be a Geometry, an Assembly, a DeckGeometry or a path to a deck file",
            code="SRTC-GEO-003",
        )
    deck = geometry.build(None if isinstance(geometry, DeckGeometry) else engine.materials)
    if deck.material_ids:
        engine.materials.require_in_library(deck.material_ids)
    path.write_text(deck.text)
    void = [
        *(b.name for b in getattr(geometry, "bodies", []) if b.material is None),
        *(i.path for i in getattr(geometry, "instances", []) if i.material is None),
    ]
    if void:
        more = f" and {len(void) - 12} more" if len(void) > 12 else ""
        warn(
            f"{len(void)} part(s) are void and will be crossed as empty space: {', '.join(void[:12])}{more}",
            "SRTC-GEO-102",
        )
    return geometry, deck


def _warn_outside(geometry, positions, names) -> None:
    """Say so when a detector is outside the box around the whole model: most
    often a position in the wrong unit."""
    if not isinstance(geometry, (Geometry, Assembly)):
        return
    lo, hi = geometry.bounds()
    p = np.asarray(positions, dtype=float).reshape(-1, 3)
    slack = 1e-6 * float(np.max(hi - lo))
    out = [n for n, q in zip(names, p) if np.any(q < lo - slack) or np.any(q > hi + slack)]
    if out:
        more = f" and {len(out) - 12} more" if len(out) > 12 else ""
        warn(f"{len(out)} detector(s) lie outside the model, which spans "
             f"({', '.join(f'{v:.4g}' for v in lo)}) to ({', '.join(f'{v:.4g}' for v in hi)}) cm: "
             f"{', '.join(out[:12])}{more}", "SRTC-GEO-101")


def _base_config(engine: Engine, deck, mode: str, workflow: str, n_histories: int, seed) -> dict:
    data = str(engine.require_data_dir())
    cfg: dict = {
        "mode": mode,
        "workflow": workflow,
        "n_histories": int(n_histories),
        "output_path": "results.h5",
        "geometry_path": "geometry.mcnp",
        "xs_path": data,
        "source_path": data,
    }
    if seed is not None:
        cfg["seed"] = int(seed)
    weight: dict = {"weight_diagnostics": False}
    if deck.n_regions is not None:
        weight["region_importances"] = [
            0.0 if i == deck.world_region_id else 1.0 for i in range(deck.n_regions)
        ]
    cfg["weight"] = weight
    return cfg


# ---------------------------------------------------------------------------
# 3D adjoint: dose at point detectors
# ---------------------------------------------------------------------------


def adjoint(
    geometry,
    sources,
    *,
    histories: int = 2000,
    seed: int = 1,
    detector_areal_g_cm2: float | None = None,
    sampling: str | None = None,
    source_region: int | None = None,
    neutrons: bool | None = None,
    config: dict | None = None,
    engine: Engine | None = None,
    workdir: "str | os.PathLike | None" = None,
    echo: bool = False,
) -> AdjointResult:
    """Dose at every point detector of ``geometry`` from an isotropic
    environment outside it, by 3D adjoint Monte Carlo.

    Parameters
    ----------
    geometry:
        A :class:`Geometry`, an :class:`Assembly` (imported CAD), a
        :class:`DeckGeometry`, or a path to a deck.
    sources:
        The environment: ``{"proton": spectrum, "electron": spectrum}``, a list
        of :class:`Spectrum` objects that carry their particle, or
        ``{label: spectrum}`` for several spectra of one particle. A spectrum
        may also be a path to a spectrum file.
    histories:
        Adjoint histories per detector and source. The engine's ``n_histories``.
    seed:
        Random seed.
    detector_areal_g_cm2:
        Thickness of the silicon the dose is scored in (default: the engine's,
        1e-3 g/cm², i.e. 4.3 µm). For a thickness in cm multiply by 2.33.
    sampling:
        ``"fixed_per_bin"`` or ``"population"`` — how histories are spread over
        the detector's energy groups (default: the engine's).
    source_region:
        Region id the environment enters from. Default: the space around the
        geometry.
    neutrons:
        Transport neutrons. Default: only if a source is a neutron spectrum.
        They add run time and carry little dose behind ordinary shielding; turn
        them on behind more than about 20 g/cm². A run without them warns
        (:class:`SrtcWarning`) when a detector is behind more than that. Needs a
        physics library built with neutron data.
    config:
        Extra engine config, laid over what this function writes — for any
        setting it has no argument for, e.g. ``{"weight": {...}}``.
    workdir:
        Keep the run's files here instead of a deleted temporary directory.
    echo:
        Show the engine's progress in the terminal.

    Returns
    -------
    AdjointResult
        Silicon dose per detector, per source and per arriving species, each
        with its statistical error, and the per-group fluence needed to fold
        other responses.
    """
    histories, seed = _check.count(histories, "histories"), _check.count(seed, "seed", at_least=0)
    if detector_areal_g_cm2 is not None:
        _check.number(detector_areal_g_cm2, "detector_areal_g_cm2", above=0)
    if sampling is not None:
        _check.choice(sampling, "sampling", ("fixed_per_bin", "population"))
    _check.config(config)
    engine = engine or default_engine()
    engine.require_schema("detector_report", DETECTOR_REPORT_SCHEMA)
    named = _normalise_sources(sources)
    work = _Workdir(workdir)
    try:
        geometry, deck = _write_geometry(geometry, engine, work.path / "geometry.mcnp")
        work.relay_void_warning = isinstance(geometry, DeckGeometry)
        n_points = len(getattr(geometry, "point_detectors", [])) + len(
            getattr(geometry, "existing_point_detectors", [])
        )
        if n_points == 0:
            raise GeometryError("the geometry has no point detectors", code="SRTC-GEO-007")
        _warn_outside(geometry, [d.position for d in geometry.point_detectors],
                      [d.name for d in geometry.point_detectors])
        cfg = _base_config(engine, deck, "adjoint", "pure_adjoint", histories, seed)
        cfg["weight"]["detector_response_material"] = "silicon"
        if detector_areal_g_cm2 is not None:
            cfg["weight"]["detector_areal_g_cm2"] = float(detector_areal_g_cm2)
        if sampling is not None:
            cfg["source_sampling"] = sampling
        if neutrons is not None:
            cfg["weight"]["adjoint_neutrons"] = bool(neutrons)
        cfg = _toml.merge(cfg, config)
        (work.path / "config.toml").write_text(_toml.dumps(cfg))

        args = ["detector-report", "--config", "config.toml"]
        for i, (label, spec) in enumerate(named):
            name = f"source_{i + 1}_{spec.particle}.csv"
            spec.write(work.path / name)
            arg = f"{label}:{spec.particle}:{name}"
            if source_region is not None:
                arg += f":{int(source_region)}"
            args += ["--source", arg]
        args += ["--output", "report.txt", "--json", "report.json", "--seed", str(int(seed))]
        args += engine.common_args()
        done = engine.run(args, cwd=work.path, echo=echo)
        work.record(done)
        result = AdjointResult.from_json(work.path / "report.json")
        for text in result.warnings:
            warn(text, "SRTC-RUN-101")
    except BaseException:
        work.abandon()
        raise
    return work.finish(result, done)


# ---------------------------------------------------------------------------
# 3D forward: flux and dose in volumes
# ---------------------------------------------------------------------------


@dataclass
class Beam:
    """A mono-energetic pencil beam from ``position`` along ``direction``.

    ``spread`` widens it, with Gaussian widths under any of the keys
    ``spatial_sigma_cm``, ``energy_sigma_mev`` and ``angular_sigma_deg``.

    A result is per particle of the beam, averaged over the whole scoring
    volume. For the dose from a wide, even beam of a given fluence, multiply it
    by the area of the scoring volume facing the beam [cm²] and by the fluence
    [particles/cm²].
    """

    particle: str
    energy_mev: float
    position: Sequence[float]
    direction: Sequence[float]
    spread: dict = field(default_factory=dict)

    def _config(self) -> dict:
        cfg = {
            "kind": "pencil",
            "particle": particle_name(self.particle),
            "energy_mev": _check.number(self.energy_mev, "energy_mev", above=0),
            "position": _vec(self.position, "source position").tolist(),
            "direction": _vec(self.direction, "beam direction").tolist(),
        }
        if self.spread:
            cfg["spread"] = {_check.choice(k, "spread", ("spatial_sigma_cm", "energy_sigma_mev", "angular_sigma_deg")):
                             _check.number(v, f"spread[{k!r}]", at_least=0) for k, v in self.spread.items()}
        return cfg


@dataclass
class PointSource:
    """A mono-energetic isotropic point source at ``position``."""

    particle: str
    energy_mev: float
    position: Sequence[float]

    def _config(self) -> dict:
        return {
            "kind": "point",
            "particle": particle_name(self.particle),
            "energy_mev": _check.number(self.energy_mev, "energy_mev", above=0),
            "position": _vec(self.position, "source position").tolist(),
        }


@dataclass
class Environment:
    """An isotropic environment filling the space around the geometry, with the
    energy spectrum of ``spectrum``."""

    spectrum: "Spectrum | str | os.PathLike"
    particle: str | None = None
    #: Region the particles are born in. Default: the space around the bodies.
    region_id: int | None = None


@dataclass
class MeshTally:
    """A Cartesian mesh tally, written by the run as a VTK ``.vti`` file."""

    name: str
    origin: Sequence[float]
    size: Sequence[float]
    bins: Sequence[int]
    score: Sequence[str] = ("flux",)
    particles: Sequence[str] = ()

    def _config(self) -> dict:
        cfg = {
            "name": self.name,
            "origin": _vec(self.origin, "mesh origin").tolist(),
            "size": _vec(self.size, "mesh size").tolist(),
            "bins": [_check.count(v, "mesh bins") for v in self.bins],
            "score": list(self.score),
        }
        if self.particles:
            cfg["particles"] = [particle_name(p) for p in self.particles]
        return cfg


def forward(
    geometry,
    source: "Beam | PointSource | Environment",
    *,
    histories: int = 20000,
    seed: int = 1,
    mesh_tallies: Sequence[MeshTally] = (),
    config: dict | None = None,
    engine: Engine | None = None,
    workdir: "str | os.PathLike | None" = None,
    echo: bool = False,
) -> ForwardResult:
    """Flux and dose in the volume detectors of ``geometry``, by 3D forward
    Monte Carlo.

    The geometry needs at least one volume detector
    (:meth:`Geometry.add_volume_detector`) or mesh tally.

    Detector results are per source particle for a :class:`Beam` or
    :class:`PointSource`, and per time unit of the spectrum for an
    :class:`Environment` (so they compare directly with :func:`adjoint`).
    Mesh tally files are always per source particle.
    """
    histories, seed = _check.count(histories, "histories"), _check.count(seed, "seed", at_least=0)
    _check.config(config)
    if not isinstance(source, (Beam, PointSource, Environment)):
        raise SrtcError(f"source must be a Beam, a PointSource or an Environment, got {type(source).__name__}",
                        code="SRTC-SRC-006", argument="source")
    engine = engine or default_engine()
    work = _Workdir(workdir)
    try:
        position = getattr(source, "position", None)
        if isinstance(geometry, (Geometry, Assembly)) and position is not None and geometry.world is None:
            centre, radius = geometry.world_sphere()
            reach = float(np.linalg.norm(np.asarray(position, dtype=float) - centre))
            if reach >= radius:
                geometry.world = (tuple(centre), 1.25 * reach)
                try:
                    geometry, deck = _write_geometry(geometry, engine, work.path / "geometry.mcnp")
                    work.relay_void_warning = isinstance(geometry, DeckGeometry)
                finally:
                    geometry.world = None
            else:
                geometry, deck = _write_geometry(geometry, engine, work.path / "geometry.mcnp")
                work.relay_void_warning = isinstance(geometry, DeckGeometry)
        else:
            geometry, deck = _write_geometry(geometry, engine, work.path / "geometry.mcnp")
            work.relay_void_warning = isinstance(geometry, DeckGeometry)
        has_volume = bool(getattr(geometry, "volume_detectors", [])) or "VOLUME" in deck.text.upper()
        if not has_volume and not mesh_tallies:
            raise GeometryError(
                "a forward run scores in volumes, and this geometry has no volume detector",
                code="SRTC-GEO-008",
            )
        cfg = _base_config(engine, deck, "forward", "pure_forward", histories, seed)
        if isinstance(source, Environment):
            spec = _as_spectrum(source.spectrum, source.particle and particle_name(source.particle))
            if spec.particle is None:
                raise SrtcError("Environment needs a particle (on the spectrum or as particle=)", code="SRTC-SRC-005")
            region = source.region_id if source.region_id is not None else deck.space_region_id
            if region is None:
                raise SrtcError("give Environment(region_id=...) when the geometry is a deck file", code="SRTC-SRC-007")
            spec.write(work.path / "source.csv")
            cfg["forward_source"] = {
                "kind": "region",
                "particle": spec.particle,
                "region_id": int(region),
                "fluence_file": "source.csv",
            }
        else:
            cfg["forward_source"] = source._config()
        if mesh_tallies:
            cfg["mesh_tally"] = [m._config() for m in mesh_tallies]
        cfg = _toml.merge(cfg, config)
        (work.path / "config.toml").write_text(_toml.dumps(cfg))
        args = ["mc3d", "--config", "config.toml", "--tally-output", "tally.json", "--vtk-dir", "."]
        args += ["--seed", str(int(seed))] + engine.common_args()
        done = engine.run(args, cwd=work.path, echo=echo)
        work.record(done)
        result = ForwardResult.from_json(work.path / "tally.json")
        if isinstance(source, Environment) and result.environment_area_cm2 is not None:
            result = result.per_unit_fluence()
        if work.keep:
            result.mesh_files = {m.name: work.path / f"{m.name}.vti" for m in mesh_tallies}
    except BaseException:
        work.abandon()
        raise
    return work.finish(result, done)


# ---------------------------------------------------------------------------
# Ray trace: sector-analysis dose at one point
# ---------------------------------------------------------------------------


def _raytrace_inputs(geometry, sources, curve, engine: Engine, folder: Path):
    """Write what every ray trace of one geometry shares; return it with the
    deck lines that name the source files."""
    geometry, deck = _write_geometry(geometry, engine, folder / "geometry.mcnp")
    lines = ["# ray-trace deck written by the srtc Python package", ""]
    for i, (_label, spec) in enumerate(_normalise_sources(sources)):
        name = f"source_{i + 1}_{spec.particle}.csv"
        spec.write_csv(folder / name)
        lines += [f"SPECTRUM PARTICLE={spec.particle.upper()} FILE={name}", ""]
    if curve is not None:
        text = curve.text if isinstance(curve, TableResult) else _check.read_text(curve, "curve file")
        if not text:
            raise SrtcError("curve= takes the result of dose_depth_curve() or a path to a curve file", code="SRTC-RUN-005")
        (folder / "curve.csv").write_text(text)
        lines.append("RAYTRACE_CURVE NAME=C FILE=curve.csv")
    return geometry, deck, lines


def _raytrace_options(engine: Engine, n_azimuth, n_polar, detector_material, detector_thickness_cm) -> dict:
    engine.materials.resolve(detector_material)
    return dict(n_azimuth=_check.count(n_azimuth, "n_azimuth"), n_polar=_check.count(n_polar, "n_polar"),
                detector_material=detector_material,
                detector_thickness_cm=_check.number(detector_thickness_cm, "detector_thickness_cm", above=0))


def _raytrace_point(position, lines, stem: str, options: dict, curve: bool, engine: Engine, folder: Path, echo: bool,
                    threads: "int | None" = None):
    """Trace one point; returns ``(command, table)``."""
    x, y, z = (float(v) for v in position)
    # Log-log: dose falls by decades between the depths of a curve.
    use_curve = " CURVE=C INTERP=LOG" if curve else ""
    text = [
        *lines,
        f"DETECTOR MATERIAL={options['detector_material']} THICKNESS_CM={options['detector_thickness_cm']}"
        f" X={x} Y={y} Z={z}",
        # The deck reader insists on a SHIELD card; with GEOMETRY=MCNP the
        # shielding is the geometry below, not this card.
        "SHIELD MATERIAL=AL THICKNESS_G_CM2=1.0",
        "MCNP_GEOMETRY FILE=geometry.mcnp",
        f"PHYSICS DATA_DIR={engine.require_data_dir()}",
        f"RAYTRACE N_AZIMUTH={int(options['n_azimuth'])} N_POLAR={int(options['n_polar'])} GEOMETRY=MCNP{use_curve}",
        "TRANSPORT METHOD=RAYTRACE",
        "",
    ]
    (folder / f"{stem}.deck").write_text("\n".join(text))
    done = engine.run(["raytrace", "-i", f"{stem}.deck", "-o", f"{stem}.csv"] + engine.common_args(),
                      cwd=folder, echo=echo, env=None if threads is None else {"RAYON_NUM_THREADS": str(threads)})
    return done, TableResult.from_csv_text((folder / f"{stem}.csv").read_text())


def _curve_range_g_cm2(curve, engine: Engine) -> "tuple[float, float] | None":
    """Shallowest and deepest areal depth of a curve file, or ``None`` if its
    depth column is not one this package writes."""
    table = curve if isinstance(curve, TableResult) else _read_curve(Path(curve).read_text())
    for name in table.keys():
        found = re.fullmatch(r"depth \((mm|g/cm²|g/cm2)\s*(.*)\)", name.strip())
        if not found:
            continue
        factor = 1.0
        if found[1] == "mm":
            try:
                factor = 0.1 * engine.materials.resolve(found[2]).density_g_cm3
            except SrtcError:
                return None
        depth = table[name] * factor
        return float(depth.min()), float(depth.max())
    return None


def _check_curve_covers(curve, engine: Engine, shallowest: float, deepest: float) -> None:
    """The engine holds a curve flat beyond its ends; say so when that happens."""
    covered = _curve_range_g_cm2(curve, engine)
    if covered is None:
        return
    lo, hi = covered
    if shallowest < lo * 0.999 or deepest > hi * 1.001:
        warn(
            f"the paths run from {shallowest:.3g} to {deepest:.3g} g/cm2 but the curve only covers "
            f"{lo:.3g} to {hi:.3g}; beyond its ends the curve's end value was used",
            "SRTC-RUN-102",
        )


def raytrace(
    geometry,
    sources,
    detector: Sequence[float] = (0.0, 0.0, 0.0),
    *,
    curve: "TableResult | str | os.PathLike | None" = None,
    n_azimuth: int = 180,
    n_polar: int = 90,
    detector_material: str = "SI",
    detector_thickness_cm: float = 0.01,
    engine: Engine | None = None,
    workdir: "str | os.PathLike | None" = None,
    echo: bool = False,
) -> TableResult:
    """Sector-analysis (ray-trace) dose at one point: rays from ``detector``
    through the geometry, each path's shielding transported in 1D.

    Faster than Monte Carlo and exact for the shielding distribution, but it
    ignores scattering between paths. The result's columns are the engine's
    summary row (``dose_rad_day``, ``dose_proton``, ``min_depth_g_cm2`` ...);
    ``result.sections`` holds the ``thickness`` distribution, the transmitted
    ``spectra`` and the ``let`` spectrum when the engine wrote them.

    ``curve`` is a dose-depth curve (from :func:`dose_depth_curve`, or a curve
    file) to look up on the same rays: its dose is ``curve_dose_rad_day``,
    beside the engine's own. See :func:`raytrace_detectors` for every detector
    of a geometry at once.
    """
    engine = engine or default_engine()
    options = _raytrace_options(engine, n_azimuth, n_polar, detector_material, detector_thickness_cm)
    detector = _vec(detector, "detector position")
    work = _Workdir(workdir)
    try:
        _geometry, _deck, lines = _raytrace_inputs(geometry, sources, curve, engine, work.path)
        work.relay_void_warning = isinstance(_geometry, DeckGeometry)
        _warn_outside(_geometry, [detector], ["detector"])
        done, result = _raytrace_point(detector, lines, "raytrace", options, curve is not None, engine,
                                       work.path, echo)
        work.record(done)
        if curve is not None:
            _check_curve_covers(curve, engine, result["min_depth_g_cm2"][0], result["max_depth_g_cm2"][0])
        for section in ("thickness", "spectra", "let"):
            extra = work.path / f"raytrace.{section}.csv"
            if extra.is_file():
                body = [ln for ln in extra.read_text().splitlines() if ln.strip() and not ln.startswith("#")]
                result.sections[section] = TableResult(_columns(body))
    except BaseException:
        work.abandon()
        raise
    return work.finish(result, done)


def raytrace_detectors(
    geometry,
    sources,
    *,
    curve: "TableResult | str | os.PathLike | None" = None,
    n_azimuth: int = 180,
    n_polar: int = 90,
    detector_material: str = "SI",
    detector_thickness_cm: float = 0.01,
    parallel: int = 8,
    engine: Engine | None = None,
    workdir: "str | os.PathLike | None" = None,
) -> RaytraceResult:
    """:func:`raytrace` at every point detector of ``geometry``.

    With ``curve``, a dose-depth curve covering all the sources
    (``dose_depth_curve([protons, electrons], ...)``), each detector gets two
    doses from the same rays: the curve looked up at each ray's areal depth,
    and the engine's own transport of the spectra through each ray's materials.
    Warns when a path is thinner or thicker than the curve covers.

    ``parallel`` points are traced at once, sharing the cores between them.
    """
    engine = engine or default_engine()
    options = _raytrace_options(engine, n_azimuth, n_polar, detector_material, detector_thickness_cm)
    work = _Workdir(workdir)
    try:
        geometry, _deck, lines = _raytrace_inputs(geometry, sources, curve, engine, work.path)
        work.relay_void_warning = isinstance(geometry, DeckGeometry)
        points = [*getattr(geometry, "existing_point_detectors", []), *geometry.point_detectors]
        if not points:
            raise GeometryError("the geometry has no point detectors", code="SRTC-GEO-007")

        _warn_outside(geometry, [d.position for d in points], [d.name for d in points])
        workers = min(_check.count(parallel, "parallel"), len(points))
        # Left alone, every trace starts a thread per core and they fight over
        # them, which is slower than taking turns.
        threads = max(1, (engine.jobs or os.cpu_count() or 1) // workers)

        def trace(item):
            i, det = item
            return _raytrace_point(det.position, lines, f"raytrace_{i + 1:04d}", options, curve is not None,
                                   engine, work.path, False, threads)

        with ThreadPoolExecutor(workers) as pool:
            runs = list(pool.map(trace, enumerate(points)))
        done = runs[-1][0]
        work.record(done)
        (work.path / "command.txt").write_text("".join(d.command_line + "\n" for d, _t in runs))
        names = list(runs[0][1].keys())
        table = {n: np.concatenate([np.atleast_1d(t[n]) for _done, t in runs]) for n in names}
        result = RaytraceResult(table, [d.name for d in points], [d.position for d in points])
        if curve is not None:
            _check_curve_covers(curve, engine, table["min_depth_g_cm2"].min(), table["max_depth_g_cm2"].max())
    except BaseException:
        work.abandon()
        raise
    return work.finish(result, done)


# ---------------------------------------------------------------------------
# 1D: dose against depth
# ---------------------------------------------------------------------------


#: The first three are the names to use; the engine takes the others as well.
TRANSPORT_GEOMETRIES = (
    "straight_ahead", "infinite_slab", "spherical_4pi", "straight", "straightahead", "one_d", "1d", "infinite",
    "infinite_plane", "plane", "isotropic_slab", "isotropic", "spherical", "spherical4pi", "4pi", "solid_sphere",
    "sphere_centre", "sphere_center",
)


def dose_depth_curve(
    spectrum,
    *,
    particle: str | None = None,
    material: str = "al",
    depths_mm: Sequence[float] | None = None,
    depths_g_cm2: Sequence[float] | None = None,
    histories_per_bin: int = 2000,
    seed: int = 1,
    transport_geometry: str | None = None,
    detector_material: str | None = None,
    spectra: bool = False,
    damage_material: str | None = None,
    damage_thickness_um: float = 100.0,
    fluence: bool = False,
    extra_args: Sequence[str] = (),
    engine: Engine | None = None,
    workdir: "str | os.PathLike | None" = None,
    echo: bool = False,
) -> TableResult:
    """Dose behind a range of shield thicknesses, by 1D forward Monte Carlo.

    ``spectrum`` is one spectrum (or a path to its file), or several sources
    in any form :func:`adjoint` takes, e.g. ``[protons, electrons]`` — one curve
    for the whole environment, with a column for each particle's share.

    The dose column is labelled per day. If the spectra are totals over a
    mission, ``fluence=True`` labels it ``rad`` instead; the numbers are the
    same. ``result.text`` is the curve file itself, which :func:`raytrace` and
    :func:`raytrace_detectors` take as ``curve=``.

    Give ``depths_mm`` or ``depths_g_cm2``. The result's columns are the
    engine's curve table. ``transport_geometry`` is ``"straight_ahead"`` (the
    default: particles meet the shield head on), ``"infinite_slab"`` (a flat
    plate in an isotropic environment) or ``"spherical_4pi"`` (the centre of a
    solid sphere: use this to compare with a part inside a spacecraft). The
    table has no error column: repeat with another ``seed`` to see the
    statistical scatter. With ``spectra=True`` the transmitted spectra are in
    ``result.sections["spectra"]``. ``damage_material`` (``"si"``, ``"gaas"``,
    ... or any material in the library) adds displacement-damage columns in
    MeV/g for a part of that material, ``damage_thickness_um`` thick:
    ``niel_proton``, ``niel_electron``, ``niel_neutron`` (only when the library
    has neutron data) and ``niel_total``. ``extra_args`` passes any further
    ``srtc dose-depth-curve`` options through unchanged.
    """
    engine = engine or default_engine()
    if isinstance(spectrum, (Spectrum, str, os.PathLike)):
        spec = _as_spectrum(spectrum, particle and particle_name(particle))
        if spec.particle is None:
            raise SrtcError("dose_depth_curve needs a particle (on the spectrum or as particle=)", code="SRTC-SRC-005")
        spectra_in = [spec]
    else:
        if particle is not None:
            raise SrtcError("particle= goes with a single spectrum; give each of several its own", code="SRTC-RUN-003")
        spectra_in = [spec for _label, spec in _normalise_sources(spectrum)]
    if (depths_mm is None) == (depths_g_cm2 is None):
        raise SrtcError("give exactly one of depths_mm= or depths_g_cm2=", code="SRTC-RUN-003")
    depths = (_check.numbers(depths_mm, "depths_mm", at_least=0) if depths_mm is not None
              else _check.numbers(depths_g_cm2, "depths_g_cm2", at_least=0))
    histories_per_bin, seed = _check.count(histories_per_bin, "histories_per_bin"), _check.count(seed, "seed", at_least=0)
    engine.materials.resolve(material)
    if transport_geometry is not None:
        transport_geometry = _check.choice(str(transport_geometry).strip().lower().replace("-", "_"),
                                           "transport_geometry", TRANSPORT_GEOMETRIES)
    work = _Workdir(workdir)
    try:
        args = ["dose-depth-curve"]
        for i, spec in enumerate(spectra_in):
            name = f"source_{i + 1}_{spec.particle}.csv" if len(spectra_in) > 1 else "source.csv"
            spec.write_csv(work.path / name)
            args += ["--spectrum-csv", name, "--particle", spec.particle]
        args += [
            "--material", material,
            "--data-dir", str(engine.require_data_dir()),
            "--histories-per-bin", str(int(histories_per_bin)),
            "--seed", str(int(seed)),
            "--out", "curve.csv",
        ]
        args += ["--depths-mm" if depths_mm is not None else "--depths-g-cm2", ",".join(f"{d:g}" for d in depths)]
        if fluence:
            args += ["--rate", "false"]
        if transport_geometry:
            args += ["--transport-geometry", transport_geometry]
        if detector_material:
            args += ["--detector-material", detector_material]
        if spectra:
            args.append("--spectra")
        if damage_material:
            args += ["--damage-material", damage_material,
                     "--damage-thickness-um", f"{float(damage_thickness_um):g}"]
        args += [str(a) for a in extra_args] + engine.common_args()
        done = engine.run(args, cwd=work.path, echo=echo)
        work.record(done)
        result = _read_curve((work.path / "curve.csv").read_text())
    except BaseException:
        work.abandon()
        raise
    return work.finish(result, done)


def _read_curve(text: str) -> TableResult:
    """Split a curve file into its main table and ``# NAME`` sections."""
    main: list[str] = []
    sections: dict[str, list[str]] = {}
    comments: list[str] = []
    current = main
    for line in text.splitlines():
        if not line.strip():
            continue
        if line.startswith("#"):
            words = line[1:].split()
            if len(words) >= 2 and words[0].isupper() and "," in line:
                # `# SPECTRA depth_g_cm2,particle,...`: a section header row.
                current = sections.setdefault(words[0].lower(), [])
                current.append(line[1:].split(None, 1)[1])
            else:
                comments.append(line)
            continue
        current.append(line)
    result = TableResult(_columns(main), comments=comments)
    result.text = text
    for name, body in sections.items():
        result.sections[name] = TableResult(_columns(body))
    return result


# ---------------------------------------------------------------------------
# Anything else
# ---------------------------------------------------------------------------


def run_deck(
    deck: "str | os.PathLike",
    output: "str | os.PathLike",
    *,
    extra_args: Sequence[str] = (),
    engine: Engine | None = None,
    echo: bool = False,
) -> CompletedRun:
    """Run an existing input deck or TOML config: ``srtc -i deck -o output``."""
    engine = engine or default_engine()
    args = ["-i", str(deck), "-o", str(output), *[str(a) for a in extra_args], *engine.common_args()]
    return engine.run(args, echo=echo)


def cli(*args, engine: Engine | None = None, cwd=None, echo: bool = False) -> CompletedRun:
    """Run any engine command: ``srtc.cli("data", "status", "--data-dir", d)``."""
    return (engine or default_engine()).run(list(args), cwd=cwd, echo=echo)
