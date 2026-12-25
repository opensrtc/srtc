"""Run the engine: one function per kind of calculation.

Each function writes its input files into a working directory, runs one
``srtc`` command there, and reads the outputs back. The directory is a
temporary one, removed afterwards, unless ``workdir=`` names a place to keep
it — in which case every file a person would need to repeat the run by hand
is in it, with the command line in ``command.txt``.
"""

from __future__ import annotations

import os
import shlex
import shutil
import tempfile
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Mapping, Sequence

import numpy as np

from . import _toml
from .engine import DETECTOR_REPORT_SCHEMA, CompletedRun, Engine, default_engine
from .errors import GeometryError, SrtcError, SrtcWarning
from .cad import Assembly
from .geometry import DeckGeometry, Geometry
from .results import AdjointResult, ForwardResult, TableResult, _columns
from .spectrum import Spectrum, particle_name


class _Workdir:
    """A run directory: kept if the caller named it, else temporary."""

    def __init__(self, workdir: "str | os.PathLike | None"):
        self.keep = workdir is not None
        if self.keep:
            self.path = Path(workdir).resolve()
            self.path.mkdir(parents=True, exist_ok=True)
        else:
            self.path = Path(tempfile.mkdtemp(prefix="srtc-"))

    def record(self, done: CompletedRun) -> None:
        (self.path / "command.txt").write_text(shlex.join(done.args) + "\n")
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
    raise SrtcError(f"expected a Spectrum or a path to a spectrum file, got {type(value).__name__}")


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
        raise SrtcError("at least one source spectrum is needed")
    out, seen = [], set()
    for label, spec in items:
        if spec.particle is None:
            raise SrtcError(
                "every source needs a particle: use {'proton': spectrum} or "
                "Spectrum(..., particle='proton')"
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
            "geometry must be a Geometry, an Assembly, a DeckGeometry or a path to a deck file"
        )
    deck = geometry.build(None if isinstance(geometry, DeckGeometry) else engine.materials)
    if deck.material_ids:
        engine.materials.require_in_library(deck.material_ids)
    path.write_text(deck.text)
    return geometry, deck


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
        1e-3 g/cm², i.e. a thin die).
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
    engine = engine or default_engine()
    engine.require_schema("detector_report", DETECTOR_REPORT_SCHEMA)
    named = _normalise_sources(sources)
    work = _Workdir(workdir)
    try:
        geometry, deck = _write_geometry(geometry, engine, work.path / "geometry.mcnp")
        n_points = len(getattr(geometry, "point_detectors", [])) + len(
            getattr(geometry, "existing_point_detectors", [])
        )
        if n_points == 0:
            raise GeometryError("the geometry has no point detectors; add some with add_detector()")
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
            warnings.warn(text, SrtcWarning, stacklevel=2)
    except BaseException:
        work.abandon()
        raise
    return work.finish(result, done)


# ---------------------------------------------------------------------------
# 3D forward: flux and dose in volumes
# ---------------------------------------------------------------------------


@dataclass
class Beam:
    """A mono-energetic pencil beam from ``position`` along ``direction``."""

    particle: str
    energy_mev: float
    position: Sequence[float]
    direction: Sequence[float]
    #: Optional Gaussian spreads: ``spatial_sigma_cm``, ``energy_sigma_mev``,
    #: ``angular_sigma_deg``.
    spread: dict = field(default_factory=dict)

    def _config(self) -> dict:
        cfg = {
            "kind": "pencil",
            "particle": particle_name(self.particle),
            "energy_mev": float(self.energy_mev),
            "position": [float(v) for v in self.position],
            "direction": [float(v) for v in self.direction],
        }
        if self.spread:
            cfg["spread"] = dict(self.spread)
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
            "energy_mev": float(self.energy_mev),
            "position": [float(v) for v in self.position],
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
            "origin": [float(v) for v in self.origin],
            "size": [float(v) for v in self.size],
            "bins": [int(v) for v in self.bins],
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
                finally:
                    geometry.world = None
            else:
                geometry, deck = _write_geometry(geometry, engine, work.path / "geometry.mcnp")
        else:
            geometry, deck = _write_geometry(geometry, engine, work.path / "geometry.mcnp")
        has_volume = bool(getattr(geometry, "volume_detectors", [])) or "VOLUME" in deck.text.upper()
        if not has_volume and not mesh_tallies:
            raise GeometryError(
                "a forward run scores in volumes: add_volume_detector(body) or pass mesh_tallies"
            )
        cfg = _base_config(engine, deck, "forward", "pure_forward", histories, seed)
        if isinstance(source, Environment):
            spec = _as_spectrum(source.spectrum, source.particle and particle_name(source.particle))
            if spec.particle is None:
                raise SrtcError("Environment needs a particle (on the spectrum or as particle=)")
            region = source.region_id if source.region_id is not None else deck.space_region_id
            if region is None:
                raise SrtcError("give Environment(region_id=...) when the geometry is a deck file")
            spec.write(work.path / "source.csv")
            cfg["forward_source"] = {
                "kind": "region",
                "particle": spec.particle,
                "region_id": int(region),
                "fluence_file": "source.csv",
            }
        elif isinstance(source, (Beam, PointSource)):
            cfg["forward_source"] = source._config()
        else:
            raise SrtcError("source must be a Beam, a PointSource or an Environment")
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


def raytrace(
    geometry,
    sources,
    detector: Sequence[float] = (0.0, 0.0, 0.0),
    *,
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
    """
    engine = engine or default_engine()
    named = _normalise_sources(sources)
    work = _Workdir(workdir)
    try:
        geometry, deck = _write_geometry(geometry, engine, work.path / "geometry.mcnp")
        x, y, z = (float(v) for v in detector)
        lines = ["# ray-trace deck written by the srtc Python package", ""]
        for i, (_label, spec) in enumerate(named):
            name = f"source_{i + 1}_{spec.particle}.csv"
            spec.write_csv(work.path / name)
            lines += [f"SPECTRUM PARTICLE={spec.particle.upper()} FILE={name}", ""]
        lines += [
            f"DETECTOR MATERIAL={detector_material} THICKNESS_CM={detector_thickness_cm} X={x} Y={y} Z={z}",
            # The deck reader insists on a SHIELD card; with GEOMETRY=MCNP the
            # shielding is the geometry below, not this card.
            "SHIELD MATERIAL=AL THICKNESS_G_CM2=1.0",
            "MCNP_GEOMETRY FILE=geometry.mcnp",
            f"PHYSICS DATA_DIR={engine.require_data_dir()}",
            f"RAYTRACE N_AZIMUTH={int(n_azimuth)} N_POLAR={int(n_polar)} GEOMETRY=MCNP",
            "TRANSPORT METHOD=RAYTRACE",
            "",
        ]
        (work.path / "raytrace.deck").write_text("\n".join(lines))
        args = ["raytrace", "-i", "raytrace.deck", "-o", "raytrace.csv"] + engine.common_args()
        done = engine.run(args, cwd=work.path, echo=echo)
        work.record(done)
        result = TableResult.from_csv_text((work.path / "raytrace.csv").read_text())
        for section in ("thickness", "spectra", "let"):
            extra = work.path / f"raytrace.{section}.csv"
            if extra.is_file():
                body = [ln for ln in extra.read_text().splitlines() if ln.strip() and not ln.startswith("#")]
                result.sections[section] = TableResult(_columns(body))
    except BaseException:
        work.abandon()
        raise
    return work.finish(result, done)


# ---------------------------------------------------------------------------
# 1D: dose against depth
# ---------------------------------------------------------------------------


def dose_depth_curve(
    spectrum: "Spectrum | str | os.PathLike",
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
    extra_args: Sequence[str] = (),
    engine: Engine | None = None,
    workdir: "str | os.PathLike | None" = None,
    echo: bool = False,
) -> TableResult:
    """Dose behind a range of shield thicknesses, by 1D forward Monte Carlo.

    Give ``depths_mm`` or ``depths_g_cm2``. The result's columns are the
    engine's curve table. With ``spectra=True`` the transmitted spectra are in
    ``result.sections["spectra"]``. ``damage_material`` (``"si"``, ``"gaas"``,
    ... or any material in the library) adds displacement-damage columns in
    MeV/g for a part of that material, ``damage_thickness_um`` thick:
    ``niel_proton``, ``niel_electron``, ``niel_neutron`` (only when the library
    has neutron data) and ``niel_total``. ``extra_args`` passes any further
    ``srtc dose-depth-curve`` options through unchanged.
    """
    engine = engine or default_engine()
    spec = _as_spectrum(spectrum, particle and particle_name(particle))
    if spec.particle is None:
        raise SrtcError("dose_depth_curve needs a particle (on the spectrum or as particle=)")
    if (depths_mm is None) == (depths_g_cm2 is None):
        raise SrtcError("give exactly one of depths_mm= or depths_g_cm2=")
    work = _Workdir(workdir)
    try:
        spec.write_csv(work.path / "source.csv")
        args = [
            "dose-depth-curve",
            "--spectrum-csv", "source.csv",
            "--particle", spec.particle,
            "--material", material,
            "--data-dir", str(engine.require_data_dir()),
            "--histories-per-bin", str(int(histories_per_bin)),
            "--seed", str(int(seed)),
            "--out", "curve.csv",
        ]
        if depths_mm is not None:
            args += ["--depths-mm", ",".join(f"{float(d):g}" for d in depths_mm)]
        else:
            args += ["--depths-g-cm2", ",".join(f"{float(d):g}" for d in depths_g_cm2)]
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
