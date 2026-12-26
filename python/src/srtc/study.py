"""One file that holds a whole piece of work: model, environment, runs, results."""

from __future__ import annotations

import gzip
import json
import os
import warnings
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from .cad import Assembly
from .engine import Engine, default_engine
from .errors import SrtcError, SrtcWarning
from .geometry import Box, Cylinder, DeckGeometry, Geometry, OrientedBox, PointDetector, Sphere
from .materials import CustomMaterial, Material, normalize_key
from .results import AdjointResult, Groups, RaytraceResult, TableResult
from .run import _curve_range_g_cm2, _normalise_sources, _read_curve
from .spectrum import Spectrum

SCHEMA = "srtc.study/1"
_SHAPES = {"sphere": Sphere, "box": Box, "cylinder": Cylinder, "oriented_box": OrientedBox}
_UNITS = ("seconds", "minutes", "hours", "days", "months", "years")


@dataclass
class Study:
    """A model with its environment, run settings and results, in one file.

    >>> study = srtc.Study("board", geo, [protons, electrons], duration=(5, "years"), spectra="total")
    >>> study.curve = srtc.dose_depth_curve(study.sources, ...)
    >>> study.adjoint = srtc.adjoint(study.geometry, study.sources, ...)
    >>> study.save("board.srtcstudy.json.gz")
    >>> again = srtc.Study.load("board.srtcstudy.json.gz")

    ``spectra`` says what the spectra are: ``"per_day"``, or ``"total"`` for a
    fluence over the whole ``duration``. It is recorded, and tells the viewer
    how to read them; results stay per the spectra's own time unit.

    ``custom_materials`` is filled in from the engine's library when the study
    is saved. ``settings`` is a free place for anything else worth keeping
    (histories, seeds). ``geometry`` may be a :class:`Geometry` or a
    :class:`DeckGeometry`; an imported CAD assembly stays in its own artifact
    and is not supported here.
    """

    name: str
    geometry: "Geometry | DeckGeometry"
    sources: "list[Spectrum]"
    duration: "tuple[float, str] | None" = None
    spectra: str = "per_day"
    description: str = ""
    settings: dict = field(default_factory=dict)
    custom_materials: "list[CustomMaterial]" = field(default_factory=list)
    curve: "TableResult | None" = None
    raytrace: "RaytraceResult | None" = None
    adjoint: "AdjointResult | None" = None

    def __post_init__(self):
        if isinstance(self.geometry, Assembly) or not isinstance(self.geometry, (Geometry, DeckGeometry)):
            raise SrtcError("a study holds a Geometry or a DeckGeometry")
        if self.spectra not in ("per_day", "total"):
            raise SrtcError("spectra must be 'per_day' or 'total'")
        if self.duration is not None:
            value, unit = self.duration
            if unit not in _UNITS or not float(value) > 0:
                raise SrtcError(f"duration is (number, unit) with a unit from {', '.join(_UNITS)}")
            self.duration = (float(value), unit)
        elif self.spectra == "total":
            raise SrtcError("spectra='total' needs the duration they are a total over")
        self.sources = [Spectrum(s.energy_mev, s.flux, s.particle, label)
                        for label, s in _normalise_sources(self.sources)]

    # -- saving --------------------------------------------------------------

    def _used_custom_materials(self, engine: Engine) -> "dict[int, CustomMaterial]":
        defined = engine.custom_materials()
        if isinstance(self.geometry, DeckGeometry):
            used = set(_deck_material_ids(self.geometry.text))
        else:
            used = {engine.materials.resolve(m).id for m in self.geometry.materials_used()}
        return {i: m for i, m in defined.items() if i in used}

    def save(self, path: "str | os.PathLike", engine: "Engine | None" = None) -> Path:
        """Write the study as JSON; a name ending in ``.gz`` is compressed.

        Besides everything needed to :meth:`load` it, the file holds the deck
        the engine runs, so the model can be read without this package.
        """
        engine = engine or default_engine()
        custom = self._used_custom_materials(engine)
        self.custom_materials = list(custom.values())
        data = {
            "schema": SCHEMA,
            "name": self.name,
            "description": self.description,
            "saved_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "engine": {"srtc_version": engine.version, "srtc_commit": engine.commit},
            "geometry": _geometry_to_dict(self.geometry, engine),
            "deck": self.geometry.to_deck(engine.materials),
            "materials": [
                {"id": i, "name": m.name, "density_g_cm3": m.density_g_cm3, "atoms": m.atom_fractions()}
                for i, m in custom.items()
            ],
            "environment": {
                "spectra": self.spectra,
                "duration": None if self.duration is None else {"value": self.duration[0], "unit": self.duration[1]},
                "sources": [
                    {"label": s.label, "particle": s.particle, "energy_mev": s.energy_mev.tolist(),
                     "flux": s.flux.tolist()}
                    for s in self.sources
                ],
            },
            "settings": self.settings,
            "results": {
                "curve": None if self.curve is None else self.curve.text,
                "raytrace": None if self.raytrace is None else _raytrace_to_dict(self.raytrace),
                "adjoint": None if self.adjoint is None else _adjoint_to_dict(self.adjoint),
            },
        }
        path = Path(path)
        raw = json.dumps(data, default=_plain).encode()
        path.write_bytes(gzip.compress(raw, mtime=0) if path.suffix == ".gz" else raw)
        return path

    @classmethod
    def load(cls, path: "str | os.PathLike") -> "Study":
        """Read a study back, results included. To run it again in a library
        that lacks its custom materials, call :meth:`install_materials` first."""
        raw = Path(path).read_bytes()
        if raw[:2] == b"\x1f\x8b":
            raw = gzip.decompress(raw)
        try:
            data = json.loads(raw)
        except ValueError as err:
            raise SrtcError(f"{path} is not a study file: {err}") from None
        if not isinstance(data, dict) or data.get("schema") != SCHEMA:
            found = data.get("schema") if isinstance(data, dict) else None
            raise SrtcError(f"{path}: schema {found!r}, expected {SCHEMA!r}")
        env, res = data["environment"], data["results"]
        duration = env["duration"]
        study = cls(
            name=data["name"],
            geometry=_geometry_from_dict(data["geometry"]),
            sources=[Spectrum(s["energy_mev"], s["flux"], s["particle"], s["label"]) for s in env["sources"]],
            duration=None if duration is None else (duration["value"], duration["unit"]),
            spectra=env["spectra"],
            description=data["description"],
            settings=data["settings"],
            custom_materials=[CustomMaterial(m["name"], m["density_g_cm3"], atoms=m["atoms"])
                              for m in data["materials"]],
            curve=None if res["curve"] is None else _read_curve(res["curve"]),
            raytrace=None if res["raytrace"] is None else _raytrace_from_dict(res["raytrace"]),
            adjoint=None if res["adjoint"] is None else _adjoint_from_dict(res["adjoint"]),
        )
        study._saved_ids = [m["id"] for m in data["materials"]]
        return study

    def install_materials(self, engine: "Engine | None" = None, *, echo: bool = False) -> "list[Material]":
        """Define and build this study's custom materials in the engine's
        library (:meth:`srtc.Engine.add_custom_material`)."""
        engine = engine or default_engine()
        out = [engine.add_custom_material(m, echo=echo) for m in self.custom_materials]
        if isinstance(self.geometry, DeckGeometry):
            # A deck names materials by number, and the numbers are per library.
            moved = [(m.name, old, m.id) for m, old in zip(out, getattr(self, "_saved_ids", [])) if m.id != old]
            if moved:
                raise SrtcError("this library numbers the deck's custom materials differently: " + ", ".join(
                    f"{name} was {old}, is {new}" for name, old, new in moved) + "; edit the deck's cells to match")
        return out

    # -- the viewer ----------------------------------------------------------

    def write_viewer_files(self, directory: "str | os.PathLike", engine: "Engine | None" = None) -> "tuple[Path, Path]":
        """Write ``<name>.srtcproj.json`` (geometry, detectors, spectra) and
        ``<name>.srtcmission.json`` (spectra, duration, dose-depth curve) for
        the web viewer: open the first with Project → Load and the second with
        File → Mission profiles → Import.

        The viewer keeps its own custom materials, numbered in its own order;
        it cannot take them from these files. Warns when the model uses one.
        """
        engine = engine or default_engine()
        custom = self._used_custom_materials(engine)
        if custom:
            warnings.warn(
                "the model uses custom materials the viewer does not know: "
                + ", ".join(f"{m.name} (id {i}, {m.density_g_cm3:g} g/cm3)" for i, m in custom.items())
                + ". Create them there first, and check the ids match",
                SrtcWarning,
                stacklevel=2,
            )
        geo = self.geometry
        detectors = [*getattr(geo, "existing_point_detectors", []), *geo.point_detectors]
        sources = {"proton": [], "electron": []}
        for s in self.sources:
            if s.particle not in sources:
                warnings.warn(f"the viewer has no {s.particle} spectrum; {s.label!r} is left out of its files",
                              SrtcWarning, stacklevel=2)
                continue
            sources[s.particle].append({"meta": {
                "quantity": "fluence" if self.spectra == "total" else "flux",
                "form": "differential",
                "timeUnit": "days",
                "timeMultiplier": 1,
                "energyUnit": "MeV",
                "rawPoints": [{"energy_mev": e, "value": f} for e, f in zip(s.energy_mev.tolist(), s.flux.tolist())],
                "sourceFileName": s.label,
            }})
        project = {
            "version": 2,
            "cellDensities": "signed",
            "base": {"deck_text": geo.to_deck(engine.materials), "omit_deck_point_detectors": True},
            "tree": {"kind": "group", "id": "root", "name": "model", "translate": [0, 0, 0], "children": []},
            "userDetectors": [
                {"x": d.position[0], "y": d.position[1], "z": d.position[2], "name": d.name} for d in detectors
            ],
            **{k: {"entries": {}, "keys": []} for k in ("detectorMaterials", "colorOverrides", "renderModes")},
            "sources": sources,
            "nielOn": False,
            "nielProton": [],
            "nielElectron": [],
        }
        stem = normalize_key(self.name) or "study"
        value, unit = self.duration or (1.0, "days")
        curve_name = f"{stem}_1d"
        dose_depth: dict = {
            "name": curve_name, "useProton": bool(sources["proton"]), "useElectron": bool(sources["electron"]),
            "withIons": False,
        }
        mission = {
            "kind": "srtc.mission",
            "version": 1,
            "name": self.name,
            "description": self.description,
            "exportedAt": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "duration": {"value": value, "unit": unit},
            "environment": {"sources": sources, "heavyIon": None},
            "damage": {"nielOn": False, "nielProton": [], "nielElectron": []},
            "analyses": {"doseDepth": dose_depth, "curves": [], "charging": {}},
        }
        if self.curve is not None:
            keys = list(self.curve.keys())
            depth = self.curve[keys[0]]
            covered = _curve_range_g_cm2(self.curve, engine)
            if covered is not None:
                to_g_cm2 = covered[1] / float(depth.max())
                dose_depth |= {
                    "depthUnit": "g/cm²", "depths": (depth * to_g_cm2).tolist(), "depthMin": covered[0],
                    "depthMax": covered[1], "numPoints": len(depth), "spacing": "log",
                }
            mission["results"] = {"doseDepth": {
                "name": curve_name,
                "x_label": keys[0],
                "series": [{"label": k, "points": list(zip(depth.tolist(), self.curve[k].tolist()))}
                           for k in keys[1:]],
            }}
        directory = Path(directory)
        directory.mkdir(parents=True, exist_ok=True)
        out = directory / f"{stem}.srtcproj.json", directory / f"{stem}.srtcmission.json"
        for path, data in zip(out, (project, mission)):
            path.write_text(json.dumps(data, default=_plain, ensure_ascii=False), encoding="utf-8")
        return out


def _plain(value):
    """numpy values as JSON."""
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, Path):
        return str(value)
    raise SrtcError(f"cannot save a {type(value).__name__} in a study")


def _deck_material_ids(text: str) -> "list[int]":
    """Second number of every line that reads like a cell card."""
    out = []
    for line in text.splitlines():
        words = line.split("$")[0].split()
        if len(words) > 3 and words[0].isdigit() and words[1].isdigit():
            out.append(int(words[1]))
    return out


# -- geometry ---------------------------------------------------------------


def _geometry_to_dict(geo, engine: Engine) -> dict:
    points = [{"id": d.id, "name": d.name, "position": list(d.position)} for d in geo.point_detectors]
    if isinstance(geo, DeckGeometry):
        return {"kind": "deck", "text": geo.text, "source": geo.source, "point_detectors": points}
    kinds = {v: k for k, v in _SHAPES.items()}
    bodies = [
        {"name": b.name, "material": None if b.material is None else engine.materials.resolve(b.material).slug,
         "shape": kinds[type(b.shape)],
         "parameters": {k: np.asarray(v).tolist() for k, v in vars(b.shape).items()}}
        for b in geo.bodies
    ]
    return {
        "kind": "bodies", "title": geo.title, "bodies": bodies, "point_detectors": points,
        "volume_detectors": [{"id": v.id, "name": v.name, "body": v.body.name} for v in geo.volume_detectors],
        "world": None if geo.world is None else [list(geo.world[0]), geo.world[1]],
    }


def _geometry_from_dict(data: dict):
    if data["kind"] == "deck":
        deck = DeckGeometry(data["text"], data["source"])
        for d in data["point_detectors"]:
            deck.add_detector(d["position"], d["name"])
        return deck
    geo = Geometry(data["title"])
    for b in data["bodies"]:
        if b["shape"] not in _SHAPES:
            raise SrtcError(f"unknown shape {b['shape']!r} in the study file")
        geo.add(_SHAPES[b["shape"]](**b["parameters"]), b["material"], b["name"])
    # Ids are the deck's own numbering, shared by both kinds of detector.
    for d in data["point_detectors"]:
        geo._detector_names.add(d["name"])
        geo.point_detectors.append(PointDetector(d["id"], d["name"], tuple(d["position"])))
    for v in data["volume_detectors"]:
        geo.add_volume_detector(geo.body(v["body"]), v["name"]).id = v["id"]
    ids = [d.id for d in [*geo.point_detectors, *geo.volume_detectors]]
    geo._next_fc = max(ids, default=0) + 1
    if data["world"] is not None:
        geo.world = (tuple(data["world"][0]), data["world"][1])
    return geo


# -- results ----------------------------------------------------------------


def _raytrace_to_dict(r: RaytraceResult) -> dict:
    return {"columns": {k: v.tolist() for k, v in r.columns.items()}, "detector_names": r.detector_names,
            "detector_positions": r.detector_positions.tolist()}


def _raytrace_from_dict(d: dict) -> RaytraceResult:
    columns = {}
    for k, v in d["columns"].items():
        text = any(isinstance(x, str) for x in v)
        columns[k] = np.array(v, dtype=object if text else float)
    return RaytraceResult(columns, d["detector_names"], d["detector_positions"])


_ADJOINT_FIELDS = ("detector_names", "source_labels", "source_particles", "rad_per_mev_per_g", "response_material",
                   "detector_areal_g_cm2", "neutrons", "warnings", "meta")


def _adjoint_to_dict(r: AdjointResult) -> dict:
    return {
        "score": r.score.tolist(),
        "score_var": None if r.score_var is None else r.score_var.tolist(),
        "groups": {"energy_mev": r.groups.energy_mev.tolist(), "lower_mev": r.groups.lower_mev.tolist(),
                   "upper_mev": r.groups.upper_mev.tolist(), "blocks": {k: list(v) for k, v in r.groups.blocks.items()}},
        "born_response": r.born_response.tolist(),
        "detector_positions": r.detector_positions.tolist(),
        **{k: getattr(r, k) for k in _ADJOINT_FIELDS},
    }


def _adjoint_from_dict(d: dict) -> AdjointResult:
    g = d["groups"]
    groups = Groups(np.array(g["energy_mev"]), np.array(g["lower_mev"]), np.array(g["upper_mev"]),
                    {k: tuple(v) for k, v in g["blocks"].items()})
    keys = [k for k in _ADJOINT_FIELDS if k not in ("detector_names", "source_labels", "source_particles")]
    return AdjointResult(np.array(d["score"]), groups, np.array(d["born_response"]), d["detector_names"],
                         np.array(d["detector_positions"]), d["source_labels"], d["source_particles"],
                         score_var=None if d["score_var"] is None else np.array(d["score_var"]),
                         **{k: d[k] for k in keys})
