"""Results of engine runs, as numpy arrays with the bookkeeping attached."""

from __future__ import annotations

import csv
import io
import json
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np

from ._check import closest, read_text
from .errors import SrtcError, UnknownName
from .response import Response

SPECIES = ("proton", "electron", "neutron", "photon")


@dataclass(frozen=True)
class Groups:
    """The engine's energy groups. Every per-group array is indexed like these."""

    energy_mev: np.ndarray
    lower_mev: np.ndarray
    upper_mev: np.ndarray
    blocks: dict  # species -> (start, end), half open

    @property
    def n(self) -> int:
        return self.energy_mev.size

    @property
    def width_mev(self) -> np.ndarray:
        return self.upper_mev - self.lower_mev

    def block(self, species: str) -> slice:
        if species not in self.blocks:
            raise SrtcError(f"no {species!r} groups; have {sorted(self.blocks)}", code="SRTC-RES-001")
        a, b = self.blocks[species]
        return slice(a, b)


def _rows_to_csv(rows: list[dict]) -> str:
    if not rows:
        return ""
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0].keys()), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue()


class _Tabular:
    """Shared export helpers for results that can be listed as rows."""

    def rows(self) -> list[dict]:
        raise NotImplementedError

    def to_csv(self, path: "str | os.PathLike | None" = None) -> str:
        """The rows as CSV text; also written to ``path`` if given."""
        text = _rows_to_csv(self.rows())
        if path is not None:
            Path(path).write_text(text)
        return text

    def to_dataframe(self):
        """The rows as a pandas DataFrame (needs pandas)."""
        try:
            import pandas as pd
        except ImportError as err:  # pragma: no cover - depends on the environment
            raise SrtcError("to_dataframe() needs pandas", code="SRTC-RES-006", hint="pip install pandas") from err
        return pd.DataFrame(self.rows())


class AdjointResult(_Tabular):
    """Dose at point detectors from an adjoint run (:func:`srtc.adjoint`).

    The primary data is ``score[detector, source, group]``: the dose
    contribution, in MeV/g per source time unit, of each energy group of the
    particles *arriving at the detector*. Everything else is derived from it.

    Results support ``*`` and ``+``: multiply by a number to change units or
    scale to a mission, add two results of the same run layout to combine
    environments.
    """

    def __init__(
        self,
        score: np.ndarray,
        groups: Groups,
        born_response: np.ndarray,
        detector_names: Sequence[str],
        detector_positions: np.ndarray,
        source_labels: Sequence[str],
        source_particles: Sequence[str],
        *,
        score_var: np.ndarray | None = None,
        rad_per_mev_per_g: float = 1.602176634e-8,
        response_material: str = "silicon",
        detector_areal_g_cm2: float | None = None,
        neutrons: bool = True,
        warnings: Sequence[str] = (),
        meta: dict | None = None,
    ):
        self.score = np.asarray(score, dtype=float)
        if self.score.ndim != 3:
            raise SrtcError("score must be [detector, source, group]", code="SRTC-RES-005")
        self.score_var = None if score_var is None else np.asarray(score_var, dtype=float)
        self.groups = groups
        self.born_response = np.asarray(born_response, dtype=float)
        self.detector_names = list(detector_names)
        self.detector_positions = np.asarray(detector_positions, dtype=float).reshape(-1, 3)
        self.source_labels = list(source_labels)
        self.source_particles = list(source_particles)
        self.rad_per_mev_per_g = rad_per_mev_per_g
        self.response_material = response_material
        self.detector_areal_g_cm2 = detector_areal_g_cm2
        self.meta = dict(meta or {})
        #: Whether the run transported neutrons (``srtc.adjoint(neutrons=True)``).
        #: If not, no neutron dose or spectrum is reported, and the total leaves
        #: out what neutrons carry.
        self.neutrons = bool(neutrons)
        #: The engine's caveats about this run, e.g. that neutrons were left out
        #: behind thick shielding. :func:`srtc.adjoint` also raises them as
        #: Python warnings.
        self.warnings = list(warnings)
        #: The engine's own log for the run.
        self.log = ""
        #: Directory holding the run's input and output files, if it was kept.
        self.workdir: Path | None = None

    # -- loading -----------------------------------------------------------

    @classmethod
    def from_json(cls, path: "str | os.PathLike") -> "AdjointResult":
        """Read the JSON written by ``srtc detector-report --json``."""
        from .engine import DETECTOR_REPORT_SCHEMA

        data = json.loads(read_text(path, "result file"))
        if data.get("schema") != DETECTOR_REPORT_SCHEMA:
            raise SrtcError(
                f"{path}: schema {data.get('schema')!r}, expected {DETECTOR_REPORT_SCHEMA!r}",
                code="SRTC-RES-005",
            )
        g = data["groups"]
        groups = Groups(
            np.array(g["energy_mev"]),
            np.array(g["lower_mev"]),
            np.array(g["upper_mev"]),
            {k: (int(v[0]), int(v[1])) for k, v in g["blocks"].items()},
        )
        n_det, n_src = len(data["detectors"]), len(data["sources"])
        score = np.zeros((n_det, n_src, groups.n))
        var = None
        for entry in data["scores"]:
            score[entry["detector"], entry["source"], :] = entry["score_mev_per_g"]
            if entry.get("score_var") is not None:
                if var is None:
                    var = np.zeros_like(score)
                var[entry["detector"], entry["source"], :] = entry["score_var"]
        return cls(
            score,
            groups,
            np.array(data["response"]["mev_cm2_per_g"]),
            [d["name"] for d in data["detectors"]],
            np.array([d["position_cm"] for d in data["detectors"]]),
            [s["label"] for s in data["sources"]],
            [s["particle"] for s in data["sources"]],
            score_var=var,
            rad_per_mev_per_g=float(data["rad_per_mev_per_g"]),
            response_material=data["response"]["material"],
            detector_areal_g_cm2=data["response"].get("areal_g_cm2"),
            # Reports written before the setting existed always had neutrons.
            neutrons=data.get("adjoint_neutrons", True),
            warnings=data.get("warnings", ()),
            meta={
                k: data.get(k)
                for k in ("srtc_version", "srtc_commit", "seed", "n_histories", "config")
            },
        )

    # -- shape -------------------------------------------------------------

    @property
    def n_detectors(self) -> int:
        return self.score.shape[0]

    @property
    def n_sources(self) -> int:
        return self.score.shape[1]

    def __repr__(self) -> str:
        return (
            f"AdjointResult({self.n_detectors} detectors x {self.n_sources} sources, "
            f"{self.response_material} dose)"
        )

    def detector_index(self, detector) -> int:
        """Index of a detector given its name, its index, or a detector object."""
        if isinstance(detector, (int, np.integer)):
            return int(detector)
        name = getattr(detector, "name", detector)
        try:
            return self.detector_names.index(name)
        except ValueError:
            raise SrtcError(f"no detector named {name!r}{closest(name, self.detector_names)}", code="SRTC-RES-001") from None

    def _species_block(self, species: str):
        if species == "neutron" and not self.neutrons:
            raise SrtcError(
                "this run did not transport neutrons; run srtc.adjoint(..., neutrons=True)",
                code="SRTC-RES-004",
            )
        return self.groups.block(species)

    def _source_mask(self, source) -> np.ndarray:
        if source is None:
            return np.ones(self.n_sources, dtype=bool)
        wanted = [source] if isinstance(source, (str, int)) else list(source)
        mask = np.zeros(self.n_sources, dtype=bool)
        for w in wanted:
            if isinstance(w, int):
                mask[w] = True
                continue
            hit = [i for i, (lab, par) in enumerate(zip(self.source_labels, self.source_particles)) if w in (lab, par)]
            if not hit:
                raise SrtcError(f"no source labelled or of particle {w!r}; have {self.source_labels}", code="SRTC-RES-001")
            mask[hit] = True
        return mask

    # -- dose --------------------------------------------------------------

    def dose(self, unit: str = "rad", source=None, species: str | None = None) -> np.ndarray:
        """Dose at each detector, summed over sources, per source time unit.

        ``unit``: ``"rad"``, ``"krad"``, ``"Gy"`` or ``"MeV/g"``.
        ``source``: restrict to one source label/particle (or a list of them).
        ``species``: restrict to the particles *arriving at the detector* —
        e.g. ``species="photon"`` is the bremsstrahlung part of an electron run.
        """
        s = self.score[:, self._source_mask(source), :]
        if species is not None:
            s = s[:, :, self._species_block(species)]
        return s.sum(axis=(1, 2)) * self._unit_factor(unit)

    def dose_se(self, unit: str = "rad", source=None) -> np.ndarray | None:
        """Statistical standard error of :meth:`dose`: from the engine's
        per-history variance, or, after :meth:`combine`, from the spread
        between repeated runs. ``None`` only for a result built without
        variances."""
        if self.score_var is None:
            return None
        v = self.score_var[:, self._source_mask(source), :].sum(axis=(1, 2))
        return np.sqrt(v) * self._unit_factor(unit)

    def dose_by_source(self, unit: str = "rad") -> dict:
        """``{source label: dose per detector}``."""
        f = self._unit_factor(unit)
        return {lab: self.score[:, i, :].sum(axis=1) * f for i, lab in enumerate(self.source_labels)}

    def dose_by_species(self, unit: str = "rad", source=None) -> dict:
        """``{arriving species: dose per detector}``. No ``"neutron"`` entry if
        the run did not transport neutrons."""
        return {
            sp: self.dose(unit, source, sp)
            for sp in SPECIES
            if sp in self.groups.blocks and (sp != "neutron" or self.neutrons)
        }

    def _unit_factor(self, unit: str) -> float:
        table = {
            "mev/g": 1.0,
            "rad": self.rad_per_mev_per_g,
            "krad": self.rad_per_mev_per_g * 1e-3,
            "gy": self.rad_per_mev_per_g * 1e-2,
        }
        try:
            return table[unit.lower()]
        except KeyError:
            raise SrtcError(f"unknown dose unit {unit!r}; use rad, krad, Gy or MeV/g", code="SRTC-RES-002") from None

    # -- spectra -----------------------------------------------------------

    def fluence(self, species: str, source=None) -> np.ndarray:
        """Fluence of ``species`` arriving at each detector, per energy group:
        ``[detector, group]`` in 1/cm² per source time unit (integrated over
        each group, not divided by its width).

        Recovered from the dose score by dividing out the response the run was
        scored with.
        """
        block = self._species_block(species)
        s = self.score[:, self._source_mask(source), block].sum(axis=1)
        r = self.born_response[block]
        return np.divide(s, r, out=np.zeros_like(s), where=r > 0)

    def flux(self, species: str, source=None) -> tuple[np.ndarray, np.ndarray]:
        """Differential spectrum at each detector: ``(energy_mev, flux)`` with
        ``flux[detector, group]`` in 1/cm²/MeV per source time unit — the
        quantity to plot against another code's transmitted spectrum."""
        block = self._species_block(species)
        width = self.groups.width_mev[block]
        f = self.fluence(species, source)
        return self.groups.energy_mev[block], np.divide(f, width, out=np.zeros_like(f), where=width > 0)

    # -- custom responses --------------------------------------------------

    def fold(self, response: Response, source=None, by_species: bool = False):
        """Fold a custom :class:`srtc.Response` over the fluence at each detector.

        Returns one value per detector, in the response's unit times 1/cm² per
        source time unit — or, with ``by_species=True``, a dict of those per
        arriving species.

        The fluence comes from the finished run, so this costs nothing. The run
        sampled its histories for the dose response; a response that weights
        very different energies will have a larger statistical error than the
        dose does.
        """
        out = {}
        for species in response.particles:
            if species not in self.groups.blocks:
                continue
            block = self._species_block(species)
            r = response.group_average(self.groups.lower_mev[block], self.groups.upper_mev[block], species)
            out[species] = self.fluence(species, source) @ r
        if by_species:
            return out
        return sum(out.values(), np.zeros(self.n_detectors))

    def fold_se(self, response: Response, source=None) -> np.ndarray | None:
        """Standard error of :meth:`fold`, when per-group variances are known."""
        if self.score_var is None:
            return None
        total = np.zeros(self.n_detectors)
        for species in response.particles:
            if species not in self.groups.blocks:
                continue
            block = self._species_block(species)
            r = response.group_average(self.groups.lower_mev[block], self.groups.upper_mev[block], species)
            born = self.born_response[block]
            ratio = np.divide(r, born, out=np.zeros_like(r), where=born > 0)
            v = self.score_var[:, self._source_mask(source), block].sum(axis=1)
            total += v @ (ratio * ratio)
        return np.sqrt(total)

    # -- transforms --------------------------------------------------------

    def _like(self, score, score_var) -> "AdjointResult":
        out = AdjointResult(
            score,
            self.groups,
            self.born_response,
            self.detector_names,
            self.detector_positions,
            self.source_labels,
            self.source_particles,
            score_var=score_var,
            rad_per_mev_per_g=self.rad_per_mev_per_g,
            response_material=self.response_material,
            detector_areal_g_cm2=self.detector_areal_g_cm2,
            neutrons=self.neutrons,
            warnings=self.warnings,
            meta=self.meta,
        )
        out.log, out.workdir = self.log, self.workdir
        return out

    def scaled(self, factor: float) -> "AdjointResult":
        """Everything times ``factor``: per-day to per-mission, a design margin."""
        var = None if self.score_var is None else self.score_var * factor * factor
        return self._like(self.score * factor, var)

    def __mul__(self, factor) -> "AdjointResult":
        return self.scaled(float(factor))

    __rmul__ = __mul__

    def __truediv__(self, factor) -> "AdjointResult":
        return self.scaled(1.0 / float(factor))

    def _check_same_layout(self, other: "AdjointResult") -> None:
        if (
            self.detector_names != other.detector_names
            or self.source_labels != other.source_labels
            or self.groups.n != other.groups.n
        ):
            raise SrtcError("results differ in detectors, sources or energy groups", code="SRTC-RES-003")
        if self.neutrons != other.neutrons:
            raise SrtcError("one result includes neutrons and the other does not", code="SRTC-RES-003")

    def __add__(self, other: "AdjointResult") -> "AdjointResult":
        if not isinstance(other, AdjointResult):
            return NotImplemented
        self._check_same_layout(other)
        var = None
        if self.score_var is not None and other.score_var is not None:
            var = self.score_var + other.score_var
        return self._like(self.score + other.score, var)

    def select(self, detectors: Iterable) -> "AdjointResult":
        """A result holding only the given detectors (names, indices or objects)."""
        idx = [self.detector_index(d) for d in detectors]
        out = self._like(self.score[idx], None if self.score_var is None else self.score_var[idx])
        out.detector_names = [self.detector_names[i] for i in idx]
        out.detector_positions = self.detector_positions[idx]
        return out

    @staticmethod
    def combine(results: Sequence["AdjointResult"]) -> "AdjointResult":
        """Average repeated runs of one case (different seeds).

        The mean replaces the score, and the spread between the runs gives a
        standard error per group — an error bar that assumes nothing about the
        estimator. Needs two or more runs.
        """
        results = list(results)
        if len(results) < 2:
            raise SrtcError("combine() needs at least two runs", code="SRTC-RES-003")
        for r in results[1:]:
            results[0]._check_same_layout(r)
        stack = np.stack([r.score for r in results])
        mean = stack.mean(axis=0)
        var = stack.var(axis=0, ddof=1) / len(results)
        out = results[0]._like(mean, var)
        out.meta = {**results[0].meta, "combined_runs": len(results)}
        return out

    # -- export ------------------------------------------------------------

    def dose_map(self, unit: str = "rad", by_source: bool = False) -> "DoseMap":
        """The doses as a grid, for detectors laid out on one. Layers ``dose``
        and ``rsd`` (standard error / dose); ``by_source=True`` adds the same
        pair for each source."""
        from .dosemap import DoseMap

        def pair(prefix, dose, se):
            out = {f"{prefix}dose": dose}
            if se is not None:
                out[f"{prefix}rsd"] = np.divide(se, dose, out=np.full_like(dose, np.nan), where=dose > 0)
            return out

        layers = pair("", self.dose(unit), self.dose_se(unit))
        if by_source:
            for lab in self.source_labels:
                layers |= pair(f"{lab} ", self.dose(unit, lab), self.dose_se(unit, lab))
        units = {k: "fraction" if k.endswith("rsd") else unit for k in layers}
        return DoseMap.from_points(self.detector_positions, layers, units)

    def rows(self, unit: str = "rad") -> list[dict]:
        """One row per detector: name, position, total dose, dose per source
        and per arriving species."""
        total = self.dose(unit)
        se = self.dose_se(unit)
        by_source = self.dose_by_source(unit)
        by_species = self.dose_by_species(unit)
        rows = []
        for i, name in enumerate(self.detector_names):
            x, y, z = self.detector_positions[i]
            row = {"detector": name, "x_cm": x, "y_cm": y, "z_cm": z, f"dose_{unit}": total[i]}
            if se is not None:
                row[f"dose_se_{unit}"] = se[i]
            for lab, v in by_source.items():
                row[f"{lab}_{unit}"] = v[i]
            for sp, v in by_species.items():
                row[f"arriving_{sp}_{unit}"] = v[i]
            rows.append(row)
        return rows

    def to_csv(self, path=None, unit: str = "rad") -> str:  # type: ignore[override]
        text = _rows_to_csv(self.rows(unit))
        if path is not None:
            Path(path).write_text(text)
        return text


@dataclass
class ForwardDetector:
    """One volume detector of a forward run."""

    id: int
    name: str
    dose: float
    dose_se: float
    flux: np.ndarray
    flux_se: np.ndarray
    flux_total: float
    flux_total_se: float
    volume_cm3: float | None
    mass_g: float | None
    units: dict

    @property
    def dose_rad(self) -> float:
        """The dose in rad (per whatever ``units["dose"]`` is per)."""
        return self.dose * 1.602176634e-8


class ForwardResult(_Tabular):
    """Volume-detector tallies of a 3D forward run (:func:`srtc.forward`).

    ``flux`` is the track-length flux in each energy group, in the unit given
    by ``detector.units``: per source particle for a beam or point source; per
    time unit of the spectrum for an :class:`srtc.Environment` (per day for a
    per-day spectrum), like an adjoint run.
    """

    def __init__(self, detectors: list[ForwardDetector], groups: Groups, meta: dict | None = None):
        self.detectors = detectors
        self.groups = groups
        self.meta = dict(meta or {})
        self.log = ""
        self.workdir: Path | None = None
        #: ``{mesh name: path}`` of VTK mesh tallies written by the run.
        self.mesh_files: dict[str, Path] = {}
        #: For an environment source, the area [cm²] the engine's per-particle
        #: tallies are multiplied by to make them per unit environment fluence.
        self.environment_area_cm2: float | None = None

    @classmethod
    def from_json(cls, path: "str | os.PathLike") -> "ForwardResult":
        """Read a ``tally.json`` written by ``srtc mc3d``."""
        data = json.loads(read_text(path, "result file"))
        g = data["groups"]
        energy = np.array(g["energy_mev"])
        width = np.array(g["width_mev"])
        blocks, start = {}, 0
        for species, key in (("electron", "n_electron"), ("photon", "n_photon"),
                             ("proton", "n_hadron"), ("neutron", "n_neutron")):
            n = int(g.get(key, 0))
            blocks[species] = (start, start + n)
            start += n
        # The tally gives centres and widths; bounds assume log-centred groups.
        half = 0.5 * width / np.where(energy > 0, energy, 1.0)
        ratio = half + np.sqrt(1.0 + half * half)
        groups = Groups(energy, energy / ratio, energy * ratio, blocks)
        dets = []
        for d in data.get("detectors", []):
            # A forward run scores volumes; point detectors in the same deck
            # come back as empty entries.
            if d.get("detector_type", "volumetric") != "volumetric":
                continue
            n = len(d.get("flux", []))
            dets.append(
                ForwardDetector(
                    id=int(d["detector_id"]),
                    name=d["detector_name"],
                    dose=_number(d.get("dose")),
                    dose_se=_number(d.get("dose_unc")),
                    flux=np.array(d.get("flux", []), dtype=float),
                    flux_se=np.array(d.get("flux_unc", [0.0] * n), dtype=float),
                    flux_total=_number(d.get("flux_total")),
                    flux_total_se=_number(d.get("flux_total_unc")),
                    volume_cm3=d.get("region_volume_cm3"),
                    mass_g=d.get("region_mass_g"),
                    units=dict(d.get("units", {})),
                )
            )
        out = cls(dets, groups)
        if data.get("environment_area_cm2") is not None:
            out.environment_area_cm2 = float(data["environment_area_cm2"])
        return out

    def per_unit_fluence(self) -> "ForwardResult":
        """An environment run's tallies in absolute units.

        The engine tallies per source particle. For an environment source it
        also records the area that converts those to per unit environment
        fluence; this applies it, so dose is MeV/g and flux 1/cm² per time unit
        of the spectrum. :func:`srtc.forward` calls this for you.
        """
        if self.environment_area_cm2 is None:
            raise SrtcError("not an environment run: the tallies are per source particle", code="SRTC-RES-004")
        a = self.environment_area_cm2
        dets = [
            ForwardDetector(
                d.id, d.name, d.dose * a, d.dose_se * a, d.flux * a, d.flux_se * a,
                d.flux_total * a, d.flux_total_se * a, d.volume_cm3, d.mass_g,
                {"dose": "MeV/g per time unit", "flux": "1/cm^2 per time unit"},
            )
            for d in self.detectors
        ]
        out = ForwardResult(dets, self.groups, self.meta)
        out.log, out.workdir, out.mesh_files = self.log, self.workdir, self.mesh_files
        return out

    def __repr__(self) -> str:
        return f"ForwardResult({len(self.detectors)} detectors)"

    def detector(self, name) -> ForwardDetector:
        name = getattr(name, "name", name)
        for d in self.detectors:
            if d.name == name or d.id == name:
                return d
        raise SrtcError(f"no detector {name!r}; have {[d.name for d in self.detectors]}", code="SRTC-RES-001")

    def flux(self, detector, species: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """``(energy_mev, flux, flux_se)`` of one species in one detector, per
        energy group (integrated over the group)."""
        d = self.detector(detector)
        block = self.groups.block(species)
        return self.groups.energy_mev[block], d.flux[block], d.flux_se[block]

    def species_flux(self, detector) -> dict:
        """Total flux of each species in a detector: ``{species: (value, se)}``."""
        d = self.detector(detector)
        out = {}
        for species in SPECIES:
            block = self.groups.block(species)
            out[species] = (float(d.flux[block].sum()), float(np.sqrt((d.flux_se[block] ** 2).sum())))
        return out

    def fold(self, response: Response, detector=None):
        """Fold a custom response over the flux in a detector (all detectors
        if none is named). Returns ``(value, se)`` or a dict of them by name."""
        def one(d: ForwardDetector):
            value, var = 0.0, 0.0
            for species in response.particles:
                block = self.groups.block(species)
                r = response.group_average(self.groups.lower_mev[block], self.groups.upper_mev[block], species)
                value += float(d.flux[block] @ r)
                var += float((d.flux_se[block] ** 2) @ (r * r))
            return value, float(np.sqrt(var))

        if detector is not None:
            return one(self.detector(detector))
        return {d.name: one(d) for d in self.detectors}

    def rows(self) -> list[dict]:
        rows = []
        for d in self.detectors:
            row = {
                "detector": d.name,
                "dose": d.dose,
                "dose_se": d.dose_se,
                "dose_unit": d.units.get("dose", ""),
                "flux_total": d.flux_total,
                "flux_total_se": d.flux_total_se,
                "flux_unit": d.units.get("flux", ""),
            }
            for species, (v, se) in self.species_flux(d).items():
                row[f"{species}_flux"] = v
                row[f"{species}_flux_se"] = se
            rows.append(row)
        return rows


class TableResult(_Tabular):
    """A CSV the engine wrote, as columns. Used by :func:`srtc.raytrace` and
    :func:`srtc.dose_depth_curve`.

    ``result["column"]`` is a numpy array (floats where the column is numeric).
    ``sections`` holds any further named tables from the same run.
    """

    def __init__(self, columns: dict, sections: dict | None = None, comments: list[str] | None = None):
        self.columns = columns
        self.sections = sections or {}
        self.comments = comments or []
        #: The file the engine wrote, for results that are one (a dose-depth curve).
        self.text = ""
        self.log = ""
        self.workdir: Path | None = None

    @classmethod
    def from_csv_text(cls, text: str) -> "TableResult":
        comments = [ln for ln in text.splitlines() if ln.startswith("#")]
        body = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
        return cls(_columns(body), comments=comments)

    def __getitem__(self, key: str) -> np.ndarray:
        try:
            return self.columns[key]
        except KeyError:
            raise UnknownName(f"no column {key!r}; columns are {list(self.columns)}", code="SRTC-RES-001", value=key) from None

    def __contains__(self, key) -> bool:
        return key in self.columns

    def keys(self):
        return self.columns.keys()

    def __len__(self) -> int:
        return len(next(iter(self.columns.values()))) if self.columns else 0

    def __repr__(self) -> str:
        return f"TableResult({len(self)} rows; columns={list(self.columns)})"

    def rows(self) -> list[dict]:
        keys = list(self.columns)
        return [{k: self.columns[k][i] for k in keys} for i in range(len(self))]


class RaytraceResult(TableResult):
    """Ray-trace doses at every detector (:func:`srtc.raytrace_detectors`): one
    row per detector of the columns :func:`srtc.raytrace` returns.

    The columns carry the engine's names, which say "per day"; the doses are per
    the time unit of the spectra, like every other result.
    """

    def __init__(self, columns: dict, detector_names: Sequence[str], detector_positions):
        super().__init__(columns)
        self.detector_names = list(detector_names)
        self.detector_positions = np.asarray(detector_positions, dtype=float).reshape(-1, 3)

    @property
    def has_curve(self) -> bool:
        """Whether the run was given a dose-depth curve."""
        return self.columns["curve_dose_rad_day"].dtype != object

    def dose(self, unit: str = "rad", method: str = "transport") -> np.ndarray:
        """Dose per detector. ``method="transport"`` is the engine's own, through
        each ray's materials; ``"curve"`` is the dose-depth curve looked up on
        the same rays."""
        factors = {"rad": 1.0, "krad": 1e-3, "gy": 1e-2}
        if unit.lower() not in factors:
            raise SrtcError(f"unknown dose unit {unit!r}; use rad, krad or Gy", code="SRTC-RES-002")
        if method == "curve":
            if not self.has_curve:
                raise SrtcError("this run had no dose-depth curve; pass curve= to raytrace_detectors()", code="SRTC-RES-004")
            column = "curve_dose_rad_day"
        elif method == "transport":
            column = "dose_rad_day"
        else:
            raise SrtcError(f"unknown method {method!r}; use 'transport' or 'curve'", code="SRTC-RES-002")
        return self.columns[column] * factors[unit.lower()]

    def dose_map(self, unit: str = "rad") -> "DoseMap":
        """The doses as a grid, for detectors laid out on one: layer
        ``curve dose`` first if the run had a curve, then ``transport dose``."""
        from .dosemap import DoseMap

        methods = (["curve"] if self.has_curve else []) + ["transport"]
        layers = {f"{m} dose": self.dose(unit, m) for m in methods}
        return DoseMap.from_points(self.detector_positions, layers, {k: unit for k in layers})

    def rows(self) -> list[dict]:
        out = []
        for name, (x, y, z), row in zip(self.detector_names, self.detector_positions, super().rows()):
            out.append({"detector": name, "x_cm": x, "y_cm": y, "z_cm": z, **row})
        return out


def _number(value) -> float:
    """A tally number; the engine writes ``null`` where it has no estimate."""
    return float("nan") if value is None else float(value)


def _columns(lines: list[str]) -> dict:
    if not lines:
        return {}
    reader = list(csv.reader(lines))
    header, data = reader[0], [r for r in reader[1:] if len(r) == len(reader[0])]
    out = {}
    for j, name in enumerate(header):
        raw = [r[j] for r in data]
        try:
            out[name.strip()] = np.array([float(v) for v in raw])
        except ValueError:
            out[name.strip()] = np.array(raw, dtype=object)
    return out
