"""Build 3D geometry in Python and write the deck the engine reads.

The model is deliberately simple: a :class:`Geometry` is an ordered list of
solid shapes, each filled with one material (or void). **A shape added later
takes the space it overlaps from shapes added earlier**, like painting. A
hollow shell is therefore a solid sphere followed by a smaller void sphere; a
part inside a box is the box followed by the part.

The space around everything, and the kill region outside it, are added
automatically when the deck is written.
"""

from __future__ import annotations

import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np

from ._check import closest, number, read_text
from .errors import GeometryError
from .materials import Materials

Vec = Sequence[float]


def _vec(v: Vec, what: str) -> np.ndarray:
    try:
        a = np.asarray(v, dtype=float).ravel()
    except (TypeError, ValueError):
        a = np.empty(0)
    if a.shape != (3,) or not np.all(np.isfinite(a)):
        raise GeometryError(f"{what} must be three finite numbers, got {v!r}", code="SRTC-GEO-001", argument=what, value=v)
    return a


def _fmt(x: float) -> str:
    return repr(float(x)) if x != 0 else "0.0"


def _points(points) -> np.ndarray:
    try:
        p = np.asarray(points, dtype=float)
    except (TypeError, ValueError):
        p = np.empty(0)
    if p.ndim == 1 and p.size == 3:
        p = p.reshape(1, -1)
    if p.ndim != 2 or p.shape[1] != 3:
        raise GeometryError("points must be an (N, 3) array of x, y, z in cm", code="SRTC-GEO-001")
    return p


# ---------------------------------------------------------------------------
# Shapes
# ---------------------------------------------------------------------------


class Shape:
    """A closed solid. All lengths are centimetres."""

    def card(self) -> str:
        """The surface card body (without the id) that defines this solid."""
        raise NotImplementedError

    def bounds(self) -> tuple[np.ndarray, np.ndarray]:
        """Axis-aligned bounding box ``(lower, upper)``."""
        raise NotImplementedError

    def signed_distance_bound(self, points) -> np.ndarray:
        """Negative inside, positive outside; magnitude is a lower bound on the
        distance to the surface (exact for spheres and axis-aligned boxes)."""
        raise NotImplementedError

    def contains(self, points, margin: float = 0.0) -> np.ndarray:
        """Which points are inside, at least ``margin`` cm from the surface."""
        return self.signed_distance_bound(_points(points)) < -abs(margin)

    @property
    def centroid(self) -> np.ndarray:
        lo, hi = self.bounds()
        return 0.5 * (lo + hi)


@dataclass(frozen=True)
class Sphere(Shape):
    """A sphere of ``radius`` centred at ``center``."""

    radius: float
    center: Vec = (0.0, 0.0, 0.0)

    def __post_init__(self):
        object.__setattr__(self, "center", tuple(_vec(self.center, "Sphere center")))
        if not number(self.radius, "Sphere radius") > 0:
            raise GeometryError(f"Sphere radius must be positive, got {self.radius!r}", code="SRTC-GEO-002")

    def card(self) -> str:
        c = self.center
        return f"SPH {_fmt(c[0])} {_fmt(c[1])} {_fmt(c[2])} {_fmt(self.radius)}"

    def bounds(self):
        c = np.asarray(self.center)
        return c - self.radius, c + self.radius

    def signed_distance_bound(self, points):
        return np.linalg.norm(_points(points) - np.asarray(self.center), axis=1) - self.radius


@dataclass(frozen=True)
class Box(Shape):
    """An axis-aligned box from corner ``lower`` to corner ``upper``."""

    lower: Vec
    upper: Vec

    def __post_init__(self):
        lo, hi = _vec(self.lower, "Box lower"), _vec(self.upper, "Box upper")
        if not np.all(hi > lo):
            raise GeometryError("Box needs lower < upper on every axis", code="SRTC-GEO-002")
        object.__setattr__(self, "lower", tuple(lo))
        object.__setattr__(self, "upper", tuple(hi))

    @classmethod
    def centered(cls, size: Vec, center: Vec = (0.0, 0.0, 0.0)) -> "Box":
        """A box of full widths ``size`` centred at ``center``."""
        half = 0.5 * _vec(size, "Box size")
        c = _vec(center, "Box center")
        return cls(tuple(c - half), tuple(c + half))

    def card(self) -> str:
        lo, hi = self.lower, self.upper
        return "RPP " + " ".join(_fmt(v) for v in (lo[0], hi[0], lo[1], hi[1], lo[2], hi[2]))

    def bounds(self):
        return np.asarray(self.lower), np.asarray(self.upper)

    def signed_distance_bound(self, points):
        p = _points(points)
        lo, hi = self.bounds()
        q = np.maximum(lo - p, p - hi)  # per-axis signed distance
        outside = np.linalg.norm(np.maximum(q, 0.0), axis=1)
        inside = np.minimum(q.max(axis=1), 0.0)
        return outside + inside


@dataclass(frozen=True)
class Cylinder(Shape):
    """A right circular cylinder: ``base`` centre, ``axis`` vector (its length
    is the height), ``radius``."""

    base: Vec
    axis: Vec
    radius: float

    def __post_init__(self):
        b, a = _vec(self.base, "Cylinder base"), _vec(self.axis, "Cylinder axis")
        if not np.linalg.norm(a) > 0 or not number(self.radius, "Cylinder radius") > 0:
            raise GeometryError("Cylinder needs a non-zero axis and a positive radius", code="SRTC-GEO-002")
        object.__setattr__(self, "base", tuple(b))
        object.__setattr__(self, "axis", tuple(a))

    def card(self) -> str:
        return "RCC " + " ".join(_fmt(v) for v in (*self.base, *self.axis, self.radius))

    def bounds(self):
        b, a = np.asarray(self.base), np.asarray(self.axis)
        n = a / np.linalg.norm(a)
        # Half-extent of a disc of this radius, per axis.
        ext = self.radius * np.sqrt(np.clip(1.0 - n * n, 0.0, 1.0))
        ends = np.array([b, b + a])
        return ends.min(axis=0) - ext, ends.max(axis=0) + ext

    def signed_distance_bound(self, points):
        p = _points(points) - np.asarray(self.base)
        a = np.asarray(self.axis)
        h = np.linalg.norm(a)
        n = a / h
        t = p @ n
        radial = np.linalg.norm(p - np.outer(t, n), axis=1) - self.radius
        axial = np.maximum(-t, t - h)
        outside = np.hypot(np.maximum(radial, 0.0), np.maximum(axial, 0.0))
        return outside + np.minimum(np.maximum(radial, axial), 0.0)


@dataclass(frozen=True)
class OrientedBox(Shape):
    """A rotated box: ``corner`` plus three mutually perpendicular edge vectors."""

    corner: Vec
    edge1: Vec
    edge2: Vec
    edge3: Vec

    def __post_init__(self):
        c = _vec(self.corner, "OrientedBox corner")
        e = [_vec(v, "OrientedBox edge") for v in (self.edge1, self.edge2, self.edge3)]
        for i in range(3):
            if not np.linalg.norm(e[i]) > 0:
                raise GeometryError("OrientedBox edges must be non-zero", code="SRTC-GEO-002")
            for j in range(i + 1, 3):
                if abs(e[i] @ e[j]) > 1e-9 * np.linalg.norm(e[i]) * np.linalg.norm(e[j]):
                    raise GeometryError("OrientedBox edges must be mutually perpendicular", code="SRTC-GEO-002")
        object.__setattr__(self, "corner", tuple(c))
        for name, v in zip(("edge1", "edge2", "edge3"), e):
            object.__setattr__(self, name, tuple(v))

    def _edges(self):
        return [np.asarray(v) for v in (self.edge1, self.edge2, self.edge3)]

    def card(self) -> str:
        vals = (*self.corner, *self.edge1, *self.edge2, *self.edge3)
        return "BOX " + " ".join(_fmt(v) for v in vals)

    def bounds(self):
        c = np.asarray(self.corner)
        e = self._edges()
        corners = np.array(
            [c + i * e[0] + j * e[1] + k * e[2] for i in (0, 1) for j in (0, 1) for k in (0, 1)]
        )
        return corners.min(axis=0), corners.max(axis=0)

    def signed_distance_bound(self, points):
        p = _points(points) - np.asarray(self.corner)
        qs = []
        for e in self._edges():
            length = np.linalg.norm(e)
            t = p @ (e / length)
            qs.append(np.maximum(-t, t - length))
        q = np.stack(qs, axis=1)
        outside = np.linalg.norm(np.maximum(q, 0.0), axis=1)
        return outside + np.minimum(q.max(axis=1), 0.0)


# ---------------------------------------------------------------------------
# Bodies and detectors
# ---------------------------------------------------------------------------


@dataclass(eq=False)
class Body:
    """One shape filled with one material. Returned by :meth:`Geometry.add`."""

    shape: Shape
    material: "str | int | None"
    name: str
    index: int  # position in the geometry == the engine's region id

    @property
    def region_id(self) -> int:
        """The id the engine knows this body by (config files, tallies)."""
        return self.index

    def __repr__(self) -> str:
        return f"Body({self.name!r}, {type(self.shape).__name__}, material={self.material!r})"


@dataclass(eq=False)
class PointDetector:
    """A point where dose is scored. ``id`` is the deck's ``FC`` number."""

    id: int
    name: str
    position: tuple[float, float, float]


@dataclass(eq=False)
class VolumeDetector:
    """A body whose volume-averaged flux and dose a forward run scores."""

    id: int
    name: str
    body: Body


def _safe_name(name: str) -> str:
    cleaned = "".join(ch if (ch.isalnum() or ch in "_-.") else "_" for ch in name.strip())
    if not cleaned:
        raise GeometryError(f"name {name!r} has no usable characters", code="SRTC-GEO-004")
    return cleaned


@dataclass
class _Deck:
    """A written deck plus the ids scripts need to refer back into it."""

    text: str
    space_region_id: int | None
    world_region_id: int | None
    n_regions: int | None
    material_ids: list[int] = field(default_factory=list)


class Geometry:
    """An ordered set of bodies and detectors.

    >>> geo = Geometry()
    >>> hull = geo.add(Sphere(10.0), "aluminum", name="hull")
    >>> cavity = geo.add(Sphere(9.5), None, name="cavity")      # hollow it out
    >>> det = geo.add_detector((0, 0, 0), name="centre")
    """

    def __init__(self, title: str | None = None):
        self.title = title
        self.bodies: list[Body] = []
        self.point_detectors: list[PointDetector] = []
        self.volume_detectors: list[VolumeDetector] = []
        # Bodies and detectors are named separately: a tally is often named
        # after the body it scores.
        self._names: set[str] = set()
        self._detector_names: set[str] = set()
        self._next_fc = 1
        #: World sphere ``(center, radius)``; ``None`` sizes it automatically.
        self.world: tuple[tuple[float, float, float], float] | None = None

    # -- bodies ------------------------------------------------------------

    def _unique(self, name: str | None, stem: str, detector: bool = False) -> str:
        taken = self._detector_names if detector else self._names
        if name is None:
            i = 1
            while f"{stem}{i}" in taken:
                i += 1
            name = f"{stem}{i}"
        name = _safe_name(name)
        if name in taken:
            kind = "detector" if detector else "body"
            raise GeometryError(f"this geometry already has a {kind} named {name!r}", code="SRTC-GEO-004")
        taken.add(name)
        return name

    def add(self, shape: Shape, material: "str | int | None", name: str | None = None) -> Body:
        """Add a solid. ``material=None`` makes it void (a cavity).

        Where it overlaps bodies added before it, the new body wins.
        """
        if not isinstance(shape, Shape):
            raise GeometryError("add() takes a Sphere, Box, Cylinder or OrientedBox", code="SRTC-GEO-003")
        body = Body(shape, material, self._unique(name, "body"), len(self.bodies))
        self.bodies.append(body)
        return body

    def add_shell(
        self,
        inner_radius: float,
        thickness: float,
        material: "str | int",
        center: Vec = (0.0, 0.0, 0.0),
        name: str | None = None,
        inside: "str | int | None" = None,
    ) -> tuple[Body, Body]:
        """A spherical shell: returns ``(shell, interior)``.

        ``inside`` is the material filling the interior (default void).
        """
        inner_radius = number(inner_radius, "inner_radius", above=0)
        if not number(thickness, "thickness") > 0:
            raise GeometryError(f"shell thickness must be positive, got {thickness!r}", code="SRTC-GEO-002")
        shell = self.add(Sphere(inner_radius + thickness, center), material, name)
        interior = self.add(Sphere(inner_radius, center), inside, f"{shell.name}_interior")
        return shell, interior

    def body(self, name: str) -> Body:
        for b in self.bodies:
            if b.name == name:
                return b
        raise GeometryError(f"no body named {name!r}{closest(name, [b.name for b in self.bodies])}", code="SRTC-GEO-005")

    # -- queries -----------------------------------------------------------

    def bounds(self) -> tuple[np.ndarray, np.ndarray]:
        """Bounding box of every body."""
        if not self.bodies:
            raise GeometryError("the geometry has no bodies", code="SRTC-GEO-006")
        los, his = zip(*(b.shape.bounds() for b in self.bodies))
        return np.min(los, axis=0), np.max(his, axis=0)

    def locate(self, points) -> list[Body | None]:
        """The body each point is in (``None`` = the space outside every body)."""
        p = _points(points)
        owner = np.full(len(p), -1, dtype=int)
        for body in self.bodies:  # later bodies overwrite earlier ones
            owner[body.shape.contains(p)] = body.index
        return [self.bodies[i] if i >= 0 else None for i in owner]

    def inside(self, body: Body, points, margin: float = 0.0) -> np.ndarray:
        """Which points lie in ``body`` itself — not in a later body that
        overlaps it — and at least ``margin`` cm from any of its surfaces."""
        p = _points(points)
        ok = body.shape.contains(p, margin)
        for other in self.bodies[body.index + 1 :]:
            ok &= other.shape.signed_distance_bound(p) > abs(margin)
        return ok

    # -- detectors ---------------------------------------------------------

    def add_detector(self, position: Vec, name: str | None = None) -> PointDetector:
        """Add one point detector at ``position`` [cm]."""
        pos = _vec(position, "detector position")
        det = PointDetector(self._next_fc, self._unique(name, "det", True), tuple(float(v) for v in pos))
        self._next_fc += 1
        self.point_detectors.append(det)
        return det

    def add_detectors(
        self,
        points,
        prefix: str = "det",
        inside: Body | None = None,
        margin: float = 1.0e-4,
    ) -> list[PointDetector]:
        """Add a point detector at every row of ``points`` (an ``(N, 3)`` array).

        With ``inside=body``, only the points that lie in that body — at least
        ``margin`` cm from its surfaces — are kept. A detector exactly on a
        material boundary can read zero, so the default margin is 1 µm.
        """
        p = _points(points)
        if inside is not None:
            p = p[self.inside(inside, p, margin)]
        start = len(self.point_detectors) + 1
        width = max(3, len(str(start + len(p))))
        return [
            self.add_detector(row, f"{prefix}{start + i:0{width}d}") for i, row in enumerate(p)
        ]

    def add_volume_detector(self, body: Body, name: str | None = None) -> VolumeDetector:
        """Score the volume-averaged flux and dose of ``body`` in a forward run."""
        if body not in self.bodies:
            raise GeometryError("that body does not belong to this geometry", code="SRTC-GEO-005")
        det = VolumeDetector(self._next_fc, self._unique(name or body.name, "", True), body)
        self._next_fc += 1
        self.volume_detectors.append(det)
        return det

    def detector_positions(self) -> np.ndarray:
        """``(N, 3)`` array of the point-detector positions, in order."""
        return np.array([d.position for d in self.point_detectors], dtype=float).reshape(-1, 3)

    def clear_detectors(self) -> None:
        self._detector_names.clear()
        self.point_detectors.clear()
        self.volume_detectors.clear()
        self._next_fc = 1

    # -- writing -----------------------------------------------------------

    def world_sphere(self) -> tuple[np.ndarray, float]:
        """The sphere bounding the space region: ``self.world`` if set, else
        centred on the bodies with a radius of their largest extent."""
        if self.world is not None:
            return _vec(self.world[0], "world center"), float(self.world[1])
        lo, hi = self.bounds()
        return 0.5 * (lo + hi), max(1.0, float((hi - lo).max()))

    @property
    def space_region_id(self) -> int:
        """Region id of the void around the bodies — where the environment is."""
        return len(self.bodies)

    def materials_used(self) -> list:
        seen, out = set(), []
        for b in self.bodies:
            if b.material is not None and b.material not in seen:
                seen.add(b.material)
                out.append(b.material)
        return out

    def build(self, materials: Materials) -> _Deck:
        """Write the deck text, resolving material names through ``materials``."""
        if not self.bodies:
            raise GeometryError("the geometry has no bodies", code="SRTC-GEO-006")
        n = len(self.bodies)
        boxes = [b.shape.bounds() for b in self.bodies]
        centre, radius = self.world_sphere()
        lo, hi = self.bounds()
        corners = np.array([[x, y, z] for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])])
        if np.linalg.norm(corners - centre, axis=1).max() >= radius:
            raise GeometryError("the world sphere does not enclose every body", code="SRTC-GEO-009")

        lines = [f"c {self.title or 'geometry'} -- written by the srtc Python package", "c surfaces"]
        for b in self.bodies:
            lines.append(f"{b.index + 1} {b.shape.card()}   $ {b.name}")
        world_surface = n + 1
        lines.append(
            f"{world_surface} SPH {_fmt(centre[0])} {_fmt(centre[1])} {_fmt(centre[2])} {_fmt(radius)}   $ world"
        )
        lines.append("c cells (a later body takes the space it overlaps)")
        used: list[int] = []
        for b in self.bodies:
            expr = [f"-{b.index + 1}"]
            for other in self.bodies[b.index + 1 :]:
                if np.all(boxes[b.index][0] < boxes[other.index][1]) and np.all(
                    boxes[other.index][0] < boxes[b.index][1]
                ):
                    expr.append(str(other.index + 1))
            if b.material is None:
                lines.append(f"{b.index + 1} 0 {' '.join(expr)} imp=1.0   $ {b.name} (void)")
            else:
                mat = materials.resolve(b.material)
                used.append(mat.id)
                lines.append(
                    f"{b.index + 1} {mat.id} {-mat.density_g_cm3:.6g} {' '.join(expr)} imp=1.0"
                    f"   $ {b.name}: {mat.slug}"
                )
        outside_all = " ".join(str(i + 1) for i in range(n))
        lines.append(f"{n + 1} 0 -{world_surface} {outside_all} imp=1.0   $ space")
        lines.append(f"{n + 2} 0 {world_surface} imp=0.0   $ outside world")
        if self.point_detectors or self.volume_detectors:
            lines.append("c detectors")
        for d in self.point_detectors:
            x, y, z = d.position
            lines.append(f"FC{d.id} NAME {d.name} TYPE POINT {_fmt(x)} {_fmt(y)} {_fmt(z)}")
        for v in self.volume_detectors:
            lines.append(f"FC{v.id} NAME {v.name} TYPE VOLUME region_id={v.body.region_id}")
        return _Deck("\n".join(lines) + "\n", n, n + 1, n + 2, sorted(set(used)))

    def to_deck(self, materials: Materials | None = None) -> str:
        """The deck text. Needs the material catalogue to turn names into ids
        (default: the default engine's)."""
        return self.build(materials or _default_materials()).text

    def write(self, path: str | os.PathLike, materials: Materials | None = None) -> Path:
        path = Path(path)
        path.write_text(self.to_deck(materials))
        return path


def _default_materials() -> Materials:
    from .engine import default_engine

    return default_engine().materials


class DeckGeometry:
    """A geometry that already exists as a deck file (hand-written, exported
    from the viewer, or made by ``srtc-cad``).

    The deck's own cells and surfaces are used as they are. Point detectors can
    still be added from Python; they are appended as ``FC`` cards.
    """

    def __init__(self, text: str, source: str | None = None):
        self.text = text if text.endswith("\n") else text + "\n"
        self.source = source
        self.point_detectors: list[PointDetector] = []
        self.existing_point_detectors: list[PointDetector] = []
        used = []
        for line in self.text.splitlines():
            tokens = line.split("$")[0].split()
            if not tokens or not tokens[0].upper().startswith("FC") or not tokens[0][2:].isdigit():
                continue
            fc = int(tokens[0][2:])
            used.append(fc)
            upper = [t.upper() for t in tokens]
            if "TYPE" in upper and upper[upper.index("TYPE") + 1 : upper.index("TYPE") + 2] == ["POINT"]:
                rest = tokens[upper.index("TYPE") + 2 :]
                name = f"FC{fc}"
                if "NAME" in upper and upper.index("NAME") < upper.index("TYPE"):
                    name = tokens[upper.index("NAME") + 1]
                try:
                    if rest and rest[0].lower().startswith("pos="):
                        xyz = [float(v) for v in "".join(rest)[4:].split(",")]
                    else:
                        xyz = [float(v) for v in rest[:3]]
                    self.existing_point_detectors.append(PointDetector(fc, name, tuple(xyz)))
                except ValueError:
                    pass
        self._next_fc = max(used, default=0) + 1
        self._names = {d.name for d in self.existing_point_detectors}

    @classmethod
    def from_file(cls, path: str | os.PathLike) -> "DeckGeometry":
        return cls(read_text(path, "deck file", None), str(path))

    def add_detector(self, position: Vec, name: str | None = None) -> PointDetector:
        pos = _vec(position, "detector position")
        name = _safe_name(name) if name else f"det{self._next_fc}"
        if name in self._names:
            raise GeometryError(f"the name {name!r} is already used in this deck", code="SRTC-GEO-004")
        self._names.add(name)
        det = PointDetector(self._next_fc, name, tuple(float(v) for v in pos))
        self._next_fc += 1
        self.point_detectors.append(det)
        return det

    def add_detectors(self, points, prefix: str = "det") -> list[PointDetector]:
        p = _points(points)
        start = len(self.existing_point_detectors) + len(self.point_detectors) + 1
        width = max(3, len(str(start + len(p))))
        return [self.add_detector(r, f"{prefix}{start + i:0{width}d}") for i, r in enumerate(p)]

    def detector_positions(self) -> np.ndarray:
        dets = [*self.existing_point_detectors, *self.point_detectors]
        return np.array([d.position for d in dets], dtype=float).reshape(-1, 3)

    def build(self, materials: Materials | None = None) -> _Deck:
        lines = [self.text.rstrip("\n")]
        for d in self.point_detectors:
            x, y, z = d.position
            lines.append(f"FC{d.id} NAME {d.name} TYPE POINT {_fmt(x)} {_fmt(y)} {_fmt(z)}")
        return _Deck("\n".join(lines) + "\n", None, None, None)

    def to_deck(self, materials: Materials | None = None) -> str:
        return self.build(materials).text

    def write(self, path: str | os.PathLike, materials: Materials | None = None) -> Path:
        path = Path(path)
        path.write_text(self.to_deck())
        return path
