"""Imported CAD assemblies: the design tree, materials per part, detectors per
instance.

A CAD file (STEP or IGES) is converted once by ``srtc-cad import`` into an
*artifact* directory. :class:`Assembly` reads that artifact's report and is a
geometry the run functions accept:

>>> asm = srtc.Assembly.import_cad("satellite.step")
>>> print(asm.tree_text())                 # the design tree, repeats counted
>>> asm.set_material("*", "aluminum")      # everything, then the exceptions
>>> asm.set_material("*bolt*", "iron")     # every instance of every matching part
>>> dets = asm.add_detectors("FPGA*")      # one detector in each instance
>>> run = srtc.adjoint(asm, spectra)

Two words are used throughout, as CAD systems use them. A **part** is one
piece of geometry (a bolt). An **instance** is one placement of a part in the
assembly (the six bolts). A material belongs to the part, so setting it once
covers every instance; an instance can still be given its own.
"""

from __future__ import annotations

import fnmatch
import json
import os
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np

from .errors import EngineNotFound, GeometryError, SrtcError
from .geometry import PointDetector, VolumeDetector, _Deck, _fmt, _safe_name, _vec
from .materials import Materials


class _Unset:
    """No material chosen yet (distinct from ``None``, which means void)."""

    def __repr__(self) -> str:
        return "UNSET"


UNSET = _Unset()

_IDENTITY = np.hstack([np.eye(3), np.zeros((3, 1))])


class CadImportError(SrtcError):
    """``srtc-cad import`` failed, or its artifact cannot be read."""


@dataclass(eq=False)
class Part:
    """One piece of CAD geometry; every placement of it is an :class:`Instance`.

    ``outcome`` is the importer's verdict: ``clean`` and ``healed`` parts are
    closed solids; ``degraded`` parts have an open or inconsistent surface and
    are transported with a slower, tolerant inside test; ``failed`` parts have
    no geometry and are left out of every run.
    """

    id: str
    name: str
    outcome: str
    watertight: bool
    volume_cm3: float
    bbox_min: np.ndarray | None
    bbox_max: np.ndarray | None
    warnings: list[str]
    #: The material of every instance that has none of its own. ``None`` is
    #: void; ``UNSET`` means not chosen yet.
    material: object = UNSET
    instances: list["Instance"] = field(default_factory=list, repr=False)

    @property
    def usable(self) -> bool:
        """Whether the part has geometry to transport."""
        return self.outcome != "failed" and self.bbox_min is not None

    @property
    def size_cm(self) -> np.ndarray:
        """Extent of the part's own bounding box, ``(dx, dy, dz)``."""
        if self.bbox_min is None:
            return np.zeros(3)
        return self.bbox_max - self.bbox_min

    @property
    def local_center(self) -> np.ndarray:
        """Centre of the part's bounding box, in the part's own frame."""
        if self.bbox_min is None:
            raise GeometryError(f"part {self.name!r} has no geometry", code="SRTC-CAD-006")
        return 0.5 * (self.bbox_min + self.bbox_max)

    def __repr__(self) -> str:
        return (
            f"Part({self.id}, {self.name!r}, {len(self.instances)} instance(s), "
            f"{self.outcome}, material={self.material!r})"
        )


@dataclass(eq=False)
class Instance:
    """One placement of a :class:`Part`.

    ``path`` is its place in the design tree (``truck/axle/wheel``);
    ``transform`` the 3×4 matrix taking the part's own frame to the assembly's,
    translations in cm.
    """

    index: int  # position among the transported instances == the engine's region id
    path: str
    part: Part
    transform: np.ndarray
    #: A material for this placement alone; ``UNSET`` uses the part's.
    own_material: object = UNSET
    _selector: str = field(default="", repr=False)
    # One key per tree level above the part: (name, placement). Two placements
    # of one sub-assembly share a name and differ in placement.
    _levels: tuple = field(default=(), repr=False)

    @property
    def region_id(self) -> int:
        """The id the engine knows this instance by (tallies, volume detectors)."""
        return self.index

    @property
    def material(self):
        """The material in force: this instance's own, else its part's."""
        return self.part.material if self.own_material is UNSET else self.own_material

    def to_world(self, local_points) -> np.ndarray:
        """Take points from the part's own frame to the assembly's."""
        p = np.asarray(local_points, dtype=float)
        return p @ self.transform[:, :3].T + self.transform[:, 3]

    @property
    def center(self) -> np.ndarray:
        """The centre of the part's bounding box, placed in the assembly."""
        return self.to_world(self.part.local_center)

    def bounds(self) -> tuple[np.ndarray, np.ndarray]:
        """Axis-aligned box around this placement (of the part's own box, so
        it is generous for a rotated part)."""
        lo, hi = self.part.bbox_min, self.part.bbox_max
        corners = np.array([[x, y, z] for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])])
        world = self.to_world(corners)
        return world.min(axis=0), world.max(axis=0)

    def __repr__(self) -> str:
        return f"Instance({self.index}, {self.path!r}, part={self.part.id}, material={self.material!r})"


@dataclass
class TreeNode:
    """One level of the design tree. Leaves hold an :class:`Instance`."""

    name: str
    path: str
    children: list["TreeNode"] = field(default_factory=list)
    instance: Instance | None = None

    def walk(self) -> Iterable["TreeNode"]:
        """This node and everything under it, depth first."""
        yield self
        for c in self.children:
            yield from c.walk()

    def instances(self) -> list[Instance]:
        """Every instance at or under this node."""
        return [n.instance for n in self.walk() if n.instance is not None]


def _find_cad_binary(binary: "str | os.PathLike | None") -> Path:
    if binary is not None:
        if not Path(binary).is_file():
            raise EngineNotFound(f"srtc-cad binary {binary} is not a file", code="SRTC-ENG-010")
        return Path(binary)
    tried = []
    env = os.environ.get("SRTC_CAD_BIN")
    if env:
        if Path(env).is_file():
            return Path(env)
        tried.append(f"SRTC_CAD_BIN={env} (not a file)")
    on_path = shutil.which("srtc-cad")
    if on_path:
        return Path(on_path)
    tried.append("`srtc-cad` on PATH")
    from .engine import _repo_root

    root = _repo_root()
    if root is not None:
        built = root / "target" / "release" / "srtc-cad"
        if built.is_file():
            return built
        tried.append(f"{built} (build it with `cargo build --release -p srtc-cad`)")
    raise EngineNotFound(
        "could not find the srtc-cad binary. Looked for: " + "; ".join(tried),
        code="SRTC-ENG-010",
    )


def _matches(pattern: str, *candidates: str) -> bool:
    pat = pattern.lower()
    return any(fnmatch.fnmatchcase(c.lower(), pat) for c in candidates)


class Assembly:
    """An imported CAD assembly, ready to be given materials and detectors.

    Make one with :meth:`import_cad` (converts a STEP or IGES file) or
    :meth:`load` (opens an artifact already converted). It is accepted wherever
    a :class:`Geometry` is: ``srtc.adjoint``, ``srtc.forward``, ``srtc.raytrace``.

    Selecting parts. Every method that takes ``parts`` accepts a :class:`Part`,
    a part id (``"p0007"``), a name or shell-style pattern matched without
    regard to case against part names (``"*bolt*"``), or a list of those. A
    pattern that matches nothing is an error, never a silent no-op.
    """

    def __init__(self, artifact: "str | os.PathLike"):
        artifact = Path(artifact)
        if artifact.name == "geometry.h5":
            artifact = artifact.parent
        self.artifact = artifact.resolve()
        self.mesh_file = self.artifact / "geometry.h5"
        report_path = self.artifact / "import_report.json"
        if not report_path.is_file():
            raise CadImportError(
                f"{self.artifact} is not an srtc-cad artifact (no import_report.json)",
                code="SRTC-CAD-002",
            )
        try:
            report = json.loads(report_path.read_text())
        except json.JSONDecodeError as err:
            raise CadImportError(f"{report_path}: {err}", code="SRTC-CAD-002") from err
        #: Path of the CAD file the artifact was converted from.
        self.source_file: str = report.get("source_file", "")
        self.title = Path(self.source_file).stem or self.artifact.stem

        def box(v):
            return None if v is None or any(x is None for x in v) else np.array(v, dtype=float)

        #: Every part of the file, including ``failed`` ones.
        self.parts: list[Part] = []
        for p in report["parts"]:
            mesh = p["mesh"]
            self.parts.append(
                Part(
                    id=p["id"],
                    name=p["name"],
                    outcome=p["outcome"],
                    watertight=bool(mesh["watertight"]),
                    volume_cm3=float(mesh["volume_cm3"] or 0.0),
                    bbox_min=box(mesh.get("bbox_min")),
                    bbox_max=box(mesh.get("bbox_max")),
                    warnings=list(p.get("warnings", [])),
                )
            )
        by_id = {p.id: p for p in self.parts}

        #: Every transported placement, in the engine's region order.
        self.instances: list[Instance] = []
        placed = (report.get("assembly") or {}).get("instances") or []
        if placed:
            for k, rec in enumerate(placed):
                part = by_id[rec["prototype"]]
                if not part.usable:
                    continue
                inst = Instance(
                    len(self.instances),
                    rec["path"],
                    part,
                    np.array(rec["transform_cm"], dtype=float).reshape(3, 4),
                    _selector=f"instance={k}",
                    _levels=tuple(
                        (lvl["name"], tuple(round(float(v), 9) for v in lvl["transform_cm"]))
                        for lvl in (rec.get("chain") or [])[:-1]
                    ),
                )
                self.instances.append(inst)
                part.instances.append(inst)
        else:
            # A file with no assembly structure: each part is placed once, as is.
            for part in self.parts:
                if not part.usable:
                    continue
                inst = Instance(len(self.instances), part.name, part, _IDENTITY.copy(), _selector=f"part={part.id}")
                self.instances.append(inst)
                part.instances.append(inst)

        self.point_detectors: list[PointDetector] = []
        self.volume_detectors: list[VolumeDetector] = []
        self._detector_names: set[str] = set()
        self._next_fc = 1
        #: World sphere ``(center, radius)``; ``None`` sizes it automatically.
        self.world: tuple[tuple[float, float, float], float] | None = None

    # -- making one ---------------------------------------------------------

    @classmethod
    def load(cls, artifact: "str | os.PathLike") -> "Assembly":
        """Open an artifact directory written earlier by ``srtc-cad import``."""
        return cls(artifact)

    @classmethod
    def import_cad(
        cls,
        cad_file: "str | os.PathLike",
        out: "str | os.PathLike | None" = None,
        *,
        lin_defl_mm: float | None = None,
        ang_defl_deg: float | None = None,
        max_hole_perimeter_mm: float | None = None,
        reuse: bool = True,
        cad_binary: "str | os.PathLike | None" = None,
        timeout: float | None = None,
    ) -> "Assembly":
        """Convert a STEP (``.step`` / ``.stp``) or IGES (``.igs`` / ``.iges``)
        file and open the result.

        ``out`` is the artifact directory (default: ``<file stem>.geo`` beside
        the CAD file). With ``reuse=True`` an artifact that is already there
        and newer than the CAD file is opened without converting again — a
        large assembly takes minutes to convert and a second to reopen.

        ``lin_defl_mm`` / ``ang_defl_deg`` set how finely curved faces are
        meshed (smaller is finer and slower; the importer's defaults suit most
        models). A STEP file keeps its design tree and part names. An IGES file
        keeps what it has: subfigures become shared parts and tree levels, named
        where the file names them (``group_N`` / ``body_N`` otherwise); one with
        no subfigures is a flat list of parts, each placed once.
        """
        cad_file = Path(cad_file)
        if not cad_file.is_file():
            raise CadImportError(f"no such CAD file: {cad_file}", code="SRTC-CAD-001")
        out = Path(out) if out is not None else cad_file.with_suffix(".geo")
        report = out / "import_report.json"
        if reuse and report.is_file() and report.stat().st_mtime >= cad_file.stat().st_mtime:
            return cls(out)
        cmd = [str(_find_cad_binary(cad_binary)), "import", str(cad_file), "--out", str(out)]
        for flag, value in (
            ("--lin-defl-mm", lin_defl_mm),
            ("--ang-defl-deg", ang_defl_deg),
            ("--max-hole-perimeter-mm", max_hole_perimeter_mm),
        ):
            if value is not None:
                cmd += [flag, repr(float(value))]
        done = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        if done.returncode != 0 or not report.is_file():
            tail = "\n".join((done.stderr or done.stdout).strip().splitlines()[-12:])
            raise CadImportError(f"srtc-cad import failed (status {done.returncode})\n{tail}", code="SRTC-CAD-003")
        return cls(out)

    # -- reading the design ---------------------------------------------------

    def part(self, key: "str | Part") -> Part:
        """Exactly one part, by id, exact name or pattern."""
        found = self.find_parts(key)
        if len(found) != 1:
            names = ", ".join(repr(p.name) for p in found[:8])
            raise GeometryError(f"{key!r} matches {len(found)} parts ({names}); expected one", code="SRTC-CAD-004")
        return found[0]

    def find_parts(self, parts="*", *, missing_ok: bool = False) -> list[Part]:
        """The parts a selector names (see the class notes), in file order."""
        selectors = [parts] if isinstance(parts, (str, Part)) else list(parts)
        out: list[Part] = []
        for sel in selectors:
            if isinstance(sel, Part):
                if sel not in self.parts:
                    raise GeometryError("that part does not belong to this assembly", code="SRTC-CAD-004")
                hits = [sel]
            else:
                hits = [p for p in self.parts if p.id == sel] or [
                    p for p in self.parts if _matches(str(sel), p.name)
                ]
                if not hits and not missing_ok:
                    raise GeometryError(
                        f"no part matches {sel!r}. Part names look like: "
                        + ", ".join(repr(p.name) for p in self.parts[:10]),
                        code="SRTC-CAD-004",
                    )
            out.extend(p for p in hits if p not in out)
        return out

    def find_instances(self, pattern: str) -> list[Instance]:
        """Instances whose tree path matches a pattern (``"*/left wing/*"``).

        Use this to act on one branch of the tree; use :meth:`find_parts` to act
        on every placement of a part wherever it sits.
        """
        return [i for i in self.instances if _matches(pattern, i.path)]

    def instances_of(self, parts) -> list[Instance]:
        """Every placement of the parts a selector names."""
        return [i for p in self.find_parts(parts) for i in p.instances]

    def tree(self) -> TreeNode:
        """The design tree, built from the instances' paths."""
        root = TreeNode(self.title, "")
        index: dict = {}
        for inst in self.instances:
            names = inst.path.split("/")
            # Artifacts that record each level's placement tell two placements
            # of one sub-assembly apart; older ones can only go by name.
            keys = inst._levels if len(inst._levels) == len(names) - 1 else tuple(names[:-1])
            node, trail = root, ()
            for depth, key in enumerate(keys):
                trail += (key,)
                child = index.get(trail)
                if child is None:
                    child = TreeNode(names[depth], "/".join(names[: depth + 1]))
                    index[trail] = child
                    node.children.append(child)
                node = child
            node.children.append(TreeNode(names[-1], inst.path, instance=inst))
        # A single top-level assembly is the root itself.
        if len(root.children) == 1 and root.children[0].instance is None:
            return root.children[0]
        return root

    def tree_text(self, max_depth: int | None = None) -> str:
        """The design tree as indented text. Identical siblings are shown once
        with a count (``bolt [p0004] ×6``, ``bracket/ ×2``); counts multiply
        down the tree. Read this first to learn a model."""
        lines: list[str] = []

        def signature(node: TreeNode):
            if node.instance is not None:
                return ("leaf", node.name, node.instance.part.id, repr(node.instance.material))
            return ("node", node.name, tuple(signature(c) for c in node.children))

        def emit(node: TreeNode, depth: int):
            pad = "  " * depth
            if node.instance is not None:
                return
            lines.append(f"{pad}{node.name}/  ({len(node.instances())} instance(s))")
            if max_depth is not None and depth >= max_depth:
                return
            groups: dict = {}
            for c in node.children:
                groups.setdefault(signature(c), []).append(c)
            for members in groups.values():
                first, n = members[0], len(members)
                times = f" ×{n}" if n > 1 else ""
                if first.instance is not None:
                    part = first.instance.part
                    flag = "" if part.outcome in ("clean", "healed") else f"  !{part.outcome}"
                    lines.append(
                        f"{pad}  {first.name} [{part.id}]{times}  material={first.instance.material!r}{flag}"
                    )
                else:
                    start = len(lines)
                    emit(first, depth + 1)
                    if n > 1:
                        lines[start] += times
            return

        root = self.tree()
        if root.instance is not None:  # degenerate: one part, no tree
            root = TreeNode(self.title, "", [root])
        emit(root, 0)
        return "\n".join(lines)

    def parts_table(self) -> str:
        """One line per part: id, name, how many times it is placed, size,
        volume, import outcome and material. Sorted by total volume."""
        rows = sorted(self.parts, key=lambda p: -p.volume_cm3 * max(1, len(p.instances)))
        width = min(40, max([4] + [len(p.name) for p in rows]))
        out = [f"{'id':6} {'name':{width}} {'n':>4} {'size cm':>22} {'volume cm3':>12} {'outcome':9} material"]
        for p in rows:
            size = "x".join(f"{v:.3g}" for v in p.size_cm)
            out.append(
                f"{p.id:6} {p.name[:width]:{width}} {len(p.instances):>4} {size:>22} "
                f"{p.volume_cm3:>12.4g} {p.outcome:9} {p.material!r}"
            )
        return "\n".join(out)

    def problems(self) -> list[str]:
        """What a careful user should know before trusting a run: parts that
        failed to import (left out), parts with an open surface, parts whose
        mesh volume is suspect, and parts with no material yet."""
        out = []
        for p in self.parts:
            if p.outcome == "failed":
                out.append(f"{p.id} {p.name!r}: no geometry, left out ({'; '.join(p.warnings) or 'failed'})")
            elif p.outcome == "degraded":
                out.append(f"{p.id} {p.name!r}: surface not closed; transported with the tolerant inside test")
            for w in p.warnings:
                if "PHANTOM VOLUME" in w:
                    out.append(f"{p.id} {p.name!r}: {w}")
        unset = self.unassigned()
        if unset:
            out.append(f"{len(unset)} part(s) have no material: " + ", ".join(repr(p.name) for p in unset[:10]))
        return out

    # -- materials ------------------------------------------------------------

    def set_material(self, parts, material: "str | int | None") -> list[Part]:
        """Give every instance of the selected parts one material.

        ``material`` is a name or id from the engine's catalogue, or ``None``
        for void. Later calls override earlier ones, so set the common
        material first and the exceptions after. Returns the parts changed.
        """
        found = self.find_parts(parts)
        for p in found:
            p.material = material
        return found

    def assign_materials(
        self, rules: "dict[str, str | int | None] | Sequence[tuple]", default: object = UNSET
    ) -> dict[str, list[Part]]:
        """Apply ``{pattern: material}`` rules in order; later rules win.

        ``default`` is given first to every part. Returns what each rule
        matched, with the parts no rule touched under ``"(unmatched)"`` — check
        that list rather than assuming the rules covered the model. A rule
        that matches nothing is reported as an empty list, not an error.
        """
        pairs = list(rules.items()) if isinstance(rules, dict) else [tuple(r) for r in rules]
        if default is not UNSET:
            for p in self.parts:
                p.material = default
        touched: set[str] = set()
        report: dict[str, list[Part]] = {}
        for pattern, material in pairs:
            hits = self.find_parts(pattern, missing_ok=True)
            for p in hits:
                p.material = material
                touched.add(p.id)
            report[str(pattern)] = hits
        report["(unmatched)"] = [p for p in self.parts if p.id not in touched]
        return report

    def set_instance_material(self, instances: "Instance | Iterable[Instance]", material) -> None:
        """Give some placements a material of their own, leaving the part's
        other instances alone. ``UNSET`` returns them to the part's material."""
        for inst in [instances] if isinstance(instances, Instance) else list(instances):
            inst.own_material = material

    def unassigned(self) -> list[Part]:
        """Usable parts that still have an instance with no material."""
        return [p for p in self.parts if p.usable and any(i.material is UNSET for i in p.instances)]

    def materials_used(self) -> list:
        """The distinct materials assigned, in first-use order."""
        seen, out = set(), []
        for i in self.instances:
            m = i.material
            if m is not None and m is not UNSET and m not in seen:
                seen.add(m)
                out.append(m)
        return out

    def mass_table(self, materials: Materials | None = None) -> dict:
        """Mass in grams per material, from mesh volumes and densities. Parts
        that are not watertight contribute their (unreliable) mesh volume."""
        from .geometry import _default_materials

        materials = materials or _default_materials()
        out: dict = {}
        for i in self.instances:
            if i.material is None or i.material is UNSET:
                continue
            mat = materials.resolve(i.material)
            out[mat.slug] = out.get(mat.slug, 0.0) + i.part.volume_cm3 * mat.density_g_cm3
        return out

    # -- detectors ------------------------------------------------------------

    def _detector_name(self, name: str) -> str:
        name = _safe_name(name)
        if name in self._detector_names:
            raise GeometryError(f"this assembly already has a detector named {name!r}", code="SRTC-GEO-004")
        self._detector_names.add(name)
        return name

    def add_detector(self, position, name: str | None = None) -> PointDetector:
        """Add one point detector at ``position`` [cm], in the assembly's frame."""
        pos = _vec(position, "detector position")
        det = PointDetector(
            self._next_fc, self._detector_name(name or f"det{self._next_fc}"), tuple(float(v) for v in pos)
        )
        self._next_fc += 1
        self.point_detectors.append(det)
        return det

    def add_detectors(self, parts, *, local_point=None, offset=(0.0, 0.0, 0.0), prefix: str | None = None):
        """Add a point detector in EVERY instance of the selected parts.

        The point is given once, in the part's own frame, and carried to each
        placement by that instance's transform — so it sits at the same spot of
        the part wherever and however the part is placed. Default: the centre
        of the part's bounding box, moved by ``offset`` (part frame, cm).

        The centre of a hollow or L-shaped part can lie outside its material;
        pass ``local_point`` for those. Returns ``{Instance: PointDetector}`` in
        instance order. Detectors are named ``<part name>_<k>`` (``k`` counts
        that part's instances from 1) unless ``prefix`` is given.
        """
        out: dict[Instance, PointDetector] = {}
        shift = _vec(offset, "offset")
        for part in self.find_parts(parts):
            if not part.instances:
                continue
            local = (part.local_center if local_point is None else _vec(local_point, "local_point")) + shift
            stem = prefix or part.name
            width = max(1, len(str(len(part.instances))))
            for k, inst in enumerate(part.instances, start=1):
                name = stem if len(part.instances) == 1 and prefix is None else f"{stem}_{k:0{width}d}"
                if _safe_name(name) in self._detector_names:
                    name = f"{name}_{part.id}"
                out[inst] = self.add_detector(inst.to_world(local), name)
        if not out:
            raise GeometryError(f"{parts!r} selects no transported instance", code="SRTC-CAD-004")
        return out

    def add_volume_detectors(self, parts, prefix: str | None = None) -> dict:
        """Score the volume-averaged flux and dose of EVERY instance of the
        selected parts in a forward run. Returns ``{Instance: VolumeDetector}``."""
        out: dict[Instance, VolumeDetector] = {}
        for part in self.find_parts(parts):
            stem = prefix or part.name
            width = max(1, len(str(len(part.instances))))
            for k, inst in enumerate(part.instances, start=1):
                name = stem if len(part.instances) == 1 and prefix is None else f"{stem}_{k:0{width}d}"
                if _safe_name(name) in self._detector_names:
                    name = f"{name}_{part.id}"
                det = VolumeDetector(self._next_fc, self._detector_name(name), inst)
                self._next_fc += 1
                self.volume_detectors.append(det)
                out[inst] = det
        if not out:
            raise GeometryError(f"{parts!r} selects no transported instance", code="SRTC-CAD-004")
        return out

    def detector_positions(self) -> np.ndarray:
        """``(N, 3)`` array of the point-detector positions, in order."""
        return np.array([d.position for d in self.point_detectors], dtype=float).reshape(-1, 3)

    def clear_detectors(self) -> None:
        self._detector_names.clear()
        self.point_detectors.clear()
        self.volume_detectors.clear()
        self._next_fc = 1

    # -- writing --------------------------------------------------------------

    def bounds(self) -> tuple[np.ndarray, np.ndarray]:
        """Bounding box of every placed instance."""
        if not self.instances:
            raise GeometryError("the assembly has no geometry to transport", code="SRTC-CAD-006")
        los, his = zip(*(i.bounds() for i in self.instances))
        return np.min(los, axis=0), np.max(his, axis=0)

    def world_sphere(self) -> tuple[np.ndarray, float]:
        """The sphere bounding the space region: ``self.world`` if set, else
        the assembly's bounding sphere with half as much again."""
        if self.world is not None:
            return _vec(self.world[0], "world center"), float(self.world[1])
        lo, hi = self.bounds()
        return 0.5 * (lo + hi), max(1.0, 1.5 * float(np.linalg.norm(0.5 * (hi - lo))))

    @property
    def space_region_id(self) -> int:
        """Region id of the void around the parts — where the environment is."""
        return len(self.instances)

    def build(self, materials: Materials) -> _Deck:
        """Write the deck text, resolving material names through ``materials``."""
        if not self.instances:
            raise GeometryError("the assembly has no geometry to transport", code="SRTC-CAD-006")
        unset = self.unassigned()
        if unset:
            names = ", ".join(repr(p.name) for p in unset[:12])
            more = f" and {len(unset) - 12} more" if len(unset) > 12 else ""
            raise GeometryError(
                f"{len(unset)} part(s) have no material: {names}{more}",
                code="SRTC-CAD-005",
            )
        mesh = str(self.mesh_file)
        if any(ch.isspace() for ch in mesh) or "$" in mesh:
            raise GeometryError(f"the artifact path {mesh!r} contains spaces or '$'", code="SRTC-CAD-007")
        n = len(self.instances)
        centre, radius = self.world_sphere()
        lo, hi = self.bounds()
        if np.linalg.norm(np.maximum(hi - centre, centre - lo)) >= radius:
            raise GeometryError("the world sphere does not enclose every part", code="SRTC-GEO-009")

        lines = [f"c {_safe_name(self.title)} -- CAD assembly written by the srtc Python package", "c surfaces"]
        for i in self.instances:
            lines.append(f"{i.index + 1} MESH file={mesh} {i._selector}   $ {i.path}")
        world = n + 1
        lines.append(f"{world} SPH {_fmt(centre[0])} {_fmt(centre[1])} {_fmt(centre[2])} {_fmt(radius)}   $ world")
        lines.append("c cells")
        used: list[int] = []
        for i in self.instances:
            if i.material is None:
                lines.append(f"{i.index + 1} 0 -{i.index + 1} imp=1.0   $ {i.path} (void)")
            else:
                mat = materials.resolve(i.material)
                used.append(mat.id)
                lines.append(
                    f"{i.index + 1} {mat.id} {-mat.density_g_cm3:.6g} -{i.index + 1} imp=1.0   $ {i.path}: {mat.slug}"
                )
        lines.append(f"{n + 1} 0 -{world} {' '.join(str(k + 1) for k in range(n))} imp=1.0   $ space")
        lines.append(f"{n + 2} 0 {world} imp=0.0   $ outside world")
        if self.point_detectors or self.volume_detectors:
            lines.append("c detectors")
        for d in self.point_detectors:
            x, y, z = d.position
            lines.append(f"FC{d.id} NAME {d.name} TYPE POINT {_fmt(x)} {_fmt(y)} {_fmt(z)}")
        for v in self.volume_detectors:
            lines.append(f"FC{v.id} NAME {v.name} TYPE VOLUME region_id={v.body.region_id}")
        return _Deck("\n".join(lines) + "\n", n, n + 1, n + 2, sorted(set(used)))

    def to_deck(self, materials: Materials | None = None) -> str:
        """The deck text (it refers to the artifact's ``geometry.h5`` by
        absolute path, so the artifact must stay where it is)."""
        from .geometry import _default_materials

        return self.build(materials or _default_materials()).text

    def write(self, path: "str | os.PathLike", materials: Materials | None = None) -> Path:
        path = Path(path)
        path.write_text(self.to_deck(materials))
        return path

    def __repr__(self) -> str:
        return f"Assembly({self.title!r}, {len(self.parts)} part(s), {len(self.instances)} instance(s))"
