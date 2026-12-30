"""The engine's material catalogue."""

from __future__ import annotations

import csv
import difflib
import io
import math
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Iterator

from ._elements import ELEMENTS
from .errors import MissingLibraryMaterial, SrtcError, UnknownMaterial


@dataclass(frozen=True)
class Material:
    """One catalogue material."""

    id: int
    name: str
    slug: str
    density_g_cm3: float

    def __str__(self) -> str:
        return self.slug


def normalize_key(value: str) -> str:
    """The engine's name normalisation: lower-case, runs of punctuation to ``_``."""
    out = []
    last_sep = False
    for ch in value.strip():
        if ch.isascii() and ch.isalnum():
            out.append(ch.lower())
            last_sep = False
        elif not last_sep:
            out.append("_")
            last_sep = True
    return "".join(out).strip("_")


class Materials:
    """Lookup of materials by name, alias, slug or id.

    Built from ``srtc info``, so a name resolves here exactly as it does in a
    deck. ``in_library`` says which materials the physics library can transport
    in 3D today; the rest need :meth:`srtc.Engine.build_materials` first.
    """

    def __init__(
        self,
        materials: Iterable[Material],
        aliases: dict[str, int],
        library_ids: Iterable[int] | None = None,
    ):
        self._by_id = {m.id: m for m in materials}
        self._aliases = dict(aliases)
        self.library_ids = None if library_ids is None else frozenset(library_ids)

    @classmethod
    def from_info(cls, info: dict) -> "Materials":
        mats = [
            Material(int(m["id"]), m["name"], m["slug"], float(m["density_g_cm3"]))
            for m in info.get("materials", [])
        ]
        library = info.get("library") or {}
        lib = library.get("multigroup_material_ids")
        # The 3D engines read both layers. (An engine before 0.1.10 reports one.)
        if lib is not None and library.get("pointwise_material_ids") is not None:
            lib = set(lib) & set(library["pointwise_material_ids"])
        return cls(mats, {k: int(v) for k, v in info.get("material_aliases", {}).items()}, lib)

    def __len__(self) -> int:
        return len(self._by_id)

    def __iter__(self) -> Iterator[Material]:
        return iter(self._by_id.values())

    def __contains__(self, key) -> bool:
        try:
            self.resolve(key)
        except UnknownMaterial:
            return False
        return True

    def resolve(self, key: "str | int | Material") -> Material:
        """The material a name, alias, slug or id refers to."""
        if isinstance(key, Material):
            return key
        if isinstance(key, (int,)) and not isinstance(key, bool):
            if key in self._by_id:
                return self._by_id[key]
            raise UnknownMaterial(f"unknown material id {key}", code="SRTC-MAT-001", argument="material", value=key)
        text = str(key)
        for candidate in (normalize_key(text), text.strip().lower()):
            if candidate in self._aliases:
                return self._by_id[self._aliases[candidate]]
        near = [m.slug for m in self.search(text, limit=5)] if normalize_key(text) else []
        for alias in difflib.get_close_matches(normalize_key(text), self._aliases, n=5, cutoff=0.75):
            slug = self._by_id[self._aliases[alias]].slug
            if slug not in near:
                near.append(slug)
        raise UnknownMaterial(
            f"unknown material {key!r}" + (f"; did you mean: {', '.join(near[:5])}?" if near else ""),
            code="SRTC-MAT-001",
            argument="material",
            value=key,
        )

    __getitem__ = resolve

    def search(self, text: str, limit: int | None = None) -> list[Material]:
        """Materials whose name or slug contains ``text`` (case-insensitive)."""
        needle = normalize_key(text)
        hits = [
            m
            for m in self._by_id.values()
            if needle in m.slug or needle in normalize_key(m.name)
        ]
        return hits[:limit] if limit else hits

    def in_library(self, key) -> bool:
        """Whether the physics library holds this material for 3D transport."""
        if self.library_ids is None:
            return False
        return self.resolve(key).id in self.library_ids

    def require_in_library(self, keys: Iterable) -> None:
        if self.library_ids is None:
            return  # no library reported: let the engine decide
        missing = sorted({self.resolve(k).slug for k in keys if not self.in_library(k)})
        if missing:
            raise MissingLibraryMaterial(
                "not in the physics library: "
                + ", ".join(missing)
                ,
                code="SRTC-MAT-002",
            )


# ---------------------------------------------------------------------------
# Custom materials
# ---------------------------------------------------------------------------

#: First id the engine gives a material of the user's own; below it is the
#: built-in catalogue.
CUSTOM_ID_BASE = 411

_MATERIALS_HEADER = ["id", "name", "slug", "density_g_cm3", "atomic_mass_g_mol", "effective_z", "aliases"]
_ELEMENTS_HEADER = ["material_id", "element", "z", "weight_fraction", "atom_fraction", "atom_density_atoms_b_cm"]
_AVOGADRO = 6.02214076e23


@dataclass(frozen=True)
class CustomMaterial:
    """A material of your own: a name, a density and an elemental composition.

    Give the composition by weight or by atoms; it is normalised, so parts,
    percentages and fractions all work.

    >>> srtc.CustomMaterial("Board laminate", 1.85, weight={"Si": 0.27, "O": 0.42, "C": 0.27, "H": 0.04})
    >>> srtc.CustomMaterial("Silica", 2.2, atoms={"Si": 1, "O": 2})

    Make it usable with :meth:`srtc.Engine.add_custom_material`. The density is
    part of the material: the 3D Monte Carlo transports a material at its own
    density and refuses a cell that asks for another, so the same composition
    at two densities is two materials.
    """

    name: str
    density_g_cm3: float
    weight: "dict[str, float] | None" = None
    atoms: "dict[str, float] | None" = None

    def __post_init__(self):
        if not self.slug or '"' in self.name or "\n" in self.name or ";" in self.name:
            raise SrtcError(f"{self.name!r} cannot be a material name (use letters and digits)", code="SRTC-MAT-003")
        if not (math.isfinite(self.density_g_cm3) and self.density_g_cm3 > 0):
            raise SrtcError("density must be a positive number [g/cm3]", code="SRTC-MAT-003")
        if (self.weight is None) == (self.atoms is None):
            raise SrtcError("give the composition as exactly one of weight= or atoms=", code="SRTC-MAT-003")
        given = self.weight if self.weight is not None else self.atoms
        if not given:
            raise SrtcError("a material needs at least one element", code="SRTC-MAT-003")
        for symbol, part in given.items():
            if symbol not in ELEMENTS:
                raise SrtcError(f"unknown element {symbol!r}; use chemical symbols such as 'Si'", code="SRTC-MAT-003")
            if not (math.isfinite(part) and part > 0):
                raise SrtcError(f"the amount of {symbol} must be positive", code="SRTC-MAT-003")

    @property
    def slug(self) -> str:
        """The name as the engine looks it up."""
        return normalize_key(self.name)

    def atom_fractions(self) -> dict[str, float]:
        """``{symbol: atom fraction}``, summing to 1."""
        if self.atoms is not None:
            parts = dict(self.atoms)
        else:
            parts = {s: w / ELEMENTS[s][1] for s, w in self.weight.items()}
        total = sum(parts.values())
        return {s: v / total for s, v in parts.items()}

    def weight_fractions(self) -> dict[str, float]:
        """``{symbol: weight fraction}``, summing to 1."""
        parts = {s: v * ELEMENTS[s][1] for s, v in self.atom_fractions().items()}
        total = sum(parts.values())
        return {s: v / total for s, v in parts.items()}

    def _rows(self, material_id: int) -> tuple[list, list[list]]:
        atoms, weight = self.atom_fractions(), self.weight_fractions()
        mean_a = sum(f * ELEMENTS[s][1] for s, f in atoms.items())
        mean_z = sum(f * ELEMENTS[s][0] for s, f in atoms.items())
        n_total = self.density_g_cm3 * _AVOGADRO / mean_a * 1.0e-24
        aliases = f"{self.name.strip().lower()};{self.slug}"
        head = [material_id, self.name.strip(), self.slug, self.density_g_cm3, mean_a, mean_z, aliases]
        return head, [
            [material_id, s, ELEMENTS[s][0], weight[s], f, f * n_total] for s, f in atoms.items()
        ]


def _read_table(path: Path, header: list[str]) -> list[dict]:
    if not path.is_file():
        return []
    with path.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    if rows and set(header) - set(rows[0]):
        raise SrtcError(f"{path} does not have the columns {', '.join(header)}", code="SRTC-MAT-005")
    return rows


def read_custom_materials(directory: "str | os.PathLike") -> dict[int, CustomMaterial]:
    """``{id: material}`` defined in ``directory`` (empty if there are none)."""
    directory = Path(directory)
    elements: dict[int, dict[str, float]] = {}
    for row in _read_table(directory / "user_material_elements.csv", _ELEMENTS_HEADER):
        elements.setdefault(int(row["material_id"]), {})[row["element"]] = float(row["atom_fraction"])
    out = {}
    for row in _read_table(directory / "user_materials.csv", _MATERIALS_HEADER):
        i = int(row["id"])
        if i in elements:
            out[i] = CustomMaterial(row["name"], float(row["density_g_cm3"]), atoms=elements[i])
    return out


def append_custom_material(directory: "str | os.PathLike", material: CustomMaterial, material_id: int) -> None:
    """Add one definition to the two tables the engine reads."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    head, elements = material._rows(material_id)
    # Elements first: a definition is only seen once its own row is written.
    for name, header, rows in (
        ("user_material_elements.csv", _ELEMENTS_HEADER, elements),
        ("user_materials.csv", _MATERIALS_HEADER, [head]),
    ):
        path = directory / name
        old = path.read_text(encoding="utf-8") if path.is_file() else ",".join(header) + "\n"
        if not old.endswith("\n"):
            old += "\n"
        buf = io.StringIO()
        csv.writer(buf, lineterminator="\n").writerows(rows)
        path.write_text(old + buf.getvalue(), encoding="utf-8")
