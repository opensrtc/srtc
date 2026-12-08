"""The engine's material catalogue."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Iterator

from .errors import MissingLibraryMaterial, UnknownMaterial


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
        lib = (info.get("library") or {}).get("multigroup_material_ids")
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
            raise UnknownMaterial(f"unknown material id {key}")
        text = str(key)
        for candidate in (normalize_key(text), text.strip().lower()):
            if candidate in self._aliases:
                return self._by_id[self._aliases[candidate]]
        hint = self.search(text, limit=5)
        raise UnknownMaterial(
            f"unknown material {key!r}"
            + (f"; did you mean: {', '.join(m.slug for m in hint)}?" if hint else "")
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
                + ". Add them once with engine.build_materials([...]) "
                "(needs the raw nuclear-data store)."
            )
