"""A minimal TOML writer for the engine's config files (stdlib has a reader only)."""

from __future__ import annotations

import os
from pathlib import PurePath

from .errors import InputError


def _value(v) -> str:
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        text = repr(v)
        return text if any(c in text for c in ".einf") else text + ".0"
    if isinstance(v, (str, PurePath, os.PathLike)):
        return '"' + str(v).replace("\\", "\\\\").replace('"', '\\"') + '"'
    if isinstance(v, (list, tuple)):
        return "[" + ", ".join(_value(x) for x in v) + "]"
    if hasattr(v, "tolist"):
        return _value(v.tolist())
    raise InputError(f"cannot write a {type(v).__name__} to the engine's input file", code="SRTC-RUN-006")


def dumps(data: dict) -> str:
    """Serialise a dict of scalars, lists, tables and arrays of tables."""
    lines: list[str] = []

    def emit(table: dict, prefix: str) -> None:
        scalars = {k: v for k, v in table.items() if not _is_table(v) and not _is_table_array(v) and v is not None}
        for k, v in scalars.items():
            lines.append(f"{k} = {_value(v)}")
        for k, v in table.items():
            if _is_table(v):
                lines.append("")
                lines.append(f"[{prefix}{k}]")
                emit(v, f"{prefix}{k}.")
            elif _is_table_array(v):
                for item in v:
                    lines.append("")
                    lines.append(f"[[{prefix}{k}]]")
                    emit(item, f"{prefix}{k}.")

    emit(data, "")
    return "\n".join(lines) + "\n"


def _is_table(v) -> bool:
    return isinstance(v, dict)


def _is_table_array(v) -> bool:
    return isinstance(v, (list, tuple)) and len(v) > 0 and all(isinstance(x, dict) for x in v)


def merge(base: dict, extra: dict | None) -> dict:
    """``base`` with ``extra`` laid over it, table by table."""
    out = dict(base)
    for k, v in (extra or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = merge(out[k], v)
        else:
            out[k] = v
    return out
