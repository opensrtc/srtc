"""Checks on what a script passes in, made before the engine starts, so a
mistake is reported against the script's own line and argument."""

from __future__ import annotations

import difflib
import math
import os
from pathlib import Path
from typing import Iterable, Sequence

from .errors import InputError, MissingFile, SrtcError

#: Settings the engine reads from a 3D run's config, table by table ("" is the
#: top level). It refuses any other name; checking ``config=`` against this first
#: reports the mistake against the script, with the closest name. ``tests/test_errors.py`` compares it with the
#: engine's source.
CONFIG_KEYS: "dict[str, frozenset[str]]" = {
    "": frozenset({
        "mode", "workflow", "n_histories", "output_path", "geometry_path", "xs_path", "source_path", "track_output",
        "seed", "workflow_params", "forward_source", "source_sampling", "weight", "mesh_tally", "charging",
        "displacement_damage",
    }),
    "weight": frozenset({
        "ww_lo", "ww_hi", "ww_survival_multiplier", "region_importances", "adjoint_source_weight", "detector_response",
        "detector_response_material", "detector_areal_g_cm2", "adjoint_point_detector_id",
        "adjoint_volume_detector_id", "adjoint_full_species", "adjoint_neutrons", "forward_neutrons",
        "weight_diagnostics",
    }),
    "workflow_params": frozenset({
        "surface_detector_id", "volume_detector_id", "surface_source_path", "forward_per_adjoint",
        "reuse_surface_source",
    }),
    "forward_source": frozenset({
        "kind", "region_id", "particle", "energy_mev", "position", "direction", "surface_id", "radius_cm",
        "hemisphere", "along_normal", "spread", "fluence_file", "extra", "fluence_scale", "transport_geometry",
        "shield_mm", "inner_region", "shield_region",
    }),
    "charging": frozenset({"enabled", "emin_mev", "averaging_days"}),
    "displacement_damage": frozenset({
        "materials", "detector_areal_g_cm2", "niel_proton_csv", "niel_electron_csv", "particles",
    }),
    "mesh_tally": frozenset({"name", "origin", "size", "bins", "score", "particles"}),
}


def closest(word: str, choices: Iterable[str]) -> str:
    """``; did you mean 'x'?``, or nothing when no choice is close."""
    near = difflib.get_close_matches(str(word), list(choices), n=1, cutoff=0.6)
    return f"; did you mean {near[0]!r}?" if near else ""


def number(value, name: str, *, above: "float | None" = None, at_least: "float | None" = None) -> float:
    """``value`` as a finite float in range."""
    rule = (f" greater than {above:g}" if above is not None else f" of {at_least:g} or more" if at_least is not None else "")
    try:
        out = float(value)
    except (TypeError, ValueError):
        out = math.nan
    if not math.isfinite(out) or (above is not None and out <= above) or (at_least is not None and out < at_least):
        raise InputError(f"{name} must be a number{rule}, got {value!r}", code="SRTC-RUN-001", argument=name, value=value)
    return out


def count(value, name: str, *, at_least: int = 1) -> int:
    """``value`` as a whole number; ``1e5`` is one."""
    try:
        out = int(value) if isinstance(value, str) else float(value)
        whole = math.isfinite(out) and out == int(out) and not isinstance(value, bool)
    except (TypeError, ValueError):
        whole = False
    if not whole or out < at_least:
        raise InputError(f"{name} must be a whole number of {at_least} or more, got {value!r}",
                         code="SRTC-RUN-001", argument=name, value=value)
    return int(value) if isinstance(value, int) else int(out)


def numbers(values, name: str, *, at_least: "float | None" = None) -> "list[float]":
    """A list of one or more numbers in range. A single number is a list of one."""
    if isinstance(values, (int, float)):
        values = [values]
    try:
        values = list(values)
    except TypeError:
        values = []
    if not values or isinstance(values[0], str) and len(values) > 1 and len(values[0]) == 1:
        raise InputError(f"{name} must be a list of numbers, e.g. [1, 2, 5]", code="SRTC-RUN-001", argument=name)
    return [number(v, f"{name}[{i}]", at_least=at_least) for i, v in enumerate(values)]


def choice(value, name: str, choices: Sequence[str]) -> str:
    if value not in choices:
        listed = ", ".join(repr(c) for c in choices)
        raise InputError(f"{name} must be one of {listed}, got {value!r}{closest(value, choices)}",
                         code="SRTC-RUN-002", argument=name, value=value)
    return value


def config(settings, table: str = "") -> None:
    """Refuse a ``config=`` with a setting the engine does not know."""
    if settings is None:
        return
    if not isinstance(settings, dict):
        raise InputError(f"config must be a dictionary, got {type(settings).__name__}",
                         code="SRTC-RUN-001", argument="config")
    known = CONFIG_KEYS[table]
    for key, value in settings.items():
        if key not in known:
            elsewhere = [t for t, keys in CONFIG_KEYS.items() if t and key in keys and t != table]
            tip = closest(key, known)
            if not tip and elsewhere:
                tip = f"; it belongs in config={{{elsewhere[0]!r}: {{{key!r}: ...}}}}"
            where = f"config[{table!r}]" if table else "config"
            raise InputError(f"unknown setting {key!r} in {where}{tip}", code="SRTC-RUN-004", argument="config", value=key)
        if key in CONFIG_KEYS:
            for item in value if isinstance(value, (list, tuple)) else [value]:
                if not isinstance(item, dict):
                    raise InputError(f"config[{key!r}] must be a dictionary, got {item!r}",
                                     code="SRTC-RUN-001", argument="config", value=item)
                config(item, key)


def read_text(path: "str | os.PathLike", what: str, encoding: "str | None" = "utf-8-sig") -> str:
    """The text of a file the script names."""
    p = Path(path)
    if not p.is_file():
        looked = "" if p.is_absolute() else f" (looked in {Path.cwd()})"
        kind = "is a directory, not a file" if p.is_dir() else f"does not exist{looked}"
        raise MissingFile(f"{what} {str(path)!r} {kind}", code="SRTC-SRC-001", value=str(path))
    try:
        return p.read_text(encoding=encoding)
    except UnicodeDecodeError:
        raise SrtcError(f"{what} {str(path)!r} is not a text file", code="SRTC-SRC-002", value=str(path)) from None
