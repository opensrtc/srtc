"""Results at a flat grid of detectors, as matrices."""

from __future__ import annotations

import csv
import io
import os
from pathlib import Path
from typing import Mapping

import numpy as np

from ._check import read_text
from .errors import SrtcError, UnknownName

_AXES = "xyz"
_SAME_CM = 1.0e-6


def _levels(values: np.ndarray) -> np.ndarray:
    """The distinct coordinates in ``values``, merging ones within 10 nm."""
    ordered = np.sort(values)
    return ordered[np.concatenate([[True], np.diff(ordered) > _SAME_CM])]


class DoseMap:
    """Values on a flat grid of points: one matrix per layer.

    Made by :meth:`AdjointResult.dose_map` and :meth:`RaytraceResult.dose_map`.
    ``layers[name][row, column]`` is the value at ``rows_cm[row]``,
    ``columns_cm[column]``; grid places with no detector are ``nan``.

    >>> m = result.dose_map()
    >>> m["dose"].max(), m["rsd"].max()
    >>> m.to_csv("dose_map.csv")
    """

    def __init__(self, columns_cm, rows_cm, layers: Mapping[str, np.ndarray], units: "Mapping[str, str] | None" = None,
                 axes: tuple[str, str, str] = ("x", "y", "z"), plane_cm: float = 0.0):
        self.columns_cm = np.asarray(columns_cm, dtype=float)
        self.rows_cm = np.asarray(rows_cm, dtype=float)
        shape = (len(self.rows_cm), len(self.columns_cm))
        self.layers = {k: np.asarray(v, dtype=float) for k, v in layers.items()}
        for name, v in self.layers.items():
            if v.shape != shape:
                raise SrtcError(f"layer {name!r} is {v.shape}, but the grid is {shape}", code="SRTC-RES-007")
        self.units = dict(units or {})
        #: Names of the column axis, the row axis, and the one the grid is flat in.
        self.axes = tuple(axes)
        #: Where the grid lies along the third axis [cm].
        self.plane_cm = float(plane_cm)

    @classmethod
    def from_points(cls, positions, layers: Mapping[str, np.ndarray], units: "Mapping[str, str] | None" = None) -> "DoseMap":
        """Arrange one value per point into matrices. The points must share one
        coordinate (the plane of the grid); any order works."""
        p = np.asarray(positions, dtype=float).reshape(-1, 3)
        if not len(p):
            raise SrtcError("there are no points to map", code="SRTC-RES-007")
        flat = [i for i in range(3) if np.ptp(p[:, i]) <= _SAME_CM]
        if not flat:
            raise SrtcError("the points do not lie in a plane of constant x, y or z, so they do not make a flat map", code="SRTC-RES-007")
        normal = flat[-1]  # z when several fit, e.g. for a single point
        col, row = [i for i in range(3) if i != normal]
        cols, rows = _levels(p[:, col]), _levels(p[:, row])
        i = np.searchsorted(cols, p[:, col] - _SAME_CM)
        j = np.searchsorted(rows, p[:, row] - _SAME_CM)
        if len(set(zip(i.tolist(), j.tolist()))) != len(p):
            raise SrtcError("two detectors are at the same place", code="SRTC-RES-007")
        out = {}
        for name, values in layers.items():
            values = np.asarray(values, dtype=float)
            if values.shape != (len(p),):
                raise SrtcError(f"layer {name!r} needs one value per point", code="SRTC-RES-007")
            grid = np.full((len(rows), len(cols)), np.nan)
            grid[j, i] = values
            out[name] = grid
        return cls(cols, rows, out, units, (_AXES[col], _AXES[row], _AXES[normal]), float(p[0, normal]))

    def __getitem__(self, layer: str) -> np.ndarray:
        try:
            return self.layers[layer]
        except KeyError:
            raise UnknownName(f"no layer {layer!r}; layers are {list(self.layers)}", code="SRTC-RES-001", value=layer) from None

    def __repr__(self) -> str:
        c, r, n = self.axes
        return (f"DoseMap({len(self.columns_cm)} {c} x {len(self.rows_cm)} {r} at {n}={self.plane_cm:g} cm; "
                f"layers={list(self.layers)})")

    def to_csv(self, path: "str | os.PathLike | None" = None, comment: str = "") -> str:
        """Write the matrices, one block per layer: a ``# name [unit]`` line, a
        header row of column coordinates, then one line per row starting with
        its coordinate. ``comment`` adds lines of your own at the top."""
        c, r, n = self.axes
        buf = io.StringIO()
        for line in comment.splitlines():
            buf.write(f"# {line}\n")
        buf.write(f"# grid at {n} = {self.plane_cm:.10g} cm; columns are {c} [cm], rows are {r} [cm]\n")
        writer = csv.writer(buf, lineterminator="\n")
        for name, grid in self.layers.items():
            unit = self.units.get(name)
            buf.write(f"\n# layer: {name}" + (f" [{unit}]" if unit else "") + "\n")
            writer.writerow([f"{r}_cm\\{c}_cm", *(f"{v:.10g}" for v in self.columns_cm)])
            for y, values in zip(self.rows_cm, grid):
                writer.writerow([f"{y:.10g}", *("" if np.isnan(v) else f"{v:.6e}" for v in values)])
        text = buf.getvalue()
        if path is not None:
            Path(path).write_text(text, encoding="utf-8")
        return text

    def color_map(self, path: "str | os.PathLike | None" = None, layer: "str | None" = None, *,
                  title: "str | None" = None, subtitle: "str | None" = None, levels=None,
                  limits: "tuple[float, float] | None" = None, log: "bool | None" = None) -> str:
        """Draw one layer as a smooth colour map with labelled contour lines.

        Writes an SVG file, which any browser opens; rest on a dot to read that
        detector's value. The colours between detectors are interpolated: they
        pass through every detector and never go beyond the detectors around
        them, so they show roughly what the dose does, and cannot show a feature
        narrower than the grid. Nothing is drawn outside the outermost detectors
        or next to a missing one.

        ``layer`` defaults to the first. ``levels`` chooses the contour values
        (``[]`` for none; an ``rsd`` layer has none unless you give some, since
        they would only trace the noise);
        ``limits=(low, high)`` fixes the colour scale, so that several maps can
        be compared. ``log`` sets a logarithmic scale; by default it is used
        when the values span more than a factor of five.

        >>> result.dose_map().color_map("dose.svg", title="Dose behind the board")
        """
        from .colormap import draw

        layer = next(iter(self.layers)) if layer is None else layer
        grid = self[layer]
        unit = self.units.get(layer, "")
        percent = unit == "fraction"
        c, r, n = self.axes
        where = f"{n} = {self.plane_cm:g} cm. Dots are detectors; colours between them are interpolated."
        if percent and levels is None:
            levels = []
        if title is None:
            title = layer[:1].upper() + layer[1:]
            title = "Relative standard error" if title == "Rsd" else title.replace(" rsd", " relative standard error")
        text = draw(self.columns_cm, self.rows_cm, grid, title=title,
                    subtitle=subtitle or where, quantity=layer if percent or not unit else f"{layer} ({unit})",
                    axes=self.axes, levels=levels, limits=limits, log=log, percent=percent)
        if path is not None:
            Path(path).write_text(text, encoding="utf-8")
        return text

    @classmethod
    def from_csv(cls, path: "str | os.PathLike") -> "DoseMap":
        """Read a file :meth:`to_csv` wrote."""
        layers: dict = {}
        units: dict = {}
        axes, plane, cols, rows = ("x", "y", "z"), 0.0, [], []
        name = None
        for line in read_text(path, "dose map file").splitlines():
            if line.startswith("# grid at "):
                words = line.split()
                axes = (line.split("columns are ")[1][0], line.split("rows are ")[1][0], words[3])
                plane = float(words[5])
            elif line.startswith("# layer: "):
                name = line[len("# layer: "):]
                if name.endswith("]") and " [" in name:
                    name, unit = name[:-1].rsplit(" [", 1)
                    units[name] = unit
                layers[name], rows = [], []
            elif name is not None and line.strip():
                cells = line.split(",")
                if "\\" in cells[0]:
                    cols = [float(v) for v in cells[1:]]
                else:
                    rows.append(float(cells[0]))
                    layers[name].append([float(v) if v else np.nan for v in cells[1:]])
        if not layers:
            raise SrtcError(f"{path} is not a dose map written by this package", code="SRTC-RES-005")
        return cls(cols, rows, layers, units, axes, plane)
