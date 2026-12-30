"""Draw a dose map as a picture: a smooth colour map with contour lines, as SVG.

Written with numpy alone, so it works wherever the package does. The file opens
in any browser; resting on a detector shows its value.
"""

from __future__ import annotations

import base64
import struct
import zlib
from html import escape
from typing import Sequence

import numpy as np

from .errors import SrtcError

# One hue, light to dark: more dose is darker.
_RAMP = ("#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1", "#519ced", "#338ced", "#257de0", "#2370cd",
         "#1b64be", "#1757ac", "#0f4a96", "#0e3d7e")
_INK, _INK_2, _SURFACE = "#191919", "#666666", "#ffffff"


# -- smoothing ----------------------------------------------------------------


def _pchip(x: np.ndarray, y: np.ndarray, at: np.ndarray) -> np.ndarray:
    """Monotone cubic interpolation of ``y`` (last axis) at ``at``. It passes
    through every point and never leaves the range of its two neighbours, so
    the picture has no peak or dip the detectors did not see."""
    if len(x) == 1:
        return np.repeat(y, len(at), axis=-1)
    h = np.diff(x)
    d = np.diff(y, axis=-1) / h
    m = np.empty_like(y)
    m[..., 0], m[..., -1] = d[..., 0], d[..., -1]
    if len(x) > 2:
        w1, w2 = 2 * h[1:] + h[:-1], h[1:] + 2 * h[:-1]
        a, b = d[..., :-1], d[..., 1:]
        same = a * b > 0
        safe_a, safe_b = np.where(same, a, 1.0), np.where(same, b, 1.0)
        m[..., 1:-1] = np.where(same, (w1 + w2) / (w1 / safe_a + w2 / safe_b), 0.0)
    i = np.clip(np.searchsorted(x, at, side="right") - 1, 0, len(x) - 2)
    t = (at - x[i]) / h[i]
    y0, y1, m0, m1 = y[..., i], y[..., i + 1], m[..., i] * h[i], m[..., i + 1] * h[i]
    return ((1 + 2 * t) * (1 - t) ** 2 * y0 + t * (1 - t) ** 2 * m0
            + t * t * (3 - 2 * t) * y1 + t * t * (t - 1) * m1)


def _fill_gaps(grid: np.ndarray) -> np.ndarray:
    """Give a place with no detector the value of the nearest one, so its
    neighbours can still be interpolated; :func:`smooth` blanks it again."""
    if not np.isnan(grid).any():
        return grid
    known = np.argwhere(~np.isnan(grid))
    out = grid.copy()
    for j, i in np.argwhere(np.isnan(grid)):
        near = known[np.argmin(((known - (j, i)) ** 2).sum(axis=1))]
        out[j, i] = grid[tuple(near)]
    return out


def smooth(columns: np.ndarray, rows: np.ndarray, grid: np.ndarray, at_columns: np.ndarray, at_rows: np.ndarray,
           log: bool) -> np.ndarray:
    """Values between the points of a grid; ``nan`` in cells with a missing corner."""
    known = ~np.isnan(grid)
    filled = _fill_gaps(grid)
    work = np.log(filled) if log else filled
    fine = _pchip(rows, _pchip(columns, work, at_columns).T, at_rows).T
    if not known.all():
        def cells(axis, at):
            last = max(len(axis) - 2, 0)
            i = np.clip(np.searchsorted(axis, at, side="right") - 1, 0, last)
            return i, np.minimum(i + 1, len(axis) - 1)
        j0, j1 = cells(rows, at_rows)
        i0, i1 = cells(columns, at_columns)
        ok = known[np.ix_(j0, i0)] & known[np.ix_(j0, i1)] & known[np.ix_(j1, i0)] & known[np.ix_(j1, i1)]
        fine = np.where(ok, fine, np.nan)
    return np.exp(fine) if log else fine


# -- levels -------------------------------------------------------------------


def nice_levels(lo: float, hi: float, log: bool, wanted: int = 7) -> np.ndarray:
    """Round numbers strictly between ``lo`` and ``hi`` for contour lines."""
    if not hi > lo:
        return np.array([])
    if log and hi / lo >= 5:
        for steps in ((1, 1.5, 2, 3, 5, 7), (1, 2, 5), (1, 3), (1,)):
            decades = np.arange(np.floor(np.log10(lo)), np.ceil(np.log10(hi)) + 1)
            levels = np.array([s * 10.0**d for d in decades for s in steps])
            levels = levels[(levels > lo) & (levels < hi)]
            if len(levels) <= wanted + 2:
                break
        return levels
    raw = (hi - lo) / wanted
    size = 10.0 ** np.floor(np.log10(raw))
    step = next(s * size for s in (1, 2, 2.5, 5, 10) if s * size >= raw * 0.999)
    levels = step * np.arange(np.floor(lo / step), np.ceil(hi / step) + 1)
    return levels[(levels > lo) & (levels < hi)]


# -- contour lines ------------------------------------------------------------


def contour_lines(x: np.ndarray, y: np.ndarray, z: np.ndarray, level: float) -> list[np.ndarray]:
    """Where ``z[row, column]`` crosses ``level``: polylines of ``(x, y)``, by
    marching squares. A cell with a ``nan`` corner is skipped."""
    above = z > level
    segments: dict = {}

    def cut(a, b):  # the crossing on the edge between two grid nodes
        (ja, ia), (jb, ib) = a, b
        t = (level - z[a]) / (z[b] - z[a])
        return x[ia] + t * (x[ib] - x[ia]), y[ja] + t * (y[jb] - y[ja])

    points: dict = {}

    def link(e, f):
        for edge in (e, f):
            if edge not in points:
                points[edge] = cut(*edge)
        segments.setdefault(e, []).append(f)
        segments.setdefault(f, []).append(e)

    corners = above[:-1, :-1].astype(int) + above[:-1, 1:] + above[1:, :-1] + above[1:, 1:]
    valid = ~np.isnan(z[:-1, :-1] + z[:-1, 1:] + z[1:, :-1] + z[1:, 1:])
    for j, i in np.argwhere((corners > 0) & (corners < 4) & valid).tolist():
        ring = [(j, i), (j, i + 1), (j + 1, i + 1), (j + 1, i)]
        edges = [tuple(sorted((ring[k], ring[(k + 1) % 4]))) for k in range(4)]
        crossed = [e for e in edges if above[e[0]] != above[e[1]]]
        if len(crossed) == 4:  # a saddle: the middle decides which corners join
            middle = np.mean([z[c] for c in ring]) > level
            pairs = [(0, 1), (2, 3)] if middle == above[ring[0]] else [(3, 0), (1, 2)]
            for a, b in pairs:
                link(edges[a], edges[b])
        else:
            link(*crossed)
    lines = []
    while segments:
        # Open lines start at an end, closed ones anywhere.
        start = next((e for e, n in segments.items() if len(n) == 1), next(iter(segments)))
        chain = [start]
        while chain[-1] in segments:
            here = chain[-1]
            following = segments[here].pop()
            if not segments[here]:
                del segments[here]
            segments[following].remove(here)
            if not segments[following]:
                del segments[following]
            chain.append(following)
        lines.append(np.array([points[e] for e in chain]))
    return lines


# -- drawing ------------------------------------------------------------------


def _ramp(t: np.ndarray) -> np.ndarray:
    stops = np.array([[int(c[k : k + 2], 16) for k in (1, 3, 5)] for c in _RAMP], dtype=float)
    t = np.clip(t, 0.0, 1.0) * (len(stops) - 1)
    return np.stack([np.interp(t, np.arange(len(stops)), stops[:, k]) for k in range(3)], axis=-1)


def _png(rgba: np.ndarray) -> str:
    """An ``(h, w, 4)`` byte array as a PNG data address."""
    h, w, _ = rgba.shape
    raw = b"".join(b"\0" + row.tobytes() for row in rgba)

    def chunk(tag, data):
        return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", zlib.crc32(tag + data))

    data = (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, 6, 0, 0, 0))
            + chunk(b"IDAT", zlib.compress(raw, 9)) + chunk(b"IEND", b""))
    return "data:image/png;base64," + base64.b64encode(data).decode()


def _number(v: float) -> str:
    """Three figures, with thousands separators where there is no need for an exponent."""
    if v == 0:
        return "0"
    if 1e-3 <= abs(v) < 1e7:
        digits = max(0, 2 - int(np.floor(np.log10(abs(v)))))
        text = f"{round(v, 2 - int(np.floor(np.log10(abs(v))))):,.{digits}f}"
        return text.rstrip("0").rstrip(".") if "." in text else text
    return f"{v:.2e}"


def _ticks(lo: float, hi: float) -> np.ndarray:
    levels = nice_levels(lo - 1e-9 * (hi - lo), hi + 1e-9 * (hi - lo), log=False, wanted=6)
    return levels if len(levels) else np.array([lo])


def draw(columns: np.ndarray, rows: np.ndarray, grid: np.ndarray, *, title: str, subtitle: str, quantity: str,
         axes: Sequence[str], levels=None, limits=None, log: "bool | None" = None,
         percent: bool = False, width: int = 640) -> str:
    """The SVG text of one layer. See :meth:`srtc.DoseMap.color_map`."""
    if len(columns) < 2 or len(rows) < 2:
        raise SrtcError("a colour map needs at least two rows and two columns of points", code="SRTC-RES-007")
    known = grid[~np.isnan(grid)]
    if not len(known):
        raise SrtcError("there are no values to draw", code="SRTC-RES-007")
    if log is None:
        log = bool(known.min() > 0 and known.max() / known.min() >= 5)
    if log and known.min() <= 0:
        raise SrtcError("a logarithmic scale needs every value above zero", code="SRTC-RES-007")
    lo, hi = (float(known.min()), float(known.max())) if limits is None else map(float, limits)
    if not hi >= lo or (log and lo <= 0):
        raise SrtcError("limits is (low, high)" + (", above zero on a logarithmic scale" if log else ""), code="SRTC-RES-007")

    def scale(v):
        if hi == lo:
            return np.full_like(np.asarray(v, dtype=float), 0.5)
        return (np.log(v) - np.log(lo)) / np.log(hi / lo) if log else (np.asarray(v) - lo) / (hi - lo)

    show = (lambda v: _number(100 * v) + "%") if percent else _number
    x0, x1, y0, y1 = columns[0], columns[-1], rows[0], rows[-1]
    left, top, plot_w = 62, 74, width
    plot_h = int(round(plot_w * (y1 - y0) / (x1 - x0)))
    if not 60 <= plot_h <= 4000:
        raise SrtcError("the grid is too long and thin to draw; map a part of it", code="SRTC-RES-007")
    bar_x, total_w, total_h = left + plot_w + 24, left + plot_w + 128, top + plot_h + 54

    def px(x):
        return left + (np.asarray(x) - x0) / (x1 - x0) * plot_w

    def py(y):
        return top + (y1 - np.asarray(y)) / (y1 - y0) * plot_h

    # Colours, at pixel centres. Row 0 of the picture is the largest y.
    nx, ny = min(plot_w, 480), max(2, min(plot_h, int(480 * plot_h / plot_w)))
    fx = x0 + (np.arange(nx) + 0.5) / nx * (x1 - x0)
    fy = y1 - (np.arange(ny) + 0.5) / ny * (y1 - y0)
    fine = smooth(columns, rows, grid, fx, fy[::-1], log)[::-1]
    blank = np.isnan(fine)
    rgb = _ramp(scale(np.where(blank, lo, fine)))
    picture = np.dstack([np.rint(rgb), np.where(blank, 0, 255)]).astype(np.uint8)

    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {total_w} {total_h}" width="{total_w}" '
        f'height="{total_h}" font-family="system-ui, sans-serif" font-size="12" fill="{_INK_2}" role="img">',
        f"<title>{escape(title)}</title>",
        "<style>.d{fill:transparent}.d+circle{fill:#fff;stroke:" + _INK + ";stroke-width:.8;pointer-events:none}"
        ".d:hover+circle{stroke-width:2.5}</style>",
        f'<rect width="{total_w}" height="{total_h}" fill="{_SURFACE}"/>',
        f'<text x="{left}" y="28" font-size="17" font-weight="600" fill="{_INK}">{escape(title)}</text>',
        f'<text x="{left}" y="50">{escape(subtitle)}</text>',
        f'<image x="{left}" y="{top}" width="{plot_w}" height="{plot_h}" preserveAspectRatio="none" '
        f'href="{_png(picture)}"/>',
    ]

    # Contours, on a coarser grid that keeps every detector as a node.
    def refine(axis):
        n = max(1, int(np.ceil(160 / (len(axis) - 1))))
        return np.unique(np.concatenate([np.linspace(a, b, n + 1) for a, b in zip(axis[:-1], axis[1:])]))

    cx, cy = refine(columns), refine(rows)
    field = smooth(columns, rows, grid, cx, cy, log)
    chosen = nice_levels(lo, hi, log) if levels is None else np.sort(np.asarray(levels, dtype=float))
    labels: list[tuple[float, float, str]] = []
    for level in chosen:
        for line in contour_lines(cx, cy, field, float(level)):
            sx, sy = px(line[:, 0]), py(line[:, 1])
            length = np.hypot(np.diff(sx), np.diff(sy)).sum()
            path = "M" + "L".join(f"{a:.1f},{b:.1f}" for a, b in zip(sx, sy))
            out.append(f'<path d="{path}" fill="none" stroke="{_INK}" stroke-opacity=".55" stroke-width="1"/>')
            if length < 70:
                continue
            # Label where the line is clear of the edges and of other labels.
            inside = (sx > left + 34) & (sx < left + plot_w - 34) & (sy > top + 12) & (sy < top + plot_h - 12)
            order = np.argsort(np.abs(np.arange(len(sx)) - len(sx) / 2))
            for k in order[inside[order]]:
                if all(abs(sx[k] - a) > 62 or abs(sy[k] - b) > 20 for a, b, _t in labels):
                    labels.append((float(sx[k]), float(sy[k]), show(float(level))))
                    break

    # Detectors: a small dot, and a wider invisible target that carries the value.
    pitch = min(np.diff(px(columns)).min(), np.abs(np.diff(py(rows))).min())
    dot, reach = min(2.2, pitch / 6), pitch / 2
    c, r, _n = axes
    for j, y in enumerate(rows):
        for i, x in enumerate(columns):
            if np.isnan(grid[j, i]):
                continue
            tip = f"{c} = {x:g} cm, {r} = {y:g} cm\n{quantity}: {show(grid[j, i])}"
            at = f'cx="{px(x):.1f}" cy="{py(y):.1f}"'
            out.append(f'<circle class="d" {at} r="{reach:.1f}"><title>{escape(tip)}</title></circle>'
                       f'<circle {at} r="{dot:.1f}"/>')
    for a, b, text in labels:
        half = 3.4 * len(text) + 4
        out.append(f'<g pointer-events="none"><rect x="{a - half:.1f}" y="{b - 8:.1f}" width="{2 * half:.1f}" '
                   f'height="16" rx="3" fill="{_SURFACE}" fill-opacity=".88"/><text x="{a:.1f}" y="{b + 4:.1f}" '
                   f'text-anchor="middle" fill="{_INK}">{text}</text></g>')

    # Axes.
    bottom = top + plot_h
    for v in _ticks(x0, x1):
        out.append(f'<path d="M{px(v):.1f},{bottom}v5" stroke="{_INK_2}"/>'
                   f'<text x="{px(v):.1f}" y="{bottom + 19}" text-anchor="middle">{v:g}</text>')
    for v in _ticks(y0, y1):
        out.append(f'<path d="M{left},{py(v):.1f}h-5" stroke="{_INK_2}"/>'
                   f'<text x="{left - 9}" y="{py(v) + 4:.1f}" text-anchor="end">{v:g}</text>')
    out.append(f'<text x="{left + plot_w / 2}" y="{bottom + 40}" text-anchor="middle">{c} (cm)</text>')
    out.append(f'<text transform="translate(16 {top + plot_h / 2}) rotate(-90)" text-anchor="middle">{r} (cm)</text>')

    # Colour bar.
    strip = np.dstack([np.rint(_ramp(np.linspace(1, 0, 256)))[:, None, :], np.full((256, 1), 255)]).astype(np.uint8)
    out.append(f'<text x="{bar_x}" y="{top - 9}" fill="{_INK}">{escape(quantity)}</text>'
               f'<image x="{bar_x}" y="{top}" width="16" height="{plot_h}" preserveAspectRatio="none" '
               f'href="{_png(strip)}"/>')
    marks = [lo, hi] if hi > lo else [lo]
    room = 15 / plot_h
    for v in (nice_levels(lo, hi, log) if levels is None else chosen):
        if lo < v < hi and all(abs(float(scale(v)) - float(scale(m))) > room for m in marks):
            marks.append(float(v))
    for v in marks:
        yy = bottom - float(scale(v)) * plot_h
        out.append(f'<path d="M{bar_x + 16},{yy:.1f}h5" stroke="{_INK_2}"/>'
                   f'<text x="{bar_x + 25}" y="{yy + 4:.1f}">{show(v)}</text>')
    out.append("</svg>")
    return "\n".join(out) + "\n"
