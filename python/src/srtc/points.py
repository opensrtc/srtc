"""Generate detector positions. Every function returns an ``(N, 3)`` array in cm,
ready for :meth:`srtc.Geometry.add_detectors`."""

from __future__ import annotations

from typing import Sequence

import numpy as np

from .errors import GeometryError

Vec = Sequence[float]


def _v(v, what):
    try:
        a = np.asarray(v, dtype=float).ravel()
    except (TypeError, ValueError):
        a = np.empty(0)
    if a.shape != (3,):
        raise GeometryError(f"{what} must be three numbers", code="SRTC-GEO-001")
    return a


def grid(lower: Vec, upper: Vec, spacing: "float | Vec | None" = None, shape: "Sequence[int] | None" = None) -> np.ndarray:
    """A regular lattice filling the box ``lower``..``upper``.

    Give either ``spacing`` (cm; one number or one per axis) or ``shape``
    (points per axis). With ``spacing`` the lattice is centred in the box, so
    no point sits on a face. With ``shape`` a count of 1 puts the point at the
    middle of that axis.
    """
    lo, hi = _v(lower, "lower"), _v(upper, "upper")
    if (spacing is None) == (shape is None):
        raise GeometryError("give exactly one of spacing= or shape=", code="SRTC-GEO-010")
    axes = []
    if spacing is not None:
        step = np.broadcast_to(np.asarray(spacing, dtype=float), (3,))
        if not np.all(step > 0):
            raise GeometryError("spacing must be positive", code="SRTC-GEO-010")
        for a, b, h in zip(lo, hi, step):
            n = max(1, int(np.floor((b - a) / h + 1e-9)))
            start = 0.5 * (a + b) - 0.5 * (n - 1) * h
            axes.append(start + h * np.arange(n))
    else:
        if len(shape) != 3 or min(shape) < 1:
            raise GeometryError("shape must be three positive counts", code="SRTC-GEO-010")
        for a, b, n in zip(lo, hi, shape):
            axes.append(np.array([0.5 * (a + b)]) if n == 1 else np.linspace(a, b, n))
    x, y, z = np.meshgrid(*axes, indexing="ij")
    return np.column_stack([x.ravel(), y.ravel(), z.ravel()])


def line(start: Vec, end: Vec, n: int, endpoints: bool = True) -> np.ndarray:
    """``n`` evenly spaced points from ``start`` to ``end``.

    ``endpoints=False`` insets them by half a step — useful when the ends sit
    on a material boundary.
    """
    a, b = _v(start, "start"), _v(end, "end")
    if n < 1:
        raise GeometryError("n must be at least 1", code="SRTC-GEO-010")
    t = np.linspace(0.0, 1.0, n) if endpoints and n > 1 else (np.arange(n) + 0.5) / n
    return a + np.outer(t, b - a)


def circle(center: Vec, radius: float, n: int, normal: Vec = (0.0, 0.0, 1.0)) -> np.ndarray:
    """``n`` points evenly spaced on a circle around ``normal``."""
    c, k = _v(center, "center"), _v(normal, "normal")
    k = k / np.linalg.norm(k)
    helper = np.array([1.0, 0.0, 0.0]) if abs(k[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    u = np.cross(k, helper)
    u /= np.linalg.norm(u)
    v = np.cross(k, u)
    phi = 2.0 * np.pi * np.arange(n) / n
    return c + radius * (np.outer(np.cos(phi), u) + np.outer(np.sin(phi), v))


def sphere_surface(center: Vec, radius: float, n: int) -> np.ndarray:
    """``n`` points spread nearly uniformly over a sphere (Fibonacci lattice)."""
    c = _v(center, "center")
    i = np.arange(n) + 0.5
    z = 1.0 - 2.0 * i / n
    r = np.sqrt(np.clip(1.0 - z * z, 0.0, 1.0))
    phi = np.pi * (3.0 - np.sqrt(5.0)) * i
    return c + radius * np.column_stack([r * np.cos(phi), r * np.sin(phi), z])


def depths_below(surface_point: Vec, inward: Vec, depths_cm: Sequence[float]) -> np.ndarray:
    """Points at the given depths along ``inward`` from ``surface_point`` —
    a depth-dose line under a face."""
    p, d = _v(surface_point, "surface_point"), _v(inward, "inward")
    d = d / np.linalg.norm(d)
    return p + np.outer(np.asarray(depths_cm, dtype=float), d)
