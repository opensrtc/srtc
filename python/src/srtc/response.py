"""Response functions: what a detector does with the particles reaching it.

A transport run gives the particle fluence at a detector as a function of
energy. A response turns that into a number: dose in some material,
displacement damage, an upset rate, a counting rate, a solar-cell damage
equivalent. Because the fluence is kept per energy group, any response can be
folded over a finished run — no new transport.
"""

from __future__ import annotations

import os
from typing import Callable, Mapping

import numpy as np

from ._check import read_text
from .errors import SrtcError
from .spectrum import Spectrum, particle_name

# Lethargy nodes inside a group for averaging a response over it (4-point
# Gauss-Legendre on [0, 1]).
_NODES = np.array([0.0694318442, 0.3300094782, 0.6699905218, 0.9305681558])
_WEIGHTS = np.array([0.1739274226, 0.3260725774, 0.3260725774, 0.1739274226])


class Response:
    """A response per unit fluence, by particle, as a function of energy.

    Units are yours: if a function returns MeV·cm²/g, folding it gives MeV/g;
    if it returns cm² (a cross section), folding gives events per target.
    Particles the response does not mention contribute nothing.
    """

    def __init__(
        self,
        functions: Mapping[str, Callable[[np.ndarray], np.ndarray]],
        name: str = "response",
        unit: str = "",
    ):
        if not functions:
            raise SrtcError("a Response needs at least one particle", code="SRTC-RES-008")
        self._fns = {particle_name(k): v for k, v in functions.items()}
        self.name = name
        self.unit = unit

    def __repr__(self) -> str:
        return f"Response({self.name!r}, particles={sorted(self._fns)}, unit={self.unit!r})"

    @property
    def particles(self) -> list[str]:
        return sorted(self._fns)

    # -- construction ------------------------------------------------------

    @classmethod
    def from_function(
        cls,
        fn: Callable[[np.ndarray, str], np.ndarray],
        particles=("proton", "electron"),
        name: str = "response",
        unit: str = "",
    ) -> "Response":
        """From ``fn(energy_mev, particle)``. ``energy_mev`` is a numpy array;
        return an array of the same shape (or a scalar)."""
        def bind(p):
            return lambda e: np.broadcast_to(np.asarray(fn(e, p), dtype=float), np.shape(e))

        return cls({p: bind(particle_name(p)) for p in particles}, name, unit)

    @classmethod
    def from_table(
        cls,
        tables: Mapping[str, tuple],
        name: str = "response",
        unit: str = "",
        interpolation: str = "loglog",
        below: str = "zero",
        above: str = "hold",
    ) -> "Response":
        """From tabulated ``{particle: (energy_mev, value)}``.

        ``interpolation`` is ``"loglog"`` or ``"linear"``. Outside the table,
        ``below``/``above`` are ``"zero"`` or ``"hold"`` (keep the end value).
        The defaults suit a NIEL curve: nothing below threshold, flat above the
        last point.
        """
        fns = {}
        for particle, (energy, value) in tables.items():
            fns[particle] = _table_function(energy, value, interpolation, below, above)
        return cls(fns, name, unit)

    @classmethod
    def from_csv(cls, files: Mapping[str, "str | os.PathLike"], **kwargs) -> "Response":
        """From two-column ``energy_mev,value`` files, one per particle — the
        layout of the NIEL curves under ``data/niel/``."""
        tables = {}
        for particle, path in files.items():
            rows = np.array(
                [
                    [float(t) for t in ln.replace(",", " ").split()[:2]]
                    for ln in read_text(path, "response file").splitlines()
                    if ln.strip() and ln.lstrip()[0] in "0123456789.+-"
                ]
            )
            if rows.size == 0:
                raise SrtcError(f"{path}: no numeric rows", code="SRTC-SRC-002")
            tables[particle] = (rows[:, 0], rows[:, 1])
        return cls.from_table(tables, **kwargs)

    # -- evaluation --------------------------------------------------------

    def __call__(self, energy_mev, particle: str) -> np.ndarray:
        """The response at ``energy_mev`` for ``particle`` (zero if not covered)."""
        fn = self._fns.get(particle_name(particle))
        e = np.asarray(energy_mev, dtype=float)
        if fn is None:
            return np.zeros(e.shape)
        return np.asarray(fn(e), dtype=float)

    def group_average(self, lower_mev, upper_mev, particle: str) -> np.ndarray:
        """The response averaged over each energy group ``[lower, upper]`` in
        lethargy (flat in log E), which is how the engine averages its own."""
        lo = np.asarray(lower_mev, dtype=float)
        hi = np.asarray(upper_mev, dtype=float)
        if particle_name(particle) not in self._fns:
            return np.zeros(lo.shape)
        out = np.zeros(lo.shape)
        ok = (lo > 0) & (hi > lo)
        ratio = np.where(ok, hi / np.where(lo > 0, lo, 1.0), 1.0)
        for node, weight in zip(_NODES, _WEIGHTS):
            energy = np.where(ok, lo * ratio**node, np.maximum(hi, lo))
            out += weight * self(energy, particle)
        return out


def _table_function(energy, value, interpolation, below, above):
    e = np.asarray(energy, dtype=float).ravel()
    v = np.asarray(value, dtype=float).ravel()
    if e.shape != v.shape or e.size < 2:
        raise SrtcError("a response table needs matching energy and value columns (2+ rows)", code="SRTC-RES-008")
    order = np.argsort(e)
    e, v = e[order], v[order]
    for side in (below, above):
        if side not in ("zero", "hold"):
            raise SrtcError("below/above must be 'zero' or 'hold'", code="SRTC-RES-008")
    if interpolation == "loglog":
        keep = (e > 0) & (v > 0)
        le, lv = np.log(e[keep]), np.log(v[keep])
        if le.size < 2:
            raise SrtcError("log-log interpolation needs two or more positive rows", code="SRTC-RES-008")

        def inner(x):
            return np.exp(np.interp(np.log(np.maximum(x, 1e-300)), le, lv))

        e_lo, e_hi = e[keep][0], e[keep][-1]
    elif interpolation == "linear":
        def inner(x):
            return np.interp(x, e, v)

        e_lo, e_hi = e[0], e[-1]
    else:
        raise SrtcError("interpolation must be 'loglog' or 'linear'", code="SRTC-RES-008")

    def fn(x):
        x = np.asarray(x, dtype=float)
        out = inner(x)
        if below == "zero":
            out = np.where(x < e_lo, 0.0, out)
        if above == "zero":
            out = np.where(x > e_hi, 0.0, out)
        return out

    return fn


def spectrum_weighted(response: Response, spectrum: Spectrum) -> float:
    """Fold a response over an *unshielded* spectrum: ``∫ R(E) φ(E) dE``.

    A quick check of a response against a hand calculation, or the zero-shield
    limit of a run.
    """
    if spectrum.particle is None:
        raise SrtcError("the spectrum needs a particle", code="SRTC-SRC-005")
    e = np.geomspace(spectrum.energy_mev[0], spectrum.energy_mev[-1], 4000)
    y = response(e, spectrum.particle) * spectrum(e) * e
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(np.log(e))))
