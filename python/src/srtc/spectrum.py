"""Source spectra: differential flux against energy."""

from __future__ import annotations

import os
import re
from pathlib import Path
from typing import Callable

import numpy as np

from ._check import closest, read_text
from .errors import SrtcError

PARTICLES = ("proton", "electron", "neutron", "photon")
_ALIASES = {
    "p": "proton", "protons": "proton", "h": "proton",
    "e": "electron", "e-": "electron", "electrons": "electron",
    "n": "neutron", "neutrons": "neutron",
    "g": "photon", "gamma": "photon", "photons": "photon",
}


def particle_name(name: str) -> str:
    """Canonical particle name (``"p"`` → ``"proton"``)."""
    key = str(name).strip().lower()
    key = _ALIASES.get(key, key)
    if key not in PARTICLES:
        raise SrtcError(f"unknown particle {name!r}{closest(key, PARTICLES)}", code="SRTC-SRC-004")
    return key


class Spectrum:
    """A differential spectrum: ``flux`` [1/cm²/MeV per time unit] at ``energy_mev``.

    The time unit is whatever the source data uses: per day for a daily flux,
    the whole mission for a fluence. Doses come back per the same unit. Points
    are kept sorted by energy. A point at zero energy or flux is left out, as the
    engine leaves it out; a negative or non-finite one is refused, because
    leaving it out would change the dose.
    """

    def __init__(self, energy_mev, flux, particle: str | None = None, label: str | None = None):
        try:
            e = np.asarray(energy_mev, dtype=float).ravel()
            f = np.asarray(flux, dtype=float).ravel()
        except (TypeError, ValueError) as err:
            raise SrtcError(f"energy and flux must be numbers: {err}", code="SRTC-SRC-003") from None
        if e.shape != f.shape:
            raise SrtcError("energy and flux must have the same length", code="SRTC-SRC-003")
        for what, values in (("energy", e), ("flux", f)):
            bad = np.flatnonzero(~(np.isfinite(values) & (values >= 0)))
            if bad.size:
                raise SrtcError(f"point {bad[0] + 1} of the spectrum has a bad {what} ({values[bad[0]]:g}): "
                                "it must be a number of 0 or more", code="SRTC-SRC-003")
        keep = (e > 0) & (f > 0)
        e, f = e[keep], f[keep]
        order = np.argsort(e)
        self.energy_mev = e[order]
        self.flux = f[order]
        if self.energy_mev.size < 2:
            raise SrtcError("a spectrum needs at least two points with positive energy and flux", code="SRTC-SRC-003")
        if np.any(np.diff(self.energy_mev) == 0):
            raise SrtcError("a spectrum cannot repeat an energy", code="SRTC-SRC-003")
        self.particle = particle_name(particle) if particle else None
        self.label = label

    def __repr__(self) -> str:
        return (
            f"Spectrum({self.particle or 'unassigned'}, {self.energy_mev.size} points, "
            f"{self.energy_mev[0]:g}-{self.energy_mev[-1]:g} MeV)"
        )

    # -- construction ------------------------------------------------------

    @classmethod
    def from_file(cls, path: str | os.PathLike, particle: str | None = None, label: str | None = None):
        """Read a spectrum file.

        Two layouts are recognised: the two-column ``energy, flux`` table
        (comma or whitespace separated, ``#``/``!`` comments, optional header
        row), and the wide IRENE/Shield2Dose export with an
        ``Energy levels (MeV):`` header line.

        Of a wide export the last row is read. IRENE's accumulated fluence
        grows from row to row, so that is the total over the whole run, not
        one day: divide by the run's length for a daily flux. A file does not
        reliably say what time its flux covers, so ask whoever made it.
        """
        text = read_text(path, "spectrum file")
        label = label or Path(path).stem
        header = re.search(r"Energy levels \(MeV\):\s*(.*)", text)
        if header:
            energies = [float(t) for t in re.split(r"[,\s]+", header.group(1).strip()) if t]
            rows = [
                ln for ln in text.splitlines()
                if ln.strip() and not ln.lstrip().startswith(("#", "!"))
            ]
            if not rows:
                raise SrtcError(f"{path}: no data row under the energy header", code="SRTC-SRC-002")
            values = [float(t) for t in rows[-1].split(",")][4 : 4 + len(energies)]
            return cls(energies[: len(values)], values, particle, label)
        e, f = [], []
        for ln in text.splitlines():
            ln = ln.strip()
            if not ln or ln.startswith(("#", "!")):
                continue
            parts = [t for t in re.split(r"[,\s;]+", ln) if t]
            try:
                a, b = float(parts[0]), float(parts[1])
            except (ValueError, IndexError):
                continue  # header row
            e.append(a)
            f.append(b)
        if len(e) < 2:
            raise SrtcError(f"{path}: found no energy/flux rows", code="SRTC-SRC-002")
        return cls(e, f, particle, label)

    @classmethod
    def from_function(
        cls,
        fn: Callable[[np.ndarray], np.ndarray],
        e_min_mev: float,
        e_max_mev: float,
        n: int = 200,
        particle: str | None = None,
        label: str | None = None,
    ):
        """Tabulate ``fn(energy_mev)`` on ``n`` log-spaced points."""
        e = np.geomspace(e_min_mev, e_max_mev, n)
        return cls(e, np.vectorize(fn, otypes=[float])(e), particle, label)

    # -- transforms --------------------------------------------------------

    def with_particle(self, particle: str) -> "Spectrum":
        return Spectrum(self.energy_mev, self.flux, particle, self.label)

    def scaled(self, factor: float) -> "Spectrum":
        """The same spectrum times ``factor`` (unit change, mission length, margin)."""
        return Spectrum(self.energy_mev, self.flux * factor, self.particle, self.label)

    def __mul__(self, factor: float) -> "Spectrum":
        return self.scaled(float(factor))

    __rmul__ = __mul__

    def __truediv__(self, factor: float) -> "Spectrum":
        return self * (1.0 / float(factor))

    def clipped(self, e_min_mev: float | None = None, e_max_mev: float | None = None) -> "Spectrum":
        """Only the points inside ``[e_min_mev, e_max_mev]``."""
        keep = np.ones(self.energy_mev.shape, dtype=bool)
        if e_min_mev is not None:
            keep &= self.energy_mev >= e_min_mev
        if e_max_mev is not None:
            keep &= self.energy_mev <= e_max_mev
        return Spectrum(self.energy_mev[keep], self.flux[keep], self.particle, self.label)

    def __call__(self, energy_mev) -> np.ndarray:
        """Log-log interpolated flux; zero outside the tabulated range."""
        e = np.asarray(energy_mev, dtype=float)
        out = np.exp(np.interp(np.log(np.maximum(e, 1e-300)), np.log(self.energy_mev), np.log(self.flux)))
        return np.where((e < self.energy_mev[0]) | (e > self.energy_mev[-1]), 0.0, out)

    def integral(self, e_min_mev: float | None = None, e_max_mev: float | None = None) -> float:
        """Integral flux [1/cm² per time unit] over an energy window.

        Integrated piecewise as a power law between points (log-log
        interpolation).
        """
        lo = self.energy_mev[0] if e_min_mev is None else max(e_min_mev, self.energy_mev[0])
        hi = self.energy_mev[-1] if e_max_mev is None else min(e_max_mev, self.energy_mev[-1])
        if hi <= lo:
            return 0.0
        inner = self.energy_mev[(self.energy_mev > lo) & (self.energy_mev < hi)]
        e = np.concatenate([[lo], inner, [hi]])
        f = self(e)
        e0, e1, f0, f1 = e[:-1], e[1:], f[:-1], f[1:]
        slope = np.log(f1 / f0) / np.log(e1 / e0)
        near_minus_one = np.abs(slope + 1.0) < 1e-9
        safe = np.where(near_minus_one, 0.0, slope)
        seg = np.where(
            near_minus_one,
            f0 * e0 * np.log(e1 / e0),
            f0 * e0 / (safe + 1.0) * ((e1 / e0) ** (safe + 1.0) - 1.0),
        )
        return float(seg.sum())

    # -- writing -----------------------------------------------------------

    def write(self, path: str | os.PathLike) -> Path:
        """Write the wide layout every engine command reads."""
        path = Path(path)
        energies = " ".join(f"{e:.9g}" for e in self.energy_mev)
        values = ",".join(f"{v:.9e}" for v in self.flux)
        path.write_text(
            f"# Energy levels (MeV): {energies}\n"
            "# datetime(mjd),posx,posy,posz,flux\n"
            f"57024.0,0.0,0.0,0.0,{values}\n"
        )
        return path

    def write_csv(self, path: str | os.PathLike) -> Path:
        """Write a plain two-column ``energy_mev,flux`` table."""
        path = Path(path)
        rows = "\n".join(f"{e:.9g},{v:.9e}" for e, v in zip(self.energy_mev, self.flux))
        path.write_text("energy_mev,flux\n" + rows + "\n")
        return path
