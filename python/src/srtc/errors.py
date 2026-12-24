"""Exceptions raised by the package."""

from __future__ import annotations


class SrtcError(Exception):
    """Base class for every error this package raises."""


class SrtcWarning(UserWarning):
    """A caveat the engine attached to a result, raised as a Python warning."""


class EngineNotFound(SrtcError):
    """No usable ``srtc`` binary could be located."""


class EngineTooOld(SrtcError):
    """The ``srtc`` binary lacks something this package needs."""


class EngineError(SrtcError):
    """The engine ran and exited with an error.

    ``stderr`` and ``stdout`` hold what it printed; ``args`` the command line.
    """

    def __init__(self, args, returncode, stdout, stderr):
        self.args_run = list(args)
        self.returncode = returncode
        self.stdout = stdout
        self.stderr = stderr
        tail = "\n".join((stderr or stdout or "").strip().splitlines()[-12:])
        super().__init__(
            f"srtc exited with status {returncode}\n"
            f"  command: {' '.join(str(a) for a in args)}\n{tail}"
        )


class GeometryError(SrtcError):
    """A geometry cannot be written as a deck, or was built inconsistently."""


class UnknownMaterial(SrtcError):
    """A material name or id is not in the engine's catalogue."""


class MissingLibraryMaterial(SrtcError):
    """A material is in the catalogue but not in the physics library."""
