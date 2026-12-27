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


def _reason(output: str) -> list[str]:
    """The part of the engine's output that says what went wrong: its error
    message whole, without the stack trace ``RUST_BACKTRACE`` adds; or, if it
    printed no error message, the last lines."""
    lines = output.strip().splitlines()
    start = next((i for i in reversed(range(len(lines))) if lines[i].startswith("Error:")), None)
    if start is None:
        return lines[-12:]
    message = lines[start:]
    for i, line in enumerate(message):
        if line.strip().lower() in ("stack backtrace:", "backtrace:"):
            message = message[:i]
            break
    while message and not message[-1].strip():
        message.pop()
    return message[:60] + (["..."] if len(message) > 60 else [])


class EngineError(SrtcError):
    """The engine ran and exited with an error.

    ``stderr`` and ``stdout`` hold what it printed; ``args`` the command line.
    """

    def __init__(self, args, returncode, stdout, stderr):
        self.args_run = list(args)
        self.returncode = returncode
        self.stdout = stdout
        self.stderr = stderr
        reason = "\n".join(_reason(stderr or stdout or ""))
        super().__init__(
            f"srtc exited with status {returncode}\n"
            f"  command: {' '.join(str(a) for a in args)}\n{reason}"
        )


class GeometryError(SrtcError):
    """A geometry cannot be written as a deck, or was built inconsistently."""


class UnknownMaterial(SrtcError):
    """A material name or id is not in the engine's catalogue."""


class MissingLibraryMaterial(SrtcError):
    """A material is in the catalogue but not in the physics library."""
