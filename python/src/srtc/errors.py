"""Exceptions and warnings raised by the package, and the code each carries.

Every error and warning has a stable code such as ``SRTC-MAT-001``. ``CODES``
lists them all with what they mean and what to do; ``docs/python/errors.md``
is generated from it, and ``python -m srtc errors [CODE]`` prints it.
"""

from __future__ import annotations

import json
import os
import sys
import warnings
from typing import NamedTuple


class Code(NamedTuple):
    """One entry of :data:`CODES`."""

    title: str
    fix: str


#: Every code, what it means and what to do about it. A code is never reused
#: for something else; numbers from 101 are warnings (the run went ahead).
CODES: "dict[str, Code]" = {
    # -- the engine, the physics library, Docker ------------------------------
    "SRTC-ENG-001": Code("The srtc program was not found",
                         "Pass Engine(binary=...), set SRTC_BIN, or use Engine.docker(image=...) with the release bundle."),
    "SRTC-ENG-002": Code("Docker is not installed or not on PATH",
                         "Install Docker, or pass docker= with the full path of the program."),
    "SRTC-ENG-003": Code("Docker could not start the SRTC image",
                         "Give the image with its version tag, as `docker image ls srtc-backend` lists it."),
    "SRTC-ENG-004": Code("The srtc program and this Python package are from different versions",
                         "Update whichever is older; compare srtc.__version__ with `srtc --version`."),
    "SRTC-ENG-005": Code("No physics library was found",
                         "Pass Engine(data_dir=...) or set SRTC_DATA_DIR to the directory holding multigroup_coupled.h5, "
                         "normally data/processed/jendl-5."),
    "SRTC-ENG-006": Code("The engine stopped with an error",
                         "Read the engine's message above. Pass workdir= to keep the input files and rerun command.txt by hand."),
    "SRTC-ENG-007": Code("The physics library was built by a different version of SRTC",
                         "Install the library that belongs to this version (scripts/refresh_physics_data.sh in a checkout). "
                         "Do not pass allow_stale_data to get past this unless you accept results from old data."),
    "SRTC-ENG-008": Code("The engine was killed before it finished",
                         "This is usually lack of memory. Use fewer jobs (Engine(jobs=...)), or run fewer things at once."),
    "SRTC-ENG-009": Code("Not possible with a Docker engine",
                         "Do this step with an engine from a source checkout."),
    "SRTC-ENG-010": Code("The srtc-cad program was not found",
                         "Pass cad_binary=... or set SRTC_CAD_BIN. It is built from source; the CAD section of docs/python/guide.md says how."),
    "SRTC-ENG-011": Code("The directory is in use for something other than a physics library",
                         "Give an empty or new directory."),
    # -- geometry and detectors -----------------------------------------------
    "SRTC-GEO-001": Code("A position or direction is not three numbers",
                         "Give x, y, z as numbers in cm, e.g. (0, 0, 2.5)."),
    "SRTC-GEO-002": Code("A shape has an impossible size",
                         "Give lengths in cm, greater than zero."),
    "SRTC-GEO-003": Code("The wrong kind of object was given as a geometry or shape",
                         "A geometry is a Geometry, an Assembly, a DeckGeometry or a path to a deck; "
                         "a shape is a Sphere, Box, Cylinder or OrientedBox."),
    "SRTC-GEO-004": Code("A name is already used, or has no usable characters",
                         "Give each body and each detector its own name, with letters or digits in it."),
    "SRTC-GEO-005": Code("No such body in this geometry",
                         "Use the Body that add() returned, or a name from [b.name for b in geo.bodies]."),
    "SRTC-GEO-006": Code("The geometry is empty",
                         "Add at least one body with geo.add(shape, material)."),
    "SRTC-GEO-007": Code("There is no point detector to compute a dose at",
                         "Place one with geo.add_detector((x, y, z))."),
    "SRTC-GEO-008": Code("A forward run has no volume to score in",
                         "Call geo.add_volume_detector(body), or pass mesh_tallies=[srtc.MeshTally(...)]."),
    "SRTC-GEO-009": Code("The world sphere does not enclose the whole model",
                         "Leave geometry.world unset, or give it a larger radius."),
    "SRTC-GEO-010": Code("A set of detector positions cannot be made from these arguments",
                         "Check spacing, shape and counts: all must be positive, and spacing= and shape= exclude each other."),
    "SRTC-GEO-101": Code("A detector lies outside every body",
                         "Check the position and its unit (cm). If the detector is meant to be unshielded, ignore this."),
    "SRTC-GEO-102": Code("Parts of the model are void and shield nothing",
                         "Give them a material, or ignore this if they are meant to be empty."),
    # -- materials -------------------------------------------------------------
    "SRTC-MAT-001": Code("Unknown material",
                         "Search the catalogue with engine.materials.search(\"text\"); do not guess a name."),
    "SRTC-MAT-002": Code("The material is known, but the physics library has no data for it",
                         "Choose a material that is in the library, or add this one with engine.build_materials([...]). "
                         "That changes the library and needs the raw nuclear data."),
    "SRTC-MAT-003": Code("A custom material is not defined correctly",
                         "Give a name, a density in g/cm3, and the composition as weight={\"Al\": 1.0} or atoms={\"Si\": 1, \"O\": 2}."),
    "SRTC-MAT-004": Code("The material name is already taken",
                         "Give the new material another name."),
    "SRTC-MAT-005": Code("The library's custom materials could not be read or built",
                         "Check the files in the library's custom_materials directory, and the engine's output."),
    # -- sources ----------------------------------------------------------------
    "SRTC-SRC-001": Code("A file was not found",
                         "Check the path. A relative path is taken from the directory the script is started in."),
    "SRTC-SRC-002": Code("A file holds no usable numbers",
                         "A spectrum file is two columns, energy [MeV] and differential flux, or an IRENE export."),
    "SRTC-SRC-003": Code("A spectrum's values are not usable",
                         "Give two or more points with positive energy [MeV] and flux, none negative or nan, and no energy twice."),
    "SRTC-SRC-004": Code("Unknown particle",
                         "Use proton, electron, neutron or photon."),
    "SRTC-SRC-005": Code("A spectrum does not say which particle it is",
                         "Pass {\"proton\": spectrum}, or make it with Spectrum(..., particle=\"proton\")."),
    "SRTC-SRC-006": Code("The source is missing or is the wrong kind of object",
                         "Give spectra as {\"proton\": spectrum_or_path}; forward() takes a Beam, a PointSource or an Environment."),
    "SRTC-SRC-007": Code("The region the environment fills is not known",
                         "Pass Environment(..., region_id=...) when the geometry is a deck file."),
    # -- run arguments -----------------------------------------------------------
    "SRTC-RUN-001": Code("An argument is not a number, or is out of range",
                         "Give a number in the range the message names."),
    "SRTC-RUN-002": Code("An argument is not one of the allowed choices",
                         "Use one of the choices the message lists."),
    "SRTC-RUN-003": Code("Two arguments exclude each other, or one of them is missing",
                         "Give exactly the arguments the message names."),
    "SRTC-RUN-004": Code("Unknown engine setting in config=",
                         "The engine refuses a setting it does not know, so the run was not started. "
                         "Correct the name, or take the setting out."),
    "SRTC-RUN-005": Code("The dose-depth curve cannot be used",
                         "Pass curve= the result of dose_depth_curve(), or a path to a curve file it wrote."),
    "SRTC-RUN-006": Code("A value cannot be written to the engine's input file",
                         "Use plain numbers, text, lists and dictionaries in config=."),
    "SRTC-RUN-101": Code("The engine attached a warning to the result",
                         "Read the message; it says what the result leaves out."),
    "SRTC-RUN-102": Code("The dose-depth curve does not cover every path through the model",
                         "Make the curve over the range of depths the message gives."),
    # -- CAD ----------------------------------------------------------------------
    "SRTC-CAD-001": Code("The CAD file was not found",
                         "Check the path to the STEP or IGES file."),
    "SRTC-CAD-002": Code("The directory is not a converted CAD model",
                         "Convert the CAD file first with Assembly.import_cad(path)."),
    "SRTC-CAD-003": Code("The CAD file could not be converted",
                         "Read srtc-cad's message above; export the model again if the file is damaged."),
    "SRTC-CAD-004": Code("A part name matches no part, or more than one",
                         "List the parts with asm.parts_table() or asm.tree_text(), and use a name or id from there."),
    "SRTC-CAD-005": Code("Some parts have no material",
                         "Set each one with asm.set_material(part, material). asm.set_material(\"*\", ...) sets a default; "
                         "None makes a part void."),
    "SRTC-CAD-006": Code("The model has no geometry that can be transported",
                         "See asm.problems() for the parts that failed to convert."),
    "SRTC-CAD-007": Code("The path of the converted model contains a space or '$'",
                         "Move it to a path without them."),
    # -- results ---------------------------------------------------------------------
    "SRTC-RES-001": Code("The result has nothing by that name",
                         "Use one of the names the message lists."),
    "SRTC-RES-002": Code("Unknown unit or method",
                         "Use one of the choices the message lists."),
    "SRTC-RES-003": Code("These results cannot be combined",
                         "Combine two or more runs with the same detectors, sources and settings."),
    "SRTC-RES-004": Code("The run did not compute this",
                         "Run again with the option the message names."),
    "SRTC-RES-005": Code("The result file is not one this package can read",
                         "Check the path, and that the engine and this package are from the same version."),
    "SRTC-RES-006": Code("An optional Python package is missing",
                         "Install it with the command the message gives."),
    "SRTC-RES-007": Code("The points or values do not make a dose map",
                         "A map needs detectors on a flat grid, for example from srtc.points.grid, with one value each."),
    "SRTC-RES-008": Code("A response function is not defined correctly",
                         "Give a function per particle, or a table with matching energy and value columns."),
    # -- studies -----------------------------------------------------------------------
    "SRTC-STU-001": Code("The study is not defined correctly",
                         "Check the argument the message names."),
    "SRTC-STU-002": Code("The study file cannot be read",
                         "Check that the file was written by Study.save()."),
    "SRTC-STU-003": Code("This physics library numbers the study's custom materials differently",
                         "Edit the material numbers in the deck's cells to match."),
    "SRTC-STU-101": Code("The viewer does not know this study's custom materials",
                         "Create them in the viewer first, and check that the ids match."),
    "SRTC-STU-102": Code("The viewer cannot show one of the spectra",
                         "Add that source another way; it is left out of the viewer's files."),
}

#: Errors whose message already lists what is allowed; ``str`` leaves the fix out.
_SAID_IN_MESSAGE = frozenset({"SRTC-RUN-001", "SRTC-RUN-002", "SRTC-RUN-003", "SRTC-RES-001", "SRTC-RES-002"})

_PACKAGE = os.path.dirname(os.path.abspath(__file__)) + os.sep


def _caller() -> "tuple[str, int, int] | None":
    """``(file, line, depth)`` of the innermost frame outside this package:
    the line of the user's script that led here."""
    frame, depth = sys._getframe(1), 1
    while frame is not None:
        name = frame.f_code.co_filename
        # A dataclass's generated __init__ and `python -m` are not the script.
        generated = name == "<string>" and frame.f_code.co_name == "__init__" or name.startswith("<frozen")
        if not generated and not os.path.abspath(name).startswith(_PACKAGE):
            if "concurrent" + os.sep + "futures" in name or name.endswith("threading.py"):
                return None  # a worker thread: no script line leads here
            return name, frame.f_lineno, depth
        frame, depth = frame.f_back, depth + 1
    return None


class SrtcError(Exception):
    """Base class for every error this package raises.

    ``str(err)`` is the whole story: the code, what is wrong, the line of your
    script, and what to do. The same as fields: ``code`` (``"SRTC-MAT-001"``,
    see :data:`srtc.CODES`), ``message``, ``hint``, ``argument`` and ``value``
    (the argument at fault and what it was, where one is), ``file`` and
    ``line``. :meth:`as_dict` and :meth:`to_json` give them together.
    """

    def __init__(self, message: str = "", *, code: "str | None" = None, hint: "str | None" = None,
                 argument: "str | None" = None, value=None):
        super().__init__(message)
        self.message = str(message)
        self.code = code
        self.hint = hint or (CODES[code].fix if code in CODES else None)
        self.argument = argument
        self.value = value
        where = _caller()
        self.file, self.line = where[:2] if where else (None, None)

    def __str__(self) -> str:
        head, _, rest = self.message.partition("\n")
        text = f"{self.code}: {head}" if self.code else head
        if self.file:
            text += f" ({os.path.basename(self.file)}, line {self.line})"
        if rest:
            text += "\n" + rest
        if self.hint and self.code not in _SAID_IN_MESSAGE:
            text += f"\n  Fix: {self.hint}"
        return text

    def as_dict(self) -> dict:
        """The error as plain values."""
        value = self.value
        if not isinstance(value, (str, int, float, bool, type(None))):
            value = repr(value)
        return {"code": self.code, "type": type(self).__name__, "message": self.message, "hint": self.hint,
                "argument": self.argument, "value": value, "file": self.file, "line": self.line}

    def to_json(self) -> str:
        """The error as one line of JSON, for a program or an agent to read."""
        return json.dumps(self.as_dict(), ensure_ascii=False)


class SrtcWarning(UserWarning):
    """A caveat about a result, raised as a Python warning. It has a ``code``
    and a ``hint`` like an error; the run went ahead."""

    def __init__(self, message: str = "", *, code: "str | None" = None):
        super().__init__(message)
        self.message = str(message)
        self.code = code
        self.hint = CODES[code].fix if code in CODES else None

    def __str__(self) -> str:
        return f"{self.code}: {self.message}" if self.code else self.message


def warn(message: str, code: str) -> None:
    """Warn at the line of the user's script that led here."""
    where = _caller()
    # _caller counts from this function's frame, warnings.warn's stacklevel too.
    warnings.warn(SrtcWarning(message, code=code), stacklevel=where[2] if where else 2)


class InputError(SrtcError, ValueError):
    """An argument has a value that cannot be used."""


class MissingFile(SrtcError, FileNotFoundError):
    """A file the script names does not exist."""


class UnknownName(SrtcError, KeyError):
    """A result has no column or layer of that name."""


class EngineNotFound(SrtcError):
    """No usable ``srtc`` program, image or physics library could be located."""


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


#: What the engine prints when it refuses a library of another version.
STALE_LIBRARY_TEXT = "--allow-stale-data"


class EngineError(SrtcError):
    """The engine ran and exited with an error.

    ``stderr`` and ``stdout`` hold what it printed; ``args_run`` the command
    line and ``returncode`` the exit status.
    """

    def __init__(self, args, returncode, stdout, stderr):
        self.args_run = list(args)
        self.returncode = returncode
        self.stdout = stdout
        self.stderr = stderr
        reason = "\n".join(_reason(stderr or stdout or ""))
        # Killed by a signal: negative here, 128 + 9 through docker or a shell.
        killed = returncode < 0 or returncode == 137
        code = ("SRTC-ENG-008" if killed
                else "SRTC-ENG-005" if "no physics library at" in reason
                else "SRTC-ENG-007" if STALE_LIBRARY_TEXT in reason
                else "SRTC-ENG-006")
        super().__init__(
            f"srtc exited with status {returncode}\n"
            f"  command: {' '.join(str(a) for a in args)}\n{reason}",
            code=code,
        )

    def __reduce__(self):
        return type(self), (self.args_run, self.returncode, self.stdout, self.stderr)


class GeometryError(SrtcError):
    """A geometry cannot be written as a deck, or was built inconsistently."""


class UnknownMaterial(SrtcError):
    """A material name or id is not in the engine's catalogue."""


class MissingLibraryMaterial(SrtcError):
    """A material is in the catalogue but not in the physics library."""
