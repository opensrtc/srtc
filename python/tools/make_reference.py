#!/usr/bin/env python3
"""Generate docs/python/reference.md from the package's docstrings, and
docs/python/errors.md from its table of error codes.

    python python/tools/make_reference.py           # rewrite the file
    python python/tools/make_reference.py --check   # exit 1 if it is out of date

The reference is generated so it cannot drift from the code; the test suite
runs the check.
"""

from __future__ import annotations

import inspect
import re
import sys
import textwrap
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "python" / "src"))

import srtc  # noqa: E402

TARGET = ROOT / "docs" / "python" / "reference.md"
ERRORS = ROOT / "docs" / "python" / "errors.md"

SECTIONS = [
    ("Engine", ["Engine", "default_engine", "set_default_engine", "CompletedRun", "Materials", "Material", "CustomMaterial"]),
    ("Geometry", ["Geometry", "DeckGeometry", "Sphere", "Box", "Cylinder", "OrientedBox", "Body",
                  "PointDetector", "VolumeDetector"]),
    ("CAD assemblies", ["Assembly", "Part", "Instance", "TreeNode"]),
    ("Detector positions (`srtc.points`)", ["points.grid", "points.line", "points.depths_below",
                                            "points.circle", "points.sphere_surface"]),
    ("Spectra", ["Spectrum"]),
    ("Running", ["adjoint", "forward", "Beam", "PointSource", "Environment", "MeshTally", "raytrace", "raytrace_detectors",
                 "dose_depth_curve", "run_deck", "cli"]),
    ("Results", ["AdjointResult", "ForwardResult", "ForwardDetector", "RaytraceResult", "TableResult", "DoseMap", "Groups"]),
    ("Responses", ["Response", "spectrum_weighted"]),
    ("Saving a study", ["Study"]),
    ("Sweeps", ["sweep", "replicate"]),
    ("Errors", ["SrtcError", "SrtcWarning", "EngineNotFound", "EngineTooOld", "EngineError", "GeometryError",
                "UnknownMaterial", "MissingLibraryMaterial", "CadImportError", "InputError", "MissingFile", "UnknownName"]),
]


def resolve(name: str):
    obj = srtc
    for part in name.split("."):
        obj = getattr(obj, part)
    return obj


def signature(obj, method: bool = False) -> str:
    try:
        sig = inspect.signature(obj)
    except (TypeError, ValueError):
        return "(...)"
    params = list(sig.parameters.values())
    if method and params and params[0].name in ("self", "cls"):
        params = params[1:]
    text = str(sig.replace(parameters=params))
    # Annotations are strings (postponed evaluation): drop the quotes.
    for _ in range(2):  # an annotation written as a string is quoted twice
        text = re.sub(
            r"""(['"])((?:(?!\1).)*)\1""",
            lambda m: m.group(2) if _is_annotation(m.group(2)) else m.group(0),
            text,
        )
    return text.replace("np.ndarray", "ndarray")


def _is_annotation(text: str) -> bool:
    """A quoted annotation, as opposed to a quoted default like 'rad'."""
    return bool(re.search(r"[A-Z|\[.]|^(int|str|bool|float|dict|list|tuple)$", text))


def prose(text: str) -> str:
    """Docstring markup -> Markdown."""
    text = re.sub(r":(?:class|meth|func|mod):`~?(?:srtc\.)?([^`]+)`", r"`\1`", text)
    return sections(text.replace("``", "`"))


def sections(text: str) -> str:
    """numpydoc sections ("Parameters" over a line of dashes) -> bold title and a
    list. Left alone, Markdown reads the dashes as a heading and runs the
    entries together."""
    lines, out, inside, i = text.split("\n"), [], False, 0
    while i < len(lines):
        line = lines[i]
        following = lines[i + 1] if i + 1 < len(lines) else ""
        if line and re.fullmatch(r"-{3,}", following):
            out += [f"**{line}**", ""]
            inside = True
            i += 2
        elif inside and line and not line[0].isspace() and following.startswith("    "):
            out.append(f"- `{line.rstrip(':')}`:")
            i += 1
        elif inside and line.startswith("    "):
            out.append(line[2:])
            i += 1
        else:
            out.append(line)
            i += 1
    return "\n".join(out)


def summary(obj) -> str:
    """The first sentence of a docstring, on one line, fit for a table cell."""
    first = " ".join(prose(inspect.getdoc(obj) or "").split("\n\n")[0].split())
    return re.split(r"(?<=[^.]\.)\s", first)[0].rstrip(":").replace("|", "\\|")


def methods(cls) -> list[str]:
    names = []
    for attr, value in cls.__dict__.items():
        fn = getattr(value, "__func__", None) or getattr(value, "fget", None) or value
        if not attr.startswith("_") and inspect.isfunction(fn) and doc(fn):
            names.append(attr)
    return names


def glance() -> list[str]:
    """Everything in the package, one line each."""
    out = ["## At a glance", ""]
    for title, names in SECTIONS:
        out += [f"**{title}**", "", "| Name | What it is | Methods and properties |", "|---|---|---|"]
        for name in names:
            obj = resolve(name)
            is_class = inspect.isclass(obj)
            members = ", ".join(f"`{m}`" for m in methods(obj)) if is_class else ""
            shown = name if is_class else f"srtc.{name}"
            # A class named like its section takes GitHub's "-1" anchor.
            clash = "-1" if any(anchor(shown) == anchor(t) for t, _ in SECTIONS) else ""
            out.append(f"| [`{shown}`](#{anchor(shown)}{clash}) | {summary(obj)} | {members} |")
        out.append("")
    return out


def doc(obj, indent: str = "") -> str:
    text = prose(inspect.getdoc(obj) or "")
    return textwrap.indent(text, indent) if text else ""


def render_callable(name: str, obj, level: str) -> list[str]:
    out = [f"{level} `{name}`", "", "```python", f"{name}{signature(obj)}", "```", ""]
    if doc(obj):
        out += [doc(obj), ""]
    return out


def render_class(name: str, cls) -> list[str]:
    out = [f"### `{name}`", ""]
    if cls.__init__ is not object.__init__ and not issubclass(cls, Exception):
        out += ["```python", f"{name}{signature(cls)}", "```", ""]
    if doc(cls):
        out += [doc(cls), ""]
    members = []
    for attr, value in cls.__dict__.items():
        if attr.startswith("_"):
            continue
        if isinstance(value, (staticmethod, classmethod)):
            members.append((attr, value.__func__, "method"))
        elif isinstance(value, property):
            members.append((attr, value.fget, "property"))
        elif inspect.isfunction(value):
            members.append((attr, value, "method"))
    for attr, fn, kind in members:
        text = doc(fn)
        if not text:
            continue
        if kind == "property":
            out += [f"**`{attr}`** (property)", ""]
        else:
            out += [f"**`{attr}{signature(fn, method=True)}`**", ""]
        out += ["\n".join(("> " + ln) if ln else ">" for ln in text.splitlines()), ""]
    return out


def build() -> str:
    lines = [
        "# Reference",
        "",
        "Every public class and function of the `srtc` package, generated from its",
        "docstrings by `python/tools/make_reference.py` — edit the docstrings, not this file.",
        "For how the pieces fit together, read the [guide](guide.md).",
        "",
        "- [At a glance](#at-a-glance)",
    ]
    for title, names in SECTIONS:
        lines += [f"- [{title}](#{anchor(title)})"]
    lines.append("")
    lines += glance()
    documented = set()
    for title, names in SECTIONS:
        lines += [f"## {title}", ""]
        for name in names:
            obj = resolve(name)
            documented.add(name.split(".")[-1] if name.startswith("points.") else name)
            if inspect.isclass(obj):
                lines += render_class(name, obj)
            else:
                lines += render_callable(f"srtc.{name}" if not name.startswith("points.") else f"srtc.{name}", obj, "###")
    missing = [n for n in srtc.__all__ if n not in documented and n not in ("points", "Shape", "CODES")]
    if missing:
        raise SystemExit(f"public names missing from the reference: {missing}")
    return "\n".join(lines).rstrip() + "\n"


AREAS = {"ENG": "The engine, the physics library and Docker", "GEO": "Geometry and detectors", "MAT": "Materials",
         "SRC": "Spectra and sources", "RUN": "Run arguments", "CAD": "CAD models", "RES": "Results",
         "STU": "Saved studies"}


def build_errors() -> str:
    lines = [
        "# Error codes",
        "",
        "Generated from `python/src/srtc/errors.py` by `python/tools/make_reference.py`; edit that file, not this one.",
        "",
        "Every error and warning of the `srtc` package has a code that keeps its meaning. The text",
        "gives the code, what is wrong, the line of your script, and what to do:",
        "",
        "```text",
        "SRTC-MAT-001: unknown material 'alumnium'; did you mean: aluminum? (study.py, line 12)",
        "  Fix: Search the catalogue with engine.materials.search(\"text\"); do not guess a name.",
        "```",
        "",
        "Numbers from 101 up are warnings: the run went ahead, and the message says what to check.",
        "`python -m srtc errors SRTC-MAT-001` prints an entry of this page.",
        "",
        "In a script:",
        "",
        "```python",
        "try:",
        "    run = srtc.adjoint(geo, sources)",
        "except srtc.SrtcError as err:",
        "    print(err.code, err.argument, err.value, err.line, err.hint)",
        "    print(err.to_json())        # the same as one line of JSON",
        "```",
        "",
        "An argument name that does not exist (`history=` for `histories=`) is reported by Python",
        "itself, as a `TypeError` without a code.",
        "",
    ]
    for area, title in AREAS.items():
        lines += [f"## {title}", "", "| Code | Meaning | What to do |", "|---|---|---|"]
        for code, entry in srtc.CODES.items():
            if code.split("-")[1] == area:
                lines.append(f"| `{code}` | {entry.title} | {entry.fix.replace('|', chr(92) + '|')} |")
        lines.append("")
    left = [c for c in srtc.CODES if c.split("-")[1] not in AREAS]
    if left:
        raise SystemExit(f"codes of an area missing from AREAS: {left}")
    return "\n".join(lines).rstrip() + "\n"


def anchor(title: str) -> str:
    keep = "".join(ch for ch in title.lower() if ch.isalnum() or ch in " -_")
    return keep.replace(" ", "-")


def main() -> int:
    for target, text in ((TARGET, build()), (ERRORS, build_errors())):
        if "--check" not in sys.argv:
            target.write_text(text)
            print("wrote", target)
        elif not target.is_file() or target.read_text() != text:
            print(f"{target} is out of date; run python/tools/make_reference.py", file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
