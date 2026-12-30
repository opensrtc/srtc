"""``python -m srtc``: help for whoever (or whatever) is writing the script.

    python -m srtc guide            the short guide to the package
    python -m srtc check            is the installation usable? (--json)
    python -m srtc errors           every error code (--json)
    python -m srtc errors CODE      one code
"""

from __future__ import annotations

import argparse
import json
import sys
from importlib import resources

from . import __version__
from .engine import default_engine
from .errors import CODES, SrtcError


def _check(as_json: bool) -> int:
    report: dict = {"ok": False, "package": __version__}
    try:
        engine = default_engine()
        report["engine"] = repr(engine)
        report["engine_version"] = engine.version
        report["library"] = str(engine.require_data_dir())
        materials = engine.materials
        ready = [m.slug for m in materials if materials.in_library(m)]
        report["materials_ready"] = len(ready)
        report["materials_known"] = len(materials)
        if not ready:
            raise SrtcError(f"no physics library at {report['library']}", code="SRTC-ENG-005")
        report["ok"] = True
    except SrtcError as err:
        report["error"] = err.as_dict()
        if not as_json:
            print(err, file=sys.stderr)
    if as_json:
        print(json.dumps(report))
    elif report["ok"]:
        print(f"SRTC is ready.\n  package    {report['package']}\n  engine     {report['engine_version']}  "
              f"{report['engine']}\n  library    {report['library']}\n  materials  {report['materials_ready']} ready to "
              f"run in 3D, of {report['materials_known']} known")
    return 0 if report["ok"] else 1


def _errors(code: "str | None", as_json: bool) -> int:
    wanted = CODES
    if code is not None:
        code = code.upper()
        if code not in CODES:
            print(f"no such code: {code}. `python -m srtc errors` lists them.", file=sys.stderr)
            return 1
        wanted = {code: CODES[code]}
    if as_json:
        print(json.dumps({k: c._asdict() for k, c in wanted.items()}))
    else:
        for k, c in wanted.items():
            print(f"{k}  {c.title}\n    {c.fix}")
    return 0


def main(argv: "list[str] | None" = None) -> int:
    parser = argparse.ArgumentParser(prog="python -m srtc", description="Help for scripting SRTC from Python.")
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("guide", help="print the short guide to the package")
    check = commands.add_parser("check", help="test the installation")
    check.add_argument("--json", action="store_true", help="print one line of JSON")
    errors = commands.add_parser("errors", help="explain the error codes")
    errors.add_argument("code", nargs="?", help="one code, e.g. SRTC-MAT-001")
    errors.add_argument("--json", action="store_true", help="print one line of JSON")
    args = parser.parse_args(argv)
    if args.command == "guide":
        print(resources.files("srtc").joinpath("GUIDE.md").read_text(encoding="utf-8"))
        return 0
    if args.command == "check":
        return _check(args.json)
    return _errors(args.code, args.json)


if __name__ == "__main__":
    sys.exit(main())
