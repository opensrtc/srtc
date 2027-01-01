"""The viewer's script console asks Python to describe this package for its
editor (crates/viewer-server/src/script_api.py). Run that on the real package:
the description must cover what the documentation names and stay in the shape
the editor reads."""

import json
import os
import subprocess
import sys
from pathlib import Path

import srtc

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "crates" / "viewer-server" / "src" / "script_api.py"


def describe():
    env = dict(os.environ, PYTHONPATH=str(ROOT / "python" / "src"))
    # As the server runs it: the text handed to `python -c`.
    done = subprocess.run([sys.executable, "-c", SCRIPT.read_text()], capture_output=True, text=True, env=env, timeout=60)
    assert done.returncode == 0, done.stderr
    return json.loads(done.stdout)


def test_every_public_name_is_described():
    api = describe()
    assert api["version"] == srtc.__version__
    missing = [n for n in srtc.__all__ if n not in api["members"]]
    assert not missing
    for name, entry in api["members"].items():
        assert entry["kind"] in {"class", "function", "module", "variable"}, name
        assert isinstance(entry["sig"], str) and isinstance(entry["doc"], str), name


def test_calls_carry_what_the_editor_infers_types_from():
    members = describe()["members"]
    assert members["adjoint"]["returns"] == "AdjointResult"
    geometry = members["Geometry"]["members"]
    assert geometry["add"]["returns"] == "Body"
    assert geometry["add_detector"]["returns"] == "PointDetector"
    assert "bodies" in geometry, "attributes set in __init__ are listed"
    assert members["DeckGeometry"]["members"]["from_file"]["returns"] == "DeckGeometry"
    assert "dose" in members["AdjointResult"]["members"]
    assert members["points"]["members"]["grid"]["kind"] == "function"
    sig = members["adjoint"]["sig"]
    assert "histories: int" in sig and "self" not in sig and "'int'" not in sig
