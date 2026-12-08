"""The documentation must stay true: the reference is regenerated and compared,
and every example script is run against the engine."""

import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = sorted((ROOT / "examples" / "python").glob("[0-9]*.py"))


def test_reference_is_current():
    tool = ROOT / "python" / "tools" / "make_reference.py"
    done = subprocess.run([sys.executable, str(tool), "--check"], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr


def test_every_public_name_has_a_docstring():
    import srtc

    undocumented = [n for n in srtc.__all__ if not (getattr(srtc, n).__doc__ or "").strip()]
    assert undocumented == []


def test_examples_exist():
    assert len(EXAMPLES) >= 5


@pytest.mark.engine
@pytest.mark.parametrize("script", EXAMPLES, ids=lambda p: p.stem)
def test_example_runs(script, engine, tmp_path):
    env = dict(os.environ, SRTC_EXAMPLE_HISTORIES="500", SRTC_EXAMPLE_OUT=str(tmp_path),
               SRTC_BIN=str(engine.binary), SRTC_DATA_DIR=str(engine.data_dir))
    done = subprocess.run([sys.executable, str(script)], cwd=script.parent, env=env,
                          capture_output=True, text=True, timeout=900)
    assert done.returncode == 0, done.stderr[-2000:]
    assert done.stdout.strip()
