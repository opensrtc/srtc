"""Shared fixtures. Tests marked ``engine`` need the srtc binary and a physics
library; they are skipped when neither can be found, unless SRTC_REQUIRE_ENGINE=1
(CI), which turns a missing engine into a failure instead of a silent skip."""

import os

import pytest

import srtc
from srtc.materials import Material, Materials


@pytest.fixture
def catalogue():
    """A small stand-in for the engine's material catalogue."""
    mats = [
        Material(88, "Silicon", "silicon", 2.33),
        Material(182, "Aluminum", "aluminum", 2.6989),
        Material(269, "Tungsten", "tungsten", 19.3),
        Material(271, "Iron", "iron", 7.874),
        Material(300, "Not In Library", "not_in_library", 1.0),
    ]
    aliases = {"si": 88, "silicon": 88, "al": 182, "aluminum": 182, "aluminium": 182,
               "w": 269, "tungsten": 269, "fe": 271, "iron": 271, "not_in_library": 300}
    return Materials(mats, aliases, library_ids=[88, 182, 269, 271])


@pytest.fixture(scope="session")
def engine():
    try:
        eng = srtc.Engine()
        eng.info()
        if eng.data_dir is None:
            raise srtc.EngineNotFound("no physics library")
    except srtc.SrtcError as err:
        if os.environ.get("SRTC_REQUIRE_ENGINE") == "1":
            raise
        pytest.skip(f"no engine: {err}")
    return eng
