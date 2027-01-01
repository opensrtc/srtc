"""Error codes: every error has one, the documentation lists it, and the
mistakes people make are caught before the engine starts."""

import ast
import json
import os
import pickle
import re
import subprocess
import sys
import warnings
from pathlib import Path

import pytest

import srtc
from srtc import _check
from srtc.errors import CODES, STALE_LIBRARY_TEXT, warn

ROOT = Path(__file__).resolve().parents[2]
PACKAGE = ROOT / "python" / "src" / "srtc"
#: EngineError chooses its own code from what the engine printed.
CHOSEN_BY_ENGINE_ERROR = {"SRTC-ENG-005", "SRTC-ENG-006", "SRTC-ENG-007", "SRTC-ENG-008"}


def raised():
    """``(where, name, code)`` for every ``raise X(...)`` and ``warn(...)``."""
    for path in sorted(PACKAGE.glob("*.py")):
        for node in ast.walk(ast.parse(path.read_text())):
            call = node.exc if isinstance(node, ast.Raise) else node if isinstance(node, ast.Call) else None
            name = getattr(getattr(call, "func", None), "id", None)
            if name is None or (name != "warn" and not isinstance(node, ast.Raise)):
                continue
            code = next((k.value for k in call.keywords if k.arg == "code"), None)
            if name == "warn":
                code = call.args[1]
            yield f"{path.name}:{node.lineno}", name, getattr(code, "value", None)


def test_every_error_and_warning_has_a_documented_code():
    exempt = {"EngineError", "NotImplementedError"}
    bad = [(where, name) for where, name, code in raised() if name not in exempt and code not in CODES]
    assert bad == []


def test_only_the_packages_own_errors_are_raised():
    foreign = {name for _w, name, _c in raised() if name != "warn" and not hasattr(srtc, name)}
    assert foreign <= {"NotImplementedError"}


def test_every_code_is_used():
    assert set(CODES) - {code for _w, _n, code in raised()} - CHOSEN_BY_ENGINE_ERROR == set()


def test_codes_are_well_formed():
    for code, entry in CODES.items():
        assert re.fullmatch(r"SRTC-[A-Z]{3}-\d{3}", code)
        assert entry.title and not entry.title.endswith(".") and entry.fix.endswith((".", "}.")), code
    warned = {code for _w, name, code in raised() if name == "warn"}
    assert warned == {c for c in CODES if int(c[-3:]) > 100}


def shell(thickness=0.2, material="aluminum"):
    geo = srtc.Geometry()
    geo.add_shell(inner_radius=5.0, thickness=thickness, material=material)
    return geo


PROTONS = srtc.Spectrum([1.0, 10.0, 100.0], [1e6, 1e4, 1e2], "proton")

MISTAKES = {
    "negative thickness": (lambda: shell(-1), "SRTC-GEO-002"),
    "radius as text": (lambda: srtc.Sphere("big"), "SRTC-RUN-001"),
    "position as text": (lambda: shell().add_detector("0,0,0"), "SRTC-GEO-001"),
    "two coordinates": (lambda: shell().add_detector((0, 0)), "SRTC-GEO-001"),
    "points as text": (lambda: shell().locate("here"), "SRTC-GEO-001"),
    "unknown body": (lambda: shell().body("wall"), "SRTC-GEO-005"),
    "no such spectrum file": (lambda: srtc.Spectrum.from_file("nope.csv", "proton"), "SRTC-SRC-001"),
    "a directory as spectrum": (lambda: srtc.Spectrum.from_file(ROOT, "proton"), "SRTC-SRC-001"),
    "flux as text": (lambda: srtc.Spectrum([1, 2], ["a", "b"]), "SRTC-SRC-003"),
    "a flux of nan": (lambda: srtc.Spectrum([1, 2, 3], [1, float("nan"), 1]), "SRTC-SRC-003"),
    "a negative flux": (lambda: srtc.Spectrum([1, 2, 3], [1, -1, 1]), "SRTC-SRC-003"),
    "unknown particle": (lambda: srtc.Spectrum([1, 2], [1, 1], "protn"), "SRTC-SRC-004"),
    "no such deck": (lambda: srtc.DeckGeometry.from_file("nope.mcnp"), "SRTC-SRC-001"),
    "no histories": (lambda: srtc.adjoint(shell(), [PROTONS], histories=0), "SRTC-RUN-001"),
    "histories as text": (lambda: srtc.adjoint(shell(), [PROTONS], histories="many"), "SRTC-RUN-001"),
    "part of a history": (lambda: srtc.adjoint(shell(), [PROTONS], histories=10.5), "SRTC-RUN-001"),
    "negative seed": (lambda: srtc.forward(shell(), srtc.Environment(PROTONS), seed=-1), "SRTC-RUN-001"),
    "unknown sampling": (lambda: srtc.adjoint(shell(), [PROTONS], sampling="fixed"), "SRTC-RUN-002"),
    "misspelt setting": (lambda: srtc.adjoint(shell(), [PROTONS], config={"weigth": {}}), "SRTC-RUN-004"),
    "setting in the wrong table": (lambda: srtc.adjoint(shell(), [PROTONS], config={"ww_lo": 1}), "SRTC-RUN-004"),
    "spectrum as a forward source": (lambda: srtc.forward(shell(), PROTONS), "SRTC-SRC-006"),
    "zero jobs": (lambda: srtc.Engine(sys.executable, jobs=0), "SRTC-RUN-001"),
    "missing column": (lambda: srtc.TableResult({"a": [1]})["b"], "SRTC-RES-001"),
}


@pytest.mark.parametrize("mistake", MISTAKES, ids=lambda m: m.replace(" ", "-"))
def test_a_mistake_is_reported_with_its_code_and_line(mistake):
    make, code = MISTAKES[mistake]
    with pytest.raises(srtc.SrtcError) as caught:
        make()
    err = caught.value
    assert err.code == code
    assert Path(err.file) == Path(__file__)
    # The line of the lambda, or the one in `shell` that passes the bad thickness on.
    call_in_shell = shell.__code__.co_firstlineno + 2
    assert err.line == (call_in_shell if mistake == "negative thickness" else make.__code__.co_firstlineno)
    assert str(err).startswith(code) and "test_errors.py, line" in str(err)


def test_errors_carry_the_argument_and_what_to_do():
    with pytest.raises(srtc.InputError) as caught:
        srtc.adjoint(shell(), [PROTONS], histories=0)
    fields = json.loads(caught.value.to_json())
    assert (fields["argument"], fields["value"], fields["type"]) == ("histories", 0, "InputError")
    assert fields["hint"] and fields["line"] == caught.value.line


def test_close_names_are_suggested(catalogue):
    with pytest.raises(srtc.UnknownMaterial, match="did you mean: aluminum"):
        catalogue.resolve("alumnium")
    with pytest.raises(srtc.SrtcError, match="did you mean 'proton'"):
        srtc.Spectrum([1, 2], [1, 1], "protn")
    with pytest.raises(srtc.InputError, match="did you mean 'weight'"):
        _check.config({"weigth": {}})
    with pytest.raises(srtc.InputError, match="belongs in config={'weight'"):
        _check.config({"ww_lo": 0.5})


def test_numbers_that_worked_before_still_do():
    assert _check.count(1e5, "n") == 100000
    assert _check.count("500", "n") == 500
    assert _check.count(2**60 + 1, "n") == 2**60 + 1
    assert _check.numbers(2, "depths") == [2.0]
    np = pytest.importorskip("numpy")
    assert _check.count(np.int64(7), "n") == 7
    assert _check.numbers(np.array([1.0, 2.0]), "depths") == [1.0, 2.0]


def test_code_that_caught_pythons_own_errors_still_does():
    with pytest.raises(FileNotFoundError):
        srtc.Spectrum.from_file("nope.csv", "proton")
    with pytest.raises(KeyError):
        srtc.TableResult({"a": [1]})["b"]
    with pytest.raises(ValueError):
        srtc.adjoint(shell(), [PROTONS], histories="many")
    plain = srtc.SrtcError("just a message")
    assert plain.code is None and "just a message" in str(plain)


@pytest.mark.parametrize("make", [
    lambda: srtc.InputError("m", code="SRTC-RUN-001", argument="a", value=3),
    lambda: srtc.MissingFile("m", code="SRTC-SRC-001"),
    lambda: srtc.EngineError(["srtc", "x"], 2, "", "Error: no"),
])
def test_errors_survive_a_worker_process(make):
    err = make()
    back = pickle.loads(pickle.dumps(err))
    assert (type(back), back.code, back.message) == (type(err), err.code, err.message)


@pytest.mark.parametrize("status, stderr, code", [
    (1, "Error: something", "SRTC-ENG-006"),
    (1, "Error: old library\nor pass --allow-stale-data to transport against it anyway.", "SRTC-ENG-007"),
    (1, "Error: no physics library at x: y not found.", "SRTC-ENG-005"),
    (-9, "", "SRTC-ENG-008"),
    (137, "", "SRTC-ENG-008"),
])
def test_engine_failures_are_told_apart(status, stderr, code):
    assert srtc.EngineError(["srtc"], status, "", stderr).code == code


def test_the_engine_still_prints_what_the_codes_look_for():
    assert STALE_LIBRARY_TEXT in (ROOT / "src" / "provenance.rs").read_text()
    assert "no physics library at" in (ROOT / "src" / "main.rs").read_text()


def test_config_keys_match_the_engine():
    config = (ROOT / "src" / "mc3d" / "config.rs").read_text()
    mesh = (ROOT / "src" / "mc3d" / "mesh_tally.rs").read_text()

    def fields(source, name):
        body = re.search(rf"struct {name} \{{(.*?)^\}}", source, re.S | re.M).group(1)
        assert "serde(rename" not in body and "serde(alias" not in body
        return set(re.findall(r"^\s*(?:pub )?(\w+):", body, re.M))

    for table, struct in {"": "RawConfig", "weight": "WeightConfig", "workflow_params": "RawWorkflowParams",
                          "forward_source": "RawForwardSource", "charging": "ChargingConfig",
                          "displacement_damage": "DisplacementDamageConfig"}.items():
        assert _check.CONFIG_KEYS[table] == fields(config, struct), table
    assert _check.CONFIG_KEYS["mesh_tally"] == fields(mesh, "MeshTallySpec")


def test_a_warning_names_its_code_and_the_scripts_line():
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        warn("careful", "SRTC-GEO-101")
    assert str(seen[0].message) == "SRTC-GEO-101: careful"
    assert seen[0].category is srtc.SrtcWarning and Path(seen[0].filename) == Path(__file__)


def helper(*args, **env):
    return subprocess.run([sys.executable, "-m", "srtc", *args], capture_output=True, text=True,
                          env={**os.environ, "PYTHONPATH": str(PACKAGE.parent), **env})


def test_the_command_line_help():
    assert helper("guide").stdout.startswith("# SRTC for AI agents")
    assert "Unknown material" in helper("errors", "srtc-mat-001").stdout
    assert json.loads(helper("errors", "--json").stdout).keys() == CODES.keys()
    assert helper("errors", "SRTC-XXX-999").returncode == 1
    done = helper("check", "--json", SRTC_BIN="", PATH="", SRTC_DOCKER_IMAGE="some:image")
    assert done.returncode == 1
    assert json.loads(done.stdout)["error"]["code"] == "SRTC-ENG-002"


@pytest.mark.engine
def test_check_passes_on_a_working_installation(engine):
    done = helper("check", "--json", SRTC_BIN=str(engine.binary), SRTC_DATA_DIR=str(engine.data_dir))
    assert done.returncode == 0, done.stdout + done.stderr
    assert json.loads(done.stdout)["materials_ready"] > 0


@pytest.mark.engine
def test_a_detector_outside_the_model_warns(engine):
    geo = shell()
    geo.add_detector((0, 0, 0), name="centre")
    geo.add_detector((500, 0, 0), name="far")
    with pytest.warns(srtc.SrtcWarning, match=r"1 detector\(s\) lie outside.*far"):
        srtc.adjoint(geo, [PROTONS], histories=50, engine=engine)


@pytest.mark.engine
def test_the_guides_scripts_run(engine, tmp_path):
    scripts = re.findall(r"```python\n(.*?)```", (PACKAGE / "GUIDE.md").read_text(), re.S)
    assert len(scripts) == 3
    for text in scripts:
        done = subprocess.run([sys.executable, "-W", "ignore", "-c", text], cwd=tmp_path, capture_output=True, text=True,
                              env={**os.environ, "PYTHONPATH": str(PACKAGE.parent), "SRTC_BIN": str(engine.binary),
                                   "SRTC_DATA_DIR": str(engine.data_dir)})
        assert done.returncode == 0, done.stderr[-2000:]
        assert done.stdout.strip()
