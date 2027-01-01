"""The package driven as a script drives it.

The first half needs no engine: ``RecordingEngine`` stands in for it, keeps
the input files and the command each function makes, and stops there. The
second half runs the calls no other test makes against the real engine."""

import inspect
import re
from pathlib import Path

import numpy as np
import pytest

import srtc
from srtc import points

try:
    import tomllib
except ImportError:                 # Python 3.10
    import tomli as tomllib

PROTONS = srtc.Spectrum([1.0, 10.0, 100.0], [1e6, 1e4, 1e2], "proton", label="AP9")
ELECTRONS = srtc.Spectrum([0.1, 1.0, 5.0], [1e9, 1e7, 1e5], "electron", label="AE9")


class Stop(Exception):
    """The engine would have run here."""


class RecordingEngine(srtc.Engine):
    def __init__(self, catalogue, library):
        super().__init__(binary=__file__, data_dir=library, jobs=3)
        self._materials = catalogue
        self._info = {"schema": "srtc.info/1", "srtc_version": "9.9.9", "srtc_commit": "abc",
                      "schemas": {"detector_report": "srtc.detector_report/1"}}
        self.commands = []

    def run(self, args, **kwargs):
        self.commands.append([str(a) for a in args])
        raise Stop


@pytest.fixture
def recorder(catalogue, tmp_path):
    return RecordingEngine(catalogue, tmp_path / "library")


@pytest.fixture
def inputs(recorder, tmp_path):
    """Call a run function; return its command and the files it wrote."""
    def call(fn, *args, **kwargs):
        folder = tmp_path / "run"
        with pytest.raises(Stop):
            fn(*args, engine=recorder, workdir=folder, **kwargs)
        return recorder.commands[-1], {p.name: p.read_text() for p in folder.iterdir()}
    return call


def box():
    geo = srtc.Geometry("box")
    geo.add(srtc.Box.centered((10, 10, 10)), "aluminum", name="walls")
    part = geo.add(srtc.Box.centered((2, 2, 2)), "silicon", name="part")
    geo.add_detector((0, 0, 0), name="centre")
    return geo, part


def option(command, name):
    return command[command.index(name) + 1]


# -- what each run function asks of the engine ---------------------------------


def test_adjoint_writes_what_it_was_asked(inputs):
    command, files = inputs(srtc.adjoint, box()[0], [PROTONS, ELECTRONS], histories=1e4, seed=7, neutrons=True,
                            detector_areal_g_cm2=0.0233, sampling="population", config={"weight": {"ww_lo": 0.25}})
    config = tomllib.loads(files["config.toml"])
    assert (config["mode"], config["n_histories"], config["seed"]) == ("adjoint", 10000, 7)
    assert config["source_sampling"] == "population"
    weight = config["weight"]
    assert (weight["adjoint_neutrons"], weight["detector_areal_g_cm2"], weight["ww_lo"]) == (True, 0.0233, 0.25)
    assert weight["region_importances"][-1] == 0.0            # nothing is tracked outside the world
    assert command[0] == "detector-report" and option(command, "--jobs") == "3"
    sources = [command[i + 1] for i, a in enumerate(command) if a == "--source"]
    assert sources == ["AP9:proton:source_1_proton.csv", "AE9:electron:source_2_electron.csv"]
    assert "centre" in files["geometry.mcnp"]
    np.testing.assert_allclose([float(v) for v in files["source_1_proton.csv"].splitlines()[-1].split(",")[4:]],
                               PROTONS.flux)


def test_adjoint_leaves_the_engines_defaults_alone(inputs):
    _command, files = inputs(srtc.adjoint, box()[0], {"proton": PROTONS})
    config = tomllib.loads(files["config.toml"])
    assert "source_sampling" not in config
    assert {"adjoint_neutrons", "detector_areal_g_cm2"}.isdisjoint(config["weight"])


def test_forward_writes_each_kind_of_source(inputs):
    geo, part = box()
    geo.add_volume_detector(part)
    mesh = srtc.MeshTally("map", (-5, -5, -5), (10, 10, 10), (5, 5, 1), score=("flux", "dose"), particles=("p",))
    beam = srtc.Beam("proton", 100, (0, 0, -20), (0, 0, 1), spread={"spatial_sigma_cm": 0.5})
    command, files = inputs(srtc.forward, geo, beam, histories=500, mesh_tallies=[mesh])
    config = tomllib.loads(files["config.toml"])
    assert command[0] == "mc3d" and config["mode"] == "forward"
    assert config["forward_source"] == {"kind": "pencil", "particle": "proton", "energy_mev": 100.0,
                                        "position": [0.0, 0.0, -20.0], "direction": [0.0, 0.0, 1.0],
                                        "spread": {"spatial_sigma_cm": 0.5}}
    assert config["mesh_tally"] == [{"name": "map", "origin": [-5.0] * 3, "size": [10.0] * 3, "bins": [5, 5, 1],
                                     "score": ["flux", "dose"], "particles": ["proton"]}]
    assert geo.world is None                                    # enlarged for the beam, then put back

    _c, files = inputs(srtc.forward, geo, srtc.PointSource("photon", 1.25, (0, 0, 0)))
    assert tomllib.loads(files["config.toml"])["forward_source"]["kind"] == "point"

    _c, files = inputs(srtc.forward, geo, srtc.Environment(PROTONS))
    source = tomllib.loads(files["config.toml"])["forward_source"]
    assert (source["kind"], source["particle"], source["fluence_file"]) == ("region", "proton", "source.csv")


def test_a_beam_refuses_an_unknown_spread(recorder):
    geo, part = box()
    geo.add_volume_detector(part)
    with pytest.raises(srtc.SrtcError, match="spatial_sigma_cm") as caught:
        srtc.forward(geo, srtc.Beam("proton", 60, (0, 0, -20), (0, 0, 1), spread={"sigma": 1}), engine=recorder)
    assert caught.value.code == "SRTC-RUN-002"


def test_transport_geometry_names_are_the_engines(inputs):
    from srtc.run import TRANSPORT_GEOMETRIES
    source = (Path(__file__).resolve().parents[2] / "src" / "io" / "mod.rs").read_text()
    body = re.search(r"impl std::str::FromStr for TransportGeometry \{(.*?)^\}", source, re.S | re.M)
    body = body or re.search(r"impl FromStr for TransportGeometry \{(.*?)^\}", source, re.S | re.M)
    accepted = body.group(1).split('"semi_infinite"')[0]
    assert set(re.findall(r'"([a-z0-9]\w+)"', accepted)) == set(TRANSPORT_GEOMETRIES)
    command, _files = inputs(srtc.dose_depth_curve, PROTONS, depths_mm=[1], transport_geometry="Spherical-4pi")
    assert option(command, "--transport-geometry") == "spherical_4pi"


def test_raytrace_writes_a_deck(inputs):
    command, files = inputs(srtc.raytrace, box()[0], [PROTONS], (0, 0, 0.5), n_azimuth=12, n_polar=6,
                            detector_material="si", detector_thickness_cm=0.02)
    deck = files["raytrace.deck"]
    assert command[0] == "raytrace"
    assert "DETECTOR MATERIAL=si THICKNESS_CM=0.02 X=0.0 Y=0.0 Z=0.5" in deck
    assert "N_AZIMUTH=12 N_POLAR=6" in deck and "SPECTRUM PARTICLE=PROTON FILE=source_1_proton.csv" in deck


def test_dose_depth_curve_writes_its_options(inputs):
    command, files = inputs(srtc.dose_depth_curve, [PROTONS, ELECTRONS], material="al", depths_mm=[1, 2.5], seed=3,
                            histories_per_bin=100, transport_geometry="spherical_4pi", detector_material="si",
                            spectra=True, damage_material="si", damage_thickness_um=50, fluence=True,
                            extra_args=["--quiet"])
    assert command[0] == "dose-depth-curve" and option(command, "--depths-mm") == "1,2.5"
    assert option(command, "--histories-per-bin") == "100" and option(command, "--rate") == "false"
    assert option(command, "--damage-thickness-um") == "50" and {"--spectra", "--quiet"} <= set(command)
    assert {"source_1_proton.csv", "source_2_electron.csv"} <= set(files)
    command, _files = inputs(srtc.dose_depth_curve, PROTONS, depths_g_cm2=np.array([0, 0.1, 1.0]))
    assert option(command, "--depths-g-cm2") == "0,0.1,1"        # 0 is the unshielded dose


@pytest.mark.parametrize("arguments, code", [
    ({}, "SRTC-RUN-003"),
    ({"depths_mm": [1], "depths_g_cm2": [1]}, "SRTC-RUN-003"),
    ({"depths_mm": []}, "SRTC-RUN-001"),
    ({"depths_mm": [1, -2]}, "SRTC-RUN-001"),
    ({"depths_mm": "1,2"}, "SRTC-RUN-001"),
    ({"depths_mm": [1], "material": "alumnium"}, "SRTC-MAT-001"),
    ({"depths_mm": [1], "histories_per_bin": 0}, "SRTC-RUN-001"),
    ({"depths_mm": [1], "transport_geometry": "sphere"}, "SRTC-RUN-002"),
])
def test_dose_depth_curve_refuses_bad_arguments(recorder, arguments, code):
    with pytest.raises(srtc.SrtcError) as caught:
        srtc.dose_depth_curve(PROTONS, engine=recorder, **arguments)
    assert caught.value.code == code and recorder.commands == []


def test_any_engine_command_can_be_run(recorder):
    with pytest.raises(Stop):
        srtc.cli("data", "status", engine=recorder)
    with pytest.raises(Stop):
        srtc.run_deck("in.deck", "out.csv", extra_args=["--verbose"], engine=recorder)
    assert recorder.commands == [["data", "status"], ["-i", "in.deck", "-o", "out.csv", "--verbose", "--jobs", "3"]]


# -- the engine handle ------------------------------------------------------------


def test_the_default_engine_can_be_set(recorder, monkeypatch):
    srtc.set_default_engine(recorder)
    try:
        assert srtc.default_engine() is recorder
        assert " 182 " in box()[0].to_deck()                   # names resolved by the default engine
        with pytest.raises(Stop):
            srtc.adjoint(box()[0], [PROTONS])
    finally:
        srtc.set_default_engine(None)
    monkeypatch.setattr("shutil.which", lambda name: f"/usr/bin/{name}")
    monkeypatch.delenv("SRTC_BIN", raising=False)
    monkeypatch.setenv("SRTC_DOCKER_IMAGE", "srtc-backend:v1")
    try:
        assert repr(srtc.default_engine()) == "Engine.docker(image='srtc-backend:v1', data_volume='srtc_srtc-data')"
    finally:
        srtc.set_default_engine(None)


def test_the_engine_describes_itself(recorder):
    assert (recorder.version, recorder.commit) == ("9.9.9", "abc")
    assert "library" in repr(recorder)
    with pytest.raises(srtc.EngineTooOld) as caught:
        recorder.require_schema("detector_report", "srtc.detector_report/2")
    assert caught.value.code == "SRTC-ENG-004"


def test_build_materials_names_the_library(recorder, monkeypatch):
    seen = []
    monkeypatch.setattr(recorder, "run", lambda args, **kw: seen.append([str(a) for a in args]))
    recorder.build_materials(["Tungsten", 88])
    assert seen == [["data", "build-material", "--materials", "tungsten,silicon", "--out", str(recorder.data_dir)]]
    assert recorder._materials is None                          # the catalogue is read again


@pytest.mark.parametrize("where", ["library", "environment"])
def test_where_custom_materials_live(recorder, monkeypatch, tmp_path, where):
    monkeypatch.delenv("SRTC_USER_MATERIALS_DIR", raising=False)
    want = recorder.data_dir / "custom_materials"
    if where == "environment":
        want = tmp_path / "mine"
        monkeypatch.setenv("SRTC_USER_MATERIALS_DIR", str(want))
    assert recorder.custom_materials_dir == want


def test_a_missing_library_is_an_error(catalogue):
    engine = RecordingEngine(catalogue, None)
    engine.data_dir = None
    with pytest.raises(srtc.EngineNotFound) as caught:
        engine.require_data_dir()
    assert caught.value.code == "SRTC-ENG-005"


# -- small helpers -------------------------------------------------------------------


def test_sweep_covers_every_combination_in_order():
    parameters = {"a": [1, 2], "b": ["x", "y"]}
    want = [({"a": a, "b": b}, f"{a}{b}") for a in (1, 2) for b in ("x", "y")]
    assert srtc.sweep(lambda a, b: f"{a}{b}", parameters) == want
    assert srtc.sweep(lambda a, b: f"{a}{b}", parameters, parallel=3) == want


def test_spectrum_from_function():
    s = srtc.Spectrum.from_function(lambda e: 5.0 * e**-2, 1.0, 100.0, n=50, particle="p", label="made up")
    assert (s.particle, s.label, s.energy_mev.size) == ("proton", "made up", 50)
    assert s.integral() == pytest.approx(5.0 * (1 - 1 / 100), rel=1e-6)
    assert "proton, 50 points" in repr(s)


def test_geometry_helpers(catalogue, tmp_path):
    geo, part = box()
    assert part.shape.centroid == pytest.approx((0, 0, 0))
    written = geo.write(tmp_path / "box.mcnp", catalogue)
    assert written.read_text() == geo.to_deck(catalogue)
    deck = srtc.DeckGeometry.from_file(written)
    assert [d.name for d in deck.add_detectors(points.line((1, 0, 0), (2, 0, 0), 3), prefix="row")] == [
        "row002", "row003", "row004"]
    assert deck.detector_positions().shape == (4, 3)
    again = srtc.DeckGeometry.from_file(deck.write(tmp_path / "more.mcnp"))
    assert len(again.existing_point_detectors) == 4


@pytest.mark.parametrize("shape, probe, bound", [
    (srtc.Sphere(2.0), (5, 0, 0), 3.0),
    (srtc.Box((0, 0, 0), (2, 2, 2)), (1, 1, 1.5), -0.5),
    (srtc.Cylinder((0, 0, 0), (0, 0, 4), 1.0), (3, 0, 2), 2.0),
    (srtc.OrientedBox((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)), (0.5, 0.5, 3), 2.0),
], ids=lambda v: type(v).__name__ if isinstance(v, srtc.Shape) else "")
def test_distance_to_a_shape(shape, probe, bound):
    assert shape.signed_distance_bound([probe])[0] == pytest.approx(bound)


def test_what_the_geometry_methods_return():
    geo, part = box()
    assert isinstance(part, srtc.Body) and geo.body("part") is part
    assert isinstance(geo.add_detector((0, 0, 0.5)), srtc.PointDetector)
    assert isinstance(geo.add_volume_detector(part), srtc.VolumeDetector)
    with pytest.raises(srtc.GeometryError, match="did you mean 'part'") as caught:
        geo.body("prt")
    assert caught.value.as_dict()["code"] == "SRTC-GEO-005"
    with pytest.raises(srtc.UnknownName):
        srtc.TableResult({"a": [1.0]})["b"]


def test_a_spectrum_can_change_its_particle():
    s = PROTONS.with_particle("e-")
    assert (s.particle, PROTONS.particle) == ("electron", "proton")
    np.testing.assert_array_equal(s.flux, PROTONS.flux)
    np.testing.assert_allclose((PROTONS / 31.5).flux * 31.5, PROTONS.flux)


def test_every_object_prints_something_useful():
    geo, part = box()
    for obj in (part, PROTONS, srtc.TableResult({"a": [1.0]}), srtc.Response({"proton": lambda e: e})):
        assert type(obj).__name__ in repr(obj)


def test_results_export(tmp_path):
    table = srtc.TableResult({"depth": [1.0, 2.0], "dose": [3.0, 4.0]})
    text = table.to_csv(tmp_path / "t.csv")
    assert (tmp_path / "t.csv").read_text() == text and text.splitlines()[0] == "depth,dose"
    try:
        import pandas  # noqa: F401
    except ImportError:
        with pytest.raises(srtc.SrtcError, match="pip install pandas") as caught:
            table.to_dataframe()
        assert caught.value.code == "SRTC-RES-006"
    else:
        assert list(table.to_dataframe()["dose"]) == [3.0, 4.0]


# -- the public surface --------------------------------------------------------------


def test_every_public_function_and_method_is_used_in_a_test():
    """A new function needs a test. This looks for its name in the tests, so it
    finds one nobody wrote a test for, not one that is tested badly."""
    tests = "\n".join(p.read_text() for p in Path(__file__).parent.glob("*.py"))
    names = {n for n in srtc.__all__ if n != "points"} | {f"points.{n}" for n, f in vars(points).items()
                                                         if inspect.isfunction(f) and not n.startswith("_")}
    for name in srtc.__all__:
        obj = getattr(srtc, name)
        if inspect.isclass(obj):
            names |= {f"{name}.{a}" for a, v in vars(obj).items() if not a.startswith("_")
                      and (inspect.isfunction(v) or isinstance(v, (property, staticmethod, classmethod)))}
    untested = sorted(n for n in names if not re.search(rf"\b{n.split('.')[-1]}\b", tests))
    assert not untested, "no test uses: " + ", ".join(untested)


# -- against the real engine -----------------------------------------------------------


@pytest.mark.engine
def test_a_sweep_of_real_runs(engine):
    def dose(thickness_cm):
        geo = srtc.Geometry()
        geo.add_shell(inner_radius=5.0, thickness=thickness_cm, material="aluminum")
        geo.add_detector((0, 0, 0))
        return srtc.adjoint(geo, [PROTONS], histories=300, engine=engine).dose("rad")[0]

    (_, thin), (_, thick) = srtc.sweep(dose, {"thickness_cm": [0.05, 1.0]})
    assert thin > thick > 0


@pytest.mark.engine
def test_a_command_and_a_kept_engine_that_is_closed(engine):
    done = srtc.cli("info", engine=engine)
    assert isinstance(done, srtc.CompletedRun) and engine.version in done.stdout
    kept = srtc.Engine(engine.binary, engine.data_dir, keep_loaded=True)
    assert kept.version == engine.version
    kept.close()
    kept.close()                                                # closing twice is harmless


@pytest.mark.engine
def test_forward_flux_and_export(engine):
    geo = srtc.Geometry()
    block = geo.add(srtc.Box((0, 0, 0), (2, 2, 0.5)), "aluminum", name="block")
    geo.add_volume_detector(block, name="block")
    run = srtc.forward(geo, srtc.Beam("proton", 100, (1, 1, -5), (0, 0, 1)), histories=500, engine=engine)
    assert isinstance(run.detector("block"), srtc.ForwardDetector)
    energy, flux, _error = run.flux("block", "proton")
    # Per proton, the track length in the block over its volume: 0.5 cm / 2 cm3.
    assert flux.sum() == pytest.approx(0.25, rel=0.02)
    assert 80 < energy[np.argmax(flux)] < 105
    assert "block" in run.to_csv() and "ForwardResult" in repr(run)


@pytest.mark.engine
@pytest.mark.parametrize("axis", [(0, 0, 0.5), (0.3, 0, 0.4)])
def test_a_cylinder_can_be_scored(engine, axis):
    geo = srtc.Geometry()
    disc = geo.add(srtc.Cylinder((0, 0, 0), axis, 1.5), "aluminum", name="disc")
    geo.add_volume_detector(disc, name="disc")
    along = np.array(axis) / 0.5
    start = tuple(np.array(axis) / 2 - 5 * along)
    run = srtc.forward(geo, srtc.Beam("proton", 100, start, tuple(along)), histories=500, engine=engine)
    _energy, flux, _error = run.flux("disc", "proton")
    # Track length over volume: the 0.5 cm height over height x area.
    assert flux.sum() == pytest.approx(1 / (np.pi * 1.5**2), rel=0.02)


@pytest.mark.engine
def test_raytrace_map(engine):
    geo = srtc.Geometry()
    geo.add(srtc.Box((0, 0, 0), (4, 4, 1)), "aluminum")
    geo.add_detectors(points.grid((0.5, 0.5, 0.5), (3.5, 3.5, 0.5), shape=(2, 2, 1)))
    run = srtc.raytrace_detectors(geo, [PROTONS], n_azimuth=12, n_polar=6, engine=engine)
    assert not run.has_curve
    layer = run.dose_map().layers["transport dose"]
    one = srtc.Geometry()
    one.add(srtc.Box((0, 0, 0), (4, 4, 1)), "aluminum")
    alone = srtc.raytrace(one, [PROTONS], (0.5, 0.5, 0.5), n_azimuth=12, n_polar=6,
                          engine=engine)["dose_rad_day"][0]
    assert alone > 0 and layer[0, 0] == pytest.approx(alone, rel=1e-3)
    np.testing.assert_allclose(layer, layer[0, 0], rtol=0.05)      # the four points are equivalent
