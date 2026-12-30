"""Dose maps, ray traces of every detector, and the study file."""

import json

import numpy as np
import pytest

import srtc
from srtc.materials import Material


def flat_points(nx=3, ny=2, z=-0.05):
    return srtc.points.grid((0, 0, z), (nx, ny, z), spacing=1.0)


def test_map_puts_each_value_at_its_place(tmp_path):
    p = flat_points()
    value = 10 * p[:, 0] + p[:, 1]
    shuffled = np.random.default_rng(1).permutation(len(p))
    m = srtc.DoseMap.from_points(p[shuffled], {"dose": value[shuffled]}, {"dose": "rad"})
    assert m.axes == ("x", "y", "z") and m.plane_cm == -0.05
    np.testing.assert_allclose(m.columns_cm, [0.5, 1.5, 2.5])
    np.testing.assert_allclose(m.rows_cm, [0.5, 1.5])
    np.testing.assert_allclose(m["dose"], 10 * m.columns_cm[None, :] + m.rows_cm[:, None])
    back = srtc.DoseMap.from_csv(_write(m, tmp_path / "m.csv"))
    np.testing.assert_allclose(back["dose"], m["dose"])
    assert (back.axes, back.plane_cm, back.units) == (m.axes, m.plane_cm, {"dose": "rad"})


def _write(m, path):
    m.to_csv(path, comment="two\nlines")
    return path


def test_map_with_a_missing_point_and_another_plane(tmp_path):
    p = flat_points()[:-1][:, [2, 0, 1]]          # now flat in x
    m = srtc.DoseMap.from_points(p, {"dose": np.arange(len(p)) + 1.0})
    assert m.axes == ("y", "z", "x")
    assert np.isnan(m["dose"][1, 2]) and np.isnan(m["dose"]).sum() == 1
    back = srtc.DoseMap.from_csv(_write(m, tmp_path / "m.csv"))
    np.testing.assert_allclose(back["dose"], m["dose"])


def test_points_that_make_no_map_are_refused():
    with pytest.raises(srtc.SrtcError, match="plane"):
        srtc.DoseMap.from_points([[0, 0, 0], [1, 1, 1]], {"dose": [1, 2]})
    with pytest.raises(srtc.SrtcError, match="same place"):
        srtc.DoseMap.from_points([[0, 0, 0], [1, 0, 0], [1, 0, 0]], {"dose": [1, 2, 3]})


def adjoint_result(points):
    n = len(points)
    groups = srtc.Groups(np.array([1.0, 2.0]), np.array([0.5, 1.5]), np.array([1.5, 2.5]),
                         {"electron": (0, 1), "proton": (1, 1)})
    score = np.arange(1, 4 * n + 1, dtype=float).reshape(n, 2, 2)
    return srtc.AdjointResult(score, groups, np.ones(2), [f"d{i}" for i in range(n)], points, ["AP9", "AE9"],
                              ["proton", "electron"], score_var=0.01 * score**2, meta={"seed": 1})


def test_adjoint_map_carries_the_relative_error():
    p = flat_points()
    r = adjoint_result(p)
    m = r.dose_map(by_source=True)
    assert list(m.layers) == ["dose", "rsd", "AP9 dose", "AP9 rsd", "AE9 dose", "AE9 rsd"]
    i = 3
    row, col = np.searchsorted(m.rows_cm, p[i, 1]), np.searchsorted(m.columns_cm, p[i, 0])
    assert m["dose"][row, col] == pytest.approx(r.dose()[i])
    assert m["rsd"][row, col] == pytest.approx(r.dose_se()[i] / r.dose()[i])
    assert m["AP9 dose"][row, col] + m["AE9 dose"][row, col] == pytest.approx(m["dose"][row, col])
    assert m.units["rsd"] == "fraction"


@pytest.fixture
def fake_engine(catalogue):
    class Fake:
        version, commit, materials = "0", "test", catalogue
        def custom_materials(self):
            return {}
    return Fake()


def board():
    geo = srtc.Geometry("board")
    geo.add(srtc.Box((0, 0, 0), (3, 2, 0.3)), "aluminum", "board")
    geo.add(srtc.Cylinder((0, 0, 1), (0, 0, 1), 0.2), None, "hole")
    geo.add(srtc.OrientedBox((5, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)), 269, "block")
    ball = geo.add(srtc.Sphere(0.1, (0, 0, 5)), Material(88, "Silicon", "silicon", 2.33), "ball")
    geo.add_detector((0.5, 0.5, -0.05), "first")
    geo.add_volume_detector(ball, "vol")
    geo.add_detectors(flat_points()[1:])
    geo.world = ((0, 0, 0), 50.0)
    return geo


def study():
    geo = board()
    s = srtc.Study("My board", geo, [srtc.Spectrum([1, 10, 100], [3, 2, 1], "proton", "AP9"),
                                     srtc.Spectrum([0.1, 1], [9, 1], "electron", "AE9")],
                   duration=(5, "years"), spectra="total", settings={"n": np.int64(3)})
    text = "depth (mm Aluminum), dose (rad), proton (rad)\n1.0,10,4\n10.0,2,1\n"
    from srtc.run import _read_curve
    s.curve = _read_curve(text)
    pos = geo.detector_positions()
    s.raytrace = srtc.RaytraceResult(
        {"dose_rad_day": np.arange(len(pos)) + 1.0, "curve_dose_rad_day": np.arange(len(pos)) + 2.0,
         "method": np.array(["deterministic"] * len(pos), dtype=object)},
        [d.name for d in geo.point_detectors], pos)
    s.adjoint = adjoint_result(pos)
    return s


@pytest.mark.parametrize("name", ["a.srtcstudy.json", "a.srtcstudy.json.gz"])
def test_a_study_comes_back_whole(tmp_path, fake_engine, catalogue, name):
    s = study()
    path = s.save(tmp_path / name, fake_engine)
    back = srtc.Study.load(path)
    assert back.geometry.to_deck(catalogue) == s.geometry.to_deck(catalogue)
    assert (back.name, back.duration, back.spectra, back.settings) == ("My board", (5.0, "years"), "total", {"n": 3})
    for a, b in zip(back.sources, s.sources):
        assert (a.label, a.particle) == (b.label, b.particle)
        np.testing.assert_array_equal(a.flux, b.flux)
    assert back.curve.text == s.curve.text
    np.testing.assert_array_equal(back.raytrace.dose(method="curve"), s.raytrace.dose(method="curve"))
    np.testing.assert_array_equal(back.adjoint.score, s.adjoint.score)
    np.testing.assert_array_equal(back.adjoint.dose_se(), s.adjoint.dose_se())
    assert back.adjoint.detector_names == s.adjoint.detector_names
    assert back.adjoint.meta == s.adjoint.meta
    # a detector added after loading must not reuse a number
    back.geometry.add_detector((1, 1, 1))
    ids = [d.id for d in [*back.geometry.point_detectors, *back.geometry.volume_detectors]]
    assert len(set(ids)) == len(ids)


def test_a_study_installs_its_materials(tmp_path, fake_engine, catalogue):
    laminate = srtc.CustomMaterial("Laminate", 2.0, weight={"Si": 0.5, "O": 0.5})
    added = []

    class Library:
        def __init__(self, number):
            self.number = number

        def add_custom_material(self, material, echo=False):
            added.append(material)
            return Material(self.number, material.name, material.slug, material.density_g_cm3)

    s = srtc.Study("x", board(), [srtc.Spectrum([1, 10], [2, 1], "proton")], custom_materials=[laminate])
    assert [m.id for m in s.install_materials(Library(60001))] == [60001] and added == [laminate]

    # A deck refers to a material by number, so it cannot follow a renumbering.
    s.geometry = srtc.DeckGeometry(board().to_deck(catalogue))
    s._saved_ids = [60001]
    s.install_materials(Library(60001))
    with pytest.raises(srtc.SrtcError, match="was 60001, is 60002") as caught:
        s.install_materials(Library(60002))
    assert caught.value.code == "SRTC-STU-003"


def test_a_study_of_a_deck(tmp_path, fake_engine, catalogue):
    deck = srtc.DeckGeometry(board().to_deck(catalogue))
    deck.add_detector((1, 1, -1), "extra")
    s = srtc.Study("deck", deck, [srtc.Spectrum([1, 10], [2, 1], "proton")])
    back = srtc.Study.load(s.save(tmp_path / "d.json", fake_engine))
    assert back.geometry.to_deck() == deck.to_deck()


def test_what_a_study_refuses(tmp_path):
    p = srtc.Spectrum([1, 10], [2, 1], "proton")
    with pytest.raises(srtc.SrtcError, match="duration"):
        srtc.Study("x", board(), [p], spectra="total")
    with pytest.raises(srtc.SrtcError, match="unit"):
        srtc.Study("x", board(), [p], duration=(5, "fortnights"))
    (tmp_path / "x.json").write_text('{"schema": "other"}')
    with pytest.raises(srtc.SrtcError, match="schema"):
        srtc.Study.load(tmp_path / "x.json")


def test_viewer_files(tmp_path, fake_engine):
    s = study()
    project, mission = (json.loads(p.read_text()) for p in s.write_viewer_files(tmp_path, fake_engine))
    assert project["version"] == 2 and project["cellDensities"] == "signed"
    assert [d["name"] for d in project["userDetectors"]] == [d.name for d in s.geometry.point_detectors]
    assert project["base"]["omit_deck_point_detectors"] and "RPP" in project["base"]["deck_text"]
    meta = project["sources"]["proton"][0]["meta"]
    assert meta["quantity"] == "fluence" and meta["rawPoints"][0] == {"energy_mev": 1.0, "value": 3.0}
    assert (mission["kind"], mission["version"]) == ("srtc.mission", 1)
    assert mission["duration"] == {"value": 5.0, "unit": "years"}
    dd = mission["analyses"]["doseDepth"]
    assert dd["depthUnit"] == "g/cm²" and dd["depths"] == pytest.approx([0.26989, 2.6989])
    assert [x["label"] for x in mission["results"]["doseDepth"]["series"]] == ["dose (rad)", "proton (rad)"]


@pytest.mark.engine
def test_raytrace_every_detector_with_a_curve(engine, tmp_path):
    e = np.geomspace(0.5, 400.0, 30)
    protons = srtc.Spectrum(e, 1.0e8 * e**-1.5, "proton", "p")
    ee = np.geomspace(0.04, 7.0, 25)
    electrons = srtc.Spectrum(ee, 1.0e10 * np.exp(-ee / 0.6), "electron", "e")
    curve = srtc.dose_depth_curve([protons, electrons], depths_g_cm2=[0.3, 0.6, 1.2], histories_per_bin=300,
                                  transport_geometry="spherical_4pi", engine=engine)
    total = curve["dose (rad/day)"]
    parts = sum(curve[k] for k in curve.keys() if k.endswith("(rad/day)") and not k.startswith("dose"))
    np.testing.assert_allclose(parts, total, rtol=1e-4)
    geo = srtc.Geometry()
    for i, t in enumerate((0.6 / 2.6989, 1.2 / 2.6989)):
        geo.add_shell(0.02, t, "aluminum", center=(3 * i, 0, 0))
        geo.add_detector((3 * i, 0, 0), f"ball{i}")
    r = srtc.raytrace_detectors(geo, [protons, electrons], curve=curve, n_azimuth=12, n_polar=6,
                                engine=engine, workdir=tmp_path / "rt")
    # the second ball blocks a few of the first's rays, so compare loosely
    np.testing.assert_allclose(r.dose(method="curve"), total[1:], rtol=0.05)
    one = srtc.raytrace(geo, [protons, electrons], (3, 0, 0), curve=curve, n_azimuth=12, n_polar=6, engine=engine)
    # (the thread count moves the last digit of the sum over rays)
    assert r.dose()[1] == pytest.approx(one["dose_rad_day"][0], rel=1e-5)
    assert r.dose(method="curve")[1] == pytest.approx(one["curve_dose_rad_day"][0], rel=1e-5)
    assert r.rows()[1]["detector"] == "ball1"
    assert len((tmp_path / "rt" / "command.txt").read_text().splitlines()) == 2
    short = srtc.dose_depth_curve([protons], depths_g_cm2=[0.1, 0.3], histories_per_bin=100, fluence=True,
                                  engine=engine)
    assert "dose (rad)" in short
    with pytest.warns(srtc.SrtcWarning, match="curve only covers"):
        srtc.raytrace_detectors(geo, [protons], curve=short, n_azimuth=6, n_polar=3, engine=engine)
    bare = srtc.raytrace_detectors(geo, [protons], n_azimuth=6, n_polar=3, engine=engine)
    with pytest.raises(srtc.SrtcError, match="no dose-depth curve"):
        bare.dose(method="curve")
