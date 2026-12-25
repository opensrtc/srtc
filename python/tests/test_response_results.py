import json

import numpy as np
import pytest

import srtc
from srtc import AdjointResult, Response
from srtc.results import ForwardResult, Groups, TableResult
from srtc.run import _normalise_sources, _read_curve
from srtc import _toml


# -- responses ---------------------------------------------------------------


def test_group_average_is_exact_for_smooth_functions():
    # lethargy average of E^2 over [a, b] is (b^2 - a^2) / (2 ln(b/a))
    r = Response.from_function(lambda e, p: e**2, particles=("proton",))
    lo, hi = np.array([1.0, 10.0]), np.array([2.0, 13.0])
    exact = (hi**2 - lo**2) / (2 * np.log(hi / lo))
    np.testing.assert_allclose(r.group_average(lo, hi, "proton"), exact, rtol=1e-7)
    assert r.group_average(lo, hi, "electron").tolist() == [0.0, 0.0]   # not covered


def test_table_response_edges():
    r = Response.from_table({"p": ([1.0, 10.0, 100.0], [1.0, 10.0, 100.0])})
    np.testing.assert_allclose(r([0.5, 3.0, 500.0], "proton"), [0.0, 3.0, 100.0])
    r2 = Response.from_table({"p": ([1.0, 2.0], [1.0, 3.0])}, interpolation="linear", below="hold", above="zero")
    np.testing.assert_allclose(r2([0.5, 1.5, 5.0], "proton"), [1.0, 2.0, 0.0])


def test_response_from_csv(tmp_path):
    f = tmp_path / "niel.csv"
    f.write_text("# NIEL\nenergy_mev,niel\n1.0,2.0\n10.0,0.2\n")
    r = Response.from_csv({"proton": f}, unit="MeV cm2/g")
    assert r(1.0, "proton") == pytest.approx(2.0)
    assert r.particles == ["proton"]


def test_spectrum_weighted_matches_closed_form():
    # R = E, phi = E^-2 on [1, 100]  ->  integral of 1/E = ln 100
    s = srtc.Spectrum(np.geomspace(1, 100, 50), np.geomspace(1, 100, 50) ** -2.0, "proton")
    r = Response.from_function(lambda e, p: e, particles=("proton",))
    assert srtc.spectrum_weighted(r, s) == pytest.approx(np.log(100.0), rel=1e-5)


# -- adjoint results ---------------------------------------------------------


def make_report(tmp_path, with_var=False):
    """Two detectors, two sources; 2 electron + 2 photon + 3 proton + 1 neutron groups."""
    lower = [1.0, 0.1, 1.0, 0.1, 100.0, 10.0, 1.0, 1.0]
    upper = [10.0, 1.0, 10.0, 1.0, 1000.0, 100.0, 10.0, 10.0]
    energy = list(np.sqrt(np.array(lower) * np.array(upper)))
    response = [2.0, 4.0, 0.5, 0.25, 1.0, 2.0, 5.0, 0.1]
    def score(det, src, values):
        entry = {"detector": det, "source": src, "seed": 1, "score_mev_per_g": values}
        if with_var:
            entry["score_var"] = [(0.1 * v) ** 2 for v in values]
        return entry
    data = {
        "schema": "srtc.detector_report/1", "srtc_version": "0", "srtc_commit": "x", "config": "c",
        "seed": 1, "n_histories": 10, "rad_per_mev_per_g": 1.602176634e-8,
        "groups": {"n": 8, "energy_mev": energy, "lower_mev": lower, "upper_mev": upper,
                   "blocks": {"electron": [0, 2], "photon": [2, 4], "proton": [4, 7], "neutron": [7, 8]}},
        "response": {"material": "silicon", "areal_g_cm2": 1e-3, "mev_cm2_per_g": response},
        "detectors": [{"id": 1, "name": "a", "position_cm": [0, 0, 0]},
                      {"id": 2, "name": "b", "position_cm": [1, 0, 0]}],
        "sources": [{"label": "trapped_p", "particle": "proton", "region_id": 2},
                    {"label": "trapped_e", "particle": "electron", "region_id": 2}],
        "scores": [
            score(0, 0, [0, 0, 0, 0, 10.0, 20.0, 50.0, 1.0]),
            score(1, 0, [0, 0, 0, 0, 1.0, 2.0, 5.0, 0.0]),
            score(0, 1, [4.0, 8.0, 1.0, 0.5, 0, 0, 0, 0]),
            score(1, 1, [2.0, 4.0, 0.0, 0.0, 0, 0, 0, 0]),
        ],
    }
    path = tmp_path / "report.json"
    path.write_text(json.dumps(data))
    return path


def test_dose_breakdowns(tmp_path):
    r = AdjointResult.from_json(make_report(tmp_path))
    np.testing.assert_allclose(r.dose("MeV/g"), [94.5, 14.0])
    np.testing.assert_allclose(r.dose("rad"), np.array([94.5, 14.0]) * 1.602176634e-8)
    np.testing.assert_allclose(r.dose("Gy"), r.dose("rad") / 100.0)
    np.testing.assert_allclose(r.dose("MeV/g", source="trapped_e"), [13.5, 6.0])
    np.testing.assert_allclose(r.dose("MeV/g", source="electron"), [13.5, 6.0])   # by particle
    by = r.dose_by_species("MeV/g")
    np.testing.assert_allclose(by["photon"], [1.5, 0.0])       # bremsstrahlung arriving
    np.testing.assert_allclose(by["proton"], [80.0, 8.0])
    np.testing.assert_allclose(sum(by.values()), r.dose("MeV/g"))
    assert r.dose_se() is None
    with pytest.raises(srtc.SrtcError):
        r.dose("sievert")
    with pytest.raises(srtc.SrtcError):
        r.dose(source="alpha")


def test_a_run_without_neutrons_says_so(tmp_path):
    path = make_report(tmp_path)
    data = json.loads(path.read_text())
    assert AdjointResult.from_json(path).neutrons            # older reports always had them
    data["adjoint_neutrons"] = False
    data["warnings"] = ["Neutrons were not transported"]
    path.write_text(json.dumps(data))
    r = AdjointResult.from_json(path)
    assert not r.neutrons and not (2 * r).neutrons
    assert (2 * r).warnings == ["Neutrons were not transported"]
    assert "neutron" not in r.dose_by_species()
    assert "arriving_neutron_rad" not in r.rows()[0]
    everything = Response.from_function(lambda e, p: 1.0, particles=("proton", "neutron"))
    for call in (lambda: r.dose(species="neutron"), lambda: r.fluence("neutron"),
                 lambda: r.fold(everything)):
        with pytest.raises(srtc.SrtcError, match="neutrons=True"):
            call()
    with pytest.raises(srtc.SrtcError, match="includes neutrons"):
        r + AdjointResult.from_json(make_report(tmp_path))


def test_fluence_divides_out_the_born_response(tmp_path):
    r = AdjointResult.from_json(make_report(tmp_path))
    np.testing.assert_allclose(r.fluence("proton"), [[10.0, 10.0, 10.0], [1.0, 1.0, 1.0]])
    energy, flux = r.flux("proton")
    np.testing.assert_allclose(flux[0], [10 / 900.0, 10 / 90.0, 10 / 9.0])
    assert energy[0] == pytest.approx(np.sqrt(100.0 * 1000.0))


def test_fold_constant_response_is_total_fluence(tmp_path):
    r = AdjointResult.from_json(make_report(tmp_path))
    ones = Response.from_function(lambda e, p: 1.0, particles=("proton", "electron"))
    np.testing.assert_allclose(r.fold(ones), [30.0 + 4.0, 3.0 + 2.0])
    np.testing.assert_allclose(r.fold(ones, by_species=True)["electron"], [4.0, 2.0])
    # a response equal to the born one reproduces the dose
    born = Response.from_function(
        lambda e, p: np.select([e > 100, e > 10], [1.0, 2.0], 5.0), particles=("proton",))
    np.testing.assert_allclose(r.fold(born), r.dose("MeV/g", species="proton"))


def test_fold_error_propagates_group_variances(tmp_path):
    r = AdjointResult.from_json(make_report(tmp_path, with_var=True))
    ones = Response.from_function(lambda e, p: 1.0, particles=("proton",))
    # each group: fluence 10 +- 1 (10 %)  ->  30 +- sqrt(3)
    np.testing.assert_allclose(r.fold_se(ones)[0], np.sqrt(3.0))
    np.testing.assert_allclose(r.dose_se("MeV/g", source="trapped_p")[0], np.sqrt(1 + 4 + 25 + 0.01))


def test_photon_made_electrons_are_in_the_fluence_but_not_the_dose(tmp_path):
    path = make_report(tmp_path, with_var=True)
    plain = AdjointResult.from_json(path)
    data = json.loads(path.read_text())
    entry = data["scores"][2]  # detector a, electron source: [4, 8] over response [2, 4]
    entry["photon_made_mev_per_g"] = [2.0, 0, 0, 0, 0, 0, 0, 0]
    entry["photon_made_var"] = [1.0, 0, 0, 0, 0, 0, 0, 0]
    path.write_text(json.dumps(data))
    r = AdjointResult.from_json(path)
    np.testing.assert_allclose(r.dose(), plain.dose())
    np.testing.assert_allclose(r.dose_se(), plain.dose_se())
    np.testing.assert_allclose(plain.fluence("electron")[0], [2.0, 2.0])
    np.testing.assert_allclose(r.fluence("electron")[0], [3.0, 2.0])
    ones = Response.from_function(lambda e, p: 1.0, particles=("electron",))
    np.testing.assert_allclose(r.fold(ones)[0], 5.0)
    np.testing.assert_allclose(r.fold_se(ones)[0] ** 2, plain.fold_se(ones)[0] ** 2 + 0.25)
    # Carried through every way of combining results.
    for other in (r * 1.0, (r + r) / 2, r.select(["a", "b"]), AdjointResult.combine([r, r])):
        np.testing.assert_allclose(other.fluence("electron")[0], [3.0, 2.0])


def test_transforms(tmp_path):
    r = AdjointResult.from_json(make_report(tmp_path, with_var=True))
    mission = r * (365.25 * 5)
    np.testing.assert_allclose(mission.dose(), r.dose() * 365.25 * 5)
    np.testing.assert_allclose(mission.dose_se(), r.dose_se() * 365.25 * 5)
    np.testing.assert_allclose((r + r).dose(), 2 * r.dose())
    np.testing.assert_allclose((r + r).dose_se(), np.sqrt(2) * r.dose_se())
    np.testing.assert_allclose((r / 2).dose(), r.dose() / 2)
    one = r.select(["b"])
    assert one.detector_names == ["b"] and one.dose("MeV/g").tolist() == [14.0]
    assert r.detector_index("b") == 1


def test_combine_gives_mean_and_standard_error(tmp_path):
    r = AdjointResult.from_json(make_report(tmp_path))
    combined = AdjointResult.combine([r * 0.9, r * 1.1, r * 1.0])
    np.testing.assert_allclose(combined.dose(), r.dose())
    # per-group values 0.9x, 1.0x, 1.1x -> sd 0.1x, se 0.1x/sqrt(3); groups add in quadrature
    expect = np.sqrt((r.score[0] ** 2).sum()) * 0.1 / np.sqrt(3)
    np.testing.assert_allclose(combined.dose_se("MeV/g")[0], expect)
    with pytest.raises(srtc.SrtcError):
        AdjointResult.combine([r])


def test_rows_and_csv(tmp_path):
    r = AdjointResult.from_json(make_report(tmp_path))
    rows = r.rows("MeV/g")
    assert rows[0]["detector"] == "a" and rows[0]["trapped_e_MeV/g"] == 13.5
    text = r.to_csv(tmp_path / "out.csv")
    assert text.splitlines()[0].startswith("detector,x_cm,y_cm,z_cm,dose_rad")
    assert (tmp_path / "out.csv").read_text() == text


def test_wrong_schema_is_refused(tmp_path):
    p = tmp_path / "r.json"
    p.write_text(json.dumps({"schema": "srtc.detector_report/99"}))
    with pytest.raises(srtc.SrtcError, match="schema"):
        AdjointResult.from_json(p)


# -- forward results ---------------------------------------------------------


def test_forward_result(tmp_path):
    lower, upper = np.array([1.0, 10.0, 1.0, 1.0]), np.array([10.0, 100.0, 10.0, 10.0])
    centre = np.sqrt(lower * upper)
    tally = {
        "groups": {"energy_mev": centre.tolist(), "width_mev": (upper - lower).tolist(),
                   "n_electron": 1, "n_photon": 1, "n_hadron": 1, "n_neutron": 1},
        "detectors": [{"detector_id": 1, "detector_name": "si", "dose": 2.0, "dose_unc": 0.2,
                       "flux": [1.0, 2.0, 3.0, 4.0], "flux_unc": [0.1, 0.2, 0.3, 0.4],
                       "flux_total": 10.0, "flux_total_unc": 0.5,
                       "units": {"dose": "MeV/g/source", "flux": "1/cm^2/source"}}],
    }
    p = tmp_path / "tally.json"
    p.write_text(json.dumps(tally))
    f = ForwardResult.from_json(p)
    np.testing.assert_allclose(f.groups.lower_mev, lower)       # bounds recovered from centre+width
    np.testing.assert_allclose(f.groups.upper_mev, upper)
    assert f.species_flux("si")["proton"] == (3.0, pytest.approx(0.3))
    ones = Response.from_function(lambda e, p: 2.0, particles=("proton", "neutron"))
    value, se = f.fold(ones, "si")
    assert value == pytest.approx(14.0) and se == pytest.approx(1.0)
    assert f.rows()[0]["neutron_flux"] == 4.0
    assert f.detector("si").dose_rad == pytest.approx(2.0 * 1.602176634e-8)
    with pytest.raises(srtc.SrtcError):
        f.per_unit_fluence()
    tally["environment_area_cm2"] = 10.0
    p.write_text(json.dumps(tally))
    scaled = ForwardResult.from_json(p).per_unit_fluence()
    d = scaled.detector("si")
    assert (d.dose, d.dose_se, d.flux_total) == (20.0, 2.0, 100.0)
    assert d.flux.tolist() == [10.0, 20.0, 30.0, 40.0] and d.units["flux"] == "1/cm^2 per time unit"


def test_docker_engine_command(monkeypatch, tmp_path):
    monkeypatch.setattr("shutil.which", lambda name: f"/usr/bin/{name}")
    eng = srtc.Engine.docker("img", "vol", jobs=4)
    cmd = eng._command(["info"], tmp_path)
    assert cmd[:3] == ["/usr/bin/docker", "run", "--rm"]
    assert f"{tmp_path}:{tmp_path}" in cmd and "vol:/data:ro" in cmd
    assert cmd[cmd.index("-w") + 1] == str(tmp_path)
    assert cmd[-3:] == ["img", "srtc", "info"]
    assert str(eng.data_dir) == "/data/jendl-5" and eng.common_args() == ["--jobs", "4"]


# -- small helpers -----------------------------------------------------------


def test_source_forms():
    p = srtc.Spectrum([1, 10], [2, 1], "proton", label="ap9")
    e = srtc.Spectrum([1, 10], [2, 1])
    assert [(l, s.particle) for l, s in _normalise_sources({"proton": p, "e": e})] == [("ap9", "proton"), ("electron", "electron")]
    assert [l for l, _ in _normalise_sources([p, p])] == ["ap9", "ap9_2"]
    assert [l for l, _ in _normalise_sources({"solar: worst": p})] == ["solar_ worst"]
    with pytest.raises(srtc.SrtcError, match="particle"):
        _normalise_sources([e])


def test_curve_file_sections():
    text = "# srtc_commit=abc\ndepth (mm Aluminum),dose (rad/day)\n1,10\n2,5\n# SPECTRA depth_g_cm2,particle,fluence\n0.27,proton,3.0\n"
    c = _read_curve(text)
    assert c["dose (rad/day)"].tolist() == [10.0, 5.0]
    assert c.sections["spectra"]["particle"].tolist() == ["proton"]
    assert c.comments == ["# srtc_commit=abc"]
    assert len(c) == 2 and c.rows()[1]["depth (mm Aluminum)"] == 2.0
    assert isinstance(c, TableResult)


def test_toml_writer_round_trips():
    tomllib = pytest.importorskip("tomllib")
    data = {"mode": "adjoint", "n": 5, "x": 1.0, "flag": False, "pos": [0.0, 1.5, -2.0],
            "weight": {"region_importances": [1.0, 0.0], "name": 'a "b"'},
            "mesh_tally": [{"name": "m", "bins": [2, 2, 2]}]}
    assert tomllib.loads(_toml.dumps(data)) == data
    assert _toml.merge({"a": {"b": 1, "c": 2}}, {"a": {"c": 3}, "d": 4}) == {"a": {"b": 1, "c": 3}, "d": 4}


def test_materials_lookup(catalogue):
    assert catalogue.resolve("Aluminium").id == 182
    assert catalogue.resolve(269).slug == "tungsten"
    assert catalogue.resolve(" AL ").id == 182
    assert "fe" in catalogue and "kryptonite" not in catalogue
    with pytest.raises(srtc.UnknownMaterial, match="did you mean"):
        catalogue.resolve("alumin")
    assert catalogue.in_library("al") and not catalogue.in_library(300)
    with pytest.raises(srtc.MissingLibraryMaterial, match="not_in_library"):
        catalogue.require_in_library([182, 300])
