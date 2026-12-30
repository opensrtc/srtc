"""Materials of the user's own: the tables written for the engine, and a build."""

import re
from pathlib import Path

import numpy as np
import pytest

import srtc
from srtc._elements import ELEMENTS
from srtc.materials import append_custom_material, read_custom_materials

ROOT = Path(__file__).resolve().parents[2]
SILICA = srtc.CustomMaterial("My silica", 2.0, atoms={"Si": 1, "O": 2})


def test_element_table_is_the_viewers():
    text = (ROOT / "crates/viewer-server/src/elements.rs").read_text()
    rows = re.findall(r'z: (\d+),\s*symbol: "(\w+)",\s*name: "\w+",\s*atomic_mass_g_mol: ([\d.]+)', text)
    assert {s: (int(z), float(a)) for z, s, a in rows} == ELEMENTS


def test_weight_and_atom_compositions_agree():
    by_weight = srtc.CustomMaterial("w", 2.0, weight=SILICA.weight_fractions())
    for s, f in SILICA.atom_fractions().items():
        assert by_weight.atom_fractions()[s] == pytest.approx(f)
    assert sum(SILICA.weight_fractions().values()) == pytest.approx(1.0)
    assert SILICA.weight_fractions()["Si"] == pytest.approx(0.4674, abs=2e-4)


@pytest.mark.parametrize("kwargs, message", [
    (dict(name="x", density_g_cm3=0.0, atoms={"Si": 1}), "density"),
    (dict(name="x", density_g_cm3=1.0), "exactly one"),
    (dict(name="x", density_g_cm3=1.0, atoms={"Si": 1}, weight={"Si": 1}), "exactly one"),
    (dict(name="x", density_g_cm3=1.0, atoms={"silicon": 1}), "chemical symbols"),
    (dict(name="x", density_g_cm3=1.0, atoms={"Si": -1}), "positive"),
    (dict(name="..", density_g_cm3=1.0, atoms={"Si": 1}), "name"),
])
def test_bad_definitions_are_refused(kwargs, message):
    with pytest.raises(srtc.SrtcError, match=message):
        srtc.CustomMaterial(**kwargs)


def test_tables_round_trip(tmp_path):
    append_custom_material(tmp_path, SILICA, 411)
    append_custom_material(tmp_path, srtc.CustomMaterial("Mix, two", 1.5, weight={"C": 3, "H": 1}), 412)
    back = read_custom_materials(tmp_path)
    assert [m.name for m in back.values()] == ["My silica", "Mix, two"]
    assert back[411].density_g_cm3 == 2.0
    assert back[412].weight_fractions()["C"] == pytest.approx(0.75)
    # atoms/(b cm) of silica at 2.0 g/cm3: 3 atoms per 60.08 g/mol
    row = (tmp_path / "user_material_elements.csv").read_text().splitlines()[1].split(",")
    assert float(row[5]) == pytest.approx(2.0 * 0.602214 / 60.083, rel=1e-4)


@pytest.fixture
def own_library(engine, tmp_path):
    return engine.with_library_copy(tmp_path / "library")


@pytest.mark.engine
def test_the_engine_reads_a_definition(engine, own_library):
    before = len(engine.materials)
    entry = own_library.add_custom_material(SILICA, build=False)
    assert entry.id >= 411 and entry.density_g_cm3 == 2.0
    assert own_library.materials.resolve("My silica") == entry
    assert not own_library.materials.in_library(entry)
    assert len(engine.materials) == before                     # the original is untouched
    assert own_library.add_custom_material(SILICA, build=False) == entry
    with pytest.raises(srtc.SrtcError, match="different material"):
        own_library.add_custom_material(srtc.CustomMaterial("my silica", 2.1, atoms={"Si": 1, "O": 2}), build=False)
    with pytest.raises(srtc.SrtcError, match="built-in"):
        own_library.add_custom_material(srtc.CustomMaterial("Aluminum", 2.0, atoms={"Al": 1}), build=False)
    geo = srtc.Geometry()
    geo.add(srtc.Sphere(1.0), "My silica")
    geo.add_detector((0, 0, 0))
    assert f"1 {entry.id} -2 " in geo.to_deck(own_library.materials)
    # A rerun by hand needs the definitions, so the recorded command names them.
    done = own_library.run(["info", "--data-dir", own_library.data_dir])
    assert done.command_line.startswith("SRTC_USER_MATERIALS_DIR=") and '"my_silica"' in done.stdout
    with pytest.raises(srtc.MissingLibraryMaterial, match="my_silica"):
        srtc.adjoint(geo, [srtc.Spectrum([1, 100], [1, 1], "proton")], engine=own_library)


@pytest.mark.engine
def test_a_lighter_aluminium_shields_like_aluminium(own_library):
    # Aluminium at half density and twice the thickness is the same shield in
    # g/cm2, so the dose behind it must be the same: this carries the density
    # through the definition, the build and both transport methods.
    if not (ROOT / "data/reference/endf/jendl-5/p").is_dir():
        pytest.skip("no raw nuclear data to build a material from")
    light = own_library.add_custom_material(srtc.CustomMaterial("Light aluminium", 2.6989 / 2, atoms={"Al": 1}))
    e = np.geomspace(1.0, 400.0, 30)
    protons = srtc.Spectrum(e, 1.0e8 * e**-1.5, "proton")
    dose, ray = [], []
    for material, t in (("aluminum", 0.2), (light.slug, 0.4)):
        geo = srtc.Geometry()
        geo.add_shell(0.02, t, material)
        geo.add_detector((0, 0, 0))
        r = srtc.adjoint(geo, [protons], histories=10000, engine=own_library)
        dose.append((r.dose()[0], r.dose_se()[0]))
        ray.append(srtc.raytrace(geo, [protons], n_azimuth=12, n_polar=6, engine=own_library)["dose_rad_day"][0])
    (a, sa), (b, sb) = dose
    assert abs(a - b) < 4.0 * np.hypot(sa, sb)
    assert ray[1] == pytest.approx(ray[0], rel=0.01)


@pytest.mark.engine
def test_void_parts_are_named_before_a_run(engine, tmp_path):
    protons = srtc.Spectrum([1, 100], [1e6, 1e4], "proton")
    geo = srtc.Geometry()
    geo.add_shell(0.5, 0.1, "aluminum", name="can")
    geo.add_detector((0, 0, 0))
    with pytest.warns(srtc.SrtcWarning, match=r"1 part\(s\) are void.*can_interior"):
        srtc.raytrace(geo, [protons], n_azimuth=4, n_polar=4, engine=engine)
    # A deck from elsewhere: the engine finds the void cell, and Python passes it on.
    deck = srtc.DeckGeometry(geo.to_deck(engine.materials))
    with pytest.warns(srtc.SrtcWarning, match="void.*cell 2"):
        srtc.raytrace(deck, [protons], n_azimuth=4, n_polar=4, engine=engine)


def test_an_engine_error_shows_the_whole_reason_and_no_stack_trace():
    cells = "\n".join(f"  cell {i}: material 411" for i in range(1, 21))
    trace = "\n".join(f"  {i}: srtc::frame" for i in range(30))
    output = f"srtc: loading\nError: 20 cell(s) use a material\n{cells}\n\nStack backtrace:\n{trace}\n"
    text = str(srtc.EngineError(["srtc", "raytrace"], 1, "", output))
    assert "cell 1: material" in text and "cell 20: material" in text
    assert "frame" not in text and "loading" not in text
    assert str(srtc.EngineError(["srtc"], 101, "", "a\nthread panicked")).split("\n  Fix:")[0].endswith("a\nthread panicked")


@pytest.mark.engine
@pytest.mark.parametrize("backtrace", ["0", "1"])
def test_a_deck_with_an_unknown_material_is_refused(engine, monkeypatch, backtrace):
    monkeypatch.setenv("RUST_BACKTRACE", backtrace)
    protons = srtc.Spectrum([1, 100], [1e6, 1e4], "proton")
    geo = srtc.Geometry()
    geo.add(srtc.Sphere(1.0), "aluminum", "ball")
    geo.add_detector((0, 0, 0))
    deck = srtc.DeckGeometry(geo.to_deck(engine.materials).replace("1 182 ", "1 60000 "))
    for run in (lambda: srtc.raytrace(deck, [protons], engine=engine),
                lambda: srtc.adjoint(deck, [protons], histories=10, engine=engine)):
        with pytest.raises(srtc.EngineError, match="cell 1: material 60000"):
            run()


def test_a_material_counts_as_built_only_with_both_layers():
    info = {"materials": [{"id": i, "name": n, "slug": n, "density_g_cm3": 1.0} for i, n in ((1, "a"), (2, "b"))],
            "material_aliases": {"a": 1, "b": 2},
            "library": {"multigroup_material_ids": [1, 2], "pointwise_material_ids": [1]}}
    mats = srtc.Materials.from_info(info)
    assert mats.in_library("a") and not mats.in_library("b")
    del info["library"]["pointwise_material_ids"]          # an older engine
    assert srtc.Materials.from_info(info).in_library("b")
