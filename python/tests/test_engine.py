"""Tests that run the real engine. Small cases: a few seconds each."""

import numpy as np
import pytest

import srtc

pytestmark = pytest.mark.engine


def trapped_protons():
    # A falling power law over the trapped-proton range, per cm2 per MeV per day.
    e = np.geomspace(0.1, 400.0, 30)
    return srtc.Spectrum(e, 1.0e8 * e**-1.5, "proton", label="protons")


def trapped_electrons():
    e = np.geomspace(0.04, 7.0, 25)
    return srtc.Spectrum(e, 1.0e10 * np.exp(-e / 0.6), "electron", label="electrons")


def small_shell(thickness_cm=0.2):
    geo = srtc.Geometry("shell")
    geo.add_shell(0.02, thickness_cm, "aluminum", name="shield")
    geo.add_detector((0, 0, 0), "centre")
    return geo


def test_info_and_materials(engine):
    info = engine.info()
    assert info["schemas"]["detector_report"] == "srtc.detector_report/1"
    al = engine.materials.resolve("Aluminium")
    assert (al.id, al.slug) == (182, "aluminum")
    assert engine.materials.resolve("si").id == 88
    assert engine.materials.in_library("aluminum") and engine.materials.in_library("silicon")
    assert len(engine.materials) >= 411


def test_adjoint_matches_the_engines_own_report(engine, tmp_path):
    geo = small_shell()
    r = srtc.adjoint(geo, [trapped_protons(), trapped_electrons()], histories=2000,
                     engine=engine, workdir=tmp_path / "run")
    assert r.detector_names == ["centre"]
    assert r.source_labels == ["protons", "electrons"]
    np.testing.assert_allclose(r.detector_positions, [[0, 0, 0]])
    # The text report's totals are the same run, rounded to 7 figures.
    text = (tmp_path / "run" / "report.txt").read_text().splitlines()
    row = next(ln for ln in text if ln.startswith("Det1,"))
    proton, electron, neutron, photon = (float(v) for v in row.split(",")[1:])
    by = r.dose_by_species("rad")
    assert by["proton"][0] == pytest.approx(proton, rel=1e-6)
    assert by["electron"][0] == pytest.approx(electron, rel=1e-6)
    assert by["photon"][0] == pytest.approx(photon, rel=1e-6)
    assert r.dose()[0] == pytest.approx(proton + electron + neutron + photon, rel=1e-6)
    assert proton > 0 and electron > 0
    for name in ("geometry.mcnp", "config.toml", "command.txt", "engine.log", "report.json"):
        assert (tmp_path / "run" / name).is_file()
    assert r.workdir == (tmp_path / "run").resolve()


def test_temporary_workdir_is_removed(engine):
    r = srtc.adjoint(small_shell(), [trapped_protons()], histories=500, engine=engine)
    assert r.workdir is None and "detector-report" in r.log
    assert r.dose_se()[0] > 0


def test_adjoint_agrees_with_1d_forward_for_protons(engine):
    protons = trapped_protons()
    r = srtc.adjoint(small_shell(0.2), [protons], histories=20000, engine=engine)
    curve = srtc.dose_depth_curve(protons, material="al", depths_mm=[2.0], histories_per_bin=2000,
                                  transport_geometry="spherical_4pi", engine=engine)
    assert r.dose()[0] == pytest.approx(curve["dose (rad/day)"][0], rel=0.10)


def test_fluence_behind_a_negligible_shield_is_the_source(engine):
    # 10 um of aluminium does nothing to protons above 30 MeV, so the fluence a
    # custom response sees must be the omnidirectional source fluence.
    protons = trapped_protons()
    geo = srtc.Geometry()
    geo.add_shell(1.0, 0.001, "aluminum")
    geo.add_detector((0, 0, 0))
    r = srtc.adjoint(geo, [protons], histories=20000, engine=engine)
    above = srtc.Response.from_function(lambda e, p: (e > 30.0) * 1.0, particles=("proton",))
    assert r.fold(above)[0] == pytest.approx(protons.integral(30.0, None), rel=0.10)
    energy, flux = r.flux("proton")
    # Per MeV: one group scatters by 30%, so compare the mean over 50-300 MeV.
    band = (energy > 50.0) & (energy < 300.0)
    assert np.mean(flux[0, band] / protons(energy[band])) == pytest.approx(1.0, abs=0.25)


def test_deck_file_gives_the_same_answer_as_the_builder(engine, tmp_path):
    geo = small_shell()
    protons = trapped_protons()
    built = srtc.adjoint(geo, [protons], histories=1000, seed=3, engine=engine)
    deck = geo.write(tmp_path / "shell.mcnp", engine.materials)
    from_file = srtc.adjoint(deck, [protons], histories=1000, seed=3, engine=engine)
    np.testing.assert_allclose(from_file.dose(), built.dose(), rtol=1e-12)
    # detectors added from Python to an existing deck are scored too
    loaded = srtc.DeckGeometry.from_file(deck)
    loaded.add_detector((0.01, 0, 0), "second")
    two = srtc.adjoint(loaded, [protons], histories=1000, seed=3, engine=engine)
    assert two.detector_names == ["centre", "second"]


def test_many_generated_detectors(engine):
    geo = srtc.Geometry()
    block = geo.add(srtc.Box.centered((2, 2, 2)), "aluminum", "block")
    dets = geo.add_detectors(srtc.points.line((0, 0, -1), (0, 0, 1), 5), inside=block)
    assert len(dets) == 3
    r = srtc.adjoint(geo, [trapped_protons()], histories=20000, engine=engine)
    dose = r.dose()
    assert dose.shape == (3,) and np.all(dose > 0)
    assert dose[1] < 0.5 * (dose[0] + dose[2])        # the centre is the best shielded
    assert dose[0] == pytest.approx(dose[2], rel=0.25)  # mirror-image points


def test_engine_error_bar_matches_the_spread_between_seeds(engine):
    # The engine's own standard error must be the size of the scatter actually
    # seen between independent runs -- for the dose and for a custom response.
    geo = small_shell()
    above = srtc.Response.from_function(lambda e, p: (e > 30.0) * 1.0, particles=("proton",))
    runs = [srtc.adjoint(geo, [trapped_protons()], histories=2000, seed=s, engine=engine)
            for s in range(1, 9)]
    for value, stated in (
        (np.array([r.dose()[0] for r in runs]), np.mean([r.dose_se()[0] for r in runs])),
        (np.array([r.fold(above)[0] for r in runs]), np.mean([r.fold_se(above)[0] for r in runs])),
    ):
        scatter = value.std(ddof=1)
        assert 0 < stated < 0.5 * value.mean()
        assert 0.4 < stated / scatter < 2.5          # 8 runs fix the scatter to ~25 %


def test_replicate_gives_an_error_bar(engine):
    geo = small_shell()
    r = srtc.replicate(lambda seed: srtc.adjoint(geo, [trapped_protons()], histories=500, seed=seed,
                                                 engine=engine), 3)
    assert r.meta["combined_runs"] == 3
    assert 0 < r.dose_se()[0] < 0.5 * r.dose()[0]


def test_forward_beam(engine, tmp_path):
    geo = srtc.Geometry("beam")
    geo.add(srtc.Sphere(3.0), "aluminum", "target")
    core = geo.add(srtc.Sphere(0.5), "silicon", "core")
    geo.add_volume_detector(core, "core_tally")
    f = srtc.forward(geo, srtc.Beam("proton", 100.0, (0, 0, -20), (0, 0, 1)), histories=5000,
                     mesh_tallies=[srtc.MeshTally("map", (-3, -3, -3), (6, 6, 6), (4, 4, 4))],
                     engine=engine, workdir=tmp_path / "fwd")
    d = f.detector("core_tally")
    assert d.dose > 0 and d.dose_se > 0
    assert d.units["flux"].endswith("/source")
    species = f.species_flux("core_tally")
    assert species["proton"][0] > 10 * species["neutron"][0] > 0
    assert sum(v for v, _ in species.values()) == pytest.approx(d.flux_total, rel=0.02)
    assert f.mesh_files["map"].is_file()
    # one response over the flux: counting every proton reproduces the proton flux
    count = srtc.Response.from_function(lambda e, p: 1.0, particles=("proton",))
    assert f.fold(count, "core_tally")[0] == pytest.approx(species["proton"][0])


def test_forward_environment_agrees_with_adjoint(engine):
    # Protons above 20 MeV behind 10 um of aluminium: the shield is transparent,
    # so the flux in a small silicon ball is the source fluence, and the forward
    # ball dose must match the adjoint point dose. This pins the environment
    # normalisation (the engine tallies per source particle; forward() converts).
    e = np.geomspace(20.0, 400.0, 30)
    protons = srtc.Spectrum(e, 1.0e8 * e**-1.5, "proton")
    geo = srtc.Geometry()
    geo.add_shell(1.0, 0.001, "aluminum")
    ball = geo.add(srtc.Sphere(0.2), "silicon", "ball")
    geo.add_volume_detector(ball)
    geo.add_detector((0, 0, 0))
    f = srtc.forward(geo, srtc.Environment(protons), histories=200000, engine=engine)
    d = f.detector("ball")
    assert d.units["dose"] == "MeV/g per time unit"
    assert d.flux_total == pytest.approx(protons.integral(), rel=0.15)
    a = srtc.adjoint(geo, [protons], histories=20000, engine=engine)
    assert d.dose == pytest.approx(a.dose("MeV/g")[0], rel=0.20)
    assert d.dose_rad == pytest.approx(a.dose("rad")[0], rel=0.20)


def test_point_source_and_existing_deck(engine, tmp_path):
    geo = srtc.Geometry()
    ball = geo.add(srtc.Sphere(0.5), "silicon", "ball")
    geo.add_volume_detector(ball)
    f = srtc.forward(geo, srtc.PointSource("proton", 100.0, (0, 0, 0)), histories=1000, engine=engine)
    d = f.detector("ball")
    assert d.dose > 0 and d.units["dose"] == "MeV/g/source"
    with pytest.raises(srtc.SrtcError, match="environment"):
        f.per_unit_fluence()
    # a hand-written 1D deck through run_deck
    trapped_protons().write_csv(tmp_path / "p.csv")
    (tmp_path / "a.deck").write_text(
        "SPECTRUM PARTICLE=PROTON FILE=p.csv\nSHIELD MATERIAL=AL\n"
        f"DETECTOR MATERIAL=SI THICKNESS_CM=0.01\nPHYSICS DATA_DIR={engine.data_dir}\n")
    srtc.run_deck(tmp_path / "a.deck", tmp_path / "out" / "results.out",
                  extra_args=["--depth-g-cm2", "0.54", "--histories-per-bin", "200"], engine=engine)
    rows = (tmp_path / "out" / "results_dose.out").read_text().splitlines()
    table = srtc.TableResult.from_csv_text("\n".join(rows))
    assert table["dose_rad_day"][0] > 0 and table["depth_g_cm2"][0] == 0.54


def test_forward_and_adjoint_share_one_energy_mesh(engine):
    geo = srtc.Geometry()
    core = geo.add(srtc.Sphere(0.5), "silicon")
    geo.add_volume_detector(core)
    geo.add_detector((0, 0, 0))
    f = srtc.forward(geo, srtc.Beam("proton", 50.0, (0, 0, -5), (0, 0, 1)), histories=200, engine=engine)
    a = srtc.adjoint(geo, [trapped_protons()], histories=200, engine=engine)
    for species in ("electron", "photon", "proton", "neutron"):
        block = a.groups.block(species)
        assert f.groups.block(species) == block
        # the forward tally stores centre and width; the bounds recovered from
        # them must be the bounds the adjoint report states outright
        np.testing.assert_allclose(f.groups.lower_mev[block], a.groups.lower_mev[block], rtol=1e-6)
        np.testing.assert_allclose(f.groups.upper_mev[block], a.groups.upper_mev[block], rtol=1e-6)


def test_raytrace_agrees_with_1d_forward_for_protons(engine):
    protons = trapped_protons()
    geo = srtc.Geometry()
    geo.add_shell(2.0, 0.2, "aluminum")
    rt = srtc.raytrace(geo, [protons], (0, 0, 0), n_azimuth=36, n_polar=18, engine=engine)
    assert rt["min_depth_g_cm2"][0] == pytest.approx(0.2 * 2.6989, rel=1e-3)
    assert rt["max_depth_g_cm2"][0] == pytest.approx(0.2 * 2.6989, rel=1e-3)
    curve = srtc.dose_depth_curve(protons, material="al", depths_mm=[2.0], histories_per_bin=2000,
                                  transport_geometry="spherical_4pi", engine=engine)
    assert rt["dose_proton"][0] == pytest.approx(curve["dose (rad/day)"][0], rel=0.05)
    assert "thickness" in rt.sections


def test_dose_depth_curve_falls_with_depth(engine):
    c = srtc.dose_depth_curve(trapped_protons(), depths_mm=[1, 2, 5], histories_per_bin=500,
                              spectra=True, engine=engine)
    dose = c["dose (rad/day)"]
    assert dose[0] > dose[1] > dose[2] > 0
    assert "spectra" in c.sections and len(c.sections["spectra"]) > 0


def test_missing_library_material_is_refused_before_running(engine):
    missing = next(m for m in engine.materials if not engine.materials.in_library(m))
    geo = srtc.Geometry()
    geo.add(srtc.Sphere(1.0), missing.slug)
    geo.add_detector((0, 0, 0))
    with pytest.raises(srtc.MissingLibraryMaterial, match=missing.slug):
        srtc.adjoint(geo, [trapped_protons()], engine=engine)


def test_engine_errors_carry_the_engines_message(engine):
    with pytest.raises(srtc.EngineError) as err:
        srtc.cli("raytrace", "-i", "/nonexistent/deck", engine=engine)
    assert err.value.returncode != 0 and "nonexistent" in str(err.value)


def test_no_detectors_is_an_error(engine):
    geo = srtc.Geometry()
    geo.add(srtc.Sphere(1.0), "aluminum")
    with pytest.raises(srtc.GeometryError, match="point detectors"):
        srtc.adjoint(geo, [trapped_protons()], engine=engine)
    with pytest.raises(srtc.GeometryError, match="volume"):
        srtc.forward(geo, srtc.Beam("proton", 10.0, (0, 0, -5), (0, 0, 1)), engine=engine)


# -- keep_loaded: one engine process for many runs ---------------------------


def kept(engine):
    return srtc.Engine(engine.binary, engine.data_dir, jobs=4, keep_loaded=True)


def test_kept_engine_gives_the_same_numbers_as_separate_runs(engine):
    geo = small_shell()
    sources = [trapped_protons(), trapped_electrons()]
    apart = srtc.Engine(engine.binary, engine.data_dir, jobs=4)
    want = [srtc.adjoint(geo, sources, histories=300, seed=s, engine=apart) for s in (1, 2)]
    with kept(engine) as eng:
        # Seed 1 twice: the second run reads nothing from disk and must not
        # differ from the first for it.
        got = [srtc.adjoint(geo, sources, histories=300, seed=s, engine=eng) for s in (1, 2, 1)]
        assert len(eng._idle_workers) == 1
        process = eng._idle_workers[0].proc
    assert process.poll() == 0 and not eng._idle_workers
    for a, b in zip(want + want[:1], got):
        assert a.dose().tolist() == b.dose().tolist()
        assert a.dose_se().tolist() == b.dose_se().tolist()
        for species in ("proton", "electron", "photon"):
            assert a.dose_by_species()[species].tolist() == b.dose_by_species()[species].tolist()
    assert "detector-report" in got[0].log


def test_kept_engine_reports_errors_and_carries_on(engine):
    with kept(engine) as eng:
        with pytest.raises(srtc.EngineError) as err:
            srtc.cli("raytrace", "-i", "/nonexistent/deck", engine=eng)
        assert err.value.returncode != 0 and "nonexistent" in str(err.value)
        with pytest.raises(srtc.EngineError, match="unrecognized subcommand"):
            eng.run(["no-such-command"])
        process = eng._idle_workers[0].proc
        r = srtc.adjoint(small_shell(), [trapped_protons()], histories=200, engine=eng)
        assert r.dose()[0] > 0
        assert eng._idle_workers[0].proc is process
        # Standard output comes back as it does from a separate run.
        assert '"schema": "srtc.info/1"' in eng.run(["info", "--no-materials"]).stdout


def test_kept_engine_is_replaced_when_its_settings_change(engine, monkeypatch):
    with kept(engine) as eng:
        eng.run(["info", "--no-materials"])
        first = eng._idle_workers[0].proc
        eng.run(["info", "--no-materials"])
        assert eng._idle_workers[0].proc is first
        # A process read its environment when it started.
        monkeypatch.setenv("SRTC_ADJ_TL_CONV", "1")
        eng.run(["info", "--no-materials"])
        assert eng._idle_workers[0].proc is not first and first.poll() is not None
        # Variables for one run only, and `data` commands, run on their own.
        second = eng._idle_workers[0].proc
        eng.run(["info", "--no-materials"], env={"SRTC_PROGRESS": "1"})
        eng.run(["data", "status", "--data-dir", engine.data_dir])
        assert eng._idle_workers == [eng._idle_workers[0]] and eng._idle_workers[0].proc is second


def test_kept_engine_runs_cases_side_by_side(engine):
    geo = small_shell()
    with kept(engine) as eng:
        one = srtc.replicate(lambda s: srtc.adjoint(geo, [trapped_protons()], histories=200, seed=s, engine=eng), 4)
        many = srtc.replicate(
            lambda s: srtc.adjoint(geo, [trapped_protons()], histories=200, seed=s, engine=eng), 4, parallel=3
        )
        assert 1 <= len(eng._idle_workers) <= 3
    assert one.dose().tolist() == many.dose().tolist()
