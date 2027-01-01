"""CAD assemblies: the design tree, materials per part, detectors per instance.

Most tests read a hand-written import report, so they need no binary. The last
ones convert a real STEP file and run it, and need ``srtc-cad`` as well as the
engine."""

import json
import os
from pathlib import Path

import numpy as np
import pytest

import srtc
from srtc.cad import _find_cad_binary

ROOT = Path(__file__).resolve().parents[2]


def _part(pid, name, lo, hi, outcome="clean", volume=1.0):
    empty = outcome == "failed"
    return {
        "id": pid, "name": name, "outcome": outcome, "warnings": [],
        "mesh": {"watertight": outcome in ("clean", "healed"), "volume_cm3": 0.0 if empty else volume,
                 "bbox_min": [None] * 3 if empty else lo, "bbox_max": [None] * 3 if empty else hi},
    }


def _place(path, proto, shift=(0, 0, 0), rot_z_90=False):
    r = [[0, -1, 0], [1, 0, 0], [0, 0, 1]] if rot_z_90 else [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    return {"path": path, "prototype": proto,
            "transform_cm": [v for row, t in zip(r, shift) for v in (*row, t)]}


@pytest.fixture
def artifact(tmp_path):
    """A board with two identical chips (one rotated), four screws in two
    sub-assemblies, and a sketch-only part that failed to import."""
    report = {
        "source_file": "unit/board.step",
        "parts": [
            _part("p0000", "Board", [0, 0, 0], [10, 8, 0.2], volume=16.0),
            _part("p0001", "FPGA-U7", [0, 0, 0], [2, 1, 0.4], volume=0.8),
            _part("p0002", "Screw M3", [-0.1, -0.1, 0], [0.1, 0.1, 1.0], "degraded", 0.03),
            _part("p0003", "Sketch", None, None, "failed"),
        ],
        "assembly": {"instances": [
            _place("unit/Board", "p0000"),
            _place("unit/FPGA-U7", "p0001", (1, 1, 0.2)),
            _place("unit/Sketch", "p0003"),
            _place("unit/FPGA-U7", "p0001", (8, 2, 0.2), rot_z_90=True),
            _place("unit/left/Screw M3", "p0002", (0.5, 0.5, 0)),
            _place("unit/left/Screw M3", "p0002", (0.5, 7.5, 0)),
            _place("unit/right/Screw M3", "p0002", (9.5, 0.5, 0)),
            _place("unit/right/Screw M3", "p0002", (9.5, 7.5, 0)),
        ]},
    }
    out = tmp_path / "board.geo"
    out.mkdir()
    (out / "import_report.json").write_text(json.dumps(report))
    return out


def test_instances_are_grouped_under_their_part(artifact):
    asm = srtc.Assembly.load(artifact)
    assert len(asm.parts) == 4 and len(asm.instances) == 7
    assert [len(p.instances) for p in asm.parts] == [1, 2, 4, 0]
    assert [i.index for i in asm.instances] == list(range(7))
    assert asm.part("fpga*").instances == asm.instances_of("p0001")
    assert asm.space_region_id == 7


def test_failed_parts_keep_the_artifact_instance_numbers(artifact):
    """The sketch has no mesh and is left out, but the instances after it must
    still select their own entry of the artifact (`instance=3`, not 2)."""
    asm = srtc.Assembly.load(artifact)
    assert [i._selector for i in asm.instances[:3]] == ["instance=0", "instance=1", "instance=3"]
    assert any("Sketch" in line and "left out" in line for line in asm.problems())
    assert any("Screw M3" in line and "not closed" in line for line in asm.problems())


def test_the_tree_collapses_repeats(artifact):
    asm = srtc.Assembly.load(artifact)
    tree = asm.tree()
    assert tree.name == "unit" and len(tree.instances()) == 7
    assert [c.name for c in tree.children if c.instance is None] == ["left", "right"]
    text = asm.tree_text()
    assert "FPGA-U7 [p0001] ×2" in text
    assert "Screw M3 [p0002] ×2" in text and "!degraded" in text
    assert len(asm.find_instances("*/left/*")) == 2


def test_a_material_set_on_a_part_reaches_every_instance(artifact, catalogue):
    asm = srtc.Assembly.load(artifact)
    assert [p.name for p in asm.unassigned()] == ["Board", "FPGA-U7", "Screw M3"]
    with pytest.raises(srtc.GeometryError, match="no material"):
        asm.build(catalogue)

    report = asm.assign_materials({"*screw*": "iron", "fpga*": "silicon", "*gasket*": "tungsten"})
    assert [len(v) for v in report.values()] == [1, 1, 0, 2]      # gasket: nothing; unmatched: board, sketch
    assert {p.name for p in report["(unmatched)"]} == {"Board", "Sketch"}
    asm.set_material("Board", None)                               # void
    assert asm.unassigned() == []
    assert all(i.material == "iron" for i in asm.instances_of("*screw*"))

    asm.set_instance_material(asm.find_instances("*/right/*"), "tungsten")
    cells = [l for l in asm.build(catalogue).text.splitlines() if "imp=1.0" in l and "$ unit/" in l]
    assert [l.split()[1] for l in cells] == ["0", "88", "88", "271", "271", "269", "269"]
    assert asm.materials_used() == ["silicon", "iron", "tungsten"]
    mass = asm.mass_table(catalogue)
    assert mass["silicon"] == pytest.approx(2 * 0.8 * 2.33)

    with pytest.raises(srtc.GeometryError, match="no part matches"):
        asm.set_material("*gasket*", "iron")


def test_parts_are_found_and_placed(artifact):
    asm = srtc.Assembly.load(artifact)
    fpga, = asm.find_parts("fpga*")
    assert isinstance(fpga, srtc.Part) and fpga.usable and not asm.part("Sketch").usable
    assert asm.find_parts("*nothing*", missing_ok=True) == []
    second = fpga.instances[1]
    assert isinstance(second, srtc.Instance) and isinstance(asm.tree(), srtc.TreeNode)
    np.testing.assert_allclose(second.to_world([fpga.local_center])[0], [7.5, 3, 0.4])


def test_parts_describe_themselves(artifact, catalogue, tmp_path):
    asm = srtc.Assembly.load(artifact)
    table = asm.parts_table()
    assert "p0001" in table and "FPGA-U7" in table and "degraded" in table
    np.testing.assert_allclose(asm.part("fpga*").size_cm, 2 * asm.part("fpga*").local_center)
    lo, hi = asm.instances[1].bounds()
    np.testing.assert_allclose(asm.instances[1].center, 0.5 * (lo + hi))
    assert "FPGA-U7" in repr(asm.part("fpga*")) and "Assembly" in repr(asm) and repr(asm.instances[0])
    asm.set_material("*", "iron")
    asm.add_detector((0, 0, 0), name="a")
    assert asm.write(tmp_path / "unit.mcnp", catalogue).read_text() == asm.to_deck(catalogue)
    asm.clear_detectors()
    assert len(asm.detector_positions()) == 0


def test_detectors_follow_each_instance_transform(artifact):
    asm = srtc.Assembly.load(artifact)
    dets = asm.add_detectors("FPGA*")
    assert [d.name for d in dets.values()] == ["FPGA-U7_1", "FPGA-U7_2"]
    # Local centre (1, 0.5, 0.2): shifted for the first, rotated 90° about z
    # then shifted for the second.
    np.testing.assert_allclose(asm.detector_positions(), [[2, 1.5, 0.4], [7.5, 3, 0.4]])
    top = asm.add_detectors("p0002", local_point=(0, 0, 1.0), offset=(0, 0, -0.05), prefix="screw")
    assert len(top) == 4 and list(top.values())[3].position == pytest.approx((9.5, 7.5, 0.95))
    assert list(top)[0].path == "unit/left/Screw M3"
    with pytest.raises(srtc.GeometryError, match="no transported instance"):
        asm.add_detectors("Sketch")


def test_the_deck_places_every_instance(artifact, catalogue):
    asm = srtc.Assembly.load(artifact)
    asm.set_material("*", "aluminum")
    asm.add_detectors("FPGA*")
    vols = asm.add_volume_detectors("Board")
    deck = asm.build(catalogue)
    lines = deck.text.splitlines()
    mesh = [l for l in lines if " MESH " in l]
    assert len(mesh) == 7 and mesh[2].split()[:4] == [
        "3", "MESH", f"file={artifact.resolve() / 'geometry.h5'}", "instance=3"]
    assert (deck.space_region_id, deck.world_region_id, deck.n_regions) == (7, 8, 9)
    assert any(l.startswith("8 0 -8 1 2 3 4 5 6 7 ") for l in lines)
    fc1 = next(l for l in lines if l.startswith("FC1 ")).split()
    assert fc1[:5] == ["FC1", "NAME", "FPGA-U7_1", "TYPE", "POINT"]
    assert [float(v) for v in fc1[5:]] == pytest.approx([2, 1.5, 0.4])
    assert f"FC3 NAME Board TYPE VOLUME region_id={list(vols)[0].region_id}" in lines
    assert deck.material_ids == [182]
    centre, radius = asm.world_sphere()
    assert np.linalg.norm(np.array([10, 8, 1.0]) - centre) < radius


def test_a_file_without_a_tree_places_each_part_once(tmp_path, catalogue):
    out = tmp_path / "flat.geo"
    out.mkdir()
    (out / "import_report.json").write_text(json.dumps({"source_file": "flat.igs", "parts": [
        _part("p0000", "body_0", [0, 0, 0], [1, 1, 1]), _part("p0001", "body_1", [2, 0, 0], [3, 1, 1])]}))
    asm = srtc.Assembly.load(out)
    assert [i._selector for i in asm.instances] == ["part=p0000", "part=p0001"]
    asm.set_material("body_*", "aluminum")
    assert "part=p0001" in asm.build(catalogue).text
    assert "body_0 [p0000]" in asm.tree_text()


def test_a_directory_that_is_not_an_artifact_says_so(tmp_path):
    with pytest.raises(srtc.CadImportError, match="not an srtc-cad artifact"):
        srtc.Assembly.load(tmp_path)
    with pytest.raises(srtc.CadImportError, match="no such CAD file"):
        srtc.Assembly.import_cad(tmp_path / "missing.step")


def _cad_binary():
    """The srtc-cad binary. Skips without one, unless SRTC_REQUIRE_CAD=1 (the CI
    jobs that build it)."""
    try:
        return _find_cad_binary(None)
    except srtc.EngineNotFound as err:
        if os.environ.get("SRTC_REQUIRE_CAD") == "1":
            raise
        pytest.skip(f"no srtc-cad: {err}")


@pytest.fixture(scope="session")
def as1(tmp_path_factory):
    _cad_binary()
    out = tmp_path_factory.mktemp("as1") / "as1.geo"
    return srtc.Assembly.import_cad(ROOT / "examples" / "step" / "as1_assembly.stp", out=out)


def test_a_real_step_file_keeps_its_tree(as1):
    assert len(as1.parts) == 5 and len(as1.instances) == 18
    assert len(as1.part("nut").instances) == 8 and len(as1.part("bolt").instances) == 6
    # Two placements of a sub-assembly are two nodes, shown once with a count.
    text = as1.tree_text()
    assert "l-bracket-assembly/  (7 instance(s)) ×2" in text
    assert "nut-bolt-assembly/  (2 instance(s)) ×3" in text
    assert len(as1.tree().children) == 4
    # Reopening is not a second conversion.
    again = srtc.Assembly.import_cad(ROOT / "examples" / "step" / "as1_assembly.stp", out=as1.artifact)
    assert len(again.instances) == 18


def test_an_iges_file_keeps_its_subfigures(tmp_path):
    cad = _cad_binary()
    import subprocess

    subprocess.run([str(cad), "make-test-step", str(tmp_path / "asm.igs"), "--shape", "subfigures"],
                   check=True, capture_output=True)
    asm = srtc.Assembly.import_cad(tmp_path / "asm.igs")
    assert [(p.name, len(p.instances)) for p in asm.parts] == [("bracket", 2), ("pin", 4)]
    text = asm.tree_text()
    assert "bracket/  (3 instance(s)) ×2" in text and "pin/  (1 instance(s)) ×2" in text
    pins = asm.add_detectors("pin")
    # Pin centre (2.5, 2.5, 2.5) mm, placed at (20, 10, 0) mm in a bracket that is
    # turned 90° about z and moved: x' = -y + 100 mm, y' = x, z' = z + 7 mm.
    np.testing.assert_allclose(list(pins.values())[3].position, (8.75, 2.25, 0.95), atol=1e-9)


@pytest.mark.engine
def test_a_detector_in_every_instance_runs(as1, engine):
    as1.clear_detectors()
    as1.assign_materials({"nut": "iron", "bolt": "iron"}, default="aluminum")
    dets = as1.add_detectors("bolt", local_point=as1.part("bolt").local_center)
    protons = srtc.Spectrum.from_file(ROOT / "geant4/sphere_dose/spectra/ap9_proton.txt", "proton")
    run = srtc.adjoint(as1, [protons], histories=300, seed=1, engine=engine)
    dose = run.dose("rad")
    assert len(dose) == len(dets) == 6 and np.all(dose > 0)
