import numpy as np
import pytest

import srtc
from srtc import Box, Cylinder, Geometry, OrientedBox, Sphere


def cells(deck):
    """{cell id: (material id, expression tokens)} for the cell cards of a deck."""
    out = {}
    section = None
    for line in deck.splitlines():
        if line.startswith("c "):
            section = line.split()[1]
            continue
        if section != "cells":
            continue
        body = line.split("$")[0].split()
        expr = [t for t in body[1:] if not t.startswith("imp")]
        mat = int(expr[0])
        out[int(body[0])] = (mat, expr[1:] if mat == 0 else expr[2:])
    return out


def test_shell_deck(catalogue):
    geo = Geometry("shell")
    shell, interior = geo.add_shell(5.0, 0.2, "al", name="hull")
    geo.add_detector((0, 0, 0), "centre")
    deck = geo.build(catalogue)
    c = cells(deck.text)
    assert c[1] == (182, ["-1", "2"])      # aluminium outside the interior sphere
    assert c[2] == (0, ["-2"])             # void interior
    assert c[3] == (0, ["-3", "1", "2"])   # space: inside world, outside both
    assert c[4] == (0, ["3"])              # outside world
    assert [ln for ln in deck.text.splitlines() if "imp=0.0" in ln] == ["4 0 3 imp=0.0   $ outside world"]
    assert "FC1 NAME centre TYPE POINT 0.0 0.0 0.0" in deck.text
    assert (deck.space_region_id, deck.world_region_id, deck.n_regions) == (2, 3, 4)
    assert deck.material_ids == [182]
    assert shell.region_id == 0 and interior.region_id == 1
    assert geo.space_region_id == 2


def test_only_overlapping_later_bodies_are_cut_out(catalogue):
    geo = Geometry()
    geo.add(Box((0, 0, 0), (1, 1, 1)), "al")
    geo.add(Box((5, 5, 5), (6, 6, 6)), "fe")           # far away: must not appear in cell 1
    geo.add(Sphere(0.25, (0.5, 0.5, 0.5)), "w")        # inside the first box
    c = cells(geo.build(catalogue).text)
    assert c[1] == (182, ["-1", "3"])
    assert c[2] == (271, ["-2"])
    assert c[3] == (269, ["-3"])


def test_world_encloses_everything(catalogue):
    geo = Geometry()
    geo.add(Box((-10, -1, -1), (30, 1, 1)), "al")
    centre, radius = geo.world_sphere()
    np.testing.assert_allclose(centre, [10, 0, 0])
    assert radius == 40.0
    geo.world = ((0, 0, 0), 5.0)
    with pytest.raises(srtc.GeometryError, match="world sphere"):
        geo.build(catalogue)


def test_locate_follows_later_wins():
    geo = Geometry()
    outer = geo.add(Sphere(10.0), "al", "outer")
    inner = geo.add(Sphere(5.0), None, "inner")
    found = geo.locate([(0, 0, 0), (7, 0, 0), (20, 0, 0)])
    assert found == [inner, outer, None]
    # `inside` excludes the later body and honours the margin on both surfaces
    pts = np.array([(0, 0, 0), (5.0005, 0, 0), (7, 0, 0), (9.9995, 0, 0)])
    assert geo.inside(outer, pts, margin=0.001).tolist() == [False, False, True, False]


@pytest.mark.parametrize(
    "shape, inside, outside",
    [
        (Sphere(2.0, (1, 0, 0)), (2.5, 0, 0), (3.5, 0, 0)),
        (Box((0, 0, 0), (1, 2, 3)), (0.5, 1.9, 2.9), (0.5, 2.1, 1.0)),
        (Cylinder((0, 0, 0), (0, 0, 4), 1.0), (0.9, 0, 3.9), (0, 1.1, 2)),
        (Cylinder((0, 0, 0), (3, 0, 0), 1.0), (2.9, 0.9, 0), (3.1, 0, 0)),
        (OrientedBox((0, 0, 0), (1, 1, 0), (-1, 1, 0), (0, 0, 2)), (0, 1, 1), (0.9, 0, 1)),
    ],
)
def test_shapes_contain_and_bound(shape, inside, outside):
    assert shape.contains([inside])[0]
    assert not shape.contains([outside])[0]
    lo, hi = shape.bounds()
    assert np.all(lo <= np.array(inside)) and np.all(np.array(inside) <= hi)
    # the bound must enclose points sampled on/inside the shape
    rng = np.random.default_rng(1)
    pts = lo + (hi - lo) * rng.random((2000, 3))
    kept = pts[shape.contains(pts)]
    assert len(kept) > 10
    span = hi - lo
    # ...and be tight: sampled interior points reach near every face
    assert np.all(kept.min(axis=0) - lo < 0.25 * span)
    assert np.all(hi - kept.max(axis=0) < 0.25 * span)


def test_surface_cards():
    assert Sphere(2.0, (1, 0, -1)).card() == "SPH 1.0 0.0 -1.0 2.0"
    assert Box((0, 1, 2), (3, 4, 5)).card() == "RPP 0.0 3.0 1.0 4.0 2.0 5.0"
    assert Cylinder((0, 0, 0), (0, 0, 4), 1.5).card() == "RCC 0.0 0.0 0.0 0.0 0.0 4.0 1.5"
    assert Box.centered((2, 4, 6), (1, 1, 1)).lower == (0.0, -1.0, -2.0)


def test_add_detectors_filters_to_a_body_with_margin():
    geo = Geometry()
    slab = geo.add(Box((0, 0, 0), (1, 1, 1)), "al")
    pts = srtc.points.line((0.5, 0.5, 0.0), (0.5, 0.5, 2.0), 5)   # z = 0, .5, 1, 1.5, 2
    dets = geo.add_detectors(pts, prefix="p", inside=slab)
    assert [d.position[2] for d in dets] == [0.5]                 # boundary points dropped
    assert dets[0].name == "p001" and dets[0].id == 1
    np.testing.assert_allclose(geo.detector_positions(), [[0.5, 0.5, 0.5]])


def test_names_are_unique_and_safe(catalogue):
    geo = Geometry()
    geo.add(Sphere(1.0), "al", "my part")
    with pytest.raises(srtc.GeometryError):
        geo.add(Sphere(2.0), "al", "my part")
    assert geo.bodies[0].name == "my_part"
    geo.add_detector((0, 0, 0), "a b")
    assert "NAME a_b TYPE" in geo.build(catalogue).text
    # a detector may share a body's name, but not another detector's
    geo.add_detector((0, 0, 0.1), "my part")
    with pytest.raises(srtc.GeometryError, match="detector named"):
        geo.add_detector((0, 0, 0.2), "a b")
    geo.clear_detectors()
    assert geo.add_detector((0, 0, 0), "a b").id == 1


def test_unknown_material_is_reported(catalogue):
    geo = Geometry()
    geo.add(Sphere(1.0), "unobtainium")
    with pytest.raises(srtc.UnknownMaterial):
        geo.build(catalogue)


def test_volume_detector_card(catalogue):
    geo = Geometry()
    geo.add(Sphere(10.0), "fe")
    si = geo.add(Sphere(1.0), "si", "si")
    geo.add_volume_detector(si)
    assert "FC1 NAME si TYPE VOLUME region_id=1" in geo.build(catalogue).text


def test_deck_geometry_appends_detectors():
    text = "1 so 5\n2 so 20\nc cells\n10 182 -2.7 -1 imp=1.0\n20 0 1 -2 imp=1.0\n30 0 2 imp=0.0\nFC3 NAME old TYPE POINT pos=1,2,3\n"
    geo = srtc.DeckGeometry(text)
    assert geo.existing_point_detectors[0].position == (1.0, 2.0, 3.0)
    det = geo.add_detector((0, 0, 1))
    assert det.id == 4
    out = geo.to_deck()
    assert out.startswith(text.rstrip("\n"))
    assert out.rstrip().endswith("FC4 NAME det4 TYPE POINT 0.0 0.0 1.0")
    assert geo.detector_positions().shape == (2, 3)
