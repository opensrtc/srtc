import numpy as np
import pytest

import srtc
from srtc import points


def test_grid_spacing_is_centred_and_off_the_faces():
    g = points.grid((0, 0, 0), (1, 1, 1), spacing=0.5)
    assert g.shape == (8, 3)
    assert sorted(set(g[:, 0])) == [0.25, 0.75]


def test_grid_shape():
    g = points.grid((0, 0, 0), (2, 2, 2), shape=(3, 1, 2))
    assert g.shape == (6, 3)
    assert sorted(set(g[:, 0])) == [0.0, 1.0, 2.0]
    assert set(g[:, 1]) == {1.0}
    with pytest.raises(srtc.GeometryError):
        points.grid((0, 0, 0), (1, 1, 1))


def test_line():
    np.testing.assert_allclose(points.line((0, 0, 0), (0, 0, 1), 3)[:, 2], [0, 0.5, 1])
    np.testing.assert_allclose(points.line((0, 0, 0), (0, 0, 1), 2, endpoints=False)[:, 2], [0.25, 0.75])


def test_circle_lies_in_plane_at_radius():
    c = points.circle((1, 2, 3), 2.0, 12, normal=(1, 1, 0))
    rel = c - np.array([1, 2, 3])
    np.testing.assert_allclose(np.linalg.norm(rel, axis=1), 2.0)
    np.testing.assert_allclose(rel @ np.array([1, 1, 0]), 0.0, atol=1e-12)


def test_sphere_surface_is_uniform_enough():
    s = points.sphere_surface((0, 0, 0), 3.0, 500)
    np.testing.assert_allclose(np.linalg.norm(s, axis=1), 3.0)
    np.testing.assert_allclose(s.mean(axis=0), 0.0, atol=0.02)
    assert abs((s[:, 2] > 0).mean() - 0.5) < 0.01


def test_depths_below():
    d = points.depths_below((0, 0, 10), (0, 0, -2), [0.1, 1.0])
    np.testing.assert_allclose(d, [[0, 0, 9.9], [0, 0, 9.0]])
