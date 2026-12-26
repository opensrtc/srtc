"""The smooth colour map: what is drawn between the detectors, and the file."""

import xml.etree.ElementTree as ET

import numpy as np
import pytest

import srtc
from srtc.colormap import contour_lines, nice_levels, smooth

X, Y = np.arange(5.0), np.arange(4.0) * 0.5


def field(seed=0):
    return np.exp(np.random.default_rng(seed).normal(size=(len(Y), len(X))))


@pytest.mark.parametrize("log", [True, False])
def test_the_surface_passes_through_every_detector_and_stays_between_them(log):
    grid = field()
    np.testing.assert_allclose(smooth(X, Y, grid, X, Y, log), grid, rtol=1e-12)
    fx, fy = np.linspace(0, 4, 81), np.linspace(0, 1.5, 61)
    fine = smooth(X, Y, grid, fx, fy, log)
    for j in range(len(Y) - 1):
        for i in range(len(X) - 1):
            cell = grid[j : j + 2, i : i + 2]
            part = fine[20 * j : 20 * j + 21, 20 * i : 20 * i + 21]
            assert part.min() >= cell.min() * (1 - 1e-9) and part.max() <= cell.max() * (1 + 1e-9)


def test_a_log_surface_follows_an_exponential_dose():
    grid = np.exp(-2.0 * X)[None, :] * np.ones((len(Y), 1))
    mid = np.array([0.5, 1.5, 2.5])
    np.testing.assert_allclose(smooth(X, Y, grid, mid, Y, True)[0], np.exp(-2.0 * mid), rtol=1e-9)


def test_nothing_is_drawn_next_to_a_missing_detector():
    grid = field()
    grid[1, 2] = np.nan
    fine = smooth(X, Y, grid, np.array([0.5, 1.5, 2.5, 3.5]), np.array([0.25, 0.75, 1.25]), True)
    assert np.isnan(fine).tolist() == [[False, True, True, False], [False, True, True, False], [False] * 4]


def test_contour_of_a_cone_is_a_circle():
    x = np.linspace(-2, 2, 101)
    r = np.hypot(*np.meshgrid(x, x))
    (line,) = contour_lines(x, x, r, 1.0)
    np.testing.assert_allclose(np.hypot(line[:, 0], line[:, 1]), 1.0, atol=2e-3)
    np.testing.assert_allclose(line[0], line[-1])
    left, right = sorted(contour_lines(x, x, np.abs(np.meshgrid(x, x)[0]), 1.0), key=lambda v: v[0, 0])
    np.testing.assert_allclose(left[:, 0], -1.0)
    np.testing.assert_allclose(right[:, 0], 1.0)


def test_levels_are_round_numbers_inside_the_range():
    np.testing.assert_allclose(nice_levels(13_700, 46_300, False), np.arange(15e3, 46e3, 5e3))
    np.testing.assert_allclose(nice_levels(0.5, 2000, True), [1, 3, 10, 30, 100, 300, 1000])
    assert len(nice_levels(1, 1, True)) == 0


def dose_map(missing=False):
    grid = 1000 * field(3)
    if missing:
        grid[0, 0] = np.nan
    return srtc.DoseMap(X, Y, {"dose": grid, "rsd": np.full_like(grid, 0.02)}, {"dose": "rad", "rsd": "fraction"},
                        plane_cm=-0.05)


def test_the_file_is_a_picture_with_every_detector(tmp_path):
    m = dose_map(missing=True)
    text = m.color_map(tmp_path / "dose.svg", title="Board <1> & co")
    assert (tmp_path / "dose.svg").read_text() == text
    root = ET.fromstring(text)
    ns = "{http://www.w3.org/2000/svg}"
    assert root.find(f"{ns}title").text == "Board <1> & co"
    tips = [c.find(f"{ns}title").text for c in root.iter(f"{ns}circle") if c.get("class") == "d"]
    assert len(tips) == X.size * Y.size - 1
    assert any(t.startswith("x = 4 cm, y = 1.5 cm") for t in tips)
    assert len(list(root.iter(f"{ns}image"))) == 2


def test_flat_layers_and_bad_requests():
    m = dose_map()
    assert "2%" in m.color_map(layer="rsd") and "Relative standard error" in m.color_map(layer="rsd")
    with pytest.raises(KeyError):
        m.color_map(layer="nope")
    with pytest.raises(srtc.SrtcError, match="limits"):
        m.color_map(limits=(5, 1))
    with pytest.raises(srtc.SrtcError, match="above zero"):
        srtc.DoseMap(X, Y, {"d": np.zeros((4, 5))}).color_map(log=True)
    with pytest.raises(srtc.SrtcError, match="two rows"):
        srtc.DoseMap(X, [0.0], {"d": np.ones((1, 5))}).color_map()
