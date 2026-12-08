import numpy as np
import pytest

import srtc
from srtc import Spectrum


def test_two_column_file_with_header_and_comments(tmp_path):
    f = tmp_path / "s.csv"
    f.write_text('# comment\n"Energy (MeV)","flux"\n1.0, 100\n10.0, 10\n100.0, 1\n')
    s = Spectrum.from_file(f, "p")
    assert s.particle == "proton"
    assert s.energy_mev.tolist() == [1.0, 10.0, 100.0]
    assert s.flux.tolist() == [100.0, 10.0, 1.0]
    assert s.label == "s"


def test_whitespace_columns(tmp_path):
    f = tmp_path / "s.txt"
    f.write_text("# energy_MeV  flux\n0.1\t3.9e8\n0.2\t3.2e8\n")
    assert Spectrum.from_file(f).flux.tolist() == [3.9e8, 3.2e8]


def test_wide_layout_round_trip(tmp_path):
    s = Spectrum([0.5, 2.0, 8.0], [3.0, 2.0, 1.0], "electron")
    back = Spectrum.from_file(s.write(tmp_path / "w.csv"), "electron")
    np.testing.assert_allclose(back.energy_mev, s.energy_mev)
    np.testing.assert_allclose(back.flux, s.flux)


def test_points_are_sorted_and_non_positive_dropped():
    s = Spectrum([10.0, 1.0, 5.0, 20.0], [1.0, 3.0, 0.0, 0.5])
    assert s.energy_mev.tolist() == [1.0, 10.0, 20.0]


def test_power_law_integral_is_exact():
    # flux = 1000 E^-2  ->  integral from 1 to 100 = 1000 (1 - 1/100)
    e = np.geomspace(1.0, 100.0, 7)
    s = Spectrum(e, 1000.0 * e**-2.0)
    assert s.integral() == pytest.approx(990.0, rel=1e-12)
    assert s.integral(10.0, None) == pytest.approx(1000.0 * (0.1 - 0.01), rel=1e-12)
    # E^-1 is the special case of the closed form
    s1 = Spectrum(e, 5.0 / e)
    assert s1.integral() == pytest.approx(5.0 * np.log(100.0), rel=1e-9)


def test_call_is_zero_outside_table():
    s = Spectrum([1.0, 10.0], [10.0, 1.0])
    assert s(0.5) == 0.0 and s(20.0) == 0.0
    assert s(np.sqrt(10.0)) == pytest.approx(np.sqrt(10.0))


def test_scaling_and_clipping():
    s = Spectrum([1.0, 10.0, 100.0], [4.0, 2.0, 1.0], "proton")
    assert (365 * s).flux.tolist() == [1460.0, 730.0, 365.0]
    assert (s * 2).particle == "proton"
    assert s.clipped(5.0).energy_mev.tolist() == [10.0, 100.0]


def test_errors():
    with pytest.raises(srtc.SrtcError):
        Spectrum([1.0], [1.0])
    with pytest.raises(srtc.SrtcError):
        Spectrum([1.0, 1.0], [1.0, 2.0])
    with pytest.raises(srtc.SrtcError):
        Spectrum([1.0, 2.0], [1.0, 2.0], "muon")
