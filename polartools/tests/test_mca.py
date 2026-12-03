# Copyright (c) 2020, UChicago Argonne, LLC.
# See LICENSE file for details.

from types import SimpleNamespace

import h5py
import numpy as np
import pytest

from polartools import mca


@pytest.fixture
def cube(tmp_path):
    # More frames than one pyramid block, so range_sum mixes whole blocks
    # with partial ones read from the file.
    rng = np.random.default_rng(1)
    data = rng.poisson(5.0, size=(300, 2, 64)).astype("uint16")
    path = tmp_path / "scan_0001.h5"
    with h5py.File(path, "w") as f:
        f[mca.SPECTRUM_DATA_PATH] = data
    return path, data.astype(float)


def test_spectrum_data_reads_shape(cube):
    path, data = cube
    spectrum = mca.SpectrumData(path)
    assert (spectrum.n_frames, spectrum.n_elements, spectrum.n_bins) == (
        300,
        2,
        64,
    )
    assert spectrum.split is None


def test_spectrum_data_range_sum_matches_cube(cube):
    path, data = cube
    spectrum = mca.SpectrumData(path)
    for first, last in ((0, 299), (5, 140), (130, 131), (250, 999)):
        np.testing.assert_allclose(
            spectrum.range_sum(first, last, False),
            data[first : last + 1].sum(axis=0),
        )


def test_spectrum_data_roi_trend_is_inclusive(cube):
    path, data = cube
    raw, _corrected = mca.SpectrumData(path).roi_trend(10, 20)
    np.testing.assert_allclose(raw, data[:, :, 10:21].sum(axis=2))


def test_spectrum_data_rejects_non_cube(tmp_path):
    path = tmp_path / "flat.h5"
    with h5py.File(path, "w") as f:
        f[mca.SPECTRUM_DATA_PATH] = np.zeros((4, 8))
    with pytest.raises(RuntimeError, match="2-dimensional"):
        mca.SpectrumData(path)


def _scan(point_index, half_mask=None):
    return SimpleNamespace(
        point_index=np.asarray(point_index),
        half_mask=None if half_mask is None else np.asarray(half_mask, bool),
        path=SimpleNamespace(name="scan.h5"),
        reduce_rows=lambda column: column,
    )


def test_trend_points_totals_and_divides_per_point():
    data = _scan([0, 0, 1, 1, 2, 2])
    values = np.array([[1.0], [2.0], [3.0], [4.0], [5.0], [6.0]])
    x, y, label, notes = mca.trend_points(data, values, 0, "point", "")
    np.testing.assert_array_equal(x, [0, 1, 2])
    np.testing.assert_array_equal(y[:, 0], [3, 7, 11])
    assert label == mca.TREND_POINT_AXIS and notes == []

    # A ratio of totals over the same frames, not a sum of ratios.
    scale = np.array([1.0, 3.0, 1.0, 1.0, 2.0, 2.0])
    _x, y, _label, _notes = mca.trend_points(
        data, values, 0, "point", "", scale=scale
    )
    np.testing.assert_allclose(y[:, 0], [3 / 4, 7 / 2, 11 / 4])


def test_trend_points_difference_of_halves():
    data = _scan([0, 0, 0, 0, 1, 1], half_mask=[1, 0, 1, 0, 1, 0])
    values = np.arange(1.0, 7.0)[:, None]
    _x, y, _label, _notes = mca.trend_points(
        data, values, 0, "point", "", part="difference"
    )
    np.testing.assert_array_equal(y[:, 0], [(1 + 3) - (2 + 4), 5 - 6])


def test_trend_points_against_a_recorded_field():
    data = _scan([0, 0, 1, 1])
    values = np.ones((4, 1))
    x, y, label, notes = mca.trend_points(
        data, values, 0, "field", "energy", x_values=np.array([7.1, 7.2, 7.3])
    )
    np.testing.assert_array_equal(x, [7.1, 7.2])
    assert label == "energy"
    assert any("pairing the first 2" in note for note in notes)


def test_frame_pairs_stays_inside_a_point():
    values = np.arange(5.0)[:, None]
    odd = np.array([True, False, True, True, False])
    x, y = mca.frame_pairs(values, np.array([0, 0, 0, 1, 1]), odd, 10)
    np.testing.assert_array_equal(x, [10, 13])
    np.testing.assert_array_equal(y[:, 0], [0 - 1, 3 - 4])
