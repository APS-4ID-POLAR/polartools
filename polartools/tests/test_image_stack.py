# Copyright (c) 2020, UChicago Argonne, LLC.
# See LICENSE file for details.

import h5py
import numpy as np
import pytest

from polartools.image_stack import ImageData
from polartools.image_stack import box_series
from polartools.master_file import IMAGE_DATA_PATH


def test_box_series_metrics():
    stack = np.zeros((2, 4, 5))
    stack[0, 1, 2] = 4.0
    stack[1, 2, 3] = 2.0
    stack[1, 1, 3] = 2.0
    series = box_series(stack, 1, 3, 2, 4)
    np.testing.assert_array_equal(series["sum"], [4, 4])
    np.testing.assert_array_equal(series["mean"], [1, 1])
    np.testing.assert_array_equal(series["max"], [4, 2])
    # Centre of mass from the box's own corner.
    np.testing.assert_array_equal(series["comx"], [0, 0.5])
    np.testing.assert_array_equal(series["comy"], [0, 1])


def test_box_series_empty_box_is_zero():
    series = box_series(np.ones((3, 4, 4)), 2, 2, 0, 4)
    assert set(series) == {"sum", "mean", "min", "max", "comx", "comy"}
    assert all(np.array_equal(v, np.zeros(3)) for v in series.values())


def test_image_data_reads_stack(tmp_path):
    path = tmp_path / "scan_000001.h5"
    stack = np.arange(3 * 4 * 5, dtype="uint16").reshape(3, 4, 5)
    with h5py.File(path, "w") as f:
        f[IMAGE_DATA_PATH] = stack
        f["entry/data/frame_timestamp"] = np.array([10.0, 10.5, 11.0])
    data = ImageData(path)
    assert data.n_frames == 3
    assert data.frame_shape == (4, 5)
    np.testing.assert_array_equal(data.stack, stack)
    np.testing.assert_allclose(data.timestamps, [0.0, 0.5, 1.0])


def test_image_data_promotes_single_frame(tmp_path):
    path = tmp_path / "one.h5"
    with h5py.File(path, "w") as f:
        f[IMAGE_DATA_PATH] = np.ones((4, 5))
    assert ImageData(path).n_frames == 1


def test_image_data_without_stack(tmp_path):
    path = tmp_path / "empty.h5"
    with h5py.File(path, "w") as f:
        f["entry/other"] = 1
    with pytest.raises(RuntimeError, match="no image stack"):
        ImageData(path)
