# Copyright (c) 2020, UChicago Argonne, LLC.
# See LICENSE file for details.

import h5py
import numpy as np
import pytest

from polartools import image_stack
from polartools.image_stack import EPICS_EPOCH_OFFSET
from polartools.image_stack import ImageData
from polartools.image_stack import MASTER_PRIMARY_PATH
from polartools.image_stack import _empty_series
from polartools.image_stack import _evenly_spaced_index
from polartools.image_stack import _reduce_sub
from polartools.image_stack import _scan_point_count
from polartools.image_stack import _scan_time_base
from polartools.image_stack import box_series
from polartools.image_stack import nearest_index
from polartools.image_stack import read_scan_channels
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


# -- scan alignment helpers -------------------------------------------------


def test_scan_time_base_takes_the_first_real_clock():
    with h5py.File("clock.h5", "w", driver="core", backing_store=False) as f:
        # An EpicsSignal never re-read keeps the 1990 zero: not a clock.
        f["stale/EPOCH"] = np.full(3, 631152000.0)
        f["stale/value"] = np.zeros(3)
        f["good/EPOCH"] = np.array([1.7e9, 1.7e9 + 1, 1.7e9 + 2])
        f["not_a_group"] = np.arange(3)
        np.testing.assert_array_equal(
            _scan_time_base(f), [1.7e9, 1.7e9 + 1, 1.7e9 + 2]
        )


def test_scan_time_base_rejects_backwards_or_single_clocks():
    with h5py.File("clock.h5", "w", driver="core", backing_store=False) as f:
        f["back/EPOCH"] = np.array([1.7e9 + 2, 1.7e9 + 1, 1.7e9 + 3])
        f["one/EPOCH"] = np.array([1.7e9])
        f["flat/EPOCH"] = np.full(3, 1.7e9)
        assert _scan_time_base(f) is None


def test_nearest_index_picks_the_closest_point_and_clamps():
    scan = np.array([0.0, 1.0, 2.0, 3.0])
    frames = np.array([-5.0, 0.4, 0.6, 1.5, 2.9, 40.0])
    # 1.5 is equidistant and goes to the earlier point.
    np.testing.assert_array_equal(
        nearest_index(frames, scan), [0, 0, 1, 1, 3, 3]
    )


def test_evenly_spaced_index_spans_first_to_last():
    np.testing.assert_array_equal(_evenly_spaced_index(4, 3), [0, 1, 1, 2])
    np.testing.assert_array_equal(_evenly_spaced_index(3, 7), [0, 3, 6])
    np.testing.assert_array_equal(_evenly_spaced_index(1, 5), [0])
    assert _evenly_spaced_index(0, 5).size == 0


def test_scan_point_count_is_the_most_common_length():
    with h5py.File("n.h5", "w", driver="core", backing_store=False) as f:
        f["a/value"] = np.zeros(4)
        f["b/value"] = np.zeros(4)
        f["c/value"] = np.zeros(9)
        f["once/value"] = np.zeros(1)  # a single reading says nothing
        f["no_value/other"] = np.zeros(2)
        f["plain"] = np.zeros(4)
        assert _scan_point_count(f) == 4


def test_scan_point_count_with_nothing_countable():
    with h5py.File("n.h5", "w", driver="core", backing_store=False) as f:
        f["a/value"] = np.zeros(1)
        assert _scan_point_count(f) is None


# -- read_scan_channels -----------------------------------------------------


def _image(tmp_path, n_frames=3, **extra):
    path = tmp_path / "scan_00001.h5"
    with h5py.File(path, "w") as f:
        f[IMAGE_DATA_PATH] = np.zeros((n_frames, 2, 2), "uint16")
        for key, value in extra.items():
            f[key.replace("__", "/")] = value
    return path


def test_read_scan_channels_pairs_frames_by_time(tmp_path, make_master):
    # Scan points at 1.7e9 + 0, 1, 2, 3.
    make_master(primary={"energy": [10.0, 11.0, 12.0, 13.0]})
    image = _image(tmp_path)
    frames = 1.7e9 + np.array([-1.0, 1.4, 2.6])
    out = read_scan_channels(image, frames)
    assert set(out) == {"scan/energy"}
    np.testing.assert_array_equal(out["scan/energy"], [10, 11, 13])


def test_read_scan_channels_rejects_a_mismatched_master(tmp_path, make_master):
    make_master(primary={"energy": [10.0, 11.0, 12.0, 13.0]})
    image = _image(tmp_path)
    # An hour away from a scan that took seconds.
    assert read_scan_channels(image, 1.7e9 + 3600 + np.arange(3.0)) == {}


def test_read_scan_channels_skips_fields_of_another_length(
    tmp_path, make_master
):
    make_master(
        primary={"energy": [10.0, 11.0, 12.0, 13.0], "short": [1.0, 2.0]}
    )
    out = read_scan_channels(_image(tmp_path), 1.7e9 + np.arange(3.0))
    assert "scan/short" not in out and "scan/energy" in out


def test_read_scan_channels_without_timestamps_spreads_by_position(
    tmp_path, make_master
):
    make_master(primary={"energy": [10.0, 11.0, 12.0]})
    out = read_scan_channels(_image(tmp_path), None, n_frames=4)
    np.testing.assert_array_equal(out["scan/energy"], [10, 11, 11, 12])


def test_read_scan_channels_gives_up_quietly(tmp_path, make_master):
    image = _image(tmp_path)
    # No master beside the image.
    assert read_scan_channels(image, [1.7e9]) == {}
    # Neither timestamps nor a frame count.
    assert read_scan_channels(image, None) == {}
    make_master(primary={"energy": [10.0, 11.0]})
    assert read_scan_channels(image, None, n_frames=0) == {}


def test_read_scan_channels_master_without_a_primary_stream(tmp_path):
    with h5py.File(tmp_path / "scan_00001_master.hdf", "w") as f:
        f["entry/x"] = 1
    image = _image(tmp_path)
    assert read_scan_channels(image, [1.7e9, 1.7e9 + 1]) == {}
    assert read_scan_channels(image, None, n_frames=3) == {}


def test_read_scan_channels_without_a_real_clock(tmp_path):
    with h5py.File(tmp_path / "scan_00001_master.hdf", "w") as f:
        f[f"{MASTER_PRIMARY_PATH}/energy/value"] = np.arange(3.0)
        f[f"{MASTER_PRIMARY_PATH}/energy/EPOCH"] = np.full(3, 631152000.0)
    assert read_scan_channels(_image(tmp_path), [1.7e9, 1.7e9 + 1]) == {}


# -- ImageData: time base ---------------------------------------------------

EPICS_STAMP = 1.7e9 - EPICS_EPOCH_OFFSET


def _epics(sec, nsec):
    return {
        "entry__instrument__NDAttributes__NDArrayEpicsTSSec": sec,
        "entry__instrument__NDAttributes__NDArrayEpicsTSnSec": nsec,
    }


def test_epoch_from_epics_attributes_shifts_to_unix_time(tmp_path):
    sec = np.array([EPICS_STAMP, EPICS_STAMP + 1, EPICS_STAMP + 2], "uint32")
    nsec = np.array([0, 500_000_000, 250_000_000], "uint32")
    data = ImageData(_image(tmp_path, **_epics(sec, nsec)))
    np.testing.assert_allclose(data.epoch, [1.7e9, 1.7e9 + 1.5, 1.7e9 + 2.25])
    np.testing.assert_allclose(data.timestamps, [0, 1.5, 2.25])


def test_frame_timestamp_wins_over_epics_attributes(tmp_path):
    sec = np.full(3, EPICS_STAMP, "uint32")
    extra = _epics(sec, np.zeros(3, "uint32"))
    extra["entry__data__frame_timestamp"] = np.array([5.0, 6.0, 7.0])
    np.testing.assert_allclose(
        ImageData(_image(tmp_path, **extra)).epoch, [5, 6, 7]
    )


def test_unfilled_epics_attributes_are_no_clock(tmp_path):
    zeros = np.zeros(3, "uint32")
    data = ImageData(_image(tmp_path, **_epics(zeros, zeros)))
    assert data.epoch is None and data.timestamps is None


def test_epoch_needs_one_stamp_per_frame(tmp_path):
    two = np.full(2, EPICS_STAMP, "uint32")
    short_ts = {"entry__data__frame_timestamp": np.array([1.0, 2.0])}
    data = ImageData(_image(tmp_path, **short_ts, **_epics(two, two)))
    assert data.epoch is None
    only_sec = {"entry__instrument__NDAttributes__NDArrayEpicsTSSec": two}
    assert ImageData(_image(tmp_path, **only_sec)).epoch is None


# -- ImageData: channels, ROIs, guards --------------------------------------


def test_read_channels_from_ca_and_nd_attributes(tmp_path):
    data = ImageData(
        _image(
            tmp_path,
            **{
                "entry__data__metadata__ca__ring_current": [1.0, 2.0, 3.0],
                "entry__data__metadata__ca__wrong_length": [1.0, 2.0],
                "entry__data__metadata__motor_positions__th": [4, 5, 6],
                "entry__instrument__NDAttributes__ArrayCounter": [7, 8, 9],
                # The same name in a later group does not replace the first.
                "entry__instrument__NDAttributes__th": [0, 0, 0],
            },
        )
    )
    assert set(data.channels) == {"ring_current", "th", "ArrayCounter"}
    np.testing.assert_array_equal(data.channels["th"], [4, 5, 6])
    np.testing.assert_array_equal(data.channels["ArrayCounter"], [7, 8, 9])


def test_channels_include_the_masters_scan_fields(tmp_path, make_master):
    make_master(primary={"energy": [10.0, 11.0, 12.0]})
    path = _image(tmp_path, entry__data__frame_timestamp=1.7e9 + np.arange(3.0))
    data = ImageData(path)
    np.testing.assert_array_equal(data.channels["scan/energy"], [10, 11, 12])


def test_stored_rois(tmp_path):
    path = _image(tmp_path)
    with h5py.File(path, "a") as f:
        roi = f.create_dataset("entry/data/rois/b_roi", data=0)
        roi.attrs.update(x=1, y=2, w=0, h=4.5, angle=30)
        plain = f.create_dataset("entry/data/rois/a_roi", data=0)
        plain.attrs.update(x=0, y=0, w=3, h=3)
        f["entry/data/rois/incomplete"] = 0
        f["entry/data/rois/info/note"] = 0
    assert ImageData(path).stored_rois == [
        {"name": "a_roi", "x": 0.0, "y": 0.0, "w": 3.0, "h": 3.0, "angle": 0.0},
        # A zero width is widened to one pixel.
        {
            "name": "b_roi",
            "x": 1.0,
            "y": 2.0,
            "w": 1.0,
            "h": 4.5,
            "angle": 30.0,
        },
    ]


def test_image_data_rejects_one_dimensional_data(tmp_path):
    path = tmp_path / "flat.h5"
    with h5py.File(path, "w") as f:
        f[IMAGE_DATA_PATH] = np.zeros(5)
    with pytest.raises(RuntimeError, match="1-dimensional"):
        ImageData(path)


def test_image_data_rejects_an_oversized_stack(tmp_path, monkeypatch):
    monkeypatch.setattr(image_stack, "MAX_STACK_BYTES", 10)
    with pytest.raises(RuntimeError, match="more than this viewer loads"):
        ImageData(_image(tmp_path))


def test_reduce_sub_matches_hand_values():
    sub = np.array([[0.0, 2.0, 0.0], [1.0, 0.0, 3.0]])  # [x, y]
    total, mean, low, high, comx, comy = _reduce_sub(sub)
    assert (total, mean, low, high) == (6.0, 1.0, 0.0, 3.0)
    # x: row 0 holds 2, row 1 holds 4; y: columns hold 1, 2, 3.
    assert comx == pytest.approx(4 / 6)
    assert comy == pytest.approx((0 * 1 + 1 * 2 + 2 * 3) / 6)


def test_reduce_sub_of_zeros_has_zero_centre():
    assert _reduce_sub(np.zeros((2, 2)))[4:] == (0.0, 0.0)


def test_empty_series_has_every_metric_as_zeros():
    series = _empty_series(4)
    assert set(series) == {"sum", "mean", "min", "max", "comx", "comy"}
    assert all(np.array_equal(v, np.zeros(4)) for v in series.values())
    series["sum"][0] = 1  # each metric has its own array
    assert series["mean"][0] == 0


def test_box_series_agrees_with_reduce_sub_per_frame():
    rng = np.random.default_rng(2)
    stack = rng.integers(0, 9, size=(3, 6, 7)).astype(np.float32)
    series = box_series(stack, 1, 5, 2, 6)
    for f in range(3):
        expected = _reduce_sub(stack[f, 1:5, 2:6].astype(float))
        got = [
            series[k][f] for k in ("sum", "mean", "min", "max", "comx", "comy")
        ]
        np.testing.assert_allclose(got, expected)
