# Copyright (c) 2020, UChicago Argonne, LLC.
# See LICENSE file for details.

"""Helpers moved out of the flyscan dichro GUI (#135)."""

import numpy as np
import pytest

from polartools.dichro_maps import _trim_for_grid
from polartools.dichro_maps import frame_positions
from polartools.dichro_maps import grid_difference
from polartools.process_flyscan import _offset_scan_spec
from polartools.process_flyscan import _parse_scan_list


@pytest.mark.parametrize(
    "text, scans",
    [
        ("490", [490]),
        ("490, 492 494", [490, 492, 494]),
        ("754-757", [754, 755, 756, 757]),
        ("754-760:3", [754, 757, 760]),
        ("", []),
    ],
)
def test_parse_scan_list(text, scans):
    assert _parse_scan_list(text) == scans


def test_parse_scan_list_rejects_zero_step():
    with pytest.raises(ValueError):
        _parse_scan_list("1-5:0")


def test_offset_scan_spec_keeps_syntax():
    assert _offset_scan_spec("490, 492", 1) == "491, 493"
    assert _offset_scan_spec("754-764:2", 1) == "755-765:2"
    assert _offset_scan_spec("0", -1) is None
    assert _offset_scan_spec("abc", 1) is None


def test_trim_for_grid_skips_and_normalizes():
    xs = np.arange(10.0)
    sums = np.arange(9.0) * 2
    i0 = np.full(10, 2.0)
    xi, yi, zi = _trim_for_grid(xs, xs, sums, i0, n_skip=2)
    np.testing.assert_array_equal(xi, xs[2:9])
    np.testing.assert_array_equal(zi, sums[2:9] / 2)


def test_trim_for_grid_too_short():
    x = np.array([1.0, 2.0])
    assert _trim_for_grid(x, x, x, x, n_skip=2) == (None, None, None)
    np.testing.assert_array_equal(_trim_for_grid(x, x, x, x, n_skip=0)[0], x)


def _groups(trigs):
    from polartools.process_flyscan import PositionGroups

    trigs = np.asarray(trigs)
    x = 10.0 * trigs
    return PositionGroups(
        i0s=100.0 + trigs,
        xs=x,
        ys=-x,
        dxs=np.zeros(trigs.size),
        dys=np.zeros(trigs.size),
        trigs=trigs,
        counts=np.full(trigs.size, 5),
        coverage=np.full(trigs.size, 5),
        partial=np.zeros(trigs.size, dtype=bool),
    )


def test_frame_positions_skip_pre_trigger_group():
    # Frame k is exposed during trigger k + 1; trigger 0 holds no frame.
    i0, x, y = frame_positions(_groups([0, 1, 2, 3]), n_frames=3)
    np.testing.assert_allclose(x, [10.0, 20.0, 30.0])
    np.testing.assert_allclose(y, [-10.0, -20.0, -30.0])
    np.testing.assert_allclose(i0, [101.0, 102.0, 103.0])


def test_frame_positions_missing_group_does_not_shift():
    # Trigger 3's group is missing: frame 2 has no position, and frames 3
    # and 4 keep their own instead of moving onto their neighbours'.
    _, x, _ = frame_positions(_groups([0, 1, 2, 4, 5]), n_frames=5)
    np.testing.assert_allclose(x, [10.0, 20.0, np.nan, 40.0, 50.0])


def test_frame_positions_default_length_is_group_count():
    # A glitched counter value must not size the arrays.
    _, x, _ = frame_positions(_groups([0, 1, 2, 10**9]))
    assert x.size == 4
    np.testing.assert_allclose(x[:2], [10.0, 20.0])
    assert np.isnan(x[2:]).all()


def test_frame_positions_empty():
    i0, x, y = frame_positions(_groups([]))
    assert i0.size == x.size == y.size == 0


def test_trim_for_grid_keeps_frames_with_their_positions():
    i0, x, y = frame_positions(_groups([0, 1, 2, 4, 5]), n_frames=5)
    z = np.array([1.0, 2.0, 3.0, 4.0, 5.0])  # one ROI sum per frame
    xi, yi, zi = _trim_for_grid(x, y, z, i0, n_skip=1, normalize=False)
    finite = np.isfinite(xi)
    np.testing.assert_allclose(xi[finite], [20.0, 40.0, 50.0])
    np.testing.assert_allclose(zi[finite], [2.0, 4.0, 5.0])

    _, _, zn = _trim_for_grid(x, y, z, i0, n_skip=0, normalize=True)
    np.testing.assert_allclose(zn[[0, 1, 3]], [1 / 101, 2 / 102, 4 / 104])
    assert np.isnan(zn[2])


def test_grid_difference_on_overlap():
    x, y = np.meshgrid(np.linspace(0, 1, 6), np.linspace(0, 1, 6))
    x, y = x.ravel(), y.ravel()
    trimmed = {"cr": (x, y, np.ones_like(x)), "cl": (x, y, 3 * np.ones_like(x))}
    XG, YG, diff, mean = grid_difference(trimmed, 5)
    assert XG.shape == (5, 5)
    np.testing.assert_allclose(diff, 2.0)
    np.testing.assert_allclose(mean, 2.0)
    _, _, asym, _ = grid_difference(trimmed, 5, diff_mode="asymmetry")
    np.testing.assert_allclose(asym, 0.5)


def test_grid_difference_without_overlap():
    a = (np.array([0.0, 1.0]), np.array([0.0, 1.0]), np.ones(2))
    b = (np.array([2.0, 3.0]), np.array([2.0, 3.0]), np.ones(2))
    assert grid_difference({"cr": a, "cl": b}, 5) is None


def test_groups_for_frames_zeroed_counter_skips_missing_group():
    from polartools.process_flyscan import groups_for_frames

    trigs = np.array([0, 1, 1, 2, 2, 4, 4, 5])  # group 3 missing
    frames, groups = groups_for_frames(trigs, 5)
    np.testing.assert_array_equal(frames, [0, 1, 3, 4])
    np.testing.assert_array_equal(trigs[groups], [1, 2, 4, 5])


def test_groups_for_frames_counter_not_zeroed():
    # Scan 12 of the 26-3 folder started its trigger counter at 834.
    from polartools.process_flyscan import groups_for_frames

    trigs = np.repeat(np.arange(834, 844), 3)
    frames, groups = groups_for_frames(trigs, 10)
    np.testing.assert_array_equal(frames, np.arange(10))
    np.testing.assert_array_equal(trigs[groups], np.arange(834, 844))


def test_groups_for_frames_long_scan_counter_not_zeroed():
    # Enough frames that counting literally from FIRST_TRIGGER still pairs
    # most of them (834..2999), every one with the wrong trigger.
    from polartools.process_flyscan import groups_for_frames

    trigs = np.arange(834, 3834)
    frames, groups = groups_for_frames(trigs, 3000)
    np.testing.assert_array_equal(frames, np.arange(3000))
    np.testing.assert_array_equal(trigs[groups], np.arange(834, 3834))


def test_groups_for_frames_stream_started_late_stays_literal():
    # A zeroed counter whose stream missed its first three groups: those
    # frames are left out, not everything shifted by three.
    from polartools.process_flyscan import groups_for_frames

    trigs = np.arange(4, 11)
    frames, groups = groups_for_frames(trigs, 10)
    np.testing.assert_array_equal(frames, np.arange(3, 10))
    np.testing.assert_array_equal(trigs[groups], np.arange(4, 11))


def test_smooth_map_ignores_nan_cells_and_passes_through():
    from polartools.dichro_maps import smooth_map

    diff = np.ones((5, 5))
    diff[2, 2] = np.nan
    out = smooth_map(diff, "gaussian", 1.0)
    np.testing.assert_allclose(np.delete(out.ravel(), 12), 1.0)
    assert smooth_map(diff, "none", 1.0) is diff


def test_beam_from_master_reads_numpy_tagged_scalars(make_master):
    # yaml.dump of numpy scalars writes !!python/object/apply tags, which
    # yaml.safe_load refused; the wavelength and energy were then lost.
    from polartools.process_flyscan import _beam_from_master

    beam = {"wavelength": np.float64(1.6), "energy": np.float64(7.75)}
    path = make_master(metadata={"diffractometers": {"h": {"beam": beam}}})
    got = _beam_from_master(path)
    assert got["wavelength"] == pytest.approx(1.6)
    assert got["energy"] == pytest.approx(7.75)
