# Copyright (c) 2026, UChicago Argonne, LLC.
# See LICENSE file for details.

import numpy as np
from numpy.testing import assert_array_equal, assert_allclose

from polartools.flyscan_gui_dichro import _frame_positions, _trim_for_grid
from polartools.process_flyscan import PositionGroups


def _groups(trigs):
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
    i0, x, y = _frame_positions(_groups([0, 1, 2, 3]))
    assert_allclose(x, [10.0, 20.0, 30.0])
    assert_allclose(y, [-10.0, -20.0, -30.0])
    assert_allclose(i0, [101.0, 102.0, 103.0])


def test_frame_positions_missing_group_does_not_shift():
    # Trigger 3's group is missing: frame 2 has no position, and frames 3
    # and 4 keep their own.
    _, x, _ = _frame_positions(_groups([0, 1, 2, 4, 5]))
    assert_allclose(x, [10.0, 20.0, np.nan, 40.0, 50.0])


def test_frame_positions_counter_not_zeroed():
    # The counter started at 834 rather than 0: counted from the first group.
    _, x, _ = _frame_positions(_groups([834, 835, 836]))
    assert_allclose(x, [8350.0, 8360.0])


def test_frame_positions_glitched_counter_is_bounded():
    _, x, _ = _frame_positions(_groups([0, 1, 2, 10**9]))
    assert x.size == 8
    assert_allclose(x[:2], [10.0, 20.0])


def test_frame_positions_empty():
    i0, x, y = _frame_positions(_groups([]))
    assert i0.size == x.size == y.size == 0


def test_trim_for_grid_keeps_frames_with_their_positions():
    i0, x, y = _frame_positions(_groups([0, 1, 2, 4, 5]))
    z = np.array([1.0, 2.0, 3.0, 4.0, 5.0])  # one ROI sum per frame
    xi, yi, zi = _trim_for_grid(x, y, z, i0, n_skip=1, normalize=False)
    finite = np.isfinite(xi)
    assert_allclose(xi[finite], [20.0, 40.0, 50.0])
    assert_allclose(zi[finite], [2.0, 4.0, 5.0])

    _, _, zn = _trim_for_grid(x, y, z, i0, n_skip=0, normalize=True)
    assert_allclose(zn[[0, 1, 3]], [1.0 / 101, 2.0 / 102, 4.0 / 104])
    assert np.isnan(zn[2])


def test_trim_for_grid_too_short():
    x = np.array([1.0, 2.0])
    assert _trim_for_grid(x, x, x, x, n_skip=2) == (None, None, None)
    assert_array_equal(_trim_for_grid(x, x, x, x, n_skip=0)[0], x)
