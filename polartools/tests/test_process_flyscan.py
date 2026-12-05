# Copyright (c) 2026, UChicago Argonne, LLC.
# See LICENSE file for details.

import h5py
import numpy as np
from numpy.testing import assert_array_equal, assert_allclose

from polartools import process_flyscan as pf


def _stream(trig_groups, ticks=5, pre=5):
    """Position-stream rows: [I0 counter, ckIM, eigerTrig, x, y].

    ``pre`` ckIM ticks carry eigerTrig 0 (the pre-trigger group), then
    ``ticks`` ticks per value in ``trig_groups``. x follows ckIM, y is 2*x,
    and I0 counts 10 per tick.
    """
    trig = [0] * pre
    for t in trig_groups:
        trig += [t] * ticks
    ckim = np.arange(1, len(trig) + 1)
    x = ckim.astype(float)
    return np.column_stack((10 * ckim, ckim, trig, x, 2 * x)).astype(float)


def _write(folder, rows, scan=1):
    path = folder / "pos_stream"
    path.mkdir()
    with h5py.File(path / f"scan_{scan:06d}.h5", "w") as f:
        f["entry/data/data"] = rows


def test_full_group_size():
    # Group 0 (the pre-trigger group) never defines "full".
    assert pf.full_group_size([37, 5, 5, 4, 5, 3]) == 5
    assert pf.full_group_size([1, 4, 4, 5, 5]) == 5  # ties resolve upwards
    assert pf.full_group_size([3]) == 3
    assert pf.full_group_size([]) == 0


def test_groups_for_frames_drops_missing_trigger():
    # Group for trigger 3 is missing: frame 2 drops out, frames 3 and 4 keep
    # their own groups instead of shifting onto their neighbours.
    trigs = np.array([0, 1, 2, 4, 5])
    frames, groups = pf.groups_for_frames(trigs, 5)
    assert_array_equal(frames, [0, 1, 3, 4])
    assert_array_equal(groups, [1, 2, 3, 4])
    assert pf.group_for_frame(trigs, 2) is None
    assert pf.group_for_frame(trigs, 3) == 3


def test_groups_for_frames_unsorted_and_duplicates():
    # An unsorted trigger column still matches; a duplicate resolves to its
    # earliest group.
    frames, groups = pf.groups_for_frames(np.array([0, 2, 1, 1]), 2)
    assert_array_equal(frames, [0, 1])
    assert_array_equal(groups, [2, 1])


def test_groups_for_frames_empty():
    frames, groups = pf.groups_for_frames(np.array([]), 3)
    assert frames.size == groups.size == 0
    frames, groups = pf.groups_for_frames(np.array([0, 1]), 0)
    assert frames.size == groups.size == 0


def test_reduce_position_stream(tmp_path):
    rows = _stream([1, 2, 3, 4])
    # Drop an interior row of trigger 2: fewer rows, but the ckIM counter
    # shows the group still spans its whole exposure.
    rows = np.delete(rows, 5 + 5 + 2, axis=0)
    # Trailing rows recorded after the scan: the ckIM counter stops.
    rows = np.vstack((rows, rows[-1], rows[-1]))
    _write(tmp_path, rows)

    g = pf.reduce_position_stream(1, str(tmp_path))

    assert_array_equal(g.trigs, [0, 1, 2, 3, 4])
    assert_array_equal(g.counts, [5, 5, 4, 5, 5])
    assert_array_equal(g.coverage, [5, 5, 5, 5, 5])
    assert not g.partial.any()
    # Trigger 1 covers ckIM 6..10.
    assert_allclose(g.xs[1], 8.0)
    assert_allclose(g.ys[1], 16.0)
    assert_allclose(g.dxs[1], 4.0)
    assert_allclose(g.dys[1], 8.0)
    assert_allclose(g.i0s[1], 40.0)
    # The trailing duplicate rows were cut, so the last group is unchanged.
    assert_allclose(g.xs[-1], 23.0)


def test_reduce_position_stream_flags_cut_off_groups(tmp_path):
    # The stream stopped two ticks into trigger 3's exposure.
    rows = _stream([1, 2, 3])[:-3]
    _write(tmp_path, rows)

    g = pf.reduce_position_stream(1, str(tmp_path))

    assert_array_equal(g.coverage, [5, 5, 5, 2])
    assert_array_equal(g.partial[1:], [False, False, True])
    flagged = [p for p in pf.describe_partial_groups(g, n_frames=3) if p.group]
    assert [(p.trig, p.frame, p.expected, p.last) for p in flagged] == [
        (3, 2, 5, True)
    ]


def test_reduce_position_stream_short_groups(tmp_path):
    # A 3-tick pre-trigger group (it spans whatever lies between the two
    # dividers' resets), and trigger 2 lost its leading ckIM tick.
    rows = _stream([1, 2, 3], pre=3)
    rows = np.delete(rows, 3 + 5, axis=0)
    _write(tmp_path, rows)

    g = pf.reduce_position_stream(1, str(tmp_path))

    assert_array_equal(g.coverage, [3, 5, 4, 5])
    assert_array_equal(g.partial, [True, False, True, False])
    flagged = pf.describe_partial_groups(g, n_frames=3)
    # The pre-trigger group holds no frame; trigger 2 holds frame 1.
    assert [(p.trig, p.frame) for p in flagged] == [(0, -1), (2, 1)]
