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


# -- helpers reading the master ---------------------------------------------

HINTS = "dimensions:\n- !!python/tuple\n  - - energy\n  - primary\n"
HINTS += "monitor: gI0\npolarization: dichro\n"


def _counts(frames, elements=2, bins=6, seed=0):
    rng = np.random.default_rng(seed)
    data = rng.integers(0, 20, size=(frames, elements, bins))
    return data.astype("uint16"), data.astype(float)


def _spectrum(tmp_path, data, attrs=None, name="scan_00001.h5"):
    path = tmp_path / "vortex" / name
    path.parent.mkdir(exist_ok=True)
    with h5py.File(path, "w") as f:
        f[mca.SPECTRUM_DATA_PATH] = data
        for key, value in (attrs or {}).items():
            f[f"{mca.NDATTR_PATH}/{key}"] = np.asarray(value)
    return path


def test_is_multi_frame_scan_needs_two_frames_per_point(tmp_path):
    data, _ = _counts(4)
    multi = _spectrum(tmp_path, data, {"ArrayCounter": [1, 2, 1, 2]}, "a.h5")
    single = _spectrum(tmp_path, data, {"ArrayCounter": [1, 1, 1, 1]}, "b.h5")
    no_counter = _spectrum(tmp_path, data, None, "c.h5")
    mid_point = _spectrum(
        tmp_path, data, {"ArrayCounter": [2, 1, 2, 1]}, "d.h5"
    )
    assert mca.is_multi_frame_scan(multi) is True
    assert mca.is_multi_frame_scan(single) is False
    assert mca.is_multi_frame_scan(no_counter) is False
    assert mca.is_multi_frame_scan(mid_point) is False
    assert mca.is_multi_frame_scan(tmp_path / "missing.h5") is False


def test_is_multi_frame_scan_uses_the_median_point(tmp_path):
    # Points of 3, 3 and a short aborted tail of 1: the median is 3.
    data, _ = _counts(7)
    counter = [1, 2, 3, 1, 2, 3, 1]
    path = _spectrum(tmp_path, data, {"ArrayCounter": counter})
    assert mca.is_multi_frame_scan(path) is True


def test_stream_length(make_master):
    master = make_master(
        primary={"a": [1, 2, 3, 4]}, streams={"other": {"b": [1, 2]}}
    )
    assert mca.stream_length(master, mca.PRIMARY_STREAM_PATH) == 4
    assert (
        mca.stream_length(master, mca.PRIMARY_STREAM_PATH[:-7] + "other") == 2
    )
    assert mca.stream_length(master, "entry/nothing") is None
    assert mca.stream_length(None, mca.PRIMARY_STREAM_PATH) is None


def test_polarization_period_finds_the_shortest_cycle():
    plus = np.array([True, False, False, True] * 3)
    assert mca.polarization_period(plus) == 4
    assert mca.polarization_period(np.array([True, False] * 5)) == 2


def test_polarization_period_rejects_a_single_setting():
    assert mca.polarization_period(np.ones(8, bool)) is None


def test_rows_per_dichro_point_from_the_dichro_stream(make_master):
    master = make_master(
        streams={mca.DICHRO_STREAM_PATH.split("/")[-1]: {"xas": [0, 0, 0]}}
    )
    plus = np.array([True, False, False, True] * 3)
    assert mca.rows_per_dichro_point(master, plus) == 4


def test_rows_per_dichro_point_falls_back_to_the_period(make_master):
    # Four points declared by the stream would be 2 rows each, but then a
    # point holds one polarization only; the retarder's own cycle (4) wins.
    master = make_master(streams={"dichro_monitor": {"xas": [0] * 4}})
    plus = np.array([True, True, False, False] * 2)
    assert mca.rows_per_dichro_point(master, plus) == 4
    assert mca.rows_per_dichro_point(None, plus) == 4


def _dichro_master(make_master, **extra):
    primary = {
        "energy": np.arange(12.0),
        "pr2_pzt_localdc": np.array([0, 1, 1, 0] * 3, float),
        "pr1_pzt_localdc": np.array([1, 0, 0, 1] * 3, float),
        "pr1_th": np.full(12, 5.0),
    }
    primary.update(extra)
    return make_master(
        primary=primary,
        metadata={"hints": HINTS},
        streams={"dichro_monitor": {"xas": [0, 0, 0]}},
    )


def test_polarization_fields_keep_only_toggling_fields(make_master):
    master = _dichro_master(
        make_master, pr3_pzt_localdc=np.array([0, 0.05] * 6)
    )
    found = mca.polarization_fields(master)
    # Order follows POLARIZATION_CANDIDATES; constant and sub-ATOL ones drop.
    assert list(found) == ["pr2_pzt_localdc", "pr1_pzt_localdc"]
    values, k = found["pr2_pzt_localdc"]
    np.testing.assert_array_equal(values, [0, 1, 1, 0] * 3)
    assert k == 4


def test_primary_fields_are_sorted_and_one_dimensional(make_master):
    master = make_master(
        primary={"b": [1, 2], "a": [3, 4], "img": np.ones((2, 2))}
    )
    assert mca.primary_fields(master) == ["a", "b"]
    assert mca.primary_fields(None) == []


def test_read_primary_field(make_master):
    master = make_master(primary={"a": [1, 2, 3]})
    np.testing.assert_array_equal(
        mca.read_primary_field(master, "a"), [1, 2, 3]
    )
    assert mca.read_primary_field(master, "absent") is None
    assert mca.read_primary_field(master, "") is None
    assert mca.read_primary_field(None, "a") is None


def test_infer_bin_range_holds_the_counts_and_pads():
    total = np.zeros(101)
    total[20:80] = 10.0  # 60 bins of equal weight
    total[-1] = 1e6  # the overflow accumulator is ignored
    # 99% of the mass spans bins 20-79; the pad is round(59 * 0.05) = 3.
    assert mca.infer_bin_range(total) == (17, 82)


def test_infer_bin_range_degenerate_inputs():
    assert mca.infer_bin_range(np.zeros(11)) == (0, 9)
    assert mca.infer_bin_range(np.ones(1)) == (0, 0)


def test_infer_bin_range_single_spike_opens_on_everything():
    total = np.zeros(101)
    total[30] = 1000.0
    assert mca.infer_bin_range(total) == (0, 99)


def test_write_aligned_columns(tmp_path):
    path = tmp_path / "out.dat"
    mca.write_aligned_columns(
        path,
        ["a", "b"],
        [np.array([1.0, 2.0, 3.0]), np.array([0.5, np.nan])],
        ["hdr"],
    )
    assert path.read_text().splitlines() == [
        "# hdr",
        "#L a  b",
        "   1  0.5",
        "   2  nan",
        "   3",
    ]


def test_dead_time_factors_scale_each_frame_and_element(tmp_path):
    data, ref = _counts(4)
    factors = np.array([[1.5, 0.9], [2.0, 0.0], [1.0, 3.0], [4.0, 1.25]])
    attrs = {"CHAN1DTFactor": factors[:, 0], "CHAN2DTFactor": factors[:, 1]}
    spectrum = mca.SpectrumData(_spectrum(tmp_path, data, attrs))
    assert spectrum.have_dead_time
    # A factor below 1 would mean counts lost the other way: it is 1.
    used = np.maximum(factors, 1.0)
    expected = (ref * used[:, :, None]).sum(axis=0)
    np.testing.assert_allclose(spectrum.range_sum(0, 3, True), expected)
    np.testing.assert_allclose(spectrum.range_sum(0, 3, False), ref.sum(axis=0))


def test_dead_time_from_icr_over_ocr(tmp_path):
    data, ref = _counts(4, elements=1)
    attrs = {"ICR_0": [10, 20, 30, 40], "OCR_0": [5, 0, 10, 40]}
    spectrum = mca.SpectrumData(_spectrum(tmp_path, data, attrs))
    used = np.array([2.0, 1.0, 3.0, 1.0])  # OCR of 0 leaves the frame at 1
    expected = (ref * used[:, None, None]).sum(axis=0)
    np.testing.assert_allclose(spectrum.range_sum(0, 3, True), expected)


def test_dead_time_needs_every_element_and_every_frame(tmp_path):
    data, ref = _counts(4)
    partial = _spectrum(tmp_path, data, {"CHAN1DTFactor": np.ones(4)}, "a.h5")
    short = {"CHAN1DTFactor": np.ones(3), "CHAN2DTFactor": np.ones(3)}
    wrong = _spectrum(tmp_path, data, short, "b.h5")
    for path in (partial, wrong):
        spectrum = mca.SpectrumData(path)
        assert not spectrum.have_dead_time
        # Asking for the correction falls back to the raw sum.
        np.testing.assert_allclose(
            spectrum.range_sum(0, 3, True), ref.sum(axis=0)
        )


def test_roi_trend_applies_dead_time_after_summing_bins(tmp_path):
    data, ref = _counts(4)
    factors = np.array([[2.0, 3.0]] * 4)
    attrs = {"CHAN1DTFactor": factors[:, 0], "CHAN2DTFactor": factors[:, 1]}
    spectrum = mca.SpectrumData(_spectrum(tmp_path, data, attrs))
    raw, corrected = spectrum.roi_trend(1, 3)
    np.testing.assert_allclose(raw, ref[:, :, 1:4].sum(axis=2))
    np.testing.assert_allclose(corrected, raw * factors)


def test_roi_trend_is_cached_per_slot_and_clamps(tmp_path):
    data, ref = _counts(4)
    spectrum = mca.SpectrumData(_spectrum(tmp_path, data))
    first = spectrum.roi_trend(1, 3)
    assert spectrum.roi_trend(1, 3) is first
    assert spectrum.roi_trend(1, 3, slot="other") is not first
    # Out-of-range bins clamp to the cube instead of failing.
    raw, corrected = spectrum.roi_trend(-5, 99)
    np.testing.assert_allclose(raw, ref.sum(axis=2))
    assert corrected is None


def test_weighted_trend_is_a_dot_product_per_element(tmp_path):
    data, ref = _counts(4)
    attrs = {"CHAN1DTFactor": np.full(4, 2.0), "CHAN2DTFactor": np.full(4, 2.0)}
    spectrum = mca.SpectrumData(_spectrum(tmp_path, data, attrs))
    weights = np.array([[1.0, 0.5, 0.0], [0.0, 2.0, 1.0]])
    raw, corrected = spectrum.weighted_trend(1, 3, weights)
    expected = np.array(
        [[ref[f, e, 1:4] @ weights[e] for e in range(2)] for f in range(4)]
    )
    np.testing.assert_allclose(raw, expected)
    np.testing.assert_allclose(corrected, 2 * expected)
    assert spectrum.weighted_trend(1, 3, weights)[0] is raw


def test_weighted_trend_nan_row_blanks_that_element(tmp_path):
    data, _ = _counts(4)
    spectrum = mca.SpectrumData(_spectrum(tmp_path, data))
    weights = np.array([[1.0, 1.0], [np.nan, np.nan]])
    raw, _ = spectrum.weighted_trend(0, 1, weights)
    assert np.isfinite(raw[:, 0]).all() and np.isnan(raw[:, 1]).all()


def test_weighted_trend_rejects_bad_window_and_shape(tmp_path):
    data, _ = _counts(4)
    spectrum = mca.SpectrumData(_spectrum(tmp_path, data))
    with pytest.raises(ValueError, match="outside"):
        spectrum.weighted_trend(0, 6, np.ones((2, 7)))
    with pytest.raises(ValueError, match="do not match"):
        spectrum.weighted_trend(0, 1, np.ones((2, 3)))


# -- SpectrumData: frame-to-point map ---------------------------------------


def test_array_counter_gives_the_row_index(tmp_path, make_master):
    make_master(primary={"energy": [1.0, 2.0]})
    data, _ = _counts(6)
    counter = [1, 2, 3, 1, 2, 3]
    spectrum = mca.SpectrumData(
        _spectrum(tmp_path, data, {"ArrayCounter": counter})
    )
    assert spectrum.n_points == 2
    assert spectrum.frames_per_row == 3 and spectrum.frames_per_point == 3
    assert spectrum.rows_per_point == 1
    np.testing.assert_array_equal(spectrum.row_index, [0, 0, 0, 1, 1, 1])
    np.testing.assert_array_equal(spectrum.point_index, spectrum.row_index)
    column = np.array([4.0, 5.0])
    assert spectrum.reduce_rows(column) is column


def test_counter_beats_division_on_an_aborted_scan(tmp_path, make_master):
    # 8 frames in two blocks of 4, but 3 rows recorded: 8 % 3 != 0.
    make_master(primary={"energy": [1.0, 2.0, 3.0]})
    data, _ = _counts(8)
    spectrum = mca.SpectrumData(
        _spectrum(tmp_path, data, {"ArrayCounter": [1, 2, 3, 4] * 2})
    )
    assert spectrum.frames_per_row is None
    assert spectrum.frames_per_point is None
    np.testing.assert_array_equal(spectrum.row_index, [0] * 4 + [1] * 4)


def test_without_a_counter_frames_divide_evenly_over_rows(
    tmp_path, make_master
):
    make_master(primary={"energy": [1.0, 2.0, 3.0]})
    data, _ = _counts(6)
    spectrum = mca.SpectrumData(_spectrum(tmp_path, data))
    np.testing.assert_array_equal(spectrum.row_index, [0, 0, 1, 1, 2, 2])
    assert spectrum.multi_frame
    # Position within the point stands in for the counter: 1, 2, 1, 2 ...
    np.testing.assert_array_equal(spectrum.odd_frames, [True, False] * 3)


def test_counter_of_the_wrong_length_is_ignored(tmp_path):
    data, _ = _counts(4)
    spectrum = mca.SpectrumData(
        _spectrum(tmp_path, data, {"ArrayCounter": [1, 2, 1]})
    )
    assert spectrum.row_index is None and spectrum.point_index is None


def test_no_map_and_no_split_without_master_or_counter(tmp_path):
    data, _ = _counts(4)
    spectrum = mca.SpectrumData(_spectrum(tmp_path, data))
    assert spectrum.n_points is None
    assert spectrum.row_index is None and not spectrum.multi_frame
    assert spectrum.odd_frames is None and spectrum.half_mask is None
    with pytest.raises(ValueError, match="no way to split"):
        spectrum.range_sum(0, 3, False, "odd")


def test_counter_that_starts_mid_point_is_not_used(tmp_path):
    data, _ = _counts(4)
    spectrum = mca.SpectrumData(
        _spectrum(tmp_path, data, {"ArrayCounter": [2, 1, 2, 1]})
    )
    assert spectrum.row_index is None


# -- SpectrumData: parity halves --------------------------------------------


@pytest.fixture
def parity(tmp_path):
    # 300 frames make the pyramid block 3, odd, so blocks and points
    # disagree about which frames are odd.
    data, ref = _counts(300, seed=3)
    factors = 1.0 + (np.arange(300) % 5)[:, None] * np.array([0.5, 0.25])
    attrs = {
        "ArrayCounter": np.tile([1, 2], 150),
        "CHAN1DTFactor": factors[:, 0],
        "CHAN2DTFactor": factors[:, 1],
    }
    spectrum = mca.SpectrumData(_spectrum(tmp_path, data, attrs))
    return spectrum, ref, factors


def _frames(first, last, parity_of):
    return [f for f in range(first, last + 1) if f % 2 == parity_of]


def test_parity_split_masks(parity):
    spectrum, _ref, _f = parity
    assert spectrum.split == "parity" and spectrum.multi_frame
    np.testing.assert_array_equal(spectrum.half_mask, np.arange(300) % 2 == 0)
    assert not spectrum.half_mask.flags.writeable


@pytest.mark.parametrize(
    "first,last", [(0, 299), (5, 140), (4, 142), (7, 8), (250, 999)]
)
@pytest.mark.parametrize("dead_time", [False, True])
def test_parity_range_sum_parts(parity, first, last, dead_time):
    spectrum, ref, factors = parity
    weight = factors if dead_time else np.ones_like(factors)
    last_real = min(last, 299)

    def total(frames):
        return sum(ref[f] * weight[f][:, None] for f in frames)

    odd = total(_frames(first, last_real, 0))
    even = total(_frames(first, last_real, 1))
    got = lambda part: spectrum.range_sum(first, last, dead_time, part)  # noqa
    np.testing.assert_allclose(got("odd"), odd)
    np.testing.assert_allclose(got("even"), even)
    np.testing.assert_allclose(got("difference"), odd - even)
    np.testing.assert_allclose(got("all"), odd + even)


def test_range_sum_rejects_unknown_part(parity):
    with pytest.raises(ValueError, match="no such part"):
        parity[0].range_sum(0, 10, False, "third")


def test_range_sum_of_an_empty_range_is_zero(parity):
    spectrum, _ref, _f = parity
    assert not spectrum.range_sum(10, 5, False).any()


# -- SpectrumData: slow dichro split ----------------------------------------


@pytest.fixture
def dichro(tmp_path, make_master):
    master = _dichro_master(
        make_master,
        energy=np.array([1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, np.nan]),
    )
    assert master.exists()
    data, ref = _counts(12, seed=5)
    return tmp_path, data, ref


def test_dichro_scan_splits_by_polarization(dichro):
    tmp_path, data, ref = dichro
    spectrum = mca.SpectrumData(_spectrum(tmp_path, data))
    assert spectrum.split == "polarization"
    assert spectrum.pol_field == "pr2_pzt_localdc"
    assert spectrum.rows_per_point == 4 and spectrum.frames_per_point == 4
    np.testing.assert_array_equal(spectrum.point_index, np.arange(12) // 4)
    plus = np.array([False, True, True, False] * 3)
    np.testing.assert_array_equal(spectrum.half_mask, plus)
    np.testing.assert_allclose(
        spectrum.range_sum(0, 11, False, "odd"), ref[plus].sum(axis=0)
    )
    np.testing.assert_allclose(
        spectrum.range_sum(0, 11, False, "difference"),
        ref[plus].sum(axis=0) - ref[~plus].sum(axis=0),
    )


def test_dichro_reduce_rows_means_each_point(dichro):
    tmp_path, data, _ref = dichro
    spectrum = mca.SpectrumData(_spectrum(tmp_path, data))
    read = mca.read_primary_field(spectrum.master, "energy")
    assert np.isnan(read[-1])
    column = read
    # The last point averages its three finite rows, ignoring the NaN.
    np.testing.assert_allclose(spectrum.reduce_rows(column), [2.5, 6.5, 10.0])


def test_set_pol_field_switches_and_rebuilds_the_half(dichro):
    tmp_path, data, ref = dichro
    spectrum = mca.SpectrumData(_spectrum(tmp_path, data))
    before = spectrum.range_sum(0, 11, False, "odd")
    spectrum.set_pol_field("nonexistent")
    assert spectrum.pol_field == "pr2_pzt_localdc"
    spectrum.set_pol_field("pr1_pzt_localdc")  # the opposite phase
    plus = np.array([True, False, False, True] * 3)
    np.testing.assert_array_equal(spectrum.half_mask, plus)
    after = spectrum.range_sum(0, 11, False, "odd")
    np.testing.assert_allclose(after, ref[plus].sum(axis=0))
    assert not np.allclose(before, after)


def test_dichro_unread_row_takes_its_place_in_the_cycle(tmp_path, make_master):
    pol = np.array([0, 1, 1, 0] * 3, float)
    pol[5] = np.nan  # would read as minus if left to the comparison
    make_master(
        primary={"energy": np.arange(12.0), "pr2_pzt_localdc": pol},
        metadata={"hints": HINTS},
        streams={"dichro_monitor": {"xas": [0, 0, 0]}},
    )
    data, _ = _counts(12)
    spectrum = mca.SpectrumData(_spectrum(tmp_path, data))
    assert spectrum.split == "polarization"
    assert bool(spectrum.half_mask[5]) is True


def test_dichro_frames_past_the_last_row_follow_the_cycle(
    tmp_path, make_master
):
    _dichro_master(make_master)
    data, _ = _counts(14)
    # Every frame starts a point, so frame == row, and 2 are past the 12.
    spectrum = mca.SpectrumData(
        _spectrum(tmp_path, data, {"ArrayCounter": np.ones(14)})
    )
    assert spectrum.split == "polarization"
    np.testing.assert_array_equal(spectrum.half_mask[12:], [False, True])


# -- monitors ---------------------------------------------------------------


def _fake(n_frames=4, row_index=None, name="scan.h5"):
    return SimpleNamespace(
        path=SimpleNamespace(name=name),
        n_frames=n_frames,
        row_index=row_index,
    )


def test_recorded_scale_spreads_points_over_frames():
    data = _fake(4, np.array([0, 0, 1, 1]))
    scale, note = mca.recorded_scale(data, np.array([2.0, 5.0]), "gI0")
    np.testing.assert_array_equal(scale, [2, 2, 5, 5])
    assert note is None


def test_recorded_scale_notes_frames_past_the_monitor():
    data = _fake(4, np.array([0, 0, 1, 1]))
    scale, note = mca.recorded_scale(data, np.array([2.0]), "gI0")
    np.testing.assert_array_equal(scale, [2, 2, np.nan, np.nan])
    assert "2 frames past the last recorded gI0" in note


def test_recorded_scale_failures_say_why():
    scale, note = mca.recorded_scale(_fake(), None, "gI0")
    assert scale is None and "no gI0 recorded" in note
    scale, note = mca.recorded_scale(_fake(), np.ones(2), "gI0")
    assert scale is None and "cannot be paired" in note


def test_monitor_scale_blanks_nonpositive_readings():
    data = _fake(4, np.array([0, 0, 1, 1]))
    scale, _ = mca.monitor_scale(data, "gI0", mon=np.array([0.0, 4.0]))
    np.testing.assert_array_equal(scale, [np.nan, np.nan, 4, 4])


def test_monitor_scale_dead_monitor_is_refused():
    data = _fake(4, np.array([0, 0, 1, 1]))
    scale, note = mca.monitor_scale(data, "gI0", mon=np.array([0.0, -1.0]))
    assert scale is None and "zero throughout" in note
    assert mca.monitor_scale(data, "gI0")[0] is None


@pytest.fixture
def paired(tmp_path, make_master):
    make_master(primary={"energy": [1.0, 2.0]})
    data, ref = _counts(8, seed=9)
    path = _spectrum(tmp_path, data, {"ArrayCounter": [1, 2, 3, 4] * 2})
    return mca.SpectrumData(path), ref


def test_computed_scale_is_the_point_mean_of_the_element(paired):
    spectrum, ref = paired
    per_frame = ref[:, 0, 0:2].sum(axis=1)  # element 1, bins 0-1
    scale, note = mca.computed_scale(
        spectrum, "vortex_total_el1", (0, 1), "all", False
    )
    expected = np.repeat([per_frame[:4].mean(), per_frame[4:].mean()], 4)
    np.testing.assert_allclose(scale, expected)
    assert note is None


def test_computed_scale_means_each_half_on_its_own(paired):
    spectrum, ref = paired
    per_frame = ref[:, 0, 0:2].sum(axis=1)
    scale, _ = mca.computed_scale(
        spectrum, "vortex_total_el1", (0, 1), "odd", False
    )
    odd = [0, 2, 4, 6]  # frames 1 and 3 of each point
    even = [1, 3, 5, 7]
    expected = np.empty(8)
    for group in ([0, 2], [4, 6], [1, 3], [5, 7]):
        expected[group] = per_frame[group].mean()
    np.testing.assert_allclose(scale, expected)
    assert set(odd) | set(even) == set(range(8))


def test_computed_scale_window_limits_the_frames_averaged(paired):
    spectrum, ref = paired
    per_frame = ref[:, 0, 0:2].sum(axis=1)
    scale, _ = mca.computed_scale(
        spectrum, "vortex_total_el1", (0, 1), "all", False, window=(0, 5)
    )
    np.testing.assert_allclose(scale[:4], per_frame[:4].mean())
    # Point 1 is only half shown: its monitor is of frames 4 and 5 alone.
    np.testing.assert_allclose(scale[4:6], per_frame[4:6].mean())
    assert np.isnan(scale[6:]).all()


def test_computed_scale_without_that_element(paired):
    spectrum, _ref = paired
    scale, note = mca.computed_scale(
        spectrum, "vortex_total_el7", (0, 1), "all", False
    )
    assert scale is None and "no element 7" in note


def test_computed_scale_uses_dead_time_when_asked(tmp_path):
    data, ref = _counts(4)
    attrs = {"CHAN1DTFactor": [2, 2, 2, 2], "CHAN2DTFactor": [1, 1, 1, 1]}
    spectrum = mca.SpectrumData(_spectrum(tmp_path, data, attrs))
    # No frame-to-point map, so the per-frame value comes back unreduced.
    scale, note = mca.computed_scale(
        spectrum, "vortex_total_el1", (0, 5), "all", True
    )
    np.testing.assert_allclose(scale, 2 * ref[:, 0].sum(axis=1))
    assert note is None


def test_monitor_scale_of_a_computed_monitor_on_an_empty_band(tmp_path):
    data = np.zeros((4, 2, 6), "uint16")
    spectrum = mca.SpectrumData(_spectrum(tmp_path, data))
    scale, note = mca.monitor_scale(spectrum, "vortex_total_el1", bins=(0, 5))
    assert scale is None and "zero throughout" in note


def test_divide_spectrum_each_half_by_its_own_monitor():
    odd = np.array([[8.0, 6.0]])
    everything = np.array([[10.0, 10.0]])
    data = SimpleNamespace(range_sum=lambda *args: odd)
    divisors = {"all": 5.0, "odd": 2.0, "even": 4.0}
    args = (data, everything, everything, divisors)
    np.testing.assert_allclose(
        mca.divide_spectrum(*args, "all", 0, 9, False), [[2, 2]]
    )
    np.testing.assert_allclose(
        mca.divide_spectrum(
            data, odd, everything, divisors, "odd", 0, 9, False
        ),
        [[4, 3]],
    )
    np.testing.assert_allclose(
        mca.divide_spectrum(
            data, odd, everything, divisors, "even", 0, 9, False
        ),
        [[2, 1.5]],
    )
    # (odd / 2) - (everything - odd) / 4
    np.testing.assert_allclose(
        mca.divide_spectrum(*args, "difference", 0, 9, False),
        [[4 - 0.5, 3 - 1]],
    )


# -- trend_points: the branches the basics do not reach ---------------------


def test_trend_points_frame_axis_with_halves():
    data = _scan([0, 0, 0, 0, 1, 1, 1, 1], [1, 0, 1, 0, 1, 0, 1, 0])
    values = np.arange(8.0)[:, None]

    x, y, label, _ = mca.trend_points(data, values, 0, "frame", "")
    np.testing.assert_array_equal(x, np.arange(8))
    assert label == mca.TREND_FRAME_AXIS and y.shape == (8, 1)

    x, y, _l, _n = mca.trend_points(data, values, 0, "frame", "", part="odd")
    np.testing.assert_array_equal(x, [0, 2, 4, 6])
    np.testing.assert_array_equal(y[:, 0], [0, 2, 4, 6])
    x, y, _l, _n = mca.trend_points(data, values, 0, "frame", "", part="even")
    np.testing.assert_array_equal(x, [1, 3, 5, 7])
    x, y, _l, _n = mca.trend_points(
        data, values, 0, "frame", "", part="difference"
    )
    np.testing.assert_array_equal(x, [0, 2, 4, 6])
    np.testing.assert_array_equal(y[:, 0], [-1, -1, -1, -1])


def test_trend_points_frame_axis_divides_by_the_scale():
    data = _scan([0, 0, 1, 1])
    values = np.array([[2.0], [4.0], [6.0], [8.0]])
    scale = np.array([2.0, 2.0, 3.0, 4.0])
    x, y, _l, _n = mca.trend_points(data, values, 0, "frame", "", scale=scale)
    np.testing.assert_allclose(y[:, 0], [1, 2, 2, 2])


def test_trend_points_without_a_point_map_plots_by_frame():
    data = SimpleNamespace(
        point_index=None, half_mask=None, path=_scan([0]).path
    )
    values = np.ones((3, 1))
    x, y, label, notes = mca.trend_points(data, values, 2, "point", "")
    np.testing.assert_array_equal(x, [2, 3, 4])
    assert label == mca.TREND_FRAME_AXIS
    assert "no frame-to-point map" in notes[0]
    # A scale still divides, once.
    _x, y, _l, _n = mca.trend_points(
        data, values, 2, "point", "", scale=np.full(3, 4.0)
    )
    np.testing.assert_allclose(y, 0.25)


def test_trend_points_window_cutting_a_point_is_noted():
    data = _scan([0, 0, 0, 0, 1, 1, 1, 1])
    values = np.arange(1.0, 5.0)[:, None]  # frames 2-5
    _x, y, _l, notes = mca.trend_points(data, values, 2, "point", "")
    np.testing.assert_array_equal(y[:, 0], [1 + 2, 3 + 4])
    assert "2 point(s) total fewer frames" in notes[0]


def test_trend_points_point_outside_the_window_is_nan():
    data = _scan([0, 0, 1, 1, 2, 2])
    values = np.ones((2, 1))
    _x, y, _l, _n = mca.trend_points(data, values, 2, "point", "")
    np.testing.assert_array_equal(y[:, 0], [np.nan, 2, np.nan])


def test_trend_points_odd_and_even_halves():
    mask = [1, 0, 1, 0, 1, 0, 1, 0]
    data = _scan([0, 0, 0, 0, 1, 1, 1, 1], mask)
    values = np.arange(1.0, 9.0)[:, None]
    _x, odd, _l, notes = mca.trend_points(
        data, values, 0, "point", "", part="odd"
    )
    np.testing.assert_array_equal(odd[:, 0], [1 + 3, 5 + 7])
    assert notes == []  # a full half is not "partial"
    _x, even, _l, _n = mca.trend_points(
        data, values, 0, "point", "", part="even"
    )
    np.testing.assert_array_equal(even[:, 0], [2 + 4, 6 + 8])


def test_trend_points_difference_with_an_empty_half_is_nan():
    data = _scan([0, 0, 1, 1], [1, 0, 1, 1])
    values = np.array([[5.0], [2.0], [7.0], [8.0]])
    _x, y, _l, _n = mca.trend_points(
        data, values, 0, "point", "", part="difference"
    )
    # Point 1 has odd frames only, so NaN rather than the half it has.
    np.testing.assert_array_equal(y[:, 0], [3, np.nan])


def test_trend_points_unequal_halves_are_noted_on_raw_only():
    data = _scan([0] * 5 + [1] * 4, [1, 0, 1, 0, 1, 1, 0, 1, 0])
    values = np.ones((9, 1))
    _x, y, _l, notes = mca.trend_points(
        data, values, 0, "point", "", part="difference"
    )
    np.testing.assert_array_equal(y[:, 0], [1, 0])
    assert "1 point(s) hold unequal numbers of odd and even" in notes[0]
    half_names = ("plus", "minus")
    _x, _y, _l, notes = mca.trend_points(
        data, values, 0, "point", "", part="difference", half_names=half_names
    )
    assert "plus and minus" in notes[0]
    _x, _y, _l, notes = mca.trend_points(
        data, values, 0, "point", "", part="difference", scale=np.ones(9)
    )
    assert notes == []


def test_trend_points_normalized_difference_divides_each_half():
    data = _scan([0, 0, 0, 0], [1, 0, 1, 0])
    values = np.array([[10.0], [6.0], [20.0], [9.0]])
    scale = np.array([2.0, 3.0, 2.0, 3.0])
    _x, y, _l, _n = mca.trend_points(
        data, values, 0, "point", "", part="difference", scale=scale
    )
    np.testing.assert_allclose(y[:, 0], [30 / 4 - 15 / 6])


def test_trend_points_unknown_monitor_gives_nan_not_raw_counts():
    data = _scan([0, 0, 1, 1])
    values = np.full((4, 1), 5.0)
    scale = np.array([1.0, 1.0, np.nan, np.nan])
    _x, y, _l, _n = mca.trend_points(data, values, 0, "point", "", scale=scale)
    np.testing.assert_allclose(y[:, 0], [5.0, np.nan])


def test_trend_points_field_without_values_notes_it():
    data = _scan([0, 0, 1, 1])
    x, y, label, notes = mca.trend_points(
        data, np.ones((4, 1)), 0, "field", "energy"
    )
    np.testing.assert_array_equal(x, [0, 1])
    assert label == mca.TREND_POINT_AXIS
    assert "no energy recorded" in notes[0]


def test_trend_points_from_a_real_parity_scan(paired):
    spectrum, ref = paired
    raw, _ = spectrum.roi_trend(1, 3)
    x, y, label, notes = mca.trend_points(
        spectrum,
        raw,
        0,
        "field",
        "energy",
        x_values=np.array([7.0, 8.0]),
        part="difference",
    )
    roi = ref[:, :, 1:4].sum(axis=2)
    expected = [
        roi[[4 * p, 4 * p + 2]].sum(axis=0)
        - roi[[4 * p + 1, 4 * p + 3]].sum(axis=0)
        for p in range(2)
    ]
    np.testing.assert_allclose(y, expected)
    np.testing.assert_array_equal(x, [7, 8])
    assert label == "energy" and notes == []


def test_frame_pairs_drops_an_unpartnered_tail_and_can_be_empty():
    values = np.arange(4.0)[:, None]
    odd = np.array([True, False, True, True])
    x, y = mca.frame_pairs(values, np.zeros(4, int), odd, 0)
    np.testing.assert_array_equal(x, [0])
    np.testing.assert_array_equal(y[:, 0], [-1])
    x, y = mca.frame_pairs(values, np.zeros(4, int), np.ones(4, bool), 0)
    assert x.size == 0 and y.shape == (0, 1)


# -- unreadable and incomplete files ----------------------------------------


@pytest.fixture
def garbage(tmp_path):
    path = tmp_path / "garbage.h5"
    path.write_bytes(b"not an hdf5 file")
    return path


def test_unreadable_files_give_empty_answers(garbage):
    assert mca.is_multi_frame_scan(garbage) is False
    assert mca.stream_length(garbage, mca.PRIMARY_STREAM_PATH) is None
    assert mca.primary_fields(garbage) == []
    assert mca.read_primary_field(garbage, "a") is None


def test_spectrum_without_a_cube(tmp_path):
    path = tmp_path / "vortex" / "scan_00001.h5"
    path.parent.mkdir()
    with h5py.File(path, "w") as f:
        f["entry/other"] = 1
    with pytest.raises(RuntimeError, match="no spectrum cube"):
        mca.SpectrumData(path)


def test_spectrum_too_many_frames_is_refused(tmp_path, monkeypatch):
    data, _ = _counts(4)
    monkeypatch.setattr(mca, "MAX_TOTAL_FRAMES", 3)
    with pytest.raises(RuntimeError, match="more than"):
        mca.SpectrumData(_spectrum(tmp_path, data))


def test_n_points_is_none_without_a_primary_stream(tmp_path, make_master):
    master = make_master(primary={})
    data, _ = _counts(4)
    spectrum = mca.SpectrumData(_spectrum(tmp_path, data))
    assert master.exists() and spectrum.n_points is None
    assert spectrum.frames_per_row is None


def test_n_points_is_none_without_a_primary_group(tmp_path):
    with h5py.File(tmp_path / "scan_00001_master.hdf", "w") as f:
        f["entry/x"] = 1
    data, _ = _counts(4)
    assert mca.SpectrumData(_spectrum(tmp_path, data)).n_points is None


# -- the softglue's per-half I0 (HALF_MONITORS) -----------------------------

HIST = "sgz_vortex_histdma_hist"


def test_read_primary_matrix(make_master):
    master = make_master(primary={"m": [[1, 2], [3, 4]], "a": [1, 2]})
    np.testing.assert_array_equal(
        mca.read_primary_matrix(master, "m"), [[1, 2], [3, 4]]
    )
    assert mca.read_primary_matrix(master, "a") is None
    assert mca.read_primary_matrix(master, "absent") is None
    assert mca.read_primary_matrix(None, "m") is None


@pytest.fixture
def softglue(tmp_path, make_master):
    # Three points of four frames: frames 1 and 3 of a point are plus (the
    # odd half, column 0), frames 2 and 4 minus (column 1).
    rng = np.random.default_rng(7)
    hist = rng.uniform(1e4, 2e4, size=(3, 2))
    make_master(primary={"energy": [1.0, 2.0, 3.0], HIST: hist})
    data, ref = _counts(12, elements=3, bins=8, seed=7)
    spectrum = mca.SpectrumData(
        _spectrum(tmp_path, data, {"ArrayCounter": [1, 2, 3, 4] * 3})
    )
    return spectrum, ref, hist


def test_half_monitor_reduces_as_process_vortex_xmcd(softglue):
    spectrum, ref, hist = softglue
    lo, hi = 2, 5
    # process_vortex_xmcd, written out: per point, plus frames ::2 over
    # column 0 and minus frames 1::2 over column 1, mean over elements.
    roi = ref[:, :, lo : hi + 1].sum(axis=2).reshape(3, 4, 3)
    plus = roi[:, ::2].sum(axis=1) / hist[:, [0]]
    minus = roi[:, 1::2].sum(axis=1) / hist[:, [1]]

    mat = mca.read_primary_matrix(spectrum.master, HIST)
    scale, note = mca.monitor_scale(spectrum, HIST, mon=mat)
    assert note is None
    values, _ = spectrum.roi_trend(lo, hi)

    def trend(part, **kw):
        return mca.trend_points(
            spectrum, values, 0, "point", "", part=part, scale=scale, **kw
        )[1]

    np.testing.assert_allclose(trend("odd"), plus)
    np.testing.assert_allclose(trend("even"), minus)
    np.testing.assert_allclose(trend("difference"), plus - minus)
    xas = trend("all", halves_mean=True)
    np.testing.assert_allclose(xas, (plus + minus) / 2)
    np.testing.assert_allclose(xas.mean(axis=1), ((plus + minus) / 2).mean(1))
    # Without halves_mean Sum stays the ratio of totals.
    np.testing.assert_allclose(
        trend("all"), roi.sum(axis=1) / hist.sum(axis=1, keepdims=True)
    )

    # The spectrum pane: Sum is the mean of the two halves' ratios.
    mask = spectrum.half_mask
    divisors = {
        "all": np.nansum(scale),
        "odd": np.nansum(scale[mask]),
        "even": np.nansum(scale[~mask]),
    }
    totals = spectrum.range_sum(0, 11, False)
    got = mca.divide_spectrum(
        spectrum, totals, totals, divisors, "all", 0, 11, False, True
    )
    odd_spec = ref[mask].sum(axis=0)
    even_spec = ref[~mask].sum(axis=0)
    np.testing.assert_allclose(
        got,
        (odd_spec / hist[:, 0].sum() + even_spec / hist[:, 1].sum()) / 2,
    )


def test_half_monitor_notes_frames_past_the_last_row(softglue):
    spectrum, _ref, hist = softglue
    scale, note = mca.monitor_scale(spectrum, HIST, mon=hist[:2])
    assert np.isnan(scale[8:]).all() and np.isfinite(scale[:8]).all()
    assert "4 frames past the last recorded" in note
    scale, note = mca.monitor_scale(spectrum, HIST, mon=None)
    assert scale is None and "no sgz_vortex_histdma_hist" in note
