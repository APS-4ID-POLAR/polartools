# Copyright (c) 2020, UChicago Argonne, LLC.
# See LICENSE file for details.
"""scan_analysis functions that take a master file path, on synthetic files."""

import numpy as np
import pytest

from polartools import scan_analysis as sa
from polartools.master_file import MODE_DICHRO
from polartools.master_file import MODE_LOCKIN_POL

LOCKIN = {"polarization": "lockin"}


def _stage(sx=0.0, sy=0.0, srot=0.0, temp=20.0):
    """A baseline carrying the whole bmag sample stage and the temperature."""
    return {
        "bmag_sx": (sx, sx),
        "bmag_sy": (sy, sy),
        "bmag_srot": (srot, srot),
        sa.TEMPERATURE_FIELD: (temp, temp),
    }


def _lockin_primary(n=4, **extra):
    base = {
        "energy": np.linspace(7.0, 7.3, n),
        "LockDC": np.full(n, 10.0),
        "LockAC": np.full(n, 3.0),
        "LockACoff": np.full(n, 1.0),
    }
    base.update(extra)
    return base


def _lockin(make_master, name, baseline=None, **extra):
    return make_master(
        name,
        primary=_lockin_primary(**extra),
        metadata={"hints": LOCKIN},
        baseline=baseline,
    )


def _energy_scan(make_master, name, baseline=None, plan="scan"):
    return make_master(
        name,
        primary={"energy": [1.0, 2.0, 3.0]},
        metadata={"plan_name": plan, "motors": ["energy"]},
        baseline=baseline,
    )


# -- reduce_defaults ------------------------------------------------------


def _channels(**columns):
    return {k: np.asarray(v, dtype=float) for k, v in columns.items()}


def test_reduce_defaults_no_channels():
    assert sa.reduce_defaults("unused", []) == ("", "")


def test_reduce_defaults_uses_hinted_pair(make_master):
    path = make_master(
        "rd_a_master.hdf",
        primary={"det": [1, 2], "mon": [2, 2]},
        metadata={"hints": {"detectors": ["det"], "monitor": "mon"}},
    )
    assert sa.reduce_defaults(path, ["det", "mon"]) == ("det", "mon")


def test_reduce_defaults_skips_a_dead_hinted_monitor(make_master):
    path = make_master(
        "rd_b_master.hdf",
        primary={"det": [1, 2], "bI0": [0, 0], "4idgI0": [2, 2]},
        metadata={"hints": {"detectors": ["det"], "monitor": "bI0"}},
    )
    channels = ["4idgI0", "bI0", "det"]
    assert sa.reduce_defaults(path, channels) == ("det", "4idgI0")


def test_reduce_defaults_half_a_hint_is_ignored(make_master):
    path = make_master(
        "rd_c_master.hdf",
        primary={"det": [1, 2], "bI1": [1, 2], "bI0": [2, 2]},
        metadata={"hints": {"detectors": ["det"]}},
    )
    assert sa.reduce_defaults(path, ["bI0", "bI1", "det"]) == ("bI1", "bI0")


def test_reduce_defaults_falls_back_to_first_channel(make_master):
    path = make_master("rd_d_master.hdf", primary={"foo": [1], "bar": [1]})
    assert sa.reduce_defaults(path, ["foo", "bar"]) == ("foo", "foo")


def test_reduce_defaults_lockin_detector_is_lockdc(make_master):
    path = make_master(
        "rd_e_master.hdf",
        primary=_lockin_primary(mon=np.full(4, 2.0), det=np.full(4, 1.0)),
        metadata={"hints": {**LOCKIN, "detectors": ["det"], "monitor": "mon"}},
    )
    channels = ["LockDC", "det", "energy", "mon"]
    assert sa.reduce_defaults(path, channels) == ("LockDC", "mon")


def test_reduce_defaults_all_dead_gives_best_guess(make_master):
    path = make_master(
        "rd_f_master.hdf",
        primary={"bI1": [1, 2], "bI0": [0, 0]},
    )
    assert sa.reduce_defaults(path, ["bI0", "bI1"]) == ("bI1", "bI0")


# -- read_grid ------------------------------------------------------------

SLOW = np.repeat([0.0, 1.0, 2.0], 4)
FAST = np.tile([0.0, 0.5, 1.0, 1.5], 3)
VALUES = 10 * SLOW + 2 * FAST  # cell (i, j) -> 10 i + j


def _grid_scan(make_master, name, primary, shape=(3, 4), **meta):
    return make_master(
        name,
        primary=primary,
        metadata={
            "plan_name": "grid_scan",
            "motors": ["sy", "sx"],
            "shape": list(shape),
            **meta,
        },
    )


def test_read_grid_lays_values_on_raster(make_master):
    path = _grid_scan(
        make_master,
        "grid_a.hdf",
        {"sy": SLOW, "sx": FAST, "det": VALUES},
    )
    grid = sa.read_grid(path, "det")
    assert (grid["x_name"], grid["y_name"], grid["points"]) == ("sx", "sy", 12)
    np.testing.assert_array_equal(grid["x"], [0.0, 0.5, 1.0, 1.5])
    np.testing.assert_array_equal(grid["y"], [0.0, 1.0, 2.0])
    expected = 10 * np.arange(3)[:, None] + np.arange(4)[None, :]
    np.testing.assert_array_equal(grid["z"], expected)


def test_read_grid_handles_snaked_rows(make_master):
    fast = FAST.reshape(3, 4).copy()
    fast[1] = fast[1][::-1]
    fast = fast.ravel()
    path = _grid_scan(
        make_master,
        "grid_b.hdf",
        {"sy": SLOW, "sx": fast, "det": 10 * SLOW + 2 * fast},
    )
    expected = 10 * np.arange(3)[:, None] + np.arange(4)[None, :]
    np.testing.assert_array_equal(sa.read_grid(path, "det")["z"], expected)


def test_read_grid_uses_setpoint_when_readback_wanders(make_master):
    rng = np.random.default_rng(0)
    path = _grid_scan(
        make_master,
        "grid_c.hdf",
        {
            "sy": SLOW + rng.normal(0, 1e-3, 12),
            "sx": FAST + rng.normal(0, 1e-3, 12),
            "sy_user_setpoint": SLOW,
            "sx_user_setpoint": FAST,
            "det": VALUES,
        },
    )
    grid = sa.read_grid(path, "det")
    np.testing.assert_array_equal(grid["x"], [0.0, 0.5, 1.0, 1.5])
    assert grid["z"][2, 3] == 23.0


def test_read_grid_normalizes_by_monitor(make_master):
    det = VALUES + 1.0
    path = _grid_scan(
        make_master,
        "grid_d.hdf",
        {"sy": SLOW, "sx": FAST, "det": det, "mon": np.full(12, 2.0)},
    )
    ratio = sa.read_grid(path, "det", "mon")["z"]
    np.testing.assert_allclose(ratio.ravel(), det / 2.0)
    logged = sa.read_grid(path, "det", "mon", transmission=True)["z"]
    np.testing.assert_allclose(logged.ravel(), np.log(2.0 / det))


def test_read_grid_partial_scan_keeps_rows_reached(make_master):
    path = _grid_scan(
        make_master,
        "grid_e.hdf",
        {"sy": SLOW[:8], "sx": FAST[:8], "det": VALUES[:8]},
    )
    grid = sa.read_grid(path, "det")
    assert grid["z"].shape == (2, 4) and grid["points"] == 8


def test_read_grid_none_when_motors_move_together(make_master):
    ramp = np.arange(6.0)
    path = _grid_scan(
        make_master,
        "grid_f.hdf",
        {"sy": ramp, "sx": ramp, "det": ramp},
        shape=(2, 3),
    )
    assert sa.read_grid(path, "det") is None


def test_read_grid_none_without_two_motors_or_columns(make_master):
    one = make_master(
        "grid_g.hdf",
        primary={"sx": FAST, "det": VALUES},
        metadata={"motors": ["sx"]},
    )
    no_value = _grid_scan(make_master, "grid_h.hdf", {"sy": SLOW, "sx": FAST})
    no_axis = _grid_scan(make_master, "grid_i.hdf", {"sy": SLOW, "det": SLOW})
    assert sa.read_grid(one, "det") is None
    assert sa.read_grid(no_value, "det") is None
    assert sa.read_grid(no_axis, "det") is None


def _dichro_mesh(make_master, name, positioner1, positioner2, **meta):
    return make_master(
        name,
        primary={"det": [0, 0]},
        streams={
            "dichro_monitor": {
                "dichro_positioner1": positioner1,
                "dichro_positioner2": positioner2,
                "dichro_xas": VALUES,
            }
        },
        metadata={
            "plan_name": "grid_scan",
            "motors": ["sy", "sx"],
            "shape": [3, 4],
            "hints": {"gridding": "rectilinear"},
            **meta,
        },
    )


def test_read_grid_reduced_stream_uses_motor_names_as_labels(make_master):
    path = _dichro_mesh(make_master, "grid_j.hdf", SLOW, FAST)
    grid = sa.read_grid(path, "dichro_xas", stream="dichro_monitor")
    assert (grid["x_name"], grid["y_name"]) == ("sx", "sy")
    assert grid["z"][1, 2] == 12.0


def test_read_grid_reduced_stream_snaps_wandering_positioners(make_master):
    rng = np.random.default_rng(1)
    path = _dichro_mesh(
        make_master,
        "grid_k.hdf",
        SLOW + rng.normal(0, 1e-3, 12),
        FAST + rng.normal(0, 1e-3, 12),
    )
    grid = sa.read_grid(path, "dichro_xas", stream="dichro_monitor")
    np.testing.assert_allclose(grid["x"], [0, 0.5, 1.0, 1.5], atol=2e-3)
    np.testing.assert_allclose(grid["y"], [0, 1, 2], atol=2e-3)
    np.testing.assert_array_equal(grid["z"].ravel(), VALUES)


def test_read_grid_reduced_stream_needs_a_mesh_declaration(make_master):
    path = _dichro_mesh(
        make_master, "grid_l.hdf", SLOW, FAST, hints={"polarization": "x"}
    )
    assert sa.read_grid(path, "dichro_xas", stream="dichro_monitor") is None


# -- read_dichro_grid -----------------------------------------------------

PLUS, MINUS = 5.0, 1.0


def _dichro_cells(make_master, name, pr_levels=(0.5, -0.5), **meta):
    # Every cell twice, once per retarder setting, plus above minus by 4.
    slow = np.repeat(SLOW, 2)
    fast = np.repeat(FAST, 2)
    pr = np.tile(pr_levels, 12)
    cell = 10 * np.repeat(np.arange(3), 8) + np.tile(
        np.repeat(np.arange(4), 2), 3
    )
    det = cell + np.tile([PLUS, MINUS], 12)
    return make_master(
        name,
        primary={
            "sy": slow,
            "sx": fast,
            "pr2_pzt_localdc": pr,
            "det": det,
            "mon": np.ones(24),
        },
        metadata={
            "plan_name": "grid_scan",
            "motors": ["sy", "sx"],
            "shape": [3, 4],
            "hints": {"gridding": "rectilinear"},
            **meta,
        },
    )


def test_read_dichro_grid_xas_and_xmcd(make_master):
    path = _dichro_cells(make_master, "dg_a_master.hdf")
    (name_a, xas), (name_b, xmcd) = sa.read_dichro_grid(path, "det", "mon")
    assert (name_a, name_b) == ("xas", "xmcd")
    cells = 10 * np.arange(3)[:, None] + np.arange(4)[None, :]
    np.testing.assert_allclose(xas["z"], cells + 3.0)  # (5 + 1) / 2
    np.testing.assert_allclose(xmcd["z"], np.full((3, 4), 4.0))
    assert (xas["x_name"], xas["y_name"], xas["points"]) == ("sx", "sy", 12)


def test_read_dichro_grid_plus_is_larger_retarder(make_master):
    path = _dichro_cells(make_master, "dg_b_master.hdf", pr_levels=(-0.5, 0.5))
    xmcd = sa.read_dichro_grid(path, "det", "mon")[1][1]["z"]
    np.testing.assert_allclose(xmcd, np.full((3, 4), -4.0))


def test_read_dichro_grid_transmission(make_master):
    path = _dichro_cells(make_master, "dg_c_master.hdf")
    xmcd = sa.read_dichro_grid(path, "det", "mon", transmission=True)[1][1]
    # monitor is 1, so mu = log(1/det); cell (0, 0) has det 5 and 1.
    expected = np.log(1 / PLUS) - np.log(1 / MINUS)
    np.testing.assert_allclose(xmcd["z"][0, 0], expected)


def test_read_dichro_grid_none_without_inputs(make_master):
    path = _dichro_cells(make_master, "dg_d_master.hdf")
    assert sa.read_dichro_grid(path, "", "mon") is None
    assert sa.read_dichro_grid(path, "det", "") is None
    assert sa.read_dichro_grid(path, "det", "absent") is None


def test_read_dichro_grid_none_for_one_retarder_setting(make_master):
    path = _dichro_cells(make_master, "dg_e_master.hdf", pr_levels=(0.5, 0.5))
    assert sa.read_dichro_grid(path, "det", "mon") is None


def test_read_dichro_grid_none_when_not_a_mesh(make_master):
    path = _dichro_cells(
        make_master, "dg_f_master.hdf", hints={"polarization": "fixed"}
    )
    assert sa.read_dichro_grid(path, "det", "mon") is None


# -- baseline_trend_fields ------------------------------------------------


def _trend_scans(make_master, baselines):
    return [
        make_master(f"trend_{len(baselines)}_{i}_master.hdf", baseline=b)
        for i, b in enumerate(baselines)
    ]


def test_baseline_trend_fields_needs_two_scans(make_master):
    (path,) = _trend_scans(make_master, [{"a": (1.0, 1.0)}])
    assert sa.baseline_trend_fields([path]) == []
    assert sa.baseline_trend_fields([]) == []


def test_baseline_trend_fields_ranks_by_motion_over_noise(make_master):
    baselines = [
        {
            "z_exact": (v, v),
            "a_drift": (v - 0.005, v + 0.005),
            "still": (3.0, 3.0),
            "noisy": (10 * v, 10 * v + 20.0),
            "partial": (v, v),
        }
        for v in (0.0, 1.0, 2.0)
    ]
    del baselines[2]["partial"]
    paths = _trend_scans(make_master, baselines)
    assert sa.baseline_trend_fields(paths) == ["z_exact", "a_drift"]


def test_baseline_trend_fields_ignores_text_fields(make_master):
    import h5py

    from polartools.master_file import BASELINE_PATH

    paths = _trend_scans(
        make_master, [{"move": (v, v)} for v in (0.0, 1.0, 2.0)]
    )
    for path in paths:
        with h5py.File(path, "a") as f:
            f[f"{BASELINE_PATH}/dir/value_start"] = np.array(b"y-")
            f[f"{BASELINE_PATH}/dir/value_end"] = np.array(b"y+")
    assert sa.baseline_trend_fields(paths) == ["move"]


# -- lockin_groups --------------------------------------------------------


def test_lockin_groups_pairs_same_spot_and_temperature(make_master):
    a = _lockin(make_master, "lg_a_master.hdf", _stage(temp=20.0))
    b = _lockin(make_master, "lg_b_master.hdf", _stage(temp=20.9))
    c = _lockin(make_master, "lg_c_master.hdf", _stage(sx=0.05, temp=20.0))
    assert sa.lockin_groups([a, c, b]) == [[a, b], [c]]


def test_lockin_groups_splits_on_temperature(make_master):
    a = _lockin(make_master, "lg_d_master.hdf", _stage(temp=20.0))
    b = _lockin(make_master, "lg_e_master.hdf", _stage(temp=40.0))
    assert sa.lockin_groups([a, b]) == [[a], [b]]


def test_lockin_groups_leaves_scans_without_baseline_alone(make_master):
    a = _lockin(make_master, "lg_f_master.hdf", _stage())
    b = _lockin(make_master, "lg_g_master.hdf")
    c = _lockin(make_master, "lg_h_master.hdf")
    assert sa.lockin_groups([a, b, c]) == [[a], [b], [c]]


def test_lockin_groups_leaves_field_stepped_scan_alone(make_master):
    a = _lockin(make_master, "lg_i_master.hdf", _stage())
    stepped = _lockin(
        make_master,
        "lg_j_master.hdf",
        _stage(),
        bmag_kepco_current=[30, 30, -30, -30],
    )
    assert sa.lockin_groups([a, stepped]) == [[a], [stepped]]


# -- scan_signature / scan_groups ----------------------------------------


def test_scan_signature_is_plan_and_recorded_motors(make_master):
    path = make_master(
        "sig_a.hdf",
        primary={"energy": [1, 2]},
        metadata={"plan_name": "rel_scan", "motors": ["energy", "ghost"]},
    )
    assert sa.scan_signature(path) == ("rel_scan", ("energy",))


def test_scan_signature_none_when_nothing_stepped(make_master):
    count = make_master(
        "sig_b.hdf", primary={"det": [1]}, metadata={"plan_name": "count"}
    )
    unrecorded = make_master(
        "sig_c.hdf",
        primary={"det": [1]},
        metadata={"plan_name": "scan", "motors": ["energy"]},
    )
    assert sa.scan_signature(count) is None
    assert sa.scan_signature(unrecorded) is None


def test_scan_groups_repeats_group_series_do_not(make_master):
    a = _energy_scan(make_master, "sg_a_master.hdf", _stage(sy=0.0, temp=20))
    b = _energy_scan(make_master, "sg_b_master.hdf", _stage(sy=0.0, temp=20.8))
    c = _energy_scan(make_master, "sg_c_master.hdf", _stage(sy=0.2, temp=20))
    assert sa.scan_groups([a, c, b]) == [[a, b], [c]]


def test_scan_groups_different_plan_is_separate(make_master):
    a = _energy_scan(make_master, "sg_d_master.hdf", _stage())
    b = _energy_scan(make_master, "sg_e_master.hdf", _stage(), plan="other")
    assert sa.scan_groups([a, b]) == [[a], [b]]


def test_scan_groups_stage_without_a_whole_set_is_alone(make_master):
    partial = {"bmag_sx": (0.0, 0.0), "bmag_sy": (0.0, 0.0)}
    a = _energy_scan(make_master, "sg_f_master.hdf", partial)
    b = _energy_scan(make_master, "sg_g_master.hdf", partial)
    assert sa.scan_groups([a, b]) == [[a], [b]]


def test_scan_groups_uses_huber_stage_too(make_master):
    huber = {
        f"huber_euler_{axis}": (0.0, 0.0)
        for axis in ("x", "y", "z", "chi", "phi")
    }
    a = _energy_scan(make_master, "sg_h_master.hdf", huber)
    b = _energy_scan(make_master, "sg_i_master.hdf", huber)
    assert sa.scan_groups([a, b]) == [[a, b]]


def test_scan_groups_count_scans_stay_alone(make_master):
    a = make_master("sg_j_master.hdf", baseline=_stage())
    b = make_master("sg_k_master.hdf", baseline=_stage())
    assert sa.scan_groups([a, b]) == [[a], [b]]


# -- units ---------------------------------------------------------------


def _tags(*numbers):
    from pathlib import Path

    paths = [Path(f"s_{n:05d}_master.hdf") for n in numbers]
    from polartools.master_file import scan_tags

    return scan_tags(paths), paths


@pytest.mark.parametrize(
    "numbers, expected",
    [
        ((236,), "00236"),
        ((235, 236), "00235-00236"),
        ((228, 229, 230, 231), "00228-00231"),
        ((235, 237), "00235+00237"),
    ],
)
def test_unit_tag(numbers, expected):
    tags, paths = _tags(*numbers)
    assert sa._unit_tag(tags, paths) == expected


def test_unit_tag_joins_prefixed_tags_with_plus():
    from pathlib import Path

    from polartools.master_file import scan_tags

    paths = [Path("a_00001_master.hdf"), Path("b_00001_master.hdf")]
    assert sa._unit_tag(scan_tags(paths), paths) == "a 00001+b 00001"


def test_contrast_units_dichro_alone_lockin_pooled(make_master):
    dichro = make_master("cu_00001_master.hdf", baseline=_stage())
    first = _lockin(make_master, "cu_00002_master.hdf", _stage(temp=20.0))
    second = _lockin(make_master, "cu_00003_master.hdf", _stage(temp=20.5))
    assert sa.contrast_units([dichro, first, second]) == [
        ("00001", [dichro], MODE_DICHRO),
        ("00002-00003", [first, second], MODE_LOCKIN_POL),
    ]


def test_contrast_units_follow_listing_order(make_master):
    first = _lockin(make_master, "cu_00012_master.hdf", _stage())
    dichro = make_master("cu_00011_master.hdf")
    second = _lockin(make_master, "cu_00013_master.hdf", _stage())
    units = sa.contrast_units([dichro, first, second])
    assert [u[0] for u in units] == ["00011", "00012-00013"]


def test_averaged_units_joins_repeats(make_master):
    a = _energy_scan(make_master, "au_00001_master.hdf", _stage())
    b = _energy_scan(make_master, "au_00002_master.hdf", _stage())
    c = _energy_scan(make_master, "au_00003_master.hdf", _stage(sy=0.2))
    paths = [a, b, c]
    joined, names = sa.averaged_units(sa.contrast_units(paths), paths)
    assert names == ["00001-00002"]
    assert joined == [
        ("00001-00002", [a, b], MODE_DICHRO),
        ("00003", [c], MODE_DICHRO),
    ]


def test_averaged_units_leaves_distinct_modes_apart(make_master):
    a = _energy_scan(make_master, "au_00011_master.hdf", _stage())
    b = _energy_scan(make_master, "au_00012_master.hdf", _stage())
    units = [("00011", [a], MODE_DICHRO), ("00012", [b], MODE_LOCKIN_POL)]
    joined, names = sa.averaged_units(units, [a, b])
    assert joined == units and names == []


# -- read_contrast_columns -------------------------------------------------

ENERGY = np.array([7.0, 7.0, 7.0, 7.0, 7.1, 7.1, 7.1, 7.1])


def _dichro_scan(make_master, name, monitor=None, **extra):
    primary = {
        "energy": ENERGY,
        "pr2_pzt_localdc": np.tile([1.0, 1.0, -1.0, -1.0], 2),
        "bmag_kepco_current": np.tile([1.0, -1.0], 4),
        "det": np.arange(8.0),
        "mon": np.full(8, 100.0) if monitor is None else monitor,
    }
    primary.update(extra)
    return make_master(name, primary=primary)


def test_read_contrast_columns_dichro(make_master):
    path = _dichro_scan(make_master, "rc_a_master.hdf")
    columns, missing, removed = sa.read_contrast_columns(
        [path], MODE_DICHRO, "det", "mon"
    )
    assert missing == [] and removed == 0
    assert set(columns) == {"energy", "detector", "monitor", "pr", "step"}
    np.testing.assert_array_equal(columns["energy"], ENERGY)
    np.testing.assert_array_equal(columns["detector"], np.arange(8.0))
    np.testing.assert_array_equal(columns["step"], np.tile([1.0, -1.0], 4))


def test_read_contrast_columns_joins_files(make_master):
    a = _dichro_scan(make_master, "rc_b_master.hdf")
    b = _dichro_scan(make_master, "rc_c_master.hdf")
    columns, _, _ = sa.read_contrast_columns([a, b], MODE_DICHRO, "det", "mon")
    np.testing.assert_array_equal(columns["energy"], np.tile(ENERGY, 2))


def test_read_contrast_columns_reports_missing_fields(make_master):
    path = make_master("rc_d_master.hdf", primary={"energy": [1.0]})
    columns, missing, removed = sa.read_contrast_columns(
        [path], MODE_DICHRO, "det", "mon"
    )
    assert columns == {} and removed == 0
    assert missing == ["pr2_pzt_localdc", "bmag_kepco_current", "det", "mon"]


def test_read_contrast_columns_cuts_to_shortest_column(make_master):
    path = make_master(
        "rc_e_master.hdf",
        primary={
            "energy": [1.0, 2.0, 3.0],
            "pr2_pzt_localdc": [1.0, -1.0, 1.0],
            "bmag_kepco_current": [1.0, 1.0],
            "det": [1.0, 2.0, 3.0],
            "mon": [1.0, 1.0, 1.0],
        },
    )
    columns, _, _ = sa.read_contrast_columns([path], MODE_DICHRO, "det", "mon")
    assert all(column.size == 2 for column in columns.values())


def test_read_contrast_columns_lockin_difference_and_baseline_field(
    make_master,
):
    path = _lockin(
        make_master,
        "rc_f_master.hdf",
        {"bmag_kepco_current": (30.0, 30.04)},
        mon=np.full(4, 2.0),
        det=np.arange(4.0),
    )
    columns, missing, _ = sa.read_contrast_columns(
        [path], MODE_LOCKIN_POL, "det", "mon"
    )
    assert missing == []
    np.testing.assert_array_equal(columns["ac"], np.full(4, 2.0))  # 3 - 1
    np.testing.assert_allclose(columns["step"], np.full(4, 30.02))


def test_read_contrast_columns_lockin_prefers_recorded_field(make_master):
    path = _lockin(
        make_master,
        "rc_g_master.hdf",
        {"bmag_kepco_current": (30.0, 30.0)},
        mon=np.full(4, 2.0),
        det=np.arange(4.0),
        bmag_kepco_current=[30.0, 30.0, -30.0, -30.0],
    )
    columns, _, _ = sa.read_contrast_columns(
        [path], MODE_LOCKIN_POL, "det", "mon"
    )
    np.testing.assert_array_equal(columns["step"], [30.0, 30.0, -30.0, -30.0])


def test_read_contrast_columns_lockin_without_any_field_is_missing(
    make_master,
):
    path = _lockin(
        make_master,
        "rc_h_master.hdf",
        mon=np.full(4, 2.0),
        det=np.arange(4.0),
    )
    columns, missing, _ = sa.read_contrast_columns(
        [path], MODE_LOCKIN_POL, "det", "mon"
    )
    assert columns == {} and missing == ["bmag_kepco_current"]


def test_read_contrast_columns_drops_lone_dropouts(make_master):
    monitor = np.full(8, 100.0)
    monitor[2] = 1.0  # beam gone for that point alone
    path = _dichro_scan(make_master, "rc_i_master.hdf", monitor=monitor)
    columns, _, removed = sa.read_contrast_columns(
        [path], MODE_DICHRO, "det", "mon", drop_spikes=True
    )
    assert removed == 1
    np.testing.assert_array_equal(
        columns["detector"], [0.0, 1.0, 3.0, 4.0, 5.0, 6.0, 7.0]
    )
    kept, _, none = sa.read_contrast_columns([path], MODE_DICHRO, "det", "mon")
    assert none == 0 and kept["detector"].size == 8


# ---------------------------------------------------------------------------
# 2D series map (the scan viewer's "Plot 2D" row)
# ---------------------------------------------------------------------------


def test_parse_scan_selection():
    # plot_2d's from, to, step triplets
    assert sa.parse_scan_selection("69, 72, 1, 90, 98, 4") == [
        69,
        70,
        71,
        72,
        90,
        94,
        98,
    ]
    assert sa.parse_scan_selection("5 5 1  3,5,1") == [5, 3, 4]  # once each
    assert sa.parse_scan_selection("  ") == []
    for bad in ("69, 98", "69, x, 1", "9, 3, 1", "3, 9, 0", "69-98"):
        with pytest.raises(ValueError):
            sa.parse_scan_selection(bad)


def _series_scan(make_master, number, temp, points=5, offset=0.0):
    x = np.linspace(0.0, 1.0, points)
    return make_master(
        f"s_{number:05d}_master.hdf",
        primary={
            "mu": x,
            "det": 10 * (x + offset + 1),
            "mon": np.full(points, 2.0),
        },
        baseline={"temp": (temp - 0.5, temp + 0.5)},
    )


def test_read_series_map_rows_by_scan_number(make_master):
    paths = [
        _series_scan(make_master, n, 10.0 + n, offset=n) for n in (3, 1, 2)
    ]
    m = sa.read_series_map(
        paths, "det", "mu", monitor_field="mon", parameter=sa.SERIES_SCAN_NUMBER
    )
    assert m["y_name"] == "scan number"
    assert m["z"].shape == (3, 5)
    # sorted by Y, which here is the scan number
    np.testing.assert_allclose(m["y"][:, 0], [1.0, 2.0, 3.0])
    np.testing.assert_allclose(m["z"][0], 5 * (np.linspace(0, 1, 5) + 2))
    assert m["averaged"] == 0 and m["skipped"] == []


def test_read_series_map_index_in_the_order_given(make_master):
    # Repeats with nothing stepped between them: 1, 2, 3 as given, which is
    # also what no parameter at all means.
    paths = [_series_scan(make_master, n, 10.0, offset=n) for n in (3, 1, 2)]
    for parameter in ("", sa.SERIES_INDEX):
        m = sa.read_series_map(paths, "det", "mu", parameter=parameter)
        assert m["y_name"] == "scan index"
        np.testing.assert_allclose(m["y"][:, 0], [1.0, 2.0, 3.0])
        assert [row for row in m["scans"]] == [["00003"], ["00001"], ["00002"]]
        assert m["averaged"] == 0


def test_read_series_map_baseline_parameter_and_repeats(make_master):
    paths = [
        _series_scan(make_master, 1, 20.0, offset=0.0),
        _series_scan(make_master, 2, 10.0, offset=1.0),
        _series_scan(make_master, 3, 20.0, offset=2.0),
    ]
    m = sa.read_series_map(paths, "det", "mu", parameter="temp")
    np.testing.assert_allclose(m["y"][:, 0], [10.0, 20.0])
    assert m["averaged"] == 1
    assert [sorted(s) for s in m["scans"]] == [["00002"], ["00001", "00003"]]
    # scans 1 and 3 at 20 K are averaged: offsets 0 and 2 -> 1
    np.testing.assert_allclose(m["z"][1], 10 * (np.linspace(0, 1, 5) + 2))


def test_read_series_map_pads_short_scans_and_skips_others(make_master):
    paths = [
        _series_scan(make_master, 1, 10.0, points=5),
        _series_scan(make_master, 2, 20.0, points=3),
        make_master("s_00003_master.hdf", primary={"mu": [0.0, 1.0]}),
    ]
    m = sa.read_series_map(paths, "det", "mu", parameter="temp")
    assert m["z"].shape == (2, 5)
    assert np.isnan(m["z"][1, 3:]).all()
    assert np.isfinite(m["x"]).all() and np.isfinite(m["y"]).all()
    assert [name for name, _ in m["skipped"]] == ["s_00003_master.hdf"]


def test_read_series_map_parameter_from_primary_on_reduced_stream(make_master):
    # A reduced stream (dichro_monitor) has none of primary's channels; a
    # parameter logged in primary at two rows per reduced point is averaged.
    paths = []
    for n, temp in ((1, 10.0), (2, 30.0)):
        paths.append(
            make_master(
                f"d_{n:05d}_master.hdf",
                primary={"T": np.repeat([temp - 1, temp + 1], 3)},
                streams={
                    "dichro_monitor": {
                        "dichro_positioner1": [0.0, 0.5, 1.0],
                        "dichro_xmcd": [n, n, n],
                    }
                },
            )
        )
    m = sa.read_series_map(
        paths,
        "dichro_xmcd",
        "dichro_positioner1",
        stream="dichro_monitor",
        parameter="T",
    )
    np.testing.assert_allclose(m["y"], [[9.0, 10.0, 11.0], [29.0, 30.0, 31.0]])


def test_read_series_map_nothing_usable(make_master):
    m = sa.read_series_map(
        [make_master(primary={"mu": [0.0, 1.0]})], "det", "mu"
    )
    assert m["z"] is None and len(m["skipped"]) == 1


def test_read_series_map_merges_readback_jitter(make_master):
    # A readback never repeats exactly: three scans at one setting read
    # 0.89962, 0.89960, 0.89959 and the fourth sits at 1.1.
    temps = (0.89962, 0.89960, 0.89959, 1.1)
    paths = [_series_scan(make_master, n, t) for n, t in enumerate(temps, 1)]
    m = sa.read_series_map(paths, "det", "mu", parameter="temp")
    assert m["z"].shape[0] == 2 and m["averaged"] == 2


def test_series_grid_same_x_is_not_interpolated(make_master):
    paths = [_series_scan(make_master, n, 10.0 * n) for n in (1, 2, 3)]
    g = sa.series_grid(sa.read_series_map(paths, "det", "mu", parameter="temp"))
    np.testing.assert_allclose(g["x"], np.linspace(0, 1, 5))
    np.testing.assert_allclose(g["y"], [10.0, 20.0, 30.0])
    assert g["z"].shape == (3, 5) and np.isfinite(g["z"]).all()


def test_series_grid_shifted_scans_share_one_axis(make_master):
    # relative scans centred in different places: 0..1 and 0.5..1.5
    paths = []
    for n, start in ((1, 0.0), (2, 0.5)):
        x = np.linspace(start, start + 1.0, 5)
        paths.append(
            make_master(
                f"r_{n:05d}_master.hdf",
                primary={"mu": x, "det": x},
                baseline={"temp": (n, n)},
            )
        )
    g = sa.series_grid(sa.read_series_map(paths, "det", "mu", parameter="temp"))
    assert g["x"][0] == 0.0 and g["x"][-1] == 1.5
    np.testing.assert_allclose(np.diff(g["x"]), 0.25)
    # each row is blank outside what its own scan covered
    assert np.isnan(g["z"][0, g["x"] > 1.0]).all()
    assert np.isnan(g["z"][1, g["x"] < 0.5]).all()
    np.testing.assert_allclose(g["z"][1, g["x"] >= 0.5], g["x"][g["x"] >= 0.5])


def test_series_grid_nothing_usable():
    assert sa.series_grid({"z": None}) is None


def test_format_scan_selection_round_trips():
    cases = {
        (634, 635, 636, 647): "634, 636, 1, 647, 647, 1",
        (104, 109, 114): "104, 114, 5",
        (9, 5): "5, 5, 1, 9, 9, 1",  # two points make no step
        (3, 3, 1, 2): "1, 3, 1",
        (): "",
    }
    for numbers, text in cases.items():
        assert sa.format_scan_selection(numbers) == text
        assert sa.parse_scan_selection(text) == sorted(set(numbers))


def test_stream_statistics_reads_1d_numbers_only(make_master):
    from polartools.master_file import stream_statistics

    path = make_master(
        primary={
            "mu": [0.0, 1.0, 2.0],
            "frames": np.zeros((3, 4, 4)),  # an area detector: never read
            "T": [10.0, np.nan, 12.0],
        }
    )
    stats = stream_statistics(path)
    assert set(stats) == {"mu", "T"}
    assert stats["mu"] == (1.0, 2.0)
    assert stats["T"] == (11.0, 2.0)


def test_series_parameters_ranks_what_was_stepped(make_master):
    paths = []
    for n in range(1, 5):
        x = np.linspace(0.0, 1.0, 5)
        paths.append(
            make_master(
                f"p_{n:05d}_master.hdf",
                primary={
                    "mu": x,  # the scanned motor: moves inside every scan
                    "field": np.full(5, 0.5 * n),  # stepped, in the stream
                    "det": x * n,
                },
                baseline={
                    "temp": (10.0 * n, 10.0 * n + 0.01),  # stepped
                    "slit": (1.0, 1.0),  # never moved
                    "drift": (n * 1e-6, n * 1e-6 + 1.0),  # moves within
                },
            )
        )
    found = sa.series_parameters(paths)
    assert {name for name, _ in found} == {"field", "temp"}
    assert dict(found) == {"field": "primary", "temp": "baseline"}
    assert sa.series_parameters(paths[:1]) == []


def test_series_parameters_ignores_jitter_near_zero(make_master):
    # huber_hp_sample_tilt over Kb_comm/NdFeB 210-212: one setting read three
    # times, with no spread inside any scan.
    paths = [
        make_master(
            f"j_{n:05d}_master.hdf",
            primary={"mu": np.linspace(0, 1, 5), "det": np.ones(5)},
            baseline={"tilt": (tilt, tilt)},
        )
        for n, tilt in ((1, -0.000301), (2, -0.000303), (3, -0.000303))
    ]
    assert sa.series_parameters(paths) == []
