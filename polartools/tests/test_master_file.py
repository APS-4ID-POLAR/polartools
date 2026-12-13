# Copyright (c) 2020, UChicago Argonne, LLC.
# See LICENSE file for details.

from pathlib import Path

import h5py
import pytest
import numpy as np
import yaml

from polartools import master_file
from polartools.master_file import METADATA_PATH
from polartools.master_file import read_metadata


def test_read_metadata_parses_yaml_and_numpy(tmp_path):
    path = tmp_path / "scan.hdf"
    hints = {
        "detectors": ["det1"],
        "dimensions": [(["motor1"], "primary")],
        "monitor": "mon",
    }
    blob = {
        "array": np.arange(3.0),
        "scalar": np.float64(2.5),
        "int": np.int32(-4),
    }
    with h5py.File(path, "w") as f:
        meta = f.create_group(METADATA_PATH)
        meta["plan_name"] = b"scan"
        meta["num_points"] = np.int64(11)
        for name, value in (("hints", hints), ("blob", blob)):
            meta[name] = yaml.dump(value).encode()
            meta[name].attrs["text_format"] = "yaml"
        meta["broken"] = b"a: [unclosed"
        meta["broken"].attrs["text_format"] = "yaml"

    metadata = read_metadata(path)

    assert list(metadata) == sorted(metadata)
    assert metadata["plan_name"] == "scan"
    assert metadata["num_points"] == 11
    assert metadata["hints"] == {
        "detectors": ["det1"],
        "dimensions": [[["motor1"], "primary"]],
        "monitor": "mon",
    }
    np.testing.assert_array_equal(metadata["blob"]["array"], [0.0, 1.0, 2.0])
    assert metadata["blob"]["scalar"] == 2.5
    assert metadata["blob"]["int"] == -4
    assert metadata["broken"] == "a: [unclosed"


def test_read_metadata_without_group_is_empty(tmp_path):
    path = tmp_path / "plain.h5"
    with h5py.File(path, "w") as f:
        f["data"] = np.zeros(3)
    assert read_metadata(path) == {}


def test_reads_the_master_fixture():
    # The scan viewer's file layer, now importable without Qt (#135).
    path = Path(__file__).parent / "data_for_test" / "scan_000025_master.hdf"
    info = master_file.read_scan_info(path)
    assert info["is_scan"] and info["plan"] == "count"
    assert info["points"] == "2"
    assert master_file.scan_number(path) == "000025"
    assert master_file.list_hdf_files(path.parent) == [path]
    assert "primary" in master_file.scan_streams(path)
    fields = master_file.stream_fields(path, "primary")
    assert "preamp1_count" in fields
    assert master_file.scan_y_fields(path, fields) == ["preamp1_count"]
    columns = master_file.read_stream(path, ["preamp1_count", "Time"])
    assert set(columns) == {"preamp1_count", "Time"}
    assert all(column.size == 2 for column in columns.values())


@pytest.mark.parametrize("image_first", [True, False])
def test_image_and_spectrum_resolve_separately(tmp_path, image_first):
    # The two resolvers came from different GUI modules, each with its own
    # cache; sharing one would hand the image to the spectrum viewer.
    master = tmp_path / "scan_000005_master.hdf"
    with h5py.File(master, "w") as f:
        f.create_group(METADATA_PATH)
    image = tmp_path / "pva_scan_000005.h5"
    spectrum = tmp_path / "vortex" / "scan_000005.h5"
    spectrum.parent.mkdir()
    for path, shape in ((image, (2, 4, 4)), (spectrum, (2, 1, 16))):
        with h5py.File(path, "w") as f:
            f[master_file.IMAGE_DATA_PATH] = np.zeros(shape)

    calls = [master_file.resolve_image_file, master_file.resolve_spectrum_file]
    if not image_first:
        calls.reverse()
    for call in calls:
        call(master)
    assert master_file.resolve_image_file(master) == image
    assert master_file.resolve_spectrum_file(master) == spectrum


# -- synthetic master files ----------------------------------------------------

PRIMARY = master_file.PRIMARY_PATH


def _edit(path):
    return h5py.File(path, "a")


def test_list_hdf_files_filters_and_sorts(tmp_path):
    for name in ("b.H5", "a.hdf", "c.hdf5", "notes.txt"):
        (tmp_path / name).touch()
    (tmp_path / "dir.hdf").mkdir()
    names = [p.name for p in master_file.list_hdf_files(tmp_path)]
    assert names == ["a.hdf", "b.H5", "c.hdf5"]


def test_scan_streams_puts_primary_first_and_skips_baseline(make_master):
    path = make_master(
        "streams_a.hdf",
        primary={"x": [1, 2]},
        baseline={"b": (1.0, 2.0)},
        streams={"dichro_monitor": {"y": [1]}, "aaa": {"z": [1]}},
    )
    with _edit(path) as f:
        f.create_group(f"{master_file.STREAMS_PATH}/empty")
        f[f"{master_file.STREAMS_PATH}/loose"] = 1.0
    assert master_file.scan_streams(path) == [
        "primary",
        "aaa",
        "dichro_monitor",
    ]


def test_scan_streams_without_streams_or_hdf(tmp_path):
    plain = tmp_path / "plain.h5"
    with h5py.File(plain, "w") as f:
        f["data"] = 1
    junk = tmp_path / "junk.hdf"
    junk.write_text("not hdf5")
    assert master_file.scan_streams(plain) == []
    assert master_file.scan_streams(junk) == []


def test_stream_fields_sorted_with_synthesized_epoch(make_master, tmp_path):
    path = make_master("fields_a.hdf", primary={"zz": [1], "aa": [2]})
    assert master_file.stream_fields(path, "primary") == ["aa", "zz", "EPOCH"]
    assert master_file.stream_fields(path, "nope") == []
    junk = tmp_path / "junk.hdf"
    junk.write_text("not hdf5")
    assert master_file.stream_fields(junk, "primary") == []


def test_stream_fields_without_epoch_has_no_epoch_field(tmp_path):
    path = tmp_path / "noepoch.hdf"
    with h5py.File(path, "w") as f:
        f[f"{PRIMARY}/a/value"] = np.arange(2.0)
    assert master_file.stream_fields(path, "primary") == ["a"]
    with h5py.File(path, "r") as f:
        assert master_file._epoch_source(f[PRIMARY]) is None


def test_epoch_source_is_first_field_with_epoch(tmp_path):
    path = tmp_path / "epoch.hdf"
    with h5py.File(path, "w") as f:
        f[f"{PRIMARY}/a/value"] = np.arange(2.0)  # no EPOCH of its own
        f[f"{PRIMARY}/b/value"] = np.arange(2.0)
        f[f"{PRIMARY}/b/EPOCH"] = np.arange(2.0)
        f[f"{PRIMARY}/c/value"] = np.arange(2.0)
        f[f"{PRIMARY}/c/EPOCH"] = np.arange(2.0)
        assert master_file._epoch_source(f[PRIMARY]) == "b"


@pytest.mark.parametrize(
    "fields, expected",
    [
        (["a", "energy", "scaler_time", "EPOCH"], "energy"),
        (["a", "Time1"], "a"),
        (["scaler_time", "EPOCH"], "EPOCH"),
        ([], None),
    ],
)
def test_default_x_field(fields, expected):
    assert master_file.default_x_field(fields) == expected


@pytest.mark.parametrize(
    "name, expected",
    [
        ("", None),
        ("time", "EPOCH"),
        ("m", "m"),
        ("n", "n_user_setpoint"),
        ("o", "o_setpoint"),
        ("absent", None),
    ],
)
def test_resolve_hint_field(name, expected):
    fields = ["EPOCH", "m", "n_user_setpoint", "o_setpoint", "o_user_x"]
    assert master_file._resolve_hint_field(name, fields) == expected


def test_resolve_hint_field_prefers_readback_over_setpoint():
    fields = ["m_setpoint", "m_user_setpoint", "m"]
    assert master_file._resolve_hint_field("m", fields) == "m"
    assert master_file._resolve_hint_field("m", fields[:2]) == "m_user_setpoint"


def test_time_hint_needs_epoch_field():
    assert master_file._resolve_hint_field("time", ["a"]) is None


def test_stream_default_fields_only_keeps_present_ones():
    fields = ["dichro_xas", "dichro_positioner1", "other"]
    sdf = master_file.stream_default_fields
    assert sdf("dichro_monitor", "y", fields) == ["dichro_xas"]
    assert sdf("dichro_monitor", "x", fields) == ["dichro_positioner1"]
    assert sdf("dichro_monitor", "norm", fields) == []
    assert sdf("primary", "y", fields) == []


def test_scan_x_field_from_dimension_hint(make_master):
    hints = {"dimensions": [(["energy"], "primary")], "detectors": ["det"]}
    path = make_master(
        "xdim_a.hdf",
        primary={"energy": [1, 2], "det": [1, 2]},
        metadata={"motors": ["other"], "hints": hints},
    )
    fields = master_file.stream_fields(path, "primary")
    assert master_file.scan_x_field(path, fields) == "energy"


def test_scan_x_field_falls_back_to_motors_and_setpoint(make_master):
    path = make_master(
        "xmot_a.hdf",
        primary={"gone_user_setpoint": [1, 2], "ghost": [1, 1]},
        metadata={"motors": ["missing", "gone"], "hints": {"monitor": "m"}},
    )
    fields = master_file.stream_fields(path, "primary")
    assert master_file.scan_x_field(path, fields) == "gone_user_setpoint"


def test_scan_x_field_time_hint_is_epoch(make_master):
    hints = {"dimensions": [(["time"], "primary")]}
    path = make_master(
        "xtime_a.hdf", primary={"det": [1, 2]}, metadata={"hints": hints}
    )
    fields = master_file.stream_fields(path, "primary")
    assert master_file.scan_x_field(path, fields) == "EPOCH"


def test_scan_x_field_none_when_nothing_recorded(make_master):
    path = make_master(
        "xnone_a.hdf", primary={"det": [1]}, metadata={"motors": ["m"]}
    )
    assert master_file.scan_x_field(path, ["det"]) is None


def test_dichro_stream_uses_its_own_defaults(make_master):
    path = make_master(
        "dstream_a.hdf",
        primary={"energy": [1, 2]},
        streams={
            "dichro_monitor": {
                "dichro_positioner1": [1, 2],
                "dichro_xas": [1, 2],
                "dichro_xmcd": [0, 0],
            }
        },
    )
    fields = master_file.stream_fields(path, "dichro_monitor")
    stream = "dichro_monitor"
    assert master_file.scan_x_field(path, fields, stream) == (
        "dichro_positioner1"
    )
    assert master_file.scan_y_fields(path, fields, stream) == [
        "dichro_xas",
        "dichro_xmcd",
    ]
    assert master_file.default_monitor_field(fields, stream) == ""
    assert master_file.scan_x_field(path, ["energy"], stream) is None


def test_scan_y_fields_from_detector_hints(make_master):
    hints = {"detectors": ["det", "ghost", "det", "other"]}
    path = make_master(
        "y_a.hdf",
        primary={"det": [1], "other_setpoint": [1]},
        metadata={"hints": hints},
    )
    fields = master_file.stream_fields(path, "primary")
    assert master_file.scan_y_fields(path, fields) == ["det", "other_setpoint"]


def test_scan_y_fields_empty_without_hints(make_master):
    path = make_master("ynone_a.hdf", primary={"det": [1]})
    assert master_file.scan_y_fields(path, ["det"]) == []


def test_default_monitor_field_is_blank_for_primary():
    assert master_file.default_monitor_field(["bI0"]) == ""


@pytest.mark.parametrize(
    "name, number, prefix",
    [
        ("tise2_2_00008_master.hdf", "00008", "tise2_2"),
        ("pva_tise2_2_00008.h5", "00008", "pva_tise2_2"),
        ("eiger/scan_000310.h5", "000310", "scan"),
        ("00008_master.hdf", "00008", "00008"),
        ("notes.hdf", "notes", "notes"),
    ],
)
def test_scan_number_and_file_prefix(name, number, prefix):
    assert master_file.scan_number(Path(name)) == number
    assert master_file.file_prefix(Path(name)) == prefix


def test_scan_tags_bare_numbers_when_unique():
    paths = [Path("a_00001_master.hdf"), Path("a_00002_master.hdf")]
    assert master_file.scan_tags(paths) == {
        "a_00001_master.hdf": "00001",
        "a_00002_master.hdf": "00002",
    }


def test_scan_tags_gain_prefix_when_numbers_collide():
    paths = [Path("a_00001_master.hdf"), Path("b_00001_master.hdf")]
    assert master_file.scan_tags(paths) == {
        "a_00001_master.hdf": "a 00001",
        "b_00001_master.hdf": "b 00001",
    }


def test_yaml_items_and_scalar():
    text = "- a\n- 'b'\n- \"c d\"\nmonitor: 'bI0'\nother: 3\n"
    assert master_file._yaml_items(text) == ["a", "b", "c d"]
    assert master_file._yaml_scalar(text, "monitor") == "bI0"
    assert master_file._yaml_scalar(text, "other") == "3"
    assert master_file._yaml_scalar(text, "absent") == ""


def test_yaml_block_items_stops_at_next_key():
    text = "detectors:\n- a\n- b\nmonitor: m\nother:\n- c\n"
    assert master_file._yaml_block_items(text, "detectors") == ["a", "b"]
    assert master_file._yaml_block_items(text, "other") == ["c"]
    assert master_file._yaml_block_items(text, "monitor") == []
    assert master_file._yaml_block_items(text, "absent") == []


def test_hint_dimensions_drops_stream_names():
    text = yaml.dump(
        {
            "dimensions": [
                (["bmag_sx", "bmag_sy"], "primary"),
                (["energy"], "primary"),
            ],
            "monitor": "m",
        }
    )
    assert "!!python/tuple" in text
    assert master_file._hint_dimensions(text) == [
        "bmag_sx",
        "bmag_sy",
        "energy",
    ]


def test_hint_dimensions_empty_without_key():
    assert master_file._hint_dimensions("monitor: m\n") == []
    assert master_file._hint_dimensions("") == []


def test_scan_hkl_mean_and_spread(make_master):
    path = make_master(
        "hkl_a.hdf",
        primary={
            "huber_euler_h": [1.0, 1.2],
            "huber_euler_k": [0.5, 0.5],
            "huber_euler_l": [2.0, 4.0],
        },
    )
    (h, k, l_) = master_file.scan_hkl(path)
    assert h == pytest.approx((1.1, 0.1))
    assert k == pytest.approx((0.5, 0.0))
    assert l_ == pytest.approx((3.0, 1.0))


def test_scan_hkl_ignores_nan_points(make_master):
    path = make_master(
        "hkl_b.hdf",
        primary={
            "huber_euler_h": [1.0, np.nan, 3.0],
            "huber_euler_k": [0.0, 0.0, 0.0],
            "huber_euler_l": [1.0, 1.0, 1.0],
        },
    )
    assert master_file.scan_hkl(path)[0][0] == pytest.approx(2.0)


def test_scan_hkl_none_when_not_recorded_or_all_nan(make_master):
    partial = make_master("hkl_c.hdf", primary={"huber_euler_h": [1.0]})
    dead = make_master(
        "hkl_d.hdf",
        primary={
            "huber_euler_h": [1.0, 2.0],
            "huber_euler_k": [np.nan, np.nan],
            "huber_euler_l": [1.0, 2.0],
        },
    )
    assert master_file.scan_hkl(partial) is None
    assert master_file.scan_hkl(dead) is None


def test_format_scan_hkl_shows_spread_only_when_it_matters():
    values = ((1.0135, 0.0), (-0.4926, 0.0386), (7.484, 0.00004))
    assert master_file.format_scan_hkl(values) == (
        "H 1.0135   K -0.4926 ± 0.0386   L 7.4840"
    )
    assert master_file.format_scan_hkl(((1.0, 0.04),), decimals=1) == "H 1.0"


def test_dwell_is_the_most_common_reading_not_the_first():
    seconds = np.array([0.0, 0.2, 0.2, 0.2, np.nan])
    assert master_file._dwell(seconds) == 0.2


def test_dwell_none_when_nothing_finite():
    assert master_file._dwell(np.array([])) is None
    assert master_file._dwell(np.array([np.nan])) is None


def test_read_scan_info_metadata(make_master):
    hints = {
        "dimensions": [(["energy"], "primary")],
        "detectors": ["det"],
        "monitor": "bI0",
        "gridding": "rectilinear",
        "polarization": "lockin",
    }
    path = make_master(
        "info_a.hdf",
        primary={"energy": [7.0, 7.1, 7.2], "pos": [0, 1, 2]},
        metadata={
            "plan_name": "grid_scan",
            "num_points": 6,
            "motors": ["energy", "pos", "unrecorded"],
            "shape": [2, 3],
            "detectors": ["eiger", "vortex"],
            "hints": hints,
            "plan_args": "args",
            "run_start_uid": "abc-123",
        },
    )
    info = master_file.read_scan_info(path)
    assert info["file"] == "info_a.hdf" and info["is_scan"]
    assert info["plan"] == "grid_scan" and info["points"] == "6"
    assert info["motors"] == ["energy", "pos", "unrecorded"]
    assert info["shape"] == [2, 3]
    assert info["detectors"] == ["eiger", "vortex"]
    assert info["hints"] == {
        "dimensions": ["energy"],
        "detectors": ["det"],
        "monitor": "bI0",
        "gridding": "rectilinear",
        "polarization": "lockin",
    }
    assert info["plan_args"] == "args" and info["uid"] == "abc-123"
    assert info["ranges"] == [("energy", 7.0, 7.2, 3), ("pos", 0.0, 2.0, 3)]


def test_read_scan_info_count_time_from_lowest_scaler_clock(make_master):
    path = make_master(
        "info_b.hdf",
        primary={
            "scaler2_time": [9.0, 9.0, 9.0],
            "scaler1_time": [0.0, 0.2, 0.2],
            "Time1": [5e6, 5e6, 5e6],
        },
    )
    assert master_file.read_scan_info(path)["count_time"] == 0.2


def test_read_scan_info_started_from_time_attrs(make_master):
    path = make_master("info_c.hdf", primary={"energy": [1.0, 2.0]})
    with _edit(path) as f:
        stamp = f[f"{PRIMARY}/energy"].create_group("time")
        stamp.attrs["start_time_iso"] = "2026-03-01T12:34:56.789012"
    assert master_file.read_scan_info(path)["started"] == "2026-03-01T12:34:56"


def test_read_scan_info_defaults_for_non_scan_files(tmp_path):
    plain = tmp_path / "plain_info.h5"
    with h5py.File(plain, "w") as f:
        f["data"] = 1
    junk = tmp_path / "junk_info.hdf"
    junk.write_text("not hdf5")
    for path in (plain, junk):
        info = master_file.read_scan_info(path)
        assert info["is_scan"] is False
        assert info["motors"] == [] and info["ranges"] == []
        assert info["count_time"] is None and info["started"] == ""


def test_read_scan_info_missing_file_still_answers(tmp_path):
    info = master_file.read_scan_info(tmp_path / "absent.hdf")
    assert info["is_scan"] is False and info["file"] == "absent.hdf"


def _mesh(make_master, name, **extra):
    hints = {"dimensions": [(["sy"], "primary"), (["sx"], "primary")]}
    hints.update(extra.pop("hints", {}))
    return make_master(
        name,
        metadata={
            "plan_name": "grid_scan",
            "motors": ["sy", "sx"],
            "shape": [2, 3],
            "hints": hints,
        },
        **extra,
    )


def test_inner_axis_fields_pairs_readback_with_setpoint(make_master):
    path = _mesh(
        make_master,
        "inner_a.hdf",
        primary={"sx": [0, 1, 2] * 2, "sx_user_setpoint": [0, 1, 2] * 2},
    )
    assert master_file.inner_axis_fields(path, "primary") == [
        ("sx", "sx", "sx_user_setpoint")
    ]


def test_inner_axis_fields_needs_a_setpoint(make_master):
    path = _mesh(make_master, "inner_b.hdf", primary={"sx": [0, 1, 2] * 2})
    assert master_file.inner_axis_fields(path, "primary") == []


def test_inner_axis_fields_needs_a_shape_that_accounts_for_axes(make_master):
    flat = make_master(
        "inner_c.hdf",
        primary={"sx": [0, 1], "sx_setpoint": [0, 1]},
        metadata={"motors": ["sx", "scaler_time"], "shape": [2]},
    )
    mismatch = make_master(
        "inner_d.hdf",
        primary={"sx": [0, 1], "sx_setpoint": [0, 1]},
        metadata={"motors": ["a", "sx", "t"], "shape": [2, 3]},
    )
    assert master_file.inner_axis_fields(flat, "primary") == []
    assert master_file.inner_axis_fields(mismatch, "primary") == []


def test_confirms_period_true_when_each_step_repeats():
    column = np.array([0.0, 1.0, 0.0, 1.0, 0.0, 1.0])
    assert master_file.confirms_period([column], 2)


def test_confirms_period_false_when_a_step_varies():
    column = np.array([0.0, 1.0, 0.0, 2.0])
    assert not master_file.confirms_period([column], 2)


def test_confirms_period_false_for_unwritten_column():
    assert not master_file.confirms_period([np.full(4, np.nan)], 2)


def test_confirms_period_ignores_nan_and_checks_every_column():
    good = np.array([0.0, 1.0, np.nan, 1.0])
    bad = np.array([0.0, 1.0, 5.0, 1.0])
    assert master_file.confirms_period([good], 2)
    assert not master_file.confirms_period([good, bad], 2)


def test_is_mesh_scan_reads_gridding_hint(make_master):
    mesh = make_master(
        "mesh_a.hdf", metadata={"hints": {"gridding": "rectilinear"}}
    )
    listed = make_master(
        "mesh_b.hdf", metadata={"hints": {"polarization": "fixed"}}
    )
    assert master_file.is_mesh_scan(mesh)
    assert not master_file.is_mesh_scan(listed)


def test_has_dichro_stream_needs_both_xas_and_xmcd(make_master):
    both = make_master(
        "dich_a.hdf",
        streams={"dichro_monitor": {"dichro_xas": [1], "dichro_xmcd": [1]}},
    )
    only_xas = make_master(
        "dich_b.hdf", streams={"dichro_monitor": {"dichro_xas": [1]}}
    )
    assert master_file.has_dichro_stream(both)
    assert not master_file.has_dichro_stream(only_xas)
    assert not master_file.has_dichro_stream(
        make_master("dich_c.hdf", primary={"a": [1]})
    )


def test_scan_kind_is_stream_fields_and_seed(make_master):
    hints = {"dimensions": [(["energy"], "primary")], "detectors": ["det"]}
    path = make_master(
        "kind_a.hdf",
        primary={"det": [1, 2], "energy": [1, 2]},
        metadata={"hints": hints},
    )
    fields = master_file.stream_fields(path, "primary")
    assert master_file.scan_kind(path, fields, "primary") == (
        "primary",
        tuple(fields),
        "energy",
        ("det",),
        "",
    )


def test_scan_kind_falls_back_to_default_x(make_master):
    path = make_master("kind_b.hdf", primary={"a": [1], "scaler_time": [1]})
    kind = master_file.scan_kind(path, ["a", "scaler_time"], "primary")
    assert kind[2] == "a" and kind[3] == ()


def test_reduce_mode_only_lockin_hint_switches(make_master):
    lockin = make_master(
        "mode_a.hdf", metadata={"hints": {"polarization": "lockin"}}
    )
    fixed = make_master(
        "mode_b.hdf", metadata={"hints": {"polarization": "fixed"}}
    )
    bare = make_master("mode_c.hdf")
    assert master_file.reduce_mode(lockin) == master_file.MODE_LOCKIN_POL
    assert master_file.reduce_mode(fixed) == master_file.MODE_DICHRO
    assert master_file.reduce_mode(bare) == master_file.MODE_DICHRO


DICHRO_COLUMNS = {
    "energy": [1, 1],
    "pr2_pzt_localdc": [1, -1],
    "bmag_kepco_current": [1, 1],
    "det": [1, 1],
}


def test_reduce_channels_dichro_needs_all_three_columns(make_master):
    ok = make_master("red_a.hdf", primary=DICHRO_COLUMNS)
    short = {k: v for k, v in DICHRO_COLUMNS.items() if k != "energy"}
    bad = make_master("red_b.hdf", primary=short)
    assert master_file.reduce_channels(ok) == [
        "bmag_kepco_current",
        "det",
        "energy",
        "pr2_pzt_localdc",
    ]
    assert master_file.reduce_channels(bad) == []


def test_reduce_channels_lockin_needs_energy_and_lockin_fields(make_master):
    hints = {"polarization": "lockin"}
    columns = {k: [1, 2] for k in ("energy", "LockDC", "LockAC", "LockACoff")}
    ok = make_master(
        "red_c.hdf",
        primary={**columns, "bI0": [1, 1]},
        metadata={"hints": hints},
    )
    del columns["LockACoff"]
    bad = make_master("red_d.hdf", primary=columns, metadata={"hints": hints})
    assert master_file.reduce_channels(ok) == [
        "LockAC",
        "LockACoff",
        "LockDC",
        "bI0",
        "energy",
    ]
    assert master_file.reduce_channels(bad) == []


def test_reduce_channels_accepts_pol_stepped_mesh(make_master):
    path = _mesh(
        make_master,
        "red_e.hdf",
        primary={"pr2_pzt_localdc": [1, -1], "det": [1, 1]},
        hints={"gridding": "rectilinear"},
    )
    assert master_file.reduce_channels(path) == ["det", "pr2_pzt_localdc"]


def test_split_axes_empty_for_mesh(make_master):
    path = _mesh(
        make_master,
        "split_a.hdf",
        primary={"sx": [0, 1, 2] * 2, "sx_setpoint": [0, 1, 2] * 2},
        hints={"gridding": "rectilinear"},
    )
    assert master_file.split_axes(path, "primary") == ([], [], [])


def test_split_axes_of_dichro_stream_uses_last_motor_name(make_master):
    path = make_master(
        "split_b.hdf",
        metadata={"motors": ["energy", "bmag_kepco_current"]},
        streams={"dichro_monitor": {"dichro_positioner2": [1, 2]}},
    )
    assert master_file.split_axes(path, "dichro_monitor") == (
        ["bmag_kepco_current"],
        ["dichro_positioner2"],
        [],
    )


def test_split_axes_of_dichro_stream_without_motors(make_master):
    path = make_master("split_c.hdf")
    assert master_file.split_axes(path, "dichro_monitor") == (
        ["dichro_positioner2"],
        ["dichro_positioner2"],
        [],
    )


def test_split_axes_of_fixed_polarization_primary(make_master):
    path = _mesh(
        make_master,
        "split_d.hdf",
        primary={"sx": [0, 1, 2] * 2, "sx_user_setpoint": [0, 1, 2] * 2},
    )
    assert master_file.split_axes(path, "primary") == (
        ["sx"],
        ["sx"],
        ["sx_user_setpoint"],
    )


def test_split_axes_empty_for_plain_scan(make_master):
    path = make_master("split_e.hdf", primary={"energy": [1, 2]})
    assert master_file.split_axes(path, "primary") == ([], [], [])


def test_read_stream_returns_requested_fields_as_float(make_master):
    path = make_master("rs_a.hdf", primary={"a": [1, 2, 3], "b": [4, 5, 6]})
    data = master_file.read_stream(path, ["b", "missing", "a"])
    assert set(data) == {"a", "b"}
    assert data["a"].dtype == float
    np.testing.assert_array_equal(data["b"], [4, 5, 6])


def test_read_stream_epoch_comes_from_first_field(make_master):
    path = make_master("rs_b.hdf", primary={"a": [1, 2], "b": [1, 2]})
    with _edit(path) as f:
        f[f"{PRIMARY}/b/EPOCH"][...] = [5.0, 6.0]
    epoch = master_file.read_stream(path, ["EPOCH"])["EPOCH"]
    np.testing.assert_array_equal(epoch, 1.7e9 + np.arange(2))


def test_read_stream_missing_stream_and_missing_epoch(tmp_path, make_master):
    path = make_master("rs_c.hdf", primary={"a": [1]})
    assert master_file.read_stream(path, ["a"], "nope") == {}
    bare = tmp_path / "rs_d.hdf"
    with h5py.File(bare, "w") as f:
        f[f"{PRIMARY}/a/value"] = np.arange(2.0)
    assert set(master_file.read_stream(bare, ["a", "EPOCH"])) == {"a"}


@pytest.mark.parametrize(
    "shape, points, expected",
    [
        ([3, 4], 12, 4),
        ([3, 4], 4, 1),  # a single row: nothing to split
        ([5], 5, 1),
        ([2, 3, 2], 12, 6),
        ([], 3, 1),
    ],
)
def test_mesh_step_count(make_master, shape, points, expected):
    name = f"steps_{len(shape)}_{points}_{shape[-1] if shape else 0}.hdf"
    path = make_master(name, metadata={"shape": shape} if shape else {})
    assert master_file.mesh_step_count(path, points) == expected


def test_scalarize_scalars_text_and_arrays():
    assert master_file._scalarize(np.array(2)) == 2.0
    assert master_file._scalarize(np.array([b"y-"])) == "y-"
    assert master_file._scalarize(np.array("abc")) == "abc"
    assert master_file._scalarize(np.array([1.0, 2.0, 3.0])) == (
        "array(3,): [1. 2. 3.]"
    )


def test_read_baseline_two_row_value_layout(make_master):
    path = make_master(
        "bl_a.hdf",
        baseline={"temp": (10.0, 12.0), "ub": ([1, 2], [3, 4])},
    )
    out = master_file.read_baseline(path)
    assert out["temp"] == (10.0, 12.0)
    assert out["ub"][0].startswith("array(2,)")


def test_read_baseline_start_end_layout_and_skips(make_master):
    path = make_master("bl_b.hdf", baseline={"two_row": (1.0, 2.0)})
    base = master_file.BASELINE_PATH
    with _edit(path) as f:
        f[f"{base}/se/value_start"] = 5.0
        f[f"{base}/se/value_end"] = 6.0
        f[f"{base}/direction/value_start"] = np.array(b"y-")
        f[f"{base}/direction/value_end"] = np.array(b"y+")
        f[f"{base}/single/value"] = np.array([1.0])
        f[f"{base}/scalar/value"] = 1.0
        f[f"{base}/loose"] = 1.0
    out = master_file.read_baseline(path)
    assert out == {
        "direction": ("y-", "y+"),
        "se": (5.0, 6.0),
        "two_row": (1.0, 2.0),
    }


def test_read_baseline_longer_value_uses_first_and_last(make_master):
    path = make_master("bl_c.hdf")
    with _edit(path) as f:
        f[f"{master_file.BASELINE_PATH}/t/value"] = np.array([1.0, 5.0, 9.0])
    assert master_file.read_baseline(path) == {"t": (1.0, 9.0)}


def test_read_baseline_without_group_is_empty(make_master):
    assert master_file.read_baseline(make_master("bl_d.hdf")) == {}


@pytest.mark.parametrize(
    "value, expected",
    [
        (np.array([5.0]), "5.0"),
        (np.arange(3), "array(3,): [0 1 2]"),
        (np.array([0.0, 1.0, 2.0]), "array(3,): [0. 1. 2.]"),
        (b"abc", "<3 bytes>"),
        (np.float64(2.5), "2.5"),
        ("text", "text"),
    ],
)
def test_metadata_text(value, expected):
    assert master_file._metadata_text(value) == expected


def test_baseline_numbers_and_values(make_master):
    path = make_master(
        "bn_a.hdf", baseline={"a": (1.0, 3.0), "b": (10.0, 10.0)}
    )
    with _edit(path) as f:
        f[f"{master_file.BASELINE_PATH}/dir/value_start"] = np.array(b"y-")
        f[f"{master_file.BASELINE_PATH}/dir/value_end"] = np.array(b"y+")
    assert master_file._baseline_numbers(path) == {
        "a": (1.0, 3.0),
        "b": (10.0, 10.0),
    }
    assert master_file.baseline_values(path, ("a", "dir", "absent", "b")) == {
        "a": 2.0,
        "b": 10.0,
    }


def test_baseline_numbers_of_unreadable_file_is_empty(tmp_path):
    junk = tmp_path / "bn_junk.hdf"
    junk.write_text("not hdf5")
    assert master_file._baseline_numbers(junk) == {}
    assert master_file._baseline_numbers(tmp_path / "bn_absent.hdf") == {}


# -- detector files --------------------------------------------------------------


@pytest.mark.parametrize(
    "value, expected",
    [
        (b"abc", "abc"),
        (np.array([b"x", b"y"]), "x"),
        (np.array(b"z"), "z"),
        ("plain", "plain"),
        (np.array([], dtype="S1"), ""),
    ],
)
def test_decode(value, expected):
    assert master_file._decode(value) == expected


@pytest.mark.parametrize(
    "text, key, expected",
    [
        ("eiger: a/b.h5\nvortex: 'c.h5'", None, "a/b.h5"),
        ("eiger: a/b.h5\nvortex: 'c.h5'", "vortex", "c.h5"),
        ("eiger: a/b.h5\nvortex: 'c.h5'", "absent", None),
        ("{}", None, None),
        ("eiger:", None, None),
        ("eiger:\nvortex: x.h5", None, "x.h5"),
        ("", "eiger", None),
    ],
)
def test_block_value(text, key, expected):
    assert master_file._block_value(text, key) == expected


def _recording_master(make_master, name, **metadata):
    return make_master(name, primary={"a": [1]}, metadata=metadata)


def test_recorded_paths_cover_both_writers(make_master):
    path = _recording_master(
        make_master,
        "rec_a_master.hdf",
        pva_streaming="file_name: pva_rec.h5",
        detectors_file_relative_path="eiger: eiger/rec.h5\nvortex: v/rec.h5",
    )
    assert master_file._recorded_image_paths(path) == [
        "pva_rec.h5",
        "eiger/rec.h5",
    ]
    assert master_file.recorded_detector_file(path) == "eiger/rec.h5"
    assert master_file.recorded_detector_file(path, "vortex") == "v/rec.h5"
    assert master_file.recorded_detector_file(path, "other") is None


def test_recorded_paths_empty_without_metadata(make_master, tmp_path):
    path = make_master("rec_b_master.hdf")
    junk = tmp_path / "rec_junk.hdf"
    junk.write_text("not hdf5")
    for master in (path, junk):
        assert master_file._recorded_image_paths(master) == []
        assert master_file.recorded_detector_file(master) is None


def test_image_path_prefers_recorded_file(make_master, tmp_path):
    path = _recording_master(
        make_master,
        "img_a_master.hdf",
        detectors_file_relative_path="eiger: eiger/odd.h5",
    )
    (tmp_path / "eiger").mkdir()
    recorded = tmp_path / "eiger" / "odd.h5"
    recorded.touch()
    (tmp_path / "pva_img_a.h5").touch()
    assert master_file.image_path_for_master(path) == recorded


def test_image_path_recorded_absolute_is_made_local(make_master, tmp_path):
    path = _recording_master(
        make_master,
        "img_b_master.hdf",
        pva_streaming="file_name: /elsewhere/pva_img_b.h5",
    )
    local = tmp_path / "pva_img_b.h5"
    local.touch()
    assert master_file.image_path_for_master(path) == local


@pytest.mark.parametrize("local_name", ["pva_img_c.h5", "pvaimg_c.hdf5"])
def test_image_path_falls_back_to_pva_convention(
    make_master, tmp_path, local_name
):
    path = make_master("img_c_master.hdf")
    local = tmp_path / local_name
    local.touch()
    assert master_file.image_path_for_master(path) == local


def test_image_path_none_when_nothing_found(make_master):
    assert (
        master_file.image_path_for_master(make_master("img_d_master.hdf"))
        is None
    )


def test_master_path_for_image_beside_and_one_level_up(tmp_path):
    master = tmp_path / "scan_00310_master.hdf"
    master.touch()
    beside = tmp_path / "pva_scan_00310.h5"
    nested = tmp_path / "eiger" / "scan_00310.h5"
    nested.parent.mkdir()
    bare_pva = tmp_path / "pvascan_00310.h5"
    for image in (beside, nested, bare_pva):
        assert master_file.master_path_for_image(image) == master
    assert master_file.master_path_for_image(tmp_path / "other_1.h5") is None


def test_is_image_file(tmp_path):
    stack = tmp_path / "stack.h5"
    group = tmp_path / "group.h5"
    junk = tmp_path / "junk.h5"
    with h5py.File(stack, "w") as f:
        f[master_file.IMAGE_DATA_PATH] = np.zeros((2, 3, 3))
    with h5py.File(group, "w") as f:
        f.create_group(master_file.IMAGE_DATA_PATH)
    junk.write_text("not hdf5")
    assert master_file.is_image_file(stack)
    assert not master_file.is_image_file(group)
    assert not master_file.is_image_file(junk)
    assert not master_file.is_image_file(tmp_path / "absent.h5")


def test_resolve_image_file_master_direct_image_and_neither(
    make_master, tmp_path
):
    master = make_master("res_a_master.hdf")
    sibling = tmp_path / "pva_res_a.h5"
    with h5py.File(sibling, "w") as f:
        f[master_file.IMAGE_DATA_PATH] = np.zeros((1, 2, 2))
    lone = tmp_path / "lone_image.h5"
    with h5py.File(lone, "w") as f:
        f[master_file.IMAGE_DATA_PATH] = np.zeros((1, 2, 2))
    empty = make_master("res_b_master.hdf")
    assert master_file.resolve_image_file(master) == sibling
    assert master_file.resolve_image_file(lone) == lone
    assert master_file.resolve_image_file(empty) is None


def test_spectrum_path_by_convention(make_master, tmp_path):
    path = make_master("spec_a_master.hdf")
    (tmp_path / "vortex").mkdir()
    cube = tmp_path / "vortex" / "spec_a.hdf5"
    cube.touch()
    assert master_file.spectrum_path_for_master(path) == cube


def test_spectrum_path_needs_vortex_directory(make_master, tmp_path):
    path = _recording_master(
        make_master,
        "spec_b_master.hdf",
        detectors_file_relative_path="vortex: vortex/spec_b.h5",
    )
    (tmp_path / "spec_b.h5").touch()
    assert master_file.spectrum_path_for_master(path) is None


def test_spectrum_path_falls_back_to_recorded_path(make_master, tmp_path):
    path = _recording_master(
        make_master,
        "spec_c_master.hdf",
        detectors_file_relative_path="vortex: vortex/odd.h5",
    )
    (tmp_path / "vortex").mkdir()
    odd = tmp_path / "vortex" / "odd.h5"
    odd.touch()
    assert master_file.spectrum_path_for_master(path) == odd


def test_spectrum_recorded_absolute_path_is_made_local(make_master, tmp_path):
    path = _recording_master(
        make_master,
        "spec_d_master.hdf",
        detectors_file_relative_path="vortex: /elsewhere/odd.h5",
    )
    (tmp_path / "vortex").mkdir()
    local = tmp_path / "odd.h5"
    local.touch()
    assert master_file.spectrum_path_for_master(path) == local


def test_spectrum_recorded_path_that_is_missing_gives_none(
    make_master, tmp_path
):
    path = _recording_master(
        make_master,
        "spec_e_master.hdf",
        detectors_file_relative_path="vortex: vortex/gone.h5\n",
    )
    (tmp_path / "vortex").mkdir()
    assert master_file.spectrum_path_for_master(path) is None


def test_spectrum_recorded_empty_value_gives_none(make_master, tmp_path):
    path = _recording_master(
        make_master, "spec_f_master.hdf", detectors_file_relative_path="{}"
    )
    (tmp_path / "vortex").mkdir()
    assert master_file.spectrum_path_for_master(path) is None


def test_is_spectrum_file_needs_a_3d_cube(tmp_path):
    cube = tmp_path / "cube.h5"
    image = tmp_path / "image2d.h5"
    with h5py.File(cube, "w") as f:
        f[master_file.SPECTRUM_DATA_PATH] = np.zeros((2, 1, 8))
    with h5py.File(image, "w") as f:
        f[master_file.SPECTRUM_DATA_PATH] = np.zeros((4, 4))
    assert master_file.is_spectrum_file(cube)
    assert not master_file.is_spectrum_file(image)
    assert not master_file.is_spectrum_file(tmp_path / "absent.h5")


def test_resolve_spectrum_file_direct_cube_and_non_cube(tmp_path):
    cube = tmp_path / "scan_00020.h5"
    flat = tmp_path / "scan_00021.h5"
    with h5py.File(cube, "w") as f:
        f[master_file.SPECTRUM_DATA_PATH] = np.zeros((2, 1, 8))
    with h5py.File(flat, "w") as f:
        f[master_file.SPECTRUM_DATA_PATH] = np.zeros((4, 4))
    assert master_file.resolve_spectrum_file(cube) == cube
    assert master_file.resolve_spectrum_file(flat) is None


def test_resolve_spectrum_file_never_opens_a_master_as_a_cube(tmp_path):
    master = tmp_path / "scan_00022_master.hdf"
    with h5py.File(master, "w") as f:
        f[master_file.SPECTRUM_DATA_PATH] = np.zeros((2, 1, 8))
    assert master_file.resolve_spectrum_file(master) is None


def test_resolve_spectrum_file_master_with_cube(make_master, tmp_path):
    master = make_master("scan_00023_master.hdf")
    (tmp_path / "vortex").mkdir()
    cube = tmp_path / "vortex" / "scan_00023.h5"
    cube.touch()
    assert master_file.resolve_spectrum_file(master) == cube


def test_master_path_for_spectrum(tmp_path):
    cube = tmp_path / "vortex" / "scan_00055.h5"
    assert master_file.master_path_for_spectrum(cube) is None
    (tmp_path / "scan_00055_master.hdf").touch()
    assert master_file.master_path_for_spectrum(cube) == (
        tmp_path / "scan_00055_master.hdf"
    )


def test_read_stream_skips_text_fields(make_master):
    # Real masters carry *_full_file_name and aps_status_* text columns;
    # asking for one used to raise "could not convert string to float".
    path = make_master(
        "rs_text.hdf", primary={"a": [1, 2], "name": [b"x.h5", b"y.h5"]}
    )
    assert set(master_file.read_stream(path, ["a", "name"])) == {"a"}


def test_read_scan_info_counts_recorded_points(make_master):
    import numpy as np

    from polartools.master_file import read_scan_info

    # fixed polarization: one primary row per point, stopped after 3 of 10
    short = make_master(
        "a_00001_master.hdf",
        primary={"mu": np.arange(3.0)},
        metadata={"num_points": 10},
    )
    assert read_scan_info(short)["recorded"] == 3
    # dichro: primary holds two rows per point; dichro_monitor one
    dichro = make_master(
        "a_00002_master.hdf",
        primary={"energy": np.arange(8.0)},
        streams={"dichro_monitor": {"dichro_xas": np.ones(4)}},
        metadata={"num_points": 4},
    )
    assert read_scan_info(dichro)["recorded"] == 4
    # stopped before its first point: no primary at all
    empty = make_master("a_00003_master.hdf", metadata={"num_points": 5})
    assert read_scan_info(empty)["recorded"] == 0
