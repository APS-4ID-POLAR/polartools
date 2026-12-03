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
