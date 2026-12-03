"""
Copyright (c) 2020, UChicago Argonne, LLC.

See LICENSE file for details.
"""

import os
import shutil
import subprocess
from pathlib import Path

import pytest

# Must be set before any Qt import so the offscreen backend is selected.
# This allows GUI tests to run in headless CI environments (GitHub Actions).
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


def _ensure_databroker_catalog_registered():
    """Register the packed databroker test catalog with intake.

    Runs at conftest import time (i.e. before any test module imports
    `from databroker import catalog`) so the global catalog singleton sees
    the entry on first read. Replaces the manual `databroker-unpack`
    prerequisite previously documented in the README and run as a separate
    CI step (closes #34).

    `databroker-unpack inplace` is idempotent — re-running just rewrites the
    user-side intake config file pointing at the same packed data.
    """
    if shutil.which("databroker-unpack") is None:
        return
    data_dir = (
        Path(__file__).parent / "data_for_test" / "databroker"
    ).resolve()
    if not (data_dir / "catalog.yml").exists():
        return  # nothing to register
    subprocess.run(
        ["databroker-unpack", "inplace", str(data_dir), "data_3"],
        check=True,
    )


_ensure_databroker_catalog_registered()


@pytest.fixture
def make_master(tmp_path):
    """Write a synthetic NeXus master file the way the bluesky writer does.

    ``make_master(name, primary={field: values}, metadata={key: value},
    baseline={field: (before, after)}, streams={stream: {field: values}})``
    returns the path. Metadata strings and numbers are stored as-is; dicts
    and lists as YAML text, so tuples carry ``!!python/tuple`` tags exactly
    as in real files. Every primary field also gets an ``EPOCH`` column.
    """
    import h5py
    import numpy as np
    import yaml

    from polartools.master_file import METADATA_PATH
    from polartools.master_file import STREAMS_PATH

    def make(
        name="scan_00001_master.hdf",
        primary=None,
        metadata=None,
        baseline=None,
        streams=None,
        epoch=1.7e9,
    ):
        path = tmp_path / name
        all_streams = dict(streams or {})
        all_streams["primary"] = primary or {}
        with h5py.File(path, "w") as f:
            meta = f.create_group(METADATA_PATH)
            for key, value in (metadata or {}).items():
                if isinstance(value, (dict, list, tuple)):
                    meta[key] = yaml.dump(value).encode()
                    meta[key].attrs["text_format"] = "yaml"
                elif isinstance(value, str):
                    meta[key] = value.encode()
                else:
                    meta[key] = value
            for stream, fields in all_streams.items():
                group = f.require_group(f"{STREAMS_PATH}/{stream}")
                for field, values in fields.items():
                    values = np.asarray(values)
                    group[f"{field}/value"] = values
                    group[f"{field}/EPOCH"] = epoch + np.arange(len(values))
            for field, (before, after) in (baseline or {}).items():
                group = f.require_group(f"{STREAMS_PATH}/baseline/{field}")
                group["value"] = np.array([before, after])
        return path

    return make
