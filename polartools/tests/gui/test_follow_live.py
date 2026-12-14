"""Auto refresh following the measurement: a new scan selected while the
newest is on screen, and a running scan shown live from the database.

The database is the in-memory MongoDB catalog of test_db_scans, with the
runs' masters written to a temporary folder.
"""

import time
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("PyQt6", reason="PyQt6 not installed — skipping GUI tests")
pytest.importorskip(
    "pyqtgraph", reason="pyqtgraph not installed — skipping GUI tests"
)

from polartools.tests.test_db_scans import _catalog  # noqa: E402
from polartools.tests.test_db_scans import _point4  # noqa: E402
from polartools.tests.test_db_scans import _start_run4  # noqa: E402
from polartools.tests.test_db_scans import _stop4  # noqa: E402

PTS = 6  # the Pts column


@pytest.fixture(scope="module")
def qapp():
    from PyQt6.QtWidgets import QApplication

    app = QApplication.instance() or QApplication([])
    yield app


@pytest.fixture(autouse=True)
def _clean_registry():
    from polartools import db_scans
    from polartools import master_file

    yield
    master_file.forget_database_runs()
    master_file.forget_live_runs()
    db_scans._IMAGES.clear()


@pytest.fixture
def folder(tmp_path):
    folder = tmp_path / "data"
    folder.mkdir()
    return folder


@pytest.fixture
def scan(folder, make_master):
    """Write scan *n*'s master into the folder, as the beamline does."""

    def write(n):
        name = f"scan_{n:06d}_master.hdf"
        path = make_master(
            name,
            primary={"mx": np.linspace(0, 1, 3), "det": np.ones(3)},
            metadata={"plan_name": "lup", "num_points": 3, "motors": ["mx"]},
        )
        return path.replace(folder / name)

    return write


def _viewer(qapp, tmp_path, directory):
    from PyQt6 import QtCore

    import polartools.gui._scan_viewer_base as base
    from polartools.gui import scan_viewer

    original = QtCore.QSettings

    class Scratch(original):
        def __init__(self, *args):
            super().__init__(
                str(tmp_path / "settings.ini"), original.Format.IniFormat
            )

    base.QtCore.QSettings = Scratch
    try:
        window = scan_viewer.SgHdfViewer(directory)
    finally:
        base.QtCore.QSettings = original
    assert _wait(qapp, lambda: not _filling(window))
    return window


def _filling(window):
    timer = window._fill_timer
    return timer is not None and timer.isActive()


def _wait(qapp, done, seconds=10):
    end = time.time() + seconds
    while time.time() < end:
        qapp.processEvents()
        if done():
            return True
        time.sleep(0.02)
    return False


def _select(window, row):
    window.file_table.clearSelection()
    window._select_rows([row])


def _names(paths):
    return [Path(p).name for p in paths]


def test_the_newest_scan_on_screen_is_followed(
    qapp, tmp_path, folder, scan, monkeypatch
):
    from polartools.gui import experiment_dialog as ed

    def no_database(name):
        raise LookupError("no database here")

    monkeypatch.setattr(ed, "load_catalog", no_database)
    scan(1)
    scan(2)
    window = _viewer(qapp, tmp_path, folder)
    _select(window, 1)
    window.auto_btn.setChecked(True)
    # no database: said once, and Auto refresh goes on without it
    assert _wait(qapp, lambda: None in window._live._failed)

    scan(3)
    window._probe_directory()
    assert _names(window._selected_paths()) == ["scan_000003_master.hdf"]
    assert window._fields  # and plotted

    # an older scan on screen stays on screen
    assert _wait(qapp, lambda: not _filling(window))
    _select(window, 0)
    scan(4)
    window._probe_directory()
    assert window.file_table.rowCount() == 4
    assert _names(window._selected_paths()) == ["scan_000001_master.hdf"]

    # and without Auto refresh nothing is followed (a probe, as Refresh,
    # still lists the new scan)
    window.auto_btn.setChecked(False)
    assert _wait(qapp, lambda: not _filling(window))
    _select(window, 3)
    scan(5)
    window._probe_directory()
    assert window.file_table.rowCount() == 5
    assert _names(window._selected_paths()) == ["scan_000004_master.hdf"]
    window.close()


def test_a_running_scan_is_shown_live(
    qapp, tmp_path, folder, scan, monkeypatch, make_master
):
    from polartools import db_scans
    from polartools import master_file
    from polartools.gui import experiment_dialog as ed

    # The documents are dated 1970: not stale for this test.
    monkeypatch.setattr(db_scans, "LIVE_STALE_S", 1e12)
    monkeypatch.setattr(ed, "LIVE_STALE_S", 1e12)
    cat = _catalog()
    for start in cat._run_start_collection.docs:
        start["master_file_path"] = str(
            folder / f"scan_{start['scan_id']:06d}_master.hdf"
        )
    _start_run4(cat)
    _point4(cat, 1)
    monkeypatch.setattr(ed, "load_catalog", lambda name: cat)

    scan(1)
    window = _viewer(qapp, tmp_path, folder)
    _select(window, 0)
    window.auto_btn.setChecked(True)

    # scan 4 is running: listed under its file's name, selected, plotted
    live = folder / "scan_000004_master.hdf"
    assert _wait(qapp, lambda: window._selected_paths() == [live])
    assert not live.exists()
    assert "det" in window._fields
    table = window.file_table
    assert table.item(1, PTS).text() == "1/3"

    # points arrive: the row and the plot follow
    _point4(cat, 2)
    _point4(cat, 3)
    window._live_tick()
    assert _wait(qapp, lambda: table.item(1, PTS).text() == "3")
    assert window._selected_paths() == [live]

    # it ends and its file is written: the file takes over
    _stop4(cat, 3)
    assert _wait(qapp, lambda: window._live.run is None)
    live.write_bytes(make_master("whole.hdf").read_bytes())
    window._live_tick()
    assert master_file.live_runs() == []
    assert master_file.database_run(live) is None
    window.close()


def test_turning_auto_refresh_off_drops_the_live_row(
    qapp, tmp_path, folder, scan, monkeypatch
):
    from polartools import db_scans
    from polartools import master_file
    from polartools.gui import experiment_dialog as ed

    monkeypatch.setattr(db_scans, "LIVE_STALE_S", 1e12)
    monkeypatch.setattr(ed, "LIVE_STALE_S", 1e12)
    cat = _catalog()
    for start in cat._run_start_collection.docs:
        start["master_file_path"] = str(
            folder / f"scan_{start['scan_id']:06d}_master.hdf"
        )
    _start_run4(cat)
    monkeypatch.setattr(ed, "load_catalog", lambda name: cat)
    scan(1)
    window = _viewer(qapp, tmp_path, folder)
    window.auto_btn.setChecked(True)
    assert _wait(qapp, lambda: window.file_table.rowCount() == 2)
    window.auto_btn.setChecked(False)
    assert master_file.live_runs() == []
    assert _wait(qapp, lambda: window.file_table.rowCount() == 1)
    window.close()
