"""Open from Database…: the experiment dialog, and browsing an experiment
read from the database.

The database is stood in for: list_experiments returns a table, and
load_experiment the in-memory MongoDB catalog of test_db_scans.
"""

import json
import time
from datetime import datetime
from pathlib import Path

import pandas as pd
import pytest

pytest.importorskip("PyQt6", reason="PyQt6 not installed — skipping GUI tests")
pytest.importorskip(
    "pyqtgraph", reason="pyqtgraph not installed — skipping GUI tests"
)

from polartools.tests.test_db_scans import EXPERIMENT  # noqa: E402
from polartools.tests.test_db_scans import _catalog  # noqa: E402
from polartools.tests.test_db_scans import _end_run4  # noqa: E402


@pytest.fixture(scope="module")
def qapp():
    from PyQt6.QtWidgets import QApplication

    app = QApplication.instance() or QApplication([])
    yield app


@pytest.fixture(autouse=True)
def _clean_registry(monkeypatch, tmp_path):
    from polartools import db_scans
    from polartools import master_file

    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    yield
    master_file.forget_database_runs()
    db_scans._IMAGES.clear()


def _table(reachable: Path, unreachable: str):
    return pd.DataFrame(
        [
            {
                "experiment_name": "Here_26-3",
                "experiment_path": str(reachable),
                "runs": 2,
                "first": datetime(2026, 12, 1, 9, 0),
                "last": datetime(2026, 12, 2, 9, 0),
                "scan_lo": 1,
                "scan_hi": 2,
                "esaf": 1,
                "proposal": 2,
                "samples": ["Re"],
            },
            {
                "experiment_name": "Test_26-3",
                "experiment_path": unreachable,
                "runs": 4,
                "first": datetime(2026, 11, 1, 9, 0),
                "last": datetime(2026, 11, 2, 9, 0),
                "scan_lo": 1,
                "scan_hi": 4,
                "esaf": 1,
                "proposal": 2,
                "samples": ["lineup"],
            },
        ]
    )


@pytest.fixture
def database(monkeypatch, tmp_path, make_master):
    """A reachable experiment folder, the unreachable EXPERIMENT, and the
    stand-ins for the database."""
    from polartools.gui import experiment_dialog as ed

    reachable = tmp_path / "here"
    reachable.mkdir()
    (reachable / "scan_000001_master.hdf").write_bytes(
        make_master().read_bytes()
    )
    cat = _catalog()
    calls = {"list": [], "load": []}

    def list_experiments(name=None, since=None, until=None):
        calls["list"].append((name, since))
        return _table(reachable, EXPERIMENT)

    def load_experiment(experiment, name=None, **kwargs):
        calls["load"].append((experiment, name))
        return cat

    monkeypatch.setattr(ed, "mongo_catalog_names", lambda: ["4id_polar", "x"])
    monkeypatch.setattr(ed, "list_experiments", list_experiments)
    monkeypatch.setattr(ed, "load_experiment", load_experiment)
    return reachable, cat, calls


SOURCE = {"catalog": "4id_polar", "path": EXPERIMENT, "name": "Test_26-3"}


def _scratch(tmp_path):
    from PyQt6 import QtCore

    original = QtCore.QSettings

    class Scratch(original):
        def __init__(self, *args):
            name = "settings" if args == ("POLAR", "scan-viewer") else "other"
            super().__init__(
                str(tmp_path / f"{name}.ini"), original.Format.IniFormat
            )

    return original, Scratch


def _viewer(qapp, tmp_path, directory=None):
    import polartools.gui._scan_viewer_base as base

    original, scratch = _scratch(tmp_path)
    base.QtCore.QSettings = scratch
    try:
        window = base.HdfViewer(directory)
    finally:
        base.QtCore.QSettings = original
    return window


def _wait(qapp, done, seconds=10):
    end = time.time() + seconds
    while time.time() < end:
        qapp.processEvents()
        if done():
            return True
        time.sleep(0.02)
    return False


def _listed(window):
    return [
        window.file_table.item(r, 0).data(256)
        for r in range(window.file_table.rowCount())
    ]


def test_dialog_lists_filters_and_chooses(qapp, database, tmp_path):
    from PyQt6 import QtCore

    from polartools.gui.experiment_dialog import ExperimentDialog

    reachable, _cat, calls = database
    settings = QtCore.QSettings(
        str(tmp_path / "dialog.ini"), QtCore.QSettings.Format.IniFormat
    )
    dialog = ExperimentDialog(None, settings)
    assert dialog.catalog_box.currentText() == "4id_polar"
    assert calls["list"][0][0] == "4id_polar"
    assert dialog.table.rowCount() == 2
    read_from = [dialog.table.item(r, 7).text() for r in range(2)]
    assert read_from == ["files", "database"]

    dialog.filter_edit.setText("lineup")
    assert dialog.table.rowCount() == 1
    assert dialog.table.item(0, 0).text() == "Test_26-3"
    dialog.accept()
    assert dialog.choice == SOURCE
    assert settings.value("database/catalog") == "4id_polar"
    dialog.deleteLater()


def test_a_database_error_is_shown_not_raised(qapp, monkeypatch):
    from polartools.gui import experiment_dialog as ed

    def broken(*args, **kwargs):
        raise RuntimeError("server down")

    monkeypatch.setattr(ed, "mongo_catalog_names", lambda: ["4id_polar"])
    monkeypatch.setattr(ed, "list_experiments", broken)
    dialog = ed.ExperimentDialog()
    assert "server down" in dialog.message.text()
    assert dialog.table.rowCount() == 0
    assert not dialog.open_btn.isEnabled()
    dialog.deleteLater()


def _choosing(monkeypatch, choice):
    import polartools.gui._scan_viewer_base as base

    class Dialog:
        def __init__(self, *args):
            self.choice = choice

        def exec(self):
            return base.QtWidgets.QDialog.DialogCode.Accepted

    monkeypatch.setattr(base, "ExperimentDialog", Dialog)


def test_a_reachable_experiment_is_browsed_from_its_files(
    qapp, database, tmp_path, monkeypatch
):
    reachable, _cat, calls = database
    _choosing(
        monkeypatch,
        {"catalog": "4id_polar", "path": str(reachable), "name": "Here"},
    )
    window = _viewer(qapp, tmp_path)
    window._choose_experiment()
    assert window._directory == reachable
    assert window._db_source is None
    assert calls["load"] == []
    assert _listed(window) == [str(reachable / "scan_000001_master.hdf")]
    window.close()


def test_an_unreachable_experiment_is_read_from_the_database(
    qapp, database, tmp_path, monkeypatch
):
    _reachable, cat, calls = database
    _choosing(monkeypatch, dict(SOURCE))
    window = _viewer(qapp, tmp_path)
    window._choose_experiment()
    assert window._db_source == SOURCE
    assert window._directory == Path(EXPERIMENT)
    assert "Test_26-3: lineup/" in window.dir_label.text()
    assert "4id_polar database" in window.dir_label.text()
    master = f"{EXPERIMENT}/scan_000001_master.hdf"
    assert _wait(qapp, lambda: _listed(window) == [master])
    assert calls["load"][0][1] == "4id_polar"
    # the newest run has not ended (the status bar says so, until the
    # listing's own message replaces it)
    assert _wait(qapp, lambda: window._db_follow.still_running)

    # Refresh reads the run that has ended since
    _end_run4(cat)
    window._refresh()
    assert _wait(qapp, lambda: len(_listed(window)) == 2)
    # the catalog is opened once, not on every read
    assert len(calls["load"]) == 1

    # exports go to the home folder, the experiment's being out of reach
    exports = window._export_directory()
    assert exports.parts[-3:] == ("scan-viewer-exports", "Test_26-3", "lineup")

    # the next start opens it again
    window.close()
    from PyQt6 import QtCore

    stored = QtCore.QSettings(
        str(tmp_path / "settings.ini"), QtCore.QSettings.Format.IniFormat
    )
    assert stored.value("last_directory") == EXPERIMENT
    assert json.loads(stored.value("database/last")) == SOURCE
    again = _viewer(qapp, tmp_path)
    assert again._db_source == SOURCE
    assert _wait(qapp, lambda: len(_listed(again)) == 2)

    # opening a plain folder leaves database mode, and forgets the runs
    from polartools import master_file

    plain = tmp_path / "plain"
    plain.mkdir()
    again._set_directory(plain)
    assert again._db_source is None and again._db_follow is None
    assert master_file.database_files(EXPERIMENT) is None
    again.close()


def test_a_failed_read_says_so(qapp, database, tmp_path, monkeypatch):
    from polartools.gui import experiment_dialog as ed

    def broken(*args, **kwargs):
        raise RuntimeError("server down")

    monkeypatch.setattr(ed, "load_experiment", broken)
    _choosing(monkeypatch, dict(SOURCE))
    window = _viewer(qapp, tmp_path)
    window._choose_experiment()
    assert _wait(qapp, lambda: "server down" in window.status.currentMessage())
    assert _listed(window) == []
    window.close()
