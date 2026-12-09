"""The scan viewer's Plot 2D row: scans, parameter, button."""

import numpy as np
import pytest

pytest.importorskip("PyQt6", reason="PyQt6 not installed — skipping GUI tests")
pytest.importorskip(
    "pyqtgraph", reason="pyqtgraph not installed — skipping GUI tests"
)


@pytest.fixture(scope="module")
def qapp():
    from PyQt6.QtWidgets import QApplication

    app = QApplication.instance() or QApplication([])
    yield app


@pytest.fixture
def viewer(qapp, make_master, tmp_path):
    from PyQt6 import QtCore

    from polartools.gui._scan_viewer_base import HdfViewer

    x = np.linspace(0.0, 1.0, 6)
    for number, temp in ((1, 10.0), (2, 20.0), (3, 30.0), (4, 30.0)):
        make_master(
            f"s_{number:05d}_master.hdf",
            primary={"mu": x, "det": x * number, "mon": np.ones(6)},
            baseline={"temp": (temp, temp)},
            metadata={"plan_name": "scan", "num_points": 6},
        )
    window = HdfViewer(tmp_path)
    # Kept off the user's own ~/.config/POLAR/scan-viewer.conf.
    window._settings = QtCore.QSettings(
        str(tmp_path / "settings.ini"), QtCore.QSettings.Format.IniFormat
    )
    yield window
    if window._series_window is not None:
        window._series_window.close()
    window.close()


def _tick(window, x, y):
    from polartools.gui import _scan_viewer_base as base

    window._select_rows(list(range(window.file_table.rowCount())))
    window._set_checked(base.FIELD_X, [x])
    window._set_checked(base.FIELD_Y, [y])
    window._set_checked(base.FIELD_NORM, [])


def test_plot_series_from_typed_scans(viewer):
    _tick(viewer, "mu", "det")
    viewer.series_combo.setEditText("1, 4, 1")
    viewer.parameter_combo.setEditText("temp")
    viewer._plot_series()
    figure = viewer._series_window.figure
    maps = [ax for ax in figure.axes if ax.get_title()]
    assert [ax.get_title() for ax in maps] == ["det"]
    assert maps[0].get_ylabel() == "temp"
    # 30 K was measured twice: three rows, scans 3 and 4 averaged
    assert "3 rows" in viewer.status.currentMessage()
    assert viewer._history("series/scans") == ["1, 4, 1"]
    assert viewer._history("series/parameters") == ["temp"]


def test_history_newest_first_without_repeats(viewer):
    _tick(viewer, "mu", "det")
    for text in ("1, 3, 1", "2, 4, 1", "1, 3, 1"):
        viewer.series_combo.setEditText(text)
        viewer._plot_series()
    assert viewer._history("series/scans") == ["1, 3, 1", "2, 4, 1"]
    items = [
        viewer.series_combo.itemText(i)
        for i in range(viewer.series_combo.count())
    ]
    assert items == ["1, 3, 1", "2, 4, 1"]


def test_empty_scans_box_uses_the_selection(viewer):
    _tick(viewer, "mu", "det")
    viewer.series_combo.setEditText("")
    viewer._plot_series()
    assert viewer._series_window is not None
    assert "4 rows" in viewer.status.currentMessage()
    assert viewer._history("series/scans") == []


def test_unlisted_scan_and_bad_text_are_reported(viewer):
    _tick(viewer, "mu", "det")
    viewer.series_combo.setEditText("1, 3, 1, 99, 99, 1")
    viewer._plot_series()
    assert "99" in viewer.status.currentMessage()
    viewer.series_combo.setEditText("1, x, 1")
    viewer._plot_series()
    assert "Cannot read" in viewer.status.currentMessage()
    assert viewer._series_window is None


def test_parameter_suggestions_list_moving_baseline_fields(viewer):
    viewer.series_combo.setEditText("1, 4, 1")
    viewer._suggest_parameters()
    items = [
        viewer.parameter_combo.itemText(i)
        for i in range(viewer.parameter_combo.count())
    ]
    assert "temp" in items
