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
    # Destroyed here and now rather than whenever Python collects it: a
    # main window with a matplotlib canvas torn down by the garbage collector
    # in the middle of a later test crashed the run (in test_xanes).
    window.close()
    window.deleteLater()
    qapp.sendPostedEvents(None, QtCore.QEvent.Type.DeferredDelete)
    qapp.processEvents()


def _tick(window, x, y):
    from polartools.gui import _scan_viewer_base as base

    window._select_rows(list(range(window.file_table.rowCount())))
    window._set_checked(base.FIELD_X, [x])
    window._set_checked(base.FIELD_Y, [y])
    window._set_checked(base.FIELD_NORM, [])


def _maps(window):
    """The colour-map axes in the main figure (not colour bars or twins)."""
    return [
        ax for ax in window.figure.axes if ax.collections and ax.get_xlabel()
    ]


def test_plot_series_draws_in_the_main_plot(viewer):
    _tick(viewer, "mu", "det")
    viewer.series_combo.setEditText("1, 4, 1")
    viewer.parameter_combo.setEditText("temp")
    viewer._plot_series()
    (ax,) = _maps(viewer)
    assert ax.get_xlabel() == "mu" and ax.get_ylabel() == "temp"
    # 30 K was measured twice: three rows, scans 3 and 4 averaged
    assert "3 rows (repeats averaged)" in ax.get_title()
    assert viewer._last_mode == "grid"
    assert viewer._history("series/scans") == ["1, 4, 1"]
    assert viewer._history("series/parameters") == ["temp"]


def test_series_follows_the_ticks_until_a_scan_is_clicked(viewer):
    _tick(viewer, "mu", "det")
    viewer.series_combo.setEditText("1, 4, 1")
    viewer._plot_series()
    assert viewer._series_request is not None
    # restyling or re-ticking redraws the series, not the selection
    viewer._set_checked(2, ["det", "mon"])  # FIELD_Y
    viewer._update_plot()
    assert len(_maps(viewer)) == 2
    # a click in the listing goes back to the selection
    viewer.file_table.selectRow(0)
    assert viewer._series_request is None
    assert viewer._last_mode == "curves"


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
    (ax,) = _maps(viewer)
    assert "4 rows" in ax.get_title()
    assert viewer._history("series/scans") == []


def test_unlisted_scan_and_bad_text_are_reported(viewer):
    _tick(viewer, "mu", "det")
    viewer.series_combo.setEditText("1, 3, 1, 99, 99, 1")
    viewer._plot_series()
    assert "99" in viewer.status.currentMessage()
    viewer.series_combo.setEditText("1, x, 1")
    viewer._plot_series()
    assert "Cannot read" in viewer.status.currentMessage()
    assert viewer._series_request is None


def test_nothing_usable_falls_back_to_the_selection(viewer):
    _tick(viewer, "mu", "det")
    viewer.series_combo.setEditText("1, 4, 1")
    viewer.parameter_combo.setEditText("not_recorded")
    viewer._plot_series()
    assert viewer._series_request is None
    assert "no map" in viewer.status.currentMessage()
    assert viewer._history("series/scans") == []


def test_parameter_suggestions_list_moving_baseline_fields(viewer):
    viewer.series_combo.setEditText("1, 4, 1")
    viewer._suggest_parameters()
    items = [
        viewer.parameter_combo.itemText(i)
        for i in range(viewer.parameter_combo.count())
    ]
    assert "temp" in items


def test_listing_selection_fills_the_box_but_not_the_history(viewer):
    from polartools.gui import _scan_viewer_base as base

    viewer._select_rows([0, 1, 3])  # scans 1, 2 and 4
    assert viewer.series_combo.currentText() == "1, 2, 1, 4, 4, 1"
    assert viewer._history("series/scans") == []
    viewer._set_checked(base.FIELD_X, ["mu"])
    viewer._set_checked(base.FIELD_Y, ["det"])
    viewer._plot_series()
    assert viewer._history("series/scans") == ["1, 2, 1, 4, 4, 1"]
