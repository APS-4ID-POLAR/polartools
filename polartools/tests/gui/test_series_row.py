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
    # Kept as a hand-made tick is, so selecting other scans of the same
    # kind -- which Plot 2D now does -- re-applies it.
    window._remember_fields()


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
    assert ax.get_ylabel() == "temp"  # picked: the one field that varies
    assert "3 rows" in ax.get_title()
    assert viewer._history("series/scans") == []


def test_empty_parameter_takes_what_varies(viewer):
    _tick(viewer, "mu", "det")
    viewer.series_combo.setEditText("1, 4, 1")
    viewer.parameter_combo.setEditText("")
    viewer._plot_series()
    assert viewer.parameter_combo.currentText() == "temp"
    (ax,) = _maps(viewer)
    assert ax.get_ylabel() == "temp"


def test_index_when_nothing_varies(viewer):
    from polartools.scan_analysis import SERIES_INDEX

    _tick(viewer, "mu", "det")
    viewer.series_combo.setEditText("3, 4, 1")  # both at 30 K
    viewer.parameter_combo.setEditText("")
    viewer._plot_series()
    assert viewer.parameter_combo.currentText() == SERIES_INDEX
    (ax,) = _maps(viewer)
    assert ax.get_ylabel() == "scan index"
    assert "2 rows" in ax.get_title()  # not averaged into one


def test_index_can_be_chosen_where_a_field_varies(viewer):
    from polartools.scan_analysis import SERIES_INDEX

    _tick(viewer, "mu", "det")
    viewer.series_combo.setEditText("1, 4, 1")
    viewer.parameter_combo.setEditText(SERIES_INDEX)
    viewer._plot_series()
    (ax,) = _maps(viewer)
    assert ax.get_ylabel() == "scan index"
    assert "4 rows" in ax.get_title()  # 3 and 4 share 30 K but stay apart


def test_listing_click_clears_the_parameter(viewer):
    viewer.parameter_combo.setEditText("temp")
    viewer.file_table.selectRow(1)
    assert viewer.parameter_combo.currentText() == ""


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


def test_parameter_dropdown_lists_only_what_varies(viewer):
    from PyQt6 import QtCore

    viewer.series_combo.setEditText("1, 4, 1")
    viewer.parameter_combo.showPopup()  # the list is worked out on opening
    viewer.parameter_combo.hidePopup()
    items = [
        viewer.parameter_combo.itemText(i)
        for i in range(viewer.parameter_combo.count())
    ]
    # temp was stepped; mu is the scanned motor, mon never moved, and det
    # moves more inside each scan than between them. Then, after a
    # separator, the two axes that need no field.
    assert items == ["temp", "", "(index)", "(scan number)"]
    assert viewer.parameter_combo.currentText() == "temp"
    tip = viewer.parameter_combo.itemData(0, QtCore.Qt.ItemDataRole.ToolTipRole)
    assert tip == "from baseline"


def test_listing_selection_fills_the_box_but_not_the_history(viewer):
    from polartools.gui import _scan_viewer_base as base

    viewer._select_rows([0, 1, 3])  # scans 1, 2 and 4
    assert viewer.series_combo.currentText() == "1, 2, 1, 4, 4, 1"
    assert viewer._history("series/scans") == []
    viewer._set_checked(base.FIELD_X, ["mu"])
    viewer._set_checked(base.FIELD_Y, ["det"])
    viewer._plot_series()
    assert viewer._history("series/scans") == ["1, 2, 1, 4, 4, 1"]


def _selected_numbers(window):
    return sorted(int(p.name[2:7]) for p in window._selected_paths())


def test_history_pick_selects_its_scans_in_the_listing(viewer):
    _tick(viewer, "mu", "det")
    for text in ("2, 3, 1", "1, 4, 3"):
        viewer.series_combo.setEditText(text)
        viewer._plot_series()
    assert _selected_numbers(viewer) == [1, 4]  # Plot 2D selects them too
    # pick the older entry from the drop-down
    viewer.series_combo.setCurrentIndex(viewer.series_combo.findText("2, 3, 1"))
    viewer.series_combo.textActivated.emit("2, 3, 1")
    assert _selected_numbers(viewer) == [2, 3]
    # the box keeps the entry as written rather than the listing's spelling
    assert viewer.series_combo.currentText() == "2, 3, 1"


def test_plot_series_keeps_a_typed_parameter(viewer):
    from polartools.scan_analysis import SERIES_INDEX

    _tick(viewer, "mu", "det")
    viewer.file_table.selectRow(0)
    viewer.series_combo.setEditText("1, 4, 1")
    viewer.parameter_combo.setEditText(SERIES_INDEX)
    viewer._plot_series()  # selects 1..4, which would clear the parameter
    assert viewer.parameter_combo.currentText() == SERIES_INDEX
    (ax,) = _maps(viewer)
    assert ax.get_ylabel() == "scan index"


def test_history_pick_with_unlisted_scan_leaves_the_selection(viewer):
    viewer.file_table.selectRow(0)
    viewer.series_combo.setEditText("1, 3, 1, 99, 99, 1")
    viewer.series_combo.textActivated.emit("1, 3, 1, 99, 99, 1")
    assert _selected_numbers(viewer) == [1]
    assert "99" in viewer.status.currentMessage()


def test_new_scans_drop_the_old_parameter(viewer):
    from polartools.scan_analysis import SERIES_INDEX

    _tick(viewer, "mu", "det")
    viewer.series_combo.setEditText("1, 4, 1")
    viewer.parameter_combo.setEditText("temp")
    viewer._plot_series()
    # other scans typed in: temp was chosen for 1-4, so it is not kept
    viewer.series_combo.setEditText("3, 4, 1")
    assert viewer.parameter_combo.currentText() == ""
    viewer._plot_series()
    assert viewer.parameter_combo.currentText() == SERIES_INDEX


def test_hkl_line_shows_the_first_scan_only(qapp, make_master, tmp_path):
    from PyQt6 import QtCore

    from polartools.gui._scan_viewer_base import HdfViewer

    for number in range(1, 31):
        make_master(
            f"k_{number:05d}_master.hdf",
            primary={
                "huber_euler_h": np.full(3, float(number)),
                "huber_euler_k": np.zeros(3),
                "huber_euler_l": np.ones(3),
            },
            metadata={"plan_name": "scan", "num_points": 3},
        )
    window = HdfViewer(tmp_path)
    window._settings = QtCore.QSettings(
        str(tmp_path / "settings.ini"), QtCore.QSettings.Format.IniFormat
    )
    try:
        window._select_rows(list(range(window.file_table.rowCount())))
        text = window.hkl_label.text()
        # one scan's h, k, l and a count, not thirty of them side by side
        assert text.startswith("00001:")
        assert "(+29 more selected)" in text
        assert "00002:" not in text
        tip = window.hkl_label.toolTip()
        assert "00002:" in tip and "... and 10 more" in tip
        window.file_table.selectRow(4)
        assert window.hkl_label.text().count(":") == 0  # one scan: no number
    finally:
        window.close()
        window.deleteLater()
        qapp.sendPostedEvents(None, QtCore.QEvent.Type.DeferredDelete)
        qapp.processEvents()


def test_log_color_norm():
    from matplotlib.colors import LogNorm, SymLogNorm

    from polartools.gui._scan_viewer_base import log_color_norm

    z = np.array([[0.0, 1.0], [10.0, np.nan]])
    norm = log_color_norm(z, None, None, signed=False)
    assert isinstance(norm, LogNorm) and (norm.vmin, norm.vmax) == (1.0, 10.0)
    # signed (XMCD): both signs kept, zero in the middle
    norm = log_color_norm(np.array([-2.0, 0.5, 4.0]), -4.0, 4.0, signed=True)
    assert isinstance(norm, SymLogNorm) and norm.vmin == -4.0
    # nothing to put on a log scale
    assert log_color_norm(np.array([-1.0, 0.0]), None, None, False) is None
    assert log_color_norm(np.zeros(3), None, None, True) is None


def test_log_buttons_on_a_map(viewer):
    from matplotlib.colors import LogNorm, Normalize

    _tick(viewer, "mu", "det")
    viewer.log_x_btn.setChecked(True)
    viewer.log_y_btn.setChecked(True)
    viewer.series_combo.setEditText("1, 4, 1")
    viewer.parameter_combo.setEditText("temp")
    viewer._plot_series()
    (ax,) = _maps(viewer)
    # the axes are positions and stay linear; Log Y is the colour scale
    assert (ax.get_xscale(), ax.get_yscale()) == ("linear", "linear")
    assert isinstance(ax.collections[0].norm, LogNorm)
    assert not viewer.log_x_btn.isEnabled()
    viewer.log_y_btn.setChecked(False)  # redraws the map
    (ax,) = _maps(viewer)
    norm = ax.collections[0].norm
    assert isinstance(norm, Normalize) and not isinstance(norm, LogNorm)
    # back to curves: Log X is live again and still ticked
    viewer.file_table.selectRow(0)
    assert viewer.log_x_btn.isEnabled() and viewer.log_x_btn.isChecked()
    assert viewer.ax.get_xscale() == "log"


def test_points_cell():
    from polartools.gui._scan_viewer_base import points_cell

    def info(points, recorded, shape=()):
        return {"points": points, "recorded": recorded, "shape": list(shape)}

    assert points_cell(info("89", 13)) == "13/89"  # stopped early
    assert points_cell(info("89", 89)) == "89"  # complete
    assert points_cell(info("10201", 16, (101, 101))) == "16/101x101"
    assert points_cell(info("861", 861, (21, 41))) == "21x41"
    assert points_cell(info("", None)) == ""  # flyscan: nothing planned
    assert points_cell(info("41", 0)) == "0/41"
