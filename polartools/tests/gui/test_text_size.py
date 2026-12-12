"""The scan viewer's text size (Ctrl+= / Ctrl+- / Ctrl+0) and bold headings."""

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
def restore_fonts(qapp):
    """Put the process's fonts back: these tests change them on purpose."""
    from matplotlib import rcParams

    font, sheet = qapp.font(), qapp.styleSheet()
    saved = {
        key: rcParams[key]
        for key in (
            "font.size",
            "font.weight",
            "axes.labelweight",
            "axes.titleweight",
        )
    }
    yield
    qapp.setFont(font)
    qapp.setStyleSheet(sheet)
    rcParams.update(saved)


def _viewer(qapp, make_master, tmp_path, settings=None):
    from PyQt6 import QtCore

    from polartools.gui._scan_viewer_base import HdfViewer

    make_master(
        "s_00001_master.hdf",
        primary={"mu": np.linspace(0, 1, 5), "det": np.ones(5)},
        metadata={"plan_name": "scan", "num_points": 5},
    )
    path = settings or tmp_path / "settings.ini"
    # The settings file has to be in place before the window reads it, so
    # the class's own QSettings is swapped for the test's for the build.
    original = QtCore.QSettings

    class Scratch(original):
        # Only the viewer's own settings: _migrate_settings opens the old
        # USER6IDB file too, and handed the scratch file it would delete it.
        def __init__(self, *args):
            if args == ("POLAR", "scan-viewer"):
                super().__init__(str(path), original.Format.IniFormat)
            else:
                super().__init__(
                    str(path) + ".other", original.Format.IniFormat
                )

    import polartools.gui._scan_viewer_base as base

    base.QtCore.QSettings = Scratch
    try:
        window = HdfViewer(tmp_path)
    finally:
        base.QtCore.QSettings = original
    return window


def _settle(qapp, passes=10):
    """Let deferred work finish: the window resize waits for the new fonts
    and may retry for a pass or two (HdfViewer._scale_window), so one
    processEvents() can read the size before it is final."""
    import time

    for _ in range(passes):
        qapp.processEvents()
        time.sleep(0.01)


def _close(qapp, window):
    from PyQt6 import QtCore

    window.close()
    window.deleteLater()
    qapp.sendPostedEvents(None, QtCore.QEvent.Type.DeferredDelete)
    qapp.processEvents()


def test_zoom_steps_scale_widgets_plots_and_rows(
    qapp, make_master, tmp_path, restore_fonts
):
    from matplotlib import rcParams

    from polartools.gui._scan_viewer_base import FONT_SCALES, _base_text_sizes

    window = _viewer(qapp, make_master, tmp_path)
    try:
        points, mpl = _base_text_sizes(qapp)
        rows = window.file_table.verticalHeader().defaultSectionSize()
        window._step_font(1)
        window._step_font(1)
        scale = FONT_SCALES[FONT_SCALES.index(1.0) + 2]
        assert window._font_scale == scale
        assert qapp.font().pointSizeF() == pytest.approx(points * scale)
        assert rcParams["font.size"] == pytest.approx(mpl * scale)
        assert window.file_table.verticalHeader().defaultSectionSize() > rows
        assert window._pt(9) == pytest.approx(9 * scale)
        assert "Text size 125%" in window.status.currentMessage()
        window._step_font(-1)
        assert window._font_scale == FONT_SCALES[FONT_SCALES.index(1.0) + 1]
        window._step_font(0)
        assert window._font_scale == 1.0
        assert qapp.font().pointSizeF() == pytest.approx(points)
        # the ends of the range hold
        for _ in range(20):
            window._step_font(1)
        assert window._font_scale == FONT_SCALES[-1]
    finally:
        _close(qapp, window)


def test_text_size_is_remembered(qapp, make_master, tmp_path, restore_fonts):
    from polartools.gui._scan_viewer_base import _base_text_sizes

    settings = tmp_path / "settings.ini"
    window = _viewer(qapp, make_master, tmp_path, settings)
    try:
        window._set_font_scale(1.5)
    finally:
        _close(qapp, window)
    points, _mpl = _base_text_sizes(qapp)
    window = _viewer(qapp, make_master, tmp_path, settings)
    try:
        assert window._font_scale == 1.5
        # from the unzoomed size, not the 150% the first window left behind
        assert qapp.font().pointSizeF() == pytest.approx(points * 1.5)
    finally:
        _close(qapp, window)


def test_zoom_reaches_widgets_under_a_stylesheet(
    qapp, make_master, tmp_path, restore_fonts
):
    from polartools.gui.scan_viewer import apply_header_bold

    apply_header_bold(qapp)
    window = _viewer(qapp, make_master, tmp_path)
    try:
        before = window.series_btn.font().pointSizeF()
        window._set_font_scale(2.0)
        qapp.processEvents()
        assert window.series_btn.font().pointSizeF() == pytest.approx(
            2 * before
        )
        assert window.series_combo.font().pointSizeF() == pytest.approx(
            2 * before
        )
    finally:
        _close(qapp, window)


def test_bold_on_buttons_and_headings_only(
    qapp, make_master, tmp_path, restore_fonts
):
    from matplotlib import rcParams

    from polartools.gui.scan_viewer import apply_header_bold

    apply_header_bold(qapp)
    window = _viewer(qapp, make_master, tmp_path)
    try:
        qapp.processEvents()
        assert not qapp.font().bold()
        assert window.series_btn.font().bold()  # a button
        headings = [
            label
            for label in window.findChildren(type(window.file_label))
            if label.property("header")
        ]
        assert headings and all(label.font().bold() for label in headings)
        assert not window.file_label.font().bold()  # plain text
        assert not window.series_combo.font().bold()  # a field
        assert rcParams["font.weight"] == "normal"
        # the plots are normal throughout, matplotlib's default
        assert rcParams["axes.titleweight"] == "normal"
        assert rcParams["axes.labelweight"] == "normal"
    finally:
        _close(qapp, window)


def test_window_grows_and_shrinks_with_the_text(
    qapp, make_master, tmp_path, restore_fonts
):
    window = _viewer(qapp, make_master, tmp_path)
    try:
        window.show()
        window.resize(window.minimumSizeHint().width(), 400)
        _settle(qapp)
        start = window.size()
        window._set_font_scale(1.25)
        _settle(qapp)
        grown = window.size()
        # taller as well as wider (the test screen caps it at its own size)
        assert grown.height() > start.height()
        assert grown.width() >= start.width()
        window._set_font_scale(1.0)
        _settle(qapp)
        back = window.size()
        assert back.height() < grown.height()
        assert abs(back.height() - start.height()) <= 2
        assert back.width() <= grown.width()
    finally:
        _close(qapp, window)
