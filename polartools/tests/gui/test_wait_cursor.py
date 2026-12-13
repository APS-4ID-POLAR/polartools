"""The scan viewer's canvases never ask Qt for the wait cursor (macOS crash)."""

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


def test_skip_wait_cursor_drops_wait_only(qapp):
    from matplotlib.backend_tools import Cursors
    from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
    from matplotlib.figure import Figure
    from PyQt6.QtCore import Qt

    from polartools.gui._scan_viewer_base import skip_wait_cursor

    canvas = FigureCanvasQTAgg(Figure())
    skip_wait_cursor(canvas)
    canvas.set_cursor(Cursors.WAIT)
    assert canvas.cursor().shape() != Qt.CursorShape.WaitCursor
    canvas.set_cursor(Cursors.HAND)
    assert canvas.cursor().shape() == Qt.CursorShape.PointingHandCursor
