"""Open an experiment from the database: the scan viewer's dialog and follower.

The scan viewer browses folders of ``*_master.hdf`` files. "Open from
Database…" lists the experiments the beamline's database knows
(:func:`polartools.load_data.list_experiments`) and opens the one chosen:
from its own folder where this computer sees the master files, since reading
them is the fast path; otherwise from the database, as pydiffit does
(:mod:`polartools.db_scans`). Then each run is registered under the path its
master was written to, and the browser lists and reads those paths as if the
files were there -- the listing from the runs' documents, a scan's master
built in memory when it is selected. Nothing is written to disk.

Which database: the MongoDB catalogs databroker knows on this computer, as
pydiffit lists them. The one chosen last is offered first, else "4id_polar".

:class:`DatabaseFollow` reads the runs in a thread -- all of them on opening,
about 2 s for an experiment of 470 runs; afterwards, on Refresh and Auto
refresh, only those started or ended since -- and registers them in the GUI
thread, where the browser reads the registry.

:class:`LiveScan` reads the run going on now, for scan-viewer's Auto
refresh: every couple of seconds, in a thread, the newest run of the
database, and if it is still going and its master belongs in the folder
being browsed, what it has added since (:func:`polartools.db_scans.
find_running_run`, :meth:`~polartools.db_scans.DatabaseRun.refresh`). It
works for a folder of files as well as for an experiment read from the
database: during a run its master file does not exist yet anywhere, so the
database is the only place the run can be seen from. Where no database can
be reached, it says so once and stays out of the way.

Kept out of ``_scan_viewer_base.py`` so the browser itself only gains a
button, an open method and a Refresh hook.
"""

from __future__ import annotations

import os
import threading
import time
from pathlib import Path

from PyQt6 import QtCore
from PyQt6 import QtWidgets

from ..db_scans import LIVE_STALE_S
from ..db_scans import DatabaseExperiment
from ..db_scans import default_catalog
from ..db_scans import files_here
from ..db_scans import find_running_run
from ..db_scans import mongo_catalog_names
from ..load_data import _run_start_collection
from ..load_data import list_experiments
from ..load_data import load_catalog
from ..load_data import load_experiment
from ..master_file import forget_database_runs
from ..master_file import forget_live_runs
from ..master_file import register_database_runs

# The time spans offered, in days (None: everything), as pydiffit offers them.
SPANS = (
    ("Past month", 31),
    ("Past 3 months", 92),
    ("Past year", 366),
    ("All", None),
)
CATALOG_KEY = "database/catalog"
SPAN_KEY = "database/span"

COLUMNS = (
    "Experiment",
    "Folder",
    "Runs",
    "First",
    "Last",
    "Scans",
    "Samples",
    "Read from",
)


def export_folder(source: dict) -> Path:
    """Where exports of an experiment read from the database go:
    ``~/scan-viewer-exports/<experiment>/<folder>``. Its own folder is out
    of reach, which is why it is read from the database."""
    name = str(source.get("name") or "experiment")
    folder = os.path.basename(str(source.get("path", "")).rstrip("/"))
    return Path.home() / "scan-viewer-exports" / name / folder


class ExperimentDialog(QtWidgets.QDialog):
    """Choose a catalog, a time span and an experiment.

    After ``exec()``, ``choice`` is ``{"catalog", "path", "name"}`` of the
    experiment chosen, or None.
    """

    def __init__(self, parent=None, settings: QtCore.QSettings | None = None):
        super().__init__(parent)
        self.setWindowTitle("Open experiment from database")
        self.resize(1000, 520)
        self._settings = settings
        self._rows: list[dict] = []
        self.choice: dict | None = None

        layout = QtWidgets.QVBoxLayout(self)
        top = QtWidgets.QHBoxLayout()
        self.catalog_box = QtWidgets.QComboBox()
        self.span_box = QtWidgets.QComboBox()
        for label, _days in SPANS:
            self.span_box.addItem(label)
        self.filter_edit = QtWidgets.QLineEdit()
        self.filter_edit.setPlaceholderText(
            "Filter experiments, folders, samples"
        )
        self.filter_edit.setClearButtonEnabled(True)
        top.addWidget(QtWidgets.QLabel("Database:"))
        top.addWidget(self.catalog_box)
        top.addWidget(QtWidgets.QLabel("Runs from:"))
        top.addWidget(self.span_box)
        top.addWidget(self.filter_edit, 1)
        layout.addLayout(top)

        self.table = QtWidgets.QTableWidget(0, len(COLUMNS))
        self.table.setHorizontalHeaderLabels(COLUMNS)
        self.table.setSelectionBehavior(
            QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows
        )
        self.table.setSelectionMode(
            QtWidgets.QAbstractItemView.SelectionMode.SingleSelection
        )
        self.table.setEditTriggers(
            QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers
        )
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.doubleClicked.connect(self.accept)
        layout.addWidget(self.table, 1)

        self.message = QtWidgets.QLabel("")
        self.message.setWordWrap(True)
        layout.addWidget(self.message)

        buttons = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.StandardButton.Open
            | QtWidgets.QDialogButtonBox.StandardButton.Cancel
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        self.open_btn = buttons.button(
            QtWidgets.QDialogButtonBox.StandardButton.Open
        )
        layout.addWidget(buttons)

        names = mongo_catalog_names()
        self.catalog_box.addItems(names)
        chosen = default_catalog(self._setting(CATALOG_KEY), names)
        if chosen:
            self.catalog_box.setCurrentText(chosen)
        self.span_box.setCurrentText(self._setting(SPAN_KEY) or "Past 3 months")

        self.catalog_box.currentTextChanged.connect(self._load)
        self.span_box.currentTextChanged.connect(self._load)
        self.filter_edit.textChanged.connect(self._fill)
        self.table.itemSelectionChanged.connect(self._update_buttons)
        if names:
            self._load()
        else:
            self.message.setText(
                "No MongoDB databroker catalog on this computer. Catalogs "
                "are defined in ~/.local/share/intake/*.yml."
            )
        self._update_buttons()

    # -- settings ------------------------------------------------------------

    def _setting(self, key: str) -> str:
        if self._settings is None:
            return ""
        return str(self._settings.value(key, "") or "")

    def _remember(self):
        if self._settings is not None:
            self._settings.setValue(CATALOG_KEY, self.catalog_box.currentText())
            self._settings.setValue(SPAN_KEY, self.span_box.currentText())

    # -- the table -------------------------------------------------------------

    def _since(self):
        days = dict(SPANS).get(self.span_box.currentText())
        return None if days is None else time.time() - days * 86400

    def _load(self):
        """List the experiments of the chosen catalog and span."""
        catalog = self.catalog_box.currentText()
        self._rows = []
        if not catalog:
            self._fill()
            return
        QtWidgets.QApplication.setOverrideCursor(
            QtCore.Qt.CursorShape.WaitCursor
        )
        try:
            table = list_experiments(catalog, since=self._since())
        except Exception as exc:  # unreachable server, refused login, ...
            self.message.setText(f"The database could not be read: {exc}")
            self._fill()
            return
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        self._rows = table.to_dict("records")
        for row in self._rows:
            here = files_here(row["experiment_path"])
            row["read_from"] = "files" if here else "database"
        self.message.setText(
            f"{len(self._rows)} experiments in {catalog}. Where its files "
            "are not reachable from this computer, an experiment is read "
            "from the database."
        )
        self._fill()

    def _cells(self, row: dict) -> list[str]:
        def when(t):
            return t.strftime("%Y-%m-%d %H:%M") if t is not None else ""

        lo, hi = row.get("scan_lo"), row.get("scan_hi")
        scans = f"{lo}–{hi}" if lo is not None and hi is not None else ""
        return [
            str(row.get("experiment_name") or ""),
            os.path.basename(str(row["experiment_path"]).rstrip("/")),
            str(row.get("runs") or ""),
            when(row.get("first")),
            when(row.get("last")),
            scans,
            ", ".join(row.get("samples") or []),
            row.get("read_from", ""),
        ]

    def _fill(self):
        """Show the rows the filter lets through."""
        words = self.filter_edit.text().lower().split()
        self.table.setRowCount(0)
        for index, row in enumerate(self._rows):
            cells = self._cells(row)
            text = " ".join(cells + [str(row["experiment_path"])]).lower()
            if any(word not in text for word in words):
                continue
            r = self.table.rowCount()
            self.table.insertRow(r)
            for c, value in enumerate(cells):
                item = QtWidgets.QTableWidgetItem(value)
                if c == 0:
                    item.setData(QtCore.Qt.ItemDataRole.UserRole, index)
                item.setToolTip(str(row["experiment_path"]))
                self.table.setItem(r, c, item)
        self.table.resizeColumnsToContents()
        if self.table.rowCount():
            self.table.selectRow(0)
        self._update_buttons()

    def _selected_row(self) -> dict | None:
        rows = {i.row() for i in self.table.selectedIndexes()}
        if not rows:
            return None
        item = self.table.item(min(rows), 0)
        return self._rows[item.data(QtCore.Qt.ItemDataRole.UserRole)]

    def _update_buttons(self):
        self.open_btn.setEnabled(self._selected_row() is not None)

    # -- the answer -------------------------------------------------------------

    def accept(self):
        row = self._selected_row()
        if row is None:
            return
        self.choice = {
            "catalog": self.catalog_box.currentText(),
            "path": str(row["experiment_path"]),
            "name": row.get("experiment_name"),
        }
        self._remember()
        super().accept()


class _ReadThread(QtCore.QThread):
    """Reads one :meth:`DatabaseExperiment.update` off the GUI thread."""

    done = QtCore.pyqtSignal(object, bool, str)

    def __init__(self, get_experiment, parent=None):
        super().__init__(parent)
        self._get_experiment = get_experiment

    def run(self):
        try:
            runs, running = self._get_experiment().update()
        except Exception as exc:  # unreachable server, ...
            self.done.emit([], False, f"{type(exc).__name__}: {exc}")
            return
        self.done.emit(runs, running is not None, "")


class DatabaseFollow(QtCore.QObject):
    """The runs of one experiment, read from the database in the background.

    ``start()`` reads what is new (ignored while a read is going); the runs
    are registered with :mod:`polartools.master_file` in the GUI thread, and
    ``updated`` tells the browser to list them. ``message`` carries what to
    show in the status bar. ``stop()`` forgets the runs again.
    """

    updated = QtCore.pyqtSignal()
    message = QtCore.pyqtSignal(str)

    def __init__(self, source: dict, parent=None):
        super().__init__(parent)
        self.source = source
        self.folder = Path(source["path"])
        self._experiment: DatabaseExperiment | None = None
        self._lock = threading.Lock()
        self._thread: _ReadThread | None = None
        self._count = 0
        self._stopped = False
        # Whether the newest run had not ended, as last read.
        self.still_running = False
        # Listed as empty until its runs are read, rather than as the folder
        # itself, which is out of reach.
        register_database_runs(self.folder, [])

    def label(self) -> str:
        """How the experiment is named in the viewer."""
        name = self.source.get("name") or ""
        folder = os.path.basename(str(self.folder).rstrip("/"))
        what = f"{name}: {folder}/" if name else f"{folder}/"
        return f"{what}  ({self.source.get('catalog')} database)"

    def running(self) -> bool:
        return self._thread is not None and self._thread.isRunning()

    def _get_experiment(self) -> DatabaseExperiment:
        """The experiment's runs (load_experiment, ~1 s), opened once."""
        with self._lock:
            if self._experiment is None:
                cat = load_experiment(
                    {
                        "experiment_path": self.source["path"],
                        "experiment_name": self.source.get("name"),
                    },
                    name=self.source["catalog"],
                )
                self._experiment = DatabaseExperiment(cat, self.folder)
            return self._experiment

    def start(self):
        if self.running() or self._stopped:
            return
        if self._count == 0:
            self.message.emit(f"Reading {self.label()} from the database…")
        self._thread = _ReadThread(self._get_experiment, self)
        self._thread.done.connect(self._on_done)
        self._thread.start()

    def stop(self, wait_ms: int = 5000):
        """Stop following and forget the runs (leaving the experiment)."""
        self._stopped = True
        if self._thread is not None:
            self._thread.wait(wait_ms)
        forget_database_runs(self.folder)

    def _on_done(self, runs: list, running: bool, error: str):
        if self._stopped:
            return
        if error:
            self.message.emit(f"Database: {error}")
            return
        self.still_running = running
        if runs:
            self._get_experiment().register(runs)
            self._count += len(runs)
            self.updated.emit()
        text = f"{self.label()}: {self._count} scans"
        if running:
            text += "; 1 still running"
        if runs and self._count != len(runs):
            text += f"; {len(runs)} new"
        self.message.emit(text + ".")


class _LiveThread(QtCore.QThread):
    """Runs one look at the run going on now off the GUI thread."""

    done = QtCore.pyqtSignal(object, bool, str)

    def __init__(self, work, parent=None):
        super().__init__(parent)
        self._work = work

    def run(self):
        try:
            run, changed = self._work()
        except Exception as exc:  # unreachable server, no catalog, ...
            self.done.emit(None, False, f"{type(exc).__name__}: {exc}")
            return
        self.done.emit(run, changed, "")


class LiveScan(QtCore.QObject):
    """The run going on now, read from the database, for one folder.

    :meth:`tick` looks once, in a thread (a look already going is let be):
    while no run is followed, for the newest run of the catalog, taken if it
    is going and writes its master to the folder; while one is, for what it
    has added. ``updated(run, new)`` then carries the run -- ``new`` the
    first time -- for the viewer to register, list and draw. The run is
    followed until it ends (one more ``updated`` then) or has been silent
    for :data:`~polartools.db_scans.LIVE_STALE_S`.

    The catalog is the one named, else the one the database dialog would
    offer first. A catalog that cannot be read is not asked again: one
    ``message`` says why, and live display is off for it.
    """

    updated = QtCore.pyqtSignal(object, bool)
    message = QtCore.pyqtSignal(str)

    def __init__(self, settings: QtCore.QSettings | None = None, parent=None):
        super().__init__(parent)
        self._settings = settings
        self._handles: dict = {}
        self._failed: set = set()
        self._thread: _LiveThread | None = None
        self._folder: Path | None = None
        self._asked: tuple | None = None
        self._stopped = False
        self.run = None

    def _catalog_name(self, catalog):
        if catalog:
            return catalog
        remembered = ""
        if self._settings is not None:
            remembered = str(self._settings.value(CATALOG_KEY, "") or "")
        return default_catalog(remembered)

    def _collections(self, catalog):
        """The catalog's run-start collection and database, opened once."""
        if catalog not in self._handles:
            name = self._catalog_name(catalog)
            if name is None:
                raise LookupError("no MongoDB databroker catalog here")
            cat = load_catalog(name)
            self._handles[catalog] = (
                _run_start_collection(cat),
                cat._metadatastore_db,
            )
        return self._handles[catalog]

    def running(self) -> bool:
        return self._thread is not None and self._thread.isRunning()

    def tick(self, folder: Path, catalog: str | None = None):
        """Look once at the run going on now, for *folder*."""
        if self._stopped or self.running() or catalog in self._failed:
            return
        folder = Path(folder)
        if folder != self._folder:
            if self._folder is not None:
                forget_live_runs(self._folder)
            self._folder = folder
            self.run = None
        run = self.run

        def work():
            coll, db = self._collections(catalog)
            if run is not None:
                return run, run.refresh()
            found = find_running_run(coll, db, folder)
            if found is None:
                return None, False
            found.refresh()
            return found, True

        self._asked = (folder, catalog)
        self._thread = _LiveThread(work, self)
        self._thread.done.connect(self._on_done)
        self._thread.start()

    def stop(self, wait_ms: int = 5000):
        """Stop looking, and forget the live run."""
        self._stopped = True
        if self._thread is not None:
            self._thread.wait(wait_ms)
        if self._folder is not None:
            forget_live_runs(self._folder)
        self.run = None

    def _on_done(self, run, changed: bool, error: str):
        folder, catalog = self._asked or (None, None)
        if self._stopped or folder != self._folder:
            return
        if error:
            self._failed.add(catalog)
            self.message.emit(f"Live display off: {error}")
            return
        if run is None:
            return
        new = run is not self.run
        if run.running and time.time() - run.last_activity() > LIVE_STALE_S:
            # Cut off rather than going: no longer live.
            self.run = None
            forget_live_runs(folder)
            return
        self.run = run if run.running else None
        if new or changed:
            self.updated.emit(run, new)
