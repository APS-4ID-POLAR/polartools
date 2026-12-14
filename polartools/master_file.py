"""Read the beamline's NeXus master files.

A master file (``*_master.hdf``) is what the bluesky ``NXWriter`` leaves per
scan: the primary and baseline streams, the run metadata (``hints`` as YAML),
and the paths of the detector files recorded beside it. This module lists
them, reads their streams and metadata, and finds the image and spectrum
files that belong to them.

It is the file layer under :mod:`polartools.scan_analysis` and the scan
viewer (:mod:`polartools.gui.scan_viewer`). Moved out of the viewer
unchanged (#135), so the reasoning in the docstrings -- and the scan numbers
behind each default -- still speak of the viewer's behaviour.

A master need not be a file. A run of the database whose master this computer
cannot reach (:mod:`polartools.db_scans`) is registered under the path its
master was written to, with :func:`register_database_runs`. Every function
here then answers for that path from the run: :func:`read_scan_info` and the
detector-file lookups from its documents alone, the rest from a master built
in memory the first time it is opened (:func:`open_master`). Listing a folder
of such runs (:func:`list_hdf_files`) lists the runs. Nothing else changes, so
a path that is not registered is read from its file exactly as before.

A run still going has no master file anywhere yet: the beamline writes it
once the run ends. Such a run can be registered as *live*
(:func:`register_live_run`), in whichever folder its master will be written
to. It is listed with that folder's files and read like any database run,
until a finished run from the database or the file itself can take over
(:func:`prune_live_runs`).
"""

from __future__ import annotations

import re
from pathlib import Path

import h5py
import numpy as np
import yaml


# -- Runs of the database standing in for files ---------------------------

# str(master path) -> the run (polartools.db_scans.DatabaseRun), and
# str(folder) -> the paths registered in it, in name order.
_DATABASE_RUNS: dict = {}
_DATABASE_FOLDERS: dict[str, list[Path]] = {}
# str(master path) -> a run still going (see register_live_run).
_LIVE_RUNS: dict = {}


def register_database_runs(folder, runs) -> None:
    """Answer for each of *runs* under its master's path, in *folder*.

    A run is anything with a ``path`` (where its master was written),
    ``open()`` (an open, read-only h5py file of its master),
    ``scan_info()`` (what :func:`read_scan_info` gives for it) and
    ``metadata_text(key)`` (a run-start value as the master's metadata
    holds it). Adds to what *folder* has registered already.
    """
    folder = str(folder)
    listed = {str(p): p for p in _DATABASE_FOLDERS.get(folder, [])}
    for run in runs:
        _DATABASE_RUNS[str(run.path)] = run
        listed[str(run.path)] = Path(run.path)
    _DATABASE_FOLDERS[folder] = sorted(listed.values())


def forget_database_runs(folder=None) -> None:
    """Drop the runs registered in *folder*, or all of them."""
    folders = [str(folder)] if folder is not None else list(_DATABASE_FOLDERS)
    for name in folders:
        for path in _DATABASE_FOLDERS.pop(name, []):
            _DATABASE_RUNS.pop(str(path), None)


def register_live_run(run) -> None:
    """Answer for *run*, a run still going, under its master's path.

    Listed by :func:`list_hdf_files` with the files of the folder that path
    is in, and read as a database run is (see :func:`register_database_runs`
    for what a run must have). A finished run registered from the database
    under the same path answers instead.
    """
    _LIVE_RUNS[str(run.path)] = run


def forget_live_runs(folder=None) -> None:
    """Drop the live runs of *folder*, or all of them."""
    for key in list(_LIVE_RUNS):
        if folder is None or str(Path(key).parent) == str(folder):
            del _LIVE_RUNS[key]


def live_runs(folder=None) -> list:
    """The live runs registered in *folder*, or all of them."""
    return [
        run
        for key, run in _LIVE_RUNS.items()
        if folder is None or str(Path(key).parent) == str(folder)
    ]


def _readable_master(path) -> bool:
    try:
        with h5py.File(path, "r") as f:
            return STREAMS_PATH in f
    except (OSError, ValueError):
        return False


def prune_live_runs() -> list[Path]:
    """Drop the live runs that have ended and are answered for otherwise:
    by a run registered from the database, or by their master file, once it
    can be read (it is written after the run ends, and cannot be opened
    until it is whole). Returns the paths dropped."""
    dropped = []
    for key, run in list(_LIVE_RUNS.items()):
        if getattr(run, "running", False):
            continue
        if key in _DATABASE_RUNS or _readable_master(key):
            del _LIVE_RUNS[key]
            dropped.append(Path(key))
    return dropped


def database_run(path):
    """The run registered under *path* (finished, else live), or None for a
    plain file."""
    if not (_DATABASE_RUNS or _LIVE_RUNS):
        return None
    key = str(path)
    return _DATABASE_RUNS.get(key) or _LIVE_RUNS.get(key)


def _live_paths(directory) -> list[Path]:
    return [
        Path(key)
        for key in _LIVE_RUNS
        if str(Path(key).parent) == str(directory)
    ]


def database_files(directory) -> list[Path] | None:
    """The masters registered in *directory*, live runs included, or None if
    it is not a database folder (one registered, even with no run yet, gives
    a list)."""
    found = _DATABASE_FOLDERS.get(str(directory))
    if found is None:
        return None
    return with_live_files(directory, found)


def with_live_files(directory, paths) -> list[Path]:
    """*paths* (a folder's masters) with the live runs of *directory* that
    are not among them yet, in name order."""
    live = _live_paths(directory) if _LIVE_RUNS else []
    if not live:
        return list(paths)
    names = {p.name for p in paths}
    return sorted(list(paths) + [p for p in live if p.name not in names])


def open_master(path):
    """An open, read-only h5py file of the master at *path*: the file, or
    for a run of the database, its master built in memory."""
    run = database_run(path)
    if run is not None:
        return run.open()
    return h5py.File(path, "r")


STREAMS_PATH = "entry/instrument/bluesky/streams"
PRIMARY_STREAM = "primary"
PRIMARY_PATH = f"{STREAMS_PATH}/{PRIMARY_STREAM}"
METADATA_PATH = "entry/instrument/bluesky/metadata"
# Offered alongside the real fields: each primary field carries its own EPOCH
# (seconds past the UNIX epoch, one per scan point), so absolute time can be an
# axis like anything else.
EPOCH_FIELD = "EPOCH"
BASELINE_PATH = f"{STREAMS_PATH}/baseline"
# Two points, before and after, rather than a curve -- it has its own window.
NON_PLOT_STREAMS = {"baseline"}

# The reduced stream a dichro scan writes beside primary: the XAS and XMCD
# worked out from the polarization states measured at each energy, so it holds
# a quarter of primary's points and none of its raw channels. Its field names
# are fixed by the writer, and the scan's own ``hints`` describe primary rather
# than this stream, so what to plot of it is spelled out here instead.
DICHRO_STREAM = "dichro_monitor"
STREAM_DEFAULTS = {
    DICHRO_STREAM: {
        "x": ("dichro_positioner1",),
        "y": ("dichro_xas", "dichro_xmcd"),
        # XAS and XMCD are worked out from monitor-normalized counts already.
        "norm": (),
        # XMCD is a difference of two absorption measurements, often a percent
        # or less of the XAS it rides on; sharing one scale would flatten it
        # into the axis, so it is drawn against its own on the right.
        "right": ("dichro_xmcd",),
        # The same field again, for the same reason seen from the colour map's
        # side: XMCD is signed, so zero is a value the sample has rather than
        # the bottom of the range, and which side of it a cell falls on is the
        # result. Its map is drawn in a diverging scale centred there. XAS is
        # not on this list -- it is an absorption that merely happens to come
        # out negative, with no meaning at zero, and a diverging scale would
        # put white at an arbitrary one of its values.
        #
        # Named rather than detected. Of the 22 dichro scans in the two test
        # directories only 7 have XMCD straddling zero: 8 are wholly positive
        # and 2 wholly negative. All 22 want the same treatment, so a "does it
        # cross zero?" test would get it wrong more often than right.
        "diverging": ("dichro_xmcd",),
        # A magneto-chiral scan (``macros_other_scans.py``) steps a second
        # positioner -- the magnet current -- inside the scanned one, and this
        # stream holds one XAS/XMCD pair per step. Drawn as a single curve it
        # runs back and forth across the plot; split on this field it is one
        # curve per step, which is what the scan measured.
        "split": "dichro_positioner2",
        # On a mesh scan the same two positioner fields are the raster's own
        # axes, outermost first -- whatever the motors behind them are called.
        "grid_axes": ("dichro_positioner1", "dichro_positioner2"),
    }
}


# The two ways the same four contrasts are measured here. A dichro scan steps
# the retarder against the magnet and gives four groups per energy; a lock-in
# scan has the retarder oscillating, so the helicity difference arrives
# ready-made on the AC channel and only the field is stepped -- two groups.
# "lockin_field", the third mode xmucd_reduce.py knows about, is deliberately
# absent: no scan here is one, and the two lock-in modes differ only in which
# of XMuCD and XNCD comes off the DC pair, with nothing in the file to say
# which. Guessing it would swap two panels in silence.
MODE_DICHRO = "dichro"
MODE_LOCKIN_POL = "lockin_pol"


# The hints value that says a scan locked in -- qxscan_current_pr(lockin=True)
# writes it. Read only in the positive direction; see reduce_channels.
LOCKIN_HINT = "lockin"
# The three columns the reduction groups by. Named rather than discovered:
# they are the beamline's own devices, and the same names process_data.py
# works from.
ENERGY_FIELD = "energy"
PR_FIELD = "pr2_pzt_localdc"
MAGNET_FIELD = "bmag_kepco_current"
REDUCE_FIELDS = (ENERGY_FIELD, PR_FIELD, MAGNET_FIELD)
# The lock-in scaler's own channels, named by the scaler and so without a
# device prefix. The difference the lock-in measured is LockAC - LockACoff;
# LockDC is the ordinary absorption alongside it.
DC_FIELD = "LockDC"
AC_FIELD = "LockAC"
ACOFF_FIELD = "LockACoff"
LOCKIN_FIELDS = (DC_FIELD, AC_FIELD, ACOFF_FIELD)


HDF_SUFFIXES = (".hdf", ".h5", ".hdf5")


def list_hdf_files(directory: Path) -> list[Path]:
    """Return the HDF5 files directly inside *directory*, sorted by name.

    For a folder of runs registered from the database, those runs; live
    runs (see :func:`register_live_run`) are listed with either.
    """
    registered = database_files(directory)
    if registered is not None:
        return registered
    return with_live_files(
        directory,
        sorted(
            p
            for p in Path(directory).iterdir()
            if p.is_file() and p.suffix.lower() in HDF_SUFFIXES
        ),
    )


def _is_time_like(name: str) -> bool:
    return "time" in name.lower() or name == EPOCH_FIELD


def scan_streams(path: Path) -> list[str]:
    """The streams of *path* that can be plotted as curves, ``primary`` first.

    Everything the writer put under ``streams`` that holds at least one
    value-bearing field, less the ones that are not curves at all
    (:data:`NON_PLOT_STREAMS`). A dichro scan adds :data:`DICHRO_STREAM`.
    """
    try:
        with open_master(path) as f:
            group = f.get(STREAMS_PATH)
            if group is None:
                return []
            names = [
                name
                for name in group.keys()
                if name not in NON_PLOT_STREAMS
                and isinstance(group[name], h5py.Group)
                and any(
                    isinstance(field, h5py.Group) and "value" in field
                    for field in group[name].values()
                )
            ]
    except OSError:
        return []
    # primary is the raw scan and the one every file has, so it leads.
    return sorted(names, key=lambda name: (name != PRIMARY_STREAM, name))


def stream_fields(path: Path, stream: str) -> list[str]:
    """Field names under *stream* that carry a ``value`` dataset.

    h5py iterates group keys in name order (no ``track_order`` here), so this
    is also the order ``default_x_field`` treats as "last".
    """
    try:
        with open_master(path) as f:
            group = f.get(f"{STREAMS_PATH}/{stream}")
            if group is None:
                return []
            names = [
                name
                for name in group.keys()
                if isinstance(group[name], h5py.Group)
                and "value" in group[name]
            ]
            if _epoch_source(group) is not None:
                names.append(EPOCH_FIELD)
            return names
    except OSError:
        return []


def _epoch_source(group) -> str | None:
    """The field whose EPOCH stands for the scan's clock.

    Every field records its own EPOCH and they disagree by a few seconds --
    each device is stamped when it was read -- so one has to be picked. The
    first in the group's (alphabetical) order is used, consistently, rather
    than silently mixing time bases between axes.
    """
    for name in group.keys():
        item = group[name]
        if isinstance(item, h5py.Group) and "EPOCH" in item:
            return name
    return None


def default_x_field(fields: list[str]) -> str | None:
    """The last field, skipping trailing time-like ones (e.g. ``scaler_time``).

    Only a fallback: :func:`scan_x_field` asks the scan what it moved.
    """
    for name in reversed(fields):
        if not _is_time_like(name):
            return name
    return fields[-1] if fields else None


def _resolve_hint_field(name: str, fields: list[str]) -> str | None:
    """The recorded field a hinted name stands for, or ``None`` for none.

    A motor is hinted under its own name but may only have been written as a
    setpoint, so the readback is preferred and the setpoint accepted after it.
    ``time`` is Bluesky's pseudo-axis for a plan that moved nothing; here that
    is the synthesized :data:`EPOCH_FIELD`.
    """
    if not name:
        return None
    if name == "time":
        return EPOCH_FIELD if EPOCH_FIELD in fields else None
    for candidate in (name, f"{name}_user_setpoint", f"{name}_setpoint"):
        if candidate in fields:
            return candidate
    return None


def stream_default_fields(
    stream: str, key: str, fields: list[str]
) -> list[str]:
    """A stream's own default ``x``/``y``/``norm``/``right`` fields that *fields* holds.

    Empty for a stream with no entry in :data:`STREAM_DEFAULTS`, which is every
    stream whose contents the scan's ``hints`` already describe.
    """
    wanted = STREAM_DEFAULTS.get(stream, {}).get(key, ())
    return [name for name in wanted if name in fields]


def scan_x_field(
    path: Path, fields: list[str], stream: str = PRIMARY_STREAM
) -> str | None:
    """The field to plot against: the axis this scan actually scanned.

    Taken from the scan's own ``hints`` -- ``dimensions`` names the axis of
    each scanned dimension -- and failing that from the ``motors`` metadata,
    rather than guessed from the field ordering. Returns ``None`` when the scan
    names no axis that was recorded. A stream the hints do not describe uses
    its own default instead (see :data:`STREAM_DEFAULTS`).
    """
    if stream in STREAM_DEFAULTS:
        default = stream_default_fields(stream, "x", fields)
        return default[0] if default else None
    info = read_scan_info(path)
    for name in (*info["hints"]["dimensions"], *info["motors"]):
        resolved = _resolve_hint_field(name, fields)
        if resolved is not None:
            return resolved
    return None


def scan_y_fields(
    path: Path, fields: list[str], stream: str = PRIMARY_STREAM
) -> list[str]:
    """The detectors the scan itself nominates to plot, from its ``hints``.

    The hints name the one signal per detector worth looking at --
    ``eiger_stats1_total`` out of the eiger's three dozen columns -- so they,
    rather than nothing, are what the Y ticks start on. Returns an empty list
    when the scan hints at nothing, or at fields it did not record. A stream
    the hints do not describe uses its own defaults -- for a dichro scan, the
    XAS and XMCD it was run to measure.
    """
    if stream in STREAM_DEFAULTS:
        return stream_default_fields(stream, "y", fields)
    chosen: list[str] = []
    for name in read_scan_info(path)["hints"]["detectors"]:
        resolved = _resolve_hint_field(name, fields)
        if resolved is not None and resolved not in chosen:
            chosen.append(resolved)
    return chosen


def default_monitor_field(
    fields: list[str], stream: str = PRIMARY_STREAM
) -> str:
    """What the Norm tick starts on -- nothing, unless the stream asks.

    A scan's ``hints`` nominate a monitor and this deliberately passes it over.
    Normalizing rescales every number on the plot and in the statistics table,
    so a scan opens showing what it recorded, with Norm left a tick away. A
    stream spec may still name one, that being a fact about how the stream was
    computed rather than a guess at intent -- though ``dichro_monitor``, whose
    values are normalized already, names none either, so in practice the
    column now always starts clear.
    """
    if stream in STREAM_DEFAULTS:
        default = stream_default_fields(stream, "norm", fields)
        return default[0] if default else ""
    return ""


def scan_number(path: Path) -> str:
    """The scan number in a file name: ``00008`` from ``tise2_2_00008_master.hdf``.

    The last run of digits wins, so the prefix's own digits (``tise2_2``) are
    ignored and an image file reduces to the same number as its master, whether
    it is named ``pva_tise2_2_00008.h5`` or ``eiger/scan_000310.h5``.
    """
    stem = path.stem
    if stem.endswith("_master"):
        stem = stem[: -len("_master")]
    digits = re.findall(r"\d+", stem)
    return digits[-1] if digits else stem


def file_prefix(path: Path) -> str:
    """The part of a file name in front of the scan number: ``tise2_2``.

    Everything from the scan number onwards is dropped, so the files of one
    series all reduce to the same string.
    """
    stem = path.stem
    if stem.endswith("_master"):
        stem = stem[: -len("_master")]
    digits = list(re.finditer(r"\d+", stem))
    if not digits:
        return stem
    return stem[: digits[-1].start()].rstrip("_-. ") or stem


def scan_tags(paths: list[Path]) -> dict[str, str]:
    """A short name per path, keyed by ``str(path)``: enough to tell them apart.

    The scan number alone normally does it. Where it does not -- two series in
    one directory whose numbers collide, :func:`scan_number` taking the last
    run of digits either way -- every name gains its series. The file listing
    gets away with the bare number because its other six columns disambiguate;
    a bare menu of numbers would not.
    """
    numbers = [scan_number(path) for path in paths]
    if len(set(numbers)) != len(numbers):
        return {
            str(path): f"{file_prefix(path)} {number}"
            for path, number in zip(paths, numbers)
        }
    return {str(path): number for path, number in zip(paths, numbers)}


def _as_text(value) -> str:
    """An h5py scalar -- bytes, numpy scalar or 0-d array -- as plain text."""
    value = np.asarray(value).reshape(-1)
    if value.size == 0:
        return ""
    item = value[0]
    return (
        item.decode(errors="replace") if isinstance(item, bytes) else str(item)
    )


def _meta_text(group, key: str) -> str:
    item = group.get(key)
    return "" if item is None else _as_text(item[()])


def _yaml_items(text: str) -> list[str]:
    """The entries of a simple YAML block sequence (``- name`` per line).

    ``motors`` and ``detectors`` are stored as YAML text (``motors`` even keeps a
    ``!!python/tuple`` tag), so pull the items out directly rather than take a
    PyYAML dependency for two one-line lists.
    """
    return [
        line[2:].strip().strip("'\"")
        for line in text.splitlines()
        if line.startswith("- ")
    ]


def _yaml_block_items(text: str, key: str) -> list[str]:
    """The entries of the block sequence under the top-level ``key:`` of *text*.

    ``hints`` is a small YAML mapping rather than a bare list, so
    :func:`_yaml_items` -- which takes every ``- `` line in the document --
    would mix its sections together. Collect only the lines belonging to one
    key, stopping at the next top-level one.
    """
    items: list[str] = []
    collecting = False
    for line in text.splitlines():
        if not line.strip():
            continue
        if not collecting:
            collecting = line.rstrip() == f"{key}:"
            continue
        if line.startswith("- "):
            items.append(line[2:].strip().strip("'\""))
        elif not line[:1].isspace():
            break  # a new top-level key ends the block
    return items


def _yaml_scalar(text: str, key: str) -> str:
    """The value of a top-level ``key: value`` line in *text*."""
    prefix = f"{key}:"
    for line in text.splitlines():
        if line.startswith(prefix):
            return line[len(prefix) :].strip().strip("'\"")
    return ""


def _hint_dimensions(text: str) -> list[str]:
    """The axes named by the ``dimensions`` hint, outermost first.

    Bluesky hints one ``(fields, stream)`` tuple per scanned dimension, which
    PyYAML writes two or three levels deep with ``!!python/tuple`` tags::

        dimensions:
        - !!python/tuple
          - - bmag_sx
            - bmag_sy
          - primary

    Only the field names are wanted, so the trailing stream name -- the last
    leaf of each tuple -- is dropped. A plan that moved nothing hints the
    pseudo-axis ``time`` (see :func:`_resolve_hint_field`).
    """
    groups: list[list[str]] = []
    collecting = False
    for line in text.splitlines():
        if not line.strip():
            continue
        if not collecting:
            collecting = line.rstrip() == "dimensions:"
            continue
        if line.startswith("- "):
            groups.append([])  # one more (fields, stream) tuple
        elif not line[:1].isspace():
            break  # a new top-level key ends the block
        item = line.strip()
        while item.startswith("- "):
            item = item[2:].strip()
        if item and not item.startswith("!!") and groups:
            groups[-1].append(item.strip("'\""))
    return [name for group in groups for name in group[:-1]]


# Reading this opens the file, and the browser re-reads the whole selection on
# every selection change, so remember it per (path, mtime, size).
# The diffractometer's own reading of where it was pointing, per scan point.
# Older scans do not record it.
HUBER_HKL_FIELDS = ("huber_euler_h", "huber_euler_k", "huber_euler_l")

_SCAN_HKL_CACHE: dict[tuple, tuple | None] = {}
_SCAN_INFO_CACHE: dict[tuple, dict] = {}
_REDUCE_CACHE: dict[tuple, list[str]] = {}
_BASELINE_CACHE: dict[tuple, dict[str, tuple[float, float]]] = {}
_STREAM_STATS_CACHE: dict[tuple, dict[str, tuple[float, float]]] = {}


def scan_hkl(path: Path):
    """Mean and spread of huber_euler_h/k/l over the scan, or None if not recorded.

    The spread matters as much as the mean: on a rocking curve one of the three
    sweeps across the peak while the others hold still, and a bare average
    would read like a fixed position.
    """
    path = Path(path)
    try:
        stat = path.stat()
        key = (str(path), stat.st_mtime, stat.st_size)
    except OSError:
        key = None
    if key is not None and key in _SCAN_HKL_CACHE:
        return _SCAN_HKL_CACHE[key]

    result = None
    if set(HUBER_HKL_FIELDS) <= set(stream_fields(path, "primary")):
        try:
            data = read_stream(path, list(HUBER_HKL_FIELDS))
        except OSError:
            data = {}
        gathered = []
        for name in HUBER_HKL_FIELDS:
            values = np.asarray(data.get(name, ()), dtype=float).ravel()
            values = values[np.isfinite(values)]
            if values.size == 0:
                gathered = []
                break
            gathered.append((float(values.mean()), float(values.std())))
        result = tuple(gathered) if gathered else None
    if key is not None:
        _SCAN_HKL_CACHE[key] = result
    return result


def format_scan_hkl(values, decimals: int = 4) -> str:
    """``H 1.0135  K -0.4926 ± 0.0386  L 7.4840`` for one scan."""
    smallest = 0.5 * 10.0 ** (-decimals)
    parts = []
    for name, (mean, spread) in zip("HKL", values):
        text = f"{name} {mean:.{decimals}f}"
        if spread >= smallest:
            text += f" ± {spread:.{decimals}f}"
        parts.append(text)
    return "   ".join(parts)


def _dwell(seconds: np.ndarray) -> float | None:
    """The counting time per point in *seconds*, as the one number it mostly is.

    The commonest reading, not the first. A scan whose dwell is not the same
    at every point is rare -- 32 of the 1012 scans in the two test
    directories -- and in every one of those it is a stray point or two
    rather than a change of plan: scan 83 reads 0.2 s at 44 of its 45 points
    and 0.0 at the first, scan 172 reads 5.0 at 108 of 109. The first point
    is the one that strays, being the one the scaler was still settling into,
    so reading the dwell off the front reports 0.0 for a scan that counted
    for 0.2 s throughout -- which is what 18 of those 1012 would have done.

    No rounding before counting: the repeated readings are bit-identical in
    all 231 scans here that record one, so the only thing rounding could
    merge is strays, which are outvoted anyway.
    """
    seconds = seconds[np.isfinite(seconds)]
    if seconds.size == 0:
        return None
    values, counts = np.unique(seconds, return_counts=True)
    return float(values[np.argmax(counts)])


def _stream_rows(group) -> int:
    """Rows in a stream, from the shape of its first field: no data read."""
    for name in group:
        item = group[name]
        if isinstance(item, h5py.Group) and "value" in item:
            return int(item["value"].shape[0]) if item["value"].ndim else 1
    return 0


def _recorded_points(f) -> int:
    """How many of the planned points the open master file *f* holds.

    Counted in the plan's own points, so it can stand beside "num_points":
    ``dichro_monitor`` where the scan has it, one row per energy or
    position, since ``primary`` holds two or four of each there (one per
    helicity, and field) -- Kb_comm/NdFeB 218, 861 positions, is 1722 rows
    of primary and 861 of dichro_monitor. Everywhere else, primary's rows.
    A scan stopped before its first point has no primary at all: 0.
    """
    reduced = f.get(f"{STREAMS_PATH}/{DICHRO_STREAM}")
    if reduced is not None:
        return _stream_rows(reduced)
    primary = f.get(PRIMARY_PATH)
    return _stream_rows(primary) if primary is not None else 0


def blank_scan_info(name: str) -> dict:
    """What :func:`read_scan_info` gives before anything is read."""
    return {
        "file": name,
        "is_scan": False,
        "plan": "",
        "points": "",
        "motors": [],
        "shape": [],
        "detectors": [],
        # What the scan says is worth looking at: the axes it scanned, the one
        # signal per detector to plot, and the monitor it counted against.
        # These are field names (``eiger_stats1_total``), unlike ``detectors``
        # above, which names the devices (``eiger``).
        "hints": {
            "dimensions": [],
            "detectors": [],
            "monitor": "",
            "gridding": "",
            "polarization": "",
        },
        "ranges": [],  # (motor, first, last, n)
        "count_time": None,
        "started": "",
        "plan_args": "",
        "uid": "",
        # How many of "points" the file holds -- see _recorded_points.
        "recorded": None,
    }


def fill_scan_info_metadata(info: dict, text) -> None:
    """Fill *info* from a scan's run-start metadata.

    ``text(key)`` gives a metadata value as the master holds it: plain text,
    or YAML for a list or dict. Shared by a master file and a run of the
    database (:mod:`polartools.db_scans`), so both are read alike.
    """
    info["is_scan"] = True
    info["plan"] = text("plan_name")
    info["points"] = text("num_points")
    info["motors"] = _yaml_items(text("motors"))
    # grid_scan records the raster size here; a 1-D plan has none.
    info["shape"] = [
        int(n) for n in _yaml_items(text("shape")) if n.lstrip("-").isdigit()
    ]
    info["detectors"] = _yaml_items(text("detectors"))
    hints = text("hints")
    info["hints"] = {
        "dimensions": _hint_dimensions(hints),
        "detectors": _yaml_block_items(hints, "detectors"),
        # Read because the file says it, but nothing ticks Norm
        # from it -- see :func:`default_monitor_field`.
        "monitor": _yaml_scalar(hints, "monitor"),
        # ``grid_scan`` and its relatives declare their raster
        # here; ``list_grid_scan``, which the magneto-chiral
        # macros use, does not -- see :func:`is_mesh_scan`.
        "gridding": _yaml_scalar(hints, "gridding"),
        # ``lockin``, ``dichro`` or ``fixed``. Only the first is
        # acted on -- see :func:`reduce_mode`.
        "polarization": _yaml_scalar(hints, "polarization"),
    }
    info["plan_args"] = text("plan_args")
    info["uid"] = text("run_start_uid")


def dwell_time(seconds) -> float | None:
    """The dwell per point from a scaler clock's readings (see ``_dwell``)."""
    return _dwell(np.asarray(seconds, dtype=float).ravel())


def read_scan_info(path: Path) -> dict:
    """What the scan was: plan, points, motors and the range they covered.

    The motor names come from the ``motors`` metadata, and each one's actual
    travel is read back from its own field in the primary stream -- the
    requested range in ``plan_args`` is not necessarily what the motor did.
    """
    path = Path(path)
    run = database_run(path)
    if run is not None:
        # From the run's documents: the listing builds nothing.
        return run.scan_info()
    try:
        stat = path.stat()
        key = (str(path), stat.st_mtime, stat.st_size)
    except OSError:
        key = None
    if key is not None and key in _SCAN_INFO_CACHE:
        return _SCAN_INFO_CACHE[key]

    info = blank_scan_info(path.name)
    try:
        with h5py.File(path, "r") as f:
            meta = f.get(METADATA_PATH)
            if meta is not None:
                fill_scan_info_metadata(info, lambda key: _meta_text(meta, key))

            if info["is_scan"]:
                info["recorded"] = _recorded_points(f)
            primary = f.get(PRIMARY_PATH)
            if primary is not None:
                for motor in info["motors"]:
                    sub = primary.get(motor)
                    if sub is None or "value" not in sub:
                        continue
                    values = np.asarray(sub["value"][()], dtype=float).ravel()
                    if values.size:
                        info["ranges"].append(
                            (
                                motor,
                                float(values[0]),
                                float(values[-1]),
                                int(values.size),
                            )
                        )
                # The dwell per point, off the scaler's own clock channel.
                # That channel is named for the scaler it belongs to --
                # scaler1_time and scaler2_time here -- and never plainly
                # "scaler_time", which is what this used to look for and why
                # the column stood empty on all 232 scans in the test
                # directory and all 779 in lineup. Lowest-numbered wins: the
                # two carry the same dwell, differing only on the stray
                # points _dwell outvotes, in 12 of 231 scans.
                #
                # Not the "Time1" channel beside it, which is the same dwell
                # counted in ticks of the scaler's 10 MHz clock: 5e7 where
                # scaler1_time reads 5. Seconds are what the column asks for.
                clocks = sorted(
                    name
                    for name in primary
                    if name.startswith("scaler") and name.endswith("_time")
                )
                if clocks and "value" in primary[clocks[0]]:
                    info["count_time"] = _dwell(
                        np.asarray(
                            primary[clocks[0]]["value"][()], dtype=float
                        ).ravel()
                    )
                for name in primary:
                    field = primary[name]
                    stamp = (
                        field.get("time")
                        if isinstance(field, h5py.Group)
                        else None
                    )
                    if stamp is not None and "start_time_iso" in stamp.attrs:
                        info["started"] = _as_text(
                            stamp.attrs["start_time_iso"]
                        )[:19]
                        break
    except OSError:
        # A file still being written, or not HDF5 at all, contributes no
        # timestamp. The listing shows the row with blank cells rather than
        # dropping the scan, which is the documented behaviour.
        pass

    if key is not None:
        _SCAN_INFO_CACHE[key] = info
    return info


def _grid_axis_candidates(available: list[str], motor: str) -> list[str]:
    """Fields that could supply this motor's grid axis, best first.

    The readback comes first, because it is where the motor actually was. It is
    only usable when every row repeats its coordinates exactly, which a readback
    that wanders by a few counts will not; the ``*_user_setpoint`` companion
    holds the demanded value and always does. :func:`read_grid` tries them in
    this order and keeps the first that reconstructs a raster.
    """
    names = (motor, f"{motor}_user_setpoint", f"{motor}_setpoint")
    return [name for name in names if name in available]


def inner_axis_fields(path: Path, stream: str) -> list[tuple[str, str, str]]:
    """The scan's inner mesh axes, as ``(motor, readback, setpoint)`` each.

    The axes a scan steps inside its outermost one: for a magneto-chiral scan
    the magnet current, for a fixed-polarization one the polarization as well.
    They are what the stream has to be cut along to get a curve per setting
    rather than one running back and forth, and the scan names them itself.

    Both fields are wanted because they answer different questions. The
    readback says where the positioner actually sat, which is what a curve is
    labelled with; the setpoint says where it was *told* to sit, which is the
    only one of the two that can be trusted to repeat exactly -- see
    :func:`confirms_period`.

    Returns ``[]`` unless every axis yields both, which is what keeps a
    reduced stream on the split its own spec names: ``dichro_monitor`` calls
    these fields ``dichro_positioner1`` and ``2``, so no motor name reaches
    them.
    """
    info = read_scan_info(path)
    shape = info["shape"]
    axes = list(info["hints"]["dimensions"]) or list(info["motors"])
    # An ordinary scan lists its count-time signals among its motors, so the
    # names alone would suggest a raster where there is none. The declared
    # shape is what says how many axes were really stepped, and one that does
    # not account for every name means the names cannot be trusted either.
    if len(shape) < 2 or len(axes) != len(shape):
        return []
    available = stream_fields(path, stream)
    resolved = []
    for motor in axes[1:]:
        names = _grid_axis_candidates(available, motor)
        setpoints = [name for name in names if name != motor]
        if not names or not setpoints:
            return []
        resolved.append((motor, names[0], setpoints[0]))
    return resolved


def confirms_period(columns: list[np.ndarray], steps: int) -> bool:
    """Whether *columns* really do hold one value per step of the raster.

    A scan's declared shape says how many points make up one row of its mesh,
    but it does not always describe every repeat the stream holds: a dichro
    scan measures each mesh point at two polarizations, so its ``primary``
    carries twice the rows the shape accounts for and splitting on the
    declared count would put both polarizations in one curve. Asking the data
    whether the period holds is what tells the two apart, and it costs a scan
    that does step a plain raster nothing.

    Setpoints rather than readbacks: a readback is mid-ramp on the rows a
    supply spent reaching its setting, so it is unequal to itself within a
    step by amounts far past any sensible tolerance -- the magnet in scan 96
    reads 2 A either side of a step that is in fact one setting.
    """
    for column in columns:
        read_something = False
        for step in range(steps):
            sample = column[step::steps]
            sample = sample[np.isfinite(sample)]
            if not sample.size:
                continue
            read_something = True
            if len(np.unique(sample)) != 1:
                return False
        # A column that was never written holds nothing to confirm the period
        # against, which is not the same as confirming it.
        if not read_something:
            return False
    return True


def is_mesh_scan(path: Path) -> bool:
    """Whether the scan declares itself a rectilinear mesh.

    ``grid_scan`` and its relatives write ``gridding: rectilinear`` into their
    hints; ``list_grid_scan``, which the magneto-chiral macros use to cycle a
    magnet current inside the scanned axis, does not. Both plans leave two
    positioners in the reduced dichro stream, so this is what says whether its
    inner axis is a coordinate to raster over or a handful of settings to draw
    a curve each for.
    """
    return read_scan_info(path)["hints"].get("gridding") == "rectilinear"


def has_dichro_stream(path: Path) -> bool:
    """True when the scan carries a dichro_monitor stream with XAS and XMCD.

    Written by the beamline when the retarder was stepped: four points of
    primary (two helicities, two field directions) reduce to one XAS and one
    XMCD per energy, and the writer puts both into this stream. The 1D
    reducer here needs the retarder *and* the magnet column to run; where
    the magnet was held still the four-quadrant reduction cannot (one
    quadrant missing), yet the file already has the result the user came
    for, so this flag lets the viewer open on the panels anyway.
    """
    fields = stream_fields(path, DICHRO_STREAM)
    return "dichro_xas" in fields and "dichro_xmcd" in fields


def scan_kind(path: Path, fields: list[str], stream: str) -> tuple:
    """The stream, its columns, and what the scan's hints make of X, Y and Norm.

    This is what says whether two scans are the same kind of measurement, and
    so whether ticks made on one still describe the other -- see
    :meth:`HdfViewer._refresh_field_lists`. Two scans are the same kind when
    the same columns are on offer and the scans ask for the same three of
    them: the ticks stand until the scan on screen says something different
    from the one before it.

    Drawing the line here rather than at the plan keeps both halves honest.
    Scans 353 and 232 in the lineup directory are both ``rel_grid_scan`` over
    ``huber_euler_z`` recording the same columns, so a plan-and-motors rule
    would call them one kind -- but 232 asks for the Eiger's third ROI and
    353 for its second, and inheriting the third there would quietly draw the
    wrong map. Conversely a scan repeated over a narrower range asks for
    exactly what the one before it did, and re-reading the hints there would
    undo a correction just made by hand.

    The last four elements are the seed itself, so a caller that is about to
    seed from hints can unpack them rather than compute them twice.
    """
    return (
        stream,
        tuple(fields),
        scan_x_field(path, fields, stream) or default_x_field(fields) or "",
        tuple(scan_y_fields(path, fields, stream)),
        default_monitor_field(fields, stream),
    )


def reduce_mode(path: Path) -> str:
    """Which of the two reductions a scan asks for.

    :data:`MODE_LOCKIN_POL` where the scan's ``polarization`` hint reads
    ``lockin``, :data:`MODE_DICHRO` for everything else. The hint is read in
    that one direction only: ``lockin`` is written by the macro that turns the
    lock-in on and means it, while ``fixed`` -- which is what the great
    majority of scans say, every plain ``lup`` among them -- means nothing at
    all. So a positive reading switches modes and a negative one decides
    nothing, which is what :func:`reduce_channels` goes on to do with columns.
    """
    return (
        MODE_LOCKIN_POL
        if read_scan_info(path)["hints"]["polarization"] == LOCKIN_HINT
        else MODE_DICHRO
    )


def reduce_channels(path: Path) -> list[str]:
    """The channels a four-contrast reduction can run on, or ``[]`` for none.

    What is asked of ``primary`` depends on :func:`reduce_mode`. A dichro scan
    must record every one of :data:`REDUCE_FIELDS`, the columns deciding it
    rather than the hint -- see there for why the hint cannot refuse. A
    lock-in scan must record the energy and all of :data:`LOCKIN_FIELDS`, and
    neither of the other two: the retarder is oscillating rather than stepped,
    so it is never read per point, and the field is commonly stepped between
    two files rather than inside one -- scans 235 and 236 are one measurement
    at +30.02 A and -29.96 A. Where it is missing here it is taken from the
    baseline instead, so asking for it would turn away the usual case.

    Neither mode goes on the plan name, every reducible scan here being a
    ``list_grid_scan`` along with fifty that are not.

    Always ``primary``, whatever the Stream box shows. A reduced stream holds
    a quarter of the points with the quadrants already averaged away, so there
    is nothing left there to reduce -- yet scan 98 opens on ``dichro_monitor``
    and is one of the scans this was written for. Gating on the stream on
    screen would have hidden the button on exactly that scan.

    Everything but the synthesized ``EPOCH`` is offered, since which channel
    was the detector is the user's to say and the hints get it wrong often
    enough to matter -- see :func:`reduce_defaults`.

    :meth:`HdfViewer._update_plot` asks on every redraw and the answer opens
    the file, so it is remembered per (path, mtime, size) as
    :func:`read_scan_info` is.
    """
    path = Path(path)
    try:
        stat = path.stat()
        key = (str(path), stat.st_mtime, stat.st_size)
    except OSError:
        key = None
    if key is not None and key in _REDUCE_CACHE:
        return _REDUCE_CACHE[key]

    fields = stream_fields(path, PRIMARY_STREAM)
    present = set(fields)
    # A pol-stepped mesh (dichro map) does not record the energy or the
    # magnet because it steps neither -- the retarder is all that moves per
    # cell -- so the four-column requirement cannot stand. It is reducible
    # all the same, into one XAS and one XMCD map per selection; see
    # :func:`read_dichro_grid`.
    enough = (
        ENERGY_FIELD in present and set(LOCKIN_FIELDS) <= present
        if reduce_mode(path) == MODE_LOCKIN_POL
        else (
            set(REDUCE_FIELDS) <= present
            or (
                PR_FIELD in present
                and is_mesh_scan(path)
                and len(read_scan_info(path)["motors"]) == 2
            )
        )
    )
    channels = (
        [name for name in fields if name != EPOCH_FIELD] if enough else []
    )
    if key is not None:
        _REDUCE_CACHE[key] = channels
    return channels


def split_axes(
    path: Path, stream: str
) -> tuple[list[str], list[str], list[str]]:
    """What this stream splits into curves: axis names, values, setpoints.

    Two shapes of scan arrive here. A magneto-chiral scan is reduced by the
    writer into a stream that names its own split field, and the scan's own
    motor list supplies the name to label it with. A fixed-polarization scan
    has no reduced stream at all -- it steps its positioners in ``primary``
    itself -- so the axes come from the raster the scan declares, which is the
    only reason a setpoint column is wanted as well: see
    :func:`confirms_period`.

    Empty lists where there is nothing to split along, a mesh among them: its
    inner axis sweeps a coordinate, and cutting it into one curve per position
    would give fifty of them.
    """
    if is_mesh_scan(path):
        return [], [], []
    spec = STREAM_DEFAULTS.get(stream, {})
    if spec.get("split"):
        # The stream calls it dichro_positioner2; the scan knows its name.
        motors = read_scan_info(path)["motors"]
        return [motors[-1] if motors else spec["split"]], [spec["split"]], []
    axes = inner_axis_fields(path, stream)
    return (
        [motor for motor, _value, _setpoint in axes],
        [value for _motor, value, _setpoint in axes],
        [setpoint for _motor, _value, setpoint in axes],
    )


def read_stream(
    path: Path, fields: list[str], stream: str = PRIMARY_STREAM
) -> dict[str, np.ndarray]:
    """Read the ``value`` array of each of *fields* from one stream.

    Fields the stream does not hold are left out of the result rather than
    raising, so a selection spanning files that do not all record the same
    thing -- or all the same streams -- still plots what it can. Text fields
    (``*_full_file_name``, ``aps_status_*``) are left out the same way: they
    have no number to plot, and casting them raised.
    """
    out: dict[str, np.ndarray] = {}
    with open_master(path) as f:
        group = f.get(f"{STREAMS_PATH}/{stream}")
        if group is None:
            return out
        epoch_source = _epoch_source(group)
        for name in fields:
            if name == EPOCH_FIELD:
                if epoch_source is not None:
                    out[name] = np.asarray(
                        group[epoch_source]["EPOCH"][()], dtype=float
                    )
                continue
            item = group.get(name)
            if item is not None and "value" in item:
                value = item["value"]
                if value.dtype.kind in "biuf":
                    out[name] = np.asarray(value[()], dtype=float)
    return out


def mesh_step_count(path: Path, points: int) -> int:
    """How many of a stream's points belong to one row of the scan's mesh.

    A ``grid_scan`` records its raster size in the metadata, innermost axis
    last, and the reduced stream of a magneto-chiral scan holds exactly that
    mesh -- one point per (outer position, inner step). Returns ``1`` for
    anything that is not a mesh of more than one row, which is everything
    there is nothing to split.

    Every axis inside the outermost counts, not just the last: a scan that
    steps a polarization and cycles a magnet current within it comes round to
    its starting setting only after the product of the two.
    """
    shape = read_scan_info(path)["shape"]
    if len(shape) < 2:
        return 1
    steps = int(np.prod(shape[1:]))
    return steps if 1 < steps < points else 1


def _scalarize(value: np.ndarray):
    """Return a plain float for a numeric size-1 array, else a short text summary.

    Some baseline fields are waveform-valued (e.g. a UB matrix or a
    pixel-center pair) rather than scalar, so ``value_start``/``value_end``
    are not always convertible with a bare ``float()``. Others are size-1
    but string-valued (e.g. a motor direction like ``b"y-"``), which
    ``float()`` also rejects.
    """
    value = np.asarray(value)
    if value.size == 1:
        item = value.reshape(-1)[0]
        if isinstance(item, bytes):
            return item.decode(errors="replace")
        try:
            return float(item)
        except (TypeError, ValueError):
            return str(item)
    return f"array{value.shape}: {np.array2string(value, precision=4, threshold=6)}"


def read_baseline(path: Path) -> dict[str, tuple[object, object]]:
    """Return ``{field: (before, after)}`` from the baseline stream.

    ``before``/``after`` are ``float`` for a scalar field, or a text summary
    for an array-valued one (see :func:`_scalarize`).
    """
    out: dict[str, tuple[object, object]] = {}
    with open_master(path) as f:
        group = f.get(BASELINE_PATH)
        if group is None:
            return out
        for name in group.keys():
            sub = group[name]
            if not isinstance(sub, h5py.Group):
                continue
            if "value_start" in sub and "value_end" in sub:
                before = _scalarize(sub["value_start"][()])
                after = _scalarize(sub["value_end"][()])
            elif (
                "value" in sub
                and sub["value"].shape
                and sub["value"].shape[0] >= 2
            ):
                value = np.asarray(sub["value"][()])
                before, after = _scalarize(value[0]), _scalarize(value[-1])
            else:
                continue
            out[name] = (before, after)
    return out


class _MetadataLoader(yaml.SafeLoader):
    """A safe YAML loader for the dicts the writer dumps into the metadata.

    Run-start values that are dicts or lists are stored as PyYAML text, and
    that text carries the Python tags the default dumper writes --
    ``!!python/tuple``, numpy arrays and scalars pickled as
    ``!!python/object/apply`` with their bytes in ``!!binary``, and
    ``!!python/name`` references. ``yaml.safe_load`` refuses every one of
    them, and the full loader would import and call whatever the tag names.
    This one builds nothing but plain containers: numpy arrays, scalars and
    dtypes are rebuilt from their bytes, and any other Python tag is read as
    the mapping, list or text underneath it, so the parse does not fail on a
    tag it has not met.
    """


def _metadata_plain(loader, node):
    if isinstance(node, yaml.MappingNode):
        return loader.construct_mapping(node, deep=True)
    if isinstance(node, yaml.SequenceNode):
        return loader.construct_sequence(node, deep=True)
    return loader.construct_scalar(node)


def _metadata_numpy_dtype(args, state):
    dtype = np.dtype(args[0])
    order = state[1] if state and len(state) > 1 else None
    return dtype.newbyteorder(order) if order in ("<", ">") else dtype


def _metadata_apply(loader, suffix, node):
    """``!!python/object/apply:<callable>``, rebuilt only for numpy's own."""
    plain = _metadata_plain(loader, node)
    if isinstance(plain, dict):
        args, state = plain.get("args", []), plain.get("state")
    else:
        args, state = plain, None
    try:
        if suffix == "numpy.dtype":
            return _metadata_numpy_dtype(args, state)
        if suffix.endswith("multiarray.scalar"):
            dtype, raw = args[0], args[1]
            return np.frombuffer(raw, dtype=dtype)[0]
        if suffix.endswith("multiarray._reconstruct"):
            # state is (version, shape, dtype, is_fortran, raw bytes).
            _, shape, dtype, fortran, raw = state
            order = "F" if fortran else "C"
            return np.frombuffer(raw, dtype=dtype).reshape(shape, order=order)
    except (TypeError, ValueError, IndexError, KeyError):
        # A payload numpy cannot rebuild is shown as its plain YAML instead.
        return plain
    return plain


_MetadataLoader.add_constructor(
    "tag:yaml.org,2002:python/tuple",
    lambda loader, node: loader.construct_sequence(node, deep=True),
)
_MetadataLoader.add_multi_constructor(
    "tag:yaml.org,2002:python/object/apply:", _metadata_apply
)
_MetadataLoader.add_multi_constructor(
    "tag:yaml.org,2002:python/",
    lambda loader, suffix, node: _metadata_plain(loader, node),
)


def _metadata_text(value) -> str:
    """One metadata leaf as the line of text the metadata window shows."""
    if isinstance(value, np.ndarray):
        if value.size == 1:
            return str(value.reshape(-1)[0])
        summary = np.array2string(value, precision=6, threshold=6)
        return f"array{value.shape}: {' '.join(summary.split())}"
    if isinstance(value, bytes):
        return f"<{len(value)} bytes>"
    if isinstance(value, np.generic):
        return str(value.item())
    return str(value)


def read_metadata(path: Path) -> dict[str, object]:
    """Every run-start metadata key of *path*, sorted, as Python values.

    A text value marked ``text_format: yaml`` was a dict or list when it was
    written and is parsed back into one (see :class:`_MetadataLoader`);
    should that fail the raw text is kept. Numbers come back as numbers and
    other text as text. A file without the metadata group gives ``{}``.
    """
    out: dict[str, object] = {}
    with open_master(path) as f:
        group = f.get(METADATA_PATH)
        if group is None:
            return out
        for name in sorted(group.keys()):
            item = group[name]
            if not isinstance(item, h5py.Dataset):
                continue
            raw = item[()]
            value = np.asarray(raw)
            if value.dtype.kind in "OSU":
                text = _as_text(raw)
                if item.attrs.get("text_format") == "yaml":
                    try:
                        out[name] = yaml.load(text, Loader=_MetadataLoader)
                    except yaml.YAMLError:
                        out[name] = text
                else:
                    out[name] = text
            elif value.size == 1:
                out[name] = value.reshape(-1)[0].item()
            else:
                out[name] = value
    return out


def _baseline_numbers(path: Path) -> dict[str, tuple[float, float]]:
    """Every numeric baseline field of *path*, as its before/after pair.

    Numeric fields only: a baseline holds motor directions and UB matrices
    alongside the readbacks, and :func:`_scalarize` hands those back as text.
    A field the scan did not record, or recorded as text, is left out rather
    than filled in, so a caller can tell "not measured" from a value.

    Remembered per (path, mtime, size) the way :func:`reduce_channels` is,
    and the whole baseline at once rather than the fields asked for:
    :func:`read_baseline` reads all 322 of them whatever is wanted, three
    callers here want three different handfuls, and every redraw asks again
    for every selected scan. Keying on the field list too would open each
    file three times over for one answer. ``OSError`` gives ``{}``, which
    leaves the scan ungroupable rather than taking the window down.

    Both ends are kept rather than averaged away because the gap between
    them is the only noise estimate one scan carries on its own, which is
    what :func:`baseline_trend_fields` ranks by.
    """
    path = Path(path)
    try:
        stat = path.stat()
        key = (str(path), stat.st_mtime, stat.st_size)
    except OSError:
        key = None
    if key is not None and key in _BASELINE_CACHE:
        return _BASELINE_CACHE[key]
    try:
        baseline = read_baseline(path)
    except OSError:
        baseline = {}
    numbers: dict[str, tuple[float, float]] = {}
    for name, pair in baseline.items():
        try:
            numbers[name] = (float(pair[0]), float(pair[1]))
        except (TypeError, ValueError):
            continue
    if key is not None:
        _BASELINE_CACHE[key] = numbers
    return numbers


def stream_statistics(
    path: Path, stream: str = PRIMARY_STREAM
) -> dict[str, tuple[float, float]]:
    """Mean and spread (max - min) of every 1-D numeric field of *stream*.

    What a scan says about each of its fields as a whole: where it sat, and
    how far it moved while the scan ran -- the stream's answer to the
    before/after pair :func:`_baseline_numbers` keeps, and ranked the same
    way by :func:`polartools.scan_analysis.series_parameters`. Only 1-D
    numeric ``value`` datasets are read, by shape before contents, so an
    area detector's frames are never loaded. Fields with no finite value
    are left out. Remembered per (path, mtime, size, stream); ``OSError``
    gives ``{}``.
    """
    path = Path(path)
    try:
        stat = path.stat()
        key = (str(path), stat.st_mtime, stat.st_size, stream)
    except OSError:
        key = None
    if key is not None and key in _STREAM_STATS_CACHE:
        return _STREAM_STATS_CACHE[key]
    stats: dict[str, tuple[float, float]] = {}
    try:
        with open_master(path) as f:
            group = f.get(f"{STREAMS_PATH}/{stream}")
            for name in group.keys() if group is not None else ():
                item = group[name]
                if not isinstance(item, h5py.Group) or "value" not in item:
                    continue
                value = item["value"]
                if value.ndim != 1 or value.dtype.kind not in "biuf":
                    continue
                data = np.asarray(value[()], dtype=float)
                data = data[np.isfinite(data)]
                if data.size:
                    stats[name] = (
                        float(data.mean()),
                        float(data.max() - data.min()),
                    )
    except OSError:
        stats = {}
    if key is not None:
        _STREAM_STATS_CACHE[key] = stats
    return stats


def baseline_values(path: Path, fields: tuple[str, ...]) -> dict[str, float]:
    """The mean of each named baseline field's before and after reading.

    The mean of the two because they are one quantity read twice, before and
    after; the sample does not move during a scan and the cryostat drifts
    under a kelvin, so the midpoint is the setting better than either end.

    Numeric fields only, and a field the scan did not record is left out
    rather than filled in -- :func:`_baseline_numbers` does the reading and
    the remembering, and says why. For a field that is moved *during* the
    scan the mean is neither setting;
    :func:`polartools.dichro_maps.baseline_value` reads the before value
    alone for that reason.
    """
    numbers = _baseline_numbers(path)
    return {
        name: (numbers[name][0] + numbers[name][1]) / 2.0
        for name in fields
        if name in numbers
    }


IMAGE_DATA_PATH = "entry/data/data"


PVA_STREAMING_PATH = "entry/instrument/bluesky/metadata/pva_streaming"
DETECTORS_FILE_PATH = (
    "entry/instrument/bluesky/metadata/detectors_file_relative_path"
)
# Both writers record their file in a "name: value" block. The pvapy consumer
# labels its line "file_name"; an areaDetector writer labels each line with the
# detector's own name, so there the first line simply wins.
#
# Only the relative form of the areaDetector path is read, never the
# detectors_file_full_path beside it. An absolute path does not merely fail
# after the data is copied elsewhere -- while the original mount is still
# visible it succeeds, quietly opening the original file instead of the copy
# that was clicked. A relative path can reach anywhere the full one can,
# including out of the tree via "..", so it gives up nothing.
RECORDED_IMAGE_SOURCES = (
    (PVA_STREAMING_PATH, "file_name"),
    (DETECTORS_FILE_PATH, None),
)


# -- Locating the image file ------------------------------------------------


def _decode(value) -> str:
    """Return *value* -- an h5py scalar that may be bytes or a 0-d array -- as text."""
    value = np.asarray(value).reshape(-1)
    if value.size == 0:
        return ""
    item = value[0]
    if isinstance(item, bytes):
        return item.decode(errors="replace")
    return str(item)


def _block_value(text: str, key: str | None) -> str | None:
    """The value *key* carries in a ``name: value`` block, or the first line's.

    Hand-parsed, because neither viewer depends on PyYAML for the handful of
    metadata blocks it reads. An empty value counts as no value: a scan that
    wrote no frames records the literal ``{}``, which has no colon at all, but
    a truncated ``eiger:`` would otherwise yield an empty relative path, and
    ``master.parent / ""`` is the master's directory rather than a file.
    """
    for line in text.splitlines():
        name, sep, value = line.partition(":")
        if not sep:
            continue
        if key is not None and name.strip() != key:
            continue
        found = value.strip().strip("'\"")
        if found:
            return found
    return None


def _recorded_image_paths(master: Path) -> list[str]:
    """The image-file paths *master* records, in the order worth trying them.

    One open covers both writers' conventions. The browser re-resolves every
    row of the listing whenever the selection changes, and these files sit on
    a beamline mount, so a second open per master is worth avoiding.
    """
    found: list[str] = []
    run = database_run(master)
    if run is not None:
        # From the run's documents, without building its master.
        for path, key in RECORDED_IMAGE_SOURCES:
            value = _block_value(run.metadata_text(path.rsplit("/", 1)[1]), key)
            if value:
                found.append(value)
        return found
    try:
        with h5py.File(master, "r") as f:
            for path, key in RECORDED_IMAGE_SOURCES:
                item = f.get(path)
                if item is None:
                    continue
                value = _block_value(_decode(item[()]), key)
                if value:
                    found.append(value)
    except OSError:
        return []
    return found


def recorded_detector_file(
    master: Path, detector: str | None = None
) -> str | None:
    """The file *master* records for *detector*, exactly as written.

    The one line of the ``detectors_file_relative_path`` block that *detector*
    labels -- ``"vortex"`` picks ``vortex: vortex/scan_000055.h5`` -- or the
    first line's value when *detector* is ``None``.

    Public, and by name rather than by position, for ``spectrum_viewer``: that
    module wants one detector's line out of a master that may list several,
    where :func:`_recorded_image_paths` wants every source in the order worth
    opening and takes the first line when a block is unlabelled. Reaching
    across for :func:`_block_value` and :func:`_decode` instead would make
    their underscores a lie, and hand-parsing the block a second time in
    another file would duplicate exactly the ``{}`` and truncated-``eiger:``
    reasoning those two were written down once to settle.

    What comes back is a *claim*, not a path that exists: see
    :func:`spectrum_path_for_master` for how far it can be trusted.
    """
    run = database_run(master)
    if run is not None:
        text = run.metadata_text(DETECTORS_FILE_PATH.rsplit("/", 1)[1])
        return _block_value(text, detector)
    try:
        with h5py.File(master, "r") as f:
            item = f.get(DETECTORS_FILE_PATH)
            if item is None:
                return None
            return _block_value(_decode(item[()]), detector)
    except OSError:
        return None


def image_path_for_master(master: Path) -> Path | None:
    """The image file belonging to *master*, or ``None`` if none was found.

    Prefers what the writer recorded -- a pvapy sibling, or an areaDetector
    file in a per-detector subdirectory -- and falls back to the ``<master stem
    minus "_master">`` -> ``pva_<stem>.h5`` convention. Everything is resolved
    against the master's own directory, so that a copy of the data opens its
    own frames rather than the originals it was copied from. Where a master
    names several detectors, the first is the one opened.
    """
    master = Path(master)
    candidates: list[Path] = []

    for recorded in _recorded_image_paths(master):
        recorded = Path(recorded)
        # Not just tidiness: pathlib's "/" throws the left side away entirely
        # when the right is absolute, so an absolute value here would silently
        # escape the master's directory and defeat the whole policy above.
        if recorded.is_absolute():
            recorded = Path(recorded.name)
        candidates.append(master.parent / recorded)

    stem = master.stem
    if stem.endswith("_master"):
        stem = stem[: -len("_master")]
    for prefix in ("pva_", "pva"):
        for suffix in (".h5", ".hdf5", ".hdf"):
            candidates.append(master.parent / f"{prefix}{stem}{suffix}")

    for candidate in candidates:
        if candidate.is_file():
            return candidate
    return None


def master_path_for_image(image: Path) -> Path | None:
    """The master file this image file belongs to, beside it or one level up.

    An areaDetector writer puts the frames in a per-detector subdirectory of
    the master's own, so ``<dir>/eiger/scan_000310.h5`` belongs to
    ``<dir>/scan_000310_master.hdf``. The image's own directory is searched
    first, so a pvapy sibling still pairs with the master beside it.

    Looking a level up can in principle pair a stray file with a master that
    merely shares its stem; the time-overlap check in
    :func:`read_scan_channels` is what rejects those.
    """
    image = Path(image)
    stem = image.stem
    for prefix in ("pva_", "pva"):
        if stem.startswith(prefix):
            stem = stem[len(prefix) :]
            break
    for directory in (image.parent, image.parent.parent):
        for suffix in (".hdf", ".hdf5", ".h5"):
            candidate = directory / f"{stem}_master{suffix}"
            if candidate.is_file():
                return candidate
    return None


def is_image_file(path: Path) -> bool:
    """Whether *path* is itself an image file (i.e. it holds an image stack)."""
    if database_run(path) is not None:
        return False  # a master of the database, never an image file
    try:
        with h5py.File(path, "r") as f:
            return isinstance(f.get(IMAGE_DATA_PATH), h5py.Dataset)
    except OSError:
        return False


# Resolution opens the file to read its metadata, and the browser re-resolves
# the whole selection on every selection change, so remember the answer per
# (path, mtime, size) -- cheap locally, but worth it over a beamline mount.
_IMAGE_RESOLVE_CACHE: dict[tuple, "Path | None"] = {}


def resolve_image_file(path: Path) -> Path | None:
    """The image file to open for *path*, which may be a master or an image file.

    Selecting an image file directly in the file list is the obvious way to ask
    for it, so that opens itself rather than hunting for a partner.
    """
    path = Path(path)
    try:
        stat = path.stat()
        key = (str(path), stat.st_mtime, stat.st_size)
    except OSError:
        key = None
    if key is not None and key in _IMAGE_RESOLVE_CACHE:
        return _IMAGE_RESOLVE_CACHE[key]

    resolved = image_path_for_master(path)
    if resolved is None and is_image_file(path):
        resolved = path
    if key is not None:
        _IMAGE_RESOLVE_CACHE[key] = resolved
    return resolved


SPECTRUM_DATA_PATH = "entry/data/data"


# The detector subdirectories to look in, which is also the label whose line is
# read out of the master's detectors block. One entry today; a list because the
# next multi-element detector will want its own and nothing else need change.
SPECTRUM_SUBDIRS = ("vortex",)
SPECTRUM_SUFFIXES = (".h5", ".hdf5", ".hdf")


# -- Locating the spectrum file ---------------------------------------------


def spectrum_path_for_master(master: Path) -> Path | None:
    """The spectrum file belonging to *master*, or ``None`` if none was found.

    The ``<master dir>/vortex/<stem minus "_master">.h5`` convention is tried
    first and the path the master records only second -- the reverse of
    :func:`image_path_for_master`, because here the recorded value
    is wrong far more often than it is right (52 of 66 in the 2026-3 run; see
    the module docstring). Everything is resolved against the master's own
    directory either way.

    Two things keep the cost of that second chance off the common case, because
    reading the recorded value means opening the master with h5py and this
    function is asked of every row of the listing. The subdirectory is stat-ed
    first: a run that took no fluorescence at all has no ``vortex/``, so 1254
    TiSe2 masters answer "no spectrum" on one stat each instead of on an open
    each -- 5.9 s of a listing refresh that was being spent to learn nothing.
    And the convention candidates are tested as they are built rather than
    collected first, so the 67 scans that do have a spectrum never open the
    master either. Only a master with a ``vortex/`` beside it and no file of
    the expected name in it is worth asking what it thinks it wrote.

    The stat gate is also the column's definition rather than merely an
    optimisation: "a spectrum in subdirectory ``vortex``" is the question being
    answered, so no ``vortex/``, no tick, whatever the master records.
    """
    master = Path(master)

    stem = master.stem
    if stem.endswith("_master"):
        stem = stem[: -len("_master")]

    present = [d for d in SPECTRUM_SUBDIRS if (master.parent / d).is_dir()]

    for subdir in present:
        for suffix in SPECTRUM_SUFFIXES:
            candidate = master.parent / subdir / f"{stem}{suffix}"
            if candidate.is_file():
                return candidate

    for subdir in present:
        recorded = recorded_detector_file(master, subdir)
        if not recorded:
            continue
        recorded = Path(recorded)
        # pathlib's "/" throws the left side away when the right is absolute,
        # so an absolute value here would escape the master's directory and
        # defeat the policy above -- the same guard, for the same reason, as
        # image_viewer.image_path_for_master.
        if recorded.is_absolute():
            recorded = Path(recorded.name)
        candidate = master.parent / recorded
        if candidate.is_file():
            return candidate
    return None


def is_spectrum_file(path: Path) -> bool:
    """Whether *path* is itself a spectrum file (a 3-D MCA cube).

    This one opens the file, so it is asked only of a file selected directly --
    never of every row of a listing. :func:`resolve_spectrum_file` says why.
    """
    try:
        with h5py.File(path, "r") as f:
            dset = f.get(SPECTRUM_DATA_PATH)
            return isinstance(dset, h5py.Dataset) and dset.ndim == 3
    except OSError:
        return False


# Keyed by (path, mtime, size), like image_viewer's: the browser re-resolves
# the whole selection whenever it changes, and these sit on a beamline mount.
_SPECTRUM_RESOLVE_CACHE: dict[tuple, "Path | None"] = {}


def resolve_spectrum_file(path: Path) -> Path | None:
    """The spectrum file to open for *path*, master or spectrum file.

    Deliberately a ``stat`` and not an open. The browser calls this once per
    row per refresh, and over the real mount opening each candidate to check
    its dataset costs 6.2 ms against 7 us for :meth:`Path.is_file` -- 0.6 s
    added to a listing of 97 scans, and far worse cold over NFS. So the
    column's tick means "the file is there", and whether it holds a cube this
    viewer can read is settled by :class:`SpectrumData`, which raises. That is
    the same division :func:`image_path_for_master` makes, and for
    the same reason.

    A file selected directly is the exception: nothing else would resolve it,
    and there is one of it rather than a listing's worth. A master is never
    that exception, and the test below says so explicitly, because ``.hdf`` is
    one of :data:`SPECTRUM_SUFFIXES` and the masters are ``*_master.hdf``.
    Without the ``_master`` test every master that did not resolve would be
    opened to be asked whether it is itself a cube -- 4.4 ms a row across 1254
    TiSe2 masters, every one of which answers no. It would also be the one way
    this function could put a tick on a row that has no spectrum, since an
    image master with a 3-D ``entry/data/data`` would answer yes.
    """
    path = Path(path)
    try:
        stat = path.stat()
        key = (str(path), stat.st_mtime, stat.st_size)
    except OSError:
        key = None
    if key is not None and key in _SPECTRUM_RESOLVE_CACHE:
        return _SPECTRUM_RESOLVE_CACHE[key]

    resolved = spectrum_path_for_master(path)
    if (
        resolved is None
        and not path.stem.endswith("_master")
        and path.suffix in SPECTRUM_SUFFIXES
        and is_spectrum_file(path)
    ):
        resolved = path
    if key is not None:
        _SPECTRUM_RESOLVE_CACHE[key] = resolved
    return resolved


def master_path_for_spectrum(spectrum: Path) -> Path | None:
    """The master whose scan wrote *spectrum*, one directory up.

    ``<dir>/vortex/scan_000055.h5`` belongs to ``<dir>/scan_000055_master.hdf``.
    Only wanted for the scan point count, so a miss costs nothing but the
    "frames per point" note.
    """
    spectrum = Path(spectrum)
    candidate = spectrum.parent.parent / f"{spectrum.stem}_master.hdf"
    return candidate if candidate.is_file() else None
