"""Reduce scans read from master files: grids, contrasts, averages, fits.

Mesh-scan grids, the four-quadrant (dichro) and lock-in XMCD reductions,
grouping and averaging of repeated scans, curve statistics, the lmfit peak
fits, curve arithmetic, trends and column export. Builds on
:mod:`polartools.master_file` and, for the fits, :mod:`polartools.peak_models`.

This is the analysis the scan viewer (:mod:`polartools.gui.scan_viewer`)
runs, moved out of it unchanged (#135) so that notebooks get the same
numbers. The docstrings still speak of the viewer's behaviour and record the
scan numbers that settled each default.
"""

from __future__ import annotations

import csv
import re
import warnings
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks
from .peak_models import GAUSS_AREA
from .peak_models import LORENTZ_AREA
from .peak_models import Model
from .peak_models import fit_peaks
from .master_file import ACOFF_FIELD
from .master_file import AC_FIELD
from .master_file import DC_FIELD
from .master_file import ENERGY_FIELD
from .master_file import LOCKIN_FIELDS
from .master_file import MAGNET_FIELD
from .master_file import MODE_DICHRO
from .master_file import MODE_LOCKIN_POL
from .master_file import PRIMARY_STREAM
from .master_file import PR_FIELD
from .master_file import REDUCE_FIELDS
from .master_file import STREAM_DEFAULTS
from .master_file import _baseline_numbers
from .master_file import _grid_axis_candidates
from .master_file import baseline_values
from .master_file import is_mesh_scan
from .master_file import read_scan_info
from .master_file import read_stream
from .master_file import reduce_channels
from .master_file import reduce_mode
from .master_file import scan_number
from .master_file import scan_tags
from .master_file import stream_fields
from .master_file import stream_statistics


# numpy 2 renamed trapz to trapezoid and removed the old spelling. Nothing
# here pins numpy, so both are still in the field: 1.26 has only trapz and
# 2.x only trapezoid. Bound once, by name, rather than at each call site.
_trapezoid = getattr(np, "trapezoid", None) or np.trapz


# How near two steps' readbacks must sit to count as the same setting when
# "Average repeats" gathers them. Kepco readbacks wander by a few mA, so the
# steps sitting at one field are gathered by value rather than by equality.
# The same 0.03 A as process_data.py and xmucd_reduce.py use on the same
# readback. A scan stepping two positioners must agree on both of them.
SPLIT_ATOL = 0.03
# The four-contrast reduction, transcribed from xmucd_reduce.py rather than
# imported: that module lives in a per-cycle data directory and pulls in
# polartools and pyplot behind it, so a hard-wired path would stop working at
# the next cycle. The arithmetic is checked against it -- see reduce_dichro.
# reduce_lockin departs from it on purpose: its XMCD and XNCD are halved.
#
# Binning tolerances for the three grid axes. The magnet keeps SPLIT_ATOL,
# which is already the 0.03 A those references use on this same readback.
ENERGY_ATOL = 0.0001
PR_ATOL = 0.1
# The panels, in the order they are drawn. "XMuCD" is the magneto-chiral term;
# "XNCD" is field-even and so should sit at the noise floor -- where it does
# not, the polarization average is not cancelling XMCD and XMuCD is
# contaminated, which is what makes it worth a panel of its own.
CONTRASTS = ("xas", "xmcd", "xmucd", "xncd")
CONTRAST_LABELS = {
    "xas": "XAS",
    "xmcd": "XMCD",
    "xmucd": "XMuCD",
    "xncd": "XNCD",
}


# Which raw channel each panel came off, per mode: "DC" for a panel in
# absorption units, "AC" for one in the lock-in's own. The AC difference is
# used exactly as the scaler wrote it -- neither normalized by the monitor nor
# put through the transmission log -- so the two are not comparable in
# magnitude, which is why the panels say which they are.
CONTRAST_SOURCES = {
    MODE_DICHRO: {key: "DC" for key in CONTRASTS},
    MODE_LOCKIN_POL: {
        "xas": "DC",
        "xmucd": "DC",
        "xncd": "AC",
        "xmcd": "AC",
    },
}


TEMPERATURE_FIELD = "temp_336_4idg_loop1"
# How far the cryostat may drift with the scans still one measurement. The
# allowance cannot go below the drift it has to survive, which is 0.91 K
# between 235 and 236 -- a single measurement written to two files.
TEMPERATURE_ATOL = 2.0
# What a lock-in scan is grouped by when its field was stepped between files
# rather than inside one -- see :func:`lockin_groups`, which explains the
# tolerances. Deliberately not the field itself.
GROUP_FIELDS = {
    "bmag_sx": 0.01,
    "bmag_sy": 0.01,
    "bmag_srot": 0.1,
    TEMPERATURE_FIELD: TEMPERATURE_ATOL,
}
# Where the sample sat, for telling repeats of one measurement from a series
# that stepped something between them -- see :func:`scan_groups`. One set per
# endstation, the two in this data sharing no sample stage, and a scan has to
# carry a whole set before it can be grouped at all: a stage nobody listed
# here would otherwise leave every scan standing on it looking alike. The
# tolerances are the measured gaps. A series steps bmag_sy by 0.2 mm (174,
# 175, 176) or huber_euler_chi by 90 deg (741 to 783); repeats hold every one
# of these to four decimals and move only the temperature, by up to 0.9 K.
SAMPLE_STAGES = (
    {"bmag_sx": 0.01, "bmag_sy": 0.01, "bmag_srot": 0.1},
    {
        "huber_euler_x": 0.01,
        "huber_euler_y": 0.01,
        "huber_euler_z": 0.01,
        "huber_euler_chi": 0.05,
        "huber_euler_phi": 0.05,
    },
)
# How far two scans' X may drift apart and still be the same points measured
# twice, as a fraction of one step. Past half a step, point i of one scan is
# nearer point i + 1 of the other and averaging them row by row would smear
# the curve rather than clean it. Every repeat set in this data sits between
# 0.03 and 0.07 of a step; scans 4 and 6 sit at exactly 1.0, sharing a plan,
# a motor, a range and 50 points but stepping them in a different order.
SAME_X_STEPS = 0.5
# What the Detector and Monitor boxes fall back on, best first, when the scan's
# own hints name nothing that works. They are needed more often than not: a
# hint can be wrong in two ways that look identical on an empty plot, and both
# happen here. Scan 96 hints the monitor "Time", which no stream records --
# Time1 and Time2 are what it writes -- and the scans before 33 hint bI0, which
# read a flat zero for that whole run. Seeding from the hints alone leaves 13
# of the 14 reducible scans in the test directory opening on empty panels.
#
# The 4id<x>I0/I1 and eiger/vortex entries are the beamline's modern naming
# (2026 cycles onwards): the ion chambers at the b/g/h stations and the two
# counting detectors the mesh scans use for fluorescence and scattering. Scans
# 753 and 754 of NdFeB_26-1 record no detector hint at all, so the lists
# below are their only guide; without the modern names reduce_defaults falls
# through to channels[0] and picks 4idbI0 twice -- a dead channel over itself.
REDUCE_DETECTORS = (
    "eiger_stats1_total",
    "vortex_total_roi1",
    "vortex_total_roi2",
    "4idbI1",
    "4idgI1",
    "4idhI1",
    "bI1",
    "bI0",
    "gI1",
    "APD",
)
REDUCE_MONITORS = (
    "4idgI0",
    "4idbI0",
    "4idhI0",
    "bI0",
    "gI0",
    "hI0",
    "Time1",
)


# Below this share of its own median the monitor is not dim, it is off: the
# beam was gone for that point. Unlike COLOR_CLIP_PERCENT above this is not a
# starting point to type over, because there is nothing to tune. Over the 988
# scans in both data directories that carry a monitor, the worst live point
# sits at 0.8359 of its scan's median and the best dead one at 0.0208 -- a gap
# of forty, with nothing anywhere inside it. Any value from 0.05 to 0.5 draws
# the same line; this one sits at the dead end of the gap so that a real but
# weakly illuminated point is never taken for a dropout.
BEAM_GONE_FRACTION = 0.05


# Appended after those, and only while "Fit" is ticked, for the same reason.
# "Center"/"FWHM" above are half-max crossings of the data, and "Area"/"Net
# area" are trapezoids over the points drawn; these five come from the
# fitted model and will not agree with either -- see peak_fit.
STATS_FIT_COLUMNS = [
    "Fit center",
    "Fit FWHM",
    "Fit height",
    "Fit area",
    "R2",
]
# Slipped in among those, and only while the shape being fitted has a
# mixing to report -- the pseudo-Voigt and nothing else, see PEAK_MIX.
# Conditional for the reason the area pair is: a column costs table
# height on every scan, and for three shapes of the four this one would
# be blank for ever. It sits beside "Fit FWHM" because the two are the
# halves of one description -- the width says how broad the peak is and
# the mixing says what shape it is -- and because R2 stays last, which
# is where a reader goes looking for it.
STATS_MIX_COLUMN = "Fit eta"
# What "Plot" can trend across a selection, mapped to the key the fit
# returns it under. The display names are the table headings above,
# letter for letter, so the combo and the column it came from say the
# same word. "Fit height" is first because it is the default.
#
# The first three are the intensity, the width and the integrated
# intensity originally asked for. The centre was added afterwards, on
# request: against scan number it is a drift plot, but against one of
# the baseline fields the axis combo offers it is the useful one -- the
# peak position as a function of whatever was stepped, which is what
# scans 32 to 39 are stepping huber_euler_ana_eta to measure. The
# mixing is last and is blank for every shape that has none.
TREND_QUANTITIES = {
    "Fit height": "fit_height",
    "Fit FWHM": "fit_fwhm",
    "Fit area": "fit_area",
    "Fit center": "fit_center",
    "Fit eta": "fit_eta",
}
# The trend's X axis when it is not a baseline field, and the default.
TREND_X_SCAN = "Scan number"
# What counts as "deliberately moved" when deciding which baseline fields are
# worth offering as that axis. A field's noise is taken as how far it drifted
# within a scan -- it is read before and after, so every scan carries its own
# estimate -- plus a floor of BASELINE_TREND_NOISE of its own magnitude, for
# the setpoints that never drift at all because they are digital. A field is
# offered when its motion across the selection beats that by
# BASELINE_TREND_SNR.
#
# Both halves earn their keep, measured on scans 32 to 39, where
# huber_euler_ana_eta is stepped 0 to 90 degrees and 136 of the 519 numeric
# fields move at all. Without the floor the list is headed by energy and
# mono_th wobbling in their fifth decimal -- clean, since a setpoint does not
# drift, but four parts in a billion of their own value. Without the ratio it
# is headed by the gsydor beam diagnostics, which swing further than anything
# else here and are noise; they are why a plain "did it change" filter cannot
# do this. Together they leave 19 fields with eta third, and dropped every
# gsydor field on all six selections tried.
BASELINE_TREND_NOISE = 1e-4
BASELINE_TREND_SNR = 10.0


# Keyed on the selection, since the ranking in baseline_trend_fields is of
# one selection against itself and every redraw asks for it again. That
# function says what the key is and why.
_TREND_FIELD_CACHE: dict[tuple, list[str]] = {}


def reduce_defaults(
    path: Path, channels: list[str], transmission: bool = True
) -> tuple[str, str]:
    """A detector and monitor to open the reduction on: the scan's, then a live pair.

    The hints are asked first -- they name the signal the scan was run to
    watch and the channel it counted against -- but only as a pair, since half
    a hint is not a reduction the scan described. Whatever comes out of that
    is then tried, and :data:`REDUCE_DETECTORS` and :data:`REDUCE_MONITORS`
    walked until one pair gives a finite absorption, the monitor varied first
    as the usual culprit.

    That last step is not belt and braces. A hint naming a channel that is
    recorded but dead opens the scan on four empty panels, which reads exactly
    like a scan with nothing in it, and on the test directory only 1 of the 14
    reducible scans survives its own hints. Probing first, all 14 open on the
    pair the offline reduction was in fact run with.

    A lock-in scan asks the hints for nothing but the monitor. Its detector is
    the lock-in's own :data:`DC_FIELD`, which is the channel the AC difference
    beside it was measured against; the scan still hints the ordinary
    detectors, and reducing on one of those would pair the modulated
    difference with a channel that never saw the modulation.
    """
    if not channels:
        return "", ""
    info = read_scan_info(path)
    hinted_detector = next(
        (name for name in info["hints"]["detectors"] if name in channels), ""
    )
    monitor_hint = info["hints"]["monitor"]
    hinted_monitor = monitor_hint if monitor_hint in channels else ""
    paired = bool(hinted_detector and hinted_monitor)
    lockin = reduce_mode(path) == MODE_LOCKIN_POL

    def order(first: str, fallbacks: tuple[str, ...]) -> list[str]:
        names: list[str] = []
        for name in ((first,) if first else ()) + fallbacks:
            if name in channels and name not in names:
                names.append(name)
        return names

    detectors = order(
        DC_FIELD if lockin else (hinted_detector if paired else ""),
        REDUCE_DETECTORS,
    )
    monitors = order(
        hinted_monitor if lockin or paired else "", REDUCE_MONITORS
    )
    if not detectors or not monitors:
        return channels[0], channels[0]
    try:
        data = read_stream(
            path, sorted(set(detectors + monitors)), PRIMARY_STREAM
        )
    except OSError:
        return detectors[0], monitors[0]
    for detector in detectors:
        for monitor in monitors:
            if (
                detector == monitor
                or detector not in data
                or monitor not in data
            ):
                continue
            if np.isfinite(
                absorption(data[detector], data[monitor], transmission)
            ).any():
                return detector, monitor
    # Nothing alive on any pair. Open on the best guess and let the status bar
    # say so: the boxes are there to be moved, and a dead I0 is a fact about
    # the scan rather than a reason to refuse it.
    return detectors[0], monitors[0]


# How much wider the step from one mesh position to the next must be than
# the widest gap left inside one of them before the readings are read as a
# raster at all. A factor rather than a plain comparison, because the cuts
# are made at the widest gaps there are and so are always wider than what
# they leave behind: without one, twenty-five numbers with no levels in
# them whatever would gather into a five-by-five raster that was never
# measured.
#
# Where to draw it is measured from both sides, and the two are far apart.
# Numbers with no structure hardly reach two: an even ramp gives exactly
# one, and of 4000 random draws the worst was 2.6 over 25 points and 1.2
# over a hundred or more. Real meshes clear it by a long way -- scan 280 by
# 185, its wander a part in two hundred of the step -- but not limitlessly:
# scan 283, a 41-column raster over the same 0.2 mm, manages 15.6, and a
# finer one would manage less, the wander being the motor's and the step
# the scan's. Five leaves room on both sides.
GRID_LEVEL_MARGIN = 5.0


def _grid_levels(values, count) -> np.ndarray | None:
    """*values* gathered onto *count* levels, or ``None`` if they hold none.

    A reduced stream's positioner is an average of the readbacks taken while
    the point was being measured, so the readings meant to sit at one
    position differ in the fourth decimal and :func:`np.unique` counts
    twenty-three levels where the scan declares five (scan 280). Sorting
    and cutting at the
    *count* - 1 widest gaps gathers them again; each reading comes back as
    its own level's mean, which is as near the position as readbacks can
    say -- a shade off the setpoints a primary-stream map of the same scan
    is drawn against.
    """
    if count < 2 or count > len(values):
        return None
    order = np.argsort(values, kind="stable")
    gaps = np.diff(values[order])
    cuts = np.sort(np.argsort(gaps, kind="stable")[-(count - 1) :])
    within = np.delete(gaps, cuts)
    if len(within) and gaps[cuts].min() <= GRID_LEVEL_MARGIN * within.max():
        return None
    starts = np.zeros(len(values), dtype=bool)
    starts[cuts + 1] = True
    level = np.empty(len(values), dtype=int)
    level[order] = np.cumsum(starts)
    return (np.bincount(level, weights=values) / np.bincount(level))[level]


def _snap_grid_axes(slow, fast, count, shape) -> tuple | None:
    """Both axis arrays gathered onto the raster *shape* declares."""
    n_points = min(len(slow), len(fast), count)
    if len(shape) != 2 or shape[1] < 2:
        return None
    # The declared width says how many columns there are to find. How many
    # rows were reached is what the points themselves say, so a scan stopped
    # part way gathers into the rows it got to rather than the twenty-one it
    # set out to measure -- scan 283, interrupted four rows in -- and its
    # last row keeps whatever holes it really has.
    rows = _grid_levels(slow[:n_points], -(-n_points // shape[1]))
    columns = _grid_levels(fast[:n_points], shape[1])
    return None if rows is None or columns is None else (rows, columns)


def _build_grid(slow, fast, values, shape, slow_name, fast_name) -> dict | None:
    """Lay *values* onto the raster described by the two axis arrays, or ``None``."""
    n_points = min(len(slow), len(fast), len(values))
    if n_points < 4:
        return None
    slow, fast, values = slow[:n_points], fast[:n_points], values[:n_points]

    # return_inverse gives each point's row/column straight off, so a snaked
    # raster (alternate rows reversed) lands in the right place unaided.
    y_axis, rows = np.unique(slow, return_inverse=True)
    x_axis, columns = np.unique(fast, return_inverse=True)
    if len(x_axis) < 2 or len(y_axis) < 2:
        return None

    complete = len(x_axis) * len(y_axis) == n_points
    # A scan stopped part way has fewer rows than were asked for, so compare
    # against the declared raster rather than expecting a full rectangle: the
    # fast axis must be the declared width, the slow axis no taller.
    declared = (
        len(shape) == 2 and len(x_axis) == shape[1] and len(y_axis) <= shape[0]
    )
    if not (complete or declared):
        return None

    # A cell visited twice is the mean of its visits, as merge_grids treats a
    # cell two scans share -- assigning would keep only the last.
    values = np.asarray(values, dtype=float)
    finite = np.isfinite(values)
    total = np.zeros((len(y_axis), len(x_axis)))
    count = np.zeros_like(total)
    np.add.at(total, (rows[finite], columns[finite]), values[finite])
    np.add.at(count, (rows[finite], columns[finite]), 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        grid = np.where(count > 0, total / count, np.nan)
    return {
        "x_name": fast_name,
        "y_name": slow_name,
        "x": x_axis,
        "y": y_axis,
        "z": grid,
        "points": n_points,
    }


def merge_grids(grids: list[dict]) -> dict:
    """Several rasters over the same two motors laid onto one, or the only one.

    A map stopped part way is finished by a second scan started where it
    left off -- scan 39 of Ryan_26-3/sro reached h = 0.985 of 1.3, and scan
    41 began again there, at half the step -- so the two belong on one pair
    of axes. Each axis takes every level any of the scans has; levels nearer
    than a hundredth of the finest step are one, which absorbs what two
    setpoint lists differ by in the last bits. A cell measured more than
    once is the mean of its finite values, and ``averaged`` counts them (the
    52 cells of the h = 0.985 row both scans measured). Uneven steps are
    left as they are: :func:`axis_edges` sizes each cell from its own
    neighbours.
    """
    if len(grids) == 1:
        return grids[0]
    steps = [np.diff(grid[key]) for grid in grids for key in ("x", "y")]
    positive = np.concatenate([step[step > 0] for step in steps])
    tolerance = 0.01 * positive.min() if positive.size else 0.0

    def union(key):
        levels = np.sort(np.concatenate([grid[key] for grid in grids]))
        return levels[np.r_[True, np.diff(levels) > tolerance]]

    def index(levels, values):
        return np.searchsorted(levels, values + tolerance, side="right") - 1

    x_axis, y_axis = union("x"), union("y")
    total = np.zeros((len(y_axis), len(x_axis)))
    count = np.zeros((len(y_axis), len(x_axis)), dtype=int)
    for grid in grids:
        rows, columns = np.meshgrid(
            index(y_axis, grid["y"]), index(x_axis, grid["x"]), indexing="ij"
        )
        finite = np.isfinite(grid["z"])
        np.add.at(total, (rows[finite], columns[finite]), grid["z"][finite])
        np.add.at(count, (rows[finite], columns[finite]), 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        z = np.where(count > 0, total / count, np.nan)
    return {
        "x_name": grids[0]["x_name"],
        "y_name": grids[0]["y_name"],
        "x": x_axis,
        "y": y_axis,
        "z": z,
        "points": sum(grid["points"] for grid in grids),
        "averaged": int(np.count_nonzero(count > 1)),
        "scans": len(grids),
    }


def read_grid(
    path: Path,
    value_field: str,
    monitor_field: str = "",
    stream: str = PRIMARY_STREAM,
    transmission: bool = False,
) -> dict | None:
    """*value_field* laid out over a two-motor grid scan, or ``None``.

    ``None`` means "not a raster": a two-motor ``inner_product`` scan moves both
    motors together, so its axes have as many levels as there are points and the
    product test in :func:`_build_grid` fails, which is exactly what tells the
    two plans apart without relying on the plan name.

    A reduced stream carries the same raster at one point per mesh position --
    a dichro mesh scan's XAS and XMCD maps -- under its own positional axis
    names, which the stream spec supplies. There it is read only for a scan
    that declares itself a mesh: a magneto-chiral scan leaves two positioners
    in the same stream, and its inner one is a setting, not a coordinate.
    Those axis fields are averaged readbacks with no setpoint beside them, so
    they are gathered back onto the declared raster first -- see
    :func:`_snap_grid_axes`.

    With *monitor_field* the cells are divided by it, or -- *transmission* --
    taken as ``log(monitor/value)`` instead, the two forms :func:`absorption`
    offers. The same choice the XMCD panels make, so a map of a transmission
    measurement reads in the same units its panels would.
    """
    info = read_scan_info(path)
    if len(info["motors"]) != 2:
        return None

    available = stream_fields(path, stream)
    axes = STREAM_DEFAULTS.get(stream, {}).get("grid_axes")
    if axes:
        if not is_mesh_scan(path):
            return None
        # One field per scanned axis, so there is nothing to try in turn; the
        # motors keep their own names for the labels.
        slow_options = [axes[0]] if axes[0] in available else []
        fast_options = [axes[1]] if axes[1] in available else []
        labels = tuple(info["motors"])
    else:
        slow_options = _grid_axis_candidates(available, info["motors"][0])
        fast_options = _grid_axis_candidates(available, info["motors"][1])
        labels = ()
    if not slow_options or not fast_options or value_field not in available:
        return None

    wanted = set(slow_options) | set(fast_options) | {value_field}
    if monitor_field:
        wanted.add(monitor_field)
    try:
        data = read_stream(path, list(wanted), stream)
    except OSError:
        return None
    if value_field not in data:
        return None

    values = data[value_field]
    monitor = data.get(monitor_field) if monitor_field else None
    if monitor is not None:
        length = min(len(values), len(monitor))
        values = absorption(values[:length], monitor[:length], transmission)

    # Readback first, setpoint only if the readback will not form a raster.
    for slow_name in slow_options:
        for fast_name in fast_options:
            if slow_name not in data or fast_name not in data:
                continue
            grid = _build_grid(
                data[slow_name],
                data[fast_name],
                values,
                info["shape"],
                labels[0] if labels else slow_name,
                labels[1] if labels else fast_name,
            )
            if grid is None and axes:
                # A reduced stream has no setpoint column to try next -- it
                # carries the two averaged positioners and nothing else --
                # so readings that will not form a raster as they stand are
                # gathered onto the one the scan declares instead. Second
                # rather than first for the same reason the setpoint is:
                # a reading that already lands on the raster is better
                # evidence of it than one binned there. The dichro mesh
                # scans whose positioners come out exact (156, 168) never
                # reach here; scan 280's, which wander, are mapped by it.
                snapped = _snap_grid_axes(
                    data[slow_name],
                    data[fast_name],
                    len(values),
                    info["shape"],
                )
                if snapped is not None:
                    grid = _build_grid(
                        snapped[0],
                        snapped[1],
                        values,
                        info["shape"],
                        labels[0],
                        labels[1],
                    )
            if grid is not None:
                return grid
    return None


def read_dichro_grid(
    path: Path,
    detector_field: str,
    monitor_field: str,
    stream: str = PRIMARY_STREAM,
    transmission: bool = False,
) -> list[tuple[str, dict]] | None:
    """XAS and XMCD maps from a two-motor mesh scan with polarization pairing.

    A dichro mesh steps the retarder between its two settings at every grid
    cell -- :data:`PR_FIELD` toggles, the magnet stays put -- so each cell
    carries one measurement per helicity. The absorption is the usual
    detector/monitor (or its log in transmission), averaged over the plus
    and minus retarder groups to give XAS, and differenced to give XMCD.
    This is :func:`reduce_dichro`'s split applied per cell instead of per
    energy, with the field axis dropped because a mesh scan has none to
    split on.

    Returns ``[("xas", grid), ("xmcd", grid)]`` in the shape
    :meth:`HdfViewer._plot_grids` already consumes, or ``None`` when the
    scan is not a dichro mesh -- no second motor, no retarder, only one
    retarder setting, or missing detector/monitor columns.
    """
    if not detector_field or not monitor_field:
        return None
    info = read_scan_info(path)
    if len(info["motors"]) != 2 or not is_mesh_scan(path):
        return None

    available = stream_fields(path, stream)
    axes = STREAM_DEFAULTS.get(stream, {}).get("grid_axes")
    if axes:
        slow_options = [axes[0]] if axes[0] in available else []
        fast_options = [axes[1]] if axes[1] in available else []
        labels = tuple(info["motors"])
    else:
        slow_options = _grid_axis_candidates(available, info["motors"][0])
        fast_options = _grid_axis_candidates(available, info["motors"][1])
        labels = ()
    if (
        not slow_options
        or not fast_options
        or PR_FIELD not in available
        or detector_field not in available
        or monitor_field not in available
    ):
        return None

    wanted = (
        set(slow_options)
        | set(fast_options)
        | {detector_field, monitor_field, PR_FIELD}
    )
    try:
        data = read_stream(path, list(wanted), stream)
    except OSError:
        return None
    pr = data.get(PR_FIELD)
    detector = data.get(detector_field)
    monitor = data.get(monitor_field)
    if pr is None or detector is None or monitor is None:
        return None
    size = min(pr.size, detector.size, monitor.size)
    if size < 4:
        return None

    retarders = collect_uniques(pr[:size], PR_ATOL)
    if retarders.size != 2:
        return None
    # Same test as :func:`reduce_dichro`: "plus" is the larger retarder
    # readback, so the two halves of the split are named the same way the
    # 1D reduction names them.
    pr_plus = np.isclose(pr[:size], retarders.max(), rtol=0.0, atol=PR_ATOL)
    mu = absorption(detector[:size], monitor[:size], transmission)

    # Try the readback first, then its setpoint, the same order
    # :func:`read_grid` tries them in -- a readback that already lands on
    # the raster is better evidence of it than one gathered onto it.
    for slow_name in slow_options:
        for fast_name in fast_options:
            if slow_name not in data or fast_name not in data:
                continue
            slow = data[slow_name][:size]
            fast = data[fast_name][:size]
            result = _dichro_grid_from_cells(
                slow,
                fast,
                mu,
                pr_plus,
                info["shape"],
                labels[0] if labels else slow_name,
                labels[1] if labels else fast_name,
            )
            if result is not None:
                return result
    return None


def _dichro_grid_from_cells(
    slow: np.ndarray,
    fast: np.ndarray,
    mu: np.ndarray,
    pr_plus: np.ndarray,
    shape: tuple,
    slow_name: str,
    fast_name: str,
) -> list[tuple[str, dict]] | None:
    """Group *mu* by cell and retarder half, and lay the result on a raster.

    The grid is read off the same ``np.unique(..., return_inverse=True)``
    pair :func:`_build_grid` uses, so a snaking raster lands in the right
    place without an explicit un-snake.
    """
    # Reusing :func:`_build_grid`'s rectangle test rather than copying it:
    # it already knows how to accept a scan stopped part way through, and
    # the test is the same for either half of the split.
    y_axis, rows = np.unique(slow, return_inverse=True)
    x_axis, columns = np.unique(fast, return_inverse=True)
    if len(x_axis) < 2 or len(y_axis) < 2:
        return None
    # A dichro mesh visits every cell twice, so the point count is twice
    # the cell count rather than equal to it. A scan stopped part way
    # through still has to look like one, so compare against the declared
    # raster the same way :func:`_build_grid` does.
    pairs = len(mu) // 2
    complete = len(x_axis) * len(y_axis) == pairs
    declared = (
        len(shape) == 2 and len(x_axis) == shape[1] and len(y_axis) <= shape[0]
    )
    if not (complete or declared):
        return None

    plus_sum = np.zeros((len(y_axis), len(x_axis)))
    plus_count = np.zeros_like(plus_sum)
    minus_sum = np.zeros_like(plus_sum)
    minus_count = np.zeros_like(plus_sum)
    finite = np.isfinite(mu)
    plus = finite & pr_plus
    minus = finite & ~pr_plus
    # np.add.at is the right primitive here: a cell with two plus-samples
    # (one scan looped twice) sums both, where plus_sum[rows, cols] = mu
    # would keep only the last.
    np.add.at(plus_sum, (rows[plus], columns[plus]), mu[plus])
    np.add.at(plus_count, (rows[plus], columns[plus]), 1)
    np.add.at(minus_sum, (rows[minus], columns[minus]), mu[minus])
    np.add.at(minus_count, (rows[minus], columns[minus]), 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        plus_mean = np.where(plus_count > 0, plus_sum / plus_count, np.nan)
        minus_mean = np.where(minus_count > 0, minus_sum / minus_count, np.nan)
    xas = (plus_mean + minus_mean) / 2.0
    xmcd = plus_mean - minus_mean
    if not (np.isfinite(xas).any() and np.isfinite(xmcd).any()):
        return None

    def wrap(z):
        return {
            "x_name": fast_name,
            "y_name": slow_name,
            "x": x_axis,
            "y": y_axis,
            "z": z,
            "points": int(pairs),
        }

    return [("xas", wrap(xas)), ("xmcd", wrap(xmcd))]


# Y axes for a series that are not fields, for when nothing was stepped
# between its scans -- three repeats of one energy scan, 210 to 212 of
# Kb_comm/NdFeB. Parenthesised so that no field can be called this. The index
# counts 1, 2, 3 in the order the scans were given, the default; the scan
# number is the scans' own.
SERIES_INDEX = "(index)"
SERIES_SCAN_NUMBER = "(scan number)"
SERIES_AXIS_LABELS = {
    SERIES_INDEX: "scan index",
    SERIES_SCAN_NUMBER: "scan number",
}


def parse_scan_selection(text: str) -> list[int]:
    """Scan numbers from a typed selection, in the order given.

    The convention of :func:`polartools.diffraction.plot_2d`: ``from, to,
    step`` triplets, as many as wanted, separated by commas or spaces, each
    inclusive of both ends. ``"69, 98, 1, 104, 109, 5"`` is 69..98, 104 and
    109. A number given twice is kept once, at its first place.
    """
    items = [item for item in re.split(r"[,\s]+", text.strip()) if item]
    if not items:
        return []
    try:
        values = [int(item) for item in items]
    except ValueError:
        raise ValueError(
            f"Cannot read {text.strip()!r}: give from, to, step [, from2, "
            "to2, step2 ...] as whole numbers, e.g. 69, 98, 1."
        ) from None
    if len(values) % 3:
        raise ValueError(
            f"Scans take from, to, step triplets: {len(values)} number(s) "
            "given, e.g. 69, 98, 1 or 69, 80, 1, 85, 98, 1."
        )
    numbers: list[int] = []
    for start, stop, step in zip(values[::3], values[1::3], values[2::3]):
        if step < 1:
            raise ValueError(
                f"The step in {start}, {stop}, {step} must be at least 1."
            )
        if stop < start:
            raise ValueError(
                f"The triplet {start}, {stop}, {step} runs backwards."
            )
        numbers.extend(range(start, stop + 1, step))
    return list(dict.fromkeys(numbers))


def format_scan_selection(numbers) -> str:
    """Scan numbers as ``from, to, step`` triplets, for the Scans box.

    The inverse of :func:`parse_scan_selection`, in the shortest form it
    finds: each run at a constant step becomes one triplet, so 69..98 is
    ``69, 98, 1`` and 104, 109, 114 is ``104, 114, 5``. Two numbers apart by
    more than one stay single (``n, n, 1``) -- a step taken from two points
    is a coincidence, not a series. Sorted, with repeats dropped.
    """
    values = sorted(set(int(n) for n in numbers))
    parts = []
    i = 0
    while i < len(values):
        j, step = i, 1
        if i + 1 < len(values):
            step = values[i + 1] - values[i]
            j = i + 1
            while j + 1 < len(values) and values[j + 1] - values[j] == step:
                j += 1
            if j - i < 2 and step != 1:
                j, step = i, 1
        parts.append(f"{values[i]}, {values[j]}, {step}")
        i = j + 1
    return ", ".join(parts)


def _series_parameter(
    path: Path, parameter: str, stream: str, points: int
) -> np.ndarray | None:
    """One value of *parameter* per point of *stream*, or ``None``.

    Looked for in the stream itself first (a field recorded at every point),
    then in ``primary`` -- a reduced stream such as ``dichro_monitor`` keeps
    none of the raw channels, so a temperature logged with the counts is only
    there, at a whole number of rows per reduced point, which are averaged --
    and last in the baseline, as the mean of its before and after reading:
    the field stepped from one scan to the next, which is the usual case.
    """
    if parameter in stream_fields(path, stream):
        values = read_stream(path, [parameter], stream).get(parameter)
        if values is not None:
            return values[:points]
    if stream != PRIMARY_STREAM:
        values = read_stream(path, [parameter], PRIMARY_STREAM).get(parameter)
        if values is not None and len(values):
            if len(values) % points == 0:
                return values.reshape(points, -1).mean(axis=1)
            return np.full(points, np.nanmean(values))
    value = baseline_values(path, (parameter,)).get(parameter)
    if value is not None:
        return np.full(points, float(value))
    return None


def _on_x(x_ref: np.ndarray, x: np.ndarray, z: np.ndarray) -> np.ndarray:
    """*z* measured at *x*, read at *x_ref*; NaN outside what *x* covers."""
    finite = np.isfinite(x) & np.isfinite(z)
    x, z = x[finite], z[finite]
    if x.size < 2:
        return np.full(x_ref.shape, np.nan)
    order = np.argsort(x)
    return np.interp(x_ref, x[order], z[order], left=np.nan, right=np.nan)


# Two scans sit at the same parameter value when they differ by less than this
# fraction of how far the parameter moves across the whole series. Relative,
# because a baseline readback is never repeated exactly: scans 634-646 of
# Kb_comm/NdFeB read huber_hp_z from 0.899595 to 0.899620, one setting, and
# scan 647 at 1.1004 is the only other one.
SERIES_SAME_FRACTION = 1e-3


def _average_equal_rows(rows: list[tuple]) -> list[tuple]:
    """Fold sorted series rows sharing one Y into a single averaged row.

    *rows* are ``(mean y, scan, x, y, z)``; what comes back has a list of
    scans in the second place instead of one. "Sharing" is to within
    :data:`SERIES_SAME_FRACTION` of the series' span, measured from the
    first row of each group.
    """
    keys = [row[0] for row in rows if np.isfinite(row[0])]
    span = (max(keys) - min(keys)) if keys else 0.0
    atol = max(SERIES_SAME_FRACTION * span, 1e-12)
    merged: list[tuple] = []
    for key, scan, x, y, z in rows:
        if merged and abs(key - merged[-1][0]) <= atol:
            group = merged[-1]
            group[1].append(scan)
            group[4].append(_on_x(group[2], x, z))
        else:
            merged.append((key, [scan], x, y, [z]))
    out = []
    for key, scans, x, y, zs in merged:
        if len(zs) > 1:
            with warnings.catch_warnings():
                # A cell no scan reached is NaN in all of them, and stays so.
                warnings.simplefilter("ignore", RuntimeWarning)
                z = np.nanmean(np.vstack(zs), axis=0)
        else:
            z = zs[0]
        out.append((key, scans, x, y, z))
    return out


def read_series_map(
    paths: list[Path],
    value_field: str,
    x_field: str,
    monitor_field: str = "",
    stream: str = PRIMARY_STREAM,
    transmission: bool = False,
    parameter: str = "",
) -> dict:
    """A series of 1D scans stacked into a map: one row per scan.

    The viewer's answer to :func:`polartools.diffraction.plot_2d` for a
    series, read from the master files rather than a catalog. X is
    *x_field* of each scan, the colour *value_field* -- divided by
    *monitor_field*, or ``log(monitor/value)`` with *transmission*, as
    :func:`read_grid` does -- and Y is *parameter*: a field of the stream,
    of ``primary`` or of the baseline (see :func:`_series_parameter`);
    :data:`SERIES_SCAN_NUMBER` for the scan numbers; or :data:`SERIES_INDEX`
    -- also what an empty *parameter* means -- for 1, 2, 3 in the order of
    *paths*, the way plot_2d numbers a series it is given no variable for.

    Rows are sorted by their Y so that each cell reaches halfway to its
    neighbours, wherever the scans were in the selection. Scans at the same
    Y -- a field stepped between two values, a repeat -- are averaged into
    one row, the others read onto the first one's X by interpolation, as
    the viewer averages a mesh cell measured more than once: drawn as rows
    of their own they would have no height to show in. Scans of different
    lengths -- one stopped part way -- are padded at the end: X and Y with
    their own last value, which keeps the coordinates finite, the colour with
    NaN, which draws nothing.

    Returns a dict with ``x``, ``y`` and ``z`` (2D, one row per scan),
    ``x_name``, ``y_name``, ``scans`` (for each row, the scan numbers that
    went into it), ``averaged`` (how many scans were folded into another's
    row) and ``skipped`` (``(file name, reason)`` for each scan left out).
    ``x``/``y``/``z`` are ``None`` when no scan could be used.
    """
    rows = []
    skipped: list[tuple[str, str]] = []
    parameter = parameter or SERIES_INDEX
    for index, path in enumerate(paths, start=1):
        wanted = [x_field, value_field]
        if monitor_field:
            wanted.append(monitor_field)
        try:
            data = read_stream(path, wanted, stream)
        except OSError as exc:
            skipped.append((path.name, f"cannot be read ({exc})"))
            continue
        missing = [name for name in wanted if name not in data]
        if missing:
            skipped.append(
                (path.name, f"has no {', '.join(missing)} in {stream}")
            )
            continue
        length = min(len(data[name]) for name in wanted)
        if length == 0:
            skipped.append((path.name, "has no points"))
            continue
        values = data[value_field][:length]
        if monitor_field:
            values = absorption(
                values, data[monitor_field][:length], transmission
            )
        if parameter == SERIES_INDEX:
            y = np.full(length, float(index))
        elif parameter == SERIES_SCAN_NUMBER:
            y = np.full(length, float(scan_number(path)))
        else:
            y = _series_parameter(path, parameter, stream, length)
            if y is None:
                skipped.append((path.name, f"did not record {parameter}"))
                continue
        rows.append(
            (
                float(np.nanmean(y)) if np.isfinite(y).any() else np.inf,
                scan_number(path),
                np.asarray(data[x_field][:length], dtype=float),
                np.asarray(y, dtype=float),
                np.asarray(values, dtype=float),
            )
        )
    result = {
        "x": None,
        "y": None,
        "z": None,
        "x_name": x_field,
        "y_name": SERIES_AXIS_LABELS.get(parameter, parameter),
        "scans": [],
        "averaged": 0,
        "skipped": skipped,
    }
    if not rows:
        return result
    rows.sort(key=lambda row: row[0])
    rows = _average_equal_rows(rows)
    result["averaged"] = sum(len(row[1]) - 1 for row in rows)
    width = max(len(row[2]) for row in rows)

    def stack(column: int, pad_with_edge: bool) -> np.ndarray:
        out = np.full((len(rows), width), np.nan)
        for i, row in enumerate(rows):
            values = row[column]
            out[i, : len(values)] = values
            if pad_with_edge:
                out[i, len(values) :] = values[-1]
        return out

    result.update(
        x=stack(2, True),
        y=stack(3, True),
        z=stack(4, False),
        scans=[row[1] for row in rows],
    )
    return result


# How much finer than the scans' own step a shared X axis may be, at most,
# relative to the longest scan: a guard against one scan with a tiny step
# blowing a series of 41-point scans up into a 10**5-column map.
SERIES_GRID_MAX_FACTOR = 4


def series_grid(series: dict) -> dict | None:
    """A :func:`read_series_map` result as a mesh-style grid, or ``None``.

    The shape :func:`read_grid` gives and the viewer's colour maps draw: one
    shared, increasing X axis, one Y per row, ``z`` with a row per Y. A
    series' scans each have their own X -- readbacks that never repeat
    exactly, a relative scan centred wherever the motor was -- so the rows
    are read onto one axis. Where every row already samples the same X (to a
    quarter of a step) that axis is their mean and nothing is interpolated;
    otherwise it spans all of them at the scans' typical step, and each row
    is blank outside the range it covered.

    ``None`` when the series has no usable row, or no X span to draw.
    """
    if series.get("z") is None:
        return None
    x, y, z = series["x"], series["y"], series["z"]
    keep = np.isfinite(np.nanmean(y, axis=1))
    x, y, z = x[keep], y[keep], z[keep]
    if not len(z):
        return None
    # The padding read_series_map adds repeats a row's last X; cells it
    # covers are NaN in z, which is what marks them as padding here.
    measured = np.isfinite(z) & np.isfinite(x)
    steps = np.concatenate(
        [np.abs(np.diff(row[ok])) for row, ok in zip(x, measured)]
    )
    steps = steps[steps > 0]
    if not steps.size:
        return None
    step = float(np.median(steps))
    lo, hi = float(np.nanmin(x[measured])), float(np.nanmax(x[measured]))
    width = x.shape[1]
    same = all(ok.all() for ok in measured) and np.allclose(
        x, x[0], rtol=0.0, atol=step / 4
    )
    if same:
        axis = np.nanmean(x, axis=0)
        order = np.argsort(axis)
        axis, grid_z = axis[order], z[:, order]
    else:
        count = int(round((hi - lo) / step)) + 1
        count = max(2, min(count, SERIES_GRID_MAX_FACTOR * width))
        axis = np.linspace(lo, hi, count)
        grid_z = np.vstack(
            [_on_x(axis, row_x, row_z) for row_x, row_z in zip(x, z)]
        )
    return {
        "x": axis,
        "y": np.nanmean(y, axis=1),
        "z": grid_z,
        "x_name": series["x_name"],
        "y_name": series["y_name"],
    }


def lone_dropouts(monitor: np.ndarray) -> np.ndarray:
    """Mask the points where the beam was gone for that point alone.

    A dropout is a point whose *monitor* has collapsed to less than
    :data:`BEAM_GONE_FRACTION` of the column's own median. Every channel goes
    with it -- on scan 239's row 367 the monitor reads 5372 against a median
    of 1.85e6, ``LockDC`` 5502 against 713000 -- so the point carries no
    measurement at all, and in the reduction it drags a whole energy bin with
    it: 239's XMuCD spans 0.511 with that row in and 0.0262 with it out.

    Unlike :func:`clipped_limits` above this needs no amount typed into it,
    and the difference is worth stating because the two sit side by side. The
    clip is a judgement -- where a peak stops being signal is not written in
    the data. This is not: a monitor measures the beam arriving, and a beam
    that is arriving at 2% of normal has gone. The two populations are forty
    apart with nothing between them, so the threshold is a reading rather than
    a choice.

    Only *isolated* dropouts are masked -- both neighbours must be live. A run
    of them is not a spike but a dump, and the scan should show it: of the 24
    scans in these directories carrying a dead point, 17 carry nothing but
    single ones and 7 were taken while the beam was down, scan 244 for 265
    consecutive rows. Deleting that would hide a quarter of the run behind a
    curve that looked fine. Length, not depth, is what tells the two apart --
    scan 89's one dead row is 5% of a 20-point scan and still a spike.

    A first or last row has only one neighbour, and the missing one counts as
    live, so a dead end point is masked. Whether it is a spike or the edge of
    a dump that carries on into the next scan cannot be told from this file,
    and left in it ends the normalised curve on a spike that sets the whole
    y-range; masking it hides at most one row of a dump.

    Neighbours are the rows either side *in acquisition order*, so this wants
    one file's column at a time: run two files together and the join would
    stand one scan's last row next to another's first.

    What this deliberately will not catch is a spike the monitor knew nothing
    about. Reduced index 80 of scans 239 and 242 (E = 7.26907) is a 13-sigma
    one-point excursion with the monitor at 0.91 of median and all four raw
    rows agreeing to four decimals -- a monochromator glitch, reproduced in
    every repeat. It is data, and it stays.
    """
    values = np.asarray(monitor, dtype=float)
    gone = np.zeros(values.shape, dtype=bool)
    if values.ndim != 1 or values.size < 3:
        return gone
    finite = values[np.isfinite(values)]
    if finite.size < 3:
        return gone
    median = float(np.median(finite))
    if not np.isfinite(median) or median <= 0.0:
        # No scale to judge against: a monitor that is flat zero, or counting
        # down, says nothing about which of its points had beam.
        return gone
    dead = np.isfinite(values) & (values < BEAM_GONE_FRACTION * median)
    padded = np.concatenate(([False], dead, [False]))
    return dead & ~padded[:-2] & ~padded[2:]


def grid_stats(grid: dict) -> dict[str, float | None]:
    """Max/min of a grid and the (x, y) they sit at."""
    z = grid["z"]
    stats = {"max_z": None, "max_at": None, "min_z": None, "min_at": None}
    if not np.any(np.isfinite(z)):
        return stats
    flat_max = int(np.nanargmax(z))
    flat_min = int(np.nanargmin(z))
    for key, flat in (("max", flat_max), ("min", flat_min)):
        row, column = np.unravel_index(flat, z.shape)
        stats[f"{key}_z"] = float(z[row, column])
        stats[f"{key}_at"] = (float(grid["x"][column]), float(grid["y"][row]))
    return stats


def step_groups(
    columns: list[np.ndarray], steps: int, atol: float, average: bool
) -> list[tuple[tuple[float, ...], list[int]]]:
    """The curves a mesh's inner axes fall into: a value each, and the steps at it.

    One group per step by default, so a magnet current cycled over
    ``[1, -1, -1, 1]`` gives four curves and the two measurements of each field
    stay apart. With *average* the steps whose readbacks agree to within *atol*
    are gathered instead, and the same pattern gives one curve per field, ``+I``
    and ``-I``. None of this compares readbacks for equality: a step stands at
    the *median* of what it read, which the rows a supply spent ramping or
    settling to its set point cannot drag off the value it held for the rest.

    One *column* per axis, so a step is a position in all of them at once and
    a value is a tuple. Gathering needs every axis to agree: the polarization
    and the magnet of a fixed-polarization scan repeat on different periods,
    and two steps sharing a current but not a polarization are two
    measurements, not a repeat of one.
    """
    values = []
    for step in range(steps):
        position = []
        for column in columns:
            sample = column[step::steps]
            sample = sample[np.isfinite(sample)]
            position.append(
                float(np.median(sample)) if sample.size else float("nan")
            )
        values.append(tuple(position))
    if not average:
        return [(value, [step]) for step, value in enumerate(values)]
    gathered: list[list[int]] = []
    for step, value in enumerate(values):
        for group in gathered:
            if all(
                abs(own - theirs) <= atol
                for own, theirs in zip(value, values[group[0]])
            ):
                group.append(step)
                break
        else:  # no group near enough, so this step starts one
            gathered.append([step])
    return [
        (
            tuple(
                float(np.median([values[step][axis] for step in group]))
                for axis in range(len(columns))
            ),
            group,
        )
        for group in gathered
    ]


def mean_and_error(values) -> tuple[np.ndarray, np.ndarray]:
    """Mean and standard error of stacked repeats (axis 0), finite values only.

    A repeat that reads inf or NaN at a point -- a dead monitor, a row it
    never reached -- is left out of that point rather than spoiling it, and
    a point with no finite value stays NaN. The error is the sample standard
    deviation (``ddof=1``) over the square root of the count, and NaN where
    fewer than two repeats are finite: one value has no spread to estimate,
    and a zero there would read as a perfectly known point. Shared with
    :func:`polartools.absorption.load_multi_xas` and its kin.
    """
    values = np.asarray(values, dtype=float)
    values = np.where(np.isfinite(values), values, np.nan)
    count = np.count_nonzero(np.isfinite(values), axis=0)
    with (
        np.errstate(divide="ignore", invalid="ignore"),
        warnings.catch_warnings(),
    ):
        warnings.simplefilter("ignore", RuntimeWarning)  # all-NaN columns
        mean = np.nanmean(values, axis=0)
        error = np.nanstd(values, axis=0, ddof=1) / np.sqrt(count)
    return mean, np.where(count >= 2, error, np.nan)


def stack_stats(
    pieces: list[np.ndarray], rows: int | None = None
) -> tuple[np.ndarray, np.ndarray]:
    """:func:`mean_and_error` of *pieces* row by row, padded to *rows*.

    A measurement stopped part way leaves its last rows short, so a row only
    some of the pieces reached is the mean of those and a row none of them
    reached comes back NaN -- never a short piece quietly read as zero.
    Row by row, never by interpolation: repeats step the same points. *rows*
    defaults to the longest piece. Shared by the repeats within one scan,
    the repeats across several and the spectrum viewer's frames, which are
    the same reduction asked for three times.
    """
    if rows is None:
        rows = max((np.size(piece) for piece in pieces), default=0)
    stack = np.full((len(pieces), rows), np.nan)
    for row, piece in enumerate(pieces):
        taken = np.asarray(piece, dtype=float).ravel()[:rows]
        stack[row, : taken.size] = taken
    if not pieces:
        return np.empty(0), np.empty(0)
    return mean_and_error(stack)


def stack_mean(pieces: list[np.ndarray], rows: int | None = None) -> np.ndarray:
    """The mean half of :func:`stack_stats`."""
    return stack_stats(pieces, rows)[0]


def group_curve(
    x: np.ndarray, y: np.ndarray, steps: int, members: list[int]
) -> tuple[np.ndarray, np.ndarray]:
    """One group's curve: the points its *members* took, one per mesh row.

    A group covering a single step is that step's slice of the stream. One
    covering several -- the repeats within a current pattern -- is their mean
    row by row, the same reduction ``process_data.process_xmucd`` makes of the
    same measurement. A scan stopped part way leaves its last row short, so
    rows a step never reached are left out of the mean rather than counted.
    """
    if len(members) == 1:
        step = members[0]
        return x[step::steps], y[step::steps]
    rows = -(-max(x.size, y.size) // steps)
    return (
        stack_mean([x[step::steps] for step in members], rows),
        stack_mean([y[step::steps] for step in members], rows),
    )


def collect_uniques(values: np.ndarray, atol: float) -> np.ndarray:
    """The distinct settings in *values*, counting any two within *atol* as one.

    ``process_data.collect_uniques``, but with the tolerance absolute: numpy's
    default ``rtol`` adds 1e-5 of the value, 0.07 eV at 7 keV, which merged
    neighbouring energies of a 0.1 eV scan and counted their rows twice. A
    readback never repeats exactly, so the settings have to be found by
    distance; the first value of each cluster is the one kept, which is why
    the result follows the sorted order rather than the order measured.
    """
    unique = np.unique(values)
    kept = [unique[0]]
    for value in unique[1:]:
        if not np.any(np.isclose(value, kept, rtol=0.0, atol=atol)):
            kept.append(value)
    return np.array(kept)


def raw_absorption(detector, monitor, transmission: bool) -> np.ndarray:
    """``log(monitor/detector)`` in transmission, ``detector/monitor`` else.

    The one formula both the library loaders (:mod:`polartools.absorption`)
    and the scan viewer use. Infinities are kept and numpy warns about them;
    :func:`absorption` is the viewer's masked form. It lives here rather than
    in :mod:`polartools.absorption` so the viewer need not import that module,
    which costs seconds at start-up.
    """
    detector = np.asarray(detector)
    monitor = np.asarray(monitor)
    return np.log(monitor / detector) if transmission else detector / monitor


def absorption(
    detector: np.ndarray, monitor: np.ndarray, transmission: bool
) -> np.ndarray:
    """:func:`raw_absorption`, NaN where not finite.

    A dead I0 gives an infinity rather than an exception, and treating that as
    missing drops it out of a group's mean instead of poisoning the mean with
    it. Every point coming back NaN is how a dead channel is recognised --
    see :meth:`HdfViewer._contrast_message`.
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        mu = raw_absorption(detector, monitor, transmission)
    return np.where(np.isfinite(mu), mu, np.nan)


def _empty_contrasts(mode: str) -> dict:
    """What a reduction returns when it could make nothing of its columns.

    Every key the full result has, so a caller reading ``n_steps`` to say why
    the panels are empty need not first ask whether there is anything there.
    ``_empty_result`` in xmucd_reduce.py.
    """
    return {
        "energy": np.array([]),
        **{key: np.array([]) for key in CONTRASTS},
        "mode": mode,
        "sources": CONTRAST_SOURCES[mode],
        "n_points": 0,
        "n_finite": 0,
        "n_energies": 0,
        "n_complete": 0,
        "n_steps": 0,
    }


def reduce_dichro(
    energy: np.ndarray,
    pr: np.ndarray,
    current: np.ndarray,
    detector: np.ndarray,
    monitor: np.ndarray,
    *,
    transmission: bool = True,
) -> dict:
    """Split raw per-point columns into XAS, XMCD, XMuCD and XNCD.

    ``xmucd_reduce.reduce_columns`` transcribed -- see the note above
    :data:`CONTRASTS` for why it is copied rather than imported. The model is
    ``mu(p, B) = A + C*p + D*B + E*p*B`` with the helicity *p* and the field
    *B* both +/-1, so grouping one energy's points into the four (p, B)
    quadrants separates the terms: XAS is A, XMCD 2E, XMuCD 2D and XNCD 2C.

    "Plus" is the largest magnet current and the largest retarder readback.
    The split stays binary however many settings the readback bins into -- a
    ramping kepco gives five on scan 96 -- because what is being asked is
    which side of the measurement a point is on, not which setting it sat at.

    Returns ``energy`` and one array per entry of :data:`CONTRASTS`, covering
    only the energies whose four groups all hold a finite point, plus
    ``n_points`` (points consumed), ``n_finite`` (of those, how many gave a
    usable absorption -- zero means the detector or the monitor is dead),
    ``n_energies``, ``n_complete`` and ``n_steps`` (distinct field settings).
    """
    columns = [
        np.asarray(column, dtype=float).ravel()
        for column in (energy, pr, current, detector, monitor)
    ]
    # A scan stopped part way leaves its last point half written, which is a
    # column or two shorter than the rest rather than an error.
    size = min(column.size for column in columns)
    empty = _empty_contrasts(MODE_DICHRO)
    if size == 0:
        return empty
    energy, pr, current, detector, monitor = (
        column[:size] for column in columns
    )

    mu = absorption(detector, monitor, transmission)
    on_grid = np.isfinite(energy) & np.isfinite(pr) & np.isfinite(current)
    if not on_grid.any():
        return empty
    energy, pr, current, mu = (
        column[on_grid] for column in (energy, pr, current, mu)
    )

    energies = collect_uniques(energy, ENERGY_ATOL)
    retarders = collect_uniques(pr, PR_ATOL)
    fields = collect_uniques(current, SPLIT_ATOL)
    field_plus = np.isclose(current, fields.max(), rtol=0.0, atol=SPLIT_ATOL)
    pr_plus = np.isclose(pr, retarders.max(), rtol=0.0, atol=PR_ATOL)

    out = {key: [] for key in ("energy",) + CONTRASTS}
    for value in energies:
        here = np.isclose(energy, value, rtol=0.0, atol=ENERGY_ATOL)
        groups = (
            mu[here & pr_plus & field_plus],
            mu[here & pr_plus & ~field_plus],
            mu[here & ~pr_plus & field_plus],
            mu[here & ~pr_plus & ~field_plus],
        )
        # Part way through a scan only some of the grid has been visited, and
        # an energy missing any one of the four quadrants cannot be reduced at
        # all -- every contrast below needs all four.
        if any(not np.isfinite(group).any() for group in groups):
            continue
        pp, pm, mp, mm = (float(np.nanmean(group)) for group in groups)
        out["energy"].append(float(value))
        out["xas"].append(np.mean([pp, pm, mp, mm]))
        out["xmcd"].append(np.mean([pp, mm]) - np.mean([pm, mp]))
        out["xmucd"].append(np.mean([pp, mp]) - np.mean([pm, mm]))
        out["xncd"].append(np.mean([pp, pm]) - np.mean([mp, mm]))

    result = {key: np.array(values) for key, values in out.items()}
    result["mode"] = MODE_DICHRO
    result["sources"] = CONTRAST_SOURCES[MODE_DICHRO]
    result["n_points"] = int(size)
    result["n_finite"] = int(np.isfinite(mu).sum())
    result["n_energies"] = int(energies.size)
    result["n_complete"] = int(result["energy"].size)
    result["n_steps"] = int(fields.size)
    return result


def reduce_lockin(
    energy: np.ndarray,
    current: np.ndarray,
    detector: np.ndarray,
    ac: np.ndarray,
    monitor: np.ndarray,
    *,
    transmission: bool = True,
) -> dict:
    """Split a lock-in scan's columns into XAS, XMCD, XMuCD and XNCD.

    ``xmucd_reduce.reduce_lockin_columns`` transcribed -- apart from the
    halving below, and the energy binning (:data:`ENERGY_ATOL`, no relative
    tolerance) -- in its
    :data:`MODE_LOCKIN_POL` sense -- see the note above :data:`CONTRASTS` for
    why it is copied rather than imported, and above :data:`MODE_DICHRO` for
    why the other lock-in sense is not here.

    The lock-in oscillates the retarder, so the helicity difference is
    measured directly on *ac* and only the field is stepped: each energy has
    two groups rather than :func:`reduce_dichro`'s four. Writing the field as
    s = +/-1::

        dc(s) = A + D*s                 ac(s) = k*(C + E*s)
        xas   = mean([dc(+), dc(-)])    xncd  = (ac(+) + ac(-)) / 2 = k*C
        xmucd = dc(+) - dc(-)           xmcd  = (ac(+) - ac(-)) / 2 = k*E

    XMCD and XNCD are halved so they mean what the dichro reduction's do --
    the helicity difference averaged over the two fields -- and what
    :func:`polartools.absorption.xmcd_average` returns as ``xmcd`` and
    ``artifact``. Without it the lock-in panels read twice the dichro ones.

    *ac* is used exactly as handed in -- the caller has already subtracted
    :data:`ACOFF_FIELD` -- so it carries the lock-in's own units and gain,
    with neither the monitor nor *transmission* applied. The AC-derived
    panels therefore cannot be read against the DC-derived ones by magnitude;
    the returned ``sources`` says which is which.

    Returns what :func:`reduce_dichro` returns. ``n_steps`` must reach 2
    before any energy completes, so a single file at one field gives nothing
    -- which is the usual case here, the field being stepped between files.
    """
    columns = [
        np.asarray(column, dtype=float).ravel()
        for column in (energy, current, detector, ac, monitor)
    ]
    size = min(column.size for column in columns)
    empty = _empty_contrasts(MODE_LOCKIN_POL)
    if size == 0:
        return empty
    energy, current, detector, ac, monitor = (
        column[:size] for column in columns
    )

    mu = absorption(detector, monitor, transmission)
    # An absent LockAC or LockACoff arrives as an all-NaN column rather than
    # an error, and has to stay that way: it means there is no lock-in data
    # here, which the status bar reports, not that the difference was zero.
    ac = np.where(np.isfinite(ac), ac, np.nan)
    on_grid = np.isfinite(energy) & np.isfinite(current)
    if not on_grid.any():
        return empty
    energy, current, mu, ac = (
        column[on_grid] for column in (energy, current, mu, ac)
    )

    energies = collect_uniques(energy, ENERGY_ATOL)
    fields = collect_uniques(current, SPLIT_ATOL)
    # "Plus" is the largest current, as in the dichro reduction. With one
    # setting every point is plus, no energy has the pair it needs, and the
    # loop below yields nothing.
    field_plus = np.isclose(current, fields.max(), rtol=0.0, atol=SPLIT_ATOL)

    out = {key: [] for key in ("energy",) + CONTRASTS}
    for value in energies:
        here = np.isclose(energy, value, rtol=0.0, atol=ENERGY_ATOL)
        plus, minus = here & field_plus, here & ~field_plus
        groups = (mu[plus], mu[minus], ac[plus], ac[minus])
        if any(not np.isfinite(group).any() for group in groups):
            continue
        dc_p, dc_m, ac_p, ac_m = (float(np.nanmean(group)) for group in groups)
        out["energy"].append(float(value))
        out["xas"].append(np.mean([dc_p, dc_m]))
        out["xmcd"].append((ac_p - ac_m) / 2.0)
        out["xmucd"].append(dc_p - dc_m)
        out["xncd"].append((ac_p + ac_m) / 2.0)

    result = {key: np.array(values) for key, values in out.items()}
    result["mode"] = MODE_LOCKIN_POL
    result["sources"] = CONTRAST_SOURCES[MODE_LOCKIN_POL]
    result["n_points"] = int(size)
    # Both channels have to be alive for a lock-in scan to reduce, so count
    # where they both are: a live LockDC beside a dead LockAC otherwise reads
    # as a healthy scan right up until no energy ever completes.
    result["n_finite"] = int((np.isfinite(mu) & np.isfinite(ac)).sum())
    result["n_energies"] = int(energies.size)
    result["n_complete"] = int(result["energy"].size)
    result["n_steps"] = int(fields.size)
    return result


def xncd_partner(result: dict) -> str:
    """The contrast XNCD's leakage is read against: the other one off its channel.

    XNCD is even in the field, so the sample cannot make it and whatever
    shows there is the helicity average failing to cancel. The same leakage
    sits in exactly one other panel -- XMuCD in the dichro reduction, where
    both come off the DC channel, and XMCD in the lock-in one, where both
    come off AC. Comparing across the two would set an absorption against a
    raw lock-in difference, and the ratio would mean nothing.
    """
    sources = result["sources"]
    return next(
        key for key in ("xmucd", "xmcd") if sources[key] == sources["xncd"]
    )


def baseline_trend_fields(paths: list[Path]) -> list[str]:
    """Baseline fields worth trending against, most deliberate first.

    The answer to "what was stepped across these scans": every numeric field
    the whole selection recorded, whose motion over the selection clears the
    noise bar BASELINE_TREND_SNR and BASELINE_TREND_NOISE describe, best
    first. Fewer than two scans gives ``[]`` -- one point has nothing to be
    plotted against.

    Ordered by how far each moved relative to its own noise rather than
    alphabetically, so the motor somebody deliberately drove comes out at
    the top: scans 32 to 39 put huber_euler_ana_eta third of 19, behind only
    its own setpoint and the huber_hp alias that reads the same encoder.

    The ranking is of one selection against itself, so it says nothing about
    a wider one. Over all 146 TiSe2 scans at once eta falls below the bar
    altogether, correctly -- somewhere in those 146 it was moving *during* a
    scan, and a field that will not hold still inside one scan cannot be the
    axis that scan sits at.
    """
    paths = list(paths)
    if len(paths) < 2:
        return []
    # Keyed on the same (path, mtime, size) the readings underneath are, and
    # not on the names alone: a scan still being written to is one the
    # listing offers like any other, and on the names alone it would keep
    # whatever ranking its first few points happened to earn. Worth a cache
    # at all because the ranking is 14 ms over a 27 scan selection and every
    # redraw asks for it again, where the readings behind it are already
    # remembered and cost nothing the second time.
    stamps = []
    for name in sorted(str(path) for path in paths):
        try:
            stat = Path(name).stat()
            stamps.append((name, stat.st_mtime, stat.st_size))
        except OSError:
            stamps.append((name, None, None))
    key = tuple(stamps)
    if key in _TREND_FIELD_CACHE:
        return _TREND_FIELD_CACHE[key]
    pairs = [_baseline_numbers(path) for path in paths]
    common = set(pairs[0]).intersection(*pairs[1:]) if pairs else set()
    scored: list[tuple[float, str]] = []
    for name in common:
        readings = [reading[name] for reading in pairs]
        if not all(
            np.isfinite(before) and np.isfinite(after)
            for before, after in readings
        ):
            continue
        values = [(before + after) / 2.0 for before, after in readings]
        across = max(values) - min(values)
        if across <= 0.0:
            continue
        within = max(abs(after - before) for before, after in readings)
        floor = within + BASELINE_TREND_NOISE * max(
            abs(value) for value in values
        )
        if floor <= 0.0 or across / floor > BASELINE_TREND_SNR:
            scored.append((across / floor if floor > 0.0 else np.inf, name))
    # By score, then by name, so that the aliases reading one encoder -- and
    # they are legion here -- come out in a stable order rather than
    # whichever the set happened to yield.
    scored.sort(key=lambda entry: (-entry[0], entry[1]))
    fields = [name for _score, name in scored]
    _TREND_FIELD_CACHE[key] = fields
    return fields


# The least a field must move across a series to count as stepped, in its
# own units, whatever its noise says. The noise bar alone is relative to the
# value, and so all but vanishes near zero: huber_hp_sample_tilt read
# -0.000301, -0.000303, -0.000303 over scans 210-212 of Kb_comm/NdFeB with no
# spread inside any of them, which is three readings of one setting and was
# being offered as the thing they were plotted against.
SERIES_STEP_MIN = 1e-5


def _stepped(readings: list[tuple[float, float]]) -> float | None:
    """How clearly a field was stepped across scans, or ``None`` if not.

    *readings* is one ``(value, spread within the scan)`` per scan. The
    score is the move across the scans over the larger of that spread and
    BASELINE_TREND_NOISE of the value, and it must clear BASELINE_TREND_SNR:
    the bar :func:`baseline_trend_fields` sets, so a field held still in
    each scan and moved between them passes, and the scanned motor -- whose
    spread inside one scan is its whole range -- does not. A move under
    :data:`SERIES_STEP_MIN` is not a step at all.
    """
    values = [value for value, _spread in readings]
    across = max(values) - min(values)
    if across < SERIES_STEP_MIN:
        return None
    within = max(spread for _value, spread in readings)
    floor = within + BASELINE_TREND_NOISE * max(abs(v) for v in values)
    if floor <= 0.0:
        return np.inf
    score = across / floor
    return score if score > BASELINE_TREND_SNR else None


def series_parameters(
    paths: list[Path], stream: str = PRIMARY_STREAM
) -> list[tuple[str, str]]:
    """What a series of scans could be plotted against, best first.

    The fields of *stream* and of the baseline that were stepped from one
    scan to the next -- held still inside each, moved between them -- as
    ``(name, source)``, source being *stream* or ``"baseline"``. Both are
    scored alike (see :func:`_stepped`) and merged by score, so whichever
    motor was deliberately driven leads wherever it was recorded. A name in
    both is offered once, from the stream, which is read point by point.
    Fewer than two scans gives ``[]``.
    """
    paths = list(paths)
    if len(paths) < 2:
        return []
    scored: dict[str, tuple[float, str]] = {}
    baselines = [_baseline_numbers(path) for path in paths]
    for name in set(baselines[0]).intersection(*baselines[1:]):
        pairs = [reading[name] for reading in baselines]
        if not all(np.isfinite(a) and np.isfinite(b) for a, b in pairs):
            continue
        score = _stepped([((a + b) / 2.0, abs(b - a)) for a, b in pairs])
        if score is not None:
            scored[name] = (score, "baseline")
    streams = [stream_statistics(path, stream) for path in paths]
    for name in set(streams[0]).intersection(*streams[1:]):
        score = _stepped([reading[name] for reading in streams])
        if score is not None:
            scored[name] = (score, stream)
    ranked = sorted(scored.items(), key=lambda item: (-item[1][0], item[0]))
    return [(name, source) for name, (_score, source) in ranked]


def lockin_groups(paths: list[Path]) -> list[list[Path]]:
    """Gather lock-in scans into the sets that reduce together.

    A lock-in scan needs two field settings and a single-pass one has only
    the one: 235 sits at +30.02 A and 236 at -29.96 A, and they are a single
    measurement written to two files. So the field is stepped *between* files
    and the reduction has to join them, which is only sound where the files
    are the same measurement -- same spot on the sample, same temperature.
    That is the key, read from each scan's baseline through
    :data:`GROUP_FIELDS`. A scan that stepped the field inside itself (237,
    238) is left on its own: it already has both settings, and a partner
    would only dilute it.

    Each quantity is clustered across the selection with
    :func:`collect_uniques` at its own tolerance and every scan assigned to
    the nearest surviving value, so the grouping does not depend on which
    scan was looked at first. The tolerances are the measured gaps: within a
    group the positions agree to four decimals and the temperature drifts by
    up to 0.91 K, while between groups the positions differ by 0.02 mm and
    0.5 deg and the temperature by 19.8 K.

    The field itself is deliberately not in the key. The two halves of one
    pair sit at +30.02 and -29.96 A, so binning on the magnitude would split
    the very pair being looked for.

    The temperature tolerance cannot go below the drift it has to survive, so
    a series stepped finer than 2 K would chain into one group. Nothing here
    can tell that from a real pair; the status bar names each group's
    temperature so it can be seen, and selecting fewer scans splits it.

    Groups come back in the order their first scan appears, which is the
    table's own order.
    """
    pooled = [
        path for path in paths if MAGNET_FIELD not in reduce_channels(path)
    ]
    readings = {
        str(path): baseline_values(path, tuple(GROUP_FIELDS)) for path in pooled
    }
    settings: dict[str, np.ndarray] = {}
    for name, atol in GROUP_FIELDS.items():
        measured = [
            reading[name] for reading in readings.values() if name in reading
        ]
        if measured:
            settings[name] = collect_uniques(np.array(measured), atol)

    groups: dict[object, list[Path]] = {}
    for path in paths:
        reading = readings.get(str(path), {})
        if any(name not in reading for name in GROUP_FIELDS):
            # Either the field is already stepped inside this file, or the
            # baseline does not say where the scan was. Neither can be
            # pooled, and a scan reduced alone reports itself.
            key: object = ("alone", str(path))
        else:
            key = tuple(
                int(np.argmin(np.abs(settings[name] - reading[name])))
                for name in GROUP_FIELDS
            )
        groups.setdefault(key, []).append(path)
    return list(groups.values())


def scan_signature(path: Path) -> tuple | None:
    """What a scan has to share with another before it can be a repeat of it.

    The plan and the motors it stepped, taken from the metadata rather than
    the columns: two scans that moved different things are not repeats of one
    another however alike their numbers look. ``None`` where the scan stepped
    nothing -- a ``count`` has no shape to repeat, and the 32 of them in one
    directory here would otherwise read as a single measurement taken 32
    times, their row counts running from 1 to 600.
    """
    info = read_scan_info(path)
    motors = tuple(name for name, *_ in info["ranges"])
    return (info["plan"], motors) if motors else None


def sample_atol(name: str) -> float:
    """How far *name* may move with the sample still counting as unmoved."""
    for stage in SAMPLE_STAGES:
        if name in stage:
            return stage[name]
    return TEMPERATURE_ATOL


def scan_groups(paths: list[Path]) -> list[list[Path]]:
    """Gather the selection into the sets that are one measurement repeated.

    Three things have to agree. The plan and the motors, from
    :func:`scan_signature`. Where the sample sat and how cold it was, read
    from the baseline through :data:`SAMPLE_STAGES` -- which is what tells
    repeats from a series, 174, 175 and 176 being the same energy scan with
    the sample stepped 0.2 mm between them. And the points themselves, which
    only the curves can answer and :func:`same_grid` settles later.

    Each quantity is clustered across the selection with
    :func:`collect_uniques` at its own tolerance and every scan then assigned
    to the nearest surviving value, so the grouping does not depend on which
    scan happened to be looked at first. Groups come back in the order their
    first scan appears, which is the table's own order.

    A scan whose baseline carries no whole stage is left on its own rather
    than pooled on the temperature alone. That is the conservative way round:
    an endstation nobody has listed here draws its scans separately, which is
    what the viewer does today, instead of averaging a series into one curve
    that looks clean and is not one measurement.
    """
    readings: dict[str, dict[str, float]] = {}
    for path in paths:
        for stage in SAMPLE_STAGES:
            reading = baseline_values(path, tuple(stage))
            if len(reading) == len(stage):
                reading.update(baseline_values(path, (TEMPERATURE_FIELD,)))
                readings[str(path)] = reading
                break
    settings: dict[str, np.ndarray] = {}
    for name in {name for reading in readings.values() for name in reading}:
        measured = [
            reading[name] for reading in readings.values() if name in reading
        ]
        settings[name] = collect_uniques(np.array(measured), sample_atol(name))

    groups: dict[object, list[Path]] = {}
    for path in paths:
        signature = scan_signature(path)
        reading = readings.get(str(path))
        if signature is None or reading is None:
            # Nothing to repeat, or nothing saying where it was measured.
            key: object = ("alone", str(path))
        else:
            key = (
                signature,
                tuple(
                    (
                        name,
                        int(np.argmin(np.abs(settings[name] - reading[name]))),
                    )
                    for name in sorted(reading)
                ),
            )
        groups.setdefault(key, []).append(path)
    return list(groups.values())


def curve_step(x: np.ndarray) -> float:
    """The typical distance between one point of *x* and the next.

    The median rather than the span over the count: a list scan need not
    step evenly, and one long jump back to the start would make every real
    step look small beside it. Zero where nothing moved.
    """
    gaps = np.abs(np.diff(np.asarray(x, dtype=float)))
    gaps = gaps[np.isfinite(gaps) & (gaps > 0)]
    return float(np.median(gaps)) if gaps.size else 0.0


def same_grid(x_a: np.ndarray, x_b: np.ndarray) -> bool:
    """Whether two scans measured the same points, to within half a step.

    Compared row by row over the overlap, so a scan stopped part way is
    still the same grid as far as it got. The tolerance is a fraction of the
    scan's own step rather than an absolute distance, there being no one
    figure that suits an energy in keV and an angle in degrees at once; see
    :data:`SAME_X_STEPS` for where the half comes from. With no step to
    scale by -- one point, or a column that never moved -- the comparison
    falls back to exact, as the spectrum viewer's copy of this did.
    """
    rows = min(np.size(x_a), np.size(x_b))
    if rows < 1:
        return False
    first = np.asarray(x_a, dtype=float)[:rows]
    second = np.asarray(x_b, dtype=float)[:rows]
    shared = np.isfinite(first) & np.isfinite(second)
    if not shared.any():
        return False
    step = max(curve_step(first), curve_step(second))
    if not step:
        return bool(np.allclose(first[shared], second[shared]))
    gap = float(np.max(np.abs(first[shared] - second[shared])))
    return gap <= SAME_X_STEPS * step


def _unit_tag(tags: dict[str, str], paths: list[Path]) -> str:
    """One name for the scans a reduction ran on: ``236``, ``235+236``, ``228-231``.

    A consecutive run collapses to its ends, which is what the macros write:
    ``current_pattern=[1, -1, -1, 1]`` is four scans in a row and naming all
    four would fill the legend. One scan keeps its bare number, so nothing
    the dichro reduction draws is renamed.
    """
    names = [tags[str(path)] for path in paths]
    if len(names) == 1:
        return names[0]
    numbers = [int(name) for name in names if name.isdigit()]
    if len(numbers) == len(names) and numbers == list(
        range(numbers[0], numbers[0] + len(numbers))
    ):
        return f"{names[0]}-{names[-1]}"
    return "+".join(names)


def contrast_units(paths: list[Path]) -> list[tuple[str, list[Path], str]]:
    """What each reduction runs on: ``(tag, paths, mode)``, in the table's order.

    A dichro scan is its own unit, as it always was. Lock-in scans are
    gathered by :func:`lockin_groups`, because the field they need stepped is
    commonly stepped between files rather than inside one.
    """
    tags = scan_tags(paths)
    units: list[tuple[str, list[Path], str]] = []
    grouped: dict[str, list[Path]] = {}
    for group in lockin_groups(
        [path for path in paths if reduce_mode(path) == MODE_LOCKIN_POL]
    ):
        for path in group:
            grouped[str(path)] = group
    for path in paths:
        group = grouped.get(str(path))
        if group is None:
            units.append((tags[str(path)], [path], MODE_DICHRO))
        elif str(group[0]) == str(path):
            # Emitted once, where its first member comes up, so the units
            # follow the order the scans are listed in.
            units.append((_unit_tag(tags, group), group, MODE_LOCKIN_POL))
    return units


def averaged_units(
    units: list[tuple[str, list[Path], str]], paths: list[Path]
) -> tuple[list[tuple[str, list[Path], str]], list[str]]:
    """Join the units that are one measurement repeated into one unit each.

    Pooled and reduced once rather than reduced apart and meaned after: the
    reducers already take the mean of every point that fell in one energy
    and field bin (``np.nanmean`` of each group, ``xmucd_reduce.py:262``),
    so handing them the repeats' columns together *is* the reference's own
    averaging. The two agree point for point where the repeats are even, and
    where they are not -- a scan stopped part way -- pooling is the better
    answer, weighing the points it actually has instead of letting a short
    curve count for as much as a whole one. It also needs no new arithmetic:
    235 and 236 are already joined this way.

    Two units are the same measurement when :func:`scan_groups` puts every
    one of their scans in one group and they reduce in the same mode. The
    grid test that curves-mode averaging applies is deliberately not made
    here: the reduction bins by energy *value*, so repeats that visited
    their points in a different order still pool correctly.

    Returns the units to reduce and the names of those that were joined.
    """
    where = {
        str(path): index
        for index, group in enumerate(scan_groups(paths))
        for path in group
    }
    tags = scan_tags(paths)
    pooled: dict[object, list[tuple[str, list[Path], str]]] = {}
    for unit in units:
        _tag, members, mode = unit
        # Keyed on the set of groups the unit's scans fall in, not on one of
        # them, so a unit the two groupings disagree about -- lockin_groups
        # joining what scan_groups separates -- pools only with a unit that
        # straddles the same pair rather than being forced into either.
        key = (
            mode,
            frozenset(where.get(str(path), str(path)) for path in members),
        )
        pooled.setdefault(key, []).append(unit)
    joined: list[tuple[str, list[Path], str]] = []
    names: list[str] = []
    for members in pooled.values():
        if len(members) == 1:
            joined.append(members[0])
            continue
        together = [path for _tag, unit, _mode in members for path in unit]
        tag = _unit_tag(tags, together)
        joined.append((tag, together, members[0][2]))
        names.append(tag)
    return joined, names


def read_contrast_columns(
    paths: list[Path],
    mode: str,
    detector: str,
    monitor: str,
    drop_spikes: bool = False,
) -> tuple[dict[str, np.ndarray], list[str], int]:
    """The columns one reduction runs on, joined over *paths*, and what is missing.

    Keyed by the reducers' own argument names rather than by field name, so a
    lock-in unit and a dichro scan come back in the same shape and the caller
    need only pick which reducer to hand them to.

    The lock-in ``step`` is the magnet: :data:`MAGNET_FIELD` where the scan
    stepped it within one file, and otherwise a constant column at the
    baseline reading. That substitution is the whole of why 235 and 236
    reduce together -- see :func:`lockin_groups`.

    Each file's columns are cut to its own shortest before being joined. A
    scan stopped part way leaves its last point a column short, and squaring
    that off only at the end would slide every later file against its own
    energies.

    With *drop_spikes* the rows where the beam was gone are left out, counted
    into the third return value. They go before the reducer rather than after
    it because the reducer averages every raw row sharing an energy: by the
    time it has run, one dead row of four has already become the whole bin's
    answer. Taken out here the bin simply averages the three that remain, so
    all 129 energies of scans 239-242 survive having a point removed.

    Dichro is the one case where an energy can go with the row. Its four
    quadrants are each averaged separately and :func:`reduce_dichro` keeps
    only the energies holding all four, so a row alone in its quadrant takes
    that energy with it -- scan 96 falls to 106 energies of 107 if the row at
    E = 7.24344 goes, and scan 98 to 43 of 44. Most quadrants hold two points
    and lose nothing; the lock-in scans above hold four. The energy is dropped
    rather than drawn from three quadrants because three cannot be reduced at
    all: every contrast is a difference between pairs of them.

    Each file is judged on its own column, which is what :func:`lone_dropouts`
    needs -- its own median, and its own rows either side.

    ``OSError`` propagates, as it does out of :func:`read_stream`.
    """
    lockin = mode == MODE_LOCKIN_POL
    fields = (
        [ENERGY_FIELD, *LOCKIN_FIELDS] if lockin else list(REDUCE_FIELDS)
    ) + [detector, monitor]
    parts: dict[str, list[np.ndarray]] = {}
    missing: list[str] = []
    removed = 0
    for path in paths:
        # Always primary, whatever the Stream box says. These are raw
        # per-point columns and a reduced stream holds a quarter of them with
        # the quadrants already averaged away -- yet scan 98 opens on
        # dichro_monitor, so reading the stream on screen would fail on one
        # of the two scans this was written for.
        data = read_stream(path, [*fields, MAGNET_FIELD], PRIMARY_STREAM)
        absent = [name for name in fields if name not in data]
        if lockin and MAGNET_FIELD not in data:
            setting = baseline_values(path, (MAGNET_FIELD,)).get(MAGNET_FIELD)
            if setting is None:
                absent.append(MAGNET_FIELD)
        if absent:
            missing += [name for name in absent if name not in missing]
            continue
        columns = {
            "energy": data[ENERGY_FIELD],
            "detector": data[detector],
            "monitor": data[monitor],
        }
        if lockin:
            columns["ac"] = data[AC_FIELD] - data[ACOFF_FIELD]
            columns["step"] = (
                data[MAGNET_FIELD]
                if MAGNET_FIELD in data
                else np.full(data[ENERGY_FIELD].size, setting)
            )
        else:
            columns["pr"] = data[PR_FIELD]
            columns["step"] = data[MAGNET_FIELD]
        size = min(column.size for column in columns.values())
        keep: slice | np.ndarray = slice(None)
        if drop_spikes:
            gone = lone_dropouts(columns["monitor"][:size])
            removed += int(gone.sum())
            keep = ~gone
        for name, column in columns.items():
            parts.setdefault(name, []).append(column[:size][keep])
    if missing:
        return {}, missing, 0
    return (
        {name: np.concatenate(columns) for name, columns in parts.items()},
        [],
        removed,
    )


def _half_max_crossing(
    x: np.ndarray, y: np.ndarray, half: float, start: int, stop: int, step: int
) -> float | None:
    """Linearly-interpolated X where *y* first crosses *half*, walking from
    *start* to (but not including) *stop* in steps of *step*."""
    i = start
    while i != stop:
        j = i + step
        yi, yj = y[i], y[j]
        if yi == half:
            return x[i]
        if (yi > half) != (yj > half):
            frac = (half - yi) / (yj - yi)
            return x[i] + frac * (x[j] - x[i])
        i = j
    return None


def curve_stats(x: np.ndarray, y: np.ndarray) -> dict[str, float | None]:
    """Max/min (with position), FWHM center/width and area, for one curve.

    ``center``/``fwhm`` come from linearly-interpolated crossings of the
    half-max level (halfway between the curve's min and max) either side of
    the peak -- the same convention tools like SPEC's peak search use --
    rather than a fit, so they are ``None`` when the peak sits at an end of
    the data (no crossing on that side). :func:`polartools.dichro_maps.peak_fwhm`
    measures half maximum from zero instead, for line cuts about zero.

    These are the table's "Center"/"FWHM" columns. ``peak_fit`` below
    answers the same two questions by fitting a model instead, and fills
    the separate "Fit center"/"Fit FWHM" columns. The two disagree on real
    data and are both right: the crossings sit on a curve that still has
    its background under it, while the fit takes a sloping background out
    first, so on scan 32 the crossings give 0.0421 where the fit gives
    0.0447.

    ``area``/``net_area`` are trapezoidal integrals over the whole curve,
    the second one above the straight line joining its first and last
    points. Both are signed, so a contrast that runs negative integrates
    negative.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    finite = np.isfinite(x) & np.isfinite(y)
    x, y = x[finite], y[finite]

    stats: dict[str, float | None] = {
        "max_y": None,
        "max_x": None,
        "min_y": None,
        "min_x": None,
        "center": None,
        "fwhm": None,
        "area": None,
        "net_area": None,
    }
    if x.size == 0:
        return stats

    imax = int(np.argmax(y))
    imin = int(np.argmin(y))
    stats["max_y"], stats["max_x"] = y[imax], x[imax]
    stats["min_y"], stats["min_x"] = y[imin], x[imin]

    half = (y[imax] + y[imin]) / 2.0
    left = _half_max_crossing(x, y, half, imax, 0, -1)
    right = _half_max_crossing(x, y, half, imax, len(x) - 1, 1)
    if left is not None and right is not None:
        stats["center"] = (left + right) / 2.0
        stats["fwhm"] = abs(right - left)

    # Two points to make a trapezoid from. One gets no area rather than a
    # zero: an integral over a single reading is zero in the arithmetic but
    # says nothing, and the table shows None as a blank cell, which is the
    # honest answer. Sorted ascending first, and that is correctness rather
    # than tidiness -- a scan started at the top of an edge steps downwards
    # (171 and 173 both run 7.30399 to 7.19292 keV) and integrating one as
    # read silently returns the negative: 171's LockAC gives -290364 that
    # way against +290364 sorted. Sorted into locals, never in place: the
    # caller's x is shared between a scan's curves and is what the export
    # groups its columns by.
    if x.size >= 2:
        order = np.argsort(x, kind="stable")
        xs, ys = x[order], y[order]
        stats["area"] = float(_trapezoid(ys, xs))
        # Both ends at one X leaves no line to draw -- and no width to
        # integrate over either, so the raw area is already 0. Blank, not a
        # copy of it, so the column never claims a background was removed.
        if xs[-1] != xs[0]:
            slope = (ys[-1] - ys[0]) / (xs[-1] - xs[0])
            stats["net_area"] = float(
                _trapezoid(ys - (ys[0] + (xs - xs[0]) * slope), xs)
            )
    return stats


# The peak shapes "Fit" can use, each normalised to unit height and -- this
# is the part worth getting right -- parameterised by its FWHM directly
# rather than by a sigma or a half-width. A Gaussian's sigma is the FWHM
# over 2.355 and a Lorentzian's gamma is half of it, so carrying the native
# parameter would mean three conversions going in to seed the fit and three
# coming back out to report it, including the squared Lorentzian's
# 2*gamma*sqrt(sqrt(2)-1), which is the kind of constant that gets typed
# wrong once and never noticed. This way the seed and the answer are both
# just the width. Another shape is one more line here.
def _peak_gauss(x: np.ndarray, centre: float, fwhm: float) -> np.ndarray:
    return np.exp(-4.0 * np.log(2.0) * ((x - centre) / fwhm) ** 2)


def _peak_lorentzian(x: np.ndarray, centre: float, fwhm: float) -> np.ndarray:
    return 1.0 / (1.0 + 4.0 * ((x - centre) / fwhm) ** 2)


def _peak_lorentzian2(x: np.ndarray, centre: float, fwhm: float) -> np.ndarray:
    root = 4.0 * (np.sqrt(2.0) - 1.0) * ((x - centre) / fwhm) ** 2
    return 1.0 / (1.0 + root) ** 2


# Lorentzian and Gaussian at one shared FWHM, which is the whole trick of
# the pseudo-Voigt: both are already unit height at the centre and already
# half height at centre +/- fwhm/2, so any mix of them is too, and the
# blend keeps that FWHM without a correction term. *eta* is lmfit's
# ``fraction``, the Lorentzian share of the **area** -- 1 is the pure
# Lorentzian, 0 the pure Gauss -- and it is fitted rather than assumed,
# which is what PEAK_MIX below arranges. Until the fits moved to lmfit it
# was the share of the *height*; the two agree at either end and nowhere
# between, a Lorentzian being half as wide again in area as a Gauss of the
# same height and width -- a height share of a half is an area share of
# 0.596. Weighted here so the blend still stands at unit height.
def _peak_pseudo_voigt_mixed(
    x: np.ndarray, centre: float, fwhm: float, eta: float
) -> np.ndarray:
    area = _pseudo_voigt_area(eta)
    return area * (
        eta / LORENTZ_AREA * _peak_lorentzian(x, centre, fwhm)
        + (1.0 - eta) / GAUSS_AREA * _peak_gauss(x, centre, fwhm)
    )


# The mixing the fixed shape is held at: the two halves at equal *height*,
# which is the shape this viewer has always meant by "Pseudo-Voigt" and
# what its fits reported before lmfit, kept so that they report the same
# numbers now. In lmfit's area convention that is not a half but
# LORENTZ_AREA / (LORENTZ_AREA + GAUSS_AREA), 0.596.
PEAK_MIX_FIXED = LORENTZ_AREA / (LORENTZ_AREA + GAUSS_AREA)


# The same shape with the mixing held fixed: where the fit starts, and
# what it falls back to when a free eta will not stand. Kept as a function
# of three parameters of its own because that is the signature PEAK_SHAPES
# promises and that every shape without a mixing has.
def _peak_pseudo_voigt(x: np.ndarray, centre: float, fwhm: float) -> np.ndarray:
    return _peak_pseudo_voigt_mixed(x, centre, fwhm, PEAK_MIX_FIXED)


def _pseudo_voigt_area(eta: float) -> float:
    """The mix's own integral, at unit height and unit FWHM.

    With *eta* the share of the area, the height is the area times the sum
    of each half's height per unit area, so this is the reciprocal of that
    sum -- the two closed forms above and no quadrature, which is how a
    fitted mixing reaches the "Fit area" column. lmfit's ``amplitude`` is
    the same number times the height and width; the fits read it from
    there. At :data:`PEAK_MIX_FIXED` this is the mean of the two pure
    shapes' integrals, which is what the fixed shape has always carried.
    """
    return float(1.0 / ((1.0 - eta) / GAUSS_AREA + eta / LORENTZ_AREA))


# Each shape is paired with the integral of its own function over the whole
# line, at unit height and unit FWHM, so that a new shape cannot be added
# with its area quietly left out. These are closed forms, checked against a
# trapezoid of the function itself: the Gaussian and the square agree to
# nine figures, the Lorentzian only to four, the rest being tail that a
# numeric check truncated at 4000 half-widths has still not collected. That
# same heavy tail is what the "Fit area" column carries -- see peak_fit.
PEAK_SHAPES = {
    "Gauss": (_peak_gauss, float(np.sqrt(np.pi / (4.0 * np.log(2.0))))),
    "Lorentzian": (_peak_lorentzian, float(np.pi / 2.0)),
    "Lorentzian squared": (
        _peak_lorentzian2,
        float(np.pi / (4.0 * np.sqrt(np.sqrt(2.0) - 1.0))),
    ),
    # The two above it at equal heights. Its area comes from the same
    # function the fitted mixing uses, so the two cannot drift apart.
    "Pseudo-Voigt": (_peak_pseudo_voigt, _pseudo_voigt_area(PEAK_MIX_FIXED)),
}
# The lmfit model each shape is fitted with -- see polartools.peak_models.
# The functions above draw the answer and these find it; they are the same
# curves, which the tests hold them to.
PEAK_MODELS = {
    "Gauss": Model.Gaussian,
    "Lorentzian": Model.Lorentzian,
    "Lorentzian squared": Model.Lorentzian2,
    "Pseudo-Voigt": Model.PseudoVoigt,
}
# Each fitted value's uncertainty, keyed as the value is with "_err" on the
# end, mapped to the lmfit parameter whose standard error it is. lmfit's
# own: one sigma from the covariance, scaled by the reduced chi-square, and
# propagated through the constraint for the area, which is not solved for
# directly. None wherever lmfit could not estimate one -- a singular
# covariance, typically a parameter the data does not constrain.
PEAK_ERRORS = {
    "fit_center_err": "center",
    "fit_fwhm_err": "fwhm",
    "fit_height_err": "height",
    "fit_area_err": "amplitude",
    "fit_eta_err": "fraction",
}
# The shapes that carry a mixing parameter of their own, paired with the
# area factor as a function of it. Being listed here is what tells both
# fitters to spend a fourth parameter a component on that shape; a shape
# absent from it is solved on three, exactly as all four were before, and
# only a shape listed here is given the "Fit eta" column.
#
# Both fitters also solve the fixed shape and keep whichever scores
# better, so the extra parameter cannot cost anything, and a free eta is
# refused outright unless it lands clear of its two ends: a mixing resting
# on 0 or 1 is the solver saying "pure Gauss" or "pure Lorentzian" rather
# than measuring a blend, and both of those are in the combo already.
#
# Measured on the scans the tooltips name. It is kept where it buys
# something -- scan 31's derivative at two peaks goes 0.996363 to
# 0.997166 at eta 0.767 and 0.857, scan 34 goes 0.998357 to 0.999409 at
# 0.894 and 0.104 -- and refused where it does not: scan 32 at two peaks
# runs its first component to the 1.000 rail, and scan 109 drives one
# component under the step size. (Those etas are area shares, converted
# from the height shares they were measured as -- 0.690, 0.802, 0.851
# and 0.073 -- which describe the same fit.) Those two fall back to the
# fixed shape,
# report precisely the fit they reported before and leave the eta cell
# blank, which is the honest reading and is why the fallback exists at
# all rather than letting one of the three cases "Multi" is for decline.
PEAK_MIX = {
    "Pseudo-Voigt": (_peak_pseudo_voigt_mixed, _pseudo_voigt_area),
}
# How far clear of either of its two ends a fitted mixing has to land
# before it is read as a measurement rather than as the solver resting
# against a wall. Small on purpose, because the wall is the only thing
# being detected: a bounded least squares that wants to be outside its
# box stops hard against it, and scan 32 at two peaks stops at one ulp
# below 1 -- a plain "strictly less than 1" lets that straight through
# and prints 1.000 as though it had been measured. A mixing genuinely
# near a pure shape is a different statement and is nowhere near this
# close; it is reported as whatever number it is.
PEAK_MIX_RAIL = 1e-6
# Below this many finite points a five-parameter fit is not measuring
# anything: over 200 six-point curves of pure noise, five parameters scored
# a median R2 of 0.71, one in twenty above 0.99 and the best a flat 1.0000.
# Seven leaves two degrees of freedom, which is thin but honest, and the
# sanity gate below is what actually does the rejecting.
PEAK_FIT_MIN_POINTS = 7
# How far above the data's own range a fitted peak may stand before it is
# read as a solver artefact rather than a signal. Generous on purpose --
# a real peak sits inside the data range, so ten times it is already far
# past anything physical -- but finite, which is the point: see peak_fit.
PEAK_FIT_MAX_HEIGHT = 10.0
# How prominent a bump must be, as a fraction of the data's own Y range,
# before find_peaks offers it as a starting point for one of "Multi"'s
# components. A seed and nothing more: a bump it passes over can still be
# fitted -- scan 34's second peak is not a local maximum at all, and is
# found by the padding in _peak_seeds -- and one it offers can still be
# turned down by the gate afterwards.
PEAK_SEED_PROMINENCE = 0.05
# Bounded least squares walks to its answer in much smaller steps than the
# unbounded fit peak_fit does, and with three parameters a component there
# are a good many more of them to take. Generous rather than measured: the
# failure mode is a fit lmfit reports as unsuccessful and a blank row.
PEAK_FIT_MULTI_MAXFEV = 60000


def _peak_errors(params, prefix: str = "") -> dict[str, float | None]:
    """The ``fit_*_err`` keys off one fitted peak's lmfit parameters.

    *prefix* picks the component out of a "Multi" fit. A parameter the
    model lacks -- the mixing, on every shape but one -- or one lmfit gave
    no finite standard error reads ``None``, the blank cell.
    """
    errors: dict[str, float | None] = {}
    for key, name in PEAK_ERRORS.items():
        par = params.get(prefix + name)
        err = None if par is None or par.stderr is None else float(par.stderr)
        errors[key] = err if err is not None and np.isfinite(err) else None
    return errors


def _peak_mix_refine(
    xs: np.ndarray,
    ys: np.ndarray,
    model: Model,
    start: tuple[float, float, float, float, float],
    span: float,
    spread: float,
    step: float,
):
    """Re-solve one fitted peak with the shape's mixing set free.

    *model* is the shape's lmfit model and *start* is what
    :func:`peak_fit` already has -- height, centre, FWHM, slope, offset.
    The mixing is seeded where the fixed shape holds it
    (:data:`PEAK_MIX_FIXED`), so the six-parameter solve starts from the
    five-parameter answer with only the mixing left to find.

    Returns the refined lmfit ``ModelResult``, or ``None`` for "keep the
    answer you had". That happens when the solver gives up, when the
    refined peak fails any of the four geometric tests ``peak_fit`` has
    just applied -- a freed mixing can trade width against shape and walk
    out of them -- or when the mixing does not land strictly between its
    own two ends, which PEAK_MIX explains.

    Unbounded, like the fit it refines. Bounding it would mean either a
    trust region in place of Levenberg-Marquardt, moving every other
    parameter along with the mixing, or lmfit's change of variable, under
    which a mixing that wants to be outside its ends creeps towards them
    and stops short of the rail test; the ends are tested here afterwards
    instead, exactly as the geometry already is.
    """
    height, centre, fwhm, line_slope, line_offset = start
    try:
        # As peak_fit: catch_warnings only saves and restores the filter
        # state, and the simplefilter is what silences the overflow
        # warnings numpy prints straight to stderr.
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            result = fit_peaks(
                xs,
                ys,
                [(height, centre, fwhm)],
                model,
                slope=line_slope,
                intercept=line_offset,
                fraction=PEAK_MIX_FIXED,
                max_nfev=20000,
            )
    except (RuntimeError, ValueError, np.linalg.LinAlgError):
        return None
    if not result.success:
        return None
    values = result.params
    height, centre, fwhm, line_slope, line_offset, eta = (
        values[name].value
        for name in (
            "height",
            "center",
            "fwhm",
            "slope",
            "intercept",
            "fraction",
        )
    )
    if not np.all(
        np.isfinite([height, centre, fwhm, line_slope, line_offset, eta])
    ):
        return None
    if not xs[0] <= centre <= xs[-1]:
        return None
    if not 0.0 < fwhm <= span:
        return None
    if abs(height) > PEAK_FIT_MAX_HEIGHT * spread:
        return None
    if fwhm < step:
        return None
    # Nothing holds this solve inside the two ends, so a mixing that
    # wants to be outside them lands outside and is refused here. The
    # same margin as the bounded path all the same, so that the two
    # report the same shapes as measured and the same ones as pure.
    if not PEAK_MIX_RAIL <= eta <= 1.0 - PEAK_MIX_RAIL:
        return None
    return result


def peak_fit(
    x: np.ndarray,
    y: np.ndarray,
    shape: str,
    fwhm_seed: float | None = None,
) -> dict[str, float | None]:
    """Fit *shape* plus a sloping line to one curve.

    The model is ``height * peak(x; center, fwhm) + slope * x + offset``,
    five parameters. The background is always sloping and never optional:
    on the rocking curves in TiSe2 (32 to 38) it runs 1754 counts down to
    476 across scan 32 alone, and fitting it lifts the mean R2 of the whole
    curve from 0.957 to 0.980 for a Gaussian -- 0.976 for a flat offset, so
    it is the slope that is bought and not merely a pedestal. (Those three
    are measured against the raw curve, which is not how ``fit_r2`` below
    is reckoned; they compare background models, not fits.) ``height`` is
    measured above that line, which is why it comes out below the curve's
    own maximum (46664 against 51863 on scan 32).

    Solved by lmfit (:func:`polartools.peak_models.fit_peaks`), with
    Levenberg-Marquardt, for the height and FWHM directly. Each of
    ``fit_center``, ``fit_fwhm``, ``fit_height``, ``fit_area`` and
    ``fit_eta`` has a ``_err`` partner: lmfit's one-sigma standard error,
    ``None`` where it could not estimate one -- see PEAK_ERRORS.

    Every value is ``None`` when no trustworthy fit came back, which the
    table shows as a blank row and the export writes as ``(none)``. That
    happens a great deal more often than it might seem it should, and
    deliberately: see the gate below.

    *fwhm_seed* is ``curve_stats``' crossing width when it found one. It is
    passed in rather than recomputed because the caller has just worked it
    out for the same curve.
    """
    stats: dict[str, float | None] = {
        "fit_center": None,
        "fit_fwhm": None,
        "fit_height": None,
        "fit_area": None,
        "fit_eta": None,
        "fit_r2": None,
        "fit_slope": None,
        "fit_offset": None,
        **dict.fromkeys(PEAK_ERRORS),
    }
    model = PEAK_MODELS.get(shape)
    if model is None:
        return stats

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    # Both, as curve_stats masks: an averaged curve carries a NaN pad in X
    # and a combined one carries NaN outside the overlap.
    finite = np.isfinite(x) & np.isfinite(y)
    x, y = x[finite], y[finite]
    if x.size < PEAK_FIT_MIN_POINTS:
        return stats
    # Sorted into locals, never in place, for the reason curve_stats gives:
    # the caller's x is shared between a scan's curves and is what the
    # export groups its columns by. Sorting matters here too -- 171 and 173
    # step downwards, and the end points below are read as first and last.
    order = np.argsort(x, kind="stable")
    xs, ys = x[order], y[order]
    span = float(xs[-1] - xs[0])
    # Every reading at one motor position: no span to fit along, and the
    # model grid the caller draws would be 400 copies of one point.
    if span <= 0.0:
        return stats

    # Seeded off the straight line through the end points. The largest
    # residual from it gives both the height and the position, and because
    # that residual keeps its sign a dip needs no special case at all --
    # it simply seeds a negative height and fits one.
    slope = (ys[-1] - ys[0]) / span
    offset = ys[0] - slope * xs[0]
    residual = ys - (slope * xs + offset)
    tallest = int(np.argmax(np.abs(residual)))
    width = fwhm_seed if fwhm_seed and fwhm_seed > 0.0 else span / 10.0

    try:
        # catch_warnings on its own only saves and restores the filter
        # state -- it suppresses nothing. The simplefilter is what silences
        # the RuntimeWarning from an overflowing np.exp on a bad step, which
        # would otherwise go straight to stderr. This file neither prints
        # nor logs.
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            result = fit_peaks(
                xs,
                ys,
                [(residual[tallest], xs[tallest], width)],
                model,
                slope=slope,
                intercept=offset,
                # The pseudo-Voigt starts as the fixed shape; the mixing
                # is set free afterwards, below. Ignored by the others.
                fraction=PEAK_MIX_FIXED,
                vary_fraction=False,
                max_nfev=20000,
            )
    except (RuntimeError, ValueError, np.linalg.LinAlgError):
        return stats
    if not result.success:
        return stats
    height, centre, fwhm, line_slope, line_offset = (
        float(result.params[name].value)
        for name in ("height", "center", "fwhm", "slope", "intercept")
    )

    # The gate. An unbounded five-parameter fit returns nonsense without
    # raising and without complaining: over 400 curves of pure noise, 76
    # came back with a negative width and 33 with a centre outside the data
    # entirely, and the table would have printed those to six figures. The
    # four tests are geometric and cost nothing.
    #
    # The last two are not tidiness. A tall narrow spike between two
    # readings passes the first two happily, and the plot cannot survive
    # it: matplotlib's relim() takes the model line as readily as the data,
    # so the Y axis scales to the spike and the real curve flattens onto
    # the axis. Before these two the worst model spanned 6.6e28 times the
    # data's own Y range; after them, under ten.
    if not np.all(np.isfinite([height, centre, fwhm, line_slope, line_offset])):
        return stats
    if not xs[0] <= centre <= xs[-1]:
        return stats
    if not 0.0 < fwhm <= span:
        return stats
    spread = float(ys.max() - ys.min())
    if spread <= 0.0 or abs(height) > PEAK_FIT_MAX_HEIGHT * spread:
        return stats
    # A peak narrower than the step size was never resolved -- the model is
    # interpolating between two readings, not measuring a width.
    step = float(np.median(np.diff(xs)))
    if fwhm < step:
        return stats

    # The mixing, for a shape that has one. Refined from the five
    # parameters above rather than solved alongside them from scratch, so
    # that a shape without a mixing goes through exactly the code it
    # always did, and so that a pseudo-Voigt whose mixing will not stand
    # still reports the fit it would have reported anyway -- the answer
    # already in hand is the fallback, at no extra solve.
    eta: float | None = None
    # One more parameter wants one more reading, keeping the two degrees
    # of freedom PEAK_FIT_MIN_POINTS was chosen to leave.
    if shape in PEAK_MIX and xs.size >= PEAK_FIT_MIN_POINTS + 1:
        refined = _peak_mix_refine(
            xs,
            ys,
            model,
            (height, centre, fwhm, line_slope, line_offset),
            span,
            spread,
            step,
        )
        if refined is not None:
            result = refined
            height, centre, fwhm, line_slope, line_offset, eta = (
                float(result.params[name].value)
                for name in (
                    "height",
                    "center",
                    "fwhm",
                    "slope",
                    "intercept",
                    "fraction",
                )
            )

    # R2 against the background-subtracted data, not the raw curve. With a
    # sloping line in the model the line otherwise explains most of the
    # variance by itself and the number stops discriminating: pure noise
    # scored 0.62 to 0.87 that way, which a reader would take for a real
    # fit. Taken over the peak alone, the same noise sits around 0.29 and
    # the rocking curves stay above 0.96. The residual is the whole
    # model's, the line being on both sides of it.
    base = line_slope * xs + line_offset
    target = ys - base
    ss_total = float(np.sum((target - target.mean()) ** 2))
    if ss_total > 0.0:
        ss_residual = float(np.sum((ys - result.best_fit) ** 2))
        stats["fit_r2"] = 1.0 - ss_residual / ss_total
    stats["fit_center"] = centre
    stats["fit_fwhm"] = fwhm
    stats["fit_height"] = height
    # Blank for every shape without a mixing, and for one whose mixing was
    # refused: in both the model drawn is the three-parameter shape, and a
    # printed 0.596 would read as a measurement when it is an assumption.
    stats["fit_eta"] = eta
    # The integrated intensity of the peak alone, the sloping line taken
    # off: height x FWHM x the shape's own integral, which is exact rather
    # than a sum over the drawn points -- lmfit's ``amplitude``. Deliberately
    # the whole line and not just the scanned range, so that the same peak
    # measured over a wider sweep reports the same intensity and the
    # repeats stay comparable -- which is the whole reason for fitting
    # them. The price is paid by the Lorentzian, 6 to 11% of whose area on
    # scans 32 to 38 lies in tails beyond where anybody actually measured;
    # the Gaussian extrapolates nothing worth printing and its square under
    # 1%. A dip fits a negative height and so reports a negative area,
    # exactly as the height column does, rather than pretending to an
    # intensity it does not have.
    stats["fit_area"] = float(result.params["amplitude"].value)
    stats["fit_slope"] = line_slope
    stats["fit_offset"] = line_offset
    stats.update(_peak_errors(result.params))
    # A mixing held fixed has no error to report, whatever lmfit carries.
    if eta is None:
        stats["fit_eta_err"] = None
    return stats


def fit_columns(mixed: bool) -> list[str]:
    """The fit headings, the mixing's among them only where it is fitted.

    One function so that the headings and the cells under them cannot be
    built from two different ideas of the order -- ``_set_stats_columns``
    and ``_update_stats_table`` both come here.
    """
    if not mixed:
        return list(STATS_FIT_COLUMNS)
    at = STATS_FIT_COLUMNS.index("Fit FWHM") + 1
    return STATS_FIT_COLUMNS[:at] + [STATS_MIX_COLUMN] + STATS_FIT_COLUMNS[at:]


def _blank_stats() -> dict[str, float | None]:
    """A statistics row with every curve column empty.

    For the per-peak rows "Multi" adds: a component of a fit has no curve
    of its own, so it has no maximum, no crossing width and no trapezoid.
    Built by asking ``curve_stats`` about no data rather than by listing
    its keys here, because ``_update_stats_table`` reads those columns by
    subscript -- a row missing one raises rather than showing a blank --
    and a list of them kept by hand is a list that drifts.
    """
    return curve_stats(np.empty(0), np.empty(0))


def _peak_seeds(
    xs: np.ndarray,
    ys: np.ndarray,
    peaks: int,
    step: float,
    peak,
    slope: float,
    offset: float,
    rises_first: bool,
) -> list[tuple[float, float, float]]:
    """Starting height, centre and width for each of *peaks* components.

    ``find_peaks`` is run over the data and over its negative, so a dip
    seeds as readily as a rise. That is the whole of the derivative case:
    the derivative of a peak is a lobe up then a lobe down, and seeding
    only maxima finds one of the two -- which is exactly the one-lobe trap
    the "Fit" tooltip has warned about on scans 32 to 38.

    Candidates are taken in order of prominence, and *rises_first* says
    whether every maximum is ranked ahead of every dip or the two signs
    are pooled. Neither order is right on its own, which is why the
    caller tries both and keeps the fit that scores better; the sort
    below says what each of them gets wrong.

    The widths come from ``find_peaks``' own ``widths`` rather than a
    fraction of the scan, and that is not a refinement. A tenth of the
    range on scan 31's derivative is about twice the true lobe width and
    wider than the gap between the lobes; seeded that way the solver
    walked off and returned no fit at all.
    """
    spread = float(np.max(ys) - np.min(ys))
    reach = float(xs[-1] - xs[0])
    found: list[tuple[int, float, float, float, float]] = []
    for rank, sign in ((0, 1.0), (1, -1.0)):
        # width=1 is the loosest setting that makes find_peaks report a
        # width at all; prominence is what keeps it off the noise.
        index, props = find_peaks(
            sign * ys, prominence=PEAK_SEED_PROMINENCE * spread, width=1
        )
        for i, rise, samples in zip(
            index, props["prominences"], props["widths"]
        ):
            found.append(
                (
                    rank,
                    float(rise),
                    sign * float(rise),
                    float(xs[i]),
                    max(float(samples) * step, 2.0 * step),
                )
            )
    # Each ordering has one shape it gets wrong, and they are not the
    # same shape, which is why both are tried.
    #
    # Pooling the signs on prominence alone sounds even-handed and is
    # not. The valley between two separate peaks is about as prominent as
    # the smaller of the two, so a single pool decides between them on a
    # margin of about a percent: a clean pair of Gaussians at 0.3 and
    # 0.65 loses on exactly that -- valley 59.05 against peak 58.30 --
    # and the fit then hangs a wide negative component off the left edge
    # and scores R2 0.955 with every gate below satisfied.
    #
    # Ranking every rise first settles that the way round the data means
    # it, and starves the derivative case instead, wherever the positive
    # side has a candidate to spare. Scan 35's derivative offers two
    # rises and two dips, and its second lobe is the most prominent thing
    # in the scan: taken rises first it is passed over for a 1.7e5 bump,
    # both components come back positive and R2 falls to 0.415, below
    # even the one-lobe fit this is all meant to replace.
    found.sort(
        key=lambda candidate: (
            candidate[0] if rises_first else 0,
            -candidate[1],
        )
    )
    seeds = [(h, c, w) for _rank, _rise, h, c, w in found[:peaks]]

    # Fewer candidates than asked for is the interesting case rather than
    # an error, and it is why the count has to be the user's to set: scan
    # 34's second peak hides under the falling flank of the first, so it
    # is not a local maximum and no peak finder will ever report it.
    #
    # The shortfall is seeded where the data departs furthest from what
    # has been seeded so far -- peak_fit's own trick of taking the largest
    # residual, applied once per missing component instead of once. Where
    # that residual keeps its sign a dip seeds a negative height and fits
    # one, exactly as it does there. Spreading the spare seeds evenly
    # across the scan instead was tried and is worse than it looks: on
    # scan 34 it lands an even third of the way along, to the *left* of
    # the one real candidate, and the fit settles for a 645-count
    # satellite out at 44.80 (R2 0.9818) rather than the shoulder at
    # 44.74 that is actually there (0.9926).
    width = (
        float(np.median([w for _k, _r, _h, _c, w in found])) if found else 0.0
    )
    if width <= 0.0:
        width = max(reach / 10.0, 2.0 * step)
    while len(seeds) < peaks:
        settled = slope * xs + offset
        for height, centre, fwhm in seeds:
            settled = settled + height * peak(xs, centre, fwhm)
        residual = ys - settled
        apart = int(np.argmax(np.abs(residual)))
        # A residual of nothing left to explain seeds no position worth
        # having, and two components on one point will not converge.
        if not np.isfinite(residual[apart]) or residual[apart] == 0.0:
            seeds.append((spread, float(xs[xs.size // 2]), width))
        else:
            seeds.append((float(residual[apart]), float(xs[apart]), width))
    return seeds


def _peak_solve(
    xs: np.ndarray,
    ys: np.ndarray,
    peaks: int,
    step: float,
    model: Model,
    seeds: list[tuple[float, float, float]],
    slope: float,
    offset: float,
    mixed: bool = False,
) -> tuple[float | None, list[dict], float, float] | None:
    """Solve one seeding and gate the answer, or ``None`` if it will not do.

    Returns ``(r2, components, slope, offset)``, each component a dict of
    ``fit_center``, ``fit_fwhm``, ``fit_height``, ``fit_area``,
    ``fit_eta`` and their ``_err`` partners, ordered by centre. ``None``
    is this seeding declined: the solver gave up, or came back with
    something the gates refuse, and the caller is free to try another
    seeding or to report no fit at all.

    *mixed* spends a fourth parameter a component on the mixing, for a
    shape that has one; left False, every component is solved on three --
    a pseudo-Voigt's mixing held at :data:`PEAK_MIX_FIXED` -- and its
    ``fit_eta`` comes back ``None``. The caller solves both ways and keeps
    the better answer -- see PEAK_MIX and ``peak_fit_multi``.

    Expects *xs* sorted, *step* and the data's span and range positive,
    and warnings already silenced -- ``peak_fit_multi`` sees to all four.
    """
    span = float(xs[-1] - xs[0])
    spread = float(ys.max() - ys.min())
    # Bounded, where peak_fit only checks afterwards. With several
    # components free at once there is always somewhere for a runaway to
    # hide, so the solver is held to the same geometry the gate below
    # tests: inside the data, and no taller than PEAK_FIT_MAX_HEIGHT times
    # the data's range. Bounds on the height and the width directly, which
    # is why fit_peaks solves for those two rather than lmfit's area and
    # sigma.
    #
    # The width is the one that deliberately falls short of its gate, at
    # a tenth of a step rather than a step. A bound is a place the solver
    # is allowed to sit, so a bound at the gate is a gate that can never
    # fire -- and it did not: scan 171's derivative, which is too ragged
    # for its own step size and which peak_fit declines outright, came
    # back as two components pinned at exactly one step and R2 0.17. Left
    # room beneath it, the solver goes under, the strict test below
    # catches it, and the two paths agree again. The bound is kept off
    # zero only because a width of nothing divides by nothing in every
    # shape in PEAK_SHAPES.
    #
    # The mixing, where it is free, is bounded by the two pure shapes it
    # blends -- outside them one of the halves turns negative and the
    # profile stops being a peak. Unlike the width, these two are
    # deliberately set *at* the gate rather than beyond it, and the margin
    # that lets the gate still fire is kept on the gate's side instead --
    # see PEAK_MIX_RAIL. A mixing resting on either wall is the solver
    # asking for a pure Gauss or a pure Lorentzian, which is what gets
    # caught. It starts where the fixed shape holds it, so the mixed solve
    # starts from the shape the fixed one would have fitted.
    #
    # A seed outside its bounds -- a padded seed on a short scan can be,
    # reach/10 being under one step wherever there are fewer than ten
    # readings -- is pulled onto the nearest one by lmfit itself.
    bounds = {
        "height": (-PEAK_FIT_MAX_HEIGHT * spread, PEAK_FIT_MAX_HEIGHT * spread),
        "center": (float(xs[0]), float(xs[-1])),
        "fwhm": (step / 10.0, span),
        "fraction": (0.0, 1.0),
    }
    try:
        result = fit_peaks(
            xs,
            ys,
            seeds,
            model,
            slope=slope,
            intercept=offset,
            fraction=PEAK_MIX_FIXED,
            vary_fraction=mixed,
            bounds=bounds,
            method="least_squares",
            max_nfev=PEAK_FIT_MULTI_MAXFEV,
        )
    except (RuntimeError, ValueError, np.linalg.LinAlgError):
        return None
    if not result.success:
        return None
    values = result.params
    line_slope = float(values["slope"].value)
    line_offset = float(values["intercept"].value)
    if not np.isfinite(line_slope) or not np.isfinite(line_offset):
        return None

    found: list[dict] = []
    for k in range(peaks):
        prefix = "" if peaks == 1 else f"p{k + 1}_"
        height = float(values[prefix + "height"].value)
        centre = float(values[prefix + "center"].value)
        fwhm = float(values[prefix + "fwhm"].value)
        eta = float(values[prefix + "fraction"].value) if mixed else None
        if not np.all(np.isfinite([height, centre, fwhm])) or (
            eta is not None and not np.isfinite(eta)
        ):
            return None
        # peak_fit's four geometric tests, once per component, and the
        # whole seeding declined when any one of them fails. Declined
        # whole rather than per component because the model is drawn as a
        # sum: one runaway takes the Y axis with it however sane its
        # neighbours are, which is the matplotlib relim() failure the
        # height test was put there to stop. A solver sitting exactly on
        # a bound trips the same tests, since the bounds are that
        # geometry.
        if not xs[0] <= centre <= xs[-1]:
            return None
        if not 0.0 < fwhm <= span:
            return None
        if abs(height) > PEAK_FIT_MAX_HEIGHT * spread:
            return None
        if fwhm < step:
            return None
        # And the mixing clear of its two ends, where the four above are
        # the geometry. A component resting on 0 or 1 declines the whole
        # mixed seeding, which costs nothing: peak_fit_multi solves the
        # fixed shape alongside this one and reports that instead. Scan
        # 32 at two peaks is the measured case.
        if eta is not None and not (
            PEAK_MIX_RAIL <= eta <= 1.0 - PEAK_MIX_RAIL
        ):
            return None
        component = {
            "fit_center": centre,
            "fit_fwhm": fwhm,
            "fit_height": height,
            # Each component's own integrated intensity, on the same
            # terms peak_fit states: height x width x the shape's
            # integral over the whole line, the shared background off --
            # lmfit's amplitude. The integral is the mixing's where one
            # was fitted, so two components of one fit can take two
            # different factors -- they are two different shapes.
            "fit_area": float(values[prefix + "amplitude"].value),
            "fit_eta": eta,
            **_peak_errors(values, prefix),
        }
        if eta is None:
            component["fit_eta_err"] = None
        found.append(component)
    # By centre, so "peak 1" is the leftmost -- see peak_fit_multi.
    found.sort(key=lambda component: component["fit_center"])

    # R2 against the background-subtracted data, for the reason peak_fit
    # gives: with a sloping line in the model the line explains most of
    # the variance by itself and the number stops discriminating. One R2
    # for the whole model, since the components were fitted together and
    # none of them has an R2 of its own.
    base = line_slope * xs + line_offset
    target = ys - base
    ss_total = float(np.sum((target - target.mean()) ** 2))
    r2: float | None = None
    if ss_total > 0.0:
        r2 = 1.0 - float(np.sum((ys - result.best_fit) ** 2)) / ss_total
    return r2, found, line_slope, line_offset


def peak_fit_multi(
    x: np.ndarray,
    y: np.ndarray,
    shape: str,
    peaks: int,
) -> dict[str, float | None]:
    """Fit *peaks* copies of *shape* over one shared sloping line.

    The model is ``sum(height_k * peak(x; centre_k, fwhm_k))`` plus
    ``slope * x + offset``: three parameters a component and two for the
    line, which the components share because one background under several
    peaks is what the data has.

    Beside the keys ``peak_fit`` fills, this adds ``fit_peaks`` -- a list
    of one row per component, **ordered by centre**. That ordering is what
    makes a trend across scans mean anything: "peak 1" is then always the
    leftmost, and its line follows the same physical peak through a set of
    repeats even where the two swap which is the taller.

    The four per-peak values on the returned dict itself stay ``None``, so
    the curve's own row shows five blank cells and the numbers appear on
    the peak rows underneath it. ``fit_slope``/``fit_offset`` are kept,
    because the shared line is what ``peak_model`` needs to draw the sum.
    Each component carries its own ``_err`` keys, as ``peak_fit``
    describes; they come from the joint fit's covariance, so two
    components that overlap share the blame for it and both widen.

    Two things this cannot do, both measured and both in the tooltips.

    R2 cannot choose *peaks* for you. The models are nested, so it only
    ever rises: on scan 32, a single clean rocking curve, one peak scores
    0.97832 and two score 0.99761.

    And a component too many does not announce itself by failing. Asked
    for two, a single peak is *divided* rather than fitted alongside a
    rejected spare, and the division need not be lopsided: scan 32 comes
    back as a broad base (FWHM 0.0914) under a sharp core (0.0347) at
    much the same place, and neither of those is the 0.0447 that one peak
    reports and that the crossings agree with. The derivative of a knife
    edge divides too -- scan 101 grows a negative component at -6.4542
    and its main width moves 0.02095 to 0.02340, 12%, which is more than
    the drift the whole trend exists to show. Every component is therefore
    given a row of its own and the gate below stays geometric: a broad
    base is as sane a shape as a peak, and no test here can know it was
    not wanted.
    """
    stats: dict[str, float | None] = {
        "fit_center": None,
        "fit_fwhm": None,
        "fit_height": None,
        "fit_area": None,
        "fit_eta": None,
        "fit_r2": None,
        "fit_slope": None,
        "fit_offset": None,
        "fit_peaks": None,
        **dict.fromkeys(PEAK_ERRORS),
    }
    entry = PEAK_SHAPES.get(shape)
    if entry is None or peaks < 1:
        return stats
    peak, _area_factor = entry
    model = PEAK_MODELS[shape]

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    # Both, as peak_fit and curve_stats mask: an averaged curve carries a
    # NaN pad in X and a combined one carries NaN outside the overlap.
    finite = np.isfinite(x) & np.isfinite(y)
    x, y = x[finite], y[finite]
    # Three parameters a component against peak_fit's seven points for
    # five, written so that one peak gives PEAK_FIT_MIN_POINTS back exactly.
    if x.size < PEAK_FIT_MIN_POINTS + 3 * (peaks - 1):
        return stats
    # Sorted into locals, never in place, for the reason curve_stats gives:
    # the caller's x is shared between a scan's curves and is what the
    # export groups its columns by.
    order = np.argsort(x, kind="stable")
    xs, ys = x[order], y[order]
    span = float(xs[-1] - xs[0])
    spread = float(ys.max() - ys.min())
    if span <= 0.0 or spread <= 0.0:
        return stats
    # The lower bound on every width below, so it has to be positive or
    # the bounds themselves are malformed. Zero where more than half the
    # readings repeat an X position.
    step = float(np.median(np.diff(xs)))
    if step <= 0.0:
        return stats

    try:
        # As peak_fit: catch_warnings only saves and restores the filter
        # state, and it is the simplefilter that silences the overflow
        # warnings numpy prints straight to stderr. polyfit
        # is inside it too, for its RankWarning on a flat end. This file
        # neither prints nor logs.
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            # The background is seeded from a line through both ends of
            # the scan rather than peak_fit's chord between the two end
            # points. A derivative sits at about zero at either end, so
            # that chord is mostly noise, and seeding the offset from it
            # put scan 31's fit in the wrong basin. A tenth of the points
            # each side, never fewer than two.
            edge = max(2, xs.size // 10)
            slope, offset = np.polyfit(
                np.concatenate((xs[:edge], xs[-edge:])),
                np.concatenate((ys[:edge], ys[-edge:])),
                1,
            )
            # Both the orderings _peak_seeds offers, keeping whichever
            # fits better, because each of them has a shape it gets
            # wrong and they are not the same shape -- the comment there
            # names the two scans. Comparing R2 between these two is
            # sound where comparing it between peak counts is not: this
            # is one model with one parameter count, solved twice from
            # different starting points, so the better number is the
            # better fit of the same thing and not a reward for more
            # freedom.
            seedings: list[list[tuple[float, float, float]]] = []
            for rises_first in (False, True):
                seeds = _peak_seeds(
                    xs,
                    ys,
                    peaks,
                    step,
                    peak,
                    float(slope),
                    float(offset),
                    rises_first,
                )
                # The two orderings agree whenever find_peaks offers no
                # more candidates than were asked for, which is most
                # scans; solving the same seeding twice is only slow.
                if seeds not in seedings:
                    seedings.append(seeds)
            # And, for a shape with a mixing, every one of those
            # seedings solved twice more: once with the mixing free and
            # once with it held fixed, keeping whichever scores
            # best. The free solves are tried first so that a tie keeps
            # the measured mixing over the assumed one.
            #
            # Scored against each other rather than simply trusted
            # because the free model contains the fixed one: nesting
            # promises that the better optimum exists, not that this
            # solver walked to it, and a freed mixing is one more
            # direction in which to get lost. The caution is the same
            # one the two seedings already get, and it is free -- where
            # the mixing is turned down the fixed answer is in hand.
            attempts = [False]
            # A fourth parameter a component asks a reading a component
            # more, on the same terms the minimum above is written to.
            if (
                shape in PEAK_MIX
                and xs.size >= PEAK_FIT_MIN_POINTS + 4 * peaks - 3
            ):
                attempts.insert(0, True)
            best = None
            best_score = -np.inf
            for mix in attempts:
                for seeds in seedings:
                    got = _peak_solve(
                        xs,
                        ys,
                        peaks,
                        step,
                        model,
                        seeds,
                        float(slope),
                        float(offset),
                        mix,
                    )
                    if got is None:
                        continue
                    # A fit whose R2 could not be formed -- the
                    # background alone accounts for the data -- is still
                    # a fit, and so beats nothing while losing to
                    # anything scored.
                    score = -np.inf if got[0] is None else got[0]
                    if best is None or score > best_score:
                        best, best_score = got, score
    except (RuntimeError, ValueError, np.linalg.LinAlgError):
        return stats
    if best is None:
        return stats
    r2, found, line_slope, line_offset = best

    components: list[dict[str, float | None]] = []
    for fitted in found:
        component = _blank_stats()
        component.update(
            {
                # fit_eta among them, blank unless this component's own
                # mixing was fitted and kept, which peak_fit says more
                # about.
                **fitted,
                "fit_r2": r2,
                "fit_slope": line_slope,
                "fit_offset": line_offset,
            }
        )
        components.append(component)
    stats["fit_slope"] = line_slope
    stats["fit_offset"] = line_offset
    stats["fit_peaks"] = components
    return stats


def _peak_shaped(
    peak, mixed, stats: dict[str, float | None], x: np.ndarray
) -> np.ndarray:
    """One fitted row's unit-height profile, its own mixing applied.

    *stats* is a whole fit or one of its components. ``fit_eta`` is
    there and not ``None`` only where a mixing was fitted and kept, so a
    shape that has none -- and a pseudo-Voigt whose mixing was refused
    and which fell back to the fixed shape -- goes through *peak* exactly
    as it did before there was a mixing to fit.
    """
    eta = stats.get("fit_eta")
    if mixed is not None and eta is not None:
        return mixed[0](x, stats["fit_center"], stats["fit_fwhm"], eta)
    return peak(x, stats["fit_center"], stats["fit_fwhm"])


def peak_model(
    x: np.ndarray, shape: str, stats: dict[str, float | None]
) -> np.ndarray | None:
    """Evaluate over *x* the fit ``peak_fit`` returned in *stats*.

    ``None`` when there is no fit to draw, so the caller can ask without
    checking first. Uses ``.get`` throughout because a row that was not the
    one fitted -- the curve while dY/dX is shown, the derivative while it is
    not -- and any colour map never carry these keys at all.

    A ``peak_fit_multi`` result is drawn as the one summed model its
    components make, not as a line apiece: they were fitted together over
    a single background, and several lines in one colour over one curve
    would read as several fits rather than one.
    """
    entry = PEAK_SHAPES.get(shape)
    if entry is None:
        return None
    peak, _area_factor = entry
    mixed = PEAK_MIX.get(shape)
    components = stats.get("fit_peaks")
    if components:
        total = stats["fit_slope"] * x + stats["fit_offset"]
        for component in components:
            total = total + component["fit_height"] * _peak_shaped(
                peak, mixed, component, x
            )
        return total
    if stats.get("fit_center") is None:
        return None
    return (
        stats["fit_height"] * _peak_shaped(peak, mixed, stats, x)
        + stats["fit_slope"] * x
        + stats["fit_offset"]
    )


def peak_parts(
    x: np.ndarray, shape: str, stats: dict[str, float | None]
) -> list[np.ndarray]:
    """The pieces the fit in *stats* is made of, for "Parts" to draw.

    The fitted background first, then one line a component -- each drawn
    **on** that background rather than from zero, so a component lies
    where the data it is claiming lies. From zero they would be readable
    against each other and nowhere near the curve: scan 109's background
    is about 800 counts, so every component would float a screen below
    its own peak.

    Empty where there is nothing to add to what ``peak_model`` already
    drew. A single-component fit is its background plus its one peak, so
    the component line would be the summed model over again, in the same
    colour, and only the background is worth a line of its own.
    """
    entry = PEAK_SHAPES.get(shape)
    if entry is None or stats.get("fit_slope") is None:
        return []
    peak, _area_factor = entry
    mixed = PEAK_MIX.get(shape)
    base = stats["fit_slope"] * x + stats["fit_offset"]
    components = stats.get("fit_peaks") or []
    parts = [base]
    if len(components) > 1:
        for component in components:
            parts.append(
                base
                + component["fit_height"]
                * _peak_shaped(peak, mixed, component, x)
            )
    return parts


def combine_curves(
    x_a: np.ndarray,
    y_a: np.ndarray,
    x_b: np.ndarray,
    y_b: np.ndarray,
    subtract: bool,
) -> tuple[np.ndarray, np.ndarray]:
    """``A + B``, or ``A - B``, with B read onto A's X by interpolation.

    Two scans of one thing do not step the same points. Scans 171 and 173
    are 109 energies each and differ by up to 4e-05 keV -- the readback,
    sampled at two different moments -- so adding them point by point would
    be adding readings taken at different energies.

    Only across the overlap. Left to itself :func:`numpy.interp` holds B's
    first and last readings flat right across A, drawing a sum out where
    there is no second scan at all; ``left`` and ``right`` make that stretch
    NaN and the line simply stops. On 171 and 173 that is the first point
    and the last, 171 starting above 173 and ending below it.

    The sort is what makes this correct rather than merely tidy.
    :func:`numpy.interp` documents ``xp`` as increasing and says nothing
    whatever when it is not -- and both of those scans run *downwards* in
    energy, as does any scan stepped from the top of an edge. Handed 173 as
    it comes off disk it returns 0 finite points out of 109, so the sum
    would be a blank curve on exactly the pair this was written for; without
    the NaN guards it is instead wrong by 64452 on values around 4e5, in
    silence. An averaged curve's X can also carry the NaN pad
    :func:`group_curve` leaves, which the same clean removes.
    """
    # The reader does not truncate X against Y, so neither pair may be taken
    # at face value; the shortest wins, as reduce_dichro does.
    n_a, n_b = min(x_a.size, y_a.size), min(x_b.size, y_b.size)
    x_a = np.asarray(x_a[:n_a], dtype=float)
    y_a = np.asarray(y_a[:n_a], dtype=float)
    x_b = np.asarray(x_b[:n_b], dtype=float)
    y_b = np.asarray(y_b[:n_b], dtype=float)
    good = np.isfinite(x_b) & np.isfinite(y_b)
    order = np.argsort(x_b[good], kind="stable")
    x_b, y_b = x_b[good][order], y_b[good][order]
    if x_b.size == 0:
        return x_a, np.full(x_a.shape, np.nan)
    onto = np.interp(x_a, x_b, y_b, left=np.nan, right=np.nan)
    return x_a, (y_a - onto if subtract else y_a + onto)


def combine_name(first: str, second: str, subtract: bool) -> str:
    """How a combination reads, in the menus and on the plot alike."""
    return f"{first} {'-' if subtract else '+'} {second}"


def _rms(values) -> float:
    """Root mean square of the finite values, NaN when there are none."""
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    return float(np.sqrt(np.mean(values**2))) if values.size else float("nan")


def _safe_name(text) -> str:
    """Make ``text`` safe to drop into a suggested filename."""
    return re.sub(r"[^A-Za-z0-9.-]", "_", str(text))


def trend_points(
    curves: list[dict], against: str, peaks: int
) -> tuple[dict[str, list[tuple[float, dict | None]]], int]:
    """Where each fitted curve sits on the trend axis, and what it fitted.

    ``{series: [(x, that curve's fit, or None), ...]}``, together with how
    many curves had to be left out for want of an x. One series per Y
    field, or per field and component with *peaks* non-zero, named the way
    :meth:`HdfViewer._draw_trend` labels its lines.

    The whole fit rather than one number out of it, because the plot wants
    one quantity and the export beside it wants every quantity, and the
    two must not be able to disagree about which scan sat where. The
    caller picks what it reads out.

    *against* is :data:`TREND_X_SCAN` for the scan number, or the name of
    a baseline field every plotted scan recorded, which is what turns a
    row of repeats into the curve they were measured to draw -- scans 32
    to 39 against huber_euler_ana_eta being the case it was built for. The
    caller offers only fields the selection shares, but a curve that
    cannot supply one is dropped here anyway, since a point with no X has
    nowhere to go.
    """
    series: dict[str, list[tuple[float, dict | None]]] = {}
    skipped = 0
    for curve in curves:
        # An average or a combination keeps only its first member's path
        # -- both say so where they build it -- so it has no scan number
        # of its own and cannot be placed on this axis. The "combo" key
        # is the honest discriminator; curve["path"] looks usable and is
        # not.
        if "combo" in curve:
            skipped += 1
            continue
        path = Path(curve["path"])
        if against == TREND_X_SCAN:
            try:
                position = float(int(scan_number(path)))
            except ValueError:
                # scan_number falls back to the whole stem when a name
                # carries no digits at all.
                skipped += 1
                continue
        else:
            reading = baseline_values(path, (against,))
            if against not in reading:
                # Dropped rather than gapped, which is the opposite of
                # what a declined fit gets: a fit that failed still knows
                # where on this axis it belongs, so its gap lands
                # somewhere meaningful. A scan missing the X reading has
                # nowhere to put one.
                skipped += 1
                continue
            position = reading[against]
        fit = curve.get("fit")
        if not peaks:
            series.setdefault(curve["y_field"], []).append((position, fit))
            continue
        # Every component gets its point even when there is none to give
        # it: a Multi fit is declined whole, so a scan the gate turned
        # down holds no components at all, and leaving it out would join
        # the scans either side of it with a line. The series are built
        # from the count asked for rather than from what came back, so the
        # gap lands in each of them.
        found = (fit or {}).get("fit_peaks") or []
        for index in range(peaks):
            series.setdefault(
                f"{curve['y_field']} peak {index + 1}", []
            ).append((position, found[index] if index < len(found) else None))
    # By the position alone and never by what is beside it: two scans may
    # share one -- scan 39 returns eta to 0 and lands under scan 32 -- and
    # a fit is not a thing that can be compared with another fit. Stable,
    # so a tie keeps the order the curves were plotted in.
    for points in series.values():
        points.sort(key=lambda point: point[0])
    return series, skipped


def fit_export_columns(mixed: bool) -> list[tuple[str, str]]:
    """``(column name, stats key)`` for the fit export, in combo order.

    Every quantity the trend offers, since the export writes all of them
    at once rather than the one selected -- which is most of why it is
    there: a peak's numbers are read together, and exporting under each in
    turn would make four files that then have to be joined back up.

    Named by their stats keys without the prefix all of them share, so a
    column can be matched by eye to the table heading it came from. The
    mixing only where there is one to report, on the same terms as that
    table's own column -- see :func:`fit_columns`. Each quantity is
    followed by its uncertainty, ``height_err`` after ``height`` and so
    on -- see PEAK_ERRORS.
    """
    return [
        (name + suffix, key + suffix)
        for key in TREND_QUANTITIES.values()
        if mixed or key != "fit_eta"
        for name in (key.removeprefix("fit_"),)
        for suffix in ("", "_err")
    ]


def _fit_column(points: list[tuple[float, dict | None]], key: str):
    """One fitted quantity down a trend's points, every gap a NaN.

    A declined fit and a quantity the shape does not have read the same
    here, as they do in the table: nothing was measured, and ``nan`` is
    what :func:`write_columns` writes for that.
    """
    return np.asarray(
        [
            np.nan
            if stats is None or stats.get(key) is None
            else float(stats[key])
            for _position, stats in points
        ],
        dtype=float,
    )


def export_table(
    curves: list[dict], tags: dict[str, str], overlay: bool, contrast: bool
) -> tuple[list[str], list[np.ndarray]]:
    """The columns an export writes: an X and a Y per curve, side by side.

    Curves that were plotted against the *same* X array get one X column
    between them, so three detectors of one scan, or the four contrasts of
    one reduction, come out as the ``energy,xas,xmcd,xmucd,xncd`` block
    xmucd_live.py writes rather than as four repeats of the same energies.

    The curves have to share the array itself, not merely equal values. The
    two are not the same question here: scan 96 split along its inner axis
    gives eight curves whose energies differ in the fifth decimal -- the
    readback, sampled at eight different moments -- and those are eight
    honest X columns. Comparing values would also weld together any two
    one-point scans, and would never collapse an averaged curve, whose X can
    carry a NaN pad and so is not even equal to itself. Reading the column
    once per scan and handing the same array to every field is what
    :meth:`HdfViewer._read_curves` already does, so identity answers exactly
    the question being asked: were these drawn against one sampling.

    Columns are returned at their own lengths, short and long together; it
    is :func:`write_columns` that squares them off. Nothing zips an X against
    its Y, because the reader does not truncate one to the other.
    """

    def name_of(curve: dict) -> str:
        if contrast:
            # The scan tag always, overlaid or not: a panel is named by its
            # contrast and the four of them are only told from another run's
            # by the scan, which is how the legend reads them too. The
            # curve's own tag rather than its path, which for a lock-in
            # group names only the first of the scans that made it.
            return f"{curve['tag']}: {CONTRAST_LABELS[curve['y_field']]}"
        # A curve made from several scans -- a sum, a difference, a group of
        # repeats averaged -- is named by all of them. Its path is only the
        # first, which is the one thing it must not be called: that name is
        # already taken by the column that scan writes itself.
        name = curve.get("combo")
        if name is None:
            name = (
                f"{tags[curve['path']]}: {curve['y_field']}"
                if overlay
                else (curve["y_field"])
            )
            if curve["tag"]:
                name += f" @ {curve['tag']}"
        return name + (" (right)" if curve["on_right"] else "")

    groups: dict[int, list[dict]] = {}
    for curve in curves:
        groups.setdefault(id(curve["x"]), []).append(curve)

    names: list[str] = []
    columns: list[np.ndarray] = []
    for members in groups.values():
        names.append(f"x[{name_of(members[0])}]")
        columns.append(np.asarray(members[0]["x"], dtype=float))
        for curve in members:
            name = name_of(curve)
            names.append(f"y[{name}]")
            columns.append(np.asarray(curve["y"], dtype=float))
            # Repeats averaged together carry their standard error.
            error = curve.get("yerr")
            if error is not None:
                names.append(f"err[{name}]")
                columns.append(np.asarray(error, dtype=float))
            # Absent rather than None in anything stashed before the drawing
            # loop materializes it -- a map, say -- so ask rather than index.
            derivative = curve.get("dy_dx")
            if derivative is not None:
                names.append(f"dy[{name}]")
                columns.append(np.asarray(derivative, dtype=float))
    return names, columns


def write_columns(
    path: Path, names: list[str], columns: list[np.ndarray], header: list[str]
) -> None:
    """Write ``columns`` side by side as commented CSV.

    ``header`` lines come first, each prefixed with ``#``, so the file says
    which scans and which settings produced it -- the convention
    ``write_reduced`` in xmucd_live.py follows.

    Through the :mod:`csv` module and not a plain join, because a split
    curve's name carries the commas of the axes it was split along
    (``pr2_pzt_localdc +27.33, bmag_kepco_current +1.029 #0``) and would
    otherwise break the header into fields that do not line up with the
    numbers under them.

    Columns of different lengths are squared off with blanks at the bottom.
    A value that is NaN is written ``nan`` instead: a curve normalized by a
    monitor that read zero has real holes in it, and "nothing was measured
    here" must not look like "this curve stopped earlier".
    """
    rows = max((column.size for column in columns), default=0)
    with open(path, "w", newline="") as stream:
        for line in header:
            stream.write(f"# {line}\n")
        writer = csv.writer(stream)
        writer.writerow(names)
        for row in range(rows):
            writer.writerow(
                [
                    f"{column[row]:.8g}" if row < column.size else ""
                    for column in columns
                ]
            )
