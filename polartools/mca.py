"""Read Vortex MCA spectrum cubes and reduce them over scan points.

:class:`SpectrumData` is one Vortex softglue file: a ``(frames, elements,
bins)`` cube with its dead-time factors, the frame-to-point map against the
matching master file, the polarization halves of a dichro scan, and cached
ROI trends. The helpers beside it read what that needs from the master file
(scan axis, polarization field, rows per point) and pick a default bin range.

The file layout and the reasoning behind every default -- with the scans
that settled them -- are in :mod:`polartools.gui.spectrum_viewer`, which
this was moved out of unchanged (#135).
"""

from __future__ import annotations

from math import ceil
from pathlib import Path

import h5py
import numpy as np
from .master_file import METADATA_PATH
from .master_file import SPECTRUM_DATA_PATH
from .master_file import master_path_for_spectrum


NDATTR_PATH = "entry/instrument/NDAttributes"
# Frames within the current scan point, resetting to 1 at each one. The only
# exact frame-to-point map these files carry: see the module docstring.
ARRAY_COUNTER_ATTR = "ArrayCounter"


# Points taken, counted from the primary stream rather than read from
# "entry/instrument/bluesky/metadata/num_points", which is what the plan asked
# for and not what it got: see "Frames are not scan points" above.
PRIMARY_STREAM_PATH = "entry/instrument/bluesky/streams/primary"


# Dead-time factors, newest convention first. Each entry is (template, base):
# the template is formatted with the channel number, counted from *base*, and
# a pair means the factor is the first divided by the second (ICR/OCR).
DT_SOURCES = (
    (("CHAN{n}DTFactor",), 1),
    (("ICR_{n}", "OCR_{n}"), 0),
)

# How many blocks the cumulative pyramid is cut into. 128 keeps it near 29 MB
# on the 8000-frame worst case (128 x 7 x 4096 x 8 bytes), and leaves the
# ragged ends at most 2 x 63 frames -- about 20 ms to read. The common small
# scans here (14 to 800 frames) get B = 1 to 7, so most ranges are exact with
# no ragged read at all.
PYRAMID_BLOCKS = 128
# Frames read at once while building, when B is larger than this. Bounds the
# transient: 512 x 7 x 4096 uint32 is 59 MB.
READ_CHUNK = 512
# Several files are held at once when they are overlaid, and each costs its
# pyramid rather than its cube -- so this is generous.
MAX_TOTAL_FRAMES = 200_000


# The share of the total counts the opening bin range is sized to hold, and the
# fraction of that range added at each end so the edge peaks are not flush
# against the frame. See infer_bin_range for why it is counts and not peak
# height that decides.
BIN_MASS_QUANTILE = 0.99
BIN_RANGE_MARGIN = 0.05


# The slow dichro layout: the scan's hint that says so, and the primary-stream
# fields that can record the retarder, the first that toggles being the one
# used. pr2's piezo first, since it is what every dichro scan here has used.
DICHRO_HINT = "dichro"
POLARIZATION_CANDIDATES = (
    "pr2_pzt_localdc",
    "pr1_pzt_localdc",
    "pr3_pzt_localdc",
    "pr1_th",
    "pr2_th",
    "pr3_th",
)
# How far a retarder field must move to count as toggling: _scan_viewer_base's
# PR_ATOL, copied for the import-cycle reason given above _yaml_block_items.
POLARIZATION_ATOL = 0.1
# The stream a dichro scan reduces into, one row per point. Only its length
# is read here -- the rows per point -- never its values, which are the
# beamline's reduction over its own fixed ROIs.
DICHRO_STREAM_PATH = "entry/instrument/bluesky/streams/dichro_monitor"
# The longest polarization cycle looked for when the dichro stream is missing.
MAX_POLARIZATION_PERIOD = 16


# How far two scans' X values may differ and still be averaged together, as a
# fraction of one step. Relative and not absolute for the reason
# scan_viewer.same_grid gives: no one figure suits an energy in keV and a motor
# position in mm at once. Half a step apart is two different grids.
SAME_X_STEPS = 0.5


# Keyed by (path, mtime, size), like _RESOLVE_CACHE: a listing re-asks about
# every row whenever the directory is refreshed, and a growing file during a
# live scan falls out of the cache on its own.
_MULTI_FRAME_CACHE: dict[tuple, bool] = {}


def is_multi_frame_scan(spectrum: Path) -> bool:
    """Whether a cube holds more than one frame per scan point.

    The sgz softglue layout, and the one condition under which this edition's
    extra features mean anything: with one frame per point there are no two
    halves for the Combine box to tell apart.

    One open, and it reads the ``ArrayCounter`` and nothing else -- a vector
    of small ints beside a cube of hundreds of megabytes. That is what makes
    it affordable once per row of a directory listing, where constructing a
    :class:`SpectrumData` is not: that builds the whole summary pyramid, which
    is a streamed pass over every frame.

    The answer is :attr:`SpectrumData.multi_frame`'s, computed the same way --
    the median point's frame count, so that an aborted scan's short trailing
    point does not speak for the scan. ``False`` for the 2025-1 vintage, which
    records no counter and is one frame per point throughout, and ``False``
    for anything unreadable: this decides a colour, and a colour is not worth
    an exception.
    """
    spectrum = Path(spectrum)
    try:
        stat = spectrum.stat()
        key = (str(spectrum), stat.st_mtime, stat.st_size)
    except OSError:
        return False
    if key in _MULTI_FRAME_CACHE:
        return _MULTI_FRAME_CACHE[key]

    answer = False
    try:
        with h5py.File(spectrum, "r") as f:
            group = f.get(NDATTR_PATH)
            node = None if group is None else group.get(ARRAY_COUNTER_ATTR)
            if node is not None:
                counter = np.asarray(node[()]).ravel()
                starts = counter == 1
                # The same guard row_index uses: a file whose first frame is
                # not the start of a point cannot be cut into points at all.
                if starts.size and starts.any() and starts[0]:
                    index = np.cumsum(starts) - 1
                    answer = float(np.median(np.bincount(index))) >= 2.0
    except (OSError, AttributeError, ValueError, IndexError):
        answer = False

    _MULTI_FRAME_CACHE[key] = answer
    return answer


# -- What the master says the scan was --------------------------------------
#
# Read here rather than imported, which is the part worth explaining:
# ``scan_viewer`` already does all of this and better, in read_scan_info and
# read_stream, but it imports *this* module to open its "Load Spectrum..."
# windows, so importing it back would be a cycle. This module already opens
# the master for the point count and already owns PRIMARY_STREAM_PATH, so the
# little that the trend pane needs lands here instead: the scanned axis, the
# field names, and the values of a named field. The hint-resolution rule below
# is deliberately the same one as scan_viewer's _resolve_hint_field, and
# should be changed in step with it.


def _yaml_block_items(text: str, key: str | None) -> list[str]:
    """Items of a one-level YAML list, as bluesky's metadata writes them.

    No PyYAML, for the same reason :mod:`image_viewer` hand-parses the
    detectors block: these are two fixed shapes written by one writer, not
    arbitrary documents. ``motors`` is a tagged flat list::

        !!python/tuple
        - energy

    and the ``dimensions`` entry of ``hints`` nests one level further, each
    dimension pairing its axes with the stream they are in::

        dimensions:
        - !!python/tuple
          - - energy
          - primary

    With *key* the block under ``key:`` is read and the doubly-dashed axis
    lines are taken; without it the whole text is read as a flat list.
    """
    lines = str(text).splitlines()
    if key is not None:
        try:
            start = next(
                i for i, line in enumerate(lines) if line.strip() == f"{key}:"
            )
        except StopIteration:
            return []
        # The block ends at the next unindented key -- "monitor: ..." here.
        rest = lines[start + 1 :]
        end = next(
            (
                i
                for i, line in enumerate(rest)
                if line[:1] not in (" ", "-", "") and ":" in line
            ),
            len(rest),
        )
        lines = rest[:end]
        # "- - energy" is the axis; "- primary" beside it is the stream.
        return [
            line.strip()[4:].strip()
            for line in lines
            if line.strip().startswith("- - ")
        ]
    return [
        line.strip()[2:].strip()
        for line in lines
        if line.strip().startswith("- ") and not line.strip().startswith("- - ")
    ]


def _meta_text(master, key: str) -> str:
    """One metadata value as text, or ``""``."""
    try:
        with h5py.File(master, "r") as f:
            meta = f.get(METADATA_PATH)
            node = None if meta is None else meta.get(key)
            if node is None:
                return ""
            value = node[()]
    except (OSError, AttributeError, ValueError, IndexError):
        return ""
    if isinstance(value, bytes):
        return value.decode("utf-8", "replace")
    return str(value)


def scan_axis_field(master: Path | None, fields: list[str]) -> str | None:
    """The field this scan stepped, out of those *fields* actually holds.

    The scan's own hints first and its ``motors`` metadata second -- the order
    ``scan_viewer.scan_x_field`` uses -- so an energy scan opens on ``energy``
    and a ``lup`` on ``Samp_x`` without either being written down here. That
    matters more than it looks: the sample-motor scans record no ``energy``
    field at all, so an axis hardcoded to energy would be dead on them.

    ``None`` when the scan names no axis these fields carry, which is also
    what a missing master gives.
    """
    if master is None:
        return None
    hints = _meta_text(master, "hints")
    names = _yaml_block_items(hints, "dimensions") + _yaml_block_items(
        _meta_text(master, "motors"), None
    )
    for name in names:
        # A motor records its readback under its own name and its demand under
        # a suffixed one; which exist depends on the motor.
        for candidate in (name, f"{name}_user_setpoint", f"{name}_setpoint"):
            if candidate in fields:
                return candidate
    return None


def hint_scalar(master: Path | None, key: str) -> str:
    """One ``key: value`` line of the scan's hints, as text, or ``""``.

    ``_scan_viewer_base._yaml_scalar`` for the one shape needed here -- the
    ``polarization: dichro`` line -- read here for the import-cycle reason
    given above :func:`_yaml_block_items`.
    """
    if master is None:
        return ""
    for line in _meta_text(master, "hints").splitlines():
        name, sep, value = line.partition(":")
        if sep and name == key:
            return value.strip()
    return ""


def stream_length(master: Path | None, stream_path: str) -> int | None:
    """Rows in one stream of the master, from its first 1-D field."""
    if master is None:
        return None
    try:
        with h5py.File(master, "r") as f:
            grp = f.get(stream_path)
            if grp is None:
                return None
            for name in sorted(grp.keys()):
                node = grp[name]
                value = node.get("value") if hasattr(node, "get") else None
                if value is not None and value.shape:
                    return int(value.shape[0])
    except (OSError, AttributeError, ValueError, IndexError):
        return None
    return None


def polarization_period(plus: np.ndarray) -> int | None:
    """The shortest cycle the plus/minus sequence repeats on, or ``None``.

    The fallback for finding the rows of one dichro point when the scan wrote
    no dichro stream to count them by. ``+ - - +`` repeats on 4 and not on 2
    or 3; a cycle has to hold both polarizations to be one, or a scan that
    sat at one setting would read as a cycle of one.
    """
    n = plus.size
    for period in range(2, min(MAX_POLARIZATION_PERIOD, n) + 1):
        cycle = plus[:period]
        if not (cycle.any() and (~cycle).any()):
            continue
        if np.array_equal(plus[period:], plus[: n - period]):
            return period
    return None


def rows_per_dichro_point(master: Path | None, plus: np.ndarray) -> int | None:
    """How many primary rows make one point of a slow dichro scan.

    The dichro stream's row count first: the scan wrote one row there per
    point, so primary rows over that is the cycle -- 4 on the 2026-3 scans.
    Rounded rather than required to divide, because a scan stopped part way
    leaves the two a row or so out of step; and checked against *plus*,
    since a cycle that leaves a point with one polarization only is not the
    cycle. Failing that, :func:`polarization_period` reads the cycle off the
    retarder itself.
    """
    rows = plus.size
    points = stream_length(master, DICHRO_STREAM_PATH)
    if points:
        k = int(round(rows / points))
        complete = (rows // k) * k if k >= 2 else 0
        if complete:
            groups = plus[:complete].reshape(-1, k)
            if groups.any(axis=1).all() and (~groups).any(axis=1).all():
                return k
    return polarization_period(plus)


def polarization_fields(master: Path | None) -> dict[str, tuple]:
    """The retarder fields a slow dichro scan can be split by.

    Field name -> ``(values, rows_per_point)``, in the order of
    :data:`POLARIZATION_CANDIDATES`. A field qualifies by toggling -- two
    settings at least :data:`POLARIZATION_ATOL` apart -- and by the rows it
    splits falling into points (:func:`rows_per_dichro_point`). Recorded is
    not enough: a scan records every retarder whether it moved or not.
    """
    found = {}
    for name in POLARIZATION_CANDIDATES:
        values = read_primary_field(master, name)
        if values is None:
            continue
        finite = values[np.isfinite(values)]
        if finite.size < 2 or np.ptp(finite) <= POLARIZATION_ATOL:
            continue
        plus = values > (finite.min() + finite.max()) / 2.0
        k = rows_per_dichro_point(master, plus)
        if k:
            found[name] = (values, k)
    return found


def primary_fields(master: Path | None) -> list[str]:
    """Names in the master's primary stream that carry a 1-D ``value``."""
    if master is None:
        return []
    try:
        with h5py.File(master, "r") as f:
            grp = f.get(PRIMARY_STREAM_PATH)
            if grp is None:
                return []
            found = []
            for name in sorted(grp.keys()):
                node = grp[name]
                value = node.get("value") if hasattr(node, "get") else None
                if value is not None and value.ndim == 1:
                    found.append(name)
            return found
    except (OSError, AttributeError, ValueError, IndexError):
        return []


def read_primary_field(master: Path | None, name: str) -> np.ndarray | None:
    """One primary-stream field as float64, or ``None`` if it is not there."""
    if master is None or not name:
        return None
    try:
        with h5py.File(master, "r") as f:
            grp = f.get(PRIMARY_STREAM_PATH)
            node = None if grp is None else grp.get(name)
            value = None if node is None else node.get("value")
            if value is None:
                return None
            return np.asarray(value[()], dtype=float).ravel()
    except (OSError, AttributeError, ValueError, IndexError):
        return None


def infer_bin_range(total: np.ndarray) -> tuple[int, int]:
    """The bin range worth opening on, from where the counts actually are.

    *total* is one spectrum summed over every frame and element. The range
    returned holds :data:`BIN_MASS_QUANTILE` of its counts, centred by taking
    the same tail off each end, then padded by :data:`BIN_RANGE_MARGIN`.

    Counts and not peak height, because the two other rules that suggest
    themselves were measured against real files and neither survived. A
    threshold at a fixed fraction of the maximum depends on how sharp the
    tallest peak happens to be: at 1% of peak it gives bins 0-1173 on scan 55
    but 0-2240 on scan 76, whose pileup peak at twice the elastic energy
    clears the bar, and a useless 292-397 on the 4-element file, which is one
    narrow line. A noise-floor rule -- the last bin standing clear of the
    median of the dead high end -- is worse still, returning 0-3400 for every
    2026 file, because those carry a real low-level continuum all the way out
    and so the floor is never reached. Count mass is indifferent to both: 97
    to 98 percent of every 2026 file's counts sit below the elastic peak and
    99.9 percent below the pileup peak, and the 4-element file concentrates
    at 297-662. One rule, five files, five sensible answers.

    The last bin is dropped before anything is measured. It is not a spectrum
    bin but the accumulator everything above the ADC range piles into, holding
    17454 counts on scan 55 while bins 4090-4094 hold none, so leaving it in
    anchors every inferred range to the right-hand edge of the axis.
    """
    body = np.asarray(total, dtype=float)
    if body.size < 2:
        return 0, max(0, body.size - 1)
    body = body[:-1]
    last = body.size - 1

    mass = body.sum()
    if mass <= 0:
        return 0, last
    cumulative = np.cumsum(body) / mass
    tail = (1.0 - BIN_MASS_QUANTILE) / 2.0
    low = int(np.searchsorted(cumulative, tail))
    high = int(np.searchsorted(cumulative, 1.0 - tail))

    pad = max(1, int(round((high - low) * BIN_RANGE_MARGIN)))
    low = max(0, low - pad)
    high = min(last, high + pad)
    # A single spike holds all the mass at one bin, and an empty-but-for-noise
    # file can put both ends in the same place: fall back to everything rather
    # than open on a degenerate axis.
    return (low, high) if high > low else (0, last)


def stack_mean(pieces: list[np.ndarray]) -> np.ndarray:
    """Mean of several 1-D arrays of unequal length, padding with NaN.

    The same function, and the same reasoning, as ``scan_viewer.stack_mean``.
    It is copied rather than imported because ``scan_viewer`` imports *this*
    module, so the dependency cannot run the other way.

    Row by row, never by interpolation: repeated scans step the same points,
    and one stopped part way is then simply short. A short scan leaves NaN
    where it did not reach, which is not the same as zero -- the mean over the
    tail is over the scans that got there, and a point no scan reached comes
    back NaN and is left off the plot.
    """
    if not pieces:
        return np.empty(0)
    rows = max(p.size for p in pieces)
    stack = np.full((len(pieces), rows), np.nan)
    for row, piece in enumerate(pieces):
        stack[row, : piece.size] = piece
    counted = np.count_nonzero(np.isfinite(stack), axis=0)
    # nansum of an all-NaN column is 0, so the where() is what keeps an
    # unreached point out of the plot instead of drawing it on the axis.
    return np.where(
        counted > 0, np.nansum(stack, axis=0) / np.maximum(counted, 1), np.nan
    )


def write_aligned_columns(
    path: Path, names: list[str], columns: list[np.ndarray], header: list[str]
) -> None:
    """Write *columns* side by side, space-aligned, under a commented header.

    ``scan_viewer.write_columns`` written for whitespace instead of CSV,
    because the beamline's own ``.dat`` files are SPEC-shaped -- a ``#``
    header, an ``#L`` line of column names, space-separated numbers -- and a
    file dropped beside them should read the same way. Every name here is one
    word, which is what lets the names be whitespace-separated at all.

    Each column is padded to the wider of its name and its widest value, so
    the table lines up for an eye as well as for :func:`numpy.loadtxt`.

    Columns of different lengths are squared off with blanks at the bottom. A
    value that is NaN is written ``nan`` instead: a curve normalized by a
    monitor that read zero has real holes in it, and "nothing was measured
    here" must not look like "this curve stopped earlier".
    """
    rows = max((column.size for column in columns), default=0)
    cells = [
        [
            f"{column[row]:.8g}" if row < column.size else ""
            for row in range(rows)
        ]
        for column in columns
    ]
    widths = [
        max(len(name), max((len(cell) for cell in column), default=0))
        for name, column in zip(names, cells)
    ]
    with open(path, "w") as stream:
        for line in header:
            stream.write(f"# {line}\n")
        stream.write(
            "#L "
            + "  ".join(
                name.ljust(w) for name, w in zip(names, widths)
            ).rstrip()
            + "\n"
        )
        for row in range(rows):
            stream.write(
                "   "
                + "  ".join(
                    column[row].rjust(w) for column, w in zip(cells, widths)
                ).rstrip()
                + "\n"
            )


def same_grid(first: np.ndarray, second: np.ndarray) -> bool:
    """Whether two X columns step the same points, over the length they share.

    :data:`SAME_X_STEPS` of a step is the tolerance. Shaped after
    ``scan_viewer.same_grid``; the point of it here is only to decide whether
    averaging the two is honest, so a disagreement is reported rather than
    acted on.
    """
    n = min(first.size, second.size)
    if n < 1:
        return False
    a, b = np.asarray(first[:n], float), np.asarray(second[:n], float)
    both = np.isfinite(a) & np.isfinite(b)
    if not both.any():
        return False
    step = (
        float(np.median(np.abs(np.diff(a[np.isfinite(a)])))) if n > 1 else 0.0
    )
    if step <= 0:
        # One point, or a column that does not move: fall back to exact.
        return bool(np.allclose(a[both], b[both]))
    return float(np.max(np.abs(a[both] - b[both]))) <= SAME_X_STEPS * step


# -- Reading the spectrum file ----------------------------------------------


class SpectrumData:
    """One MCA cube, summarised so that any frame range is cheap to total.

    Never holds the cube. What it holds is a cumulative sum per block of
    frames, raw and dead-time-corrected, each ``(n_blocks + 1, n_elements,
    n_bins)`` float64 -- see the module docstring for the measurements that
    shape this.
    """

    def __init__(self, path: Path):
        self.path = Path(path)
        self.master = master_path_for_spectrum(self.path)

        with h5py.File(self.path, "r") as f:
            dset = f.get(SPECTRUM_DATA_PATH)
            if dset is None or not isinstance(dset, h5py.Dataset):
                raise RuntimeError(
                    f"{self.path.name} has no spectrum cube at "
                    f"'{SPECTRUM_DATA_PATH}'."
                )
            if dset.ndim != 3:
                raise RuntimeError(
                    f"'{SPECTRUM_DATA_PATH}' in {self.path.name} is "
                    f"{dset.ndim}-dimensional; a spectrum cube is "
                    "(frames, elements, bins)."
                )
            self.n_frames, self.n_elements, self.n_bins = (
                int(n) for n in dset.shape
            )
            if self.n_frames > MAX_TOTAL_FRAMES:
                raise RuntimeError(
                    f"{self.path.name} holds {self.n_frames} frames, more than "
                    f"this viewer summarises at once ({MAX_TOTAL_FRAMES})."
                )
            self._factors = self._read_dt_factors(f)
            self._counter = self._read_array_counter(f)
            self._build_pyramid(dset)

        self.n_points = self._read_num_points()
        # One ROI trend per slot, each keyed by the bins it was taken over. A
        # single pass answers every element selection and both dead-time
        # variants, so the cache turns element ticking into no file reads at
        # all; see roi_trend.
        self._trends: dict[str, tuple[tuple, tuple]] = {}
        # The first half's own pyramid -- odd frames, or plus ones -- built on
        # first use and kept. A second streamed pass (0.98 s on scan 597's
        # 5456 frames) that a window left on "Sum" never pays; see
        # _half_pyramid.
        self._cum_half_raw: np.ndarray | None = None
        self._cum_half_dt: np.ndarray | None = None
        # half_mask, worked out once per split rather than at every redraw,
        # which asks for it from several places.
        self._half_mask: np.ndarray | None = None

        # How the frames of a point split in two, if they do: "parity" for
        # the softglue layout, "polarization" for the slow dichro one, None
        # for neither. Softglue first, so that a multi-frame scan keeps its
        # odd/even split even when its hints also say dichro.
        self.split: str | None = None
        self.pol_fields: dict[str, tuple] = {}
        self.pol_field: str | None = None
        self._pol: np.ndarray | None = None
        self._rows_per_point = 1
        if self.multi_frame and self.odd_frames is not None:
            self.split = "parity"
        elif (
            hint_scalar(self.master, "polarization") == DICHRO_HINT
            and self.row_index is not None
        ):
            self.pol_fields = polarization_fields(self.master)
            if self.pol_fields:
                self.split = "polarization"
                self.set_pol_field(next(iter(self.pol_fields)))

    # -- building -----------------------------------------------------------

    def _read_dt_factors(self, f) -> np.ndarray | None:
        """Per-frame, per-element dead-time factors, or ``None`` if unrecorded.

        Both vintages' names are tried in turn (see the module docstring). A
        source counts only if every element has it -- a half-populated set
        would correct some elements and not others, which is worse than
        correcting none, since the point of the window is comparing them.
        """
        group = f.get(NDATTR_PATH)
        if group is None:
            return None
        for templates, base in DT_SOURCES:
            names = [
                [tpl.format(n=i + base) for tpl in templates]
                for i in range(self.n_elements)
            ]
            if not all(name in group for pair in names for name in pair):
                continue
            columns = []
            for pair in names:
                values = [
                    np.asarray(group[name][()], dtype=np.float64)
                    for name in pair
                ]
                if len(values) == 1:
                    factor = values[0]
                else:
                    # ICR / OCR. A frame with no counts out would divide by
                    # zero; it also has nothing to correct, so it stays at 1.
                    icr, ocr = values
                    factor = np.divide(
                        icr, ocr, out=np.ones_like(icr), where=ocr > 0
                    )
                columns.append(factor)
            factors = np.stack(columns, axis=1)
            if factors.shape[0] != self.n_frames:
                continue
            # A factor below 1 would mean more counts out than in. Seen as
            # exact zeros on frames the detector never armed for, which would
            # otherwise erase them.
            return np.where(factors >= 1.0, factors, 1.0)
        return None

    def _read_array_counter(self, f) -> np.ndarray | None:
        """Per-frame position within its scan point, or ``None``.

        The detector's own count of frames since the point began. It restarts
        at 1 at every point, which is what makes it an exact frame-to-point
        map however ragged the scan -- the only one these files carry, since
        the per-frame timestamps are all zero. The 2025-1 vintage does not
        record it.
        """
        group = f.get(NDATTR_PATH)
        node = None if group is None else group.get(ARRAY_COUNTER_ATTR)
        if node is None:
            return None
        counter = np.asarray(node[()]).ravel()
        if counter.size != self.n_frames:
            return None
        return counter

    def _build_pyramid(self, dset):
        """One streamed pass: cumulative sums per block, raw and corrected."""
        self._block = max(1, ceil(self.n_frames / PYRAMID_BLOCKS))
        n_blocks = ceil(self.n_frames / self._block)
        shape = (n_blocks + 1, self.n_elements, self.n_bins)
        self._cum_raw = np.zeros(shape, dtype=np.float64)
        self._cum_dt = (
            np.zeros(shape, dtype=np.float64)
            if self._factors is not None
            else None
        )

        for b in range(n_blocks):
            lo = b * self._block
            hi = min(lo + self._block, self.n_frames)
            raw, corrected = self._sum_slice(dset, lo, hi)
            self._cum_raw[b + 1] = self._cum_raw[b] + raw
            if self._cum_dt is not None:
                self._cum_dt[b + 1] = self._cum_dt[b] + corrected

    def _sum_slice(
        self, dset, lo: int, hi: int, mask: np.ndarray | None = None
    ):
        """Total frames ``[lo, hi)``, raw and corrected, reading in chunks.

        *mask*, where given, is a per-frame boolean over the whole scan; only
        the frames it selects are counted. It is sliced to the chunk and
        applied after the read, because the frames wanted are every other one
        and h5py would turn a fancy index into that many separate reads.
        """
        raw = np.zeros((self.n_elements, self.n_bins), dtype=np.float64)
        corrected = (
            np.zeros((self.n_elements, self.n_bins), dtype=np.float64)
            if self._factors is not None
            else None
        )
        for start in range(lo, hi, READ_CHUNK):
            stop = min(start + READ_CHUNK, hi)
            block = dset[start:stop]
            factors = (
                None if self._factors is None else self._factors[start:stop]
            )
            if mask is not None:
                keep = mask[start:stop]
                if not keep.any():
                    continue
                block = block[keep]
                if factors is not None:
                    factors = factors[keep]
            raw += block.sum(axis=0)
            if corrected is not None:
                # einsum, not block * factors[:, :, None]: the latter would
                # build a float64 copy of the chunk (59 MB) just to sum it.
                corrected += np.einsum(
                    "ijk,ij->jk", block, factors, optimize=True
                )
        return raw, corrected

    def _read_num_points(self) -> int | None:
        """Scan points actually taken, from the length of the primary stream.

        Every field of that stream carries one row per point, so the first in
        sorted order answers for all of them and the choice is only made sorted
        so that two runs agree. The declared ``num_points`` is deliberately not
        consulted; an aborted scan declares the points it meant to take.
        """
        if self.master is None:
            return None
        try:
            with h5py.File(self.master, "r") as f:
                grp = f.get(PRIMARY_STREAM_PATH)
                if grp is None:
                    return None
                for name in sorted(grp.keys()):
                    value = (
                        grp[name].get("value")
                        if hasattr(grp[name], "get")
                        else None
                    )
                    if value is not None and value.shape:
                        return int(value.shape[0])
                return None
        except (OSError, AttributeError, ValueError, IndexError):
            return None

    # -- asking ------------------------------------------------------------

    @property
    def have_dead_time(self) -> bool:
        return self._cum_dt is not None

    def set_pol_field(self, name: str) -> None:
        """Split by retarder field *name*, one of :attr:`pol_fields`.

        Drops the half pyramid, which was built over the old field's plus
        frames; the next contrast asked for rebuilds it.
        """
        if name == self.pol_field or name not in self.pol_fields:
            return
        self.pol_field = name
        self._pol, self._rows_per_point = self.pol_fields[name]
        self._cum_half_raw = None
        self._cum_half_dt = None
        self._half_mask = None

    @property
    def frames_per_row(self) -> int | None:
        """Frames per primary-stream row, where the two divide evenly.

        ``None`` when they do not -- an aborted scan writes a ratio that means
        nothing (scan 125: 800 frames, 100 points declared, 9 taken).
        """
        if not self.n_points or self.n_points <= 0:
            return None
        if self.n_frames % self.n_points:
            return None
        return self.n_frames // self.n_points

    @property
    def frames_per_point(self) -> int | None:
        """Frames per plotted point: per row, times the rows of a dichro point."""
        per_row = self.frames_per_row
        if per_row is None:
            return None
        if self.split == "polarization":
            return per_row * self._rows_per_point
        return per_row

    @property
    def rows_per_point(self) -> int:
        """Primary rows per plotted point: 1 but on a slow dichro scan."""
        return self._rows_per_point if self.split == "polarization" else 1

    @property
    def point_index(self) -> np.ndarray | None:
        """Which plotted point each frame belongs to, as ``(n_frames,)`` ints.

        :attr:`row_index` everywhere but on a slow dichro scan, where a point
        is the :attr:`rows_per_point` rows taken at one energy -- the four
        polarization settings of a ``+ - - +`` cycle.
        """
        rows = self.row_index
        if rows is None:
            return None
        return rows // self.rows_per_point

    def reduce_rows(self, column: np.ndarray) -> np.ndarray:
        """A per-row primary column as one value per plotted point.

        The mean over the point's rows, ignoring NaN, on a slow dichro scan --
        where the energy readback differs in the fifth decimal between the
        four rows of one point -- and *column* itself otherwise.
        """
        k = self.rows_per_point
        if k == 1:
            return column
        group = np.arange(column.size) // k
        finite = np.isfinite(column)
        n = np.bincount(group[finite], minlength=group[-1] + 1)
        total = np.bincount(
            group[finite], weights=column[finite], minlength=group[-1] + 1
        )
        return np.where(n > 0, total / np.maximum(n, 1), np.nan)

    @property
    def row_index(self) -> np.ndarray | None:
        """Which primary-stream row each frame belongs to, as ``(n_frames,)`` ints.

        ``ArrayCounter`` first, because it is the only exact answer: it resets
        to 1 at every point, so ``cumsum(counter == 1) - 1`` numbers the points
        however ragged the scan. On scan 125 -- declared 100 points, aborted
        after 9, 800 frames written -- it finds ten complete 80-frame blocks,
        where dividing by either point count gives nonsense.

        Even division second, for the 2025-1 vintage, which records no counter
        and is 1:1 anyway. ``None`` when neither works, and then the caller
        plots against frame number rather than inventing a mapping.
        """
        counter = self._counter
        if counter is not None:
            starts = counter == 1
            # A file whose first frame is not the start of a point would need
            # a partial leading block this cannot size; division is no better
            # informed, but at least it does not silently mislabel it.
            if starts.any() and starts[0]:
                return np.cumsum(starts) - 1
        per_row = self.frames_per_row
        if per_row:
            return np.arange(self.n_frames) // per_row
        return None

    @property
    def multi_frame(self) -> bool:
        """Whether this scan took more than one vortex frame per point.

        The sgz layout, and the one condition under which the odd/even
        contrasts mean anything: with one frame per point there are no two
        halves to tell apart.

        Judged on the *median* point rather than the smallest. An aborted scan
        leaves a short trailing point -- scan 125 writes ten 80-frame blocks
        against the nine rows its stream recorded -- and that one ragged end
        says nothing about how the scan was run.
        """
        index = self.row_index
        if index is None or index.size == 0:
            return False
        return float(np.median(np.bincount(index))) >= 2.0

    @property
    def odd_frames(self) -> np.ndarray | None:
        """Mask of the odd-numbered frames, counting from 1 within their point.

        Frame 1 of a point is odd, frame 2 even, and so on -- the user's
        numbering, and the only thing that fixes the sign of a difference, so
        it is repeated on every label that carries one.

        ``ArrayCounter`` answers exactly, being a 1-based position that
        restarts at each point (1..88 on the sgz scans). Where a file lacks it
        the position within an evenly divided point stands in, and where
        neither is available there is no numbering to speak of and this is
        ``None`` -- which only happens on scans that are not ``multi_frame``
        anyway.
        """
        counter = self._counter
        if counter is not None:
            starts = counter == 1
            if starts.any() and starts[0]:
                return (counter % 2) == 1
        per_row = self.frames_per_row
        if per_row:
            # Position 0 is frame 1, so an even position is an odd frame.
            return (np.arange(self.n_frames) % per_row) % 2 == 0
        return None

    @property
    def half_mask(self) -> np.ndarray | None:
        """The frames of the first half, as a per-frame boolean.

        :attr:`odd_frames` under the parity split. Under the polarization
        split the frames whose row read the retarder field above the middle
        of its range: "plus" is the larger reading, the convention
        ``_scan_viewer_base.reduce_dichro`` uses, binary however many
        settings the readback shows.

        A frame past the last row the scan recorded -- the detector can
        finish a point the scan never wrote down -- takes the setting of the
        same place in the first point's cycle, since the cycle is fixed;
        otherwise it would fall into the minus half by default. ``None`` when
        there is no split.

        Cached until :meth:`set_pol_field` changes the split, and read-only,
        since every caller shares the one array.
        """
        if self._half_mask is None:
            mask = self._build_half_mask()
            if mask is not None:
                mask.flags.writeable = False
            self._half_mask = mask
        return self._half_mask

    def _build_half_mask(self) -> np.ndarray | None:
        """:attr:`half_mask`, worked out from scratch."""
        if self.split == "parity":
            mask = self.odd_frames
            return None if mask is None else np.array(mask, dtype=bool)
        if self.split != "polarization":
            return None
        pol = self._pol
        finite = pol[np.isfinite(pol)]
        plus_rows = pol > (finite.min() + finite.max()) / 2.0
        k = self._rows_per_point
        # A row whose readback was not recorded is placed the same way.
        unread = np.flatnonzero(~np.isfinite(pol))
        plus_rows[unread] = plus_rows[unread % k]
        rows = self.row_index
        known = rows < plus_rows.size
        mask = np.empty(self.n_frames, dtype=bool)
        mask[known] = plus_rows[rows[known]]
        mask[~known] = plus_rows[rows[~known] % k]
        return mask

    def roi_trend(
        self, lo: int, hi: int, slot: str = "roi"
    ) -> tuple[np.ndarray, np.ndarray | None]:
        """Counts in bins ``[lo, hi]`` per frame, as ``(n_frames, n_elements)``.

        Raw and dead-time corrected, both from the one pass -- the correction
        is a per-frame, per-element factor, constant across bins, so summing
        the bins first and scaling after is the same number as scaling each bin
        and summing, for a fraction of the arithmetic.

        The pyramid cannot serve this: it is cumulative *per block*, so it has
        no frame interiors left to report. So this reads the cube, in
        ``READ_CHUNK`` blocks like :meth:`_sum_slice` -- 0.08 s for 800 frames,
        1.0 s for 8000 -- and the result is cached on ``(lo, hi)``. One array
        answers every element selection and both dead-time variants, which is
        what keeps ticking an element off a redraw rather than a re-read.

        *slot* is which cache the answer is kept in. Several callers want
        different ranges at the same time -- the ROI band, and one band per
        computed monitor -- and a single slot would make every redraw read
        the cube again for each of them. A slot each, rather than a dict of
        the last few ranges: a drag makes a new key per step, so an eviction
        policy would throw away the other bands' arrays on every one of
        them. Nothing is evicted, so the cost is one such array per slot in
        use -- 0.6 MB per slot on scan 597, and only for a monitor that has
        actually been divided by.
        """
        lo = max(0, min(int(lo), self.n_bins - 1))
        hi = max(lo, min(int(hi), self.n_bins - 1))
        held = self._trends.get(slot)
        if held is not None and held[0] == (lo, hi):
            return held[1]

        raw = np.zeros((self.n_frames, self.n_elements), dtype=np.float64)
        corrected = np.zeros_like(raw) if self._factors is not None else None
        with h5py.File(self.path, "r") as f:
            dset = f[SPECTRUM_DATA_PATH]
            for start in range(0, self.n_frames, READ_CHUNK):
                stop = min(start + READ_CHUNK, self.n_frames)
                block = dset[start:stop, :, lo : hi + 1].sum(axis=2)
                raw[start:stop] = block
                if corrected is not None:
                    corrected[start:stop] = block * self._factors[start:stop]

        self._trends[slot] = ((lo, hi), (raw, corrected))
        return self._trends[slot][1]

    def weighted_trend(
        self, lo: int, hi: int, weights: np.ndarray, slot: str = "fit"
    ) -> tuple[np.ndarray, np.ndarray | None]:
        """:meth:`roi_trend` with a weight per bin and element instead of a box.

        *weights* is ``(n_elements, hi - lo + 1)``: element ``e``'s value in
        a frame is ``frame[e, lo:hi + 1] @ weights[e]``. With the weights from
        :func:`spectrum_fit.area_weights` that is the frame's fitted peak
        area, and being linear in the frame it totals over points and halves
        exactly as an ROI sum does -- which is why everything downstream of
        :meth:`roi_trend` takes this unchanged. A row of NaN, for an element
        with no fit, gives that element NaN throughout.

        Dead time is applied per frame afterwards, as there: a factor
        constant across bins commutes with the dot product. Cached under
        *slot* on the window and the weights themselves, so refitting is a
        new pass and nothing else is.
        """
        lo, hi = int(lo), int(hi)
        weights = np.asarray(weights, dtype=np.float64)
        if lo < 0 or hi >= self.n_bins or hi < lo:
            raise ValueError(
                f"{self.path.name}: fit window {lo}-{hi} is outside its "
                f"{self.n_bins} bins"
            )
        if weights.shape != (self.n_elements, hi - lo + 1):
            raise ValueError(
                f"{self.path.name}: weights {weights.shape} do not match "
                f"{self.n_elements} elements over bins {lo}-{hi}"
            )
        key = (lo, hi, hash(weights.tobytes()))
        held = self._trends.get(slot)
        if held is not None and held[0] == key:
            return held[1]

        raw = np.zeros((self.n_frames, self.n_elements), dtype=np.float64)
        corrected = np.zeros_like(raw) if self._factors is not None else None
        with h5py.File(self.path, "r") as f:
            dset = f[SPECTRUM_DATA_PATH]
            for start in range(0, self.n_frames, READ_CHUNK):
                stop = min(start + READ_CHUNK, self.n_frames)
                block = np.einsum(
                    "fek,ek->fe", dset[start:stop, :, lo : hi + 1], weights
                )
                raw[start:stop] = block
                if corrected is not None:
                    corrected[start:stop] = block * self._factors[start:stop]

        self._trends[slot] = (key, (raw, corrected))
        return self._trends[slot][1]

    def _half_pyramid(self):
        """Build, once, the same cumulative pyramid over the first half alone.

        The odd frames under the parity split, the plus ones under the
        polarization split -- whatever :attr:`half_mask` selects.

        A second streamed pass -- 0.98 s over scan 597's 5456 frames, against
        1.27 s for the pass at open -- paid the first time a contrast is asked
        for and never by a window that stays on "Sum".

        Only the first half is stored: the second is the whole minus this, so
        the file is read once more rather than twice and one array pair is
        kept rather than two.

        The mask has to be carried in rather than taken as block parity.
        ``PYRAMID_BLOCKS = 128`` makes the block 43 frames long on a
        5456-frame scan, which is odd, so from the second block on the
        positions within a block and the frames within a point disagree.
        """
        if self._cum_half_raw is not None:
            return
        mask = self.half_mask
        if mask is None:
            raise ValueError(
                f"{self.path.name} records no way to split the frames of its "
                "scan points in two."
            )
        n_blocks = self._cum_raw.shape[0] - 1
        self._cum_half_raw = np.zeros_like(self._cum_raw)
        self._cum_half_dt = (
            None if self._cum_dt is None else np.zeros_like(self._cum_dt)
        )
        with h5py.File(self.path, "r") as f:
            dset = f[SPECTRUM_DATA_PATH]
            for b in range(n_blocks):
                lo = b * self._block
                hi = min(lo + self._block, self.n_frames)
                raw, corrected = self._sum_slice(dset, lo, hi, mask)
                self._cum_half_raw[b + 1] = self._cum_half_raw[b] + raw
                if self._cum_half_dt is not None:
                    self._cum_half_dt[b + 1] = self._cum_half_dt[b] + corrected

    def range_sum(
        self, first: int, last: int, dead_time: bool, part: str = "all"
    ) -> np.ndarray:
        """Total frames *first* to *last* inclusive, as ``(n_elements, n_bins)``.

        Whole blocks come out of the pyramid by subtraction; the partial block
        at each end is read from the file. Clamped rather than refused, because
        one spin-box range is shared by scans of different length.

        *part* picks which frames of each scan point are counted, numbering
        them from 1: ``"all"``, ``"odd"``, ``"even"``, or ``"difference"`` for
        odd minus even -- "odd" being the first half of :attr:`half_mask`,
        which is the plus frames on a slow dichro scan. Everything but
        ``"all"`` needs :attr:`half_mask`, and
        the first such call builds :meth:`_half_pyramid`; after that they are
        all subtractions and cost what ``"all"`` costs.
        """
        lo = max(0, int(first))
        hi = min(self.n_frames, int(last) + 1)
        if hi <= lo:
            return np.zeros((self.n_elements, self.n_bins), dtype=np.float64)
        if part not in ("all", "odd", "even", "difference"):
            raise ValueError(f"range_sum: no such part {part!r}")

        if part != "all":
            self._half_pyramid()
        if part == "even":
            return self.range_sum(first, last, dead_time) - self.range_sum(
                first, last, dead_time, "odd"
            )
        if part == "difference":
            odd = self.range_sum(first, last, dead_time, "odd")
            return odd - (self.range_sum(first, last, dead_time) - odd)

        half_only = part == "odd"
        use_dt = dead_time and self._cum_dt is not None
        if half_only:
            cum = self._cum_half_dt if use_dt else self._cum_half_raw
        else:
            cum = self._cum_dt if use_dt else self._cum_raw
        block = self._block
        # The first block boundary at or after lo, and the last at or before hi.
        i = ceil(lo / block)
        j = hi // block

        if i >= j:
            # No whole block in between, so there is nothing to subtract.
            return self._read_range(lo, hi, use_dt, half_only)

        total = cum[j] - cum[i]
        if lo < i * block:
            total = total + self._read_range(lo, i * block, use_dt, half_only)
        if j * block < hi:
            total = total + self._read_range(j * block, hi, use_dt, half_only)
        return total

    def _read_range(
        self, lo: int, hi: int, dead_time: bool, half_only: bool = False
    ) -> np.ndarray:
        """Sum frames ``[lo, hi)`` straight from the file."""
        mask = self.half_mask if half_only else None
        with h5py.File(self.path, "r") as f:
            raw, corrected = self._sum_slice(
                f[SPECTRUM_DATA_PATH], lo, hi, mask
            )
        return corrected if dead_time and corrected is not None else raw
