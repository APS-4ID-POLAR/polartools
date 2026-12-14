"""
Runs of the database read as master files, for experiments whose files are out
of reach.

The scan viewer reads ``*_master.hdf`` files by path. Where this computer
cannot see an experiment's folder (``/gdata`` is not mounted everywhere), its
runs are read from the MongoDB database instead, the way pydiffit reads them:
nothing is written to disk.

- Listing an experiment (:meth:`DatabaseExperiment.update`) reads the runs'
  start and stop documents and one aggregation over their events -- about
  3 s for the 469 runs of an experiment -- and registers each run with
  :mod:`polartools.master_file` under the path its master was written to.
  :func:`~polartools.master_file.read_scan_info` then answers for that path
  from the documents (:meth:`DatabaseRun.scan_info`), so the listing builds
  nothing.
- A run's master is built only when something opens it -- selecting the
  scan -- from its documents, in memory (:meth:`DatabaseRun.open`, about
  0.2 s), and the last few are kept.
- The detector files (PAD, Vortex) are not in the database, only their
  paths, recorded relative to the master. As a run keeps its master's real
  path, they are looked for where they really are: found where that folder
  is mounted, absent where it is not.

A run still going is read the same way, live: :func:`find_running_run`
finds it (the newest run of the catalog, if it has not ended and its master
belongs in the folder being browsed), and :meth:`DatabaseRun.refresh` reads
the events it has added since the last call and rebuilds its master in
memory -- the browser registers it with
:func:`~polartools.master_file.register_live_run`, its file not being
written until the run ends.

The documents are read straight from the MongoDB collections rather than
through databroker's ``run.documents()``, which spends ~0.35 s a run on
overhead where the reads themselves take a few ms.

.. autosummary::
    ~mongo_catalog_names
    ~default_catalog
    ~files_here
    ~find_running_run
    ~DatabaseExperiment
    ~DatabaseRun
"""

import io
import os
import re
import time
from collections import OrderedDict
from datetime import datetime
from pathlib import Path

import h5py
import numpy as np
import yaml
from apstools.callbacks import NXWriter

from .load_data import DEFAULT_CATALOG, _run_start_collection
from .master_file import DICHRO_STREAM
from .master_file import HDF_SUFFIXES
from .master_file import PRIMARY_STREAM
from .master_file import blank_scan_info
from .master_file import dwell_time
from .master_file import fill_scan_info_metadata
from .master_file import register_database_runs

MASTER_SUFFIX = "_master.hdf"
# What the listing reads of each start document: everything read_scan_info
# and the detector-file lookups ask for, and not the rest. Full documents run
# to hundreds of kB (iconfig, session_state), and plan_args alone to megabytes
# for list scans, which keep every position there; nothing reads plan_args
# from the scan info, and the built master still has it.
LISTING_FIELDS = (
    "uid",
    "time",
    "scan_id",
    "plan_name",
    "num_points",
    "motors",
    "shape",
    "detectors",
    "hints",
    "master_file_path",
    "experiment_path",
    "detectors_file_relative_path",
    "pva_streaming",
)
# Masters built in memory and kept, newest use last (~0.4 MB each).
IMAGE_CACHE_SIZE = 64
_IMAGES: "OrderedDict[str, bytes]" = OrderedDict()
# A run without a stop document is taken for one still going only if it has
# started, or recorded an event, within this many seconds; older, it was cut
# off (the session ended without closing it) and is no longer live.
LIVE_STALE_S = 3600


# -- Which database, and whether it is needed ---------------------------------


def mongo_catalog_names():
    """The databroker catalogs of this computer that are MongoDB databases.

    Told apart by their intake entry, whose arguments name a
    ``metadatastore_db``; no database is connected to. The msgpack catalogs
    (packed copies, test data) are not offered: only a MongoDB database can
    list its experiments.
    """
    from databroker import catalog

    names = []
    for name in list(catalog):
        try:
            args = catalog._entries[name].describe().get("args") or {}
        except Exception:  # an entry intake cannot describe
            continue
        if "metadatastore_db" in args:
            names.append(name)
    return names


def default_catalog(preferred=None, names=None):
    """The catalog to start with: ``preferred`` (the last one chosen) if it is
    there, else "4id_polar", else the first; None if there are none."""
    names = mongo_catalog_names() if names is None else list(names)
    for name in (preferred, DEFAULT_CATALOG):
        if name and name in names:
            return name
    return names[0] if names else None


def _is_master_name(name):
    stem, ext = os.path.splitext(name)
    return ext.lower() in HDF_SUFFIXES and stem.endswith("_master")


def files_here(experiment_path):
    """Whether this computer sees the experiment's master files: its folder
    exists and holds at least one ``*_master.hdf``. One directory listing, no
    file opened."""
    try:
        with os.scandir(experiment_path) as it:
            return any(_is_master_name(e.name) for e in it)
    except (OSError, TypeError):
        return False


# -- One run ------------------------------------------------------------------


def master_path(start):
    """Where a run's master was written: as the run recorded it, else as POLAR
    names them, in the experiment's folder."""
    recorded = start.get("master_file_path") or ""
    if recorded and _is_master_name(os.path.basename(recorded)):
        return Path(recorded)
    folder = start.get("experiment_path") or ""
    return (
        Path(folder)
        / f"scan_{int(start.get('scan_id') or 0):06d}{MASTER_SUFFIX}"
    )


def metadata_text(value) -> str:
    """A run-start value as a master's metadata holds it (NXWriter's
    ``write_metadata``): YAML for a list or dict, else plain text."""
    if value is None:
        return ""
    if isinstance(value, (dict, list, tuple)):
        return yaml.dump(value)
    return str(value)


class DatabaseRun:
    """One run of the database, standing in for its master file.

    ``start`` holds the :data:`LISTING_FIELDS` of the start document, ``stop``
    the stop document, ``summary`` what the listing aggregation found of its
    primary stream: the first and last event's data (``first``, ``last``),
    the number of events (``n``) and the scaler clocks' readings
    (``clocks``: name -> values).

    Without a stop document the run is still going (``running``): each
    :meth:`refresh` reads what it has added and rebuilds its master, and the
    scan info and the master are those of the run so far.
    """

    def __init__(self, db, start, stop, summary=None):
        self._db = db
        self.start = start
        self.stop = stop
        self.summary = summary or {}
        self.uid = start["uid"]
        self.path = master_path(start)
        self._info = None
        self._info_of = None
        # A running run, once refreshed: what has been read of it
        # (self._docs) and what was made of that (self._live: the master's
        # bytes, the summary and the events per stream).
        self._docs = None
        self._live = None

    @property
    def running(self) -> bool:
        """Whether the run has not ended (as last read)."""
        return self.stop is None

    def metadata_text(self, key: str) -> str:
        if key == "run_start_uid":
            return self.uid
        return metadata_text(self.start.get(key))

    def scan_info(self) -> dict:
        """What :func:`~polartools.master_file.read_scan_info` reads from the
        master, from the documents: the metadata parsed as the file's is,
        the points recorded from the stop document, and the motors' travel
        and the dwell from the listing aggregation."""
        live = self._live
        if self._info is not None and self._info_of is live:
            return self._info
        if live is not None:
            summary, events = live["summary"], live["counts"]
        else:
            summary = self.summary
            events = (self.stop or {}).get("num_events") or {}
        info = blank_scan_info(self.path.name)
        fill_scan_info_metadata(info, self.metadata_text)
        # plan_args is not read for the listing; see LISTING_FIELDS.
        info["recorded"] = int(
            events.get(DICHRO_STREAM) or events.get(PRIMARY_STREAM) or 0
        )
        first = summary.get("first") or {}
        last = summary.get("last") or {}
        n = int(summary.get("n") or 0)
        for motor in info["motors"]:
            try:
                info["ranges"].append(
                    (motor, float(first[motor]), float(last[motor]), n)
                )
            except (KeyError, TypeError, ValueError):
                continue
        clocks = summary.get("clocks") or {}
        if clocks:
            info["count_time"] = dwell_time(clocks[sorted(clocks)[0]])
        stamps = summary.get("stamps") or {}
        if stamps:
            t0 = stamps[sorted(stamps)[0]]
            info["started"] = datetime.fromtimestamp(t0).isoformat()[:19]
        self._info, self._info_of = info, live
        return info

    def open(self):
        """The run's master, built in memory from its documents the first
        time (see :class:`_MasterBuilder`), as an open read-only h5py file.
        A running run's is the run so far, as last refreshed."""
        if self._live is None and self.running:
            self.refresh()
        live = self._live
        if live is not None:
            return h5py.File(io.BytesIO(live["image"]), "r")
        image = _IMAGES.get(self.uid)
        if image is None:
            image = self._build()
            _IMAGES[self.uid] = image
            while len(_IMAGES) > IMAGE_CACHE_SIZE:
                _IMAGES.popitem(last=False)
        else:
            _IMAGES.move_to_end(self.uid)
        return h5py.File(io.BytesIO(image), "r")

    def refresh(self) -> bool:
        """Read what a running run has added since the last call -- its new
        events, new streams, and its stop document once it has ended -- and
        rebuild its master from all of it. Returns whether anything changed.

        Only the events newer than the last one read are fetched (the
        database indexes events by descriptor and time), so a refresh costs
        a few ms plus the build, ~0.2 s.
        """
        db = self._db
        docs = self._docs
        if docs is None:
            start = db["run_start"].find_one({"uid": self.uid}, {"_id": 0})
            docs = {"start": start, "events": [], "seen": set(), "last": None}
        # The stop document first: events are all written before it, so
        # those read after it are the run's last.
        stop = self.stop
        if stop is None:
            stop = db["run_stop"].find_one({"run_start": self.uid}, {"_id": 0})
        descriptors = list(
            db["event_descriptor"]
            .find({"run_start": self.uid}, {"_id": 0})
            .sort("time", 1)
        )
        query = {"descriptor": {"$in": [d["uid"] for d in descriptors]}}
        if docs["last"] is not None:
            query = {"$and": [query, {"time": {"$gte": docs["last"]}}]}
        new = [
            e
            for e in db["event"].find(query, {"_id": 0}).sort("time", 1)
            if e["uid"] not in docs["seen"]
        ]
        unchanged = (
            self._live is not None
            and not new
            and len(descriptors) == len(docs.get("descriptors", ()))
            and (stop is None) == (self.stop is None)
        )
        self._docs = docs
        if unchanged:
            return False
        docs["descriptors"] = descriptors
        docs["events"].extend(new)
        docs["seen"].update(e["uid"] for e in new)
        if docs["events"]:
            docs["last"] = docs["events"][-1]["time"]
        names = {d["uid"]: d["name"] for d in descriptors}
        counts: dict[str, int] = {}
        for event in docs["events"]:
            name = names.get(event["descriptor"])
            counts[name] = counts.get(name, 0) + 1
        primary = next(
            (d["uid"] for d in descriptors if d["name"] == PRIMARY_STREAM), None
        )
        live = {
            "image": _build_image(
                self.path,
                docs["start"],
                descriptors,
                docs["events"],
                stop or self._stand_in_stop(),
            ),
            "summary": _summary_of(
                [e for e in docs["events"] if e["descriptor"] == primary]
            ),
            "counts": counts,
        }
        # One assignment each, so a reader in another thread sees the run
        # before or after, never half of it.
        self._live = live
        self.stop = stop
        return True

    def last_activity(self) -> float:
        """When the run last recorded something, as far as read: its last
        event, else its start (epoch seconds)."""
        docs = self._docs or {}
        return docs.get("last") or self.start.get("time") or 0.0

    def _stand_in_stop(self) -> dict:
        """What the writer is given for a stop document while there is none."""
        return {
            "uid": "",
            "run_start": self.uid,
            "time": time.time(),
            "exit_status": "running",
            "reason": "still running",
            "num_events": {},
        }

    def _build(self) -> bytes:
        db = self._db
        start = db["run_start"].find_one({"uid": self.uid}, {"_id": 0})
        descriptors = list(
            db["event_descriptor"]
            .find({"run_start": self.uid}, {"_id": 0})
            .sort("time", 1)
        )
        events = (
            db["event"]
            .find(
                {"descriptor": {"$in": [d["uid"] for d in descriptors]}},
                {"_id": 0},
            )
            .sort("time", 1)
        )
        return _build_image(self.path, start, descriptors, events, self.stop)


def _build_image(path, start, descriptors, events, stop) -> bytes:
    """A master built in memory from a run's documents (its file's bytes)."""
    buffer = io.BytesIO()
    builder = _MasterBuilder(buffer, str(path))
    builder.receiver("start", start)
    for doc in descriptors:
        builder.receiver("descriptor", doc)
    for doc in events:
        builder.receiver("event", doc)
    builder.receiver("stop", stop)
    return buffer.getvalue()


def _summary_of(events) -> dict:
    """What the listing aggregation (:func:`_summary_pipeline`) gives for a
    primary stream, from its events at hand."""
    events = sorted(events, key=lambda e: e.get("seq_num", 0))
    if not events:
        return {}
    first = events[0]["data"]
    clock = re.compile(CLOCK_PATTERN)
    clocks: dict[str, list] = {}
    for event in events:
        for key, value in event["data"].items():
            if clock.search(key):
                clocks.setdefault(key, []).append(value)
    return {
        "first": first,
        "last": events[-1]["data"],
        "n": len(events),
        "clocks": clocks,
        "stamps": {
            k: v
            for k, v in (events[0].get("timestamps") or {}).items()
            if k in first
        },
    }


def _same_folder(a, b) -> bool:
    if str(a) == str(b):
        return True
    try:
        return os.path.samefile(a, b)
    except OSError:
        return False


def find_running_run(coll, db, folder):
    """The run going on now, if its master belongs in ``folder``.

    ``coll`` is a catalog's run-start collection and ``db`` its database
    (``_run_start_collection(cat)``, ``cat._metadatastore_db``). The newest
    run of the catalog is taken -- runs follow one another, so only it can
    be going -- if it has no stop document, has started or recorded an
    event within :data:`LIVE_STALE_S`, and its master is to be written to
    ``folder`` (the same path, or the same folder reached another way). Its
    ``path`` is then put in ``folder``, as that folder is listed.
    """
    projection = {"_id": 0, **{k: 1 for k in LISTING_FIELDS}}
    newest = list(coll.find({}, projection).sort("time", -1).limit(1))
    if not newest:
        return None
    start = newest[0]
    if db["run_stop"].find_one({"run_start": start["uid"]}, {"_id": 0}):
        return None
    path = master_path(start)
    if not _same_folder(path.parent, folder):
        return None
    if time.time() - (start.get("time") or 0) > LIVE_STALE_S:
        descriptors = [
            d["uid"]
            for d in db["event_descriptor"].find(
                {"run_start": start["uid"]}, {"_id": 0, "uid": 1}
            )
        ]
        latest = list(
            db["event"]
            .find({"descriptor": {"$in": descriptors}}, {"_id": 0, "time": 1})
            .sort("time", -1)
            .limit(1)
        )
        if not latest or time.time() - latest[0]["time"] > LIVE_STALE_S:
            return None
    run = DatabaseRun(db, start, None)
    run.path = Path(folder) / path.name
    return run


class _MasterBuilder(NXWriter):
    """apstools' NXWriter -- the class POLAR's ``MyNXWriter`` derives from --
    cut down to what the scan viewer reads, and writing into memory.

    The viewer reads two groups of a master and nothing else:
    ``entry/instrument/bluesky/metadata``, written here by NXWriter's own
    ``write_metadata``, and ``entry/instrument/bluesky/streams``, written in
    NXWriter's layout less what nothing reads -- each field's descriptive
    attributes (units, limits, PV source) and the baseline's
    ``value_start``/``value_end`` (``read_baseline`` takes the first and last
    rows instead). The full writer spent 2.2 s on a run with 529 baseline
    fields, most of it on 18 672 attributes; this spends ~0.2 s. The
    instrument groups NXWriter builds from the baseline (monochromator,
    sample, source) are left out as well, and nothing is copied from detector
    files.
    """

    def __init__(self, buffer, name):
        super().__init__()
        self._buffer = buffer
        self._name = name

    def writer(self):
        try:
            with h5py.File(self._buffer, "w", libver="latest") as self.root:
                self.write_root(self._name)
        finally:
            self.root = None

    def write_entry(self):
        entry = self.root.create_group("entry")
        entry.attrs["NX_class"] = "NXentry"
        instrument = entry.create_group("instrument")
        instrument.attrs["NX_class"] = "NXinstrument"
        bluesky = instrument.create_group("bluesky")
        bluesky.attrs["NX_class"] = "NXnote"
        self.write_metadata(bluesky)
        self.write_streams(bluesky)
        return entry

    def write_streams(self, parent):
        streams = parent.create_group("streams")
        for stream, uids in self.streams.items():
            group = streams.create_group(stream)
            group.attrs["uid"] = uids[0]
            for key, entry in self.acquisitions[uids[0]]["data"].items():
                if entry["external"]:
                    continue  # in the detector's own file, not the master
                value = self._array(entry)
                if value is None:
                    continue
                field = group.create_group(self.nexus_name(key))
                field.create_dataset("value", data=value)
                if stream == "baseline":
                    continue
                t = np.asarray(entry["time"], dtype=float)
                field.create_dataset("EPOCH", data=t)
                ds = field.create_dataset("time", data=t - t[0])
                ds.attrs["start_time"] = t[0]
                ds.attrs["start_time_iso"] = datetime.fromtimestamp(
                    t[0]
                ).isoformat()
        return streams

    def _array(self, entry):
        """A field's values as something h5py can store, or None."""
        data = entry["data"]
        try:
            if entry["dtype"] == "string":
                return self.h5string(data)
            return np.asarray(data)
        except (TypeError, ValueError):
            return None

    def stop(self, doc):
        self._tidy_streams()
        super().stop(doc)

    def _tidy_streams(self):
        """What NXWriter cannot write, made writable: a stream recorded under
        several descriptors (merged into one), and fields or streams without a
        single value (dropped; NXWriter needs a first time stamp)."""
        for stream, uids in list(self.streams.items()):
            acqs = [
                self.acquisitions[u] for u in uids if u in self.acquisitions
            ]
            for acq in acqs:
                acq["data"] = {
                    k: v for k, v in acq["data"].items() if v["data"]
                }
            acqs = [acq for acq in acqs if acq["data"]]
            if not acqs:
                del self.streams[stream]
                continue
            first = acqs[0]["data"]
            for acq in acqs[1:]:
                for k, v in acq["data"].items():
                    if k in first:
                        first[k]["data"] += v["data"]
                        first[k]["time"] += v["time"]
                    else:
                        first[k] = v
            keep = next(u for u in uids if self.acquisitions.get(u) is acqs[0])
            self.streams[stream] = [keep]


# -- One experiment -------------------------------------------------------------

# The listing aggregation: per primary stream, its first and last event's data
# and time stamps, its number of events, and every reading of the scaler
# clocks (the dwell is their commonest value, as read_scan_info takes it).
# One round trip for a whole experiment: 1.3 s for the 462 streams of 469 runs.
CLOCK_PATTERN = "^scaler.*_time$"


def _summary_pipeline(descriptors):
    return [
        {"$match": {"descriptor": {"$in": list(descriptors)}}},
        {"$sort": {"descriptor": 1, "seq_num": 1}},
        {
            "$group": {
                "_id": "$descriptor",
                "first": {"$first": "$data"},
                "last": {"$last": "$data"},
                "stamps": {"$first": "$timestamps"},
                "n": {"$sum": 1},
                "clocks": {
                    "$push": {
                        "$filter": {
                            "input": {"$objectToArray": "$data"},
                            "cond": {
                                "$regexMatch": {
                                    "input": "$$this.k",
                                    "regex": CLOCK_PATTERN,
                                }
                            },
                        }
                    }
                },
            }
        },
    ]


def _summaries(db, descriptors):
    """descriptor uid -> the summary :class:`DatabaseRun` takes."""
    out = {}
    if not descriptors:
        return out
    for doc in db["event"].aggregate(
        _summary_pipeline(descriptors), allowDiskUse=True
    ):
        clocks = {}
        for readings in doc.get("clocks") or []:
            for item in readings:
                clocks.setdefault(item["k"], []).append(item["v"])
        first = doc.get("first") or {}
        out[doc["_id"]] = {
            "first": first,
            "last": doc.get("last") or {},
            "n": doc.get("n") or 0,
            "clocks": clocks,
            "stamps": {
                k: v for k, v in (doc.get("stamps") or {}).items() if k in first
            },
        }
    return out


class DatabaseExperiment:
    """The runs of one experiment, read from the database and registered with
    :mod:`polartools.master_file` under their masters' paths.

    ``cat`` is the catalog :func:`polartools.load_data.load_experiment`
    returns for it (a MongoDB catalog; its search decides which runs), and
    ``folder`` the experiment's folder, where its masters were written.

    :meth:`update` reads what is new -- everything the first time, then the
    runs started since and the one that was still going -- and :meth:`register`
    hands it to ``master_file``. The two are apart so that the reading can
    run in a thread and the registering where the registry is read.
    """

    def __init__(self, cat, folder):
        self._coll = _run_start_collection(cat)
        self._db = cat._metadatastore_db
        self._query = dict(getattr(cat, "_query", None) or {})
        self.folder = Path(folder)
        self.known: set[str] = set()
        self._since = None  # start time from which to look again

    def update(self):
        """Read the runs not read yet: ``(runs, running)``, the new
        :class:`DatabaseRun` objects, oldest first, and the newest run if it
        is still going (None if not; it is among ``runs`` once it has ended).
        A run that ended without a point is left out, as no master is
        written for it."""
        query = dict(self._query)
        if self._since is not None:
            query = {"$and": [self._query, {"time": {"$gte": self._since}}]}
        projection = {"_id": 0, **{k: 1 for k in LISTING_FIELDS}}
        starts = [
            s
            for s in self._coll.find(query, projection).sort("time", 1)
            if s["uid"] not in self.known
        ]
        if not starts:
            return [], None
        uids = [s["uid"] for s in starts]
        stops = {
            d["run_start"]: d
            for d in self._db["run_stop"].find(
                {"run_start": {"$in": uids}}, {"_id": 0}
            )
        }
        primary = {
            d["run_start"]: d["uid"]
            for d in self._db["event_descriptor"].find(
                {"run_start": {"$in": uids}, "name": PRIMARY_STREAM},
                {"_id": 0, "uid": 1, "run_start": 1},
            )
        }
        summaries = _summaries(self._db, list(primary.values()))

        runs = []
        running = None
        for i, start in enumerate(starts):
            stop = stops.get(start["uid"])
            if stop is None:
                if i == len(starts) - 1:
                    # Runs follow one another: only the newest can still be
                    # going. Look again from it; an older run without an end
                    # was cut off and never gets a master.
                    running = DatabaseRun(self._db, start, None)
                    self._since = start["time"]
                else:
                    self.known.add(start["uid"])
                continue
            self.known.add(start["uid"])
            if not ((stop.get("num_events") or {}).get(PRIMARY_STREAM)):
                continue
            summary = summaries.get(primary.get(start["uid"]))
            runs.append(DatabaseRun(self._db, start, stop, summary))
        if running is None:
            self._since = starts[-1]["time"]
        return runs, running

    def register(self, runs):
        """Answer for ``runs`` under their masters' paths (see
        :func:`polartools.master_file.register_database_runs`)."""
        register_database_runs(self.folder, runs)
