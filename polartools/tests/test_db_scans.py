# Copyright (c) 2020, UChicago Argonne, LLC.
# See LICENSE file for details.

"""Runs of the database standing in for master files (db_scans).

MongoDB is stood in for by in-memory collections that answer the few queries
db_scans makes: equality, ``$in``, ``$gte`` and ``$and`` matches, a
projection, a sort, and the listing aggregation (computed here in Python).
"""

import re
from datetime import datetime
from types import SimpleNamespace

import pytest

from polartools import db_scans as ds
from polartools import master_file as mf

EXPERIMENT = "/gdata/dm/4ID/2026-3/Test_26-3/data/lineup"


class _Cursor(list):
    def sort(self, key, direction=1):
        return _Cursor(
            sorted(self, key=lambda d: d.get(key), reverse=direction < 0)
        )

    def limit(self, n):
        return _Cursor(self[:n])


def _match(doc, query):
    for key, want in query.items():
        if key == "$and":
            if not all(_match(doc, q) for q in want):
                return False
        elif isinstance(want, dict) and "$in" in want:
            if doc.get(key) not in want["$in"]:
                return False
        elif isinstance(want, dict) and "$gte" in want:
            if doc.get(key) is None or doc[key] < want["$gte"]:
                return False
        elif doc.get(key) != want:
            return False
    return True


class _Collection:
    def __init__(self, docs):
        self.docs = docs

    @staticmethod
    def _project(doc, projection):
        keep = [k for k, v in (projection or {}).items() if v and k != "_id"]
        return {k: doc[k] for k in keep if k in doc} if keep else dict(doc)

    def find(self, query=None, projection=None):
        return _Cursor(
            self._project(d, projection)
            for d in self.docs
            if _match(d, query or {})
        )

    def find_one(self, query=None, projection=None):
        found = self.find(query, projection)
        return found[0] if found else None

    def aggregate(self, pipeline, allowDiskUse=False):
        """The listing aggregation (db_scans._summary_pipeline)."""
        match = pipeline[0]["$match"]
        groups = {}
        for doc in sorted(
            (d for d in self.docs if _match(d, match)),
            key=lambda d: (d["descriptor"], d["seq_num"]),
        ):
            groups.setdefault(doc["descriptor"], []).append(doc)
        for uid, docs in groups.items():
            yield {
                "_id": uid,
                "first": docs[0]["data"],
                "last": docs[-1]["data"],
                "stamps": docs[0]["timestamps"],
                "n": len(docs),
                "clocks": [
                    [
                        {"k": k, "v": v}
                        for k, v in d["data"].items()
                        if re.search(ds.CLOCK_PATTERN, k)
                    ]
                    for d in docs
                ],
            }


def _event(desc, seq, t, data):
    return {
        "uid": f"{desc}-{seq}",
        "descriptor": desc,
        "seq_num": seq,
        "time": t,
        "data": data,
        "timestamps": {k: t for k in data},
        "filled": {},
    }


def _data_key(dtype="number", **extra):
    return {"dtype": dtype, "shape": [], "source": "PV:x", **extra}


def _start(scan, t0):
    return {
        "uid": f"run{scan}",
        "time": t0,
        "scan_id": scan,
        "plan_name": "lup",
        "plan_args": {"num": 3},
        "motors": ["mx"],
        "detectors": ["lamb", "scaler1"],
        "num_points": 3,
        "hints": {
            "dimensions": [[["mx"], "primary"]],
            "detectors": ["det"],
            "monitor": "I0",
        },
        "experiment_name": "Test_26-3",
        "experiment_path": EXPERIMENT,
        "master_file_path": f"{EXPERIMENT}/scan_{scan:06d}_master.hdf",
        "detectors_file_relative_path": {"lamb": f"lamb/scan_{scan:06d}.h5"},
        "sample": "lineup",
    }


def _catalog():
    """Four runs of one experiment: an ended lup (scan 1), one that ended
    without a point (scan 2), one cut off without a stop document (scan 3)
    and the newest, still going (scan 4)."""
    starts = [_start(s, t) for s, t in ((1, 1000.0), (2, 2000.0), (3, 2500.0))]
    starts.append(_start(4, 3000.0))
    descs = [
        {
            "uid": "d1p",
            "run_start": "run1",
            "name": "primary",
            "time": 1000.1,
            "data_keys": {
                "mx": _data_key(object_name="mx"),
                "det": _data_key(object_name="det"),
                "I0": _data_key(object_name="I0"),
                "scaler1_time": _data_key(object_name="scaler1"),
                "lamb_image": _data_key(
                    "array", external="FILESTORE:", object_name="lamb"
                ),
            },
            "configuration": {},
            "object_keys": {},
        },
        {
            "uid": "d1b",
            "run_start": "run1",
            "name": "baseline",
            "time": 1000.05,
            "data_keys": {
                "temperature": _data_key(object_name="temperature"),
                "mode": _data_key("string", object_name="mode"),
            },
            "configuration": {},
            "object_keys": {},
        },
    ]
    events = [_event("d1b", 1, 1000.05, {"temperature": 10.0, "mode": "a"})]
    for i, x in enumerate((-1.0, 0.0, 1.0), start=1):
        events.append(
            _event(
                "d1p",
                i,
                1000.1 + i,
                {
                    "mx": x,
                    "det": 10.0 * i,
                    "I0": 5.0,
                    "scaler1_time": 1.0,
                    "lamb_image": "datum-uid",
                },
            )
        )
    events.append(_event("d1b", 2, 1010.0, {"temperature": 12.0, "mode": "b"}))
    stops = [
        {
            "uid": "stop1",
            "run_start": "run1",
            "time": 1010.0,
            "exit_status": "success",
            "num_events": {"primary": 3, "baseline": 2},
        },
        {
            "uid": "stop2",
            "run_start": "run2",
            "time": 2001.0,
            "exit_status": "abort",
            "num_events": {},
        },
    ]
    db = {
        "run_start": _Collection(starts),
        "run_stop": _Collection(stops),
        "event_descriptor": _Collection(descs),
        "event": _Collection(events),
    }
    return SimpleNamespace(
        _run_start_collection=db["run_start"],
        _metadatastore_db=db,
        _query={"experiment_path": EXPERIMENT},
    )


def _end_run4(cat):
    db = cat._metadatastore_db
    db["event_descriptor"].docs.append(
        {
            "uid": "d4p",
            "run_start": "run4",
            "name": "primary",
            "time": 3000.1,
            "data_keys": {"mx": _data_key(), "det": _data_key()},
            "configuration": {},
            "object_keys": {},
        }
    )
    db["event"].docs.append(_event("d4p", 1, 3001.0, {"mx": 0.5, "det": 7.0}))
    db["run_stop"].docs.append(
        {
            "uid": "stop4",
            "run_start": "run4",
            "time": 3002.0,
            "exit_status": "success",
            "num_events": {"primary": 1},
        }
    )


@pytest.fixture(autouse=True)
def _clean_registry():
    yield
    mf.forget_database_runs()
    mf.forget_live_runs()
    ds._IMAGES.clear()


@pytest.fixture
def experiment():
    exp = ds.DatabaseExperiment(_catalog(), EXPERIMENT)
    runs, running = exp.update()
    exp.register(runs)
    return exp, runs, running


def test_update_lists_the_ended_runs_with_points(experiment):
    exp, runs, running = experiment
    # scan 2 had no point, scan 3 was cut off, scan 4 is still going
    assert [r.uid for r in runs] == ["run1"]
    assert running
    master = runs[0].path
    assert str(master) == f"{EXPERIMENT}/scan_000001_master.hdf"
    assert mf.list_hdf_files(EXPERIMENT) == [master]
    assert mf.database_run(master) is runs[0]
    # the listing does not read plan_args (see LISTING_FIELDS)
    assert "plan_args" not in runs[0].start


def test_scan_info_from_the_documents(experiment):
    master = experiment[1][0].path
    info = mf.read_scan_info(master)
    assert info["is_scan"]
    assert info["plan"] == "lup"
    assert info["points"] == "3"
    assert info["recorded"] == 3
    assert info["motors"] == ["mx"]
    assert info["ranges"] == [("mx", -1.0, 1.0, 3)]
    assert info["count_time"] == 1.0
    assert info["hints"]["dimensions"] == ["mx"]
    assert info["hints"]["detectors"] == ["det"]
    assert info["uid"] == "run1"
    # local time, as the beamline's writer stamps it
    assert info["started"] == datetime.fromtimestamp(1001.1).isoformat()[:19]


def test_the_master_built_in_memory(experiment):
    master = experiment[1][0].path
    assert not ds._IMAGES  # listing builds nothing
    assert mf.scan_streams(master) == ["primary"]
    fields = mf.stream_fields(master, "primary")
    # the image is in the detector's file, not the master
    assert "lamb_image" not in fields
    assert {"mx", "det", "I0", "scaler1_time", "EPOCH"} <= set(fields)
    assert mf.scan_x_field(master, fields) == "mx"
    data = mf.read_stream(master, ["det", "EPOCH"])
    assert list(data["det"]) == [10.0, 20.0, 30.0]
    assert list(data["EPOCH"]) == [1001.1, 1002.1, 1003.1]
    assert mf.read_baseline(master)["temperature"] == (10.0, 12.0)
    meta = mf.read_metadata(master)
    assert meta["sample"] == "lineup"
    assert meta["plan_args"] == {"num": 3}
    assert meta["hints"]["monitor"] == "I0"
    assert meta["run_start_uid"] == "run1"
    assert list(ds._IMAGES) == ["run1"]  # built once, kept


def test_scan_info_matches_the_built_masters(experiment, tmp_path):
    """What the listing gives from the documents is what read_scan_info
    reads from the master built from them."""
    run = experiment[1][0]
    from_documents = mf.read_scan_info(run.path)
    copy = tmp_path / run.path.name
    run.open().close()  # builds it
    copy.write_bytes(ds._IMAGES[run.uid])
    from_file = mf.read_scan_info(copy)
    for key in (
        "is_scan",
        "plan",
        "points",
        "motors",
        "shape",
        "detectors",
        "hints",
        "ranges",
        "count_time",
        "uid",
        "recorded",
        "started",
    ):
        assert from_documents[key] == from_file[key], key


def test_detector_paths_without_building(experiment):
    master = experiment[1][0].path
    assert mf._recorded_image_paths(master) == ["lamb/scan_000001.h5"]
    assert not mf.is_image_file(master)
    # out of reach here: no detector file found, and nothing built
    assert mf.resolve_image_file(master) is None
    assert not ds._IMAGES


def test_the_running_run_is_read_once_ended(experiment):
    exp, runs, running = experiment
    assert running.uid == "run4" and running.running
    again, running = exp.update()
    assert again == [] and running.uid == "run4"
    _end_run4(_catalog_of(exp))
    runs, running = exp.update()
    assert [r.uid for r in runs] == ["run4"]
    assert running is None
    exp.register(runs)
    names = [p.name for p in mf.list_hdf_files(EXPERIMENT)]
    assert names == ["scan_000001_master.hdf", "scan_000004_master.hdf"]
    assert exp.update() == ([], None)


def _catalog_of(exp):
    return SimpleNamespace(_metadatastore_db=exp._db)


def test_forget(experiment):
    master = experiment[1][0].path
    mf.forget_database_runs(EXPERIMENT)
    assert mf.database_run(master) is None
    assert mf.database_files(EXPERIMENT) is None


def test_an_empty_registered_folder_lists_nothing(tmp_path):
    folder = tmp_path / "missing"
    mf.register_database_runs(folder, [])
    assert mf.list_hdf_files(folder) == []


def test_image_cache_is_bounded(experiment, monkeypatch):
    run = experiment[1][0]
    monkeypatch.setattr(ds, "IMAGE_CACHE_SIZE", 1)
    ds._IMAGES["older"] = b""
    run.open().close()
    assert list(ds._IMAGES) == ["run1"]


def test_needs_a_mongo_catalog():
    # A msgpack catalog (as the packed test data) has no collections to read.
    with pytest.raises(TypeError, match="MongoDB"):
        ds.DatabaseExperiment(SimpleNamespace(_query={}), EXPERIMENT)


def test_files_here(tmp_path):
    assert not ds.files_here(tmp_path / "missing")
    assert not ds.files_here(tmp_path)
    (tmp_path / "scan_000001.h5").write_bytes(b"")
    assert not ds.files_here(tmp_path)
    (tmp_path / "scan_000001_master.hdf").write_bytes(b"")
    assert ds.files_here(tmp_path)


def test_master_path():
    assert ds.master_path({"master_file_path": "/a/b/x_00012_master.hdf"}) == (
        ds.Path("/a/b/x_00012_master.hdf")
    )
    assert ds.master_path({"experiment_path": "/a", "scan_id": 42}) == (
        ds.Path("/a/scan_000042_master.hdf")
    )


def test_metadata_text():
    assert ds.metadata_text(None) == ""
    assert ds.metadata_text(3) == "3"
    assert ds.metadata_text(["a"]) == "- a\n"


def test_catalog_names_and_default(monkeypatch):
    class _Entry:
        def __init__(self, args):
            self.args = args

        def describe(self):
            return {"args": self.args}

    entries = {
        "4id_polar": _Entry({"metadatastore_db": "mongodb://x/a"}),
        "other": _Entry({"metadatastore_db": "mongodb://x/b"}),
        "packed": _Entry({"paths": ["/x/*.msgpack"]}),
    }

    class _Catalog(dict):
        _entries = entries

    import databroker

    monkeypatch.setattr(databroker, "catalog", _Catalog(entries))
    assert ds.mongo_catalog_names() == ["4id_polar", "other"]
    assert ds.default_catalog() == "4id_polar"
    assert ds.default_catalog("other") == "other"
    assert ds.default_catalog("gone", names=["b", "c"]) == "b"
    assert ds.default_catalog(names=[]) is None


# -- a run still going ---------------------------------------------------------


def _start_run4(cat):
    """Run 4 (the newest, no stop document) gets its primary stream."""
    cat._metadatastore_db["event_descriptor"].docs.append(
        {
            "uid": "d4p",
            "run_start": "run4",
            "name": "primary",
            "time": 3000.1,
            "data_keys": {
                "mx": _data_key(),
                "det": _data_key(),
                "scaler1_time": _data_key(),
            },
            "configuration": {},
            "object_keys": {},
        }
    )


def _point4(cat, seq):
    cat._metadatastore_db["event"].docs.append(
        _event(
            "d4p",
            seq,
            3000.5 + seq,
            {"mx": 0.1 * seq, "det": 2.0 * seq, "scaler1_time": 0.5},
        )
    )


def _stop4(cat, n):
    cat._metadatastore_db["run_stop"].docs.append(
        {
            "uid": "stop4",
            "run_start": "run4",
            "time": 3010.0,
            "exit_status": "success",
            "num_events": {"primary": n},
        }
    )


@pytest.fixture
def live(monkeypatch):
    # The documents are dated 1970: not stale for these tests.
    monkeypatch.setattr(ds, "LIVE_STALE_S", 1e12)
    cat = _catalog()
    _start_run4(cat)
    _point4(cat, 1)
    db = cat._metadatastore_db
    return cat, db


def test_find_running_run(live, tmp_path):
    cat, db = live
    coll = cat._run_start_collection
    run = ds.find_running_run(coll, db, EXPERIMENT)
    assert run.uid == "run4" and run.running
    assert str(run.path) == f"{EXPERIMENT}/scan_000004_master.hdf"
    # its master belongs elsewhere
    assert ds.find_running_run(coll, db, tmp_path) is None
    # the same folder reached by another path: listed under the one browsed
    folder = tmp_path / "data"
    folder.mkdir()
    link = tmp_path / "link"
    link.symlink_to(folder)
    for start in coll.docs:
        start["master_file_path"] = str(folder / "scan_000004_master.hdf")
    run = ds.find_running_run(coll, db, link)
    assert run.path == link / "scan_000004_master.hdf"
    # ended: nothing running
    _stop4(cat, 1)
    assert ds.find_running_run(coll, db, folder) is None


def test_a_cut_off_run_is_not_live(live, monkeypatch):
    cat, db = live
    monkeypatch.setattr(ds, "LIVE_STALE_S", 3600)
    assert (
        ds.find_running_run(cat._run_start_collection, db, EXPERIMENT) is None
    )


def test_a_running_run_grows_and_ends(live):
    cat, db = live
    run = ds.find_running_run(cat._run_start_collection, db, EXPERIMENT)
    assert run.refresh()
    mf.register_database_runs(EXPERIMENT, [])  # read from the database
    mf.register_live_run(run)
    path = run.path
    assert mf.list_hdf_files(EXPERIMENT) == [path]
    info = mf.read_scan_info(path)
    assert info["recorded"] == 1 and info["count_time"] == 0.5
    assert list(mf.read_stream(path, ["det"])["det"]) == [2.0]
    assert mf.read_metadata(path)["plan_name"] == "lup"

    assert not run.refresh()  # nothing new
    _point4(cat, 2)
    _point4(cat, 3)
    assert run.refresh()
    info = mf.read_scan_info(path)
    assert info["recorded"] == 3
    assert info["ranges"] == [("mx", 0.1, pytest.approx(0.3), 3)]
    assert list(mf.read_stream(path, ["det"])["det"]) == [2.0, 4.0, 6.0]
    assert run.last_activity() == 3003.5
    assert not ds._IMAGES  # a running run's master is its own

    # still running: it stays live
    assert mf.prune_live_runs() == []
    _stop4(cat, 3)
    assert run.refresh()
    assert not run.running
    # ended, but nothing else answers for it yet
    assert mf.prune_live_runs() == []
    assert mf.read_scan_info(path)["recorded"] == 3


def test_a_finished_run_from_the_database_takes_over(live):
    cat, db = live
    exp = ds.DatabaseExperiment(cat, EXPERIMENT)
    runs, running = exp.update()
    exp.register(runs)
    running.refresh()
    mf.register_live_run(running)
    names = [p.name for p in mf.list_hdf_files(EXPERIMENT)]
    assert names == ["scan_000001_master.hdf", "scan_000004_master.hdf"]
    assert mf.database_run(running.path) is running

    _stop4(cat, 1)
    running.refresh()
    runs, _ = exp.update()
    exp.register(runs)
    assert mf.database_run(running.path) is runs[0]
    assert mf.prune_live_runs() == [running.path]
    names = [p.name for p in mf.list_hdf_files(EXPERIMENT)]
    assert names == ["scan_000001_master.hdf", "scan_000004_master.hdf"]


def test_a_live_run_is_listed_with_the_files(live, tmp_path, make_master):
    cat, db = live
    folder = tmp_path / "data"
    folder.mkdir()
    master = folder / "scan_000003_master.hdf"
    master.write_bytes(make_master().read_bytes())
    for start in cat._run_start_collection.docs:
        start["master_file_path"] = str(
            folder / f"scan_{start['scan_id']:06d}_master.hdf"
        )
    run = ds.find_running_run(cat._run_start_collection, db, folder)
    run.refresh()
    mf.register_live_run(run)
    assert mf.list_hdf_files(folder) == [master, run.path]
    assert not run.path.exists()
    # the file, half written: the live run still answers
    _stop4(cat, 1)
    run.refresh()
    run.path.write_bytes(b"not yet")
    assert mf.prune_live_runs() == []
    # whole: the file takes over
    run.path.write_bytes(master.read_bytes())
    assert mf.prune_live_runs() == [run.path]
    assert mf.database_run(run.path) is None
    assert mf.list_hdf_files(folder) == [master, run.path]
