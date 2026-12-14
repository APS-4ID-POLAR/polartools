# Copyright (c) 2020-2021, UChicago Argonne, LLC.
# See LICENSE file for details.

import numpy as np
import pytest
from polartools import load_data
from os.path import join
from databroker import catalog
from polartools.manage_database import from_databroker_inplace
from spec2nexus.spec import SpecDataFile

CATALOG_NAME = "data_2"


@pytest.fixture
def db():
    if CATALOG_NAME not in list(catalog):
        path = join("polartools", "tests", "data_for_test", "databroker")
        from_databroker_inplace(path, CATALOG_NAME, catalog)
        catalog.force_reload()
    return catalog[CATALOG_NAME]


def test_load_csv():
    path = join("polartools", "tests", "data_for_test", "csv")
    table = load_data.load_table(1049, "csv", folder=path)
    assert table.shape == (4, 21)


def test_load_hdf5_data():
    path = join("polartools", "tests", "data_for_test")
    table = load_data.load_hdf5_data(25, path)
    assert table.shape == (2, 9)

    table2 = load_data.load_table(25, source="hdf", folder=path)
    assert table2.shape == (2, 9)


def test_load_table_used_kwargs_do_not_warn():
    import warnings

    path = join("polartools", "tests", "data_for_test")
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        load_data.load_table(
            1049,
            "csv",
            folder=join(path, "csv"),
            name_format="scan_{}_primary.csv",
        )
        load_data.load_table(
            25,
            "hdf",
            folder=path,
            fname_format=load_data.HDF_DEFAULT_FNAME_FORMAT,
            h5_location=load_data.BLUESKY_DEFAULT_LOCATION,
        )
    with pytest.warns(UserWarning, match="not used"):
        load_data.load_table(1049, "csv", folder=join(path, "csv"), bogus=1)


def test_load_databroker(db):
    table = load_data.load_table(1049, db, use_db_v1=False)
    assert table.shape == (4, 19)

    table = load_data.load_table(1049, db, use_db_v1=True)
    assert table.shape == (4, 20)


def test_spec():
    path = join("polartools", "tests", "data_for_test")
    table = load_data.load_table(1, "pressure_calibration.dat", folder=path)
    assert table.shape == (51, 16)


def test_is_Bluesky_specfile():
    folder = join("polartools", "tests", "data_for_test")

    # Tests with spec loading within polartools.
    result = load_data.is_Bluesky_specfile(
        "pressure_calibration.dat", folder=folder
    )
    assert result is False

    result = load_data.is_Bluesky_specfile("bluesky_spec.dat", folder=folder)
    assert result is True

    result = load_data.is_Bluesky_specfile("absorption.dat", folder=folder)
    assert result is False

    # Tests loading the spec file here.
    spec_file = SpecDataFile(join(folder, "pressure_calibration.dat"))
    result = load_data.is_Bluesky_specfile(spec_file)
    assert result is False

    spec_file = SpecDataFile(join(folder, "bluesky_spec.dat"))
    result = load_data.is_Bluesky_specfile(spec_file)
    assert result is True

    spec_file = SpecDataFile(join(folder, "absorption.dat"))
    result = load_data.is_Bluesky_specfile(spec_file)
    assert result is False


def test_db_query(db):
    query = dict(since="2020-12-18", until="2020-12-19")
    search = load_data.db_query(db, query)
    assert len(list(search)) == 0
    # The caller's dict is reused (e.g. inspect, then export) and must keep
    # its time range.
    assert query == dict(since="2020-12-18", until="2020-12-19")
    assert len(list(load_data.db_query(db, query))) == 0


def test_show_meta(capsys, db):
    load_data.show_meta(
        1, meta_keys=["motors", "plan_name", "plan_pattern_args"], db=db
    )
    captured = capsys.readouterr()
    expected = "Scan #  motors plan_name init. pos. final pos.\n"
    expected += "1049    KBIC_x rel_scan  -20        20        \n\n"
    expected = "List of the 1 most recent scans:\n"
    expected += "motors plan_name init. pos. final pos.\n"
    expected += "KBIC_x rel_scan  -20        20        \n\n"
    assert captured.out == expected


def test_collect_meta(db):
    meta = load_data.collect_meta([1049], ["scan_id", "uid", "time"], db=db)
    print(meta)
    assert meta[1049]["scan_id"] == [1049, None]
    assert meta[1049]["uid"] == [
        "befa48fc-3976-4812-8eee-688223770b46",
        "f155ab58-a681-4911-9e54-0bbcb7465b22",
    ]
    assert meta[1049]["time"] == [1608235923.9519994, 1608235933.5274835]


def test_load_spec():
    path = join("polartools", "tests", "data_for_test")
    table = load_data.load_spec(1, "pressure_calibration.dat", folder=path)
    assert table.shape == (51, 16)


def test_load_spec_with_specfile_object():
    path = join("polartools", "tests", "data_for_test")
    spec_file = SpecDataFile(join(path, "pressure_calibration.dat"))
    table = load_data.load_spec(1, spec_file)
    assert table.shape == (51, 16)


def test_load_hdf5_master():
    path = join("polartools", "tests", "data_for_test")
    f = load_data.load_hdf5_master(25, path)
    assert "entry" in f
    f.close()


def test_hdf5_to_dataframe():
    path = join("polartools", "tests", "data_for_test")
    f = load_data.load_hdf5_master(25, path)
    location = "entry/instrument/bluesky/streams/primary"
    df = load_data.hdf5_to_dataframe(f[location])
    assert df.shape == (2, 9)
    f.close()


def test_lookup_position(db, capsys):
    load_data.lookup_position(db, 1049, search_string="")
    captured = capsys.readouterr()
    # lookup_position always prints a "Positioner" header line
    assert "Positioner" in captured.out


def test__is_tiled(db):
    assert load_data._is_tiled(db) is False

    # _is_tiled checks "tiled" in type(obj).__module__
    class FakeTiledClient:
        pass

    FakeTiledClient.__module__ = "tiled.client"
    fake_tiled = FakeTiledClient()
    assert load_data._is_tiled(fake_tiled) is True


def test_db_query_tiled():
    pytest.importorskip("tiled")
    from unittest.mock import MagicMock, patch
    import tiled.queries as tiled_queries

    mock_db = MagicMock()
    mock_db.search.return_value = mock_db
    query = {"since": "2024-01-01", "scan_id": 1049}
    # TimeRange is not in tiled 0.2.x; patch it into tiled.queries for this test
    with (
        patch("polartools.load_data._is_tiled", return_value=True),
        patch.object(tiled_queries, "TimeRange", MagicMock(), create=True),
    ):
        load_data.db_query(mock_db, query)
    assert mock_db.search.call_count == 2


def test_load_catalog_tiled():
    pytest.importorskip("tiled")
    from unittest.mock import patch, MagicMock

    mock_cat = MagicMock()
    mock_root = MagicMock()
    mock_root.__getitem__ = MagicMock(return_value=mock_cat)
    with (
        patch(
            "polartools.load_data.getDatabase",
            side_effect=KeyError("not found"),
        ),
        patch(
            "polartools.load_data.from_profile", return_value=mock_root
        ) as mock_fp,
        patch("polartools.load_data._is_tiled", return_value=True),
    ):
        result = load_data.load_catalog(name="test_profile")
    mock_fp.assert_called_once_with("test_profile")
    assert result is mock_cat
    mock_cat.register_handler.assert_not_called()


def test_load_catalog_unknown_name():
    from unittest.mock import patch
    from tiled.profiles import ProfileNotFound

    with (
        patch(
            "polartools.load_data.getDatabase",
            side_effect=KeyError("not found"),
        ),
        patch(
            "polartools.load_data.from_profile",
            side_effect=ProfileNotFound("nope"),
        ),
        pytest.raises(ValueError, match="nope_db"),
    ):
        load_data.load_catalog(name="nope_db")


def test_load_databroker_tiled():
    pytest.importorskip("tiled")
    from unittest.mock import MagicMock, patch
    import pandas as pd

    expected_df = pd.DataFrame({"x": [1, 2, 3]})
    mock_stream = MagicMock()
    mock_stream.read.return_value = expected_df
    mock_run = MagicMock(spec=["__contains__", "__getitem__"])
    mock_run.__contains__ = MagicMock(return_value=True)
    mock_run.__getitem__ = MagicMock(return_value=mock_stream)
    mock_db = MagicMock(spec=["__getitem__"])
    mock_db.__getitem__ = MagicMock(return_value=mock_run)

    with patch("polartools.load_data._is_tiled", return_value=True):
        result = load_data.load_databroker(1049, db=mock_db)
    pd.testing.assert_frame_equal(result, expected_df)


@pytest.mark.parametrize(
    "text, expected",
    [
        ("1, 2, 3", [1, 2, 3]),
        ("4;5;6", [4, 5, 6]),
        ("10", [10]),
        (" 7 , 8 ", [7, 8]),
        ("12, 3f2a9c", [12, "3f2a9c"]),
    ],
)
def test_parse_scan_list(text, expected):
    assert load_data.parse_scan_list(text) == expected


@pytest.mark.parametrize("text", ["", "   ", " , ;"])
def test_parse_scan_list_empty_raises(text):
    with pytest.raises(ValueError):
        load_data.parse_scan_list(text)


def test_hdf5_table_cuts_ragged_columns_and_skips_frames(make_master):
    path = make_master(
        "scan_000007_master.hdf",
        primary={
            "a": [1, 2, 3],
            "b": [4.0, 5.0],  # a scan stopped part way
            "frame": np.zeros((3, 2, 2)),  # not a column
            "name": [b"x", b"y", b"z"],
        },
    )
    table = load_data.load_table(7, "hdf5", folder=str(path.parent))
    assert list(table["a"]) == [1, 2] and list(table["b"]) == [4.0, 5.0]
    assert "frame" not in table and list(table["name"]) == [b"x", b"y"]


def test_hdf5_table_leaves_out_a_broken_short_column(make_master):
    # One value in an otherwise complete scan: drop it, keep the scan.
    path = make_master(
        "scan_000008_master.hdf",
        primary={"a": [1, 2, 3, 4], "b": [5, 6, 7, 8], "broken": [9.0]},
    )
    with pytest.warns(UserWarning, match="broken"):
        table = load_data.load_table(8, "hdf5", folder=str(path.parent))
    assert len(table) == 4 and "broken" not in table


def test_load_table_hdf5_kwargs_raise_no_warning(make_master, recwarn):
    path = make_master("other_7.h5", primary={"a": [1, 2]})
    load_data.load_table(
        7, "hdf5", folder=str(path.parent), fname_format="other_{}.h5"
    )
    assert not [w for w in recwarn if "not used" in str(w.message)]


class _FakeRunStarts:
    def __init__(self, rows):
        self.rows = rows
        self.pipeline = None

    def aggregate(self, pipeline):
        self.pipeline = pipeline
        return iter(self.rows)


class _FakeMongoCatalog:
    def __init__(self, rows, query=None):
        self._run_start_collection = _FakeRunStarts(rows)
        self._query = query


_EXPERIMENT_ROWS = [
    {
        "_id": {"name": "old", "path": "/data/2025/old"},
        "runs": 3,
        "first": 1.7e9,
        "last": 1.7e9 + 100,
        "scan_lo": 1,
        "scan_hi": 3,
        "esaf": 11,
        "proposal": 22,
        "samples": ["b", None, "a", ""],
    },
    {
        "_id": {"name": "new", "path": "/data/2026/new"},
        "runs": 5,
        "first": 1.8e9,
        "last": 1.8e9 + 100,
        "scan_lo": 4,
        "scan_hi": 8,
        "esaf": 33,
        "proposal": 44,
        "samples": [],
    },
]


def test_list_experiments():
    from datetime import datetime

    cat = _FakeMongoCatalog(_EXPERIMENT_ROWS)
    table = load_data.list_experiments(cat)
    assert list(table.columns) == list(load_data.EXPERIMENT_COLUMNS)
    assert list(table["experiment_name"]) == ["new", "old"]
    assert table.loc[1, "samples"] == ["a", "b"]
    assert table.loc[0, "runs"] == 5
    assert table.loc[0, "first"] == datetime.fromtimestamp(1.8e9)
    match, group = cat._run_start_collection.pipeline
    assert "time" not in match["$match"]
    assert group["$group"]["_id"] == {
        "name": "$experiment_name",
        "path": "$experiment_path",
    }


def test_list_experiments_time_and_search():
    from datetime import datetime

    cat = _FakeMongoCatalog([], query={"sample": "x"})
    table = load_data.list_experiments(cat, since="2026-01-01", until=2e9)
    assert len(table) == 0
    match = cat._run_start_collection.pipeline[0]["$match"]
    assert match["$and"][0] == {"sample": "x"}
    assert match["$and"][1]["time"] == {
        "$gte": datetime(2026, 1, 1).timestamp(),
        "$lt": 2e9,
    }


def test_list_experiments_needs_mongo(db):
    with pytest.raises(TypeError, match="MongoDB"):
        load_data.list_experiments(CATALOG_NAME)


def test_load_experiment():
    from unittest.mock import patch

    table = load_data.list_experiments(
        _FakeMongoCatalog(
            _EXPERIMENT_ROWS
            + [
                {
                    "_id": {"name": "old", "path": "/data/2025/old2"},
                    "runs": 1,
                    "last": 1.0,
                }
            ]
        )
    )
    with (
        patch("polartools.load_data.list_experiments", return_value=table),
        patch("polartools.load_data.load_catalog") as lc,
    ):
        load_data.load_experiment(0, name="cat")
        lc.assert_called_with(
            "cat",
            query={
                "experiment_path": "/data/2026/new",
                "experiment_name": "new",
            },
            handlers=None,
        )
        load_data.load_experiment("new", query={"since": "2026-01-01"})
        assert lc.call_args.kwargs["query"]["since"] == "2026-01-01"
        assert lc.call_args.kwargs["query"]["experiment_path"] == (
            "/data/2026/new"
        )
        load_data.load_experiment("/any/path")
        assert lc.call_args.kwargs["query"] == {"experiment_path": "/any/path"}
        load_data.load_experiment(table.iloc[1])
        assert lc.call_args.kwargs["query"]["experiment_name"] == "old"
        with pytest.raises(ValueError, match="several"):
            load_data.load_experiment("old")
        with pytest.raises(ValueError, match="No experiment"):
            load_data.load_experiment("missing")
        with pytest.raises(ValueError, match="No experiment number"):
            load_data.load_experiment(7)


def test_load_experiment_sample():
    from unittest.mock import patch

    rows = [
        dict(r, samples=s)
        for r, s in zip(_EXPERIMENT_ROWS, (["Re", "Ir"], ["Re"]))
    ]
    rows.append(
        {
            "_id": {"name": "old", "path": "/data/old2"},
            "last": 1.0,
            "samples": ["Si"],
        }
    )
    table = load_data.list_experiments(_FakeMongoCatalog(rows))
    with (
        patch("polartools.load_data.list_experiments", return_value=table),
        patch("polartools.load_data.load_catalog") as lc,
    ):
        load_data.load_experiment("new", sample="Re")
        assert lc.call_args.kwargs["query"] == {
            "experiment_path": "/data/2026/new",
            "experiment_name": "new",
            "sample": "Re",
        }
        # the sample picks the folder of an experiment name with several
        load_data.load_experiment("old", sample="Si")
        assert lc.call_args.kwargs["query"]["experiment_path"] == "/data/old2"
        with pytest.raises(ValueError, match="several"):
            load_data.load_experiment("old")
        with pytest.raises(ValueError, match="its samples are: Re"):
            load_data.load_experiment("new", sample="Ir")
        # a path is used as given, without listing
        load_data.load_experiment("/any/path", sample="Re")
        assert lc.call_args.kwargs["query"] == {
            "experiment_path": "/any/path",
            "sample": "Re",
        }


def test_db_none_reads_last_loaded_catalog(monkeypatch):
    from unittest.mock import MagicMock

    loaded = MagicMock()
    monkeypatch.setattr(load_data, "_current_catalog", None)
    monkeypatch.setattr(
        load_data,
        "getDatabase",
        lambda catalog_name=None, db=None: db or loaded,
    )
    monkeypatch.setattr(load_data, "_is_tiled", lambda obj: False)
    # nothing loaded yet: "4id_polar" is opened and remembered
    assert load_data._resolve_db(None) is loaded
    assert load_data._current_catalog is loaded

    other = MagicMock()
    monkeypatch.setattr(load_data, "_current_catalog", other)
    assert load_data._resolve_db(None) is other
    given = MagicMock()
    assert load_data._resolve_db(given) is given
