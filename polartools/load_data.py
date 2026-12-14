"""
Base functions to load data from various sources.

.. autosummary::
    ~load_spec
    ~load_csv
    ~load_hdf5_data
    ~hdf5_to_dataframe
    ~load_hdf5_master
    ~load_databroker
    ~load_table
    ~is_Bluesky_specfile
    ~db_query
    ~show_meta
    ~collect_meta
    ~lookup_position
    ~list_experiments
    ~load_experiment
"""

# Copyright (c) 2020-2021, UChicago Argonne, LLC.
# See LICENSE file for details.

import numpy as np
from pandas import read_csv, DataFrame
from os.path import join
from spec2nexus.spec import SpecDataFile
from warnings import warn
from datetime import datetime
from collections import OrderedDict
from pyRestTable import Table
from h5py import File
from apstools.utils import getDatabase
from tiled.client import from_profile
from tiled.profiles import ProfileNotFound
from .area_detector_handlers import (
    EigerHandler,
    LambdaHDF5Handler,
    SPEHandler,
)

# TODO: This should be just temp fix
LambdaHDF5Handler.specs = {"AD_HDF5_lambda"} | LambdaHDF5Handler.specs
DEFAULT_CATALOG = "4id_polar"
HDF_DEFAULT_FNAME_FORMAT = "scan_{:06d}_master.hdf"
BLUESKY_DEFAULT_LOCATION = "entry/instrument/bluesky/streams/primary"


def _is_tiled(obj):
    """Return True if obj is a tiled catalog client, False if databroker."""
    return "tiled" in type(obj).__module__


# The catalog the last load_catalog / load_experiment returned: what the
# functions taking ``db=None`` read.
_current_catalog = None


def _resolve_db(db):
    """The catalog to read: ``db`` if given, else the last one loaded with
    :func:`load_catalog` or :func:`load_experiment`, else "4id_polar"."""
    if db is not None:
        return db if _is_tiled(db) else getDatabase(db=db)
    if _current_catalog is None:
        load_catalog()
    return _current_catalog


def load_catalog(
    name=DEFAULT_CATALOG, query=None, handlers=None, tiled_path="/raw"
):
    """
    Loads a databroker catalog and register data handlers.

    Parameters
    ----------
    name : str, optional
        Name of the databroker catalog or tiled profile. Defaults to
        "4id_polar".
    query : dict, optional
        Dictionary with search parameters for the database.
    handlers : dict, optional
        Dictionary organized as {handler_name: handler_class}. If None,
        defaults to handlers used at 4-ID-D.

    Returns
    -------
    cat : databroker catalog
        Catalog after running the query, and registering the handler. It
        becomes the catalog that functions given no ``db`` read (e.g.
        :func:`show_meta`, :func:`load_databroker`).
    """
    try:
        cat = getDatabase(catalog_name=name)
    except KeyError:
        try:
            cat = from_profile(name)[tiled_path]
        except ProfileNotFound:
            raise ValueError(
                f"No databroker catalog or tiled profile named {name!r}."
            ) from None

    if query is not None:
        cat = db_query(cat, query)

    if not _is_tiled(cat):
        if handlers is None:
            handlers = dict(
                AD_HDF5_Lambda250k_APSPolar=LambdaHDF5Handler,
                AD_HDF5_lambda=LambdaHDF5Handler,  # Temporary fix
                AD_EIGER_APSPolar=EigerHandler,
                AD_SPE_APSPolar=SPEHandler,
            )
        for hname, handler in handlers.items():
            cat.register_handler(hname, handler, overwrite=True)
    # For tiled: handler registration is server-side.
    global _current_catalog
    _current_catalog = cat
    return cat


def _run_start_collection(cat):
    """The MongoDB run-start collection behind a databroker catalog."""
    coll = (
        None if _is_tiled(cat) else getattr(cat, "_run_start_collection", None)
    )
    if coll is None:
        raise TypeError(
            "Listing experiments needs a MongoDB databroker catalog, not "
            f"{type(cat).__name__}."
        )
    return coll


def _epoch(t):
    """Epoch seconds of ``t``: a number, a datetime, or an ISO date string
    (local time, as databroker's TimeRange reads it); None stays None."""
    if t is None:
        return None
    if isinstance(t, (int, float)):
        return float(t)
    if isinstance(t, str):
        t = datetime.fromisoformat(t)
    return t.timestamp()


EXPERIMENT_COLUMNS = (
    "experiment_name",
    "experiment_path",
    "runs",
    "first",
    "last",
    "scan_lo",
    "scan_hi",
    "esaf",
    "proposal",
    "samples",
)


def list_experiments(name=DEFAULT_CATALOG, since=None, until=None):
    """
    Lists the experiments recorded in a MongoDB databroker catalog.

    Every run at 4-ID records the experiment it belongs to in its start
    document (``experiment_name``, ``experiment_path``). The runs are grouped
    by experiment on the database server, in a single aggregation; runs that
    record no experiment are left out.

    Parameters
    ----------
    name : str or databroker catalog, optional
        Name of the databroker catalog (as in :func:`load_catalog`), or a
        catalog already loaded. Defaults to "4id_polar".
    since, until : str, datetime or float, optional
        Only count runs started in [since, until): ISO dates such as
        "2026-01-01" (local time), datetimes or epoch seconds.

    Returns
    -------
    experiments : pandas.DataFrame
        One row per experiment, most recent first (row 0), with columns
        experiment_name, experiment_path, runs, first and last (start times
        of the first and last run), scan_lo, scan_hi, esaf, proposal and
        samples.

    Notes
    -----
    Only MongoDB-backed databroker catalogs are supported, not tiled.
    The beamline's MongoDB (4.2) needs pymongo < 4.17.

    See also
    --------
    :func:`load_experiment`
    """
    cat = getDatabase(catalog_name=name) if isinstance(name, str) else name
    coll = _run_start_collection(cat)

    match = {
        "experiment_name": {"$exists": True, "$nin": [None, ""]},
        "experiment_path": {"$exists": True, "$nin": [None, ""]},
    }
    since, until = _epoch(since), _epoch(until)
    if since is not None or until is not None:
        match["time"] = {}
        if since is not None:
            match["time"]["$gte"] = since
        if until is not None:
            match["time"]["$lt"] = until
    if getattr(cat, "_query", None):  # a catalog that is already a search
        match = {"$and": [cat._query, match]}

    group = {
        "_id": {"name": "$experiment_name", "path": "$experiment_path"},
        "runs": {"$sum": 1},
        "first": {"$min": "$time"},
        "last": {"$max": "$time"},
        "scan_lo": {"$min": "$scan_id"},
        "scan_hi": {"$max": "$scan_id"},
        "esaf": {"$last": "$esaf_id"},
        "proposal": {"$last": "$proposal_id"},
        "samples": {"$addToSet": "$sample"},
    }
    rows = []
    for r in coll.aggregate([{"$match": match}, {"$group": group}]):
        samples = r.get("samples") or []
        rows.append(
            {
                "experiment_name": r["_id"].get("name"),
                "experiment_path": r["_id"].get("path"),
                "runs": int(r.get("runs") or 0),
                "first": r.get("first"),
                "last": r.get("last"),
                "scan_lo": r.get("scan_lo"),
                "scan_hi": r.get("scan_hi"),
                "esaf": r.get("esaf"),
                "proposal": r.get("proposal"),
                "samples": sorted(
                    {str(s) for s in samples if s not in (None, "")}
                ),
            }
        )
    rows.sort(key=lambda r: r["last"] or 0, reverse=True)
    for r in rows:
        for key in ("first", "last"):
            if r[key] is not None:
                r[key] = datetime.fromtimestamp(r[key])
    return DataFrame(rows, columns=list(EXPERIMENT_COLUMNS))


def load_experiment(
    experiment, name=DEFAULT_CATALOG, handlers=None, query=None, sample=None
):
    """
    Loads the catalog of the runs of one experiment.

    Parameters
    ----------
    experiment : int, str or row of :func:`list_experiments`
        The experiment: its row number in ``list_experiments(name)`` (0 is
        the most recent), its experiment_path, its experiment_name, or a row
        of that table.
    name : str, optional
        Name of the databroker catalog. Defaults to "4id_polar".
    handlers : dict, optional
        Passed to :func:`load_catalog`.
    query : dict, optional
        Further search parameters (e.g. since/until), as in :func:`db_query`.
    sample : str, optional
        Only the runs of this sample (the start document's ``sample``), for
        experiments that measured several. It also picks the folder when an
        experiment_name has several and only one of them has this sample.

    Returns
    -------
    cat : databroker catalog
        The runs whose start documents record this experiment (and sample).

    See also
    --------
    :func:`list_experiments`
    """
    exp_query = {}
    row = None
    if isinstance(experiment, str) and "/" in experiment:
        exp_query["experiment_path"] = experiment
    elif isinstance(experiment, str) or isinstance(
        experiment, (int, np.integer)
    ):
        table = list_experiments(name)
        if isinstance(experiment, str):
            found = table[table["experiment_path"] == experiment]
            if len(found) == 0:
                found = table[table["experiment_name"] == experiment]
            if len(found) == 0:
                raise ValueError(
                    f"No experiment {experiment!r} in the catalog."
                )
            if len(found) > 1 and sample is not None:
                with_sample = found[
                    found["samples"].apply(lambda s: str(sample) in s)
                ]
                if len(with_sample) > 0:
                    found = with_sample
            if len(found) > 1:
                folders = "; ".join(
                    f"{p} (sample {', '.join(smp) or 'none'})"
                    for p, smp in zip(
                        found["experiment_path"], found["samples"]
                    )
                )
                raise ValueError(
                    f"Experiment name {experiment!r} has several folders: "
                    f"{folders}. Give the experiment_path or a sample."
                )
            row = found.iloc[0]
        else:
            if not 0 <= experiment < len(table):
                raise ValueError(
                    f"No experiment number {experiment}: the catalog lists "
                    f"{len(table)}."
                )
            row = table.iloc[int(experiment)]
        exp_query["experiment_path"] = row["experiment_path"]
        exp_query["experiment_name"] = row["experiment_name"]
    else:  # a row of list_experiments
        row = experiment
        exp_query["experiment_path"] = experiment["experiment_path"]
        if experiment.get("experiment_name"):
            exp_query["experiment_name"] = experiment["experiment_name"]

    if sample is not None:
        samples = None if row is None else row.get("samples")
        if samples is not None and str(sample) not in samples:
            raise ValueError(
                f"No sample {sample!r} in {exp_query['experiment_path']}; "
                f"its samples are: {', '.join(samples) or 'none recorded'}."
            )
        exp_query["sample"] = sample

    return load_catalog(
        name, query={**exp_query, **(query or {})}, handlers=handlers
    )


def load_spec(scan_id, spec_file, folder=""):
    """
    Load data from spec file.

    If `spec_file` is the file name, it will load the spec file internally
    which is time consuming.

    Parameters
    ----------
    scan_id : int
        Scan_id of the scan to be retrieved.
    spec_file : string or spec2nexus.spec.SpecDataFile
        Either the spec file name or a SpecDataFile instance.
    folder : string, optional
        Folder where spec file is located.

    Returns
    -------
    data : pandas.DataFrame
        Table with the data from scan.

    See also
    --------
    :func:`spec2nexus.spec.SpecDataFile`
    """

    if isinstance(spec_file, str):
        path = join(folder, spec_file)
        spec_file = SpecDataFile(path)

    return DataFrame(spec_file.getScan(scan_id).data)


def load_csv(scan_id, folder="", name_format="scan_{}_primary.csv"):
    """
    Load data from the 'primary' stream from exported csv files.

    Parameters
    ----------
    scan_id : int
        Scan_id of the scan to be retrieved.
    folder : string, optional
        Folder where csv files are located.
    name_format : string, optional
        General format of file name. The correct name must be
        retrievable through: `file_name_format.format(scan_id)`

    Returns
    -------
    data : pandas.DataFrame
        Table with the data from the primary stream.

    See also
    --------
    :func:`pandas.read_csv`
    """

    return read_csv(join(folder, name_format.format(scan_id)))


def load_databroker(
    scan_id, db=None, stream="primary", query=None, use_db_v1=True
):
    """
    Load data of the first scan with the provided scan_id.

    Currently defaults to databroker.v1 because it is faster. See issue #28.

    For further details, refer to the `databroker` `documentation`_.

    .. _documentation: https://blueskyproject.io/databroker/

    Parameters
    ----------
    scan_id : int
        Scan_id of the scan to be retrieved
    db : databroker or tiled catalog, optional
        Defaults to the catalog last returned by :func:`load_catalog` or
        :func:`load_experiment`, else "4id_polar".
    stream : string, optional
        Selects the stream from which data will be loaded.
    query : dict, optional
        Dictionary with search parameters for the database.
    use_db_v1 : bool, optional
        Chooses databroker API version between 'v1' or 'v2', defaults to 'v1'.

    Returns
    -------
    data : pandas.DataFrame
        Table with the data from the primary stream.
    """
    db = _resolve_db(db)
    if not _is_tiled(db):
        _db = db_query(db, query) if query else db
        if use_db_v1:
            if stream in _db.v1[scan_id].stream_names:
                return _db.v1[scan_id].table(stream_name=stream)
            else:
                raise ValueError(
                    f"The stream {stream} does not exist in scan {scan_id}."
                )
        else:
            try:
                return getattr(_db.v2[scan_id], stream).read().to_dataframe()
            except AttributeError:
                raise ValueError(
                    f"The stream {stream} does not exist in scan {scan_id}."
                )
    else:
        _db = db_query(db, query) if query else db
        run = _db[scan_id]
        if stream not in run:
            raise ValueError(
                f"The stream {stream} does not exist in scan {scan_id}."
            )
        return run[stream].read()


def hdf5_to_dataframe(data):
    """
    Convert an h5py object into a DataFrame.

    .. warning::
       Assumes a specific layout: for each top-level key, the data is read
       from the ``"value"`` sub-key (i.e. ``data[key]["value"][()]``).

    Parameters
    ----------
    data : h5py.File or h5py.Group
        Object with the data. Each key needs to have a ``"value"`` sub-key.

    Returns
    -------
    pandas.DataFrame
        Table with one column per top-level key holding 1-D data, cut to
        the shortest column so a partly written scan still loads. A column
        more than one row short of the typical (median) length is not a
        stopped scan but a broken field: it is left out, with a warning,
        rather than cutting every other column down to it.

    See also
    --------
    :func:`polartools.load_data.load_hdf5_master`
    :func:`h5py.File`
    """
    output = {}
    for key in data.keys():
        value = data[key].get("value", None)
        # Only 1-D columns fit a table; area-detector frames and the like
        # stay in the file.
        if value is not None and value.ndim == 1:
            output[key] = value[()]
    # A scan stopped part way can leave its columns one row apart: the
    # shortest wins, as in the scan viewer. Further apart than that, the
    # short column is the odd one out and goes, not the rest of the table.
    if output:
        typical = np.median([column.size for column in output.values()])
        short = sorted(k for k, c in output.items() if c.size < typical - 1)
        if short:
            warn(
                f"Left out column(s) {short}: more than one row shorter than "
                f"the rest of the scan ({int(typical)} rows)."
            )
            for key in short:
                del output[key]
    size = min((column.size for column in output.values()), default=0)
    return DataFrame({key: column[:size] for key, column in output.items()})


def load_hdf5_master(scan, folder, fname_format=HDF_DEFAULT_FNAME_FORMAT):
    """
    Wrapper that loads HDF files using `h5py`.

    Parameters
    ----------
    scan_id : int
        Scan_id of the scan to be retrieved.
    folder : string, optional
        Folder where the master files are located.
    fname_format : string, optional
        General format of file name. The correct name must be retrievable
        through: `file_name_format.format(scan_id)`

    Returns
    -------
    data : h5py.File
        Loaded HDF file.

    See also
    --------
    :func:`h5py.File`
    """
    return File(join(folder, fname_format.format(scan)))


def load_hdf5_data(
    scan,
    folder,
    fname_format=HDF_DEFAULT_FNAME_FORMAT,
    h5_location=BLUESKY_DEFAULT_LOCATION,
):
    """
    Wrapper that loads HDF files using `h5py`.

    Parameters
    ----------
    scan_id : int
        Scan_id of the scan to be retrieved.
    folder : string, optional
        Folder where the master files are located.
    fname_format : string, optional
        General format of file name. The correct name must be retrievable
        through: `file_name_format.format(scan_id)`
    h5_location : string, optional
        Location of the Bluesky data stream.

    Returns
    -------
    data : pandas.DataFrame
        Table with the data from the primary stream.

    See also
    --------
    :func:`polartools.load_data.load_hdf5_master`
    :func:`polartools.load_data.hdf5_to_dataframe`
    :func:`h5py.File`
    """
    with load_hdf5_master(scan, folder, fname_format=fname_format) as f:
        return hdf5_to_dataframe(f[h5_location])


def load_table(scan, source=None, **kwargs):
    """
    Automated scan table loader.

    The automation is based on the source argument.

    - if source == 'csv' -> uses `load_csv`.
    - else if source is a string or nexus2spec.spec.SpecDataFile -> uses\
    `load_spec`.
    - else -> uses `load_databroker`.

    Parameters
    ----------
    scan : int
        Scan_id our uid. If scan_id is passed, it will load the last scan with
        that scan_id. See kwargs for search options.
    source : databroker database, name of the spec file, or 'csv'
        Note that applicable kwargs depend on this selection.
    kwargs :
        The necessary kwargs are passed to the loading functions defined by the
        `source` argument:

        - csv -> possible kwargs: folder, name_format.
        - spec -> possible kwargs: folder.
        - databroker -> possible kwargs: stream, query, use_db_v1.

        Note that a warning will be printed if the an unnecessary kwarg is
        passed.

    Returns
    -------
    table : pandas.DataFrame
        Table with the scan data.

    See also
    --------
    :func:`polartools.load_data.load_databroker`
    :func:`polartools.load_data.load_csv`
    :func:`polartools.load_data.load_spec`
    """

    _kwargs = dict(kwargs)
    folder = _kwargs.pop("folder", "")
    if source == "csv":
        name_format = _kwargs.pop("name_format", "scan_{}_primary.csv")
        table = load_csv(scan, folder=folder, name_format=name_format)
    elif source in ("hdf5", "h5", "hdf"):
        fname_format = _kwargs.pop("fname_format", HDF_DEFAULT_FNAME_FORMAT)
        h5_location = _kwargs.pop("h5_location", BLUESKY_DEFAULT_LOCATION)
        table = load_hdf5_data(
            scan, folder, fname_format=fname_format, h5_location=h5_location
        )
    elif isinstance(source, str) or isinstance(source, SpecDataFile):
        table = load_spec(scan, source, folder=folder)
    else:
        stream = _kwargs.pop("stream", "primary")
        query = _kwargs.pop("query", None)
        use_db_v1 = _kwargs.pop("use_db_v1", True)
        table = load_databroker(
            scan, db=source, stream=stream, query=query, use_db_v1=use_db_v1
        )

    if len(_kwargs) != 0:
        warn(f"The following kwargs were not used! {list(_kwargs.keys())}")

    return table


def is_Bluesky_specfile(source, folder=""):
    """
    Check if the specfile was created by Bluesky.

    It looks for a "Bluesky" comment in the file header.

    Parameters
    ----------
    source : string or spec2nexus.spec.SpecDataFile
        Either the spec file name or a SpecDataFile instance.
    folder : string, optional
        Folder where spec file is located.

    Returns
    -------
    y : bool
        True if spec_file was generated by Bluesky, False otherwise.

    See also
    --------
    :func:`spec2nexus.spec.SpecDataFile`
    """
    if isinstance(source, str):
        path = join(folder, source)
        source = SpecDataFile(path)

    if len(source.headers[0].comments):
        return source.headers[0].comments[0].startswith("Bluesky")
    else:
        return False


def db_query(db, query):
    """
    Searches the databroker v2 database.

    Parameters
    ----------
    db :
        `databroker` database.
    query: dict
        Search parameters.

    Returns
    -------
    _db :
        Subset of db that satisfy the search parameters. Note that it has the
        same format as db.

    See also
    --------
    :func:`databroker.catalog.search`
    """

    query = dict(query)  # callers reuse their dict; don't strip since/until
    since = query.pop("since", None)
    until = query.pop("until", None)

    if _is_tiled(db):
        from tiled.queries import Key, TimeRange

        if since or until:
            if not since:
                since = "2010"
            if not until:
                until = "2050"
            _db = db.search(TimeRange(since=since, until=until))
        else:
            _db = db
        for key, value in query.items():
            _db = _db.search(Key(key) == value)
    else:
        from databroker.queries import TimeRange

        if since or until:
            if not since:
                since = "2010"
            if not until:
                until = "2050"
            _db = db.v2.search(TimeRange(since=since, until=until))
        else:
            _db = db
        if len(query) != 0:
            _db = _db.v2.search(query)

    return _db


def show_meta(
    last=None,
    scans=None,
    scans_to=None,
    db=None,
    query=None,
    meta_keys="short",
    table_fmt="plain",
):
    """
    Print metadata of scans.

    Parameters
    ----------
    last : int
        last number of scans to be displayed
    scans : int, list
        List of scan numbers to process.
    scans_to : int, list
        Final scan number to process. Note that this is only meaningful if
        an integer is passed to `scans`.
    db : databroker or tiled catalog, optional
        Defaults to the catalog last returned by :func:`load_catalog` or
        :func:`load_experiment`, else "4id_polar".
    query : dictionary, optional
        Search parameters.
    meta_keys : string or iterable, optional
        List with metadata keys to read. There are two preset metadata lists
        that can be used with `meta_keys="short"` or `meta_keys="long"`.
    """

    if isinstance(scans, int):
        if scans_to is None:
            scans_to = scans
        if scans_to < scans:
            raise ValueError(
                "scans must be larger than scan_to, but you "
                f"entered: scans = {scans} and scan_to = "
                f"{scans_to}."
            )
        scans = range(scans, scans_to + 1)
    elif scans is None:
        scans = range(-1 * last, 0) if last else range(-10, 0)
        print("List of the {} most recent scans:".format(last if last else 10))
    elif isinstance(scans, list):
        pass
    else:
        raise ValueError("Scans must be int or list or None.")

    if meta_keys == "short":
        meta_keys = [
            "scan_id",
            "plan_name",
            "motors",
            "plan_pattern_args",
            "num_points",
            "exit_status",
        ]
    elif meta_keys == "long":
        meta_keys = [
            "scan_id",
            "scan_type",
            "plan_name",
            "motors",
            "plan_pattern_args",
            "num_points",
            "exit_status",
            "time",
            "hints",
        ]

    meta = collect_meta(scans, meta_keys, db=db, query=query)
    table = Table()

    if "plan_pattern_args" in meta_keys:
        index = meta_keys.index("plan_pattern_args")
        meta_keys.remove("plan_pattern_args")
        meta_keys.insert(index, "final pos.")
        meta_keys.insert(index, "init. pos.")

    table.labels = list(meta_keys)
    for _, values in meta.items():
        row = []
        for key, item in values.items():
            # TODO: I don't like this. We need better metadata.
            if key == "plan_pattern_args":
                if item[0] is None:
                    row.append("")
                    row.append("")
                elif isinstance(item[0]["args"][1], list):
                    row.append("{:0.4f}".format(item[0]["args"][1][0]))
                    row.append("{:0.4f}".format(item[0]["args"][1][-1]))
                else:
                    row.append(item[0]["args"][-2])
                    row.append(item[0]["args"][-1])

            elif key == "time":
                time = []
                for t in item:
                    time.append(
                        datetime.fromtimestamp(t).strftime("%m/%d/%Y %H:%M:%S")
                    )
                row.append(time)

            else:
                if None in item:
                    item.remove(None)
                    if item[0] is None:
                        item[0] = ""
                if len(item) == 1:
                    item = item[0]
                row.append(item)
        table.rows.append(row)

    print(table.reST(fmt=table_fmt))


def collect_meta(scan_numbers, meta_keys, db=None, query=None):
    """
    Extracts metadata of a list of scans.

    Parameters
    ----------
    scan_numbers : list
        List of scan number range to be displayed
    db : databroker or tiled catalog, optional
        Defaults to the catalog last returned by :func:`load_catalog` or
        :func:`load_experiment`, else "4id_polar".
    meta_keys : iterable
        List with metadata keys to read.
    query : dictionary, optional
        Search parameters.

    Returns
    -------
    meta : dictionary
        Metadata organized by scan number or uid (whatever is given in
        `scans`).
    """
    db = _resolve_db(db)
    # print(f"db = {db}")
    # print(f"scan_numbers = {scan_numbers}")
    db_range = db_query(db, query=query) if query else db
    output = OrderedDict()
    for scan in scan_numbers:
        try:
            start = db_range[scan].metadata["start"]
            stop = db_range[scan].metadata.get("stop", None)

            output[scan] = OrderedDict()
            for key in meta_keys:
                output[scan][key] = [start.get(key, None)]
                if stop is None:
                    output[scan][key] += [None]
                else:
                    output[scan][key] += [stop.get(key, None)]
                output[scan][key] = _flatten_list(output[scan][key])

        except KeyError:
            warn(f"The scan number {scan} was not found.")

    return output


def _flatten_list(inp):
    """Only handles lists to second level"""
    output = []
    for item in inp:
        if isinstance(item, list):
            output += [i for i in item]
        else:
            output.append(item)
    return output


def lookup_position(db, scan, search_string="", query=None):
    """
    Lookup positioner values in past scans.


    Parameters
    ----------

    db : databroker database
        Searcheable database
    scan : integer
        Scan numbers or uids.
    search_string : string
        Full or part of positioner name.
    query: dict
        Search parameters.


    Returns
    -------
    output: list
    """

    db_range = db_query(db, query=query) if query else db

    baseline = load_databroker(scan, db_range, "baseline", use_db_v1=True)
    if len(baseline["time"]) == 2:
        date1 = baseline["time"][1].strftime("%m/%d/%y %H:%M:%S")
        date2 = baseline["time"][2].strftime("%m/%d/%y %H:%M:%S")
        print("=".center(100, "="))
        print(f"{'Positioner':>50}{date1:>25}{date2:>25}")
        print("-".center(100, "-"))
        for key in baseline.keys():
            if search_string in key:
                if isinstance(baseline[key][1], list):
                    print(f"{key:>50}{baseline[key][1]}{baseline[key][2]}")
                else:
                    print(
                        f"{key:>50}{baseline[key][1]:>25}{baseline[key][2]:>25}"
                    )

    else:
        date1 = baseline["time"][1].strftime("%m/%d/%y %H:%M:%S")
        print("=".center(100, "="))
        print(f"{'Positioner':>50}{date1:>25}")
        print("-".center(100, "-"))
        for key in baseline.keys():
            if search_string in key:
                if isinstance(baseline[key][1], list):
                    print(f"{key:>50}{baseline[key][1]}")
                else:
                    print(f"{key:>50}{baseline[key][1]:>25}")

    print("-".center(100, "-"))


def parse_scan_list(text):
    """
    Parse a comma- or semicolon-separated list of scans.

    Each entry becomes an ``int`` (a scan number) when it is one, and stays a
    string otherwise (e.g. a run uid), as :func:`load_table` accepts both.

    Parameters
    ----------
    text : str
        For example ``"10, 11; 12"`` or ``"10, 3f2a9c"``.

    Returns
    -------
    scans : list
        The scans, in the order given.

    Raises
    ------
    ValueError
        If *text* holds no entries.
    """
    parts = [p.strip() for p in text.replace(";", ",").split(",") if p.strip()]
    if not parts:
        raise ValueError("No scan numbers provided.")
    result = []
    for p in parts:
        try:
            result.append(int(p))
        except ValueError:
            result.append(p)
    return result
