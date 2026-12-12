"""
Functions to load and process x-ray diffraction data.

.. autosummary::
    ~fit_peak
    ~load_info
    ~fit_series
    ~load_series
    ~load_dichro_series
    ~get_type
    ~load_mesh
    ~plot_2d
    ~plot_fit
    ~load_axes
    ~plot_data
    ~dbplot
"""

import numpy as np
from pandas import DataFrame
import copy
from os.path import join
from spec2nexus.spec import SpecDataFile
from xarray import DataArray
from .load_data import (
    load_table,
    load_csv,
    is_Bluesky_specfile,
    collect_meta,
    load_databroker,
    HDF_DEFAULT_FNAME_FORMAT,
)
from .master_file import _grid_axis_candidates, read_scan_info
from .scan_analysis import PR_ATOL, collect_uniques
from .absorption import load_dichro

# Defined in peak_models, which the scan viewer imports without pyplot, and
# re-exported here where they have always been.
from .peak_models import Model, fit_peak


rng = np.random.default_rng(seed=42)

_spec_default_cols = dict(
    positioner="4C Theta",
    detector="APD",
    monitor="IC3",
)

_bluesky_default_cols = dict(
    positioner="fourc_theta",
    detector="APDSector4",
    monitor="Ion Ch 3",
)


def load_info(scan_id, info, source=None, **kwargs):
    """
    Load metadata variable value.

    Parameters
    ----------
    scan : int
        Scan_id our uid. If scan_id is passed, it will load the last scan with
        that scan_id.
    info : list
        If SPEC, information on metadata to be read: List starting with #P, #U,
        #Q for motor positions, user values or Q-position or general #xx:

        - #P: ['#P', row, element_number], e.g. ['#P', 2, 0]
        - #U: ['#U', Variable, element_number], e.g. ['#U', 'KepkoI', 1]
        - #Q: ['#Q', None, element_number], e.g. ['#Q', None, 0]
        - #xx like #UA etc.: ['#UA', row, element_number],

        If CSV, #metadata_name
        If db, #baseline_information (e.g. #lakeshore340_sample)
    source: databroker database, name of the spec file, or 'csv'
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
    value : number
        Variable value.

    """
    folder = kwargs.pop("folder", "")
    if source == "csv":
        value = load_csv(
            scan_id, folder=folder, name_format="scan_{}_baseline.csv"
        )[info[1:]].mean()
        # to be implemented for csv
    elif isinstance(source, str) or isinstance(source, SpecDataFile):
        if isinstance(source, str):
            path = join(folder, source)
            source = SpecDataFile(path)
        specscan = source.getScan(scan_id)
        value = ""
        if isinstance(info, str):
            raise ValueError(
                "expect list [#P, (#Q, #U), Variable (string or line number), "
                "element number]"
            )

        if info[0] == "#P":
            data_array = specscan.P
            if isinstance(info[1], int):
                value = data_array[info[1]][int(info[2])]
            else:
                raise ValueError(
                    "For #P, expect row and column integer numbers"
                )

        elif info[0] == "#U":
            data_array = specscan.U
            if isinstance(info[1], str):
                for item in data_array:
                    ival = item.split(":")
                    if ival[0] == info[1]:
                        value = ival[1].split()[int(info[2])]
                        break
            else:
                raise ValueError("For #U, expect string and item number")

        elif info[0] == "#Q":
            data_array = specscan.Q
            value = data_array[info[2]]

        elif info[0][0] == "#":
            data_array = specscan.raw.split("\n")
            index = 0
            for element in data_array:
                if element[0 : len(info[0])] == info[0]:
                    if index == info[1]:
                        value = element.split()[info[2] + 1]
                    index += 1
        else:
            raise ValueError(
                "expect list [#P, (#Q, #U), Variable (string or line number), "
                "element number]"
            )
        if not value:
            raise ValueError(
                "expect list [#P, (#Q, #U, #xx), Variable (string or line number), "
                "element number]"
            )

    else:
        table = load_databroker(scan_id, db=source, stream="baseline")
        value = table[info[1 : len(info)]].mean()

    return value


def fit_series(
    scan_series,
    source=None,
    output=False,
    var_series=None,
    positioner=None,
    detector=None,
    monitor=None,
    normalize=False,
    xrange=None,
    **kwargs,
):
    """
    Fit series of scans with chosen functional and returns fit parameters.

    Uses lmfit_.

    .. _lmfit: https://lmfit.github.io/lmfit-py/

    Parameters
    ----------
    scan_series : int
        start, stop, step, [start2, stop2, step2, ... ,startn, stopn, stepn]
    source : databroker database, name of the spec file, or 'csv'
        Note that applicable kwargs depend on this selection.
    output : boolean, optional
        Output fit parameters and plot data+fit for each scan.
    var_series : string or list
        If string:

            - Varying variable for scan series to be read from scan\
                {detector), e.g. SampK (sample temperature), optional.
            - String starting with #metadata, reads metadata from CSV baseline

        If list:
        SPEC: Information on metadata to be read: List starting with #P, #U,
        #Q for motor positions, user values or Q-position or general #xx:

            - #P: ['#P', row, element_number], e.g. ['#P', 2, 0]
            - #U: ['#U', Variable, element_number], e.g. ['#U', 'KepkoI', 1]
            - #Q: ['#Q', None, element_number], e.g. ['#Q', None, 0]
            - #xx like #UA etc.: ['#UA', row, element_number].

        CSV: #metadata_name
        If None, successive scans will be numbered starting from zero.
    positioner : string, optional
        Name of the positioner, this needs to be the same as defined in
        Bluesky or SPEC. If None is passed, it defauts to '4C Theta' motor.
    detector : string, optional
        Detector to be read from this scan, again it needs to be the same name
        as in Bluesky. If None is passed, it defaults to the APD detector.
    monitor : string, optional
        Name of the monitor detector. If None is passed, it defaults to the ion
        chamber 3.
    normalize : boolean, optional
        Normalization to selected/default monitor on/off
    xrange : list
        Set positioner range for fitting
    kwargs :
        The necessary kwargs are passed to the loading functions defined by the
        `source` argument:

            - csv -> possible kwargs: folder, name_format.
            - spec -> possible kwargs: folder.
            - databroker -> possible kwargs: stream, query, use_db_v1.

        Note that a warning will be printed if the an unnecessary kwarg is
        passed.

        model -> fit model, options:
        model = Model.Gaussian (default), Model.Lorentzian, Model.PseudoVoigt.

    Returns
    -------
    fit : lmfit ModelResult class
        Contains the fit results. See:
        https://lmfit.github.io/lmfit-py/model.html#the-modelresult-class
    """
    import matplotlib.pyplot as plt

    # Select default parameters
    model = kwargs.pop("model", Model.Gaussian)
    folder = kwargs.pop("folder", "")
    if isinstance(source, (str, SpecDataFile)) and source != "csv":
        if isinstance(source, str):
            path = join(folder, source)
            source = SpecDataFile(path)
        if is_Bluesky_specfile(source):
            _defaults = _bluesky_default_cols
        else:
            _defaults = _spec_default_cols

    else:
        _defaults = _bluesky_default_cols

    if len(scan_series) % 3:
        raise ValueError(
            f"expected 3*n={3 * (len(scan_series) // 3)} arguments, got "
            f"{len(scan_series)}"
        )

    nbp = 0
    for series in range(1, len(scan_series), 3):
        nbp = (
            nbp
            + int(scan_series[series] - scan_series[series - 1])
            / scan_series[series + 1]
            + 1
        )
    fit_result = [np.zeros(9) for i in range(int(nbp))]
    if output:
        fig = plt.figure(num="Fitting", figsize=(6, 4), clear=True)
        ax = fig.add_subplot(1, 1, 1)

    index = 0
    for series in range(1, len(scan_series), 3):
        start = scan_series[series - 1]
        stop = scan_series[series]
        step = scan_series[series + 1]
        print("Intervals: {} to {} with step {}".format(start, stop, step))
        for scan in range(start, stop + 1, step):
            if var_series and var_series[0][0] == "#":
                fit_result[index][1] = load_info(
                    scan,
                    source=source,
                    info=var_series,
                    folder=folder,
                    **kwargs,
                )
                fit_result[index][2] = 0
                table = load_table(
                    scan,
                    source=source,
                    folder=folder,
                    **kwargs,
                )
            elif var_series:
                table = load_table(
                    scan,
                    source=source,
                    folder=folder,
                    **kwargs,
                )
                fit_result[index][1] = table[var_series].mean()
                fit_result[index][2] = table[var_series].std()
            else:
                table = load_table(
                    scan,
                    source=source,
                    folder=folder,
                    **kwargs,
                )
                fit_result[index][1] = index
                fit_result[index][2] = 0
            if (
                not isinstance(source, SpecDataFile)
                or isinstance(source, str)
                or source == "csv"
            ):
                positioner, detector, monitor = (
                    load_axes(
                        scan,
                        source=source,
                        positioner=positioner,
                        detector=detector,
                        monitor=monitor,
                        defaults=_defaults,
                        read=False,
                        **kwargs,
                    )
                    if positioner in table.columns
                    else load_axes(
                        scan,
                        source=source,
                        positioner=positioner,
                        detector=detector,
                        monitor=monitor,
                        defaults=_defaults,
                        read=True,
                        **kwargs,
                    )
                )
            else:
                if not positioner:
                    positioner = _defaults["positioner"]
                if not detector:
                    detector = _defaults["detector"]
                if not monitor:
                    monitor = _defaults["monitor"]
            table = table.set_index(positioner)
            if xrange:
                table = table.loc[xrange[0] : xrange[1]]
            x = table.index.to_numpy()
            y = table[detector].to_numpy()
            if normalize:
                y0 = table[monitor].to_numpy()
                y = y / y0

            fit = fit_peak(x, y, model=model)
            if output:
                print(f"Fitting scan #{scan} with {model} model")
                for key in fit.params:
                    print(
                        key,
                        "=",
                        fit.params[key].value,
                        "+/-",
                        fit.params[key].stderr,
                    )
                ax.plot(x, y, color=(f"C{index}"), label=f"#{scan}")
                # The fit's own x: fit_peak drops non-finite points.
                ax.plot(
                    fit.userkws["x"],
                    fit.best_fit,
                    color=(f"C{index}"),
                    linestyle="dotted",
                )

            fit_result[index][0] = scan
            fit_result[index][3] = fit.params["amplitude"].value
            fit_result[index][4] = fit.params["amplitude"].stderr
            fit_result[index][5] = fit.params["center"].value
            fit_result[index][6] = fit.params["center"].stderr
            fit_result[index][7] = fit.params["fwhm"].value
            fit_result[index][8] = fit.params["fwhm"].stderr
            index += 1
    if output:
        ax.legend(loc=0)
        plt.show(block=False)

    return DataFrame(
        fit_result,
        columns=[
            "Scan #",
            "Index",
            "Std Index",
            "Intensity",
            "Std I",
            "Position",
            "Std P",
            "Width",
            "Std W",
        ],
    )


def load_series(
    scan_series,
    source=None,
    log=False,
    var_series=None,
    positioner=None,
    detector=None,
    monitor=None,
    normalize=False,
    scale=None,
    **kwargs,
):
    """
    Load series of scans as function of variable like temperature of field
    which can be spaced unequally. Generates input arrays for plot_2d.

    Parameters
    ----------
    scan_series : list, int
        start, stop, step, [start2, stop2, step2, ... ,startn, stopn, stepn]
    source : databroker database, name of the spec file, or 'csv'
        Note that applicable kwargs depend on this selection.
    var_series : string or list
        string:

            - Varying variable for scan series to be read from scan\
                (detector), e.g. SampK (sample temperature), optional.
            - String starting with #metadata, reads metadata from CSV baseline

        list:
        SPEC: Information on metadata to be read: List starting with #P, #U,
        #Q for motor positions, user values or Q-position or general #xx:

            - #P: ['#P', row, element_number], e.g. ['#P', 2, 0]
            - #U: ['#U', Variable, element_number], e.g. ['#U', 'KepkoI', 1]
            - #Q: ['#Q', None, element_number], e.g. ['#Q', None, 0]
            - #xx like #UA etc.: ['#UA', row, element_number],

        CSV: #metadata_name
        None, successive scans will be numbered starting from zero.
    positioner : string, optional
        Name of the positioner, this needs to be the same as defined in
        Bluesky or SPEC. If None is passed, it defauts to '4C Theta' motor.
    detector : string, optional
        Detector to be read from this scan, again it needs to be the same name
        as in Bluesky. If None is passed, it defaults to the APD detector.
    monitor : string, optional
        Name of the monitor detector for normalization. If None is passed, data
        are not normalized.
    log : boolean
        If True, z-axis plotted in logarithmic scale.
    scale : list, int
        intensity limits: [z_min,z_max]
    kwargs :
        The necessary kwargs are passed to the loading and fitting functions
        defined by the `source` argument:

            - csv        -> possible kwargs: folder, name_format, e.g.\
            "scan_{}_primary.csv"
            - spec       -> possible kwargs: folder
            - databroker -> possible kwargs: stream, query

        Note that a warning will be printed if the an unnecessary kwarg is
        passed.

    Returns
    -------
    data : arrays with x, y and z information for 2D plot
    """
    nbp = 0
    for series in range(1, len(scan_series), 3):
        nbp = (
            nbp
            + int(scan_series[series] - scan_series[series - 1])
            / scan_series[series + 1]
            + 1
        )

    folder = kwargs.pop("folder", "")
    if isinstance(source, (str, SpecDataFile)) and source != "csv":
        if isinstance(source, str):
            path = join(folder, source)
            source = SpecDataFile(path)
        if is_Bluesky_specfile(source):
            _defaults = _bluesky_default_cols
        else:
            _defaults = _spec_default_cols

    else:
        _defaults = _bluesky_default_cols
    if len(scan_series) % 3:
        raise ValueError(
            f"expected 3*n={3 * (len(scan_series) // 3)} arguments, got "
            f"{len(scan_series)}"
        )
    table = load_table(
        scan_series[1],
        source=source,
        folder=folder,
        **kwargs,
    )
    if (
        not isinstance(source, SpecDataFile)
        or isinstance(source, str)
        or source == "csv"
    ):
        positioner, detector, monitor = (
            load_axes(
                scan_series[1],
                source=source,
                positioner=positioner,
                detector=detector,
                monitor=monitor,
                defaults=_defaults,
                read=False,
                **kwargs,
            )
            if positioner in table.columns
            else load_axes(
                scan_series[1],
                source=source,
                positioner=positioner,
                detector=detector,
                monitor=monitor,
                defaults=_defaults,
                read=True,
                **kwargs,
            )
        )
    else:
        if not positioner:
            positioner = _defaults["positioner"]
        if not detector:
            detector = _defaults["detector"]
        if not monitor:
            monitor = _defaults["monitor"]

    data_len = len(table[detector])
    datax = [np.zeros(data_len) for i in range(int(nbp))]
    datay = [np.zeros(data_len) for i in range(int(nbp))]
    dataz = [np.zeros(data_len) for i in range(int(nbp))]

    index = 0
    for series in range(1, len(scan_series), 3):
        start = scan_series[series - 1]
        stop = scan_series[series]
        step = scan_series[series + 1]
        print("Intervals: {} to {} with step {}".format(start, stop, step))
        for scan in range(start, stop + 1, step):
            if var_series and var_series[0][0] == "#":
                table = load_table(
                    scan,
                    source=source,
                    folder=folder,
                    **kwargs,
                )
                y_value = load_info(
                    scan,
                    source=source,
                    info=var_series,
                    folder=folder,
                    **kwargs,
                )
                tt = np.empty(data_len)
                tt.fill(y_value)
                datay[index] = tt
            elif var_series:
                table = load_table(
                    scan,
                    source=source,
                    folder=folder,
                    **kwargs,
                )
                datay[index] = table[var_series]
            else:
                table = load_table(
                    scan,
                    source=source,
                    folder=folder,
                    **kwargs,
                )
                tt = np.empty(data_len)
                tt.fill(index)
                datay[index] = tt
            datax[index] = table[positioner]
            if normalize:
                dataz[index] = table[detector] / table[monitor]
            else:
                dataz[index] = table[detector]
            if log:
                dataz[index] = dataz[index].replace(0, 1)
                dataz[index] = np.log10(dataz[index])
            if scale:
                # Clamped through np.clip rather than by writing into
                # .values: pandas 3 hands back a read-only array there, so
                # the old in-place write raises "assignment destination is
                # read-only". np.clip keeps the Series and takes None for
                # the open end, which is the one-sided case.
                if len(scale) > 1:
                    dataz[index] = np.clip(
                        dataz[index], float(scale[0]), float(scale[1])
                    )
                else:
                    dataz[index] = np.clip(dataz[index], None, float(scale[0]))
            index += 1
    return datax, datay, dataz, detector, positioner


def _per_point(values, npoints):
    """Reduce a primary-stream column to one value per dichro point.

    ``primary`` of a dichro scan has a whole number of rows per dichro
    point (one per helicity); those are averaged. Anything else is
    reduced to the scan mean.
    """
    values = np.asarray(values, dtype=float)
    if npoints and values.size % npoints == 0:
        return values.reshape(npoints, -1).mean(axis=1)
    return np.full(npoints, np.nanmean(values))


def _pad_rows(rows, fill):
    """Stack 1D arrays of unequal length into a 2D array.

    Short rows (an aborted scan) are padded at the end: with NaN where
    ``fill`` is None, otherwise with their own last value, which keeps
    pcolormesh coordinates finite while the padded cells stay empty.
    """
    width = max(len(r) for r in rows)
    out = np.empty((len(rows), width))
    for i, row in enumerate(rows):
        row = np.asarray(row, dtype=float)
        out[i, : row.size] = row
        if fill is None:
            out[i, row.size :] = np.nan
        else:
            out[i, row.size :] = row[-1] if row.size else np.nan
    return out


def load_dichro_series(
    scan_series,
    source=None,
    log=False,
    var_series=None,
    positioner=None,
    detector=None,
    monitor=None,
    transmission=True,
    **kwargs,
):
    """
    Load a series of dichro scans for plot_2d, as XAS and XMCD maps.

    Each scan is reduced from ``primary`` by
    :func:`polartools.absorption.load_dichro`, which takes the four
    helicity points measured at each position (+--+) to one XAS and one
    XMCD value.

    Parameters
    ----------
    scan_series : list
        start, stop, step, [start2, stop2, step2, ... ,startn, stopn, stepn]
    source : databroker database, name of the spec file, 'csv' or 'hdf5'
        Note that applicable kwargs depend on this selection.
    log : boolean
        If True, XAS is returned as log10 (XMCD, which changes sign, is not).
    var_series : string or list, optional
        As in :func:`load_series`. A field name is read from ``primary`` and
        averaged to one value per dichro point. A name starting with '#' is
        read from the baseline. None numbers the scans from zero.
    positioner, detector, monitor, transmission :
        Passed to :func:`polartools.absorption.load_dichro`.
    kwargs :
        Passed to the loaders (e.g. folder, query).

    Returns
    -------
    datax, datay, xas, xmcd : 2D numpy arrays, one row per scan
        Scans of different lengths are padded with empty (NaN) cells.
    """
    if len(scan_series) % 3:
        raise ValueError(
            f"expected 3*n={3 * (len(scan_series) // 3)} arguments, got "
            f"{len(scan_series)}"
        )
    rows_x, rows_y, rows_xas, rows_xmcd = [], [], [], []
    index = 0
    for series in range(1, len(scan_series), 3):
        start = scan_series[series - 1]
        stop = scan_series[series]
        step = scan_series[series + 1]
        print("Intervals: {} to {} with step {}".format(start, stop, step))
        for scan in range(start, stop + 1, step):
            x, xas, xmcd = load_dichro(
                scan,
                source,
                positioner=positioner,
                detector=detector,
                monitor=monitor,
                transmission=transmission,
                **kwargs,
            )
            x = np.asarray(x, dtype=float)
            # A map or a magneto-chiral scan sweeps x more than once; stacked
            # as one row it would draw over itself.
            steps = np.sign(np.diff(x))
            if (steps > 0).any() and (steps < 0).any():
                raise ValueError(
                    f"Scan {scan} is not a 1D scan: its x runs back and forth "
                    "(a map or a magneto-chiral scan). Leave it out of the "
                    "series."
                )
            npoints = x.size
            if var_series and var_series[0][0] == "#":
                y = np.full(
                    npoints,
                    float(
                        load_info(
                            scan, source=source, info=var_series, **kwargs
                        )
                    ),
                )
            elif var_series:
                primary = load_table(scan, source=source, **kwargs)
                # load_dichro drops a stopped scan's incomplete quadruplet.
                y = _per_point(primary[var_series][: npoints * 4], npoints)
            else:
                y = np.full(npoints, float(index))
            xas = np.asarray(xas, dtype=float)
            if log:
                xas = np.log10(np.where(xas == 0, 1, xas))
            rows_x.append(x)
            rows_y.append(y)
            rows_xas.append(xas)
            rows_xmcd.append(np.asarray(xmcd, dtype=float))
            index += 1
    return (
        _pad_rows(rows_x, fill="edge"),
        _pad_rows(rows_y, fill="edge"),
        _pad_rows(rows_xas, fill=None),
        _pad_rows(rows_xmcd, fill=None),
    )


def _nearest_cut(data, dim, pos):
    """The row/column of ``data`` nearest ``pos`` along ``dim``.

    By index rather than ``sel(method="nearest")``, which needs unique
    coordinates and fails on a scan that repeats positions.
    """
    coord = np.asarray(data[dim].values, dtype=float)
    return data.isel({dim: int(np.nanargmin(np.abs(coord - pos)))})


def get_type(scan_id, source=None, **kwargs):
    """
    get_type returns type of scan and scan parameters.

    Parameters
    ----------
    scan_id : int
        scan number
    source : databroker database, name of the spec file, or 'csv'
        Note that applicable kwargs depend on this selection.
    kwargs :
        The necessary kwargs are passed to the loading and fitting functions
        defined by the `source` argument:

            - csv        -> possible kwargs: folder, name_format, e.g.\
            "scan_{}_primary.csv"
            - spec       -> possible kwargs: folder
            - databroker -> possible kwargs: stream, query

        Note that a warning will be printed if the an unnecessary kwarg is
        passed.

        Additional parameters in kwargs:
        folder: location of scan file

    Returns
    -------
    data : type of scan and scan parameters.
    """
    _kwargs = copy.deepcopy(kwargs)
    folder = _kwargs.pop("folder", "")
    detector = _kwargs.pop("detector", "")
    scan_info = {
        "scan_no": 0,
        "plan_name": "rel_scan",
        "scan_type": None,
        "motor0": None,
        "x0": 0,
        "x1": 0,
        "xint": 0,
        "motor1": None,
        "y0": 0,
        "y1": 0,
        "yint": 0,
        "detector": None,
    }
    if source == "csv":
        pass
        # to be implemented for csv
    elif source in ("hdf5", "h5", "hdf"):
        fname_format = _kwargs.pop("fname_format", HDF_DEFAULT_FNAME_FORMAT)
        info = read_scan_info(join(folder, fname_format.format(scan_id)))
        hints = info["hints"]
        axes = hints["dimensions"]
        scan_info["plan_name"] = info["plan"] or scan_info["plan_name"]
        # ``polarization: dichro|lockin|fixed`` -- see master_file.reduce_mode.
        scan_info["scan_type"] = hints["polarization"] or None
        scan_info["motor0"] = axes[0] if axes else None
        scan_info["motor1"] = axes[1] if len(axes) > 1 else None
        if len(info["shape"]) == 2:
            scan_info["xint"], scan_info["yint"] = info["shape"]
        scan_info["detector"] = detector or next(iter(hints["detectors"]), None)
    elif isinstance(source, str) or isinstance(source, SpecDataFile):
        if isinstance(source, str):
            path = join(folder, source)
            source = SpecDataFile(path)
        specscan = source.getScan(scan_id)
        if specscan is None:
            raise ValueError(f'Filename "{source}" not existing!')
        scan_cmd = specscan.scanCmd.split()
        plan_name = scan_cmd[0]
        scan_info["x0"] = scan_cmd[2]
        scan_info["x1"] = scan_cmd[3]
        scan_info["xint"] = scan_cmd[4]
        if plan_name == "mesh" or plan_name == "hklmesh":
            scan_info["plan_name"] = plan_name
            scan_info["y0"] = scan_cmd[6]
            scan_info["y1"] = scan_cmd[7]
            scan_info["yint"] = scan_cmd[8]
        elif plan_name == "dichromesh":
            scan_info["plan_name"] = plan_name
            scan_info["y0"] = scan_cmd[6]
            scan_info["y1"] = scan_cmd[7]
            scan_info["yint"] = scan_cmd[8]
            scan_info["scan_type"] = "dichro"
        elif plan_name != "qxscan":
            scan_info["plan_name"] = plan_name
        else:
            pass
    else:
        scan_read = collect_meta(
            [scan_id],
            ["plan_name", "plan_pattern_args", "num_points", "hints"],
            db=source,
        )
        for scanno, plan in scan_read.items():
            scan_info["scan_no"] = scanno
            for key, item in plan.items():
                if key == "plan_name":
                    scan_info["plan_name"] = item[0]
                if key == "num_points":
                    if not scan_info["xint"]:
                        scan_info["xint"] = item[0]
                if key == "plan_pattern_args":
                    if (
                        scan_info["plan_name"] == "grid_scan"
                        or scan_info["plan_name"] == "rel_grid_scan"
                    ):
                        scan_info["x0"] = item[0]["args"][1]
                        scan_info["x1"] = item[0]["args"][2]
                        scan_info["xint"] = item[0]["args"][3]
                        scan_info["y0"] = item[0]["args"][5]
                        scan_info["y1"] = item[0]["args"][6]
                        scan_info["yint"] = item[0]["args"][7]
                    else:
                        scan_info["x0"] = item[0]["args"][-2]
                        scan_info["x1"] = item[0]["args"][-1]

                if key == "hints":
                    scan_info["motor0"] = item[0]["dimensions"][0][0][0]
                    if (
                        scan_info["plan_name"] == "grid_scan"
                        or scan_info["plan_name"] == "rel_grid_scan"
                    ):
                        scan_info["motor1"] = item[0]["dimensions"][1][0][0]
                    # Older runs hint scan_type, current ones polarization.
                    hints = item[0]
                    scan_info["scan_type"] = hints.get(
                        "scan_type"
                    ) or hints.get("polarization")
                    scan_info["detector"] = (
                        detector if detector else item[0]["detectors"][0]
                    )
    return scan_info


# The retarder field a dichro mesh toggles, as master files and as older
# databroker catalogs spell it.
PR_FIELDS = ("pr2_pzt_localdc", "pr2_pzt_localDC")


def _grid_label(data, motor, points):
    """The column to grid a motor on: its readback if that repeats exactly.

    A readback that wanders by a few counts makes every row its own cell, so
    the setpoint is used instead -- the rule
    :func:`polartools.scan_analysis.read_grid` applies, taking the first
    candidate with no more distinct values than the grid has *points* along
    that motor.
    """
    names = _grid_axis_candidates(list(data.columns), motor) or [motor]
    for name in names:
        if data[name].nunique() <= points:
            return name
    return names[-1]


def load_mesh(
    scan,
    scan_range,
    source=None,
    log=False,
    mrange="reduced",
    detector=None,
    **kwargs,
):
    """
    Load mesh generates input array for plot_2d from mesh scans:
        mesh, dichromesh, hklmesh (SPEC)
        grid_scan, rel_grid_scan (BlueSky)

    Parameters
    ----------
    scan_series : list, int
        start, stop, step, [start2, stop2, step2, ... ,startn, stopn, stepn]
    scan_range : list, int
        scan parameters of mesh scan [x0, x1, xinterval, y0, y1, yinterval]
    source : databroker database, name of the spec file, or 'csv'
        Note that applicable kwargs depend on this selection.
    log: boolean
        If True, z-axis plotted in logarithmic scale.
    mrange: string, list
        reduced, full, [xmin,ymin,xmx,ymax]

    kwargs :
        The necessary kwargs are passed to the loading and fitting functions
        defined by the `source` argument:

            - csv        -> possible kwargs: folder, name_format, e.g.\
                "scan_{}_primary.csv"
            - spec       -> possible kwargs: folder
            - databroker -> possible kwargs: stream, query

        Note that a warning will be printed if the an unnecessary kwarg is
        passed.

    Additional parameters in kwargs:
        scale : list, int
            intensity limits: [z_min,z_max]

    Returns
    -------
    data : arrays with x, y and z information for 2D plot and axes names
    """
    data = load_table(scan, source=source, **kwargs)
    if (
        scan_range["plan_name"] == "grid_scan"
        or scan_range["plan_name"] == "rel_grid_scan"
    ):
        xr = int(scan_range["xint"])
        yr = int(scan_range["yint"])
        x_label = _grid_label(data, scan_range["motor0"], xr)
        y_label = _grid_label(data, scan_range["motor1"], yr)
        z_label = scan_range["detector"]
    else:
        x_label = data.columns[0]
        y_label = data.columns[1]
        z_label = detector if detector else data.columns[-1]
        yr = int(scan_range["yint"]) + 1
        xr = int(scan_range["xint"]) + 1
    x = data[x_label]
    y = data[y_label]
    zp = data[z_label]
    ya = float(scan_range["y0"])
    yb = float(scan_range["y1"])
    ys = (yb - ya) / (yr - 1)
    if log:
        zp = zp.replace(0, 1)
        zp = np.log10(zp)
    xi = x.unique()
    yi = y.unique()
    if xi.size > xr:
        xi = x[0 : xr * yr : yr].to_numpy()
        yi = y[0:yr:1].to_numpy()
    if yi.size < yr and mrange == "full":
        # A stopped SPEC mesh, padded with NaN out to the rows it never
        # reached. Its rows run with x innermost.
        # By count, not np.arange(.., yb, ys), whose stop is excluded and
        # dropped the last row.
        app = yi[-1] + ys * np.arange(1, yr - yi.size + 1)
        yi = np.append(yi, app)
        z = np.full(xi.size * yi.size, np.nan)
        z[: zp.size] = zp
        return xi, yi, z.reshape(yi.size, xi.size), x_label, y_label, z_label
    # A cell measured more than once is their mean, not their sum.
    data = data.assign(**{z_label: zp}).groupby([y_label, x_label])[z_label]
    zp_left = data.mean().unstack()
    yi = zp_left.index.values
    xi = zp_left.columns.values
    zi = zp_left.values

    return xi, yi, zi, x_label, y_label, z_label


def load_dichromesh(
    scan,
    scan_range,
    source=None,
    detector=None,
    log=False,
    mrange="reduced",
    **kwargs,
):
    """
    Load dichromesh generates input array for plot_2d from mesh scans with
    several polarizations per scan point:

    - dichromesh (SPEC)
    - dichro_grid_scan (BlueSky)

    Parameters
    ----------
    scan_series : list, int
        start, stop, step, [start2, stop2, step2, ... ,startn, stopn, stepn]
    scan_range : list, int
        scan parameters of mesh scan [x0, x1, xinterval, y0, y1, yinterval]
    source : databroker database, name of the spec file, or 'csv'
        Note that applicable kwargs depend on this selection.
    log: boolean
        If True, z-axis plotted in logarithmic scale.
    mrange: string
        Accepted for symmetry with :func:`load_mesh`; not used.
    kwargs :
        The necessary kwargs are passed to the loading and fitting functions
        defined by the `source` argument:

            - csv        -> possible kwargs: folder, name_format, e.g.\
            "scan_{}_primary.csv"
            - spec       -> possible kwargs: folder
            - databroker -> possible kwargs: stream, query

        Note that a warning will be printed if the an unnecessary kwarg is
        passed.

    Additional parameters in kwargs:
        scale : list, int
            intensity limits: [z_min,z_max]

    Returns
    -------
    data : arrays with x, y and z information for 2D plot for left and right polarizatio and axes names
    """
    data = load_table(scan, source=source, **kwargs)
    if (
        scan_range["plan_name"] == "grid_scan"
        or scan_range["plan_name"] == "rel_grid_scan"
    ):
        x_label = _grid_label(
            data, scan_range["motor0"], int(scan_range["xint"])
        )
        y_label = _grid_label(
            data, scan_range["motor1"], int(scan_range["yint"])
        )
        z_label = scan_range["detector"]
        z = np.log10(data[z_label].replace(0, 1)) if log else data[z_label]
        # Master files spell the retarder localdc, older catalogs localDC.
        pr_label = next(
            (name for name in PR_FIELDS if name in data), PR_FIELDS[0]
        )
        pr = data[pr_label].to_numpy(dtype=float)
        # Readbacks never repeat exactly, so the two settings are clusters.
        plus = np.isclose(
            pr, collect_uniques(pr, PR_ATOL).max(), rtol=0.0, atol=PR_ATOL
        )
        # Left is the lower retarder setting, right the higher; a cell
        # measured more than once is their mean. Both on one (y, x) grid.
        grids = [
            z[mask]
            .groupby([data[y_label][mask], data[x_label][mask]])
            .mean()
            .unstack()
            for mask in (~plus, plus)
        ]
        index = grids[0].index.union(grids[1].index)
        columns = grids[0].columns.union(grids[1].columns)
        zp_left, zp_right = (
            grid.reindex(index=index, columns=columns) for grid in grids
        )
        yi = index.values
        xi = columns.values
        zl = zp_left.values
        zr = zp_right.values
    else:
        # needs to be tested for dichromesh (spec)
        x_label = data.columns[0]
        y_label = data.columns[1]
        z_label = detector if detector else data.columns[-1]
        xi = data[x_label].unique()
        yi = data[y_label].unique()
        zs = np.log10(data[z_label].replace(0, 1)) if log else data[z_label]
        z = np.full(xi.size * yi.size, np.nan)
        z[: zs.size] = zs
        zl = np.reshape(z, (yi.size, xi.size))
        zr = zl

    return xi, yi, zl, zr, x_label, y_label, z_label


def plot_2d(
    scans,
    source=None,
    var_series=None,
    positioner=None,
    detector=None,
    monitor=None,
    normalize=False,
    log=False,
    scale=None,
    mrange="reduced",
    direction=[1, 1],
    output=False,
    xcut=None,
    ycut=None,
    plot2=None,
    scale2=None,
    dichro=None,
    transmission=True,
    **kwargs,
):
    """
    Plot 2d:

    Creates 2D plot from individual 1D scans as function of variable parameter
    or  plots a 2D mesh scan.

    Supported mesh scans:
        - mesh, dichromesh, hklmesh (SPEC)
        - grid_scan, rel_grid_scan (BlueSky)

    Parameters
    ----------
    scans : list, int
        1D-scans:   start, stop, step, [start2, stop2, step2, ... ,startn, stopn, stepn]
        e.g. [10,14,2,23,27,4] will use scan #10,12,14,23,27
        mesh-scan:  scan_number, e.g. 10 will read scan #10
    source : databroker database, name of the spec file, or 'csv'
        Note that applicable kwargs depend on this selection.
    var_series: string or list, optional
        string:

            - Varying variable for scan series to be read from scan
                (detector), e.g. SampK (sample temperature), optional.
            - String starting with #metadata, reads metadata from CSV baseline

        list:
        Information on metadata to be read: List starting with #P, #U or #Q for
        motor positions, user values or Q-position, or general #xx, optional:

            - #P: ['#P', row, element_number], e.g. ['#P', 2, 0]
            - #U: ['#U', Variable, element_number], e.g. ['#U', 'KepkoI', 1]
            - #Q: ['#Q', None, element_number], e.g. ['#Q', None, 0]
            - #xx like #UA etc.: ['#UA', row, element_number],

        If None, successive scans will be numbered starting from zero.
    positioner : string, optional
        Name of the positioner, this needs to be the same as defined in
        Bluesky or SPEC. If None is passed, it defauts to '4C Theta' motor.
    detector : string, optional
        Detector to be read from this scan, again it needs to be the same name
        as in Bluesky. If None is passed, it defaults to the APD detector.
    monitor : string, optional
        Name of the monitor detector for normalization. If None is passed,
        data are not normalized.
    log: boolean, optional
        If True, z-axis plotted in logarithmic scale.
    scale : list, int, optional
        intensity limits: [z_min,z_max]
    scale2 : list, int, optional
        intensity limits: [z_min,z_max] for sum if 2 plots are provided
    mrange : list, optional
        full, reduced, [xmin,ymin,xmax,ymax]
    direction : list, int, optional
        multiply axes for inversion: [1,-1]
    output : string, optional
        Output file for png file of plot.
    xcut : list, optional
        plot 1D cuts for x-axis values
    ycut : list, optional
        plot 1D cuts for y-axis values
    plot2 : list, int
        same as scans. Only z-values are taken. x and y used from scans
    dichro : boolean or None, optional
        Series of 1D scans only. If True, reduce each scan with
        :func:`polartools.absorption.load_dichro` and plot two maps, XAS and
        XMCD; ``detector``, ``monitor`` and ``transmission`` select the
        channels, ``scale`` sets the XAS limits and ``scale2`` the XMCD
        limits, and normalize is not used. If None (default), this is done
        when the first scan's metadata hints it is a dichro scan
        (databroker and hdf5 only) and plot2 is not used. If False,
        ``primary`` is plotted as is, which for a dichro scan holds each
        point four times (+--+).
    transmission : boolean, optional
        Dichro series only: ln(monitor/detector) if True, detector/monitor
        if False.
    kwargs:
        The necessary kwargs are passed to the loading and fitting functions
        defined by the `source` argument:

            - csv        -> possible kwargs: folder, name_format, e.g.\
                "scan_{}_primary.csv"
            - spec       -> possible kwargs: folder
            - databroker -> possible kwargs: stream, query

    Returns
    -------
    2D plot, png-file

    """
    import matplotlib.pyplot as plt

    dichro_mesh = False
    if isinstance(scans, int):
        scan_series = [scans, scans, 1]
    elif isinstance(scans, list):
        scan_series = scans
    else:
        raise ValueError(f"expected int or list got '{scans}'")
    scan_info = get_type(
        scan_id=scan_series[0], source=source, detector=detector, **kwargs
    )
    is_mesh = scan_info["plan_name"] in (
        "mesh",
        "dichromesh",
        "hklmesh",
        "grid_scan",
        "rel_grid_scan",
    )
    if is_mesh:
        if scan_info["scan_type"] == "dichro":
            dichro_mesh = True
            (
                datax,
                datay,
                dataz,
                dataz2,
                positioner,
                var_series,
                detector,
            ) = load_dichromesh(
                scan_series[0],
                scan_info,
                source=source,
                log=log,
                mrange=mrange,
                detector=detector,
                **kwargs,
            )
        else:
            datax, datay, dataz, positioner, var_series, detector = load_mesh(
                scan_series[0],
                scan_info,
                source=source,
                log=log,
                mrange=mrange,
                detector=detector,
                **kwargs,
            )
            if plot2:
                _, _, dataz2, _, _, _ = load_mesh(
                    plot2,
                    scan_info,
                    source=source,
                    log=log,
                    mrange=mrange,
                    detector=detector,
                    **kwargs,
                )

    else:
        if dichro is None:
            dichro = not plot2 and scan_info["scan_type"] == "dichro"
        elif dichro and plot2:
            raise ValueError("plot2 cannot be combined with dichro.")
    series_dichro = bool(dichro) and not is_mesh
    if series_dichro:
        positioner = positioner or scan_info["motor0"]
        datax, datay, dataz, dataz2 = load_dichro_series(
            scan_series,
            source=source,
            log=log,
            var_series=var_series,
            positioner=positioner,
            detector=detector,
            monitor=monitor,
            transmission=transmission,
            **kwargs,
        )
        positioner = positioner or "energy"
        detector = "XAS"
    elif not is_mesh:
        datax, datay, dataz, detector, positioner = load_series(
            scan_series=scan_series,
            source=source,
            log=log,
            var_series=var_series,
            positioner=positioner,
            detector=detector,
            monitor=monitor,
            normalize=normalize,
            **kwargs,
        )
        if plot2:
            _, _, dataz2, _, _ = load_series(
                scan_series=plot2,
                source=source,
                log=log,
                var_series=var_series,
                positioner=positioner,
                detector=detector,
                monitor=monitor,
                normalize=normalize,
                **kwargs,
            )
    pair = bool(plot2) or series_dichro
    pair_name = "XAS/XMCD" if series_dichro else "sum/diff"
    if bool(xcut) ^ bool(ycut):
        fig = (
            plt.figure(
                num=f"Plot_2d - {pair_name} - xcut/ycut",
                clear=True,
                figsize=(15, 4),
                constrained_layout=True,
            )
            if pair
            else plt.figure(
                num="Plot_2d - xcut/ycut",
                clear=True,
                figsize=(10.3, 4),
                constrained_layout=True,
            )
        )
        ax = (
            fig.subplots(
                ncols=5, gridspec_kw={"width_ratios": [1, 0.05, 1, 0.05, 1]}
            )
            if pair
            else fig.subplots(
                ncols=3, gridspec_kw={"width_ratios": [1, 0.05, 1]}
            )
        )
    elif xcut and ycut:
        fig = (
            plt.figure(
                num=f"Plot_2d - {pair_name} - xcut and ycut",
                clear=True,
                figsize=(20, 4),
                constrained_layout=True,
            )
            if pair
            else plt.figure(
                num="Plot_2d - xcut and ycut",
                clear=True,
                figsize=(15, 4),
                constrained_layout=True,
            )
        )
        ax = (
            fig.subplots(
                ncols=6, gridspec_kw={"width_ratios": [1, 0.05, 1, 0.05, 1, 1]}
            )
            if pair
            else fig.subplots(
                ncols=4, gridspec_kw={"width_ratios": [1, 0.05, 1, 1]}
            )
        )
    elif pair:
        fig = plt.figure(
            num=f"Plot_2d - {pair_name}",
            clear=True,
            figsize=(11, 4),
            constrained_layout=True,
        )
        ax = fig.subplots(
            ncols=4, gridspec_kw={"width_ratios": [1, 0.05, 1, 0.05]}
        )
    elif dichro_mesh:
        fig = plt.figure(
            num="Plot_2d - dichro",
            clear=True,
            figsize=(20, 4),
            constrained_layout=True,
        )
        ax = fig.subplots(
            ncols=8,
            gridspec_kw={"width_ratios": [1, 0.05, 1, 0.05, 1, 0.05, 1, 0.05]},
        )
    else:
        fig = plt.figure(
            num="Plot_2d",
            clear=True,
            figsize=(5.5, 4),
            constrained_layout=True,
        )
        ax = fig.subplots(ncols=2, gridspec_kw={"width_ratios": [1, 0.05]})

    cmap = plt.get_cmap("rainbow")
    datax = np.multiply(datax, direction[0])
    datay = np.multiply(datay, direction[1])
    datazm = np.subtract(dataz, dataz2) if plot2 else dataz

    if scale is None:
        scale = (np.nanpercentile(datazm, 1), np.nanpercentile(datazm, 99))
    vmin = float(scale[0])
    vmax = float(scale[1])
    z_label = detector
    x_label = positioner
    if isinstance(var_series, list):
        y_label = " ".join(map(str, var_series))
    else:
        y_label = var_series
    nlabel = ""
    if (
        scan_info["plan_name"] == "mesh"
        or scan_info["plan_name"] == "dichromesh"
        or scan_info["plan_name"] == "hklmesh"
        or scan_info["plan_name"] == "grid_scan"
        or scan_info["plan_name"] == "rel_grid_scan"
    ):
        nlabel = nlabel + (", #{}".format(scan_series[0]))
    else:
        for series in range(1, len(scan_series), 3):
            start = scan_series[series - 1]
            stop = scan_series[series]
            nlabel = nlabel + (", #{}-{}".format(start, stop))
    c = ax[0].pcolormesh(
        datax,
        datay,
        datazm,
        vmin=vmin,
        vmax=vmax,
        cmap=cmap,
        shading="auto",
    )
    if plot2:
        datazp = np.add(dataz2, dataz)

        if scale2 is None:
            scale2 = (
                np.nanpercentile(datazp, 1),
                np.nanpercentile(datazp, 99),
            )
        vmin = float(scale2[0])
        vmax = float(scale2[1])
        c1 = ax[2].pcolormesh(
            datax,
            datay,
            datazp,
            vmin=vmin,
            vmax=vmax,
            cmap=cmap,
            shading="auto",
        )
        plt.colorbar(c1, cax=ax[3])
        ax[2].set_xlabel(x_label)
        ax[2].set_ylabel(y_label)
        nlabel2 = (
            f", #{scan_series[0]}+#{plot2}"
            if (isinstance(scan_series, list) and isinstance(plot2, int))
            else f", #{scan_series}+#{plot2}"
        )
        nlabel = (
            f", #{scan_series[0]}-#{plot2}"
            if (isinstance(scan_series, list) and isinstance(plot2, int))
            else f", #{scan_series}-#{plot2}"
        )

    z_label2 = z_label
    if series_dichro:
        if scale2 is None:
            scale2 = (
                np.nanpercentile(dataz2, 1),
                np.nanpercentile(dataz2, 99),
            )
        c1 = ax[2].pcolormesh(
            datax,
            datay,
            dataz2,
            vmin=float(scale2[0]),
            vmax=float(scale2[1]),
            cmap=cmap,
            shading="auto",
        )
        plt.colorbar(c1, cax=ax[3])
        ax[2].set_xlabel(x_label)
        ax[2].set_ylabel(y_label)
        z_label2 = "XMCD"
        nlabel2 = nlabel

    if dichro_mesh:
        scale = (np.nanpercentile(dataz2, 1), np.nanpercentile(dataz2, 99))
        vmin = float(scale[0])
        vmax = float(scale[1])
        c1 = ax[2].pcolormesh(
            datax,
            datay,
            dataz2,
            vmin=vmin,
            vmax=vmax,
            cmap=cmap,
            shading="auto",
        )
        plt.colorbar(c1, cax=ax[3])
        datazm = np.subtract(dataz, dataz2)
        scale = (np.nanpercentile(datazm, 1), np.nanpercentile(datazm, 99))
        vmin = float(scale[0])
        vmax = float(scale[1])

        c2 = ax[4].pcolormesh(
            datax,
            datay,
            datazm,
            vmin=vmin,
            vmax=vmax,
            cmap=cmap,
            shading="auto",
        )
        plt.colorbar(c2, cax=ax[5])
        datazm = np.add(dataz, dataz2)
        scale = (np.nanpercentile(datazm, 1), np.nanpercentile(datazm, 99))
        vmin = float(scale[0])
        vmax = float(scale[1])

        c3 = ax[6].pcolormesh(
            datax,
            datay,
            datazm,
            vmin=vmin,
            vmax=vmax,
            cmap=cmap,
            shading="auto",
        )
        plt.colorbar(c3, cax=ax[7])
        ax[2].set_xlabel(x_label)
        ax[4].set_xlabel(x_label)
        ax[6].set_xlabel(x_label)
        nlabel = f", #{scan_series[0]}: left circular"
        nlabel2 = f", #{scan_series[0]}: right circular"
        ax[4].set_title("difference", fontsize=12)
        ax[6].set_title("sum", fontsize=12)

    if len(z_label + nlabel) < 35:
        ax[0].set_title("{}{}".format(z_label, nlabel), fontsize=12)
        if plot2 or dichro_mesh or series_dichro:
            ax[2].set_title("{}{}".format(z_label2, nlabel2), fontsize=12)
    elif len(z_label + nlabel) < 45:
        ax[0].set_title("{}{}".format(z_label, nlabel), fontsize=10)
        if plot2 or dichro_mesh or series_dichro:
            ax[2].set_title("{}{}".format(z_label2, nlabel2), fontsize=10)
    else:
        ax[0].set_title("{}{}".format(z_label, nlabel), fontsize=8)
        if plot2 or dichro_mesh or series_dichro:
            ax[2].set_title("{}{}".format(z_label2, nlabel2), fontsize=8)
    ax[0].set_xlabel(x_label)
    ax[0].set_ylabel(y_label)
    plt.colorbar(c, cax=ax[1])

    SIZE = 12
    plt.rc("font", size=SIZE)
    plt.rc("axes", titlesize=SIZE)
    plt.rc("axes", labelsize=SIZE)
    plt.rc("xtick", labelsize=SIZE)
    plt.rc("ytick", labelsize=SIZE)
    plt.rc("legend", fontsize=6)

    if datax.ndim == 2:
        datax = datax[0, :]
    if datay.ndim == 2:
        datay = datay[:, 0]
    data = DataArray(
        datazm,
        dims=("y_label", "x_label"),
        coords={"x_label": datax, "y_label": datay},
    )
    if plot2 or series_dichro:
        data2 = DataArray(
            datazp if plot2 else dataz2,
            dims=("y_label", "x_label"),
            coords={"x_label": datax, "y_label": datay},
        )

    if series_dichro:
        twins = {}

        def _twin(axis):
            if axis not in twins:
                twins[axis] = axis.twinx()
                twins[axis].set_ylabel(z_label2)
            return twins[axis]

    if xcut:
        num = 4 if pair else 2
        for pos in xcut:
            color = "#{:06x}".format(rng.integers(0, 16777215))
            test = _nearest_cut(data, "x_label", pos)
            ax[0].vlines(pos, np.nanmin(datay), np.nanmax(datay), color=color)
            ax[num].plot(
                datay,
                test,
                color=color,
                label=(f"{x_label}={pos}"),
            )
            if plot2:
                color2 = "#{:06x}".format(rng.integers(0, 16777215))
                test = _nearest_cut(data2, "x_label", pos)
                ax[2].vlines(pos, datay[0], datay[-1], color=color2)
                ax[num].plot(
                    datay,
                    test,
                    color=color2,
                    label=(f"{x_label}={pos} (sum)"),
                )
            if series_dichro:
                ax[2].vlines(
                    pos, np.nanmin(datay), np.nanmax(datay), color=color
                )
                _twin(ax[num]).plot(
                    datay,
                    _nearest_cut(data2, "x_label", pos),
                    color=color,
                    linestyle="--",
                    label=f"{x_label}={pos} (XMCD)",
                )

            ax[num].set_xlabel(y_label)
            ax[num].set_ylabel(z_label)
            ax[num].legend(loc=0)
    if ycut:
        num = 4 if pair else 2
        if xcut:
            num += 1
        for pos in ycut:
            color = "#{:06x}".format(rng.integers(0, 16777215))
            test = _nearest_cut(data, "y_label", pos)
            ax[0].hlines(pos, np.nanmin(datax), np.nanmax(datax), color=color)
            ax[num].plot(datax, test, color=color, label=(f"{y_label}={pos}"))
            if plot2:
                color2 = "#{:06x}".format(rng.integers(0, 16777215))
                test = _nearest_cut(data2, "y_label", pos)
                ax[2].hlines(pos, datax[0], datax[-1], color=color2)
                ax[num].plot(
                    datax, test, color=color2, label=(f"{y_label}={pos} (sum)")
                )
            if series_dichro:
                ax[2].hlines(
                    pos, np.nanmin(datax), np.nanmax(datax), color=color
                )
                _twin(ax[num]).plot(
                    datax,
                    _nearest_cut(data2, "y_label", pos),
                    color=color,
                    linestyle="--",
                    label=f"{y_label}={pos} (XMCD)",
                )
            ax[num].set_xlabel(x_label)
            ax[num].set_ylabel(z_label)
            ax[num].legend(loc=0)
    if series_dichro:
        # One legend per cut panel, covering its XAS and XMCD curves.
        for axis, twin in twins.items():
            h1, l1 = axis.get_legend_handles_labels()
            h2, l2 = twin.get_legend_handles_labels()
            axis.legend(h1 + h2, l1 + l2, loc=0)

    plt.show(block=False)
    if output:
        plt.savefig(output, dpi=600, transparent=True, bbox_inches="tight")


def plot_fit(
    scan_series,
    source=None,
    output=False,
    var_series=None,
    positioner=None,
    detector=None,
    monitor=None,
    normalize=False,
    errorbar=True,
    xrange=None,
    **kwargs,
):
    """
    Fit and plot series of scans with chosen functional and returns fit parameters.

    Uses lmfit (https://lmfit.github.io/lmfit-py/).

    Parameters
    ----------
    scan_series : int
        start, stop, step, [start2, stop2, step2, ... ,startn, stopn, stepn]
    source : databroker database, name of the spec file, or 'csv'
        Note that applicable kwargs depend on this selection.
    output : boolean, optional
        Output fit parameters and plot data+fit for each scan.
    var_series : string or list
        If string

        - Varying variable for scan series to be read from scan (detector),
                e.g. SampK (sample temperature), optional.
        - String starting with #metadata, reads metadata from CSV baseline

        If list, information on metadata to be read: List starting with #P, #U
        or #Q for motor positions, user values or Q-position, optional:

        - #P ['#P', row, element_number], e.g. ['#P', 2, 0]
        - #U ['#U', Variable, element_number], e.g. ['#U', 'KepkoI', 1]
        - #Q ['#Q', None, element_number], e.g. ['#Q', None, 0]
        - #xx like #UA etc.: ['#UA', row, element_number]

        If None, successive scans will be numbered starting from zero.
    positioner : string, optional
        Name of the positioner, this needs to be the same as defined in
        Bluesky or SPEC. If None is passed, it defauts to '4C Theta' motor.
    detector : string, optional
        Detector to be read from this scan, again it needs to be the same name
        as in Bluesky. If None is passed, it defaults to the APD detector.
    monitor : string, optional
        Name of the monitor detector. If None is passed, it defaults to the ion
        chamber 3.
    normalize : boolean, optional
        Normalization to selected/default monitor on/off
    xrange: list
        Set positioner range for fitting
    noerror : boolean, optional
        Plotting of errorbars on/off
    kwargs :
        The necessary kwargs are passed to the loading functions defined by the
        `source` argument:

        - csv -> possible kwargs: folder, name_format.
        - spec -> possible kwargs: folder.
        - databroker -> possible kwargs: stream, query.

        model : string, optional
            fit model: Gaussian, Lorentzian, PseudoVoigt

        Note that a warning will be printed if the an unnecessary kwarg is
        passed.

    Returns
    -------
    fit : lmfit ModelResult class
        Contains the fit results. See:
        https://lmfit.github.io/lmfit-py/model.html#the-modelresult-class

    plot: plot of fitted data as function of variable changing between scans

    """
    import matplotlib.pyplot as plt

    data = fit_series(
        scan_series,
        source=source,
        output=output,
        var_series=var_series,
        positioner=positioner,
        detector=detector,
        monitor=monitor,
        normalize=normalize,
        xrange=xrange,
        **kwargs,
    )
    fig = plt.figure(num="Plot_fit", figsize=(8, 8), clear=True)
    ax1 = fig.add_subplot(3, 1, 1)
    ax2 = fig.add_subplot(3, 1, 2)
    ax3 = fig.add_subplot(3, 1, 3)
    if errorbar:
        ax1.errorbar(
            data["Index"],
            data["Intensity"],
            yerr=data["Std I"],
            xerr=data["Std Index"],
            color="orange",
            marker="o",
            linewidth=2,
            markersize=10,
        )
        ax2.errorbar(
            data["Index"],
            data["Position"],
            yerr=data["Std P"],
            xerr=data["Std Index"],
            color="blue",
            marker="o",
            linewidth=2,
            markersize=10,
        )
        ax3.errorbar(
            data["Index"],
            data["Width"],
            yerr=data["Std W"],
            xerr=data["Std Index"],
            color="green",
            marker="o",
            linewidth=2,
            markersize=10,
        )
    else:
        ax1.plot(
            data["Index"],
            data["Intensity"],
            color="orange",
            marker="o",
            linewidth=2,
            markersize=10,
        )
        ax2.plot(
            data["Index"],
            data["Position"],
            color="blue",
            marker="o",
            linewidth=2,
            markersize=10,
        )
        ax3.plot(
            data["Index"],
            data["Width"],
            color="green",
            marker="o",
            linewidth=2,
            markersize=10,
        )
    ax1.set_ylabel("Intensity")
    ax2.set_ylabel("Position")
    ax3.set_ylabel("FWHM")
    if isinstance(var_series, list):
        x_label = " ".join(map(str, var_series))
    else:
        x_label = var_series
    ax3.set_xlabel(x_label)
    plt.show(block=False)

    return data


def load_axes(
    scan,
    source=None,
    positioner=None,
    detector=None,
    monitor=None,
    defaults=None,
    read=False,
    **kwargs,
):
    """
    Load default positioner and detector for plot

    Parameters
    ----------
    scan : int, list
        single scan
        or list [start, stop, step, start2, stop2, step2, ... ,startn, stopn, stepn]
    source : databroker database, name of the spec file, or 'csv'
        Note that applicable kwargs depend on this selection.
    positioner : string, optional
        Name of the positioner, this needs to be the same as defined in
        Bluesky or SPEC. If None is passed, it defauts to '4C Theta' motor.
    detector : string, optional
        Detector to be read from this scan, again it needs to be the same name
        as in Bluesky. If None is passed, it defaults to the APD detector.
    monitor : string, optional
        Name of the monitor detector. If None is passed, it defaults to the ion
        chamber 3.
    defaults : string, optional
        Default values for positioner and detector
    read: boolean, optional
        Determines if positioner is read from metadata

    Returns
    -------
    matplotlib.axes.Axes
        Axes object holding the plot.
    """
    _kwargs = copy.deepcopy(kwargs)
    query = _kwargs.pop("query", None)
    meta = collect_meta(
        [scan], meta_keys=["motors", "hints"], db=source, query=query
    )
    if not positioner or read:
        positioner = meta[scan]["motors"][0]
    det = meta[scan]["hints"] if "hints" in meta[scan] else None
    if not detector:
        detector = (
            det[0]["detectors"][0]
            if "detectors" in det[0]
            else defaults["detector"]
        )
    if not monitor:
        monitor = (
            det[0]["monitor"] if "monitor" in det[0] else defaults["monitor"]
        )
    return positioner, detector, monitor


def plot_data(
    scan_series,
    source=None,
    positioner=None,
    detector=None,
    monitor=None,
    fit=False,
    normalize=False,
    log=False,
    deriv=False,
    direction=[1, 1],
    **kwargs,
):
    """
    Plot and fit data.

    Parameters
    ----------
    scan_series : list
        list [start, stop, step, start2, stop2, step2, ... ,startn, stopn, stepn]
    source : databroker database, name of the spec file, or 'csv'
        Note that applicable kwargs depend on this selection.
    positioner : string, optional
        Name of the positioner, this needs to be the same as defined in
        Bluesky or SPEC.
    detector : string, optional
        Detector to be read from this scan, again it needs to be the same name
        as in Bluesky.
    monitor : string, optional
        Monitor to be read from this scan, again it needs to be the same name
        as in Bluesky.
    normalize : boolean, optional
        Normalization to selected/default monitor on/off
    log: boolean
        If True, y-axis plotted in logarithmic scale.
    deriv : boolean, optional
        calculated derivative
    fit : boolean, optional
        Fitting of peak using model on/off. In case of deriv=True, derivative is fitted
    direction : list, int
        multiply axes for inversion: [1,-1] inverts y-axis
    kwargs :
        model: enumeration
            fit model: model = Model.Gaussian (default), Model.Lorentzian, Model.PseudoVoigt
        `source` argument:
            - csv -> possible kwargs: folder, name_format.
            - spec -> possible kwargs: folder.
            - databroker -> possible kwargs: stream, query, use_db_v1.

    Returns
    -------
    matplotlib.axes.Axes
        Axes object holding the plot.
    """
    import matplotlib.pyplot as plt

    model = kwargs.pop("model", Model.Gaussian)
    folder = kwargs.pop("folder", "")
    if isinstance(source, (str, SpecDataFile)) and source != "csv":
        if isinstance(source, str):
            path = join(folder, source)
            source = SpecDataFile(path)
        if is_Bluesky_specfile(source):
            _defaults = _bluesky_default_cols
        else:
            _defaults = _spec_default_cols

    else:
        _defaults = _bluesky_default_cols

    fig = plt.figure(
        num="Plot_data", figsize=(6, 4), constrained_layout=True, clear=True
    )
    ax = fig.add_subplot(1, 1, 1)
    if deriv:
        ax2 = ax.twinx()
    ax.clear()
    index = 0
    if isinstance(scan_series, list):
        if len(scan_series) % 3:
            raise ValueError(
                f"expected 3*n={3 * ((len(scan_series) + 1) // 3)} arguments, got {len(scan_series)}"
            )
        for series in range(1, len(scan_series), 3):
            start = scan_series[series - 1]
            stop = scan_series[series]
            step = scan_series[series + 1]
            print("Intervals: {} to {} with step {}".format(start, stop, step))
            for scan in range(start, stop + 1, step):
                data = load_table(
                    scan,
                    source=source,
                    **kwargs,
                )
                if (
                    not isinstance(source, SpecDataFile)
                    or isinstance(source, str)
                    or source == "csv"
                ):
                    positioner, detector, monitor = (
                        load_axes(
                            scan,
                            source=source,
                            positioner=positioner,
                            detector=detector,
                            monitor=monitor,
                            defaults=_defaults,
                            read=False,
                            **kwargs,
                        )
                        if positioner in data.columns
                        else load_axes(
                            scan,
                            source=source,
                            positioner=positioner,
                            detector=detector,
                            monitor=monitor,
                            defaults=_defaults,
                            read=True,
                            **kwargs,
                        )
                    )
                else:
                    if not positioner:
                        positioner = _defaults["positioner"]
                    if not detector:
                        detector = _defaults["detector"]
                    if not monitor:
                        monitor = _defaults["monitor"]

                data[positioner] = np.multiply(data[positioner], direction[0])
                data[detector] = np.multiply(data[detector], direction[1])
                if normalize:
                    data[detector] = data[detector] / data[monitor]
                if log:
                    # Rebound rather than replaced in place: pandas 3 treats
                    # data[detector].replace(inplace=True) as chained
                    # assignment and drops it, which would leave the zeros
                    # for log10 to turn into -inf.
                    data[detector] = data[detector].replace(0, 1)
                    data[detector] = np.log10(data[detector])
                x = data[positioner].to_numpy()
                y = data[detector].to_numpy()
                if deriv:
                    y = np.diff(y) / np.diff(x)
                    x = (x[:-1] + x[1:]) / 2
                if fit:
                    fit_data = fit_peak(x, y, model=model)
                    text1 = f"{fit_data.params['center'].value:.3f}"
                    text2 = f"{fit_data.params['fwhm'].value:.3f}"
                if deriv and fit:
                    ax.errorbar(
                        data[positioner],
                        data[detector],
                        color=(f"C{index}"),
                        marker="o",
                        linewidth=2,
                        markersize=8,
                        label=(f"#{scan}"),
                    )
                    ax2.plot(
                        fit_data.userkws["x"],
                        fit_data.best_fit,
                        color="black",
                        linewidth=2,
                    )
                    ax2.plot(
                        x,
                        y,
                        color=("#{:06x}".format(rng.integers(0, 16777215))),
                        marker="o",
                        linewidth=2,
                        markersize=8,
                        label=(f"#{scan}_deriv [{text1}, {text2}]"),
                    )
                elif fit:
                    ax.errorbar(
                        data[positioner],
                        data[detector],
                        color=(f"C{index}"),
                        marker="o",
                        linewidth=2,
                        markersize=8,
                        label=(f"#{scan} [{text1}, {text2}]"),
                    )
                    ax.plot(
                        fit_data.userkws["x"],
                        fit_data.best_fit,
                        color="black",
                        linewidth=2,
                    )
                elif deriv:
                    ax.errorbar(
                        data[positioner],
                        data[detector],
                        color=(f"C{index}"),
                        marker="o",
                        linewidth=2,
                        markersize=8,
                        label=(f"#{scan}"),
                    )
                    ax2.plot(
                        x,
                        y,
                        color=("#{:06x}".format(rng.integers(0, 16777215))),
                        marker="o",
                        linewidth=2,
                        markersize=8,
                        label=(f"#{scan}_deriv"),
                    )

                else:
                    ax.errorbar(
                        data[positioner],
                        data[detector],
                        color=(f"C{index}"),
                        marker="o",
                        linewidth=2,
                        markersize=8,
                        label=(f"#{scan}"),
                    )
                index += 1
    else:
        raise ValueError(f"expected list got '{scan_series}'")

    ax.set_xlabel(positioner)
    ax.set_ylabel(detector)
    ax.legend(loc=0)
    if deriv:
        ax2.legend(loc=4)
    plt.show(block=False)


def dbplot(
    scan,
    source=None,
    positioner=None,
    detector=None,
    monitor=None,
    normalize=False,
    fit=False,
    deriv=False,
    direction=[1, 1],
    **kwargs,
):
    """
    Plot and fit data.

    Parameters
    ----------
    scan_series : int, list
        single scan
        or list [start, stop, step, start2, stop2, step2, ... ,startn, stopn, stepn]
    source : databroker database, name of the spec file, or 'csv'
        Note that applicable kwargs depend on this selection.
    positioner : string, optional
        Name of the positioner, this needs to be the same as defined in
        Bluesky or SPEC. If None is passed, it defauts to '4C Theta' motor.
    detector : string, optional
        Detector to be read from this scan, again it needs to be the same name
        as in Bluesky. If None is passed, it defaults to the APD detector.
    monitor : string, optional
        Name of the monitor detector. If None is passed, it defaults to the ion
        chamber 3.
    normalize : boolean, optional
        Normalization to selected/default monitor on/off
    deriv : boolean, optional
        calculated derivative
    fit : boolean, optional
        Fitting of peak using model on/off. In case of deriv=True, derivative is fitted
    direction : list, int
        multiply axes for inversion: [1,-1] inverts y-axis
    kwargs :
        model : string, optional
            - fit model: Gaussian, Lorentzian, PseudoVoigt
        `source` argument:
            - csv -> possible kwargs: folder, name_format.
            - spec -> possible kwargs: folder.
            - databroker -> possible kwargs: stream, query, use_db_v1.

    Returns
    -------
    matplotlib.axes.Axes
        Axes object holding the plot.
    """

    if isinstance(scan, int):
        scan_series = [scan, scan, 1]
    elif isinstance(scan, list):
        scan_series = scan
    else:
        raise ValueError(f"expected int or list got '{scan}'")
    plot_data(
        scan_series=scan_series,
        source=source,
        positioner=positioner,
        detector=detector,
        monitor=monitor,
        fit=fit,
        normalize=normalize,
        deriv=deriv,
        direction=direction,
        **kwargs,
    )
