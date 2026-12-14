# Copyright (c) 2024, UChicago Argonne, LLC.
# See LICENSE file for details.

import numpy as np
import pytest
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from os.path import join  # noqa: E402
from polartools.diffraction import (  # noqa: E402
    Model,
    fit_peak,
    get_type,
    fit_series,
    load_mesh,
    load_series,
    plot_fit,
    plot_data,
)

PATH = join("polartools", "tests", "data_for_test")
SPEC_FILE = "pressure_calibration.dat"

# Scan 419 in pressure_calibration.dat is an ascan on "4C Two Theta"
SCAN = 419
POSITIONER = "4C Two Theta"
DETECTOR = "CyberMag"
MONITOR = "IC3"
# CyberMag spans 49..879 over scan 419, which is what lets the scale= tests
# below clamp at both ends and still leave the open end untouched.
DETECTOR_MIN = 49.0
DETECTOR_MAX = 879.0

# Iaps is identically zero across scan 419, and that is the point: log=True
# has to turn those zeros into 1 before log10 sees them. The unfixed code
# wrote the replacement through `replace(0, 1, inplace=True)`, which pandas 3
# treats as chained assignment and discards, leaving log10 to produce -inf.
ZERO_DETECTOR = "Iaps"

# Scan 12 is a mesh over cryoz/cryox -- the only two-motor plan in this file.
MESH_SCAN = 12


def _make_gaussian(center=0.0, sigma=1.0, amplitude=100.0, n=100):
    rng = np.random.default_rng(42)
    x = np.linspace(center - 5 * sigma, center + 5 * sigma, n)
    y = amplitude * np.exp(-0.5 * ((x - center) / sigma) ** 2)
    y += rng.normal(0, amplitude * 0.01, n)  # 1% noise
    return x, y


# ---------------------------------------------------------------------------
# fit_peak
# ---------------------------------------------------------------------------


def test_fit_peak_gaussian():
    x, y = _make_gaussian()
    result = fit_peak(x, y, model=Model.Gaussian)
    assert result.success
    assert abs(result.best_values["center"]) < 0.3


def test_fit_peak_lorentzian():
    x, y = _make_gaussian()
    result = fit_peak(x, y, model=Model.Lorentzian)
    assert result.success
    assert abs(result.best_values["center"]) < 0.3


def test_fit_peak_pseudovoigt():
    x, y = _make_gaussian()
    result = fit_peak(x, y, model=Model.PseudoVoigt)
    assert result.success
    assert abs(result.best_values["center"]) < 0.3


def test_fit_peak_default_is_lmfit_guess_unchanged():
    # The default path is the one fit_peak always had: lmfit's own guess,
    # amplitude and sigma held non-negative, a plain sum of two models.
    import lmfit

    x, y = _make_gaussian()
    mod = lmfit.models.GaussianModel() + lmfit.models.LinearModel()
    pars = lmfit.models.LinearModel().make_params(intercept=y.min(), slope=0)
    pars += lmfit.models.GaussianModel().guess(y, x=x)
    pars["sigma"].set(min=0)
    pars["amplitude"].set(min=0)
    reference = mod.fit(y, pars, x=x)
    result = fit_peak(x, y)
    assert result.best_values == reference.best_values
    assert result.params["amplitude"].min == 0
    # Lists work too now, not just arrays.
    listed = fit_peak(list(x), list(y))
    assert listed.best_values == pytest.approx(reference.best_values)


def test_fit_peak_masks_nan():
    x, y = _make_gaussian()
    clean = fit_peak(x, y).best_values
    y = y.copy()
    y[::7] = np.nan
    result = fit_peak(x, y)
    assert result.success
    assert result.best_values["center"] == pytest.approx(
        clean["center"], abs=0.05
    )


def test_fit_peak_signed_fits_a_dip():
    x, y = _make_gaussian()
    dip = 500.0 - y
    unsigned = fit_peak(x, dip)
    assert unsigned.params["height"].value >= 0  # cannot go negative
    result = fit_peak(x, dip, signed=True)
    assert result.success
    assert result.params["height"].value == pytest.approx(-100, rel=0.03)
    assert result.params["amplitude"].value < 0
    assert result.params["center"].value == pytest.approx(0, abs=0.05)
    assert result.params["fwhm"].value == pytest.approx(2.3548, rel=0.03)
    for name in ("center", "fwhm", "height", "amplitude"):
        assert 0 < result.params[name].stderr < 1


def test_fit_peak_fwhm_and_fraction_keywords():
    x, y = _make_gaussian()
    seeded = fit_peak(x, y, model=Model.PseudoVoigt, fwhm=2.0, fraction=0.0)
    assert seeded.params["fraction"].value == 0
    assert not seeded.params["fraction"].vary
    assert seeded.params["fwhm"].value == pytest.approx(2.3548, rel=0.03)
    signed = fit_peak(x, y, model=Model.PseudoVoigt, signed=True)
    assert 0 <= signed.params["fraction"].value < 0.1  # it is a Gaussian


def test_fit_peak_lorentzian2():
    # Squared Lorentzian of height 50, FWHM 1.5 at 0.2, on a line.
    x = np.linspace(-6, 6, 241)
    sigma = 1.5 / (2 * np.sqrt(np.sqrt(2) - 1))
    y = 50 / (1 + ((x - 0.2) / sigma) ** 2) ** 2 + 3 + 0.1 * x
    y += np.random.default_rng(3).normal(0, 0.2, x.size)
    for signed in (False, True):
        p = fit_peak(x, y, model=Model.Lorentzian2, signed=signed).params
        assert p["center"].value == pytest.approx(0.2, abs=0.01)
        assert p["fwhm"].value == pytest.approx(1.5, rel=0.01)
        assert p["height"].value == pytest.approx(50, rel=0.01)
        # Area is height x FWHM x the shape's own integral.
        area = 50 * 1.5 * np.pi / (4 * np.sqrt(np.sqrt(2) - 1))
        assert p["amplitude"].value == pytest.approx(area, rel=0.02)


def test_lorentzian2_area_is_amplitude():
    from polartools.peak_models import lorentzian2

    x = np.linspace(-2000, 2000, 4000001)
    assert np.trapezoid(lorentzian2(x, 3.0, 0.5, 0.7), x) == pytest.approx(
        3.0, rel=1e-6
    )


def test_fit_peaks_two_peaks_prefixed():
    from polartools.peak_models import fit_peaks

    x = np.linspace(-5, 5, 201)
    y = (
        10 * np.exp(-4 * np.log(2) * ((x + 2) / 1.0) ** 2)
        - 6 * np.exp(-4 * np.log(2) * ((x - 2) / 1.2) ** 2)
        + 1.0
    )
    result = fit_peaks(
        x, y, [(8, -1.5, 1.5), (-4, 1.5, 1.5)], Model.Gaussian, intercept=1
    )
    p = result.params
    assert p["p1_center"].value == pytest.approx(-2, abs=1e-6)
    assert p["p2_center"].value == pytest.approx(2, abs=1e-6)
    assert p["p1_height"].value == pytest.approx(10, abs=1e-6)
    assert p["p2_height"].value == pytest.approx(-6, abs=1e-6)
    assert p["p2_fwhm"].value == pytest.approx(1.2, abs=1e-6)


# ---------------------------------------------------------------------------
# get_type
# ---------------------------------------------------------------------------


def test_get_type_spec():
    info = get_type(SCAN, source=SPEC_FILE, folder=PATH)
    assert isinstance(info, dict)
    assert "plan_name" in info
    assert "scan_no" in info
    assert "motor0" in info


# ---------------------------------------------------------------------------
# fit_series
# ---------------------------------------------------------------------------


def test_fit_series_spec_single_scan():
    result = fit_series(
        [SCAN, SCAN, 1],
        source=SPEC_FILE,
        positioner=POSITIONER,
        detector=DETECTOR,
        folder=PATH,
    )
    assert result.shape == (1, 9)
    assert list(result.columns) == [
        "Scan #",
        "Index",
        "Std Index",
        "Intensity",
        "Std I",
        "Position",
        "Std P",
        "Width",
        "Std W",
    ]
    assert result["Position"].iloc[0] > 0  # 2-theta must be positive


def test_fit_series_spec_normalized():
    result = fit_series(
        [SCAN, SCAN, 1],
        source=SPEC_FILE,
        positioner=POSITIONER,
        detector=DETECTOR,
        monitor=MONITOR,
        normalize=True,
        folder=PATH,
    )
    assert result.shape == (1, 9)
    assert result["Intensity"].iloc[0] > 0


def test_fit_series_invalid_length():
    with pytest.raises(ValueError, match="expected 3"):
        fit_series(
            [SCAN, SCAN],  # not a multiple of 3
            source=SPEC_FILE,
            folder=PATH,
        )


# ---------------------------------------------------------------------------
# load_series
# ---------------------------------------------------------------------------


def test_load_series_spec():
    datax, _, dataz, det, pos = load_series(
        [SCAN, SCAN, 1],
        source=SPEC_FILE,
        positioner=POSITIONER,
        detector=DETECTOR,
        folder=PATH,
    )
    assert len(datax) == 1
    assert len(dataz) == 1
    assert len(dataz[0]) > 0
    assert det == DETECTOR
    assert pos == POSITIONER


def test_load_series_normalize():
    _, _, dataz, _, _ = load_series(
        [SCAN, SCAN, 1],
        source=SPEC_FILE,
        positioner=POSITIONER,
        detector=DETECTOR,
        monitor=MONITOR,
        normalize=True,
        folder=PATH,
    )
    assert len(dataz) == 1
    assert dataz[0].max() < dataz[0].max() + 1  # finite values


def test_load_series_log_replaces_zeros():
    _, _, dataz, _, _ = load_series(
        [SCAN, SCAN, 1],
        source=SPEC_FILE,
        positioner=POSITIONER,
        detector=ZERO_DETECTOR,
        log=True,
        folder=PATH,
    )
    values = np.asarray(dataz[0], dtype=float)
    assert np.isfinite(values).all()
    assert (values == 0.0).all()  # log10(1), not log10(0)


def test_load_series_scale_two_sided():
    _, _, dataz, _, _ = load_series(
        [SCAN, SCAN, 1],
        source=SPEC_FILE,
        positioner=POSITIONER,
        detector=DETECTOR,
        scale=(100, 500),
        folder=PATH,
    )
    values = np.asarray(dataz[0], dtype=float)
    assert values.min() == 100.0
    assert values.max() == 500.0


def test_load_series_scale_one_sided():
    # A single-element scale clamps from above only, so the minimum has to
    # come through untouched.
    _, _, dataz, _, _ = load_series(
        [SCAN, SCAN, 1],
        source=SPEC_FILE,
        positioner=POSITIONER,
        detector=DETECTOR,
        scale=(500,),
        folder=PATH,
    )
    values = np.asarray(dataz[0], dtype=float)
    assert values.max() == 500.0
    assert values.min() == DETECTOR_MIN


def test_load_series_invalid_length():
    # load_series checks length after the initial nbp loop, so use length 4
    # (which completes the loop before hitting the check), not length 2
    with pytest.raises(ValueError, match="expected 3"):
        load_series(
            [SCAN, SCAN, SCAN, SCAN],
            source=SPEC_FILE,
            positioner=POSITIONER,
            detector=DETECTOR,
            folder=PATH,
        )


# ---------------------------------------------------------------------------
# plot_fit (wraps fit_series + matplotlib)
# ---------------------------------------------------------------------------


def test_plot_fit_spec():
    result = plot_fit(
        [SCAN, SCAN, 1],
        source=SPEC_FILE,
        positioner=POSITIONER,
        detector=DETECTOR,
        folder=PATH,
    )
    assert result.shape == (1, 9)
    plt.close("all")


# ---------------------------------------------------------------------------
# plot_data
# ---------------------------------------------------------------------------


def test_plot_data_spec():
    # plot_data returns None; just verify it runs without error
    plot_data(
        [SCAN, SCAN, 1],
        source=SPEC_FILE,
        positioner=POSITIONER,
        detector=DETECTOR,
        folder=PATH,
    )
    plt.close("all")


def test_plot_data_log_replaces_zeros():
    plot_data(
        [SCAN, SCAN, 1],
        source=SPEC_FILE,
        positioner=POSITIONER,
        detector=ZERO_DETECTOR,
        log=True,
        folder=PATH,
    )
    lines = [line for ax in plt.gcf().axes for line in ax.get_lines()]
    assert lines
    for line in lines:
        y = np.asarray(line.get_ydata(), dtype=float)
        assert np.isfinite(y).all()
    plt.close("all")


@pytest.fixture
def nan_in_detector(monkeypatch):
    # A hole in the data, as a zero monitor or a repeated position leaves.
    from polartools import diffraction

    real = diffraction.load_table

    def load_table(*args, **kwargs):
        table = real(*args, **kwargs)
        table.loc[table.index[len(table) // 3], DETECTOR] = np.nan
        return table

    monkeypatch.setattr(diffraction, "load_table", load_table)


def test_fit_series_output_plots_a_fit_with_nan(nan_in_detector):
    result = fit_series(
        [SCAN, SCAN, 1],
        source=SPEC_FILE,
        positioner=POSITIONER,
        detector=DETECTOR,
        output=True,
        folder=PATH,
    )
    assert np.isfinite(result["Position"].iloc[0])
    plt.close("all")


def test_plot_data_fit_with_nan(nan_in_detector):
    plot_data(
        [SCAN, SCAN, 1],
        source=SPEC_FILE,
        positioner=POSITIONER,
        detector=DETECTOR,
        fit=True,
        folder=PATH,
    )
    plt.close("all")


def test_plot_data_invalid_length():
    with pytest.raises(ValueError):
        plot_data(
            [SCAN, SCAN],  # not a multiple of 3
            source=SPEC_FILE,
            folder=PATH,
        )


# ---------------------------------------------------------------------------
# load_mesh
# ---------------------------------------------------------------------------


def test_load_mesh_spec():
    # Scan 12 was aborted after 23 of its 30x30 points, so this exercises
    # the partial-mesh path: one y row, 23 x columns. zi is (y, x)-ordered.
    scan_range = get_type(MESH_SCAN, source=SPEC_FILE, folder=PATH)
    assert scan_range["plan_name"] == "mesh"
    xi, yi, zi, x_label, y_label, z_label = load_mesh(
        MESH_SCAN,
        scan_range,
        source=SPEC_FILE,
        folder=PATH,
    )
    assert xi.size > 0
    assert yi.size > 0
    assert zi.shape == (yi.size, xi.size)
    assert (x_label, y_label, z_label) == ("Cryo Z", "Cryo X", "IC4")


def test_load_mesh_log_replaces_zeros():
    scan_range = get_type(MESH_SCAN, source=SPEC_FILE, folder=PATH)
    _, _, zi, _, _, _ = load_mesh(
        MESH_SCAN,
        scan_range,
        source=SPEC_FILE,
        log=True,
        detector=ZERO_DETECTOR,
        folder=PATH,
    )
    measured = np.asarray(zi, dtype=float)
    measured = measured[~np.isnan(measured)]  # padding, where mrange trims
    assert measured.size > 0
    assert np.isfinite(measured).all()


# ---------------------------------------------------------------------------
# Synthetic grid scans (no real mesh fixture in the repo)
# ---------------------------------------------------------------------------


def _grid_range(**extra):
    return {
        "plan_name": "grid_scan",
        "motor0": "sx",
        "motor1": "sy",
        "detector": "det",
        "xint": 2,
        "yint": 2,
        "y0": 0.0,
        "y1": 1.0,
        **extra,
    }


def test_load_mesh_averages_a_cell_measured_twice(monkeypatch):
    import pandas as pd
    from polartools import diffraction

    table = pd.DataFrame(
        {
            "sx": [0.0, 0.0, 1.0, 1.0, 1.0],
            "sy": [0.0, 1.0, 0.0, 1.0, 1.0],  # (1, 1) visited twice
            "det": [1.0, 2.0, 3.0, 4.0, 6.0],
        }
    )
    monkeypatch.setattr(diffraction, "load_table", lambda *a, **k: table)
    xi, yi, zi, *_ = load_mesh(1, _grid_range())
    assert zi[1, 1] == 5.0  # mean of 4 and 6, not 10


def test_load_mesh_log_applies_to_the_grid(monkeypatch):
    import pandas as pd
    from polartools import diffraction

    table = pd.DataFrame(
        {"sx": [0.0, 0.0, 1, 1], "sy": [0.0, 1, 0, 1], "det": [1.0, 10, 100, 0]}
    )
    monkeypatch.setattr(diffraction, "load_table", lambda *a, **k: table)
    _, _, zi, *_ = load_mesh(1, _grid_range(), log=True)
    np.testing.assert_allclose(zi, [[0.0, 2.0], [1.0, 0.0]])


def test_load_mesh_full_range_pads_a_stopped_spec_mesh():
    scan_range = get_type(MESH_SCAN, source=SPEC_FILE, folder=PATH)
    xi, yi, zi, *_ = load_mesh(
        MESH_SCAN, scan_range, source=SPEC_FILE, mrange="full", folder=PATH
    )
    assert zi.shape == (yi.size, xi.size)
    assert np.isnan(zi[-1]).all() and np.isfinite(zi[0]).all()
    # Every row the mesh was set to scan, the last one included.
    assert yi.size == int(scan_range["yint"]) + 1
    assert yi[-1] == pytest.approx(float(scan_range["y1"]))


def test_load_dichromesh_keeps_detector_fourth():
    # Added after it, so a positional detector still binds to detector.
    import inspect

    from polartools.diffraction import load_dichromesh

    names = list(inspect.signature(load_dichromesh).parameters)
    assert names[:4] == ["scan", "scan_range", "source", "detector"]


@pytest.mark.parametrize("pr_name", ["pr2_pzt_localdc", "pr2_pzt_localDC"])
def test_load_dichromesh_grid_scan(monkeypatch, pr_name):
    import pandas as pd
    from polartools import diffraction
    from polartools.diffraction import load_dichromesh

    # Two cells, each visited at both retarder settings, readbacks jittered,
    # and the stage readback wandering so the setpoint must be used.
    table = pd.DataFrame(
        {
            "sx": [0.0001, 0.0002, 1.0001, 0.9998, 0.0003],
            "sx_user_setpoint": [0.0, 0.0, 1.0, 1.0, 0.0],
            "sy": [0.0, 0.0, 0.0, 0.0, 0.0],
            pr_name: [10.17, 19.59, 10.18, 19.60, 19.58],
            "det": [1.0, 3.0, 5.0, 7.0, 5.0],
        }
    )
    monkeypatch.setattr(diffraction, "load_table", lambda *a, **k: table)
    xi, yi, zl, zr, x_label, *_ = load_dichromesh(1, _grid_range(yint=1))
    assert x_label == "sx_user_setpoint"
    np.testing.assert_allclose(xi, [0.0, 1.0])
    np.testing.assert_allclose(zl, [[1.0, 5.0]])  # lower retarder setting
    np.testing.assert_allclose(zr, [[4.0, 7.0]])  # (3 + 5) / 2 at x = 0


# ---------------------------------------------------------------------------
# dichro stream series
# ---------------------------------------------------------------------------


def _fake_dichro_catalog(monkeypatch, scans, scan_type="dichro"):
    """Patch load_table/get_type so ``scans`` look like catalog runs.

    ``scans`` maps scan number -> primary DataFrame.
    """
    from polartools import absorption, diffraction

    def load_table(scan, source=None, **kwargs):
        return scans[scan]

    def get_type(scan_id, source=None, **kwargs):
        return {
            "plan_name": "rel_scan",
            "scan_type": scan_type,
            "motor0": "energy",
        }

    monkeypatch.setattr(diffraction, "load_table", load_table)
    monkeypatch.setattr(absorption, "load_table", load_table)
    monkeypatch.setattr(diffraction, "get_type", get_type)
    return object()  # anything that is not a str/SpecDataFile is a catalog


def _dichro_scan(n, offset=0.0):
    """A +--+ dichro scan of n energies: hI1 lower at the + setting."""
    import pandas as pd

    pr = np.tile([19.6, 10.2, 10.2, 19.6], n)
    return pd.DataFrame(
        {
            "energy": np.repeat(np.linspace(0.0, 1.0, n), 4),
            "pr2_pzt_localdc": pr,
            "hI0": np.full(4 * n, 1000.0),
            "hI1": np.where(pr > 15, 100.0, 110.0) * (1 + offset),
            "temp": np.tile([10.0, 12.0], 2 * n) + offset,
        }
    )


def test_load_dichro_series_reduces_primary(monkeypatch):
    from polartools.absorption import load_dichro
    from polartools.diffraction import load_dichro_series

    cat = _fake_dichro_catalog(
        monkeypatch, {1: _dichro_scan(5), 2: _dichro_scan(5, offset=1.0)}
    )
    x, y, xas, xmcd = load_dichro_series([1, 2, 1], source=cat)
    assert x.shape == y.shape == xas.shape == xmcd.shape == (2, 5)
    np.testing.assert_allclose(x[0], np.linspace(0, 1, 5))
    np.testing.assert_allclose(y[:, 0], [0.0, 1.0])
    _, xas2, xmcd2 = load_dichro(2, cat)
    np.testing.assert_allclose(xas[1], xas2)
    np.testing.assert_allclose(xmcd[1], xmcd2)
    assert (xmcd[0] > 0).all()  # ln(I0/I1) is larger where I1 is lower


def test_load_dichro_series_var_series_from_primary(monkeypatch):
    from polartools.diffraction import load_dichro_series

    cat = _fake_dichro_catalog(
        monkeypatch, {1: _dichro_scan(3), 2: _dichro_scan(3, offset=5.0)}
    )
    _, y, _, _ = load_dichro_series([1, 2, 1], source=cat, var_series="temp")
    # primary has four rows per dichro point; they are averaged
    np.testing.assert_allclose(y, [[11.0] * 3, [16.0] * 3])


def test_load_dichro_series_pads_a_short_scan(monkeypatch):
    from polartools.diffraction import load_dichro_series

    short = _dichro_scan(3).iloc[:-2]  # stopped inside its last quadruplet
    cat = _fake_dichro_catalog(monkeypatch, {1: _dichro_scan(5), 2: short})
    x, y, xas, _ = load_dichro_series([1, 2, 1], source=cat, var_series="temp")
    assert xas.shape == (2, 5)
    assert np.isnan(xas[1, 2:]).all() and np.isfinite(xas[1, :2]).all()
    assert np.isfinite(x).all() and np.isfinite(y).all()


def test_load_dichro_series_rejects_a_map(monkeypatch):
    from polartools.diffraction import load_dichro_series

    sweep = _dichro_scan(6)
    # the energy sweep run twice, as a map or a magneto-chiral scan does
    sweep["energy"] = np.repeat(np.tile(np.linspace(0, 1, 3), 2), 4)
    cat = _fake_dichro_catalog(monkeypatch, {1: _dichro_scan(6), 2: sweep})
    with pytest.raises(ValueError, match="Scan 2 is not a 1D scan"):
        load_dichro_series([1, 2, 1], source=cat)


def test_plot_2d_reduces_a_dichro_series_by_default(monkeypatch):
    from polartools.diffraction import plot_2d

    cat = _fake_dichro_catalog(
        monkeypatch, {1: _dichro_scan(5), 2: _dichro_scan(5, offset=1.0)}
    )
    plot_2d([1, 2, 1], source=cat, xcut=[0.5], ycut=[1])
    titles = [a.get_title() for a in plt.gcf().axes if a.get_title()]
    assert titles == ["XAS, #1-2", "XMCD, #1-2"]
    plt.close("all")


def test_plot_2d_plots_primary_unless_hinted_dichro(monkeypatch):
    from polartools.diffraction import plot_2d

    cat = _fake_dichro_catalog(
        monkeypatch,
        {1: _dichro_scan(5), 2: _dichro_scan(5, offset=1.0)},
        scan_type="fixed",
    )
    from polartools import diffraction

    grid = np.arange(6.0).reshape(2, 3)
    monkeypatch.setattr(
        diffraction,
        "load_series",
        lambda **kwargs: (grid, grid, grid, "hI1", "energy"),
    )
    plot_2d([1, 2, 1], source=cat)
    titles = [a.get_title() for a in plt.gcf().axes if a.get_title()]
    assert titles == ["hI1, #1-2"]
    plt.close("all")


def test_get_type_reads_hdf5_hints(make_master):
    path = make_master(
        "scan_000007_master.hdf",
        primary={"energy": [7.0, 7.1]},
        metadata={
            "plan_name": "rel_scan",
            "hints": {
                "dimensions": [[["energy"], "primary"]],
                "detectors": ["hI1"],
                "polarization": "dichro",
            },
        },
    )
    info = get_type(7, source="hdf5", folder=str(path.parent))
    assert info["plan_name"] == "rel_scan"
    assert info["scan_type"] == "dichro"
    assert info["motor0"] == "energy"
    assert info["detector"] == "hI1"


def test_nearest_cut_with_repeated_positions():
    from xarray import DataArray
    from polartools.diffraction import _nearest_cut

    # primary of a dichro scan repeats every x, which sel(method="nearest")
    # cannot index
    x = np.repeat([0.0, 0.5, 1.0], 2)
    data = DataArray(
        np.arange(12.0).reshape(2, 6),
        dims=("y_label", "x_label"),
        coords={"x_label": x, "y_label": [0.0, 1.0]},
    )
    np.testing.assert_allclose(_nearest_cut(data, "x_label", 0.45), [2.0, 8.0])
    np.testing.assert_allclose(
        _nearest_cut(data, "y_label", 0.9), np.arange(6.0, 12.0)
    )
