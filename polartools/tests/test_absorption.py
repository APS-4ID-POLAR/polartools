# Copyright (c) 2021, UChicago Argonne, LLC.
# See LICENSE file for details.

from polartools import absorption
import numpy as np
from numpy import allclose
from os.path import join
import warnings

import pytest


def test_load_multi_xas():
    path = join("polartools", "tests", "data_for_test")
    scans = [28, 29, 30, 31, 32]
    _, xas, _ = absorption.load_multi_xas(
        scans, "absorption.dat", detector="IC4", monitor="IC3", folder=path
    )
    assert allclose(xas.mean(), -7.64847338574727)


def test_load_multi_xas_skips_non_finite(monkeypatch):
    # A point that is NaN in one scan is averaged over the others.
    energy = np.linspace(7.0, 7.1, 5)
    scans = {
        1: np.array([1.0, np.nan, 3.0, 4.0, 5.0]),
        2: np.array([3.0, 4.0, 5.0, 6.0, 7.0]),
    }
    monkeypatch.setattr(
        absorption,
        "load_absorption",
        lambda scan, *args, **kwargs: (energy, scans[scan]),
    )
    _, xas, xas_std = absorption.load_multi_xas([1, 2], "fake.dat")
    assert allclose(xas, [2.0, 4.0, 4.0, 5.0, 6.0])
    assert np.isnan(xas_std[1])


def test_load_multi_single_scan_error_is_nan(monkeypatch):
    # One scan has no spread to estimate an error from; 0 would read as a
    # perfectly known point.
    energy = np.linspace(7.0, 7.1, 3)
    xanes, xmcd = np.array([1.0, 2.0, 3.0]), np.array([0.1, 0.2, 0.3])
    monkeypatch.setattr(
        absorption,
        "load_dichro",
        lambda scan, *args, **kwargs: (energy, xanes, xmcd),
    )
    _, x, z, x_err, z_err = absorption.load_multi_dichro([1], "fake.dat")
    assert allclose(x, xanes) and allclose(z, xmcd)
    assert np.isnan(x_err).all() and np.isnan(z_err).all()


def test_load_dichro_drops_incomplete_cycle(monkeypatch):
    # An aborted scan: two full +--+ cycles and 2 points of a third.
    x = np.repeat([7.0, 7.1, 7.2], 4)[:10]
    y = np.array([1.0, 2.0, 2.0, 1.0, 3.0, 5.0, 5.0, 3.0, 9.0, 9.0])
    monkeypatch.setattr(
        absorption, "load_absorption", lambda *args, **kwargs: (x, y)
    )
    energy, xanes, xmcd = absorption.load_dichro(1, "csv")
    assert allclose(energy, [7.0, 7.1])
    assert allclose(xanes, [1.5, 4.0])
    assert allclose(xmcd, [-1.0, -2.0])


def test_load_multi_empty_scan_list():
    with pytest.raises(ValueError, match="No scans"):
        absorption.load_multi_xas([], "fake.dat")


def test_load_multi_dichro():
    path = join("polartools", "tests", "data_for_test")
    scans = [39, 40, 41]
    _, _, xmcd, _, _ = absorption.load_multi_dichro(
        scans, "absorption.dat", detector="IC4", monitor="IC3", folder=path
    )
    assert allclose(xmcd.mean(), -0.09862229544158153)


def test_load_multi_lockin():
    path = join("polartools", "tests", "data_for_test")
    scans = [102, 103, 104]
    _, _, xmcd, _, _ = absorption.load_multi_lockin(
        scans, "absorption.dat", folder=path
    )
    assert allclose(xmcd.mean(), -2935.7871485943774)


def test_mean_over_scans_skips_non_finite():
    # A zero monitor reading gives NaN (log(0/0)) or inf (x/0) in one scan;
    # that scan is left out at that point only.
    values = np.array(
        [
            [np.nan, 2.0, 3.0, np.nan],
            [np.inf, 4.0, 5.0, np.nan],
            [1.0, 6.0, 7.0, np.nan],
        ]
    )
    mean, error = absorption._mean_over_scans(values)
    assert allclose(mean[:3], [1.0, 4.0, 5.0])
    assert allclose(error[1], np.std([2.0, 4.0, 6.0], ddof=1) / np.sqrt(3))
    # One finite scan gives no spread to estimate an error from.
    assert np.isnan(error[0])
    assert np.isnan(mean[3]) and np.isnan(error[3])


def test_load_absorption():
    # Meant to test loading bluesky vs. SPEC generated spec_file.
    path = join("polartools", "tests", "data_for_test")

    _, xas = absorption.load_absorption(
        44,
        "bluesky_spec.dat",
        positioner="fourc_h",
        detector="Ion Ch 5",
        monitor="Ion Ch 4",
        folder=path,
    )
    assert allclose(xas.mean(), 0.7141861035115614)

    _, xas = absorption.load_absorption(18, "absorption.dat", folder=path)
    assert allclose(xas.mean(), 0.7581461103557833)


def test_normalization():
    path = join("polartools", "tests", "data_for_test")
    scans = [28, 29, 30, 31, 32]
    energy, xas, _ = absorption.load_multi_xas(
        scans, "absorption.dat", detector="IC5", monitor="IC4", folder=path
    )
    result = absorption.normalize_absorption(
        energy * 1000.0, xas, pre_range=[-30, -20], post_range=[25, None]
    )

    assert allclose(result["e0"], 7244.49)
    assert allclose(result["flat"].mean(), 0.9401761497318735)
    assert allclose(result["edge_step"], 0.09597937635663531)


def test_fluo():
    path = join("polartools", "tests", "data_for_test")
    scans = [199, 200]
    energy, xas, _, _, _ = absorption.load_multi_dichro(
        scans,
        "fluorescence.dat",
        detector="xspRoi1totc",
        monitor="IC3",
        folder=path,
        transmission=False,
    )

    result = absorption.normalize_absorption(
        energy * 1000.0,
        xas,
        pre_range=[-30, -20],
        pre_order=0,
        post_range=[15, None],
        post_order=1,
    )

    norm_corr = absorption.fluo_corr(
        result["norm"], "EuFe2As2", "Eu", "L3", "La", 10, 80
    )

    assert allclose(norm_corr.mean(), 0.7611857565650514)
    assert allclose(norm_corr.max(), 2.6009413580639853)


def test_process_xmcd():
    path = join("polartools", "tests", "data_for_test")
    scans = [39, 40, 41]
    load_parameters = dict(detector="IC4", monitor="IC3", folder=path)
    normalization_parameters = dict(
        pre_range=[-30, -10],
        pre_order=0,
        post_range=[10, 30],
        post_order=0,
    )
    plus, minus = absorption.process_xmcd(
        scans,
        scans,
        "absorption.dat",
        xmcd_kind="dichro",
        load_parameters=load_parameters,
        normalization_parameters=normalization_parameters,
    )

    assert allclose(plus["xmcd"].mean(), 3.6117537051437343)
    assert list(minus.keys()) == [
        "energy",
        "mu",
        "preedge",
        "pre1",
        "pre2",
        "pre_order",
        "nvict",
        "e0",
        "precoefs",
        "energy_unit",
        "postedge",
        "postcoefs",
        "post1",
        "post2",
        "post_order",
        "norm",
        "edge_step",
        "flat",
        "flat1",
        "flat2",
        "flat_order",
        "flatcoefs",
        "flat_function",
        "xmcd",
    ]


def test_process_xmcd_independent_normalization():
    path = join("polartools", "tests", "data_for_test")
    scans = [39, 40, 41]
    load_parameters = dict(detector="IC4", monitor="IC3", folder=path)
    plus_params = dict(
        pre_range=[-30, -10],
        pre_order=0,
        post_range=[10, 30],
        post_order=0,
    )
    minus_params = dict(
        pre_range=[-25, -5],
        pre_order=1,
        post_range=[15, 35],
        post_order=1,
    )

    # Reference run with shared parameters.
    shared_plus, shared_minus = absorption.process_xmcd(
        scans,
        scans,
        "absorption.dat",
        xmcd_kind="dichro",
        load_parameters=load_parameters,
        normalization_parameters=plus_params,
    )

    # Independent run: same plus_params, different minus_params.
    plus, minus = absorption.process_xmcd(
        scans,
        scans,
        "absorption.dat",
        xmcd_kind="dichro",
        load_parameters=load_parameters,
        normalization_parameters=plus_params,
        normalization_parameters_minus=minus_params,
    )

    # Plus side is unchanged from the shared run.
    assert allclose(plus["edge_step"], shared_plus["edge_step"])
    # Minus side differs because it used minus_params.
    assert not allclose(minus["edge_step"], shared_minus["edge_step"])


def test_plot_xmcd():
    path = join("polartools", "tests", "data_for_test")
    scans = [39, 40, 41]
    load_parameters = dict(detector="IC4", monitor="IC3", folder=path)
    normalization_parameters = dict(
        pre_range=[-30, -10],
        pre_order=0,
        post_range=[10, 30],
        post_order=0,
    )
    plus, minus = absorption.process_xmcd(
        scans,
        scans,
        "absorption.dat",
        xmcd_kind="dichro",
        load_parameters=load_parameters,
        normalization_parameters=normalization_parameters,
    )

    _, axs = absorption.plot_xmcd(plus, minus)
    assert len(axs) == 6


def test_save_xmcd():
    path = join("polartools", "tests", "data_for_test")
    scans = [39, 40, 41]
    load_parameters = dict(detector="IC4", monitor="IC3", folder=path)
    normalization_parameters = dict(
        pre_range=[-30, -10],
        pre_order=0,
        post_range=[10, 30],
        post_order=0,
    )
    plus, minus = absorption.process_xmcd(
        scans,
        scans,
        "absorption.dat",
        xmcd_kind="dichro",
        load_parameters=load_parameters,
        normalization_parameters=normalization_parameters,
    )
    absorption.save_xmcd(plus, minus, "xmcd_save_test.dat")


def test_save_xas():
    path = join("polartools", "tests", "data_for_test")
    scans = [28, 29, 30, 31, 32]
    energy, xas, _ = absorption.load_multi_xas(
        scans, "absorption.dat", detector="IC5", monitor="IC4", folder=path
    )
    result = absorption.normalize_absorption(
        energy * 1000.0, xas, pre_range=[-30, -20], post_range=[25, None]
    )
    absorption.save_xas(result, "xanes_save_test.dat")

    with open("xanes_save_test.dat") as f:
        content = f.read()

    assert "# e0:" in content
    assert "# edge_step:" in content
    assert "# pre_range:" in content
    assert "# pre_order:" in content
    assert "# nvict:" in content
    assert "# post_range:" in content
    assert "# post_order:" in content
    assert "# Energy\tXANES\tNormalized\tFlattened" in content


def test_save_xas_without_norm_params():
    # Hand-built dict lacking normalization parameters shouldn't error, and
    # shouldn't get a parameter block.
    result = {
        "energy": [1, 2, 3],
        "mu": [0.1, 0.2, 0.3],
        "norm": [0.1, 0.2, 0.3],
        "flat": [0.1, 0.2, 0.3],
    }
    absorption.save_xas(result, "xanes_save_test_minimal.dat")

    with open("xanes_save_test_minimal.dat") as f:
        content = f.read()

    assert "e0:" not in content
    assert "# Energy\tXANES\tNormalized\tFlattened" in content


def test_drop_nonfinite_drops_and_sorts():
    x = np.array([3.0, 1.0, np.nan, 2.0, 4.0])
    y = np.array([30.0, 10.0, 0.0, np.inf, 40.0])
    z = np.array([-3.0, -1.0, 0.0, -2.0, -4.0])
    x, y, z, dropped = absorption.drop_nonfinite(x, y, z)
    assert dropped == 2
    np.testing.assert_array_equal(x, [1, 3, 4])
    np.testing.assert_array_equal(y, [10, 30, 40])
    np.testing.assert_array_equal(z, [-1, -3, -4])


def _edge(energy, step=2.0):
    # A smooth step at 7000 eV on a flat background, and a dip for an XMCD.
    mu = 0.5 + step / (1 + np.exp(-(energy - 7000.0) / 2.0))
    xmcd = -0.1 * np.exp(-0.5 * ((energy - 7005.0) / 3.0) ** 2)
    return mu, xmcd


NORM = dict(pre_range=[-40, -20], post_range=[20, 40], pre_order=0)


def test_normalize_xmcd_divides_by_edge_step_and_factor():
    energy = np.linspace(6950, 7050, 201)
    mu, xmcd = _edge(energy)
    result = absorption.normalize_xmcd(
        energy[::-1], mu[::-1], xmcd[::-1], factor=4.0, **NORM
    )
    # Sorted with the energy, then divided by the fitted edge step.
    np.testing.assert_allclose(result["edge_step"], 2.0, rtol=1e-3)
    np.testing.assert_allclose(result["xmcd"], xmcd / result["edge_step"] / 4)


def _side(energy, norm, xmcd):
    return {"energy": energy, "norm": norm, "xmcd": xmcd}


def test_xmcd_average_on_a_shared_grid():
    e = np.array([1.0, 2.0, 3.0])
    plus = _side(e, np.array([1.0, 1.0, 1.0]), np.array([2.0, 4.0, 6.0]))
    minus = _side(e, np.array([3.0, 3.0, 3.0]), np.array([-2.0, -4.0, -5.0]))
    out = absorption.xmcd_average(plus, minus)
    np.testing.assert_array_equal(out["energy"], e)
    np.testing.assert_array_equal(out["xanes"], [2, 2, 2])
    np.testing.assert_array_equal(out["xmcd"], [2, 4, 5.5])
    np.testing.assert_array_equal(out["artifact"], [0, 0, 0.5])


def test_xmcd_average_interpolates_minus_onto_plus():
    plus = _side(np.array([1.0, 2.0, 3.0, 4.0]), np.ones(4), np.zeros(4))
    # minus on a shifted, coarser grid: linear, so interpolation is exact.
    em = np.array([1.5, 2.5, 3.5])
    minus = _side(em, 2 * em, -em)
    out = absorption.xmcd_average(plus, minus)
    np.testing.assert_allclose(out["xanes"], [np.nan, 2.5, 3.5, np.nan])
    np.testing.assert_allclose(out["xmcd"], [np.nan, 1.0, 1.5, np.nan])
    np.testing.assert_allclose(out["artifact"], [np.nan, -1.0, -1.5, np.nan])


def test_save_xmcd_with_different_grids(tmp_path):
    plus = _side(np.array([1.0, 2.0, 3.0]), np.ones(3), np.full(3, 2.0))
    minus = _side(np.array([1.5, 2.5]), np.full(2, 3.0), np.full(2, -2.0))
    path = tmp_path / "xmcd.dat"
    absorption.save_xmcd(plus, minus, path)
    data = np.loadtxt(path)
    assert data.shape == (3, 4)
    np.testing.assert_array_equal(data[:, 0], [1, 2, 3])
    np.testing.assert_allclose(data[1], [2.0, 2.0, 2.0, 0.0])
    assert np.isnan(data[0, 1:]).all() and np.isnan(data[2, 1:]).all()


def test_process_xmcd_lockin_factor():
    path = join("polartools", "tests", "data_for_test")
    scans = [102, 103, 104]
    kwargs = dict(
        xmcd_kind="lockin",
        load_parameters=dict(folder=path),
        normalization_parameters=dict(pre_order=0),
    )
    with pytest.warns(UserWarning, match="lockin_factor=87"):
        plus, minus = absorption.process_xmcd(
            scans, scans, "absorption.dat", **kwargs
        )
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # passed explicitly: no warning
        raw, _ = absorption.process_xmcd(
            scans, scans, "absorption.dat", lockin_factor=1.0, **kwargs
        )
    # The default divides lock-in XMCD by 87, as the XMCD GUI does.
    np.testing.assert_allclose(plus["xmcd"] * 87, raw["xmcd"])


def _dichro_master(make_master, name, rows):
    """A +--+ dichro scan: I0 constant, I1 lower at the + retarder setting."""
    pr = np.tile([19.6, 10.2, 10.2, 19.6], rows // 4 + 1)[:rows]
    plus = pr > 15
    return make_master(
        name,
        primary={
            "energy": np.repeat(np.arange(rows // 4 + 1) * 0.001 + 7.0, 4)[
                :rows
            ],
            "pr2_pzt_localdc": pr,
            "hI0": np.full(rows, 1000.0),
            "hI1": np.where(plus, 100.0, 110.0),
        },
        metadata={"hints": {"detectors": ["hI1"], "monitor": "hI0"}},
    )


def test_load_dichro_hdf5_defaults_come_from_hints(make_master):
    path = _dichro_master(make_master, "scan_000065_master.hdf", 8)
    x, xas, xmcd = absorption.load_dichro(65, "hdf5", folder=str(path.parent))
    assert x.size == 2
    assert allclose(xmcd, np.log(1000 / 100) - np.log(1000 / 110))


def test_load_absorption_hdf5_skips_a_dead_hinted_detector(make_master):
    # The hint names a recorded but dead channel; the viewer opens on the
    # live gI1 instead, and so must the library.
    path = make_master(
        "scan_000067_master.hdf",
        primary={
            "energy": [7.0, 7.001, 7.002],
            "deadDet": [0.0, 0.0, 0.0],
            "gI1": [100.0, 90.0, 80.0],
            "hI0": [1000.0, 1000.0, 1000.0],
        },
        metadata={"hints": {"detectors": ["deadDet"], "monitor": "hI0"}},
    )
    x, mu = absorption.load_absorption(67, "hdf5", folder=str(path.parent))
    assert allclose(mu, np.log(1000 / np.array([100.0, 90.0, 80.0])))


def test_load_dichro_drops_a_stopped_quadruplet(make_master):
    path = _dichro_master(make_master, "scan_000066_master.hdf", 10)
    x, _, xmcd = absorption.load_dichro(66, "hdf5", folder=str(path.parent))
    assert x.size == xmcd.size == 2


def test_load_absorption_shares_the_viewer_formula():
    from polartools.scan_analysis import absorption as masked, raw_absorption

    det, mon = np.array([1.0, 0.0, 2.0]), np.array([2.0, 1.0, 0.0])
    with np.errstate(divide="ignore"):
        raw = raw_absorption(det, mon, True)
    assert np.isposinf(raw[1]) and np.isneginf(raw[2])
    assert np.isnan(masked(det, mon, True)[1:]).all()
