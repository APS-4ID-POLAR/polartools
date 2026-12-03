# Copyright (c) 2021, UChicago Argonne, LLC.
# See LICENSE file for details.

import pytest
from polartools import absorption
import numpy as np
from numpy import allclose
from os.path import join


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
    with pytest.warns(UserWarning, match="last 2 point"):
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
    assert allclose(error[1], np.std([2.0, 4.0, 6.0]) / np.sqrt(3))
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
