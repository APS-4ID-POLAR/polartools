# Copyright (c) 2020, UChicago Argonne, LLC.
# See LICENSE file for details.

from pathlib import Path

import numpy as np
import pytest

from polartools import scan_analysis as sa
from polartools.scan_analysis import merge_grids


def grid(x, y, z):
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    return {
        "x_name": "k",
        "y_name": "h",
        "x": x,
        "y": y,
        "z": np.asarray(z, dtype=float),
        "points": int(np.isfinite(z).sum()),
    }


def test_merge_grids_single_is_unchanged():
    one = grid([0, 1], [0, 1], [[1, 2], [3, 4]])
    assert merge_grids([one]) is one


def test_merge_grids_averages_overlapping_row():
    # Rows 0-1 from the first scan, 1-2 from the second; row 1 in both.
    first = grid([0, 1], [0, 1], [[1, 2], [3, 4]])
    second = grid([0, 1], [1, 2], [[5, 6], [7, 8]])
    merged = merge_grids([first, second])
    np.testing.assert_array_equal(merged["y"], [0, 1, 2])
    np.testing.assert_array_equal(merged["z"], [[1, 2], [4, 5], [7, 8]])
    assert merged["averaged"] == 2
    assert merged["scans"] == 2
    assert merged["points"] == 8


def test_merge_grids_keeps_finer_rows():
    coarse = grid([0, 1], [0, 1], [[1, 1], [2, 2]])
    fine = grid([0, 1], [1, 1.5, 2], [[4, 4], [5, 5], [6, 6]])
    merged = merge_grids([coarse, fine])
    np.testing.assert_array_equal(merged["y"], [0, 1, 1.5, 2])
    np.testing.assert_array_equal(merged["z"][:, 0], [1, 3, 5, 6])


def test_merge_grids_joins_levels_a_rounding_apart():
    first = grid([0, 0.5], [0, 0.5], [[1, 1], [1, 1]])
    second = grid([1e-12, 0.5], [0.5 + 1e-12, 1], [[3, 3], [3, 3]])
    merged = merge_grids([first, second])
    assert len(merged["x"]) == 2
    assert len(merged["y"]) == 3
    np.testing.assert_array_equal(merged["z"][1], [2, 2])


def test_merge_grids_ignores_unmeasured_cells():
    first = grid([0, 1], [0, 1], [[1, 2], [3, np.nan]])
    second = grid([0, 1], [1, 2], [[5, 6], [np.nan, np.nan]])
    merged = merge_grids([first, second])
    np.testing.assert_array_equal(merged["z"][1], [4, 6])
    assert merged["averaged"] == 1
    assert np.isnan(merged["z"][2]).all()


# ---------------------------------------------------------------- curve stats


def test_curve_stats_triangle_crossings_and_area():
    x = np.array([0.0, 1, 2, 3, 4])
    y = np.array([0.0, 1, 2, 1, 0])
    s = sa.curve_stats(x, y)
    assert (s["max_y"], s["max_x"], s["min_y"], s["min_x"]) == (2, 2, 0, 0)
    # Half level is 1.0: crossings at x=1 and x=3.
    assert s["center"] == pytest.approx(2.0)
    assert s["fwhm"] == pytest.approx(2.0)
    assert s["area"] == pytest.approx(4.0)
    assert s["net_area"] == pytest.approx(4.0)


def test_curve_stats_net_area_removes_chord():
    x = np.array([0.0, 1, 2])
    y = np.array([1.0, 3, 5])  # a straight line: area 6, nothing above chord
    s = sa.curve_stats(x, y)
    assert s["area"] == pytest.approx(6.0)
    assert s["net_area"] == pytest.approx(0.0)


def test_curve_stats_descending_x_gives_positive_area():
    x = np.array([2.0, 1, 0])
    y = np.array([1.0, 1, 1])
    assert sa.curve_stats(x, y)["area"] == pytest.approx(2.0)


def test_curve_stats_peak_at_end_has_no_width():
    s = sa.curve_stats(np.arange(4.0), np.array([0.0, 1, 2, 3]))
    assert s["center"] is None and s["fwhm"] is None
    assert s["max_x"] == 3


def test_curve_stats_single_point_has_no_area():
    s = sa.curve_stats(np.array([1.0]), np.array([5.0]))
    assert s["max_y"] == 5.0
    assert s["area"] is None and s["net_area"] is None


def test_curve_stats_all_nan_is_blank():
    s = sa.curve_stats(np.array([np.nan, 1.0]), np.array([1.0, np.nan]))
    assert all(value is None for value in s.values())


def test_curve_stats_does_not_sort_callers_x():
    x = np.array([2.0, 1, 0])
    sa.curve_stats(x, np.array([0.0, 1, 0]))
    np.testing.assert_array_equal(x, [2, 1, 0])


def test_curve_stats_repeated_x_has_no_net_area():
    s = sa.curve_stats(np.array([1.0, 1.0]), np.array([1.0, 2.0]))
    assert s["area"] == 0.0
    assert s["net_area"] is None


def test_half_max_crossing_interpolates_and_misses():
    x = np.array([0.0, 1, 2])
    y = np.array([0.0, 4, 0])
    assert sa._half_max_crossing(x, y, 1.0, 1, 0, -1) == pytest.approx(0.25)
    assert sa._half_max_crossing(x, y, 1.0, 1, 2, 1) == pytest.approx(1.75)
    assert sa._half_max_crossing(x, y, 9.0, 1, 0, -1) is None


def test_blank_stats_matches_empty_curve_stats():
    blank = sa._blank_stats()
    assert set(blank) == set(sa.curve_stats(np.arange(3.0), np.arange(3.0)))
    assert all(value is None for value in blank.values())


# ----------------------------------------------------------------- peak shapes


@pytest.mark.parametrize("name", list(sa.PEAK_SHAPES))
def test_peak_shapes_unit_height_and_half_at_half_fwhm(name):
    func, _area = sa.PEAK_SHAPES[name]
    assert func(np.array([3.0]), 3.0, 2.0)[0] == pytest.approx(1.0)
    # +/- fwhm/2 from the centre is half height for every shape.
    half = func(np.array([2.0, 4.0]), 3.0, 2.0)
    np.testing.assert_allclose(half, 0.5)


@pytest.mark.parametrize("name", list(sa.PEAK_SHAPES))
def test_peak_shapes_area_factor_matches_integral(name):
    func, area = sa.PEAK_SHAPES[name]
    x = np.linspace(-200, 200, 400001)
    numeric = np.trapezoid(func(x, 0.0, 1.0), x)
    # Lorentzian tails are cut off by the finite range.
    assert numeric == pytest.approx(area, rel=2e-2)


def test_pseudo_voigt_area_endpoints_and_half():
    assert sa._pseudo_voigt_area(1.0) == pytest.approx(np.pi / 2)
    assert sa._pseudo_voigt_area(0.0) == pytest.approx(
        sa.PEAK_SHAPES["Gauss"][1]
    )
    # The fixed shape is the equal-height blend, whose area is the mean.
    fixed = sa._pseudo_voigt_area(sa.PEAK_MIX_FIXED)
    assert fixed == pytest.approx(sa.PEAK_SHAPES["Pseudo-Voigt"][1])
    assert fixed == pytest.approx((np.pi / 2 + sa.PEAK_SHAPES["Gauss"][1]) / 2)


def test_pseudo_voigt_fixed_is_equal_heights():
    x = np.array([0.7])
    blend = 0.5 * sa._peak_lorentzian(x, 0, 1) + 0.5 * sa._peak_gauss(x, 0, 1)
    np.testing.assert_allclose(sa._peak_pseudo_voigt(x, 0, 1), blend)


@pytest.mark.parametrize("eta", [0.0, 0.3, 0.8, 1.0])
def test_pseudo_voigt_mixed_eta_is_the_area_share(eta):
    # Unit height, and eta of its area Lorentzian -- lmfit's fraction.
    x = np.linspace(-400, 400, 800001)
    mixed = sa._peak_pseudo_voigt_mixed(x, 0, 1, eta)
    assert mixed[x.size // 2] == pytest.approx(1.0)
    area = sa._pseudo_voigt_area(eta)
    lorentz = area * eta / (np.pi / 2) * sa._peak_lorentzian(x, 0, 1)
    assert np.trapezoid(mixed, x) == pytest.approx(area, rel=2e-3)
    assert np.trapezoid(lorentz, x) == pytest.approx(eta * area, rel=2e-3)


def test_peak_mix_only_lists_pseudo_voigt():
    assert list(sa.PEAK_MIX) == ["Pseudo-Voigt"]


# -------------------------------------------------------------------- peak_fit

X = np.linspace(-5, 5, 101)


def noisy(y, sigma=0.01, seed=0):
    return y + np.random.default_rng(seed).normal(0, sigma, y.size)


def test_peak_fit_recovers_gaussian_on_slope():
    y = 10 * sa._peak_gauss(X, 0.4, 1.5) + 2.0 + 0.3 * X
    fit = sa.peak_fit(X, noisy(y), "Gauss")
    assert fit["fit_center"] == pytest.approx(0.4, abs=0.02)
    assert fit["fit_fwhm"] == pytest.approx(1.5, abs=0.03)
    assert fit["fit_height"] == pytest.approx(10, abs=0.1)
    assert fit["fit_slope"] == pytest.approx(0.3, abs=0.01)
    assert fit["fit_offset"] == pytest.approx(2.0, abs=0.05)
    assert fit["fit_r2"] > 0.999
    assert fit["fit_eta"] is None
    expected_area = 10 * 1.5 * np.sqrt(np.pi / (4 * np.log(2)))
    assert fit["fit_area"] == pytest.approx(expected_area, rel=0.02)


@pytest.mark.parametrize("name", ["Lorentzian", "Lorentzian squared"])
def test_peak_fit_recovers_other_shapes(name):
    func, _ = sa.PEAK_SHAPES[name]
    fit = sa.peak_fit(X, noisy(5 * func(X, -0.5, 2.0) + 1.0), name)
    assert fit["fit_center"] == pytest.approx(-0.5, abs=0.02)
    assert fit["fit_fwhm"] == pytest.approx(2.0, abs=0.05)
    assert fit["fit_height"] == pytest.approx(5, abs=0.1)


def test_peak_fit_dip_has_negative_height_and_area():
    fit = sa.peak_fit(X, noisy(-4 * sa._peak_gauss(X, 1.0, 1.0) + 3), "Gauss")
    assert fit["fit_height"] == pytest.approx(-4, abs=0.1)
    assert fit["fit_area"] < 0


def test_peak_fit_pseudo_voigt_recovers_mixing():
    y = 8 * sa._peak_pseudo_voigt_mixed(X, 0.0, 1.2, 0.3) + 1.0
    fit = sa.peak_fit(X, noisy(y, 0.002), "Pseudo-Voigt")
    assert fit["fit_eta"] == pytest.approx(0.3, abs=0.05)
    assert fit["fit_fwhm"] == pytest.approx(1.2, abs=0.05)
    area = sa._pseudo_voigt_area(fit["fit_eta"])
    assert fit["fit_area"] == pytest.approx(
        fit["fit_height"] * fit["fit_fwhm"] * area
    )


def test_peak_fit_unsorted_x_same_answer():
    y = noisy(6 * sa._peak_gauss(X, 0.0, 1.0))
    order = np.random.default_rng(1).permutation(X.size)
    a = sa.peak_fit(X, y, "Gauss")
    b = sa.peak_fit(X[order], y[order], "Gauss")
    assert b["fit_center"] == pytest.approx(a["fit_center"], abs=1e-6)


def test_peak_fit_accepts_fwhm_seed():
    y = noisy(6 * sa._peak_gauss(X, 0.0, 1.0))
    fit = sa.peak_fit(X, y, "Gauss", fwhm_seed=1.0)
    assert fit["fit_fwhm"] == pytest.approx(1.0, abs=0.03)


def test_peak_fit_ignores_nan_points():
    y = noisy(6 * sa._peak_gauss(X, 0.0, 1.0))
    y[::10] = np.nan
    assert sa.peak_fit(X, y, "Gauss")["fit_center"] == pytest.approx(
        0, abs=0.03
    )


@pytest.mark.parametrize(
    "x, y, shape",
    [
        (X, X, "Nope"),
        (X[:6], np.arange(6.0), "Gauss"),  # under PEAK_FIT_MIN_POINTS
        (np.ones(20), np.arange(20.0), "Gauss"),  # no span
        (X, np.ones(X.size), "Gauss"),  # flat
    ],
)
def test_peak_fit_declines(x, y, shape):
    fit = sa.peak_fit(x, y, shape)
    assert all(value is None for value in fit.values())


def test_peak_fit_declines_peak_outside_data():
    # Centre far beyond the range: the gate refuses a centre off the data.
    x = np.linspace(0, 1, 50)
    fit = sa.peak_fit(x, 5 * sa._peak_gauss(x, 50.0, 0.2) + 1, "Gauss")
    assert fit["fit_center"] is None or 0 <= fit["fit_center"] <= 1


ERROR_KEYS = [
    "fit_center_err",
    "fit_fwhm_err",
    "fit_height_err",
    "fit_area_err",
]


def test_peak_fit_errors_are_small_and_shrink_with_noise():
    y = 10 * sa._peak_gauss(X, 0.4, 1.5) + 2.0 + 0.3 * X
    quiet = sa.peak_fit(X, noisy(y, 0.01), "Gauss")
    loud = sa.peak_fit(X, noisy(y, 0.1), "Gauss")
    for key in ERROR_KEYS:
        assert 0 < quiet[key] < loud[key]
    # About what one sigma of noise over 101 points should give.
    assert quiet["fit_center_err"] < 0.01
    assert abs(loud["fit_center"] - 0.4) < 4 * loud["fit_center_err"]
    # No mixing fitted, so no error on it either.
    assert quiet["fit_eta_err"] is None


def test_peak_fit_pseudo_voigt_reports_eta_error():
    y = 8 * sa._peak_pseudo_voigt_mixed(X, 0.0, 1.2, 0.3) + 1.0
    fit = sa.peak_fit(X, noisy(y, 0.002), "Pseudo-Voigt")
    assert fit["fit_eta"] is not None
    assert 0 < fit["fit_eta_err"] < 0.05


def test_peak_fit_declined_has_blank_errors():
    fit = sa.peak_fit(X, np.ones(X.size), "Gauss")
    assert all(fit[key] is None for key in [*ERROR_KEYS, "fit_eta_err"])


@pytest.mark.parametrize(
    "shape, model",
    [
        ("Gauss", sa.Model.Gaussian),
        ("Lorentzian", sa.Model.Lorentzian),
        ("Lorentzian squared", sa.Model.Lorentzian2),
        ("Pseudo-Voigt", sa.Model.PseudoVoigt),
    ],
)
def test_peak_fit_agrees_with_fit_peak(shape, model):
    # The viewer's fit and the library's are one engine: same shape, same
    # data, same answer, errors included.
    from polartools.diffraction import fit_peak

    func, _ = sa.PEAK_SHAPES[shape]
    y = noisy(6 * func(X, 0.3, 1.4) + 1.0 + 0.1 * X, 0.02)
    ours = sa.peak_fit(X, y, shape)
    theirs = fit_peak(X, y, model).params
    pairs = [
        ("fit_center", "center"),
        ("fit_fwhm", "fwhm"),
        ("fit_height", "height"),
        ("fit_area", "amplitude"),
    ]
    if shape == "Pseudo-Voigt":
        pairs.append(("fit_eta", "fraction"))
    for key, name in pairs:
        assert ours[key] == pytest.approx(theirs[name].value, rel=1e-4)
        assert ours[key + "_err"] == pytest.approx(
            theirs[name].stderr, rel=1e-2
        )


# ------------------------------------------------------------- peak_fit_multi


def two_gaussians(seed=0):
    y = (
        10 * sa._peak_gauss(X, -2.0, 1.0)
        + 6 * sa._peak_gauss(X, 2.0, 1.2)
        + 1.0
        + 0.05 * X
    )
    return noisy(y, 0.01, seed)


def test_peak_fit_multi_two_gaussians_ordered_by_centre():
    fit = sa.peak_fit_multi(X, two_gaussians(), "Gauss", 2)
    left, right = fit["fit_peaks"]
    assert left["fit_center"] == pytest.approx(-2.0, abs=0.03)
    assert right["fit_center"] == pytest.approx(2.0, abs=0.03)
    assert left["fit_height"] == pytest.approx(10, abs=0.15)
    assert right["fit_height"] == pytest.approx(6, abs=0.15)
    assert left["fit_fwhm"] == pytest.approx(1.0, abs=0.04)
    assert right["fit_fwhm"] == pytest.approx(1.2, abs=0.04)
    assert fit["fit_slope"] == pytest.approx(0.05, abs=0.01)
    assert fit["fit_offset"] == pytest.approx(1.0, abs=0.05)
    assert left["fit_r2"] == right["fit_r2"] > 0.999
    # The curve's own row stays blank.
    assert fit["fit_center"] is None and fit["fit_height"] is None


def test_peak_fit_multi_component_area_matches_formula():
    fit = sa.peak_fit_multi(X, two_gaussians(), "Gauss", 2)
    gauss_area = sa.PEAK_SHAPES["Gauss"][1]
    for part in fit["fit_peaks"]:
        assert part["fit_area"] == pytest.approx(
            part["fit_height"] * part["fit_fwhm"] * gauss_area
        )


def test_peak_fit_multi_components_are_blank_curve_rows():
    fit = sa.peak_fit_multi(X, two_gaussians(), "Gauss", 2)
    for part in fit["fit_peaks"]:
        assert part["max_y"] is None and part["area"] is None


def test_peak_fit_multi_components_carry_errors():
    fit = sa.peak_fit_multi(X, two_gaussians(), "Gauss", 2)
    for part in fit["fit_peaks"]:
        for key in ERROR_KEYS:
            assert 0 < part[key] < 0.1 * abs(part[key.removesuffix("_err")])
        assert part["fit_eta_err"] is None
    # The curve's own row stays blank, errors included.
    assert all(fit[key] is None for key in ERROR_KEYS)


def test_peak_fit_multi_derivative_lobes_are_found():
    # Up-lobe then down-lobe, as the derivative of one peak.
    y = 5 * sa._peak_gauss(X, -1.0, 1.0) - 5 * sa._peak_gauss(X, 1.0, 1.0)
    fit = sa.peak_fit_multi(X, noisy(y), "Gauss", 2)
    left, right = fit["fit_peaks"]
    assert left["fit_height"] > 0 > right["fit_height"]
    assert left["fit_center"] < right["fit_center"]


def test_peak_fit_multi_pseudo_voigt_reports_eta():
    y = 8 * sa._peak_pseudo_voigt_mixed(X, -2.0, 1.0, 0.4) + 5 * (
        sa._peak_pseudo_voigt_mixed(X, 2.0, 1.0, 0.4)
    )
    fit = sa.peak_fit_multi(X, noisy(y, 0.002), "Pseudo-Voigt", 2)
    assert [p["fit_center"] for p in fit["fit_peaks"]] == pytest.approx(
        [-2.0, 2.0], abs=0.05
    )
    for part in fit["fit_peaks"]:
        if part["fit_eta"] is not None:
            assert 0 < part["fit_eta"] < 1


@pytest.mark.parametrize(
    "shape, peaks, x, y",
    [
        ("Nope", 2, X, X),
        ("Gauss", 0, X, X),
        ("Gauss", 2, X[:9], np.arange(9.0)),  # needs 7 + 3
        ("Gauss", 1, X, np.ones(X.size)),  # flat
        ("Gauss", 1, np.ones(30), np.arange(30.0)),  # no span
    ],
)
def test_peak_fit_multi_declines(shape, peaks, x, y):
    fit = sa.peak_fit_multi(x, y, shape, peaks)
    assert fit["fit_peaks"] is None and fit["fit_slope"] is None


def test_peak_seeds_rises_first_finds_both_peaks():
    y = two_gaussians()
    step = float(np.median(np.diff(X)))
    seeds = sa._peak_seeds(X, y, 2, step, sa._peak_gauss, 0.05, 1.0, True)
    assert len(seeds) == 2
    assert sorted(round(c) for _h, c, _w in seeds) == [-2, 2]


# -------------------------------------------------------- peak_model / parts


def test_peak_model_reproduces_single_fit():
    stats = {
        "fit_center": 1.0,
        "fit_fwhm": 2.0,
        "fit_height": 3.0,
        "fit_slope": 0.5,
        "fit_offset": 1.0,
        "fit_eta": None,
    }
    x = np.array([0.0, 1.0, 2.0])
    expected = 3.0 * sa._peak_gauss(x, 1.0, 2.0) + 0.5 * x + 1.0
    np.testing.assert_allclose(sa.peak_model(x, "Gauss", stats), expected)


def test_peak_model_uses_eta_for_pseudo_voigt():
    stats = {
        "fit_center": 0.0,
        "fit_fwhm": 1.0,
        "fit_height": 2.0,
        "fit_slope": 0.0,
        "fit_offset": 0.0,
        "fit_eta": 0.25,
    }
    x = np.array([0.3])
    expected = 2.0 * sa._peak_pseudo_voigt_mixed(x, 0, 1, 0.25)
    np.testing.assert_allclose(
        sa.peak_model(x, "Pseudo-Voigt", stats), expected
    )


def test_peak_model_none_without_fit_or_shape():
    x = np.arange(3.0)
    assert sa.peak_model(x, "Nope", {}) is None
    assert sa.peak_model(x, "Gauss", {"fit_center": None}) is None
    assert sa.peak_model(x, "Gauss", {}) is None


def component(centre, height, fwhm=1.0):
    return {
        "fit_center": centre,
        "fit_fwhm": fwhm,
        "fit_height": height,
        "fit_eta": None,
    }


MULTI = {
    "fit_slope": 0.1,
    "fit_offset": 2.0,
    "fit_peaks": [component(-1, 3), component(1, 4)],
}


def test_peak_model_multi_is_sum_of_components_on_background():
    x = np.linspace(-3, 3, 7)
    expected = (
        0.1 * x
        + 2.0
        + 3 * sa._peak_gauss(x, -1, 1.0)
        + 4 * sa._peak_gauss(x, 1, 1.0)
    )
    np.testing.assert_allclose(sa.peak_model(x, "Gauss", MULTI), expected)


def test_peak_parts_multi_is_background_then_each_on_background():
    x = np.linspace(-3, 3, 7)
    parts = sa.peak_parts(x, "Gauss", MULTI)
    base = 0.1 * x + 2.0
    assert len(parts) == 3
    np.testing.assert_allclose(parts[0], base)
    np.testing.assert_allclose(parts[1], base + 3 * sa._peak_gauss(x, -1, 1.0))
    np.testing.assert_allclose(parts[2], base + 4 * sa._peak_gauss(x, 1, 1.0))


def test_peak_parts_single_component_is_background_only():
    stats = {**MULTI, "fit_peaks": [component(0, 1)]}
    x = np.arange(3.0)
    parts = sa.peak_parts(x, "Gauss", stats)
    assert len(parts) == 1
    np.testing.assert_allclose(parts[0], 0.1 * x + 2.0)


def test_peak_parts_empty_without_fit():
    x = np.arange(3.0)
    assert sa.peak_parts(x, "Nope", MULTI) == []
    assert sa.peak_parts(x, "Gauss", {"fit_slope": None}) == []


def test_peak_mix_refine_recovers_eta_and_declines_bad_input():
    y = 8 * sa._peak_pseudo_voigt_mixed(X, 0.0, 1.2, 0.3) + 1.0
    y = noisy(y, 0.002)
    span, spread = 10.0, float(np.ptp(y))
    step = float(np.median(np.diff(X)))
    got = sa._peak_mix_refine(
        X, y, sa.Model.PseudoVoigt, (8, 0, 1.2, 0, 1), span, spread, step
    )
    assert got is not None
    assert got.params["fraction"].value == pytest.approx(0.3, abs=0.05)
    # A required width below the step size refuses the refinement.
    assert (
        sa._peak_mix_refine(
            X,
            y,
            sa.Model.PseudoVoigt,
            (8, 0, 1.2, 0, 1),
            span,
            spread,
            step=100.0,
        )
        is None
    )


# ------------------------------------------------------- fit columns / export


def test_fit_columns_with_and_without_mixing():
    plain = sa.fit_columns(False)
    assert plain == sa.STATS_FIT_COLUMNS
    mixed = sa.fit_columns(True)
    assert mixed.index("Fit eta") == mixed.index("Fit FWHM") + 1
    assert mixed[-1] == "R2"
    assert [c for c in mixed if c != "Fit eta"] == plain
    assert plain is not sa.STATS_FIT_COLUMNS


def test_fit_export_columns():
    plain = sa.fit_export_columns(False)
    assert plain == [
        ("height", "fit_height"),
        ("height_err", "fit_height_err"),
        ("fwhm", "fit_fwhm"),
        ("fwhm_err", "fit_fwhm_err"),
        ("area", "fit_area"),
        ("area_err", "fit_area_err"),
        ("center", "fit_center"),
        ("center_err", "fit_center_err"),
    ]
    assert sa.fit_export_columns(True)[-2:] == [
        ("eta", "fit_eta"),
        ("eta_err", "fit_eta_err"),
    ]
    # Every error column is one the fits fill.
    for _name, key in sa.fit_export_columns(True):
        assert key in sa.peak_fit(X, X, "Gauss")


def test_fit_column_gaps_are_nan():
    points = [(1.0, {"fit_area": 2}), (2.0, None), (3.0, {"fit_area": None})]
    got = sa._fit_column(points, "fit_area")
    assert got[0] == 2.0
    assert np.isnan(got[1:]).all()


def curve_row(path, field="y", **extra):
    return {"path": path, "y_field": field, **extra}


def test_trend_points_sorted_by_scan_number_and_skips_combos():
    fit = {"fit_height": 1.0}
    curves = [
        curve_row(Path("s_00012_master.hdf"), fit=fit),
        curve_row(Path("s_00003_master.hdf")),
        curve_row(Path("s_00005_master.hdf"), combo="a + b"),
        curve_row(Path("noscan.hdf")),
    ]
    series, skipped = sa.trend_points(curves, sa.TREND_X_SCAN, 0)
    assert skipped == 2
    assert series == {"y": [(3.0, None), (12.0, fit)]}


def test_trend_points_peaks_keep_a_gap_for_declined_fit():
    comps = [{"fit_height": 1}, {"fit_height": 2}]
    curves = [
        curve_row(Path("s_00001_master.hdf"), fit={"fit_peaks": comps}),
        curve_row(Path("s_00002_master.hdf"), fit=None),
    ]
    series, _ = sa.trend_points(curves, sa.TREND_X_SCAN, 2)
    assert series["y peak 1"] == [(1.0, comps[0]), (2.0, None)]
    assert series["y peak 2"] == [(1.0, comps[1]), (2.0, None)]


def test_export_table_shares_x_by_identity():
    x = np.arange(3.0)
    curves = [
        {
            "x": x,
            "y": x * 2,
            "y_field": "a",
            "tag": "",
            "on_right": False,
            "path": "p",
        },
        {
            "x": x,
            "y": x * 3,
            "y_field": "b",
            "tag": "",
            "on_right": True,
            "path": "p",
            "dy_dx": np.ones(3),
        },
    ]
    names, columns = sa.export_table(curves, {"p": "7"}, False, False)
    assert names == ["x[a]", "y[a]", "y[b (right)]", "dy[b (right)]"]
    assert len(columns) == 4


def test_export_table_equal_but_distinct_x_stay_separate():
    curves = [
        {
            "x": np.arange(3.0),
            "y": np.zeros(3),
            "y_field": f,
            "tag": "t",
            "on_right": False,
            "path": "p",
        }
        for f in "ab"
    ]
    names, _ = sa.export_table(curves, {"p": "7"}, True, False)
    assert names == ["x[7: a @ t]", "y[7: a @ t]", "x[7: b @ t]", "y[7: b @ t]"]


def test_export_table_contrast_and_combo_names():
    x = np.arange(2.0)
    base = {"x": x, "y": x, "tag": "236", "on_right": False, "path": "p"}
    names, _ = sa.export_table([{**base, "y_field": "xmcd"}], {}, False, True)
    assert names == ["x[236: XMCD]", "y[236: XMCD]"]
    names, _ = sa.export_table(
        [{**base, "y_field": "a", "combo": "a - b"}], {}, False, False
    )
    assert names == ["x[a - b]", "y[a - b]"]


def test_write_columns_header_blanks_and_nan(tmp_path):
    out = tmp_path / "o.csv"
    names = ["x", "name, with comma"]
    columns = [np.array([1.0, 2.0, 3.0]), np.array([0.5, np.nan])]
    sa.write_columns(out, names, columns, ["first", "second"])
    assert out.read_text().splitlines() == [
        "# first",
        "# second",
        'x,"name, with comma"',
        "1,0.5",
        "2,nan",
        "3,",
    ]


def test_write_columns_no_columns(tmp_path):
    out = tmp_path / "o.csv"
    sa.write_columns(out, [], [], [])
    assert out.read_text().strip() == ""


def test_small_helpers():
    assert sa.combine_name("A", "B", True) == "A - B"
    assert sa.combine_name("A", "B", False) == "A + B"
    assert sa._rms([3.0, 4.0, np.nan]) == pytest.approx(np.sqrt(12.5))
    assert np.isnan(sa._rms([np.nan]))
    assert sa._safe_name("a b/c:d.e-f") == "a_b_c_d.e-f"
    assert sa._safe_name(12) == "12"


# ------------------------------------------------------------ combine_curves


def test_combine_curves_interpolates_onto_a():
    xa = np.array([0.0, 1, 2, 3])
    xb = np.array([0.5, 1.5, 2.5])
    yb = np.array([10.0, 20, 30])
    _, total = sa.combine_curves(xa, np.ones(4), xb, yb, False)
    # Outside B's range (x=0 and x=3) the sum is NaN, not held flat.
    assert np.isnan(total[0]) and np.isnan(total[3])
    np.testing.assert_allclose(total[1:3], [1 + 15, 1 + 25])
    _, diff = sa.combine_curves(xa, np.ones(4), xb, yb, True)
    np.testing.assert_allclose(diff[1:3], [1 - 15, 1 - 25])


def test_combine_curves_descending_b_is_sorted():
    xa = np.array([1.0, 2.0])
    xb = np.array([3.0, 2.0, 1.0, 0.0])
    yb = xb * 10
    _, total = sa.combine_curves(xa, np.zeros(2), xb, yb, False)
    np.testing.assert_allclose(total, [10, 20])


def test_combine_curves_nan_pad_and_empty_b():
    xa = np.array([0.0, 1.0])
    _, total = sa.combine_curves(
        xa, np.zeros(2), np.array([np.nan]), np.array([1.0]), False
    )
    assert np.isnan(total).all()


def test_combine_curves_truncates_to_shorter_of_x_and_y():
    xa, ya = sa.combine_curves(
        np.arange(5.0), np.ones(3), np.arange(5.0), np.ones(5), False
    )[0:2]
    assert xa.size == ya.size == 3


# ----------------------------------------------------- stepping / grouping


def test_step_groups_without_average_one_per_step():
    field = np.tile([1.0, -1.0, -1.0, 1.0], 3)
    groups = sa.step_groups([field], 4, 0.1, False)
    assert groups == [
        ((1.0,), [0]),
        ((-1.0,), [1]),
        ((-1.0,), [2]),
        ((1.0,), [3]),
    ]


def test_step_groups_average_gathers_matching_fields():
    field = np.tile([1.0, -1.0, -1.0, 1.0], 3)
    groups = sa.step_groups([field], 4, 0.1, True)
    assert groups == [((1.0,), [0, 3]), ((-1.0,), [1, 2])]


def test_step_groups_uses_median_against_ramping_rows():
    column = np.array([5.0, 1.0, 1.0, 1.0, 1.0, 1.0])  # one stray row
    ((value, members),) = sa.step_groups([column], 1, 0.1, False)
    assert value == (1.0,)


def test_step_groups_needs_every_axis_to_agree():
    pol = np.tile([1.0, 1.0, -1.0, -1.0], 2)
    field = np.tile([1.0, -1.0, 1.0, -1.0], 2)
    groups = sa.step_groups([pol, field], 4, 0.1, True)
    assert [members for _v, members in groups] == [[0], [1], [2], [3]]


def test_step_groups_all_nan_column_gives_nan_value():
    groups = sa.step_groups([np.full(4, np.nan)], 2, 0.1, False)
    assert np.isnan(groups[0][0][0])


def test_stack_mean_counts_only_finite_and_pads_nan():
    got = sa.stack_mean([np.array([1.0, 2.0, 3.0]), np.array([3.0, np.nan])], 4)
    np.testing.assert_allclose(got[:3], [2.0, 2.0, 3.0])
    assert np.isnan(got[3])


def test_group_curve_single_step_is_slice():
    x, y = np.arange(8.0), np.arange(8.0) * 2
    gx, gy = sa.group_curve(x, y, 4, [1])
    np.testing.assert_array_equal(gx, [1, 5])
    np.testing.assert_array_equal(gy, [2, 10])


def test_group_curve_several_steps_average_row_by_row():
    x = np.array([0.0, 0, 1, 1, 2])  # stopped part way: row 2 is short
    y = np.array([1.0, 3, 5, 7, 9])
    gx, gy = sa.group_curve(x, y, 2, [0, 1])
    np.testing.assert_allclose(gx, [0, 1, 2])
    np.testing.assert_allclose(gy, [2, 6, 9])


def test_collect_uniques_merges_within_tolerance():
    got = sa.collect_uniques(np.array([1.0, 1.0004, 2.0, 0.0, 2.0003]), 0.001)
    np.testing.assert_allclose(got, [0.0, 1.0, 2.0])


def test_collect_uniques_keeps_first_of_cluster():
    got = sa.collect_uniques(np.array([1.0004, 1.0]), 0.001)
    np.testing.assert_allclose(got, [1.0])


def test_absorption_modes_and_nonfinite():
    det = np.array([1.0, 2.0, 0.0, np.nan])
    mon = np.array([np.e, 4.0, 1.0, 1.0])
    trans = sa.absorption(det, mon, True)
    assert trans[0] == pytest.approx(1.0)
    assert trans[1] == pytest.approx(np.log(2))
    assert np.isnan(trans[2:]).all()  # log(1/0) = inf, nan input
    flux = sa.absorption(det, np.array([2.0, 4, 0, 1]), False)
    np.testing.assert_allclose(flux[:2], [0.5, 0.5])
    assert np.isnan(flux[2:]).all()  # 0/0 and nan


# ----------------------------------------------------------- reductions


def dichro_data(a=10.0, c=0.2, d=0.3, e=0.5, energies=(7.0, 7.1)):
    """mu(p, B) = a + c*p + d*B + e*p*B, one point per quadrant and energy."""
    energy, pr, current, mu = [], [], [], []
    for en in energies:
        for p in (1, -1):
            for b in (1, -1):
                energy.append(en)
                pr.append(2.0 * p)
                current.append(1.5 * b)
                mu.append(a + c * p + d * b + e * p * b)
    return (
        np.array(energy),
        np.array(pr),
        np.array(current),
        np.array(mu),
    )


def test_reduce_dichro_four_quadrants():
    energy, pr, current, mu = dichro_data()
    # transmission=False: mu = detector / monitor, so monitor 1 gives mu.
    out = sa.reduce_dichro(
        energy, pr, current, mu, np.ones_like(mu), transmission=False
    )
    np.testing.assert_allclose(out["energy"], [7.0, 7.1])
    np.testing.assert_allclose(out["xas"], 10.0)
    np.testing.assert_allclose(out["xmcd"], 2 * 0.5)
    np.testing.assert_allclose(out["xmucd"], 2 * 0.3)
    np.testing.assert_allclose(out["xncd"], 2 * 0.2)
    assert out["mode"] == sa.MODE_DICHRO
    assert out["sources"] == sa.CONTRAST_SOURCES[sa.MODE_DICHRO]
    assert out["n_points"] == 8
    assert out["n_finite"] == 8
    assert out["n_energies"] == out["n_complete"] == 2
    assert out["n_steps"] == 2


def test_reduce_dichro_transmission_takes_log():
    energy, pr, current, mu = dichro_data()
    # log(monitor/detector) == mu  =>  detector = monitor * exp(-mu)
    out = sa.reduce_dichro(
        energy, pr, current, np.exp(-mu), np.ones_like(mu), transmission=True
    )
    np.testing.assert_allclose(out["xmcd"], 1.0)
    np.testing.assert_allclose(out["xmucd"], 0.6)
    np.testing.assert_allclose(out["xncd"], 0.4)


def test_reduce_dichro_drops_energy_missing_a_quadrant():
    energy, pr, current, mu = dichro_data()
    mu[-1] = np.nan  # last energy loses one quadrant
    out = sa.reduce_dichro(
        energy, pr, current, mu, np.ones_like(mu), transmission=False
    )
    np.testing.assert_allclose(out["energy"], [7.0])
    assert out["n_energies"] == 2 and out["n_complete"] == 1
    assert out["n_finite"] == 7


def test_reduce_dichro_truncates_to_shortest_column():
    energy, pr, current, mu = dichro_data()
    out = sa.reduce_dichro(
        energy, pr, current, mu, np.ones(5), transmission=False
    )
    assert out["n_points"] == 5
    assert out["n_complete"] == 1  # 7.1 kept one point only


def test_reduce_dichro_empty_input():
    out = sa.reduce_dichro(*[np.array([])] * 5)
    assert out["n_points"] == 0 and out["energy"].size == 0
    assert set(sa.CONTRASTS) <= set(out)


def test_reduce_dichro_all_nan_energy_is_empty():
    nan = np.full(4, np.nan)
    out = sa.reduce_dichro(nan, nan, nan, nan, nan)
    assert out["n_complete"] == 0 and out["n_steps"] == 0


def test_empty_contrasts_keys():
    out = sa._empty_contrasts(sa.MODE_LOCKIN_POL)
    assert out["mode"] == sa.MODE_LOCKIN_POL
    assert out["sources"] is sa.CONTRAST_SOURCES[sa.MODE_LOCKIN_POL]
    assert all(out[key].size == 0 for key in ("energy", *sa.CONTRASTS))
    for key in ("n_points", "n_finite", "n_energies", "n_complete", "n_steps"):
        assert out[key] == 0


def lockin_data(dc_p=4.0, dc_m=2.0, ac_p=0.7, ac_m=0.1):
    energy = np.array([7.0, 7.0, 7.1, 7.1])
    current = np.array([1.5, -1.5, 1.5, -1.5])
    dc = np.array([dc_p, dc_m, dc_p, dc_m])
    ac = np.array([ac_p, ac_m, ac_p, ac_m])
    return energy, current, dc, ac


def test_reduce_lockin_combinations():
    energy, current, dc, ac = lockin_data()
    out = sa.reduce_lockin(
        energy, current, dc, ac, np.ones(4), transmission=False
    )
    np.testing.assert_allclose(out["energy"], [7.0, 7.1])
    np.testing.assert_allclose(out["xas"], 3.0)
    np.testing.assert_allclose(out["xmucd"], 2.0)
    # XMCD and XNCD are halved to match the dichro panels and xmcd_average.
    np.testing.assert_allclose(out["xmcd"], 0.3)
    np.testing.assert_allclose(out["xncd"], 0.4)
    assert out["mode"] == sa.MODE_LOCKIN_POL
    assert out["n_steps"] == 2 and out["n_complete"] == 2
    assert out["n_finite"] == 4


def test_reduce_lockin_ac_is_not_normalised():
    energy, current, dc, ac = lockin_data()
    out = sa.reduce_lockin(
        energy, current, dc, ac, np.full(4, 2.0), transmission=False
    )
    np.testing.assert_allclose(out["xmucd"], 1.0)  # dc/monitor
    np.testing.assert_allclose(out["xmcd"], 0.3)  # ac as handed in, halved


def test_reduce_lockin_single_field_gives_nothing():
    energy, current, dc, ac = lockin_data()
    out = sa.reduce_lockin(
        energy, np.full(4, 1.5), dc, ac, np.ones(4), transmission=False
    )
    assert out["n_complete"] == 0 and out["n_steps"] == 1


def test_reduce_lockin_dead_ac_counts_no_finite():
    energy, current, dc, _ac = lockin_data()
    out = sa.reduce_lockin(
        energy, current, dc, np.full(4, np.nan), np.ones(4), transmission=False
    )
    assert out["n_finite"] == 0 and out["n_complete"] == 0


def test_reduce_lockin_empty():
    out = sa.reduce_lockin(*[np.array([])] * 5)
    assert out["n_points"] == 0 and out["mode"] == sa.MODE_LOCKIN_POL


def test_xncd_partner_per_mode():
    dichro = {"sources": sa.CONTRAST_SOURCES[sa.MODE_DICHRO]}
    lockin = {"sources": sa.CONTRAST_SOURCES[sa.MODE_LOCKIN_POL]}
    assert sa.xncd_partner(dichro) == "xmucd"
    assert sa.xncd_partner(lockin) == "xmcd"


def test_lone_dropouts_masks_isolated_point_only():
    monitor = np.full(10, 100.0)
    monitor[3] = 1.0  # isolated
    monitor[6:8] = 1.0  # a run of two is a dump, not a spike
    expected = np.zeros(10, dtype=bool)
    expected[3] = True
    np.testing.assert_array_equal(sa.lone_dropouts(monitor), expected)


def test_lone_dropouts_masks_dead_end_points():
    # The missing neighbour past either end counts as live.
    monitor = np.full(10, 100.0)
    monitor[[0, -1]] = 1.0
    expected = np.zeros(10, dtype=bool)
    expected[[0, -1]] = True
    np.testing.assert_array_equal(sa.lone_dropouts(monitor), expected)


def test_lone_dropouts_threshold_is_fraction_of_median():
    fraction = sa.BEAM_GONE_FRACTION
    monitor = np.full(7, 100.0)
    monitor[2] = 100.0 * fraction * 0.9  # just under
    monitor[5] = 100.0 * fraction * 1.1  # just over
    got = sa.lone_dropouts(monitor)
    assert got[2] and not got[5]


@pytest.mark.parametrize(
    "monitor",
    [
        np.zeros(10),  # no scale
        np.array([1.0, 0.0]),  # too short
        np.array([np.nan, np.nan, np.nan, 1.0]),  # too few finite
        np.array([100.0, 1.0]),
    ],
)
def test_lone_dropouts_nothing_to_mask(monitor):
    assert not sa.lone_dropouts(monitor).any()


def test_lone_dropouts_two_dimensional_input_masks_nothing():
    assert not sa.lone_dropouts(np.ones((3, 3))).any()


# ----------------------------------------------------------------- grids


def test_grid_stats_locates_extremes():
    grid = {
        "x": np.array([10.0, 20.0, 30.0]),
        "y": np.array([1.0, 2.0]),
        "z": np.array([[1.0, 9.0, 3.0], [-4.0, np.nan, 5.0]]),
    }
    got = sa.grid_stats(grid)
    assert got == {
        "max_z": 9.0,
        "max_at": (20.0, 1.0),
        "min_z": -4.0,
        "min_at": (10.0, 2.0),
    }


def test_grid_stats_all_nan_is_blank():
    got = sa.grid_stats({"z": np.full((2, 2), np.nan)})
    assert all(value is None for value in got.values())


def test_build_grid_snaked_raster_lands_in_place():
    slow = np.array([0, 0, 0, 1, 1, 1, 2, 2, 2.0])
    fast = np.array([0, 1, 2, 2, 1, 0, 0, 1, 2.0])
    values = np.arange(9.0)
    got = sa._build_grid(slow, fast, values, (3, 3), "h", "k")
    np.testing.assert_array_equal(got["z"], [[0, 1, 2], [5, 4, 3], [6, 7, 8]])
    assert got["x_name"] == "k" and got["y_name"] == "h"
    assert got["points"] == 9


def test_build_grid_partial_scan_leaves_nan_holes():
    slow = np.array([0, 0, 0, 1, 1.0])
    fast = np.array([0, 1, 2, 0, 1.0])
    got = sa._build_grid(slow, fast, np.arange(5.0), (3, 3), "h", "k")
    assert got["z"].shape == (2, 3)
    assert np.isnan(got["z"][1, 2])
    assert got["z"][1, 1] == 4


@pytest.mark.parametrize(
    "slow, fast, shape",
    [
        ([0, 0, 1.0], [0, 1, 0.0], (2, 2)),  # fewer than 4 points
        ([0, 0, 0, 0.0], [0, 1, 2, 3.0], (1, 4)),  # one row
        ([0, 0, 1, 1, 2.0], [0, 1, 0, 1, 0.0], (3, 3)),  # wrong width
    ],
)
def test_build_grid_rejects(slow, fast, shape):
    values = np.arange(len(slow), dtype=float)
    got = sa._build_grid(
        np.array(slow), np.array(fast), values, shape, "h", "k"
    )
    assert got is None


def test_grid_levels_gathers_jittered_readbacks():
    rng = np.random.default_rng(0)
    levels = np.repeat([0.0, 1.0, 2.0, 3.0, 4.0], 6)
    values = levels + rng.normal(0, 1e-4, levels.size)
    got = sa._grid_levels(values, 5)
    assert len(np.unique(got)) == 5
    for level in range(5):
        block = got[levels == level]
        assert block == pytest.approx(values[levels == level].mean())


def test_grid_levels_refuses_unclear_gaps_and_bad_counts():
    assert sa._grid_levels(np.array([0.0, 1.0, 2.0]), 1) is None
    assert sa._grid_levels(np.array([0.0, 1.0]), 3) is None
    # Evenly spaced readings have no gap standing out.
    assert sa._grid_levels(np.arange(10.0), 3) is None


def test_snap_grid_axes_rows_come_from_points_not_declared_shape():
    fast = np.tile([0.0, 1.0, 2.0], 4) + 1e-4 * np.arange(12)
    slow = np.repeat([0.0, 1.0, 2.0, 3.0], 3) + 1e-4 * np.arange(12)
    rows, columns = sa._snap_grid_axes(slow, fast, 12, (21, 3))
    assert len(np.unique(rows)) == 4
    assert len(np.unique(columns)) == 3


@pytest.mark.parametrize("shape", [(3,), (3, 1)])
def test_snap_grid_axes_bad_shape(shape):
    assert sa._snap_grid_axes(np.arange(4.0), np.arange(4.0), 4, shape) is None


def dichro_cells(plus_value, minus_value):
    """A 2x2 raster visited twice per cell, plus then minus."""
    slow = np.repeat([0.0, 1.0], 4)
    fast = np.tile([0.0, 0.0, 1.0, 1.0], 2)
    pr_plus = np.tile([True, False], 4)
    mu = np.where(pr_plus, plus_value, minus_value)
    return slow, fast, mu, pr_plus


def test_dichro_grid_from_cells_xas_and_xmcd():
    slow, fast, mu, pr_plus = dichro_cells(5.0, 3.0)
    (xas_name, xas), (xmcd_name, xmcd) = sa._dichro_grid_from_cells(
        slow, fast, mu, pr_plus, (2, 2), "h", "k"
    )
    assert (xas_name, xmcd_name) == ("xas", "xmcd")
    np.testing.assert_allclose(xas["z"], 4.0)
    np.testing.assert_allclose(xmcd["z"], 2.0)
    assert xas["points"] == 4


def test_dichro_grid_from_cells_cell_means_per_half():
    slow, fast, mu, pr_plus = dichro_cells(5.0, 3.0)
    mu[0] = 7.0  # cell (0,0) plus half reads 7, minus half 3
    (_, xas), (_, xmcd) = sa._dichro_grid_from_cells(
        slow, fast, mu, pr_plus, (2, 2), "h", "k"
    )
    assert xmcd["z"][0, 0] == pytest.approx(7.0 - 3.0)
    assert xas["z"][0, 0] == pytest.approx((7.0 + 3.0) / 2)


def test_dichro_grid_from_cells_rejects_single_row():
    slow, fast, mu, pr_plus = dichro_cells(5.0, 3.0)
    assert (
        sa._dichro_grid_from_cells(
            np.zeros_like(slow), fast, mu, pr_plus, (1, 2), "h", "k"
        )
        is None
    )


# ----------------------------------------------------- grid / tolerance helpers


def test_curve_step_median_ignores_one_long_jump():
    assert sa.curve_step(np.array([0.0, 1, 2, 3, 0])) == pytest.approx(1.0)
    assert sa.curve_step(np.array([0.0, 0, 0])) == 0.0
    assert sa.curve_step(np.array([3.0, 2.0, 1.0])) == pytest.approx(1.0)


def test_same_grid_tolerance_is_half_a_step():
    a = np.arange(0.0, 10.0)
    assert sa.same_grid(a, a + 0.4 * sa.curve_step(a))
    assert not sa.same_grid(a, a + 0.6 * sa.curve_step(a))
    assert sa.same_grid(a, a + 0.5 * sa.curve_step(a))


def test_same_grid_stopped_scan_compares_overlap():
    a = np.arange(10.0)
    assert sa.same_grid(a, a[:4])


@pytest.mark.parametrize(
    "a, b",
    [
        (np.array([1.0]), np.array([1.1])),  # one point, not equal
        (np.zeros(5), np.ones(5)),  # no step, not equal
        (np.full(3, np.nan), np.arange(3.0)),  # nothing shared
        (np.empty(0), np.arange(3.0)),  # nothing at all
    ],
)
def test_same_grid_false(a, b):
    assert not sa.same_grid(a, b)


def test_same_grid_without_a_step_compares_exactly():
    assert sa.same_grid(np.array([2.0]), np.array([2.0]))
    assert sa.same_grid(np.zeros(5), np.zeros(5))


def test_stack_stats_mean_and_standard_error():
    mean, error = sa.stack_stats([np.array([1.0, 2, 3]), np.array([3.0, 4])])
    np.testing.assert_allclose(mean, [2.0, 3.0, 3.0])
    # ddof=1: two values 1 and 3 have std sqrt(2), error sqrt(2)/sqrt(2) = 1.
    np.testing.assert_allclose(error[:2], [1.0, 1.0])
    assert np.isnan(error[2])  # one value, no spread
    assert sa.stack_mean([]).size == 0


def test_stack_mean_ignores_infinities():
    got = sa.stack_mean([np.array([1.0, 2, np.inf, 5]), np.array([3.0, 2, 5])])
    np.testing.assert_allclose(got, [2.0, 2.0, 5.0, 5.0])


def test_sample_atol_by_stage_and_fallback():
    assert sa.sample_atol("bmag_sy") == 0.01
    assert sa.sample_atol("bmag_srot") == 0.1
    assert sa.sample_atol("huber_euler_chi") == 0.05
    assert sa.sample_atol(sa.TEMPERATURE_FIELD) == sa.TEMPERATURE_ATOL
    assert sa.sample_atol("anything_else") == sa.TEMPERATURE_ATOL


def test_reduce_dichro_keeps_fine_energy_steps_apart():
    # 0.15 eV steps at 7.2 keV: numpy's default rtol added 0.07 eV to the
    # 0.1 eV tolerance, merging neighbours and counting rows in two bins.
    energies = 7.2 + np.arange(5) * 0.00015
    energy = np.repeat(energies, 4)
    pr = np.tile([19.6, 10.2, 19.6, 10.2], 5)
    current = np.tile([1.0, 1.0, -1.0, -1.0], 5)
    out = sa.reduce_dichro(energy, pr, current, np.ones(20), np.full(20, 2.0))
    assert out["n_energies"] == 5 and out["n_complete"] == 5


def test_export_table_writes_the_standard_error():
    x = np.arange(3.0)
    curve = {
        "x": x,
        "y": x,
        "yerr": np.full(3, 0.1),
        "path": "a",
        "tag": "",
        "y_field": "det",
        "on_right": False,
        "combo": "1-2: det",
    }
    names, columns = sa.export_table([curve], {"a": "1"}, True, False)
    assert names == ["x[1-2: det]", "y[1-2: det]", "err[1-2: det]"]
    np.testing.assert_allclose(columns[2], 0.1)


def test_build_grid_averages_a_cell_visited_twice():
    slow = np.array([0.0, 0.0, 1.0, 1.0, 1.0])
    fast = np.array([0.0, 1.0, 0.0, 1.0, 1.0])
    values = np.array([1.0, 2.0, 3.0, 4.0, 6.0])
    grid = sa._build_grid(slow, fast, values, (2, 2), "s", "f")
    assert grid["z"][1, 1] == 5.0
