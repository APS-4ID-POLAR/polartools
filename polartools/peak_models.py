"""Peak line shapes and the lmfit fits built on them.

.. autosummary::
    ~Model
    ~fit_peak
    ~fit_peaks
    ~lorentzian2
    ~Lorentzian2Model

:func:`fit_peak` and :class:`Model` are what :mod:`polartools.diffraction`
has always offered, and are re-exported from there. They live here, with the
multi-peak :func:`fit_peaks` the scan viewer's fits run on
(:mod:`polartools.scan_analysis`), so that the viewer gets lmfit without
paying for what ``diffraction`` imports -- pyplot, ``plt.ion()``, spec2nexus
and xarray, over a second at startup. This module imports numpy and lmfit and
nothing else.

Every model is lmfit's own (``GaussianModel``, ``LorentzianModel``,
``PseudoVoigtModel``) except the squared Lorentzian, which lmfit lacks and
:class:`Lorentzian2Model` adds on the same terms: ``amplitude`` is the area,
``sigma`` the width parameter, and ``fwhm`` and ``height`` derived from them.
The pseudo-Voigt's ``fraction`` is lmfit's: the Lorentzian share of the
**area**, both halves at one FWHM.
"""

from enum import Enum

import lmfit
import numpy as np
from lmfit.models import GaussianModel
from lmfit.models import LinearModel
from lmfit.models import LorentzianModel
from lmfit.models import PseudoVoigtModel
from lmfit.models import guess_from_peak
from lmfit.models import update_param_vals

# Each shape's area over height x FWHM, the integral of the unit-height,
# unit-FWHM profile. The pseudo-Voigt's depends on its fraction -- see
# _area_expr.
GAUSS_AREA = float(np.sqrt(np.pi / (4.0 * np.log(2.0))))
LORENTZ_AREA = float(np.pi / 2.0)
LORENTZ2_AREA = float(np.pi / (4.0 * np.sqrt(np.sqrt(2.0) - 1.0)))
_TINY = 1.0e-15
_FWHM_PER_SIGMA_L2 = float(2.0 * np.sqrt(np.sqrt(2.0) - 1.0))


def lorentzian2(x, amplitude=1.0, center=0.0, sigma=1.0):
    """Squared Lorentzian of area *amplitude*.

    ``2 * amplitude / (pi * sigma) / (1 + ((x - center) / sigma)**2)**2``,
    whose FWHM is ``2 * sigma * sqrt(sqrt(2) - 1)`` and whose height is
    ``2 * amplitude / (pi * sigma)``. This is lmfit's ``moffat`` at
    ``beta = 2`` with the amplitude made the area, as it is for every other
    shape here, rather than the height.
    """
    sigma = max(_TINY, sigma)
    return (
        2.0
        * amplitude
        / (np.pi * sigma)
        / (1.0 + ((x - center) / sigma) ** 2) ** 2
    )


class Lorentzian2Model(lmfit.Model):
    """lmfit model of :func:`lorentzian2`, with ``fwhm`` and ``height``."""

    def __init__(self, independent_vars=("x",), prefix="", nan_policy="raise"):
        super().__init__(
            lorentzian2,
            independent_vars=list(independent_vars),
            prefix=prefix,
            nan_policy=nan_policy,
        )
        self.set_param_hint("sigma", min=0)
        self.set_param_hint(
            "fwhm", expr=f"{_FWHM_PER_SIGMA_L2!r}*{prefix}sigma"
        )
        self.set_param_hint(
            "height",
            expr=f"{2.0 / np.pi!r}*{prefix}amplitude/max({_TINY}, {prefix}sigma)",
        )

    def guess(self, data, x, negative=False, **kwargs):
        """Estimate initial parameters, as lmfit's Lorentzian does."""
        pars = guess_from_peak(self, data, x, negative, ampscale=1.25)
        return update_param_vals(pars, self.prefix, **kwargs)


class Model(Enum):
    """The peak shapes :func:`fit_peak` and :func:`fit_peaks` can fit."""

    Gaussian = GaussianModel
    Lorentzian = LorentzianModel
    PseudoVoigt = PseudoVoigtModel
    Lorentzian2 = Lorentzian2Model


_FWHM_PER_SIGMA = {
    Model.Gaussian: float(2.0 * np.sqrt(2.0 * np.log(2.0))),
    Model.Lorentzian: 2.0,
    Model.PseudoVoigt: 2.0,
    Model.Lorentzian2: _FWHM_PER_SIGMA_L2,
}


def _area_expr(model: Model, prefix: str) -> str:
    """``amplitude`` (the area) from ``height`` and ``fwhm``, as an expr.

    ``abs`` because nothing need hold an unbounded fit's width positive:
    every profile here is even in its width, so the sign is the solver's
    business, and a negative one is for the caller to refuse.
    """
    base = f"{prefix}height*abs({prefix}fwhm)"
    if model is Model.PseudoVoigt:
        f = f"{prefix}fraction"
        return f"{base}/((1-{f})/{GAUSS_AREA!r}+{f}/{LORENTZ_AREA!r})"
    factor = {
        Model.Gaussian: GAUSS_AREA,
        Model.Lorentzian: LORENTZ_AREA,
        Model.Lorentzian2: LORENTZ2_AREA,
    }[model]
    return f"{base}*{factor!r}"


def _finite(xdata, ydata):
    x = np.asarray(xdata, dtype=float)
    y = np.asarray(ydata, dtype=float)
    keep = np.isfinite(x) & np.isfinite(y)
    return x[keep], y[keep]


def fit_peaks(
    xdata,
    ydata,
    seeds,
    model=Model.Gaussian,
    slope=0.0,
    intercept=0.0,
    fraction=0.5,
    vary_fraction=True,
    bounds=None,
    method="leastsq",
    max_nfev=None,
):
    """Fit ``len(seeds)`` peaks of one shape over one sloping line.

    Unlike :func:`fit_peak`, which leaves lmfit to guess, every starting
    value is given, and each peak is solved for its ``height`` and ``fwhm``
    directly -- ``amplitude`` (the area) and ``sigma`` follow from them as
    lmfit constraints and so still carry propagated uncertainties. The
    height is signed, so a dip fits as readily as a peak.

    Parameters
    ----------
    xdata, ydata : array-like
        The data. Points where either is not finite are left out.
    seeds : list of (height, center, fwhm)
        One starting point per peak.
    model : Model
        The shape of every peak.
    slope, intercept : float
        Starting values for the shared line ``slope * x + intercept``.
    fraction : float
        Pseudo-Voigt only: the starting Lorentzian area fraction.
    vary_fraction : bool
        Pseudo-Voigt only: fit the fraction, or hold it at *fraction*.
    bounds : dict, optional
        ``{name: (min, max)}`` for any of ``height``, ``center``, ``fwhm``
        and ``fraction``, applied to every peak. Anything not named is
        unbounded -- the fraction included, unlike lmfit's default.
    method : str
        lmfit's fitting method: ``"leastsq"`` (Levenberg-Marquardt) or
        ``"least_squares"`` (trust region, which honours bounds natively).
    max_nfev : int, optional
        lmfit's cap on function evaluations.

    Returns
    -------
    fit : lmfit ModelResult
        The parameters of a single peak carry lmfit's usual names
        (``height``, ``center``, ``fwhm``, ``amplitude``, ``sigma``,
        ``fraction``, ``slope``, ``intercept``); with several peaks each
        is prefixed ``p1_``, ``p2_``, ... in the order of *seeds*.
    """
    x, y = _finite(xdata, ydata)
    bounds = bounds or {}
    count = len(seeds)
    prefixes = [""] if count == 1 else [f"p{k + 1}_" for k in range(count)]
    composite = LinearModel()
    for prefix in prefixes:
        composite = model.value(prefix=prefix) + composite
    params = composite.make_params(slope=slope, intercept=intercept)
    for prefix, (height, center, fwhm) in zip(prefixes, seeds):
        named = {"height": height, "center": center, "fwhm": fwhm}
        if model is Model.PseudoVoigt:
            named["fraction"] = fraction
        for name, value in named.items():
            par = params[prefix + name]
            # Out of lmfit's constraint first -- height and fwhm are derived
            # in its models -- and only then given a value and bounds.
            par.set(expr="")
            low, high = bounds.get(name, (-np.inf, np.inf))
            par.set(
                value=value,
                vary=vary_fraction if name == "fraction" else True,
                min=low,
                max=high,
            )
        params[prefix + "sigma"].set(
            expr=f"abs({prefix}fwhm)/{_FWHM_PER_SIGMA[model]!r}",
            min=-np.inf,
        )
        params[prefix + "amplitude"].set(
            expr=_area_expr(model, prefix), min=-np.inf
        )
    # scipy's own finite-difference step (relative sqrt(eps)) rather than
    # lmfit's epsfcn=1e-10 (relative 1e-5): a centre far from zero against a
    # narrow width -- a motor at 6.04 mm, a peak 0.002 wide -- turns lmfit's
    # step into 3% of the FWHM, and the Jacobian, and so the answer and its
    # errors, coarsen with it. least_squares already uses scipy's.
    fit_kws = {"epsfcn": None} if method == "leastsq" else {}
    return composite.fit(
        y, params, x=x, method=method, max_nfev=max_nfev, fit_kws=fit_kws
    )


def fit_peak(
    xdata,
    ydata,
    model=Model.Gaussian,
    signed=False,
    fwhm=None,
    fraction=None,
):
    """
    Fit Bragg peak with model of choice: Gaussian, Lorentzian, PseudoVoigt.

    Uses lmfit (https://lmfit.github.io/lmfit-py/). The peak sits on a
    sloping line, ``slope * x + intercept``.

    Parameters
    ----------
    xdata : iterable
        List of x-axis values.
    ydata : iterable
        List of y-axis values. Points where either value is NaN or
        infinite are left out of the fit.
    model: enumeration
        fit model: model = Model.Gaussian (default), Model.Lorentzian,
        Model.PseudoVoigt, Model.Lorentzian2 (squared Lorentzian; see
        :func:`lorentzian2`).
    signed : bool
        False (default): lmfit's own guess, with the amplitude held
        non-negative -- a peak, never a dip. True: seeded instead from the
        point furthest from the straight line through the two end points,
        keeping its sign, and the height left free, so a dip fits a
        negative height; solved by :func:`fit_peaks`.
    fwhm : float, optional
        Starting FWHM. By default lmfit's guess, or a tenth of the X range
        when *signed*.
    fraction : float, optional
        Pseudo-Voigt only: hold the Lorentzian area fraction at this value
        rather than fitting it.

    Returns
    -------
    fit : lmfit ModelResult class
        Contains the fit results. See:
        https://lmfit.github.io/lmfit-py/model.html#the-modelresult-class
    """
    xdata, ydata = _finite(xdata, ydata)
    if signed:
        order = np.argsort(xdata, kind="stable")
        xs, ys = xdata[order], ydata[order]
        span = float(xs[-1] - xs[0])
        slope = (ys[-1] - ys[0]) / span
        intercept = ys[0] - slope * xs[0]
        residual = ys - (slope * xs + intercept)
        tallest = int(np.argmax(np.abs(residual)))
        return fit_peaks(
            xs,
            ys,
            [(residual[tallest], xs[tallest], fwhm or span / 10.0)],
            model,
            slope=slope,
            intercept=intercept,
            fraction=0.5 if fraction is None else fraction,
            vary_fraction=fraction is None,
            bounds={"fraction": (0.0, 1.0)},
        )

    peak_mod = model.value()
    background = lmfit.models.LinearModel()
    mod = peak_mod + background
    pars = background.make_params(intercept=ydata.min(), slope=0)
    pars += peak_mod.guess(ydata, x=xdata)
    pars["sigma"].set(min=0)
    pars["amplitude"].set(min=0)
    if fwhm is not None:
        pars["sigma"].set(value=fwhm / _FWHM_PER_SIGMA[model])
    if fraction is not None:
        pars["fraction"].set(value=fraction, vary=False)

    fit = mod.fit(ydata, pars, x=xdata)

    return fit
