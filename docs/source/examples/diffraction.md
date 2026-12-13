# Diffraction

The `polartools.diffraction` module fits Bragg peaks and helps with reciprocal-
space data. Peak shapes are powered by [`lmfit`][lmfit] (Gaussian, Lorentzian,
Pseudo-Voigt). The module also includes 2D plotting helpers for mesh scans
and a databroker-aware `dbplot` shortcut.

[lmfit]: https://lmfit.github.io/lmfit-py/

## Fitting a single Bragg peak

```python
from polartools.diffraction import fit_peak, Model
from polartools.load_data import load_table

df = load_table(scan=42, source="myfile.dat", folder="/data/2024-1")

result = fit_peak(
    xdata=df["th"],
    ydata=df["apd"] / df["I0"],  # normalize by monitor
    model=Model.PseudoVoigt,
)

print(result.fit_report())
result.plot()
```

`Model` is an enum: `Model.Gaussian`, `Model.Lorentzian`, `Model.PseudoVoigt`,
`Model.Lorentzian2` (a squared Lorentzian, with `amplitude` its area as for
the others). The peak sits on a sloping line. The result is an
`lmfit.model.ModelResult`; its parameters include `center`, `fwhm`, `height`,
`amplitude` (the area) and, for the pseudo-Voigt, `fraction` (the Lorentzian
share of the area), each with a standard error in `.stderr`:

```python
p = result.params
print(f"{p['center'].value:.4f} ± {p['center'].stderr:.4f}")
```

Points where `xdata` or `ydata` is NaN are left out. A few optional keywords
change how the fit starts:

- `signed=True` seeds from the point furthest from the straight line through
  the two end points and lets the height go negative, so a dip fits as
  readily as a peak (by default lmfit guesses and the amplitude is held
  non-negative).
- `fwhm=` gives a starting width.
- `fraction=` holds a pseudo-Voigt's Lorentzian fraction fixed.

```python
dip = fit_peak(df["th"], df["apd"] / df["I0"], signed=True, fwhm=0.05)
```

Several peaks over one shared line are fitted by `fit_peaks`, from given
starting heights, centres and widths; with more than one peak the parameters
are prefixed `p1_`, `p2_`, …:

```python
from polartools.peak_models import fit_peaks

result = fit_peaks(
    df["th"],
    df["apd"],
    seeds=[(1000, 10.2, 0.05), (400, 10.4, 0.05)],
    model=Model.Gaussian,
)
print(result.params["p2_center"].value)
```

These live in `polartools.peak_models` (imported by `diffraction` and by the
scan viewer's fits) and work the same from either.

## Loading scan metadata

```python
from polartools.diffraction import load_info, get_type

# SPEC: a #U user value (here element 1 of KepkoI), a #P motor position, ...
field = load_info(
    42, ["#U", "KepkoI", 1], source="myfile.dat", folder="/data/2024-1"
)
scan_range = get_type(42, source="myfile.dat", folder="/data/2024-1")
```

`get_type` returns the scan type and its parameters (for a mesh: the motors,
`x0`/`x1`/`xint`, `y0`/`y1`/`yint`), which `load_mesh` needs.

## Fitting a series of scans

`fit_series` fits the same peak shape across a range of scans (e.g. a
temperature or field series) and returns a DataFrame of fit parameters:

```python
from polartools.diffraction import fit_series, Model

# scan_series: [start1, end1, step1, start2, end2, step2, ...]
fits = fit_series(
    [100, 119, 1],
    source="myfile.dat",
    positioner="th",
    detector="apd",
    monitor="I0",
    normalize=True,
    var_series="SampK",  # x of the series; omit to number the scans
    model=Model.PseudoVoigt,
    folder="/data/2024-1",
)

# Columns: Scan #, Index, Std Index, Intensity, Std I, Position, Std P,
# Width, Std W
fits.plot(x="Index", y="Position", marker="o")
```

`plot_fit` runs the same fits and plots intensity, position and width against
the series variable. `load_series` returns the scans stacked for a 2D plot,
without fitting.

## Mesh scans (2D maps)

`plot_2d` plots a mesh scan (SPEC `mesh`/`dichromesh`/`hklmesh`, Bluesky
`grid_scan`/`rel_grid_scan`) given its scan number, or a series of 1D scans
against a variable given a scan list:

```python
from polartools.diffraction import get_type, load_mesh, plot_2d

plot_2d(200, source="myfile.dat", folder="/data/2024-1", log=True)

# The arrays behind it, for your own plotting
scan_range = get_type(200, source="myfile.dat", folder="/data/2024-1")
xi, yi, zi, x_label, y_label, z_label = load_mesh(
    200, scan_range, source="myfile.dat", folder="/data/2024-1"
)
```

A cell measured more than once is averaged. `mrange="full"` pads a mesh that
was stopped early with NaN out to the rows it never reached.

For a mesh taken at two retarder settings per point, `load_dichromesh`
returns one map per setting (the lower setting first); `plot_2d` draws both
and their difference:

```python
from polartools.diffraction import load_dichromesh

scan_range = get_type(201, source="myfile.dat", folder="/data/2024-1")
xi, yi, z_low, z_high, x_label, y_label, z_label = load_dichromesh(
    201, scan_range, source="myfile.dat", folder="/data/2024-1"
)
```

## Series of dichro scans

A dichro 1D scan measures every point four times, stepping the retarder
+--+, so its `primary` stream holds each point four times. For a series of
such scans, `plot_2d` reduces each one with
`polartools.absorption.load_dichro` and draws two maps, XAS and XMCD:

```python
plot_2d([1132, 1135, 1, 1139, 1141, 1], source=cat, ycut=[2])

# The arrays behind it
from polartools.diffraction import load_dichro_series

x, y, xas, xmcd = load_dichro_series([1132, 1135, 1], source=cat)
```

This happens automatically when the first scan's metadata hints mark it as
a dichro scan (databroker catalogs and HDF5 master files, `source="hdf5"`),
unless `plot2` is given; `dichro=True` or `False` forces either way, and
SPEC or CSV data need `dichro=True`. In this mode `detector`, `monitor` and
`transmission` choose how the absorption is computed, as in `load_dichro`;
`scale` sets the XAS color limits and `scale2` the XMCD limits, `log`
applies to XAS only, and `normalize` is not used. Cut panels show XAS on
the left axis and XMCD (dashed) on the right. Every scan in the series must
be a 1D dichro scan; a map or a magneto-chiral scan, whose x runs back and
forth, is refused, and a shorter scan (one that was stopped) is padded with
empty cells.

## Quick plotting

`load_axes` infers sensible defaults for the positioner/detector/monitor
from the scan metadata; `plot_data` gives a one-line plot of one or several
scans, fitted with `fit=True`. `dbplot` is the same for a databroker
catalog:

```python
from polartools.diffraction import plot_data, dbplot

plot_data([42, 44, 1], source="myfile.dat", fit=True, folder="/data/2024-1")

# straight from a databroker catalog
dbplot(42, source=db)
```

## Notes

- `fit_series`, `plot_fit` and `plot_data` fit one peak per scan. For several
  peaks over one line use `fit_peaks` (above).
- `monitor` is a column name; with `normalize=True` the detector is divided
  by it before fitting or plotting.
- The scan-list functions accept SPEC-style `[start, end, step]` triplets, so
  you can stitch together discontiguous scan ranges.
