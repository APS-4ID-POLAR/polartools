# XAS / XMCD

The `polartools.absorption` module covers loading and processing of X-ray
absorption spectroscopy (XAS) and X-ray magnetic circular dichroism (XMCD)
scans. It handles edge-step normalization, pre/post-edge background
subtraction, fluorescence over-absorption correction, and the dichroic
combination of ±-field scans.

## Loading single absorption scans

```python
from polartools.absorption import load_absorption

energy, mu = load_absorption(
    10,
    "myfile.dat",
    folder="/data/2024-1",
    monitor="I0",
    detector="It",  # transmission detector
    transmission=True,  # μ = ln(I0 / It)
)
```

For fluorescence:

```python
energy, mu = load_absorption(
    10,
    "myfile.dat",
    folder="/data/2024-1",
    monitor="I0",
    detector="IfluorM",  # fluorescence detector
    transmission=False,  # μ = IfluorM / I0
)
```

For HDF5 master files (`source="hdf5"`), `detector` and `monitor` default to
the ones the scan's own hints name (`hI1` and `hI0` on current files), so
they can usually be left out:

```python
energy, mu = load_absorption(65, "hdf5", folder="/data/2026-3/lineup")
```

The formula is the one the scan viewer uses
(`polartools.scan_analysis.raw_absorption`); the viewer only adds masking of
non-finite points.

## Loading lockin / dichroism scans

For a single lock-in scan (modulated polarization), `load_lockin` returns the
energy, the DC channel and the AC channel with its offset removed, all in raw
counts:

```python
from polartools.absorption import load_lockin

energy, dc, ac = load_lockin(63, "hdf5", folder="/data/2026-3/lineup")
```

For a single dichro scan (the retarder toggled `+ − − +` at each energy),
`load_dichro` returns the energy, XANES and XMCD. A scan stopped part way
through a quadruplet keeps every complete point:

```python
from polartools.absorption import load_dichro

energy, xanes, xmcd = load_dichro(65, "hdf5", folder="/data/2026-3/lineup")
```

## Edge-step normalization

```python
from polartools.absorption import normalize_absorption

mu_norm = normalize_absorption(
    energy,
    mu,
    e0=7112,  # Fe K-edge
    pre1=-150,
    pre2=-30,
    post1=80,
    post2=300,
    post_order=2,
)
```

`normalize_absorption` fits a linear pre-edge and a polynomial post-edge,
subtracts the pre-edge, and divides by the edge step. Returns the normalized
μ on the same energy grid.

If you need the backgrounds separately:

```python
from polartools.absorption import (
    pre_edge_background,
    post_edge_background,
    post_edge_flatten,
)

pre = pre_edge_background(energy, mu, e0=7112, pre1=-150, pre2=-30)
post = post_edge_background(
    energy, mu, e0=7112, post1=80, post2=300, post_order=2
)
mu_flat = post_edge_flatten(
    energy, mu - pre, e0=7112, post1=80, post2=300, post_order=2
)
```

## Fluorescence over-absorption correction

For thick concentrated samples in fluorescence, self-absorption distorts the
spectrum. The hoisted `fluo_corr` (from xraylarch's FLUO algorithm) corrects
it given the chemical formula, edge, and incidence/exit angles:

```python
from polartools.absorption import fluo_corr

mu_corrected = fluo_corr(
    norm=mu_norm,  # edge-step-normalized
    formula="Fe2O3",
    elem="Fe",
    edge="K",
    line="Ka",
    anginp=45,  # degrees from sample surface
    angout=45,
)
```

## XMCD: combining +H / −H scans

```python
from polartools.absorption import process_xmcd, plot_xmcd, save_xmcd

# Average the +H and -H scans, normalize each, and scale the XMCD by its
# edge step.
plus, minus = process_xmcd(
    [10, 12],  # scans taken with +H
    [11, 13],  # scans taken with -H
    "myfile.dat",
    xmcd_kind="dichro",  # or "lockin"
    load_parameters=dict(
        folder="/data/2024-1", monitor="I0", detector="IfluorM"
    ),
    normalization_parameters=dict(
        e0=7112, pre_range=[-150, -30], post_range=[80, 300]
    ),
)

# Quick look
plot_xmcd(plus, minus)

# Save to a header-stamped column file
save_xmcd(
    plus, minus, "Fe2O3_xmcd.dat", header="# sample=Fe2O3, T=10K, B=±1T\n"
)
```

`process_xmcd` returns two dicts, one per field direction: the output of
`normalize_absorption` with an `"xmcd"` array added. Points that are NaN in
the averaged scans are dropped before normalizing. For `xmcd_kind="lockin"`
the XMCD is also divided by the lock-in conversion factor, `lockin_factor`,
which defaults to 87 as in the XMCD GUI. Earlier versions did not divide, so a
lock-in call that leaves `lockin_factor` out warns; pass it explicitly (`1.0`
for the old numbers) to silence the warning.

The two field directions need not share an energy grid. `save_xmcd` (and
`xmcd_average`, which returns the same columns as a dict) interpolates the −H
data onto the +H energies and leaves NaN where they do not overlap. This is
the same code path the XMCD GUI uses, so both give the same numbers.

## Bulk processing many scans

`load_multi_xas`, `load_multi_dichro`, and `load_multi_lockin` take a list of
scans, interpolate them onto the first scan's energies and average them. Each
point's error is the standard error of the mean (sample standard deviation,
`ddof=1`, over the square root of the number of scans), NaN where fewer than
two scans are finite. The scan viewer's averaged curves use the same
arithmetic and draw it as error bars.

```python
from polartools.absorption import load_multi_xas

energy, mean_mu, mu_error = load_multi_xas(
    [10, 11, 12, 13, 14],
    "myfile.dat",
    folder="/data/2024-1",
    monitor="I0",
    detector="IfluorM",
    transmission=False,
)
```

## See also

- [`xmcd-gui`](xmcd_gui.md) — interactive PyQt GUI for the XMCD workflow above
- [`xanes-gui`](xanes_gui.md) — interactive PyQt GUI for XANES normalization
- [Loading data](load_data.md) — how `source=` is resolved
