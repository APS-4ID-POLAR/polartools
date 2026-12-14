# Quickstart

A short tour of `polartools`: load a scan, look at it, fit a peak.

In a hurry, and the data is a directory of `*_master.hdf` files? Run
`scan-viewer` in it and everything below is a few clicks instead — see
[Scan viewers](examples/viewers.md).

## Load a SPEC scan into a DataFrame

```python
from polartools.load_data import load_table

table = load_table(scan=10, source="my_spec_file.dat", folder="/data/2024-1")
table.head()
```

`load_table` is the universal entry point — pass it a SPEC file, an HDF5 file,
a CSV folder, a databroker catalog, or a tiled catalog and it returns a pandas
`DataFrame` with the scan's data columns.

## Plot it

```python
import matplotlib.pyplot as plt

ax = table.plot(x="Energy", y="IfluorM/I0", marker=".")
ax.set_xlabel("Energy (eV)")
ax.set_ylabel("normalized fluorescence")
```

## Process an XMCD scan

```python
import matplotlib.pyplot as plt
from polartools.absorption import process_xmcd

plus, minus = process_xmcd(
    [10],  # +H scans
    [11],  # -H scans
    "my_spec_file.dat",
    load_parameters=dict(
        folder="/data/2024-1",
        monitor="I0",
        detector="IfluorM",
        transmission=False,
    ),
)
plt.plot(plus["energy"], (plus["xmcd"] - minus["xmcd"]) / 2)
```

## Fit a Bragg peak

```python
from polartools.diffraction import Model, fit_peak
from polartools.load_data import load_table

df = load_table(scan=42, source="my_spec_file.dat", folder="/data/2024-1")
result = fit_peak(df["th"], df["apd"] / df["I0"], model=Model.PseudoVoigt)
print(result.fit_report())
result.plot()
```

## Where to next

- [Load data](examples/load_data.md) — every supported source backend, with examples
- [XAS / XMCD](examples/absorption.md) — normalization, dichroism, edge-step
- [Diffraction](examples/diffraction.md) — peak fitting, peak series, HKL conversions
- [Scan viewers](examples/viewers.md) — `scan-viewer` and the spectrum and image windows
- [Flyscan dichroism](examples/flyscan_dichro.md) — CR/CL difference maps, in the GUI and scripted
- [API reference](api/polartools/index.rst) — full function-by-function reference
