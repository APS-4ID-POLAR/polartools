# Image processing

The `polartools.process_images` module reduces area-detector images (Lambda,
Eiger, Princeton SPE) to emission spectra: it loads and cleans the images,
fits the curvature of the spectrometer's iso-energy line, and integrates
along it.

## Loading images

From a databroker catalog:

```python
from polartools.load_data import load_catalog
from polartools.process_images import load_images

cat = load_catalog("lambda250k")

# Every image of the scan(s), averaged into one.
image = load_images([276], cat, "lambda250k_image")

# One image per point, with the positioner's values.
images, arot = load_images(
    [276], cat, "lambda250k_image", positioner="rxes_motors_arot"
)
```

Or from NeXus master files on disk. Each master records the file each
detector wrote (`lamb: lamb/scan_000322.h5`), and the images are read from
the one the detector key names:

```python
image = load_images([322], "hdf5", "lamb", folder="/data/2026-3/sample")
```

Several scans are averaged together. `cleanup` removes bad pixels before
`normalize` divides each image by a monitor:

```python
image = load_images(
    [276],
    cat,
    "lambda250k_image",
    cleanup={"threshold": (100,)},  # pixels above 100 counts become NaN
    normalize="Ion Ch 4",
)
```

`cleanup` can also run a custom function, `{"function": (myfunc, (arg1,))}`,
called as `myfunc(images, arg1)`. `clean_threshold(images, 100)` is the
threshold on its own.

## Curvature fitting

The spectrometer projects each emission energy onto a curved line on the
detector. `get_curvature` fits it as `y = a·x² + b·x + c` and returns
`[a, b, c]`:

```python
from polartools.process_images import get_curvature

curvature = get_curvature(image, binx=64, plot=True)
```

It takes a NumPy or dask image. `binx` is the bin size along the curve, and
must leave at least three bins; `plot=True` draws the fit over the image. `c`
only positions that line on the plot; extraction ignores it.

## Image → spectrum

```python
from polartools.process_images import get_spectrum, get_spectra

spectrum = get_spectrum(image, curvature, biny=2)  # (pixels, 2)
spectra = get_spectra(images, curvature, biny=2)  # one per image
```

If there's no clean line to fit a curvature against, leave `curvature` out
(it defaults to `None`): the images are then integrated straight along the
vertical direction.

## RXES and RXES-MCD

`process_rxes` loads, cleans and extracts in one call:

```python
from polartools.process_images import process_rxes

spectrum = process_rxes([276], cat, "lambda250k_image", curvature)
spectra, arot = process_rxes(
    [276],
    cat,
    "lambda250k_image",
    curvature,
    cleanup={"threshold": (100,)},
    positioner="rxes_motors_arot",
)
```

For dichroism, each point is a cycle of 4 images in +−−+ helicity order.
`process_rxes_mcd` returns the average RXES and the difference between
helicities:

```python
from polartools.process_images import process_rxes_mcd

rxes, mcd = process_rxes_mcd([276], cat, "lambda250k_image", curvature)
rxes, mcd, arot = process_rxes_mcd(
    [276], cat, "lambda250k_image", curvature, positioner="rxes_motors_arot"
)
```

An aborted scan can stop part way through a 4-image cycle; the incomplete
cycle is dropped with a warning. Both functions read master files the same
way `load_images` does: pass `"hdf5"` and `folder=...`.

## Detector handlers

For databroker scans, the relevant asset handlers are registered automatically
by `polartools.load_data.load_catalog`. The `polartools.area_detector_handlers`
module defines:

- `LambdaHDF5Handler` — Lambda 250k frames in HDF5
- `EigerHandler` — Eiger frames in HDF5
- `SPEHandler` — Princeton SPE files

You generally don't need to interact with these directly.

## See also

- [Database management](manage_database.md) — exporting image-bearing scans
