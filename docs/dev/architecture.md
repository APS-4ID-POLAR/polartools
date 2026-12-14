# Architecture

Companion to [`CLAUDE.md`](../../CLAUDE.md). Read this before changing how
modules fit together; `CLAUDE.md` has the commands and the house rules.

## Library: data flow

The package is organized around data sources and processing stages.

| Module | Role |
| --- | --- |
| `load_data.py` | Base layer. Reads SPEC, CSV, HDF5, databroker or tiled into pandas DataFrames. Every higher-level module goes through it. |
| `absorption.py` | XAS/XMCD spectra: normalization, background subtraction, dichroism. |
| `diffraction.py` | Bragg peak fitting (Gaussian/Lorentzian/Pseudo-Voigt via lmfit) and HKL conversions. Re-exports `fit_peak` and `Model` from `peak_models.py`. |
| `peak_models.py` | The lmfit peak models (plus a squared Lorentzian) and `fit_peak`/`fit_peaks`. Imports only numpy and lmfit, so the scan viewer gets the fits without `diffraction`'s spec2nexus, xarray and `load_data` (over a second at import). |
| `pressure_calibration.py` | Pressure from Au/Ag diffraction standards; builds on `diffraction.py`. |
| `process_images.py` | Area-detector images: thresholding, curvature extraction, dask for large stacks. |
| `process_flyscan.py` | Flyscan reduction: position stream → per-image x/y/I0, detector file → per-image ROI sum. Addresses files as `{folder}/{stream}/scan_{n:06d}.h5` (`FNAME_FORMAT`). |
| `dichro_maps.py` | Pairs CR/CL flyscans, regrids onto a common grid, differences, aligns, stitches, animates. Builds on `process_flyscan.py`. |
| `master_file.py` | NeXus master files (`*_master.hdf`): listing, streams and fields, `hints`, `read_scan_info`, `read_stream`, baseline and metadata, and the image/spectrum files a master names. |
| `scan_analysis.py` | What the scan viewer computes: mesh grids, dichro (four-quadrant) and lock-in reduction, grouping and averaging of repeats, `curve_stats`, lmfit peak fits (via `peak_models.py`) with uncertainties, curve arithmetic, trends, export. Builds on `master_file.py`. |
| `mca.py` | Vortex MCA cubes: `SpectrumData` (dead time, frame→point map, polarization halves, ROI trends) and the per-point trend / monitor reduction. |
| `image_stack.py` | Area-detector stacks: `ImageData`, `read_scan_channels` (master primary stream by time), `box_series` ROI metrics. |
| `db_scans.py` | MongoDB runs standing in for master files, for experiments whose folder is out of reach (as pydiffit reads them; nothing written to disk). `DatabaseExperiment.update` lists runs from their start/stop documents and one events aggregation; each `DatabaseRun` is registered with `master_file` under its master's real path, answers `read_scan_info` from the documents, and builds its master in memory (apstools `NXWriter`, cut down) when opened. A run without a stop document is *running*: `find_running_run` finds it and `DatabaseRun.refresh` reads its new events and rebuilds its master; `master_file.register_live_run` lists it with a folder's files until its file (or finished run) takes over. Catalog discovery, `files_here`. |
| `manage_database.py` | Import/export databroker data to msgpack or CSV/JSON via `databroker-pack` and `suitcase`. |
| `area_detector_handlers.py` | Databroker asset handlers for Lambda HDF5, Eiger and SPE. |
| `_larch.py` | Hoisted from xraylarch (`finde0`, `index_nearest`) to avoid the heavy larch install. |
| `_pyrixs.py` | Hoisted from pyrixs: 2D image → spectrum (curvature fitting, photon-event binning). |

`_larch.py` and `_pyrixs.py` are upstream re-exports: excluded from ruff,
coverage and autoapi, and not to be reformatted.

### One implementation per calculation

Where the scan viewer and the older loaders compute the same thing, one
function does it and both call it (#135, Phase 4):

- `scan_analysis.raw_absorption`: `ln(I0/I)` or `I/I0`. `absorption.py`
  loaders use it as is; the viewer's `scan_analysis.absorption` masks
  non-finite values on top.
- `scan_analysis.mean_and_error`: mean and standard error (`ddof=1`) of
  stacked repeats. Behind `absorption._mean_over_scans` and the viewers'
  `stack_stats`/`stack_mean`.
- `master_file.read_scan_info`/`scan_x_field`: hints and scan axes, for
  `mca.py` too.

These live in `scan_analysis.py`/`master_file.py`, and `absorption.py`
imports them, never the reverse: importing `absorption` (and so `load_data`,
tiled, apstools, pyplot) would add seconds to the viewers' start-up.

Some pairs stay separate on purpose and say so in their docstrings:
`reduce_dichro`/`reduce_lockin` (readback binning, in-file field pooling) vs
`load_dichro`/`load_lockin` (fixed row order, one scan); `baseline_values`
(mean of before and after) vs `dichro_maps.baseline_value` (before only);
`curve_stats` vs `dichro_maps.peak_fwhm` (half maximum from the curve's range
vs from zero); the image viewer's `[frame, x, y]` vs `process_flyscan`'s
`frame[row, col]`, and inclusive vs half-open Vortex ROIs.

## GUIs

Seven PyQt6 modules in `polartools/gui/`: five vendored from standalone beamline
scripts and ported from PyQt5, plus `xanes.py`. Six are console scripts
(`[project.scripts]`). Modules in `gui/` may import the library; no library
module may import `gui/`, PyQt6 or pyqtgraph (`tests/test_import_boundary.py`).

| Entry point | Module | Opens |
| --- | --- | --- |
| `scan-viewer` | `gui/scan_viewer.py` | Scan browser for a directory of `*_master.hdf`, or an experiment from the database |
| `flyscan-dichro-gui` | `gui/flyscan_dichro.py` | CR/CL flyscan difference maps |
| `xmcd-gui` | `gui/xmcd.py` | Interactive XMCD normalization |
| `xanes-gui` | `gui/xanes.py` | Interactive XANES normalization |
| `spectrum-viewer` | `gui/spectrum_viewer.py` | Vortex MCA spectrum cubes |
| `image-viewer` | `gui/image_viewer.py` | Area-detector image stacks |

**`_scan_viewer_base.py`** (~6300 lines) is the scan browser itself — listing,
field table, plots, fits, XMCD panels, colour maps. What it computes lives in
`master_file.py` and `scan_analysis.py`; it imports each name it uses *by
name*, which is what keeps `scan_viewer.py`'s rebinding working (below). It is what the beamline
runs every day; treat it as load-bearing.

**`scan_viewer.py`** (~950 lines) is a *rebind* of that base, not a fork. It
imports the base and swaps module globals — `SpectrumViewerWindow` so the
browser opens the softglue spectrum viewer, `list_hdf_files` so directories are
listed with `scandir` (0.05 s against 82 s on a 2714-scan directory). Browser
behaviour therefore belongs in the base, where both editions get it; copying a
320 KB file would mean making every later fix twice. A swap only works while
the base looks the name up as its own global: a function in `master_file.py`
calling `read_scan_info` sees the real one, not the swap.
`tests/gui/test_layout.py` checks that every swapped name is still a base
global the browser reads.

**`experiment_dialog.py`** holds the browser's "Open from Database…"
dialog and `DatabaseFollow`, which reads an experiment's runs
(`db_scans.DatabaseExperiment`) in a thread and registers them with
`master_file` in the GUI thread. `master_file` (`open_master`,
`list_hdf_files`, `read_scan_info`, the detector-path lookups) answers for a
registered path from the run, so the browser lists and reads a database
experiment by the same paths as files. Kept out of the base on purpose: the
browser gains only a button, `_choose_experiment`, `_open_database` and the
Refresh hook. It also holds `LiveScan`, which reads the running scan for
scan-viewer's Auto refresh (in `scan_viewer.py`, where Auto refresh lives):
a new scan is selected while the newest is on screen, and a running one is
shown live from the database, files mode or not.

**`spectrum_viewer.py`** (Vortex MCA cubes) and **`image_viewer.py`**
(area-detector stacks, pyqtgraph) are opened by the browser's `Spc` and `Img`
buttons, and also run as `spectrum-viewer` / `image-viewer`. Neither the
Vortex element count nor the dead-time bookkeeping is constant between run
cycles, so both are probed for rather than assumed.

**`xmcd.py`** is deliberately thin; the processing lives in
`absorption.py`. **`xanes.py`** is its single-spectrum counterpart, built
on the same layout, method names and helpers (copied, not shared), plus a
column-file source and a reference overlay. Keep the two in step: a fix to a
helper in one usually belongs in the other. Their tests
(`tests/gui/test_xmcd.py`, `tests/gui/test_xanes.py`) each build a
session-scoped `QApplication`.

The GUI module docstrings are long and carry the reasoning — usually with the
scan numbers that motivated it — behind every default. Read the docstring
before changing a default.

Known gap: `image_viewer.open_hkl_window` does `from hkl_viewer import
HklWindow`, a module that was never vendored, so the HKL-3D feature cannot
work. Tracked separately; leave it alone unless the issue says otherwise.

## Catalog backends

`load_data.py` supports two, selected automatically by `load_catalog()`:

- **databroker** (legacy, MongoDB): `load_catalog("catalog-name")` is tried
  first. Registers the area-detector handlers (`LambdaHDF5Handler`,
  `EigerHandler`, `SPEHandler`) client-side.
- **tiled** (postgres, via `bluesky-tiled-plugins`): falls back to
  `from_profile("profile-name")[tiled_path]` when the name is not a databroker
  catalog. `tiled_path` defaults to `"/raw"`. Handlers are registered
  server-side, so there is nothing to do client-side.

Detection is `_is_tiled(obj)`, which checks `"tiled" in type(obj).__module__`.
Both backends support `cat[scan_id]` integer indexing and
`run.metadata["start"]`.

`manage_database.py` is databroker-only, and `process_images.py` reads
databroker catalogs or NeXus master files; neither supports tiled yet.
