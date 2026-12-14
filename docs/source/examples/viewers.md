# Scan viewers

Three PyQt6 windows for looking at the files `MyNXWriter` leaves in a data
directory: a scan browser, a fluorescence-spectrum viewer, and an image-stack
viewer. They were developed at the beamline as standalone scripts and are now
part of the package, so they install and update with everything else.

The browser opens the other two itself; each also has its own console script
(`spectrum-viewer`, `image-viewer`).

```bash
scan-viewer [directory]
```

With no argument it starts in the current directory.

## The scan browser

`scan-viewer` lists every `*_master.hdf` in the directory that carries Bluesky
scan metadata — one row per scan with its number, plan, motor, range, points
and count time, filled in as the listing is read rather than on selection.
Detector image files, whether beside the masters or in a per-detector
subdirectory, are not listed as scans; instead an **Img** tick marks the scans
whose images were found on disk.

Select one scan, or ctrl/shift-click several, and they are overlaid:

- **Stream box** — picks which of `entry/instrument/bluesky/streams` to show.
  Most scans only record `primary`; a dichro scan also writes the XAS and XMCD
  it computed to `dichro_monitor` and opens on that.
- **Field table** — X / Y / Norm ticks drive the plot. X and Norm take one
  field each, Y any number. They start on whatever the scan's own `hints`
  nominate, so a scan plots itself the way it was meant to be read. Norm
  starts clear, because normalizing rescales every number on the plot and in
  the statistics table. Selecting a different kind of scan re-reads X and Y
  from its hints, but Norm carries over: a monitor you ticked stays ticked,
  and one left clear stays clear.
- **log(mon/det)** — plots the absorption rather than a plain ratio, which is
  what makes a transmission XAS scan readable straight off `primary`.
- **Statistics, Integrate, Fit** — max, min, half-max centre and FWHM per
  curve; trapezoidal and background-subtracted areas; and peak fitting
  (Gauss, Lorentzian, Lorentzian², pseudo-Voigt) over a sloping line, with
  centre, FWHM, height, area and R² reported per curve. The fits are lmfit's,
  and every fitted value but R² comes with its one-sigma uncertainty — shown
  as `value ± error` in the table, written beside each value in the export,
  and drawn as error bars on the trend plot. A pseudo-Voigt also reports its
  *eta*, the Lorentzian share of the area (lmfit's `fraction`). **Multi** fits
  several peaks at once over one shared line, each peak with its own errors.
- **Show dY/dX** — overlays each curve's derivative and moves the fit onto it,
  which is how a knife edge or an absorption edge becomes measurable.
- **Log X / Log Y** — beside the plot toolbar, put either axis on a log
  scale (the right-hand Y axes too). Points at or below zero are left out.
  On a colour map (grid scans, Plot 2D) Log Y puts the colour scale on a
  log scale instead — symmetric for signed maps such as XMCD — and Log X
  is switched off.
- **XMCD panels** — reduces the selected scans to XAS, XMCD, XMuCD and XNCD
  against energy, grouping each energy's points into the four
  (polarization, field) quadrants. Lock-in XMCD and XNCD are half the
  difference and sum of the two fields' AC signals, so they mean what the
  dichro panels and `polartools.absorption.xmcd_average` mean.
- **Average scans** — replaces repeats of one measurement with their mean,
  row by row, drawn with error bars (the standard error over the repeats,
  `ddof=1`) and exported as an `err[...]` column beside the mean.
- **Remove spikes** — drops points taken while the beam was gone, judged by
  the monitor against its own scan's median. Only lone points go; a stretch of
  dead points is a beam-down run and is left visible. A dead first or last
  point counts as lone.
- **Two-motor grid scans** are drawn as colour maps instead, one per ticked Y
  field, with **Clip map scale** for the odd wild cell and **Center on 0** for
  signed channels in a diverging colormap. Selected grid scans over the same
  two motors — a map finished by a second scan started where the first
  stopped — go on one map, and a cell measured by more than one of them is
  their average.
- **Plot 2D** — the row under the field table stacks a series of 1D scans
  into a colour map in the main plot, drawn like a grid scan: one row per
  scan, X the ticked X field, the colour each ticked Y field (normalized as
  in the plot), and Y the **Parameter** — the field that was stepped from
  scan to scan, such as a temperature, a magnet field or a motor. Opening
  the Parameter drop-down lists the fields of the stream and of the baseline
  that vary across the chosen scans (holding still inside each), most
  clearly stepped first; left empty, Plot 2D takes the first of them. The
  list always ends with **(index)** — rows 1, 2, 3 in the order of the
  Scans box, used when nothing varies, e.g. repeats of one scan — and
  **(scan number)**. **Scans** takes
  `from, to, step` triplets as `plot_2d` does (`69, 98, 1, 104, 109, 5`);
  selecting scans in the listing writes them into the box, and they join
  its history once Plot 2D is pressed; picking an entry from the history
  selects those scans in the listing. Clip map scale, Colour and Center on
  0 apply as to any map, changing the ticks redraws it, and clicking a scan
  in the listing goes back to plotting the selection. Scans at the same
  parameter value (to 0.1% of its span) are averaged into one row; relative
  scans centred in different places share one X axis. On `dichro_monitor`
  this maps XAS and XMCD. Like `plot_2d` for a series, but read from the
  master files.
- **Text size** — Ctrl+= (or Ctrl++) and Ctrl+- make all the text larger or
  smaller, widgets and plots together, the window growing or shrinking with
  it, and Ctrl+0 goes back to normal. The
  size is remembered between sessions. Buttons and headings are bold; the
  rest, the plots included, is normal weight.
- **Pts** in the listing shows the planned points, and for a scan stopped
  early how many were recorded: `13/89`, or `16/101x101` for a grid.
- **Auto refresh** adds scans to the listing as they land, so the browser can
  be left open during a run. A scan whose file is still being written gets a
  row with blank cells rather than being dropped. While the newest scan is
  the one selected, each new scan is selected and plotted as it arrives.
  Where the beamline database can be reached, a scan that is still running
  is shown live: its file is only written once it ends, so until then it is
  read from the database every 2 s, listed under the name its file will
  have, and replotted as points come in. Once the file is written, it takes
  over. Where the database cannot be reached, Auto refresh says so once
  and works from the files alone.
- **Baseline… / Metadata…** — open windows for one selected file at a time.
  Baseline shows each baseline field before and after the scan. Metadata
  shows the run-start metadata in `entry/instrument/bluesky/metadata` (plan,
  arguments, hints, versions, session state, ...). The writer stores dict and
  list values as YAML text, and this window opens them back up as trees, with
  numpy arrays decoded. A filter box finds a key or value anywhere in the
  tree.

### Opening an experiment from the database

**Open from Database…** lists the experiments in the beamline's database and
opens the one you pick. The database is chosen from the MongoDB databroker
catalogs on this computer; the one you used last comes first, otherwise
`4id_polar`. The list can be limited to runs from the past month, three
months or year, and filtered by experiment, folder or sample. Its last column
says how each experiment will be read:

- **files** — this computer sees the experiment's folder, so it opens
  exactly as **Open Directory…** would. Reading the files is the fast path.
- **database** — the folder is out of reach (`/gdata` is not mounted
  everywhere), so the scans are read from the database, as pydiffit reads
  them. The list comes from the runs' documents (a few seconds for an
  experiment of 470 scans), and a scan's master file is built in memory when
  you select it (about 0.2 s). Nothing is written to disk. The PAD and Vortex
  files are looked for where the run recorded them, so **Img** and **Spc**
  work wherever those files are reachable.

An experiment read from the database stays in step with it: **Refresh**,
**Auto refresh** and reopening it (also after a restart) add new scans. With
**Auto refresh** on, a scan that is still running is shown live as well.
Exports go to
`~/scan-viewer-exports/<experiment>/<folder>`.

From Python, the same experiments are listed by
`polartools.load_data.list_experiments` and opened as a catalog by
`load_experiment`.

:::{note}
Read the module docstrings for the full behaviour — they are long and they
explain *why* each default is what it is, usually with the scan numbers that
motivated it. They are reproduced in the
[API reference](../api/polartools/index.rst).
:::

## The spectrum viewer — `Spc`

The multi-element silicon-drift (Vortex) detector does not write its MCA
spectra into the master file. They go into a file of their own, named in
`entry/instrument/bluesky/metadata/detectors_file_relative_path`:

```text
vortex: vortex/scan_000055.h5
```

holding `entry/data/data` shaped `(frames, elements, bins)`. The browser's
**Spc** button opens that file for the selected scan. It can also be opened
directly:

```bash
spectrum-viewer path/to/scan_000055_master.hdf
```

Both the master file and the spectrum file itself are accepted — the master is
resolved to its companion.

Neither the element count nor the dead-time bookkeeping is constant between
run cycles, so both are read from the file. Dead-time correction
(`corrected = raw * DTFactor`, or `ICR / OCR` on older files) is **on by
default**, against this package's general habit of showing what was recorded:
on one test scan element 3 runs 8–33% dead while element 6 runs 0.2%, so seven
raw curves in a window meant for comparing elements state a wrong conclusion
about the hardware rather confidently. The checkbox turns it off.

The **Combine** box handles scans that took more than one frame per point, and
`vortex_total_el1` / `vortex_total_el7` are offered as monitors. On softglue
scans `sgz_vortex_histdma_hist` is offered as well: the softglue's own I0 for
each state, so odd (plus) frames are divided by its column 0 and even (minus)
frames by its column 1. With that monitor the window reduces exactly as the
beamline's `process_vortex_xmcd` does: summed elements become their mean,
**Sum** is the mean of the plus and minus ratios (the XAS), and **Odd − even**
is the XMCD. The spectra
can be divided by the monitor too: the **/ monitor** tick beside Log Y uses the
monitor picked for the ROI trend. Each spectrum is divided by the monitor
summed over the same frames, and under a contrast each half by its own.

It also handles slow dichro scans: one frame per point, with the retarder
flipped from point to point. These are scans whose hints read
`polarization: dichro`. For them Combine offers **Sum**, **Dichro (plus −
minus)**, **Plus pol.** and **Minus pol.** Plus is the larger reading of the
polarization field and minus the smaller. That field is picked automatically
from `pr{2,1,3}_pzt_localdc` or `pr{1,2,3}_th`, whichever toggles, and can be
changed in the **Pol.** box. The rows taken at one energy (four, `+ − − +`,
on the usual scans) become one point of the ROI trend. This re-does the
scan's `dichro_monitor` reduction over an ROI of your choosing: normalised,
Sum is the XAS and Dichro the XMCD. If a scan has several frames per point
and also reads `polarization: dichro`, the odd/even split is the one used.

The trend can plot fitted peak areas instead of the ROI's counts. **Fit
peaks…** opens a separate Peak fit window. Set a fit window, add peaks (by
clicking, or **Find peaks**, which also finds shoulders), choose a background,
and press **Fit**. Every element of every scan is fitted on its own summed
spectrum, with a residual plot to judge the fit. Tick **Use** for the peaks
whose summed area the trend should plot; peaks left unticked still take their
share of an overlap. **Signal** then switches the trend between *ROI sum* and
*Fit area*. The peak shapes are fitted once and held fixed, so each frame's
area is a linear projection that totals over points, polarization halves and
monitors exactly as ROI counts do. That suits fluorescence lines, not the
elastic line of an energy scan, which moves. Fitting pays where lines overlap
or the background is polarization-dependent or sloped. On an isolated line a
background term makes the result noisier than an ROI.

## The image viewer — `Img`

Area-detector frames are likewise written outside the master file, by one of
two writers — the pvapy streaming consumer (a sibling file named in
`pva_streaming`) or an areaDetector plugin (a per-detector subdirectory, named
in `detectors_file_relative_path`). The viewer resolves either, and falls back
to deriving `pva_<stem>.h5` when the master records neither.

```bash
image-viewer path/to/pva_tise2_2_00006.h5 [more.h5 ...]
```

Built on pyqtgraph: pan/zoom, level and colormap control, rectangular ROIs
with live sums, and per-frame metadata (`entry/data/metadata/ca/<pv>` from
pvapy, `entry/instrument/NDAttributes/<name>` from areaDetector) plotted
against frame number. Several files can be opened side by side with ROIs
shared between the panels.

Compressed frames (LZ4, bitshuffle) need `hdf5plugin`, which is a dependency
of the package and imported for its codec registration.

## From a notebook

The reading and reduction behind the three windows are ordinary library
modules, importable without Qt:

| Module | What the viewers use it for |
| --- | --- |
| {mod}`polartools.master_file` | listing, `read_scan_info`, `read_stream`, baseline and metadata, finding the `Img`/`Spc` files |
| {mod}`polartools.scan_analysis` | mesh grids, dichro and lock-in contrasts, averaging repeats, peak statistics and fits |
| {mod}`polartools.peak_models` | the lmfit peak models and fits under those (`fit_peak`, `fit_peaks`) |
| {mod}`polartools.mca` | `SpectrumData` and the spectrum viewer's trend |
| {mod}`polartools.image_stack` | `ImageData` and box-ROI metrics |

```python
from polartools import master_file

info = master_file.read_scan_info("scan_000025_master.hdf")
columns = master_file.read_stream("scan_000025_master.hdf", ["preamp1_count"])
```

These are the functions the windows call, so a notebook gets the same numbers.

## Troubleshooting

**The window never appears, and the terminal says `Could not load the Qt
platform plugin "xcb"`.** Missing X11 system libraries — see
[Qt system libraries on Linux](../installation.md).

**A scan is missing from the listing.** Only files carrying Bluesky scan
metadata are listed. A detector file, or a master written by something other
than `MyNXWriter`, is skipped on purpose.

**`Spc` or `Img` is greyed out or finds nothing.** The companion file is
resolved relative to the master's own directory, because the paths recorded
inside name the filesystem the scan was taken on — which a copy of the data is
not. Keep the subdirectory layout intact when copying data off the beamline.

## See also

- [XMCD GUI](xmcd_gui.md) — interactive XMCD normalization
- [XANES GUI](xanes_gui.md) — interactive XANES normalization
- [Flyscan dichroism](flyscan_dichro.md) — the post-scan flyscan viewer
- [Image processing](process_images.md) — the scriptable image reduction API
