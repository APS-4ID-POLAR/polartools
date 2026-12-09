"""Browse a directory of Bluesky scans and plot them.

For each ``*_master.hdf`` file written by ``MyNXWriter``
(``callbacks/nexus_data_file_writer.py``), this shows:

- a scan listing on the left -- one row per scan giving its number, plan,
  motor, range, points and count time -- filled in as the directory is listed,
  without having to select anything. Only files carrying Bluesky scan metadata
  are listed; the detector image files, whether beside the masters or in a
  per-detector subdirectory, are not. Every column can be
  dragged to a different width. The leading part of whatever is selected -- the
  name up to the scan number, given once however many scans of that series are
  picked -- is shown above the plot. An "Img" tick marks the
  scans whose detector images were found on disk. Click (or
  ctrl/shift-click for several) to open one or more scans; Refresh picks up
  new/changed files without losing the current selection,
- one of the scan's ``entry/instrument/bluesky/streams``, chosen from the
  Stream box, with a field table under it whose X / Y / Norm ticks drive the
  plot -- X and Norm take a single field each, Y any number. An
  ``EPOCH`` entry (seconds past the UNIX epoch, one per point) joins the real
  fields wherever the file records it. Most scans record only ``primary`` and
  the box has nothing to choose between; a dichro scan also writes the XAS and
  XMCD it worked out to ``dichro_monitor``, and is shown on that stream, since
  that reduced result is what it was run for. Picking a stream by hand keeps it
  across scans that have it. X and Y start on what the scan's own ``hints``
  metadata nominates -- the axis it scanned for X (the ``EPOCH`` column for a
  plan that moved nothing) and the one signal per detector worth looking at
  for Y -- so a scan plots itself the way it was meant to be read as soon as
  it is selected. Norm starts clear: the hints name the monitor the scan
  counted against, but normalizing rescales every number on the plot and in
  the statistics table, so a scan opens showing what it recorded and the tick
  is yours to make. The scan
  that leads the selection decides, and decides again whenever the kind of
  scan changes -- the columns on offer, or which of them the scan asks for.
  Step along a run of lineup scans and the ticks made on the first stand for
  the rest, which is the comparison they were made for; open something else
  and X and Y are read back from that scan's own hints, so nothing you
  ticked an hour ago, on a scan since forgotten, is still deciding what you
  are looking at now. Norm is the exception: a monitor you ticked stays
  ticked across a change of kind, and one left clear stays clear, because
  normalizing is a choice about the whole selection rather than about the
  scan that happens to lead it. (``hints``
  describes ``primary``; a reduced stream brings its own defaults instead.
  The stream itself is the exception, and is kept when picked by hand.)
  Curves are overlaid across every selected file, optionally normalized by
  dividing each Y field by the monitor field -- or, with "log(mon/det)"
  ticked, by taking log(Norm / Y) instead, which is the absorption a
  measurement through the sample asks for and is what makes a transmission
  XAS scan readable straight off ``primary`` rather than only through the
  reduced panels below. The two forms are the same button in both places,
  so a curve and a panel of one measurement cannot come out in different
  units; it starts unticked, and a plain ratio is what a Norm tick gives
  until it is set. Pressed with no Norm ticked it ticks the monitor the scan
  hints, which is the one place that hint is read -- the Norm column itself
  still starts clear, so a scan opens showing what it recorded, but the
  button a transmission measurement wants is one press rather than two.
  A colour map normalizes the same way. A field a stream keeps on its
  own scale is drawn against a right-hand Y axis coloured to match -- XMCD,
  being a difference often a percent of the XAS it rides on, would otherwise
  be flattened into the axis. "Right scale" sends whole scans there by hand,
  for the other reason two curves fail to compare: two runs of one channel
  offset from each other by more than either one's own swing sit at two
  heights in a frame stretched to hold both, so their shapes -- which is what
  the comparison is about -- are read nowhere near each other. Given its own
  scale each fills the frame and the two superimpose. Sending every scan
  there would leave nothing to compare against, so that does nothing. A
  magneto-chiral scan (``macros_other_scans.py``) steps a second positioner -- the magnet current
  -- inside the scanned one, so its reduced stream holds one XAS/XMCD pair per
  step, which drawn as a single curve runs back and forth across the plot. It
  is split into one curve per step instead, and with more than one Y field
  each gets a plot of its own, stacked above the next and sharing the X axis;
  the "Average repeats" button gathers the steps that sat at one field (a
  pattern of [1, -1, -1, 1] measures each twice) into a curve each. A
  fixed-polarization scan has no reduced stream at all -- it steps the
  polarization and the magnet as two grid axes of its own, so ``primary``
  holds every setting itself -- and is split the same way, along both axes at
  once, from the raster the scan declares. Declares and the data bears out: a
  magneto-chiral scan's ``primary`` carries sub-measurements its declared
  shape does not describe, so a period taken there on trust would draw two
  polarizations as one curve. Either way those curves are the raw absorption,
  and what the measurement was for is the four contrasts the "XMCD panels"
  button reduces them to: XAS, XMCD, XMuCD and XNCD against energy, four
  panels stacked, every selected scan overlaid in its own colour. The points
  taken at one energy are grouped into the four (polarization, field)
  quadrants, which separates the terms of ``mu(p, B) = A + C*p + D*B + E*p*B``
  -- the grouping, the tolerances and the four combinations are those of the
  beamline's own ``xmucd_reduce.py``, reproduced here rather than imported
  because it lives in a per-cycle data directory. XNCD is the field-even
  combination and should sit at the noise floor, so the status bar reports
  its rms beside XMuCD's: when it does not, the polarization average is not
  cancelling XMCD and the magneto-chiral signal is contaminated. The reduction
  reads ``primary`` whatever the Stream box shows -- a dichro scan opens on
  its reduced stream, which records no retarder column -- and the axis label
  names the stream it used. The Detector and Monitor boxes beside the button
  say which pair to divide, a choice the Y and Norm ticks cannot stand in for
  since a scan's hinted detector is not always one that was live, and
  "log(mon/det)" switches between a transmission measurement and a plain
  ratio -- the same button, and the same state, that the Norm tick above
  uses, so the panels open on a plain det/mon and a transmission run is
  ticked into the log once for both. "Remove spikes" drops the points the beam was gone for, in the
  panels and in the curves alike. The monitor reads a fraction of a percent
  of its usual at such a point and every channel goes with it, so it holds no
  measurement -- yet it plots like any other, and reduced it is worse than
  that, since the reduction averages the raw points sharing an energy and one
  dead point of four becomes the whole energy's answer: on scan 239 one such
  point stretches the XMuCD panel from 0.026 to 0.511, twenty times the real
  figure and the largest feature on it. The test is the monitor against its
  own scan's median, which is not a judgement call -- over the 988 scans here
  that carry one, the worst live point sits at 0.84 of its median and the
  best dead one at 0.02, so any cut inside that fortyfold gap draws the same
  line. Only lone points go: where the beam was down for a stretch, as in
  scan 244's 265 consecutive points, that is the run and not a spike, and the
  scan goes on showing it. What goes leaves a gap rather than a guess,
  nothing being interpolated into a place nothing was measured, and because
  the points are dropped before the reduction rather than after it the panels
  keep their energies -- the affected bin simply averages the points that did
  have beam. Reading the monitor is also what keeps a real one-point feature:
  index 80 of scans 239 and 242 is a thirteen-sigma excursion at one energy,
  but its monitor is healthy and all four of its raw points agree, which
  makes it a monochromator glitch and the filter leaves it alone. A colour
  map is left out, a raster's wild cells being what "Clip map scale" below is
  for. A two-motor grid scan is instead drawn as a colour map over the two
  motors, one per ticked Y field, side by side on shared axes and each with
  its own colour scale. Several selected grid scans over the same two motors
  go on one map: scan 39 of Ryan_26-3/sro was stopped at h = 0.985 and scan
  41 started again there, so apart they are two halves of one picture. A
  cell more than one of them measured -- the 52 of that shared row -- is
  their average, and the heading says how many there were; scans over other
  motors are left out with a note. A dichro mesh
  scan's XAS and XMCD cover the same area but not remotely the same range, so
  one shared scale would wash the XMCD out. Those two are mapped off the
  scan's reduced stream, which holds one point per mesh position: primary has
  both polarizations at every position, so a map of it can only show one of
  them. The reduced stream carries averaged readbacks and no setpoint
  alongside, so where they wander off the raster -- scan 280's by a part in
  two hundred of a step -- they are gathered back onto the one the scan
  declares. (A grid scan declares itself in
  its ``hints``, which is also what keeps a magneto-chiral scan -- two
  positioners as well, but the inner one a setting rather than a coordinate --
  on the split curves above.) Where one or two wild cells -- a detector
  glitch, a corner where the beam ran off the sample -- stretch a scale over a
  range nothing else occupies and leave the rest of the map one flat shade,
  the "Clip map scale" button keeps the most extreme cells at each end out of
  the scale: they saturate, the colour bar grows an arrow at each end it cut,
  and the statistics below still report the true extremes. The box beside sets
  how much goes, starting at half a percent -- a spike or two needs no more
  than that, a map still washed out can take a good deal more -- and each map
  is cut by its own cells, so clipping a spiky one leaves the one beside it
  alone. The amount is asked for rather than worked out because the rules that
  judge outliers for themselves mistake a lineup peak for one. The colour box
  beside that picks the map they are drawn in; left on "Automatic" each panel
  chooses for itself, which means a diverging seismic for a signed channel
  like a mesh scan's XMCD -- where zero is a value the sample has and which
  side of it a cell falls on is the result -- and an ordinary viridis for
  everything else, XAS included, that merely runs from less to more. A
  diverging map is read by where its middle colour falls, so "Center on 0"
  widens such a scale to whichever end reaches further and puts white at
  zero; fitted to the data instead, white lands wherever the range happens to
  centre, drawing signal as though there were none. It applies only to the
  maps actually drawn in a diverging scale, so the ordinary ones are left as
  they are. The
  "2D map"
  button turns the map off to plot the raster as an ordinary X-Y curve, zoomable by dragging (via the
  plot toolbar's rectangle-zoom tool; "Log X" and "Log Y" beside it put
  either axis on a log scale, leaving out what is at or below zero), with a
  peak-statistics table (max,
  min, half-max center and FWHM) below the plot for each curve shown, and
  a "Show dY/dX" toggle that overlays each curve's numerical derivative on
  a further Y axis, stepped outward when a right-hand axis is already there.
  That toggle gives the table a second row per curve, directly under the
  first, with the same statistics taken on the derivative -- which is what
  carries the answer on a knife edge or an absorption edge, where the curve
  rises to a plateau and so has no peak of its own to measure,
- an "Integrate" toggle giving the table two further columns, the
  trapezoidal area under each curve and the same above a straight line
  joining its first and last points. On repeats of one rocking curve the
  area compares them where the peak height does not -- scans 32 to 38 of
  TiSe2 spread 21% in height against 15% in area -- and the gap between
  the two columns is the sloping background, which there is 9 to 15% and
  a different share in every scan. It works on the reduced panels too,
  where the integral of XMCD over the edge is the sum-rule quantity,
- a "Fit" toggle with a shape beside it -- Gauss, Lorentzian, Lorentzian
  squared or pseudo-Voigt, the last a Gauss and a Lorentzian blended at
  one shared width in a proportion fitted along with the rest and
  reported as "Fit eta", the Lorentzian share of the area (lmfit's
  ``fraction``), 1 the pure Lorentzian and 0 the pure Gauss --
  fitting ``peak + m*x + c`` to every curve on screen, drawing
  the model over the data in the curve's own colour and giving the table
  five further columns: the fitted centre, FWHM, height and area, and an
  R2, with eta a sixth for the one shape that has one. The fits are
  lmfit's (``polartools.peak_models``), the same engine as
  ``diffraction.fit_peak``, and every fitted value but R2 is shown with
  its one-sigma uncertainty, "0.0447 ± 0.0003", in the cell, the export
  and as error bars on the trend. The price, agreed for the error bars,
  is speed: over 192 single fits of the lineup directory's scans 31 to
  171 a single peak takes a median 7.5 ms against the scipy fit's 0.9,
  and "Multi" 42 ms against 11 (a pseudo-Voigt at two peaks 280 against
  42).
  Where the "Center"/"FWHM" columns interpolate half-max crossings between
  two points, the fit uses every point at once, which is what the repeats
  ask for: over scans 32 to 38 the crossing width spreads 78% of its
  smallest value and the fitted one 62%. "Fit area" is likewise the
  integrated intensity of the peak alone -- height x FWHM x a constant of
  the shape, exact over the whole line rather than a trapezoid over the
  points -- so it is not the "Net area" of "Integrate" and does not match
  it (2219 against 2791 on scan 32). It is reckoned over the whole line
  on purpose, so that the same peak swept wider reports the same
  intensity; the Lorentzian pays for that with 6 to 11% of its area in
  tails past the ends of the scan, the pseudo-Voigt with whatever share
  of that its fitted eta asks for -- 4 to 7% at equal heights -- where
  the Gaussian has nothing worth printing and its square under 1%. The
  background is always a sloping line because on those scans it
  genuinely slopes -- 1754 counts at the left edge against 476 at the
  right on scan 32 -- and fitting it
  lifts the mean R2 of the whole curve from 0.957 to 0.980 for a Gauss
  (0.976 for a flat offset, so it is the slope and not merely a pedestal
  that is being bought). The shape barely moves the centre (0.0005 degrees
  across all four on scan 32) and moves the width a great deal (0.039 to
  0.045), so it is a width control more than a position one. Read R2
  first, and note that it is reckoned on the peak alone with the fitted
  line taken off both sides: against the raw curve the line explains most
  of the variance by itself and pure noise scores 0.6 to 0.9. A peak model
  fitted to an absorption edge returns a narrow peak and a centre to five
  figures with no complaint -- scan 171 does, for all four shapes -- and
  only the R2, 0.11 there, says the model describes nothing. A fit further
  gone than that is declined rather than drawn, and declining is common:
  of the 625 curves the two test directories here plot, 263 blank, nearly
  all of them steps, plateaus, monotonic rises and scans too short for
  five parameters. A peak the scan stepped over and caught in a single
  point is declined too (scan 25), since one sample fixes no width.
  While "Show dY/dX" is on the fit moves onto the derivative instead of
  the curve, which is what makes a step measurable: a knife edge or an
  absorption edge holds no peak and is declined, while its derivative is
  the beam profile or the edge itself. Scans 101 to 106 of the tests
  directory fit at R2 0.99 that way and not at all on the curve, and 64
  of the 613 curves here fit only in that direction. Going the other way
  is a trap the R2 catches: the derivative of a peak is a lobe up then a
  lobe down, so ``peak + line`` takes one lobe, displaces the centre and
  flips the height's sign between identical repeats (scans 32 to 38, R2
  0.52 to 0.71). Differentiating amplifies noise too, so a derivative
  ragged against its own step size is declined -- scan 171's is,
- a "Multi" toggle beside "Fit", and a count beside that, fitting several
  peaks at once over one shared sloping line, three parameters apiece.
  The three cases it was built for are all in TiSe2: two peaks barely
  overlapping (scan 109, which one peak will not fit at all and two fit
  at R2 0.92), two overlapping badly (scan 34, whose second peak at
  44.7406 is a shoulder on the flank of the first and is no local
  maximum, 0.982 to 0.992), and the derivative of a peak (scan 31 with
  dY/dX, 0.641 to 0.990) -- which is also the way out of the one-lobe
  trap above, since two lobes are two peaks. Seeded from
  ``scipy.signal.find_peaks`` run over the data and its negative, so a
  dip seeds as readily as a rise, and any shortfall taken from the
  largest residual, which is what finds scan 34's shoulder. Each peak
  gets a row of its own, numbered from the left, and the curve's own row
  blanks: a sum of peaks has no one centre to report. The count has to be
  the user's, because no finder supplies it -- one candidate on scan 34
  where there are two, six on scan 109 where there are two -- and R2
  cannot supply it either, the models being nested so that it only ever
  rises (scan 32, 0.978 on one peak and 0.998 on two). Nor can the gates:
  forced to two, a single peak is divided rather than refused, scan 32
  coming back as a broad base of FWHM 0.0914 under a sharp core of
  0.0347 where the peak is really 0.0447. Off by default, and meant to be
  switched on for a curve that needs it rather than left on,
- a "Parts" toggle beside the count, drawing what the fit is made of as
  well as the fit: the sloping background in dash-dot, and with "Multi"
  on each component in dots, every one of them on the background rather
  than from zero, so a component lies over the stretch of curve it is
  claiming. Drawn from zero they would be nowhere near the data wherever
  the background is not near it either -- scan 109's is some 800 counts.
  This is the answer to the one thing R2 and the gates cannot tell you,
  that a component is not really there: a divided single peak shows as
  two dotted lines over the same bump (scan 32 at two peaks, the broad
  base and the sharp core), where a real pair shows one line over each
  (scan 109). A single peak adds only the background, its one component
  over that background being the fitted line already drawn. Nothing is
  exported or tabulated that was not already: the pieces are the fit the
  five columns and the header name, split up,
- a "Plot" toggle beside "Fit", opening a second plot to the right of the
  first that trends one fitted quantity -- height, FWHM, area, centre, or
  a pseudo-Voigt's eta -- selected in the combo
  next to it, against the scan number or against a baseline reading the
  selected scans share, chosen in the combo after it. It needs "Fit", and
  greys out without it, because fitted quantities are all it
  draws -- never the crossing width or the trapezoid area, which would
  quietly mix two different measurements into one line. The baseline axis
  is what turns a row of repeats into the curve they were measured to
  draw: scans 32 to 39 step huber_euler_ana_eta from 0 to 90 degrees, and
  the fitted area against eta is that sweep rather than eight points in
  scan order. Only fields that moved are offered, most-moved first, judged
  against how far each drifted inside a scan -- otherwise the list is led
  by beam diagnostics that wander further than anything deliberate and say
  nothing. One series per Y field, taken from
  whatever the fit ran on, so with dY/dX shown it trends the derivative's
  fit and the axis label says so, and one per peak as well while "Multi"
  is on -- ordered by centre, which is what lets a line follow the same
  physical peak through a run of repeats. The ten knife-edge repeats at
  scans 101 to 127 are what it is for: their beam size against scan
  number, 0.0198 to 0.0217 over the run. Changing the peak count partway
  through such a run moves every value by more than that drift (scan 101
  reads 0.0210 at one peak and 0.0234 at two), so a series has to be made
  at one setting. Curves with no scan number of their own --
  averages and combinations, which keep only their first member's path --
  are left out and the status bar says how many,
- an "Export…" at the end of that row writing the trend to a file:
  one row per scan, the chosen axis in the first column and then every
  fitted quantity rather than the one being plotted, since a peak's
  numbers are read together and exporting under each in turn would make
  four files to join back up. One set of columns per series, named as the
  trend names its lines, so "Multi" gives each peak its own. A declined
  fit writes ``nan``, which is the gap in the plot beside it. With
  "Integrate" on the curve's own two trapezoids come as well, as
  ``curve_area``/``curve_net_area`` -- one pair per Y field and not per
  peak, since they measure a curve rather than a peak of it. The header
  is the one the "Export…" at the top writes, that one holding the curves
  themselves,
- an "Invert" button turning whole scans upside down, ``y -> -y``, picked
  from a menu of the selected scans exactly as "Right scale" is. A channel
  read at the opposite lock-in phase comes back as a dip where its partner
  is a peak, which neither compares by eye nor measures: the statistics
  table finds a "Center" and an "FWHM" on a peak and leaves them blank on a
  dip. Negated, the two lie on top of each other and both are measured. The
  negation also throws the scan clear of the one it is to be compared with
  -- 212 and 213 both read LockAC at 2.6e6, so inverting one spreads the
  shared scale over 5.2e6 and leaves each 4.2e4 swing at 0.8% of it -- so
  while nothing else holds the right-hand scale the inverted scan takes it,
- an "Add" button drawing the sum of two selected scans, or their
  difference either way round, as a third curve of its own beside the two it
  came from -- a repeat summed for counting statistics, a pair differenced
  to see what moved between them. The second scan is read onto the first
  one's X by interpolation rather than added point by point: scans 171 and
  173 are 109 energies each and differ by up to 4e-05 keV, the readback
  sampled at two different moments, so the points that share an index are
  not readings of the same energy. Where the two do not overlap the sum is
  blank and the line simply stops. A scan ticked in "Invert" is inverted
  first, so inverting one and summing is the same curve as differencing. A
  difference is far smaller than either scan it came from -- 212 - 213 in
  LockAC spans -25852..5567 where both parents sit at 2.6e6, a flat line on
  their axis -- so it too takes the right-hand scale while that scale is
  free, and "Right scale" lists it either way to move it back,
- a "Plot 2D" row under the field table, stacking a series of 1D scans
  into a colour map in the main plot, the way
  :func:`polartools.diffraction.plot_2d` does for a catalog -- read here
  from the master files with :func:`read_series_map` and put onto one X
  axis by :func:`series_grid`, so that it is drawn exactly as a grid scan
  is, with the same colour map, clipping, centring, statistics and export.
  The ticks, stream, Norm and log(mon/det) are read on every redraw, so
  re-ticking redraws the series; unticking "2D map" shows its scans as
  curves; clicking a scan in the listing goes back to the selection (a
  Refresh does not). "Scans" takes plot_2d's own ``from, to, step``
  triplets (``69, 98, 1, 104, 109, 5``), so a selection typed there works
  here too, or, left empty, the scans selected in the listing. Selecting
  scans in the listing writes them into the box in that form (see
  :func:`format_scan_selection`); the history takes them only when Plot 2D
  is pressed, so browsing does not fill it. The other way round, picking a
  selection from the history -- or pressing Plot 2D -- selects its scans in
  the listing, which keeps the box's own wording. Changing the scans clears
  the parameter, which is chosen for the scans it varies across.
  "Parameter" is the Y axis: a field stepped from one scan to the next.
  Its drop-down offers, when opened, the fields of the stream and of the
  baseline that vary across the chosen scans while holding still inside
  each, most clearly stepped first (:func:`series_parameters`), and after
  them "(index)", rows 1, 2, 3 in the order given, and "(scan number)";
  left empty, Plot 2D takes the first field, or the one used last if it
  varies here, and the index where nothing varies -- repeats of one scan,
  Kb_comm/NdFeB 210-212. Any
  field can still be typed in, the primary stream's included (averaged
  per point on a reduced stream). Worked out on demand rather than on every
  click, since it reads every file of the series. Scans at the same value
  -- to 0.1% of the parameter's span, since a readback never repeats
  exactly -- are averaged into one row:
  GdTiBi 69-98 are 30 dichro scans at two fields, which as rows of their
  own have no height to draw in, and Kb_comm/NdFeB 634-646 read huber_hp_z
  from 0.899595 to 0.899620 at one setting. Relative scans centred in
  different places share one X axis spanning them all, each row blank
  outside its own range. The Scans box keeps what was plotted, newest
  first, in QSettings (``series/scans``); ``series/parameters`` remembers
  which parameters were used, to prefer them where they vary again,
- a "Baseline…" button opening a separate window with the
  ``entry/instrument/bluesky/streams/baseline`` stream for one selected file at
  a time, as a before/after table (the baseline stream records each field once
  before the scan and once after),
- a "Metadata…" button opening another window, likewise for one selected
  file, with the run-start metadata in ``entry/instrument/bluesky/metadata``
  as a Key / Value tree. The writer saves each dict- or list-valued key
  (``hints``, ``plan_args``, ``session_state``, ``versions``...) as PyYAML
  text tagged ``text_format: yaml``. That text is parsed back into the dict
  it was, so it opens as a tree rather than a block of YAML. The parse
  rebuilds only numpy arrays and scalars and never constructs anything else
  the Python tags name (see ``_MetadataLoader``). A filter box keeps the rows
  matching a key or value, together with their parents and everything under
  them,
- a "Load Image" button that opens the detector frames belonging to the
  selected file(s) in a separate 2D image window (see ``image_viewer.py``).
  Selecting several files puts their images side by side in one window,
  sharing ROIs, so scans can be compared. The frames are not in the master
  file at all -- depending on which writer took them they live either in a
  sibling ``pva*.h5`` or in a per-detector subdirectory such as
  ``eiger/scan_000310.h5``, and the master records which,
- a "Load Spectrum" button that opens the multi-element fluorescence spectra
  belonging to the selected file(s) in a separate window (see
  ``spectrum_viewer.py``). Those live in a ``vortex`` subdirectory beside the
  master, as a ``(frames, elements, bins)`` MCA cube, and the ``Spc`` column
  of the listing says which scans have one. Selecting several overlays them on
  one pair of axes, which is the comparison worth making for a curve where
  side by side is the one worth making for an image,
- an "Export…" button writing out whatever is plotted, which kind of file
  decided by the name given. A ``.csv``, ``.dat`` or ``.txt`` name writes the
  numbers: an X and a Y column per curve, curves drawn against one sampling
  sharing its X column, a ``dy[..]`` column beside each Y while the
  derivative is shown, and a commented header naming the scans, the stream,
  the ticks and -- reducing -- the channels, the tolerances and how well each
  scan reduced, so the file can be read without this window. Columns of
  different lengths are squared off with blanks; a reading that came back
  NaN is written ``nan``, which is not the same thing. Any name matplotlib
  can render (``.png``, ``.pdf``, ``.svg`` and more) saves the picture
  instead, as it stands on screen, zoom and all. A colour map's numbers are
  left out -- it saves only as a picture. Files are offered in an ``export``
  folder under the directory being browsed, named ``data_000171_000173`` or
  ``figure_000171_000173`` after the scans in the plot. The convention
  followed, down to the header, is ``xmucd_live.py``'s own export.

Each ``primary``/``baseline`` field is a subgroup holding ``EPOCH``, ``time``
and (for a scalar field) ``value`` datasets -- confirmed by inspecting a real
master file -- rather than a plain top-level dataset the way
``entry/data`` stores its (smaller) set of fields. ``lambda250k`` itself has
no ``value`` (its image lives elsewhere, linked separately) and is skipped.

``image_viewer.py`` and ``spectrum_viewer.py`` must sit beside this file -- the
image and spectrum windows are imported from them.

Run with the ``6idb-bits`` environment's Python, with a display available::

    DISPLAY=localhost:10.0 \
        /home/beams18/USER6IDB/.conda/envs/6idb-bits/bin/python scan_viewer.py \
        [initial_directory]
"""

from __future__ import annotations

import sys
from datetime import datetime
from functools import partial
from pathlib import Path

import numpy as np

# Before matplotlib, which picks its Qt binding from whatever is already
# imported -- see the longer note in image_viewer.py.
from PyQt6 import QtCore
from PyQt6 import QtWidgets

from matplotlib import rcParams
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.backends.backend_qtagg import NavigationToolbar2QT
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator
from matplotlib.ticker import ScalarFormatter
from matplotlib.transforms import Bbox

from .image_viewer import ImageViewerWindow
from ..master_file import ACOFF_FIELD
from ..master_file import AC_FIELD
from ..master_file import DICHRO_STREAM
from ..master_file import ENERGY_FIELD
from ..master_file import MODE_DICHRO
from ..master_file import MODE_LOCKIN_POL
from ..master_file import PRIMARY_STREAM
from ..master_file import _metadata_text
from ..master_file import baseline_values
from ..master_file import confirms_period
from ..master_file import file_prefix
from ..master_file import format_scan_hkl
from ..master_file import has_dichro_stream
from ..master_file import is_mesh_scan
from ..master_file import list_hdf_files
from ..master_file import mesh_step_count
from ..master_file import read_baseline
from ..master_file import read_metadata
from ..master_file import read_scan_info
from ..master_file import read_stream
from ..master_file import resolve_image_file
from ..master_file import resolve_spectrum_file
from ..master_file import reduce_channels
from ..master_file import scan_hkl
from ..master_file import scan_kind
from ..master_file import scan_number
from ..master_file import scan_streams
from ..master_file import scan_tags
from ..master_file import split_axes
from ..master_file import stream_default_fields
from ..master_file import stream_fields
from ..scan_analysis import BEAM_GONE_FRACTION
from ..scan_analysis import CONTRASTS
from ..scan_analysis import CONTRAST_LABELS
from ..scan_analysis import CONTRAST_SOURCES
from ..scan_analysis import ENERGY_ATOL
from ..scan_analysis import PEAK_MIX
from ..scan_analysis import PEAK_MIX_FIXED
from ..scan_analysis import PEAK_SHAPES
from ..scan_analysis import PR_ATOL
from ..scan_analysis import SERIES_INDEX
from ..scan_analysis import SERIES_SCAN_NUMBER
from ..scan_analysis import REDUCE_MONITORS
from ..scan_analysis import SPLIT_ATOL
from ..scan_analysis import TEMPERATURE_FIELD
from ..scan_analysis import TREND_QUANTITIES
from ..scan_analysis import TREND_X_SCAN
from ..scan_analysis import _fit_column
from ..scan_analysis import _rms
from ..scan_analysis import _safe_name
from ..scan_analysis import _unit_tag
from ..scan_analysis import absorption
from ..scan_analysis import averaged_units
from ..scan_analysis import baseline_trend_fields
from ..scan_analysis import combine_curves
from ..scan_analysis import combine_name
from ..scan_analysis import contrast_units
from ..scan_analysis import curve_stats
from ..scan_analysis import export_table
from ..scan_analysis import fit_columns
from ..scan_analysis import format_scan_selection
from ..scan_analysis import fit_export_columns
from ..scan_analysis import grid_stats
from ..scan_analysis import group_curve
from ..scan_analysis import lone_dropouts
from ..scan_analysis import merge_grids
from ..scan_analysis import peak_fit
from ..scan_analysis import peak_fit_multi
from ..scan_analysis import peak_model
from ..scan_analysis import peak_parts
from ..scan_analysis import read_contrast_columns
from ..scan_analysis import read_dichro_grid
from ..scan_analysis import read_grid
from ..scan_analysis import reduce_defaults
from ..scan_analysis import parse_scan_selection
from ..scan_analysis import read_series_map
from ..scan_analysis import reduce_dichro
from ..scan_analysis import reduce_lockin
from ..scan_analysis import same_grid
from ..scan_analysis import series_grid
from ..scan_analysis import series_parameters
from ..scan_analysis import scan_groups
from ..scan_analysis import stack_mean
from ..scan_analysis import stack_stats
from ..scan_analysis import step_groups
from ..scan_analysis import trend_points
from ..scan_analysis import write_columns
from ..scan_analysis import xncd_partner

# The softglue spectrum viewer, which is the only one packaged here. Upstream
# imported the plain spectrum_viewer and scan_viewer.py rebound this name
# (and resolve_spectrum_file, now in master_file) to the softglue fork before
# building a window; pointing the import straight at it leaves that
# rebinding a no-op and drops 2185 lines of module that nothing could reach.
from .spectrum_viewer import SpectrumViewerWindow

CONTRAST_NOTES = {
    "xas": "absorption",
    "xmcd": "odd in helicity and field",
    "xmucd": "magneto-chiral, field-odd",
    "xncd": "field-even -- expect noise",
}
MODE_LABELS = {
    MODE_DICHRO: "dichro, 4-quadrant",
    MODE_LOCKIN_POL: "lock-in, polarization modulated",
}
# Where the "Clip map scale" box starts: on a 1500-cell raster, the eight most
# extreme cells either way. Small enough that a map with nothing wrong with it
# barely changes, which is what a starting point should do; one or two cells
# are what usually wreck a scale. Type over it when more needs to go -- see
# clipped_limits for why the amount is asked for rather than worked out.
COLOR_CLIP_PERCENT = 0.5
# The h, k, l line under the scan name, and how many scans' values its
# tooltip lists when several are selected -- see _update_hkl_label.
HKL_TOOLTIP = (
    "The diffractometer's own huber_euler_h/k/l, averaged over the scan.\n"
    "A spread is shown for any axis that moved -- on a rocking curve\n"
    "one of the three sweeps while the others hold still.\n"
    "With several scans selected, the first scan's values are shown."
)
HKL_TOOLTIP_SCANS = 20
# How many typed scan selections and parameters the 2D series row keeps in
# its drop-downs, newest first, across sessions (QSettings "series/...").
SERIES_HISTORY = 20
# Half the data from each end is the whole of it, and the two percentiles meet
# at the median. Stop just short, where there is still a scale left to draw.
COLOR_CLIP_MAX = 49.0
# The colour maps the box offers, sequential first and then diverging. Short
# on purpose: matplotlib ships upwards of a hundred and a list that long is
# harder to pick from than it is useful. These cover the two things a map can
# be asked to say.
COLOR_MAPS = (
    "viridis",
    "plasma",
    "inferno",
    "magma",
    "cividis",
    "turbo",
    "gray",
    "jet",
    "seismic",
    "coolwarm",
    "bwr",
    "RdBu_r",
)
# Those of COLOR_MAPS built around a middle colour rather than running dark to
# bright. The distinction is the whole of what "Center on 0" acts on: a
# sequential map says "more", and has nothing to centre; a diverging one says
# "which side", which is only true where the middle of the scale is zero.
# RdBu rather than RdBu_r would run blue high, which reads backwards.
DIVERGING_COLOR_MAPS = frozenset({"seismic", "coolwarm", "bwr", "RdBu_r"})
# Field names whose signed meaning the stream config cannot convey -- a
# per-cell XMCD worked out from a dichro mesh scan lives in the primary
# stream, not the reduced one, and its field name is the only hint left that
# it is signed. XAS is deliberately absent: see the diverging-list note at
# :data:`STREAM_DEFAULTS`.
DIVERGING_FIELDS = frozenset({"xmcd", "xmucd", "xncd"})
# What the box starts on, and what it means: let each map choose, by the field
# it is drawing. Naming a map in the box instead applies it to every panel.
AUTO_COLOR_MAP = "Automatic"
DEFAULT_COLOR_MAP = "viridis"
DICHRO_COLOR_MAP = "seismic"
# How many curves the peak-statistics table shows before it starts to scroll.
# Deliberately few: the plot above it is what the window is for. Counted in
# curves rather than rows because with dY/dX shown each curve brings a second
# row for its derivative, and the pair should be as visible as the single row
# was -- see HdfViewer._size_stats_table.
STATS_TABLE_CURVES = 3
# What marks a "Multi" component's row as belonging to the fitted row above
# it. On screen it is just an indent; in the export it is also the one thing
# that says whose peak a line describes, since "peak 1 of 2" on its own
# names no curve once several are plotted. No curve label can begin with it
# -- they are built from scan numbers and field names -- so it discriminates
# as well as it indents.
STATS_PEAK_INDENT = "    "
STATS_COLUMNS = [
    "Curve",
    "Max Y",
    "@X (max)",
    "Min Y",
    "@X (min)",
    "Center",
    "FWHM",
]
# Appended to those, and only while "Integrate" is ticked. Kept off by
# default because the table shares its height with the plot, and two more
# columns is a cost every other scan would pay for a number it never asked
# for -- see HdfViewer._set_stats_columns.
STATS_AREA_COLUMNS = ["Area", "Net area"]
# The same two quantities as columns of the fit export, kept here beside
# the table's names for them so the two cannot drift apart. Named away
# from the "area" the fitted quantities already spell, which is the
# model's height x fwhm x shape integral and a different number -- see
# fit_export_columns and HdfViewer._export_fits.
CURVE_AREA_EXPORT = [("curve_area", "area"), ("curve_net_area", "net_area")]
FILE_COLUMNS = [
    "Scan",
    "Img",
    "Spc",
    "Plan",
    "Motor",
    "Range",
    "Pts",
    "Count [s]",
]
# Starting widths. Every column is user-resizable from here; the motor name is
# the one that can run long, so it starts wide and is elided rather than
# allowed to shove the other columns aside.
FILE_COLUMN_WIDTHS = [58, 38, 38, 72, 130, 118, 40, 66]
# Asked of the list rather than written down, so that inserting a column moves
# them instead of leaving one quietly pointing at its neighbour.
IMAGE_COLUMN = FILE_COLUMNS.index("Img")
SPECTRUM_COLUMN = FILE_COLUMNS.index("Spc")
# The glyph marks a file of some kind, not an image: Spc uses it too.
HAS_FILE, NO_FILE = "✓", "–"
FIELD_COLUMNS = ["Field", "X", "Y", "Norm"]
FIELD_X, FIELD_Y, FIELD_NORM = 1, 2, 3


def axis_edges(values: np.ndarray) -> np.ndarray:
    """Cell boundaries around the grid's sample positions.

    Midway between neighbours, with the outer two extended by half their own
    spacing, so uneven steps keep their proportions.
    """
    v = np.asarray(values, dtype=float)
    if v.size == 1:
        return np.array([v[0] - 0.5, v[0] + 0.5])
    middles = (v[1:] + v[:-1]) / 2.0
    return np.concatenate(
        ([2 * v[0] - middles[0]], middles, [2 * v[-1] - middles[-1]])
    )


def clipped_limits(
    z: np.ndarray, percent: float = COLOR_CLIP_PERCENT
) -> tuple[float | None, float | None, str]:
    """Colour limits leaving out the most extreme *percent* at each end.

    A handful of wild cells -- a spot where the beam ran off the sample, a
    detector glitch -- stretch a map's colour scale over a range nothing else
    occupies, leaving the rest of it one flat shade. Cutting the scale back to
    where the bulk of the data lives brings that structure back; the cells
    outside simply saturate.

    How much to cut is asked for rather than worked out, which is the point.
    Rules that decide for themselves what is an outlier (Tukey's fences on the
    interquartile range, say) read the top of a sharp peak as one, because a
    peaked map legitimately has a long tail above its upper quartile. On the
    sample-position rasters this beamline lines up on -- ``huber_euler_z`` by
    ``huber_euler_y`` against a detector total, where the peak *is* the result
    -- those fences clip most of the peak away: measured over the twelve of
    them, 3x IQR left scan 468 with 7% of its height, 232 with 14%, 228 with
    32%. A number someone typed can be wrong, but it cannot be surprising,
    and the same number gives the same answer on every map it is applied to.

    *percent* is a percentile, so what it costs depends on how the values are
    distributed, not on how extreme they are: 0.5 on a 1500-cell raster is the
    eight cells at each end whatever they hold. Nothing stops it from being
    large -- a map still washed out after a fraction of a percent may well
    need several -- but past a few percent it is no longer only spikes going.

    Returns the two limits and which ends they actually cut, in the wording
    :meth:`Figure.colorbar` wants for its ``extend`` arrows, so a clipped
    scale says on the bar that it is clipped. ``(None, None, "neither")``
    means leave the limits alone.
    """
    finite = np.asarray(z, dtype=float)
    finite = finite[np.isfinite(finite)]
    if finite.size < 3:
        return None, None, "neither"
    low, high = (
        float(v) for v in np.percentile(finite, [percent, 100.0 - percent])
    )
    if not (np.isfinite(low) and np.isfinite(high)) or low >= high:
        # Flat, or so nearly flat that the percentiles coincide.
        return None, None, "neither"
    return low, high, scale_extend(finite, low, high)


def scale_extend(z: np.ndarray, low: float | None, high: float | None) -> str:
    """Which ends of *z* fall outside ``(low, high)``, as colour-bar arrows.

    In the wording :meth:`Figure.colorbar` wants for ``extend``, so a scale
    that does not reach its own data says so on the bar rather than leaving it
    to be noticed. ``None`` for a limit is matplotlib's "fit the data", which
    by definition cuts nothing off at that end.

    Asked separately from the limits because the limits move after they are
    first worked out: :func:`centered_limits` widens a range, and cells that
    saturated against the clipped one need not saturate against the wider. An
    arrow left over from the narrower scale points at data that is not out
    there.
    """
    finite = np.asarray(z, dtype=float)
    finite = finite[np.isfinite(finite)]
    if finite.size == 0:
        return "neither"
    cuts = (
        low is not None and low > float(finite.min()),
        high is not None and high < float(finite.max()),
    )
    return {
        (True, True): "both",
        (True, False): "min",
        (False, True): "max",
        (False, False): "neither",
    }[cuts]


def centered_limits(
    z: np.ndarray, low: float | None, high: float | None
) -> tuple[float | None, float | None]:
    """``(low, high)`` widened until zero sits exactly in the middle.

    A diverging colour map is read by where its middle colour falls, and left
    to the data that lands wherever the range happens to centre. On scan 156's
    XMCD the clipped range is -0.0009 to +0.0036, which puts white at +0.0013:
    a map with signal everywhere, drawn so that most of it reads as none. Zero
    is where white belongs, because zero is what the map is a difference from.

    Widening to whichever end reaches further costs the shorter end some of
    its contrast, and buys a map that can be read without consulting the bar.
    Either limit may be ``None``, meaning the data's own extreme.

    Only ever widens, so no cell that was inside the scale leaves it -- but
    the arrows still have to be recomputed, which is :func:`scale_extend`.
    """
    finite = np.asarray(z, dtype=float)
    finite = finite[np.isfinite(finite)]
    if finite.size == 0:
        return low, high
    lo = float(finite.min()) if low is None else low
    hi = float(finite.max()) if high is None else high
    reach = max(abs(lo), abs(hi))
    # Every cell is zero, and there is no scale left to centre on it.
    return (-reach, reach) if reach > 0 else (low, high)


# What the count beside "Multi" offers. It starts at two because one peak
# is what the button being off already means, so a "1" in the list would
# be a second way of saying the same thing. Two and three are measured on
# the scans the tooltips name; four is allowed by the same arithmetic and
# held in check by the minimum-points rule, which asks three more readings
# for every component.
PEAK_COUNTS = ["2", "3", "4"]


# How many points the drawn model is evaluated at. Enough that a narrow
# peak still reads as a curve rather than a polygon.
PEAK_FIT_PLOT_POINTS = 400


def _migrate_settings(settings: QtCore.QSettings):
    """Carry the remembered directory over from the old settings file, once.

    The one setting this viewer keeps used to live under an organisation
    named for another beamline's account, ``USER6IDB``, which has nothing to
    do with 4-ID and was only ever a string copied along with the code.
    Renaming it on its own would have quietly lost whichever directory was
    remembered, so the old file is read first and its value adopted.

    Then the old file goes, and its directory with it if nothing else is in
    there. Leaving an emptied one behind -- which is all ``clear()`` does --
    would keep the name in sight and leave something for a later version to
    wonder about. Gone is unambiguous, and there is nothing to lose by then:
    the only key still read has just been copied across.

    ``last_export_directory`` is deliberately not brought over. It dates from
    when the export folder was picked by dialog and remembered; exports now
    go to ``export/`` under the directory being browsed -- see
    :meth:`HdfViewer._export_directory` -- so nothing reads that key, and
    carrying it would only move the litter to a new address.
    """
    old = QtCore.QSettings("USER6IDB", "hdf5-viewer")
    if not old.allKeys():
        return
    if not settings.contains("last_directory"):
        remembered = old.value("last_directory", "")
        if remembered:
            settings.setValue("last_directory", remembered)
    stale = Path(old.fileName())
    try:
        stale.unlink()
        stale.parent.rmdir()
    except OSError:
        # Tidying the migrated settings file is best-effort: another session
        # may still hold it, or the directory may not be empty. Its values
        # were copied across above, so leaving it costs nothing.
        pass
    # Written out now rather than left to the event loop, so that a session
    # that ends badly in its first second does not lose what was just read
    # out of a file this has already deleted.
    settings.sync()


class _RefreshingComboBox(QtWidgets.QComboBox):
    """A combo box that asks for its entries just before it opens.

    For a list that is worth working out only when somebody looks at it:
    the Plot 2D parameters are read from every file of the series, a second
    or two on /gdata, which a click in the listing should not have to pay.
    """

    def __init__(self, refresh, parent=None):
        super().__init__(parent)
        self._refresh = refresh

    def showPopup(self):
        self._refresh()
        super().showPopup()


class HdfViewer(QtWidgets.QMainWindow):
    """Directory-of-HDF5-files browser with a primary-stream plot and baseline table."""

    def __init__(self, initial_directory: Path | None = None):
        super().__init__()
        self.setWindowTitle("4ID HDF5 File Viewer")
        self.resize(1400, 900)

        # ~/.config/POLAR/scan-viewer.conf on Linux, holding
        # "last_directory" -- see _remember_directory for when it is written
        # -- and the Plot 2D row's histories, "series/scans" and
        # "series/parameters" (see _remember).
        self._settings = QtCore.QSettings("POLAR", "scan-viewer")
        _migrate_settings(self._settings)
        self._directory: Path | None = None
        self._fields: list[str] = []
        self._last_paths: tuple[str, ...] = ()
        self._image_windows: list[ImageViewerWindow] = []
        self._spectrum_windows: list[SpectrumViewerWindow] = []
        self._syncing_fields = False
        self._syncing_channels = False
        self._colorbars: list = []
        self._last_mode = ""
        # The X, Y and Norm ticks, and the kind of scan they were made for.
        # They are kept and re-applied while that kind of scan is what is
        # selected, and read afresh from hints when it is not -- see
        # _refresh_field_lists. Held here rather than read back off the table,
        # because the table is emptied whenever the selection is, and letting
        # go of a scan for a moment is not a change of mind about what to plot.
        self._kept: tuple[str, list[str], str] = ("", [], "")
        self._fields_kind: tuple = ()
        # Which stream the field table currently describes, which scan's hints
        # built it, and whether the choice of stream was the viewer's or the
        # user's.
        self._fields_stream = ""
        self._fields_leader = ""
        self._stream_is_auto = True
        self._manual_stream = ""
        self._last_x_field: str | None = None
        self._last_stream: str | None = None
        self._last_monitor_field: str | None = None
        self._last_log_norm: bool | None = None
        # Which scans are drawn against the right-hand scale, by str(path).
        # A hand choice, so it survives a redraw -- but it is pruned to the
        # selection on every one, so it holds only while the scan it was made
        # on is on screen. Unlike the ticks above, which name a column and so
        # can describe the next scan too, this names a scan: once that scan is
        # deselected there is nothing left for it to mean. Paths and not scan
        # numbers: moving to another directory of the same series would
        # otherwise carry the choice onto a different scan 171.
        self._right_paths: set[str] = set()
        self._last_right_scans: frozenset[str] = frozenset()
        # Which scans are drawn upside down, and which pairs are drawn summed
        # or differenced. Both by str(path) and both pruned to the selection
        # on every redraw, for the reasons given just above: they name scans
        # rather than columns, so they mean nothing once the scan is gone.
        self._invert_paths: set[str] = set()
        # (first, second, subtract) triples. A set rather than one choice at
        # a time: with four scans up, 171+173 and 175+177 are two comparisons
        # of one experiment, and the picker is a ticked menu either way.
        self._combine: set[tuple[str, str, bool]] = set()
        # Which of those go to the right-hand scale. Kept apart from
        # _right_paths because a combination is not a scan, and it needs that
        # scale more than either of its parents: 171 and 173 read 3.3e5..4.5e5
        # while their difference reads -4.9e4..-2.0e4, which on one scale is a
        # flat line below the axis.
        self._right_combos: set[tuple[str, str, bool]] = set()
        self._last_inverted: frozenset[str] = frozenset()
        self._last_combined: tuple = ()
        # Which channels the last reduction was drawn from -- part of the
        # same-view test, so that changing one autoscales the panels afresh.
        self._last_reduce_key: tuple = ()
        self._last_unit_key: tuple = ()
        # What the plot is currently showing, for Export to write out, or None
        # while it shows nothing -- see _stash_plot. Kept rather than read back
        # at export time: the curves are locals of _update_plot and die with
        # it, re-reading would reduce a dichro scan a second time, and a file
        # written since the draw would give a file that disagrees with the
        # screen it claims to be.
        self._plotted: dict | None = None
        # The series the Plot 2D row last asked for -- its scans and
        # parameter -- while the main plot is showing it, else None. Set by
        # _plot_series, read by _update_plot in place of the selection, and
        # dropped by _on_listing_clicked as soon as a scan is clicked in the
        # listing.
        self._series_request: dict | None = None
        # Set while the Scans box is selecting its scans in the listing, so
        # that the listing does not write its own spelling of them back.
        self._syncing_series = False

        self._build_ui()

        start_dir = initial_directory
        if start_dir is None:
            remembered = self._settings.value("last_directory", "")
            if remembered and Path(remembered).is_dir():
                start_dir = Path(remembered)
        if start_dir is not None and start_dir.is_dir():
            self._set_directory(start_dir)

    # -- UI construction ------------------------------------------------

    def _build_ui(self):
        central = QtWidgets.QWidget()
        self.setCentralWidget(central)
        root = QtWidgets.QVBoxLayout(central)

        top = QtWidgets.QHBoxLayout()
        open_btn = QtWidgets.QPushButton("Open Directory…")
        open_btn.clicked.connect(self._choose_directory)
        refresh_btn = QtWidgets.QPushButton("Refresh")
        refresh_btn.clicked.connect(self._reload_file_list)
        self.image_btn = QtWidgets.QPushButton("Load Image…")
        self.image_btn.setEnabled(False)
        self.image_btn.clicked.connect(self._open_image_viewers)
        self.spectrum_btn = QtWidgets.QPushButton("Load Spectrum…")
        self.spectrum_btn.setEnabled(False)
        self.spectrum_btn.clicked.connect(self._open_spectrum_viewers)
        self.baseline_btn = QtWidgets.QPushButton("Baseline…")
        self.baseline_btn.setToolTip(
            "Show the baseline (before/after) values for one selected file."
        )
        self.baseline_btn.clicked.connect(self._show_baseline_window)
        self.metadata_btn = QtWidgets.QPushButton("Metadata…")
        self.metadata_btn.setToolTip(
            "Show the run-start metadata (plan, hints, versions, ...) for one\n"
            "selected file. Values written as dicts or lists open as trees."
        )
        self.metadata_btn.clicked.connect(self._show_metadata_window)
        self.export_btn = QtWidgets.QPushButton("Export…")
        self.export_btn.setEnabled(False)
        self.export_btn.setToolTip(
            "Write what is plotted to a file, which kind decided by the name\n"
            "given. A .csv, .dat or .txt name writes the numbers -- an X and\n"
            "a Y column per curve, with the scans, channels and settings in a\n"
            "commented header, so the file can be read without this window.\n"
            "A .png, .pdf or .svg name saves the picture instead, as it is on\n"
            "screen, zoom and all. A colour map saves only as a picture.\n"
            "Offered in an export folder beside the scans, named data_ or\n"
            "figure_ and the scan numbers.\n"
            "Only active while something is plotted."
        )
        self.export_btn.clicked.connect(self._export)
        self.dir_label = QtWidgets.QLabel("No directory selected")
        top.addWidget(open_btn)
        top.addWidget(refresh_btn)
        top.addWidget(self.image_btn)
        top.addWidget(self.spectrum_btn)
        top.addWidget(self.baseline_btn)
        top.addWidget(self.metadata_btn)
        top.addWidget(self.export_btn)
        top.addWidget(self.dir_label, 1)
        root.addLayout(top)

        splitter = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal)
        root.addWidget(splitter, 1)

        # Left: the files, each with what its scan was.
        left = QtWidgets.QWidget()
        left_layout = QtWidgets.QVBoxLayout(left)
        left_layout.addWidget(
            QtWidgets.QLabel("HDF5 files (ctrl/shift-click for several):")
        )
        self.file_table = QtWidgets.QTableWidget(0, len(FILE_COLUMNS))
        self.file_table.setHorizontalHeaderLabels(FILE_COLUMNS)
        self.file_table.verticalHeader().setVisible(False)
        self.file_table.setEditTriggers(
            QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers
        )
        self.file_table.setSelectionBehavior(
            QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows
        )
        self.file_table.setSelectionMode(
            QtWidgets.QAbstractItemView.SelectionMode.ExtendedSelection
        )
        file_header = self.file_table.horizontalHeader()
        # Interactive throughout: every column starts at a set width -- so a
        # long motor name does not push the others around -- and any of them
        # can be dragged wider or narrower. The last one takes up the slack.
        file_header.setStretchLastSection(True)
        for column, width in enumerate(FILE_COLUMN_WIDTHS):
            file_header.setSectionResizeMode(
                column, QtWidgets.QHeaderView.ResizeMode.Interactive
            )
            self.file_table.setColumnWidth(column, width)
        self.file_table.setWordWrap(False)
        self.file_table.setTextElideMode(QtCore.Qt.TextElideMode.ElideRight)
        row_header = self.file_table.verticalHeader()
        row_header.setMinimumSectionSize(16)
        row_header.setDefaultSectionSize(18)
        row_header.setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.Fixed)
        # First, so a click in the listing ends a series map before the
        # redraw it triggers. Not from _on_selection_changed itself: a
        # Refresh calls that too, and must not throw the map away.
        self.file_table.itemSelectionChanged.connect(self._on_listing_clicked)
        self.file_table.itemSelectionChanged.connect(self._on_selection_changed)
        left_layout.addWidget(self.file_table)

        # The field chooser sits under the file list and drives all three axes.
        left_splitter = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        left_splitter.addWidget(left)
        left_splitter.addWidget(self._build_field_panel())
        left_splitter.setSizes([520, 420])
        splitter.addWidget(left_splitter)

        splitter.addWidget(self._build_primary_panel())
        splitter.setStretchFactor(0, 0)
        splitter.setStretchFactor(1, 1)
        # The scan listing gets about a third of the window.
        total = self.width() or 1400
        splitter.setSizes([total // 3, total - total // 3])

        # Built now but shown only on demand, in its own window.
        self._baseline_panel = self._build_baseline_panel()
        self._baseline_window: QtWidgets.QDialog | None = None
        self._metadata_panel = self._build_metadata_panel()
        self._metadata_window: QtWidgets.QDialog | None = None
        self._metadata_path: Path | None = None  # the file the tree shows

        self.status = self.statusBar()

    def _build_field_panel(self) -> QtWidgets.QWidget:
        """One row per field of the chosen stream, with X / Y / Norm ticks.

        X and Norm hold a single choice each -- ticking one clears the previous
        -- while any number of Y fields can be on at once.
        """
        panel = QtWidgets.QWidget()
        layout = QtWidgets.QVBoxLayout(panel)
        layout.setContentsMargins(0, 0, 0, 0)

        stream_row = QtWidgets.QHBoxLayout()
        stream_row.setContentsMargins(0, 0, 0, 0)
        stream_row.addWidget(QtWidgets.QLabel("Stream:"))
        self.stream_combo = QtWidgets.QComboBox()
        self.stream_combo.setToolTip(
            "Which of the scan's streams to plot.\n"
            "A dichro scan writes the XAS and XMCD it worked out to\n"
            "dichro_monitor, beside the raw counts in primary, and is\n"
            "shown on that stream unless you pick another."
        )
        self.stream_combo.currentTextChanged.connect(self._on_stream_changed)
        stream_row.addWidget(self.stream_combo, 1)
        layout.addLayout(stream_row)

        layout.addWidget(
            QtWidgets.QLabel("Fields — X (one), Y (any number), Norm (one):")
        )
        self.field_table = QtWidgets.QTableWidget(0, len(FIELD_COLUMNS))
        self.field_table.setHorizontalHeaderLabels(FIELD_COLUMNS)
        self.field_table.verticalHeader().setVisible(False)
        self.field_table.setEditTriggers(
            QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers
        )
        self.field_table.setSelectionMode(
            QtWidgets.QAbstractItemView.SelectionMode.NoSelection
        )
        self.field_table.horizontalHeader().setSectionResizeMode(
            0, QtWidgets.QHeaderView.ResizeMode.Stretch
        )
        for column in range(1, len(FIELD_COLUMNS)):
            self.field_table.horizontalHeader().setSectionResizeMode(
                column, QtWidgets.QHeaderView.ResizeMode.ResizeToContents
            )
        row_header = self.field_table.verticalHeader()
        row_header.setMinimumSectionSize(16)
        row_header.setDefaultSectionSize(18)
        row_header.setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.Fixed)
        self.field_table.itemChanged.connect(self._on_field_item_changed)
        layout.addWidget(self.field_table)
        layout.addLayout(self._build_series_row())
        return panel

    def _build_series_row(self) -> QtWidgets.QHBoxLayout:
        """Scans, a parameter and a button: a series of 1D scans as a map.

        Both boxes are editable drop-downs remembering what was plotted,
        newest first, from one session to the next.
        """
        row = QtWidgets.QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        row.addWidget(QtWidgets.QLabel("Scans:"))
        self.series_combo = QtWidgets.QComboBox()
        self.series_combo.setEditable(True)
        self.series_combo.setInsertPolicy(
            QtWidgets.QComboBox.InsertPolicy.NoInsert
        )
        self.series_combo.addItems(self._history("series/scans"))
        self.series_combo.setCurrentIndex(-1)
        self.series_combo.lineEdit().setPlaceholderText(
            "from, to, step, ... (empty: selected scans)"
        )
        self.series_combo.setToolTip(
            "Which scans to stack into the 2D map, one row each, as in\n"
            "plot_2d: from, to, step [, from2, to2, step2 ...], e.g.\n"
            "69, 98, 1  or  69, 80, 1, 85, 98, 2.\n"
            "Selecting scans in the listing writes them here; they join\n"
            "the history only when Plot 2D is pressed. Picking one from\n"
            "the history selects its scans in the listing.\n"
            "Empty: the scans selected in the listing.\n"
            "Where several series in the directory share a number, the one\n"
            "the selected scan belongs to is taken.\n"
            "Every selection plotted is kept in the drop-down."
        )
        self.series_combo.lineEdit().returnPressed.connect(self._plot_series)
        # A selection picked from the history is selected in the listing too.
        self.series_combo.textActivated.connect(self._select_series_scans)
        # A parameter is chosen for the scans it varies across; other scans
        # -- typed, picked from the history -- start without one.
        self.series_combo.editTextChanged.connect(
            lambda _text: self.parameter_combo.setEditText("")
        )
        row.addWidget(self.series_combo, 2)

        row.addWidget(QtWidgets.QLabel("Parameter:"))
        self.parameter_combo = _RefreshingComboBox(self._suggest_parameters)
        self.parameter_combo.setEditable(True)
        self.parameter_combo.setInsertPolicy(
            QtWidgets.QComboBox.InsertPolicy.NoInsert
        )
        self.parameter_combo.lineEdit().setPlaceholderText(
            "▾ what varies across the scans"
        )
        self.parameter_combo.setToolTip(
            "What the rows are plotted against -- the map's Y axis: a field\n"
            "that was stepped from one scan to the next, such as a\n"
            "temperature, a magnet field or a motor.\n"
            "The drop-down lists the fields of the stream (the Fields table)\n"
            "and of the baseline that vary across the chosen scans while\n"
            "holding still inside each, most clearly stepped first, then\n"
            "(index) -- rows 1, 2, 3 in the order of the Scans box -- and\n"
            "(scan number), for scans with nothing stepped between them.\n"
            "Left empty, Plot 2D takes the first field that varies, or\n"
            "(index) when none does.\n"
            "Scans at the same value of a field are averaged into one row."
        )
        self.parameter_combo.lineEdit().returnPressed.connect(self._plot_series)
        # Baseline names run long (magnet911_ps_target_field); let the box
        # take the room rather than show the tail of one.
        self.parameter_combo.setSizeAdjustPolicy(
            QtWidgets.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon
        )
        self.parameter_combo.setMinimumContentsLength(12)
        row.addWidget(self.parameter_combo, 3)

        self.series_btn = QtWidgets.QPushButton("Plot 2D")
        self.series_btn.setToolTip(
            "Stack the scans into a colour map in the plot, drawn as a grid\n"
            "scan is: X is the ticked X field, Y the parameter, and the\n"
            "colour each ticked Y field, one map per field side by side,\n"
            "divided by Norm (or log(mon/det)) as in the plot. Stream,\n"
            "colour map, clipping and centring apply as to any 2D map, and\n"
            'changing the ticks redraws it. Unticking "2D map" shows the\n'
            "same scans as curves.\n"
            "Clicking a scan in the listing goes back to plotting the\n"
            "selection."
        )
        self.series_btn.clicked.connect(self._plot_series)
        row.addWidget(self.series_btn)
        return row

    def _build_primary_panel(self) -> QtWidgets.QWidget:
        panel = QtWidgets.QWidget()
        layout = QtWidgets.QVBoxLayout(panel)

        self.file_label = QtWidgets.QLabel("No scan selected")
        self.file_label.setTextInteractionFlags(
            QtCore.Qt.TextInteractionFlag.TextSelectableByMouse
        )
        layout.addWidget(self.file_label)

        self.hkl_label = QtWidgets.QLabel("")
        self.hkl_label.setTextInteractionFlags(
            QtCore.Qt.TextInteractionFlag.TextSelectableByMouse
        )
        self.hkl_label.setWordWrap(True)
        self.hkl_label.setStyleSheet("color: gray;")
        self.hkl_label.setToolTip(HKL_TOOLTIP)
        layout.addWidget(self.hkl_label)

        axis_row = QtWidgets.QHBoxLayout()
        self.axis_label = QtWidgets.QLabel("")
        axis_row.addWidget(self.axis_label, 1)
        self.grid_btn = QtWidgets.QPushButton("2D map")
        self.grid_btn.setCheckable(True)
        self.grid_btn.setChecked(True)
        self.grid_btn.setToolTip(
            "Draw a two-motor grid scan as a colour map -- one per ticked Y\n"
            "field, side by side, each with its own colour scale.\n"
            "Untick to plot it as an ordinary X-Y curve instead.\n"
            "On a dichro mesh scan, choose the dichro_monitor stream to map\n"
            "the XAS and the XMCD themselves: primary holds both\n"
            "polarizations at every position, so a map of it can only show\n"
            "one of them.\n"
            "Only active when the selected scan is a grid."
        )
        self.grid_btn.toggled.connect(self._update_plot)
        axis_row.addWidget(self.grid_btn)

        self.clip_btn = QtWidgets.QPushButton("Clip map scale")
        self.clip_btn.setCheckable(True)
        self.clip_btn.setToolTip(
            "Leave the most extreme cells of each colour map out of its colour\n"
            "scale, so that a few wild ones -- the corner where the beam ran\n"
            "off the sample, a detector glitch -- stop flattening everything\n"
            "else into one shade. Clipped cells saturate, and the colour bar\n"
            "grows an arrow at each end it cut. How much to leave out is the\n"
            "box alongside. The statistics below still report the true maximum\n"
            "and minimum.\n"
            "Only active while a colour map is shown."
        )
        self.clip_btn.toggled.connect(self._update_plot)
        axis_row.addWidget(self.clip_btn)

        self.clip_spin = QtWidgets.QDoubleSpinBox()
        self.clip_spin.setRange(0.0, COLOR_CLIP_MAX)
        self.clip_spin.setDecimals(2)
        self.clip_spin.setSingleStep(0.5)
        self.clip_spin.setSuffix(" %")
        self.clip_spin.setValue(COLOR_CLIP_PERCENT)
        self.clip_spin.setToolTip(
            "How much of each colour map to leave out at each end of its\n"
            "scale. A spike or two needs a fraction of a percent; a map that\n"
            "is still washed out at that can take a good deal more. The two\n"
            "ends are cut by the same amount, each map by its own cells.\n"
            "Only active while the map scale is being clipped."
        )
        # Re-plotting on every keystroke would redraw the rasters once per
        # digit typed, and "12" would clip at 1% on its way to 12%. Wait for
        # Enter, the arrows, or the focus leaving the box.
        self.clip_spin.setKeyboardTracking(False)
        self.clip_spin.valueChanged.connect(self._update_plot)
        axis_row.addWidget(self.clip_spin)

        axis_row.addWidget(QtWidgets.QLabel("Colour:"))
        self.cmap_combo = QtWidgets.QComboBox()
        self.cmap_combo.addItems([AUTO_COLOR_MAP, *COLOR_MAPS])
        self.cmap_combo.setToolTip(
            "Which colour map the 2D maps are drawn in. On Automatic each map\n"
            "picks for itself: a diverging scale for a signed channel like\n"
            "dichro_xmcd, where which side of zero a cell falls on is the\n"
            "result, and an ordinary one everywhere else. Naming a map here\n"
            "applies it to every map shown instead.\n"
            "Only active while a colour map is shown."
        )
        self.cmap_combo.currentTextChanged.connect(self._update_plot)
        axis_row.addWidget(self.cmap_combo)

        self.center_btn = QtWidgets.QPushButton("Center on 0")
        self.center_btn.setCheckable(True)
        self.center_btn.setChecked(True)
        self.center_btn.setToolTip(
            "Put zero in the middle of the colour scale, by widening it to\n"
            "whichever end reaches further. A diverging map is read by where\n"
            "its middle colour falls, and fitted to the data that lands\n"
            "wherever the range happens to centre rather than at zero --\n"
            "which draws signal as though there were none. Clipped cells\n"
            "still saturate and the bar keeps the arrows it has earned.\n"
            "Only active while a diverging colour map is shown."
        )
        self.center_btn.toggled.connect(self._update_plot)
        axis_row.addWidget(self.center_btn)

        layout.addLayout(axis_row)

        # Second row for the curve-side buttons. The one above holds the
        # label and the colour-map controls, which are what belongs with
        # the "what is on the X and Y axes" readout; everything from
        # "Remove spikes" on acts on the curves themselves, in the order it
        # applies to them. Split in two because one row of all of these
        # ran past the right edge of a 1400-pixel window -- 1674 pixels of
        # rigid widgets, see the note by :attr:`reduce_row` below.
        button_row = QtWidgets.QHBoxLayout()

        # First in the row because it is first in the order the buttons along
        # it apply: spikes go, then the repeats inside a scan are averaged,
        # then whole scans, then the inversions and the sums. A point the
        # beam never lit has to leave before anything averages over it.
        self.spike_btn = QtWidgets.QPushButton("Remove spikes")
        self.spike_btn.setCheckable(True)
        self.spike_btn.setToolTip(
            "Drop the single points where the beam was gone. The monitor\n"
            "reads a fraction of a percent of its usual there and every\n"
            "channel goes with it, so the point holds no measurement -- yet\n"
            "it plots like any other, and in the XMCD panels one such point\n"
            "takes a whole energy with it: scan 239's XMuCD spans 0.511 with\n"
            "it and 0.026 without. Removed points leave a gap rather than a\n"
            "guess, and the panels keep all their energies, the reduction\n"
            "averaging whichever points of that energy did have beam.\n"
            "Only runs of a single point go. Where the beam was down for\n"
            "longer -- scan 244 lost 265 points together -- the scan shows\n"
            "it, which is not a spike but the run.\n"
            "Only active while there is a monitor to judge the beam by."
        )
        self.spike_btn.toggled.connect(self._update_plot)
        button_row.addWidget(self.spike_btn)

        self.average_btn = QtWidgets.QPushButton("Average repeats")
        self.average_btn.setCheckable(True)
        self.average_btn.setToolTip(
            "Gather the steps that sat at the same setting into one curve\n"
            "each, averaging the repeats -- a magnet pattern of\n"
            "[1, -1, -1, 1] becomes two curves rather than four. A scan\n"
            "stepping two positioners gathers only steps that agree on both.\n"
            "Only active when the selected scan steps inner positioners."
        )
        self.average_btn.toggled.connect(self._update_plot)
        button_row.addWidget(self.average_btn)

        # Its own button rather than a second meaning for the one above. That
        # one gathers the steps within a scan and is live only on a scan that
        # steps inner positioners; this gathers whole scans and is live only
        # on several. They compose -- the repeats inside each scan collapse
        # first, and the groups left are then matched across the files.
        self.average_scans_btn = QtWidgets.QPushButton("Average scans")
        self.average_scans_btn.setCheckable(True)
        self.average_scans_btn.setToolTip(
            "Gather the selected scans that are one measurement repeated\n"
            "into a single curve each, drawn in place of the repeats. Two\n"
            "scans are the same measurement when they ran the same plan over\n"
            "the same motors, the sample sat in the same place at the same\n"
            "temperature, and they stepped the same points -- 174, 175 and\n"
            "176 look alike but move the sample 0.2 mm between them, so they\n"
            "stay three curves. A scan stopped part way is averaged over the\n"
            "rows it reached. The new curve is named after every scan in it.\n"
            "With the XMCD panels on it joins the repeats into one reduction\n"
            "instead, over all four panels at once: 239 to 242 are one\n"
            "measurement run four times and draw one set of panels rather\n"
            "than four on top of each other.\n"
            "Only active while two or more scans are plotted."
        )
        self.average_scans_btn.toggled.connect(self._update_plot)
        button_row.addWidget(self.average_scans_btn)

        # A QPushButton with a menu rather than image_viewer's QToolButton:
        # this row is six push buttons, and a tool button's frame and its own
        # arrow would make it ragged. setMenu() supplies the indicator.
        self.right_btn = QtWidgets.QPushButton("Right scale")
        self.right_btn.setToolTip(
            "Draw whole scans against the right-hand Y axis, so that two runs\n"
            "of one channel can be compared when an offset between them is\n"
            "wider than either one's own swing: sharing a scale they sit at\n"
            "two heights in a frame stretched to hold both, and on separate\n"
            "ones each fills the frame and the shapes superimpose. The menu\n"
            'lists the scans now selected, and any curve "Add" has made --\n'
            "a difference is the one that needs this most. Sending every\n"
            "scan leaves nothing to compare against and so does nothing.\n"
            "Only active while two or more scans are plotted as curves."
        )
        self._right_menu = QtWidgets.QMenu(self.right_btn)
        # Rebuilt on every opening, as image_viewer's view menu is: the
        # selection changes underneath it and the menu cannot then go stale.
        self._right_menu.aboutToShow.connect(self._populate_right_menu)
        self.right_btn.setMenu(self._right_menu)
        button_row.addWidget(self.right_btn)

        # Both of these are the same widget as "Right scale" above and for
        # the same reason: a menu of the scans now selected, rebuilt as it
        # opens, ticking whole scans rather than fields.
        self.invert_btn = QtWidgets.QPushButton("Invert")
        self.invert_btn.setToolTip(
            "Turn whole scans upside down -- y becomes -y, so a dip reads as\n"
            "a peak of the same size and the statistics below can find its\n"
            "centre and width, which on a dip they leave blank. The menu\n"
            "lists the scans now selected; the ones left unticked are drawn\n"
            "as they were. Negating throws a scan clear of the one it is\n"
            "meant to be compared with, so it takes the right-hand scale\n"
            'when nothing else is using it -- as a tick in "Right scale",\n'
            "to clear there if the shared scale was wanted after all.\n"
            "Only active while scans are plotted as curves."
        )
        self._invert_menu = QtWidgets.QMenu(self.invert_btn)
        self._invert_menu.aboutToShow.connect(self._populate_invert_menu)
        self.invert_btn.setMenu(self._invert_menu)
        button_row.addWidget(self.invert_btn)

        self.add_btn = QtWidgets.QPushButton("Add")
        self.add_btn.setToolTip(
            "Draw the sum, or the difference, of two scans as a third curve\n"
            "of its own, keeping both originals. The second is read onto the\n"
            "first one's X by interpolation -- two runs rarely step quite the\n"
            "same points -- and where they do not overlap it is left blank.\n"
            "Both orders of the subtraction are offered, so either sign can\n"
            'be had. A scan ticked in "Invert" is inverted first. A\n'
            "difference is far smaller than the scans it came from, so the\n"
            "new curve takes the right-hand scale when nothing else is\n"
            'using it; "Right scale" lists it either way, to move it back.\n'
            "Only active while two or more scans are plotted as curves."
        )
        self._add_menu = QtWidgets.QMenu(self.add_btn)
        self._add_menu.aboutToShow.connect(self._populate_add_menu)
        self.add_btn.setMenu(self._add_menu)
        button_row.addWidget(self.add_btn)

        self.derivative_btn = QtWidgets.QPushButton("Show dY/dX")
        self.derivative_btn.setCheckable(True)
        self.derivative_btn.setToolTip(
            "Add the slope of every curve, as a dashed line on a third axis\n"
            "at the right. The statistics below gain a row per derivative,\n"
            "under the curve it came from: on a knife edge or an absorption\n"
            "edge, where the curve itself has no peak to measure, that row is\n"
            "where the edge sits and how wide it is.\n"
            "While this is on, Fit works on the derivative instead of the\n"
            "curve -- which is what makes those edges fittable at all."
        )
        self.derivative_btn.toggled.connect(self._update_plot)
        button_row.addWidget(self.derivative_btn)

        self.integrate_btn = QtWidgets.QPushButton("Integrate")
        self.integrate_btn.setCheckable(True)
        self.integrate_btn.setToolTip(
            "Add the area under every curve to the statistics below, in two\n"
            'columns: "Area" as the curve stands, "Net area" above the\n'
            "straight line joining its first and last points. On a rocking\n"
            "curve measured several times over, the area is what compares\n"
            "the repeats -- scans 32 to 38 of TiSe2 spread 21% in peak\n"
            "height and 15% in area -- and the difference between the two\n"
            "columns is the sloping background, 9 to 15% there and not the\n"
            "same share in any two scans. Trapezoidal, over every point\n"
            'drawn, so a gap left by "Remove spikes" is spanned by a\n'
            "straight line rather than left out.\n"
            "Only active while the scans are drawn as curves or panels."
        )
        self.integrate_btn.toggled.connect(self._update_plot)
        button_row.addWidget(self.integrate_btn)

        layout.addLayout(button_row)

        # The reduction controls go on a row of their own rather than at the
        # end of the one above. That row is full and rigid: two labels,
        # eleven buttons, a spin box and a combo want 1674 pixels, and none
        # of them wraps, so every minimum equals its own sizeHint and the row
        # gives nothing back under pressure -- it already pushes the window
        # past the 1400 asked for at startup. Another button, two labels, two
        # combos and a second button would be some 400 more. They also read
        # as one unit: what to reduce, from which channels, which way up.
        reduce_row = QtWidgets.QHBoxLayout()
        self.xmcd_btn = QtWidgets.QPushButton("XMCD panels")
        self.xmcd_btn.setCheckable(True)
        self.xmcd_btn.setToolTip(
            "Reduce the scan to XAS, XMCD, XMuCD and XNCD against energy,\n"
            "four stacked panels, every selected scan overlaid in its own\n"
            "colour. XNCD is even in the field, so the sample cannot make it\n"
            "-- whatever shows there is the helicity average failing to\n"
            "cancel, and the same leakage is in the XMuCD above it, which is\n"
            "why both are drawn and the status bar gives the two as a pair.\n"
            "A lock-in scan needs the scan at the opposite field selected\n"
            "with it: the field is stepped between the two files, not inside\n"
            "either, and scans at one sample position and temperature are\n"
            "reduced together as one measurement.\n"
            "Only active when the scan records the retarder and the magnet,\n"
            "or the lock-in channels."
        )
        self.xmcd_btn.toggled.connect(self._update_plot)
        reduce_row.addWidget(self.xmcd_btn)

        # Dropdowns rather than the Y and Norm ticks: the reduction needs
        # exactly one channel over exactly one monitor, while Y is
        # multi-choice and Norm deliberately starts clear.
        reduce_row.addWidget(QtWidgets.QLabel("Detector:"))
        self.detector_combo = QtWidgets.QComboBox()
        self.detector_combo.setToolTip(
            "Which channel the absorption is measured on. It starts on the\n"
            "pair the scan hints, where both halves of that pair are recorded\n"
            "and have beam on them, and otherwise walks to the first pair that\n"
            "gives a finite absorption. The hints need that fallback: scan 96\n"
            "hints a monitor no stream records, and the early scans here hint\n"
            "one that read a flat zero for the whole run.\n"
            "Only active while the XMCD panels are shown."
        )
        self.detector_combo.currentTextChanged.connect(self._on_channel_changed)
        reduce_row.addWidget(self.detector_combo)

        reduce_row.addWidget(QtWidgets.QLabel("Monitor:"))
        self.monitor_combo = QtWidgets.QComboBox()
        self.monitor_combo.setToolTip(
            "Which channel the detector is taken against. Which one carries\n"
            "the beam varies between runs -- bI0 reads a flat zero on the\n"
            "early scans here, where gI0 is the live one -- and a dead monitor\n"
            "leaves four empty panels and a word in the status bar.\n"
            "Only active while the XMCD panels are shown."
        )
        self.monitor_combo.currentTextChanged.connect(self._on_channel_changed)
        reduce_row.addWidget(self.monitor_combo)

        # Starts unticked, which is a plain ratio in both the places it now
        # applies. One button and one state covering the panels and the Norm
        # tick alike: it is the same question in both -- how a detector and a
        # monitor become an absorption -- and two buttons that could disagree
        # about it would draw the panels in units the curves below them were
        # not in. The cost is that the panels no longer open on log(mon/det):
        # a transmission measurement is ticked into it once per session.
        self.transmission_btn = QtWidgets.QPushButton("log(mon/det)")
        self.transmission_btn.setCheckable(True)
        self.transmission_btn.setToolTip(
            "Take the absorption as log(mon/det), which is what a measurement\n"
            "through the sample needs. Untick for a plain det/mon instead, the\n"
            "form a fluorescence channel wants -- the same choice pr_setup\n"
            "makes with its transmission flag.\n"
            "Applies to the XMCD panels, and to the ordinary plot wherever a\n"
            "Norm field is ticked: each Y field is then drawn as\n"
            "log(Norm / Y) rather than Y / Norm, a colour map with it.\n"
            "With no Norm ticked this ticks the monitor the scan hints, so a\n"
            "transmission scan takes one press rather than two.\n"
            "Only active while the panels are shown, or there is a monitor to\n"
            "be had -- a Norm tick, or a hint to make one from."
        )
        self.transmission_btn.toggled.connect(self._on_transmission_toggled)
        reduce_row.addWidget(self.transmission_btn)
        reduce_row.addStretch(1)
        layout.addLayout(reduce_row)

        # A row of its own rather than more width on either of the two above:
        # the axis row already wants 1674 pixels against the 1400 the window
        # asks for, and the reduction row reads as one unit about the
        # reduction that fitting is no part of. The cost is the ~30 pixels of
        # height this takes permanently from the canvas, which is the trade
        # made knowingly -- the controls are two widgets wide and could not
        # go anywhere else without crowding a row that has nothing to give.
        fit_row = QtWidgets.QHBoxLayout()
        fit_row.addWidget(QtWidgets.QLabel("Fit:"))
        self.shape_combo = QtWidgets.QComboBox()
        self.shape_combo.addItems(list(PEAK_SHAPES))
        self.shape_combo.setToolTip(
            "Peak shape fitted to every curve, on a sloping background.\n"
            "Gauss falls away fastest, a Lorentzian carries the most in its"
            " tails, and squared sits between them. Pseudo-Voigt blends a"
            " Gauss and a Lorentzian at one width, for a peak whose core"
            " and tails disagree about which it is, and fits the"
            ' proportion as well: "Fit eta" is how much of its area is'
            " Lorentzian (lmfit's fraction), 1 all of it and 0 none.\n"
            "That column stands blank where a free mixing would not hold"
            " -- it starts at equal heights (0.596) and is kept only if it"
            ' settles clear of either end, since a solver resting on "pure Gauss" or'
            ' "pure Lorentzian" has not measured a blend, and both of'
            " those are in this combo already. The fixed equal-height"
            " shape is fitted alongside in any case and whichever scores"
            " better is the one drawn, so the extra parameter can only"
            " help: at two peaks scan 34 goes R2 0.9984 to 0.9994 with it"
            " and scan 109 keeps the 0.9131 it had without, to the"
            " figure.\n"
            "The shape barely moves the fitted centre -- 0.0005 degrees"
            " across all four on scan 32 -- but it does move the width and"
            " height, by some 15%.\n"
            "So it is a width-and-height choice far more than a position one.\n"
            "Only active while curves are plotted; a colour map has no axis"
            " to fit along."
        )
        self.shape_combo.currentTextChanged.connect(self._update_plot)
        fit_row.addWidget(self.shape_combo)
        self.fit_btn = QtWidgets.QPushButton("Fit")
        self.fit_btn.setCheckable(True)
        self.fit_btn.setToolTip(
            "Fit the chosen peak shape plus a sloping line to every curve"
            " shown, and draw the model over it.\n"
            "Adds the fitted centre, width, height and R2 to the table,"
            " each value but R2 with its one-sigma uncertainty from lmfit,"
            ' as "value ± error".\n'
            "The fitted width disagrees with the FWHM column, and both are"
            " right: FWHM is a half-max crossing of the curve as it stands,"
            " while the fit takes the sloping background out from under it"
            " first -- 0.0421 against 0.0447 on scan 32.\n"
            "The height is likewise measured above that background, so it"
            " sits below the curve's own maximum.\n"
            '"Fit area" is the integrated intensity of the peak alone,'
            " height x width x a constant of the shape, worked out over"
            " the whole line rather than summed over the points drawn. It"
            ' is therefore not "Net area" and will not match it -- 2219'
            " against 2791 on scan 32 -- and because it does not depend on"
            " how wide the scan was, it is the one to compare repeats"
            " with. On a Lorentzian 6 to 11% of it is tail beyond the ends"
            " of the scan, and on a pseudo-Voigt whatever share of that"
            " its fitted eta asks for -- 4 to 7% at equal heights.\n"
            "Read R2 first. A peak model fitted to something that is not a"
            " peak comes back looking perfectly reasonable and is not: on"
            " the edge in scan 171 all four shapes report a centre to five"
            " figures and a width of a few thousandths, and only the R2 of"
            " 0.11 says the model describes nothing.\n"
            "A fit too far gone even for that is rejected outright, which"
            " leaves the row blank and says so in the status bar.\n"
            "Expect that often on an alignment scan: a step, a plateau or"
            " a monotonic rise holds no peak to find, and a peak the scan"
            " stepped over and caught in a single point (scan 25) is"
            " declined as well, since one sample fixes no width.\n"
            "With dY/dX shown the fit moves onto the derivative: the curve's"
            " own row blanks and the model is drawn over the dashed line"
            " instead. That is what fits a step -- a knife edge through the"
            " beam, or an absorption edge -- since the step itself holds no"
            " peak and is declined, while its derivative is the beam profile"
            " or the edge. Scans 101 to 106 fit at R2 0.99 that way and not"
            " at all on the curve.\n"
            "The converse is a trap: the derivative of a peak is a lobe up"
            " then a lobe down, so the fit takes one lobe, puts the centre"
            " beside the true one, and flips the height's sign between"
            " repeats that are otherwise identical (scans 32 to 38, R2 0.52"
            " to 0.71). Read R2 and the sign together.\n"
            '"Multi" at two peaks is the way out of it: two lobes are two'
            " peaks, and fitting them as such takes those same scans to R2"
            " 0.96 to 0.99, with the heights coming back opposite in sign"
            " as the two lobes are.\n"
            "Scan 34 is the one exception, at 0.90, and for a reason worth"
            " knowing: its curve is itself two peaks, so its derivative"
            " has four lobes and two components cannot be all of them.\n"
            "Differentiating also amplifies noise, so a derivative too ragged"
            " for its own step size is declined outright -- scan 171 is.\n"
            "Only active while curves are plotted; a colour map has no axis"
            " to fit along."
        )
        self.fit_btn.toggled.connect(self._update_plot)
        fit_row.addWidget(self.fit_btn)
        # Beside the fit it modifies rather than further along the row, so
        # that the shape, the count and the button read as one control.
        self.multi_btn = QtWidgets.QPushButton("Multi")
        self.multi_btn.setCheckable(True)
        self.multi_btn.setToolTip(
            "Fit more than one peak at once, over a single shared sloping"
            " background.\n"
            "Three cases it was built for, all in TiSe2: two peaks that"
            " barely overlap (scan 109, which one peak cannot fit at all"
            " and two fit at R2 0.92), two that overlap badly (scan 34,"
            " whose second peak at 44.7406 is a shoulder on the flank of"
            " the first and shows no maximum of its own -- 0.982 to"
            " 0.992), and the derivative of a peak (scan 31 with dY/dX"
            " shown, 0.641 to 0.990).\n"
            'That last one repairs the trap the "Fit" button warns'
            " about: the derivative of a peak is a lobe up then a lobe"
            " down, and fitting two peaks fits both lobes instead of"
            " locking onto one -- scans 32 to 38 go from R2 0.52-0.71 to"
            " 0.96-0.99. Scan 34 is the exception at 0.90, being itself"
            " two peaks, so its derivative has four lobes and two"
            " components cannot cover them.\n"
            "Each peak gets a row of its own in the table, numbered from"
            " the left, and the curve's own row goes blank: a sum of two"
            " peaks has no one centre or width to put there.\n"
            "Leave it off unless the curve in front of you needs it."
            " Asked for two peaks a single peak is divided rather than"
            " refused, and the division looks perfectly reasonable: scan"
            " 32 comes back as a broad base of FWHM 0.0914 beneath a"
            " sharp core of 0.0347, where the peak is really 0.0447 and"
            " neither number is it.\n"
            "R2 cannot warn you of that and must not be read as if it"
            " could -- more peaks always fit better, so it only ever"
            " rises (scan 32, 0.978 on one peak and 0.998 on two). The"
            " heights and widths of the separate rows are what tell a"
            " real second peak from a divided one.\n"
            "Only active while a fit is being made."
        )
        self.multi_btn.toggled.connect(self._update_plot)
        fit_row.addWidget(self.multi_btn)
        self.peaks_combo = QtWidgets.QComboBox()
        self.peaks_combo.addItems(PEAK_COUNTS)
        self.peaks_combo.setToolTip(
            "How many peaks are fitted at once.\n"
            "There is no reading it off the data: the count is the one"
            " thing a peak finder cannot supply. On scan 34 it finds one"
            " peak where there are two, because the second is a shoulder"
            " and not a maximum, and on scan 109 it offers six candidates"
            " where there are two.\n"
            'Two answers all three of the cases "Multi" was built for,'
            " and three does not improve on them. Scan 34 reaches 0.997"
            " from 0.992 only by cutting its taller peak in two, and scan"
            " 109 is declined outright: the third component comes back as"
            " a dip between the two real peaks, and paying for it narrows"
            " the left one to 0.0197 against a step of 0.0250.\n"
            "Each peak costs three more parameters, so more of them need"
            " a longer scan: 7 points for one, then 3 more apiece.\n"
            "Changing the count mid-series moves every number, so a trend"
            " across scans has to be made at one setting -- on the knife"
            " edge, scan 101's width reads 0.0210 at one peak and 0.0234"
            " at two, which is wider than the drift being looked for.\n"
            'Only active while "Multi" is on.'
        )
        self.peaks_combo.currentTextChanged.connect(self._update_plot)
        fit_row.addWidget(self.peaks_combo)
        self.parts_btn = QtWidgets.QPushButton("Parts")
        self.parts_btn.setCheckable(True)
        self.parts_btn.setToolTip(
            "Draw what the fit is made of, as well as the fit itself.\n"
            'The sloping background goes in dash-dot, and with "Multi"'
            " on each peak goes in dots -- drawn on the background, not"
            " from zero, so a component sits over the part of the curve"
            " it is claiming. Scan 109's background is around 800 counts,"
            " and from zero its peaks would be nowhere near the data.\n"
            "This is how to see a component that is not really there."
            ' "Multi" divides a single peak rather than refusing it, and'
            " the division reads perfectly well as a sum -- it is the two"
            " dotted lines that show one of them lying flat along the"
            " background, or two of them stacked on the same bump. On"
            " scan 32 at two peaks they sit at the same place, a broad"
            " base under a sharp core; on scan 109 they stand over"
            " separate peaks, which is what a real pair looks like.\n"
            "A single peak adds the background alone: its one component"
            " plus that background is the fitted line already drawn.\n"
            "All of it is drawn in the curve's own colour and left out of"
            " the legend, which would otherwise grow four entries a"
            " curve.\n"
            "Only active while a fit is being made."
        )
        self.parts_btn.toggled.connect(self._update_plot)
        fit_row.addWidget(self.parts_btn)
        # On the same row as the fit it reads from, which is also the only
        # row with width to spare: these take it to 996 pixels of the 1400
        # the window asks for, where axis_row alone already wants 1674.
        # 709 of the 996 were here before the X axis combo; the 207 it adds
        # are why that combo is pinned to a width a few lines below rather
        # than left to grow to the longest field name it happens to hold,
        # which would put the row over the 1400 on its own.
        fit_row.addWidget(QtWidgets.QLabel("Plot:"))
        self.trend_combo = QtWidgets.QComboBox()
        self.trend_combo.addItems(list(TREND_QUANTITIES))
        self.trend_combo.setToolTip(
            "Which fitted quantity the trend plots, the combo after it"
            " choosing what against.\n"
            "Height is the peak above the fitted background, FWHM its width,"
            " centre where it sits, and area the integrated intensity of the"
            " peak alone.\n"
            "Area is the one to compare repeats with: it does not depend on"
            " how wide the scan was, where height alone misses a peak that"
            " spread out rather than weakened. Centre is the one to watch"
            " against a baseline axis -- a peak moving as something is"
            " driven is the measurement scans 32 to 39 were taken for.\n"
            "Eta is the pseudo-Voigt's fitted mixing, 1 a pure Lorentzian"
            " and 0 a pure Gauss. It is blank for every other shape, and"
            " for a peak whose mixing would not stand.\n"
            "The export at the end of this row writes all of them at once.\n"
            "Only active while the trend is shown."
        )
        self.trend_combo.currentTextChanged.connect(self._update_plot)
        fit_row.addWidget(self.trend_combo)
        fit_row.addWidget(QtWidgets.QLabel("vs"))
        self.trend_x_combo = QtWidgets.QComboBox()
        self.trend_x_combo.addItems([TREND_X_SCAN])
        # The one combo here whose entries are not written into the source,
        # and baseline names run to 37 characters, so it is held to a width
        # rather than left to size itself to its longest entry: it would
        # swallow the row and change width on every selection. The popup
        # still opens as wide as it needs, so nothing becomes unreadable.
        # ...WithIcon because Qt6 removed the plain AdjustToMinimumContentsLength
        # and this is the only survivor that honours setMinimumContentsLength.
        # It reserves width for an icon the combo does not have, which costs a
        # few pixels and changes nothing else.
        self.trend_x_combo.setSizeAdjustPolicy(
            QtWidgets.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon
        )
        self.trend_x_combo.setMinimumContentsLength(16)
        self.trend_x_combo.setToolTip(
            "What the trend plots against: the scan number, or a baseline"
            " reading the whole selection shares.\n"
            "Scans 32 to 39 are the case it was built for, stepping"
            " huber_euler_ana_eta from 0 to 90 degrees. Against the scan"
            " number the fitted area is eight points in a row; against eta"
            " it is the curve those eight were measured to draw.\n"
            "Only fields that actually moved are offered, the most moved"
            ' first, and "moved" is judged against how far each drifted'
            " within a scan. Without that second half the list is headed by"
            " the beam diagnostics, which wander further than anything"
            " deliberate here and mean nothing on this axis.\n"
            "The list is built from the selection, so it changes with it. A"
            " selection holding nothing that moved offers the scan number"
            " alone, and a chosen field the next selection does not share"
            " falls back to it.\n"
            "Two scans sitting at the same value put two points on the same"
            " vertical -- scan 39 returns eta to 0 and lands under scan 32 --"
            " which is the data saying the series closed where it opened.\n"
            "Only active while the trend is shown."
        )
        self.trend_x_combo.currentTextChanged.connect(self._update_plot)
        fit_row.addWidget(self.trend_x_combo)
        self.trend_btn = QtWidgets.QPushButton("Plot")
        self.trend_btn.setCheckable(True)
        self.trend_btn.setToolTip(
            "Trend the chosen fitted quantity across the selected scans, in"
            " a second plot sharing the width with the first. The combo"
            " after the quantity chooses the axis: the scan number, or a"
            " baseline reading the selection shares.\n"
            "One line per Y field, over whatever the fit ran on -- so with"
            " dY/dX shown it trends the derivative's fit, and the axis says"
            " so.\n"
            'It plots the fitted numbers only, never the "Center"/"FWHM"'
            ' crossings or the "Net area" trapezoid: mixing a fitted width'
            " and a measured one into one line would compare two different"
            ' measurements. That is why it needs "Fit".\n'
            "Scans 101 to 127 are the case it was built for: a knife edge"
            " driven through the beam, whose derivative gives the beam size,"
            " trended over ten repeats to show it drifting between 0.0198"
            " and 0.0217.\n"
            "A scan whose fit was declined leaves a gap rather than a line"
            " drawn straight across it.\n"
            'With "Multi" on there is a line per peak as well as per'
            ' field, named "peak 1", "peak 2" and so on from the left.'
            " Numbering them by position rather than by height is what"
            " makes a line follow one peak through a set of repeats, even"
            " across the scan where the two swap which is the taller.\n"
            "Make the whole series at one count. Changing it partway moves"
            " every number, by more than the drift above: the same knife"
            " edge reads 0.0210 at one peak and 0.0234 at two.\n"
            "Averaged and combined curves are left out: they keep only their"
            " first member's file name, so they have no scan number of their"
            " own to sit at.\n"
            'Only active while curves are plotted and "Fit" is on.'
        )
        self.trend_btn.toggled.connect(self._update_plot)
        fit_row.addWidget(self.trend_btn)
        self.fit_export_btn = QtWidgets.QPushButton("Export…")
        self.fit_export_btn.setToolTip(
            "Write the fitted numbers of every selected scan to a file,"
            " one row per scan, against the axis chosen beside it.\n"
            "All of them, not only the quantity being plotted: centre,"
            " FWHM, height and area side by side, since those four are"
            " read together and four files would have to be joined back"
            " up. A pseudo-Voigt adds its fitted eta.\n"
            'With "Multi" on each peak gets its own set of columns,'
            " named as the trend names its lines.\n"
            'With "Integrate" on the curve\'s own trapezoids come too,'
            " as curve_area and curve_net_area -- one pair per Y field,"
            " since they measure the curve and not a peak of it.\n"
            "A scan whose fit was declined writes nan, as a gap in the"
            " plot beside it.\n"
            'The header is the one the "Export…" at the top writes, so'
            " the two files say the same thing about where the numbers"
            " came from. That one writes the curves themselves.\n"
            "Only active while the trend is shown."
        )
        self.fit_export_btn.clicked.connect(self._export_fits)
        fit_row.addWidget(self.fit_export_btn)
        # Both a combo and a button carry Qt's grow flag, so without this the
        # two would spread across the whole window. reduce_row ends the same
        # way; axis_row gets the same effect from its stretching label.
        fit_row.addStretch(1)
        layout.addLayout(fit_row)

        canvas_box = QtWidgets.QVBoxLayout()
        self.figure = Figure(figsize=(6, 4))
        self.canvas = FigureCanvasQTAgg(self.figure)
        # One plot normally, and one per Y field when a scan splits into
        # several curves per field and overlaying them all would be a thicket,
        # or when each field gets its own colour map -- see _set_panels, which
        # builds them on demand, stacked for curves and in a row for maps.
        self._panels: list[tuple] = []
        self._panels_across = False
        # Gives the standard matplotlib "zoom to rectangle" (drag to zoom),
        # pan, and home/back/forward view-history controls.
        self.toolbar = NavigationToolbar2QT(self.canvas, panel)
        self._set_panels(1)

        # The toolbar's built-in coordinate label lives inside the QToolBar, so
        # once the readout grows past the space left over Qt shunts it into the
        # overflow area and it vanishes -- which it did as soon as the labels
        # carried field names. Route the message to a label of our own, on the
        # row below, where it has the full width to itself.
        self.coord_label = QtWidgets.QLabel("")
        self.coord_label.setTextInteractionFlags(
            QtCore.Qt.TextInteractionFlag.TextSelectableByMouse
        )
        if hasattr(self.toolbar, "locLabel"):
            self.toolbar.locLabel.hide()
        self.toolbar.set_message = self.coord_label.setText

        # Beside the toolbar rather than in the button rows below: they only
        # change how the axes are drawn, as the toolbar's own tools do, and
        # those rows are already as wide as the window allows. Checkable, so
        # the state survives every redraw -- _apply_log_scales puts it back
        # on the fresh axes each draw makes.
        self.log_x_btn = QtWidgets.QPushButton("Log X")
        self.log_x_btn.setCheckable(True)
        self.log_x_btn.setToolTip(
            "Draw the X axis on a logarithmic scale.\n"
            "Points at or below zero are left out while it is on."
        )
        self.log_x_btn.toggled.connect(self._toggle_log_scales)
        self.log_y_btn = QtWidgets.QPushButton("Log Y")
        self.log_y_btn.setCheckable(True)
        self.log_y_btn.setToolTip(
            "Draw the Y axes -- the right-hand ones too -- on a logarithmic\n"
            "scale. Points at or below zero are left out while it is on."
        )
        self.log_y_btn.toggled.connect(self._toggle_log_scales)

        toolbar_row = QtWidgets.QHBoxLayout()
        toolbar_row.setContentsMargins(0, 0, 0, 0)
        toolbar_row.addWidget(self.toolbar)
        toolbar_row.addWidget(self.log_x_btn)
        toolbar_row.addWidget(self.log_y_btn)
        toolbar_row.addWidget(self.coord_label, 1)
        canvas_box.addLayout(toolbar_row)
        canvas_box.addWidget(self.canvas, 1)
        canvas_widget = QtWidgets.QWidget()
        canvas_widget.setLayout(canvas_box)

        # A figure of its own, deliberately not routed through _set_panels:
        # that helper clears self.figure and owns a single set of axes,
        # twins, colour bars and a default format_coord, so a second caller
        # would tear down the first's. This one is built once and its axis
        # cleared per draw.
        trend_box = QtWidgets.QVBoxLayout()
        self.trend_figure = Figure(figsize=(4, 4))
        self.trend_canvas = FigureCanvasQTAgg(self.trend_figure)
        self.trend_ax = self.trend_figure.add_subplot(111)
        self.trend_toolbar = NavigationToolbar2QT(self.trend_canvas, panel)
        # This one keeps matplotlib's own coordinate label, where the main
        # toolbar's is rerouted to a label below it. The reason there was
        # that readouts carrying field names outgrew the QToolBar and Qt
        # hid them in the overflow; a trend reads "scan number, value" and
        # fits. Its save button is also the only way to write this figure
        # out -- Export's savefig takes the main one alone.
        trend_box.addWidget(self.trend_toolbar)
        trend_box.addWidget(self.trend_canvas, 1)
        self.trend_widget = QtWidgets.QWidget()
        self.trend_widget.setLayout(trend_box)
        self.trend_widget.setVisible(False)

        # Equal stretch so that "sharing the space equally" survives a window
        # resize; the sizes themselves are set when the panel is first shown,
        # once rather than on every draw, so that a drag of the handle is not
        # undone by the next redraw.
        self.plot_split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal)
        self.plot_split.addWidget(canvas_widget)
        self.plot_split.addWidget(self.trend_widget)
        self.plot_split.setStretchFactor(0, 1)
        self.plot_split.setStretchFactor(1, 1)
        layout.addWidget(self.plot_split, 1)

        layout.addWidget(
            QtWidgets.QLabel("Peak statistics (per plotted curve):")
        )
        self.stats_table = QtWidgets.QTableWidget(0, len(STATS_COLUMNS))
        self.stats_table.setHorizontalHeaderLabels(STATS_COLUMNS)
        self.stats_table.horizontalHeader().setStretchLastSection(True)
        self.stats_table.setEditTriggers(
            QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers
        )
        vertical_header = self.stats_table.verticalHeader()
        vertical_header.setMinimumSectionSize(16)
        # Compact rows, so that the few the table is allowed take as little
        # off the plot as possible.
        vertical_header.setDefaultSectionSize(18)
        # defaultSectionSize only wins when the rows are not auto-sized.
        vertical_header.setSectionResizeMode(
            QtWidgets.QHeaderView.ResizeMode.Fixed
        )
        self._size_stats_table(0)
        layout.addWidget(self.stats_table)
        return panel

    def _build_baseline_panel(self) -> QtWidgets.QWidget:
        panel = QtWidgets.QWidget()
        layout = QtWidgets.QVBoxLayout(panel)

        top = QtWidgets.QHBoxLayout()
        top.addWidget(QtWidgets.QLabel("Baseline (before/after) for file:"))
        self.baseline_combo = QtWidgets.QComboBox()
        self.baseline_combo.currentIndexChanged.connect(self._update_baseline)
        top.addWidget(self.baseline_combo, 1)
        layout.addLayout(top)

        self.baseline_table = QtWidgets.QTableWidget(0, 4)
        self.baseline_table.setHorizontalHeaderLabels(
            ["Field", "Before scan", "After scan", "Δ (after − before)"]
        )
        self.baseline_table.horizontalHeader().setStretchLastSection(True)
        self.baseline_table.setEditTriggers(
            QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers
        )
        self.baseline_table.setSortingEnabled(True)
        layout.addWidget(self.baseline_table)
        return panel

    def _build_metadata_panel(self) -> QtWidgets.QWidget:
        panel = QtWidgets.QWidget()
        layout = QtWidgets.QVBoxLayout(panel)

        top = QtWidgets.QHBoxLayout()
        top.addWidget(QtWidgets.QLabel("Metadata for file:"))
        self.metadata_combo = QtWidgets.QComboBox()
        self.metadata_combo.currentIndexChanged.connect(self._update_metadata)
        top.addWidget(self.metadata_combo, 1)
        layout.addLayout(top)

        # iconfig and session_state alone run to hundreds of lines, so a
        # key is easier found by typing than by unfolding.
        self.metadata_filter = QtWidgets.QLineEdit()
        self.metadata_filter.setPlaceholderText("Filter keys/values")
        self.metadata_filter.setClearButtonEnabled(True)
        self.metadata_filter.textChanged.connect(self._filter_metadata)
        layout.addWidget(self.metadata_filter)

        self.metadata_tree = QtWidgets.QTreeWidget()
        self.metadata_tree.setColumnCount(2)
        self.metadata_tree.setHeaderLabels(["Key", "Value"])
        self.metadata_tree.setEditTriggers(
            QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers
        )
        self.metadata_tree.setTextElideMode(QtCore.Qt.TextElideMode.ElideRight)
        self.metadata_tree.setUniformRowHeights(True)
        self.metadata_tree.header().setStretchLastSection(True)
        layout.addWidget(self.metadata_tree)
        return panel

    # -- Directory / file list -------------------------------------------

    def _choose_directory(self):
        start = str(self._directory) if self._directory else ""
        directory = QtWidgets.QFileDialog.getExistingDirectory(
            self, "Choose a directory of HDF5 files", start
        )
        if directory:
            self._set_directory(Path(directory))
            # Remembered here as well as on close, so that a session killed
            # from the terminal, or one that never ends tidily, still comes
            # back where it was asked to go.
            self._remember_directory()

    def _set_directory(self, directory: Path):
        """Browse *directory*, without that alone deciding what is remembered.

        Nothing is written here. This runs for the directory handed in on the
        command line and for the one a test harness constructs the window
        with, and either writing itself down would replace what the last real
        session chose: start the viewer once from a script pointed at
        somewhere else and the next plain start would open there instead.
        """
        self._directory = directory
        self.dir_label.setText(str(directory))
        # Its scans are files of the directory being left.
        self._series_request = None
        self._reload_file_list()

    def _remember_directory(self):
        """Store the directory being browsed as the one to open next time."""
        if self._directory is not None:
            self._settings.setValue("last_directory", str(self._directory))

    def closeEvent(self, event):
        """Remember the directory in view, rather than the last one opened.

        Which is not the same thing once a second window is in play. Writing
        at open time instead meant whichever viewer was *started* last had the
        final say for good: open one on lineup and another on tests, close the
        second, work on in the first for an hour, and the next start still
        came up in tests, because the first window never wrote anything again.
        Closing is the moment that actually says where the work was.
        """
        self._remember_directory()
        super().closeEvent(event)

    def _reload_file_list(self):
        """List the directory, filling in each file's scan details as we go.

        The scan columns are read for every file up front rather than on
        selection, so the listing can be scanned for the run you want. Reads are
        cached per (path, mtime, size), so a Refresh only touches new or changed
        files.
        """
        if self._directory is None:
            self.file_table.setRowCount(0)
            return
        selected_names = {path.name for path in self._selected_paths()}
        self.file_table.blockSignals(True)
        self.file_table.setRowCount(0)
        # Only the scans: the detector image files carry no scan metadata, and
        # their frames are reached through "Load Image…" anyway. The listing is
        # not recursive either, so a per-detector subdirectory stays out of it.
        files = [
            p
            for p in list_hdf_files(self._directory)
            if read_scan_info(p)["is_scan"]
        ]
        self.file_table.setRowCount(len(files))
        restore: list[int] = []
        for row, path in enumerate(files):
            for column, text in enumerate(self._scan_row(path)):
                item = QtWidgets.QTableWidgetItem(text)
                if column == 0:
                    item.setData(QtCore.Qt.ItemDataRole.UserRole, str(path))
                elif column in (IMAGE_COLUMN, SPECTRUM_COLUMN):
                    item.setTextAlignment(QtCore.Qt.AlignmentFlag.AlignCenter)
                self.file_table.setItem(row, column, item)
            if path.name in selected_names:
                restore.append(row)
        self._select_rows(restore)
        self.file_table.blockSignals(False)
        self.status.showMessage(f"{len(files)} scan(s) in {self._directory}.")
        self._on_selection_changed()

    def _select_rows(self, rows: list[int]):
        """Select every one of *rows*.

        Not ``selectRow`` in a loop: in ExtendedSelection mode each call
        *replaces* the selection, so restoring a multi-file selection after a
        Refresh would keep only the last row.
        """
        model = self.file_table.model()
        last_column = self.file_table.columnCount() - 1
        selection = QtCore.QItemSelection()
        for row in rows:
            selection.select(model.index(row, 0), model.index(row, last_column))
        self.file_table.selectionModel().select(
            selection,
            QtCore.QItemSelectionModel.SelectionFlag.Select
            | QtCore.QItemSelectionModel.SelectionFlag.Rows,
        )

    @staticmethod
    def _scan_row(path: Path) -> list[str]:
        """One file's cells: its scan number, then what that scan was."""
        info = read_scan_info(path)
        motors = ", ".join(name for name, *_ in info["ranges"]) or ", ".join(
            info["motors"]
        )
        span = ", ".join(
            f"{start:.6g} → {stop:.6g}"
            for _name, start, stop, _n in info["ranges"]
        )
        return [
            scan_number(path),
            HAS_FILE if resolve_image_file(path) is not None else NO_FILE,
            HAS_FILE if resolve_spectrum_file(path) is not None else NO_FILE,
            info["plan"],
            motors,
            span,
            "x".join(str(n) for n in info["shape"])
            if len(info["shape"]) == 2
            else str(info["points"]),
            "" if info["count_time"] is None else f"{info['count_time']:.6g}",
        ]

    def _selected_paths(self) -> list[Path]:
        paths = []
        for row in sorted(
            {index.row() for index in self.file_table.selectedIndexes()}
        ):
            item = self.file_table.item(row, 0)
            if item is not None:
                paths.append(Path(item.data(QtCore.Qt.ItemDataRole.UserRole)))
        return paths

    # -- Selection handling -----------------------------------------------

    def _on_selection_changed(self):
        paths = self._selected_paths()
        self._update_file_label(paths)
        self._update_hkl_label(paths)
        self._update_image_button(paths)
        self._update_spectrum_button(paths)
        if not paths:
            # Only what describes the table, which is about to be emptied.
            # The ticks and the kind they belong to are left alone: selecting
            # the same kind of scan again puts them straight back.
            self._fields = []
            self._fields_stream = ""
            self._syncing_fields = True
            self.field_table.setRowCount(0)
            self._syncing_fields = False
            self.stream_combo.blockSignals(True)
            self.stream_combo.clear()
            self.stream_combo.blockSignals(False)
            self.baseline_combo.clear()
            self.metadata_combo.clear()
            self._refresh_reduce_channels([])
            self._update_plot()
            self._update_baseline()
            self._update_metadata()
            return
        self._refresh_stream_combo(paths)
        self._refresh_field_lists(paths, self.stream_combo.currentText())
        self._refresh_reduce_channels(paths)
        self._refresh_baseline_combo(paths)
        self._refresh_metadata_combo(paths)
        self._auto_check_xmcd()
        self._update_plot()
        self._update_baseline()
        self._update_metadata()

    def _auto_check_xmcd(self):
        """Pre-tick XMCD when the stream on screen is ``dichro_monitor``.

        That stream is where the panels or the maps are the point of the
        scan -- primary carries the raw retarder-stepped points, which
        plotted as they stand are a 1D view of the measurement before the
        split. A user who picked that stream wanted the split, so opening
        on the 1D view and asking them to tick again is a round trip.

        Does nothing when XMCD is already on, when the stream is anything
        else, or when the selection holds no scan the split can run on.
        Signals are blocked round the tick: the caller is about to run
        :meth:`_update_plot` already, and two redraws for one gesture
        would strobe the plot area.
        """
        if (
            self.stream_combo.currentText() != DICHRO_STREAM
            or self.xmcd_btn.isChecked()
        ):
            return
        if not any(
            reduce_channels(path) or has_dichro_stream(path)
            for path in self._selected_paths()
        ):
            return
        self.xmcd_btn.blockSignals(True)
        try:
            self.xmcd_btn.setChecked(True)
        finally:
            self.xmcd_btn.blockSignals(False)

    def _refresh_stream_combo(self, paths: list[Path]):
        """Offer the streams the selection holds and settle on one to plot.

        A dichro scan leads with its reduced ``dichro_monitor`` stream, since
        the XAS and XMCD there are what the scan was run for; anything else
        leads with ``primary``. A stream picked by hand is kept as long as the
        selection still offers it.
        """
        names: list[str] = []
        for path in paths:
            for name in scan_streams(path):
                if name not in names:
                    names.append(name)
        if DICHRO_STREAM in names:
            wanted = DICHRO_STREAM
        else:
            wanted = names[0] if names else ""
        if not self._stream_is_auto and self._manual_stream in names:
            wanted = self._manual_stream
        self.stream_combo.blockSignals(True)
        try:
            self.stream_combo.clear()
            self.stream_combo.addItems(names)
            if wanted:
                self.stream_combo.setCurrentText(wanted)
        finally:
            self.stream_combo.blockSignals(False)
        # Nothing to choose between, so nothing to choose with.
        self.stream_combo.setEnabled(len(names) > 1)

    def _on_stream_changed(self, name: str):
        """Follow a stream picked by hand, and stay on it across scans."""
        self._stream_is_auto = False
        self._manual_stream = name
        paths = self._selected_paths()
        if not paths:
            return
        self._refresh_field_lists(paths, name)
        self._auto_check_xmcd()
        self._update_plot()

    def _refresh_field_lists(self, paths: list[Path], stream: str):
        # Union of the stream's fields across every selected file, in the first
        # file's order (which, absent track_order, is alphabetical). A
        # selection with no stream to speak of -- a file holding none the
        # viewer can plot -- leaves the table empty.
        fields: list[str] = []
        seen: set[str] = set()
        if stream:
            for path in paths:
                for name in stream_fields(path, stream):
                    if name not in seen:
                        fields.append(name)
                        seen.add(name)

        # The scan that leads the selection decides all three columns -- the
        # axis it scanned for X and its hinted detectors for Y, with Norm
        # clear unless the stream asks (see default_monitor_field) -- but it
        # decides them only when the kind of scan changes. Within one kind the
        # ticks stand: a run of lineup scans is stepped through one at a time,
        # and having to re-tick the detector on each would make the comparison
        # they were taken for unworkable.
        #
        # What the hints are there for is the move between kinds. A tick made
        # on a mesh scan governing the energy scan opened after it was the old
        # behaviour here, and the trouble with it was that a field ticked an
        # hour ago, on a scan since forgotten, decided what the scan now on
        # screen showed. scan_kind draws the line at the hints themselves: the
        # ticks stand until the scan on screen asks for something the one
        # before it did not.
        #
        # Bringing a second scan alongside the first is not a move between
        # kinds either, even when it is a different kind of scan: the scan the
        # ticks were made for is still on screen, and the whole point of
        # adding the second one is to see the same channels on both. So the
        # ticks also stand while the scan that seeded them is still selected,
        # whichever end the new one was added at.
        kind = scan_kind(paths[0], fields, stream)
        preferred_x, hinted_y = kind[2], kind[3]
        preferred_y = list(hinted_y)
        keeping = kind == self._fields_kind or self._fields_leader in {
            str(path) for path in paths
        }
        # Norm is the exception to the kind rule: a monitor ticked on one scan
        # still divides the next, whatever kind of scan that is, and one left
        # clear stays clear. It is never read off the hints here, which is
        # where it starts anyway (see default_monitor_field). A monitor the
        # selection no longer records gives way to nothing.
        kept_x, kept_y, kept_norm = self._kept
        preferred_norm = kept_norm if kept_norm in seen else ""
        if keeping:
            # What was ticked wins, as long as the selection still records it:
            # the kept ticks outlive the table they were made on, and a second
            # scan can be dropped as well as added, so a tick whose field went
            # with it has to give way to the hint. An empty Y is only ever what
            # is left when every ticked field has gone.
            live_y = [name for name in kept_y if name in seen]
            preferred_x = kept_x if kept_x in seen else preferred_x
            preferred_y = live_y if live_y or not kept_y else preferred_y
        else:
            # Only a re-seed records the kind, so that the ticks stay attached
            # to the kind of scan they were made for rather than to a mixed
            # selection they merely survived.
            self._fields_kind = kind
            self._fields_leader = str(paths[0])

        if fields == self._fields and stream == self._fields_stream:
            # The same fields as the last scan, so the table itself can stand
            # -- but the ticks on it belonged to that scan, and this need not
            # be one of the same kind. An X the new scan does not name is the
            # exception: clearing it would leave nothing to plot against, so
            # it keeps the one it has.
            if preferred_x and preferred_x != self._x_field():
                self._set_checked(FIELD_X, [preferred_x])
            if preferred_y != self._checked_y_fields():
                self._set_checked(FIELD_Y, preferred_y)
            if preferred_norm != self._monitor_field():
                self._set_checked(FIELD_NORM, [preferred_norm])
            self._remember_fields()
            return
        self._fields = fields
        self._fields_stream = stream

        # A new field set, so the table is rebuilt and the ticks go on from
        # scratch. A preference read from hints already names one of *fields*,
        # having been resolved against it; one carried over from the previous
        # selection need not, since the scan that recorded it may be the one
        # just dropped, so both are filtered here rather than only the second.
        current_x = preferred_x if preferred_x in seen else ""
        current_y = {name for name in preferred_y if name in seen}
        current_norm = preferred_norm if preferred_norm in seen else ""

        self._syncing_fields = True
        try:
            self.field_table.setRowCount(0)
            self.field_table.setRowCount(len(fields))
            for row, name in enumerate(fields):
                label = QtWidgets.QTableWidgetItem(name)
                self.field_table.setItem(row, 0, label)
                states = (
                    (FIELD_X, name == current_x),
                    (FIELD_Y, name in current_y),
                    (FIELD_NORM, name == current_norm),
                )
                for column, checked in states:
                    item = QtWidgets.QTableWidgetItem()
                    item.setFlags(
                        (item.flags() | QtCore.Qt.ItemFlag.ItemIsUserCheckable)
                        & ~QtCore.Qt.ItemFlag.ItemIsSelectable
                    )
                    item.setCheckState(
                        QtCore.Qt.CheckState.Checked
                        if checked
                        else QtCore.Qt.CheckState.Unchecked
                    )
                    item.setTextAlignment(QtCore.Qt.AlignmentFlag.AlignCenter)
                    self.field_table.setItem(row, column, item)
        finally:
            self._syncing_fields = False
        self.field_table.resizeColumnsToContents()
        self.field_table.horizontalHeader().setSectionResizeMode(
            0, QtWidgets.QHeaderView.ResizeMode.Stretch
        )
        self._remember_fields()

    def _remember_fields(self):
        """Hold on to the ticks, so the next scan of this kind opens on them."""
        self._kept = (
            self._x_field(),
            self._checked_y_fields(),
            self._monitor_field(),
        )

    def _refresh_reduce_channels(self, paths: list[Path]):
        """Offer the reducible scan's channels and settle on a detector and monitor.

        A pair chosen by hand stands for as long as it still works: every
        redraw goes through _update_plot rather than through here, so picking
        a channel and then toggling dY/dX or adding a scan alongside keeps it.
        It gives way only when a newly selected scan does not record it, or
        records it dead -- and that is not a nicety either, since the pair
        that reduces is a fact about the run. The scans here before 33 need
        bI1/gI0 and 96 onwards bI1/bI0, and carrying one over to the other
        leaves four empty panels with nothing on screen to say why.

        A looser rule than the one the X, Y and Norm ticks follow, which lets
        go of a hand choice as soon as the scan selected asks for something
        else (see :func:`scan_kind`). A pair here is held on to past that,
        because what a scan asks for is no guide at all to which channels
        reduce -- see :func:`reduce_defaults`.
        """
        # The first scan that can be reduced, not paths[0]: selecting a plain
        # scan alongside a dichro one should still offer the dichro one's
        # channels, and which of the two leads is only where they happen to
        # sit in the listing.
        leader = next((path for path in paths if reduce_channels(path)), None)
        channels = reduce_channels(leader) if leader is not None else []
        transmission = self.transmission_btn.isChecked()
        detector = self.detector_combo.currentText()
        monitor = self.monitor_combo.currentText()
        if channels and not self._pair_works(
            leader, detector, monitor, transmission
        ):
            detector, monitor = reduce_defaults(leader, channels, transmission)
        self._syncing_channels = True
        try:
            for combo, choice in (
                (self.detector_combo, detector),
                (self.monitor_combo, monitor),
            ):
                combo.clear()
                combo.addItems(channels)
                if choice in channels:
                    combo.setCurrentIndex(channels.index(choice))
        finally:
            self._syncing_channels = False

    @staticmethod
    def _pair_works(
        path, detector: str, monitor: str, transmission: bool
    ) -> bool:
        """Whether this scan records both channels and they give any absorption."""
        if path is None or not detector or not monitor or detector == monitor:
            return False
        try:
            data = read_stream(path, [detector, monitor], PRIMARY_STREAM)
        except OSError:
            return False
        if detector not in data or monitor not in data:
            return False
        return bool(
            np.isfinite(
                absorption(data[detector], data[monitor], transmission)
            ).any()
        )

    def _on_channel_changed(self, _name: str = ""):
        """Redraw for a channel picked by hand, not for one the viewer just set."""
        if self._syncing_channels:
            return
        self._update_plot()

    # -- Field choices -------------------------------------------------------

    def _checked_in_column(self, column: int) -> list[str]:
        names = []
        for row in range(self.field_table.rowCount()):
            tick = self.field_table.item(row, column)
            label = self.field_table.item(row, 0)
            if (
                tick is not None
                and label is not None
                and tick.checkState() == QtCore.Qt.CheckState.Checked
            ):
                names.append(label.text())
        return names

    def _set_checked(self, column: int, names: list[str]):
        """Tick exactly *names* in *column*, without counting as a hand choice."""
        wanted = {name for name in names if name}
        self._syncing_fields = True
        try:
            for row in range(self.field_table.rowCount()):
                tick = self.field_table.item(row, column)
                label = self.field_table.item(row, 0)
                if tick is None or label is None:
                    continue
                tick.setCheckState(
                    QtCore.Qt.CheckState.Checked
                    if label.text() in wanted
                    else QtCore.Qt.CheckState.Unchecked
                )
        finally:
            self._syncing_fields = False

    def _x_field(self) -> str:
        names = self._checked_in_column(FIELD_X)
        return names[0] if names else ""

    def _checked_y_fields(self) -> list[str]:
        return self._checked_in_column(FIELD_Y)

    def _monitor_field(self) -> str:
        """The normalization field, or ``""`` for none."""
        names = self._checked_in_column(FIELD_NORM)
        return names[0] if names else ""

    def _hinted_monitor(self) -> str:
        """The monitor the leading scan nominates, if the table offers it.

        What the Norm tick would start on, were it not that
        :func:`default_monitor_field` passes the hint over on purpose so that
        a scan opens showing what it recorded. That policy stands; this reads
        the hint for the one place a monitor is wanted without a tick -- the
        log button, which has no "mon" to take a log against until something
        names one.

        Asked of the leading scan rather than of all of them, and of the names
        the field table was built from rather than of the file, the same two
        economies :meth:`_spike_monitor` makes: it is asked once per redraw,
        and :func:`stream_fields` is not cached.

        And, like that one, falling back to :data:`REDUCE_MONITORS` where the
        hint names nothing the stream carries. This method first refused to,
        on the grounds that a guess is worth making about which channel judges
        the beam and not about which one every number on the plot gets divided
        by. The scans decided it: 279 lineup scans on TiSe2 and 7 here hint
        ``Time``, which is not a field of theirs -- the stream calls them
        ``Time1`` and ``Time2`` -- so the button went grey on 286 scans for
        want of a name, and the complaint it drew was that lineup scans did
        not work. They are not what is special; the hint is.

        What makes the guess safe here is that it is not a guess the user
        cannot see. :meth:`_on_transmission_toggled` writes it into the Norm
        column as a tick, where a wrong channel is on screen and one click
        from being moved -- where :meth:`_spike_monitor` judges the beam
        silently and has to be right. A monitor that can be corrected by
        looking at it is worth offering; the alternative was offering nothing.
        """
        paths = self._selected_paths()
        if not paths:
            return ""
        hint = read_scan_info(paths[0])["hints"]["monitor"]
        if hint in self._fields:
            return hint
        return next(
            (name for name in REDUCE_MONITORS if name in self._fields), ""
        )

    def _on_transmission_toggled(self, checked: bool):
        """Supply the monitor the log needs, where the press did not have one.

        The button is live wherever a monitor can be had, not only where Norm
        is already ticked, because the scans it exists for open with Norm
        clear: a transmission run hints its monitor and the field table starts
        it unticked, so the button sat grey on exactly the measurement it was
        added for, and a control that is dead when wanted is one that cannot
        be found. Pressing it now ticks the hinted monitor itself.

        The tick is made rather than implied. It goes into the Norm column
        where it can be seen, moved to another channel or taken off again, so
        that the field dividing every number on the plot is never one with
        nothing on screen naming it. A Norm already ticked is left alone --
        a choice outranks a hint, and the press was about the form, not the
        field -- and unticking the button changes the form back without
        disturbing the tick it made, which is what lets the two be compared.
        """
        if checked and not self._monitor_field():
            hinted = self._hinted_monitor()
            if hinted:
                self._set_checked(FIELD_NORM, [hinted])
                # Kept as a hand choice is kept: the press was one, and a tick
                # that went away at the next scan of the same kind would take
                # the log the user asked for away with it.
                self._remember_fields()
        self._update_plot()

    def _on_field_item_changed(self, item: QtWidgets.QTableWidgetItem):
        if self._syncing_fields:
            return
        column = item.column()
        # X and Norm are single-choice: ticking one clears whatever held it.
        if (
            column in (FIELD_X, FIELD_NORM)
            and item.checkState() == QtCore.Qt.CheckState.Checked
        ):
            self._syncing_fields = True
            try:
                for row in range(self.field_table.rowCount()):
                    other = self.field_table.item(row, column)
                    if other is not None and other is not item:
                        other.setCheckState(QtCore.Qt.CheckState.Unchecked)
            finally:
                self._syncing_fields = False
        self._remember_fields()
        self._update_plot()

    def _update_hkl_label(self, paths: list[Path]):
        """Where the diffractometer was for the first selected scan.

        The first scan only, however many are selected: one line per scan
        side by side filled the panel once a few dozen peaks were selected,
        pushing the plot down the window. The others are counted on the
        line and listed on the tooltip, up to HKL_TOOLTIP_SCANS of them.
        """
        if not paths:
            self.hkl_label.setText("")
            self.hkl_label.setToolTip(HKL_TOOLTIP)
            return
        first = paths[0]
        several = len(paths) > 1
        values = scan_hkl(first)
        if values is None:
            text = "huber_euler_h/k/l not recorded in this scan"
            if several:
                text = f"{scan_number(first)}:  {text}"
        else:
            text = format_scan_hkl(values)
            if several:
                text = f"{scan_number(first)}:  {text}"
        if several:
            text += f"        (+{len(paths) - 1} more selected)"
        self.hkl_label.setText(text)

        tip = HKL_TOOLTIP
        if several:
            lines = []
            for path in paths[:HKL_TOOLTIP_SCANS]:
                found = scan_hkl(path)
                lines.append(
                    f"{scan_number(path)}:  "
                    + (format_scan_hkl(found) if found is not None else "—")
                )
            if len(paths) > HKL_TOOLTIP_SCANS:
                lines.append(f"... and {len(paths) - HKL_TOOLTIP_SCANS} more")
            tip += "\n\n" + "\n".join(lines)
        self.hkl_label.setToolTip(tip)

    def _update_file_label(self, paths: list[Path]):
        """Name the selected file(s) above the plot, by their leading part.

        Only what comes before the scan number is shown, and a series shared by
        several selected files is named once rather than repeated. The full
        names are on the tooltip.
        """
        if not paths:
            self.file_label.setText("No scan selected")
            self.file_label.setToolTip("")
            return
        prefixes: list[str] = []
        for path in paths:
            prefix = file_prefix(path)
            if prefix not in prefixes:
                prefixes.append(prefix)
        self.file_label.setText(",  ".join(prefixes))
        self.file_label.setToolTip("\n".join(str(path) for path in paths))

    def _right_fields(self, y_fields: list[str]) -> set[str]:
        """Of *y_fields*, those drawn against the right-hand scale.

        A stream nominates these so that a small signal is not flattened
        against a large one sharing the scale -- XMCD against its XAS. With
        nothing left on the main scale there is nothing to be flattened
        against, so in that case they keep it.

        Failing a nomination, two ticked fields split one to each scale. Two
        detectors is the case the second scale exists for: they are rarely
        the same size -- an I0 against a fluorescence channel is orders apart
        -- and sharing a scale draws the smaller as a flat line along the
        bottom. Each scale fits its own and the two shapes superimpose, which
        is the comparison that ticking both was asking for. Three or more
        stay as they were: there are only two scales, and picking which two
        of the three get one would be arbitrary.
        """
        stream = self.stream_combo.currentText()
        names = set(stream_default_fields(stream, "right", y_fields))
        if not names and len(y_fields) == 2:
            names = {y_fields[1]}
        return set() if len(names) == len(y_fields) else names

    def _right_scans(self, paths: list[Path]) -> set[str]:
        """Of *paths*, those sent to the right-hand scale by hand.

        The ticked scans that are still selected. Whether that leaves anything
        on the main scale cannot be settled here -- a selected scan need not
        record the ticked field -- so :meth:`_update_plot` makes the final
        call once it knows which curves there actually are.
        """
        return self._right_paths & {str(path) for path in paths}

    def _invert_scans(self, paths: list[Path]) -> set[str]:
        """Of *paths*, those ticked to be drawn upside down."""
        return self._invert_paths & {str(path) for path in paths}

    def _right_axis_free(self) -> bool:
        """Whether the right-hand scale is standing empty and worth filling.

        Read off the last drawing rather than worked out afresh: that is the
        plot being looked at when the menu is reached for, and every rule
        that fills the scale -- the stream's own fields, the scans ticked for
        it, and the back-off when those would empty the main one -- has
        already been through :meth:`_update_plot` by then.

        One scan does not count. With nothing to compare against, that
        back-off hands the curve straight back to the main scale, and the
        tick would sit where it cannot be seen -- "Right scale" is disabled
        on a single scan -- waiting to move it the moment a second is picked.
        """
        return (
            len(self._selected_paths()) > 1
            and bool(self._plotted)
            and not any(curve["on_right"] for curve in self._plotted["curves"])
        )

    def _combine_keys(self, paths: list[Path]) -> set[tuple[str, str, bool]]:
        """The combinations whose two scans are both still selected."""
        live = {str(path) for path in paths}
        return {
            key for key in self._combine if key[0] in live and key[1] in live
        }

    def _populate_right_menu(self):
        """Rebuild the menu of selected scans each time it is opened."""
        paths = self._selected_paths()
        tags = scan_tags(paths)
        self._right_menu.clear()
        for path in paths:
            key = str(path)
            action = self._right_menu.addAction(tags[key])
            action.setCheckable(True)
            # Before connecting, or setting it would re-enter _update_plot
            # once per scan already on the right.
            action.setChecked(key in self._right_paths)
            action.toggled.connect(partial(self._on_right_toggled, key))
        # The curves "Add" has made belong on this menu too, and want it more
        # than the scans do: 171 and 173 read 3.3e5..4.5e5 and their
        # difference -4.9e4..-2.0e4, which shares a scale with neither.
        combos = sorted(self._combine_keys(paths))
        if combos:
            self._right_menu.addSeparator()
        for key in combos:
            first, second, subtract = key
            action = self._right_menu.addAction(
                combine_name(tags[first], tags[second], subtract)
            )
            action.setCheckable(True)
            action.setChecked(key in self._right_combos)
            action.toggled.connect(partial(self._on_right_combo_toggled, key))

    def _on_right_toggled(self, key: str, checked: bool):
        if checked:
            self._right_paths.add(key)
        else:
            self._right_paths.discard(key)
        self._update_plot()

    def _on_right_combo_toggled(self, key: tuple, checked: bool):
        if checked:
            self._right_combos.add(key)
        else:
            self._right_combos.discard(key)
        self._update_plot()

    def _populate_invert_menu(self):
        """Rebuild the menu of selected scans each time it is opened."""
        paths = self._selected_paths()
        tags = scan_tags(paths)
        self._invert_menu.clear()
        for path in paths:
            key = str(path)
            action = self._invert_menu.addAction(tags[key])
            action.setCheckable(True)
            # Before connecting, or setting it would re-enter _update_plot
            # once per scan already inverted.
            action.setChecked(key in self._invert_paths)
            action.toggled.connect(partial(self._on_invert_toggled, key))

    def _on_invert_toggled(self, key: str, checked: bool):
        if checked:
            self._invert_paths.add(key)
            # Negating a scan throws it a scale-height away from the one it
            # is meant to be compared with: 212 and 213 both read LockAC at
            # 2.6e6, so inverting one puts the pair at +2.6e6 and -2.6e6 and
            # a shared scale spans 5.2e6, in which each curve's own 4.2e4
            # swing is 0.8% -- two flat lines. Its own scale is where it can
            # be read, so it goes there unasked while that scale is free.
            # Not when it is busy: it is then already carrying a comparison,
            # and taking it over would break that one to make this one. This
            # lands as an ordinary tick in "Right scale" and is cleared there.
            if self._right_axis_free():
                self._right_paths.add(key)
        else:
            # The tick stays. The curve is still drawn and still on that
            # scale, so unlike a combination below there is something left
            # for it to describe, and silently moving a curve the user never
            # asked to move would be the surprise.
            self._invert_paths.discard(key)
        self._update_plot()

    def _populate_add_menu(self):
        """Rebuild the menu of pairs each time it is opened.

        Three entries to a pair -- the sum, and the subtraction each way
        round, which is how the sign is chosen. Grouped by pair rather than
        all the sums and then all the differences: the question being asked
        is about two scans, and this way the three answers to it are
        together. A scan is never offered against itself.
        """
        paths = self._selected_paths()
        tags = scan_tags(paths)
        self._add_menu.clear()
        for index, first in enumerate(paths):
            for second in paths[index + 1 :]:
                if self._add_menu.actions():
                    self._add_menu.addSeparator()
                for key in (
                    (str(first), str(second), False),
                    (str(first), str(second), True),
                    (str(second), str(first), True),
                ):
                    action = self._add_menu.addAction(
                        combine_name(tags[key[0]], tags[key[1]], key[2])
                    )
                    action.setCheckable(True)
                    action.setChecked(key in self._combine)
                    action.toggled.connect(
                        partial(self._on_combine_toggled, key)
                    )

    def _on_combine_toggled(self, key: tuple, checked: bool):
        if checked:
            self._combine.add(key)
            # The same rule as inverting, and the plainer case for it: a
            # difference is nothing like the size of either scan it came
            # from. 212 - 213 in LockAC spans -25852..5567 where both parents
            # sit at 2.6e6, so on their scale it is a flat line on the axis.
            # A sum is the size of its parents and would be happy beside
            # them, but it is the same menu entry and the same gesture, and
            # one rule that is always true beats two that have to be told
            # apart. Only while that scale is free, and only the first thing
            # to want it: the second keeps the scale the first one chose.
            if self._right_axis_free():
                self._right_combos.add(key)
        else:
            self._combine.discard(key)
            # Nothing stale left pointing at a curve that no longer exists.
            # Asked for again it is a new combination, and the rule above
            # decides its scale afresh against whatever the plot holds then
            # -- which is not always the same answer, and should not be.
            self._right_combos.discard(key)
        self._update_plot()

    def _map_colormap(self, field: str, stream: str) -> str:
        """Which colour map *field* is drawn in as a map on *stream*.

        The box names one for every panel, or leaves the choice here. Left
        here, a field the stream declares ``diverging`` -- a signed channel,
        where zero means something -- gets a scale built around a middle
        colour, and everything else the ordinary dark-to-bright one.

        Deliberately not :meth:`_right_fields`, though both ask the same table
        about the same field. That one gives up when every ticked field is on
        the right, there being nothing left to separate them from; here a
        lone XMCD is exactly as signed as one beside its XAS.
        """
        chosen = self.cmap_combo.currentText()
        if chosen and chosen != AUTO_COLOR_MAP:
            return chosen
        if stream_default_fields(stream, "diverging", [field]):
            return DICHRO_COLOR_MAP
        # The XAS/XMCD pair from a dichro mesh scan is drawn out of the
        # primary stream, which has no stream config to say which of them
        # is signed; the field name itself carries that.
        if field in DIVERGING_FIELDS:
            return DICHRO_COLOR_MAP
        return DEFAULT_COLOR_MAP

    def _update_axis_label(
        self,
        right: set[str],
        split_axis: str = "",
        grid: dict | None = None,
        right_scans: list[str] = (),
        inverted: list[str] = (),
        added: list[str] = (),
        averaged: list[str] = (),
        reduction: tuple[str, str, bool] | None = None,
        reduction_mode: str = "",
        dropped: int = 0,
        log_norm: bool = False,
    ):
        """Say what is being plotted against what, as the plot ended up drawn.

        *right* is the Y fields that went on the right-hand scale, which is
        not simply :meth:`_right_fields` -- a stacked plot gives every field
        its own scale and uses neither. *right_scans* are the scans sent there
        by hand, named rather than folded into the field list: a field sent
        right one scan at a time is on both scales at once, and "(right)"
        after its name would be a flat contradiction of the curve still drawn
        on the left. Pass *grid* when the fields are drawn as colour maps,
        whose axes are the scan's two motors rather than the ticked X field.

        *inverted*, *added* and *averaged* name the scans drawn upside down,
        the curves made out of two of them, and the groups of repeats drawn
        as one. All three say something about the numbers rather than where
        they sit, so unlike "(right)" they are their own clause: a plot
        whose peak is really a dip has to say so, and so does one whose
        single curve is four scans meaned together.

        Pass *reduction* as ``(detector, monitor, transmission)`` where the
        four contrasts are drawn: the ticked X, Y and Norm then describe a
        plot that is not on screen, and the label has to say what is.
        *reduction_mode* names which reduction, where every unit on screen
        agrees on one -- the same four panels come out of two quite different
        measurements, and the file written from here keeps this line. There
        *averaged* and *dropped* report their empty answers as well, for want
        of a status bar to put them in.

        *log_norm* says the Norm tick was applied as a log rather than as a
        division, which the curves and the maps have to spell out for the
        same reason the panels do: the two forms are the same two channels
        and nothing on the plot itself distinguishes a ratio from its log.
        """
        if reduction is not None:
            detector, monitor, transmission = reduction
            ratio = (
                f"log({monitor} / {detector})"
                if transmission
                else f"{detector} / {monitor}"
            )
            # Naming the stream matters here and nowhere else: scan 98's
            # Stream box says dichro_monitor while the reduction reads
            # primary, and this is the only place that shows.
            text = (
                f"X: {ENERGY_FIELD}"
                f"    panels: {', '.join(CONTRAST_LABELS[k] for k in CONTRASTS)}"
                f"    from {PRIMARY_STREAM}: {ratio}"
            )
            if reduction_mode:
                text += f"    {MODE_LABELS[reduction_mode]}"
            # Which units were repeats pooled into one reduction. Said here
            # rather than only in the export because the panels otherwise
            # look the same either way -- one curve per panel is what a
            # single scan gives too -- and this line is what the export
            # copies into its ``view =``. Both answers, unlike the curves
            # case: there the status bar is free to carry them, here it is
            # already spoken for by the per-unit reduction report, and a
            # ticked button that found nothing alike would otherwise be
            # indistinguishable from a button that did nothing.
            if averaged:
                text += f"    averaged: {', '.join(averaged)}"
            elif (
                self.average_scans_btn.isEnabled()
                and self.average_scans_btn.isChecked()
            ):
                text += "    averaged: nothing alike"
            # Both answers again, for the same reason and more sharply: a
            # dropout is one raw point in several hundred, so the panels look
            # much the same whether one went or none did, and only the XMuCD
            # changes enough to notice. Silence would leave the user unable to
            # tell a scan with no dropouts from a button that failed to run.
            if self.spike_btn.isEnabled() and self.spike_btn.isChecked():
                found = self._spikes_removed(dropped, {})
                text += f"    spikes removed: {found}"
            self.axis_label.setText(text)
            return
        monitor = self._monitor_field()
        y_fields = self._checked_y_fields()
        if grid is not None:
            # Two lines rather than one: the axes names and the colour
            # fields each run long on their own -- motor fields are
            # ``huber_hp_nanox_user_setpoint`` and the dichro grid colours
            # two fields at once -- so one line of both and the modifiers
            # after reaches past the window on an ordinary monitor.
            text = (
                f"X: {grid['x_name']}    Y: {grid['y_name']}\n"
                f"colour: {', '.join(y_fields)}"
            )
            if monitor:
                # "colour" and not "Y": on a map that letter is already one
                # of the two motors, so the ratio has to name what is being
                # coloured rather than borrow an axis name for it.
                text += (
                    f"    as log({monitor} / colour)"
                    if log_norm
                    else f"    normalized by {monitor}"
                )
            # A clipped scale is not showing the full range, which the plot
            # should say rather than leave to be noticed from the bar.
            if self.clip_btn.isChecked() and self.clip_btn.isEnabled():
                text += f"    colour clipped at {self.clip_spin.value():g}%"
            # Which map, only when it is not the one the panels would have
            # picked anyway -- naming viridis every time would be noise.
            chosen = self.cmap_combo.currentText()
            if chosen and chosen != AUTO_COLOR_MAP:
                text += f"    in {chosen}"
            # A centred scale reaches past the data at one end, so the bar is
            # wider than the map's range. Say so for the same reason as clip.
            if self.center_btn.isChecked() and self.center_btn.isEnabled():
                text += "    centered on 0"
            self.axis_label.setText(text)
            return
        x_field = self._x_field() or "(pick one)"
        shown = [
            f"{name} (right)" if name in right else name for name in y_fields
        ]
        text = f"X: {x_field}    Y: {', '.join(shown) or '(none)'}"
        if monitor:
            text += (
                f"    as log({monitor} / Y)"
                if log_norm
                else f"    normalized by {monitor}"
            )
        if right_scans:
            text += f"    right scale: {', '.join(right_scans)}"
        if inverted:
            text += f"    inverted: {', '.join(inverted)}"
        if added:
            text += f"    added: {', '.join(added)}"
        if averaged:
            text += f"    averaged: {', '.join(averaged)}"
        if split_axis:
            text += f"    split by {split_axis}"
        self.axis_label.setText(text)

    def _refresh_trend_x_combo(self, paths: list[Path]):
        """Re-offer the baseline fields this selection has in common.

        The chosen field survives a selection that still offers it and falls
        back to the scan number otherwise, that being the one axis every
        selection can draw. Signals stay blocked throughout: the caller is
        mid-redraw and is about to draw the answer anyway.
        """
        names = [TREND_X_SCAN] + baseline_trend_fields(paths)
        current = self.trend_x_combo.currentText()
        self.trend_x_combo.blockSignals(True)
        self.trend_x_combo.clear()
        self.trend_x_combo.addItems(names)
        self.trend_x_combo.setCurrentText(
            current if current in names else TREND_X_SCAN
        )
        self.trend_x_combo.blockSignals(False)

    def _refresh_baseline_combo(self, paths: list[Path]):
        names = [p.name for p in paths]
        current = self.baseline_combo.currentText()
        self.baseline_combo.blockSignals(True)
        self.baseline_combo.clear()
        self.baseline_combo.addItems(names)
        self.baseline_combo.blockSignals(False)
        if current in names:
            self.baseline_combo.setCurrentText(current)

    def _refresh_metadata_combo(self, paths: list[Path]):
        names = [p.name for p in paths]
        current = self.metadata_combo.currentText()
        self.metadata_combo.blockSignals(True)
        self.metadata_combo.clear()
        self.metadata_combo.addItems(names)
        self.metadata_combo.blockSignals(False)
        if current in names:
            self.metadata_combo.setCurrentText(current)

    # -- Image windows ------------------------------------------------------

    def _image_pairs(self, paths: list[Path]) -> list[tuple[Path, Path | None]]:
        return [(path, resolve_image_file(path)) for path in paths]

    def _resolved_images(self, paths: list[Path]) -> list[Path]:
        """The image files for *paths*, in selection order and without repeats.

        Two masters can point at the same image file, and a selection may mix a
        master with its own image file; either way it should appear once.
        """
        images: list[Path] = []
        for _master, image in self._image_pairs(paths):
            if image is not None and image not in images:
                images.append(image)
        return images

    def _image_label(self, image: Path) -> str:
        """How to name *image* in the tooltips -- short, but saying which detector.

        A detector file is named after its scan, so its bare name says nothing
        the master's row does not already say; the subdirectory it sits in is
        the detector. Shown relative to the directory being browsed where it
        is below it, which turns ``scan_000310.h5`` into ``eiger/scan_000310.h5``.
        """
        if self._directory is not None:
            try:
                return str(image.relative_to(self._directory))
            except ValueError:
                pass
        return image.name

    def _update_image_button(self, paths: list[Path]):
        """Enable "Load Image…" only for selections that have image files."""
        found = self._resolved_images(paths)
        self.image_btn.setEnabled(bool(found))
        if not paths:
            self.image_btn.setToolTip(
                "Select a master file to load its detector images."
            )
        elif not found:
            self.image_btn.setToolTip(
                "No detector image file found for the selected file(s)."
            )
        elif len(found) == 1:
            self.image_btn.setToolTip(f"Open {self._image_label(found[0])}")
        else:
            self.image_btn.setToolTip(
                f"Open {len(found)} images side by side, sharing ROIs:\n  "
                + "\n  ".join(self._image_label(image) for image in found)
            )

    def _open_image_viewers(self):
        """Open the selected files' images -- several go side by side in one window."""
        paths = self._selected_paths()
        pairs = self._image_pairs(paths)
        missing = [master.name for master, image in pairs if image is None]
        images = self._resolved_images(paths)
        if not images:
            self.status.showMessage(
                f"No image file found for: {', '.join(missing)}"
            )
            return

        try:
            window = ImageViewerWindow(images, parent=self)
        except (RuntimeError, OSError) as exc:
            QtWidgets.QMessageBox.critical(
                self, "Could not open images", str(exc)
            )
            return

        window.setAttribute(QtCore.Qt.WidgetAttribute.WA_DeleteOnClose, True)
        window.destroyed.connect(
            lambda _=None, w=window: self._forget_image_window(w)
        )
        # Qt destroys a window that nothing holds a reference to.
        self._image_windows.append(window)
        window.show()

        message = f"Opened {len(images)} image(s) in one window."
        if missing:
            message += f"  No image file found for: {', '.join(missing)}"
        self.status.showMessage(message)

    def _forget_image_window(self, window):
        # Identity, not equality: this runs from destroyed(), by which point the
        # underlying C++ object is gone and comparing wrappers can raise.
        self._image_windows = [
            w for w in self._image_windows if w is not window
        ]

    # -- Spectrum windows ---------------------------------------------------

    def _spectrum_pairs(
        self, paths: list[Path]
    ) -> list[tuple[Path, Path | None]]:
        return [(path, resolve_spectrum_file(path)) for path in paths]

    def _resolved_spectra(self, paths: list[Path]) -> list[Path]:
        """The spectrum files for *paths*, in selection order and without repeats."""
        spectra: list[Path] = []
        for _master, spectrum in self._spectrum_pairs(paths):
            if spectrum is not None and spectrum not in spectra:
                spectra.append(spectrum)
        return spectra

    def _spectrum_label(self, spectrum: Path) -> str:
        """How to name *spectrum* in the tooltips -- as ``vortex/scan_000055.h5``."""
        if self._directory is not None:
            try:
                return str(spectrum.relative_to(self._directory))
            except ValueError:
                pass
        return spectrum.name

    def _update_spectrum_button(self, paths: list[Path]):
        """Enable "Load Spectrum…" only for selections that have spectrum files."""
        found = self._resolved_spectra(paths)
        self.spectrum_btn.setEnabled(bool(found))
        if not paths:
            self.spectrum_btn.setToolTip(
                "Select a master file to load its fluorescence spectra."
            )
        elif not found:
            self.spectrum_btn.setToolTip(
                "No spectrum file found for the selected file(s)."
            )
        elif len(found) == 1:
            self.spectrum_btn.setToolTip(
                f"Open {self._spectrum_label(found[0])}"
            )
        else:
            self.spectrum_btn.setToolTip(
                f"Overlay {len(found)} spectra in one window:\n  "
                + "\n  ".join(self._spectrum_label(s) for s in found)
            )

    def _open_spectrum_viewers(self):
        """Open the selected scans' spectra -- several overlay in one window.

        Overlaid rather than side by side, unlike the image windows: two
        spectra on one pair of axes is the comparison, where two images on one
        would be a mess.
        """
        paths = self._selected_paths()
        pairs = self._spectrum_pairs(paths)
        missing = [
            master.name for master, spectrum in pairs if spectrum is None
        ]
        spectra = self._resolved_spectra(paths)
        if not spectra:
            self.status.showMessage(
                f"No spectrum file found for: {', '.join(missing)}"
            )
            return

        # Summarising the cubes takes a couple of seconds apiece on the long
        # scans, and the window cannot be shown until it is done.
        QtWidgets.QApplication.setOverrideCursor(
            QtCore.Qt.CursorShape.WaitCursor
        )
        self.status.showMessage(f"Reading {len(spectra)} spectrum file(s)…")
        QtWidgets.QApplication.processEvents()
        try:
            window = SpectrumViewerWindow(spectra, parent=self)
        except (RuntimeError, OSError) as exc:
            QtWidgets.QMessageBox.critical(
                self, "Could not open spectra", str(exc)
            )
            return
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()

        window.setAttribute(QtCore.Qt.WidgetAttribute.WA_DeleteOnClose, True)
        window.destroyed.connect(
            lambda _=None, w=window: self._forget_spectrum_window(w)
        )
        # Qt destroys a window that nothing holds a reference to.
        self._spectrum_windows.append(window)
        window.show()

        message = f"Opened {len(spectra)} spectrum(s) in one window."
        if missing:
            message += f"  No spectrum file found for: {', '.join(missing)}"
        self.status.showMessage(message)

    def _forget_spectrum_window(self, window):
        # Identity, not equality: see _forget_image_window.
        self._spectrum_windows = [
            w for w in self._spectrum_windows if w is not window
        ]

    # -- Plotting -----------------------------------------------------------

    def _set_panels(self, count: int, across: bool = False) -> bool:
        """Give the figure *count* plots, stacked or side by side.

        Curves stack vertically on a shared X axis, one Y field above the
        next. Colour maps go side by side instead, sharing both axes: what two
        of them have in common is the area they were measured over, and the
        point of drawing them together is to compare the same spot.

        Each plot gets two more axes sharing its X, for data needing its own Y
        scale: one for the Y fields a stream puts on the right (XMCD against
        its XAS), one for the dY/dX overlay. They are independent so both can
        be shown at once, in which case the derivative's spine is pushed clear
        of the other's; otherwise whichever is visible sits at the right edge
        on its own.

        Rebuilding throws the axes away, so it happens only when the count or
        the direction actually changes. Returns whether it did.
        """
        count = max(1, count)
        # A single plot is the same plot either way, so do not throw it away
        # -- and the zoom on it -- just because the direction nominally flips.
        across = across and count > 1
        if len(self._panels) == count and across == self._panels_across:
            return False
        # figure.clear() takes the colour bars' own axes with everything else.
        self._colorbars = []
        self.figure.clear()
        self._panels_across = across
        mains = (
            self.figure.subplots(
                1, count, sharex=True, sharey=True, squeeze=False
            )[0]
            if across
            else self.figure.subplots(count, 1, sharex=True, squeeze=False)[
                :, 0
            ]
        )
        self._panels = [(main, main.twinx(), main.twinx()) for main in mains]
        self.ax, self.ax2, self.ax3 = self._panels[0]
        self._twins = tuple(
            twin for _main, *twins in self._panels for twin in twins
        )
        # Kept so each grid's own readout can be swapped in and out.
        self._default_format_coord = [
            main.format_coord for main, *_ in self._panels
        ]
        # The view history still points at the axes just discarded.
        self.toolbar.update()
        return True

    def _apply_log_scales(self, autoscale: bool = False):
        """Put the Log X / Log Y states on the main figure's axes.

        Every draw clears the axes, and clear() puts a linear scale back, so
        this runs on each draw as well as on a press. Non-positive points are
        masked rather than clipped: clipped, a zero is drawn at the bottom of
        the frame and pulls a vertical stroke down to it from its neighbours.
        *autoscale* refits the view, which a press wants -- limits sized for
        a linear axis are no use on a log one, and the reverse -- and a draw
        does not, since it sets its own limits afterwards.

        An axis with nothing positive on it stays linear: a log locator with
        no positive data raises on the next draw. That covers the empty and
        hidden twins, and a channel such as XMCD that is negative throughout.
        """

        def scale(wanted: bool, minpos: float) -> dict:
            if wanted and np.isfinite(minpos):
                return {"value": "log", "nonpositive": "mask"}
            return {"value": "linear"}

        log_x = self.log_x_btn.isChecked()
        log_y = self.log_y_btn.isChecked()
        for main, *twins in self._panels:
            if autoscale:
                for axes in (main, *twins):
                    # A toolbar zoom turns autoscale off, and autoscale_view()
                    # then does nothing: the new log axis would keep a linear
                    # zoom's limits, below zero included. A map is the
                    # exception -- relim() skips its pcolormesh, so a refit
                    # would size it to nothing; its limits stay as drawn.
                    if not main.collections:
                        axes.set_autoscale_on(True)
                    axes.relim()
            # The twins share main's X, so its scale reaches them too.
            main.set_xscale(**scale(log_x, main.dataLim.minposx))
            for axes in (main, *twins):
                axes.set_yscale(
                    **scale(log_y and axes.get_visible(), axes.dataLim.minposy)
                )
                if autoscale:
                    axes.autoscale_view()
        if autoscale:
            for twin in self._twins:
                twin.set_xlim(self.ax.get_xlim(), emit=False)

    def _toggle_log_scales(self):
        self._apply_log_scales(autoscale=True)
        # The view history holds limits sized for the old scale; Home would
        # go back to them.
        self.toolbar.update()
        self.canvas.draw_idle()

    def _draw_trend(
        self,
        curves: list[dict],
        trending: bool,
        quantity: str,
        show_derivative: bool,
        notes: list[str],
        peaks: int = 0,
        against: str = TREND_X_SCAN,
    ) -> list[tuple[str, list[tuple[float, float | None]]]]:
        """Trend one fitted quantity across the selection, beside the plot.

        Returns what it drew, as ``(y field, [(x, value), ...])`` per
        series, for the export header to report. Draws nothing and returns
        nothing when the trend is off.

        *against* is the X axis and *peaks* how many components "Multi"
        fitted, or 0 when it is off; :func:`trend_points` places the points
        and names the series, and says what both mean.

        Non-zero *peaks* gives one line per component, taken in the order
        ``peak_fit_multi`` returns them -- which is by centre, and that
        ordering is the only reason a line here means anything. By height
        the series would swap members at the scan where two peaks cross,
        and draw a step that is in the labelling and not in the sample.
        """
        was_visible = self.trend_widget.isVisible()
        self.trend_widget.setVisible(trending)
        if not trending:
            return []
        # Only on the way in, so that dragging the handle to favour one plot
        # survives every later redraw. Qt gives a freshly shown child a width
        # of its own choosing otherwise, which is rarely half.
        if not was_visible:
            width = self.plot_split.width()
            if width > 0:
                self.trend_widget.setMinimumWidth(0)
                self.plot_split.setSizes([width // 2, width - width // 2])

        key = TREND_QUANTITIES[quantity]
        # Where every point goes and what it fitted, read out here down to
        # the one quantity asked for. The same function the export button
        # at the end of this row calls, so the picture and the file are the
        # same numbers laid out two ways -- see :func:`trend_points`.
        series, skipped = trend_points(curves, against, peaks)

        self.trend_ax.clear()
        for field in sorted(series):
            points = series[field]
            # A declined fit becomes a gap rather than a straight line drawn
            # across it: nan breaks the line where the number is missing,
            # which is the honest picture of a scan that would not fit.
            # Error bars are lmfit's one sigma, and a point lmfit gave no
            # error for simply has none drawn (nan, as for the gaps).
            self.trend_ax.errorbar(
                [position for position, _stats in points],
                _fit_column(points, key),
                yerr=_fit_column(points, key + "_err"),
                marker="o",
                markersize=4,
                linewidth=1,
                capsize=2,
                label=field,
            )
        self.trend_ax.set_xlabel(against)
        # Says which data the numbers came off, since with dY/dX shown these
        # are the derivative's fit and nothing on this axis would otherwise
        # distinguish a beam size from a peak width.
        self.trend_ax.set_ylabel(
            f"{quantity} of dY/dX" if show_derivative else quantity
        )
        # Scan numbers are integers, and the default locator is happy to
        # label a run of three scans at 101.5. A baseline reading is not an
        # integer and must not be rounded to one: eta's 0 to 90 would
        # survive it, but the knife edge's 0.0198 to 0.0217 would come back
        # with no labels at all. clear() above resets the locator, so there
        # is nothing to put back on the other branch.
        if against == TREND_X_SCAN:
            self.trend_ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        self.trend_ax.grid(True, alpha=0.3)
        if len(series) > 1:
            self.trend_ax.legend(fontsize=8)
        self.trend_figure.tight_layout()
        self.trend_canvas.draw_idle()

        # A trend that drew nothing looks exactly like a button that did
        # nothing, the trap the despike and averaging notes are there to
        # avoid, so both ways of coming up empty are said out loud.
        if skipped:
            one = skipped == 1
            missing = (
                "no scan number"
                if against == TREND_X_SCAN
                else f"no {against} reading"
            )
            notes.append(
                f"Trend: {skipped} curve{'' if one else 's'} with"
                f" {missing} of {'its' if one else 'their'} own left out."
            )
        if not series:
            # Unless the line above has already said why, in which case
            # repeating it adds a second sentence and no second fact.
            if not skipped:
                notes.append("Trend: nothing with a scan number to plot.")
        elif not any(
            stats is not None and stats.get(key) is not None
            for points in series.values()
            for _position, stats in points
        ):
            notes.append(f"Trend: no curve has a {quantity} to plot.")
        # The one quantity again, not the fits behind it: this is what the
        # header reports, and it reports what was drawn.
        return [
            (
                field,
                [
                    (position, None if stats is None else stats.get(key))
                    for position, stats in series[field]
                ],
            )
            for field in sorted(series)
        ]

    def _split_steps(
        self, path: Path, stream: str, data: dict
    ) -> tuple[int, list, list[str]]:
        """Whether and how this scan's stream splits into several curves.

        Returns ``(points per mesh row, groups, the axes split on)``, and
        ``(1, [], [])`` for a stream that names no axis to split on or a scan
        that is not a mesh -- which is every ordinary scan.
        """
        names, values, setpoints = split_axes(path, stream)
        columns = [data[field] for field in values if field in data]
        if not columns or len(columns) != len(values):
            return 1, [], []
        if not all(np.any(np.isfinite(column)) for column in columns):
            return 1, [], []
        steps = mesh_step_count(path, columns[0].size)
        if steps < 2:
            return 1, [], []
        # Where the axes came from the scan's declared raster rather than from
        # the stream's own spec, the data has to bear that raster out: a dichro
        # scan's primary holds sub-measurements its shape does not describe.
        demanded = [data[field] for field in setpoints if field in data]
        if setpoints and (
            len(demanded) != len(setpoints)
            or not confirms_period(demanded, steps)
        ):
            return 1, [], []
        groups = step_groups(
            columns, steps, SPLIT_ATOL, self.average_btn.isChecked()
        )
        return steps, groups, names

    @staticmethod
    def _group_tags(groups: list, axes: list[str]) -> list[str]:
        """A short name per split group: each axis, and the value it sat at.

        Readbacks differ from step to step, so the values alone normally tell
        the steps apart. Where they do not -- a simulated positioner that never
        moved, or two steps of a cycle that return to the same setting -- the
        step number is added so that no two curves share a label.
        """
        tags = [
            ", ".join(
                f"{axis} {value:+.4g}" for axis, value in zip(axes, values)
            )
            for values, _members in groups
        ]
        if len(set(tags)) != len(tags):
            tags = [
                f"{tag} #{members[0]}"
                for tag, (_values, members) in zip(tags, groups)
            ]
        return tags

    def _spike_monitor(self, path: Path, monitor_field: str) -> str:
        """Which field says whether the beam was there, for one scan's curves.

        Whatever is normalising the curves, where anything is, so that the
        filter and the division agree about which channel the beam is. Where
        nothing is -- the norm box is left unticked by default -- the scan's
        own hinted monitor, which is the channel it counted against and the
        one the reduction would reach for too.

        The hint is only taken when the stream in fact carries it. Scans 45,
        89, 90 and 91 hint ``Time``, which is not a field of theirs, and taken
        on trust that would light the button on four of the very scans it was
        written for and then quietly do nothing to them. Where the hint is no
        use :data:`REDUCE_MONITORS` is walked instead -- the same list in the
        same order as :func:`reduce_defaults`, and for the same reason.

        Asked of the names the field table was built from rather than of the
        file, so that it costs no read: :func:`read_scan_info` is cached but
        :func:`stream_fields` is not, and this is asked per path per redraw.
        That list is the union over the selection, so a name it offers that
        this one file lacks leaves the scan unjudged -- which is what no
        monitor at all would have done anyway.
        """
        if monitor_field:
            return monitor_field
        hint = read_scan_info(path)["hints"]["monitor"]
        if hint in self._fields:
            return hint
        return next(
            (name for name in REDUCE_MONITORS if name in self._fields), ""
        )

    def _read_curves(
        self,
        paths: list[Path],
        stream: str,
        x_field: str,
        y_fields: list[str],
        monitor_field: str,
        transmission: bool = False,
        drop_spikes: bool = False,
    ) -> tuple[list[dict], str, dict[str, int]]:
        """Every curve the selection plots, read and reduced but not yet drawn.

        One curve per (file, Y field) as a rule, and -- where the stream splits
        along a mesh's inner axis -- one per step or distinct value of it on
        top of that. Colours are handed out per file and split group rather
        than per curve, so one magnet current keeps its colour across the Y
        fields it is plotted in. Returns the curves, the axis split on, if
        any -- which is what decides whether the plot is stacked -- and how
        many points the spike filter took from each scan.

        That last is keyed by path and holds an entry only for the scans
        actually judged, so that a scan whose beam never faltered reads as the
        zero it is rather than as one there was no monitor to ask about.

        *transmission* picks which way the monitor is applied: the plain
        ``y/monitor`` a counting channel wants, or ``log(monitor/y)`` for a
        measurement made through the sample. :func:`absorption` does both,
        the same call the XMCD panels reduce with, so a transmission curve
        here and a panel above it cannot come out in different units.

        With *drop_spikes* the monitor is read whether or not it is being
        divided by, because here it is being asked a different question: not
        how bright the beam was, but whether there was any. A point it says
        had none becomes a gap rather than a value, before the split groups
        are averaged, since a dead point meaned into a repeat has already
        done its damage.
        """
        normalize = bool(monitor_field)
        overlay = len(paths) > 1
        curves: list[dict] = []
        split_axis = ""
        removed: dict[str, int] = {}
        colors: dict[tuple, int] = {}
        for path in paths:
            fields_needed = {x_field, *y_fields}
            if normalize:
                fields_needed.add(monitor_field)
            judge = (
                self._spike_monitor(path, monitor_field) if drop_spikes else ""
            )
            if judge:
                fields_needed.add(judge)
            try:
                # Which columns carry the split is a question only this scan
                # answers -- where the stream names no split field of its own,
                # the axes are the scan's -- and asking reads the file, so it
                # belongs where an unreadable one is already handled.
                _names, values, setpoints = split_axes(path, stream)
                fields_needed.update(values, setpoints)
                data = read_stream(path, list(fields_needed), stream)
            except OSError as exc:
                self.status.showMessage(f"Could not read {path.name}: {exc}")
                continue
            if x_field not in data:
                continue
            x = data[x_field]
            monitor = data.get(monitor_field) if normalize else None
            if normalize and monitor is None:
                self.status.showMessage(
                    f"{path.name}: monitor field {monitor_field!r} not found -- plotting raw values."
                )
            # Judged on the monitor as read, not on the normalised curve: the
            # question is whether the beam was there, and the ratio of two
            # dead channels answers a different one. A scan whose monitor the
            # stream does not carry simply keeps all its points.
            gone = None
            if judge and data.get(judge) is not None:
                gone = lone_dropouts(data[judge])
                removed[str(path)] = int(gone.sum())
                if not gone.any():
                    gone = None
            steps, groups, axes = self._split_steps(path, stream, data)
            split_axis = split_axis or ", ".join(axes)
            tags = self._group_tags(groups, axes)
            for y_field in y_fields:
                if y_field not in data:
                    continue
                y = data[y_field]
                if monitor is not None:
                    y = absorption(y, monitor, transmission)
                if gone is not None:
                    # Ragged columns: a scan stopped part way leaves its last
                    # point written into some fields and not others, so the
                    # monitor and this field need not be the same length. They
                    # start at the same row, so the shorter says how far the
                    # judgement reaches and the rest of the curve stands.
                    reach = min(gone.size, y.size)
                    here = np.zeros(y.size, dtype=bool)
                    here[:reach] = gone[:reach]
                    # np.where rather than an assignment: unnormalised, y is
                    # still the array read_stream handed back, and X is shared
                    # across this scan's curves -- the same aliasing the
                    # inversion below is careful about.
                    y = np.where(here, np.nan, y)
                pieces = [("", x, y)]
                if groups:
                    pieces = [
                        (tag, *group_curve(x, y, steps, members))
                        for tag, (_values, members) in zip(tags, groups)
                    ]
                base = f"{path.name}: {y_field}" if overlay else y_field
                for tag, piece_x, piece_y in pieces:
                    # Stacked, each plot's own Y label names the field, so the
                    # legend there need only say which group a curve is.
                    short = (
                        (f"{path.name}: {tag}" if overlay else tag)
                        if tag
                        else base
                    )
                    key = (path, tag) if tag else (path, y_field)
                    curves.append(
                        {
                            "label": f"{base} @ {tag}" if tag else base,
                            "short": short,
                            "y_field": y_field,
                            # Which scan it came from, for the right-hand
                            # scale: that choice is per scan, not per field.
                            "path": str(path),
                            "x": piece_x,
                            "y": piece_y,
                            "color": f"C{colors.setdefault(key, len(colors)) % 10}",
                            "tag": tag,
                        }
                    )
        return curves, split_axis, removed

    def _averaged_curves(
        self, curves: list[dict], paths: list[Path], tags: dict[str, str]
    ) -> tuple[list[dict], list[str]]:
        """The repeats among *curves* gathered into one curve each.

        A group is scans that :func:`scan_groups` already calls one
        measurement, drawing the same field and the same split group, whose
        X columns agree point for point. Its members leave the plot and
        their mean takes their place -- in the first one's position and its
        colour, so that ticking the button does not reshuffle the plot or
        recolour what is left of it.

        Averaged row by row rather than by interpolation: repeats step the
        same points, to within 0.07 of a step everywhere in this data, and a
        scan stopped part way is then simply short. :func:`stack_mean`
        averages the rows it reached and leaves the rest blank, which is
        what the repeats inside a single scan already do. Each averaged
        curve carries its standard error as ``yerr`` (:func:`stack_stats`).

        Returns the curves to draw and the names of the groups made, for the
        axis label and the export header to say what was averaged.
        """
        where = {
            str(path): index
            for index, group in enumerate(scan_groups(paths))
            for path in group
        }
        buckets: dict[tuple, list[int]] = {}
        for index, curve in enumerate(curves):
            key = (
                where.get(curve["path"], curve["path"]),
                curve["y_field"],
                curve["tag"],
            )
            buckets.setdefault(key, []).append(index)
        made: dict[int, dict] = {}
        gone: set[int] = set()
        names: list[str] = []
        for members in buckets.values():
            # One measurement and one field, and the scans can still have
            # stepped different points: 4 and 6 share a plan, a motor, a
            # range and 50 points, and visit them in a different order. Only
            # the columns say so, and they are read by now. Gathered
            # first-fit against each cluster's first scan, as step_groups
            # gathers the repeats within one.
            clusters: list[list[int]] = []
            for index in members:
                for cluster in clusters:
                    if same_grid(curves[cluster[0]]["x"], curves[index]["x"]):
                        cluster.append(index)
                        break
                else:  # nothing on these points yet, so this starts a cluster
                    clusters.append([index])
            for cluster in clusters:
                if len(cluster) == 1:
                    continue
                group = [curves[index] for index in cluster]
                first = group[0]
                rows = max(np.size(curve["x"]) for curve in group)
                y, yerr = stack_stats([c["y"] for c in group], rows)
                name = _unit_tag(tags, [Path(c["path"]) for c in group])
                base = f"{name}: {first['y_field']}"
                label = f"{base} @ {first['tag']}" if first["tag"] else base
                made[cluster[0]] = {
                    "label": label,
                    "short": f"{name}: {first['tag']}"
                    if first["tag"]
                    else base,
                    "y_field": first["y_field"],
                    # The first member's, so that anything looking a path up
                    # in tags still finds one. Never used to name it.
                    "path": first["path"],
                    "x": stack_mean([c["x"] for c in group], rows),
                    "y": y,
                    # The standard error over the repeats, drawn as error
                    # bars and exported beside the mean.
                    "yerr": yerr,
                    "color": first["color"],
                    "tag": first["tag"],
                    "panel": first["panel"],
                    # Already settled for every member, so taken from them
                    # rather than worked out again: a repeat sent to the
                    # right-hand scale takes the curve replacing it there.
                    "on_right": any(c["on_right"] for c in group),
                    "combo": label,
                }
                gone.update(cluster[1:])
                names.append(name)
        return (
            [
                made.get(index, curve)
                for index, curve in enumerate(curves)
                if index not in gone
            ],
            names,
        )

    def _combined_curves(
        self,
        curves: list[dict],
        paths: list[Path],
        tags: dict[str, str],
        y_fields: list[str],
        stacked: bool,
    ) -> list[dict]:
        """The sums and differences asked for, as curves of their own.

        Paired by field and by split group, so two scans with three fields
        ticked give three sums, one per field. ``tag`` is "" on an unsplit
        scan and the ordinary case matches at once; where the scans were
        split, only groups that agree on their setpoints are paired, which
        is the only pairing that means anything.

        Built here rather than in the reader because the inversion has to
        happen first -- ticking 173 inverted and asking for 171 + 173 then
        gives exactly 171 - 173, which it would not the other way round.
        """
        by_key = {}
        for curve in curves:
            by_key[(curve["path"], curve["y_field"], curve["tag"])] = curve
        # Carry on from the colours already drawn rather than restarting at
        # C0, or a sum would come out the same colour as one of its parents.
        used = len({curve["color"] for curve in curves})
        combined: list[dict] = []
        missed: list[str] = []
        for key in sorted(self._combine_keys(paths)):
            first, second, subtract = key
            name = combine_name(tags[first], tags[second], subtract)
            pairs = [
                (by_key[(first, field, tag)], by_key[(second, field, tag)])
                for (path, field, tag) in by_key
                if path == first and (second, field, tag) in by_key
            ]
            if not pairs:
                missed.append(name)
                continue
            for curve_a, curve_b in pairs:
                x, y = combine_curves(
                    curve_a["x"],
                    curve_a["y"],
                    curve_b["x"],
                    curve_b["y"],
                    subtract,
                )
                # Named the way _read_curves names an overlaid curve, with
                # the two short scan tags standing in for the file name: two
                # 26-character names in one legend entry would be half the
                # box, and the short form is what the user clicked anyway.
                tag = curve_a["tag"]
                base = f"{name}: {curve_a['y_field']}"
                combined.append(
                    {
                        "label": f"{base} @ {tag}" if tag else base,
                        "short": f"{name}: {tag}" if tag else base,
                        "y_field": curve_a["y_field"],
                        # The first scan's, so that anything looking a path
                        # up in tags still finds one. Never used to name it.
                        "path": first,
                        "x": x,
                        "y": y,
                        "color": f"C{used % 10}",
                        "tag": tag,
                        # Past the loop that settles these for the curves
                        # that were read, so they are settled here instead.
                        "panel": (
                            y_fields.index(curve_a["y_field"]) if stacked else 0
                        ),
                        # Nothing is inherited: a combination starts on the
                        # main scale and is sent right only by being ticked
                        # for it. Neither rule the parents follow carries any
                        # meaning here. A scale chosen for two LockDC
                        # readings says nothing about their difference, which
                        # on 171 and 173 is -4.9e4 where they are 3.3e5..4.5e5
                        # -- a scale that fits the parents draws it flat
                        # along the bottom. And which scan the user sent
                        # right is a choice about two particular curves; a
                        # sum is neither of them. So it gets its own entry in
                        # that menu, which is where the choice belongs: a
                        # parent on the right with its sum on the left is a
                        # reading the two scales are there to allow.
                        "on_right": key in self._right_combos,
                        # What the export calls it: its path names only the
                        # first scan, whose own column has that name already.
                        "combo": f"{base} @ {tag}" if tag else base,
                    }
                )
                used += 1
        # Said once rather than left to be noticed from a curve that never
        # appeared, and the tick stays where it was put. Two ways to get
        # here: a field ticked on one scan and not recorded by the other,
        # and -- scans 96 and 98 -- two scans that split differently, where
        # pairing anything would be pairing two different field settings.
        if missed:
            self.status.showMessage(
                f"{', '.join(missed)}  -  the two draw no curve in common,"
                " nothing to add."
            )
        return combined

    def _read_contrasts(
        self,
        paths: list[Path],
        detector: str,
        monitor: str,
        transmission: bool,
        average: bool = False,
        drop_spikes: bool = False,
    ) -> tuple[list[dict], list[tuple], list[str], int]:
        """Reduce each unit into one curve per contrast, already assigned to panels.

        A unit is what one reduction runs on -- a dichro scan on its own, or
        a group of lock-in scans whose field was stepped between them, as
        :func:`contrast_units` decides. Everything below is per unit rather
        than per scan for that reason: 235 and 236 are one measurement and
        draw one set of curves. With *average* the repeats among those units
        are joined into one apiece as well (:func:`averaged_units`), which
        is the same reduction over more points rather than a second kind of
        curve -- so nothing below this has to know it happened.

        Curve dicts of exactly the shape :meth:`_read_curves` returns, so the
        drawing below takes them unchanged -- which is the point. The legend,
        the zoom restore, the statistics table and the dY/dX overlay all come
        for free, and there is no second copy of that code to drift out of
        step with this one.

        The colour is per unit rather than per curve, so one measurement keeps
        its colour down all four panels and they can be read as a column.

        A unit the reduction cannot make anything of contributes no curves and
        is reported instead of aborting the lot: the reason for overlaying two
        runs is to compare them, and dropping the pair because one has a dead
        I0 would lose the one that does not. The reports are
        ``(tag, result, missing)``, which is what the status bar says.

        With *drop_spikes* the points where the beam was gone are left out of
        every unit, and how many went altogether comes back as the fourth
        value -- a total rather than a tally per unit, because the panels have
        no status bar to spend on it and the axis label says it once.
        """
        curves: list[dict] = []
        reports: list[tuple] = []
        colors: dict[str, int] = {}
        units = contrast_units(paths)
        averaged: list[str] = []
        dropped = 0
        if average:
            units, averaged = averaged_units(units, paths)
        for tag, unit, mode in units:
            try:
                columns, missing, removed = read_contrast_columns(
                    unit, mode, detector, monitor, drop_spikes
                )
            except OSError as exc:
                reports.append((tag, None, [str(exc)]))
                continue
            if missing:
                reports.append((tag, None, missing))
                continue
            dropped += removed
            if mode == MODE_LOCKIN_POL:
                result = reduce_lockin(
                    columns["energy"],
                    columns["step"],
                    columns["detector"],
                    columns["ac"],
                    columns["monitor"],
                    transmission=transmission,
                )
                # Which conditions the group was joined on, carried alongside
                # rather than inferred downstream: the join is the one thing
                # here that can be wrong while looking entirely right, and
                # the status bar has to be able to name it. A copy, so the
                # reducer's own result stays what it returned.
                result = dict(result, conditions=self._unit_conditions(unit))
            else:
                result = reduce_dichro(
                    columns["energy"],
                    columns["pr"],
                    columns["step"],
                    columns["detector"],
                    columns["monitor"],
                    transmission=transmission,
                )
            reports.append((tag, result, []))
            if not result["n_complete"]:
                continue
            color = f"C{colors.setdefault(tag, len(colors)) % 10}"
            for panel, key in enumerate(CONTRASTS):
                label = f"{tag}: {CONTRAST_LABELS[key]}"
                curves.append(
                    {
                        "label": label,
                        # Each panel's Y label names the contrast, so the one
                        # legend on top need only say which scan.
                        "short": tag,
                        "y_field": key,
                        # The unit's first scan. Nothing keyed on this is
                        # live while reducing -- the right-hand scale, the
                        # inversions and the sums are all switched off there
                        # -- and it keeps the curves the shape the drawing
                        # expects.
                        "path": str(unit[0]),
                        "x": result["energy"],
                        "y": result[key],
                        "color": color,
                        "tag": tag,
                        "panel": panel,
                        "on_right": False,
                    }
                )
        return curves, reports, averaged, dropped

    @staticmethod
    def _unit_conditions(paths: list[Path]) -> str:
        """The temperature a lock-in group was joined at, for the status bar.

        Joining scans measured at two temperatures gives a clean-looking
        curve that is half one and half the other, so the figure the grouping
        went on is worth showing rather than leaving to be trusted.
        """
        readings = [
            value
            for path in paths
            if (
                value := baseline_values(path, (TEMPERATURE_FIELD,)).get(
                    TEMPERATURE_FIELD
                )
            )
            is not None
        ]
        return f"{np.mean(readings):.0f} K" if readings else ""

    @staticmethod
    def _spikes_removed(dropped: int, removed: dict[str, int]) -> str:
        """What the filter took, worded once for label, bar and file alike.

        In one place because the three otherwise drift apart, and visibly: the
        axis label is copied verbatim into the export's ``view =`` line, which
        sits directly above the ``spikes =`` line this also writes.

        *removed* is the per-scan count the curves keep and names only the
        scans that lost something; *dropped* the single total the panels have,
        their files being pooled before the cut. Either way nothing found says
        so in words rather than as a nought, since "0" beside a button reads
        as a button that did not run.
        """
        named = "   ".join(
            f"{tag}: {count} point(s)"
            for tag, count in removed.items()
            if count
        )
        if named:
            return named
        return f"{dropped} point(s)" if dropped else "none found"

    @staticmethod
    def _contrast_message(
        reports: list[tuple], detector: str, monitor: str
    ) -> str:
        """What the reduction made of each scan, for the status bar.

        One segment per unit, because the panels overlay several and a count
        that does not say whose it is answers nothing. The failures are
        spelled out rather than left as a zero: a dead channel and a scan
        still on its first field setting both show as four empty panels, and
        which of the two it was decides whether the fix is the Monitor box or
        selecting the scan at the other field.
        """
        parts = []
        for tag, result, missing in reports:
            if result is None:
                parts.append(f"{tag}: no {', '.join(missing)}")
                continue
            text = (
                f"{tag}: {result['n_complete']}/{result['n_energies']} energies"
                f"  -  {result['n_points']} points"
            )
            # Which conditions a lock-in group was pooled on; empty for a
            # dichro scan, which is one file and pools nothing.
            if result.get("conditions"):
                text += f"  -  {result['conditions']}"
            if result["n_complete"]:
                # XNCD is even in the field, so the sample cannot make it:
                # what shows there is the helicity average failing to cancel
                # XMCD, and the same leakage is in one other panel. The two
                # together, not either alone, say whether that panel is
                # signal -- see :func:`xncd_partner` for which, and why it is
                # not always the same one.
                partner = xncd_partner(result)
                text += (
                    f"  -  XNCD rms {_rms(result['xncd']):.3g}"
                    f" vs {CONTRAST_LABELS[partner]} rms"
                    f" {_rms(result[partner]):.3g}"
                )
            elif result["n_points"] and not result["n_finite"]:
                text += "  -  no finite absorption, try another channel"
            elif result["n_steps"] < 2:
                # A dichro scan steps the field itself and has not got there
                # yet; a lock-in scan usually never will, the other setting
                # being a second file that has to be selected alongside.
                text += (
                    "  -  only one field setting, select the scan at the"
                    " opposite field"
                    if result["mode"] == MODE_LOCKIN_POL
                    else "  -  only one field setting so far"
                )
            parts.append(text)
        return f"{detector}/{monitor}  -  " + "   ".join(parts)

    def _export(self):
        """Write what is on screen to a file the user names."""
        # Snapshot before the dialog, as xmucd_live.py's export does and for
        # the same reason: the dialog runs a nested event loop, so a Refresh
        # behind it can redraw, and the file would otherwise not match the
        # numbers in its own header.
        plotted = self._plotted
        if plotted is None:
            self.status.showMessage("Nothing to export -- nothing is plotted.")
            return

        folder = self._export_folder()
        path, _filter = QtWidgets.QFileDialog.getSaveFileName(
            self,
            "Export what is plotted",
            str(folder / self._export_name(plotted)),
            "Text data (*.csv *.dat *.txt);;Picture (*.png *.pdf *.svg);;"
            "All files (*)",
        )
        if not path:  # cancelled
            return
        if not Path(path).suffix:
            path += ".csv"

        # Asked of the canvas rather than matched against a list written here:
        # it also renders eps, jpg, tif and several more, and a name this does
        # not recognise falls through to the text branch -- so a .jpg left out
        # of the list would quietly be written as CSV.
        suffix = Path(path).suffix.lstrip(".").lower()
        picture = suffix in self.canvas.get_supported_filetypes()

        # Refused before the name is settled below, so that a map asked for
        # as text never gets as far as offering to replace anything.
        if not picture and plotted["mode"] == "grid":
            self.status.showMessage(
                "A colour map saves as a picture only -- try a .png name."
            )
            return
        target = self._export_target(Path(path), plotted, picture)
        if target is None:  # the rename would have replaced a file
            return

        if picture:
            try:
                self.figure.savefig(target)
            except OSError as exc:
                self.status.showMessage(f"Export failed: {exc.strerror or exc}")
                return
            # Where the toolbar's own Save button remembers its directory. The
            # two save the same picture, so they share the one memory rather
            # than wander apart.
            rcParams["savefig.directory"] = str(target.parent)
            self.status.showMessage(f"Saved the plot to {target}")
            return

        curves = plotted["curves"]
        if not curves:
            self.status.showMessage("Nothing to export -- no curve is plotted.")
            return

        tags = scan_tags(plotted["paths"])
        names, columns = export_table(
            curves,
            tags,
            len(plotted["paths"]) > 1,
            plotted["mode"] == "xmcd",
        )
        try:
            write_columns(target, names, columns, self._export_header(plotted))
        except OSError as exc:
            self.status.showMessage(f"Export failed: {exc.strerror or exc}")
            return
        rows = max((column.size for column in columns), default=0)
        self.status.showMessage(
            f"Exported {len(curves)} curves, {rows} rows, to {target}"
        )

    def _export_fits(self):
        """Write the fitted values of every scan against the trend's axis.

        The trend's picture as a file, and all of it: the plot draws the
        one quantity its combo names, where a peak is read by its four
        numbers together, and exporting under each in turn would make four
        files that then have to be joined back up. "Integrate" adds the
        curve's own trapezoids on the same terms, since they are read
        beside the fit and the table already shows the two together.
        """
        # Snapshotted before the dialog, for the reason _export gives.
        plotted = self._plotted
        if plotted is None or not plotted["trended"]:
            self.status.showMessage(
                "Nothing to export -- the trend is not shown."
            )
            return
        against = plotted["trend_against"]
        series, skipped = trend_points(
            plotted["curves"],
            against,
            plotted["peak_count"] if plotted["multi"] else 0,
        )
        if not series:
            # The trend said so in the status bar when it drew nothing, but
            # that was several clicks ago, and the alternative is a dialog
            # offering to write a file with one empty column in it.
            self.status.showMessage(
                f"Nothing to export -- no curve has a {against} to sit at."
            )
            return

        wanted = fit_export_columns(plotted["fit_shape"] in PEAK_MIX)
        # Each set of columns carried beside the series it describes,
        # because "Integrate" measures a curve where the fit measures a
        # peak. With "Multi" on those are no longer the same thing: a
        # component holds no trapezoid -- peak_fit_multi blanks every
        # curve_stats key on one, which is the statement the table's own
        # blank cells make -- so the pair is taken from the whole curve
        # and written once per Y field rather than copied into each peak.
        # Off, the curve and the fit are one series and the two sets land
        # side by side on it, the second call never made.
        blocks = [(field, series[field], wanted) for field in sorted(series)]
        if plotted["integrated"]:
            whole = (
                trend_points(plotted["curves"], against, 0)[0]
                if plotted["multi"]
                else series
            )
            blocks += [
                (field, whole[field], CURVE_AREA_EXPORT)
                for field in sorted(whole)
            ]
        # One x between the series that share one, as export_table does for
        # the curves: the usual selection is one Y field across a row of
        # scans, which is a single column of x. Two fields measured on
        # different scans do not share it, and each group then carries its
        # own, named after the first series in it so the two can be told
        # apart.
        groups: dict[tuple[float, ...], list[tuple[str, list, list]]] = {}
        for field, points, spec in blocks:
            groups.setdefault(
                tuple(position for position, _stats in points), []
            ).append((field, points, spec))
        names: list[str] = []
        columns: list[np.ndarray] = []
        for positions, members in groups.items():
            names.append(
                f"x[{against}]"
                if len(groups) == 1
                else f"x[{against} @ {members[0][0]}]"
            )
            columns.append(np.asarray(positions, dtype=float))
            for field, points, spec in members:
                for column, key in spec:
                    names.append(f"{column}[{field}]")
                    columns.append(_fit_column(points, key))

        folder = self._export_folder()
        path, _filter = QtWidgets.QFileDialog.getSaveFileName(
            self,
            "Export the fitted values",
            str(folder / f"fits_{self._export_scans(plotted)}.csv"),
            "Text data (*.csv *.dat *.txt);;All files (*)",
        )
        if not path:  # cancelled
            return
        if not Path(path).suffix:
            path += ".csv"
        # Nothing to keep honest the way _export_target does: there is one
        # kind of file here, so its prefix cannot come to disagree with
        # what is in it.
        target = Path(path)

        header = self._export_header(plotted) + [
            # What this file is, beside the provenance it shares with the
            # data export: the same fits the header lists one line per
            # curve, laid out one scan per row, which is the shape a plot
            # of them wants.
            f"fits_against = {against}",
        ]
        if plotted["integrated"]:
            # Two columns both named for an area is a question a reader
            # will ask, so it is answered here rather than left to the
            # area= line above, which explains the trapezoid but does not
            # know the fit is beside it.
            header.append(
                'curve_area = the "Integrate" trapezoids of the row that'
                ' was fitted -- the derivative\'s own while "Show dY/dX"'
                " is on, since that is what the fit describes"
                "   --   the area[..] column beside them is the fitted"
                " peak's instead, and the two do not agree"
            )
        if skipped:
            one = skipped == 1
            header.append(
                f"left_out = {skipped} curve{'' if one else 's'} with no"
                f" {against} of {'its' if one else 'their'} own"
            )
        try:
            write_columns(target, names, columns, header)
        except OSError as exc:
            self.status.showMessage(f"Export failed: {exc.strerror or exc}")
            return
        rows = max((column.size for column in columns), default=0)
        # Series and rows rather than curves and rows: the file is one row
        # per scan, so saying "8 curves" of a selection of eight would read
        # as the 8 columns the other export writes.
        self.status.showMessage(
            f"Exported {len(series)} fitted series, {rows} rows, to {target}"
        )

    def _export_folder(self) -> Path:
        """:meth:`_export_directory`, made -- or its parent if it cannot be.

        A directory that is not ours to write in is said once and then
        stepped out of, so that the dialog opens on a path that is there
        and the user can steer it anywhere from.
        """
        folder = self._export_directory()
        try:
            folder.mkdir(parents=True, exist_ok=True)
        except OSError as exc:
            self.status.showMessage(
                f"Could not make {folder}  -  {exc.strerror or exc}"
            )
            return folder.parent
        return folder

    def _export_directory(self) -> Path:
        """Where the save dialog opens: ``export`` beside the scans.

        Under the directory being browsed rather than one remembered, so a
        run's exports stay with the run and moving to another directory takes
        the exports with it. Nothing is created here -- the caller does that,
        and copes with a directory it may not write in.
        """
        return (self._directory or Path.cwd()) / "export"

    @staticmethod
    def _export_scans(plotted: dict) -> str:
        """``000171_000173``: the scans every exported name is built on."""
        tags = scan_tags(plotted["paths"])
        parts = [tags[str(path)] for path in plotted["paths"]]
        # A whole directory selected would otherwise name every scan in it.
        if len(parts) > 3:
            parts = [parts[0], "to", parts[-1]]
        return "_".join(_safe_name(part) for part in parts)

    @staticmethod
    def _export_stem(plotted: dict, picture: bool) -> str:
        """``data_000171_000173``, or ``figure_...`` for the picture of it."""
        prefix = "figure_" if picture else "data_"
        return prefix + HdfViewer._export_scans(plotted)

    @staticmethod
    def _export_name(plotted: dict) -> str:
        """The name the dialog opens with."""
        # A map has no numbers to offer, so what it offers is a picture.
        picture = plotted["mode"] == "grid"
        return HdfViewer._export_stem(plotted, picture) + (
            ".png" if picture else ".csv"
        )

    def _export_target(
        self, typed: Path, plotted: dict, picture: bool
    ) -> Path | None:
        """The file to write, with ``data_``/``figure_`` kept honest.

        The prefix says what is inside, but a name has to be offered before
        the suffix is settled -- so a suggestion left standing is put right
        here, while a name typed by hand is used exactly as typed. None when
        the rename would replace a file and the user would rather it did not.
        """
        if typed.stem != self._export_stem(plotted, not picture):
            return typed
        target = typed.with_name(
            self._export_stem(plotted, picture) + typed.suffix
        )
        # The dialog asked about replacing the name it showed, not this one.
        if target.exists():
            reply = QtWidgets.QMessageBox.question(
                self,
                "Replace file?",
                f"{target.name} already exists in {target.parent}.\n\n"
                f"The prefix follows what the file holds, so {typed.name} is "
                f"written as {target.name}. Replace it?",
                QtWidgets.QMessageBox.StandardButton.Yes
                | QtWidgets.QMessageBox.StandardButton.No,
            )
            if reply != QtWidgets.QMessageBox.StandardButton.Yes:
                return None
        return target

    @staticmethod
    def _export_header(plotted: dict) -> list[str]:
        """The provenance lines that go above the columns.

        Enough to say what the file is without the window that wrote it:
        which scans, read how, with what ticked, and -- reducing -- from
        which channels and how well the reduction went. The convention is
        ``_export_header`` in xmucd_live.py, and the reduction block below
        keeps its wording so the two kinds of file read alike.
        """
        paths = plotted["paths"]
        lines = [
            "scan_viewer export",
            f"written = {datetime.now().astimezone().isoformat(timespec='seconds')}",
            f"directory = {paths[0].parent}",
            f"files = {', '.join(path.name for path in paths)}",
            f"stream = {plotted['stream']}",
            f"mode = {plotted['mode']}",
            # The line already written above the plot, so the file and the
            # window cannot drift apart in how they describe the same view.
            f"view = {plotted['view']}",
        ]
        if plotted["mode"] == "xmcd":
            detector, monitor, transmission = plotted["reduction"]
            # A lock-in export is a different measurement reduced a different
            # way, so it names its own model and says which panel came off
            # which channel. Only where every unit agrees: a mixed overlay
            # has no one answer and the per-unit lines below carry it instead.
            modes = {
                result["mode"]
                for _tag, result, _missing in plotted["reports"]
                if result is not None
            }
            lockin = modes == {MODE_LOCKIN_POL}
            lines.append(
                "contrasts = "
                + ", ".join(CONTRAST_LABELS[key] for key in CONTRASTS)
            )
            if lockin:
                sources = CONTRAST_SOURCES[MODE_LOCKIN_POL]
                lines += [
                    "model = dc(s) = A + D*s, ac(s) = k*(C + E*s), s = +/-B"
                    "  --  XAS = mean(dc), XMuCD = dc(+) - dc(-),"
                    " XNCD = (ac(+) + ac(-))/2, XMCD = (ac(+) - ac(-))/2",
                    "sources = "
                    + ", ".join(
                        f"{CONTRAST_LABELS[key]} {sources[key]}"
                        for key in CONTRASTS
                    )
                    + "  --  AC is the raw lock-in difference, neither"
                    " normalized nor logged, so not comparable with DC",
                    "scans = "
                    + ", ".join(tag for tag, _r, _m in plotted["reports"]),
                    "source = reduce_lockin_columns of xmucd_reduce.py,"
                    " except that XNCD and XMCD are halved to match the"
                    " dichro panels, so they read half of that script's"
                    " values",
                ]
            else:
                lines += [
                    "model = mu(p, B) = A + C*p + D*B + E*p*B"
                    "  --  XAS = A, XNCD = 2C, XMuCD = 2D, XMCD = 2E",
                    "source = reduce_columns of xmucd_reduce.py, reproduced here",
                ]
            lines += [
                f"detector = {detector}",
                f"monitor = {monitor}",
                "signal = "
                + (
                    "log(monitor/detector)"
                    if transmission
                    else "detector/monitor"
                ),
            ]
            if lockin:
                lines.append(f"ac = {AC_FIELD} - {ACOFF_FIELD}")
            lines.append(
                f"energy_atol = {ENERGY_ATOL:g}   magnet_atol = {SPLIT_ATOL:g}"
                if lockin
                else f"energy_atol = {ENERGY_ATOL:g}   pr_atol = {PR_ATOL:g}"
                f"   magnet_atol = {SPLIT_ATOL:g}"
            )
            for tag, result, missing in plotted["reports"]:
                if result is None:
                    lines.append(
                        f"{tag} = not reduced, no {', '.join(missing)}"
                    )
                    continue
                lines.append(
                    f"{tag} = {result['n_complete']} of {result['n_energies']}"
                    f" energies, {result['n_points']} points,"
                    f" {result['n_finite']} finite,"
                    f" {result['n_steps']} field settings"
                    + (
                        f", joined at {result['conditions']}"
                        if result.get("conditions")
                        else ""
                    )
                )
                if result["n_complete"]:
                    # The leakage check the panels are read for; keeping it in
                    # the file means an exported curve can be judged without
                    # the window -- see _contrast_message for what it says,
                    # and xncd_partner for why it is not always XMuCD.
                    partner = xncd_partner(result)
                    lines.append(
                        f"{tag} = xncd_rms {_rms(result['xncd']):.6g}"
                        f" vs {partner}_rms {_rms(result[partner]):.6g}"
                    )
        else:
            lines += [
                f"x_field = {plotted['x_field']}",
                f"y_fields = {', '.join(plotted['y_fields'])}",
                "normalized_by = " + (plotted["monitor_field"] or "(none)"),
            ]
            # Named "signal" and worded as the reduction block above words
            # it, so that a transmission curve and a transmission panel are
            # read out of their two files the same way. Only where there is
            # a monitor: with none there is no form to be in.
            if plotted["monitor_field"]:
                lines.append(
                    "signal = "
                    + ("log(monitor/y)" if plotted["log_norm"] else "y/monitor")
                )
            if plotted["split_axis"]:
                lines.append(f"split_by = {plotted['split_axis']}")
            if plotted["right_scans"]:
                lines.append(
                    f"right_scale = {', '.join(plotted['right_scans'])}"
                )
            if plotted["inverted"]:
                lines.append(
                    f"inverted = {', '.join(plotted['inverted'])}"
                    "   --   y columns are -y as recorded"
                )
            if plotted["added"]:
                lines.append(
                    f"added = {', '.join(plotted['added'])}"
                    "   --   second scan interpolated onto the first one's x,"
                    " blank outside the overlap"
                )
            if plotted["averaged"]:
                lines.append(
                    f"averaged = {', '.join(plotted['averaged'])}"
                    "   --   repeats of one measurement, meaned row by row;"
                    " a scan stopped part way counts only where it reached"
                )
        # Written even when nothing went, and outside the branches above
        # because it applies to both: a reader asking why a curve has a gap
        # needs to know the filter ran, and one asking why it has none needs
        # to know it ran and found nothing. Per scan off the curves, one
        # total off the panels, which pool their files before the cut.
        if plotted["despiked"]:
            found = HdfViewer._spikes_removed(
                plotted["dropped"], plotted["removed"]
            )
            lines.append(
                f"spikes = {found}"
                "   --   removed where the monitor fell below"
                f" {BEAM_GONE_FRACTION:g} of its scan's median with both"
                " neighbours alive; a removed point is absent, never"
                " interpolated"
            )
        if plotted["derivative"]:
            lines.append(
                "derivative = the dy[..] columns, np.gradient(y, x) point by point"
            )
        # Written whenever the button was on, the explaining line even when
        # no curve was long enough to give a number -- for the reason the
        # spike line above is. A blank where a figure should be is a curve
        # of under two finite points, not a column that failed to run.
        if plotted["integrated"]:

            def area_of(value: float | None) -> str:
                return "(none)" if value is None else f"{value:.6g}"

            lines.append(
                "area = trapezoidal, x sorted ascending, over every point"
                " plotted"
                "   --   net is the same above the straight line joining the"
                " curve's first and last points; a gap is spanned, not skipped"
            )
            for label, area, net in plotted["areas"]:
                lines.append(
                    f"area[{label}] = {area_of(area)}   --   net {area_of(net)}"
                )
        # As above: the explaining line goes in whenever the button was on.
        # Here a blank means the fit was turned down as not describing a
        # peak, which is a result and worth recording as "(none)" rather
        # than an absent line. Only rows that were offered to the fit get a
        # line at all -- see where record["fits"] is filled.
        if plotted["fitted"]:
            # "+/-" and an error after each value lmfit gave one for, and
            # nothing after one it could not -- ASCII, as the rest of the
            # header is.
            def fit_of(value: float | None, err: float | None = None) -> str:
                if value is None:
                    return "(none)"
                return f"{value:.6g}" + (
                    "" if err is None else f" +/- {err:.2g}"
                )

            # Two shapes of model share these lines, so the explaining one
            # says which was used. Under "Multi" each line below is one
            # component of a joint fit, not a fit of its own: they were
            # found together over one background, so R2 is of the sum and
            # is repeated rather than apportioned, and the slope and offset
            # are the one line they share.
            lines.append(
                f"fit shape = {plotted['fit_shape']}"
                + (
                    f", {plotted['peak_count']} peaks"
                    if plotted["multi"]
                    else ""
                )
                + (
                    "   --   peaks + m*x + c, three parameters each over"
                    " one shared line, least squares (lmfit), ordered by"
                    " centre; one line below per peak"
                    if plotted["multi"]
                    else "   --   peak + m*x + c, five parameters,"
                    " least squares (lmfit)"
                )
                + "; +/- is lmfit's one-sigma standard error, scaled by the"
                " reduced chi-square, and absent where it could not be"
                " estimated"
                + "; the height is above that sloping line, so it sits"
                " below Max Y and the width disagrees with the FWHM column;"
                " the area is height x fwhm x the shape's own integral over"
                " the whole line, so it is not the Net area trapezoid and"
                " for a Lorentzian it counts tails past the scan;"
                + (
                    " R2 is of the peaks summed, the line taken off both"
                    " sides, and is repeated on every line rather than"
                    " apportioned between them"
                    if plotted["multi"]
                    else " R2 is of the peak alone, the line taken off both"
                    " sides"
                )
                + (
                    "; eta is the pseudo-Voigt's fitted Lorentzian share of"
                    " the area (lmfit's fraction), 1 pure Lorentzian and 0"
                    " pure Gauss, and a peak reporting one was fitted on a"
                    " parameter more than the count just given -- a peak"
                    " without one is the fixed shape, Gauss and Lorentzian"
                    f" at equal heights (eta {PEAK_MIX_FIXED:.3f}), which"
                    " is what was drawn for it"
                    if plotted["fit_shape"] in PEAK_MIX
                    else ""
                )
            )
            for (
                label,
                centre,
                fwhm,
                eta,
                height,
                area,
                r2,
                slope,
                offset,
                centre_err,
                fwhm_err,
                eta_err,
                height_err,
                area_err,
            ) in plotted["fits"]:
                lines.append(
                    f"fit[{label}] = {fit_of(centre, centre_err)}"
                    f"   --   fwhm {fit_of(fwhm, fwhm_err)}"
                    # Left out rather than written "(none)", so that a
                    # shape with no mixing exports the line it always did.
                    + (
                        f"   --   eta {fit_of(eta, eta_err)}"
                        if eta is not None
                        else ""
                    )
                    + f"   --   height {fit_of(height, height_err)}"
                    f"   --   area {fit_of(area, area_err)}"
                    f"   --   r2 {fit_of(r2)}"
                    f"   --   slope {fit_of(slope)}"
                    f"   --   offset {fit_of(offset)}"
                )
        # Which quantity the second plot was trending, and nothing more: the
        # numbers it drew are the fit[..] lines above, scan by scan, so a
        # second copy here could only ever come to disagree with them.
        if plotted["trended"]:
            fields = ", ".join(field for field, _points in plotted["trend"])
            lines.append(
                f"trend = {plotted['trend_quantity']}"
                f"   --   against {plotted['trend_against']}"
                f", over {fields or '(nothing)'};"
                " the values are the fit[..] lines above"
            )
        lines += [
            f"curves = {len(plotted['curves'])}",
            "columns = x[..] then y[..] per curve, curves sharing an X sharing"
            " its column",
            "padding = a blank is past the end of a shorter curve, nan a"
            " reading that came back NaN",
        ]
        return lines

    def _stash_plot(self, record: dict | None):
        """Remember what was drawn, for Export, and let its button follow.

        The curve dicts in ``record`` are the drawing's own and not copies.
        That is safe only because every redraw builds them afresh and nothing
        touches them afterwards -- if anything ever did, the file Export
        writes would stop matching the plot it is named after.
        """
        self._plotted = record
        self.export_btn.setEnabled(record is not None)

    def _update_plot(self):
        # Cleared first so that no path out of here -- an unreadable file, a
        # selection with nothing ticked -- can leave the last plot behind to
        # be exported as though it were this one. The two exits that draw
        # something fill it back in.
        self._stash_plot(None)
        paths = self._selected_paths()
        # Pruned here rather than on selection changes: every path into the
        # viewer ends up redrawing, including the one that empties the listing
        # without a selection change to report.
        live = {str(path) for path in paths}
        self._right_paths &= live
        self._invert_paths &= live
        # A combination names two scans, so it survives only while both of
        # them do; and one sent to the right-hand scale is forgotten with it,
        # or asking for the same pair again would bring it back on a scale
        # that was never chosen for this one.
        self._combine = {
            key for key in self._combine if key[0] in live and key[1] in live
        }
        self._right_combos &= self._combine
        stream = self.stream_combo.currentText() or PRIMARY_STREAM
        x_field = self._x_field()
        y_fields = self._checked_y_fields()
        monitor_field = self._monitor_field()
        normalize = bool(monitor_field)

        # Which scans the four contrasts can be had from. Enabled from this
        # rather than from what is on screen, the way grid_btn is enabled from
        # the pre-filter grids below: a button that goes dead the moment it is
        # unticked could never be ticked back. One reducible scan is enough --
        # the others are left out with a note in the status bar.
        reducible = [path for path in paths if reduce_channels(path)]
        # A fixed-field dichro scan has the retarder stepped but the magnet
        # held still, so the four-quadrant reducer finds only two groups and
        # returns nothing. The beamline writer already wrote the result into
        # ``dichro_monitor``, though -- see :func:`has_dichro_stream` -- and
        # that is what the button opens on where the four-quadrant run cannot.
        on_dichro = stream == DICHRO_STREAM
        dichro_stream_scans = (
            [p for p in paths if has_dichro_stream(p)] if on_dichro else []
        )
        self.xmcd_btn.setEnabled(bool(reducible) or bool(dichro_stream_scans))
        reducing = bool(reducible) and self.xmcd_btn.isChecked()
        # Separate flag because reducing stays False here (there is no
        # four-quadrant split to run), yet the button is on and the plot
        # has to react: the stacked-panels rule below uses it to give XAS
        # and XMCD their own axes rather than overlaying them on one.
        dichro_stream_view = (
            self.xmcd_btn.isChecked()
            and not reducing
            and bool(dichro_stream_scans)
        )
        # The Plot 2D row's series, while it is on screen: its scans stand in
        # for the selection, and its map -- read below -- for a grid scan's.
        # Not a reduction, whatever the XMCD button says: the panels reduce
        # the selection, which a series map is not drawn from.
        series = self._series_request
        if series is not None:
            reducing = False
            dichro_stream_view = False
            paths = series["paths"]
        detector_channel = self.detector_combo.currentText()
        monitor_channel = self.monitor_combo.currentText()
        transmission = self.transmission_btn.isChecked()
        # Which way the Norm tick divides, where there is one. The button is
        # live in both cases, so there is no state here to leak from a mode
        # it is not applying to: with no Norm ticked and the panels off it is
        # dead and this is False whatever it still shows.
        log_norm = normalize and transmission
        # Nothing for them to choose while the panels they feed are not drawn.
        # The log is not one of them -- it governs the Norm tick as well, and
        # is enabled below, once the mode it is being asked about is known.
        for widget in (self.detector_combo, self.monitor_combo):
            widget.setEnabled(reducing)
        # The X axis is the reduction's own, not the ticked field: the
        # contrasts exist per energy and nothing else.
        x_label = ENERGY_FIELD if reducing else x_field

        # A two-motor raster can be shown either as colour maps -- one per
        # ticked Y field, side by side -- or, with the 2D map button off, as
        # ordinary curves. Read them either way so the button can tell the
        # user whether there is a raster to switch to. A dichro mesh scan has
        # one in its reduced stream too: XAS and XMCD over the same area.
        # Not while reducing, which would be file reads for a raster that is
        # not going to be drawn.
        grids: list[tuple[str, dict]] = []
        # A dichro mesh scan hits every cell twice -- once per retarder
        # setting -- so the raw per-cell read above has nothing to pick
        # between the two measurements. :func:`read_dichro_grid` splits them
        # the way :func:`reduce_dichro` splits one energy's measurements and
        # gives one XAS and one XMCD map in return. Tried only while
        # reducing: a scan that is not being asked for XMCD has no reason to
        # pay the file read, and the "2D map" button already governs the
        # fallback to per-cell counts.
        # Every selected scan over the same two motors as the first goes on
        # the one map, which is how a raster stopped part way is finished by
        # a second scan -- scans 39 and 41 of Ryan_26-3/sro -- see
        # :func:`merge_grids`. Matched on the motors rather than the grids'
        # axis names, which say readback for one scan and setpoint for the
        # next. The first scan still has to give a map of its own, as it did
        # when it was the only one drawn.
        motors = read_scan_info(paths[0])["motors"] if paths else None
        same_motors = [
            path for path in paths if read_scan_info(path)["motors"] == motors
        ]

        def merged(read) -> tuple[list[tuple[str, dict]], list[Path]]:
            """Each label's maps over *same_motors* merged, and the scans used."""
            by_label: dict[str, list[dict]] = {}
            used = []
            for path in same_motors:
                found = read(path)
                if not found:
                    if not used:
                        return [], []
                    continue
                used.append(path)
                for label, grid in found:
                    by_label.setdefault(label, []).append(grid)
            return [
                (label, merge_grids(found)) for label, found in by_label.items()
            ], used

        grid_paths: list[Path] = []
        dichro_grids = None
        series_heading = ""
        if series is not None:
            grids, grid_paths, series_heading, skipped = self._series_grids(
                series,
                stream,
                x_field,
                y_fields,
                monitor_field,
                transmission,
            )
            if x_field and y_fields and not grids:
                # Nothing to draw it from: say why, and plot the selection.
                self._series_request = None
                self.status.showMessage(
                    "Plot 2D: no map from these scans"
                    + (
                        " -- "
                        + "; ".join(
                            f"{name} {why}" for name, why in skipped[:3]
                        )
                        if skipped
                        else ""
                    )
                )
                self._update_plot()
                return
            if skipped:
                self.status.showMessage(
                    f"Plot 2D: {len(skipped)} scan(s) left out -- "
                    + "; ".join(f"{name} {why}" for name, why in skipped[:3])
                )
        elif reducing and paths and is_mesh_scan(paths[0]):
            # Primary rather than the stream on screen for the same reason
            # :func:`reduce_channels` and :meth:`_read_contrasts` do: the raw
            # per-point retarder values the split needs are only in primary,
            # and a scan showing dichro_monitor still has its primary beside
            # it.
            dichro_grids, grid_paths = merged(
                lambda path: (
                    is_mesh_scan(path)
                    and read_dichro_grid(
                        path,
                        detector_channel,
                        monitor_channel,
                        PRIMARY_STREAM,
                        transmission,
                    )
                )
            )
        if series is not None:
            pass
        elif dichro_grids:
            grids = dichro_grids
        elif paths and not reducing:
            grids, grid_paths = merged(
                lambda path: [
                    (field, grid)
                    for field in y_fields
                    if (
                        grid := read_grid(
                            path, field, monitor_field, stream, transmission
                        )
                    )
                    is not None
                ]
            )
        self.grid_btn.setEnabled(bool(grids))
        if not self.grid_btn.isChecked():
            grids = []
        # The dichro grid replaces the 1D reduction and so cancels it: the
        # four-panel contrast plot and the two-map one answer the same
        # question, so running both would read the file twice and draw a
        # plot the second one erases. Carried as its own flag because
        # reducing has to go down to keep the panels out of the dispatch
        # below, and nothing else there says a dichro grid is on screen.
        drawing_dichro_grid = bool(dichro_grids) and bool(grids)
        if drawing_dichro_grid:
            reducing = False
        # A mesh scan whose grid cannot be built -- scan 741 of NdFeB_26-1
        # was aborted after seven cells of a 31x21 raster; scan 753 defaults
        # to a dead detector against itself and gives all-NaN absorption --
        # has no map to draw, but the dichro_monitor stream still carries
        # one XAS and one XMCD value per cell that was measured. Fall back
        # to those as stacked 1D curves rather than running the four-quadrant
        # reducer, which has no field axis to split on here and shows four
        # empty panels under "Nothing reduced from this selection".
        elif (
            reducing
            and paths
            and is_mesh_scan(paths[0])
            and bool(dichro_stream_scans)
        ):
            reducing = False
            dichro_stream_view = True
        # Three ways to draw a selection, and the reduction wins where it is
        # asked for. grids is already empty above when it is, so the map
        # controls below go dead through the conditions they already have.
        mode = "xmcd" if reducing else ("grid" if grids else "curves")
        # Live wherever there are two channels to make an absorption out of:
        # the panels, which always have their pair; a curve or a map with a
        # Norm field ticked; and -- since Norm starts clear even on a scan
        # that nominates a monitor -- one whose hint can supply the tick,
        # which pressing the button then makes (see _on_transmission_toggled).
        # Dead only where no monitor is to be had at all, there being nothing
        # then for the log to be the form of: a raw count with nothing to
        # divide it is a choice that would change nothing on screen.
        #
        # The hint is asked for second, so a ticked Norm settles it without a
        # read: this runs on every redraw.
        self.transmission_btn.setEnabled(
            reducing
            or (
                mode in ("curves", "grid")
                and (normalize or bool(self._hinted_monitor()))
            )
        )
        # Something to judge the beam by. The panels always have one -- the
        # monitor channel is what they reduce against -- and a curve has
        # whichever field is normalising it, or failing that the one its scan
        # hints. Set here rather than with the rest below because the read
        # under it asks whether the button is live. A colour map is left out:
        # a raster's wild cells are what "Clip map scale" is for, and the two
        # would otherwise both claim the same spike.
        self.spike_btn.setEnabled(
            mode == "xmcd"
            or (
                mode == "curves"
                and bool(x_field)
                and bool(y_fields)
                and any(
                    self._spike_monitor(path, monitor_field) for path in paths
                )
            )
        )
        # Nothing to compare one scan against on its own, and a colour map has
        # no second Y scale to send it to.
        self.right_btn.setEnabled(
            mode == "curves"
            and len(paths) > 1
            and bool(x_field)
            and bool(y_fields)
        )
        # One scan on its own is worth inverting -- a dip read as a peak is
        # what lets the statistics table measure its centre and width -- so
        # unlike the right-hand scale this does not ask for two. Not while
        # the contrasts are shown: the choice is per scan and would take XAS,
        # an absorption positive by construction, negative along with XMCD.
        self.invert_btn.setEnabled(
            mode == "curves"
            and bool(paths)
            and bool(x_field)
            and bool(y_fields)
        )
        # Two scans to combine, and curves to combine them from.
        self.add_btn.setEnabled(
            mode == "curves"
            and len(paths) > 1
            and bool(x_field)
            and bool(y_fields)
        )
        # Two scans to find repeats among. Live in the panels as well, where
        # it joins the repeats into one reduction instead of one curve: 239
        # to 242 each step the field inside themselves, so each reduces alone
        # and the panels draw four copies of one measurement over each other
        # until this is ticked. Live even where none of them turn out to be
        # repeats, which is a thing only the files can answer and the status
        # bar reports: a button that greys itself out on the answer gives no
        # way to ask the question.
        self.average_scans_btn.setEnabled(
            (
                mode == "curves"
                and len(paths) > 1
                and bool(x_field)
                and bool(y_fields)
            )
            or (mode == "xmcd" and len(reducible) > 1)
        )
        # A colour map's statistics are a brightest and a dimmest cell;
        # there is no axis to integrate along, so the two columns would be
        # blank in every row. Curves and panels both integrate, which is
        # the point of putting the area in curve_stats rather than beside
        # it: the four contrasts get theirs with no code of their own.
        self.integrate_btn.setEnabled(mode != "grid")
        # Same rule and the same reason: a map has no axis to fit along
        # either. The combo follows the button rather than the mode, so the
        # shape cannot be changed while nothing is being fitted.
        self.fit_btn.setEnabled(mode != "grid")
        self.shape_combo.setEnabled(mode != "grid" and self.fit_btn.isChecked())
        # One cascade further down the same chain: the count modifies the
        # fit, so it follows the button that modifies it, which follows
        # the fit the shape already follows.
        self.multi_btn.setEnabled(mode != "grid" and self.fit_btn.isChecked())
        self.peaks_combo.setEnabled(
            self.multi_btn.isEnabled() and self.multi_btn.isChecked()
        )
        # Follows the fit rather than "Multi": a single fit has a
        # background to show even with no components to separate, and it
        # is the same background the five fit columns were reckoned
        # against.
        self.parts_btn.setEnabled(mode != "grid" and self.fit_btn.isChecked())
        # The trend plots the fitted numbers and only those, so it follows
        # the fit rather than the mode: with nothing fitted there is nothing
        # it is allowed to draw. It keeps its tick while greyed out, so that
        # unticking "Fit" and ticking it again brings the trend back as it
        # was, and its combo follows it the way the shape follows the fit.
        self.trend_btn.setEnabled(mode != "grid" and self.fit_btn.isChecked())
        self.trend_combo.setEnabled(
            self.trend_btn.isEnabled() and self.trend_btn.isChecked()
        )
        # Refilled only while the trend is on: its entries are read out of
        # the selected files, and a trend nobody is looking at has no
        # business opening 27 baselines on every redraw. Cached on the
        # selection, so every redraw after the first one is a lookup.
        if self.trend_btn.isChecked():
            self._refresh_trend_x_combo(paths)
        self.trend_x_combo.setEnabled(
            self.trend_btn.isEnabled() and self.trend_btn.isChecked()
        )
        # With the trend rather than with the fit, although there would be
        # numbers to write either way: what it writes them against is the
        # combo above, and that combo is only filled and only selectable
        # while the trend is on. Offering the export without it would be
        # offering a file whose x axis cannot be chosen.
        self.fit_export_btn.setEnabled(
            self.trend_btn.isEnabled() and self.trend_btn.isChecked()
        )
        self.clip_btn.setEnabled(bool(grids))
        # No amount to set when nothing is being clipped by it.
        self.clip_spin.setEnabled(bool(grids) and self.clip_btn.isChecked())
        self.cmap_combo.setEnabled(bool(grids))
        # Nothing to centre on a scale with no middle colour, so the button
        # goes dead unless at least one map on screen is drawn in one.
        self.center_btn.setEnabled(
            bool(grids)
            and any(
                self._map_colormap(field, stream) in DIVERGING_COLOR_MAPS
                for field, _ in grids
            )
        )

        # Read every curve before touching the figure: how many plots the
        # figure needs depends on whether the scan splits into several curves
        # per field, which is only known once its data has been read.
        curves: list[dict] = []
        split_axis = ""
        reports: list[tuple] = []
        averaged: list[str] = []
        # One count for the panels, where the reduction pools several files
        # into one answer and there is nothing finer to report; one per scan
        # for the curves, where each is drawn in its own right.
        dropped = 0
        removed: dict[str, int] = {}
        tags = scan_tags(paths)
        despiking = self.spike_btn.isEnabled() and self.spike_btn.isChecked()
        if reducing:
            curves, reports, averaged, dropped = self._read_contrasts(
                reducible,
                detector_channel,
                monitor_channel,
                transmission,
                self.average_scans_btn.isChecked(),
                despiking,
            )
        elif mode == "curves" and paths and x_field and y_fields:
            curves, split_axis, removed = self._read_curves(
                paths,
                stream,
                x_field,
                y_fields,
                monitor_field,
                transmission,
                despiking,
            )
        # Which reduction the panels are showing, where they all agree on
        # one. Only the lock-in answer is named: the four panels have been
        # the dichro ones since they were added and saying so now would be
        # noise, while a lock-in panel carries the lock-in's own units and an
        # overlay of both kinds has no single answer to give.
        reduced_modes = {
            result["mode"]
            for _tag, result, _missing in reports
            if result is not None
        }
        reduced_mode = (
            MODE_LOCKIN_POL if reduced_modes == {MODE_LOCKIN_POL} else ""
        )
        # split_axis stays empty while reducing, so this goes dead by itself.
        self.average_btn.setEnabled(bool(split_axis))
        if reducing:
            # Both rules below read the ticked Y fields, and while reducing
            # those ticks describe a plot that is not on screen. The panels
            # are the contrasts in their fixed order, already settled by the
            # reader, and nothing goes to a right-hand scale: every contrast
            # has a panel of its own, which is the only thing that scale is
            # for.
            stacked = True
            right_fields, right_scans = set(), set()
        else:
            # Several curves per field and several fields is a thicket on one
            # plot, so each field gets its own, stacked and sharing the X
            # axis. One field, or no split, keeps the single plot and its
            # right-hand scale -- an ordinary dichro energy scan looks as it
            # always did.
            # dichro_stream_view stacks whatever the tag-count rule would
            # say: on a dichro_monitor stream with XMCD on, the point is to
            # see XAS and XMCD on their own panels, same as the four-quadrant
            # path does for ordinary dichro scans.
            stacked = dichro_stream_view or (
                len({curve["tag"] for curve in curves}) > 1
                and len(y_fields) > 1
            )
            right_fields = set() if stacked else self._right_fields(y_fields)
            # Which scale each curve belongs to, settled before anything is
            # drawn: the axis label below, the Y labels and the legend all
            # have to agree with it, and they are written at three different
            # points. The two rules -- the stream's fields and the user's
            # scans -- are a union, so a dichro scan keeps XMCD on the right
            # whatever is ticked here. Stacking drops the field rule (every
            # field already has a plot of its own) but keeps the scan rule,
            # which separates curves within a plot.
            right_scans = self._right_scans(paths)
            for curve in curves:
                curve["panel"] = (
                    y_fields.index(curve["y_field"]) if stacked else 0
                )
                curve["on_right"] = (
                    curve["y_field"] in right_fields
                    or curve["path"] in right_scans
                )
            # _right_fields guards against emptying the main scale by counting
            # ticked fields; the scan rule cannot, because a selected scan need
            # not record the ticked field and so need not contribute a curve.
            # Decide it on the curves that exist, and back off the scan rule
            # alone -- dropping both would take XMCD off the scale its stream
            # chose. Globally rather than per plot: one scan on the right in
            # one plot of a stack and on the left in the next would be
            # unreadable.
            if curves and all(curve["on_right"] for curve in curves):
                right_scans = set()
                for curve in curves:
                    curve["on_right"] = curve["y_field"] in right_fields
        # Negating before combining, so that ticking 000173 inverted and
        # asking for 000171 + 000173 draws exactly 000171 - 000173. The other
        # order would make those two disagree and neither would be wrong.
        # A fresh array rather than y *= -1: the reader hands the same object
        # to more than one curve where a scan is split, and an in-place
        # negation would flip a neighbour too.
        inverted = self._invert_scans(paths) if mode == "curves" else set()
        for curve in curves:
            if curve["path"] in inverted:
                curve["y"] = -np.asarray(curve["y"], dtype=float)
        # Past the negation, so that a scan ticked upside down is averaged
        # upside down and the two buttons read in the order they are written;
        # past the panel and right-scale loop, so the curve that replaces a
        # group takes both from the members rather than work them out again.
        # Before combining: a sum of two scans that were each averaged is the
        # comparison worth having, and the reverse -- averaging a scan with a
        # sum it is itself a parent of -- is not.
        # Already filled in by the reduction above, where averaging joins
        # whole units rather than curves, so not reset here.
        # Gathered rather than shown as they are decided: two buttons can both
        # have something to say about one plot, and whichever spoke last would
        # otherwise be the only one heard.
        notes: list[str] = []
        if mode == "curves" and self.average_scans_btn.isChecked():
            curves, averaged = self._averaged_curves(curves, paths, tags)
            # Both ways round, because the status bar is where the button
            # gives its answer and a message only on the empty answer would
            # be left standing over the next selection, telling the user
            # there was nothing to average beside the curve that was.
            if averaged:
                notes.append(
                    f"Averaged {', '.join(averaged)}"
                    "  -  repeats of one measurement, meaned row by row."
                )
            else:
                notes.append(
                    "No two of the selected scans are the same measurement"
                    "  -  nothing to average."
                )
        # Named per scan rather than totalled: the count answers "is this
        # curve's gap real", which is a question about one scan and not about
        # the selection. Keyed only by the scans there was a monitor to ask
        # about -- see _read_curves -- so an empty answer here means the
        # filter ran and found nothing, never that it had nothing to run on.
        tagged = {
            tags[key]: count for key, count in removed.items() if key in tags
        }
        if despiking and removed:
            notes.append(
                f"Spikes removed  -  {self._spikes_removed(0, tagged)}"
            )
        # Appended past the panel and right-scale loop above -- which is why
        # _combined_curves settles both itself -- and past stacked, so that
        # asking for a sum cannot be what tips the plot into a stack.
        combined = (
            self._combined_curves(curves, paths, tags, y_fields, stacked)
            if mode == "curves"
            else []
        )
        curves += combined
        # What each curve is called, decided once here for all four places it
        # is named. The right-hand marker goes on every one of them: a peak in
        # the statistics table is found by matching the legend entry it
        # belongs to, and with two scans of one field the scale is the only
        # thing telling those entries apart -- the axis colouring below gives
        # up past a single curve. The legend and the table part company only
        # in a stack, where the legend sits on a plot whose own Y label names
        # the field and the table is one flat list over every plot, so the
        # table keeps the long form rather than repeat a string per plot.
        for curve in curves:
            # Which way up comes before which scale: the first says what the
            # numbers are, the second only where they are drawn. A sum of an
            # inverted scan is not marked -- it is a curve in its own right
            # and its name already says which two it came from.
            mark = (
                " (inverted)"
                if curve["path"] in inverted and "combo" not in curve
                else ""
            )
            mark += " (right)" if curve["on_right"] else ""
            curve["legend"] = (
                curve["short"] if stacked else curve["label"]
            ) + mark
            curve["stat"] = curve["label"] + mark
            curve["d_legend"] = f"d({curve['legend']})/d{x_label}"
            curve["d_stat"] = f"d({curve['stat']})/d{x_label}"
        right_tags = [tags[str(p)] for p in paths if str(p) in right_scans]
        # One clause listing everything on that scale rather than two that
        # have to be read together; a combination sent there is named the
        # same way its menu entry is.
        right_tags += [
            combine_name(tags[key[0]], tags[key[1]], key[2])
            for key in sorted(self._right_combos & self._combine_keys(paths))
        ]
        inverted_tags = [tags[str(p)] for p in paths if str(p) in inverted]
        added_tags = [
            combine_name(tags[key[0]], tags[key[1]], key[2])
            for key in sorted(self._combine_keys(paths))
        ]
        self._update_axis_label(
            right_fields,
            split_axis,
            grids[0][1] if grids else None,
            right_tags,
            inverted=inverted_tags,
            added=added_tags,
            averaged=averaged,
            reduction=(
                (detector_channel, monitor_channel, transmission)
                if reducing
                else None
            ),
            reduction_mode=reduced_mode,
            dropped=dropped,
            log_norm=log_norm,
        )

        # Preserve a manual zoom/pan across redraws triggered by checkbox or
        # dY/dX-toggle changes -- but only while the plot still shows the same
        # data plotted the same way (same files, X field and normalization),
        # otherwise old limits would be meaningless on the new data. Selecting
        # a different file is a different scan, so its range is autoscaled
        # afresh even when the X field happens to be the same one.
        path_key = tuple(str(p) for p in paths)
        # Energy does not move when the detector changes, but the four panels'
        # values can change by orders of magnitude, so a Y zoom made on one
        # pair would hold the XAS panel at a range the next pair never
        # reaches. Empty outside the reduction, where it compares equal to
        # itself and so changes nothing.
        reduce_key = (
            (detector_channel, monitor_channel, transmission)
            if reducing
            else ()
        )
        # Which scans went into each curve. Not folded into reduce_key, which
        # Export reads back as the three channel settings. A lock-in group
        # can change membership without the selection changing -- a scan
        # dropping out of a group leaves the rest drawing different numbers
        # on the same energies -- and a zoom kept across that is a zoom onto
        # data that is no longer there.
        unit_key = tuple(tag for tag, _result, _missing in reports)
        same_view = (
            path_key == self._last_paths
            and stream == self._last_stream
            and x_field == self._last_x_field
            and monitor_field == self._last_monitor_field
            # Beside the monitor field rather than folded into reduce_key,
            # which is the panels' own and empty here. A ratio of a few
            # thousand and the log of it are not the same numbers -- a Y
            # zoom made on one is off the top of the other -- so the form
            # counts as a different view exactly as the monitor does.
            and log_norm == self._last_log_norm
            and mode == self._last_mode
            and reduce_key == self._last_reduce_key
            and unit_key == self._last_unit_key
        )
        prev_xlim = prev_ylim = None
        if same_view and self.ax.lines:
            if not self.ax.get_autoscalex_on():
                prev_xlim = self.ax.get_xlim()
            # Sending a scan to the other scale changes what the left one
            # holds, so a Y zoom made while both shared it was sized to span
            # the offset between them and would hold the left scale at a range
            # it no longer needs -- the one thing the move is meant to undo.
            # The right-hand scale is never saved, so it autoscales regardless,
            # and keeping a stale left one would make the two sides disagree.
            # X is deliberately kept: having zoomed into a feature, moving a
            # scan off the scale is how you then compare the shapes there.
            # Inverting and adding join it for the same reason and on the
            # same side. Negating a curve moves its range to the other side
            # of zero and a sum sits an octave above its parts, both while
            # leaving X exactly where it was: a scan is still the same
            # energies upside down, and a sum is drawn on the first scan's
            # own X. A pair rather than the union of the two sets, which
            # would read a combination moved to the right as unchanged --
            # moving one there empties that much of the left scale, so it
            # belongs in the same test as asking for it in the first place.
            combined_key = (
                frozenset(self._combine),
                frozenset(self._right_combos),
            )
            if not self.ax.get_autoscaley_on() and (
                frozenset(right_scans) == self._last_right_scans
                and frozenset(inverted) == self._last_inverted
                and combined_key == self._last_combined
            ):
                prev_ylim = self.ax.get_ylim()
        self._last_right_scans = frozenset(right_scans)
        self._last_inverted = frozenset(inverted)
        self._last_combined = (
            frozenset(self._combine),
            frozenset(self._right_combos),
        )
        self._last_paths = path_key
        self._last_stream = stream
        self._last_x_field = x_field
        self._last_monitor_field = monitor_field
        self._last_log_norm = log_norm
        self._last_mode = mode
        self._last_reduce_key = reduce_key
        self._last_unit_key = unit_key

        # Everything Export needs to describe this plot, settled here where
        # all of it is known. The curves join it at the exit below, once the
        # drawing has worked out their derivatives -- a map has none to add,
        # its numbers being left out of the data export altogether.
        record = {
            "mode": mode,
            "curves": [],
            "paths": paths,
            "stream": stream,
            "x_label": x_label,
            "x_field": x_field,
            "y_fields": y_fields,
            "monitor_field": monitor_field,
            # Which way that monitor was applied. A flag beside the field
            # rather than left to be read out of the view line: a column of
            # numbers whose header says only which channel divided them
            # cannot be told from its own logarithm.
            "log_norm": log_norm,
            "split_axis": split_axis,
            "right_scans": [tags[path] for path in sorted(right_scans)],
            "inverted": inverted_tags,
            "added": added_tags,
            "averaged": averaged,
            # Both shapes, and the flag beside them: a header saying nothing
            # about spikes has to mean the button was off, not that it was on
            # and found none. Only the file can carry that -- by the time it
            # is read the button is long since not on screen.
            "despiked": despiking,
            "dropped": dropped,
            "removed": tagged,
            "derivative": self.derivative_btn.isChecked(),
            # Same reasoning as the spike flag above: the areas are filled
            # in at the exit below, off the same statistics the table got,
            # and the flag is what tells a header with no area lines that
            # the button was off rather than every curve too short to
            # integrate. Tied to the enable rule and not just the tick,
            # because a button left on and then greyed out by switching to
            # a map keeps its tick, and the map path never integrates.
            "integrated": mode != "grid" and self.integrate_btn.isChecked(),
            "areas": [],
            # And again for the fit, tied to the enable rule for the reason
            # the integral's is. The shape is recorded beside the flag as
            # its own field rather than left to be read out of the view
            # line, so the header says which model produced the numbers in
            # a form something other than a person can pick up.
            "fitted": mode != "grid" and self.fit_btn.isChecked(),
            "fit_shape": self.shape_combo.currentText(),
            # The count is recorded beside the shape for the same reason:
            # a table of two peaks apiece and a header that does not say
            # so is a table nobody can reproduce. Read as an integer here
            # so that the one place a combo string becomes a number is
            # this one.
            "multi": mode != "grid" and self.multi_btn.isChecked(),
            "peak_count": int(self.peaks_combo.currentText()),
            # Drawing only, which is why it joins the record and not the
            # header: the pieces are the fit the header already names,
            # split up, and every number in them is a column or an
            # exported line already.
            "fit_parts": mode != "grid" and self.parts_btn.isChecked(),
            "fits": [],
            # The trend plots the fit's own output, so it is off whenever
            # the fit is -- the enable rule greys it out, and this makes the
            # record agree rather than trusting a tick left behind.
            "trended": (
                mode != "grid"
                and self.fit_btn.isChecked()
                and self.trend_btn.isChecked()
            ),
            "trend_quantity": self.trend_combo.currentText(),
            # Read off the widget with the rest of them so that the axis
            # the header names cannot drift from the axis that was drawn.
            "trend_against": self.trend_x_combo.currentText(),
            "trend": [],
            "reduction": reduce_key or None,
            "reports": reports,
            "view": self.axis_label.text(),
        }

        # A colour bar owns its own axes, which ax.clear() does not touch.
        for bar in self._colorbars:
            bar.remove()
        self._colorbars = []
        # A heading over several maps belongs to the figure, so neither
        # ax.clear() nor the next draw takes it away on its own.
        self.figure.suptitle("")
        # Maps go in a row, stacked curves in a column; anything else is the
        # single plot the viewer normally shows.
        if mode == "grid":
            wanted, across = len(grids), True
        elif reducing:
            wanted, across = len(CONTRASTS), False
        else:
            wanted, across = (len(y_fields) if stacked else 1), False
        if self._set_panels(wanted, across):
            # Brand-new axes: whatever was zoomed to belonged to the old ones.
            prev_xlim = prev_ylim = None
        for (main, *_twins), default in zip(
            self._panels, self._default_format_coord
        ):
            # clear() resets the limits to 0..1 before the scale, so on a log
            # axis it warns about the zero; _apply_log_scales puts it back.
            main.set_xscale("linear")
            main.set_yscale("linear")
            main.clear()
            main.format_coord = default
        # Every plot and twin shares one X axis. matplotlib unions dataLim
        # across every axes in that shared group when autoscaling --
        # regardless of each one's own autoscale-on flag -- and clear() does
        # NOT reset dataLim (it's left stale until new data replaces it), so
        # a twin's last (e.g. derivative-off, file-A) data silently
        # polluted self.ax's autoscaled range for the next file. Forcing it
        # back to an empty bbox is what actually excludes it from that
        # union; the twins only ever get their X range explicitly afterward.
        for twin in self._twins:
            twin.set_yscale("linear")
            twin.clear()
            # clear() puts the Y label back on the left, where it lands on top
            # of self.ax's own; a twin's belongs with its ticks on the right.
            twin.yaxis.set_label_position("right")
            twin.yaxis.set_ticks_position("right")
            twin.dataLim = Bbox.null()
            twin.set_autoscalex_on(False)
        # The X and Y ticks are what the reduction does not use, so while it
        # is running an empty one is no reason to refuse to draw.
        if not paths or (not reducing and (not x_field or not y_fields)):
            self.ax.set_title(
                "Select file(s), an X field and at least one Y field."
            )
            for twin in self._twins:
                twin.set_visible(False)
            self.canvas.draw_idle()
            self.stats_table.setRowCount(0)
            # The headings would otherwise survive from the previous draw,
            # leaving thirteen of them stranded over an empty table.
            self._set_stats_columns(False, False)
            self._size_stats_table(0)
            # Neither of these two paths reaches _draw_trend, so the panel
            # would keep the previous selection's trend beside a plot that
            # no longer has anything to do with it.
            self.trend_widget.setVisible(False)
            return

        if grids:
            self._stash_plot(record)
            self.trend_widget.setVisible(False)
            # Dichro grids carry XAS and XMCD, which are already worked out
            # from the ticked detector/monitor pair, so dividing them again
            # in the colour-bar label would misrepresent what the colours
            # mean. The regular grids still name their ratio.
            self._plot_grids(
                paths,
                grid_paths,
                grids,
                "" if drawing_dichro_grid else monitor_field,
                False if drawing_dichro_grid else log_norm,
                stream,
                prev_xlim,
                prev_ylim,
                heading=series_heading,
            )
            return

        def scale_label(names: list[str], scans: list[str] = ()) -> str:
            # Each field wrapped in its own log rather than one log over the
            # joined list: "log(gI0 / a, b)" parses as a ratio against two
            # things at once, which is not what either curve is.
            # log_norm already implies a monitor -- it is only ever set
            # where one is ticked -- so it need not ask again.
            text = (
                ", ".join(f"log({monitor_field} / {name})" for name in names)
                if log_norm
                else ", ".join(names)
            )
            if normalize and text and not log_norm:
                text += f" / {monitor_field}"
            # Both scales can hold the same field, whole scans being what is
            # split; then the field name alone names neither of them.
            if text and scans:
                text += f" ({', '.join(scans)})"
            return text

        def side(
            own: list[dict], on_right: bool
        ) -> tuple[list[str], list[str]]:
            """The fields, and the scans, drawn on one plot's one scale.

            Taken from the curves actually drawn rather than by subtracting
            the right-hand fields from the ticked ones: with a scan on each
            scale that arithmetic puts the same field on both, which says
            nothing about either.
            """
            fields: list[str] = []
            scans: list[str] = []
            for curve in own:
                if curve["on_right"] is not on_right:
                    continue
                if curve["y_field"] not in fields:
                    fields.append(curve["y_field"])
                tag = tags.get(curve["path"], "")
                # Only worth naming when the scans were split by hand;
                # otherwise every scan is on the left and listing them all
                # would push the field name off the plot.
                if right_scans and tag and tag not in scans:
                    scans.append(tag)
            return fields, scans

        show_derivative = self.derivative_btn.isChecked()
        # The record's flag rather than the button's, so that the columns,
        # the drawn models and the header lines cannot disagree about
        # whether the fit ran. Counted as we go: a fit that the gate turns
        # down leaves a blank row, which is right but looks exactly like a
        # button that did nothing, so the tally below says which it was.
        fitting = record["fitted"]
        fit_shape = record["fit_shape"]
        multi = record["multi"]
        peak_count = record["peak_count"]
        fit_parts = record["fit_parts"]
        fitted = eligible = 0
        stats_rows: list[tuple[str, dict[str, float | None]]] = []
        for curve in curves:
            main, right, derivative = self._panels[curve["panel"]]
            axis = right if curve["on_right"] else main
            axis.plot(
                curve["x"],
                curve["y"],
                marker="o",
                markersize=3,
                linewidth=1,
                label=curve["legend"],
                color=curve["color"],
            )
            if curve.get("yerr") is not None:
                axis.errorbar(
                    curve["x"],
                    curve["y"],
                    yerr=curve["yerr"],
                    fmt="none",
                    ecolor=curve["color"],
                    elinewidth=0.8,
                )
            # Differentiated here rather than where the dashed line is drawn
            # further down, so that the gradient is taken once for all its
            # uses -- the dashed line, the statistics row, and now the fit --
            # and the derivative's statistics can sit directly under those of
            # the curve they came from. np.gradient needs two points to
            # difference, and a curve of one is left without a derivative;
            # it raises IndexError rather than returning empty if asked.
            curve["dy_dx"] = None
            d_stats = None
            if show_derivative and curve["x"].size >= 2:
                with np.errstate(divide="ignore", invalid="ignore"):
                    curve["dy_dx"] = np.gradient(curve["y"], curve["x"])
                # Worth a row of its own: on an absorption edge the derivative
                # is the peak, so its maximum is where the curve climbs most
                # steeply -- the edge position -- and its FWHM the edge's width.
                d_stats = curve_stats(curve["x"], curve["dy_dx"])
            stats = curve_stats(curve["x"], curve["y"])
            curve["fit"] = None
            if fitting:
                # Showing dY/dX moves the fit onto it rather than adding a
                # second one, so the curve's own row blanks and its model
                # line goes. That is the point of the pairing: a knife edge
                # or an absorption edge is a step, which holds no peak and
                # is declined, while its derivative is the beam profile or
                # the edge -- scans 101-106 fit at R2 0.99 on the derivative
                # and not at all on the curve. The converse is the trap: the
                # derivative of a peak is a lobe up then a lobe down, so the
                # fit takes one lobe, reports a displaced centre, and flips
                # the height's sign between identical repeats (scans 32-38,
                # R2 0.52 to 0.71). R2 is what tells the two apart.
                target = curve["dy_dx"] if show_derivative else curve["y"]
                into = d_stats if show_derivative else stats
                if target is not None:
                    eligible += 1
                    # The crossing width seeds the fitted one: it has just
                    # been worked out for this same data, and a seed near
                    # the answer is what keeps a five-parameter fit out of
                    # the wrong basin. Both come from `into`, so the seed
                    # always describes whatever is being fitted.
                    #
                    # "Multi" seeds itself instead, from find_peaks over
                    # both signs, and so takes no width from here: one
                    # crossing width describes one peak, and which of
                    # several it would describe is not a question with an
                    # answer. Nothing else about the pairing changes, so
                    # Multi and dY/dX compose -- which is the whole of the
                    # derivative-of-a-peak case the trap above describes.
                    into.update(
                        peak_fit_multi(
                            curve["x"], target, fit_shape, peak_count
                        )
                        if multi
                        else peak_fit(
                            curve["x"], target, fit_shape, into["fwhm"]
                        )
                    )
                    curve["fit"] = into
                    good = np.isfinite(curve["x"]) & np.isfinite(target)
                    model = None
                    # A Multi fit leaves fit_center blank on the parent --
                    # its numbers are on the component rows -- so the guard
                    # asks for either, and peak_model draws whichever it
                    # was given.
                    if into["fit_center"] is not None or into.get("fit_peaks"):
                        span = curve["x"][good]
                        grid = np.linspace(
                            span.min(), span.max(), PEAK_FIT_PLOT_POINTS
                        )
                        model = peak_model(grid, fit_shape, into)
                    if model is not None:
                        fitted += 1
                        # Onto whichever axis carries the data it describes:
                        # the derivative's own twin when that is what was
                        # fitted, otherwise the parent curve's axis, the
                        # expression repeated from the plot above rather
                        # than hoisted. The rule being kept is that a fit
                        # line never exists on an axis carrying no data
                        # line -- the fallback further down that gives
                        # self.ax the curves' own X range is guarded on
                        # self.ax having no lines, and only that rule keeps
                        # it correct. The twin obeys it too: the dashed
                        # derivative is drawn on it further down, before
                        # the fallback is reached. Put these on self.ax to
                        # share one scale, or on an overlay axis of their
                        # own, and that fallback quietly stops firing.
                        #
                        # Evaluated between the data's own ends, never past
                        # them, because the plots share an X axis. Solid,
                        # against the derivative's dashes, so the two read
                        # apart in one colour. The label is underscored so
                        # matplotlib leaves it out of the legend: seven
                        # curves would otherwise read as fourteen entries,
                        # each colour twice.
                        (derivative if show_derivative else axis).plot(
                            grid,
                            model,
                            linewidth=1,
                            color=curve["color"],
                            label=(
                                f"_fit {curve['d_legend']}"
                                if show_derivative
                                else f"_fit {curve['legend']}"
                            ),
                        )
                        # The same line, taken apart, on the same axis and
                        # in the same colour: background dash-dot and the
                        # components dotted, against the model's solid and
                        # the derivative's dashes, so four kinds of line in
                        # one colour still read apart. Underscored for the
                        # reason the model is, and more so -- at three
                        # peaks this is four more lines a curve, which
                        # would be twenty-eight legend entries for the
                        # seven curves the model alone makes fourteen of.
                        if fit_parts:
                            for index, part in enumerate(
                                peak_parts(grid, fit_shape, into)
                            ):
                                (derivative if show_derivative else axis).plot(
                                    grid,
                                    part,
                                    linewidth=1,
                                    color=curve["color"],
                                    linestyle="-." if index == 0 else ":",
                                    label="_fit part",
                                )
            stats_rows.append((curve["stat"], stats))
            if d_stats is not None:
                stats_rows.append((curve["d_stat"], d_stats))
            # One row a component, indented under whichever row was fitted
            # -- the derivative's when dY/dX is on, since that is what was
            # fitted -- and so appended last. Each carries the numbers the
            # parent's five fit cells left blank, and nothing else: a
            # component of a fit has no curve, so no maximum and no
            # trapezoid. They are ordinary (label, dict) pairs, which is
            # why the table below needs no change to show them.
            components = (curve["fit"] or {}).get("fit_peaks") or []
            for index, component in enumerate(components, start=1):
                stats_rows.append(
                    (
                        f"{STATS_PEAK_INDENT}peak {index} of {len(components)}",
                        component,
                    )
                )

        # Only the bottom plot of a stack carries the X label; sharex hides
        # the tick labels of the ones above it.
        self._panels[-1][0].set_xlabel(x_label)
        for index, (main, right, derivative) in enumerate(self._panels):
            own = [curve for curve in curves if curve["panel"] == index]
            left_fields, left_scans = side(own, False)
            if reducing:
                key = CONTRASTS[index]
                # Which channel the panel came off, where every unit on
                # screen is a lock-in one. Two of the four are then the raw
                # lock-in difference and two an absorption, so reading one
                # against the other by eye would be comparing nothing -- the
                # label says so rather than leaving it to be worked out.
                source = (
                    f" ({CONTRAST_SOURCES[reduced_mode][key]})"
                    if reduced_mode
                    else ""
                )
                main.set_ylabel(CONTRAST_LABELS[key] + source)
                # In the corner rather than under the label: four stacked
                # panels have no width to spare, and what the panel means is
                # wanted beside the curve rather than out in the margin.
                main.text(
                    0.99,
                    0.95,
                    CONTRAST_NOTES[key],
                    transform=main.transAxes,
                    ha="right",
                    va="top",
                    fontsize=7,
                    color="0.45",
                )
                # Headroom, so the autoscaled curve stays clear of that note.
                main.set_ymargin(0.18)
                if key != "xas":
                    # A difference is read against zero, which is off the
                    # bottom of a panel autoscaled to a small signal.
                    main.axhline(0.0, linewidth=0.8, color="0.6", zorder=0)
            else:
                main.set_ylabel(
                    scale_label(
                        [y_fields[index]] if stacked else left_fields,
                        left_scans,
                    )
                )
            main.grid(True, alpha=0.3)
            # clear() gives every plot its tick labels back; in a stack only
            # the bottom one, which carries the shared X axis, should have them.
            main.label_outer()
            # Resolve each plot's autoscaled view now instead of leaving it to
            # the deferred draw-time autoscale: the twins share the X axis and,
            # left to their own autoscale-on-draw, can win the shared-axis
            # update with their own (possibly stale/empty) data limits -- that
            # was the cause of the X range getting stuck on the derivative's
            # old range after toggling dY/dX off and then selecting a new file.
            main.relim()

            right_colors = [
                curve["color"] for curve in own if curve["on_right"]
            ]
            right.set_visible(bool(right_colors))
            if right_colors:
                right_names, right_tags_here = side(own, True)
                right.set_ylabel(scale_label(right_names, right_tags_here))
                # Resolve its range now rather than leaving it to the draw:
                # tight_layout below measures the tick labels, and a scale
                # still showing 0..1 would have the real ones laid out against
                # a margin sized for the placeholders.
                right.autoscale_view()
                # With a single curve over there, colouring the axis to match
                # says which of the two scales it is read against. clear() has
                # already put these back to the defaults for any other case.
                if len(right_colors) == 1:
                    right.yaxis.label.set_color(right_colors[0])
                    right.tick_params(axis="y", colors=right_colors[0])

            derivative.set_visible(show_derivative)
            if show_derivative:
                for curve in own:
                    dy_dx = curve["dy_dx"]
                    if dy_dx is None:
                        continue
                    x = curve["x"]
                    finite = np.isfinite(dy_dx)
                    derivative.plot(
                        x[finite],
                        dy_dx[finite],
                        linestyle="--",
                        linewidth=1,
                        color=curve["color"],
                        label=curve["d_legend"],
                    )
                derivative.set_ylabel(f"d/d{x_label}")
            # Both twins put their spine at the right edge, so the
            # derivative's steps outward to clear the stream's own axis when
            # both are shown -- by enough for that axis's tick labels and its
            # own ylabel.
            derivative.spines["right"].set_position(
                ("outward", 60 if show_derivative and right_colors else 0)
            )

        # Autoscale only once every plot's limits have been recomputed: they
        # share the X axis, so each one's range is the union over all of them.
        for main, *_twins in self._panels:
            main.autoscale_view()
        if not self.ax.lines and not self.ax2.lines and curves:
            # The left-hand field is ticked but no selected file records it,
            # so self.ax -- which owns the shared X axis -- has nothing to
            # scale itself by. Give it the range the other curves cover. The
            # right-hand scale is asked too: it shares the X axis and so can
            # supply the range itself, and curves live there now by choice
            # rather than only when a stream nominates the field.
            spans = [curve["x"][np.isfinite(curve["x"])] for curve in curves]
            spans = [span for span in spans if span.size]
            if spans:
                low = min(span.min() for span in spans)
                high = max(span.max() for span in spans)
                pad = 0.05 * (high - low) if high > low else 0.5
                # auto=None leaves the autoscale flag alone. Turning it off --
                # which is what set_xlim does by default -- would have the next
                # redraw read this fallback back as a user zoom and keep it.
                self.ax.set_xlim(low - pad, high + pad, auto=None)

        # One legend, on the top plot. Stacked, each curve's colour means the
        # same thing on every plot, so that one legend reads them all.
        top, *top_twins = self._panels[0]
        handles, labels = top.get_legend_handles_labels()
        for twin in top_twins:
            if twin.get_visible():
                extra_handles, extra_labels = twin.get_legend_handles_labels()
                handles, labels = handles + extra_handles, labels + extra_labels
        # The twins are made after the main plot and so are drawn over it,
        # legend and all. That went unnoticed while the right-hand scale
        # carried a small XMCD trace; a whole scan over there is a curve
        # across the whole frame and would run straight through the box. The
        # transparent patch is what keeps lifting the main plot from hiding
        # the twins' own curves behind its background.
        top.set_zorder(max(twin.get_zorder() for twin in top_twins) + 1)
        top.patch.set_visible(False)
        if handles:
            top.legend(handles, labels, fontsize=8, loc="best")
        self._apply_log_scales()
        if prev_xlim is not None:
            self.ax.set_xlim(prev_xlim)
        if prev_ylim is not None:
            self.ax.set_ylim(prev_ylim)

        # The twins' X autoscale is off (set above); give them self.ax's final
        # range explicitly. Only their Y axes -- the right-hand field's scale
        # and the derivative's -- stay autoscaled. emit=False keeps this from
        # propagating back over the shared X axis to self.ax, which would
        # clear self.ax's autoscale-X flag on every redraw -- the flag is how
        # the next redraw tells a real user zoom from a plain autoscaled view.
        for twin in self._twins:
            twin.set_xlim(self.ax.get_xlim(), emit=False)

        if reducing and not curves:
            # Four labelled but empty panels read as a scan with nothing in
            # it. Say on the plot that it was the reduction and not the scan
            # that came up empty; the status bar says which of the reasons.
            self.ax.set_title(
                "Nothing reduced from this selection -- see the status bar.",
                fontsize=9,
            )

        # The gate turns down a fit that does not describe a peak, which
        # leaves a blank row -- correct, and indistinguishable from a button
        # that did nothing, the same trap the despike and averaging notes
        # above are there to avoid. So the tally is said out loud whenever
        # some curve went unfitted, and -- whatever the count -- whenever
        # dY/dX moved the fit off the curves. The status bar only changes
        # when there is a note to show, so on the knife-edge scans (101-127,
        # a step on bI1 whose derivative is the beam profile) ticking dY/dX
        # turns ten refusals into ten good fits with nothing left to say,
        # and the refusal from the press before would still be sitting
        # there calling them unfitted.
        missed = eligible - fitted
        # "Multi" joins the two reasons a tally is worth printing even when
        # nothing failed: several rows have just appeared under one curve,
        # and the only thing that says how many were asked for -- as against
        # how many the data happened to hold -- is this line.
        if fitting and (missed or show_derivative or multi):
            # Named for what was actually fitted: with dY/dX shown the fit
            # is on the derivatives, and "curves" would point the reader at
            # the rows that are blank by design rather than by failure.
            what = "derivatives" if show_derivative else "curves"
            # The count goes in beside the shape, because "3 of 4" says
            # nothing about how many components each of the three has and
            # the rows below are about to show several apiece.
            how = f"{fit_shape}, {peak_count} peaks" if multi else fit_shape
            notes.append(
                f"Fitted {fitted} of {eligible} {what} ({how})"
                + (f"  -  {missed} gave no usable peak." if missed else ".")
            )

        record["trend"] = self._draw_trend(
            curves,
            record["trended"],
            record["trend_quantity"],
            show_derivative,
            notes,
            peak_count if multi else 0,
            record["trend_against"],
        )

        self.figure.tight_layout()
        self.canvas.draw_idle()

        if reducing:
            self.status.showMessage(
                self._contrast_message(
                    reports, detector_channel, monitor_channel
                )
            )
        elif notes:
            self.status.showMessage("   ".join(notes))
        # The record's flag rather than the button's own, so that the two
        # columns and the header lines can never disagree about whether the
        # integral ran.
        integrating = record["integrated"]
        self._update_stats_table(
            stats_rows,
            # Everything one curve can put in the table: its own row, the
            # derivative's when that is shown, and a row a component under
            # "Multi". Counted from the settings rather than from the rows
            # so that the height does not jump about as fits are declined.
            (2 if show_derivative else 1) + (peak_count if multi else 0),
            integrating,
            fitting,
            # The shape's own property and not the fit's: the column is
            # offered wherever a mixing could have been measured, and
            # stands blank on the rows where it was not. Tying it to the
            # answers instead would make the table grow and shrink a
            # column as scans are clicked through.
            fit_shape in PEAK_MIX,
        )
        # Taken off the rows the table was just given rather than integrated
        # a second time, so the file cannot disagree with the screen. The
        # derivative rows come along, which is wanted: over a whole curve
        # the integral of dY/dX is the rise from end to end, i.e. the edge
        # jump.
        if integrating:
            record["areas"] = [
                (label, stats["area"], stats["net_area"])
                for label, stats in stats_rows
            ]
        # The same again for the fits, with one difference: only the rows
        # that were offered to peak_fit at all. Exactly one of each pair is,
        # since showing dY/dX moves the fit onto the derivative rather than
        # adding a second one -- so the other row carries none of these keys,
        # and writing it out as a line of "(none)" would say "tried and
        # failed" about data that was never tried. Key presence is the only
        # discriminator the rows carry.
        if fitting:
            # Under "Multi" the line a reader wants is the component's, and
            # the parent carries none of those numbers -- writing it would
            # put "(none)" against a fit that succeeded. So a row holding
            # fit_peaks is stepped over and its name kept, to go in front of
            # the indented rows that follow it. A Multi fit the gate turned
            # down holds no fit_peaks and is written out as the blank line
            # it is, exactly as a declined single fit always has been.
            record["fits"] = []
            parent = ""
            for label, stats in stats_rows:
                child = label.startswith(STATS_PEAK_INDENT)
                if not child:
                    parent = label
                if "fit_center" not in stats or stats.get("fit_peaks"):
                    continue
                record["fits"].append(
                    (
                        f"{parent} {label.strip()}" if child else label,
                        stats.get("fit_center"),
                        stats.get("fit_fwhm"),
                        # Beside the width, as in the table: the two
                        # together are the shape, and _export_header
                        # leaves the line out where there is no mixing.
                        stats.get("fit_eta"),
                        stats.get("fit_height"),
                        stats.get("fit_area"),
                        stats.get("fit_r2"),
                        stats.get("fit_slope"),
                        stats.get("fit_offset"),
                        # The uncertainties last, in the order of the
                        # values they belong to.
                        stats.get("fit_center_err"),
                        stats.get("fit_fwhm_err"),
                        stats.get("fit_eta_err"),
                        stats.get("fit_height_err"),
                        stats.get("fit_area_err"),
                    )
                )
        # Last, so that the curves carry the derivatives the loop above put on
        # them: Export writes a dy column beside every y while they are shown.
        record["curves"] = curves
        self._stash_plot(record)

    def _plot_grids(
        self,
        paths,
        grid_paths,
        grids,
        monitor_field,
        log_norm,
        stream,
        prev_xlim,
        prev_ylim,
        heading: str = "",
    ):
        """Draw each ticked field's raster as a colour map, side by side.

        Every map keeps its own colour scale and bar. A dichro mesh scan's
        XMCD is a fraction of a percent of the XAS beside it, and on one
        shared scale it would be a flat wash of the middle colour.

        *grid_paths* are the selected scans the maps were merged from -- see
        :func:`merge_grids` -- and *paths* all those selected, so the heading
        can say which went in, how many cells more than one of them measured,
        and how many were left out for being over other motors.

        *stream* is wanted because the colour map each panel is drawn in
        depends on what the stream says about its field -- the grid dicts
        carry the data and not its name, so the panel loop's own field name is
        the only identity there is.

        *heading* replaces the file names and grid size at the top: a
        Plot 2D series names its scans and parameter instead, and its cells
        are rows of scans rather than a raster of one.

        *monitor_field* and *log_norm* name the normalization the cells were
        already given by :func:`read_grid`; nothing is divided here. They are
        passed only so that the title, the colour bar and the pointer readout
        say which of the two forms the numbers under them are in.
        """
        for twin in self._twins:
            twin.set_visible(False)
        first = grids[0][1]
        names = [path.name for path in grid_paths]
        if len(names) > 3:
            names = [names[0], f"{len(names) - 1} more"]
        named = heading or (
            f"{' + '.join(names)}  —  "
            f"{len(first['x'])} x {len(first['y'])} grid"
        )
        notes = []
        if first.get("averaged"):
            notes.append(
                f"[{first['averaged']} cell(s) averaged over "
                f"{first['scans']} scans]"
            )
        left_out = len(paths) - len(grid_paths)
        if left_out:
            # Two rasters over different motors cannot share one pair of
            # axes, nor can a scan that is not a raster join one.
            notes.append(f"({left_out} selected scan(s) not on this map)")
        missing = int(np.count_nonzero(~np.isfinite(first["z"])))
        if missing:
            notes.append(f"[{missing} point(s) not measured]")
        heading = "   ".join([named, *notes])
        # One map labels itself; several need the heading above them all so
        # that each can say which field it is.
        if len(grids) > 1:
            self.figure.suptitle(heading, fontsize=9)
        # A single map is titled on its own axes, which are narrower than the
        # figure by the width of the colour bar, so one long line runs out from
        # over the plot and into the bar's power-of-ten header. The notes go on
        # a second line instead. The suptitle above has the full width.
        axes_heading = "\n".join([named, "   ".join(notes)]) if notes else named

        clip = self.clip_spin.value() if self.clip_btn.isChecked() else None
        meshes = []
        stats_rows = []
        for (main, *_twins), (value_field, grid) in zip(self._panels, grids):
            if not monitor_field:
                label = value_field
            elif log_norm:
                label = f"log({monitor_field} / {value_field})"
            else:
                label = f"{value_field} / {monitor_field}"
            x_edges, y_edges = axis_edges(grid["x"]), axis_edges(grid["y"])
            # Each map's scale is worked out from its own cells, so clipping
            # one spiky map does not touch the well-behaved one beside it.
            low, high, extend = (
                clipped_limits(grid["z"], clip)
                if clip is not None
                else (None, None, "neither")
            )
            cmap = self._map_colormap(value_field, stream)
            if self.center_btn.isChecked() and cmap in DIVERGING_COLOR_MAPS:
                low, high = centered_limits(grid["z"], low, high)
                # The widened scale cuts off less than the clipped one did,
                # so the arrows have to be asked again rather than carried.
                extend = scale_extend(grid["z"], low, high)
            meshes.append(
                (
                    main,
                    label,
                    extend,
                    main.pcolormesh(
                        x_edges,
                        y_edges,
                        grid["z"],
                        shading="flat",
                        vmin=low,
                        vmax=high,
                        cmap=cmap,
                    ),
                )
            )
            main.set_xlabel(grid["x_name"])
            main.set_ylabel(grid["y_name"])
            main.set_title(
                label if len(grids) > 1 else axes_heading, fontsize=9
            )
            main.grid(False)
            # Side by side the maps share both axes, so only the leftmost
            # needs its Y ticks and label.
            main.label_outer()

            # Autoscale cannot be relied on here: pcolormesh adds a
            # *collection*, which relim() does not look at, and the twin axes
            # sharing this X suppresses the draw-time rescale -- between them
            # the X range was left at the empty default while Y came out
            # right. Set both ends from the cell edges instead.
            main.set_xlim(x_edges[0], x_edges[-1])
            main.set_ylim(y_edges[0], y_edges[-1])

            # Report the value under the pointer too. The stock readout gives
            # only x and y (and, because of the twin axes, a second bare
            # coordinate pair), so replace it outright rather than append.
            def format_coord(
                x, y, grid=grid, label=label, x_edges=x_edges, y_edges=y_edges
            ):
                parts = [
                    f"{grid['x_name']}={x:.6g}",
                    f"{grid['y_name']}={y:.6g}",
                ]
                column = int(np.searchsorted(x_edges, x) - 1)
                row = int(np.searchsorted(y_edges, y) - 1)
                if 0 <= column < len(grid["x"]) and 0 <= row < len(grid["y"]):
                    value = grid["z"][row, column]
                    parts.append(
                        f"{label}="
                        + (
                            "no data"
                            if not np.isfinite(value)
                            else f"{value:.6g}"
                        )
                    )
                return "   ".join(parts)

            main.format_coord = format_coord
            stats_rows.append((label, grid_stats(grid)))

        self._apply_log_scales()
        if prev_xlim is not None:
            self.ax.set_xlim(prev_xlim)
        if prev_ylim is not None:
            self.ax.set_ylim(prev_ylim)
        self.ax2.set_xlim(self.ax.get_xlim(), emit=False)

        # Lay the axes out *before* adding the colour bars. tight_layout()
        # afterwards gives each bar's strip back to its plot and the bars end
        # up drawn on top of the maps. The rect leaves room for the heading,
        # which tight_layout() does not account for by itself.
        self.figure.tight_layout(
            rect=(0, 0, 1, 0.94) if len(grids) > 1 else (0, 0, 1, 1)
        )
        for main, label, extend, mesh in meshes:
            bar = self.figure.colorbar(mesh, ax=main, extend=extend)
            # XMCD runs to a few thousandths, and spelled out in full those
            # tick labels are wider than the bar's whole strip -- they ran off
            # the edge of the figure. A shared power above the bar keeps them
            # to a couple of characters. Ordinary ranges are untouched.
            compact = ScalarFormatter(useMathText=True)
            compact.set_powerlimits((-3, 4))
            bar.ax.yaxis.set_major_formatter(compact)
            # A single map is headed by the file, so its bar says which field
            # the colours are. Side by side each map is already titled with
            # its own, and a second copy on every bar only runs into the map
            # to its right.
            if len(grids) == 1:
                bar.set_label(label)
            self._colorbars.append(bar)
        self.canvas.draw_idle()

        def at(point):
            return "" if point is None else f"{point[0]:.6g}, {point[1]:.6g}"

        # A raster has no axis to integrate along, nor one to fit a peak
        # along, so both sets of extra columns are put away here whatever
        # the buttons say -- they are dead on a map in any case.
        self._set_stats_columns(False, False)
        self.stats_table.setRowCount(len(stats_rows))
        for row, (label, stats) in enumerate(stats_rows):
            values = [
                label,
                "" if stats["max_z"] is None else f"{stats['max_z']:.6g}",
                at(stats["max_at"]),
                "" if stats["min_z"] is None else f"{stats['min_z']:.6g}",
                at(stats["min_at"]),
                "",
                "",
            ]
            for column, text in enumerate(values):
                self.stats_table.setItem(
                    row, column, QtWidgets.QTableWidgetItem(text)
                )
        self.stats_table.resizeColumnsToContents()
        self._size_stats_table(len(stats_rows))

    def _size_stats_table(self, rows: int, per_curve: int = 1):
        """Size the statistics table for *rows*, *per_curve* of them to a curve.

        Two limits, whichever is the lower. ``STATS_TABLE_CURVES`` curves'
        worth is as much of the window as the table may ever take -- and with
        dY/dX shown a curve is *per_curve* rows, so the budget grows with it
        rather than halving how many curves fit. Below that the table is only
        as tall as what it is actually holding, so a one-curve scan, or
        turning the derivative back off, hands the space to the plot.
        """
        header = self.stats_table.horizontalHeader().height()
        row_height = self.stats_table.verticalHeader().defaultSectionSize()
        shown = min(rows, STATS_TABLE_CURVES * per_curve)
        # The columns are sized to their contents and the curve labels run
        # long, so past about nine columns a horizontal scrollbar appears --
        # and it takes its height from inside the viewport, which is most of
        # one of the three rows this is trying to show. Counted rather than
        # left to clip the bottom row to a sliver.
        scrollbar = self.stats_table.horizontalScrollBar()
        overflow = scrollbar.sizeHint().height() if scrollbar.isVisible() else 0
        self.stats_table.setMaximumHeight(
            header
            + shown * row_height
            + overflow
            + 2 * self.stats_table.frameWidth()
        )

    def _set_stats_columns(
        self, areas: bool, fits: bool = False, mixed: bool = False
    ):
        """Show the area and fit columns, or put the table back to seven.

        Called by every fill path -- the curves below, the maps above, and
        the bail-out that empties the table -- because they write their
        rows separately, and a column count changed in one and not the
        other puts every cell under the wrong heading rather than failing
        outright.

        Areas first, then fits, and the rows must be built in that same
        order. Both can be on at once, which is where getting it wrong
        would show.
        """
        headings = (
            STATS_COLUMNS
            + (STATS_AREA_COLUMNS if areas else [])
            + (fit_columns(mixed) if fits else [])
        )
        if self.stats_table.columnCount() != len(headings):
            self.stats_table.setColumnCount(len(headings))
        self.stats_table.setHorizontalHeaderLabels(headings)

    def _update_stats_table(
        self,
        rows: list[tuple[str, dict[str, float | None]]],
        per_curve: int = 1,
        areas: bool = False,
        fits: bool = False,
        mixed: bool = False,
    ):
        def fmt(value: float | None) -> str:
            return "" if value is None else f"{value:.6g}"

        # A fitted value and its uncertainty in one cell, "0.0447 ± 0.0003":
        # five more columns would push the table past the width at which
        # its scrollbar eats a row (see _size_stats_table), and a number is
        # read with its error or not at all. The value alone where lmfit
        # gave no error.
        def fit_fmt(stats: dict, key: str) -> str:
            err = stats.get(key + "_err")
            text = fmt(stats.get(key))
            return f"{text} ± {err:.2g}" if text and err is not None else text

        self._set_stats_columns(areas, fits, mixed)
        self.stats_table.setRowCount(len(rows))
        for row, (label, stats) in enumerate(rows):
            values = [
                label,
                fmt(stats["max_y"]),
                fmt(stats["max_x"]),
                fmt(stats["min_y"]),
                fmt(stats["min_x"]),
                fmt(stats["center"]),
                fmt(stats["fwhm"]),
            ]
            if areas:
                values += [fmt(stats["area"]), fmt(stats["net_area"])]
            if fits:
                # .get, not subscripting: a dY/dX row never went through
                # peak_fit and genuinely has none of these keys, so [] would
                # raise on the first scan with the derivative shown. A blank
                # cell is the right answer for such a row in any case.
                values += [
                    fit_fmt(stats, "fit_center"),
                    fit_fmt(stats, "fit_fwhm"),
                ]
                # In the order fit_columns puts the headings, which is
                # why both of them ask it rather than agreeing by hand.
                if mixed:
                    values.append(fit_fmt(stats, "fit_eta"))
                values += [
                    fit_fmt(stats, "fit_height"),
                    fit_fmt(stats, "fit_area"),
                    fmt(stats.get("fit_r2")),
                ]
            for col, text in enumerate(values):
                self.stats_table.setItem(
                    row, col, QtWidgets.QTableWidgetItem(text)
                )
        self.stats_table.resizeColumnsToContents()
        self._size_stats_table(len(rows), per_curve)

    # -- Baseline -------------------------------------------------------

    # -- 2D series map ------------------------------------------------------

    def _history(self, key: str) -> list[str]:
        """The remembered entries under *key*, newest first."""
        value = self._settings.value(key, [])
        if isinstance(value, str):  # QSettings hands back a lone entry bare
            value = [value]
        return [str(item) for item in (value or []) if str(item).strip()]

    def _remember(self, combo: QtWidgets.QComboBox, key: str, text: str):
        """Put *text* at the top of *combo* and of the stored history."""
        text = text.strip()
        if not text:
            return
        entries = [text] + [e for e in self._history(key) if e != text]
        entries = entries[:SERIES_HISTORY]
        self._settings.setValue(key, entries)
        combo.blockSignals(True)
        current = combo.currentText()
        combo.clear()
        combo.addItems(entries)
        combo.setEditText(current)
        combo.blockSignals(False)

    def _listed_scans(self) -> dict[int, list[Path]]:
        """Every listed scan by its number."""
        scans: dict[int, list[Path]] = {}
        for row in range(self.file_table.rowCount()):
            item = self.file_table.item(row, 0)
            if item is None:
                continue
            path = Path(item.data(QtCore.Qt.ItemDataRole.UserRole))
            try:
                scans.setdefault(int(scan_number(path)), []).append(path)
            except ValueError:
                continue
        return scans

    def _series_paths(self) -> list[Path]:
        """The files the Scans box names, or the selection when it is empty.

        Raises ValueError, with a message for the status bar, when the box
        cannot be read or names a scan that is not listed.
        """
        text = self.series_combo.currentText().strip()
        selected = self._selected_paths()
        if not text:
            return selected
        numbers = parse_scan_selection(text)
        listed = self._listed_scans()
        prefix = file_prefix(selected[0]) if selected else None
        paths, missing = [], []
        for number in numbers:
            candidates = listed.get(number, [])
            if len(candidates) > 1 and prefix is not None:
                ours = [p for p in candidates if file_prefix(p) == prefix]
                candidates = ours or candidates
            if candidates:
                paths.append(candidates[0])
            else:
                missing.append(number)
        if missing:
            shown = ", ".join(str(n) for n in missing[:8])
            more = f" and {len(missing) - 8} more" if len(missing) > 8 else ""
            raise ValueError(f"Scan(s) {shown}{more} not in this directory.")
        return paths

    def _parameter_candidates(self, paths: list[Path]) -> list[tuple]:
        """What *paths* could be plotted against, best first, remembered.

        ``(name, source)`` pairs from :func:`series_parameters` for the
        stream on show. Kept for the last series and stream asked about, so
        opening the drop-down again, or pressing Plot 2D after it, does not
        read every file a second time.
        """
        stream = self.stream_combo.currentText() or PRIMARY_STREAM
        key = (tuple(str(path) for path in paths), stream)
        cached = getattr(self, "_parameter_cache", None)
        if cached is not None and cached[0] == key:
            return cached[1]
        QtWidgets.QApplication.setOverrideCursor(
            QtCore.Qt.CursorShape.WaitCursor
        )
        try:
            candidates = series_parameters(paths, stream)
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        self._parameter_cache = (key, candidates)
        return candidates

    def _preferred_parameter(self, candidates: list[tuple]) -> str:
        """The one to start on: the last one plotted, if it varies here.

        Failing that the most clearly stepped, and where nothing was stepped
        at all -- repeats of one scan -- the index, 1, 2, 3.
        """
        names = [name for name, _source in candidates]
        for name in self._history("series/parameters"):
            if name in names:
                return name
        return names[0] if names else SERIES_INDEX

    def _suggest_parameters(self):
        """Fill the drop-down with what varies across the chosen scans.

        The fields that were stepped, best first, then -- always, after a
        separator -- the two axes that need no field: the index and the
        scan number.
        """
        try:
            paths = self._series_paths()
        except ValueError as exc:
            self.status.showMessage(str(exc))
            return
        candidates = self._parameter_candidates(paths)
        current = self.parameter_combo.currentText().strip()
        entries = [(name, f"from {source}") for name, source in candidates]
        fixed = [
            (SERIES_INDEX, "1, 2, 3, ... in the order of the Scans box"),
            (SERIES_SCAN_NUMBER, "the scans' own numbers"),
        ]
        combo = self.parameter_combo
        combo.blockSignals(True)
        combo.clear()
        for group in (entries, fixed):
            if group is fixed and entries:
                combo.insertSeparator(combo.count())
            for name, tip in group:
                combo.addItem(name)
                combo.setItemData(
                    combo.count() - 1, tip, QtCore.Qt.ItemDataRole.ToolTipRole
                )
        names = [name for name, _tip in entries + fixed]
        combo.setEditText(
            current
            if current in names
            else self._preferred_parameter(candidates)
        )
        combo.blockSignals(False)
        if len(paths) < 2:
            self.status.showMessage(
                "Choose at least two scans to see what varies across them."
            )
        elif not candidates:
            self.status.showMessage(
                "Nothing in the stream or the baseline was stepped across "
                "these scans; Plot 2D will number the rows 1, 2, 3 (index)."
            )
        else:
            self.status.showMessage(
                f"{len(candidates)} field(s) vary across these "
                f"{len(paths)} scans, most clearly stepped first."
            )

    def _plot_series(self):
        """Show the series the row describes as a map in the main plot."""
        # The listing first: selecting there ends any series, so it has to
        # happen before this one is set up rather than after. Enter in the
        # box both plots and, as an activation, asks for the selection.
        if not self._select_series_scans():
            return
        parameter = self.parameter_combo.currentText().strip()
        try:
            paths = self._series_paths()
        except ValueError as exc:
            self.status.showMessage(str(exc))
            return
        if len(paths) < 2:
            self.status.showMessage(
                "Plot 2D needs at least two scans: type them in the Scans "
                "box or select them in the listing."
            )
            return
        if not self._x_field() or not self._checked_y_fields():
            self.status.showMessage(
                "Plot 2D needs an X field and at least one Y field ticked."
            )
            return
        if not parameter:
            parameter = self._preferred_parameter(
                self._parameter_candidates(paths)
            )
        self.parameter_combo.setEditText(parameter)
        self._series_request = {"paths": paths, "parameter": parameter}
        # A series is a map; the button would otherwise have it drawn as
        # curves straight away if it was last left off for a 1D scan.
        self.grid_btn.blockSignals(True)
        self.grid_btn.setChecked(True)
        self.grid_btn.blockSignals(False)
        self._update_plot()
        if self._series_request is None:
            return  # nothing usable; _update_plot has said why
        self._remember(
            self.series_combo,
            "series/scans",
            self.series_combo.currentText(),
        )
        self._remember(self.parameter_combo, "series/parameters", parameter)

    def _on_listing_clicked(self):
        """A selection made in the listing: plot it, and offer it to Plot 2D.

        Ends a series map, and writes the selected scans into the Scans box
        as ``from, to, step`` triplets, ready to be stacked or edited. Into
        the box only: the history takes what is plotted, so it is written
        when Plot 2D is pressed, not on every click. The parameter is
        cleared, what varied across the last scans being no guide to these;
        it is chosen again when Plot 2D or the drop-down asks.
        """
        self._series_request = None
        if self._syncing_series:
            # The box's own scans: it already names them in the user's
            # words, and its parameter was chosen for them.
            return
        self.parameter_combo.setEditText("")
        numbers = []
        for path in self._selected_paths():
            try:
                numbers.append(int(scan_number(path)))
            except ValueError:
                continue
        self.series_combo.blockSignals(True)
        self.series_combo.setEditText(format_scan_selection(numbers))
        self.series_combo.blockSignals(False)

    def _select_series_scans(self, _text: str = "") -> bool:
        """Select in the listing the scans the Scans box names.

        For a selection picked from the history, so the listing shows what
        is about to be plotted. One selection change rather than a clear
        and a select, which would redraw twice. The box keeps its text as
        written. Returns False, with a message, when the box cannot be read
        or names a scan that is not listed.
        """
        try:
            paths = self._series_paths()
        except ValueError as exc:
            self.status.showMessage(str(exc))
            return False
        if not self.series_combo.currentText().strip():
            return True  # empty means the selection itself
        if {str(p) for p in paths} == {str(p) for p in self._selected_paths()}:
            return True
        wanted = {str(path) for path in paths}
        model = self.file_table.model()
        last_column = self.file_table.columnCount() - 1
        selection = QtCore.QItemSelection()
        first = None
        for row in range(self.file_table.rowCount()):
            item = self.file_table.item(row, 0)
            if item is None:
                continue
            if item.data(QtCore.Qt.ItemDataRole.UserRole) in wanted:
                selection.select(
                    model.index(row, 0), model.index(row, last_column)
                )
                first = item if first is None else first
        self._syncing_series = True
        try:
            self.file_table.selectionModel().select(
                selection,
                QtCore.QItemSelectionModel.SelectionFlag.ClearAndSelect
                | QtCore.QItemSelectionModel.SelectionFlag.Rows,
            )
        finally:
            self._syncing_series = False
        if first is not None:
            self.file_table.scrollToItem(first)
        return True

    def _series_grids(
        self,
        request: dict,
        stream: str,
        x_field: str,
        y_fields: list[str],
        monitor_field: str,
        transmission: bool,
    ) -> tuple[list[tuple[str, dict]], list[Path], str, list]:
        """The request's maps, one per Y field, in :meth:`_plot_grids` form.

        Returns ``(grids, paths used, heading, skipped)``. Cached on the
        request against everything the maps are read from, so the redraws
        that only restyle them -- clipping, colour map, centring -- do not
        open every file of the series again.
        """
        key = (stream, x_field, tuple(y_fields), monitor_field, transmission)
        cached = request.get("cache")
        if cached is not None and cached[0] == key:
            return cached[1]
        paths, parameter = request["paths"], request["parameter"]
        grids, first = [], None
        for field in y_fields:
            series = read_series_map(
                paths,
                field,
                x_field,
                monitor_field=monitor_field,
                stream=stream,
                transmission=transmission,
                parameter=parameter,
            )
            first = first or series
            grid = series_grid(series)
            if grid is not None:
                grids.append((field, grid))
        skipped = first["skipped"] if first else []
        left_out = {name for name, _why in skipped}
        used = [path for path in paths if path.name not in left_out]
        numbers = sorted(int(scan_number(path)) for path in paths)
        heading = (
            f"{file_prefix(paths[0])} {numbers[0]}–{numbers[-1]}, "
            f"{len(paths)} scans against {first['y_name'] if first else ''}"
        )
        if grids:
            rows = len(grids[0][1]["y"])
            heading += f"  —  {rows} rows"
            if first["averaged"]:
                heading += " (repeats averaged)"
        result = (grids, used, heading, skipped)
        request["cache"] = (key, result)
        return result

    def _show_baseline_window(self):
        """Open (or raise) the separate baseline window."""
        if self._baseline_window is None:
            window = QtWidgets.QDialog(self)
            window.setWindowTitle("Baseline (before / after)")
            window.resize(760, 560)
            layout = QtWidgets.QVBoxLayout(window)
            layout.setContentsMargins(6, 6, 6, 6)
            layout.addWidget(self._baseline_panel)
            self._baseline_window = window
        # Show first: _update_baseline() does nothing while the window is
        # hidden, so filling the table before showing it would leave it empty.
        self._baseline_window.show()
        self._baseline_window.raise_()
        self._baseline_window.activateWindow()
        self._refresh_baseline_combo(self._selected_paths())
        self._update_baseline()

    def _update_baseline(self):
        window = getattr(self, "_baseline_window", None)
        if window is None or not window.isVisible():
            return  # nothing on screen to fill in; reading the file can wait
        name = self.baseline_combo.currentText()
        self.baseline_table.setRowCount(0)
        if not name:
            return
        path = next((p for p in self._selected_paths() if p.name == name), None)
        if path is None:
            return
        try:
            baseline = read_baseline(path)
        except OSError as exc:
            self.status.showMessage(f"Could not read baseline of {name}: {exc}")
            return

        self.baseline_table.setSortingEnabled(False)
        self.baseline_table.setRowCount(len(baseline))
        for row, field in enumerate(sorted(baseline)):
            before, after = baseline[field]
            is_scalar = isinstance(before, float) and isinstance(after, float)
            delta = f"{after - before:.6g}" if is_scalar else ""
            values = [
                field,
                f"{before:.6g}" if isinstance(before, float) else str(before),
                f"{after:.6g}" if isinstance(after, float) else str(after),
                delta,
            ]
            for col, text in enumerate(values):
                self.baseline_table.setItem(
                    row, col, QtWidgets.QTableWidgetItem(text)
                )
        self.baseline_table.setSortingEnabled(True)
        self.baseline_table.resizeColumnsToContents()

    # -- Metadata -------------------------------------------------------

    def _show_metadata_window(self):
        """Open (or raise) the separate run-start metadata window."""
        if self._metadata_window is None:
            window = QtWidgets.QDialog(self)
            window.setWindowTitle("Metadata (run start)")
            window.resize(760, 640)
            layout = QtWidgets.QVBoxLayout(window)
            layout.setContentsMargins(6, 6, 6, 6)
            layout.addWidget(self._metadata_panel)
            self._metadata_window = window
        # Show first, for the same reason as the baseline window.
        self._metadata_window.show()
        self._metadata_window.raise_()
        self._metadata_window.activateWindow()
        self._refresh_metadata_combo(self._selected_paths())
        self._update_metadata(force=True)

    def _update_metadata(self, *_, force: bool = False):
        window = getattr(self, "_metadata_window", None)
        if window is None or not window.isVisible():
            return  # nothing on screen to fill in; reading the file can wait
        name = self.metadata_combo.currentText()
        path = next((p for p in self._selected_paths() if p.name == name), None)
        # Selecting more files keeps the one on show, and re-reading it would
        # fold away whatever had been opened in the tree.
        if not force and path is not None and path == self._metadata_path:
            return
        self._metadata_path = path
        self.metadata_tree.clear()
        if path is None:
            return
        try:
            metadata = read_metadata(path)
        # h5py raises KeyError or RuntimeError, not only OSError, on a file
        # still being written; a button press should report it, not crash.
        except (OSError, KeyError, RuntimeError, ValueError) as exc:
            self.status.showMessage(f"Could not read metadata of {name}: {exc}")
            return

        root = self.metadata_tree.invisibleRootItem()
        for key, value in metadata.items():
            self._add_metadata_item(root, key, value)
        self.metadata_tree.resizeColumnToContents(0)
        self._filter_metadata(self.metadata_filter.text())

    def _add_metadata_item(self, parent, key: str, value) -> None:
        """One tree row for *value*, with a child per entry if it has any.

        A list of plain values -- a detector list, a pair of names -- reads
        best on one line, so only lists holding containers are unfolded.
        """
        item = QtWidgets.QTreeWidgetItem(parent, [str(key), ""])
        if isinstance(value, dict):
            for child_key, child in value.items():
                self._add_metadata_item(item, child_key, child)
            item.setText(1, f"{{{len(value)} keys}}")
            return
        if isinstance(value, (list, tuple)):
            if any(isinstance(v, (dict, list, tuple)) for v in value):
                for index, child in enumerate(value):
                    self._add_metadata_item(item, f"[{index}]", child)
                item.setText(1, f"[{len(value)} items]")
                return
            text = "[" + ", ".join(_metadata_text(v) for v in value) + "]"
        else:
            text = _metadata_text(value)
        item.setText(1, text)
        item.setToolTip(1, text)

    def _filter_metadata(self, text: str):
        """Show only the rows whose key or value holds *text*, with their path.

        An empty filter shows everything with only the top level open.
        """
        needle = text.strip().lower()

        def visit(item, inside_match: bool) -> bool:
            # Whatever sits under a matching row stays visible with it, so
            # filtering on "hints" still shows what the hints are.
            own = bool(needle) and (
                needle in item.text(0).lower() or needle in item.text(1).lower()
            )
            below = False
            for index in range(item.childCount()):
                below = visit(item.child(index), inside_match or own) or below
            item.setHidden(bool(needle) and not (own or below or inside_match))
            item.setExpanded(below)
            return own or below

        root = self.metadata_tree.invisibleRootItem()
        for index in range(root.childCount()):
            visit(root.child(index), False)


def main():
    initial_directory = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    app = QtWidgets.QApplication(sys.argv)
    window = HdfViewer(initial_directory)
    window.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
