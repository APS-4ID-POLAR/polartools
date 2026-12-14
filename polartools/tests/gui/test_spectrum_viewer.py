# Copyright (c) 2020, UChicago Argonne, LLC.
# See LICENSE file for details.

import h5py
import numpy as np
import pytest

pytest.importorskip("PyQt6", reason="PyQt6 not installed — skipping GUI tests")

# Three separated lines on a flat background, at these bins.
CENTRES = (700, 740, 780)
SIGMA = 8.0


@pytest.fixture(scope="session")
def qapp():
    from PyQt6.QtWidgets import QApplication

    app = QApplication.instance() or QApplication([])
    yield app


@pytest.fixture
def fitted(qapp, tmp_path):
    """A viewer on a synthetic 4-element cube, fitted with three peaks."""
    from polartools import mca
    from polartools.gui import spectrum_viewer as sv

    bins = np.arange(4096)
    spectrum = 20.0 + sum(
        height * np.exp(-0.5 * ((bins - centre) / SIGMA) ** 2)
        for centre, height in zip(CENTRES, (2000.0, 800.0, 1200.0))
    )
    rng = np.random.default_rng(0)
    path = tmp_path / "scan_0001.h5"
    with h5py.File(path, "w") as f:
        f[mca.SPECTRUM_DATA_PATH] = rng.poisson(
            np.tile(spectrum, (20, 4, 1))
        ).astype("uint16")

    window = sv.SpectrumViewerWindow([str(path)])
    window._ensure_fit_defaults()
    kev = window._bin_to_kev
    window.fit_lo_kev, window.fit_hi_kev = float(kev(640)), float(kev(840))
    fwhm = SIGMA * sv.FWHM_PER_SIGMA * window.gain_spin.value()
    window.fit_peaks = [window._new_peak(float(kev(c)), fwhm) for c in CENTRES]
    window._open_fit_window()
    window._fit_all()
    yield window
    window.fit_window.close()
    window.close()


def test_removed_peak_does_not_shift_use(fitted):
    # Untick the second peak, then remove the first without refitting: the
    # trend must sum the old third peak, not the old second one.
    assert fitted._fit_used() == [0, 1, 2]
    fitted.fit_peaks[1]["use"] = False
    del fitted.fit_peaks[0]
    fitted.fit_window._changed()

    assert fitted._fitted_rows() == [None, 0, 1]
    assert fitted._fit_used_pairs() == [(2, 1)]
    assert fitted._fit_used() == [2]
    assert fitted.fit_dirty
    assert "peak 2 (7.80 keV)" in fitted._fit_description(short=True)
    # The table's row 1 (the old third peak) shows that peak's fitted centre.
    centre = float(fitted.fit_window.table.item(1, 4).text())
    assert centre == pytest.approx(float(fitted._bin_to_kev(780)), abs=1e-3)


def test_added_peak_is_not_summed_until_refit(fitted):
    fitted.fit_peaks.append(fitted._new_peak(7.6, 150.0))
    fitted.fit_window._changed()
    assert fitted._fit_used() == [0, 1, 2]
    assert fitted.fit_window.table.item(3, 4).text() == ""


def test_energy_axis_change_marks_fit_stale(fitted):
    assert not fitted.fit_dirty
    fitted.gain_spin.setValue(fitted.gain_spin.value() + 1.0)
    assert fitted.fit_dirty
    # The header reports the fit's own bins, not the window's new ones.
    assert "bins 640-840" in fitted._fit_description()


def test_unfit_element_is_left_out_of_sum(fitted):
    from polartools.gui import spectrum_viewer as sv

    fitted.fit_results.pop((0, 3))
    fitted.signal_combo.setCurrentIndex(1)
    settings = fitted._trend_settings()
    _x, curves, _label, notes, _used = fitted._trend_curves(
        [0, 1, 2, 3], True, "all", False, settings
    )
    assert any("element(s) 4, left out" in note for note in notes)
    assert np.isfinite(curves[sv.SUM_KEY]).all()


def test_softglue_half_monitor_is_offered_and_means_elements(qapp, tmp_path):
    # Three points of four frames on a parity split, with the softglue's own
    # per-state I0 recorded as a 2-D field in the master.
    import yaml

    from polartools import mca
    from polartools.gui import spectrum_viewer as sv
    from polartools.master_file import STREAMS_PATH

    hist_name = "sgz_vortex_histdma_hist"
    rng = np.random.default_rng(3)
    hist = rng.uniform(1e4, 2e4, size=(3, 2))
    cube = rng.integers(0, 50, size=(12, 2, 64)).astype("uint16")
    (tmp_path / "vortex").mkdir()
    spectrum = tmp_path / "vortex" / "scan_00001.h5"
    with h5py.File(spectrum, "w") as f:
        f[mca.SPECTRUM_DATA_PATH] = cube
        f[f"{mca.NDATTR_PATH}/ArrayCounter"] = np.array([1, 2, 3, 4] * 3)
    with h5py.File(tmp_path / "scan_00001_master.hdf", "w") as f:
        primary = f.require_group(f"{STREAMS_PATH}/primary")
        primary["gI0/value"] = np.full(3, 1e4)
        primary[f"{hist_name}/value"] = hist
        f["entry/instrument/bluesky/metadata/hints"] = yaml.dump(
            {"monitor": "gI0"}
        ).encode()

    window = sv.SpectrumViewerWindow([str(spectrum)])
    try:
        # After the recorded monitors, before the computed ones.
        assert window.monitor_fields[:3] == [
            "gI0",
            hist_name,
            "vortex_total_el1",
        ]
        settings = dict(
            window._trend_settings(),
            normalize=True,
            monitor=hist_name,
            kind="point",
            low=10,
            high=40,
        )
        _x, curves, _label, _notes, _used = window._trend_curves(
            [0, 1], False, "all", False, settings
        )
        roi = cube[:, :, 10:41].sum(axis=2).astype(float).reshape(3, 4, 2)
        plus = roi[:, ::2].sum(axis=1) / hist[:, [0]]
        minus = roi[:, 1::2].sum(axis=1) / hist[:, [1]]
        np.testing.assert_allclose(
            curves[sv.SUM_KEY], ((plus + minus) / 2).mean(axis=1)
        )
        # No single divisor for that Sum, so no mon_ column for it.
        assert window._monitor_trend(False, "all", settings) is None
        assert window._monitor_trend(False, "odd", settings) is not None
        assert "col 0" in window._monitor_label(hist_name)

        # The GUI-only paths with it picked: both panes and the export.
        window.monitor_combo.setCurrentText(hist_name)
        window.normalise_box.setChecked(True)
        window.spectrum_norm_box.setChecked(True)
        window.separate_box.setChecked(False)
        window.plot_roi_btn.setChecked(True)
        for index in range(window.combine_combo.count()):
            window.combine_combo.setCurrentIndex(index)
            window._redraw()
        assert window.ax.get_ylabel().endswith(", mean of elements")
        settings = window._trend_settings()
        assert settings["monitor"] == hist_name
        names, *_ = window._export_columns([0, 1], False, False, settings)
        assert "mon_odd" in names and not any(
            n.startswith("mon_") and n.endswith("sum") for n in names
        )
        header = window._export_header(settings, False, False, None, "point")
        assert any("process_vortex_xmcd" in line for line in header)
    finally:
        # Flush the queued draw_idle calls while the canvas is still alive.
        qapp.processEvents()
        window.close()
