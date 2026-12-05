# Copyright (c) 2022, UChicago Argonne, LLC.
# See LICENSE file for details.

from polartools.load_data import load_catalog
from polartools.manage_database import from_databroker_inplace
import polartools.process_images as process_images
import pytest
from databroker import catalog
from os.path import join
import numpy as np
from numpy import nanmax, allclose, mean

CATALOG_NAME = "lambda250k"


@pytest.fixture
def cat():
    if CATALOG_NAME not in list(catalog):
        path = join("polartools", "tests", "data_for_test", "lambda250k")
        from_databroker_inplace(path, CATALOG_NAME, catalog)
        catalog.force_reload()
    return load_catalog(CATALOG_NAME)


@pytest.fixture
def im(cat):
    return process_images.load_images(
        [276],
        cat,
        "lambda250k_image",
        cleanup=dict(threshold=(100,)),
    )


@pytest.fixture
def ims(cat):
    return process_images.load_images(
        [276],
        cat,
        "lambda250k_image",
        cleanup=dict(threshold=(100,)),
        positioner="rxes_motors_arot",
    )


def test_load_image(cat):
    # with threshold cleanup and normalization, no positioner
    image = process_images.load_images(
        [276],
        cat,
        "lambda250k_image",
        cleanup=dict(
            threshold=(100,),
        ),
        normalize="Ion Ch 4",
    )

    assert image.shape == (516, 516)
    assert allclose(nanmax(image).compute(), 3.845249593597569e-05)

    # Only positioner
    images, positioner = process_images.load_images(
        [276], cat, "lambda250k_image", positioner="rxes_motors_arot"
    )

    assert images.shape == (50, 516, 516)
    assert allclose(nanmax(images).compute(), 4095.0)
    assert positioner.shape == (50,)
    assert allclose(nanmax(positioner), 52.550000000000125)

    def custom_clean(images, value):
        new_images = images.copy()
        new_images[new_images > value] = 100
        return new_images

    # Test custom function
    image = process_images.load_images(
        [276],
        cat,
        "lambda250k_image",
        cleanup=dict(function=(custom_clean, (100,))),
    )

    assert allclose(nanmax(image), 100)


def test_get_curvature(im, capsys):
    curvature = process_images.get_curvature(im, binx=64)

    assert allclose(curvature, [-8.28334263e-05, 1.33928571e-02, 1.64000000e02])
    assert capsys.readouterr().out == ""

    # A NumPy image gives the same fit as the dask one.
    numpy_curvature = process_images.get_curvature(im.compute(), binx=64)
    assert allclose(numpy_curvature, curvature)


def test_get_curvature_rejects_too_few_bins(im):
    with pytest.raises(ValueError, match="at least 3"):
        process_images.get_curvature(im, binx=200)


def test_get_curvature_rejects_empty_image():
    with pytest.raises(ValueError, match="no finite pixels"):
        process_images.get_curvature(np.full((20, 20), np.nan))


def test_get_spectrum(im):
    spectrum = process_images.get_spectrum(
        im, [-8.28334263e-05, 1.33928571e-02, 1.64000000e02], biny=2
    )

    assert spectrum.shape == (264, 2)
    assert allclose(spectrum.mean(), 132.42162878787877)


def test_get_spectra(ims):
    spectra = process_images.get_spectra(
        ims[0], [-8.28334263e-05, 1.33928571e-02, 1.64000000e02], biny=2
    )

    assert spectra.shape == (50, 264, 2)
    assert allclose(mean(spectra), 132.42162878787877)


def test_get_spectrum_no_curvature(im):
    spectrum_none = process_images.get_spectrum(im, None, biny=2)
    spectrum_zero = process_images.get_spectrum(im, [0, 0, 0], biny=2)

    assert allclose(spectrum_none, spectrum_zero)


def test_process_rxes(cat):
    # No positioner
    spectrum = process_images.process_rxes(
        [276],
        cat,
        "lambda250k_image",
        [-8.28334263e-05, 1.33928571e-02, 1.64000000e02],
        positioner=None,
    )
    assert spectrum.shape == (529, 2)

    # With positioner
    spectra, positioner = process_images.process_rxes(
        [276],
        cat,
        "lambda250k_image",
        [-8.28334263e-05, 1.33928571e-02, 1.64000000e02],
        positioner="rxes_motors_arot",
    )
    assert spectra.shape == (50, 529, 2)
    assert positioner.shape == (50,)


def test_process_rxes_no_curvature(cat):
    spectrum = process_images.process_rxes([276], cat, "lambda250k_image")
    expected = process_images.get_spectrum(
        process_images.load_images([276], cat, "lambda250k_image"), [0, 0, 0]
    )
    assert allclose(spectrum, expected)


class _FakeRun:
    def __init__(self, data):
        self.primary = self
        self._data = data

    def to_dask(self):
        return self._data


def _fake_catalog(images, **columns):
    """``cat[scan].primary.to_dask()`` for in-memory images and columns."""
    import xarray as xr

    data = xr.Dataset(
        {"det": (("time", "frame", "row", "col"), images[:, None])}
    )
    for name, values in columns.items():
        data[name] = ("time", np.asarray(values, dtype=float))
    return {1: _FakeRun(data)}


def test_process_rxes_mcd_without_time_column():
    # +--+ cycles: + images hold 3, - images hold 1, along one bright row.
    images = np.zeros((8, 6, 6))
    images[:, :, 2] = np.tile([3.0, 1.0, 1.0, 3.0], 2)[:, None]
    cat = _fake_catalog(images, arot=np.arange(8.0))

    rxes, mcd = process_images.process_rxes_mcd([1], cat, "det")
    assert allclose(rxes[:, 1].sum(), 2.0 * 6)
    assert allclose(mcd[:, 1].sum(), 2.0 * 6)

    rxes, mcd, arot = process_images.process_rxes_mcd(
        [1], cat, "det", positioner="arot"
    )
    assert rxes.shape[0] == mcd.shape[0] == 2
    assert allclose(arot, [1.5, 5.5])


def test_process_rxes_mcd_drops_incomplete_cycle(cat):
    # Scan 276 has 50 images: 12 full +--+ cycles and 2 left over.
    curvature = [-8.28334263e-05, 1.33928571e-02, 1.64000000e02]
    with pytest.warns(UserWarning, match="last 2 image"):
        rxes, mcd, positioner = process_images.process_rxes_mcd(
            [276],
            cat,
            "lambda250k_image",
            curvature,
            positioner="rxes_motors_arot",
        )
    assert rxes.shape == mcd.shape == (12, 529, 2)
    assert positioner.shape == (12,)
    arot = cat[276].primary.read()["rxes_motors_arot"].values
    assert allclose(positioner, arot[:48].reshape(-1, 4).mean(axis=1))

    with pytest.warns(UserWarning, match="last 2 image"):
        rxes, mcd = process_images.process_rxes_mcd(
            [276], cat, "lambda250k_image", curvature
        )
    assert rxes.shape == mcd.shape == (529, 2)


@pytest.fixture
def lamb_master(make_master, tmp_path):
    """A master file whose Lambda images live in ``lamb/scan_000001.h5``."""
    import h5py

    images = np.zeros((8, 6, 6))
    images[:, :, 2] = np.tile([3.0, 1.0, 1.0, 3.0], 2)[:, None]
    images[0, 0, 0] = 1e6  # a hot pixel for the threshold to remove
    (tmp_path / "lamb").mkdir()
    with h5py.File(tmp_path / "lamb" / "scan_000001.h5", "w") as f:
        f["entry/data/data"] = images
    make_master(
        "scan_000001_master.hdf",
        primary={"I0": np.full(8, 2.0), "arot": np.arange(8.0)},
        metadata={
            "detectors_file_relative_path": (
                "vortex: vortex/scan_000001.h5\nlamb: lamb/scan_000001.h5\n"
            )
        },
    )
    return tmp_path, images


def test_load_images_from_master(lamb_master):
    folder, images = lamb_master
    image = process_images.load_images(
        [1],
        "hdf5",
        "lamb",
        cleanup=dict(threshold=(100,)),
        normalize="I0",
        folder=str(folder),
    )
    assert image.shape == (6, 6)
    assert allclose(nanmax(image), 1.0)  # mean of 3, 1, 1, 3 over I0 = 2

    stack, arot = process_images.load_images(
        [1], "hdf5", "lamb", positioner="arot", folder=str(folder)
    )
    assert stack.shape == (8, 6, 6)
    assert allclose(stack, images)
    assert allclose(arot, np.arange(8.0))


def test_process_rxes_mcd_from_master(lamb_master):
    folder, _ = lamb_master
    rxes, mcd, arot = process_images.process_rxes_mcd(
        [1],
        "hdf5",
        "lamb",
        cleanup=dict(threshold=(100,)),
        positioner="arot",
        folder=str(folder),
    )
    assert allclose(arot, [1.5, 5.5])
    assert allclose(mcd[:, :, 1].sum(axis=1), 2.0 * 6)


def test_load_images_from_master_unknown_detector(lamb_master):
    folder, _ = lamb_master
    with pytest.raises(ValueError, match="no file for detector 'eiger'"):
        process_images.load_images([1], "hdf5", "eiger", folder=str(folder))


def test_load_images_rejects_unknown_kwargs(cat):
    with pytest.raises(TypeError, match="folder"):
        process_images.load_images([276], cat, "lambda250k_image", folder="x")
