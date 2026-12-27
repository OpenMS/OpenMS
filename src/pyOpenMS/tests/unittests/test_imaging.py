"""
Tests for IMAGING bindings: IonImage, MSImagingGeometry, MSImagingExperiment.
"""

import copy
import gc

import pytest
import numpy as np


def _make_fixture():
    """2x2 grid; pixel (1, 1) intentionally missing."""
    from pyopenms import MSExperiment, MSSpectrum, MSImagingExperiment, MSImagingGeometry

    exp = MSExperiment()
    s0 = MSSpectrum(); s0.set_peaks(([499.95, 500.05], [10.0, 20.0])); exp.addSpectrum(s0)
    s1 = MSSpectrum(); s1.set_peaks(([490.0],          [5.0]));        exp.addSpectrum(s1)
    s2 = MSSpectrum(); s2.set_peaks(([500.0],          [100.0]));      exp.addSpectrum(s2)

    geom = MSImagingGeometry.fromPixels([0, 1, 0], [0, 0, 1], [0, 1, 2], width=2, height=2)
    return MSImagingExperiment(exp, geom)


def _image(width, height, cells):
    """An IonImage of width x height whose listed cells {(x, y): value} are acquired."""
    from pyopenms import IonImage, PeakWindow

    values = np.zeros((height, width))
    mask = np.zeros((height, width), dtype=bool)
    for (x, y), v in cells.items():
        values[y, x] = v
        mask[y, x] = True
    return IonImage.fromData(width, height, values, mask, PeakWindow(1.0, 2.0))


def test_ion_image_basic():
    from pyopenms import IonImage

    img = _image(3, 2, {(1, 0): 7.5})
    assert img.getWidth() == 3
    assert img.getHeight() == 2
    assert img.hasPixel(x=0, y=0) is False
    assert img.hasPixel(x=1, y=0) is True
    assert img.getIntensity(x=1, y=0) == pytest.approx(7.5)
    assert (img.getWindow().mz_lo, img.getWindow().mz_hi) == (1.0, 2.0)
    with pytest.raises(TypeError):
        img.getIntensity(1, 0)  # x and y are keyword-only

    empty = IonImage()
    assert (empty.getWidth(), empty.getHeight()) == (0, 0)
    assert empty.data_view().shape == (0, 0)
    with pytest.raises(RuntimeError):
        IonImage.fromData(3, 2, np.zeros(5), np.zeros(6, dtype=bool), img.getWindow())  # wrong size


def test_ion_image_data_view_read_only_zero_copy():
    img = _image(3, 2, {(1, 0): 7.5})

    data = img.data_view()
    assert data.shape == (2, 3)
    assert data.dtype == np.float64
    assert data[0, 1] == pytest.approx(7.5)
    assert not data.flags.writeable
    with pytest.raises(ValueError):
        data[1, 2] = 42.0

    # zero-copy: a copy of the image shares the memory
    assert np.shares_memory(img.data_view(), copy.copy(img).data_view())


def test_ion_image_get_data_copy():
    img = _image(3, 2, {(1, 0): 7.5})

    data = img.get_data()
    assert data.shape == (2, 3)
    assert data.dtype == np.float64
    assert data[0, 1] == pytest.approx(7.5)

    # Copy: writes to the array do not reach the C++ object
    data[1, 2] = 42.0
    assert img.getIntensity(x=2, y=1) == pytest.approx(0.0)


def test_ion_image_get_mask_copy():
    img = _image(2, 2, {(0, 0): 1.0, (1, 1): 2.0})

    mask = img.get_mask()
    assert mask.shape == (2, 2)
    assert mask.dtype == np.bool_
    assert mask.tolist() == [[True, False], [False, True]]
    assert img.mask_view().tolist() == mask.tolist()
    assert not img.mask_view().flags.writeable
    assert img.data_view()[img.mask_view()].tolist() == [1.0, 2.0]


def test_ion_image_oob_raises():
    img = _image(3, 2, {})
    with pytest.raises(IndexError):
        img.getIntensity(x=5, y=0)


def test_ms_imaging_geometry_basic():
    from pyopenms import MSImagingGeometry

    g = MSImagingGeometry.fromPixels([0, 1], [0, 0], [100, 101], width=4, height=3, pixel_size=(25.0, 25.0, "micrometer"))
    assert g.getWidth() == 4
    assert g.getHeight() == 3
    assert g.getPixelSizeX() == 25.0
    assert g.getPixelSizeUnit() == "micrometer"
    assert g.getNumberOfPixels() == 2
    assert g.find(x=0, y=0) == 100
    assert g.find(x=2, y=0) is None
    assert g.find(x=1, y=0) == 101
    for removed in ("setDimensions", "setPixelSize", "addPixel", "hasPixel", "getSpectrumIndex", "clear", "addRegion"):
        assert not hasattr(g, removed)


def test_ms_imaging_geometry_pixels_struct():
    g = _make_fixture().getGeometry()
    pix = g.pixels_struct()
    assert pix.dtype.names == ("x", "y", "spectrum_index")
    assert pix.dtype.itemsize == 16
    assert pix.shape == (3,)
    assert pix["x"].tolist() == [0, 1, 0]
    assert pix["y"].tolist() == [0, 0, 1]
    assert pix["spectrum_index"].tolist() == [0, 1, 2]
    assert not pix.flags.writeable


def test_ms_imaging_geometry_shared_after_set_geometry():
    from pyopenms import MSImagingGeometry

    mie = _make_fixture()
    geom = mie.getGeometry()
    pix = geom.pixels_struct()
    mie.setGeometry(MSImagingGeometry.fromPixels([1], [1], [0], width=2, height=2))
    del mie
    gc.collect()
    # both still refer to the geometry they came from
    assert pix["x"].tolist() == [0, 1, 0]
    assert geom.getNumberOfPixels() == 3
    assert geom.find(x=0, y=1) == 2


def test_ms_imaging_geometry_rejects_oob():
    from pyopenms import MSImagingGeometry

    with pytest.raises(RuntimeError):
        MSImagingGeometry.fromPixels([2], [0], [1], width=2, height=2)  # outside the raster
    with pytest.raises(RuntimeError):
        MSImagingGeometry.fromPixels([1, 1], [1, 1], [0, 99], width=2, height=2)  # duplicate pixel


def test_ms_imaging_experiment_extract_ion_image():
    mie = _make_fixture()
    assert mie.getGeometry().getNumberOfPixels() == 3
    assert mie.getNrSpectra() == 3
    assert mie.getGeometry().find(x=1, y=1) is None

    # 200 ppm @ 500 Da -> window [499.9, 500.1]
    img = mie.extractIonImage(500.0, 200.0)
    assert img.getWidth() == 2
    assert img.getHeight() == 2

    data = img.get_data()
    assert data[0, 0] == pytest.approx(30.0)   # 10 + 20
    assert data[0, 1] == pytest.approx(0.0)    # spectrum 1 has only 490
    assert data[1, 0] == pytest.approx(100.0)  # spectrum 2 has 500
    assert data[1, 1] == pytest.approx(0.0)    # pixel missing, but data buffer reads 0

    valid = img.get_mask()
    assert valid.dtype == np.bool_
    assert not valid[1, 1]  # pixel (1, 1) absent -> masked out

    assert img.getWindow().mz_lo == pytest.approx(499.9)
    assert img.getWindow().mz_hi == pytest.approx(500.1)


def test_ms_imaging_experiment_extract_rejects_bad_inputs():
    mie = _make_fixture()
    with pytest.raises(Exception):
        mie.extractIonImage(-1.0, 100.0)
    with pytest.raises(Exception):
        mie.extractIonImage(500.0, -1.0)


def test_ms_imaging_experiment_get_spectrum():
    mie = _make_fixture()
    sp = mie.getSpectrum(x=0, y=1)
    mz, intens = sp.get_peaks()
    assert list(mz) == pytest.approx([500.0])
    assert list(intens) == pytest.approx([100.0])

    assert mie.getSpectrum(x=1, y=1) is None  # nothing acquired at (1, 1)
    with pytest.raises(IndexError):
        mie.getSpectrum(x=2, y=0)  # outside the raster


def test_ms_imaging_experiment_set_ms_experiment_checks_geometry():
    from pyopenms import MSExperiment, MSSpectrum

    mie = _make_fixture()
    fresh = MSExperiment()
    fresh.addSpectrum(MSSpectrum())
    # the kept geometry points to spectra 1 and 2, which fresh does not have
    with pytest.raises(RuntimeError):
        mie.setMSExperiment(fresh)
    assert mie.getNrSpectra() == 3
    assert mie.getGeometry().getNumberOfPixels() == 3
    # the constructor builds the geometry from the coordinate keys; fresh has none
    mie2 = type(mie)(fresh)
    assert mie2.getNrSpectra() == 1
    assert mie2.getGeometry().getNumberOfPixels() == 0

def test_ms_imaging_region_rectangle():
    from pyopenms import MSImagingRegion

    r = MSImagingRegion.rectangle(7, "region", min_x=1, min_y=2, max_x=4, max_y=7)
    assert r.getId() == 7
    assert r.getName() == "region"
    assert r.getShape() == MSImagingRegion.Shape.Rectangle
    assert r.getBBoxWidth() == 4
    assert r.getBBoxHeight() == 6
    assert r.area() == 24
    assert r.contains(x=1, y=2) is True
    assert r.contains(x=0, y=2) is False
    with pytest.raises(TypeError):
        r.contains(1, 2)  # x and y are keyword-only

    mask = r.get_mask()
    assert mask.shape == (6,4)
    assert mask.dtype == np.bool_
    assert mask.all()  # a rectangle covers its whole bounding box

    # intersects: r covers x in [1,4], y in [2,7]
    assert r.intersects(MSImagingRegion.rectangle(8, "overlap", min_x=3, min_y=3, max_x=9, max_y=9)) is True
    assert r.intersects(MSImagingRegion.rectangle(9, "disjoint", min_x=10, min_y=10, max_x=12, max_y=12)) is False


def test_ms_imaging_region_from_mask():
    from pyopenms import MSImagingRegion

    r = MSImagingRegion.fromMask(3, "m", np.array([[True, False], [False, True]]), origin_x=10, origin_y=20)
    assert r.getShape() == MSImagingRegion.Shape.Mask
    assert r.area() == 2
    assert r.contains(x=10, y=20) is True
    assert r.contains(x=11, y=20) is False   # dropout bit

    mask = r.get_mask()
    assert mask.shape == (2, 2)
    assert mask.dtype == np.bool_
    assert mask.tolist() == [[True, False], [False, True]]


def test_ms_imaging_region_from_mask_numpy():
    from pyopenms import MSImagingRegion

    # 2D numpy bool array (height, width); width/height inferred from shape
    m2d = np.array([[True, False],
                    [False, True]], dtype=bool)
    r2 = MSImagingRegion.fromMask(2, "m2d", m2d, origin_x=10, origin_y=20)
    assert r2.getShape() == MSImagingRegion.Shape.Mask
    assert r2.getBBoxWidth() == 2
    assert r2.getBBoxHeight() == 2
    assert r2.area() == 2
    assert r2.contains(x=10, y=20) is True    # [row 0, col 0] -> (x=10, y=20)
    assert r2.contains(x=11, y=20) is False   # [0, 1]
    assert r2.contains(x=11, y=21) is True    # [1, 1]

    # non-contiguous (strided) array must be normalized correctly by c_contig
    full = np.array([[True, False, False],
                     [False, True, False]], dtype=bool)   # shape (2, 3)
    strided = full[:, ::2]   # shape (2, 2), columns 0 and 2 -> non-contiguous
    assert not strided.flags["C_CONTIGUOUS"]
    r3 = MSImagingRegion.fromMask(3, "strided", strided, origin_x=0, origin_y=0)
    # logical strided cells: [[True, False], [False, False]] -> only (0,0) set
    assert r3.area() == 1
    assert r3.contains(x=0, y=0) is True
    assert r3.contains(x=1, y=1) is False


def test_ms_imaging_region_stamp():
    from pyopenms import MSImagingRegion

    stamp = _make_fixture().getGeometry().getRasterStamp()
    assert repr(stamp) == "RasterStamp(width=2, height=2, origin_x=1, origin_y=1, z=1)"
    r = MSImagingRegion.rectangle(1, "col0", min_x=0, min_y=0, max_x=0, max_y=1, stamp=stamp)
    m = MSImagingRegion.fromMask(2, "m", np.array([[True, False]]), origin_x=0, origin_y=0, stamp=stamp)
    assert r.contains(x=0, y=1) and m.contains(x=0, y=0)
    with pytest.raises(TypeError):
        MSImagingRegion.rectangle(1, "col0", stamp, min_x=0, min_y=0, max_x=0, max_y=1)  # stamp is keyword-only


def test_ms_imaging_experiment_extract_region():
    from pyopenms import MSImagingRegion, PeakWindow, extractIonImage

    mie = _make_fixture()
    region = MSImagingRegion.rectangle(1, "col0", min_x=0, min_y=0, max_x=0, max_y=1, stamp=mie.getGeometry().getRasterStamp())
    img = extractIonImage(mie, region, PeakWindow.fromPpm(500.0, 200.0))

    assert img.getWidth() == 2 and img.getHeight() == 2   # global dims
    data = img.get_data()
    assert data[0, 0] == pytest.approx(30.0)
    assert data[1, 0] == pytest.approx(100.0)   # (0,1) in region

    mask = img.get_mask()
    assert mask[0, 0]
    assert not mask[0, 1]   # (1,0) acquired but OUTSIDE region -> masked
    assert mie.getSpectrumIndices(region) == [0, 2]

    other = MSImagingRegion.rectangle(1, "col0", min_x=0, min_y=0, max_x=0, max_y=1, stamp=_stamp(3, 3))
    with pytest.raises(RuntimeError):
        extractIonImage(mie, other, PeakWindow.fromPpm(500.0, 200.0))   # stamped for another raster


def _stamp(width, height):
    from pyopenms import MSImagingGeometry

    return MSImagingGeometry.fromPixels([0], [0], [0], width=width, height=height).getRasterStamp()


def test_ms_imaging_geometry_from_pixels_find_round_trip():
    from pyopenms import MSImagingGeometry

    x = np.array([2, 0, 1])
    y = np.array([0, 1, 1])
    k = np.array([7, 3, 5])
    geom = MSImagingGeometry.fromPixels(x, y, k, pixel_size=(10.0, 10.0, "micrometer"))
    for xi, yi, ki in zip(x, y, k):
        assert geom.find(x=int(xi), y=int(yi)) == ki
    assert geom.find(x=1, y=0) is None  # empty cell
    assert geom.find(x=9, y=9) is None  # outside the raster
    assert geom.find(x=-1, y=0) is None  # outside the raster, negative
    assert geom.find(x=0, y=-1) is None

    sized = MSImagingGeometry.fromPixels(x, y, k, width=5, height=4)
    assert (sized.getWidth(), sized.getHeight()) == (5, 4)
    assert sized.find(x=1, y=1) == 5
    with pytest.raises(ValueError):
        MSImagingGeometry.fromPixels(x, y, k, width=5)
    with pytest.raises(ValueError):
        MSImagingGeometry.fromPixels(x, y, k, height=4)
    with pytest.raises(TypeError):
        MSImagingGeometry.fromPixels(np.array([1.9, 0.0, 1.0]), y, k)
    with pytest.raises(TypeError):
        MSImagingGeometry.fromPixels([1.9, 0.0, 1.0], y, k)  # a list of floats
    with pytest.raises(TypeError):
        MSImagingGeometry.fromPixels(np.array([True, False, True]), y, k)
    with pytest.raises(ValueError):
        MSImagingGeometry.fromPixels([0, 1], y, k)  # unequal lengths
    with pytest.raises(ValueError):
        MSImagingGeometry.fromPixels([-1, 0, 1], y, k)
    from_lists = MSImagingGeometry.fromPixels([2, 0, 1], [0, 1, 1], [7, 3, 5])  # plain lists of integers
    assert from_lists.find(x=1, y=1) == 5

    stamp = sized.getRasterStamp()
    same = MSImagingGeometry.fromPixels(x, y, k, width=5, height=4).getRasterStamp()
    assert stamp == same
    assert hash(stamp) == hash(same)
    assert (stamp == None) is False


def test_ms_imaging_geometry_positions_are_named_tuples():
    from pyopenms import MSImagingGeometry

    geom = MSImagingGeometry.fromPixels(np.array([2]), np.array([1]), np.array([4]), file_origin=(5, 6, 1))
    p = geom.getPixelOfSpectrum(4)
    assert (p.x, p.y) == (2, 1)
    assert p == (2, 1)
    f = geom.toFile(x=2, y=1)
    assert (f.x, f.y, f.z) == (7, 7, 1)
    assert geom.toPixel(x=f.x, y=f.y, z=f.z) == p
    assert geom.getPixelOfSpectrum(0) is None
    with pytest.raises(IndexError, match=r"x=3, y=1.*width 3 and height 2"):
        geom.toFile(x=3, y=1)
    with pytest.raises(IndexError):
        geom.toFile(x=0, y=2)


def test_ms_imaging_geometry_positional_position_raises():
    from pyopenms import MSImagingGeometry

    geom = MSImagingGeometry.fromPixels(np.array([0]), np.array([0]), np.array([0]))
    with pytest.raises(TypeError):
        geom.find(0, 0)
    with pytest.raises(TypeError):
        geom.toFile(0, 0)
    with pytest.raises(TypeError):
        geom.toPixel(1, 1, 1)
