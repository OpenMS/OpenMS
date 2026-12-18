"""
Tests for the Python access rules of imaging experiments: the container by
spectrum index, the order of x and y, read-only image arrays, get_peaks and
regions passed to the free extraction functions. Tests that do not change the
experiment run in memory (MSImagingExperiment) and on disc
(OnDiscMSImagingExperiment, from an imzML file written by the test).
"""

import copy
import gc
import os
import shutil
import subprocess
import sys
import threading
import warnings
from pathlib import Path

import numpy as np
import pytest

import pyopenms

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_data_paths import get_class_test_data_dir

try:
    import resource
except ImportError:  # not on Windows
    resource = None


def _spectrum(k, x, y, filtered=False):
    """Spectrum k at file coordinate (x, y, 1): one peak at m/z 100 + k with intensity 10 * (k + 1), RT k."""
    s = pyopenms.MSSpectrum()
    s.set_peaks(([100.0 + k], [10.0 * (k + 1)]))
    s.setRT(float(k))
    s.setMetaValue("coordinate_x", x)
    s.setMetaValue("coordinate_y", y)
    s.setMetaValue("coordinate_z", 1)
    if filtered:
        s.setMetaValue("filtered_by_load_option", "true")
    return s


def _in_memory(spectra):
    """An in-memory experiment whose geometry is built from the coordinate keys of the spectra."""
    exp = pyopenms.MSExperiment()
    for s in spectra:
        exp.addSpectrum(s)
    return pyopenms.MSImagingExperiment(exp)


@pytest.fixture(params=["in_memory", "on_disc"])
def make(request, tmp_path):
    """Builds an experiment from spectra with coordinate keys: in memory, or written to imzML and opened on disc."""
    if request.param == "in_memory":
        return _in_memory
    count = iter(range(1000))

    def on_disc(spectra):
        exp = pyopenms.MSExperiment()
        for s in spectra:
            exp.addSpectrum(s)
        path = str(tmp_path / f"exp{next(count)}.imzML")
        pyopenms.ImzMLFile().store(path, exp)
        od = pyopenms.FileHandler().openImagingExperiment(path)
        assert isinstance(od, pyopenms.OnDiscMSImagingExperiment)
        return od

    return on_disc


def _store(path, spectra) -> str:
    """Writes spectra with coordinate keys to an imzML file at path (a tmp_path file) and returns the path as a string."""
    exp = pyopenms.MSExperiment()
    for s in spectra:
        exp.addSpectrum(s)
    pyopenms.ImzMLFile().store(str(path), exp)
    return str(path)


def _k(s):
    """The k of a spectrum made by _spectrum, read from its peak (imzML does not keep the RT)."""
    return int(round(s.get_peaks()[0][0] - 100.0))


def _experiment(coords, filtered=(), make=_in_memory):
    """An experiment whose geometry is built from the coordinate keys; filtered applies in memory only."""
    return make([_spectrum(k, x, y, k in filtered) for k, (x, y) in enumerate(coords)])


def _non_square(make=_in_memory):
    """3 x 2 raster; spectra 0..4 at pixels (0,0), (1,0), (2,0), (0,1), (2,1); pixel (1, 1) empty."""
    return _experiment([(1, 1), (2, 1), (3, 1), (1, 2), (3, 2)], make=make)


def _in_memory_class(exp):
    return isinstance(exp, pyopenms.MSImagingExperiment)


def test_far_apart_pixels_open_and_are_found():
    # a 5000 x 5000 raster with two pixels: more than 2**24 cells and fewer than 1 pixel in 16 cells, so the geometry
    # uses its hash map lookup; every geometry and pixel accessor answers as with the dense table
    exp = _experiment([(1, 1), (5000, 5000)])
    for geom in (exp.getGeometry(), pyopenms.MSImagingGeometry.fromPixels([0, 4999], [0, 4999], [0, 1])):
        assert (geom.getWidth(), geom.getHeight(), len(geom)) == (5000, 5000, 2)
        assert geom.find(x=4999, y=4999) == 1
        assert geom.find(x=1, y=0) is None
        assert geom.find(x=5000, y=0) is None
        assert geom.getPixelOfSpectrum(1) == (4999, 4999)
        assert geom.toPixel(x=5000, y=5000, z=1) == (4999, 4999)
        assert geom.toFile(x=4999, y=4999) == (5000, 5000, 1)
        assert geom.pixels_struct()["x"].tolist() == [0, 4999]
        assert exp.getSpectrumIndices(geom.makeRegion([1])) == [1]
    assert exp.getSpectrum(x=4999, y=4999).getRT() == 1.0
    assert exp.getSpectrum(x=1, y=0) is None


def test_container_goes_by_spectrum_index_when_spectra_own_no_pixel():
    # spectrum 1 duplicates the coordinate of spectrum 0 and spectrum 3 is emptied by a load option:
    # neither owns a pixel, but both stay spectra 1 and 3
    exp = _experiment([(1, 1), (1, 1), (2, 1), (1, 2)], filtered=(3,))
    assert exp.getGeometry().getNumberOfPixels() == 2
    assert exp.getGeometry().getPixelOfSpectrum(1) is None
    assert exp.getGeometry().getPixelOfSpectrum(3) is None

    assert len(exp) == 4
    assert [exp[i].getRT() for i in range(4)] == [0.0, 1.0, 2.0, 3.0]
    assert [s.getRT() for s in exp] == [0.0, 1.0, 2.0, 3.0]
    with pytest.raises(IndexError):
        exp[-1]  # a spectrum index is the position in the file, not counted from the end
    assert [k for k, _ in exp.iter_spectra()] == [0, 1, 2, 3]
    assert [view.getRT() for view in exp.spectrum_views()] == [0.0, 1.0, 2.0, 3.0]


@pytest.mark.parametrize("in_memory", [True, False])
def test_container_on_a_file_with_a_duplicate_coordinate(tmp_path, in_memory):
    exp = pyopenms.MSExperiment()
    for k, (x, y) in enumerate([(1, 1), (1, 1), (2, 1)]):
        exp.addSpectrum(_spectrum(k, x, y))
    path = str(tmp_path / "duplicate.imzML")
    pyopenms.ImzMLFile().store(path, exp)
    img = pyopenms.FileHandler().openImagingExperiment(path, in_memory=in_memory)

    assert img.getGeometry().getNumberOfPixels() == 2
    assert len(img) == 3
    for i in range(3):
        mz, _ = img[i].get_peaks()
        assert mz[0] == pytest.approx(100.0 + i)


def _load_with_spectrum_1_emptied(tmp_path):
    """Spectra at (1, 1), (2, 1), (1, 2), loaded with an MS-level filter that empties spectrum 1 (MS2)."""
    exp = pyopenms.MSExperiment()
    for k, (x, y) in enumerate([(1, 1), (2, 1), (1, 2)]):
        s = _spectrum(k, x, y)
        s.setMSLevel(2 if k == 1 else 1)
        exp.addSpectrum(s)
    path = str(tmp_path / "levels.imzML")
    pyopenms.ImzMLFile().store(path, exp)
    f = pyopenms.ImzMLFile()
    opts = f.getOptions()
    opts.setMSLevels([1])
    f.setOptions(opts)
    img = pyopenms.MSImagingExperiment()
    f.load(path, img)
    assert img[1].metaValueExists("filtered_by_load_option")
    return img


def test_edited_copy_of_a_spectrum_emptied_by_a_load_option_is_stored(tmp_path):
    img = _load_with_spectrum_1_emptied(tmp_path)
    s = img[1]
    s.set_peaks(([500.0], [30.0]))
    img[1] = s
    assert not img[1].metaValueExists("filtered_by_load_option")
    out = str(tmp_path / "edited.imzML")
    pyopenms.ImzMLFile().store(out, img)
    back = pyopenms.MSImagingExperiment()
    pyopenms.ImzMLFile().load(out, back)
    assert len(back) == 3
    mz, _ = back[1].get_peaks()
    assert mz.tolist() == [500.0]
    assert (back[1].getMetaValue("coordinate_x"), back[1].getMetaValue("coordinate_y")) == (2, 1)


def test_copy_of_an_emptied_spectrum_set_at_a_pixel_is_stored(tmp_path):
    img = _load_with_spectrum_1_emptied(tmp_path)
    s = img[1]
    s.set_peaks(([500.0], [30.0]))
    img[0, 0] = s
    assert not img[0].metaValueExists("filtered_by_load_option")
    out = str(tmp_path / "pixel.imzML")
    pyopenms.ImzMLFile().store(out, img)
    back = pyopenms.MSImagingExperiment()
    pyopenms.ImzMLFile().load(out, back)
    assert len(back) == 2  # spectrum 1 is still emptied and not written
    mz, _ = back[0].get_peaks()
    assert mz.tolist() == [500.0]
    assert (back[0].getMetaValue("coordinate_x"), back[0].getMetaValue("coordinate_y")) == (1, 1)


def test_brackets_and_keywords_name_the_same_cell_on_a_non_square_raster(make):
    exp = _non_square(make)
    geom = exp.getGeometry()
    assert (geom.getWidth(), geom.getHeight()) == (3, 2)
    for y in range(2):
        for x in range(3):
            by_bracket = exp[y, x]
            by_keyword = exp.getSpectrum(x=x, y=y)
            if (x, y) == (1, 1):
                assert by_bracket is None and by_keyword is None
            else:
                assert _k(by_bracket) == _k(by_keyword)
    assert _k(exp[1, 2]) == 4  # y = 1, x = 2

    ys, xs = np.nonzero(pyopenms.extractIonImage(exp, pyopenms.PeakWindow.fromPpm(104.0, 10.0)).get_data())
    assert _k(exp[ys[0], xs[0]]) == 4  # NumPy index results work as they are


def test_two_bare_integers_are_not_a_position(make):
    exp = _non_square(make)
    with pytest.raises(TypeError):
        exp.getSpectrum(3, 5)
    with pytest.raises(TypeError):
        exp.getGeometry().find(0, 0)
    assert _k(exp.getSpectrum(1)) == 1  # one integer is a spectrum index


def test_positions_outside_the_raster_raise_index_error(make):
    exp = _non_square(make)
    for x, y in [(3, 0), (0, 2), (-1, 0), (0, -1)]:
        with pytest.raises(IndexError):
            exp.getSpectrum(x=x, y=y)
        with pytest.raises(IndexError):
            exp[y, x]
    with pytest.raises(IndexError):
        exp[len(exp)]
    with pytest.raises(IndexError):
        exp.getSpectrum(len(exp))
    with pytest.raises(IndexError):
        exp.getGeometry().toFile(x=3, y=0)


def test_named_position_tuple_is_rejected_by_brackets(make):
    exp = _non_square(make)
    p = exp.getGeometry().getPixelOfSpectrum(4)
    assert (p.x, p.y) == (2, 1)
    with pytest.raises(TypeError, match=r"\.x"):
        exp[p]
    with pytest.raises(TypeError):
        exp[p] = pyopenms.MSSpectrum()  # on disc: no item assignment at all
    assert _k(exp[p.y, p.x]) == 4
    assert _k(exp[tuple(reversed(p))]) == 4  # a plain tuple is taken as (y, x)


def test_brackets_check_the_position_against_the_geometry_after_index():
    # __index__ of the second integer replaces the 3 x 2 geometry by a 1 x 1 one; x = 2 is outside the new raster.
    # The position must be checked against the geometry that holds after both integers are converted; a geometry
    # taken before the first or between the two conversions is the old one, which accepts x = 2.
    for write in (False, True):
        exp = _non_square()  # nothing in Python holds its geometry, so setGeometry frees it
        small = pyopenms.MSImagingGeometry.fromPixels([0], [0], [0], width=1, height=1)
        calls = []

        class Idx:
            def __init__(self, v):
                self.v = v

            def __index__(self):
                calls.append(self.v)
                if len(calls) == 2:
                    exp.setGeometry(small)
                return self.v

        with pytest.raises(IndexError, match="width 1 and height 1"):
            if write:
                exp[Idx(0), Idx(2)] = pyopenms.MSSpectrum()
            else:
                exp[Idx(0), Idx(2)]


def test_stack_mask_selects_the_acquired_cells(make):
    exp = _non_square(make)
    stack = pyopenms.extractIonImages(exp, [pyopenms.PeakWindow(99.0, 105.0), pyopenms.PeakWindow.fromPpm(102.0, 10.0)])
    assert len(stack) == 2
    data = stack.data_view()
    assert data.shape == (2, 2, 3)
    mask = stack.mask_view()
    assert mask.dtype == np.bool_
    assert data[0][mask].size == exp.getGeometry().getNumberOfPixels()
    image = stack.image(1)
    assert image.data_view()[image.mask_view()].size == 5
    assert image.getIntensity(x=2, y=0) == pytest.approx(30.0)
    assert image.getWindow().mz_lo == pytest.approx(102.0 - 102.0 * 10e-6)


def test_get_peaks_offsets(make):
    exp = _non_square(make)
    mz, intensity, offsets = exp.get_peaks([4, 0, 4])
    assert mz.dtype == np.float64 and intensity.dtype == np.float32 and offsets.dtype == np.int64
    assert len(offsets) == 4
    assert offsets[-1] == len(mz) == 3
    assert mz[offsets[1]:offsets[2]].tolist() == [100.0]
    assert intensity[offsets[0]:offsets[1]].tolist() == [50.0]
    with pytest.raises(IndexError):
        exp.get_peaks([5])
    with pytest.raises(TypeError):
        exp.get_peaks([1.0])
    mz, intensity, offsets = exp.get_peaks([])
    assert len(mz) == 0 and offsets.tolist() == [0]


def test_image_arrays_refuse_writes(make):
    exp = _non_square(make)
    stack = pyopenms.extractIonImages(exp, [pyopenms.PeakWindow(99.0, 105.0)])
    image = pyopenms.extractIonImage(exp, pyopenms.PeakWindow.fromPpm(100.0, 10.0))
    for arr in (stack.data_view(), stack.mask_view(), image.data_view(), image.mask_view(), stack.image(0).data_view(),
                exp.getGeometry().pixels_struct()):
        assert not arr.flags.writeable
        with pytest.raises(ValueError):
            arr[0] = 0
    copy = image.get_data()
    copy[0, 0] = 1.0  # a copy is writable and detached
    assert image.data_view()[0, 0] == pytest.approx(10.0)


def test_write_back_inside_a_loop_changes_every_spectrum():
    exp = _non_square()
    for i, s in enumerate(exp):
        s.setRT(100.0 + i)
        exp[i] = s
    assert [s.getRT() for s in exp] == [100.0, 101.0, 102.0, 103.0, 104.0]
    for i, s in exp.iter_spectra():
        s.setRT(-1.0)
        exp[i] = s
    assert {s.getRT() for s in exp} == {-1.0}


def test_assigned_spectrum_is_stored_sorted():
    # m/z 300, 100, 200 with intensities 1, 5, 7: on the unsorted peaks the window around 100 sums 6
    exp = _non_square()
    s = pyopenms.MSSpectrum()
    s.set_peaks(([300.0, 100.0, 200.0], [1.0, 5.0, 7.0]))
    exp[0] = s
    assert list(exp[0].get_peaks()[0]) == [100.0, 200.0, 300.0]
    assert list(s.get_peaks()[0]) == [300.0, 100.0, 200.0]  # the caller's spectrum keeps its order
    assert pyopenms.extractIonImage(exp, pyopenms.PeakWindow(99.9, 100.1)).data_view()[0, 0] == 5.0


def test_windows_that_bound_the_ion_mobility():
    # m/z 100, 100, 200 with intensities 1, 2, 4 and mobility 0.8, 1.2, 1.0
    s = pyopenms.MSSpectrum()
    s.set_peaks(([100.0, 100.0, 200.0], [1.0, 2.0, 4.0]), ion_mobility=np.array([0.8, 1.2, 1.0]),
                ion_mobility_unit=pyopenms.DriftTimeUnit.VSSC)
    for key in ("coordinate_x", "coordinate_y", "coordinate_z"):
        s.setMetaValue(key, 1)
    one = pyopenms.MSExperiment()
    one.addSpectrum(s)
    exp = pyopenms.MSImagingExperiment(one)
    windows = [pyopenms.PeakWindow(99.0, 101.0), pyopenms.PeakWindow(99.0, 101.0, 0.7, 0.9),
               pyopenms.PeakWindow.fromPpm(100.0, 10.0, im_lo=1.0)]
    assert list(pyopenms.extractIonImages(exp, windows).data_view()[:, 0, 0]) == [3.0, 1.0, 2.0]
    assert [pyopenms.extractIonImage(exp, w).data_view()[0, 0] for w in windows] == [3.0, 1.0, 2.0]


def test_validate_finds_spectra_that_left_their_pixels():
    exp = _non_square()
    exp.validate()
    pyopenms.validate(exp)
    view = exp.experiment_view()
    first, second = view[0], view[1]
    view[0], view[1] = second, first  # spectra 0 and 1 swap, the geometry does not
    with pytest.raises(RuntimeError):
        exp.validate()
    with pytest.raises(RuntimeError):
        pyopenms.validate(exp)


def test_iterators_keep_their_experiment_alive(make):
    # the reference count shows that each iterator holds the experiment; reading freed memory could pass by accident
    exp = _non_square(make)
    before = sys.getrefcount(exp)
    it = iter(exp)
    spectra = exp.iter_spectra([4, 0])
    assert sys.getrefcount(exp) == before + 2
    del exp
    gc.collect()
    assert [_k(s) for s in it] == [0, 1, 2, 3, 4]
    assert [(k, _k(s)) for k, s in spectra] == [(4, 4), (0, 0)]


def test_region_from_make_region_limits_the_extraction(make):
    exp = _non_square(make)
    geom = exp.getGeometry()
    region = geom.makeRegion([0, 4])
    assert region.contains(x=0, y=0) and region.contains(x=2, y=1)
    assert not region.contains(x=1, y=0)
    assert exp.getSpectrumIndices(region) == [0, 4]

    stack = pyopenms.extractIonImages(exp, region, [pyopenms.PeakWindow(99.0, 105.0)])
    data = stack.data_view()[0]
    assert data.shape == (2, 3)
    assert np.count_nonzero(data) == 2
    assert data[0, 0] == pytest.approx(10.0) and data[1, 2] == pytest.approx(50.0)
    assert stack.mask_view().sum() == 2

    other = _experiment([(1, 1), (2, 1)])  # a raster of another size
    with pytest.raises(RuntimeError):
        pyopenms.extractIonImages(other, region, [pyopenms.PeakWindow(99.0, 105.0)])
    with pytest.raises(RuntimeError):
        other.getSpectrumIndices(region)


def test_get_coordinates_structured_array():
    exp = _experiment([(1, 1), (1, 1), (2, 1)], filtered=(2,))
    coords = exp.getCoordinates()
    assert coords.dtype.names == ("x", "y", "z", "spectrum_index", "filtered")
    assert coords["x"].tolist() == [1, 1, 2]
    assert coords["spectrum_index"].tolist() == [0, 1, 2]
    assert coords["filtered"].tolist() == [False, False, True]


def test_negative_spectrum_index_raises_index_error_everywhere(make):
    # a spectrum index is the position in the file: nothing counts from the end
    exp = _non_square(make)
    n = len(exp)
    stack = pyopenms.extractIonImages(exp, [pyopenms.PeakWindow(99.0, 105.0)])
    calls = [
        lambda i: exp[i],
        lambda i: exp.getSpectrum(i),
        lambda i: exp.get_peaks([0, i]),
        lambda i: exp.iter_spectra([0, i]),
        lambda i: exp.getGeometry().makeRegion([0, i]),
        lambda i: exp.getGeometry().getPixelOfSpectrum(i),
        lambda i: stack.image(i),
    ]
    if _in_memory_class(exp):  # the on-disc class has no writes and no views
        calls += [
            lambda i: exp.__setitem__(i, pyopenms.MSSpectrum()),
            lambda i: exp.spectrum_view(i),
            lambda i: exp.setSpectrum(i, pyopenms.MSSpectrum()),
        ]
    for call in calls:
        for i in (-1, -n, -n - 1, np.int64(-1)):
            with pytest.raises(IndexError):
                call(i)
    for i in (n, n + 1):  # at or above the count
        with pytest.raises(IndexError):
            exp[i]
        if _in_memory_class(exp):
            with pytest.raises(IndexError):
                exp.spectrum_view(i)
        with pytest.raises(IndexError):
            exp.get_peaks([i])
    with pytest.raises(IndexError):
        stack.image(len(stack))
    # iteration still ends at len(exp)
    assert len(list(exp)) == n
    assert [_k(s) for s in exp] == list(range(n))
    assert len(list(reversed(exp))) == n


def test_region_factories_take_bounds_as_keywords():
    from pyopenms import MSImagingRegion

    mask = np.array([[True, False], [True, True]])
    with pytest.raises(TypeError):
        MSImagingRegion.rectangle(1, "r", 0, 0, 1, 1)
    with pytest.raises(TypeError):
        MSImagingRegion.fromMask(1, "m", 0, 0, mask)
    with pytest.raises(TypeError):
        MSImagingRegion.fromMask(1, "m", mask, 0, 0)

    r = MSImagingRegion.rectangle(1, "r", min_x=0, min_y=1, max_x=2, max_y=1)
    assert (r.getMinX(), r.getMinY(), r.getMaxX(), r.getMaxY()) == (0, 1, 2, 1)
    m = MSImagingRegion.fromMask(2, "m", mask, origin_x=1, origin_y=0)
    assert m.contains(x=1, y=0) and not m.contains(x=2, y=0) and m.contains(x=2, y=1)
    with pytest.raises(TypeError):
        MSImagingRegion.fromMask(4, "m", np.array([True, False]), origin_x=0, origin_y=0)  # the mask must be 2-D
    with pytest.raises(TypeError):
        MSImagingRegion.fromMask(4, "m", mask, origin_x=0, origin_y=0, width=2, height=2)  # no width= or height=


def test_region_from_read_only_image_mask(make):
    exp = _non_square(make)
    image = pyopenms.extractIonImage(exp, pyopenms.PeakWindow.fromPpm(102.0, 10.0))
    stack = pyopenms.extractIonImages(exp, [pyopenms.PeakWindow(99.0, 105.0)])
    for mask in (image.mask_view(), stack.mask_view()):
        assert not mask.flags.writeable
        region = pyopenms.MSImagingRegion.fromMask(0, "acquired", mask, origin_x=0, origin_y=0,
                                                   stamp=exp.getGeometry().getRasterStamp())
        assert region.get_mask().tolist() == image.get_mask().tolist()
        assert exp.getSpectrumIndices(region) == [0, 1, 2, 3, 4]


def test_masks_and_values_need_their_dtype():
    from pyopenms import IonImage, MSImagingRegion, PeakWindow

    window = PeakWindow(1.0, 2.0)
    for bad in (np.array([[1, 0]]), np.array([[0.5, 0.0]]), np.array([[1, 0]], dtype=np.uint8)):
        with pytest.raises(TypeError, match=bad.dtype.name):
            MSImagingRegion.fromMask(0, "m", bad, origin_x=0, origin_y=0)
        with pytest.raises(TypeError, match=bad.dtype.name):
            IonImage.fromData(2, 1, np.zeros(2), bad, window)
    with pytest.raises(TypeError, match="NumPy array"):
        MSImagingRegion.fromMask(0, "m", [[True, False]], origin_x=0, origin_y=0)

    mask = np.array([True, False])
    bad_values = [np.array([1, 2]), np.array([True, False]), np.array([1 + 0j, 0j])]
    if np.dtype(np.longdouble).itemsize > 8:
        bad_values.append(np.zeros(2, dtype=np.longdouble))
    else:  # long double is a 64-bit float (Windows, macOS arm64) and is accepted
        assert IonImage.fromData(2, 1, np.array([1.5, 2.5], dtype=np.longdouble), mask, window).get_data().tolist() == [[1.5, 2.5]]
    for bad in bad_values:
        with pytest.raises(TypeError, match=bad.dtype.name):
            IonImage.fromData(2, 1, bad, mask, window)
    with pytest.raises(TypeError, match="NumPy array"):
        IonImage.fromData(2, 1, [1.0, 2.0], mask, window)
    with pytest.raises(TypeError, match="NumPy array"):
        IonImage.fromData(2, 1, np.zeros(2), [True, False], window)
    for dtype in (np.float16, np.float32, np.float64):
        values = np.array([1.5, 2.5], dtype=dtype)
        values.flags.writeable = False  # read-only input is accepted
        assert IonImage.fromData(2, 1, values, mask, window).get_data().tolist() == [[1.5, 2.5]]


def test_from_data_rejects_a_two_dimensional_array_of_another_shape():
    from pyopenms import IonImage, PeakWindow

    window = PeakWindow(1.0, 2.0)
    values = np.arange(6.0).reshape(2, 3)  # (height, width) of a 3 x 2 image
    mask = np.ones((2, 3), dtype=bool)
    with pytest.raises(ValueError, match=r"values must have shape \(height, width\) = \(2, 3\), got \(3, 2\)"):
        IonImage.fromData(3, 2, values.T, mask, window)
    with pytest.raises(ValueError, match=r"mask must have shape \(height, width\) = \(2, 3\), got \(3, 2\)"):
        IonImage.fromData(3, 2, values, mask.T, window)
    with pytest.raises(ValueError, match=r"values must be one-dimensional or of shape \(height, width\), got 3 dimensions"):
        IonImage.fromData(3, 2, values.reshape(1, 2, 3), mask, window)
    flat = IonImage.fromData(3, 2, values.ravel(), mask.ravel(), window)  # 1-D input of width * height elements
    assert flat.get_data().tolist() == values.tolist()


def test_positions_outside_raise_index_error_and_lookups_answer_nothing(make):
    exp = _non_square(make)  # 3 x 2, nothing acquired at (1, 1)
    in_memory = _in_memory_class(exp)
    geom = exp.getGeometry()
    image = pyopenms.extractIonImage(exp, pyopenms.PeakWindow.fromPpm(102.0, 10.0))
    region = pyopenms.MSImagingRegion.rectangle(0, "all", min_x=0, min_y=0, max_x=2, max_y=1)
    spectrum = pyopenms.MSSpectrum()
    raising = [
        lambda x, y: exp.getSpectrum(x=x, y=y),
        lambda x, y: exp[y, x],
        lambda x, y: geom.toFile(x=x, y=y),
        lambda x, y: image.getIntensity(x=x, y=y),
    ]
    if in_memory:  # the on-disc class has no writes and no views
        raising += [
            lambda x, y: exp.spectrum_view(x=x, y=y),
            lambda x, y: exp.setSpectrum(spectrum, x=x, y=y),
            lambda x, y: exp.__setitem__((y, x), spectrum),
        ]
    for x, y in [(3, 0), (0, 2), (-1, 0), (0, -1), (2**40, 0)]:
        for call in raising:
            with pytest.raises(IndexError):
                call(x, y)
        assert geom.find(x=x, y=y) is None
        assert image.hasPixel(x=x, y=y) is False
        assert region.contains(x=x, y=y) is False
    # a cell inside the raster where nothing was acquired
    assert exp[1, 1] is None and exp.getSpectrum(x=1, y=1) is None
    assert geom.find(x=1, y=1) is None and image.hasPixel(x=1, y=1) is False and image.getIntensity(x=1, y=1) == 0.0
    if in_memory:
        assert exp.spectrum_view(x=1, y=1) is None
        with pytest.raises(ValueError):
            exp.setSpectrum(spectrum, x=1, y=1)


def test_shrunk_spectrum_list_is_refused_by_pixel_access():
    # after spectra are removed through experiment_view(), the geometry names spectra that are gone; no pixel call may touch them
    exp = _non_square()
    exp.experiment_view().setSpectra([_spectrum(0, 1, 1)])
    assert len(exp) == 1
    spectrum = pyopenms.MSSpectrum()
    for call in (
        lambda: exp[1, 2],
        lambda: exp.getSpectrum(x=2, y=1),
        lambda: exp.spectrum_view(x=2, y=1),
        lambda: exp.__setitem__((1, 2), spectrum),
        lambda: exp.setSpectrum(spectrum, x=2, y=1),
    ):
        with pytest.raises(RuntimeError, match="not below the number of spectra"):
            call()
    assert len(exp) == 1
    assert exp.spectrum_view(x=0, y=0).getRT() == 0.0  # pixel (0, 0) is spectrum 0, which is still there
    assert len(exp.spectrum_views()) == 1 and len(list(exp.iter_spectrum_views())) == 1
    assert len(list(exp)) == 1 and [k for k, _ in exp.iter_spectra()] == [0]
    with pytest.raises(IndexError):
        exp.spectrum_view(1)


def test_deep_copies_own_their_memory(make):
    exp = _non_square(make)
    stack = pyopenms.extractIonImages(exp, [pyopenms.PeakWindow(99.0, 105.0), pyopenms.PeakWindow.fromPpm(102.0, 10.0)])
    image = stack.image(1)

    assert np.shares_memory(copy.copy(stack).data_view(), stack.data_view())
    assert np.shares_memory(copy.copy(image).data_view(), image.data_view())

    deep_stack = copy.deepcopy(stack)
    for mine, theirs in ((deep_stack.data_view(), stack.data_view()), (deep_stack.mask_view(), stack.mask_view())):
        assert not np.shares_memory(mine, theirs)
        assert np.array_equal(mine, theirs) and not mine.flags.writeable
    assert [(w.mz_lo, w.mz_hi) for w in deep_stack.getWindows()] == [(w.mz_lo, w.mz_hi) for w in stack.getWindows()]

    deep_image = copy.deepcopy(image)
    for mine, theirs in ((deep_image.data_view(), image.data_view()), (deep_image.mask_view(), image.mask_view())):
        assert not np.shares_memory(mine, theirs)
        assert not np.shares_memory(mine, stack.data_view()) and not np.shares_memory(mine, stack.mask_view())
        assert np.array_equal(mine, theirs) and not mine.flags.writeable
    assert deep_image.getWindow().mz_lo == image.getWindow().mz_lo
    assert copy.deepcopy(pyopenms.IonImage()).getWidth() == 0


def test_arrays_of_a_stack_outlive_it(make):
    exp = _non_square(make)
    stack = pyopenms.extractIonImages(exp, [pyopenms.PeakWindow(99.0, 105.0), pyopenms.PeakWindow.fromPpm(102.0, 10.0)])
    expected = stack.data_view().copy()
    data, mask, image = stack.data_view(), stack.mask_view(), stack.image(1)
    del stack
    gc.collect()
    others = [pyopenms.extractIonImages(exp, [pyopenms.PeakWindow(0.0, 1e9)] * 2) for _ in range(50)]  # reuse freed memory
    assert np.array_equal(data, expected)
    assert mask.sum() == 5
    assert np.array_equal(image.data_view(), expected[1])
    del others


def test_read_only_arrays_cannot_be_made_writeable(make):
    exp = _non_square(make)
    stack = pyopenms.extractIonImages(exp, [pyopenms.PeakWindow(99.0, 105.0)])
    image = stack.image(0)
    for arr in (stack.data_view(), stack.mask_view(), image.data_view(), image.mask_view(), exp.getGeometry().pixels_struct()):
        with pytest.raises(ValueError):
            arr.flags.writeable = True


def test_large_results_warn_before_allocating(make):
    # Under the "error" filter the warning raises, so a call that warns before allocating stops without allocating.
    # Stack: 256 x 256 cells x (8 * 8193 + 1) bytes > 2**32 (a raster of 256 x 256 cells with two pixels).
    exp = _experiment([(1, 1), (256, 256)], make=make)
    windows = [pyopenms.PeakWindow(99.0, 105.0)] * 8193
    # get_peaks: 360 copies of one spectrum of 2**20 peaks, 12 bytes each, > 2**32.
    s = _spectrum(0, 1, 1)
    s.set_peaks((np.arange(2**20, dtype=float), np.ones(2**20)))
    big_exp = make([s])
    if resource is not None:
        rss_unit = 1 if sys.platform == "darwin" else 1024  # ru_maxrss: bytes on macOS, KiB on Linux
        peak_rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    with warnings.catch_warnings():
        warnings.simplefilter("error", ResourceWarning)
        with pytest.raises(ResourceWarning, match="larger than 4 GiB"):
            pyopenms.extractIonImages(exp, windows)
        with pytest.raises(ResourceWarning, match="larger than 4 GiB"):
            big_exp.get_peaks([0] * 360)
    # the 4.3 GB stack and the 4.5 GB peaks were not allocated
    if resource is not None:
        assert (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss - peak_rss) * rss_unit < 2**30

    # a small result does not warn
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        big_exp.get_peaks([0])
        pyopenms.extractIonImages(exp, windows[:2])
    assert not [w for w in caught if issubclass(w.category, ResourceWarning)]


_FOREIGN_REGION_UNDER_LIMIT = """
import resource
import pyopenms
ms = pyopenms.MSExperiment()
s = pyopenms.MSSpectrum()
s.set_peaks(([100.0], [1.0]))
ms.addSpectrum(s)
exp = pyopenms.MSImagingExperiment(ms, pyopenms.MSImagingGeometry.fromPixels([0], [0], [0], width=4096, height=4096))
stamp = pyopenms.MSImagingGeometry.fromPixels([0], [0], [0], width=1, height=1).getRasterStamp()
region = pyopenms.MSImagingRegion.rectangle(0, "r", min_x=0, min_y=0, max_x=0, max_y=0, stamp=stamp)
window = pyopenms.PeakWindow(99.0, 101.0)
with open("/proc/self/statm") as f:
    used = int(f.read().split()[0]) * resource.getpagesize()
# 64 MiB more address space; one image of the 4096 x 4096 raster needs 151 MB, the stack of 8 windows 1.1 GB
resource.setrlimit(resource.RLIMIT_AS, (used + 2**26, resource.getrlimit(resource.RLIMIT_AS)[1]))
for call in (lambda: pyopenms.extractIonImage(exp, region, window), lambda: pyopenms.extractIonImages(exp, region, [window] * 8)):
    try:
        call()
        print("no error")
    except Exception as e:
        print(type(e).__name__, e)
"""


@pytest.mark.skipif(resource is None or not os.path.exists("/proc/self/statm"), reason="needs resource and /proc/self/statm")
def test_foreign_region_is_rejected_before_the_output_is_allocated():
    # In a child process, so that the address-space limit cannot affect the other tests
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    out = subprocess.run([sys.executable, "-c", _FOREIGN_REGION_UNDER_LIMIT], env=env, capture_output=True, text=True, timeout=300)
    assert out.returncode == 0, out.stderr
    lines = out.stdout.splitlines()
    assert len(lines) == 2, out.stdout
    for line in lines:
        assert line.startswith("RuntimeError") and "made for another raster" in line, line


_INVALID_WINDOW_UNDER_LIMIT = """
import resource
import pyopenms
ms = pyopenms.MSExperiment()
s = pyopenms.MSSpectrum()
s.set_peaks(([100.0], [1.0]))
ms.addSpectrum(s)
exp = pyopenms.MSImagingExperiment(ms, pyopenms.MSImagingGeometry.fromPixels([0], [0], [0], width=4096, height=4096))
region = pyopenms.MSImagingRegion.rectangle(0, "r", min_x=0, min_y=0, max_x=0, max_y=0, stamp=exp.getGeometry().getRasterStamp())
window = pyopenms.PeakWindow(101.0, 99.0)  # reversed m/z bounds
with open("/proc/self/statm") as f:
    used = int(f.read().split()[0]) * resource.getpagesize()
# 64 MiB more address space; one image of the 4096 x 4096 raster needs 151 MB, the stack of 8 windows 1.1 GB
resource.setrlimit(resource.RLIMIT_AS, (used + 2**26, resource.getrlimit(resource.RLIMIT_AS)[1]))
for call in (lambda: pyopenms.extractIonImage(exp, window), lambda: pyopenms.extractIonImages(exp, [window] * 8),
             lambda: pyopenms.extractIonImage(exp, region, window), lambda: pyopenms.extractIonImages(exp, region, [window] * 8)):
    try:
        call()
        print("no error")
    except Exception as e:
        print(type(e).__name__, e)
"""


@pytest.mark.skipif(resource is None or not os.path.exists("/proc/self/statm"), reason="needs resource and /proc/self/statm")
def test_invalid_window_is_rejected_before_the_output_is_allocated():
    # In a child process, so that the address-space limit cannot affect the other tests
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    out = subprocess.run([sys.executable, "-c", _INVALID_WINDOW_UNDER_LIMIT], env=env, capture_output=True, text=True, timeout=300)
    assert out.returncode == 0, out.stderr
    lines = out.stdout.splitlines()
    assert len(lines) == 4, out.stdout
    for line in lines:
        assert line.startswith("RuntimeError") and "invalid window" in line, line


def test_unaligned_arrays_give_the_same_results_as_aligned_ones():
    # np.frombuffer at an odd offset gives a C-contiguous array that is not aligned
    exp = _non_square()
    indices = np.frombuffer(bytearray(8 * 3 + 1), dtype=np.int64, count=3, offset=1)
    indices[:] = [0, 4, 2]
    assert indices.flags.c_contiguous and not indices.flags.aligned
    aligned = indices.copy()
    assert aligned.flags.aligned
    for a, b in zip(exp.get_peaks(indices), exp.get_peaks(aligned)):
        assert a.tolist() == b.tolist()
    assert [(k, s.getRT()) for k, s in exp.iter_spectra(indices)] == [(k, s.getRT()) for k, s in exp.iter_spectra(aligned)]
    geom = exp.getGeometry()
    assert exp.getSpectrumIndices(geom.makeRegion(indices)) == exp.getSpectrumIndices(geom.makeRegion(aligned)) == [0, 2, 4]

    values = np.frombuffer(bytearray(8 * 6 + 1), dtype=np.float64, count=6, offset=1)
    values[:] = np.arange(6) + 0.5
    assert values.flags.c_contiguous and not values.flags.aligned
    mask = np.array([True, False, True, True, False, True])
    window = pyopenms.PeakWindow(1.0, 2.0)
    expected = pyopenms.IonImage.fromData(3, 2, values.copy(), mask, window).get_data().tolist()
    assert pyopenms.IonImage.fromData(3, 2, values, mask, window).get_data().tolist() == expected


def test_mask_of_a_bounding_box_too_large_for_an_array():
    # 2**32 x 2**32 cells: the cell count does not fit in 64 bits
    region = pyopenms.MSImagingRegion.rectangle(0, "full", min_x=0, min_y=0, max_x=2**32 - 1, max_y=2**32 - 1)
    with pytest.raises(ValueError, match="4294967296 x 4294967296 cells"):
        region.get_mask()


def test_index_lists_must_be_sequences(make):
    exp = _non_square(make)
    for call in (exp.get_peaks, exp.iter_spectra, exp.getGeometry().makeRegion):
        with pytest.raises(TypeError, match="sequence of integers"):
            call(i for i in [0, 1])
        with pytest.raises(TypeError, match="sequence of integers"):
            call({0, 1})
    assert exp.get_peaks(range(2))[2].tolist() == [0, 1, 2]
    assert exp.get_peaks((0, 1))[2].tolist() == [0, 1, 2]


def test_newly_bound_getters(make):
    exp = _non_square(make)
    stack = pyopenms.extractIonImages(exp, [pyopenms.PeakWindow(99.0, 105.0), pyopenms.PeakWindow(1.0, 2.0)])
    assert (stack.getWidth(), stack.getHeight()) == (3, 2)
    windows = stack.getWindows()
    assert [(w.mz_lo, w.mz_hi, w.im_lo, w.im_hi) for w in windows] == [(99.0, 105.0, -np.inf, np.inf), (1.0, 2.0, -np.inf, np.inf)]
    windows[0].mz_lo = 0.0  # a copy
    assert stack.getWindows()[0].mz_lo == 99.0

    stamp = exp.getGeometry().getRasterStamp()
    assert exp.getGeometry().makeRegion([0]).getRasterStamp() == stamp
    assert pyopenms.MSImagingRegion.rectangle(0, "r", min_x=0, min_y=0, max_x=1, max_y=1, stamp=stamp).getRasterStamp() == stamp
    assert pyopenms.MSImagingRegion.rectangle(0, "r", min_x=0, min_y=0, max_x=1, max_y=1).getRasterStamp() is None

    settings = exp.getExperimentalSettings()
    assert isinstance(settings, pyopenms.ExperimentalSettings)
    assert isinstance(exp, pyopenms.IMSImagingExperiment)
    settings.setComment("changed")
    assert exp.getExperimentalSettings().getComment() != "changed"  # a copy


def _bundled_imzml():
    try:
        data_dir = get_class_test_data_dir()
    except RuntimeError as e:
        pytest.skip(str(e))
    return [os.path.join(data_dir, name) for name in
            ("ImzMLFile_1_Example_Continuous.imzML", "ImzMLFile_2_Example_Processed.imzML", "ImzMLFile_3_Precursors.imzML")]


def test_open_imaging_experiment_on_disc_and_in_memory():
    for path in _bundled_imzml():
        on_disc = pyopenms.FileHandler().openImagingExperiment(path)
        in_memory = pyopenms.FileHandler().openImagingExperiment(path, in_memory=True)
        assert type(on_disc) is pyopenms.OnDiscMSImagingExperiment
        assert type(in_memory) is pyopenms.MSImagingExperiment
        assert len(on_disc) == len(in_memory) > 0
        assert all(on_disc[i] == in_memory[i] for i in range(len(in_memory)))
        assert all(a == b for a, b in zip(on_disc, in_memory))
        assert np.array_equal(on_disc.getGeometry().pixels_struct(), in_memory.getGeometry().pixels_struct())
        assert np.array_equal(on_disc.getCoordinates(), in_memory.getCoordinates())
        pyopenms.validate(on_disc)
        # the copy into memory that the user guide recommends gives the spectra of the in-memory load
        assert list(pyopenms.MSImagingExperiment.fromExperiment(on_disc)) == list(in_memory)
        region = on_disc.getGeometry().makeRegion(on_disc.getGeometry().pixels_struct()["spectrum_index"][:2].tolist())
        part = pyopenms.MSImagingExperiment.fromExperiment(on_disc, region)
        assert len(part) == 2
        assert list(part) == [in_memory[k] for k in on_disc.getSpectrumIndices(region)]
        assert list(part) == list(pyopenms.MSImagingExperiment.fromExperiment(in_memory, region))
    with pytest.raises(RuntimeError):  # mzML: cannot be opened on disc
        pyopenms.FileHandler().openImagingExperiment(os.path.join(os.path.dirname(path), "MzMLFile_1.mzML"))


def test_reader_with_ms_level_filter_returns_the_filtered_spectra_empty(tmp_path):
    spectra = [_spectrum(k, x, y) for k, (x, y) in enumerate([(1, 1), (2, 1), (3, 1)])]
    spectra[1].setMSLevel(2)
    exp = pyopenms.MSExperiment()
    for s in spectra:
        exp.addSpectrum(s)
    path = str(tmp_path / "levels.imzML")
    pyopenms.ImzMLFile().store(path, exp)

    opts = pyopenms.PeakFileOptions()
    opts.setMSLevels([1])
    # the reference count shows that each experiment holds the reader; reading freed memory could pass by accident
    reader = pyopenms.ImzMLImagingReader(path, opts)
    before = sys.getrefcount(reader)
    od = pyopenms.OnDiscMSImagingExperiment(reader)
    assert sys.getrefcount(reader) == before + 1
    od2 = pyopenms.OnDiscMSImagingExperiment(reader)
    assert sys.getrefcount(reader) == before + 2
    del reader, od2
    gc.collect()
    assert len(od) == 3
    assert [s.size() for s in od] == [1, 0, 1]  # the stable-index rule: spectrum 1 is kept, without peaks
    assert od[1].size() == 0
    assert [k for k, _ in od.iter_spectra()] == [0, 1, 2]
    assert od.getCoordinates()["filtered"].tolist() == [False, True, False]
    assert od.getGeometry().getNumberOfPixels() == 2 and od[0, 1] is None

    handler = pyopenms.FileHandler()
    handler.setOptions(opts)
    in_memory = handler.openImagingExperiment(path, in_memory=True)
    assert [s.size() for s in in_memory] == [1, 0, 1]
    assert np.array_equal(od.getGeometry().pixels_struct(), in_memory.getGeometry().pixels_struct())
    assert [s.size() for s in handler.openImagingExperiment(path)] == [1, 0, 1]  # the handler's options apply on disc

    # a separate .ibd path
    other = tmp_path / "other"
    other.mkdir()
    shutil.move(str(tmp_path / "levels.ibd"), str(other / "data.ibd"))
    with pytest.raises(RuntimeError):
        pyopenms.ImzMLImagingReader(path)
    moved = pyopenms.OnDiscMSImagingExperiment(pyopenms.ImzMLImagingReader(path, ibd_path=str(other / "data.ibd")))
    assert [_k(s) for s in moved] == [0, 1, 2]


def test_on_disc_experiment_cannot_be_changed(tmp_path):
    od = pyopenms.FileHandler().openImagingExperiment(_store(tmp_path / "exp.imzML", [_spectrum(k, k + 1, 1) for k in range(3)]))
    for name in ("setSpectrum", "setGeometry", "setMSExperiment", "spectrum_view", "experiment_view", "spectrum_views",
                 "iter_spectrum_views", "__setitem__"):
        assert not hasattr(od, name)
    with pytest.raises(TypeError):
        od[0] = pyopenms.MSSpectrum()
    with pytest.raises(TypeError):
        od[0, 0] = pyopenms.MSSpectrum()
    assert not hasattr(pyopenms.ImzMLImagingReader, "getSpectrum")  # a reader is not an experiment
    copied = copy.copy(od)
    assert copied.getGeometry().getRasterStamp() == od.getGeometry().getRasterStamp() and len(copied) == len(od)
    with pytest.raises(TypeError):
        pyopenms.OnDiscMSImagingExperiment(None)


def test_concurrent_calls_on_one_on_disc_experiment_equal_a_serial_run(tmp_path):
    # The calls release the interpreter lock, so the threads read the file at the same time; each iterator is used by one thread.
    spectra = [_spectrum(k, k % 3 + 1, k // 3 + 1) for k in range(9)]  # a 3 x 3 raster of 2000 peaks per spectrum
    for k, s in enumerate(spectra):
        j = np.arange(2000)
        s.set_peaks((100.0 + 0.25 * j + 0.01 * k, (j % 97 + k + 1).astype(np.float32)))
    od = pyopenms.FileHandler().openImagingExperiment(_store(tmp_path / "threads.imzML", spectra))
    windows = [pyopenms.PeakWindow.fromPpm(od[0][j].getMZ(), 100.0) for j in (0, 100, 1000)]

    def run():
        peaks = od.get_peaks(range(len(od)))
        stack = pyopenms.extractIonImages(od, windows).data_view().copy()
        spectra = [s.get_peaks()[0].sum() for s in od]
        pairs = [(k, s.size()) for k, s in od.iter_spectra([3, 1, 3], content=pyopenms.SpectrumContent.Peaks)]
        return peaks, stack, spectra, pairs

    expected = run()
    results = [[] for _ in range(8)]
    errors = []

    def worker(t):
        try:
            for _ in range(10):
                results[t].append(run())
        except Exception as e:  # reported below; a thread cannot fail the test itself
            errors.append(e)

    threads = [threading.Thread(target=worker, args=(t,)) for t in range(8)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    assert not errors
    assert [len(rounds) for rounds in results] == [10] * 8
    for rounds in results:
        for peaks, stack, spectra, pairs in rounds:
            assert all(np.array_equal(a, b) for a, b in zip(peaks, expected[0]))
            assert np.array_equal(stack, expected[1])
            assert spectra == expected[2] and pairs == expected[3]


@pytest.fixture(scope="module")
def big_imzml(tmp_path_factory) -> str:
    """An imzML file whose spectrum 0 has 2**21 peaks (one read takes tens of milliseconds) and spectra 1 and 2 one peak each."""
    big = _spectrum(0, 1, 1)
    big.set_peaks((np.linspace(100.0, 1000.0, 2**21), np.ones(2**21, dtype=np.float32)))
    return _store(tmp_path_factory.mktemp("big") / "big.imzML", [big, _spectrum(1, 2, 1), _spectrum(2, 3, 1)])


@pytest.fixture
def long_switch_interval():
    """Sets the switch interval to 100 s for the test: the interpreter then switches threads only when a thread releases the
    interpreter lock (in a blocking call or a released binding call) or ends, not after a time slice."""
    interval = sys.getswitchinterval()
    sys.setswitchinterval(100.0)
    try:
        yield
    finally:
        sys.setswitchinterval(interval)


def _start_and_look(target) -> tuple[bool, threading.Thread]:
    """Starts target in a thread and returns, as soon as this thread runs again, whether target had returned, and the thread.

    Used with long_switch_interval: this thread can only run again when the other thread releases the interpreter lock or ends.
    If target holds the lock throughout, the result is True; if it releases the lock for a call that takes long enough for this
    thread to wake, the result is False, and the other thread cannot return before this thread releases the lock. The caller
    joins the thread.
    """
    started = threading.Event()
    returned = False

    def run():
        nonlocal returned
        started.set()  # wakes this thread, which then waits for the lock
        target()
        returned = True

    thread = threading.Thread(target=run)
    thread.start()
    started.wait()
    return returned, thread


@pytest.mark.parametrize("call", [
    lambda e: e.get_peaks([0]),
    lambda e: pyopenms.extractIonImages(e, [pyopenms.PeakWindow(500.0, 600.0)]),
    lambda e: next(iter(e)),
    lambda e: e[0],
], ids=["get_peaks", "extractIonImages", "next", "getitem"])
def test_on_disc_calls_release_the_interpreter_lock_and_in_memory_calls_hold_it(big_imzml, long_switch_interval, call):
    errors = []

    def target(exp):
        try:
            call(exp)
        except Exception as e:  # reported below; a thread cannot fail the test itself
            errors.append(e)

    on_disc = pyopenms.FileHandler().openImagingExperiment(big_imzml)
    # returned is also True if the call ended before this thread woke; then try again. A call that holds the lock gives True
    # in every attempt.
    for _ in range(5):
        returned, thread = _start_and_look(lambda: target(on_disc))
        thread.join()
        assert not errors
        if not returned:
            break
    assert returned is False, "on disc"
    in_memory = pyopenms.FileHandler().openImagingExperiment(big_imzml, in_memory=True)
    returned, thread = _start_and_look(lambda: target(in_memory))
    thread.join()
    assert not errors
    assert returned is True, "in memory"


def test_second_thread_on_one_on_disc_iterator_gets_value_error(big_imzml, long_switch_interval):
    # If the busy check of the on-disc iterator is removed, two threads read one cursor at once; this ended the interpreter
    # with a segmentation fault in a mutation run, instead of failing the test.
    od = pyopenms.FileHandler().openImagingExperiment(big_imzml)
    for _ in range(5):  # the calls overlap unless this thread wakes only after the read of 2**21 peaks; then try again
        it = iter(od)
        first = []
        errors = []

        def target():
            try:
                first.append(next(it))
            except Exception as e:  # reported below; a thread cannot fail the test itself
                errors.append(e)

        returned, thread = _start_and_look(target)
        error = None
        try:
            if not returned:
                try:
                    next(it)  # the other thread is inside its read: this thread runs only while the lock is released
                except ValueError as e:
                    error = e
        finally:
            thread.join()
        assert not errors
        if returned:
            continue
        assert error is not None and "another thread" in str(error)
        assert first[0].size() == 2**21  # the first read completes
        assert [_k(s) for s in it] == [1, 2]  # and the remaining spectra are still read
        return
    pytest.fail("the two calls did not overlap in any attempt")


def test_on_disc_iterator_raises_again_for_a_spectrum_that_cannot_be_read(tmp_path):
    path = _store(tmp_path / "trunc.imzML", [_spectrum(k, k + 1, 1) for k in range(3)])
    ibd = tmp_path / "trunc.ibd"
    os.truncate(ibd, ibd.stat().st_size - 1)  # the last array in the file, of spectrum 2, is cut
    od = pyopenms.FileHandler().openImagingExperiment(path)
    it = iter(od)
    assert [_k(next(it)), _k(next(it))] == [0, 1]
    for _ in range(2):  # the failed spectrum is not skipped
        with pytest.raises(RuntimeError, match="from .ibd"):
            next(it)
    it = od.iter_spectra([2, 0])
    for _ in range(2):
        with pytest.raises(RuntimeError, match="from .ibd"):
            next(it)
