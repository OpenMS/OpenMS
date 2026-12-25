"""Tests for the SciexWiffFile bindings (native SCIEX TripleTOF SWATH .wiff reader).

The class is only exposed when OpenMS was built with ``WITH_SCIEX_WIFF=ON`` (the
default), so every test feature-detects via ``hasattr(pyopenms, "SciexWiffFile")``.
The real-data tests additionally need the ``SCIEX_WIFF_TEST_DATA`` environment
variable (a .wiff file with its .wiff.scan next to it; set by CMake when the
configure-time path was given), mirroring the C++ ``SciexWiffFile_test``.
"""
import os
import types

import pytest
import pyopenms

pytestmark = pytest.mark.skipif(
    not hasattr(pyopenms, "SciexWiffFile"),
    reason="pyOpenMS built without WITH_SCIEX_WIFF",
)

needs_wiff_data = pytest.mark.skipif(
    not os.environ.get("SCIEX_WIFF_TEST_DATA"),
    reason="SCIEX_WIFF_TEST_DATA not set",
)

# the first 8 bytes of every Compound File Binary (OLE2) file
CFB_SIGNATURE = bytes([0xD0, 0xCF, 0x11, 0xE0, 0xA1, 0xB1, 0x1A, 0xE1])


def test_scan_file_path():
    assert pyopenms.SciexWiffFile.scanFilePath("run.wiff") == "run.wiff.scan"
    assert pyopenms.SciexWiffFile.scanFilePath("/data/run 1.wiff") == "/data/run 1.wiff.scan"


def test_is_wiff_missing_file():
    # never raises, not even for a path that does not exist
    assert pyopenms.SciexWiffFile.isWiff("/this/path/does/not/exist.wiff") is False
    assert pyopenms.SciexWiffFile.isWiff("") is False


def test_is_wiff_by_content_and_extension(tmp_path):
    not_cfb = tmp_path / "plain.wiff"
    not_cfb.write_bytes(b"not a compound file at all")
    assert pyopenms.SciexWiffFile.isWiff(str(not_cfb)) is False

    cfb = tmp_path / "signature.wiff"
    cfb.write_bytes(CFB_SIGNATURE + bytes(504))
    assert pyopenms.SciexWiffFile.isWiff(str(cfb)) is True

    # the CFB signature alone is not enough: the extension must be .wiff
    other = tmp_path / "signature.xls"
    other.write_bytes(CFB_SIGNATURE + bytes(504))
    assert pyopenms.SciexWiffFile.isWiff(str(other)) is False


def test_file_type_by_name():
    assert pyopenms.FileHandler.getTypeByFileName("run.wiff") == pyopenms.FileType.WIFF
    assert pyopenms.FileTypes.typeToName(pyopenms.FileType.WIFF) == "wiff"


def test_load_missing_file_raises():
    f = pyopenms.SciexWiffFile()
    exp = pyopenms.MSExperiment()
    with pytest.raises(Exception):
        f.load("/this/path/does/not/exist.wiff", exp)


def test_metadata_only_flag():
    f = pyopenms.SciexWiffFile()
    assert f.getMetadataOnly() is False
    f.setMetadataOnly(True)
    assert f.getMetadataOnly() is True
    f.setMetadataOnly(False)
    assert f.getMetadataOnly() is False


@needs_wiff_data
def test_load_real_data():
    path = os.environ["SCIEX_WIFF_TEST_DATA"]
    assert pyopenms.SciexWiffFile.isWiff(path)
    assert os.path.exists(pyopenms.SciexWiffFile.scanFilePath(path))

    f = pyopenms.SciexWiffFile()
    exp = pyopenms.MSExperiment()
    f.load(path, exp)
    assert exp.getNrSpectra() > 0

    levels = set()
    for spectrum in exp:
        levels.add(spectrum.getMSLevel())
        assert spectrum.getType() == pyopenms.SpectrumSettings.SpectrumType.CENTROID
        assert spectrum.getNativeID().startswith("sample=1 period=1 cycle=")
    assert levels <= {1, 2}
    assert 2 in levels  # SWATH MS2

    sources = exp.getSourceFiles()
    assert len(sources) == 1
    assert (sources[0].getNativeIDTypeAccession() == "MS:1000770"
            or sources[0].getNativeIDType() == "WIFF nativeID format")


@needs_wiff_data
def test_transform_real_data():
    path = os.environ["SCIEX_WIFF_TEST_DATA"]

    class Counter:
        def __init__(self):
            self.expected = None
            self.spectra = 0
            self.settings = False

        def setExpectedSize(self, nr_spectra, nr_chromatograms):
            self.expected = nr_spectra

        def setExperimentalSettings(self, settings):
            self.settings = True

        def consumeSpectrum(self, spectrum):
            self.spectra += 1

        def consumeChromatogram(self, chromatogram):
            pass

    counter = Counter()
    pyopenms.SciexWiffFile().transform(path, counter)
    assert counter.settings
    assert counter.spectra > 0
    assert counter.expected == counter.spectra


@needs_wiff_data
@pytest.mark.parametrize("callback", ["setExpectedSize", "setExperimentalSettings", "consumeSpectrum"])
def test_transform_keeps_the_exception_of_the_consumer(callback):
    """What the consumer raises reaches the caller as it was raised (#10953)."""
    error = ValueError("a distinctive message")

    def raise_error(*args):
        raise error

    names = ("setExpectedSize", "setExperimentalSettings", "consumeSpectrum", "consumeChromatogram")
    consumer = types.SimpleNamespace(**{name: lambda *args: None for name in names})
    setattr(consumer, callback, raise_error)
    with pytest.raises(ValueError) as excinfo:
        pyopenms.SciexWiffFile().transform(os.environ["SCIEX_WIFF_TEST_DATA"], consumer)
    assert excinfo.value is error


@needs_wiff_data
def test_load_real_data_metadata_only():
    path = os.environ["SCIEX_WIFF_TEST_DATA"]
    f = pyopenms.SciexWiffFile()
    f.setMetadataOnly(True)
    exp = pyopenms.MSExperiment()
    f.load(path, exp)
    assert exp.getNrSpectra() > 0
    has_precursor = False
    for spectrum in exp:
        assert spectrum.size() == 0
        assert spectrum.metaValueExists("total ion current")
        if spectrum.getMSLevel() == 2:
            assert len(spectrum.getPrecursors()) == 1
            has_precursor = True
    assert has_precursor
