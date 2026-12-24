"""Tests for native Thermo RAW reading through FileHandler.

Reading a .raw file needs three things at run time: OpenMS built with
``WITH_THERMO_RAW=ON``, the openms-thermo-bridge managed assemblies (shipped
in ``pyopenms/share/OpenMS/openms_thermo_bridge/managed``), and a .NET 8 or
newer runtime on the machine. The real-data tests therefore only run when
``PYOPENMS_THERMO_RAW_TEST_FILE`` names a Thermo .raw file; the wheel CI sets
it to PNNL's Angiotensin_AllScans.raw and provides the runtime.

When the variable is set the tests must pass. A wheel that was built without
Thermo support, or that lacks the managed assemblies, is exactly what they are
meant to catch, so there is no feature-detection fallback here.
"""
import os
import re

import pytest
import pyopenms

RAW_FILE = os.environ.get("PYOPENMS_THERMO_RAW_TEST_FILE", "")

needs_raw_file = pytest.mark.skipif(
    not RAW_FILE,
    reason="PYOPENMS_THERMO_RAW_TEST_FILE not set",
)


def test_raw_extension_is_recognized():
    """.raw is typed as RAW regardless of WITH_THERMO_RAW, so tools can hand it
    to an external converter even without the in-process reader."""
    assert pyopenms.FileHandler.getTypeByFileName("run.raw") == pyopenms.FileTypes.RAW
    assert pyopenms.FileHandler.getTypeByFileName("run.RAW") == pyopenms.FileTypes.RAW


def test_managed_bridge_is_bundled_with_share():
    """The managed assemblies travel with share/OpenMS; if the share folder is
    present, the bridge files must be too, otherwise every .raw load fails at
    run time with 'Managed bridge runtime files are missing'."""
    share = os.environ.get("OPENMS_DATA_PATH", "")
    if not share or not os.path.isdir(share):
        pytest.skip("no OpenMS share directory available")
    managed = os.path.join(share, "openms_thermo_bridge", "managed")
    if not os.path.isdir(managed):
        if RAW_FILE:
            pytest.fail("PYOPENMS_THERMO_RAW_TEST_FILE is set but %s is missing" % managed)
        pytest.skip("no bundled Thermo bridge (WITH_THERMO_RAW=OFF or in-tree build)")
    for name in ("ThermoWrapperManaged.dll",
                 "ThermoWrapperManaged.runtimeconfig.json",
                 "ThermoFisher.CommonCore.RawFileReader.dll"):
        assert os.path.isfile(os.path.join(managed, name)), name
    # pyopenms/__init__.py hands this directory to the reader explicitly, so the
    # lookup does not depend on which share/ folder libOpenMS resolves on its own.
    assert os.path.samefile(os.environ.get("OPENMS_THERMO_MANAGED_DIR", ""), managed)


@needs_raw_file
def test_load_experiment_from_raw():
    """FileHandler dispatches .raw to ThermoRawFile: spectra, RTs, precursors
    and instrument metadata are populated from Angiotensin_AllScans.raw."""
    assert os.path.isfile(RAW_FILE), RAW_FILE

    exp = pyopenms.MSExperiment()
    pyopenms.FileHandler().loadExperiment(RAW_FILE, exp)

    # Angiotensin_AllScans.raw: 87 MS1 scans plus hundreds of MS2 scans.
    assert exp.getNrSpectra() > 1000
    assert len(exp.getSourceFiles()) == 1
    assert exp.getSourceFiles()[0].getNameOfFile() == os.path.basename(RAW_FILE)

    levels = [s.getMSLevel() for s in exp]
    assert levels.count(1) > 0
    assert sum(1 for level in levels if level >= 2) > 0

    rts = [s.getRT() for s in exp]
    assert rts == sorted(rts)

    ms1 = next(s for s in exp if s.getMSLevel() == 1)
    mz, intensity = ms1.get_peaks()
    assert len(mz) > 0
    assert len(mz) == len(intensity)

    ms2_with_precursor = [s for s in exp if s.getMSLevel() >= 2 and len(s.getPrecursors()) > 0]
    assert ms2_with_precursor
    assert ms2_with_precursor[0].getPrecursors()[0].getMZ() > 0.0

    # Instrument metadata is filled from the RAW header (Orbitrap, ESI).
    instrument = exp.getInstrument()
    assert len(instrument.getMassAnalyzers()) > 0
    assert len(instrument.getIonSources()) > 0


@needs_raw_file
def test_load_experiment_from_raw_applies_vendor_peak_picking():
    """FileHandler applies Thermo's peak picking, like FileConverter; ThermoRawFile
    keeps the scans as acquired unless its centroid option is set."""
    exp = pyopenms.MSExperiment()
    pyopenms.FileHandler().loadExperiment(RAW_FILE, exp)
    centroid = pyopenms.SpectrumSettings.SpectrumType.CENTROID
    assert all(s.getType() == centroid for s in exp)

    # Angiotensin_AllScans.raw has profile MS1 scans and centroided MS2 scans.
    acquired = pyopenms.MSExperiment()
    pyopenms.ThermoRawFile().load(RAW_FILE, acquired)
    assert [s.getNativeID() for s in acquired] == [s.getNativeID() for s in exp]
    profile = pyopenms.SpectrumSettings.SpectrumType.PROFILE
    ms1 = [(a, c) for a, c in zip(acquired, exp) if a.getMSLevel() == 1]
    assert ms1 and all(a.getType() == profile for a, _ in ms1)
    assert sum(c.size() for _, c in ms1) < sum(a.size() for a, _ in ms1)


@needs_raw_file
def test_load_experiment_from_raw_roundtrips_through_mzml(tmp_path):
    """An experiment read from RAW survives a store/load round trip through mzML."""
    exp = pyopenms.MSExperiment()
    pyopenms.FileHandler().loadExperiment(RAW_FILE, exp)

    out = str(tmp_path / "roundtrip.mzML")
    pyopenms.MzMLFile().store(out, exp)

    reloaded = pyopenms.MSExperiment()
    pyopenms.MzMLFile().load(out, reloaded)
    assert reloaded.getNrSpectra() == exp.getNrSpectra()
    assert reloaded[0].getMSLevel() == exp[0].getMSLevel()
    assert reloaded[0].getRT() == pytest.approx(exp[0].getRT())


# ---------------------------------------------------------------------------
# Public options and instrument-configuration API; independent of RAW fixtures.
# ---------------------------------------------------------------------------

def test_thermo_options():
    if not hasattr(pyopenms, "ThermoRawFile"):
        pytest.skip("OpenMS built without Thermo RAW support")
    reader = pyopenms.ThermoRawFile()
    options = reader.getOptions()
    assert options.preserve_trailers and options.instrument_methods and options.checksum
    assert not options.centroid
    options.centroid = options.charge_data = options.noise_data = options.all_detectors = True
    reader.setOptions(options)
    assert reader.getOptions().centroid
    assert reader.getOptions().all_detectors
    # ProgressLogger methods are bound explicitly
    reader.setLogType(pyopenms.LogType.NONE)
    assert reader.getLogType() == pyopenms.LogType.NONE


def test_thermo_selection_options():
    if not hasattr(pyopenms, "ThermoRawFile"):
        pytest.skip("OpenMS built without Thermo RAW support")
    options = pyopenms.ThermoRawFileOptions()
    assert options.first_scan == 0 and options.last_scan == 0
    assert options.rt_min == float("-inf") and options.rt_max == float("inf")
    assert options.precursor_mz_min == float("-inf") and options.precursor_mz_max == float("inf")
    assert options.ms_levels == []
    assert not options.metadata_only and not options.skip_chromatograms
    options.ms_levels = [2, 3]
    options.first_scan, options.last_scan = 10, 20
    options.rt_min, options.rt_max = 1.0, 2.0
    options.metadata_only = options.skip_chromatograms = True
    copy = pyopenms.ThermoRawFileOptions(options)
    assert copy.ms_levels == [2, 3]
    assert (copy.first_scan, copy.last_scan) == (10, 20)
    assert (copy.rt_min, copy.rt_max) == (1.0, 2.0)
    assert copy.metadata_only and copy.skip_chromatograms


@needs_raw_file
def test_raw_selection_matches_full_load():
    """Selected scans are the same as in a full load, precursors included."""
    options = pyopenms.ThermoRawFileOptions()
    options.centroid = True
    options.checksum = False
    reader = pyopenms.ThermoRawFile()
    reader.setOptions(options)
    full = pyopenms.MSExperiment()
    reader.load(RAW_FILE, full)

    options.ms_levels = [2]
    options.skip_chromatograms = True
    reader.setOptions(options)
    ms2 = pyopenms.MSExperiment()
    reader.load(RAW_FILE, ms2)
    expected = [s for s in full if s.getMSLevel() == 2]
    assert ms2.getNrSpectra() == len(expected) > 0
    assert ms2.getNrChromatograms() == 0
    for got, want in zip(ms2, expected):
        assert got.getNativeID() == want.getNativeID()
        assert got.getPrecursors()[0].getMZ() == want.getPrecursors()[0].getMZ()
        assert got.getPrecursors()[0].getIntensity() == want.getPrecursors()[0].getIntensity()
        assert got.size() == want.size()

    options.ms_levels = []
    options.metadata_only = True
    reader.setOptions(options)
    headers = pyopenms.MSExperiment()
    reader.load(RAW_FILE, headers)
    assert headers.getNrSpectra() == full.getNrSpectra()
    assert all(s.size() == 0 for s in headers)


def test_instrument_configurations():
    experiment = pyopenms.MSExperiment()
    instrument = pyopenms.Instrument()
    instrument.setName("Orbitrap Astral")
    experiment.setInstrumentConfigurations({"astral": instrument})
    configurations = experiment.getInstrumentConfigurations()
    assert configurations["astral"].getName() == "Orbitrap Astral"

    instrument.setName("changed input")
    assert experiment.getInstrumentConfigurations()["astral"].getName() == "Orbitrap Astral"
    configurations["astral"].setName("changed copy")
    assert experiment.getInstrumentConfigurations()["astral"].getName() == "Orbitrap Astral"
    with pytest.raises(TypeError):
        experiment.setInstrumentConfigurations({"invalid": None})
    experiment.setInstrumentConfigurations({})
    assert experiment.getInstrumentConfigurations() == {}


def _same_spectrum(got, want):
    assert got.getNativeID() == want.getNativeID()
    assert got.getRT() == want.getRT()
    assert got.getMSLevel() == want.getMSLevel()
    assert got.size() == want.size()
    assert got == want


def _centroid_options():
    options = pyopenms.ThermoRawFileOptions()
    options.centroid = True
    options.checksum = False
    return options


def _load(options):
    reader = pyopenms.ThermoRawFile()
    reader.setOptions(options)
    experiment = pyopenms.MSExperiment()
    reader.load(RAW_FILE, experiment)
    return experiment


@needs_raw_file
def test_raw_transform_matches_load():
    """ThermoRawFile.transform streams the same spectra and chromatograms as load()."""

    class Collector:
        def __init__(self):
            self.expected = None
            self.settings = None
            self.spectra = []
            self.chromatograms = []

        def setExpectedSize(self, nr_spectra, nr_chromatograms):
            self.expected = (nr_spectra, nr_chromatograms)

        def setExperimentalSettings(self, settings):
            self.settings = settings

        def consumeSpectrum(self, spectrum):
            self.spectra.append(pyopenms.MSSpectrum(spectrum))

        def consumeChromatogram(self, chromatogram):
            self.chromatograms.append(pyopenms.MSChromatogram(chromatogram))

    options = _centroid_options()
    full = _load(options)
    reader = pyopenms.ThermoRawFile()
    reader.setOptions(options)
    collector = Collector()
    reader.transform(RAW_FILE, collector)
    assert collector.settings is not None
    assert len(collector.spectra) == full.getNrSpectra() > 0
    assert len(collector.chromatograms) == full.getNrChromatograms()
    for got, want in zip(collector.spectra, full):
        _same_spectrum(got, want)


@needs_raw_file
def test_raw_random_access_matches_load():
    """OnDiscThermoRawExperiment.getSpectrum(i) is the i-th spectrum of load(),
    also for an MS2-only selection and in reverse order."""
    for ms_levels in ([], [2]):
        options = _centroid_options()
        options.ms_levels = ms_levels
        full = _load(options)
        experiment = pyopenms.OnDiscThermoRawExperiment()
        assert not experiment.isOpen()
        experiment.openFile(RAW_FILE, options)
        assert experiment.isOpen()
        assert experiment.getFilename() == RAW_FILE
        assert experiment.getOptions().ms_levels == ms_levels
        assert len(experiment) == experiment.size() == experiment.getNrSpectra() == full.getNrSpectra() > 0
        assert experiment.getNrChromatograms() == full.getNrChromatograms()
        assert experiment.isSortedByRT()
        for i in reversed(range(len(experiment))):
            want = full[i]
            _same_spectrum(experiment.getSpectrum(i), want)
            assert experiment.getSpectrumRT(i) == want.getRT()
            assert experiment.getSpectrumMSLevel(i) == want.getMSLevel()
            assert experiment.getSpectrumNativeID(i) == want.getNativeID()
            scan = experiment.getScanNumber(i)
            assert want.getNativeID().endswith("scan=%d" % scan)
            assert experiment.getSpectrumIndexByScanNumber(scan) == i
            meta = experiment.getSpectrumMetadata(i)
            assert meta.size() == 0
            assert meta.getNativeID() == want.getNativeID()
            assert meta.getRT() == want.getRT()
        _same_spectrum(experiment[-1], full[full.getNrSpectra() - 1])
        with pytest.raises(IndexError):
            experiment[len(experiment)]
        for got, want in zip(experiment, full):
            _same_spectrum(got, want)
        native_id = full[0].getNativeID()
        _same_spectrum(experiment.getSpectrumByNativeId(native_id), full[0])
        for c in range(experiment.getNrChromatograms()):
            assert experiment.getChromatogram(c) == full.getChromatogram(c)
        settings = experiment.getExperimentalSettings()
        assert settings.getInstrument().getName() == full.getInstrument().getName()


@needs_raw_file
def test_raw_random_access_rt_lookup():
    options = _centroid_options()
    experiment = pyopenms.OnDiscThermoRawExperiment()
    experiment.openFile(RAW_FILE, options)
    n = len(experiment)
    rts = [experiment.getSpectrumRT(i) for i in range(n)]
    assert experiment.findFirstRT(float("-inf")) == 0
    assert experiment.findFirstRT(rts[-1] + 1.0) == n
    middle = rts[n // 2]
    first = experiment.findFirstRT(middle)
    assert rts[first] >= middle
    assert first == 0 or rts[first - 1] < middle
    # a copy shares the index and reads through its own handle
    copy = pyopenms.OnDiscThermoRawExperiment(experiment)
    _same_spectrum(copy.getSpectrum(first), experiment.getSpectrum(first))


@needs_raw_file
def test_activation_values_have_the_right_meaning(tmp_path):
    """RawFileReader returns one number per reaction without a unit: the NCE (percent) for HCD/CID, but the
    reaction time (ms) for ETD. Neither may be reported as a collision energy in eV, also not after mzML."""
    exp = pyopenms.MSExperiment()
    pyopenms.FileHandler().loadExperiment(RAW_FILE, exp)
    out = str(tmp_path / "energies.mzML")
    pyopenms.MzMLFile().store(out, exp)
    reloaded = pyopenms.MSExperiment()
    pyopenms.MzMLFile().load(out, reloaded)

    for run in (exp, reloaded):
        seen = set()
        for s in run:
            if s.getMSLevel() < 2:
                continue
            # e.g. "FTMS + p NSI sa Full ms2 ...@etd53.99@hcd30.00 [...]"
            values = re.findall(r"@([a-z]+)([\d.]+)", s.getMetaValue("filter string"))
            p = s.getPrecursors()[0]
            assert not p.metaValueExists("collision energy")
            assert not p.metaValueExists("supplemental collision energy")
            for i, (activation, value) in enumerate(values):
                name = "ETD reaction time" if activation == "etd" else "normalized collision energy"
                key = name if i == 0 else "supplemental " + name
                assert p.metaValueExists(key), (s.getNativeID(), key)
                assert abs(float(p.getMetaValue(key)) - float(value)) < 0.01
            seen.add(tuple(a for a, _ in values))
        assert seen == {("hcd",), ("etd",), ("etd", "hcd"), ("etd", "cid")}
