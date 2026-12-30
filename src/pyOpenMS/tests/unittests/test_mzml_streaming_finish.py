"""Streaming mzML can report write failures only if the caller explicitly finishes."""

import pyopenms as oms
import pytest


def test_finish_preserves_spectra_and_chromatograms(tmp_path):
    path = tmp_path / "mixed.mzML"
    writer = oms.PlainMSDataWritingConsumer(str(path))
    writer.setExpectedSize(1, 1)
    spec = oms.MSSpectrum()
    spec.setMSLevel(1)
    spec.setNativeID("scan=1")
    spec.set_peaks(([104.5], [12.0]))
    writer.consumeSpectrum(spec)
    chrom = oms.MSChromatogram()
    chrom.setNativeID("TIC")
    chrom.set_peaks(([1.0], [12.0]))
    writer.consumeChromatogram(chrom)
    writer.finish()
    first = path.read_bytes()
    writer.finish()
    assert path.read_bytes() == first
    exp = oms.MSExperiment()
    oms.MzMLFile().load(str(path), exp)
    assert exp.getNrSpectra() == exp.getNrChromatograms() == 1
    assert exp.getSpectrum(0).get_peaks()[0].tolist() == [104.5]
    assert exp.getChromatogram(0).get_peaks()[1].tolist() == [12.0]


def test_finish_without_peaks_preserves_settings(tmp_path):
    path = tmp_path / "empty.mzML"
    writer = oms.PlainMSDataWritingConsumer(str(path))
    writer.setExperimentalSettings(oms.ExperimentalSettings())
    writer.finish()
    exp = oms.MSExperiment()
    oms.MzMLFile().load(str(path), exp)
    assert exp.getNrSpectra() == exp.getNrChromatograms() == 0


def test_finish_reports_unwritable_output_on_each_attempt(tmp_path):
    parent = tmp_path / "regular-file"
    parent.touch()
    writer = oms.PlainMSDataWritingConsumer(str(parent / "output.mzML"))
    for _ in range(2):
        with pytest.raises((OSError, RuntimeError), match="output.mzML"):
            writer.finish()


def test_noop_finish_needs_no_output_file():
    writer = oms.NoopMSDataWritingConsumer("")
    writer.finish()
    writer.finish()
