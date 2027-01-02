"""Explicit mzML finalization reports write failures to the caller."""

import pyopenms as oms
import pytest


def test_finalize_preserves_spectra_and_chromatograms(tmp_path):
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
    writer.finalize()
    first = path.read_bytes()
    writer.finalize()
    assert path.read_bytes() == first
    exp = oms.MSExperiment()
    oms.MzMLFile().load(str(path), exp)
    assert exp.getNrSpectra() == exp.getNrChromatograms() == 1
    assert exp.getSpectrum(0).get_peaks()[0].tolist() == [104.5]
    assert exp.getChromatogram(0).get_peaks()[1].tolist() == [12.0]


def test_finalize_without_peaks_preserves_settings(tmp_path):
    path = tmp_path / "empty.mzML"
    writer = oms.PlainMSDataWritingConsumer(str(path))
    writer.setExperimentalSettings(oms.ExperimentalSettings())
    writer.finalize()
    exp = oms.MSExperiment()
    oms.MzMLFile().load(str(path), exp)
    assert exp.getNrSpectra() == exp.getNrChromatograms() == 0


def test_finalize_reports_unwritable_output_on_each_attempt(tmp_path):
    parent = tmp_path / "regular-file"
    parent.touch()
    writer = oms.PlainMSDataWritingConsumer(str(parent / "output.mzML"))
    for _ in range(2):
        with pytest.raises((OSError, RuntimeError), match="output.mzML"):
            writer.finalize()


def test_noop_finalize_needs_no_output_file(capfd):
    writer = oms.NoopMSDataWritingConsumer("")
    writer.finalize()
    writer.finalize()
    del writer
    assert "incomplete" not in capfd.readouterr().err


def test_destructor_reports_errors_only_without_explicit_finalization(tmp_path, capfd):
    parent = tmp_path / "regular-file"
    parent.touch()
    path = str(parent / "failed.mzML")

    writer = oms.PlainMSDataWritingConsumer(path)
    writer.setExperimentalSettings(oms.ExperimentalSettings())
    del writer
    assert capfd.readouterr().err.count(path) == 1

    writer = oms.PlainMSDataWritingConsumer(path)
    writer.setExperimentalSettings(oms.ExperimentalSettings())
    with pytest.raises((OSError, RuntimeError), match="failed.mzML"):
        writer.finalize()
    del writer
    assert path not in capfd.readouterr().err
