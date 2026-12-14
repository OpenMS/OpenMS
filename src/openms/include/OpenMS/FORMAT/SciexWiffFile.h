// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause AND Apache-2.0
// Contains code ported from andes (https://github.com/bigbio/andes, Copyright 2026 The andes authors),
// licensed under the Apache License 2.0; see cmake/third_party_licenses/andes. Modified for OpenMS.
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/config.h>

#ifdef WITH_SCIEX_WIFF

#include <OpenMS/CONCEPT/ProgressLogger.h>
#include <OpenMS/KERNEL/MSExperiment.h>

#include <string>

namespace OpenMS
{
  namespace Interfaces
  {
    class IMSDataConsumer;
  }

  /**
    @brief Native reader for SCIEX TripleTOF SWATH (DIA) runs stored as a .wiff file and its paired .wiff.scan file.

    The .wiff file is a Compound File Binary (OLE2) container holding the scan index, the TOF calibration and the
    acquisition method; the spectra are in the .wiff.scan file next to it (same name plus ".scan"). Both files
    must be present. No vendor library is needed: the format is decoded natively (see Internal::SciexWiffDecoder
    for the byte-level details).

    Supported are TripleTOF SWATH acquisitions: an MS1 experiment followed by one MS2 experiment per isolation
    window of the SWATH method. Other acquisitions are refused with Exception::ParseError: data-dependent ones
    (MS2 experiments without a SWATH window, e.g. QSTAR IDA runs), runs without SWATH windows, experiments whose
    scan type is not TOF MS or TOF product ion (e.g. QTRAP MRM or SIM), and runs without a plausible TOF
    calibration (QTRAP and triple-quadrupole instruments, which have no TOFCalibrationData stream or only a
    placeholder in it). Convert those with the vendor tools (e.g. msconvert) to mzML. .wiff2 files are not
    supported.

    Only single-sample, single-period files are supported. A .wiff file holding several samples (storages
    <tt>/SampleSubtree/Sample2</tt>, ...), acquisition methods or periods (<tt>Period1</tt>, ...), or a .wiff.scan
    file with data after the last block of the scan index, is refused with Exception::ParseError rather than
    silently converted with only its first sample; convert such files with msconvert, which writes each sample to
    its own mzML file. Further device methods (LC pumps, ADC channels) are normal and accepted.

    The scan index of the .wiff file does not record the experiment of a scan: scan k belongs to experiment k modulo
    the number of experiments of the cycle. A scan index that does not match the .wiff.scan file (gaps or overlaps
    between the blocks), a TOF calibration table with another number of scans, or retention times that do not repeat
    with the cycle (signs of a missing scan index record, which would put every later scan into the wrong SWATH
    window) are refused with Exception::ParseError. A missing record of a non-empty scan, and any missing record of a
    run with per-scan TOF calibration records (as PXD030304 007L9), is always detected. A missing record of an empty
    scan in a run without per-scan calibration records is only seen through the retention-time pattern and may go
    undetected, in particular with fewer than 5 experiments per cycle (one to three SWATH windows), without distinct
    scan timings, or after the last MS1 scan of the run (see Internal::SciexWiffDecoder::checkCyclePattern()).

    Output:
    - All spectra (MS1 and MS2) in acquisition order, retention time in seconds, native IDs
      "sample=1 period=1 cycle=<c> experiment=<e>" (1-based; WIFF nativeID format, MS:1000770).
    - Spectra are always centroided (type CENTROID). The reader decodes the TOF profile and centroids it with
      the algorithm of andes. @b Note: peak intensities are trapezoid areas of the profile peaks (counts times
      m/z width), not the centroid intensities written by the SCIEX software or by msconvert; they correlate
      with those (Pearson r of the log intensities about 0.91 on PXD030304) but are on a different scale.
      m/z values: andes reports that 99.5% of the peaks written by the SCIEX converter have a native peak within
      40 ppm, with a median difference of 0.09 ppm (PXD030304); the output of this port was bit-identical to that
      of andes (m/z and intensity of all peaks) on the PXD030304 run 007L9 in our validation.
    - Profile samples that have no other sample within 20 TDC ticks (an isolated single TDC bin) give no centroid
      (Internal::SciexWiffDecoder::MIN_CLUSTER_POINTS = 2; andes behaves the same). These are mostly single-ion
      hits; on PXD030304 run 007L9 they hold about 42% of the MS2 and 5% of the MS1 detector counts, which no
      peak of the output represents, so very low-abundance fragments may be missing.
    - Every spectrum has the meta value "total ion current" (MS:1000285): the TIC that the acquisition software
      recorded for the scan in the scan index of the .wiff file. It is @b not the sum of the centroid intensities
      and is on a different intensity scale (the centroid intensities are trapezoid areas): on PXD030304 007L9 it
      is roughly 300 times (MS1) to 550 times (MS2, median) that sum. Do not mix it with peak intensities, e.g.
      to compute intensity fractions; use MSSpectrum::calculateTIC() for a TIC on the scale of the peaks.
    - MS2 spectra have one precursor with the centre of the SWATH window as m/z, half the window width as
      lower and upper isolation window offsets, activation method HCD (written as MS:1000422 "beam-type
      collision-induced dissociation", as msconvert does for these QqTOF instruments) and, if the method
      records it, the meta value "collision energy" (eV).
    - The scan range of an experiment (if recorded) becomes the scan window of its spectra.
    - The ExperimentalSettings get a SourceFile ("ABI WIFF format", "WIFF nativeID format"), an instrument with
      one TOF mass analyzer and a DataProcessing entry ("OpenMS SCIEX WIFF reader", format conversion and peak
      picking) that every spectrum references. Polarity is not known and left unset.

    If the .wiff file has no TDCInfo stream, the TDC bin width of the TripleTOF 6600 (0.025 ns) is used and a
    warning is logged (once per load()/transform() call), since m/z may then be wrong for other instruments.

    This is a C++ port of the native SCIEX reader of andes (https://github.com/bigbio/andes, PR 627,
    crates/input/src/sciex, Apache-2.0), which follows the container, index and scan-block framing documented by
    Sigilweaver's OpenSXRaw project (Apache-2.0). Deliberate deviations from andes (on well-formed single-sample
    SWATH runs, only the last two change the output; the peaks are the same as long as both readers use the same
    calibration, i.e. unless a per-scan calibration record is implausible and OpenMS falls back to the default
    calibration; on PXD030304 run 007L9 all 165,069 records are plausible and the peaks are bit-identical):
    - The .wiff.scan framing: a block is read at 44 + offset as <tt>[ff ff ff ff][base tick][tokens][1 to 4 bytes
      0xff padding]</tt> and decoded up to its padding, where andes reads it at 48 + offset and stops at the next
      <tt>ff ff ff ff</tt>. Both give the same peaks on well-formed files; with exact block ends, a block that does
      not start with its marker, ends inside a token or whose ticks pass the uint32 range raises
      Exception::ParseError (andes emits the partial spectrum).
    - An optional .wiff stream (TDCInfo, SWATHMethod, PeriodStream, ExperimentHeader, ExperimentHeaderEx,
      MassRangeEx) that exists but cannot be read because the container is corrupt raises Exception::ParseError,
      where andes treats it as absent and falls back to defaults (e.g. the default TDC bin width, which could
      mis-calibrate every m/z). Only a stream that does not exist is treated as absent.
    - Multi-sample, multi-acquisition-method and multi-period files are refused (see above) instead of being read
      as if they held only the first sample.
    - The scan index must tile the .wiff.scan file: blocks that overlap, leave a gap, run past the end of the file
      or leave unindexed data after the last block (or after the header if every scan index record is empty), and
      scan index records of fewer than 8 bytes (no room for the block marker and the base tick) are refused.
    - A TOF calibration table whose number of records differs from the scan index, and a scan index whose retention
      times do not repeat with the cycle, are refused (see above).
    - Runs without SWATH isolation windows (e.g. MS1-only runs, which andes reads), runs whose first experiment
      is an MS2 experiment or that have an MS1 experiment after the first, and runs whose number of MS2
      experiments differs from the number of SWATH windows are refused.
    - The MS level comes from the scan type of the ExperimentHeader (TOF MS: MS1, TOF product ion: MS2), and an
      experiment of another scan type (e.g. MRM or SIM) is refused; andes reads the number of mass ranges of the
      experiment as its MS level (1 or 2 on TripleTOF SWATH runs) and assigns other experiments an MS level by
      position. A default TOF calibration that is not plausible (e.g. the placeholder a = b = 1.7e+307 of the
      4000 QTRAP, which andes accepts and reads as empty MS1 spectra) is refused like a missing one, and an
      implausible per-scan calibration record falls back to the default calibration (andes uses it).
    - A SWATHMethod stream shorter than its 40-byte header raises Exception::ParseError (andes: no windows).
    - The scan window is read from the f64 pair at bytes 0x42/0x4A of ExperimentHeaderEx; andes reads 0x3A/0x42,
      which gives a denormal lower limit (e.g. 3.18e-313 to 350 instead of 350 to 1250 on PXD030304 007L9 MS1).
    - MS2 activation is beam-type CID (MS:1000422, as msconvert writes) instead of the generic CID of andes.

    @ingroup FileIO
  */
  class OPENMS_DLLAPI SciexWiffFile :
    public ProgressLogger
  {
  public:
    /// Default constructor
    SciexWiffFile();

    /// Destructor
    ~SciexWiffFile() override;

    /**
      @brief Reads all spectra of the run into @p exp (replacing its contents).

      @param[in] wiff_path Path of the .wiff file; the .wiff.scan file must be next to it
      @param[out] exp The experiment, with ExperimentalSettings as described in the class documentation

      @exception Exception::FileNotFound if the .wiff or .wiff.scan file does not exist
      @exception Exception::FileNotReadable if a file cannot be opened
      @exception Exception::ParseError if the files are malformed or the acquisition is not supported
    */
    void load(const std::string& wiff_path, MSExperiment& exp);

    /**
      @brief Streams all spectra of the run to @p consumer.

      Calls consumer->setExpectedSize(number of spectra, 0), consumer->setExperimentalSettings() and then
      consumer->consumeSpectrum() for every spectrum in acquisition order.

      @exception Exception::FileNotFound if the .wiff or .wiff.scan file does not exist
      @exception Exception::FileNotReadable if a file cannot be opened
      @exception Exception::ParseError if the files are malformed or the acquisition is not supported
    */
    void transform(const std::string& wiff_path, Interfaces::IMSDataConsumer* consumer);

    /**
      @brief Cheap check whether @p path looks like a SCIEX .wiff file: it has the extension ".wiff"
      (case-insensitive) and starts with the 8-byte Compound File Binary signature. Never throws.

      Only these two things are checked, so true does not mean that load() succeeds: it may still fail for a
      missing .wiff.scan file, a non-SWATH (e.g. data-dependent) acquisition, a .wiff of another instrument or a
      truncated or corrupt container.
    */
    static bool isWiff(const std::string& path) noexcept;

    /// Path of the .wiff.scan file paired with @p wiff_path (@p wiff_path + ".scan")
    static std::string scanFilePath(const std::string& wiff_path);

    /**
      @brief When true, load()/transform() emit every spectrum with all metadata (RT, MS level, native ID,
      precursor/isolation window, collision energy, total ion current, scan window) but without peaks: the
      .wiff.scan blocks are not decoded or centroided. The .wiff.scan file must still exist and its layout is still
      checked. Default false.
    */
    void setMetadataOnly(bool metadata_only);

    /// Whether only metadata (no peaks) is read (see setMetadataOnly())
    bool getMetadataOnly() const;

  private:
    bool metadata_only_ = false; ///< see setMetadataOnly()
  };
} // namespace OpenMS

#endif // WITH_SCIEX_WIFF
