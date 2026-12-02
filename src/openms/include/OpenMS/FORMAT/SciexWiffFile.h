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
    (MS2 experiments without a SWATH window), runs without SWATH windows, experiments whose scan type is not
    MS1 or SWATH MS2 (e.g. QTRAP MRM or SIM, QSTAR product ion scans), and runs without a plausible TOF
    calibration (QTRAP and triple-quadrupole instruments, which have no TOFCalibrationData stream or only a
    placeholder in it). Convert those with the vendor tools (e.g. msconvert) to mzML. .wiff2 files are not
    supported.

    Only single-sample, single-period files are supported. A .wiff file holding several samples (storages
    <tt>/SampleSubtree/Sample2</tt>, ...), acquisition methods or periods (<tt>Period1</tt>, ...), or a .wiff.scan
    file with data after the last block of the scan index, is refused with Exception::ParseError rather than
    silently converted with only its first sample; convert such files with msconvert, which writes each sample to
    its own mzML file. Further device methods (LC pumps, ADC channels) are normal and accepted.

    Output:
    - All spectra (MS1 and MS2) in acquisition order, retention time in seconds, native IDs
      "sample=1 period=1 cycle=<c> experiment=<e>" (1-based; WIFF nativeID format, MS:1000770).
    - Spectra are always centroided (type CENTROID). The reader decodes the TOF profile and centroids it with
      the algorithm of andes. @b Note: peak intensities are trapezoid areas of the profile peaks (counts times
      m/z width), not the centroid intensities written by the SCIEX software or by msconvert; they correlate
      with those (Pearson r of the log intensities about 0.91 on PXD030304) but are on a different scale.
      m/z values: andes reports a median difference of 0.09 ppm to the SCIEX converter over the 99.5% of peaks
      matched within 40 ppm (PXD030304); the output of this port was bit-identical to that of andes (m/z and
      intensity of all peaks) on the PXD030304 run 007L9 in our validation.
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
    - An optional .wiff stream (TDCInfo, SWATHMethod, PeriodStream, ExperimentHeader, ExperimentHeaderEx,
      MassRangeEx) that exists but cannot be read because the container is corrupt raises Exception::ParseError,
      where andes treats it as absent and falls back to defaults (e.g. the default TDC bin width, which could
      mis-calibrate every m/z). Only a stream that does not exist is treated as absent.
    - Multi-sample, multi-acquisition-method and multi-period files are refused (see above) instead of being read
      as if they held only the first sample.
    - A .wiff.scan file with unindexed data after the last block of the scan index (or after its header if every
      scan index record is empty) is refused, and so is a last block cut short by more than its 4-byte end marker
      and a scan index record of fewer than 8 bytes (no room for the base tick and the end marker of a block).
    - Scan index records whose .wiff.scan blocks overlap are refused with Exception::ParseError.
    - Runs without SWATH isolation windows (e.g. MS1-only runs, which andes reads), runs whose first experiment
      is an MS2 experiment or that have an MS1 experiment after the first, and runs whose number of MS2
      experiments differs from the number of SWATH windows are refused.
    - An experiment whose ExperimentHeader has a scan type other than 1 (MS1) or 2 (SWATH MS2) is refused; andes
      assigns such experiments an MS level by position. A default TOF calibration that is not plausible (e.g. the
      placeholder a = b = 1.7e+307 of the 4000 QTRAP, which andes accepts and reads as empty MS1 spectra) is
      refused like a missing one, and an implausible per-scan calibration record falls back to the default
      calibration (andes uses it).
    - A scan block that ends inside a token raises Exception::ParseError (andes emits the partial spectrum).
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
