// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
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

    Supported are TripleTOF SWATH acquisitions: an MS1 experiment followed by MS2 experiments whose isolation
    windows are given by the SWATH method. Other acquisitions (for example data-dependent ones, where MS2
    experiments have no SWATH window) are refused with Exception::ParseError; convert those with the vendor
    tools (e.g. msconvert) to mzML. .wiff2 files are not supported.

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
      m/z values agree to well below 1 ppm.
    - Every spectrum has the meta value "total ion current" (MS:1000285) recorded for its scan in the scan index of
      the .wiff file (the value of the SCIEX software, not the sum of the centroid intensities).
    - MS2 spectra have one precursor with the centre of the SWATH window as m/z, half the window width as
      lower and upper isolation window offsets, activation method CID and, if the method records it, the meta
      value "collision energy" (eV).
    - The scan range of an experiment (if recorded) becomes the scan window of its spectra.
    - The ExperimentalSettings get a SourceFile ("ABI WIFF format", "WIFF nativeID format"), an instrument with
      one TOF mass analyzer and a DataProcessing entry ("OpenMS SCIEX WIFF reader", format conversion and peak
      picking) that every spectrum references. Polarity is not known and left unset.

    If the .wiff file has no TDCInfo stream, the TDC bin width of the TripleTOF 6600 (0.025 ns) is used and a
    warning is logged (once per load()/transform() call), since m/z may then be wrong for other instruments.

    This is a C++ port of the native SCIEX reader of andes (https://github.com/bigbio/andes, PR 627,
    crates/input/src/sciex, Apache-2.0), which follows the container, index and scan-block framing documented by
    Sigilweaver's OpenSXRaw project (Apache-2.0). Deliberate deviation from andes: an optional .wiff stream
    (TDCInfo, SWATHMethod, PeriodStream, ExperimentHeader, ExperimentHeaderEx, MassRangeEx) that exists but cannot
    be read because the container is corrupt raises Exception::ParseError, where andes treats it as absent and
    falls back to defaults (e.g. the default TDC bin width, which could mis-calibrate every m/z). Only a stream
    that does not exist is treated as absent. Also unlike andes, multi-sample and multi-period files and a .wiff.scan
    file with unindexed trailing data are refused (see above) instead of being read up to the end of the first sample.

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
