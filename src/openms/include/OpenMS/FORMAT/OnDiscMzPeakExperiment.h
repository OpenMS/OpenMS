// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Oliver Kohlbacher $
// $Authors: Oliver Kohlbacher $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/FORMAT/OPTIONS/PeakFileOptions.h>
#include <OpenMS/KERNEL/IMSExperimentRandomAccess.h>

#include <memory>
#include <string>

namespace OpenMS
{
  /**
    @brief Random access to the spectra of an mzPeak run without loading it.

    openFile() opens the archive and reads what selecting and decoding spectra needs (the spectrum metadata map that
    MzPeakFile reads before its first spectrum); getSpectrum() then decodes one spectrum on request, in any order, and
    gives the spectrum MzPeakFile::transform() hands to its consumer for it with the same options: the same peaks and
    the same metadata, meta values included (MzPeakFile::load() gives the same spectra and then updates their ranges).
    The rest of the spectrum metadata (CV parameters, filter strings, activation) is read for all spectra once, with
    the first spectrum asked for.

    The options select and shape the spectra as for MzPeakFile: the scan-level options (MS levels, RT range, precursor
    m/z range) define which spectra are indexed, and spectrum indices refer to the selected spectra; the peak-level
    options (m/z and intensity range) filter the peaks; PeakFileOptions::setSkipPeaksMSLevels(),
    setFillData(false) and setMetadataOnly() leave the peaks out as they do there. An ion mobility range is not
    supported (it can drop a spectrum as a whole, which only its decoded peaks tell): openFile() refuses it.

    @code
    OnDiscMzPeakExperiment exp;
    exp.openFile("run.mzpeak");
    std::exception_ptr error; // (no exception may leave an OpenMP region: the first is rethrown after it)
    #pragma omp parallel
    {
      std::unique_ptr<IMSExperimentRandomAccess> reader = exp.clone(); // one per thread
      #pragma omp for schedule(dynamic, 256)
      for (SignedSize i = 0; i < SignedSize(exp.size()); ++i)
      {
        try
        {
          MSSpectrum s = reader->getSpectrumMSLevel(i) == 2 ? reader->getSpectrum(i) : reader->getSpectrumMetadata(i);
        }
        catch (...)
        {
          #pragma omp critical
          if (!error) { error = std::current_exception(); }
        }
      }
    }
    if (error) { std::rethrow_exception(error); }
    @endcode

    @note An instance decodes peaks with a reader of its own (made when it first decodes peaks) and is not
    thread-safe. Copies and clone() share everything else: the open archive, its metadata map and the rest of the
    metadata, the run-level metadata, and the archive's cache of decoded Parquet row groups, so a row group that
    several threads read is decoded once (see the mzPeak library's RowGroupCache). Give each thread its own copy.
    The archive stays open as long as any copy does; reads of the same file by MzPeakFile meanwhile share it.

    @note Resources per copy: a copy that has decoded peaks keeps its reader, with one or two file descriptors (the peak
    member, and the centroid member of a profile archive), and the last row group it decoded (Parquet's uncompressed
    row group: about 12 MB for a point archive of Thermo centroids, 40 MB for a chunked one), until it reads another
    group or is destroyed; this is on top of the row group cache's budget (1 GiB). Copies that read nearby spectra
    (e.g. chunks of consecutive indices handed out in order) mostly hold the same groups. Destroy copies that are done.
    The copies are not bounded by the limit on open files (as the readers of MzPeakFile are): with many copies and a
    low limit, a copy's first spectrum with peaks fails with Exception::ParseError.

    @note If the archive file is replaced or written to after openFile(), the next call that opens members of it (a
    copy's first spectrum with peaks, the first spectrum's metadata, the chromatograms) throws Exception::ParseError
    rather than combine two files. This holds for an archive file (.mzpeak). An archive stored as a directory is not
    checked and must not change while the experiment, or any copy of it, is open.

    @ingroup FileIO
  */
  class OPENMS_DLLAPI OnDiscMzPeakExperiment :
    public IMSExperimentRandomAccess
  {
  public:
    /// Default constructor; use openFile()
    OnDiscMzPeakExperiment();

    /// Shares the open archive of @p source; decodes with a reader of its own
    OnDiscMzPeakExperiment(const OnDiscMzPeakExperiment& source);

    /// Move constructor
    OnDiscMzPeakExperiment(OnDiscMzPeakExperiment&& source) noexcept;

    /// Shares the open archive of @p source; decodes with a reader of its own
    OnDiscMzPeakExperiment& operator=(const OnDiscMzPeakExperiment& source);

    /// Move assignment
    OnDiscMzPeakExperiment& operator=(OnDiscMzPeakExperiment&& source) noexcept;

    /// Destructor
    ~OnDiscMzPeakExperiment() override;

    /**
      @brief Opens the mzPeak archive or directory @p filename and indexes the spectra @p options select.

      While it reads the metadata map, a thread of its own reads the rest of the spectrum metadata, which the first
      spectrum with metadata then takes.

      @param[in] filename mzPeak archive (.mzpeak) or directory
      @param[in] options Selection and decoding options (as for MzPeakFile)

      @throws Exception::FileNotFound if @p filename does not exist
      @throws Exception::ParseError if it cannot be read as an mzPeak run
      @throws Exception::IllegalArgument if @p options has an ion mobility range
      @throws Exception::NotImplemented if OpenMS was built without mzPeak support
    */
    void openFile(const std::string& filename, const PeakFileOptions& options = PeakFileOptions());

    /// True after a successful openFile()
    bool isOpen() const;

    /// The file given to openFile()
    const std::string& getFilename() const;

    /// The options given to openFile()
    const PeakFileOptions& getOptions() const;

    /// Number of spectra (those the scan-level options select)
    Size getNrSpectra() const override;

    /**
      @brief Number of chromatograms.

      Not a cheap count: the first call of this or getChromatogram(), on this object or any copy of it, reads all the
      chromatograms of the archive (under a lock: a thread that asks meanwhile waits for them). 0 when no file is open.

      @throws Exception::ParseError if the chromatograms cannot be read (each later call tries again)
    */
    Size getNrChromatograms() const override;

    /**
      @brief The spectrum with index @p index, as MzPeakFile::transform() gives it with the same options.

      @throws Exception::IndexOverflow if @p index is out of range
      @throws Exception::ParseError if the spectrum cannot be read
    */
    MSSpectrum getSpectrum(Size index) override;

    /// Alias for getSpectrum()
    MSSpectrum operator[](Size index)
    {
      return getSpectrum(index);
    }

    /**
      @brief The spectrum with index @p index without peaks: the spectrum getSpectrum() gives with
      PeakFileOptions::setFillData(false). Decodes no peaks.

      @throws Exception::IndexOverflow if @p index is out of range
    */
    MSSpectrum getSpectrumMetadata(Size index) override;

    /**
      @brief The peaks of spectrum @p index with the metadata that is read before the first spectrum.

      The spectrum getSpectrum() gives, less what the archive's metadata map leaves for later: the CV parameters of
      the spectrum, of its scan (the filter string, and an ion mobility given only as a scan CV term), of the
      precursors' isolation windows and selected ions, and the precursors' activation. Cheaper, as these are most
      of a spectrum's meta values. A per-peak ion mobility array has the unit getSpectrum() gives it: where neither
      its array type nor the scan's ion mobility type names one, it is taken from those CV terms (for which the rest of
      the metadata is read, as getSpectrum() reads it).

      @throws Exception::IndexOverflow if @p index is out of range
      @throws Exception::ParseError if the spectrum cannot be read
      @throws Exception::InvalidValue if a per-peak ion mobility array gets a unit no such array can have (FAIMS, CCS),
      as getSpectrum() throws it
    */
    MSSpectrum getSpectrumPeaks(Size index) override;

    /// Retention time (in seconds) of spectrum @p index (-1 for a spectrum without one, as an MSSpectrum has)
    double getSpectrumRT(Size index) const override;

    /// MS level of spectrum @p index (1 for a spectrum without one, as an MSSpectrum has)
    UInt getSpectrumMSLevel(Size index) const override;

    /// Native ID of spectrum @p index
    const std::string& getSpectrumNativeID(Size index) const;

    /// The index in the archive (of all its spectra) of spectrum @p index: the same unless scan-level options are set
    Size getSpectrumArchiveIndex(Size index) const;

    /// True if the spectra are sorted by ascending retention time (false if one has a NaN retention time)
    bool isSortedByRT() const override;

    /**
      @brief Chromatogram @p index, as MzPeakFile gives it (all are read on first use, see getNrChromatograms()).

      @throws Exception::IndexOverflow if @p index is out of range
      @throws Exception::ParseError if the chromatograms cannot be read
    */
    MSChromatogram getChromatogram(Size index) override;

    /// Run-level metadata (as MzPeakFile::load() sets it on the experiment)
    std::shared_ptr<const ExperimentalSettings> getExperimentalSettings() const override;

    /// A copy (see the copy constructor), for another thread
    std::unique_ptr<IMSExperimentRandomAccess> clone() const override;

  private:
    struct Shared;
    struct Reader;
    void checkIndex_(Size index) const;
    std::shared_ptr<Shared> shared_; ///< what all copies share (immutable but for parts read on first use)
    std::unique_ptr<Reader> reader_; ///< this copy's own (the peak reader)
  };
} // namespace OpenMS
