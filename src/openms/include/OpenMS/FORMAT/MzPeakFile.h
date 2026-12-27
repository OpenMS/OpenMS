// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Oliver Kohlbacher $
// $Authors: Oliver Kohlbacher $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/ProgressLogger.h>
#include <OpenMS/FORMAT/OPTIONS/PeakFileOptions.h>
#include <OpenMS/INTERFACES/IMSDataConsumer.h>
#include <OpenMS/KERNEL/StandardTypes.h>

#include <functional>
#include <string>
#include <vector>

namespace OpenMS
{
  /**
    @brief mzPeak file reader and writer (HUPO-PSI mzPeak: Parquet tables in a ZIP archive or a directory).

    Reads an mzPeak run into an MSExperiment or streams it into an Interfaces::IMSDataConsumer (as MzMLFile::transform()
    does), and writes an MSExperiment as an mzPeak archive. OnDiscMzPeakExperiment reads the same spectra by index, on
    request, with a reader per thread. The format is implemented by the vendored mzPeak C++ library
    (src/openms/thirdparty/mzpeak, see its README.OpenMS.md for the library commit and the format version), which is
    available when OpenMS is built with OPENMS_ENABLE_MZPEAK (the WITH_MZPEAK define); without it, load(), transform()
    and store() throw Exception::NotImplemented.

    An mzPeak run is a ZIP archive ('.mzpeak' file) with an index ('mzpeak_index.json') and Parquet members, or a
    directory with the same members; isMzPeak() tells the two from other files and directories.

    Reading: spectra (m/z, intensity, per-peak ion mobility arrays), their retention time (in seconds, converted from the
    minutes the format stores), MS level, native ID, polarity, centroid/profile representation, spectrum type (as the
    scan mode, e.g. SRM; a type without one is kept as the meta value "spectrum type"), scan windows, ion
    mobility (drift time with its unit), precursors (isolation window, selected ion m/z, charge, intensity, ion mobility,
    activation methods and energy) and chromatograms; run-level metadata (accession, run id and start time, source
    files, instrument model). The scan-level PeakFileOptions (MS levels, RT range, precursor m/z range) are applied
    before the peaks are decoded; the peak-level options (m/z, intensity, ion mobility ranges) after. The spectra are
    decoded in parallel with the OpenMP threads of the calling thread (one reader per thread, as the library's
    thread-safety model requires).
    An archive file that is read again while an earlier load() or transform() of it is still running (on another thread,
    or from that transform's consumer) is not opened a second time: the reads share the open archive, so its spectrum
    metadata is read once. Nothing stays open once the reads end. A file replaced in between (store(), or a rename over
    it) or whose size or modification time changed is opened anew; an archive stored as a directory is never shared.
    A read opens parts of the archive again by its path after it started (the metadata read with the first spectra,
    the readers of the decoding threads, the chromatograms): if the file was replaced or written to by then, the read
    fails with Exception::ParseError rather than combine two files. A decoding thread makes its reader with its first
    spectrum whose peaks are decoded and reads its later spectra with it, from the file it opened: a write to that file
    in place (e.g. a copy over it) fails the read at its next batch of spectra as well. Another file renamed over the
    path (as store() writes one) leaves the readers made before with the file they opened, but a thread that makes its
    reader after the rename fails the read; whether the read completes then depends on which threads decoded peaks
    before it. An archive stored as a directory is not checked: it must not change while it is read.

    Writing: m/z, intensity, representation, MS level, retention time, polarity, native ID, spectrum type (from the
    scan mode, else the meta value "spectrum type"), precursors (isolation window, selected ion, charge, intensity) and
    the spectrum's ion mobility; run-level metadata (the accession, the run with its default instrument configuration,
    data processing and source file, source files with their checksum, file format and native ID format, the file
    content as spectrum type CV terms, OpenMS and the instrument's software with their CV terms, the instrument model,
    and the conversion by OpenMS as the data processing). The run is written only for an experiment with a source
    file, as it has to reference one (Draft 6 of the specification requires a run, so an archive without one does not
    validate). Its start time is written only if the time zone is known (the original timestamp kept as the meta value
    "mzml_start_time_stamp", with 'Z' or an offset), as DateTime has none.
    Not written (yet), with a warning: other data arrays, activation methods and energies, and chromatograms; without
    one: scan windows and the other instrument metadata. (FileHandler::storeExperiment() writes SRM chromatograms as
    SRM spectra, which FileHandler::loadExperiment() turns back into chromatograms.) An
    experiment with a per-peak ion mobility array is refused (Exception::IllegalArgument), as storing it without one
    would change what its peaks are.

    Identifiers: the identifier of the experiment (getIdentifier()) is the archive's accession (metadata.accession), as
    it is the accession of an mzML file. The id of the run (metadata.run.id) is the meta value "mzml_run_id". Without
    one, or with "ru_0", which MzMLFile writes for every run, the id is made from the name of the loaded file
    (getLoadedFilePath(), which e.g. MzMLFile::transform() does not set), else from that of the first source file.
    MzMLFile does not read the id of an mzML run.

    @ingroup FileIO
  */
  class OPENMS_DLLAPI MzPeakFile :
    public ProgressLogger
  {
public:
    MzPeakFile();
    ~MzPeakFile() override;

    /// Mutable access to the options for loading/storing. load() and transform() use the options as they are when
    /// the call starts; a change made while one runs (e.g. by its consumer) applies from the next call.
    PeakFileOptions& getOptions();
    /// Non-mutable access to the options for loading/storing
    const PeakFileOptions& getOptions() const;
    /// set options for loading/storing
    void setOptions(const PeakFileOptions&);

    /**
      @brief Restricts load() and transform() to the spectra at the positions @p indices

      A position is the 0-based number of a spectrum in the run, in file order (the position at which a read without
      options gives it). A read then gives only the spectra at these positions that the options keep as well, in file
      order whatever the order of @p indices; a position given more than once is read once, and positions past the
      last spectrum are ignored. Each spectrum is the one a read of the whole run gives at its position, and the
      consumer of transform() is told their number (setExpectedSize(); an upper bound if an ion mobility range is set,
      see transform()). The chromatograms are read as before. Only the spectra selected are decoded, so this reads a
      sample of a large run at a fraction of the cost of reading all of it.
    */
    void setSpectrumIndices(const std::vector<Size>& indices);

    /// Reads all spectra again (the default): undoes setSpectrumIndices()
    void clearSpectrumIndices();

    /// Whether the reads are restricted by setSpectrumIndices()
    bool hasSpectrumIndices() const;

    /// The positions set with setSpectrumIndices(), ascending and without duplicates (empty if none are set)
    const std::vector<Size>& getSpectrumIndices() const;

    /**
      @brief Loads a run from an mzPeak archive or directory into @p exp

      @exception Exception::FileNotFound is thrown if the file could not be opened
      @exception Exception::ParseError is thrown if an error occurs during parsing
      @exception Exception::NotImplemented is thrown if OpenMS was built without mzPeak support
    */
    void load(const std::string& filename, PeakMap& exp);

    /**
      @brief Streams the spectra (and chromatograms) of an mzPeak archive or directory into @p consumer

      The consumer gets the experimental settings and the expected sizes first, then the spectra in file order, then
      the chromatograms, all on the calling thread. The expected number of spectra is the number the scan-level options
      keep. An ion mobility range drops a spectrum whose single ion mobility lies outside it only when the spectrum is
      decoded, so with such a range set the consumer may get fewer spectra than announced.

      The spectra are decoded in batches, in parallel with as many OpenMP threads as the calling thread has when a
      batch starts. A run of more than one batch is decoded on a thread of its own, the next batch while the consumer
      takes the spectra of one, so the consumer gets them sooner; inside an active parallel region the calling thread
      decodes them itself, between the batches it hands on. A change the consumer makes to the calling thread's OpenMP
      settings (thread count, dynamic adjustment, nesting) applies to the batches started after it: with a decoding
      thread of its own, from the batch after the next one, which was started before the consumer got the current one
      (the spectra are the same either way).

      The decoding thread's OpenMP team is a second one beside the calling thread's, of up to the same size: the
      process then holds up to twice the threads the calling thread's settings name (the calling thread keeps the
      threads of its earlier parallel regions), and runs up to twice as many at once if the consumer runs a parallel
      region of its own. OMP_THREAD_LIMIT bounds each team, not both together. The process must be able to start these
      threads: an OpenMP runtime that cannot start a thread of a team (a limit such as ulimit -u or a container's
      pids.max) ends the process. With libgomp and OMP_PROC_BIND set, both teams are bound to the same places, so they
      share cores.

      @exception Exception::FileNotFound is thrown if the file could not be opened
      @exception Exception::ParseError is thrown if an error occurs during parsing
      @exception Exception::NotImplemented is thrown if OpenMS was built without mzPeak support
    */
    void transform(const std::string& filename, Interfaces::IMSDataConsumer* consumer);

    /**
      @brief Stores a run as an mzPeak archive (ZIP) at @p filename

      The spectra are written with storeStreaming(), see there for what the writer cannot store yet. The chromatograms
      of @p exp are not written either (with a warning).

      @param[in] filename The archive to write; an existing file is replaced
      @param[in] exp The run to store

      @exception Exception::IllegalArgument is thrown if a spectrum has an ion mobility per peak
      @exception Exception::UnableToCreateFile is thrown if the file could not be created
      @exception Exception::NotImplemented is thrown if OpenMS was built without mzPeak support
    */
    void store(const std::string& filename, const PeakMap& exp) const;

    /**
      @brief Writes spectra from @p next to an mzPeak archive in input order.

      The callback returns a pointer to the next spectrum, or nullptr at end of input.
      Each spectrum must remain valid until the next callback invocation. Run metadata
      comes from @p settings. The destination is replaced only after the archive has
      been sealed. The writer retains spectrum metadata and a bounded buffer of peaks.
      Per-peak ion mobility is rejected, as in store().
      Data arrays of the spectra and the activation methods and energies of their precursors are not written; one
      warning for each names the number of spectra concerned.

      @param[in] filename The archive to write; an existing file is replaced
      @param[in] settings The run metadata (source files, start time, instrument model and its software)
      @param[in] next Returns the next spectrum, or nullptr at the end. An OpenMS exception it throws is passed on, any
                      other std::exception is reported as Exception::UnableToCreateFile with its message. Both end the
                      writing, and an existing file at @p filename is kept.

      @exception Exception::IllegalArgument is thrown if a spectrum has an ion mobility per peak
      @exception Exception::UnableToCreateFile is thrown if the file could not be created
      @exception Exception::NotImplemented is thrown if OpenMS was built without mzPeak support
    */
    void storeStreaming(const std::string& filename, const ExperimentalSettings& settings,
                        const std::function<const MSSpectrum*()>& next) const;


    /**
      @brief Whether @p path looks like an mzPeak run: a directory holding 'mzpeak_index.json', or a file that is a ZIP
      archive (whose members are checked when it is opened). False for anything that does not exist.
    */
    static bool isMzPeak(const std::string& path);

    /// Whether OpenMS was built with mzPeak support (OPENMS_ENABLE_MZPEAK)
    static bool isSupported();

private:
    PeakFileOptions options_;
    std::vector<Size> spectrum_indices_;   ///< setSpectrumIndices(): ascending, unique
    bool has_spectrum_indices_ = false;
  };

} // namespace OpenMS
