// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/config.h>

#ifdef WITH_OPENTIMS

#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/FORMAT/BrukerTimsImagingFile.h>
#include <OpenMS/IMAGING/IMSImagingReader.h>

#include <memory>
#include <string>
#include <vector>

namespace OpenMS
{
  /**
    @brief The Bruker timsTOF imaging reader: reads the frames of a MALDI imaging .d directory or '.d.zip' archive (TDF
    data with ion mobility, or TSF data without) one at a time.

    Spectrum @p k is the frame at position @p k of the Frames table in frame-id order, so the spectrum index does not
    depend on the options. Construction opens the data once and reads the frame table, @c MaldiFrameInfo, the pixel size
    and the experimental settings; no peaks are held (for TDF data the reader maps @c analysis.tdf_bin into memory, so the
    resident memory of the process grows by up to the size of that file as frames are read, in file-backed pages that
    the operating system can drop). A '.d.zip' archive is unpacked into a temporary directory at
    construction (SystemSettings::getTempDirectory()); the unpacked copy takes disc space until the reader is destroyed
    (an OnDiscMSImagingExperiment and its cursors keep the reader alive). With @p strict_imaging_only, the analysis
    database is extracted alone first, and the archive of a run that is not MALDI imaging is rejected before the archive is unpacked;
    for an accepted archive the database is extracted twice, alone and with the archive.
    Pass the reader to OnDiscMSImagingExperiment, or open a folder with
    FileHandler::openImagingExperiment().

    A spectrum is what BrukerTimsImagingFile::load() gives for the same frame under the same configuration: the peaks
    (TDF: with the 1/K0 array, see below), native ID, MS level, spectrum type CENTROID, polarity, scan window, spot name
    (@c maldi_spot_id), for a TSF MS/MS frame the precursor, RT -1, @c scan_start_time from @c Frames.Time if that time
    is not negative, and @c coordinate_x, @c coordinate_y and @c coordinate_z from the frame's @c MaldiFrameInfo row
    (z is 0 without a @c ZIndexPos column; a frame without a row has no coordinate keys). A frame outside the frame or
    retention-time range is not decoded: it is returned without peaks and data arrays, with native ID, MS level, spectrum
    type CENTROID, RT -1, @c scan_start_time, the coordinate keys and @c filtered_by_load_option; its coordinate record
    has @p filtered set. A spectrum read on disc carries no cached ranges: call @c updateRanges() on it before @c getMinMZ() and the like.

    getCoordinates() gives one record per frame that has a @c MaldiFrameInfo row, in frame order. A row whose frame is
    not in the Frames table is left out, with one warning for all such rows. OnDiscMSImagingExperiment builds the
    geometry from the records; of several @c ZIndexPos planes it maps the lowest, with a warning.

    Each field of BrukerTimsImagingFile::Config and of its BrukerTimsFile::Config is in one of three lists:
    - Applied: @p strict_imaging_only, @p tims_calibration_strategy, @p bruker_sdk_path, @p calibration_state, the frame
      range (@p frame_id_min, @p frame_id_max) and the retention-time range (@p rt_min_sec, @p rt_max_sec), as
      BrukerTimsFile::load() applies them in export mode FRAME, except that a frame outside the ranges is kept as an empty
      spectrum. For TDF data also @p pressure_compensation and the ion-mobility range (@p im_min, @p im_max), which
      removes the peaks outside it; for TSF data these throw Exception::InvalidParameter as in BrukerTimsFile::load(), as
      does @p tims_calibration_strategy RATIONAL.
    - Accepted without effect: @p export_mode (FRAME is used), @p load_ms1 and @p load_ms2 (true is used), the decode
      thread counts (@p ms1_decode_threads, @p dia_ms2_decode_threads), the parallel-for hook (@p dia_ms2_parallel_for,
      @p dia_ms2_parallel_for_slots) and @p calibration_state_precursors (DDA-PASEF precursors only).
    - Rejected when not at their default, with Exception::InvalidParameter at construction: @p calibrate,
      @p calibration_tolerance, @p rt_selects_spectra, the centroiding options (@p ms1_centroid_algo, @p ms2_centroid_algo,
      @p ms1_centroid_mz_ppm, @p ms1_centroid_im_pct, @p ms1_centroid_max_peaks, @p ms2_centroid_mz_ppm,
      @p centroid_valley_factor, @p ms1_centroid_min_hill_length, @p ms2_centroid_min_hill_length,
      @p centroid_max_scan_gap, @p dia_ms2_centroid), @p expose_hill_bounds, the isotopic prefilter
      (@p isotopic_prefilter, @p isotopic_prefilter_tol_ppm), the neighbour aggregation (@p ms1_n_neighbors,
      @p dia_ms2_n_neighbors, @p ms1_max_rt_distance_sec) and the denoising (@p ms1_min_support, @p dia_ms2_min_support).

    Cursor backends: each has its own decompression context and buffer (TDF) or its own stream on @c analysis.tsf_bin
    (TSF), so several threads with one cursor each read at once. A SpectrumContent value with the IonMobility bit (also
    Full) gives TDF spectra with the 1/K0 array; any other value skips computing the 1/K0 of the peaks, unless the
    configuration has an ion-mobility range, and gives no array. The IM peak type of a TDF spectrum with peaks is
    IM_PROFILE under every content value. TSF spectra have no ion mobility. When the Bruker SDK is used (see
    BrukerTimsFile::Config::tims_calibration_strategy), every call into the SDK holds one process-wide mutex (that of
    opentims): the readers and loaders of the process make these calls one at a time, and the rest of a read runs
    without a lock.

    The .d directory must not be changed while a reader exists: its tables are read only at construction.
  */
  class OPENMS_DLLAPI BrukerTimsImagingReader final : public IMSImagingReader
  {
  public:
    /**
      @brief Opens a Bruker timsTOF imaging .d directory or '.d.zip' archive.

      @param[in] path   The .d directory or '.d.zip' archive.
      @param[in] config The configuration (see the class description for the options that are applied, accepted
                        without effect and rejected).
      @throws Exception::FileNotReadable if @p path does not exist or its status cannot be read (for example without
              search permission for a parent directory, or a name that is too long); for TDF data, if opentims cannot
              open the data (for example without @c analysis.tdf_bin, or without @c analysis.tdf in a .d directory
              when @p strict_imaging_only is off) or TimsCalibrationStrategy::RATIONAL finds no usable
              @c TimsCalibration table; for TSF data, if @c analysis.tsf_bin is missing or not readable; and if
              the Bruker SDK required by TimsCalibrationStrategy::BRUKER_SDK cannot be used.
      @throws Exception::InvalidParameter for an option of the rejected list that is not at its default (checked before
              the imaging check), and, when the data is opened, for an option that BrukerTimsFile::load() rejects for TSF
              data and, for TDF and TSF data, for a @p calibration_state below -1, a @p calibration_state above 0 with
              TimsCalibrationStrategy::LINEAR or one that the run cannot apply, and TimsCalibrationStrategy::BRUKER_SDK
              with a Bruker SDK path and a @p calibration_state that the SDK, which applies the latest calibration state,
              may not apply: a @p calibration_state above 0 that is not the latest state, or @p calibration_state 0 on a
              run that has calibration states or whose @c calibration.sqlite cannot be read or has changes in
              @c calibration.sqlite-wal.
      @throws Exception::InvalidValue if @p strict_imaging_only is set (the default) and
              BrukerTimsImagingFile::isImagingDataset() returns false: the data is not marked as MALDI imaging, or the
              analysis database (@c analysis.tdf or @c analysis.tsf) of a .d directory is missing or cannot be read. For
              a @c .d.zip archive the check runs on its analysis database, extracted alone, before the archive is
              unpacked, also when SQLite cannot read that database.
              With either value of @p strict_imaging_only, for an entry of a @c .d.zip archive that cannot be extracted
              (ZipArchiveFile::unzipDirectory()).
      @throws Exception::ParseError for BAF data; for a @c .d.zip archive whose list of entries cannot be read or that
              holds no .d directory with @c analysis.tdf or @c analysis.tsf, with either value of
              @p strict_imaging_only; for an analysis database that exists but that SQLite cannot open or read (also not
              a SQLite file), when @p strict_imaging_only is off; when @p strict_imaging_only is off, for TSF data
              without @c analysis.tsf; for other data that
              BrukerTimsFile::load() cannot read; for a frame id that is negative, above INT_MAX or not stored as an
              integer; for a @c Frames.Id that occurs in more than one row; for a @c Frames.MsMsType outside the Int
              range; and for a missing or empty @c MaldiFrameInfo table or one with two rows for one frame.
    */
    explicit BrukerTimsImagingReader(const std::string& path, const BrukerTimsImagingFile::Config& config = BrukerTimsImagingFile::Config());

    BrukerTimsImagingReader(const BrukerTimsImagingReader&) = delete;
    BrukerTimsImagingReader& operator=(const BrukerTimsImagingReader&) = delete;
    ~BrukerTimsImagingReader() override;

    /// @brief Number of frames (rows of the Frames table), filtered ones included.
    /// @return The number of spectra.
    Size getNrSpectra() const override;

    /// @brief One record per frame with a @c MaldiFrameInfo row, in frame order, with @p filtered set for a frame outside the ranges.
    /// @return The coordinate records.
    std::vector<CoordinateRecord> getCoordinates() const override;

    /// @brief The pixel size (BrukerTimsImagingFile::readPixelSize()).
    /// @return The pixel size.
    PixelSize getPixelSize() const override;

    /// @brief The experimental settings, as BrukerTimsImagingFile::load() gives them, with the calibration meta values.
    /// @return Const reference to the settings.
    const ExperimentalSettings& getExperimentalSettings() const override;

    /**
      @brief A new cursor backend; it borrows the reader.
      @param[in] content What the caller needs (see class description).
      @return The backend. Its read() throws Exception::ParseError if the frame data cannot be read or decoded, and
              Exception::FileNotReadable if @c analysis.tsf_bin cannot be opened.
    */
    std::unique_ptr<SpectrumCursor::Backend> makeCursorBackend(SpectrumContent content) const override;

  protected:
    /**
      @brief The read behind getSpectrum(): an owned copy of spectrum @p k, with every array, as a SpectrumContent::Full backend reads it.

      Each call makes a new decode state (TDF: a decompression context and the decode buffers; TSF: a stream on
      @c analysis.tsf_bin), so a cursor (makeCursorBackend()) reads many spectra faster.
      @param[in] k Spectrum index; getSpectrum() has checked that it is below getNrSpectra().
      @return The spectrum.
      @throws Exception::ParseError if the frame data cannot be read or decoded
      @throws Exception::FileNotReadable if @c analysis.tsf_bin cannot be opened
    */
    MSSpectrum getSpectrum_(SpectrumIndex k) const override;

  private:
    struct Impl;
    std::unique_ptr<const Impl> impl_; ///< never null
  };
} // namespace OpenMS

#endif // WITH_OPENTIMS
