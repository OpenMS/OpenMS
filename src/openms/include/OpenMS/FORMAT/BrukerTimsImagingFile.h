// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/config.h>

#ifdef WITH_OPENTIMS

#include <OpenMS/CONCEPT/ProgressLogger.h>
#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/FORMAT/BrukerTimsFile.h>
#include <OpenMS/IMAGING/MSImagingExperiment.h>

#include <memory>
#include <vector>

namespace OpenMS
{
  class TempDir;

  /**
    @brief Reader for Bruker TimsTOF MALDI imaging .d directories.

    Reads pixel coordinates from the @c MaldiFrameInfo SQL table inside
    @c analysis.tdf and binds them to per-frame spectra produced by
    BrukerTimsFile in FRAME export mode. No proprietary MALDI SDK calls
    are required — XY positions live entirely in the SQLite metadata.

    Coordinate convention: imzML / Bruker @c XIndexPos and @c YIndexPos
    are normalized to zero-based pixel coordinates inside MSImagingGeometry
    by subtracting the minimum observed index on each axis.

    MSImagingGeometry is strictly 2D. Multi-section MALDI datasets
    (multiple distinct @c ZIndexPos values) are rejected; load each
    section into its own MSImagingExperiment instead.

    Acquisition time: each frame's time is kept as the MetaValue
    @p scan_start_time (seconds) and RT is -1, the convention of
    MSImagingExperiment.

    Coordinates: each spectrum carries the @c XIndexPos, @c YIndexPos and
    @c ZIndexPos of its @c MaldiFrameInfo row as the MetaValues
    @p coordinate_x, @p coordinate_y and @p coordinate_z, as the file states
    them (not normalized). Without a @c ZIndexPos column @p coordinate_z is 1.
    A spectrum whose frame has no @c MaldiFrameInfo row gets no coordinate
    keys and no pixel. The key names are defined in MSImagingKeys.h.

    Every function taking a path also accepts a zipped .d directory
    ('.d.zip'); the .d directory in it is the one BrukerTimsFile reads. The
    metadata comes from its @c analysis.tdf, which is extracted alone into a
    temporary directory; for the frames, load() has BrukerTimsFile unpack
    the whole archive.

    For TSF data (timsTOF without ion mobility, see BrukerTimsFile::detectFormat()),
    the metadata (@c GlobalMetadata, @c MaldiFrameInfo) is read from @c analysis.tsf,
    which has the same tables.

    @ingroup FileIO
  */
  class OPENMS_DLLAPI BrukerTimsImagingFile : public ProgressLogger
  {
  public:
    /// One row of MaldiFrameInfo.
    struct MaldiPixel
    {
      Int frame_id = 0; ///< Bruker frame ID (1-based in .tdf).
      Int x = 0;        ///< Raw XIndexPos as stored in MaldiFrameInfo.
      Int y = 0;        ///< Raw YIndexPos as stored in MaldiFrameInfo.
      Int z = 1;        ///< Raw ZIndexPos as stored in MaldiFrameInfo; 1 if the table has no such column.
    };

    /// Processing and export configuration.
    struct Config
    {
      /// Configuration for the inner BrukerTimsFile (calibration, centroiding,
      /// etc.). @c export_mode is forced to FRAME and @c load_ms1 and
      /// @c load_ms2 to true before delegation.
      BrukerTimsFile::Config inner_config;

      /// Reject datasets whose @c MaldiApplicationType is not "Imaging".
      bool strict_imaging_only = true;
    };

    /// @brief Default constructor.
    BrukerTimsImagingFile() = default;

    /**
      @brief Loads a MALDI imaging .d folder into @p exp using default Config.
      @param[in]  path The path to the Bruker .d directory or '.d.zip' archive.
      @param[out] exp  Destination experiment; replaced (not appended).
      @throws Exception::FileNotReadable if the .d folder or @c analysis.tdf (@c analysis.tsf for TSF data) is missing.
      @throws Exception::InvalidValue if the dataset is not MALDI imaging and
              @c strict_imaging_only is true, or if the dataset contains
              multiple distinct @c ZIndexPos values (out of scope for the 2D
              MSImagingGeometry; load each section separately).
      @throws Exception::ParseError if @c MaldiFrameInfo is absent or empty, or
              if a '.d.zip' archive holds no .d directory with @c analysis.tdf.
      @note Partial result: any @c MaldiFrameInfo pixel whose frame id is not
            present among the loaded spectra (e.g. because @c inner_config
            restricts the loaded frame range) is silently skipped — it is only
            counted into a single warn-level log line and does NOT cause
            @c load() to fail. The resulting image may therefore be incomplete.
    */
    void load(const std::string& path, MSImagingExperiment& exp);

    /**
      @brief Loads a MALDI imaging .d folder into @p exp.
      @param[in]  path   The path to the Bruker .d directory or '.d.zip' archive.
      @param[out] exp    Destination experiment; replaced (not appended).
      @param[in]  config Loader configuration; @c export_mode is forced to FRAME
                         and @c load_ms1 and @c load_ms2 to true internally.
      @throws Exception::FileNotReadable if the .d folder or @c analysis.tdf (@c analysis.tsf for TSF data) is missing.
      @throws Exception::InvalidValue if the dataset is not MALDI imaging and
              @c strict_imaging_only is true, or if the dataset contains
              multiple distinct @c ZIndexPos values.
      @throws Exception::ParseError if @c MaldiFrameInfo is absent or empty, or
              if a '.d.zip' archive holds no .d directory with @c analysis.tdf.
      @note Partial result: any @c MaldiFrameInfo pixel whose frame id is not
            present among the loaded spectra (e.g. because @c inner_config
            restricts the loaded frame range) is silently skipped — it is only
            counted into a single warn-level log line and does NOT cause
            @c load() to fail. The resulting image may therefore be incomplete.
    */
    void load(const std::string& path, MSImagingExperiment& exp, const Config& config);

    /**
      @brief Cheap, non-throwing probe for MALDI imaging mode.

      Returns false on any I/O error (missing .d folder, unreadable
      @c analysis.tdf, missing @c GlobalMetadata table) so callers can use this
      as a duck-type check. To distinguish "not imaging" from "unreadable",
      call @c readGlobalMetadataValue() instead, which throws on I/O failure.

      @param[in] path The path to the Bruker .d directory or '.d.zip' archive.
      @return true iff @c GlobalMetadata.MaldiApplicationType == "Imaging".
    */
    static bool isImagingDataset(const std::string& path);

    /**
      @brief Reads @c MaldiFrameInfo and returns rows in @c Frame.Id order.

      The @c ZIndexPos column is read if present; without it z is 1. The
      2D geometry contract is enforced by @c load(), which rejects multi-Z
      datasets up front.

      @param[in] d_folder The path to the Bruker .d directory or '.d.zip' archive.
      @return Pixel rows sorted ascending by frame id.
      @throws Exception::FileNotReadable if @c analysis.tdf cannot be opened.
      @throws Exception::ParseError if @c MaldiFrameInfo is missing or empty, or
              if a '.d.zip' archive holds no .d directory with @c analysis.tdf.
    */
    static std::vector<MaldiPixel> readMaldiFrameInfo(const std::string& d_folder);

    /**
      @brief Reads a single @c GlobalMetadata key.
      @param[in] d_folder The path to the Bruker .d directory or '.d.zip' archive.
      @param[in] key      Key to look up in the @c GlobalMetadata table.
      @return The stored value, or an empty string if the key is absent or
              the @c GlobalMetadata table does not exist.
      @throws Exception::FileNotReadable if @c analysis.tdf cannot be opened.
      @throws Exception::ParseError if a '.d.zip' archive holds no .d directory
              with @c analysis.tdf.
    */
    static std::string readGlobalMetadataValue(const std::string& d_folder, const std::string& key);

  private:
    /// Computes the 2D bounding box of the observed pixel coordinates.
    static void computeBoundingBox_(const std::vector<MaldiPixel>& rows,
                                    Int& x_min, Int& y_min,
                                    UInt& width, UInt& height);

    /// Resolves @c analysis.tdf inside a .d folder, or extracts it from a '.d.zip' archive into @p temp_dir, which
    /// then owns it; for TSF data (BrukerTimsFile::detectFormat()) @c analysis.tsf, which has the same metadata tables.
    /// Throws FileNotReadable if a .d folder has none, ParseError if an archive has none.
    static std::string resolveTdfPath_(const std::string& path, std::unique_ptr<TempDir>& temp_dir);
  };

} // namespace OpenMS

#endif // WITH_OPENTIMS
