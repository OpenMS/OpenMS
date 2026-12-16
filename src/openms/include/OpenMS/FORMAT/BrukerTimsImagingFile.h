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

    Coordinate convention: the geometry is built with
    MSImagingGeometry::fromCoordinates from the @c XIndexPos, @c YIndexPos and
    @c ZIndexPos of @c MaldiFrameInfo: pixel (0, 0) is the minimum observed
    index on each axis, and of a dataset with several distinct @c ZIndexPos
    values the lowest plane is mapped, with a warning.

    Acquisition time: each frame's time is kept as the MetaValue
    @p scan_start_time (seconds) and RT is -1, the convention of
    MSImagingExperiment.

    Coordinates: each spectrum carries the @c XIndexPos, @c YIndexPos and
    @c ZIndexPos of its @c MaldiFrameInfo row as the MetaValues
    @p coordinate_x, @p coordinate_y and @p coordinate_z, as the file states
    them (not normalized). Without a @c ZIndexPos column @p coordinate_z is 0.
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
      Int z = 0;        ///< Raw ZIndexPos as stored in MaldiFrameInfo; 0 if the table has no such column.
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
      @throws Exception::FileNotReadable if the .d folder or @c analysis.tdf (@c analysis.tsf for TSF data) is missing
              or its status cannot be read (for example without search permission, or a name that is too long).
      @throws Exception::InvalidValue if the dataset is not MALDI imaging and
              @c strict_imaging_only is true.
      @throws Exception::ParseError if @c MaldiFrameInfo is absent or empty, if it has two rows for one frame, if a '.d.zip'
              archive holds no .d directory with @c analysis.tdf, or if a frame id (@c Frames.Id,
              @c MaldiFrameInfo.Frame) is negative or above INT_MAX or another value of these
              tables does not fit an Int, or if a @c Frames.Id is not stored as an integer or occurs
              in more than one row; checked before any spectrum is read.
      @throws Exception::IllegalArgument if @c analysis.tdf has no @c Frames table (SQLite cannot prepare
              the query of the frames).
      @see load(const std::string&, MSImagingExperiment&, const Config&) for the spectra and the geometry.
    */
    void load(const std::string& path, MSImagingExperiment& exp);

    /**
      @brief Loads a MALDI imaging .d folder into @p exp.
      @param[in]  path   The path to the Bruker .d directory or '.d.zip' archive.
      @param[out] exp    Destination experiment; replaced (not appended).
      @param[in]  config Loader configuration; @c export_mode is forced to FRAME
                         and @c load_ms1 and @c load_ms2 to true internally.

      The experiment holds one spectrum per row of the @c Frames table, in frame-id
      order, so the spectrum index does not depend on @p config. A frame that the
      frame or retention-time range of @c inner_config excludes is not decoded and is
      kept as an empty spectrum with its native ID, MS level (1 for @c MsMsType 0,
      else 2), spectrum type CENTROID, RT -1, @p scan_start_time from @c Frames.Time
      (only if that time is not negative), its coordinate keys and the MetaValue @p filtered_by_load_option; it owns no
      pixel. The raster comes from every @c MaldiFrameInfo row whose frame exists,
      whatever @p config; of several @c ZIndexPos planes the lowest is mapped, with a
      warning. A @c MaldiFrameInfo row whose frame has no @c Frames row is left out,
      with one warning for all such rows.

      @throws Exception::FileNotReadable if the .d folder or @c analysis.tdf (@c analysis.tsf for TSF data) is missing
              or its status cannot be read (for example without search permission, or a name that is too long).
      @throws Exception::InvalidValue if the dataset is not MALDI imaging and
              @c strict_imaging_only is true.
      @throws Exception::ParseError if @c MaldiFrameInfo is absent or empty, if it has two rows for one frame, if a '.d.zip'
              archive holds no .d directory with @c analysis.tdf, if a frame id (@c Frames.Id,
              @c MaldiFrameInfo.Frame) is negative or above INT_MAX or another value of these
              tables does not fit an Int, if a @c Frames.Id is not stored as an integer or occurs in
              more than one row (checked before any spectrum is read), or if a decoded spectrum's
              frame id has no row in the @c Frames table.
      @throws Exception::IllegalArgument if @c analysis.tdf has no @c Frames table (SQLite cannot prepare
              the query of the frames).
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

      The @c ZIndexPos column is read if present; without it z is 0.

      @param[in] d_folder The path to the Bruker .d directory or '.d.zip' archive.
      @return Pixel rows sorted ascending by frame id.
      @throws Exception::FileNotReadable if @c analysis.tdf cannot be opened.
      @throws Exception::ParseError if @c MaldiFrameInfo is missing or empty, if it has two rows for one frame, if a frame is
              negative or above INT_MAX or a coordinate does not fit an Int, or if a '.d.zip'
              archive holds no .d directory with @c analysis.tdf.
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

    /**
      @brief Reads the pixel size: @c MaldiSpotSize_um, else @c ImagingAreaSpotSize_um of @c GlobalMetadata.

      The value is used for both axes, in micrometer. load() gives the geometry this pixel size.

      @param[in] d_folder The path to the Bruker .d directory or '.d.zip' archive.
      @return The pixel size; -1 and "unknown" if neither key holds a finite positive number.
      @throws Exception::FileNotReadable if @c analysis.tdf cannot be opened.
      @throws Exception::ParseError if a '.d.zip' archive holds no .d directory with @c analysis.tdf.
    */
    static PixelSize readPixelSize(const std::string& d_folder);

  private:
    /// Resolves @c analysis.tdf inside a .d folder, or extracts it from a '.d.zip' archive into @p temp_dir, which
    /// then owns it; for TSF data (BrukerTimsFile::detectFormat()) @c analysis.tsf, which has the same metadata tables.
    /// Throws FileNotReadable if a .d folder has none, ParseError if an archive has none.
    static std::string resolveTdfPath_(const std::string& path, std::unique_ptr<TempDir>& temp_dir);
  };

} // namespace OpenMS

#endif // WITH_OPENTIMS
