// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause

#include <OpenMS/config.h>

#ifdef WITH_OPENTIMS

#include <OpenMS/FORMAT/BrukerTimsImagingFile.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/FORMAT/BrukerTimsFile.h>
#include <OpenMS/FORMAT/SqliteConnector_impl.h>
#include <OpenMS/FORMAT/ZipArchiveFile.h>
#include <OpenMS/IMAGING/MSImagingKeys.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <OpenMS/SYSTEM/TempFiles.h>

#include <sqlite3.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iterator>
#include <limits>
#include <unordered_map>

namespace OpenMS
{
  namespace
  {
    // Parse the integer frame id from a Bruker TDF native ID of the form
    // "frame=<id>" or "frame=<id> ...". Returns -1 if the prefix is missing
    // or the integer cannot be parsed.
    Int parseFrameId(const std::string& native_id)
    {
      const std::string prefix = "frame=";
      const std::size_t pos = native_id.find(prefix);
      if (pos != 0) { return -1; }
      const std::size_t start = prefix.size();
      std::size_t end = native_id.find(' ', start);
      if (end == std::string::npos) { end = native_id.size(); }
      try
      {
        return StringUtils::toInt32(native_id.substr(start, end - start));
      }
      catch (...)
      {
        return -1;
      }
    }

    // The SQLite file of the data that BrukerTimsFile::detectFormat() finds in @p path: analysis.tsf for TSF data,
    // analysis.tdf otherwise. TSF data (timsTOF without ion mobility) has the same GlobalMetadata and MaldiFrameInfo
    // tables as TDF data. (As analysisDatabaseName() in BrukerTimsFile.cpp.)
    std::string sqliteFileName(const std::string& path)
    {
      using DataFormat = BrukerTimsFile::DataFormat;
      switch (BrukerTimsFile::detectFormat(path)) // every format listed (no default): -Wswitch flags a new one here
      {
        case DataFormat::TSF:
          return "analysis.tsf";
        case DataFormat::TDF:
        case DataFormat::BAF:                // not read yet (checkDataFormat() rejects it): its file goes here then
        case DataFormat::NONE:               // the callers report the missing analysis.tdf
        case DataFormat::UNREADABLE_ARCHIVE:
          return "analysis.tdf";
      }
      throw Exception::NotImplemented(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION); // a format not listed above
    }

    // The analysis.tdf (or for TSF data analysis.tsf, see sqliteFileName()) entry of the .d directory that
    // BrukerTimsFile reads from the '.d.zip' archive @p archive: the shallowest directory '*.d' with the SQLite or the
    // binary file of that format (the first by name among equally deep ones), none below '__MACOSX'. Empty if there is
    // no such directory or it has no SQLite file. BrukerTimsFile chooses among the extracted directories, where an entry
    // './a.d/analysis.tdf' has become 'a.d/analysis.tdf', so entries are compared by their normalized paths, and the
    // name is kept for extraction.
    std::string tdfEntryOfArchive(const std::string& archive)
    {
      std::vector<std::string> entries;
      if (!ZipArchiveFile::listEntries(archive, entries)) { return ""; }
      const std::string db_name = sqliteFileName(archive);
      const std::string bin_name = db_name + "_bin";
      std::filesystem::path found_dir;
      std::ptrdiff_t found_depth = std::numeric_limits<std::ptrdiff_t>::max();
      std::string found_tdf;
      for (const std::string& entry : entries)
      {
        const std::filesystem::path entry_path = to_path(entry).lexically_normal();
        const std::filesystem::path dir = entry_path.parent_path();
        const std::string file_name = from_path(entry_path.filename());
        if (dir.extension() != ".d" || (file_name != db_name && file_name != bin_name)) { continue; }
        if (std::find(entry_path.begin(), entry_path.end(), std::filesystem::path("__MACOSX")) != entry_path.end()) { continue; }
        const std::ptrdiff_t depth = std::distance(dir.begin(), dir.end());
        if (depth < found_depth || (depth == found_depth && dir < found_dir))
        {
          found_dir = dir;
          found_depth = depth;
          found_tdf.clear();
        }
        if (dir == found_dir && file_name == db_name) { found_tdf = entry; }
      }
      return found_tdf;
    }

    // Readers of the analysis.tdf @p tdf itself, for the public functions, which find it for a .d directory or archive

    std::string globalMetadataValue(const std::string& tdf, const std::string& key)
    {
      SqliteConnector conn(tdf, SqliteConnector::SqlOpenMode::READ_ONLY);
      if (!conn.tableExists("GlobalMetadata")) { return ""; }

      sqlite3_stmt* stmt = nullptr;
      Internal::SqliteHelper::prepareStatement(conn, &stmt, "SELECT Value FROM GlobalMetadata WHERE Key = ?1 LIMIT 1;");
      sqlite3_bind_text(stmt, 1, key.c_str(), -1, SQLITE_TRANSIENT);

      std::string result;
      if (sqlite3_step(stmt) == SQLITE_ROW)
      {
        const unsigned char* txt = sqlite3_column_text(stmt, 0);
        if (txt != nullptr) { result = reinterpret_cast<const char*>(txt); }
      }
      sqlite3_finalize(stmt);
      return result;
    }

    bool isImagingTdf(const std::string& tdf)
    {
      try
      {
        return globalMetadataValue(tdf, "MaldiApplicationType") == "Imaging";
      }
      catch (...)
      {
        return false;
      }
    }

    // The integer in column @p col of the current row of @p stmt, read in 64 bits (sqlite3_column_int keeps the low
    // 32 bits); a value below @p min or above INT_MAX is rejected. @p frame is the frame of the row, for the message.
    Int intColumn(sqlite3_stmt* stmt, int col, Int64 min, const std::string& tdf, const std::string& table, Int64 frame)
    {
      const Int64 v = sqlite3_column_int64(stmt, col);
      if (v < min || v > std::numeric_limits<Int>::max())
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, tdf,
          table + "." + sqlite3_column_name(stmt, col) + " of frame " + StringUtils::toStr(frame) + " is "
            + StringUtils::toStr(v) + ", outside the supported range " + StringUtils::toStr(min) + " to "
            + StringUtils::toStr(std::numeric_limits<Int>::max()));
      }
      return static_cast<Int>(v);
    }

    std::vector<BrukerTimsImagingFile::MaldiPixel> maldiFrameInfo(const std::string& tdf)
    {
      SqliteConnector conn(tdf, SqliteConnector::SqlOpenMode::READ_ONLY);
      if (!conn.tableExists("MaldiFrameInfo"))
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                    tdf, "MaldiFrameInfo table missing");
      }

      // ZIndexPos is an optional column; without it z keeps its default of 0
      const bool has_z = conn.columnExists("MaldiFrameInfo", "ZIndexPos");
      sqlite3_stmt* stmt = nullptr;
      Internal::SqliteHelper::prepareStatement(conn, &stmt,
                                               has_z ? "SELECT Frame, XIndexPos, YIndexPos, ZIndexPos FROM MaldiFrameInfo ORDER BY Frame;"
                                                     : "SELECT Frame, XIndexPos, YIndexPos FROM MaldiFrameInfo ORDER BY Frame;");
      // finalized also when intColumn() throws, before the connection closes
      const std::unique_ptr<sqlite3_stmt, decltype(&sqlite3_finalize)> stmt_guard(stmt, &sqlite3_finalize);

      std::vector<BrukerTimsImagingFile::MaldiPixel> rows;
      int rc;
      while ((rc = sqlite3_step(stmt)) == SQLITE_ROW)
      {
        // a value not stored as INTEGER (NULL included) is rejected, before any conversion reads it
        for (int col = 0; col < sqlite3_column_count(stmt); ++col)
        {
          if (sqlite3_column_type(stmt, col) != SQLITE_INTEGER)
          {
            throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, tdf,
              std::string("MaldiFrameInfo.") + sqlite3_column_name(stmt, col) + " in row " + StringUtils::toStr(rows.size() + 1)
                + " is not stored as an integer");
          }
        }
        BrukerTimsImagingFile::MaldiPixel p;
        const Int64 frame = sqlite3_column_int64(stmt, 0);
        constexpr Int64 int_min = std::numeric_limits<Int>::min();
        p.frame_id = intColumn(stmt, 0, 0, tdf, "MaldiFrameInfo", frame); // a frame id is not negative, as in Frames
        // the rows come ordered by Frame, so a repeated frame follows its first row
        if (!rows.empty() && rows.back().frame_id == p.frame_id)
        {
          throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                      tdf, "MaldiFrameInfo has more than one row for frame " + StringUtils::toStr(frame));
        }
        p.x        = intColumn(stmt, 1, int_min, tdf, "MaldiFrameInfo", frame);
        p.y        = intColumn(stmt, 2, int_min, tdf, "MaldiFrameInfo", frame);
        if (has_z) { p.z = intColumn(stmt, 3, int_min, tdf, "MaldiFrameInfo", frame); }
        rows.push_back(p);
      }
      // a damaged database ends the scan with an error, not with SQLITE_DONE
      if (rc != SQLITE_DONE)
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, tdf,
                                    std::string("reading MaldiFrameInfo failed: ") + sqlite3_errmsg(sqlite3_db_handle(stmt)));
      }

      if (rows.empty())
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                    tdf, "MaldiFrameInfo is empty");
      }
      return rows;
    }

    // The pixel size of the analysis.tdf @p tdf: MaldiSpotSize_um, else ImagingAreaSpotSize_um of GlobalMetadata, in
    // micrometer on both axes; -1 and "unknown" if neither holds a finite positive number
    PixelSize pixelSize(const std::string& tdf)
    {
      for (const char* key : {"MaldiSpotSize_um", "ImagingAreaSpotSize_um"})
      {
        const std::string spot_size_str = globalMetadataValue(tdf, key);
        if (spot_size_str.empty()) { continue; }
        try
        {
          const double parsed = StringUtils::toDouble(spot_size_str);
          if (std::isfinite(parsed) && parsed > 0) { return PixelSize{parsed, parsed, "micrometer"}; }
        }
        catch (...) {}
      }
      return PixelSize{-1.0, -1.0, "unknown"};
    }
  }

  std::string BrukerTimsImagingFile::resolveTdfPath_(const std::string& path, std::unique_ptr<TempDir>& temp_dir)
  {
    // the error_code overloads: a path that cannot be looked at is reported as FileNotReadable below
    std::error_code ec;
    if (std::filesystem::exists(to_path(path), ec) && !File::isDirectory(path) && StringUtils::hasSuffix(StringUtils::toLowered(path), ".zip"))
    {
      // Only analysis.tdf (analysis.tsf) is extracted: the frame data in analysis.tdf_bin (analysis.tsf_bin) is not
      // needed for the metadata
      const std::string entry = tdfEntryOfArchive(path);
      if (entry.empty())
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path,
                                    "ZIP archive does not contain a .d directory with analysis.tdf or analysis.tsf");
      }
      return ZipArchiveFile::extractEntryToTempFile(path, entry, temp_dir);
    }
    const std::string tdf = path + "/" + sqliteFileName(path);
    if (!std::filesystem::exists(to_path(tdf), ec))
    {
      throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, tdf);
    }
    return tdf;
  }

  bool BrukerTimsImagingFile::isImagingDataset(const std::string& path)
  {
    try
    {
      std::unique_ptr<TempDir> temp_dir; // holds the analysis.tdf of a .d.zip
      return isImagingTdf(resolveTdfPath_(path, temp_dir));
    }
    catch (...)
    {
      return false;
    }
  }

  std::string BrukerTimsImagingFile::readGlobalMetadataValue(const std::string& d_folder, const std::string& key)
  {
    std::unique_ptr<TempDir> temp_dir; // holds the analysis.tdf of a .d.zip
    return globalMetadataValue(resolveTdfPath_(d_folder, temp_dir), key);
  }

  std::vector<BrukerTimsImagingFile::MaldiPixel>
  BrukerTimsImagingFile::readMaldiFrameInfo(const std::string& d_folder)
  {
    std::unique_ptr<TempDir> temp_dir; // holds the analysis.tdf of a .d.zip
    return maldiFrameInfo(resolveTdfPath_(d_folder, temp_dir));
  }

  PixelSize BrukerTimsImagingFile::readPixelSize(const std::string& d_folder)
  {
    std::unique_ptr<TempDir> temp_dir; // holds the analysis.tdf of a .d.zip
    return pixelSize(resolveTdfPath_(d_folder, temp_dir));
  }

  void BrukerTimsImagingFile::load(const std::string& path, MSImagingExperiment& exp)
  {
    load(path, exp, Config{});
  }

  void BrukerTimsImagingFile::load(const std::string& path, MSImagingExperiment& exp, const Config& config)
  {
    std::error_code ec; // a path that cannot be looked at is not readable either
    if (!std::filesystem::exists(to_path(path), ec))
    {
      throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path);
    }

    // BAF data is reported as such, not as a missing analysis.tdf
    BrukerTimsFile::checkDataFormat(path);

    // Resolve analysis.tdf eagerly so an I/O error surfaces as FileNotReadable
    // here, rather than being masked by isImagingDataset() (which swallows
    // exceptions to behave as a non-throwing probe). The metadata below is
    // read from it, the frames by BrukerTimsFile.
    std::unique_ptr<TempDir> tdf_dir; // holds the analysis.tdf of a .d.zip
    const std::string tdf = resolveTdfPath_(path, tdf_dir);

    if (config.strict_imaging_only && !isImagingTdf(tdf))
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                    "Not a MALDI imaging dataset (MaldiApplicationType != 'Imaging')", path);
    }

    const std::vector<MaldiPixel> rows = maldiFrameInfo(tdf);

    // Stable-index rule: one spectrum per row of the Frames table, in frame-id order. Read and checked before the
    // inner loader runs: it sizes a vector by the frame id, so a file this loader rejects must not reach it.
    struct FrameRow
    {
      Int id;
      double time;
      Int msms_type;
    };
    std::vector<FrameRow> frames;
    {
      SqliteConnector conn(tdf, SqliteConnector::SqlOpenMode::READ_ONLY);
      sqlite3_stmt* stmt = nullptr;
      Internal::SqliteHelper::prepareStatement(conn, &stmt, "SELECT Id, Time, MsMsType FROM Frames ORDER BY Id;");
      // finalized also when intColumn() throws, before the connection closes
      const std::unique_ptr<sqlite3_stmt, decltype(&sqlite3_finalize)> stmt_guard(stmt, &sqlite3_finalize);
      int rc;
      while ((rc = sqlite3_step(stmt)) == SQLITE_ROW)
      {
        // a frame id is not negative: BrukerTimsFile reads it as unsigned 32-bit, and parseFrameId() returns -1
        // for a native ID without a frame id
        const Int64 id = sqlite3_column_int64(stmt, 0);
        frames.push_back({intColumn(stmt, 0, 0, tdf, "Frames", id), sqlite3_column_double(stmt, 1),
                          intColumn(stmt, 2, std::numeric_limits<Int>::min(), tdf, "Frames", id)});
      }
      if (rc != SQLITE_DONE)
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, tdf,
                                    std::string("reading Frames failed: ") + sqlite3_errmsg(sqlite3_db_handle(stmt)));
      }
    }
    std::unordered_map<Int, Size> frame_to_index;
    frame_to_index.reserve(frames.size());
    for (Size i = 0; i < frames.size(); ++i)
    {
      frame_to_index[frames[i].id] = i;
    }

    BrukerTimsFile::Config inner_config = config.inner_config;
    inner_config.export_mode = BrukerTimsFile::Config::ExportMode::FRAME;
    inner_config.load_ms1 = true;
    inner_config.load_ms2 = true;

    MSExperiment ms_exp;
    BrukerTimsFile inner;
    inner.setLogType(this->getLogType());
    inner.load(path, ms_exp, inner_config);

    // Imaging convention (see MSImagingExperiment): a pixel's acquisition time is not a
    // retention time; keep it as the MetaValue scan_start_time and leave RT at -1.
    for (MSSpectrum& spec : ms_exp)
    {
      if (spec.getRT() >= 0.0)
      {
        spec.setMetaValue(MSImagingKeys::SCAN_START_TIME, spec.getRT());
      }
      spec.setRT(-1.0);
    }

    // The inner loader returns its spectra sorted by time: place them by the frame id of their native ID
    std::vector<MSSpectrum> spectra(frames.size());
    std::vector<bool> delivered(frames.size(), false);
    for (MSSpectrum& spec : ms_exp)
    {
      const auto it = frame_to_index.find(parseFrameId(spec.getNativeID()));
      // no test: a consistent file cannot deliver a frame that its Frames table lacks
      if (it == frame_to_index.end())
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path,
                                    "delivered spectrum '" + spec.getNativeID() + "' has no row in the Frames table");
      }
      spectra[it->second] = std::move(spec);
      delivered[it->second] = true;
    }
    // A frame excluded by the configured frame or retention-time range is kept empty, without being decoded
    for (Size i = 0; i < frames.size(); ++i)
    {
      if (delivered[i]) { continue; }
      MSSpectrum& spec = spectra[i];
      spec.setNativeID("frame=" + StringUtils::toStr(frames[i].id));
      spec.setMSLevel(frames[i].msms_type == 0 ? 1 : 2);
      spec.setType(SpectrumSettings::SpectrumType::CENTROID);
      spec.setRT(-1.0);
      if (frames[i].time >= 0.0)
      {
        spec.setMetaValue(MSImagingKeys::SCAN_START_TIME, frames[i].time);
      }
      spec.setMetaValue(MSImagingKeys::FILTERED_BY_LOAD_OPTION, true);
    }

    const PixelSize pixel_size = pixelSize(tdf);

    // The raster comes from every MaldiFrameInfo row whose frame exists; an emptied frame owns no pixel
    std::vector<CoordinateRecord> records;
    records.reserve(rows.size());
    Size missing = 0;
    for (const MaldiPixel& row : rows)
    {
      const auto it = frame_to_index.find(row.frame_id);
      if (it == frame_to_index.end()) { ++missing; continue; }
      // The spectrum carries the coordinates of its MaldiFrameInfo row as the file states them
      MSSpectrum& spec = spectra[it->second];
      spec.setMetaValue(MSImagingKeys::COORDINATE_X, row.x);
      spec.setMetaValue(MSImagingKeys::COORDINATE_Y, row.y);
      spec.setMetaValue(MSImagingKeys::COORDINATE_Z, row.z);
      records.push_back({FileCoord{row.x, row.y, row.z}, SpectrumIndex(it->second), !delivered[it->second]});
    }
    if (missing > 0)
    {
      OPENMS_LOG_WARN << "BrukerTimsImagingFile: left out " << missing
                      << " MaldiFrameInfo row(s) whose frame is not in the Frames table." << std::endl;
    }

    ms_exp.getSpectra() = std::move(spectra);
    ms_exp.updateRanges(); // BrukerTimsFile computed the RT range from the frame times

    MSImagingGeometry geometry = MSImagingGeometry::fromCoordinates(records, BuildOptions{pixel_size});
    exp = MSImagingExperiment(std::move(ms_exp), std::move(geometry));
  }

} // namespace OpenMS

#endif // WITH_OPENTIMS
