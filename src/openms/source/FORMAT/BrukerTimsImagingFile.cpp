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

    std::vector<BrukerTimsImagingFile::MaldiPixel> maldiFrameInfo(const std::string& tdf)
    {
      SqliteConnector conn(tdf, SqliteConnector::SqlOpenMode::READ_ONLY);
      if (!conn.tableExists("MaldiFrameInfo"))
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                    tdf, "MaldiFrameInfo table missing");
      }

      // ZIndexPos is an optional column; without it z keeps its default of 1
      const bool has_z = conn.columnExists("MaldiFrameInfo", "ZIndexPos");
      sqlite3_stmt* stmt = nullptr;
      Internal::SqliteHelper::prepareStatement(conn, &stmt,
                                               has_z ? "SELECT Frame, XIndexPos, YIndexPos, ZIndexPos FROM MaldiFrameInfo ORDER BY Frame;"
                                                     : "SELECT Frame, XIndexPos, YIndexPos FROM MaldiFrameInfo ORDER BY Frame;");

      std::vector<BrukerTimsImagingFile::MaldiPixel> rows;
      while (sqlite3_step(stmt) == SQLITE_ROW)
      {
        BrukerTimsImagingFile::MaldiPixel p;
        p.frame_id = sqlite3_column_int(stmt, 0);
        p.x        = sqlite3_column_int(stmt, 1);
        p.y        = sqlite3_column_int(stmt, 2);
        if (has_z) { p.z = sqlite3_column_int(stmt, 3); }
        rows.push_back(p);
      }
      sqlite3_finalize(stmt);

      if (rows.empty())
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                    tdf, "MaldiFrameInfo is empty");
      }
      return rows;
    }
  }

  std::string BrukerTimsImagingFile::resolveTdfPath_(const std::string& path, std::unique_ptr<TempDir>& temp_dir)
  {
    if (File::exists(path) && !File::isDirectory(path) && StringUtils::hasSuffix(StringUtils::toLowered(path), ".zip"))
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
    if (!File::exists(tdf))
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

  void BrukerTimsImagingFile::computeBoundingBox_(const std::vector<MaldiPixel>& rows,
                                                  Int& x_min, Int& y_min,
                                                  UInt& width, UInt& height)
  {
    Int x_max = std::numeric_limits<Int>::min();
    Int y_max = std::numeric_limits<Int>::min();
    x_min = y_min = std::numeric_limits<Int>::max();

    for (const MaldiPixel& p : rows)
    {
      x_min = std::min(x_min, p.x); x_max = std::max(x_max, p.x);
      y_min = std::min(y_min, p.y); y_max = std::max(y_max, p.y);
    }
    width  = static_cast<UInt>(x_max - x_min + 1);
    height = static_cast<UInt>(y_max - y_min + 1);
  }

  void BrukerTimsImagingFile::load(const std::string& path, MSImagingExperiment& exp)
  {
    load(path, exp, Config{});
  }

  void BrukerTimsImagingFile::load(const std::string& path, MSImagingExperiment& exp, const Config& config)
  {
    if (!File::exists(path))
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

    // Reject multi-section datasets — geometry is strictly 2D, callers should
    // split sections into separate MSImagingExperiment objects.
    {
      SqliteConnector conn(tdf, SqliteConnector::SqlOpenMode::READ_ONLY);
      if (conn.columnExists("MaldiFrameInfo", "ZIndexPos"))
      {
        sqlite3_stmt* stmt = nullptr;
        Internal::SqliteHelper::prepareStatement(conn, &stmt, "SELECT COUNT(DISTINCT ZIndexPos) FROM MaldiFrameInfo;");
        int distinct_z = 0;
        if (sqlite3_step(stmt) == SQLITE_ROW) { distinct_z = sqlite3_column_int(stmt, 0); }
        sqlite3_finalize(stmt);
        if (distinct_z > 1)
        {
          throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                        "Multi-section MALDI imaging (>1 distinct ZIndexPos) is out of scope "
                                        "for the 2D MSImagingGeometry; split into per-section .d folders or "
                                        "filter MaldiFrameInfo before loading", path);
        }
      }
    }

    const std::vector<MaldiPixel> rows = maldiFrameInfo(tdf);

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
    ms_exp.updateRanges(); // BrukerTimsFile computed the RT range from the frame times

    std::unordered_map<Int, Size> frame_to_index;
    frame_to_index.reserve(ms_exp.size());
    for (Size i = 0; i < ms_exp.size(); ++i)
    {
      const Int frame_id = parseFrameId(ms_exp[i].getNativeID());
      if (frame_id < 0) { continue; }
      frame_to_index[frame_id] = i;
    }

    Int x_min = 0, y_min = 0;
    UInt width = 0, height = 0;
    computeBoundingBox_(rows, x_min, y_min, width, height);

    MSImagingGeometry geometry;
    geometry.setDimensions(width, height);

    std::string spot_size_str = globalMetadataValue(tdf, "MaldiSpotSize_um");
    if (spot_size_str.empty()) { spot_size_str = globalMetadataValue(tdf, "ImagingAreaSpotSize_um"); }
    double spot_size = -1.0;
    std::string spot_unit = "unknown";
    if (!spot_size_str.empty())
    {
      try
      {
        const double parsed = StringUtils::toDouble(spot_size_str);
        if (std::isfinite(parsed) && parsed > 0)
        {
          spot_size = parsed;
          spot_unit = "micrometer";
        }
      }
      catch (...) {}
    }
    geometry.setPixelSize(spot_size, spot_size, spot_unit);

    Size dropped = 0;
    for (const MaldiPixel& row : rows)
    {
      const auto it = frame_to_index.find(row.frame_id);
      if (it == frame_to_index.end()) { ++dropped; continue; }
      // The spectrum carries the coordinates of its MaldiFrameInfo row as the file states them
      MSSpectrum& spec = ms_exp[it->second];
      spec.setMetaValue(MSImagingKeys::COORDINATE_X, row.x);
      spec.setMetaValue(MSImagingKeys::COORDINATE_Y, row.y);
      spec.setMetaValue(MSImagingKeys::COORDINATE_Z, row.z);
      geometry.addPixel(static_cast<UInt>(row.x - x_min),
                        static_cast<UInt>(row.y - y_min),
                        it->second);
    }
    if (dropped > 0)
    {
      OPENMS_LOG_WARN << "BrukerTimsImagingFile: dropped " << dropped
                      << " pixel(s) whose Frame ID was not present in the loaded spectra." << std::endl;
    }

    exp.setMSExperiment(std::move(ms_exp));
    exp.setGeometry(std::move(geometry));
    exp.validate();
  }

} // namespace OpenMS

#endif // WITH_OPENTIMS
