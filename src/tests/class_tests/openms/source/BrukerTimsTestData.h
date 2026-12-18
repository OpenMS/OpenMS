// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

// Writers of generated Bruker .d directories for the Bruker class tests (BrukerTimsFile_test, BrukerTimsImagingFile_test,
// BrukerTimsImagingReader_test, FileHandler_test), and a scoped environment variable. They need SqliteConnector and
// ZstdCompression only.

#pragma once

#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/FORMAT/SqliteConnector.h>
#include <OpenMS/FORMAT/ZstdCompression.h>
#include <OpenMS/SYSTEM/File.h>

#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <optional>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

namespace BrukerTimsTestData
{
  using namespace OpenMS;

  // ---------------------------------------------------------------------------------------------
  // A fake TSF run (timsTOF without ion mobility), SDK-free and small enough to build in a test
  // ---------------------------------------------------------------------------------------------

  // Three peaks of the line spectrum of a MALDI spot run (MassIVE MSV000088438, rs17e_1mgml_no_tims_1_0_C2_MS.d, frame 1):
  // the fractional TOF index stored in analysis.tsf_bin (BrukerTimsFile_test has the m/z of the Bruker SDK, TSF_SDK_MZ)
  inline constexpr double TSF_INDEX[3] = {75182.82477446218, 119863.65367102693, 437635.2683363148};

  struct FakeTsfFrame
  {
    double time = 0.0;
    int msms_type = 0;              ///< 0: MS1, else MS/MS with the precursor below
    std::vector<int> peaks;         ///< indices into TSF_INDEX (or the @p tof_index given to writeFakeTsf())
    std::vector<float> intensities; ///< one per peak
    double trigger_mass = 0.0;      ///< MS/MS frames
    std::string spot{};             ///< MaldiFrameInfo.SpotName, if @p application_type is given to writeFakeTsf()
  };

  // Writes the .d directory @p d with analysis.tsf (the tables of a real run that the reader uses, with the calibration and
  // frame temperatures of the spot run above) and analysis.tsf_bin (one block per frame: its size, the size of the line
  // spectrum, the zstd-compressed line spectrum, and a profile part). @p application_type: MaldiApplicationType ("" none).
  // @p tof_index: the TOF indices that FakeTsfFrame::peaks index into.
  inline std::string writeFakeTsf(const std::string& d, const std::vector<FakeTsfFrame>& frames,
                                 const std::string& application_type = "", const std::string& compression = "3",
                                 const double* tof_index = TSF_INDEX)
  {
    std::filesystem::create_directories(d);
    const auto num = [](double value)
    {
      std::ostringstream os;
      os.precision(17);
      os << value;
      return os.str();
    };
    SqliteConnector conn(d + "/analysis.tsf", SqliteConnector::SqlOpenMode::READWRITE_OR_CREATE);
    conn.executeStatement("CREATE TABLE GlobalMetadata (Key TEXT PRIMARY KEY, Value TEXT);");
    conn.executeStatement("INSERT INTO GlobalMetadata VALUES ('SchemaType', 'TSF'), ('TimsCompressionType', '" + compression + "'), "
                          "('MzAcqRangeLower', '100.000000'), ('MzAcqRangeUpper', '2000.000000'), ('DigitizerNumSamples', '439445'), "
                          "('AcquisitionSoftware', 'timsTOF'), ('InstrumentVendor', 'Bruker'), ('InstrumentName', 'timsTOF fleX'), "
                          "('InstrumentFamily', '9'), ('AcquisitionDateTime', '2021-10-08T16:01:31.867-07:00');");
    if (!application_type.empty())
    {
      conn.executeStatement("INSERT INTO GlobalMetadata VALUES ('MaldiApplicationType', '" + application_type + "');");
    }
    conn.executeStatement("CREATE TABLE MzCalibration (Id INTEGER PRIMARY KEY, ModelType INTEGER, DigitizerTimebase REAL, "
                          "DigitizerDelay REAL, T1 REAL, T2 REAL, dC1 REAL, dC2 REAL, C0 REAL, C1 REAL, C2 REAL, C3 REAL, C4 REAL);");
    conn.executeStatement("INSERT INTO MzCalibration VALUES (1, 1, 0.19999999999999998, 25627.6, 25.661657387366994, "
                          "27.37440317917224, 20.0, 0.0, 314.2024623155012, 156059.18973537948, -0.0020587980315838962, 0.0, 0.0);");
    conn.executeStatement("CREATE TABLE Frames (Id INTEGER PRIMARY KEY, Time REAL, Polarity CHAR(1), ScanMode INTEGER, MsMsType INTEGER, "
                          "TimsId INTEGER, MaxIntensity INTEGER, SummedIntensities INTEGER, NumPeaks INTEGER, MzCalibration INTEGER, "
                          "T1 REAL, T2 REAL, PropertyGroup INTEGER);");
    conn.executeStatement("CREATE TABLE FrameMsMsInfo (Frame INTEGER PRIMARY KEY, Parent INTEGER, TriggerMass REAL, IsolationWidth REAL, "
                          "PrecursorCharge INTEGER, CollisionEnergy REAL);");
    if (!application_type.empty())
    {
      conn.executeStatement("CREATE TABLE MaldiFrameInfo (Frame INTEGER PRIMARY KEY, Chip INTEGER, SpotName TEXT, RegionNumber INTEGER, "
                            "XIndexPos INTEGER, YIndexPos INTEGER);");
    }

    std::ofstream bin((d + "/analysis.tsf_bin").c_str(), std::ios::binary);
    uint64_t offset = 0;
    int parent = 0;
    for (size_t i = 0; i < frames.size(); ++i)
    {
      const FakeTsfFrame& frame = frames[i];
      const int id = static_cast<int>(i) + 1;
      const size_t n = frame.peaks.size();
      std::string line(n * (sizeof(double) + sizeof(float)), '\0');
      for (size_t k = 0; k < n; ++k)
      {
        std::memcpy(&line[k * sizeof(double)], &tof_index[frame.peaks[k]], sizeof(double));
        std::memcpy(&line[n * sizeof(double) + k * sizeof(float)], &frame.intensities[k], sizeof(float));
      }
      std::string line_zstd, profile_zstd;
      ZstdCompression::compressData(line.data(), line.size(), line_zstd);
      const std::string profile(64, '\0');
      ZstdCompression::compressData(profile.data(), profile.size(), profile_zstd);
      const uint32_t header[2] = {static_cast<uint32_t>(8 + line_zstd.size() + profile_zstd.size()), static_cast<uint32_t>(line_zstd.size())};
      bin.write(reinterpret_cast<const char*>(header), sizeof(header));
      bin.write(line_zstd.data(), line_zstd.size());
      bin.write(profile_zstd.data(), profile_zstd.size());

      conn.executeStatement("INSERT INTO Frames VALUES (" + std::to_string(id) + ", " + num(frame.time) + ", '+', 20, " +
                            std::to_string(frame.msms_type) + ", " + std::to_string(offset) + ", 0, 0, " + std::to_string(n) +
                            ", 1, 25.69411772046709, 27.491792202523506, 1);");
      offset += header[0];
      if (frame.msms_type == 0)
      {
        parent = id;
      }
      else
      {
        conn.executeStatement("INSERT INTO FrameMsMsInfo VALUES (" + std::to_string(id) + ", " + std::to_string(parent) + ", " +
                              num(frame.trigger_mass) + ", 4.0, 2, 20.0);");
      }
      if (!application_type.empty())
      {
        conn.executeStatement("INSERT INTO MaldiFrameInfo VALUES (" + std::to_string(id) + ", 0, '" + frame.spot + "', -1, " +
                              std::to_string(i % 2) + ", " + std::to_string(i / 2) + ");");
      }
    }
    return d;
  }

  // ---------------------------------------------------------------------------------------------
  // A TDF run with frames that have scans (ion mobility)
  // ---------------------------------------------------------------------------------------------

  // One frame of makeSyntheticTdf()
  struct SyntheticFrame
  {
    uint32_t id = 1;
    int msms_type = 0;      // 0: MS1, 8: DDA-PASEF, 9: DIA-PASEF
    char polarity = '+';
    uint32_t num_peaks = 0; // the reader decodes only frames with peaks
  };

  // A peak of a frame of makeSyntheticTdf() that has valid frame data
  struct SyntheticPeak
  {
    uint32_t scan;
    uint32_t tof;
    uint32_t intensity;
  };

  // The frame data of TimsCompressionType 2 for @p peaks (ordered by scan and TOF index), as opentims decodes it:
  // num_scans + 2 * peaks little-endian uint32 values, byte-shuffled and compressed with zstd. Value s + 1 is twice
  // the number of peaks of scan s (the last scan has the rest), then the peaks follow scan by scan as (TOF index
  // increment, intensity), the first increment of a scan counted from -1.
  inline std::string syntheticFrameData(uint32_t num_scans, const std::vector<SyntheticPeak>& peaks)
  {
    std::vector<uint32_t> values(num_scans, 0);
    for (const SyntheticPeak& peak : peaks)
    {
      if (peak.scan + 1 < num_scans) values[peak.scan + 1] += 2;
    }
    for (size_t i = 0; i < peaks.size(); ++i)
    {
      const bool first_of_scan = i == 0 || peaks[i].scan != peaks[i - 1].scan;
      values.push_back(first_of_scan ? peaks[i].tof + 1 : peaks[i].tof - peaks[i - 1].tof);
      values.push_back(peaks[i].intensity);
    }
    std::string bytes;
    for (const uint32_t value : values)
    {
      for (int shift = 0; shift < 32; shift += 8) bytes += char((value >> shift) & 0xFF);
    }
    std::string shuffled, compressed;
    ZstdCompression::byteShuffle(bytes.data(), bytes.size(), 4, shuffled);
    ZstdCompression::compressData(shuffled.data(), shuffled.size(), compressed);
    return compressed;
  }

  // A .d directory @p d with the tables and keys opentims and the reader need (no calibration tables: m/z and 1/K0
  // come from the linear models). In analysis.tdf_bin the frames follow each other as the acquisition software writes
  // them: a header of two little-endian uint32 (the size of the frame in bytes, header included, and the number of
  // scans), for a frame with peaks followed by its data. A frame with @p peaks gets valid data (and their number as
  // its number of peaks); the data of any other frame with peaks is 16 bytes that are not zstd data, so it can only
  // give a spectrum without peaks.
  inline std::string makeSyntheticTdf(const std::string& d, const std::vector<SyntheticFrame>& frames,
                                      const std::map<uint32_t, std::vector<SyntheticPeak>>& peaks = {})
  {
    const uint32_t num_scans = 1000; // as real frames (about 900 to 1000)
    File::makeDir(d);
    SqliteConnector conn(d + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE_OR_CREATE);
    conn.executeStatement("CREATE TABLE GlobalMetadata (Key TEXT PRIMARY KEY, Value TEXT);");
    conn.executeStatement("INSERT INTO GlobalMetadata VALUES ('TimsCompressionType', '2'), ('MzAcqRangeLower', '100'), "
                          "('MzAcqRangeUpper', '1700'), ('DigitizerNumSamples', '400000'), "
                          "('OneOverK0AcqRangeLower', '0.6'), ('OneOverK0AcqRangeUpper', '1.6');");
    conn.executeStatement("CREATE TABLE Frames (Id INTEGER PRIMARY KEY, Time REAL, Polarity CHAR(1), MsMsType INTEGER, "
                          "TimsId INTEGER, NumScans INTEGER, NumPeaks INTEGER, AccumulationTime REAL);");
    std::ofstream bin((d + "/analysis.tdf_bin").c_str(), std::ios::binary);
    uint32_t offset = 0;
    for (const SyntheticFrame& frame : frames)
    {
      const auto frame_peaks = peaks.find(frame.id);
      const uint32_t num_peaks = frame_peaks != peaks.end() ? static_cast<uint32_t>(frame_peaks->second.size()) : frame.num_peaks;
      std::string data;
      if (frame_peaks != peaks.end()) data = syntheticFrameData(num_scans, frame_peaks->second);
      else if (num_peaks > 0) data = "not zstd data...";
      const uint32_t size = 8 + static_cast<uint32_t>(data.size());
      for (const uint32_t value : {size, num_scans})
      {
        const char bytes[4] = {char(value & 0xFF), char((value >> 8) & 0xFF), char((value >> 16) & 0xFF), char(value >> 24)};
        bin.write(bytes, 4);
      }
      bin << data;
      conn.executeStatement("INSERT INTO Frames VALUES (" + std::to_string(frame.id) + ", " + std::to_string(frame.id) + ".0, '"
                            + std::string(1, frame.polarity) + "', " + std::to_string(frame.msms_type) + ", "
                            + std::to_string(offset) + ", " + std::to_string(num_scans) + ", " + std::to_string(num_peaks)
                            + ", 100.0);");
      offset += size;
    }
    return d;
  }

  // Makes a run of makeSyntheticTdf() a MALDI imaging run: MaldiApplicationType "Imaging" and MaldiSpotSize_um
  // @p spot_size_um in GlobalMetadata, and a MaldiFrameInfo table with one row per frame of @p frame_ids. Frame i of the
  // list is at x = i % 2, y = i / 2 (as writeFakeTsf() places them), with the spot name "R00X<x>Y<y>".
  inline void addMaldiImaging(const std::string& d, const std::vector<uint32_t>& frame_ids, const std::string& spot_size_um = "20")
  {
    SqliteConnector conn(d + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE);
    conn.executeStatement("INSERT INTO GlobalMetadata VALUES ('MaldiApplicationType', 'Imaging'), ('MaldiSpotSize_um', '"
                          + spot_size_um + "');");
    conn.executeStatement("CREATE TABLE MaldiFrameInfo (Frame INTEGER PRIMARY KEY, Chip INTEGER, SpotName TEXT, RegionNumber INTEGER, "
                          "XIndexPos INTEGER, YIndexPos INTEGER);");
    for (size_t i = 0; i < frame_ids.size(); ++i)
    {
      const std::string x = std::to_string(i % 2), y = std::to_string(i / 2);
      conn.executeStatement("INSERT INTO MaldiFrameInfo VALUES (" + std::to_string(frame_ids[i]) + ", 0, 'R00X" + x + "Y" + y
                            + "', 0, " + x + ", " + y + ");");
    }
  }

  // The generated TDF imaging run of the imaging tests, in the .d directory @p d: six frames on a raster of 2 x 3
  // pixels (addMaldiImaging(), spot size 20 um), with times 1 to 6 s. Frames 1, 3, 5 and 6 are MS1 frames with peaks on
  // several scans, so with several 1/K0 values; frame 3 has two peaks with the same TOF index (the same m/z) on
  // different scans. Frame 2 has no peaks. Frame 4 is a DDA-PASEF (MS/MS) frame with peaks. Frame 5 has negative
  // polarity, the others positive.
  inline std::string makeTdfImagingRun(const std::string& d)
  {
    makeSyntheticTdf(d, {{1, 0, '+', 0}, {2, 0, '+', 0}, {3, 0, '+', 0}, {4, 8, '+', 0}, {5, 0, '-', 0}, {6, 0, '+', 0}},
                     {{1, {{100, 20000, 10}, {100, 30000, 20}, {400, 25000, 30}, {700, 40000, 40}}},
                      {3, {{200, 30000, 50}, {600, 30000, 60}, {600, 35000, 70}}},
                      {4, {{300, 22000, 80}, {500, 26000, 90}}},
                      {5, {{150, 21000, 100}, {850, 21000, 110}}},
                      {6, {{50, 39000, 120}, {950, 41000, 130}}}});
    addMaldiImaging(d, {1, 2, 3, 4, 5, 6});
    return d;
  }

  // The generated TSF imaging run of the imaging tests, in the .d directory @p d (writeFakeTsf(), MaldiApplicationType
  // "Imaging"): six frames on a raster of 2 x 3 pixels, with spot names, whose times are not in frame-id order (frame 1 to
  // 6: 3, 1, 2, 5, 4, 6 s). Frame 2 has no peaks; frame 4 is an MS/MS frame with a precursor; the others are MS1 frames.
  inline std::string makeTsfImagingRun(const std::string& d)
  {
    return writeFakeTsf(d, {{3.0, 0, {0, 1, 2}, {10.0f, 20.0f, 30.0f}, 0.0, "R00X0Y0"},
                            {1.0, 0, {}, {}, 0.0, "R00X1Y0"},
                            {2.0, 0, {2, 0}, {40.0f, 50.0f}, 0.0, "R00X0Y1"},
                            {5.0, 2, {1}, {60.0f}, 379.1, "R00X1Y1"},
                            {4.0, 0, {0, 2}, {70.0f, 80.0f}, 0.0, "R00X0Y2"},
                            {6.0, 0, {1}, {90.0f}, 0.0, "R00X1Y2"}},
                        "Imaging");
  }

  // ---------------------------------------------------------------------------------------------
  // Metadata-only .d directories of MALDI imaging runs (BrukerTimsImagingFile)
  // ---------------------------------------------------------------------------------------------

  // Build a fake .d directory with only an analysis.tdf SQLite file inside.
  // Optional MaldiApplicationType + MaldiFrameInfo rows.
  // Returns the path to the .d folder (a subdir of @p parent).
  // Build a fake .d directory with only an analysis.tdf SQLite file inside
  // (@p db_file "analysis.tsf": TSF data, timsTOF without ion mobility).
  // Each row in @p xyz_rows is (frame, x, y, z); pass z<0 to omit the
  // ZIndexPos column from the schema entirely.
  inline std::string createFakeD(const std::string& parent,
                                 const std::string& name,
                                 const std::string& maldi_application_type,
                                 const std::vector<std::tuple<int,int,int,int>>& xyz_rows,
                                 bool with_z_column = false,
                                 const std::string& spot_size_um = "",
                                 const std::string& db_file = "analysis.tdf")
  {
    const std::string d_path = parent + "/" + name + ".d";
    std::filesystem::create_directories(d_path.c_str());
    const std::string tdf_path = d_path + "/" + db_file;

    SqliteConnector conn(tdf_path, SqliteConnector::SqlOpenMode::READWRITE_OR_CREATE);

    conn.executeStatement("CREATE TABLE GlobalMetadata (Key TEXT PRIMARY KEY, Value TEXT);");
    if (!maldi_application_type.empty())
    {
      conn.executeStatement("INSERT INTO GlobalMetadata (Key, Value) VALUES ('MaldiApplicationType', '"
                             + maldi_application_type + "');");
    }
    if (!spot_size_um.empty())
    {
      conn.executeStatement("INSERT INTO GlobalMetadata (Key, Value) VALUES ('MaldiSpotSize_um', '"
                             + spot_size_um + "');");
    }

    if (with_z_column)
    {
      conn.executeStatement("CREATE TABLE MaldiFrameInfo (Frame INTEGER, XIndexPos INTEGER, YIndexPos INTEGER, ZIndexPos INTEGER);");
    }
    else
    {
      conn.executeStatement("CREATE TABLE MaldiFrameInfo (Frame INTEGER, XIndexPos INTEGER, YIndexPos INTEGER);");
    }
    for (const auto& r : xyz_rows)
    {
      const int frame = std::get<0>(r);
      const int x     = std::get<1>(r);
      const int y     = std::get<2>(r);
      const int z     = std::get<3>(r);
      std::string sql = "INSERT INTO MaldiFrameInfo VALUES (" + StringUtils::toStr(frame) + ", "
                   + StringUtils::toStr(x) + ", " + StringUtils::toStr(y);
      if (with_z_column) { sql += ", " + StringUtils::toStr(z); }
      sql += ");";
      conn.executeStatement(sql);
    }

    return d_path;
  }

  // Adds frames 1..@p n_frames to the TSF .d directory @p d_path (made by createFakeD() with "analysis.tsf"): the
  // MzCalibration and Frames tables, and analysis.tsf_bin with one peak per frame, of intensity 100 * frame id, at a TOF
  // index whose m/z is 379.09864007179004 by the Bruker SDK (MassIVE MSV000088438, rs17e_1mgml_no_tims_1_0_C2_MS.d)
  inline void addTsfFrames(const std::string& d_path, int n_frames)
  {
    SqliteConnector conn(d_path + "/analysis.tsf", SqliteConnector::SqlOpenMode::READWRITE);
    conn.executeStatement("INSERT INTO GlobalMetadata (Key, Value) VALUES ('TimsCompressionType', '3');");
    conn.executeStatement("CREATE TABLE MzCalibration (Id INTEGER PRIMARY KEY, ModelType INTEGER, DigitizerTimebase REAL, "
                          "DigitizerDelay REAL, T1 REAL, T2 REAL, dC1 REAL, dC2 REAL, C0 REAL, C1 REAL, C2 REAL, C3 REAL, C4 REAL);");
    conn.executeStatement("INSERT INTO MzCalibration VALUES (1, 1, 0.19999999999999998, 25627.6, 25.661657387366994, "
                          "27.37440317917224, 20.0, 0.0, 314.2024623155012, 156059.18973537948, -0.0020587980315838962, 0.0, 0.0);");
    conn.executeStatement("CREATE TABLE Frames (Id INTEGER PRIMARY KEY, Time REAL, Polarity CHAR(1), MsMsType INTEGER, TimsId INTEGER, "
                          "NumPeaks INTEGER, MzCalibration INTEGER, T1 REAL, T2 REAL);");
    std::ofstream bin((d_path + "/analysis.tsf_bin").c_str(), std::ios::binary);
    uint64_t offset = 0;
    for (int id = 1; id <= n_frames; ++id)
    {
      const double index = 119863.65367102693;
      const float intensity = 100.0f * static_cast<float>(id);
      std::string line(sizeof(double) + sizeof(float), '\0');
      std::memcpy(&line[0], &index, sizeof(double));
      std::memcpy(&line[sizeof(double)], &intensity, sizeof(float));
      std::string line_zstd;
      ZstdCompression::compressData(line.data(), line.size(), line_zstd);
      const uint32_t header[2] = {static_cast<uint32_t>(8 + line_zstd.size()), static_cast<uint32_t>(line_zstd.size())};
      bin.write(reinterpret_cast<const char*>(header), sizeof(header));
      bin.write(line_zstd.data(), line_zstd.size());
      conn.executeStatement("INSERT INTO Frames VALUES (" + std::to_string(id) + ", " + std::to_string(id) + ".5, '+', 0, " +
                            std::to_string(offset) + ", 1, 1, 25.69411772046709, 27.491792202523506);");
      offset += header[0];
    }
  }

  // ---------------------------------------------------------------------------------------------
  // Environment
  // ---------------------------------------------------------------------------------------------

  // Sets an environment variable to a value, or removes it, while it lives, and restores its value after
  struct ScopedEnvironmentVariable
  {
    /// Removes @p variable
    explicit ScopedEnvironmentVariable(std::string variable) : ScopedEnvironmentVariable(std::move(variable), std::nullopt) {}

    /// Sets @p variable to @p value; removes it if @p value is empty (std::nullopt)
    ScopedEnvironmentVariable(std::string variable, const std::optional<std::string>& value) : name(std::move(variable))
    {
      if (const char* old_value = std::getenv(name.c_str())) old = old_value;
      set(value ? value->c_str() : nullptr);
    }
    ~ScopedEnvironmentVariable() { set(old ? old->c_str() : nullptr); }
    ScopedEnvironmentVariable(const ScopedEnvironmentVariable&) = delete;
    ScopedEnvironmentVariable& operator=(const ScopedEnvironmentVariable&) = delete;

    void set(const char* value) const
    {
#ifdef OPENMS_WINDOWSPLATFORM
      _putenv_s(name.c_str(), value ? value : ""); // an empty value removes the variable
#else
      if (value) setenv(name.c_str(), value, 1);
      else unsetenv(name.c_str());
#endif
    }

    std::string name;
    std::optional<std::string> old;
  };
} // namespace BrukerTimsTestData
