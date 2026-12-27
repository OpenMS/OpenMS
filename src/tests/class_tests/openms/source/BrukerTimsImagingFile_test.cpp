// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause

#include <OpenMS/config.h>

#ifdef WITH_OPENTIMS

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/FORMAT/BrukerTimsFile.h>
#include <OpenMS/FORMAT/BrukerTimsImagingFile.h>
#include <OpenMS/FORMAT/ImzMLFile.h>
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/FORMAT/SqliteConnector.h>
#include <OpenMS/FORMAT/ZipArchiveFile.h>
#include <OpenMS/FORMAT/ZstdCompression.h>
#include <OpenMS/IMAGING/MSImagingExperiment.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/TempFiles.h>

#include "BrukerTimsTestData.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <set>
#include <sstream>

using namespace OpenMS;
using namespace std;
using namespace BrukerTimsTestData;

START_TEST(BrukerTimsImagingFile, "$Id$")

TempDir tmp(false);

START_SECTION(static bool isImagingDataset(const String& path))
{
  // Imaging dataset
  const std::string d_img = createFakeD(tmp.getPath(), "imaging", "Imaging",
                                    {{1, 0, 0, 0}, {2, 1, 0, 0}, {3, 0, 1, 0}, {4, 1, 1, 0}});
  TEST_EQUAL(BrukerTimsImagingFile::isImagingDataset(d_img), true)

  // SingleSpectra dataset (dried droplet)
  const std::string d_dd  = createFakeD(tmp.getPath(), "droplet", "SingleSpectra",
                                    {{1, 0, 0, 0}});
  TEST_EQUAL(BrukerTimsImagingFile::isImagingDataset(d_dd), false)

  // Missing folder
  TEST_EQUAL(BrukerTimsImagingFile::isImagingDataset(tmp.getPath() + "/does_not_exist.d"), false)
}
END_SECTION

START_SECTION(static String readGlobalMetadataValue(const String& d_folder, const String& key))
{
  const std::string d = createFakeD(tmp.getPath(), "gm", "Imaging",
                                {{1, 0, 0, 0}}, /*with_z_column=*/false, /*spot=*/"50");
  TEST_EQUAL(BrukerTimsImagingFile::readGlobalMetadataValue(d, "MaldiApplicationType"), "Imaging")
  TEST_EQUAL(BrukerTimsImagingFile::readGlobalMetadataValue(d, "MaldiSpotSize_um"), "50")
  TEST_EQUAL(BrukerTimsImagingFile::readGlobalMetadataValue(d, "UnknownKey"), "")

  TEST_EXCEPTION(Exception::FileNotReadable,
                 BrukerTimsImagingFile::readGlobalMetadataValue(tmp.getPath() + "/nope.d", "MaldiApplicationType"))
}
END_SECTION

START_SECTION(static std::vector<MaldiPixel> readMaldiFrameInfo(const String& d_folder))
{
  // 2x2 grid with deliberate offset (XIndexPos in {10, 11}, YIndexPos in {5, 6}).
  // readMaldiFrameInfo does not normalize; it returns raw coords.
  const std::string d = createFakeD(tmp.getPath(), "grid2x2", "Imaging",
                                {{10, 10, 5, 0}, {11, 11, 5, 0}, {12, 10, 6, 0}, {13, 11, 6, 0}});
  auto rows = BrukerTimsImagingFile::readMaldiFrameInfo(d);
  TEST_EQUAL(rows.size(), 4)
  TEST_EQUAL(rows[0].frame_id, 10)
  TEST_EQUAL(rows[0].x, 10)
  TEST_EQUAL(rows[0].y, 5)
  TEST_EQUAL(rows[3].frame_id, 13)
  TEST_EQUAL(rows[3].x, 11)
  TEST_EQUAL(rows[3].y, 6)
  TEST_EQUAL(rows[0].z, 0) // the table has no ZIndexPos column

  // ZIndexPos column is present: z is the value of the column (2 here), not the default 0.
  const std::string d_with_z = createFakeD(tmp.getPath(), "withz", "Imaging",
                                       {{1, 3, 4, 2}, {2, 3, 5, 2}}, /*with_z_column=*/true);
  auto rows_z = BrukerTimsImagingFile::readMaldiFrameInfo(d_with_z);
  TEST_EQUAL(rows_z.size(), 2)
  TEST_EQUAL(rows_z[0].x, 3)
  TEST_EQUAL(rows_z[0].y, 4)
  TEST_EQUAL(rows_z[1].y, 5)
  TEST_EQUAL(rows_z[0].z, 2)
  TEST_EQUAL(rows_z[1].z, 2)

  // Empty MaldiFrameInfo -> ParseError
  const std::string d_empty = createFakeD(tmp.getPath(), "empty", "Imaging", {});
  TEST_EXCEPTION(Exception::ParseError, BrukerTimsImagingFile::readMaldiFrameInfo(d_empty))

  // A value that does not fit an Int is rejected, not truncated to its low 32 bits: one case per column
  const std::string int_range = ", outside the supported range -2147483648 to 2147483647 in: ";
  for (const auto& [name, update, message] : std::vector<std::tuple<std::string, std::string, std::string>>{
         {"big_x", "XIndexPos = 4294967296", "MaldiFrameInfo.XIndexPos of frame 2 is 4294967296"},
         {"small_y", "YIndexPos = -2147483649", "MaldiFrameInfo.YIndexPos of frame 2 is -2147483649"},
         {"big_z", "ZIndexPos = 4294967297", "MaldiFrameInfo.ZIndexPos of frame 2 is 4294967297"}})
  {
    const std::string d_big = createFakeD(tmp.getPath(), name, "Imaging", {{1, 0, 0, 1}, {2, 1, 0, 1}}, true);
    SqliteConnector(d_big + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE)
      .executeStatement("UPDATE MaldiFrameInfo SET " + update + " WHERE Frame = 2;");
    TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, BrukerTimsImagingFile::readMaldiFrameInfo(d_big),
                                message + int_range + d_big + "/analysis.tdf")
  }
  // a frame is not negative and not above INT_MAX
  const std::string d_big_frame = createFakeD(tmp.getPath(), "big_frame", "Imaging", {{1, 0, 0, 1}, {2, 1, 0, 1}}, true);
  SqliteConnector(d_big_frame + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE)
    .executeStatement("UPDATE MaldiFrameInfo SET Frame = 4294967297 WHERE Frame = 2;");
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, BrukerTimsImagingFile::readMaldiFrameInfo(d_big_frame),
                              "MaldiFrameInfo.Frame of frame 4294967297 is 4294967297, outside the supported range 0 to "
                              "2147483647 in: " + d_big_frame + "/analysis.tdf")
  const std::string d_negative_frame = createFakeD(tmp.getPath(), "negative_frame", "Imaging", {{-1, 0, 0, 1}, {2, 1, 0, 1}});
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, BrukerTimsImagingFile::readMaldiFrameInfo(d_negative_frame),
                              "MaldiFrameInfo.Frame of frame -1 is -1, outside the supported range 0 to 2147483647 in: "
                              + d_negative_frame + "/analysis.tdf")

  // A value not stored as an integer is rejected, not read as 0 (NULL) or converted (text)
  for (const auto& [name, update, message] : std::vector<std::tuple<std::string, std::string, std::string>>{
         {"null_z", "ZIndexPos = NULL", "MaldiFrameInfo.ZIndexPos in row 2 is not stored as an integer"},
         {"text_x", "XIndexPos = 'x1'", "MaldiFrameInfo.XIndexPos in row 2 is not stored as an integer"}})
  {
    const std::string d_type = createFakeD(tmp.getPath(), name, "Imaging", {{1, 0, 0, 1}, {2, 1, 0, 1}}, true);
    SqliteConnector(d_type + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE)
      .executeStatement("UPDATE MaldiFrameInfo SET " + update + " WHERE Frame = 2;");
    TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, BrukerTimsImagingFile::readMaldiFrameInfo(d_type),
                                message + " in: " + d_type + "/analysis.tdf")
  }
}
END_SECTION

START_SECTION([EXTRA] readMaldiFrameInfo: a damaged MaldiFrameInfo is rejected and not read in part)
{
  // As Bruker declares it (Frame INTEGER PRIMARY KEY): the scan reads the table in rowid order and meets the damaged
  // page after some rows
  const std::string d = tmp.getPath() + "/damaged.d";
  std::filesystem::create_directories(d);
  const std::string db = d + "/analysis.tdf";
  SqliteConnector(db, SqliteConnector::SqlOpenMode::READWRITE_OR_CREATE)
    .executeStatement("PRAGMA page_size = 1024; "
                      "CREATE TABLE MaldiFrameInfo (Frame INTEGER PRIMARY KEY, XIndexPos INTEGER, YIndexPos INTEGER, SpotName TEXT); "
                      "WITH RECURSIVE n(i) AS (SELECT 1 UNION ALL SELECT i + 1 FROM n WHERE i < 3000) "
                      "INSERT INTO MaldiFrameInfo SELECT i, i % 20, i / 20, printf('%040d', i) FROM n;");
  TEST_EQUAL(BrukerTimsImagingFile::readMaldiFrameInfo(d).size(), 3000)
  {
    // overwrite one late page (not the last) with bytes that are not a valid page
    const std::uintmax_t pages = std::filesystem::file_size(db) / 1024;
    std::fstream f(db.c_str(), std::ios::in | std::ios::out | std::ios::binary);
    f.seekp(static_cast<std::streamoff>((pages - 3) * 1024));
    f.write(std::string(1024, '\xff').data(), 1024);
  }
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, BrukerTimsImagingFile::readMaldiFrameInfo(d),
                              "reading MaldiFrameInfo failed: database disk image is malformed in: " + db)
}
END_SECTION

START_SECTION(static PixelSize readPixelSize(const std::string& d_folder))
{
  // MaldiSpotSize_um: the value on both axes, in micrometer
  const std::string d = createFakeD(tmp.getPath(), "pixel_size", "Imaging", {{1, 0, 0, 0}}, false, "50");
  const PixelSize size = BrukerTimsImagingFile::readPixelSize(d);
  TEST_REAL_SIMILAR(size.x, 50.0)
  TEST_REAL_SIMILAR(size.y, 50.0)
  TEST_EQUAL(size.unit, "micrometer")

  // neither MaldiSpotSize_um nor ImagingAreaSpotSize_um: -1 and "unknown"
  const std::string d_none = createFakeD(tmp.getPath(), "pixel_size_none", "Imaging", {{1, 0, 0, 0}});
  const PixelSize none = BrukerTimsImagingFile::readPixelSize(d_none);
  TEST_REAL_SIMILAR(none.x, -1.0)
  TEST_REAL_SIMILAR(none.y, -1.0)
  TEST_EQUAL(none.unit, "unknown")

  // without MaldiSpotSize_um: ImagingAreaSpotSize_um
  const std::string d_area = createFakeD(tmp.getPath(), "pixel_size_area", "Imaging", {{1, 0, 0, 0}});
  SqliteConnector(d_area + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE)
    .executeStatement("INSERT INTO GlobalMetadata (Key, Value) VALUES ('ImagingAreaSpotSize_um', '30');");
  const PixelSize area = BrukerTimsImagingFile::readPixelSize(d_area);
  TEST_REAL_SIMILAR(area.x, 30.0)
  TEST_REAL_SIMILAR(area.y, 30.0)
  TEST_EQUAL(area.unit, "micrometer")

  // MaldiSpotSize_um not a positive number: ImagingAreaSpotSize_um
  const std::string d_zero = createFakeD(tmp.getPath(), "pixel_size_zero", "Imaging", {{1, 0, 0, 0}}, false, "0");
  SqliteConnector(d_zero + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE)
    .executeStatement("INSERT INTO GlobalMetadata (Key, Value) VALUES ('ImagingAreaSpotSize_um', '30');");
  const PixelSize zero = BrukerTimsImagingFile::readPixelSize(d_zero);
  TEST_REAL_SIMILAR(zero.x, 30.0)
  TEST_REAL_SIMILAR(zero.y, 30.0)
  TEST_EQUAL(zero.unit, "micrometer")

  // neither key a positive number: -1 and "unknown"
  const std::string d_invalid = createFakeD(tmp.getPath(), "pixel_size_invalid", "Imaging", {{1, 0, 0, 0}}, false, "0");
  SqliteConnector(d_invalid + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE)
    .executeStatement("INSERT INTO GlobalMetadata (Key, Value) VALUES ('ImagingAreaSpotSize_um', '-5');");
  const PixelSize invalid = BrukerTimsImagingFile::readPixelSize(d_invalid);
  TEST_REAL_SIMILAR(invalid.x, -1.0)
  TEST_REAL_SIMILAR(invalid.y, -1.0)
  TEST_EQUAL(invalid.unit, "unknown")
}
END_SECTION

START_SECTION(void load(const String& path, MSImagingExperiment& exp))
{
  // Non-existent path -> FileNotReadable.
  BrukerTimsImagingFile f;
  MSImagingExperiment exp;
  TEST_EXCEPTION(Exception::FileNotReadable, f.load(tmp.getPath() + "/nope.d", exp))

  // .d folder exists but analysis.tdf is missing -> FileNotReadable
  // (must not be masked as InvalidValue by the strict-imaging check).
  const std::string d_no_tdf = tmp.getPath() + "/no_tdf.d";
  std::filesystem::create_directories(d_no_tdf.c_str());
  TEST_EXCEPTION(Exception::FileNotReadable, f.load(d_no_tdf, exp))

  // TSF data (MALDI without ion mobility, written for most MALDI imaging runs): the pixels of MaldiFrameInfo in
  // analysis.tsf, a spectrum per frame (one peak each, see addTsfFrames()), without ion mobility
  const std::string d_tsf = createFakeD(tmp.getPath(), "tsf_load", "Imaging", {{1, 12, 11, 0}, {2, 13, 11, 0}, {3, 12, 12, 0}},
                                        false, "20", "analysis.tsf");
  addTsfFrames(d_tsf, 3);
  f.load(d_tsf, exp);
  TEST_EQUAL(exp.getMSExperiment().size(), 3)
  TEST_EQUAL(exp.getGeometry().getWidth(), 2)
  TEST_EQUAL(exp.getGeometry().getHeight(), 2)
  TEST_REAL_SIMILAR(exp.getGeometry().getPixelSizeX(), 20.0)
  const auto& pixels = exp.getGeometry().getPixels();
  TEST_EQUAL(pixels.size(), 3)
  for (const auto& pixel : pixels)
  {
    const MSSpectrum& spec = exp.getMSExperiment()[pixel.spectrum_index.value()];
    TEST_EQUAL(spec.size(), 1)
    TEST_FALSE(spec.containsIMData())
    if (spec.size() != 1) continue;
    TEST_TRUE(std::abs(spec[0].getMZ() - 379.09864007179004) / 379.09864007179004 * 1e6 < 1e-4) // ppm
    // frame 3 is pixel (12, 12), at (0, 1) after the shift to zero; frame 2 is (13, 11) -> (1, 0)
    const std::string frame = spec.getNativeID();
    if (frame == "frame=3") TEST_TRUE(pixel.x == 0 && pixel.y == 1 && spec[0].getIntensity() == 300.0)
    if (frame == "frame=2") TEST_TRUE(pixel.x == 1 && pixel.y == 0 && spec[0].getIntensity() == 200.0)
  }

  // Every spectrum carries the coordinates of its MaldiFrameInfo row as the file states them (not shifted to zero) as
  // coordinate_x/y/z, and the time of its frame (see addTsfFrames()) as scan_start_time. The table has no ZIndexPos
  // column, so z is 0, and the geometry maps plane 0
  const std::map<std::string, std::tuple<int, int, int, double>> expected = {
    {"frame=1", {12, 11, 0, 1.5}}, {"frame=2", {13, 11, 0, 2.5}}, {"frame=3", {12, 12, 0, 3.5}}};
  TEST_TRUE(exp.getGeometry().getRasterStamp() == (RasterStamp{2, 2, 12, 11, 0}))
  TEST_EQUAL(exp.getGeometry().toFile(PixelCoord{1, 0}).z, 0)
  for (const MSSpectrum& spec : exp.getMSExperiment())
  {
    const auto row = expected.find(spec.getNativeID());
    TEST_TRUE(row != expected.end())
    if (row == expected.end()) continue;
    TEST_EQUAL(static_cast<Int>(spec.getMetaValue("coordinate_x")), std::get<0>(row->second))
    TEST_EQUAL(static_cast<Int>(spec.getMetaValue("coordinate_y")), std::get<1>(row->second))
    TEST_EQUAL(static_cast<Int>(spec.getMetaValue("coordinate_z")), std::get<2>(row->second))
    TEST_REAL_SIMILAR(static_cast<double>(spec.getMetaValue("scan_start_time")), std::get<3>(row->second))
  }

  // With a ZIndexPos column (one plane, as load() rejects several), coordinate_z is the value of the column
  const std::string d_tsf_z = createFakeD(tmp.getPath(), "tsf_load_z", "Imaging", {{1, 12, 11, 3}, {2, 13, 11, 3}},
                                          true, "20", "analysis.tsf");
  addTsfFrames(d_tsf_z, 2);
  f.load(d_tsf_z, exp);
  TEST_EQUAL(exp.getMSExperiment().size(), 2)
  for (const MSSpectrum& spec : exp.getMSExperiment())
  {
    TEST_EQUAL(static_cast<Int>(spec.getMetaValue("coordinate_x")), spec.getNativeID() == "frame=1" ? 12 : 13)
    TEST_EQUAL(static_cast<Int>(spec.getMetaValue("coordinate_y")), 11)
    TEST_EQUAL(static_cast<Int>(spec.getMetaValue("coordinate_z")), 3)
  }

  // A Frames value that does not fit the Int it is read into is rejected, not truncated to its low 32 bits; a frame id
  // must also not be negative. One case per column. The table is checked before BrukerTimsFile reads the frames: it
  // sizes a vector by the frame id, so frame 3000000000 (no MaldiFrameInfo row) would request ~288 GB there and
  // frame -1 would write out of bounds
  for (const auto& [name, update, message] : std::vector<std::tuple<std::string, std::string, std::string>>{
         {"tsf_big_id", "Id = 4294967299 WHERE Id = 3",
          "Frames.Id of frame 4294967299 is 4294967299, outside the supported range 0 to 2147483647"},
         {"tsf_huge_id", "Id = 3000000000 WHERE Id = 3",
          "Frames.Id of frame 3000000000 is 3000000000, outside the supported range 0 to 2147483647"},
         {"tsf_negative_id", "Id = -1 WHERE Id = 3",
          "Frames.Id of frame -1 is -1, outside the supported range 0 to 2147483647"},
         {"tsf_big_msms", "MsMsType = 4294967296 WHERE Id = 2",
          "Frames.MsMsType of frame 2 is 4294967296, outside the supported range -2147483648 to 2147483647"}})
  {
    // MaldiFrameInfo has no row for the changed frame
    const std::string d_big = createFakeD(tmp.getPath(), name, "Imaging", {{1, 12, 11, 0}, {2, 13, 11, 0}, {3, 12, 12, 0}},
                                          false, "20", "analysis.tsf");
    addTsfFrames(d_big, 3);
    SqliteConnector(d_big + "/analysis.tsf", SqliteConnector::SqlOpenMode::READWRITE).executeStatement("UPDATE Frames SET " + update + ";");
    TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, f.load(d_big, exp), message + " in: " + d_big + "/analysis.tsf")
  }
}
END_SECTION

START_SECTION([SingleSpectra] strict_imaging_only rejects dried-droplet datasets)
{
  const std::string d_dd = createFakeD(tmp.getPath(), "rej", "SingleSpectra",
                                   {{1, 0, 0, 0}, {2, 1, 0, 0}});
  BrukerTimsImagingFile f;
  MSImagingExperiment exp;
  TEST_EXCEPTION(Exception::InvalidValue, f.load(d_dd, exp))
}
END_SECTION

START_SECTION([EXTRA] '.d.zip' archives)
{
  // The metadata is read from the analysis.tdf of the .d directory that BrukerTimsFile reads from the archive
  // (#10596): it is extracted alone, so the fake .d folders, which hold no frame data, suffice.
  // Zips the directory @p dir (holding .d folders) into an archive next to it
  auto zip = [](const std::string& dir)
  {
    const std::string archive = dir + ".d.zip";
    ZipArchiveFile::zipDirectory(dir, archive);
    return archive;
  };
  const std::string img_dir = tmp.getPath() + "/zip_imaging";
  createFakeD(img_dir, "run", "Imaging", {{1, 0, 0, 0}, {2, 1, 0, 0}, {3, 0, 1, 0}, {4, 1, 1, 0}}, false, "50");
  const std::string img_zip = zip(img_dir);
  TEST_EQUAL(BrukerTimsImagingFile::isImagingDataset(img_zip), true)
  TEST_EQUAL(BrukerTimsImagingFile::readGlobalMetadataValue(img_zip, "MaldiSpotSize_um"), "50")
  TEST_EQUAL(BrukerTimsImagingFile::readMaldiFrameInfo(img_zip).size(), 4)

  const std::string dd_dir = tmp.getPath() + "/zip_droplet";
  createFakeD(dd_dir, "run", "SingleSpectra", {{1, 0, 0, 0}});
  const std::string dd_zip = zip(dd_dir);
  TEST_EQUAL(BrukerTimsImagingFile::isImagingDataset(dd_zip), false)
  // load() checks the metadata in the archive before any frame is read
  BrukerTimsImagingFile f;
  MSImagingExperiment exp;
  TEST_EXCEPTION(Exception::InvalidValue, f.load(dd_zip, exp))

  // As BrukerTimsFile: the shallowest .d (the first by name among equally deep ones), none below __MACOSX
  const std::string nested_dir = tmp.getPath() + "/zip_nested";
  createFakeD(nested_dir + "/__MACOSX", "a", "SingleSpectra", {{1, 0, 0, 0}});
  createFakeD(nested_dir + "/outer", "b", "Imaging", {{1, 0, 0, 0}});
  createFakeD(nested_dir + "/outer", "c", "SingleSpectra", {{1, 0, 0, 0}});
  createFakeD(nested_dir + "/outer/deeper", "a", "SingleSpectra", {{1, 0, 0, 0}});
  TEST_EQUAL(BrukerTimsImagingFile::isImagingDataset(zip(nested_dir)), true) // outer/b.d
  const std::string top_dir = tmp.getPath() + "/zip_top";
  createFakeD(top_dir, "z", "SingleSpectra", {{1, 0, 0, 0}});
  createFakeD(top_dir + "/outer", "a", "Imaging", {{1, 0, 0, 0}});
  TEST_EQUAL(BrukerTimsImagingFile::isImagingDataset(zip(top_dir)), false) // z.d
  // An entry './a.d/analysis.tdf' is extracted to a.d, as deep as b.d, so a.d (the first by name) is read
  const std::string dot_dir = tmp.getPath() + "/zip_dot";
  const std::string dot_a = createFakeD(dot_dir, "a", "Imaging", {{1, 0, 0, 0}, {2, 1, 0, 0}});
  const std::string dot_b = createFakeD(dot_dir, "b", "SingleSpectra", {{1, 0, 0, 0}});
  const std::string dot_zip = dot_dir + ".d.zip";
  ZipArchiveFile::addOrReplaceFromFile(dot_zip, "./a.d/analysis.tdf", dot_a + "/analysis.tdf");
  ZipArchiveFile::addOrReplaceFromFile(dot_zip, "b.d/analysis.tdf", dot_b + "/analysis.tdf");
  TEST_EQUAL(BrukerTimsImagingFile::isImagingDataset(dot_zip), true)
  TEST_EQUAL(BrukerTimsImagingFile::readMaldiFrameInfo(dot_zip).size(), 2)
  // BrukerTimsFile, which reads the frames, takes a.d as well: it refuses the imaging run outside export mode FRAME
  {
    BrukerTimsFile frames;
    MSExperiment frames_exp;
    TEST_EXCEPTION(Exception::InvalidFileType, frames.load(dot_zip, frames_exp))
  }

  // No .d directory with analysis.tdf in the archive
  const std::string empty_dir = tmp.getPath() + "/zip_empty";
  File::makeDir(empty_dir);
  { std::ofstream os((empty_dir + "/readme.txt").c_str()); os << "no Bruker data"; }
  const std::string empty_zip = zip(empty_dir);
  TEST_EQUAL(BrukerTimsImagingFile::isImagingDataset(empty_zip), false)
  TEST_EXCEPTION(Exception::ParseError, BrukerTimsImagingFile::readGlobalMetadataValue(empty_zip, "MaldiApplicationType"))
  TEST_EXCEPTION(Exception::ParseError, f.load(empty_zip, exp))
  TEST_EXCEPTION(Exception::FileNotReadable, f.load(tmp.getPath() + "/missing.d.zip", exp))
}
END_SECTION

START_SECTION([EXTRA] TSF data: the metadata is read from analysis.tsf)
{
  // TSF data (timsTOF without ion mobility, as most MALDI imaging runs) has the GlobalMetadata and MaldiFrameInfo
  // tables of TDF data in analysis.tsf
  const std::string d = createFakeD(tmp.getPath(), "tsf_imaging", "Imaging", {{1, 12, 11, 0}, {2, 13, 11, 0}, {3, 12, 12, 0}},
                                    false, "20", "analysis.tsf");
  TEST_TRUE(BrukerTimsImagingFile::isImagingDataset(d))
  TEST_EQUAL(BrukerTimsImagingFile::readGlobalMetadataValue(d, "MaldiSpotSize_um"), "20")
  auto rows = BrukerTimsImagingFile::readMaldiFrameInfo(d);
  TEST_EQUAL(rows.size(), 3)
  TEST_EQUAL(rows[2].frame_id, 3)
  TEST_EQUAL(rows[2].x, 12)
  TEST_EQUAL(rows[2].y, 12)
  const std::string d_dd = createFakeD(tmp.getPath(), "tsf_droplet", "SingleSpectra", {{1, 0, 0, 0}}, false, "", "analysis.tsf");
  TEST_FALSE(BrukerTimsImagingFile::isImagingDataset(d_dd))

  // A .d with both: analysis.tdf is read, as BrukerTimsFile::detectFormat() reports TDF data for it
  const std::string d_both = createFakeD(tmp.getPath(), "tdf_and_tsf", "SingleSpectra", {{1, 0, 0, 0}});
  std::filesystem::copy_file(d + "/analysis.tsf", d_both + "/analysis.tsf");
  TEST_FALSE(BrukerTimsImagingFile::isImagingDataset(d_both))

  // '.d.zip': the shallowest .d with TSF data, as for TDF data
  const std::string zip_dir = tmp.getPath() + "/zip_tsf";
  createFakeD(zip_dir + "/outer", "a", "SingleSpectra", {{1, 0, 0, 0}}, false, "", "analysis.tsf");
  createFakeD(zip_dir, "b", "Imaging", {{1, 0, 0, 0}, {2, 1, 0, 0}}, false, "", "analysis.tsf");
  const std::string archive = zip_dir + ".d.zip";
  ZipArchiveFile::zipDirectory(zip_dir, archive);
  TEST_TRUE(BrukerTimsImagingFile::isImagingDataset(archive)) // b.d
  TEST_EQUAL(BrukerTimsImagingFile::readMaldiFrameInfo(archive).size(), 2)
  // An archive with TDF data in one .d and TSF data in another: the TDF data is read, even from a deeper .d
  const std::string mixed_dir = tmp.getPath() + "/zip_tdf_tsf";
  createFakeD(mixed_dir, "a", "SingleSpectra", {{1, 0, 0, 0}}, false, "", "analysis.tsf");
  createFakeD(mixed_dir + "/outer", "b", "Imaging", {{1, 0, 0, 0}});
  const std::string mixed = mixed_dir + ".d.zip";
  ZipArchiveFile::zipDirectory(mixed_dir, mixed);
  TEST_TRUE(BrukerTimsImagingFile::isImagingDataset(mixed)) // outer/b.d
}
END_SECTION

START_SECTION([EXTRA] the MALDI spots survive the conversion to imzML and mzML)
{
  // The spectra get the spot names of MaldiFrameInfo as the MetaValue maldi_spot_id; the imzML writer used to drop it,
  // the mzML writer wrote it as a userParam instead of the spotID attribute
  const std::string d = createFakeD(tmp.getPath(), "tsf_spots", "Imaging", {{1, 12, 11, 0}, {2, 13, 11, 0}, {3, 12, 12, 0}},
                                    false, "20", "analysis.tsf");
  addTsfFrames(d, 3);
  {
    SqliteConnector conn(d + "/analysis.tsf", SqliteConnector::SqlOpenMode::READWRITE);
    conn.executeStatement("ALTER TABLE MaldiFrameInfo ADD COLUMN SpotName TEXT;");
    conn.executeStatement("UPDATE MaldiFrameInfo SET SpotName = 'R00X0' || XIndexPos || 'Y0' || YIndexPos;");
  }
  // the spot names of the spectra by native ID
  const auto spots = [](const MSExperiment& exp)
  {
    std::map<std::string, std::string> result;
    for (const MSSpectrum& s : exp) result[s.getNativeID()] = s.getMetaValue("maldi_spot_id", "").toString();
    return result;
  };
  const std::map<std::string, std::string> expected = {{"frame=1", "R00X012Y011"}, {"frame=2", "R00X013Y011"},
                                                       {"frame=3", "R00X012Y012"}};
  MSImagingExperiment img;
  BrukerTimsImagingFile().load(d, img);
  TEST_TRUE(spots(img.getMSExperiment()) == expected)

  // imzML: written as the spotID attribute, read back by the reader
  std::string imzml;
  NEW_TMP_FILE_EXT(imzml, ".imzML");
  ImzMLFile().store(imzml, img);
  MSImagingExperiment img_reloaded;
  ImzMLFile().load(imzml, img_reloaded);
  TEST_TRUE(spots(img_reloaded.getMSExperiment()) == expected)
  // imzML -> imzML
  std::string imzml_again;
  NEW_TMP_FILE_EXT(imzml_again, ".imzML");
  ImzMLFile().store(imzml_again, img_reloaded);
  MSImagingExperiment img_again;
  ImzMLFile().load(imzml_again, img_again);
  TEST_TRUE(spots(img_again.getMSExperiment()) == expected)

  // mzML: the spectra as they are, also mzML -> mzML
  std::string mzml;
  NEW_TMP_FILE(mzml);
  MzMLFile().store(mzml, img.getMSExperiment());
  MSExperiment mzml_reloaded;
  MzMLFile().load(mzml, mzml_reloaded);
  TEST_TRUE(spots(mzml_reloaded) == expected)

  // NEW_TMP_FILE_EXT only tracks the .imzML, so drop the companion .ibd files
  for (const std::string& written : {imzml, imzml_again})
  {
    std::filesystem::remove(written.substr(0, written.size() - 6) + ".ibd");
  }
}
END_SECTION

#ifdef OPENTIMS_TSF_IMAGING_TEST_DATA
START_SECTION([EXTRA] TSF data: a MALDI imaging run as the Bruker SDK reads it)
{
  // MassIVE MSV000088438, 20210920_vc_rugose_1mMTCA_gordon.d (timsTOF fleX). TIMSCONVERT 2.0.0 (Bruker SDK) gives 276
  // spectra with 74188 peaks, at the XIndexPos/YIndexPos of MaldiFrameInfo (x 12..39, y 11..34); frame 1 has 478 peaks,
  // the most intense at m/z 379.0929137613323 (335138 counts), and is spot R00X019Y012.
  BrukerTimsImagingFile f;
  MSImagingExperiment exp;
  f.load(OPENTIMS_TSF_IMAGING_TEST_DATA, exp);
  TEST_EQUAL(exp.getMSExperiment().size(), 276)
  TEST_EQUAL(exp.getGeometry().getPixels().size(), 276)
  TEST_EQUAL(exp.getGeometry().getWidth(), 28)
  TEST_EQUAL(exp.getGeometry().getHeight(), 24)
  Size peaks = 0;
  for (const MSSpectrum& spec : exp.getMSExperiment()) peaks += spec.size();
  TEST_EQUAL(peaks, 74188)
  for (const auto& pixel : exp.getGeometry().getPixels())
  {
    const MSSpectrum& spec = exp.getMSExperiment()[pixel.spectrum_index.value()];
    if (spec.getNativeID() != "frame=1") continue;
    TEST_TRUE(pixel.x == 19 - 12 && pixel.y == 12 - 11)
    TEST_STRING_EQUAL(spec.getMetaValue("maldi_spot_id").toString(), "R00X019Y012")
    TEST_EQUAL(spec.size(), 478)
    if (spec.empty()) continue;
    const auto top = std::max_element(spec.begin(), spec.end(),
      [](const Peak1D& a, const Peak1D& b) { return a.getIntensity() < b.getIntensity(); });
    TEST_REAL_SIMILAR(top->getIntensity(), 335138.0)
    TEST_TRUE(std::abs(top->getMZ() - 379.0929137613323) / 379.0929137613323 * 1e6 < 1e-4) // ppm
  }
}
END_SECTION
#endif

START_SECTION([EXTRA] load: one spectrum per frame in frame order on the lowest z plane with filtered frames kept empty)
{
  // frames 1..4 on two planes (z 0 and 1), zero-based coordinates; frame 1 is acquired last, so the
  // inner loader, which sorts by time, returns it last
  const std::string d = createFakeD(tmp.getPath(), "tsf_two_planes", "Imaging",
                                    {{1, 0, 0, 0}, {2, 1, 0, 0}, {3, 0, 1, 1}, {4, 1, 1, 1}}, true, "20", "analysis.tsf");
  addTsfFrames(d, 4);
  {
    SqliteConnector conn(d + "/analysis.tsf", SqliteConnector::SqlOpenMode::READWRITE);
    conn.executeStatement("UPDATE Frames SET Time = 9.5 WHERE Id = 1;");
  }

  BrukerTimsImagingFile f;
  MSImagingExperiment exp;
  std::ostringstream warnings;
  OPENMS_LOG_WARN.insert(warnings);
  f.load(d, exp);
  OPENMS_LOG_WARN.flush();
  OPENMS_LOG_WARN.remove(warnings);
  Size plane_warnings = 0;
  for (std::string::size_type p = warnings.str().find("more than one z plane"); p != std::string::npos;
       p = warnings.str().find("more than one z plane", p + 1))
  {
    ++plane_warnings;
  }
  TEST_EQUAL(plane_warnings, 1)

  // spectra in frame order
  const MSExperiment& spectra = exp.getMSExperiment();
  TEST_EQUAL(spectra.getNrSpectra(), 4)
  for (Size i = 0; i < spectra.getNrSpectra(); ++i)
  {
    TEST_EQUAL(spectra[i].getNativeID(), "frame=" + StringUtils::toStr(i + 1))
    TEST_FALSE(spectra[i].metaValueExists("filtered_by_load_option"))
  }
  TEST_REAL_SIMILAR(static_cast<double>(spectra[0].getMetaValue("scan_start_time")), 9.5)

  // the lower plane is mapped; the geometry reports the file origin and z plane
  const MSImagingGeometry& geom = exp.getGeometry();
  TEST_TRUE(geom.getRasterStamp() == (RasterStamp{2, 1, 0, 0, 0}))
  TEST_EQUAL(geom.getPixels().size(), 2)
  TEST_TRUE(geom.find(PixelCoord{0, 0}) == SpectrumIndex(0))
  TEST_TRUE(geom.find(PixelCoord{1, 0}) == SpectrumIndex(1))
  TEST_FALSE(geom.getPixelOfSpectrum(SpectrumIndex(2)).has_value())
  for (const MSImagingGeometry::Pixel& p : geom.getPixels())
  {
    const FileCoord c = geom.toFile(PixelCoord{p.x, p.y});
    const MSSpectrum& spec = spectra[p.spectrum_index.value()];
    TEST_EQUAL(c.x, static_cast<Int>(spec.getMetaValue("coordinate_x")))
    TEST_EQUAL(c.y, static_cast<Int>(spec.getMetaValue("coordinate_y")))
    TEST_EQUAL(c.z, static_cast<Int>(spec.getMetaValue("coordinate_z")))
  }

  // a frame range keeps the excluded frames as empty spectra, flagged, and leaves the raster unchanged
  BrukerTimsImagingFile::Config config;
  config.inner_config.frame_id_min = 2;
  config.inner_config.frame_id_max = 3;
  MSImagingExperiment ranged;
  f.load(d, ranged, config);
  const MSExperiment& ranged_spectra = ranged.getMSExperiment();
  TEST_EQUAL(ranged_spectra.getNrSpectra(), 4)
  for (Size i : {0, 3})
  {
    const MSSpectrum& s = ranged_spectra[i];
    TEST_TRUE(s.empty())
    TEST_TRUE(s.metaValueExists("filtered_by_load_option"))
    TEST_EQUAL(s.getNativeID(), "frame=" + StringUtils::toStr(i + 1))
    TEST_EQUAL(s.getMSLevel(), 1)
    TEST_TRUE(s.getType() == SpectrumSettings::SpectrumType::CENTROID)
    TEST_REAL_SIMILAR(s.getRT(), -1.0)
    TEST_EQUAL(static_cast<Int>(s.getMetaValue("coordinate_x")), static_cast<Int>(spectra[i].getMetaValue("coordinate_x")))
    TEST_EQUAL(static_cast<Int>(s.getMetaValue("coordinate_z")), static_cast<Int>(spectra[i].getMetaValue("coordinate_z")))
  }
  TEST_REAL_SIMILAR(static_cast<double>(ranged_spectra[0].getMetaValue("scan_start_time")), 9.5)
  TEST_REAL_SIMILAR(static_cast<double>(ranged_spectra[3].getMetaValue("scan_start_time")), 4.5)
  TEST_EQUAL(ranged_spectra[1].size(), 1)
  TEST_FALSE(ranged_spectra[1].metaValueExists("filtered_by_load_option"))
  TEST_TRUE(ranged.getGeometry().getRasterStamp() == geom.getRasterStamp())
  TEST_EQUAL(ranged.getGeometry().getPixels().size(), 1) // frame 1 is emptied, frame 2 keeps its pixel
  TEST_TRUE(ranged.getGeometry().find(PixelCoord{1, 0}) == SpectrumIndex(1))

  // storing it succeeds; the smallest written coordinate of each axis is 1, and it loads back with its pixels
  std::string imzml;
  NEW_TMP_FILE_EXT(imzml, ".imzML");
  ImzMLFile().store(imzml, exp);
  MSImagingExperiment reloaded;
  ImzMLFile().load(imzml, reloaded);
  TEST_EQUAL(reloaded.getMSExperiment().getNrSpectra(), 4)
  for (const char* key : {"coordinate_x", "coordinate_y", "coordinate_z"})
  {
    Int smallest = std::numeric_limits<Int>::max();
    for (const MSSpectrum& s : reloaded.getMSExperiment()) smallest = std::min(smallest, static_cast<Int>(s.getMetaValue(key)));
    TEST_EQUAL(smallest, 1)
  }
  TEST_EQUAL(reloaded.getGeometry().getPixels().size(), 2)
  TEST_TRUE(reloaded.getGeometry().getRasterStamp() == (RasterStamp{2, 1, 1, 1, 1}))
  std::filesystem::remove(imzml.substr(0, imzml.size() - 6) + ".ibd");
}
END_SECTION

START_SECTION([EXTRA] load: two MaldiFrameInfo rows for one frame are rejected)
{
  // a real MaldiFrameInfo has a primary key on Frame; the fixture table has none
  const std::string d = createFakeD(tmp.getPath(), "tsf_duplicate_frame", "Imaging",
                                    {{1, 0, 0, 0}, {2, 1, 0, 0}, {2, 2, 0, 0}, {3, 3, 0, 0}}, false, "20", "analysis.tsf");
  addTsfFrames(d, 3);
  BrukerTimsImagingFile f;
  MSImagingExperiment exp;
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, f.load(d, exp),
                              "MaldiFrameInfo has more than one row for frame 2 in: " + d + "/analysis.tsf")
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, BrukerTimsImagingFile::readMaldiFrameInfo(d),
                              "MaldiFrameInfo has more than one row for frame 2 in: " + d + "/analysis.tsf")
}
END_SECTION

START_SECTION([EXTRA] load: a MaldiFrameInfo row without a frame is left out with a warning)
{
  const std::string d = createFakeD(tmp.getPath(), "tsf_missing_frame", "Imaging",
                                    {{1, 0, 0, 0}, {2, 1, 0, 0}, {3, 2, 0, 0}}, false, "20", "analysis.tsf");
  addTsfFrames(d, 2);
  BrukerTimsImagingFile f;
  MSImagingExperiment exp;
  std::ostringstream warnings;
  OPENMS_LOG_WARN.insert(warnings);
  f.load(d, exp);
  OPENMS_LOG_WARN.flush();
  OPENMS_LOG_WARN.remove(warnings);
  TEST_TRUE(warnings.str().find("left out 1 MaldiFrameInfo row") != std::string::npos)
  TEST_EQUAL(exp.getMSExperiment().getNrSpectra(), 2)
  TEST_TRUE(exp.getGeometry().getRasterStamp() == (RasterStamp{2, 1, 0, 0, 0}))
  TEST_EQUAL(exp.getGeometry().getPixels().size(), 2)

  // loading into an experiment that already holds more spectra
  const std::string d_more = createFakeD(tmp.getPath(), "tsf_more_frames", "Imaging",
                                         {{1, 0, 0, 0}, {2, 1, 0, 0}, {3, 2, 0, 0}, {4, 3, 0, 0}}, false, "20", "analysis.tsf");
  addTsfFrames(d_more, 4);
  MSImagingExperiment reused;
  f.load(d_more, reused);
  TEST_EQUAL(reused.getMSExperiment().getNrSpectra(), 4)
  f.load(d, reused);
  TEST_EQUAL(reused.getMSExperiment().getNrSpectra(), 2)
  TEST_EQUAL(reused.getGeometry().getPixels().size(), 2)
}
END_SECTION

START_SECTION([EXTRA] an experiment with ZIndexPos 0 or above 1 or without ZIndexPos is stored to imzML and loads back with all its pixels)
{
  // without the column z is 0; the store shifts it to 1
  for (const auto& [z, with_z] : std::vector<std::pair<int, bool>>{{0, true}, {3, true}, {0, false}})
  {
    const std::string d = createFakeD(tmp.getPath(), "tsf_z" + StringUtils::toStr(z) + (with_z ? "" : "_no_column"), "Imaging",
                                      {{1, 0, 0, z}, {2, 1, 0, z}, {3, 0, 1, z}}, with_z, "20", "analysis.tsf");
    addTsfFrames(d, 3);
    MSImagingExperiment exp;
    BrukerTimsImagingFile().load(d, exp);
    TEST_EQUAL(exp.getGeometry().getPixels().size(), 3)
    TEST_EQUAL(exp.getGeometry().getRasterStamp().z, z)

    std::string imzml;
    NEW_TMP_FILE_EXT(imzml, ".imzML");
    ImzMLFile().store(imzml, exp);
    MSImagingExperiment reloaded;
    ImzMLFile().load(imzml, reloaded);
    TEST_EQUAL(reloaded.getMSExperiment().getNrSpectra(), 3)
    TEST_EQUAL(reloaded.getGeometry().getPixels().size(), 3)
    TEST_EQUAL(reloaded.getGeometry().getRasterStamp().z, z < 1 ? 1 : z)
    for (const MSSpectrum& s : reloaded.getMSExperiment()) TEST_EQUAL(static_cast<Int>(s.getMetaValue("coordinate_z")), z < 1 ? 1 : z)
    for (Size i = 0; i < 3; ++i)
    {
      const MSImagingGeometry::Pixel& a = exp.getGeometry().getPixels()[i];
      const MSImagingGeometry::Pixel& b = reloaded.getGeometry().getPixels()[i];
      TEST_TRUE(a.x == b.x && a.y == b.y && a.spectrum_index == b.spectrum_index)
    }
    std::filesystem::remove(imzml.substr(0, imzml.size() - 6) + ".ibd");
  }
}
END_SECTION

START_SECTION(([EXTRA] TDF data: one spectrum per frame, a frame with peaks has a mobility array))
{
  // the generated TDF imaging run (BrukerTimsTestData.h): six frames, frame 2 without peaks
  const std::string d = makeTdfImagingRun(tmp.getPath() + "/tdf_imaging.d");
  MSImagingExperiment exp;
  BrukerTimsImagingFile().load(d, exp);
  TEST_EQUAL(exp.getMSExperiment().getNrSpectra(), 6)
  TEST_EQUAL(exp.getGeometry().getPixels().size(), 6)
  TEST_EQUAL(exp.getGeometry().getWidth(), 2)
  TEST_EQUAL(exp.getGeometry().getHeight(), 3)
  const Size expected_peaks[6] = {4, 0, 3, 2, 2, 2};
  for (Size i = 0; i < exp.getMSExperiment().getNrSpectra(); ++i)
  {
    const MSSpectrum& spec = exp.getMSExperiment()[i];
    TEST_STRING_EQUAL(spec.getNativeID(), "frame=" + StringUtils::toStr(i + 1))
    TEST_EQUAL(spec.size(), expected_peaks[i])
    TEST_EQUAL(spec.getMSLevel(), i == 3 ? 2 : 1)
    // the frame without peaks has no data arrays; every other frame has its 1/K0 array, with distinct values
    TEST_EQUAL(spec.containsIMData(), !spec.empty())
    if (!spec.containsIMData()) continue;
    const auto& im = spec.getFloatDataArrays()[spec.getIMData().first];
    TEST_EQUAL(im.size(), spec.size())
    TEST_EQUAL(std::set<float>(im.begin(), im.end()).size() > 1, true)
  }
}
END_SECTION

END_TEST

#else

#include <OpenMS/CONCEPT/ClassTest.h>
START_TEST(BrukerTimsImagingFile, "$Id$")
END_TEST

#endif // WITH_OPENTIMS
