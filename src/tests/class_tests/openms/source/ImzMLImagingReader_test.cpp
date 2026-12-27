// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/FORMAT/ImzMLImagingReader.h>
///////////////////////////

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/FORMAT/ImzMLFile.h>
#include <OpenMS/FORMAT/OPTIONS/PeakFileOptions.h>
#include <OpenMS/IMAGING/IonImageExtraction.h>
#include <OpenMS/IMAGING/IonImageStack.h>
#include <OpenMS/IMAGING/MSImagingExperiment.h>
#include <OpenMS/IMAGING/OnDiscMSImagingExperiment.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <algorithm>
#include <condition_variable>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <memory>
#include <mutex>
#include <optional>
#include <sstream>
#include <thread>
#include <vector>

using namespace OpenMS;
using namespace std;

namespace
{
  std::string ibdPathFor_(const std::string& imzml_path)
  {
    std::string lower = imzml_path;
    StringUtils::toLower(lower);
    if (StringUtils::hasSuffix(lower, ".imzml"))
    {
      return imzml_path.substr(0, imzml_path.size() - 6) + ".ibd";
    }
    return imzml_path + ".ibd";
  }

  MSSpectrum makePixelSpectrum_(Int x, Int y, UInt ms_level, const vector<pair<double, float>>& peaks)
  {
    MSSpectrum s;
    MSSpectrum::FloatDataArray im, custom;
    im.setName("mean inverse reduced ion mobility array");
    custom.setName("my custom SNR");
    for (const auto& [mz, intensity] : peaks)
    {
      s.push_back(Peak1D(mz, intensity));
      im.push_back(static_cast<float>(mz / 100.0));
      custom.push_back(intensity / 2.0f);
    }
    s.getFloatDataArrays().push_back(im);
    s.getFloatDataArrays().push_back(custom);
    s.setMSLevel(ms_level);
    s.setMetaValue("coordinate_x", x);
    s.setMetaValue("coordinate_y", y);
    s.setMetaValue("coordinate_z", 1);
    return s;
  }

  /**
    Writes a processed imzML with five spectra on a 3 x 2 raster, each with an ion mobility array and a custom array:
    0: (1, 1) MS2, scan start time 10 s;  1: (1, 1) MS1, 12 s (a second spectrum on the pixel of spectrum 0);
    2: (2, 1) MS1, 20 s;  3: (3, 2) MS1, no time;  4: (2, 2) MS1, 30 s.
  */
  void writeFixture_(const std::string& imzml)
  {
    MSExperiment exp;
    exp.addSpectrum(makePixelSpectrum_(1, 1, 2, {{100.0, 1.0f}, {150.0, 2.0f}}));
    exp.addSpectrum(makePixelSpectrum_(1, 1, 1, {{100.0, 4.0f}, {150.0, 8.0f}}));
    exp.addSpectrum(makePixelSpectrum_(2, 1, 1, {{100.0, 16.0f}, {160.0, 32.0f}}));
    exp.addSpectrum(makePixelSpectrum_(3, 2, 1, {{110.0, 64.0f}}));
    exp.addSpectrum(makePixelSpectrum_(2, 2, 1, {{100.0, 128.0f}, {150.0, 256.0f}, {170.0, 512.0f}}));
    exp[0].setMetaValue("scan_start_time", 10.0);
    exp[1].setMetaValue("scan_start_time", 12.0);
    exp[2].setMetaValue("scan_start_time", 20.0);
    exp[4].setMetaValue("scan_start_time", 30.0);
    exp.setMetaValue("imzml:imaging_mode", "processed");
    ImzMLFile().store(imzml, exp);
  }

  vector<SpectrumIndex> allIndices_(Size n)
  {
    vector<SpectrumIndex> v;
    for (Size i = 0; i < n; ++i) v.push_back(SpectrumIndex(i));
    return v;
  }
} // namespace

START_TEST(ImzMLImagingReader, "$Id$")

/////////////////////////////////////////////////////////////

const std::string continuous_path = OPENMS_GET_TEST_DATA_PATH("ImzMLFile_1_Example_Continuous.imzML");
const std::string processed_path = OPENMS_GET_TEST_DATA_PATH("ImzMLFile_2_Example_Processed.imzML");
const std::string precursors_path = OPENMS_GET_TEST_DATA_PATH("ImzMLFile_3_Precursors.imzML");

std::string fixture_path;
NEW_TMP_FILE_EXT(fixture_path, ".imzML")
writeFixture_(fixture_path);

// Parity of the reader with ImzMLFile::load under @p opts: spectra (peaks, data arrays, native ID, MS level,
// RT, meta values, IM peak type and format), coordinate records, every geometry field, the settings.
// Returns the number of filtered spectra.
auto checkParity = [](const std::string& path, const PeakFileOptions& opts) -> Size
{
  ImzMLFile f;
  f.setOptions(opts);
  MSImagingExperiment mem;
  f.load(path, mem);
  const OnDiscMSImagingExperiment disc(make_shared<const ImzMLImagingReader>(path, opts));

  TEST_EQUAL(disc.getNrSpectra(), mem.getNrSpectra())
  const Size n = std::min(disc.getNrSpectra(), mem.getNrSpectra());
  Size n_filtered = 0;
  SpectrumCursor cursor = disc.openCursor();
  for (Size i = 0; i < n; ++i)
  {
    const MSSpectrum& d = cursor.read(SpectrumIndex(i));
    const MSSpectrum& m = mem.getMSExperiment()[i];
    TEST_TRUE(d == m) // peaks, data arrays with their metadata, native ID, MS level, RT, meta values
    TEST_EQUAL(d.getNativeID(), m.getNativeID())
    TEST_EQUAL(d.getMSLevel(), m.getMSLevel())
    TEST_REAL_SIMILAR(d.getRT(), m.getRT())
    TEST_TRUE(d.getIMPeakType() == m.getIMPeakType())
    TEST_TRUE(d.getIMFormat() == m.getIMFormat())
    TEST_TRUE(disc.getSpectrum(SpectrumIndex(i)) == m) // the single-spectrum read
    if (m.metaValueExists("filtered_by_load_option")) ++n_filtered;
  }

  const vector<CoordinateRecord> dc = disc.getCoordinates();
  const vector<CoordinateRecord> mc = mem.getCoordinates();
  TEST_EQUAL(dc.size(), mc.size())
  for (Size i = 0; i < std::min(dc.size(), mc.size()); ++i)
  {
    TEST_EQUAL(dc[i].coord.x, mc[i].coord.x)
    TEST_EQUAL(dc[i].coord.y, mc[i].coord.y)
    TEST_EQUAL(dc[i].coord.z, mc[i].coord.z)
    TEST_EQUAL(dc[i].spectrum_index.value(), mc[i].spectrum_index.value())
    TEST_EQUAL(dc[i].filtered, mc[i].filtered)
  }

  const MSImagingGeometry& dg = disc.getGeometry();
  const MSImagingGeometry& mg = mem.getGeometry();
  TEST_EQUAL(dg.getWidth(), mg.getWidth())
  TEST_EQUAL(dg.getHeight(), mg.getHeight())
  TEST_TRUE(dg.getRasterStamp() == mg.getRasterStamp())
  TEST_REAL_SIMILAR(dg.getPixelSizeX(), mg.getPixelSizeX())
  TEST_REAL_SIMILAR(dg.getPixelSizeY(), mg.getPixelSizeY())
  TEST_EQUAL(dg.getPixelSizeUnit(), mg.getPixelSizeUnit())
  TEST_EQUAL(dg.getNumberOfPixels(), mg.getNumberOfPixels())
  for (Size i = 0; i < std::min(dg.getPixels().size(), mg.getPixels().size()); ++i)
  {
    TEST_EQUAL(dg.getPixels()[i].x, mg.getPixels()[i].x)
    TEST_EQUAL(dg.getPixels()[i].y, mg.getPixels()[i].y)
    TEST_EQUAL(dg.getPixels()[i].spectrum_index.value(), mg.getPixels()[i].spectrum_index.value())
  }

  TEST_TRUE(disc.getExperimentalSettings() == mem.getExperimentalSettings()) // the file-level imzml: meta values
  return n_filtered;
};

START_SECTION((explicit ImzMLImagingReader(const std::string& path, const PeakFileOptions& options = PeakFileOptions(), const std::string& ibd_path = "")))
{
  const ImzMLImagingReader reader(continuous_path);
  TEST_EQUAL(reader.getNrSpectra(), 9)

  // an imzML without its .ibd is rejected, also with a metadata-only option
  std::string no_ibd;
  NEW_TMP_FILE_EXT(no_ibd, ".imzML")
  {
    std::ifstream src(continuous_path.c_str(), std::ios::binary);
    std::ofstream dst(no_ibd.c_str(), std::ios::binary);
    dst << src.rdbuf();
  }
  TEST_EXCEPTION(Exception::FileNotFound, ImzMLImagingReader {no_ibd})
  PeakFileOptions metadata_only;
  metadata_only.setMetadataOnly(true);
  TEST_EXCEPTION(Exception::FileNotFound, (ImzMLImagingReader {no_ibd, metadata_only}))

  // the .ibd path override opens the given file: the copy has no .ibd of its own
  std::string override_imzml;
  NEW_TMP_FILE_EXT(override_imzml, ".imzML")
  {
    std::ifstream src(processed_path.c_str(), std::ios::binary);
    std::ofstream dst(override_imzml.c_str(), std::ios::binary);
    dst << src.rdbuf();
  }
  const ImzMLImagingReader overridden(override_imzml, PeakFileOptions(), ibdPathFor_(processed_path));
  const ImzMLImagingReader original(processed_path);
  TEST_EQUAL(overridden.getNrSpectra(), original.getNrSpectra())
  for (Size i = 0; i < original.getNrSpectra(); ++i)
  {
    const MSSpectrum s = overridden.getSpectrum(SpectrumIndex(i));
    TEST_EQUAL(s.empty(), false)
    TEST_TRUE(s == original.getSpectrum(SpectrumIndex(i)))
  }

  // an m/z or intensity array without IMS:1000101 (external data) is rejected, also with a metadata-only option: a copy of
  // the fixture without the term in its two referenceable parameter groups; the arrays keep their .ibd offset and length
  std::string not_external;
  NEW_TMP_FILE_EXT(not_external, ".imzML")
  {
    std::ifstream src(fixture_path.c_str(), std::ios::binary);
    std::string xml((std::istreambuf_iterator<char>(src)), std::istreambuf_iterator<char>());
    const std::string external = "<cvParam cvRef=\"IMS\" accession=\"IMS:1000101\" name=\"external data\" value=\"true\"/>";
    for (int k = 0; k < 2; ++k)
    {
      const Size pos = xml.find(external);
      TEST_NOT_EQUAL(pos, std::string::npos)
      xml.erase(pos, external.size());
    }
    std::ofstream dst(not_external.c_str(), std::ios::binary);
    dst << xml;
  }
  const std::string message = "imzML spectrum 'spectrum=1' at pixel (1,1,1) has an m/z array without IMS:1000101 (external data); "
                              "imzML requires the m/z and intensity arrays in the .ibd in: " + not_external;
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, (ImzMLImagingReader {not_external, PeakFileOptions(), ibdPathFor_(fixture_path)}),
                              message)
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, (ImzMLImagingReader {not_external, metadata_only, ibdPathFor_(fixture_path)}),
                              message)
}
END_SECTION

START_SECTION(([EXTRA] a UUID in the XML that does not match the .ibd gives a warning, and the reader is constructed))
{
  // a copy of the processed file with another UUID, read with the original .ibd through the override
  std::string other_uuid;
  NEW_TMP_FILE_EXT(other_uuid, ".imzML")
  {
    std::ifstream src(processed_path.c_str(), std::ios::binary);
    std::string xml((std::istreambuf_iterator<char>(src)), std::istreambuf_iterator<char>());
    const std::string uuid = "9d501bdc53444916b7e97e795b02c856"; // IMS:1000080 of the file and the header of its .ibd
    const Size pos = xml.find(uuid);
    TEST_NOT_EQUAL(pos, std::string::npos)
    xml.replace(pos, uuid.size(), "0123456789abcdef0123456789abcdef");
    std::ofstream dst(other_uuid.c_str(), std::ios::binary);
    dst << xml;
  }
  std::ostringstream warnings;
  OPENMS_LOG_WARN.insert(warnings);
  const ImzMLImagingReader mismatch(other_uuid, PeakFileOptions(), ibdPathFor_(processed_path));
  OPENMS_LOG_WARN.flush();
  OPENMS_LOG_WARN.remove(warnings);
  TEST_NOT_EQUAL(warnings.str().find("does not match the universally unique identifier"), std::string::npos)
  const ImzMLImagingReader original(processed_path);
  TEST_EQUAL(mismatch.getNrSpectra(), original.getNrSpectra())
  for (Size i = 0; i < original.getNrSpectra(); ++i)
  {
    const MSSpectrum s = mismatch.getSpectrum(SpectrumIndex(i));
    TEST_EQUAL(s.empty(), false)
    TEST_TRUE(s == original.getSpectrum(SpectrumIndex(i)))
  }
}
END_SECTION

START_SECTION(([EXTRA] the .ibd path is fixed at construction: a later change of the working directory does not change the file a read opens))
{
  // fixture_path is relative to the working directory (NEW_TMP_FILE_EXT)
  TEST_EQUAL(to_path(fixture_path).is_relative(), true)
  const ImzMLImagingReader reader(fixture_path);
  const MSSpectrum before = reader.getSpectrum(SpectrumIndex(4));
  TEST_EQUAL(before.size(), 3)
  {
    // restores the working directory when the block is left, also by an exception
    struct RestoreWorkingDirectory
    {
      std::filesystem::path dir;
      ~RestoreWorkingDirectory()
      {
        std::error_code ec;
        std::filesystem::current_path(dir, ec);
      }
    } restore {std::filesystem::current_path()};
    // the test data folder holds no file of the fixture's name
    std::filesystem::current_path(to_path(OPENMS_GET_TEST_DATA_PATH("")));
    TEST_TRUE(reader.getSpectrum(SpectrumIndex(4)) == before)
  }
  TEST_TRUE(std::filesystem::exists(fixture_path)) // the working directory was restored
}
END_SECTION

START_SECTION((Size getNrSpectra() const))
{
  TEST_EQUAL(ImzMLImagingReader(processed_path).getNrSpectra(), 9)
  TEST_EQUAL(ImzMLImagingReader(precursors_path).getNrSpectra(), 3)
  PeakFileOptions ms2;
  ms2.setMSLevels({2});
  TEST_EQUAL(ImzMLImagingReader(fixture_path, ms2).getNrSpectra(), 5) // filtered spectra keep their index
}
END_SECTION

START_SECTION((std::vector<CoordinateRecord> getCoordinates() const))
{
  PeakFileOptions ms1;
  ms1.setMSLevels({1});
  const vector<CoordinateRecord> records = ImzMLImagingReader(fixture_path, ms1).getCoordinates();
  TEST_EQUAL(records.size(), 5)
  TEST_EQUAL(records[0].coord.x, 1)
  TEST_EQUAL(records[0].coord.y, 1)
  TEST_EQUAL(records[0].coord.z, 1)
  TEST_EQUAL(records[0].filtered, true) // MS2
  TEST_EQUAL(records[1].filtered, false)
  TEST_EQUAL(records[3].coord.x, 3)
  TEST_EQUAL(records[3].coord.y, 2)
  TEST_EQUAL(records[4].spectrum_index.value(), 4)
}
END_SECTION

START_SECTION((PixelSize getPixelSize() const))
{
  // as the loader's geometry
  MSImagingExperiment mem;
  ImzMLFile().load(continuous_path, mem);
  const PixelSize ps = ImzMLImagingReader(continuous_path).getPixelSize();
  TEST_REAL_SIMILAR(ps.x, mem.getGeometry().getPixelSizeX())
  TEST_REAL_SIMILAR(ps.y, mem.getGeometry().getPixelSizeY())
  TEST_EQUAL(ps.unit, mem.getGeometry().getPixelSizeUnit())
  TEST_REAL_SIMILAR(ps.x, 100.0)
}
END_SECTION

START_SECTION((const ExperimentalSettings& getExperimentalSettings() const))
{
  const ImzMLImagingReader reader(continuous_path);
  TEST_EQUAL(reader.getExperimentalSettings().getMetaValue("imzml:imaging_mode"), "continuous")
}
END_SECTION

START_SECTION((std::unique_ptr<SpectrumCursor::Backend> makeCursorBackend(SpectrumContent content) const))
{
  // what each content value reads: Peaks no auxiliary array, Peaks | IonMobility the mobility array only, Full every array
  const ImzMLImagingReader reader(fixture_path);
  const std::unique_ptr<SpectrumCursor::Backend> peaks = reader.makeCursorBackend(SpectrumContent::Peaks);
  const MSSpectrum& p = peaks->read(SpectrumIndex(1));
  TEST_EQUAL(p.size(), 2)
  TEST_EQUAL(p.getFloatDataArrays().size(), 0)
  const std::unique_ptr<SpectrumCursor::Backend> mobility = reader.makeCursorBackend(SpectrumContent::Peaks | SpectrumContent::IonMobility);
  const MSSpectrum& m = mobility->read(SpectrumIndex(1));
  TEST_EQUAL(m.getFloatDataArrays().size(), 1)
  TEST_TRUE(m.containsIMData())
  const std::unique_ptr<SpectrumCursor::Backend> im_only = reader.makeCursorBackend(SpectrumContent::IonMobility); // Peaks is implied
  TEST_EQUAL(im_only->read(SpectrumIndex(1)).getFloatDataArrays().size(), 1)
  TEST_EQUAL(im_only->read(SpectrumIndex(1)).size(), 2)
  const std::unique_ptr<SpectrumCursor::Backend> full = reader.makeCursorBackend(SpectrumContent::Full);
  const MSSpectrum& a = full->read(SpectrumIndex(1));
  TEST_EQUAL(a.getFloatDataArrays().size(), 2)
  TEST_TRUE(a.containsIMData())
  // the peaks are the same under every content value
  TEST_TRUE(std::ranges::equal(p, a))

  // a filtered spectrum is returned empty, with its stored metadata, under every content value
  PeakFileOptions ms1;
  ms1.setMSLevels({1});
  const ImzMLImagingReader filtered(fixture_path, ms1);
  const std::unique_ptr<SpectrumCursor::Backend> filtered_backend = filtered.makeCursorBackend(SpectrumContent::Full);
  const MSSpectrum& f = filtered_backend->read(SpectrumIndex(0));
  TEST_EQUAL(f.empty(), true)
  TEST_EQUAL(f.getFloatDataArrays().size(), 0)
  TEST_TRUE(f.metaValueExists("filtered_by_load_option"))
  TEST_EQUAL(f.getMSLevel(), 2)
}
END_SECTION

START_SECTION(([EXTRA] getSpectrum with an index not below getNrSpectra() throws IndexOverflow))
{
  const ImzMLImagingReader reader(processed_path); // nine spectra
  TEST_EXCEPTION_WITH_MESSAGE(Exception::IndexOverflow, reader.getSpectrum(SpectrumIndex(9)), "the given index was too large: 9 (size = 9)")
  TEST_EXCEPTION_WITH_MESSAGE(Exception::IndexOverflow, reader.getSpectrum(SpectrumIndex(10)), "the given index was too large: 10 (size = 9)")
}
END_SECTION

START_SECTION(([EXTRA] parity with ImzMLFile::load))
{
  PeakFileOptions defaults;
  // continuous and processed files decode to the same peaks as the loader
  TEST_EQUAL(checkParity(continuous_path, defaults), 0)
  TEST_EQUAL(checkParity(processed_path, defaults), 0)
  TEST_EQUAL(checkParity(precursors_path, defaults), 0)
  TEST_EQUAL(checkParity(fixture_path, defaults), 0)

  // an MS-level filter; a spectrum for which the file names no MS level counts as level 1
  PeakFileOptions ms1;
  ms1.setMSLevels({1});
  TEST_EQUAL(checkParity(fixture_path, ms1), 1)
  PeakFileOptions ms2;
  ms2.setMSLevels({2});
  TEST_EQUAL(checkParity(continuous_path, ms2), 9)
  TEST_EQUAL(checkParity(precursors_path, ms2), 1)

  // a retention-time range on the scan start time: 10 s and 30 s are outside, a spectrum without a time is kept
  PeakFileOptions rt;
  rt.setRTRange(DRange<1>(11.0, 25.0));
  TEST_EQUAL(checkParity(fixture_path, rt), 2)

  // a precursor range, in target and in selected-ion mode
  PeakFileOptions target;
  target.setPrecursorMZRange(DRange<1>(DPosition<1>(450.0), DPosition<1>(600.0)));
  TEST_EQUAL(checkParity(precursors_path, target), 1)
  PeakFileOptions selected;
  selected.setPrecursorMZSelectedIon(true);
  selected.setPrecursorMZRange(DRange<1>(DPosition<1>(400.5), DPosition<1>(401.5)));
  TEST_EQUAL(checkParity(precursors_path, selected), 1)

  // a metadata-only option: the stored metadata with empty arrays
  PeakFileOptions metadata_only;
  metadata_only.setMetadataOnly(true);
  TEST_EQUAL(checkParity(continuous_path, metadata_only), 0)
  TEST_EQUAL(checkParity(fixture_path, metadata_only), 0)
  TEST_EQUAL(ImzMLImagingReader(fixture_path, metadata_only).getSpectrum(SpectrumIndex(1)).empty(), true)
  PeakFileOptions no_fill;
  no_fill.setFillData(false);
  TEST_EQUAL(checkParity(fixture_path, no_fill), 0)

  // the m/z, intensity and ion mobility ranges are not applied, as in the loader
  PeakFileOptions mz_range;
  mz_range.setMZRange(DRange<1>(120.0, 130.0));
  TEST_EQUAL(checkParity(fixture_path, mz_range), 0)
  TEST_EQUAL(ImzMLImagingReader(fixture_path, mz_range).getSpectrum(SpectrumIndex(1)).size(), 2)
}
END_SECTION

START_SECTION(([EXTRA] a filter that empties the first spectrum of a pixel gives the pixel to the second; the raster stays))
{
  const OnDiscMSImagingExperiment unfiltered(make_shared<const ImzMLImagingReader>(fixture_path));
  PeakFileOptions ms1;
  ms1.setMSLevels({1});
  const OnDiscMSImagingExperiment filtered(make_shared<const ImzMLImagingReader>(fixture_path, ms1));
  TEST_EQUAL(unfiltered.getGeometry().find(PixelCoord {0, 0})->value(), 0)
  TEST_EQUAL(filtered.getGeometry().find(PixelCoord {0, 0})->value(), 1)
  TEST_TRUE(unfiltered.getGeometry().getRasterStamp() == filtered.getGeometry().getRasterStamp())
  TEST_EQUAL(filtered.getGeometry().getWidth(), 3)
  TEST_EQUAL(filtered.getGeometry().getHeight(), 2)
  // a region made on the unfiltered open fits the filtered open
  const vector<SpectrumIndex> first {SpectrumIndex(0), SpectrumIndex(2)};
  const MSImagingRegion region = unfiltered.getGeometry().makeRegion(first);
  const vector<SpectrumIndex> selected = filtered.getSpectrumIndices(region);
  TEST_EQUAL(selected.size(), 2)
  TEST_EQUAL(selected[0].value(), 1)
  TEST_EQUAL(selected[1].value(), 2)
}
END_SECTION

START_SECTION(([EXTRA] with getSortSpectraByMZ a cursor returns peaks sorted by m/z))
{
  // a spectrum stored unsorted, with its ion mobility array in peak order
  MSSpectrum s;
  s.push_back(Peak1D(131.0, 1310.0f));
  s.push_back(Peak1D(121.0, 1210.0f));
  s.setMetaValue("coordinate_x", 1);
  s.setMetaValue("coordinate_y", 1);
  s.setMetaValue("coordinate_z", 1);
  MSSpectrum::FloatDataArray im;
  im.setName("mean inverse reduced ion mobility array");
  im.push_back(1.31f);
  im.push_back(1.21f);
  s.getFloatDataArrays().push_back(im);
  MSExperiment original;
  original.addSpectrum(s);
  original.setMetaValue("imzml:imaging_mode", "processed");
  ImzMLFile writer;
  PeakFileOptions unsorted_store;
  unsorted_store.setSortSpectraByMZ(false);
  writer.setOptions(unsorted_store);
  std::string tmp_imzml;
  NEW_TMP_FILE_EXT(tmp_imzml, ".imzML")
  writer.store(tmp_imzml, original);

  PeakFileOptions sort;
  sort.setSortSpectraByMZ(true);
  const OnDiscMSImagingExperiment disc(make_shared<const ImzMLImagingReader>(tmp_imzml, sort));
  SpectrumCursor cursor = disc.openCursor();
  const MSSpectrum& sorted = cursor.read(SpectrumIndex(0));
  TEST_TRUE(sorted.isSorted())
  TEST_REAL_SIMILAR(sorted[0].getMZ(), 121.0)
  TEST_REAL_SIMILAR(sorted[1].getMZ(), 131.0)
  TEST_EQUAL(sorted.getFloatDataArrays().size(), 1)
  TEST_REAL_SIMILAR(sorted.getFloatDataArrays()[0][0], 1.21) // the arrays move with the peaks
  TEST_REAL_SIMILAR(sorted.getFloatDataArrays()[0][1], 1.31)
  const IonImage image = extractIonImage(disc, PeakWindow::fromPpm(131.0, 10.0));
  TEST_REAL_SIMILAR(image.getData()[0], 1310.0)
  TEST_EQUAL(checkParity(tmp_imzml, sort), 0)

  // without the option the stored order is kept, as in the loader
  PeakFileOptions keep;
  keep.setSortSpectraByMZ(false);
  const MSSpectrum stored = ImzMLImagingReader(tmp_imzml, keep).getSpectrum(SpectrumIndex(0));
  TEST_REAL_SIMILAR(stored[0].getMZ(), 131.0)
  TEST_EQUAL(checkParity(tmp_imzml, keep), 0)
  std::remove(ibdPathFor_(tmp_imzml).c_str());
}
END_SECTION

START_SECTION(([EXTRA] ion images of the on-disc experiment equal those of the in-memory load))
{
  for (const std::string& path : {continuous_path, processed_path, fixture_path})
  {
    MSImagingExperiment mem;
    ImzMLFile().load(path, mem);
    const OnDiscMSImagingExperiment disc(make_shared<const ImzMLImagingReader>(path));
    // windows around the peaks of the first spectrum, and one wide window
    vector<PeakWindow> windows {PeakWindow {0.0, 1.0e6}};
    const MSSpectrum& first = mem.getMSExperiment()[0];
    for (Size i = 0; i < first.size(); i += std::max<Size>(1, first.size() / 5))
    {
      windows.push_back(PeakWindow::fromPpm(first[i].getMZ(), 1000.0));
    }
    const IonImageStack a = extractIonImages(disc, windows);
    const IonImageStack b = extractIonImages(mem, windows);
    TEST_EQUAL(a.size(), b.size())
    TEST_EQUAL(a.getWidth(), b.getWidth())
    TEST_EQUAL(a.getHeight(), b.getHeight())
    TEST_TRUE(std::ranges::equal(a.getData(), b.getData())) // bitwise: the same sums in the same order
    TEST_TRUE(std::ranges::equal(a.getMask(), b.getMask()))
    TEST_EQUAL(*std::max_element(a.getData().begin(), a.getData().end()) > 0.0, true)
  }
}
END_SECTION

START_SECTION(([EXTRA] an ion image of a window bounded in m/z and ion mobility on disc equals the in-memory one and the hand sum))
{
  // the fixture's mobility is mz / 100: the window keeps 1/K0 in [0.95, 1.55], so 160 (1.6) and 170 (1.7) are excluded
  // although m/z in [95, 175] alone includes them
  const vector<PeakWindow> windows {PeakWindow {95.0, 175.0, 0.95, 1.55}};
  MSImagingExperiment mem;
  ImzMLFile().load(fixture_path, mem);
  const OnDiscMSImagingExperiment disc(make_shared<const ImzMLImagingReader>(fixture_path));
  const IonImageStack a = extractIonImages(disc, windows);
  const IonImageStack b = extractIonImages(mem, windows);
  TEST_TRUE(std::ranges::equal(a.getData(), b.getData()))
  // 3 x 2 raster, row-major: (1,1) 1 + 2 (spectrum 0, the first of the two on this pixel keeps it), (2,1) 16, (3,1) none, (1,2) none, (2,2) 128 + 256, (3,2) 64
  const vector<double> expected {3.0, 16.0, 0.0, 0.0, 384.0, 64.0};
  TEST_EQUAL(a.getData().size(), expected.size())
  for (Size i = 0; i < expected.size(); ++i)
  {
    TEST_REAL_SIMILAR(a.getData()[i], expected[i])
  }
}
END_SECTION

START_SECTION(([EXTRA] several threads, each with its own cursor and file handle on one reader, return the spectra of a serial read))
{
  for (const std::string& path : {processed_path, fixture_path})
  {
    const OnDiscMSImagingExperiment exp(make_shared<const ImzMLImagingReader>(path));
    vector<MSSpectrum> serial;
    for (auto [k, s] : exp.spectra()) serial.push_back(s);

    constexpr Size n_threads = 8, n_rounds = 50;
    vector<vector<MSSpectrum>> results(n_threads);
    vector<int> failed(n_threads, 0);
    vector<std::thread> threads;
    for (Size t = 0; t < n_threads; ++t)
    {
      threads.emplace_back([&exp, &results, &failed, t]() {
        try
        {
          SpectrumCursor cursor = exp.openCursor();
          const Size n = exp.getNrSpectra();
          for (Size r = 0; r < n_rounds; ++r)
          {
            for (Size j = 0; j < n; ++j)
            {
              const MSSpectrum& s = cursor.read(SpectrumIndex((j + t) % n)); // each thread starts at another spectrum
              if (r == 0) results[t].push_back(s);
              else if (! (s == results[t][j])) failed[t] = 1;
            }
          }
        }
        catch (...)
        {
          failed[t] = 1;
        }
      });
    }
    for (std::thread& th : threads) th.join();
    for (Size t = 0; t < n_threads; ++t)
    {
      TEST_EQUAL(failed[t], 0)
      TEST_EQUAL(results[t].size(), serial.size())
      for (Size j = 0; j < std::min(results[t].size(), serial.size()); ++j)
      {
        TEST_TRUE(results[t][j] == serial[(j + t) % serial.size()])
      }
    }

    // window sums on several threads at once equal a serial sum
    const vector<SpectrumIndex> spectra = allIndices_(exp.getNrSpectra());
    vector<Size> rows(spectra.size());
    for (Size i = 0; i < rows.size(); ++i) rows[i] = i;
    const vector<PeakWindow> windows {PeakWindow {0.0, 1.0e6}, PeakWindow {100.0, 160.0}};
    vector<double> expected(windows.size() * rows.size());
    exp.sumWindows(spectra, rows, windows, expected);
    vector<vector<double>> sums(n_threads, vector<double>(expected.size()));
    vector<std::thread> summers;
    for (Size t = 0; t < n_threads; ++t)
    {
      summers.emplace_back([&, t]() {
        try
        {
          exp.sumWindows(spectra, rows, windows, sums[t]);
        }
        catch (...)
        {
          failed[t] = 1;
        }
      });
    }
    for (std::thread& th : summers) th.join();
    for (Size t = 0; t < n_threads; ++t)
    {
      TEST_EQUAL(failed[t], 0)
      TEST_TRUE(sums[t] == expected)
    }
  }

  // all threads read the same spectrum at the same moment: a start gate before each read, on spectra of
  // 50,000 peaks with an ion mobility array and a custom array (a read takes about 0.25 ms in a Release build), so
  // that the reads overlap in time
  {
    std::string large;
    NEW_TMP_FILE_EXT(large, ".imzML")
    {
      MSExperiment spectra;
      for (Int i = 0; i < 6; ++i)
      {
        vector<pair<double, float>> peaks;
        for (Size p = 0; p < 50000; ++p) peaks.emplace_back(100.0 + 0.01 * p, static_cast<float>(p % 1000 + i));
        spectra.addSpectrum(makePixelSpectrum_(1 + i % 3, 1 + i / 3, 1, peaks));
      }
      spectra.setMetaValue("imzml:imaging_mode", "processed");
      ImzMLFile().store(large, spectra);
    }
    const OnDiscMSImagingExperiment exp(make_shared<const ImzMLImagingReader>(large));
    vector<MSSpectrum> serial;
    for (auto [k, s] : exp.spectra()) serial.push_back(s);
    TEST_EQUAL(serial[0].size(), 50000)

    constexpr Size n_threads = 8, n_rounds = 3;
    // a start gate that opens when all threads have arrived; it is used once per read
    std::mutex mutex;
    std::condition_variable opened;
    Size arrived = 0, generation = 0;
    auto gate = [&]() {
      std::unique_lock<std::mutex> lock(mutex);
      const Size g = generation;
      if (++arrived == n_threads)
      {
        arrived = 0;
        ++generation;
        opened.notify_all();
      }
      else
      {
        opened.wait(lock, [&] { return generation != g; });
      }
    };
    vector<int> failed(n_threads, 0);
    vector<std::thread> threads;
    for (Size t = 0; t < n_threads; ++t)
    {
      threads.emplace_back([&, t]() {
        std::optional<SpectrumCursor> cursor;
        try
        {
          cursor.emplace(exp.openCursor());
        }
        catch (...)
        {
          failed[t] = 1;
        }
        // a thread that failed still passes every gate, so that the others are not blocked
        for (Size r = 0; r < n_rounds; ++r)
        {
          for (Size k = 0; k < serial.size(); ++k)
          {
            gate();
            if (! cursor) continue;
            try
            {
              if (! (cursor->read(SpectrumIndex(k)) == serial[k])) failed[t] = 1;
            }
            catch (...)
            {
              failed[t] = 1;
            }
          }
        }
      });
    }
    for (std::thread& th : threads) th.join();
    for (Size t = 0; t < n_threads; ++t)
    {
      TEST_EQUAL(failed[t], 0)
    }
    std::remove(ibdPathFor_(large).c_str());
  }
}
END_SECTION

std::remove(ibdPathFor_(fixture_path).c_str());

/////////////////////////////////////////////////////////////
END_TEST
