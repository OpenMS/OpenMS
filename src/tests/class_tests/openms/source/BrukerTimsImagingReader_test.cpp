// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

#include <OpenMS/config.h>

#ifdef WITH_OPENTIMS

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/FORMAT/BrukerTimsImagingReader.h>
///////////////////////////

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/FORMAT/BrukerTimsImagingFile.h>
#include <OpenMS/FORMAT/ZipArchiveFile.h>
#include <OpenMS/IMAGING/IonImage.h>
#include <OpenMS/IMAGING/IonImageExtraction.h>
#include <OpenMS/IMAGING/IonImageStack.h>
#include <OpenMS/IMAGING/MSImagingExperiment.h>
#include <OpenMS/IMAGING/OnDiscMSImagingExperiment.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <OpenMS/SYSTEM/TempFiles.h>

#include "BrukerTimsTestData.h"

#include <algorithm>
#include <condition_variable>
#include <filesystem>
#include <fstream>
#include <functional>
#include <memory>
#include <mutex>
#include <optional>
#include <sstream>
#include <thread>
#include <vector>

using namespace OpenMS;
using namespace std;
using namespace BrukerTimsTestData;

namespace
{
  // The warnings that @p call logs
  std::string warningsOf_(const std::function<void()>& call)
  {
    std::ostringstream warnings;
    OPENMS_LOG_WARN.insert(warnings);
    try
    {
      call();
    }
    catch (...)
    {
      OPENMS_LOG_WARN.flush();
      OPENMS_LOG_WARN.remove(warnings);
      throw;
    }
    OPENMS_LOG_WARN.flush();
    OPENMS_LOG_WARN.remove(warnings);
    return warnings.str();
  }

  // Number of occurrences of @p text in @p s
  Size countOf_(const std::string& s, const std::string& text)
  {
    Size n = 0;
    for (Size pos = s.find(text); pos != std::string::npos; pos = s.find(text, pos + text.size())) ++n;
    return n;
  }

  // The .d directory @p d zipped as '<d>.zip' (the .d directory inside it as 'run.d')
  std::string zipped_(const std::string& d)
  {
    const std::string dir = d + "_zip";
    File::makeDir(dir);
    std::filesystem::copy(to_path(d), to_path(dir + "/run.d"), std::filesystem::copy_options::recursive);
    const std::string archive = d + ".zip";
    ZipArchiveFile::zipDirectory(dir, archive);
    return archive;
  }

  // Runs whose frames have many peaks, so that the reads of several threads overlap in time: six frames of
  // @p n_peaks peaks on a raster of 2 x 3 pixels. TDF: the peaks on 1000 scans, two peaks per TOF index.
  std::string makeLargeTdf_(const std::string& d, uint32_t n_peaks)
  {
    std::map<uint32_t, std::vector<SyntheticPeak>> peaks;
    for (uint32_t frame = 1; frame <= 6; ++frame)
    {
      std::vector<SyntheticPeak>& p = peaks[frame];
      for (uint32_t i = 0; i < n_peaks; ++i)
      {
        const uint32_t scan = i % 1000, k = i / 1000;
        p.push_back({scan, 20000 + 7 * k + (scan % 2), 1 + (i * 7 + frame) % 1000});
      }
      std::sort(p.begin(), p.end(), [](const SyntheticPeak& a, const SyntheticPeak& b) { return a.scan < b.scan || (a.scan == b.scan && a.tof < b.tof); });
    }
    makeSyntheticTdf(d, {{1, 0, '+', 0}, {2, 0, '+', 0}, {3, 0, '+', 0}, {4, 0, '+', 0}, {5, 0, '+', 0}, {6, 0, '+', 0}}, peaks);
    addMaldiImaging(d, {1, 2, 3, 4, 5, 6});
    return d;
  }

  std::vector<double> large_tsf_index_; // the TOF indices of makeLargeTsf_()

  std::string makeLargeTsf_(const std::string& d, uint32_t n_peaks)
  {
    large_tsf_index_.clear();
    for (uint32_t i = 0; i < n_peaks; ++i) large_tsf_index_.push_back(80000.0 + 10.0 * i);
    std::vector<FakeTsfFrame> frames;
    for (int frame = 0; frame < 6; ++frame)
    {
      FakeTsfFrame f;
      f.time = 1.0 + frame;
      for (uint32_t i = 0; i < n_peaks; ++i)
      {
        f.peaks.push_back(static_cast<int>(i));
        f.intensities.push_back(static_cast<float>(1 + (i * 7 + frame) % 1000));
      }
      f.spot = "R00X" + std::to_string(frame % 2) + "Y" + std::to_string(frame / 2);
      frames.push_back(f);
    }
    return writeFakeTsf(d, frames, "Imaging", "3", large_tsf_index_.data());
  }

  vector<SpectrumIndex> allIndices_(Size n)
  {
    vector<SpectrumIndex> v;
    for (Size i = 0; i < n; ++i) v.push_back(SpectrumIndex(i));
    return v;
  }

  // Restores the working directory when it is destroyed, also by an exception
  struct RestoreWorkingDirectory
  {
    std::filesystem::path dir;
    ~RestoreWorkingDirectory()
    {
      std::error_code ec;
      std::filesystem::current_path(dir, ec);
    }
  };
} // namespace

START_TEST(BrukerTimsImagingReader, "$Id$")

/////////////////////////////////////////////////////////////

// with a Bruker SDK, the calibration would come from the SDK, which the loader and the reader then share
const ScopedEnvironmentVariable no_sdk("OPENMS_BRUKER_SDK_PATH");
TempDir tmp;
// the generated imaging runs (BrukerTimsTestData.h): six frames each, frame 2 without peaks
const std::string tdf = makeTdfImagingRun(tmp.getPath() + "/tdf.d");
const std::string tsf = makeTsfImagingRun(tmp.getPath() + "/tsf.d");

// Parity of the reader with BrukerTimsImagingFile::load under @p config: spectra (peaks, data arrays, native ID, MS level,
// RT, all meta values), coordinate records, every geometry field, the settings. Returns the number of filtered spectra.
auto checkParity = [](const std::string& path, const BrukerTimsImagingFile::Config& config) -> Size
{
  MSImagingExperiment mem;
  BrukerTimsImagingFile().load(path, mem, config);
  const OnDiscMSImagingExperiment disc(make_shared<const BrukerTimsImagingReader>(path, config));

  TEST_EQUAL(disc.getNrSpectra(), mem.getNrSpectra())
  const Size n = std::min(disc.getNrSpectra(), mem.getNrSpectra());
  Size n_filtered = 0;
  SpectrumCursor cursor = disc.openCursor();
  for (Size i = 0; i < n; ++i)
  {
    const MSSpectrum& d = cursor.read(SpectrumIndex(i));
    const MSSpectrum& m = mem.getMSExperiment()[i];
    TEST_TRUE(d == m) // peaks, data arrays with their metadata, native ID, MS level, RT, polarity, precursors, meta values
    TEST_EQUAL(d.getNativeID(), m.getNativeID())
    TEST_EQUAL(d.getMSLevel(), m.getMSLevel())
    TEST_REAL_SIMILAR(d.getRT(), m.getRT())
    TEST_EQUAL(d.size(), m.size())
    TEST_EQUAL(d.getFloatDataArrays().size(), m.getFloatDataArrays().size())
    TEST_EQUAL(d.getMetaValue("maldi_spot_id").toString(), m.getMetaValue("maldi_spot_id").toString())
    TEST_TRUE(d.getIMPeakType() == m.getIMPeakType())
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

  // the settings, with the calibration meta values (bruker_mz_calibration, bruker_im_calibration)
  TEST_TRUE(disc.getExperimentalSettings() == mem.getExperimentalSettings())
  TEST_EQUAL(disc.getExperimentalSettings().getMetaValue("bruker_mz_calibration").toString(),
             mem.getExperimentalSettings().getMetaValue("bruker_mz_calibration").toString())
  TEST_EQUAL(disc.getExperimentalSettings().getMetaValue("bruker_im_calibration").toString(),
             mem.getExperimentalSettings().getMetaValue("bruker_im_calibration").toString())
  return n_filtered;
};

START_SECTION((explicit BrukerTimsImagingReader(const std::string& path, const BrukerTimsImagingFile::Config& config = BrukerTimsImagingFile::Config())))
{
  const BrukerTimsImagingReader tdf_reader(tdf);
  TEST_EQUAL(tdf_reader.getNrSpectra(), 6)
  const BrukerTimsImagingReader tsf_reader(tsf);
  TEST_EQUAL(tsf_reader.getNrSpectra(), 6)

  // a missing path
  TEST_EXCEPTION(Exception::FileNotReadable, BrukerTimsImagingReader(tmp.getPath() + "/missing.d"))
  // data that is not marked as MALDI imaging, unless strict_imaging_only is off
  const std::string not_imaging = writeFakeTsf(tmp.getPath() + "/not_imaging.d", {{1.0, 0, {0}, {1.0f}}});
  TEST_EXCEPTION(Exception::InvalidValue, BrukerTimsImagingReader {not_imaging})
  BrukerTimsImagingFile::Config lenient;
  lenient.strict_imaging_only = false;
  TEST_EXCEPTION(Exception::ParseError, (BrukerTimsImagingReader {not_imaging, lenient})) // no MaldiFrameInfo table
  // a file that is not Bruker data
  const std::string mzml = OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML");
  TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidValue, BrukerTimsImagingReader {mzml}, "the value '" + mzml
    + "' was used but is not valid; No analysis.tdf or analysis.tsf in the path, so it is not Bruker timsTOF data")
  // an archive that holds only a text file: the ParseError of BrukerTimsImagingFile::load
  const std::string text_only = tmp.getPath() + "/text_only.d";
  File::makeDir(text_only);
  std::ofstream(to_path(text_only + "/readme.txt")) << "not Bruker data\n";
  const std::string text_zip = zipped_(text_only);
  MSImagingExperiment text_exp;
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, BrukerTimsImagingFile().load(text_zip, text_exp),
    "ZIP archive does not contain a .d directory with analysis.tdf or analysis.tsf in: " + text_zip)
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, BrukerTimsImagingReader {text_zip},
    "ZIP archive does not contain a .d directory with analysis.tdf or analysis.tsf in: " + text_zip)
  // a truncated archive: the ParseError of BrukerTimsImagingFile::load
  const std::string truncated_zip = zipped_(makeTdfImagingRun(tmp.getPath() + "/truncated.d"));
  std::filesystem::resize_file(to_path(truncated_zip), std::filesystem::file_size(to_path(truncated_zip)) / 2);
  MSImagingExperiment truncated_exp;
  TEST_EXCEPTION(Exception::ParseError, BrukerTimsImagingFile().load(truncated_zip, truncated_exp))
  TEST_EXCEPTION(Exception::ParseError, BrukerTimsImagingReader {truncated_zip})
  // a TDF run without analysis.tdf_bin: the message names the missing file
  const std::string no_bin = makeTdfImagingRun(tmp.getPath() + "/no_bin.d");
  std::filesystem::remove(to_path(no_bin + "/analysis.tdf_bin"));
  std::string message;
  try
  {
    BrukerTimsImagingReader reader(no_bin);
  }
  catch (const Exception::FileNotReadable& e)
  {
    message = e.what();
  }
  TEST_EQUAL(message.find("no_bin.d/analysis.tdf_bin (opentims") != std::string::npos, true)
  // archives: the exception of BrukerTimsImagingFile::load, from the checks before the opening of the data
  MSImagingExperiment zip_exp;
  // a run that is not MALDI imaging, with an ion-mobility range, which TSF data rejects when it is opened
  BrukerTimsImagingFile::Config tsf_im;
  tsf_im.inner_config.im_min = 0.5;
  tsf_im.inner_config.im_max = 1.5;
  const std::string not_imaging_zip = zipped_(not_imaging);
  TEST_EXCEPTION(Exception::InvalidValue, BrukerTimsImagingFile().load(not_imaging_zip, zip_exp, tsf_im))
  TEST_EXCEPTION(Exception::InvalidValue, (BrukerTimsImagingReader {not_imaging_zip, tsf_im}))
  // a run that is not MALDI imaging is rejected before the archive is unpacked: an entry that cannot be extracted (a changed
  // byte of the stored analysis.tsf_bin, so that its checksum is wrong) is only reported when strict_imaging_only is off
  const std::string broken_bin = writeFakeTsf(tmp.getPath() + "/broken_bin.d", {{1.0, 0, {0}, {1.0f}}});
  std::ofstream(to_path(broken_bin + "/analysis.tsf_bin"), std::ios::trunc) << "the frame data";
  const std::string broken_bin_zip = zipped_(broken_bin);
  std::ostringstream zip_bytes;
  zip_bytes << std::ifstream(to_path(broken_bin_zip), std::ios::binary).rdbuf();
  const Size bin_pos = zip_bytes.str().find("the frame data");
  ABORT_IF(bin_pos == std::string::npos)
  std::fstream(to_path(broken_bin_zip), std::ios::binary | std::ios::in | std::ios::out).seekp(bin_pos).put('T');
  TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidValue, (BrukerTimsImagingReader {broken_bin_zip, lenient}),
    "the value 'run.d/analysis.tsf_bin' was used but is not valid; Failed to read zip entry")
  TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidValue, BrukerTimsImagingReader {broken_bin_zip},
    "the value '" + broken_bin_zip + "' was used but is not valid; Not a MALDI imaging dataset (MaldiApplicationType != 'Imaging')")
  // the same with an analysis.tsf that SQLite cannot read: also rejected before the archive is unpacked, as load() rejects it
  const std::string broken_db = tmp.getPath() + "/broken_db.d";
  std::filesystem::copy(to_path(broken_bin), to_path(broken_db), std::filesystem::copy_options::recursive);
  std::ofstream(to_path(broken_db + "/analysis.tsf"), std::ios::trunc) << "not a database\n";
  const std::string broken_db_zip = zipped_(broken_db);
  std::ostringstream db_zip_bytes;
  db_zip_bytes << std::ifstream(to_path(broken_db_zip), std::ios::binary).rdbuf();
  const Size db_bin_pos = db_zip_bytes.str().find("the frame data");
  ABORT_IF(db_bin_pos == std::string::npos)
  std::fstream(to_path(broken_db_zip), std::ios::binary | std::ios::in | std::ios::out).seekp(db_bin_pos).put('T');
  TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidValue, (BrukerTimsImagingReader {broken_db_zip, lenient}),
    "the value 'run.d/analysis.tsf_bin' was used but is not valid; Failed to read zip entry")
  TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidValue, BrukerTimsImagingReader {broken_db_zip},
    "the value '" + broken_db_zip + "' was used but is not valid; Not a MALDI imaging dataset (MaldiApplicationType != 'Imaging')")
  // an analysis.tdf that is not a SQLite file
  const std::string not_sqlite = makeTdfImagingRun(tmp.getPath() + "/not_sqlite.d");
  std::ofstream(to_path(not_sqlite + "/analysis.tdf"), std::ios::trunc) << "not a database\n";
  const std::string not_sqlite_zip = zipped_(not_sqlite);
  TEST_EXCEPTION(Exception::InvalidValue, BrukerTimsImagingFile().load(not_sqlite_zip, zip_exp))
  TEST_EXCEPTION(Exception::InvalidValue, BrukerTimsImagingReader {not_sqlite_zip})
  // only analysis.tdf_bin, with either value of strict_imaging_only
  const std::string only_bin = makeTdfImagingRun(tmp.getPath() + "/only_bin.d");
  std::filesystem::remove(to_path(only_bin + "/analysis.tdf"));
  const std::string only_bin_zip = zipped_(only_bin);
  for (const bool strict : {true, false})
  {
    BrukerTimsImagingFile::Config only_bin_config;
    only_bin_config.strict_imaging_only = strict;
    const std::string no_database = "ZIP archive does not contain a .d directory with analysis.tdf or analysis.tsf in: " + only_bin_zip;
    TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, BrukerTimsImagingFile().load(only_bin_zip, zip_exp, only_bin_config), no_database)
    TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, (BrukerTimsImagingReader {only_bin_zip, only_bin_config}), no_database)
  }
}
END_SECTION

START_SECTION((Size getNrSpectra() const))
{
  // one spectrum per frame, filtered frames included
  BrukerTimsImagingFile::Config one_frame;
  one_frame.inner_config.frame_id_min = 3;
  one_frame.inner_config.frame_id_max = 3;
  TEST_EQUAL(BrukerTimsImagingReader(tdf, one_frame).getNrSpectra(), 6)
  TEST_EQUAL(BrukerTimsImagingReader(tsf, one_frame).getNrSpectra(), 6)
}
END_SECTION

START_SECTION((std::vector<CoordinateRecord> getCoordinates() const))
{
  for (const std::string& path : {tdf, tsf})
  {
    const vector<CoordinateRecord> records = BrukerTimsImagingReader(path).getCoordinates();
    TEST_EQUAL(records.size(), 6)
    for (Size i = 0; i < records.size(); ++i)
    {
      TEST_EQUAL(records[i].spectrum_index.value(), i)
      TEST_EQUAL(records[i].coord.x, static_cast<Int>(i % 2))
      TEST_EQUAL(records[i].coord.y, static_cast<Int>(i / 2))
      TEST_EQUAL(records[i].coord.z, 0) // no ZIndexPos column
      TEST_EQUAL(records[i].filtered, false)
    }
  }
}
END_SECTION

START_SECTION((PixelSize getPixelSize() const))
{
  const PixelSize tdf_size = BrukerTimsImagingReader(tdf).getPixelSize();
  TEST_REAL_SIMILAR(tdf_size.x, 20.0)
  TEST_REAL_SIMILAR(tdf_size.y, 20.0)
  TEST_EQUAL(tdf_size.unit, "micrometer")
  const PixelSize tsf_size = BrukerTimsImagingReader(tsf).getPixelSize(); // no spot size in GlobalMetadata
  TEST_REAL_SIMILAR(tsf_size.x, -1.0)
  TEST_EQUAL(tsf_size.unit, "unknown")
}
END_SECTION

START_SECTION((const ExperimentalSettings& getExperimentalSettings() const))
{
  const BrukerTimsImagingReader tdf_reader(tdf);
  TEST_EQUAL(tdf_reader.getExperimentalSettings().getSourceFiles().size(), 1)
  TEST_EQUAL(tdf_reader.getExperimentalSettings().metaValueExists("bruker_mz_calibration"), true)
  TEST_EQUAL(tdf_reader.getExperimentalSettings().metaValueExists("bruker_im_calibration"), true)
  const BrukerTimsImagingReader tsf_reader(tsf);
  TEST_EQUAL(tsf_reader.getExperimentalSettings().getInstrument().getVendor(), "Bruker")
  TEST_EQUAL(tsf_reader.getExperimentalSettings().metaValueExists("bruker_mz_calibration"), true)
  TEST_EQUAL(tsf_reader.getExperimentalSettings().metaValueExists("bruker_im_calibration"), false) // no ion mobility
}
END_SECTION

START_SECTION((std::unique_ptr<SpectrumCursor::Backend> makeCursorBackend(SpectrumContent content) const))
{
  // TDF: the 1/K0 array for a content value with the IonMobility bit, none otherwise; the same peaks and the IM peak type
  // IM_PROFILE under every value
  const BrukerTimsImagingReader reader(tdf);
  std::unique_ptr<SpectrumCursor::Backend> peaks = reader.makeCursorBackend(SpectrumContent::Peaks);
  std::unique_ptr<SpectrumCursor::Backend> mobility = reader.makeCursorBackend(SpectrumContent::Peaks | SpectrumContent::IonMobility);
  std::unique_ptr<SpectrumCursor::Backend> full = reader.makeCursorBackend(SpectrumContent::Full);
  for (Size i = 0; i < reader.getNrSpectra(); ++i)
  {
    const MSSpectrum p = peaks->read(SpectrumIndex(i));
    const MSSpectrum m = mobility->read(SpectrumIndex(i));
    const MSSpectrum& f = full->read(SpectrumIndex(i));
    TEST_TRUE(m == f)
    TEST_EQUAL(p.getFloatDataArrays().empty(), true)
    TEST_EQUAL(f.containsIMData(), !f.empty())
    TEST_EQUAL(p.size(), f.size())
    TEST_TRUE(std::equal(p.begin(), p.end(), f.begin(), f.end()))
    TEST_TRUE(p.getIMPeakType() == f.getIMPeakType())
  }

  // TSF: no ion mobility under any content value
  const BrukerTimsImagingReader tsf_reader(tsf);
  std::unique_ptr<SpectrumCursor::Backend> tsf_full = tsf_reader.makeCursorBackend(SpectrumContent::Full);
  std::unique_ptr<SpectrumCursor::Backend> tsf_peaks = tsf_reader.makeCursorBackend(SpectrumContent::Peaks);
  for (Size i = 0; i < tsf_reader.getNrSpectra(); ++i)
  {
    const MSSpectrum f = tsf_full->read(SpectrumIndex(i));
    TEST_EQUAL(f.getFloatDataArrays().empty(), true)
    TEST_TRUE(tsf_peaks->read(SpectrumIndex(i)) == f)
  }
}
END_SECTION

START_SECTION(([EXTRA] parity with BrukerTimsImagingFile::load, also for a frame without peaks))
{
  TEST_EQUAL(checkParity(tdf, BrukerTimsImagingFile::Config()), 0)
  TEST_EQUAL(checkParity(tsf, BrukerTimsImagingFile::Config()), 0)

  // the frame without peaks (frame 2) carries polarity and spot name; frame 5 of the TDF run has negative polarity,
  // frame 4 of the TSF run is an MS/MS frame with a precursor
  const OnDiscMSImagingExperiment tdf_disc(make_shared<const BrukerTimsImagingReader>(tdf));
  const MSSpectrum empty = tdf_disc.getSpectrum(SpectrumIndex(1));
  TEST_EQUAL(empty.empty(), true)
  TEST_TRUE(empty.getInstrumentSettings().getPolarity() == IonSource::Polarity::POSITIVE)
  TEST_EQUAL(empty.getMetaValue("maldi_spot_id").toString(), "R00X1Y0")
  TEST_EQUAL(empty.metaValueExists("filtered_by_load_option"), false)
  TEST_TRUE(tdf_disc.getSpectrum(SpectrumIndex(4)).getInstrumentSettings().getPolarity() == IonSource::Polarity::NEGATIVE)
  const OnDiscMSImagingExperiment tsf_disc(make_shared<const BrukerTimsImagingReader>(tsf));
  const MSSpectrum tsf_empty = tsf_disc.getSpectrum(SpectrumIndex(1));
  TEST_EQUAL(tsf_empty.empty(), true)
  TEST_TRUE(tsf_empty.getInstrumentSettings().getPolarity() == IonSource::Polarity::POSITIVE)
  TEST_EQUAL(tsf_empty.getMetaValue("maldi_spot_id").toString(), "R00X1Y0")
  const MSSpectrum msms = tsf_disc.getSpectrum(SpectrumIndex(3));
  TEST_EQUAL(msms.getMSLevel(), 2)
  TEST_EQUAL(msms.getPrecursors().size(), 1)
  TEST_REAL_SIMILAR(msms.getMetaValue("scan_start_time"), 5.0)
  TEST_REAL_SIMILAR(msms.getRT(), -1.0)
}
END_SECTION

START_SECTION(([EXTRA] parity with BrukerTimsImagingFile::load when m/z does not grow with the TOF index))
{
  // an MzCalibration row whose m/z falls up to TOF index 30000 and rises after it (sqrt(m/z) = (0.25 * TOF - 7500) / 1000):
  // frame 1 (TOF 20000, 30000, 25000, 40000 on scans 100, 100, 400, 700) gets m/z 6.25, 0, 1.5625, 6.25
  const std::string d = makeTdfImagingRun(tmp.getPath() + "/step.d");
  {
    SqliteConnector conn(d + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE);
    conn.executeStatement("CREATE TABLE MzCalibration (Id INTEGER PRIMARY KEY, ModelType INTEGER, DigitizerTimebase REAL, "
                          "DigitizerDelay REAL, T1 REAL, T2 REAL, dC1 REAL, dC2 REAL, C0 REAL, C1 REAL, C2 REAL, C3 REAL, C4 REAL); "
                          "INSERT INTO MzCalibration VALUES (1, 1, 0.25, 0.0, 25.0, 25.0, 0.0, 0.0, 7500.0, 1000000.0, 0.0, 0.0, 0.0); "
                          "ALTER TABLE Frames ADD COLUMN MzCalibration INTEGER; ALTER TABLE Frames ADD COLUMN T1 REAL; "
                          "ALTER TABLE Frames ADD COLUMN T2 REAL; UPDATE Frames SET MzCalibration = 1, T1 = 25.0, T2 = 25.0;");
  }
  TEST_EQUAL(checkParity(d, BrukerTimsImagingFile::Config()), 0)

  const OnDiscMSImagingExperiment disc(make_shared<const BrukerTimsImagingReader>(d));
  const MSSpectrum frame1 = disc.getSpectrum(SpectrumIndex(0));
  TEST_EQUAL(frame1.isSorted(), true)
  TEST_EQUAL(frame1.size(), 4)
  ABORT_IF(frame1.size() != 4)
  TEST_REAL_SIMILAR(frame1[0].getMZ(), 0.0)
  TEST_EQUAL(frame1[0].getIntensity(), 20)
  TEST_EQUAL(frame1[1].getIntensity(), 30)
  // the 1/K0 follow the peaks: intensity 10 and 20 on scan 100, 30 on scan 400, 40 on scan 700
  const auto& im = frame1.getFloatDataArrays()[frame1.getIMData().first];
  std::map<int, float> im_of;
  for (Size i = 0; i < frame1.size(); ++i) im_of[int(frame1[i].getIntensity())] = im[i];
  TEST_EQUAL(im_of[10], im_of[20])
  TEST_EQUAL(im_of[20] > im_of[30], true)
  TEST_EQUAL(im_of[30] > im_of[40], true)
}
END_SECTION

START_SECTION(([EXTRA] a retention-time range on TSF data whose frame times are not in frame-id order selects the frames the loader selects))
{
  // frame 1 to 6 at 3, 1, 2, 5, 4, 6 s: [2, 4] s holds frames 1, 3 and 5. Their frame ids span 1 to 5, so frames 2
  // and 4 are inside the frame-id range of the retention-time range and are left out by their own time.
  BrukerTimsImagingFile::Config rt;
  rt.inner_config.rt_min_sec = 2.0;
  rt.inner_config.rt_max_sec = 4.0;
  TEST_EQUAL(checkParity(tsf, rt), 3)
  const BrukerTimsImagingReader reader(tsf, rt);
  const vector<CoordinateRecord> records = reader.getCoordinates();
  const bool expected_filtered[6] = {false, true, false, true, false, true};
  for (Size i = 0; i < records.size(); ++i)
  {
    TEST_EQUAL(records[i].filtered, expected_filtered[i])
  }
  // on TDF data, whose frame times follow the frame ids, too
  BrukerTimsImagingFile::Config tdf_rt;
  tdf_rt.inner_config.rt_min_sec = 2.5;
  tdf_rt.inner_config.rt_max_sec = 4.5;
  TEST_EQUAL(checkParity(tdf, tdf_rt), 4)
}
END_SECTION

START_SECTION(([EXTRA] a frame range keeps the excluded frames empty, flags their records and leaves the raster unchanged))
{
  BrukerTimsImagingFile::Config range;
  range.inner_config.frame_id_min = 2;
  range.inner_config.frame_id_max = 4;
  for (const std::string& path : {tdf, tsf})
  {
    TEST_EQUAL(checkParity(path, range), 3)
    const OnDiscMSImagingExperiment all(make_shared<const BrukerTimsImagingReader>(path));
    const OnDiscMSImagingExperiment disc(make_shared<const BrukerTimsImagingReader>(path, range));
    TEST_TRUE(disc.getGeometry().getRasterStamp() == all.getGeometry().getRasterStamp())
    TEST_EQUAL(disc.getGeometry().getNumberOfPixels(), 3)
    const vector<CoordinateRecord> records = disc.getCoordinates();
    TEST_EQUAL(records.size(), 6)
    for (Size i = 0; i < disc.getNrSpectra(); ++i)
    {
      const bool excluded = i == 0 || i > 3;
      const MSSpectrum s = disc.getSpectrum(SpectrumIndex(i));
      TEST_EQUAL(records[i].filtered, excluded)
      TEST_EQUAL(s.metaValueExists("filtered_by_load_option"), excluded)
      if (!excluded) continue;
      // native ID, MS level, CENTROID, RT -1, scan_start_time, the coordinate keys; no peaks, arrays, polarity or spot name
      TEST_EQUAL(s.empty(), true)
      TEST_EQUAL(s.getFloatDataArrays().empty(), true)
      TEST_EQUAL(s.getNativeID(), "frame=" + StringUtils::toStr(i + 1))
      TEST_TRUE(s.getType() == SpectrumSettings::SpectrumType::CENTROID)
      TEST_REAL_SIMILAR(s.getRT(), -1.0)
      TEST_EQUAL(s.metaValueExists("scan_start_time"), true)
      TEST_EQUAL(s.metaValueExists("coordinate_x"), true)
      TEST_EQUAL(s.metaValueExists("maldi_spot_id"), false)
      TEST_TRUE(s.getInstrumentSettings().getPolarity() == IonSource::Polarity::POLNULL)
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] the options: rejected ones throw when not at their default, the others do not))
{
  // rejected (class description), each set alone
  vector<pair<std::string, std::function<void(BrukerTimsFile::Config&)>>> rejected = {
    {"calibrate", [](BrukerTimsFile::Config& c) { c.calibrate = true; }},
    {"calibration_tolerance", [](BrukerTimsFile::Config& c) { c.calibration_tolerance = 0.2; }},
    {"rt_selects_spectra", [](BrukerTimsFile::Config& c) { c.rt_selects_spectra = true; }},
    {"ms1_centroid_algo", [](BrukerTimsFile::Config& c) { c.ms1_centroid_algo = BrukerTimsFile::Config::CentroidAlgo::HILL_BASED; }},
    {"ms2_centroid_algo", [](BrukerTimsFile::Config& c) { c.ms2_centroid_algo = BrukerTimsFile::Config::CentroidAlgo::HILL_BASED; }},
    {"ms1_centroid_mz_ppm", [](BrukerTimsFile::Config& c) { c.ms1_centroid_mz_ppm = 5.0f; }},
    {"ms1_centroid_im_pct", [](BrukerTimsFile::Config& c) { c.ms1_centroid_im_pct = 3.0f; }},
    {"ms1_centroid_max_peaks", [](BrukerTimsFile::Config& c) { c.ms1_centroid_max_peaks = 10; }},
    {"ms2_centroid_mz_ppm", [](BrukerTimsFile::Config& c) { c.ms2_centroid_mz_ppm = 5.0f; }},
    {"centroid_valley_factor", [](BrukerTimsFile::Config& c) { c.centroid_valley_factor = 2.0; }},
    {"ms1_centroid_min_hill_length", [](BrukerTimsFile::Config& c) { c.ms1_centroid_min_hill_length = 3; }},
    {"ms2_centroid_min_hill_length", [](BrukerTimsFile::Config& c) { c.ms2_centroid_min_hill_length = 3; }},
    {"centroid_max_scan_gap", [](BrukerTimsFile::Config& c) { c.centroid_max_scan_gap = 1; }},
    {"dia_ms2_centroid", [](BrukerTimsFile::Config& c) { c.dia_ms2_centroid = true; }},
    {"expose_hill_bounds", [](BrukerTimsFile::Config& c) { c.expose_hill_bounds = true; }},
    {"isotopic_prefilter", [](BrukerTimsFile::Config& c) { c.isotopic_prefilter = true; }},
    {"isotopic_prefilter_tol_ppm", [](BrukerTimsFile::Config& c) { c.isotopic_prefilter_tol_ppm = 10.0; }},
    {"ms1_n_neighbors", [](BrukerTimsFile::Config& c) { c.ms1_n_neighbors = 1; }},
    {"dia_ms2_n_neighbors", [](BrukerTimsFile::Config& c) { c.dia_ms2_n_neighbors = 1; }},
    {"ms1_max_rt_distance_sec", [](BrukerTimsFile::Config& c) { c.ms1_max_rt_distance_sec = 1.0; }},
    {"ms1_min_support", [](BrukerTimsFile::Config& c) { c.ms1_min_support = 1; }},
    {"dia_ms2_min_support", [](BrukerTimsFile::Config& c) { c.dia_ms2_min_support = 2; }},
  };
  for (const auto& [name, set] : rejected)
  {
    BrukerTimsImagingFile::Config config;
    set(config.inner_config);
    TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidParameter, BrukerTimsImagingReader(tdf, config),
                                "BrukerTimsImagingReader does not apply these BrukerTimsFile options: " + name
                                  + ". Leave them at their defaults, or load the data with BrukerTimsImagingFile")
  }

  // accepted without effect: the spectra are those of the default configuration
  const OnDiscMSImagingExperiment reference(make_shared<const BrukerTimsImagingReader>(tdf));
  vector<std::function<void(BrukerTimsFile::Config&)>> accepted = {
    [](BrukerTimsFile::Config& c) { c.export_mode = BrukerTimsFile::Config::ExportMode::SPECTRUM; },
    [](BrukerTimsFile::Config& c) { c.load_ms1 = false; },
    [](BrukerTimsFile::Config& c) { c.load_ms2 = false; },
    [](BrukerTimsFile::Config& c) { c.ms1_decode_threads = 3; },
    [](BrukerTimsFile::Config& c) { c.dia_ms2_decode_threads = 3; },
    [](BrukerTimsFile::Config& c) { c.dia_ms2_parallel_for = [](long, const std::function<void(long, int)>&) {}; },
    [](BrukerTimsFile::Config& c) { c.dia_ms2_parallel_for_slots = 4; },
    [](BrukerTimsFile::Config& c) { c.calibration_state_precursors = false; },
  };
  for (const auto& set : accepted)
  {
    BrukerTimsImagingFile::Config config;
    set(config.inner_config);
    const OnDiscMSImagingExperiment reader(make_shared<const BrukerTimsImagingReader>(tdf, config));
    TEST_EQUAL(reader.getNrSpectra(), reference.getNrSpectra())
    for (Size i = 0; i < reader.getNrSpectra(); ++i)
    {
      TEST_TRUE(reader.getSpectrum(SpectrumIndex(i)) == reference.getSpectrum(SpectrumIndex(i)))
    }
  }

  // applied options that do not apply to TSF data throw there as in the loader
  BrukerTimsImagingFile::Config rational;
  rational.inner_config.tims_calibration_strategy = BrukerTimsFile::Config::TimsCalibrationStrategy::RATIONAL;
  MSImagingExperiment mem;
  TEST_EXCEPTION(Exception::InvalidParameter, BrukerTimsImagingFile().load(tsf, mem, rational))
  TEST_EXCEPTION(Exception::InvalidParameter, BrukerTimsImagingReader(tsf, rational))
  BrukerTimsImagingFile::Config im_range;
  im_range.inner_config.im_max = 1.0;
  TEST_EXCEPTION(Exception::InvalidParameter, BrukerTimsImagingReader(tsf, im_range))
  BrukerTimsImagingFile::Config pressure;
  pressure.inner_config.pressure_compensation = BrukerTimsFile::Config::PressureCompensation::GLOBAL;
  TEST_EXCEPTION(Exception::InvalidParameter, BrukerTimsImagingReader(tsf, pressure))
  // on TDF data they are applied: RATIONAL needs a TimsCalibration table, which the generated run does not have
  TEST_EXCEPTION(Exception::FileNotReadable, BrukerTimsImagingFile().load(tdf, mem, rational))
  TEST_EXCEPTION(Exception::FileNotReadable, BrukerTimsImagingReader(tdf, rational))
  TEST_EQUAL(checkParity(tdf, pressure), 0)
}
END_SECTION

START_SECTION(([EXTRA] with an ion-mobility range a Peaks cursor returns the peaks of a Full cursor, without the mobility array))
{
  // the 1/K0 of the peaks of frame 1 (scans 100, 100, 400, 700), from a read without the range
  const OnDiscMSImagingExperiment all(make_shared<const BrukerTimsImagingReader>(tdf));
  const MSSpectrum frame1 = all.getSpectrum(SpectrumIndex(0));
  const auto& im = frame1.getFloatDataArrays()[frame1.getIMData().first];
  const auto [im_lo, im_hi] = std::minmax_element(im.begin(), im.end());
  BrukerTimsImagingFile::Config range;
  range.inner_config.im_min = *im_lo - 1e-6;
  range.inner_config.im_max = (*im_lo + *im_hi) / 2.0; // leaves out the peaks of the scans of the higher 1/K0
  TEST_EQUAL(checkParity(tdf, range), 0)

  const OnDiscMSImagingExperiment disc(make_shared<const BrukerTimsImagingReader>(tdf, range));
  SpectrumCursor peaks = disc.openCursor(SpectrumContent::Peaks);
  SpectrumCursor full = disc.openCursor(SpectrumContent::Full);
  Size removed = 0;
  for (Size i = 0; i < disc.getNrSpectra(); ++i)
  {
    const MSSpectrum p = peaks.read(SpectrumIndex(i));
    const MSSpectrum& f = full.read(SpectrumIndex(i));
    TEST_EQUAL(p.size(), f.size())
    TEST_TRUE(std::equal(p.begin(), p.end(), f.begin(), f.end()))
    TEST_EQUAL(p.getFloatDataArrays().empty(), true)
    TEST_EQUAL(f.containsIMData(), all.getSpectrum(SpectrumIndex(i)).containsIMData())
    removed += all.getSpectrum(SpectrumIndex(i)).size() - f.size();
  }
  TEST_EQUAL(removed > 0, true)
}
END_SECTION

START_SECTION(([EXTRA] several threads, each with its own cursor on one reader, return the spectra of a serial read))
{
  const std::string large_tdf = makeLargeTdf_(tmp.getPath() + "/large_tdf.d", 30000);
  const std::string large_tsf = makeLargeTsf_(tmp.getPath() + "/large_tsf.d", 30000);
  for (const std::string& path : {tdf, tsf, large_tdf, large_tsf})
  {
    const OnDiscMSImagingExperiment exp(make_shared<const BrukerTimsImagingReader>(path));
    for (const SpectrumContent content : {SpectrumContent::Full, SpectrumContent::Peaks})
    {
      vector<MSSpectrum> serial;
      for (auto [k, s] : exp.spectra(content)) serial.push_back(s);

      constexpr Size n_threads = 8, n_rounds = 5;
      vector<vector<MSSpectrum>> results(n_threads);
      vector<int> failed(n_threads, 0);
      // a start gate: the threads read once all of them have opened their cursor
      std::mutex mutex;
      std::condition_variable opened;
      bool go = false;
      Size n_opened = 0; // opening attempts, failed ones included; the last one opens the gate
      vector<std::thread> threads;
      for (Size t = 0; t < n_threads; ++t)
      {
        threads.emplace_back([&exp, &results, &failed, &mutex, &opened, &go, &n_opened, content, t]() {
          bool counted = false;
          auto count_attempt = [&]() {
            counted = true;
            std::lock_guard<std::mutex> lock(mutex);
            if (++n_opened == n_threads)
            {
              go = true;
              opened.notify_all();
            }
          };
          try
          {
            SpectrumCursor cursor = exp.openCursor(content);
            count_attempt();
            {
              std::unique_lock<std::mutex> lock(mutex);
              opened.wait(lock, [&go] { return go; });
            }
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
            if (! counted) count_attempt();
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
    }
  }

  // all threads read the same frame at the same moment: a start gate before each read, on the frames of 30,000 peaks
  for (const std::string& path : {large_tdf, large_tsf})
  {
    const OnDiscMSImagingExperiment exp(make_shared<const BrukerTimsImagingReader>(path));
    vector<MSSpectrum> serial;
    for (auto [k, s] : exp.spectra()) serial.push_back(s);
    TEST_EQUAL(serial[0].size(), 30000)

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
  }
}
END_SECTION

START_SECTION(([EXTRA] extractIonImages with a bounded mobility window sums only the peaks inside it on TDF data and throws on TSF data))
{
  // frame 3 has two peaks at the TOF index 30000 (scans 200 and 600), frame 1 one (scan 100): one m/z
  const OnDiscMSImagingExperiment disc(make_shared<const BrukerTimsImagingReader>(tdf));
  const MSSpectrum frame3 = disc.getSpectrum(SpectrumIndex(2));
  const auto& im3 = frame3.getFloatDataArrays()[frame3.getIMData().first];
  double mz = 0.0, im_200 = 0.0, im_600 = 0.0;
  for (Size i = 0; i < frame3.size(); ++i)
  {
    if (frame3[i].getIntensity() == 50.0) { mz = frame3[i].getMZ(); im_200 = im3[i]; }
    if (frame3[i].getIntensity() == 60.0) im_600 = im3[i];
  }
  TEST_NOT_EQUAL(mz, 0.0)
  const double half = std::abs(im_600 - im_200) / 4.0;
  const vector<PeakWindow> windows {PeakWindow::fromPpm(mz, 1.0), PeakWindow::fromPpm(mz, 1.0, im_200 - half, im_200 + half)};
  const IonImageStack stack = extractIonImages(disc, windows);
  const auto pixel3 = disc.getGeometry().getPixelOfSpectrum(SpectrumIndex(2));
  const auto pixel1 = disc.getGeometry().getPixelOfSpectrum(SpectrumIndex(0));
  TEST_REAL_SIMILAR(stack.image(0).getIntensity(pixel3->x, pixel3->y), 110.0) // unbounded: both peaks of frame 3
  TEST_REAL_SIMILAR(stack.image(0).getIntensity(pixel1->x, pixel1->y), 20.0)
  TEST_REAL_SIMILAR(stack.image(1).getIntensity(pixel3->x, pixel3->y), 50.0) // the peak of scan 200 only
  TEST_REAL_SIMILAR(stack.image(1).getIntensity(pixel1->x, pixel1->y), 0.0)
  // the same as from the in-memory load
  MSImagingExperiment mem;
  BrukerTimsImagingFile().load(tdf, mem);
  const IonImageStack mem_stack = extractIonImages(mem, windows);
  TEST_TRUE(std::ranges::equal(stack.getData(), mem_stack.getData()))

  // TSF data has no mobility array: a bounded window throws for a spectrum with peaks
  const OnDiscMSImagingExperiment tsf_disc(make_shared<const BrukerTimsImagingReader>(tsf));
  const vector<PeakWindow> tsf_windows {PeakWindow {100.0, 3000.0, 0.5, 1.5}};
  TEST_EXCEPTION(Exception::InvalidParameter, extractIonImages(tsf_disc, tsf_windows))
}
END_SECTION

START_SECTION(([EXTRA] a folder with two z planes maps the lower one and logs one warning))
{
  const std::string d = createFakeD(tmp.getPath(), "two_planes", "Imaging",
                                    {{1, 0, 0, 2}, {2, 1, 0, 2}, {3, 0, 1, 3}, {4, 1, 1, 3}}, true, "20", "analysis.tsf");
  addTsfFrames(d, 4);
  std::optional<OnDiscMSImagingExperiment> disc;
  const std::string warnings = warningsOf_([&] { disc.emplace(make_shared<const BrukerTimsImagingReader>(d)); });
  TEST_EQUAL(countOf_(warnings, "Imaging coordinates span more than one z plane; mapping plane z = 2"), 1)
  TEST_EQUAL(disc->getGeometry().getRasterStamp().z, 2)
  TEST_EQUAL(disc->getGeometry().getNumberOfPixels(), 2)
  TEST_EQUAL(disc->getCoordinates().size(), 4)
  TEST_EQUAL(checkParity(d, BrukerTimsImagingFile::Config()), 0)
}
END_SECTION

START_SECTION(([EXTRA] getSpectrum with an index not below getNrSpectra() throws IndexOverflow))
{
  const BrukerTimsImagingReader reader(tdf);
  TEST_EXCEPTION(Exception::IndexOverflow, reader.getSpectrum(SpectrumIndex(reader.getNrSpectra())))
  TEST_EXCEPTION(Exception::IndexOverflow, reader.getSpectrum(SpectrumIndex(reader.getNrSpectra() + 1)))
}
END_SECTION

START_SECTION(([EXTRA] two MaldiFrameInfo rows for one frame throw ParseError at construction))
{
  // a real MaldiFrameInfo has a primary key on Frame; the fixture table has none
  const std::string d = createFakeD(tmp.getPath(), "duplicate_frame", "Imaging",
                                    {{1, 0, 0, 0}, {2, 1, 0, 0}, {2, 2, 0, 0}, {3, 3, 0, 0}}, false, "20", "analysis.tsf");
  addTsfFrames(d, 3);
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, BrukerTimsImagingReader {d},
                              "MaldiFrameInfo has more than one row for frame 2 in: " + File::absolutePath(d) + "/analysis.tsf")
}
END_SECTION

START_SECTION(([EXTRA] a MaldiFrameInfo row whose frame does not exist is left out as BrukerTimsImagingFile::load leaves it out))
{
  // three rows, two frames
  const std::string d = createFakeD(tmp.getPath(), "missing_frame", "Imaging",
                                    {{1, 0, 0, 0}, {2, 1, 0, 0}, {3, 2, 0, 0}}, false, "20", "analysis.tsf");
  addTsfFrames(d, 2);
  TEST_EQUAL(checkParity(d, BrukerTimsImagingFile::Config()), 0)
}
END_SECTION

START_SECTION(([EXTRA] a Frames.Id stored as text throws ParseError at construction))
{
  // a Frames table without INTEGER PRIMARY KEY keeps a text id as text; MIN(Id) and MAX(Id) are 1 and '6'
  const std::string d = makeTdfImagingRun(tmp.getPath() + "/text_id.d");
  {
    SqliteConnector conn(d + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE);
    conn.executeStatement("CREATE TABLE t_ (Id, Time, Polarity, MsMsType, TimsId, NumScans, NumPeaks, AccumulationTime); "
                          "INSERT INTO t_ SELECT * FROM Frames; DROP TABLE Frames; ALTER TABLE t_ RENAME TO Frames; "
                          "UPDATE Frames SET Id = '6' WHERE Id = 6;");
  }
  TEST_EXCEPTION(Exception::ParseError, BrukerTimsImagingReader {d})
}
END_SECTION

START_SECTION(([EXTRA] a duplicate Frames.Id and a MsMsType above INT_MAX throw ParseError at construction))
{
  // a Frames table without INTEGER PRIMARY KEY can hold frame 5 twice
  const std::string dup = makeTdfImagingRun(tmp.getPath() + "/duplicate_id.d");
  {
    SqliteConnector conn(dup + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE);
    conn.executeStatement("CREATE TABLE t_ (Id, Time, Polarity, MsMsType, TimsId, NumScans, NumPeaks, AccumulationTime); "
                          "INSERT INTO t_ SELECT * FROM Frames; DROP TABLE Frames; ALTER TABLE t_ RENAME TO Frames; "
                          "INSERT INTO Frames SELECT * FROM Frames WHERE Id = 5;");
  }
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, BrukerTimsImagingReader {dup},
                              "Frames.Id has duplicate values (number of rows beyond the distinct ids: 1) in: " + File::absolutePath(dup))
  // BrukerTimsImagingFile::load() rejects both files as well
  MSImagingExperiment exp;
  TEST_EXCEPTION(Exception::ParseError, BrukerTimsImagingFile().load(dup, exp))
  const std::string type = makeTdfImagingRun(tmp.getPath() + "/msms_type_2p32.d");
  SqliteConnector(type + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE)
    .executeStatement("UPDATE Frames SET MsMsType = 4294967296 WHERE Id = 4;");
  TEST_EXCEPTION_WITH_MESSAGE(Exception::ParseError, BrukerTimsImagingReader {type},
                              "Frames.MsMsType ranges from 0 to 4294967296, outside the supported range -2147483648 to 2147483647 in: " + type)
  TEST_EXCEPTION(Exception::ParseError, BrukerTimsImagingFile().load(type, exp))
}
END_SECTION

START_SECTION(([EXTRA] a .d.zip archive is unpacked for the lifetime of the reader))
{
  // OPENMS_TMPDIR, read by SystemSettings::getTempDirectory() on every call, points at an empty directory of the test
  const std::string temp_dir = tmp.getPath() + "/temp_dir";
  File::makeDir(temp_dir);
  const auto temp_dir_empty = [&temp_dir]() { return std::filesystem::is_empty(to_path(temp_dir)); };
  for (const std::string& path : {tdf, tsf})
  {
    const std::string archive = zipped_(path);
    const OnDiscMSImagingExperiment folder(make_shared<const BrukerTimsImagingReader>(path));
    const ScopedEnvironmentVariable tmpdir("OPENMS_TMPDIR", temp_dir);
    TEST_EQUAL(temp_dir_empty(), true)
    {
      auto reader = make_unique<OnDiscMSImagingExperiment>(make_shared<const BrukerTimsImagingReader>(archive));
      TEST_EQUAL(temp_dir_empty(), false)
      TEST_EQUAL(reader->getNrSpectra(), folder.getNrSpectra())
      for (Size i = 0; i < folder.getNrSpectra(); ++i)
      {
        TEST_TRUE(reader->getSpectrum(SpectrumIndex(i)) == folder.getSpectrum(SpectrumIndex(i)))
      }
      reader.reset();
      TEST_EQUAL(temp_dir_empty(), true)
    }
    // a cursor that outlives its on-disc experiment keeps the unpacked copy
    {
      std::optional<SpectrumCursor> cursor;
      {
        const OnDiscMSImagingExperiment exp(make_shared<const BrukerTimsImagingReader>(archive));
        cursor.emplace(exp.openCursor());
      }
      TEST_EQUAL(temp_dir_empty(), false)
      TEST_TRUE(cursor->read(SpectrumIndex(0)) == folder.getSpectrum(SpectrumIndex(0)))
      cursor.reset();
      TEST_EQUAL(temp_dir_empty(), true)
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] a reader opened with a relative path keeps reading after the working directory changes))
{
  for (const std::string& path : {tdf, tsf})
  {
    RestoreWorkingDirectory restore {std::filesystem::current_path()};
    // the bare folder name of the run, relative to the directory that contains it
    std::filesystem::current_path(to_path(tmp.getPath()));
    const std::string relative = from_path(to_path(path).filename());
    TEST_EQUAL(to_path(relative).is_relative(), true)
    const OnDiscMSImagingExperiment reader(make_shared<const BrukerTimsImagingReader>(relative));
    const MSSpectrum before = reader.getSpectrum(SpectrumIndex(0));
    TEST_EQUAL(before.size(), path == tdf ? 4 : 3)
    // the test data folder holds no file of the run's name
    std::filesystem::current_path(to_path(OPENMS_GET_TEST_DATA_PATH("")));
    TEST_TRUE(reader.getSpectrum(SpectrumIndex(0)) == before)
  }
}
END_SECTION

/////////////////////////////////////////////////////////////
END_TEST

#else

#include <OpenMS/CONCEPT/ClassTest.h>
START_TEST(BrukerTimsImagingReader, "$Id$")
END_TEST

#endif // WITH_OPENTIMS
