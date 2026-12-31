// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Oliver Kohlbacher $
// $Authors: Oliver Kohlbacher $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/FORMAT/MzPeakFile.h>
///////////////////////////

#include <OpenMS/FORMAT/DATAACCESS/MSDataTransformingConsumer.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/FORMAT/FileTypes.h>
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/FORMAT/ZipArchiveFile.h>
#include <OpenMS/IONMOBILITY/IMDataArrayUtils.h>
#include <OpenMS/IONMOBILITY/IMDataConverter.h>
#include <OpenMS/DATASTRUCTURES/DateTime.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/SourceFile.h>
#include <OpenMS/SYSTEM/File.h>

#include <algorithm>
#include <chrono>
#include <clocale>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <limits>
#include <memory>
#include <set>
#include <thread>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace OpenMS;
using namespace std;

///////////////////////////

/// The spectra of @p got are those of @p expected (as MzMLFile reads MzMLFile_1.mzML): what the mzPeak writer stores
void compareSpectra(const PeakMap& expected, const PeakMap& got)
{
  TEST_EQUAL(got.getNrSpectra(), expected.getNrSpectra())
  if (got.getNrSpectra() != expected.getNrSpectra()) { return; }
  for (Size i = 0; i < expected.getNrSpectra(); ++i)
  {
    const MSSpectrum& e = expected[i];
    const MSSpectrum& g = got[i];
    TEST_STRING_EQUAL(g.getNativeID(), e.getNativeID())
    TEST_EQUAL(g.getMSLevel(), e.getMSLevel())
    TEST_EQUAL(g.getRT(), e.getRT()) // exact: the writer picks the stored minutes so that the seconds come back exactly
    TEST_EQUAL(static_cast<int>(g.getInstrumentSettings().getPolarity()), static_cast<int>(e.getInstrumentSettings().getPolarity()))
    TEST_EQUAL(g.size(), e.size())
    if (g.size() != e.size()) { continue; }
    for (Size k = 0; k < e.size(); ++k)
    {
      TEST_EQUAL(g[k].getMZ(), e[k].getMZ())
      TEST_EQUAL(g[k].getIntensity(), e[k].getIntensity())
    }
    TEST_EQUAL(g.getPrecursors().size(), e.getPrecursors().size())
    for (Size k = 0; k < std::min(g.getPrecursors().size(), e.getPrecursors().size()); ++k)
    {
      TEST_EQUAL(g.getPrecursors()[k].getMZ(), e.getPrecursors()[k].getMZ())
      TEST_EQUAL(g.getPrecursors()[k].getCharge(), e.getPrecursors()[k].getCharge())
      TEST_REAL_SIMILAR(g.getPrecursors()[k].getIntensity(), e.getPrecursors()[k].getIntensity())
      TEST_REAL_SIMILAR(g.getPrecursors()[k].getIsolationWindowLowerOffset(), e.getPrecursors()[k].getIsolationWindowLowerOffset())
      TEST_REAL_SIMILAR(g.getPrecursors()[k].getIsolationWindowUpperOffset(), e.getPrecursors()[k].getIsolationWindowUpperOffset())
    }
    TEST_EQUAL(g.getDriftTime(), e.getDriftTime())
    if (e.getDriftTime() != IMTypes::DRIFTTIME_NOT_SET) { TEST_EQUAL(static_cast<int>(g.getDriftTimeUnit()), static_cast<int>(e.getDriftTimeUnit())) }
  }
}

/// Whether @p name is registered as a temporary file, which END_TEST removes (NEW_TMP_FILE registers the name it makes,
/// not one with a suffix appended to it later)
bool registeredTmpFile(const std::string& name)
{
  return std::find(TEST::tmp_file_list.begin(), TEST::tmp_file_list.end(), name) != TEST::tmp_file_list.end();
}

/// The bytes of the mzPeak archive @p path as text (its members are stored uncompressed, so the index JSON is in it as written)
std::string archiveText(const std::string& path)
{
  std::ifstream in(path, std::ios::binary);
  return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

/// The part of @p text from the last @p from to the next @p to after it (empty if either is missing). The index is the
/// last member of an archive, so the last occurrence of one of its keys is in the index (the Parquet members before it
/// may carry a copy of the run metadata).
std::string between(const std::string& text, const std::string& from, const std::string& to)
{
  const std::string::size_type begin = text.rfind(from);
  if (begin == std::string::npos) { return ""; }
  const std::string::size_type end = text.find(to, begin + from.size());
  if (end == std::string::npos) { return ""; }
  return text.substr(begin, end - begin);
}

/// A run of @p n MS1 spectra of one peak each, with the filter strings @p filter followed by the spectrum's number
PeakMap filteredRun(Size n, const std::string& filter)
{
  PeakMap exp;
  for (Size i = 0; i < n; ++i)
  {
    MSSpectrum s;
    s.setRT(10.0 + static_cast<double>(i));
    s.setNativeID("scan=" + std::to_string(i));
    s.setMSLevel(1);
    s.setMetaValue("filter string", filter + std::to_string(i));
    s.emplace_back(100.0 + static_cast<double>(i), 1.0f);
    exp.addSpectrum(s);
  }
  return exp;
}

/// A progress display that records the depth of each display it starts, and runs a hook once (at_start at the next
/// start, at_end at the next end; each is cleared before it runs), as a progress logger may run any code there. A hook
/// runs inside a try block, as an end may be called by a destructor; ran tells whether the last one completed.
struct HookedProgress : ProgressLogger::ProgressLoggerImpl
{
  mutable std::vector<int> starts;
  mutable std::function<void()> at_start, at_end;
  mutable bool ran = false;

  void startProgress(const SignedSize, const SignedSize, const std::string&, const int current_recursion_depth) const override
  {
    starts.push_back(current_recursion_depth);
    run(at_start);
  }
  void setProgress(const SignedSize, const int) const override {}
  SignedSize nextProgress() const override { return 0; }
  void endProgress(const int, UInt64) const override { run(at_end); }

  void run(std::function<void()>& hook) const
  {
    if (!hook) { return; }
    const std::function<void()> h = std::move(hook);
    hook = nullptr;
    ran = false;
    try
    {
      h();
      ran = true;
    }
    catch (...)
    {
    }
  }
};

/// The JSON value (object or array) of the last member @p key in @p text, up to its matching bracket (empty if
/// missing). As between(), the last occurrence is the one in the index.
std::string member(const std::string& text, const std::string& key)
{
  const std::string::size_type at = text.rfind("\"" + key + "\":");
  if (at == std::string::npos) { return ""; }
  const std::string::size_type begin = at + key.size() + 3;
  if (begin >= text.size() || (text[begin] != '{' && text[begin] != '[')) { return ""; }
  int depth = 0;
  bool in_string = false;
  for (std::string::size_type i = begin; i < text.size(); ++i)
  {
    const char c = text[i];
    if (in_string)
    {
      if (c == '\\') { ++i; }
      else if (c == '"') { in_string = false; }
      continue;
    }
    if (c == '"') { in_string = true; }
    else if (c == '{' || c == '[') { ++depth; }
    else if ((c == '}' || c == ']') && --depth == 0) { return text.substr(begin, i - begin + 1); }
  }
  return "";
}

/// Whether the run of the archive text @p text has the properties that the mzPeak specification requires of a run
/// (ms_run.json): its id and the three default references. Also true without a run (see store())
bool runMeetsSchema(const std::string& text)
{
  const std::string run = member(text, "run");
  if (run.empty()) { return text.rfind("\"run\":") == std::string::npos; } // (absent, not unparsable)
  for (const std::string key : {"id", "default_instrument_configuration_id", "default_data_processing_id", "default_source_file_id"})
  {
    if (run.find("\"" + key + "\":") == std::string::npos) { return false; }
  }
  return true;
}

START_TEST(MzPeakFile, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

MzPeakFile* ptr = nullptr;
MzPeakFile* nullPointer = nullptr;
START_SECTION((MzPeakFile()))
  ptr = new MzPeakFile;
  TEST_NOT_EQUAL(ptr, nullPointer)
END_SECTION

START_SECTION((~MzPeakFile()))
  delete ptr;
END_SECTION

START_SECTION((static bool isMzPeak(const std::string& path)))
{
  TEST_EQUAL(MzPeakFile::isMzPeak(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML")), false)
  TEST_EQUAL(MzPeakFile::isMzPeak(OPENMS_GET_TEST_DATA_PATH("does_not_exist.mzpeak")), false)
  TEST_EQUAL(MzPeakFile::isMzPeak(OPENMS_GET_TEST_DATA_PATH("")), false) // a directory without the index
  TEST_EQUAL(MzPeakFile::isMzPeak(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak")), true)
  TEST_EQUAL(MzPeakFile::isMzPeak(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_small.mzpeak")), true)
  TEST_EQUAL(MzPeakFile::isMzPeak(OPENMS_GET_TEST_DATA_PATH("MultiEntry.mzML.zip")), false) // a ZIP archive, but no mzPeak run
}
END_SECTION

START_SECTION((static bool isSupported()))
{
#ifdef WITH_MZPEAK
  TEST_EQUAL(MzPeakFile::isSupported(), true)
#else
  TEST_EQUAL(MzPeakFile::isSupported(), false)
#endif
}
END_SECTION

#ifdef WITH_MZPEAK

// MzMLFile_1.mzML as MzMLFile reads it: the reference for the files written from it
PeakMap reference;
MzMLFile().load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"), reference);

START_SECTION((void load(const std::string& filename, PeakMap& exp)))
{
  // MzPeakFile_1.mzpeak: MzMLFile_1.mzML written with store() (FileConverter)
  PeakMap exp;
  MzPeakFile file;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak"), exp);
  compareSpectra(reference, exp);
  TEST_EQUAL(exp.getSourceFiles().size(), 1) // (FileConverter rewrote the source file when it wrote the fixture)
  TEST_EQUAL(exp.getLoadedFileType(), FileTypes::MZPEAK)
  // the run's start time, stored as "2007-06-27 15:23:45" (the form store() wrote before it wrote ISO 8601)
  TEST_EQUAL(exp.getDateTime().isValid(), true)
  TEST_STRING_EQUAL(exp.getDateTime().get(), "2007-06-27 15:23:45")
  // the options that select spectra: MS level ...
  file.getOptions().addMSLevel(2);
  file.load(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak"), exp);
  Size ms2 = 0;
  for (const MSSpectrum& s : reference) { ms2 += s.getMSLevel() == 2; }
  TEST_EQUAL(exp.getNrSpectra(), ms2)
  for (const MSSpectrum& s : exp) { TEST_EQUAL(s.getMSLevel(), 2) }
  // ... RT range (half-open, as for mzML) ...
  file.getOptions() = PeakFileOptions();
  file.getOptions().setRTRange(DRange<1>(reference[1].getRT(), reference[3].getRT()));
  file.load(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak"), exp);
  TEST_EQUAL(exp.getNrSpectra(), 2)
  TEST_STRING_EQUAL(exp[0].getNativeID(), reference[1].getNativeID())
  // ... and the peaks: an m/z range, metadata only
  file.getOptions() = PeakFileOptions();
  file.getOptions().setMZRange(DRange<1>(reference[0][2].getMZ(), reference[0][6].getMZ()));
  file.load(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak"), exp);
  TEST_EQUAL(exp.getNrSpectra(), reference.getNrSpectra())
  TEST_EQUAL(exp[0].size(), 4)
  TEST_EQUAL(exp[0][0].getMZ(), reference[0][2].getMZ())
  file.getOptions() = PeakFileOptions();
  file.getOptions().setMetadataOnly(true);
  file.load(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak"), exp);
  TEST_EQUAL(exp.getNrSpectra(), reference.getNrSpectra())
  TEST_EQUAL(exp[0].size(), 0)
  TEST_EQUAL(exp[0].getRT(), reference[0].getRT())
  // ... and the peaks of chosen MS levels: those spectra as with fill data off, the others as in a full load, all
  // in file order
  PeakMap full, no_peaks;
  file.getOptions() = PeakFileOptions();
  file.load(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak"), full);
  file.getOptions().setFillData(false);
  file.load(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak"), no_peaks);
  Size ms1_with_peaks = 0;
  for (const MSSpectrum& s : full) { ms1_with_peaks += s.getMSLevel() == 1 && !s.empty(); }
  TEST_EQUAL(ms1_with_peaks > 0 && ms2 > 0, true)
  for (const Int skipped : {1, 2})
  {
    file.getOptions() = PeakFileOptions();
    file.getOptions().setSkipPeaksMSLevels({skipped});
    file.load(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak"), exp);
    TEST_EQUAL(exp.getNrSpectra(), full.getNrSpectra())
    ABORT_IF(exp.getNrSpectra() != full.getNrSpectra())
    for (Size i = 0; i < full.size(); ++i)
    {
      TEST_EQUAL(exp[i] == (Int(full[i].getMSLevel()) == skipped ? no_peaks[i] : full[i]), true)
    }
  }

  // errors
  TEST_EXCEPTION(Exception::FileNotFound, file.load(OPENMS_GET_TEST_DATA_PATH("does_not_exist.mzpeak"), exp))
  TEST_EXCEPTION(Exception::ParseError, file.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"), exp))
}
END_SECTION

START_SECTION([EXTRA] the scan-level options keep the spectra the mzML reader keeps)
{
  // MzPeakFile_1.mzpeak was written from MzMLFile_1.mzML: with the same MS level, RT and precursor m/z options, both
  // readers keep the same spectra (selected from the metadata map, before any peaks are read)
  const auto ids = [](const PeakMap& exp)
  {
    std::vector<std::string> out;
    for (const MSSpectrum& s : exp) { out.push_back(s.getNativeID()); }
    return out;
  };
  double precursor_mz = 0;
  for (const MSSpectrum& s : reference)
  {
    if (!s.getPrecursors().empty()) { precursor_mz = s.getPrecursors()[0].getMZ(); break; }
  }
  TEST_EQUAL(precursor_mz > 0, true)
  std::vector<PeakFileOptions> cases(6);
  cases[1].addMSLevel(2);
  cases[2].setRTRange(DRange<1>(reference[1].getRT(), reference[3].getRT()));
  cases[3].setPrecursorMZRange(DRange<1>(precursor_mz - 0.5, precursor_mz + 0.5));
  cases[4] = cases[3];
  cases[4].addMSLevel(2);
  cases[4].setRTRange(DRange<1>(reference[0].getRT(), reference[reference.size() - 1].getRT()));
  cases[5].addMSLevel(3); // (none)
  for (Size c = 0; c < cases.size(); ++c)
  {
    PeakMap from_mzml, from_mzpeak;
    MzMLFile mzml;
    mzml.getOptions() = cases[c];
    mzml.load(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML"), from_mzml);
    MzPeakFile mzpeak;
    mzpeak.getOptions() = cases[c];
    mzpeak.load(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak"), from_mzpeak);
    TEST_EQUAL(from_mzpeak.getNrSpectra(), from_mzml.getNrSpectra())
    TEST_EQUAL(ids(from_mzpeak) == ids(from_mzml), true)
  }
}
END_SECTION

START_SECTION((void store(const std::string& filename, const PeakMap& exp) const))
{
  std::string tmp;
  NEW_TMP_FILE(tmp);
  tmp += ".mzpeak";
  MzPeakFile file;
  // a spectrum with a drift time, as a timsTOF frame of an mzML file carries it
  PeakMap with_im = reference;
  with_im[0].setDriftTime(0.9876543);
  with_im[0].setDriftTimeUnit(DriftTimeUnit::VSSC);
  with_im[1].setDriftTime(-35.0);
  with_im[1].setDriftTimeUnit(DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE);
  with_im[1].setMetaValue("filter string", "ITMS + c NSI d Full ms2 445.12@cid35.00 [110.00-2000.00]");
  file.store(tmp, with_im);
  TEST_EQUAL(File::exists(tmp), true)
  TEST_EQUAL(MzPeakFile::isMzPeak(tmp), true)
  PeakMap exp;
  file.load(tmp, exp);
  compareSpectra(with_im, exp);
  TEST_EQUAL(exp[0].getDriftTime(), 0.9876543)
  TEST_EQUAL(static_cast<int>(exp[0].getDriftTimeUnit()), static_cast<int>(DriftTimeUnit::VSSC))
  TEST_EQUAL(exp[1].getDriftTime(), -35.0)
  TEST_EQUAL(static_cast<int>(exp[1].getDriftTimeUnit()), static_cast<int>(DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE))
  TEST_EQUAL(exp[2].getDriftTime(), IMTypes::DRIFTTIME_NOT_SET)
  // the filter string (MS:1000512), which names the analyzer, goes through the scans facet's filter_string
  TEST_STRING_EQUAL(exp[1].getMetaValue("filter string").toString(), "ITMS + c NSI d Full ms2 445.12@cid35.00 [110.00-2000.00]")
  TEST_STRING_EQUAL(exp[2].getMetaValue("filter string").toString(), with_im[2].getMetaValue("filter string").toString())
  // retention times come back exactly wherever a stored minutes value exists whose * 60 is the seconds (for about 4 % of
  // values none does, the format storing minutes: those differ by one ulp, far below the 15 digits OpenMS writes)
  PeakMap rts;
  for (Size i = 0; i < 1000; ++i)
  {
    MSSpectrum s;
    s.setRT(0.1 + 1.7 * static_cast<double>(i));
    s.setNativeID("scan=" + std::to_string(i));
    s.emplace_back(100.0 + static_cast<double>(i), 1.0f); // (a run whose spectra all have no peaks has no data table and reads as empty)
    rts.addSpectrum(s);
  }
  file.store(tmp, rts);
  file.load(tmp, exp);
  TEST_EQUAL(exp.getNrSpectra(), 1000)
  Size exact = 0, within_ulp = 0;
  for (Size i = 0; i < exp.getNrSpectra(); ++i)
  {
    exact += exp[i].getRT() == rts[i].getRT();
    within_ulp += std::abs(exp[i].getRT() - rts[i].getRT()) <= 2.0 * std::numeric_limits<double>::epsilon() * rts[i].getRT();
  }
  TEST_EQUAL(exact >= 950, true) // 962 with this series; 750 or so with a plain division
  TEST_EQUAL(within_ulp, 1000)   // (the rest within 2 ulps)
  // a run whose spectra have no peaks keeps its spectra (the writer emits an empty peaks table for it)
  PeakMap empty_spectra;
  {
    MSSpectrum s;
    s.setRT(10.0);
    s.setNativeID("scan=1");
    s.setMSLevel(2);
    Precursor prec;
    prec.setMZ(500.25);
    prec.setCharge(2);
    s.getPrecursors().push_back(prec);
    empty_spectra.addSpectrum(s);
    empty_spectra.addSpectrum(s);
    empty_spectra.getSpectra().back().setNativeID("scan=2");
  }
  file.store(tmp, empty_spectra);
  file.load(tmp, exp);
  TEST_EQUAL(exp.getNrSpectra(), 2)
  ABORT_IF(exp.getNrSpectra() != 2)
  TEST_EQUAL(exp[1].size(), 0)
  TEST_STRING_EQUAL(exp[1].getNativeID(), "scan=2")
  TEST_EQUAL(exp[1].getPrecursors().size(), 1)
  // an isolation target that differs from the selected ion m/z survives (as the mzML writer keeps them apart)
  PeakMap distinct = reference;
  Size with_precursor = 0;
  for (MSSpectrum& s : distinct)
  {
    if (s.getPrecursors().empty()) { continue; }
    s.getPrecursors()[0].setMZ(500.123456789);
    s.getPrecursors()[0].setMetaValue("isolation window target m/z", 500.0);
    ++with_precursor;
  }
  TEST_EQUAL(with_precursor > 0, true)
  file.store(tmp, distinct);
  file.load(tmp, exp);
  for (Size i = 0; i < exp.getNrSpectra(); ++i)
  {
    if (exp[i].getPrecursors().empty()) { continue; }
    TEST_EQUAL(exp[i].getPrecursors()[0].getMZ(), 500.123456789)
    TEST_EQUAL(exp[i].getPrecursors()[0].metaValueExists("isolation window target m/z"), true)
    TEST_REAL_SIMILAR(double(exp[i].getPrecursors()[0].getMetaValue("isolation window target m/z")), 500.0)
  }
  // the run's start time (with its zone, which only the original timestamp carries) and its source file: checksum,
  // file format and native ID format
  PeakMap with_source = reference;
  DateTime start;
  start.set("2007-06-27T15:23:45");
  with_source.setDateTime(start);
  with_source.setMetaValue("mzml_start_time_stamp", "2007-06-27T15:23:45+02:00");
  SourceFile source;
  source.setNameOfFile("run.RAW");
  source.setPathToFile("file:///data");
  source.setFileType("Thermo RAW format");
  source.setNativeIDType("Thermo nativeID format");
  source.setNativeIDTypeAccession("MS:1000768");
  source.setChecksum("0123456789abcdef0123456789abcdef01234567", SourceFile::ChecksumType::SHA1);
  with_source.getSourceFiles() = {source};
  file.store(tmp, with_source);
  file.load(tmp, exp);
  TEST_STRING_EQUAL(exp.getDateTime().get(), "2007-06-27 15:23:45")
  TEST_STRING_EQUAL(exp.getMetaValue("mzml_start_time_stamp").toString(), "2007-06-27T15:23:45+02:00")
  TEST_EQUAL(exp.getSourceFiles().size(), 1)
  ABORT_IF(exp.getSourceFiles().size() != 1)
  TEST_STRING_EQUAL(exp.getSourceFiles()[0].getNameOfFile(), "run.RAW")
  TEST_STRING_EQUAL(exp.getSourceFiles()[0].getChecksum(), "0123456789abcdef0123456789abcdef01234567")
  TEST_EQUAL(static_cast<int>(exp.getSourceFiles()[0].getChecksumType()), static_cast<int>(SourceFile::ChecksumType::SHA1))
  TEST_STRING_EQUAL(exp.getSourceFiles()[0].getFileType(), "Thermo RAW format")
  TEST_STRING_EQUAL(exp.getSourceFiles()[0].getNativeIDType(), "Thermo nativeID format")
  TEST_STRING_EQUAL(exp.getSourceFiles()[0].getNativeIDTypeAccession(), "MS:1000768")
  // milliseconds of the start time are kept
  start.set("2007-06-27T15:23:45.123");
  with_source.setDateTime(start);
  with_source.setMetaValue("mzml_start_time_stamp", "2007-06-27T15:23:45.123Z");
  file.store(tmp, with_source);
  file.load(tmp, exp);
  TEST_STRING_EQUAL(exp.getDateTime().toString("yyyy-MM-ddThh:mm:ss.zzz"), "2007-06-27T15:23:45.123")
  // a start time without a zone is not written (it could be hours off; start_time is optional)
  with_source.removeMetaValue("mzml_start_time_stamp");
  file.store(tmp, with_source);
  file.load(tmp, exp);
  TEST_FALSE(exp.getDateTime().isValid())
  // a failed write leaves the archive that was there (the new one is written beside it and moved when finished)
  file.store(tmp, reference);
  PeakMap bad = reference;
  bad[0][0].setMZ(std::numeric_limits<double>::quiet_NaN());
  TEST_EXCEPTION(Exception::UnableToCreateFile, file.store(tmp, bad))
  file.load(tmp, exp);
  compareSpectra(reference, exp);
  // both signal tables (the profile spectrum 3 with points, the centroided ones as peaks) and two precursors
  PeakMap both_tables = reference;
  {
    ABORT_IF(both_tables.getNrSpectra() < 4)
    MSSpectrum& profile = both_tables[3];
    TEST_EQUAL(static_cast<int>(profile.getType()), static_cast<int>(SpectrumSettings::SpectrumType::PROFILE))
    for (int i = 0; i < 50; ++i) { profile.emplace_back(500.0 + 0.01 * i, static_cast<float>(10 + i)); }
    for (MSSpectrum& s : both_tables)
    {
      if (s.getPrecursors().empty()) { continue; }
      Precursor second = s.getPrecursors()[0];
      second.setMZ(second.getMZ() + 1.5);
      second.setCharge(3);
      s.getPrecursors().push_back(second);
      break;
    }
  }
  file.store(tmp, both_tables);
  file.load(tmp, exp);
  compareSpectra(both_tables, exp);
  ABORT_IF(exp.getNrSpectra() < 4)
  TEST_EQUAL(static_cast<int>(exp[3].getType()), static_cast<int>(SpectrumSettings::SpectrumType::PROFILE))
  TEST_EQUAL(static_cast<int>(exp[0].getType()), static_cast<int>(SpectrumSettings::SpectrumType::CENTROID))
  // a spectrum of unknown type is written as the peaks make it out to be: profile here (as PeakPickerHiRes estimates it)
  PeakMap unknown_type;
  {
    MSSpectrum s;
    s.setRT(5.0);
    s.setNativeID("scan=1");
    for (int i = 0; i < 200; ++i) { s.emplace_back(400.0 + 0.002 * i, static_cast<float>(1000.0 * std::exp(-0.5 * std::pow((i - 100) / 15.0, 2)))); }
    TEST_EQUAL(static_cast<int>(s.getType()), static_cast<int>(SpectrumSettings::SpectrumType::UNKNOWN))
    TEST_EQUAL(static_cast<int>(s.getType(true)), static_cast<int>(SpectrumSettings::SpectrumType::PROFILE))
    unknown_type.addSpectrum(s);
  }
  file.store(tmp, unknown_type);
  file.load(tmp, exp);
  TEST_EQUAL(exp.getNrSpectra(), 1)
  ABORT_IF(exp.getNrSpectra() != 1)
  TEST_EQUAL(static_cast<int>(exp[0].getType()), static_cast<int>(SpectrumSettings::SpectrumType::PROFILE))
  // an ion mobility per peak cannot be written yet: refused, and the archive that was there is kept
  file.store(tmp, reference);
  PeakMap im_per_peak = reference;
  {
    MSSpectrum& s = im_per_peak[0];
    s.getFloatDataArrays().clear();
    DataArrays::FloatDataArray im;
    im.assign(s.size(), 1.0f);
    IMDataArrayUtils::setIMUnit(im, DriftTimeUnit::VSSC);
    s.getFloatDataArrays().push_back(im);
    TEST_EQUAL(s.containsIMData(), true)
  }
  TEST_EXCEPTION(Exception::IllegalArgument, file.store(tmp, im_per_peak))
  file.load(tmp, exp);
  compareSpectra(reference, exp);
  // The streaming path consumes each spectrum in order and leaves an existing archive intact on failure.
  Size next = 0;
  file.storeStreaming(tmp, reference, [&]() -> const MSSpectrum*
  {
    return next < reference.size() ? &reference[next++] : nullptr;
  });
  file.load(tmp, exp);
  compareSpectra(reference, exp);
  next = 0;
  const auto invalid_second = [&]() -> const MSSpectrum*
  {
    return next++ == 0 ? &reference[0] : &im_per_peak[0];
  };
  TEST_EXCEPTION(Exception::IllegalArgument, file.storeStreaming(tmp, reference, invalid_second))
  file.load(tmp, exp);
  compareSpectra(reference, exp);
  // via FileHandler
  FileHandler().storeExperiment(tmp, reference, {FileTypes::MZPEAK});
  FileHandler().loadExperiment(tmp, exp, {FileTypes::MZPEAK});
  compareSpectra(reference, exp);
}
END_SECTION

START_SECTION([EXTRA] store(): the file content and the software as CV terms)
{
  // file_description/contents holds the data file content (MS:1000524) terms and each software_list entry a software
  // (MS:1000531) term, as the CV mapping of mzPeak requires
  std::string tmp;
  NEW_TMP_FILE_EXT(tmp, ".mzpeak");
  MzPeakFile file;
  file.store(tmp, reference); // MS1 and MSn spectra (the scan modes of MzMLFile_1.mzML)
  std::string text = archiveText(tmp);
  std::string contents = between(text, "\"contents\"", "\"source_files\"");
  TEST_TRUE(contents.find("\"accession\":\"MS:1000579\"") != std::string::npos) // MS1 spectrum
  TEST_TRUE(contents.find("\"accession\":\"MS:1000580\"") != std::string::npos) // MSn spectrum
  TEST_EQUAL(contents.find("\"MS:1000294\""), std::string::npos)
  TEST_EQUAL(contents.find("\"MS:1000524\""), std::string::npos) // (a child is required, not the term itself)
  TEST_TRUE(between(text, "\"software_list\"", "]").find("\"accession\":\"MS:1003430\"") != std::string::npos) // OpenMS
  // the terms are not read back as meta values of the run (as MzMLHandler ignores fileContent)
  PeakMap exp;
  file.load(tmp, exp);
  TEST_FALSE(exp.metaValueExists("MS1 spectrum"))
  TEST_FALSE(exp.metaValueExists("MSn spectrum"))
  // a SIM spectrum and one of unknown scan mode ("mass spectrum", as MzMLHandler writes it); a run without source
  // files has a file description too
  PeakMap modes;
  {
    MSSpectrum s;
    s.setRT(1.0);
    s.setNativeID("scan=1");
    s.emplace_back(100.0, 1.0f);
    TEST_EQUAL(static_cast<int>(s.getInstrumentSettings().getScanMode()), static_cast<int>(InstrumentSettings::ScanMode::UNKNOWN))
    modes.addSpectrum(s);
    s.setNativeID("scan=2");
    s.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::SIM);
    modes.addSpectrum(s);
  }
  file.store(tmp, modes);
  text = archiveText(tmp);
  contents = between(text, "\"contents\"", "\"source_files\"");
  TEST_TRUE(contents.find("\"accession\":\"MS:1000294\"") != std::string::npos) // mass spectrum
  TEST_TRUE(contents.find("\"accession\":\"MS:1000582\"") != std::string::npos) // SIM spectrum
  TEST_EQUAL(contents.find("\"MS:1000579\""), std::string::npos)
}
END_SECTION

START_SECTION([EXTRA] a run of more than 1024 spectra: scans and precursors read in index ranges)
{
  // From 1024 spectra on, the reader joins the scans, precursors and selected ions of four index ranges on threads of
  // their own (mzPeak's kParallelAttachMinSpectra): every spectrum still gets its own filter string, scan ion mobility
  // and precursor, the spectra at the range boundaries included.
  std::string tmp;
  NEW_TMP_FILE_EXT(tmp, ".mzpeak");
  TEST_EQUAL(registeredTmpFile(tmp), true)
  const Size n = 1501;
  PeakMap many;
  for (Size i = 0; i < n; ++i)
  {
    MSSpectrum s;
    s.setRT(1.0 + static_cast<double>(i));
    s.setNativeID("scan=" + std::to_string(i));
    s.setMSLevel(i % 3 == 0 ? 1 : 2);
    s.setMetaValue("filter string", "FTMS + p NSI Full ms [100.00-" + std::to_string(1000 + i) + ".00]");
    s.setDriftTime(0.5 + 0.001 * static_cast<double>(i));
    s.setDriftTimeUnit(DriftTimeUnit::VSSC);
    if (s.getMSLevel() == 2)
    {
      Precursor prec;
      prec.setMZ(400.0 + static_cast<double>(i));
      prec.setCharge(2 + static_cast<Int>(i % 3));
      s.getPrecursors().push_back(prec);
    }
    s.emplace_back(100.0 + static_cast<double>(i), 1.0f);
    many.addSpectrum(s);
  }
  MzPeakFile file;
  file.store(tmp, many);
  PeakMap exp;
  file.load(tmp, exp);
  TEST_EQUAL(exp.getNrSpectra(), n)
  ABORT_IF(exp.getNrSpectra() != n)
  Size wrong_filter = 0, wrong_drift = 0, wrong_precursor = 0;
  for (Size i = 0; i < n; ++i)
  {
    wrong_filter += exp[i].getMetaValue("filter string").toString() != many[i].getMetaValue("filter string").toString();
    wrong_drift += exp[i].getDriftTime() != many[i].getDriftTime();
    const bool same_precursor = exp[i].getPrecursors().size() == many[i].getPrecursors().size()
      && (many[i].getPrecursors().empty()
          || (exp[i].getPrecursors()[0].getMZ() == many[i].getPrecursors()[0].getMZ()
              && exp[i].getPrecursors()[0].getCharge() == many[i].getPrecursors()[0].getCharge()));
    wrong_precursor += !same_precursor;
  }
  TEST_EQUAL(wrong_filter, 0)
  TEST_EQUAL(wrong_drift, 0)
  TEST_EQUAL(wrong_precursor, 0)
  TEST_STRING_EQUAL(exp[n - 1].getMetaValue("filter string").toString(), "FTMS + p NSI Full ms [100.00-2500.00]")
}
END_SECTION

START_SECTION([EXTRA] transform() over several batches: the readers kept from one batch to the next)
{
  // More spectra than one batch of transform() (2048): the per-thread readers made for the first batch read the later
  // ones; a metadata-only pass makes none. Each spectrum has its own peaks, so a reader that read the wrong spectrum
  // would show.
  std::string tmp;
  NEW_TMP_FILE_EXT(tmp, ".mzpeak");
  TEST_EQUAL(registeredTmpFile(tmp), true)
  const Size n = 5000;
  PeakMap many;
  for (Size i = 0; i < n; ++i)
  {
    MSSpectrum s;
    s.setRT(1.0 + static_cast<double>(i));
    s.setNativeID("scan=" + std::to_string(i));
    s.setMSLevel(i % 4 == 0 ? 1 : 2);
    if (s.getMSLevel() == 2)
    {
      Precursor prec;
      prec.setMZ(400.0 + static_cast<double>(i));
      s.getPrecursors().push_back(prec);
    }
    for (Size k = 0; k <= i % 5; ++k) { s.emplace_back(100.0 + static_cast<double>(i) + static_cast<double>(k), static_cast<float>(i + k + 1)); }
    many.addSpectrum(s);
  }
  MzPeakFile file;
  file.store(tmp, many);
  for (const int mode : {0, 1, 2}) // all peaks, no MS1 peaks, metadata only
  {
    PeakMap exp;
    MSDataTransformingConsumer consumer;
    consumer.setSpectraProcessingFunc([&exp](MSSpectrum& s) { exp.addSpectrum(s); });
    file.getOptions() = PeakFileOptions();
    if (mode == 1) { file.getOptions().setSkipPeaksMSLevels({1}); }
    if (mode == 2) { file.getOptions().setFillData(false); }
    file.transform(tmp, &consumer);
    TEST_EQUAL(exp.getNrSpectra(), n)
    ABORT_IF(exp.getNrSpectra() != n)
    Size wrong = 0;
    for (Size i = 0; i < n; ++i)
    {
      const bool peaks = mode == 0 || (mode == 1 && many[i].getMSLevel() == 2);
      // (the RT within rounding: some stored minutes give the seconds one bit off, e.g. 31.000000000000004 for 31)
      bool same = exp[i].getNativeID() == many[i].getNativeID() && std::abs(exp[i].getRT() - many[i].getRT()) < 1e-9 * many[i].getRT()
                  && exp[i].getPrecursors().size() == many[i].getPrecursors().size() && exp[i].size() == (peaks ? many[i].size() : 0);
      for (Size k = 0; same && k < exp[i].size(); ++k) { same = exp[i][k].getMZ() == many[i][k].getMZ() && exp[i][k].getIntensity() == many[i][k].getIntensity(); }
      wrong += !same;
    }
    TEST_EQUAL(wrong, 0)
  }
  // The next batch is decoded while the consumer takes the spectra of one: a consumer that throws stops the read
  // (after the decode in flight), and the spectra it got are those up to there, in order. A consumer that changes the
  // calling thread's OpenMP threads between batches gets the same spectra.
  {
    file.getOptions() = PeakFileOptions();
    struct Throwing : MSDataTransformingConsumer
    {
      Size seen = 0;
      Size wrong = 0;
      const PeakMap* expected = nullptr;
      void consumeSpectrum(SpectrumType& s) override
      {
        if (seen == 3000) { throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "stop here", "3000"); }
        wrong += s.getNativeID() != (*expected)[seen].getNativeID();
        ++seen;
#ifdef _OPENMP
        if (seen % 1000 == 0) { omp_set_num_threads(static_cast<int>(1 + seen / 1000)); }
#endif
      }
    };
#ifdef _OPENMP
    const int threads_before = omp_get_max_threads();
#endif
    Throwing consumer;
    consumer.expected = &many;
    TEST_EXCEPTION(Exception::InvalidValue, file.transform(tmp, &consumer))
    TEST_EQUAL(consumer.seen, 3000)
    TEST_EQUAL(consumer.wrong, 0)
#ifdef _OPENMP
    omp_set_num_threads(threads_before);
#endif
  }
}
END_SECTION

START_SECTION((void setSpectrumIndices(const std::vector<Size>& indices)))
{
  // A run of more than one batch of transform(), with MS1 and MS2 spectra that differ in peaks and metadata: a read of
  // some positions gives the spectra a read of the whole run gives there, in file order, and only those.
  std::string tmp;
  NEW_TMP_FILE_EXT(tmp, ".mzpeak");
  TEST_EQUAL(registeredTmpFile(tmp), true)
  const Size n = 3000;
  PeakMap run;
  for (Size i = 0; i < n; ++i)
  {
    MSSpectrum s;
    s.setRT(10.0 + static_cast<double>(i));
    s.setNativeID("scan=" + std::to_string(i + 1));
    s.setMSLevel(i % 3 == 0 ? 1 : 2);
    if (s.getMSLevel() == 2)
    {
      Precursor prec;
      prec.setMZ(300.0 + static_cast<double>(i));
      prec.setCharge(static_cast<Int>(1 + i % 4));
      s.getPrecursors().push_back(prec);
    }
    for (Size k = 0; k <= i % 7; ++k) { s.emplace_back(150.0 + static_cast<double>(i) + static_cast<double>(k), static_cast<float>(2 * i + k + 1)); }
    run.addSpectrum(s);
  }
  MzPeakFile writer;
  writer.store(tmp, run);

  /// a consumer that keeps the spectra and the size it was told
  struct Keep : Interfaces::IMSDataConsumer
  {
    std::vector<MSSpectrum> spectra;
    Size expected = 0;
    Size chromatograms = 0;
    void consumeSpectrum(SpectrumType& s) override { spectra.push_back(s); }
    void consumeChromatogram(ChromatogramType&) override { ++chromatograms; }
    void setExpectedSize(Size n_spectra, Size) override { expected = n_spectra; }
    void setExperimentalSettings(const ExperimentalSettings&) override {}
  };
  const auto read = [&tmp](const PeakFileOptions& options, const std::vector<Size>* indices)
  {
    MzPeakFile file;
    file.setOptions(options);
    if (indices != nullptr) { file.setSpectrumIndices(*indices); }
    Keep keep;
    file.transform(tmp, &keep);
    return keep;
  };
  // the positions of the spectra of a full read with the same options: the spectra a read of @p indices must give
  const auto expected = [](const std::vector<Size>& all_positions, const std::vector<Size>& indices)
  {
    std::vector<Size> out;
    for (Size k = 0; k < all_positions.size(); ++k)
    {
      if (std::find(indices.begin(), indices.end(), all_positions[k]) != indices.end()) { out.push_back(k); }
    }
    return out;
  };
  std::vector<std::vector<Size>> sets = {
    {},
    {0},
    {n - 1},
    {2999, 5, 5, 2048, 2047, 2046, 100000, 7}, // unsorted, a duplicate, a position past the last spectrum
  };
  sets.emplace_back();
  for (Size i = 0; i < n; i += 7) { sets.back().push_back(i); }
  sets.emplace_back();
  for (Size i = 0; i < n; ++i) { sets.back().push_back(i); }
  for (const int mode : {0, 1, 2, 3}) // all, no MS1 peaks, metadata only, MS2 only
  {
    PeakFileOptions options;
    if (mode == 1) { options.setSkipPeaksMSLevels({1}); }
    if (mode == 2) { options.setFillData(false); }
    if (mode == 3) { options.addMSLevel(2); }
    const Keep full = read(options, nullptr);
    // the position of each spectrum of the full read (MS2 only: two of every three)
    std::vector<Size> positions;
    for (Size i = 0; i < n; ++i)
    {
      if (mode != 3 || i % 3 != 0) { positions.push_back(i); }
    }
    TEST_EQUAL(full.spectra.size(), positions.size())
    ABORT_IF(full.spectra.size() != positions.size())
    for (const std::vector<Size>& indices : sets)
    {
      const Keep part = read(options, &indices);
      const std::vector<Size> want = expected(positions, indices);
      TEST_EQUAL(part.spectra.size(), want.size())
      TEST_EQUAL(part.expected, want.size())
      TEST_EQUAL(part.chromatograms, full.chromatograms)
      ABORT_IF(part.spectra.size() != want.size())
      Size wrong = 0;
      for (Size k = 0; k < want.size(); ++k) { wrong += !(part.spectra[k] == full.spectra[want[k]]); }
      TEST_EQUAL(wrong, 0)
    }
  }
  // load() as well; and clearSpectrumIndices() reads all again
  MzPeakFile file;
  TEST_EQUAL(file.hasSpectrumIndices(), false)
  file.setSpectrumIndices({40, 3, 3, 2500});
  TEST_EQUAL(file.hasSpectrumIndices(), true)
  TEST_EQUAL(file.getSpectrumIndices().size(), 3)
  TEST_EQUAL(file.getSpectrumIndices()[0], 3)
  TEST_EQUAL(file.getSpectrumIndices()[2], 2500)
  PeakMap all, some;
  MzPeakFile().load(tmp, all);
  file.load(tmp, some);
  TEST_EQUAL(some.getNrSpectra(), 3)
  ABORT_IF(some.getNrSpectra() != 3)
  TEST_EQUAL(some[0] == all[3], true)
  TEST_EQUAL(some[1] == all[40], true)
  TEST_EQUAL(some[2] == all[2500], true)
  file.setSpectrumIndices({});
  TEST_EQUAL(file.hasSpectrumIndices(), true)
  file.load(tmp, some);
  TEST_EQUAL(some.getNrSpectra(), 0)
  file.clearSpectrumIndices();
  TEST_EQUAL(file.hasSpectrumIndices(), false)
  file.load(tmp, some);
  TEST_EQUAL(some.getNrSpectra(), n)
}
END_SECTION

#if defined(_OPENMP) && (defined(__linux__) || defined(__APPLE__)) // (the open descriptors are listed in /dev/fd)
START_SECTION([EXTRA] a read of few spectra makes readers only for the threads that decode peaks)
{
  // Every reader holds a descriptor (at least) of the peak member. The descriptors open while the consumer gets the
  // spectrum: a read of one spectrum holds as many with 8 threads as with 1, and a read of a spectrum whose peaks are
  // skipped as many as a read without peaks (none of them makes a reader).
  std::string tmp;
  NEW_TMP_FILE_EXT(tmp, ".mzpeak");
  TEST_EQUAL(registeredTmpFile(tmp), true)
  PeakMap run;
  for (Size i = 0; i < 100; ++i)
  {
    MSSpectrum s;
    s.setRT(1.0 + static_cast<double>(i));
    s.setNativeID("scan=" + std::to_string(i));
    s.setMSLevel(i % 4 == 0 ? 1 : 2);
    s.emplace_back(100.0 + static_cast<double>(i), 1.0f);
    run.addSpectrum(s);
  }
  MzPeakFile().store(tmp, run);
  const auto open_fds = []()
  {
    std::error_code ec;
    Size count = 0;
    for (std::filesystem::directory_iterator it("/dev/fd", ec), end; !ec && it != end; it.increment(ec)) { ++count; }
    return count;
  };
  struct CountFds : MSDataTransformingConsumer
  {
    std::function<Size()> count;
    Size fds = 0;
    void consumeSpectrum(SpectrumType&) override { fds = count(); }
  };
  const auto fds = [&tmp, &open_fds](int threads, const PeakFileOptions& options, Size position)
  {
    omp_set_num_threads(threads);
    MzPeakFile f;
    f.setOptions(options);
    f.setSpectrumIndices({position});
    CountFds consumer;
    consumer.count = open_fds;
    f.transform(tmp, &consumer);
    return consumer.fds;
  };
  const int threads_before = omp_get_max_threads();
  fds(8, PeakFileOptions(), 1); // (warm-up: what the first read of a process opens and keeps)
  TEST_EQUAL(fds(8, PeakFileOptions(), 1), fds(1, PeakFileOptions(), 1))
  PeakFileOptions skip, none;
  skip.setSkipPeaksMSLevels({1});
  none.setFillData(false);
  TEST_EQUAL(fds(8, skip, 0), fds(8, none, 0)) // (position 0: an MS1 spectrum)
  omp_set_num_threads(threads_before);
}
END_SECTION
#endif

START_SECTION([EXTRA] FileHandler preserves independent SRM traces and unique spectrum IDs in mzPeak)
{
  PeakMap input;
  MSSpectrum ordinary;
  ordinary.setRT(1.0);
  ordinary.setNativeID("index=1"); // the old fallback ID of the first synthesized scan
  ordinary.emplace_back(500.0, 3.0f);
  input.addSpectrum(ordinary);

  // Also reserve an existing ID in the generated namespace. Its scan mode is not SRM.
  ordinary.setRT(4.0);
  ordinary.setNativeID("OpenMS_SRM_v1=0:0:transition=1:light");
  input.addSpectrum(ordinary);

  const vector<string> ids{"transition=1:light", "transition=2 heavy", "", ""};
  for (Size i = 0; i < ids.size(); ++i)
  {
    MSChromatogram trace;
    trace.setChromatogramType(ChromatogramSettings::ChromatogramType::SELECTED_REACTION_MONITORING_CHROMATOGRAM);
    trace.setNativeID(ids[i]);
    trace.getPrecursor().setMZ(300.0);
    trace.getProduct().setMZ(100.0);
    trace.emplace_back(2.0, 10.0f + i);
    trace.emplace_back(3.0, 20.0f + i);
    input.addChromatogram(trace);
  }

  string path;
  NEW_TMP_FILE_EXT(path, ".mzpeak");
  FileHandler().storeExperiment(path, input, {FileTypes::MZPEAK});
  PeakMap raw;
  MzPeakFile().load(path, raw);
  ABORT_IF(raw.size() != 2 + 2 * ids.size())
  TEST_STRING_EQUAL(raw[0].getNativeID(), "index=1")
  set<string> names;
  for (const auto& scan : raw) { names.insert(scan.getNativeID()); }
  TEST_EQUAL(names.size(), raw.size())

  PeakMap result;
  FileHandler().loadExperiment(path, result, {FileTypes::MZPEAK});
  ABORT_IF(result.size() != 2)
  TEST_STRING_EQUAL(result[0].getNativeID(), "index=1")
  TEST_STRING_EQUAL(result[1].getNativeID(), ordinary.getNativeID())
  TEST_EQUAL(result.getChromatograms().size(), ids.size())
  ABORT_IF(result.getChromatograms().size() != ids.size())
  for (Size i = 0; i < ids.size(); ++i)
  {
    const auto& trace = result.getChromatograms()[i];
    TEST_STRING_EQUAL(trace.getNativeID(), ids[i])
    ABORT_IF(trace.size() != 2)
    TEST_REAL_SIMILAR(trace.getPrecursor().getMZ(), 300.0)
    TEST_REAL_SIMILAR(trace.getProduct().getMZ(), 100.0)
    TEST_REAL_SIMILAR(trace[0].getRT(), 2.0)
    TEST_REAL_SIMILAR(trace[1].getRT(), 3.0)
    TEST_REAL_SIMILAR(trace[0].getIntensity(), 10.0 + i)
    TEST_REAL_SIMILAR(trace[1].getIntensity(), 20.0 + i)
  }
}
END_SECTION

START_SECTION([EXTRA] store(): the spectrum type of each spectrum round-trips)
{
  // Regression: store() wrote no spectrum type (MS:1000559), so the scan modes were lost and an SRM spectrum was
  // read back as a plain one (FileHandler then did not turn it into a chromatogram)
  using SM = InstrumentSettings::ScanMode;
  PeakMap typed;
  const std::vector<SM> scan_modes = {SM::UNKNOWN, SM::MS1SPECTRUM, SM::SIM, SM::SRM, SM::SRM};
  for (Size i = 0; i < scan_modes.size(); ++i)
  {
    MSSpectrum s;
    s.setRT(1.0 + static_cast<double>(i));
    s.setMSLevel(scan_modes[i] == SM::SRM ? 2 : 1);
    s.setNativeID("scan=" + std::to_string(i + 1));
    s.getInstrumentSettings().setScanMode(scan_modes[i]);
    if (scan_modes[i] == SM::SRM)
    {
      Precursor precursor;
      precursor.setMZ(300.0);
      s.setPrecursors({precursor});
    }
    s.emplace_back(scan_modes[i] == SM::SRM ? 100.0 : 500.0, 5.0f);
    typed.addSpectrum(s);
  }
  // a spectrum type the reader has no scan mode for comes back as the meta value "spectrum type"; it is written again
  MSSpectrum other;
  other.setRT(10.0);
  other.setNativeID("scan=10");
  other.setMetaValue("spectrum type", "MS:1000620"); // PDA spectrum
  other.emplace_back(600.0, 1.0f);
  typed.addSpectrum(other);

  std::string tmp;
  NEW_TMP_FILE_EXT(tmp, ".mzpeak");
  MzPeakFile file;
  file.store(tmp, typed);
  PeakMap exp;
  file.load(tmp, exp);
  TEST_EQUAL(exp.size(), typed.size())
  ABORT_IF(exp.size() != typed.size())
  for (Size i = 0; i < scan_modes.size(); ++i)
  {
    TEST_EQUAL(static_cast<int>(exp[i].getInstrumentSettings().getScanMode()), static_cast<int>(scan_modes[i]))
  }
  TEST_EQUAL(static_cast<int>(exp[5].getInstrumentSettings().getScanMode()), static_cast<int>(SM::UNKNOWN))
  TEST_STRING_EQUAL(exp[5].getMetaValue("spectrum type").toString(), "MS:1000620")

  // loaded through FileHandler, the two SRM spectra (one transition) become a chromatogram, as from mzML
  PeakMap handled;
  FileHandler().loadExperiment(tmp, handled, {FileTypes::MZPEAK});
  TEST_EQUAL(handled.size(), 4)
  TEST_EQUAL(handled.getChromatograms().size(), 1)
  ABORT_IF(handled.getChromatograms().size() != 1)
  TEST_EQUAL(handled.getChromatograms()[0].size(), 2)

  // stored again through FileHandler, the SRM chromatogram is written as SRM spectra (the writer has no chromatograms),
  // so loading the second file rebuilds it instead of losing the transition
  std::string tmp2;
  NEW_TMP_FILE_EXT(tmp2, ".mzpeak");
  FileHandler().storeExperiment(tmp2, handled, {FileTypes::MZPEAK});
  PeakMap reloaded;
  FileHandler().loadExperiment(tmp2, reloaded, {FileTypes::MZPEAK});
  TEST_EQUAL(reloaded.size(), 4)
  TEST_EQUAL(reloaded.getChromatograms().size(), 1)
  ABORT_IF(reloaded.getChromatograms().size() != 1)
  TEST_EQUAL(reloaded.getChromatograms()[0].size(), 2)
  TEST_REAL_SIMILAR(reloaded.getChromatograms()[0][0].getRT(), 4.0)
  TEST_REAL_SIMILAR(reloaded.getChromatograms()[0][1].getRT(), 5.0)
  TEST_REAL_SIMILAR(reloaded.getChromatograms()[0][0].getIntensity(), 5.0)
  TEST_REAL_SIMILAR(reloaded.getChromatograms()[0].getPrecursor().getMZ(), 300.0)
  TEST_REAL_SIMILAR(reloaded.getChromatograms()[0].getProduct().getMZ(), 100.0)
  for (Size i = 1; i < reloaded.size(); ++i) { TEST_TRUE(reloaded[i - 1].getRT() <= reloaded[i].getRT()) }
}
END_SECTION

START_SECTION([EXTRA] store(): the run with the id and default references the mzPeak specification requires (#11071))
{
  std::string tmp;
  NEW_TMP_FILE_EXT(tmp, ".mzpeak");
  MzPeakFile file;
  // an experiment that was not loaded from a file and has no run id: the id is the name of the source file
  PeakMap with_source = reference;
  with_source.setIdentifier("");
  with_source.setLoadedNetFilePath(""); // (setLoadedFilePath() would make it absolute)
  SourceFile source;
  source.setNameOfFile("sample_01.RAW");
  with_source.getSourceFiles() = {source};
  with_source.getInstrument().getSoftware().setVersion("");
  file.store(tmp, with_source);
  std::string text = archiveText(tmp);
  TEST_TRUE(runMeetsSchema(text))
  TEST_EQUAL(text.find("\"accession\":\"\""), std::string::npos) // (no empty accession of the archive)
  std::string run = member(text, "run");
  TEST_TRUE(run.find("\"id\":\"sample_01\"") != std::string::npos)
  TEST_TRUE(run.find("\"default_instrument_configuration_id\":0") != std::string::npos)
  TEST_TRUE(run.find("\"default_data_processing_id\":\"OpenMS_conversion\"") != std::string::npos)
  TEST_TRUE(run.find("\"default_source_file_id\":\"sf0\"") != std::string::npos)
  // the references point at entries of the lists
  TEST_TRUE(member(text, "source_files").find("\"id\":\"sf0\"") != std::string::npos)
  std::string instruments = member(text, "instrument_configuration_list");
  TEST_TRUE(instruments.find("\"id\":0") != std::string::npos)
  TEST_TRUE(instruments.find("\"components\":[]") != std::string::npos)
  TEST_TRUE(instruments.find("\"software_id\":\"so_in_0\"") != std::string::npos)
  TEST_TRUE(member(text, "software_list").find("\"id\":\"so_in_0\",\"version\":\"\"") != std::string::npos) // (required)
  std::string processing = member(text, "data_processing_method_list");
  TEST_TRUE(processing.find("\"id\":\"OpenMS_conversion\"") != std::string::npos)
  TEST_TRUE(processing.find("\"software_id\":\"OpenMS\"") != std::string::npos)
  TEST_TRUE(processing.find("\"order\":1") != std::string::npos)
  TEST_TRUE(processing.find("\"accession\":\"MS:1000530\"") != std::string::npos) // file format conversion
  // the id is read back as a meta value, no accession is made up
  PeakMap exp;
  file.load(tmp, exp);
  TEST_STRING_EQUAL(exp.getIdentifier(), "")
  TEST_STRING_EQUAL(exp.getMetaValue("mzml_run_id").toString(), "sample_01")
  // mzPeak -> mzPeak keeps the run id, whatever the names of the files
  exp.getSourceFiles()[0].setNameOfFile("analysis.tdf");
  exp.setLoadedFilePath("/data/other.mzML.gz");
  file.store(tmp, exp);
  TEST_TRUE(member(archiveText(tmp), "run").find("\"id\":\"sample_01\"") != std::string::npos)
  // "ru_0", which MzMLFile writes for every run, is no run id: the name of the loaded file comes next, then that of the
  // source file
  exp.setMetaValue("mzml_run_id", "ru_0");
  file.store(tmp, exp);
  TEST_TRUE(member(archiveText(tmp), "run").find("\"id\":\"other\"") != std::string::npos)
  exp.setLoadedNetFilePath(""); // (setLoadedFilePath() would make it absolute)
  file.store(tmp, exp);
  TEST_TRUE(member(archiveText(tmp), "run").find("\"id\":\"analysis\"") != std::string::npos)
  exp.getSourceFiles()[0].setNameOfFile("");
  file.store(tmp, exp);
  TEST_TRUE(member(archiveText(tmp), "run").find("\"id\":\"run\"") != std::string::npos)
  // an identifier is the accession, not the run id
  with_source.setIdentifier("PXD000001");
  file.store(tmp, with_source);
  TEST_TRUE(runMeetsSchema(archiveText(tmp)))
  TEST_TRUE(member(archiveText(tmp), "run").find("\"id\":\"sample_01\"") != std::string::npos)
  file.load(tmp, exp);
  TEST_STRING_EQUAL(exp.getIdentifier(), "PXD000001")
  TEST_STRING_EQUAL(exp.getMetaValue("mzml_run_id").toString(), "sample_01")
  // the archive of the reference converter: a run id, no accession
  file.load(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_small.mzpeak"), exp);
  TEST_STRING_EQUAL(exp.getIdentifier(), "")
  TEST_STRING_EQUAL(exp.getMetaValue("mzml_run_id").toString(), "small")
  // mzPeak -> mzML -> mzPeak: the run id survives, and the mzML file gets an accession only if there is one
  for (const std::string accession : {"", "PXD000001"})
  {
    std::string mzml;
    NEW_TMP_FILE_EXT(mzml, ".mzML");
    PeakMap run_in = with_source, run_out;
    run_in.setIdentifier(accession);
    file.store(tmp, run_in);
    file.load(tmp, run_in);
    MzMLFile().store(mzml, run_in);
    MzMLFile().load(mzml, run_out);
    TEST_STRING_EQUAL(run_out.getIdentifier(), accession)
    file.store(tmp, run_out);
    TEST_TRUE(member(archiveText(tmp), "run").find("\"id\":\"sample_01\"") != std::string::npos)
    file.load(tmp, run_out);
    TEST_STRING_EQUAL(run_out.getIdentifier(), accession)
  }
  // a run without a source file: the run is left out (default_source_file_id would have nothing to point at), the lists
  // are still written. A populated experiment, as an in-memory PeakMap would be, with and
  // without an identifier and a start time.
  PeakMap no_source = reference;
  no_source.setIdentifier("");
  no_source.getSourceFiles().clear();
  no_source.setDateTime(DateTime());
  TEST_TRUE(no_source.getNrSpectra() > 0)
  file.store(tmp, no_source);
  text = archiveText(tmp);
  TEST_TRUE(runMeetsSchema(text))
  TEST_EQUAL(text.rfind("\"run\":"), std::string::npos)
  TEST_TRUE(member(text, "instrument_configuration_list").find("\"id\":0") != std::string::npos)
  TEST_TRUE(member(text, "data_processing_method_list").find("\"id\":\"OpenMS_conversion\"") != std::string::npos)
  file.load(tmp, exp);
  TEST_EQUAL(exp.getNrSpectra(), no_source.getNrSpectra())
  no_source.setIdentifier("my_run");
  DateTime zoned;
  zoned.set("2021-10-08T16:01:31");
  no_source.setDateTime(zoned);
  no_source.setMetaValue("mzml_start_time_stamp", "2021-10-08T16:01:31Z");
  file.store(tmp, no_source);
  text = archiveText(tmp);
  TEST_TRUE(runMeetsSchema(text))
  TEST_EQUAL(text.rfind("\"run\":"), std::string::npos)
  file.load(tmp, exp);
  TEST_STRING_EQUAL(exp.getIdentifier(), "my_run") // (the accession does not need the run)
  // the instrument model as its CV term, read back as the instrument name
  PeakMap with_model = reference;
  with_model.getInstrument().setName("LTQ Orbitrap");
  file.store(tmp, with_model);
  TEST_TRUE(runMeetsSchema(archiveText(tmp)))
  TEST_TRUE(member(archiveText(tmp), "instrument_configuration_list").find("\"accession\":\"MS:1000449\"") != std::string::npos)
  file.load(tmp, exp);
  TEST_STRING_EQUAL(exp.getInstrument().getName(), "LTQ Orbitrap")
  // (also if only the model is set)
  with_model.getInstrument().setName("");
  with_model.getInstrument().setModel("LTQ Orbitrap");
  file.store(tmp, with_model);
  TEST_TRUE(member(archiveText(tmp), "instrument_configuration_list").find("\"accession\":\"MS:1000449\"") != std::string::npos)
  // an unknown model: the generic term, which is not read back as a name
  with_model.getInstrument().setModel("");
  file.store(tmp, with_model);
  TEST_TRUE(member(archiveText(tmp), "instrument_configuration_list").find("\"accession\":\"MS:1000031\"") != std::string::npos)
  file.load(tmp, exp);
  TEST_STRING_EQUAL(exp.getInstrument().getName(), "")
  // the instrument's software: its term and version, the vendor's term, a tool without a term, and an unknown one
  const std::vector<std::pair<std::string, std::string>> software = {
    {"Xcalibur", "\"version\":\"1.1\",\"parameters\":[{\"accession\":\"MS:1000532\""},
    {"Bruker", "\"version\":\"1.1\",\"parameters\":[{\"accession\":\"MS:1000692\""},
    {"my tool", "\"accession\":\"MS:1000799\",\"name\":\"custom unreleased software tool\",\"value\":\"my tool\""},
    {"", "\"accession\":\"MS:1001455\""}};
  with_model.getInstrument().getSoftware().setVersion("1.1");
  for (const auto& [name, written] : software)
  {
    with_model.getInstrument().getSoftware().setName(name);
    file.store(tmp, with_model);
    TEST_TRUE(member(archiveText(tmp), "software_list").find(written) != std::string::npos)
  }
  // a name that is not UTF-8 (0xFC is Latin-1 for u umlaut) does not make the archive unreadable
  PeakMap latin1 = with_source;
  latin1.getSourceFiles()[0].setNameOfFile("lat\xfcn.RAW");
  file.store(tmp, latin1);
  file.load(tmp, exp);
  TEST_STRING_EQUAL(exp.getMetaValue("mzml_run_id").toString(), "lat?n")
  TEST_STRING_EQUAL(exp.getSourceFiles().at(0).getNameOfFile(), "lat?n.RAW")
  // a start time with a negative offset is written as it is; one whose date and time differ from the run's is not
  PeakMap timed = reference;
  DateTime start;
  start.set("2021-10-08T16:01:31");
  timed.setDateTime(start);
  timed.setMetaValue("mzml_start_time_stamp", "2021-10-08T16:01:31.867-07:00");
  file.store(tmp, timed);
  TEST_TRUE(runMeetsSchema(archiveText(tmp)))
  TEST_TRUE(member(archiveText(tmp), "run").find("\"start_time\":\"2021-10-08T16:01:31.867-07:00\"") != std::string::npos)
  timed.setMetaValue("mzml_start_time_stamp", "2020-01-01T00:00:00Z");
  file.store(tmp, timed);
  TEST_EQUAL(member(archiveText(tmp), "run").find("\"start_time\""), std::string::npos)
  // a malformed stamp is not written: an offset out of range, text before the zone, an empty fraction, text after it
  for (const std::string bad : {"2021-10-08T16:01:31+99:99", "2021-10-08T16:01:31+14:01", "2021-10-08T16:01:31-07:60",
                                "2021-10-08T16:01:31+07x00", "2021-10-08T16:01:31+0700", "2021-10-08T16:01:31",
                                "2021-10-08T16:01:31garbageZ", "2021-10-08T16:01:31.Z", "2021-10-08T16:01:31Zx",
                                "2021-10-08T16:01:31+07:00x"})
  {
    timed.setMetaValue("mzml_start_time_stamp", bad);
    file.store(tmp, timed);
    TEST_EQUAL(member(archiveText(tmp), "run").find("\"start_time\""), std::string::npos)
  }
  // the bounds themselves are valid
  timed.setMetaValue("mzml_start_time_stamp", "2021-10-08T16:01:31+14:00");
  file.store(tmp, timed);
  TEST_TRUE(member(archiveText(tmp), "run").find("\"start_time\":\"2021-10-08T16:01:31+14:00\"") != std::string::npos)
  // reading: a start time with a malformed zone keeps its time, but not the timestamp, as MzMLFile would write it as it is
  const std::vector<std::pair<std::string, std::string>> zones = {{"+14:00", "+14:00"}, {"z", "Z"}, {"+1400", ""}};
  for (const auto& [zone, kept] : zones)
  {
    std::unique_ptr<TempDir> dir;
    const std::string run_dir = ZipArchiveFile::unzipDirectory(tmp, dir);
    std::string index = archiveText(run_dir + "/mzpeak_index.json");
    index.replace(index.rfind("+14:00"), 6, zone);
    std::ofstream(run_dir + "/mzpeak_index.json", std::ios::binary) << index;
    file.load(run_dir, exp);
    TEST_STRING_EQUAL(exp.getDateTime().get(), "2021-10-08 16:01:31")
    TEST_STRING_EQUAL(exp.getMetaValue("mzml_start_time_stamp", "").toString(), kept.empty() ? "" : "2021-10-08T16:01:31" + kept)
  }
}
END_SECTION

START_SECTION((void transform(const std::string& filename, Interfaces::IMSDataConsumer* consumer)))
{
  PeakMap exp;
  MSDataTransformingConsumer consumer;
  consumer.setSpectraProcessingFunc([&exp](MSSpectrum& s) { exp.addSpectrum(s); });
  MzPeakFile file;
  file.transform(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak"), &consumer);
  compareSpectra(reference, exp);
  // with options, and through FileHandler (which forwards to the consumer)
  exp.clear(true);
  FileHandler fh;
  fh.getOptions().addMSLevel(1);
  fh.transformExperiment(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak"), &consumer, {FileTypes::MZPEAK});
  Size ms1 = 0;
  for (const MSSpectrum& s : reference) { ms1 += s.getMSLevel() == 1; }
  TEST_EQUAL(exp.getNrSpectra(), ms1)
  // the peaks of a skipped MS level are not read, the spectra stay
  exp.clear(true);
  fh.getOptions() = PeakFileOptions();
  fh.getOptions().setSkipPeaksMSLevels({2});
  fh.transformExperiment(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak"), &consumer, {FileTypes::MZPEAK});
  TEST_EQUAL(exp.getNrSpectra(), reference.getNrSpectra())
  ABORT_IF(exp.getNrSpectra() != reference.getNrSpectra())
  for (Size i = 0; i < exp.size(); ++i)
  {
    TEST_EQUAL(exp[i].getMSLevel(), reference[i].getMSLevel())
    TEST_EQUAL(exp[i].size(), reference[i].getMSLevel() == 2 ? 0 : reference[i].size())
  }
  // ... and by MzPeakFile itself (FileHandler would clear them as well)
  exp.clear(true);
  file.getOptions().setSkipPeaksMSLevels({2});
  file.transform(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak"), &consumer);
  file.getOptions() = PeakFileOptions();
  TEST_EQUAL(exp.getNrSpectra(), reference.getNrSpectra())
  ABORT_IF(exp.getNrSpectra() != reference.getNrSpectra())
  for (Size i = 0; i < exp.size(); ++i)
  {
    TEST_EQUAL(exp[i].size(), reference[i].getMSLevel() == 2 ? 0 : reference[i].size())
  }
  TEST_EXCEPTION(Exception::NullPointer, file.transform(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak"), nullptr))
}
END_SECTION

START_SECTION([EXTRA] reads of one archive at the same time share it; a store() in between is seen)
{
  // A read of an archive while another read of it runs shares that read's open archive (and its metadata): the
  // spectra must be those of a read on its own, whatever the options of either read.
  std::string path;
  NEW_TMP_FILE_EXT(path, ".mzpeak");
  std::filesystem::copy_file(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_small.mzpeak"), path, std::filesystem::copy_options::overwrite_existing);
  PeakMap full, meta;
  MzPeakFile file;
  file.load(path, full);
  MzPeakFile meta_file;
  meta_file.getOptions().setFillData(false);
  meta_file.load(path, meta);
  TEST_EQUAL(full.getNrSpectra(), 48)
  ABORT_IF(full.getNrSpectra() != 48 || meta.getNrSpectra() != 48)
  const auto same = [](const PeakMap& a, const PeakMap& b)
  {
    if (a.getNrSpectra() != b.getNrSpectra() || a.getNrChromatograms() != b.getNrChromatograms()) { return false; }
    for (Size i = 0; i < a.getNrSpectra(); ++i)
    {
      if (!(a[i] == b[i])) { return false; }
    }
    for (Size i = 0; i < a.getNrChromatograms(); ++i)
    {
      if (!(a.getChromatograms()[i] == b.getChromatograms()[i])) { return false; }
    }
    return true;
  };

  // from inside the consumer of a transform of the same archive (as a metadata pass beside a streamed read)
  {
    PeakMap outer, inner_meta, inner_full;
    MSDataTransformingConsumer consumer;
    consumer.setSpectraProcessingFunc([&](MSSpectrum& s)
    {
      if (outer.empty())
      {
        meta_file.load(path, inner_meta);
        MSDataTransformingConsumer inner;
        inner.setSpectraProcessingFunc([&inner_full](MSSpectrum& t) { inner_full.addSpectrum(t); });
        inner.setChromatogramProcessingFunc([&inner_full](MSChromatogram& c) { inner_full.addChromatogram(c); });
        MzPeakFile().transform(path, &inner);
      }
      outer.addSpectrum(s);
    });
    consumer.setChromatogramProcessingFunc([&outer](MSChromatogram& c) { outer.addChromatogram(c); });
    file.transform(path, &consumer);
    TEST_EQUAL(same(outer, full), true)
    TEST_EQUAL(same(inner_full, full), true)
    TEST_EQUAL(same(inner_meta, meta), true)
  }

  // on other threads, with full and metadata-only reads at once
  {
    constexpr Size threads = 4, rounds = 5;
    std::vector<std::string> errors(threads); // (what went wrong on each thread: TEST_* only on this one)
    std::vector<std::thread> pool;
    for (Size t = 0; t < threads; ++t)
    {
      pool.emplace_back([&, t]()
      {
#ifdef _OPENMP
        // (a few decode threads each: every read sizes its readers to the open-file limit as if it were the only one)
        omp_set_num_threads(2);
#endif
        MzPeakFile f;
        f.getOptions().setFillData(t % 2 == 0);
        for (Size r = 0; r < rounds && errors[t].empty(); ++r)
        {
          PeakMap got;
          try { f.load(path, got); }
          catch (const Exception::BaseException& e) { errors[t] = std::string("round ") + std::to_string(r) + ": " + e.what(); }
          catch (const std::exception& e) { errors[t] = std::string("round ") + std::to_string(r) + ": " + e.what(); }
          if (errors[t].empty() && !same(got, t % 2 == 0 ? full : meta))
          {
            errors[t] = "round " + std::to_string(r) + ": other spectra (" + std::to_string(got.getNrSpectra()) + ")";
          }
        }
      });
    }
    for (std::thread& t : pool) { t.join(); }
    for (Size t = 0; t < threads; ++t) { TEST_STRING_EQUAL(errors[t], "") }
  }

#ifndef _WIN32 // (symbolic links need privileges there)
  // a read through a symbolic link that is pointed elsewhere while the read runs: a read of the file it pointed to
  // shares that read's archive, and must still get this file's spectra (not those of the link's new target)
  {
    std::string other_path, link;
    NEW_TMP_FILE_EXT(other_path, ".mzpeak");
    NEW_TMP_FILE(link)
    link += ".mzpeak"; // (removed below: END_TEST would find the link's target removed already, and skip the link)
    PeakMap two;
    two.addSpectrum(reference[0]);
    two.addSpectrum(reference[1]);
    file.store(other_path, two);
    const auto point = [&link](const std::string& target)
    {
      const std::string tmp_link = link + ".new";
      std::filesystem::remove(tmp_link);
      std::filesystem::create_symlink(std::filesystem::absolute(target), tmp_link);
      std::filesystem::rename(tmp_link, link); // (as ln -sfn)
    };
    point(path);
    PeakMap outer, inner;
    std::string error;
    MSDataTransformingConsumer consumer;
    consumer.setSpectraProcessingFunc([&](MSSpectrum& s)
    {
      if (outer.empty())
      {
        point(other_path);
        try { file.load(path, inner); }
        catch (const Exception::BaseException& e) { error = e.what(); }
        catch (const std::exception& e) { error = e.what(); }
        point(path); // (back, for the chromatograms the transform reads after the spectra)
      }
      outer.addSpectrum(s);
    });
    consumer.setChromatogramProcessingFunc([&outer](MSChromatogram& c) { outer.addChromatogram(c); });
    file.transform(link, &consumer);
    TEST_STRING_EQUAL(error, "")
    TEST_EQUAL(inner.getNrSpectra(), 48)
    TEST_EQUAL(same(inner, full), true)
    TEST_EQUAL(same(outer, full), true)
    std::filesystem::remove(link);
    std::filesystem::remove(other_path);
  }
#endif

  // a store() to the archive between two loads is seen by the second, also while a read of the archive that started
  // before the store() still runs (it holds the old archive, which the second load must not share)
  PeakMap two;
  two.addSpectrum(reference[0]);
  two.addSpectrum(reference[1]);
  file.store(path, two);
  PeakMap got;
  file.load(path, got);
  TEST_EQUAL(got.getNrSpectra(), 2)
#ifndef _WIN32 // (Windows does not replace a file that a reader holds open)
  std::filesystem::copy_file(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_small.mzpeak"), path, std::filesystem::copy_options::overwrite_existing);
  {
    PeakMap outer, inner;
    MSDataTransformingConsumer consumer;
    consumer.setSpectraProcessingFunc([&](MSSpectrum& s)
    {
      // (the 48 spectra are one batch: decoded before the consumer sees the first, so the transform reads nothing more)
      if (outer.empty())
      {
        file.store(path, two);
        file.load(path, inner);
      }
      outer.addSpectrum(s);
    });
    file.transform(path, &consumer);
    TEST_EQUAL(outer.getNrSpectra(), 48)
    TEST_EQUAL(inner.getNrSpectra(), 2)
    ABORT_IF(inner.getNrSpectra() != 2)
    TEST_STRING_EQUAL(inner[1].getNativeID(), reference[1].getNativeID())
  }
#endif
  std::filesystem::remove(path);
}
END_SECTION

START_SECTION([EXTRA] an archive replaced while a transform() of it runs: the read fails instead of mixing two files)
{
  // The metadata map is read before the consumer gets the experiment's size; the rest of each spectrum's metadata and
  // the peaks are read with the first batch, from members opened again by the archive's path. An archive replaced in
  // between (here by the consumer, as by any other writer) must fail the read. Without the check, a new file laid out
  // like the old one (the same lengths: here only the filter strings' first letter differs) gave the old file's spectra
  // with the new file's filter strings, without an error; another one, a Parquet error about the page headers.
#ifndef _WIN32 // (Windows does not replace a file that a reader holds open)
  std::string path;
  NEW_TMP_FILE_EXT(path, ".mzpeak");
  const auto run = [](const std::string& id, const std::string& filter, double rt, double mz)
  {
    PeakMap exp;
    for (Size i = 0; i < 40; ++i)
    {
      MSSpectrum s;
      s.setRT(rt + static_cast<double>(i));
      s.setNativeID(id + std::to_string(i));
      s.setMSLevel(1);
      s.setMetaValue("filter string", filter + std::to_string(i));
      s.emplace_back(mz + static_cast<double>(i), 1.0f);
      exp.addSpectrum(s);
    }
    return exp;
  };
  const PeakMap first = run("scan=", "FTMS + p NSI Full ms ", 10.0, 100.0);
  const PeakMap same_layout = run("scan=", "ITMS + p NSI Full ms ", 10.0, 100.0);
  const PeakMap other_layout = run("other=", "ITMS + c NSI Full ms ", 5000.0, 900.0);
  struct Replacing : MSDataTransformingConsumer
  {
    std::function<void()> replace;
    void setExpectedSize(Size spectra, Size chromatograms) override
    {
      MSDataTransformingConsumer::setExpectedSize(spectra, chromatograms);
      replace();
    }
  };
  MzPeakFile file;
  for (const PeakMap* second : {&same_layout, &other_layout})
  {
    for (const bool peaks : {true, false})
    {
      file.store(path, first);
      PeakMap got;
      Replacing consumer;
      consumer.replace = [&path, second]() { MzPeakFile().store(path, *second); };
      consumer.setSpectraProcessingFunc([&got](MSSpectrum& s) { got.addSpectrum(s); });
      file.getOptions().setFillData(peaks);
      std::string error;
      try { file.transform(path, &consumer); }
      catch (const Exception::BaseException& e) { error = e.what(); }
      Size mixed = 0; // (spectra of the first file with the filter string of the second)
      for (const MSSpectrum& s : got) { mixed += s.getMetaValue("filter string").toString().rfind("ITMS", 0) == 0; }
      TEST_EQUAL(mixed, 0)
      TEST_EQUAL(got.getNrSpectra(), 0)
      TEST_EQUAL(error.find("changed while it was being read") != std::string::npos, true)
    }
  }
  file.getOptions() = PeakFileOptions();
  // a read that is not disturbed reads the archive that is there now
  PeakMap now;
  file.load(path, now);
  TEST_EQUAL(now.getNrSpectra(), 40)
  ABORT_IF(now.getNrSpectra() != 40)
  TEST_STRING_EQUAL(now[0].getNativeID(), "other=0")
  TEST_STRING_EQUAL(now[0].getMetaValue("filter string").toString(), "ITMS + c NSI Full ms 0")
  std::filesystem::remove(path);
#endif
}
END_SECTION

START_SECTION([EXTRA] an archive written to in place while a transform() of it runs: the read fails; one renamed over it does not)
{
  // After the first batch, the reader of the one decoding thread (made with the first spectrum) reads the later
  // batches from the members it holds open and opens nothing by the archive's path. Another file renamed over the path
  // (as store() writes one) leaves it the file it opened; a write to that file in place (a copy over it, as
  // std::filesystem::copy_file with overwrite_existing does) gives it its new bytes, and must fail the read. Three
  // batches, so that the third is decoded after the consumer changed the file, whenever the second was; 256 peaks per
  // spectrum, so that the third batch is the second row group (the writer ends a row group at 2^20 points), which the
  // reader reads after the change. One thread: with more, a thread that got no spectrum of the first batch makes its
  // reader in a later one, by the path, which fails the read after a rename as well (see the class documentation).
#ifdef _OPENMP
  struct OneThread // (the thread count before is restored at the section's end, also after an ABORT_IF)
  {
    const int before = omp_get_max_threads();
    OneThread() { omp_set_num_threads(1); }
    ~OneThread() { omp_set_num_threads(before); }
  } one_thread;
#endif
  std::string path;
  NEW_TMP_FILE_EXT(path, ".mzpeak");
  const Size n = 5000, peaks = 256;
  PeakMap many = filteredRun(n, "FTMS + p NSI Full ms ");
  for (MSSpectrum& s : many)
  {
    for (Size k = 1; k < peaks; ++k) { s.emplace_back(s[0].getMZ() + 0.001 * static_cast<double>(k), 1.0f); }
  }
  MzPeakFile file;
  file.store(path, many);
  // written to in place: the same file with another modification time (a write that keeps the inode changes it)
  {
    Size got = 0;
    bool touched = false;
    std::string error;
    MSDataTransformingConsumer consumer;
    consumer.setSpectraProcessingFunc([&](MSSpectrum&)
    {
      if (got++ == 0)
      {
        std::error_code ec;
        const std::filesystem::file_time_type mtime = std::filesystem::last_write_time(path, ec);
        if (!ec) { std::filesystem::last_write_time(path, mtime + std::chrono::hours(1), ec); }
        touched = !ec;
      }
    });
    try { file.transform(path, &consumer); }
    catch (const Exception::BaseException& e) { error = e.what(); }
    if (touched)
    {
      TEST_EQUAL(error.find("changed while it was being read") != std::string::npos, true)
      TEST_EQUAL(got < n, true)
    }
    else { STATUS("the modification time of the open archive cannot be set here: not checked") }
  }
#ifndef _WIN32 // (Windows does not replace a file that a reader holds open)
  // another file renamed over the path: the read gives the spectra of the file it opened, the last ones (the second
  // row group) read after the rename
  {
    Size got = 0;
    MSSpectrum last;
    std::string error;
    MSDataTransformingConsumer consumer;
    consumer.setSpectraProcessingFunc([&](MSSpectrum& s)
    {
      if (got++ == 0) { MzPeakFile().store(path, filteredRun(3, "ITMS + c NSI Full ms ")); }
      last = s;
    });
    try { file.transform(path, &consumer); }
    catch (const Exception::BaseException& e) { error = e.what(); }
    TEST_STRING_EQUAL(error, "")
    TEST_EQUAL(got, n)
    TEST_STRING_EQUAL(last.getNativeID(), many[n - 1].getNativeID())
    TEST_EQUAL(last.size(), peaks)
    ABORT_IF(last.size() != peaks)
    TEST_REAL_SIMILAR(last.front().getMZ(), many[n - 1].front().getMZ())
    TEST_REAL_SIMILAR(last.back().getMZ(), many[n - 1].back().getMZ())
  }
#endif
  std::filesystem::remove(path);
}
END_SECTION

START_SECTION([EXTRA] a read that fails after its progress display started ends it)
{
  // The depth of the progress displays is shared by all loggers of the process: a display a failed read leaves open
  // would indent every later one. Each display started is recorded with its depth.
  std::string path;
  NEW_TMP_FILE_EXT(path, ".mzpeak");
  const PeakMap first = filteredRun(40, "FTMS + p NSI Full ms ");
  MzPeakFile().store(path, first);
  MzPeakFile file;
  HookedProgress* progress = new HookedProgress;
  file.setLogger(progress); // (owned by file)
  // a consumer that throws
  struct Throwing : MSDataTransformingConsumer
  {
    void consumeSpectrum(SpectrumType&) override { throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "stop here", "0"); }
  };
  Throwing throwing;
  TEST_EXCEPTION(Exception::InvalidValue, file.transform(path, &throwing))
  PeakMap exp;
  file.load(path, exp);
  TEST_EQUAL(progress->starts.size(), 2)
  ABORT_IF(progress->starts.size() != 2)
  TEST_EQUAL(progress->starts[1], progress->starts[0])
#ifndef _WIN32 // (Windows does not replace a file that a reader holds open)
  // an archive replaced once the display started (here by the display, as by any other writer), with one of the same
  // layout (only the filter strings' first letter differs): the read fails where it checks the archive, in load()
  // after the spectra were decoded, in transform() after the first batch
  const PeakMap same_layout = filteredRun(40, "ITMS + p NSI Full ms ");
  progress->at_start = [&path, &same_layout] { MzPeakFile().store(path, same_layout); };
  TEST_EXCEPTION(Exception::ParseError, file.load(path, exp))
  TEST_EQUAL(progress->ran, true)
  MzPeakFile().store(path, first);
  progress->at_start = [&path, &same_layout] { MzPeakFile().store(path, same_layout); };
  MSDataTransformingConsumer consumer;
  TEST_EXCEPTION(Exception::ParseError, file.transform(path, &consumer))
  TEST_EQUAL(progress->ran, true)
  file.load(path, exp);
  TEST_EQUAL(progress->starts.size(), 5)
  for (const int depth : progress->starts) { TEST_EQUAL(depth, progress->starts[0]) }
#endif
  std::filesystem::remove(path);
}
END_SECTION

START_SECTION([EXTRA] a load() whose archive is replaced after its spectra leaves no spectra in the experiment)
{
  // load() reads the chromatograms after the spectra, from a member opened again by the archive's path: an archive
  // replaced in between (here by the progress display, which ends between the two) fails the load before the
  // experiment gets the spectra of one file and the chromatograms of another
#ifndef _WIN32 // (Windows does not replace a file that a reader holds open)
  std::string path;
  NEW_TMP_FILE_EXT(path, ".mzpeak");
  MzPeakFile().store(path, filteredRun(40, "FTMS + p NSI Full ms "));
  const PeakMap other = filteredRun(30, "ITMS + c NSI Full ms ");
  MzPeakFile file;
  HookedProgress* progress = new HookedProgress;
  file.setLogger(progress); // (owned by file)
  progress->at_end = [&path, &other] { MzPeakFile().store(path, other); };
  PeakMap exp;
  TEST_EXCEPTION(Exception::ParseError, file.load(path, exp))
  TEST_EQUAL(progress->ran, true)
  TEST_EQUAL(exp.getNrSpectra(), 0)
  TEST_EQUAL(exp.getNrChromatograms(), 0)
  // the next load reads the archive that is there now
  file.load(path, exp);
  TEST_EQUAL(exp.getNrSpectra(), 30)
  std::filesystem::remove(path);
#endif
}
END_SECTION

START_SECTION([EXTRA] load(): the spectra and the chromatograms are read with the options at the start of the call)
{
  // MzPeakFile_chromatogram_precursor.mzpeak: MzPeakFile_1.mzpeak with the four chromatogram members of
  // MzPeakFile_small.mzpeak (its TIC) added with pyarrow, the member checksums of the index updated. The two precursor
  // facets, empty there, got one row each with their schemas: the TIC's precursor has the isolation window target m/z
  // 400 and the selected ion m/z 401. (The writer stores no chromatograms.)
  const std::string path = OPENMS_GET_TEST_DATA_PATH("MzPeakFile_chromatogram_precursor.mzpeak");
  PeakMap exp;
  MzPeakFile file;
  file.load(path, exp);
  compareSpectra(reference, exp);
  TEST_EQUAL(exp.getNrChromatograms(), 1)
  ABORT_IF(exp.getNrChromatograms() != 1)
  TEST_REAL_SIMILAR(exp.getChromatograms()[0].getPrecursor().getMZ(), 401.0)
  file.getOptions().setPrecursorMZSelectedIon(false);
  file.load(path, exp);
  ABORT_IF(exp.getNrChromatograms() != 1)
  TEST_REAL_SIMILAR(exp.getChromatograms()[0].getPrecursor().getMZ(), 400.0)
  // a progress display may run any code, also code that changes the options while a load runs: the chromatograms,
  // read after the spectra, are read with the options of the call's start as well
  file.getOptions() = PeakFileOptions();
  HookedProgress* progress = new HookedProgress;
  file.setLogger(progress); // (owned by file)
  progress->at_start = [&file] { file.getOptions().setPrecursorMZSelectedIon(false); };
  file.load(path, exp);
  TEST_EQUAL(progress->ran, true)
  TEST_EQUAL(file.getOptions().getPrecursorMZSelectedIon(), false)
  ABORT_IF(exp.getNrChromatograms() != 1)
  TEST_REAL_SIMILAR(exp.getChromatograms()[0].getPrecursor().getMZ(), 401.0)
  // the next load starts with the option changed
  file.load(path, exp);
  ABORT_IF(exp.getNrChromatograms() != 1)
  TEST_REAL_SIMILAR(exp.getChromatograms()[0].getPrecursor().getMZ(), 400.0)
}
END_SECTION

START_SECTION([EXTRA] FileHandler type detection and loading)
{
  TEST_EQUAL(FileHandler::getTypeByFileName("x.mzpeak"), FileTypes::MZPEAK)
  TEST_EQUAL(FileHandler::getType(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak")), FileTypes::MZPEAK)
  TEST_EQUAL(FileHandler::getType(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_small.mzpeak")), FileTypes::MZPEAK)
  TEST_STRING_EQUAL(FileTypes::typeToName(FileTypes::MZPEAK), "mzpeak")
  PeakMap exp;
  FileHandler fh;
  fh.getOptions().addMSLevel(2);
  fh.loadExperiment(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak"), exp, {FileTypes::MZPEAK});
  Size ms2 = 0;
  for (const MSSpectrum& s : reference) { ms2 += s.getMSLevel() == 2; }
  TEST_EQUAL(exp.getNrSpectra(), ms2)
  TEST_EQUAL(exp.getSourceFiles().size(), 1) // rewritten by FileHandler
}
END_SECTION

START_SECTION([EXTRA] a file of the reference implementation)
{
  // MzPeakFile_small.mzpeak: test/files/small.mzpeak of https://github.com/OpenMS/mzpeak (written by the Rust reference
  // implementation from the small.mzML of ProteoWizard: 48 profile spectra of a Thermo LTQ FT, 5 s to 9 min). The
  // values are those the library's own tests (spectra_test.cpp) check.
  PeakMap exp;
  MzPeakFile file;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_small.mzpeak"), exp);
  TEST_EQUAL(exp.getNrSpectra(), 48)
  ABORT_IF(exp.getNrSpectra() != 48)
  // (the reference writer drops the zero-intensity points of the profile spectra: 13589 of the 19913 of spectrum 0 remain)
  TEST_EQUAL(exp[0].size(), 13589)
  TEST_EQUAL(exp[1].size(), 18177)
  TEST_EQUAL(exp[7].size(), 10329)
  TEST_REAL_SIMILAR(exp[0][8].getMZ(), 204.7593349)
  TEST_EQUAL(exp[0].getMSLevel(), 1)
  TEST_REAL_SIMILAR(exp[0].getRT(), 0.2961) // seconds: the file stores 0.004935 minutes
  TEST_EQUAL(static_cast<int>(exp[0].getType()), static_cast<int>(SpectrumSettings::SpectrumType::PROFILE))
  TEST_EQUAL(static_cast<int>(exp[0].getInstrumentSettings().getPolarity()), static_cast<int>(IonSource::Polarity::POSITIVE))
  TEST_STRING_EQUAL(exp[0].getNativeID(), "controllerType=0 controllerNumber=1 scan=1")
  Size ms2 = 0;
  for (const MSSpectrum& s : exp) { ms2 += s.getMSLevel() == 2; }
  TEST_EQUAL(ms2, 34)
  // the first MS2 spectrum (scan=3): CID at 35 eV of 810.79 m/z, isolation window +-1
  TEST_EQUAL(exp[2].getMSLevel(), 2)
  TEST_STRING_EQUAL(exp[2].getNativeID(), "controllerType=0 controllerNumber=1 scan=3")
  TEST_REAL_SIMILAR(exp[2].getRT(), 0.011218333333 * 60.0)
  // the scans facet's filter_string, as MzMLHandler keeps MS:1000512
  TEST_STRING_EQUAL(exp[0].getMetaValue("filter string").toString(), "FTMS + p ESI Full ms [200.00-2000.00]")
  TEST_STRING_EQUAL(exp[2].getMetaValue("filter string").toString(), "ITMS + c ESI d Full ms2 810.79@cid35.00 [210.00-1635.00]")
  TEST_EQUAL(exp[2].getPrecursors().size(), 1)
  ABORT_IF(exp[2].getPrecursors().empty())
  TEST_REAL_SIMILAR(exp[2].getPrecursors()[0].getMZ(), 810.79)
  TEST_REAL_SIMILAR(exp[2].getPrecursors()[0].getIntensity(), 1.994039182404e06)
  TEST_REAL_SIMILAR(exp[2].getPrecursors()[0].getIsolationWindowLowerOffset(), 1.0)
  TEST_REAL_SIMILAR(exp[2].getPrecursors()[0].getIsolationWindowUpperOffset(), 1.0)
  TEST_EQUAL(exp[2].getPrecursors()[0].getActivationMethods().count(Precursor::ActivationMethod::CID), 1)
  // MS:1000045 collision energy is the meta value "collision energy", as MzMLHandler keeps it (the member is MS:1000509)
  TEST_EQUAL(exp[2].getPrecursors()[0].metaValueExists("collision energy"), true)
  TEST_REAL_SIMILAR(double(exp[2].getPrecursors()[0].getMetaValue("collision energy")), 35.0)
  TEST_REAL_SIMILAR(exp[2].getPrecursors()[0].getActivationEnergy(), 0.0)
  // the scan windows and the scan's CV and user parameters (as meta values named after the term). The OpenMS writer
  // stores none of these, so only a file of the reference writer reaches the readers of the scans facet's lists.
  TEST_EQUAL(exp[0].getInstrumentSettings().getScanWindows().size(), 1)
  TEST_EQUAL(exp[2].getInstrumentSettings().getScanWindows().size(), 1)
  ABORT_IF(exp[0].getInstrumentSettings().getScanWindows().empty() || exp[2].getInstrumentSettings().getScanWindows().empty())
  TEST_REAL_SIMILAR(exp[0].getInstrumentSettings().getScanWindows()[0].begin, 200.0)
  TEST_REAL_SIMILAR(exp[0].getInstrumentSettings().getScanWindows()[0].end, 2000.0)
  TEST_REAL_SIMILAR(exp[2].getInstrumentSettings().getScanWindows()[0].begin, 210.0)
  TEST_REAL_SIMILAR(exp[2].getInstrumentSettings().getScanWindows()[0].end, 1635.0)
  TEST_STRING_EQUAL(exp[0].getMetaValue("mass resolving power").toString(), "100000") // MS:1000800
  TEST_EQUAL(exp[2].metaValueExists("mass resolving power"), false)
  TEST_STRING_EQUAL(exp[2].getMetaValue("[Thermo Trailer Extra]Monoisotopic M/Z:").toString(), "0")
  TEST_EQUAL(exp.getChromatograms().size(), 1)
  ABORT_IF(exp.getChromatograms().empty())
  TEST_STRING_EQUAL(exp.getChromatograms()[0].getNativeID(), "TIC")
  TEST_EQUAL(exp.getChromatograms()[0].size(), 48)
  TEST_EQUAL(static_cast<int>(exp.getChromatograms()[0].getChromatogramType()), static_cast<int>(ChromatogramSettings::ChromatogramType::TOTAL_ION_CURRENT_CHROMATOGRAM))
  TEST_REAL_SIMILAR(exp.getChromatograms()[0][0].getRT(), 0.2961)
  // the run's start time (ISO 8601 with zone: "2005-07-20T19:44:22Z") and source file (by its CV terms)
  TEST_STRING_EQUAL(exp.getDateTime().get(), "2005-07-20 19:44:22")
  TEST_EQUAL(exp.getSourceFiles().size(), 1)
  ABORT_IF(exp.getSourceFiles().size() != 1)
  TEST_STRING_EQUAL(exp.getSourceFiles()[0].getNameOfFile(), "small.RAW")
  TEST_STRING_EQUAL(exp.getSourceFiles()[0].getFileType(), "Thermo RAW format")
  TEST_STRING_EQUAL(exp.getSourceFiles()[0].getNativeIDType(), "Thermo nativeID format")
  TEST_STRING_EQUAL(exp.getSourceFiles()[0].getNativeIDTypeAccession(), "MS:1000768")
  TEST_STRING_EQUAL(exp.getSourceFiles()[0].getChecksum(), "b43e9286b40e8b5dbc0dfa2e428495769ca96a96")
  // FileHandler with rewrite_source_file (and no hash): the source file is the archive, without the checksum recorded
  // for small.RAW
  FileHandler().loadExperiment(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_small.mzpeak"), exp, {FileTypes::MZPEAK}, ProgressLogger::NONE, true, false);
  TEST_EQUAL(exp.getSourceFiles().size(), 1)
  ABORT_IF(exp.getSourceFiles().size() != 1)
  TEST_STRING_EQUAL(exp.getSourceFiles()[0].getNameOfFile(), "MzPeakFile_small.mzpeak")
  TEST_STRING_EQUAL(exp.getSourceFiles()[0].getChecksum(), "")
}
END_SECTION

START_SECTION([EXTRA] the chunked layout of the reference implementation)
{
  // MzPeakFile_small_chunked.mzpeak: test/files/small.chunked.mzpeak of https://github.com/okohlbacher/mzpeak-openms,
  // the chunked twin of MzPeakFile_small.mzpeak: m/z delta encoded in chunks with null marking, intensities with nulls
  // read as zero. m/z chunks with nulls take the decoder's Arrow path (null marking maps the decoded chunk first); all
  // other chunks, intensity chunks with nulls included, are read from the Arrow buffers directly. Both paths must give
  // the peaks of the point layout: exactly, except the m/z the null
  // marking reconstructs for a zero-intensity point, which depends on where the chunks end (16 points of the file,
  // up to 4e-6 off).
  PeakMap point, chunked;
  MzPeakFile file;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_small.mzpeak"), point);
  file.load(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_small_chunked.mzpeak"), chunked);
  TEST_EQUAL(chunked.getNrSpectra(), 48)
  ABORT_IF(chunked.getNrSpectra() != point.getNrSpectra())
  Size peaks = 0, differ = 0, reconstructed = 0;
  for (Size i = 0; i < point.getNrSpectra(); ++i)
  {
    TEST_EQUAL(chunked[i].size(), point[i].size())
    if (chunked[i].size() != point[i].size()) { continue; }
    for (Size k = 0; k < point[i].size(); ++k)
    {
      const Peak1D& c = chunked[i][k];
      const Peak1D& p = point[i][k];
      ++peaks;
      if (c.getIntensity() != p.getIntensity() || (p.getIntensity() != 0 && c.getMZ() != p.getMZ()))
      {
        ++differ;
      }
      else if (c.getMZ() != p.getMZ())
      {
        ++reconstructed;
        TEST_REAL_SIMILAR(c.getMZ(), p.getMZ())
      }
    }
  }
  TEST_EQUAL(peaks, 243054)
  TEST_EQUAL(differ, 0)
  TEST_EQUAL(reconstructed, 16)
}
END_SECTION

START_SECTION([EXTRA] archives whose array index lists the index column)
{
  // The current mzPeak specification lists the column of the spectrum index in the array index as well: with the buffer
  // format "index", no unit, and sorting_rank 0, so that m/z has rank 1.
  // MzPeakFile_index_nulls.mzpeak: spectrum 28 of small.mzpeak of https://github.com/HUPO-PSI/mzPeak (revision 30b1495),
  // also spectrum 28 of MzPeakFile_small.mzpeak. Its null m/z values are reconstructed; for those beside a single point
  // (e.g. 8769 and 8771) this takes the interpolation model, whose column has a new name in the current specification.
  PeakMap exp, expected;
  MzPeakFile file;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_index_nulls.mzpeak"), exp);
  file.load(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_small.mzpeak"), expected);
  TEST_EQUAL(exp.getNrSpectra(), 1)
  ABORT_IF(exp.getNrSpectra() != 1 || expected.getNrSpectra() != 48)
  TEST_STRING_EQUAL(exp[0].getNativeID(), expected[28].getNativeID())
  TEST_EQUAL(exp[0].size(), 13955)
  ABORT_IF(exp[0].size() != expected[28].size())
  Size differ = 0;
  for (Size k = 0; k < exp[0].size(); ++k)
  {
    // (a reconstructed m/z depends on where the pages of the column end: up to 3e-6 here)
    const double allowed = exp[0][k].getIntensity() == 0 ? 1e-5 : 0.0;
    differ += exp[0][k].getIntensity() != expected[28][k].getIntensity() || !(std::abs(exp[0][k].getMZ() - expected[28][k].getMZ()) <= allowed);
  }
  TEST_EQUAL(differ, 0)
  TEST_REAL_SIMILAR(exp[0][8769].getMZ(), 810.773502)
  TEST_REAL_SIMILAR(exp[0][8771].getMZ(), 810.781462)

  // MzPeakFile_index_numpress.mzpeak: spectrum=1191 of share/OpenMS/examples/BSA/BSA1.mzML, written by mzPeakConverter
  // 0.19.6 (chunked layout). Its m/z chunks are Numpress encoded, except one of a single point, which is stored
  // uncompressed: the last one, m/z 758.22, only as the start of its chunk.
  file.load(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_index_numpress.mzpeak"), exp);
  TEST_EQUAL(exp.getNrSpectra(), 1)
  ABORT_IF(exp.getNrSpectra() != 1)
  TEST_STRING_EQUAL(exp[0].getNativeID(), "spectrum=1191")
  TEST_EQUAL(exp[0].size(), 236)
  ABORT_IF(exp[0].size() != 236)
  TEST_EQUAL(exp[0].isSorted(), true)
  TEST_REAL_SIMILAR(exp[0][0].getMZ(), 300.0896878)
  TEST_REAL_SIMILAR(exp[0][0].getIntensity(), 2870.8875)
  TEST_REAL_SIMILAR(exp[0][118].getMZ(), 433.1732556)
  TEST_REAL_SIMILAR(exp[0][118].getIntensity(), 6585.5576)
  TEST_REAL_SIMILAR(exp[0][234].getMZ(), 749.2820409)
  TEST_REAL_SIMILAR(exp[0][234].getIntensity(), 4878.063)
  TEST_REAL_SIMILAR(exp[0][235].getMZ(), 758.2220621)
  TEST_REAL_SIMILAR(exp[0][235].getIntensity(), 8222.9824)

  // MzPeakFile_index_delta.mzpeak: the same spectrum, written by the reference implementation (revision 30b1495) with
  // delta encoded m/z chunks. It records an end of 0 for the chunk of a single point. The unit of the intensities was
  // set to null afterwards, as the array index of the chromatograms has it in some archives.
  PeakMap delta;
  file.load(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_index_delta.mzpeak"), delta);
  ABORT_IF(delta.getNrSpectra() != 1)
  TEST_EQUAL(delta[0].size(), 236)
  ABORT_IF(delta[0].size() != 236)
  TEST_EQUAL(delta[0].isSorted(), true)
  for (Size k : {0, 118, 234, 235})
  {
    TEST_REAL_SIMILAR(delta[0][k].getMZ(), exp[0][k].getMZ())
    TEST_REAL_SIMILAR(delta[0][k].getIntensity(), exp[0][k].getIntensity())
  }
}
END_SECTION

START_SECTION([EXTRA] CV parameter values are numbers in any C locale)
{
  // MzPeakFile_cv_numbers.mzpeak: MzPeakFile_1.mzpeak with a parameters column (of the reference writer's type) added to
  // its scans member with pyarrow, and its member checksums updated. Spectrum 0 has the user parameters "test exponent"
  // (1.5e-10), "test large" (1.25e20) and "test fraction" (30.5), spectrum 2 (MS1, without an ion_mobility_value) the
  // term MS:1002476 (ion mobility drift time, 1.25 ms), all as float values; the index has an instrument configuration
  // with MS:1000028 (detector resolution, 2.5) as a JSON number. The library gives these values as text with '.' as
  // the decimal point, which must be read the same in a C locale with a decimal comma (QApplication sets the user's).
  const std::string file = OPENMS_GET_TEST_DATA_PATH("MzPeakFile_cv_numbers.mzpeak");
  struct Read
  {
    std::string locale;
    std::string error;
    PeakMap exp;
    Size in_im_range = 0; ///< the spectra a load with the ion mobility range [2, 3] keeps
  };
  const auto read = [&file](const std::string& locale)
  {
    Read r;
    r.locale = locale;
    try
    {
      MzPeakFile().load(file, r.exp);
      MzPeakFile f;
      f.getOptions().setIMRange(DRange<1>(DPosition<1>(2.0), DPosition<1>(3.0)));
      PeakMap in_range;
      f.load(file, in_range);
      r.in_im_range = in_range.getNrSpectra();
    }
    catch (const Exception::BaseException& e) { r.error = e.what(); }
    catch (const std::exception& e) { r.error = e.what(); }
    return r;
  };
  std::vector<Read> reads;
  reads.push_back(read("C")); // (first: it also loads the PSI-MS CV in the C locale)
  // then in a C locale with a decimal comma, where one is installed (the TEST macros run after the locale is restored)
  const std::string saved = std::setlocale(LC_ALL, nullptr);
  for (const char* name : {"de_DE.UTF-8", "de_DE.utf8", "de_DE", "fr_FR.UTF-8", "fr_FR.utf8", "fr_FR", "German_Germany.1252"})
  {
    if (std::setlocale(LC_ALL, name) != nullptr && std::localeconv()->decimal_point[0] == ',')
    {
      reads.push_back(read(name));
      break;
    }
  }
  std::setlocale(LC_ALL, saved.c_str());
  if (reads.size() == 1) { STATUS("no C locale with a decimal comma is installed: read in the C locale only") }
  for (const Read& r : reads)
  {
    STATUS("C locale " << r.locale)
    TEST_STRING_EQUAL(r.error, "")
    TEST_EQUAL(r.exp.getNrSpectra(), 4)
    if (r.exp.getNrSpectra() != 4) { continue; }
    // the scan's drift time (spectrum 2), and so the ion mobility range: spectra 0 and 1 (7.1 and 8.1 ms, the scans
    // facet's ion_mobility_value) and 2 are outside it, spectrum 3 has no ion mobility and is kept
    TEST_EQUAL(r.exp[2].getDriftTime(), 1.25)
    TEST_EQUAL(static_cast<int>(r.exp[2].getDriftTimeUnit()), static_cast<int>(DriftTimeUnit::MILLISECOND))
    TEST_EQUAL(r.in_im_range, 1)
    // numbers, exactly (also those whose exponent ends in 0)
    for (const auto& [name, value] : std::vector<std::pair<std::string, double>>{{"test exponent", 1.5e-10}, {"test large", 1.25e20}, {"test fraction", 30.5}})
    {
      const DataValue& v = r.exp[0].getMetaValue(name);
      TEST_EQUAL(static_cast<int>(v.valueType()), static_cast<int>(DataValue::DOUBLE_VALUE))
      if (v.valueType() == DataValue::DOUBLE_VALUE) { TEST_EQUAL(double(v), value) }
    }
    const DataValue& resolution = r.exp.getInstrument().getMetaValue("detector resolution");
    TEST_EQUAL(static_cast<int>(resolution.valueType()), static_cast<int>(DataValue::DOUBLE_VALUE))
    if (resolution.valueType() == DataValue::DOUBLE_VALUE) { TEST_EQUAL(double(resolution), 2.5) }
  }
}
END_SECTION

#endif // WITH_MZPEAK

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
