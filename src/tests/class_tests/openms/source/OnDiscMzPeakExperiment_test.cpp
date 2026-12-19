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
#include <OpenMS/FORMAT/OnDiscMzPeakExperiment.h>
///////////////////////////

#include <OpenMS/FORMAT/DATAACCESS/MSDataTransformingConsumer.h>
#include <OpenMS/FORMAT/MzPeakFile.h>
#include <OpenMS/FORMAT/ZipArchiveFile.h>
#include <OpenMS/IONMOBILITY/IMDataArrayUtils.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/ExperimentalSettings.h>
#include <OpenMS/SYSTEM/TempFiles.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <filesystem>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <thread>
#include <vector>

using namespace OpenMS;
using namespace std;

namespace
{
  /// The spectra MzPeakFile::transform() hands on, with @p options
  vector<MSSpectrum> transformed(const string& file, const PeakFileOptions& options)
  {
    vector<MSSpectrum> out;
    MSDataTransformingConsumer consumer;
    consumer.setSpectraProcessingFunc([&out](MSSpectrum& s) { out.push_back(s); });
    MzPeakFile f;
    f.setLogType(ProgressLogger::NONE);
    f.setOptions(options);
    f.transform(file, &consumer);
    return out;
  }

  /// The option sets the comparisons run with: name and options
  vector<pair<string, PeakFileOptions>> optionModes()
  {
    vector<pair<string, PeakFileOptions>> modes;
    modes.emplace_back("default", PeakFileOptions());
    PeakFileOptions o;
    o.setSkipPeaksMSLevels({1});
    modes.emplace_back("skip MS1 peaks", o);
    o = PeakFileOptions();
    o.setFillData(false);
    modes.emplace_back("no peaks", o);
    o = PeakFileOptions();
    o.setMSLevels({2});
    modes.emplace_back("MS2 only", o);
    o = PeakFileOptions();
    o.setMSLevels({1});
    modes.emplace_back("MS1 only", o);
    o = PeakFileOptions();
    o.setMZRange(DRange<1>(DPosition<1>(400.0), DPosition<1>(800.0)));
    o.setIntensityRange(DRange<1>(DPosition<1>(10.0), DPosition<1>(1e12)));
    modes.emplace_back("m/z and intensity range", o);
    return modes;
  }

  /// Number of spectra of @p ra (read through @p threads clones, each taking chunks of @p chunk indices in turn, the
  /// last thread reads each of its chunks backwards) that differ from @p expected or were not read exactly once; @p read
  /// reads one. An exception in a thread counts as a mismatch.
  Size mismatches(const OnDiscMzPeakExperiment& ra, const vector<MSSpectrum>& expected, int threads, Size chunk,
                  const function<MSSpectrum(IMSExperimentRandomAccess&, Size)>& read)
  {
    if (ra.getNrSpectra() != expected.size()) { return max<Size>(expected.size(), 1); }
    std::atomic<Size> wrong{0};
    std::atomic<Size> next{0};
    const Size n = expected.size();
    vector<std::atomic<unsigned>> reads(n);
    vector<thread> team;
    for (int t = 0; t < threads; ++t)
    {
      team.emplace_back([&, t]
      {
        try
        {
          unique_ptr<IMSExperimentRandomAccess> reader = ra.clone();
          for (Size first = next.fetch_add(chunk); first < n; first = next.fetch_add(chunk))
          {
            const Size len = min(chunk, n - first);
            for (Size k = 0; k < len; ++k)
            {
              const Size i = (t == threads - 1 && threads > 1) ? first + len - 1 - k : first + k; // (one thread backwards)
              ++reads[i];
              if (!(read(*reader, i) == expected[i])) { ++wrong; }
            }
          }
        }
        catch (...) // (an exception would end the test program)
        {
          ++wrong;
        }
      });
    }
    for (thread& t : team) { t.join(); }
    for (const std::atomic<unsigned>& r : reads)
    {
      if (r.load() != 1) { ++wrong; }
    }
    return wrong.load();
  }

  /// Whether @p name is registered as a temporary file, which END_TEST removes (NEW_TMP_FILE registers the name it makes,
  /// not one with a suffix appended to it later)
  bool registeredTmpFile(const string& name)
  {
    return std::find(TEST::tmp_file_list.begin(), TEST::tmp_file_list.end(), name) != TEST::tmp_file_list.end();
  }

  /// A run of @p n spectra (of every 4th MS1, with their own peaks, precursors and meta values) stored at @p path
  void storeRun(const string& path, Size n)
  {
    PeakMap many;
    for (Size i = 0; i < n; ++i)
    {
      MSSpectrum s;
      s.setRT(1.0 + static_cast<double>(i));
      s.setNativeID("scan=" + to_string(i));
      s.setMSLevel(i % 4 == 0 ? 1 : 2);
      s.setMetaValue("filter string", "FTMS + p NSI Full ms [100.00-" + to_string(1000 + i) + ".00]");
      if (s.getMSLevel() == 2)
      {
        Precursor prec;
        prec.setMZ(400.0 + static_cast<double>(i));
        prec.setCharge(2 + static_cast<Int>(i % 3));
        s.getPrecursors().push_back(prec);
      }
      for (Size k = 0; k <= i % 7; ++k) { s.emplace_back(100.0 + static_cast<double>(i) + static_cast<double>(k), static_cast<float>(i + k + 1)); }
      many.addSpectrum(s);
    }
    MzPeakFile().store(path, many);
  }
}

START_TEST(OnDiscMzPeakExperiment, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

OnDiscMzPeakExperiment* ptr = nullptr;
OnDiscMzPeakExperiment* nullPointer = nullptr;

START_SECTION((OnDiscMzPeakExperiment()))
{
  ptr = new OnDiscMzPeakExperiment();
  TEST_NOT_EQUAL(ptr, nullPointer)
  TEST_EQUAL(ptr->isOpen(), false)
  TEST_EQUAL(ptr->getNrSpectra(), 0)
  TEST_EQUAL(ptr->getNrChromatograms(), 0)
  TEST_EQUAL(ptr->empty(), true)
  TEST_EQUAL(ptr->getFilename(), "")
  TEST_EQUAL(ptr->isSortedByRT(), true)
  TEST_NOT_EQUAL(ptr->getExperimentalSettings().get(), nullptr)
  TEST_EXCEPTION(Exception::IndexOverflow, ptr->getSpectrum(0))
}
END_SECTION

START_SECTION((~OnDiscMzPeakExperiment()))
{
  delete ptr;
}
END_SECTION

if (!MzPeakFile::isSupported())
{
  START_SECTION([EXTRA] without mzPeak support)
  {
    OnDiscMzPeakExperiment exp;
    TEST_EXCEPTION(Exception::NotImplemented, exp.openFile(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak")))
  }
  END_SECTION
}
else
{

const vector<string> files = {OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak"), OPENMS_GET_TEST_DATA_PATH("MzPeakFile_small.mzpeak"),
                              OPENMS_GET_TEST_DATA_PATH("MzPeakFile_small_chunked.mzpeak")};

START_SECTION((void openFile(const std::string& filename, const PeakFileOptions& options = PeakFileOptions())))
{
  OnDiscMzPeakExperiment exp;
  exp.openFile(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak"));
  TEST_EQUAL(exp.isOpen(), true)
  TEST_STRING_EQUAL(exp.getFilename(), OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak"))
  PeakMap loaded;
  MzPeakFile().load(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak"), loaded);
  TEST_EQUAL(exp.getNrSpectra(), loaded.getNrSpectra())
  TEST_EQUAL(exp.size(), loaded.size())

  TEST_EXCEPTION(Exception::FileNotFound, exp.openFile(OPENMS_GET_TEST_DATA_PATH("does_not_exist.mzpeak")))
  TEST_EXCEPTION(Exception::ParseError, exp.openFile(OPENMS_GET_TEST_DATA_PATH("MzMLFile_1.mzML")))
  PeakFileOptions im;
  im.setIMRange(DRange<1>(DPosition<1>(0.5), DPosition<1>(1.5)));
  TEST_EXCEPTION(Exception::IllegalArgument, exp.openFile(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak"), im))
  // (a failed open keeps what was open)
  TEST_EQUAL(exp.getNrSpectra(), loaded.getNrSpectra())

  // the scan-level options select the spectra, as for load()
  PeakFileOptions ms2;
  ms2.setMSLevels({2});
  exp.openFile(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak"), ms2);
  MzPeakFile f;
  f.setOptions(ms2);
  PeakMap loaded2;
  f.load(OPENMS_GET_TEST_DATA_PATH("MzPeakFile_1.mzpeak"), loaded2);
  TEST_EQUAL(exp.getNrSpectra(), loaded2.getNrSpectra())
  TEST_EQUAL(exp.getOptions().getMSLevels().size(), 1)
}
END_SECTION

START_SECTION((MSSpectrum getSpectrum(Size index)))
{
  // every spectrum of every test file, with every option set: the spectrum transform() gives (meta values included),
  // read through one copy in order and through 4 copies on threads of their own, in chunks
  for (const string& file : files)
  {
    for (const auto& [name, options] : optionModes())
    {
      const vector<MSSpectrum> expected = transformed(file, options);
      OnDiscMzPeakExperiment exp;
      exp.openFile(file, options);
      TEST_EQUAL(exp.getNrSpectra(), expected.size())
      Size wrong = 0;
      for (Size i = 0; i < min(exp.getNrSpectra(), expected.size()); ++i)
      {
        const MSSpectrum s = exp.getSpectrum(i);
        if (!(s == expected[i]))
        {
          ++wrong;
          TEST_EQUAL(file + " " + name + " " + to_string(i), "same spectrum")
        }
      }
      TEST_EQUAL(wrong, 0)
      TEST_EQUAL(mismatches(exp, expected, 4, 3, [](IMSExperimentRandomAccess& r, Size i) { return r.getSpectrum(i); }), 0)
    }
    // load() gives the same spectra (it updates their ranges, which operator== does not compare)
    PeakMap loaded;
    MzPeakFile().load(file, loaded);
    OnDiscMzPeakExperiment exp;
    exp.openFile(file);
    Size wrong = 0;
    for (Size i = 0; i < loaded.size(); ++i)
    {
      MSSpectrum s = exp[i];
      s.updateRanges();
      wrong += !(s == loaded[i]) || (!s.empty() && (s.getMaxMZ() != loaded[i].getMaxMZ() || s.getMinIntensity() != loaded[i].getMinIntensity()));
    }
    TEST_EQUAL(wrong, 0)
  }
  OnDiscMzPeakExperiment exp;
  exp.openFile(files[0]);
  TEST_EXCEPTION(Exception::IndexOverflow, exp.getSpectrum(exp.getNrSpectra()))
}
END_SECTION

START_SECTION((MSSpectrum getSpectrumMetadata(Size index)))
{
  for (const string& file : files)
  {
    for (const auto& [name, options] : optionModes())
    {
      PeakFileOptions without_peaks = options;
      without_peaks.setFillData(false);
      const vector<MSSpectrum> expected = transformed(file, without_peaks);
      OnDiscMzPeakExperiment exp;
      exp.openFile(file, options);
      TEST_EQUAL(mismatches(exp, expected, 1, 1, [](IMSExperimentRandomAccess& r, Size i) { return r.getSpectrumMetadata(i); }), 0)
      TEST_EQUAL(mismatches(exp, expected, 4, 2, [](IMSExperimentRandomAccess& r, Size i) { return r.getSpectrumMetadata(i); }), 0)
    }
  }
  OnDiscMzPeakExperiment exp;
  exp.openFile(files[0]);
  TEST_EXCEPTION(Exception::IndexOverflow, exp.getSpectrumMetadata(exp.getNrSpectra()))
}
END_SECTION

START_SECTION((MSSpectrum getSpectrumPeaks(Size index)))
{
  for (const string& file : files)
  {
    const vector<MSSpectrum> expected = transformed(file, PeakFileOptions());
    OnDiscMzPeakExperiment exp;
    exp.openFile(file);
    Size wrong = 0;
    for (Size i = 0; i < expected.size(); ++i)
    {
      const MSSpectrum s = exp.getSpectrumPeaks(i);
      const MSSpectrum& e = expected[i];
      bool same = s.size() == e.size() && s.getRT() == e.getRT() && s.getMSLevel() == e.getMSLevel() && s.getNativeID() == e.getNativeID()
                  && s.getPrecursors().size() == e.getPrecursors().size() && s.getFloatDataArrays() == e.getFloatDataArrays();
      for (Size k = 0; same && k < s.size(); ++k) { same = s[k] == e[k]; }
      for (Size k = 0; same && k < s.getPrecursors().size(); ++k)
      {
        same = s.getPrecursors()[k].getMZ() == e.getPrecursors()[k].getMZ() && s.getPrecursors()[k].getCharge() == e.getPrecursors()[k].getCharge();
      }
      wrong += !same;
    }
    TEST_EQUAL(wrong, 0)
  }
}
END_SECTION

START_SECTION([EXTRA] getSpectrumPeaks(): the unit of an ion mobility array named only by a scan CV term)
{
  // MzPeakFile_im_scan_term.mzpeak: MzPeakFile_1.mzpeak with a per-peak 'mean ion mobility array' (MS:1002816, which
  // names no unit; the array index entry's own unit is UO:0000186, dimensionless) added to its peak member with
  // pyarrow, and in its scans member no ion_mobility_value/_type but a parameters column (of the reference writer's
  // type) with the term MS:1002476 (ion mobility drift time, 7.1 ms) for every scan; the member checksums updated.
  // That term is the only one that names the unit, and the metadata map leaves it for later.
  const string file = OPENMS_GET_TEST_DATA_PATH("MzPeakFile_im_scan_term.mzpeak");
  OnDiscMzPeakExperiment exp;
  exp.openFile(file);
  const MSSpectrum peaks = exp.getSpectrumPeaks(0); // (first: before any getSpectrum() took the rest of the metadata)
  const MSSpectrum all = exp.getSpectrum(0);
  TEST_EQUAL(all.containsIMData(), true)
  TEST_EQUAL(peaks.containsIMData(), true)
  ABORT_IF(!all.containsIMData() || !peaks.containsIMData())
  DriftTimeUnit unit_all = DriftTimeUnit::NONE, unit_peaks = DriftTimeUnit::NONE;
  IMDataArrayUtils::getIMUnit(all.getFloatDataArrays()[all.getIMData().first], unit_all);
  IMDataArrayUtils::getIMUnit(peaks.getFloatDataArrays()[peaks.getIMData().first], unit_peaks);
  TEST_EQUAL(unit_all, DriftTimeUnit::MILLISECOND) // (from the scan CV term alone)
  TEST_EQUAL(unit_peaks, DriftTimeUnit::MILLISECOND)
  TEST_EQUAL(peaks.getFloatDataArrays() == all.getFloatDataArrays(), true)
  PeakMap loaded;
  MzPeakFile().load(file, loaded);
  ABORT_IF(loaded.empty() || !loaded[0].containsIMData())
  DriftTimeUnit unit_loaded = DriftTimeUnit::NONE;
  IMDataArrayUtils::getIMUnit(loaded[0].getFloatDataArrays()[loaded[0].getIMData().first], unit_loaded);
  TEST_EQUAL(unit_loaded, DriftTimeUnit::MILLISECOND)
}
END_SECTION

START_SECTION([EXTRA] SRM spectra keep their peaks when the peaks of their MS level are skipped)
{
  // An MS1 spectrum, two SRM spectra (MS2, they become chromatograms) and an ordinary MS2 spectrum, read with the peaks
  // of MS2 skipped: only the ordinary MS2 spectrum is without peaks, in load(), transform(), getSpectrum() and
  // getSpectrumPeaks() alike.
  PeakMap run;
  for (Size i = 0; i < 4; ++i)
  {
    MSSpectrum s;
    s.setRT(1.0 + static_cast<double>(i));
    s.setNativeID("scan=" + to_string(i));
    s.setMSLevel(i == 0 ? 1 : 2);
    if (i == 1 || i == 2) { s.getInstrumentSettings().setScanMode(InstrumentSettings::ScanMode::SRM); }
    if (i != 0)
    {
      Precursor prec;
      prec.setMZ(500.0);
      s.setPrecursors({prec});
    }
    s.emplace_back(400.0 + static_cast<double>(i), 10.0f);
    run.addSpectrum(s);
  }
  string tmp;
  NEW_TMP_FILE_EXT(tmp, ".mzpeak");
  TEST_EQUAL(registeredTmpFile(tmp), true)
  MzPeakFile().store(tmp, run);
  PeakFileOptions skip;
  skip.setSkipPeaksMSLevels({2});
  const vector<Size> peaks{1, 1, 1, 0};
  MzPeakFile f;
  f.setOptions(skip);
  PeakMap loaded;
  f.load(tmp, loaded);
  const vector<MSSpectrum> streamed = transformed(tmp, skip);
  OnDiscMzPeakExperiment exp;
  exp.openFile(tmp, skip);
  TEST_EQUAL(loaded.size(), peaks.size())
  TEST_EQUAL(streamed.size(), peaks.size())
  TEST_EQUAL(exp.getNrSpectra(), peaks.size())
  ABORT_IF(loaded.size() != peaks.size() || streamed.size() != peaks.size() || exp.getNrSpectra() != peaks.size())
  TEST_EQUAL(loaded[1].getInstrumentSettings().getScanMode() == InstrumentSettings::ScanMode::SRM, true) // (stored)
  for (Size i = 0; i < peaks.size(); ++i)
  {
    TEST_EQUAL(exp.getSpectrumPeaks(i).size(), peaks[i]) // (first: before any getSpectrum() took the rest of the metadata)
  }
  for (Size i = 0; i < peaks.size(); ++i)
  {
    TEST_EQUAL(loaded[i].size(), peaks[i])
    TEST_EQUAL(streamed[i].size(), peaks[i])
    TEST_EQUAL(exp.getSpectrum(i).size(), peaks[i])
  }
}
END_SECTION

START_SECTION((double getSpectrumRT(Size index) const))
{
  for (const string& file : files)
  {
    for (const auto& [name, options] : optionModes())
    {
      const vector<MSSpectrum> expected = transformed(file, options);
      OnDiscMzPeakExperiment exp;
      exp.openFile(file, options);
      Size wrong = 0;
      bool sorted = true;
      for (Size i = 0; i < expected.size(); ++i)
      {
        wrong += exp.getSpectrumRT(i) != expected[i].getRT() || exp.getSpectrumMSLevel(i) != expected[i].getMSLevel()
                 || exp.getSpectrumNativeID(i) != expected[i].getNativeID();
        sorted = sorted && (i == 0 || expected[i].getRT() >= expected[i - 1].getRT());
      }
      TEST_EQUAL(wrong, 0)
      TEST_EQUAL(exp.isSortedByRT(), sorted)
    }
  }
  OnDiscMzPeakExperiment exp;
  exp.openFile(files[0]);
  TEST_EXCEPTION(Exception::IndexOverflow, exp.getSpectrumRT(exp.getNrSpectra()))
}
END_SECTION

START_SECTION((UInt getSpectrumMSLevel(Size index) const))
{
  NOT_TESTABLE // (with getSpectrumRT)
}
END_SECTION

START_SECTION((const std::string& getSpectrumNativeID(Size index) const))
{
  NOT_TESTABLE // (with getSpectrumRT)
}
END_SECTION

START_SECTION((bool isSortedByRT() const))
{
  NOT_TESTABLE // (with getSpectrumRT)
}
END_SECTION

START_SECTION((Size getSpectrumArchiveIndex(Size index) const))
{
  // with MS levels selected, the index in the archive of each selected spectrum
  OnDiscMzPeakExperiment all, ms2;
  all.openFile(files[1]);
  PeakFileOptions o;
  o.setMSLevels({2});
  ms2.openFile(files[1], o);
  TEST_EQUAL(ms2.getNrSpectra() < all.getNrSpectra(), true)
  Size wrong = 0;
  for (Size i = 0; i < ms2.getNrSpectra(); ++i)
  {
    const Size a = ms2.getSpectrumArchiveIndex(i);
    wrong += all.getSpectrumMSLevel(a) != 2 || all.getSpectrumNativeID(a) != ms2.getSpectrumNativeID(i) || (i > 0 && a <= ms2.getSpectrumArchiveIndex(i - 1));
  }
  TEST_EQUAL(wrong, 0)
  for (Size i = 0; i < all.getNrSpectra(); ++i) { wrong += all.getSpectrumArchiveIndex(i) != i; }
  TEST_EQUAL(wrong, 0)
}
END_SECTION

START_SECTION((Size findFirstRT(double rt) const))
{
  OnDiscMzPeakExperiment exp;
  exp.openFile(files[1]);
  ABORT_IF(exp.getNrSpectra() < 3)
  const double rt = exp.getSpectrumRT(2);
  const Size first = exp.findFirstRT(rt);
  TEST_EQUAL(exp.getSpectrumRT(first) >= rt, true)
  TEST_EQUAL(first == 0 || exp.getSpectrumRT(first - 1) < rt, true)
  TEST_EQUAL(exp.findFirstRT(1e12), exp.getNrSpectra())

  // a run with a NaN retention time is not sorted: the search skips that spectrum (a binary search would stop at it)
  PeakMap run;
  for (const double spectrum_rt : {std::numeric_limits<double>::quiet_NaN(), 10.0})
  {
    MSSpectrum s;
    s.setRT(spectrum_rt);
    s.setMSLevel(1);
    s.setNativeID("scan=" + to_string(run.size() + 1));
    s.emplace_back(100.0, 1.0f);
    run.addSpectrum(s);
  }
  string tmp;
  NEW_TMP_FILE_EXT(tmp, ".mzpeak");
  TEST_EQUAL(registeredTmpFile(tmp), true)
  MzPeakFile().store(tmp, run);
  OnDiscMzPeakExperiment with_nan;
  with_nan.openFile(tmp);
  ABORT_IF(with_nan.getNrSpectra() != 2)
  TEST_EQUAL(std::isnan(with_nan.getSpectrumRT(0)), true)
  TEST_EQUAL(with_nan.isSortedByRT(), false)
  TEST_EQUAL(with_nan.findFirstRT(5.0), 1)
  TEST_EQUAL(with_nan.findFirstRT(20.0), 2)
}
END_SECTION

START_SECTION((Size getNrChromatograms() const))
{
  for (const string& file : files)
  {
    PeakMap loaded;
    MzPeakFile().load(file, loaded);
    OnDiscMzPeakExperiment exp;
    exp.openFile(file);
    TEST_EQUAL(exp.getNrChromatograms(), loaded.getNrChromatograms())
    Size wrong = 0;
    for (Size i = 0; i < loaded.getNrChromatograms(); ++i) { wrong += !(exp.getChromatogram(i) == loaded.getChromatogram(i)); }
    TEST_EQUAL(wrong, 0)
    TEST_EXCEPTION(Exception::IndexOverflow, exp.getChromatogram(exp.getNrChromatograms()))
  }
}
END_SECTION

START_SECTION((MSChromatogram getChromatogram(Size index)))
{
  NOT_TESTABLE // (with getNrChromatograms)
}
END_SECTION

START_SECTION((std::shared_ptr<const ExperimentalSettings> getExperimentalSettings() const))
{
  for (const string& file : files)
  {
    PeakMap loaded;
    MzPeakFile().load(file, loaded);
    OnDiscMzPeakExperiment exp;
    exp.openFile(file);
    std::shared_ptr<const ExperimentalSettings> settings = exp.getExperimentalSettings();
    TEST_NOT_EQUAL(settings.get(), nullptr)
    TEST_STRING_EQUAL(settings->getIdentifier(), loaded.getIdentifier())
    // (load() also sets the experiment's loaded file path and type, which ExperimentalSettings::operator== compares)
    ExperimentalSettings got = *settings;
    static_cast<DocumentIdentifier&>(got) = static_cast<const DocumentIdentifier&>(loaded.getExperimentalSettings());
    TEST_EQUAL(got == loaded.getExperimentalSettings(), true)
    TEST_EQUAL(settings->getSourceFiles().size(), loaded.getSourceFiles().size())
  }
}
END_SECTION

START_SECTION((std::unique_ptr<IMSExperimentRandomAccess> clone() const))
{
  OnDiscMzPeakExperiment exp;
  exp.openFile(files[1]);
  unique_ptr<IMSExperimentRandomAccess> c = exp.clone();
  TEST_EQUAL(c->getNrSpectra(), exp.getNrSpectra())
  TEST_EQUAL(c->getSpectrum(1) == exp.getSpectrum(1), true)
  TEST_EQUAL(c->getExperimentalSettings().get(), exp.getExperimentalSettings().get()) // (shared)
}
END_SECTION

START_SECTION((OnDiscMzPeakExperiment(const OnDiscMzPeakExperiment& source)))
{
  // copies share the archive and read with readers of their own; a copy outlives its source
  const vector<MSSpectrum> expected = transformed(files[2], PeakFileOptions());
  unique_ptr<OnDiscMzPeakExperiment> source = make_unique<OnDiscMzPeakExperiment>();
  source->openFile(files[2]);
  TEST_EQUAL(source->getSpectrum(0) == expected[0], true)
  OnDiscMzPeakExperiment copy(*source);
  OnDiscMzPeakExperiment assigned;
  assigned = *source;
  source.reset();
  Size wrong = 0;
  for (Size i = expected.size(); i-- > 0;) { wrong += !(copy.getSpectrum(i) == expected[i]) || !(assigned.getSpectrum(i) == expected[i]); }
  TEST_EQUAL(wrong, 0)
  OnDiscMzPeakExperiment moved(std::move(copy));
  TEST_EQUAL(moved.getNrSpectra(), expected.size())
  TEST_EQUAL(moved.getSpectrum(expected.size() - 1) == expected.back(), true)
  OnDiscMzPeakExperiment move_assigned;
  move_assigned = std::move(moved);
  TEST_EQUAL(move_assigned.getSpectrum(0) == expected[0], true)
}
END_SECTION

START_SECTION((OnDiscMzPeakExperiment& operator=(const OnDiscMzPeakExperiment& source)))
{
  NOT_TESTABLE // (with the copy constructor)
}
END_SECTION

START_SECTION((OnDiscMzPeakExperiment(OnDiscMzPeakExperiment&& source) noexcept))
{
  NOT_TESTABLE // (with the copy constructor)
}
END_SECTION

START_SECTION((OnDiscMzPeakExperiment& operator=(OnDiscMzPeakExperiment&& source) noexcept))
{
  NOT_TESTABLE // (with the copy constructor)
}
END_SECTION

START_SECTION([EXTRA] a run of several thousand spectra read by 8 threads in chunks forwards and backwards)
{
  string tmp;
  NEW_TMP_FILE_EXT(tmp, ".mzpeak");
  TEST_EQUAL(registeredTmpFile(tmp), true)
  storeRun(tmp, 5000);
  for (const auto& [name, options] : optionModes())
  {
    const vector<MSSpectrum> expected = transformed(tmp, options);
    OnDiscMzPeakExperiment exp;
    exp.openFile(tmp, options);
    TEST_EQUAL(exp.getNrSpectra(), expected.size())
    TEST_EQUAL(mismatches(exp, expected, 8, 256, [](IMSExperimentRandomAccess& r, Size i) { return r.getSpectrum(i); }), 0)
    TEST_EQUAL(mismatches(exp, expected, 8, 7, [](IMSExperimentRandomAccess& r, Size i) { return r.getSpectrum(i); }), 0)
  }
  // the reads of an archive at the same time share it: a transform() while copies read
  OnDiscMzPeakExperiment exp;
  exp.openFile(tmp);
  const vector<MSSpectrum> expected = transformed(tmp, PeakFileOptions());
  Size wrong = 0;
  thread other([&]
  {
    try { wrong += transformed(tmp, PeakFileOptions()) != expected; }
    catch (...) { ++wrong; } // (an exception would end the test program)
  });
  TEST_EQUAL(mismatches(exp, expected, 4, 64, [](IMSExperimentRandomAccess& r, Size i) { return r.getSpectrum(i); }), 0)
  other.join();
  TEST_EQUAL(wrong, 0)
}
END_SECTION

START_SECTION([EXTRA] an archive replaced after openFile(): the read fails instead of mixing two files (Windows: the replacement is refused))
{
  string tmp;
  NEW_TMP_FILE_EXT(tmp, ".mzpeak");
  TEST_EQUAL(registeredTmpFile(tmp), true)
  storeRun(tmp, 300);
  {
    OnDiscMzPeakExperiment exp;
    exp.openFile(tmp);
#ifndef _WIN32
    storeRun(tmp, 400); // (store() writes a new file and renames it over the old one)
    TEST_EXCEPTION(Exception::ParseError, exp.getSpectrum(0))
#else
    // Windows does not replace a file that a reader holds open (as in MzPeakFile_test): the store() is refused, the run
    // stays readable, and the finished archive the store() leaves beside it (named in the error) is removed here
    TEST_EXCEPTION(Exception::UnableToCreateFile, storeRun(tmp, 400))
    TEST_EQUAL(exp.getNrSpectra(), 300)
    TEST_EQUAL(exp.getSpectrum(299).getNativeID(), "scan=299")
    const std::filesystem::path stored = std::filesystem::absolute(tmp);
    const string finished = stored.filename().string() + ".tmp-";
    for (const std::filesystem::directory_entry& entry : std::filesystem::directory_iterator(stored.parent_path()))
    {
      if (entry.path().filename().string().starts_with(finished)) { std::filesystem::remove(entry.path()); }
    }
#endif
  }
#ifdef _WIN32
  storeRun(tmp, 400); // (no reader holds the archive any more)
#endif
  OnDiscMzPeakExperiment again;
  again.openFile(tmp);
  TEST_EQUAL(again.getNrSpectra(), 400)
  TEST_EQUAL(again.getSpectrum(399).getNativeID(), "scan=399")
}
END_SECTION

#ifndef _WIN32 // (symbolic links need privileges there)
START_SECTION([EXTRA] a directory archive opened through a symbolic link that is pointed elsewhere after openFile(): its own peaks)
{
  // The peak members are opened when the first spectrum is decoded, long after openFile(), by the path the archive was
  // opened with; a directory archive has no stamp that would tell a change. Two runs alike but for the intensities.
  string zip_a, zip_b, link;
  NEW_TMP_FILE_EXT(zip_a, ".mzpeak");
  NEW_TMP_FILE_EXT(zip_b, ".mzpeak");
  NEW_TMP_FILE(link); // (removed below)
  link += ".mzpeak";
  TEST_EQUAL(registeredTmpFile(zip_a) && registeredTmpFile(zip_b), true)
  storeRun(zip_a, 10);
  PeakMap doubled;
  MzPeakFile().load(zip_a, doubled);
  for (MSSpectrum& s : doubled)
  {
    for (Peak1D& p : s) { p.setIntensity(2.0f * p.getIntensity()); }
  }
  MzPeakFile().store(zip_b, doubled);
  std::unique_ptr<TempDir> tmp_a, tmp_b;
  const string dir_a = ZipArchiveFile::unzipDirectory(zip_a, tmp_a);
  const string dir_b = ZipArchiveFile::unzipDirectory(zip_b, tmp_b);
  const vector<MSSpectrum> expected = transformed(dir_a, PeakFileOptions());
  const vector<MSSpectrum> other = transformed(dir_b, PeakFileOptions());
  TEST_EQUAL(expected.size(), 10)
  TEST_EQUAL(other.size(), 10)
  ABORT_IF(expected.size() != 10 || other.size() != 10)
  TEST_EQUAL(expected[0] == other[0], false)
  std::filesystem::remove(link);
  std::filesystem::create_directory_symlink(std::filesystem::absolute(dir_a), link);
  {
    OnDiscMzPeakExperiment exp;
    exp.openFile(link);
    TEST_STRING_EQUAL(exp.getSpectrumMetadata(0).getNativeID(), "scan=0") // (all metadata is read now: only the peak members are opened later)
    std::filesystem::remove(link);
    std::filesystem::create_directory_symlink(std::filesystem::absolute(dir_b), link);
    MSSpectrum got;
    string error;
    try { got = exp.getSpectrum(0); }
    catch (const Exception::BaseException& e) { error = e.what(); }
    catch (const std::exception& e) { error = e.what(); }
    TEST_STRING_EQUAL(error, "")
    TEST_EQUAL(got == expected[0], true)
  }
  std::filesystem::remove(link);
}
END_SECTION
#endif

} // mzPeak support

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
