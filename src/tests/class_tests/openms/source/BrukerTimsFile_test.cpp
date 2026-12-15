// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause

#include <OpenMS/config.h>

#ifdef WITH_OPENTIMS

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>
#include <OpenMS/ANALYSIS/ID/PROSE/ProSEAlgorithm.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/FORMAT/BrukerTimsFile.h>
#include <OpenMS/FORMAT/RationalScan2ImConverter.h>
#include <OpenMS/FORMAT/MzCalibrationTof2MzConverter.h>
#include <OpenMS/FORMAT/SqliteConnector.h>
#include <OpenMS/FORMAT/FASTAFile.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/FORMAT/FileTypes.h>
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/FORMAT/ZipArchiveFile.h>
#include <OpenMS/FORMAT/ZstdCompression.h>
#include <OpenMS/IONMOBILITY/IMDataConverter.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <OpenMS/SYSTEM/SystemSettings.h>
#include <OpenMS/SYSTEM/TempFiles.h>
#include <OpenMS/FORMAT/DATAACCESS/MSDataStoringConsumer.h>
#include <OpenMS/FORMAT/DATAACCESS/SwathFileConsumer.h>

#include <sqlite3.h>

#include <algorithm>
#include <clocale>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <optional>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <thread>
#include <tuple>

using namespace OpenMS;
using namespace std;

namespace
{
  // What the MS1 aggregation sections compare between loads: the number of MS1 spectra, their peaks and their summed
  // intensity. The experiment is dropped before returning, so a section that compares several configurations holds only
  // one loaded run at a time (each load of the DDA/DIA fixtures takes several GB).
  struct MS1Summary
  {
    Size spectra = 0;
    Size peaks = 0;
    double intensity = 0.0;
  };

  [[maybe_unused]] MS1Summary loadMS1Summary(const std::string& path, const BrukerTimsFile::Config& cfg = BrukerTimsFile::Config())
  {
    MSExperiment exp;
    BrukerTimsFile().load(path, exp, cfg);
    MS1Summary summary;
    for (const MSSpectrum& spec : exp)
    {
      if (spec.getMSLevel() != 1) continue;
      ++summary.spectra;
      summary.peaks += spec.size();
      for (const Peak1D& p : spec) summary.intensity += p.getIntensity();
    }
    return summary;
  }

  // ---------------------------------------------------------------------------------------------
  // Helpers of the parity sections, which compare what the read paths of BrukerTimsFile deliver:
  // load(), transform() and loadDIAStreaming().
  // ---------------------------------------------------------------------------------------------

  // Whether two spectra are the same in every member but the ranges (m/z, intensity, ion mobility),
  // which only MSSpectrum::updateRanges() or MSExperiment::updateRanges() fill. MSSpectrum::operator==
  // leaves out the name, the ion mobility format and the ion mobility peak type; they are compared here.
  [[maybe_unused]] bool sameSpectrum(const MSSpectrum& expected, const MSSpectrum& actual)
  {
    return expected == actual &&
           expected.getName() == actual.getName() &&
           expected.getIMFormat() == actual.getIMFormat() &&
           expected.getIMPeakType() == actual.getIMPeakType();
  }

  // What differs between two spectra ("" if sameSpectrum())
  [[maybe_unused]] std::string spectrumDifference(const MSSpectrum& expected, const MSSpectrum& actual)
  {
    if (sameSpectrum(expected, actual)) return "";

    std::ostringstream d;
    d.precision(17);
    const auto compare = [&d](const char* what, const auto& e, const auto& a)
    {
      if (!(e == a)) d << what << ": expected '" << e << "', got '" << a << "'; ";
    };

    compare("native ID", expected.getNativeID(), actual.getNativeID());
    compare("MS level", expected.getMSLevel(), actual.getMSLevel());
    compare("RT", expected.getRT(), actual.getRT());
    compare("drift time", expected.getDriftTime(), actual.getDriftTime());
    compare("drift time unit", static_cast<int>(expected.getDriftTimeUnit()), static_cast<int>(actual.getDriftTimeUnit()));
    compare("spectrum type", static_cast<int>(expected.getType()), static_cast<int>(actual.getType()));
    compare("IM format", static_cast<int>(expected.getIMFormat()), static_cast<int>(actual.getIMFormat()));
    compare("IM peak type", static_cast<int>(expected.getIMPeakType()), static_cast<int>(actual.getIMPeakType()));
    compare("name", expected.getName(), actual.getName());
    compare("comment", expected.getComment(), actual.getComment());

    // peaks
    compare("number of peaks", expected.size(), actual.size());
    for (Size i = 0; i < std::min(expected.size(), actual.size()); ++i)
    {
      if (expected[i] == actual[i]) continue;
      d << "peak " << i << ": expected (m/z " << expected[i].getMZ() << ", intensity " << expected[i].getIntensity()
        << "), got (m/z " << actual[i].getMZ() << ", intensity " << actual[i].getIntensity() << "); ";
      break;
    }

    // data arrays
    const auto& e_float = expected.getFloatDataArrays();
    const auto& a_float = actual.getFloatDataArrays();
    compare("number of float data arrays", e_float.size(), a_float.size());
    for (Size k = 0; k < std::min(e_float.size(), a_float.size()); ++k)
    {
      if (e_float[k] == a_float[k]) continue;
      d << "float data array " << k << " ('" << e_float[k].getName() << "'): ";
      const Size before = d.str().size();
      compare("name", e_float[k].getName(), a_float[k].getName());
      compare("size", e_float[k].size(), a_float[k].size());
      for (Size i = 0; i < std::min(e_float[k].size(), a_float[k].size()); ++i)
      {
        if (e_float[k][i] == a_float[k][i]) continue;
        d << "value " << i << ": expected " << e_float[k][i] << ", got " << a_float[k][i] << "; ";
        break;
      }
      if (d.str().size() == before) d << "the description (unit or other meta data) differs; ";
    }
    if (!(expected.getIntegerDataArrays() == actual.getIntegerDataArrays())) d << "the integer data arrays differ; ";
    if (!(expected.getStringDataArrays() == actual.getStringDataArrays())) d << "the string data arrays differ; ";

    // precursors and the rest of the spectrum settings
    const auto& e_prec = expected.getPrecursors();
    const auto& a_prec = actual.getPrecursors();
    compare("number of precursors", e_prec.size(), a_prec.size());
    for (Size k = 0; k < std::min(e_prec.size(), a_prec.size()); ++k)
    {
      if (e_prec[k] == a_prec[k]) continue;
      d << "precursor " << k << ": ";
      const Size before = d.str().size();
      compare("m/z", e_prec[k].getMZ(), a_prec[k].getMZ());
      compare("intensity", e_prec[k].getIntensity(), a_prec[k].getIntensity());
      compare("charge", e_prec[k].getCharge(), a_prec[k].getCharge());
      compare("isolation window lower offset", e_prec[k].getIsolationWindowLowerOffset(), a_prec[k].getIsolationWindowLowerOffset());
      compare("isolation window upper offset", e_prec[k].getIsolationWindowUpperOffset(), a_prec[k].getIsolationWindowUpperOffset());
      compare("drift time", e_prec[k].getDriftTime(), a_prec[k].getDriftTime());
      if (d.str().size() == before) d << "another member differs; ";
    }
    if (!(expected.getProducts() == actual.getProducts())) d << "the products differ; ";
    if (!(expected.getInstrumentSettings() == actual.getInstrumentSettings())) d << "the instrument settings differ; ";
    if (!(expected.getAcquisitionInfo() == actual.getAcquisitionInfo())) d << "the acquisition info differs; ";
    if (!(expected.getSourceFile() == actual.getSourceFile())) d << "the source file differs; ";
    compare("number of data processing entries", expected.getDataProcessing().size(), actual.getDataProcessing().size());

    // meta values
    std::vector<std::string> e_keys, a_keys;
    expected.getKeys(e_keys);
    actual.getKeys(a_keys);
    if (e_keys != a_keys)
    {
      d << "meta value keys: expected";
      for (const auto& key : e_keys) d << " '" << key << "'";
      d << ", got";
      for (const auto& key : a_keys) d << " '" << key << "'";
      d << "; ";
    }
    for (const auto& key : e_keys)
    {
      if (actual.metaValueExists(key) && !(expected.getMetaValue(key) == actual.getMetaValue(key)))
      {
        d << "meta value '" << key << "': expected '" << expected.getMetaValue(key).toString(true) << "', got '"
          << actual.getMetaValue(key).toString(true) << "'; ";
      }
    }

    if (d.str().empty()) d << "a member that is not itemised here differs (MSSpectrum::operator== is false); ";
    return d.str();
  }

  // Compares two series of spectra position by position. The series are the same if they have the same
  // length and sameSpectrum() holds at every position.
  class SpectraComparison
  {
  public:
    // the next spectrum of both series
    void add(const MSSpectrum& expected, const MSSpectrum& actual)
    {
      if (!sameSpectrum(expected, actual))
      {
        ++n_different_;
        if (n_different_ <= MAX_REPORTED)
        {
          report_ += "spectrum " + std::to_string(n_compared_) + " (expected native ID '" + expected.getNativeID() + "'): "
                     + spectrumDifference(expected, actual);
        }
      }
      ++n_compared_;
    }

    // "" if two series of @p n_expected and @p n_actual spectra are the same. Otherwise the two lengths
    // if they differ and, for the first differing positions, the index, the native ID and what differs.
    std::string difference(Size n_expected, Size n_actual) const
    {
      std::string result;
      if (n_expected != n_actual)
      {
        result += "number of spectra: expected " + std::to_string(n_expected) + ", got " + std::to_string(n_actual) + "; ";
      }
      result += report_;
      if (n_different_ > 0)
      {
        result += std::to_string(n_different_) + " of " + std::to_string(n_compared_) + " compared spectra differ";
      }
      return result;
    }

  private:
    static constexpr Size MAX_REPORTED = 3;
    Size n_compared_ = 0;
    Size n_different_ = 0;
    std::string report_;
  };

  [[maybe_unused]] std::string spectraDifference(const std::vector<const MSSpectrum*>& expected,
                                                 const std::vector<const MSSpectrum*>& actual)
  {
    SpectraComparison comparison;
    for (Size i = 0; i < std::min(expected.size(), actual.size()); ++i)
    {
      comparison.add(*expected[i], *actual[i]);
    }
    return comparison.difference(expected.size(), actual.size());
  }

  // The spectra of an experiment, or those of one MS level (@p ms_level 0: all)
  [[maybe_unused]] std::vector<const MSSpectrum*> spectrumPointers(const MSExperiment& exp, UInt ms_level = 0)
  {
    std::vector<const MSSpectrum*> result;
    for (const MSSpectrum& s : exp)
    {
      if (ms_level == 0 || s.getMSLevel() == ms_level) result.push_back(&s);
    }
    return result;
  }

  // Whether the ranges of a spectrum were computed. A spectrum without peaks has none in any case.
  [[maybe_unused]] bool hasRanges(const MSSpectrum& s)
  {
    return s.getRange().hasRange() != HasRangeType::NONE;
  }

  // What the parity sections count in a series of spectra
  struct SpectraCounts
  {
    Size spectra = 0;
    Size ms1 = 0;
    Size ms2 = 0;
    Size peaks = 0;
    Size without_peaks = 0;  // spectra without peaks
    Size with_ranges = 0;    // spectra whose ranges were computed
    Size unsorted = 0;       // spectra whose peaks are not in ascending m/z order

    void add(const MSSpectrum& s)
    {
      ++spectra;
      if (s.getMSLevel() == 1) ++ms1;
      if (s.getMSLevel() == 2) ++ms2;
      peaks += s.size();
      if (s.empty()) ++without_peaks;
      if (hasRanges(s)) ++with_ranges;
      if (!s.isSorted()) ++unsorted;
    }
  };

  [[maybe_unused]] SpectraCounts countSpectra(const std::vector<const MSSpectrum*>& spectra)
  {
    SpectraCounts counts;
    for (const MSSpectrum* s : spectra) counts.add(*s);
    return counts;
  }

  // Consumer for transform(): compares every spectrum on arrival with the spectrum at the same position
  // of @p expected (the result of load()) and records what else the reader tells a consumer. It keeps no
  // spectra, so that a whole run can be compared without another copy of it in memory.
  class ComparingConsumer : public Interfaces::IMSDataConsumer
  {
  public:
    explicit ComparingConsumer(const MSExperiment& expected) :
      expected_(expected)
    {
    }

    void consumeSpectrum(MSSpectrum& s) override
    {
      if (received.spectra == 0)
      {
        size_known_at_first_spectrum = expected_size_calls > 0;
        settings_known_at_first_spectrum = settings_calls > 0;
      }
      if (received.spectra < expected_.size()) comparison_.add(expected_[received.spectra], s);
      received.add(s);
    }

    void consumeChromatogram(MSChromatogram& /*c*/) override
    {
      ++chromatograms;
    }

    void setExpectedSize(Size n_spectra, Size n_chromatograms) override
    {
      ++expected_size_calls;
      expected_spectra = n_spectra;
      expected_chromatograms = n_chromatograms;
    }

    void setExperimentalSettings(const ExperimentalSettings& s) override
    {
      ++settings_calls;
      settings = s;
    }

    // "" if the spectra received so far are those of the expected experiment, in its order
    std::string difference() const
    {
      return comparison_.difference(expected_.size(), received.spectra);
    }

    SpectraCounts received;        // the spectra consumed so far
    Size chromatograms = 0;        // the chromatograms consumed so far
    Size expected_size_calls = 0;  // calls of setExpectedSize(), and the values of the last one
    Size expected_spectra = 0;
    Size expected_chromatograms = 0;
    Size settings_calls = 0;       // calls of setExperimentalSettings(), and the settings of the last one
    ExperimentalSettings settings;
    bool size_known_at_first_spectrum = false;
    bool settings_known_at_first_spectrum = false;

  private:
    const MSExperiment& expected_;
    SpectraComparison comparison_;
  };

  // ---------------------------------------------------------------------------------------------
  // A fake TSF run (timsTOF without ion mobility), SDK-free and small enough to build in a test
  // ---------------------------------------------------------------------------------------------

  // Three peaks of the line spectrum of a MALDI spot run (MassIVE MSV000088438, rs17e_1mgml_no_tims_1_0_C2_MS.d, frame 1):
  // the fractional TOF index stored in analysis.tsf_bin and the m/z of the Bruker SDK (TIMSCONVERT 2.0.0)
  const double TSF_INDEX[3] = {75182.82477446218, 119863.65367102693, 437635.2683363148};
  const double TSF_SDK_MZ[3] = {254.08942900289034, 379.09864007179004, 1987.23938706468};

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
  [[maybe_unused]] std::string writeFakeTsf(const std::string& d, const std::vector<FakeTsfFrame>& frames,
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

  // The m/z of TSF_INDEX[@p peak] in a spectrum, relative to the Bruker SDK's (ppm)
  [[maybe_unused]] double tsfPpm(const Peak1D& p, int peak)
  {
    return std::abs(p.getMZ() - TSF_SDK_MZ[peak]) / TSF_SDK_MZ[peak] * 1e6;
  }

  // The numbers of one comparison of transform() with load()
  struct TransformParity
  {
    SpectraCounts loaded;    // the spectra load() returned
    Size expected_size = 0;  // the number of spectra transform() announced with setExpectedSize()
    std::string loaded_mz_calibration, given_mz_calibration; // bruker_mz_calibration of load() and of transform()'s settings
  };

  // Calls load() and transform() for @p path with the same @p config and tests that the consumer of
  // transform() receives what load() returns. The caller checks that the comparison covered what it
  // was meant to cover.
  [[maybe_unused]] TransformParity testTransformAgainstLoad(const std::string& path, const BrukerTimsFile::Config& config)
  {
    BrukerTimsFile f;
    MSExperiment exp;
    f.load(path, exp, config);

    ComparingConsumer consumer(exp);
    f.transform(path, &consumer, config);

    // The same number of spectra in the same order, each one the same in every member ...
    TEST_STRING_EQUAL(consumer.difference(), "")
    TEST_EQUAL(consumer.received.spectra, exp.size())
    TEST_EQUAL(consumer.received.unsorted, 0)

    // ... except for the ranges of the spectra (m/z, intensity, ion mobility): load() ends with
    // MSExperiment::updateRanges(), which computes those of every spectrum with peaks, while the spectra
    // transform() hands to the consumer never had their ranges computed.
    const SpectraCounts loaded = countSpectra(spectrumPointers(exp));
    TEST_EQUAL(loaded.with_ranges, loaded.spectra - loaded.without_peaks)
    TEST_EQUAL(consumer.received.with_ranges, 0)

    // The experimental settings arrive once, before the first spectrum, and are those of load(). With the OLS
    // recalibration (Config::calibrate), load() records the m/z calibration it applied, transform() the one requested.
    TEST_EQUAL(consumer.settings_calls, 1)
    TEST_EQUAL(consumer.settings_known_at_first_spectrum, true)
    ExperimentalSettings given = consumer.settings, loaded_settings = exp.getExperimentalSettings();
    if (config.calibrate)
    {
      given.removeMetaValue("bruker_mz_calibration");
      loaded_settings.removeMetaValue("bruker_mz_calibration");
    }
    TEST_TRUE(given == loaded_settings)
    TEST_EQUAL(consumer.settings.getSourceFiles().size(), 1)

    // The expected size arrives once, before the first spectrum. A .d directory has no chromatograms.
    TEST_EQUAL(consumer.expected_size_calls, 1)
    TEST_EQUAL(consumer.size_known_at_first_spectrum, true)
    TEST_EQUAL(consumer.expected_chromatograms, 0)
    TEST_EQUAL(consumer.chromatograms, 0)
    TEST_EQUAL(exp.getNrChromatograms(), 0)

    // The expected number of spectra is counted from the tables of analysis.tdf (frames, precursors,
    // frames x windows of their window group) before any peak is read, and the readers leave out a DDA
    // precursor or a DIA window of a frame that ends up without peaks. It is therefore an upper bound
    // for the number of consumeSpectrum() calls. The sections state where it is reached.
    TEST_EQUAL(consumer.expected_spectra >= consumer.received.spectra, true)

    return {loaded, consumer.expected_spectra, exp.getMetaValue("bruker_mz_calibration", "").toString(),
            consumer.settings.getMetaValue("bruker_mz_calibration", "").toString()};
  }

  // RegularSwathFileConsumer whose maps can be read as MSExperiment. retrieveSwathMaps() hands them out
  // behind OpenSwath::ISpectrumAccess, which shows the arrays of a spectrum but not all of its metadata.
  class InspectableSwathConsumer : public RegularSwathFileConsumer
  {
  public:
    explicit InspectableSwathConsumer(const std::vector<OpenSwath::SwathMap>& boundaries) :
      RegularSwathFileConsumer(boundaries)
    {
    }

    // nullptr if no MS1 spectrum was consumed
    const PeakMap* ms1Map() const
    {
      return ms1_map_.get();
    }

    // The map of the window with index @p window in the boundaries, nullptr if the consumer made none.
    // (It makes the maps up to the last window that received a spectrum.)
    const PeakMap* swathMap(Size window) const
    {
      return window < swath_maps_.size() ? swath_maps_[window].get() : nullptr;
    }
  };

  // The numbers of one comparison of loadDIAStreaming() with load()
  struct StreamingParity
  {
    SpectraCounts ms1;             // the spectra of the MS1 map
    SpectraCounts ms2;             // the spectra of all SWATH maps
    Size windows = 0;              // SWATH windows of the run
    Size metadata_ms1 = 0;         // readDIAMetadata(): nr_ms1_spectra
    Size metadata_ms2 = 0;         // readDIAMetadata(): sum of nr_ms2_spectra
  };

  // Streams @p path with @p config into a RegularSwathFileConsumer, the way SwathFile::loadBrukerTdf() does
  // it for OpenSWATH (readDIAMetadata(), then loadDIAStreaming()), and tests that the maps of the consumer
  // hold the spectra of @p reference, an experiment that load() returned: the MS1 map its MS1 spectra, the
  // map of each SWATH window the MS2 spectra of that window, in the order of @p reference.
  [[maybe_unused]] StreamingParity testStreamingAgainstLoad(const std::string& path, const BrukerTimsFile::Config& config,
                                                            const MSExperiment& reference)
  {
    BrukerTimsFile f;
    ExperimentalSettings settings;
    const auto meta = f.readDIAMetadata(path, settings, config);
    InspectableSwathConsumer consumer(meta.boundaries);
    consumer.setExperimentalSettings(settings);
    f.loadDIAStreaming(path, consumer, config);

    StreamingParity result;
    result.windows = meta.boundaries.size();
    result.metadata_ms1 = meta.nr_ms1_spectra;
    TEST_EQUAL(meta.nr_ms2_spectra.size(), meta.boundaries.size())

    // --- MS1: the MS1 map holds the MS1 spectra of load() in the same order, each one the same in every
    //     member but the ranges. Without MS1 spectra the consumer has no MS1 map. ---
    const std::vector<const MSSpectrum*> reference_ms1 = spectrumPointers(reference, 1);
    TEST_EQUAL(consumer.ms1Map() != nullptr, !reference_ms1.empty())
    if (consumer.ms1Map() != nullptr)
    {
      const std::vector<const MSSpectrum*> streamed = spectrumPointers(*consumer.ms1Map());
      TEST_STRING_EQUAL(spectraDifference(reference_ms1, streamed), "")
      result.ms1 = countSpectra(streamed);
      // the maps carry the settings the caller got from readDIAMetadata(), which are those of load()
      TEST_TRUE(consumer.ms1Map()->getExperimentalSettings() == reference.getExperimentalSettings())
    }
    // readDIAMetadata() counts the MS1 frames, and every MS1 frame gives a spectrum (also one without peaks)
    TEST_EQUAL(result.metadata_ms1, reference_ms1.size())

    // --- MS2: the spectra of load(), grouped by SWATH window, keeping their order. A window is told by the
    //     precursor m/z (the centre of the isolation window) and the ion mobility limits of the spectrum,
    //     which is what FullSwathFileConsumer matches against the boundaries (there with a tolerance of
    //     1e-6; here the values have to be the same doubles). ---
    std::map<std::tuple<double, double, double>, std::vector<const MSSpectrum*>> reference_windows;
    Size without_window = 0; // MS2 spectra of load() that do not name their window
    for (const MSSpectrum* s : spectrumPointers(reference, 2))
    {
      if (s->getPrecursors().size() != 1 || !s->metaValueExists("ion mobility lower limit") || !s->metaValueExists("ion mobility upper limit"))
      {
        ++without_window;
        continue;
      }
      reference_windows[{s->getPrecursors()[0].getMZ(),
                         static_cast<double>(s->getMetaValue("ion mobility lower limit")),
                         static_cast<double>(s->getMetaValue("ion mobility upper limit"))}].push_back(s);
    }
    TEST_EQUAL(without_window, 0)
    // every window of the run has spectra, and no two windows are told by the same values
    TEST_EQUAL(reference_windows.size(), meta.boundaries.size())

    for (Size w = 0; w < meta.boundaries.size(); ++w)
    {
      const OpenSwath::SwathMap& boundary = meta.boundaries[w];
      result.metadata_ms2 += meta.nr_ms2_spectra[w];
      const auto window = reference_windows.find({boundary.center, boundary.imLower, boundary.imUpper});
      const PeakMap* map = consumer.swathMap(w);
      TEST_EQUAL(window != reference_windows.end(), true)
      TEST_EQUAL(map != nullptr, true)
      if (window == reference_windows.end() || map == nullptr) continue;

      // The map of the window holds the MS2 spectra load() returns for it, in the same order, each one the
      // same in every member but the ranges: peaks (m/z, intensity), the ion mobility array, native ID,
      // RT, precursor, spectrum type, ion mobility peak type, meta values.
      const std::vector<const MSSpectrum*> streamed = spectrumPointers(*map);
      TEST_STRING_EQUAL(spectraDifference(window->second, streamed), "")
      TEST_TRUE(map->getExperimentalSettings() == reference.getExperimentalSettings())

      // The isolation window of the map is the one of its spectra
      const Precursor& precursor = window->second.front()->getPrecursors()[0];
      TEST_EQUAL(boundary.lower, precursor.getMZ() - precursor.getIsolationWindowLowerOffset())
      TEST_EQUAL(boundary.upper, precursor.getMZ() + precursor.getIsolationWindowUpperOffset())
      TEST_EQUAL(boundary.ms1, false)

      // Inside a map the retention time increases from spectrum to spectrum, as OpenSWATH requires
      Size rt_not_increasing = 0;
      for (Size i = 1; i < streamed.size(); ++i)
      {
        if (!(streamed[i - 1]->getRT() < streamed[i]->getRT())) ++rt_not_increasing;
      }
      TEST_EQUAL(rt_not_increasing, 0)

      // readDIAMetadata() counts the frames of the window group of the window. A frame without a peak in
      // the window gives no spectrum, so the count is an upper bound for the spectra of the map.
      TEST_EQUAL(static_cast<Size>(meta.nr_ms2_spectra[w]) >= streamed.size(), true)

      for (const MSSpectrum* s : streamed) result.ms2.add(*s);
    }

    // Every spectrum arrives with its peaks in ascending m/z order (loadDIAStreaming() sorts each one,
    // load() sorts all at the end), and an MS2 spectrum without peaks is never delivered.
    TEST_EQUAL(result.ms1.unsorted, 0)
    TEST_EQUAL(result.ms2.unsorted, 0)
    TEST_EQUAL(result.ms2.without_peaks, 0)

    // The difference to load(): the ranges of the streamed spectra (m/z, intensity, ion mobility) were never
    // computed, while load() ends with MSExperiment::updateRanges(), which computes those of every spectrum
    // with peaks.
    const SpectraCounts loaded = countSpectra(spectrumPointers(reference));
    TEST_EQUAL(loaded.with_ranges, loaded.spectra - loaded.without_peaks)
    TEST_EQUAL(result.ms1.with_ranges, 0)
    TEST_EQUAL(result.ms2.with_ranges, 0)

    // What retrieveSwathMaps() hands to OpenSWATH are these maps: the MS1 map first (if there is one),
    // then one map per window in the order of the boundaries.
    std::vector<OpenSwath::SwathMap> swath_maps;
    consumer.retrieveSwathMaps(swath_maps);
    const Size n_ms1_maps = consumer.ms1Map() != nullptr ? 1 : 0;
    TEST_EQUAL(swath_maps.size(), n_ms1_maps + meta.boundaries.size())
    if (swath_maps.size() == n_ms1_maps + meta.boundaries.size())
    {
      if (n_ms1_maps == 1)
      {
        TEST_EQUAL(swath_maps[0].ms1, true)
        TEST_EQUAL(swath_maps[0].sptr->getNrSpectra(), consumer.ms1Map()->size())
      }
      for (Size w = 0; w < meta.boundaries.size(); ++w)
      {
        const OpenSwath::SwathMap& swath_map = swath_maps[n_ms1_maps + w];
        TEST_EQUAL(swath_map.ms1, false)
        TEST_EQUAL(swath_map.center, meta.boundaries[w].center)
        TEST_EQUAL(swath_map.lower, meta.boundaries[w].lower)
        TEST_EQUAL(swath_map.upper, meta.boundaries[w].upper)
        TEST_EQUAL(swath_map.imLower, meta.boundaries[w].imLower)
        TEST_EQUAL(swath_map.imUpper, meta.boundaries[w].imUpper)
        TEST_EQUAL(swath_map.sptr->getNrSpectra(), consumer.swathMap(w) != nullptr ? consumer.swathMap(w)->size() : 0)
      }
    }

    return result;
  }
} // anon

namespace
{
  // Stats collected from one MSExperiment; used by the three-way (Off vs.
  // Greedy2D vs. HillBased) comparison sections to assert relationships.
  struct CentroidStats
  {
    Size n_ms1_spectra = 0;
    Size n_ms2_spectra = 0;
    Size total_ms1_peaks = 0;
    Size total_ms2_peaks = 0;
    double total_ms1_intensity = 0.0;
    double total_ms2_intensity = 0.0;
  };

  [[maybe_unused]] CentroidStats collectStats(const MSExperiment& exp)
  {
    CentroidStats s;
    for (const auto& sp : exp)
    {
      const Size n = sp.size();
      double intsum = 0.0;
      for (Size i = 0; i < n; ++i) intsum += sp[i].getIntensity();
      if (sp.getMSLevel() == 1)
      {
        ++s.n_ms1_spectra;
        s.total_ms1_peaks += n;
        s.total_ms1_intensity += intsum;
      }
      else if (sp.getMSLevel() == 2)
      {
        ++s.n_ms2_spectra;
        s.total_ms2_peaks += n;
        s.total_ms2_intensity += intsum;
      }
    }
    return s;
  }

  // Verify the standard centroided-MS1 invariants on the first non-empty MS1
  // spectrum: CENTROID type, IM data present, IM array length == peak count,
  // and m/z-sorted output. Matches the convention used in the existing
  // "DDA MS1 centroiding test" section (around line 494).
  [[maybe_unused]] void assertFirstMS1Centroided(const MSExperiment& exp)
  {
    bool checked = false;
    for (const auto& sp : exp)
    {
      if (sp.getMSLevel() != 1 || sp.empty()) continue;
      TEST_EQUAL(sp.getType(), SpectrumSettings::SpectrumType::CENTROID);
      TEST_EQUAL(sp.containsIMData(), true);
      const auto& fda = sp.getFloatDataArrays();
      TEST_EQUAL(fda.empty(), false);
      TEST_EQUAL(fda[0].size(), sp.size());
      bool sorted = true;
      for (Size j = 1; j < sp.size(); ++j)
        if (sp[j].getMZ() < sp[j-1].getMZ()) { sorted = false; break; }
      TEST_EQUAL(sorted, true);
      checked = true;
      break;
    }
    TEST_EQUAL(checked, true);
  }

  // Same for the first non-empty DIA-MS2 spectrum.
  [[maybe_unused]] void assertFirstDIAMS2Centroided(const MSExperiment& exp)
  {
    bool checked = false;
    for (const auto& sp : exp)
    {
      if (sp.getMSLevel() != 2 || sp.empty()) continue;
      TEST_EQUAL(sp.getType(), SpectrumSettings::SpectrumType::CENTROID);
      TEST_EQUAL(sp.containsIMData(), true);
      const auto& fda = sp.getFloatDataArrays();
      TEST_EQUAL(fda.empty(), false);
      TEST_EQUAL(fda[0].size(), sp.size());
      checked = true;
      break;
    }
    TEST_EQUAL(checked, true);
  }
} // anon

namespace
{
  using MzCal = MzCalibrationTof2MzConverter::Calibration;

  // MzCalibration row (ModelType 1) and frame temperatures of a timsTOF Pro run (otofControl 6.0, 2019)
  MzCal mzCalModelType1()
  {
    MzCal c;
    c.model_type = 1;
    c.digitizer_timebase = 0.2;
    c.digitizer_delay = 24833.0;
    c.t1 = 25.727448;
    c.t2 = 28.353124;
    c.dc1 = 27.0;
    c.dc2 = 0.0;
    c.c0 = 320.480481;
    c.c1 = 157992.031315;
    c.c2 = 0.002115;
    c.c3 = 0.0;
    c.c4 = -0.068565;
    return c;
  }
  const double MT1_FRAME_T1 = 25.783137561298357;
  const double MT1_FRAME_T2 = 28.876605339990224;

  // MzCalibration row (ModelType 2) and frame temperatures of a timsTOF Pro run (timsControl 2.0, 2021).
  // C3/C4 repeat C0/C2, as in all ModelType 2 files.
  MzCal mzCalModelType2()
  {
    MzCal c;
    c.model_type = 2;
    c.digitizer_timebase = 0.19999999999999998;
    c.digitizer_delay = 25726.199999999997;
    c.t1 = 25.66893460672872;
    c.t2 = 25.10638483329421;
    c.dc1 = 20.0;
    c.dc2 = 0.0;
    c.c0 = 313.51167546836524;
    c.c1 = 154833.4542880268;
    c.c2 = -7.3593189552069465e-06;
    c.c3 = 313.51167546836524;
    c.c4 = -7.3593189552069465e-06;
    // C5..C14: calibrant range and correction polynomial
    c.correction.low = 225.951491;
    c.correction.high = 1519.712539;
    c.correction.coefficients = {0.058519441907584555, -0.0005411344569873044, 1.8634987450927556e-06,
                                 -3.1297916646308927e-09, 2.7471965457754794e-12, -1.207997933655641e-15,
                                 2.095848318930801e-19};
    return c;
  }
  const double MT2_FRAME_T1 = 25.67976562246388;
  const double MT2_FRAME_T2 = 25.350275695575547;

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
  std::string syntheticFrameData(uint32_t num_scans, const std::vector<SyntheticPeak>& peaks)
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
  std::string makeSyntheticTdf(const std::string& d, const std::vector<SyntheticFrame>& frames,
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

  // Adds DIA-PASEF tables to a run of makeSyntheticTdf(): one window group, assigned to the frames @p dia_frames (which
  // may name frames the run does not have), with an isolation window per scan range of @p windows (by default two
  // diaPASEF windows of 500 scans)
  void addSyntheticDIAWindows(const std::string& d, const std::vector<uint32_t>& dia_frames,
                              const std::vector<std::pair<uint32_t, uint32_t>>& windows = {{0, 500}, {500, 1000}})
  {
    SqliteConnector conn(d + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE);
    conn.executeStatement("CREATE TABLE DiaFrameMsMsWindowGroups (Id INTEGER PRIMARY KEY);");
    conn.executeStatement("INSERT INTO DiaFrameMsMsWindowGroups VALUES (1);");
    conn.executeStatement("CREATE TABLE DiaFrameMsMsWindows (WindowGroup INTEGER, ScanNumBegin INTEGER, ScanNumEnd INTEGER, "
                          "IsolationMz REAL, IsolationWidth REAL, CollisionEnergy REAL);");
    for (Size i = 0; i < windows.size(); ++i)
    {
      conn.executeStatement("INSERT INTO DiaFrameMsMsWindows VALUES (1, " + std::to_string(windows[i].first) + ", "
                            + std::to_string(windows[i].second) + ", " + std::to_string(500 + 10 * i) + ".0, 25.0, 30.0);");
    }
    conn.executeStatement("CREATE TABLE DiaFrameMsMsInfo (Frame INTEGER PRIMARY KEY, WindowGroup INTEGER);");
    for (const uint32_t frame : dia_frames)
    {
      conn.executeStatement("INSERT INTO DiaFrameMsMsInfo VALUES (" + std::to_string(frame) + ", 1);");
    }
  }

  // The calibration of frame 1 of a public LC-TIMS run with a calibration state (state 1 of its calibration.sqlite):
  // the rows of analysis.tdf and calibration.sqlite as SQL values, and the m/z and 1/K0 of the Bruker SDK
  // (libtimsdata, tims_index_to_mz and tims_scannum_to_oneoverk0) with and without the state (use_recalibrated_state)
  struct CalibrationStateRun
  {
    std::string name;
    std::string mz_calibration;       // MzCalibration row: Id, ModelType, DigitizerTimebase, DigitizerDelay, T1, T2, dC1, dC2, C0..C14
    std::string frame_temperatures;   // Frames.T1, Frames.T2
    std::string frame_mz_calibration; // FrameMzCalibration row of state 1: ModelType, C0..C17
    std::string tims_calibration;     // TimsCalibration row: ModelType, C0..C9 (analysis.tdf)
    std::string state_tims_calibration; // the same in state 1
    std::vector<uint32_t> tofs;
    std::vector<double> sdk_mz, sdk_mz_acquisition;
    std::vector<uint32_t> scans;
    std::vector<double> sdk_im, sdk_im_acquisition;
  };

  const std::vector<CalibrationStateRun>& calibrationStateRuns()
  {
    static const std::vector<CalibrationStateRun> runs = {
      // MassIVE MSV000095216, 3OH_RT_3_1_6292.d (MetaboScape 4.4): ModelType 1 with a cubic term and a mass offset
      {"MSV000095216",
       "1, 1, 0.2, 25781.6, 25.73792924060944, 29.765948045138835, 20.0, 0.0, 313.254342500295, 154168.15788943868, "
       "-0.0004955603456459195, 0.0, 0.0, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL",
       "25.761681588150072, 30.166127278643827",
       "1, 285.77038229472964, 153883.90654799718, -0.08884030591188846, 0.0012191711555917448, 0.09327111522068574, "
       "NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL",
       "2, 1, 1190, 200.55998304285063, 4.719576147395983, 42.857142857142854, 1, 0.08479439851615878, 116.70029223337089, "
       "6.384804507873733, 311.40698923374464",
       "2, 1, 1190, 200.55998304285063, 4.719576147395983, 42.857142857142854, 1, 0.11284202082172978, 114.55273118683127, "
       "6.276940510515656, 317.5599294920587",
       {20000, 60000, 120000, 200000, 280000, 360000},
       {133.8772359499468, 216.435041194368, 377.27188608800765, 660.7892916596547, 1023.2171196152309, 1464.4948473969598},
       {133.87760768970017, 216.43425593392965, 377.2702267370413, 660.7870981599065, 1023.2403978385452, 1464.6307047365813},
       {0, 100, 300, 600, 1190},
       {1.505648327648784, 1.4053036551406006, 1.1961713784839367, 0.8595116831740648, 0.1029961119610586},
       {1.5469005793779997, 1.4393308376892477, 1.217270193044061, 0.8657260285235648, 0.10140999128577578}},
      // MassIVE MSV000094038, tims-1ug_RA7_1_5022.d (DataAnalysis 6.0): ModelType 2, 7 correction coefficients
      {"MSV000094038",
       "1, 2, 0.2, 11545.0, 25.724459870835897, 25.486595990807533, -5.99, 0.0, 314.58502149526703, 158573.64140132244, "
       "0.0007325710963670532, 314.58502149526703, 0.0007325710963670532, 89.976644, 975.81315, 7, -0.0031311487947937046, "
       "6.293189181333379e-05, -4.652351813119822e-07, 1.6587468835304625e-09, -2.9773821880784933e-12, 2.56098355002399e-15, "
       "-8.358984019515328e-19",
       "25.720537542743525, 25.229783888817067",
       "2, 314.388995990121, 158571.6507110406, 0.00036056804632444967, 314.388995990121, 0.0003605680465521812, 89.976644, "
       "1247.762845, 7, 0.0010313922796927849, -2.1626193840136602e-05, 1.470078824565e-07, -4.256671013838221e-10, "
       "5.918711771650283e-13, -3.925861074539241e-16, 9.992721118670247e-20, NULL, NULL, NULL",
       "2, 1, 1064, 180.77836766146217, 45.50327768639144, 38.297872340425535, 1, 0.008021749425339545, 111.53632102151171, "
       "8.21768345002778, 1479.1041013250795",
       "2, 1, 1064, 180.77836766146217, 45.50327768639144, 38.297872340425535, 1, 0.001803584129082103, 112.6917465578957, "
       "8.21768345002778, 1479.1041013250795",
       {20000, 120000, 200000, 280000, 360000},
       {36.78404144050253, 196.81769570512276, 416.1806485614779, 716.7314171313502, 1098.4685471091452},
       {36.783489400146244, 196.81703629581745, 416.179988183253, 716.7312689207948, 1098.4662327274957},
       {0, 100, 300, 600, 1064},
       {1.6436333596786008, 1.5314590218794055, 1.306973718089466, 0.9699037756397868, 0.4477591276404071},
       {1.64363696869542, 1.532534537245129, 1.309726536154877, 0.9739984811742833, 0.4511247227137603}},
      // MassIVE MSV000100513, 00000000instrumentblank_1_1_1382.d (MetaboScape 3.8, negative mode): ModelType 2, 10 correction
      // coefficients in the state (7 in analysis.tdf)
      {"MSV000100513",
       "1, 2, 0.125, 25738.0, 20.836427616968663, 23.743179097191504, 20.0, 0.0, 279.3871821317587, 154286.70668106465, "
       "-7.30934054486931e-05, 279.3871821317587, -7.30934054486931e-05, 179.97305, 1473.734097, 7, -0.007823215839201822, "
       "9.29382603584214e-05, -4.054566155746164e-07, 8.467190211881067e-10, -9.088771491772259e-13, 4.828046133552218e-16, "
       "-1.0038268254584701e-19",
       "20.86080905241482, 23.828115717154407",
       "2, 279.34257982457854, 154286.43912999926, -0.0001542215262326737, 279.34257982457854, -0.00015422153533786297, "
       "179.97305, 1473.734097, 10, 0.014681650848653971, -0.0002806561390871395, 2.179664738433179e-06, "
       "-8.991179229312216e-09, 2.185565783899354e-11, -3.2852413956987146e-14, 3.0900082670490244e-17, "
       "-1.771014498280321e-20, 5.6559038144743545e-24, -7.714173272416829e-28",
       "2, 1, 4717, -331.2419379642198, -104.58916925323933, 33.9622641509434, 1, 0.04046208344709035, 159.11910375461363, "
       "16.03393115294392, 7890.1953459529595",
       "2, 1, 4717, -331.2419379642198, -104.58916925323933, 33.9622641509434, 1, 0.040424751189366954, 158.97229284217383, "
       "16.03393115294392, 7890.1953459529595",
       {20000, 60000, 120000, 200000, 280000, 360000},
       {120.6037908827851, 167.59747122755104, 252.5523153879278, 392.8260608613916, 563.9571967252305, 765.9454371955611},
       {120.60347200436718, 167.5970882409369, 252.55171809066502, 392.82530918206714, 563.9561484118719, 765.9440953871284},
       {0, 100, 300, 600, 4717},
       {1.9307589594797656, 1.9050385705009132, 1.8534233601325765, 1.7755614960447321, 0.6508867980527206},
       {1.9289775487135281, 1.9032808905984449, 1.85171330289735, 1.773923277897593, 0.6502862586928175}}};
    return runs;
  }

  // Adds the calibration of @p run to a run of makeSyntheticTdf() (MzCalibration and TimsCalibration rows used by all
  // frames), and a calibration.sqlite in WAL mode, as Bruker software writes it, with calibration state 1 of @p run
  // for all frames, followed by the states @p more_states (Id, FrameMzCalibration row, TimsCalibration row).
  // For a TSF run of writeFakeTsf() (analysis.tsf; no ion mobility), only the m/z calibration: the MzCalibration row of
  // @p run replaces that of the run, and there are no TimsCalibration tables (the TimsCalibration rows are not used).
  void addCalibrationState(const std::string& d, const CalibrationStateRun& run,
                           const std::vector<std::tuple<int, std::string, std::string>>& more_states = {})
  {
    const bool tsf = File::exists(d + "/analysis.tsf");
    const std::string analysis = d + (tsf ? "/analysis.tsf" : "/analysis.tdf");
    {
      SqliteConnector conn(analysis, SqliteConnector::SqlOpenMode::READWRITE);
      if (tsf) conn.executeStatement("DROP TABLE MzCalibration;");
      conn.executeStatement("CREATE TABLE MzCalibration (Id INTEGER PRIMARY KEY, ModelType INTEGER, DigitizerTimebase REAL, "
                            "DigitizerDelay REAL, T1 REAL, T2 REAL, dC1 REAL, dC2 REAL, C0, C1, C2, C3, C4, C5, C6, C7, C8, C9, "
                            "C10, C11, C12, C13, C14);");
      conn.executeStatement("INSERT INTO MzCalibration VALUES (" + run.mz_calibration + ");");
      if (tsf)
      {
        conn.executeStatement("UPDATE Frames SET MzCalibration = 1, (T1, T2) = (" + run.frame_temperatures + ");");
      }
      else
      {
        conn.executeStatement("CREATE TABLE TimsCalibration (Id INTEGER PRIMARY KEY, ModelType INTEGER, C0, C1, C2, C3, C4, C5, "
                              "C6, C7, C8, C9);");
        conn.executeStatement("INSERT INTO TimsCalibration VALUES (1, " + run.tims_calibration + ");");
        for (const char* column : {"MzCalibration INTEGER", "T1 REAL", "T2 REAL", "TimsCalibration INTEGER"})
        {
          conn.executeStatement(std::string("ALTER TABLE Frames ADD COLUMN ") + column + ";");
        }
        conn.executeStatement("UPDATE Frames SET MzCalibration = 1, TimsCalibration = 1, (T1, T2) = (" + run.frame_temperatures + ");");
      }
    }
    SqliteConnector conn(d + "/calibration.sqlite", SqliteConnector::SqlOpenMode::READWRITE_OR_CREATE);
    conn.executeStatement("PRAGMA journal_mode = WAL;");
    conn.executeBindStatement("ATTACH DATABASE ?1 AS tdf;", {analysis}); // bound: the path may hold an apostrophe
    conn.executeStatement("CREATE TABLE CalibrationState (Id INTEGER PRIMARY KEY, Key TEXT, DateTime TEXT, Source TEXT, "
                          "PositiveReferenceCalibratorId INTEGER, NegativeReferenceCalibratorId INTEGER, HasFrameCalibrators INTEGER);");
    conn.executeStatement("CREATE TABLE FrameMzCalibration (CalibrationState INTEGER NOT NULL, Id INTEGER NOT NULL, "
                          "ModelType INTEGER NOT NULL, C0, C1, C2, C3, C4, C5, C6, C7, C8, C9, C10, C11, C12, C13, C14, C15, C16, "
                          "C17, PRIMARY KEY(CalibrationState, Id));");
    conn.executeStatement("CREATE TABLE FrameMzCalibrationMapping (CalibrationState INTEGER, FrameId INTEGER, FrameMzCalibrationId INTEGER);");
    if (!tsf)
    {
      conn.executeStatement("CREATE TABLE TimsCalibration (CalibrationState INTEGER NOT NULL, Id INTEGER NOT NULL, "
                            "ModelType INTEGER NOT NULL, C0, C1, C2, C3, C4, C5, C6, C7, C8, C9, PRIMARY KEY(CalibrationState, Id));");
      conn.executeStatement("CREATE TABLE TimsCalibrationMapping (CalibrationState INTEGER, FrameId INTEGER, TimsCalibrationId INTEGER);");
    }
    std::vector<std::tuple<int, std::string, std::string>> states = {{1, run.frame_mz_calibration, run.state_tims_calibration}};
    states.insert(states.end(), more_states.begin(), more_states.end());
    for (const auto& [id, mz_row, im_row] : states)
    {
      const std::string state = std::to_string(id);
      conn.executeStatement("INSERT INTO CalibrationState VALUES (" + state + ", 'key', '2026-01-0" + state
                            + "T12:00:00.000+01:00', 'DataAnalysis', NULL, NULL, 1);");
      conn.executeStatement("INSERT INTO FrameMzCalibration VALUES (" + state + ", 1, " + mz_row + ");");
      conn.executeStatement("INSERT INTO FrameMzCalibrationMapping SELECT " + state + ", Id, 1 FROM tdf.Frames;");
      if (tsf) continue;
      conn.executeStatement("INSERT INTO TimsCalibration VALUES (" + state + ", 1, " + im_row + ");");
      conn.executeStatement("INSERT INTO TimsCalibrationMapping SELECT " + state + ", Id, 1 FROM tdf.Frames;");
    }
    conn.executeStatement("DETACH DATABASE tdf;");
  }

  // The names of the files in the directory @p d
  std::set<std::string> filesIn(const std::string& d)
  {
    std::set<std::string> names;
    for (const auto& entry : std::filesystem::directory_iterator(to_path(d))) names.insert(entry.path().filename().string());
    return names;
  }

  // The message of the ParseError @p call throws
  std::string parseErrorOf(const std::function<void()>& call)
  {
    try
    {
      call();
    }
    catch (const Exception::ParseError& e)
    {
      return e.what();
    }
    catch (const Exception::BaseException& e)
    {
      return std::string("not a ParseError: ") + e.getName() + ": " + e.what();
    }
    catch (const std::exception& e)
    {
      return std::string("not an OpenMS exception: ") + e.what();
    }
    return "no exception";
  }

  bool hasText(const std::string& text, const std::string& part)
  {
    return text.find(part) != std::string::npos;
  }

  // The lines that @p call logs to @p stream
  std::string logOf(Logger::LogStream& stream, const std::function<void()>& call)
  {
    // Flush what earlier calls left in the buffer, and forget the lines already logged: a line repeating one of them
    // would not be passed on
    stream.flush();
    stream.rdbuf()->clearCache();
    std::ostringstream captured;
    stream.insert(captured);
    try
    {
      call();
    }
    catch (...)
    {
      stream.remove(captured);
      throw;
    }
    stream.remove(captured);
    return captured.str();
  }

  // The warnings that @p call logs
  std::string warningsOf(const std::function<void()>& call)
  {
    return logOf(OPENMS_LOG_WARN, call);
  }

  // The info lines that @p call logs
  std::string infoOf(const std::function<void()>& call)
  {
    return logOf(OPENMS_LOG_INFO, call);
  }

  // Removes an environment variable while it lives and restores its value after
  struct UnsetEnvironmentVariable
  {
    explicit UnsetEnvironmentVariable(std::string variable) : name(std::move(variable))
    {
      if (const char* value = std::getenv(name.c_str())) old = value;
      set(nullptr);
    }
    ~UnsetEnvironmentVariable() { set(old ? old->c_str() : nullptr); }
    UnsetEnvironmentVariable(const UnsetEnvironmentVariable&) = delete;
    UnsetEnvironmentVariable& operator=(const UnsetEnvironmentVariable&) = delete;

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
}

START_TEST(BrukerTimsFile, "$Id$")

START_SECTION(void load(const std::string& path, MSExperiment& exp, const Config& config))
{
  // Test: invalid path throws FileNotReadable
  BrukerTimsFile f;
  MSExperiment exp;
  TEST_EXCEPTION(Exception::FileNotReadable, f.load("/nonexistent/path.d", exp));
}
END_SECTION

START_SECTION([EXTRA] load() of a zipped .d directory (.d.zip))
{
  // opentims only opens directories, so load() unpacks a '.d.zip' archive and reads the
  // (possibly nested) .d directory inside it. SDK-free: neither archive holds TDF data.
  TempDir tmp;
  BrukerTimsFile f;
  MSExperiment exp;

  // No .d directory in the archive: reported as such, instead of handing the archive
  // itself to opentims ("... .d.zip (opentims: Not a directory)").
  const std::string no_d = tmp.getPath() + "/no_d";
  File::makeDir(no_d);
  { std::ofstream os((no_d + "/readme.txt").c_str()); os << "no Bruker data"; }
  const std::string no_d_zip = tmp.getPath() + "/no_d.d.zip";
  ZipArchiveFile::zipDirectory(no_d, no_d_zip);
  TEST_EXCEPTION(Exception::ParseError, f.load(no_d_zip, exp));
  // FileHandler looks at the list of entries as well, and does not take the archive for Bruker data
  TEST_EQUAL(FileHandler::getType(no_d_zip), FileTypes::UNKNOWN)

  // A nested .d directory is what reaches opentims (which rejects it: no TDF data).
  const std::string nested = tmp.getPath() + "/nested";
  File::makeDir(nested + "/outer/run.d");
  { std::ofstream os((nested + "/outer/run.d/analysis.tdf").c_str()); os << "no TDF data"; }
  const std::string nested_zip = tmp.getPath() + "/run.d.zip";
  ZipArchiveFile::zipDirectory(nested, nested_zip);
  TEST_EQUAL(FileHandler::getType(nested_zip), FileTypes::BRUKER_TDF)
  std::string message;
  try
  {
    f.load(nested_zip, exp);
  }
  catch (const Exception::FileNotReadable& e)
  {
    message = e.what();
  }
  TEST_EQUAL(message.find("run.d (opentims") != std::string::npos, true)
}
END_SECTION

START_SECTION([EXTRA] load() reads the shallowest .d directory with analysis.tdf in a .d.zip)
{
  // Archives made with macOS's "Compress" also hold __MACOSX/<name>.d with AppleDouble files
  // only, and a directory lists its entries in no specified order. SDK-free: no TDF data.
  TempDir tmp;
  BrukerTimsFile f;
  MSExperiment exp;
  auto write = [](const std::string& file) { std::ofstream os(file.c_str()); os << "no TDF data"; };

  // Only an AppleDouble twin and a .d without analysis.tdf: nothing to hand to opentims.
  const std::string mac_only = tmp.getPath() + "/mac_only";
  File::makeDir(mac_only + "/__MACOSX/run.d");
  write(mac_only + "/__MACOSX/run.d/._analysis.tdf");
  File::makeDir(mac_only + "/notes.d");
  write(mac_only + "/notes.d/readme.txt");
  const std::string mac_only_zip = tmp.getPath() + "/mac_only.d.zip";
  ZipArchiveFile::zipDirectory(mac_only, mac_only_zip);
  TEST_EXCEPTION(Exception::ParseError, f.load(mac_only_zip, exp))

  // The run beside its AppleDouble twin and a deeper run: the shallow run.d reaches opentims.
  const std::string mixed = tmp.getPath() + "/mixed";
  File::makeDir(mixed + "/run.d");
  write(mixed + "/run.d/analysis.tdf");
  File::makeDir(mixed + "/__MACOSX/run.d");
  write(mixed + "/__MACOSX/run.d/._analysis.tdf");
  File::makeDir(mixed + "/backup/old.d");
  write(mixed + "/backup/old.d/analysis.tdf");
  const std::string mixed_zip = tmp.getPath() + "/mixed.d.zip";
  ZipArchiveFile::zipDirectory(mixed, mixed_zip);
  std::string message;
  try
  {
    f.load(mixed_zip, exp);
  }
  catch (const Exception::FileNotReadable& e)
  {
    message = e.what();
  }
  TEST_EQUAL(message.find("run.d (opentims") != std::string::npos, true)
  TEST_EQUAL(message.find("__MACOSX") == std::string::npos, true)
}
END_SECTION

START_SECTION([EXTRA] readDIAMetadata() keeps its .d.zip extraction for the next call)
{
  // SwathFile sizes its consumer from readDIAMetadata() and then streams the spectra with
  // loadDIAStreaming(). The second call reads the files the first one unpacked, so both see the
  // same data and the archive is unpacked once. Data-free: the archive is deleted after
  // readDIAMetadata(), so only kept files let the next call reach opentims again.
  TempDir tmp;
  const std::string src = tmp.getPath() + "/src";
  File::makeDir(src + "/run.d");
  { std::ofstream os((src + "/run.d/analysis.tdf").c_str()); os << "no TDF data"; }
  const std::string archive = tmp.getPath() + "/run.d.zip";
  ZipArchiveFile::zipDirectory(src, archive);

  BrukerTimsFile f;
  ExperimentalSettings settings;
  TEST_EXCEPTION(Exception::FileNotReadable, f.readDIAMetadata(archive, settings)) // opentims: no TDF data
  File::remove(archive);
  RegularSwathFileConsumer consumer;
  TEST_EXCEPTION(Exception::FileNotReadable, f.loadDIAStreaming(archive, consumer)) // the kept files
  MSExperiment exp;
  TEST_EXCEPTION(Exception::FileNotFound, f.load(archive, exp)) // nothing kept any more
}
END_SECTION

START_SECTION([EXTRA] MALDI imaging runs are read in export mode FRAME only)
{
  // Read as DDA or DIA data, an imaging run would lose the pixel positions that BrukerTimsImagingFile keeps (#10596).
  // GlobalMetadata is checked before any frame is read, so the runs need no frame data. SDK-free.
  using Config = BrukerTimsFile::Config;
  TempDir tmp;
  auto fake_d = [&tmp](const std::string& dir, const std::string& application_type)
  {
    const std::string d = tmp.getPath() + "/" + dir + "/run.d";
    File::makeDir(d);
    SqliteConnector conn(d + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE_OR_CREATE);
    conn.executeStatement("CREATE TABLE GlobalMetadata (Key TEXT PRIMARY KEY, Value TEXT);");
    conn.executeStatement("INSERT INTO GlobalMetadata VALUES ('MaldiApplicationType', '" + application_type + "');");
    return d;
  };
  const std::string imaging = fake_d("imaging", "Imaging");
  const std::string imaging_zip = tmp.getPath() + "/imaging.d.zip"; // checked once unpacked
  ZipArchiveFile::zipDirectory(tmp.getPath() + "/imaging", imaging_zip);

  BrukerTimsFile f;
  for (const std::string& path : {imaging, imaging_zip})
  {
    for (const Config::ExportMode mode : {Config::AUTO, Config::SPECTRUM})
    {
      Config cfg;
      cfg.export_mode = mode;
      MSExperiment exp;
      TEST_EXCEPTION(Exception::InvalidFileType, f.load(path, exp, cfg))
      MSDataStoringConsumer consumer;
      TEST_EXCEPTION(Exception::InvalidFileType, f.transform(path, &consumer, cfg))
      TEST_EQUAL(consumer.getData().size(), 0)
    }
    ExperimentalSettings settings;
    TEST_EXCEPTION(Exception::InvalidFileType, f.readDIAMetadata(path, settings))
    RegularSwathFileConsumer swath_consumer;
    TEST_EXCEPTION(Exception::InvalidFileType, f.loadDIAStreaming(path, swath_consumer))
    // FRAME (as BrukerTimsImagingFile reads) passes the check and reaches opentims, which finds no frame data
    Config frame;
    frame.export_mode = Config::FRAME;
    MSExperiment exp;
    TEST_EXCEPTION(Exception::FileNotReadable, f.load(path, exp, frame))
  }

  // Other MALDI runs (dried droplet) are no imaging runs: they reach opentims as well
  MSExperiment exp;
  TEST_EXCEPTION(Exception::FileNotReadable, f.load(fake_d("droplet", "SingleSpectra"), exp))
}
END_SECTION

START_SECTION(static DataFormat detectFormat(const std::string& path))
{
  // Told by file names only, so the files need no content. SDK-free.
  using DF = BrukerTimsFile::DataFormat;
  const auto format = [](const std::string& path) -> std::string
  {
    switch (BrukerTimsFile::detectFormat(path))
    {
      case DF::NONE: return "NONE";
      case DF::TDF: return "TDF";
      case DF::TSF: return "TSF";
      case DF::BAF: return "BAF";
      case DF::UNREADABLE_ARCHIVE: return "UNREADABLE_ARCHIVE";
    }
    return "?";
  };
  TempDir tmp;
  Size n_made = 0;
  // a directory with the given files (paths relative to it); returns its path
  const auto make = [&tmp, &n_made](const std::string& name, const std::vector<std::string>& files)
  {
    const std::string dir = tmp.getPath() + "/" + std::to_string(n_made++) + "/" + name;
    File::makeDir(dir);
    for (const std::string& file : files)
    {
      File::makeDir(File::path(dir + "/" + file));
      std::ofstream os((dir + "/" + file).c_str());
      os << "no data";
    }
    return dir;
  };
  // the directory made by make(), as a ZIP archive; returns its path
  const auto zip = [](const std::string& dir)
  {
    ZipArchiveFile::zipDirectory(dir, dir + ".d.zip");
    return dir + ".d.zip";
  };

  // --- .d directories ---
  TEST_STRING_EQUAL(format(make("run.d", {"analysis.tdf", "analysis.tdf_bin"})), "TDF")
  TEST_STRING_EQUAL(format(make("run.d", {"analysis.tdf"})), "TDF")
  TEST_STRING_EQUAL(format(make("run.d", {"analysis.tdf_bin"})), "TDF")
  TEST_STRING_EQUAL(format(make("run.d", {"analysis.tsf", "analysis.tsf_bin"})), "TSF")
  TEST_STRING_EQUAL(format(make("run.d", {"analysis.tsf"})), "TSF")
  TEST_STRING_EQUAL(format(make("run.d", {"analysis.baf"})), "BAF")
  TEST_STRING_EQUAL(format(make("run.d", {"analysis.tdf", "analysis.tsf", "analysis.baf"})), "TDF") // precedence
  TEST_STRING_EQUAL(format(make("run.d", {"analysis.tsf", "analysis.baf"})), "TSF")
  TEST_STRING_EQUAL(format(make("run.d", {})), "NONE")
  TEST_STRING_EQUAL(format(make("run.d", {"readme.txt", "sub/analysis.tdf"})), "NONE") // not in the .d itself
  TEST_STRING_EQUAL(format(tmp.getPath() + "/missing.d"), "NONE")
  TEST_STRING_EQUAL(format(make("dir", {"file.d"}) + "/file.d"), "NONE") // a file, not a directory
#ifndef OPENMS_WINDOWSPLATFORM
  // a directory that cannot be searched does not throw (FileHandler::getType() relies on that)
  {
    const std::string locked = make("locked.d", {"analysis.tdf"});
    std::filesystem::permissions(to_path(locked), std::filesystem::perms::none);
    std::error_code ec;
    const bool searchable = std::filesystem::exists(to_path(locked + "/analysis.tdf"), ec); // e.g. as root
    TEST_STRING_EQUAL(format(locked), searchable ? "TDF" : "NONE")
    std::filesystem::permissions(to_path(locked), std::filesystem::perms::owner_all);
  }
#endif

  // --- ZIP archives: the files have to be in a directory '*.d' ---
  TEST_STRING_EQUAL(format(zip(make("archive", {"run.d/analysis.tdf", "run.d/analysis.tdf_bin"}))), "TDF")
  TEST_STRING_EQUAL(format(zip(make("archive", {"outer/inner/run.d/analysis.tdf"}))), "TDF")
  TEST_STRING_EQUAL(format(zip(make("archive", {"run.d/analysis.tsf", "run.d/analysis.tsf_bin"}))), "TSF")
  TEST_STRING_EQUAL(format(zip(make("archive", {"run.d/analysis.baf"}))), "BAF")
  TEST_STRING_EQUAL(format(zip(make("archive", {"old.d/analysis.tsf", "new.d/analysis.tdf"}))), "TDF")
  TEST_STRING_EQUAL(format(zip(make("archive", {"readme.txt"}))), "NONE")
  TEST_STRING_EQUAL(format(zip(make("archive", {"analysis.tdf", "data/analysis.tdf"}))), "NONE") // no .d directory
  // what macOS adds to an archive is not data
  TEST_STRING_EQUAL(format(zip(make("archive", {"__MACOSX/run.d/analysis.tdf", "notes.d/readme.txt"}))), "NONE")
  TEST_STRING_EQUAL(format(zip(make("archive", {"__MACOSX/run.d/analysis.tdf", "run.d/analysis.tsf"}))), "TSF")
  // not a ZIP archive, whatever its name says
  const std::string not_a_zip = make("dir", {"broken.d.zip"}) + "/broken.d.zip";
  TEST_STRING_EQUAL(format(not_a_zip), "UNREADABLE_ARCHIVE")
  // a ZIP archive without entries (just the end of central directory record) can be read, and holds nothing
  const std::string empty_zip = tmp.getPath() + "/empty.d.zip";
  {
    std::ofstream os(empty_zip.c_str(), std::ios::binary);
    os << std::string("PK\x05\x06", 4) << std::string(18, '\0');
  }
  TEST_STRING_EQUAL(format(empty_zip), "NONE")
}
END_SECTION

START_SECTION([EXTRA] Bruker data that cannot be read is reported as such)
{
  // BAF data (QTOF) and TDF data that is not zstd-compressed cannot be read. The read functions say so,
  // instead of "could not determine the file type" or opentims' "... is not readable for the current user".
  // SDK-free. (TSF data is read, see the TSF sections.)
  TempDir tmp;
  BrukerTimsFile f;
  MSExperiment exp;
  ExperimentalSettings settings;
  // the message of the ParseError a call throws
  const auto parse_error = [](const std::function<void()>& call) -> std::string
  {
    try
    {
      call();
    }
    catch (const Exception::ParseError& e)
    {
      return e.what();
    }
    catch (const Exception::BaseException& e)
    {
      return std::string("not a ParseError: ") + e.getName();
    }
    return "no exception";
  };
  const auto contains = [](const std::string& text, const std::string& part) { return text.find(part) != std::string::npos; };

  for (const std::string name : {"BAF"})
  {
    const std::string file = "analysis.baf";
    const std::string d = tmp.getPath() + "/" + name + "/run.d";
    File::makeDir(d);
    { std::ofstream os((d + "/" + file).c_str()); os << "no data"; }

    // every read function
    const std::string expected = "Bruker " + name + " data (" + file + ") is not supported";
    TEST_EQUAL(contains(parse_error([&]() { f.load(d, exp); }), expected), true)
    TEST_EQUAL(contains(parse_error([&]() { f.readDIAMetadata(d, settings); }), expected), true)
    TEST_EQUAL(contains(parse_error([&]() { RegularSwathFileConsumer consumer; f.loadDIAStreaming(d, consumer); }), expected), true)
    TEST_EQUAL(contains(parse_error([&]() { MSExperiment none; ComparingConsumer consumer(none); f.transform(d, &consumer); }), expected), true)
    TEST_EQUAL(contains(parse_error([&]() { BrukerTimsFile::checkDataFormat(d); }), expected), true)
    // the message names the path
    TEST_EQUAL(contains(parse_error([&]() { f.load(d, exp); }), d), true)

    // FileHandler takes the directory as Bruker data, so that its users get the same message
    TEST_EQUAL(FileHandler::getType(d), FileTypes::BRUKER_TDF)
    TEST_EQUAL(FileHandler::getType(d + "/"), FileTypes::BRUKER_TDF)
    TEST_EQUAL(contains(parse_error([&]() { FileHandler().loadExperiment(d, exp, {FileTypes::MZML, FileTypes::BRUKER_TDF}); }), expected), true)

    // the same for a zipped directory; nothing is extracted for it
    const std::string archive = tmp.getPath() + "/" + name + ".d.zip";
    ZipArchiveFile::zipDirectory(tmp.getPath() + "/" + name, archive);
    TEST_EQUAL(contains(parse_error([&]() { f.load(archive, exp); }), expected), true)
    TEST_EQUAL(FileHandler::getType(archive), FileTypes::BRUKER_TDF)
  }
  // TDF data passes the check, as does a path without Bruker data
  const std::string tdf = tmp.getPath() + "/tdf/run.d";
  File::makeDir(tdf);
  { std::ofstream os((tdf + "/analysis.tdf").c_str()); os << "no data"; }
  BrukerTimsFile::checkDataFormat(tdf);
  BrukerTimsFile::checkDataFormat(tmp.getPath() + "/missing.d");
  TEST_EQUAL(FileHandler::getType(tdf), FileTypes::BRUKER_TDF)

  // --- TDF data whose frames are not zstd-compressed (TimsCompressionType other than 2) ---
  const auto make_tdf = [&tmp](const std::string& name, const std::string& metadata_rows)
  {
    const std::string d = tmp.getPath() + "/" + name + ".d";
    File::makeDir(d);
    SqliteConnector conn(d + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE_OR_CREATE);
    conn.executeStatement("CREATE TABLE GlobalMetadata (Key TEXT PRIMARY KEY, Value TEXT);");
    if (!metadata_rows.empty()) conn.executeStatement("INSERT INTO GlobalMetadata VALUES " + metadata_rows + ";");
    return d;
  };
  const std::string lzf = make_tdf("lzf", "('TimsCompressionType', '1')");
  const std::string message = parse_error([&]() { f.load(lzf, exp); });
  TEST_EQUAL(contains(message, "TimsCompressionType 1 is not supported"), true)
  TEST_EQUAL(contains(message, lzf), true)
  TEST_EQUAL(contains(parse_error([&]() { f.readDIAMetadata(lzf, settings); }), "TimsCompressionType 1 is not supported"), true)
  // zstd-compressed, or no entry at all (as opentims has it): the directory reaches opentims, which finds
  // no frame data in these
  TEST_EXCEPTION(Exception::FileNotReadable, f.load(make_tdf("zstd", "('TimsCompressionType', '2')"), exp))
  TEST_EXCEPTION(Exception::FileNotReadable, f.load(make_tdf("no_entry", ""), exp))
}
END_SECTION

START_SECTION([EXTRA] TSF data: one spectrum per frame with the m/z of the Bruker SDK)
{
  // An LC-MS run with TIMS off: two MS1 frames, an MS/MS frame between them and an MS1 frame without peaks
  TempDir tmp;
  const std::string d = writeFakeTsf(tmp.getPath() + "/lc/run.d", {
    {1.0, 0, {0, 1}, {1206.0f, 1197486.0f}},
    {1.5, 2, {2}, {1256.0f}, 516.4264787230516},
    {2.0, 0, {1, 2}, {10.0f, 20.0f}},
    {3.0, 0, {}, {}}});
  TEST_TRUE(BrukerTimsFile::detectFormat(d) == BrukerTimsFile::DataFormat::TSF)
  BrukerTimsFile::checkDataFormat(d); // TSF data passes

  MSExperiment exp;
  BrukerTimsFile().load(d, exp);
  TEST_EQUAL(exp.size(), 4)
  if (exp.size() == 4)
  {
    const MSSpectrum& ms1 = exp[0];
    TEST_STRING_EQUAL(ms1.getNativeID(), "frame=1")
    TEST_EQUAL(ms1.getMSLevel(), 1)
    TEST_REAL_SIMILAR(ms1.getRT(), 1.0)
    TEST_TRUE(ms1.getType() == SpectrumSettings::SpectrumType::CENTROID)
    TEST_TRUE(ms1.getInstrumentSettings().getPolarity() == IonSource::Polarity::POSITIVE)
    TEST_TRUE(ms1.getFloatDataArrays().empty()) // no ion mobility
    TEST_FALSE(ms1.containsIMData())
    TEST_FALSE(ms1.metaValueExists("maldi_spot_id"))
    TEST_EQUAL(ms1.size(), 2)
    if (ms1.size() == 2)
    {
      TEST_TRUE(tsfPpm(ms1[0], 0) < 1e-4)
      TEST_TRUE(tsfPpm(ms1[1], 1) < 1e-4)
      TEST_REAL_SIMILAR(ms1[1].getIntensity(), 1197486.0)
    }

    const MSSpectrum& ms2 = exp[1];
    TEST_STRING_EQUAL(ms2.getNativeID(), "frame=2")
    TEST_EQUAL(ms2.getMSLevel(), 2)
    TEST_EQUAL(ms2.size(), 1)
    if (ms2.size() == 1) TEST_TRUE(tsfPpm(ms2[0], 2) < 1e-4)
    TEST_EQUAL(ms2.getPrecursors().size(), 1)
    if (ms2.getPrecursors().size() == 1)
    {
      const Precursor& p = ms2.getPrecursors()[0];
      TEST_REAL_SIMILAR(p.getMZ(), 516.4264787230516)
      TEST_REAL_SIMILAR(p.getIsolationWindowLowerOffset(), 2.0)
      TEST_REAL_SIMILAR(p.getIsolationWindowUpperOffset(), 2.0)
      TEST_EQUAL(p.getCharge(), 2)
      TEST_REAL_SIMILAR(double(p.getMetaValue("collision energy")), 20.0) // eV
      TEST_REAL_SIMILAR(p.getActivationEnergy(), 0.0) // not as activation energy (MS:1000509), as for TDF data
      TEST_EQUAL(p.getActivationMethods().count(Precursor::ActivationMethod::CID), 1)
    }
    TEST_STRING_EQUAL(exp[2].getNativeID(), "frame=3")
    TEST_STRING_EQUAL(exp[3].getNativeID(), "frame=4")
    TEST_EQUAL(exp[3].size(), 0) // no peaks
  }
  // the run: Bruker TSF format and nativeID format, the instrument and start time of GlobalMetadata
  TEST_EQUAL(exp.getSourceFiles().size(), 1)
  if (!exp.getSourceFiles().empty())
  {
    TEST_STRING_EQUAL(exp.getSourceFiles()[0].getFileType(), "Bruker TSF format")
    TEST_STRING_EQUAL(exp.getSourceFiles()[0].getNativeIDTypeAccession(), "MS:1003283")
  }
  std::string mzml;
  MzMLFile().storeBuffer(mzml, exp);
  TEST_TRUE(mzml.find("accession=\"MS:1003282\" name=\"Bruker TSF format\"") != std::string::npos)
  TEST_TRUE(mzml.find("accession=\"MS:1003283\" name=\"Bruker TSF nativeID format\"") != std::string::npos)
  TEST_STRING_EQUAL(exp.getInstrument().getVendor(), "Bruker")
  TEST_STRING_EQUAL(exp.getMetaValue("mzml_start_time_stamp").toString(), "2021-10-08T16:01:31.867-07:00")

  // transform() hands over what load() returns, and as many spectra as it announces
  const TransformParity parity = testTransformAgainstLoad(d, BrukerTimsFile::Config());
  TEST_EQUAL(parity.expected_size, 4)
  TEST_EQUAL(BrukerTimsFile::Config().export_mode, BrukerTimsFile::Config::AUTO)
  for (auto mode : {BrukerTimsFile::Config::SPECTRUM, BrukerTimsFile::Config::FRAME})
  {
    BrukerTimsFile::Config cfg;
    cfg.export_mode = mode;
    MSExperiment same;
    BrukerTimsFile().load(d, same, cfg);
    TEST_EQUAL(same.size(), exp.size()) // one spectrum per frame in every export mode
  }

  // the zipped .d directory
  const std::string archive = tmp.getPath() + "/lc.d.zip";
  ZipArchiveFile::zipDirectory(tmp.getPath() + "/lc", archive);
  MSExperiment zipped;
  BrukerTimsFile().load(archive, zipped);
  TEST_EQUAL(zipped.size(), 4)
  if (zipped.size() == 4) TEST_EQUAL(zipped[1].getPrecursors().size(), 1)

  // FileHandler reads it as Bruker data
  TEST_EQUAL(FileHandler::getType(d), FileTypes::BRUKER_TDF)
  MSExperiment handled;
  FileHandler().loadExperiment(d, handled, {FileTypes::BRUKER_TDF});
  TEST_EQUAL(handled.size(), 4)
  // with the source file rewritten, it keeps the format (BRUKER_TDF stands for TDF and TSF data)
  FileHandler().loadExperiment(d, handled, {FileTypes::BRUKER_TDF}, ProgressLogger::NONE, true);
  TEST_EQUAL(handled.getSourceFiles().size(), 1)
  if (handled.getSourceFiles().size() == 1)
  {
    TEST_STRING_EQUAL(handled.getSourceFiles()[0].getFileType(), "Bruker TSF format")
    TEST_STRING_EQUAL(handled.getSourceFiles()[0].getNativeIDTypeAccession(), "MS:1003283")
  }
}
END_SECTION

START_SECTION([EXTRA] TSF data: options and MALDI spots and what cannot be read)
{
  TempDir tmp;
  const std::vector<FakeTsfFrame> lc = {
    {1.0, 0, {0, 1}, {1206.0f, 1197486.0f}},
    {1.5, 2, {2}, {1256.0f}, 516.4264787230516},
    {2.0, 0, {1, 2}, {10.0f, 20.0f}},
    {3.0, 0, {}, {}}};
  const std::string d = writeFakeTsf(tmp.getPath() + "/lc.d", lc);
  const auto load = [&d](const BrukerTimsFile::Config& cfg)
  {
    MSExperiment exp;
    BrukerTimsFile().load(d, exp, cfg);
    std::string ids;
    for (const MSSpectrum& s : exp) ids += (ids.empty() ? "" : ",") + s.getNativeID().substr(6);
    return ids;
  };

  // the MS levels, frame ids and retention times to read select frames, each a spectrum; transform() gives the same
  {
    BrukerTimsFile::Config cfg;
    TEST_STRING_EQUAL(load(cfg), "1,2,3,4")
    cfg.load_ms2 = false;
    TEST_STRING_EQUAL(load(cfg), "1,3,4")
    cfg = BrukerTimsFile::Config();
    cfg.load_ms1 = false;
    TEST_STRING_EQUAL(load(cfg), "2")
    cfg = BrukerTimsFile::Config();
    cfg.frame_id_min = 2;
    cfg.frame_id_max = 3;
    TEST_STRING_EQUAL(load(cfg), "2,3")
    testTransformAgainstLoad(d, cfg);
    cfg = BrukerTimsFile::Config();
    cfg.rt_min_sec = 1.2;
    cfg.rt_max_sec = 2.0;
    TEST_STRING_EQUAL(load(cfg), "2,3")
    cfg.rt_selects_spectra = true;
    TEST_STRING_EQUAL(load(cfg), "2,3")
    testTransformAgainstLoad(d, cfg);
  }

  // the options that concern ion mobility or DDA-PASEF precursors do not apply
  {
    const auto rejected = [&d](const std::function<void(BrukerTimsFile::Config&)>& set)
    {
      BrukerTimsFile::Config cfg;
      set(cfg);
      MSExperiment exp;
      try
      {
        BrukerTimsFile().load(d, exp, cfg);
      }
      catch (const Exception::InvalidParameter&)
      {
        return true;
      }
      return false;
    };
    TEST_TRUE(rejected([](BrukerTimsFile::Config& c) { c.im_min = 0.8; }))
    TEST_TRUE(rejected([](BrukerTimsFile::Config& c) { c.ms1_centroid_algo = BrukerTimsFile::Config::CentroidAlgo::HILL_BASED; }))
    TEST_TRUE(rejected([](BrukerTimsFile::Config& c) { c.ms1_n_neighbors = 1; }))
    TEST_TRUE(rejected([](BrukerTimsFile::Config& c) { c.ms1_min_support = 1; }))
    TEST_TRUE(rejected([](BrukerTimsFile::Config& c) { c.dia_ms2_n_neighbors = 1; }))
    TEST_TRUE(rejected([](BrukerTimsFile::Config& c) { c.isotopic_prefilter = true; }))
    TEST_TRUE(rejected([](BrukerTimsFile::Config& c) { c.calibrate = true; }))
    TEST_TRUE(rejected([](BrukerTimsFile::Config& c) { c.pressure_compensation = BrukerTimsFile::Config::PressureCompensation::GLOBAL; }))
    TEST_TRUE(rejected([](BrukerTimsFile::Config& c) { c.tims_calibration_strategy = BrukerTimsFile::Config::TimsCalibrationStrategy::RATIONAL; }))
    TEST_TRUE(!rejected([](BrukerTimsFile::Config& c) { c.export_mode = BrukerTimsFile::Config::FRAME; }))
    BrukerTimsFile::Config im;
    im.im_max = 1.0;
    MSExperiment none;
    ComparingConsumer consumer(none);
    TEST_EXCEPTION(Exception::InvalidParameter, BrukerTimsFile().transform(d, &consumer, im))

    // FileHandler does not pass an ion mobility range on for TSF data: its spectra, without ion mobility, pass it
    FileHandler fh;
    fh.getOptions().setIMRange(DRange<1>(0.8, 1.0));
    MSExperiment handled;
    fh.loadExperiment(d, handled, {FileTypes::BRUKER_TDF});
    TEST_EQUAL(handled.size(), 4)
  }

  // m/z: the linear model of GlobalMetadata with LINEAR (tens of ppm off); the SDK is required by BRUKER_SDK
  {
    BrukerTimsFile::Config cfg;
    cfg.tims_calibration_strategy = BrukerTimsFile::Config::TimsCalibrationStrategy::LINEAR;
    MSExperiment exp;
    BrukerTimsFile().load(d, exp, cfg);
    TEST_EQUAL(exp.size(), 4)
    if (!exp.empty() && exp[0].size() == 2)
    {
      TEST_TRUE(tsfPpm(exp[0][1], 1) > 1e-4)
      TEST_TRUE(tsfPpm(exp[0][1], 1) < 1000.0)
    }
    cfg.tims_calibration_strategy = BrukerTimsFile::Config::TimsCalibrationStrategy::BRUKER_SDK;
    cfg.bruker_sdk_path = tmp.getPath() + "/no_such_sdk.dll";
    TEST_EXCEPTION(Exception::FileNotReadable, BrukerTimsFile().load(d, exp, cfg))
    // with AUTO, an SDK that cannot be loaded is skipped (with a warning)
    cfg.tims_calibration_strategy = BrukerTimsFile::Config::TimsCalibrationStrategy::AUTO;
    BrukerTimsFile().load(d, exp, cfg);
    TEST_EQUAL(exp.size(), 4)
    if (!exp.empty() && exp[0].size() == 2) TEST_TRUE(tsfPpm(exp[0][1], 1) < 1e-4)

    // with an MzCalibration table that cannot be used here (ModelType 3) and no linear model only the SDK can give m/z:
    // it is tried (BRUKER_SDK fails on the SDK, not on the calibration); without a usable SDK the data cannot be read
    const std::string uncalibrated = writeFakeTsf(tmp.getPath() + "/uncalibrated.d", lc);
    {
      SqliteConnector conn(uncalibrated + "/analysis.tsf", SqliteConnector::SqlOpenMode::READWRITE);
      conn.executeStatement("UPDATE MzCalibration SET ModelType = 3;");
      conn.executeStatement("DELETE FROM GlobalMetadata WHERE Key IN ('MzAcqRangeLower', 'MzAcqRangeUpper');");
    }
    cfg.tims_calibration_strategy = BrukerTimsFile::Config::TimsCalibrationStrategy::BRUKER_SDK;
    TEST_EXCEPTION(Exception::FileNotReadable, BrukerTimsFile().load(uncalibrated, exp, cfg))
    cfg.tims_calibration_strategy = BrukerTimsFile::Config::TimsCalibrationStrategy::AUTO;
    TEST_TRUE(hasText(parseErrorOf([&] { BrukerTimsFile().load(uncalibrated, exp, cfg); }), "no usable m/z calibration"))
  }

  // MALDI spots: the spot name as the MetaValue maldi_spot_id, as the mzML reader stores the spotID of a spectrum
  {
    const std::string spot = writeFakeTsf(tmp.getPath() + "/spot.d", {{0.0, 0, {0, 1, 2}, {1.0f, 2.0f, 3.0f}, 0.0, "C2"}},
                                          "SingleSpectra");
    MSExperiment exp;
    BrukerTimsFile().load(spot, exp);
    TEST_EQUAL(exp.size(), 1)
    if (exp.size() == 1) TEST_STRING_EQUAL(exp[0].getMetaValue("maldi_spot_id").toString(), "C2")
    // a MALDI imaging run is read in export mode FRAME only (by BrukerTimsImagingFile), as TDF data
    const std::string imaging = writeFakeTsf(tmp.getPath() + "/imaging.d", {{0.0, 0, {0}, {1.0f}, 0.0, "R00X0Y0"}}, "Imaging");
    TEST_EXCEPTION(Exception::InvalidFileType, BrukerTimsFile().load(imaging, exp))
    BrukerTimsFile::Config frame;
    frame.export_mode = BrukerTimsFile::Config::FRAME;
    BrukerTimsFile().load(imaging, exp, frame);
    TEST_EQUAL(exp.size(), 1)
  }

  // what cannot be read: DIA functions, another compression, frame data that does not match analysis.tsf
  {
    ExperimentalSettings settings;
    TEST_EXCEPTION(Exception::ParseError, BrukerTimsFile().readDIAMetadata(d, settings))
    RegularSwathFileConsumer swath;
    TEST_EXCEPTION(Exception::ParseError, BrukerTimsFile().loadDIAStreaming(d, swath))
    MSExperiment exp;
    TEST_EXCEPTION(Exception::ParseError, BrukerTimsFile().load(writeFakeTsf(tmp.getPath() + "/c2.d", lc, "", "2"), exp))
    const std::string truncated = writeFakeTsf(tmp.getPath() + "/truncated.d", lc);
    std::filesystem::resize_file(truncated + "/analysis.tsf_bin", 20);
    TEST_EXCEPTION(Exception::ParseError, BrukerTimsFile().load(truncated, exp))

    // a line spectrum that is not zstd data (here: its magic number overwritten)
    const std::string invalid = writeFakeTsf(tmp.getPath() + "/invalid.d", lc);
    {
      std::fstream bin((invalid + "/analysis.tsf_bin").c_str(), std::ios::binary | std::ios::in | std::ios::out);
      bin.seekp(8); // behind the header of frame 1
      bin.write("XXXX", 4);
    }
    TEST_TRUE(hasText(parseErrorOf([&] { BrukerTimsFile().load(invalid, exp); }), "frame 1: line spectrum for 2 peaks: "))
    // a line spectrum with more peaks than NumPeaks: decompressed up to the size of NumPeaks peaks only
    const std::string larger = writeFakeTsf(tmp.getPath() + "/larger.d", lc);
    SqliteConnector(larger + "/analysis.tsf", SqliteConnector::SqlOpenMode::READWRITE).executeStatement(
      "UPDATE Frames SET NumPeaks = 1 WHERE Id = 1;");
    TEST_TRUE(hasText(parseErrorOf([&] { BrukerTimsFile().load(larger, exp); }), "larger than 12 bytes"))
    // a block size beyond the end of the file is reported before any memory is taken for it
    const std::string huge = writeFakeTsf(tmp.getPath() + "/huge.d", lc);
    {
      std::fstream bin((huge + "/analysis.tsf_bin").c_str(), std::ios::binary | std::ios::in | std::ios::out);
      // frame 1's block size and line spectrum size: reading the line spectrum would take 4 GiB
      const uint32_t sizes[2] = {0xFFFFFFF0u, 0xFFFFFFE0u};
      bin.write(reinterpret_cast<const char*>(sizes), sizeof(sizes));
    }
    TEST_TRUE(hasText(parseErrorOf([&] { BrukerTimsFile().load(huge, exp); }), "ends behind the end of the file"))

    // without analysis.tsf_bin the consumer gets nothing, as for TDF data without analysis.tdf_bin
    const std::string no_bin = writeFakeTsf(tmp.getPath() + "/no_bin.d", lc);
    std::filesystem::remove(no_bin + "/analysis.tsf_bin");
    MSDataStoringConsumer no_bin_consumer;
    TEST_EXCEPTION(Exception::FileNotReadable, BrukerTimsFile().transform(no_bin, &no_bin_consumer))
    TEST_TRUE(no_bin_consumer.getData().getSourceFiles().empty())
    TEST_EQUAL(no_bin_consumer.getData().size(), 0)

    // a frame without a block (TimsId NULL) is read only if it has no peaks, instead of reading the first frame's block
    const std::string no_block = writeFakeTsf(tmp.getPath() + "/no_block.d", lc);
    SqliteConnector(no_block + "/analysis.tsf", SqliteConnector::SqlOpenMode::READWRITE).executeStatement(
      "UPDATE Frames SET TimsId = NULL WHERE Id = 4;"); // no peaks
    BrukerTimsFile().load(no_block, exp);
    TEST_EQUAL(exp.size(), 4)
    SqliteConnector(no_block + "/analysis.tsf", SqliteConnector::SqlOpenMode::READWRITE).executeStatement(
      "UPDATE Frames SET TimsId = NULL WHERE Id = 2;"); // one peak
    TEST_TRUE(hasText(parseErrorOf([&] { BrukerTimsFile().load(no_block, exp); }), "frame 2 has 1 peaks, but no offset"))
  }
}
END_SECTION

START_SECTION([EXTRA] an incomplete or corrupt analysis.tdf_bin is reported instead of read past its end)
{
  // opentims reads every frame at its offset (Frames.TimsId) without comparing it with the size of analysis.tdf_bin,
  // so a file that was not completely copied, or that the acquisition was still writing, made the reader read past
  // the end of the file (segmentation fault or bus error). The read functions report such data as ParseError before
  // opentims gets it. SDK-free, no test data needed.
  TempDir tmp;
  BrukerTimsFile f;
  MSExperiment exp;
  BrukerTimsFile::Config frame_mode;
  frame_mode.export_mode = BrukerTimsFile::Config::FRAME;
  const std::vector<SyntheticFrame> run = {{1, 0, '+', 0}, {2, 0, '+', 0}, {3, 0, '+', 0}}; // 3 frames of 8 bytes

  // the complete run is read: a spectrum (without peaks) per frame
  f.load(makeSyntheticTdf(tmp.getPath() + "/complete.d", run), exp, frame_mode);
  TEST_EQUAL(exp.size(), 3)

  // every read function reports the data, naming the run
  const auto reported = [&](const std::string& d, const std::string& expected)
  {
    ExperimentalSettings settings;
    TEST_EQUAL(hasText(parseErrorOf([&] { f.load(d, exp, frame_mode); }), expected), true)
    TEST_EQUAL(hasText(parseErrorOf([&] { f.load(d, exp); }), expected), true)
    TEST_EQUAL(hasText(parseErrorOf([&] { MSDataStoringConsumer consumer; f.transform(d, &consumer); }), expected), true)
    TEST_EQUAL(hasText(parseErrorOf([&] { f.readDIAMetadata(d, settings); }), expected), true)
    TEST_EQUAL(hasText(parseErrorOf([&] { RegularSwathFileConsumer consumer; f.loadDIAStreaming(d, consumer); }), expected), true)
    TEST_EQUAL(hasText(parseErrorOf([&] { f.load(d, exp); }), d), true)
  };

  // analysis.tdf_bin cut within the header of the last frame, and before the last frame
  for (const int size : {20, 8})
  {
    const std::string d = makeSyntheticTdf(tmp.getPath() + "/cut_" + std::to_string(size) + ".d", run);
    std::filesystem::resize_file(to_path(d + "/analysis.tdf_bin"), size);
    reported(d, "analysis.tdf_bin is incomplete: it has " + std::to_string(size) + " bytes, but frame 3 takes bytes 16 to 24");
  }
  // cut within the data of the last frame: its header is there, but the size it gives runs past the end
  {
    const std::string d = makeSyntheticTdf(tmp.getPath() + "/cut_data.d", {{1, 0, '+', 0}, {2, 0, '+', 5}}); // 8 + 24 bytes
    std::filesystem::resize_file(to_path(d + "/analysis.tdf_bin"), 28);
    reported(d, "analysis.tdf_bin is incomplete: it has 28 bytes, but frame 2 takes bytes 8 to 32");
  }
  // a negative offset into analysis.tdf_bin
  {
    const std::string d = makeSyntheticTdf(tmp.getPath() + "/negative.d", run);
    SqliteConnector(d + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE).executeStatement("UPDATE Frames SET TimsId = -8 WHERE Id = 2;");
    reported(d, "analysis.tdf is corrupt: frame 2 has a negative offset (-8)");
  }
  // a frame whose header gives a size smaller than the header itself
  {
    const std::string d = makeSyntheticTdf(tmp.getPath() + "/zero_size.d", run);
    {
      std::fstream bin((d + "/analysis.tdf_bin").c_str(), std::ios::in | std::ios::out | std::ios::binary);
      bin.seekp(16);
      bin.write("\0\0\0\0", 4);
    }
    reported(d, "analysis.tdf_bin is corrupt: frame 3 at byte 16 has a size of 0 bytes");
  }
  // a .d.zip archive of an incomplete run
  {
    const std::string d = makeSyntheticTdf(tmp.getPath() + "/archive/run.d", run);
    std::filesystem::resize_file(to_path(d + "/analysis.tdf_bin"), 8);
    const std::string archive = tmp.getPath() + "/incomplete.d.zip";
    ZipArchiveFile::zipDirectory(tmp.getPath() + "/archive", archive);
    TEST_EQUAL(hasText(parseErrorOf([&] { f.load(archive, exp); }), "analysis.tdf_bin is incomplete"), true)
  }
}
END_SECTION

#ifdef OPENTIMS_TSF_TEST_DATA
START_SECTION([EXTRA] TSF data: an LC-MS run with TIMS off as the Bruker SDK reads it)
{
  // MassIVE MSV000095813, 'Molecular Networking_OE_timsOFF.d'. TIMSCONVERT 2.0.0 (Bruker SDK, centroid mode) gives 20751
  // spectra (9245 MS1, 11506 MS2) with 10312288 peaks; the m/z of every peak agrees with it within 1e-9 ppm.
  MSExperiment exp;
  BrukerTimsFile().load(OPENTIMS_TSF_TEST_DATA, exp);
  Size ms1 = 0, ms2 = 0, peaks = 0;
  const MSSpectrum* frame2 = nullptr;
  for (const MSSpectrum& spec : exp)
  {
    (spec.getMSLevel() == 1 ? ms1 : ms2) += 1;
    peaks += spec.size();
    if (spec.getNativeID() == "frame=2") frame2 = &spec;
  }
  TEST_EQUAL(exp.size(), 20751)
  TEST_EQUAL(ms1, 9245)
  TEST_EQUAL(ms2, 11506)
  TEST_EQUAL(peaks, 10312288)
  TEST_NOT_EQUAL(frame2, nullptr)
  ABORT_IF(frame2 == nullptr)
  TEST_EQUAL(frame2->getPrecursors().size(), 1)
  TEST_EQUAL(frame2->size(), 33)
  if (frame2->getPrecursors().size() == 1 && !frame2->empty()) // the checks above fail otherwise
  {
    const Precursor& p = frame2->getPrecursors()[0];
    TEST_REAL_SIMILAR(p.getMZ(), 516.4264787230516)
    TEST_REAL_SIMILAR(p.getIsolationWindowLowerOffset(), 2.032852957446103)
    TEST_EQUAL(p.getCharge(), 1)
    TEST_REAL_SIMILAR(double(p.getMetaValue("collision energy")), 20.0) // eV
    const double base_peak = std::max_element(frame2->begin(), frame2->end(),
      [](const Peak1D& a, const Peak1D& b) { return a.getIntensity() < b.getIntensity(); })->getMZ();
    TEST_TRUE(std::abs(base_peak - 327.25177912720835) / 327.25177912720835 * 1e6 < 1e-4) // SDK, ppm
  }
  const TransformParity parity = testTransformAgainstLoad(OPENTIMS_TSF_TEST_DATA, BrukerTimsFile::Config());
  TEST_EQUAL(parity.expected_size, 20751)
}
END_SECTION
#endif

START_SECTION([EXTRA] frames that cannot be decoded are reported as ParseError)
{
  // opentims throws std::runtime_error for frame data it cannot decompress (a corrupt analysis.tdf_bin). The exception
  // left the reader as it was, so a TOPP tool, which catches OpenMS exceptions only, ended in std::terminate.
  TempDir tmp;
  BrukerTimsFile f;
  MSExperiment exp;
  BrukerTimsFile::Config frame_mode;
  frame_mode.export_mode = BrukerTimsFile::Config::FRAME;
  const std::string d = makeSyntheticTdf(tmp.getPath() + "/corrupt.d", {{1, 0, '+', 0}, {2, 0, '+', 5}, {3, 0, '+', 0}});

  const std::string expected = "Cannot read the Bruker TDF data: Frame 2: error uncompressing frame";
  TEST_EQUAL(hasText(parseErrorOf([&] { f.load(d, exp, frame_mode); }), expected), true)
  TEST_EQUAL(hasText(parseErrorOf([&] { f.load(d, exp); }), expected), true)
  TEST_EQUAL(hasText(parseErrorOf([&] { MSDataStoringConsumer consumer; f.transform(d, &consumer, frame_mode); }), expected), true)
  TEST_EQUAL(hasText(parseErrorOf([&] { f.load(d, exp); }), d), true)

  // a frame range without the corrupt frame is read
  BrukerTimsFile::Config first_frame = frame_mode;
  first_frame.frame_id_max = 1;
  f.load(d, exp, first_frame);
  TEST_EQUAL(exp.size(), 1)
}
END_SECTION

START_SECTION([EXTRA] reading a TDF leaves the C locale of the process as it is)
{
  // opentims before 1.2.1 set the global locale to "C" while it read the Frames table, and with it the C locale of the
  // whole process. Every C locale other than "C" shows that, so no decimal-comma locale is needed.
  const std::string initial = std::setlocale(LC_ALL, nullptr);
  std::string before;
  for (const char* name : {"C.UTF-8", "C.utf8", "en_US.UTF-8", ".UTF-8"})
  {
    const char* set = std::setlocale(LC_ALL, name);
    if (set != nullptr && std::string(set) != "C")
    {
      before = set;
      break;
    }
  }
  if (before.empty())
  {
    STATUS("no C locale other than \"C\" available: skipped")
  }
  else
  {
    TempDir tmp;
    BrukerTimsFile f;
    MSExperiment exp;
    f.load(makeSyntheticTdf(tmp.getPath() + "/locale.d", {{1, 0, '+', 0}}), exp);
    TEST_STRING_EQUAL(std::setlocale(LC_ALL, nullptr), before)
  }
  std::setlocale(LC_ALL, initial.c_str());
}
END_SECTION

START_SECTION([EXTRA] exceptions of the consumer and running out of memory are not reported as errors in the data)
{
  // Only errors in the data become ParseError. An exception that the consumer of transform() or loadDIAStreaming() throws
  // (e.g. the one pyOpenMS throws when a Python callback raises) leaves the reader as it is, and so does std::bad_alloc.
  TempDir tmp;
  BrukerTimsFile f;
  const std::string d = makeSyntheticTdf(tmp.getPath() + "/dia.d", {{1, 0, '+', 0}, {2, 9, '+', 0}, {3, 0, '+', 0}});
  addSyntheticDIAWindows(d, {2});

  // what a call throws
  const auto thrown = [](const std::function<void()>& call) -> std::string
  {
    try
    {
      call();
    }
    catch (const Exception::BaseException& e)
    {
      return std::string("OpenMS ") + e.getName() + ": " + e.what();
    }
    catch (const std::bad_alloc&)
    {
      return "std::bad_alloc";
    }
    catch (const std::runtime_error& e)
    {
      return std::string("std::runtime_error: ") + e.what();
    }
    catch (...)
    {
      return "another exception";
    }
    return "nothing";
  };
  const std::function<void()> runtime_error = [] { throw std::runtime_error("Python callback consumeSpectrum raised an exception"); };
  const std::function<void()> bad_alloc = [] { throw std::bad_alloc(); };

  class ThrowingConsumer : public MSDataStoringConsumer
  {
  public:
    explicit ThrowingConsumer(std::function<void()> raise) : raise_(std::move(raise)) {}
    void consumeSpectrum(SpectrumType&) override { raise_(); }

  private:
    std::function<void()> raise_;
  };
  class ThrowingSwathConsumer : public RegularSwathFileConsumer
  {
  public:
    ThrowingSwathConsumer(const std::vector<OpenSwath::SwathMap>& boundaries, std::function<void()> raise) :
      RegularSwathFileConsumer(boundaries), raise_(std::move(raise))
    {
    }
    void consumeSpectrum(MapType::SpectrumType&) override { raise_(); }

  private:
    std::function<void()> raise_;
  };

  TEST_STRING_EQUAL(thrown([&] { ThrowingConsumer consumer(runtime_error); f.transform(d, &consumer); }),
                    "std::runtime_error: Python callback consumeSpectrum raised an exception")
  TEST_STRING_EQUAL(thrown([&] { ThrowingConsumer consumer(bad_alloc); f.transform(d, &consumer); }), "std::bad_alloc")
  ExperimentalSettings settings;
  const std::vector<OpenSwath::SwathMap> boundaries = f.readDIAMetadata(d, settings).boundaries;
  TEST_STRING_EQUAL(thrown([&] { ThrowingSwathConsumer consumer(boundaries, runtime_error); f.loadDIAStreaming(d, consumer); }),
                    "std::runtime_error: Python callback consumeSpectrum raised an exception")
  // an OpenMS exception of the consumer leaves as it is as well
  TEST_EQUAL(hasText(thrown([&] { ThrowingConsumer consumer([] { throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "out.mzML"); });
                                 f.transform(d, &consumer); }), "OpenMS UnableToCreateFile"), true)

  // the same for TSF data
  const std::string tsf = writeFakeTsf(tmp.getPath() + "/tsf.d", {{1.0, 0, {0, 1}, {1206.0f, 1197486.0f}}});
  TEST_STRING_EQUAL(thrown([&] { ThrowingConsumer consumer(runtime_error); f.transform(tsf, &consumer); }),
                    "std::runtime_error: Python callback consumeSpectrum raised an exception")
  TEST_STRING_EQUAL(thrown([&] { ThrowingConsumer consumer(bad_alloc); f.transform(tsf, &consumer); }), "std::bad_alloc")
}
END_SECTION

START_SECTION([EXTRA] DIA-PASEF frames that the Frames table lacks are skipped)
{
  // DiaFrameMsMsInfo may name frames that the Frames table of an incomplete or edited analysis.tdf lacks. The DIA
  // loaders looked them up regardless and threw std::out_of_range, which ended TOPP tools in std::terminate. They skip
  // them now, as the DDA loader skips the missing frames of a precursor, and readDIAMetadata() does not count them.
  TempDir tmp;
  BrukerTimsFile f;
  const std::string d = makeSyntheticTdf(tmp.getPath() + "/dia.d", {{1, 0, '+', 0}, {2, 9, '+', 0}, {3, 0, '+', 0}, {4, 9, '+', 0}});
  addSyntheticDIAWindows(d, {2, 4, 6}); // frame 6 is not in the Frames table

  // the MS1 frames give spectra (without peaks); the MS2 frames have no peaks in either window
  MSExperiment exp;
  f.load(d, exp);
  TEST_EQUAL(exp.size(), 2)
  TEST_EQUAL(spectrumPointers(exp, 1).size(), 2)
  MSDataStoringConsumer streamed;
  f.transform(d, &streamed);
  TEST_EQUAL(streamed.getData().size(), 2)

  ExperimentalSettings settings;
  const BrukerTimsFile::DIAStreamingMetadata meta = f.readDIAMetadata(d, settings);
  TEST_EQUAL(meta.boundaries.size(), 2)
  TEST_EQUAL(meta.nr_ms1_spectra, 2)
  TEST_EQUAL(meta.nr_ms2_spectra.size(), 2)
  for (const int count : meta.nr_ms2_spectra)
  {
    TEST_EQUAL(count, 2) // frames 2 and 4 of the window group, not 6
  }
  InspectableSwathConsumer consumer(meta.boundaries);
  consumer.setExperimentalSettings(settings);
  f.loadDIAStreaming(d, consumer);
  TEST_EQUAL(consumer.ms1Map() != nullptr, true)
  ABORT_IF(consumer.ms1Map() == nullptr)
  TEST_EQUAL(consumer.ms1Map()->size(), 2)
}
END_SECTION

START_SECTION([EXTRA] loadDIAStreaming() gives the same MS2 spectra in the same order with any number of decoding threads)
{
  // The MS2 frames of loadDIAStreaming() are decoded in batches of 256 frames, by a team of its own
  // (dia_ms2_decode_threads) or by the threads of the caller (dia_ms2_parallel_for). The spectra and their order are
  // those of decoding one frame after the other, over several batches and with frames that give no spectrum. Errors
  // in the data and errors of the caller's loop leave the parallel work as exceptions.
  TempDir tmp;
  BrukerTimsFile f;
  std::vector<SyntheticFrame> frames{{1, 0, '+', 0}};
  std::map<uint32_t, std::vector<SyntheticPeak>> peaks{{1, {{100, 1000, 10}}}};
  std::vector<uint32_t> dia;
  for (uint32_t id = 2; id <= 600; ++id) // one window group of 599 frames: three batches
  {
    frames.push_back({id, 9, '+', 0});
    dia.push_back(id);
    if (id % 7 == 0) continue; // no peaks: no spectra
    peaks[id] = {{100, 1000 + id, 10 + id}, {200, 900 + id, 5}};
    if (id % 5 != 0) peaks[id].push_back({700, 2000 + 2 * id, 20 + id}); // the second window only sometimes
  }
  const std::string d = makeSyntheticTdf(tmp.getPath() + "/many.d", frames, peaks);
  addSyntheticDIAWindows(d, dia);
  // frame 300, in the second batch, cannot be decoded
  std::vector<SyntheticFrame> corrupt_frames = frames;
  corrupt_frames[299] = {300, 9, '+', 5};
  std::map<uint32_t, std::vector<SyntheticPeak>> corrupt_peaks = peaks;
  corrupt_peaks.erase(300);
  const std::string corrupt = makeSyntheticTdf(tmp.getPath() + "/corrupt.d", corrupt_frames, corrupt_peaks);
  addSyntheticDIAWindows(corrupt, dia);

  const auto stream = [&f](const std::string& path, const BrukerTimsFile::Config& config)
  {
    ExperimentalSettings settings;
    auto consumer = std::make_unique<InspectableSwathConsumer>(f.readDIAMetadata(path, settings, config).boundaries);
    consumer->setExperimentalSettings(settings);
    f.loadDIAStreaming(path, *consumer, config);
    return consumer;
  };
  const auto difference = [](const InspectableSwathConsumer& expected, const InspectableSwathConsumer& actual)
  {
    std::string result;
    for (Size window = 0; window < 2; ++window)
    {
      if (expected.swathMap(window) == nullptr || actual.swathMap(window) == nullptr)
      {
        result += "no map of window " + std::to_string(window) + "; ";
        continue;
      }
      result += spectraDifference(spectrumPointers(*expected.swathMap(window)), spectrumPointers(*actual.swathMap(window)));
    }
    return result;
  };
  // a loop of the caller: thread t runs the indices t, t + threads, ... with slot t
  const auto threadLoop = [](int threads)
  {
    return [threads](long n, const std::function<void(long, int)>& body)
    {
      std::vector<std::thread> team;
      for (int t = 0; t < threads; ++t)
      {
        team.emplace_back([&body, n, threads, t] { for (long i = t; i < n; i += threads) body(i, t); });
      }
      for (std::thread& thread : team) thread.join();
    };
  };

  BrukerTimsFile::Config serial;
  serial.dia_ms2_decode_threads = 1;
  const auto expected = stream(d, serial);
  TEST_EQUAL(expected->swathMap(0) != nullptr && expected->swathMap(1) != nullptr, true)
  ABORT_IF(expected->swathMap(0) == nullptr || expected->swathMap(1) == nullptr)
  TEST_EQUAL(expected->swathMap(0)->size(), 514) // the 599 frames less the 85 without peaks
  TEST_EQUAL(expected->swathMap(1)->size(), 411) // less those without a peak in the second window as well
  for (const int threads : {2, 4, 7})
  {
    BrukerTimsFile::Config config;
    config.dia_ms2_decode_threads = threads;
    TEST_STRING_EQUAL(difference(*expected, *stream(d, config)), "")
  }
  for (const int threads : {1, 3})
  {
    BrukerTimsFile::Config config;
    config.dia_ms2_parallel_for = threadLoop(threads);
    config.dia_ms2_parallel_for_slots = threads;
    TEST_STRING_EQUAL(difference(*expected, *stream(d, config)), "")
  }

  // a frame that cannot be decoded is a ParseError, with a team of its own and with the caller's loop
  const std::string expected_error = "Cannot read the Bruker TDF data: Frame 300: error uncompressing frame";
  for (const int threads : {1, 4})
  {
    BrukerTimsFile::Config config;
    config.dia_ms2_decode_threads = threads;
    TEST_EQUAL(hasText(parseErrorOf([&] { stream(corrupt, config); }), expected_error), true)
  }
  BrukerTimsFile::Config caller;
  caller.dia_ms2_parallel_for = threadLoop(3);
  caller.dia_ms2_parallel_for_slots = 3;
  TEST_EQUAL(hasText(parseErrorOf([&] { stream(corrupt, caller); }), expected_error), true)

  // a slot out of range and an index that the loop leaves out are errors of the caller
  BrukerTimsFile::Config bad_slot;
  bad_slot.dia_ms2_parallel_for = threadLoop(3);
  bad_slot.dia_ms2_parallel_for_slots = 2;
  TEST_EXCEPTION(Exception::InvalidParameter, stream(d, bad_slot))
  BrukerTimsFile::Config skipping;
  skipping.dia_ms2_parallel_for = [](long n, const std::function<void(long, int)>& body) { for (long i = 1; i < n; ++i) body(i, 0); };
  TEST_EXCEPTION(Exception::InvalidParameter, stream(d, skipping))
  BrukerTimsFile::Config twice;
  twice.dia_ms2_parallel_for = [](long n, const std::function<void(long, int)>& body) { for (long i = 0; i < n; ++i) body(i, 0); body(0, 0); };
  TEST_EXCEPTION(Exception::InvalidParameter, stream(d, twice))
}
END_SECTION

START_SECTION([EXTRA] the calibration in use is logged at debug level; fallbacks name their axis)
{
  // The usual calibration (MzCalibration for m/z, TimsCalibration for 1/K0) is not news: it is logged only with -debug.
  // A fallback to the linear model is a warning that names the axis.
  const UnsetEnvironmentVariable no_sdk("OPENMS_BRUKER_SDK_PATH"); // with a Bruker SDK, AUTO does not fall back
  TempDir tmp;
  MSExperiment exp;

  // TSF run with a usable MzCalibration table
  const std::string tsf = writeFakeTsf(tmp.getPath() + "/tsf.d", {{1.0, 0, {0, 1}, {1206.0f, 1197486.0f}}});
  const std::string tsf_info = infoOf([&] { BrukerTimsFile().load(tsf, exp); });
  TEST_EQUAL(exp.size(), 1)
  TEST_FALSE(hasText(tsf_info, "MzCalibration table"))

  // TDF run without calibration tables: m/z and 1/K0 fall back to the linear models, each with its own warning
  const std::string tdf = makeSyntheticTdf(tmp.getPath() + "/tdf.d", {{1, 0, '+', 0}});
  std::string tdf_info;
  const std::string tdf_warnings = warningsOf([&] { tdf_info = infoOf([&] { BrukerTimsFile().load(tdf, exp); }); });
  TEST_TRUE(hasText(tdf_warnings, "TIMS m/z calibration: MzCalibration table not usable"))
  TEST_TRUE(hasText(tdf_warnings, "TIMS 1/K0 calibration: TimsCalibration table not usable"))
  TEST_FALSE(hasText(tdf_info, "TIMS calibration:"))

  // the linear strategy is a choice: one info line for both axes, no warning about the 1/K0 axis
  BrukerTimsFile::Config linear;
  linear.tims_calibration_strategy = BrukerTimsFile::Config::TimsCalibrationStrategy::LINEAR;
  std::string linear_info;
  const std::string linear_warnings = warningsOf([&] { linear_info = infoOf([&] { BrukerTimsFile().load(tdf, exp, linear); }); });
  TEST_TRUE(hasText(linear_info, "TIMS calibration: linear m/z and 1/K0 (GlobalMetadata)"))
  TEST_FALSE(hasText(linear_warnings, "TIMS 1/K0 calibration"))
}
END_SECTION

START_SECTION([EXTRA] synchro-PASEF runs are read with a warning that they are not supported)
{
  // Synchro-PASEF moves the quadrupole along with the ion mobility scan, and analysis.tdf lists an isolation window for
  // every scan step (927 windows of one scan per frame in PXD037766). The DIA loaders make every window a spectrum of
  // its own (635,631 MS2 spectra of about 8 peaks for a 3 min run of that dataset); they did so without a word.
  TempDir tmp;
  BrukerTimsFile f;
  const std::vector<SyntheticFrame> run = {{1, 0, '+', 0}, {2, 9, '+', 0}, {3, 0, '+', 0}};
  std::vector<std::pair<uint32_t, uint32_t>> steps;
  for (uint32_t scan = 400; scan < 420; ++scan) { steps.emplace_back(scan, scan + 1); }
  const std::string synchro = makeSyntheticTdf(tmp.getPath() + "/synchro.d", run);
  addSyntheticDIAWindows(synchro, {2}, steps);
  const std::string warning = "20 of the 20 DIA isolation windows span fewer than 10 scans";

  MSExperiment exp;
  const std::string load_warnings = warningsOf([&] { f.load(synchro, exp); });
  TEST_TRUE(hasText(load_warnings, warning))
  TEST_TRUE(hasText(load_warnings, "synchro-PASEF"))
  TEST_EQUAL(load_warnings.find(warning, load_warnings.find(warning) + 1), std::string::npos) // once
  TEST_EQUAL(exp.size(), 2) // still read
  MSDataStoringConsumer streamed;
  TEST_TRUE(hasText(warningsOf([&] { f.transform(synchro, &streamed); }), warning))
  TEST_EQUAL(streamed.getData().size(), 2)
  ExperimentalSettings settings;
  BrukerTimsFile::DIAStreamingMetadata meta;
  TEST_FALSE(hasText(warningsOf([&] { meta = f.readDIAMetadata(synchro, settings); }), warning)) // the streaming warns
  TEST_EQUAL(meta.boundaries.size(), 20)
  InspectableSwathConsumer consumer(meta.boundaries);
  consumer.setExperimentalSettings(settings);
  TEST_TRUE(hasText(warningsOf([&] { f.loadDIAStreaming(synchro, consumer); }), warning))

  // export mode FRAME does not split frames by window
  BrukerTimsFile::Config frame_mode;
  frame_mode.export_mode = BrukerTimsFile::Config::FRAME;
  TEST_FALSE(hasText(warningsOf([&] { f.load(synchro, exp, frame_mode); }), warning))

  // diaPASEF windows span dozens to hundreds of scans (the 2 windows of 500 scans of addSyntheticDIAWindows())
  const std::string dia = makeSyntheticTdf(tmp.getPath() + "/dia.d", run);
  addSyntheticDIAWindows(dia, {2});
  TEST_FALSE(hasText(warningsOf([&] { f.load(dia, exp); }), "DIA isolation windows span"))
}
END_SECTION

START_SECTION([EXTRA] PASEF windows without a precursor are read as one MS2 spectrum each)
{
  // Acquisitions of a fixed target list (SIMSEF, iprm-PASEF) never fill the Precursors table: the Precursor of their
  // PasefFrameMsMsInfo rows is NULL. The reader joined the two tables, so it returned no MS2 spectrum for them, and
  // did not warn either (#10682). This run is like a SIMSEF spot: one PASEF frame with two target windows (scans
  // [100, 201) and [400, 501)), and a peak outside of both.
  TempDir tmp;
  const std::string d = makeSyntheticTdf(tmp.getPath() + "/simsef.d", {{1, 8, '+', 0}},
    {{1, {{120, 10000, 50}, {150, 20000, 100}, {180, 30000, 70}, {450, 40000, 80}, {700, 50000, 60}}}});
  const auto addTables = [](const std::string& run, const std::string& rows)
  {
    SqliteConnector conn(run + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE);
    conn.executeStatement("CREATE TABLE Precursors (Id INTEGER PRIMARY KEY, LargestPeakMz REAL, AverageMz REAL, "
                          "MonoisotopicMz REAL, Charge INTEGER, ScanNumber REAL, Intensity REAL, Parent INTEGER);");
    conn.executeStatement("CREATE TABLE PasefFrameMsMsInfo (Frame INTEGER NOT NULL, ScanNumBegin INTEGER NOT NULL, "
                          "ScanNumEnd INTEGER NOT NULL, IsolationMz REAL NOT NULL, IsolationWidth REAL NOT NULL, "
                          "CollisionEnergy REAL NOT NULL, Precursor INTEGER, PRIMARY KEY(Frame, ScanNumBegin)) WITHOUT ROWID;");
    if (!rows.empty()) conn.executeStatement("INSERT INTO PasefFrameMsMsInfo VALUES " + rows + ";");
  };
  addTables(d, "(1, 400, 501, 600.5, 3.0, 35.0, NULL), (1, 100, 201, 500.25, 2.0, 30.0, NULL)");

  // the peaks of the frame (by TOF index, so by m/z): m/z and 1/K0 of each
  BrukerTimsFile f;
  BrukerTimsFile::Config frame_mode;
  frame_mode.export_mode = BrukerTimsFile::Config::FRAME;
  MSExperiment frames;
  f.load(d, frames, frame_mode);
  TEST_EQUAL(frames.size(), 1)
  ABORT_IF(frames.size() != 1)
  const MSSpectrum& frame = frames[0];
  TEST_EQUAL(frame.size(), 5)
  ABORT_IF(frame.size() != 5 || !frame.containsIMData())
  const auto& frame_im = frame.getFloatDataArrays()[frame.getIMData().first];

  MSExperiment exp;
  const std::string warnings = warningsOf([&] { f.load(d, exp); });
  TEST_EQUAL(hasText(warnings, "no DDA-PASEF precursors"), false)
  TEST_EQUAL(exp.size(), 2)
  ABORT_IF(exp.size() != 2)
  std::map<std::string, const MSSpectrum*> by_id;
  for (const MSSpectrum& spec : exp) by_id[spec.getNativeID()] = &spec;
  TEST_EQUAL(by_id.count("frame=1 scan=100"), 1)
  TEST_EQUAL(by_id.count("frame=1 scan=400"), 1)
  ABORT_IF(by_id.count("frame=1 scan=100") != 1 || by_id.count("frame=1 scan=400") != 1)

  // the precursor is the target: its isolation window, charge 0, its collision energy, the 1/K0 of the middle scan of
  // the window (150 and 450, where the second and the fourth peak are); the peaks are those of the scans of the window
  const auto check = [&](const MSSpectrum& spec, double mz, double half_width, double collision_energy, size_t middle_peak,
                          const std::vector<size_t>& peaks)
  {
    TEST_EQUAL(spec.getMSLevel(), 2)
    TEST_EQUAL(spec.metaValueExists("bruker_precursor_id"), false)
    TEST_EQUAL(spec.getPrecursors().size(), 1)
    if (spec.getPrecursors().size() != 1) return;
    const Precursor& precursor = spec.getPrecursors()[0];
    TEST_REAL_SIMILAR(precursor.getMZ(), mz)
    TEST_REAL_SIMILAR(precursor.getIsolationWindowLowerOffset(), half_width)
    TEST_REAL_SIMILAR(precursor.getIsolationWindowUpperOffset(), half_width)
    TEST_EQUAL(precursor.getCharge(), 0)
    TEST_REAL_SIMILAR(double(precursor.getMetaValue("collision energy")), collision_energy)
    TEST_REAL_SIMILAR(spec.getDriftTime(), frame_im[middle_peak])
    TEST_REAL_SIMILAR(precursor.getDriftTime(), frame_im[middle_peak])
    TEST_EQUAL(spec.size(), peaks.size())
    if (spec.size() != peaks.size()) return;
    for (size_t i = 0; i < peaks.size(); ++i)
    {
      TEST_REAL_SIMILAR(spec[i].getMZ(), frame[peaks[i]].getMZ())
      TEST_REAL_SIMILAR(spec[i].getIntensity(), frame[peaks[i]].getIntensity())
    }
  };
  check(*by_id["frame=1 scan=100"], 500.25, 1.0, 30.0, 1, {0, 1, 2});
  check(*by_id["frame=1 scan=400"], 600.5, 1.5, 35.0, 3, {3});

  // written as it is read: the same spectra
  MSDataStoringConsumer streamed;
  f.transform(d, &streamed);
  TEST_EQUAL(streamed.getData().size(), 2)

  // the ion mobility range selects the windows by the ion mobility of their spectra (here that of the second window,
  // 300 scans of 0.001 1/K0 away from that of the first)
  BrukerTimsFile::Config im_range;
  im_range.im_min = frame_im[3] - 0.001;
  im_range.im_max = frame_im[3] + 0.001;
  f.load(d, exp, im_range);
  TEST_EQUAL(exp.size(), 1)
  ABORT_IF(exp.size() != 1)
  TEST_STRING_EQUAL(exp[0].getNativeID(), "frame=1 scan=400")

  // a run with PASEF frames but without any window gives no MS2 spectrum, and says so
  const std::string empty = makeSyntheticTdf(tmp.getPath() + "/empty.d", {{1, 8, '+', 0}}, {{1, {{150, 20000, 100}}}});
  addTables(empty, "");
  TEST_EQUAL(hasText(warningsOf([&] { f.load(empty, exp); }), "no DDA-PASEF precursors or isolation windows"), true)
  TEST_EQUAL(exp.size(), 0)
}
END_SECTION

START_SECTION([EXTRA] DDA-PASEF precursors have the collision energy and fragmentation mode of their frames)
{
  // two PASEF frames that both fragment precursor 1 at 30 eV and precursor 2 at 35 and 37 eV
  TempDir tmp;
  const std::string d = makeSyntheticTdf(tmp.getPath() + "/activation.d", {{1, 8, '+', 0}, {2, 8, '+', 0}},
    {{1, {{150, 20000, 100}, {450, 40000, 80}}}, {2, {{150, 20000, 100}, {450, 40000, 80}}}});
  const auto execute = [&d](const std::vector<std::string>& statements)
  {
    SqliteConnector conn(d + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE);
    for (const std::string& statement : statements) conn.executeStatement(statement);
  };
  execute({"CREATE TABLE Precursors (Id INTEGER PRIMARY KEY, LargestPeakMz REAL, AverageMz REAL, MonoisotopicMz REAL, "
           "Charge INTEGER, ScanNumber REAL, Intensity REAL, Parent INTEGER);",
           "INSERT INTO Precursors VALUES (1, 500.25, 500.3, 500.25, 2, 150.0, 1000.0, NULL), "
           "(2, 600.5, 600.6, 600.5, 2, 450.0, 1000.0, NULL);",
           "CREATE TABLE PasefFrameMsMsInfo (Frame INTEGER NOT NULL, ScanNumBegin INTEGER NOT NULL, ScanNumEnd INTEGER NOT NULL, "
           "IsolationMz REAL NOT NULL, IsolationWidth REAL NOT NULL, CollisionEnergy REAL NOT NULL, Precursor INTEGER, "
           "PRIMARY KEY(Frame, ScanNumBegin)) WITHOUT ROWID;",
           "INSERT INTO PasefFrameMsMsInfo VALUES (1, 100, 201, 500.25, 2.0, 30.0, 1), (2, 100, 201, 500.25, 2.0, 30.0, 1), "
           "(1, 400, 501, 600.5, 3.0, 35.0, 2), (2, 400, 501, 600.5, 3.0, 37.0, 2);"});

  BrukerTimsFile f;
  // the precursor of the spectrum of each precursor id
  const auto precursors = [&]
  {
    MSExperiment exp;
    f.load(d, exp);
    std::map<int, Precursor> result;
    for (const MSSpectrum& spec : exp)
    {
      if (spec.metaValueExists("bruker_precursor_id") && spec.getPrecursors().size() == 1)
        result[int(spec.getMetaValue("bruker_precursor_id"))] = spec.getPrecursors()[0];
    }
    return result;
  };
  std::map<int, Precursor> prec = precursors();
  TEST_EQUAL(prec.size(), 2)
  ABORT_IF(prec.size() != 2)
  // the collision energy is that of the rows of the precursor, and none if they differ
  TEST_REAL_SIMILAR(double(prec.at(1).getMetaValue("collision energy")), 30.0)
  TEST_EQUAL(prec.at(2).metaValueExists("collision energy"), false)
  // no fragmentation mode without the property
  TEST_EQUAL(prec.at(1).getActivationMethods().empty(), true)

  const std::set<Precursor::ActivationMethod> etd{Precursor::ActivationMethod::ETD};
  const std::set<Precursor::ActivationMethod> cid{Precursor::ActivationMethod::CID};
  // MSMSAuto_FragmentationMode (1: ETD) of the property group of the frames; group 2, which no frame has, does not count
  execute({"ALTER TABLE Frames ADD COLUMN PropertyGroup INTEGER;", "UPDATE Frames SET PropertyGroup = 1;",
           "CREATE TABLE PropertyDefinitions (Id INTEGER PRIMARY KEY, PermanentName TEXT);",
           "INSERT INTO PropertyDefinitions VALUES (7, 'MSMSAuto_FragmentationMode');",
           "CREATE TABLE GroupProperties (PropertyGroup INTEGER, Property INTEGER, Value);",
           "INSERT INTO GroupProperties VALUES (1, 7, 1), (2, 7, 0);"});
  prec = precursors();
  TEST_EQUAL(prec.size(), 2)
  TEST_EQUAL(prec.at(1).getActivationMethods() == etd, true)
  TEST_EQUAL(prec.at(2).getActivationMethods() == etd, true)

  // a value of the frame itself (0: CID) comes first
  execute({"CREATE TABLE FrameProperties (Frame INTEGER, Property INTEGER, Value);",
           "INSERT INTO FrameProperties VALUES (1, 7, 0), (2, 7, 0);"});
  prec = precursors();
  TEST_EQUAL(prec.size(), 2)
  TEST_EQUAL(prec.at(1).getActivationMethods() == cid, true)
  TEST_EQUAL(prec.at(2).getActivationMethods() == cid, true)

  // none if the frames differ: frame 1 has CID, frame 2 the ETD of its group
  execute({"DELETE FROM FrameProperties WHERE Frame = 2;"});
  prec = precursors();
  TEST_EQUAL(prec.size(), 2)
  TEST_EQUAL(prec.at(1).getActivationMethods().empty(), true)
  TEST_EQUAL(prec.at(2).getActivationMethods().empty(), true)

  // none if a frame has no value: frame 1 has the ETD of group 1, frame 2 is in group 3, which has no value
  execute({"DELETE FROM FrameProperties;", "UPDATE Frames SET PropertyGroup = 3 WHERE Id = 2;"});
  prec = precursors();
  TEST_EQUAL(prec.size(), 2)
  TEST_EQUAL(prec.at(1).getActivationMethods().empty(), true)
  TEST_EQUAL(prec.at(2).getActivationMethods().empty(), true)
}
END_SECTION

START_SECTION([EXTRA] spectra have the polarity of their frames)
{
  // Frames.Polarity ('+' or '-') was not read, so the polarity of every spectrum was unknown (also in mzML).
  TempDir tmp;
  BrukerTimsFile f;
  BrukerTimsFile::Config frame_mode;
  frame_mode.export_mode = BrukerTimsFile::Config::FRAME;
  // the polarities of the spectra: '+' positive, '-' negative, '?' unknown
  const auto polarities = [](const MSExperiment& exp)
  {
    std::string result;
    for (const MSSpectrum& s : exp)
    {
      const IonSource::Polarity polarity = s.getInstrumentSettings().getPolarity();
      result += polarity == IonSource::Polarity::POSITIVE ? '+' : polarity == IonSource::Polarity::NEGATIVE ? '-' : '?';
    }
    return result;
  };

  // a run of one polarity, as nearly all are; mzML has it as "negative scan"
  const std::string negative = makeSyntheticTdf(tmp.getPath() + "/negative.d", {{1, 0, '-', 0}, {2, 0, '-', 0}});
  MSExperiment exp;
  f.load(negative, exp, frame_mode);
  TEST_STRING_EQUAL(polarities(exp), "--")
  std::string mzml;
  MzMLFile().storeBuffer(mzml, exp);
  TEST_EQUAL(hasText(mzml, "accession=\"MS:1000129\" name=\"negative scan\""), true)

  // a run of both polarities: every spectrum has that of its frame, in every export mode and read function
  const std::string mixed = makeSyntheticTdf(tmp.getPath() + "/mixed.d", {{1, 0, '+', 0}, {2, 0, '-', 0}, {3, 0, '+', 0}});
  f.load(mixed, exp, frame_mode);
  TEST_STRING_EQUAL(polarities(exp), "+-+")
  f.load(mixed, exp); // AUTO: the MS1 frames of a run without DDA-PASEF precursors
  TEST_STRING_EQUAL(polarities(exp), "+-+")
  MSDataStoringConsumer streamed;
  f.transform(mixed, &streamed);
  TEST_STRING_EQUAL(polarities(streamed.getData()), "+-+")

  // DIA-PASEF data streamed into SWATH maps
  const std::string dia = makeSyntheticTdf(tmp.getPath() + "/dia.d", {{1, 0, '-', 0}, {2, 9, '-', 0}, {3, 0, '-', 0}});
  addSyntheticDIAWindows(dia, {2});
  ExperimentalSettings settings;
  InspectableSwathConsumer consumer(f.readDIAMetadata(dia, settings).boundaries);
  consumer.setExperimentalSettings(settings);
  f.loadDIAStreaming(dia, consumer);
  TEST_EQUAL(consumer.ms1Map() != nullptr, true)
  ABORT_IF(consumer.ms1Map() == nullptr)
  TEST_STRING_EQUAL(polarities(*consumer.ms1Map()), "--")
}
END_SECTION

START_SECTION([EXTRA] spectra have the scan window of the acquisition)
{
  // The m/z range of the acquisition (GlobalMetadata MzAcqRangeLower and MzAcqRangeUpper) was only used for the m/z
  // calibration, so the spectra had no scan window and mzML had no scanWindowList, which some tools need (MSBooster
  // filters the predicted fragments by it).
  TempDir tmp;
  BrukerTimsFile f;
  BrukerTimsFile::Config frame_mode;
  frame_mode.export_mode = BrukerTimsFile::Config::FRAME;
  // the scan windows of the spectra, "[<begin>,<end>]" each, nothing for a spectrum without one
  const auto windows = [](const MSExperiment& exp)
  {
    std::ostringstream os;
    for (const MSSpectrum& s : exp)
    {
      os << '(';
      for (const ScanWindow& w : s.getInstrumentSettings().getScanWindows()) os << '[' << w.begin << ',' << w.end << ']';
      os << ')';
    }
    return os.str();
  };

  // MS1 frames (makeSyntheticTdf(): MzAcqRangeLower 100, MzAcqRangeUpper 1700) in every export mode and read function
  const std::string ms1 = makeSyntheticTdf(tmp.getPath() + "/ms1.d", {{1, 0, '+', 0}, {2, 0, '+', 0}});
  MSExperiment exp;
  f.load(ms1, exp, frame_mode);
  TEST_STRING_EQUAL(windows(exp), "([100,1700])([100,1700])")
  f.load(ms1, exp); // AUTO: the MS1 frames of a run without DDA-PASEF precursors
  TEST_STRING_EQUAL(windows(exp), "([100,1700])([100,1700])")
  MSDataStoringConsumer streamed;
  f.transform(ms1, &streamed);
  TEST_STRING_EQUAL(windows(streamed.getData()), "([100,1700])([100,1700])")
  // mzML has it as the scanWindowList of the scan, and the mzML reader reads it back
  std::string mzml;
  MzMLFile().storeBuffer(mzml, exp);
  TEST_TRUE(hasText(mzml, "<scanWindowList count=\"1\">"))
  TEST_TRUE(hasText(mzml, "accession=\"MS:1000501\" name=\"scan window lower limit\" value=\"100\" unitAccession=\"MS:1000040\" "
                          "unitName=\"m/z\" unitCvRef=\"MS\""))
  TEST_TRUE(hasText(mzml, "accession=\"MS:1000500\" name=\"scan window upper limit\" value=\"1700\" unitAccession=\"MS:1000040\" "
                          "unitName=\"m/z\" unitCvRef=\"MS\""))
  MSExperiment reread;
  MzMLFile().loadBuffer(mzml, reread);
  TEST_STRING_EQUAL(windows(reread), "([100,1700])([100,1700])")

  // DDA-PASEF: the MS2 spectrum of a precursor
  const std::string dda = makeSyntheticTdf(tmp.getPath() + "/dda.d", {{1, 8, '+', 0}, {2, 8, '+', 0}},
    {{1, {{150, 20000, 100}}}, {2, {{150, 20000, 100}}}});
  {
    SqliteConnector conn(dda + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE);
    conn.executeStatement("CREATE TABLE Precursors (Id INTEGER PRIMARY KEY, LargestPeakMz REAL, AverageMz REAL, MonoisotopicMz REAL, "
                          "Charge INTEGER, ScanNumber REAL, Intensity REAL, Parent INTEGER);");
    conn.executeStatement("INSERT INTO Precursors VALUES (1, 500.25, 500.3, 500.25, 2, 150.0, 1000.0, NULL);");
    conn.executeStatement("CREATE TABLE PasefFrameMsMsInfo (Frame INTEGER NOT NULL, ScanNumBegin INTEGER NOT NULL, "
                          "ScanNumEnd INTEGER NOT NULL, IsolationMz REAL NOT NULL, IsolationWidth REAL NOT NULL, "
                          "CollisionEnergy REAL NOT NULL, Precursor INTEGER, PRIMARY KEY(Frame, ScanNumBegin)) WITHOUT ROWID;");
    conn.executeStatement("INSERT INTO PasefFrameMsMsInfo VALUES (1, 100, 201, 500.25, 2.0, 30.0, 1), "
                          "(2, 100, 201, 500.25, 2.0, 30.0, 1);");
  }
  f.load(dda, exp);
  TEST_EQUAL(exp.size(), 1)
  ABORT_IF(exp.size() != 1)
  TEST_EQUAL(exp[0].getMSLevel(), 2)
  TEST_STRING_EQUAL(windows(exp), "([100,1700])")

  // DIA-PASEF: MS1 and MS2 spectra, also streamed into SWATH maps
  const std::string dia = makeSyntheticTdf(tmp.getPath() + "/dia.d", {{1, 0, '+', 0}, {2, 9, '+', 0}, {3, 0, '+', 0}},
                                           {{2, {{150, 20000, 100}}}});
  addSyntheticDIAWindows(dia, {2});
  f.load(dia, exp);
  Size ms2 = 0;
  for (const MSSpectrum& s : exp) ms2 += s.getMSLevel() == 2;
  TEST_EQUAL(ms2, 1)
  TEST_STRING_EQUAL(windows(exp), "([100,1700])([100,1700])([100,1700])")
  ExperimentalSettings settings;
  InspectableSwathConsumer consumer(f.readDIAMetadata(dia, settings).boundaries);
  consumer.setExperimentalSettings(settings);
  f.loadDIAStreaming(dia, consumer);
  TEST_TRUE(consumer.ms1Map() != nullptr)
  TEST_TRUE(consumer.swathMap(0) != nullptr)
  ABORT_IF(consumer.ms1Map() == nullptr || consumer.swathMap(0) == nullptr)
  TEST_STRING_EQUAL(windows(*consumer.ms1Map()), "([100,1700])([100,1700])")
  TEST_STRING_EQUAL(windows(*consumer.swathMap(0)), "([100,1700])")

  // TSF data (writeFakeTsf(): MzAcqRangeLower 100.000000, MzAcqRangeUpper 2000.000000): MS1 and MS/MS frames
  const std::vector<FakeTsfFrame> lc{{1.0, 0, {0, 1}, {1206.0f, 1197486.0f}}, {1.5, 2, {2}, {1256.0f}, 516.4264787230516}};
  f.load(writeFakeTsf(tmp.getPath() + "/tsf.d", lc), exp);
  TEST_STRING_EQUAL(windows(exp), "([100,2000])([100,2000])")

  // no scan window without the keys, or with values that are not a range of m/z (m/z from the MzCalibration table)
  int no_window = 0;
  for (const std::string& change : {std::string("DELETE FROM GlobalMetadata WHERE Key IN ('MzAcqRangeLower', 'MzAcqRangeUpper')"),
                                    std::string("DELETE FROM GlobalMetadata WHERE Key = 'MzAcqRangeUpper'"),
                                    std::string("UPDATE GlobalMetadata SET Value = 'n/a' WHERE Key = 'MzAcqRangeLower'"),
                                    std::string("UPDATE GlobalMetadata SET Value = '-1' WHERE Key = 'MzAcqRangeLower'"),
                                    std::string("UPDATE GlobalMetadata SET Value = '100' WHERE Key = 'MzAcqRangeUpper'")})
  {
    const std::string d = writeFakeTsf(tmp.getPath() + "/no_window_" + std::to_string(++no_window) + ".d", lc);
    {
      SqliteConnector conn(d + "/analysis.tsf", SqliteConnector::SqlOpenMode::READWRITE);
      conn.executeStatement(change + ";");
    }
    f.load(d, exp);
    TEST_STRING_EQUAL(windows(exp), "()()")
    MzMLFile().storeBuffer(mzml, exp);
    TEST_FALSE(hasText(mzml, "scanWindowList"))
  }
}
END_SECTION

START_SECTION([EXTRA] spectra of MALDI runs have the spot of their frames)
{
  // MaldiFrameInfo.SpotName was read for TSF data only, so the spectra of TDF MALDI runs had no spot name
  TempDir tmp;
  BrukerTimsFile f;
  BrukerTimsFile::Config frame_mode;
  frame_mode.export_mode = BrukerTimsFile::Config::FRAME;
  // the spot names of the spectra, '-' for none
  const auto spots = [](const MSExperiment& exp)
  {
    std::string result;
    for (const MSSpectrum& s : exp)
    {
      result += (result.empty() ? "" : ",") + (s.metaValueExists("maldi_spot_id") ? s.getMetaValue("maldi_spot_id").toString() : "-");
    }
    return result;
  };
  const auto addSpots = [](const std::string& d, const std::string& rows)
  {
    SqliteConnector conn(d + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE);
    conn.executeStatement("CREATE TABLE MaldiFrameInfo (Frame INTEGER PRIMARY KEY, Chip INTEGER, SpotName TEXT, "
                          "RegionNumber INTEGER, XIndexPos INTEGER, YIndexPos INTEGER);");
    conn.executeStatement("INSERT INTO MaldiFrameInfo VALUES " + rows + ";");
  };

  // a MALDI spot run of MS1 frames: frame 3 has no spot name (NULL), frame 4 no row
  const std::string ms1 = makeSyntheticTdf(tmp.getPath() + "/ms1.d", {{1, 0, '+', 0}, {2, 0, '+', 0}, {3, 0, '+', 0}, {4, 0, '+', 0}});
  addSpots(ms1, "(1, 0, 'A1', 0, 1, 1), (2, 0, 'A2', 0, 2, 1), (3, 0, NULL, 0, 3, 1)");
  MSExperiment exp;
  f.load(ms1, exp, frame_mode);
  TEST_STRING_EQUAL(spots(exp), "A1,A2,-,-")
  f.load(ms1, exp); // AUTO: the MS1 frames of a run without DDA-PASEF precursors
  TEST_STRING_EQUAL(spots(exp), "A1,A2,-,-")
  MSDataStoringConsumer streamed;
  f.transform(ms1, &streamed);
  TEST_STRING_EQUAL(spots(streamed.getData()), "A1,A2,-,-")
  // the mzML writer writes it as the spotID attribute
  std::string mzml;
  MzMLFile().storeBuffer(mzml, exp);
  TEST_TRUE(hasText(mzml, "spotID=\"A1\""))
  TEST_TRUE(hasText(mzml, "spotID=\"A2\""))

  // a run without MaldiFrameInfo (LC-MS) gives no spot names
  const std::string lc = makeSyntheticTdf(tmp.getPath() + "/lc.d", {{1, 0, '+', 0}, {2, 0, '+', 0}});
  f.load(lc, exp, frame_mode);
  TEST_STRING_EQUAL(spots(exp), "-,-")

  // a DDA-PASEF MS2 spectrum has the spot of the first frame of its precursor
  const std::string dda = makeSyntheticTdf(tmp.getPath() + "/dda.d", {{1, 8, '+', 0}, {2, 8, '+', 0}},
    {{1, {{150, 20000, 100}}}, {2, {{150, 20000, 100}}}});
  {
    SqliteConnector conn(dda + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE);
    conn.executeStatement("CREATE TABLE Precursors (Id INTEGER PRIMARY KEY, LargestPeakMz REAL, AverageMz REAL, MonoisotopicMz REAL, "
                          "Charge INTEGER, ScanNumber REAL, Intensity REAL, Parent INTEGER);");
    conn.executeStatement("INSERT INTO Precursors VALUES (1, 500.25, 500.3, 500.25, 2, 150.0, 1000.0, NULL);");
    conn.executeStatement("CREATE TABLE PasefFrameMsMsInfo (Frame INTEGER NOT NULL, ScanNumBegin INTEGER NOT NULL, "
                          "ScanNumEnd INTEGER NOT NULL, IsolationMz REAL NOT NULL, IsolationWidth REAL NOT NULL, "
                          "CollisionEnergy REAL NOT NULL, Precursor INTEGER, PRIMARY KEY(Frame, ScanNumBegin)) WITHOUT ROWID;");
    conn.executeStatement("INSERT INTO PasefFrameMsMsInfo VALUES (1, 100, 201, 500.25, 2.0, 30.0, 1), "
                          "(2, 100, 201, 500.25, 2.0, 30.0, 1);");
  }
  addSpots(dda, "(1, 0, 'B1', 0, 1, 1), (2, 0, 'B2', 0, 2, 1)");
  f.load(dda, exp);
  TEST_EQUAL(exp.size(), 1)
  ABORT_IF(exp.size() != 1)
  TEST_STRING_EQUAL(exp[0].getNativeID(), "frame=1 scan=100 precursor=1")
  TEST_STRING_EQUAL(spots(exp), "B1")
}
END_SECTION

START_SECTION([EXTRA] the source file has the file format term of Bruker TDF data)
{
  // The file type was "Bruker TDF", which is not the name of the PSI-MS term (MS:1002817 "Bruker TDF format"), so the
  // mzML writer did not find the term and wrote "PSI mzData format" instead.
  TempDir tmp;
  MSExperiment exp;
  BrukerTimsFile().load(makeSyntheticTdf(tmp.getPath() + "/run.d", {{1, 0, '+', 0}}), exp);
  TEST_EQUAL(exp.getSourceFiles().size(), 1)
  ABORT_IF(exp.getSourceFiles().size() != 1)
  TEST_STRING_EQUAL(exp.getSourceFiles()[0].getFileType(), "Bruker TDF format")
  std::string mzml;
  MzMLFile().storeBuffer(mzml, exp);
  TEST_EQUAL(hasText(mzml, "accession=\"MS:1002817\" name=\"Bruker TDF format\""), true)
  TEST_EQUAL(hasText(mzml, "PSI mzData format"), false)
}
END_SECTION

START_SECTION([FileHandler] BRUKER_TDF detection)
{
  // Test: .d suffix is detected as BRUKER_TDF
  TEST_EQUAL(FileHandler::getTypeByFileName("sample.d"), FileTypes::BRUKER_TDF);
  TEST_EQUAL(FileHandler::getTypeByFileName("/path/to/experiment.d"), FileTypes::BRUKER_TDF);

  // Test: non-.d suffixes are not BRUKER_TDF
  TEST_NOT_EQUAL(FileHandler::getTypeByFileName("sample.mzML"), FileTypes::BRUKER_TDF);
}
END_SECTION

START_SECTION(RationalScan2ImConverter forward conversion)
{
  // Coefficients from opentims test data (ModelType=2)
  using Coeff = RationalScan2ImConverter::Coefficients;
  Coeff c{1.0, 917.0, 213.5998, 75.81729, 33.0, 1.0, -0.009065829, 135.4364, 13.32608, 1663.341};

  std::unordered_map<uint32_t, Coeff> calibrations;
  calibrations[1] = c;
  std::vector<uint32_t> frame_to_cal = {0, 1}; // index 0 unused, frame 1 -> cal 1

  RationalScan2ImConverter converter(std::move(calibrations), std::move(frame_to_cal));

  // Worked example from spec (precise values):
  // V = 213.5998 + ((75.81729 - 213.5998) / 917.0) * (500 - 33 - 1) = 143.5816
  // 1/K0 = 1 / (-0.009065829 + 135.4364 / 143.5816) = 1.070429
  double scan_val = 500.0;
  double result = 0.0;
  converter.convert(1, &result, &scan_val, 1);
  TEST_REAL_SIMILAR(result, 1.070429);

  // Test with uint32_t scan input
  uint32_t scan_int = 500;
  double result2 = 0.0;
  converter.convert(1, &result2, &scan_int, 1);
  TEST_REAL_SIMILAR(result2, 1.070429);

  // Test multiple scans at once
  double scans[] = {0.0, 250.0, 500.0, 916.0};
  double results[4] = {};
  converter.convert(1, results, scans, 4);
  // scan=0: V = 213.5998 + slope*(0-34) = 218.7084
  //         1/K0 = 1/(-0.009066 + 135.4364/218.7084) = 1.63883
  TEST_REAL_SIMILAR(results[0], 1.63883);
  // All should be positive
  for (int i = 0; i < 4; ++i)
  {
    TEST_EQUAL(results[i] > 0.0, true);
  }
  // Increasing scan -> decreasing 1/K0 (higher scan = lower mobility)
  for (int i = 1; i < 4; ++i)
  {
    TEST_EQUAL(results[i] < results[i-1], true);
  }
}
END_SECTION

START_SECTION(RationalScan2ImConverter round-trip via inverse_convert)
{
  using Coeff = RationalScan2ImConverter::Coefficients;
  Coeff c{1.0, 917.0, 213.5998, 75.81729, 33.0, 1.0, -0.009065829, 135.4364, 13.32608, 1663.341};

  std::unordered_map<uint32_t, Coeff> calibrations;
  calibrations[1] = c;
  std::vector<uint32_t> frame_to_cal = {0, 1};

  RationalScan2ImConverter converter(std::move(calibrations), std::move(frame_to_cal));

  // Forward: scan 500 -> 1/K0
  double scan_val = 500.0;
  double inv_k0 = 0.0;
  converter.convert(1, &inv_k0, &scan_val, 1);

  // Inverse: 1/K0 -> scan (should round-trip to 500)
  uint32_t scan_back = 0;
  converter.inverse_convert(1, &scan_back, &inv_k0, 1);
  TEST_EQUAL(scan_back, 500);

  // Test a range of scans for round-trip
  for (uint32_t s = 10; s < 900; s += 50)
  {
    double sv = static_cast<double>(s);
    double ik0 = 0.0;
    converter.convert(1, &ik0, &sv, 1);
    uint32_t back = 0;
    converter.inverse_convert(1, &back, &ik0, 1);
    // Allow +/- 1 for rounding
    TEST_EQUAL(back >= s - 1 && back <= s + 1, true);
  }
}
END_SECTION

START_SECTION(RationalScan2ImConverter per-frame calibration)
{
  using Coeff = RationalScan2ImConverter::Coefficients;
  // Two different calibration segments
  Coeff c1{1.0, 917.0, 213.5998, 75.81729, 33.0, 1.0, -0.009065829, 135.4364, 13.32608, 1663.341};
  Coeff c2{1.0, 917.0, 220.0, 80.0, 33.0, 1.0, -0.01, 140.0, 13.0, 1660.0};

  std::unordered_map<uint32_t, Coeff> calibrations;
  calibrations[1] = c1;
  calibrations[2] = c2;
  // frame 1 uses cal 1, frame 2 uses cal 2
  std::vector<uint32_t> frame_to_cal = {0, 1, 2};

  RationalScan2ImConverter converter(std::move(calibrations), std::move(frame_to_cal));

  double scan_val = 500.0;
  double result_f1 = 0.0, result_f2 = 0.0;
  converter.convert(1, &result_f1, &scan_val, 1);
  converter.convert(2, &result_f2, &scan_val, 1);

  // Different calibrations should produce different results
  TEST_NOT_EQUAL(result_f1, result_f2);
  // Both should be positive
  TEST_EQUAL(result_f1 > 0.0, true);
  TEST_EQUAL(result_f2 > 0.0, true);
}
END_SECTION

START_SECTION(RationalScan2ImConverter description)
{
  using Coeff = RationalScan2ImConverter::Coefficients;
  Coeff c{1.0, 917.0, 213.5998, 75.81729, 33.0, 1.0, -0.009065829, 135.4364, 13.32608, 1663.341};

  std::unordered_map<uint32_t, Coeff> cals;
  cals[1] = c;
  std::vector<uint32_t> ftc = {0, 1};

  RationalScan2ImConverter converter(std::move(cals), std::move(ftc));
  std::string desc = converter.description();
  TEST_EQUAL(desc.find("RationalScan2ImConverter") != std::string::npos, true);
  TEST_EQUAL(desc.find("1") != std::string::npos, true); // 1 calibration segment
}
END_SECTION

START_SECTION(RationalScan2ImConverter singularity edge cases)
{
  using Coeff = RationalScan2ImConverter::Coefficients;

  // Normal coefficients as baseline
  Coeff c{1.0, 917.0, 213.5998, 75.81729, 33.0, 1.0, -0.009065829, 135.4364, 13.32608, 1663.341};

  // Edge case: c3 == c2 (zero slope in scan-to-voltage mapping)
  // Should not crash — singularity guard produces a finite value
  Coeff c_zero_slope = c;
  c_zero_slope.c3 = c_zero_slope.c2; // c3 == c2

  std::unordered_map<uint32_t, Coeff> cals;
  cals[1] = c_zero_slope;
  std::vector<uint32_t> ftc = {0, 1};
  RationalScan2ImConverter conv(std::move(cals), std::move(ftc));

  double scan_val = 500.0;
  double result = 0.0;
  conv.convert(1, &result, &scan_val, 1);
  TEST_EQUAL(std::isfinite(result), true);

  // Edge case: scan that makes V approach 0
  Coeff c_v_zero = c;
  c_v_zero.c2 = 0.0;
  c_v_zero.c3 = 0.0;

  std::unordered_map<uint32_t, Coeff> cals2;
  cals2[1] = c_v_zero;
  std::vector<uint32_t> ftc2 = {0, 1};
  RationalScan2ImConverter conv2(std::move(cals2), std::move(ftc2));

  double result2 = 0.0;
  conv2.convert(1, &result2, &scan_val, 1);
  TEST_EQUAL(std::isfinite(result2), true);
}
END_SECTION

START_SECTION(MzCalibrationTof2MzConverter ModelType 1 matches the Bruker SDK)
{
  // Reference: tims_index_to_mz of the Bruker TDF-SDK (libtimsdata) for the same calibration and frame
  MzCalibrationTof2MzConverter conv({MzCalibrationTof2MzConverter::makeFrameModel(mzCalModelType1(), MT1_FRAME_T1, MT1_FRAME_T2)});
  const std::vector<uint32_t> tofs = {1, 50000, 150000, 250000, 350000};
  const std::vector<double> sdk = {95.00007900187677, 188.25046260982114, 469.54221185610277, 877.2135834525166, 1411.2595103197655};
  std::vector<double> mzs(tofs.size());
  conv.convert(0, mzs.data(), tofs.data(), static_cast<uint32_t>(tofs.size()));
  TOLERANCE_ABSOLUTE(1e-9)
  TOLERANCE_RELATIVE(1.0 + 1e-12)
  for (size_t i = 0; i < tofs.size(); ++i)
  {
    TEST_REAL_SIMILAR(mzs[i], sdk[i])
  }

  // Temperature correction, including the T2 term: dC2 = 25 and both frame temperatures shifted
  MzCal cal = mzCalModelType1();
  cal.dc2 = 25.0;
  MzCalibrationTof2MzConverter conv_t({MzCalibrationTof2MzConverter::makeFrameModel(cal, 26.583137561298358, 25.876605339990224)});
  const std::vector<double> sdk_t = {95.0039059785749, 188.25804879176218, 469.56113775995885, 877.2489438234296, 1411.31639969861};
  conv_t.convert(0, mzs.data(), tofs.data(), static_cast<uint32_t>(tofs.size()));
  for (size_t i = 0; i < tofs.size(); ++i)
  {
    TEST_REAL_SIMILAR(mzs[i], sdk_t[i])
  }
  TOLERANCE_ABSOLUTE(1e-5)
  TOLERANCE_RELATIVE(1.0 + 1e-5)
}
END_SECTION

START_SECTION(MzCalibrationTof2MzConverter ModelType 2 matches the Bruker SDK inside the calibrant range)
{
  MzCalibrationTof2MzConverter::FrameModel m = MzCalibrationTof2MzConverter::makeFrameModel(mzCalModelType2(), MT2_FRAME_T1, MT2_FRAME_T2);
  // C3/C4 repeat C0/C2 in ModelType 2: no cubic term, no mass offset
  TEST_EQUAL(m.c3, 0.0)
  TEST_EQUAL(m.c4, 0.0)
  TEST_EQUAL(m.correction.coefficients.size(), 7)
  MzCalibrationTof2MzConverter conv({m});

  // Below, inside (150000, 250000) and above the calibrant range [225.95, 1519.71]
  const std::vector<uint32_t> tofs_exact = {1, 20000, 50000, 150000, 250000, 385000, 396000};
  const std::vector<double> sdk_exact = {99.9937348434843, 133.94736657275706, 194.17018217157815, 475.42674239965703,
                                         880.5493429108868, 1623.9488391924265, 1694.4686480927487};
  std::vector<double> mzs(tofs_exact.size());
  conv.convert(1, mzs.data(), tofs_exact.data(), static_cast<uint32_t>(tofs_exact.size()));
  TOLERANCE_ABSOLUTE(1e-9)
  TOLERANCE_RELATIVE(1.0 + 1e-12)
  for (size_t i = 0; i < tofs_exact.size(); ++i)
  {
    TEST_REAL_SIMILAR(mzs[i], sdk_exact[i])
  }
  TOLERANCE_ABSOLUTE(1e-5)
  TOLERANCE_RELATIVE(1.0 + 1e-5)

  // Just below the calibrant range (m/z 225.90) the SDK still applies part of the correction
  const uint32_t tof_edge = 63921;
  double mz_edge = 0.0;
  conv.convert(1, &mz_edge, &tof_edge, 1);
  TEST_EQUAL(std::abs(mz_edge - 225.90057634972197) / 225.90057634972197 * 1e6 < 8.0, true)

  // Without correction terms only the base curve is used: a few ppm off inside the range
  MzCal no_corr = mzCalModelType2();
  no_corr.correction = MzCalibrationTof2MzConverter::Correction();
  const auto m_base = MzCalibrationTof2MzConverter::makeFrameModel(no_corr, MT2_FRAME_T1, MT2_FRAME_T2);
  const double ppm_base = (MzCalibrationTof2MzConverter::tofToMz(m_base, 150000) - 475.42674239965703) / 475.42674239965703 * 1e6;
  TEST_EQUAL(std::abs(ppm_base) > 0.1 && std::abs(ppm_base) < 8.0, true)
}
END_SECTION

START_SECTION(MzCalibrationTof2MzConverter round-trip via inverse_convert)
{
  for (const MzCal& cal : {mzCalModelType1(), mzCalModelType2()})
  {
    MzCalibrationTof2MzConverter conv({MzCalibrationTof2MzConverter::makeFrameModel(cal, cal.t1 + 0.5, cal.t2)});
    for (uint32_t tof = 1; tof < 400000; tof += 9973)
    {
      double mz = 0.0;
      conv.convert(0, &mz, &tof, 1);
      uint32_t back = 0;
      conv.inverse_convert(0, &back, &mz, 1);
      TEST_EQUAL(back, tof)
    }
  }

  // ModelType 2 at the lower limit of the calibrant range: a base m/z just inside the range moves
  // below the limit after a positive correction; the inverse must still find the original TOF
  {
    MzCal cal = mzCalModelType2();
    cal.correction.coefficients = {0.05}; // constant 50 mDa correction
    auto m_edge = MzCalibrationTof2MzConverter::makeFrameModel(cal, MT2_FRAME_T1, MT2_FRAME_T2);
    const uint32_t tof_edge = 64000;
    m_edge.correction.coefficients.clear();
    const double base_edge = MzCalibrationTof2MzConverter::tofToMz(m_edge, tof_edge);
    m_edge.correction.coefficients = {0.05};
    m_edge.correction.low = base_edge - 0.01; // base just inside the range
    const double mz_edge = MzCalibrationTof2MzConverter::tofToMz(m_edge, tof_edge); // base - 0.05
    TEST_EQUAL(mz_edge < m_edge.correction.low, true)
    TEST_EQUAL(MzCalibrationTof2MzConverter::mzToTof(m_edge, mz_edge), tof_edge)
  }

  // Cubic term (ModelType 1 with C3 != 0) is solved iteratively
  MzCal cubic = mzCalModelType1();
  cubic.c3 = 1e-4;
  MzCalibrationTof2MzConverter::FrameModel m = MzCalibrationTof2MzConverter::makeFrameModel(cubic, cubic.t1, cubic.t2);
  for (uint32_t tof = 1; tof < 400000; tof += 9973)
  {
    const double mz = MzCalibrationTof2MzConverter::tofToMz(m, tof);
    TEST_EQUAL(MzCalibrationTof2MzConverter::mzToTof(m, mz), tof)
  }
}
END_SECTION

START_SECTION(MzCalibrationTof2MzConverter per-frame models)
{
  const MzCal cal = mzCalModelType1();
  // index 0 = model for frame_id 0 (copy of frame 1); frame 2 is 1 degree warmer
  const auto f1 = MzCalibrationTof2MzConverter::makeFrameModel(cal, cal.t1, cal.t2);
  const auto f2 = MzCalibrationTof2MzConverter::makeFrameModel(cal, cal.t1 + 1.0, cal.t2);
  MzCalibrationTof2MzConverter conv({f1, f1, f2}, "test converter");

  const double tof = 200000.0;
  double mz0 = 0.0, mz1 = 0.0, mz2 = 0.0, mz_out = 0.0;
  conv.convert(0, &mz0, &tof, 1);
  conv.convert(1, &mz1, &tof, 1);
  conv.convert(2, &mz2, &tof, 1);
  conv.convert(99, &mz_out, &tof, 1); // unknown frame: first frame
  TEST_EQUAL(mz0, mz1)
  TEST_EQUAL(mz_out, mz1)
  // dC1 = 27 ppm per degree: 1 degree warmer scales (m/z + C4) down by 27 ppm
  TEST_REAL_SIMILAR((mz2 - mz1) / (mz1 + cal.c4) * 1e6, -27.0)
  TEST_EQUAL(conv.description(), "test converter")
}
END_SECTION

START_SECTION(std::unique_ptr<Tof2MzConverter> tryCreateMzCalibrationConverter(const std::string& tims_dir_path))
{
  TempDir tmp_dir;
  // .d folder with only the MzCalibration and Frames tables
  auto make_d = [&tmp_dir](const std::string& name, int model_type_used, bool with_temperatures)
  {
    const std::string d = tmp_dir.getPath() + "/" + name + ".d";
    std::filesystem::create_directories(d);
    SqliteConnector conn(d + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE_OR_CREATE);
    conn.executeStatement("CREATE TABLE MzCalibration (Id INTEGER PRIMARY KEY, ModelType INTEGER, DigitizerTimebase REAL, "
                          "DigitizerDelay REAL, T1 REAL, T2 REAL, dC1 REAL, dC2 REAL, C0 REAL, C1 REAL, C2 REAL, C3 REAL, C4 REAL);");
    conn.executeStatement("INSERT INTO MzCalibration VALUES (1, " + std::to_string(model_type_used) + ", 0.2, 24833.0, 25.727448, "
                          "28.353124, 27.0, 0.0, 320.480481, 157992.031315, 0.002115, 0.0, -0.068565);");
    // unused row as found in older otofControl files: must be ignored
    conn.executeStatement("INSERT INTO MzCalibration VALUES (2, 9, 0.2, 24833.0, 25.2, 178.2, 27.0, 0.0, 318.4, 156075.0, 0.0, 0.0, 0.0);");
    conn.executeStatement("CREATE TABLE Frames (Id INTEGER PRIMARY KEY, MzCalibration INTEGER, T1 REAL, T2 REAL);");
    if (with_temperatures)
    {
      conn.executeStatement("INSERT INTO Frames VALUES (1, 1, 25.783137561298357, 28.876605339990224);");
      conn.executeStatement("INSERT INTO Frames VALUES (2, 1, 26.783137561298357, 28.876605339990224);");
    }
    else
    {
      conn.executeStatement("INSERT INTO Frames VALUES (1, 1, NULL, NULL);");
      conn.executeStatement("INSERT INTO Frames VALUES (2, 1, NULL, NULL);");
    }
    return d;
  };

  auto conv = tryCreateMzCalibrationConverter(make_d("model1", 1, true));
  TEST_NOT_EQUAL(conv.get(), nullptr)
  if (conv)
  {
    TEST_EQUAL(conv->description().find("ModelType 1") != std::string::npos, true)
    const uint32_t tof = 150000;
    double mz1 = 0.0, mz2 = 0.0, mz0 = 0.0;
    conv->convert(1, &mz1, &tof, 1);
    conv->convert(2, &mz2, &tof, 1);
    conv->convert(0, &mz0, &tof, 1);
    TEST_REAL_SIMILAR(mz1, 469.54221185610277) // Bruker SDK, see above
    TEST_REAL_SIMILAR((mz2 - mz1) / (mz1 + mzCalModelType1().c4) * 1e6, -27.0) // frame 2 is 1 degree warmer
    TEST_EQUAL(mz0, mz1)
  }

  // frames without temperatures use the reference temperatures (no correction)
  auto conv_no_t = tryCreateMzCalibrationConverter(make_d("no_temperatures", 1, false));
  TEST_NOT_EQUAL(conv_no_t.get(), nullptr)
  if (conv_no_t)
  {
    const MzCal cal = mzCalModelType1();
    const auto ref = MzCalibrationTof2MzConverter::makeFrameModel(cal, cal.t1, cal.t2);
    double mz = 0.0;
    const uint32_t tof = 150000;
    conv_no_t->convert(2, &mz, &tof, 1);
    TEST_REAL_SIMILAR(mz, MzCalibrationTof2MzConverter::tofToMz(ref, tof))
  }

  // TSF data (timsTOF without ion mobility): the same tables in analysis.tsf. The calibration and frame temperatures of a
  // MALDI spot run (MassIVE MSV000088438, rs17e_1mgml_no_tims_1_0_C2_MS.d, frame 1), and three peaks of its line spectrum:
  // the fractional index stored in analysis.tsf_bin and the m/z of the Bruker SDK (TIMSCONVERT 2.0.0)
  {
    const std::string d = tmp_dir.getPath() + "/tsf.d";
    std::filesystem::create_directories(d);
    {
      SqliteConnector conn(d + "/analysis.tsf", SqliteConnector::SqlOpenMode::READWRITE_OR_CREATE);
      conn.executeStatement("CREATE TABLE MzCalibration (Id INTEGER PRIMARY KEY, ModelType INTEGER, DigitizerTimebase REAL, "
                            "DigitizerDelay REAL, T1 REAL, T2 REAL, dC1 REAL, dC2 REAL, C0 REAL, C1 REAL, C2 REAL, C3 REAL, C4 REAL);");
      conn.executeStatement("INSERT INTO MzCalibration VALUES (1, 1, 0.19999999999999998, 25627.6, 25.661657387366994, "
                            "27.37440317917224, 20.0, 0.0, 314.2024623155012, 156059.18973537948, -0.0020587980315838962, 0.0, 0.0);");
      conn.executeStatement("CREATE TABLE Frames (Id INTEGER PRIMARY KEY, MzCalibration INTEGER, T1 REAL, T2 REAL);");
      conn.executeStatement("INSERT INTO Frames VALUES (1, 1, 25.69411772046709, 27.491792202523506);");
    }
    auto conv_tsf = tryCreateMzCalibrationConverter(d);
    TEST_NOT_EQUAL(conv_tsf.get(), nullptr)
    if (conv_tsf)
    {
      const double index[3] = {75182.82477446218, 119863.65367102693, 437635.2683363148};
      const double sdk_mz[3] = {254.08942900289034, 379.09864007179004, 1987.23938706468};
      double mz[3] = {0.0, 0.0, 0.0};
      conv_tsf->convert(1, mz, index, 3);
      for (int i = 0; i < 3; ++i)
      {
        TEST_TRUE(std::abs(mz[i] - sdk_mz[i]) / sdk_mz[i] * 1e6 < 1e-4) // ppm
      }
    }
    // a .d with both: analysis.tdf is read, as BrukerTimsFile::detectFormat() reports TDF data for it
    const std::string both = make_d("tdf_and_tsf", 1, true);
    std::filesystem::copy_file(d + "/analysis.tsf", both + "/analysis.tsf");
    auto conv_both = tryCreateMzCalibrationConverter(both);
    TEST_NOT_EQUAL(conv_both.get(), nullptr)
    if (conv_both)
    {
      const uint32_t tof = 150000;
      double mz = 0.0;
      conv_both->convert(1, &mz, &tof, 1);
      TEST_REAL_SIMILAR(mz, 469.54221185610277) // the TDF calibration above
    }
  }

  // ModelType 2 with the correction columns C5..C14, and without them (base curve only)
  auto make_d_mt2 = [&tmp_dir](const std::string& name, bool with_correction_columns)
  {
    const std::string d = tmp_dir.getPath() + "/" + name + ".d";
    std::filesystem::create_directories(d);
    SqliteConnector conn(d + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE_OR_CREATE);
    const std::string base_cols = "Id INTEGER PRIMARY KEY, ModelType INTEGER, DigitizerTimebase REAL, DigitizerDelay REAL, "
                                  "T1 REAL, T2 REAL, dC1 REAL, dC2 REAL, C0 REAL, C1 REAL, C2 REAL, C3 REAL, C4 REAL";
    const std::string base_vals = "1, 2, 0.19999999999999998, 25726.199999999997, 25.66893460672872, 25.10638483329421, 20.0, 0.0, "
                                  "313.51167546836524, 154833.4542880268, -7.3593189552069465e-06, 313.51167546836524, -7.3593189552069465e-06";
    if (with_correction_columns)
    {
      conn.executeStatement("CREATE TABLE MzCalibration (" + base_cols + ", C5 REAL, C6 REAL, C7 INTEGER, C8 REAL, C9 REAL, "
                            "C10 REAL, C11 REAL, C12 REAL, C13 REAL, C14 REAL);");
      conn.executeStatement("INSERT INTO MzCalibration VALUES (" + base_vals + ", 225.951491, 1519.712539, 7, "
                            "0.058519441907584555, -0.0005411344569873044, 1.8634987450927556e-06, -3.1297916646308927e-09, "
                            "2.7471965457754794e-12, -1.207997933655641e-15, 2.095848318930801e-19);");
    }
    else
    {
      conn.executeStatement("CREATE TABLE MzCalibration (" + base_cols + ");");
      conn.executeStatement("INSERT INTO MzCalibration VALUES (" + base_vals + ");");
    }
    conn.executeStatement("CREATE TABLE Frames (Id INTEGER PRIMARY KEY, MzCalibration INTEGER, T1 REAL, T2 REAL);");
    conn.executeStatement("INSERT INTO Frames VALUES (1, 1, 25.67976562246388, 25.350275695575547);");
    return d;
  };
  {
    const uint32_t tof = 150000; // inside the calibrant range
    auto conv_mt2 = tryCreateMzCalibrationConverter(make_d_mt2("model2", true));
    TEST_NOT_EQUAL(conv_mt2.get(), nullptr)
    if (conv_mt2)
    {
      double mz = 0.0;
      conv_mt2->convert(1, &mz, &tof, 1);
      TEST_REAL_SIMILAR(mz, 475.42674239965703) // Bruker SDK, see above
    }
    auto conv_mt2_base = tryCreateMzCalibrationConverter(make_d_mt2("model2_no_correction", false));
    TEST_NOT_EQUAL(conv_mt2_base.get(), nullptr)
    if (conv_mt2_base)
    {
      MzCal no_corr = mzCalModelType2();
      no_corr.correction = MzCalibrationTof2MzConverter::Correction();
      const auto m_base = MzCalibrationTof2MzConverter::makeFrameModel(no_corr, MT2_FRAME_T1, MT2_FRAME_T2);
      double mz = 0.0;
      conv_mt2_base->convert(1, &mz, &tof, 1);
      TEST_REAL_SIMILAR(mz, MzCalibrationTof2MzConverter::tofToMz(m_base, tof))
    }
  }

  // ModelType 2 with 10 correction coefficients (C7 = 10, columns up to C17): the calibration of frame 1 in calibration
  // state 1 of MassIVE MSV000100513 (00000000instrumentblank_1_1_1382.d, MetaboScape 3.8), with dC1 = 0 (no temperature
  // correction, as for a calibration state), and the m/z of the Bruker SDK in that state
  {
    const std::string d = tmp_dir.getPath() + "/c7_10.d";
    std::filesystem::create_directories(d);
    {
      SqliteConnector conn(d + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE_OR_CREATE);
      conn.executeStatement("CREATE TABLE MzCalibration (Id INTEGER PRIMARY KEY, ModelType INTEGER, DigitizerTimebase REAL, "
                            "DigitizerDelay REAL, T1 REAL, T2 REAL, dC1 REAL, dC2 REAL, C0, C1, C2, C3, C4, C5, C6, C7, C8, C9, "
                            "C10, C11, C12, C13, C14, C15, C16, C17);");
      conn.executeStatement("INSERT INTO MzCalibration VALUES (1, 2, 0.125, 25738.0, 20.836427616968663, 23.743179097191504, 0.0, 0.0, "
                            "279.34257982457854, 154286.43912999926, -0.0001542215262326737, 279.34257982457854, -0.00015422153533786297, "
                            "179.97305, 1473.734097, 10, 0.014681650848653971, -0.0002806561390871395, 2.179664738433179e-06, "
                            "-8.991179229312216e-09, 2.185565783899354e-11, -3.2852413956987146e-14, 3.0900082670490244e-17, "
                            "-1.771014498280321e-20, 5.6559038144743545e-24, -7.714173272416829e-28);");
      conn.executeStatement("CREATE TABLE Frames (Id INTEGER PRIMARY KEY, MzCalibration INTEGER, T1 REAL, T2 REAL);");
      conn.executeStatement("INSERT INTO Frames VALUES (1, 1, 20.86080905241482, 23.828115717154407);");
    }
    auto conv_c7 = tryCreateMzCalibrationConverter(d);
    TEST_NOT_EQUAL(conv_c7.get(), nullptr)
    if (conv_c7)
    {
      const std::vector<uint32_t> tofs = {20000, 60000, 120000, 200000, 280000, 360000};
      const std::vector<double> sdk = {120.6037908827851, 167.59747122755104, 252.5523153879278, 392.8260608613916,
                                       563.9571967252305, 765.9454371955611};
      std::vector<double> mz(tofs.size());
      conv_c7->convert(1, mz.data(), tofs.data(), static_cast<uint32_t>(tofs.size()));
      for (size_t i = 0; i < tofs.size(); ++i)
      {
        TEST_TRUE(std::abs(mz[i] - sdk[i]) / sdk[i] * 1e6 < 1e-4) // ppm
      }
    }
  }

  // a frame using an unsupported ModelType, a missing table or a missing file: no converter
  TEST_EQUAL(tryCreateMzCalibrationConverter(make_d("model9", 9, true)).get(), nullptr)
  const std::string empty_d = tmp_dir.getPath() + "/empty.d";
  std::filesystem::create_directories(empty_d);
  {
    SqliteConnector conn(empty_d + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE_OR_CREATE);
    conn.executeStatement("CREATE TABLE Frames (Id INTEGER PRIMARY KEY, MzCalibration INTEGER, T1 REAL, T2 REAL);");
  }
  TEST_EQUAL(tryCreateMzCalibrationConverter(empty_d).get(), nullptr)
  TEST_EQUAL(tryCreateMzCalibrationConverter(tmp_dir.getPath() + "/does_not_exist.d").get(), nullptr)
}
END_SECTION

START_SECTION([EXTRA] calibration states of calibration.sqlite: tryCreateMzCalibrationConverter() and tryCreateRationalConverter() with a state)
{
  TempDir tmp;
  const auto ppm = [](double mz, double expected) { return std::abs(mz - expected) / expected * 1e6; };
  // one MS1 and one MS2 frame (the states map all frames)
  const auto make_run = [&tmp](const std::string& name, const CalibrationStateRun& run,
                               const std::vector<std::tuple<int, std::string, std::string>>& more_states = {})
  {
    const std::string d = makeSyntheticTdf(tmp.getPath() + "/" + name + ".d", {{1, 0, '+', 0}, {2, 8, '+', 0}});
    addCalibrationState(d, run, more_states);
    return d;
  };

  // the calibrant ranges (C5, C6) of the ModelType 2 rows of the runs, in analysis.tdf and in the state
  const std::map<std::string, std::vector<double>> calibrant_limits = {
    {"MSV000094038", {89.976644, 975.81315, 1247.762845}}, {"MSV000100513", {179.97305, 1473.734097}}};

  // the state and the acquisition calibration give the m/z and 1/K0 of the Bruker SDK with and without it
  for (const CalibrationStateRun& run : calibrationStateRuns())
  {
    const std::string d = make_run(run.name, run);
    const auto files = filesIn(d);
    TEST_EQUAL(files.count("calibration.sqlite-wal") + files.count("calibration.sqlite-shm"), 0)
    const auto mz_state = tryCreateMzCalibrationConverter(d, 1);
    const auto mz_acquisition = tryCreateMzCalibrationConverter(d);
    const auto im_state = tryCreateRationalConverter(d, 1);
    const auto im_acquisition = tryCreateRationalConverter(d);
    TEST_NOT_EQUAL(mz_state.get(), nullptr)
    TEST_NOT_EQUAL(mz_acquisition.get(), nullptr)
    TEST_NOT_EQUAL(im_state.get(), nullptr)
    TEST_NOT_EQUAL(im_acquisition.get(), nullptr)
    if (!mz_state || !mz_acquisition || !im_state || !im_acquisition) continue;
    for (const uint32_t frame : {1u, 2u})
    {
      std::vector<double> mz(run.tofs.size()), mz_acq(run.tofs.size());
      mz_state->convert(frame, mz.data(), run.tofs.data(), static_cast<uint32_t>(run.tofs.size()));
      mz_acquisition->convert(frame, mz_acq.data(), run.tofs.data(), static_cast<uint32_t>(run.tofs.size()));
      for (size_t i = 0; i < run.tofs.size(); ++i)
      {
        TEST_TRUE(ppm(mz[i], run.sdk_mz[i]) < 1e-4)
        TEST_TRUE(ppm(mz_acq[i], run.sdk_mz_acquisition[i]) < 1e-3)
      }
      std::vector<double> im(run.scans.size()), im_acq(run.scans.size());
      im_state->convert(frame, im.data(), run.scans.data(), static_cast<uint32_t>(run.scans.size()));
      im_acquisition->convert(frame, im_acq.data(), run.scans.data(), static_cast<uint32_t>(run.scans.size()));
      for (size_t i = 0; i < run.scans.size(); ++i)
      {
        TEST_TRUE(std::abs(im[i] - run.sdk_im[i]) < 1e-12)
        TEST_TRUE(std::abs(im_acq[i] - run.sdk_im_acquisition[i]) < 1e-12)
      }
    }
    // TOF -> m/z -> TOF with the state and the acquisition calibration (ModelType 1 with a cubic term; ModelType 2 with 7
    // and 10 correction coefficients), also just inside and outside the calibrant ranges (C5, C6) of the ModelType 2 rows
    const auto limits = calibrant_limits.find(run.name);
    for (Tof2MzConverter* conv : {mz_state.get(), mz_acquisition.get()})
    {
      std::vector<uint32_t> tofs(run.tofs.begin(), run.tofs.end());
      for (double limit : limits != calibrant_limits.end() ? limits->second : std::vector<double>())
      {
        uint32_t at_limit = 0;
        conv->inverse_convert(1, &at_limit, &limit, 1);
        TEST_TRUE(at_limit > 2)
        for (uint32_t tof = std::max<uint32_t>(at_limit, 2) - 2; tof <= at_limit + 2; ++tof) tofs.push_back(tof);
      }
      for (uint32_t tof : tofs)
      {
        double mz = 0.0;
        conv->convert(1, &mz, &tof, 1);
        uint32_t back = 0;
        conv->inverse_convert(1, &back, &mz, 1);
        TEST_EQUAL(back, tof)
      }
    }
    // reading calibration.sqlite (WAL mode) writes nothing next to it
    TEST_TRUE(filesIn(d) == files)
  }

  // a state that cannot be used for an axis: no converter for it (the caller uses the acquisition calibration)
  const CalibrationStateRun& run = calibrationStateRuns()[0];
  const std::string nulls = "NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL";
  const std::string d = make_run("unusable", run, {
    {2, "3, 285.8, 153883.9, -0.09, 0.0, 0.0, " + nulls, "1, 1, 1190, 200.6, 4.7, 42.9, 1, 0.11, 114.6, 6.3, 317.6"},
    // ModelType 2 with C7 = 11 coefficients, more than the columns (up to C17) hold
    {3, "2, 279.3, 154286.4, -0.0002, 279.3, -0.0002, 179.9, 1473.7, 11, 0.01, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0",
     run.state_tims_calibration}});
  TEST_EQUAL(tryCreateMzCalibrationConverter(d, 2).get(), nullptr) // ModelType 3
  TEST_EQUAL(tryCreateRationalConverter(d, 2).get(), nullptr)      // TimsCalibration ModelType 1
  TEST_EQUAL(tryCreateMzCalibrationConverter(d, 3).get(), nullptr) // C7 beyond the columns
  TEST_NOT_EQUAL(tryCreateRationalConverter(d, 3).get(), nullptr)
  TEST_EQUAL(tryCreateMzCalibrationConverter(d, 7).get(), nullptr) // no such state
  TEST_EQUAL(tryCreateRationalConverter(d, 7).get(), nullptr)
  // a TimsCalibration row of another ModelType that no frame uses is not checked: 1/K0 from the state
  {
    const std::string unused = make_run("unused_row", run);
    {
      SqliteConnector conn(unused + "/calibration.sqlite", SqliteConnector::SqlOpenMode::READWRITE);
      conn.executeStatement("INSERT INTO TimsCalibration VALUES (1, 2, 1, 1, 1190, 200.6, 4.7, 42.9, 1, 0.11, 114.6, 6.3, 317.6);");
    }
    const auto im_state = tryCreateRationalConverter(unused, 1);
    TEST_NOT_EQUAL(im_state.get(), nullptr)
    if (im_state)
    {
      std::vector<double> im(run.scans.size());
      im_state->convert(1, im.data(), run.scans.data(), static_cast<uint32_t>(run.scans.size()));
      for (size_t i = 0; i < run.scans.size(); ++i) TEST_TRUE(std::abs(im[i] - run.sdk_im[i]) < 1e-12)
    }
  }
  // changes in calibration.sqlite-wal, which cannot be read without writing: no converter for a state (with a warning)
  {
    const std::string wal = make_run("wal", run);
    std::ofstream((wal + "/calibration.sqlite-wal").c_str(), std::ios::binary) << "uncheckpointed frames";
    decltype(tryCreateMzCalibrationConverter(wal, 1)) mz_state;
    decltype(tryCreateRationalConverter(wal, 1)) im_state;
    const std::string warnings = warningsOf([&] { mz_state = tryCreateMzCalibrationConverter(wal, 1); im_state = tryCreateRationalConverter(wal, 1); });
    TEST_EQUAL(mz_state.get(), nullptr)
    TEST_EQUAL(im_state.get(), nullptr)
    TEST_TRUE(hasText(warnings, "is not usable for m/z (calibration.sqlite-wal holds unmerged changes)"))
    TEST_TRUE(hasText(warnings, "is not usable for 1/K0 (calibration.sqlite-wal holds unmerged changes)"))
    TEST_NOT_EQUAL(tryCreateMzCalibrationConverter(wal).get(), nullptr) // the acquisition calibration
    TEST_NOT_EQUAL(tryCreateRationalConverter(wal).get(), nullptr)
  }
  // frames mapped to different rows of the state (as in imaging runs, where each frame has its own row), with the mapping
  // tables written out of frame order: each frame gets the m/z and 1/K0 of its own row
  {
    const std::string nulls = "NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL";
    CalibrationStateRun other = run; // state rows with another C0 (m/z) and C6 (1/K0)
    other.frame_mz_calibration = "1, 290.0, 153883.90654799718, -0.08884030591188846, 0.0012191711555917448, "
                                 "0.09327111522068574, " + nulls;
    other.state_tims_calibration = "2, 1, 1190, 200.55998304285063, 4.719576147395983, 42.857142857142854, 1, 0.12, "
                                   "114.55273118683127, 6.276940510515656, 317.5599294920587";
    const std::string per_frame = make_run("per_frame_rows", run);
    {
      SqliteConnector conn(per_frame + "/calibration.sqlite", SqliteConnector::SqlOpenMode::READWRITE);
      conn.executeStatement("INSERT INTO FrameMzCalibration VALUES (1, 2, " + other.frame_mz_calibration + ");");
      conn.executeStatement("INSERT INTO TimsCalibration VALUES (1, 2, " + other.state_tims_calibration + ");");
      conn.executeStatement("DELETE FROM FrameMzCalibrationMapping;");
      conn.executeStatement("DELETE FROM TimsCalibrationMapping;");
      conn.executeStatement("INSERT INTO FrameMzCalibrationMapping VALUES (1, 2, 2), (1, 1, 1);");
      conn.executeStatement("INSERT INTO TimsCalibrationMapping VALUES (1, 2, 2), (1, 1, 1);");
    }
    const std::string uniform = make_run("other_rows", other); // all frames with the other rows
    const auto mz_mixed = tryCreateMzCalibrationConverter(per_frame, 1), mz_other = tryCreateMzCalibrationConverter(uniform, 1);
    const auto im_mixed = tryCreateRationalConverter(per_frame, 1), im_other = tryCreateRationalConverter(uniform, 1);
    TEST_TRUE(mz_mixed && mz_other && im_mixed && im_other)
    if (mz_mixed && mz_other && im_mixed && im_other)
    {
      const uint32_t tof = run.tofs[3], scan = run.scans[2];
      double mz1 = 0.0, mz2 = 0.0, mz_other2 = 0.0, im1 = 0.0, im2 = 0.0, im_other2 = 0.0;
      mz_mixed->convert(1, &mz1, &tof, 1);
      mz_mixed->convert(2, &mz2, &tof, 1);
      mz_other->convert(2, &mz_other2, &tof, 1);
      im_mixed->convert(1, &im1, &scan, 1);
      im_mixed->convert(2, &im2, &scan, 1);
      im_other->convert(2, &im_other2, &scan, 1);
      TEST_TRUE(ppm(mz1, run.sdk_mz[3]) < 1e-4)          // frame 1: row 1
      TEST_TRUE(std::abs(im1 - run.sdk_im[2]) < 1e-12)
      TEST_TRUE(ppm(mz2, mz_other2) < 1e-9)              // frame 2: row 2
      TEST_TRUE(std::abs(im2 - im_other2) < 1e-12)
      TEST_TRUE(ppm(mz2, mz1) > 50.0)                    // the rows differ
      TEST_TRUE(std::abs(im2 - im1) > 1e-3)
    }
  }
  // a frame without a row in the state
  {
    SqliteConnector conn(d + "/calibration.sqlite", SqliteConnector::SqlOpenMode::READWRITE);
    conn.executeStatement("DELETE FROM FrameMzCalibrationMapping WHERE CalibrationState = 1 AND FrameId = 2;");
    conn.executeStatement("DELETE FROM TimsCalibrationMapping WHERE CalibrationState = 1 AND FrameId = 2;");
  }
  TEST_EQUAL(tryCreateMzCalibrationConverter(d, 1).get(), nullptr)
  TEST_EQUAL(tryCreateRationalConverter(d, 1).get(), nullptr)
  // without calibration.sqlite
  std::filesystem::remove(to_path(d + "/calibration.sqlite"));
  TEST_EQUAL(tryCreateMzCalibrationConverter(d, 1).get(), nullptr)
  TEST_EQUAL(tryCreateRationalConverter(d, 1).get(), nullptr)
  TEST_NOT_EQUAL(tryCreateMzCalibrationConverter(d).get(), nullptr)

  // calibrationSqliteUri(): '#' and '%' in the path are percent-encoded (a '?' too, which no Windows path has)
  const std::string odd = make_run("odd #1 %2 '3", run);
  const std::string uri = calibrationSqliteUri(odd);
  TEST_TRUE(StringUtils::hasPrefix(uri, "file://"))
  TEST_TRUE(StringUtils::hasSuffix(uri, "/odd %231 %252 '3.d/calibration.sqlite?immutable=1"))
  TEST_NOT_EQUAL(tryCreateMzCalibrationConverter(odd, 1).get(), nullptr)
}
END_SECTION

START_SECTION([EXTRA] Config::calibration_state selects the calibration state of calibration.sqlite)
{
  TempDir tmp;
  const CalibrationStateRun& run = calibrationStateRuns()[0]; // ModelType 1 (MSV000095216)
  // a frame with one peak at TOF index 200000 (run.tofs[3]) and scan 300 (run.scans[2])
  const auto make_run = [&tmp, &run](const std::string& name, const std::vector<std::tuple<int, std::string, std::string>>& more_states = {})
  {
    const std::string d = makeSyntheticTdf(tmp.getPath() + "/" + name + ".d", {{1, 0, '+', 0}}, {{1, {{300, 200000, 1000}}}});
    addCalibrationState(d, run, more_states);
    return d;
  };
  // m/z and 1/K0 of the peak, read in frame mode. An SDK path that cannot be loaded keeps an SDK given by
  // OPENMS_BRUKER_SDK_PATH out of the results (AUTO then continues without one)
  const std::string no_sdk = tmp.getPath() + "/no_such_sdk.so";
  const auto peak = [&no_sdk](const std::string& d, BrukerTimsFile::Config cfg)
  {
    cfg.export_mode = BrukerTimsFile::Config::FRAME;
    if (cfg.bruker_sdk_path.empty()) cfg.bruker_sdk_path = no_sdk;
    MSExperiment exp;
    BrukerTimsFile().load(d, exp, cfg);
    // one spectrum with the peak and its 1/K0 (else the checks of the caller fail with m/z and 1/K0 0)
    const bool one_peak = exp.size() == 1 && exp[0].size() == 1 && !exp[0].getFloatDataArrays().empty()
                          && exp[0].getFloatDataArrays()[0].size() == 1;
    TEST_TRUE(one_peak)
    if (!one_peak) return std::make_pair(0.0, 0.0);
    return std::make_pair(exp[0][0].getMZ(), static_cast<double>(exp[0].getFloatDataArrays()[0][0]));
  };
  const auto with_state = [](int state)
  {
    BrukerTimsFile::Config cfg;
    cfg.calibration_state = state;
    return cfg;
  };
  const auto ppm = [](double mz, double expected) { return std::abs(mz - expected) / expected * 1e6; };
  const double state_mz = run.sdk_mz[3], acquisition_mz = run.sdk_mz_acquisition[3];
  const double state_im = run.sdk_im[2], acquisition_im = run.sdk_im_acquisition[2];
  TOLERANCE_RELATIVE(1.0 + 1e-6) // 1/K0 is stored as float

  const std::string d = make_run("state");
  const auto files = filesIn(d);
  // default (-1): the latest state, here state 1
  TEST_EQUAL(BrukerTimsFile::Config().calibration_state, -1)
  // plain variables, not a structured binding: lambdas below capture them, which clang does not support for bindings yet
  double mz = 0.0, im = 0.0;
  std::tie(mz, im) = peak(d, BrukerTimsFile::Config());
  TEST_TRUE(ppm(mz, state_mz) < 1e-4)
  TEST_REAL_SIMILAR(im, state_im)
  std::tie(mz, im) = peak(d, with_state(1));
  TEST_TRUE(ppm(mz, state_mz) < 1e-4)
  TEST_REAL_SIMILAR(im, state_im)
  // 0: the acquisition calibration
  std::tie(mz, im) = peak(d, with_state(0));
  TEST_TRUE(ppm(mz, acquisition_mz) < 1e-3)
  TEST_REAL_SIMILAR(im, acquisition_im)
  // an Id the run does not have, or a value below -1
  TEST_EXCEPTION(Exception::InvalidParameter, peak(d, with_state(2)))
  TEST_EXCEPTION(Exception::InvalidParameter, peak(d, with_state(-2)))
  // LINEAR reads no calibration state: -1 and 0 give the linear model, an explicit Id throws
  {
    BrukerTimsFile::Config linear = with_state(-1);
    linear.tims_calibration_strategy = BrukerTimsFile::Config::TimsCalibrationStrategy::LINEAR;
    std::tie(mz, im) = peak(d, linear);
    TEST_TRUE(ppm(mz, state_mz) > 1.0)
    linear.calibration_state = 0;
    double linear_mz = 0.0;
    std::tie(linear_mz, im) = peak(d, linear);
    TEST_REAL_SIMILAR(linear_mz, mz)
    linear.calibration_state = 1;
    TEST_EXCEPTION(Exception::InvalidParameter, peak(d, linear))
    linear.calibration_state = -2;
    TEST_EXCEPTION(Exception::InvalidParameter, peak(d, linear))
  }
  // the Bruker SDK applies the latest state: not used by AUTO for another one, refused by BRUKER_SDK
  {
    BrukerTimsFile::Config sdk = with_state(0);
    sdk.bruker_sdk_path = tmp.getPath() + "/no_such_sdk.so";
    const std::string warnings = warningsOf([&] { std::tie(mz, im) = peak(d, sdk); });
    TEST_TRUE(ppm(mz, acquisition_mz) < 1e-3)
    TEST_TRUE(hasText(warnings, "Bruker SDK not used: calibration_state requests the acquisition calibration"))
    sdk.tims_calibration_strategy = BrukerTimsFile::Config::TimsCalibrationStrategy::BRUKER_SDK;
    TEST_EXCEPTION(Exception::InvalidParameter, peak(d, sdk))
    // the latest state: AUTO tries the SDK (which cannot be loaded here), then uses the state
    sdk = with_state(-1);
    sdk.bruker_sdk_path = tmp.getPath() + "/no_such_sdk.so";
    std::tie(mz, im) = peak(d, sdk);
    TEST_TRUE(ppm(mz, state_mz) < 1e-4)
  }
  // reading calibration.sqlite (WAL mode) writes nothing to the .d directory
  TEST_TRUE(filesIn(d) == files)

  // m/z and 1/K0 fall back on their own: state 2 has an m/z calibration of ModelType 3, and the 1/K0 calibration of state 1
  {
    const std::string nulls = "NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL";
    const std::string per_axis = make_run("per_axis", {{2, "3, 285.8, 153883.9, -0.09, 0.0, 0.0, " + nulls, run.state_tims_calibration}});
    const std::string warnings = warningsOf([&] { std::tie(mz, im) = peak(per_axis, BrukerTimsFile::Config()); });
    TEST_TRUE(ppm(mz, acquisition_mz) < 1e-3)
    TEST_REAL_SIMILAR(im, state_im)
    TEST_TRUE(hasText(warnings, "Calibration state 2 cannot be used for m/z"))
    TEST_TRUE(hasText(warnings, "m/z uses the acquisition calibration"))
    TEST_FALSE(hasText(warnings, "1/K0 uses the acquisition calibration"))
    std::tie(mz, im) = peak(per_axis, with_state(1));
    TEST_TRUE(ppm(mz, state_mz) < 1e-4)
    TEST_REAL_SIMILAR(im, state_im)
    // requested explicitly, state 2 cannot be used for m/z: an error, not the acquisition calibration
    TEST_EXCEPTION(Exception::InvalidParameter, peak(per_axis, with_state(2)))
  }
  // the same for 1/K0: state 2 has the m/z calibration of state 1, and a TimsCalibration row of ModelType 1
  {
    const std::string per_axis_im = make_run("per_axis_im", {{2, run.frame_mz_calibration,
                                                              "1, 1, 1190, 200.6, 4.7, 42.9, 1, 0.11, 114.6, 6.3, 317.6"}});
    const std::string warnings = warningsOf([&] { std::tie(mz, im) = peak(per_axis_im, BrukerTimsFile::Config()); });
    TEST_TRUE(ppm(mz, state_mz) < 1e-4)
    TEST_REAL_SIMILAR(im, acquisition_im)
    TEST_TRUE(hasText(warnings, "Calibration state 2 cannot be used for 1/K0"))
    TEST_TRUE(hasText(warnings, "1/K0 uses the acquisition calibration"))
    TEST_FALSE(hasText(warnings, "m/z uses the acquisition calibration"))
    TEST_EXCEPTION(Exception::InvalidParameter, peak(per_axis_im, with_state(2)))
  }
  // and for a TimsCalibration row of ModelType 2 with NULL or degenerate coefficients (here C3 = C2, a 1/K0 that does
  // not depend on the scan), which would give NaN or one 1/K0 for every scan
  for (const auto& [name, row, reason] : std::vector<std::tuple<std::string, std::string, std::string>>{
         {"im_null", "2, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL", "NULL or non-finite coefficients"},
         {"im_flat", "2, 1, 1190, 200.6, 200.6, 42.9, 1, 0.11, 114.6, 6.3, 317.6", "degenerate coefficients"}})
  {
    const std::string bad_im = make_run(name, {{2, run.frame_mz_calibration, row}});
    const std::string warnings = warningsOf([&] { std::tie(mz, im) = peak(bad_im, BrukerTimsFile::Config()); });
    TEST_TRUE(ppm(mz, state_mz) < 1e-4)
    TEST_REAL_SIMILAR(im, acquisition_im)
    TEST_TRUE(hasText(warnings, reason))
    TEST_TRUE(hasText(warnings, "1/K0 uses the acquisition calibration"))
    TEST_EXCEPTION(Exception::InvalidParameter, peak(bad_im, with_state(2)))
  }
  // and for m/z: a FrameMzCalibration row with a non-finite coefficient (here C0), which would give NaN m/z
  {
    const std::string nulls = "NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL";
    const std::string mz_inf = make_run("mz_inf", {{2, "1, 9e999, 153883.9, -0.09, 0.0, 0.0, " + nulls, run.state_tims_calibration}});
    const std::string warnings = warningsOf([&] { std::tie(mz, im) = peak(mz_inf, BrukerTimsFile::Config()); });
    TEST_TRUE(ppm(mz, acquisition_mz) < 1e-3)
    TEST_TRUE(hasText(warnings, "non-finite coefficients"))
    TEST_TRUE(hasText(warnings, "m/z uses the acquisition calibration"))
    TEST_EXCEPTION(Exception::InvalidParameter, peak(mz_inf, with_state(2)))
  }
  // the digitizer timebase and delay of a state (DigitizerConstants), which the Bruker SDK uses: OpenMS applies the state
  // with those of the MzCalibration row, so it uses the state only if they are the same
  {
    const std::string digitizer = make_run("digitizer");
    {
      SqliteConnector conn(digitizer + "/calibration.sqlite", SqliteConnector::SqlOpenMode::READWRITE);
      conn.executeBindStatement("ATTACH DATABASE ?1 AS tdf;", {digitizer + "/analysis.tdf"});
      conn.executeStatement("CREATE TABLE DigitizerConstants (CalibrationState INTEGER PRIMARY KEY, DigitizerTimebase REAL NOT NULL, "
                            "DigitizerDelay REAL NOT NULL);");
      conn.executeStatement("INSERT INTO DigitizerConstants SELECT 1, DigitizerTimebase, DigitizerDelay FROM tdf.MzCalibration;");
      conn.executeStatement("DETACH DATABASE tdf;");
    }
    std::tie(mz, im) = peak(digitizer, BrukerTimsFile::Config());
    TEST_TRUE(ppm(mz, state_mz) < 1e-4)
    {
      // a difference by rounding only still counts as the same
      SqliteConnector conn(digitizer + "/calibration.sqlite", SqliteConnector::SqlOpenMode::READWRITE);
      conn.executeStatement("UPDATE DigitizerConstants SET DigitizerDelay = DigitizerDelay * (1 + 1e-12);");
    }
    std::tie(mz, im) = peak(digitizer, BrukerTimsFile::Config());
    TEST_TRUE(ppm(mz, state_mz) < 1e-4)
    {
      SqliteConnector conn(digitizer + "/calibration.sqlite", SqliteConnector::SqlOpenMode::READWRITE);
      conn.executeStatement("UPDATE DigitizerConstants SET DigitizerDelay = DigitizerDelay + 10;");
    }
    const std::string warnings = warningsOf([&] { std::tie(mz, im) = peak(digitizer, BrukerTimsFile::Config()); });
    TEST_TRUE(ppm(mz, acquisition_mz) < 1e-3)
    TEST_REAL_SIMILAR(im, state_im)
    TEST_TRUE(hasText(warnings, "its digitizer timebase and delay (DigitizerConstants"))
    TEST_TRUE(hasText(warnings, "m/z uses the acquisition calibration"))
    TEST_EXCEPTION(Exception::InvalidParameter, peak(digitizer, with_state(1)))
  }

  // DIA windows take their scans by scan index. Their 1/K0 limits are converted with frame 1's TimsCalibration row, so with
  // a state that maps another frame to another row, comparing that frame's 1/K0 with them drops or adds scans at the
  // window edges. Here frame 2 has the other row, and its window 1 (scans 100 to 200) has a peak in each of its scans
  // 100, 150, 199 and 200; window 2 (scans 201 to 300) has the peak of scan 201.
  {
    const std::string dia = makeSyntheticTdf(tmp.getPath() + "/dia_rows.d", {{1, 0, '+', 0}, {2, 9, '+', 0}},
      {{1, {{300, 200000, 1000}}},
       {2, {{100, 200000, 1000}, {150, 200400, 1000}, {199, 200800, 1000}, {200, 201200, 1000}, {201, 201600, 1000}}}});
    addSyntheticDIAWindows(dia, {2}, {{100, 200}, {201, 300}});
    addCalibrationState(dia, run);
    {
      SqliteConnector conn(dia + "/calibration.sqlite", SqliteConnector::SqlOpenMode::READWRITE);
      conn.executeStatement("INSERT INTO TimsCalibration VALUES (1, 2, 2, 1, 1190, 200.55998304285063, 4.719576147395983, "
                            "42.857142857142854, 1, 0.12, 114.55273118683127, 6.276940510515656, 317.5599294920587);");
      conn.executeStatement("UPDATE TimsCalibrationMapping SET TimsCalibrationId = 2 WHERE FrameId = 2;");
    }
    BrukerTimsFile::Config cfg;
    cfg.bruker_sdk_path = no_sdk;
    MSExperiment exp;
    BrukerTimsFile().load(dia, exp, cfg);
    const auto ms2 = spectrumPointers(exp, 2);
    TEST_EQUAL(ms2.size(), 2)
    ABORT_IF(ms2.size() != 2)
    TEST_EQUAL(ms2[0]->size(), 4)
    TEST_EQUAL(ms2[1]->size(), 1)
  }

  // pressure compensation, which only the SDK applies, is not applied when the SDK is not used (with a warning); only an
  // online lock mass state (Source timsTOF) is said to contain it
  {
    const std::string online = make_run("online", {{2, run.frame_mz_calibration, run.state_tims_calibration}});
    {
      SqliteConnector conn(online + "/calibration.sqlite", SqliteConnector::SqlOpenMode::READWRITE);
      conn.executeStatement("UPDATE CalibrationState SET Source = 'timsTOF' WHERE Id = 1;");
    }
    BrukerTimsFile::Config pressure = with_state(1);
    pressure.pressure_compensation = BrukerTimsFile::Config::PressureCompensation::PER_FRAME;
    std::string warnings = warningsOf([&] { peak(online, pressure); });
    TEST_TRUE(hasText(warnings, "pressure compensation, which only the SDK applies, is not applied"))
    TEST_TRUE(hasText(warnings, "the Bruker SDK applies only the latest calibration state or, opened without it, the "
                                "acquisition calibration, never an older state"))
    TEST_TRUE(hasText(warnings, "calibration state 1, an online lock mass state of timsControl, already contains"))
    pressure.calibration_state = 0;
    warnings = warningsOf([&] { peak(online, pressure); });
    TEST_TRUE(hasText(warnings, "pressure compensation, which only the SDK applies, is not applied"))
    TEST_FALSE(hasText(warnings, "already contains"))
  }

  // changes in calibration.sqlite-wal, which cannot be read without writing: the acquisition calibration
  {
    const std::string wal = make_run("wal");
    std::ofstream((wal + "/calibration.sqlite-wal").c_str(), std::ios::binary) << "uncheckpointed frames";
    std::tie(mz, im) = peak(wal, BrukerTimsFile::Config());
    TEST_TRUE(ppm(mz, acquisition_mz) < 1e-3)
    TEST_REAL_SIMILAR(im, acquisition_im)
    // an explicitly requested state cannot be applied: an error, not the acquisition calibration
    TEST_EXCEPTION(Exception::InvalidParameter, peak(wal, with_state(1)))
    std::tie(mz, im) = peak(wal, with_state(0));
    TEST_TRUE(ppm(mz, acquisition_mz) < 1e-3)
  }

  // a state without frame calibrations (HasFrameCalibrators = 0): -1 uses the acquisition calibration, N throws
  {
    const std::string global = make_run("global");
    {
      SqliteConnector conn(global + "/calibration.sqlite", SqliteConnector::SqlOpenMode::READWRITE);
      conn.executeStatement("UPDATE CalibrationState SET HasFrameCalibrators = 0;");
    }
    std::tie(mz, im) = peak(global, BrukerTimsFile::Config());
    TEST_TRUE(ppm(mz, acquisition_mz) < 1e-3)
    TEST_REAL_SIMILAR(im, acquisition_im)
    TEST_EXCEPTION(Exception::InvalidParameter, peak(global, with_state(1)))
  }

  // the latest state without frame calibrations: the warning says that the Bruker SDK, if used, applies it
  {
    const std::string global = make_run("global_warning");
    {
      SqliteConnector conn(global + "/calibration.sqlite", SqliteConnector::SqlOpenMode::READWRITE);
      conn.executeStatement("UPDATE CalibrationState SET HasFrameCalibrators = 0;");
    }
    const std::string warnings = warningsOf([&] { std::tie(mz, im) = peak(global, BrukerTimsFile::Config()); });
    TEST_TRUE(ppm(mz, acquisition_mz) < 1e-3)
    TEST_REAL_SIMILAR(im, acquisition_im)
    TEST_TRUE(hasText(warnings, "Calibration state 1 has no frame calibrations (HasFrameCalibrators = 0)"))
    TEST_TRUE(hasText(warnings, "the Bruker SDK, if used, applies this state"))
  }

  // a real uncheckpointed transaction in calibration.sqlite-wal: state 2, written through a connection that does not
  // checkpoint, with the .d directory copied while it is open. The reader (immutable=1) does not see state 2, so -1
  // uses the acquisition calibration (with a warning), and an explicit Id throws.
  {
    const auto states_seen = [](const std::string& uri)
    {
      sqlite3* db = nullptr;
      int n = -1;
      if (sqlite3_open_v2(uri.c_str(), &db, SQLITE_OPEN_READONLY | SQLITE_OPEN_URI, nullptr) == SQLITE_OK)
      {
        sqlite3_stmt* stmt = nullptr;
        if (sqlite3_prepare_v2(db, "SELECT COUNT(*) FROM CalibrationState", -1, &stmt, nullptr) == SQLITE_OK
            && sqlite3_step(stmt) == SQLITE_ROW)
        {
          n = sqlite3_column_int(stmt, 0);
        }
        sqlite3_finalize(stmt);
      }
      sqlite3_close(db);
      return n;
    };
    const std::string source = make_run("wal_source");
    const std::string copy = tmp.getPath() + "/wal_copy.d";
    {
      SqliteConnector conn(source + "/calibration.sqlite", SqliteConnector::SqlOpenMode::READWRITE);
      conn.executeStatement("PRAGMA wal_autocheckpoint = 0;");
      conn.executeStatement("INSERT INTO CalibrationState VALUES (2, 'key', '2026-01-02T12:00:00.000+01:00', 'DataAnalysis', "
                            "NULL, NULL, 1);");
      conn.executeStatement("INSERT INTO FrameMzCalibration VALUES (2, 1, " + run.frame_mz_calibration + ");");
      conn.executeStatement("INSERT INTO FrameMzCalibrationMapping VALUES (2, 1, 1);");
      std::filesystem::create_directories(to_path(copy));
      for (const char* name : {"analysis.tdf", "analysis.tdf_bin", "calibration.sqlite", "calibration.sqlite-wal"})
      {
        std::filesystem::copy_file(to_path(source + "/" + name), to_path(copy + "/" + name));
      }
    } // the last connection closes: the source is checkpointed, the copy keeps its WAL
    TEST_TRUE(std::filesystem::file_size(to_path(copy + "/calibration.sqlite-wal")) > 0)
    TEST_EQUAL(states_seen(calibrationSqliteUri(copy)), 1) // immutable=1: without the WAL
    const std::string warnings = warningsOf([&] { std::tie(mz, im) = peak(copy, BrukerTimsFile::Config()); });
    TEST_TRUE(ppm(mz, acquisition_mz) < 1e-3)
    TEST_REAL_SIMILAR(im, acquisition_im)
    TEST_TRUE(hasText(warnings, "calibration.sqlite-wal of '" + copy + "' holds changes that are not merged"))
    TEST_TRUE(hasText(warnings, "unless the Bruker SDK is used, which applies the latest calibration state itself"))
    TEST_EXCEPTION(Exception::InvalidParameter, peak(copy, with_state(2)))
    TEST_EXCEPTION(Exception::InvalidParameter, peak(copy, with_state(1)))
    // an ordinary read-only open (which writes calibration.sqlite-shm) reads the WAL: state 2 is there
    std::string read_only = calibrationSqliteUri(copy);
    read_only.replace(read_only.rfind("?immutable=1"), std::string::npos, "?mode=ro");
    TEST_EQUAL(states_seen(read_only), 2)
  }

  // a calibration.sqlite that cannot be read: -1 uses the acquisition calibration, N throws
  {
    const std::string broken = make_run("broken");
    std::ofstream(to_path(broken + "/calibration.sqlite"), std::ios::binary | std::ios::trunc) << "not an SQLite database";
    std::tie(mz, im) = peak(broken, BrukerTimsFile::Config());
    TEST_TRUE(ppm(mz, acquisition_mz) < 1e-3)
    TEST_REAL_SIMILAR(im, acquisition_im)
    TEST_EXCEPTION(Exception::InvalidParameter, peak(broken, with_state(1)))
    std::tie(mz, im) = peak(broken, with_state(0));
    TEST_TRUE(ppm(mz, acquisition_mz) < 1e-3)
  }

  // a calibration.sqlite without states: the SDK gives the acquisition calibration as well, so 0 keeps it
  // (BRUKER_SDK fails on the SDK that cannot be loaded here, not on the calibration state)
  {
    const std::string empty = make_run("empty");
    {
      SqliteConnector conn(empty + "/calibration.sqlite", SqliteConnector::SqlOpenMode::READWRITE);
      conn.executeStatement("DELETE FROM CalibrationState;");
    }
    std::tie(mz, im) = peak(empty, with_state(0));
    TEST_TRUE(ppm(mz, acquisition_mz) < 1e-3)
    TEST_REAL_SIMILAR(im, acquisition_im)
    BrukerTimsFile::Config sdk = with_state(0);
    sdk.tims_calibration_strategy = BrukerTimsFile::Config::TimsCalibrationStrategy::BRUKER_SDK;
    TEST_EXCEPTION(Exception::FileNotReadable, peak(empty, sdk))
    TEST_EXCEPTION(Exception::InvalidParameter, peak(empty, with_state(1)))
  }

  // without calibration.sqlite: the acquisition calibration; an Id cannot be found
  {
    const std::string none = make_run("none");
    std::filesystem::remove(to_path(none + "/calibration.sqlite"));
    std::tie(mz, im) = peak(none, BrukerTimsFile::Config());
    TEST_TRUE(ppm(mz, acquisition_mz) < 1e-3)
    TEST_REAL_SIMILAR(im, acquisition_im)
    TEST_EXCEPTION(Exception::InvalidParameter, peak(none, with_state(1)))
  }
  TOLERANCE_RELATIVE(1.0 + 1e-5)
}
END_SECTION

START_SECTION([EXTRA] Config::calibration_state_precursors: the DDA precursor m/z follow the calibration state)
{
  TempDir tmp;
  const CalibrationStateRun& run = calibrationStateRuns()[0]; // ModelType 1 (MSV000095216)
  // MS1 frame 1 and PASEF frame 2, with calibration state 1 of run. Precursor 1 has the m/z of TOF index run.tofs[3] in
  // the acquisition calibration, 2 ppm higher (a third of a TOF step off the TOF grid: the ratio of the state and the
  // acquisition calibration keeps the offset, converting the rounded TOF index back would lose it), as MonoisotopicMz,
  // precursor 2 that of run.tofs[4] as LargestPeakMz only (no charge), both selected in frame 1 (Parent); the third
  // PASEF row is a window without a precursor.
  const std::string d = makeSyntheticTdf(tmp.getPath() + "/dda.d", {{1, 0, '+', 0}, {2, 8, '+', 0}},
    {{1, {{300, run.tofs[3], 1000}}}, {2, {{150, 20000, 100}, {450, 40000, 80}, {650, 60000, 90}}}});
  addCalibrationState(d, run);
  const auto num = [](double x)
  {
    std::ostringstream out;
    out.precision(17);
    out << x;
    return out.str();
  };
  const double mono = run.sdk_mz_acquisition[3] * (1.0 + 2e-6), largest = run.sdk_mz_acquisition[4];
  {
    SqliteConnector conn(d + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE);
    conn.executeStatement("CREATE TABLE Precursors (Id INTEGER PRIMARY KEY, LargestPeakMz REAL, AverageMz REAL, MonoisotopicMz REAL, "
                          "Charge INTEGER, ScanNumber REAL, Intensity REAL, Parent INTEGER);");
    conn.executeStatement("INSERT INTO Precursors VALUES (1, " + num(mono) + ", " + num(mono) + ", " + num(mono) + ", 2, 150.0, "
                          "1000.0, 1), (2, " + num(largest) + ", " + num(largest) + ", NULL, NULL, 450.0, 1000.0, 1);");
    conn.executeStatement("CREATE TABLE PasefFrameMsMsInfo (Frame INTEGER NOT NULL, ScanNumBegin INTEGER NOT NULL, "
                          "ScanNumEnd INTEGER NOT NULL, IsolationMz REAL NOT NULL, IsolationWidth REAL NOT NULL, "
                          "CollisionEnergy REAL NOT NULL, Precursor INTEGER, PRIMARY KEY(Frame, ScanNumBegin)) WITHOUT ROWID;");
    conn.executeStatement("INSERT INTO PasefFrameMsMsInfo VALUES (2, 100, 201, 661.0, 3.0, 30.0, 1), "
                          "(2, 400, 501, 1023.5, 3.0, 35.0, 2), (2, 600, 701, 800.0, 2.0, 40.0, NULL);");
  }
  // An SDK path that cannot be loaded keeps an SDK given by OPENMS_BRUKER_SDK_PATH out of the results
  const auto config = [&tmp](int state, bool precursors)
  {
    BrukerTimsFile::Config cfg;
    cfg.bruker_sdk_path = tmp.getPath() + "/no_such_sdk.so";
    cfg.calibration_state = state;
    cfg.calibration_state_precursors = precursors;
    return cfg;
  };
  // the precursors of the MS2 spectra by native ID (precursor m/z, absolute isolation window), and the precursor m/z
  // calibration recorded
  struct Loaded
  {
    std::map<std::string, Precursor> precursors;
    std::string precursor_calibration, mz_calibration;
  };
  const auto load = [&d](const BrukerTimsFile::Config& cfg)
  {
    MSExperiment exp;
    BrukerTimsFile().load(d, exp, cfg);
    Loaded loaded;
    for (const MSSpectrum& spec : exp)
    {
      if (spec.getMSLevel() == 2 && spec.getPrecursors().size() == 1) loaded.precursors[spec.getNativeID()] = spec.getPrecursors()[0];
    }
    loaded.precursor_calibration = exp.getMetaValue("bruker_precursor_mz_calibration", "").toString();
    loaded.mz_calibration = exp.getMetaValue("bruker_mz_calibration", "").toString();
    return loaded;
  };
  const std::string first = "frame=2 scan=100 precursor=1", second = "frame=2 scan=400 precursor=2", window = "frame=2 scan=600";
  TOLERANCE_RELATIVE(1.0 + 1e-9) // 1e-3 ppm: the model of OpenMS gives the SDK's m/z within 1e-4 ppm

  // default: the precursor m/z of the state (the SDK's m/z of the same TOF indices with the state)
  TEST_EQUAL(BrukerTimsFile::Config().calibration_state_precursors, true)
  Loaded loaded = load(config(-1, true));
  TEST_EQUAL(loaded.precursors.size(), 3)
  ABORT_IF(loaded.precursors.size() != 3)
  TEST_STRING_EQUAL(loaded.mz_calibration, "calibration state 1 (DataAnalysis)")
  TEST_STRING_EQUAL(loaded.precursor_calibration, "calibration state 1 (DataAnalysis)")
  TEST_REAL_SIMILAR(loaded.precursors.at(first).getMZ(), run.sdk_mz[3] * (1.0 + 2e-6))
  TEST_REAL_SIMILAR(loaded.precursors.at(second).getMZ(), run.sdk_mz[4])
  // the isolation windows keep their stored limits, as does the window without a precursor
  const Precursor& p = loaded.precursors.at(first);
  TEST_REAL_SIMILAR(p.getMZ() - p.getIsolationWindowLowerOffset(), 659.5)
  TEST_REAL_SIMILAR(p.getMZ() + p.getIsolationWindowUpperOffset(), 662.5)
  TEST_REAL_SIMILAR(loaded.precursors.at(window).getMZ(), 800.0)
  // transform() gives the same spectra and settings
  testTransformAgainstLoad(d, config(-1, true));

  // calibration_state_precursors false, and the acquisition calibration: the stored m/z
  for (const BrukerTimsFile::Config& cfg : {config(-1, false), config(0, true)})
  {
    loaded = load(cfg);
    TEST_EQUAL(loaded.precursors.size(), 3)
    ABORT_IF(loaded.precursors.size() != 3)
    TEST_STRING_EQUAL(loaded.precursor_calibration, "acquisition (Precursors table)")
    TEST_REAL_SIMILAR(loaded.precursors.at(first).getMZ(), mono)
    TEST_REAL_SIMILAR(loaded.precursors.at(second).getMZ(), largest)
    testTransformAgainstLoad(d, cfg);
  }
  // without MS2 spectra, the record of the precursor calibration stays (it describes the run, whatever MS levels are
  // read); in FRAME mode, which has no precursors, there is none
  BrukerTimsFile::Config ms1_only = config(-1, true);
  ms1_only.load_ms2 = false;
  loaded = load(ms1_only);
  TEST_EQUAL(loaded.precursors.size(), 0)
  TEST_STRING_EQUAL(loaded.precursor_calibration, "calibration state 1 (DataAnalysis)")
  BrukerTimsFile::Config frames = config(-1, true);
  frames.export_mode = BrukerTimsFile::Config::FRAME;
  TEST_STRING_EQUAL(load(frames).precursor_calibration, "")
  testTransformAgainstLoad(d, ms1_only);

  // without Parent, the first PASEF frame of the precursor that the run has: here frame 3 (precursor 1 also names frame 2,
  // which the Frames table lacks)
  {
    const std::string gap = makeSyntheticTdf(tmp.getPath() + "/gap.d", {{1, 0, '+', 0}, {3, 8, '+', 0}},
      {{1, {{300, run.tofs[3], 1000}}}, {3, {{150, 20000, 100}}}});
    addCalibrationState(gap, run);
    SqliteConnector conn(gap + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE);
    conn.executeStatement("CREATE TABLE Precursors (Id INTEGER PRIMARY KEY, LargestPeakMz REAL, AverageMz REAL, MonoisotopicMz REAL, "
                          "Charge INTEGER, ScanNumber REAL, Intensity REAL, Parent INTEGER);");
    conn.executeStatement("INSERT INTO Precursors VALUES (1, " + num(mono) + ", " + num(mono) + ", " + num(mono) + ", 2, 150.0, "
                          "1000.0, NULL);");
    conn.executeStatement("CREATE TABLE PasefFrameMsMsInfo (Frame INTEGER NOT NULL, ScanNumBegin INTEGER NOT NULL, "
                          "ScanNumEnd INTEGER NOT NULL, IsolationMz REAL NOT NULL, IsolationWidth REAL NOT NULL, "
                          "CollisionEnergy REAL NOT NULL, Precursor INTEGER, PRIMARY KEY(Frame, ScanNumBegin)) WITHOUT ROWID;");
    conn.executeStatement("INSERT INTO PasefFrameMsMsInfo VALUES (2, 100, 201, 661.0, 3.0, 30.0, 1), (3, 100, 201, 661.0, 3.0, 30.0, 1);");
  }
  {
    MSExperiment exp;
    BrukerTimsFile().load(tmp.getPath() + "/gap.d", exp, config(-1, true));
    std::vector<Precursor> gap_precursors;
    for (const MSSpectrum& spec : exp)
    {
      if (spec.getMSLevel() == 2 && spec.getPrecursors().size() == 1) gap_precursors.push_back(spec.getPrecursors()[0]);
    }
    TEST_EQUAL(gap_precursors.size(), 1)
    ABORT_IF(gap_precursors.size() != 1)
    TEST_REAL_SIMILAR(gap_precursors[0].getMZ(), run.sdk_mz[3] * (1.0 + 2e-6))
  }

  // an online lock mass state of timsControl (Source timsTOF): the peaks follow it, the precursor m/z keep their stored
  // values (whether timsControl stored them in the state is not known)
  {
    SqliteConnector conn(d + "/calibration.sqlite", SqliteConnector::SqlOpenMode::READWRITE);
    conn.executeStatement("UPDATE CalibrationState SET Source = 'timsTOF';");
  }
  loaded = load(config(-1, true));
  TEST_EQUAL(loaded.precursors.size(), 3)
  ABORT_IF(loaded.precursors.size() != 3)
  TEST_STRING_EQUAL(loaded.mz_calibration, "calibration state 1 (timsTOF)")
  TEST_STRING_EQUAL(loaded.precursor_calibration, "acquisition (Precursors table)")
  TEST_REAL_SIMILAR(loaded.precursors.at(first).getMZ(), mono)
  TEST_REAL_SIMILAR(loaded.precursors.at(second).getMZ(), largest)
  TOLERANCE_RELATIVE(1.0 + 1e-5)
}
END_SECTION

START_SECTION([EXTRA] the calibration of each axis is recorded in the experiment and kept by mzML)
{
  TempDir tmp;
  const CalibrationStateRun& run = calibrationStateRuns()[0];
  const auto make_run = [&tmp, &run](const std::string& name, const std::vector<std::tuple<int, std::string, std::string>>& more_states = {})
  {
    const std::string d = makeSyntheticTdf(tmp.getPath() + "/" + name + ".d", {{1, 0, '+', 0}}, {{1, {{300, 200000, 1000}}}});
    addCalibrationState(d, run, more_states);
    return d;
  };
  const std::string no_sdk = tmp.getPath() + "/no_such_sdk.so";
  const auto config = [&no_sdk](int state, BrukerTimsFile::Config::TimsCalibrationStrategy strategy =
                                             BrukerTimsFile::Config::TimsCalibrationStrategy::AUTO)
  {
    BrukerTimsFile::Config cfg;
    cfg.calibration_state = state;
    cfg.tims_calibration_strategy = strategy;
    cfg.bruker_sdk_path = no_sdk;
    return cfg;
  };
  // bruker_mz_calibration and bruker_im_calibration of the experiment ("-" if missing)
  const auto recorded = [](const ExperimentalSettings& settings)
  {
    return settings.getMetaValue("bruker_mz_calibration", "-").toString() + " | "
           + settings.getMetaValue("bruker_im_calibration", "-").toString();
  };
  const auto loaded = [&recorded](const std::string& d, const BrukerTimsFile::Config& cfg)
  {
    MSExperiment exp;
    BrukerTimsFile().load(d, exp, cfg);
    return recorded(exp);
  };

  const std::string d = make_run("state");
  const std::string state1 = "calibration state 1 (DataAnalysis)";
  const std::string acquisition = "acquisition (MzCalibration table) | acquisition (TimsCalibration table)";
  const std::string linear = "acquisition (linear, GlobalMetadata) | acquisition (linear, GlobalMetadata)";
  TEST_STRING_EQUAL(loaded(d, config(-1)), state1 + " | " + state1)
  TEST_STRING_EQUAL(loaded(d, config(1)), state1 + " | " + state1)
  TEST_STRING_EQUAL(loaded(d, config(0)), acquisition)
  TEST_STRING_EQUAL(loaded(d, config(-1, BrukerTimsFile::Config::TimsCalibrationStrategy::LINEAR)), linear)
  // per axis: state 2 has an m/z calibration of ModelType 3, and the 1/K0 calibration of state 1
  {
    const std::string nulls = "NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL";
    const std::string per_axis = make_run("per_axis", {{2, "3, 285.8, 153883.9, -0.09, 0.0, 0.0, " + nulls, run.state_tims_calibration}});
    TEST_STRING_EQUAL(loaded(per_axis, config(-1)), "acquisition (MzCalibration table) | calibration state 2 (DataAnalysis)")
  }
  // without calibration tables: the linear models
  {
    const std::string bare = makeSyntheticTdf(tmp.getPath() + "/bare.d", {{1, 0, '+', 0}}, {{1, {{300, 200000, 1000}}}});
    TEST_STRING_EQUAL(loaded(bare, config(-1)), linear)
  }

  // transform() gives the consumer the same settings
  {
    MSDataStoringConsumer consumer;
    BrukerTimsFile().transform(d, &consumer, config(-1));
    TEST_STRING_EQUAL(recorded(consumer.getData()), state1 + " | " + state1)
  }

  // readDIAMetadata() records it in the settings it fills (here settings of another run, with other values)
  {
    const std::string dia = makeSyntheticTdf(tmp.getPath() + "/dia.d", {{1, 0, '+', 0}, {2, 9, '+', 0}});
    addSyntheticDIAWindows(dia, {2});
    addCalibrationState(dia, run);
    ExperimentalSettings settings;
    settings.setMetaValue("bruker_mz_calibration", "another run");
    settings.setMetaValue("bruker_im_calibration", "another run");
    BrukerTimsFile().readDIAMetadata(dia, settings, config(0));
    TEST_STRING_EQUAL(recorded(settings), acquisition)
    TEST_EQUAL(settings.getSourceFiles().size(), 1)
    // a call that throws (here on a DDA run) leaves the settings as they were
    TEST_EXCEPTION(Exception::InvalidParameter, BrukerTimsFile().readDIAMetadata(d, settings, config(-1)))
    TEST_STRING_EQUAL(recorded(settings), acquisition)
    // and settings reused for another run have the source file of that run only
    BrukerTimsFile().readDIAMetadata(dia, settings, config(-1));
    TEST_EQUAL(settings.getSourceFiles().size(), 1)
  }

  // mzML keeps them (as userParams of the run)
  {
    MSExperiment exp;
    BrukerTimsFile().load(d, exp, config(-1));
    const std::string mzml = tmp.getPath() + "/state.mzML";
    MzMLFile().store(mzml, exp);
    MSExperiment reloaded;
    MzMLFile().load(mzml, reloaded);
    TEST_STRING_EQUAL(recorded(reloaded), state1 + " | " + state1)
    std::ifstream in(mzml.c_str());
    const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    TEST_TRUE(hasText(text, "<userParam name=\"bruker_mz_calibration\" type=\"xsd:string\" value=\"calibration state 1 (DataAnalysis)\"/>"))
  }
}
END_SECTION

START_SECTION([EXTRA] Config::calibration_state on TSF data)
{
  TempDir tmp;
  const CalibrationStateRun& run = calibrationStateRuns()[0]; // ModelType 1 (MSV000095216)
  // two MS1 frames with a peak at each TOF index of the run
  const std::vector<double> tofs(run.tofs.begin(), run.tofs.end());
  FakeTsfFrame frame;
  for (size_t k = 0; k < tofs.size(); ++k)
  {
    frame.peaks.push_back(static_cast<int>(k));
    frame.intensities.push_back(1000.0f + k);
  }
  const auto make_run = [&](const std::string& name, const std::vector<std::tuple<int, std::string, std::string>>& more_states = {})
  {
    FakeTsfFrame second = frame;
    second.time = 2.0;
    const std::string d = writeFakeTsf(tmp.getPath() + "/" + name + ".d", {frame, second}, "", "3", tofs.data());
    addCalibrationState(d, run, more_states);
    return d;
  };
  // the largest deviation (ppm) of the peaks of each spectrum from @p expected; infinity if a spectrum has other peaks
  const auto max_ppm = [](const MSExperiment& exp, const std::vector<double>& expected)
  {
    double worst = exp.size() == 2 ? 0.0 : std::numeric_limits<double>::infinity();
    for (const MSSpectrum& spectrum : exp)
    {
      if (spectrum.size() != expected.size()) return std::numeric_limits<double>::infinity();
      for (size_t i = 0; i < expected.size(); ++i)
      {
        const double deviation = std::abs(spectrum[i].getMZ() - expected[i]) / expected[i] * 1e6;
        worst = std::isfinite(deviation) ? std::max(worst, deviation) : std::numeric_limits<double>::infinity();
      }
    }
    return worst;
  };
  // an SDK path that cannot be loaded keeps an SDK given by OPENMS_BRUKER_SDK_PATH out of the results
  const std::string no_sdk = tmp.getPath() + "/no_such_sdk.so";
  const auto load = [&no_sdk](const std::string& d, int state)
  {
    BrukerTimsFile::Config cfg;
    cfg.calibration_state = state;
    cfg.bruker_sdk_path = no_sdk;
    MSExperiment exp;
    BrukerTimsFile().load(d, exp, cfg);
    return exp;
  };

  const std::string d = make_run("tsf_state");
  TEST_TRUE(BrukerTimsFile::detectFormat(d) == BrukerTimsFile::DataFormat::TSF)
  const auto files = filesIn(d);
  // default (-1) and 1: the m/z of the Bruker SDK with the state; 0: without it
  TEST_TRUE(max_ppm(load(d, -1), run.sdk_mz) < 1e-4)
  TEST_TRUE(max_ppm(load(d, 1), run.sdk_mz) < 1e-4)
  TEST_TRUE(max_ppm(load(d, 0), run.sdk_mz_acquisition) < 1e-3)
  TEST_TRUE(max_ppm(load(d, 0), run.sdk_mz) > 1.0) // the two differ
  // 0 for a run with states: the SDK (here a path that cannot be loaded) is not tried, with a warning
  TEST_TRUE(hasText(warningsOf([&] { load(d, 0); }), "Bruker SDK not used: calibration_state requests the acquisition "
                                                     "calibration"))
  TEST_EXCEPTION(Exception::InvalidParameter, load(d, 2))
  // FileHandler (as the TOPP tools) applies the latest state, and the experiment records it (m/z only)
  {
    MSExperiment exp;
    FileHandler().loadExperiment(d, exp);
    TEST_TRUE(max_ppm(exp, run.sdk_mz) < 1e-4)
    TEST_STRING_EQUAL(exp.getMetaValue("bruker_mz_calibration", "-").toString(), "calibration state 1 (DataAnalysis)")
    TEST_FALSE(exp.metaValueExists("bruker_im_calibration"))
    exp = load(d, 0);
    TEST_STRING_EQUAL(exp.getMetaValue("bruker_mz_calibration", "-").toString(), "acquisition (MzCalibration table)")
  }
  // reading calibration.sqlite (WAL mode) writes nothing to the .d directory
  TEST_TRUE(filesIn(d) == files)

  // the latest state has an m/z calibration of ModelType 3: the acquisition calibration (with a warning of the TSF
  // reader); an explicitly requested older state applies
  {
    const std::string nulls = "NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL";
    const std::string mt3 = make_run("tsf_mt3", {{2, "3, 285.8, 153883.9, -0.09, 0.0, 0.0, " + nulls, ""}});
    MSExperiment exp;
    const std::string warnings = warningsOf([&] { exp = load(mt3, -1); });
    TEST_TRUE(max_ppm(exp, run.sdk_mz_acquisition) < 1e-3)
    TEST_TRUE(hasText(warnings, "TSF m/z calibration: calibration state 2 of calibration.sqlite is not usable for m/z"))
    TEST_TRUE(hasText(warnings, "m/z uses the acquisition calibration"))
    TEST_TRUE(max_ppm(load(mt3, 1), run.sdk_mz) < 1e-4)
    // requested explicitly, state 2 cannot be used: an error
    TEST_EXCEPTION(Exception::InvalidParameter, load(mt3, 2))
  }

  // LINEAR reads no calibration state: an explicit Id throws
  {
    BrukerTimsFile::Config linear;
    linear.calibration_state = 1;
    linear.tims_calibration_strategy = BrukerTimsFile::Config::TimsCalibrationStrategy::LINEAR;
    MSExperiment exp;
    TEST_EXCEPTION(Exception::InvalidParameter, BrukerTimsFile().load(d, exp, linear))
    linear.calibration_state = -2;
    TEST_EXCEPTION(Exception::InvalidParameter, BrukerTimsFile().load(d, exp, linear))
  }

  // changes in calibration.sqlite-wal: the acquisition calibration
  {
    const std::string wal = make_run("tsf_wal");
    std::ofstream((wal + "/calibration.sqlite-wal").c_str(), std::ios::binary) << "uncheckpointed frames";
    TEST_TRUE(max_ppm(load(wal, -1), run.sdk_mz_acquisition) < 1e-3)
  }
}
END_SECTION

START_SECTION([EXTRA] the helpers of the parity sections report every kind of difference between spectra)
{
  // The sections that compare load(), transform() and loadDIAStreaming() rely on sameSpectrum(),
  // spectrumDifference() and spectraDifference(). A comparison that overlooks a member would let a reader
  // change pass, so every kind of change is tried here on a spectrum shaped like a DIA-PASEF MS2 spectrum.
  MSSpectrum ref{
    {500.25, 10.0f},
    {500.25, 20.0f}, // the same m/z as the peak before, from another ion mobility scan
    {600.5, 30.0f}
  };
  ref.setNativeID("frame=7 windowGroup=1 scan=34");
  ref.setMSLevel(2);
  ref.setRT(12.5);
  ref.setDriftTimeUnit(DriftTimeUnit::VSSC);
  ref.setType(SpectrumSettings::SpectrumType::CENTROID);
  ref.setIMPeakType(IMPeakType::IM_PROFILE);
  DataArrays::FloatDataArray im;
  im.push_back(0.9f);
  im.push_back(1.1f);
  im.push_back(1.0f);
  IMDataConverter::setIMUnit(im, DriftTimeUnit::VSSC);
  ref.getFloatDataArrays().push_back(im);
  Precursor precursor;
  precursor.setMZ(812.5);
  precursor.setIsolationWindowLowerOffset(12.5);
  precursor.setIsolationWindowUpperOffset(12.5);
  ref.setPrecursors({precursor});
  ref.setMetaValue("ion mobility lower limit", 0.8);
  ref.setMetaValue("ion mobility upper limit", 1.2);

  const MSSpectrum copy = ref;
  TEST_EQUAL(sameSpectrum(ref, copy), true)
  TEST_STRING_EQUAL(spectrumDifference(ref, copy), "")

  // what spectrumDifference() says about a copy of the reference spectrum after one change
  const auto difference_after = [&ref](const auto& change)
  {
    MSSpectrum changed = ref;
    change(changed);
    return spectrumDifference(ref, changed);
  };
  const auto names = [](const std::string& difference, const std::string& member)
  {
    return StringUtils::hasSubstring(difference, member);
  };

  // peaks
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s[2].setMZ(600.5000001); }), "peak 2: expected (m/z 600.5"), true)
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s[1].setIntensity(21.0f); }), "peak 1: expected (m/z 500.25, intensity 20)"), true)
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.pop_back(); }), "number of peaks: expected '3', got '2'"), true)
  // the two peaks of equal m/z in the other order
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { std::swap(s[0], s[1]); }), "peak 0: expected (m/z 500.25, intensity 10)"), true)

  // ion mobility array: two values exchanged (all that shows if two peaks of equal m/z and intensity come
  // in another order), its length, its unit, and the number of arrays
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { std::swap(s.getFloatDataArrays()[0][0], s.getFloatDataArrays()[0][1]); }),
                   "float data array 0 ('raw inverse reduced ion mobility array'): value 0: expected"), true)
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.getFloatDataArrays()[0].pop_back(); }), "size: expected '3', got '2'"), true)
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { IMDataConverter::setIMUnit(s.getFloatDataArrays()[0], DriftTimeUnit::MILLISECOND); }),
                   "float data array 0"), true)
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.getFloatDataArrays().clear(); }), "number of float data arrays: expected '1', got '0'"), true)
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.getFloatDataArrays().push_back(s.getFloatDataArrays()[0]); }),
                   "number of float data arrays: expected '1', got '2'"), true)
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.getIntegerDataArrays().resize(1); }), "integer data arrays"), true)
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.getStringDataArrays().resize(1); }), "string data arrays"), true)

  // members of the spectrum
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.setNativeID("frame=7 windowGroup=1 scan=560"); }), "native ID"), true)
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.setMSLevel(1); }), "MS level"), true)
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.setRT(12.500001); }), "RT"), true)
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.setDriftTime(1.0); }), "drift time"), true)
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.setDriftTimeUnit(DriftTimeUnit::MILLISECOND); }), "drift time unit"), true)
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.setType(SpectrumSettings::SpectrumType::PROFILE); }), "spectrum type"), true)
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.setComment("changed"); }), "comment"), true)
  // ... of which MSSpectrum::operator== does not compare these three
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.setIMPeakType(IMPeakType::IM_CENTROIDED); }), "IM peak type"), true)
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.setIMFormat(IMFormat::IM_PEAK); }), "IM format"), true)
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.setName("changed"); }), "name"), true)

  // precursor and meta values
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.getPrecursors()[0].setMZ(837.5); }), "precursor 0: m/z"), true)
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.getPrecursors()[0].setIsolationWindowUpperOffset(12.0); }),
                   "precursor 0: isolation window upper offset"), true)
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.getPrecursors()[0].setCharge(2); }), "precursor 0: charge"), true)
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.getPrecursors().clear(); }), "number of precursors"), true)
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.setMetaValue("ion mobility upper limit", 1.25); }),
                   "meta value 'ion mobility upper limit'"), true)
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.removeMetaValue("ion mobility lower limit"); }), "meta value keys"), true)
  TEST_EQUAL(names(difference_after([](MSSpectrum& s) { s.setMetaValue("another value", 1); }), "meta value keys"), true)

  // The ranges are the one member left out on purpose: load() computes them, the consumers of transform()
  // and loadDIAStreaming() get spectra without. The sections count them instead.
  MSSpectrum with_ranges = ref;
  with_ranges.updateRanges();
  TEST_EQUAL(sameSpectrum(ref, with_ranges), true)
  TEST_EQUAL(hasRanges(ref), false)
  TEST_EQUAL(hasRanges(with_ranges), true)
  MSSpectrum no_peaks;
  no_peaks.updateRanges();
  TEST_EQUAL(hasRanges(no_peaks), false)

  // a series of spectra: the same spectra in another order, a spectrum too few or too many, a changed one
  MSSpectrum next = ref;
  next.setNativeID("frame=16 windowGroup=1 scan=34");
  next.setRT(13.5);
  MSSpectrum changed = next;
  changed.setIMPeakType(IMPeakType::IM_CENTROIDED);
  TEST_STRING_EQUAL(spectraDifference({&ref, &next}, {&copy, &next}), "")
  TEST_STRING_EQUAL(spectraDifference({}, {}), "")
  TEST_EQUAL(names(spectraDifference({&ref, &next}, {&next, &ref}), "2 of 2 compared spectra differ"), true)
  TEST_EQUAL(names(spectraDifference({&ref, &next}, {&next, &ref}), "spectrum 0 (expected native ID 'frame=7 windowGroup=1 scan=34'): native ID"), true)
  TEST_STRING_EQUAL(spectraDifference({&ref, &next}, {&ref}), "number of spectra: expected 2, got 1; ")
  TEST_STRING_EQUAL(spectraDifference({&ref}, {&ref, &next}), "number of spectra: expected 1, got 2; ")
  TEST_EQUAL(names(spectraDifference({&ref, &next}, {&ref, &changed}),
                   "spectrum 1 (expected native ID 'frame=16 windowGroup=1 scan=34'): IM peak type"), true)
  TEST_EQUAL(names(spectraDifference({&ref, &next}, {&ref, &changed}), "1 of 2 compared spectra differ"), true)

  // the counts the sections take from a series
  MSSpectrum unsorted = ref;
  std::swap(unsorted[0], unsorted[2]);
  MSSpectrum ms1;
  ms1.setMSLevel(1);
  const SpectraCounts counts = countSpectra({&ref, &with_ranges, &unsorted, &ms1});
  TEST_EQUAL(counts.spectra, 4)
  TEST_EQUAL(counts.ms1, 1)
  TEST_EQUAL(counts.ms2, 3)
  TEST_EQUAL(counts.peaks, 9)
  TEST_EQUAL(counts.without_peaks, 1)
  TEST_EQUAL(counts.with_ranges, 1)
  TEST_EQUAL(counts.unsorted, 1)

  // ComparingConsumer: what a reader has to do to pass, and what it reports otherwise
  MSExperiment expected;
  expected.addSpectrum(ref);
  expected.addSpectrum(next);
  {
    ComparingConsumer consumer(expected);
    TEST_EQUAL(names(consumer.difference(), "number of spectra: expected 2, got 0"), true)
    consumer.setExpectedSize(5, 0);
    consumer.setExperimentalSettings(ExperimentalSettings());
    MSSpectrum s = ref;
    consumer.consumeSpectrum(s);
    s = next;
    consumer.consumeSpectrum(s);
    TEST_STRING_EQUAL(consumer.difference(), "")
    TEST_EQUAL(consumer.received.spectra, 2)
    TEST_EQUAL(consumer.expected_size_calls, 1)
    TEST_EQUAL(consumer.expected_spectra, 5)
    TEST_EQUAL(consumer.settings_calls, 1)
    TEST_EQUAL(consumer.size_known_at_first_spectrum, true)
    TEST_EQUAL(consumer.settings_known_at_first_spectrum, true)
    // a spectrum more than expected
    consumer.consumeSpectrum(s);
    TEST_STRING_EQUAL(consumer.difference(), "number of spectra: expected 2, got 3; ")
  }
  {
    // spectra in the wrong order, and the settings and the size only after the first spectrum
    ComparingConsumer consumer(expected);
    MSSpectrum s = next;
    consumer.consumeSpectrum(s);
    consumer.setExpectedSize(2, 0);
    consumer.setExperimentalSettings(ExperimentalSettings());
    s = ref;
    consumer.consumeSpectrum(s);
    TEST_EQUAL(names(consumer.difference(), "2 of 2 compared spectra differ"), true)
    TEST_EQUAL(consumer.size_known_at_first_spectrum, false)
    TEST_EQUAL(consumer.settings_known_at_first_spectrum, false)
  }
}
END_SECTION

// Integration tests (only run when ENABLE_OPENTIMS_TESTS is ON and data is available)
#ifdef OPENTIMS_DDA_TEST_DATA

START_SECTION(DDA loading integration test)
{
  BrukerTimsFile f;
  MSExperiment exp;
  f.load(OPENTIMS_DDA_TEST_DATA, exp);

  // Verify we got spectra
  TEST_NOT_EQUAL(exp.size(), 0);

  // Check MS levels present
  bool has_ms1 = false, has_ms2 = false;
  for (const auto& spec : exp)
  {
    if (spec.getMSLevel() == 1) has_ms1 = true;
    if (spec.getMSLevel() == 2) has_ms2 = true;
  }
  TEST_EQUAL(has_ms1, true);
  TEST_EQUAL(has_ms2, true);

  // Check MS1 spectra have IM data in IM_PEAK format
  for (const auto& spec : exp)
  {
    if (spec.getMSLevel() == 1 && !spec.empty())
    {
      TEST_EQUAL(spec.containsIMData(), true);
      break;
    }
  }

  // Check MS2 spectra have precursor and drift time
  for (const auto& spec : exp)
  {
    if (spec.getMSLevel() == 2 && !spec.getPrecursors().empty())
    {
      TEST_NOT_EQUAL(spec.getDriftTime(), 0.0);
      TEST_EQUAL(spec.getDriftTimeUnit(), DriftTimeUnit::VSSC);
      TEST_NOT_EQUAL(spec.getPrecursors()[0].getMZ(), 0.0);
      // TDF MS2 peaks are detector-centroided; must be labelled CENTROID so
      // downstream tools (e.g. CometAdapter) don't reject them as profile.
      TEST_EQUAL(spec.getType(), SpectrumSettings::SpectrumType::CENTROID);
      break;
    }
  }

  // Activation: no precursor of this run has PasefFrameMsMsInfo rows with different collision energies, so every MS2
  // precursor has one (the run's energies are 20.6 to 54.7 eV). The run does not record MSMSAuto_FragmentationMode
  // (only MSMSManual_ListFragmentationMode), so there is no activation method.
  Size ms2_count = 0, with_ce = 0, ce_in_range = 0, with_activation = 0;
  for (const auto& spec : exp)
  {
    if (spec.getMSLevel() != 2 || spec.getPrecursors().size() != 1) continue;
    const Precursor& p = spec.getPrecursors()[0];
    ++ms2_count;
    if (p.metaValueExists("collision energy"))
    {
      ++with_ce;
      const double ce = p.getMetaValue("collision energy");
      if (ce >= 20.0 && ce <= 55.0) ++ce_in_range;
    }
    if (!p.getActivationMethods().empty()) ++with_activation;
  }
  TEST_NOT_EQUAL(ms2_count, 0)
  TEST_EQUAL(with_ce, ms2_count)
  TEST_EQUAL(ce_in_range, ms2_count)
  TEST_EQUAL(with_activation, 0)
  STATUS(with_ce << " / " << with_activation << " of " << ms2_count
         << " MS2 precursors have a collision energy / an activation method")

  // Verify source file metadata was populated (I4)
  TEST_NOT_EQUAL(exp.getSourceFiles().size(), 0);

  // Start of the acquisition and the instrument, from GlobalMetadata. This instrument calls itself 'impacTEM-pt', which
  // is no PSI-MS model name, so the timsTOF series is reported (as msconvert does).
  TEST_EQUAL(exp.getDateTime().get(), "2021-05-10 10:10:44")
  TEST_EQUAL(exp.getMetaValue("mzml_start_time_stamp").toString(), "2021-05-10T10:10:44.193+01:00")
  TEST_EQUAL(exp.getInstrument().getName(), "Bruker Daltonics timsTOF series")
  TEST_EQUAL(exp.getInstrument().getModel(), "impacTEM-pt")
  TEST_EQUAL(exp.getInstrument().getVendor(), "Bruker")
  TEST_EQUAL(exp.getInstrument().getMetaValue("instrument serial number").toString(), "1854399.00095")
}
END_SECTION

START_SECTION([EXTRA] Bruker SDK is optional in AUTO and required only by BRUKER_SDK)
{
  BrukerTimsFile f;
  BrukerTimsFile::Config cfg;
  cfg.export_mode = BrukerTimsFile::Config::FRAME;
  cfg.frame_id_min = 1;
  cfg.frame_id_max = 2;
  cfg.bruker_sdk_path = "/nonexistent/libtimsdata.so";

  // AUTO: an unusable SDK only produces a warning; m/z and 1/K0 come from analysis.tdf
  MSExperiment exp_auto;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_auto, cfg);
  TEST_EQUAL(exp_auto.size(), 2);

  // BRUKER_SDK explicitly requests the SDK
  cfg.tims_calibration_strategy = BrukerTimsFile::Config::TimsCalibrationStrategy::BRUKER_SDK;
  MSExperiment exp_sdk;
  TEST_EXCEPTION(Exception::FileNotReadable, f.load(OPENTIMS_DDA_TEST_DATA, exp_sdk, cfg));
}
END_SECTION

START_SECTION(DDA native ID format test)
{
  // Contract: DDA MS2 native IDs are "frame=<F> scan=<S> precursor=<P>".
  // This extends the MS:1002818 pattern with a trailing "precursor=<P>"
  // token because OpenMS aggregates all PasefFrameMsMsInfo entries sharing
  // the same Precursors.Id into ONE spectrum (pwiz emits per-mobility-scan,
  // so its (frame, scan_begin) pairs are inherently unique — ours are not).
  // The Precursors.Id is ALSO duplicated as MetaValue "bruker_precursor_id"
  // for typed programmatic access.
  BrukerTimsFile f;
  MSExperiment exp;
  f.load(OPENTIMS_DDA_TEST_DATA, exp);

  // Find a non-empty MS2 spectrum
  const MSSpectrum* ms2 = nullptr;
  for (const auto& spec : exp)
  {
    if (spec.getMSLevel() == 2 && !spec.empty())
    {
      ms2 = &spec;
      break;
    }
  }
  TEST_NOT_EQUAL(ms2, nullptr);

  const std::string& id = ms2->getNativeID();
  TEST_EQUAL(StringUtils::hasPrefix(id, "frame="), true);
  TEST_EQUAL(StringUtils::hasSubstring(id, " scan="), true);
  TEST_EQUAL(StringUtils::hasSubstring(id, " precursor="), true);

  // Precursors.Id must ALSO be stored as a typed MetaValue.
  TEST_EQUAL(ms2->metaValueExists("bruker_precursor_id"), true);

  // All DDA MS2 native IDs must be unique inside the run (XSD-level mzML
  // requirement). This is what the "precursor=<P>" disambiguator buys us.
  std::set<std::string> ms2_ids;
  Size ms2_count = 0;
  for (const auto& spec : exp)
  {
    if (spec.getMSLevel() == 2)
    {
      ms2_ids.insert(spec.getNativeID());
      ++ms2_count;
    }
  }
  TEST_EQUAL(ms2_ids.size(), ms2_count);

  STATUS("DDA MS2 native ID sample: " << id
         << " bruker_precursor_id=" << ms2->getMetaValue("bruker_precursor_id").toString());
}
END_SECTION

START_SECTION([EXTRA] DDA precursors: m/z without a monoisotopic peak and ion mobility from the Precursors table)
{
  // A copy of the run in which one precursor has no monoisotopic m/z and no charge (NULL), as the acquisition software
  // writes them for precursors whose charge it could not determine. Its spectrum gets the m/z of the most intense peak
  // (LargestPeakMz) instead of 0, and charge 0.
  TempDir tmp;
  const std::string path = OPENTIMS_DDA_TEST_DATA;
  const std::string copy = tmp.getPath() + "/null_mono.d";
  File::makeDir(copy);
  std::filesystem::copy_file(to_path(path + "/analysis.tdf"), to_path(copy + "/analysis.tdf"));
  std::filesystem::permissions(to_path(copy + "/analysis.tdf"), std::filesystem::perms::owner_write, std::filesystem::perm_options::add);
  std::error_code ec;
  std::filesystem::create_hard_link(to_path(path + "/analysis.tdf_bin"), to_path(copy + "/analysis.tdf_bin"), ec);
  if (ec) std::filesystem::copy_file(to_path(path + "/analysis.tdf_bin"), to_path(copy + "/analysis.tdf_bin"));

  // The precursor with MS/MS spectra with the smallest Id loses its monoisotopic m/z and charge; its largest peak gets a
  // marker m/z that no other precursor has, by which its spectrum is found below.
  const double largest_peak_mz = 777.123456;
  {
    SqliteConnector conn(copy + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE);
    conn.executeStatement("UPDATE Precursors SET MonoisotopicMz = NULL, Charge = NULL, LargestPeakMz = 777.123456 "
                          "WHERE Id = (SELECT MIN(Precursor) FROM PasefFrameMsMsInfo)");
  }

  BrukerTimsFile f;
  BrukerTimsFile::Config cfg;
  cfg.load_ms1 = false;
  MSExperiment exp;
  f.load(copy, exp, cfg);
  const MSSpectrum* found = nullptr;
  Size zero_mz = 0;
  for (const MSSpectrum& spec : exp)
  {
    if (spec.getMSLevel() != 2 || spec.getPrecursors().empty()) continue;
    if (spec.getPrecursors()[0].getMZ() <= 0.0) ++zero_mz;
    if (std::fabs(spec.getPrecursors()[0].getMZ() - largest_peak_mz) < 1e-6) found = &spec;
  }
  TEST_EQUAL(zero_mz, 0)
  TEST_NOT_EQUAL(found, nullptr)
  ABORT_IF(found == nullptr)
  const Precursor& prec = found->getPrecursors()[0];
  TEST_REAL_SIMILAR(prec.getMZ(), largest_peak_mz)
  TEST_EQUAL(prec.getCharge(), 0)

  // The precursor's ion mobility (its ScanNumber converted to 1/K0) is the same on the spectrum and on the precursor,
  // and a plausible timsTOF 1/K0
  TEST_EQUAL(prec.getDriftTimeUnit() == DriftTimeUnit::VSSC, true)
  TEST_REAL_SIMILAR(found->getDriftTime(), prec.getDriftTime())
  TEST_TRUE(prec.getDriftTime() > 0.4 && prec.getDriftTime() < 2.0)
  STATUS("precursor without monoisotopic m/z: 1/K0 " << prec.getDriftTime());
}
END_SECTION

START_SECTION(Bruker load_ms1=false test)
{
  BrukerTimsFile f;

  // Baseline: default config loads both MS1 and MS2
  MSExperiment exp_both;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_both);
  Size raw_ms1 = 0, raw_ms2 = 0;
  for (const auto& s : exp_both)
  {
    if (s.getMSLevel() == 1) ++raw_ms1;
    else if (s.getMSLevel() == 2) ++raw_ms2;
  }
  TEST_NOT_EQUAL(raw_ms1, 0);
  TEST_NOT_EQUAL(raw_ms2, 0);

  // load_ms1=false: zero MS1, MS2 count unchanged
  BrukerTimsFile::Config cfg;
  cfg.load_ms1 = false;
  MSExperiment exp_ms2_only;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_ms2_only, cfg);
  Size skip_ms1 = 0, skip_ms2 = 0;
  for (const auto& s : exp_ms2_only)
  {
    if (s.getMSLevel() == 1) ++skip_ms1;
    else if (s.getMSLevel() == 2) ++skip_ms2;
  }
  TEST_EQUAL(skip_ms1, 0);
  TEST_EQUAL(skip_ms2, raw_ms2);

  STATUS("DDA load_ms1=false: raw MS1=" << raw_ms1 << " MS2=" << raw_ms2
         << " | skipped MS1=" << skip_ms1 << " MS2=" << skip_ms2);

#ifdef OPENTIMS_DIA_TEST_DATA
  // Same invariant on DIA
  MSExperiment exp_dia_both;
  f.load(OPENTIMS_DIA_TEST_DATA, exp_dia_both);
  Size dia_raw_ms1 = 0, dia_raw_ms2 = 0;
  for (const auto& s : exp_dia_both)
  {
    if (s.getMSLevel() == 1) ++dia_raw_ms1;
    else if (s.getMSLevel() == 2) ++dia_raw_ms2;
  }

  BrukerTimsFile::Config cfg_dia;
  cfg_dia.load_ms1 = false;
  MSExperiment exp_dia_skip;
  f.load(OPENTIMS_DIA_TEST_DATA, exp_dia_skip, cfg_dia);
  Size dia_skip_ms1 = 0, dia_skip_ms2 = 0;
  for (const auto& s : exp_dia_skip)
  {
    if (s.getMSLevel() == 1) ++dia_skip_ms1;
    else if (s.getMSLevel() == 2) ++dia_skip_ms2;
  }
  TEST_EQUAL(dia_skip_ms1, 0);
  TEST_EQUAL(dia_skip_ms2, dia_raw_ms2);

  // FRAME export mode must also honor load_ms1 (skips level==1 loop)
  BrukerTimsFile::Config cfg_frame;
  cfg_frame.export_mode = BrukerTimsFile::Config::FRAME;
  cfg_frame.load_ms1 = false;
  MSExperiment exp_frame;
  f.load(OPENTIMS_DIA_TEST_DATA, exp_frame, cfg_frame);
  Size frame_ms1 = 0;
  for (const auto& s : exp_frame)
  {
    if (s.getMSLevel() == 1) ++frame_ms1;
  }
  TEST_EQUAL(frame_ms1, 0);
#endif
}
END_SECTION

START_SECTION(Bruker load_ms2=false test)
{
  // MS1 only: the MS1 spectra are those of a load of both levels, and the MS2 frames are not read (for DDA
  // the precursor table neither). On the first frames of the runs, to keep the section short.
  using Config = BrukerTimsFile::Config;
  BrukerTimsFile f;
  std::vector<std::pair<std::string, Config::ExportMode>> runs = {{OPENTIMS_DDA_TEST_DATA, Config::AUTO},
                                                                   {OPENTIMS_DDA_TEST_DATA, Config::FRAME}};
#ifdef OPENTIMS_DIA_TEST_DATA
  runs.emplace_back(OPENTIMS_DIA_TEST_DATA, Config::AUTO);
  runs.emplace_back(OPENTIMS_DIA_TEST_DATA, Config::FRAME);
#endif
  for (const auto& [path, mode] : runs)
  {
    Config cfg;
    cfg.export_mode = mode;
    cfg.frame_id_min = 1;
    cfg.frame_id_max = 60;
    MSExperiment both;
    f.load(path, both, cfg);
    const SpectraCounts all = countSpectra(spectrumPointers(both));
    TEST_EQUAL(all.ms1 > 0 && all.ms2 > 0, true)

    cfg.load_ms2 = false;
    MSExperiment ms1_only;
    f.load(path, ms1_only, cfg);
    TEST_EQUAL(ms1_only.size(), all.ms1)
    TEST_STRING_EQUAL(spectraDifference(spectrumPointers(both, 1), spectrumPointers(ms1_only)), "")

    // transform() delivers the same spectra and announces their number
    const TransformParity r = testTransformAgainstLoad(path, cfg);
    TEST_EQUAL(r.loaded.spectra, all.ms1)
    TEST_EQUAL(r.loaded.ms2, 0)
    TEST_EQUAL(r.expected_size, all.ms1)

    // neither level: no spectra, but the run is still described
    cfg.load_ms1 = false;
    MSExperiment none;
    f.load(path, none, cfg);
    TEST_EQUAL(none.size(), 0)
    TEST_EQUAL(none.getSourceFiles().size(), 1)
  }

#ifdef OPENTIMS_DIA_TEST_DATA
  // DIA streaming: readDIAMetadata() announces no MS2 spectra and loadDIAStreaming() delivers none
  {
    Config cfg;
    cfg.frame_id_min = 1;
    cfg.frame_id_max = 60;
    cfg.load_ms2 = false;
    ExperimentalSettings settings;
    const auto meta = f.readDIAMetadata(OPENTIMS_DIA_TEST_DATA, settings, cfg);
    TEST_EQUAL(meta.nr_ms1_spectra > 0, true)
    TEST_EQUAL(meta.boundaries.empty(), false)
    Size announced_ms2 = 0;
    for (const int n : meta.nr_ms2_spectra) announced_ms2 += n;
    TEST_EQUAL(announced_ms2, 0)

    InspectableSwathConsumer consumer(meta.boundaries);
    f.loadDIAStreaming(OPENTIMS_DIA_TEST_DATA, consumer, cfg);
    TEST_EQUAL(consumer.ms1Map() != nullptr, true)
    if (consumer.ms1Map() != nullptr) TEST_EQUAL(consumer.ms1Map()->size(), static_cast<Size>(meta.nr_ms1_spectra))
    Size streamed_ms2 = 0;
    for (Size w = 0; w < meta.boundaries.size(); ++w)
    {
      if (consumer.swathMap(w) != nullptr) streamed_ms2 += consumer.swathMap(w)->size();
    }
    TEST_EQUAL(streamed_ms2, 0)
  }
#endif
}
END_SECTION

START_SECTION([FileHandler] the reader skips what the PeakFileOptions exclude)
{
  // FileHandler::loadExperiment() passes the MS levels and the retention time range of its PeakFileOptions on to
  // the reader (which then selects spectra by their retention time, Config::rt_selects_spectra), so that the
  // excluded frames are not decoded. The result has to be that of loading everything and filtering afterwards: in
  // particular a DDA MS2 spectrum at the end of a retention time range is built from all of its frames. FileHandler
  // takes Bruker data by the '.d' suffix of the path, which the fixture directories do not have.
  TempDir tmp;
  std::vector<std::pair<std::string, std::string>> runs = {{OPENTIMS_DDA_TEST_DATA, tmp.getPath() + "/dda.d"}};
#ifdef OPENTIMS_DIA_TEST_DATA
  runs.emplace_back(OPENTIMS_DIA_TEST_DATA, tmp.getPath() + "/dia.d");
#endif
  for (const auto& [fixture, d_path] : runs)
  {
    std::error_code link_error;
    std::filesystem::create_directory_symlink(fixture, d_path, link_error);
    if (link_error)
    {
      STATUS("no symbolic link to " << fixture << " (" << link_error.message() << "): not tested")
      continue;
    }
    TEST_EQUAL(FileHandler::getType(d_path), FileTypes::BRUKER_TDF)

    MSExperiment full; // what the reader returns without any options
    BrukerTimsFile().load(d_path, full);
    const std::vector<const MSSpectrum*> full_ms1 = spectrumPointers(full, 1);
    const std::vector<const MSSpectrum*> full_ms2 = spectrumPointers(full, 2);
    TEST_EQUAL(full_ms1.size() > 20 && full_ms2.size() > 20, true)
    // a retention time range that begins and ends at MS1 spectra: PeakFileOptions excludes the upper limit
    const double rt_lo = full_ms1[full_ms1.size() / 2]->getRT();
    const double rt_hi = full_ms1[full_ms1.size() / 2 + 10]->getRT();

    struct Filter
    {
      std::vector<Int> ms_levels;
      bool rt_range;
    };
    for (const Filter& filter : {Filter{{2}, false}, Filter{{1}, true}, Filter{{2}, true}, Filter{{1, 2}, true}, Filter{{3}, false}})
    {
      FileHandler handler;
      handler.getOptions().setMSLevels(filter.ms_levels);
      if (filter.rt_range) handler.getOptions().setRTRange(DRange<1>(rt_lo, rt_hi));
      MSExperiment filtered;
      handler.loadExperiment(d_path, filtered, {FileTypes::BRUKER_TDF});

      std::vector<const MSSpectrum*> expected;
      for (const MSSpectrum& s : full)
      {
        if (std::find(filter.ms_levels.begin(), filter.ms_levels.end(), static_cast<Int>(s.getMSLevel())) == filter.ms_levels.end()) continue;
        if (filter.rt_range && (s.getRT() < rt_lo || s.getRT() >= rt_hi)) continue;
        expected.push_back(&s);
      }
      TEST_EQUAL(expected.empty(), filter.ms_levels == std::vector<Int>{3})
      TEST_EQUAL(expected.size() < full.size(), true)
      TEST_STRING_EQUAL(spectraDifference(expected, spectrumPointers(filtered)), "")
      TEST_TRUE(filtered.getExperimentalSettings() == full.getExperimentalSettings())
    }
  }
}
END_SECTION

START_SECTION([FileHandler] transformExperiment() gives what loadExperiment() returns)
{
  // FileHandler::transformExperiment() has the reader skip what the PeakFileOptions exclude, as loadExperiment() does,
  // and applies the options to every spectrum on its way to the consumer. With the same options the consumer has to
  // receive the spectra of loadExperiment(): in particular all peaks of a DDA MS2 spectrum at the end of a retention
  // time range, and per-peak ion mobility arrays that stay aligned with the peaks the m/z and intensity ranges keep.
  TempDir tmp;
  std::vector<std::pair<std::string, std::string>> runs = {{OPENTIMS_DDA_TEST_DATA, tmp.getPath() + "/dda.d"}};
#ifdef OPENTIMS_DIA_TEST_DATA
  runs.emplace_back(OPENTIMS_DIA_TEST_DATA, tmp.getPath() + "/dia.d");
#endif
  for (const auto& [fixture, d_path] : runs)
  {
    std::error_code link_error;
    std::filesystem::create_directory_symlink(fixture, d_path, link_error);
    if (link_error)
    {
      STATUS("no symbolic link to " << fixture << " (" << link_error.message() << "): not tested")
      continue;
    }

    // a retention time range that begins and ends at MS1 spectra, and an intensity range that drops the weaker
    // half of the peaks of a spectrum in it
    FileHandler ms1_loader;
    ms1_loader.getOptions().setMSLevels({1});
    MSExperiment ms1;
    ms1_loader.loadExperiment(d_path, ms1, {FileTypes::BRUKER_TDF});
    TEST_EQUAL(ms1.size() > 20, true)
    ABORT_IF(ms1.size() <= 20)
    const MSSpectrum& middle = ms1[ms1.size() / 2];
    const DRange<1> rt_range(middle.getRT(), ms1[ms1.size() / 2 + 10].getRT());
    std::vector<double> intensities;
    for (const Peak1D& p : middle) intensities.push_back(p.getIntensity());
    TEST_EQUAL(intensities.size() > 10, true)
    ABORT_IF(intensities.size() <= 10)
    const double max_intensity = *std::max_element(intensities.begin(), intensities.end());
    std::nth_element(intensities.begin(), intensities.begin() + intensities.size() / 2, intensities.end());
    const DRange<1> intensity_range(intensities[intensities.size() / 2], max_intensity * 2.0);
    const DRange<1> mz_range(400.0, 800.0);

    std::vector<PeakFileOptions> option_sets(8);
    option_sets[0].setMSLevels({2}); // DDA: the MS2 spectra at the ends of the range are built from frames outside it
    option_sets[0].setRTRange(rt_range);
    option_sets[1].setMSLevels({1}); // the reader selects the frames by retention time
    option_sets[1].setRTRange(rt_range);
    option_sets[1].setMZRange(mz_range);
    option_sets[1].setIntensityRange(intensity_range);
    option_sets[2].setMSLevels({2}); // DIA MS2 spectra have per-peak ion mobility as well
    option_sets[2].setPrecursorMZRange(DRange<1>(500.0, 700.0));
    option_sets[2].setMZRange(mz_range);
    option_sets[3].setMSLevels({1});
    option_sets[3].setRTRange(rt_range);
    option_sets[3].setMetadataOnly(true);
    option_sets[4].setMSLevels({2});
    option_sets[4].setRTRange(rt_range);
    option_sets[4].setFillData(false); // spectra without peaks, as with metadata-only
    option_sets[5].setMSLevels({3});   // nothing the reader gives
    const DRange<1> im_range(0.9, 1.1);
    option_sets[6].setMSLevels({2});   // DDA: MS2 spectra by their ion mobility, DIA: peaks by theirs
    option_sets[6].setRTRange(rt_range);
    option_sets[6].setIMRange(im_range);
    option_sets[7].setMSLevels({1});   // peaks by their ion mobility
    option_sets[7].setRTRange(rt_range);
    option_sets[7].setIMRange(im_range);

    for (Size i = 0; i < option_sets.size(); ++i)
    {
      STATUS(d_path << ", options " << i)
      FileHandler handler;
      handler.setOptions(option_sets[i]);
      MSExperiment loaded;
      handler.loadExperiment(d_path, loaded, {FileTypes::BRUKER_TDF});
      ComparingConsumer consumer(loaded);
      handler.transformExperiment(d_path, &consumer, {FileTypes::BRUKER_TDF});

      TEST_STRING_EQUAL(consumer.difference(), "")
      TEST_EQUAL(consumer.received.spectra, loaded.size())
      TEST_EQUAL(loaded.empty(), i == 5)
      TEST_EQUAL(consumer.received.without_peaks == consumer.received.spectra, i >= 3 && i <= 5)
      // the settings and the (upper bound of the) number of spectra arrive once, before the first spectrum
      TEST_EQUAL(consumer.settings_calls, 1)
      TEST_TRUE(consumer.settings == loaded.getExperimentalSettings())
      TEST_EQUAL(consumer.expected_size_calls, 1)
      TEST_EQUAL(consumer.size_known_at_first_spectrum || loaded.empty(), true)
      TEST_EQUAL(consumer.expected_spectra >= consumer.received.spectra, true)
      // the per-peak arrays are as long as the peaks the filters keep
      Size misaligned = 0;
      for (const MSSpectrum& s : loaded)
      {
        for (const auto& array : s.getFloatDataArrays())
        {
          if (array.size() != s.size()) ++misaligned;
        }
      }
      TEST_EQUAL(misaligned, 0)
      if (option_sets[i].hasIMRange())
      {
        // what is left lies in the ion mobility range
        Size outside = 0;
        for (const MSSpectrum& s : loaded)
        {
          if (s.containsIMData())
          {
            for (const float im : s.getFloatDataArrays()[s.getIMData().first])
            {
              if (! im_range.encloses(DPosition<1>(im))) ++outside;
            }
          }
          else if (! im_range.encloses(DPosition<1>(s.getDriftTime()))) ++outside;
        }
        TEST_EQUAL(outside, 0)
      }
    }

    // the source file rewritten, as by loadExperiment()
    FileHandler nothing;
    nothing.getOptions().setMSLevels({3});
    MSExperiment loaded_rewritten;
    nothing.loadExperiment(d_path, loaded_rewritten, {FileTypes::BRUKER_TDF}, ProgressLogger::NONE, true);
    ComparingConsumer rewritten(loaded_rewritten);
    nothing.transformExperiment(d_path, &rewritten, {FileTypes::BRUKER_TDF}, ProgressLogger::NONE, true);
    TEST_EQUAL(rewritten.settings.getSourceFiles().size(), 1)
    ABORT_IF(rewritten.settings.getSourceFiles().size() != 1)
    TEST_STRING_EQUAL(rewritten.settings.getSourceFiles()[0].getNameOfFile(), File::basename(d_path))
    TEST_TRUE(rewritten.settings == loaded_rewritten.getExperimentalSettings())
  }
}
END_SECTION

START_SECTION([EXTRA] rt_selects_spectra and im_min/im_max give the spectra of a load filtered afterwards)
{
  // With rt_selects_spectra, load() returns the spectra of a load without the RT range whose RT lies in it, unchanged: a
  // DDA MS2 spectrum at an end of the range is built from all of its frames, an aggregated spectrum from all of its
  // neighbors. im_min/im_max remove the peaks outside the IM range from the spectra with an IM per peak and leave out the
  // DDA MS2 spectra whose IM lies outside. Both are compared with a load without them, filtered here. The loads are
  // limited to 400 frames; the RT range lies well inside them, so that the aggregation neighbors of its spectra are
  // among them.
  std::vector<std::string> runs = {OPENTIMS_DDA_TEST_DATA};
#ifdef OPENTIMS_DIA_TEST_DATA
  runs.emplace_back(OPENTIMS_DIA_TEST_DATA);
#endif
  for (Size run = 0; run < runs.size(); ++run)
  {
    const std::string& path = runs[run];
    BrukerTimsFile::Config window;
    window.frame_id_min = 1500;
    window.frame_id_max = 1900;

    MSExperiment ms1;
    {
      BrukerTimsFile::Config cfg = window;
      cfg.load_ms2 = false;
      BrukerTimsFile().load(path, ms1, cfg);
    }
    TEST_EQUAL(ms1.size() > 30, true)
    ABORT_IF(ms1.size() <= 30)
    const double rt_min = ms1[10].getRT();
    const double rt_max = ms1[ms1.size() - 11].getRT();
    const double im_min = 0.9;
    const double im_max = 1.1;

    // what the ranges leave of the spectra of a load without them
    const auto filtered = [&](const MSExperiment& exp, bool by_rt, bool by_im, double im_lo, double im_hi)
    {
      MSExperiment result;
      for (MSSpectrum s : exp)
      {
        if (by_rt && (s.getRT() < rt_min || s.getRT() > rt_max)) continue;
        if (by_im && s.containsIMData())
        {
          const auto& im = s.getFloatDataArrays()[s.getIMData().first];
          std::vector<Size> kept;
          for (Size i = 0; i < s.size(); ++i)
          {
            if (im[i] >= im_lo && im[i] <= im_hi) kept.push_back(i);
          }
          s.select(kept);
        }
        else if (by_im && s.getDriftTime() != IMTypes::DRIFTTIME_NOT_SET && (s.getDriftTime() < im_lo || s.getDriftTime() > im_hi))
        {
          continue;
        }
        result.addSpectrum(s);
      }
      return result;
    };
    const auto peaks = [](const MSExperiment& exp)
    {
      Size n = 0;
      for (const MSSpectrum& s : exp) n += s.size();
      return n;
    };

    struct Case
    {
      std::string name;
      BrukerTimsFile::Config config;
      bool by_rt;
      bool by_im;
      double im_lo;
      double im_hi;
    };
    BrukerTimsFile::Config aggregated = window; // MS1 over 2 neighbors on each side, DIA MS2 over 1
    aggregated.ms1_n_neighbors = 2;
    aggregated.dia_ms2_n_neighbors = 1;
    BrukerTimsFile::Config frames = window;
    frames.export_mode = BrukerTimsFile::Config::FRAME;
    const double inf = std::numeric_limits<double>::infinity();
    const std::vector<Case> cases = {{"RT", window, true, false, im_min, im_max},
                                     {"RT, aggregated", aggregated, true, false, im_min, im_max},
                                     {"RT, frames", frames, true, false, im_min, im_max},
                                     {"IM", window, false, true, im_min, im_max},
                                     {"IM, lower bound only", window, false, true, im_min, inf},
                                     {"RT and IM", window, true, true, im_min, im_max}};
    for (const Case& c : cases)
    {
      STATUS(path << ": " << c.name)
      MSExperiment all;
      BrukerTimsFile().load(path, all, c.config);
      const MSExperiment expected = filtered(all, c.by_rt, c.by_im, c.im_lo, c.im_hi);
      TEST_EQUAL(expected.size() > 0, true)
      TEST_EQUAL(peaks(expected) < peaks(all), true)

      BrukerTimsFile::Config selecting = c.config;
      if (c.by_rt)
      {
        selecting.rt_min_sec = rt_min;
        selecting.rt_max_sec = rt_max;
        selecting.rt_selects_spectra = true;
      }
      if (c.by_im)
      {
        selecting.im_min = c.im_lo;
        selecting.im_max = c.im_hi;
      }
      MSExperiment selected;
      BrukerTimsFile().load(path, selected, selecting);
      TEST_STRING_EQUAL(spectraDifference(spectrumPointers(expected), spectrumPointers(selected)), "")
      // transform() delivers the same, and announces an upper bound of the number of spectra
      testTransformAgainstLoad(path, selecting);

      if (run == 0 && c.name == "RT")
      {
        // the frames in the range (rt_selects_spectra = false) give other DDA MS2 spectra: partial ones at the ends of
        // the range, and ones whose mean time lies outside it
        selecting.rt_selects_spectra = false;
        MSExperiment by_frames;
        BrukerTimsFile().load(path, by_frames, selecting);
        TEST_NOT_EQUAL(spectraDifference(spectrumPointers(expected), spectrumPointers(by_frames)), "")
      }
    }

    // a NaN bound leaves no peaks, as an empty range does (it does not switch the filter off)
    BrukerTimsFile::Config nan_range = window;
    nan_range.im_max = std::numeric_limits<double>::quiet_NaN();
    MSExperiment none;
    BrukerTimsFile().load(path, none, nan_range);
    TEST_EQUAL(peaks(none), 0)
  }
}
END_SECTION

START_SECTION(Bruker frame_id range filter test)
{
  BrukerTimsFile f;

  // --- Baseline (default range): full FRAME-mode load of DDA fixture ---
  BrukerTimsFile::Config cfg_full;
  cfg_full.export_mode = BrukerTimsFile::Config::FRAME;
  MSExperiment exp_full;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_full, cfg_full);
  TEST_NOT_EQUAL(exp_full.size(), 0);

  // FRAME mode emits exactly one spectrum per frame, so spectrum count
  // equals the file's frame count and we can map a frame-id range to an
  // expected spectrum count.

  // --- Explicit full range matches default ---
  BrukerTimsFile::Config cfg_explicit_full;
  cfg_explicit_full.export_mode = BrukerTimsFile::Config::FRAME;
  cfg_explicit_full.frame_id_min = 0;
  cfg_explicit_full.frame_id_max = std::numeric_limits<uint32_t>::max();
  MSExperiment exp_explicit;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_explicit, cfg_explicit_full);
  TEST_EQUAL(exp_explicit.size(), exp_full.size());

  // --- Sub-range loads strictly fewer spectra ---
  BrukerTimsFile::Config cfg_sub;
  cfg_sub.export_mode = BrukerTimsFile::Config::FRAME;
  cfg_sub.frame_id_min = 1;
  cfg_sub.frame_id_max = 3;  // first three frames only
  MSExperiment exp_sub;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_sub, cfg_sub);
  TEST_EQUAL(exp_sub.size(), 3);
  TEST_EQUAL(exp_sub.size() < exp_full.size(), true);

  // --- Single frame range: exactly one spectrum ---
  BrukerTimsFile::Config cfg_one;
  cfg_one.export_mode = BrukerTimsFile::Config::FRAME;
  cfg_one.frame_id_min = 1;
  cfg_one.frame_id_max = 1;
  MSExperiment exp_one;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_one, cfg_one);
  TEST_EQUAL(exp_one.size(), 1);

  // --- Range entirely above file max: zero spectra (warning emitted) ---
  BrukerTimsFile::Config cfg_above;
  cfg_above.export_mode = BrukerTimsFile::Config::FRAME;
  cfg_above.frame_id_min = 999999999u;
  cfg_above.frame_id_max = 999999999u;
  MSExperiment exp_above;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_above, cfg_above);
  TEST_EQUAL(exp_above.size(), 0);

  // --- Inverted range (min > max): zero spectra (warning emitted) ---
  BrukerTimsFile::Config cfg_inv;
  cfg_inv.export_mode = BrukerTimsFile::Config::FRAME;
  cfg_inv.frame_id_min = 10;
  cfg_inv.frame_id_max = 5;
  MSExperiment exp_inv;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_inv, cfg_inv);
  TEST_EQUAL(exp_inv.size(), 0);

  // --- DDA (SPECTRUM mode): range filters MS1 frames and precursor MS2 ---
  BrukerTimsFile::Config cfg_dda;
  MSExperiment exp_dda_full;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_dda_full, cfg_dda);

  BrukerTimsFile::Config cfg_dda_sub = cfg_dda;
  cfg_dda_sub.frame_id_min = 1;
  cfg_dda_sub.frame_id_max = 5;
  MSExperiment exp_dda_sub;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_dda_sub, cfg_dda_sub);
  TEST_EQUAL(exp_dda_sub.size() < exp_dda_full.size(), true);

#ifdef OPENTIMS_DIA_TEST_DATA
  // --- DIA: range filters MS1 frames and per-WindowGroup MS2 frames ---
  BrukerTimsFile::Config cfg_dia_full;
  MSExperiment exp_dia_full;
  f.load(OPENTIMS_DIA_TEST_DATA, exp_dia_full, cfg_dia_full);

  BrukerTimsFile::Config cfg_dia_sub;
  cfg_dia_sub.frame_id_min = 1;
  cfg_dia_sub.frame_id_max = 10;
  MSExperiment exp_dia_sub;
  f.load(OPENTIMS_DIA_TEST_DATA, exp_dia_sub, cfg_dia_sub);
  TEST_EQUAL(exp_dia_sub.size() < exp_dia_full.size(), true);

  // --- readDIAMetadata also honors the range (counts must match what
  //     loadDIAStreaming would actually emit; CachedSwathFileConsumer
  //     uses these counts to size its buffers). ---
  ExperimentalSettings settings_full;
  auto meta_full = f.readDIAMetadata(OPENTIMS_DIA_TEST_DATA, settings_full);

  ExperimentalSettings settings_sub;
  auto meta_sub = f.readDIAMetadata(OPENTIMS_DIA_TEST_DATA, settings_sub, cfg_dia_sub);
  TEST_EQUAL(meta_sub.nr_ms1_spectra <= meta_full.nr_ms1_spectra, true);
  TEST_EQUAL(meta_sub.nr_ms2_spectra.size(), meta_full.nr_ms2_spectra.size());
  // At least one window must have a smaller count after filtering
  bool any_smaller = false;
  for (Size i = 0; i < meta_sub.nr_ms2_spectra.size(); ++i)
  {
    if (meta_sub.nr_ms2_spectra[i] < meta_full.nr_ms2_spectra[i]) any_smaller = true;
    TEST_EQUAL(meta_sub.nr_ms2_spectra[i] <= meta_full.nr_ms2_spectra[i], true);
  }
  TEST_EQUAL(any_smaller, true);
#endif

  STATUS("DDA full=" << exp_full.size() << " sub[1..3]=" << exp_sub.size()
         << " single[1..1]=" << exp_one.size()
         << " | DDA SPECTRUM full=" << exp_dda_full.size()
         << " sub[1..5]=" << exp_dda_sub.size());
}
END_SECTION

START_SECTION(Bruker rt_min_sec/rt_max_sec range filter test)
{
  BrukerTimsFile f;

  // --- Baseline: full FRAME-mode load to discover the file's RT span. ---
  BrukerTimsFile::Config cfg_full;
  cfg_full.export_mode = BrukerTimsFile::Config::FRAME;
  MSExperiment exp_full;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_full, cfg_full);
  TEST_NOT_EQUAL(exp_full.size(), 0);
  // Compute true RT bounds without assuming order
  double rt_lo = exp_full[0].getRT();
  double rt_hi = rt_lo;
  for (const auto& s : exp_full)
  {
    double rt = s.getRT();
    if (rt < rt_lo) rt_lo = rt;
    if (rt > rt_hi) rt_hi = rt;
  }
  TEST_EQUAL(rt_lo <= rt_hi, true);

  // --- Sub-range: take the first half of the RT span ---
  const double rt_mid = rt_lo + 0.5 * (rt_hi - rt_lo);
  BrukerTimsFile::Config cfg_rt_half;
  cfg_rt_half.export_mode = BrukerTimsFile::Config::FRAME;
  cfg_rt_half.rt_min_sec = rt_lo;
  cfg_rt_half.rt_max_sec = rt_mid;
  MSExperiment exp_rt_half;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_rt_half, cfg_rt_half);
  TEST_NOT_EQUAL(exp_rt_half.size(), 0);
  TEST_EQUAL(exp_rt_half.size() < exp_full.size(), true);
  // All emitted spectra must have RT inside the requested window.
  for (const auto& s : exp_rt_half)
  {
    TEST_EQUAL(s.getRT() >= rt_lo - 1e-6, true);
    TEST_EQUAL(s.getRT() <= rt_mid + 1e-6, true);
  }

  // --- RT range that excludes all frames: empty experiment ---
  BrukerTimsFile::Config cfg_rt_none;
  cfg_rt_none.export_mode = BrukerTimsFile::Config::FRAME;
  cfg_rt_none.rt_min_sec = rt_hi + 1e6;  // far past the last frame
  cfg_rt_none.rt_max_sec = rt_hi + 2e6;
  MSExperiment exp_rt_none;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_rt_none, cfg_rt_none);
  TEST_EQUAL(exp_rt_none.size(), 0);

  // --- Inverted RT range: empty (with warning) ---
  BrukerTimsFile::Config cfg_rt_inv;
  cfg_rt_inv.export_mode = BrukerTimsFile::Config::FRAME;
  cfg_rt_inv.rt_min_sec = rt_hi;
  cfg_rt_inv.rt_max_sec = rt_lo;
  MSExperiment exp_rt_inv;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_rt_inv, cfg_rt_inv);
  TEST_EQUAL(exp_rt_inv.size(), 0);

  // --- Intersection of frame_id and rt ranges: the narrower wins ---
  BrukerTimsFile::Config cfg_both;
  cfg_both.export_mode = BrukerTimsFile::Config::FRAME;
  cfg_both.frame_id_min = 1;
  cfg_both.frame_id_max = 5;     // first 5 frames
  cfg_both.rt_min_sec = rt_lo;
  cfg_both.rt_max_sec = rt_hi;   // full RT (no extra constraint)
  MSExperiment exp_both;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_both, cfg_both);
  TEST_EQUAL(exp_both.size() <= 5, true);
  TEST_NOT_EQUAL(exp_both.size(), 0);

  STATUS("RT full=" << exp_full.size() << " (RT [" << rt_lo << ", " << rt_hi << "])"
         << " half[" << rt_lo << ", " << rt_mid << "]=" << exp_rt_half.size()
         << " intersection(frame[1..5] & rt_full)=" << exp_both.size());
}
END_SECTION

START_SECTION(DDA round-trip test: load .d -> write mzML -> reload -> verify)
{
  // Load from .d
  BrukerTimsFile f;
  MSExperiment orig;
  f.load(OPENTIMS_DDA_TEST_DATA, orig);

  // Write to temporary mzML — avoid NEW_TMP_FILE because the test
  // framework validates all registered .mzML files, and the IM data
  // array CV term MS:1003008 fails semantic validation (known issue).
  std::string tmp_mzml = SystemSettings::getTempDirectory() + "/" + File::getUniqueName() + "_dda_roundtrip.mzML";
  MzMLFile().store(tmp_mzml, orig);

  // Reload from mzML
  MSExperiment reloaded;
  MzMLFile().load(tmp_mzml, reloaded);
  File::remove(tmp_mzml);

  // Verify spectrum count matches
  TEST_EQUAL(orig.size(), reloaded.size());

  // Verify MS levels survive round-trip
  for (Size i = 0; i < std::min(orig.size(), reloaded.size()); ++i)
  {
    TEST_EQUAL(orig[i].getMSLevel(), reloaded[i].getMSLevel());
  }

  // Verify precursor m/z survives round-trip for MS2
  for (const auto& spec : reloaded)
  {
    if (spec.getMSLevel() == 2 && !spec.getPrecursors().empty())
    {
      TEST_NOT_EQUAL(spec.getPrecursors()[0].getMZ(), 0.0);
      break;
    }
  }

  // The start of the acquisition (with its time zone), the instrument model and its serial number survive as well
  TEST_EQUAL(reloaded.getMetaValue("mzml_start_time_stamp").toString(), "2021-05-10T10:10:44.193+01:00")
  TEST_EQUAL(reloaded.getInstrument().getName(), "Bruker Daltonics timsTOF series")
  TEST_EQUAL(reloaded.getInstrument().getMetaValue("instrument serial number").toString(), "1854399.00095")
}
END_SECTION

START_SECTION(DDA frame-level loading test)
{
  BrukerTimsFile f;
  BrukerTimsFile::Config cfg;
  cfg.export_mode = BrukerTimsFile::Config::FRAME;

  MSExperiment exp;
  f.load(OPENTIMS_DDA_TEST_DATA, exp, cfg);

  TEST_NOT_EQUAL(exp.size(), 0);

  // All spectra should have IM_PEAK IM data (even MS2 in frame mode)
  for (const auto& spec : exp)
  {
    if (!spec.empty())
    {
      TEST_EQUAL(spec.containsIMData(), true);
      // frameToSpectrum emits detector-centroided peaks; label as CENTROID.
      TEST_EQUAL(spec.getType(), SpectrumSettings::SpectrumType::CENTROID);
      break;
    }
  }
}
END_SECTION

START_SECTION(DDA MS1 centroiding test)
{
  BrukerTimsFile f;

  // Load without centroiding (baseline)
  MSExperiment exp_raw;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_raw);

  // Load with centroiding enabled
  BrukerTimsFile::Config cfg;
  cfg.ms1_centroid_mz_ppm = 5.0f;
  cfg.ms1_centroid_im_pct = 3.0f;
  MSExperiment exp_cent;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_cent, cfg);

  // Count MS1 and MS2 spectra and total MS1 peaks in both
  Size raw_ms1_peaks = 0, cent_ms1_peaks = 0;
  Size raw_ms1_count = 0, cent_ms1_count = 0;
  Size raw_ms2_count = 0, cent_ms2_count = 0;

  for (const auto& spec : exp_raw)
  {
    if (spec.getMSLevel() == 1) { ++raw_ms1_count; raw_ms1_peaks += spec.size(); }
    else { ++raw_ms2_count; }
  }
  for (const auto& spec : exp_cent)
  {
    if (spec.getMSLevel() == 1) { ++cent_ms1_count; cent_ms1_peaks += spec.size(); }
    else { ++cent_ms2_count; }
  }

  // MS1 frame count should be the same
  TEST_EQUAL(raw_ms1_count, cent_ms1_count);

  // MS2 count should be unaffected by centroiding
  TEST_EQUAL(raw_ms2_count, cent_ms2_count);

  // Centroided MS1 should have fewer total peaks
  TEST_EQUAL(cent_ms1_peaks < raw_ms1_peaks, true);

  // Centroided MS1 spectra should still have IM data, be marked CENTROID,
  // have IM array length == peak count, and be sorted by m/z
  for (const auto& spec : exp_cent)
  {
    if (spec.getMSLevel() == 1 && !spec.empty())
    {
      TEST_EQUAL(spec.containsIMData(), true);
      TEST_EQUAL(spec.getType(), SpectrumSettings::SpectrumType::CENTROID);

      // IM array length must match peak count
      const auto& fda = spec.getFloatDataArrays();
      TEST_EQUAL(fda.empty(), false);
      TEST_EQUAL(fda[0].size(), spec.size());

      // Peaks must be sorted by m/z (centroider sorts output)
      bool mz_sorted = true;
      for (Size j = 1; j < spec.size(); ++j)
      {
        if (spec[j].getMZ() < spec[j-1].getMZ()) { mz_sorted = false; break; }
      }
      TEST_EQUAL(mz_sorted, true);
      break;
    }
  }
}
END_SECTION

START_SECTION(DDA MS1 centroiding cap is exact (regression: issue #9230))
{
  // With ms1_centroid_max_peaks=N, no centroided MS1 spectrum should ever
  // exceed N peaks. Prior to the fix, the cap was off-by-one and emitted
  // N+1 peaks whenever it fired, producing defaultArrayLength="100001" in
  // the resulting mzML on real timsTOF runs.
  BrukerTimsFile f;
  BrukerTimsFile::Config cfg;
  cfg.ms1_centroid_mz_ppm = 5.0f;
  cfg.ms1_centroid_im_pct = 3.0f;
  cfg.ms1_centroid_max_peaks = 10; // small cap so it actually fires
  MSExperiment exp;
  f.load(OPENTIMS_DDA_TEST_DATA, exp, cfg);

  Size capped_count = 0;
  Size max_observed = 0;
  for (const auto& spec : exp)
  {
    if (spec.getMSLevel() != 1) continue;
    max_observed = std::max(max_observed, spec.size());
    if (spec.size() == static_cast<Size>(cfg.ms1_centroid_max_peaks)) ++capped_count;
    // IM array must stay aligned with peak count regardless of cap
    if (!spec.empty())
    {
      TEST_EQUAL(spec.getFloatDataArrays().empty(), false);
      TEST_EQUAL(spec.getFloatDataArrays()[0].size(), spec.size());
    }
  }

  // Hard invariant: never exceed the cap
  TEST_EQUAL(max_observed <= static_cast<Size>(cfg.ms1_centroid_max_peaks), true);
  // Sanity: cap should actually have fired on this fixture
  TEST_EQUAL(capped_count > 0, true);
}
END_SECTION

START_SECTION(DDA partial centroiding config test)
{
  // Setting only one tolerance should NOT enable centroiding
  BrukerTimsFile f;

  BrukerTimsFile::Config cfg_partial;
  cfg_partial.ms1_centroid_mz_ppm = 5.0f;  // set
  cfg_partial.ms1_centroid_im_pct = 0.0f;  // NOT set
  MSExperiment exp_partial;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_partial, cfg_partial);

  // Load without centroiding for comparison
  MSExperiment exp_raw;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_raw);

  // MS1 peak counts should be identical (centroiding was NOT applied)
  Size partial_ms1_peaks = 0, raw_ms1_peaks = 0;
  for (const auto& spec : exp_partial)
    if (spec.getMSLevel() == 1) partial_ms1_peaks += spec.size();
  for (const auto& spec : exp_raw)
    if (spec.getMSLevel() == 1) raw_ms1_peaks += spec.size();

  TEST_EQUAL(partial_ms1_peaks, raw_ms1_peaks);
}
END_SECTION

START_SECTION(DDA search engine IM annotation integration test)
{
  // Load real DDA-PASEF data
  BrukerTimsFile f;
  MSExperiment exp;
  f.load(OPENTIMS_DDA_TEST_DATA, exp);

  // Verify MS2 spectra have drift times (pre-condition for IM annotation)
  Size ms2_count = 0;
  Size ms2_with_im = 0;
  for (const auto& spec : exp)
  {
    if (spec.getMSLevel() == 2)
    {
      ++ms2_count;
      if (IMTypes::determineIMFormat(spec) == IMFormat::IM_SPECTRUM)
      {
        ++ms2_with_im;
      }
    }
  }
  TEST_TRUE(ms2_count > 0)
  TEST_EQUAL(ms2_with_im, ms2_count) // all MS2 spectra should have drift time

  // Run ProSEAlgorithm in-memory with the same FASTA and
  // parameters used by the TOPP-level DDA tests for SSE and FI.
  // The key test: any PSMs produced must have IM annotation.
  vector<FASTAFile::FASTAEntry> fasta_db;
  FASTAFile().load(OPENTIMS_TEST_FASTA, fasta_db);
  TEST_TRUE(fasta_db.size() > 0)

  // Typical timsTOF Pro DDA-PASEF search parameters
  ProSEAlgorithm algo;
  Param p = algo.getParameters();
  p.setValue("precursor:mass_tolerance_lower", 20.0);
  p.setValue("precursor:mass_tolerance_upper", 20.0);
  p.setValue("precursor:mass_tolerance_unit", "ppm");
  p.setValue("fragment:mass_tolerance", 20.0);
  p.setValue("fragment:mass_tolerance_unit", "ppm");
  p.setValue("enzyme", "Trypsin/P");
  p.setValue("peptide:missed_cleavages", 2);
  p.setValue("modifications:variable", std::vector<std::string>{"Oxidation (M)", "Acetyl (Protein N-term)"});
  algo.setParameters(p);

  vector<ProteinIdentification> prot_ids;
  PeptideIdentificationList pep_ids;
  auto ec = algo.search(exp, fasta_db, prot_ids, pep_ids);

  TEST_EQUAL(ec == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  TEST_EQUAL(prot_ids.size(), 1)

  // Verify IM annotation: every PSM must have IM meta value (all MS2 spectra have drift time)
  for (const auto& pid : pep_ids)
  {
    TEST_EQUAL(pid.metaValueExists(Constants::UserParam::IM), true)
    if (pid.metaValueExists(Constants::UserParam::IM))
    {
      double im_val = pid.getMetaValue(Constants::UserParam::IM);
      TEST_TRUE(im_val > 0.0) // 1/K0 values are positive
    }
  }

  // If we got any PSMs, verify IM unit on ProteinIdentification
  if (!pep_ids.empty())
  {
    TEST_EQUAL(prot_ids[0].metaValueExists(Constants::UserParam::IM), true)
    if (prot_ids[0].metaValueExists(Constants::UserParam::IM))
    {
      TEST_STRING_EQUAL(prot_ids[0].getMetaValue(Constants::UserParam::IM).toString(), "1/K0")
    }
  }
}
END_SECTION

START_SECTION(DDA MS1 aggregation with RT cap test)
{
  // Baseline: raw DDA MS1
  const MS1Summary raw = loadMS1Summary(OPENTIMS_DDA_TEST_DATA);

  // Aggregated: ms1_n_neighbors=1 uncapped
  BrukerTimsFile::Config cfg_uncapped;
  cfg_uncapped.ms1_n_neighbors = 1;
  cfg_uncapped.ms1_max_rt_distance_sec = 0.0;
  const MS1Summary uncapped = loadMS1Summary(OPENTIMS_DDA_TEST_DATA, cfg_uncapped);

  // Aggregated: tight 1.0s RT cap (may be inert if fixture MS1 cadence is tight)
  BrukerTimsFile::Config cfg_capped;
  cfg_capped.ms1_n_neighbors = 1;
  cfg_capped.ms1_max_rt_distance_sec = 1.0;
  const MS1Summary capped = loadMS1Summary(OPENTIMS_DDA_TEST_DATA, cfg_capped);

  const Size raw_n = raw.spectra, uncapped_n = uncapped.spectra, capped_n = capped.spectra;
  const double raw_i = raw.intensity, uncapped_i = uncapped.intensity, capped_i = capped.intensity;

  TEST_NOT_EQUAL(raw_n, 0);
  TEST_NOT_EQUAL(uncapped_n, 0);
  TEST_NOT_EQUAL(capped_n, 0);

  // Uncapped aggregation boosts intensity over raw
  TEST_EQUAL(uncapped_i > raw_i, true);

  // Capped aggregation ≤ uncapped (cap can only exclude neighbors, never add)
  TEST_EQUAL(capped_i <= uncapped_i, true);

  STATUS("DDA MS1 aggregation: raw intensity=" << raw_i
         << " uncapped=" << uncapped_i
         << " capped(1.0s)=" << capped_i
         << " cap_reduction=" << (1.0 - capped_i / uncapped_i));
}
END_SECTION

START_SECTION(DDA MS2 HillBased centroiding comparison)
{
  // DDA-MS2 hill: bypasses the TOF-domain pipeline (sort/group/smooth/
  // local-max in TOF space) and runs IM-axis hill detection on per-precursor
  // (m/z, intensity, IM) triples. Output schema is unchanged: scalar
  // drift_time, no per-peak IM array.
  using CA = BrukerTimsFile::Config::CentroidAlgo;

  BrukerTimsFile f;

  // Baseline: default DDA-MS2 (TOF-domain pipeline).
  BrukerTimsFile::Config cfg_default;
  MSExperiment exp_default;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_default, cfg_default);

  // HillBased DDA-MS2 with the DDA-PASEF recommended override
  // ms2_centroid_min_hill_length=1 (single-scan ions are common in DDA's
  // narrow precursor IM range; the default value of 2 is DIA-PASEF-tuned
  // and would drop ~93% of DDA peaks).
  BrukerTimsFile::Config cfg_hill;
  cfg_hill.ms2_centroid_algo            = CA::HILL_BASED;
  cfg_hill.ms2_centroid_mz_ppm          = 20.0f;
  cfg_hill.ms2_centroid_min_hill_length = 1;
  cfg_hill.centroid_valley_factor       = 1.3;
  MSExperiment exp_hill;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_hill, cfg_hill);

  // Spectrum count invariant.
  TEST_EQUAL(exp_default.size(), exp_hill.size());

  // Count MS2 peaks and verify schema invariants on the first non-empty MS2.
  Size n_ms2_default_peaks = 0, n_ms2_hill_peaks = 0;
  Size n_ms2_default = 0, n_ms2_hill = 0;
  bool checked_schema = false;
  for (Size i = 0; i < exp_default.size(); ++i)
  {
    const auto& d = exp_default[i];
    const auto& h = exp_hill[i];
    if (d.getMSLevel() == 2)
    {
      ++n_ms2_default;
      n_ms2_default_peaks += d.size();
    }
    if (h.getMSLevel() == 2)
    {
      ++n_ms2_hill;
      n_ms2_hill_peaks += h.size();

      if (!checked_schema && !h.empty())
      {
        // DDA-MS2 schema invariants (unchanged by hill centroiding):
        TEST_EQUAL(h.getType(), SpectrumSettings::SpectrumType::CENTROID);
        // Scalar drift time should be populated (intensity-weighted IM mean).
        TEST_EQUAL(h.getDriftTime() > 0.0, true);
        // No per-peak IM array on DDA-MS2 (in contrast to DIA-MS2).
        TEST_EQUAL(h.containsIMData(), false);
        // m/z sorted ascending.
        bool sorted = true;
        for (Size j = 1; j < h.size(); ++j)
          if (h[j].getMZ() < h[j-1].getMZ()) { sorted = false; break; }
        TEST_EQUAL(sorted, true);
        // Precursor metadata preserved.
        TEST_EQUAL(h.getPrecursors().empty(), false);
        checked_schema = true;
      }
    }
  }
  // With ms2_centroid_min_hill_length=1 default, hill keeps every input peak
  // → spectrum count matches default TOF-domain pipeline exactly.
  TEST_EQUAL(n_ms2_default, n_ms2_hill);
  TEST_EQUAL(n_ms2_hill > 0, true);
  TEST_EQUAL(n_ms2_hill_peaks > 0, true);
  TEST_EQUAL(checked_schema, true);

  // Hill MS2 peak count: structurally different algorithm (IM-axis trace
  // linking vs. TOF-axis local maxima), so the ratio can vary substantially.
  // Soft bounds allow either direction; primary check is "non-empty and
  // schema-correct" above.
  const double ms2_count_ratio = static_cast<double>(n_ms2_hill_peaks) /
                                 static_cast<double>(n_ms2_default_peaks);
  TEST_EQUAL(ms2_count_ratio > 0.05 && ms2_count_ratio < 20.0, true);

  STATUS("DDA MS2 default(TOF-domain)=" << n_ms2_default_peaks
         << " hill=" << n_ms2_hill_peaks
         << " ratio=" << ms2_count_ratio
         << " spectra default=" << n_ms2_default
         << " hill=" << n_ms2_hill
         << " kept_frac=" << (static_cast<double>(n_ms2_hill) / n_ms2_default));
}
END_SECTION

START_SECTION(DDA MS1 hill-vs-greedy centroiding comparison)
{
  // Hill-vs-greedy comparison on real .d data. Asserts cross-algorithm
  // relationships rather than pinned absolute numbers (those drift with
  // opentims/SDK updates). Skips the raw baseline to keep load count low —
  // raw-vs-greedy is already covered by the "DDA MS1 centroiding test"
  // section above.
  //
  // On TIMS detector-centroided data, hill linking with min_hill_length=1
  // is appropriate: greedy uses a fixed (mz_ppm, im_pct) box around each
  // apex, which over-fragments ions whose IM peak width exceeds im_pct
  // (typical FWHM ~3-5% in 1/K0). Hill chains across all IM scans of an
  // ion regardless of width, so hill output count is *lower* than greedy,
  // not higher. min_hill_length=1 keeps single-scan ions whose m/z chain
  // breaks (e.g., due to detector centroiding scatter scan-to-scan).
  using CA = BrukerTimsFile::Config::CentroidAlgo;

  BrukerTimsFile f;

  BrukerTimsFile::Config cfg_greedy;
  cfg_greedy.ms1_centroid_algo      = CA::GREEDY2D;
  cfg_greedy.ms1_centroid_mz_ppm    = 5.0f;
  cfg_greedy.ms1_centroid_im_pct    = 3.0f;
  cfg_greedy.ms1_centroid_max_peaks = 1000000;

  BrukerTimsFile::Config cfg_hill;
  cfg_hill.ms1_centroid_algo        = CA::HILL_BASED;
  cfg_hill.ms1_centroid_mz_ppm      = 5.0f;
  cfg_hill.centroid_valley_factor   = 1.3;
  // ms1_centroid_min_hill_length defaults to 1 (sparse TIMS-PASEF MS1).

  MSExperiment exp_greedy, exp_hill;
  f.load(OPENTIMS_DDA_TEST_DATA, exp_greedy, cfg_greedy);
  f.load(OPENTIMS_DDA_TEST_DATA, exp_hill,   cfg_hill);

  TEST_EQUAL(exp_greedy.size(), exp_hill.size());

  const auto s_greedy = collectStats(exp_greedy);
  const auto s_hill   = collectStats(exp_hill);

  // Spectrum-level invariants.
  TEST_EQUAL(s_greedy.n_ms1_spectra, s_hill.n_ms1_spectra);
  TEST_EQUAL(s_greedy.n_ms2_spectra, s_hill.n_ms2_spectra);
  // DDA-MS2 unchanged in this iteration.
  TEST_EQUAL(s_greedy.total_ms2_peaks, s_hill.total_ms2_peaks);

  TEST_EQUAL(s_hill.total_ms1_peaks > 0, true);

  // Hill output count expected lower than greedy on TIMS data because hill
  // re-groups what greedy fragments via its IM-box cut. Soft floor 0.05x
  // greedy guards against catastrophic loss while remaining tolerant of
  // wide ion-mobility peaks (where ratios of ~20:1 are typical).
  const double count_ratio =
      static_cast<double>(s_hill.total_ms1_peaks) /
      static_cast<double>(s_greedy.total_ms1_peaks);
  TEST_EQUAL(count_ratio > 0.05, true);
  TEST_EQUAL(count_ratio < 1.5, true);

  // Signal preservation: with min_hill_length=1, hill should retain the
  // bulk of greedy's summed intensity. Lower bound 0.7 is loose because
  // hill drops zero-mass-diff edge cases that greedy keeps; tighten in a
  // follow-up after we have a few CI runs of actual values to read.
  const double intensity_ratio =
      s_hill.total_ms1_intensity / s_greedy.total_ms1_intensity;
  TEST_EQUAL(intensity_ratio > 0.7, true);
  TEST_EQUAL(intensity_ratio < 1.3, true);

  // m/z-agreement spot check: hill-based apex peak's m/z must lie within
  // 2x the configured tolerance of the nearest Greedy2D centroid in the
  // same spectrum. Guards against gross m/z bias.
  bool ran_mz_check = false;
  for (Size i = 0; i < exp_hill.size() && !ran_mz_check; ++i)
  {
    if (exp_hill[i].getMSLevel() != 1 || exp_hill[i].empty()) continue;
    if (exp_greedy[i].empty()) continue;
    const auto& h = exp_hill[i];
    Size apex = 0;
    for (Size j = 1; j < h.size(); ++j)
      if (h[j].getIntensity() > h[apex].getIntensity()) apex = j;
    const double h_mz = h[apex].getMZ();
    double best_dppm = 1e9;
    for (Size j = 0; j < exp_greedy[i].size(); ++j)
    {
      const double dppm = std::abs(exp_greedy[i][j].getMZ() - h_mz) / h_mz * 1e6;
      if (dppm < best_dppm) best_dppm = dppm;
    }
    TEST_EQUAL(best_dppm < 2.0 * cfg_hill.ms1_centroid_mz_ppm, true);
    ran_mz_check = true;
  }
  TEST_EQUAL(ran_mz_check, true);

  STATUS("DDA MS1 greedy=" << s_greedy.total_ms1_peaks
         << " hill=" << s_hill.total_ms1_peaks
         << " count_ratio=" << count_ratio
         << " intensity_ratio=" << intensity_ratio);

  assertFirstMS1Centroided(exp_greedy);
  assertFirstMS1Centroided(exp_hill);
}
END_SECTION

START_SECTION([EXTRA] transform() delivers the spectra of load() (DDA fixture))
{
  // transform() is the only way to feed an IMSDataConsumer from a .d directory. With the same Config it has
  // to deliver what load() returns: the same number of spectra, in the same order, each one the same in
  // every member. testTransformAgainstLoad() holds the assertions and names the one member that differs
  // (the ranges of a spectrum); here are the configurations and what each of them covers.
  using Config = BrukerTimsFile::Config;
  using CA = Config::CentroidAlgo;
  const std::string path = OPENTIMS_DDA_TEST_DATA;

  // The sections read a part of the run, as every comparison loads it twice. The first two configurations
  // read the frames 1 to 300.
  Config many_frames;
  many_frames.frame_id_min = 1;
  many_frames.frame_id_max = 300;

  // --- The default configuration: the MS1 frames and one MS2 spectrum per precursor ---
  {
    const TransformParity r = testTransformAgainstLoad(path, many_frames);
    TEST_EQUAL(r.loaded.ms1 > 0, true)
    TEST_EQUAL(r.loaded.ms2 > 0, true)
    STATUS("DDA frames 1 to 300: " << r.loaded.spectra << " spectra (" << r.loaded.ms1 << " MS1, " << r.loaded.ms2
           << " MS2), " << r.loaded.peaks << " peaks, expected size " << r.expected_size)
  }

  // --- FRAME mode, MS2 frames only ---
  {
    Config cfg = many_frames;
    cfg.export_mode = Config::FRAME;
    cfg.load_ms1 = false;
    const TransformParity r = testTransformAgainstLoad(path, cfg);
    TEST_EQUAL(r.loaded.ms1, 0)
    TEST_EQUAL(r.loaded.ms2 > 0, true)
    // FRAME mode gives one spectrum per frame, also for a frame without peaks, so here the expected size
    // is exact whatever the data.
    TEST_EQUAL(r.expected_size, r.loaded.spectra)
    STATUS("DDA frames 1 to 300, MS2 frames: " << r.loaded.spectra << " spectra, " << r.loaded.without_peaks << " without peaks")
  }

  // The remaining configurations read the frames 1 to 30 (9 MS1 frames, 21 MS2 frames).
  Config first_frames;
  first_frames.frame_id_min = 1;
  first_frames.frame_id_max = 30;

  // --- FRAME mode, MS1 and MS2 frames ---
  {
    Config cfg = first_frames;
    cfg.export_mode = Config::FRAME;
    const TransformParity r = testTransformAgainstLoad(path, cfg);
    TEST_EQUAL(r.loaded.spectra, 30)
    TEST_EQUAL(r.loaded.ms1 > 0, true)
    TEST_EQUAL(r.loaded.ms2 > 0, true)
    TEST_EQUAL(r.expected_size, 30)
  }

  // --- DDA with a frame range: precursors with frames on both sides of its end give partial MS2 spectra ---
  const TransformParity raw = testTransformAgainstLoad(path, first_frames);
  TEST_EQUAL(raw.loaded.ms1 > 0, true)
  TEST_EQUAL(raw.loaded.ms2 > 0, true)
  TEST_EQUAL(raw.expected_size, raw.loaded.spectra)

  // --- Hill centroiding of MS1 and MS2 ---
  {
    Config cfg = first_frames;
    cfg.ms1_centroid_algo = CA::HILL_BASED;
    cfg.ms2_centroid_algo = CA::HILL_BASED;
    cfg.ms2_centroid_min_hill_length = 1;
    const TransformParity r = testTransformAgainstLoad(path, cfg);
    TEST_EQUAL(r.loaded.spectra, raw.loaded.spectra)
    TEST_EQUAL(r.loaded.peaks < raw.loaded.peaks, true) // centroiding took place
  }

  // --- Hill centroiding of MS2 with the default minimum hill length of 2 scans, which is tuned for DIA: many
  //     precursors keep no centroid and give no spectrum. The expected size, still the number of MS1 frames
  //     and precursors, is then larger than the number of spectra. ---
  {
    Config cfg = first_frames;
    cfg.ms2_centroid_algo = CA::HILL_BASED;
    const TransformParity r = testTransformAgainstLoad(path, cfg);
    TEST_EQUAL(r.loaded.ms1, raw.loaded.ms1)
    TEST_EQUAL(r.loaded.ms2 > 0, true)
    TEST_EQUAL(r.loaded.ms2 < raw.loaded.ms2, true)
    TEST_EQUAL(r.expected_size, raw.expected_size)
    TEST_EQUAL(r.expected_size > r.loaded.spectra, true)
  }

  // --- MS1 aggregation over neighbouring frames, followed by Greedy2D centroiding ---
  {
    Config cfg = first_frames;
    cfg.ms1_n_neighbors = 1;
    cfg.ms1_centroid_algo = CA::GREEDY2D;
    cfg.ms1_centroid_mz_ppm = 5.0f;
    cfg.ms1_centroid_im_pct = 3.0f;
    const TransformParity r = testTransformAgainstLoad(path, cfg);
    TEST_EQUAL(r.loaded.spectra, raw.loaded.spectra)
    TEST_EQUAL(r.loaded.peaks != raw.loaded.peaks, true) // aggregation and centroiding took place
  }

  // --- OLS recalibration of the linear m/z model. The MS1 frames are read with the calibration of the
  //     file and the MS2 spectra with the fitted one, so this is not read in order of retention time:
  //     transform() loads the frames completely before it hands the first spectrum over. ---
  {
    Config cfg = many_frames;
    cfg.calibrate = true;
    cfg.tims_calibration_strategy = Config::TimsCalibrationStrategy::LINEAR;
    const TransformParity r = testTransformAgainstLoad(path, cfg);
    TEST_EQUAL(r.loaded.ms1 > 0, true)
    TEST_EQUAL(r.loaded.ms2 > 0, true)
    // the recorded m/z calibration: load() applied the fit, transform() names the request
    TEST_STRING_EQUAL(r.loaded_mz_calibration,
                      "acquisition (linear, GlobalMetadata); MS2 spectra OLS-recalibrated from DDA precursors")
    TEST_STRING_EQUAL(r.given_mz_calibration,
                      "acquisition (linear, GlobalMetadata); OLS recalibration of the MS2 spectra from DDA precursors requested")
  }
}
END_SECTION

START_SECTION([EXTRA] DDA run: polarity and source file format; an incomplete or corrupt analysis.tdf_bin)
{
  using Config = BrukerTimsFile::Config;
  const std::string path = OPENTIMS_DDA_TEST_DATA;
  BrukerTimsFile f;
  Config first_frames;
  first_frames.frame_id_max = 60;

  // the run was acquired in positive mode (Frames.Polarity '+'): every spectrum says so, also in mzML
  MSExperiment exp;
  f.load(path, exp, first_frames);
  TEST_EQUAL(exp.size() > 0, true)
  Size positive = 0;
  for (const MSSpectrum& s : exp)
  {
    if (s.getInstrumentSettings().getPolarity() == IonSource::Polarity::POSITIVE) ++positive;
  }
  TEST_EQUAL(positive, exp.size())
  TEST_EQUAL(spectrumPointers(exp, 2).empty(), false) // the DDA MS2 spectra as well
  TEST_STRING_EQUAL(exp.getSourceFiles()[0].getFileType(), "Bruker TDF format")

  // copies of the run in which analysis.tdf_bin is linked where the file system allows
  TempDir tmp;
  const auto copy_run = [&](const std::string& name)
  {
    const std::string copy = tmp.getPath() + "/" + name;
    File::makeDir(copy);
    std::filesystem::copy_file(to_path(path + "/analysis.tdf"), to_path(copy + "/analysis.tdf"));
    std::filesystem::permissions(to_path(copy + "/analysis.tdf"), std::filesystem::perms::owner_write, std::filesystem::perm_options::add);
    return copy;
  };
  const auto link_bin = [&](const std::string& copy)
  {
    std::error_code ec;
    std::filesystem::create_hard_link(to_path(path + "/analysis.tdf_bin"), to_path(copy + "/analysis.tdf_bin"), ec);
    if (ec) std::filesystem::copy_file(to_path(path + "/analysis.tdf_bin"), to_path(copy + "/analysis.tdf_bin"));
  };

  // only the first MiB of analysis.tdf_bin, as after an interrupted copy: reported, not read past the end of the file
  // (which crashed the reader)
  {
    const std::string copy = copy_run("incomplete.d");
    {
      std::ifstream in((path + "/analysis.tdf_bin").c_str(), std::ios::binary);
      std::ofstream out((copy + "/analysis.tdf_bin").c_str(), std::ios::binary);
      std::vector<char> buffer(1 << 20);
      in.read(buffer.data(), buffer.size());
      out.write(buffer.data(), in.gcount());
    }
    const std::string expected = "analysis.tdf_bin is incomplete: it has 1048576 bytes";
    TEST_EQUAL(hasText(parseErrorOf([&] { f.load(copy, exp, first_frames); }), expected), true)
    TEST_EQUAL(hasText(parseErrorOf([&] { MSDataStoringConsumer consumer; f.transform(copy, &consumer, first_frames); }), expected), true)
  }

  // frames whose data opentims cannot decompress (here: NumScans too small for the data of the frame): a ParseError,
  // not the std::runtime_error of opentims
  {
    const std::string copy = copy_run("corrupt.d");
    link_bin(copy);
    SqliteConnector(copy + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE)
      .executeStatement("UPDATE Frames SET NumScans = 0 WHERE Id = 1;");
    TEST_EQUAL(hasText(parseErrorOf([&] { f.load(copy, exp, first_frames); }), "Cannot read the Bruker TDF data"), true)
    Config frame_mode = first_frames;
    frame_mode.export_mode = Config::FRAME;
    TEST_EQUAL(hasText(parseErrorOf([&] { f.load(copy, exp, frame_mode); }), "Cannot read the Bruker TDF data"), true)
  }
}
END_SECTION

#endif // OPENTIMS_DDA_TEST_DATA

#ifdef OPENTIMS_DIA_TEST_DATA

START_SECTION(DIA loading integration test)
{
  BrukerTimsFile f;
  MSExperiment exp;
  f.load(OPENTIMS_DIA_TEST_DATA, exp);

  TEST_NOT_EQUAL(exp.size(), 0);

  // Check MS2 spectra have per-peak IM (IM_PEAK) and isolation windows
  for (const auto& spec : exp)
  {
    if (spec.getMSLevel() == 2 && !spec.empty())
    {
      TEST_EQUAL(spec.containsIMData(), true);
      TEST_NOT_EQUAL(spec.getPrecursors().size(), 0);
      // TDF MS2 peaks are detector-centroided; must be labelled CENTROID.
      TEST_EQUAL(spec.getType(), SpectrumSettings::SpectrumType::CENTROID);
      break;
    }
  }
}
END_SECTION

START_SECTION(DIA round-trip test: load .d -> write mzML -> reload -> verify)
{
  // Load from .d
  BrukerTimsFile f;
  MSExperiment orig;
  f.load(OPENTIMS_DIA_TEST_DATA, orig);

  // Write to temporary mzML — avoid NEW_TMP_FILE (see DDA round-trip comment)
  std::string tmp_mzml = SystemSettings::getTempDirectory() + "/" + File::getUniqueName() + "_dia_roundtrip.mzML";
  MzMLFile().store(tmp_mzml, orig);

  // Reload from mzML
  MSExperiment reloaded;
  MzMLFile().load(tmp_mzml, reloaded);
  File::remove(tmp_mzml);

  // Verify spectrum count matches
  TEST_EQUAL(orig.size(), reloaded.size());

  // Verify MS2 spectra retain IM data arrays after round-trip
  for (const auto& spec : reloaded)
  {
    if (spec.getMSLevel() == 2 && !spec.empty())
    {
      TEST_EQUAL(spec.containsIMData(), true);
      break;
    }
  }
}
END_SECTION

START_SECTION(DIA MS1 centroiding test)
{
  BrukerTimsFile f;

  // Load without centroiding
  MSExperiment exp_raw;
  f.load(OPENTIMS_DIA_TEST_DATA, exp_raw);

  // Load with centroiding
  BrukerTimsFile::Config cfg;
  cfg.ms1_centroid_mz_ppm = 5.0f;
  cfg.ms1_centroid_im_pct = 3.0f;
  MSExperiment exp_cent;
  f.load(OPENTIMS_DIA_TEST_DATA, exp_cent, cfg);

  // Count MS1 peaks
  Size raw_ms1_peaks = 0, cent_ms1_peaks = 0;
  for (const auto& spec : exp_raw)
    if (spec.getMSLevel() == 1) raw_ms1_peaks += spec.size();
  for (const auto& spec : exp_cent)
    if (spec.getMSLevel() == 1) cent_ms1_peaks += spec.size();

  // Centroided should have fewer peaks
  TEST_EQUAL(cent_ms1_peaks < raw_ms1_peaks, true);
}
END_SECTION

START_SECTION(DIA MS2 aggregation test)
{
  BrukerTimsFile f;

  // Load without aggregation (baseline). The default dia_ms2_n_neighbors is
  // 2 (DIA-PASEF-tuned); for this test we explicitly override to 0 to get
  // the truly raw per-frame export.
  BrukerTimsFile::Config cfg_raw;
  cfg_raw.dia_ms2_n_neighbors = 0;
  MSExperiment exp_raw;
  f.load(OPENTIMS_DIA_TEST_DATA, exp_raw, cfg_raw);

  // Load with aggregation (n_neighbors=1 → 3-frame sum)
  BrukerTimsFile::Config cfg;
  cfg.dia_ms2_n_neighbors = 1;
  cfg.dia_ms2_min_support = 1;
  MSExperiment exp_agg;
  f.load(OPENTIMS_DIA_TEST_DATA, exp_agg, cfg);

  // Count MS2 spectra, total MS2 peaks, and cumulative MS2 intensity in both.
  //
  // FrameAggregator (BrukerTimsFile.cpp) is a two-stage operation on a
  // sparse 2D grid keyed by (mz_bin, scan_id) — NOT (mz_bin, scan_id, frame_id):
  //
  //   1. SUM stage: for each (center_frame_i, window) position, accumulate
  //      peaks from 2*n_neighbors+1 = 3 adjacent frames into grid cells. Each
  //      cell's intensity_sum is the SUM of all contributing frames' peak
  //      intensities at that (mz_bin, scan_id). Each raw frame's peaks get
  //      added to 3 different aggregator grids (one as center, two as
  //      neighbors), so the TOTAL intensity across all aggregated positions
  //      is ~3x the raw total (verified empirically with min_support=0:
  //      8469 raw spectra, 50.1M peaks, 6.00e9 intensity ->
  //      8469 agg spectra, 141.2M peaks, 1.80e10 intensity = 2.998x raw).
  //
  //   2. DENOISE stage: with min_support=1, each cell is dropped unless at
  //      least ONE of its 8 spatial neighbors in the (mz_bin, scan_id) 3x3
  //      grid is also occupied. This is a 2D convolution-style filter that
  //      removes isolated cells — typically noise peaks that lack a compact
  //      cluster shape in (m/z, IM) space. Empirically, this drops ~64% of
  //      peaks and ~57% of intensity (141.2M -> 50.6M peaks, 1.80e10 ->
  //      7.71e9 intensity). Surviving peaks have ~1.20x the average
  //      intensity of the pre-denoise pool, confirming denoising
  //      preferentially keeps high-SNR signal.
  //
  // Net effect (n_neighbors=1, min_support=1): peak COUNT stays roughly equal
  // to raw (+1% from transient edge peaks that just pass the neighbor check);
  // total intensity is ~1.28x raw. The sparsity reduction for picking comes
  // from the DENOISED output: each surviving cell is both part of a compact
  // 2D cluster AND has its intensity boosted by the 3-frame sum. Downstream
  // 2D Gaussian smoothing in finalizeCentroided() operates on this
  // clustered-and-boosted grid, giving much better centroid fits than raw.
  Size raw_ms2_count = 0, agg_ms2_count = 0;
  Size raw_ms2_peaks = 0, agg_ms2_peaks = 0;
  double raw_ms2_intensity = 0.0, agg_ms2_intensity = 0.0;
  for (const auto& spec : exp_raw)
  {
    if (spec.getMSLevel() == 2)
    {
      ++raw_ms2_count;
      raw_ms2_peaks += spec.size();
      for (const auto& p : spec) raw_ms2_intensity += p.getIntensity();
    }
  }
  for (const auto& spec : exp_agg)
  {
    if (spec.getMSLevel() == 2)
    {
      ++agg_ms2_count;
      agg_ms2_peaks += spec.size();
      for (const auto& p : spec) agg_ms2_intensity += p.getIntensity();
    }
  }

  // Both should have MS2 spectra.
  TEST_NOT_EQUAL(raw_ms2_count, 0);
  TEST_NOT_EQUAL(agg_ms2_count, 0);

  // Spectrum count: both paths iterate per-WindowGroup, but aggregation drops
  // a small number of boundary positions at the LC run edges where the
  // n_neighbors window cannot be satisfied. Allow up to 2% loss.
  TEST_EQUAL(agg_ms2_count <= raw_ms2_count, true);
  TEST_EQUAL(agg_ms2_count >= raw_ms2_count * 98 / 100, true);

  // Peak count is nearly unchanged (see big comment above). Allow ±10% for
  // transient edge peaks (cells populated by only some of the neighbor frames).
  TEST_EQUAL(agg_ms2_peaks >= raw_ms2_peaks * 90 / 100, true);
  TEST_EQUAL(agg_ms2_peaks <= raw_ms2_peaks * 110 / 100, true);

  // Cumulative intensity: aggregation sums contributions from neighbor frames
  // into shared (mz_bin, scan_id) cells. The effective intensity multiplier
  // is NOT the naive 2*n_neighbors+1 = 3 — it depends on how many cells are
  // shared across neighbor frames, which is a data-dependent property (profile
  // mode sampling + m/z binning + integer IM scan quantization + stable vs
  // transient ion populations). For this fixture with n_neighbors=1 we observe
  // ratio ≈ 1.28, reflecting that only a subset of cells are populated across
  // all 3 neighbor frames.
  //
  // The bounds below are a regression guard: [1.15, 1.45] catches
  //   - no intensity boost at all (ratio == 1, aggregation broken)
  //   - runaway intensity (ratio > 1.5, e.g. double-counting)
  // while tolerating minor fixture variation.
  TEST_EQUAL(raw_ms2_intensity > 0.0, true); // guard division below
  const double intensity_ratio = agg_ms2_intensity / raw_ms2_intensity;
  TEST_EQUAL(intensity_ratio >= 1.15, true);
  TEST_EQUAL(intensity_ratio <= 1.45, true);

  // Aggregated spectra should have per-peak IM data.
  for (const auto& spec : exp_agg)
  {
    if (spec.getMSLevel() == 2 && !spec.empty())
    {
      TEST_EQUAL(spec.containsIMData(), true);
      TEST_EQUAL(spec.getIMPeakType() == IMPeakType::IM_PROFILE, true);
      TEST_NOT_EQUAL(spec.getPrecursors().size(), 0);
      break;
    }
  }

  STATUS("DIA aggregation: raw MS2 spectra=" << raw_ms2_count
         << " peaks=" << raw_ms2_peaks
         << " intensity=" << raw_ms2_intensity
         << " | aggregated MS2 spectra=" << agg_ms2_count
         << " peaks=" << agg_ms2_peaks
         << " intensity=" << agg_ms2_intensity
         << " | intensity_ratio=" << intensity_ratio);
}
END_SECTION

START_SECTION(DIA MS2 centroiding test)
{
  BrukerTimsFile f;

  // Load with aggregation + centroiding
  BrukerTimsFile::Config cfg;
  cfg.dia_ms2_n_neighbors = 1;
  cfg.dia_ms2_min_support = 1;
  cfg.dia_ms2_centroid = true;
  MSExperiment exp_cent;
  f.load(OPENTIMS_DIA_TEST_DATA, exp_cent, cfg);

  // Count MS2 spectra
  Size cent_ms2_count = 0;
  Size cent_ms2_peaks = 0;
  for (const auto& spec : exp_cent)
  {
    if (spec.getMSLevel() == 2)
    {
      ++cent_ms2_count;
      cent_ms2_peaks += spec.size();
    }
  }

  TEST_NOT_EQUAL(cent_ms2_count, 0);

  // Centroided spectra should have IM_CENTROIDED type and per-peak IM data
  for (const auto& spec : exp_cent)
  {
    if (spec.getMSLevel() == 2 && !spec.empty())
    {
      TEST_EQUAL(spec.containsIMData(), true);
      TEST_EQUAL(spec.getIMPeakType() == IMPeakType::IM_CENTROIDED, true);
      TEST_NOT_EQUAL(spec.getPrecursors().size(), 0);
      break;
    }
  }

  STATUS("DIA centroiding: MS2 spectra=" << cent_ms2_count
         << " peaks=" << cent_ms2_peaks);
}
END_SECTION

START_SECTION(DIA MS2 centroiding without denoising (min_support=0))
{
  // Regression guard for the "centroid without noise filter" path exposed via
  // Config::dia_ms2_min_support = 0. With min_support=0 the 3x3 neighbor filter
  // in FrameAggregator::finalize{,Centroided} is a no-op (`neighbors < 0` is
  // always false), so every populated grid cell survives the denoise step.
  // Under centroiding that means more local maxima → strictly more output peaks
  // than the denoised (min_support=1) path, because denoising preferentially
  // removes isolated cells that would otherwise become their own centroid.
  BrukerTimsFile f;

  BrukerTimsFile::Config cfg_denoise;
  cfg_denoise.dia_ms2_n_neighbors = 1;
  cfg_denoise.dia_ms2_min_support = 1;
  cfg_denoise.dia_ms2_centroid = true;
  MSExperiment exp_denoise;
  f.load(OPENTIMS_DIA_TEST_DATA, exp_denoise, cfg_denoise);

  BrukerTimsFile::Config cfg_no_denoise;
  cfg_no_denoise.dia_ms2_n_neighbors = 1;
  cfg_no_denoise.dia_ms2_min_support = 0;
  cfg_no_denoise.dia_ms2_centroid = true;
  MSExperiment exp_no_denoise;
  f.load(OPENTIMS_DIA_TEST_DATA, exp_no_denoise, cfg_no_denoise);

  Size denoise_peaks = 0, no_denoise_peaks = 0;
  Size denoise_spectra = 0, no_denoise_spectra = 0;
  for (const auto& spec : exp_denoise)
    if (spec.getMSLevel() == 2) { ++denoise_spectra; denoise_peaks += spec.size(); }
  for (const auto& spec : exp_no_denoise)
    if (spec.getMSLevel() == 2) { ++no_denoise_spectra; no_denoise_peaks += spec.size(); }

  // Without denoising, a few spectra that would become empty after denoising
  // (and are dropped by the `if (peaks.empty()) continue;` guard in the
  // BrukerTimsFile loader) are now retained. Count is >= denoised count.
  TEST_EQUAL(no_denoise_spectra >= denoise_spectra, true);

  // Without denoising the centroided output contains strictly more peaks:
  // every populated grid cell becomes a centroid candidate instead of being
  // dropped when isolated.
  TEST_NOT_EQUAL(no_denoise_peaks, 0);
  TEST_EQUAL(no_denoise_peaks > denoise_peaks, true);

  // Output is still centroided in the IM dimension.
  for (const auto& spec : exp_no_denoise)
  {
    if (spec.getMSLevel() == 2 && !spec.empty())
    {
      TEST_EQUAL(spec.containsIMData(), true);
      TEST_EQUAL(spec.getIMPeakType() == IMPeakType::IM_CENTROIDED, true);
      TEST_NOT_EQUAL(spec.getPrecursors().size(), 0);
      break;
    }
  }

  STATUS("DIA centroiding (no denoise): MS2 peaks=" << no_denoise_peaks
         << " vs denoised=" << denoise_peaks
         << " ratio=" << (static_cast<double>(no_denoise_peaks) / denoise_peaks));
}
END_SECTION

START_SECTION(DIA MS1 default config regression test)
{
  // Regression guard: with all new MS1 aggregation knobs at their defaults
  // (ms1_n_neighbors=0, ms1_min_support=0, ms1_max_rt_distance_sec=0.0),
  // the DIA MS1 output must be byte-identical to the pre-PR load. This
  // section fails if a future change accidentally enables aggregation
  // by default.
  BrukerTimsFile f;

  BrukerTimsFile::Config cfg_default;  // all defaults
  MSExperiment exp_default;
  f.load(OPENTIMS_DIA_TEST_DATA, exp_default, cfg_default);

  // Snapshot: count MS1 spectra, total MS1 peaks, total MS1 intensity
  Size ms1_spectra = 0, ms1_peaks = 0;
  double ms1_intensity = 0.0;
  for (const auto& spec : exp_default)
  {
    if (spec.getMSLevel() == 1)
    {
      ++ms1_spectra;
      ms1_peaks += spec.size();
      for (const auto& p : spec) ms1_intensity += p.getIntensity();
    }
  }

  TEST_NOT_EQUAL(ms1_spectra, 0);
  TEST_NOT_EQUAL(ms1_peaks, 0);

  STATUS("DIA MS1 default-config snapshot: spectra=" << ms1_spectra
         << " peaks=" << ms1_peaks
         << " intensity=" << ms1_intensity);

  // Independently reproduce with ms1_n_neighbors=0 explicitly — assert
  // the numbers match exactly, proving the knob at 0 is inert.
  BrukerTimsFile::Config cfg_explicit_off;
  cfg_explicit_off.ms1_n_neighbors = 0;
  cfg_explicit_off.ms1_min_support = 0;
  cfg_explicit_off.ms1_max_rt_distance_sec = 0.0;
  MSExperiment exp_explicit_off;
  f.load(OPENTIMS_DIA_TEST_DATA, exp_explicit_off, cfg_explicit_off);

  Size ms1_spectra_b = 0, ms1_peaks_b = 0;
  double ms1_intensity_b = 0.0;
  for (const auto& spec : exp_explicit_off)
  {
    if (spec.getMSLevel() == 1)
    {
      ++ms1_spectra_b;
      ms1_peaks_b += spec.size();
      for (const auto& p : spec) ms1_intensity_b += p.getIntensity();
    }
  }

  TEST_EQUAL(ms1_spectra_b, ms1_spectra);
  TEST_EQUAL(ms1_peaks_b, ms1_peaks);
  TEST_REAL_SIMILAR(ms1_intensity_b, ms1_intensity);
}
END_SECTION

START_SECTION(DIA MS1 aggregation test)
{
  // RED test for MS1 frame aggregation. With ms1_n_neighbors=1 we expect
  // ~same spectrum count as raw (edge-truncation aside), boosted intensity,
  // and IM_PROFILE output with per-peak IM.
  BrukerTimsFile f;

  MSExperiment exp_raw;
  f.load(OPENTIMS_DIA_TEST_DATA, exp_raw);

  BrukerTimsFile::Config cfg;
  cfg.ms1_n_neighbors = 1;
  MSExperiment exp_agg;
  f.load(OPENTIMS_DIA_TEST_DATA, exp_agg, cfg);

  Size raw_ms1_spectra = 0, raw_ms1_peaks = 0;
  double raw_ms1_intensity = 0.0;
  for (const auto& spec : exp_raw)
  {
    if (spec.getMSLevel() == 1)
    {
      ++raw_ms1_spectra;
      raw_ms1_peaks += spec.size();
      for (const auto& p : spec) raw_ms1_intensity += p.getIntensity();
    }
  }

  Size agg_ms1_spectra = 0, agg_ms1_peaks = 0;
  double agg_ms1_intensity = 0.0;
  for (const auto& spec : exp_agg)
  {
    if (spec.getMSLevel() == 1)
    {
      ++agg_ms1_spectra;
      agg_ms1_peaks += spec.size();
      for (const auto& p : spec) agg_ms1_intensity += p.getIntensity();
    }
  }

  TEST_NOT_EQUAL(raw_ms1_spectra, 0);
  TEST_NOT_EQUAL(agg_ms1_spectra, 0);

  // Spectrum count: aggregated MS1 path emits exactly one spectrum per center
  // frame (empty spectra emitted when all peaks filter out — see the empty-
  // spectrum contract in loadAggregatedMS1Spectrum). Unlike the MS2 path,
  // this is a hard equality: MS1 never drops spectra.
  TEST_EQUAL(agg_ms1_spectra, raw_ms1_spectra);

  // Intensity boost: aggregation sums intensity across 2*N+1 = 3 frames.
  // MS1 fixture shows ratio ≈ 2.99 (empirical) — much higher than MS2's ≈1.28
  // because MS1 ion populations are more stable across adjacent frames: peaks
  // at the same nominal (mz_bin, scan_id) from different frames tend to land
  // in different cells (scan_id jitter, m/z jitter beyond 0.01 Da), so the
  // aggregator rarely merges them — closer to the naive 3x sum than MS2.
  // Bounds reflect this: accept anywhere in [2.5, 3.1] as valid aggregation.
  TEST_EQUAL(raw_ms1_intensity > 0.0, true);
  const double intensity_ratio = agg_ms1_intensity / raw_ms1_intensity;
  TEST_EQUAL(intensity_ratio >= 2.5, true);
  TEST_EQUAL(intensity_ratio <= 3.1, true);

  // Output must carry per-peak IM with IM_PROFILE type
  for (const auto& spec : exp_agg)
  {
    if (spec.getMSLevel() == 1 && !spec.empty())
    {
      TEST_EQUAL(spec.containsIMData(), true);
      TEST_EQUAL(spec.getIMPeakType() == IMPeakType::IM_PROFILE, true);
      // MS1 spectra must NOT carry precursors (unlike MS2).
      TEST_EQUAL(spec.getPrecursors().empty(), true);
      break;
    }
  }

  STATUS("DIA MS1 aggregation: raw spectra=" << raw_ms1_spectra
         << " peaks=" << raw_ms1_peaks
         << " intensity=" << raw_ms1_intensity
         << " | aggregated spectra=" << agg_ms1_spectra
         << " peaks=" << agg_ms1_peaks
         << " intensity=" << agg_ms1_intensity
         << " | ratio=" << intensity_ratio);
}
END_SECTION

START_SECTION(DIA MS1 aggregation with centroiding test)
{
  BrukerTimsFile f;

  // Aggregated, no centroiding (baseline)
  BrukerTimsFile::Config cfg_profile;
  cfg_profile.ms1_n_neighbors = 1;
  MSExperiment exp_profile;
  f.load(OPENTIMS_DIA_TEST_DATA, exp_profile, cfg_profile);

  // Aggregated + within-frame centroiding
  BrukerTimsFile::Config cfg_centroid;
  cfg_centroid.ms1_n_neighbors = 1;
  cfg_centroid.ms1_centroid_mz_ppm = 5.0f;
  cfg_centroid.ms1_centroid_im_pct = 3.0f;
  MSExperiment exp_centroid;
  f.load(OPENTIMS_DIA_TEST_DATA, exp_centroid, cfg_centroid);

  auto count_ms1 = [](const MSExperiment& e, Size& n_spectra, Size& n_peaks, double& total_intensity)
  {
    n_spectra = 0; n_peaks = 0; total_intensity = 0.0;
    for (const auto& s : e)
      if (s.getMSLevel() == 1)
      {
        ++n_spectra;
        n_peaks += s.size();
        for (const auto& p : s) total_intensity += p.getIntensity();
      }
  };

  Size profile_n, profile_p, centroid_n, centroid_p;
  double profile_i, centroid_i;
  count_ms1(exp_profile, profile_n, profile_p, profile_i);
  count_ms1(exp_centroid, centroid_n, centroid_p, centroid_i);

  TEST_NOT_EQUAL(centroid_n, 0);

  // Same spectrum count (centroiding doesn't drop spectra)
  TEST_EQUAL(centroid_n, profile_n);

  // Centroiding collapses IM-adjacent peaks → fewer peaks than profile.
  TEST_EQUAL(centroid_p < profile_p, true);

  // Intensity conservation: with the default ms1_centroid_max_peaks=100000
  // the cap rarely fires on typical aggregated MS1 surveys (top 100k peaks
  // out of ~600k carry >80% of total intensity). Allow [0.5, 1.0] to cover
  // dense fixtures where a noticeable long-tail still gets dropped.
  const double ratio = centroid_i / profile_i;
  TEST_EQUAL(ratio > 0.5, true);
  TEST_EQUAL(ratio <= 1.0, true);

  // Output shape
  for (const auto& spec : exp_centroid)
  {
    if (spec.getMSLevel() == 1 && !spec.empty())
    {
      TEST_EQUAL(spec.containsIMData(), true);
      TEST_EQUAL(spec.getIMPeakType() == IMPeakType::IM_CENTROIDED, true);
      TEST_EQUAL(spec.getType() == SpectrumSettings::SpectrumType::CENTROID, true);
      TEST_EQUAL(spec.getPrecursors().empty(), true);
      break;
    }
  }

  STATUS("DIA MS1 aggregation+centroid: profile peaks=" << profile_p
         << " centroid peaks=" << centroid_p
         << " ratio=" << (static_cast<double>(centroid_p) / profile_p)
         << " intensity_ratio=" << ratio);
}
END_SECTION

START_SECTION(DIA MS1 aggregation min_support test)
{
  // No denoise (baseline from DIA MS1 aggregation test: intensity ratio ≈ 3.0)
  BrukerTimsFile::Config cfg_no_denoise;
  cfg_no_denoise.ms1_n_neighbors = 1;
  cfg_no_denoise.ms1_min_support = 0;
  const MS1Summary no_denoise = loadMS1Summary(OPENTIMS_DIA_TEST_DATA, cfg_no_denoise);

  // With denoise
  BrukerTimsFile::Config cfg_denoise;
  cfg_denoise.ms1_n_neighbors = 1;
  cfg_denoise.ms1_min_support = 1;
  const MS1Summary denoise = loadMS1Summary(OPENTIMS_DIA_TEST_DATA, cfg_denoise);

  const Size no_denoise_peaks = no_denoise.peaks, denoise_peaks = denoise.peaks;
  const double denoise_intensity = denoise.intensity;

  TEST_NOT_EQUAL(no_denoise_peaks, 0);
  TEST_NOT_EQUAL(denoise_peaks, 0);

  // Denoise drops peaks. Conservative lower bound: ≥10% drop; MS1 surveys
  // often have many low-intensity isolated cells that the 3x3 filter culls.
  TEST_EQUAL(denoise_peaks < no_denoise_peaks, true);
  const double drop_frac = 1.0 - static_cast<double>(denoise_peaks) / no_denoise_peaks;
  TEST_EQUAL(drop_frac >= 0.10, true);

  // Intensity boost still present after denoise (signal peaks survive).
  const double raw_intensity = loadMS1Summary(OPENTIMS_DIA_TEST_DATA).intensity;
  TEST_EQUAL(denoise_intensity > raw_intensity, true);

  STATUS("DIA MS1 min_support: no_denoise_peaks=" << no_denoise_peaks
         << " denoise_peaks=" << denoise_peaks
         << " drop_frac=" << drop_frac
         << " denoise_intensity/raw=" << (denoise_intensity / raw_intensity));
}
END_SECTION

START_SECTION(DIA MS1 RT cap test)
{
  // Uncapped reference: ms1_n_neighbors=2 gives a wider window for the cap
  // to bite into.
  BrukerTimsFile::Config cfg_uncapped;
  cfg_uncapped.ms1_n_neighbors = 2;
  cfg_uncapped.ms1_max_rt_distance_sec = 0.0;
  const MS1Summary uncapped = loadMS1Summary(OPENTIMS_DIA_TEST_DATA, cfg_uncapped);

  // Tight cap: 0.5s (DIA MS1 cadence ~1.5s, so N=2 reaches ~3s total span;
  // the 0.5s cap should truncate aggressively).
  BrukerTimsFile::Config cfg_capped;
  cfg_capped.ms1_n_neighbors = 2;
  cfg_capped.ms1_max_rt_distance_sec = 0.5;
  const MS1Summary capped = loadMS1Summary(OPENTIMS_DIA_TEST_DATA, cfg_capped);

  const double uncapped_i = uncapped.intensity;
  const double capped_i = capped.intensity;

  TEST_EQUAL(uncapped_i > 0.0, true);
  TEST_EQUAL(capped_i > 0.0, true);
  TEST_EQUAL(capped_i < uncapped_i, true);

  // Cadence invariant: RT cap must never drop a center frame. Both runs emit
  // exactly one MS1 spectrum per raw MS1 frame regardless of the cap.
  const Size raw_ms1 = loadMS1Summary(OPENTIMS_DIA_TEST_DATA).spectra;
  TEST_EQUAL(uncapped.spectra, raw_ms1);
  TEST_EQUAL(capped.spectra, raw_ms1);

  STATUS("DIA MS1 RT cap: uncapped=" << uncapped_i
         << " capped(0.5s, N=2)=" << capped_i
         << " reduction=" << (1.0 - capped_i / uncapped_i));
}
END_SECTION

START_SECTION(FRAME mode ignores ms1_n_neighbors test)
{
  BrukerTimsFile f;

  // Reference: raw FRAME export with defaults
  BrukerTimsFile::Config cfg_ref;
  cfg_ref.export_mode = BrukerTimsFile::Config::FRAME;
  MSExperiment exp_ref;
  f.load(OPENTIMS_DIA_TEST_DATA, exp_ref, cfg_ref);

  // Same load but with aggregation knob set — must be ignored
  BrukerTimsFile::Config cfg_agg;
  cfg_agg.export_mode = BrukerTimsFile::Config::FRAME;
  cfg_agg.ms1_n_neighbors = 1;
  MSExperiment exp_agg;
  f.load(OPENTIMS_DIA_TEST_DATA, exp_agg, cfg_agg);

  Size ref_ms1 = 0, agg_ms1 = 0;
  Size ref_peaks = 0, agg_peaks = 0;
  double ref_intensity = 0.0, agg_intensity = 0.0;
  for (const auto& s : exp_ref)
    if (s.getMSLevel() == 1)
    {
      ++ref_ms1;
      ref_peaks += s.size();
      for (const auto& p : s) ref_intensity += p.getIntensity();
    }
  for (const auto& s : exp_agg)
    if (s.getMSLevel() == 1)
    {
      ++agg_ms1;
      agg_peaks += s.size();
      for (const auto& p : s) agg_intensity += p.getIntensity();
    }

  TEST_NOT_EQUAL(ref_ms1, 0);
  // FRAME mode must emit one spectrum per raw MS1 frame regardless of
  // ms1_n_neighbors — aggregation is ignored.
  TEST_EQUAL(agg_ms1, ref_ms1);
  // Stronger: content must be identical too. Aggregation would inflate both
  // peak count and cumulative intensity; FRAME mode's "raw frames" contract
  // requires bit-for-bit behavior regardless of the ms1_n_neighbors knob.
  TEST_EQUAL(agg_peaks, ref_peaks);
  TEST_REAL_SIMILAR(agg_intensity, ref_intensity);

  // Warning emission is not asserted here — the test framework has no
  // log-capture helper at present. Manual verification: the test output
  // should show the "Warning: ms1_n_neighbors ... ignored" line.
}
END_SECTION

START_SECTION(DIA readDIAMetadata test)
{
  BrukerTimsFile f;
  ExperimentalSettings settings;
  auto meta = f.readDIAMetadata(OPENTIMS_DIA_TEST_DATA, settings);

  // Should have SWATH windows
  TEST_NOT_EQUAL(meta.boundaries.size(), 0);

  // Should have MS1 frames
  TEST_NOT_EQUAL(meta.nr_ms1_spectra, 0);

  // nr_ms2_spectra should have same size as boundaries
  TEST_EQUAL(meta.nr_ms2_spectra.size(), meta.boundaries.size());

  // Each window should have spectra
  for (Size i = 0; i < meta.nr_ms2_spectra.size(); ++i)
  {
    TEST_NOT_EQUAL(meta.nr_ms2_spectra[i], 0);
  }

  // Boundaries should have valid m/z and IM ranges
  for (const auto& b : meta.boundaries)
  {
    TEST_EQUAL(b.ms1, false);
    TEST_EQUAL(b.center > 0, true);
    TEST_EQUAL(b.lower < b.upper, true);
    TEST_EQUAL(b.imLower >= 0, true);
    TEST_EQUAL(b.imUpper > b.imLower, true);
  }

  // ExperimentalSettings should have source file
  TEST_EQUAL(settings.getSourceFiles().size(), 1);

  STATUS("readDIAMetadata: " << meta.boundaries.size() << " windows, "
         << meta.nr_ms1_spectra << " MS1 spectra");
}
END_SECTION

START_SECTION(DIA loadDIAStreaming test)
{
  BrukerTimsFile f;

  // Get metadata first
  ExperimentalSettings settings;
  auto meta = f.readDIAMetadata(OPENTIMS_DIA_TEST_DATA, settings);

  // Create in-memory consumer with known boundaries
  RegularSwathFileConsumer consumer(meta.boundaries);
  consumer.setExperimentalSettings(settings);

  // Stream spectra
  f.loadDIAStreaming(OPENTIMS_DIA_TEST_DATA, consumer);

  // Retrieve SwathMaps
  std::vector<OpenSwath::SwathMap> swath_maps;
  consumer.retrieveSwathMaps(swath_maps);

  // Should have MS1 map + MS2 maps
  Size ms1_count = 0, ms2_count = 0;
  for (const auto& m : swath_maps)
  {
    if (m.ms1) ++ms1_count;
    else ++ms2_count;
  }
  TEST_EQUAL(ms1_count, 1);
  TEST_EQUAL(ms2_count, meta.boundaries.size());

  // MS1 map should have spectra matching metadata count
  for (const auto& m : swath_maps)
  {
    if (m.ms1)
    {
      TEST_EQUAL(m.sptr->getNrSpectra(), static_cast<size_t>(meta.nr_ms1_spectra));
      break;
    }
  }

  // Each MS2 map should have spectra with IM data
  for (const auto& m : swath_maps)
  {
    if (!m.ms1 && m.sptr->getNrSpectra() > 0)
    {
      auto spec = m.sptr->getSpectrumById(0);
      TEST_NOT_EQUAL(spec->getMZArray()->data.size(), 0);
      TEST_EQUAL(spec->getDriftTimeArray() == nullptr, false);
      break;
    }
  }

  STATUS("loadDIAStreaming: " << swath_maps.size() << " SwathMaps "
         << "(" << ms1_count << " MS1, " << ms2_count << " MS2)");
}
END_SECTION

START_SECTION(DIA MS1 streaming aggregation test)
{
  BrukerTimsFile f;

  // Baseline: streaming with defaults (no aggregation)
  ExperimentalSettings settings_ref;
  auto meta_ref = f.readDIAMetadata(OPENTIMS_DIA_TEST_DATA, settings_ref);
  RegularSwathFileConsumer consumer_ref(meta_ref.boundaries);
  consumer_ref.setExperimentalSettings(settings_ref);
  f.loadDIAStreaming(OPENTIMS_DIA_TEST_DATA, consumer_ref);
  std::vector<OpenSwath::SwathMap> maps_ref;
  consumer_ref.retrieveSwathMaps(maps_ref);

  // Aggregated streaming (ms1_n_neighbors=1)
  ExperimentalSettings settings_agg;
  auto meta_agg = f.readDIAMetadata(OPENTIMS_DIA_TEST_DATA, settings_agg);
  RegularSwathFileConsumer consumer_agg(meta_agg.boundaries);
  consumer_agg.setExperimentalSettings(settings_agg);
  BrukerTimsFile::Config cfg;
  cfg.ms1_n_neighbors = 1;
  f.loadDIAStreaming(OPENTIMS_DIA_TEST_DATA, consumer_agg, cfg);
  std::vector<OpenSwath::SwathMap> maps_agg;
  consumer_agg.retrieveSwathMaps(maps_agg);

  // Locate each run's MS1 map by its ms1 flag (not by position).
  auto find_ms1_map = [](const std::vector<OpenSwath::SwathMap>& maps)
    -> const OpenSwath::SwathMap* {
    for (const auto& m : maps) if (m.ms1) return &m;
    return nullptr;
  };
  const auto* ms1_ref = find_ms1_map(maps_ref);
  const auto* ms1_agg = find_ms1_map(maps_agg);
  TEST_NOT_EQUAL(ms1_ref, nullptr);
  TEST_NOT_EQUAL(ms1_agg, nullptr);

  // Cadence invariant: both paths deliver one spectrum per raw MS1 frame.
  TEST_EQUAL(ms1_ref->sptr->getNrSpectra(),
             static_cast<unsigned>(meta_ref.nr_ms1_spectra));
  TEST_EQUAL(ms1_agg->sptr->getNrSpectra(),
             static_cast<unsigned>(meta_agg.nr_ms1_spectra));

  // Proof that aggregation actually ran: total MS1 peak count must be
  // strictly higher in the aggregated path (stacked 2*N+1=3 frames of raw
  // peaks into each output spectrum). If ms1_n_neighbors were silently
  // ignored in loadDIAStreaming, the counts would be equal.
  auto total_peaks = [](const OpenSwath::SwathMap& m) -> Size {
    Size n = 0;
    for (Size i = 0; i < m.sptr->getNrSpectra(); ++i)
      n += m.sptr->getSpectrumById(i)->getMZArray()->data.size();
    return n;
  };
  const Size peaks_ref = total_peaks(*ms1_ref);
  const Size peaks_agg = total_peaks(*ms1_agg);
  TEST_EQUAL(peaks_agg > peaks_ref, true);

  STATUS("DIA MS1 streaming aggregation: ref peaks=" << peaks_ref
         << " agg peaks=" << peaks_agg
         << " ratio=" << (static_cast<double>(peaks_agg) / peaks_ref));
}
END_SECTION

START_SECTION(DIA MS1+MS2 hill-vs-greedy centroiding comparison)
{
  // Two-way comparison on DIA: HillBased vs. Greedy2D for both MS1 and the
  // DIA-MS2 aggregated centroiding path. Skips the raw baseline to keep
  // load count low (existing DIA sections already cover off-vs-greedy).
  using CA = BrukerTimsFile::Config::CentroidAlgo;

  BrukerTimsFile f;

  BrukerTimsFile::Config cfg_greedy;
  cfg_greedy.ms1_centroid_algo      = CA::GREEDY2D;
  cfg_greedy.ms1_centroid_mz_ppm    = 5.0f;
  cfg_greedy.ms1_centroid_im_pct    = 3.0f;
  cfg_greedy.ms1_centroid_max_peaks = 1000000;
  cfg_greedy.dia_ms2_n_neighbors    = 1;
  cfg_greedy.dia_ms2_min_support    = 1;
  cfg_greedy.dia_ms2_centroid       = true;   // legacy Greedy2D-equivalent MS2

  BrukerTimsFile::Config cfg_hill;
  cfg_hill.ms1_centroid_algo        = CA::HILL_BASED;
  cfg_hill.ms1_centroid_mz_ppm      = 5.0f;
  cfg_hill.ms2_centroid_algo        = CA::HILL_BASED;
  cfg_hill.ms2_centroid_mz_ppm      = 20.0f;
  cfg_hill.dia_ms2_n_neighbors      = 1;
  cfg_hill.dia_ms2_min_support      = 1;
  cfg_hill.centroid_valley_factor   = 1.3;
  // ms1_centroid_min_hill_length defaults to 1 (sparse TIMS-PASEF MS1).
  // For DIA-MS2 specifically, override to 2 — wider isolation windows + more
  // IM-scan range produce ~33% multi-scan hills, so rejecting length-1
  // singletons brings hill output volume in line with the legacy Gaussian-
  // smooth + local-maxima path. (Default ms2_centroid_min_hill_length=1 is
  // tuned for DDA-PASEF where narrow precursor IM range means most fragments
  // are length-1 and min=2 would drop ~93% of peaks.)
  cfg_hill.ms2_centroid_min_hill_length = 2;

  MSExperiment exp_greedy, exp_hill;
  f.load(OPENTIMS_DIA_TEST_DATA, exp_greedy, cfg_greedy);
  f.load(OPENTIMS_DIA_TEST_DATA, exp_hill,   cfg_hill);

  const auto s_greedy = collectStats(exp_greedy);
  const auto s_hill   = collectStats(exp_hill);

  TEST_EQUAL(s_greedy.n_ms1_spectra, s_hill.n_ms1_spectra);
  // HillBased MS2 can drop spectra whose hill output is entirely length-1
  // under ms2_centroid_min_hill_length=2; allow up to 10% fewer spectra.
  TEST_EQUAL(s_hill.n_ms2_spectra <= s_greedy.n_ms2_spectra, true);
  TEST_EQUAL(static_cast<double>(s_hill.n_ms2_spectra) / s_greedy.n_ms2_spectra > 0.9, true);

  TEST_EQUAL(s_hill.total_ms1_peaks > 0, true);
  TEST_EQUAL(s_hill.total_ms2_peaks > 0, true);

  // MS1 hill output is expected lower than greedy due to better grouping;
  // soft bounds same as DDA section.
  const double ms1_count_ratio = static_cast<double>(s_hill.total_ms1_peaks) /
                                 static_cast<double>(s_greedy.total_ms1_peaks);
  TEST_EQUAL(ms1_count_ratio > 0.05, true);
  TEST_EQUAL(ms1_count_ratio < 1.5, true);

  const double ms1_intensity_ratio = s_hill.total_ms1_intensity /
                                     s_greedy.total_ms1_intensity;
  TEST_EQUAL(ms1_intensity_ratio > 0.7, true);
  TEST_EQUAL(ms1_intensity_ratio < 1.3, true);

  // MS2: greedy uses Gaussian smoothing + local-maxima; hill uses trace
  // linking. Different structural approaches, so allow a wide ratio window.
  const double ms2_count_ratio = static_cast<double>(s_hill.total_ms2_peaks) /
                                 static_cast<double>(s_greedy.total_ms2_peaks);
  TEST_EQUAL(ms2_count_ratio > 0.1, true);
  TEST_EQUAL(ms2_count_ratio < 10.0, true);

  STATUS("DIA MS1 greedy=" << s_greedy.total_ms1_peaks
         << " hill=" << s_hill.total_ms1_peaks
         << " count_ratio=" << ms1_count_ratio
         << " intensity_ratio=" << ms1_intensity_ratio);
  STATUS("DIA MS2 greedy=" << s_greedy.total_ms2_peaks
         << " hill=" << s_hill.total_ms2_peaks
         << " count_ratio=" << ms2_count_ratio
         << " spectra greedy=" << s_greedy.n_ms2_spectra
         << " hill=" << s_hill.n_ms2_spectra
         << " kept_frac=" << (static_cast<double>(s_hill.n_ms2_spectra) / s_greedy.n_ms2_spectra));

  assertFirstMS1Centroided(exp_hill);
  assertFirstDIAMS2Centroided(exp_hill);
}
END_SECTION

START_SECTION([EXTRA] transform() delivers the spectra of load() (DIA fixture))
{
  // See the section of the same name for the DDA fixture. For DIA-PASEF load() and transform() return the
  // MS1 frames and, for every MS2 frame, one spectrum per SWATH window of its window group.
  using Config = BrukerTimsFile::Config;
  using CA = Config::CentroidAlgo;
  const std::string path = OPENTIMS_DIA_TEST_DATA;

  // --- The default configuration on the frames 1 to 300, which run through all window groups many times.
  //     (A part of the run, as every comparison loads it twice.) ---
  {
    Config many_frames;
    many_frames.frame_id_min = 1;
    many_frames.frame_id_max = 300;
    const TransformParity r = testTransformAgainstLoad(path, many_frames);
    TEST_EQUAL(r.loaded.ms1 > 0, true)
    TEST_EQUAL(r.loaded.ms2 > 0, true)
    STATUS("DIA frames 1 to 300: " << r.loaded.spectra << " spectra (" << r.loaded.ms1 << " MS1, " << r.loaded.ms2
           << " MS2), " << r.loaded.peaks << " peaks, expected size " << r.expected_size)
  }

  // The remaining configurations read the frames 1 to 30 (4 MS1 frames, 26 MS2 frames with 3 windows each).
  Config first_frames;
  first_frames.frame_id_min = 1;
  first_frames.frame_id_max = 30;

  // --- FRAME mode: one spectrum per frame, MS2 frames not split into windows ---
  {
    Config cfg = first_frames;
    cfg.export_mode = Config::FRAME;
    const TransformParity r = testTransformAgainstLoad(path, cfg);
    TEST_EQUAL(r.loaded.spectra, 30)
    TEST_EQUAL(r.loaded.ms1 > 0, true)
    TEST_EQUAL(r.loaded.ms2 > 0, true)
    TEST_EQUAL(r.expected_size, 30)
  }

  // --- DIA with a frame range ---
  const TransformParity raw = testTransformAgainstLoad(path, first_frames);
  TEST_EQUAL(raw.loaded.ms1 > 0, true)
  TEST_EQUAL(raw.loaded.ms2 > 0, true)
  TEST_EQUAL(raw.expected_size, raw.loaded.spectra)

  // --- MS2 only ---
  {
    Config cfg = first_frames;
    cfg.load_ms1 = false;
    const TransformParity r = testTransformAgainstLoad(path, cfg);
    TEST_EQUAL(r.loaded.ms1, 0)
    TEST_EQUAL(r.loaded.ms2, raw.loaded.ms2)
    TEST_EQUAL(r.expected_size, r.loaded.spectra)
  }

  // --- Hill centroiding of MS1 and MS2. With the default minimum hill length of 2 scans some windows of a
  //     frame keep no centroid and give no spectrum: the expected size, still the number of spectra without
  //     centroiding, is larger than the number of spectra. ---
  {
    Config cfg = first_frames;
    cfg.ms1_centroid_algo = CA::HILL_BASED;
    cfg.ms2_centroid_algo = CA::HILL_BASED;
    const TransformParity r = testTransformAgainstLoad(path, cfg);
    TEST_EQUAL(r.loaded.ms1, raw.loaded.ms1)
    TEST_EQUAL(r.loaded.ms2 > 0, true)
    TEST_EQUAL(r.loaded.ms2 < raw.loaded.ms2, true)
    TEST_EQUAL(r.loaded.peaks < raw.loaded.peaks, true)
    TEST_EQUAL(r.expected_size, raw.expected_size)
    TEST_EQUAL(r.expected_size > r.loaded.spectra, true)
  }

  // --- MS1 and MS2 aggregation over neighbouring frames, no centroiding. Peaks of equal m/z leave the
  //     aggregation in an order that depends on what the aggregator held before, so this also shows that
  //     both paths take the same steps in the same order. ---
  {
    Config cfg = first_frames;
    cfg.ms1_n_neighbors = 1;
    cfg.dia_ms2_n_neighbors = 1;
    const TransformParity r = testTransformAgainstLoad(path, cfg);
    TEST_EQUAL(r.loaded.ms1, raw.loaded.ms1)
    TEST_EQUAL(r.loaded.ms2 > 0, true)
    TEST_EQUAL(r.loaded.peaks != raw.loaded.peaks, true) // aggregation took place
  }

  // --- MS2 aggregation with Greedy2D centroiding (the legacy dia_ms2_centroid) ---
  {
    Config cfg = first_frames;
    cfg.dia_ms2_n_neighbors = 1;
    cfg.dia_ms2_centroid = true;
    const TransformParity r = testTransformAgainstLoad(path, cfg);
    TEST_EQUAL(r.loaded.ms2 > 0, true)
    TEST_EQUAL(r.loaded.peaks < raw.loaded.peaks, true) // centroiding took place
  }

  // --- Isotopic prefilter on the MS2 spectra as read ---
  {
    Config cfg = first_frames;
    cfg.isotopic_prefilter = true;
    const TransformParity r = testTransformAgainstLoad(path, cfg);
    TEST_EQUAL(r.loaded.ms2 > 0, true)
    TEST_EQUAL(r.loaded.peaks < raw.loaded.peaks, true) // peaks were filtered out
  }
}
END_SECTION

START_SECTION([EXTRA] loadDIAStreaming() fills the SWATH maps with the spectra of load())
{
  // OpenSWATH reads a .d directory with readDIAMetadata() and loadDIAStreaming() into a
  // FullSwathFileConsumer (SwathFile::loadBrukerTdf()); the other tools use load(). The streamed MS2 spectra
  // are always the spectra as read, so the two paths have to agree when load() neither aggregates nor
  // centroids MS2, which is the default configuration. testStreamingAgainstLoad() holds the assertions:
  // the content of every map is the content of load() for that map, spectrum by spectrum, in the same order.
  //
  // What differs between the two paths:
  //  - the ranges of the spectra, which only load() computes (asserted in testStreamingAgainstLoad());
  //  - the order in which the spectra reach the consumer (not asserted, as it does not show in the maps):
  //    load() returns them in the order of retention time, MS1 and MS2 interleaved and the windows of a
  //    frame in the order of their first scan, while loadDIAStreaming() delivers all MS1 spectra and then
  //    the MS2 spectra window by window. The order inside a map is the one of load(), which is asserted.
  using Config = BrukerTimsFile::Config;
  using CA = Config::CentroidAlgo;
  const std::string path = OPENTIMS_DIA_TEST_DATA;
  BrukerTimsFile f;

  // --- The default configuration on the frames 1 to 300, which run through all window groups many times.
  //     (A part of the run, as the comparison holds it twice.) ---
  {
    Config many_frames;
    many_frames.frame_id_min = 1;
    many_frames.frame_id_max = 300;
    MSExperiment exp;
    f.load(path, exp, many_frames);
    const StreamingParity r = testStreamingAgainstLoad(path, many_frames, exp);
    const SpectraCounts loaded = countSpectra(spectrumPointers(exp));
    TEST_EQUAL(r.windows > 0, true)
    TEST_EQUAL(r.ms1.spectra > 0, true)
    TEST_EQUAL(r.ms1.spectra, loaded.ms1)
    TEST_EQUAL(r.ms2.spectra, loaded.ms2)
    TEST_EQUAL(r.ms1.peaks + r.ms2.peaks, loaded.peaks)
    STATUS("DIA frames 1 to 300: MS1 map " << r.ms1.spectra << " spectra, " << r.ms1.peaks << " peaks; " << r.windows
           << " SWATH maps " << r.ms2.spectra << " spectra, " << r.ms2.peaks << " peaks; readDIAMetadata() counts "
           << r.metadata_ms2 << " MS2 spectra")
  }

  // The remaining configurations read the frames 1 to 30 (4 MS1 frames, 26 MS2 frames with 3 windows each).
  Config first_frames;
  first_frames.frame_id_min = 1;
  first_frames.frame_id_max = 30;
  MSExperiment raw;
  f.load(path, raw, first_frames);
  const SpectraCounts raw_counts = countSpectra(spectrumPointers(raw));
  TEST_EQUAL(raw_counts.ms1 > 0, true)
  TEST_EQUAL(raw_counts.ms2 > 0, true)

  // --- A frame range restricts both paths in the same way ---
  {
    const StreamingParity r = testStreamingAgainstLoad(path, first_frames, raw);
    TEST_EQUAL(r.ms1.spectra, raw_counts.ms1)
    TEST_EQUAL(r.ms2.spectra, raw_counts.ms2)
  }

  // --- The MS1 options apply to the streamed MS1 spectra as they do in load(): aggregation over
  //     neighbouring frames and hill centroiding ---
  {
    Config cfg = first_frames;
    cfg.ms1_n_neighbors = 1;
    cfg.ms1_centroid_algo = CA::HILL_BASED;
    MSExperiment exp;
    f.load(path, exp, cfg);
    const StreamingParity r = testStreamingAgainstLoad(path, cfg, exp);
    TEST_EQUAL(r.ms1.spectra, raw_counts.ms1)
    TEST_EQUAL(r.ms2.spectra, raw_counts.ms2)
    TEST_EQUAL(r.ms1.peaks + r.ms2.peaks != raw_counts.peaks, true) // the MS1 spectra were processed
  }

  // --- The MS2 options do not apply to the streamed MS2 spectra: with aggregation, denoising and
  //     centroiding of MS2 requested, the maps still hold the spectra load() returns without them, while
  //     load() itself returns other MS2 spectra with these options. ---
  {
    Config cfg = first_frames;
    cfg.dia_ms2_n_neighbors = 1;
    cfg.dia_ms2_min_support = 2;
    cfg.dia_ms2_centroid = true;
    cfg.ms2_centroid_algo = CA::HILL_BASED;
    cfg.ms2_centroid_mz_ppm = 10.0f;
    cfg.ms2_centroid_min_hill_length = 3;
    const StreamingParity r = testStreamingAgainstLoad(path, cfg, raw);
    TEST_EQUAL(r.ms2.spectra, raw_counts.ms2)

    MSExperiment processed;
    f.load(path, processed, cfg);
    TEST_EQUAL(countSpectra(spectrumPointers(processed, 2)).peaks < countSpectra(spectrumPointers(raw, 2)).peaks, true)
  }

  // --- Without MS1 the consumer gets no MS1 map, and the SWATH maps are the same ---
  {
    Config cfg = first_frames;
    cfg.load_ms1 = false;
    MSExperiment exp;
    f.load(path, exp, cfg);
    const StreamingParity r = testStreamingAgainstLoad(path, cfg, exp);
    TEST_EQUAL(r.ms1.spectra, 0)
    TEST_EQUAL(r.metadata_ms1, 0)
    TEST_EQUAL(r.ms2.spectra, raw_counts.ms2)
  }
}
END_SECTION

START_SECTION([EXTRA] TDF data without DDA-PASEF precursors is read as its MS1 frames by the DDA loader (#10597))
{
  // Runs without PASEF precursors, such as MS1-only MALDI runs, have no Precursors and PasefFrameMsMsInfo tables.
  // Neither has this diaPASEF run, which export mode SPECTRUM reads with the DDA loader, as AUTO does for a run
  // without isolation windows. That gave SQLite::Exception "no such table: Precursors", which ended the TOPP tools.
  using Config = BrukerTimsFile::Config;
  const std::string path = OPENTIMS_DIA_TEST_DATA;
  Config cfg;
  cfg.export_mode = Config::SPECTRUM;
  cfg.frame_id_min = 1;
  cfg.frame_id_max = 60;
  BrukerTimsFile f;
  MSExperiment as_dda;
  f.load(path, as_dda, cfg);
  const SpectraCounts counts = countSpectra(spectrumPointers(as_dda));
  TEST_EQUAL(counts.ms1 > 0, true)
  TEST_EQUAL(counts.ms2, 0)

  // the MS1 spectra are those of an MS1-only load
  Config ms1_only = cfg;
  ms1_only.load_ms2 = false;
  MSExperiment ms1;
  f.load(path, ms1, ms1_only);
  TEST_EQUAL(ms1.size(), counts.ms1)
  TEST_STRING_EQUAL(spectraDifference(spectrumPointers(ms1), spectrumPointers(as_dda)), "")

  // transform() delivers the same spectra and announces their number
  const TransformParity r = testTransformAgainstLoad(path, cfg);
  TEST_EQUAL(r.loaded.spectra, counts.ms1)
  TEST_EQUAL(r.expected_size, counts.ms1)

  // A copy of the run whose precursor tables lack the columns the reader needs: a ParseError that names the run.
  // (No SQLite::Exception leaves the reader.) analysis.tdf_bin is linked into the copy where the file system allows.
  TempDir tmp;
  const std::string copy = tmp.getPath() + "/broken_precursors.d";
  File::makeDir(copy);
  std::filesystem::copy_file(to_path(path + "/analysis.tdf"), to_path(copy + "/analysis.tdf"));
  std::filesystem::permissions(to_path(copy + "/analysis.tdf"), std::filesystem::perms::owner_write, std::filesystem::perm_options::add);
  std::error_code ec;
  std::filesystem::create_hard_link(to_path(path + "/analysis.tdf_bin"), to_path(copy + "/analysis.tdf_bin"), ec);
  if (ec) std::filesystem::copy_file(to_path(path + "/analysis.tdf_bin"), to_path(copy + "/analysis.tdf_bin"));
  {
    SqliteConnector conn(copy + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE);
    conn.executeStatement("CREATE TABLE Precursors (Id INTEGER PRIMARY KEY);");
    conn.executeStatement("CREATE TABLE PasefFrameMsMsInfo (Frame INTEGER, Precursor INTEGER);");
  }
  const auto parse_error = [&copy](const std::function<void()>& read) -> std::string
  {
    try
    {
      read();
    }
    catch (const Exception::ParseError& e)
    {
      return e.what();
    }
    return "no ParseError";
  };
  MSExperiment exp;
  const std::string load_error = parse_error([&] { f.load(copy, exp, cfg); });
  TEST_EQUAL(load_error.find("no such column") != std::string::npos, true)
  TEST_EQUAL(load_error.find("broken_precursors.d") != std::string::npos, true)
  MSDataStoringConsumer streamed;
  const std::string transform_error = parse_error([&] { f.transform(copy, &streamed, cfg); });
  TEST_EQUAL(transform_error.find("no such column") != std::string::npos, true)
  TEST_EQUAL(streamed.getData().size(), 0)
}
END_SECTION

START_SECTION([EXTRA] DIA run whose DiaFrameMsMsInfo names frames that the Frames table lacks)
{
  // A copy of the run without three of its MS2 frames in the Frames table, as an incomplete or edited analysis.tdf has
  // it. The DIA loaders threw std::out_of_range for them; now they return the spectra of the run without those of the
  // missing frames, and loadDIAStreaming() and readDIAMetadata() agree with load().
  using Config = BrukerTimsFile::Config;
  const std::string path = OPENTIMS_DIA_TEST_DATA;
  BrukerTimsFile f;
  Config many_frames;
  many_frames.frame_id_min = 1;
  many_frames.frame_id_max = 300;

  TempDir tmp;
  const std::string copy = tmp.getPath() + "/missing_frames.d";
  File::makeDir(copy);
  std::filesystem::copy_file(to_path(path + "/analysis.tdf"), to_path(copy + "/analysis.tdf"));
  std::filesystem::permissions(to_path(copy + "/analysis.tdf"), std::filesystem::perms::owner_write, std::filesystem::perm_options::add);
  std::error_code ec;
  std::filesystem::create_hard_link(to_path(path + "/analysis.tdf_bin"), to_path(copy + "/analysis.tdf_bin"), ec);
  if (ec) std::filesystem::copy_file(to_path(path + "/analysis.tdf_bin"), to_path(copy + "/analysis.tdf_bin"));
  // the run without the spectra of the first three MS2 frames from frame 100 on, which are removed from the copy (the
  // spectra of load() are in order of retention time, so of frames)
  MSExperiment exp;
  {
    const auto frame_of = [](const MSSpectrum& s) { return static_cast<uint32_t>(std::stoul(s.getNativeID().substr(6))); }; // "frame=<Id> ..."
    MSExperiment run;
    f.load(path, run, many_frames);
    std::set<uint32_t> removed;
    for (const MSSpectrum* s : spectrumPointers(run, 2))
    {
      if (frame_of(*s) >= 100 && removed.size() < 3) removed.insert(frame_of(*s));
    }
    TEST_EQUAL(removed.size(), 3)
    std::string ids;
    for (const uint32_t frame : removed) ids += (ids.empty() ? "" : ", ") + std::to_string(frame);
    SqliteConnector(copy + "/analysis.tdf", SqliteConnector::SqlOpenMode::READWRITE).executeStatement("DELETE FROM Frames WHERE Id IN (" + ids + ");");

    std::vector<const MSSpectrum*> expected;
    for (const MSSpectrum* s : spectrumPointers(run))
    {
      if (removed.count(frame_of(*s)) == 0) expected.push_back(s);
    }
    TEST_EQUAL(expected.size() < run.size(), true)
    f.load(copy, exp, many_frames);
    TEST_STRING_EQUAL(spectraDifference(expected, spectrumPointers(exp)), "")
  }
  testTransformAgainstLoad(copy, many_frames);
  const StreamingParity r = testStreamingAgainstLoad(copy, many_frames, exp);
  TEST_EQUAL(r.ms2.spectra, countSpectra(spectrumPointers(exp)).ms2)
}
END_SECTION

#endif // OPENTIMS_DIA_TEST_DATA

END_TEST

#else // WITH_OPENTIMS

// Minimal test when opentims is not available
#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

START_TEST(BrukerTimsFile, "$Id$")
// No tests when WITH_OPENTIMS is off
END_TEST

#endif // WITH_OPENTIMS
