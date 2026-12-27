// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Kyowon Jeong $
// $Authors: Kyowon Jeong, Tom David Mueller $
// --------------------------------------------------------------------------
//
// The [EXTRA] sections lock the TopFD/TopPIC *_ms2.feature layout that FLASHDeconv emits. TopPIC parses this file
// POSITIONALLY and without bounds checks (SpecFeature::SpecFeature), so a wrong column count is
// an access violation rather than an error message, and a shifted column is a silently wrong
// result. TopPIC 1.8.x is the pinned target.
//
// Their fixture is built to FAIL against the pre-fix writer, which is the only reason it is worth
// having. Two properties do that work:
//
//   1. mass_features carries a feature that is NOT an MS1 target (f3, ms_level 2). Synthetic
//      feature IDs used to be minted from the MS1-TARGET maximum, so they landed inside that
//      occupied index space and the ms_level == 2 branch -- which tells minted from real on
//      `index < mass_features.size() + 1` -- could not distinguish them. With only MS1 targets in
//      the vector the old and new writers agree byte for byte and the test proves nothing.
//
//   2. The writer is called for ms_level 1 BEFORE ms_level 2, as FLASHDeconv.cpp does. Minting
//      happens in the MS1 pass and mutates deconvolved_spectra; run the MS2 pass first and no
//      precursor has been minted an ID at all.
//

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////

#include <OpenMS/FORMAT/FLASHDeconvFeatureFile.h>
#include <OpenMS/ANALYSIS/TOPDOWN/DeconvolvedSpectrum.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHHelperClasses.h>
#include <OpenMS/ANALYSIS/TOPDOWN/TopDownHelperClasses.h>
#include <OpenMS/ANALYSIS/TOPDOWN/PeakGroup.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/KERNEL/MassTrace.h>
#include <OpenMS/METADATA/Precursor.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <fstream>
#include <map>
#include <sstream>
#include <vector>

///////////////////////////

using namespace OpenMS;
using namespace std;

/////////////////////////////////////////////////////////////
// Helper function to create a test MassFeature
/////////////////////////////////////////////////////////////

TopDownHelperClasses::MassFeature createTestMassFeature(uint index, double mass, int ms_level = 1)
{
  TopDownHelperClasses::MassFeature mf;
  mf.index = index;
  mf.avg_mass = mass + 1.0;  // average mass slightly higher than mono
  mf.iso_offset = 0;
  mf.scan_number = 100;
  mf.min_scan_number = 95;
  mf.max_scan_number = 105;
  mf.rep_charge = 10;
  mf.min_charge = 5;
  mf.max_charge = 15;
  mf.charge_count = 11;
  mf.isotope_score = 0.95;
  mf.qscore = 0.85;
  mf.rep_mz = mass / 10.0 + 1.007276;  // approximate m/z
  mf.is_decoy = false;
  mf.ms_level = ms_level;

  // Initialize per charge/isotope intensities
  mf.per_charge_intensity.resize(20, 0.0f);
  mf.per_isotope_intensity.resize(10, 0.0f);
  for (int i = mf.min_charge; i <= mf.max_charge; ++i)
  {
    mf.per_charge_intensity[i] = 1000.0f * (i - mf.min_charge + 1);
  }
  for (size_t i = 0; i < 5; ++i)
  {
    mf.per_isotope_intensity[i] = 500.0f * (i + 1);
  }

  // Create a simple mass trace
  mf.mt = MassTrace();
  // Add some peaks to the mass trace
  Peak2D p1, p2, p3;
  p1.setRT(100.0);
  p1.setMZ(mass / 10.0);
  p1.setIntensity(10000.0f);
  p2.setRT(101.0);
  p2.setMZ(mass / 10.0);
  p2.setIntensity(15000.0f);
  p3.setRT(102.0);
  p3.setMZ(mass / 10.0);
  p3.setIntensity(8000.0f);

  std::vector<Peak2D> peaks = {p1, p2, p3};
  mf.mt = MassTrace(peaks);

  return mf;
}

/////////////////////////////////////////////////////////////
// Helpers of the [EXTRA] TopFD/TopPIC layout sections
/////////////////////////////////////////////////////////////

namespace
{
  /// Split on tabs WITHOUT dropping trailing empties: N tabs must always yield N+1 fields, or a
  /// truncated row would tokenize one column short and read as well-formed.
  std::vector<std::string> splitTabs(const std::string& line)
  {
    std::vector<std::string> out;
    std::string cur;
    for (char c : line)
    {
      if (c == '\t')
      {
        out.push_back(cur);
        cur.clear();
      }
      else
        cur += c;
    }
    out.push_back(cur);
    return out;
  }

  std::vector<std::string> readLines(const std::string& path)
  {
    std::vector<std::string> lines;
    std::ifstream in(to_path(path));
    std::string l;
    while (std::getline(in, l))
    {
      if (! l.empty() && l.back() == '\r') l.pop_back();
      if (! l.empty()) lines.push_back(std::string(l));
    }
    return lines;
  }

  TopDownHelperClasses::MassFeature makeFeature(uint index, uint ms_level, double mono_mass, int rep_charge, double rt_start)
  {
    std::vector<Peak2D> peaks;
    for (int i = 0; i < 3; ++i)
    {
      Peak2D p;
      p.setRT(rt_start + 10.0 * i);
      p.setMZ(mono_mass); // FLASHDeconv traces run in mass space, not m/z
      p.setIntensity(1000.0f * (i == 1 ? 2.0f : 1.0f)); // apex in the middle
      peaks.push_back(p);
    }
    MassTrace mt(peaks);
    mt.updateWeightedMeanMZ();

    TopDownHelperClasses::MassFeature f;
    f.index = index;
    f.ms_level = ms_level;
    f.is_decoy = false;
    f.mt = mt;
    f.iso_offset = 0;
    f.avg_mass = mono_mass + 0.6; // a plausible averagine delta; only its sign matters here
    f.rep_charge = rep_charge;
    // mirrors MassFeatureTrace: the representative charge's AVERAGE m/z, protons included
    f.rep_mz = f.avg_mass / rep_charge + Constants::PROTON_MASS_U;
    f.min_charge = rep_charge - 1;
    f.max_charge = rep_charge + 1;
    f.charge_count = 3;
    f.scan_number = 1;
    f.min_scan_number = 1;
    f.max_scan_number = 3;
    f.isotope_score = 0.9;
    f.qscore = 0.8;
    return f;
  }

  /// A precursor peak group: two peaks at the representative charge, the +1 isotope the more
  /// intense, so the observed rep m/z is distinguishable from the monoisotopic m/z.
  PeakGroup makePrecursorPG(double mono_mass, int z, int ms1_scan, uint feature_index)
  {
    PeakGroup pg(z, z, true);
    const double mono_mz = mono_mass / z + Constants::PROTON_MASS_U;
    for (int iso = 0; iso < 2; ++iso)
    {
      Peak1D p1d(mono_mz + iso * Constants::ISOTOPE_MASSDIFF_55K_U / z, iso == 0 ? 500.0f : 900.0f);
      FLASHHelperClasses::LogMzPeak lp(p1d, true);
      lp.abs_charge = z;
      lp.isotopeIndex = iso;
      pg.push_back(lp);
    }
    pg.setAbsChargeRange(z, z);
    pg.setRepAbsCharge(z);
    pg.setMonoisotopicMass(mono_mass);
    pg.setScanNumber(ms1_scan);
    pg.setFeatureIndex(feature_index);
    return pg;
  }
} // namespace

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

START_TEST(FLASHDeconvFeatureFile, "$Id$")

/////////////////////////////////////////////////////////////
// Test writeHeader
/////////////////////////////////////////////////////////////

START_SECTION(static void writeHeader(std::ostream& os, bool report_decoy = false))
{
  // Test header without decoy reporting
  {
    ostringstream oss;
    FLASHDeconvFeatureFile::writeHeader(oss, false);
    std::string header = oss.str();

    TEST_EQUAL(StringUtils::hasSubstring(header, "FeatureIndex"), true)
    TEST_EQUAL(StringUtils::hasSubstring(header, "FileName"), true)
    TEST_EQUAL(StringUtils::hasSubstring(header, "MSLevel"), true)
    TEST_EQUAL(StringUtils::hasSubstring(header, "MonoisotopicMass"), true)
    TEST_EQUAL(StringUtils::hasSubstring(header, "AverageMass"), true)
    TEST_EQUAL(StringUtils::hasSubstring(header, "SumIntensity"), true)
    TEST_EQUAL(StringUtils::hasSubstring(header, "PerChargeIntensity"), true)
    TEST_EQUAL(StringUtils::hasSubstring(header, "PerIsotopeIntensity"), true)
    TEST_EQUAL(StringUtils::hasSubstring(header, "IsDecoy"), false)  // Should NOT contain IsDecoy
    TEST_EQUAL(StringUtils::hasSubstring(header, "\n"), true)  // Should end with newline
  }

  // Test header with decoy reporting
  {
    ostringstream oss;
    FLASHDeconvFeatureFile::writeHeader(oss, true);
    std::string header = oss.str();

    TEST_EQUAL(StringUtils::hasSubstring(header, "IsDecoy"), true)  // Should contain IsDecoy
    TEST_EQUAL(StringUtils::hasSubstring(header, "FeatureIndex"), true)
  }
}
END_SECTION

/////////////////////////////////////////////////////////////
// Test writeTopFDFeatureHeader
/////////////////////////////////////////////////////////////

START_SECTION(static void writeTopFDFeatureHeader(std::ostream& os, uint ms_level))
{
  // Test MS1 header
  {
    ostringstream oss;
    FLASHDeconvFeatureFile::writeTopFDFeatureHeader(oss, 1);
    std::string header = oss.str();

    TEST_EQUAL(StringUtils::hasSubstring(header, "File_name"), true)
    TEST_EQUAL(StringUtils::hasSubstring(header, "Feature_ID"), true)
    TEST_EQUAL(StringUtils::hasSubstring(header, "Mass"), true)
    TEST_EQUAL(StringUtils::hasSubstring(header, "Intensity"), true)
    TEST_EQUAL(StringUtils::hasSubstring(header, "Min_time"), true)
    TEST_EQUAL(StringUtils::hasSubstring(header, "Max_time"), true)
    TEST_EQUAL(StringUtils::hasSubstring(header, "Apex_time"), true)
    TEST_EQUAL(StringUtils::hasSubstring(header, "EC_score"), true)
    // MS1 header should NOT contain Spectrum_ID
    TEST_EQUAL(StringUtils::hasSubstring(header, "Spectrum_ID"), false)
  }

  // Test MS2 header
  {
    ostringstream oss;
    FLASHDeconvFeatureFile::writeTopFDFeatureHeader(oss, 2);
    std::string header = oss.str();

    TEST_EQUAL(StringUtils::hasSubstring(header, "File_name"), true)
    TEST_EQUAL(StringUtils::hasSubstring(header, "Spectrum_ID"), true)  // MS2 has Spectrum_ID
    TEST_EQUAL(StringUtils::hasSubstring(header, "Precursor_charge"), true)
    TEST_EQUAL(StringUtils::hasSubstring(header, "Precursor_intensity"), true)
    TEST_EQUAL(StringUtils::hasSubstring(header, "Fraction_feature_ID"), true)
  }
}
END_SECTION

/////////////////////////////////////////////////////////////
// Test writeFeatures with synthesized data
/////////////////////////////////////////////////////////////

START_SECTION(static void writeFeatures(const std::vector<TopDownHelperClasses::MassFeature>& mass_features, const std::string& file_name, std::ostream& os, bool report_decoy = false))
{
  // Test with empty features vector
  {
    ostringstream oss;
    std::vector<TopDownHelperClasses::MassFeature> empty_features;
    FLASHDeconvFeatureFile::writeFeatures(empty_features, "test.mzML", oss, false);
    TEST_EQUAL(oss.str().empty(), true)
  }

  // Test with synthesized features
  {
    ostringstream oss;
    std::vector<TopDownHelperClasses::MassFeature> features;
    features.push_back(createTestMassFeature(1, 10000.0));
    features.push_back(createTestMassFeature(2, 15000.0));

    FLASHDeconvFeatureFile::writeFeatures(features, "test_input.mzML", oss, false);
    std::string output = oss.str();

    // Check that output contains expected data
    TEST_EQUAL(StringUtils::hasSubstring(output, "test_input.mzML"), true)
    TEST_EQUAL(StringUtils::hasSubstring(output, "1\t"), true)  // Feature index 1
    TEST_EQUAL(StringUtils::hasSubstring(output, "2\t"), true)  // Feature index 2

    // Should contain two lines (one per feature)
    Size line_count = std::count(output.begin(), output.end(), '\n');
    TEST_EQUAL(line_count, 2)
  }

  // Test with decoy reporting
  {
    ostringstream oss;
    std::vector<TopDownHelperClasses::MassFeature> features;
    auto mf = createTestMassFeature(1, 10000.0);
    mf.is_decoy = true;
    features.push_back(mf);

    FLASHDeconvFeatureFile::writeFeatures(features, "test.mzML", oss, true);
    std::string output = oss.str();

    // Should contain decoy indicator (1 for is_decoy=true)
    TEST_EQUAL(StringUtils::hasSubstring(output, "\t1\t"), true)
  }
}
END_SECTION

/////////////////////////////////////////////////////////////
// Test writeTopFDFeatures
/////////////////////////////////////////////////////////////

START_SECTION(static void writeTopFDFeatures(std::vector<DeconvolvedSpectrum>& deconvolved_spectra, const std::vector<TopDownHelperClasses::MassFeature>& mass_features, const std::map<int, double>& scan_rt_map, const std::string& file_name, std::ostream& os, uint ms_level))
{
  // Test with empty inputs
  {
    ostringstream oss;
    std::vector<DeconvolvedSpectrum> empty_spectra;
    std::vector<TopDownHelperClasses::MassFeature> empty_features;
    std::map<int, double> empty_rt_map;

    FLASHDeconvFeatureFile::writeTopFDFeatures(empty_spectra, empty_features, empty_rt_map, "test.mzML", oss, 1);
    TEST_EQUAL(oss.str().empty(), true)
  }

  // Test MS1 features with synthesized data
  {
    ostringstream oss;
    std::vector<DeconvolvedSpectrum> spectra;
    std::vector<TopDownHelperClasses::MassFeature> features;
    std::map<int, double> scan_rt_map;

    // Create test features
    features.push_back(createTestMassFeature(1, 10000.0, 1));
    features.push_back(createTestMassFeature(2, 15000.0, 1));

    // Create scan to RT mapping
    scan_rt_map[100] = 6000.0;  // 100 minutes in seconds

    FLASHDeconvFeatureFile::writeTopFDFeatures(spectra, features, scan_rt_map, "test_input.mzML", oss, 1);
    std::string output = oss.str();

    // Check output contains expected data for MS1
    TEST_EQUAL(StringUtils::hasSubstring(output, "test_input.mzML"), true)
    // Should have feature entries
    TEST_EQUAL(output.empty(), false)
  }
}
END_SECTION

/////////////////////////////////////////////////////////////
// TopFD/TopPIC *.feature layout
/////////////////////////////////////////////////////////////

/// ---- fixture -------------------------------------------------------------------------------
// f3 is the trap: an MSn feature occupying index 3, which the old minting scheme would collide with.
std::vector<TopDownHelperClasses::MassFeature> mass_features;
mass_features.push_back(makeFeature(1, 1, 5000.0, 5, 100.0));  // traced MS1 target
mass_features.push_back(makeFeature(2, 1, 6000.0, 7, 200.0));  // traced MS1 target
mass_features.push_back(makeFeature(3, 2, 9999.0, 9, 3000.0)); // MSn feature -- never in _ms1.feature

const int kMs1Scan = 1;
const double kMs1Rt = 60.0; // seconds -> 1.000000 min

MSSpectrum ms1_spec;
ms1_spec.setRT(kMs1Rt);
ms1_spec.setMSLevel(1);
DeconvolvedSpectrum ms1(kMs1Scan);
ms1.setOriginalSpectrum(ms1_spec);

Precursor prec;
prec.setIntensity(4242.0f);

MSSpectrum ms2_spec;
ms2_spec.setMSLevel(2);

// MS2 whose precursor WAS traced -> branch A, payload from mass_features[0]
ms2_spec.setRT(66.0);
DeconvolvedSpectrum ms2_traced(2);
ms2_traced.setOriginalSpectrum(ms2_spec);
ms2_traced.setPrecursorPeakGroup(makePrecursorPG(5000.0, 5, kMs1Scan, 1));
ms2_traced.setPrecursor(prec);

// MS2 whose precursor was NEVER traced -> gets a minted ID -> branch B, payload from the pg itself
ms2_spec.setRT(72.0);
DeconvolvedSpectrum ms2_minted(3);
ms2_minted.setOriginalSpectrum(ms2_spec);
ms2_minted.setPrecursorPeakGroup(makePrecursorPG(2450.0, 3, kMs1Scan, 0));
ms2_minted.setPrecursor(prec);

std::vector<DeconvolvedSpectrum> spectra;
spectra.push_back(ms1);
spectra.push_back(ms2_traced);
spectra.push_back(ms2_minted);

std::map<int, double> scan_rt_map;
scan_rt_map[kMs1Scan] = kMs1Rt;

/// ---- drive the writer, MS1 first (that pass mints) ------------------------------------------
std::string ms1_out;
NEW_TMP_FILE(ms1_out)
{
  std::fstream fs;
  fs.open(to_path(ms1_out), std::fstream::out);
  FLASHDeconvFeatureFile::writeTopFDFeatureHeader(fs, 1);
  FLASHDeconvFeatureFile::writeTopFDFeatures(spectra, mass_features, scan_rt_map, "in.mzML", fs, 1);
  fs.close();
}

std::string ms2_out;
NEW_TMP_FILE(ms2_out)
{
  std::fstream fs;
  fs.open(to_path(ms2_out), std::fstream::out);
  FLASHDeconvFeatureFile::writeTopFDFeatureHeader(fs, 2);
  FLASHDeconvFeatureFile::writeTopFDFeatures(spectra, mass_features, scan_rt_map, "in.mzML", fs, 2);
  fs.close();
}

std::vector<std::string> ms1_lines = readLines(ms1_out);
std::vector<std::string> ms2_lines = readLines(ms2_out);

START_SECTION(([EXTRA] TopFD feature header layout: 17 columns for MS2, 18 for MS1))
{
  ABORT_IF(ms2_lines.empty())
  std::vector<std::string> h2 = splitTabs(ms2_lines[0]);
  // TopPIC 1.8.x reads strs[16]; 16 columns is the crash.
  TEST_EQUAL(h2.size(), 17)
  ABORT_IF(h2.size() != 17)
  TEST_STRING_EQUAL(h2[12], "Precursor_neutral_monoisotopic_mass")
  TEST_STRING_EQUAL(h2[13], "Precursor_monoisotopic_mz")
  TEST_STRING_EQUAL(h2[14], "Precursor_average_mz")
  TEST_STRING_EQUAL(h2[15], "Precursor_charge")
  TEST_STRING_EQUAL(h2[16], "Precursor_intensity")

  // the _ms1.feature layout is unchanged at 18
  ABORT_IF(ms1_lines.empty())
  TEST_EQUAL(splitTabs(ms1_lines[0]).size(), 18)
}
END_SECTION

START_SECTION(([EXTRA] TopFD feature rows: one per traced MS1 target and minted precursor, one per MS2 spectrum with a precursor))
{
  // 2 traced MS1 targets + 1 minted synthetic row; f3 is MSn and is never written here
  TEST_EQUAL(ms1_lines.size(), 1 + 3)
  // one row per MS2 spectrum with a precursor
  TEST_EQUAL(ms2_lines.size(), 1 + 2)

  for (Size i = 1; i < ms2_lines.size(); ++i)
  {
    TEST_EQUAL(splitTabs(ms2_lines[i]).size(), 17)
  }
  for (Size i = 1; i < ms1_lines.size(); ++i)
  {
    TEST_EQUAL(splitTabs(ms1_lines[i]).size(), 18)
  }
}
END_SECTION

START_SECTION([EXTRA] a minted precursor reports its OWN payload rather than mass_features[id - 1])
{
  ABORT_IF(ms2_lines.size() != 3)
  std::vector<std::string> traced = splitTabs(ms2_lines[1]);
  std::vector<std::string> minted = splitTabs(ms2_lines[2]);
  ABORT_IF(traced.size() != 17 || minted.size() != 17)

  // Minting starts above EVERY feature (3), not above the MS1-target max (2).
  TEST_EQUAL(StringUtils::toInt32(traced[6]), 1)
  TEST_EQUAL(StringUtils::toInt32(minted[6]), 4)

  // The payload must come from the precursor peak group itself. The old writer took branch A and
  // reported f3 here: mass 9999.0 and apex time 3010/60 = 50.166667 min.
  TEST_REAL_SIMILAR(StringUtils::toDouble(minted[12]), 2450.0)
  TEST_REAL_SIMILAR(StringUtils::toDouble(minted[11]), kMs1Rt / 60.0)
  TEST_EQUAL(StringUtils::toInt32(minted[15]), 3)

  // The traced row still resolves through mass_features[0].
  TEST_REAL_SIMILAR(StringUtils::toDouble(traced[12]), 5000.0)
  TEST_REAL_SIMILAR(StringUtils::toDouble(traced[11]), 110.0 / 60.0)
  TEST_EQUAL(StringUtils::toInt32(traced[15]), 5)
}
END_SECTION

START_SECTION([EXTRA] precursor mass/mz identity and isotope ordering)
{
  ABORT_IF(ms2_lines.size() != 3)
  for (Size i = 1; i < ms2_lines.size(); ++i)
  {
    std::vector<std::string> f = splitTabs(ms2_lines[i]);
    ABORT_IF(f.size() != 17)
    const int z = StringUtils::toInt32(f[15]);
    TEST_NOT_EQUAL(z, 0)
    // TopPIC's own invariant: col 14 is col 13 expressed as an m/z at col 16's charge.
    TEST_REAL_SIMILAR(StringUtils::toDouble(f[13]), StringUtils::toDouble(f[12]) / z + Constants::PROTON_MASS_U)
  }

  // Traced row: Precursor_average_mz is the feature's average mass as an m/z, protons included,
  // and therefore sits ABOVE the monoisotopic m/z. Without the proton it sat below it on every row.
  std::vector<std::string> traced = splitTabs(ms2_lines[1]);
  TEST_REAL_SIMILAR(StringUtils::toDouble(traced[14]), (5000.0 + 0.6) / 5 + Constants::PROTON_MASS_U)
  TEST_EQUAL(StringUtils::toDouble(traced[14]) > StringUtils::toDouble(traced[13]), true)

  // _ms1.feature's Rep_average_mz is the same quantity and moves with it.
  ABORT_IF(ms1_lines.size() < 2)
  std::vector<std::string> f1_row = splitTabs(ms1_lines[1]);
  ABORT_IF(f1_row.size() != 18)
  TEST_REAL_SIMILAR(StringUtils::toDouble(f1_row[15]), (5000.0 + 0.6) / 5 + Constants::PROTON_MASS_U)
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
