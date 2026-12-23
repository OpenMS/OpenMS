// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Kyowon Jeong, Jihyung Kim $
// $Authors: Kyowon Jeong, Jihyung Kim $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/ANALYSIS/TOPDOWN/TopDownHelperClasses.h>
#include <algorithm>
#include <unordered_set>
///////////////////////////

using namespace OpenMS;
using namespace std;

typedef TopDownHelperClasses::MassFeature MassFeature;

START_TEST(TopDownHelperClasses, "$Id$")

START_SECTION([MassFeature] bool operator<(const MassFeature& a) const)
{
  MassFeature mf1, mf2;
  mf1.avg_mass = 10000.0;
  mf2.avg_mass = 15000.0;

  TEST_EQUAL(mf1 < mf2, true)
  TEST_EQUAL(mf2 < mf1, false)
}
END_SECTION

START_SECTION([MassFeature] bool operator>(const MassFeature& a) const)
{
  MassFeature mf1, mf2;
  mf1.avg_mass = 15000.0;
  mf2.avg_mass = 10000.0;

  TEST_EQUAL(mf1 > mf2, true)
  TEST_EQUAL(mf2 > mf1, false)
}
END_SECTION

START_SECTION([MassFeature] bool operator==(const MassFeature& other) const)
{
  MassFeature mf1, mf2, mf3;
  mf1.avg_mass = 10000.0;
  mf2.avg_mass = 10000.0;
  mf3.avg_mass = 10001.0;

  TEST_EQUAL(mf1 == mf2, true)
  TEST_EQUAL(mf1 == mf3, false)
}
END_SECTION

START_SECTION([MassFeature] member variables)
{
  MassFeature mf;

  // Test setting and accessing all member variables
  mf.index = 42;
  mf.iso_offset = 1;
  mf.scan_number = 100;
  mf.min_scan_number = 95;
  mf.max_scan_number = 105;
  mf.rep_charge = 10;
  mf.avg_mass = 15000.5;
  mf.min_charge = 5;
  mf.max_charge = 15;
  mf.charge_count = 11;
  mf.isotope_score = 0.95;
  mf.qscore = 0.85;
  mf.rep_mz = 1500.05;
  mf.is_decoy = false;
  mf.ms_level = 1;

  TEST_EQUAL(mf.index, 42)
  TEST_EQUAL(mf.iso_offset, 1)
  TEST_EQUAL(mf.scan_number, 100)
  TEST_EQUAL(mf.min_scan_number, 95)
  TEST_EQUAL(mf.max_scan_number, 105)
  TEST_EQUAL(mf.rep_charge, 10)
  TEST_REAL_SIMILAR(mf.avg_mass, 15000.5)
  TEST_EQUAL(mf.min_charge, 5)
  TEST_EQUAL(mf.max_charge, 15)
  TEST_EQUAL(mf.charge_count, 11)
  TEST_REAL_SIMILAR(mf.isotope_score, 0.95)
  TEST_REAL_SIMILAR(mf.qscore, 0.85)
  TEST_REAL_SIMILAR(mf.rep_mz, 1500.05)
  TEST_EQUAL(mf.is_decoy, false)
  TEST_EQUAL(mf.ms_level, 1)

  // Test per_charge_intensity and per_isotope_intensity vectors
  mf.per_charge_intensity.resize(20, 0.0f);
  mf.per_isotope_intensity.resize(10, 0.0f);
  mf.per_charge_intensity[10] = 5000.0f;
  mf.per_isotope_intensity[0] = 10000.0f;

  TEST_REAL_SIMILAR(mf.per_charge_intensity[10], 5000.0f)
  TEST_REAL_SIMILAR(mf.per_isotope_intensity[0], 10000.0f)
}
END_SECTION

START_SECTION([Integration] MassFeature sorting)
{
  // Create multiple MassFeatures and test sorting
  std::vector<MassFeature> features;

  MassFeature mf1, mf2, mf3;
  mf1.avg_mass = 15000.0;
  mf1.index = 1;
  mf2.avg_mass = 10000.0;
  mf2.index = 2;
  mf3.avg_mass = 20000.0;
  mf3.index = 3;

  features.push_back(mf1);
  features.push_back(mf2);
  features.push_back(mf3);

  // Sort by mass using operator<
  std::sort(features.begin(), features.end());

  TEST_REAL_SIMILAR(features[0].avg_mass, 10000.0)
  TEST_REAL_SIMILAR(features[1].avg_mass, 15000.0)
  TEST_REAL_SIMILAR(features[2].avg_mass, 20000.0)
}
END_SECTION

START_SECTION([MassFeature] std::hash)
{
  std::hash<MassFeature> hasher;

  // Test that equal objects have equal hashes
  MassFeature mf1, mf2;
  mf1.avg_mass = 10000.0;
  mf2.avg_mass = 10000.0;

  TEST_EQUAL(mf1 == mf2, true)
  TEST_EQUAL(hasher(mf1), hasher(mf2))

  // Test that different objects have different hashes (not guaranteed, but likely)
  MassFeature mf3;
  mf3.avg_mass = 15000.0;
  TEST_EQUAL(mf1 == mf3, false)
  TEST_NOT_EQUAL(hasher(mf1), hasher(mf3))

  // Test usability in unordered_set
  std::unordered_set<MassFeature> feature_set;
  feature_set.insert(mf1);
  feature_set.insert(mf2);  // Should not be added (equal to mf1)
  feature_set.insert(mf3);

  TEST_EQUAL(feature_set.size(), 2)
  TEST_EQUAL(feature_set.count(mf1), 1)
  TEST_EQUAL(feature_set.count(mf3), 1)
}
END_SECTION

START_SECTION(([TopDownHelperClasses::MassFeature] MassFeature default values))
{
  MassFeature mf;
  // Test that MassFeature can be default constructed
  MassFeature* mf_ptr = new MassFeature();
  MassFeature* mf_null_ptr = nullptr;
  TEST_NOT_EQUAL(mf_ptr, mf_null_ptr);
  delete mf_ptr;
}
END_SECTION

START_SECTION(([TopDownHelperClasses::MassFeature] bool operator<(const MassFeature &a) const))
{
  MassFeature mf1;
  MassFeature mf2;
  mf1.avg_mass = 1000.0;
  mf2.avg_mass = 2000.0;
  TEST_EQUAL(mf1 < mf2, true);
  TEST_EQUAL(mf2 < mf1, false);

  // Test equal masses
  mf2.avg_mass = 1000.0;
  TEST_EQUAL(mf1 < mf2, false);
}
END_SECTION

START_SECTION(([TopDownHelperClasses::MassFeature] bool operator>(const MassFeature &a) const))
{
  MassFeature mf1;
  MassFeature mf2;
  mf1.avg_mass = 2000.0;
  mf2.avg_mass = 1000.0;
  TEST_EQUAL(mf1 > mf2, true);
  TEST_EQUAL(mf2 > mf1, false);

  // Test equal masses
  mf2.avg_mass = 2000.0;
  TEST_EQUAL(mf1 > mf2, false);
}
END_SECTION

START_SECTION(([TopDownHelperClasses::MassFeature] bool operator==(const MassFeature &other) const))
{
  MassFeature mf1;
  MassFeature mf2;
  mf1.avg_mass = 1000.0;
  mf2.avg_mass = 1000.0;
  TEST_EQUAL(mf1 == mf2, true);

  mf2.avg_mass = 2000.0;
  TEST_EQUAL(mf1 == mf2, false);
}
END_SECTION

START_SECTION(([TopDownHelperClasses::MassFeature] member variables))
{
  MassFeature mf;
  // Test setting and getting member variables
  mf.index = 42;
  mf.iso_offset = 1;
  mf.scan_number = 100;
  mf.min_scan_number = 90;
  mf.max_scan_number = 110;
  mf.rep_charge = 5;
  mf.avg_mass = 15000.0;
  mf.min_charge = 3;
  mf.max_charge = 10;
  mf.charge_count = 8;
  mf.isotope_score = 0.95;
  mf.qscore = 0.88;
  mf.rep_mz = 1500.5;
  mf.is_decoy = false;
  mf.ms_level = 1;

  TEST_EQUAL(mf.index, 42);
  TEST_EQUAL(mf.iso_offset, 1);
  TEST_EQUAL(mf.scan_number, 100);
  TEST_EQUAL(mf.min_scan_number, 90);
  TEST_EQUAL(mf.max_scan_number, 110);
  TEST_EQUAL(mf.rep_charge, 5);
  TEST_REAL_SIMILAR(mf.avg_mass, 15000.0);
  TEST_EQUAL(mf.min_charge, 3);
  TEST_EQUAL(mf.max_charge, 10);
  TEST_EQUAL(mf.charge_count, 8);
  TEST_REAL_SIMILAR(mf.isotope_score, 0.95);
  TEST_REAL_SIMILAR(mf.qscore, 0.88);
  TEST_REAL_SIMILAR(mf.rep_mz, 1500.5);
  TEST_EQUAL(mf.is_decoy, false);
  TEST_EQUAL(mf.ms_level, 1);

  // Test per_charge_intensity and per_isotope_intensity vectors
  mf.per_charge_intensity = {100.0f, 200.0f, 300.0f};
  mf.per_isotope_intensity = {50.0f, 100.0f, 75.0f, 25.0f};
  TEST_EQUAL(mf.per_charge_intensity.size(), 3);
  TEST_EQUAL(mf.per_isotope_intensity.size(), 4);
  TEST_REAL_SIMILAR(mf.per_charge_intensity[1], 200.0f);
  TEST_REAL_SIMILAR(mf.per_isotope_intensity[2], 75.0f);
}
END_SECTION

END_TEST
