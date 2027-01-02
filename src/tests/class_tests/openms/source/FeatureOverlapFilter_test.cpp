// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Marc Sturm, Chris Bielow, Clemens Groepl $
// --------------------------------------------------------------------------


#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

#include <OpenMS/PROCESSING/FEATURE/FeatureOverlapFilter.h>
#include <OpenMS/CONCEPT/Constants.h>

#include <algorithm>

///////////////////////////

using namespace std;
using namespace OpenMS;

///////////////////////////

// Helper function to create a simple feature with position, intensity, and charge
Feature createTestFeature(double rt, double mz, double intensity, int charge = 2)
{
  Feature f;
  f.setRT(rt);
  f.setMZ(mz);
  f.setIntensity(intensity);
  f.setCharge(charge);
  // Add a simple convex hull for the feature
  std::vector<ConvexHull2D> hulls(1);
  hulls[0].addPoint(DPosition<2>(rt - 1.0, mz - 0.01));
  hulls[0].addPoint(DPosition<2>(rt + 1.0, mz - 0.01));
  hulls[0].addPoint(DPosition<2>(rt + 1.0, mz + 0.01));
  hulls[0].addPoint(DPosition<2>(rt - 1.0, mz + 0.01));
  f.setConvexHulls(hulls);
  return f;
}

// Helper: add a mass trace (subordinate) that has the given intensity from rt_min to rt_max.
// As written by MRMFeatureFinderScoring, the hull of the subordinate holds (RT, intensity) points;
// the m/z range of the trace is that of the feature level hull with the same index.
void addTestTrace(Feature& f, double rt_min, double rt_max, double intensity)
{
  ConvexHull2D trace;
  trace.setHullPoints({DPosition<2>(rt_min, intensity), DPosition<2>(rt_max, intensity)});
  Feature sub;
  sub.setConvexHulls({trace});
  f.getSubordinates().push_back(sub);
}

/////////////////////////////////////////////////////////////

// Helper: a peptide identification with one hit
PeptideIdentification createTestPepID(const std::string& seq, double score)
{
  PeptideIdentification pid;
  pid.setScoreType("q-value");
  pid.setHigherScoreBetter(false);
  PeptideHit hit;
  hit.setSequence(AASequence::fromString(seq));
  hit.setScore(score);
  hit.setCharge(2);
  pid.insertHit(hit);
  return pid;
}

START_TEST(FeatureOverlapFilter, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////


START_SECTION((Filter FeatureMap))
  //feature with convex hulls
  Feature feature1;
  feature1.getPosition()[0] = 5.25;
  feature1.getPosition()[1] = 1.5;
  feature1.setIntensity(0.5f);
  feature1.setOverallQuality(8);
  std::vector< ConvexHull2D > hulls(1);
  hulls[0].addPoint(DPosition<2>(-1.0,2.0));
  hulls[0].addPoint(DPosition<2>(4.0,1.2));
  hulls[0].addPoint(DPosition<2>(5.0,3.123));
  feature1.setConvexHulls(hulls);

  Feature feature2;
  feature2.getPosition()[0] = 5.25;
  feature2.getPosition()[1] = 1.5;
  feature2.setIntensity(0.5f);
  feature2.setOverallQuality(10);
  std::vector< ConvexHull2D > hulls2(1);
  hulls2[0].addPoint(DPosition<2>(-1.0,2.0));
  hulls2[0].addPoint(DPosition<2>(4.0,1.2));
  hulls2[0].addPoint(DPosition<2>(5.5,3.123));
  feature2.setConvexHulls(hulls2);

  Feature feature3;
  feature3.getPosition()[0] = 5.25;
  feature3.getPosition()[1] = 1.5;
  feature3.setIntensity(0.5f);
  feature3.setOverallQuality(7);
  std::vector< ConvexHull2D > hulls3(1);
  hulls3[0].addPoint(DPosition<2>(4.5,2.0));
  hulls3[0].addPoint(DPosition<2>(10,1.2));
  hulls3[0].addPoint(DPosition<2>(10,3.123));
  feature3.setConvexHulls(hulls3);

  Feature feature4;
  feature4.getPosition()[0] = 20.;
  feature4.getPosition()[1] = 10.;
  feature4.setIntensity(0.5f);
  feature4.setOverallQuality(7);
  std::vector< ConvexHull2D > hulls4(1);
  hulls4[0].addPoint(DPosition<2>(20,5));
  hulls4[0].addPoint(DPosition<2>(22,10));
  hulls4[0].addPoint(DPosition<2>(22,14));
  feature4.setConvexHulls(hulls4);

  Feature feature5;
  feature5.getPosition()[0] = 20.;
  feature5.getPosition()[1] = 11.;
  feature5.setIntensity(0.5f);
  feature5.setOverallQuality(0.);
  std::vector< ConvexHull2D > hulls5(1);
  hulls5[0].addPoint(DPosition<2>(20,12.));
  hulls5[0].addPoint(DPosition<2>(21,16.));
  hulls5[0].addPoint(DPosition<2>(21,18.));
  feature5.setConvexHulls(hulls5);

  FeatureMap fmap;
  fmap.emplace_back(feature1);
  fmap.emplace_back(feature2);
  fmap.emplace_back(feature3);
  fmap.emplace_back(feature4);
  fmap.emplace_back(feature5);

  fmap.updateRanges();
  for (auto& f : fmap)
  {
    f.ensureUniqueId();
  }
  
  FeatureOverlapFilter::filter(fmap, 
    [](const Feature& left, const Feature& right){ return left.getOverallQuality() > right.getOverallQuality(); }, 
    [](const Feature&, const Feature&) { return true; },
    false);

  TEST_EQUAL(fmap[0].getOverallQuality(), 10)
  TEST_EQUAL(fmap[1].getOverallQuality(), 7)

END_SECTION

START_SECTION((Filter empty FeatureMap))
{
  // an empty map has no m/z and RT range to build the search tree from: there is nothing to filter
  // (e.g. FeatureFinderMetaboIdent on a run without signal for any of its targets)
  FeatureMap fmap;
  FeatureOverlapFilter::filter(fmap); // trace level
  TEST_TRUE(fmap.empty())

  FeatureOverlapFilter::filter(fmap,
    [](const Feature& left, const Feature& right){ return left.getOverallQuality() > right.getOverallQuality(); },
    [](const Feature&, const Feature&) { return true; },
    false); // convex hulls
  TEST_TRUE(fmap.empty())

  FeatureOverlapFilter::mergeOverlappingFeatures(fmap, 5.0, 0.05); // centroids
  TEST_TRUE(fmap.empty())
}
END_SECTION

START_SECTION((Filter FeatureMap at trace level, features without mass traces))
{
  // The convex hulls of 'best' and 'other' overlap (RT 99 - 101 and 100 - 102), the one of 'distant' is elsewhere.
  Feature best = createTestFeature(100.0, 500.0, 1000.0);
  best.setOverallQuality(3);
  Feature other = createTestFeature(101.0, 500.0, 1000.0);
  other.setOverallQuality(2);
  Feature distant = createTestFeature(200.0, 600.0, 1000.0);
  distant.setOverallQuality(1);

  // filter with the default settings (trace level) and return the qualities of the remaining features
  auto filterDefault = [&distant](const Feature& f1, const Feature& f2)
  {
    FeatureMap fmap;
    fmap.push_back(f1);
    fmap.push_back(f2);
    fmap.push_back(distant);
    for (Size i = 0; i < fmap.size(); ++i) fmap[i].setUniqueId(i + 1);
    FeatureOverlapFilter::filter(fmap);
    std::vector<double> qualities;
    for (const auto& f : fmap) qualities.push_back(f.getOverallQuality());
    return qualities;
  };
  const std::vector<double> all{3, 2, 1};
  const std::vector<double> without_other{3, 1};

  Feature best_traces = best;
  addTestTrace(best_traces, 99.0, 99.5, 100.0);
  Feature other_traces = other;
  addTestTrace(other_traces, 101.5, 102.0, 100.0);
  Feature other_no_signal = other;
  addTestTrace(other_no_signal, 100.0, 102.0, 0.0);

  // both features have traces: these decide, and they do not overlap
  TEST_TRUE(filterDefault(best_traces, other_traces) == all)
  // without trace bounds for both features, the overlap of the convex hulls decides:
  TEST_TRUE(filterDefault(best, other) == without_other)                  // no traces at all
  TEST_TRUE(filterDefault(best_traces, other) == without_other)           // only the better feature has traces
  TEST_TRUE(filterDefault(best, other_traces) == without_other)           // only the worse feature has traces
  TEST_TRUE(filterDefault(best_traces, other_no_signal) == without_other) // a trace, but without signal

  // the m/z range of a trace is that of the feature level hull with the same index: traces without one are ignored
  Feature other_extra_trace = other_traces;
  addTestTrace(other_extra_trace, 99.0, 102.0, 100.0); // would overlap with the trace of 'best_traces'
  TEST_TRUE(filterDefault(best_traces, other_extra_trace) == all)
}
END_SECTION

START_SECTION((Filter FeatureMap, features without convex hulls))
{
  // filter at trace level or with convex hulls only and return the qualities of the remaining features
  auto filterQualities = [](FeatureMap fmap, bool trace_level)
  {
    for (Size i = 0; i < fmap.size(); ++i) fmap[i].setUniqueId(i + 1);
    FeatureOverlapFilter::filter(fmap,
      [](const Feature& left, const Feature& right){ return left.getOverallQuality() > right.getOverallQuality(); },
      [](const Feature&, const Feature&) { return true; },
      trace_level);
    std::vector<double> qualities;
    for (const auto& f : fmap) qualities.push_back(f.getOverallQuality());
    return qualities;
  };

  // three distant features without convex hulls, and the same with subordinates (e.g. from OpenSWATH)
  FeatureMap no_hulls;
  for (int i = 0; i < 3; ++i)
  {
    Feature f = createTestFeature(100.0 + 1000.0 * i, 500.0 + 20.0 * i, 1000.0);
    f.setOverallQuality(3 - i);
    f.getConvexHulls().clear();
    no_hulls.push_back(f);
  }
  FeatureMap no_hulls_traces = no_hulls;
  for (auto& f : no_hulls_traces) addTestTrace(f, f.getRT() - 1.0, f.getRT() + 1.0, 100.0);

  // a better feature with convex hull at the position of the second one
  Feature with_hull = createTestFeature(1100.0, 520.0, 1000.0);
  with_hull.setOverallQuality(4);
  addTestTrace(with_hull, 1099.0, 1101.0, 100.0);

  for (bool trace_level : {true, false})
  {
    for (FeatureMap fmap : {no_hulls, no_hulls_traces})
    {
      // features without convex hulls do not overlap with distant features ...
      TEST_TRUE(filterQualities(fmap, trace_level) == (std::vector<double>{3, 2, 1}))
      // ... but with a feature whose convex hull contains their position
      fmap.push_back(with_hull);
      TEST_TRUE(filterQualities(fmap, trace_level) == (std::vector<double>{4, 3, 1}))
      // ... and with each other at the same position
      fmap.pop_back();
      fmap.push_back(fmap[0]);
      fmap.back().setOverallQuality(5);
      TEST_TRUE(filterQualities(fmap, trace_level) == (std::vector<double>{5, 2, 1}))
    }
  }
}
END_SECTION

START_SECTION(mergeOverlappingFeatures - basic merging with SUM intensity)
{
  FeatureMap fmap;

  // Two overlapping features (within 5.0 RT and 0.05 mz tolerance)
  Feature f1 = createTestFeature(100.0, 500.0, 1000.0, 2);
  Feature f2 = createTestFeature(102.0, 500.02, 500.0, 2);  // within tolerance
  // One non-overlapping feature
  Feature f3 = createTestFeature(200.0, 600.0, 800.0, 2);

  fmap.push_back(f1);
  fmap.push_back(f2);
  fmap.push_back(f3);

  for (auto& f : fmap) f.ensureUniqueId();

  FeatureOverlapFilter::mergeOverlappingFeatures(fmap, 5.0, 0.05, true, false,
                                                  MergeIntensityMode::SUM, true);

  // Should have 2 features: one merged (f1+f2) and one separate (f3)
  TEST_EQUAL(fmap.size(), 2)

  // Find the merged feature (higher intensity, should be sum of 1000 + 500 = 1500)
  bool found_merged = false;
  bool found_separate = false;
  for (const auto& f : fmap)
  {
    if (std::abs(f.getIntensity() - 1500.0) < 0.01)
    {
      found_merged = true;
      // Check meta values were written
      TEST_EQUAL(f.metaValueExists("merged_centroid_rts"), true)
      TEST_EQUAL(f.metaValueExists("merged_centroid_mzs"), true)
      std::vector<double> merged_rts = f.getMetaValue("merged_centroid_rts");
      TEST_EQUAL(merged_rts.size(), 2)
    }
    if (std::abs(f.getIntensity() - 800.0) < 0.01)
    {
      found_separate = true;
      // Non-merged feature should not have merge meta values
      TEST_EQUAL(f.metaValueExists("merged_centroid_rts"), false)
    }
  }
  TEST_EQUAL(found_merged, true)
  TEST_EQUAL(found_separate, true)
}
END_SECTION

START_SECTION(mergeOverlappingFeatures - MAX intensity mode)
{
  FeatureMap fmap;

  Feature f1 = createTestFeature(100.0, 500.0, 1000.0, 2);
  Feature f2 = createTestFeature(102.0, 500.02, 500.0, 2);

  fmap.push_back(f1);
  fmap.push_back(f2);

  for (auto& f : fmap) f.ensureUniqueId();

  FeatureOverlapFilter::mergeOverlappingFeatures(fmap, 5.0, 0.05, true, false,
                                                  MergeIntensityMode::MAX, true);

  TEST_EQUAL(fmap.size(), 1)
  // MAX mode should keep 1000.0 (the maximum)
  TEST_REAL_SIMILAR(fmap[0].getIntensity(), 1000.0)
}
END_SECTION

START_SECTION(mergeOverlappingFeatures - require_same_charge)
{
  FeatureMap fmap;

  // Two features at same position but different charges
  Feature f1 = createTestFeature(100.0, 500.0, 1000.0, 2);
  Feature f2 = createTestFeature(101.0, 500.01, 500.0, 3);  // different charge

  fmap.push_back(f1);
  fmap.push_back(f2);

  for (auto& f : fmap) f.ensureUniqueId();

  // With require_same_charge=true, features should NOT merge
  FeatureOverlapFilter::mergeOverlappingFeatures(fmap, 5.0, 0.05, true, false,
                                                  MergeIntensityMode::SUM, true);

  TEST_EQUAL(fmap.size(), 2)

  // Reset and test with require_same_charge=false
  fmap.clear();
  f1 = createTestFeature(100.0, 500.0, 1000.0, 2);
  f2 = createTestFeature(101.0, 500.01, 500.0, 3);
  fmap.push_back(f1);
  fmap.push_back(f2);
  for (auto& f : fmap) f.ensureUniqueId();

  FeatureOverlapFilter::mergeOverlappingFeatures(fmap, 5.0, 0.05, false, false,
                                                  MergeIntensityMode::SUM, true);

  // With require_same_charge=false, features SHOULD merge
  TEST_EQUAL(fmap.size(), 1)
  TEST_REAL_SIMILAR(fmap[0].getIntensity(), 1500.0)
}
END_SECTION

START_SECTION(mergeOverlappingFeatures - require_same_im with FAIMS_CV)
{
  FeatureMap fmap;

  // Two features with different FAIMS CV values
  Feature f1 = createTestFeature(100.0, 500.0, 1000.0, 2);
  f1.setMetaValue(Constants::UserParam::FAIMS_CV, -45.0);
  Feature f2 = createTestFeature(101.0, 500.01, 500.0, 2);
  f2.setMetaValue(Constants::UserParam::FAIMS_CV, -60.0);  // different CV

  fmap.push_back(f1);
  fmap.push_back(f2);

  for (auto& f : fmap) f.ensureUniqueId();

  // With require_same_im=true, features should NOT merge (different CVs)
  FeatureOverlapFilter::mergeOverlappingFeatures(fmap, 5.0, 0.05, true, true,
                                                  MergeIntensityMode::SUM, true);

  TEST_EQUAL(fmap.size(), 2)

  // Reset and test with require_same_im=false
  fmap.clear();
  f1 = createTestFeature(100.0, 500.0, 1000.0, 2);
  f1.setMetaValue(Constants::UserParam::FAIMS_CV, -45.0);
  f2 = createTestFeature(101.0, 500.01, 500.0, 2);
  f2.setMetaValue(Constants::UserParam::FAIMS_CV, -60.0);
  fmap.push_back(f1);
  fmap.push_back(f2);
  for (auto& f : fmap) f.ensureUniqueId();

  FeatureOverlapFilter::mergeOverlappingFeatures(fmap, 5.0, 0.05, true, false,
                                                  MergeIntensityMode::SUM, true);

  // With require_same_im=false, features SHOULD merge
  TEST_EQUAL(fmap.size(), 1)
  TEST_REAL_SIMILAR(fmap[0].getIntensity(), 1500.0)

  // Check FAIMS CV values were collected
  TEST_EQUAL(fmap[0].metaValueExists("merged_centroid_IMs"), true)
  std::vector<double> merged_ims = fmap[0].getMetaValue("merged_centroid_IMs");
  TEST_EQUAL(merged_ims.size(), 2)
  TEST_EQUAL(fmap[0].getMetaValue("FAIMS_merge_count"), 2)
}
END_SECTION

START_SECTION(mergeOverlappingFeatures - require_same_im with same FAIMS_CV)
{
  FeatureMap fmap;

  // Two features with same FAIMS CV values
  Feature f1 = createTestFeature(100.0, 500.0, 1000.0, 2);
  f1.setMetaValue(Constants::UserParam::FAIMS_CV, -45.0);
  Feature f2 = createTestFeature(101.0, 500.01, 500.0, 2);
  f2.setMetaValue(Constants::UserParam::FAIMS_CV, -45.0);  // same CV

  fmap.push_back(f1);
  fmap.push_back(f2);

  for (auto& f : fmap) f.ensureUniqueId();

  // With require_same_im=true, features SHOULD merge (same CVs)
  FeatureOverlapFilter::mergeOverlappingFeatures(fmap, 5.0, 0.05, true, true,
                                                  MergeIntensityMode::SUM, true);

  TEST_EQUAL(fmap.size(), 1)
  TEST_REAL_SIMILAR(fmap[0].getIntensity(), 1500.0)
}
END_SECTION

START_SECTION(mergeOverlappingFeatures - features without FAIMS_CV)
{
  FeatureMap fmap;

  // Two features without FAIMS CV (should merge when require_same_im=true)
  Feature f1 = createTestFeature(100.0, 500.0, 1000.0, 2);
  Feature f2 = createTestFeature(101.0, 500.01, 500.0, 2);

  fmap.push_back(f1);
  fmap.push_back(f2);

  for (auto& f : fmap) f.ensureUniqueId();

  // Both without FAIMS_CV should be treated as same group
  FeatureOverlapFilter::mergeOverlappingFeatures(fmap, 5.0, 0.05, true, true,
                                                  MergeIntensityMode::SUM, true);

  TEST_EQUAL(fmap.size(), 1)
  TEST_REAL_SIMILAR(fmap[0].getIntensity(), 1500.0)
  // No FAIMS CV meta values should be present
  TEST_EQUAL(fmap[0].metaValueExists("merged_centroid_IMs"), false)
  TEST_EQUAL(fmap[0].metaValueExists("FAIMS_merge_count"), false)
}
END_SECTION

START_SECTION(mergeOverlappingFeatures - mixed FAIMS_CV presence with require_same_im)
{
  FeatureMap fmap;

  // One feature with FAIMS CV, one without
  Feature f1 = createTestFeature(100.0, 500.0, 1000.0, 2);
  f1.setMetaValue(Constants::UserParam::FAIMS_CV, -45.0);
  Feature f2 = createTestFeature(101.0, 500.01, 500.0, 2);
  // f2 has no FAIMS_CV

  fmap.push_back(f1);
  fmap.push_back(f2);

  for (auto& f : fmap) f.ensureUniqueId();

  // With require_same_im=true, features should NOT merge (one has CV, one doesn't)
  FeatureOverlapFilter::mergeOverlappingFeatures(fmap, 5.0, 0.05, true, true,
                                                  MergeIntensityMode::SUM, true);

  TEST_EQUAL(fmap.size(), 2)
}
END_SECTION

START_SECTION(mergeOverlappingFeatures - write_meta_values=false)
{
  FeatureMap fmap;

  Feature f1 = createTestFeature(100.0, 500.0, 1000.0, 2);
  f1.setMetaValue(Constants::UserParam::FAIMS_CV, -45.0);
  Feature f2 = createTestFeature(101.0, 500.01, 500.0, 2);
  f2.setMetaValue(Constants::UserParam::FAIMS_CV, -60.0);

  fmap.push_back(f1);
  fmap.push_back(f2);

  for (auto& f : fmap) f.ensureUniqueId();

  // With write_meta_values=false, no merge tracking meta values should be written
  FeatureOverlapFilter::mergeOverlappingFeatures(fmap, 5.0, 0.05, true, false,
                                                  MergeIntensityMode::SUM, false);

  TEST_EQUAL(fmap.size(), 1)
  TEST_REAL_SIMILAR(fmap[0].getIntensity(), 1500.0)
  // No meta values should be present
  TEST_EQUAL(fmap[0].metaValueExists("merged_centroid_rts"), false)
  TEST_EQUAL(fmap[0].metaValueExists("merged_centroid_mzs"), false)
  TEST_EQUAL(fmap[0].metaValueExists("merged_centroid_IMs"), false)
  TEST_EQUAL(fmap[0].metaValueExists("FAIMS_merge_count"), false)
}
END_SECTION

START_SECTION(mergeOverlappingFeatures - no merge when outside tolerance)
{
  FeatureMap fmap;

  // Two features outside the tolerance
  Feature f1 = createTestFeature(100.0, 500.0, 1000.0, 2);
  Feature f2 = createTestFeature(110.0, 500.0, 500.0, 2);  // 10 seconds apart (> 5.0 tolerance)

  fmap.push_back(f1);
  fmap.push_back(f2);

  for (auto& f : fmap) f.ensureUniqueId();

  FeatureOverlapFilter::mergeOverlappingFeatures(fmap, 5.0, 0.05, true, false,
                                                  MergeIntensityMode::SUM, true);

  // Features should NOT merge (outside RT tolerance)
  TEST_EQUAL(fmap.size(), 2)
}
END_SECTION

START_SECTION(mergeOverlappingFeatures - multiple features merging)
{
  FeatureMap fmap;

  // Three features that should all merge together
  Feature f1 = createTestFeature(100.0, 500.0, 1000.0, 2);
  Feature f2 = createTestFeature(101.0, 500.01, 500.0, 2);
  Feature f3 = createTestFeature(102.0, 500.02, 300.0, 2);

  fmap.push_back(f1);
  fmap.push_back(f2);
  fmap.push_back(f3);

  for (auto& f : fmap) f.ensureUniqueId();

  FeatureOverlapFilter::mergeOverlappingFeatures(fmap, 5.0, 0.05, true, false,
                                                  MergeIntensityMode::SUM, true);

  TEST_EQUAL(fmap.size(), 1)
  // All three intensities summed
  TEST_REAL_SIMILAR(fmap[0].getIntensity(), 1800.0)

  // Check all three positions were collected
  std::vector<double> merged_rts = fmap[0].getMetaValue("merged_centroid_rts");
  TEST_EQUAL(merged_rts.size(), 3)
}
END_SECTION

START_SECTION(mergeFAIMSFeatures - only merges features with different FAIMS_CV)
{
  FeatureMap fmap;

  // Two FAIMS features with DIFFERENT CVs - should merge
  Feature f1 = createTestFeature(100.0, 500.0, 1000.0, 2);
  f1.setMetaValue(Constants::UserParam::FAIMS_CV, -45.0);
  Feature f2 = createTestFeature(101.0, 500.01, 500.0, 2);
  f2.setMetaValue(Constants::UserParam::FAIMS_CV, -60.0);  // Different CV

  // Two non-FAIMS features at same location - should NOT merge
  Feature f3 = createTestFeature(100.5, 500.005, 800.0, 2);
  Feature f4 = createTestFeature(101.5, 500.015, 400.0, 2);

  fmap.push_back(f1);
  fmap.push_back(f2);
  fmap.push_back(f3);
  fmap.push_back(f4);

  for (auto& f : fmap) f.ensureUniqueId();

  FeatureOverlapFilter::mergeFAIMSFeatures(fmap, 5.0, 0.05);

  // Should have 3 features: 1 merged FAIMS + 2 separate non-FAIMS
  TEST_EQUAL(fmap.size(), 3)

  // Check that FAIMS features were merged
  int faims_count = 0;
  int non_faims_count = 0;
  for (const auto& f : fmap)
  {
    if (f.metaValueExists("merged_centroid_IMs") || f.metaValueExists(Constants::UserParam::FAIMS_CV))
    {
      faims_count++;
      if (f.metaValueExists("merged_centroid_IMs"))
      {
        // This is the merged feature
        TEST_REAL_SIMILAR(f.getIntensity(), 1500.0)
      }
    }
    else
    {
      non_faims_count++;
    }
  }
  TEST_EQUAL(faims_count, 1)  // One merged FAIMS feature
  TEST_EQUAL(non_faims_count, 2)  // Two untouched non-FAIMS features
}
END_SECTION

START_SECTION(mergeFAIMSFeatures - does NOT merge features with same FAIMS_CV)
{
  FeatureMap fmap;

  // Two FAIMS features with SAME CV - should NOT merge (different analytes)
  Feature f1 = createTestFeature(100.0, 500.0, 1000.0, 2);
  f1.setMetaValue(Constants::UserParam::FAIMS_CV, -45.0);
  Feature f2 = createTestFeature(101.0, 500.01, 500.0, 2);
  f2.setMetaValue(Constants::UserParam::FAIMS_CV, -45.0);  // Same CV

  fmap.push_back(f1);
  fmap.push_back(f2);

  for (auto& f : fmap) f.ensureUniqueId();

  FeatureOverlapFilter::mergeFAIMSFeatures(fmap, 5.0, 0.05);

  // Should still have 2 features - same CV features are not merged
  TEST_EQUAL(fmap.size(), 2)
  TEST_REAL_SIMILAR(fmap[0].getIntensity(), 1000.0)
  TEST_REAL_SIMILAR(fmap[1].getIntensity(), 500.0)

  // Neither should have merge meta values
  TEST_EQUAL(fmap[0].metaValueExists("merged_centroid_IMs"), false)
  TEST_EQUAL(fmap[1].metaValueExists("merged_centroid_IMs"), false)
}
END_SECTION

START_SECTION(mergeFAIMSFeatures - no-op on non-FAIMS data)
{
  FeatureMap fmap;

  // Two non-FAIMS features at same location
  Feature f1 = createTestFeature(100.0, 500.0, 1000.0, 2);
  Feature f2 = createTestFeature(101.0, 500.01, 500.0, 2);

  fmap.push_back(f1);
  fmap.push_back(f2);

  for (auto& f : fmap) f.ensureUniqueId();

  FeatureOverlapFilter::mergeFAIMSFeatures(fmap, 5.0, 0.05);

  // Should still have 2 features - no merging on non-FAIMS data
  TEST_EQUAL(fmap.size(), 2)
  TEST_REAL_SIMILAR(fmap[0].getIntensity(), 1000.0)
  TEST_REAL_SIMILAR(fmap[1].getIntensity(), 500.0)
}
END_SECTION

START_SECTION(mergeFAIMSFeatures - features without unique ids)
{
  // FeatureFinderCentroided merges before it assigns unique ids, so all ids are 0
  FeatureMap fmap;
  Feature f1 = createTestFeature(100.0, 500.0, 1000.0, 2);
  f1.setMetaValue(Constants::UserParam::FAIMS_CV, -45.0);
  Feature f2 = createTestFeature(101.0, 500.01, 500.0, 2);
  f2.setMetaValue(Constants::UserParam::FAIMS_CV, -60.0); // same analyte, other CV: merged into f1
  Feature f3 = createTestFeature(300.0, 800.0, 700.0, 2);
  f3.setMetaValue(Constants::UserParam::FAIMS_CV, -45.0); // unrelated analyte: kept
  fmap.push_back(f1);
  fmap.push_back(f2);
  fmap.push_back(f3);
  TEST_EQUAL(fmap[0].getUniqueId(), 0)

  FeatureOverlapFilter::mergeFAIMSFeatures(fmap, 5.0, 0.05);

  TEST_EQUAL(fmap.size(), 2)
  double merged_intensity = 0.0, other_rt = 0.0;
  for (const auto& f : fmap)
  {
    if (f.metaValueExists("merged_centroid_IMs")) merged_intensity = f.getIntensity();
    else other_rt = f.getRT();
  }
  TEST_REAL_SIMILAR(merged_intensity, 1500.0)
  TEST_REAL_SIMILAR(other_rt, 300.0)
}
END_SECTION

START_SECTION(mergeFAIMSFeatures - one analyte at three and four CVs)
{
  // the usual FAIMS DDA setup: an analyte detected at every CV of the run is merged into one feature
  for (Size n_cv : {3, 4})
  {
    FeatureMap fmap;
    const std::vector<double> cvs{-45.0, -55.0, -65.0, -75.0};
    const std::vector<double> intensities{1000.0, 800.0, 600.0, 400.0};
    for (Size i = 0; i < n_cv; ++i)
    {
      Feature f = createTestFeature(100.0, 500.0, intensities[i], 2);
      f.setMetaValue(Constants::UserParam::FAIMS_CV, cvs[i]);
      fmap.push_back(f);
    }
    for (auto& f : fmap) f.ensureUniqueId();

    FeatureOverlapFilter::mergeFAIMSFeatures(fmap, 5.0, 0.05);

    TEST_EQUAL(fmap.size(), 1)
    TEST_REAL_SIMILAR(fmap[0].getIntensity(), n_cv == 3 ? 2400.0 : 2800.0)
    TEST_EQUAL(fmap[0].metaValueExists(Constants::UserParam::FAIMS_CV), false)
    TEST_EQUAL(int(fmap[0].getMetaValue("FAIMS_merge_count")), int(n_cv))
    std::vector<double> merged = fmap[0].getMetaValue("merged_centroid_IMs").toDoubleList();
    std::sort(merged.begin(), merged.end());
    TEST_EQUAL(merged.size(), n_cv)
    TEST_REAL_SIMILAR(merged.back(), -45.0)
  }
}
END_SECTION

START_SECTION(mergeFAIMSFeatures - each feature is merged at most once)
{
  // A ~ B and B ~ C overlap, A and C do not: B goes into A only, C stays (no intensity counted twice)
  FeatureMap fmap;
  Feature a = createTestFeature(100.0, 500.0, 1000.0, 2);
  a.setMetaValue(Constants::UserParam::FAIMS_CV, -45.0);
  Feature b = createTestFeature(104.0, 500.0, 800.0, 2);
  b.setMetaValue(Constants::UserParam::FAIMS_CV, -55.0);
  Feature c = createTestFeature(108.0, 500.0, 600.0, 2);
  c.setMetaValue(Constants::UserParam::FAIMS_CV, -45.0);
  fmap.push_back(a);
  fmap.push_back(b);
  fmap.push_back(c);
  for (auto& f : fmap) f.ensureUniqueId();

  FeatureOverlapFilter::mergeFAIMSFeatures(fmap, 5.0, 0.05);

  TEST_EQUAL(fmap.size(), 2)
  double total = 0.0;
  for (const auto& f : fmap) total += f.getIntensity();
  TEST_REAL_SIMILAR(total, 2400.0)
}
END_SECTION

START_SECTION(mergeFAIMSFeatures - identifications)
{
  auto identified = [](double intensity, double cv, const std::string& sequence)
  {
    Feature f = createTestFeature(100.0, 500.0, intensity, 2);
    f.setMetaValue(Constants::UserParam::FAIMS_CV, cv);
    PeptideIdentification pep_id;
    pep_id.setSpectrumReference("scan=" + StringUtils::toStr(int(-cv))); // an MS2 spectrum at this CV
    pep_id.insertHit(PeptideHit(1.0, 1, 2, AASequence::fromString(sequence)));
    f.getPeptideIdentifications().push_back(pep_id);
    f.ensureUniqueId();
    return f;
  };

  // the same peptide at two CVs: merged, with the identifications of both
  FeatureMap same;
  same.push_back(identified(1000.0, -45.0, "PEPTIDEK"));
  same.push_back(identified(500.0, -55.0, "PEPTIDEK"));
  FeatureOverlapFilter::mergeFAIMSFeatures(same, 5.0, 0.05);
  TEST_EQUAL(same.size(), 1)
  TEST_REAL_SIMILAR(same[0].getIntensity(), 1500.0)
  TEST_EQUAL(same[0].getPeptideIdentifications().size(), 2)

  // different peptides within the tolerances (e.g. near-isobaric): not merged
  FeatureMap different;
  different.push_back(identified(1000.0, -45.0, "LTSENPIDLVR"));
  different.push_back(identified(500.0, -55.0, "VSADAPLELVSR"));
  FeatureOverlapFilter::mergeFAIMSFeatures(different, 5.0, 0.05);
  TEST_EQUAL(different.size(), 2)
  TEST_REAL_SIMILAR(different[0].getIntensity() + different[1].getIntensity(), 1500.0)

  // an identification without a CV is given to the features of every CV: the merged feature keeps it once
  // (here also without m/z, i.e. NaN, as from an idXML that has none)
  PeptideIdentification without_cv;
  without_cv.setSpectrumReference("scan=100");
  without_cv.setRT(100.0);
  without_cv.insertHit(PeptideHit(1.0, 1, 2, AASequence::fromString("PEPTIDEK")));
  FeatureMap shared;
  for (double cv : {-45.0, -55.0, -65.0})
  {
    Feature f = identified(1100.0 + 10.0 * cv, cv, "PEPTIDEK");
    f.getPeptideIdentifications().push_back(without_cv);
    shared.push_back(f);
  }
  FeatureOverlapFilter::mergeFAIMSFeatures(shared, 5.0, 0.05);
  TEST_EQUAL(shared.size(), 1)
  TEST_EQUAL(shared[0].getPeptideIdentifications().size(), 4) // the one of each CV, and the shared one once
}
END_SECTION

START_SECTION(static Size mergeCoincidentFeatures(FeatureMap& feature_map))
{
  // Positional isomers identified from the HCD and ETD scans of one precursor: FFId reports the
  // same signal once per isomer, at exactly the same position.
  FeatureMap fmap;
  Feature iso1 = createTestFeature(659.206, 698.827042711, 1977408.0, 2);
  iso1.getPeptideIdentifications().push_back(createTestPepID("ESKS(Phospho)SPRPTAEK", 0.2));
  Feature other = createTestFeature(700.0, 698.827042711, 5000.0, 2); // same m/z, other RT
  other.getPeptideIdentifications().push_back(createTestPepID("PEPTIDER", 0.01));
  Feature iso2 = createTestFeature(659.206, 698.827042711, 1977408.0, 2);
  iso2.getPeptideIdentifications().push_back(createTestPepID("ESKSSPRPT(Phospho)AEK", 0.5));
  Feature other_charge = createTestFeature(659.206, 698.827042711, 1000.0, 3); // different charge
  // a third copy, more intense: it is the one kept, in its own position
  Feature iso3 = createTestFeature(659.206, 698.827042711, 2000000.0, 2);
  Feature unique_other = createTestFeature(659.206, 698.8271, 1000.0, 2); // m/z differs slightly

  fmap.push_back(iso1);
  fmap.push_back(other);
  fmap.push_back(iso2);
  fmap.push_back(other_charge);
  fmap.push_back(iso3);
  fmap.push_back(unique_other);
  for (auto& f : fmap)
  {
    f.ensureUniqueId();
  }
  const UInt64 iso3_uid = fmap[4].getUniqueId();

  TEST_EQUAL(FeatureOverlapFilter::mergeCoincidentFeatures(fmap), 2)
  TEST_EQUAL(fmap.size(), 4)
  // order of the survivors is preserved
  TEST_REAL_SIMILAR(fmap[0].getRT(), 700.0)
  TEST_EQUAL(fmap[1].getCharge(), 3)
  TEST_EQUAL(fmap[2].getUniqueId(), iso3_uid)
  TEST_REAL_SIMILAR(fmap[2].getIntensity(), 2000000.0)
  TEST_REAL_SIMILAR(fmap[3].getMZ(), 698.8271)
  // no identification is lost: both isomers' IDs are now on the merged feature
  TEST_EQUAL(fmap[2].getPeptideIdentifications().size(), 2)
  TEST_EQUAL(fmap[2].getPeptideIdentifications()[0].getHits()[0].getSequence().toString(), "ESKS(Phospho)SPRPTAEK")
  TEST_EQUAL(fmap[2].getPeptideIdentifications()[1].getHits()[0].getSequence().toString(), "ESKSSPRPT(Phospho)AEK")
  TEST_EQUAL(fmap[0].getPeptideIdentifications().size(), 1)

  // ties keep the first feature
  FeatureMap tie;
  tie.push_back(createTestFeature(10.0, 500.0, 100.0, 2));
  tie.push_back(createTestFeature(10.0, 500.0, 100.0, 2));
  tie[0].getPeptideIdentifications().push_back(createTestPepID("PEPTIDEK", 0.1));
  tie[1].getPeptideIdentifications().push_back(createTestPepID("PEPTIDER", 0.1));
  for (auto& f : tie)
  {
    f.ensureUniqueId();
  }
  const UInt64 first_uid = tie[0].getUniqueId();
  TEST_EQUAL(FeatureOverlapFilter::mergeCoincidentFeatures(tie), 1)
  TEST_EQUAL(tie.size(), 1)
  TEST_EQUAL(tie[0].getUniqueId(), first_uid)
  TEST_EQUAL(tie[0].getPeptideIdentifications().size(), 2)

  // nothing to merge: untouched
  FeatureMap distinct;
  distinct.push_back(createTestFeature(10.0, 500.0, 100.0, 2));
  distinct.push_back(createTestFeature(10.0, 500.0, 100.0, 1));
  TEST_EQUAL(FeatureOverlapFilter::mergeCoincidentFeatures(distinct), 0)
  TEST_EQUAL(distinct.size(), 2)

  // the theoretical m/z of isomers may differ by floating-point noise (summation order, rounded
  // modification mass deltas): still the same signal. 0.08 ppm apart is not merged.
  FeatureMap noisy;
  noisy.push_back(createTestFeature(772.871010605395895, 778.853257838671084, 7985215.0, 2));
  noisy.push_back(createTestFeature(772.871010605395895, 778.853257806770785, 7985215.0, 2));
  noisy.push_back(createTestFeature(772.871010605395895, 778.853257806770899, 7985215.0, 2));
  noisy.push_back(createTestFeature(772.871010605395895, 778.85332, 7985215.0, 2));
  TEST_EQUAL(FeatureOverlapFilter::mergeCoincidentFeatures(noisy), 2)
  TEST_EQUAL(noisy.size(), 2)
  TEST_REAL_SIMILAR(noisy[0].getMZ(), 778.853257838671084)
  TEST_REAL_SIMILAR(noisy[1].getMZ(), 778.85332)

  FeatureMap empty;
  TEST_EQUAL(FeatureOverlapFilter::mergeCoincidentFeatures(empty), 0)
}
END_SECTION

END_TEST
