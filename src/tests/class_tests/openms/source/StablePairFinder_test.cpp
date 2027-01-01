// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>
#include <OpenMS/KERNEL/StandardTypes.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/KERNEL/Feature.h>
#include <OpenMS/ANALYSIS/MAPMATCHING/FeatureDistance.h>

#include <random>

///////////////////////////
#include <OpenMS/ANALYSIS/MAPMATCHING/StablePairFinder.h>
///////////////////////////

using namespace OpenMS;
using namespace std;

typedef DPosition<2> PositionType;

START_TEST(StablePairFinder, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

StablePairFinder* ptr = nullptr;
StablePairFinder* nullPointer = nullptr;
START_SECTION((StablePairFinder()))
	ptr = new StablePairFinder();
	TEST_NOT_EQUAL(ptr, nullPointer)
END_SECTION

START_SECTION((virtual ~StablePairFinder()))
	delete ptr;
END_SECTION

START_SECTION((void run(const std::vector<ConsensusMap>& input_maps, ConsensusMap &result_map)))
{
  std::vector<ConsensusMap> input(2);
  Feature feat1;
  Feature feat2;
  Feature feat3;
  PositionType pos1(0,0);
  PositionType pos2(200,300);
  PositionType pos3(400,500);
  feat1.setPosition(pos1);
  feat1.setIntensity(100.0f);
  feat1.setUniqueId(0);
  feat2.setPosition(pos2);
  feat2.setIntensity(300.0f);
  feat2.setUniqueId(1);
  feat3.setPosition(pos3);
  feat3.setIntensity(400.0f);
  feat3.setUniqueId(2);
  ConsensusFeature cons1(0,feat1);
  ConsensusFeature cons2(0,feat2);
  ConsensusFeature cons3(0,feat3);
  input[0].push_back(cons1);
  input[0].push_back(cons2);
  input[0].push_back(cons3);

  Feature feat4;
  Feature feat5;
  Feature feat6;
  PositionType pos4(4,0.04);
  PositionType pos5(204,300.04);
  PositionType pos6(404,500.04);
  feat4.setPosition(pos4);
  feat4.setIntensity(100.0f);
  feat4.setUniqueId(0);
  feat5.setPosition(pos5);
  feat5.setIntensity(300.0f);
  feat5.setUniqueId(1);
  feat6.setPosition(pos6);
  feat6.setIntensity(400.0f);
  feat6.setUniqueId(2);
  ConsensusFeature cons4(1,feat4);
  ConsensusFeature cons5(1,feat5);
  ConsensusFeature cons6(1,feat6);
  input[1].push_back(cons4);
  input[1].push_back(cons5);
  input[1].push_back(cons6);

  input[0].updateRanges();
  input[1].updateRanges();

  StablePairFinder spf;
	Param param = spf.getDefaults();
	spf.setParameters(param);
	ConsensusMap result;
	spf.run(input,result);
	TEST_EQUAL(result.size(),3);
	ABORT_IF(result.size()!=3);

  ConsensusFeature::HandleSetType group1 = result[0].getFeatures();
  ConsensusFeature::HandleSetType group2 = result[1].getFeatures();
  ConsensusFeature::HandleSetType group3 = result[2].getFeatures();

  FeatureHandle ind1(0,feat1);
  FeatureHandle ind2(0,feat2);
  FeatureHandle ind3(0,feat3);
  FeatureHandle ind4(1,feat4);
  FeatureHandle ind5(1,feat5);
  FeatureHandle ind6(1,feat6);

  ConsensusFeature::HandleSetType::const_iterator it;
	it = group1.begin();
  STATUS(*it);
	STATUS(ind1);
	TEST_EQUAL(*(it) == ind1, true)
	++it;
  STATUS(*it);
	STATUS(ind4);
  TEST_EQUAL(*(it) == ind4, true)
	it = group2.begin();
  STATUS(*it);
	STATUS(ind2);
  TEST_EQUAL(*(it) == ind2, true)
	++it;
  STATUS(*it);
	STATUS(ind5);
  TEST_EQUAL(*(it) == ind5, true)
  it = group3.begin();
  STATUS(*it);
	STATUS(ind3);
  TEST_EQUAL(*(it) == ind3, true)
	++it;
  STATUS(*it);
	STATUS(ind6);
  TEST_EQUAL(*(it) == ind6, true)
}
END_SECTION

START_SECTION(([EXTRA] void run(const std::vector<ConsensusMap>& input_maps, ConsensusMap &result_map)))
{
	// test quality calculation:
	std::vector<ConsensusMap> input(2);
  Feature feat1, feat2, feat3;
  PositionType pos1(100, 100);
  PositionType pos2(200, 200);
  PositionType pos3(300, 300);
  feat1.setPosition(pos1);
  feat1.setIntensity(100.0);
  feat1.setUniqueId(0);
  feat2.setPosition(pos2);
  feat2.setIntensity(200.0);
  feat2.setUniqueId(1);
  feat3.setPosition(pos3);
  feat3.setIntensity(300.0);
  feat3.setUniqueId(2);
  // ConsensusFeature cons1(feat1);
  // ConsensusFeature cons2(feat2);
  // ConsensusFeature cons3(feat3);

  StablePairFinder spf;
	Param param = spf.getDefaults();
	param.setValue("distance_RT:max_difference", 1000.0);
	param.setValue("distance_MZ:max_difference", 1000.0);
	param.setValue("second_nearest_gap", 2.0);
	spf.setParameters(param);
	ConsensusMap result;

	// best case:
  input[0].push_back(ConsensusFeature(0, feat1));
	input[1].push_back(ConsensusFeature(1, feat1));

  input[0].updateRanges();
  input[1].updateRanges();

  spf.run(input, result);
	TEST_EQUAL(result.size(), 1);
	TEST_EQUAL(result[0].size(), 2);
	TEST_EQUAL(result[0].getQuality(), 1.0);
	input[0] = result;
	input[1][0] = ConsensusFeature(2, feat1);

  input[0].updateRanges();
  input[1].updateRanges();

	spf.run(input, result);
	TEST_EQUAL(result.size(), 1);
	TEST_EQUAL(result[0].size(), 3);
	TEST_EQUAL(result[0].getQuality(), 1.0);

	// worst case:
	input[0].clear();
	spf.run(input, result);
	TEST_EQUAL(result.size(), 1);
	TEST_EQUAL(result[0].size(), 1);
	TEST_EQUAL(result[0].getQuality(), 0.0);

	// intermediate cases:
	// basis: feat1 < feat2 < feat3
	input[1].clear();
	input[0].push_back(ConsensusFeature(0, feat1));
	input[1].push_back(ConsensusFeature(1, feat2));

  input[0].updateRanges();
  input[1].updateRanges();

	spf.run(input, result);
	ConsensusFeature cons1 = result[0];
	TEST_EQUAL(cons1.size(), 2);
	input[0] = result;
	input[1][0] = ConsensusFeature(2, feat3);

  input[0].updateRanges();
  input[1].updateRanges();

  spf.run(input, result);
	ConsensusFeature cons2 = result[0];
	TEST_EQUAL(cons2.size(), 3);
	TEST_EQUAL(cons1.getQuality() > 0.0, true);
	TEST_EQUAL(cons2.getQuality() > 0.0, true);
	TEST_EQUAL(cons1.getQuality() < 1.0, true);
	TEST_EQUAL(cons2.getQuality() < 1.0, true);
	// quality(feat1, feat2) > quality((feat1, feat2), feat3):
	TEST_EQUAL(cons1.getQuality() > cons2.getQuality(), true);
	input[0].clear();
	input[0].push_back(ConsensusFeature(1, feat2));

  input[0].updateRanges();
  input[1].updateRanges();

  spf.run(input, result);
	ConsensusFeature cons3 = result[0];
	// quality(feat2, feat3) > quality(feat1, feat2), feat3):
	TEST_EQUAL(cons3.getQuality() > cons2.getQuality(), true);
	input[0][0] = ConsensusFeature(0, feat1);

  input[0].updateRanges();
  input[1].updateRanges();

  spf.run(input, result);
	ConsensusFeature cons4 = result[0];
	// quality(feat1, feat3) < quality(feat1, feat2), feat3):
	TEST_EQUAL(cons4.getQuality() < cons2.getQuality(), true);
}
END_SECTION

START_SECTION(([EXTRA] run() only searches an m/z window, but finds the same pairs as a comparison of all features))
{
  // nearest and second-nearest neighbors from a comparison with all features (in order)
  struct Neighbors
  {
    Size index = Size(-1);
    double nearest = FeatureDistance::infinity;
    double second = FeatureDistance::infinity;
    void update(Size neighbor, const pair<bool, double>& result)
    {
      if (result.second >= second) return;
      if (result.first && result.second < nearest)
      {
        second = nearest;
        nearest = result.second;
        index = neighbor;
      }
      else
      {
        second = result.second;
      }
    }
  };

  mt19937 rng(42);
  auto random_value = [&rng](double min, double max) { return min + (max - min) * (rng() / 4294967296.0); };
  Size n_pairs = 0;

  for (Size round = 0; round < 40; ++round)
  {
    // few features in a large area (distant neighbors) up to many in a small area
    const double max_rt = (round % 2) ? 300.0 : 3000.0;
    const double max_mz = (round % 4 < 2) ? 420.0 : 1400.0;
    vector<ConsensusMap> input(2);
    for (Size i = 0; i < 2; ++i)
    {
      const Size size = 1 + rng() % 80;
      for (Size j = 0; j < size; ++j)
      {
        Feature feature;
        feature.setRT(floor(random_value(0, max_rt))); // rounded to get ties
        feature.setMZ(floor(random_value(400, max_mz) * 10) / 10);
        const double intensity = 1 + rng() % 1000;
        feature.setIntensity(round % 10 == 5 ? -intensity : intensity); // negative: the distance can become negative
        // invalid m/z values: negative, or NaN (can only be a neighbor if m/z is not used)
        if (round % 10 == 6 && j % 20 == 0) feature.setMZ(-feature.getMZ());
        if (round % 10 == 7 && j % 20 == 0) feature.setMZ(numeric_limits<double>::quiet_NaN());
        feature.setCharge(rng() % 3);
        feature.setUniqueId(j);
        input[i].push_back(ConsensusFeature(i, feature));
      }
      input[i].updateRanges();
    }

    StablePairFinder spf;
    Param param = spf.getParameters();
    param.setValue("second_nearest_gap", 1.5);
    param.setValue("distance_MZ:unit", (round % 3) ? "Da" : "ppm");
    param.setValue("distance_MZ:max_difference", (round % 3) ? 2.0 : 3000.0);
    param.setValue("distance_intensity:weight", (round % 5) ? 0.0 : 1.0);
    if (round % 20 == 17) param.setValue("distance_MZ:exponent", 0.0);
    if (round % 20 == 16) param.setValue("distance_MZ:exponent", 1.0);
    spf.setParameters(param);
    ConsensusMap result;
    spf.run(input, result);

    param.remove("second_nearest_gap");
    param.remove("use_identifications");
    FeatureDistance distance(max(input[0].getMaxIntensity(), input[1].getMaxIntensity()), false);
    distance.setParameters(param);
    vector<Neighbors> neighbors[2] = {vector<Neighbors>(input[0].size()), vector<Neighbors>(input[1].size())};
    for (Size i = 0; i < input[0].size(); ++i)
    {
      for (Size j = 0; j < input[1].size(); ++j)
      {
        const pair<bool, double> dist = distance(input[0][i], input[1][j]);
        neighbors[0][i].update(j, dist);
        neighbors[1][j].update(i, dist);
      }
    }
    map<pair<Size, Size>, double> expected; // pair of features -> quality
    for (Size i = 0; i < input[0].size(); ++i)
    {
      const Neighbors& first = neighbors[0][i];
      if (first.nearest == FeatureDistance::infinity || first.nearest * 1.5 > first.second) continue;
      const Neighbors& second = neighbors[1][first.index];
      if (second.index != i || second.nearest * 1.5 > second.second) continue;
      expected[{i, first.index}] = (1.0 - first.nearest) * (1.0 - first.nearest * 1.5 / first.second) * (1.0 - second.nearest * 1.5 / second.second);
    }

    Size n_found = 0;
    bool all_correct = true;
    for (const ConsensusFeature& feature : result)
    {
      if (feature.size() != 2) continue;
      ++n_found;
      const auto it = expected.find({feature.begin()->getUniqueId(), feature.rbegin()->getUniqueId()});
      all_correct = all_correct && it != expected.end() && fabs(it->second - feature.getQuality()) < 1e-6 * max(1.0, fabs(it->second)); // stored as float
    }
    TEST_EQUAL(n_found, expected.size())
    TEST_TRUE(all_correct)
    n_pairs += n_found;
  }
  TEST_TRUE(n_pairs > 100) // the comparison is meaningful
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
