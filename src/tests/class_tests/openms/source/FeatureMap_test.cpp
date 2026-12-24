// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Marc Sturm, Chris Bielow, Clemens Groepl $
// --------------------------------------------------------------------------


#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/KERNEL/Feature.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/MATH/MathFunctions.h>

#include <OpenMS/METADATA/DataProcessing.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/SourceFile.h>
#include <OpenMS/SYSTEM/File.h>

#include <algorithm>
#include <fstream>
#include <string>

///////////////////////////

using namespace std;
using namespace OpenMS;

///////////////////////////

/////////////////////////////////////////////////////////////

START_TEST(FeatureMap, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////


FeatureMap* pl_ptr = nullptr;
FeatureMap* nullPointer = nullptr;
START_SECTION((FeatureMap()))
  pl_ptr = new FeatureMap();
  TEST_NOT_EQUAL(pl_ptr, nullPointer)

  TEST_EQUAL(pl_ptr->size(), 0)
  TEST_EQUAL(pl_ptr->hasRange() == HasRangeType::NONE, true)
END_SECTION

START_SECTION((virtual ~FeatureMap()))
	delete pl_ptr;
END_SECTION

// identification data with matches of ABCDE (in two identifications) and KRGH, which the features link
IdentificationData id_data;
auto& id_run = id_data.addRun("search");
{
  IdentificationData::ScoreDefinition score;
  score.name = "score";
  id_run.setPrimaryScore(id_run.addScore(score));
}
const auto id_source = id_run.addSource({});
const auto addMatch = [&](const std::string& sequence) {
  IdentificationData::MatchData match;
  match.representation = sequence;
  return IdentificationData::MatchReference {id_run.getUuid(), id_run.addMatch(id_run.addIdentification(id_source, {}), match, {1.0})};
};
const auto abcde = addMatch("ABCDE"), abcde_again = addMatch("ABCDE"), krgh = addMatch("KRGH");

Feature feature1;
feature1.getPosition()[0] = 2.0;
feature1.getPosition()[1] = 3.0;
feature1.setIntensity(1.0f);
feature1.addIDMatch(abcde); // single hit

Feature feature2;
feature2.getPosition()[0] = 0.0;
feature2.getPosition()[1] = 2.5;
feature2.setIntensity(0.5f);
feature2.addIDMatch(abcde);
feature2.addIDMatch(abcde_again); // same as first hit

Feature feature3;
feature3.getPosition()[0] = 10.5;
feature3.getPosition()[1] = 0.0;
feature3.setIntensity(0.01f);
feature3.addIDMatch(abcde);
feature3.addIDMatch(krgh); // different to first hit

//feature with convex hulls
Feature feature4;
feature4.getPosition()[0] = 5.25;
feature4.getPosition()[1] = 1.5;
feature4.setIntensity(0.5f);
std::vector< ConvexHull2D > hulls(1);
hulls[0].addPoint(DPosition<2>(-1.0,2.0));
hulls[0].addPoint(DPosition<2>(4.0,1.2));
hulls[0].addPoint(DPosition<2>(5.0,3.123));
feature4.setConvexHulls(hulls);

START_SECTION((const std::vector<DataProcessing>& getDataProcessing() const))
  FeatureMap tmp;
  TEST_EQUAL(tmp.getDataProcessing().size(),0)
END_SECTION

START_SECTION((std::vector<DataProcessing>& getDataProcessing()))
  FeatureMap tmp;
  tmp.getDataProcessing().resize(1);
  TEST_EQUAL(tmp.getDataProcessing().size(),1)
END_SECTION

START_SECTION((void setDataProcessing(const std::vector< DataProcessing > &processing_method)))
  FeatureMap tmp;
  std::vector<DataProcessing> dummy;
  dummy.resize(1);
  tmp.setDataProcessing(dummy);
  TEST_EQUAL(tmp.getDataProcessing().size(),1);
END_SECTION

START_SECTION((void updateRanges()))
	//test without convex hulls
  FeatureMap s;
  s.push_back(feature1);
  s.push_back(feature2);
  s.push_back(feature3);

  s.updateRanges();
  s.updateRanges(); //second time to check the initialization

  TEST_REAL_SIMILAR(s.getMaxIntensity(),1.0)
  TEST_REAL_SIMILAR(s.getMinIntensity(), 0.01)
  TEST_REAL_SIMILAR(s.getMaxRT(),10.5)
  TEST_REAL_SIMILAR(s.getMaxMZ(),3.0)
  TEST_REAL_SIMILAR(s.getMinRT(),0.0)
  TEST_REAL_SIMILAR(s.getMinMZ(),0.0)

  //test with convex hull
  s.push_back(feature4);
  s.updateRanges();
  TEST_REAL_SIMILAR(s.getMaxIntensity(), 1.0)
  TEST_REAL_SIMILAR(s.getMinIntensity(), 0.01)
  TEST_REAL_SIMILAR(s.getMaxRT(),10.5)
  TEST_REAL_SIMILAR(s.getMaxMZ(),3.123)
  TEST_REAL_SIMILAR(s.getMinRT(),-1.0)
  TEST_REAL_SIMILAR(s.getMinMZ(),0.0)

END_SECTION

START_SECTION((FeatureMap(const FeatureMap &source)))
  FeatureMap map1;
  map1.setMetaValue("meta",std::string("value"));
  map1.push_back(feature1);
  map1.push_back(feature2);
  map1.push_back(feature3);
  map1.updateRanges();
  map1.setIdentifier("lsid");;
  map1.getDataProcessing().resize(1);
  map1.getIdentificationData() = id_data;

  FeatureMap map2(map1);

  TEST_EQUAL(map2.size(),3);
  TEST_EQUAL(map2.getMetaValue("meta").toString(),"value")
  TEST_REAL_SIMILAR(map2.getMaxIntensity(),1.0)
  TEST_STRING_EQUAL(map2.getIdentifier(),"lsid")
  TEST_EQUAL(map2.getDataProcessing().size(),1)
  TEST_EQUAL(map2.getIdentificationData().getRuns().size(), 1);
END_SECTION

START_SECTION((FeatureMap& operator = (const FeatureMap& rhs)))
	FeatureMap map1;
    map1.setMetaValue("meta",std::string("value"));
	map1.push_back(feature1);
	map1.push_back(feature2);
	map1.push_back(feature3);
	map1.updateRanges();
	map1.setIdentifier("lsid");
	map1.getDataProcessing().resize(1);
	map1.getIdentificationData() = id_data;

	//assignment
	FeatureMap map2;
	map2 = map1;

	TEST_EQUAL(map2.size(),3);
  TEST_EQUAL(map2.getMetaValue("meta").toString(),"value")
  TEST_REAL_SIMILAR(map2.getMaxIntensity(),1.0)
  TEST_STRING_EQUAL(map2.getIdentifier(),"lsid")
  TEST_EQUAL(map2.getDataProcessing().size(),1)
	TEST_EQUAL(map2.getIdentificationData().getRuns().size(), 1);

  //assignment of empty object
   map2 = FeatureMap();

	TEST_EQUAL(map2.size(),0);
  TEST_EQUAL(map2.hasRange() == HasRangeType::NONE, true)
  TEST_STRING_EQUAL(map2.getIdentifier(),"")
  TEST_EQUAL(map2.getDataProcessing().size(),0)
	TEST_EQUAL(map2.getIdentificationData().getRuns().size(), 0);
END_SECTION

START_SECTION((FeatureMap& operator=(FeatureMap&& rhs)))
  FeatureMap map1;
  map1.setMetaValue("meta", std::string("value"));
  map1.push_back(feature1);
  map1.push_back(feature2);
  map1.push_back(feature3);
  map1.updateRanges();
  map1.setIdentifier("lsid");
  map1.getDataProcessing().resize(1);
  map1.getIdentificationData() = id_data;

  // move assignment
  FeatureMap map2;
  map2 = std::move(map1);

  TEST_EQUAL(map2.size(), 3);
  TEST_EQUAL(map2.getMetaValue("meta").toString(), "value")
  TEST_REAL_SIMILAR(map2.getMaxIntensity(), 1.0)
  TEST_STRING_EQUAL(map2.getIdentifier(), "lsid")
  TEST_EQUAL(map2.getDataProcessing().size(), 1)
  TEST_EQUAL(map2.getIdentificationData().getRuns().size(), 1);

  // move assignment of empty object
  map2 = FeatureMap();

  TEST_EQUAL(map2.size(), 0);
  TEST_EQUAL(map2.hasRange() == HasRangeType::NONE, true)
  TEST_STRING_EQUAL(map2.getIdentifier(), "")
  TEST_EQUAL(map2.getDataProcessing().size(), 0)
  TEST_EQUAL(map2.getIdentificationData().getRuns().size(), 0);
END_SECTION

START_SECTION((bool operator == (const FeatureMap& rhs) const))
	FeatureMap empty,edit;

	TEST_TRUE(empty == edit)

	edit.setIdentifier("lsid");;
	TEST_EQUAL(empty==edit, false)

	edit = empty;
	edit.push_back(feature1);
	TEST_EQUAL(empty==edit, false)

	edit = empty;
	edit.getDataProcessing().resize(1);
	TEST_EQUAL(empty==edit, false)

    edit = empty;
	edit.getIdentificationData() = id_data;
    TEST_EQUAL(edit==empty, false)


	edit = empty;
	edit.push_back(feature1);
	edit.push_back(feature2);
	edit.updateRanges();
	edit.clear(false);
	TEST_EQUAL(empty==edit, false)
END_SECTION

START_SECTION((bool operator != (const FeatureMap& rhs) const))
	FeatureMap empty,edit;

	TEST_EQUAL(empty!=edit, false)

	edit.setIdentifier("lsid");;
	TEST_FALSE(empty == edit)

	edit = empty;
	edit.push_back(feature1);
	TEST_FALSE(empty == edit)

	edit = empty;
	edit.getDataProcessing().resize(1);
	TEST_FALSE(empty == edit)

    edit = empty;
	edit.getIdentificationData() = id_data;
    TEST_FALSE(edit == empty)


	edit = empty;
	edit.push_back(feature1);
	edit.push_back(feature2);
	edit.updateRanges();
	edit.clear(false);
	TEST_FALSE(empty == edit)
END_SECTION

START_SECTION((FeatureMap operator + (const FeatureMap& rhs) const))
	// just some basic testing... most is done in operator +=()
	FeatureMap m1, m2, m3;

	TEST_EQUAL(m1+m2, m3)

	Feature f1;
	f1.setMZ(100.12);
	m1.push_back(f1);
	m3 = m1;
	TEST_EQUAL(m1+m2, m3)
END_SECTION

START_SECTION((FeatureMap& operator+= (const FeatureMap& rhs)))
	FeatureMap m1, m2, m3;

	// adding empty maps has no effect:
	m1+=m2;
	TEST_EQUAL(m1, m3)

	// with content:
	Feature f1;
	f1.setMZ(100.12);
	m1.push_back(f1);
	m3 = m1;
	m1+=m2;
	TEST_EQUAL(m1, m3)

	// test basic classes
	m1.setIdentifier ("123");
	m1.getDataProcessing().resize(1);
	m1.getIdentificationData().addRun("a");
	m1.ensureUniqueId();

	m2.setIdentifier ("321");
	m2.getDataProcessing().resize(2);
	m2.getIdentificationData().addRun("b");
	m2.getIdentificationData().addRun("c");
	m2.push_back(Feature());
	m2.push_back(Feature());


	m1+=m2;
	TEST_EQUAL(m1.getIdentifier(), "")
	TEST_EQUAL(UniqueIdInterface::isValid(m1.getUniqueId()), false)
	TEST_EQUAL(m1.getDataProcessing().size(), 3)
	TEST_EQUAL(m1.getIdentificationData().getRuns().size(), 3)
	TEST_EQUAL(m1.size(),3);
END_SECTION

START_SECTION((void sortByIntensity(bool reverse=false)))
	FeatureMap to_be_sorted;

	Feature f1;
	f1.setIntensity(10.0f);
	to_be_sorted.push_back(f1);

	Feature f2;
	f2.setIntensity(5.0f);
	to_be_sorted.push_back(f2);

	Feature f3;
	f3.setIntensity(3.0f);
	to_be_sorted.push_back(f3);

	to_be_sorted.sortByIntensity();

	TEST_EQUAL(to_be_sorted[0].getIntensity(),3)
	TEST_EQUAL(to_be_sorted[1].getIntensity(),5)
	TEST_EQUAL(to_be_sorted[2].getIntensity(),10)

	to_be_sorted.sortByIntensity(true);

	TEST_EQUAL(to_be_sorted[0].getIntensity(),10)
	TEST_EQUAL(to_be_sorted[1].getIntensity(),5)
	TEST_EQUAL(to_be_sorted[2].getIntensity(),3)
END_SECTION

START_SECTION((void sortByPosition()))
	FeatureMap to_be_sorted;

	Feature f1;
	f1.getPosition()[0] = 10;
	to_be_sorted.push_back(f1);

	Feature f2;
	f2.getPosition()[0] = 5;
	to_be_sorted.push_back(f2);

	Feature f3;
	f3.getPosition()[0] = 3;
	to_be_sorted.push_back(f3);

	to_be_sorted.sortByPosition();

	TEST_EQUAL(to_be_sorted[0].getPosition()[0],3)
	TEST_EQUAL(to_be_sorted[1].getPosition()[0],5)
	TEST_EQUAL(to_be_sorted[2].getPosition()[0],10)
END_SECTION

START_SECTION((void sortByMZ()))
	FeatureMap to_be_sorted;

	Feature f1;
	f1.getPosition()[0] = 10;
	f1.getPosition()[1] = 25;
	to_be_sorted.push_back(f1);

	Feature f2;
	f2.getPosition()[0] = 5;
	f2.getPosition()[1] = 15;
	to_be_sorted.push_back(f2);

	Feature f3;
	f3.getPosition()[0] = 3;
	f3.getPosition()[1] = 10;
	to_be_sorted.push_back(f3);

	to_be_sorted.sortByMZ();

	TEST_EQUAL(to_be_sorted[0].getPosition()[1],10)
	TEST_EQUAL(to_be_sorted[1].getPosition()[1],15)
	TEST_EQUAL(to_be_sorted[2].getPosition()[1],25)
END_SECTION

START_SECTION((void sortByRT()))
	FeatureMap to_be_sorted;

	Feature f1;
	f1.getPosition()[0] = 10;
	f1.getPosition()[1] = 25;
	to_be_sorted.push_back(f1);

	Feature f2;
	f2.getPosition()[0] = 5;
	f2.getPosition()[1] = 15;
	to_be_sorted.push_back(f2);

	Feature f3;
	f3.getPosition()[0] = 3;
	f3.getPosition()[1] = 10;
	to_be_sorted.push_back(f3);

	to_be_sorted.sortByRT();

	TEST_EQUAL(to_be_sorted[0].getPosition()[0],3)
	TEST_EQUAL(to_be_sorted[1].getPosition()[0],5)
	TEST_EQUAL(to_be_sorted[2].getPosition()[0],10)
END_SECTION

START_SECTION((void swap(FeatureMap& from)))
{
  FeatureMap map1, map2;
  map1.setIdentifier("stupid comment");
  map1.push_back(feature1);
  map1.push_back(feature2);
  map1.updateRanges();
  map1.getDataProcessing().resize(1);
  map1.getIdentificationData() = id_data;

  map1.swap(map2);

  TEST_EQUAL(map1.getIdentifier(),"")
  TEST_EQUAL(map1.size(),0)
  TEST_EQUAL(map1.hasRange() == HasRangeType::NONE, true)
  TEST_EQUAL(map1.getDataProcessing().size(),0)
  TEST_EQUAL(map1.getIdentificationData().getRuns().size(), 0)

  TEST_EQUAL(map2.getIdentifier(),"stupid comment")
  TEST_EQUAL(map2.size(),2)
  TEST_REAL_SIMILAR(map2.getMinIntensity(),0.5)
  TEST_EQUAL(map2.getDataProcessing().size(),1)
  TEST_EQUAL(map2.getIdentificationData().getRuns().size(), 1)
}
END_SECTION

START_SECTION((void swapFeaturesOnly(FeatureMap& from)))
{
  FeatureMap map1, map2;
  map1.setIdentifier("stupid comment");
  map1.push_back(feature1);
  map1.push_back(feature2);
  map1.updateRanges();
  map1.getDataProcessing().resize(1);
  map1.getIdentificationData() = id_data;

  map1.swapFeaturesOnly(map2);

  TEST_EQUAL(map1.getIdentifier(),"stupid comment")
  TEST_EQUAL(map1.size(),0)
  TEST_EQUAL(map1.hasRange() == HasRangeType::NONE, true)
  TEST_EQUAL(map1.getDataProcessing().size(),1)
  TEST_EQUAL(map1.getIdentificationData().getRuns().size(), 1)

  TEST_EQUAL(map2.getIdentifier(),"")
  TEST_EQUAL(map2.size(),2)
  TEST_REAL_SIMILAR(map2.getMinIntensity(),0.5)
  TEST_EQUAL(map2.getDataProcessing().size(),0)
  TEST_EQUAL(map2.getIdentificationData().getRuns().size(), 0)
}
END_SECTION

START_SECTION((void sortByOverallQuality(bool reverse=false)))
	FeatureMap to_be_sorted;

	Feature f1;
	f1.getPosition()[0] = 1;
	f1.getPosition()[1] = 1;
	f1.setOverallQuality(10);
	to_be_sorted.push_back(f1);

	Feature f2;
	f2.getPosition()[0] = 2;
	f2.getPosition()[1] = 2;
	f2.setOverallQuality(30);
	to_be_sorted.push_back(f2);

	Feature f3;
	f3.getPosition()[0] = 3;
	f3.getPosition()[1] = 3;
	f3.setOverallQuality(20);
	to_be_sorted.push_back(f3);

	to_be_sorted.sortByOverallQuality();

	TEST_EQUAL(to_be_sorted[0].getPosition()[0],1)
	TEST_EQUAL(to_be_sorted[1].getPosition()[0],3)
	TEST_EQUAL(to_be_sorted[2].getPosition()[0],2)

	TEST_EQUAL(to_be_sorted[0].getOverallQuality(),10)
	TEST_EQUAL(to_be_sorted[1].getOverallQuality(),20)
	TEST_EQUAL(to_be_sorted[2].getOverallQuality(),30)

	to_be_sorted.sortByOverallQuality(true);

	TEST_EQUAL(to_be_sorted[0].getPosition()[0],2)
	TEST_EQUAL(to_be_sorted[1].getPosition()[0],3)
	TEST_EQUAL(to_be_sorted[2].getPosition()[0],1)

	TEST_EQUAL(to_be_sorted[0].getOverallQuality(),30)
	TEST_EQUAL(to_be_sorted[1].getOverallQuality(),20)
	TEST_EQUAL(to_be_sorted[2].getOverallQuality(),10)
END_SECTION

START_SECTION((void clear(bool clear_meta_data=true)))
    FeatureMap map1;
	map1.setIdentifier("stupid comment");
	map1.push_back(feature1);
	map1.push_back(feature2);
	map1.updateRanges();
	map1.getDataProcessing().resize(1);
	map1.getIdentificationData() = id_data;

	map1.clear(false);
	TEST_EQUAL(map1.size(),0)
	TEST_EQUAL(map1 == FeatureMap(),false)
	TEST_EQUAL(map1.empty(),true)

	map1.clear(true);
	TEST_EQUAL(map1.size(),0)
	TEST_EQUAL(map1 == FeatureMap(),true)
	TEST_EQUAL(map1.empty(),true)
END_SECTION


START_SECTION(([EXTRA] void uniqueIdToIndex()))
{
  FeatureMap fm;
  Feature f;
  f.setMZ(23.9);
  std::vector<std::pair <Size, UInt64>> pairs;
  const Size num_features = 4;
  for (Size i = 0; i < num_features; ++i)
  {
    f.setRT(i*100);
    f.setUniqueId();
    pairs.push_back(make_pair(i,f.getUniqueId()));
    fm.push_back(f);
  }
  for (Size i = 0; i < num_features; ++i)
  {
    TEST_EQUAL(fm.uniqueIdToIndex(pairs[i].second),pairs[i].first)
  }
  STATUS("shuffling ...");
  Math::RandomShuffler r{0};
  r.portable_random_shuffle(pairs.begin(),pairs.end());
  r.portable_random_shuffle(fm.begin(),fm.end());
  for ( Size i = 0; i < num_features; ++i )
  {
    STATUS("pairs[i]:  " << pairs[i].first << ", " << pairs[i].second )
    TEST_EQUAL(fm.uniqueIdToIndex(fm[pairs[i].first].getUniqueId()),pairs[i].first)
    TEST_EQUAL(fm[fm.uniqueIdToIndex(pairs[i].second)].getUniqueId(),pairs[i].second)
  }

  f.setRT(98765421);
  f.setUniqueId();
  pairs.push_back(make_pair(987654321,f.getUniqueId()));

  TEST_EQUAL(fm.uniqueIdToIndex(pairs.back().second),Size(-1))
  fm.push_back(f);
  TEST_EQUAL(fm.uniqueIdToIndex(pairs.back().second),fm.size()-1)

  fm.push_back(Feature());
  fm.push_back(f);
  fm.push_back(Feature());
  fm.push_back(Feature());
  STATUS("fm: " << fm);
  fm.erase(fm.begin()+1);
  fm.erase(fm.begin()+2);
  STATUS("fm: " << fm);
  TEST_EXCEPTION_WITH_MESSAGE(Exception::Postcondition,fm.updateUniqueIdToIndex(),"Duplicate valid unique ids detected!   RandomAccessContainer has size()==7, num_valid_unique_id==4, uniqueid_to_index_.size()==3");
}
END_SECTION

START_SECTION((template <typename Type> Size applyMemberFunction(Size(Type::*member_function)())))
{
  FeatureMap fm;
  fm.push_back(Feature());
  fm.push_back(Feature());
  fm.back().getSubordinates().push_back(Feature());

  TEST_EQUAL(fm.applyMemberFunction(&UniqueIdInterface::hasInvalidUniqueId),4)
  fm.setUniqueId();
  TEST_EQUAL(fm.applyMemberFunction(&UniqueIdInterface::hasInvalidUniqueId),3)
  fm.applyMemberFunction(&UniqueIdInterface::setUniqueId);
  TEST_EQUAL(fm.applyMemberFunction(&UniqueIdInterface::hasValidUniqueId),4)
  TEST_EQUAL(fm.applyMemberFunction(&UniqueIdInterface::hasInvalidUniqueId),0)
  fm.begin()->clearUniqueId();
  TEST_EQUAL(fm.applyMemberFunction(&UniqueIdInterface::hasValidUniqueId),3)
  TEST_EQUAL(fm.applyMemberFunction(&UniqueIdInterface::hasInvalidUniqueId),1)
}
END_SECTION

START_SECTION((template <typename Type> Size applyMemberFunction(Size(Type::*member_function)() const) const))
{
  FeatureMap fm;
  FeatureMap const & fmc(fm);
  fm.push_back(Feature());
  fm.push_back(Feature());
  fm.back().getSubordinates().push_back(Feature());

  TEST_EQUAL(fmc.applyMemberFunction(&UniqueIdInterface::hasInvalidUniqueId),4)
  fm.setUniqueId();
  TEST_EQUAL(fmc.applyMemberFunction(&UniqueIdInterface::hasInvalidUniqueId),3)
  fm.applyMemberFunction(&UniqueIdInterface::setUniqueId);
  TEST_EQUAL(fmc.applyMemberFunction(&UniqueIdInterface::hasValidUniqueId),4)
  TEST_EQUAL(fm.applyMemberFunction(&UniqueIdInterface::hasInvalidUniqueId),0)
  fm.begin()->clearUniqueId();
  TEST_EQUAL(fmc.applyMemberFunction(&UniqueIdInterface::hasValidUniqueId),3)
  TEST_EQUAL(fmc.applyMemberFunction(&UniqueIdInterface::hasInvalidUniqueId),1)
}
END_SECTION

START_SECTION((AnnotationStatistics getAnnotationStatistics() const))
  FeatureMap fm;
  fm.getIdentificationData() = id_data; // the features link its matches

  AnnotationStatistics stats, res;
  stats = fm.getAnnotationStatistics();
  TEST_TRUE(stats == res)

  fm.push_back(feature1); // single hit
  stats = fm.getAnnotationStatistics();
  ++res.states[static_cast<size_t>(BaseFeature::AnnotationState::FEATURE_ID_SINGLE)];
  std::cout << res;
  TEST_TRUE(stats == res)

  fm.push_back(feature4); // single hit + no hit
  stats = fm.getAnnotationStatistics();
  ++res.states[static_cast<size_t>(BaseFeature::AnnotationState::FEATURE_ID_NONE)];
  std::cout << res;
  TEST_TRUE(stats == res)

  fm.push_back(feature4); // single hit + 2x no hit
  stats = fm.getAnnotationStatistics();
  ++res.states[static_cast<size_t>(BaseFeature::AnnotationState::FEATURE_ID_NONE)];
  std::cout << res;
  TEST_TRUE(stats == res)

  fm.push_back(feature2); // single hit + 2x no hit + multi-hit (same)
  stats = fm.getAnnotationStatistics();
  ++res.states[static_cast<size_t>(BaseFeature::AnnotationState::FEATURE_ID_MULTIPLE_SAME)];
  std::cout << res;
  TEST_TRUE(stats == res)

  fm.push_back(feature3); // single hit + 2x no hit + multi-hit (same) + multi (divergent)
  stats = fm.getAnnotationStatistics();
  ++res.states[static_cast<size_t>(BaseFeature::AnnotationState::FEATURE_ID_MULTIPLE_DIVERGENT)];
  std::cout << res;
  std::cout << stats;
  TEST_TRUE(stats == res)
END_SECTION

START_SECTION([EXTRA] ExposedVector Ctor)
  FeatureMap fm(10);
  TEST_EQUAL(fm.size(), 10);

  Feature f4;
  f4.getPosition()[0] = 5.25;
  FeatureMap fm2(10, f4);
  TEST_EQUAL(fm2.size(), 10)
  TEST_EQUAL(fm2[6].getPosition()[0], 5.25)
END_SECTION

START_SECTION((Size eraseMatches(...) and Size eraseIdentifications(...)))
{
  FeatureMap map;

  using ID = IdentificationData;
  auto& run = map.getIdentificationData().addRun("search");
  ID::ScoreDefinition raw;
  raw.name = "raw";
  run.setPrimaryScore(run.addScore(raw));
  const auto source = run.addSource({});
  const auto query = run.addIdentification(source, {});
  const auto other = run.addIdentification(source, {});
  ID::MatchData data;
  data.representation = "PEPTIDE";
  const auto first = run.addMatch(query, data, {1.0});
  data.representation = "PEPTIDER";
  const auto second = run.addMatch(query, data, {2.0});
  data.representation = "PEPTIDEK";
  const auto third = run.addMatch(other, data, {3.0});
  Feature feature;
  feature.addIDMatch({run.getUuid(), first});
  Feature subordinate;
  subordinate.addIDMatch({run.getUuid(), third});
  feature.getSubordinates().push_back(subordinate);
  map.push_back(feature);
  // Links of features and subordinates to erased matches become links to their identifications.
  TEST_EQUAL(map.eraseMatches([&](const ID::Run&, const ID::Identification&, const ID::Match& match) { return match.getId() != second; }), 2)
  TEST_TRUE(map[0].getIDMatches().empty())
  TEST_TRUE(map[0].getIDQueries() == (std::set<ID::QueryReference> {{run.getUuid(), query}}))
  TEST_TRUE(map[0].getSubordinates()[0].getIDQueries() == (std::set<ID::QueryReference> {{run.getUuid(), other}}))
  TEST_EQUAL(map.eraseIdentifications([&](const ID::Run&, const ID::Identification& identification) { return identification.getId() == other; }), 1)
  TEST_TRUE(map[0].getSubordinates()[0].getIDQueries().empty())
  TEST_EQUAL(map[0].getIDQueries().size(), 1)
  map.getIdentificationData().validate();
}
END_SECTION

START_SECTION((Size eraseFeatures(const std::function<bool(const Feature&)>& remove)))
{
  FeatureMap map;
  using ID = IdentificationData;
  auto& run = map.getIdentificationData().addRun("search");
  ID::ScoreDefinition raw;
  raw.name = "raw";
  run.setPrimaryScore(run.addScore(raw));
  const auto source = run.addSource({});
  const auto partly_assigned = run.addIdentification(source, {});
  const auto shared = run.addIdentification(source, {});
  const auto unassigned = run.addIdentification(source, {});
  const auto without_matches = run.addIdentification(source, {});
  ID::MatchData data;
  data.representation = "PEPTIDE";
  const auto linked = run.addMatch(partly_assigned, data, {1.0});
  data.representation = "PEPTIDER";
  run.addMatch(partly_assigned, data, {2.0});
  data.representation = "PEPTIDEK";
  const auto shared_match = run.addMatch(shared, data, {3.0});
  run.addMatch(unassigned, data, {4.0});
  const std::string uuid = run.getUuid();
  map.resize(3);
  map[0].addIDMatch({uuid, linked});
  map[1].addIDMatch({uuid, shared_match});
  map[2].addIDMatch({uuid, shared_match});
  Feature subordinate;
  subordinate.addIDQuery({uuid, without_matches});
  map[2].getSubordinates().push_back(subordinate);
  map[0].setMetaValue("erase", 1);
  map[1].setMetaValue("erase", 1);

  // A match that a kept feature links stays; one that only erased features link goes, its identification stays with
  // its unassigned matches.
  TEST_EQUAL(map.eraseFeatures([](const Feature& feature) { return feature.metaValueExists("erase"); }), 2)
  ABORT_IF(map.size() != 1)
  const auto& ids = map.getIdentificationData();
  TEST_EQUAL(ids.getRuns()[0].getNumberOfIdentifications(), 4)
  TEST_EQUAL(ids.getRuns()[0].getNumberOfMatches(), 3)
  TEST_EQUAL(ids.getRuns()[0].getIdentification(partly_assigned).getMatches().size(), 1)
  TEST_EQUAL(map[0].getLinkedIdentifications(ids).size(), 1)
  TEST_EQUAL(map.getUnassignedIdentifications().size(), 2)

  // Identifications that only erased features (or their subordinates) linked go when they have no matches left.
  TEST_EQUAL(map.eraseFeatures([](const Feature&) { return true; }), 1)
  TEST_EQUAL(map.size(), 0)
  TEST_EQUAL(ids.getRuns()[0].getNumberOfIdentifications(), 2)
  TEST_TRUE(ids.getRuns()[0].findIdentification(shared) == nullptr)
  TEST_TRUE(ids.getRuns()[0].findIdentification(without_matches) == nullptr)
  TEST_EQUAL(map.getUnassignedIdentifications().size(), 2)
  map.getIdentificationData().validate();

}
END_SECTION

START_SECTION((Size eraseUnassignedIdentifications()))
{
  FeatureMap map;
  using ID = IdentificationData;
  auto& run = map.getIdentificationData().addRun("search");
  ID::ScoreDefinition raw;
  raw.name = "raw";
  run.setPrimaryScore(run.addScore(raw));
  const auto source = run.addSource({});
  const auto by_subordinate = run.addIdentification(source, {});
  const auto unlinked = run.addIdentification(source, {});
  ID::MatchData data;
  data.representation = "PEPTIDE";
  const auto subordinate_match = run.addMatch(by_subordinate, data, {1.0});
  run.addMatch(unlinked, data, {2.0});
  map.resize(1);
  Feature subordinate;
  subordinate.addIDMatch({run.getUuid(), subordinate_match});
  map[0].getSubordinates().push_back(subordinate);
  // the match a subordinate links stays with its identification
  TEST_EQUAL(map.eraseUnassignedIdentifications(), 1)
  TEST_EQUAL(map.getIdentificationData().getRuns()[0].getNumberOfIdentifications(), 1)
  TEST_EQUAL(map.getIdentificationData().getRuns()[0].getNumberOfMatches(), 1)
  TEST_EQUAL(map.getIdentificationData().getRuns()[0].findIdentification(by_subordinate) != nullptr, true)
  TEST_TRUE(map.getUnassignedIdentifications().empty())
  TEST_EQUAL(map.eraseUnassignedIdentifications(), 0)
}
END_SECTION

START_SECTION((void setPrimaryMSRunPath(const StringList& s, MSExperiment& e)))
  // The mzML's own recorded primary run (its sourceFile) must be preferred over
  // the caller's fallback list when that run is actually present on disk and
  // names the same file as the fallback. MSExperiment::getPrimaryMSRunPath()
  // hands back that location as a file:// URI; before this fix, the URI was
  // passed straight to File::exists(), which can never resolve it against the
  // filesystem, so the fallback was used unconditionally, even though the real
  // run was right there.
  std::string tmp;
  // setPrimaryMSRunPath(s, e)'s existing, unchanged-by-this-fix guard only
  // engages for a recorded run whose name ends in "mzML" -- use that real
  // extension here so the test actually reaches the branch it means to
  // exercise, instead of always falling through to the fallback.
  NEW_TMP_FILE_EXT(tmp, ".mzML");
  { std::ofstream os(tmp.c_str()); os << "dummy mzML content"; }
  const std::string abs_path = File::absolutePath(tmp);
  const std::string dir = File::path(abs_path);
  const std::string filename = File::basename(abs_path);

  SourceFile sf;
  sf.setPathToFile(File::toFileURI(dir));
  sf.setNameOfFile(filename);
  MSExperiment exp;
  exp.setSourceFiles(std::vector<SourceFile>{sf});

  // the fallback must name the same file as the recorded run for it to be preferred
  FeatureMap fm3;
  fm3.setPrimaryMSRunPath(StringList({filename}), exp);
  StringList result;
  fm3.getPrimaryMSRunPath(result);
  TEST_EQUAL(result.size(), 1)
  TEST_EQUAL(result.size() > 0 && result[0] == abs_path, true)

  // if the recorded run does not exist on disk, the fallback is used, as before
  SourceFile missing_sf;
  missing_sf.setPathToFile(File::toFileURI(dir));
  missing_sf.setNameOfFile("does_not_exist.mzML");
  MSExperiment exp_missing;
  exp_missing.setSourceFiles(std::vector<SourceFile>{missing_sf});

  FeatureMap fm4;
  fm4.setPrimaryMSRunPath(StringList({"fallback.mzML"}), exp_missing);
  StringList result_missing;
  fm4.getPrimaryMSRunPath(result_missing);
  TEST_EQUAL(result_missing == StringList({"fallback.mzML"}), true)

  // if the recorded run exists but names a different file than the fallback,
  // the fallback is kept -- tools that match runs by name (e.g. IDMapper)
  // must keep seeing the name they already expect, not an unrelated one
  FeatureMap fm5;
  fm5.setPrimaryMSRunPath(StringList({"other_name.mzML"}), exp);
  StringList result_other_name;
  fm5.getPrimaryMSRunPath(result_other_name);
  TEST_EQUAL(result_other_name == StringList({"other_name.mzML"}), true)
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
