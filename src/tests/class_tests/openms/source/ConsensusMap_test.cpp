// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// 
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/test_config.h>
#include <OpenMS/KERNEL/StandardTypes.h>
#include <OpenMS/KERNEL/ConsensusFeature.h>


///////////////////////////
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/FORMAT/ConsensusXMLFile.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>
#include <set>
#include <OpenMS/KERNEL/FeatureMap.h>
///////////////////////////

#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/DataProcessing.h>
#include <OpenMS/METADATA/SourceFile.h>
#include <OpenMS/SYSTEM/File.h>

#include <fstream>

using namespace OpenMS;
using namespace std;

START_TEST(ConsensusMap, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

ConsensusMap* ptr = nullptr;
ConsensusMap* nullPointer = nullptr;
START_SECTION((ConsensusMap()))
	ptr = new ConsensusMap();
	TEST_NOT_EQUAL(ptr, nullPointer)
	TEST_TRUE(ptr->isMetaEmpty())
END_SECTION

START_SECTION((~ConsensusMap()))
	delete ptr;
END_SECTION

START_SECTION((const std::vector<ProteinIdentification>& getProteinIdentifications() const))
	FeatureMap tmp;
	TEST_EQUAL(tmp.getProteinIdentifications().size(),0)
END_SECTION

START_SECTION((std::vector<ProteinIdentification>& getProteinIdentifications()))
	FeatureMap tmp;
	tmp.getProteinIdentifications().resize(1);
	TEST_EQUAL(tmp.getProteinIdentifications().size(),1)
END_SECTION

START_SECTION((void setProteinIdentifications(const std::vector<ProteinIdentification>& protein_identifications)))
	FeatureMap tmp;
	tmp.setProteinIdentifications(std::vector<ProteinIdentification>(2));
	TEST_EQUAL(tmp.getProteinIdentifications().size(),2)
END_SECTION

START_SECTION((const PeptideIdentificationList& getUnassignedPeptideIdentifications() const))
	FeatureMap tmp;
	TEST_EQUAL(tmp.getUnassignedPeptideIdentifications().size(),0)
END_SECTION

START_SECTION((PeptideIdentificationList& getUnassignedPeptideIdentifications()))
	FeatureMap tmp;
	tmp.getUnassignedPeptideIdentifications().resize(1);
	TEST_EQUAL(tmp.getUnassignedPeptideIdentifications().size(),1)
END_SECTION

START_SECTION((void setUnassignedPeptideIdentifications(const PeptideIdentificationList& unassigned_peptide_identifications)))
	FeatureMap tmp;
	tmp.setUnassignedPeptideIdentifications(PeptideIdentificationList(2));
	TEST_EQUAL(tmp.getUnassignedPeptideIdentifications().size(),2)
END_SECTION

START_SECTION((const std::vector<DataProcessing>& getDataProcessing() const))
  ConsensusMap tmp;
  TEST_EQUAL(tmp.getDataProcessing().size(),0);
END_SECTION

START_SECTION((std::vector<DataProcessing>& getDataProcessing()))
  ConsensusMap tmp;
  tmp.getDataProcessing().resize(1);
  TEST_EQUAL(tmp.getDataProcessing().size(),1);
END_SECTION

START_SECTION((void setDataProcessing(const std::vector< DataProcessing > &processing_method)))
  ConsensusMap tmp;
  std::vector<DataProcessing> dummy;
  dummy.resize(1);
  tmp.setDataProcessing(dummy);
  TEST_EQUAL(tmp.getDataProcessing().size(),1);
END_SECTION

Feature feature1;
feature1.getPosition()[0] = 2.0;
feature1.getPosition()[1] = 3.0;
feature1.setIntensity(1.0f);

Feature feature2;
feature2.getPosition()[0] = 0.0;
feature2.getPosition()[1] = 2.5;
feature2.setIntensity(0.5f);

Feature feature3;
feature3.getPosition()[0] = 10.5;
feature3.getPosition()[1] = 0.0;
feature3.setIntensity(0.01f);

Feature feature4;
feature4.getPosition()[0] = 5.25;
feature4.getPosition()[1] = 1.5;
feature4.setIntensity(0.5f);

START_SECTION((void updateRanges()))
  ConsensusMap map;
  feature1.setUniqueId(1);
	ConsensusFeature f;
	f.setIntensity(1.0f);
	f.setRT(2.0);
	f.setMZ(3.0);
	f.insert(1,feature1);
	map.push_back(f);

  map.updateRanges();
  TEST_REAL_SIMILAR(map.getMinIntensity(), 1.0)
  TEST_REAL_SIMILAR(map.getMaxIntensity(), 1.0)
  TEST_REAL_SIMILAR(map.getMaxRT(),2.0)
  TEST_REAL_SIMILAR(map.getMaxMZ(),3.0)
  TEST_REAL_SIMILAR(map.getMinRT(),2.0)
  TEST_REAL_SIMILAR(map.getMinMZ(),3.0)

  // second time to check the initialization
  map.updateRanges();
  TEST_REAL_SIMILAR(map.getMinIntensity(), 1.0)
  TEST_REAL_SIMILAR(map.getMaxIntensity(), 1.0)
  TEST_REAL_SIMILAR(map.getMaxRT(), 2.0)
  TEST_REAL_SIMILAR(map.getMaxMZ(), 3.0)
  TEST_REAL_SIMILAR(map.getMinRT(), 2.0)
  TEST_REAL_SIMILAR(map.getMinMZ(), 3.0)

  // two points
  feature2.setUniqueId(2);
	f.insert(1,feature2);
	map.push_back(f);
	map.updateRanges();
  TEST_REAL_SIMILAR(map.getMinIntensity(), 0.5)
  TEST_REAL_SIMILAR(map.getMaxIntensity(), 1.0)
  TEST_REAL_SIMILAR(map.getMaxRT(), 2.0)
  TEST_REAL_SIMILAR(map.getMaxMZ(), 3.0)
  TEST_REAL_SIMILAR(map.getMinRT(), 0.0)
  TEST_REAL_SIMILAR(map.getMinMZ(), 2.5)

	// four points
  feature3.setUniqueId(3);
	f.insert(1,feature3);
  feature4.setUniqueId(4);
	f.insert(1,feature4);
	map.push_back(f);
	map.updateRanges();
  TEST_REAL_SIMILAR(map.getMinIntensity(), 0.01)
  TEST_REAL_SIMILAR(map.getMaxIntensity(), 1.0)
  TEST_REAL_SIMILAR(map.getMaxRT(), 10.5)
  TEST_REAL_SIMILAR(map.getMaxMZ(), 3.0)
  TEST_REAL_SIMILAR(map.getMinRT(), 0.0)
  TEST_REAL_SIMILAR(map.getMinMZ(), 0.0)
END_SECTION

START_SECTION((ConsensusMap& appendRows(const ConsensusMap &rhs)))
{
  ConsensusMap m1, m2, m3;
  // adding empty maps has no effect:
  m1.appendRows(m2) ;
  TEST_EQUAL(m1, m3);

  // with content:
  ConsensusFeature f1;
  f1.setMZ(100.12);
  m1.push_back(f1);
  m3 = m1;
  m1.appendRows(m2);
  TEST_EQUAL(m1, m3);

  // test basic classes
  m1.setIdentifier ("123");
  m1.getDataProcessing().resize(1);
  m1.getProteinIdentifications().resize(1);
  m1.getUnassignedPeptideIdentifications().resize(1);
  m1.ensureUniqueId();
  m1.getColumnHeaders()[0].filename = "m1";

  m2.setIdentifier ("321");
  m2.getDataProcessing().resize(2);
  m2.getProteinIdentifications().resize(2);
  m2.getUnassignedPeptideIdentifications().resize(2);
  m2.push_back(ConsensusFeature());
  m2.push_back(ConsensusFeature());
  m2.getColumnHeaders()[1].filename = "m2";

  m1.appendRows(m2);
  TEST_EQUAL(m1.getIdentifier(), "");
  TEST_EQUAL(UniqueIdInterface::isValid(m1.getUniqueId()), false);
  TEST_EQUAL(m1.getDataProcessing().size(), 3);
  TEST_EQUAL(m1.getProteinIdentifications().size(),3);
  TEST_EQUAL(m1.getUnassignedPeptideIdentifications().size(),3);
  TEST_EQUAL(m1.size(),3);
  TEST_EQUAL(m1.getColumnHeaders().size(), 2);
}
END_SECTION

START_SECTION((ConsensusMap& appendColumns(const ConsensusMap &rhs)))
{
  ConsensusMap m1, m2;

  // Test1: adding empty map has no effect:
  m1.appendColumns(ConsensusMap()) ;
  TEST_EQUAL(m1, ConsensusMap());

  // one consensus feature with one element referencing the first map
  Feature f1;
  f1.setRT(1);
  f1.setMZ(1);
  f1.setIntensity(1);
  f1.setUniqueId(1);
  ConsensusFeature cf1;
  cf1.insert(0, f1, 0); // map = 0, feature 1, element = 0
  cf1.setMZ(100.12);
  m1.push_back(cf1);
  // m1 now contains one consensus feature with one element associated with map 0

  // Test2: adding empty map to map with content
  ConsensusMap old_m1 = m1;
  m1.appendColumns(ConsensusMap());
  TEST_EQUAL(m1, old_m1);

  m1.setIdentifier("123");
  m1.getDataProcessing().resize(1);
  m1.getProteinIdentifications().resize(1);
  m1.getUnassignedPeptideIdentifications().resize(1);
  m1.ensureUniqueId();
  m1.getColumnHeaders()[0].filename = "m1";

  m2.setIdentifier("321");
  m2.getDataProcessing().resize(2);
  m2.getProteinIdentifications().resize(2);
  m2.getUnassignedPeptideIdentifications().resize(2);
  m2.getColumnHeaders()[0].filename = "m2_1";
  m2.getColumnHeaders()[1].filename = "m2_2";

  // one consensus feature with two elements referencing the first and second map
  Feature f2, f3;
  f2.setRT(2);
  f2.setMZ(2);
  f2.setIntensity(2);
  f2.setUniqueId(2);
  f3.setRT(3);
  f3.setMZ(3);
  f3.setIntensity(3);
  f3.setUniqueId(3);
  ConsensusFeature cf2;
  cf2.insert(0, f2, 0); // first map, feature2, first element
  cf2.insert(1, f3, 1); // second map, feature3, second element
  m2.push_back(cf2);

  // append columns of m2 to m1
  m1.appendColumns(m2); // now contains 1 (m1) + 2 columns (m2)

  TEST_EQUAL(m1.getIdentifier(), "");
  TEST_EQUAL(UniqueIdInterface::isValid(m1.getUniqueId()), false);
  TEST_EQUAL(m1.getDataProcessing().size(), 3);
  TEST_EQUAL(m1.getProteinIdentifications().size(), 3);
  TEST_EQUAL(m1.getUnassignedPeptideIdentifications().size(), 3);
  TEST_EQUAL(m1.size(), 2);
  TEST_EQUAL(m1.getColumnHeaders().size(), 3);
  TEST_EQUAL(m1.getColumnHeaders()[0].filename, "m1");
  TEST_EQUAL(m1.getColumnHeaders()[1].filename, "m2_1");
  TEST_EQUAL(m1.getColumnHeaders()[2].filename, "m2_2");

  auto cfh1 = m1[0].getFeatures();
  TEST_EQUAL(cfh1.begin()->getIntensity(), 1);
  TEST_EQUAL(cfh1.begin()->getUniqueId(), 0);
  TEST_EQUAL(cfh1.begin()->getMapIndex(), 0);

  // test the second consensus feature with two elements
  // they should now reference to the second and third map (map index 1 and 2)
  auto cfh2 = m1[1].getFeatures();
  Size element(0); 
  for (auto & h : cfh2)
  {
    if (element == 0)
    {
      TEST_EQUAL(h.getIntensity(), 2);
      TEST_EQUAL(h.getUniqueId(), 0); // references the unique id of the original feature
      TEST_EQUAL(h.getMapIndex(), 1);
    }
    else
    {
      TEST_EQUAL(h.getIntensity(), 3);
      TEST_EQUAL(h.getUniqueId(), 1); // references the unique id of the original feature
      TEST_EQUAL(h.getMapIndex(), 2);
    }
    ++element;
  }

  // match-between-runs transfers (as written by PipEchoAlgorithm) are shifted like the features,
  // e.g. when ProteomicsLFQ merges the consensus maps of its fractions
  {
    const std::string& key = Constants::UserParam::MBR_TRANSFER_MAP_INDICES;
    ConsensusMap lhs, rhs;
    lhs.getColumnHeaders()[0].filename = "fraction1_run1";
    lhs.getColumnHeaders()[1].filename = "fraction1_run2";
    rhs.getColumnHeaders()[0].filename = "fraction2_run1";
    rhs.getColumnHeaders()[1].filename = "fraction2_run2";

    ConsensusFeature lhs_cf;
    lhs_cf.insert(0, f1, 0);
    lhs_cf.insert(1, f2, 1);
    lhs_cf.setMetaValue(key, IntList{1});
    lhs.push_back(lhs_cf);

    ConsensusFeature rhs_cf_transfer, rhs_cf_no_transfer;
    rhs_cf_transfer.insert(0, f1, 0);
    rhs_cf_transfer.insert(1, f2, 1);
    rhs_cf_transfer.setMetaValue(key, IntList{0, 1});
    rhs_cf_transfer.setMetaValue(Constants::UserParam::MBR_TRANSFER_QVALUES, DoubleList{0.01, 0.02});
    rhs_cf_no_transfer.insert(1, f3, 2);
    rhs.push_back(rhs_cf_transfer);
    rhs.push_back(rhs_cf_no_transfer);

    lhs.appendColumns(rhs);

    TEST_EQUAL(lhs.size(), 3);
    TEST_EQUAL(lhs.getColumnHeaders().size(), 4);
    // the features of lhs keep their map indices
    TEST_EQUAL(lhs[0].getMetaValue(key) == DataValue(IntList{1}), true);
    // those of rhs now reference the third and fourth map, as their features do
    IntList shifted = lhs[1].getMetaValue(key);
    TEST_EQUAL(shifted.size(), 2);
    TEST_EQUAL(shifted[0], 2);
    TEST_EQUAL(shifted[1], 3);
    for (const FeatureHandle& h : lhs[1].getFeatures())
    {
      TEST_EQUAL(std::find(shifted.begin(), shifted.end(), static_cast<Int>(h.getMapIndex())) != shifted.end(), true);
    }
    // the q-values do not reference maps and stay as they are
    DoubleList q_values = lhs[1].getMetaValue(Constants::UserParam::MBR_TRANSFER_QVALUES);
    TEST_EQUAL(q_values.size(), 2);
    TEST_REAL_SIMILAR(q_values[0], 0.01);
    TEST_REAL_SIMILAR(q_values[1], 0.02);
    // a feature without transfers does not get any
    TEST_EQUAL(lhs[2].metaValueExists(key), false);
  }
}
END_SECTION

START_SECTION(([EXTRA] appendColumns shifts the map indices of the identification data))
{
  ConsensusMap lhs;
  ConsensusXMLFile().load(OPENMS_GET_TEST_DATA_PATH("ExperimentalDesign_ProteomicsLFQ_1_subset_out.consensusXML"), lhs);
  // the columns of the other map come from another search
  ConsensusMap rhs = lhs;
  for (auto& run : rhs.getProteinIdentifications())
    run.setIdentifier(run.getIdentifier() + "_rhs");
  const auto rename = [](PeptideIdentificationList& ids) {
    for (auto& id : ids)
      id.setIdentifier(id.getIdentifier() + "_rhs");
  };
  UInt64 unique_id = 1;
  for (auto& feature : rhs)
  {
    rename(feature.getPeptideIdentifications());
    feature.setUniqueId(unique_id++); // no conflicts, which would get random replacements
  }
  rename(rhs.getUnassignedPeptideIdentifications());
  IdentificationDataConverter::importConsensusIDs(lhs);
  IdentificationDataConverter::importConsensusIDs(rhs);
  // the map indices of the identifications, per run
  const auto indices = [](const IdentificationData& data) {
    std::map<std::string, std::multiset<Size>> result;
    for (const auto& run : data.getRuns())
      for (const auto& source : run.getSources())
        for (const auto& query : source.identifications)
          if (query.metaValueExists("map_index")) result[run.getUuid()].insert(static_cast<Size>(query.getMetaValue("map_index")));
    return result;
  };
  const auto lhs_indices = indices(lhs.getIdentificationData());
  const auto rhs_indices = indices(rhs.getIdentificationData());
  ABORT_IF(lhs_indices.empty() || rhs_indices.empty())
  const Size columns = lhs.getColumnHeaders().size();
  ConsensusMap appended = lhs;
  appended.appendColumns(rhs);
  const auto appended_indices = indices(appended.getIdentificationData());
  for (const auto& [uuid, values] : lhs_indices)
  {
    TEST_TRUE(appended_indices.at(uuid) == values)
  }
  for (const auto& [uuid, values] : rhs_indices)
  {
    std::multiset<Size> shifted;
    for (Size value : values) shifted.insert(value + columns);
    TEST_TRUE(appended_indices.at(uuid) == shifted)
  }
  // the features of rhs keep their links
  for (Size i = 0; i < rhs.size(); ++i)
  {
    TEST_TRUE(appended[lhs.size() + i].getIDMatches() == rhs[i].getIDMatches())
  }
  // identifications of a run in both maps cannot refer to the columns of both
  const ConsensusMap before = lhs;
  TEST_EXCEPTION(Exception::InvalidValue, lhs.appendColumns(before))
  TEST_TRUE(lhs == before)
}
END_SECTION

const ConsensusMap map_const_1 = []() {
  ConsensusMap map1;
  map1.resize(3);
  map1.setMetaValue("meta",std::string("value"));
  map1.setIdentifier("lsid");
  map1.getColumnHeaders()[0].filename = "blub";
  map1.getColumnHeaders()[0].size = 47;
  map1.getColumnHeaders()[0].label = "label";
  map1.getColumnHeaders()[0].setMetaValue("meta",std::string("meta"));
  map1.getDataProcessing().resize(1);
  map1.setExperimentType("labeled_MS2");
  map1.getProteinIdentifications().resize(1);
  map1.getUnassignedPeptideIdentifications().resize(1);
  return map1;
}();



START_SECTION((ConsensusMap& operator = (const ConsensusMap& source)))
  //assignment
  ConsensusMap map2;
  map2 = map_const_1;
  TEST_EQUAL(map2.size(), 3)
  TEST_EQUAL(map2.getIdentifier(), "lsid")
  TEST_EQUAL(map2.getMetaValue("meta").toString(),"value")

  TEST_EQUAL(map2.getColumnHeaders()[0].filename == "blub", true)
  TEST_EQUAL(map2.getColumnHeaders()[0].label == "label", true)
  TEST_EQUAL(map2.getColumnHeaders()[0].size == 47, true)
	TEST_EQUAL(map2.getColumnHeaders()[0].getMetaValue("meta") == "meta", true)
  TEST_EQUAL(map2.getExperimentType(), "labeled_MS2")

  TEST_EQUAL(map2.getDataProcessing().size(),1)
	TEST_EQUAL(map2.getProteinIdentifications().size(),1)
	TEST_EQUAL(map2.getUnassignedPeptideIdentifications().size(),1)

  //assignment of empty object
  ConsensusMap map2_empty;
  map2 = map2_empty;
  TEST_EQUAL(map2.getIdentifier(),"")
  TEST_EQUAL(map2.getColumnHeaders().size(),0)
  TEST_EQUAL(map2.getExperimentType(),"label-free") // default
  TEST_EQUAL(map2.getDataProcessing().size(),0)
	TEST_EQUAL(map2.getProteinIdentifications().size(),0)
	TEST_EQUAL(map2.getUnassignedPeptideIdentifications().size(),0)
END_SECTION

START_SECTION((ConsensusMap(const ConsensusMap& source)))
  ConsensusMap map2(map_const_1);
  TEST_EQUAL(map2.getIdentifier(),"lsid")
  TEST_EQUAL(map2.getMetaValue("meta").toString(),"value")
  TEST_EQUAL(map2.getColumnHeaders()[0].filename == "blub", true)
  TEST_EQUAL(map2.getColumnHeaders()[0].label == "label", true)
  TEST_EQUAL(map2.getColumnHeaders()[0].size == 47, true)
	TEST_EQUAL(map2.getColumnHeaders()[0].getMetaValue("meta") == "meta", true)
  TEST_EQUAL(map2.getExperimentType(),"labeled_MS2")
  TEST_EQUAL(map2.getDataProcessing().size(),1)
	TEST_EQUAL(map2.getProteinIdentifications().size(),1);
	TEST_EQUAL(map2.getUnassignedPeptideIdentifications().size(),1);
END_SECTION



START_SECTION((ConsensusMap& operator = (ConsensusMap&& source)))
  static_assert(std::is_move_assignable_v<ConsensusMap>);
  //assignment
  ConsensusMap map2;
  map2 = ConsensusMap(map_const_1); // move
  TEST_EQUAL(map2.size(), 3)
  TEST_EQUAL(map2.getIdentifier(), "lsid")
  TEST_EQUAL(map2.getMetaValue("meta").toString(),"value")

  TEST_EQUAL(map2.getColumnHeaders()[0].filename == "blub", true)
  TEST_EQUAL(map2.getColumnHeaders()[0].label == "label", true)
  TEST_EQUAL(map2.getColumnHeaders()[0].size == 47, true)
	TEST_EQUAL(map2.getColumnHeaders()[0].getMetaValue("meta") == "meta", true)
  TEST_EQUAL(map2.getExperimentType(), "labeled_MS2")

  TEST_EQUAL(map2.getDataProcessing().size(),1)
	TEST_EQUAL(map2.getProteinIdentifications().size(),1)
	TEST_EQUAL(map2.getUnassignedPeptideIdentifications().size(),1)

  //assignment of empty object
  ConsensusMap map2_empty;
  map2 = std::move(map2_empty); // move
  TEST_EQUAL(map2.getIdentifier(), "")
  TEST_EQUAL(map2.getColumnHeaders().size(), 0)
  TEST_EQUAL(map2.getExperimentType(), "label-free") // default
  TEST_EQUAL(map2.getDataProcessing().size(), 0)
  TEST_EQUAL(map2.getProteinIdentifications().size(), 0)
  TEST_EQUAL(map2.getUnassignedPeptideIdentifications().size(), 0)
  END_SECTION

START_SECTION((ConsensusMap(ConsensusMap && source)))
  static_assert(std::is_move_constructible_v<ConsensusMap>);
  ConsensusMap mp_source(map_const_1);
  ConsensusMap map2(std::move(mp_source));
  TEST_EQUAL(map2.getIdentifier(),"lsid")
  TEST_EQUAL(map2.getMetaValue("meta").toString(),"value")
  TEST_EQUAL(map2.getColumnHeaders()[0].filename == "blub", true)
  TEST_EQUAL(map2.getColumnHeaders()[0].label == "label", true)
  TEST_EQUAL(map2.getColumnHeaders()[0].size == 47, true)
	TEST_EQUAL(map2.getColumnHeaders()[0].getMetaValue("meta") == "meta", true)
  TEST_EQUAL(map2.getExperimentType(),"labeled_MS2")
  TEST_EQUAL(map2.getDataProcessing().size(),1)
	TEST_EQUAL(map2.getProteinIdentifications().size(),1);
	TEST_EQUAL(map2.getUnassignedPeptideIdentifications().size(),1);
END_SECTION


START_SECTION((ConsensusMap(size_type n)))
  ConsensusMap cons_map(5);

  TEST_EQUAL(cons_map.size(),5)
END_SECTION

/////

START_SECTION(([ConsensusMap::ColumnHeader] ColumnHeader()))
  ConsensusMap::ColumnHeader* fd_ptr = new ConsensusMap::ColumnHeader();;
  ConsensusMap::ColumnHeader* fd_nullPointer = nullptr;
  TEST_NOT_EQUAL(fd_ptr, fd_nullPointer)
  delete fd_ptr;
END_SECTION

START_SECTION((const ColumnHeaders& getColumnHeaders() const))
  ConsensusMap cons_map;

  TEST_EQUAL(cons_map.getColumnHeaders().size(),0)
END_SECTION

START_SECTION((ColumnHeaders& getColumnHeaders()))
  ConsensusMap cons_map;

  cons_map.getColumnHeaders()[0].filename = "blub";
  TEST_EQUAL(cons_map.getColumnHeaders()[0].filename == "blub", true)
END_SECTION

START_SECTION((const std::string& getExperimentType() const))
  ConsensusMap cons_map;
	TEST_EQUAL(cons_map.getExperimentType() == "label-free", true)
END_SECTION

START_SECTION((void setExperimentType(const std::string& experiment_type)))
  ConsensusMap cons_map;
	cons_map.setExperimentType("labeled_MS2");
  TEST_EQUAL(cons_map.getExperimentType(),"labeled_MS2")
END_SECTION

START_SECTION((void swap(ConsensusMap& from)))
	ConsensusMap map1, map2;
	ConsensusFeature f;
	f.insert(1,Feature());
	map1.push_back(f);
  map1.getColumnHeaders()[1].filename = "bla";
	map1.getColumnHeaders()[1].size = 5;
	map1.setIdentifier("LSID");
	map1.setExperimentType("labeled_MS2");
	map1.getDataProcessing().resize(1);
	map1.getProteinIdentifications().resize(1);
	map1.getUnassignedPeptideIdentifications().resize(1);

	map1.swap(map2);

	TEST_EQUAL(map1.size(),0)
	TEST_EQUAL(map1.getColumnHeaders().size(),0)
	TEST_EQUAL(map1.getIdentifier(),"")
  TEST_EQUAL(map1.getDataProcessing().size(),0)
	TEST_EQUAL(map1.getProteinIdentifications().size(),0);
	TEST_EQUAL(map1.getUnassignedPeptideIdentifications().size(),0);

	TEST_EQUAL(map2.size(),1)
	TEST_EQUAL(map2.getColumnHeaders().size(),1)
	TEST_EQUAL(map2.getIdentifier(),"LSID")
  TEST_EQUAL(map2.getExperimentType(),"labeled_MS2")
  TEST_EQUAL(map2.getDataProcessing().size(),1)
	TEST_EQUAL(map2.getProteinIdentifications().size(),1);
	TEST_EQUAL(map2.getUnassignedPeptideIdentifications().size(),1);
END_SECTION

START_SECTION((bool operator == (const ConsensusMap& rhs) const))
	ConsensusMap empty,edit;

	TEST_TRUE(empty == edit);

	edit.setIdentifier("lsid");;
	TEST_EQUAL(empty==edit, false);

	edit = empty;
	edit.push_back(ConsensusFeature(feature1));
	TEST_EQUAL(empty==edit, false);

	edit = empty;
	edit.getDataProcessing().resize(1);
	TEST_EQUAL(empty==edit, false);

	edit = empty;
	edit.setMetaValue("bla", 4.1);
	TEST_EQUAL(empty==edit, false);

	edit = empty;
	edit.getColumnHeaders()[0].filename = "bla";
	TEST_EQUAL(empty==edit, false);

	edit = empty;
	edit.setExperimentType("labeled_MS2");
	TEST_EQUAL(empty==edit, false);

	edit = empty;
	edit.getProteinIdentifications().resize(10);
	TEST_EQUAL(empty==edit, false);

	edit = empty;
	edit.getUnassignedPeptideIdentifications().resize(10);
	TEST_EQUAL(empty==edit, false);

	edit = empty;
	edit.setExperimentType("labeled_MS2");
	TEST_EQUAL(empty==edit, false);

	edit = empty;
	edit.push_back(ConsensusFeature(feature1));
	edit.push_back(ConsensusFeature(feature2));
	edit.updateRanges();
	edit.clear(false);
	TEST_EQUAL(empty==edit, false);
END_SECTION

START_SECTION((bool operator != (const ConsensusMap& rhs) const))
	ConsensusMap empty,edit;

	TEST_EQUAL(empty!=edit, false);

	edit.setIdentifier("lsid");;
	TEST_FALSE(empty == edit);

	edit = empty;
	edit.push_back(ConsensusFeature(feature1));
	TEST_FALSE(empty == edit);

	edit = empty;
	edit.getDataProcessing().resize(1);
	TEST_FALSE(empty == edit);

	edit = empty;
	edit.setMetaValue("bla", 4.1);
	TEST_FALSE(empty == edit);

	edit = empty;
	edit.getColumnHeaders()[0].filename = "bla";
	TEST_FALSE(empty == edit)

	edit = empty;
	edit.setExperimentType("labeled_MS2");
	TEST_FALSE(empty == edit);

	edit = empty;
	edit.getProteinIdentifications().resize(10);
	TEST_FALSE(empty == edit);

	edit = empty;
	edit.getUnassignedPeptideIdentifications().resize(10);
	TEST_FALSE(empty == edit);

	edit = empty;
	edit.push_back(ConsensusFeature(feature1));
	edit.push_back(ConsensusFeature(feature2));
	edit.updateRanges();
	edit.clear(false);
	TEST_FALSE(empty == edit);
END_SECTION


START_SECTION((void sortByIntensity(bool reverse=false)))
{
  NOT_TESTABLE; // tested within TOPP TextExporter
}
END_SECTION

START_SECTION((void sortByRT()))
{
  NOT_TESTABLE; // tested within TOPP TextExporter
}
END_SECTION

START_SECTION((void sortByMZ()))
{
  NOT_TESTABLE; // tested within TOPP TextExporter
}
END_SECTION

START_SECTION((void sortByPosition()))
{
  NOT_TESTABLE; // tested within TOPP TextExporter
}
END_SECTION

START_SECTION((void sortByQuality(bool reverse=false)))
{
  NOT_TESTABLE; // tested within TOPP TextExporter
}
END_SECTION

START_SECTION((void sortBySize()))
{
  NOT_TESTABLE; // tested within TOPP TextExporter
}
END_SECTION

START_SECTION((void sortByMaps()))
{
  NOT_TESTABLE; // tested within TOPP TextExporter
}
END_SECTION

START_SECTION((void sortPeptideIdentificationsByMapIndex()))
{
  NOT_TESTABLE; // tested within TOPP IDMapper
}
END_SECTION

START_SECTION((void clear(bool clear_meta_data = true)))
{
  ConsensusMap map1;
	ConsensusFeature f;
	f.insert(1,Feature());
	map1.push_back(f);
  map1.getColumnHeaders()[1].filename = "bla";
	map1.getColumnHeaders()[1].size = 5;
	map1.setIdentifier("LSID");
	map1.setExperimentType("labeled_MS2");
	map1.getDataProcessing().resize(1);
	map1.getProteinIdentifications().resize(1);
	map1.getUnassignedPeptideIdentifications().resize(1);
	
	map1.clear(false);
	TEST_EQUAL(map1.size(), 0)
	TEST_EQUAL(map1 == ConsensusMap(),false)
  TEST_EQUAL(map1.empty(),true)

	map1.clear(true);
  TEST_EQUAL(map1.size(), 0)
  TEST_EQUAL(map1 == ConsensusMap(),true)
	TEST_EQUAL(map1.empty(),true)
}
END_SECTION

START_SECTION((template < typename Type > Size applyMemberFunction(Size(Type::*member_function)())))
{
  ConsensusMap cm;
  cm.push_back(ConsensusFeature());
  cm.push_back(ConsensusFeature());
  cm.push_back(ConsensusFeature());

  TEST_EQUAL(cm.applyMemberFunction(&UniqueIdInterface::hasInvalidUniqueId),4);
  cm.setUniqueId();
  TEST_EQUAL(cm.applyMemberFunction(&UniqueIdInterface::hasInvalidUniqueId),3);
  cm.applyMemberFunction(&UniqueIdInterface::setUniqueId);
  TEST_EQUAL(cm.applyMemberFunction(&UniqueIdInterface::hasValidUniqueId),4);
  TEST_EQUAL(cm.applyMemberFunction(&UniqueIdInterface::hasInvalidUniqueId),0);
  cm.begin()->clearUniqueId();
  TEST_EQUAL(cm.applyMemberFunction(&UniqueIdInterface::hasValidUniqueId),3);
  TEST_EQUAL(cm.applyMemberFunction(&UniqueIdInterface::hasInvalidUniqueId),1);
}
END_SECTION

START_SECTION((template < typename Type > Size applyMemberFunction(Size(Type::*member_function)() const ) const ))
{
  ConsensusMap cm;
  ConsensusMap const & cmc(cm);
  cm.push_back(ConsensusFeature());
  cm.push_back(ConsensusFeature());
  cm.push_back(ConsensusFeature());

  TEST_EQUAL(cmc.applyMemberFunction(&UniqueIdInterface::hasInvalidUniqueId),4);
  cm.setUniqueId();
  TEST_EQUAL(cmc.applyMemberFunction(&UniqueIdInterface::hasInvalidUniqueId),3);
  cm.applyMemberFunction(&UniqueIdInterface::setUniqueId);
  TEST_EQUAL(cmc.applyMemberFunction(&UniqueIdInterface::hasValidUniqueId),4);
  TEST_EQUAL(cm.applyMemberFunction(&UniqueIdInterface::hasInvalidUniqueId),0);
  cm.begin()->clearUniqueId();
  TEST_EQUAL(cmc.applyMemberFunction(&UniqueIdInterface::hasValidUniqueId),3);
  TEST_EQUAL(cmc.applyMemberFunction(&UniqueIdInterface::hasInvalidUniqueId),1);
}
END_SECTION

START_SECTION(void split(std::vector<FeatureMap>& fmaps, SplitMeta mode = SplitMeta::DISCARD) const)
{
  // prepare test data
  ConsensusMap cm;
  auto& headers = cm.getColumnHeaders();
  headers[0].filename = "file.FeatureXML";
  headers[1].filename = "file2.FeatureXML";

  ConsensusFeature cf1, cf2;
  cf1.insert(FeatureHandle(0, Peak2D({ 10, 433.33 }, 100000), 0));
  cf1.insert(FeatureHandle(1, Peak2D({ 11, 434.33 }, 200000), 0));

  ProteinIdentification run0, run1, unused;
  run0.setIdentifier("run_0");
  run1.setIdentifier("run_1");
  unused.setIdentifier("unused");
  cm.setProteinIdentifications({run0, run1, unused});

  PeptideIdentification id1, id2;
  id1.setIdentifier("run_0");
  id1.setRT(10);
  id1.insertHit(PeptideHit(0.1, 1, 3, AASequence::fromString("AAA")));
  id1.setMetaValue("map_index", 0);
  cf1.getPeptideIdentifications().push_back(id1);
  cf1.setMetaValue("test", "some information");
  cm.push_back(cf1);

  cf2.insert(FeatureHandle(0, Peak2D({ 20, 433.33 }, 300000), 0));
  cf2.insert(FeatureHandle(1, Peak2D({ 21, 433.33 }, 400000), 0));
  id2.setIdentifier("run_1");
  id2.setRT(20);
  id2.insertHit(PeptideHit(0.1, 1, 3, AASequence::fromString("WWW")));
  id2.setMetaValue("map_index", 1);
  cf2.getPeptideIdentifications().push_back(id2);

  cm.push_back(cf2);

  PeptideIdentification uid1, uid2;
  uid1.setIdentifier("run_0");
  uid2.setIdentifier("run_1");
  uid1.insertHit(PeptideHit(0.1, 1, 3, AASequence::fromString("LLL")));
  uid1.setMetaValue("map_index", 0);
  uid2.insertHit(PeptideHit(0.1, 1, 3, AASequence::fromString("KKK")));
  uid2.setMetaValue("map_index", 1);
  cm.getUnassignedPeptideIdentifications().push_back(uid1);
  cm.getUnassignedPeptideIdentifications().push_back(uid2);

  vector<FeatureMap> fmaps;

  // test with non iso analyze data
  fmaps = cm.split(ConsensusMap::SplitMeta::DISCARD);
  ABORT_IF(fmaps.size() != 2);
  ABORT_IF(fmaps[0].size() != 2);
  ABORT_IF(fmaps[1].size() != 2);
  // map 0
  TEST_EQUAL(fmaps[0][0].getRT(), 10);
  TEST_EQUAL(fmaps[0][0].getIntensity(), 100000);
  TEST_EQUAL(fmaps[0][0].getPeptideIdentifications()[0].getHits()[0].getSequence().toString(), "AAA");
  TEST_EQUAL(fmaps[0][0].metaValueExists("test"), false);
  TEST_EQUAL(fmaps[0][1].getRT(), 20);
  TEST_EQUAL(fmaps[0][1].getIntensity(), 300000);
  TEST_EQUAL(fmaps[0][1].getPeptideIdentifications().empty(), true);
  // map 1
  TEST_EQUAL(fmaps[1][0].getRT(), 11);
  TEST_EQUAL(fmaps[1][0].getIntensity(), 200000);
  TEST_EQUAL(fmaps[1][0].getPeptideIdentifications().empty(), true);
  TEST_EQUAL(fmaps[1][1].getRT(), 21);
  TEST_EQUAL(fmaps[1][1].getIntensity(), 400000);
  TEST_EQUAL(fmaps[1][1].getPeptideIdentifications()[0].getHits()[0].getSequence().toString(), "WWW");
  TEST_EQUAL(fmaps[0].getUnassignedPeptideIdentifications()[0].getHits()[0].getSequence().toString(), "LLL");
  TEST_EQUAL(fmaps[1].getUnassignedPeptideIdentifications()[0].getHits()[0].getSequence().toString(), "KKK");
  // every peptide identification keeps its protein identification run (search run)
  for (const FeatureMap& fmap : fmaps)
  {
    TEST_EQUAL(fmap.getProteinIdentifications().size(), 1)
    TEST_EQUAL(fmap.getProteinIdentifications()[0].getIdentifier(), "run_" + std::to_string(&fmap - fmaps.data()))
  }

  // test with iso analyze data
  DataProcessing p;
  set<DataProcessing::ProcessingAction> actions;
  actions.insert(DataProcessing::QUANTITATION);
  p.setProcessingActions(actions);
  p.setSoftware(Software("IsobaricAnalyzer"));
  cm.getDataProcessing().push_back(p);
  fmaps = cm.split(ConsensusMap::SplitMeta::DISCARD);
  ABORT_IF(fmaps.size() != 2);
  ABORT_IF(fmaps[0].size() != 2);
  ABORT_IF(fmaps[1].size() != 2);
  const auto pi00 = fmaps[0][0].getPeptideIdentifications();
  const auto pi01 = fmaps[0][1].getPeptideIdentifications();
  TEST_EQUAL(pi00[0].getHits()[0].getSequence(),AASequence::fromString("AAA"));
  TEST_EQUAL(pi01[0].getHits()[0].getSequence(),AASequence::fromString("WWW"));
  TEST_EQUAL(fmaps[0].getUnassignedPeptideIdentifications()[0].getHits()[0].getSequence(),AASequence::fromString("LLL"));
  TEST_EQUAL(fmaps[0].getUnassignedPeptideIdentifications()[1].getHits()[0].getSequence(),AASequence::fromString("KKK"));
  TEST_EQUAL(fmaps[1][0].getPeptideIdentifications().empty(), true);
  TEST_EQUAL(fmaps[1][1].getPeptideIdentifications().empty(), true);

  // test different all meta value modes
  fmaps = cm.split(ConsensusMap::SplitMeta::COPY_FIRST);
  ABORT_IF(fmaps.size() != 2);
  ABORT_IF(fmaps[0].size() != 2);
  ABORT_IF(fmaps[1].size() != 2);
  TEST_EQUAL(fmaps[0][0].metaValueExists("test"), true);
  TEST_EQUAL(fmaps[0][0].getMetaValue("test"), "some information");
  TEST_EQUAL(fmaps[1][0].metaValueExists("test"), false);
  
  fmaps = cm.split(ConsensusMap::SplitMeta::COPY_ALL);
  ABORT_IF(fmaps.size() != 2);
  ABORT_IF(fmaps[0].size() != 2);
  ABORT_IF(fmaps[1].size() != 2);
  TEST_EQUAL(fmaps[0][0].metaValueExists("test"), true);
  TEST_EQUAL(fmaps[0][0].getMetaValue("test"),"some information");
  TEST_EQUAL(fmaps[1][0].metaValueExists("test"), true);
  TEST_EQUAL(fmaps[1][0].getMetaValue("test"),"some information");
}
END_SECTION

START_SECTION([EXTRA] split() with non-contiguous column keys (map indices 0 and 3))
{
  // Column headers are keyed by map index and the keys need not be contiguous (e.g. after
  // 'FileFilter -consensus:map 0 3'). The k-th FeatureMap must hold the k-th column in key order,
  // i.e. map index 3 ends up at position 1, not at the (non-existing) position 3.
  ConsensusMap cm;
  auto& headers = cm.getColumnHeaders();
  headers[0].filename = "file.FeatureXML";
  headers[3].filename = "file4.FeatureXML";

  ConsensusFeature cf;
  cf.insert(FeatureHandle(0, Peak2D({ 10, 433.33 }, 100000), 0));
  cf.insert(FeatureHandle(3, Peak2D({ 11, 434.33 }, 200000), 0));
  PeptideIdentification id3;
  id3.setRT(11);
  id3.insertHit(PeptideHit(0.1, 1, 3, AASequence::fromString("WWW")));
  id3.setMetaValue("map_index", 3);
  cf.getPeptideIdentifications().push_back(id3);
  cf.setMetaValue("test", "some information");
  cm.push_back(cf);

  PeptideIdentification uid3;
  uid3.insertHit(PeptideHit(0.1, 1, 3, AASequence::fromString("KKK")));
  uid3.setMetaValue("map_index", 3);
  cm.getUnassignedPeptideIdentifications().push_back(uid3);

  vector<FeatureMap> fmaps = cm.split(ConsensusMap::SplitMeta::COPY_ALL);
  ABORT_IF(fmaps.size() != 2);
  ABORT_IF(fmaps[0].size() != 1);
  ABORT_IF(fmaps[1].size() != 1);
  // position 0 <-> map index 0
  TEST_EQUAL(fmaps[0][0].getRT(), 10);
  TEST_EQUAL(fmaps[0][0].getIntensity(), 100000);
  TEST_EQUAL(fmaps[0][0].getPeptideIdentifications().empty(), true);
  TEST_EQUAL(fmaps[0].getUnassignedPeptideIdentifications().empty(), true);
  // position 1 <-> map index 3
  TEST_EQUAL(fmaps[1][0].getRT(), 11);
  TEST_EQUAL(fmaps[1][0].getIntensity(), 200000);
  ABORT_IF(fmaps[1][0].getPeptideIdentifications().size() != 1);
  TEST_EQUAL(fmaps[1][0].getPeptideIdentifications()[0].getHits()[0].getSequence().toString(), "WWW");
  ABORT_IF(fmaps[1].getUnassignedPeptideIdentifications().size() != 1);
  TEST_EQUAL(fmaps[1].getUnassignedPeptideIdentifications()[0].getHits()[0].getSequence().toString(), "KKK");
  // COPY_ALL: the meta values of the consensus feature reach both maps
  TEST_EQUAL(fmaps[0][0].getMetaValue("test"), "some information");
  TEST_EQUAL(fmaps[1][0].getMetaValue("test"), "some information");

  // column keys without map index 0 (e.g. a consensusXML with <map id="1"> and <map id="2"> only)
  ConsensusMap cm12;
  cm12.getColumnHeaders()[1].filename = "file2.FeatureXML";
  cm12.getColumnHeaders()[2].filename = "file3.FeatureXML";
  ConsensusFeature cf12;
  cf12.insert(FeatureHandle(1, Peak2D({ 20, 500.5 }, 300000), 0));
  cf12.insert(FeatureHandle(2, Peak2D({ 21, 501.5 }, 400000), 0));
  cm12.push_back(cf12);
  fmaps = cm12.split(ConsensusMap::SplitMeta::DISCARD);
  ABORT_IF(fmaps.size() != 2);
  ABORT_IF(fmaps[0].size() != 1);
  ABORT_IF(fmaps[1].size() != 1);
  TEST_EQUAL(fmaps[0][0].getRT(), 20);
  TEST_EQUAL(fmaps[1][0].getRT(), 21);
}
END_SECTION

START_SECTION([EXTRA] split() throws Exception::ElementNotFound for a map index without a column header)
{
  ConsensusMap cm;
  cm.getColumnHeaders()[0].filename = "file.FeatureXML";
  cm.getColumnHeaders()[3].filename = "file4.FeatureXML";

  // a FeatureHandle whose map index is not a column header
  {
    ConsensusMap cm_handle(cm);
    ConsensusFeature cf;
    cf.insert(FeatureHandle(0, Peak2D({ 10, 433.33 }, 100000), 0));
    cf.insert(FeatureHandle(2, Peak2D({ 11, 434.33 }, 200000), 0));
    cm_handle.push_back(cf);
    TEST_EXCEPTION_WITH_MESSAGE(Exception::ElementNotFound, cm_handle.split(),
      "the element 'Map index 2 does not name a column of this ConsensusMap. Check input!' could not be found");
  }
  // a PeptideIdentification of a ConsensusFeature whose 'map_index' is not a column header
  {
    ConsensusMap cm_pep(cm);
    ConsensusFeature cf;
    cf.insert(FeatureHandle(0, Peak2D({ 10, 433.33 }, 100000), 0));
    PeptideIdentification id;
    id.insertHit(PeptideHit(0.1, 1, 3, AASequence::fromString("AAA")));
    id.setMetaValue("map_index", 5);
    cf.getPeptideIdentifications().push_back(id);
    cm_pep.push_back(cf);
    TEST_EXCEPTION(Exception::ElementNotFound, cm_pep.split());
  }
  // an unassigned PeptideIdentification whose 'map_index' is not a column header
  {
    ConsensusMap cm_upep(cm);
    PeptideIdentification uid;
    uid.insertHit(PeptideHit(0.1, 1, 3, AASequence::fromString("LLL")));
    uid.setMetaValue("map_index", 7);
    cm_upep.getUnassignedPeptideIdentifications().push_back(uid);
    TEST_EXCEPTION_WITH_MESSAGE(Exception::ElementNotFound, cm_upep.split(),
      "the element 'Map index 7 does not name a column of this ConsensusMap. Check input!' could not be found");
  }
  // IsobaricAnalyzer data without any column header: the unassigned identifications would go to
  // the FeatureMap of map index 0, which does not exist (the result vector is empty)
  {
    ConsensusMap cm_iso;
    DataProcessing p;
    set<DataProcessing::ProcessingAction> actions;
    actions.insert(DataProcessing::QUANTITATION);
    p.setProcessingActions(actions);
    p.setSoftware(Software("IsobaricAnalyzer"));
    cm_iso.getDataProcessing().push_back(p);
    TEST_EXCEPTION(Exception::ElementNotFound, cm_iso.split());
  }
}
END_SECTION

START_SECTION((void setPrimaryMSRunPath(const StringList& s)))
{
  // CPP-113: column_description_ is keyed by map index, and the keys need not be contiguous
  // (e.g. after 'FileFilter -consensus:map 0 3'). column_description_[i] for a sequential i
  // used to silently create a new entry at key i instead of updating the real i-th column by
  // key order, growing the map and leaving the intended column's filename unset.
  ConsensusMap cm;
  cm.getColumnHeaders()[0].filename = "";
  cm.getColumnHeaders()[3].filename = "";

  StringList s;
  s.push_back("first.mzML");
  s.push_back("second.mzML");
  cm.setPrimaryMSRunPath(s);

  TEST_EQUAL(cm.getColumnHeaders().size(), 2)
  TEST_EQUAL(cm.getColumnHeaders().contains(1), false)
  TEST_EQUAL(cm.getColumnHeaders()[0].filename, "first.mzML")
  TEST_EQUAL(cm.getColumnHeaders()[3].filename, "second.mzML")
}
END_SECTION

START_SECTION((void setPrimaryMSRunPath(const StringList& s, MSExperiment& e)))
{
  // The mzML's own recorded primary run (its sourceFile) must be preferred over
  // the caller's fallback list when that run is actually present on disk and
  // names the same file as the fallback.
  std::string tmp;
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
  ConsensusMap cm2;
  cm2.setPrimaryMSRunPath(StringList({filename}), exp);
  StringList result;
  cm2.getPrimaryMSRunPath(result);
  TEST_EQUAL(result.size(), 1)
  TEST_EQUAL(result.size() > 0 && result[0] == abs_path, true)

  // if the recorded run does not exist on disk, the fallback is used, as before
  SourceFile missing_sf;
  missing_sf.setPathToFile(File::toFileURI(dir));
  missing_sf.setNameOfFile("does_not_exist.mzML");
  MSExperiment exp_missing;
  exp_missing.setSourceFiles(std::vector<SourceFile>{missing_sf});

  ConsensusMap cm3;
  cm3.setPrimaryMSRunPath(StringList({"fallback.mzML"}), exp_missing);
  StringList result_missing;
  cm3.getPrimaryMSRunPath(result_missing);
  TEST_EQUAL(result_missing == StringList({"fallback.mzML"}), true)

  // if the recorded run exists but names a different file than the fallback,
  // the fallback is kept -- tools that match runs by name (e.g. IDMapper)
  // must keep seeing the name they already expect, not an unrelated one
  ConsensusMap cm4;
  cm4.setPrimaryMSRunPath(StringList({"other_name.mzML"}), exp);
  StringList result_other_name;
  cm4.getPrimaryMSRunPath(result_other_name);
  TEST_EQUAL(result_other_name == StringList({"other_name.mzML"}), true)
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
