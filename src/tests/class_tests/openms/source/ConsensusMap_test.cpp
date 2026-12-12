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
#include <OpenMS/ANALYSIS/ID/ConsensusMapMergerAlgorithm.h>
#include <OpenMS/FORMAT/ConsensusXMLFile.h>
#include <OpenMS/NativeIdentificationTest.h>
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

// identification data of a map (one run)
IdentificationData id_data;
id_data.addRun("search");
START_SECTION((ConsensusMap()))
	ptr = new ConsensusMap();
	TEST_NOT_EQUAL(ptr, nullPointer)
	TEST_TRUE(ptr->isMetaEmpty())
END_SECTION

START_SECTION((~ConsensusMap()))
	delete ptr;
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
  m1.getIdentificationData().addRun("a");
  m1.ensureUniqueId();
  m1.getColumnHeaders()[0].filename = "m1";

  m2.setIdentifier ("321");
  m2.getDataProcessing().resize(2);
  m2.getIdentificationData().addRun("b");
  m2.getIdentificationData().addRun("c");
  m2.push_back(ConsensusFeature());
  m2.push_back(ConsensusFeature());
  m2.getColumnHeaders()[1].filename = "m2";

  m1.appendRows(m2);
  TEST_EQUAL(m1.getIdentifier(), "");
  TEST_EQUAL(UniqueIdInterface::isValid(m1.getUniqueId()), false);
  TEST_EQUAL(m1.getDataProcessing().size(), 3);
  TEST_EQUAL(m1.getIdentificationData().getRuns().size(), 3);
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
  m1.getIdentificationData().addRun("a");
  m1.ensureUniqueId();
  m1.getColumnHeaders()[0].filename = "m1";

  m2.setIdentifier("321");
  m2.getDataProcessing().resize(2);
  m2.getIdentificationData().addRun("b");
  m2.getIdentificationData().addRun("c");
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
  TEST_EQUAL(m1.getIdentificationData().getRuns().size(), 3);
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
  using namespace OpenMS::Internal::ClassTest;
  ConsensusMap lhs;
  ConsensusXMLFile().load(OPENMS_GET_TEST_DATA_PATH("ExperimentalDesign_ProteomicsLFQ_1_subset_out.consensusXML"), lhs);
  // the columns of the other map come from another search
  auto rhs_ids = identificationsOf(lhs);
  for (auto& run : rhs_ids.proteins)
    run.setIdentifier(run.getIdentifier() + "_rhs");
  const auto rename = [](PeptideIdentificationList& ids) {
    for (auto& id : ids)
      id.setIdentifier(id.getIdentifier() + "_rhs");
  };
  for (auto& [path, peptides] : rhs_ids.features)
    rename(peptides);
  rename(rhs_ids.unassigned);
  ConsensusMap rhs = lhs;
  UInt64 unique_id = 1;
  for (auto& feature : rhs)
    feature.setUniqueId(unique_id++); // no conflicts, which would get random replacements
  setIdentifications(rhs, rhs_ids);

  // the identifications of both maps, those of the other map with the map indices of its columns in the result
  const Size columns = lhs.getColumnHeaders().size();
  const auto shifted = [&](PeptideIdentificationList peptides) {
    for (auto& peptide : peptides)
      if (peptide.metaValueExists("map_index")) peptide.setMetaValue("map_index", columns + Size(peptide.getMetaValue("map_index")));
    return peptides;
  };
  auto expected = identificationsOf(lhs);
  expected.proteins.insert(expected.proteins.end(), rhs_ids.proteins.begin(), rhs_ids.proteins.end());
  for (const auto& [path, peptides] : rhs_ids.features)
  {
    auto appended_path = path;
    appended_path[0] += lhs.size();
    expected.features[appended_path] = shifted(peptides);
  }
  const auto unassigned = shifted(rhs_ids.unassigned);
  expected.unassigned.insert(expected.unassigned.end(), unassigned.begin(), unassigned.end());
  ConsensusMap appended = lhs;
  appended.appendColumns(rhs);
  auto actual = identificationsOf(appended);
  // (unassigned identifications of several runs are in the order of their identifications, i.e. interleaved here)
  const auto sorted = [](PeptideIdentificationList& peptides) {
    std::stable_sort(peptides.begin(), peptides.end(), [](const PeptideIdentification& a, const PeptideIdentification& b) {
      return std::make_tuple(a.getIdentifier(), a.getRT(), a.getMZ()) < std::make_tuple(b.getIdentifier(), b.getRT(), b.getMZ());
    });
  };
  sorted(expected.unassigned);
  sorted(actual.unassigned);
  TEST_EQUAL(identificationDifference(expected, actual), "")

  // identifications of a run in both maps cannot refer to the columns of both
  const ConsensusMap before = lhs;
  TEST_EXCEPTION(Exception::InvalidValue, lhs.appendColumns(before))
  TEST_TRUE(lhs == before)
}
END_SECTION

const ConsensusMap map_const_1 = [&]() {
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
  map1.getIdentificationData() = id_data;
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
	TEST_EQUAL(map2.getIdentificationData().getRuns().size(), 1)

  //assignment of empty object
  ConsensusMap map2_empty;
  map2 = map2_empty;
  TEST_EQUAL(map2.getIdentifier(),"")
  TEST_EQUAL(map2.getColumnHeaders().size(),0)
  TEST_EQUAL(map2.getExperimentType(),"label-free") // default
  TEST_EQUAL(map2.getDataProcessing().size(),0)
	TEST_EQUAL(map2.getIdentificationData().getRuns().size(), 0)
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
	TEST_EQUAL(map2.getIdentificationData().getRuns().size(), 1);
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
	TEST_EQUAL(map2.getIdentificationData().getRuns().size(), 1)

  //assignment of empty object
  ConsensusMap map2_empty;
  map2 = std::move(map2_empty); // move
  TEST_EQUAL(map2.getIdentifier(), "")
  TEST_EQUAL(map2.getColumnHeaders().size(), 0)
  TEST_EQUAL(map2.getExperimentType(), "label-free") // default
  TEST_EQUAL(map2.getDataProcessing().size(), 0)
  TEST_EQUAL(map2.getIdentificationData().getRuns().size(), 0)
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
	TEST_EQUAL(map2.getIdentificationData().getRuns().size(), 1);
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
	map1.getIdentificationData() = id_data;

	map1.swap(map2);

	TEST_EQUAL(map1.size(),0)
	TEST_EQUAL(map1.getColumnHeaders().size(),0)
	TEST_EQUAL(map1.getIdentifier(),"")
  TEST_EQUAL(map1.getDataProcessing().size(),0)
	TEST_EQUAL(map1.getIdentificationData().getRuns().size(), 0);

	TEST_EQUAL(map2.size(),1)
	TEST_EQUAL(map2.getColumnHeaders().size(),1)
	TEST_EQUAL(map2.getIdentifier(),"LSID")
  TEST_EQUAL(map2.getExperimentType(),"labeled_MS2")
  TEST_EQUAL(map2.getDataProcessing().size(),1)
	TEST_EQUAL(map2.getIdentificationData().getRuns().size(), 1);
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
	edit.getIdentificationData() = id_data;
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
	edit.getIdentificationData() = id_data;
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
	map1.getIdentificationData() = id_data;
	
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
  MapPeptideIdentifications ids;
  ids.proteins = {run0, run1, unused};

  PeptideIdentification id1, id2;
  id1.setScoreType("score");
  id2.setScoreType("score");
  id1.setIdentifier("run_0");
  id1.setRT(10);
  id1.insertHit(PeptideHit(0.1, 1, 3, AASequence::fromString("AAA")));
  id1.setMetaValue("map_index", 0);
  ids.features[{0}].push_back(id1);
  cf1.setMetaValue("test", "some information");
  cm.push_back(cf1);

  cf2.insert(FeatureHandle(0, Peak2D({ 20, 433.33 }, 300000), 0));
  cf2.insert(FeatureHandle(1, Peak2D({ 21, 433.33 }, 400000), 0));
  id2.setIdentifier("run_1");
  id2.setRT(20);
  id2.insertHit(PeptideHit(0.1, 1, 3, AASequence::fromString("WWW")));
  id2.setMetaValue("map_index", 1);
  ids.features[{1}].push_back(id2);

  cm.push_back(cf2);

  PeptideIdentification uid1, uid2;
  uid1.setScoreType("score");
  uid2.setScoreType("score");
  uid1.setIdentifier("run_0");
  uid2.setIdentifier("run_1");
  uid1.insertHit(PeptideHit(0.1, 1, 3, AASequence::fromString("LLL")));
  uid1.setMetaValue("map_index", 0);
  uid2.insertHit(PeptideHit(0.1, 1, 3, AASequence::fromString("KKK")));
  uid2.setMetaValue("map_index", 1);
  ids.unassigned.push_back(uid1);
  ids.unassigned.push_back(uid2);
  IdentificationDataConverter::importMapIdentifications(cm, ids);

  using namespace OpenMS::Internal::ClassTest;
  vector<FeatureMap> fmaps;

  // test with non iso analyze data
  fmaps = cm.split(ConsensusMap::SplitMeta::DISCARD);
  ABORT_IF(fmaps.size() != 2);
  ABORT_IF(fmaps[0].size() != 2);
  ABORT_IF(fmaps[1].size() != 2);
  // map 0
  TEST_EQUAL(fmaps[0][0].getRT(), 10);
  TEST_EQUAL(fmaps[0][0].getIntensity(), 100000);
  TEST_EQUAL(peptidesOf(fmaps[0], {0})[0].getHits()[0].getSequence().toString(), "AAA");
  TEST_EQUAL(fmaps[0][0].metaValueExists("test"), false);
  TEST_EQUAL(fmaps[0][1].getRT(), 20);
  TEST_EQUAL(fmaps[0][1].getIntensity(), 300000);
  TEST_EQUAL(peptidesOf(fmaps[0], {1}).empty(), true);
  // map 1
  TEST_EQUAL(fmaps[1][0].getRT(), 11);
  TEST_EQUAL(fmaps[1][0].getIntensity(), 200000);
  TEST_EQUAL(peptidesOf(fmaps[1], {0}).empty(), true);
  TEST_EQUAL(fmaps[1][1].getRT(), 21);
  TEST_EQUAL(fmaps[1][1].getIntensity(), 400000);
  TEST_EQUAL(peptidesOf(fmaps[1], {1})[0].getHits()[0].getSequence().toString(), "WWW");
  TEST_EQUAL(unassignedOf(fmaps[0])[0].getHits()[0].getSequence().toString(), "LLL");
  TEST_EQUAL(unassignedOf(fmaps[1])[0].getHits()[0].getSequence().toString(), "KKK");
  // every peptide identification keeps its protein identification run (search run)
  for (const FeatureMap& fmap : fmaps)
  {
    const auto proteins = proteinsOf(fmap);
    TEST_EQUAL(proteins.size(), 1)
    ABORT_IF(proteins.size() != 1)
    TEST_EQUAL(proteins[0].getIdentifier(), "run_" + std::to_string(&fmap - fmaps.data()))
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
  const auto pi00 = peptidesOf(fmaps[0], {0});
  const auto pi01 = peptidesOf(fmaps[0], {1});
  TEST_EQUAL(pi00[0].getHits()[0].getSequence(),AASequence::fromString("AAA"));
  TEST_EQUAL(pi01[0].getHits()[0].getSequence(),AASequence::fromString("WWW"));
  const auto unassigned0 = unassignedOf(fmaps[0]);
  TEST_EQUAL(unassigned0[0].getHits()[0].getSequence(),AASequence::fromString("LLL"));
  TEST_EQUAL(unassigned0[1].getHits()[0].getSequence(),AASequence::fromString("KKK"));
  TEST_EQUAL(peptidesOf(fmaps[1], {0}).empty(), true);
  TEST_EQUAL(peptidesOf(fmaps[1], {1}).empty(), true);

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

START_SECTION([EXTRA] split() of a map with identification data)
{
  // the identifications of the map above: the parts hold them as identification data
  ConsensusMap cm;
  cm.getColumnHeaders()[0].filename = "file.FeatureXML";
  cm.getColumnHeaders()[1].filename = "file2.FeatureXML";
  ProteinIdentification run0, run1;
  run0.setIdentifier("run_0");
  run1.setIdentifier("run_1");
  MapPeptideIdentifications ids;
  ids.proteins = {run0, run1};
  const auto identification = [](const std::string& run, double rt, const std::string& sequence, int map_index) {
    PeptideIdentification id;
    id.setIdentifier(run);
    id.setRT(rt);
    id.setScoreType("q-value");
    id.setHigherScoreBetter(false);
    id.insertHit(PeptideHit(0.1, 1, 3, AASequence::fromString(sequence)));
    id.setMetaValue("map_index", map_index);
    return id;
  };
  ConsensusFeature cf1, cf2;
  cf1.insert(FeatureHandle(0, Peak2D({ 10, 433.33 }, 100000), 0));
  cf1.insert(FeatureHandle(1, Peak2D({ 11, 434.33 }, 200000), 0));
  ids.features[{0}].push_back(identification("run_0", 10, "AAA", 0));
  cf2.insert(FeatureHandle(0, Peak2D({ 20, 433.33 }, 300000), 0));
  cf2.insert(FeatureHandle(1, Peak2D({ 21, 433.33 }, 400000), 0));
  ids.features[{1}].push_back(identification("run_1", 20, "WWW", 1));
  cm.push_back(cf1);
  cm.push_back(cf2);
  ids.unassigned.push_back(identification("run_0", 30, "LLL", 0));
  ids.unassigned.push_back(identification("run_1", 40, "KKK", 1));
  IdentificationDataConverter::importMapIdentifications(cm, ids);

  // the sequences of the features, the unassigned identifications and the protein runs of a part
  const auto content = [](const FeatureMap& part) {
    const auto part_ids = IdentificationDataConverter::exportMapIdentifications(part);
    std::string result;
    for (Size i = 0; i < part.size(); ++i)
    {
      for (const PeptideIdentification& id : part_ids.at({i}))
      {
        result += id.getHits()[0].getSequence().toString() + " ";
      }
      result += "| ";
    }
    for (const PeptideIdentification& id : part_ids.unassigned)
    {
      result += id.getHits()[0].getSequence().toString() + " ";
    }
    for (const ProteinIdentification& run : part_ids.proteins)
    {
      result += "| " + run.getIdentifier();
    }
    return result;
  };

  for (const bool isobaric : {false, true})
  {
    if (isobaric)
    {
      // all identifications go to the first map
      DataProcessing p;
      p.setProcessingActions({DataProcessing::QUANTITATION});
      p.setSoftware(Software("IsobaricAnalyzer"));
      cm.getDataProcessing().push_back(p);
    }
    const vector<FeatureMap> parts = cm.split(ConsensusMap::SplitMeta::DISCARD);
    ABORT_IF(parts.size() != 2);
    TEST_EQUAL(parts[0].getIdentificationData().empty(), false)
    TEST_EQUAL(content(parts[0]), isobaric ? "AAA | WWW | LLL KKK | run_0| run_1" : "AAA | | LLL | run_0")
    TEST_EQUAL(content(parts[1]), isobaric ? "| | " : "| WWW | KKK | run_1")
  }

  // runs that an inference result pools: each part takes both runs and the result, so that its identifications
  // refer to the pooled protein run of the map
  cm.getDataProcessing().clear();
  ConsensusMapMergerAlgorithm().mergeAllIDRuns(cm);
  const auto pooled = IdentificationDataConverter::proteinIdentifications(cm);
  ABORT_IF(pooled.size() != 1)
  const vector<FeatureMap> pooled_parts = cm.split(ConsensusMap::SplitMeta::DISCARD);
  ABORT_IF(pooled_parts.size() != 2)
  TEST_EQUAL(content(pooled_parts[0]), "AAA | | LLL | " + pooled[0].getIdentifier())
  TEST_EQUAL(content(pooled_parts[1]), "| WWW | KKK | " + pooled[0].getIdentifier())
  for (const auto& part : pooled_parts)
  {
    TEST_TRUE(IdentificationDataConverter::proteinIdentifications(part) == pooled)
    TEST_EQUAL(part.getIdentificationData().getRuns().size(), 2)
    TEST_EQUAL(part.getIdentificationData().getInferenceResults().size(), 1)
  }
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
  using namespace OpenMS::Internal::ClassTest;
  MapPeptideIdentifications ids;
  PeptideIdentification id3;
  id3.setRT(11);
  id3.insertHit(PeptideHit(0.1, 1, 3, AASequence::fromString("WWW")));
  id3.setMetaValue("map_index", 3);
  ids.features[{0}].push_back(id3);
  cf.setMetaValue("test", "some information");
  cm.push_back(cf);

  PeptideIdentification uid3;
  uid3.insertHit(PeptideHit(0.1, 1, 3, AASequence::fromString("KKK")));
  uid3.setMetaValue("map_index", 3);
  ids.unassigned.push_back(uid3);
  addSearchRun(ids);
  setIdentifications(cm, ids);

  vector<FeatureMap> fmaps = cm.split(ConsensusMap::SplitMeta::COPY_ALL);
  ABORT_IF(fmaps.size() != 2);
  ABORT_IF(fmaps[0].size() != 1);
  ABORT_IF(fmaps[1].size() != 1);
  // position 0 <-> map index 0
  TEST_EQUAL(fmaps[0][0].getRT(), 10);
  TEST_EQUAL(fmaps[0][0].getIntensity(), 100000);
  TEST_EQUAL(peptidesOf(fmaps[0], {0}).empty(), true);
  TEST_EQUAL(unassignedOf(fmaps[0]).empty(), true);
  // position 1 <-> map index 3
  TEST_EQUAL(fmaps[1][0].getRT(), 11);
  TEST_EQUAL(fmaps[1][0].getIntensity(), 200000);
  const auto peptides1 = peptidesOf(fmaps[1], {0});
  ABORT_IF(peptides1.size() != 1);
  TEST_EQUAL(peptides1[0].getHits()[0].getSequence().toString(), "WWW");
  const auto unassigned1 = unassignedOf(fmaps[1]);
  ABORT_IF(unassigned1.size() != 1);
  TEST_EQUAL(unassigned1[0].getHits()[0].getSequence().toString(), "KKK");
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
    cm_pep.push_back(cf);
    MapPeptideIdentifications ids;
    ids.features[{cm_pep.size() - 1}].push_back(id);
    Internal::ClassTest::addSearchRun(ids);
    Internal::ClassTest::setIdentifications(cm_pep, ids);
    TEST_EXCEPTION(Exception::ElementNotFound, cm_pep.split());
  }
  // an unassigned PeptideIdentification whose 'map_index' is not a column header
  {
    ConsensusMap cm_upep(cm);
    PeptideIdentification uid;
    uid.insertHit(PeptideHit(0.1, 1, 3, AASequence::fromString("LLL")));
    uid.setMetaValue("map_index", 7);
    MapPeptideIdentifications ids;
    ids.unassigned.push_back(uid);
    Internal::ClassTest::addSearchRun(ids);
    Internal::ClassTest::setIdentifications(cm_upep, ids);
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

START_SECTION((Size eraseMatches(...) and Size eraseIdentifications(...)))
{
  ConsensusMap map;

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
  map.push_back(ConsensusFeature());
  map.push_back(ConsensusFeature());
  map[0].addIDMatch({run.getUuid(), first});
  map[0].addIDMatch({run.getUuid(), second});
  map[1].addIDMatch({run.getUuid(), third});
  // A feature keeps the identification of erased matches linked, unless it links another of its matches.
  TEST_EQUAL(map.eraseMatches([&](const ID::Run&, const ID::Identification&, const ID::Match& match) { return match.getId() != first; }), 2)
  TEST_TRUE(map[0].getIDMatches() == (std::set<ID::MatchReference> {{run.getUuid(), first}}))
  TEST_TRUE(map[0].getIDQueries().empty())
  TEST_TRUE(map[1].getIDMatches().empty())
  TEST_TRUE(map[1].getIDQueries() == (std::set<ID::QueryReference> {{run.getUuid(), other}}))
  TEST_EQUAL(map[1].getLinkedIdentifications(map.getIdentificationData()).size(), 1)
  // Erased identifications are unlinked.
  TEST_EQUAL(map.eraseIdentifications([](const ID::Run&, const ID::Identification&) { return true; }), 2)
  TEST_TRUE(map[0].getIDMatches().empty() && map[0].getIDQueries().empty())
  TEST_TRUE(map[1].getIDMatches().empty() && map[1].getIDQueries().empty())
  map.getIdentificationData().validate();
}
END_SECTION

START_SECTION((Size eraseFeatures(const std::function<bool(const ConsensusFeature&)>& remove)))
{
  ConsensusMap map;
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
  const auto second = run.addMatch(other, data, {2.0});
  map.resize(3);
  map[0].addIDMatch({run.getUuid(), first});
  map[1].addIDMatch({run.getUuid(), second});
  map[2].addIDMatch({run.getUuid(), second});
  map[0].setMetaValue("erase", 1);
  map[1].setMetaValue("erase", 1);
  TEST_EQUAL(map.eraseFeatures([](const ConsensusFeature& feature) { return feature.metaValueExists("erase"); }), 2)
  ABORT_IF(map.size() != 1)
  // the identification that only an erased feature linked is gone, the one a kept feature links stays
  TEST_EQUAL(map.getIdentificationData().getRuns()[0].getNumberOfIdentifications(), 1)
  TEST_EQUAL(map[0].getLinkedIdentifications(map.getIdentificationData()).size(), 1)
  TEST_TRUE(map.getUnassignedIdentifications().empty())
  map.getIdentificationData().validate();

}
END_SECTION

START_SECTION((Size eraseUnassignedIdentifications()))
{
  ConsensusMap map;
  using ID = IdentificationData;
  auto& run = map.getIdentificationData().addRun("search");
  ID::ScoreDefinition raw;
  raw.name = "raw";
  run.setPrimaryScore(run.addScore(raw));
  const auto source = run.addSource({});
  const auto linked = run.addIdentification(source, {});
  const auto partly = run.addIdentification(source, {});
  run.addIdentification(source, {}); // without matches, not linked
  const auto unlinked = run.addIdentification(source, {});
  ID::MatchData data;
  data.representation = "PEPTIDE";
  run.addMatch(linked, data, {1.0});
  const auto kept = run.addMatch(partly, data, {2.0});
  data.representation = "PEPTIDER";
  run.addMatch(partly, data, {3.0});
  run.addMatch(unlinked, data, {4.0});
  map.resize(2);
  map[0].addIDQuery({run.getUuid(), linked});
  map[1].addIDMatch({run.getUuid(), kept});
  // A feature that links an identification links it without its matches (a peptide identification without hits):
  // its match is unassigned, as are the match of the partly linked one and the two identifications no feature links.
  TEST_EQUAL(map.getUnassignedIdentifications().size(), 4)
  TEST_EQUAL(map.eraseUnassignedIdentifications(), 4)
  const auto& remaining = map.getIdentificationData().getRuns()[0];
  TEST_EQUAL(remaining.getNumberOfIdentifications(), 2)
  TEST_EQUAL(remaining.getNumberOfMatches(), 1)
  TEST_EQUAL(remaining.getIdentification(linked).getMatches().empty(), true)
  TEST_TRUE(map.getUnassignedIdentifications().empty())
  TEST_EQUAL(map[1].getLinkedIdentifications(map.getIdentificationData())[0].matches.size(), 1)
  map.getIdentificationData().validate();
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
