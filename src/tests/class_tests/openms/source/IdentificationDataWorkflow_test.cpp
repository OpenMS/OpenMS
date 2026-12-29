// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/METADATA/ID/IdentificationDataAdapter.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>

using namespace OpenMS;
using Adapter = IdentificationDataAdapter;

namespace
{
ProteinIdentification protein()
{
  ProteinIdentification result;
  result.setIdentifier("search");
  return result;
}
PeptideIdentification peptide()
{
  PeptideIdentification result;
  result.setIdentifier("search");
  result.setScoreType("score");
  result.setHits({PeptideHit(3, 1, 2, AASequence::fromString("PEPTIDE")), PeptideHit(2, 2, 2, AASequence::fromString("OTHER"))});
  return result;
}
} // namespace

START_TEST(IdentificationDataWorkflow, "$Id$")

START_SECTION([EXTRA] feature and subordinate links are live while measured values survive filtering)
{
  FeatureMap map;
  Feature feature;
  feature.setIntensity(1200.5);
  feature.setRT(25);
  Feature subordinate;
  subordinate.setIntensity(42);
  feature.getSubordinates().push_back(subordinate);
  map.push_back(feature);
  MapPeptideIdentifications ids;
  ids.proteins = {protein()};
  ids.features[{0}] = {peptide()};
  ids.features[{0, 0}] = {peptide()};
  ids.unassigned = {peptide()};
  IdentificationDataConverter::importMapIdentifications(map, ids);
  auto imported = Adapter::fromFeatureMap(map);
  TEST_EQUAL(imported.associations.size(), 3)
  TEST_EQUAL(imported.associations[1].feature_path.size(), 2)
  TEST_TRUE(imported.associations[2].unassigned)
  auto& run = imported.data.getRun("search");
  run.filterMatches([](const auto& match) { return match.representation == "PEPTIDE"; });
  auto links = imported.associations;
  TEST_EXCEPTION(Exception::InvalidParameter, Adapter::reconcileAssociations(imported.data, links, Adapter::MissingLinkPolicy::REJECT))
  TEST_EQUAL(links[0].matches.size(), 2)
  TEST_EQUAL(Adapter::reconcileAssociations(imported.data, links, Adapter::MissingLinkPolicy::PRUNE), 3)
  // filtering the matches of the map keeps the links of the remaining ones and the measured values
  map.eraseMatches([](const auto&, const auto&, const auto& match) { return match.representation != "PEPTIDE"; });
  const auto filtered = IdentificationDataConverter::exportMapIdentifications(map);
  TEST_REAL_SIMILAR(map[0].getIntensity(), 1200.5)
  TEST_REAL_SIMILAR(map[0].getSubordinates()[0].getIntensity(), 42)
  TEST_EQUAL(filtered.at({0})[0].getHits().size(), 1)
  TEST_EQUAL(filtered.at({0, 0})[0].getHits().size(), 1)
  TEST_EQUAL(filtered.unassigned[0].getHits().size(), 1)
  map.eraseIdentifications([](const auto&, const auto&) { return true; });
  TEST_EQUAL(map.size(), 1)
  TEST_EQUAL(IdentificationDataConverter::exportMapIdentifications(map).at({0}).size(), 0)
  TEST_REAL_SIMILAR(map[0].getIntensity(), 1200.5)
}
END_SECTION

START_SECTION((static std::vector<FeatureAssociation> getAssociations(const ConsensusMap& map)))
{
  using ID = IdentificationData;
  // two runs with the same identification IDs, as in linked maps
  ConsensusMap map;
  map.resize(3);
  for (const std::string name : {"first", "second"})
  {
    auto own_protein = protein();
    own_protein.setIdentifier(name);
    auto own_peptide = peptide();
    own_peptide.setIdentifier(name);
    own_peptide.setRT(name == "first" ? 10 : 20);
    map.getIdentificationData().merge(Adapter::fromLegacy({own_protein}, {own_peptide}));
  }
  const auto& runs = map.getIdentificationData().getRuns();
  const auto query = [&](Size run) { return ID::QueryReference {runs[run].getUuid(), runs[run].getSources()[0].identifications[0].getId()}; };
  const auto match = [&](Size run, Size index) {
    return ID::MatchReference {runs[run].getUuid(), runs[run].getSources()[0].identifications[0].getMatches()[index].getId()};
  };
  TEST_TRUE(query(0).query == query(1).query)
  // The first feature has a match of each run, the second one both matches of the first run, the third one a query
  // without its matches: the second match of the second run and all matches of no feature are unassigned.
  map[0].addIDMatch(match(1, 0));
  map[0].addIDMatch(match(0, 0));
  map[1].addIDMatch(match(0, 1));
  map[1].addIDMatch(match(0, 0));
  map[2].getIDQueries().insert(query(1));

  const auto associations = Adapter::getAssociations(map);
  ABORT_IF(associations.size() != 5)
  const std::vector<Size> features {0, 0, 1, 2}, runs_linked {0, 1, 0, 1}, matches {1, 1, 2, 0};
  for (Size i = 0; i < 4; ++i)
  {
    TEST_EQUAL(associations[i].unassigned, false)
    TEST_TRUE(associations[i].feature_path == std::vector<Size> {features[i]})
    TEST_TRUE(associations[i].query == query(runs_linked[i]))
    TEST_EQUAL(associations[i].matches.size(), matches[i])
  }
  TEST_TRUE(associations[4].unassigned)
  TEST_TRUE(associations[4].query == query(1))
  ABORT_IF(associations[4].matches.size() != 1)
  TEST_TRUE(associations[4].matches[0] == match(1, 1).match)
  const auto copied = Adapter::fromConsensusMap(map);
  TEST_TRUE(copied.data == map.getIdentificationData())
  TEST_EQUAL(copied.associations.size(), 5)

  // Every association gets the whole peptide identification of its query, also if several features link the query.
  const auto exported = IdentificationDataConverter::exportMapIdentifications(map);
  ABORT_IF(exported.at({0}).size() != 2)
  ABORT_IF(exported.at({1}).size() != 1)
  ABORT_IF(exported.at({2}).size() != 1)
  ABORT_IF(exported.unassigned.size() != 1)
  const auto check = [&](const PeptideIdentification& id, double rt, const std::vector<std::string>& sequences) {
    TEST_REAL_SIMILAR(id.getRT(), rt)
    TEST_EQUAL(id.getScoreType(), "score")
    std::vector<std::string> hits;
    for (const auto& hit : id.getHits())
    {
      hits.push_back(hit.getSequence().toString());
    }
    TEST_TRUE(hits == sequences)
  };
  check(exported.at({0})[0], 10, {"PEPTIDE"});
  check(exported.at({0})[1], 20, {"PEPTIDE"});
  check(exported.at({1})[0], 10, {"PEPTIDE", "OTHER"});
  check(exported.at({2})[0], 20, {});
  check(exported.unassigned[0], 20, {"OTHER"});

  // links to missing queries and matches are refused
  auto broken = map;
  broken[2].getIDQueries().insert(ID::QueryReference {"missing", query(0).query});
  TEST_EXCEPTION(Exception::InvalidParameter, Adapter::getAssociations(broken))
  broken = map;
  broken[2].addIDMatch(ID::MatchReference {query(0).run_uuid, ID::MatchId {1000}});
  TEST_EXCEPTION(Exception::InvalidParameter, Adapter::getAssociations(broken))
}
END_SECTION

START_SECTION((static std::vector<FeatureAssociation> getAssociations(const FeatureMap& map)))
{
  FeatureMap map;
  map.resize(1);
  map[0].getSubordinates().resize(1);
  MapPeptideIdentifications ids;
  ids.proteins = {protein()};
  ids.features[{0, 0}] = {peptide()};
  ids.unassigned = {peptide()};
  IdentificationDataConverter::importMapIdentifications(map, ids);
  const auto associations = Adapter::getAssociations(map);
  ABORT_IF(associations.size() != 2)
  TEST_TRUE(associations[0].feature_path == std::vector<Size>({0, 0}))
  TEST_EQUAL(associations[0].matches.size(), 2)
  TEST_TRUE(associations[1].unassigned)
}
END_SECTION

START_SECTION([EXTRA] consensus intensities and channels remain independent of identification links)
{
  ConsensusMap map;
  ConsensusFeature feature;
  feature.setIntensity(999);
  map.push_back(feature);
  map.getColumnHeaders()[0].filename = "TMT-channel";
  map.getColumnHeaders()[0].label = "126";
  MapPeptideIdentifications ids;
  ids.proteins = {protein()};
  ids.features[{0}] = {peptide()};
  IdentificationDataConverter::importMapIdentifications(map, ids);
  map.eraseMatches([](const auto&, const auto&, const auto& match) { return match.representation != "PEPTIDE"; });
  TEST_REAL_SIMILAR(map[0].getIntensity(), 999)
  TEST_EQUAL(IdentificationDataConverter::exportMapIdentifications(map).at({0})[0].getHits().size(), 1)
  TEST_EQUAL(map.getColumnHeaders()[0].label, "126")
  // identifications of a feature the map does not have are refused, and the map stays as it is
  auto broken = ids;
  broken.features[{500}] = broken.features[{0}];
  TEST_EXCEPTION(Exception::InvalidParameter, IdentificationDataConverter::importMapIdentifications(map, broken))
  TEST_REAL_SIMILAR(map[0].getIntensity(), 999)
  TEST_EQUAL(IdentificationDataConverter::exportMapIdentifications(map).at({0})[0].getHits().size(), 1)
}
END_SECTION

END_TEST
