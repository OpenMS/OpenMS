// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Lars Nilse $
// $Authors: Lars Nilse $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>

#include <OpenMS/ANALYSIS/ID/IDConflictResolverAlgorithm.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/NativeIdentificationTest.h>

using namespace OpenMS;
using namespace OpenMS::Internal::ClassTest;
using namespace std;

// One identification of one spectrum. Hits are deliberately not sorted by the helper:
// reduceToOnePerSpectrum() reads hits.front() as stored, exactly like the exporters do.
static PeptideIdentification makePepID_(const std::string& reference,
                                        const std::string& sequence,
                                        int charge,
                                        double score,
                                        bool higher_better = false)
{
  PeptideIdentification id;
  if (!reference.empty()) { id.setSpectrumReference(reference); }
  id.setScoreType("Posterior Error Probability");
  id.setHigherScoreBetter(higher_better);
  if (!sequence.empty())
  {
    PeptideHit hit;
    hit.setSequence(AASequence::fromString(sequence));
    hit.setCharge(charge);
    hit.setScore(score);
    id.insertHit(hit);
  }
  return id;
}

// The protein run of the identifications that the map sections put on features.
static ProteinIdentification makeSearch_()
{
  ProteinIdentification search;
  search.setIdentifier("search");
  search.setSearchEngine("Engine");
  return search;
}

START_TEST(IDConflictResolverAlgorithm, "$Id$")

START_SECTION((static void resolve(FeatureMap& features, bool keep_matching = false)))
{
  // The best identification of a feature is never one without hits, whichever direction is better: with lower
  // scores better, an identification without hits used to win (and keep_matching then read its first hit).
  for (const bool higher_better : {false, true})
  {
    for (const bool keep_matching : {false, true})
    {
      FeatureMap map;
      Feature feature;
      feature.setUniqueId(7);
      PeptideIdentificationList ids;
      ids.push_back(makePepID_("scan=1", "", 2, 0.0, higher_better)); // no hits
      ids.push_back(makePepID_("scan=2", "PEPTIDEK", 2, 0.25, higher_better));
      ids.push_back(makePepID_("scan=3", "PEPTIDER", 2, 0.75, higher_better));
      ids.push_back(makePepID_("scan=4", "", 2, 0.0, higher_better)); // no hits
      for (auto& id : ids) id.setIdentifier("search");
      MapPeptideIdentifications view;
      view.features[{0}] = ids;
      view.proteins = {makeSearch_()};
      map.push_back(feature);
      setIdentifications(map, view);
      IDConflictResolverAlgorithm::resolve(map, keep_matching);
      const auto kept = peptidesOf(map, {0});
      ABORT_IF(kept.empty() || kept[0].getHits().empty())
      TEST_EQUAL(kept[0].getHits()[0].getSequence().toString(), higher_better ? "PEPTIDER" : "PEPTIDEK")
    }
  }
}
END_SECTION

START_SECTION((resolve with keep_matching and only hitless identifications))
{
  // Exercise both public map overloads, including an empty list and one or several hitless IDs.
  const auto check_hitless = [](auto map, auto feature, bool higher_better, Size num_ids)
  {
    feature.setUniqueId(7);
    PeptideIdentificationList ids;
    for (Size i = 0; i < num_ids; ++i)
    {
      auto id = makePepID_("scan=" + StringUtils::toStr(i + 1), "", 2, 0.0, higher_better);
      id.setMetaValue("test_metadata", "preserve me");
      id.setIdentifier("search");
      ids.push_back(id);
    }
    MapPeptideIdentifications view;
    if (! ids.empty()) view.features[{0}] = ids;
    map.push_back(feature);
    // every peptide identification needs its protein identification run
    view.proteins = {makeSearch_()};

    auto unassigned = makePepID_("scan=unassigned", "PEPTIDEK", 2, 0.5, higher_better);
    unassigned.setIdentifier("search");
    // resolve() annotates pre-existing unassigned IDs as "not mapped" in either mode.
    unassigned.setMetaValue("feature_id", "not mapped");
    view.unassigned.push_back(unassigned);
    setIdentifications(map, view);
    const auto unassigned_before = unassignedOf(map);

    IDConflictResolverAlgorithm::resolve(map, true);

    TEST_EQUAL(map.size(), 1)
    TEST_TRUE(peptidesOf(map, {0}) == ids)
    TEST_TRUE(unassignedOf(map) == unassigned_before)
  };

  for (const bool higher_better : {false, true})
  {
    for (const Size num_ids : {Size(0), Size(1), Size(3)})
    {
      check_hitless(FeatureMap{}, Feature{}, higher_better, num_ids);
      check_hitless(ConsensusMap{}, ConsensusFeature{}, higher_better, num_ids);
    }
  }
}
END_SECTION

START_SECTION((static void resolve(ConsensusMap& features, bool keep_matching = false, bool by_map_index = false)))
{
  // Of equally scoring identifications of a consensus feature the first is kept, or with 'by_map_index' the one of the
  // lowest "map_index" (those without one come last); a better score wins either way.
  const auto resolve = [](double score_of_map_1, bool by_map_index)
  {
    ConsensusMap map;
    ConsensusFeature cf;
    cf.setUniqueId(7);
    map.push_back(cf);
    PeptideIdentificationList ids;
    ids.push_back(makePepID_("scan=1", "PEPTIDEM", 2, 0.1)); // no map index
    ids.push_back(makePepID_("scan=2", "PEPTIDEK", 2, score_of_map_1));
    ids.back().setMetaValue("map_index", 1);
    ids.push_back(makePepID_("scan=3", "PEPTIDER", 2, 0.1));
    ids.back().setMetaValue("map_index", 0);
    for (auto& id : ids) id.setIdentifier("search");
    MapPeptideIdentifications view;
    view.features[{0}] = ids;
    view.proteins = {makeSearch_()};
    setIdentifications(map, view);
    IDConflictResolverAlgorithm::resolve(map, false, by_map_index);
    const auto kept = peptidesOf(map, {0});
    TEST_EQUAL(kept.size(), 1)
    TEST_EQUAL(unassignedOf(map).size(), 2)
    return (kept.empty() || kept[0].getHits().empty()) ? std::string() : kept[0].getHits()[0].getSequence().toString();
  };
  TEST_EQUAL(resolve(0.1, false), "PEPTIDEM")
  TEST_EQUAL(resolve(0.1, true), "PEPTIDER")
  TEST_EQUAL(resolve(0.05, false), "PEPTIDEK")
  TEST_EQUAL(resolve(0.05, true), "PEPTIDEK")
}
END_SECTION

START_SECTION((static void annotateTransfers(ConsensusMap& features)))
{
  const std::string& key = Constants::UserParam::MBR_TRANSFER_MAP_INDICES;

  ConsensusMap map;
  MapPeptideIdentifications view;
  view.proteins = {makeSearch_()};
  UInt64 next_uid = 1;
  // a consensus feature of the features of runs 0, 1, 2, ..., each identified as its sequence (none if empty) with
  // its score; its identifications carry the run as "map_index", as a feature linker annotates them
  const auto link = [&](const std::vector<std::pair<std::string, double>>& runs) -> ConsensusFeature&
  {
    ConsensusFeature cf;
    PeptideIdentificationList ids;
    for (Size map_index = 0; map_index < runs.size(); ++map_index)
    {
      BaseFeature f;
      f.setUniqueId(next_uid++);
      f.setRT(100.0);
      f.setMZ(500.0);
      cf.insert(map_index, f);
      if (runs[map_index].first.empty()) { continue; }
      auto id = makePepID_("scan=" + StringUtils::toStr(next_uid), runs[map_index].first, 2, runs[map_index].second);
      id.setIdentifier("search");
      id.setMetaValue("map_index", map_index);
      ids.push_back(id);
    }
    if (!ids.empty()) { view.features[{map.size()}] = ids; }
    map.push_back(cf);
    return map.back();
  };

  for (Size i = 0; i < 3; ++i) { map.getColumnHeaders()[i].filename = "run" + StringUtils::toStr(i); }
  // 0: unidentified feature of run 1 linked to identified ones -> transferred to run 1
  link({{"PEPTIDEK", 0.1}, {"", 0.0}, {"PEPTIDEK", 0.2}});
  // 1: run 1 identified as a different (worse) peptide, run 2 unidentified -> transferred to runs 1 and 2
  link({{"PEPTIDEK", 0.1}, {"PEPTIDER", 0.5}, {"", 0.0}});
  // 2: identified in every run -> no transfer
  link({{"PEPTIDEK", 0.1}, {"PEPTIDEK", 0.2}, {"PEPTIDEK", 0.3}});
  // 3: not identified at all -> no transfer
  link({{"", 0.0}, {"", 0.0}});
  // 4: annotated by the linker already (e.g. PIP-ECHO) -> kept as it is
  link({{"PEPTIDEK", 0.1}, {"", 0.0}, {"", 0.0}}).setMetaValue(key, IntList{2});
  // 5: an identification without "map_index" -> the identified runs are unknown, no transfer
  link({{"", 0.0}, {"", 0.0}});
  auto unknown_run = makePepID_("scan=99", "PEPTIDEK", 2, 0.1);
  unknown_run.setIdentifier("search");
  view.features[{map.size() - 1}] = {unknown_run};
  // 6: identified in runs 0 and 1, but the hits of run 1 get filtered out below -> transferred to run 1
  link({{"PEPTIDEK", 0.1}, {"PEPTIDEK", 0.6}});
  // 7: all hits filtered out -> no identification left, no transfer
  link({{"PEPTIDEK", 0.7}, {"", 0.0}});

  map.applyMemberFunction(&UniqueIdInterface::setUniqueId);
  setIdentifications(map, view);
  IDConflictResolverAlgorithm::resolve(map, true);
  // e.g. FDR filtering after the conflict resolution: keeps the identifications, removes their hits
  map.eraseMatches([](const IdentificationData::Run& run, const IdentificationData::Identification&,
                      const IdentificationData::Match& match) { return *run.getScore(match.getId(), *run.getPrimaryScore()) > 0.5; });
  IDConflictResolverAlgorithm::annotateTransfers(map);

  ABORT_IF(map.size() != 8)
  TEST_EQUAL(map[0].metaValueExists(key), true)
  TEST_EQUAL(map[0].getMetaValue(key) == DataValue(IntList{1}), true)
  TEST_EQUAL(map[1].metaValueExists(key), true)
  TEST_EQUAL(map[1].getMetaValue(key) == DataValue(IntList{1, 2}), true)
  TEST_EQUAL(map[2].metaValueExists(key), false)
  TEST_EQUAL(map[3].metaValueExists(key), false)
  TEST_EQUAL(map[4].getMetaValue(key) == DataValue(IntList{2}), true)
  TEST_EQUAL(map[5].metaValueExists(key), false)
  TEST_EQUAL(map[6].metaValueExists(key), true)
  TEST_EQUAL(map[6].getMetaValue(key) == DataValue(IntList{1}), true)
  TEST_EQUAL(map[7].metaValueExists(key), false)
  // the linker's own transfer annotations are not touched, no q-values are made up
  for (const ConsensusFeature& cf : map)
  {
    TEST_EQUAL(cf.metaValueExists(Constants::UserParam::MBR_TRANSFER_QVALUES), false)
  }
}
END_SECTION

START_SECTION(resolveBetweenFeatures())
{
  FeatureMap map;
  Feature f1;
  Feature f2;
  Feature f3;
  Feature f4;

  PeptideHit hit;
  hit.setScore(23);
  hit.setSequence(AASequence::fromString("MORRISSEY"));
  PeptideIdentification id;
  id.setIdentifier("search");
  id.setScoreType("score");
  id.insertHit(hit);
  PeptideIdentificationList ids;
  ids.push_back(id);
  
  PeptideHit hit2;
  hit2.setScore(23);
  hit2.setSequence(AASequence::fromString("M(Oxidation)ORRISSEY"));
  PeptideIdentification id2;
  id2.setIdentifier("search");
  id2.setScoreType("score");
  id2.insertHit(hit2);
  PeptideIdentificationList ids2;
  ids2.push_back(id2);
  
  f1.setRT(1600.5);
  f1.setMZ(400.7);
  f1.setIntensity(1000.0);
  f1.setCharge(2);
  f1.setOverallQuality(1.0);
  
  f2.setRT(1600.5);
  f2.setMZ(400.7);
  f2.setIntensity(10000.0);
  f2.setCharge(2);
  f2.setOverallQuality(1.0);
  
  f3.setRT(1600.5);
  f3.setMZ(400.7);
  f3.setIntensity(1000.0);
  f3.setCharge(3);
  f3.setOverallQuality(1.0);
  
  f4.setRT(1600.5);
  f4.setMZ(400.7);
  f4.setIntensity(1001.0);
  f4.setCharge(2);
  f4.setOverallQuality(1.0);
  
  map.push_back(f1);
  map.push_back(f2);
  // f1 and f2 have the identifications ids (f3 and f4 would have ids and ids2)
  MapPeptideIdentifications view;
  view.features[{0}] = ids;
  view.features[{1}] = ids;
  view.proteins = {makeSearch_()};
  setIdentifications(map, view);
  
  IDConflictResolverAlgorithm::resolveBetweenFeatures(map);
  
  const auto resolved = identificationsOf(map);
  for (FeatureMap::ConstIterator it = map.begin(); it != map.end(); ++it)
  {
    const auto& peptides = resolved.at({Size(it - map.begin())});
    
    if ((it->getIntensity() == 1000.0) && (it->getCharge() == 2))
    {
      // This identification was removed by the resolveBetweenFeatures() method.
      TEST_EQUAL(peptides.empty(), true)
    }
      
    if ((it->getIntensity() == 10000.0) && (it->getCharge() == 2))
    {
      // This identification remains unchanged by the resolveBetweenFeatures() method.
      TEST_EQUAL(peptides.empty(), false)
    }
    
    if ((it->getIntensity() == 1000.0) && (it->getCharge() == 3))
    {
      // This identification remains unchanged by the resolveBetweenFeatures() method.
      TEST_EQUAL(peptides.empty(), false)
    }
    
    if ((it->getIntensity() == 1001.0) && (it->getCharge() == 2))
    {
      // This identification remains unchanged by the resolveBetweenFeatures() method.
      TEST_EQUAL(peptides.empty(), false)
    }

  }
      
}
END_SECTION

START_SECTION(resolveAllHitRankAggregation())
{
  // Test rank aggregation on a ConsensusMap where the winner by rank aggregation
  // DIFFERS from the winner by best single-run score. This validates the key value
  // of the rank aggregation approach over simply picking the best-scoring ID.
  //
  // Feature with 3 IDs (simulating 3 replicates):
  //   ID1: SEQ_B score=0.99 (rank 0), SEQ_A score=0.5 (rank 1)
  //   ID2: SEQ_A score=0.8  (rank 0), SEQ_B score=0.1 (rank 1)
  //   ID3: SEQ_A score=0.7  (rank 0), SEQ_B score=0.05 (rank 1)
  //
  // best_score picks SEQ_B (single-run high score 0.99 from ID1).
  //
  // max_hits = 2, n_runs = 3
  //
  // Rank sums (rank 0-based, penalty = max_hits = 2 for missing runs):
  //   SEQ_A: 1 (ID1) + 0 (ID2) + 0 (ID3) = 1, found in 3/3 -> score = 1 - 1/(2*3) = 5/6 ≈ 0.833
  //   SEQ_B: 0 (ID1) + 1 (ID2) + 1 (ID3) = 2, found in 3/3 -> score = 1 - 2/(2*3) = 4/6 ≈ 0.667
  //
  // rank_aggregation picks SEQ_A (consistently ranks first in 2/3 replicates).
  // Best original score for SEQ_A is 0.8 from ID2, so ID2 is kept.

  ConsensusMap cmap;
  ConsensusFeature cf;

  AASequence seqA = AASequence::fromString("SEQA");
  AASequence seqB = AASequence::fromString("SEQB");

  // ID1: SEQ_B (best single-run score 0.99), SEQ_A second
  PeptideHit hitB1; hitB1.setScore(0.99); hitB1.setSequence(seqB);
  PeptideHit hitA1; hitA1.setScore(0.5);  hitA1.setSequence(seqA);
  PeptideIdentification id1;
  id1.setHigherScoreBetter(true);
  id1.setScoreType("score");
  id1.setIdentifier("search");
  id1.insertHit(hitB1);
  id1.insertHit(hitA1);

  // ID2: SEQ_A (rank 0), SEQ_B second
  PeptideHit hitA2; hitA2.setScore(0.8); hitA2.setSequence(seqA);
  PeptideHit hitB2; hitB2.setScore(0.1); hitB2.setSequence(seqB);
  PeptideIdentification id2;
  id2.setHigherScoreBetter(true);
  id2.setScoreType("score");
  id2.setIdentifier("search");
  id2.insertHit(hitA2);
  id2.insertHit(hitB2);

  // ID3: SEQ_A (rank 0), SEQ_B second
  PeptideHit hitA3; hitA3.setScore(0.7);  hitA3.setSequence(seqA);
  PeptideHit hitB3; hitB3.setScore(0.05); hitB3.setSequence(seqB);
  PeptideIdentification id3;
  id3.setHigherScoreBetter(true);
  id3.setScoreType("score");
  id3.setIdentifier("search");
  id3.insertHit(hitA3);
  id3.insertHit(hitB3);

  PeptideIdentificationList pep_ids;
  pep_ids.push_back(id1);
  pep_ids.push_back(id2);
  pep_ids.push_back(id3);
  cmap.push_back(cf);
  MapPeptideIdentifications view;
  view.features[{0}] = pep_ids;
  view.proteins = {makeSearch_()};
  setIdentifications(cmap, view);

  IDConflictResolverAlgorithm::resolveAllHitRankAggregation(cmap);

  // After resolution: each feature should have exactly 1 PeptideIdentification with 1 hit
  TEST_EQUAL(cmap.size(), 1)
  const PeptideIdentificationList result_ids = peptidesOf(cmap, {0});
  TEST_EQUAL(result_ids.size(), 1)
  TEST_EQUAL(result_ids[0].getHits().size(), 1)
  // SEQ_A should be selected as the winner by rank aggregation,
  // even though SEQ_B has the highest single-run score (0.99).
  TEST_EQUAL(result_ids[0].getHits()[0].getSequence(), seqA)
  // ID2 has the best original score (0.8) for SEQ_A among all IDs
  TEST_REAL_SIMILAR(result_ids[0].getHits()[0].getScore(), 0.8)

  // The other 2 IDs should have been moved to unassigned
  TEST_EQUAL(unassignedOf(cmap).size(), 2)
}
END_SECTION

/////////////////////////////////////////////////////////////
// reduceToOnePerSpectrum
/////////////////////////////////////////////////////////////

START_SECTION((static UnresolvedIdentifications reduceToOnePerSpectrum(PeptideIdentificationList& ids)))
{
  const std::string ref = "controllerType=0 controllerNumber=1 scan=2075";

  // (1) Two identifications of one spectrum agreeing on peptidoform and charge: the
  // better-scoring one survives. Lower is better here.
  {
    PeptideIdentificationList ids;
    ids.push_back(makePepID_(ref, "PEPTIDEK", 2, 0.9));
    ids.push_back(makePepID_(ref, "PEPTIDEK", 2, 0.1));
    auto report = IDConflictResolverAlgorithm::reduceToOnePerSpectrum(ids);
    TEST_EQUAL(report.removed, 1)
    TEST_EQUAL(ids.size(), 1)
    TEST_REAL_SIMILAR(ids[0].getHits()[0].getScore(), 0.1)
    TEST_EQUAL(report.multiply_identified_spectra, 0)
    TEST_FALSE(report.example.empty())
  }

  // (2) Same, but higher-is-better. Getting the direction backwards is the easiest way to
  // discard the good identification, and PercolatorAdapter emits both directions.
  {
    PeptideIdentificationList ids;
    ids.push_back(makePepID_(ref, "PEPTIDEK", 2, 0.1, true));
    ids.push_back(makePepID_(ref, "PEPTIDEK", 2, 0.9, true));
    auto report = IDConflictResolverAlgorithm::reduceToOnePerSpectrum(ids);
    TEST_EQUAL(report.removed, 1)
    TEST_EQUAL(ids.size(), 1)
    TEST_REAL_SIMILAR(ids[0].getHits()[0].getScore(), 0.9)
  }

  // (3) Chimeric spectrum: one spectrum, two different peptidoforms. Both are quantifiable,
  // so both must survive. This is the section that pins the design decision.
  {
    PeptideIdentificationList ids;
    ids.push_back(makePepID_(ref, "PEPTIDEK", 2, 0.1));
    ids.push_back(makePepID_(ref, "ANOTHERPEPTIDER", 2, 0.2));
    auto report = IDConflictResolverAlgorithm::reduceToOnePerSpectrum(ids);
    TEST_EQUAL(report.removed, 0)
    TEST_EQUAL(ids.size(), 2)
    TEST_EQUAL(report.multiply_identified_spectra, 1)
    TEST_TRUE(report.example.empty())
  }

  // Same peptidoform but a different charge is likewise two measurements.
  {
    PeptideIdentificationList ids;
    ids.push_back(makePepID_(ref, "PEPTIDEK", 2, 0.1));
    ids.push_back(makePepID_(ref, "PEPTIDEK", 3, 0.2));
    auto report = IDConflictResolverAlgorithm::reduceToOnePerSpectrum(ids);
    TEST_EQUAL(report.removed, 0)
    TEST_EQUAL(ids.size(), 2)
  }

  // (4) No spectrum reference: nothing tells them apart, so leave them alone and say so.
  {
    PeptideIdentificationList ids;
    ids.push_back(makePepID_("", "PEPTIDEK", 2, 0.1));
    ids.push_back(makePepID_("", "PEPTIDEK", 2, 0.9));
    auto report = IDConflictResolverAlgorithm::reduceToOnePerSpectrum(ids);
    TEST_EQUAL(report.removed, 0)
    TEST_EQUAL(ids.size(), 2)
    TEST_EQUAL(report.without_spectrum_reference, 2)
  }

  // (5) An identification without hits is untouched and moves no counter.
  {
    PeptideIdentificationList ids;
    ids.push_back(makePepID_(ref, "", 0, 0.0));
    ids.push_back(makePepID_(ref, "PEPTIDEK", 2, 0.1));
    auto report = IDConflictResolverAlgorithm::reduceToOnePerSpectrum(ids);
    TEST_EQUAL(report.removed, 0)
    TEST_EQUAL(ids.size(), 2)
    TEST_EQUAL(report.without_spectrum_reference, 0)
    TEST_EQUAL(report.multiply_identified_spectra, 0)
  }

  // (6) A group that disagrees on the score direction has no defined "best", so it is left
  // alone rather than reduced by a coin flip.
  {
    PeptideIdentificationList ids;
    ids.push_back(makePepID_(ref, "PEPTIDEK", 2, 0.1, false));
    ids.push_back(makePepID_(ref, "PEPTIDEK", 2, 0.9, true));
    auto report = IDConflictResolverAlgorithm::reduceToOnePerSpectrum(ids);
    TEST_EQUAL(report.removed, 0)
    TEST_EQUAL(ids.size(), 2)
    TEST_EQUAL(report.inconsistent_score_direction, 1)
    // ...and it must NOT also be reported as a chimeric spectrum: the group is one peptidoform
    // that could not be reduced, not two peptidoforms.
    TEST_EQUAL(report.multiply_identified_spectra, 0)
  }

  // (7) Different spectra are never merged, and survivors keep their input order.
  {
    PeptideIdentificationList ids;
    ids.push_back(makePepID_("controllerType=0 controllerNumber=1 scan=1", "AAAK", 2, 0.5));
    ids.push_back(makePepID_(ref, "PEPTIDEK", 2, 0.9));
    ids.push_back(makePepID_(ref, "PEPTIDEK", 2, 0.1));
    ids.push_back(makePepID_("controllerType=0 controllerNumber=1 scan=9", "CCCK", 2, 0.5));
    auto report = IDConflictResolverAlgorithm::reduceToOnePerSpectrum(ids);
    TEST_EQUAL(report.removed, 1)
    TEST_EQUAL(ids.size(), 3)
    TEST_EQUAL(ids[0].getHits()[0].getSequence().toString(), "AAAK")
    TEST_REAL_SIMILAR(ids[1].getHits()[0].getScore(), 0.1)
    TEST_EQUAL(ids[2].getHits()[0].getSequence().toString(), "CCCK")
  }

  // (8) An empty list is not a special case.
  {
    PeptideIdentificationList ids;
    auto report = IDConflictResolverAlgorithm::reduceToOnePerSpectrum(ids);
    TEST_EQUAL(report.removed, 0)
    TEST_TRUE(ids.empty())
  }
}
END_SECTION

END_TEST
