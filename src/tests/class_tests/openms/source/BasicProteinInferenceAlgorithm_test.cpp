// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Julianus Pfeuffer $
// $Authors: Julianus Pfeuffer $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/ANALYSIS/ID/BasicProteinInferenceAlgorithm.h>
#include <OpenMS/ANALYSIS/ID/FalseDiscoveryRate.h>
#include <OpenMS/FORMAT/IdXMLFile.h>
#include <OpenMS/test_config.h>
#include <OpenMS/FORMAT/ConsensusXMLFile.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/METADATA/PeptideEvidence.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>

#include <algorithm>
#include <limits>
#include <map>
#include <set>

using namespace OpenMS;
using namespace std;

namespace
{
  using ID = IdentificationData;

  /**
    A consensus map with identification data: run "search" (PEPs) with database sequences P1-P3. Feature 0 links
    PEPTIDEA (P1, 0.01), feature 1 PEPTIDEB (P1 and P2, 0.02), and PEPTIDEC (P3, 0.05) is unassigned.
  */
  ConsensusMap nativeMap()
  {
    ConsensusMap map;
    auto& run = map.getIdentificationData().addRun("search");
    ID::ScoreDefinition score;
    score.name = "Posterior Error Probability";
    score.higher_better = false;
    run.setPrimaryScore(run.addScore(score));
    ID::Database database;
    database.path = "proteins.fasta";
    const auto db = run.addDatabase(database);
    run.setDatabaseSequences(std::vector<ID::DatabaseSequence> {{db, "P1", ID::TargetDecoy::TARGET}, {db, "P2", ID::TargetDecoy::TARGET},
                                                                {db, "P3", ID::TargetDecoy::TARGET}});
    const auto source = run.addSource({});
    const auto add = [&](const std::string& sequence, const std::vector<std::string>& proteins, double pep) {
      ID::MatchData match;
      match.representation = sequence;
      match.charge = 2;
      for (const auto& protein : proteins) match.sequence_evidence.push_back({db, protein, std::nullopt, std::nullopt, 0, 0});
      return ID::MatchReference {run.getUuid(), run.addMatch(run.addIdentification(source, ID::Observation {}), match, {pep})};
    };
    ConsensusFeature f0, f1;
    f0.setUniqueId(1);
    f0.addIDMatch(add("PEPTIDEA", {"P1"}, 0.01));
    f1.setUniqueId(2);
    f1.addIDMatch(add("PEPTIDEB", {"P1", "P2"}, 0.02));
    add("PEPTIDEC", {"P3"}, 0.05);
    map.push_back(f0);
    map.push_back(f1);
    return map;
  }

  /// accession:score of the proteins of the inference result
  std::string proteinScores(const ConsensusMap& map)
  {
    std::vector<std::string> scores;
    for (const auto& hit : map.getIdentificationData().getInferenceResults().at(0).proteins.getHits())
      scores.push_back(hit.getAccession() + ":" + StringUtils::toStr(hit.getScore()));
    return ListUtils::concatenate(scores, ",");
  }
} // namespace

START_TEST(BasicProteinInferenceAlgorithm, "$Id$")

    START_SECTION(BasicProteinInferenceAlgorithm on Protein Peptide ID)
    {
      vector<ProteinIdentification> prots;
      PeptideIdentificationList peps;
      IdXMLFile idf;
      idf.load(OPENMS_GET_TEST_DATA_PATH("newMergerTest_out.idXML"),prots,peps);
      BasicProteinInferenceAlgorithm bpia;
      Param p = bpia.getParameters();
      p.setValue("min_peptides_per_protein", 0);
      p.setValue("annotate_indistinguishable_groups", "false");
      bpia.setParameters(p);
      bpia.run(peps, prots);
      TEST_EQUAL(prots[0].getHits()[0].getScore(), 0.6)
      TEST_EQUAL(prots[0].getHits()[1].getScore(), 0.6)
      TEST_EQUAL(prots[0].getHits()[2].getScore(), -std::numeric_limits<double>::infinity())
      TEST_EQUAL(prots[0].getHits()[3].getScore(), 0.8)
      TEST_EQUAL(prots[0].getHits()[4].getScore(), 0.6)
      TEST_EQUAL(prots[0].getHits()[5].getScore(), 0.9)

      TEST_EQUAL(prots[0].getHits()[0].getMetaValue("nr_found_peptides"), 1)
      TEST_EQUAL(prots[0].getHits()[1].getMetaValue("nr_found_peptides"), 1)
      TEST_EQUAL(prots[0].getHits()[2].getMetaValue("nr_found_peptides"), 0)
      TEST_EQUAL(prots[0].getHits()[3].getMetaValue("nr_found_peptides"), 2)
      TEST_EQUAL(prots[0].getHits()[4].getMetaValue("nr_found_peptides"), 1)
      TEST_EQUAL(prots[0].getHits()[5].getMetaValue("nr_found_peptides"), 1)
    }
    END_SECTION

    START_SECTION(BasicProteinInferenceAlgorithm on Protein Peptide ID without shared peps)
    {
      vector<ProteinIdentification> prots;
      PeptideIdentificationList peps;
      IdXMLFile idf;
      idf.load(OPENMS_GET_TEST_DATA_PATH("newMergerTest_out.idXML"),prots,peps);
      BasicProteinInferenceAlgorithm bpia;
      Param p = bpia.getParameters();
      p.setValue("use_shared_peptides","false");
      p.setValue("min_peptides_per_protein", 0);
      p.setValue("annotate_indistinguishable_groups", "false");
      bpia.setParameters(p);
      bpia.run(peps, prots);
      TEST_EQUAL(prots[0].getHits()[0].getScore(), -std::numeric_limits<double>::infinity())
      TEST_EQUAL(prots[0].getHits()[1].getScore(), -std::numeric_limits<double>::infinity())
      TEST_EQUAL(prots[0].getHits()[2].getScore(), -std::numeric_limits<double>::infinity())
      TEST_EQUAL(prots[0].getHits()[3].getScore(), 0.8)
      TEST_EQUAL(prots[0].getHits()[4].getScore(), -std::numeric_limits<double>::infinity())
      TEST_EQUAL(prots[0].getHits()[5].getScore(), 0.9)

      TEST_EQUAL(prots[0].getHits()[0].getMetaValue("nr_found_peptides"), 0)
      TEST_EQUAL(prots[0].getHits()[1].getMetaValue("nr_found_peptides"), 0)
      TEST_EQUAL(prots[0].getHits()[2].getMetaValue("nr_found_peptides"), 0)
      TEST_EQUAL(prots[0].getHits()[3].getMetaValue("nr_found_peptides"), 1)
      TEST_EQUAL(prots[0].getHits()[4].getMetaValue("nr_found_peptides"), 0)
      TEST_EQUAL(prots[0].getHits()[5].getMetaValue("nr_found_peptides"), 1)
    }
    END_SECTION

    START_SECTION(BasicProteinInferenceAlgorithm on Protein Peptide ID with grouping)
    {
      vector<ProteinIdentification> prots;
      PeptideIdentificationList peps;
      IdXMLFile idf;
      idf.load(OPENMS_GET_TEST_DATA_PATH("newMergerTest_out.idXML"),prots,peps);
      BasicProteinInferenceAlgorithm bpia;
      Param p = bpia.getParameters();
      p.setValue("min_peptides_per_protein", 0);
      p.setValue("annotate_indistinguishable_groups", "true");
      bpia.setParameters(p);
      // a group score cutoff recorded before applies to the old groups only
      prots[0].setMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD, 0.95);
      prots[0].setMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD_TYPE, prots[0].getScoreType());
      bpia.run(peps, prots);
      TEST_EQUAL(prots[0].metaValueExists(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD), false)
      TEST_EQUAL(prots[0].metaValueExists(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD_TYPE), false)
      TEST_EQUAL(prots[0].getHits()[0].getScore(), 0.6)
      TEST_EQUAL(prots[0].getHits()[1].getScore(), 0.6)
      TEST_EQUAL(prots[0].getHits()[2].getScore(), -std::numeric_limits<double>::infinity())
      TEST_EQUAL(prots[0].getHits()[3].getScore(), 0.8)
      TEST_EQUAL(prots[0].getHits()[4].getScore(), 0.6)
      TEST_EQUAL(prots[0].getHits()[5].getScore(), 0.9)

      TEST_EQUAL(prots[0].getIndistinguishableProteins().size(), 4);
      TEST_EQUAL(prots[0].getIndistinguishableProteins()[0].probability, 0.9);
      TEST_EQUAL(prots[0].getIndistinguishableProteins()[1].probability, 0.8);
      TEST_EQUAL(prots[0].getIndistinguishableProteins()[2].probability, 0.6);
      TEST_EQUAL(prots[0].getIndistinguishableProteins()[3].probability, 0.6);

      TEST_EQUAL(prots[0].getHits()[0].getMetaValue("nr_found_peptides"), 1)
      TEST_EQUAL(prots[0].getHits()[1].getMetaValue("nr_found_peptides"), 1)
      TEST_EQUAL(prots[0].getHits()[2].getMetaValue("nr_found_peptides"), 0)
      TEST_EQUAL(prots[0].getHits()[3].getMetaValue("nr_found_peptides"), 2)
      TEST_EQUAL(prots[0].getHits()[4].getMetaValue("nr_found_peptides"), 1)
      TEST_EQUAL(prots[0].getHits()[5].getMetaValue("nr_found_peptides"), 1)
    }
    END_SECTION

    START_SECTION(BasicProteinInferenceAlgorithm on Protein Peptide ID with grouping plus resolution)
    {
      vector<ProteinIdentification> prots;
      PeptideIdentificationList peps;
      IdXMLFile idf;
      idf.load(OPENMS_GET_TEST_DATA_PATH("newMergerTest_out.idXML"),prots,peps);
      BasicProteinInferenceAlgorithm bpia;
      Param p = bpia.getParameters();
      p.setValue("min_peptides_per_protein", 0);
      p.setValue("annotate_indistinguishable_groups", "true");
      p.setValue("greedy_group_resolution", "true");
      bpia.setParameters(p);
      bpia.run(peps, prots);

      TEST_EQUAL(prots[0].getHits().size(), 4)
      TEST_EQUAL(prots[0].getHits()[0].getScore(), 0.6)
      TEST_EQUAL(prots[0].getHits()[1].getScore(), 0.6)
      TEST_EQUAL(prots[0].getHits()[2].getScore(), 0.8)
      TEST_EQUAL(prots[0].getHits()[3].getScore(), 0.9)

      TEST_EQUAL(prots[0].getHits()[0].getMetaValue("nr_found_peptides"), 1)
      TEST_EQUAL(prots[0].getHits()[1].getMetaValue("nr_found_peptides"), 1)
      TEST_EQUAL(prots[0].getHits()[2].getMetaValue("nr_found_peptides"), 2)
      TEST_EQUAL(prots[0].getHits()[3].getMetaValue("nr_found_peptides"), 1)

      TEST_EQUAL(prots[0].getIndistinguishableProteins().size(), 3);
      TEST_EQUAL(prots[0].getIndistinguishableProteins()[0].probability, 0.9);
      TEST_EQUAL(prots[0].getIndistinguishableProteins()[1].probability, 0.8);
      TEST_EQUAL(prots[0].getIndistinguishableProteins()[2].probability, 0.6);
    }
    END_SECTION

    START_SECTION(BasicProteinInferenceAlgorithm on Protein Peptide ID with grouping and user score)
    {
      vector<ProteinIdentification> prots;
      PeptideIdentificationList peps;
      IdXMLFile idf;
      idf.load(OPENMS_GET_TEST_DATA_PATH("newMergerTest_out.idXML"),prots,peps);
      BasicProteinInferenceAlgorithm bpia;
      Param p = bpia.getParameters();
      p.setValue("min_peptides_per_protein", 0);
      p.setValue("annotate_indistinguishable_groups", "true");
      p.setValue("score_type", "RAW");  // should use the XTandem score meta value      
      bpia.setParameters(p);

      TEST_EQUAL(peps[0].getScoreType(), "Posterior Error Probability"); // check if main score is PEP
      bpia.run(peps, prots);
      TEST_EQUAL(peps[0].getScoreType(), "Posterior Error Probability"); // check if main score has been reset again to PEP
      
      TEST_EQUAL(prots[0].getHits()[0].getScore(), 2.5)
      TEST_EQUAL(prots[0].getHits()[1].getScore(), 2.5)
      TEST_EQUAL(prots[0].getHits()[2].getScore(), -std::numeric_limits<double>::infinity())
      TEST_EQUAL(prots[0].getHits()[3].getScore(), 5.0)
      TEST_EQUAL(prots[0].getHits()[4].getScore(), 2.5)
      TEST_EQUAL(prots[0].getHits()[5].getScore(), 10.0)

      TEST_EQUAL(prots[0].getIndistinguishableProteins().size(), 4);
      TEST_EQUAL(prots[0].getIndistinguishableProteins()[0].probability, 10.0);
      TEST_EQUAL(prots[0].getIndistinguishableProteins()[1].probability, 5.0);
      TEST_EQUAL(prots[0].getIndistinguishableProteins()[2].probability, 2.5);
      TEST_EQUAL(prots[0].getIndistinguishableProteins()[3].probability, 2.5);

      TEST_EQUAL(prots[0].getHits()[0].getMetaValue("nr_found_peptides"), 1)
      TEST_EQUAL(prots[0].getHits()[1].getMetaValue("nr_found_peptides"), 1)
      TEST_EQUAL(prots[0].getHits()[2].getMetaValue("nr_found_peptides"), 0)
      TEST_EQUAL(prots[0].getHits()[3].getMetaValue("nr_found_peptides"), 2)
      TEST_EQUAL(prots[0].getHits()[4].getMetaValue("nr_found_peptides"), 1)
      TEST_EQUAL(prots[0].getHits()[5].getMetaValue("nr_found_peptides"), 1)
    }
    END_SECTION

    START_SECTION(BasicProteinInferenceAlgorithm on Protein Peptide ID with grouping plus resolution and user set score type)
    {
      vector<ProteinIdentification> prots;
      PeptideIdentificationList peps;
      IdXMLFile idf;
      idf.load(OPENMS_GET_TEST_DATA_PATH("newMergerTest_out.idXML"),prots,peps);
      BasicProteinInferenceAlgorithm bpia;
      Param p = bpia.getParameters();
      p.setValue("min_peptides_per_protein", 0);
      p.setValue("annotate_indistinguishable_groups", "true");
      p.setValue("greedy_group_resolution", "true");
      p.setValue("score_type", "RAW");  // should use the XTandem score meta value
      bpia.setParameters(p);

      TEST_EQUAL(peps[0].getScoreType(), "Posterior Error Probability"); // check if main score is PEP
      bpia.run(peps, prots);
      TEST_EQUAL(peps[0].getScoreType(), "Posterior Error Probability"); // check if main score has been reset again to PEP

      TEST_EQUAL(prots[0].getHits().size(), 4)
      TEST_EQUAL(prots[0].getHits().at(0).getScore(), 2.5)
      TEST_EQUAL(prots[0].getHits().at(1).getScore(), 2.5)
      TEST_EQUAL(prots[0].getHits().at(2).getScore(), 5.0) 
      TEST_EQUAL(prots[0].getHits().at(3).getScore(), 10.0)

      TEST_EQUAL(prots[0].getHits().at(0).getMetaValue("nr_found_peptides"), 1)
      TEST_EQUAL(prots[0].getHits().at(1).getMetaValue("nr_found_peptides"), 1)
      TEST_EQUAL(prots[0].getHits().at(2).getMetaValue("nr_found_peptides"), 2)
      TEST_EQUAL(prots[0].getHits().at(3).getMetaValue("nr_found_peptides"), 1)    

      TEST_EQUAL(prots[0].getIndistinguishableProteins().size(), 3);
      TEST_EQUAL(prots[0].getIndistinguishableProteins().at(0).probability, 10);
      TEST_EQUAL(prots[0].getIndistinguishableProteins().at(1).probability, 5.0);
      TEST_EQUAL(prots[0].getIndistinguishableProteins().at(2).probability, 2.5);
    }
    END_SECTION

    START_SECTION(BasicProteinInferenceAlgorithm on Protein Peptide ID without PSMs)
    {
      // No spectrum keeps a PSM (e.g. none passed an FDR filter): the graph of grouping and resolution is empty, which
      // must give no groups instead of an exception.
      for (const auto& [group, resolve] : {std::pair{"true", "false"}, {"true", "true"}, {"false", "true"}})
      {
        vector<ProteinIdentification> prots;
        PeptideIdentificationList peps;
        IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("newMergerTest_out.idXML"), prots, peps);
        for (auto& pep : peps) pep.getHits().clear();
        BasicProteinInferenceAlgorithm bpia;
        Param p = bpia.getParameters();
        p.setValue("min_peptides_per_protein", 0);
        p.setValue("annotate_indistinguishable_groups", group);
        p.setValue("greedy_group_resolution", resolve);
        bpia.setParameters(p);
        bpia.run(peps, prots);
        // grouping alone keeps the proteins without PSMs, as it does on a non-empty run; resolution removes them
        TEST_EQUAL(prots[0].getHits().size(), std::string(resolve) == "true" ? 0 : 6)
        TEST_EQUAL(prots[0].getIndistinguishableProteins().size(), 0)
      }
    }
    END_SECTION

    START_SECTION(BasicProteinInferenceAlgorithm on ConsensusMap without PSMs)
    {
      // As above, for the features of a consensus map and its unassigned identifications.
      for (const auto& [group, resolve] : {std::pair{"true", "false"}, {"true", "true"}, {"false", "true"}, {"false", "false"}})
      {
        vector<ProteinIdentification> prots;
        PeptideIdentificationList peps;
        IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("newMergerTest_out.idXML"), prots, peps);
        ConsensusMap cmap;
        MapPeptideIdentifications ids;
        ids.proteins = prots;
        ids.proteins[0].setMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD, 0.95);
        for (auto& pep : peps)
        {
          pep.getHits().clear();
          ids.features[{cmap.size()}] = {pep};
          cmap.push_back(ConsensusFeature());
          ids.unassigned.push_back(pep);
        }
        IdentificationDataConverter::importMapIdentifications(cmap, ids);
        BasicProteinInferenceAlgorithm bpia;
        Param p = bpia.getParameters();
        p.setValue("min_peptides_per_protein", 0);
        p.setValue("annotate_indistinguishable_groups", group);
        p.setValue("greedy_group_resolution", resolve);
        bpia.setParameters(p);
        bpia.run(cmap, true);
        const auto runs = IdentificationDataConverter::proteinIdentifications(cmap);
        ABORT_IF(runs.size() != 1)
        // a group score cutoff applies to the old group scores only. Without groups, the only group scores are the
        // protein scores (e.g. one group per protein in mzIdentML), which were recomputed.
        TEST_EQUAL(runs[0].metaValueExists(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD), false)
        TEST_EQUAL(runs[0].getHits().size(), std::string(resolve) == "true" ? 0 : 6)
        TEST_EQUAL(runs[0].getIndistinguishableProteins().size(), 0)
      }

      // without grouping, the groups of the run keep their scores, and so their cutoff
      {
        vector<ProteinIdentification> prots;
        PeptideIdentificationList peps;
        IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("newMergerTest_out.idXML"), prots, peps);
        ProteinIdentification::ProteinGroup group;
        group.probability = 0.01;
        group.accessions = {prots[0].getHits()[0].getAccession()};
        prots[0].getIndistinguishableProteins() = {group};
        prots[0].setScoreType("q-value"); // of the groups
        prots[0].setHigherScoreBetter(false);
        prots[0].setMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD, 0.05); // without a type: it belongs to the run's score type before inference
        ConsensusMap cmap;
        MapPeptideIdentifications ids;
        ids.proteins = prots;
        for (auto& pep : peps)
        {
          pep.getHits().clear();
          ids.features[{cmap.size()}] = {pep};
          cmap.push_back(ConsensusFeature());
        }
        IdentificationDataConverter::importMapIdentifications(cmap, ids);
        BasicProteinInferenceAlgorithm bpia;
        Param p = bpia.getParameters();
        p.setValue("min_peptides_per_protein", 0);
        p.setValue("annotate_indistinguishable_groups", "false");
        p.setValue("greedy_group_resolution", "false");
        bpia.setParameters(p);
        bpia.run(cmap, true);
        const auto runs = IdentificationDataConverter::proteinIdentifications(cmap);
        ABORT_IF(runs.size() != 1)
        const ProteinIdentification& run = runs[0];
        ABORT_IF(run.getIndistinguishableProteins().size() != 1)
        TEST_REAL_SIMILAR(run.getIndistinguishableProteins()[0].probability, 0.01)
        TEST_REAL_SIMILAR(run.getMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD, 0.0), 0.05)
        TEST_NOT_EQUAL(run.getScoreType(), "q-value") // the proteins have new scores
        TEST_EQUAL(run.getMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD_TYPE, "").toString(), "q-value")
      }
    }
    END_SECTION

    START_SECTION([EXTRA] peptides of target and decoy proteins are evidence for the target proteins only)
    {
      // T1 and the unrelated decoy DECOY_T2 share a short peptide. DECOY_T3 shares one with T3 and has a peptide of its own.
      // The PSM of T6 and DECOY_T6 has no usable target/decoy annotation: it is evidence for both.
      const std::vector<std::string> accessions = {"T1", "DECOY_T2", "T3", "DECOY_T3", "T4", "T5", "T6", "DECOY_T6"};
      vector<ProteinIdentification> prots(1);
      prots[0].setIdentifier("run");
      for (const std::string& accession : accessions)
      {
        ProteinHit protein(0.0, 0, accession, "");
        protein.setTargetDecoyType(accession.starts_with("DECOY_") ? ProteinHit::TargetDecoyType::DECOY : ProteinHit::TargetDecoyType::TARGET);
        prots[0].insertHit(protein);
      }
      PeptideIdentificationList peps;
      auto add_psm = [&peps](const std::string& sequence, double pep, const std::string& target_decoy, const std::vector<std::string>& accessions)
      {
        PeptideHit hit(pep, 1, 2, AASequence::fromString(sequence));
        hit.setMetaValue("target_decoy", target_decoy);
        for (const auto& accession : accessions) hit.addPeptideEvidence(PeptideEvidence(accession));
        PeptideIdentification id;
        id.setIdentifier("run");
        id.setScoreType("Posterior Error Probability");
        id.setHigherScoreBetter(false);
        id.setHits({hit});
        peps.push_back(id);
      };
      add_psm("PEPTLK", 0.1, "target+decoy", {"T1", "DECOY_T2"});
      add_psm("PEPTVK", 0.2, "target+decoy", {"T3", "DECOY_T3"});
      add_psm("PEPTIDEDECK", 0.4, "decoy", {"DECOY_T3"});
      add_psm("PEPTIDESHAREDK", 0.3, "target", {"T4", "T5"});
      add_psm("PEPTIDEK", 0.5, "", {"T6", "DECOY_T6"});

      const double inf = std::numeric_limits<double>::infinity();
      auto check = [&](const ProteinIdentification& run, const PeptideIdentificationList& ids, bool keep_unmatched)
      {
        std::map<std::string, std::pair<double, int>> result; // score and number of peptides
        for (const ProteinHit& hit : run.getHits())
        {
          result[hit.getAccession()] = {hit.getScore(), int(hit.getMetaValue("nr_found_peptides"))};
        }
        TEST_EQUAL(result.size(), keep_unmatched ? 8 : 7)
        TEST_REAL_SIMILAR(result["T1"].first, 0.9)
        TEST_REAL_SIMILAR(result["T3"].first, 0.8)
        TEST_REAL_SIMILAR(result["DECOY_T3"].first, 0.6)
        TEST_REAL_SIMILAR(result["T4"].first, 0.7)
        TEST_REAL_SIMILAR(result["T5"].first, 0.7)
        TEST_REAL_SIMILAR(result["T6"].first, 0.5)
        TEST_REAL_SIMILAR(result["DECOY_T6"].first, 0.5)
        TEST_EQUAL(result["DECOY_T3"].second, 1)
        TEST_EQUAL(result.contains("DECOY_T2"), keep_unmatched)
        if (keep_unmatched) // the worst score, whatever the aggregation method starts from
        {
          TEST_EQUAL(result["DECOY_T2"].first, -inf)
          TEST_EQUAL(result["DECOY_T2"].second, 0)
        }

        // the groups agree with the scores: no decoy is in the group of the target it shares a peptide with
        std::map<std::string, double> groups;
        for (const auto& group : run.getIndistinguishableProteins())
        {
          groups[ListUtils::concatenate(group.accessions, ",")] = group.probability;
        }
        TEST_TRUE(groups.contains("T1"))
        TEST_REAL_SIMILAR(groups["T1"], 0.9)
        TEST_TRUE(groups.contains("T3"))
        TEST_REAL_SIMILAR(groups["T3"], 0.8)

        const bool all_psms_kept = ids.size() == 5 && std::all_of(ids.begin(), ids.end(), [](const PeptideIdentification& id) { return id.getHits().size() == 1; });
        TEST_TRUE(all_psms_kept)
        if (!all_psms_kept) return;
        TEST_TRUE(ids[0].getHits()[0].extractProteinAccessionsSet() == std::set<std::string>{"T1"})
        TEST_TRUE(ids[1].getHits()[0].extractProteinAccessionsSet() == std::set<std::string>{"T3"})
        TEST_TRUE(ids[2].getHits()[0].extractProteinAccessionsSet() == std::set<std::string>{"DECOY_T3"})
        TEST_EQUAL(ids[3].getHits()[0].extractProteinAccessionsSet().size(), 2)
        TEST_EQUAL(ids[4].getHits()[0].extractProteinAccessionsSet().size(), 2)
        // it stays what it is: a peptide of both databases
        TEST_EQUAL(ids[0].getHits()[0].getMetaValue("target_decoy"), "target+decoy")
      };

      // a map with the first PSM at a feature and the others unassigned
      auto to_map = [](const vector<ProteinIdentification>& proteins, const PeptideIdentificationList& peptides)
      {
        MapPeptideIdentifications ids;
        ids.proteins = proteins;
        ids.features[{0}] = {peptides[0]};
        ids.unassigned.assign(peptides.begin() + 1, peptides.end());
        ConsensusMap cmap;
        cmap.push_back(ConsensusFeature());
        IdentificationDataConverter::importMapIdentifications(cmap, ids);
        return cmap;
      };

      for (const std::string method : {"best", "product", "sum"})
      {
        for (int min_peptides : {0, 1})
        {
          BasicProteinInferenceAlgorithm bpia;
          Param p = bpia.getParameters();
          p.setValue("score_aggregation_method", method);
          p.setValue("min_peptides_per_protein", min_peptides);
          bpia.setParameters(p);

          vector<ProteinIdentification> runs = prots;
          PeptideIdentificationList ids = peps;
          bpia.run(ids, runs);
          check(runs[0], ids, min_peptides == 0);

          runs = prots;
          ids = peps;
          bpia.run(ids, runs[0]);
          check(runs[0], ids, min_peptides == 0);

          ConsensusMap cmap = to_map(prots, peps);
          bpia.run(cmap, true);
          const auto exported = IdentificationDataConverter::exportMapIdentifications(cmap);
          ABORT_IF(exported.proteins.size() != 1)
          ids.clear();
          for (const auto* id : exported.peptides()) ids.push_back(*id);
          check(exported.proteins[0], ids, min_peptides == 0);
        }
      }

      // The run of a ConsensusMap keeps its previous groups. They must not refer to the decoy protein that was removed
      // (consensusXML could not be stored otherwise).
      for (const std::string regroup : {"false", "true"})
      {
        BasicProteinInferenceAlgorithm bpia;
        Param p = bpia.getParameters();
        p.setValue("annotate_indistinguishable_groups", regroup);
        bpia.setParameters(p);
        ProteinIdentification::ProteinGroup mixed, decoy_only;
        mixed.accessions = {"DECOY_T2", "T1"};
        decoy_only.accessions = {"DECOY_T2"};
        vector<ProteinIdentification> grouped = prots;
        grouped[0].getIndistinguishableProteins() = {mixed, decoy_only};
        grouped[0].getProteinGroups() = {mixed, decoy_only};
        ConsensusMap cmap = to_map(grouped, peps);
        bpia.run(cmap, true);
        const auto runs = IdentificationDataConverter::proteinIdentifications(cmap);
        ABORT_IF(runs.size() != 1)
        const ProteinIdentification& run = runs[0];
        for (const auto* groups : {&run.getIndistinguishableProteins(), &run.getProteinGroups()})
        {
          TEST_FALSE(groups->empty())
          TEST_TRUE(std::none_of(groups->begin(), groups->end(), [](const auto& group) {
            return group.accessions.empty() || std::find(group.accessions.begin(), group.accessions.end(), "DECOY_T2") != group.accessions.end(); }))
          TEST_TRUE(std::any_of(groups->begin(), groups->end(), [](const auto& group) { return group.accessions == std::vector<std::string>{"T1"}; }))
        }
        std::string out_file;
        NEW_TMP_FILE_EXT(out_file, ".consensusXML")
        FileHandler().storeConsensusFeatures(out_file, cmap, {FileTypes::CONSENSUSXML});
      }

      // the peptide of T3 stays with T3 also if DECOY_T3 has a better peptide of its own
      peps[2].getHits()[0].setScore(0.01);
      BasicProteinInferenceAlgorithm bpia;
      Param p = bpia.getParameters();
      p.setValue("greedy_group_resolution", "true");
      bpia.setParameters(p);
      bpia.run(peps, prots);
      TEST_TRUE(peps[1].getHits()[0].extractProteinAccessionsSet() == std::set<std::string>{"T3"})
      TEST_TRUE(std::any_of(prots[0].getHits().begin(), prots[0].getHits().end(), [](const ProteinHit& hit) { return hit.getAccession() == "T3"; }))
    }
    END_SECTION

    START_SECTION([EXTRA] protein FDR of a large study with target+decoy peptides)
    {
      // OpenMS/OpenMS#11327: over many runs, the best PSM of most target proteins has a PEP of (almost) 0. Some of these PSMs
      // are short peptides that also occur in unrelated decoy proteins. When they scored the decoys, more than 1 % of the
      // proteins with the best score were decoys, and no protein passed a protein FDR of 1 %.
      ProteinIdentification run;
      run.setIdentifier("run");
      MapPeptideIdentifications ids;
      auto add_protein = [&run](const std::string& accession, bool decoy)
      {
        ProteinHit protein(0.0, 0, accession, "");
        protein.setTargetDecoyType(decoy ? ProteinHit::TargetDecoyType::DECOY : ProteinHit::TargetDecoyType::TARGET);
        run.insertHit(protein);
      };
      auto add_psm = [&ids](Size index, double pep, PeptideHit::TargetDecoyType type, const std::vector<std::string>& accessions)
      {
        std::string sequence = "K"; // one per PSM
        for (int i = 0; i < 6; ++i, index /= 5) sequence.insert(sequence.begin(), "AGSTV"[index % 5]);
        PeptideHit hit(pep, 1, 2, AASequence::fromString(sequence));
        hit.setTargetDecoyType(type);
        for (const auto& accession : accessions) hit.addPeptideEvidence(PeptideEvidence(accession));
        PeptideIdentification id;
        id.setIdentifier("run");
        id.setScoreType("Posterior Error Probability");
        id.setHigherScoreBetter(false);
        id.setHits({hit});
        ids.unassigned.push_back(id);
      };
      const Size n_targets = 300, n_shared = 10, n_decoys = 5;
      for (Size i = 0; i < n_targets; ++i)
      {
        const std::string target = "T" + std::to_string(i);
        add_protein(target, false);
        if (i < n_shared) // also a peptide of the decoy of another protein, which was not identified itself
        {
          const std::string decoy = "DECOY_X" + std::to_string(i);
          add_protein(decoy, true);
          add_psm(i, 0.0, PeptideHit::TargetDecoyType::TARGET_DECOY, {target, decoy});
        }
        else
        {
          add_psm(i, 0.0, PeptideHit::TargetDecoyType::TARGET, {target});
        }
      }
      for (Size i = 0; i < n_decoys; ++i)
      {
        const std::string decoy = "DECOY_Y" + std::to_string(i);
        add_protein(decoy, true);
        add_psm(n_targets + i, 0.2, PeptideHit::TargetDecoyType::DECOY, {decoy});
      }
      ids.proteins = {run};
      ConsensusMap cmap;
      IdentificationDataConverter::importMapIdentifications(cmap, ids);

      ProteinIdentification result;
      BasicProteinInferenceAlgorithm().run(cmap, result, true);
      TEST_EQUAL(result.getHits().size(), n_targets + n_decoys)
      FalseDiscoveryRate().applyPickedProteinFDR(result, "DECOY_", true);
      TEST_EQUAL(std::count_if(result.getHits().begin(), result.getHits().end(), [](const ProteinHit& hit) { return hit.getScore() <= 0.01; }), n_targets)
    }
    END_SECTION

    START_SECTION(static void annotateIndistinguishableGroups(ProteinIdentification& proteins, const PeptideIdentificationList& peptides, Size use_top_psms = 1, bool add_singletons = true))
    {
      // P1 and P2 share every top hit; P3 has its own. The second-ranked hit of the fourth
      // spectrum and the hit from another run would each set P1 resp. P2 apart, so they must
      // only count when asked for (all hits) resp. never.
      auto make_proteins = []()
      {
        ProteinIdentification proteins;
        proteins.setIdentifier("run");
        proteins.insertHit(ProteinHit(0.9, 1, "P1", ""));
        proteins.insertHit(ProteinHit(0.8, 2, "P2", ""));
        proteins.insertHit(ProteinHit(0.7, 3, "P3", ""));
        return proteins;
      };
      auto make_hit = [](const std::string& sequence, UInt rank, const std::vector<std::string>& accessions)
      {
        PeptideHit hit(1.0 / rank, rank, 2, AASequence::fromString(sequence));
        for (const auto& accession : accessions) hit.addPeptideEvidence(PeptideEvidence(accession));
        return hit;
      };
      auto make_id = [](const std::string& run, const std::vector<PeptideHit>& hits)
      {
        PeptideIdentification id;
        id.setIdentifier(run);
        id.setHits(hits);
        return id;
      };
      PeptideIdentificationList peptides;
      peptides.push_back(make_id("run", {make_hit("PEPTIDEA", 1, {"P1", "P2"})}));
      peptides.push_back(make_id("run", {make_hit("PEPTIDEK", 1, {"P1", "P2"})}));
      peptides.push_back(make_id("run", {make_hit("PEPTIDEC", 1, {"P3"})}));
      peptides.push_back(make_id("run", {make_hit("PEPTIDED", 1, {"P3"}), make_hit("PEPTIDEE", 2, {"P1"})}));
      peptides.push_back(make_id("other run", {make_hit("PEPTIDEF", 1, {"P2"})}));

      // the groups in a canonical order: accessions sorted within, groups sorted
      auto groups = [](const ProteinIdentification& proteins)
      {
        std::vector<std::string> result;
        for (const auto& group : proteins.getIndistinguishableProteins())
        {
          std::vector<std::string> accessions = group.accessions;
          std::sort(accessions.begin(), accessions.end());
          result.push_back(ListUtils::concatenate(accessions, ","));
        }
        std::sort(result.begin(), result.end());
        return ListUtils::concatenate(result, "|");
      };

      ProteinIdentification proteins = make_proteins();
      BasicProteinInferenceAlgorithm::annotateIndistinguishableGroups(proteins, peptides);
      TEST_EQUAL(groups(proteins), "P1,P2|P3")
      // nothing but the groups changes
      TEST_EQUAL(proteins.getHits().size(), 3)
      TEST_REAL_SIMILAR(proteins.getHits()[0].getScore(), 0.9)
      TEST_EQUAL(peptides[3].getHits().size(), 2)

      proteins = make_proteins();
      BasicProteinInferenceAlgorithm::annotateIndistinguishableGroups(proteins, peptides, 1, false);
      TEST_EQUAL(groups(proteins), "P1,P2")

      proteins = make_proteins();
      BasicProteinInferenceAlgorithm::annotateIndistinguishableGroups(proteins, peptides, 0, true);
      TEST_EQUAL(groups(proteins), "P1|P2|P3")

      proteins = make_proteins();
      BasicProteinInferenceAlgorithm::annotateIndistinguishableGroups(proteins, peptides, 0, false);
      TEST_EQUAL(proteins.getIndistinguishableProteins().size(), 0)

      // the groups replace those the run had, also from an earlier call, instead of adding to them
      // (and a score cutoff recorded for the old groups does not apply to them)
      ProteinIdentification::ProteinGroup stale;
      stale.accessions = {"P3", "P1"};
      proteins = make_proteins();
      proteins.getIndistinguishableProteins().push_back(stale);
      proteins.setMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD, 0.95);
      BasicProteinInferenceAlgorithm::annotateIndistinguishableGroups(proteins, peptides);
      TEST_EQUAL(proteins.metaValueExists(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD), false)
      BasicProteinInferenceAlgorithm::annotateIndistinguishableGroups(proteins, peptides);
      TEST_EQUAL(groups(proteins), "P1,P2|P3")

      // on failure the run keeps its groups (and their cutoff)
      proteins = make_proteins();
      proteins.getIndistinguishableProteins().push_back(stale);
      proteins.setMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD, 0.95);
      TEST_EXCEPTION(Exception::MissingInformation,
                     BasicProteinInferenceAlgorithm::annotateIndistinguishableGroups(proteins, PeptideIdentificationList()))
      TEST_EQUAL(groups(proteins), "P1,P3")
      TEST_EQUAL(proteins.metaValueExists(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD), true)
    }
    END_SECTION

    START_SECTION((void run(ConsensusMap& cmap, bool include_unassigned) const))
    {
      // the proteins of the run are scored; the result is an inference result for the run
      auto map = nativeMap();
      BasicProteinInferenceAlgorithm bpia;
      bpia.run(map, true);
      const auto& data = map.getIdentificationData();
      TEST_EQUAL(data.getInferenceResults().size(), 1)
      ABORT_IF(data.getInferenceResults().size() != 1)
      const auto& result = data.getInferenceResults()[0];
      TEST_EQUAL(result.inputs.size(), 1)
      TEST_EQUAL(result.inputs[0].run_uuid, data.getRuns()[0].getUuid())
      TEST_EQUAL(result.proteins.getIdentifier(), "search")
      TEST_EQUAL(result.proteins.getInferenceEngine(), "TOPPProteinInference")
      TEST_EQUAL(result.proteins.getScoreType(), "Posterior Probability")
      TEST_EQUAL(proteinScores(map), "P1:0.99,P2:0.98,P3:0.95")
      TEST_EQUAL(result.proteins.getIndistinguishableProteins().size(), 3)

      // inference again replaces the result
      bpia.run(map, true);
      TEST_EQUAL(data.getInferenceResults().size(), 1)
      TEST_EQUAL(proteinScores(map), "P1:0.99,P2:0.98,P3:0.95")

      // the result is the protein run of the map
      const auto exported = IdentificationDataConverter::proteinIdentifications(map);
      TEST_EQUAL(exported.size(), 1)
      ABORT_IF(exported.size() != 1)
      TEST_EQUAL(exported[0].getInferenceEngine(), "TOPPProteinInference")
      TEST_EQUAL(exported[0].getHits().size(), 3)

      // without the unassigned identification, P3 has no peptide (min_peptides_per_protein 1): it is removed, and
      // so is the unassigned match that referred to it
      map = nativeMap();
      bpia.run(map, false);
      TEST_EQUAL(proteinScores(map), "P1:0.99,P2:0.98")
      TEST_EQUAL(map.getIdentificationData().getRuns()[0].getNumberOfMatches(), 2)
    }
    END_SECTION

    START_SECTION([EXTRA] void run(ConsensusMap& cmap, bool include_unassigned) const with greedy group resolution)
    {
      // the shared peptide goes to the better protein: P2 loses its reference and is removed
      auto map = nativeMap();
      BasicProteinInferenceAlgorithm bpia;
      Param params = bpia.getParameters();
      params.setValue("greedy_group_resolution", "true");
      bpia.setParameters(params);
      bpia.run(map, true);
      TEST_EQUAL(proteinScores(map), "P1:0.99,P3:0.95")
      std::vector<std::string> references;
      for (const auto& query : map.getIdentificationData().getRuns()[0].getSources()[0].identifications)
      {
        for (const auto& match : query.getMatches())
        {
          const auto accessions = match.extractProteinAccessionsSet();
          references.push_back(match.representation + ":" + ListUtils::concatenate(std::vector<std::string>(accessions.begin(), accessions.end()), "+"));
        }
      }
      TEST_EQUAL(ListUtils::concatenate(references, ","), "PEPTIDEA:P1,PEPTIDEB:P1,PEPTIDEC:P3")
    }
    END_SECTION

    START_SECTION([EXTRA] void run(ConsensusMap& cmap, ProteinIdentification& prot_id, bool include_unassigned) const)
    {
      BasicProteinInferenceAlgorithm bpia;
      // with identification data: the run gets the proteins of the result
      auto map = nativeMap();
      ProteinIdentification proteins;
      bpia.run(map, proteins, true);
      TEST_EQUAL(proteins.getHits().size(), 3)
      TEST_EQUAL(proteins.getScoreType(), "Posterior Probability")
    }
    END_SECTION

    START_SECTION([EXTRA] void run(ConsensusMap& cmap, bool include_unassigned) const needs one protein run)
    {
      // two runs in two protein runs; merging pools them
      auto map = nativeMap();
      auto second = nativeMap();
      map.getIdentificationData().merge(second.getIdentificationData());
      BasicProteinInferenceAlgorithm bpia;
      TEST_EXCEPTION(Exception::InvalidParameter, bpia.run(map, true))
    }
    END_SECTION

END_TEST
