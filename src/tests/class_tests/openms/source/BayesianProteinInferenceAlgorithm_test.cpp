// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Julianus Pfeuffer $
// $Authors: Julianus Pfeuffer $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/ANALYSIS/ID/BayesianProteinInferenceAlgorithm.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/FORMAT/IdXMLFile.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>
#include <cmath>
#include <map>
#include <OpenMS/test_config.h>

using namespace OpenMS;
using namespace std;

namespace
{
  using ID = IdentificationData;

  /**
    A consensus map with identification data: run "search" (posterior error probabilities) with database sequences
    P1-P4. Features link PEPTIDEA (P1, 0.01), PEPTIDEB (P1 and P2, 0.02) and PEPTIDEC (P3, 0.05); PEPTIDED (P4, 0.1)
    is unassigned.
  */
  ConsensusMap nativeMap(const std::string& score_name = "Posterior Error Probability")
  {
    ConsensusMap map;
    auto& run = map.getIdentificationData().addRun("search");
    ID::ScoreDefinition score;
    score.name = score_name;
    score.higher_better = false;
    run.setPrimaryScore(run.addScore(score));
    ID::Database database;
    database.path = "proteins.fasta";
    const auto db = run.addDatabase(database);
    run.setDatabaseSequences(std::vector<ID::DatabaseSequence> {{db, "P1", ID::TargetDecoy::TARGET}, {db, "P2", ID::TargetDecoy::TARGET},
                                                                {db, "P3", ID::TargetDecoy::TARGET}, {db, "P4", ID::TargetDecoy::TARGET}});
    const auto source = run.addSource({});
    const auto add = [&](const std::string& sequence, const std::vector<std::string>& proteins, double pep) {
      ID::MatchData match;
      match.representation = sequence;
      match.charge = 2;
      match.target_decoy = ID::TargetDecoy::TARGET;
      for (const auto& protein : proteins) match.sequence_evidence.push_back({db, protein, std::nullopt, std::nullopt, 0, 0});
      return ID::MatchReference {run.getUuid(), run.addMatch(run.addIdentification(source, ID::Observation {}), match, {pep})};
    };
    ConsensusFeature f0, f1, f2;
    f0.setUniqueId(1);
    f0.addIDMatch(add("PEPTIDEA", {"P1"}, 0.01));
    f1.setUniqueId(2);
    f1.addIDMatch(add("PEPTIDEB", {"P1", "P2"}, 0.02));
    f2.setUniqueId(3);
    f2.addIDMatch(add("PEPTIDEC", {"P3"}, 0.05));
    add("PEPTIDED", {"P4"}, 0.1);
    map.push_back(f0);
    map.push_back(f1);
    map.push_back(f2);
    return map;
  }

  /// Model parameters as in the TOPP tests, so there is no grid search
  void setModel(BayesianProteinInferenceAlgorithm& bpia, const std::string& cutoff = "")
  {
    Param p = bpia.getParameters();
    p.setValue("model_parameters:prot_prior", 0.7);
    p.setValue("model_parameters:pep_emission", 0.1);
    p.setValue("model_parameters:pep_spurious_emission", 0.001);
    if (!cutoff.empty()) p.setValue("psm_probability_cutoff", std::stod(cutoff));
    bpia.setParameters(p);
  }

  /// The inference of the peptide identification path on the identifications of @p map that features link
  void reference(const ConsensusMap& map, bool greedy, std::vector<ProteinIdentification>& proteins, PeptideIdentificationList& peptides)
  {
    IdentificationDataConverter::exportIDs(map.getIdentificationData(), proteins, peptides);
    PeptideIdentificationList assigned;
    for (const auto& peptide : peptides)
    {
      if (peptide.getHits()[0].getSequence().toString() != "PEPTIDED") assigned.push_back(peptide);
    }
    peptides = assigned;
    BayesianProteinInferenceAlgorithm bpia;
    setModel(bpia);
    bpia.inferPosteriorProbabilities(proteins, peptides, greedy);
  }

  /// accession -> score of the proteins of the inference result
  std::map<std::string, double> proteinScores(const ConsensusMap& map)
  {
    std::map<std::string, double> scores;
    for (const auto& hit : map.getIdentificationData().getInferenceResults().at(0).proteins.getHits()) scores[hit.getAccession()] = hit.getScore();
    return scores;
  }

  /// sequence -> primary score of the matches
  std::map<std::string, double> matchScores(const ConsensusMap& map)
  {
    std::map<std::string, double> scores;
    for (const auto& run : map.getIdentificationData().getRuns())
    {
      const auto score = run.bindScore(*run.getPrimaryScore());
      for (const auto& source : run.getSources())
        for (const auto& query : source.identifications)
          for (const auto& match : query.getMatches()) scores[match.representation] = *score(match);
    }
    return scores;
  }

  /// sequence -> referenced proteins of the matches
  std::map<std::string, std::set<std::string>> matchProteins(const ConsensusMap& map)
  {
    std::map<std::string, std::set<std::string>> proteins;
    for (const auto& run : map.getIdentificationData().getRuns())
      for (const auto& source : run.getSources())
        for (const auto& query : source.identifications)
          for (const auto& match : query.getMatches()) proteins[match.representation] = match.extractProteinAccessionsSet();
    return proteins;
  }
} // namespace

START_TEST(BayesianProteinInferenceAlgorithm, "$Id$")

    START_SECTION(BayesianProteinInferenceAlgorithm on Protein Peptide ID)
    {
      vector<ProteinIdentification> prots;
      PeptideIdentificationList peps;
      IdXMLFile idf;
      idf.load(OPENMS_GET_TEST_DATA_PATH("newMergerTest_out.idXML"),prots,peps);
      BayesianProteinInferenceAlgorithm bpia;
      // a group score cutoff recorded before applies to the old groups only
      prots[0].setMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD, 0.95);
      prots[0].setMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD_TYPE, "Posterior Probability");
      bpia.inferPosteriorProbabilities(prots,peps,false);
      TEST_EQUAL(prots[0].metaValueExists(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD), false)
      TEST_EQUAL(prots[0].metaValueExists(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD_TYPE), false)
    }
    END_SECTION

    TOLERANCE_ABSOLUTE(0.002)
    TOLERANCE_RELATIVE(1.002)
    START_SECTION(BayesianProteinInferenceAlgorithm test)
        {
          vector<ProteinIdentification> prots;
          PeptideIdentificationList peps;
          IdXMLFile idf;
          idf.load(OPENMS_GET_TEST_DATA_PATH("BayesianProteinInference_test.idXML"),prots,peps);
          BayesianProteinInferenceAlgorithm bpia;
          Param p = bpia.getParameters();
          p.setValue("update_PSM_probabilities", "false");
          bpia.setParameters(p);
          bpia.inferPosteriorProbabilities(prots,peps,false);
          TEST_EQUAL(peps.size(), 9)
          TEST_EQUAL(peps[0].getHits()[0].getScore(), 0.6)
          TEST_REAL_SIMILAR(prots[0].getHits()[0].getScore(), 0.624641)
          TEST_REAL_SIMILAR(prots[0].getHits()[1].getScore(), 0.648346)
        }
    END_SECTION

    START_SECTION(BayesianProteinInferenceAlgorithm clamping of extreme PSM probabilities only affects the evidence)
        {
          // input PEPs are 0.4 (first PSM) and 0.2 (all others), i.e. probabilities 0.6 and 0.8
          auto run = [](double min_prob, double max_prob, double first_pep, double other_pep,
                        vector<ProteinIdentification>& prots, PeptideIdentificationList& peps)
          {
            IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("BayesianProteinInference_test.idXML"), prots, peps);
            for (Size i = 0; i < peps.size(); ++i)
            {
              peps[i].getHits()[0].setScore(i == 0 ? first_pep : other_pep);
            }
            BayesianProteinInferenceAlgorithm bpia;
            Param p = bpia.getParameters();
            p.setValue("update_PSM_probabilities", "false");
            p.setValue("model_parameters:pep_emission", 0.9);
            p.setValue("model_parameters:prot_prior", 0.3);
            p.setValue("model_parameters:pep_spurious_emission", 0.1);
            p.setValue("model_parameters:pep_prior", 0.3);
            p.setValue("min_psms_extreme_probability", min_prob);
            p.setValue("max_psms_extreme_probability", max_prob);
            bpia.setParameters(p);
            bpia.inferPosteriorProbabilities(prots, peps, false);
          };

          vector<ProteinIdentification> prots_clamped, prots_shifted, prots_plain;
          PeptideIdentificationList peps_clamped, peps_shifted, peps_plain;
          // clamp probabilities 0.6 and 0.8 to [0.7, 0.75]
          run(0.7, 0.75, 0.4, 0.2, prots_clamped, peps_clamped);
          // same evidence given directly as input: probabilities 0.7 and 0.75
          run(0.0, 1.0, 0.3, 0.25, prots_shifted, peps_shifted);
          // no clamping
          run(0.0, 1.0, 0.4, 0.2, prots_plain, peps_plain);

          // the stored PSM probabilities are not changed by the clamping
          TEST_EQUAL(peps_clamped.size(), 9)
          TEST_REAL_SIMILAR(peps_clamped[0].getHits()[0].getScore(), 0.6)
          for (Size i = 1; i < peps_clamped.size(); ++i)
          {
            TEST_REAL_SIMILAR(peps_clamped[i].getHits()[0].getScore(), 0.8)
          }
          // ... but the evidence in the network is
          TEST_EQUAL(prots_clamped[0].getHits().size(), prots_shifted[0].getHits().size())
          bool differs_from_unclamped = false;
          for (Size i = 0; i < prots_clamped[0].getHits().size(); ++i)
          {
            TEST_EQUAL(prots_clamped[0].getHits()[i].getAccession(), prots_shifted[0].getHits()[i].getAccession())
            TEST_REAL_SIMILAR(prots_clamped[0].getHits()[i].getScore(), prots_shifted[0].getHits()[i].getScore())
            const double plain_score = prots_plain[0].getHits()[i].getScore();
            differs_from_unclamped |= std::fabs(prots_clamped[0].getHits()[i].getScore() - plain_score) > 0.05 * plain_score;
          }
          TEST_EQUAL(differs_from_unclamped, true)

          // minimum larger than maximum is rejected
          BayesianProteinInferenceAlgorithm bpia;
          Param p = bpia.getParameters();
          p.setValue("min_psms_extreme_probability", 0.8);
          p.setValue("max_psms_extreme_probability", 0.75);
          TEST_EXCEPTION(Exception::InvalidParameter, bpia.setParameters(p))
        }
    END_SECTION

    START_SECTION(BayesianProteinInferenceAlgorithm clamping does not change which PSM is selected)
        {
          // two PSMs of the same peptide in different spectra, both above the clamping maximum
          auto makePSM = [](double probability)
          {
            PeptideHit hit;
            hit.setSequence(AASequence::fromString("PEPTIDEK"));
            hit.setCharge(2);
            hit.setScore(probability);
            hit.setTargetDecoyType(PeptideHit::TargetDecoyType::TARGET);
            hit.addPeptideEvidence(PeptideEvidence("P1"));
            PeptideIdentification pep_id;
            pep_id.setIdentifier("run");
            pep_id.setScoreType("Posterior Probability");
            pep_id.setHigherScoreBetter(true);
            pep_id.insertHit(hit);
            return pep_id;
          };

          for (bool stronger_first : {false, true})
          {
            vector<ProteinIdentification> prots(1);
            prots[0].setIdentifier("run");
            ProteinHit prot;
            prot.setAccession("P1");
            prot.setTargetDecoyType(ProteinHit::TargetDecoyType::TARGET);
            prots[0].insertHit(prot);

            PeptideIdentificationList peps;
            peps.push_back(makePSM(stronger_first ? 0.999 : 0.91));
            peps.push_back(makePSM(stronger_first ? 0.91 : 0.999));

            BayesianProteinInferenceAlgorithm bpia;
            Param p = bpia.getParameters();
            p.setValue("update_PSM_probabilities", "false");
            p.setValue("model_parameters:pep_emission", 0.9);
            p.setValue("model_parameters:prot_prior", 0.3);
            p.setValue("model_parameters:pep_spurious_emission", 0.1);
            p.setValue("max_psms_extreme_probability", 0.9);
            bpia.setParameters(p);
            bpia.inferPosteriorProbabilities(prots, peps, false);

            // only the best PSM per peptide is kept: the stronger one, with its original probability
            TEST_EQUAL(peps.size(), 1)
            TEST_EQUAL(peps[0].getHits().size(), 1)
            TEST_REAL_SIMILAR(peps[0].getHits()[0].getScore(), 0.999)
          }
        }
    END_SECTION

    START_SECTION([EXTRA] posteriors equal the exact marginals of the model on tree-shaped components)
        {
          // The factor graph encodes the joint distribution
          //   P(X, Y) ~ prod_i gamma^X_i (1-gamma)^(1-X_i)
          //           * prod_j P(Y_j | N_j) * E_j(Y_j)
          // over proteins X_i and peptides Y_j, where N_j is the number of present parent proteins of peptide j,
          // P(Y_j = 1 | N_j) = 1 - (1-beta) (1-alpha)^N_j (noisy-OR) and the evidence factor of a PSM with
          // probability p_j is E_j(0) = (1-p_j)(1-c), E_j(1) = p_j c with the peptide prior c.
          // Sum-product belief propagation (p-norm 1, the default) gives the exact marginals P(X_i = 1 | evidence)
          // on components without cycles. They are compared here to a brute-force enumeration of all protein states.
          // Without dampening the result is exact. Evergreen also dampens the last update of messages whose inputs
          // never change again (e.g. from leaves), so with the default dampening_lambda (1e-3) a bias of the order of
          // lambda times the message change remains.
          struct Pep { std::string seq; double prob; std::vector<std::string> prots; };
          const double alpha = 0.7, beta = 0.05, gamma = 0.4, c = 0.3;

          auto exactPosteriors = [&](const std::vector<std::string>& accs, const std::vector<Pep>& pep_list)
          {
            const Size n = accs.size();
            std::map<std::string, Size> idx;
            for (Size i = 0; i < n; ++i) idx[accs[i]] = i;
            std::vector<double> numerator(n, 0.0);
            double denominator = 0.0;
            for (unsigned long state = 0; state < (1ul << n); ++state)
            {
              double w = 1.0;
              for (Size i = 0; i < n; ++i) w *= ((state >> i) & 1ul) ? gamma : 1.0 - gamma;
              for (const auto& pep : pep_list)
              {
                int nr_present = 0;
                for (const auto& a : pep.prots) nr_present += (state >> idx.at(a)) & 1ul;
                const double q = 1.0 - (1.0 - beta) * std::pow(1.0 - alpha, nr_present);
                w *= (1.0 - q) * (1.0 - pep.prob) * (1.0 - c) + q * pep.prob * c;
              }
              denominator += w;
              for (Size i = 0; i < n; ++i) if ((state >> i) & 1ul) numerator[i] += w;
            }
            std::map<std::string, double> result;
            for (Size i = 0; i < n; ++i) result[accs[i]] = numerator[i] / denominator;
            return result;
          };

          auto inferred = [&](const std::vector<std::string>& accs, const std::vector<Pep>& pep_list, double dampening)
          {
            vector<ProteinIdentification> prots(1);
            prots[0].setIdentifier("run");
            for (const auto& a : accs)
            {
              ProteinHit ph;
              ph.setAccession(a);
              ph.setTargetDecoyType(ProteinHit::TargetDecoyType::TARGET);
              prots[0].insertHit(ph);
            }
            PeptideIdentificationList peps;
            for (const auto& pep : pep_list)
            {
              PeptideHit hit;
              hit.setSequence(AASequence::fromString(pep.seq));
              hit.setCharge(2);
              hit.setScore(pep.prob);
              hit.setTargetDecoyType(PeptideHit::TargetDecoyType::TARGET);
              for (const auto& a : pep.prots) hit.addPeptideEvidence(PeptideEvidence(a));
              PeptideIdentification pep_id;
              pep_id.setIdentifier("run");
              pep_id.setScoreType("Posterior Probability");
              pep_id.setHigherScoreBetter(true);
              pep_id.insertHit(hit);
              peps.push_back(pep_id);
            }
            BayesianProteinInferenceAlgorithm bpia;
            Param p = bpia.getParameters();
            p.setValue("update_PSM_probabilities", "false");
            p.setValue("model_parameters:pep_emission", alpha);
            p.setValue("model_parameters:pep_spurious_emission", beta);
            p.setValue("model_parameters:prot_prior", gamma);
            p.setValue("model_parameters:pep_prior", c);
            p.setValue("loopy_belief_propagation:convergence_threshold", 1e-9);
            p.setValue("loopy_belief_propagation:dampening_lambda", dampening);
            bpia.setParameters(p);
            bpia.inferPosteriorProbabilities(prots, peps, false);
            std::map<std::string, double> result;
            for (const auto& ph : prots[0].getHits()) result[ph.getAccession()] = ph.getScore();
            return result;
          };

          // Three tree-shaped components:
          // - a chain of shared peptides: P1 - b - P2 - c - P3 with unique peptides a (P1) and d (P3)
          // - two indistinguishable proteins P4, P5 (one group node) that share peptide g with P6
          // - two peptides with the same single parent P7 (one peptide cluster node)
          const std::vector<std::string> accs {"P1", "P2", "P3", "P4", "P5", "P6", "P7"};
          const std::vector<Pep> pep_list {
            {"PEPTIDEA", 0.9,  {"P1"}},
            {"PEPTIDEB", 0.6,  {"P1", "P2"}},
            {"PEPTIDEC", 0.3,  {"P2", "P3"}},
            {"PEPTIDED", 0.8,  {"P3"}},
            {"PEPTIDEF", 0.95, {"P4", "P5"}},
            {"PEPTIDEG", 0.5,  {"P4", "P5", "P6"}},
            {"PEPTIDEH", 0.2,  {"P6"}},
            {"PEPTIDEI", 0.7,  {"P7"}},
            {"PEPTIDEJ", 0.4,  {"P7"}}
          };
          const auto exact = exactPosteriors(accs, pep_list);
          const auto bp = inferred(accs, pep_list, 0.0);
          const auto bp_damped = inferred(accs, pep_list, 1e-3);
          TEST_EQUAL(bp.size(), accs.size())
          TOLERANCE_RELATIVE(1.0)
          TOLERANCE_ABSOLUTE(1e-6)
          for (const auto& a : accs)
          {
            STATUS(a + ": exact " + std::to_string(exact.at(a)) + ", belief propagation " + std::to_string(bp.at(a)) + ", damped " + std::to_string(bp_damped.at(a)))
            TEST_REAL_SIMILAR(bp.at(a), exact.at(a))
          }
          // with the default dampening the bias stays below 1e-3 (here at most 3.4e-4)
          TOLERANCE_ABSOLUTE(1e-3)
          for (const auto& a : accs)
          {
            TEST_REAL_SIMILAR(bp_damped.at(a), exact.at(a))
          }

          // A component with a cycle (P1 - a - P2 - b - P3 - c - P1): loopy belief propagation is an approximation.
          // This pins the size of its error on a small example rather than claiming exactness (here at most 6e-4,
          // with the default dampening).
          const std::vector<std::string> loop_accs {"P1", "P2", "P3"};
          const std::vector<Pep> loop_peps {
            {"PEPTIDEA", 0.9, {"P1", "P2"}},
            {"PEPTIDEB", 0.6, {"P2", "P3"}},
            {"PEPTIDEC", 0.3, {"P1", "P3"}},
            {"PEPTIDED", 0.8, {"P1"}}
          };
          const auto loop_exact = exactPosteriors(loop_accs, loop_peps);
          const auto loop_bp = inferred(loop_accs, loop_peps, 1e-3);
          TOLERANCE_ABSOLUTE(1e-3)
          for (const auto& a : loop_accs)
          {
            STATUS(a + " (cycle): exact " + std::to_string(loop_exact.at(a)) + ", belief propagation " + std::to_string(loop_bp.at(a)))
            TEST_REAL_SIMILAR(loop_bp.at(a), loop_exact.at(a))
          }
          // restore the tolerances of the other sections
          TOLERANCE_ABSOLUTE(0.002)
          TOLERANCE_RELATIVE(1.002)
        }
    END_SECTION

    START_SECTION(BayesianProteinInferenceAlgorithm test2)
        {
          vector<ProteinIdentification> prots;
          PeptideIdentificationList peps;
          IdXMLFile idf;
          idf.load(OPENMS_GET_TEST_DATA_PATH("BayesianProteinInference_test.idXML"),prots,peps);
          BayesianProteinInferenceAlgorithm bpia;
          Param p = bpia.getParameters();
          p.setValue("model_parameters:pep_emission", 0.9);
          p.setValue("model_parameters:prot_prior", 0.3);
          p.setValue("model_parameters:pep_spurious_emission", 0.1);
          p.setValue("model_parameters:pep_prior", 0.3);
          bpia.setParameters(p);
          bpia.inferPosteriorProbabilities(prots,peps,false);
          TEST_EQUAL(peps.size(), 9)
          TEST_REAL_SIMILAR(peps[0].getHits()[0].getScore(), 0.827132)
          TEST_REAL_SIMILAR(prots[0].getHits()[0].getScore(), 0.755653)
          TEST_REAL_SIMILAR(prots[0].getHits()[1].getScore(), 0.580705)
        }
    END_SECTION

    START_SECTION(BayesianProteinInferenceAlgorithm test2 filter)
        {
          vector<ProteinIdentification> prots;
          PeptideIdentificationList peps;
          IdXMLFile idf;
          idf.load(OPENMS_GET_TEST_DATA_PATH("BayesianProteinInference_test.idXML"),prots,peps);
          BayesianProteinInferenceAlgorithm bpia;
          Param p = bpia.getParameters();
          p.setValue("model_parameters:pep_emission", 0.9);
          p.setValue("model_parameters:prot_prior", 0.3);
          p.setValue("model_parameters:pep_spurious_emission", 0.1);
          p.setValue("model_parameters:pep_prior", 0.3);
          p.setValue("psm_probability_cutoff",0.61);
          //TODO setParams needs to update the filter function or we need to make a member.
          //p.setValue("model_parameters:regularize","true");
          bpia.setParameters(p);
          bpia.inferPosteriorProbabilities(prots,peps,false);
          TEST_EQUAL(peps.size(), 8)
          TEST_REAL_SIMILAR(peps[0].getHits()[0].getScore(), 0.77821544)
          TEST_REAL_SIMILAR(prots[0].getHits()[0].getScore(), 0.787325)
          TEST_REAL_SIMILAR(prots[0].getHits()[1].getScore(), 0.609742)
        }
    END_SECTION

    START_SECTION(BayesianProteinInferenceAlgorithm test2 regularize)
        {
          vector<ProteinIdentification> prots;
          PeptideIdentificationList peps;
          IdXMLFile idf;
          idf.load(OPENMS_GET_TEST_DATA_PATH("BayesianProteinInference_test.idXML"),prots,peps);
          BayesianProteinInferenceAlgorithm bpia;
          Param p = bpia.getParameters();
          p.setValue("model_parameters:pep_emission", 0.9);
          p.setValue("model_parameters:prot_prior", 0.3);
          p.setValue("model_parameters:pep_spurious_emission", 0.1);
          p.setValue("model_parameters:pep_prior", 0.3);
          //p.setValue("loopy_belief_propagation:p_norm_inference", -1.)
          p.setValue("model_parameters:regularize","true");
          bpia.setParameters(p);
          bpia.inferPosteriorProbabilities(prots,peps,false);
          TEST_EQUAL(peps.size(), 9)
          TEST_REAL_SIMILAR(peps[0].getHits()[0].getScore(), 0.779291)
          TEST_REAL_SIMILAR(prots[0].getHits()[0].getScore(), 0.684165)
          TEST_REAL_SIMILAR(prots[0].getHits()[1].getScore(), 0.458033)
        }
    END_SECTION

    START_SECTION(BayesianProteinInferenceAlgorithm test2 regularize max-product)
        {
          vector<ProteinIdentification> prots;
          PeptideIdentificationList peps;
          IdXMLFile idf;
          idf.load(OPENMS_GET_TEST_DATA_PATH("BayesianProteinInference_test.idXML"),prots,peps);
          BayesianProteinInferenceAlgorithm bpia;
          Param p = bpia.getParameters();
          p.setValue("model_parameters:pep_emission", 0.9);
          p.setValue("model_parameters:prot_prior", 0.3);
          p.setValue("model_parameters:pep_spurious_emission", 0.1);
          p.setValue("model_parameters:pep_prior", 0.3);
          p.setValue("loopy_belief_propagation:p_norm_inference", -1.);
          p.setValue("model_parameters:regularize","true");
          bpia.setParameters(p);
          bpia.inferPosteriorProbabilities(prots,peps,false);
          TEST_EQUAL(peps.size(), 9)
          TEST_REAL_SIMILAR(peps[0].getHits()[0].getScore(), 0.83848989)
          TEST_REAL_SIMILAR(prots[0].getHits()[0].getScore(),   0.784666)
          TEST_REAL_SIMILAR(prots[0].getHits()[1].getScore(),  0.548296)
        }
    END_SECTION

    START_SECTION(BayesianProteinInferenceAlgorithm test2 max-product)
        {
          vector<ProteinIdentification> prots;
          PeptideIdentificationList peps;
          IdXMLFile idf;
          idf.load(OPENMS_GET_TEST_DATA_PATH("BayesianProteinInference_test.idXML"),prots,peps);
          BayesianProteinInferenceAlgorithm bpia;
          Param p = bpia.getParameters();
          p.setValue("model_parameters:pep_emission", 0.9);
          p.setValue("model_parameters:prot_prior", 0.3);
          p.setValue("model_parameters:pep_spurious_emission", 0.1);
          p.setValue("model_parameters:pep_prior", 0.3);
          p.setValue("loopy_belief_propagation:p_norm_inference", -1.);
          //p.setValue("model_parameters:regularize","true");
          bpia.setParameters(p);
          bpia.inferPosteriorProbabilities(prots,peps,false);
          TEST_EQUAL(peps.size(), 9)
          TEST_REAL_SIMILAR(peps[0].getHits()[0].getScore(), 0.9117111)
          TEST_REAL_SIMILAR(prots[0].getHits()[0].getScore(), 0.879245)
          TEST_REAL_SIMILAR(prots[0].getHits()[1].getScore(), 0.708133)
        }
    END_SECTION

    START_SECTION(BayesianProteinInferenceAlgorithm test2 super-easy)
        {
          vector<ProteinIdentification> prots;
          PeptideIdentificationList peps;
          IdXMLFile idf;
          idf.load(OPENMS_GET_TEST_DATA_PATH("BayesianProteinInference_2_test.idXML"),prots,peps);
          BayesianProteinInferenceAlgorithm bpia;
          Param p = bpia.getParameters();
          p.setValue("model_parameters:pep_emission", 0.7);
          p.setValue("model_parameters:prot_prior", 0.5);
          p.setValue("model_parameters:pep_spurious_emission", 0.0);
          p.setValue("model_parameters:pep_prior", 0.5);
          p.setValue("loopy_belief_propagation:dampening_lambda", 0.0);
          p.setValue("loopy_belief_propagation:p_norm_inference", 1.);
          //p.setValue("model_parameters:regularize","true");
          bpia.setParameters(p);
          bpia.inferPosteriorProbabilities(prots,peps,false);
          TEST_EQUAL(peps.size(), 3)
          TEST_REAL_SIMILAR(peps[0].getHits()[0].getScore(), 0.843211)
          TEST_REAL_SIMILAR(peps[1].getHits()[0].getScore(), 0.944383)
          TEST_REAL_SIMILAR(peps[2].getHits()[0].getScore(), 0.701081)
          std::cout << prots[0].getHits()[0].getAccession() << std::endl;
          TEST_REAL_SIMILAR(prots[0].getHits()[0].getScore(), 0.883060)
          std::cout << prots[0].getHits()[1].getAccession() << std::endl;
          TEST_REAL_SIMILAR(prots[0].getHits()[1].getScore(), 0.519786)
          std::cout << prots[0].getHits()[2].getAccession() << std::endl;
          TEST_REAL_SIMILAR(prots[0].getHits()[2].getScore(), 0.775994)
        }
    END_SECTION

    START_SECTION(BayesianProteinInferenceAlgorithm test2 mini-loop)
        {
          vector<ProteinIdentification> prots;
          PeptideIdentificationList peps;
          IdXMLFile idf;
          idf.load(OPENMS_GET_TEST_DATA_PATH("BayesianProteinInference_3_test.idXML"),prots,peps);
          BayesianProteinInferenceAlgorithm bpia;
          Param p = bpia.getParameters();
          p.setValue("model_parameters:pep_emission", 0.7);
          p.setValue("model_parameters:prot_prior", 0.5);
          p.setValue("model_parameters:pep_spurious_emission", 0.0);
          p.setValue("model_parameters:pep_prior", 0.5);
          p.setValue("loopy_belief_propagation:dampening_lambda", 0.0);
          p.setValue("loopy_belief_propagation:p_norm_inference", 1.);
          //p.setValue("model_parameters:regularize","true");
          bpia.setParameters(p);
          bpia.inferPosteriorProbabilities(prots,peps,false);
          TEST_EQUAL(peps.size(), 3)
          TEST_REAL_SIMILAR(peps[0].getHits()[0].getScore(), 0.934571)
          TEST_REAL_SIMILAR(peps[1].getHits()[0].getScore(), 0.944383)
          TEST_REAL_SIMILAR(peps[2].getHits()[0].getScore(), 0.701081)
          std::cout << prots[0].getHits()[0].getAccession() << std::endl;
          TEST_REAL_SIMILAR(prots[0].getHits()[0].getScore(), 0.675421)
          std::cout << prots[0].getHits()[1].getAccession() << std::endl;
          TEST_REAL_SIMILAR(prots[0].getHits()[1].getScore(), 0.675421)
          std::cout << prots[0].getHits()[2].getAccession() << std::endl;
          TEST_REAL_SIMILAR(prots[0].getHits()[2].getScore(), 0.775994)
        }
    END_SECTION

    START_SECTION((void inferPosteriorProbabilities(ConsensusMap& cmap, bool greedy_group_resolution, std::optional<const ExperimentalDesign> exp_des)))
    {
      // inference on identification data agrees with inference on the (exported) peptide identifications
      auto map = nativeMap();
      BayesianProteinInferenceAlgorithm bpia;
      setModel(bpia);
      bpia.inferPosteriorProbabilities(map, false);
      std::vector<ProteinIdentification> ref_proteins;
      PeptideIdentificationList ref_peptides;
      reference(nativeMap(), false, ref_proteins, ref_peptides);

      const auto& data = map.getIdentificationData();
      TEST_EQUAL(data.getInferenceResults().size(), 1)
      ABORT_IF(data.getInferenceResults().size() != 1)
      const auto& result = data.getInferenceResults()[0];
      TEST_EQUAL(result.inputs.size(), 1)
      TEST_EQUAL(result.inputs[0].run_uuid, data.getRuns()[0].getUuid())
      TEST_EQUAL(result.proteins.getInferenceEngine(), "Epifany")
      TEST_EQUAL(result.proteins.getScoreType(), "Posterior Probability")
      // the protein of the unassigned PSM is not inferred: it is kept with score 0
      const auto scores = proteinScores(map);
      TEST_EQUAL(scores.size(), 4)
      TEST_EQUAL(ref_proteins[0].getHits().size(), 3)
      for (const auto& hit : ref_proteins[0].getHits())
      {
        TEST_REAL_SIMILAR(scores.at(hit.getAccession()), hit.getScore())
      }
      TEST_REAL_SIMILAR(scores.at("P4"), 0.0)
      TEST_EQUAL(scores.at("P1") > scores.at("P2"), true)
      TEST_EQUAL(result.proteins.getIndistinguishableProteins().size(), 4)

      // the PSMs have posterior probabilities, updated by inference; the unassigned one is converted only
      TEST_EQUAL(data.getPrimaryScoreDefinition()->name, "Posterior Probability")
      TEST_EQUAL(data.getPrimaryScoreDefinition()->higher_better, true)
      const auto psms = matchScores(map);
      TEST_EQUAL(psms.size(), 4)
      TEST_EQUAL(ref_peptides.size(), 3)
      for (const auto& peptide : ref_peptides)
      {
        TEST_REAL_SIMILAR(psms.at(peptide.getHits()[0].getSequence().toString()), peptide.getHits()[0].getScore())
      }
      TEST_REAL_SIMILAR(psms.at("PEPTIDED"), 0.9)
      TEST_NOT_EQUAL(psms.at("PEPTIDEA"), 0.99)

      // the result is the protein run of the map
      const auto exported = IdentificationDataConverter::exportMapIdentifications(map);
      TEST_EQUAL(exported.proteins.size(), 1)
      ABORT_IF(exported.proteins.size() != 1)
      TEST_EQUAL(exported.proteins[0].getInferenceEngine(), "Epifany")
      TEST_EQUAL(exported.proteins[0].getHits().size(), 4)
      for (const auto& hit : exported.proteins[0].getHits())
      {
        TEST_REAL_SIMILAR(scores.at(hit.getAccession()), hit.getScore())
      }
      TEST_EQUAL(exported.at({0})[0].getScoreType(), "Posterior Probability")
    }
    END_SECTION

    START_SECTION([EXTRA] inferPosteriorProbabilities(ConsensusMap&) filters PSMs by probability)
    {
      // PEPTIDEC (probability 0.95) is below the cutoff: its match is erased, and P3 is left without evidence
      auto map = nativeMap();
      BayesianProteinInferenceAlgorithm bpia;
      setModel(bpia, "0.96");
      bpia.inferPosteriorProbabilities(map, false);
      const auto psms = matchScores(map);
      TEST_EQUAL(psms.size(), 2)
      TEST_EQUAL(psms.count("PEPTIDEC"), 0)
      TEST_EQUAL(psms.count("PEPTIDED"), 0)
      const auto scores = proteinScores(map);
      TEST_EQUAL(scores.size(), 2)
      TEST_EQUAL(scores.count("P3"), 0)
      // the feature without its match links no identification
      TEST_EQUAL(map[2].getIDMatches().empty(), true)
      TEST_EQUAL(map[2].getIDQueries().empty(), true)
    }
    END_SECTION

    START_SECTION([EXTRA] inferPosteriorProbabilities(ConsensusMap&) with greedy group resolution)
    {
      // the shared peptide keeps the protein that the peptide identification path keeps
      auto map = nativeMap();
      BayesianProteinInferenceAlgorithm bpia;
      setModel(bpia);
      bpia.inferPosteriorProbabilities(map, true);
      std::vector<ProteinIdentification> ref_proteins;
      PeptideIdentificationList ref_peptides;
      reference(nativeMap(), true, ref_proteins, ref_peptides);
      const auto proteins = matchProteins(map);
      for (const auto& peptide : ref_peptides)
      {
        const auto& hit = peptide.getHits()[0];
        const auto expected = hit.extractProteinAccessionsSet();
        const auto& actual = proteins.at(hit.getSequence().toString());
        TEST_EQUAL(ListUtils::concatenate(std::vector<std::string>(actual.begin(), actual.end()), "+"),
                   ListUtils::concatenate(std::vector<std::string>(expected.begin(), expected.end()), "+"))
      }
      TEST_EQUAL(proteins.at("PEPTIDEB").size(), 1)
    }
    END_SECTION

    START_SECTION([EXTRA] inferPosteriorProbabilities(ConsensusMap&) needs one protein run and probabilities)
    {
      BayesianProteinInferenceAlgorithm bpia;
      setModel(bpia);
      // no identifications
      ConsensusMap empty;
      TEST_EXCEPTION(Exception::MissingInformation, bpia.inferPosteriorProbabilities(empty, false))
      // two runs in two protein runs (merging pools them)
      auto map = nativeMap();
      auto second = nativeMap();
      map.getIdentificationData().merge(second.getIdentificationData());
      TEST_EXCEPTION(Exception::MissingInformation, bpia.inferPosteriorProbabilities(map, false))
      // two protein runs, one of them without peptide identifications
      auto two_runs = nativeMap();
      auto ids = IdentificationDataConverter::exportMapIdentifications(two_runs);
      ids.proteins.push_back(ids.proteins[0]);
      ids.proteins[1].setIdentifier("other");
      IdentificationDataConverter::importMapIdentifications(two_runs, ids);
      TEST_EXCEPTION(Exception::MissingInformation, bpia.inferPosteriorProbabilities(two_runs, false))
      // no (error) probabilities
      auto scored = nativeMap("XTandem");
      TEST_EXCEPTION(Exception::MissingInformation, bpia.inferPosteriorProbabilities(scored, false))
    }
    END_SECTION

END_TEST
