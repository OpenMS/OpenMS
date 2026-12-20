// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Julianus Pfeuffer $
// $Authors: Julianus Pfeuffer $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/ANALYSIS/ID/BayesianProteinInferenceAlgorithm.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/FORMAT/IdXMLFile.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <sstream>
#include <tuple>
#include <unordered_map>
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

          // the prior of a protein: gamma, or its entry in priors
          auto priorOf = [&](const std::map<std::string, double>& priors, const std::string& acc)
          {
            auto it = priors.find(acc);
            return it == priors.end() ? gamma : it->second;
          };
          auto exactPosteriors = [&](const std::vector<std::string>& accs, const std::vector<Pep>& pep_list,
                                     const std::map<std::string, double>& priors = {})
          {
            const Size n = accs.size();
            std::map<std::string, Size> idx;
            for (Size i = 0; i < n; ++i) idx[accs[i]] = i;
            std::vector<double> numerator(n, 0.0);
            double denominator = 0.0;
            for (unsigned long state = 0; state < (1ul << n); ++state)
            {
              double w = 1.0;
              for (Size i = 0; i < n; ++i) w *= ((state >> i) & 1ul) ? priorOf(priors, accs[i]) : 1.0 - priorOf(priors, accs[i]);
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

          // Same enumeration for the posteriors of the PSMs (keyed by sequence) and of
          // "any of these proteins is present" (keyed by the accessions joined with ',')
          auto exactOtherPosteriors = [&](const std::vector<std::string>& accs, const std::vector<Pep>& pep_list,
                                          const std::vector<std::vector<std::string>>& groups,
                                          const std::map<std::string, double>& priors = {})
          {
            const Size n = accs.size();
            std::map<std::string, Size> idx;
            for (Size i = 0; i < n; ++i) idx[accs[i]] = i;
            std::map<std::string, double> numerator;
            double denominator = 0.0;
            for (unsigned long state = 0; state < (1ul << n); ++state)
            {
              double w = 1.0;
              for (Size i = 0; i < n; ++i) w *= ((state >> i) & 1ul) ? priorOf(priors, accs[i]) : 1.0 - priorOf(priors, accs[i]);
              std::map<std::string, double> present; // P(peptide present | state, its evidence)
              for (const auto& pep : pep_list)
              {
                int nr_present = 0;
                for (const auto& a : pep.prots) nr_present += (state >> idx.at(a)) & 1ul;
                const double q = 1.0 - (1.0 - beta) * std::pow(1.0 - alpha, nr_present);
                const double yes = q * pep.prob * c;
                const double no = (1.0 - q) * (1.0 - pep.prob) * (1.0 - c);
                w *= yes + no;
                present[pep.seq] = yes / (yes + no);
              }
              denominator += w;
              for (const auto& pep : pep_list) numerator[pep.seq] += w * present[pep.seq];
              for (const auto& group : groups)
              {
                bool any = false;
                for (const auto& a : group) any = any || ((state >> idx.at(a)) & 1ul);
                if (any) numerator[ListUtils::concatenate(group, ",")] += w;
              }
            }
            for (auto& entry : numerator) entry.second /= denominator;
            return numerator;
          };

          // runs the inference; returns the protein posteriors, and the PSM and group posteriors in other
          auto inferred = [&](const std::vector<std::string>& accs, const std::vector<Pep>& pep_list, double dampening,
                              const std::function<void(Param&)>& tweak = {},
                              std::map<std::string, double>* other = nullptr)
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
            if (tweak) tweak(p);
            bpia.setParameters(p);
            bpia.inferPosteriorProbabilities(prots, peps, false);
            std::map<std::string, double> result;
            for (const auto& ph : prots[0].getHits()) result[ph.getAccession()] = ph.getScore();
            if (other != nullptr)
            {
              other->clear();
              for (const auto& pep_id : peps)
              {
                for (const auto& hit : pep_id.getHits()) (*other)[hit.getSequence().toUnmodifiedString()] = hit.getScore();
              }
              for (const auto& group : prots[0].getIndistinguishableProteins())
              {
                (*other)[ListUtils::concatenate(group.accessions, ",")] = group.probability;
              }
            }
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

          // exact_inference:max_proteins enumerates small components instead: exact also with cycles and dampening
          auto exactMode = [](Param& p) { p.setValue("exact_inference:max_proteins", 16); };
          const auto enumerated = inferred(accs, pep_list, 1e-3, exactMode);
          const auto loop_enumerated = inferred(loop_accs, loop_peps, 1e-3, exactMode);
          TOLERANCE_ABSOLUTE(1e-12)
          for (const auto& a : accs)
          {
            TEST_REAL_SIMILAR(enumerated.at(a), exact.at(a))
          }
          for (const auto& a : loop_accs)
          {
            TEST_REAL_SIMILAR(loop_enumerated.at(a), loop_exact.at(a))
          }

          // ... and with a limit below the size of a component, that component is left to belief propagation
          const auto loop_too_large = inferred(loop_accs, loop_peps, 1e-3,
                                               [](Param& p) { p.setValue("exact_inference:max_proteins", 2); });
          TOLERANCE_ABSOLUTE(1e-6) // the order of the messages may differ between runs
          for (const auto& a : loop_accs)
          {
            TEST_REAL_SIMILAR(loop_too_large.at(a), loop_bp.at(a))
          }

          // PSM and group posteriors: from the enumeration, and from belief propagation without dampening on trees
          auto withOthers = [](Param& p)
          {
            p.setValue("update_PSM_probabilities", "true");
            p.setValue("annotate_group_probabilities", "true");
          };
          const auto others_exact = exactOtherPosteriors(accs, pep_list, {{"P4", "P5"}});
          std::map<std::string, double> others_enumerated, others_undamped;
          inferred(accs, pep_list, 1e-3, [&](Param& p) { withOthers(p); exactMode(p); }, &others_enumerated);
          const auto undamped = inferred(accs, pep_list, 1e-3,
                                         [&](Param& p) { withOthers(p); p.setValue("exact_inference:undamped_trees", "true"); },
                                         &others_undamped);
          for (const auto& entry : others_exact)
          {
            STATUS(entry.first + ": exact " + std::to_string(entry.second) + ", enumerated " + std::to_string(others_enumerated.at(entry.first)) + ", undamped " + std::to_string(others_undamped.at(entry.first)))
            TOLERANCE_ABSOLUTE(1e-12)
            TEST_REAL_SIMILAR(others_enumerated.at(entry.first), entry.second)
            TOLERANCE_ABSOLUTE(1e-6)
            TEST_REAL_SIMILAR(others_undamped.at(entry.first), entry.second)
          }
          // undamped_trees removes the dampening bias on the (tree-shaped) components
          for (const auto& a : accs)
          {
            TEST_REAL_SIMILAR(undamped.at(a), exact.at(a))
          }

          // model_parameters:prot_prior_per_group: the indistinguishable P4 and P5 share the prior of one protein,
          // 1 - (1 - gamma)^(1/2) each, so that "P4 or P5 present" has the prior gamma; the others keep gamma
          {
            const std::map<std::string, double> group_priors {{"P4", 1.0 - std::sqrt(1.0 - gamma)}, {"P5", 1.0 - std::sqrt(1.0 - gamma)}};
            const auto grp_exact = exactPosteriors(accs, pep_list, group_priors);
            const auto grp_others_exact = exactOtherPosteriors(accs, pep_list, {{"P4", "P5"}}, group_priors);
            auto perGroup = [&](Param& p) { withOthers(p); p.setValue("model_parameters:prot_prior_per_group", "true"); };
            std::map<std::string, double> grp_others_enumerated, grp_others_undamped;
            const auto grp_enumerated = inferred(accs, pep_list, 1e-3, [&](Param& p) { perGroup(p); exactMode(p); },
                                                 &grp_others_enumerated);
            const auto grp_undamped = inferred(accs, pep_list, 0.0, perGroup, &grp_others_undamped);
            for (const auto& a : accs)
            {
              STATUS(a + " (prior per group): exact " + std::to_string(grp_exact.at(a)) + ", enumerated " + std::to_string(grp_enumerated.at(a)) + ", belief propagation " + std::to_string(grp_undamped.at(a)))
              TOLERANCE_ABSOLUTE(1e-12)
              TEST_REAL_SIMILAR(grp_enumerated.at(a), grp_exact.at(a))
              TOLERANCE_ABSOLUTE(1e-6)
              TEST_REAL_SIMILAR(grp_undamped.at(a), grp_exact.at(a))
            }
            for (const auto& entry : grp_others_exact)
            {
              TOLERANCE_ABSOLUTE(1e-12)
              TEST_REAL_SIMILAR(grp_others_enumerated.at(entry.first), entry.second)
              TOLERANCE_ABSOLUTE(1e-6)
              TEST_REAL_SIMILAR(grp_others_undamped.at(entry.first), entry.second)
            }
            // the group starts from gamma instead of 1 - (1 - gamma)^2: lower group posterior, same for P6 or lower
            TEST_EQUAL(grp_others_exact.at("P4,P5") < others_exact.at("P4,P5"), true)
            TEST_REAL_SIMILAR(grp_exact.at("P1"), exact.at("P1")) // other components are unchanged
          }

          // the regularizing factor: enumeration and undamped belief propagation agree on trees
          auto regularized = [](Param& p) { p.setValue("model_parameters:regularize", "true"); };
          std::map<std::string, double> psms_enumerated, psms_undamped;
          const auto reg_enumerated = inferred(accs, pep_list, 1e-3,
                                               [&](Param& p) { regularized(p); withOthers(p); exactMode(p); }, &psms_enumerated);
          const auto reg_undamped = inferred(accs, pep_list, 1e-3,
                                             [&](Param& p) { regularized(p); withOthers(p); p.setValue("exact_inference:undamped_trees", "true"); },
                                             &psms_undamped);
          for (const auto& a : accs)
          {
            TEST_REAL_SIMILAR(reg_enumerated.at(a), reg_undamped.at(a))
          }
          for (const auto& entry : psms_undamped)
          {
            TEST_REAL_SIMILAR(psms_enumerated.at(entry.first), entry.second)
          }

          // param_optimize:objective marginal_likelihood picks the prior that maximizes the probability of the
          // evidence, sum over states of the (unnormalized) joint distribution above, in the grid search
          auto logEvidence = [&](const std::vector<std::string>& acc_list, const std::vector<Pep>& peps, double prior)
          {
            std::map<std::string, Size> idx;
            for (Size i = 0; i < acc_list.size(); ++i) idx[acc_list[i]] = i;
            double z = 0.0;
            for (unsigned long state = 0; state < (1ul << acc_list.size()); ++state)
            {
              double w = 1.0;
              for (Size i = 0; i < acc_list.size(); ++i) w *= ((state >> i) & 1ul) ? prior : 1.0 - prior;
              for (const auto& pep : peps)
              {
                int nr_present = 0;
                for (const auto& a : pep.prots) nr_present += (state >> idx.at(a)) & 1ul;
                const double q = 1.0 - (1.0 - beta) * std::pow(1.0 - alpha, nr_present);
                w *= (1.0 - q) * (1.0 - pep.prob) * (1.0 - c) + q * pep.prob * c;
              }
              z += w;
            }
            return std::log(z);
          };
          for (const std::vector<Pep>* peps : {&pep_list, &loop_peps})
          {
            const std::vector<std::string>& acc_list = (peps == &pep_list) ? accs : loop_accs;
            double best_prior = 0.0, best_log_z = -std::numeric_limits<double>::infinity();
            for (double prior : {0.2, 0.5, 0.7}) // the default grid of prot_prior
            {
              const double log_z = logEvidence(acc_list, *peps, prior);
              STATUS("prior " + std::to_string(prior) + ": log evidence " + std::to_string(log_z))
              if (log_z > best_log_z) { best_log_z = log_z; best_prior = prior; }
            }
            // decoys are not needed (all hits are targets here); the chosen parameters are kept in the algorithm's parameters
            double chosen = -1.0;
            {
              BayesianProteinInferenceAlgorithm bpia;
              Param p = bpia.getParameters();
              p.setValue("update_PSM_probabilities", "false");
              p.setValue("model_parameters:pep_emission", alpha);
              p.setValue("model_parameters:pep_spurious_emission", beta);
              p.setValue("model_parameters:prot_prior", -1.0);
              p.setValue("model_parameters:pep_prior", c);
              p.setValue("param_optimize:objective", "marginal_likelihood");
              bpia.setParameters(p);
              vector<ProteinIdentification> prots(1);
              prots[0].setIdentifier("run");
              for (const auto& a : acc_list)
              {
                ProteinHit ph;
                ph.setAccession(a);
                ph.setTargetDecoyType(ProteinHit::TargetDecoyType::TARGET);
                prots[0].insertHit(ph);
              }
              PeptideIdentificationList pep_ids;
              for (const auto& pep : *peps)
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
                pep_ids.push_back(pep_id);
              }
              bpia.inferPosteriorProbabilities(prots, pep_ids, false);
              chosen = bpia.getParameters().getValue("model_parameters:prot_prior");
            }
            TEST_REAL_SIMILAR(chosen, best_prior)
          }

          // restore the tolerances of the other sections
          TOLERANCE_ABSOLUTE(0.002)
          TOLERANCE_RELATIVE(1.002)
        }
    END_SECTION

    START_SECTION([EXTRA] unobserved peptides (setTheoreticalPeptides) match a brute-force enumeration)
        {
          // Each unobserved peptide k with detectability d_k and parents S_k adds the factor
          //   P(Y_k = 0 | X) = (1-beta) (1 - alpha d_k)^(nr. of present proteins in S_k)
          // to the joint distribution of the model (see the tree-shaped components section above), and an observed
          // peptide that is a theoretical peptide has the emission probability alpha d_k.
          struct Pep { std::string seq; double prob; std::vector<std::string> prots; };
          struct Missing { double d; std::vector<std::string> prots; };
          const double alpha = 0.7, beta = 0.05, c = 0.3;
          const std::vector<std::string> accs {"P1", "P2", "P3", "P4"};
          const std::vector<Pep> pep_list {
            {"PEPTIDEA", 0.9, {"P1"}},
            {"PEPTIDEB", 0.6, {"P1", "P2"}},
            {"PEPTIDEC", 0.3, {"P2", "P3"}},
            {"PEPTIDED", 0.8, {"P3"}},
            {"PEPTIDEE", 0.95, {"P4"}}
          };
          // TLDEA (I/L) and TIDEB are parts of observed peptides; P4 has no theoretical peptides
          std::unordered_map<std::string, BayesianProteinInferenceAlgorithm::TheoreticalPeptides> theoretical {
            {"P1", {{"TLDEA", 0.9}, {"MASSAGEK", 0.5}, {"SHAREDR", 0.6}}},
            {"P2", {{"TIDEB", 0.9}, {"SHAREDR", 0.6}, {"QTHERK", 0.9}}},
            {"P3", {{"PEPTIDED", 0.9}, {"LQNELYK", 0.3}}}
          };
          const std::vector<Missing> unobserved {
            {0.5, {"P1"}}, {0.6, {"P1", "P2"}}, {0.9, {"P2"}}, {0.3, {"P3"}}
          };
          // observed theoretical peptides
          const std::map<std::string, double> observed_detectability {{"PEPTIDED", 0.9}};

          // posteriors and log evidence by enumeration
          auto bruteForce = [&](double gamma, bool with_missing, double& log_z)
          {
            const Size n = accs.size();
            std::map<std::string, Size> idx;
            for (Size i = 0; i < n; ++i) idx[accs[i]] = i;
            std::vector<double> numerator(n, 0.0);
            double z = 0.0;
            for (unsigned long state = 0; state < (1ul << n); ++state)
            {
              double w = 1.0;
              for (Size i = 0; i < n; ++i) w *= ((state >> i) & 1ul) ? gamma : 1.0 - gamma;
              for (const auto& pep : pep_list)
              {
                int nr_present = 0;
                for (const auto& a : pep.prots) nr_present += (state >> idx.at(a)) & 1ul;
                const double d = (with_missing && observed_detectability.count(pep.seq)) ? observed_detectability.at(pep.seq) : 1.0;
                const double q = 1.0 - (1.0 - beta) * std::pow(1.0 - alpha * d, nr_present);
                w *= (1.0 - q) * (1.0 - pep.prob) * (1.0 - c) + q * pep.prob * c;
              }
              if (with_missing)
              {
                for (const auto& m : unobserved)
                {
                  int nr_present = 0;
                  for (const auto& a : m.prots) nr_present += (state >> idx.at(a)) & 1ul;
                  w *= (1.0 - beta) * std::pow(1.0 - alpha * m.d, nr_present);
                }
              }
              z += w;
              for (Size i = 0; i < n; ++i) if ((state >> i) & 1ul) numerator[i] += w;
            }
            log_z = std::log(z);
            std::map<std::string, double> result;
            for (Size i = 0; i < n; ++i) result[accs[i]] = numerator[i] / z;
            return result;
          };

          // returns the protein posteriors; chosen_prior: the prot_prior after inference
          auto inferred = [&](double gamma, const std::function<void(Param&)>& tweak, bool with_missing, double& chosen_prior)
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
            if (tweak) tweak(p);
            bpia.setParameters(p);
            if (with_missing) bpia.setTheoreticalPeptides(theoretical);
            bpia.inferPosteriorProbabilities(prots, peps, false);
            chosen_prior = bpia.getParameters().getValue("model_parameters:prot_prior");
            std::map<std::string, double> result;
            for (const auto& ph : prots[0].getHits()) result[ph.getAccession()] = ph.getScore();
            return result;
          };

          auto exactMode = [](Param& p) { p.setValue("exact_inference:max_proteins", 16); };
          auto undampedTrees = [](Param& p) { p.setValue("exact_inference:undamped_trees", "true"); };
          double log_z = 0.0, chosen = 0.0;
          const auto expected = bruteForce(0.4, true, log_z);
          const auto expected_without = bruteForce(0.4, false, log_z);
          const auto enumerated = inferred(0.4, exactMode, true, chosen);
          const auto propagated = inferred(0.4, undampedTrees, true, chosen);
          const auto without = inferred(0.4, exactMode, false, chosen);
          TOLERANCE_RELATIVE(1.0)
          for (const auto& a : accs)
          {
            STATUS(a + ": exact " + std::to_string(expected.at(a)) + ", enumerated " + std::to_string(enumerated.at(a)) + ", belief propagation " + std::to_string(propagated.at(a)) + ", without unobserved peptides " + std::to_string(without.at(a)))
            TOLERANCE_ABSOLUTE(1e-12)
            TEST_REAL_SIMILAR(enumerated.at(a), expected.at(a))
            TEST_REAL_SIMILAR(without.at(a), expected_without.at(a))
            TOLERANCE_ABSOLUTE(1e-6)
            TEST_REAL_SIMILAR(propagated.at(a), expected.at(a))
          }
          // unobserved peptides lower the posteriors of P1-P3; P4 has none
          TEST_EQUAL(enumerated.at("P1") < without.at("P1"), true)
          TEST_EQUAL(enumerated.at("P3") < without.at("P3"), true)
          TOLERANCE_ABSOLUTE(1e-12)
          TEST_REAL_SIMILAR(enumerated.at("P4"), without.at("P4"))

          // the marginal likelihood includes the unobserved peptides
          double best_prior = 0.0, best_log_z = -std::numeric_limits<double>::infinity();
          for (double prior : {0.2, 0.5, 0.7})
          {
            bruteForce(prior, true, log_z);
            if (log_z > best_log_z) { best_log_z = log_z; best_prior = prior; }
          }
          inferred(-1.0, [](Param& p) { p.setValue("param_optimize:objective", "marginal_likelihood"); }, true, chosen);
          TEST_REAL_SIMILAR(chosen, best_prior)

          // ... and the proteins with theoretical peptides but without PSMs (all their peptides are unobserved):
          // each adds the factor (1-gamma) + gamma prod_k (1 - alpha d_k), and (1-beta) per peptide
          const Size nr_outside = 6;
          for (Size i = 0; i < nr_outside; ++i)
          {
            theoretical["Q" + std::to_string(i)] = {{std::string(5 + i, 'W') + "K", 0.8}, {std::string(5 + i, 'Y') + "K", 0.8}};
          }
          double best_prior_all = 0.0;
          best_log_z = -std::numeric_limits<double>::infinity();
          for (double prior : {0.2, 0.5, 0.7})
          {
            bruteForce(prior, true, log_z);
            log_z += nr_outside * (std::log(1.0 - prior + prior * (1.0 - alpha * 0.8) * (1.0 - alpha * 0.8)) + 2 * std::log(1.0 - beta));
            STATUS("prior " + std::to_string(prior) + ": log evidence with the proteins without PSMs " + std::to_string(log_z))
            if (log_z > best_log_z) { best_log_z = log_z; best_prior_all = prior; }
          }
          inferred(-1.0, [](Param& p) { p.setValue("param_optimize:objective", "marginal_likelihood"); }, true, chosen);
          TEST_REAL_SIMILAR(chosen, best_prior_all)
          STATUS("best prior without/with the proteins without PSMs: " + std::to_string(best_prior) + "/" + std::to_string(best_prior_all))

          TOLERANCE_ABSOLUTE(0.002)
          TOLERANCE_RELATIVE(1.002)
        }
    END_SECTION

    START_SECTION([EXTRA] marginal likelihood: an unobserved peptide shared by proteins of different components counts once)
        {
          // P1 and P2 are in different components (no shared PSM), but share the unobserved peptide SHAREDR: in the
          // noisy-OR model it is absent with (1 - beta) * prod over present parents (1 - alpha d), once
          const double alpha = 0.5, gamma = 0.3, c = 0.3;
          const std::vector<std::pair<std::string, double>> psms {{"PEPTIDEA", 0.9}, {"PEPTIDEB", 0.7}}; // of P1, P2
          std::unordered_map<std::string, BayesianProteinInferenceAlgorithm::TheoreticalPeptides> theoretical {
            {"P1", {{"SHAREDR", 0.4}, {"ONLYAK", 0.6}}},
            {"P2", {{"SHAREDR", 0.4}}}
          };
          auto logEvidence = [&](double beta)
          {
            double z = 0.0;
            for (unsigned state = 0; state < 4; ++state)
            {
              const bool p1 = state & 1u, p2 = state & 2u;
              double w = (p1 ? gamma : 1.0 - gamma) * (p2 ? gamma : 1.0 - gamma);
              for (Size i = 0; i < 2; ++i)
              {
                const double q = 1.0 - (1.0 - beta) * ((i == 0 ? p1 : p2) ? 1.0 - alpha : 1.0);
                w *= (1.0 - q) * (1.0 - psms[i].second) * (1.0 - c) + q * psms[i].second * c;
              }
              w *= (1.0 - beta) * std::pow(1.0 - alpha * 0.4, int(p1) + int(p2)); // SHAREDR
              w *= (1.0 - beta) * (p1 ? 1.0 - alpha * 0.6 : 1.0);                   // ONLYAK
              z += w;
            }
            return std::log(z);
          };

          vector<ProteinIdentification> prots(1);
          prots[0].setIdentifier("run");
          for (const std::string a : {"P1", "P2"})
          {
            ProteinHit ph;
            ph.setAccession(a);
            ph.setTargetDecoyType(ProteinHit::TargetDecoyType::TARGET);
            prots[0].insertHit(ph);
          }
          PeptideIdentificationList peps;
          for (Size i = 0; i < 2; ++i)
          {
            PeptideHit hit;
            hit.setSequence(AASequence::fromString(psms[i].first));
            hit.setCharge(2);
            hit.setScore(psms[i].second);
            hit.setTargetDecoyType(PeptideHit::TargetDecoyType::TARGET);
            hit.addPeptideEvidence(PeptideEvidence(i == 0 ? "P1" : "P2"));
            PeptideIdentification pep_id;
            pep_id.setIdentifier("run");
            pep_id.setScoreType("Posterior Probability");
            pep_id.setHigherScoreBetter(true);
            pep_id.insertHit(hit);
            peps.push_back(pep_id);
          }
          BayesianProteinInferenceAlgorithm bpia;
          Param p = bpia.getParameters();
          p.setValue("model_parameters:pep_emission", alpha);
          p.setValue("model_parameters:pep_spurious_emission", -1.0); // grid search over beta
          p.setValue("model_parameters:prot_prior", gamma);
          p.setValue("model_parameters:pep_prior", c);
          p.setValue("param_optimize:objective", "marginal_likelihood");
          bpia.setParameters(p);
          bpia.setTheoreticalPeptides(theoretical);
          // the objective is logged per grid point ("Evaluating: alpha beta gamma", then "Log marginal likelihood: x")
          std::ostringstream log;
          getThreadLocalLogInfo().insert(log);
          bpia.inferPosteriorProbabilities(prots, peps, false);
          getThreadLocalLogInfo().remove(log);
          std::istringstream lines(log.str());
          std::string line;
          double beta = -1.0;
          Size nr_checked = 0;
          // the log has 6 significant digits; counting SHAREDR twice would add log(1 - beta) (relative 2e-3 to 0.1)
          TOLERANCE_ABSOLUTE(1e-12)
          TOLERANCE_RELATIVE(1.0 + 1e-5)
          while (std::getline(lines, line))
          {
            if (line.rfind("Evaluating: ", 0) == 0)
            {
              double a, g;
              std::istringstream(line.substr(12)) >> a >> beta >> g;
            }
            else if (line.rfind("Log marginal likelihood: ", 0) == 0)
            {
              const double logged = std::stod(line.substr(25));
              STATUS("beta " + std::to_string(beta) + ": logged " + std::to_string(logged) + ", joint " + std::to_string(logEvidence(beta)))
              TEST_REAL_SIMILAR(logged, logEvidence(beta))
              ++nr_checked;
            }
          }
          TEST_EQUAL(nr_checked, 3) // beta in {0.01, 0.2, 0.4}
          TOLERANCE_ABSOLUTE(0.002)
          TOLERANCE_RELATIVE(1.002)
        }
    END_SECTION

    START_SECTION((static std::unordered_map<std::string, TheoreticalPeptides> computeTheoreticalPeptides(const std::vector<std::pair<std::string, std::string>>& accessions_and_sequences, const std::string& enzyme, Size min_length, Size max_length, double detectability, const std::vector<std::vector<std::string>>& reference_runs = {}, double pseudo_count = 3.0)))
        {
          // trypsin: MK | APEPTIDER | AAAK | LLLLLLK (MK is too short)
          const std::vector<std::pair<std::string, std::string>> proteins {{"P1", "MKAPEPTIDERAAAKLLLLLLK"}};
          auto toMap = [](const BayesianProteinInferenceAlgorithm::TheoreticalPeptides& peptides)
          {
            return std::map<std::string, double>(peptides.begin(), peptides.end());
          };
          auto constant = BayesianProteinInferenceAlgorithm::computeTheoreticalPeptides(proteins, "Trypsin", 4, 40, 0.5);
          TEST_EQUAL(constant.size(), 1)
          std::map<std::string, double> peptides = toMap(constant.at("P1"));
          TEST_EQUAL(peptides.size(), 3)
          TEST_REAL_SIMILAR(peptides.at("APEPTLDER"), 0.5) // with I replaced by L
          TEST_REAL_SIMILAR(peptides.at("AAAK"), 0.5)
          TEST_REAL_SIMILAR(peptides.at("LLLLLLK"), 0.5)
          // the length limits
          TEST_EQUAL(BayesianProteinInferenceAlgorithm::computeTheoreticalPeptides(proteins, "Trypsin", 5, 8, 0.5).at("P1").size(), 1)

          // reference runs: APEPTIDER and AAAK observed (as cleavage products of a missed cleavage) in run 1, AAAK in run 2.
          // A run counts for a peptide if another peptide of the protein was observed in it.
          const std::vector<std::vector<std::string>> reference_runs {{"APEPTIDERAAAK"}, {"AAAK", "AAAK"}};
          auto learned = BayesianProteinInferenceAlgorithm::computeTheoreticalPeptides(proteins, "Trypsin", 4, 40, 0.5, reference_runs, 1.0);
          peptides = toMap(learned.at("P1"));
          // n/m: APEPTLDER 1/2 (runs 1 and 2), AAAK 1/1 (in run 2 nothing else), LLLLLLK 0/2; pooled fraction f = 2/5;
          // d = (n + f) / (m + 1) * 0.5 / f
          const double f = 2.0 / 5.0;
          TEST_REAL_SIMILAR(peptides.at("APEPTLDER"), (1 + f) / (2 + 1.0) * 0.5 / f)
          TEST_REAL_SIMILAR(peptides.at("AAAK"), (1 + f) / (1 + 1.0) * 0.5 / f)
          TEST_REAL_SIMILAR(peptides.at("LLLLLLK"), (0 + f) / (2 + 1.0) * 0.5 / f)
          // the default pseudo count is 3
          TEST_REAL_SIMILAR(toMap(BayesianProteinInferenceAlgorithm::computeTheoreticalPeptides(proteins, "Trypsin", 4, 40, 0.5, reference_runs).at("P1")).at("LLLLLLK"),
                            (0 + 3 * f) / (2 + 3.0) * 0.5 / f)
          // no reference runs: the default
          TEST_REAL_SIMILAR(toMap(BayesianProteinInferenceAlgorithm::computeTheoreticalPeptides(proteins, "Trypsin", 4, 40, 0.5, {}, 1.0).at("P1")).at("AAAK"), 0.5)

          // AAAK shared with P2 (GGGGGK | AAAK): P1 counts as observed in a run only through its unique peptides
          // (APEPTLDER, LLLLLLK); P2 has no other unique peptide than GGGGGK, so it counts through any for that one.
          // n/m: P1 APEPTLDER 0/0 (no other unique one observed), AAAK 1/1 (run 1), LLLLLLK 0/1 (run 1);
          //      P2 GGGGGK 0/2 (AAAK in both runs), AAAK 0/0; pooled fraction f = 1/4
          const std::vector<std::pair<std::string, std::string>> shared {{"P1", "MKAPEPTIDERAAAKLLLLLLK"}, {"P2", "GGGGGKAAAK"}};
          auto learned_shared = BayesianProteinInferenceAlgorithm::computeTheoreticalPeptides(shared, "Trypsin", 4, 40, 0.5, reference_runs, 1.0);
          const double g = 1.0 / 4.0;
          peptides = toMap(learned_shared.at("P1"));
          TEST_REAL_SIMILAR(peptides.at("APEPTLDER"), (0 + g) / (0 + 1.0) * 0.5 / g)
          TEST_REAL_SIMILAR(peptides.at("AAAK"), 1.0) // (1 + g) / 2 * 0.5 / g = 1.25, capped
          TEST_REAL_SIMILAR(peptides.at("LLLLLLK"), (0 + g) / (1 + 1.0) * 0.5 / g)
          peptides = toMap(learned_shared.at("P2"));
          TEST_REAL_SIMILAR(peptides.at("GGGGGK"), (0 + g) / (2 + 1.0) * 0.5 / g)
          TEST_REAL_SIMILAR(peptides.at("AAAK"), 0.5)

          // digestion before the I/L normalization: chymotrypsin cleaves after L but not after I
          // (AAAAIAAAAF | GGGGL | GGGGW, not AAAAI | AAAAF | ...)
          const std::vector<std::pair<std::string, std::string>> chymo {{"P1", "AAAAIAAAAFGGGGLGGGGW"}};
          peptides = toMap(BayesianProteinInferenceAlgorithm::computeTheoreticalPeptides(chymo, "Chymotrypsin", 1, 40, 0.5).at("P1"));
          TEST_EQUAL(peptides.size(), 3)
          TEST_EQUAL(peptides.count("AAAALAAAAF"), 1)
          TEST_EQUAL(peptides.count("GGGGL"), 1)
          TEST_EQUAL(peptides.count("GGGGW"), 1)
          // ... the same for the observed sequences of reference runs: AAAAIAAAAF is observed, GGGGW is not
          const std::vector<std::vector<std::string>> chymo_reference {{"AAAAIAAAAF", "GGGGL"}};
          peptides = toMap(BayesianProteinInferenceAlgorithm::computeTheoreticalPeptides(chymo, "Chymotrypsin", 1, 40, 0.5, chymo_reference, 1.0).at("P1"));
          TEST_EQUAL(peptides.at("AAAALAAAAF") > peptides.at("GGGGW"), true)
        }
    END_SECTION

    START_SECTION((void setIntensityCalibration(const std::vector<std::vector<std::pair<std::string, double>>>& reference_runs, const std::string& enzyme, Size nr_bins = 10)))
        {
          using Theoretical = std::unordered_map<std::string, BayesianProteinInferenceAlgorithm::TheoreticalPeptides>;
          const Theoretical theoretical {
            {"R1", {{"AAAK", 0.5}, {"CCCK", 0.5}, {"DDDK", 0.5}, {"EEEK", 0.5}}},
            {"R2", {{"FFFK", 0.5}, {"GGGK", 0.5}, {"HHHK", 0.5}, {"MMMK", 0.5}}},
            {"P1", {{"NNNK", 0.5}, {"PPPK", 0.5}, {"QQQK", 0.5}}},
            {"P2", {{"SSSK", 0.5}, {"TTTK", 0.5}, {"VVVK", 0.5}}},
            {"P3", {{"WWWK", 0.5}, {"YYYK", 0.5}, {"AACK", 0.5}}},
            {"P4", {{"LLLK", 0.5}, {"CCAK", 0.5}, {"DDAK", 0.5}}}
          };
          // Reference run: R1 shows all 4 peptides at 1e8, R2 only FFFK and GGGK (one PSM with a missed cleavage) at 1e6.
          // Per theoretical peptide of these present proteins: (log10 intensity of the others, observed):
          // R1 4 x (8, 1); R2 FFFK (6, 1), GGGK (6, 1), HHHK (6, 0), MMMK (6, 0). Two bins: (6, 0.5) and (8, 1); pooled
          // fraction 0.75; 10% quantile of A: 6. Scale f(A) / 0.75: 2/3 up to A = 6, 1 at A = 7, 4/3 from A = 8.
          const std::vector<std::vector<std::pair<std::string, double>>> reference {{
            {"AAAK", 1e8}, {"CCCK", 1e8}, {"DDDK", 1e8}, {"EEEK", 1e8}, {"FFFKGGGK", 1e6}}};

          // P1: PSM at 1e8 (scale 4/3); P2: at 1e7 (scale 1); P3: no intensity (scale 2/3); P4: at 1e8, but with a
          // posterior below 0.5 (scale 2/3). The proteins without PSMs (R1, R2) get the scale 2/3.
          std::vector<std::tuple<std::string, std::string, double, double>> psms {
            {"P1", "NNNK", 0.9, 1e8}, {"P2", "SSSK", 0.9, 1e7}, {"P3", "WWWK", 0.9, 0.0}, {"P4", "LLLK", 0.4, 1e8}};
          auto infer = [&psms](const std::function<void(BayesianProteinInferenceAlgorithm&)>& setUp)
          {
            vector<ProteinIdentification> prots(1);
            prots[0].setIdentifier("run");
            PeptideIdentificationList peps;
            for (const auto& [accession, sequence, probability, intensity] : psms)
            {
              ProteinHit ph;
              ph.setAccession(accession);
              ph.setTargetDecoyType(ProteinHit::TargetDecoyType::TARGET);
              prots[0].insertHit(ph);
              PeptideHit hit;
              hit.setSequence(AASequence::fromString(sequence));
              hit.setCharge(2);
              hit.setScore(probability);
              hit.setTargetDecoyType(PeptideHit::TargetDecoyType::TARGET);
              hit.addPeptideEvidence(PeptideEvidence(accession));
              PeptideIdentification pep_id;
              pep_id.setIdentifier("run");
              pep_id.setScoreType("Posterior Probability");
              pep_id.setHigherScoreBetter(true);
              pep_id.insertHit(hit);
              if (intensity > 0.0) pep_id.setMetaValue(BayesianProteinInferenceAlgorithm::PRECURSOR_INTENSITY, intensity);
              peps.push_back(pep_id);
            }
            BayesianProteinInferenceAlgorithm bpia;
            Param p = bpia.getParameters();
            p.setValue("model_parameters:pep_emission", 0.6);
            p.setValue("model_parameters:pep_spurious_emission", 0.01);
            p.setValue("model_parameters:prot_prior", 0.5);
            p.setValue("model_parameters:pep_prior", 0.3);
            p.setValue("psm_probability_cutoff", 0.1);
            bpia.setParameters(p);
            setUp(bpia);
            bpia.inferPosteriorProbabilities(prots, peps, false);
            std::map<std::string, double> posteriors;
            for (const auto& hit : prots[0].getHits()) posteriors[hit.getAccession()] = hit.getScore();
            return posteriors;
          };

          const auto calibrated = infer([&](BayesianProteinInferenceAlgorithm& bpia)
          {
            bpia.setTheoreticalPeptides(theoretical);
            bpia.setIntensityCalibration(reference, "Trypsin", 2);
          });
          // the same as the theoretical peptides with the detectabilities scaled by hand
          Theoretical scaled = theoretical;
          const std::map<std::string, double> scale {{"R1", 2.0 / 3.0}, {"R2", 2.0 / 3.0}, {"P1", 4.0 / 3.0}, {"P2", 1.0},
                                                     {"P3", 2.0 / 3.0}, {"P4", 2.0 / 3.0}};
          for (auto& [accession, peptides] : scaled)
          {
            for (auto& peptide : peptides) peptide.second *= scale.at(accession);
          }
          const auto by_hand = infer([&](BayesianProteinInferenceAlgorithm& bpia) { bpia.setTheoreticalPeptides(scaled); });
          const auto unscaled = infer([&](BayesianProteinInferenceAlgorithm& bpia) { bpia.setTheoreticalPeptides(theoretical); });
          TEST_EQUAL(calibrated.size(), 4)
          TOLERANCE_ABSOLUTE(1e-12)
          for (const auto& [accession, posterior] : by_hand)
          {
            STATUS(accession + ": calibrated " + std::to_string(calibrated.at(accession)) + ", by hand " +
                   std::to_string(posterior) + ", unscaled " + std::to_string(unscaled.at(accession)))
            TEST_REAL_SIMILAR(calibrated.at(accession), posterior)
          }
          // the scale matters: a protein at high intensity is penalized more for its unobserved peptides, one without
          // intensity less; at the typical intensity (scale 1) nothing changes
          TEST_EQUAL(calibrated.at("P1") < unscaled.at("P1"), true)
          TEST_EQUAL(calibrated.at("P3") > unscaled.at("P3"), true)
          TEST_REAL_SIMILAR(calibrated.at("P2"), unscaled.at("P2"))

          // no reference runs: no scaling
          const auto without = infer([&](BayesianProteinInferenceAlgorithm& bpia)
          {
            bpia.setTheoreticalPeptides(theoretical);
            bpia.setIntensityCalibration({}, "Trypsin");
          });
          for (const auto& [accession, posterior] : unscaled) TEST_REAL_SIMILAR(without.at(accession), posterior)
          // no present protein in the reference runs (only one peptide per protein): no scaling either
          const auto no_present = infer([&](BayesianProteinInferenceAlgorithm& bpia)
          {
            bpia.setTheoreticalPeptides(theoretical);
            bpia.setIntensityCalibration({{{"AAAK", 1e8}, {"FFFK", 1e6}}}, "Trypsin");
          });
          for (const auto& [accession, posterior] : unscaled) TEST_REAL_SIMILAR(no_present.at(accession), posterior)

          // A non-monotone calibration is made monotone by isotonic regression: R1 shows all its peptides at 1e6, R2
          // half of them at 1e7, R3 all at 1e8. Three bins: (6, 1), (7, 0.5), (8, 1); the first two are pooled to 0.75
          // (a running maximum would give 1 everywhere). Pooled fraction 10/12; scale 0.9 up to A = 7 (and without
          // intensity: the 10% quantile is 6), 1.05 at A = 7.5, 1.2 from A = 8.
          Theoretical theoretical3 = theoretical;
          theoretical3["R3"] = {{"NAAR", 0.5}, {"NCCR", 0.5}, {"NDDR", 0.5}, {"NEER", 0.5}};
          const std::vector<std::vector<std::pair<std::string, double>>> reference3 {{
            {"AAAK", 1e6}, {"CCCK", 1e6}, {"DDDK", 1e6}, {"EEEK", 1e6}, {"FFFK", 1e7}, {"GGGK", 1e7},
            {"NAAR", 1e8}, {"NCCR", 1e8}, {"NDDR", 1e8}, {"NEER", 1e8}}};
          psms = {{"P1", "NNNK", 0.9, 1e8}, {"P2", "SSSK", 0.9, std::pow(10.0, 7.5)}, {"P3", "WWWK", 0.9, 0.0},
                  {"P4", "LLLK", 0.4, 1e8}};
          const auto calibrated3 = infer([&](BayesianProteinInferenceAlgorithm& bpia)
          {
            bpia.setTheoreticalPeptides(theoretical3);
            bpia.setIntensityCalibration(reference3, "Trypsin", 3);
          });
          const std::map<std::string, double> scale3 {{"R1", 0.9}, {"R2", 0.9}, {"R3", 0.9}, {"P1", 1.2}, {"P2", 1.05},
                                                      {"P3", 0.9}, {"P4", 0.9}};
          Theoretical scaled3 = theoretical3;
          for (auto& [accession, peptides] : scaled3)
          {
            for (auto& peptide : peptides) peptide.second *= scale3.at(accession);
          }
          const auto by_hand3 = infer([&](BayesianProteinInferenceAlgorithm& bpia) { bpia.setTheoreticalPeptides(scaled3); });
          for (const auto& [accession, posterior] : by_hand3)
          {
            STATUS(accession + ": calibrated " + std::to_string(calibrated3.at(accession)) + ", by hand " +
                   std::to_string(posterior))
            TEST_REAL_SIMILAR(calibrated3.at(accession), posterior)
          }

          // Equal A share a bin (sorted by observation status and split, they would get different fractions). Only R2, with two
          // peptides observed at the same intensity: all four pairs have A = 3, two observed. With 2 or 10 bins that is
          // one bin (3, 0.5), so the scale is 1 at, below and above A = 3 (and nothing changes); splitting the tie gave
          // the bins (3, 0) and (3, 1), the scale 0 at A = 3 and 2 above.
          psms = {{"P1", "NNNK", 0.9, 1e3}, {"P2", "SSSK", 0.9, std::pow(10.0, 2.5)}, {"P3", "WWWK", 0.9, 0.0},
                  {"P4", "LLLK", 0.9, std::pow(10.0, 3.5)}};
          const auto unscaled_tie = infer([&](BayesianProteinInferenceAlgorithm& bpia) { bpia.setTheoreticalPeptides(theoretical); });
          for (Size nr_bins : {Size(2), Size(10)})
          {
            const auto tie = infer([&](BayesianProteinInferenceAlgorithm& bpia)
            {
              bpia.setTheoreticalPeptides(theoretical);
              bpia.setIntensityCalibration({{{"FFFK", 1e3}, {"GGGK", 1e3}}}, "Trypsin", nr_bins);
            });
            TEST_EQUAL(tie.size(), 4)
            for (const auto& [accession, posterior] : unscaled_tie)
            {
              STATUS(accession + " (" + std::to_string(nr_bins) + " bins): calibrated " + std::to_string(tie.at(accession)) +
                     ", unscaled " + std::to_string(posterior))
              TEST_REAL_SIMILAR(tie.at(accession), posterior)
            }
          }
          // A tie at a bin boundary is not split either: 3 bins of the first reference (boundaries after 2 and 5 of the
          // 8 pairs) split A = 6 (pairs 0-3); kept together, the bins are the same as with 2 bins.
          psms = {{"P1", "NNNK", 0.9, 1e8}, {"P2", "SSSK", 0.9, 1e7}, {"P3", "WWWK", 0.9, 0.0}, {"P4", "LLLK", 0.4, 1e8}};
          const auto three_bins = infer([&](BayesianProteinInferenceAlgorithm& bpia)
          {
            bpia.setTheoreticalPeptides(theoretical);
            bpia.setIntensityCalibration(reference, "Trypsin", 3);
          });
          for (const auto& [accession, posterior] : calibrated) TEST_REAL_SIMILAR(three_bins.at(accession), posterior)
          TOLERANCE_ABSOLUTE(0.002)

          BayesianProteinInferenceAlgorithm bpia;
          TEST_EXCEPTION(Exception::MissingInformation, bpia.setIntensityCalibration(reference, "Trypsin"))
          bpia.setTheoreticalPeptides(theoretical);
          TEST_EXCEPTION(Exception::InvalidValue, bpia.setIntensityCalibration(reference, "Trypsin", 0))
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

    START_SECTION([EXTRA] model_parameters:pep_prior_from_data)
        {
          // 8 target PSMs with PEPs 0.4 and 7 x 0.2 (the decoy PSM does not count): pep_prior = 1 - (0.6 + 7 * 0.8) / 8
          auto run = [](bool from_data, double pep_prior, vector<ProteinIdentification>& prots, double cutoff = 0.001)
          {
            PeptideIdentificationList peps;
            IdXMLFile().load(OPENMS_GET_TEST_DATA_PATH("BayesianProteinInference_test.idXML"), prots, peps);
            BayesianProteinInferenceAlgorithm bpia;
            Param p = bpia.getParameters();
            p.setValue("model_parameters:pep_emission", 0.9);
            p.setValue("model_parameters:prot_prior", 0.3);
            p.setValue("model_parameters:pep_spurious_emission", 0.1);
            p.setValue("model_parameters:pep_prior", pep_prior);
            p.setValue("model_parameters:pep_prior_from_data", from_data ? "true" : "false");
            p.setValue("psm_probability_cutoff", cutoff);
            bpia.setParameters(p);
            bpia.inferPosteriorProbabilities(prots, peps, false);
            return double(bpia.getParameters().getValue("model_parameters:pep_prior"));
          };
          vector<ProteinIdentification> estimated, given;
          TEST_REAL_SIMILAR(run(true, 0.3, estimated), 0.225)
          // the same as giving the estimate
          TEST_REAL_SIMILAR(run(false, 0.225, given), 0.225)
          TEST_EQUAL(estimated[0].getHits().size(), given[0].getHits().size())
          for (Size i = 0; i < given[0].getHits().size(); ++i)
          {
            TEST_REAL_SIMILAR(estimated[0].getHits()[i].getScore(), given[0].getHits()[i].getScore())
          }
          // estimated on the input PSMs, the population of the PEPs: the PSM with PEP 0.4, which the cutoff removes from
          // the inference, still counts
          vector<ProteinIdentification> cut;
          TEST_REAL_SIMILAR(run(true, 0.3, cut, 0.61), 0.225)
          // off by default
          TEST_EQUAL(BayesianProteinInferenceAlgorithm().getParameters().getValue("model_parameters:pep_prior_from_data").toString(), "false")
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

    START_SECTION([EXTRA] inferPosteriorProbabilities(ConsensusMap&) estimates pep_prior and reads precursor intensities as on peptide identifications)
    {
      // The calibration of the setIntensityCalibration test (P1 scaled by 4/3, P2 by 1, P3 and P4 by 2/3), plus a decoy
      // PSM, which pep_prior_from_data skips: pep_prior = 1 - (3 * 0.9 + 0.4) / 4 (with the decoy: 1 - 4.05 / 5)
      using Theoretical = std::unordered_map<std::string, BayesianProteinInferenceAlgorithm::TheoreticalPeptides>;
      const Theoretical theoretical {
        {"R1", {{"AAAK", 0.5}, {"CCCK", 0.5}, {"DDDK", 0.5}, {"EEEK", 0.5}}},
        {"R2", {{"FFFK", 0.5}, {"GGGK", 0.5}, {"HHHK", 0.5}, {"MMMK", 0.5}}},
        {"P1", {{"NNNK", 0.5}, {"PPPK", 0.5}, {"QQQK", 0.5}}},
        {"P2", {{"SSSK", 0.5}, {"TTTK", 0.5}, {"VVVK", 0.5}}},
        {"P3", {{"WWWK", 0.5}, {"YYYK", 0.5}, {"AACK", 0.5}}},
        {"P4", {{"LLLK", 0.5}, {"CCAK", 0.5}, {"DDAK", 0.5}}}
      };
      const std::vector<std::vector<std::pair<std::string, double>>> reference {{
        {"AAAK", 1e8}, {"CCCK", 1e8}, {"DDDK", 1e8}, {"EEEK", 1e8}, {"FFFKGGGK", 1e6}}};
      // accession, sequence, posterior probability, precursor intensity, decoy
      const std::vector<std::tuple<std::string, std::string, double, double, bool>> psms {
        {"P1", "NNNK", 0.9, 1e8, false}, {"P2", "SSSK", 0.9, 1e7, false}, {"P3", "WWWK", 0.9, 0.0, false},
        {"P4", "LLLK", 0.4, 1e8, false}, {"DECOY_P5", "KNNNR", 0.95, 1e8, true}};
      std::vector<ProteinIdentification> prots(1);
      prots[0].setIdentifier("run");
      PeptideIdentificationList peps;
      for (const auto& [accession, sequence, probability, intensity, decoy] : psms)
      {
        ProteinHit ph;
        ph.setAccession(accession);
        ph.setTargetDecoyType(decoy ? ProteinHit::TargetDecoyType::DECOY : ProteinHit::TargetDecoyType::TARGET);
        prots[0].insertHit(ph);
        PeptideHit hit;
        hit.setSequence(AASequence::fromString(sequence));
        hit.setCharge(2);
        hit.setScore(1.0 - probability);
        hit.setTargetDecoyType(decoy ? PeptideHit::TargetDecoyType::DECOY : PeptideHit::TargetDecoyType::TARGET);
        hit.addPeptideEvidence(PeptideEvidence(accession));
        PeptideIdentification pep_id;
        pep_id.setIdentifier("run");
        // (the inference on a consensus map needs posterior error probabilities)
        pep_id.setScoreType("Posterior Error Probability");
        pep_id.setHigherScoreBetter(false);
        pep_id.insertHit(hit);
        if (intensity > 0.0) pep_id.setMetaValue(BayesianProteinInferenceAlgorithm::PRECURSOR_INTENSITY, intensity);
        peps.push_back(pep_id);
      }
      const auto setUp = [&](BayesianProteinInferenceAlgorithm& bpia, bool calibrate)
      {
        Param p = bpia.getParameters();
        p.setValue("model_parameters:pep_emission", 0.6);
        p.setValue("model_parameters:pep_spurious_emission", 0.01);
        p.setValue("model_parameters:prot_prior", 0.5);
        p.setValue("model_parameters:pep_prior", 0.3);
        p.setValue("model_parameters:pep_prior_from_data", "true");
        p.setValue("psm_probability_cutoff", 0.1);
        bpia.setParameters(p);
        bpia.setTheoreticalPeptides(theoretical);
        if (calibrate) bpia.setIntensityCalibration(reference, "Trypsin", 2);
      };
      // the same identifications in a consensus map, each in a feature
      const auto native = [&](bool calibrate, double& pep_prior)
      {
        ConsensusMap map;
        IdentificationDataConverter::importIDs(map.getIdentificationData(), prots, peps);
        UInt64 unique_id = 1;
        for (const auto& run : map.getIdentificationData().getRuns())
          for (const auto& source : run.getSources())
            for (const auto& query : source.identifications)
              for (const auto& match : query.getMatches())
              {
                ConsensusFeature feature;
                feature.setUniqueId(unique_id++);
                feature.addIDMatch(ID::MatchReference {run.getUuid(), match.getId()});
                map.push_back(feature);
              }
        BayesianProteinInferenceAlgorithm bpia;
        setUp(bpia, calibrate);
        bpia.inferPosteriorProbabilities(map, false);
        pep_prior = double(bpia.getParameters().getValue("model_parameters:pep_prior"));
        return proteinScores(map);
      };

      std::vector<ProteinIdentification> ref_prots = prots;
      PeptideIdentificationList ref_peps = peps;
      BayesianProteinInferenceAlgorithm ref;
      setUp(ref, true);
      ref.inferPosteriorProbabilities(ref_prots, ref_peps, false);
      TEST_REAL_SIMILAR(double(ref.getParameters().getValue("model_parameters:pep_prior")), 0.225)

      double pep_prior = 0.0, unscaled_pep_prior = 0.0;
      const auto calibrated = native(true, pep_prior);
      const auto unscaled = native(false, unscaled_pep_prior);
      TEST_REAL_SIMILAR(pep_prior, 0.225)
      TEST_REAL_SIMILAR(unscaled_pep_prior, 0.225)
      TEST_EQUAL(calibrated.size(), ref_prots[0].getHits().size())
      for (const auto& hit : ref_prots[0].getHits())
      {
        TEST_REAL_SIMILAR(calibrated.at(hit.getAccession()), hit.getScore())
      }
      // the intensities matter (see the setIntensityCalibration test)
      TEST_EQUAL(calibrated.at("P1") < unscaled.at("P1"), true)
      TEST_EQUAL(calibrated.at("P3") > unscaled.at("P3"), true)
    }
    END_SECTION

END_TEST
