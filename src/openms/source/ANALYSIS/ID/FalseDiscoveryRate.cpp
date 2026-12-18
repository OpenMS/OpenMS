// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Andreas Bertsch, Chris Bielow $
// --------------------------------------------------------------------------

#include <boost/foreach.hpp> // must be first, otherwise Q_FOREACH macro will wreak havoc
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <boost/regex.hpp>

#include <OpenMS/ANALYSIS/ID/FalseDiscoveryRate.h>
#include <OpenMS/ANALYSIS/ID/IDScoreGetterSetter.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/PROCESSING/ID/IDFilter.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/METADATA/ID/IdentificationDataAdapter.h>

#include <algorithm>
#include <climits>
#include <optional>

// #define FALSE_DISCOVERY_RATE_DEBUG
// #undef  FALSE_DISCOVERY_RATE_DEBUG

using namespace std;

namespace OpenMS
{
  namespace
  {
    /// The FDR (or q-value) that calculateFDRBasic_() recorded in @p score_to_fdr for the hits with @p score.
    /// It records one value for the scores within 1e-12 of each other, under the best of them (the first in rank
    /// order): the highest if @p higher_score_better, else the lowest. So a score that is not a key belongs to the
    /// nearest key that is better. Looked up the other way round, such a score got the value of the next worse
    /// group, or none (the end of the map) if its group is the worst one.
    double fdrOfScore(const std::map<double, double>& score_to_fdr, double score, bool higher_score_better)
    {
      if (score_to_fdr.empty()) { return 1.0; }
      if (higher_score_better)
      {
        auto it = score_to_fdr.lower_bound(score); // the lowest key that is not below the score
        if (it == score_to_fdr.end()) { --it; }
        return it->second;
      }
      auto it = score_to_fdr.upper_bound(score); // the highest key that is not above the score
      if (it != score_to_fdr.begin()) { --it; }
      return it->second;
    }

    using ID = IdentificationData;

    /// The identifications that a map-level FDR is calculated from: those the features of @p cmap link (with their
    /// linked matches), and the unassigned ones if @p include_unassigned
    std::vector<ID::QueryMatches> fdrScope(const ConsensusMap& cmap, bool include_unassigned)
    {
      std::vector<ID::QueryMatches> scope;
      for (const auto& feature : cmap)
      {
        auto linked = feature.getLinkedIdentifications(cmap.getIdentificationData());
        scope.insert(scope.end(), std::make_move_iterator(linked.begin()), std::make_move_iterator(linked.end()));
      }
      if (include_unassigned)
      {
        auto unassigned = cmap.getUnassignedIdentifications();
        scope.insert(scope.end(), std::make_move_iterator(unassigned.begin()), std::make_move_iterator(unassigned.end()));
      }
      return scope;
    }

    /// Whether a match counts as target (target, or target and decoy), as the legacy "target_decoy" meta value is read
    bool isTarget(const ID::Match& match)
    {
      if (match.target_decoy == ID::TargetDecoy::UNKNOWN)
        throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                            "Target/decoy annotation does not exist for all PSMs! Reindex the idXML file with 'PeptideIndexer'");
      return match.target_decoy != ID::TargetDecoy::DECOY;
    }

    /// The value of the primary score of a match
    double primaryValue(const ID::Run& run, const ID::Match& match)
    {
      return *run.bindScore(*run.getPrimaryScore())(match);
    }

    /// The legacy FDR score definition: lower is better
    ID::ScoreDefinition fdrDefinition(const std::string& name)
    {
      ID::ScoreDefinition definition;
      definition.name = name;
      definition.higher_better = false;
      return definition;
    }

    /// Scores and target/decoy labels of the best match (or all matches) of each identification in @p scope
    ScoreToTgtDecLabelPairs scopeScores(const std::vector<ID::QueryMatches>& scope, bool all_hits,
                                        const std::function<bool(const ID::QueryMatches&)>& selected)
    {
      ScoreToTgtDecLabelPairs scores_labels;
      for (const auto& entry : scope)
      {
        if (! selected(entry)) continue;
        if (all_hits)
        {
          for (const auto* match : entry.matches)
            scores_labels.emplace_back(primaryValue(*entry.run, *match), isTarget(*match));
        }
        else if (const auto* best = entry.getBestMatch())
        {
          scores_labels.emplace_back(primaryValue(*entry.run, *best), isTarget(*best));
        }
      }
      return scores_labels;
    }

    /// FDRs (score -> FDR) of one charge each
    using FDRsByCharge = std::map<int, std::map<double, double>>;

    /// The FDRs of the PSMs of @p ids of run @p identifier (empty: all runs) and charge @p charge (0: all charges),
    /// optionally only of the best PSM per peptide, calculated by @p calculate_fdrs (calculateFDRBasic_). Empty if no
    /// PSM is selected. Only the best hit of an identification is a PSM, unless @p use_all_hits.
    template<typename CalculateFDRs>
    std::map<double, double> calculatePSMFDRs(const PeptideIdentificationList& ids, bool use_all_hits, int charge,
                                              const std::string& identifier, bool only_best_per_pep, CalculateFDRs&& calculate_fdrs)
    {
      auto in_run = [&identifier](const PeptideIdentification& id) { return identifier.empty() || identifier == id.getIdentifier(); };
      auto selected = [charge, only_best_per_pep](const PeptideHit& hit)
      {
        return (charge == 0 || charge == hit.getCharge()) &&
               (!only_best_per_pep || (hit.metaValueExists("best_per_peptide") && int(hit.getMetaValue("best_per_peptide")) == 1));
      };
      ScoreToTgtDecLabelPairs scores_labels;
      IDScoreGetterSetter::getScores_(scores_labels, ids, in_run, use_all_hits, selected);
      std::map<double, double> score_to_fdr;
      if (!scores_labels.empty()) { calculate_fdrs(score_to_fdr, scores_labels); }
      return score_to_fdr;
    }

    /// Converts the search scores of the hits of @p id into FDRs (q-values) @p score_type, each with the FDRs of its
    /// charge in @p fdrs_by_charge (looked up with the search score orientation @p higher_score_better), and keeps them
    /// as meta value "<search score type>_score". A hit of a charge without FDRs (none of its PSMs was scored, or the
    /// charge was not part of the calculation) gets the FDR 1: it passes no FDR cutoff. Decoys are removed unless
    /// @p keep_decoys. An identification without any hit of a charge with FDRs is left unchanged; returns whether @p id
    /// was converted.
    bool convertHitsByCharge(PeptideIdentification& id, const FDRsByCharge& fdrs_by_charge, bool higher_score_better,
                             const std::string& score_type, bool keep_decoys)
    {
      auto fdrs_of = [&fdrs_by_charge](const PeptideHit& hit) -> const std::map<double, double>*
      {
        auto it = fdrs_by_charge.find(hit.getCharge());
        return (it == fdrs_by_charge.end() || it->second.empty()) ? nullptr : &it->second;
      };
      std::vector<PeptideHit>& hits = id.getHits();
      if (std::none_of(hits.begin(), hits.end(), [&fdrs_of](const PeptideHit& hit) { return fdrs_of(hit) != nullptr; }))
      {
        return false;
      }
      const std::string old_score_type = id.getScoreType() + "_score";
      std::vector<PeptideHit> new_hits;
      new_hits.reserve(hits.size());
      for (PeptideHit& hit : hits)
      {
        // (the strict conversion throws on a missing annotation, as in IDScoreGetterSetter)
        if (!keep_decoys && static_cast<std::string>(hit.getMetaValue("target_decoy"))[0] != 't') continue;
        const std::map<double, double>* fdrs = fdrs_of(hit);
        hit.setMetaValue(old_score_type, hit.getScore());
        hit.setScore(fdrs ? fdrOfScore(*fdrs, hit.getScore(), higher_score_better) : 1.0);
        new_hits.push_back(std::move(hit));
      }
      hits.swap(new_hits);
      id.setScoreType(score_type);
      id.setHigherScoreBetter(false);
      return true;
    }
  } // namespace

  FalseDiscoveryRate::FalseDiscoveryRate() :
    DefaultParamHandler("FalseDiscoveryRate")
  {
    defaults_.setValue("no_qvalues", "false", "If 'true' strict FDRs will be calculated instead of q-values (the default)");
    defaults_.setValidStrings("no_qvalues", {"true","false"});
    defaults_.setValue("use_all_hits", "false", "If 'true' not only the first hit, but all are used (peptides only)");
    defaults_.setValidStrings("use_all_hits", {"true","false"});
    defaults_.setValue("split_charge_variants", "false", "If 'true' charge variants are treated separately (for peptides of combined target/decoy searches only).");
    defaults_.setValidStrings("split_charge_variants", {"true","false"});
    defaults_.setValue("treat_runs_separately", "false", "If 'true' different search runs are treated separately (for peptides of combined target/decoy searches only).");
    defaults_.setValidStrings("treat_runs_separately", {"true","false"});
    defaults_.setValue("add_decoy_peptides", "false", "If 'true' decoy peptides will be written to output file, too. The q-value is set to the closest target score.");
    defaults_.setValidStrings("add_decoy_peptides", {"true","false"});
    defaults_.setValue("add_decoy_proteins", "false", "If 'true' decoy proteins will be written to output file, too. The q-value is set to the closest target score.");
    defaults_.setValidStrings("add_decoy_proteins", {"true","false"});
    defaults_.setValue("conservative", "true", "If 'true' (D+1)/T instead of (D+1)/(T+D) is used as a formula.");
    defaults_.setValidStrings("conservative", {"true","false"});
    //defaults_.setValue("subprotein_level", "PSM", "Choose PSM or peptide or PSM+peptide");
    //defaults_.setValidStrings("subprotein_level", {"PSM","peptide","PSM+peptide"});
    defaultsToParam_();
  }

  bool isFirstBetterScore(double first, double second, bool isHigherBetter)
  {
    if (isHigherBetter) return first > second; else return first < second;
  }

  void FalseDiscoveryRate::apply(PeptideIdentificationList& ids, bool annotate_peptide_fdr) const
  {
    bool q_value = !param_.getValue("no_qvalues").toBool();
    bool use_all_hits = param_.getValue("use_all_hits").toBool();
    bool treat_runs_separately = param_.getValue("treat_runs_separately").toBool();
    bool split_charge_variants = param_.getValue("split_charge_variants").toBool();
    bool add_decoy_peptides = param_.getValue("add_decoy_peptides").toBool();

    if (ids.empty())
    {
      OPENMS_LOG_WARN << "No peptide identifications given to FalseDiscoveryRate! No calculation performed.\n";
      return;
    }

    bool higher_score_better = ids.begin()->isHigherScoreBetter();

    // first search for all identifiers and charge variants
    set<std::string> identifiers;
    set<SignedSize> charge_variants;
    for (auto it = ids.begin(); it != ids.end(); ++it)
    {
      identifiers.insert(it->getIdentifier());
      it->sort();

      if (!use_all_hits && it->getHits().size() > 1)
      {
        it->getHits().resize(1);
      }

      for (auto pit = it->getHits().begin(); pit != it->getHits().end(); ++pit)
      {
        charge_variants.insert(pit->getCharge());
      }
    }

#ifdef FALSE_DISCOVERY_RATE_DEBUG
    cerr << "#id-runs: " << identifiers.size() << " ";
    for (auto it = identifiers.begin(); it != identifiers.end(); ++it)
    {
      cerr << "," << *it;
    }
    cerr << endl;


    cerr << "#of charge states: " << charge_variants.size() << " ";
    for (auto it = charge_variants.begin(); it != charge_variants.end(); ++it)
    {
      cerr << "," << *it;
    }
    cerr << endl;
#endif

    for (auto zit = charge_variants.begin(); zit != charge_variants.end(); ++zit)
    {
#ifdef FALSE_DISCOVERY_RATE_DEBUG
      cerr << "Charge variant=" << *zit << endl;
#endif

      // for all identifiers
      for (auto iit = identifiers.begin(); iit != identifiers.end(); ++iit)
      {
        if (!treat_runs_separately && iit != identifiers.begin())
        {
          continue; //only take the first run
        }

#ifdef FALSE_DISCOVERY_RATE_DEBUG
        cerr << "Id-run: " << *iit << endl;
#endif
        // get the scores of all peptide hits
        vector<double> target_scores, decoy_scores;
        map<std::string, double> peptide_to_best_decoy_score, peptide_to_best_target_score;
        for (auto it = ids.begin(); it != ids.end(); ++it)
        {
          // if runs should be treated separately, the identifiers must be the same
          if (treat_runs_separately && it->getIdentifier() != *iit)
          {
            continue;
          }

          for (Size i = 0; i < it->getHits().size(); ++i)
          {
            if (split_charge_variants && it->getHits()[i].getCharge() != *zit)
            {
              continue;
            }

            auto target_decoy_type = it->getHits()[i].getTargetDecoyType();
            
            if (target_decoy_type == PeptideHit::TargetDecoyType::UNKNOWN)
            {
              OPENMS_LOG_FATAL_ERROR << "Meta value 'target_decoy' does not exists, reindex the idXML file with 'PeptideIndexer' first (run-id='" << it->getIdentifier() << ", rank=" << i + 1 << " of " << it->getHits().size() << ")!" << endl;
              throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Meta value 'target_decoy' does not exist!");
            }

            const std::string peptide_sequence = it->getHits()[i].getSequence().toUnmodifiedString();
            const double score = it->getHits()[i].getScore();

            if (target_decoy_type == PeptideHit::TargetDecoyType::TARGET || target_decoy_type == PeptideHit::TargetDecoyType::TARGET_DECOY)
            {
              target_scores.push_back(score);

              if (annotate_peptide_fdr)
              {
                // store best score for peptide (unmodified sequence)
                auto [entry_it, success] = peptide_to_best_target_score.emplace(peptide_sequence, score); // try to construct in place (performance)

                if (!success && // emplace failed because key was already present -> replace if current score is better?
                    isFirstBetterScore(score, entry_it->second, higher_score_better))
                {
                  entry_it->second = score;
                }
              }
            }
            else
            {
              if (target_decoy_type == PeptideHit::TargetDecoyType::DECOY)
              {
                decoy_scores.push_back(score);

                if (annotate_peptide_fdr)
                {
                  auto [entry_it, success] = peptide_to_best_decoy_score.emplace(peptide_sequence, score); // try to construct in place (performance)

                  if (!success && // emplace failed because key was already present -> replace if current score is better?
                      isFirstBetterScore(score, entry_it->second, higher_score_better)) 
                  {
                    entry_it->second = score;
                  }
                }
              }
              // Note: All other cases (UNKNOWN) are handled at the beginning of the loop
            }
          }
        }

#ifdef FALSE_DISCOVERY_RATE_DEBUG
        cerr << "#target-scores=" << target_scores.size() << ", #decoy-scores=" << decoy_scores.size() << endl;
#endif

        // check decoy scores
        if (decoy_scores.empty())
        {
          std::string error_string = "FalseDiscoveryRate: #decoy sequences is zero! Setting all target sequences to q-value/FDR 0! ";
          if (split_charge_variants || treat_runs_separately)
          {
            error_string += "(";
            if (split_charge_variants)
            {
              error_string += "charge_variant=" + StringUtils::toStr(*zit) + " ";
            }
            if (treat_runs_separately)
            {
              error_string += "run-id=" + *iit;
            }
            error_string += ")";
          }
          OPENMS_LOG_ERROR << error_string << '\n';
        }

        // check target scores
        if (target_scores.empty())
        {
          std::string error_string = "FalseDiscoveryRate: #target sequences is zero! Ignoring. ";
          if (split_charge_variants || treat_runs_separately)
          {
            error_string += "(";
            if (split_charge_variants)
            {
              error_string += "charge_variant=" + StringUtils::toStr(*zit) + " ";
            }
            if (treat_runs_separately)
            {
              error_string += "run-id=" + *iit;
            }
            error_string += ")";
          }
          OPENMS_LOG_ERROR << error_string << '\n';
        }

        if (target_scores.empty() || decoy_scores.empty())
        {
          // now remove the relevant entries, or put 'pseudo-scores' in
          for (auto it = ids.begin(); it != ids.end(); ++it)
          {
            // if runs should be treated separately, the identifiers must be the same
            if (treat_runs_separately && it->getIdentifier() != *iit)
            {
              continue;
            }

            vector<PeptideHit> hits(it->getHits()), new_hits;
            for (Size i = 0; i < hits.size(); ++i)
            {
              if (split_charge_variants && hits[i].getCharge() != *zit)
              {
                new_hits.push_back(hits[i]);
                continue;
              }

              auto target_decoy_type = hits[i].getTargetDecoyType();
              
              if (target_decoy_type == PeptideHit::TargetDecoyType::UNKNOWN)
              {
                OPENMS_LOG_FATAL_ERROR << "Meta value 'target_decoy' does not exists, reindex the idXML file with 'PeptideIndexer' (run-id='" << it->getIdentifier() << ", rank=" << i + 1 << " of " << hits.size() << ")!" << endl;
                throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Meta value 'target_decoy' does not exist!");
              }

              bool is_decoy = hits[i].isDecoy();
              if (!is_decoy)
              {
                // if it is a target hit, there are no decoys, fdr/q-value should be zero then
                new_hits.push_back(hits[i]);
                std::string score_type = it->getScoreType() + "_score";
                new_hits.back().setMetaValue(score_type, new_hits.back().getScore());
                new_hits.back().setScore(0);
              }
              // Note: decoy hits are skipped (not added to new_hits)
            }
            it->setHits(new_hits);
          }
          continue;
        }

        // calculate fdr for the forward scores
        map<double, double> score_to_fdr;
        calculateFDRs_(score_to_fdr, target_scores, decoy_scores, q_value, higher_score_better);

        // calculate peptide FDR
        if (annotate_peptide_fdr)
        {
          vector<double> decoy_peptide_scores, target_peptide_scores;
          for (const auto& ps : peptide_to_best_decoy_score)
          {
            decoy_peptide_scores.push_back(ps.second);
          }
          for (const auto& ps : peptide_to_best_target_score)
          {
            target_peptide_scores.push_back(ps.second);
          }      
          map<double, double> score_to_peptide_fdr;
          calculateFDRs_(score_to_peptide_fdr, target_peptide_scores, decoy_peptide_scores, q_value, higher_score_better);
          // overwrite best peptide score with peptide q-value
          for (auto& ps : peptide_to_best_decoy_score)
          {
            ps.second = score_to_peptide_fdr[ps.second];
          }
          for (auto& ps : peptide_to_best_target_score)
          {
            ps.second = score_to_peptide_fdr[ps.second];
          }
        }

        // annotate fdr
        for (auto it = ids.begin(); it != ids.end(); ++it)
        {
          // if runs should be treated separately, the identifiers must be the same
          if (treat_runs_separately && it->getIdentifier() != *iit)
          {
            continue;
          }

          std::string score_type = it->getScoreType() + "_score";
          vector<PeptideHit> hits;
          for (vector<PeptideHit>::const_iterator pit = it->getHits().begin(); pit != it->getHits().end(); ++pit)
          {
            PeptideHit hit = *pit;

            if (split_charge_variants && pit->getCharge() != *zit)
            {
              hits.push_back(*pit);
              continue;
            }
            if (hit.metaValueExists("target_decoy"))
            {
              bool is_decoy = hit.isDecoy();
              if (is_decoy && !add_decoy_peptides)
              {
                continue;
              }

              if (annotate_peptide_fdr)
              {
                const std::string peptide_sequence = hit.getSequence().toUnmodifiedString();
                double peptide_fdr;
                if (is_decoy)
                {
                  peptide_fdr = peptide_to_best_decoy_score[peptide_sequence];
                }
                else
                {
                  peptide_fdr = peptide_to_best_target_score[peptide_sequence];
                }
                if (q_value)
                {
                  hit.setMetaValue(Constants::UserParam::PEPTIDE_Q_VALUE, peptide_fdr);
                }
                else
                {
                  hit.setMetaValue("peptide FDR", peptide_fdr);
                }
              }              
            }
            hit.setMetaValue(score_type, pit->getScore());
            hit.setScore(score_to_fdr[pit->getScore()]);
            hits.push_back(hit);
          }
          it->getHits().swap(hits);
        }
      }
      if (!split_charge_variants)
      {
        break;
      }
    }

    // higher-score-better can be set now, calculations are finished
    for (PeptideIdentificationList::iterator it = ids.begin(); it != ids.end(); ++it)
    {
      if (q_value)
      {
        if (it->getScoreType() != "q-value")
        {
          it->setScoreType("q-value");
        }
      }
      else
      {
        if (it->getScoreType() != "FDR")
        {
          it->setScoreType("FDR");
        }
      }
      it->setHigherScoreBetter(false);
      it->sort();
    }

    return;
  }

  void FalseDiscoveryRate::apply(PeptideIdentificationList& fwd_ids, PeptideIdentificationList& rev_ids) const
  {
    if (fwd_ids.empty() || rev_ids.empty())
    {
      return;
    }
    vector<double> target_scores, decoy_scores;
    // get the scores of all peptide hits
    for (PeptideIdentificationList::const_iterator it = fwd_ids.begin(); it != fwd_ids.end(); ++it)
    {
      for (vector<PeptideHit>::const_iterator pit = it->getHits().begin(); pit != it->getHits().end(); ++pit)
      {
        target_scores.push_back(pit->getScore());
      }
    }

    for (PeptideIdentificationList::const_iterator it = rev_ids.begin(); it != rev_ids.end(); ++it)
    {
      for (vector<PeptideHit>::const_iterator pit = it->getHits().begin(); pit != it->getHits().end(); ++pit)
      {
        decoy_scores.push_back(pit->getScore());
      }
    }

    bool q_value = !param_.getValue("no_qvalues").toBool();
    bool higher_score_better = fwd_ids.begin()->isHigherScoreBetter();
    bool add_decoy_peptides = param_.getValue("add_decoy_peptides").toBool();
    // calculate fdr for the forward scores
    map<double, double> score_to_fdr;
    calculateFDRs_(score_to_fdr, target_scores, decoy_scores, q_value, higher_score_better);

    // annotate fdr
    std::string score_type = fwd_ids.begin()->getScoreType() + "_score";
    for (PeptideIdentificationList::iterator it = fwd_ids.begin(); it != fwd_ids.end(); ++it)
    {
      if (q_value)
      {
        it->setScoreType("q-value");
      }
      else
      {
        it->setScoreType("FDR");
      }

      it->setHigherScoreBetter(false);
      vector<PeptideHit> hits = it->getHits();
      for (vector<PeptideHit>::iterator pit = hits.begin(); pit != hits.end(); ++pit)
      {
#ifdef FALSE_DISCOVERY_RATE_DEBUG
        cerr << pit->getScore() << " " << score_to_fdr[pit->getScore()] << endl;
#endif
        pit->setMetaValue(score_type, pit->getScore());
        pit->setScore(score_to_fdr[pit->getScore()]);
      }
      it->setHits(hits);
    }
    //write as well decoy peptides
    if (add_decoy_peptides)
    {
      score_type = rev_ids.begin()->getScoreType() + "_score";
      for (PeptideIdentificationList::iterator it = rev_ids.begin(); it != rev_ids.end(); ++it)
      {
        if (q_value)
        {
          it->setScoreType("q-value");
        }
        else
        {
          it->setScoreType("FDR");
        }

        it->setHigherScoreBetter(false);
        vector<PeptideHit> hits = it->getHits();
        for (vector<PeptideHit>::iterator pit = hits.begin(); pit != hits.end(); ++pit)
        {
#ifdef FALSE_DISCOVERY_RATE_DEBUG
          cerr << pit->getScore() << " " << score_to_fdr[pit->getScore()] << endl;
#endif
          pit->setMetaValue(score_type, pit->getScore());
          pit->setScore(score_to_fdr[pit->getScore()]);
        }
        it->setHits(hits);
      }
    }

    return;
  }

  void FalseDiscoveryRate::apply(vector<ProteinIdentification>& ids) const
  {
    if (ids.empty())
    {
      OPENMS_LOG_WARN << "No protein identifications given to FalseDiscoveryRate! No calculation performed.\n";
      return;
    }

    bool q_value = !param_.getValue("no_qvalues").toBool();
    bool higher_score_better = ids.begin()->isHigherScoreBetter();
    bool add_decoy_proteins = param_.getValue("add_decoy_proteins").toBool();

    vector<double> target_scores, decoy_scores;
    for (auto it = ids.begin(); it != ids.end(); ++it)
    {
      for (auto pit = it->getHits().begin(); pit != it->getHits().end(); ++pit)
      {
        if (pit->getTargetDecoyType() == ProteinHit::TargetDecoyType::UNKNOWN)
        {
          OPENMS_LOG_FATAL_ERROR << "Meta value 'target_decoy' does not exist, reindex the idXML file with 'PeptideIndexer' first (run-id='" 
            << it->getIdentifier() << ")!" << endl;
          throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Meta value 'target_decoy' does not exist!");
        }

        if (pit->isDecoy())
        {
          decoy_scores.push_back(pit->getScore());
        }
        else
        {
          target_scores.push_back(pit->getScore());
        }
      }
    }


    // calculate fdr for the forward scores
    map<double, double> score_to_fdr;
    calculateFDRs_(score_to_fdr, target_scores, decoy_scores, q_value, higher_score_better);

    // annotate fdr
    std::string score_type = ids.begin()->getScoreType() + "_score";
    for (auto it = ids.begin(); it != ids.end(); ++it)
    {
      if (q_value)
      {
        it->setScoreType("q-value");
      }
      else
      {
        it->setScoreType("FDR");
      }
      it->setHigherScoreBetter(false);
      const vector<ProteinHit>& old_hits = it->getHits();
      vector<ProteinHit> new_hits;
      new_hits.reserve(old_hits.size());
      for (auto hit : old_hits) // NOTE: performs copy
      {
        // Add decoy proteins only if add_decoy_proteins is set
        if (add_decoy_proteins || !hit.isDecoy())
        {
          hit.setMetaValue(score_type, hit.getScore());
          hit.setScore(score_to_fdr[hit.getScore()]);
          new_hits.push_back(std::move(hit));
        }
      }
      it->setHits(std::move(new_hits));
    }
  }

  void FalseDiscoveryRate::apply(vector<ProteinIdentification>& fwd_ids, vector<ProteinIdentification>& rev_ids) const
  {
    if (fwd_ids.empty() || rev_ids.empty())
    {
      return;
    }
    vector<double> target_scores, decoy_scores;
    // get the scores of all peptide hits
    for (vector<ProteinIdentification>::const_iterator it = fwd_ids.begin(); it != fwd_ids.end(); ++it)
    {
      for (vector<ProteinHit>::const_iterator pit = it->getHits().begin(); pit != it->getHits().end(); ++pit)
      {
        target_scores.push_back(pit->getScore());
      }
    }
    for (vector<ProteinIdentification>::const_iterator it = rev_ids.begin(); it != rev_ids.end(); ++it)
    {
      for (vector<ProteinHit>::const_iterator pit = it->getHits().begin(); pit != it->getHits().end(); ++pit)
      {
        decoy_scores.push_back(pit->getScore());
      }
    }

    bool q_value = !param_.getValue("no_qvalues").toBool();
    bool higher_score_better = fwd_ids.begin()->isHigherScoreBetter();
    // calculate fdr for the forward scores
    map<double, double> score_to_fdr;
    calculateFDRs_(score_to_fdr, target_scores, decoy_scores, q_value, higher_score_better);

    // annotate fdr
    std::string score_type = fwd_ids.begin()->getScoreType() + "_score";
    for (vector<ProteinIdentification>::iterator it = fwd_ids.begin(); it != fwd_ids.end(); ++it)
    {
      if (q_value)
      {
        it->setScoreType("q-value");
      }
      else
      {
        it->setScoreType("FDR");
      }
      it->setHigherScoreBetter(false);
      vector<ProteinHit> hits = it->getHits();
      for (vector<ProteinHit>::iterator pit = hits.begin(); pit != hits.end(); ++pit)
      {
        pit->setMetaValue(score_type, pit->getScore());
        pit->setScore(score_to_fdr[pit->getScore()]);
      }
      it->setHits(hits);
    }
  }

  IdentificationData::ScoreDefinition FalseDiscoveryRate::applyToObservationMatches(IdentificationData& data,
                                                                                    const IdentificationData::ScoreDefinition& score) const
  {
    using ID = IdentificationData;
    data.validate();
    const bool all_hits = param_.getValue("use_all_hits").toBool();
    const bool include_decoys = param_.getValue("add_decoy_peptides").toBool();
    const bool qvalues = ! param_.getValue("no_qvalues").toBool();
    std::vector<double> targets, decoys;
    std::map<std::pair<std::string, UInt64>, std::pair<double, bool>> values;
    for (const auto& run : data.getRuns())
    {
      if (run.getMoleculeKind() == ID::MoleculeKind::COMPOUND || run.getScoreDefinitions().empty()) continue;
      const auto column = run.findScore(score);
      const auto view = run.bindScore(column);
      const auto collect = [&](const ID::Match& match) {
        auto value = view(match);
        if (! value) return;
        if (match.target_decoy == ID::TargetDecoy::UNKNOWN)
          throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "FDR requires target/decoy annotations");
        const bool decoy = match.target_decoy == ID::TargetDecoy::DECOY;
        (decoy ? decoys : targets).push_back(*value);
        values.emplace(std::make_pair(run.getUuid(), match.getId().value), std::make_pair(*value, decoy));
      };
      for (const auto& source : run.getSources())
        for (const auto& query : source.identifications)
        {
          if (all_hits)
          {
            for (const auto& match : query.getMatches())
              collect(match);
          }
          // the match that best-match filtering (IDFilter::keepBestMatchPerObservation) keeps
          else if (const auto* best = run.getBestMatch(query, column))
            collect(*best);
        }
    }
    std::map<double, double> fdr;
    calculateFDRs_(fdr, targets, decoys, qvalues, score.higher_better);
    ID::ScoreDefinition definition;
    definition.name = qvalues ? "PSM-level q-value" : "PSM-level FDRScore";
    definition.accession = qvalues ? "MS:1002354" : "MS:1002355";
    definition.higher_better = false;
    ID replacement(data);
    for (const auto& current : replacement.getRuns())
    {
      auto& run = replacement.getRun(current.getIdentifier());
      if (run.getScoreDefinitions().empty()) continue;
      // The column of an earlier calculation is reused: every match gets its value of this one, or loses its old value.
      const auto column = run.addScore(definition);
      const bool primary = run.getPrimaryScore() == column;
      for (const auto& source : run.getSources())
        for (const auto& query : source.identifications)
          for (const auto& match : query.getMatches())
          {
            auto found = values.find({run.getUuid(), match.getId().value});
            std::optional<double> value;
            if (found != values.end() && (include_decoys || ! found->second.second)) value = fdr.at(found->second.first);
            if (! value && primary)
              throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                               "The FDR score '" + definition.name + "' is the primary score of run '" + run.getIdentifier()
                                                 + "', but this calculation gives no value to some of its matches (e.g. decoys or matches other "
                                                   "than the best of a spectrum), and a primary score cannot be removed. Select another "
                                                   "primary score first.");
            run.setScore(match.getId(), column, value);
          }
    }
    replacement.validate();
    data.swap(replacement);
    return definition;
  }

  void FalseDiscoveryRate::calculateFDRs_(map<double, double>& score_to_fdr, vector<double>& target_scores, vector<double>& decoy_scores, bool q_value, bool higher_score_better) const
  {
    Size number_of_target_scores = target_scores.size();
    // sort the scores
    if (higher_score_better && !q_value)
    {
      sort(target_scores.rbegin(), target_scores.rend());
      sort(decoy_scores.rbegin(), decoy_scores.rend());
    }
    else if (!higher_score_better && !q_value)
    {
      sort(target_scores.begin(), target_scores.end());
      sort(decoy_scores.begin(), decoy_scores.end());
    }
    else if (higher_score_better)
    {
      sort(target_scores.begin(), target_scores.end());
      sort(decoy_scores.rbegin(), decoy_scores.rend());
    }
    else
    {
      sort(target_scores.rbegin(), target_scores.rend());
      sort(decoy_scores.begin(), decoy_scores.end());
    }

    Size j = 0;

    if (q_value)
    {
      double minimal_fdr = 1.;
      for (Size i = 0; i != target_scores.size(); ++i)
      {
        if (decoy_scores.empty())
        {
          // set FDR to 0 (done below automatically)
        }
        else if (i == 0 && j == 0)
        {
          while (j != decoy_scores.size()
                && ((target_scores[i] <= decoy_scores[j] && higher_score_better) ||
                    (target_scores[i] >= decoy_scores[j] && !higher_score_better)))
          {
            ++j;
          }
        }
        else
        {
          if (j == decoy_scores.size())
          {
            j--;
          }
          while (j != 0
                && ((target_scores[i] > decoy_scores[j] && higher_score_better) ||
                    (target_scores[i] < decoy_scores[j] && !higher_score_better)))
          {
            --j;
          }
          // Since j has to be equal to the number of fps above the threshold we add one
          if ((target_scores[i] <= decoy_scores[j] && higher_score_better)
             || (target_scores[i] >= decoy_scores[j] && !higher_score_better))
          {
            ++j;
          }
        }

#ifdef FALSE_DISCOVERY_RATE_DEBUG
        cerr << target_scores[i] << " " << decoy_scores[j] << " " << i << " " << j << " ";
#endif

        double fdr = 0.;

        if (minimal_fdr >= (double)j / (number_of_target_scores - i))
        {
          minimal_fdr = (double)j / (number_of_target_scores - i);
        }
        fdr = minimal_fdr;

#ifdef FALSE_DISCOVERY_RATE_DEBUG
        cerr << fdr << endl;
#endif
        score_to_fdr[target_scores[i]] = fdr;

      }
    }
    else
    {
      for (Size i = 0; i != target_scores.size(); ++i)
      {
        while (j != decoy_scores.size() &&
               ((target_scores[i] <= decoy_scores[j] && higher_score_better) ||
                (target_scores[i] >= decoy_scores[j] && !higher_score_better)))
        {
          ++j;
        }

#ifdef FALSE_DISCOVERY_RATE_DEBUG
        cerr << target_scores[i] << " " << decoy_scores[j] << " " << i << " " << j << " ";
#endif
        // D/T, with T = i + 1 targets and D = j decoys at least as good; an estimate above 1 is set to 1
        // (the q-values above are at most 1 anyway)
        const double fdr = std::min(1.0, (double)j / (double)(i + 1));

#ifdef FALSE_DISCOVERY_RATE_DEBUG
        cerr << fdr << endl;
#endif
        score_to_fdr[target_scores[i]] = fdr;
      }
    }

    // assign q-value of decoy_score to closest target_score
    // The search below needs the targets from the worst to the best score (as sorted for q-values). Without q-values
    // they are sorted from the best to the worst, so a decoy would get the FDR of the wrong target.
    if (!q_value)
    {
      std::reverse(target_scores.begin(), target_scores.end());
    }
    for (Size i = 0; i != decoy_scores.size(); ++i)
    {
      const double& ds = decoy_scores[i];

      // advance target index until score is better than decoy score
      size_t k{0};
      while (k != target_scores.size() &&
             ((target_scores[k] <= ds && higher_score_better) ||
              (target_scores[k] >= ds && !higher_score_better)))
      {
        ++k;
      }

      // corner cases
      if (k == 0)
      {
        if (!target_scores.empty())
        {
          score_to_fdr[ds] = score_to_fdr[target_scores[0]];
          continue;
        }
        else
        {
          score_to_fdr[ds] = 1.0;
          continue;
        }
      }

      if (k == target_scores.size()) { score_to_fdr[ds] = score_to_fdr[target_scores.back()]; continue; }

      if (fabs(target_scores[k] - ds) < fabs(target_scores[k - 1] - ds))
      {
        score_to_fdr[ds] = score_to_fdr[target_scores[k]];
      }
      else
      {
        score_to_fdr[ds] = score_to_fdr[target_scores[k - 1]];
      }
    }
  }

  //TODO does not support "by run" and/or "by charge"
  //TODO could be done for a percentage of FalsePos instead of a number
  //TODO can be templated for proteins
  double FalseDiscoveryRate::rocN(const PeptideIdentificationList& ids, Size fp_cutoff) const
  {
    bool higher_score_better(ids.begin()->isHigherScoreBetter());
    bool use_all_hits = param_.getValue("use_all_hits").toBool();

    ScoreToTgtDecLabelPairs scores_labels;
    IDScoreGetterSetter::getScores_(scores_labels, ids, use_all_hits);

    if (scores_labels.empty())
    {
      throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "No scores could be extracted!");
    }

    if (higher_score_better)
    { // decreasing
      std::sort(scores_labels.rbegin(), scores_labels.rend());
    }
    else
    { // increasing
      std::sort(scores_labels.begin(), scores_labels.end());
    }
    // if fp_cutoff is zero do the full AUC.
    return rocN(scores_labels, fp_cutoff == 0 ? scores_labels.size() : fp_cutoff);
  }

  double FalseDiscoveryRate::rocN(const PeptideIdentificationList& ids, Size fp_cutoff, const std::string& identifier) const
  {
    bool higher_score_better(ids.begin()->isHigherScoreBetter());
    bool use_all_hits = param_.getValue("use_all_hits").toBool();

    ScoreToTgtDecLabelPairs scores_labels;
    IDScoreGetterSetter::getScores_(scores_labels, ids, [&identifier](const PeptideIdentification& id){return identifier == id.getIdentifier();}, use_all_hits);

    if (scores_labels.empty())
    {
      throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "No scores could be extracted!");
    }

    if (higher_score_better)
    { // decreasing
      std::sort(scores_labels.rbegin(), scores_labels.rend());
    }
    else
    { // increasing
      std::sort(scores_labels.begin(), scores_labels.end());
    }
    // if fp_cutoff is zero do the full AUC.
    return rocN(scores_labels, fp_cutoff == 0 ? scores_labels.size() : fp_cutoff);
  }

  double FalseDiscoveryRate::rocN(const ConsensusMap& ids, Size fp_cutoff, bool include_unassigned_peptides) const
  {
    return rocN(ids, fp_cutoff, std::string(), include_unassigned_peptides);
  }

  double FalseDiscoveryRate::rocN(const ConsensusMap& ids, Size fp_cutoff, const std::string& identifier, bool include_unassigned_peptides) const
  {
    const ConsensusMap& map = ids;
    const auto primary = map.getIdentificationData().getPrimaryScoreDefinition();
    const bool higher_score_better = primary && primary->higher_better;
    bool use_all_hits = param_.getValue("use_all_hits").toBool();

    ScoreToTgtDecLabelPairs scores_labels = scopeScores(fdrScope(map, include_unassigned_peptides), use_all_hits, [&](const ID::QueryMatches& entry) {
      return identifier.empty() || IdentificationDataAdapter::legacyIdentifier(*entry.run) == identifier;
    });

    if (scores_labels.empty())
    {
      throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "No scores could be extracted!");
    }

    if (higher_score_better)
    { // decreasing
      std::sort(scores_labels.rbegin(), scores_labels.rend());
    }
    else
    { // increasing
      std::sort(scores_labels.begin(), scores_labels.end());
    }
    // if fp_cutoff is zero do the full AUC.
    return rocN(scores_labels, fp_cutoff == 0 ? scores_labels.size() : fp_cutoff);
  }

  void FalseDiscoveryRate::applyBasic(ConsensusMap & cmap, bool include_unassigned_peptides)
  {
    auto& data = cmap.getIdentificationData();
    const auto primary = data.getPrimaryScoreDefinition();
    if (primary)
    {
      bool q_value = !param_.getValue("no_qvalues").toBool();
      const string& score_type = q_value ? "q-value" : "FDR";
      bool all_hits = param_.getValue("use_all_hits").toBool();
      bool treat_runs_separately = param_.getValue("treat_runs_separately").toBool();
      bool split_charge_variants = param_.getValue("split_charge_variants").toBool();
      bool add_decoy_peptides = param_.getValue("add_decoy_peptides").toBool();
      //TODO this assumes all used search engine scores have the same score orientation
      // (the score schema of the identification data guarantees it)
      const bool higher_score_better = primary->higher_better;

      std::set<std::string> groups;
      for (const auto& run : data.getRuns())
        groups.insert(IdentificationDataAdapter::legacyIdentifier(run));
      if (groups.size() <= 1) treat_runs_separately = false;
      // Charge variants are separated only for separate runs, over the charge range of their search.
      split_charge_variants = split_charge_variants && treat_runs_separately;

      // The FDR is calculated from the identifications in the scope (the assigned ones, and the unassigned ones if
      // requested): per run and charge, if requested. Every PSM of the map is rescored with it (the score of a run
      // covers all its PSMs), each only with the FDRs of its run (and charge): a PSM whose run (and charge) has none
      // gets the FDR 1, which passes no FDR cutoff (none of its run's (charge's) PSMs is in the scope, or its charge
      // is outside the charge range of the search), as for peptide identifications (see convertHitsByCharge()).
      using Key = std::pair<std::string, int>;
      constexpr int all_charges = INT_MIN;
      const auto group_of = [&](const ID::Run& run) { return treat_runs_separately ? IdentificationDataAdapter::legacyIdentifier(run) : std::string(); };
      std::map<const ID::Run*, std::pair<int, int>> charge_ranges;
      const auto in_range = [&](const ID::Run& run, int charge) {
        auto range = charge_ranges.find(&run);
        if (range == charge_ranges.end())
          range = charge_ranges.emplace(&run, IdentificationDataAdapter::settingsToLegacy(run).getSearchParameters().getChargeRange()).first;
        return charge != 0 && charge >= range->second.first && charge <= range->second.second;
      };
      const auto scope = fdrScope(cmap, include_unassigned_peptides);
      std::map<Key, ScoreToTgtDecLabelPairs> labels;
      for (const auto& entry : scope)
      {
        std::vector<const ID::Match*> matches = entry.matches;
        if (! all_hits)
        {
          const auto* best = entry.getBestMatch();
          matches = best ? std::vector<const ID::Match*> {best} : std::vector<const ID::Match*> {};
        }
        const auto group = group_of(*entry.run);
        for (const auto* match : matches)
        {
          const std::pair<double, bool> label {primaryValue(*entry.run, *match), isTarget(*match)};
          if (! split_charge_variants) labels[{group, all_charges}].push_back(label);
          else if (in_range(*entry.run, match->charge)) labels[{group, match->charge}].push_back(label);
        }
      }
      if (! labels.empty())
      {
        std::map<Key, std::map<double, double>> mappings;
        const auto mapping = [&](const Key& key) -> const std::map<double, double>* {
          const auto found = mappings.find(key);
          if (found != mappings.end()) return &found->second;
          const auto source = labels.find(key);
          if (source == labels.end()) return nullptr;
          auto& result = mappings[key];
          calculateFDRBasic_(result, source->second, q_value, higher_score_better);
          return &result;
        };
        IdentificationDataAdapter::replacePrimaryScore(data, fdrDefinition(score_type),
          [&](const ID::Run& run, const ID::Match& match, double score) {
            const auto* fdrs = mapping({group_of(run), split_charge_variants ? match.charge : all_charges});
            return fdrs != nullptr ? fdrOfScore(*fdrs, score, higher_score_better) : 1.0;
          },
          "_score");
        if (!add_decoy_peptides)
        {
          // Decoys (and PSMs without target/decoy annotation) are removed from the scope.
          std::set<ID::MatchReference> in_scope;
          for (const auto& entry : scope)
            for (const auto* match : entry.matches)
              in_scope.insert({entry.run->getUuid(), match->getId()});
          cmap.eraseMatches([&](const ID::Run& run, const ID::Identification&, const ID::Match& match) {
            return match.target_decoy != ID::TargetDecoy::TARGET && match.target_decoy != ID::TargetDecoy::BOTH
                   && in_scope.contains({run.getUuid(), match.getId()});
          });
        }
      }
    }
  }

  void FalseDiscoveryRate::applyBasic(ProteinIdentification & id, bool groups_too)
  {
    bool add_decoy_proteins = param_.getValue("add_decoy_proteins").toBool();

    bool q_value = !param_.getValue("no_qvalues").toBool();
    //TODO Check naming conventions. Ontology? Make class member?
    const string& score_type = q_value ? "q-value" : "FDR";
    bool higher_score_better(id.isHigherScoreBetter());

    ScoreToTgtDecLabelPairs scores_labels;
    scores_labels.reserve(id.getHits().size());
    std::map<double,double> scores_to_FDR;

    // TODO this could be a separate function.. And it could actually be sped up.
    //  We could store the number of decoys/targets in the group, or we only update the
    //  scores of proteins that are actually in groups (rest stays the same)
    // do groups first, if keep_decoy is false, we would otherwise miss those proteins.
    // Without groups (e.g. inference run without group annotation) there is nothing to score, and
    // calculateFDRBasic_ would only warn about missing target-decoy annotation.
    if (groups_too && !id.getIndistinguishableProteins().empty())
    {
      // Prepare lookup map for decoy proteins (since there is no direct way back from group to protein)
      // TODO we could also require the decoy affix to be specified
      unordered_set<string> decoy_accs;
      for (const auto& prot : id.getHits())
      {
        // checks if not a target (UNKNOWN or DECOY)
        if (prot.getTargetDecoyType() != ProteinHit::TargetDecoyType::TARGET)
        {
          decoy_accs.insert(prot.getAccession());
        }
      }
      IDScoreGetterSetter::getScores_(scores_labels, id.getIndistinguishableProteins(), decoy_accs);
      calculateFDRBasic_(scores_to_FDR, scores_labels, q_value, higher_score_better);
      if (!scores_labels.empty())
      {
        IDScoreGetterSetter::setScores_(scores_to_FDR, id.getIndistinguishableProteins(), score_type, false, higher_score_better, q_value);
        IDFilter::removeGroupScoreThreshold(id); // it applied to the old group scores
        id.setMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_TYPE, score_type);
      }
    }

    scores_to_FDR.clear();
    scores_labels.clear();
    scores_labels.reserve(id.getHits().size());

    IDScoreGetterSetter::getScores_(scores_labels, id);
    if (scores_labels.empty())
    {
      throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "No scores could be extracted!");
    }
    calculateFDRBasic_(scores_to_FDR, scores_labels, q_value, higher_score_better);
    if (!scores_labels.empty())
    {
      IDScoreGetterSetter::setScores_(scores_to_FDR, id, score_type, false, add_decoy_proteins);
    }
    else
    {
     OPENMS_LOG_WARN << "Warning: No scores could be extracted for proteins. No FDR calculation performed.";
    }

    scores_to_FDR.clear();
  }

  void FalseDiscoveryRate::applyBasic(const std::vector<ProteinIdentification> & run_info, PeptideIdentificationList & ids)
  {
    if (ids.empty()) return;
    bool treat_runs_separately = param_.getValue("treat_runs_separately").toBool();
    bool split_charge_variants = param_.getValue("split_charge_variants").toBool();
    // TODO decide on param interface. Consolidate with FDR tool parameters.
    //  Then pass the bool to the applyBasic calls.
    //bool best_per_pep = param_.getValue("pepFDR").toBool();

    const bool use_all_hits = param_.getValue("use_all_hits").toBool();
    const bool q_value = !param_.getValue("no_qvalues").toBool();
    const std::string score_type = q_value ? "q-value" : "FDR";
    const bool add_decoy_peptides = param_.getValue("add_decoy_peptides").toBool();
    // Per charge: first the FDRs of every charge from the unconverted PSMs, then each identification is converted once
    // (a conversion must not change which PSMs another charge is calculated from).
    auto apply_per_charge = [&](std::pair<int, int> charge_range, const std::string& run, bool higher_score_better)
    {
      FDRsByCharge fdrs_by_charge;
      for (int c = charge_range.first; c <= charge_range.second; ++c)
      {
        if (c == 0) continue;
        fdrs_by_charge[c] = calculatePSMFDRs(ids, use_all_hits, c, run, false,
          [&](std::map<double, double>& score_to_fdr, ScoreToTgtDecLabelPairs& scores_labels)
          { calculateFDRBasic_(score_to_fdr, scores_labels, q_value, higher_score_better); });
      }
      for (PeptideIdentification& id : ids)
      {
        if (!run.empty() && id.getIdentifier() != run) continue;
        convertHitsByCharge(id, fdrs_by_charge, higher_score_better, score_type, add_decoy_peptides);
      }
    };

    std::string identifier;
    bool higher_score_better = true;
    if (treat_runs_separately)
    {
      for (const auto& run : run_info)
      {
        identifier = run.getIdentifier();
        for (const auto& pepid : ids)
        {
          if (pepid.getIdentifier() == identifier)
          {
            higher_score_better = pepid.isHigherScoreBetter();
            break;
          }
        }
        if (split_charge_variants)
        {
          apply_per_charge(run.getSearchParameters().getChargeRange(), identifier, higher_score_better);
        }
        else
        {
          applyBasic(ids, higher_score_better, 0, identifier);
        }
        
      }
    }
    else if (split_charge_variants)
    {
      pair<int, int> chargeRange = {10000,-10000};
      for (const auto& run : run_info)
      {
        chargeRange.first = std::min(run.getSearchParameters().getChargeRange().first, chargeRange.first);
        chargeRange.second = std::max(run.getSearchParameters().getChargeRange().second, chargeRange.second);
      }
      higher_score_better = ids[0].isHigherScoreBetter();
      apply_per_charge(chargeRange, "", higher_score_better);
    }
    else // altogether
    {
      higher_score_better = ids[0].isHigherScoreBetter();
      applyBasic(ids, higher_score_better);
    }
  }

  void FalseDiscoveryRate::applyBasicPeptideLevel(ConsensusMap & map, bool include_unassigned)
  {
    auto& data = map.getIdentificationData();
    const auto primary = data.getPrimaryScoreDefinition();
    if (primary)
    {
      bool q_value = !param_.getValue("no_qvalues").toBool();
      //TODO Check naming conventions. Ontology?
      const string& score_type = q_value ? Constants::UserParam::PEPTIDE_Q_VALUE : "peptide FDR";
      bool add_decoy_peptides = param_.getValue("add_decoy_peptides").toBool();
      const bool higher_better = primary->higher_better;

      // The best match of each identification in the scope represents its (unmodified) peptide; the best of those
      // counts (a target on ties).
      const auto scope = fdrScope(map, include_unassigned);
      unordered_map<std::string, ScoreToTgtDecLabelPair> seq_to_score_labels;
      for (const auto& entry : scope)
      {
        const auto* best = entry.getBestMatch();
        if (best == nullptr) continue;
        const double score = primaryValue(*entry.run, *best);
        const bool is_target = best->target_decoy == ID::TargetDecoy::TARGET || best->target_decoy == ID::TargetDecoy::BOTH;
        auto [it, inserted] = seq_to_score_labels.try_emplace(AASequence::fromString(best->representation).toUnmodifiedString(), score, is_target);
        if (! inserted && ((higher_better ? score > it->second.first : score < it->second.first) || (score == it->second.first && is_target && ! it->second.second)))
        {
          it->second = {score, is_target};
        }
      }
      if (! seq_to_score_labels.empty())
      {
        ScoreToTgtDecLabelPairs pairs;
        for (auto const & seq_to_score_label : seq_to_score_labels)
        {
          pairs.push_back(seq_to_score_label.second);
        }
        std::map<double,double> score_to_fdr;
        calculateFDRBasic_(score_to_fdr, pairs, q_value, higher_better);
        // convert scores in unordered map to FDR/qvalues
        for (auto & seq_to_score_label : seq_to_score_labels)
        {
          seq_to_score_label.second.first = fdrOfScore(score_to_fdr, seq_to_score_label.second.first, higher_better);
        }
        // In the scope, an identification keeps its best match and the matches tied with it whose peptide has an FDR:
        // the others would keep their search score under the FDR score type. Without decoys, it keeps only targets, and
        // nothing if its best match is not a target.
        const auto target = [](const ID::Match& match) {
          return match.target_decoy == ID::TargetDecoy::TARGET || match.target_decoy == ID::TargetDecoy::BOTH;
        };
        std::set<ID::MatchReference> removed;
        for (const auto& entry : scope)
        {
          const auto* best = entry.getBestMatch();
          if (best == nullptr) continue;
          const bool keep_any = add_decoy_peptides || target(*best);
          const double best_score = primaryValue(*entry.run, *best);
          for (const auto* match : entry.matches)
          {
            const bool kept = keep_any && (match == best || (primaryValue(*entry.run, *match) == best_score
              && (add_decoy_peptides || target(*match))
              && seq_to_score_labels.contains(AASequence::fromString(match->representation).toUnmodifiedString())));
            if (! kept) removed.insert({entry.run->getUuid(), match->getId()});
          }
        }
        // Every PSM gets the FDR of its peptide; one of a peptide outside the scope gets that of its own score.
        IdentificationDataAdapter::replacePrimaryScore(data, fdrDefinition(score_type),
          [&](const ID::Run&, const ID::Match& match, double score) {
            const auto found = seq_to_score_labels.find(AASequence::fromString(match.representation).toUnmodifiedString());
            return found != seq_to_score_labels.end() ? found->second.first : fdrOfScore(score_to_fdr, score, higher_better);
          },
          "");
        if (! removed.empty())
        {
          map.eraseMatches([&](const ID::Run& run, const ID::Identification&, const ID::Match& match) {
            return removed.contains({run.getUuid(), match.getId()});
          });
        }
      }
    }
  }

  void FalseDiscoveryRate::applyBasicPeptideLevel(PeptideIdentificationList & ids)
  {
    if (ids.empty()) return;

    bool q_value = !param_.getValue("no_qvalues").toBool();
    //TODO Check naming conventions. Ontology?
    const string& score_type = q_value ? Constants::UserParam::PEPTIDE_Q_VALUE : "peptide FDR";
    bool add_decoy_peptides = param_.getValue("add_decoy_peptides").toBool();
    // since we do not support multiple runs here yet, we take the orientation of the first ID
    bool higher_better = ids[0].isHigherScoreBetter();

    // The best hit of each identification is the one that is scored (and kept).
    for (auto& id : ids) { id.sort(); }
    unordered_map<std::string, ScoreToTgtDecLabelPair> seq_to_score_labels;
    IDScoreGetterSetter::fillPeptideScoreMap_(seq_to_score_labels, ids);

    ScoreToTgtDecLabelPairs pairs;
    for (auto const & seq_to_score_label : seq_to_score_labels)
    {
      pairs.push_back(seq_to_score_label.second);
    }
    map<double,double> score_to_fdr;
    calculateFDRBasic_(score_to_fdr, pairs, q_value, higher_better);
    // convert scores in unordered map to FDR/qvalues
    for (auto & seq_to_score_label : seq_to_score_labels)
    {
      seq_to_score_label.second.first = fdrOfScore(score_to_fdr, seq_to_score_label.second.first, higher_better);
    }

    IDScoreGetterSetter::setPeptideScoresFromMap_(seq_to_score_labels, ids, score_type, add_decoy_peptides);
  }

  // TODO why again do we need higher_score_better here?
  void FalseDiscoveryRate::applyBasic(PeptideIdentificationList & ids, bool higher_score_better, int charge, std::string identifier, bool only_best_per_pep)
  {
    bool q_value = !param_.getValue("no_qvalues").toBool();
    //TODO Check naming conventions. Ontology?
    const string& score_type = q_value ? "q-value" : "FDR";

    bool use_all_hits = param_.getValue("use_all_hits").toBool();

    bool add_decoy_peptides = param_.getValue("add_decoy_peptides").toBool();

    std::map<double, double> scores_to_FDR = calculatePSMFDRs(ids, use_all_hits, charge, identifier, only_best_per_pep,
      [&](std::map<double, double>& score_to_fdr, ScoreToTgtDecLabelPairs& scores_labels)
      { calculateFDRBasic_(score_to_fdr, scores_labels, q_value, higher_score_better); });
    if (scores_to_FDR.empty())
    {
      throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "No scores could be extracted for FDR!");
    }
    // Convert only the identifications of the run and, for a charge, only those with hits of it: the FDRs were
    // calculated from them. Their hits of other charges get the FDR 1 (see convertHitsByCharge()); to calculate FDRs
    // for several charges, use applyBasic(run_info, ids) with "split_charge_variants".
    if (charge == 0)
    {
      for (PeptideIdentification& id : ids)
      {
        if (!identifier.empty() && id.getIdentifier() != identifier) continue;
        IDScoreGetterSetter::setScores_(scores_to_FDR, id, score_type, false, add_decoy_peptides);
      }
      return;
    }
    FDRsByCharge fdrs_by_charge;
    fdrs_by_charge[charge] = std::move(scores_to_FDR);
    for (PeptideIdentification& id : ids)
    {
      if (!identifier.empty() && id.getIdentifier() != identifier) continue;
      convertHitsByCharge(id, fdrs_by_charge, higher_score_better, score_type, add_decoy_peptides);
    }
  }

  //TODO could be implemented for PeptideIDs, too
  //TODO iterate over the vector. to be consistent with old interface
  void FalseDiscoveryRate::applyEstimated(std::vector<ProteinIdentification> &ids) const
  {
    //Note: this is actually unused because I think with that approach you will always get q-values.
    //bool q_value = !param_.getValue("no_qvalues").toBool();
    bool higher_score_better(ids.begin()->isHigherScoreBetter());

    bool add_decoy_proteins = param_.getValue("add_decoy_proteins").toBool();

    //TODO not yet supported (if ever)
    //bool treat_runs_separately = param_.getValue("treat_runs_separately").toBool();
    if (ids.size() > 1)
    {
     OPENMS_LOG_WARN << "More than one set of ProteinIdentifications found. Only using the first one for FDR calculation.\n";
    }

    if (ids[0].getScoreType() != "Posterior Probability" && ids[0].getScoreType() != "Posterior Error Probability")
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Proteins in ProteinIdentification do not have a posterior (error) probability assigned. Please run an inference first.", ids[0].getScoreType());
    }

    ScoreToTgtDecLabelPairs scores_labels;
    std::map<double,double> scores_to_FDR;
    //TODO actually we do not need the labels for estimated FDR and it currently fails if we do not have TD annotations
    //TODO maybe separate getScores and getScoresAndLabels
    IDScoreGetterSetter::getScores_(scores_labels, ids[0]);
    calculateEstimatedQVal_(scores_to_FDR, scores_labels, higher_score_better);
    if (!scores_labels.empty())
      IDScoreGetterSetter::setScores_(scores_to_FDR, ids[0], "Estimated Q-Values", false, add_decoy_proteins);
  }


  //TODO remove?
  double FalseDiscoveryRate::applyEvaluateProteinIDs(const std::vector<ProteinIdentification>& ids, double pepCutoff, UInt fpCutoff, double diffWeight) const
  {
    //TODO not yet supported (if ever)
    //bool treat_runs_separately = param_.getValue("treat_runs_separately").toBool();
    if (ids.size() > 1)
    {
     OPENMS_LOG_WARN << "More than one set of ProteinIdentifications found. Only using the first one for calculation.\n";
    }

    if (ids[0].getScoreType() != "Posterior Probability")
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Proteins in ProteinIdentification do not have a posterior probability assigned. Please run an inference first.", ids[0].getScoreType());
    }

    ScoreToTgtDecLabelPairs scores_labels;
    IDScoreGetterSetter::getScores_(scores_labels, ids[0]);
    std::sort(scores_labels.rbegin(), scores_labels.rend());
    return diffEstimatedEmpirical(scores_labels, pepCutoff) * diffWeight +
        rocN(scores_labels, fpCutoff) * (1 - diffWeight);
  }

  double FalseDiscoveryRate::applyEvaluateProteinIDs(const ProteinIdentification& ids, double pepCutoff, UInt fpCutoff, double diffWeight) const
  {
    if (ids.getScoreType() != "Posterior Probability")
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Proteins in ProteinIdentification do not have a posterior probability assigned. Please run an inference first.", ids.getScoreType());
    }

    ScoreToTgtDecLabelPairs scores_labels;
    IDScoreGetterSetter::getScores_(scores_labels, ids);
    std::sort(scores_labels.rbegin(), scores_labels.rend());
    double diff = diffEstimatedEmpirical(scores_labels, pepCutoff);
    double auc = rocN(scores_labels, fpCutoff);
    OPENMS_LOG_INFO << "Evaluation of protein probabilities: Difference estimated vs. T-D FDR = " << diff << " and roc" << fpCutoff << " = " << auc << '\n';
    // we want the score to get higher the lesser the difference. Subtract from one.
    // Then convex combination with the AUC.
    return (1.0 - diff) * (1.0 - diffWeight) + auc * diffWeight;
  }

  double FalseDiscoveryRate::applyEvaluateProteinIDs(ScoreToTgtDecLabelPairs& scores_labels, double pepCutoff, UInt fpCutoff, double diffWeight) const
  {
    std::sort(scores_labels.rbegin(), scores_labels.rend());
    double diff = diffEstimatedEmpirical(scores_labels, pepCutoff);
    double auc = rocN(scores_labels, fpCutoff);
    OPENMS_LOG_INFO << "Evaluation of protein probabilities: Difference estimated vs. T-D FDR = " << diff << " and roc" << fpCutoff << " = " << auc << '\n';
    // we want the score to get higher the lesser the difference. Subtract from one.
    // Then convex combination with the AUC.
    return (1.0 - diff) * (1.0 - diffWeight) + auc * diffWeight;
  }

  //TODO this probably could work on group level, too, but only if peptide-level decoys were used, such that
  // decoys are indistinguishable iff targets are indistinguishable
  void FalseDiscoveryRate::applyPickedProteinFDR(ProteinIdentification & id, std::string decoy_string, bool prefix, bool groups_too)
  {
    bool add_decoy_proteins = param_.getValue("add_decoy_proteins").toBool();
    bool q_value = !param_.getValue("no_qvalues").toBool();
    //TODO Check naming conventions. Ontology?
    const string& score_type = q_value ? "q-value" : "FDR";

    //TODO this assumes all runs have the same ordering! Otherwise do it per identifier.
    bool higher_score_better(id.isHigherScoreBetter());

    if (decoy_string.empty())
    {
      auto r = FalseDiscoveryRate::DecoyStringHelper::findDecoyString(id);
      if (!r.success)
      {
        r.is_prefix = true;
        r.name = "DECOY_";
        OPENMS_LOG_WARN << "Unable to determine decoy string automatically (not enough decoys were detected)! Using default " << (r.is_prefix ? "prefix" : "suffix") << " decoy string '" << r.name << "'\n"
        << "If you think that this is incorrect, please provide a decoy_string and its position manually!\n";
      }
      prefix = r.is_prefix;
      decoy_string = r.name;
      // decoy string and position was extracted successfully
      OPENMS_LOG_INFO << "Using " << (prefix ? "prefix" : "suffix") << " decoy string '" << decoy_string << "'\n";
    }

    ScoreToTgtDecLabelPairs scores_labels;
    std::map<double,double> scores_to_FDR;
    std::unordered_map<std::string, ScoreToTgtDecLabelPair> picked_scores;
    IDScoreGetterSetter::getPickedProteinScores_(picked_scores, id, decoy_string, prefix);
    scores_labels.reserve(picked_scores.size());

    if (groups_too && !id.getIndistinguishableProteins().empty()) // nothing to score without groups
    {
      IDScoreGetterSetter::getPickedProteinGroupScores_(picked_scores, scores_labels, id.getIndistinguishableProteins(), decoy_string, prefix);
      calculateFDRBasic_(scores_to_FDR, scores_labels, q_value, higher_score_better);
      IDScoreGetterSetter::setScores_(scores_to_FDR, id.getIndistinguishableProteins(), score_type, false, higher_score_better, q_value);
      IDFilter::removeGroupScoreThreshold(id); // it applied to the old group scores
      id.setMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_TYPE, score_type);
      scores_to_FDR.clear();
      scores_labels.clear();
    }

    // for single proteins just take all scores
    for (auto& kv : picked_scores)
    {
      scores_labels.emplace_back(std::move(kv.second)); // move all. We do not need them anymore
    }

    if (scores_labels.empty())
    {
      throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "No scores could be extracted for FDR calculation!");
    }
    calculateFDRBasic_(scores_to_FDR, scores_labels, q_value, higher_score_better);
    IDScoreGetterSetter::setScores_(scores_to_FDR, id, score_type, false, add_decoy_proteins);
    scores_to_FDR.clear();
    scores_labels.clear();
  }

  //TODO the following two methods assume sortedness. Add precondition and/or doxygen comment
  double FalseDiscoveryRate::diffEstimatedEmpirical(const ScoreToTgtDecLabelPairs& scores_labels, double pepCutoff) const
  {
    bool conservative = param_.getValue("conservative").toBool();
    if (scores_labels.empty())
    {
     OPENMS_LOG_WARN << "Warning: No scores extracted for FDR calculation. Skipping. Do you have target-decoy annotated Hits?\n";
      return 1.0;
    }

    double diffArea = 0.0;
    double est = 0.0, estPrev = 0.0, emp = 0.0, empPrev = 0.0;
    double pepSum = 0.0;
    UInt truePos = 0u, falsePos = 0u; //, truePosPrev = 0u, falsePosPrev = 0u;

    auto pit = scores_labels.cbegin();
    for (; pit != scores_labels.end()-1; ++pit)
    {
      pit->second ? truePos++ : falsePos++;
      pepSum += (1 - pit->first);

      //Look ahead. Running variables have already been incremented
      if ((pit+1)->first != pit->first)
      {
        est = pepSum / (truePos + falsePos);
        if (conservative)
        {
          if (truePos == 0.)
          {
            emp = 1.;
          }
          else
          {
            emp = static_cast<double>(falsePos) / (truePos);
          }
        }
        else
        {
          emp = static_cast<double>(falsePos) / (truePos+falsePos);
        }

        diffArea += trapezoidal_area_xEqy(estPrev, est, empPrev, emp);

        //truePosPrev = truePos;
        //falsePosPrev = falsePos;
        estPrev = est;
        empPrev = emp;
      }
    }

    //Last item. Always add areas there
    pit->second ? truePos++ : falsePos++;
    pepSum += (1 - pit->first);
    est = pepSum / (truePos + falsePos);
    emp = static_cast<double>(falsePos) / (truePos + falsePos);
    diffArea += trapezoidal_area_xEqy(estPrev, est, empPrev, emp);

    //scale by max PEP value achievable (= width); height = empFDR can be 1.0
    diffArea /= std::min(est, pepCutoff);

    return diffArea;
  }

  double FalseDiscoveryRate::rocN(const ScoreToTgtDecLabelPairs& scores_labels, Size fpCutoff) const
  {
    if (scores_labels.empty())
    {
     OPENMS_LOG_WARN << "Warning: No scores extracted for FDR calculation. Skipping. Do you have target-decoy annotated Hits?\n";
      return 0.0;
    }

    double rocN = 0.0;
    UInt truePos = 0u, falsePos = 0u, truePosPrev = 0u, falsePosPrev = 0u;

    auto pit = scores_labels.cbegin();
    for (; pit != scores_labels.cend()-1; ++pit)
    {
      pit->second ? truePos++ : falsePos++;

      //Look ahead. Running variables have already been incremented
      if ((pit+1)->first != pit->first)
      {
        rocN += trapezoidal_area(falsePos, falsePosPrev, truePos, truePosPrev);
        if (falsePos >= fpCutoff) return rocN / (falsePos * truePos); //if with the last batch, you have >= N FPs, return scaled
        truePosPrev = truePos;
        falsePosPrev = falsePos;
      }
    }

    //Last item if not returned. Always add areas there
    pit->second ? truePos++ : falsePos++;
    rocN += trapezoidal_area(falsePos, falsePosPrev, truePos, truePosPrev);

    if (falsePos == 0) return 1;
    return rocN / (falsePos * truePos);
  }

  /// x2 has to be bigger than x1,
  /// handles possible intersections
  double FalseDiscoveryRate::trapezoidal_area_xEqy(double x1, double x2, double y1, double y2) const
  {
    double height = x2 - x1;
    double b1 = y1 - x1;
    double b2 = y2 - x2;

    if (std::signbit(b1) == std::signbit(b2))
    {
      return (std::fabs(b1) + std::fabs(b2)) * height / 2.0;
    }
    else
    {
      // it is intersecting the x=y line. Add the area of the resulting triangles
      return (b1*b1 + b2*b2) * height / (2.0 * (std::fabs(b1)+std::fabs(b2)));
    }
  }

  /// assumes a flat base
  double FalseDiscoveryRate::trapezoidal_area(double x1, double x2, double y1, double y2) const
  {
    double base = fabs(x1 - x2);
    double avgHeight = (y1+y2)/2.0;
    return base * avgHeight;
  }


  // Actually this does not need the bool entries in the scores_labels, but leads to less code
  // Assumes P(E)Probabilities as scores
  void FalseDiscoveryRate::calculateEstimatedQVal_(std::map<double, double> &scores_to_FDR,
                                                   ScoreToTgtDecLabelPairs &scores_labels,
                                                   bool higher_score_better) const
  {
    if (scores_labels.empty())
    {
     OPENMS_LOG_WARN << "Warning: No scores extracted for FDR calculation. Skipping. Do you have target-decoy annotated Hits?\n";
      return;
    }

    if (higher_score_better)
    { // decreasing
      std::sort(scores_labels.rbegin(), scores_labels.rend());
    }
    else
    { // increasing
      std::sort(scores_labels.begin(), scores_labels.end());
    }

    //TODO I think we can just do it "in-place" to save space
    std::vector<double> estimatedFDR;
    estimatedFDR.reserve(scores_labels.size());

    // Basically a running average
    double sum = 0.0;

    for (size_t j = 0; j < scores_labels.size(); ++j)
    {
      sum += scores_labels[j].first;
      estimatedFDR[j] = sum / (double(j)+1.0);
    }

    if (higher_score_better) // Transform to PEP
    {
      std::transform(estimatedFDR.begin(), estimatedFDR.end(), estimatedFDR.begin(), [&](double d) { return 1 - d; });
    }

    // In case of multiple equal scores, this will add the _last_ fdr that it finds. Since fdrs are decreasing
    // in either way in estimatedFDR, this adds the minimal FDR to the map for this score.
    std::transform(scores_labels.begin(), scores_labels.end(), estimatedFDR.begin(), std::inserter(scores_to_FDR, scores_to_FDR.begin()), [&](std::pair<double,bool> sl, double fdr){return make_pair(sl.first, fdr);});
  }

  /*
   void FalseDiscoveryRate::calculateFDRBasic_(
    std::map<double,double>& scores_to_FDR,
    ScoreToTgtDecLabelPairs& scores_labels,
    std::vector<size_t>& ordering,
    bool qvalue,
    bool higher_score_better) const
  {

  }

  void FalseDiscoveryRate::calculateFDRBasicOnSorted_(
  std::map<double,double>& scores_to_FDR,
  ScoreToTgtDecLabelPairs& scores_labels,
  bool qvalue,
  bool higher_score_better) const
  {

  }*/

  void FalseDiscoveryRate::calculateFDRBasic_(
      std::map<double,double>& scores_to_FDR,
      ScoreToTgtDecLabelPairs& scores_labels,
      bool qvalue,
      bool higher_score_better) const
  {
    //TODO put in separate function to avoid ifs in iteration
    bool conservative = param_.getValue("conservative").toBool();
    if (scores_labels.empty())
    {
      OPENMS_LOG_WARN << "Warning: No scores extracted for FDR calculation. Skipping. Do you have target-decoy annotated Hits?\n";
      return;
    }

    if (higher_score_better)
    { // decreasing
      std::sort(scores_labels.rbegin(), scores_labels.rend());
    }
    else
    { // increasing
      std::sort(scores_labels.begin(), scores_labels.end());
    }

    //uniquify scores and add decoy proportions
    double decoys = 0.; // double to account for "partial" decoys
    double last_score = scores_labels[0].first;

    // The FDR of accepting the 'accepted' hits with a score at least as good as 'score', of which 'decoys' are
    // decoys (partial decoy labels count as fractions) and the rest targets T: (D+1)/T if conservative (the
    // target-decoy competition estimate), else (D+1)/(T+D), the decoy fraction of all accepted hits. An estimate
    // above 1, also for T = 0, is set to 1.
    auto record = [&](double score, double accepted)
    {
      const double denominator = conservative ? accepted - decoys : accepted;
      scores_to_FDR[score] = denominator > 0.0 ? std::min(1.0, (decoys + 1.0) / denominator) : 1.0;
      #ifdef FALSE_DISCOVERY_RATE_DEBUG
      OPENMS_LOG_DEBUG << "Recording score: " << score << " with " << decoys << " decoys among " << accepted << " hits -> fdr: " << scores_to_FDR[score] << '\n';
      #endif
    };

    size_t j = 0;
    for (; j < scores_labels.size(); ++j)
    {
      //Although we do not really care about equality we compare with tolerance to make it (more?) compiler independent.
      if (std::abs(scores_labels[j].first - last_score) > 1e-12)
      {
        record(last_score, double(j)); // the j hits before this one are those at least as good as last_score
        last_score = scores_labels[j].first;
      }

      decoys += 1. - scores_labels[j].second;

      /* The following was for the binary interpretation. Now we allow for partial decoy contributions as above
      if (!scores_labels[j].second)
      {
        decoys++;
      }
      */
    }

    // the last (worst) score: all hits are at least as good as it
    record(last_score, double(scores_labels.size()));

    if (qvalue) //apply a cumulative minimum on the map (from low to high fdrs)
    {
      double cummin = 1.0;

      if (higher_score_better)
      {
        for (auto&& rit = scores_to_FDR.begin(); rit != scores_to_FDR.end(); ++rit)
        {
        #ifdef FALSE_DISCOVERY_RATE_DEBUG
          OPENMS_LOG_DEBUG << "Comparing " << rit->second << " to " << cummin << '\n';
        #endif
          cummin = std::min(rit->second, cummin);
          rit->second = cummin;
        }
      }
      else
      {
        for (auto&& rit = scores_to_FDR.rbegin(); rit != scores_to_FDR.rend(); ++rit)
        {
        #ifdef FALSE_DISCOVERY_RATE_DEBUG
          OPENMS_LOG_DEBUG << "Comparing " << rit->second << " to " << cummin << '\n';
        #endif
          cummin = std::min(rit->second, cummin);
          rit->second = cummin;
        }
      }
    }
  }

  using DecoyStringToAffixCount = std::unordered_map<std::string, std::pair<Size, Size>>;
  using CaseInsensitiveToCaseSensitiveDecoy = std::unordered_map<std::string, std::string>;
  /**
    @brief Heuristic to determine the decoy string given a set of protein names

    Tested decoy strings are "decoy", "dec", "reverse", "rev", "__id_decoy", "xxx", "shuffled", "shuffle", "pseudo" and "random".
    Both prefix and suffix is tested and if one of the candidates above is found in at least 40% of all proteins,
    it is returned as the winner (see DecoyHelper::Result).
  */
   FalseDiscoveryRate::DecoyStringHelper::Result FalseDiscoveryRate::DecoyStringHelper::findDecoyString(const ProteinIdentification& proteins)
  {
    // common decoy strings in FASTA files
    // note: decoy prefixes/suffices must be provided in lower case
    static const std::vector<std::string> affixes{ "decoy", "dec", "reverse", "rev", "reversed", "__id_decoy", "xxx", "shuffled", "shuffle", "pseudo", "random" };

    // map decoys to counts of occurrences as prefix/suffix
    DecoyStringToAffixCount decoy_count;
    // map case-insensitive strings back to original case (as used in fasta)
    CaseInsensitiveToCaseSensitiveDecoy decoy_case_sensitive;

    // setup prefix- and suffix regex strings
    // TODO extend regex to allow skipping the underscore? i.e. with "?"
    const std::string regexstr_prefix = std::string("^(") + ListUtils::concatenate<std::string>(affixes, "_*|") + "_*)";
    const std::string regexstr_suffix = std::string("(_") + ListUtils::concatenate<std::string>(affixes, "*|_") + ")$";

    // setup regexes
    const boost::regex pattern_prefix(regexstr_prefix);
    const boost::regex pattern_suffix(regexstr_suffix);

    Size all_prefix_occur(0), all_suffix_occur(0), all_proteins_count(0);

    for (const auto& prot : proteins.getHits())
    {
      all_proteins_count += 1;

      boost::smatch sm;
      const std::string& seq = prot.getAccession();

      std::string seq_lower = seq;
      StringUtils::toLower(seq_lower);

      // search for prefix
      bool found_prefix = boost::regex_search(seq_lower, sm, pattern_prefix);
      if (found_prefix)
      {
        std::string match = sm[0];
        all_prefix_occur++;

        // increase count of observed prefix
        decoy_count[match].first++;

        // store observed (case-sensitive and with special characters)
        std::string seq_decoy = StringUtils::prefix(seq, match.length());
        decoy_case_sensitive[match] = seq_decoy;
      }

      // search for suffix
      bool found_suffix = boost::regex_search(seq_lower, sm, pattern_suffix);
      if (found_suffix)
      {
        std::string match = sm[0];
        all_suffix_occur++;

        // increase count of observed suffix
        decoy_count[match].second++;

        // store observed (case-sensitive and with special characters)
        std::string seq_decoy = StringUtils::suffix(seq, match.length());
        decoy_case_sensitive[match] = seq_decoy;
      }
    }

    // DEBUG ONLY: print counts of found decoys
    for (auto &a : decoy_count)
    {
      OPENMS_LOG_DEBUG << a.first << "\t" << a.second.first << "\t" << a.second.second << '\n';
    }

    // less than 30% of proteins are decoys -> won't be able to determine a decoy string and its position
    // return default values
    if (static_cast<double>(all_prefix_occur + all_suffix_occur) < 0.3 * static_cast<double>(all_proteins_count))
    {
      OPENMS_LOG_ERROR << "Unable to determine decoy string (not enough occurrences; <30%)!\n";
      return {false, "?", true};
    }

    if (all_prefix_occur == all_suffix_occur)
    {
      OPENMS_LOG_ERROR << "Unable to determine decoy string (prefix and suffix occur equally often)!\n";
      return {false, "?", true};
    }

    // Decoy prefix occurred at least 80% of all prefixes + observed in at least 30% of all proteins -> set it as prefix decoy
    for (const auto& pair : decoy_count)
    {
      const std::string & case_insensitive_decoy_string = pair.first;
      const std::pair<Size, Size>& prefix_suffix_counts = pair.second;
      double freq_prefix = static_cast<double>(prefix_suffix_counts.first) / static_cast<double>(all_prefix_occur);
      double freq_prefix_in_proteins = static_cast<double>(prefix_suffix_counts.first) / static_cast<double>(all_proteins_count);

      if (freq_prefix >= 0.8 && freq_prefix_in_proteins >= 0.3)
      {
        if (prefix_suffix_counts.first != all_prefix_occur)
        {
          OPENMS_LOG_WARN << "More than one decoy prefix observed!\n";
          OPENMS_LOG_WARN << "Using most frequent decoy prefix (" << (int)(freq_prefix * 100) << "%)\n";
        }

        return { true, decoy_case_sensitive[case_insensitive_decoy_string], true};
      }
    }

    // Decoy suffix occurred at least 80% of all suffixes + observed in at least 30% of all proteins -> set it as suffix decoy
    for (const auto& pair : decoy_count)
    {
      const std::string& case_insensitive_decoy_string = pair.first;
      const std::pair<Size, Size>& prefix_suffix_counts = pair.second;
      double freq_suffix = static_cast<double>(prefix_suffix_counts.second) / static_cast<double>(all_suffix_occur);
      double freq_suffix_in_proteins = static_cast<double>(prefix_suffix_counts.second) / static_cast<double>(all_proteins_count);

      if (freq_suffix >= 0.8 && freq_suffix_in_proteins >= 0.3)
      {
        if (prefix_suffix_counts.second != all_suffix_occur)
        {
          OPENMS_LOG_WARN << "More than one decoy suffix observed!\n";
          OPENMS_LOG_WARN << "Using most frequent decoy suffix (" << (int)(freq_suffix * 100) << "%)\n";
        }

        return { true, decoy_case_sensitive[case_insensitive_decoy_string], false};
      }
    }

    OPENMS_LOG_ERROR << "Unable to determine decoy string and its position. Please provide a decoy string and its position as parameters.\n";
    return {false, "?", true};
  }

} // namespace OpenMS
