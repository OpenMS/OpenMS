// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Mathias Walzer $
// $Authors: Nico Pfeifer, Mathias Walzer, Hendrik Weisser $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/ID/Scores.h>
#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/PROCESSING/ID/IDFilter.h>
#include <algorithm>
#include <regex>
#include <cmath>

using namespace std;

namespace OpenMS
{
  namespace // anonymous namespace for internal helpers
  {
    using RunToAccessions = std::map<std::string, std::unordered_set<std::string>>;

    /// Add the protein accessions referenced by the hits of @p pep to the set of its run
    void addReferencedAccessions(const PeptideIdentification& pep, RunToAccessions& run_to_accessions)
    {
      const std::string& run_id = pep.getIdentifier();
      for (const PeptideHit& hit : pep.getHits())
      {
        const set<std::string>& current_accessions = hit.extractProteinAccessionsSet();
        run_to_accessions[run_id].insert(current_accessions.begin(), current_accessions.end());
      }
    }

    /// Collect protein accessions referenced by peptide hits, grouped by run identifier
    RunToAccessions collectReferencedAccessions(const PeptideIdentificationList& peptides)
    {
      RunToAccessions run_to_accessions;
      for (const PeptideIdentification& pep : peptides)
      {
        addReferencedAccessions(pep, run_to_accessions);
      }
      return run_to_accessions;
    }

    /// Keep only the protein hits of @p prot whose accession is referenced in its run
    void keepReferencedProteins(ProteinIdentification& prot, RunToAccessions& run_to_accessions)
    {
      const unordered_set<std::string>& accessions = run_to_accessions[prot.getIdentifier()];
      IDFilter::keepMatchingItems(prot.getHits(), IDFilter::HasMatchingAccessionUnordered<ProteinHit>(accessions));
    }

    /// Collect valid protein accessions from protein identifications, grouped by run identifier
    std::map<std::string, std::unordered_set<std::string>> collectProteinAccessions(const std::vector<ProteinIdentification>& proteins)
    {
      std::map<std::string, std::unordered_set<std::string>> run_to_accessions;
      for (const ProteinIdentification& prot : proteins)
      {
        const std::string& run_id = prot.getIdentifier();
        for (const ProteinHit& hit : prot.getHits())
        {
          run_to_accessions[run_id].insert(hit.getAccession());
        }
      }
      return run_to_accessions;
    }

    /// Filter peptide evidences to keep only those referencing proteins in the given accession set
    void filterEvidencesByAccessions(PeptideHit& hit, const std::unordered_set<std::string>& accessions)
    {
      IDFilter::HasMatchingAccessionUnordered<PeptideEvidence> acc_filter(accessions);
      vector<PeptideEvidence> evidences;
      copy_if(hit.getPeptideEvidences().begin(), hit.getPeptideEvidences().end(),
              back_inserter(evidences), acc_filter);
      // copy-assign on purpose: it reuses the hit's buffer, so the temporary's allocation is recycled for the
      // next hit; moving it in measured ~20% slower (fresh allocation per hit)
      hit.setPeptideEvidences(evidences);
    }

    /// Process a PeptideIdentification to filter evidences and optionally remove hits without references
    void filterPeptideReferences(PeptideIdentification& pep,
                                 const std::unordered_set<std::string>& accessions,
                                 bool remove_peptides_without_reference)
    {
      for (PeptideHit& hit : pep.getHits())
      {
        filterEvidencesByAccessions(hit, accessions);
      }
      if (remove_peptides_without_reference)
      {
        auto has_no_evidence = [](const PeptideHit& hit) { return hit.getPeptideEvidences().empty(); };
        IDFilter::removeMatchingItems(pep.getHits(), has_no_evidence);
      }
    }
  } // anonymous namespace


  struct IDFilter::HasMinPeptideLength {
    typedef PeptideHit argument_type; // for use as a predicate

    Size length_;

    explicit HasMinPeptideLength(Size length) : length_(length)
    {
    }

    bool operator()(const PeptideHit& hit) const
    {
      return hit.getSequence().size() >= length_;
    }
  };


  struct IDFilter::HasMinCharge {
    typedef PeptideHit argument_type; // for use as a predicate

    Int charge_;

    explicit HasMinCharge(Int charge) : charge_(charge)
    {
    }

    bool operator()(const PeptideHit& hit) const
    {
      return hit.getCharge() >= charge_;
    }
  };


  struct IDFilter::HasLowMZError {
    typedef PeptideHit argument_type; // for use as a predicate

    double precursor_mz_, tolerance_;

    HasLowMZError(double precursor_mz, double tolerance, bool unit_ppm) : precursor_mz_(precursor_mz), tolerance_(tolerance)
    {
      if (unit_ppm)
        this->tolerance_ *= precursor_mz / 1.0e6;
    }

    bool operator()(const PeptideHit& hit) const
    {
      Int z = hit.getCharge();
      if (z == 0)
        z = 1;
      double peptide_mz = hit.getSequence().getMZ(z);
      return fabs(precursor_mz_ - peptide_mz) <= tolerance_;
    }
  };


  struct IDFilter::HasMatchingModification {
    typedef PeptideHit argument_type; // for use as a predicate

    const set<std::string>& mods_;

    explicit HasMatchingModification(const set<std::string>& mods) : mods_(mods)
    {
    }

    bool operator()(const PeptideHit& hit) const
    {
      const AASequence& seq = hit.getSequence();
      if (mods_.empty())
      {
        return seq.isModified();
      }
      return IDFilter::hasMatchingModification(seq, mods_);
    }
  };

  bool IDFilter::hasMatchingModification(const AASequence& seq, const set<std::string>& modifications)
  {
    for (Size i = 0; i < seq.size(); ++i)
    {
      if (seq[i].isModified() && modifications.contains(seq[i].getModification()->getFullId()))
      {
        return true;
      }
    }

    // terminal modifications:
    if (seq.hasNTerminalModification() && modifications.contains(seq.getNTerminalModification()->getFullId()))
    {
      return true;
    }
    if (seq.hasCTerminalModification() && modifications.contains(seq.getCTerminalModification()->getFullId()))
    {
      return true;
    }

    return false;
  }


  struct IDFilter::HasMatchingSequence {
    typedef PeptideHit argument_type; // for use as a predicate

    const set<std::string>& sequences_;
    bool ignore_mods_;

    explicit HasMatchingSequence(const set<std::string>& sequences, bool ignore_mods = false) : sequences_(sequences), ignore_mods_(ignore_mods)
    {
    }

    bool operator()(const PeptideHit& hit) const
    {
      const std::string& query = (ignore_mods_ ? hit.getSequence().toUnmodifiedString() : hit.getSequence().toString());
      return (sequences_.contains(query));
    }
  };


  struct IDFilter::HasRTInRange {
    typedef PeptideIdentification argument_type; // for use as a predicate

    double rt_min_, rt_max_;

    HasRTInRange(double rt_min, double rt_max) : rt_min_(rt_min), rt_max_(rt_max)
    {
    }

    bool operator()(const PeptideIdentification& id) const
    {
      double rt = id.getRT();
      return (rt >= rt_min_) && (rt <= rt_max_);
    }
  };


  struct IDFilter::HasMZInRange {
    typedef PeptideIdentification argument_type; // for use as a predicate

    double mz_min_, mz_max_;

    HasMZInRange(double mz_min, double mz_max) : mz_min_(mz_min), mz_max_(mz_max)
    {
    }

    bool operator()(const PeptideIdentification& id) const
    {
      double mz = id.getMZ();
      return (mz >= mz_min_) && (mz <= mz_max_);
    }
  };


  void IDFilter::extractPeptideSequences(const PeptideIdentificationList& peptides, set<std::string>& sequences, bool ignore_mods)
  {
    for (const PeptideIdentification& pep : peptides)
    {
      for (const PeptideHit& hit : pep.getHits())
      {
        if (ignore_mods)
        {
          sequences.insert(hit.getSequence().toUnmodifiedString());
        }
        else
        {
          sequences.insert(hit.getSequence().toString());
        }
      }
    }
  }

  map<std::string, vector<ProteinHit>> IDFilter::extractUnassignedProteins(ConsensusMap& cmap)
  {
    // collect accessions that are referenced by peptides (in features only) for each ID run:
    RunToAccessions run_to_accessions;
    for (const auto& f : cmap)
    {
      for (const auto& pepid : f.getPeptideIdentifications())
      {
        addReferencedAccessions(pepid, run_to_accessions);
      }
    }

    map<std::string, vector<ProteinHit>> result {};
    for (ProteinIdentification& prot : cmap.getProteinIdentifications())
    {
      const std::string& run_id = prot.getIdentifier();
      auto target = result.emplace(run_id, vector<ProteinHit> {});
      const unordered_set<std::string>& accessions = run_to_accessions[run_id];
      HasMatchingAccessionUnordered<ProteinHit> acc_filter(accessions);
      moveMatchingItems(prot.getHits(), std::not_fn(acc_filter), target.first->second);
    }
    return result;
  }

  void IDFilter::removeUnreferencedProteins(ConsensusMap& cmap, bool include_unassigned)
  {
    // collect accessions that are referenced by peptides for each ID run:
    RunToAccessions run_to_accessions;
    auto add_references_to_map = [&run_to_accessions](const PeptideIdentification& pepid) {
      addReferencedAccessions(pepid, run_to_accessions);
    };
    cmap.applyFunctionOnPeptideIDs(add_references_to_map, include_unassigned);

    for (ProteinIdentification& prot : cmap.getProteinIdentifications())
    {
      keepReferencedProteins(prot, run_to_accessions);
    }
  }

  void IDFilter::removeUnreferencedProteins(ProteinIdentification& proteins, const PeptideIdentificationList& peptides)
  {
    auto run_to_accessions = collectReferencedAccessions(peptides);
    keepReferencedProteins(proteins, run_to_accessions);
  }

  void IDFilter::removeUnreferencedProteins(vector<ProteinIdentification>& proteins, const PeptideIdentificationList& peptides)
  {
    auto run_to_accessions = collectReferencedAccessions(peptides);
    for (ProteinIdentification& prot : proteins)
    {
      keepReferencedProteins(prot, run_to_accessions);
    }
  }

  void IDFilter::removeDanglingProteinReferences(ConsensusMap& cmap, bool remove_peptides_without_reference)
  {
    auto run_to_accessions = collectProteinAccessions(cmap.getProteinIdentifications());

    auto filter_func = [&run_to_accessions, remove_peptides_without_reference](PeptideIdentification& pep) {
      filterPeptideReferences(pep, run_to_accessions[pep.getIdentifier()], remove_peptides_without_reference);
    };
    cmap.applyFunctionOnPeptideIDs(filter_func);
  }

  void IDFilter::removeDanglingProteinReferences(ConsensusMap& cmap, const ProteinIdentification& ref_run, bool remove_peptides_without_reference)
  {
    unordered_set<std::string> accessions;
    for (const ProteinHit& hit : ref_run.getHits())
    {
      accessions.insert(hit.getAccession());
    }

    auto filter_func = [&accessions, remove_peptides_without_reference](PeptideIdentification& pep) {
      filterPeptideReferences(pep, accessions, remove_peptides_without_reference);
    };
    cmap.applyFunctionOnPeptideIDs(filter_func);
  }

  void IDFilter::removeDanglingProteinReferences(PeptideIdentificationList& peptides, const vector<ProteinIdentification>& proteins, bool remove_peptides_without_reference)
  {
    auto run_to_accessions = collectProteinAccessions(proteins);
    for (PeptideIdentification& pep : peptides)
    {
      filterPeptideReferences(pep, run_to_accessions[pep.getIdentifier()], remove_peptides_without_reference);
    }
  }


  bool IDFilter::updateProteinGroups(vector<ProteinIdentification::ProteinGroup>& groups, const vector<ProteinHit>& hits)
  {
    if (groups.empty())
      return true; // nothing to update

    // we'll do lots of look-ups, so use a suitable data structure:
    unordered_set<std::string> valid_accessions;
    for (const ProteinHit& hit : hits)
    {
      valid_accessions.insert(hit.getAccession());
    }

    bool valid = true;
    vector<ProteinIdentification::ProteinGroup> filtered_groups;
    for (ProteinIdentification::ProteinGroup& group : groups)
    {
      ProteinIdentification::ProteinGroup filtered;
      for (const std::string& acc : group.accessions)
      {
        if (valid_accessions.contains(acc))
        {
          filtered.accessions.push_back(acc);
        }
      }
      if (!filtered.accessions.empty())
      {
        if (filtered.accessions.size() < group.accessions.size())
        {
          valid = false; // some proteins removed from group
        }
        filtered.probability = group.probability;
        // Carry over the quantities attached by PeptideAndProteinQuant. They are indexed by
        // (fraction group, label) assay resp. by (file, channel), not by group member, so removing a
        // protein from the group does not invalidate them. Dropping them here silently discarded
        // protein abundances in every tool that filters after quantification.
        filtered.setFloatDataArrays(group.getFloatDataArrays());
        filtered.setStringDataArrays(group.getStringDataArrays());
        filtered.setIntegerDataArrays(group.getIntegerDataArrays());
        filtered_groups.push_back(std::move(filtered));
      }
    }
    groups.swap(filtered_groups);

    return valid;
  }

  void IDFilter::removeUngroupedProteins(const vector<ProteinIdentification::ProteinGroup>& groups, vector<ProteinHit>& hits)
  {
    if (hits.empty())
    {
      return; // nothing to update
    }
    // we'll do lots of look-ups, so use a suitable data structure:
    unordered_set<std::string> valid_accessions;
    for (const auto& grp : groups)
    {
      valid_accessions.insert(grp.accessions.begin(), grp.accessions.end());
    }

    keepMatchingItems(hits, HasMatchingAccessionUnordered<ProteinHit>(valid_accessions));
  }

  void IDFilter::keepBestPeptideHits(PeptideIdentificationList& peptides, bool strict)
  {
    for (PeptideIdentification& pep : peptides)
    {
      vector<PeptideHit>& hits = pep.getHits();
      if (hits.size() > 1)
      {
        pep.sort();
        double top_score = hits[0].getScore();
        bool higher_better = pep.isHigherScoreBetter();
        struct HasGoodScore<PeptideHit> good_score(top_score, higher_better);
        if (strict) // only one best score allowed
        {
          if (good_score(hits[1])) // two (or more) best-scoring hits
          {
            hits.clear();
          }
          else
          {
            hits.resize(1);
          }
        }
        else
        {
          // the hits are sorted by score, so cut at the first one that is worse than the top score
          // (instead of testing all hits with keepMatchingItems()):
          hits.erase(std::find_if_not(hits.begin() + 1, hits.end(), good_score), hits.end());
        }
      }
    }
  }

  void IDFilter::filterGroupsByScore(std::vector<ProteinIdentification::ProteinGroup>& grps, double threshold_score, bool higher_better)
  {
    const auto& pred = [&threshold_score, &higher_better](ProteinIdentification::ProteinGroup& g) {
      return ((higher_better && (threshold_score >= g.probability)) || (!higher_better && (threshold_score < g.probability)));
    };

    removeMatchingItems(grps, pred);
  }

  void IDFilter::recordGroupScoreThreshold(ProteinIdentification& protein_id, double threshold_score, bool keep_stricter)
  {
    double cutoff = threshold_score;
    if (keep_stricter && protein_id.metaValueExists(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD) &&
        Scores::isSameScoreType(protein_id.getMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD_TYPE, "").toString(),
                                protein_id.getScoreType()))
    {
      // groups have been filtered with a cutoff on this score type before: the stricter cutoff applies
      const DataValue& previous = protein_id.getMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD);
      double previous_cutoff = 0.0;
      bool numeric = previous.valueType() == DataValue::DOUBLE_VALUE || previous.valueType() == DataValue::INT_VALUE;
      if (numeric)
      {
        previous_cutoff = previous;
      }
      else if (previous.valueType() == DataValue::STRING_VALUE) // e.g. read from a file without the type
      {
        try
        {
          previous_cutoff = StringUtils::toDouble(StringUtils::trimmed(previous.toString()));
          numeric = true;
        }
        catch (const Exception::ConversionError&)
        {
        }
      }
      if (numeric && std::isfinite(previous_cutoff))
      {
        cutoff = protein_id.isHigherScoreBetter() ? std::max(cutoff, previous_cutoff) : std::min(cutoff, previous_cutoff);
      }
      else
      {
        OPENMS_LOG_WARN << "Ignoring the non-numeric previous protein group score cutoff '" << previous.toString() << "'." << std::endl;
      }
    }
    protein_id.setMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD, cutoff);
    protein_id.setMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD_TYPE, protein_id.getScoreType());
  }

  void IDFilter::removeGroupScoreThreshold(ProteinIdentification& protein_id)
  {
    protein_id.removeMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD);
    protein_id.removeMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_THRESHOLD_TYPE);
    protein_id.removeMetaValue(Constants::UserParam::PROTEIN_GROUP_SCORE_TYPE); // it described the old group scores
  }

  void IDFilter::filterPeptidesByLength(PeptideIdentificationList& peptides, Size min_length, Size max_length)
  {
    if (min_length > 0)
    {
      keepMatchingItemsUnroll(peptides, HasMinPeptideLength(min_length));
    }

    if (max_length == std::numeric_limits<decltype(max_length)>::max()) return; // no upper end filtering needed

    ++max_length; // the predicate tests for ">=", we need ">"
    if (max_length > min_length)
    {
      removeMatchingItemsUnroll(peptides, HasMinPeptideLength(max_length));
    }
  }

  void IDFilter::filterPeptidesByCharge(PeptideIdentificationList& peptides, Int min_charge, Int max_charge)
  {
    keepMatchingItemsUnroll(peptides, HasMinCharge(min_charge));

    if (max_charge == std::numeric_limits<decltype(max_charge)>::max()) return; // no upper end filtering needed

    ++max_charge; // the predicate tests for ">=", we need ">"
    if (max_charge > min_charge)
    {
      removeMatchingItemsUnroll(peptides, HasMinCharge(max_charge));
    }
  }


  void IDFilter::filterPeptidesByRT(PeptideIdentificationList& peptides, double min_rt, double max_rt)
  {
    struct HasRTInRange rt_filter(min_rt, max_rt);
    keepMatchingItems(peptides, rt_filter);
  }


  void IDFilter::filterPeptidesByMZ(PeptideIdentificationList& peptides, double min_mz, double max_mz)
  {
    struct HasMZInRange mz_filter(min_mz, max_mz);
    keepMatchingItems(peptides, mz_filter);
  }


  void IDFilter::filterPeptidesByMZError(PeptideIdentificationList& peptides, double mass_error, bool unit_ppm)
  {
    for (PeptideIdentification& pep : peptides)
    {
      struct HasLowMZError error_filter(pep.getMZ(), mass_error, unit_ppm);
      keepMatchingItems(pep.getHits(), error_filter);
    }
  }


  void IDFilter::filterPeptidesByRTPredictPValue(PeptideIdentificationList& peptides, const std::string& metavalue_key, double threshold)
  {
    Size n_initial = 0, n_metavalue = 0; // keep track of numbers of hits
    struct HasMetaValue<PeptideHit> present_filter(metavalue_key, DataValue());
    double cutoff = 1 - threshold; // why? - Hendrik
    struct HasMaxMetaValue<PeptideHit> pvalue_filter(metavalue_key, cutoff);
    for (PeptideIdentification& pep : peptides)
    {
      n_initial += pep.getHits().size();
      keepMatchingItems(pep.getHits(), present_filter);
      n_metavalue += pep.getHits().size();

      keepMatchingItems(pep.getHits(), pvalue_filter);
    }

    if (n_metavalue < n_initial)
    {
      OPENMS_LOG_WARN << "Filtering peptides by RTPredict p-value removed " << (n_initial - n_metavalue) << " of " << n_initial << " hits (total) that were missing the required meta value ('"
                      << metavalue_key << "', added by RTPredict)." << endl;
    }
  }


  void IDFilter::removePeptidesWithMatchingModifications(PeptideIdentificationList& peptides, const set<std::string>& modifications)
  {
    removeMatchingItemsUnroll(peptides, HasMatchingModification(modifications));
  }

  void IDFilter::removePeptidesWithMatchingRegEx(PeptideIdentificationList& peptides, const std::string& regex)
  {
    const std::regex re(regex);

    // true if regex matches to parts or entire unmodified sequence
    auto regex_matches = [&re](const PeptideHit& ph) -> bool { return std::regex_search(ph.getSequence().toUnmodifiedString(), re); };

    removeMatchingItemsUnroll(peptides, regex_matches);
  }

  void IDFilter::keepPeptidesWithMatchingModifications(PeptideIdentificationList& peptides, const set<std::string>& modifications)
  {
    keepMatchingItemsUnroll(peptides, HasMatchingModification(modifications));
  }


  void IDFilter::removePeptidesWithMatchingSequences(PeptideIdentificationList& peptides, const PeptideIdentificationList& bad_peptides, bool ignore_mods)
  {
    set<std::string> bad_seqs;
    extractPeptideSequences(bad_peptides, bad_seqs, ignore_mods);
    removeMatchingItemsUnroll(peptides, HasMatchingSequence(bad_seqs, ignore_mods));
  }


  void IDFilter::keepPeptidesWithMatchingSequences(PeptideIdentificationList& peptides, const PeptideIdentificationList& good_peptides, bool ignore_mods)
  {
    set<std::string> good_seqs;
    extractPeptideSequences(good_peptides, good_seqs, ignore_mods);
    keepMatchingItemsUnroll(peptides, HasMatchingSequence(good_seqs, ignore_mods));
  }


  void IDFilter::keepUniquePeptidesPerProtein(PeptideIdentificationList& peptides)
  {
    Size n_initial = 0, n_metavalue = 0; // keep track of numbers of hits
    struct HasMetaValue<PeptideHit> present_filter("protein_references", DataValue());
    struct HasMetaValue<PeptideHit> unique_filter("protein_references", DataValue("unique"));
    for (PeptideIdentification& pep : peptides)
    {
      n_initial += pep.getHits().size();
      keepMatchingItems(pep.getHits(), present_filter);
      n_metavalue += pep.getHits().size();

      keepMatchingItems(pep.getHits(), unique_filter);
    }

    if (n_metavalue < n_initial)
    {
      OPENMS_LOG_WARN << "Filtering peptides by unique match to a protein removed " << (n_initial - n_metavalue) << " of " << n_initial << " hits (total) that were missing the required meta value "
                      << "('protein_references', added by PeptideIndexer)." << endl;
    }
  }


  // @TODO: generalize this to protein hits?
  void IDFilter::removeDuplicatePeptideHits(PeptideIdentificationList& peptides, bool seq_only)
  {
    for (PeptideIdentification& pep : peptides)
    {
      vector<PeptideHit> filtered_hits;
      if (seq_only)
      {
        set<AASequence> seqs;
        for (PeptideHit& hit : pep.getHits())
        {
          if (seqs.insert(hit.getSequence()).second) // new sequence
          {
            filtered_hits.push_back(std::move(hit)); // the original hits are discarded below
          }
        }
      }
      else
      {
        // there's no "PeptideHit::operator<" defined, so we can't use a set nor
        // "sort" + "unique" from the standard library.
        // Decide which hits to keep before moving any of them: PeptideHit::operator== can throw (getRank() on an
        // invalid "rank" meta value), and the input must stay intact in that case.
        vector<PeptideHit>& hits = pep.getHits();
        vector<Size> keep; // indices of the first occurrences
        for (Size i = 0; i < hits.size(); ++i)
        {
          if (none_of(keep.begin(), keep.end(), [&](Size k) { return hits[k] == hits[i]; }))
          {
            keep.push_back(i);
          }
        }
        filtered_hits.reserve(keep.size());
        for (Size k : keep)
        {
          filtered_hits.push_back(std::move(hits[k]));
        }
      }
      pep.getHits().swap(filtered_hits);
    }
  }

  void IDFilter::keepNBestSpectra(PeptideIdentificationList& peptides, Size n)
  {
    std::string score_type;
    for (PeptideIdentification& p : peptides)
    {
      p.sort();
      if (score_type.empty())
      {
        score_type = p.getScoreType();
      }
      else
      {
        if (p.getScoreType() != score_type)
        {
          throw Exception::Precondition(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,std::string("PSM score types must be identical to allow proper filtering."));
        }
      }
    }

    // there might be fewer spectra identified than n -> adapt
    n = std::min(n, peptides.size());

    auto has_better_peptidehit = [](const PeptideIdentification& l, const PeptideIdentification& r) {
      if (l.getHits().empty())
      {
        return false; // left has no hit? -> not better (also if right has none: a strict weak ordering requires comp(x, x) == false)
      }
      if (r.getHits().empty())
      {
        return true; // left has a hit, right has none? -> left is better
      }
      const bool higher_better = l.isHigherScoreBetter();
      const double l_score = l.getHits()[0].getScore();
      const double r_score = r.getHits()[0].getScore();

      // both have hits? better score of best PSM is better
      if (higher_better)
      {
        return l_score > r_score;
      }
      return l_score < r_score;
    };

    std::partial_sort(peptides.begin(), peptides.begin() + n, peptides.end(), has_better_peptidehit);
    peptides.resize(n);
  }

  void IDFilter::keepBestMatchPerObservation(IdentificationData& data, const IdentificationData::ScoreDefinition& score)
  {
    data.validate();
    IdentificationData replacement(data);
    for (const auto& current : replacement.getRuns())
    {
      auto& run = replacement.getRun(current.getIdentifier());
      if (! run.getScoreDefinitions().empty()) run.retainBest(run.findScore(score), false);
    }
    data.swap(replacement);
  }

  void IDFilter::filterObservationMatchesByScore(IdentificationData& data, const IdentificationData::ScoreDefinition& score, double cutoff)
  {
    data.validate();
    // PSM-level and distinct peptide-level q-values lie in [0, 1]; other scores may be negative. Checked before
    // filtering, so that an invalid score leaves the data unchanged.
    const bool q_value = score.accession == "MS:1002354" || score.accession == "MS:1001868";
    for (const auto& run : data.getRuns())
    {
      if (run.getScoreDefinitions().empty()) continue;
      const auto view = run.bindScore(run.findScore(score));
      for (const auto& source : run.getSources())
        for (const auto& query : source.identifications)
          for (const auto& match : query.getMatches())
          {
            const auto value = view(match);
            if (value && (! std::isfinite(*value) || (q_value && (*value < 0.0 || *value > 1.0))))
            {
              throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                            "Invalid score of type '" + score.name + "' for identification '" + query.data_id + "': expected " +
                                              (q_value ? "a finite q-value in [0, 1]." : "a finite score."),
                                            StringUtils::toStr(*value));
            }
          }
    }
    IdentificationData replacement(data);
    for (const auto& current : replacement.getRuns())
    {
      auto& run = replacement.getRun(current.getIdentifier());
      if (run.getScoreDefinitions().empty()) continue;
      auto view = run.bindScore(run.findScore(score));
      run.filterMatches([&](const IdentificationData::Match& match) {
        auto value = view(match);
        return value && (score.higher_better ? *value >= cutoff : *value <= cutoff);
      });
    }
    data.swap(replacement);
  }

  void IDFilter::removeDecoys(IdentificationData& data)
  {
    using ID = IdentificationData;
    data.validate();
    ID replacement(data);
    for (const auto& current : replacement.getRuns())
    {
      auto& run = replacement.getRun(current.getIdentifier());
      std::set<std::pair<UInt32, std::string>> decoys;
      if (run.getDatabaseSequences())
      {
        auto sequences = *run.getDatabaseSequences();
        for (const auto& sequence : sequences)
          if (sequence.target_decoy == ID::TargetDecoy::DECOY) decoys.emplace(sequence.database.value, sequence.accession);
        std::erase_if(sequences, [](const auto& sequence) { return sequence.target_decoy == ID::TargetDecoy::DECOY; });
        run.setDatabaseSequences(std::move(sequences));
      }
      const auto is_decoy = [&](const ID::SequenceEvidence& evidence) { return decoys.contains({evidence.database.value, evidence.accession}); };
      // the target/decoy state of a match is optional, so a match that only has evidence for decoys is one, too
      run.eraseMatches([&](const auto& match) {
        const auto& evidence = match.sequence_evidence;
        return match.target_decoy == ID::TargetDecoy::DECOY || (! evidence.empty() && std::all_of(evidence.begin(), evidence.end(), is_decoy));
      });
      run.transformMatches([&](ID::MatchData& match) {
        const auto removed = std::erase_if(match.sequence_evidence, is_decoy);
        if (removed && match.target_decoy == ID::TargetDecoy::BOTH) match.target_decoy = ID::TargetDecoy::TARGET;
      });
    }
    data.swap(replacement);
  }

} // namespace OpenMS
