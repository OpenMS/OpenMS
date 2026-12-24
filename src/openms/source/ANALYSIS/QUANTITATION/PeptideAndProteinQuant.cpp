// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Hendrik Weisser $
// $Authors: Hendrik Weisser $
// --------------------------------------------------------------------------
//


#include <OpenMS/ANALYSIS/QUANTITATION/PeptideAndProteinQuant.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/EnzymaticDigestion.h>
#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/DataValue.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <set>
#include <string_view>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/KERNEL/SpectrumHelper.h>
#include <OpenMS/MATH/StatisticFunctions.h>
#include <OpenMS/METADATA/ExperimentalDesign.h>
#include <OpenMS/METADATA/ID/IdentificationDataAdapter.h>
#include <OpenMS/METADATA/PeptideHit.h>
#include <OpenMS/METADATA/PeptideIdentification.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/PROCESSING/ID/IDFilter.h>
#include <OpenMS/SYSTEM/File.h>
#include <algorithm>
#include <array>
#include <optional>

using namespace std;

namespace OpenMS
{

  PeptideAndProteinQuant::PeptideAndProteinQuant() :
    DefaultParamHandler("PeptideAndProteinQuant"), stats_(), pep_quant_(),
    best_charge_by_peptidoform_(), prot_quant_()
  {
    std::vector<std::string> true_false = {"true","false"};

    defaults_.setValue("method", "top", "- top - quantify based on three most abundant peptides (number can be changed in 'top').\n- iBAQ (intensity based absolute quantification), calculate the sum of all peptide peak intensities divided by the number of theoretically observable tryptic peptides (https://rdcu.be/cND1J): the fully tryptic peptides of the protein sequence (OpenMS' 'Trypsin': cleavage after K, R or X, not before P; no missed cleavages) whose length is within 'ibaq:min_length' and 'ibaq:max_length'. Warning: only consensusXML or featureXML input is allowed!");
    defaults_.setValidStrings("method", {"top","iBAQ"});

    defaults_.setValue("top:N", 3, "Calculate protein abundance from this number of proteotypic peptides (most abundant first; '0' for all)");
    defaults_.setMinInt("top:N", 0);

    defaults_.setValue("top:aggregate", "median", "Aggregation method used to compute protein abundances from peptide abundances");
    defaults_.setValidStrings("top:aggregate", {"median","mean","weighted_mean","sum"});

    defaults_.setValue("top:include_all", "false", "Include results for proteins with fewer proteotypic peptides than indicated by 'N' (no effect if 'N' is 0 or 1)");
    defaults_.setValidStrings("top:include_all", true_false);

    defaults_.setSectionDescription("top", "Additional options for custom quantification using top N peptides.");

    defaults_.setValue("ibaq:min_length", 6, "Minimum length (in amino acids) of a theoretically observable peptide. The defaults (6 to 30) follow the original definition of iBAQ (Schwanhaeusser et al., Nature 2011).");
    defaults_.setMinInt("ibaq:min_length", 1);
    defaults_.setValue("ibaq:max_length", 30, "Maximum length (in amino acids) of a theoretically observable peptide ('0' for no limit); otherwise at least 'min_length'. 'min_length' 1 and 'max_length' 0 count every tryptic peptide, as OpenMS did before these options existed.");
    defaults_.setMinInt("ibaq:max_length", 0);

    defaults_.setSectionDescription("ibaq", "Options for 'method' 'iBAQ': the peptides of a protein sequence that count as theoretically observable (the divisor of the protein abundance). They depend only on the sequence, not on the data. A protein without any such peptide has no iBAQ value and is not quantified.");

    defaults_.setValue("fractions:aggregate", "sum", "How the fractions of one fraction group are combined into that group's (fraction group, label) assay values.\n- sum - add up every fraction, i.e. treat them as the parts of one separated sample that they are.\n- best - keep a single fraction per peptide and fraction group and discard the others. The fraction is chosen ONCE per peptide, ranked by the number of labels in which it has a positive abundance and then by the total of those abundances (an exact tie keeps the lowest fraction number), and ALL of its labels are then taken from it. The choice is deliberately not made per label: taking one channel from one fraction and another channel from a different fraction would mix physical aliquots and destroy the reporter-ion ratios that isobaric quantification consists of.\nOnly the assay values are affected. Per-(file, channel) quantities are per fraction by definition and always report every file.");
    defaults_.setValidStrings("fractions:aggregate", {"sum","best"});

    defaults_.setSectionDescription("fractions", "Options for combining the fractions of a fraction group.");

    defaults_.setValue("best_charge", "false", "Distinguish between fraction and charge states in detailed peptide output. For protein quantification, select one charge per modified peptide globally: maximize the number of (fraction group, label) assays with a positive abundance, then break ties by total abundance; retain that charge's values in every assay.\nBy default, protein abundances are summed over all charge states. How the retained values of several fractions are combined is governed by 'fractions:aggregate', not by this flag.");
    defaults_.setValidStrings("best_charge", true_false);

    defaults_.setValue("consensus:normalize", "false", "Scale peptide abundances so that the median of each (fraction group, label) assay matches the overall median.\nAbundances of zero count as 'not detected' and are left out of the medians; an assay without any positive abundance takes no part in the normalization.");
    defaults_.setValidStrings("consensus:normalize", true_false);

    defaults_.setValue("consensus:fix_peptides", "false", "Use the same peptides for protein quantification across all (fraction group, label) assays.\nWith 'N 0',"
     "all peptides that occur in every assay are considered.\nOtherwise ('N'), the N peptides that occur in the most assays (independently of each other) are selected,\nbreaking ties by total abundance (there is no guarantee that the best co-ocurring peptides are chosen!).\nA peptide counts as occurring in an assay only where its abundance is positive: an abundance stored as zero means 'not detected' (e.g. an isobaric reporter below 'min_reporter_intensity'), not a measurement of absence.");
    defaults_.setValidStrings("consensus:fix_peptides", true_false);

    defaults_.setSectionDescription("consensus", "Additional options for consensus maps (and identification results comprising multiple runs)");

    std::vector<std::string> all_mods;
    ModificationsDB::getInstance()->getAllSearchModifications(all_mods);

    defaults_.setValue("modifications:exclude", std::vector<std::string>(), "Leave peptides with these modifications out of the protein quantification, e.g. a regulated modification whose peptides do not follow the abundance of the protein ('Phospho (S)' 'Phospho (T)' 'Phospho (Y)'). A peptide form that carries at least one of them does not contribute to the protein abundances; whether the other forms of the same peptide sequence still do is decided by 'exclude_counterparts'.\nModifications are matched by their full name including the specificity, as by the 'blacklist:modifications' option of IDFilter, so every residue or terminus to leave out has to be listed. Fixed modifications and labels are affected only if they are listed.\nOnly the protein quantities change: peptide-level results keep every form, and the identifications are not touched, so - unlike after filtering the identifications beforehand - the peptides still take part in protein inference. A protein all of whose peptides are left out is not quantified; whether it is still reported, without an abundance, depends on the tool. With 'method' 'iBAQ', a peptide that is left out still counts as theoretically observable, like a peptide that was not detected: the divisor depends only on the protein sequence.\nEmpty (the default): the forms of a peptide are summed up, whatever their modifications.", {"advanced"});
    defaults_.setValidStrings("modifications:exclude", all_mods);

    defaults_.setValue("modifications:exclude_counterparts", "true", "Also leave out every other form of a peptide sequence of which at least one form carries a modification listed in 'exclude': the unmodified form and the forms that carry other modifications. Their abundance depends on the share of the peptide that is modified, so where this share differs between samples they do not follow the abundance of the protein either.\nSet to 'false' to leave out only the forms that carry a listed modification themselves.\nA form counts as observed once it was identified, whether or not it was quantified. No effect while 'exclude' is empty.", {"advanced"});
    defaults_.setValidStrings("modifications:exclude_counterparts", true_false);

    defaults_.setSectionDescription("modifications", "Options to leave modified peptides out of the protein quantification.");

    defaultsToParam_();
  }

  // doesn't only count but also some initialization TODO: rename
  void PeptideAndProteinQuant::countPeptides_(
    PeptideIdentificationList& peptides)
  {
    for (auto & pep : peptides)
    {
      if (pep.getHits().empty()) continue;
      pep.sort(); // TODO: move this out of count peptides
      const PeptideHit& hit = pep.getHits()[0]; // get best hit
      PeptideData& data = pep_quant_[hit.getSequence()];
      data.psm_count++;

      // add protein accessions:
      set<std::string> protein_accessions = hit.extractProteinAccessionsSet();
      data.accessions.insert(protein_accessions.begin(), protein_accessions.end());
    }
  }


  void PeptideAndProteinQuant::countPeptides_(const std::vector<IdentificationData::QueryMatches>& identifications)
  {
    for (const auto& identification : identifications)
    {
      const auto* best = identification.getBestMatch();
      if (best == nullptr) continue;
      PeptideData& data = pep_quant_[AASequence::fromString(best->representation)];
      data.psm_count++;

      // add protein accessions:
      const std::set<std::string> protein_accessions = best->extractProteinAccessionsSet();
      data.accessions.insert(protein_accessions.begin(), protein_accessions.end());
    }
  }


  PeptideHit PeptideAndProteinQuant::getAnnotation_(const std::vector<IdentificationData::QueryMatches>& identifications)
  {
    const auto* best = identifications.empty() ? nullptr : identifications.front().getBestMatch();
    if (best == nullptr) return {};
    const AASequence sequence = AASequence::fromString(best->representation);

    // check for ambiguities
    for (auto it = ++identifications.begin(); it != identifications.end(); ++it)
    {
      const auto* current = it->getBestMatch();
      if (current != nullptr && AASequence::fromString(current->representation) != sequence)
      {
        return {};
      }
    }
    PeptideHit hit;
    hit.setSequence(sequence);
    hit.setCharge(best->charge);
    return hit;
  }


  PeptideHit PeptideAndProteinQuant::getAnnotation_(
    PeptideIdentificationList& peptides)
  {
    // hits in IDs must already be sorted by score! (done in "countPeptides_")
    if (peptides.empty() || peptides[0].getHits().empty()) return {};

    // get best hit
    const PeptideHit& hit = peptides[0].getHits()[0];

    // check for ambiguities
    for (auto pep_it = ++peptides.begin();
         pep_it != peptides.end(); ++pep_it)
    {
      const PeptideHit& current = pep_it->getHits()[0];
      if (current.getSequence() != hit.getSequence())
      {
        // TODO?: warn/error that ambiguous sequences are annotated. check if this can happen
        return {};
      }
    }
    return hit;
  }


  void PeptideAndProteinQuant::quantifyFeature_(const FeatureHandle& feature,
                                                const size_t fraction,
                                                const std::string& filename,
                                                const PeptideHit& hit,
                                                UInt channel_or_label)
  {
    // return if annotation for the feature is ambiguous or missing
    if (hit == PeptideHit()) { return; }

    stats_.quant_features++;
    const AASequence& seq = hit.getSequence();
    //TODO The practice of inserting elements with the [] should be forbidden.
    // It is a debugging nightmare because if you try to access it and it is
    // not there, you are adding another element. In a next iteration this whole
    // class should be rewritten to use insert/emplace and find or better yet,
    // since we have "normal" 0-based values for samples now, vectors.
    pep_quant_[seq].abundances[fraction][filename][hit.getCharge()][channel_or_label] +=
      feature.getIntensity(); // new map element is initialized with 0
  }

  bool PeptideAndProteinQuant::getBestCharge_(
    const std::map<Int, std::map<std::string, std::map<Int, std::map<UInt, double>>>>& peptide_abundances,
    Int& best_charge) const
  {
    // Collapse every charge to assay-level abundances before ranking it. Multiple fractions or
    // files that resolve to the same (fraction group, label) assay count only once for prevalence.
    std::map<Int, FractionGroupAbundances> charge_abundances;
    for (const auto& fa : peptide_abundances) // for all fractions
    {
      for (const auto& fna : fa.second) // for all filenames
      {
        for (const auto& ca : fna.second) // for all charge states
        {
          for (const auto& cha : ca.second) // for all channels
          {
            if (cha.second <= 0.0) { continue; }
            const DesignCell& cell = getDesignCellFromFilenameAndChannel_(fna.first, cha.first);
            charge_abundances[ca.first][cell.fraction_group][cha.first] += cha.second;
          }
        }
      }
    }

    bool found = false;
    Size best_assay_count = 0;
    double best_total_abundance = 0.0;
    for (const auto& [charge, assay_abundances] : charge_abundances)
    {
      double total_abundance = 0.0;
      for (const auto& [fraction_group, label_abundances] : assay_abundances)
      {
        (void)fraction_group;
        for (const auto& label_abundance : label_abundances)
        {
          total_abundance += label_abundance.second;
        }
      }

      const Size assay_count = countQuantifiedAssays_(assay_abundances);
      if (!found || assay_count > best_assay_count ||
          (assay_count == best_assay_count && total_abundance > best_total_abundance))
      {
        found = true;
        best_charge = charge;
        best_assay_count = assay_count;
        best_total_abundance = total_abundance;
      }
      // Iteration is charge-sorted, so an exact tie deliberately keeps the lower charge.
    }

    return found;
  }

  Int PeptideAndProteinQuant::selectBestFraction_(
    const std::map<Int, std::map<UInt, double>>& fraction_abundances)
  {
    if (fraction_abundances.empty())
    {
      throw Exception::InvalidValue(
        __FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "Cannot select a fraction of a fraction group without a single observation.", "");
    }

    Int best_fraction = fraction_abundances.begin()->first;
    Size best_label_count = 0;
    double best_total = 0.0;
    bool found = false;
    for (const auto& [fraction, label_abundances] : fraction_abundances)
    {
      // Prevalence before intensity, the rule getBestCharge_() uses for charges. A zero is not a
      // measurement of "no protein" - IsobaricChannelExtractor writes a reporter it could not find,
      // or one below 'min_reporter_intensity', as 0.0 - so counting keys instead of positive values
      // would rank a fraction that detected nothing level with one that detected everything.
      Size label_count = 0;
      double total = 0.0;
      for (const auto& [label, abundance] : label_abundances)
      {
        (void)label;
        if (abundance > 0.0) { ++label_count; total += abundance; }
      }

      if (!found || (label_count > best_label_count) ||
          ((label_count == best_label_count) && (total > best_total)))
      {
        found = true;
        best_fraction = fraction;
        best_label_count = label_count;
        best_total = total;
      }
      // Iteration is fraction-sorted, so an exact tie deliberately keeps the lower fraction number.
    }

    return best_fraction;
  }

  void PeptideAndProteinQuant::collapseFractions_(
    const FractionGroupFractionAbundances& fraction_abundances,
    FractionGroupAbundances& assay_abundances) const
  {
    const bool keep_one_fraction = param_.getValue("fractions:aggregate") == "best";

    for (const auto& [fraction_group, per_fraction] : fraction_abundances)
    {
      std::map<UInt, double>& labels = assay_abundances[fraction_group];

      // Every label observed in ANY fraction of this group is a cell of the group's assays,
      // whichever fraction is kept below. Seeding those cells at 0.0 makes 'best' produce the same
      // keys as 'sum': a label seen only in a discarded fraction still reports "not detected"
      // instead of vanishing, which downstream code reads as "no peptide ever reached this cell".
      for (const auto& [fraction, label_abundances] : per_fraction)
      {
        (void)fraction;
        for (const auto& [label, abundance] : label_abundances)
        {
          (void)abundance;
          labels.emplace(label, 0.0);
        }
      }

      if (keep_one_fraction)
      {
        for (const auto& [label, abundance] : per_fraction.at(selectBestFraction_(per_fraction)))
        {
          labels[label] += abundance;
        }
      }
      else
      {
        for (const auto& [fraction, label_abundances] : per_fraction)
        {
          (void)fraction;
          for (const auto& [label, abundance] : label_abundances)
          {
            labels[label] += abundance;
          }
        }
      }
    }
  }

  void PeptideAndProteinQuant::buildSampleIDLookup_()
  {
    // Build the design-cell lookups once, so that per-peptide aggregation does not have to
    // linearly scan the MS file section (and recompute File::stemName) for every value.
    design_cell_lookup_.clear();
    quantification_fraction_group_labels_.clear();
    std::map<std::string, UInt> run_to_fraction_group;
    std::map<std::pair<UInt, UInt>, Size> assay_to_sample;
    const Size n_samples = experimental_design_.getNumberOfSamples();
    for (const auto& entry : experimental_design_.getMSFileSection())
    {
      const std::string run = File::stemName(entry.path);
      const auto file_label = std::make_pair(run, entry.label);
      const DesignCell cell{entry.sample, entry.fraction_group};

      if (entry.sample >= n_samples)
      {
        throw Exception::MissingInformation(
          __FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "Experimental-design cell ('" + run + "', label " + StringUtils::toStr(entry.label)
          + ") refers to sample " + StringUtils::toStr(entry.sample) + ", but the sample section contains "
          + StringUtils::toStr(n_samples) + " sample(s).");
      }

      auto [cell_it, cell_inserted] = design_cell_lookup_.emplace(file_label, cell);
      if (!cell_inserted &&
          (cell_it->second.sample != cell.sample || cell_it->second.fraction_group != cell.fraction_group))
      {
        throw Exception::MissingInformation(
          __FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "Experimental design assigns conflicting sample or fraction-group coordinates to ('"
          + run + "', label " + StringUtils::toStr(entry.label) + ").");
      }

      auto [run_it, run_inserted] = run_to_fraction_group.emplace(run, entry.fraction_group);
      if (!run_inserted && run_it->second != entry.fraction_group)
      {
        throw Exception::MissingInformation(
          __FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "Experimental design assigns run '" + run + "' to fraction groups "
          + StringUtils::toStr(run_it->second) + " and " + StringUtils::toStr(entry.fraction_group) + ".");
      }

      const auto unit_label = std::make_pair(entry.fraction_group, entry.label);
      quantification_fraction_group_labels_.insert(unit_label);
      auto [unit_it, unit_inserted] = assay_to_sample.emplace(unit_label, entry.sample);
      if (!unit_inserted && unit_it->second != entry.sample)
      {
        throw Exception::MissingInformation(
          __FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "Label " + StringUtils::toStr(entry.label) + " of fraction group "
          + StringUtils::toStr(entry.fraction_group) + " resolves to samples "
          + StringUtils::toStr(unit_it->second) + " and " + StringUtils::toStr(entry.sample) + ".");
      }
    }
  }

  const PeptideAndProteinQuant::DesignCell& PeptideAndProteinQuant::getDesignCellFromFilenameAndChannel_(
    const std::string& filename, UInt channel_or_label) const
  {
    if (auto it = design_cell_lookup_.find({filename, channel_or_label}); it != design_cell_lookup_.end())
    {
      return it->second;
    }

    // If not found, throw an exception with detailed information
    throw Exception::MissingInformation(
      __FILE__,
      __LINE__,
      OPENMS_PRETTY_FUNCTION,
      "Could not find sample mapping for filename '" + filename + "' and channel '" + StringUtils::toStr(channel_or_label) + "' in experimental design.");
  }

  Size PeptideAndProteinQuant::getSampleIDFromFilenameAndChannel_(const std::string& filename,
                                                                  UInt channel_or_label) const
  {
    return getDesignCellFromFilenameAndChannel_(filename, channel_or_label).sample;
  }

  void PeptideAndProteinQuant::quantifyPeptides(
    const PeptideIdentificationList& peptides)
  {
    OPENMS_LOG_INFO << "Quantifying peptides..." << std::endl;
    
    //////////////////////////////////////////////////////
    // first, use peptide-level results from protein inference:
    // - remove peptides not supported by inference results
    // - update protein accessions according to inference results

    // mapping: peptide seq. (unmodified) -> protein accessions
    // (in protXML, only unmodified peptides are listed)
    map<std::string, set<std::string> > pep_info;
    for (auto const & pep : peptides)
    {
      for (auto const & hit : pep.getHits())
      {
        std::string seq = hit.getSequence().toUnmodifiedString();
        set<std::string> accessions = hit.extractProteinAccessionsSet();

        // cout << "Sequence: " << seq << " size: " << accessions.size() << " " << *(accessions.begin()) << endl;

        // If a peptide is seen multiple times, the protein accessions should
        // always be the same, so only the first time it should be necessary to
        // insert them. However, just in case there a differences in the
        // accessions, we accumulate them all (probably unnecessary work):
        pep_info[seq].insert(accessions.begin(), accessions.end());
      }
    }
    // if inference results are given, filter quant. data accordingly:
    if (!pep_info.empty())
    {
      if (pep_quant_.empty())
      {
        OPENMS_LOG_ERROR << "No peptides quantified (pep_quant_ is empty)!" << endl;
      }

      PeptideQuant filtered;

      for (auto & pep_q : pep_quant_)  // for all quantified peptides
      {
        std::string seq = pep_q.first.toUnmodifiedString();
        OPENMS_LOG_DEBUG << "Sequence: " << seq << endl;
        map<std::string, set<std::string> >::iterator pos = pep_info.find(seq);
        if (pos != pep_info.end()) // sequence found in protein inference data
        {
          OPENMS_LOG_DEBUG << "Accessions: ";
          for (auto & a : pos->second) { OPENMS_LOG_DEBUG << a << "\t"; }
          OPENMS_LOG_DEBUG << "\n";
          pep_q.second.accessions = pos->second; // replace accessions
          filtered.insert(pep_q);
        }
        else
        {
          OPENMS_LOG_DEBUG << "not found in inference data." << endl;
        }
      }
      pep_quant_ = std::move(filtered);
    }

    //////////////////////////////////////////////////////
    // second, perform the actual peptide quantification:
    // number of labels/channels is constant across the design; compute once
    // (getNumberOfLabels() scans the whole MS file section on every call).
    const Size n_labels = experimental_design_.getNumberOfLabels();
    const bool select_best_charge = param_.getValue("best_charge") == "true";
    for (auto & pep_q : pep_quant_)
    {
      Int best_charge = 0;
      bool quantify = true;
      if (select_best_charge)
      {
        // A peptidoform without a single positive observation has no charge to select, so it stays
        // unquantified. Do not skip the rest of the loop body for it: the PSM-count aggregation
        // below is identification evidence and must not depend on the charge-selection flag - an
        // isobaric peptide whose reporters are all 0.0 (undetected or below
        // 'min_reporter_intensity') would otherwise silently lose its spectral counts, and with
        // them the protein's 'psm_count'/'distinct_peptides' in mzTab and the QPX pg row.
        quantify = getBestCharge_(pep_q.second.abundances, best_charge);
        if (quantify) { best_charge_by_peptidoform_[pep_q.first] = best_charge; }
      }

      if (quantify)
      {
        // Regroup the raw (fraction, file, charge, label) observations onto the assay axes while
        // KEEPING the fraction axis, so that 'fractions:aggregate' still has something to act on.
        // Filenames disappear here: within one fraction group a file is its fraction. Charge states
        // are summed, or restricted to the globally selected one under 'best_charge' - explicit
        // zeros of that charge are retained even though they did not count as evidence when it was
        // selected.
        FractionGroupFractionAbundances by_group_and_fraction;
        for (const auto& [fraction, files] : pep_q.second.abundances)
        {
          for (const auto& [filename, charges] : files)
          {
            for (const auto& [charge, channels] : charges)
            {
              if (select_best_charge && (charge != best_charge)) { continue; }
              for (const auto& [channel, abundance] : channels)
              {
                const DesignCell& cell = getDesignCellFromFilenameAndChannel_(filename, channel);
                by_group_and_fraction[cell.fraction_group][fraction][channel] += abundance;
              }
            }
          }
        }
        collapseFractions_(by_group_and_fraction, pep_q.second.fraction_group_abundances);
      }

      // NOTE: PeptideData::psm_counts is currently never populated. The idXML spectral-counting
      // path stores one count as an abundance instead, so this loop and total_psm_counts remain
      // dormant until an upstream producer starts filling psm_counts.
      // For PSM counts we cover all fractions, filenames, charge states.
      for (auto & fa : pep_q.second.psm_counts) // for all fractions
      {
        for (auto & fna : fa.second) // for all filenames
        {
          for (auto & ca : fna.second) // for all charge states
          {
            const std::string & filename = fna.first;
            const double & psm_counts = ca.second;
            
            // In multiplexed design, e.g. TMT, a signle PSM is associated with all samples measured in the different channels/labels 
            for (Size channel = 1; channel <= n_labels; ++channel)
            {
              size_t sample_id = getSampleIDFromFilenameAndChannel_(filename, channel);              
              pep_q.second.total_psm_counts[sample_id] += psm_counts; // accumulate PSM counts for spectral counting
            }
          }
        }
      }

      // count quantified peptide
      if (!pep_q.second.fraction_group_abundances.empty()) { stats_.quant_peptides++; }
    }

    //////////////////////////////////////////////////////
    // normalize (optional):
    if ((quantification_fraction_group_labels_.size() > 1) &&
       (param_.getValue("consensus:normalize") == "true"))
    {      
      normalizePeptides_();
    }
  }

  void PeptideAndProteinQuant::normalizePeptides_()
  {
    /////////////////////////////////////////////////////
    // Calculate peptide abundances per (fraction group, label) assay.
    // depending on earlier options, these include:
    // - all charges or only the best charge state
    // - all fractions of the assay (if multiple fractions are analyzed)
    // Zero abundances are deliberately not collected. A zero is not a measurement of "no protein":
    // IsobaricChannelExtractor stores a reporter it could not find - or one below
    // 'min_reporter_intensity' - as 0.0, so a zero means "not detected". Counting those would give a
    // channel in which more than half the peptides went undetected a median of exactly 0, and the
    // division below then scaled every positive abundance in it to infinity (and the zeros to NaN,
    // since 0 * inf is NaN). Excluding them instead normalizes such a channel on the data it does
    // have. Keeping zeros out of the statistic is the convention elsewhere: MSstatsTMT turns them
    // into NA before taking median(log2Intensity, na.rm = TRUE), isobar nulls sub-1 values after
    // impurity correction, and scp calls zeroIsNA() first, "to avoid artefacts in downstream steps".
    // Note this is about the zeros, not about log versus linear space - isobar and scp both divide
    // in linear space, as here, and are safe purely because no zero ever reaches the median.
    using Assay = pair<UInt, UInt>;
    map<Assay, DoubleList> abundances; // positive peptide abundances by assay
    set<Assay> assays = quantification_fraction_group_labels_; // including assays without signal
    for (const auto& pq : pep_quant_)
    {
      for (const auto& [fraction_group, label_abundances] : pq.second.fraction_group_abundances)
      {
        for (const auto& [label, abundance] : label_abundances)
        {
          const Assay assay{fraction_group, label};
          assays.insert(assay);
          if (abundance > 0.0) { abundances[assay].push_back(abundance); }
        }
      }
    }
    if (abundances.size() <= 1)
    { // no reference to scale to - say so, rather than returning as if normalization had happened
      OPENMS_LOG_WARN << "Warning: fewer than two assays contain a peptide with a positive abundance, "
                      << "so there is nothing to normalize against. Abundances are left unchanged.\n";
      return;
    }

    /////////////////////////////////////////////////////
    // Compute scale factors on the assay level.
    map<Assay, double> medians;
    for (auto& ab : abundances)
    {
      medians[ab.first] = Math::median(ab.second.begin(), ab.second.end());
    }

    // Only assays that carry signal define the reference. Letting a dead channel contribute its
    // median of 0 would drag the overall median down and mis-scale every other channel - quietly,
    // with no infinity and no warning to show for it.
    DoubleList all_medians;
    for (const auto& assay_median : medians)
    {
      all_medians.push_back(assay_median.second);
    }
    double overall_median = Math::median(all_medians.begin(),
                                         all_medians.end());
    map<Assay, double> scale_factors;
    for (const Assay& assay : assays)
    {
      auto med_it = medians.find(assay);
      if (med_it == medians.end()) // not a single positive abundance in this assay
      {
        OPENMS_LOG_WARN << "Warning: fraction group " << assay.first << ", label " << assay.second
                        << " has no peptide with a positive abundance - for isobaric data, no reporter "
                        << "ion was detected for it in any quantified peptide. It does not take part in "
                        << "the normalization: it defines no reference and its values are left as they "
                        << "are (they are all zero).\n";
        continue; // no factor at all - see scaleFactorFor below
      }
      // a median over strictly positive values is itself positive, so this cannot divide by zero
      scale_factors[assay] = overall_median / med_it->second;
    }

    // Never look a factor up with operator[]: that default-constructs 0.0 for an unknown assay and
    // would silently wipe its abundances. An assay without any positive signal has no factor but can
    // still reach the loops below through explicit zero observations. Leave those exactly as they are.
    auto scaleFactorFor = [&scale_factors](const Assay& assay)
    {
      auto it = scale_factors.find(assay);
      return (it == scale_factors.end()) ? 1.0 : it->second;
    };

    /////////////////////////////////////////////////////
    // scale all abundance values:
    for (auto & pep_q : pep_quant_)
    {
      // Scale each fraction-group/label quantity directly with its assay's factor.
      for (auto& [fraction_group, label_abundances] : pep_q.second.fraction_group_abundances)
      {
        for (auto& [label, abundance] : label_abundances)
        {
          abundance *= scaleFactorFor({fraction_group, label});
        }
      }

      // scale individual abundances
      for (auto & fa : pep_q.second.abundances) // for all fractions
      {
        for (auto & fna : fa.second) // for all filenames
        {
          for (auto & ca : fna.second) // for all charge states
          {
            for (auto & cha : ca.second) // for all channels
            {
              const std::string & filename = fna.first;
              const UInt & channel = cha.first;
              const DesignCell& cell = getDesignCellFromFilenameAndChannel_(filename, channel);
              cha.second *= scaleFactorFor({cell.fraction_group, channel});
            }
          }
        }
      }
    }
  }

  std::string PeptideAndProteinQuant::getAccession_(
    const set<std::string>& pep_accessions, 
    const map<std::string, std::string>& accession_to_leader) const
  {
    if (accession_to_leader.empty())
    {
      // no info about indistinguishable proteins available
      if (pep_accessions.size() == 1) { return *pep_accessions.begin(); }
    }
    else
    {
      // if all accessions belong to the same group of indistinguishable
      // proteins, return accession of the group leader
      StringList leaders;
      for (auto const & acc : pep_accessions)
      {
        map<std::string, std::string>::const_iterator pos = accession_to_leader.find(acc);
        if (pos != accession_to_leader.end()) leaders.push_back(pos->second);
        // if the protein accession was not found, this is not an error:
        // if there's not enough evidence for a protein, it won't occur in
        // the protXML - so we won't quantify it
      }
      if (leaders.empty()) return "";

      bool all_equal = equal(leaders.begin(), --leaders.end(),
                             ++leaders.begin());
      if (all_equal) return leaders[0];
    }
    OPENMS_LOG_DEBUG << "LEADERS EMPTY: " << endl;
    for (auto const & acc : pep_accessions)
    {
      OPENMS_LOG_DEBUG << acc << endl;
    } 
    return "";
  }


  void PeptideAndProteinQuant::quantifyProteins(const ProteinIdentification& proteins)
  {
    if (pep_quant_.empty())
    {
      OPENMS_LOG_WARN << "Warning: No peptides quantified." << endl;
      return;
    }

    // Reverse index: unmodified peptide -> all pep_quant_ entries (modified peptidoforms)
    // sharing that unmodified sequence. Built once by a single forward pass over pep_quant_.
    // This replaces the previous full rescan of pep_quant_ (with a toUnmodifiedString() per
    // entry) that calculateFileAndChannelLevelProteinAbundances_ performed for every
    // (protein, selected peptide) pair - the dominant O(N_pep^2) cost on large inputs.
    UnmodifiedToEntriesIndex unmod_to_entries;
    for (const auto& pep_q : pep_quant_)
    {
      unmod_to_entries[pep_q.first.toUnmodifiedString()].push_back(&pep_q);
    }

    // none by default; see findPeptidoformsExcludedFromProteins_()
    const ExcludedPeptidoforms excluded = findPeptidoformsExcludedFromProteins_(unmod_to_entries);

    // Phase 1: Transfer peptide data to protein structures
    transferPeptideDataToProteins_(proteins, excluded);

    // Phase 2: Extract and validate parameters
    std::string method = param_.getValue("method");
    Size top_n = param_.getValue("top:N");
    std::string aggregate = param_.getValue("top:aggregate");
    bool include_all = param_.getValue("top:include_all") == "true";
    bool fix_peptides = param_.getValue("consensus:fix_peptides") == "true";

    // Handle iBAQ parameter overrides
    if (method == "iBAQ")
    {
      top_n = 0;
      aggregate = "sum";
    }

    // Phase 3: Process each protein

    // The accession -> group-leader map depends only on @p proteins and is loop-invariant;
    // build it once here instead of rebuilding it inside the per-protein loop (which made
    // this phase O(P^2) in the number of proteins).
    const std::map<std::string, std::string> accession_to_leader = mapAccessionToLeader(proteins);

    for (auto& prot_q : prot_quant_)
    {
      const std::string& accession = prot_q.first;
      const ProteinData& pd = prot_q.second;

      // Calculate PSM counts based on all peptides of a protein (group)
      for (auto const& pep2sa : pd.peptide_psm_counts)
      {
        const SampleAbundances& sas = pep2sa.second;
        for (auto const& sa : sas)
        {
          const Size& sample_id = sa.first;
          const Size& psms = sa.second;
          if (psms > 0)
            prot_q.second.total_distinct_peptides[sample_id]++;
          prot_q.second.total_psm_counts[sample_id] += psms;
        }
      }

      // Check if protein has enough peptides (for statistics)
      if ((top_n > 0) && (prot_q.second.peptide_fraction_group_abundances.size() < top_n))
      {
        stats_.too_few_peptides++;
        if (!include_all)
        {
          continue;
        }
      }

      // Select peptides for quantification
      std::vector<std::string> selected_peptides = selectPeptidesForQuantification_(
          accession, top_n, fix_peptides);

      // Calculate protein abundances
      calculateFractionGroupLevelProteinAbundances_(accession, selected_peptides, aggregate,
                                                    top_n, include_all);

      // accession_to_leader and unmod_to_entries are loop-invariant and computed once before
      // the loop (see above).
      calculateFileAndChannelLevelProteinAbundances_(accession, selected_peptides, aggregate,
                                          top_n, include_all, accession_to_leader, unmod_to_entries,
                                          excluded);

      // Update statistics
      if (prot_q.second.fraction_group_abundances.empty())
      {
        stats_.too_few_peptides++;
      }
      else
      {
        stats_.quant_proteins++;
      }
    }

    // Phase 4: Post-processing
    if (method == "iBAQ")
    {
      performIbaqNormalization_(proteins);
    }
  }


  std::map<std::string, std::string> PeptideAndProteinQuant::mapAccessionToLeader(const OpenMS::ProteinIdentification& proteins) const
  {
    std::map<std::string, std::string> accession_to_leader;
    if (! proteins.getIndistinguishableProteins().empty())
    {
      for (auto const& pg : proteins.getIndistinguishableProteins())
      {
        for (auto const& acc : pg.accessions)
        {
          // each accession should only occur once, but we don't check...
          accession_to_leader[acc] = pg.accessions[0];
        }
      }
    }
    return accession_to_leader;
  }
  void PeptideAndProteinQuant::readQuantData(FeatureMap& features, const ExperimentalDesign& ed)
  {
    updateMembers_(); // clear data
    experimental_design_ = ed; // store experimental design for aggregation
    buildSampleIDLookup_(); // precompute (basename, channel) -> sample lookup

    stats_.n_samples = ed.getNumberOfSamples();
    stats_.n_fractions = 1;
    stats_.n_ms_files = ed.getNumberOfMSFiles();

    stats_.total_features = features.size();

    // For FeatureMap, extract filename from metadata or use default
    std::string filename = "default";
    if (features.metaValueExists("filename"))
    {
      filename = File::stemName(features.getMetaValue("filename").toString());
    }
    else if (!ed.getMSFileSection().empty())
    {
      // Use first MS file from experimental design as fallback
      filename = File::stemName(ed.getMSFileSection()[0].path);
    }

    const FeatureMap& map = features;
    for (const auto & f : map)
    {
      const auto identifications = f.getLinkedIdentifications(map.getIdentificationData());
      if (identifications.empty())
      {
        stats_.blank_features++;
        continue;
      }
       
      countPeptides_(identifications);
      PeptideHit hit = getAnnotation_(identifications);
      FeatureHandle handle(0, f);
      const size_t fraction(1);
      const Int label(1); // Default label for LFQ data
      quantifyFeature_(handle, fraction, filename, hit, label); // updates "stats_.quant_features"
    }
    countPeptides_(map.getUnassignedIdentifications());
    stats_.total_peptides = pep_quant_.size();
    stats_.ambig_features = stats_.total_features - stats_.blank_features -
                            stats_.quant_features;
  }


  void PeptideAndProteinQuant::readQuantData(
    ConsensusMap& consensus, 
    const ExperimentalDesign& ed)
  {
    // TODO check that the file section of the experimental design is compatible with what can be parsed from the consensus map.
    updateMembers_(); // clear data
    experimental_design_ = ed; // store experimental design for aggregation
    buildSampleIDLookup_(); // precompute (basename, channel) -> sample lookup

    if (consensus.empty())
    {
      OPENMS_LOG_ERROR << "Empty consensus map passed to readQuantData." << endl;
      return;
    }

    // n_fractions are also used to initialize enough
    stats_.n_fractions = ed.getNumberOfFractions();
    stats_.n_ms_files = ed.getNumberOfMSFiles();
    stats_.n_samples = ed.getNumberOfSamples();

    OPENMS_LOG_DEBUG << "Reading quant data: " << endl;
    OPENMS_LOG_DEBUG << "  MS files        : " << stats_.n_ms_files << endl;
    OPENMS_LOG_DEBUG << "  Fractions       : " << stats_.n_fractions << endl;
    OPENMS_LOG_DEBUG << "  Samples         : " << stats_.n_samples << endl;

   
    // map filename and label of experimental design to the full experimental design entry for faster lookup
    const auto& ms_section = ed.getMSFileSection();
    using FileAndLabel = std::pair<std::string, UInt>;
    // Pure lookup (only emplace + find below, never iterated), so an unordered map gives
    // O(1) access per consensus feature without affecting output order.
    std::unordered_map<FileAndLabel, ExperimentalDesign::MSFileSectionEntry, FileLabelHash> file_and_label_to_msfile_entry;
    for (const auto& e : ms_section)
    {
      const std::string ed_filename = File::stemName(e.path);
      const FileAndLabel key(ed_filename, e.label);
      const auto [it, inserted] = file_and_label_to_msfile_entry.emplace(key, e);
      if (!inserted &&
          ((it->second.fraction != e.fraction) ||
           (it->second.fraction_group != e.fraction_group) ||
           (it->second.sample != e.sample)))
      {
        throw Exception::MissingInformation(
          __FILE__,
          __LINE__,
          OPENMS_PRETTY_FUNCTION,
          "Ambiguous basename+label mapping in experimental design for '" + ed_filename +
          "' and label '" + StringUtils::toStr(e.label) + "'.");
      }
    }

    // The design may list files that are intentionally absent from this ConsensusMap. QPX builds
    // its quantification units from the column headers, so remember that same set of cells for the
    // protein annotations. Otherwise every absent design file would add an invented zero-valued
    // quantity that the exporter correctly refuses as an extra key.
    quantification_fraction_group_labels_.clear();
    for (const auto& [map_index, header] : consensus.getColumnHeaders())
    {
      (void)map_index;
      const std::string filename = File::stemName(header.filename);
      const UInt label = header.getLabelAsUInt(consensus.getExperimentType());
      auto it = file_and_label_to_msfile_entry.find({filename, label});
      if (it == file_and_label_to_msfile_entry.end())
      {
        throw Exception::MissingInformation(
          __FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "File+Label referenced in consensus header not found in experimental design: "
          + filename + "\t" + StringUtils::toStr(label));
      }
      quantification_fraction_group_labels_.emplace(it->second.fraction_group, label);
    }

    const ConsensusMap& map = consensus;
    for (const auto & c : map)
    {
      stats_.total_features += c.getFeatures().size();

      // count features without id
      const auto identifications = c.getLinkedIdentifications(map.getIdentificationData());
      if (identifications.empty())
      {
        stats_.blank_features += c.getFeatures().size();
        continue;
      }

      countPeptides_(identifications);
      PeptideHit hit = getAnnotation_(identifications);
      for (auto const & f : c.getFeatures())
      {
        //TODO MULTIPLEXED: needs to be adapted for multiplexed experiments
        size_t row = f.getMapIndex();
        const auto& h = consensus.getColumnHeaders().at(row);
        const std::string c_fn = File::stemName(h.filename); // filename according to experimental design in consensus map
        const UInt c_lab = h.getLabelAsUInt(consensus.getExperimentType());

        // find entry in experimental design (ignore extension and folder) that corresponds to current column header entry
        if (auto it = file_and_label_to_msfile_entry.find({c_fn, c_lab}); it != file_and_label_to_msfile_entry.end())
        {
          const size_t fraction = it->second.fraction;
          quantifyFeature_(f, fraction, c_fn, hit, c_lab); // updates "stats_.quant_features"
        }
        else
        {
          throw Exception::MissingInformation(
            __FILE__,
            __LINE__,
            OPENMS_PRETTY_FUNCTION,
            "File+Label referenced in consensus header not found in experimental design: " +
            c_fn + "\t" + StringUtils::toStr(c_lab));
        }
      }
    }
    countPeptides_(map.getUnassignedIdentifications());
    stats_.total_peptides = pep_quant_.size();
    stats_.ambig_features = stats_.total_features - stats_.blank_features -
                            stats_.quant_features;
  }


  void PeptideAndProteinQuant::readQuantData(
    std::vector<ProteinIdentification>& proteins,
    PeptideIdentificationList& peptides,
    const ExperimentalDesign& ed)
  {
    updateMembers_(); // clear data
    experimental_design_ = ed; // store experimental design for aggregation
    buildSampleIDLookup_(); // precompute (basename, channel) -> sample lookup

    stats_.n_samples = ed.getNumberOfSamples();
    stats_.n_fractions = ed.getNumberOfFractions();
    stats_.n_ms_files = ed.getNumberOfMSFiles();

    OPENMS_LOG_DEBUG << "Reading quant data: " << endl;
    OPENMS_LOG_DEBUG << "  MS files        : " << stats_.n_ms_files << endl;
    OPENMS_LOG_DEBUG << "  Fractions       : " << stats_.n_fractions << endl;
    OPENMS_LOG_DEBUG << "  Samples         : " << stats_.n_samples << endl;

    stats_.total_features = peptides.size();
    
    countPeptides_(peptides);

    map<pair<std::string,Size>, std::string> identifier_idmergeidx_to_ms_file;
    for (Size i = 0; i < proteins.size(); ++i)
    {
      StringList ms_files;
      proteins[i].getPrimaryMSRunPath(ms_files);
      if (ms_files.empty()) 
      {
        throw Exception::MissingInformation(
          __FILE__, 
          __LINE__, 
          OPENMS_PRETTY_FUNCTION, 
          "No MS file annotated in protein identification.");
      }
      for (Size s = 0; s < ms_files.size(); ++s)
      {
        identifier_idmergeidx_to_ms_file[{proteins[i].getIdentifier(), s}] = ms_files[s];
      }

      OPENMS_LOG_DEBUG << "  run index : MS file " << i << " : " << ListUtils::concatenate(ms_files, ", ") << endl;
    }

    for (auto & p : peptides)
    {
      if (p.getHits().empty()) { continue; }
      // Origin file index within a merged ID run, annotated by IDMerger as
      // Constants::UserParam::ID_MERGE_INDEX ("id_merge_index"). Falls back to 0
      // for unmerged input (single primary MS run path).
      Size id_merge_idx = (Size)p.getMetaValue(Constants::UserParam::ID_MERGE_INDEX, 0);
      const PeptideHit& hit = p.getHits()[0];

      // don't quantify decoys
      if (hit.isDecoy()) continue;

      stats_.quant_features++;
      const AASequence& seq = hit.getSequence();
      const std::string& ms_file_path = identifier_idmergeidx_to_ms_file[{p.getIdentifier(),id_merge_idx}];

      // determine sample and fraction by MS file name (stored in protein identification)
      const ExperimentalDesign::MSFileSection& run_section = ed.getMSFileSection();
      auto row = find_if(begin(run_section), end(run_section), 
        [&ms_file_path](const ExperimentalDesign::MSFileSectionEntry& r)
          { 
            return File::basename(r.path) == File::basename(ms_file_path); 
          });

      if (row == end(run_section))
      {
        OPENMS_LOG_ERROR << "MS file: " << ms_file_path << " not found in experimental design." << endl;
        for (const auto& r : run_section)
        {
          OPENMS_LOG_ERROR << r.path << endl;
        }
        throw Exception::MissingInformation(
          __FILE__, 
          __LINE__, 
          OPENMS_PRETTY_FUNCTION, 
          "MS file annotated in protein identification doesn't match any in the experimental design.");
      }

      size_t fraction = row->fraction;
      std::string filename = File::stemName(ms_file_path);
      Int label = row->label; // Use label from experimental design

      // count peptides in the different fractions, filenames, charge states, and channels
      pep_quant_[seq].abundances[fraction][filename][hit.getCharge()][label] += 1;
    }
    stats_.total_peptides = pep_quant_.size();
  }


  void PeptideAndProteinQuant::readQuantData(const IdentificationData& identifications, const ExperimentalDesign& ed)
  {
    updateMembers_(); // clear data
    experimental_design_ = ed; // store experimental design for aggregation
    buildSampleIDLookup_(); // precompute (basename, channel) -> sample lookup

    stats_.n_samples = ed.getNumberOfSamples();
    stats_.n_fractions = ed.getNumberOfFractions();
    stats_.n_ms_files = ed.getNumberOfMSFiles();

    // every identification with all its matches, and the MS file it comes from
    std::vector<IdentificationData::QueryMatches> all;
    std::vector<std::string> ms_files;
    for (const auto& run : identifications.getRuns())
    {
      const StringList files = IdentificationDataAdapter::legacyFiles(run);
      if (files.empty())
      {
        throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "No MS file annotated in identification run '" + run.getIdentifier() + "'.");
      }
      OPENMS_LOG_DEBUG << "  run " << run.getIdentifier() << " : MS file(s) " << ListUtils::concatenate(files, ", ") << endl;
      for (const auto& source : run.getSources())
      {
        for (const auto& query : source.identifications)
        {
          IdentificationData::QueryMatches identification {&run, &query, {}};
          for (const auto& match : query.getMatches()) identification.matches.push_back(&match);
          all.push_back(std::move(identification));
          // a file that is not known: the first file of the run, as for a peptide identification without 'id_merge_index'
          ms_files.push_back(source.file.path.empty() ? files.front() : source.file.path);
        }
      }
    }

    stats_.total_features = all.size();
    countPeptides_(all);

    const ExperimentalDesign::MSFileSection& run_section = ed.getMSFileSection();
    for (Size i = 0; i < all.size(); ++i)
    {
      const auto* best = all[i].getBestMatch();
      if (best == nullptr) continue;

      // don't quantify decoys
      if (best->target_decoy == IdentificationData::TargetDecoy::DECOY) continue;

      stats_.quant_features++;
      const std::string& ms_file_path = ms_files[i];

      // determine sample and fraction by MS file name
      auto row = find_if(begin(run_section), end(run_section),
        [&ms_file_path](const ExperimentalDesign::MSFileSectionEntry& r) { return File::basename(r.path) == File::basename(ms_file_path); });
      if (row == end(run_section))
      {
        OPENMS_LOG_ERROR << "MS file: " << ms_file_path << " not found in experimental design." << endl;
        for (const auto& r : run_section)
        {
          OPENMS_LOG_ERROR << r.path << endl;
        }
        throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                            "MS file annotated in identification run doesn't match any in the experimental design.");
      }

      // count peptides in the different fractions, filenames, charge states, and channels
      pep_quant_[AASequence::fromString(best->representation)].abundances[row->fraction][File::stemName(ms_file_path)][best->charge][row->label] += 1;
    }
    stats_.total_peptides = pep_quant_.size();
  }


  void PeptideAndProteinQuant::updateMembers_()
  {
    // An empty iBAQ length range is a configuration error: reject it when the parameters are set,
    // not only after a whole quantification has run. ('ibaq:max_length' 0 means "no limit".)
    const Size ibaq_min_length = param_.getValue("ibaq:min_length");
    const Size ibaq_max_length = param_.getValue("ibaq:max_length");
    if ((ibaq_max_length != 0) && (ibaq_max_length < ibaq_min_length))
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "'ibaq:max_length' (" + std::to_string(ibaq_max_length) + ") must be 0 (no limit) or at least 'ibaq:min_length' (" +
        std::to_string(ibaq_min_length) + ").");
    }

    // reset everything:
    stats_ = Statistics();
    pep_quant_.clear();
    best_charge_by_peptidoform_.clear();
    prot_quant_.clear();
    design_cell_lookup_.clear();
    quantification_fraction_group_labels_.clear();
  }


  const PeptideAndProteinQuant::Statistics&
  PeptideAndProteinQuant::getStatistics()
  {
    return stats_;
  }


  const PeptideAndProteinQuant::PeptideQuant&
  PeptideAndProteinQuant::getPeptideResults()
  {
    return pep_quant_;
  }


  const PeptideAndProteinQuant::ProteinQuant&
  PeptideAndProteinQuant::getProteinResults()
  {
    return prot_quant_;
  }

  namespace
  {
    /**
      @brief The group's data array named @p name, appended if absent, and emptied

      The annotations used to be written by resizing each container to a fixed length and addressing
      slots by index. That truncated whatever another annotator had appended -- the channel-ratio
      arrays of MS1LabeledRatioQuantifier, for instance -- and, since resize() shrinks without
      clearing, a second annotation pass appended to values still holding what was read from file,
      which the QPX writers then reject as a repeated (fraction group, label) key. It also relied on
      ConsensusXMLHandler placing non-canonical names in the expected slots, which it does only
      because those names happen to sort that way.

      Appending invalidates references into the container, so a caller must create every array it
      needs before taking a reference to any of them.
    */
    template <typename ArraysT>
    typename ArraysT::value_type& clearedArrayByName(ArraysT& arrays, const std::string& name)
    {
      auto it = getDataArrayByName(arrays, name);
      if (it == arrays.end())
      {
        arrays.emplace_back();
        arrays.back().setName(name);
        return arrays.back();
      }
      it->clear();
      return *it;
    }

    /// The arrays annotateQuantificationsToProteins() writes on a protein group, by container, in
    /// the order the consensusXML writer emits them in.
    const std::array<const char*, 4> QUANT_FLOAT_ARRAYS = {"psm_count", "distinct_peptides", "file_channel_level_abundance", "fraction_group_level_abundance"};
    const std::array<const char*, 4> QUANT_INTEGER_ARRAYS = {"file_channel_level_channel", "file_level_psm_count", "fraction_group_level_fraction_group", "fraction_group_level_label"};
    const std::array<const char*, 2> QUANT_STRING_ARRAYS = {"file_channel_level_filename", "file_level_filename"};

    /// Sample-level abundance array of a grain that is no longer written. Files of older versions
    /// still carry it and the mzTab and QPX exporters still look for it, so it is removed with the
    /// arrays above - but it is not one of them, because that list is also what gets created.
    const std::array<const char*, 1> LEGACY_QUANT_FLOAT_ARRAYS = {"abundances"};

    /// Remove (not merely empty) the data arrays named @p names; arrays of other names are kept.
    template <typename ArraysT, typename NamesT>
    void removeArraysByName(ArraysT& arrays, const NamesT& names)
    {
      std::erase_if(arrays, [&names](const typename ArraysT::value_type& data_array)
      {
        return std::find(names.begin(), names.end(), data_array.getName()) != names.end();
      });
    }
  } // namespace

  void PeptideAndProteinQuant::annotateQuantificationsToProteins(
    const ProteinQuant& protein_quants,
    ProteinIdentification& proteins,
    bool remove_unquantified)
  {
    // read experimental design as it is needed to annotate quantities in the correct order
    ExperimentalDesign::MSFileSection msfile_section = experimental_design_.getMSFileSection();

    // number of labels/channels is constant across the design; compute once
    // (getNumberOfLabels() scans the whole MS file section on every call).
    const Size n_labels = experimental_design_.getNumberOfLabels();

    // Extract the Spectra Filepath column from the design
    map<UInt64, map<UInt64, std::string>> design_group_fraction_filename;
    for (ExperimentalDesign::MSFileSectionEntry const& f : msfile_section)
    {
      const std::string fn = File::stemName(f.path);
      design_group_fraction_filename[f.fraction_group][f.fraction] = fn;
    }

    auto & id_groups = proteins.getIndistinguishableProteins();

    // No group keeps the quantities of an earlier annotation. The protein groups of a consensusXML
    // written by a workflow carry them, and the exporters write every array of a group: a protein
    // that is not quantified now (e.g. because of 'top:N') would be reported with the abundances
    // it had then, and a quantified one would keep the sample-level array of an older file next
    // to its new values. The arrays are removed rather than emptied, so that a group without
    // quantities carries no quantity array at all. Arrays of other annotators (other names) are
    // not touched.
    for (auto& g : id_groups)
    {
      removeArraysByName(g.getFloatDataArrays(), QUANT_FLOAT_ARRAYS);
      removeArraysByName(g.getFloatDataArrays(), LEGACY_QUANT_FLOAT_ARRAYS);
      removeArraysByName(g.getIntegerDataArrays(), QUANT_INTEGER_ARRAYS);
      removeArraysByName(g.getStringDataArrays(), QUANT_STRING_ARRAYS);
    }

    // Build an accession -> protein-group index once. Previously the group for each
    // quantified protein was located with a linear std::find_if over all groups, making
    // annotation O(#quantified_proteins * #groups). For each accession we keep the FIRST
    // group (in id_groups order) that contains it, matching the previous find_if semantics.
    std::map<std::string, ProteinIdentification::ProteinGroup*> accession_to_group;
    for (auto & g : id_groups)
    {
      for (const auto & a : g.accessions)
      {
        accession_to_group.emplace(a, &g);
      }
    }

    for (const auto& q : protein_quants)
    {
      // accession of quantified protein(group)
      const std::string & acc = q.first;

      if (q.second.fraction_group_abundances.empty())
      {
        //TODO maybe just count the number of unquantifiable proteins and report that?
        OPENMS_LOG_DEBUG << "Protein " << acc << " not quantified." << endl;
        continue;
      } // not quantified
 
      // retrieve protein group with accession "acc" via the precomputed index
      auto group_it = accession_to_group.find(acc);

      if (group_it != accession_to_group.end())
      {
        ProteinIdentification::ProteinGroup* id_group = group_it->second;
        const SampleAbundances& total_psm_counts = q.second.total_psm_counts;
        const SampleAbundances& total_distinct_peptides = q.second.total_distinct_peptides;
        const auto& file_level_psm_counts = q.second.file_level_psm_counts;
      
        // Protein abundances are reported only at (fraction group, label) assay grain. Every
        // quantity array is named; the explicit assay arrays also gate mzTab and QPX output.
        //
        // Created here, all of them, before any reference is taken below: clearedArrayByName() may
        // append, which would invalidate a reference taken earlier. The order is the order the
        // consensusXML writer emits them in, which is not the order they are filled in below.
        for (const char* name : QUANT_FLOAT_ARRAYS) { clearedArrayByName(id_group->getFloatDataArrays(), name); }
        for (const char* name : QUANT_INTEGER_ARRAYS) { clearedArrayByName(id_group->getIntegerDataArrays(), name); }
        for (const char* name : QUANT_STRING_ARRAYS) { clearedArrayByName(id_group->getStringDataArrays(), name); }
        
        // Spectral-count metadata remains sample-indexed independently of abundance grain. Do not
        // pre-size these arrays: psm_counts currently has no producer, and an empty array round
        // trips without needing the removed sample-abundance array as a length anchor.
        auto& psm_counts = *getDataArrayByName(id_group->getFloatDataArrays(), "psm_count");

        auto& peptide_counts = *getDataArrayByName(id_group->getFloatDataArrays(), "distinct_peptides");

        for (auto const & s : total_psm_counts)
        {
          if (psm_counts.size() <= s.first) { psm_counts.resize(s.first + 1, 0.0f); }
          psm_counts[s.first] = (float) s.second;
        }
        for (auto const & s : total_distinct_peptides)
        {
          if (peptide_counts.size() <= s.first) { peptide_counts.resize(s.first + 1, 0.0f); }
          peptide_counts[s.first] = (float) s.second;
        }

        // QPX 1.1 protein-group quantities are keyed by the exact OpenMS fraction_group and
        // label. Materialize every cell represented by the quantification input in deterministic
        // order, using zero for a quantified protein without sufficient evidence in that cell just
        // as other table writers do for an absent assay result.
        auto& fraction_group_level_abundance = *getDataArrayByName(id_group->getFloatDataArrays(), "fraction_group_level_abundance");
        auto& fraction_group_level_fraction_group = *getDataArrayByName(id_group->getIntegerDataArrays(), "fraction_group_level_fraction_group");
        auto& fraction_group_level_label = *getDataArrayByName(id_group->getIntegerDataArrays(), "fraction_group_level_label");
        for (const auto& [fraction_group, label] : quantification_fraction_group_labels_)
        {
          double abundance = 0.0;
          if (auto group_it = q.second.fraction_group_abundances.find(fraction_group);
              group_it != q.second.fraction_group_abundances.end())
          {
            if (auto label_it = group_it->second.find(label); label_it != group_it->second.end())
            {
              abundance = label_it->second;
            }
          }
          fraction_group_level_abundance.push_back(static_cast<float>(abundance));
          fraction_group_level_fraction_group.push_back(static_cast<Int>(fraction_group));
          fraction_group_level_label.push_back(static_cast<Int>(label));
        }

        // Add file/channel level abundances
        auto& file_channel_level_abundance = *getDataArrayByName(id_group->getFloatDataArrays(), "file_channel_level_abundance");
        auto& file_channel_level_filename = *getDataArrayByName(id_group->getStringDataArrays(), "file_channel_level_filename");
        auto& file_channel_level_channel = *getDataArrayByName(id_group->getIntegerDataArrays(), "file_channel_level_channel");
     

        // We loop over the filenames in the design file, as this is the order we expect in the output.
        for (const auto& [group_id, fraction_to_filename_map] : design_group_fraction_filename)
        {
          // design_filename is already stripped of path and extension (see above). Stripping it
          // again would cut a dotted stem ("run.v2") short and miss the quantified file.
          for (const auto& [fraction, design_filename] : fraction_to_filename_map)
          {
            #ifdef DEBUG_PROTEINQUANTIFIER
            std::cout 
              << "Experimental design: fraction group: " << group_id 
              << ", filename: '" << design_filename
              << "', fraction: " << fraction
              << " of the experimental design." << std::endl;
            #endif

            // for each file in the design, fill the channels quantity
            for (Size c = 1; c <= n_labels; ++c) // label/channel numbers are 1-based
            {
              double channel_abundance{};

              const auto& filename_to_channel_map = q.second.channel_level_abundances;

              if (auto file_level_it = filename_to_channel_map.find(design_filename); 
                file_level_it != filename_to_channel_map.end())
              {
                if (file_level_it->second.contains(0)) throw Exception::MissingInformation(
                  __FILE__, 
                  __LINE__, 
                  OPENMS_PRETTY_FUNCTION, 
                  "Channel found that should not exist.");

                // Found the file, now search for the channel
                if (auto channel_it = file_level_it->second.find(c);
                    channel_it != file_level_it->second.end())
                {
                  channel_abundance = channel_it->second;
                }
              }

              file_channel_level_abundance.push_back(channel_abundance);
              file_channel_level_filename.push_back(design_filename);
              file_channel_level_channel.push_back(c);
         
              #if DEBUG_PEPTIDEANDPROTEINQUANT
              std::cout << "DEBUG: Adding abundance for protein to meta value " << acc
                        << " filename " << design_filename
                        << " channel " << c
                        << ": " << channel_abundance << endl;
              #endif

            }    
          }
        }

        // Add file level PSM counts
        auto& file_level_psm_count = *getDataArrayByName(id_group->getIntegerDataArrays(), "file_level_psm_count");
        auto& file_level_filename = *getDataArrayByName(id_group->getStringDataArrays(), "file_level_filename");

        for (const auto& filename : file_level_psm_counts)
        {
          file_level_psm_count.push_back((int)filename.second);
          file_level_filename.push_back(filename.first);
        }
      }
      else
      {
        throw Exception::MissingInformation(
          __FILE__, 
          __LINE__, 
          OPENMS_PRETTY_FUNCTION, 
          "Protein group quantified that is not present in inference data.");
      } 
    }

    if (remove_unquantified)
    {
      // remove all protein groups that have not been quantified. They are recognized by carrying
      // no float array; with the quantities of earlier annotations removed above, a group that was
      // quantified in an earlier run only no longer passes as quantified.
      auto notQuantified = [] (const ProteinIdentification::ProteinGroup& g)->bool { return g.getFloatDataArrays().empty(); };
      id_groups.erase(
          remove_if(id_groups.begin(), id_groups.end(), notQuantified),
          id_groups.end());
    }
  } 


  PeptideAndProteinQuant::ExcludedPeptidoforms PeptideAndProteinQuant::findPeptidoformsExcludedFromProteins_(
    const UnmodifiedToEntriesIndex& unmod_to_entries) const
  {
    ExcludedPeptidoforms excluded;

    const std::vector<std::string> names = param_.getValue("modifications:exclude").toStringVector();
    if (names.empty()) { return excluded; } // the default: every peptidoform contributes

    const std::set<std::string> modifications(names.begin(), names.end());
    const bool exclude_counterparts = param_.getValue("modifications:exclude_counterparts") == "true";

    // The index holds the forms of each peptide sequence together. Its iteration order is
    // unspecified, but only a set and a count are filled here.
    Size n_modified = 0; // peptidoforms that carry a listed modification themselves
    for (const auto& [unmodified, forms] : unmod_to_entries)
    {
      (void)unmodified;
      Size n_carrying = 0;
      for (const PeptideQuant::value_type* form : forms)
      {
        if (!IDFilter::hasMatchingModification(form->first, modifications)) { continue; }
        ++n_carrying;
        if (!exclude_counterparts) { excluded.insert(form); }
      }
      // with the counterparts: every form of the peptide sequence, the unmodified one included
      if (exclude_counterparts && (n_carrying > 0)) { excluded.insert(forms.begin(), forms.end()); }
      n_modified += n_carrying;
    }

    if (n_modified == 0)
    {
      // Not an error - the data may simply not contain the modification - but worth a warning: names
      // are matched exactly, so e.g. 'Acetyl (Protein N-term)' does not match 'Acetyl (N-term)'.
      OPENMS_LOG_WARN << "Warning: no peptide form carries a modification listed in 'modifications:exclude' ("
                      << ListUtils::concatenate(names, ", ") << "). Nothing is left out of the protein quantification." << endl;
    }
    else
    {
      OPENMS_LOG_INFO << "Protein quantification ('modifications:exclude'): left out " << excluded.size() << " of "
                      << pep_quant_.size() << " peptide forms (with a listed modification: " << n_modified
                      << ", other forms of the same peptide sequences: " << (excluded.size() - n_modified) << ")." << endl;
    }

    return excluded;
  }

  void PeptideAndProteinQuant::transferPeptideDataToProteins_(const ProteinIdentification& proteins,
                                                              const ExcludedPeptidoforms& excluded)
  {
    // if information about (indistinguishable) protein groups is available, map
    // each accession to the accession of the leader of its group of proteins:
    map<std::string, std::string> accession_to_leader = mapAccessionToLeader(proteins);

    bool contains_accessions{ false}; // flag to check if any accessions were found

    for (auto const& pep_q : pep_quant_)
    {
      std::string leader_accession = getAccession_(pep_q.second.accessions, accession_to_leader);
      OPENMS_LOG_DEBUG << "Peptide id mapped to leader: " << leader_accession << endl;

      // not enough evidence or mapping to multiple groups
      if (leader_accession.empty())
        continue;

      contains_accessions = true;
      // proteotypic peptide
      const std::string peptide = pep_q.first.toUnmodifiedString();

      prot_quant_[leader_accession].psm_count += pep_q.second.psm_count; // total PSM count for this group of proteins (represented by the leader accession)

      // Transfer assay abundances and counts from peptides to proteins, summing modified
      // peptidoforms into their unmodified peptide sequence. A peptidoform that
      // 'modifications:exclude' leaves out contributes no abundance, so a peptide all of whose
      // forms are left out never becomes a key of peptide_fraction_group_abundances: it is not
      // selected, not counted towards 'top:N' and not part of any protein quantity. Its
      // identification evidence (the PSM counts above and below) is deliberately kept.
      if (!excluded.contains(&pep_q))
      {
        for (const auto& [fraction_group, label_abundances] : pep_q.second.fraction_group_abundances)
        {
          for (const auto& [label, abundance] : label_abundances)
          {
            prot_quant_[leader_accession]
              .peptide_fraction_group_abundances[peptide][fraction_group][label] += abundance;
          }
        }
      }

      for (auto const& sta : pep_q.second.total_psm_counts)
      {
        prot_quant_[leader_accession].peptide_psm_counts[peptide][sta.first] += sta.second;
      }

      // NOTE: channel_level_abundances is deliberately NOT filled here. It is a finer
      // (file, channel) quantity and is owned exclusively by
      // calculateFileAndChannelLevelProteinAbundances_(). Pre-filling it with a raw sum over all
      // peptides/peptidoforms/charges left that unaggregated sum in the output whenever the
      // aggregation step later declined to quantify a cell (too few peptides for top:N).

      // transfer detailed PSM counts from peptide to protein
      for (auto const& fraction : pep_q.second.psm_counts)
      {
        for (auto const& filename : fraction.second)
        {
          for (auto const& charge : filename.second)
          {
            prot_quant_[leader_accession].file_level_psm_counts[filename.first] += (UInt)charge.second;
          }
        }
      }
    }
  
    if (!contains_accessions)
    {
      OPENMS_LOG_FATAL_ERROR << "No protein matches found, cannot quantify proteins." << endl;
      throw Exception::MissingInformation(
        __FILE__,
        __LINE__,
        OPENMS_PRETTY_FUNCTION,
        "No protein matches found, cannot quantify proteins.");
    }
  }

  Size PeptideAndProteinQuant::countQuantifiedAssays_(const FractionGroupAbundances& abundances)
  {
    Size n_quantified = 0;
    for (const auto& [fraction_group, label_abundances] : abundances)
    {
      (void)fraction_group;
      for (const auto& label_abundance : label_abundances)
      {
        if (label_abundance.second > 0.0) { ++n_quantified; }
      }
    }
    return n_quantified;
  }

  std::vector<std::string> PeptideAndProteinQuant::selectPeptidesForQuantification_(const std::string& protein_accession,
                                                                              Size top_n,
                                                                              bool fix_peptides)
  {
    std::vector<std::string> peptides;
    
    auto prot_it = prot_quant_.find(protein_accession);
    if (prot_it == prot_quant_.end())
    {
      return peptides; // empty vector
    }
    
    const ProteinData& pd = prot_it->second;

    if (fix_peptides && (top_n == 0))
    {
      // consider all peptides that occur in every assay:
      for (const auto& ab : pd.peptide_fraction_group_abundances)
      {
        if (countQuantifiedAssays_(ab.second) == quantification_fraction_group_labels_.size())
        {
          peptides.push_back(ab.first);
        }
      }
    }
    else if (fix_peptides && (top_n > 0) && (pd.peptide_fraction_group_abundances.size() > top_n))
    {
      orderBest_(pd.peptide_fraction_group_abundances, peptides);
      // Truncate, never pad: the guard above counts every entry, while orderBest_ drops those with
      // no positive abundance, so fewer than 'top_n' names can come back and resize() would append
      // empty ones.
      peptides.resize(std::min(top_n, peptides.size()));
    }
    else
    {
      // consider all peptides of the protein:
      for (const auto& ab : pd.peptide_fraction_group_abundances)
      {
        peptides.push_back(ab.first);
      }
    }

    return peptides;
  }

  double PeptideAndProteinQuant::aggregateAbundances_(const std::vector<double>& abundances,
                                                     const std::string& method) const
  {
    if (abundances.empty())
    {
      return 0.0;
    }

    if (method == "median")
    {
      std::vector<double> sorted_abundances = abundances; // make a copy for sorting
      return Math::median(sorted_abundances.begin(), sorted_abundances.end());
    }
    else if (method == "mean")
    {
      return Math::mean(abundances.begin(), abundances.end());
    }
    else if (method == "weighted_mean")
    {
      double sum_intensities = 0;
      double sum_intensities_squared = 0;
      for (auto const& intensity : abundances)
      {
        sum_intensities += intensity;
        sum_intensities_squared += intensity * intensity;
      }
      return sum_intensities_squared / sum_intensities;
    }
    else // "sum"
    {
      return Math::sum(abundances.begin(), abundances.end());
    }
  }

  void PeptideAndProteinQuant::calculateFractionGroupLevelProteinAbundances_(
    const std::string& protein_accession,
    const std::vector<std::string>& selected_peptides,
    const std::string& aggregate_method,
    Size top_n,
    bool include_all)
  {
    auto prot_it = prot_quant_.find(protein_accession);
    if (prot_it == prot_quant_.end())
    {
      return;
    }

    ProteinData& pd = prot_it->second;
    std::map<std::pair<UInt, UInt>, DoubleList> abundances;
    for (const auto& peptide : selected_peptides)
    {
      auto peptide_it = pd.peptide_fraction_group_abundances.find(peptide);
      if (peptide_it == pd.peptide_fraction_group_abundances.end())
      {
        continue;
      }
      for (const auto& [fraction_group, label_abundances] : peptide_it->second)
      {
        for (const auto& [label, abundance] : label_abundances)
        {
          // Touch the cell even where the peptide was not detected, so a cell whose peptides were
          // all undetected still reports zero rather than dropping out. Only measurements become
          // values: an abundance stored as 0.0 is "not detected" - IsobaricChannelExtractor writes
          // a reporter it could not find (or one below 'min_reporter_intensity') as 0.0 and
          // inserts the handle anyway - so counting it here would let undetected peptides satisfy
          // the 'top_n' gate and drag a median or mean of the cell towards zero. Same rule as
          // calculateFileAndChannelLevelProteinAbundances_() and normalizePeptides_().
          DoubleList& cell = abundances[{fraction_group, label}];
          if (abundance > 0.0) { cell.push_back(abundance); }
        }
      }
    }

    for (auto& [unit_label, values] : abundances)
    {
      // Detected abundances only; empty means every peptide of this cell was undetected. That is
      // not the same as "no peptide reached this cell" - such a cell has no key at all - so it is
      // deliberately not skipped: the gate below drops it when 'top_n' peptides are required, and
      // aggregateAbundances_() renders it as 0.0 otherwise.
      if (!include_all && top_n > 0 && values.size() < top_n)
      {
        continue;
      }
      if (top_n > 0 && values.size() > top_n)
      {
        std::sort(values.begin(), values.end(), std::greater<double>());
        values.resize(top_n);
      }
      pd.fraction_group_abundances[unit_label.first][unit_label.second] =
        aggregateAbundances_(values, aggregate_method);
    }
  }

  void PeptideAndProteinQuant::calculateFileAndChannelLevelProteinAbundances_(const std::string& protein_accession,
                                                                  const std::vector<std::string>& selected_peptides,
                                                                  const std::string& aggregate_method,
                                                                  Size top_n,
                                                                  bool include_all,
                                                                  const std::map<std::string, std::string>& accession_to_leader,
                                                                  const UnmodifiedToEntriesIndex& unmod_to_entries,
                                                                  const ExcludedPeptidoforms& excluded)
  {
    auto prot_it = prot_quant_.find(protein_accession);
    if ( prot_it == prot_quant_.end())
    {
      return;
    }

    ProteinData& pd = prot_it->second;
    const bool select_best_charge = param_.getValue("best_charge") == "true";

    // Granularity note: an assay spans every fraction file of one fraction group at one label.
    // The cells computed here are per (file, channel), i.e. one assay maps to N cells, and both
    // peptide selection and aggregation below are applied PER FILE. That is deliberate - these
    // are per-file values - but it means:
    //   - the cells only decompose the assay value for top_n == 0 with aggregate == "sum";
    //     top-N/median/mean/weighted_mean do not commute with aggregation across fractions;
    //   - the "at least top_n peptides" requirement is enforced per file, which is much
    //     stricter than the assay-level rule for fractionated data: a protein quantified at
    //     the assay level can have ALL of its cells dropped because no single fraction
    //     contains top_n peptides.
    // organize detailed abundances by (fraction, filename, channel) combinations
    map<tuple<Int, std::string, UInt>, DoubleList> channel_level_abundances_for_selected_peptides;
    
    // collect detailed abundances from selected peptides
    for (const auto& pep : selected_peptides)    // for all selected peptides
    {
      // Look up all modified peptidoforms sharing this unmodified sequence via the
      // precomputed index.
      auto idx_it = unmod_to_entries.find(pep);
      if (idx_it == unmod_to_entries.end()) { continue; }

      // Contribute exactly ONE value per selected peptide and (fraction, file, channel)
      // cell, summed over all matching peptidoforms. By default all charge states contribute;
      // with 'best_charge', each peptidoform contributes only the charge selected
      // before normalization. This mirrors its assay-level abundance and makes 'top_n' count
      // peptides rather than letting peptidoforms or charge states occupy separate top-N slots.
      map<tuple<Int, std::string, UInt>, double> abundances_of_peptide;

      for (const auto* pep_q_ptr : idx_it->second)
      {
        // Left out by 'modifications:exclude' - the same entries the assay level skipped in
        // transferPeptideDataToProteins_().
        if (excluded.contains(pep_q_ptr)) { continue; }

        const auto& pep_q_check = *pep_q_ptr;
        std::string check_accession = getAccession_(pep_q_check.second.accessions, accession_to_leader);
        if (check_accession != protein_accession) { continue; } // peptidoform of another protein

        const Int* selected_charge = nullptr;
        if (select_best_charge)
        {
          auto selected_it = best_charge_by_peptidoform_.find(pep_q_check.first);
          if (selected_it == best_charge_by_peptidoform_.end()) { continue; }
          selected_charge = &selected_it->second;
        }

        for (auto const& fraction : pep_q_check.second.abundances)
        {
          for (auto const& filename : fraction.second)
          {
            for (auto const& charge : filename.second)
            {
              if (selected_charge != nullptr && charge.first != *selected_charge) { continue; }
              for (auto const& channel : charge.second)
              {
                abundances_of_peptide[make_tuple(fraction.first, filename.first, channel.first)] += channel.second;

                #ifdef DEBUG_PEPTIDEANDPROTEINQUANT
                std::cout << "DEBUG: Adding abundance for leader " << check_accession
                          << pep
                          << " fraction " << fraction.first
                          << " filename " << filename.first
                          << " charge " << charge.first
                          << " channel " << channel.first
                          << ": " << channel.second << endl;
                #endif
              }
            }
          }
        }
      }

      for (auto const& [key, abundance] : abundances_of_peptide)
      {
        // Touch the cell even where the peptide was not detected, so a cell whose peptides were
        // all undetected still reports zero rather than dropping out of the parallel
        // (filename, channel, abundance) arrays. Only measurements become values: an abundance
        // stored as 0.0 is "not detected" - IsobaricChannelExtractor writes a reporter it could
        // not find (or one below 'min_reporter_intensity') as 0.0 and inserts the handle anyway -
        // so counting it here would let undetected peptides satisfy the per-file 'top_n' gate and
        // drag a median or mean of the cell towards zero. Same rule as the assay-level
        // aggregation and normalizePeptides_().
        DoubleList& cell = channel_level_abundances_for_selected_peptides[key];
        if (abundance > 0.0) { cell.push_back(abundance); }
      }
    }
    
    // now aggregate using the same aggregation method
    for (auto& detailed_ab : channel_level_abundances_for_selected_peptides)
    {
      const auto& selected_peptide = detailed_ab.first;
      std::string filename = get<1>(selected_peptide);
      UInt channel = get<2>(selected_peptide);
      
      // Detected abundances only; empty means every peptide of this cell was undetected. That is
      // not the same as "no peptide reached this cell" - such a cell has no key at all - so it is
      // deliberately not skipped here: the gate below drops it when 'top_n' peptides are
      // required, and aggregateAbundances_() renders it as 0.0 otherwise.
      DoubleList& all_abundances = detailed_ab.second;

      // check if we have enough detected peptides for this detailed key
      if (!include_all && (top_n > 0) && (all_abundances.size() < top_n))
      {
        continue;
      }
      
      // if we have more than "top", reduce to the top ones
      if ((top_n > 0) && (all_abundances.size() > top_n))
      {
        // sort descending:
        sort(all_abundances.begin(), all_abundances.end(), greater<double>());
        all_abundances.resize(top_n); // remove all but best N values
      }
      
      double abundance_result = aggregateAbundances_(all_abundances, aggregate_method);

      // store the aggregated result in channel_level_abundances
      pd.channel_level_abundances[filename][channel] = abundance_result;
      #ifdef DEBUG_PEPTIDEANDPROTEINQUANT
      Int fraction = get<0>(selected_peptide);
      auto leader_it = accession_to_leader.find(protein_accession);
      const std::string& leader_accession = (leader_it != accession_to_leader.end()) ? leader_it->second : protein_accession;
      std::cout << "DEBUG: Protein " << protein_accession
                << " leader " << leader_accession
                << " fraction " << fraction
                << " filename " << filename
                << " channel " << channel
                << ": " << abundance_result << endl;
      #endif
    }
  }

  void PeptideAndProteinQuant::performIbaqNormalization_(const ProteinIdentification& proteins)
  {
    // The divisor is the number of theoretically observable peptides of the protein sequence,
    // independent of the data. A peptide that 'modifications:exclude' leaves out is still
    // theoretically observable; it counts like a peptide that was not detected.
    // As in the original definition (Schwanhaeusser et al., Nature 2011), these are the fully
    // tryptic peptides without missed cleavages (the defaults of EnzymaticDigestion) within a
    // length range, by default 6 to 30 amino acids. (The range was validated in updateMembers_().)
    const Size min_length = param_.getValue("ibaq:min_length");
    const Size max_length = param_.getValue("ibaq:max_length"); // 0: no limit

    // A protein without an iBAQ value leaves the results. quantifyProteins() has already counted it
    // as quantified if it has abundances, so the statistics have to forget it again.
    auto remove_protein = [this](const std::string& accession)
    {
      auto it = prot_quant_.find(accession);
      if (!it->second.fraction_group_abundances.empty() && (stats_.quant_proteins > 0))
      {
        --stats_.quant_proteins;
      }
      prot_quant_.erase(it);
    };

    // Every quantified protein needs its sequence, from its hit in @p proteins. The loop runs over the
    // results, not over the hits: a protein without a hit (e.g. when no protein inference results were
    // given at all) must not keep its summed abundance under the name iBAQ.
    std::unordered_map<std::string, const std::string*> sequence_of; // accession -> sequence
    for (const auto& hit : proteins.getHits())
    {
      sequence_of.emplace(hit.getAccession(), &hit.getSequence());
    }
    // without any hit, one warning instead of one per protein
    const bool warn_each_missing_sequence = !sequence_of.empty();
    if (!warn_each_missing_sequence && !prot_quant_.empty())
    {
      OPENMS_LOG_WARN << "iBAQ needs the protein sequences, but no protein hits (e.g. protein inference results) "
                      << "were given: none of the " << prot_quant_.size() << " proteins can be quantified!" << endl;
    }

    EnzymaticDigestion digest{};
    std::vector<std::string> to_remove;
    for (auto& [accession, pd] : prot_quant_)
    {
      const auto seq_it = sequence_of.find(accession);
      if ((seq_it == sequence_of.end()) || seq_it->second->empty())
      {
        if (warn_each_missing_sequence)
        {
          OPENMS_LOG_WARN << "Removed " << accession << ", no protein sequence found!" << endl;
        }
        to_remove.push_back(accession);
        continue;
      }
      std::vector<std::string_view> peptides {};
      digest.digestUnmodified(*seq_it->second, peptides, min_length, max_length);
      if (peptides.empty())
      {
        // the divisor would be 0: iBAQ is not defined for this protein
        OPENMS_LOG_WARN << "Removed " << accession << ", its sequence has no theoretically observable peptide "
                        << "(fully tryptic, length " << min_length << " to "
                        << (max_length == 0 ? std::string("unlimited") : std::to_string(max_length))
                        << "; see 'ibaq:min_length' and 'ibaq:max_length')!" << endl;
        to_remove.push_back(accession);
        continue;
      }
      const double n_theoretical_peptides = double(peptides.size());
      // the file+channel level abundances are the same quantity at a finer
      // granularity, so they need the same normalization
      for (auto& file_entry : pd.channel_level_abundances)
      {
        for (auto& channel_entry : file_entry.second)
        {
          channel_entry.second /= n_theoretical_peptides;
        }
      }
      for (auto& [fraction_group, label_abundances] : pd.fraction_group_abundances)
      {
        (void)fraction_group;
        for (auto& [label, abundance] : label_abundances)
        {
          (void)label;
          abundance /= n_theoretical_peptides;
        }
      }
    }
    for (const std::string& accession : to_remove)
    {
      remove_protein(accession);
    }
  }
}
