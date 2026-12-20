// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Eugen Netz $
// $Authors: Lukas Zimmermann, Eugen Netz $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/XLMS/XFDRAlgorithm.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/CONCEPT/Constants.h>

#include <algorithm>
#include <cmath>
#include <limits>

// using namespace std;
using namespace OpenMS;

  XFDRAlgorithm::XFDRAlgorithm()
    : DefaultParamHandler("XFDRAlgorithm")
  {
    defaults_.setValue(param_decoy_string_, "DECOY_", "Prefix of decoy protein ids. The correspondig target protein id should be retrievable by deleting this prefix.");
    defaults_.setValue(param_minborder_, -50.0, "Filter for minimum precursor mass error (ppm) before FDR estimation. Values outside of the tolerance window of the original search will effectively disable this filter.");
    defaults_.setValue(param_maxborder_, 50.0, "Filter for maximum precursor mass error (ppm) before FDR estimation. Values outside of the tolerance window of the original search will effectively disable this filter.");

    defaults_.setValue(param_mindeltas_, 0.0, "Filter for delta score, 0 disables the filter. Minimum delta score required, hits are rejected if larger or equal. The delta score is a ratio of the score of a hit and the score of the next best hit to the same spectrum, so the value range is between 0 and 1 with 1.0 meaning the scores are equal and 0.5 meaning the next best score is half as high as the current one.");
    defaults_.setMinFloat(param_mindeltas_, 0.0);
    defaults_.setMaxFloat(param_mindeltas_, 1.0);

    defaults_.setValue(param_minionsmatched_, 0, "Filter for minimum matched ions per peptide.");
    defaults_.setMinInt(param_minionsmatched_, 0);

    std::vector<std::string> bool_strings = {"true","false"};

    defaults_.setValue(param_uniquexl_, "false", "Calculate statistics based only on unique IDs. For a set of IDs from equal candidates (same pair of peptides, modifications and cross-linked positions), only the highest scoring hit will be considered. By default the score distribution will be estimated using all 1st ranked candidates.");
    defaults_.setValidStrings(param_uniquexl_, bool_strings);

    defaults_.setValue(param_no_qvalues_, "false", "Do not transform simple FDR to q-values");
    defaults_.setValidStrings(param_no_qvalues_, bool_strings);

    defaults_.setValue(param_minscore_, -10.0, "Minimum score to be considered for FDR calculation. A number lower than the lowest score will effectively disable this filter.");

    defaults_.setValue(param_binsize_, 0.0001, "Bin size for the cumulative histograms for score distributions. Should be about the same size as the smallest expected difference between scores. Smaller numbers will make XFDR more robust, but much slower. Negative numbers are not allowed. Should only be changed if the range of the main score changes or another score than the OpenPepXL score is used.");
    defaults_.setMinFloat(param_binsize_, 1e-15);

    defaultsToParam_();
  }

  XFDRAlgorithm::~XFDRAlgorithm() = default;

  void XFDRAlgorithm::updateMembers_()
  {
    decoy_string_ = static_cast<std::string>(param_.getValue(param_decoy_string_).toString());
    arg_mindeltas_ = static_cast<double>(param_.getValue(param_mindeltas_));
    arg_minborder_ = static_cast<double>(param_.getValue(param_minborder_));
    arg_maxborder_ = static_cast<double>(param_.getValue(param_maxborder_));
    arg_minionsmatched_ = static_cast<Int>(param_.getValue(param_minionsmatched_));
    arg_minscore_ = static_cast<double>(param_.getValue(param_minscore_));
    arg_uniquex_ = param_.getValue(param_uniquexl_) == "true";
    arg_no_qvalues_ = param_.getValue(param_no_qvalues_) == "true";
    arg_binsize_ = static_cast<double>(param_.getValue(param_binsize_));
    min_score_ = 0;
    max_score_ = arg_minscore_;
  }

  XFDRAlgorithm::ExitCodes XFDRAlgorithm::run(PeptideIdentificationList& peptide_ids, ProteinIdentification& protein_id)
  {
    writeArgumentsLog_();
    std::cout << "Initializing data structures..." << std::endl;
    // Initialize and validate data structures that are derived from the main peptide identification vector 'all_pep)ids'
    initDataStructures_(peptide_ids, protein_id);

    // Maps the cross link class to the encountered scores
    std::map<std::string, std::vector<double>> scores;
    UInt num_flagged(0);

    std::cout << "Collecting scores for each class..." << std::endl;
    // Loop through the peptides, apply filter, and assign cross-link types
    for (PeptideIdentification& pep_id : peptide_ids)
    {
      if (pep_id.getHits().empty())
      {
        continue;
      }

      // usually the 1st ranked hit should be the first in the list
      // but we make sure here and use the first hit with rank 1 that we find
      int rank_one_hit_index(0);
      for (Size i = 0; i < pep_id.getHits().size(); ++i)
      {
        PeptideHit& ph = pep_id.getHits()[i];
        if (int(ph.getMetaValue(Constants::UserParam::OPENPEPXL_XL_RANK)) == 1)
        {
          rank_one_hit_index = i;
          break;
        }
      }
      PeptideHit& ph = pep_id.getHits()[rank_one_hit_index];


      // if after the search above we don't have a rank 1 hit, skip this pep_id
      if (int(ph.getMetaValue(Constants::UserParam::OPENPEPXL_XL_RANK)) != 1)
      {
        continue;
      }

      // Attributes of peptide identification that can be used for filtering
      const double delta_score = (double)ph.getMetaValue(Constants::UserParam::DELTA_SCORE);
      const double score = ph.getScore();

      double error_rel(0);
      if (ph.metaValueExists(Constants::UserParam::PRECURSOR_ERROR_PPM_USERPARAM))
      {
        error_rel = (double)ph.getMetaValue(Constants::UserParam::PRECURSOR_ERROR_PPM_USERPARAM);
      }

      const Size min_ions_matched = getMinIonsMatched_(ph);
      const std::string id = StringUtils::toStr(ph.getMetaValue("OpenPepXL:id"));

      // Only consider IDs which fullfill all filter criteria specified by the user
      if (   (arg_minborder_ <= error_rel)   // minborder fullfilled
          && (arg_maxborder_ >= error_rel)   // maxborder fullfilled
          && (arg_mindeltas_ == 0  || delta_score < arg_mindeltas_)
          && (min_ions_matched  >= (Size)arg_minionsmatched_)
          &&  score >= arg_minscore_
         )
      {
        // check for the unique ID criterion
        if (arg_uniquex_)
        {
          auto uid_it = unique_id_scores_.find(id);
          if (uid_it != unique_id_scores_.end() && uid_it->second != ph.getScore())
          {
            // this is not the highest scoring ID for this candidate
            continue;
          }
        }
        num_flagged++;

        ph.setMetaValue("XFDR:used_for_FDR", 1);

        for (const std::string &cross_link_class : this->cross_link_classes_[id])
        {
          scores[cross_link_class].push_back(score);
        }
      }
    }
    std::cout << "XFDR has used " + StringUtils::toStr(num_flagged) + " hits to calculate the FDR" << std::endl;

    // Log number of scores within each class
    std::cout << "Number of Scores for each class:" << std::endl;

    for (const auto &score : scores)
    {
      std::cout << score.first + ": " + score.second.size() << std::endl;
    }

    // Generate Histograms of the scores for each class
    // Use cumulative histograms to count the number of scores above consecutive thresholds
    std::map< std::string, Math::Histogram<> >  cum_histograms;
    for (const auto &class_scores: scores)
    {
      Math::Histogram<> histogram(this->min_score_, this->max_score_, arg_binsize_);
      Math::Histogram<>::getCumulativeHistogram(class_scores.second.begin(), class_scores.second.end(), true, true, histogram);
      cum_histograms.emplace(class_scores.first, std::move(histogram));
    }

    std::cout << "Calculating Score Distributions..." << std::endl;
    // Calculate FDR for interlinks
    std::vector< double > fdr_interlinks;
    this->fdr_xprophet_(cum_histograms, crosslink_class_interlinks_, crosslink_class_interdecoys_, crosslink_class_fulldecoysinterlinks_, fdr_interlinks, false);

    // Calculate FDR for intralinks
    std::vector< double > fdr_intralinks;
    this->fdr_xprophet_(cum_histograms, crosslink_class_intralinks_, crosslink_class_intradecoys_, crosslink_class_fulldecoysintralinks_, fdr_intralinks, false);

    // Calculate FDR for monolinks and looplinks
    std::vector< double > fdr_monolinks;
    this->fdr_xprophet_(cum_histograms, crosslink_class_monolinks_, crosslink_class_monodecoys_, "", fdr_monolinks, true);

    // Determine whether qTransform should be performed (and consequently the score type)
    // bool arg_no_qvalues = getFlag_(param_no_qvalues_);
    std::string score_type = arg_no_qvalues_ ? "FDR" : "q-value";

    if ( ! arg_no_qvalues_)
    {
      std::cout << "Performing qFDR transformation..." << std::endl;
      calc_qfdr_(fdr_interlinks);
      calc_qfdr_(fdr_intralinks);
      calc_qfdr_(fdr_monolinks);
    }

    std::cout << "Assigning FDRs..." << std::endl;
    // Assign FDR values to all identifications
    for (PeptideIdentification &pep_id : peptide_ids)
    {
      for (PeptideHit& ph : pep_id.getHits())
      {
        if ( ! ph.metaValueExists("XFDR:used_for_FDR"))
        {
          ph.setMetaValue("XFDR:used_for_FDR", 0);
        }
        double score = ph.getScore();

        StringList crosslink_types;
        assignTypes_(ph, crosslink_types);

        ph.setMetaValue("XFDR:fdr_type", score_type);

        // Assign FDR value as meta value and also set as score
        bool assigned = false;
        double fdr = 1;
        // the last bin includes max_score_ (as in Math::Histogram::valueToBin)
        const Size idx = std::min(Size(std::floor((score - this->min_score_) / arg_binsize_)), fdr_interlinks.size() - 1);
        for (const std::string& current_crosslink_type : crosslink_types)
        {
          if (   current_crosslink_type == crosslink_class_fulldecoysinterlinks_
              || current_crosslink_type == crosslink_class_hybriddecoysinterlinks_
              || current_crosslink_type == crosslink_class_interdecoys_
              || current_crosslink_type == crosslink_class_interlinks_)
          {
            fdr = fdr_interlinks[idx];
            assigned = true;
            break;
          }
          else if (   current_crosslink_type == crosslink_class_fulldecoysintralinks_
              || current_crosslink_type == crosslink_class_hybriddecoysintralinks_
              || current_crosslink_type == crosslink_class_intradecoys_
              || current_crosslink_type == crosslink_class_intralinks_)
          {
            fdr = fdr_intralinks[idx];
            assigned = true;
            break;
          }
          else if (   current_crosslink_type == crosslink_class_monodecoys_
              || current_crosslink_type == crosslink_class_monolinks_)
          {
            fdr = fdr_monolinks[idx];
            assigned = true;
            break;
          }
        }
        if ( assigned)
        {
          ph.setMetaValue("XFDR:FDR", fdr);
        }
        else
        {
          std::cout << "WARNING: A Crosslink could not be identified as either interlink, intralink, or monolink, so no FDR will be available for it." << std::endl;
        }
      }
    }
    return ExitCodes::EXECUTION_OK;
  }

  void XFDRAlgorithm::initDataStructures_(PeptideIdentificationList& peptide_ids, ProteinIdentification& protein_id)
  {
    const std::string& prot_identifier = protein_id.getIdentifier();

    // if the metaValue exists in search_params and the default value for XFDR was not changed, use the one in search_params
    const ProteinIdentification::SearchParameters& search_params = protein_id.getSearchParameters();
    if (search_params.metaValueExists("decoy_string") && decoy_string_ == "DECOY_")
    {
      decoy_string_ = StringUtils::toStr(search_params.getMetaValue("decoy_string"));
    }

    // Preprocess all peptide identifications and construct derived data structures necessary for XFDR
    for (Size i = 0; i < peptide_ids.size(); ++i)
    {
      PeptideIdentification &pep_id = peptide_ids[i];
      if (pep_id.getHits().empty())
      {
        continue;
      }

      pep_id.setIdentifier(prot_identifier);

      std::vector< PeptideHit > &pep_hits = pep_id.getHits();

      for (PeptideHit& ph : pep_hits)
      {
        // Set the minScore and maxScore attribute depending on the input data
        const double score = ph.getScore();

        // Set score boundaries
        if (score < this->min_score_)
        {
          this->min_score_ = std::floor(score);
        }
        if (score > this->max_score_)
        {
          this->max_score_ = std::ceil(score);
        }
        assert(this->min_score_ <= this->max_score_);

        // figure out if crosslink is inter- or intra protein
        // for cases with multiple proteins, count as true, if any one possible combination of proteins fits the criteria
        // so both can be true at the same time (or false for mono-links)
        setIntraProtein_(ph, false);
        setInterProtein_(ph, false);

        if (ph.metaValueExists(Constants::UserParam::OPENPEPXL_XL_TYPE) && ph.getMetaValue(Constants::UserParam::OPENPEPXL_XL_TYPE) == "cross-link")
        {
          const StringList beta_prots = ListUtils::create<std::string>(ph.getMetaValue(Constants::UserParam::OPENPEPXL_BETA_ACCESSIONS).toString());

          for (const PeptideEvidence& pev : ph.getPeptideEvidences())
          {
            const std::string& alpha_prot = pev.getProteinAccession();
            for (const std::string& beta_prot : beta_prots)
            {
              if (isSameProtein_(alpha_prot, beta_prot, decoy_string_))
              {
                setIntraProtein_(ph, true);
              }
              else
              {
                setInterProtein_(ph, true);
              }
            }
          }
        }

        std::string id = getId_(ph);
        ph.setMetaValue("OpenPepXL:id", id);
        // candidates with the same ID will also have the same types
        auto [classes_it, is_new_id] = cross_link_classes_.try_emplace(id);
        if (is_new_id)
        {
          assignTypes_(ph, classes_it->second);
        }
      }
    }
    if (arg_uniquex_)
    {
      findTopUniqueHits_(peptide_ids);
    }
  }

  void XFDRAlgorithm::assignTypes_(PeptideHit &ph, StringList &types)
  {
    types.clear();
    const bool xl_is_decoy = ph.getMetaValue(Constants::UserParam::TARGET_DECOY) == "decoy";
    const bool is_intra = ph.getMetaValue("XFDR:is_intraprotein").toBool();
    const bool is_inter = ph.getMetaValue("XFDR:is_interprotein").toBool();

    // target or decoy
    types.push_back(xl_is_decoy ? crosslink_class_decoys_ : crosslink_class_targets_);

    // intralinks or intradecoys
    if (is_intra)
    {
      types.push_back(xl_is_decoy ? crosslink_class_intradecoys_ : crosslink_class_intralinks_);
    }

    // interlinks or interdecoys
    if (is_inter)
    {
      types.push_back(xl_is_decoy ? crosslink_class_interdecoys_ : crosslink_class_interlinks_);
    }

    assert(ph.metaValueExists(Constants::UserParam::OPENPEPXL_XL_TYPE));
    std::string current_crosslink_type = StringUtils::toStr(ph.getMetaValue(Constants::UserParam::OPENPEPXL_XL_TYPE));

    // monolinks or monodecoys
    if (current_crosslink_type == "mono-link" || current_crosslink_type == "loop-link")
    {
      types.push_back(xl_is_decoy ? crosslink_class_monodecoys_ : crosslink_class_monolinks_);
    }

    if (current_crosslink_type == "cross-link")
    {
      const bool alpha_is_decoy = ph.getMetaValue(Constants::UserParam::OPENPEPXL_TARGET_DECOY_ALPHA).toString() == "decoy";
      const bool beta_is_decoy = ph.getMetaValue(Constants::UserParam::OPENPEPXL_TARGET_DECOY_BETA).toString() == "decoy";
      const bool full_decoy = alpha_is_decoy && beta_is_decoy;
      const bool hybrid_decoy = alpha_is_decoy != beta_is_decoy;

      if (is_intra && full_decoy) types.push_back(crosslink_class_fulldecoysintralinks_);
      if (is_inter && full_decoy) types.push_back(crosslink_class_fulldecoysinterlinks_);
      if (is_intra && hybrid_decoy) types.push_back(crosslink_class_hybriddecoysintralinks_);
      if (is_inter && hybrid_decoy) types.push_back(crosslink_class_hybriddecoysinterlinks_);
    }
  }

  void XFDRAlgorithm::fdr_xprophet_(const std::map< std::string, Math::Histogram<> > & cum_histograms,
                    const std::string  & targetclass, const std::string & decoyclass, const std::string & fulldecoyclass,
                    std::vector< double > & fdr, bool mono) const
  {
    // the histograms of targetclass, decoyclass, and fulldecoyclass (nullptr if not present in the map)
    auto find_histogram = [&cum_histograms](const std::string& name) -> const Math::Histogram<>*
    {
      auto it = cum_histograms.find(name);
      return it == cum_histograms.end() ? nullptr : &it->second;
    };
    const Math::Histogram<>* target_histogram = find_histogram(targetclass);
    const Math::Histogram<>* decoy_histogram = find_histogram(decoyclass);
    const Math::Histogram<>* fulldecoy_histogram = find_histogram(fulldecoyclass);

    // One value per histogram bin, counted as Math::Histogram does. Stepping a bin centre up to max_score_ stopped one bin
    // short whenever (max - min) / binsize is not an integer or the sum drifts, and the hits in the last bin then read
    // past the end of fdr.
    const Size n_bins = this->max_score_ > this->min_score_ ? Size(std::ceil((double(this->max_score_) - this->min_score_) / arg_binsize_)) : 1;
    fdr.reserve(n_bins);
    for (Size bin = 0; bin < n_bins; ++bin)
    {
      double estimated_n_decoys = decoy_histogram ? (*decoy_histogram)[bin] : 0;
      if ( ! mono)
      {
        estimated_n_decoys -= 2 * (fulldecoy_histogram ? (*fulldecoy_histogram)[bin] : 0);
      }
      double n_targets = target_histogram ? (*target_histogram)[bin] : 0;
      fdr.push_back(n_targets > 0 ? estimated_n_decoys / (n_targets) : 0);
    }
  }

  void XFDRAlgorithm::calc_qfdr_(std::vector< double > &fdr)
  {
    // q-value at i: the minimum of fdr[0..i]. Equal to the former quadratic search, also for NaN (a NaN stays NaN and
    // is skipped otherwise) and for equal values (the latest one is taken, hence '<=').
    double running_min = std::numeric_limits<double>::infinity();
    for (double& value : fdr)
    {
      if (std::isnan(value)) continue;
      if (value <= running_min) running_min = value;
      value = running_min;
    }
  }

  void XFDRAlgorithm::findTopUniqueHits_(PeptideIdentificationList& peptide_ids)
  {
    for (PeptideIdentification& pep_id : peptide_ids)
    {
      for (PeptideHit& ph : pep_id.getHits())
      {
        std::string id = StringUtils::toStr(ph.getMetaValue("OpenPepXL:id"));
        auto [uid_it, is_new_id] = unique_id_scores_.try_emplace(std::move(id), ph.getScore());
        // if an ID for this candidate already exists, check if the new score is higher than the last
        if (!is_new_id && uid_it->second < ph.getScore())
        {
          uid_it->second = ph.getScore();
        }
      }
    }
  }

  void XFDRAlgorithm::writeArgumentsLog_() const
  {
    //-------------------------------------------------------------
    // Printing parameters to log
    //-------------------------------------------------------------
    std::cout << std::endl;
    std::cout << ((arg_minborder_ != -1) ? "Lower bound for precursor mass error for FDR calculation is " + StringUtils::toStr(arg_minborder_) + " ppm"
                                  : "No lower bound for precursor mass error for FDR calculation") << std::endl;
    std::cout << ((arg_maxborder_ != -1) ? "Upper bound for precursor mass error for FDR calculation is " + StringUtils::toStr(arg_maxborder_) + " ppm"
                                  : "No upper bound for precursor mass error for FDR calculation") << std::endl;
    std::cout << ((arg_mindeltas_ != 0)  ? "Filtering of hits by a deltascore of " + StringUtils::toStr(arg_mindeltas_) + " is used."
                                  : "No filtering of hits by deltascore") << std::endl;
    std::cout << ((arg_minionsmatched_ > 0) ? "Filtering of hits by minimum ions matched: " + StringUtils::toStr(arg_minionsmatched_) + " is used"
                                     : "No filtering of hits by minimum ions matched.") << std::endl;
    std::cout << ((arg_minscore_ > 0) ? "Filtering of hits by minimum score of " + StringUtils::toStr(arg_minscore_) + " is used."
                               : "No filtering of hits by minimum score.") << std::endl;
    std::cout << ((arg_uniquex_) ? "Error model is generated based on unique cross-links."
                          : "Error model is generated based on redundant cross-links.") << std::endl;
    std::cout << "Bin size for cumulative histograms is " + StringUtils::toStr(arg_binsize_) << std::endl;
  }

  XFDRAlgorithm::ExitCodes XFDRAlgorithm::validateClassArguments() const
  {
    if (arg_minborder_ >= arg_maxborder_)
    {
      std::cout << "Minborder cannot be larger or equal than Maxboder!" << std::endl;
      return ExitCodes::ILLEGAL_PARAMETERS;
    }
    return ExitCodes::EXECUTION_OK;
  }

  std::string XFDRAlgorithm::getId_(const PeptideHit& ph) const
  {
    if (ph.metaValueExists("OpenPepXL:id"))
    {
      return ph.getMetaValue("OpenPepXL:id").toString();
    }

    if (ph.getMetaValue(Constants::UserParam::OPENPEPXL_XL_TYPE) == "cross-link")
    {
      return   ph.getSequence().toUnmodifiedString()
               + "-" + AASequence::fromString(ph.getMetaValue(Constants::UserParam::OPENPEPXL_BETA_SEQUENCE)).toUnmodifiedString()
               + "-a" + StringUtils::toStr(ph.getMetaValue(Constants::UserParam::OPENPEPXL_XL_POS1))
               + "-b" + StringUtils::toStr(ph.getMetaValue(Constants::UserParam::OPENPEPXL_XL_POS2));

    }
    else if (ph.getMetaValue(Constants::UserParam::OPENPEPXL_XL_TYPE) == "loop-link")
    {
      return   ph.getSequence().toUnmodifiedString()
               + "-a" + StringUtils::toStr(ph.getMetaValue(Constants::UserParam::OPENPEPXL_XL_POS1))
               + "-b" + StringUtils::toStr(ph.getMetaValue(Constants::UserParam::OPENPEPXL_XL_POS2));

    }
    else if (ph.metaValueExists(Constants::UserParam::OPENPEPXL_XL_MASS))
    {
      return   ph.getSequence().toUnmodifiedString()
               + "-" + StringUtils::toStr(ph.getMetaValue(Constants::UserParam::OPENPEPXL_XL_POS1))
               + "-" + StringUtils::toStr(ph.getMetaValue(Constants::UserParam::OPENPEPXL_XL_MASS));
    }
    else
    {
      return   ph.getSequence().toUnmodifiedString()
               + "-" + StringUtils::toStr(ph.getMetaValue(Constants::UserParam::OPENPEPXL_XL_POS1));
    }
  }

  // Names of the class parameters
  const std::string XFDRAlgorithm::param_decoy_string_ = "decoy_string";
  const std::string XFDRAlgorithm::param_minborder_ = "minborder";
  const std::string XFDRAlgorithm::param_maxborder_ = "maxborder";
  const std::string XFDRAlgorithm::param_mindeltas_ = "mindeltas";
  const std::string XFDRAlgorithm::param_minionsmatched_ = "minionsmatched";
  const std::string XFDRAlgorithm::param_uniquexl_ = "uniquexl";
  const std::string XFDRAlgorithm::param_no_qvalues_ = "no_qvalues";
  const std::string XFDRAlgorithm::param_minscore_ = "minscore";
  const std::string XFDRAlgorithm::param_binsize_ = "binsize";

  // Names of cross-link classes
  const std::string XFDRAlgorithm::crosslink_class_intradecoys_ = "intradecoys";
  const std::string XFDRAlgorithm::crosslink_class_fulldecoysintralinks_ = "fulldecoysintralinks";
  const std::string XFDRAlgorithm::crosslink_class_interdecoys_ = "interdecoys";
  const std::string XFDRAlgorithm::crosslink_class_fulldecoysinterlinks_ = "fulldecoysinterlinks";
  const std::string XFDRAlgorithm::crosslink_class_monodecoys_ = "monodecoys";
  const std::string XFDRAlgorithm::crosslink_class_intralinks_ = "intralinks";
  const std::string XFDRAlgorithm::crosslink_class_interlinks_ = "interlinks";
  const std::string XFDRAlgorithm::crosslink_class_monolinks_  = "monolinks";
  const std::string XFDRAlgorithm::crosslink_class_decoys_ = "decoys";
  const std::string XFDRAlgorithm::crosslink_class_targets_ = "targets";
  const std::string XFDRAlgorithm::crosslink_class_hybriddecoysintralinks_ = "hybriddecoysintralinks";
  const std::string XFDRAlgorithm::crosslink_class_hybriddecoysinterlinks_ = "hybriddecoysinterlinks";
