// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Marc Sturm $
// --------------------------------------------------------------------------

#include <OpenMS/FEATUREFINDER/FeatureFinderIdentificationAlgorithm.h>

#include <OpenMS/FEATUREFINDER/ElutionModelFitter.h>

#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/CONCEPT/UniqueIdGenerator.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/IONMOBILITY/IMDataConverter.h>
#include <OpenMS/IONMOBILITY/FAIMSHelper.h>
#include <OpenMS/ANALYSIS/OPENSWATH/ChromatogramExtractor.h>
#include <OpenMS/ANALYSIS/OPENSWATH/DATAACCESS/DataAccessHelper.h>
#include <OpenMS/ANALYSIS/OPENSWATH/DATAACCESS/SimpleOpenMSSpectraAccessFactory.h>
#include <OpenMS/CHEMISTRY/ISOTOPEDISTRIBUTION/CoarseIsotopePatternGenerator.h>
#include <OpenMS/CHEMISTRY/ISOTOPEDISTRIBUTION/IsotopeDistribution.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/MATH/StatisticFunctions.h>
#include <OpenMS/PROCESSING/FEATURE/FeatureOverlapFilter.h>

#include <vector>
#include <algorithm>
#include <map>
#include <numeric>
#include <optional>

using namespace std;
using namespace OpenMS::Internal;

namespace OpenMS
{
namespace
{
  // Features of different FAIMS CVs that represent the same analyte are merged if they have the same charge and are
  // within these tolerances (parameter faims:merge_features)
  constexpr double faims_merge_rt_tol = 5.0; // seconds
  constexpr double faims_merge_mz_tol = 0.05; // Da

  // The order of `items` by keys that are computed once per item (instead of in every comparison). std::sort of the
  // indices gives the same order as std::sort with the comparison applied to the items themselves.
  template <typename Items, typename GetKey>
  std::vector<Size> orderByKey(const Items& items, GetKey get_key)
  {
    std::vector<decltype(get_key(items[0]))> keys;
    keys.reserve(items.size());
    for (const auto& item : items) keys.push_back(get_key(item));
    std::vector<Size> order(items.size());
    std::iota(order.begin(), order.end(), Size(0));
    std::sort(order.begin(), order.end(), [&](Size i, Size j) { return keys[i] < keys[j]; });
    return order;
  }

  // Put `items` in `order` (from orderByKey()), moving every item once
  template <typename Items>
  void applyOrder(Items& items, const std::vector<Size>& order)
  {
    std::vector<std::decay_t<decltype(items[0])>> sorted;
    sorted.reserve(items.size());
    for (Size i : order) sorted.push_back(std::move(items[i]));
    std::move(sorted.begin(), sorted.end(), items.begin());
  }
} // namespace

  // Helper to get IM unit from first spectrum with IM data
  static DriftTimeUnit getIMUnitFromExperiment(const PeakMap& exp)
  {
    for (const auto& spec : exp)
    {
      if (spec.containsIMData())
      {
        auto [idx, unit] = spec.getIMData();
        return unit;
      }
    }
    return DriftTimeUnit::NONE;
  }

  FeatureFinderIdentificationAlgorithm::FeatureFinderIdentificationAlgorithm() :
    DefaultParamHandler("FeatureFinderIdentificationAlgorithm")
  {
    std::vector<std::string> output_file_tags;
    output_file_tags.emplace_back("output file");

    defaults_.setValue("candidates_out", "", "Optional output file with feature candidates.", output_file_tags);

    defaults_.setValue("debug", 0, "Debug level for feature detection.", {"advanced"});
    defaults_.setMinInt("debug", 0);

    defaults_.setValue("keep_chromatograms", "false", "Keep the extracted chromatograms of all batches, so that getChromatograms() returns them after the run (needs more memory).", {"advanced"});
    defaults_.setValidStrings("keep_chromatograms", {"true", "false"});

    defaults_.setValue("extract:batch_size", 5000, "Nr of peptides used in each batch of chromatogram extraction."
                         " Smaller values decrease memory usage but increase runtime.");
    defaults_.setMinInt("extract:batch_size", 1);
    defaults_.setValue("extract:mz_window", 10.0, "m/z window size for chromatogram extraction (unit: ppm if 1 or greater, else Da/Th)");
    defaults_.setMinFloat("extract:mz_window", 0.0);
    defaults_.setValue(
      "extract:IM_window",
      0.06,
      "Ion mobility (IM) window for chromatogram extraction in the IM dimension. "
      "Set to 0.0 to disable IM filtering (even if data contains IM information). "
      "The window is applied as +/- IM_window/2 around the median IM value of identified peptides. "
      "This parameter is automatically ignored if the input data does not contain IM information "
      "(determined via IMTypes::determineIMFormat). "
      "Currently only concatenated IM format is supported. "
      "Typical values: 0.05-0.10 for TIMS data (1/K0 units), 10-50 for CCS data (square angstroms), 3-5 for FAIMS data (compensation voltage)."
      "Note: IM values are calculated per peptide/charge/RT-region, using the median of all identifications "
      "in that region for robustness. The median, min, and max IM values are propagated to output features "
      "as meta-values (IM_median, IM_min, IM_max) for quality control.");
    defaults_.setMinFloat("extract:IM_window", 0.0);

    defaults_.setValue("extract:n_isotopes", 2, "Number of isotopes to include in each peptide assay.");
    defaults_.setMinInt("extract:n_isotopes", 2);
    defaults_.setValue(
      "extract:isotope_pmin",
      0.0, 
      "Minimum probability for an isotope to be included in the assay for a peptide. If set, this parameter takes precedence over 'extract:n_isotopes'.",
      {"advanced"});
    defaults_.setMinFloat("extract:isotope_pmin", 0.0);
    defaults_.setMaxFloat("extract:isotope_pmin", 1.0);
    defaults_.setValue(
      "extract:rt_window", 
      0.0, 
      "RT window size (in sec.) for chromatogram extraction. If not set, it is derived from 'detect:peak_width' and 'detect:mapping_tolerance'.",
      {"advanced"});
    defaults_.setMinFloat("extract:rt_window", 0.0);

    defaults_.setSectionDescription("extract", "Parameters for ion chromatogram extraction");

    defaults_.setValue("detect:peak_width", 60.0, "Expected elution peak width in seconds, for smoothing (Gauss filter). Also determines the RT extration window, unless set explicitly via 'extract:rt_window'.");
    defaults_.setMinFloat("detect:peak_width", 0.0);
    defaults_.setValue(
      "detect:min_peak_width", 
      0.2, 
      "Minimum elution peak width. Absolute value in seconds if 1 or greater, else relative to 'peak_width'.",
      {"advanced"});
    defaults_.setMinFloat("detect:min_peak_width", 0.0);

    defaults_.setValue(
      "detect:signal_to_noise", 
      0.8, 
      "Signal-to-noise threshold for OpenSWATH feature detection",
       {"advanced"});
    defaults_.setMinFloat("detect:signal_to_noise", 0.1);
    defaults_.setValue("detect:mapping_tolerance", 0.0, "RT tolerance (plus/minus) for mapping peptide IDs to features. Absolute value in seconds if 1 or greater, else relative to the RT span of the feature.");
    defaults_.setMinFloat("detect:mapping_tolerance", 0.0);

    defaults_.setSectionDescription("detect", "Parameters for detecting features in extracted ion chromatograms");

    defaults_.setValue("quantify_decoys", "false", "Whether decoy peptides should be quantified (true) or skipped (false).");
    defaults_.setValidStrings("quantify_decoys", {"true","false"});
    defaults_.setValue("min_psm_cutoff", "none", "Minimum score for the best PSM of a spectrum to be used as seed. Use 'none' for no cutoff.");

    defaults_.setValue("add_mass_offset_peptides", 0.0, "If for every peptide (or seed) also an offset peptide is extracted (true). Can be used to downstream to determine MBR false transfer rates. (0.0 = disabled)");
    defaults_.setMinFloat("add_mass_offset_peptides", 0.0);

    defaults_.setValue("seed_apex_rt_tolerance", 5.0, "Maximum allowed RT deviation (in seconds) between a seed's apex and the detected feature's apex. Seed-derived features whose detected apex deviates more than this value from the original seed apex are removed during filtering. Useful to discard unreliable seed extractions where the picked peak is far from the seed location. (0 = disabled)", {"advanced"});
    defaults_.setMinFloat("seed_apex_rt_tolerance", 0.0);

    // parameters for model fitting (via ElutionModelFitter):
    std::vector<std::string> models = {"symmetric","asymmetric","none"};
    defaults_.setValue("model:type", models[0], "Type of elution model to fit to features");
    defaults_.setValidStrings("model:type", models);
    defaults_.insert("model:", ElutionModelFitter().getParameters()); // copy parameters
    defaults_.remove("model:asymmetric");

    defaults_.setSectionDescription("model", "Parameters for fitting elution models to features");

    defaults_.setValue("EMGScoring:max_iteration", 100, "Maximum number of iterations for EMG fitting.");
    defaults_.setMinInt("EMGScoring:max_iteration", 1);
    defaults_.setValue("EMGScoring:init_mom", "true", "Alternative initial parameters for fitting through method of moments.");
    defaults_.setValidStrings("EMGScoring:init_mom", {"true","false"});

    defaults_.setSectionDescription("EMGScoring", "Parameters for fitting exp. mod. Gaussians to mass traces.");

    defaults_.setValue("faims:merge_features", "true",
      "For FAIMS data with multiple compensation voltages: Merge features that represent "
      "the same analyte detected at different CVs. Features are merged if they have the same "
      "charge and are within 5 seconds RT and 0.05 Da m/z. Intensities are summed.");
    defaults_.setValidStrings("faims:merge_features", {"true", "false"});

    defaults_.setSectionDescription("faims", "Parameters for FAIMS data processing");

    defaultsToParam_();
  }

  PeakMap& FeatureFinderIdentificationAlgorithm::getMSData()
  {
    return ms_data_;
  }

  const PeakMap& FeatureFinderIdentificationAlgorithm::getMSData() const
  {
    return ms_data_;
  }

  void FeatureFinderIdentificationAlgorithm::setFromMS1Data(const PeakMap& ms_data)
  {
    setFromMS1Data(PeakMap(ms_data));
  }

  void FeatureFinderIdentificationAlgorithm::setFromMS1Data(PeakMap&& ms_data)
  {
    ms_data_ = std::move(ms_data); 
    
    vector<MSSpectrum>& specs = ms_data_.getSpectra();

    // keep only MS1
    specs.erase(
      std::remove_if(specs.begin(), specs.end(),
        [](const MSSpectrum & s) { return s.getMSLevel() != 1; }),
      specs.end());    
  }

  PeakMap& FeatureFinderIdentificationAlgorithm::getChromatograms()
  {
    return chrom_data_;
  }

  const PeakMap& FeatureFinderIdentificationAlgorithm::getChromatograms() const
  {
    return chrom_data_;
  }

  ProgressLogger& FeatureFinderIdentificationAlgorithm::getProgressLogger()
  {
    return prog_log_;
  }

  const ProgressLogger& FeatureFinderIdentificationAlgorithm::getProgressLogger() const
  {
    return prog_log_;
  }

  TargetedExperiment& FeatureFinderIdentificationAlgorithm::getLibrary()
  {
    return output_library_;
  }

  const TargetedExperiment& FeatureFinderIdentificationAlgorithm::getLibrary() const
  {
    return output_library_;
  }


  FeatureFinderIdentificationAlgorithm::IDEntry FeatureFinderIdentificationAlgorithm::makePseudoEntry_(
    Int charge, double rt, double mz, const std::string& seed_id, bool offset_peptide) const
  {
    IDEntry entry;
    entry.run_uuid = pseudo_run_uuid_;
    entry.source = pseudo_source_;
    entry.sequence = pseudoSequence_();
    entry.charge = charge;
    entry.rt = rt;
    entry.mz = mz;
    entry.observation.rt = rt;
    entry.observation.mz = mz;
    // Note: the meta values are set in this order because the order of their first registration (MetaInfoRegistry)
    // determines the order in which they are written.
    entry.observation.setMetaValue("FFId_category", "internal");
    if (offset_peptide) entry.observation.setMetaValue("OffsetPeptide", "true");
    entry.observation.setMetaValue("SeedFeatureID", seed_id);
    return entry;
  }

  Size FeatureFinderIdentificationAlgorithm::addOffsetPeptides_(double offset)
  {
    // for every identification (or seed) we add an offset peptide: a pseudo identification at the shifted m/z
    const Size n_entries = entries_.size();
    entries_.reserve(2 * n_entries);
    Size n_added{};
    for (Size i = 0; i < n_entries; ++i)
    {
      if (!entries_[i].match && !isPseudoID_(entries_[i].observation)) continue; // an identification without match
      // marked as offset peptide, and also as seed ("SeedFeatureID"), so we can indicate that we have a mass without sequence
      entries_.push_back(makePseudoEntry_(entries_[i].charge, entries_[i].rt, entries_[i].mz + offset,
                                          StringUtils::toStr(UniqueIdGenerator::getUniqueId()), true));
      addPeptideToMap_(entries_.size() - 1, peptide_map_);
      n_added++;
    }

    return n_added;
  }

  Size FeatureFinderIdentificationAlgorithm::addSeeds_(const FeatureMap& seeds)
  {
    size_t seeds_added{};
    for (const Feature& feat : seeds)
    {
      const double seed_RT = feat.getRT();
      const double seed_MZ = feat.getMZ();
      const double seed_charge = feat.getCharge();
      // does the seed overlap a peptide (or an earlier seed) in RT and m/z?
      auto overlaps = [&](const IDEntry& peptide)
      {
        if (!(fabs(seed_RT - peptide.rt) <= seed_rt_window_ / 2.0)) return false;
        // Consider up to 5th isotopic trace (e.g., because of seed misassignment)
        const double peptide_MZ = peptide.mz;
        const double th_tolerance = mz_window_ppm_ ? mz_window_ * 1e-6 * peptide_MZ : mz_window_;
        if (fabs(seed_MZ - peptide_MZ) <= th_tolerance) return true;
        for (int isotope = 1; isotope <= 5; ++isotope)
        {
          if (fabs(seed_MZ - (isotope / seed_charge) * Constants::C13C12_MASSDIFF_U - peptide_MZ) <= th_tolerance) return true;
        }
        return false;
      };

      // if so, don't add the seed
      auto overlap = std::find_if(entries_.begin(), entries_.end(), overlaps);
      if (overlap != entries_.end())
      {
        OPENMS_LOG_DEBUG_NOFILE << "Skipping seed from FeatureID " << StringUtils::toStr(feat.getUniqueId()) << " with CHG: " << seed_charge << "; RT: " << seed_RT << "; MZ: " << seed_MZ <<
        " due to overlap with " << (overlap->match ? overlap->sequence.toString() : "empty") << "/" << overlap->charge << " at MZ: " << overlap->mz << "; RT: " << overlap->rt << endl;
      }
      else
      {
        IDEntry entry = makePseudoEntry_(feat.getCharge(), seed_RT, seed_MZ, StringUtils::toStr(feat.getUniqueId()), false);

        // Copy IM meta value from feature if present (some feature finders annotate IM)
        // If not present, the seed will be extracted across the full IM range
        if (feat.metaValueExists(Constants::UserParam::IM))
        {
          entry.observation.setMetaValue(Constants::UserParam::IM, feat.getMetaValue(Constants::UserParam::IM));
        }

        entries_.push_back(std::move(entry));
        addPeptideToMap_(entries_.size() - 1, peptide_map_);
        ++seeds_added;
      }
    }
    
    return seeds_added;
  }

  // ===== Helper functions for run() =====

  void FeatureFinderIdentificationAlgorithm::initializeFeatureFinder_()
  {
    Param params = feat_finder_.getParameters();
    params.setValue("stop_report_after_feature", -1); // return all features
    params.setValue("EMGScoring:max_iteration", param_.getValue("EMGScoring:max_iteration"));
    params.setValue("EMGScoring:init_mom", param_.getValue("EMGScoring:init_mom"));
    params.setValue("Scores:use_rt_score", "false"); // RT may not be reliable
    params.setValue("Scores:use_ionseries_scores", "false"); // since FFID only uses MS1 spectra, this is useless
    params.setValue("Scores:use_ms2_isotope_scores", "false"); // since FFID only uses MS1 spectra, this is useless
    params.setValue("Scores:use_ms1_correlation", "false"); // this would be redundant to the "MS2" correlation and since
    // precursor transition = first product transition, additionally biased
    params.setValue("Scores:use_ms1_mi", "false"); // same as above. On MS1 level we basically only care about the "MS1 fullscan" scores
    //TODO for MS1 level scoring there is an additional parameter add_up_spectra with which we can add up spectra
    // around the apex, to complete isotopic envelopes (and therefore make this score more robust).

    if ((elution_model_ != "none") || (!candidates_out_.empty()))
    {
      params.setValue("write_convex_hull", "true");
    }
    if (min_peak_width_ < 1.0)
    {
      min_peak_width_ *= peak_width_;
    }
    params.setValue("TransitionGroupPicker:PeakPickerChromatogram:gauss_width",
                    peak_width_);
    params.setValue("TransitionGroupPicker:min_peak_width", min_peak_width_);
    // disabling the signal-to-noise threshold (setting the parameter to zero)
    // totally breaks the OpenSWATH feature detection (no features found)!
    params.setValue("TransitionGroupPicker:PeakPickerChromatogram:signal_to_noise",
                    signal_to_noise_);
    params.setValue("TransitionGroupPicker:recalculate_peaks", "true");
    params.setValue("TransitionGroupPicker:PeakPickerChromatogram:peak_width", -1.0);
    params.setValue("TransitionGroupPicker:PeakPickerChromatogram:method",
                    "corrected");
    params.setValue("TransitionGroupPicker:PeakPickerChromatogram:write_sn_log_messages", "false"); // disabled in OpenSWATH

    feat_finder_.setParameters(params);
    feat_finder_.setLogType(ProgressLogger::NONE);
    feat_finder_.setStrictFlag(false);
  }

  double FeatureFinderIdentificationAlgorithm::calculateRTWindow_() const
  {
    if (rt_window_ != 0.0)
    {
      return rt_window_; // Already set, return it
    }

    // Calculate RT window based on the expected peak width and the ID mapping tolerance:
    double map_tol = mapping_tolerance_;
    if (map_tol < 1.0)
    {
      map_tol *= (2 * peak_width_); // relative tolerance
    }
    double calculated_window = (2 * peak_width_ + map_tol) * 2;
    OPENMS_LOG_INFO << "RT window size calculated as " << calculated_window << " seconds." << endl;
    return calculated_window;
  }

  const AASequence& FeatureFinderIdentificationAlgorithm::pseudoSequence_()
  {
    // Use a mod that will never occur to make the sequence truly unique and not be converted to an actual modification.
    static const AASequence pseudo = AASequence::fromString("XXX[" + StringUtils::toStr(10000) + "]");
    return pseudo;
  }

  bool FeatureFinderIdentificationAlgorithm::isSeedPseudoMatch_(const IdentificationData::MatchData& match)
  {
    return StringUtils::hasPrefix(match.representation, "XXX");
  }

  bool FeatureFinderIdentificationAlgorithm::isPseudoID_(const IdentificationData::Observation& observation)
  {
    // set on the pseudo IDs of seeds and offset peptides (see addSeeds_() and addOffsetPeptides_())
    return observation.metaValueExists("SeedFeatureID");
  }

  void FeatureFinderIdentificationAlgorithm::removeSeedPseudoIDs_(FeatureMap& features)
  {
    const IdentificationData& data = features.getIdentificationData();
    if (data.empty())
    {
      return;
    }
    // if we have identifications assigned and all are annotated as OffsetPeptide,
    // we mark the feature as also an OffsetPeptide
    for (Feature& f : features)
    {
      const auto ids = f.getLinkedIdentifications(data);
      if (!ids.empty() && std::all_of(ids.begin(), ids.end(),
          [](const IdentificationData::QueryMatches& id) { return id.query->metaValueExists("OffsetPeptide"); }))
      {
        f.setMetaValue("OffsetPeptide", "true");
      }
    }

    // remove the pseudo matches of seeds and offset peptides (of feature candidates of former versions)
    features.eraseMatches([](const IdentificationData::Run&, const IdentificationData::Identification&,
                             const IdentificationData::Match& match) { return isSeedPseudoMatch_(match); });
    // remove the pseudo identifications of seeds and offset peptides
    features.eraseIdentifications([](const IdentificationData::Run&, const IdentificationData::Identification& id)
                                  { return id.getMatches().empty() && isPseudoID_(id); });
  }

  std::pair<double, double> FeatureFinderIdentificationAlgorithm::calculateRTBounds_(
    double rt_min, double rt_max) const
  {
    if (mapping_tolerance_ > 0.0)
    {
      double abs_tol = mapping_tolerance_;
      if (abs_tol < 1.0)
      {
        abs_tol *= (rt_max - rt_min);
      }
      return {rt_min - abs_tol, rt_max + abs_tol};
    }
    return {rt_min, rt_max};
  }

  // ===== End of helper functions =====

  void FeatureFinderIdentificationAlgorithm::checkMSData_() const
  {
    // Without spectra there is nothing to extract chromatograms from, and the
    // extraction below indexes the experiment unconditionally. Fail with a usable
    // message instead of reading out of bounds.
    if (ms_data_.empty())
    {
      throw Exception::IllegalArgument(
        __FILE__,
        __LINE__,
        OPENMS_PRETTY_FUNCTION,
        "No spectra in the MS data passed to FeatureFinderIdentification. Set the MS data via "
        "setFromMS1Data() before calling run(); note that an experiment consumed by another algorithm "
        "may have been left empty.");
    }
  }

  void FeatureFinderIdentificationAlgorithm::run(
    const PeptideIdentificationList& peptides,
    const vector<ProteinIdentification>& proteins,
    FeatureMap& features,
    const FeatureMap& seeds,
    const std::string& spectra_file
    )
  {
    checkMSData_();
    IdentificationData identifications;
    IdentificationDataConverter::importIDs(identifications, proteins, peptides);
    run(std::move(identifications), features, seeds, spectra_file);
  }

  void FeatureFinderIdentificationAlgorithm::run(
    IdentificationData identifications,
    FeatureMap& features,
    const FeatureMap& seeds,
    const std::string& spectra_file
    )
  {
    chrom_data_.clear(true);
    output_library_.clear(true);

    checkMSData_();

    // Check for FAIMS data
    auto faims_groups = IMDataConverter::splitByFAIMSCV(std::move(ms_data_));
    const bool has_faims = faims_groups.size() > 1 || !std::isnan(faims_groups[0].first);

    if (!has_faims)
    {
      // Non-FAIMS data: restore ms_data_ and run directly
      ms_data_ = std::move(faims_groups[0].second);
      runSingleGroup_(std::move(identifications), features, seeds, spectra_file);
      return;
    }

    // FAIMS data: process each CV group separately
    OPENMS_LOG_INFO << "FAIMS data detected with " << faims_groups.size() << " compensation voltage(s)." << endl;

    // Clear combined outputs
    features.clear(true);
    FeatureMap candidates; // of all groups, for candidates_out
    // the FAIMS CV of the features of a group and of its identifications that no feature links; the native IDs of the
    // subordinates (mass traces) get the CV as suffix, as the chromatograms they come from, so that they stay unique
    const auto annotateCV = [](FeatureMap& group, double group_cv)
    {
      const std::string cv_suffix = "_CV" + StringUtils::toStr(group_cv);
      for (auto& feat : group)
      {
        feat.setMetaValue(Constants::UserParam::FAIMS_CV, group_cv);
        for (Feature& sub : feat.getSubordinates())
        {
          if (sub.metaValueExists("native_id")) sub.setMetaValue("native_id", StringUtils::toStr(sub.getMetaValue("native_id")) + cv_suffix);
        }
      }
      for (const auto& unassigned : group.getUnassignedIdentifications())
      {
        IdentificationData::Observation observation = unassigned.query->getObservation();
        observation.setMetaValue(Constants::UserParam::FAIMS_CV, group_cv);
        group.getIdentificationData().findRunByUuid(unassigned.run->getUuid())->replaceObservation(unassigned.query->getId(), observation);
      }
    };

    for (auto& [group_cv, faims_group] : faims_groups)
    {
      OPENMS_LOG_INFO << "Processing FAIMS CV group: " << group_cv << " V" << endl;

      // Filter identifications for this FAIMS CV
      IdentificationData identifications_cv = FAIMSHelper::filterIdentificationsByFAIMSCV(identifications, group_cv);
      Size n_cv = 0;
      for (const auto& id_run : identifications_cv.getRuns())
      {
        n_cv += id_run.getNumberOfIdentifications();
      }

      if (n_cv == 0)
      {
        OPENMS_LOG_INFO << "No peptide IDs for FAIMS CV " << group_cv << " V. Skipping." << endl;
        continue;
      }

      OPENMS_LOG_INFO << "  " << n_cv << " peptide IDs" << endl;

      // Create algorithm instance for this group (use same parameters)
      FeatureFinderIdentificationAlgorithm ffid_group;
      ffid_group.getProgressLogger().setLogType(prog_log_.getLogType());
      ffid_group.setParameters(this->getParameters());
      ffid_group.setFromMS1Data(std::move(faims_group));

      // Seeds found at this CV (DDAWorkflowCommons::calculateSeeds and Biosaur2 label them with FAIMS_CV); seeds
      // without a CV are tried at every CV, like identifications without one
      const FeatureMap seeds_cv = FAIMSHelper::filterFeaturesByFAIMSCV(seeds, group_cv);

      // Run feature detection (the candidates of all groups are written together below)
      FeatureMap features_cv, candidates_cv;
      if (!candidates_out_.empty()) ffid_group.candidates_sink_ = &candidates_cv;
      ffid_group.runSingleGroup_(std::move(identifications_cv), features_cv, seeds_cv, spectra_file);

      // Add the features with their identifications, annotated with the CV, to the results (the runs of the first
      // group are kept), and the candidates likewise
      annotateCV(features_cv, group_cv);
      IdentificationDataConverter::appendFeatures(features, features_cv);
      if (!candidates_out_.empty())
      {
        annotateCV(candidates_cv, group_cv);
        IdentificationDataConverter::appendFeatures(candidates, candidates_cv);
      }

      // Combine chromatograms (their native IDs with the CV as suffix, like the mass traces of the features)
      const std::string cv_suffix = "_CV" + StringUtils::toStr(group_cv);
      for (auto& chrom : ffid_group.getChromatograms().getChromatograms())
      {
        chrom.setMetaValue(Constants::UserParam::FAIMS_CV, group_cv);
        chrom.setNativeID(chrom.getNativeID() + cv_suffix);
        chrom_data_.addChromatogram(std::move(chrom));
      }
    }

    if (!candidates_out_.empty())
    {
      candidates.ensureUniqueId();
      candidates.setPrimaryMSRunPath({spectra_file});
      storeCandidates_(candidates);
    }

    // Warn about library output for FAIMS data
    OPENMS_LOG_WARN << "Warning: Library output is not available for multi-FAIMS data. "
                    << "Each FAIMS CV group has its own assay library." << endl;
    OPENMS_LOG_INFO << "Combined " << features.size() << " features from all FAIMS CV groups." << endl;

    // Optionally merge features from different FAIMS CV groups that represent the same analyte
    if (param_.getValue("faims:merge_features").toBool())
    {
      Size before_merge = features.size();
      FeatureOverlapFilter::mergeFAIMSFeatures(features, faims_merge_rt_tol, faims_merge_mz_tol);
      if (features.size() < before_merge)
      {
        OPENMS_LOG_INFO << "Merged FAIMS features: " << before_merge << " -> " << features.size()
                        << " (" << (before_merge - features.size()) << " features merged)" << endl;
      }
    }

    // Set primary MS run path
    features.setPrimaryMSRunPath({spectra_file});
    features.ensureUniqueId();
  }

  void FeatureFinderIdentificationAlgorithm::runSingleGroup_(
    IdentificationData identifications,
    FeatureMap& features,
    const FeatureMap& seeds,
    const std::string& spectra_file
    )
  {
    // annotate mzML file
    features.setPrimaryMSRunPath({spectra_file}, ms_data_);

    // Check IM format
    double IM_window = param_.getValue("extract:IM_window");
    IMFormat im_format = IMTypes::determineIMFormat(ms_data_, 1);
    bool has_IM = false;
    if (im_format == IMFormat::IM_PEAK)
    {
      has_IM = true;
      for (const auto& spec : ms_data_)
      {
        IMPeakType pt = spec.getIMPeakType();
        if (pt != IMPeakType::UNKNOWN)
        {
          OPENMS_LOG_INFO << "IM peak type: " << imPeakTypeToString(pt) << endl;
          break;
        }
      }
      // Check IM unit and warn if CCS data with small window
      if (IM_window > 0.0)
      {
        DriftTimeUnit im_unit = getIMUnitFromExperiment(ms_data_);
        if (im_unit == DriftTimeUnit::CCS && IM_window < 1.0)
        {
          OPENMS_LOG_WARN << "Warning: Ion mobility data is in CCS units (square angstroms), but "
                          << "IM_window = " << IM_window
                          << " appears to be set for 1/K0 data. "
                          << "For CCS data, consider using larger values (e.g., 10-50)." << '\n';
        }
      }
    }
    else if (im_format != IMFormat::NONE) // has IM but wrong format
    {
      OPENMS_LOG_ERROR << "Wrong IM format detected. Expecting in concatenated format (float data arrays)" << std::endl;
    }

    // Initialize feature finder with appropriate parameters
    initializeFeatureFinder_();

    // Calculate RT window if not already set
    rt_window_ = calculateRTWindow_();

    //-------------------------------------------------------------
    // prepare peptide map
    //-------------------------------------------------------------
    OPENMS_LOG_INFO << "Preparing mapping of peptide data..." << endl;
    peptide_map_.clear();
    unassignedIDs_.clear();
    collectEntries_(std::move(identifications));

    // Pseudo identifications (of seeds and offset peptides) are written with the feature candidates, so they need a
    // run: the first one, which is added if there is none (and removed again with the pseudo identifications).
    const bool add_pseudo_ids = !seeds.empty() || add_mass_offset_peptides_ > 0.0;
    if (add_pseudo_ids)
    {
      addPseudoRun_();
    }

    // Reserve enough space for all possible seeds
    {
      Size max_size = entries_.size() + seeds.size();
      if (add_mass_offset_peptides_)
      {
        max_size *= 2;
      }
      entries_.reserve(max_size);
    }

    for (Size i = 0; i < entries_.size(); ++i)
    {
      addPeptideToMap_(i, peptide_map_);
    }

    // Calculate global IM statistics BEFORE adding seeds
    // This ensures we only learn from real peptide identifications with IM data
    // and don't need to check/skip seeds during calculation
    calculateGlobalIMStats_();

    // TODO make sure that only assembled traces (more than one trace -> has a charge) if FFMetabo is used
    // see FeatureFindingMetabo: defaults_.setValue("remove_single_traces", "false", "Remove unassembled traces (single traces).");
    Size seeds_added = addSeeds_(seeds);
    OPENMS_LOG_INFO << "#Seeds without RT and m/z overlap with identified peptides added: " << seeds_added << endl;

    if (add_mass_offset_peptides_ > 0.0)
    {
      Size n_added = addOffsetPeptides_(add_mass_offset_peptides_);
      OPENMS_LOG_INFO << "#Offset peptides without RT and m/z overlap with other peptides added: " << n_added << endl;
    }

    n_peptides_ = peptide_map_.size();

    // the MS1 data (not needed anymore otherwise), for the chromatogram extraction and the MS1 scores of OpenSWATH
    std::shared_ptr<PeakMap> shared = std::make_shared<PeakMap>(std::move(ms_data_));
    ms_data_.reset();
    OpenSwath::SpectrumAccessPtr spec_temp =
        SimpleOpenMSSpectraFactory::getSpectrumAccessOpenMSPtr(shared);
    feat_finder_.setMS1Map(spec_temp);
    OpenSwath::SwathMap swath_map;
    swath_map.sptr = spec_temp;

    PeptideRefRTMap ref_rt_map;

    if (debug_level_ >= 668)
    {
      OPENMS_LOG_INFO << "Creating full assay library for debugging." << endl;
      // Warning: this step is pretty inefficient, since it does the whole library generation twice
      // Really use for debug only
      createAssayLibrary_(peptide_map_.begin(), peptide_map_.end(), ref_rt_map, false);
      cout << "Writing debug.traml file." << endl;
      FileHandler().storeTransitions("debug.traml", library_);
      ref_rt_map.clear();
      library_.clear(true);
    }

    //-------------------------------------------------------------
    // run feature detection
    //-------------------------------------------------------------
    // batches of batch_size_ peptides; the last batch also takes the remaining ones (if there are fewer peptides than
    // batch_size_, all of them form one batch)
    const Size n_batches = std::max<Size>(1, peptide_map_.size() / batch_size_);
    //Note: progress only works in non-debug when no logs come in-between
    getProgressLogger().startProgress(0, n_batches, "Creating assay library and extracting chromatograms");
    auto batch_begin = peptide_map_.begin();
    for (Size batch = 0; batch < n_batches; ++batch)
    {
      const auto batch_end = (batch + 1 == n_batches) ? peptide_map_.end() : std::next(batch_begin, batch_size_);
      //TODO since ref_rt_map is only used after chunking, we could create
      // maps per chunk and merge them in the end. Would help in parallelizing as well.
      // fills library_ (TargetedExperiment)
      createAssayLibrary_(batch_begin, batch_end, ref_rt_map);
      batch_begin = batch_end;
      OPENMS_LOG_DEBUG << "#Transitions: " << library_.getTransitions().size() << endl;

      // ChromatogramExtractor::prepare_coordinates / return_chromatogram
      // take OpenSwath::LightTargetedExperiment (issue #7284 cleanup). The
      // NaN window relies on rt_start/rt_end now carried on LightCompound,
      // populated by convertTargetedExp from library_.peptides[*].rts.
      // The feature detection below uses the same light library.
      OpenSwath::LightTargetedExperiment light_library;
      OpenSwathDataAccessHelper::convertTargetedExp(library_, light_library);

      ChromatogramExtractor extractor;
      std::shared_ptr<PeakMap> chrom_batch = std::make_shared<PeakMap>();
      {
        vector<OpenSwath::ChromatogramPtr> chrom_temp;
        vector<ChromatogramExtractor::ExtractionCoordinates> coords;
        // take entries in light_library and put to chrom_temp and coords
        extractor.prepare_coordinates(chrom_temp, coords, light_library,
                                      numeric_limits<double>::quiet_NaN(), false);

        // a negative IM window disables the IM filtering
        const double im_extraction_window = (has_IM && IM_window > 0.0) ? IM_window : -1.0;
        extractor.extractChromatograms(spec_temp, chrom_temp, coords, mz_window_,
                                       mz_window_ppm_, im_extraction_window, "tophat");

        extractor.return_chromatogram(chrom_temp, coords, light_library, (*shared)[0],
                                      chrom_batch->getChromatograms(), false);
      }

      OPENMS_LOG_DEBUG << "Extracted " << chrom_batch->getNrChromatograms()
                       << " chromatogram(s)." << endl;

      OPENMS_LOG_DEBUG << "Detecting chromatographic peaks..." << endl;
      // suppress status output from OpenSWATH, unless in debug mode:
      std::optional<Logger::LogSinkGuard> log_guard; // RAII: re-inserts cout on scope exit (exception-safe)
      if (debug_level_ < 1)
      {
        log_guard.emplace(getThreadLocalLogInfo(), cout);
      }
      MRMFeatureFinderScoring::TransitionGroupMapType transition_group_map;
      feat_finder_.pickExperiment(SimpleOpenMSSpectraFactory::getSpectrumAccessOpenMSPtr(chrom_batch), features,
                                  light_library, TransformationDescription(), {swath_map}, transition_group_map);
      if (keep_chromatograms_)
      {
        auto& kept = chrom_data_.getChromatograms();
        auto& batch_chroms = chrom_batch->getChromatograms();
        kept.insert(kept.end(), std::make_move_iterator(batch_chroms.begin()), std::make_move_iterator(batch_chroms.end()));
      }
      // Accumulate library entries for output before clearing
      output_library_ += std::move(library_);
      library_.clear(true);
      getProgressLogger().setProgress(batch + 1);
    }
    getProgressLogger().endProgress();
    // free up the memory of the MS1 data
    feat_finder_.setMS1Map(nullptr);
    swath_map.sptr.reset();
    spec_temp.reset();
    shared.reset();

    OPENMS_LOG_INFO << "Found " << features.size() << " feature candidates in total."
                    << endl;

    // complete feature annotation:
    vector<vector<Size>> feature_ids;
    vector<Size> unassigned;
    annotateFeatures_(features, ref_rt_map, feature_ids, unassigned);

    // sort everything (the features with the identifications assigned to them):
    sortUnassigned_(unassigned);
    sortFeatures_(features, &feature_ids);

    // the identifications, before the feature candidates are written
    setOutputIdentifications_(features, feature_ids, unassigned);

    postProcess_(features);
    statistics_(features);

    // remove all pseudo identifications (seeds and offset peptides), and the run added for them
    removeSeedPseudoIDs_(features);
    if (pseudo_run_added_)
    {
      features.getIdentificationData().clear();
    }

    // add back ignored PSMs
    for (Size index : unassignedIDs_)
    {
      addOutputIdentification_(features.getIdentificationData(), entries_[index], nullptr);
    }
    entries_.clear();

    features.ensureUniqueId();
  }

  void FeatureFinderIdentificationAlgorithm::postProcess_(FeatureMap & features, bool store_candidates)
  {
    // make sure proper unique ids get assigned to all features
    features.ensureUniqueId();

    // store feature candidates before filtering
    if (candidates_sink_ != nullptr)
    {
      *candidates_sink_ = features; // FAIMS CV group: run() writes the candidates of all groups
    }
    else if (store_candidates && !candidates_out_.empty())
    {
      storeCandidates_(features);
    }

    filterFeatures_(features);
    OPENMS_LOG_INFO << features.size() << " features left after filtering." << endl;

    if (features.empty()) return; // elution model fit throws on empty features

    //TODO MRMFeatureFinderScoring already does an ElutionModel scoring. It uses EMG fitting.
    // Would be nice if we could only do the fitting once, since it is one of the bottlenecks.
    // What is the intention of this post-processing here anyway? Does it filter anything?
    // If so, why not filter based on the corresponding Swath/MRM score?
    if (elution_model_ != "none")
    {
      ElutionModelFitter emf;
      Param emf_params = param_.copy("model:", true);
      emf_params.remove("type");
      emf_params.setValue("asymmetric",
                          (elution_model_ == "asymmetric") ? "true" : "false");
      emf.setParameters(emf_params);
      emf.fitElutionModels(features);
    }
    else if (!candidates_out_.empty()) // hulls not needed, remove them
    {
      for (auto & feat : features)
      {
        for (auto & sub : feat.getSubordinates())
        {
          sub.getConvexHulls().clear();
        }
      }
    }

  }

  void FeatureFinderIdentificationAlgorithm::storeCandidates_(const FeatureMap& candidates) const
  {
    FileTypes::Type candidates_out_type = FileHandler::getType(candidates_out_);
    if (candidates_out_type != FileTypes::FEATUREPARQUET)
      candidates_out_type = FileTypes::FEATUREXML;
    FileHandler().storeFeatures(candidates_out_, candidates, {candidates_out_type});
  }

  void FeatureFinderIdentificationAlgorithm::runOnCandidates(FeatureMap & features)
  {
    // candidates of a file (e.g. featureXML) have peptide identifications
    const IdentificationData& data = features.getIdentificationData();

    // extract ID information for statistics:
    set<std::string> sequences;
    for (const auto& id : features.getUnassignedIdentifications())
    {
      sequences.insert(sequenceKey_(id));
    }
    for (const Feature& feat : features)
    {
      const auto ids = feat.getLinkedIdentifications(data);
      if (ids.empty())
      {
        continue;
      }
      sequences.insert(sequenceKey_(ids[0]));
    }
    n_peptides_ = sequences.size();

    // sort the features (the unassigned identifications keep the order of the candidates):
    sortFeatures_(features);

    const bool faims = std::any_of(features.begin(), features.end(),
      [](const Feature& feat) { return feat.metaValueExists(Constants::UserParam::FAIMS_CV); });
    if (!faims)
    {
      postProcess_(features);
    }
    else
    {
      // candidates of FAIMS data (annotated with their CV by run()): post-process the features of each CV separately,
      // as run() does - ElutionModelFitter takes its outlier limits and the imputation of failed fits from all
      // features it gets
      // Each group gets the identification data of the candidates, so that its features keep their identifications;
      // the features that no group keeps are then erased with the identifications that only they link.
      features.ensureUniqueId();
      if (!candidates_out_.empty()) storeCandidates_(features); // all CVs at once
      std::map<std::optional<double>, FeatureMap> cv_groups;
      for (const Feature& feat : features)
      {
        std::optional<double> cv;
        if (feat.metaValueExists(Constants::UserParam::FAIMS_CV)) cv = double(feat.getMetaValue(Constants::UserParam::FAIMS_CV));
        auto [group, added] = cv_groups.try_emplace(cv);
        if (added) group->second.getIdentificationData() = features.getIdentificationData();
        group->second.push_back(feat);
      }
      std::vector<Feature> kept;
      std::set<UInt64> kept_ids;
      for (auto& [cv, group] : cv_groups)
      {
        postProcess_(group, false);
        for (Feature& feat : group)
        {
          kept_ids.insert(feat.getUniqueId());
          kept.push_back(std::move(feat));
        }
      }
      features.eraseFeatures([&kept_ids](const Feature& feat) { return !kept_ids.contains(feat.getUniqueId()); });
      features.clear(false);
      for (Feature& feat : kept) features.push_back(std::move(feat));
    }

    statistics_(features);

    // remove all pseudo identifications (seeds and offset peptides), which the candidates keep
    removeSeedPseudoIDs_(features);

    // candidates of FAIMS data (annotated with their CV by run()): merge across CVs as run() does
    if (param_.getValue("faims:merge_features").toBool())
    {
      FeatureOverlapFilter::mergeFAIMSFeatures(features, faims_merge_rt_tol, faims_merge_mz_tol);
    }
  }

  std::string FeatureFinderIdentificationAlgorithm::sequenceKey_(const IdentificationData::QueryMatches& id)
  {
    // a pseudo identification (of a seed or offset peptide) has no match
    return id.matches.empty() ? pseudoSequence_().toString() : id.matches[0]->representation;
  }

  void FeatureFinderIdentificationAlgorithm::sortFeatures_(FeatureMap& features, vector<vector<Size>>* feature_ids)
  {
    // by peptide reference, RT
    const vector<Size> order = orderByKey(features,
      [](const Feature& feat) { return std::make_pair(StringUtils::toStr(feat.getMetaValue("PeptideRef")), feat.getRT()); });
    applyOrder(features, order);
    if (feature_ids != nullptr) applyOrder(*feature_ids, order);
  }

  void FeatureFinderIdentificationAlgorithm::sortUnassigned_(vector<Size>& unassigned) const
  {
    // by sequence, charge, RT
    applyOrder(unassigned, orderByKey(unassigned, [this](Size index)
      {
        const IDEntry& entry = entries_[index];
        return std::make_tuple(entry.sequence.toString(), entry.charge, entry.rt);
      }));
  }

  void FeatureFinderIdentificationAlgorithm::statistics_(FeatureMap const & features) const
  {
    set<std::string> quantified;
    const IdentificationData& data = features.getIdentificationData();
    for (const auto& f : features)
    {
      if (f.getIntensity() > 0.0)
      {
        const auto ids = f.getLinkedIdentifications(data);
        if (!ids.empty())
        {
          quantified.insert(sequenceKey_(ids[0]));
        }
      }
    }
    const Size n_missing = n_peptides_ > quantified.size()
      ? n_peptides_ - quantified.size()
      : 0;

    OPENMS_LOG_INFO << "\nSummary statistics (counting distinct peptides including "
      "PTMs):\n"
             << n_peptides_ << " peptides identified\n"
             << quantified.size() << " peptides with features\n"
             << n_missing
             << " peptides without features\n" << endl;

  }

  void FeatureFinderIdentificationAlgorithm::calculateGlobalIMStats_()
  {
    // Update ranges from MS data to get IM range from raw data
    ms_data_.updateRanges();

    // Try to get IM range from MS data (will throw if no IM data available)
    IMStats global_im_stats;
    try
    {
      global_im_stats.min = ms_data_.getMinMobility();
      global_im_stats.max = ms_data_.getMaxMobility();
    }
    catch (const Exception::InvalidRange&)
    {
      OPENMS_LOG_DEBUG << "No IM data found in MS data." << endl;
      return;
    }

    // Calculate median from peptide identifications for robust central tendency
    // (more representative of where peptides actually elute than data range center)
    std::vector<double> im_values_from_ids;

    // Collect IM values from all peptide identifications
    // Note: This is called BEFORE adding seeds, so we only see real identifications
    for (const auto& pep_entry : peptide_map_)
    {
      const ChargeMap& charge_map = pep_entry.second;
      for (const auto& charge_entry : charge_map)
      {
        for (const auto& rt_pepid : charge_entry.second)
        {
          const IDEntry& pep_id = entries_[rt_pepid.second];
          const double im = (double)pep_id.observation.getMetaValue(Constants::UserParam::IM, -1.0);
          if (im >= 0.0)  // Only collect valid IM values (>= 0.0 matches ChromatogramExtractor)
          {
            im_values_from_ids.push_back(im);
          }
        }
      }
    }

    // If we have ID-based IM values, use them for median calculation
    // Otherwise, use center of data range as fallback
    if (!im_values_from_ids.empty())
    {
      global_im_stats.median = Math::median(im_values_from_ids.begin(), im_values_from_ids.end());

      OPENMS_LOG_INFO << "Global IM statistics: median=" << global_im_stats.median
                      << " (from " << im_values_from_ids.size() << " identifications), "
                      << "min=" << global_im_stats.min << ", "
                      << "max=" << global_im_stats.max << " (from MS data range)" << endl;
    }
    else
    {
      // No IDs with IM annotation - use center of data range
      global_im_stats.median = (global_im_stats.min + global_im_stats.max) / 2.0;

      OPENMS_LOG_INFO << "Global IM statistics: median=" << global_im_stats.median
                      << " (center of data range), "
                      << "min=" << global_im_stats.min << ", "
                      << "max=" << global_im_stats.max << " (from MS data range)" << endl;
    }
  }

  FeatureFinderIdentificationAlgorithm::IMStats
  FeatureFinderIdentificationAlgorithm::getRTRegionIMStats_(const RTRegion& r) const
  {
    IMStats stats;
    const ChargeMap& cm = r.ids;
    std::vector<double> im_values;
    Size n_ids_without_im = 0;

    // Collect all IM values from the IDs in this region
    for (const auto& e : cm)
    {
      for (const auto& rt_pepidptr : e.second)
      {
        const IDEntry& pep_id = entries_[rt_pepidptr.second];
        const double im = (double)pep_id.observation.getMetaValue(Constants::UserParam::IM, -1.0);

        if (im < 0.0)
        {
          // ID without IM (negative value) - skip this ID but continue with others
          n_ids_without_im++;
          OPENMS_LOG_DEBUG << "Identification at RT " << pep_id.rt
                           << " lacks IM annotation - skipping for IM statistics" << endl;
        }
        else
        {
          im_values.push_back(im); // includes 0.0 as valid IM value
        }
      }
    }

    if (im_values.empty())
    {
      return stats; // Return empty stats
    }

    // Calculate statistics
    std::sort(im_values.begin(), im_values.end());

    stats.min = im_values.front();
    stats.max = im_values.back();
    stats.median = Math::median(im_values.begin(), im_values.end(), true);

    if (n_ids_without_im > 0)
    {
      OPENMS_LOG_INFO << "Calculated IM statistics from " << im_values.size() << " IDs with IM data "
                      << "(skipped " << n_ids_without_im << " IDs without IM annotation)" << endl;
    }

    return stats;
  }

  void FeatureFinderIdentificationAlgorithm::createAssayLibrary_(
    const PeptideMap::iterator& begin, 
    const PeptideMap::iterator& end, 
    PeptideRefRTMap& ref_rt_map, 
    bool clear_IDs)
  {
    std::set<std::string> protein_accessions;

    Size seedcount = 0;

    // isotope distributions of the assays: n_isotopes_ isotopes, or those above isotope_pmin_ (if set)
    //TODO Why 10? Document constant?
    const Size n_isotopes = (isotope_pmin_ > 0.0) ? 10 : n_isotopes_;
    auto trim_isotopes = [this](IsotopeDistribution& iso_dist)
    {
      if (isotope_pmin_ > 0.0)
      {
        iso_dist.trimLeft(isotope_pmin_);
        iso_dist.trimRight(isotope_pmin_);
        iso_dist.renormalize();
      }
    };
    // Set the drift time of the (reused) assay peptide to the median IM (more robust than the mean) and store the IM
    // statistics for the feature annotation; without IM data reset it to -1 (no IM filtering).
    // Checks >= 0.0 to match ChromatogramExtractor's IM filtering logic.
    auto set_drift_time = [this](TargetedExperiment::Peptide& peptide, const IMStats& im_stats)
    {
      if (im_stats.median >= 0.0)
      {
        peptide.setDriftTime(im_stats.median);
        im_stats_[peptide.id] = im_stats;
      }
      else
      {
        peptide.setDriftTime(-1.0);
      }
    };

    for (auto pm_it = begin;
         pm_it != end; ++pm_it)
    {
      TargetedExperiment::Peptide peptide;
      const AASequence &seq = pm_it->first;


      // @NOTE: Technically, "TargetedExperiment::Peptide" stores the unmodified
      // sequence and the modifications separately. Unfortunately, creating the
      // modifications vector is complex and there is currently no convenient
      // conversion function (see "TargetedExperimentHelper::getAASequence" for
      // the reverse conversion). However, "Peptide" is later converted to
      // "OpenSwath::LightPeptide" anyway, and this is done via "AASequence"
      // (see "OpenSwathDataAccessHelper::convertTargetedPeptide"). So for our
      // purposes it works to just store the sequence including modifications in
      // "Peptide".

      // for now, seeds are stored in the same PeptideRefMap, all
      // under the same fake sequence key entry
      // TODO add own data structure for them
      if (seq == pseudoSequence_()) // seeds (and offset peptides)
      {
        // This will force the SWATH scores to consider it like an unidentified peptide and e.g. use averagine isotopes
        peptide.sequence = "";
        // we do not have to aggregate their retention times, therefore just
        // iterate over the entries
        const ChargeMap& cm = pm_it->second;
        for (const auto& charge_rtmap : cm)
        {
          Int charge = charge_rtmap.first;
          for (const auto& rt_pep : charge_rtmap.second)
          {
            // since we don't know their IDs, seeds will all need a different grouplabel in SWATH
            // to not be combined
            seedcount++;

            const IDEntry& seed = entries_[rt_pep.second];
            double mz = seed.mz;
            double rt = seed.rt;
            std::string uid = StringUtils::toStr(seed.observation.getMetaValue("SeedFeatureID"));

            // The seed count makes it unique. It comes first because the features are sorted by this reference,
            // and the UID is drawn at random (from a time-dependent seed, unless in test mode): a reference that
            // started with it would put the seed features in a different order in every process.
            std::string peptide_id = peptide.sequence + "[" + StringUtils::toStr(seedcount) + "][" + uid + "]/" + StringUtils::toStr(charge);
            peptide.setChargeState(charge);
            peptide.id = peptide_id;
            peptide.protein_refs = {"not_available"};
            peptide.setPeptideGroupLabel(peptide_id);

            //create an entry in the "output" ref_rt_map
            RTMap &peptide_ids = ref_rt_map[peptide_id];

            // get isotope distribution for peptide:
            IsotopeDistribution iso_dist = CoarseIsotopePatternGenerator(n_isotopes)
                .estimateFromPeptideWeight(mz * charge - charge * Constants::PROTON_MASS_U);
            trim_isotopes(iso_dist);

            double rt_tolerance = seed_rt_window_ / 2.0;

            // store beginning and end of RT region: here we only need one entry
            peptide.rts.clear();
            addPeptideRT_(peptide, rt - rt_tolerance);
            addPeptideRT_(peptide, rt + rt_tolerance);

            // Use IM from seed if annotated (some feature finders provide IM) as median, min and max
            // If not annotated -> full IM range extraction
            const double seed_im = seed.observation.getMetaValue(Constants::UserParam::IM, -1.0);
            set_drift_time(peptide, {seed_im, seed_im, seed_im});

            library_.addPeptide(peptide);
            generateTransitions_(peptide.id, mz, charge, iso_dist);
            peptide_ids.emplace(rt_pep);
          }
        }
      }
      else
      {
        peptide.sequence = seq.toString();
        // keep track of protein accessions:
        set<std::string> current_accessions;
        
        // the proteins of the (best) match of the first identification
        current_accessions = entries_[pm_it->second.begin()->second.begin()->second].match->extractProteinAccessionsSet();
        protein_accessions.insert(current_accessions.begin(),
                                  current_accessions.end());
        // missing protein accession would crash OpenSWATH algorithms:
        if (current_accessions.empty())
        {
          current_accessions.insert("not_available");
        }

        peptide.protein_refs = vector<std::string>(current_accessions.begin(),
                                              current_accessions.end());
        // get regions in RT which peptide eludes (ideally only one):
        std::vector<RTRegion> rt_regions;
        getRTRegions_(pm_it->second, rt_regions, clear_IDs);

        // note: IM values are stored in the identifications for the different
        // peptides, charges, and regions
        // IM statistics (median, min, max) of the peptide per region, over all charge states
        // (Note: because it is the same peptide the IM should not differ that much)
        std::vector<IMStats> region_im_stats;
        region_im_stats.reserve(rt_regions.size());
        for (const RTRegion& reg : rt_regions)
        {
          region_im_stats.push_back(getRTRegionIMStats_(reg));
        }

        // get isotope distribution for peptide:
        IsotopeDistribution iso_dist =
            seq.getFormula(Residue::Full, 0).getIsotopeDistribution(CoarseIsotopePatternGenerator(n_isotopes));
        trim_isotopes(iso_dist);

        // go through different charge states:
        for (ChargeMap::const_iterator cm_it = pm_it->second.begin();
             cm_it != pm_it->second.end(); ++cm_it)
        {
          Int charge = cm_it->first;

          double mz = seq.getMZ(charge);
          OPENMS_LOG_DEBUG << "\nPeptide " << peptide.sequence << "/" << charge << " (m/z: " << mz << "):" << endl;
          peptide.setChargeState(charge);
          std::string peptide_id = peptide.sequence + "/" + StringUtils::toStr(charge);

          // we want to detect one feature per peptide and charge state - if there
          // are multiple RT regions, group them together:
          peptide.setPeptideGroupLabel(peptide_id);
          peptide.rts.clear();
          Size counter = 0;
          // accumulate IDs over multiple regions:
          RTMap &peptide_ids = ref_rt_map[peptide_id];
          for (Size reg_index = 0; reg_index < rt_regions.size(); ++reg_index)
          {
            const RTRegion& reg = rt_regions[reg_index];
            const auto ids_it = reg.ids.find(charge);
            if (ids_it == reg.ids.end())
            {
              continue;
            }
            OPENMS_LOG_DEBUG_NOFILE << "Charge " << charge << ", Region# " << counter + 1 << " (RT: "
                             << float(reg.start) << "-" << float(reg.end)
                             << ", size " << float(reg.end - reg.start) << ")"
                             << endl;

            peptide.id = peptide_id;
            if (rt_regions.size() > 1)
              peptide.id += ":" + StringUtils::toStr(++counter);

            // store beginning and end of RT region:
            peptide.rts.clear();
            addPeptideRT_(peptide, reg.start);
            addPeptideRT_(peptide, reg.end);

            set_drift_time(peptide, region_im_stats[reg_index]);

            library_.addPeptide(peptide);
            generateTransitions_(peptide.id, mz, charge, iso_dist);
            peptide_ids.insert(ids_it->second.begin(), ids_it->second.end());
          }
        }
      }
    }
    // add proteins to library:
    for (std::string const &acc : protein_accessions)
    {
      TargetedExperiment::Protein protein;
      protein.id = acc;
      library_.addProtein(protein);
    }
  }

  // extract RT regions of identified peptides (from charge map)
  void FeatureFinderIdentificationAlgorithm::getRTRegions_(
    ChargeMap& peptide_data,
    std::vector<RTRegion>& rt_regions,
    bool clear_IDs) const
  {
    // use RTs from all charge states of a single peptide to get a more complete picture:
    std::vector<double> rts;
    for (auto& cm : peptide_data)
    {
      for (auto& rt : cm.second)
      {
        rts.push_back(rt.first);
      }
    }
    sort(rts.begin(), rts.end());
    double rt_tolerance = rt_window_ / 2.0;

    for (auto& rt : rts)
    {
        if (rt_regions.empty() || rt_regions.back().end < rt - rt_tolerance)
            rt_regions.push_back({rt - rt_tolerance, rt + rt_tolerance, ChargeMap()});
        else
            rt_regions.back().end = rt + rt_tolerance;
    }

    // sort the peptide IDs into the regions:
    for (auto& cm : peptide_data)
    {
      // regions are sorted by RT, as are IDs, so just iterate linearly:
      std::vector<RTRegion>::iterator reg_it = rt_regions.begin();
      int charge = cm.first;

      for (auto& rt : cm.second)
      {
        // while RT larger than current region end: skip to next region (or end)
        while (rt.first > reg_it->end) 
        {
          ++reg_it;
        }
         // insert RT and peptide id object into multimap (for current charge of the peptide)
        reg_it->ids[charge].insert(rt);
      }
      if (clear_IDs)
      {
        // ID references no longer needed (now stored in the RT regions):
        cm.second.clear();
      }
    }
  }

  void FeatureFinderIdentificationAlgorithm::addPeptideRT_(TargetedExperiment::Peptide& peptide, double rt) const
  {
    TargetedExperiment::RetentionTime te_rt;
    te_rt.setRT(rt);
    te_rt.retention_time_type = TargetedExperimentHelper::RetentionTime::RTType::NORMALIZED;
    peptide.rts.push_back(te_rt);
  }

  void FeatureFinderIdentificationAlgorithm::generateTransitions_(
    const std::string& peptide_id, 
    double mz, 
    Int charge,
    const IsotopeDistribution& iso_dist)
  {
    // go through different isotopes:
    Size counter = 0;
    for (const Peak1D& iso : iso_dist)
    {
      ReactionMonitoringTransition transition;
      std::string annotation = "i" + StringUtils::toStr(counter + 1);
      std::string transition_name = peptide_id + "_" + annotation;

      transition.setNativeID(transition_name);
      transition.setPrecursorMZ(mz);
      transition.setProductMZ(mz + Constants::C13C12_MASSDIFF_U * float(counter) / charge);
      transition.setLibraryIntensity(iso.getIntensity());
      transition.setMetaValue("annotation", annotation);
      transition.setPeptideRef(peptide_id);

      //TODO what about transition charge? A lot of DIA scores depend on it and default to charge 1 otherwise.
      library_.addTransition(transition);
      isotope_probs_[transition_name] = iso.getIntensity();
      ++counter;
    }
  }

  void FeatureFinderIdentificationAlgorithm::annotateFeaturesFinalizeAssay_(
    FeatureMap& features, map<Size, vector<Size> >& feat_ids,
    RTMap& rt_ids, vector<vector<Size>>& feature_ids, vector<Size>& unassigned)
  {
    set<Size> assigned_ids;
    if (!feat_ids.empty())
    {
      // find the "best" feature (with the most IDs):
      Size best_index = 0;
      Size best_count = 0;
      for (const auto& [current_index, current_ids] : feat_ids)
      {
        Size current_count = current_ids.size();
        if ((current_count > best_count) ||
            ((current_count == best_count) && // break ties by intensity
             (features[current_index].getIntensity() >
              features[best_index].getIntensity())))
        {
          best_count = current_count;
          best_index = current_index;
        }
      }
      // assign IDs:
      if (best_count > 0)
      {
        // we define the (one) feature with most matching IDs as correct:
        const vector<Size>& best_ids = feat_ids[best_index];
        features[best_index].setMetaValue("feature_class", "positive");
        feature_ids[best_index] = best_ids;
        assigned_ids.insert(best_ids.begin(), best_ids.end());
      }
    }
    // store unassigned IDs from the current RT region:
    for (const auto& [rt, pep_id] : rt_ids)
    {
      if (!assigned_ids.contains(pep_id))
      {
        unassigned.push_back(pep_id);
      }
    }
    // clean-up:
    feat_ids.clear();
    rt_ids.clear();
  }

  void FeatureFinderIdentificationAlgorithm::annotateFeatures_(FeatureMap& features, PeptideRefRTMap& ref_rt_map,
                                                               vector<vector<Size>>& feature_ids, vector<Size>& unassigned)
  {
    std::string previous_ref, peptide_ref;
    Size i = 0;
    map<Size, vector<Size> > feat_ids;
    feature_ids.assign(features.size(), {});
    unassigned.clear();
    // the identifications of the assays generated by OpenSWATH: the charge of a feature is that of its assay
    const IdentificationData assays = std::move(features.getIdentificationData());
    features.getIdentificationData().clear();
    for (Feature& feat : features)
    {
      feat.setMZ(feat.getMetaValue("PrecursorMZ"));
      const auto identifications = feat.getLinkedIdentifications(assays);
      if (!identifications.empty() && !identifications[0].matches.empty())
      {
        feat.setCharge(identifications[0].matches[0]->charge);
      }
      else // an assay without match (e.g. of an offset peptide without sequence): the charge of the assay
      {
        feat.setCharge(output_library_.getPeptideByRef(feat.getMetaValue("PeptideRef")).getChargeState());
      }
      ensureConvexHulls_(feat);
      // remove the identifications of the assays (the feature gets the identifications that support it)
      feat.getIDQueries().clear();
      feat.getIDMatches().clear();
      // annotate subordinates with theoretical isotope intensities:
      for (Feature& sub : feat.getSubordinates())
      {
        std::string native_id = StringUtils::toStr(sub.getMetaValue("native_id"));
        sub.setMetaValue("isotope_probability", isotope_probs_[native_id]);
      }

      peptide_ref = StringUtils::toStr(feat.getMetaValue("PeptideRef"));

      // Annotate feature with ion mobility statistics (if available)
      // This provides QC metrics for IM-enabled experiments:
      // - IM_median: robust central IM value used for chromatogram extraction
      // - IM_min/max: spread of IM distribution (large spread may indicate issues)
      // Note: Uses full peptide ref (with region number) as this is the key in im_stats_
      if (auto stats_it = im_stats_.find(peptide_ref); stats_it != im_stats_.end())
      {
        const IMStats& stats = stats_it->second;
        feat.setMetaValue("IM_median", stats.median);
        feat.setMetaValue("IM_min", stats.min);
        feat.setMetaValue("IM_max", stats.max);
      }

      // remove region number, if present:
      Size pos_slash = peptide_ref.rfind('/');
      Size pos_colon = peptide_ref.find(':', pos_slash + 2);
      peptide_ref = StringUtils::substr(peptide_ref, 0, pos_colon);

      if (peptide_ref != previous_ref)
      {
        if (!previous_ref.empty())
        {
          annotateFeaturesFinalizeAssay_(
            features, feat_ids, ref_rt_map[previous_ref], feature_ids, unassigned);
        }
        previous_ref = peptide_ref;
      }

      RTMap& rt_ids = ref_rt_map[peptide_ref];

      if (rt_ids.empty())
      {
        OPENMS_LOG_DEBUG << "PeptideRefs in RTMap:" << endl;
        for (const auto& rtm : ref_rt_map)
        {
          OPENMS_LOG_DEBUG << rtm.first << endl;
        }

        throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "No peptide IDs for peptide '" + std::string(peptide_ref) + "' stored as '" + StringUtils::toStr(feat.getMetaValue("PeptideRef")) + "'.");
      }

      // map IDs to features (based on RT):
      double rt_min = (double)features[i].getMetaValue("leftWidth");
      double rt_max = (double)features[i].getMetaValue("rightWidth");
      std::tie(rt_min, rt_max) = calculateRTBounds_(rt_min, rt_max);

      RTMap::const_iterator lower = rt_ids.lower_bound(rt_min);
      RTMap::const_iterator upper = rt_ids.upper_bound(rt_max);
      int id_count = 0;
      for (; lower != upper; ++lower)
      {
        feat_ids[i].push_back(lower->second);
        ++id_count;
      }
      // "total" only includes IDs from this RT region:
      feat.setMetaValue("n_total_ids", rt_ids.size());
      feat.setMetaValue("n_matching_ids", id_count);
      if (id_count > 0) // matching IDs -> feature may be correct
      {
        feat.setMetaValue("feature_class", "ambiguous");
      }
      else // no matching IDs -> feature is wrong
      {
        feat.setMetaValue("feature_class", "negative");
      }

      ++i;
    }
    // set of features from the last assay:
    annotateFeaturesFinalizeAssay_(features, feat_ids,
                                   ref_rt_map[peptide_ref], feature_ids, unassigned);
    // store unassigned peptide IDs from assays that did not generate any
    // feature candidates:
    // (the IDs of the other assays were cleared by '...FinalizeAssay()')
    for (const auto& [ref, rt_ids] : ref_rt_map)
    {
      for (const auto& [rt, pep_id] : rt_ids)
      {
        unassigned.push_back(pep_id);
      }
    }
  }

  void FeatureFinderIdentificationAlgorithm::ensureConvexHulls_(Feature& feature) const
  {
    if (feature.getConvexHulls().empty()) // add hulls for mass traces
    {
      double rt_min = (double)feature.getMetaValue("leftWidth");
      double rt_max = (double)feature.getMetaValue("rightWidth");
      for (Feature& sub : feature.getSubordinates())
      {
        double abs_mz_tol = mz_window_ / 2.0;
        if (mz_window_ppm_)
        {
          abs_mz_tol = sub.getMZ() * abs_mz_tol * 1.0e-6;
        }
        ConvexHull2D hull;
        hull.addPoint(DPosition<2>(rt_min, sub.getMZ() - abs_mz_tol));
        hull.addPoint(DPosition<2>(rt_min, sub.getMZ() + abs_mz_tol));
        hull.addPoint(DPosition<2>(rt_max, sub.getMZ() - abs_mz_tol));
        hull.addPoint(DPosition<2>(rt_max, sub.getMZ() + abs_mz_tol));
        feature.getConvexHulls().push_back(hull);
      }
    }
  }

  void FeatureFinderIdentificationAlgorithm::addPeptideToMap_(Size index, PeptideMap& peptide_map)
  {
    IDEntry& peptide = entries_[index];
    const bool pseudo = isPseudoID_(peptide.observation);
    if (!peptide.match && !pseudo) // an identification without match
    {
      return;
    }
    // pseudo identifications are no PSMs: no decoys, no scores
    if (!pseudo)
    {
      // if we don't quantify decoys we don't add them to the peptide list
      if (!quantify_decoys_)
      {
        if (peptide.match->target_decoy == IdentificationData::TargetDecoy::DECOY)
        {
          unassignedIDs_.push_back(index);
          return;
        }
      }
      if (use_psm_cutoff_)
      {
        const double score = peptide.score.value_or(std::numeric_limits<double>::quiet_NaN());
        if ( (peptide.higher_better && score < psm_score_cutoff_) ||
             (!peptide.higher_better && score > psm_score_cutoff_) )
        {
          unassignedIDs_.push_back(index);
          return;
        }
      }
      peptide.observation.setMetaValue("FFId_category", "internal");
    }

    Int charge = peptide.charge;
    // precursor information
    double rt = peptide.rt;
    double mz = peptide.mz;

    // meta value to forcefully overwrite m/z value with external one
    // to quantify this kind of data, we need to introduce a modification that matches the mass difference
    // we just start at the N-term and look for the first unmodified AA
    if (peptide.match && peptide.match->metaValueExists("CalcMass"))
    {
      double diff_mz = (double)peptide.match->getMetaValue("CalcMass") - peptide.sequence.getMZ(charge);
      double diff_mass = diff_mz * charge;
      if (fabs(diff_mass) > 0.01)
      {
        OPENMS_LOG_DEBUG_NOFILE << "Peptide m/z value and m/z of CalcMass meta value differ (" << peptide.sequence.getMZ(charge) << " / " << peptide.match->getMetaValue("CalcMass")
                                << "Assuming unspecified/unlocalized modification." << endl;
        AASequence seq = peptide.sequence;
        for (auto r = seq.begin(); r != seq.end(); ++r)
        {
          if (r->isModified()) continue;
          int residue_index = r - seq.begin();
          seq.setModificationByDiffMonoMass(residue_index, diff_mass);
          break;
        }
        peptide.sequence = std::move(seq);
        peptide.match->representation = peptide.sequence.toString();
      }
    }
    
    if (pseudo)
    {
      OPENMS_LOG_DEBUG_NOFILE << "Adding seed from FeatureID " << peptide.observation.getMetaValue("SeedFeatureID") << ": " << peptide.sequence << "; CHG: " << charge << "; RT: " << rt << "; MZ: " << mz << endl;
    }
    else
    {
      OPENMS_LOG_DEBUG_NOFILE << "Adding peptide " << peptide.sequence << "; CHG: " << charge << "; RT: " << rt << "; MZ: " << mz << endl;
    }

    peptide_map[peptide.sequence][charge].emplace(rt, index); // place into multimap
  }

  void FeatureFinderIdentificationAlgorithm::collectEntries_(IdentificationData&& data)
  {
    entries_.clear();
    pseudo_run_uuid_.clear();
    pseudo_source_ = {};
    pseudo_run_added_ = false;
    input_ = std::move(data);

    // the identifications in the order of their export (the order of peptide identifications they were imported from):
    // by ID across the runs, or run by run if runs share IDs
    struct Position
    {
      Size run;
      IdentificationData::SourceId source;
      const IdentificationData::Identification* query;
    };
    vector<Position> order;
    const auto& runs = input_.getRuns();
    for (Size r = 0; r < runs.size(); ++r)
    {
      for (const auto& source : runs[r].getSources())
      {
        for (const auto& query : source.identifications)
        {
          order.push_back({r, source.id, &query});
        }
      }
    }
    stable_sort(order.begin(), order.end(), [](const Position& a, const Position& b) { return a.query->getId() < b.query->getId(); });
    if (adjacent_find(order.begin(), order.end(), [](const Position& a, const Position& b) { return a.query->getId() == b.query->getId(); }) != order.end())
    {
      stable_sort(order.begin(), order.end(), [](const Position& a, const Position& b) { return a.run < b.run; });
    }

    entries_.reserve(order.size());
    for (const Position& position : order)
    {
      const IdentificationData::Run& run = runs[position.run];
      const IdentificationData::Identification& query = *position.query;
      IDEntry entry;
      entry.run_uuid = run.getUuid();
      entry.source = position.source;
      entry.observation = query.getObservation();
      entry.rt = query.rt.value_or(std::numeric_limits<double>::quiet_NaN());
      entry.mz = query.mz.value_or(std::numeric_limits<double>::quiet_NaN());
      // the best match (the first of equally scoring ones)
      IdentificationData::QueryMatches candidates{&run, &query, {}};
      for (const auto& match : query.getMatches())
      {
        candidates.matches.push_back(&match);
      }
      const IdentificationData::Match* best = candidates.getBestMatch();
      if (!best && !query.getMatches().empty()) // no scores
      {
        best = &query.getMatches().front();
      }
      std::optional<double> best_score;
      if (const auto primary = run.getPrimaryScore(); primary && best)
      {
        entry.higher_better = run.getScoreDefinition(*primary).higher_better;
        best_score = run.getScore(best->getId(), *primary);
      }
      if (best)
      {
        entry.match = best->getData();
        entry.scores = run.getScores(*best);
        entry.score = best_score;
        entry.sequence = AASequence::fromString(best->representation);
        entry.charge = best->charge;
      }
      entries_.push_back(std::move(entry));
    }
  }

  void FeatureFinderIdentificationAlgorithm::addPseudoRun_()
  {
    if (input_.getRuns().empty())
    {
      input_.addRun("FeatureFinderIdentification_pseudo_IDs");
      pseudo_run_added_ = true;
    }
    IdentificationData::Run& run = *input_.findRunByUuid(input_.getRuns().front().getUuid());
    if (run.getSources().empty())
    {
      run.addSource(IdentificationData::SourceFile());
    }
    pseudo_run_uuid_ = run.getUuid();
    pseudo_source_ = run.getSources().front().id;
  }

  void FeatureFinderIdentificationAlgorithm::addOutputIdentification_(IdentificationData& data, const IDEntry& entry, Feature* feature)
  {
    IdentificationData::Run& run = *data.findRunByUuid(entry.run_uuid);
    const IdentificationData::QueryId query = run.importIdentification(entry.source, {next_query_id_++}, entry.observation);
    if (entry.match)
    {
      const IdentificationData::MatchId match = run.importMatch(query, {next_match_id_++}, *entry.match, entry.scores);
      if (feature)
      {
        feature->addIDMatch({run.getUuid(), match});
      }
    }
    else if (feature)
    {
      feature->addIDQuery({run.getUuid(), query});
    }
  }

  void FeatureFinderIdentificationAlgorithm::setOutputIdentifications_(FeatureMap& features, const vector<vector<Size>>& feature_ids,
                                                                       const vector<Size>& unassigned)
  {
    // the runs of the input, with the identifications of the entries instead of their own
    IdentificationData& data = features.getIdentificationData();
    data = std::move(input_);
    input_.clear();
    data.eraseIdentifications([](const IdentificationData::Run&, const IdentificationData::Identification&) { return true; });
    next_query_id_ = 0;
    next_match_id_ = 0;
    for (const auto& run : data.getRuns())
    {
      next_query_id_ = max(next_query_id_, run.getNextQueryId());
      next_match_id_ = max(next_match_id_, run.getNextMatchId());
    }
    for (Size i = 0; i < features.size(); ++i)
    {
      features[i].getIDQueries().clear();
      features[i].getIDMatches().clear();
      for (Size index : feature_ids[i])
      {
        addOutputIdentification_(data, entries_[index], &features[i]);
      }
    }
    for (Size index : unassigned)
    {
      addOutputIdentification_(data, entries_[index], nullptr);
    }
  }

  void FeatureFinderIdentificationAlgorithm::updateMembers_()
  {
    peak_width_ = param_.getValue("detect:peak_width");
    min_peak_width_ = param_.getValue("detect:min_peak_width");
    signal_to_noise_ = param_.getValue("detect:signal_to_noise");

    batch_size_ = param_.getValue("extract:batch_size");
    rt_window_ = param_.getValue("extract:rt_window");
    mz_window_ = param_.getValue("extract:mz_window");
    mz_window_ppm_ = mz_window_ >= 1;

    isotope_pmin_ = param_.getValue("extract:isotope_pmin");
    n_isotopes_ = param_.getValue("extract:n_isotopes");

    mapping_tolerance_ = param_.getValue("detect:mapping_tolerance");

    elution_model_ = param_.getValue("model:type").toString();

    // debug
    debug_level_ = param_.getValue("debug");
    candidates_out_ = param_.getValue("candidates_out").toString();
    keep_chromatograms_ = param_.getValue("keep_chromatograms").toBool();

    // quantification of decoys
    quantify_decoys_ = param_.getValue("quantify_decoys").toBool();
    use_psm_cutoff_ = param_.getValue("min_psm_cutoff") != "none";
    if (use_psm_cutoff_)
    {
      psm_score_cutoff_ = StringUtils::toDouble(param_.getValue("min_psm_cutoff").toString()); // string parameter ("none" or a number)
    }

    add_mass_offset_peptides_ = double(param_.getValue("add_mass_offset_peptides"));

    seed_apex_rt_tolerance_ = double(param_.getValue("seed_apex_rt_tolerance"));
  }

  
  void FeatureFinderIdentificationAlgorithm::filterFeatures_(OpenMS::FeatureMap& features)
  {
    // remove features without ID (or pseudo ID from seeds)
    features.eraseFeatures([](const Feature& f) { return f.getIDQueries().empty() && f.getIDMatches().empty(); });

    // Filter seed-derived features whose detected apex RT deviates too far from
    // the original seed apex RT. Such features are typically picked from the wrong
    // region of the chromatogram and are unreliable. Disabled when tolerance <= 0.
    const double rt_tol = seed_apex_rt_tolerance_;
    if (rt_tol <= 0.0)
    {
      return;
    }
    const Size before_seed_rt_filter = features.size();
    const IdentificationData& data = features.getIdentificationData();
    features.eraseFeatures([&](const Feature& f)
      {
        const double feature_rt = f.getRT();
        for (const auto& id : f.getLinkedIdentifications(data))
        {
          // Skip offset-peptide pseudo IDs (added by addOffsetPeptides_): they are marked
          // as seeds but serve as intentional mass-shifted decoys
          // for downstream MBR false-transfer rate estimation. Filtering them by seed apex
          // RT would bias that estimate.
          if (id.query->metaValueExists("OffsetPeptide"))
          {
            continue;
          }
          if (isPseudoID_(*id.query) || std::any_of(id.matches.begin(), id.matches.end(),
                                                   [](const IdentificationData::Match* match) { return isSeedPseudoMatch_(*match); }))
          {
            // seed apex RT was stored on the pseudo identification in addSeeds_()
            if (std::fabs(id.query->rt.value_or(feature_rt) - feature_rt) > rt_tol)
            {
              return true; // detected apex too far from seed apex -> remove
            }
          }
        }
        return false;
      });
    const Size removed_seed_rt = before_seed_rt_filter - features.size();
    if (removed_seed_rt > 0)
    {
      OPENMS_LOG_INFO << "Removed " << removed_seed_rt
                      << " seed-derived feature(s) with detected apex RT deviating more than "
                      << rt_tol << " s from the seed apex." << endl;
    }
  }

}
