// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg, Hendrik Weisser $
// --------------------------------------------------------------------------

#include <OpenMS/FEATUREFINDER/FeatureFinderAlgorithmMetaboIdent.h>

#include <OpenMS/FEATUREFINDER/EGHTraceFitter.h>
#include <OpenMS/FEATUREFINDER/ElutionModelFitter.h>
#include <OpenMS/FEATUREFINDER/GaussTraceFitter.h>
#include <OpenMS/FEATUREFINDER/TraceFitter.h>

#include <OpenMS/ANALYSIS/OPENSWATH/ChromatogramExtractor.h>
#include <OpenMS/ANALYSIS/OPENSWATH/DATAACCESS/DataAccessHelper.h>
#include <OpenMS/ANALYSIS/OPENSWATH/DATAACCESS/SimpleOpenMSSpectraAccessFactory.h>

#include <OpenMS/CHEMISTRY/AdductInfo.h>
#include <OpenMS/CHEMISTRY/ISOTOPEDISTRIBUTION/CoarseIsotopePatternGenerator.h>
#include <OpenMS/CHEMISTRY/ISOTOPEDISTRIBUTION/IsotopeDistribution.h>

#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/ProteinIdentification.h>

#include <OpenMS/MATH/MathFunctions.h>
#include <OpenMS/MATH/StatisticFunctions.h>

#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/LogStream.h>

#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/IONMOBILITY/IMDataConverter.h>

#include <OpenMS/PROCESSING/FEATURE/FeatureOverlapFilter.h>

#include <set>
#include <vector>
#include <numeric>
#include <optional>
#include <fstream>
#include <algorithm>
#include <random>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;

namespace OpenMS
{
  FeatureFinderAlgorithmMetaboIdent::FeatureFinderAlgorithmMetaboIdent() :
    DefaultParamHandler("FeatureFinderAlgorithmMetaboIdent")
  {
    defaults_.setValue("candidates_out", "", "Optional output file: Feature candidates (before filtering and model fitting).", {"output file"});

    defaults_.setValue("extract:mz_window", 10.0, "m/z window size for chromatogram extraction (unit: ppm if 1 or greater, else Da/Th). This is the full width of the window: the signal within +/- half of it around the target m/z is extracted.");
    defaults_.setMinFloat("extract:mz_window", 0.0);

    defaults_.setValue(
      "extract:rt_window",
      240.0,
      "RT window size (in sec.) for chromatogram extraction: a feature is searched within +/- half of it around the target RT. If 0, this parameter is computed as 'detect:peak_width' * 4.",
      vector<string>{"advanced"});
    defaults_.setMinFloat("extract:rt_window", 0.0);

    defaults_.setValue(
      "extract:im_window",
      0.0,
      "Ion mobility window size for extraction. If set to 0, no IM filtering is performed.",
      vector<string>{"advanced"});
    defaults_.setMinFloat("extract:im_window", 0.0);

    defaults_.setValue("extract:n_isotopes", 2, "Number of isotopes to include in each peptide assay.");
    defaults_.setMinInt("extract:n_isotopes", 2);
    defaults_.setValue(
      "extract:isotope_pmin",
      0.0, 
      "Minimum probability for an isotope to be included in the assay for a peptide. If set, this parameter takes precedence over 'extract:n_isotopes'.",
      vector<string>{"advanced"});
    defaults_.setMinFloat("extract:isotope_pmin", 0.0);
    defaults_.setMaxFloat("extract:isotope_pmin", 1.0);

    defaults_.setSectionDescription("extract", "Parameters for ion chromatogram extraction");

    defaults_.setValue("detect:peak_width", 20.0, "Expected elution peak width in seconds, for smoothing (Gauss filter). Also determines the RT extraction window if 'extract:rt_window' is set to 0. About twice the width (FWHM) of the elution peaks in the data is a suitable value: if it is much larger, neighboring peaks can be merged and targets can be missed.");
    defaults_.setMinFloat("detect:peak_width", 0.0);
    defaults_.setValue(
      "detect:min_peak_width", 
      0.2, 
      "Minimum elution peak width. Absolute value in seconds if 1 or greater, else relative to 'peak_width'.",
      vector<string>{"advanced"});
    defaults_.setMinFloat("detect:min_peak_width", 0.0);

    defaults_.setValue(
      "detect:signal_to_noise", 
      0.8, 
      "Signal-to-noise threshold for OpenSWATH feature detection",
      vector<string>{"advanced"});
    defaults_.setMinFloat("detect:signal_to_noise", 0.1);

    defaults_.setSectionDescription("detect", "Parameters for detecting features in extracted ion chromatograms");  

    // parameters for model fitting (via ElutionModelFitter):
    defaults_.setValue("model:type", "symmetric", "Type of elution model to fit to features");
    defaults_.setValidStrings("model:type", {"symmetric", "asymmetric", "none"});
    defaults_.insert("model:", ElutionModelFitter().getParameters()); // copy parameters
    defaults_.remove("model:asymmetric");

    defaults_.setSectionDescription("model", "Parameters for fitting elution models to features");

    defaults_.setValue("EMGScoring:max_iteration", 100, "Maximum number of iterations for EMG fitting.");
    defaults_.setMinInt("EMGScoring:max_iteration", 1);
    defaults_.setValue("EMGScoring:init_mom", "true", "Alternative initial parameters for fitting through method of moments.");
    defaults_.setValidStrings("EMGScoring:init_mom", {"true","false"});

    defaults_.setSectionDescription("EMGScoring", "Parameters for fitting exp. mod. Gaussians to mass traces.");

    defaults_.setValue("debug", 0, "Debug level for feature detection.", vector<string>{"advanced"});
    defaults_.setMinInt("debug", 0);

    defaults_.setValue("faims:merge_features", "true",
      "For FAIMS data with multiple compensation voltages: Merge features that represent "
      "the same analyte detected at different CVs. Features are merged if they have the same "
      "charge and are within 5 seconds RT and 0.05 Da m/z. Intensities are summed.");
    defaults_.setValidStrings("faims:merge_features", {"true", "false"});

    defaults_.setSectionDescription("faims", "Parameters for FAIMS data processing");

    defaultsToParam_();
  }

 void FeatureFinderAlgorithmMetaboIdent::updateMembers_()
  {
    peak_width_ = param_.getValue("detect:peak_width");
    min_peak_width_ = param_.getValue("detect:min_peak_width");
    signal_to_noise_ = param_.getValue("detect:signal_to_noise");

    rt_window_ = param_.getValue("extract:rt_window");
    if (rt_window_ == 0.0)
    {
      // calculate RT window based on other parameters:
      rt_window_ = 4 * peak_width_;
      OPENMS_LOG_INFO << "RT window size calculated as " << rt_window_
                      << " seconds." << endl;
    }

    mz_window_ = param_.getValue("extract:mz_window");
    mz_window_ppm_ = mz_window_ >= 1;

    im_window_ = param_.getValue("extract:im_window");

    isotope_pmin_ = param_.getValue("extract:isotope_pmin");

    // extract up to 10 isotopes if minimum probability is larger than 0
    n_isotopes_ = ((isotope_pmin_ > 0.0) ?
                   10 : (int)param_.getValue("extract:n_isotopes"));

    iso_gen_.setMaxIsotope(n_isotopes_);

    elution_model_ = (string)param_.getValue("model:type");

    // debug
    debug_level_ = param_.getValue("debug");
    candidates_out_ = (string)param_.getValue("candidates_out");
  }

  void FeatureFinderAlgorithmMetaboIdent::run(const vector<FeatureFinderAlgorithmMetaboIdent::FeatureFinderMetaboIdentCompound>& metaboIdentTable,
    FeatureMap& features,
    const std::string& spectra_file)
  {
    // RT windows that are narrower than the expected elution peaks: 'extract:rt_window' (if a target uses it), and the
    // 'RetentionTimeRange' of targets that have their own
    Size n_default_window = 0, n_own_narrow_window = 0;
    for (const auto& c : metaboIdentTable)
    {
      const vector<double>& ranges = c.getRTRanges();
      for (Size i = 0; i < c.getRTs().size(); ++i)
      {
        // as in addTargetToLibrary_(): no value or 0 stands for 'extract:rt_window', a single value is used for all RTs
        const double range = (ranges.size() == 1) ? ranges[0] : ((i < ranges.size()) ? ranges[i] : 0.0);
        if (range == 0.0) ++n_default_window;
        else if (range < peak_width_) ++n_own_narrow_window;
      }
    }
    const char* narrow_window_effect = " s). The extracted chromatograms are shorter than the expected elution peaks "
                                       "(and than the width they are smoothed with), so features may be missed or cut off.";
    if ((n_default_window > 0) && (rt_window_ < peak_width_))
    {
      OPENMS_LOG_WARN << "Warning: 'extract:rt_window' (" << rt_window_ << " s) is smaller than 'detect:peak_width' ("
                      << peak_width_ << narrow_window_effect << endl;
    }
    if (n_own_narrow_window > 0)
    {
      OPENMS_LOG_WARN << "Warning: the 'RetentionTimeRange' of " << n_own_narrow_window
                      << " target(s) is smaller than 'detect:peak_width' (" << peak_width_ << narrow_window_effect << endl;
    }

    // Check for FAIMS data
    auto faims_groups = IMDataConverter::splitByFAIMSCV(std::move(ms_data_));
    const bool has_faims = faims_groups.size() > 1 || !std::isnan(faims_groups[0].first);

    if (!has_faims)
    {
      // Non-FAIMS data: restore ms_data_ and run directly
      ms_data_ = std::move(faims_groups[0].second);
      runSingleGroup_(metaboIdentTable, features, spectra_file);
      warnIfPeakWidthTooLarge_(features);
      warnIfRTWindowTooNarrow_();
      return;
    }

    // FAIMS data: process each CV group separately
    OPENMS_LOG_INFO << "FAIMS data detected with " << faims_groups.size() << " compensation voltage(s)." << endl;

    // Clear combined outputs
    features.clear(true);
    chrom_data_.clear(true);
    library_.clear(true);
    trafo_ = TransformationDescription();
    n_shared_ = 0;
    // targets without features in a group, by PeptideRef (in order): kept below if no group found them
    std::vector<IdentificationData::Observation> missing_targets;
    std::set<std::string> missing_refs;

    std::vector<double> group_scan_intervals;
    n_rt_deviations_ = n_near_window_edge_ = n_near_own_window_edge_ = 0;
    for (auto& [group_cv, faims_group] : faims_groups)
    {
      OPENMS_LOG_INFO << "Processing FAIMS CV group: " << group_cv << " V ("
                      << faims_group.size() << " spectra)" << endl;

      // Create algorithm instance for this group (use same parameters)
      FeatureFinderAlgorithmMetaboIdent ff_group;
      ff_group.setParameters(this->getParameters());
      ff_group.setFromMS1Data(std::move(faims_group));

      FeatureMap features_cv;
      ff_group.runSingleGroup_(metaboIdentTable, features_cv, spectra_file);

      // the same transitions are extracted at every CV: make the chromatogram native ids (and the references of the
      // subordinates to them) unique per CV
      const std::string cv_suffix = "_CV" + StringUtils::toStr(group_cv);

      // Annotate features with FAIMS CV and add to combined results
      for (auto& feat : features_cv)
      {
        feat.setMetaValue(Constants::UserParam::FAIMS_CV, group_cv);
        for (Feature& sub : feat.getSubordinates())
        {
          if (sub.metaValueExists("native_id")) sub.setMetaValue("native_id", StringUtils::toStr(sub.getMetaValue("native_id")) + cv_suffix);
        }
        features.push_back(feat);
      }

      // Targets without features at this CV (the identifications of run "id", which a group only has if it has such
      // targets)
      for (const auto& group_run : features_cv.getIdentificationData().getRuns())
      {
        for (const auto& source : group_run.getSources())
        {
          for (const auto& query : source.identifications)
          {
            if (missing_refs.insert(StringUtils::toStr(query.getMetaValue("PeptideRef"))).second) missing_targets.push_back(query.getObservation());
          }
        }
      }

      // Combine chromatograms
      for (auto& chrom : ff_group.getChromatograms().getChromatograms())
      {
        chrom.setMetaValue(Constants::UserParam::FAIMS_CV, group_cv);
        chrom.setNativeID(chrom.getNativeID() + cv_suffix);
        chrom_data_.addChromatogram(std::move(chrom));
      }

      // Combine transformations
      TransformationDescription::DataPoints points = trafo_.getDataPoints();
      for (const auto& point : ff_group.getTransformations().getDataPoints())
      {
        points.push_back(point);
      }
      trafo_.setDataPoints(points);

      n_shared_ += ff_group.getNShared();
      group_scan_intervals.push_back(ff_group.scan_interval_);
      n_rt_deviations_ += ff_group.n_rt_deviations_;
      n_near_window_edge_ += ff_group.n_near_window_edge_;
      n_near_own_window_edge_ += ff_group.n_near_own_window_edge_;
    }
    // each CV group is processed with its own spectra, i.e. its own (longer) scan interval
    scan_interval_ = Math::median(group_scan_intervals.begin(), group_scan_intervals.end());

    // Targets without features are those without a feature at any CV (as without FAIMS, once each)
    std::set<std::string> found_refs;
    for (const Feature& feat : features)
    {
      found_refs.insert(StringUtils::toStr(feat.getMetaValue("PeptideRef")));
      if (feat.metaValueExists("alt_PeptideRef"))
      {
        StringList alt_refs = feat.getMetaValue("alt_PeptideRef");
        found_refs.insert(alt_refs.begin(), alt_refs.end());
      }
    }
    for (auto& target : missing_targets)
    {
      if (!found_refs.contains(StringUtils::toStr(target.getMetaValue("PeptideRef"))))
      {
        auto& data = features.getIdentificationData();
        auto& run = data.getRuns().empty() ? data.addRun("id") : data.getRun("id");
        if (run.getSources().empty())
        {
          run.addSource(IdentificationData::SourceFile());
        }
        run.addIdentification(run.getSourceId(0), std::move(target));
      }
    }

    // Warn about library output for FAIMS data
    OPENMS_LOG_WARN << "Warning: Library output is not available for multi-FAIMS data. "
                    << "Each FAIMS CV group has its own assay library." << endl;
    OPENMS_LOG_INFO << "Combined " << features.size() << " features from all FAIMS CV groups." << endl;
    warnIfPeakWidthTooLarge_(features);
    warnIfRTWindowTooNarrow_();

    // Optionally merge features from different FAIMS CV groups that represent the same analyte
    if (param_.getValue("faims:merge_features").toBool())
    {
      Size before_merge = features.size();
      FeatureOverlapFilter::mergeFAIMSFeatures(features, 5.0, 0.05);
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

  void FeatureFinderAlgorithmMetaboIdent::runSingleGroup_(const vector<FeatureFinderAlgorithmMetaboIdent::FeatureFinderMetaboIdentCompound>& metaboIdentTable,
    FeatureMap& features,
    const std::string& spectra_file)
  {
    // if proper mzML is annotated in MS data use this as reference. Otherwise, overwrite with spectra_file information.
    features.setPrimaryMSRunPath({spectra_file}, ms_data_);
    n_rt_deviations_ = n_near_window_edge_ = n_near_own_window_edge_ = 0;

    if (ms_data_.empty())
    {
      OPENMS_LOG_WARN << "Warning: No MS1 scans in:" << spectra_file << endl;
      return;
    }

    // median time between MS1 spectra (sorted by RT in prepareMSData_()), for the peak width warning
    if (ms_data_.size() > 1)
    {
      vector<double> intervals;
      intervals.reserve(ms_data_.size() - 1);
      for (Size i = 1; i < ms_data_.size(); ++i)
      {
        intervals.push_back(ms_data_[i].getRT() - ms_data_[i - 1].getRT());
      }
      scan_interval_ = Math::median(intervals.begin(), intervals.end());
    }

    for (const auto& c : metaboIdentTable)
    {
      addTargetToLibrary_(c.getName(), c.getFormula(), c.getMass(), c.getCharges(), c.getRTs(), c.getRTRanges(),
                      c.getIsotopeDistribution(), c.getIonMobilities(), c.getAdduct());
    }

    // initialize algorithm classes needed later:
    Param params = feat_finder_.getParameters();

    params.setValue("stop_report_after_feature", -1); // return all features
    params.setValue("EMGScoring:max_iteration", param_.getValue("EMGScoring:max_iteration")); // propagate setting to sub algorithms
    params.setValue("EMGScoring:init_mom", param_.getValue("EMGScoring:init_mom")); // propagate setting to sub algorithms
    params.setValue("Scores:use_rt_score", "false"); // RT may not be reliable
    params.setValue("Scores:use_ionseries_scores", "false"); // since FFID only uses MS1 spectra, this is useless
    params.setValue("Scores:use_ms2_isotope_scores", "false"); // since FFID only uses MS1 spectra, this is useless
    params.setValue("Scores:use_ms1_correlation", "false"); // this would be redundant to the "MS2" correlation and since
    // precursor transition = first product transition, additionally biased
    params.setValue("Scores:use_ms1_mi", "false"); // same as above. On MS1 level we basically only care about the "MS1 fullscan" scores
    //TODO for MS1 level scoring there is an additional parameter add_up_spectra with which we can add up spectra
    // around the apex, to complete isotopic envelopes (and therefore make this score more robust).

    params.setValue("write_convex_hull", "true"); // some parts of FFMId expect convex hulls

    if ((elution_model_ != "none") || (!candidates_out_.empty()))
    {
      params.setValue("Scores:use_elution_model_score", "false"); // TODO: test if this works for requantificiation
    }
    else // no elution model
    {
      params.setValue("Scores:use_elution_model_score", "true");  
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
    
    params.setValue("TransitionGroupPicker:PeakPickerChromatogram:write_sn_log_messages", "false");     
    params.setValue("TransitionGroupPicker:recalculate_peaks", "true");
    params.setValue("TransitionGroupPicker:PeakPickerChromatogram:peak_width", -1.0);
    params.setValue("TransitionGroupPicker:PeakPickerChromatogram:method",
                    "corrected");
    feat_finder_.setParameters(params);
    feat_finder_.setLogType(ProgressLogger::NONE);
    feat_finder_.setStrictFlag(false);

    //-------------------------------------------------------------
    // run feature detection
    //-------------------------------------------------------------
    // Check if data has ion mobility information
    IMFormat im_format = IMTypes::determineIMFormat(ms_data_, 1);
    bool has_IM = (im_format == IMFormat::IM_PEAK || im_format == IMFormat::IM_SPECTRUM);
    if (has_IM)
    {
      for (const auto& spec : ms_data_)
      {
        IMPeakType pt = spec.getIMPeakType();
        if (pt != IMPeakType::UNKNOWN)
        {
          OPENMS_LOG_INFO << "IM peak type: " << imPeakTypeToString(pt) << endl;
          break;
        }
      }
    }
    if (has_IM && im_window_ > 0.0)
    {
      OPENMS_LOG_INFO << "Ion mobility data detected. Using IM window: " << im_window_ << endl;
    }
    else if (has_IM && im_window_ <= 0.0)
    {
      OPENMS_LOG_WARN << "Warning: Ion mobility data detected, but 'extract:im_window' is "
                      << im_window_ << " (<= 0). The ion mobility dimension will be ignored: peaks "
                      << "across the whole mobility range are summed within each m/z window, which "
                      << "merges mobility-separated co-eluting analytes (e.g. on Bruker .d frames) "
                      << "and can distort extraction/quantification. Set 'extract:im_window' > 0 and "
                      << "provide IonMobility values for your targets to extract within the "
                      << "analyte's mobility band." << endl;
    }

    OPENMS_LOG_INFO << "Extracting chromatograms..." << endl;
    ChromatogramExtractor extractor;
    // extractor.setLogType(ProgressLogger::NONE);
    vector<OpenSwath::ChromatogramPtr> chrom_temp;
    vector<ChromatogramExtractor::ExtractionCoordinates> coords;
    // ChromatogramExtractor::prepare_coordinates / return_chromatogram now
    // take OpenSwath::LightTargetedExperiment (issue #7284 cleanup). The NaN
    // window relies on rt_start/rt_end now carried on LightCompound, populated
    // by convertTargetedExp from library_.peptides[*].rts.
    OpenSwath::LightTargetedExperiment light_library;
    OpenSwathDataAccessHelper::convertTargetedExp(library_, light_library);
    extractor.prepare_coordinates(chrom_temp, coords, light_library,
                                  numeric_limits<double>::quiet_NaN(), false);

    std::shared_ptr<PeakMap> shared = std::make_shared<PeakMap>(ms_data_);
    OpenSwath::SpectrumAccessPtr spec_temp =
      SimpleOpenMSSpectraFactory::getSpectrumAccessOpenMSPtr(shared);

    if (has_IM && im_window_ > 0.0)
    {
      extractor.extractChromatograms(spec_temp, chrom_temp, coords, mz_window_,
                                     mz_window_ppm_, im_window_, "tophat");
    }
    else
    {
      extractor.extractChromatograms(spec_temp, chrom_temp, coords, mz_window_,
                                     mz_window_ppm_, "tophat");
    }
    extractor.return_chromatogram(chrom_temp, coords, light_library, (*shared)[0],
                                  chrom_data_.getChromatograms(), false);

    OPENMS_LOG_DEBUG << "Extracted " << chrom_data_.getNrChromatograms()
              << " chromatogram(s)." << endl;

    OPENMS_LOG_INFO << "Detecting chromatographic peaks..." << endl;
    {
      // suppress status output from OpenSWATH, unless in debug mode:
      std::optional<Logger::LogSinkGuard> log_guard; // RAII: re-inserts cout on scope exit (exception-safe)
      if (debug_level_ < 1)
      {
        log_guard.emplace(getThreadLocalLogInfo(), cout);
      }
      feat_finder_.pickExperiment(chrom_data_, features, library_,
                                  TransformationDescription(), ms_data_);
    }
    OPENMS_LOG_INFO << "Found " << features.size()
                    << " feature candidates in total." << endl;
    ms_data_.reset(); // not needed anymore, free up the memory

    // complete feature annotation:
    annotateFeatures_(features);

    // write auxiliary output:
    // features.setProteinIdentifications(proteins);
    features.ensureUniqueId();
    
    if (!candidates_out_.empty()) // store feature candidates
    {
      sort(features.begin(), features.end(), feature_compare_);
      FileHandler().storeFeatures(candidates_out_, features);
    }



    selectFeaturesFromCandidates_(features);
    OPENMS_LOG_INFO << features.size()
             << " features left after selection of best candidates." << endl;

    constexpr bool CHECK_TRACES_FOR_OVERLAP = true;

    // criterium used to select the best feature amongs overlapping ones (lower = better)
    auto FeatureComparator = [](const Feature& left, const Feature& right)
      {
        double left_rt_delta = std::abs(double(left.getMetaValue("rt_deviation")));
        double right_rt_delta = std::abs(double(right.getMetaValue("rt_deviation")));
        size_t left_intensity = left.getIntensity();
        size_t right_intensity = right.getIntensity();
        return std::tie(left_rt_delta, right_intensity) < std::tie(right_rt_delta, left_intensity); // Note: left and right intensity are swapped because here higher is better
      };

    // callback used to transfer information from an identical overlapping feature with different annotation to the representative on
    auto FeatureOverlapCallback = [](Feature& cluster_representative, Feature& overlap)
      {
        size_t best_intensity = cluster_representative.getIntensity();
        size_t overlap_intensity = overlap.getIntensity();

        // only features with the same intensity can be the same feature
        if (overlap_intensity == best_intensity)
        {
          // this part will nearly never be called (e.g., only completely identicial features)
          // so it is ok to perform some slow operations like querying meta values 
          double best_rt_delta = std::abs(double(cluster_representative.getMetaValue("rt_deviation")));
          double overlap_rt_delta = std::abs(double(overlap.getMetaValue("rt_deviation")));

          if (overlap_rt_delta == best_rt_delta)
          {
            double best_RT = cluster_representative.getRT();
            double overlap_RT = overlap.getRT();
            double best_MZ = cluster_representative.getMZ();
            double overlap_MZ = overlap.getMZ();

            // are the features the same? (@TODO: use "Math::approximatelyEqual"?)
            if ((overlap_MZ == best_MZ) && (overlap_RT == best_RT))
            {
              // update annotations:
              // @TODO: also adjust "formula" and "expected_rt"?
              std::string label = StringUtils::toStr(cluster_representative.getMetaValue("label"));            
              label += "/" + StringUtils::toStr(overlap.getMetaValue("label"));
              cluster_representative.setMetaValue("label", label);
              StringList alt_refs;
              if (cluster_representative.metaValueExists("alt_PeptideRef"))
              {
                alt_refs = cluster_representative.getMetaValue("alt_PeptideRef").toStringList();
              }
              alt_refs.push_back(overlap.getMetaValue("PeptideRef"));
              cluster_representative.setMetaValue("alt_PeptideRef", alt_refs);
            }
          }
        }

        // annotate which features were removed because of overlap with the representative feature (all of them)
        std::string ref =StringUtils::toStr(overlap.getMetaValue("PeptideRef")) + " (RT " +
          StringUtils::toStr(float(overlap.getRT())) + ")";

        StringList overlap_refs = cluster_representative.metaValueExists("overlap_removed") ? cluster_representative.getMetaValue("overlap_removed").toStringList() : StringList{};
        overlap_refs.push_back(std::move(ref));
        cluster_representative.setMetaValue("overlap_removed", std::move(overlap_refs)); // TODO: implement setMetaValue that takes DataValue as r-value reference &&

        return true;
      };

    const Size n_before_overlap_filter = features.size();
    FeatureOverlapFilter::filter(features, FeatureComparator, FeatureOverlapCallback, CHECK_TRACES_FOR_OVERLAP);
    std::stable_sort(features.begin(), features.end(), feature_compare_); // sort by ref and rt
    if (features.size() < n_before_overlap_filter)
    {
      OPENMS_LOG_INFO << features.size() << " features left after resolving overlaps ("
                      << (n_before_overlap_filter - features.size())
                      << " removed or merged with an identical feature; see meta values 'overlap_removed' and 'alt_PeptideRef')."
                      << endl;
    }

    // also reports the targets without a feature (all of them, if no feature is left)
    n_shared_ = addTargetAnnotations_(features);

    if (features.empty())
    {
      OPENMS_LOG_INFO << "No features left after filtering. If features were expected, look at the extracted chromatograms "
                      << "and check 'extract:mz_window', 'extract:rt_window' and 'detect:peak_width'." << endl;
      return;
    }

    if (elution_model_ != "none")
    {
      ElutionModelFitter emf;
      Param emf_params = param_.copy("model:", true);
      emf_params.remove("type");
      emf_params.setValue("asymmetric",
                          (elution_model_ == "asymmetric") ? "true" : "false");
      emf.setParameters(emf_params);
      StringList ms_run_paths;
      features.getPrimaryMSRunPath(ms_run_paths);
      const Size n_before_model_fit = features.size();
      emf.fitElutionModels(features);
      if (features.empty())
      {
        // without any valid elution model the fitter clears the map, including its meta data: restore it,
        // and report all targets as not found
        OPENMS_LOG_WARN << "Warning: no valid elution model could be fitted, so all " << n_before_model_fit
                        << " feature(s) were removed. Features without elution models are reported with 'model:type' 'none'. "
                        << "If features were expected, look at the extracted chromatograms and check 'extract:mz_window', "
                        << "'extract:rt_window' and 'detect:peak_width'." << endl;
        features.setPrimaryMSRunPath(ms_run_paths);
        n_shared_ = addTargetAnnotations_(features);
        return;
      }
    }
    else if (!candidates_out_.empty()) // hulls not needed, remove them
    {
      for (Feature& feat : features)
      {
        for (Feature& sub : feat.getSubordinates())
        {
          sub.getConvexHulls().clear();
        }
      }
    }

    countRTDeviations_(features);
    extractTransformations_(features);
  }

  /// Calculate mass-to-charge ratio from mass and charge
  double FeatureFinderAlgorithmMetaboIdent::calculateMZ_(double mass, Int charge) const
  {
    return (mass + charge * Constants::PROTON_MASS_U) / fabs(charge);
  }

  /// Add a target (from the input file) to the assay library
  void FeatureFinderAlgorithmMetaboIdent::addTargetToLibrary_(const std::string& name, const std::string& formula,
                           double mass, const vector<Int>& charges,
                           const vector<double>& rts,
                           vector<double> rt_ranges,
                           const vector<double>& iso_distrib,
                           const vector<double>& ion_mobilities,
                           const std::string& adduct)
  {
    if ((mass <= 0) && formula.empty())
    {
      OPENMS_LOG_ERROR << "Error: No mass or sum formula given for target '"
                       << name << "' - skipping this target." << endl;
      return;
    }
    if (rts.empty())
    {
      OPENMS_LOG_ERROR << "Error: No retention time (RT) given for target '"
                       << name << "' - skipping this target." << endl;
      return;
    }
    // @TODO: detect entries with same RT and m/z ("collisions")
    TargetedExperiment::Compound target;
    target.setMetaValue("name", name);
    target.molecular_formula = formula;
    EmpiricalFormula emp_formula(formula);
    bool mass_given = (mass > 0);
    if (!mass_given)
    {
      mass = emp_formula.getMonoWeight();
    }
    target.theoretical_mass = mass;
    std::string target_id = name + "_m" + StringUtils::toStr(float(mass));

    // get isotope distribution for target:
    IsotopeDistribution iso_dist;
    Size n_isotopes = n_isotopes_;
    if (iso_distrib.empty() || (iso_distrib[0] == 0))
    {
      if (formula.empty())
      {
        OPENMS_LOG_ERROR << "Error: No sum formula given for target '" << name
                         << "'; cannot calculate isotope distribution"
                         << " - using estimation method for peptides." << endl;
        iso_dist = iso_gen_.estimateFromPeptideWeight(mass);
      }
      else
      {
        iso_dist = emp_formula.getIsotopeDistribution(iso_gen_);
      }
    }
    else
    {
      n_isotopes = min(n_isotopes, iso_distrib.size());
      IsotopeDistribution::ContainerType probs;
      probs.reserve(n_isotopes);
      for (Size i = 0; i < n_isotopes; ++i)
      {
        probs.push_back(Peak1D(i, iso_distrib[i]));
      }
      iso_dist.set(probs);
    }
    if (isotope_pmin_ > 0.0)
    {
      iso_dist.trimLeft(isotope_pmin_);
      iso_dist.trimRight(isotope_pmin_);
    }
    iso_dist.renormalize();

    // Prepare IM values: either empty (no filtering), one value (for all), or one per RT
    // Use -1.0 as sentinel to match default drift_time_ and ChromatogramExtractor's check (>= 0.0)
    vector<double> ims = ion_mobilities;
    if (ims.empty())
    {
      ims.resize(rts.size(), -1.0); // -1 means no IM filtering (matches default drift_time_)
    }
    else if (ims.size() == 1)
    {
      ims.resize(rts.size(), ims[0]);
    }
    else if (ims.size() != rts.size())
    {
      OPENMS_LOG_ERROR << "Error: Number of IonMobility values (" << ims.size()
                       << ") does not match number of RT values (" << rts.size()
                       << ") for target '" << name << "' - skipping this target." << endl;
      return;
    }

    // Prepare RT ranges: either empty (use default), one value (for all), or one per RT
    if (rt_ranges.empty())
    {
      rt_ranges.resize(rts.size(), 0.0);
    }
    else if (rt_ranges.size() == 1)
    {
      rt_ranges.resize(rts.size(), rt_ranges[0]);
    }
    else if (rt_ranges.size() != rts.size())
    {
      OPENMS_LOG_ERROR << "Error: Number of RetentionTimeRange values (" << rt_ranges.size()
                       << ") does not match number of RT values (" << rts.size()
                       << ") for target '" << name << "' - skipping this target." << endl;
      return;
    }

    // go through different charge states:
    for (vector<Int>::const_iterator z_it = charges.begin();
         z_it != charges.end(); ++z_it)
    {
      if (*z_it == 0)
      {
        OPENMS_LOG_ERROR << "Error: Invalid charge 0 for target '" << name
                         << "' - skipping this charge." << endl;
        continue;
      }
      target.setChargeState(*z_it);
      double mz = 0.0;

      // Determine which adduct to use for m/z calculation
      std::string adduct_str = adduct;
      if (adduct_str.empty())
      {
        // Default: [M+H]+ for positive charge, [M-H]- for negative charge (backward compatible)
        if (*z_it > 0)
        {
          if (*z_it == 1) adduct_str = "M+H;1+";
          else adduct_str = "M+" + StringUtils::toStr(*z_it) + "H;" + StringUtils::toStr(*z_it) + "+";
        }
        else
        {
          if (*z_it == -1) adduct_str = "M-H;1-";
          else adduct_str = "M-" + StringUtils::toStr(abs(*z_it)) + "H;" + StringUtils::toStr(abs(*z_it)) + "-";
        }
      }

      try
      {
        AdductInfo adduct_info = AdductInfo::parseAdductString(adduct_str);
        if (!mass_given) // calculate m/z from formula
        {
          // emp_formula has charge 0, so getMonoWeight() returns the neutral monoisotopic mass
          mz = adduct_info.getMZ(emp_formula.getMonoWeight());
        }
        else
        {
          mz = adduct_info.getMZ(mass);
        }
        target.setMetaValue("adduct", adduct_str);
      }
      catch (Exception::BaseException& e)
      {
        OPENMS_LOG_ERROR << "Error: Could not parse adduct string '" << adduct_str
                         << "' for target '" << name << "': " << e.what()
                         << " - falling back to default calculation." << endl;
        if (!mass_given)
        {
          emp_formula.setCharge(*z_it);
          mz = abs(emp_formula.getMonoWeight() / *z_it);
        }
        else
        {
          mz = calculateMZ_(mass, *z_it);
        }
      }

      for (Size i = 0; i < rts.size(); ++i)
      {
        target.id = target_id + "_z" + StringUtils::toStr(*z_it) + "_rt" +
          StringUtils::toStr(float(rts[i]));
        target.setMetaValue("expected_rt", rts[i]);
        target_rts_[target.id] = rts[i];

        // Store IM information if provided - set drift time for ChromatogramExtractor
        // Check >= 0.0 to match ChromatogramExtractor's IM filtering logic
        if (ims[i] >= 0.0)
        {
          target.setDriftTime(ims[i]); // Required for IM-aware chromatogram extraction
          target.setMetaValue("expected_im", ims[i]);
        }
        else
        {
          // Reset drift time to -1 (no IM filtering) - target is reused across iterations
          target.setDriftTime(-1.0);
        }

        double rt_tol = rt_ranges[i] / 2.0;
        const bool own_rt_range = (rt_tol != 0);
        if (!own_rt_range)
        {
          rt_tol = rt_window_ / 2.0;
        }
        target_rt_tols_[target.id] = {rt_tol, own_rt_range};
        // store beginning and end of RT region:
        target.rts.clear();
        addTargetRT_(target, rts[i] - rt_tol);
        addTargetRT_(target, rts[i] + rt_tol);
        library_.addCompound(target);
        generateTransitions_(target.id, mz, *z_it, iso_dist);
      }
    }
  }

  /// Generate transitions for a target ion and add them to the library
  void FeatureFinderAlgorithmMetaboIdent::generateTransitions_(const std::string& target_id, double mz, Int charge,
                            const IsotopeDistribution& iso_dist)
  {
    // go through different isotopes:
    Size counter = 0;
    for (const Peak1D& iso : iso_dist)
    {
      ReactionMonitoringTransition transition;
      std::string annotation = "i" + StringUtils::toStr(counter);
      std::string transition_name = target_id + "_" + annotation;

      transition.setNativeID(transition_name);
      transition.setPrecursorMZ(mz);
      // @TODO: use accurate masses from the isotope distribution here?
      transition.setProductMZ(mz + abs(Constants::C13C12_MASSDIFF_U *
                                       float(counter) / charge));
      transition.setLibraryIntensity(iso.getIntensity());
      // transition.setMetaValue("annotation", annotation); // ???
      transition.setCompoundRef(target_id);
      library_.addTransition(transition);
      isotope_probs_[transition_name] = iso.getIntensity();
      
      ++counter;
    }
  }

  /// Helper function to add retention time to a target
  void FeatureFinderAlgorithmMetaboIdent::addTargetRT_(TargetedExperiment::Compound& target, double rt)
  {
    TargetedExperiment::RetentionTime te_rt;
    te_rt.retention_time_unit =
      TargetedExperimentHelper::RetentionTime::RTUnit::SECOND;
    te_rt.retention_time_type =
      TargetedExperimentHelper::RetentionTime::RTType::LOCAL;
    te_rt.setRT(rt);
    target.rts.push_back(te_rt);
  }


  /// Add relevant annotations/meta values to features
  void FeatureFinderAlgorithmMetaboIdent::annotateFeatures_(FeatureMap& features)
  {
    for (Feature& feat : features)
    {
      feat.setMZ(feat.getMetaValue("PrecursorMZ"));
      std::string ref = StringUtils::toStr(feat.getMetaValue("PeptideRef"));
      const TargetedExperiment::Compound& compound =
        library_.getCompoundByRef(ref);
      feat.setCharge(compound.getChargeState());
      ensureConvexHulls_(feat);
      feat.setMetaValue("label", compound.getMetaValue("name"));
      feat.setMetaValue("sum_formula", compound.molecular_formula);
      if (compound.metaValueExists("adduct"))
      {
        feat.setMetaValue("adduct", compound.getMetaValue("adduct"));
      }
      feat.setMetaValue("expected_rt",
                            compound.getMetaValue("expected_rt"));
      // Add IM annotations if available
      if (compound.metaValueExists("expected_im"))
      {
        feat.setMetaValue("expected_im", compound.getMetaValue("expected_im"));
      }
      // annotate subordinates with theoretical isotope intensities:
      for (Feature& sub : feat.getSubordinates())
      {
        std::string native_id = StringUtils::toStr(sub.getMetaValue("native_id"));
        sub.setMetaValue("isotope_probability", isotope_probs_[native_id]);
        sub.removeMetaValue("FeatureLevel"); // value "MS2" is misleading
      }
      // annotate num_mass_traces, required for SIRIUS
      feat.setMetaValue(Constants::UserParam::NUM_OF_MASSTRACES, feat.getSubordinates().size());
      // remove the identifications of the assays (generated by OpenSWATH); the targets are annotated as meta values
      feat.getIDQueries().clear();
      feat.getIDMatches().clear();
    }
    features.getIdentificationData().clear();
  }

  /// Create hulls for mass traces of a feature, if not already present
  void FeatureFinderAlgorithmMetaboIdent::ensureConvexHulls_(Feature& feature) const
  {
    if (feature.getConvexHulls().empty())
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

  /// Select the best feature for an assay from a set of candidates
  void FeatureFinderAlgorithmMetaboIdent::selectFeaturesFromCandidates_(FeatureMap& features)
  {
    std::string previous_ref;
    double best_rt_dist = numeric_limits<double>::infinity();
    FeatureMap::Iterator best_it = features.begin();
    for (FeatureMap::Iterator it = features.begin(); it != features.end();
         ++it)
    {
      // features from same assay (same "PeptideRef") appear consecutively:
      std::string ref = StringUtils::toStr(it->getMetaValue("PeptideRef"));
      if (ref != previous_ref) // new assay
      {
        previous_ref = ref;
        // A candidate anywhere in the RT window of its target is eligible (the closest one is kept), so the distance
        // to beat starts at the full window of that target: 'extract:rt_window', or its own 'RetentionTimeRange'.
        // (With 'extract:rt_window' for all targets, candidates of a target with a 'RetentionTimeRange' of more than
        // twice that value were dropped if they were further away than 'extract:rt_window'.)
        auto tol = target_rt_tols_.find(ref);
        best_rt_dist = (tol != target_rt_tols_.end()) ? 2.0 * tol->second.first : rt_window_;
        best_it = it;
      }
      double target_rt = target_rts_[ref];
      double rt_min = it->getMetaValue("leftWidth");
      double rt_max = it->getMetaValue("rightWidth");
      double rt_dist = numeric_limits<double>::infinity();
      if ((rt_min <= target_rt) && (rt_max >= target_rt))
      {
        if (best_rt_dist <= 0.0)
        {
          OPENMS_LOG_WARN
            << "Warning: overlapping feature candidates for assay '" << ref
            << "'" << endl;
        }
        rt_dist = 0.0;
      }
      else if (best_rt_dist > 0.0)
      {
        rt_dist = (rt_min > target_rt) ? (rt_min - target_rt) : (target_rt -
                                                                 rt_max);
      }
      if ((rt_dist < best_rt_dist) ||
          ((rt_dist == best_rt_dist) && (it->getIntensity() >
                                         best_it->getIntensity())))
      {
        // new best candidate for this assay:
        best_rt_dist = rt_dist;
        // mark no-longer-best candidate for removal:
        if (best_it != it) best_it->setMetaValue("FFMetId_remove", "");
        best_it = it;
        best_it->setMetaValue("rt_deviation", target_rt - best_it->getRT());
      }
      else // this candidate is worse than a previous one
      {
        it->setMetaValue("FFMetId_remove", ""); // mark for removal
      }
    }
    features.erase(remove_if(features.begin(), features.end(),
                             feature_filter_), features.end());
  }

  void FeatureFinderAlgorithmMetaboIdent::countRTDeviations_(const FeatureMap& features)
  {
    for (const Feature& feat : features)
    {
      if (!feat.metaValueExists("rt_deviation")) continue;
      auto pos = target_rt_tols_.find(StringUtils::toStr(feat.getMetaValue("PeptideRef")));
      if ((pos == target_rt_tols_.end()) || (pos->second.first <= 0.0)) continue;
      ++n_rt_deviations_;
      if (std::abs(double(feat.getMetaValue("rt_deviation"))) > 0.75 * pos->second.first)
      {
        ++n_near_window_edge_;
        if (pos->second.second) ++n_near_own_window_edge_;
      }
    }
  }

  void FeatureFinderAlgorithmMetaboIdent::warnIfRTWindowTooNarrow_() const
  {
    // On the data measured for this check (12 MetaboLights studies, 'detect:peak_width' 20 s and the RT window that
    // follows from it), at most 13 % of the features of a run were in the outer quarter of their RT window (mostly
    // less than 1 %); a systematic RT offset of the targets moves most of them there. No minimum number of features
    // overall: with a larger offset the features drop out of the window, and few are left to count.
    if ((n_near_window_edge_ < 3) || (n_near_window_edge_ * 4 <= n_rt_deviations_)) return;
    OPENMS_LOG_WARN << "Warning: " << n_near_window_edge_ << " of " << n_rt_deviations_ << " features are near the edge of "
                    << "the RT window of their target (more than three quarters of half the window away from the target "
                    << "RT). The RT window is probably too narrow for the RT deviations of the targets: targets that "
                    << "elute outside of it are not found. Consider ";
    if (n_near_own_window_edge_ < n_near_window_edge_) // targets that use 'extract:rt_window'
    {
      OPENMS_LOG_WARN << "a larger 'extract:rt_window' (" << rt_window_ << " s)";
    }
    if (n_near_own_window_edge_ > 0) // targets with their own window, which 'extract:rt_window' does not change
    {
      OPENMS_LOG_WARN << ((n_near_own_window_edge_ < n_near_window_edge_) ? " and " : "") << "a larger 'RetentionTimeRange' "
                      << "for the targets that have their own (" << n_near_own_window_edge_ << " of these features)";
    }
    OPENMS_LOG_WARN << ", or aligning the RTs of the targets to the data." << endl;
  }

  void FeatureFinderAlgorithmMetaboIdent::warnIfPeakWidthTooLarge_(const FeatureMap& features) const
  {
    // The elution models are fitted to the unsmoothed mass traces between the feature borders, so their widths are
    // close to those of the elution peaks in the data, largely independent of 'detect:peak_width'. (With few data
    // points per peak they shrink somewhat with it, as the borders move in.)
    vector<double> fwhms;
    for (const Feature& feat : features)
    {
      if (feat.metaValueExists("model_FWHM") && (feat.getMetaValue("model_status") == "0 (valid)"))
      {
        fwhms.push_back(feat.getMetaValue("model_FWHM"));
      }
    }
    if (fwhms.empty()) return; // no elution models ('model:type' is 'none'), or no valid ones

    // The chromatograms are smoothed with a Gaussian of standard deviation 'detect:peak_width' / 8 (see
    // GaussFilterAlgorithm) before the peaks are picked. The suggested value is twice the FWHM of the peaks, but at
    // least eight times the time between two MS1 spectra: with few spectra per peak, a kernel narrower than that
    // interval hardly smooths, and peaks get lost. The warning is given above twice the suggested value (for the
    // FWHM: a kernel about 1.2 times as wide as the peaks), so it does not come back after the suggestion is followed
    // unless the median width is about halved - the model widths shrink somewhat at a smaller peak width, as the
    // feature borders move in, and with few targets the models are often those of noise features of absent targets.
    const double median_fwhm = Math::median(fwhms.begin(), fwhms.end());
    const double shown_fwhm = Math::roundDecimal(median_fwhm, -1);
    const double min_width = 8.0 * scan_interval_;
    const bool by_scans = (min_width > 2.0 * shown_fwhm);
    const double suggested_width = by_scans ? min_width : 2.0 * shown_fwhm;
    if (peak_width_ <= 2.0 * suggested_width) return;

    OPENMS_LOG_WARN << "Warning: 'detect:peak_width' (" << peak_width_ << " s) is much larger than the elution peaks of the "
                    << "detected features (median width (FWHM): " << shown_fwhm << " s, from "
                    << fwhms.size() << " elution model(s)). The chromatograms are smoothed with this width before peaks "
                    << "are picked: neighboring peaks at the m/z of a target can be merged into one feature, and the "
                    << "wider features of targets that are close to each other are more often removed as overlapping "
                    << "(targets go missing or get the intensity of a neighbor). Consider a 'detect:peak_width' of about "
                    << Math::roundDecimal(suggested_width, (suggested_width >= 10.0) ? 0 : -1)
                    << (by_scans ? " s (eight times the median time between MS1 spectra, " : " s (twice the median width).")
                    << (by_scans ? StringUtils::toStr(Math::roundDecimal(scan_interval_, -2)) + " s: a smaller value hardly smooths)." : "");
    if (double(param_.getValue("extract:rt_window")) == 0.0)
    {
      // the RT window follows 'detect:peak_width', and would no longer cover the RT deviations of the targets
      OPENMS_LOG_WARN << " In that case, also set 'extract:rt_window' (e.g. to the current " << rt_window_
                      << " s): otherwise it becomes four times 'detect:peak_width', which may be too narrow for the "
                      << "RT deviations of the targets.";
    }
    OPENMS_LOG_WARN << endl;
  }

  /// Create a string of identifying information for a compound
  std::string FeatureFinderAlgorithmMetaboIdent::prettyPrintCompound(const TargetedExperiment::Compound& compound)
  {
    return (StringUtils::toStr(compound.getMetaValue("name")) + " (m=" +
            StringUtils::toStr(float(compound.theoretical_mass)) + ", z=" +
            StringUtils::toStr(compound.getChargeState()) + ", rt=" +
            StringUtils::toStr(float(double(compound.getMetaValue("expected_rt")))) + ")");
  }

  /// Add "peptide" identifications with information about targets to features
  Size FeatureFinderAlgorithmMetaboIdent::addTargetAnnotations_(FeatureMap& features)
  {
    Size n_shared = 0;
    set<std::string> found_refs;
    for (FeatureMap::Iterator it = features.begin(); it != features.end(); ++it)
    {
      found_refs.insert(it->getMetaValue("PeptideRef"));
      if (it->metaValueExists("alt_PeptideRef"))
      {
        n_shared++;
        StringList alt_refs = it->getMetaValue("alt_PeptideRef");
        found_refs.insert(alt_refs.begin(), alt_refs.end());
      }
    }
    // targets without features: identifications (without matches and scores) of run "id" that no feature links,
    // at the expected position of the target
    size_t n_missing = library_.getCompounds().size() - found_refs.size();
    if (n_missing == 0)
    {
      return n_shared; // for summary statistics
    }
    IdentificationData::Run& run = features.getIdentificationData().addRun("id");
    const IdentificationData::SourceId source = run.addSource(IdentificationData::SourceFile());
    Size n_added = 0;
    for (vector<TargetedExperiment::Compound>::const_iterator it =
           library_.getCompounds().begin(); it != library_.getCompounds().end();
         ++it)
    {
      if (!found_refs.contains(it->id))
      {
        IdentificationData::Observation target;
        target.setMetaValue("label", it->getMetaValue("name"));
        target.setMetaValue("PeptideRef", it->id);
        target.rt = double(it->getMetaValue("expected_rt"));
        target.mz = calculateMZ_(it->theoretical_mass, it->getChargeState());
        // Add IM annotation if available
        if (it->metaValueExists("expected_im"))
        {
          target.setMetaValue("expected_im", it->getMetaValue("expected_im"));
        }
        run.addIdentification(source, target);
        ++n_added;
      }
      if (n_added >= n_missing)
      {
        break; // found all
      }
    }
    return n_shared; // for summary statistics
  }

  void FeatureFinderAlgorithmMetaboIdent::extractTransformations_(const FeatureMap& features)
  {
    TransformationDescription::DataPoints points;
    for (const auto& f : features)
    {
      TransformationDescription::DataPoint point;
      point.first = (double)f.getMetaValue("expected_rt");
      point.second = f.getRT();
      point.note = StringUtils::toStr(f.getMetaValue("PeptideRef"));
      points.push_back(point);
    }
    trafo_.setDataPoints(points);
  }

  void FeatureFinderAlgorithmMetaboIdent::setFromMS1Data(const PeakMap& m)
  {
    ms_data_ = m;
    prepareMSData_();
  }

  void FeatureFinderAlgorithmMetaboIdent::setFromMS1Data(PeakMap&& m)
  {
    ms_data_ = std::move(m);
    prepareMSData_();
  }

  void FeatureFinderAlgorithmMetaboIdent::prepareMSData_()
  {
    vector<MSSpectrum>& specs = ms_data_.getSpectra();

    // keep only MS1
    specs.erase(
      std::remove_if(specs.begin(), specs.end(),
        [](const MSSpectrum & s) { return s.getMSLevel() != 1; }),
      specs.end());

    // The chromatograms are extracted in the order of the spectra, and the peak picking requires them sorted by RT.
    // Spectra can be out of order, e.g. in Waters files that store a second MS1 function (lock mass) after the first.
    if (!ms_data_.isSorted(true))
    {
      OPENMS_LOG_INFO << "Sorting the MS1 spectra by retention time (and their peaks by m/z)." << endl;
      ms_data_.sortSpectra(true);
    }
  }

}
