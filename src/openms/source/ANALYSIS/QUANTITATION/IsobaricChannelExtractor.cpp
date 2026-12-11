// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Stephan Aiche, Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricChannelExtractor.h>
#include <OpenMS/ANALYSIS/ID/PrecursorPurity.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricQuantitationMethod.h>

#include <OpenMS/ANALYSIS/QUANTITATION/TMTTenPlexQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/TMTElevenPlexQuantitationMethod.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/KERNEL/RangeUtils.h>
#include <OpenMS/KERNEL/ConsensusFeature.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/MATH/StatisticFunctions.h>

#include <algorithm>
#include <cmath>
#include <limits>

// #define ISOBARIC_CHANNEL_EXTRACTOR_DEBUG
// #undef ISOBARIC_CHANNEL_EXTRACTOR_DEBUG

namespace OpenMS
{
  namespace
  {
    /// For each channel of @p channels: the m/z range (lower, upper] of the peaks that are closer to its center than to
    /// the center of any other channel. A peak is the reporter ion of the channel it is closest to only, even if it is
    /// within the reporter_mass_shift of a neighbouring channel too (TMT 32/35plex: channels 0.0029 Th apart).
    std::vector<std::pair<double, double>> closestRanges(const IsobaricQuantitationMethod::IsobaricChannelList& channels)
    {
      std::vector<std::pair<double, double>> ranges;
      ranges.reserve(channels.size());
      for (const auto& channel : channels)
      {
        double lower = -std::numeric_limits<double>::infinity();
        double upper = std::numeric_limits<double>::infinity();
        for (const auto& other : channels)
        {
          if (other.center < channel.center) { lower = std::max(lower, (other.center + channel.center) / 2.0); }
          else if (other.center > channel.center) { upper = std::min(upper, (other.center + channel.center) / 2.0); }
        }
        ranges.emplace_back(lower, upper);
      }
      return ranges;
    }
  }


  // Maximum allowed search window for TMT-10 reporter ions. The channels are only 0.006 Th apart.
  // Allowing anything larger will result in wrong quantifications for empty channels.
  // Also used for TMT_11PLEX
  double TMT_10AND11PLEX_CHANNEL_TOLERANCE = 0.003;


  IsobaricChannelExtractor::PurityState_::PurityState_(const PeakMap& targetExp) :
    baseExperiment(targetExp)
  {
    // initialize precursorScan with end(), it will be updated later on
    // from the calling method
    precursorScan = baseExperiment.end();

    // find the first ms1 scan in the experiment
    followUpScan = baseExperiment.begin();
    while (followUpScan != baseExperiment.end() && followUpScan->getMSLevel() != 1)
    {
      ++followUpScan;
    }

    // check if we found one
    hasFollowUpScan = followUpScan != baseExperiment.end();
  }


  void IsobaricChannelExtractor::PurityState_::advanceFollowUp(const double rt)
  {
    // advance follow up scan until we found a ms1 scan with a bigger RT
    if (followUpScan != baseExperiment.end()) ++followUpScan;
    while (followUpScan != baseExperiment.end())
    {
      if (followUpScan->getMSLevel() == 1 && followUpScan->getRT() > rt)
      {
        break;
      }
      ++followUpScan;
    }

    // check if we found one
    hasFollowUpScan = followUpScan != baseExperiment.end();
  }

  bool IsobaricChannelExtractor::PurityState_::followUpValid(const double rt) const
  {
    return hasFollowUpScan ? rt < followUpScan->getRT() : true;
  }

  IsobaricChannelExtractor::IsobaricChannelExtractor(const IsobaricQuantitationMethod* const quant_method) :
    DefaultParamHandler("IsobaricChannelExtractor"),
    quant_method_(quant_method),
    selected_activation_("any"),
    reporter_mass_shift_(0.1),
    min_precursor_intensity_(1.0),
    keep_unannotated_precursor_(true),
    min_reporter_intensity_(0.0),
    remove_low_intensity_quantifications_(false),
    min_precursor_purity_(0.0),
    max_precursor_isotope_deviation_(10),
    interpolate_precursor_purity_(false),
    channel_mz_delta()
  {
    setDefaultParams_();
  }

  IsobaricChannelExtractor::IsobaricChannelExtractor(const IsobaricChannelExtractor& other) = default;

  IsobaricChannelExtractor& IsobaricChannelExtractor::operator=(const IsobaricChannelExtractor& rhs)
  {
    if (this == &rhs)
      return *this;

    DefaultParamHandler::operator=(rhs);
    quant_method_ = rhs.quant_method_;
    selected_activation_ = rhs.selected_activation_;
    reporter_mass_shift_ = rhs.reporter_mass_shift_;
    min_precursor_intensity_ = rhs.min_precursor_intensity_;
    keep_unannotated_precursor_ = rhs.keep_unannotated_precursor_;
    min_reporter_intensity_ = rhs.min_reporter_intensity_;
    remove_low_intensity_quantifications_ = rhs.remove_low_intensity_quantifications_;
    min_precursor_purity_ = rhs.min_precursor_purity_;
    max_precursor_isotope_deviation_ = rhs.max_precursor_isotope_deviation_;
    interpolate_precursor_purity_ = rhs.interpolate_precursor_purity_;
    channel_mz_delta = rhs.channel_mz_delta;

    return *this;
  }

  void IsobaricChannelExtractor::setDefaultParams_()
  {
    defaults_.setValue("select_activation", "auto", "Operate only on MSn scans where any of its precursors features a certain activation method. Setting to \"auto\" uses HCD and HCID spectra. Set to empty string if you want to disable filtering.");
    std::vector<std::string> activation_list;
    activation_list.emplace_back("auto");
    activation_list.insert(activation_list.end(), Precursor::NamesOfActivationMethod, Precursor::NamesOfActivationMethod + static_cast<size_t>(Precursor::ActivationMethod::SIZE_OF_ACTIVATIONMETHOD) - 1);
    activation_list.emplace_back("any"); // allow disabling this

    defaults_.setValidStrings("select_activation", activation_list);

    defaults_.setValue("reporter_mass_shift", 0.002, "Allowed shift (left to right) in Th from the expected position. A signal only counts for the channel it is closest to.");
    defaults_.setMinFloat("reporter_mass_shift", 0.0001); // ~0.7ppm -- no need to allow any lower value; this is more than enough for TMT-10plex (0.006 distance between channels, i.e. 60 times wider)
    defaults_.setMaxFloat("reporter_mass_shift", 0.5);

    defaults_.setValue("min_precursor_intensity", 1.0, "Minimum intensity of the precursor to be extracted. MS/MS scans having a precursor with a lower intensity will not be considered for quantitation.");
    defaults_.setMinFloat("min_precursor_intensity", 0.0);

    defaults_.setValue("keep_unannotated_precursor", "true", "Flag if precursor with missing intensity value or missing precursor spectrum should be included or not.");
    defaults_.setValidStrings("keep_unannotated_precursor", {"true","false"});

    defaults_.setValue("min_reporter_intensity", 0.0, "Minimum intensity of the individual reporter ions to be extracted.");
    defaults_.setMinFloat("min_reporter_intensity", 0.0);

    defaults_.setValue("discard_low_intensity_quantifications", "false", "Remove all reporter intensities if a single reporter is below the threshold given in 'min_reporter_intensity'.");
    defaults_.setValidStrings("discard_low_intensity_quantifications", {"true","false"});

    defaults_.setValue("min_precursor_purity", 0.0, "Minimum fraction of the total intensity in the isolation window of the precursor spectrum attributable to the selected precursor.");
    defaults_.setMinFloat("min_precursor_purity", 0.0);
    defaults_.setMaxFloat("min_precursor_purity", 1.0);

    defaults_.setValue("precursor_isotope_deviation", 10.0, "Maximum allowed deviation (in ppm) between theoretical and observed isotopic peaks of the precursor peak in the isolation window to be counted as part of the precursor.");
    defaults_.setMinFloat("precursor_isotope_deviation", 0.0);
    defaults_.addTag("precursor_isotope_deviation", "advanced");

    defaults_.setValue("purity_interpolation", "true", "If set to true the algorithm will try to compute the purity as a time weighted linear combination of the precursor scan and the following scan. If set to false, only the precursor scan will be used.");
    defaults_.setValidStrings("purity_interpolation", {"true","false"});
    defaults_.addTag("purity_interpolation", "advanced");

    defaultsToParam_();
  }

  void IsobaricChannelExtractor::updateMembers_()
  {
    selected_activation_ = getParameters().getValue("select_activation").toString();
    reporter_mass_shift_ = getParameters().getValue("reporter_mass_shift");
    min_precursor_intensity_ = getParameters().getValue("min_precursor_intensity");
    keep_unannotated_precursor_ = getParameters().getValue("keep_unannotated_precursor") == "true";
    min_reporter_intensity_ = getParameters().getValue("min_reporter_intensity");
    remove_low_intensity_quantifications_ = getParameters().getValue("discard_low_intensity_quantifications") == "true";
    min_precursor_purity_ = getParameters().getValue("min_precursor_purity");
    max_precursor_isotope_deviation_ = getParameters().getValue("precursor_isotope_deviation");
    interpolate_precursor_purity_ = getParameters().getValue("purity_interpolation") == "true";
    Size number_of_channels = quant_method_->getNumberOfChannels();

    /* check for sensible parameters */
    if ((( number_of_channels == 10) || (number_of_channels == 11))
        && reporter_mass_shift_ > TMT_10AND11PLEX_CHANNEL_TOLERANCE)
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Error: Both TMT-10plex and TMT-11plex require reporter mass shifts <= 0.003 to avoid channel ambiguity!");
    }
  }

  bool IsobaricChannelExtractor::isValidPrecursor_(const Precursor& precursor) const
  {
    return (!(precursor.getIntensity() > 0.0) && keep_unannotated_precursor_) || !(precursor.getIntensity() < min_precursor_intensity_);
  }

  bool IsobaricChannelExtractor::hasLowIntensityReporter_(const ConsensusFeature& cf) const
  {
    for (ConsensusFeature::const_iterator cf_it = cf.begin();
         cf_it != cf.end();
         ++cf_it)
    {
      if (cf_it->getIntensity() == 0.0)
      {
        return true;
      }
    }

    return false;
  }

  double IsobaricChannelExtractor::computeSingleScanPrecursorPurity_(const PeakMap::ConstIterator& ms2_spec, const PeakMap::SpectrumType& precursor_spec) const
  {

    typedef PeakMap::SpectrumType::ConstIterator const_spec_iterator;

    // compute distance between isotopic peaks based on the precursor charge.
    const double charge_dist = Constants::C13C12_MASSDIFF_U / static_cast<double>(ms2_spec->getPrecursors()[0].getCharge());

    // the actual boundary values: the isolation window offsets are relative to its target m/z, which differs from the
    // selected ion's m/z when the instrument re-centred the window (or picked a different isotope peak)
    const double window_center = PrecursorPurity::isolationWindowCenter(ms2_spec->getPrecursors()[0]);
    const double strict_lower_mz = window_center - ms2_spec->getPrecursors()[0].getIsolationWindowLowerOffset();
    const double strict_upper_mz = window_center + ms2_spec->getPrecursors()[0].getIsolationWindowUpperOffset();

    const double fuzzy_lower_mz = strict_lower_mz - (strict_lower_mz * max_precursor_isotope_deviation_ / 1000000);
    const double fuzzy_upper_mz = strict_upper_mz + (strict_upper_mz * max_precursor_isotope_deviation_ / 1000000);

    // first find the actual precursor peak
    Size precursor_peak_idx = precursor_spec.findNearest(ms2_spec->getPrecursors()[0].getMZ());
    const Peak1D& precursor_peak = precursor_spec[precursor_peak_idx];

    // now we get ourselves some border iterators
    const_spec_iterator lower_bound = precursor_spec.MZBegin(fuzzy_lower_mz);
    const_spec_iterator upper_bound = precursor_spec.MZEnd(ms2_spec->getPrecursors()[0].getMZ());

    // Only intensity inside the isolation window counts, the precursor's own peaks included: when the window is not
    // centred on the precursor (see isolationWindowCenter()), the precursor peak or some of its isotopes lie outside it.
    // Weight 1 inside the window, 0.5 in its fuzzy border (its borders are not sharp), 0 outside.
    auto window_weight = [&](double mz)
    {
      if (mz > strict_lower_mz && mz < strict_upper_mz) return 1.0;
      if (mz > fuzzy_lower_mz && mz < fuzzy_upper_mz) return 0.5;
      return 0.0;
    };

    Peak1D::IntensityType precursor_intensity = window_weight(precursor_peak.getMZ()) * precursor_peak.getIntensity();
    Peak1D::IntensityType total_intensity = 0;

    // ------------------------------------------------------------------------------
    // try to find a match for our isotopic peak on the left side

    double expected_next_mz = precursor_peak.getMZ() - charge_dist;

    while (expected_next_mz > fuzzy_lower_mz)
    {
      // find nearest peak in precursor window
      const_spec_iterator np_it = precursor_spec.MZBegin(lower_bound, expected_next_mz, upper_bound);

      // Compare the peaks below and above the expected position, staying inside the window.
      if (np_it != lower_bound)
      {
        const_spec_iterator previous_it = np_it;
        --previous_it;
        if (np_it == upper_bound || std::fabs(previous_it->getMZ() - expected_next_mz) < std::fabs(np_it->getMZ() - expected_next_mz))
        {
          np_it = previous_it;
        }
      }
      if (np_it == upper_bound)
      {
        break; // This half of the isolation window contains no peaks.
      }

      // compute difference between found peak and expected
      double min_diff = std::fabs(np_it->getMZ() - expected_next_mz)  * 1000000 / expected_next_mz;

      // check if we found an isotopic peak
      if (min_diff < max_precursor_isotope_deviation_)
      {
#ifdef ISOBARIC_CHANNEL_EXTRACTOR_DEBUG
        std::cerr << "Mark peak as isotopic peak POS: " << precursor_spec[min_idx] << " (diff: " << min_diff << " vs " << max_precursor_isotope_deviation_ << ")\n";
#endif
        precursor_intensity += window_weight(np_it->getMZ()) * np_it->getIntensity();

        // update expected_next_mz
        expected_next_mz = np_it->getMZ() - charge_dist;
      }
      else
      {
#ifdef ISOBARIC_CHANNEL_EXTRACTOR_DEBUG
        std::cerr << "No matching isotopic peak for expected pos: " << expected_next_mz << " (min reached diff: " << min_diff << " vs " << max_precursor_isotope_deviation_ << ")\n";
#endif
        // update expected_next_mz with theoretical position
        expected_next_mz -= charge_dist;
      }
    }

    // ------------------------------------------------------------------------------
    // try to find a match for our isotopic peak on the right

    // redefine bounds
    lower_bound = precursor_spec.MZBegin(ms2_spec->getPrecursors()[0].getMZ());
    upper_bound = precursor_spec.MZEnd(fuzzy_upper_mz);

    expected_next_mz = precursor_peak.getMZ() + charge_dist;

    while (expected_next_mz < fuzzy_upper_mz)
    {
      // find nearest peak in precursor window
      const_spec_iterator np_it = precursor_spec.MZBegin(lower_bound, expected_next_mz, upper_bound);

      // Compare the peaks below and above the expected position, staying inside the window.
      if (np_it != lower_bound)
      {
        const_spec_iterator previous_it = np_it;
        --previous_it;
        if (np_it == upper_bound || std::fabs(previous_it->getMZ() - expected_next_mz) < std::fabs(np_it->getMZ() - expected_next_mz))
        {
          np_it = previous_it;
        }
      }
      if (np_it == upper_bound)
      {
        break; // This half of the isolation window contains no peaks.
      }

      // compute difference between found peak and expected
      double min_diff = std::fabs(np_it->getMZ() - expected_next_mz)  * 1000000 / expected_next_mz;

      // check if we found an isotopic peak
      if (min_diff < max_precursor_isotope_deviation_)
      {
#ifdef ISOBARIC_CHANNEL_EXTRACTOR_DEBUG
        std::cerr << "Mark peak as isotopic peak POS: " << precursor_spec[min_idx] << " (diff: " << min_diff << " vs " << max_precursor_isotope_deviation_ << ")\n";
#endif
        precursor_intensity += window_weight(np_it->getMZ()) * np_it->getIntensity();

        // update expected_next_mz
        expected_next_mz = np_it->getMZ() + charge_dist;
      }
      else
      {
#ifdef ISOBARIC_CHANNEL_EXTRACTOR_DEBUG
        std::cerr << "No matching isotopic peak for expected pos: " << expected_next_mz << " (min reached diff: " << min_diff << " vs " << max_precursor_isotope_deviation_ << ")\n";
#endif
        // update expected_next_mz with theoretical position
        expected_next_mz += charge_dist;
      }
    }

    // ------------------------------------------------------------------------------
    // compute total intensity in the isolation window
    for (auto it = precursor_spec.MZBegin(fuzzy_lower_mz); it != precursor_spec.end() && it->getMZ() < fuzzy_upper_mz; ++it)
    {
      total_intensity += window_weight(it->getMZ()) * it->getIntensity();
    }

    // a window without signal tells nothing about the purity (see computePrecursorPurity_())
    return total_intensity > 0 ? precursor_intensity / total_intensity : -1.0;
  }

  bool IsobaricChannelExtractor::scanWindowCoversChannels(const MSSpectrum& spec, const IsobaricQuantitationMethod& method, double tolerance)
  {
    const auto& windows = spec.getInstrumentSettings().getScanWindows();
    if (windows.empty() || method.getChannelInformation().empty()) return true; // nothing known: assume it does
    auto is_set = [](const ScanWindow& w) { return !(w.begin == 0.0 && w.end == 0.0); };
    if (std::none_of(windows.begin(), windows.end(), is_set)) return true;
    // every reporter m/z must lie in one of the (possibly disjoint) windows
    for (const auto& channel : method.getChannelInformation())
    {
      const bool covered = std::any_of(windows.begin(), windows.end(), [&](const ScanWindow& w)
      {
        return is_set(w) && channel.center >= w.begin - tolerance && channel.center <= w.end + tolerance;
      });
      if (!covered) return false;
    }
    return true;
  }

  double IsobaricChannelExtractor::computePrecursorPurity_(const PeakMap::ConstIterator& ms2_spec, const PurityState_& pState) const
  {
    // we cannot analyze precursors without a charge
    if (ms2_spec->getPrecursors()[0].getCharge() == 0)
    {
      return 1.0;
    }
    else
    {
#ifdef ISOBARIC_CHANNEL_EXTRACTOR_DEBUG
      std::cerr << "------------------ analyzing " << ms2_spec->getNativeID() << '\n';
#endif

      // compute purity of preceding ms1 scan (negative: no signal in the window)
      double early_scan_purity = computeSingleScanPrecursorPurity_(ms2_spec, *(pState.precursorScan));

      if (pState.hasFollowUpScan && interpolate_precursor_purity_)
      {
        double late_scan_purity = computeSingleScanPrecursorPurity_(ms2_spec, *(pState.followUpScan));
        // a survey scan without signal in the window (e.g. the precursor eluted before the next one) tells nothing
        // about the purity: take the other scan's
        if (early_scan_purity < 0 || late_scan_purity < 0)
        {
          return std::max(0.0, std::max(early_scan_purity, late_scan_purity));
        }

        // calculating the extrapolated, S2I value as a time weighted linear combination of the two scans
        // see: Savitski MM, Sweetman G, Askenazi M, Marto JA, Lang M, Zinn N, et al. (2011).
        // Analytical chemistry 83: 8959–67. http://www.ncbi.nlm.nih.gov/pubmed/22017476
        // std::fabs is applied to compensate for potentially negative RTs
        return std::fabs(ms2_spec->getRT() - pState.precursorScan->getRT()) *
               ((late_scan_purity - early_scan_purity) / std::fabs(pState.followUpScan->getRT() - pState.precursorScan->getRT()))
               + early_scan_purity;
      }
      else
      {
        return std::max(0.0, early_scan_purity);
      }
    }
  }

  void IsobaricChannelExtractor::extractChannels(const PeakMap& ms_exp_data, ConsensusMap& consensus_map)
  {
    if (ms_exp_data.empty())
    {
      OPENMS_LOG_WARN << "The given file does not contain any conventional peak data, but might"
                  " contain chromatograms. This tool currently cannot handle them, sorry.\n";
      throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Experiment has no scans!");
    }

    // check if RT is sorted (we rely on it)
    if (!ms_exp_data.isSorted(false))
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Spectra are not sorted in RT! Please sort them first!");
    }

    // clear the output map
    consensus_map.clear(false);
    consensus_map.setExperimentType("labeled_MS2");

    // create predicate for spectrum checking
    OPENMS_LOG_INFO << "Selecting scans with activation mode: " << selected_activation_ << '\n';
    
    // Select the two possible HCD activation modes according to PSI-MS ontology: HCID and HCD
    if (selected_activation_ == "auto") 
    {
      selected_activation_ = Precursor::NamesOfActivationMethod[static_cast<size_t>(Precursor::ActivationMethod::HCID)] + "," + Precursor::NamesOfActivationMethod[static_cast<size_t>(Precursor::ActivationMethod::HCD)];
    }

    HasActivationMethod<PeakMap::SpectrumType> isValidActivation(ListUtils::create<std::string>(selected_activation_));

    // Walk through the spectra and count, per MS-level, the total number of MSn scans, the number of
    // scans passing the activation-method filter, and a per-level breakdown of the activation modes
    // encountered (used for diagnostics below).
    //
    // The MS level used for quantification is the *highest* MS level present in the data (e.g. MS3 for
    // SPS-MS3 experiments, otherwise MS2). This is deliberately decided based on the MS-level structure
    // alone and NOT on the activation filter: for SPS-MS3 the reporter ions are contained in the MS3
    // scans, so quantifying a lower level would yield wrong results. The activation filter is only used
    // to select the scans *within* the chosen quantification level. See OpenMS issue #7165.
    std::map<UInt, UInt> ms_level_total;                            // all MSn scans per level
    std::map<UInt, UInt> ms_level_pass;                             // scans passing the activation filter per level
    std::map<UInt, std::map<std::string, UInt>> level_activation_modes;  // per-level activation-mode counts
    for (PeakMap::ConstIterator it = ms_exp_data.begin(); it != ms_exp_data.end(); ++it)
    {
      if (it->getMSLevel() == 1) continue; // never report MS1
      const UInt lvl = it->getMSLevel();
      ++ms_level_total[lvl];
      ++level_activation_modes[lvl][getActivationMethod_(*it)]; // count HCD, CID, ... per level
      if (selected_activation_ == "any" || isValidActivation(*it))
      {
        ++ms_level_pass[lvl];
      }
    }

    // helper to format the activation-mode breakdown of a given MS level, e.g. "HCD (106), CID (3)"
    auto formatActivationModes = [&level_activation_modes](UInt lvl) -> std::string
    {
      const auto lvl_it = level_activation_modes.find(lvl);
      if (lvl_it == level_activation_modes.end()) return "<none>";
      std::string s;
      bool first = true;
      for (const auto& am : lvl_it->second)
      {
        if (!first) s += ", ";
        s += (am.first.empty() ? "<none>" : am.first) + " (" + StringUtils::toStr(am.second) + ")";
        first = false;
      }
      return s;
    };

    if (ms_level_total.empty())
    { // only MS1 (or no MSn) scans present
      OPENMS_LOG_WARN << "No MS/MS(/MS) spectra found in the input. Result will be empty!\n";
      return;
    }

    if (ms_level_pass.empty())
    { // no scan at any MS level passes the activation filter
      OPENMS_LOG_WARN << "Filtering by MS/MS(/MS) and activation mode '" << selected_activation_ << "': no spectra pass the activation mode filter!\n"
               << "Activation modes found:\n";
      for (const auto& lvl : level_activation_modes)
      {
        OPENMS_LOG_WARN << "  MS" << lvl.first << ": " << formatActivationModes(lvl.first) << "\n";
      }
      OPENMS_LOG_WARN << "Set 'select_activation' to 'auto', 'any', or a matching activation method. Result will be empty!\n";
      return;
    }

    OPENMS_LOG_INFO << "Filtering by MS/MS(/MS) and activation mode '" << selected_activation_ << "':\n";
    for (const auto& lvl : ms_level_total)
    {
      const UInt passed = ms_level_pass.count(lvl.first) ? ms_level_pass[lvl.first] : 0;
      OPENMS_LOG_INFO << "  MS" << lvl.first << ": " << passed << "/" << lvl.second << " scans pass [activation modes: " << formatActivationModes(lvl.first) << "]\n";
    }

    // quantify on the highest MS level present in the data (see comment above)
    const UInt quant_ms_level = ms_level_total.rbegin()->first;
    const UInt passing_at_quant = ms_level_pass.count(quant_ms_level) ? ms_level_pass[quant_ms_level] : 0;

    if (passing_at_quant == 0)
    { // The highest MS level (used for quantification) contains scans, but none of them match the
      // selected activation, while a lower MS level does. Silently quantifying the lower level would
      // produce nonsensical results (e.g. SPS-MS3, where the reporter ions reside in the MS3 scans).
      // Fail loudly instead of silently returning wrong quantities. See OpenMS issue #7165.
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "None of the " + StringUtils::toStr(ms_level_total[quant_ms_level]) + " MS" + StringUtils::toStr(quant_ms_level) +
        " scans (the highest MS level present, which is used for isobaric quantification) match the selected activation '" +
        selected_activation_ + "', but lower MS-level scans do. For SPS-MS" + StringUtils::toStr(quant_ms_level) +
        " experiments the reporter ions reside in the MS" + StringUtils::toStr(quant_ms_level) + " scans; quantifying a lower MS level "
        "would give wrong results. Activation modes of the MS" + StringUtils::toStr(quant_ms_level) + " scans: " + formatActivationModes(quant_ms_level) +
        ". Please set 'select_activation' to 'auto' (HCD/HCID), 'any' (disable filtering), or the activation method matching your MS" +
        StringUtils::toStr(quant_ms_level) + " scans.");
    }

    OPENMS_LOG_INFO << "Using MS-level " << quant_ms_level << " for quantification.\n";

    // now we have picked data
    // --> assign peaks to channels
    UInt64 element_index(0);

    // the survey scans of the precursors are looked up per spectrum (see below)
    PurityState_ pState(ms_exp_data);

    PeakMap::ConstIterator it_last_MS2 = ms_exp_data.end(); // the MS2 spec whose precursor was isolated from MS1 (also if quant is in MS3)
    bool ms3 = false;
    Size skipped_scan_window = 0;
    for (PeakMap::ConstIterator it = ms_exp_data.begin(); it != ms_exp_data.end(); ++it)
    {
      if (it->getMSLevel() == 1) continue;
      if (it->getMSLevel() != quant_ms_level) continue;
      if ((*it).empty()) continue; // skip empty spectra
      if (!(selected_activation_ == "any" || isValidActivation(*it))) continue;

      // a reporter scan that does not reach every reporter m/z would report zeros for the channels it misses
      if (!scanWindowCoversChannels(*it, *quant_method_, reporter_mass_shift_))
      {
        OPENMS_LOG_DEBUG << "Skip spectrum " << it->getNativeID() << ": its scan window does not cover all reporter ions.\n";
        ++skipped_scan_window;
        continue;
      }

      // check precursor constraints
      if (!isValidPrecursor_(it->getPrecursors()[0]))
      {
        OPENMS_LOG_DEBUG << "Skip spectrum " << it->getNativeID() << ": Precursor doesn't fulfill all constraints.\n";
        continue;
      }

      if (it->getMSLevel() == 3)
      {
        ms3 = true;
        // we cannot save just the last MS2 but need to compare to the precursor info stored in the (potential MS3 spectrum)
        it_last_MS2 = ms_exp_data.getPrecursorSpectrum(it);

        if (it_last_MS2 == ms_exp_data.end())
        { // this only happens if an MS3 spec does not have a preceding MS2
          throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,std::string("No MS2 precursor information given for MS3 scan native ID ") + it->getNativeID() + " with RT " + StringUtils::toStr(it->getRT()));
        }
      }
      else
      {
        it_last_MS2 = it;
      }

      // check if MS1 precursor info is available
      if (it_last_MS2->getPrecursors().empty())
      {
        throw Exception::MissingInformation(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,std::string("No precursor information given for scan native ID ") + it->getNativeID() + " with RT " + StringUtils::toStr(it->getRT()));
      }

      // The precursor purity is that of the MS2 precursor in its survey scan, for MS3 quantification too: the MS3
      // precursors are fragments of the MS2 (SPS ions), which are not in the survey scan. The survey scan is the one
      // the MS2 references (spectrumRef), else the last MS1 before it (at the same FAIMS compensation voltage).
      pState.precursorScan = ms_exp_data.getPrecursorSpectrum(it_last_MS2);
      if (pState.precursorScan != ms_exp_data.end() && pState.precursorScan->getMSLevel() != 1) pState.precursorScan = ms_exp_data.end();
      if (pState.precursorScan != ms_exp_data.end())
      {
        // the next MS1 at the same FAIMS compensation voltage, for the interpolation
        const bool faims = pState.precursorScan->getDriftTimeUnit() == DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE;
        pState.followUpScan = it_last_MS2;
        while (pState.followUpScan != ms_exp_data.end() &&
               (pState.followUpScan->getMSLevel() != 1 ||
                (faims && (pState.followUpScan->getDriftTimeUnit() != DriftTimeUnit::FAIMS_COMPENSATION_VOLTAGE
                           || std::fabs(pState.followUpScan->getDriftTime() - pState.precursorScan->getDriftTime()) >= 0.01))))
        {
          ++pState.followUpScan;
        }
        pState.hasFollowUpScan = pState.followUpScan != ms_exp_data.end();
      }

      // check precursor purity if we have a valid precursor ..
      double precursor_purity = -1.0;
      if (pState.precursorScan != ms_exp_data.end())
      {
        precursor_purity = computePrecursorPurity_(it_last_MS2, pState);
        // check if purity is high enough
        if (precursor_purity < min_precursor_purity_)
        {
          OPENMS_LOG_DEBUG << "Skip spectrum " << it->getNativeID() << ": Precursor purity is below the threshold. [purity = " << precursor_purity << "]\n";
          continue;
        }
      }
      else
      {
        OPENMS_LOG_INFO << "No precursor available for spectrum: " << it->getNativeID() << '\n';
      }

      // store RT of MS2 scan and MZ of MS1 precursor ion as centroid of ConsensusFeature
      ConsensusFeature cf;
      cf.setUniqueId();
      cf.setRT(it_last_MS2->getRT());
      cf.setMZ(it_last_MS2->getPrecursors()[0].getMZ());

      Peak2D channel_value;
      channel_value.setRT(it->getRT());
      // for each each channel
      UInt64 map_index = 0;
      Peak2D::IntensityType overall_intensity = 0;
      const std::vector<std::pair<double, double>> closest = closestRanges(quant_method_->getChannelInformation());

      for (IsobaricQuantitationMethod::IsobaricChannelList::const_iterator cl_it = quant_method_->getChannelInformation().begin();
            cl_it != quant_method_->getChannelInformation().end();
            ++cl_it)
      {
        // set mz-position of channel
        channel_value.setMZ(cl_it->center);
        // reset intensity
        channel_value.setIntensity(0);

        // as every evaluation requires time, we cache the MZEnd iterator
        const PeakMap::SpectrumType::ConstIterator mz_end = it->MZEnd(cl_it->center + qc_dist_mz);

        // search for the non-zero signal closest to theoretical position
        // & check for closest signal within reasonable distance (0.5 Da) -- might find neighbouring TMT channel, but that should not confuse anyone
        int peak_count(0); // count peaks in user window -- should be only one, otherwise Window is too large
        PeakMap::SpectrumType::ConstIterator idx_nearest(mz_end);
        // the reporter ion: the closest peak within the user window that is not closer to another channel
        PeakMap::SpectrumType::ConstIterator idx_reporter(mz_end);
        for (PeakMap::SpectrumType::ConstIterator mz_it = it->MZBegin(cl_it->center - qc_dist_mz);
              mz_it != mz_end;
              ++mz_it)
        {
          if (mz_it->getIntensity() == 0) continue; // ignore 0-intensity shoulder peaks -- could be detrimental when de-calibrated
          double dist_mz = fabs(mz_it->getMZ() - cl_it->center);
          if (dist_mz < reporter_mass_shift_) ++peak_count;
          if (idx_nearest == mz_end // first peak
              || ((dist_mz < fabs(idx_nearest->getMZ() - cl_it->center)))) // closer to best candidate
          {
            idx_nearest = mz_it;
          }
          if (dist_mz < reporter_mass_shift_ // pass user threshold
              && mz_it->getMZ() > closest[map_index].first && mz_it->getMZ() <= closest[map_index].second
              && (idx_reporter == mz_end || dist_mz < fabs(idx_reporter->getMZ() - cl_it->center)))
          {
            idx_reporter = mz_it;
          }
        }
        if (idx_nearest != mz_end)
        {
          double mz_delta = cl_it->center - idx_nearest->getMZ();
          // stats: we don't care what shift the user specified
          channel_mz_delta[cl_it->name].mz_deltas.push_back(mz_delta);
          if (peak_count > 1) ++channel_mz_delta[cl_it->name].signal_not_unique;
        }
        if (idx_reporter != mz_end)
        {
          channel_value.setIntensity(idx_reporter->getIntensity());
        }

        // discard contribution of this channel as it is below the required intensity threshold
        if (channel_value.getIntensity() < min_reporter_intensity_)
        {
          channel_value.setIntensity(0);
        }

        overall_intensity += channel_value.getIntensity();
        // add channel to ConsensusFeature
        cf.insert(map_index, channel_value, element_index);
        ++map_index;
      } // ! channel_iterator

      // check if we keep this feature or if it contains low-intensity quantifications
      if (remove_low_intensity_quantifications_ && hasLowIntensityReporter_(cf))
      {
        continue;
      }

      // check featureHandles are not empty
      if (overall_intensity <= 0)
      {
        cf.setMetaValue("all_empty",std::string("true"));
      }
      // add purity information if we could compute it
      if (precursor_purity > 0.0)
      {
        cf.setMetaValue("precursor_purity", precursor_purity);
      }

      // embed the id of the scan from which the quantitative information was extracted
      cf.setMetaValue("scan_id", it->getNativeID());
      // embed the id of the scan from which the ID information should be extracted
      // helpful for mapping later
      if (ms3)
      {
        cf.setMetaValue("id_scan_id", it_last_MS2->getNativeID());
      }
      // ...as well as additional meta information
      cf.setMetaValue("precursor_intensity", it->getPrecursors()[0].getIntensity());

      cf.setCharge(it_last_MS2->getPrecursors()[0].getCharge());
      cf.setIntensity(overall_intensity);
      consensus_map.push_back(cf);

      // the tandem-scan in the order they appear in the experiment
      ++element_index;
    } // ! Experiment iterator

    if (skipped_scan_window > 0)
    {
      OPENMS_LOG_WARN << "Skipped " << skipped_scan_window << " MS" << quant_ms_level
                      << " scans whose scan window does not cover all reporter ions (they would report zero for the channels outside it).\n";
    }
    printStats();
    /// add meta information to the map
    registerChannelsInOutputMap(consensus_map);
  }

  void IsobaricChannelExtractor::registerChannelsInOutputMap(ConsensusMap& consensus_map, const std::string& filename)
  {
    // register the individual channels in the output consensus map
    Int index = 0;
    // if there are already column headers, we need to append to the end
    if (!consensus_map.getColumnHeaders().empty())
    {
      index = (--consensus_map.getColumnHeaders().cend())->first + 1;
    }

    for (IsobaricQuantitationMethod::IsobaricChannelList::const_iterator cl_it = quant_method_->getChannelInformation().begin();
         cl_it != quant_method_->getChannelInformation().end();
         ++cl_it)
    {
      ConsensusMap::ColumnHeader channel_as_map;
      if (!filename.empty())
      {
        channel_as_map.filename = filename;
      }
      // label is the channel + description provided in the Params
      channel_as_map.label = quant_method_->getMethodName() + "_" + cl_it->name;

      // TODO(aiche): number of features need to be set later
      channel_as_map.size = consensus_map.size();

      // add some more MetaInfo
      channel_as_map.setMetaValue("channel_name", cl_it->name);
      channel_as_map.setMetaValue("channel_id", cl_it->id);
      channel_as_map.setMetaValue("channel_description", cl_it->description);
      channel_as_map.setMetaValue("channel_center", cl_it->center);
      consensus_map.getColumnHeaders()[index] = channel_as_map;
      ++index;
    }
  }

  std::vector<double> IsobaricChannelExtractor::extractSingleSpec(Size spec_idx, const MSExperiment& exp, std::vector<std::pair<double, unsigned>>& channel_qc)
  {
      // for each channel
      unsigned map_index = 0;
      const auto& quant_spec = exp[spec_idx];
      std::vector<double> result (quant_method_->getNumberOfChannels(), 0.0);
      const std::vector<std::pair<double, double>> closest = closestRanges(quant_method_->getChannelInformation());

      if (quant_spec.empty())
      {
        OPENMS_LOG_WARN << "Quant. spectrum " << quant_spec.getNativeID() << " is empty. Skipping extraction.\n";
        return result;
      }

      // TODO try the following again to make it a bit faster
      // assumes sortedness of channel info. Should be given. TODO Add precondition to quant_method constructor?
      /*const auto& reporter_region_end = ++quant_spec.MZEnd(quant_method_->getChannelInformation().back().center + qc_dist_mz);

      const auto& reporter_region_start = quant_spec.MZBegin(quant_spec.begin(), quant_method_->getChannelInformation().front().center - qc_dist_mz, reporter_region_end);
      std::cout << "reporter_region_start: " << reporter_region_start->getMZ() << '\n';

      if (reporter_region_end != quant_spec.end())
      {
        std::cout << "reporter_region_end: " << reporter_region_end->getMZ() << '\n';
      } else {
        std::cout << "reporter_region_end: " << "end\n";
        return result;
      }*/

      // TODO I wonder if full linear search inside the reporter region is faster since it can be better optimized by the compiler
      for (IsobaricQuantitationMethod::IsobaricChannelList::const_iterator cl_it = quant_method_->getChannelInformation().begin();
            cl_it != quant_method_->getChannelInformation().end();
            ++cl_it)
      {
        // set mz-position of channel
        auto reporter_mz = cl_it->center;
        
        
        // if (reporter_mz < reporter_region_start->getMZ() || reporter_mz > reporter_region_end->getMZ()) continue;
        
        
        // as every evaluation requires time, we cache the MZEnd iterator
        const PeakMap::SpectrumType::ConstIterator mz_end = quant_spec.MZEnd(/*reporter_region_start,*/ reporter_mz + qc_dist_mz/*, reporter_region_end*/);

        // search for the non-zero signal closest to theoretical position
        // & check for closest signal within reasonable distance (0.5 Da) -- might find neighbouring TMT channel, but that should not confuse anyone
        int peak_count(0); // count peaks in user window -- should be only one, otherwise Window is too large
        PeakMap::SpectrumType::ConstIterator idx_nearest(mz_end);
        // the reporter ion: the closest peak within the user window that is not closer to another channel
        PeakMap::SpectrumType::ConstIterator idx_reporter(mz_end);
        for (PeakMap::SpectrumType::ConstIterator mz_it = quant_spec.MZBegin(/*reporter_region_start,*/ reporter_mz - qc_dist_mz/*, reporter_region_end*/);
              mz_it != mz_end;
              ++mz_it)
        {
          if (mz_it->getIntensity() == 0) continue; // ignore 0-intensity shoulder peaks -- could be detrimental when de-calibrated
          double dist_mz = fabs(mz_it->getMZ() - reporter_mz);
          if (dist_mz < reporter_mass_shift_) ++peak_count;
          if (idx_nearest == mz_end // first peak
              || ((dist_mz < fabs(idx_nearest->getMZ() - reporter_mz)))) // closer to best candidate
          {
            idx_nearest = mz_it;
          }
          if (dist_mz < reporter_mass_shift_ // pass user threshold
              && mz_it->getMZ() > closest[map_index].first && mz_it->getMZ() <= closest[map_index].second
              && (idx_reporter == mz_end || dist_mz < fabs(idx_reporter->getMZ() - reporter_mz)))
          {
            idx_reporter = mz_it;
          }
        }
        channel_qc[map_index].second = peak_count;
        if (idx_nearest != mz_end)
        {
          // stats: we don't care what shift the user specified
          channel_qc[map_index].first = reporter_mz - idx_nearest->getMZ();
        }
        if (idx_reporter != mz_end)
        {
          result[map_index] = idx_reporter->getIntensity();
        }

        ++map_index;
      } // ! channel_iterator

      return result;
  }

  void IsobaricChannelExtractor::printStats()
  {
    printStats(channel_mz_delta);
  }

  void IsobaricChannelExtractor::printStats(ChannelQCSet& stats) const
  {
    const auto number_of_channels = quant_method_->getNumberOfChannels();
    // print stats about m/z calibration / presence of signal
    OPENMS_LOG_INFO << "Calibration stats: Median distance of observed reporter ions m/z to expected position (up to " << qc_dist_mz << " Th):\n";
    bool impurities_found(false);
    for (IsobaricQuantitationMethod::IsobaricChannelList::const_iterator cl_it = quant_method_->getChannelInformation().begin();
      cl_it != quant_method_->getChannelInformation().end();
      ++cl_it)
    {
      { std::string ch_n = cl_it->name; StringUtils::fillRight(ch_n, ' ', 4);
        std::string ch_c = StringUtils::toStr(cl_it->center).substr(0, 7); StringUtils::fillRight(ch_c, ' ', 7);
        OPENMS_LOG_INFO << "  ch " << ch_n << " (~" << ch_c << "): "; }
      if (stats.contains(cl_it->name))
      {
        // sort
        double median = Math::median(stats[cl_it->name].mz_deltas.begin(), stats[cl_it->name].mz_deltas.end(), false);
        if (((number_of_channels == 10) || (number_of_channels == 11)) &&
            (fabs(median) > TMT_10AND11PLEX_CHANNEL_TOLERANCE) &&
            (int(cl_it->center) != 126 && int(cl_it->center) != 131)) // these two channels have ~1 Th spacing.. so they do not suffer from the tolerance problem
        { // the channel was most likely empty, and we picked up the neighbouring channel's data (~0.006 Th apart). So reporting median here is misleading.
          OPENMS_LOG_INFO << "<invalid data (>" << TMT_10AND11PLEX_CHANNEL_TOLERANCE << " Th channel tolerance)>\n";
        }
        else
        {
          OPENMS_LOG_INFO << median << " Th";
          if (stats[cl_it->name].signal_not_unique > 0) 
          {
            OPENMS_LOG_INFO << " [MSn impurity (within " << reporter_mass_shift_ << " Th): " << stats[cl_it->name].signal_not_unique << " windows|spectra]";
            impurities_found = true;
          }
          OPENMS_LOG_INFO << "\n";
        }
      }
      else
      {
        OPENMS_LOG_INFO << "<no data>\n";
      }
    }
    if (impurities_found) OPENMS_LOG_INFO << "\nImpurities within the allowed reporter mass shift " << reporter_mass_shift_ << " Th have been found." 
                                   << "They can be ignored if the spectra are m/z calibrated (see above), since only the peak closest to the theoretical position is used for quantification!";
    OPENMS_LOG_INFO << '\n';
  }

  void IsobaricChannelExtractor::printStatsWithMissing(std::vector<ChannelQC>& stats) const
  {
    Size number_of_channels = quant_method_->getNumberOfChannels();
    // print stats about m/z calibration / presence of signal
    OPENMS_LOG_INFO << "Calibration stats (up to " << qc_dist_mz << " m/z), Impurities up to " << reporter_mass_shift_ << " m/z):\n";
    bool impurities_found(false);
    Size channel_nr = 0;
    for (IsobaricQuantitationMethod::IsobaricChannelList::const_iterator cl_it = quant_method_->getChannelInformation().begin();
      cl_it != quant_method_->getChannelInformation().end();
      ++cl_it)
    {
      { std::string ch_n = cl_it->name; StringUtils::fillRight(ch_n, ' ', 4);
        std::string ch_c = StringUtils::toStr(cl_it->center).substr(0, 7); StringUtils::fillRight(ch_c, ' ', 7);
        OPENMS_LOG_INFO << "  ch " << ch_n << " (~" << ch_c << "): "; }
      auto& cur_deltas = stats[channel_nr].mz_deltas;
      Size old_size = cur_deltas.size();
      // filter out NaN in mz_deltas
      cur_deltas.erase(std::remove_if(cur_deltas.begin(), cur_deltas.end(), [](double value) {
        return std::isnan(value);
      }), cur_deltas.end());

      Size missing = old_size - cur_deltas.size();

      // A channel without any reporter signal (e.g. a run that is not labelled with this method) has no
      // deltas; Math::median would throw on the empty range.
      if (cur_deltas.empty())
      {
        OPENMS_LOG_INFO << "<no signal> | #missing: " << missing << "\n";
        ++channel_nr;
        continue;
      }

      // sort
      double median = Math::median(cur_deltas.begin(), cur_deltas.end(), false);
      // transform to absolute value
      std::transform(cur_deltas.begin(), cur_deltas.end(), cur_deltas.begin(), [](const auto& v){return std::abs(v);});
      double abs_median = Math::median(cur_deltas.begin(), cur_deltas.end(), false);

      if (((number_of_channels == 10) || (number_of_channels == 11)) &&
          (abs_median > TMT_10AND11PLEX_CHANNEL_TOLERANCE) &&
          (int(cl_it->center) != 126 && int(cl_it->center) != 131)) // these two channels have ~1 Th spacing.. so they do not suffer from the tolerance problem
      { // the channel was most likely empty, and we picked up the neighbouring channel's data (~0.006 Th apart). So reporting median here is misleading.
        OPENMS_LOG_INFO << "<invalid data (>" << TMT_10AND11PLEX_CHANNEL_TOLERANCE << " Th channel tolerance)>\n";
      }
      else
      {
        OPENMS_LOG_INFO << "Median error: " << median << " m/z |";
        OPENMS_LOG_INFO << " MAD: " << abs_median << " m/z |";
        OPENMS_LOG_INFO << " #impurity peaks: " << stats[channel_nr].signal_not_unique << "|";
        if (stats[channel_nr].signal_not_unique > 0)
        {
          impurities_found = true;
        }
        OPENMS_LOG_INFO << " #missing: " << missing << "\n";
      }
      ++channel_nr;
    }
    if (impurities_found) OPENMS_LOG_INFO << "\nImpurities within the allowed reporter mass shift " << reporter_mass_shift_ << " m/z have been found." 
                                   << "They can be ignored if the spectra are m/z calibrated (see above), since only the peak closest to the theoretical position is used for quantification!";
    OPENMS_LOG_INFO << '\n';
  }

  /**
   * @brief Clears channel statistics, e.g., after a new experiment has been loaded.
   */
  void IsobaricChannelExtractor::clearStats()
  {
    channel_mz_delta.clear();
  }

  /**
   * @brief Clears channel statistics, e.g., after a new experiment has been loaded.
   */
  ChannelQCSet& IsobaricChannelExtractor::getStats()
  {
    return channel_mz_delta;
  }

} // namespace
