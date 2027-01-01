// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Mathias Walzer $
// $Authors: Mathias Walzer, Samuel Wein $
// --------------------------------------------------------------------------

#include "../DATASTRUCTURES/RegularExpressionInternal.h"
#include <OpenMS/CHEMISTRY/SpectrumAnnotator.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/KERNEL/SpectrumHelper.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/MATH/StatisticFunctions.h>

#include <limits>
#include <numeric>

using namespace std;

namespace OpenMS
{
  using Internal::RegularExpressionAccess;

  namespace
  {
    /// Generates the theoretical spectrum of @p ph (charges 1 to min(2, hit charge)) with ion metadata enabled
    /// and aligns it to @p spec, which is sorted by position first if necessary.
    void alignToTheoretical(PeakSpectrum& spec, const PeptideHit& ph, const TheoreticalSpectrumGenerator& tg, const SpectrumAlignment& sa,
                            PeakSpectrum& theoretical_spec, vector<pair<Size, Size>>& alignment)
    {
      const Int zmin = 1;
      const Int zmax = 2;
      const Param& tg_params = tg.getParameters();
      const bool add_metainfo = tg_params.exists("add_metainfo") && !tg_params.getValue("add_metainfo").toBool();
      // c- and x-ions are undefined for peptides with fewer than two residues and make
      // TheoreticalSpectrumGenerator throw InvalidSize; disable them on a local copy of the
      // generator so a one-residue hit is annotated with the remaining ion types instead.
      const bool disable_cx = ph.getSequence().size() < 2 &&
                              ((tg_params.exists("add_c_ions") && tg_params.getValue("add_c_ions").toBool()) ||
                               (tg_params.exists("add_x_ions") && tg_params.getValue("add_x_ions").toBool()));
      if (add_metainfo || disable_cx)
      {
        TheoreticalSpectrumGenerator tg_copy(tg);
        Param tg_param(tg_copy.getParameters());
        if (add_metainfo) { tg_param.setValue("add_metainfo", "true"); }
        if (disable_cx)
        {
          tg_param.setValue("add_c_ions", "false");
          tg_param.setValue("add_x_ions", "false");
        }
        tg_copy.setParameters(tg_param);
        tg_copy.getSpectrum(theoretical_spec, ph.getSequence(), zmin, min(ph.getCharge(), zmax));
      }
      else
      {
        tg.getSpectrum(theoretical_spec, ph.getSequence(), zmin, min(ph.getCharge(), zmax));
      }
      OPENMS_PRECONDITION(theoretical_spec.isSorted(), "TheoreticalSpectrumGenerator::getSpectrum did not yield a sorted spectrum!")

      if (!spec.isSorted()) { spec.sortByPosition(); }
      sa.getSpectrumAlignment(alignment, theoretical_spec, spec);  // peaks from theor. may be matched to none or one in spec!
    }

    /// Returns the first data array named @p name, or nullptr
    template<typename DataArrays>
    const typename DataArrays::value_type* findDataArray(const DataArrays& arrays, const std::string& name)
    {
      auto it = getDataArrayByName(arrays, name);
      return it == arrays.end() ? nullptr : &*it;
    }
  }

  const RegularExpression SpectrumAnnotator::nt_regex_("[a,b,c][[:digit:]]+[+]*");
  const RegularExpression SpectrumAnnotator::ct_regex_("[x,y,z][[:digit:]]+[+]*");
  const RegularExpression SpectrumAnnotator::seriesposition_regex_("[a,b,c,x,y,z]([[:digit:]]+)[+,-]*[[:word:]]*[+]*");

  SpectrumAnnotator::SpectrumAnnotator() :
    DefaultParamHandler("SpectrumAnnotator")
  {
    defaults_.setValue("basic_statistics", "true", "If set, meta values for peak_number, sum_intensity, matched_ion_number, matched_intensity are added");
    defaults_.setValidStrings("basic_statistics", {"true","false"});
    /** adds meta values
     peak_number
     sum_intensity
     matched_ion_number
     matched_intensity
    */
    defaults_.setValue("list_of_ions_matched", "true", "If set, meta values for matched_ions are added");
    defaults_.setValidStrings("list_of_ions_matched", {"true","false"});
    /** adds meta values
     matched_ions
    */
    defaults_.setValue("max_series", "true", "If set, meta values for max_series_type, max_series_size are added");
    defaults_.setValidStrings("max_series", {"true","false"});
    /** adds meta values
     max_series_type
     max_series_size
    */
    defaults_.setValue("S/N_statistics", "true", "If set to 1 isotope peaks of the product ion peaks are added");
    defaults_.setValidStrings("S/N_statistics", {"true","false"});
    /** adds meta values
     sn_by_matched_intensity
     sn_by_median_intensity
    */
    defaults_.setValue("precursor_statistics", "true", "If set, meta values for precursor_in_ms2 are added");
    defaults_.setValidStrings("precursor_statistics", {"true","false"});
    /** adds meta values
     precursor_in_ms2
    */
    defaults_.setValue("topNmatch_fragmenterrors", unsigned(7), "If set n > 0,  meta values for topN_meanfragmenterror, topN_MSEfragmenterror, topN_stddevfragmenterror are added");
    /** adds meta values
     topN_meanfragmenterror
     topN_MSEfragmenterror
     topN_stddevfragmenterror
    */
    // TODO right now topN matched, but additional information would be gained if the topN would be assembled from NOT ONLY the matched (high intense peak not identified?)

    defaults_.setValue("fragmenterror_statistics", "true", "If set, meta values for median_fragment_error, IQR_fragment_error are added");
    defaults_.setValidStrings("fragmenterror_statistics", {"true","false"});
    /** adds meta values
     median_fragment_error
     IQR_fragment_error
    */
    defaults_.setValue("terminal_series_match_ratio", "true", "If set, meta values for NTermIonCurrentRatio, CTermIonCurrentRatio are added");
    defaults_.setValidStrings("terminal_series_match_ratio", {"true","false"});
    /** adds meta values
     NTermIonCurrentRatio
     CTermIonCurrentRatio
    */

    defaultsToParam_();
  }

  SpectrumAnnotator::SpectrumAnnotator(const SpectrumAnnotator& rhs) = default;

  SpectrumAnnotator& SpectrumAnnotator::operator=(const SpectrumAnnotator& rhs) = default;

  SpectrumAnnotator::~SpectrumAnnotator() = default;

  void SpectrumAnnotator::annotateMatches(PeakSpectrum& spec, const PeptideHit& ph, const TheoreticalSpectrumGenerator& tg, const SpectrumAlignment& sa) const
  {
    PeakSpectrum theoretical_spec;
    vector<pair<Size, Size>> al;
    alignToTheoretical(spec, ph, tg, sa, theoretical_spec, al);

    PeakSpectrum::FloatDataArray error_annotations;
    error_annotations.setName("IonMatchError");
    error_annotations.resize(spec.size());

    PeakSpectrum::StringDataArray type_annotations;
    type_annotations.setName("IonNames");
    type_annotations.resize(spec.size());

    PeakSpectrum::IntegerDataArray charge_annotations;
    charge_annotations.setName("Charges");
    charge_annotations.resize(spec.size());

    const PeakSpectrum::StringDataArray* ion_names = findDataArray(theoretical_spec.getStringDataArrays(), "IonNames");
    const PeakSpectrum::IntegerDataArray* ion_charges = findDataArray(theoretical_spec.getIntegerDataArrays(), "Charges");

    for (const auto& [theo_idx, spec_idx] : al)
    {
      error_annotations[spec_idx] = std::fabs(spec[spec_idx].getMZ() - theoretical_spec[theo_idx].getMZ());
      if (ion_names != nullptr && theo_idx < ion_names->size())
      {
        type_annotations[spec_idx] = (*ion_names)[theo_idx];
      }
      if (ion_charges != nullptr && theo_idx < ion_charges->size())
      {
        charge_annotations[spec_idx] = (*ion_charges)[theo_idx];
      }
    }

    const Param& sap = sa.getParameters();

    spec.setMetaValue("fragment_mass_tolerance", sap.getValue("tolerance"));
    spec.setMetaValue("fragment_mass_tolerance_ppm", sap.getValue("is_relative_tolerance").toBool());
    spec.setFloatDataArrays(PeakSpectrum::FloatDataArrays(1, std::move(error_annotations)));
    spec.setStringDataArrays(PeakSpectrum::StringDataArrays(1, std::move(type_annotations)));
    spec.setIntegerDataArrays(PeakSpectrum::IntegerDataArrays(1, std::move(charge_annotations)));
  }

  void SpectrumAnnotator::addIonMatchStatistics(PeptideIdentification& pi, MSSpectrum& spec, const TheoreticalSpectrumGenerator& tg, const SpectrumAlignment& sa) const
  {
    if (spec.empty()) return;

    const double tolerance = sa.getParameters().getValue("tolerance");
    static const vector<std::string> allowed_types = {"y", "b", "a", "c", "x", "z"};

    for (PeptideHit& ph : pi.getHits())
    {
      annotateMatches(spec, ph, tg, sa);

      spec.sortByIntensity();

      StringList ions;
      double sum_intensity = 0;
      double match_intensity = 0;
      vector<double> fragmenterrors;  // sorted by ascending intensity via spec.sortByIntensity for topN statistics
      fragmenterrors.reserve(spec.size());

      double nint = 0;
      double cint = 0;

      map<std::string, vector<bool>> ion_series;
      const Size series_len = ph.getSequence().size() > 1 ? ph.getSequence().size() - 1 : 0;
      for (const std::string& type : allowed_types)
      {
        ion_series.emplace(type, vector<bool>(series_len, false));
      }

      // annotateMatches() always adds these arrays (and sortByIntensity() keeps them in sync with the peaks)
      const auto& type_annotations = *getDataArrayByName(spec.getStringDataArrays(), "IonNames");
      const auto& error_annotations = *getDataArrayByName(spec.getFloatDataArrays(), "IonMatchError");

      for (size_t i = 0; i < spec.size(); ++i)
      {
        sum_intensity += spec[i].getIntensity();
        const std::string& ion_name = type_annotations.at(i);
        if (ion_name.empty()) continue;

        fragmenterrors.push_back(error_annotations.at(i));
        match_intensity += spec[i].getIntensity();

        if (terminal_series_match_ratio_)
        {
          if (boost::regex_match(ion_name, RegularExpressionAccess::get(nt_regex_)))
          {
            nint += spec[i].getIntensity();
          }
          else if (boost::regex_match(ion_name, RegularExpressionAccess::get(ct_regex_)))
          {
            cint += spec[i].getIntensity();
          }
        }

        if (max_series_)  // without loss max series is sometimes pretty crummy
        {
          const std::string ion_type = StringUtils::prefix(ion_name, 1);
          boost::cmatch what;
          auto series = ion_series.find(ion_type);
          if (boost::regex_match(ion_name.c_str(), what, RegularExpressionAccess::get(seriesposition_regex_)) &&
                  series != ion_series.end())
          {
            // what[1] contains the series position
            const int position = std::atoi(what[1].first);
            if (position < 1 || Size(position) > series->second.size())
            {
              std::string ion_sub = StringUtils::substr(ion_name, 1);
              StringUtils::remove(ion_sub, '+');
              OPENMS_LOG_WARN << "Note: Ions of " << ion_type << StringUtils::toInt32(ion_sub)
                       << " will be ignored for max_series " << ph.getSequence().toString() << endl;
              continue;
            }
            series->second[position - 1] = true;
          }
        }
        ions.push_back(ion_name);
      }
      if (basic_statistics_)
      {
        ph.setMetaValue("matched_ions", ListUtils::concatenate(ions, ","));
        ph.setMetaValue("matched_intensity", match_intensity);
        ph.setMetaValue("matched_ion_number", ions.size());
        ph.setMetaValue("peak_number", spec.size());
        ph.setMetaValue("sum_intensity", sum_intensity);
      }
      if (terminal_series_match_ratio_)
      {
        ph.setMetaValue("NTermIonCurrentRatio", match_intensity > 0.0 ? nint / match_intensity : 0.0);
        ph.setMetaValue("CTermIonCurrentRatio", match_intensity > 0.0 ? cint / match_intensity : 0.0);
      }
      if (topNmatch_fragmenterrors_)
      {
        if (fragmenterrors.empty())
        {
          ph.setMetaValue("median_fragment_error", 0);
          ph.setMetaValue("IQR_fragment_error", 0);
          ph.setMetaValue("topN_meanfragmenterror", 0);
          ph.setMetaValue("topN_MSEfragmenterror", 0);
          ph.setMetaValue("topN_stddevfragmenterror", 0);
        }
        else
        {
          // fragmenterrors is in ascending intensity order: the topN are at its back (padded with zeros if there are fewer)
          vector<double> topn_fe(fragmenterrors.rbegin(), fragmenterrors.rend());
          topn_fe.resize(topNmatch_fragmenterrors_);

          vector<double>& fe = fragmenterrors;  // not needed in intensity order any more
          sort(fe.begin(), fe.end());
          const std::size_t mid = fe.size() / 2;
          const std::size_t lq = fe.size() / 4;
          const std::size_t uq = lq + mid;
          ph.setMetaValue("median_fragment_error", fe.size() % 2 != 0 ? fe[mid] : (fe[mid] + fe[mid - 1]) / 2.0);
          ph.setMetaValue("IQR_fragment_error", fe[uq] - fe[lq]);

          const double mean = Math::mean(topn_fe.begin(), topn_fe.end());
          const double stdev = Math::sd(topn_fe.begin(), topn_fe.end(), mean);
          const double sq_sum = inner_product(topn_fe.begin(), topn_fe.end(), topn_fe.begin(), 0.0);

          ph.setMetaValue("topN_meanfragmenterror", mean);
          ph.setMetaValue("topN_MSEfragmenterror", sq_sum / topn_fe.size());
          ph.setMetaValue("topN_stddevfragmenterror", stdev);
        }
      }
      if (max_series_)
      {
        std::string max_series;
        int max_stretch = 0;
        for (const auto& [type, matched] : ion_series)
        {
          const int stretch = static_cast<int>(computeLongestIonSeries(matched));
          if (stretch > max_stretch)
          {
            max_stretch = stretch;
            max_series = type;
          }
        }
        ph.setMetaValue("max_series_type", max_series);
        ph.setMetaValue("max_series_size", max_stretch);
      }
      //TODO parent peak intensity complement pairs number
      if (SN_statistics_)
      {
        float sn_by_matched_intensity = 0;
        const double unmatched_intensity = sum_intensity - match_intensity;
        if (!ions.empty() && spec.size() > ions.size() && unmatched_intensity > 0.0)
        {
          const double mean_matched = match_intensity / static_cast<double>(ions.size());
          const double mean_unmatched = unmatched_intensity / static_cast<double>(spec.size() - ions.size());
          sn_by_matched_intensity = static_cast<float>(mean_matched / mean_unmatched);
        }
        ph.setMetaValue("sn_by_matched_intensity", sn_by_matched_intensity);

        float median = 0;
        // spec is already in sorted order of intensity
        if (spec.size() % 2 == 0)
          median = (spec[spec.size() / 2 - 1].getIntensity() + spec[spec.size() / 2].getIntensity()) / 2;
        else
          median = spec[spec.size() / 2].getIntensity();
        float sign_int= 0;
        float nois_int = 0;
        size_t sign_count= 0;
        size_t nois_count = 0;
        for (const auto& peak : spec)
        {
          if (peak.getIntensity() <= median)
          {
            ++nois_count;
            nois_int += peak.getIntensity();
          }
          else
          {
            ++sign_count;
            sign_int += peak.getIntensity();
          }
        }
        float sn_by_median_intensity = 0;
        if (nois_count > 0 && sign_count > 0 && nois_int > 0)
        {
          sn_by_median_intensity = (sign_int / sign_count) / (nois_int / nois_count);
        }
        ph.setMetaValue("sn_by_median_intensity", sn_by_median_intensity);
      }
      //TODO charge related features might be worth looking at in the future
      if (precursor_statistics_)
      {
        const auto& precursors = spec.getPrecursors();
        if (!precursors.empty()) { spec.sortByPosition(); }
        //TODO what about precursor_H2O_loss and precursor_NH3_loss
        const bool precursor = any_of(precursors.begin(), precursors.end(),
                                      [&](const Precursor& p) { return spec.findNearest(p.getMZ(), tolerance, tolerance) > -1; });
        ph.setMetaValue("precursor_in_ms2", precursor);
      }
      //TODO add "FragmentArray"s

      pi.setMetaValue("fragment_match_tolerance", tolerance);
    }
  }

  void SpectrumAnnotator::addPeakAnnotationsToPeptideHit(PeptideHit& ph, const PeakSpectrum& spec, const TheoreticalSpectrumGenerator& tg, const SpectrumAlignment& sa, bool include_unmatched_peaks) const
  {
    PeakSpectrum theoretical_spec;
    vector<pair<Size, Size>> al;
    PeakSpectrum spec_copy = spec;
    alignToTheoretical(spec_copy, ph, tg, sa, theoretical_spec, al);

    // Get the ion name and charge data arrays from the theoretical spectrum
    const PeakSpectrum::StringDataArray* ion_names = findDataArray(theoretical_spec.getStringDataArrays(), "IonNames");
    const PeakSpectrum::IntegerDataArray* ion_charges = findDataArray(theoretical_spec.getIntegerDataArrays(), "Charges");

    // annotation of spectrum peak spec_idx; unmatched peaks (theo_idx == npos) keep the empty annotation and charge 0
    constexpr Size npos = std::numeric_limits<Size>::max();
    auto makeAnnotation = [&](Size spec_idx, Size theo_idx)
    {
      PeptideHit::PeakAnnotation pa;
      pa.mz = spec_copy[spec_idx].getMZ();
      pa.intensity = spec_copy[spec_idx].getIntensity();
      if (ion_names != nullptr && theo_idx < ion_names->size())
      {
        pa.annotation = (*ion_names)[theo_idx];
      }
      if (ion_charges != nullptr && theo_idx < ion_charges->size())
      {
        pa.charge = (*ion_charges)[theo_idx];
      }
      return pa;
    };

    std::vector<PeptideHit::PeakAnnotation> peak_annotations;
    if (include_unmatched_peaks)
    {
      // all spectrum peaks; if a peak is aligned more than once, the last match wins
      std::vector<Size> spec_idx_to_theo_idx(spec_copy.size(), npos);
      for (const auto& [theo_idx, spec_idx] : al)
      {
        spec_idx_to_theo_idx[spec_idx] = theo_idx;
      }
      peak_annotations.reserve(spec_copy.size());
      for (Size i = 0; i < spec_copy.size(); ++i)
      {
        peak_annotations.push_back(makeAnnotation(i, spec_idx_to_theo_idx[i]));
      }
    }
    else
    {
      // only matched peaks (original behavior)
      peak_annotations.reserve(al.size());
      for (const auto& [theo_idx, spec_idx] : al)
      {
        peak_annotations.push_back(makeAnnotation(spec_idx, theo_idx));
      }
    }

    ph.setPeakAnnotations(std::move(peak_annotations));
  }

  void SpectrumAnnotator::updateMembers_()
  {
    basic_statistics_ = param_.getValue("basic_statistics").toBool();
    list_of_ions_matched_ = param_.getValue("list_of_ions_matched").toBool();
    max_series_ = param_.getValue("max_series").toBool();
    SN_statistics_ = param_.getValue("S/N_statistics").toBool();
    precursor_statistics_ = param_.getValue("precursor_statistics").toBool();
    topNmatch_fragmenterrors_ = (unsigned)param_.getValue("topNmatch_fragmenterrors");
    fragmenterror_statistics_ = param_.getValue("fragmenterror_statistics").toBool();
    terminal_series_match_ratio_ = param_.getValue("terminal_series_match_ratio").toBool();
  }

}
