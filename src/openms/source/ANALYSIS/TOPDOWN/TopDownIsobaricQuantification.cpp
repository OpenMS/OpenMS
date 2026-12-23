// Copyright (c) 2002-2025, The OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Kyowon Jeong $
// $Authors: Kyowon Jeong$
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricSpectrumQuantifier.h>
#include <OpenMS/ANALYSIS/TOPDOWN/TopDownIsobaricQuantification.h>
#include <OpenMS/ANALYSIS/TOPDOWN/TopDownHelperClasses.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/RangeUtils.h>
#include <OpenMS/METADATA/SpectrumLookup.h>
#include <cmath>

namespace OpenMS
{
TopDownIsobaricQuantification::TopDownIsobaricQuantification() : DefaultParamHandler("TopDownIsobaricQuantification")
  {
    setDefaultParams_();
  }

  TopDownIsobaricQuantification::TopDownIsobaricQuantification(const TopDownIsobaricQuantification& other) : DefaultParamHandler(other)
  {
  }

  TopDownIsobaricQuantification& TopDownIsobaricQuantification::operator=(const TopDownIsobaricQuantification& rhs)
  {
    if (this == &rhs)
      return *this;

    DefaultParamHandler::operator=(rhs);
    return *this;
  }

  void TopDownIsobaricQuantification::setDefaultParams_()
  {
    defaults_.setValue("type", "none", "Specifies the isobaric quantification method used in the experiment.");
    using MT = IsobaricQuantitationMethod::MethodType;
    std::vector<std::string> valid_types{"none"};
    for (int i = static_cast<int>(MT::UNKNOWN) + 1; i < static_cast<int>(MT::SIZE_OF_METHODTYPE); ++i)
    {
      valid_types.emplace_back(IsobaricQuantitationMethod::methodTypeName(static_cast<MT>(i)));
    }
    defaults_.setValidStrings("type", valid_types);
    defaults_.setValue("isotope_correction", "true",
                       "Enable isotope correction (highly recommended).");
    defaults_.setValidStrings("isotope_correction", {"true", "false"});
    defaults_.setValue("correction_matrix", std::vector<std::string>(),
                       "The reporter ion isotope impurities of the reagent lot, used by isotope_correction: one entry per channel, in the order of "
                       "the channels, in percent as on the product sheet of the lot. The values of an entry depend on 'type': "
                       "itraq4plex, itraq8plex, tmt6plex, tmt10plex and tmt11plex take 4, <-2Da>/<-1Da>/<+1Da>/<+2Da> (e.g. 0.0/0.0/8.6/0.3); "
                       "tmt16plex and tmt18plex take 8, <-2C13>/<-N15-C13>/<-C13>/<-N15>/<+N15>/<+C13>/<+N15+C13>/<+2C13>; "
                       "tmt32plex and tmt35plex take 14 for every one of their 32 or 35 channels, "
                       "<-C13-H2>/<-2C13>/<-N15-H2>/<-C13-N15>/<-H2>/<-C13>/<-N15>/<+N15>/<+C13>/<+H2>/<+N15+C13>/<+N15+H2>/<+2C13>/<+C13+H2> "
                       "(the built-in matrix of these two is kept as two lists of other lengths and cannot be passed as it is). "
                       "NA stands for an impurity that a channel does not have. "
                       "Empty (default): the matrix built into the method of 'type' is used (tmt6plex: TMTsixplex lot ZE386964). "
                       "Given: it replaces the built-in matrix. With another number of entries, or of values in an entry, the tool stops with "
                       "an error before any quantification. "
                       "A reagent that shares the reporter masses of a method but not its impurities (e.g. iodoTMTsixplex with tmt6plex) needs "
                       "the values of its own lot here, or isotope_correction false.");
    defaults_.setValue("reporter_mz_tol", 2e-3, "Specifies the m/z tolerance (in Th) for reporter ion detection.");
    defaults_.setValue("only_fully_quantified", "false", "Restricts analysis to spectra that are fully quantified, meaning all channels have non-zero intensity reporter ions.");
    defaults_.setValidStrings("only_fully_quantified", {"true", "false"});
    defaultsToParam_();
  }

  void TopDownIsobaricQuantification::updateMembers_()
  {
    only_fully_quantified_ = param_.getValue("only_fully_quantified").toString() == "true";
  }

  void TopDownIsobaricQuantification::quantify(const MSExperiment& exp, std::vector<DeconvolvedSpectrum>& deconvolved_spectra, const std::vector<TopDownHelperClasses::MassFeature>& mass_features)
  {
    // set the parameters for this method
    std::string type = getParameters().getValue("type").toString();

    if (type == "none")
    {
      return;
    }

    auto quant_method = IsobaricQuantitationMethod::create(IsobaricQuantitationMethod::methodTypeFromName(type));
    if (!quant_method) // unrecognized method name -> nothing to quantify
    {
      return;
    }

    // the impurities of the user's reagent lot instead of the built-in ones
    const StringList correction_matrix = ListUtils::toStringList<std::string>(getParameters().getValue("correction_matrix"));
    if (! correction_matrix.empty())
    {
      if (correction_matrix.size() != quant_method->getNumberOfChannels())
      {
        throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                          "correction_matrix has " + std::to_string(correction_matrix.size()) + " entries, but the method '" + type + "' has "
                                            + std::to_string(quant_method->getNumberOfChannels()) + " channels (one entry per channel is needed).");
      }
      Param method_param = quant_method->getParameters();
      method_param.setValue("correction_matrix", correction_matrix);
      quant_method->setParameters(method_param);
      quant_method->getIsotopeCorrectionMatrix(); // stops here on a malformed entry
    }

    IsobaricSpectrumQuantifier quantifier(*quant_method);
    Param quant_param = quantifier.getParameters();
    quant_param.setValue("reporter_mass_shift", getParameters().getValue("reporter_mz_tol"));
    quant_param.setValue("isotope_correction", getParameters().getValue("isotope_correction"));
    quant_param.setValue("calculate_ms3_purity", "false"); // only the reporter intensities are used here
    quantifier.setParameters(quant_param);

    // the scan number of a spectrum: from its native ID, else its index + 1
    const std::string native_id_type = exp.getSourceFiles().empty() ? "" : exp.getSourceFiles()[0].getNativeIDTypeAccession();
    auto scanNumber = [&exp, &native_id_type](Size index)
    {
      int scan_number = native_id_type.empty() ? -1 : SpectrumLookup::extractScanNumber(exp[index].getNativeID(), native_id_type);
      return scan_number < 0 ? static_cast<int>(index) + 1 : scan_number;
    };

    // quantify the MS2 spectra from their non-empty HCD spectra with reporter ions: the MS2 spectrum itself, or in
    // SPS-MS3 data each of its MS3 spectra (an MS3 spectrum of another activation method is skipped, not the MS2
    // spectrum; of several, the last one with reporter ions counts)
    const bool has_ms3 = IsobaricSpectrumQuantifier::hasMS3(exp);
    HasActivationMethod<MSSpectrum> is_hcd({Precursor::NamesOfActivationMethod[static_cast<size_t>(Precursor::ActivationMethod::HCID)],
                                            Precursor::NamesOfActivationMethod[static_cast<size_t>(Precursor::ActivationMethod::HCD)]});
    std::vector<std::pair<Size, Size>> spectrum_pairs; // (MS2 spectrum, quantification spectrum)
    for (Size i = 0; i < exp.size(); ++i)
    {
      if (exp[i].getMSLevel() != (has_ms3 ? 3u : 2u) || exp[i].empty() || !is_hcd(exp[i])) continue;
      const int ms2_index = has_ms3 ? exp.getPrecursorSpectrum(static_cast<int>(i)) : static_cast<int>(i);
      if (ms2_index < 0 || exp[ms2_index].getMSLevel() != 2) continue;
      spectrum_pairs.emplace_back(static_cast<Size>(ms2_index), i);
    }
    std::map<int, std::vector<double>> ms2_ints; // from ms2 scan to intensities
    for (const IsobaricSpectrumQuantifier::Result& result : quantifier.quantifyPairs(exp, spectrum_pairs))
    {
      if (result.status != IsobaricSpectrumQuantifier::Status::QUANTIFIED) continue;
      if (*std::max_element(result.intensities.begin(), result.intensities.end()) <= 0) continue;
      ms2_ints[scanNumber(result.id_index)] = result.intensities;
    }

    std::map<double, int> rt_scan_map;
    std::map<int, std::set<PeakGroup>> scan_precursors_map; // MS1 scan to precursor peak groups
    std::vector<std::vector<PeakGroup>> precursor_clusters; // clusters of the precursor peak groups
    std::vector<std::vector<std::vector<double>>> intensity_clusters;
    std::vector<std::vector<double>> merged_intensity_clusters;
    std::map<PeakGroup, int> precursor_cluster_index; // precursor to cluster index

    std::map<int, std::vector<int>> precursor_scan_ms2_scans; // from precursor scan to ms2 scans
    std::map<int, int> ms2_scan_precursor_scan;               // from ms2 scan to precursor scan
    std::map<int, double> ms2_scan_precursor_mz;              // from ms2 scan to precursor mz

    int pre_scan = 0;
    for (auto it = exp.begin(); it != exp.end(); ++it)
    {
      const int scan_number = scanNumber(std::distance(exp.begin(), it));
      rt_scan_map[it->getRT()] = scan_number;

      if (it->getMSLevel() == 1)
      {
        pre_scan = scan_number;
        precursor_scan_ms2_scans[pre_scan] = std::vector<int>();
      }
      else
      {
        precursor_scan_ms2_scans[pre_scan].push_back(scan_number);
        ms2_scan_precursor_scan[scan_number] = pre_scan;
        if (! it->getPrecursors().empty()) ms2_scan_precursor_mz[scan_number] = it->getPrecursors()[0].getMZ(); // an MSn without precursor: none
      }
    }

    for (auto& dspec : deconvolved_spectra)
    {
      if (dspec.getOriginalSpectrum().getMSLevel() == 1)
      {
        continue;
      }
      auto& precursor = dspec.getPrecursorPeakGroup();
      if (precursor.empty())
        continue;
      scan_precursors_map[precursor.getScanNumber()].insert(precursor);
    }

    // the spectrum of the retention time nearest to rt (end() if there is none): lower_bound alone was dereferenced past the last spectrum
    const auto nearest_rt = [&rt_scan_map](double rt) {
      auto it = rt_scan_map.lower_bound(rt);
      if (it == rt_scan_map.begin()) return it;
      auto prev = std::prev(it);
      if (it == rt_scan_map.end() || std::abs(prev->first - rt) < std::abs(it->first - rt)) return prev;
      return it;
    };

    for (auto& mf : mass_features)
    {
      auto& mass_trace = mf.mt;

      std::vector<PeakGroup> cluster;
      cluster.reserve(mass_trace.getSize());

      // each peak = a precursor peak group
      for (auto& p : mass_trace)
      {
        const auto trt_it = nearest_rt(p.getRT());
        if (trt_it == rt_scan_map.end() || std::abs(trt_it->first - p.getRT()) > .01)
          continue;
        int scan = trt_it->second;
        if (!scan_precursors_map.contains(scan))
          continue;
        for (auto& pg : scan_precursors_map[scan])
        {
          if (std::abs(pg.getMonoMass() - p.getMZ()) > .01)
            continue;
          cluster.push_back(pg);
        }
      }

      if (!cluster.empty())
      {
        precursor_clusters.push_back(cluster);
      }

      for (auto& pg : cluster)
      {
        precursor_cluster_index[pg] = (int)precursor_clusters.size() - 1;
      }
    }

    for (auto& dspec : deconvolved_spectra)
    {
      if (dspec.getOriginalSpectrum().getMSLevel() == 1)
      {
        continue;
      }
      auto& precursor = dspec.getPrecursorPeakGroup();
      if (precursor.empty() || precursor_cluster_index.contains(precursor))
        continue;
      precursor_clusters.push_back(std::vector<PeakGroup> {precursor});
      precursor_cluster_index[precursor] = (int)precursor_clusters.size() - 1;
    }

    intensity_clusters.resize(precursor_clusters.size());
    merged_intensity_clusters.resize(precursor_clusters.size());

    for (auto& dspec : deconvolved_spectra)
    {
      if (dspec.getOriginalSpectrum().getMSLevel() == 1)
      {
        continue;
      }

      int scan = dspec.getScanNumber();
      double pre_mz = ms2_scan_precursor_mz[scan];
      std::vector<double> intensities (0);
      for (int ms2_scan : precursor_scan_ms2_scans[ms2_scan_precursor_scan[scan]])
      {
        if (!ms2_ints.contains(ms2_scan) || ms2_ints[ms2_scan].empty())
          continue;
        if (!ms2_scan_precursor_mz.contains(ms2_scan) || std::abs(ms2_scan_precursor_mz[ms2_scan] - pre_mz) > .01)
          continue;
        if (intensities.empty())
        {
          intensities = ms2_ints[ms2_scan];
        }
        else
        {
          for (Size j = 0; j < intensities.size(); j++)
            intensities[j] += ms2_ints[ms2_scan][j];
        }
      }

      if (intensities.empty()) continue;

      int cluster_index = dspec.getPrecursorPeakGroup().empty()? -1 : precursor_cluster_index[dspec.getPrecursorPeakGroup()];
      double min_intensity = only_fully_quantified_? *std::min_element(intensities.begin(), intensities.end()) : *std::max_element(intensities.begin(), intensities.end());
      if (min_intensity > 0) // at least one channel quantified
      {
        if (cluster_index >= 0) intensity_clusters[cluster_index].push_back(intensities);
        FLASHHelperClasses::IsobaricQuantities iq;
        iq.scan = scan;
        iq.quantities = intensities;
        iq.merged_quantities = intensities;
        dspec.setQuantities(iq);
      }
    }

    for (Size i = 0; i < intensity_clusters.size(); i++)
    {
      const auto& intensities = intensity_clusters[i];
      if (intensities.empty())
        continue;
      merged_intensity_clusters[i] = intensities[0];
      for (Size j = 1; j < intensities.size(); j++)
      {
        for (Size k = 0; k < merged_intensity_clusters[i].size(); k++)
        {
          merged_intensity_clusters[i][k] += intensities[j][k];
        }
      }
    }

    for (auto& dspec : deconvolved_spectra)
    {
      if (dspec.getOriginalSpectrum().getMSLevel() == 1 || dspec.getPrecursorPeakGroup().empty())
        continue;
      int cluster_index = precursor_cluster_index[dspec.getPrecursorPeakGroup()];
      if (merged_intensity_clusters[cluster_index].empty())
        continue;

      if (dspec.getQuantities().empty())
        continue;
      auto intensities = merged_intensity_clusters[cluster_index];
      if (intensities.empty()) continue;
      double min_intensity = only_fully_quantified_? *std::min_element(intensities.begin(), intensities.end()) : *std::max_element(intensities.begin(), intensities.end());
      if (min_intensity > 0) // all channel quantified
      {
        FLASHHelperClasses::IsobaricQuantities iq = dspec.getQuantities();
        iq.merged_quantities = intensities;
        dspec.setQuantities(iq);
      }
    }
  }
} // namespace OpenMS