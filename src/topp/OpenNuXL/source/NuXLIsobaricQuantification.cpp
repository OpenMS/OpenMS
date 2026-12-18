// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#include "NuXLIsobaricQuantification.h"

#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricSpectrumQuantifier.h>
#include <OpenMS/ANALYSIS/QUANTITATION/TMTSixPlexQuantitationMethod.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/PeptideIdentification.h>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <memory>
#include <unordered_map>
#include <utility>

namespace OpenMS
{
  namespace
  {
    std::unique_ptr<IsobaricQuantitationMethod> createMethod(const std::string& type)
    {
      const auto mt = IsobaricQuantitationMethod::methodTypeFromName(type);
      if (mt == IsobaricQuantitationMethod::MethodType::UNKNOWN)
      {
        throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "Unknown isobaric quantitation method '" + type + "'.");
      }
      return IsobaricQuantitationMethod::create(mt);
    }

    /*
      TMT 6-plex with its reporter ions resolved from their 13C partners. The kit's reporter ions are 126, 127N, 128C,
      129N, 130C and 131: one 13C more or less (the -1 and +1 columns of a row '<-2>/<-1>/<+1>/<+2>') moves the ions of
      a label to the partner mass of the next channel, which is not measured (126 + 13C is 127C at 127.1311, 6.3 mTh
      from 127N). Those impurities still take their share from the label's own channel (the diagonal, as parsed: the
      self-contribution is reduced by every impurity), but add to no other channel. The method's matrix sends them to
      the next channels, as with reporter ions of nominal mass (not resolved); two 13C (-2, +2) land on a measured
      channel either way (126 + 2 13C is 128C).
    */
    class ResolvedTMTSixPlexQuantitationMethod : public TMTSixPlexQuantitationMethod
    {
    public:
      Matrix<double> getIsotopeCorrectionMatrix() const override
      {
        Matrix<double> m = TMTSixPlexQuantitationMethod::getIsotopeCorrectionMatrix();
        const IsobaricChannelList& channels = getChannelInformation();
        for (Size label = 0; label < channels.size(); ++label)
        {
          for (const Size column : {Size(1), Size(2)}) // -1 and +1
          {
            const Int target = channels[label].affected_channels[column];
            if (target >= 0) m(target, label) = 0.0;
          }
        }
        return m;
      }
    };

    // the method of @p settings, with its correction matrix if one is given (parsed here: a malformed one fails before
    // any spectrum is read, also without isotope correction)
    std::unique_ptr<IsobaricQuantitationMethod> createMethod(const NuXLIsobaricQuantification::Settings& settings)
    {
      std::unique_ptr<IsobaricQuantitationMethod> method;
      if (settings.resolved_reporters)
      {
        if (settings.type != "tmt6plex")
        {
          throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
            "Resolved reporter ions apply to TMT 6-plex only, not to '" + settings.type + "'.");
        }
        method = std::make_unique<ResolvedTMTSixPlexQuantitationMethod>();
      }
      else
      {
        method = createMethod(settings.type);
      }
      if (!settings.correction_matrix.empty())
      {
        Param p = method->getParameters();
        p.setValue("correction_matrix", settings.correction_matrix);
        method->setParameters(p);
        method->getIsotopeCorrectionMatrix(); // throws for a malformed matrix
      }
      return method;
    }
  }

  StringList NuXLIsobaricQuantification::types()
  {
    using MT = IsobaricQuantitationMethod::MethodType;
    StringList t{"none"};
    for (int i = static_cast<int>(MT::UNKNOWN) + 1; i < static_cast<int>(MT::SIZE_OF_METHODTYPE); ++i)
    {
      t.emplace_back(IsobaricQuantitationMethod::methodTypeName(static_cast<MT>(i)));
    }
    return t;
  }

  std::vector<std::string> NuXLIsobaricQuantification::channelNames(const std::string& type)
  {
    if (type == "none") return {};
    const auto method = createMethod(type); // owns the channel information iterated over
    std::vector<std::string> names;
    for (const auto& c : method->getChannelInformation())
    {
      names.push_back(c.name);
    }
    return names;
  }

  StringList NuXLIsobaricQuantification::defaultCorrectionMatrix(const std::string& type)
  {
    if (type == "none") return {};
    const auto method = createMethod(type);
    return ListUtils::toStringList<std::string>(method->getParameters().getValue("correction_matrix"));
  }

  void NuXLIsobaricQuantification::checkSettings(const Settings& settings)
  {
    if (settings.type == "none") return;
    createMethod(settings);
  }

  StringList NuXLIsobaricQuantification::metaValueNames(const std::string& type)
  {
    StringList names;
    const std::vector<std::string> channels = channelNames(type);
    if (channels.empty()) return names;
    for (const std::string& c : channels)
    {
      names.push_back(INTENSITY_PREFIX + c);
    }
    names.push_back(PURITY);
    names.push_back(QUANT_SPECTRUM);
    // after the isobaric columns that were there before the S/N, so that those keep their place in the TSV report (the
    // columns that follow the isobaric ones, e.g. those of the label-free quantification, move by the number of channels)
    for (const std::string& c : channels)
    {
      names.push_back(SN_PREFIX + c);
    }
    return names;
  }

  NuXLIsobaricQuantification::Quantifications NuXLIsobaricQuantification::quantify(const MSExperiment& exp, const Settings& settings)
  {
    const auto method = createMethod(settings);
    IsobaricSpectrumQuantifier quantifier(*method);
    Param p = quantifier.getParameters();
    p.setValue("isotope_correction", settings.isotope_correction ? "true" : "false");
    p.setValue("reporter_mass_shift", settings.reporter_mass_shift);
    p.setValue("min_reporter_intensity", settings.min_reporter_intensity);
    p.setValue("calculate_id_purity", "true"); // for SPS-MS3: the purity of the MS2 spectrum, as IsobaricAnalyzer reports it
    p.setValue("sn_subtract_baseline", settings.sn_subtract_baseline ? "true" : "false");
    quantifier.setParameters(p);

    IsobaricSpectrumQuantifier::Summary summary;
    const std::vector<IsobaricSpectrumQuantifier::Result> results = quantifier.quantifyAll(exp, &summary);

    Quantifications quantifications;
    quantifications.reserve(results.size());
    for (const auto& r : results)
    {
      if (r.status != IsobaricSpectrumQuantifier::Status::QUANTIFIED) continue;
      SpectrumQuantification q;
      q.intensities = r.intensities;
      q.purity = summary.has_ms3 ? r.id_purity : r.quant_purity;
      if (summary.has_ms3) q.quant_spectrum = exp[r.quant_index].getNativeID();
      q.sn = r.sn; // empty without noise data
      quantifications.emplace(exp[r.id_index].getNativeID(), std::move(q));
    }

    OPENMS_LOG_INFO << "Isobaric quantification (" << IsobaricQuantitationMethod::methodDisplayName(method->getMethodType())
                    << (summary.has_ms3 ? ", reporter ions from the MS3 spectra" : ", reporter ions from the MS2 spectra")
                    << (!settings.isotope_correction ? ", no isotope correction"
                        : settings.correction_matrix.empty() ? ", isotope correction with the method's default matrix"
                                                             : ", isotope correction with the given matrix")
                    << (settings.isotope_correction && settings.resolved_reporters
                          ? ", reporter ions resolved (the -1/+1 impurities on no measured channel)" : "")
                    << "): " << summary.quantified << " of " << results.size() << " MS2 spectra quantified";
    if (summary.no_ms3 > 0) OPENMS_LOG_INFO << ", " << summary.no_ms3 << " without MS3 spectrum";
    if (summary.scan_window_incomplete > 0) OPENMS_LOG_INFO << ", " << summary.scan_window_incomplete << " with a scan window that misses reporter ions";
    OPENMS_LOG_INFO << "." << std::endl;
    if (summary.quantified > 0)
    {
      // why spectra have no S/N, e.g. "3 without usable noise arrays, 2 with a reporter ion outside the sampled noise"
      std::string sn_missing_reasons;
      for (const auto& [count, reason] : std::vector<std::pair<Size, std::string>>{
             {summary.sn_no_noise_data, "without usable noise arrays"},
             {summary.sn_outside_noise_grid, "with a reporter ion outside the m/z range of the sampled noise"},
             {summary.sn_nonpositive_noise, "with a noise of zero at a reporter ion"},
             {summary.sn_no_baseline, "without a baseline array (see 'isobaric:sn_subtract_baseline')"}})
      {
        if (count == 0) continue;
        sn_missing_reasons += (sn_missing_reasons.empty() ? "" : ", ") + std::to_string(count) + " " + reason;
      }
      OPENMS_LOG_INFO << "Reporter ion signal-to-noise ratios: " << summary.with_sn << " of " << summary.quantified << " quantified spectra";
      if (!sn_missing_reasons.empty()) OPENMS_LOG_INFO << " (no S/N: " << sn_missing_reasons << ")";
      OPENMS_LOG_INFO << "." << std::endl;
      if (summary.with_sn == 0 && summary.sn_no_noise_data == summary.quantified)
      {
        OPENMS_LOG_INFO << "The spectra carry no noise sampled by the instrument. For the S/N of Thermo Orbitrap data, pass the .raw file"
                           " or an mzML converted with noise arrays (ThermoRawFileParser '-N', FileConverter '-RawToMzML:include_noise')."
                        << std::endl;
      }
    }
    quantifier.printStats(summary);
    return quantifications;
  }

  Size NuXLIsobaricQuantification::annotate(PeptideIdentificationList& peptide_ids, const Quantifications& quantifications,
                                            const std::vector<std::string>& channel_names)
  {
    Size annotated = 0;
    for (PeptideIdentification& pi : peptide_ids)
    {
      if (!pi.metaValueExists("spectrum_reference")) continue;
      const auto it = quantifications.find(pi.getMetaValue("spectrum_reference").toString());
      if (it == quantifications.end()) continue;
      const SpectrumQuantification& q = it->second;
      if (q.intensities.size() != channel_names.size())
      {
        throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "The quantification has " + std::to_string(q.intensities.size()) + " channels, the method " + std::to_string(channel_names.size()) + ".");
      }
      if (!q.sn.empty() && q.sn.size() != channel_names.size())
      {
        throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "The quantification has signal-to-noise ratios of " + std::to_string(q.sn.size()) + " channels, the method " + std::to_string(channel_names.size()) + ".");
      }
      for (PeptideHit& ph : pi.getHits())
      {
        for (Size c = 0; c < channel_names.size(); ++c)
        {
          ph.setMetaValue(INTENSITY_PREFIX + channel_names[c], q.intensities[c]);
        }
        if (q.purity >= 0.0) ph.setMetaValue(PURITY, q.purity);
        if (!q.quant_spectrum.empty()) ph.setMetaValue(QUANT_SPECTRUM, q.quant_spectrum);
        for (Size c = 0; c < channel_names.size(); ++c)
        {
          if (q.sn.empty()) { ph.removeMetaValue(SN_PREFIX + channel_names[c]); } // none without noise data (not that of an earlier annotation)
          else { ph.setMetaValue(SN_PREFIX + channel_names[c], q.sn[c]); }
        }
      }
      ++annotated;
    }
    return annotated;
  }

  bool NuXLIsobaricQuantification::useOriginalPeaks(MSExperiment& searched, MSExperiment&& original)
  {
    if (original.size() != searched.size()) return false;
    // the original of each searched spectrum: by native ID, or, if the mzML writer renewed the native IDs (one of the
    // original had no '='), by the index in 'spectrum=<index>' (the position in the original file). Not by position:
    // the recalibrated file can be sorted by RT.
    const bool renewed = std::any_of(original.begin(), original.end(),
                                     [](const MSSpectrum& s) { return s.getNativeID().find('=') == std::string::npos; });
    std::unordered_map<std::string, Size> by_id;
    if (!renewed)
    {
      for (Size j = 0; j < original.size(); ++j) { by_id.emplace(original[j].getNativeID(), j); }
      if (by_id.size() != original.size()) return false; // duplicate native IDs: no unique pairing
    }
    std::vector<Size> original_of(searched.size());
    std::vector<bool> used(original.size(), false);
    for (Size i = 0; i < searched.size(); ++i)
    {
      const std::string& id = searched[i].getNativeID();
      Size j = original.size();
      if (!renewed)
      {
        const auto it = by_id.find(id);
        if (it != by_id.end()) j = it->second;
      }
      else if (id.rfind("spectrum=", 0) == 0)
      {
        const char* first = id.data() + 9;
        const char* last = id.data() + id.size();
        Size index = 0;
        const auto [end, error] = std::from_chars(first, last, index);
        if (error == std::errc() && end == last) j = index; // digits only, and no overflow
      }
      // the same spectrum (same MS level and retention time), and the original of no other searched spectrum
      if (j >= original.size() || used[j] || original[j].getMSLevel() != searched[i].getMSLevel()
          || std::fabs(original[j].getRT() - searched[i].getRT()) > 0.01)
      {
        return false;
      }
      used[j] = true;
      original_of[i] = j;
    }
    // the writer renews the native IDs, but not the precursor spectrum references (e.g. of an MS3 spectrum to its MS2
    // spectrum): those are translated to the searched IDs
    std::unordered_map<std::string, std::string> searched_id;
    for (Size i = 0; renewed && i < searched.size(); ++i)
    {
      searched_id.emplace(original[original_of[i]].getNativeID(), searched[i].getNativeID());
    }
    for (Size i = 0; i < searched.size(); ++i)
    {
      if (searched[i].getMSLevel() < 2) continue;
      MSSpectrum spectrum = std::move(original[original_of[i]]);
      spectrum.setNativeID(searched[i].getNativeID());
      spectrum.setPrecursors(searched[i].getPrecursors());
      for (Precursor& precursor : spectrum.getPrecursors())
      {
        if (!precursor.metaValueExists("spectrum_ref")) continue;
        const auto it = searched_id.find(precursor.getMetaValue("spectrum_ref").toString());
        if (it != searched_id.end()) { precursor.setMetaValue("spectrum_ref", it->second); }
      }
      searched[i] = std::move(spectrum);
    }
    return true;
  }

} // namespace OpenMS
