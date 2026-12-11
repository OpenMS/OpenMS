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
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/METADATA/PeptideIdentification.h>

#include <memory>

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

  StringList NuXLIsobaricQuantification::metaValueNames(const std::string& type)
  {
    StringList names;
    for (const std::string& c : channelNames(type))
    {
      names.push_back(INTENSITY_PREFIX + c);
    }
    if (!names.empty())
    {
      names.push_back(PURITY);
      names.push_back(QUANT_SPECTRUM);
    }
    return names;
  }

  NuXLIsobaricQuantification::Quantifications NuXLIsobaricQuantification::quantify(const MSExperiment& exp, const Settings& settings)
  {
    const auto method = createMethod(settings.type);
    IsobaricSpectrumQuantifier quantifier(*method);
    Param p = quantifier.getParameters();
    p.setValue("isotope_correction", settings.isotope_correction ? "true" : "false");
    p.setValue("reporter_mass_shift", settings.reporter_mass_shift);
    p.setValue("min_reporter_intensity", settings.min_reporter_intensity);
    p.setValue("calculate_id_purity", "true"); // for SPS-MS3: the purity of the MS2 spectrum, as IsobaricAnalyzer reports it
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
      quantifications.emplace(exp[r.id_index].getNativeID(), std::move(q));
    }

    OPENMS_LOG_INFO << "Isobaric quantification (" << IsobaricQuantitationMethod::methodDisplayName(method->getMethodType())
                    << (summary.has_ms3 ? ", reporter ions from the MS3 spectra" : ", reporter ions from the MS2 spectra")
                    << "): " << summary.quantified << " of " << results.size() << " MS2 spectra quantified";
    if (summary.no_ms3 > 0) OPENMS_LOG_INFO << ", " << summary.no_ms3 << " without MS3 spectrum";
    if (summary.scan_window_incomplete > 0) OPENMS_LOG_INFO << ", " << summary.scan_window_incomplete << " with a scan window that misses reporter ions";
    OPENMS_LOG_INFO << "." << std::endl;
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
      for (PeptideHit& ph : pi.getHits())
      {
        for (Size c = 0; c < channel_names.size(); ++c)
        {
          ph.setMetaValue(INTENSITY_PREFIX + channel_names[c], q.intensities[c]);
        }
        if (q.purity >= 0.0) ph.setMetaValue(PURITY, q.purity);
        if (!q.quant_spectrum.empty()) ph.setMetaValue(QUANT_SPECTRUM, q.quant_spectrum);
      }
      ++annotated;
    }
    return annotated;
  }

  bool NuXLIsobaricQuantification::useOriginalPeaks(MSExperiment& searched, MSExperiment&& original)
  {
    if (original.size() != searched.size()) return false;
    for (Size i = 0; i < searched.size(); ++i)
    {
      if (original[i].getMSLevel() != searched[i].getMSLevel()) return false;
    }
    for (Size i = 0; i < searched.size(); ++i)
    {
      if (searched[i].getMSLevel() < 2) continue;
      MSSpectrum spectrum = std::move(original[i]);
      spectrum.setNativeID(searched[i].getNativeID());
      spectrum.setPrecursors(searched[i].getPrecursors());
      searched[i] = std::move(spectrum);
    }
    return true;
  }

} // namespace OpenMS
