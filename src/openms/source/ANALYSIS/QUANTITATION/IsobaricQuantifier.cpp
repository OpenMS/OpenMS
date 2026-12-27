// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Stephan Aiche, Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricIsotopeCorrector.h>
#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricNormalizer.h>
#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricQuantifier.h>
#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricQuantitationMethod.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/KERNEL/ConsensusMap.h>

namespace OpenMS
{
  IsobaricQuantifier::IsobaricQuantifier(const IsobaricQuantitationMethod* const quant_method) : DefaultParamHandler("IsobaricQuantifier"), quant_method_(quant_method)
  {
    setDefaultParams_();
  }

  IsobaricQuantifier::IsobaricQuantifier(const IsobaricQuantifier& other) : DefaultParamHandler(other), quant_method_(other.quant_method_),
    isotope_correction_enabled_(other.isotope_correction_enabled_), normalization_enabled_(other.normalization_enabled_),
    virtual_reference_(other.virtual_reference_)
  {
  }

  IsobaricQuantifier& IsobaricQuantifier::operator=(const IsobaricQuantifier& rhs)
  {
    if (this == &rhs)
      return *this;

    DefaultParamHandler::operator=(rhs);
    quant_method_ = rhs.quant_method_;
    isotope_correction_enabled_ = rhs.isotope_correction_enabled_;
    normalization_enabled_ = rhs.normalization_enabled_;
    virtual_reference_ = rhs.virtual_reference_;

    return *this;
  }

  void IsobaricQuantifier::setDefaultParams_()
  {
    defaults_.setValue("isotope_correction", "true",
                       "Enable isotope correction (highly recommended). "
                       "Note that you need to provide a correct isotope correction matrix "
                       "otherwise the tool will fail or produce invalid results.");
    defaults_.setValidStrings("isotope_correction", {"true", "false"});

    defaults_.setValue("normalization", "false",
                       "Enable normalization of channel intensities with respect to the reference channel. "
                       "The normalization is done by using the Median of Ratios (every channel / Reference). "
                       "Also the ratio of medians (from any channel and reference) is provided as control measure!");
    defaults_.setValidStrings("normalization", {"true", "false"});

    defaults_.setValue("normalization_reference", "reference_channel",
                       "What the normalization divides by: 'reference_channel', the reference channel of the labeling method "
                       "(e.g. a pooled sample), or 'virtual', the mean of all channels of each feature (a virtual reference, "
                       "for designs without a reference channel or with one that lacks signal). Each channel is then divided "
                       "by the median of its ratios to that reference.");
    defaults_.setValidStrings("normalization_reference", IsobaricNormalizer::names_of_reference);

    defaultsToParam_();
  }

  void IsobaricQuantifier::updateMembers_()
  {
    isotope_correction_enabled_ = getParameters().getValue("isotope_correction") == "true";
    normalization_enabled_ = getParameters().getValue("normalization") == "true";
    virtual_reference_ = getParameters().getValue("normalization_reference") == "virtual";
  }

  void IsobaricQuantifier::quantify(const ConsensusMap& consensus_map_in, ConsensusMap& consensus_map_out)
  {
    // precheck incoming map
    if (consensus_map_in.empty())
    {
      OPENMS_LOG_WARN << "Warning: Empty iTRAQ/TMT container. No quantitative information available!" << std::endl;
      return;
    }

    // create output map based on input, we will cleanup the channels while iterating over it
    consensus_map_out = consensus_map_in;

    // init stats
    stats_.reset();
    stats_.channel_count = quant_method_->getNumberOfChannels();

    // apply isotope correction if requested by user
    if (isotope_correction_enabled_)
    {
      stats_ = IsobaricIsotopeCorrector::correctIsotopicImpurities(consensus_map_in, consensus_map_out, quant_method_);
    }
    else
    {
      OPENMS_LOG_WARN << "Warning: Due to deactivated isotope-correction labeling statistics will be based on raw intensities, which might give too optimistic results." << std::endl;
    }

    // compute statistics and embed into output map
    computeLabelingStatistics_(consensus_map_out);

    // apply normalization if requested
    if (normalization_enabled_)
    {
      IsobaricNormalizer normalizer(quant_method_, virtual_reference_ ? IsobaricNormalizer::Reference::VIRTUAL
                                                                      : IsobaricNormalizer::Reference::CHANNEL);
      normalizer.normalize(consensus_map_out);
    }
  }

  void IsobaricQuantifier::computeLabelingStatistics_(ConsensusMap& consensus_map_out)
  {
    // number of total quantified spectra
    stats_.number_ms2_total = consensus_map_out.size();

    // Labeling efficiency statistics
    for (size_t i = 0; i < consensus_map_out.size(); ++i)
    {
      // is whole scan empty?!
      if (consensus_map_out[i].getIntensity() == 0)
        ++stats_.number_ms2_empty;

      // look at single reporters
      for (ConsensusFeature::HandleSetType::const_iterator it_elements = consensus_map_out[i].begin(); it_elements != consensus_map_out[i].end(); ++it_elements)
      {
        if (it_elements->getIntensity() == 0)
        {
          std::string ch_index = StringUtils::toStr(consensus_map_out.getColumnHeaders()[it_elements->getMapIndex()].getMetaValue("channel_name"));
          ++stats_.empty_channels[ch_index];
        }
      }
    }
    OPENMS_LOG_INFO << "IsobaricQuantifier: skipped " << stats_.number_ms2_empty << " of " << consensus_map_out.size() << " selected scans due to lack of reporter information:\n";
    consensus_map_out.setMetaValue("isoquant:scans_noquant", stats_.number_ms2_empty);
    consensus_map_out.setMetaValue("isoquant:scans_total", consensus_map_out.size());

    OPENMS_LOG_INFO << "IsobaricQuantifier: channels with signal\n";
    for (IsobaricQuantitationMethod::IsobaricChannelList::const_iterator cl_it = quant_method_->getChannelInformation().begin(); cl_it != quant_method_->getChannelInformation().end();
         ++cl_it) // use the same iteration method for printing stats as in IsobaricChannelExtractor which have the same order, so user can make 1:1 comparison
    {
      std::map<std::string, Size>::const_iterator it_m = stats_.empty_channels.find(cl_it->name);
      if (it_m == stats_.empty_channels.end())
      { // should not happen
        OPENMS_LOG_WARN << "Warning: no stats for channel '" << cl_it->name << "'" << std::endl;
        continue;
      }
      std::string ch_name_padded = cl_it->name;
      StringUtils::fillRight(ch_name_padded, ' ', 4);
      OPENMS_LOG_INFO << "  ch " << ch_name_padded << ": " << (consensus_map_out.size() - it_m->second) << " / " << consensus_map_out.size() << " ("
                      << ((consensus_map_out.size() - it_m->second) * 100 / consensus_map_out.size()) << "%)\n";
      consensus_map_out.setMetaValue(std::string("isoquant:quantifyable_ch") + it_m->first, (consensus_map_out.size() - it_m->second));
    }
  }

} // namespace OpenMS
