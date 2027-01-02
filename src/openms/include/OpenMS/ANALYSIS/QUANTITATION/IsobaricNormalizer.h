// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Stephan Aiche, Chris Bielow $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/KERNEL/Peak2D.h>
#include <OpenMS/KERNEL/ConsensusFeature.h>
#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricQuantifierStatistics.h>

#include <map>
#include <string>
#include <vector>

namespace OpenMS
{
  class IsobaricQuantitationMethod;
  class ConsensusMap;

  /**
    @brief Performs median normalization on the extracted ratios of isobaric labeling experiment.

    Each channel is divided by the median of its ratios to a reference, which can be the reference channel of the
    quantitation method or a virtual reference: the mean of all channels of the feature (as the virtual reference of
    TMT-Integrator). The virtual reference needs no channel with signal in every feature, e.g. no pooled sample.
  */
  class OPENMS_DLLAPI IsobaricNormalizer
  {
public:
    /// What the channels are normalized to
    enum class Reference
    {
      CHANNEL, ///< the reference channel of the quantitation method
      VIRTUAL  ///< the mean of all channels of each feature
    };

    /// The names of the references, as in the parameters (e.g. IsobaricQuantifier's 'normalization_reference')
    static const std::vector<std::string> names_of_reference;

    /**
      @brief Constructor selecting the quantitation method and reference strategy.

      @param[in] quant_method The quantitation method that will be used for normalization (must not be @c nullptr).
      @param[in] reference What intensities are normalized to (the reference channel or the virtual mean).

      @throws Exception::IllegalArgument if @p quant_method is @c nullptr or its reference channel index is out of range.
    */
    explicit IsobaricNormalizer(const IsobaricQuantitationMethod* const quant_method, Reference reference = Reference::CHANNEL);

    /// Copy c'tor
    IsobaricNormalizer(const IsobaricNormalizer& other);

    /// Assignment operator
    IsobaricNormalizer& operator=(const IsobaricNormalizer& rhs);

    /**
      @brief Normalizes the intensity ratios in the given input map (using median).

      Each channel is divided by the median of its ratios to the reference over all features that have one. With the
      reference channel (Reference::CHANNEL), that puts every channel on the scale of the reference channel, which keeps
      its intensities (its median ratio is 1); features without the reference channel are left out and left as they
      are. With the virtual reference (Reference::VIRTUAL), the mean of all channels of each feature, every feature has
      a reference, and the channels are put on the scale of that mean. A channel without a usable median ratio (no
      signal in it or in the reference in most features) is left as it is. Intensities that are zero up to rounding (at
      most 1e-9 times the highest one of the feature, e.g. remainders of the isotope correction) count as zero in the
      ratios. The intensity of each normalized feature is set to the sum of its channels, as after the isotope
      correction.

      @param[in,out] consensus_map The map to normalize.

      @throws Exception::IllegalArgument if the map has missing, unknown, or duplicate channel headers, too many
              channels for the quantitation method, lacks the reference channel (for @c Reference::CHANNEL), or
              contains feature handles referencing unknown map indices.
    */
    void normalize(ConsensusMap& consensus_map);

private:
    /// The selected quantitation method that will be used for the normalization.
    const IsobaricQuantitationMethod* quant_meth_;

    /// The name of the reference channel as given in the IsobaricChannelInformation.
    std::string reference_channel_name_;

    /// What the channels are normalized to.
    Reference reference_;

    /**
      @brief Given a ConsensusFeature the method will return an iterator pointing to the consensus element representing the reference channel.

      @param[in] cf The ConsensusFeature for which the reference element should be found.
      @param[in] consensus_map The ConsensusMap in which the reference element should be found.
      @return An iterator pointing to the consensus element of the reference channel. ConsensusFeature::end() if the reference channel is not contained.
    */
    ConsensusFeature::HandleSetType::iterator findReferenceChannel_(ConsensusFeature& cf, const ConsensusMap& consensus_map) const;

    /**
      @brief Constructs a mapping from file description to the index in the corresponding ratio/intensity vectors.

      @param[in] consensus_map The consensus map for which the mapping should be build.
    */
    void buildVectorIndex_(const ConsensusMap& consensus_map);

    /**
      @brief Collects ratios and intensities for a given ConsensusFeature.

      @param[in] cf The consensus feature to evaluate.
      @param[in] ref_intensity The intensity of the reference (channel or virtual).
    */
    void collectRatios_(const ConsensusFeature& cf,
                        const Peak2D::IntensityType& ref_intensity);

    /**
      @brief Computes the normalization factors from the given peptide ratios.

      @param[in] normalization_factors The normalization factors to compute.
    */
    void computeNormalizationFactors_(std::vector<Peak2D::IntensityType>& normalization_factors);

    /// The mapping between map indices and the corresponding indices in the peptide ratio/intensity vectors.
    std::map<Size, Size> map_to_vec_index_;

    /// Collection containing the collected peptide ratios for the individual channels.
    std::vector<std::vector<Peak2D::IntensityType> > peptide_ratios_;

    /// Collection containing the collected peptide intensities for the individual channels.
    std::vector<std::vector<Peak2D::IntensityType> > peptide_intensities_;

    /// The intensities of the reference (channel or virtual) of the features the ratios were collected from.
    std::vector<Peak2D::IntensityType> reference_intensities_;

  };
} // namespace

