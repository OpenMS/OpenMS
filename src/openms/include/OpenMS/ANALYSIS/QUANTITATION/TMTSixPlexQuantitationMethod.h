// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Stephan Aiche $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/config.h>

#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricQuantitationMethod.h>

namespace OpenMS
{
  /**
    @brief TMT 6plex quantitation to be used with the IsobaricQuantitation.

    The channels are 126, 127N, 128C, 129N, 130C and 131. 'reporter_resolution' says where the -1/+1 impurities of
    the correction matrix land. "nominal" (the default): on the neighbouring 6-plex channels, as when the 6 mDa N/C
    pairs merge into one centroid (ion trap, reporter scans at 7.5k or less at m/z 200, or centroiding that sums the
    merged area). "resolved": on the unmeasured C/N partners, so they only reduce the channel's own intensity; for
    Orbitrap reporter scans at 15k or more (also SPS-MS3, TurboTMT) with centroids of the peak height, and with a
    reporter_mass_shift of at most 0.003 Th (IsobaricChannelExtractor checks it). See getIsotopeCorrectionMatrix().

    @htmlinclude OpenMS_TMTSixPlexQuantitationMethod.parameters
  */
  class OPENMS_DLLAPI TMTSixPlexQuantitationMethod :
    public IsobaricQuantitationMethod
  {
public:
    /// Default c'tor
    TMTSixPlexQuantitationMethod();

    /// d'tor
    ~TMTSixPlexQuantitationMethod() override = default;

    /// Copy c'tor
    TMTSixPlexQuantitationMethod(const TMTSixPlexQuantitationMethod& other);

    /// Assignment operator
    TMTSixPlexQuantitationMethod & operator=(const TMTSixPlexQuantitationMethod& rhs);

    /// @brief Methods to implement from IsobaricQuantitationMethod
    /// @{

    const IsobaricChannelList& getChannelInformation() const override;

    Size getNumberOfChannels() const override;

    /// The matrix of 'correction_matrix'; with 'reporter_resolution' "resolved" without the -1/+1 impurities off
    /// the diagonal (the diagonal is the same in both modes: 100 % minus all impurities of the channel)
    Matrix<double> getIsotopeCorrectionMatrix() const override;

    Size getReferenceChannel() const override;

    /// @}

  private:
    /// the actual information on the different tmt 6plex channels.
    IsobaricChannelList channels_;

    /// The reference channel for this experiment.
    Size reference_channel_;

  protected:
    /// implemented for DefaultParamHandler
    void setDefaultParams_();

    /// implemented for DefaultParamHandler
    void updateMembers_() override;

  };
} // namespace

