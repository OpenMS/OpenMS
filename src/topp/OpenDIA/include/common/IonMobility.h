// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/KERNEL/MSSpectrum.h>

#include <cmath>

namespace OpenMS::OpenDIA
{
  /**
    @brief The per-peak 1/K0 array of a spectrum, or nullptr if it has none that OpenDIA can use.

    @param[in] spectrum      Spectrum; the array is used only if it has one value for each peak
    @param[in] array_as_vssc Also use an array in any other unit than CCS as 1/K0

    @return Pointer into @p spectrum, valid as long as its float data arrays are not changed
  */
  inline const DataArrays::FloatDataArray* mobilityArray(const MSSpectrum& spectrum, bool array_as_vssc)
  {
    if (!spectrum.containsIMData()) return nullptr;
    const auto [index, unit] = spectrum.getIMData();
    const auto& array = spectrum.getFloatDataArrays()[index];
    const bool one_over_k0 = unit == DriftTimeUnit::VSSC || (array_as_vssc && unit != DriftTimeUnit::CCS);
    return one_over_k0 && array.size() == spectrum.size() ? &array : nullptr;
  }

  /// The 1/K0 of a whole spectrum (its drift time in VSSC), or 0 if it has none.
  inline double scalarMobility(const MSSpectrum& spectrum)
  {
    const double im = spectrum.getDriftTime();
    return spectrum.getDriftTimeUnit() == DriftTimeUnit::VSSC && std::isfinite(im) && im > 0.0 ? im : 0.0;
  }
}
