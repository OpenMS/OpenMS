// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Julianus Pfeuffer $
// $Authors: Julianus Pfeuffer $
// --------------------------------------------------------------------------

#include <OpenMS/KERNEL/IMSExperimentRandomAccess.h>

#include <algorithm>
#include <ranges>

namespace OpenMS
{
  IMSExperimentRandomAccess::~IMSExperimentRandomAccess() = default;

  MSSpectrum IMSExperimentRandomAccess::getSpectrumPeaks(Size index)
  {
    return getSpectrum(index);
  }

  Size IMSExperimentRandomAccess::findFirstRT(double rt) const
  {
    const auto indices = std::views::iota(Size{0}, getNrSpectra());
    if (isSortedByRT())
    {
      return *std::ranges::partition_point(indices, [&](Size i) { return getSpectrumRT(i) < rt; });
    }
    // not find_if_not with '<': that differs from '>=' if rt or a spectrum RT is NaN
    return *std::ranges::find_if(indices, [&](Size i) { return getSpectrumRT(i) >= rt; });
  }
} // namespace OpenMS
