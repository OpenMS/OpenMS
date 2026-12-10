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
    const auto before_rt = [&](Size i) { return getSpectrumRT(i) < rt; };
    return isSortedByRT() ? *std::ranges::partition_point(indices, before_rt)
                          : *std::ranges::find_if_not(indices, before_rt);
  }
} // namespace OpenMS
