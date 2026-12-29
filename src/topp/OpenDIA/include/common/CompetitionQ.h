// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <algorithm>
#include <cstddef>
#include <vector>

namespace OpenMS::OpenDIA
{
  /**
    @brief q-values of a target-decoy competition: (decoys + 1) / targets, at most 1, as the minimum over all later ranks.

    @param[in] n        Number of ranked competitors
    @param[in] is_decoy is_decoy(i) tells if the competitor at rank i (best first) is a decoy

    @return q-value of each rank
  */
  template <typename IsDecoy>
  std::vector<double> competitionQ(std::size_t n, const IsDecoy& is_decoy)
  {
    std::vector<double> q(n);
    double targets = 0.0, decoys = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
      (is_decoy(i) ? decoys : targets) += 1.0;
      q[i] = std::min(1.0, (decoys + 1.0) / std::max(targets, 1.0));
    }
    for (std::size_t i = n; i-- > 1;) q[i - 1] = std::min(q[i - 1], q[i]);
    return q;
  }
}
