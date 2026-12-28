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
  /// Median of @p values, which are reordered: the mean of the two middle values for an even count, 0 if empty.
  inline double medianInPlace(std::vector<double>& values)
  {
    if (values.empty()) return 0.0;
    const auto mid = values.begin() + static_cast<std::ptrdiff_t>(values.size() / 2);
    std::nth_element(values.begin(), mid, values.end());
    const double upper = *mid;
    if (values.size() % 2 == 1) return upper;
    return 0.5 * (*std::max_element(values.begin(), mid) + upper);
  }

  /// Median of a copy of @p values: the mean of the two middle values for an even count, 0 if empty.
  inline double median(std::vector<double> values)
  {
    return medianInPlace(values);
  }
}
