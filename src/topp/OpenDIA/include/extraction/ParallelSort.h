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

#ifdef _OPENMP
#include <omp.h>
#endif

namespace OpenMS::OpenDIA
{
  /**
    @brief Sort @p values by @p less with all OpenMP threads: blocks are sorted in parallel, then merged in pairs.

    @p less must be a total order (no two different elements equivalent, for example with an index as the last key).
    Then the result does not depend on the thread count and equals std::sort.
  */
  template<class T, class Less>
  void parallelSort(std::vector<T>& values, Less less, std::size_t requested_threads = 0)
  {
    const std::size_t n = values.size();
    std::size_t threads = 1;
#ifdef _OPENMP
    threads = requested_threads ? requested_threads : static_cast<std::size_t>(std::max(1, omp_get_max_threads()));
#endif
    if (threads == 1 || n < (std::size_t(1) << 16))
    {
      std::sort(values.begin(), values.end(), less);
      return;
    }
    std::size_t blocks = 1;
    while (blocks < threads) blocks *= 2;
    std::vector<std::size_t> bounds(blocks + 1);
    for (std::size_t b = 0; b <= blocks; ++b) bounds[b] = n / blocks * b + std::min(b, n % blocks);
    const auto block_count = static_cast<std::ptrdiff_t>(blocks);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(static_cast<int>(threads))
#endif
    for (std::ptrdiff_t b = 0; b < block_count; ++b)
      std::sort(values.begin() + static_cast<std::ptrdiff_t>(bounds[b]), values.begin() + static_cast<std::ptrdiff_t>(bounds[b + 1]), less);
    std::vector<T> buffer(n);
    std::vector<T>* from = &values;
    std::vector<T>* to = &buffer;
    for (std::size_t width = 1; width < blocks; width *= 2)
    {
      const auto pairs = static_cast<std::ptrdiff_t>(blocks / (2 * width));
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(static_cast<int>(threads))
#endif
      for (std::ptrdiff_t p = 0; p < pairs; ++p)
      {
        const std::size_t b = static_cast<std::size_t>(p) * 2 * width;
        const auto first = from->begin() + static_cast<std::ptrdiff_t>(bounds[b]);
        const auto middle = from->begin() + static_cast<std::ptrdiff_t>(bounds[b + width]);
        const auto last = from->begin() + static_cast<std::ptrdiff_t>(bounds[b + 2 * width]);
        std::merge(first, middle, middle, last, to->begin() + static_cast<std::ptrdiff_t>(bounds[b]), less);
      }
      std::swap(from, to);
    }
    if (from != &values) values.swap(buffer);
  }
}
