// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/KERNEL/MSSpectrum.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace OpenMS::OpenDIA
{
  /**
    @brief Coarse m/z bucket index of one m/z-sorted spectrum, so the first point at or above an m/z is found by a
    lower bound inside one bucket instead of over the whole spectrum.

    lowerBound(mz) returns exactly spectrum.MZBegin(mz) (the first point with m/z >= mz): offsets_[b] is the first point
    at or above the start of bucket b, so the answer for an m/z inside bucket b lies in [offsets_[b], offsets_[b + 1]].
    Build it after the spectrum is sorted and use it only while the spectrum is unchanged.
  */
  class SpectrumMzIndex
  {
  public:
    static constexpr double BUCKET_TH = 0.25;

    void build(const MSSpectrum& spectrum)
    {
      spectrum_ = &spectrum;
      if (spectrum.empty() || spectrum.size() > UINT32_MAX)
      {
        offsets_.clear();
        return;
      }
      origin_ = spectrum.front().getMZ();
      const double span = (spectrum.back().getMZ() - origin_) / BUCKET_TH;
      // Sparse data with extreme m/z outliers should use the ordinary binary search instead of a huge table.
      if (!(span >= 0.0 && span < 65536.0))
      {
        offsets_.clear();
        return;
      }
      offsets_.resize(static_cast<std::size_t>(span) + 2);
      std::size_t next = 0;
      for (std::size_t i = 0; i < spectrum.size(); ++i)
      {
        // Use the same monotone mapping for peaks and queries. Even if subtraction rounds at a boundary,
        // two values in different buckets are ordered, and tied values always land in the same bucket.
        const double bin = (spectrum[i].getMZ() - origin_) / BUCKET_TH;
        while (next < offsets_.size() && next <= bin) offsets_[next++] = static_cast<std::uint32_t>(i);
      }
      offsets_.back() = static_cast<std::uint32_t>(spectrum.size());
    }

    MSSpectrum::ConstIterator lowerBound(double mz) const
    {
      const MSSpectrum& s = *spectrum_;
      if (offsets_.empty() || !(mz >= origin_)) return s.MZBegin(mz);
      const double bin = (mz - origin_) / BUCKET_TH;
      if (bin >= offsets_.size() - 1) return s.end();
      const auto b = static_cast<std::size_t>(bin);
      auto first = s.begin() + offsets_[b];
      const auto last = s.begin() + offsets_[b + 1];
      // Most centroided buckets are empty or contain one point.
      if (last - first <= 4)
      {
        while (first != last && first->getMZ() < mz) ++first;
        return first;
      }
      return std::lower_bound(first, last, mz, [](const Peak1D& p, double v) { return p.getMZ() < v; });
    }

  private:
    const MSSpectrum* spectrum_ = nullptr;
    double origin_ = 0.0;
    std::vector<std::uint32_t> offsets_;
  };
}
