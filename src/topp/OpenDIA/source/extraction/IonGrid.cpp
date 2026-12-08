// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <extraction/IonGrid.h>

#include <OpenMS/IONMOBILITY/IMTypes.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace OpenMS::OpenDIA
{
  IonGridCollector::IonGridCollector(std::vector<Window> windows, std::vector<double> ion_mz, double ppm, double im_half_width) :
    windows_(std::move(windows)), mz_(std::move(ion_mz)), ppm_(ppm), im_half_(im_half_width),
    last_rt_(-std::numeric_limits<double>::infinity())
  {
    if (!(ppm_ > 0.0) || !(im_half_ >= 0.0)) throw std::invalid_argument("IonGridCollector: ppm must be > 0 and the 1/K0 half width >= 0");
    for (const Window& w : windows_)
    {
      if (w.ion_begin > w.ion_end || w.ion_end > mz_.size() || !(w.half > 0.0) || !std::isfinite(w.apex))
        throw std::invalid_argument("IonGridCollector: invalid window");
      if (!std::is_sorted(mz_.begin() + w.ion_begin, mz_.begin() + w.ion_end))
        throw std::invalid_argument("IonGridCollector: ion m/z of a window must be sorted");
    }
    profiles_.assign(mz_.size(), Profile{});
    ppm_sum_.assign(mz_.size(), 0.0);
    ppm_weight_.assign(mz_.size(), 0.0);
    sampled_.assign(windows_.size(), 0);
    by_start_.resize(windows_.size());
    std::iota(by_start_.begin(), by_start_.end(), 0u);
    std::stable_sort(by_start_.begin(), by_start_.end(), [&](std::uint32_t a, std::uint32_t b)
                     { return windows_[a].apex - windows_[a].half < windows_[b].apex - windows_[b].half; });
  }

  std::size_t IonGridCollector::bin(std::size_t window, double rt) const
  {
    const Window& w = windows_[window];
    const double x = std::floor((rt - w.apex + w.half) / (2.0 * w.half) * static_cast<double>(BINS));
    if (!(x > 0.0)) return 0;
    return std::min(BINS - 1, static_cast<std::size_t>(x));
  }

  void IonGridCollector::consumeSpectrum(MSSpectrum& spectrum)
  {
    if (spectrum.getMSLevel() != 2) return;
    const double rt = spectrum.getRT();
    if (!std::isfinite(rt) || rt < last_rt_) throw std::runtime_error("IonGridCollector: spectra must arrive in RT order");
    last_rt_ = rt;
    // Retire windows that ended, then open the ones that started.
    active_.erase(std::remove_if(active_.begin(), active_.end(), [&](std::uint32_t w) { return windows_[w].apex + windows_[w].half < rt; }),
                  active_.end());
    while (next_ < by_start_.size() && windows_[by_start_[next_]].apex - windows_[by_start_[next_]].half <= rt)
    {
      const std::uint32_t w = by_start_[next_++];
      if (windows_[w].apex + windows_[w].half >= rt) active_.push_back(w);
    }
    if (active_.empty() || spectrum.empty()) return;
    if (!spectrum.isSorted()) spectrum.sortByPosition();

    const DataArrays::FloatDataArray* mobility = nullptr;
    if (im_half_ > 0.0 && spectrum.containsIMData())
    {
      const auto [index, unit] = spectrum.getIMData();
      if (spectrum.getFloatDataArrays()[index].size() == spectrum.size() &&
          (unit == DriftTimeUnit::VSSC || (im_array_as_vssc_ && unit != DriftTimeUnit::CCS)))
        mobility = &spectrum.getFloatDataArrays()[index];
    }
    const auto isolates = [&](double mz)
    {
      for (const auto& p : spectrum.getPrecursors())
      {
        const double lo = p.getIsolationWindowLowerOffset(), hi = p.getIsolationWindowUpperOffset();
        if (lo >= 0 && hi >= 0 && lo + hi > 0 && mz >= p.getMZ() - lo && mz <= p.getMZ() + hi) return true;
      }
      return false;
    };

    for (std::uint32_t w : active_)
    {
      const Window& window = windows_[w];
      if (!isolates(window.precursor_mz)) continue;
      const std::size_t b = bin(w, rt);
      sampled_[w] |= std::uint32_t{1} << b;
      const bool inside = rt >= window.rt_start && rt <= window.rt_end;
      const bool filter_im = mobility != nullptr && window.im > 0.0;
      auto it = spectrum.begin();
      for (std::uint32_t i = window.ion_begin; i < window.ion_end; ++i)
      {
        const double target = mz_[i], tol = target * ppm_ * 1e-6;
        it = std::lower_bound(it, spectrum.end(), target - tol, [](const Peak1D& peak, double mz) { return peak.getMZ() < mz; });
        double sum = 0.0;
        for (auto p = it; p != spectrum.end() && p->getMZ() <= target + tol; ++p)
        {
          if (filter_im && std::abs((*mobility)[static_cast<std::size_t>(p - spectrum.begin())] - window.im) > im_half_) continue;
          const double intensity = p->getIntensity();
          if (!(intensity > 0.0)) continue;
          sum += intensity;
          if (inside)
          {
            ppm_sum_[i] += (p->getMZ() - target) / target * 1e6 * intensity;
            ppm_weight_[i] += intensity;
          }
        }
        profiles_[i][b] += static_cast<float>(sum);
      }
    }
  }
}
