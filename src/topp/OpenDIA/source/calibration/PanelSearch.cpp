// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <calibration/PanelSearch.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <chrono>
#include <cmath>
#include <exception>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <utility>

namespace OpenMS::OpenDIA
{
  namespace
  {
    constexpr int P_BINS = 512;
    constexpr double P_MIN = 1e-7, P_MAX = 0.5;
    constexpr std::size_t N = PanelSearch::MAX_FRAGMENTS + 1;

    /// -log10 P(X >= k), X ~ Binomial(n, p), summed from k until the terms are negligible.
    double binomialTail(std::size_t n, std::size_t k, double p)
    {
      const double lp = std::log(p), lq = std::log1p(-p);
      double sum = 0.0, first = 0.0;
      for (std::size_t j = k; j <= n; ++j)
      {
        const double t = std::lgamma(n + 1.0) - std::lgamma(j + 1.0) - std::lgamma(static_cast<double>(n - j) + 1.0) +
                         static_cast<double>(j) * lp + static_cast<double>(n - j) * lq;
        if (j == k) first = t;
        const double r = std::exp(t - first);
        sum += r;
        if (r < 1e-12 * sum) break;
      }
      return -(first + std::log(sum)) / std::log(10.0);
    }

    /// The scores of one p bin for every n <= MAX_FRAGMENTS and k <= n, built on first use.
    const float* binomialRow(int bin)
    {
      static std::array<std::once_flag, P_BINS> once;
      static std::array<std::vector<float>, P_BINS> rows;
      std::call_once(once[static_cast<std::size_t>(bin)], [bin]
      {
        const double p = std::exp(std::log(P_MIN) + (std::log(P_MAX) - std::log(P_MIN)) * bin / (P_BINS - 1));
        auto& row = rows[static_cast<std::size_t>(bin)];
        row.assign(N * N, 0.0f);
        for (std::size_t n = 1; n < N; ++n)
          for (std::size_t k = 1; k <= n; ++k) row[n * N + k] = static_cast<float>(binomialTail(n, k, p));
      });
      return rows[static_cast<std::size_t>(bin)].data();
    }

    int pBin(double p)
    {
      const double x = (std::log(std::clamp(p, P_MIN, P_MAX)) - std::log(P_MIN)) / (std::log(P_MAX) - std::log(P_MIN)) * (P_BINS - 1);
      return static_cast<int>(std::lround(x));
    }

    std::uint32_t orderedFloat(float value)
    {
      const auto bits = std::bit_cast<std::uint32_t>(value);
      return bits & 0x80000000u ? ~bits : bits ^ 0x80000000u;
    }

    float unorderedFloat(std::uint32_t value)
    {
      const auto bits = value & 0x80000000u ? value ^ 0x80000000u : ~value;
      return std::bit_cast<float>(bits);
    }
  }

  float PanelSearch::binomialScore(std::size_t n, std::size_t k, double p)
  {
    if (k == 0 || n == 0) return 0.0f;
    n = std::min(n, MAX_FRAGMENTS);
    k = std::min(k, n);
    return binomialRow(pBin(p))[n * N + k];
  }

  PanelSearch::PanelSearch(Pairs pairs, const Fragments& fragments, double search_ppm, double im_slice, double im_tolerance,
                           int threads, std::size_t max_clusters, bool im_array_as_vssc) :
    pairs_(std::move(pairs)), search_ppm_(search_ppm), im_slice_(im_slice), im_tolerance_(im_tolerance),
    threads_(threads < 1 ? 1 : threads), max_clusters_(max_clusters), im_array_as_vssc_(im_array_as_vssc)
  {
    if (!(search_ppm > 0.0)) throw std::invalid_argument("PanelSearch: search_ppm must be positive");
    if (!(std::isfinite(im_slice) && im_slice >= 0.0)) throw std::invalid_argument("PanelSearch: im_slice must be finite and not negative");
    if (!(im_tolerance >= 0.0)) throw std::invalid_argument("PanelSearch: im_tolerance must not be negative");
    const std::size_t members = 2 * pairs_.size();
    if (members >= (std::size_t{1} << (32 - SLOT_BITS))) throw std::invalid_argument("PanelSearch: too many pairs");
    // The fragments of each member, in parallel (sequence parsing dominates), then one array.
    std::vector<std::vector<float>> per(members);
    std::vector<double> precursor_mz(members, 0.0);
    member_im_.assign(members, -1.0f);
    std::exception_ptr error = nullptr;
#pragma omp parallel num_threads(threads_) if (threads_ > 1)
    {
      std::vector<double> mz;
#pragma omp for schedule(dynamic, 1024)
      for (std::ptrdiff_t m = 0; m < static_cast<std::ptrdiff_t>(members); ++m)
      {
        try
        {
          const auto member = static_cast<std::size_t>(m);
          const std::uint32_t precursor = member % 2 == 0 ? pairs_[member / 2].first : pairs_[member / 2].second;
          mz.clear();
          double im = -1.0;
          if (precursor == UINT32_MAX || !fragments(precursor, precursor_mz[member], im, mz)) continue;
          member_im_[member] = std::isfinite(im) && im > 0.0 ? static_cast<float>(im) : -1.0f;
          mz.resize(std::min(mz.size(), MAX_FRAGMENTS));
          std::sort(mz.begin(), mz.end());
          per[member].assign(mz.begin(), mz.end());
        }
        catch (...)
        {
#pragma omp critical(OpenDIA_PanelSearch_error)
          { if (!error) error = std::current_exception(); }
        }
      }
    }
    if (error) std::rethrow_exception(error);
    offset_.assign(members + 1, 0);
    for (std::size_t m = 0; m < members; ++m)
    {
      offset_[m + 1] = offset_[m] + per[m].size();
      if (per[m].size() >= MIN_MATCHES) by_mz_.emplace_back(precursor_mz[m], static_cast<std::uint32_t>(m));
    }
    fragment_mz_.reserve(offset_.back());
    for (auto& f : per)
    {
      fragment_mz_.insert(fragment_mz_.end(), f.begin(), f.end());
      std::vector<float>().swap(f);
    }
    std::sort(by_mz_.begin(), by_mz_.end());
    best_.assign(members, -std::numeric_limits<float>::infinity());
    best_top_ = best_;
  }

  void PanelSearch::build_(Window& window, double lower, double upper) const
  {
    // The members whose precursor m/z is inside the window, as CalibrationCollector assigns them, by library 1/K0 band.
    const bool banded = im_slice_ > 0.0 && im_tolerance_ > 0.0;
    std::map<long, std::vector<std::pair<float, std::uint32_t>>> bands;
    const auto first = std::lower_bound(by_mz_.begin(), by_mz_.end(), std::make_pair(lower, std::uint32_t{0}));
    for (auto m = first; m != by_mz_.end() && m->first <= upper; ++m)
    {
      const auto local = static_cast<std::uint32_t>(window.members.size());
      window.members.push_back(m->second);
      const float im = member_im_[m->second];
      auto& entries = bands[banded && im > 0.0f ? static_cast<long>(std::floor(im / im_slice_)) : ANY_BAND];
      for (std::uint64_t f = offset_[m->second]; f < offset_[m->second + 1]; ++f)
        entries.emplace_back(fragment_mz_[f], local << SLOT_BITS | static_cast<std::uint32_t>(f - offset_[m->second]));
    }
    for (auto& [key, entries] : bands)
    {
      Band& band = window.bands.emplace_back();
      band.key = key;
      std::sort(entries.begin(), entries.end());
      band.mz.reserve(entries.size());
      band.entry.reserve(entries.size());
      for (const auto& [mz, entry] : entries)
      {
        band.mz.push_back(mz);
        band.entry.push_back(entry);
      }
      // bucket[b]: the first entry at or above base + b x BUCKET_DA.
      band.base = band.mz.front();
      const auto buckets = static_cast<std::size_t>((band.mz.back() - band.base) / BUCKET_DA) + 2;
      band.bucket.assign(buckets, static_cast<std::uint32_t>(band.mz.size()));
      for (std::size_t i = band.mz.size(); i-- > 0;)
        band.bucket[static_cast<std::size_t>((band.mz[i] - band.base) / BUCKET_DA)] = static_cast<std::uint32_t>(i);
      for (std::size_t b = buckets - 1; b-- > 0;) band.bucket[b] = std::min(band.bucket[b], band.bucket[b + 1]);
    }
  }

  void PanelSearch::calibrate(std::vector<float> rt_lower, std::vector<float> rt_upper, double ms2_offset_ppm)
  {
    if (rt_lower.size() != 2 * pairs_.size() || rt_upper.size() != 2 * pairs_.size())
      throw std::invalid_argument("PanelSearch::calibrate: one RT window per member");
    rt_lower_ = std::move(rt_lower);
    rt_upper_ = std::move(rt_upper);
    mz_factor_ = 1.0 + ms2_offset_ppm * 1e-6;
    best_at_.assign(2 * pairs_.size(), 0);
  }

  float PanelSearch::bestRT(std::size_t pair, std::size_t side) const
  {
    if (best_at_.empty() || best_at_[2 * pair + side] == 0) return std::numeric_limits<float>::quiet_NaN();
    return unorderedFloat(static_cast<std::uint32_t>(best_at_[2 * pair + side] & 0xffffffffu));
  }

  void PanelSearch::consumeSpectrum(MSSpectrum& spectrum)
  {
    if (spectrum.getMSLevel() != 2 || spectrum.empty() || !std::isfinite(spectrum.getRT())) return;
    const DataArrays::FloatDataArray* mobility = nullptr;
    if (spectrum.containsIMData())
    {
      const auto [index, unit] = spectrum.getIMData();
      // 1/K0 only (as the extraction without its opt-in): other units are searched without mobility.
      if (index < spectrum.getFloatDataArrays().size() && spectrum.getFloatDataArrays()[index].size() == spectrum.size() &&
          (unit == DriftTimeUnit::VSSC || (im_array_as_vssc_ && unit != DriftTimeUnit::CCS)))
      {
        mobility = &spectrum.getFloatDataArrays()[index];
      }
    }
    const double scalar_im = spectrum.getDriftTime();
    const bool scalar_valid = mobility == nullptr && spectrum.getDriftTimeUnit() == DriftTimeUnit::VSSC &&
                              std::isfinite(scalar_im) && scalar_im > 0.0;
    // Only the windows and the usable peaks are kept here: slices and clusters are made in parallel in finish().
    Raw raw;
    raw.rt = spectrum.getRT();
    raw.profile = spectrum.getIMPeakType() == IMPeakType::IM_PROFILE;
    for (const auto& precursor : spectrum.getPrecursors())
    {
      Region region;
      region.window = {precursor.getMZ() - precursor.getIsolationWindowLowerOffset(),
                       precursor.getMZ() + precursor.getIsolationWindowUpperOffset()};
      if (!(region.window.second > region.window.first)) continue;
      // diaPASEF: a window owns the peaks inside its mobility range only.
      if (mobility != nullptr && precursor.getDriftTime() > 0.0 &&
          precursor.getDriftTimeWindowLowerOffset() + precursor.getDriftTimeWindowUpperOffset() > 0.0)
      {
        region.im_lower = precursor.getDriftTime() - precursor.getDriftTimeWindowLowerOffset();
        region.im_upper = precursor.getDriftTime() + precursor.getDriftTimeWindowUpperOffset();
      }
      else if (scalar_valid)
      {
        region.im_lower = scalar_im;
        region.im_upper = scalar_im;
      }
      raw.regions.push_back(region);
    }
    if (raw.regions.empty()) return;
    raw.mz.reserve(spectrum.size());
    raw.intensity.reserve(spectrum.size());
    if (mobility != nullptr || scalar_valid) raw.im.reserve(spectrum.size());
    raw.per_peak_im = mobility != nullptr;
    for (std::size_t i = 0; i < spectrum.size(); ++i)
    {
      const double intensity = spectrum[i].getIntensity();
      if (!std::isfinite(intensity) || intensity <= 0.0) continue;
      if (mobility != nullptr)
      {
        if (!std::isfinite((*mobility)[i])) continue;
        raw.im.push_back((*mobility)[i]);
      }
      else if (scalar_valid)
      {
        raw.im.push_back(static_cast<float>(scalar_im));
      }
      raw.mz.push_back(spectrum[i].getMZ() / mz_factor_);
      raw.intensity.push_back(static_cast<float>(intensity));
    }
    raw_.push_back(std::move(raw));
    if (raw_.size() >= BATCH) finish();
  }

  void PanelSearch::split_(const Raw& raw, std::vector<Pending>& out) const
  {
    const bool mobility = !raw.im.empty();
    using Peak = std::pair<double, float>;  // m/z, intensity
    struct Cluster
    {
      double lo, hi, intensity;
    };
    std::vector<Cluster> clusters;
    const auto add = [&](std::pair<double, double> window, std::vector<Peak>& peaks, double im_lower, double im_upper)
    {
      if (peaks.size() < MIN_MATCHES) return;
      if (!std::is_sorted(peaks.begin(), peaks.end())) std::sort(peaks.begin(), peaks.end());
      // Peaks whose match windows overlap the window of the cluster's first peak form one cluster (the same ion in
      // several mobility scans): a fragment matches the cluster if it is within search_ppm of any of its peaks, so the
      // matches do not change. The first peak bounds the cluster, so dense peaks do not chain into wide clusters. With a
      // mobility per peak (one peak per mobility scan), an ion spans several scans: a cluster of one peak is a single
      // ion event and is dropped.
      clusters.clear();
      double reach = 0.0;  // upper end of the first peak's match window
      std::size_t count = 0;
      for (const auto& [m, intensity] : peaks)
      {
        const double half = m * search_ppm_ * 1e-6;
        if (count == 0 || m - half > reach)
        {
          if (mobility && raw.per_peak_im && raw.profile && count == 1) clusters.pop_back();
          clusters.push_back({m - half, m + half, intensity});
          reach = m + half;
          count = 1;
        }
        else
        {
          clusters.back().hi = m + half;
          clusters.back().intensity += intensity;
          ++count;
        }
      }
      if (mobility && raw.per_peak_im && raw.profile && count == 1) clusters.pop_back();
      // The most intense clusters only (they are the likely fragment ions; the others add matches by chance).
      if (max_clusters_ > 0 && clusters.size() > max_clusters_)
      {
        std::nth_element(clusters.begin(), clusters.begin() + static_cast<std::ptrdiff_t>(max_clusters_), clusters.end(),
                         [](const Cluster& a, const Cluster& b) { return a.intensity > b.intensity; });
        clusters.resize(max_clusters_);
        std::sort(clusters.begin(), clusters.end(), [](const Cluster& a, const Cluster& b) { return a.lo < b.lo; });
      }
      if (clusters.size() < MIN_MATCHES) return;
      Pending pending;
      pending.window = window;
      pending.rt = raw.rt;
      pending.im_lower = im_lower;
      pending.im_upper = im_upper;
      pending.lo.reserve(clusters.size());
      pending.hi.reserve(clusters.size());
      // Chance that a fragment matches some cluster: the m/z share covered by the union of the match windows (clusters
      // may overlap their neighbour).
      double covered = 0.0, covered_end = -std::numeric_limits<double>::infinity();
      for (const Cluster& c : clusters)
      {
        pending.lo.push_back(c.lo);
        pending.hi.push_back(c.hi);
        covered += std::max(0.0, c.hi - std::max(c.lo, covered_end));
        covered_end = std::max(covered_end, c.hi);
      }
      pending.low = clusters.front().lo;
      pending.high = covered_end;
      // Over the span of the kept peaks.
      const double e = search_ppm_ * 1e-6;
      pending.p = covered / std::max(pending.high / (1.0 + e) - pending.low / (1.0 - e), 1.0);
      out.push_back(std::move(pending));
    };
    std::vector<Peak> mz;
    std::vector<std::vector<Peak>> slices;
    for (const auto& region : raw.regions)
    {
      const auto inside = [&](std::size_t i) {
        return !mobility || !raw.per_peak_im || !(raw.im[i] < region.im_lower || raw.im[i] > region.im_upper);
      };
      if (!mobility || !raw.per_peak_im || im_slice_ <= 0.0)
      {
        mz.clear();
        for (std::size_t i = 0; i < raw.mz.size(); ++i)
          if (inside(i)) mz.emplace_back(raw.mz[i], raw.intensity[i]);
        const double lower = raw.per_peak_im ? -std::numeric_limits<double>::infinity() : region.im_lower;
        const double upper = raw.per_peak_im ? std::numeric_limits<double>::infinity() : region.im_upper;
        add(region.window, mz, lower, upper);
        continue;
      }
      // Mobility slices [j x im_slice, (j + 2) x im_slice): a peak is in slices j and j - 1, j = floor(im / im_slice).
      long first = std::numeric_limits<long>::max(), last = std::numeric_limits<long>::min();
      for (std::size_t i = 0; i < raw.mz.size(); ++i)
      {
        if (!inside(i)) continue;
        const auto j = static_cast<long>(std::floor(raw.im[i] / im_slice_));
        first = std::min(first, j - 1);
        last = std::max(last, j);
      }
      if (first > last) continue;
      slices.assign(static_cast<std::size_t>(last - first + 1), {});
      for (std::size_t i = 0; i < raw.mz.size(); ++i)
      {
        if (!inside(i)) continue;
        const auto j = static_cast<std::size_t>(static_cast<long>(std::floor(raw.im[i] / im_slice_)) - first);
        slices[j].emplace_back(raw.mz[i], raw.intensity[i]);
        slices[j - 1].emplace_back(raw.mz[i], raw.intensity[i]);
      }
      for (std::size_t s = 0; s < slices.size(); ++s)
      {
        const auto j = static_cast<double>(first + static_cast<long>(s));
        add(region.window, slices[s], j * im_slice_, (j + 2.0) * im_slice_);
      }
    }
  }

  void PanelSearch::finish()
  {
    if (raw_.empty()) return;
    const auto t0 = std::chrono::steady_clock::now();
    // The pseudo-spectra of the batch, in parallel and in the order of the spectra.
    std::vector<std::vector<Pending>> split(raw_.size());
    std::exception_ptr error = nullptr;
#pragma omp parallel for num_threads(threads_) schedule(dynamic, 4) if (threads_ > 1)
    for (std::ptrdiff_t r = 0; r < static_cast<std::ptrdiff_t>(raw_.size()); ++r)
    {
      try
      {
        split_(raw_[static_cast<std::size_t>(r)], split[static_cast<std::size_t>(r)]);
      }
      catch (...)
      {
#pragma omp critical(OpenDIA_PanelSearch_error)
        { if (!error) error = std::current_exception(); }
      }
    }
    raw_.clear();
    if (error) std::rethrow_exception(error);
    for (auto& pseudo : split)
      for (auto& pending : pseudo) batch_.push_back(std::move(pending));
    for (const auto& pending : batch_) stats_.clusters += pending.lo.size();
    stats_.pseudo_spectra += batch_.size();
    const auto t1 = std::chrono::steady_clock::now();
    stats_.split_seconds += std::chrono::duration<double>(t1 - t0).count();
    if (batch_.empty()) return;
    // The windows of the batch are built here (new ones in parallel), so that the parallel matching only reads them.
    std::vector<std::pair<Window*, std::pair<double, double>>> fresh;
    for (const auto& pending : batch_)
    {
      const auto [it, inserted] = windows_.try_emplace(pending.window);
      if (inserted) fresh.emplace_back(&it->second, pending.window);
    }
    stats_.windows += fresh.size();
#pragma omp parallel for num_threads(threads_) schedule(dynamic, 1) if (threads_ > 1 && fresh.size() > 1)
    for (std::ptrdiff_t f = 0; f < static_cast<std::ptrdiff_t>(fresh.size()); ++f)
    {
      try
      {
        const auto& [window, bounds] = fresh[static_cast<std::size_t>(f)];
        build_(*window, bounds.first, bounds.second);
      }
      catch (...)
      {
#pragma omp critical(OpenDIA_PanelSearch_error)
        { if (!error) error = std::current_exception(); }
      }
    }
    if (error) std::rethrow_exception(error);
    for (const auto& [window, bounds] : fresh)
    {
      stats_.bands += window->bands.size();
      for (const Band& band : window->bands) stats_.index_entries += band.mz.size();
    }
    const auto t2 = std::chrono::steady_clock::now();
    stats_.index_seconds += std::chrono::duration<double>(t2 - t1).count();
    std::vector<const Window*> windows(batch_.size(), nullptr);
    std::size_t widest = 0;
    for (std::size_t i = 0; i < batch_.size(); ++i)
    {
      const Window& window = windows_.at(batch_[i].window);
      if (window.bands.empty()) continue;
      windows[i] = &window;
      widest = std::max(widest, window.members.size());
    }
    const auto count = static_cast<std::ptrdiff_t>(batch_.size());
#pragma omp parallel num_threads(threads_) if (threads_ > 1)
    {
      // Per window member: matched fragments of the current pseudo-spectrum (one byte: a member has at most
      // MAX_FRAGMENTS, and a fragment is counted once as the m/z ranges of the clusters are scanned once).
      std::vector<std::uint8_t> matched(widest, 0);
      std::vector<std::uint32_t> touched;
      std::uint64_t scanned = 0, members = 0;
#pragma omp for schedule(dynamic, 8)
      for (std::ptrdiff_t i = 0; i < count; ++i)
      {
        try
        {
          const Window* window = windows[static_cast<std::size_t>(i)];
          if (window == nullptr) continue;
          const Pending& spectrum = batch_[static_cast<std::size_t>(i)];
          const float* row = binomialRow(pBin(spectrum.p));
          const auto low = static_cast<float>(spectrum.low);
          const auto high = static_cast<float>(spectrum.high);
          for (const Band& band : window->bands)
          {
            // The bands whose library 1/K0 range [key, key + 1) x im_slice is within im_tolerance of the slice.
            if (band.key != ANY_BAND && ((band.key + 1) * im_slice_ < spectrum.im_lower - im_tolerance_ ||
                                         band.key * im_slice_ > spectrum.im_upper + im_tolerance_))
            {
              continue;
            }
            // m/z already scanned in this band: clusters may overlap their neighbour.
            double scanned_to = -std::numeric_limits<double>::infinity();
            for (std::size_t c = 0; c < spectrum.lo.size(); ++c)
            {
              const double from = spectrum.lo[c], to = spectrum.hi[c];
              if (from > band.mz.back()) break;  // clusters ascend
              if (to <= scanned_to) continue;
              // A library fragment within search_ppm of a peak of the cluster (relative to the peak instead of the
              // fragment: the difference is second order in the tolerance).
              auto e = static_cast<std::size_t>(band.bucket[static_cast<std::size_t>(std::max(0.0, from - band.base) / BUCKET_DA)]);
              while (e < band.mz.size() && (band.mz[e] < static_cast<float>(from) || band.mz[e] <= scanned_to)) ++e;
              for (; e < band.mz.size() && band.mz[e] <= to; ++e)
              {
                ++scanned;
                const std::uint32_t local = band.entry[e] >> SLOT_BITS;
                if (matched[local]++ == 0) touched.push_back(local);
              }
              scanned_to = std::max(scanned_to, to);
            }
          }
          // The maxima do not depend on the order of the spectra, so the result does not depend on the threads.
          const auto raise = [](float& slot, float score)
          {
            std::atomic_ref<float> best(slot);
            float current = best.load(std::memory_order_relaxed);
            while (score > current && !best.compare_exchange_weak(current, score, std::memory_order_relaxed)) {}
          };
          float top = -std::numeric_limits<float>::infinity();
          std::uint32_t top_member = UINT32_MAX;
          const bool timed = !rt_lower_.empty();
          const auto rt = static_cast<float>(spectrum.rt);
          for (const std::uint32_t local : touched)
          {
            const auto k = static_cast<std::size_t>(matched[local]);
            const std::uint32_t member = window->members[local];
            // Calibrated: only the members whose RT window holds the spectrum.
            if (k >= MIN_MATCHES && (!timed || !(rt < rt_lower_[member] || rt > rt_upper_[member])))
            {
              // n: the member's fragments inside the m/z range of the pseudo-spectrum (no peak can match the others).
              const auto from = fragment_mz_.begin() + static_cast<std::ptrdiff_t>(offset_[member]);
              const auto to = fragment_mz_.begin() + static_cast<std::ptrdiff_t>(offset_[member + 1]);
              const auto n = static_cast<std::size_t>(std::upper_bound(from, to, high) - std::lower_bound(from, to, low));
              const float score = row[std::max(n, k) * N + k];
              raise(best_[member], score);
              if (timed && score > 0.0f)
              {
                // Score and RT as one value: the larger score wins, then the numerically larger RT.
                const std::uint64_t packed = std::uint64_t{std::bit_cast<std::uint32_t>(score)} << 32 | orderedFloat(rt);
                std::atomic_ref<std::uint64_t> at(best_at_[member]);
                std::uint64_t current = at.load(std::memory_order_relaxed);
                while (packed > current && !at.compare_exchange_weak(current, packed, std::memory_order_relaxed)) {}
              }
              if (score > top || (score == top && member < top_member))
              {
                top = score;
                top_member = member;
              }
            }
            matched[local] = 0;
          }
          members += touched.size();
          touched.clear();
          if (top_member != UINT32_MAX) raise(best_top_[top_member], top);
        }
        catch (...)
        {
#pragma omp critical(OpenDIA_PanelSearch_error)
          { if (!error) error = std::current_exception(); }
        }
      }
      std::atomic_ref<std::uint64_t>(stats_.entries).fetch_add(scanned, std::memory_order_relaxed);
      std::atomic_ref<std::uint64_t>(stats_.members).fetch_add(members, std::memory_order_relaxed);
    }
    batch_.clear();
    stats_.match_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - t2).count();
    if (error) std::rethrow_exception(error);
  }

  PanelSearch::Pairs PanelSearch::panel(std::size_t count) const
  {
    if (!raw_.empty()) throw std::logic_error("PanelSearch::panel before finish()");
    std::vector<std::uint32_t> scored;
    std::vector<float> statistic(pairs_.size());
    for (std::size_t k = 0; k < pairs_.size(); ++k)
    {
      statistic[k] = std::max(best_top_[2 * k], best_top_[2 * k + 1]);
      if (std::isfinite(statistic[k])) scored.push_back(static_cast<std::uint32_t>(k));
    }
    const auto better = [&](std::uint32_t a, std::uint32_t b) { return statistic[a] != statistic[b] ? statistic[a] > statistic[b] : a < b; };
    if (scored.size() > count)
    {
      std::nth_element(scored.begin(), scored.begin() + static_cast<std::ptrdiff_t>(count), scored.end(), better);
      scored.resize(count);
    }
    std::sort(scored.begin(), scored.end());
    Pairs out;
    out.reserve(scored.size());
    for (const auto k : scored) out.push_back(pairs_[k]);
    return out;
  }

  std::size_t PanelSearch::scoredPairs() const
  {
    if (!raw_.empty()) throw std::logic_error("PanelSearch::scoredPairs before finish()");
    std::size_t n = 0;
    for (std::size_t k = 0; k < pairs_.size(); ++k) n += std::isfinite(best_top_[2 * k]) || std::isfinite(best_top_[2 * k + 1]);
    return n;
  }
}
