// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <workflow/CrossRunRT.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <tuple>

namespace OpenMS::OpenDIA
{
  namespace
  {
    constexpr double NaN = std::numeric_limits<double>::quiet_NaN();
    constexpr float NaN32 = std::numeric_limits<float>::quiet_NaN();

    /// Quantile @p f of sorted @p v with linear interpolation (numpy's default). NaN for an empty @p v.
    double sortedQuantile(const std::vector<double>& v, double f)
    {
      if (v.empty()) return NaN;
      const double pos = f * static_cast<double>(v.size() - 1);
      const std::size_t lo = static_cast<std::size_t>(pos), hi = std::min(lo + 1, v.size() - 1);
      return v[lo] + (pos - static_cast<double>(lo)) * (v[hi] - v[lo]);
    }

    double median(std::vector<double> v)
    {
      std::sort(v.begin(), v.end());
      return sortedQuantile(v, 0.5);
    }

    std::size_t binOf(std::size_t sources)
    {
      std::size_t bin = 0;
      for (std::size_t b = 0; b < CrossRunRT::BIN_LOW.size(); ++b)
        if (sources >= CrossRunRT::BIN_LOW[b]) bin = b;
      return bin;
    }

    /// Ranks of @p v (0-based, ties get their mean rank).
    std::vector<double> ranks(const std::vector<double>& v)
    {
      std::vector<std::size_t> order(v.size());
      for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
      std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return v[a] < v[b]; });
      std::vector<double> r(v.size());
      for (std::size_t i = 0; i < order.size();)
      {
        std::size_t j = i;
        while (j < order.size() && v[order[j]] == v[order[i]]) ++j;
        for (std::size_t k = i; k < j; ++k) r[order[k]] = 0.5 * static_cast<double>(i + j - 1);
        i = j;
      }
      return r;
    }

    /// Spearman correlation of @p x and @p y (Pearson of the ranks). NaN when either is constant.
    double spearman(const std::vector<double>& x, const std::vector<double>& y)
    {
      const auto rx = ranks(x), ry = ranks(y);
      const double m = 0.5 * static_cast<double>(x.size() - 1);
      double sxy = 0.0, sxx = 0.0, syy = 0.0;
      for (std::size_t i = 0; i < rx.size(); ++i)
      {
        sxy += (rx[i] - m) * (ry[i] - m), sxx += (rx[i] - m) * (rx[i] - m), syy += (ry[i] - m) * (ry[i] - m);
      }
      return (sxx > 0.0 && syy > 0.0) ? sxy / std::sqrt(sxx * syy) : NaN;
    }
  }

  IsotonicMap::IsotonicMap(std::vector<std::pair<double, double>> xy)
  {
    std::erase_if(xy, [](const auto& p) { return !std::isfinite(p.first) || !std::isfinite(p.second); });
    if (xy.empty()) return;
    std::sort(xy.begin(), xy.end());
    // Pool equal x (mean y, weight = count), then pool adjacent violators: each block keeps its weighted mean.
    struct Block
    {
      double sum = 0.0, weight = 0.0;
      std::size_t first = 0, last = 0;  // unique x index range [first, last]
    };
    std::vector<double> ux;
    std::vector<Block> blocks;
    for (std::size_t i = 0; i < xy.size();)
    {
      std::size_t j = i;
      double sum = 0.0;
      while (j < xy.size() && xy[j].first == xy[i].first) sum += xy[j++].second;
      const std::size_t u = ux.size();
      ux.push_back(xy[i].first);
      Block block{sum, static_cast<double>(j - i), u, u};
      // Merge while the previous block's mean is above this one's.
      while (!blocks.empty() && blocks.back().sum * block.weight > block.sum * blocks.back().weight)
      {
        block.sum += blocks.back().sum;
        block.weight += blocks.back().weight;
        block.first = blocks.back().first;
        blocks.pop_back();
      }
      blocks.push_back(block);
      i = j;
    }
    x_ = std::move(ux);
    y_.resize(x_.size());
    for (const Block& b : blocks)
      for (std::size_t u = b.first; u <= b.last; ++u) y_[u] = b.sum / b.weight;
  }

  double IsotonicMap::operator()(double x) const
  {
    if (x_.empty() || !std::isfinite(x)) return NaN;
    if (x <= x_.front()) return y_.front();
    if (x >= x_.back()) return y_.back();
    const std::size_t hi = static_cast<std::size_t>(std::upper_bound(x_.begin(), x_.end(), x) - x_.begin());
    const std::size_t lo = hi - 1;
    const double t = (x - x_[lo]) / (x_[hi] - x_[lo]);
    return y_[lo] + t * (y_[hi] - y_[lo]);
  }

  CrossRunAligner::CrossRunAligner(const AnalysisLibrary& lib, const std::vector<const RunResult*>& runs, CrossRunOptions options) :
    lib_(lib), options_(options)
  {
    // sortedQuantile reads v[quantile * (n - 1)]: outside [0, 1] (or NaN) that index is out of range.
    if (!(options_.quantile >= 0.0 && options_.quantile <= 1.0))
      throw std::invalid_argument("CrossRunAligner: quantile must be in [0, 1]");
    if (options_.folds < 2) options_.folds = 2;
    hits_.resize(runs.size());
    const std::size_t np = lib.precursors.size();
    std::vector<std::uint32_t> best;
    for (std::size_t s = 0; s < runs.size(); ++s)
    {
      if (runs[s] == nullptr) continue;
      const auto& windows = runs[s]->windows;
      // Each precursor's best-scored window, kept if it is confident (targets and decoys by the same rule).
      best.assign(np, UINT32_MAX);
      for (std::uint32_t i = 0; i < windows.size(); ++i)
      {
        const auto& w = windows[i];
        if (w.precursor >= np) continue;
        auto& b = best[w.precursor];
        if (b == UINT32_MAX || w.score > windows[b].score) b = i;
      }
      for (std::uint32_t pi = 0; pi < np; ++pi)
      {
        if (best[pi] == UINT32_MAX) continue;
        const auto& w = windows[best[pi]];
        if (!(w.q_value <= options_.q) || !std::isfinite(w.peak.rt_apex)) continue;
        hits_[s].push_back({pi, w.peak.rt_apex, w.peak.fwhm_seconds, w.peak.area});
      }
    }
  }

  CrossRunRT CrossRunAligner::forRun(std::size_t r) const
  {
    CrossRunRT out;
    const std::size_t np = lib_.precursors.size();
    out.centre_s.assign(np, NaN);
    out.window_s.assign(np, 0.0f);
    if (r >= hits_.size() || hits_[r].empty()) return out;
    const auto fold = [&](std::uint32_t pi) { return lib_.precursors[pi].rt_fold % options_.folds; };
    const auto& here = hits_[r];

    // Mapped apex RTs of every precursor confident in another run: (precursor, value, weight).
    std::vector<std::tuple<std::uint32_t, double, double>> mapped;
    std::vector<double> mads;
    for (std::size_t s = 0; s < hits_.size(); ++s)
    {
      if (s == r || hits_[s].empty()) continue;
      // Targets confident in both runs (merge join by precursor), with their areas in both.
      std::vector<std::tuple<std::uint32_t, double, double>> shared;  // (precursor, apex in s, apex in r)
      std::vector<double> area_s, area_r;
      for (std::size_t a = 0, b = 0; a < hits_[s].size() && b < here.size();)
      {
        const std::uint32_t pa = hits_[s][a].precursor, pb = here[b].precursor;
        if (pa < pb) ++a;
        else if (pb < pa) ++b;
        else
        {
          if (!lib_.precursors[pa].decoy)
          {
            shared.emplace_back(pa, hits_[s][a].apex, here[b].apex);
            area_s.push_back(hits_[s][a].area), area_r.push_back(here[b].area);
          }
          ++a, ++b;
        }
      }
      if (shared.size() < options_.min_shared) continue;
      // Runs of different content transfer nothing (NaN, from constant areas, counts as different).
      const double rho = spearman(area_s, area_r);
      out.min_correlation = std::min(out.min_correlation, std::isfinite(rho) ? rho : -1.0);
      if (!(rho >= options_.min_correlation))
      {
        ++out.rejected;
        continue;
      }
      // Cross-fitted maps: map k is fitted without fold k and predicts the precursors of fold k.
      std::vector<IsotonicMap> maps(options_.folds);
      for (std::size_t k = 0; k < options_.folds; ++k)
      {
        std::vector<std::pair<double, double>> train;
        for (const auto& [pi, x, y] : shared)
          if (fold(pi) != k) train.emplace_back(x, y);
        if (train.size() >= 20) maps[k] = IsotonicMap(std::move(train));
      }
      std::vector<double> residual;
      for (const auto& [pi, x, y] : shared)
      {
        const double predicted = maps[fold(pi)](x);
        if (std::isfinite(predicted)) residual.push_back(std::fabs(y - predicted));
      }
      if (residual.empty()) continue;
      const double mad = 1.4826 * median(std::move(residual));
      const double weight = 1.0 / std::pow(std::max(mad, 0.1), 2.0);
      mads.push_back(mad);
      ++out.sources;
      for (const Hit& hit : hits_[s])
      {
        const double predicted = maps[fold(hit.precursor)](hit.apex);
        if (std::isfinite(predicted)) mapped.emplace_back(hit.precursor, predicted, weight);
      }
    }
    if (mapped.empty()) return out;
    out.map_mad_s = median(mads);

    // Own centres: weighted median of the mapped values per precursor; the number of sources sets the window bin.
    std::sort(mapped.begin(), mapped.end());
    std::vector<std::uint8_t> sources(np, 0);
    std::vector<char> own(np, 0);
    for (std::size_t i = 0; i < mapped.size();)
    {
      const std::uint32_t pi = std::get<0>(mapped[i]);
      std::size_t j = i;
      double total = 0.0;
      while (j < mapped.size() && std::get<0>(mapped[j]) == pi) total += std::get<2>(mapped[j++]);
      double cumulative = 0.0;
      for (std::size_t k = i; k < j; ++k)
      {
        cumulative += std::get<2>(mapped[k]);
        if (cumulative >= 0.5 * total)
        {
          out.centre_s[pi] = std::get<1>(mapped[k]);
          break;
        }
      }
      sources[pi] = static_cast<std::uint8_t>(std::min<std::size_t>(j - i, 255));
      own[pi] = 1;
      ++(lib_.precursors[pi].decoy ? out.decoys : out.targets);
      i = j;
    }
    // A pair member without its own centre competes in its partner's RT range, with its partner's window.
    for (std::uint32_t t = 0; t < np; ++t)
    {
      const std::uint32_t d = lib_.precursors[t].decoy_partner;
      if (lib_.precursors[t].decoy || d == UINT32_MAX || d >= np) continue;
      if (own[t] && !own[d])
      {
        out.centre_s[d] = out.centre_s[t], sources[d] = sources[t];
        ++out.partners;
      }
      else if (own[d] && !own[t])
      {
        out.centre_s[t] = out.centre_s[d], sources[t] = sources[d];
        ++out.partners;
      }
    }

    // Window per source-count bin from the targets confident here with their own centre.
    std::array<std::vector<double>, CrossRunRT::BIN_LOW.size()> by_bin;
    std::vector<double> all, fwhm;
    for (const Hit& hit : here)
    {
      if (lib_.precursors[hit.precursor].decoy) continue;
      if (std::isfinite(hit.fwhm) && hit.fwhm > 0.0) fwhm.push_back(hit.fwhm);
      if (!own[hit.precursor]) continue;
      const double e = std::fabs(hit.apex - out.centre_s[hit.precursor]);
      by_bin[binOf(sources[hit.precursor])].push_back(e);
      all.push_back(e);
    }
    out.residual_points = all.size();
    std::sort(all.begin(), all.end());
    out.fwhm_s = fwhm.empty() ? 0.0 : median(std::move(fwhm));
    if (all.size() < options_.min_shared)
    {
      // Too few precursors to size the window: no centres for this run.
      std::fill(out.centre_s.begin(), out.centre_s.end(), NaN);
      out.targets = out.decoys = out.partners = 0;
      return out;
    }
    out.residual_p50_s = sortedQuantile(all, 0.5);
    out.residual_quantile_s = sortedQuantile(all, options_.quantile);
    for (std::size_t b = 0; b < by_bin.size(); ++b)
    {
      auto& v = by_bin[b];
      std::sort(v.begin(), v.end());
      auto& bin = out.bins[b];
      bin.residuals = v.size();
      bin.pooled = v.empty() || v.size() < options_.min_bin;
      bin.p50_s = v.empty() ? NaN : sortedQuantile(v, 0.5);
      bin.quantile_s = bin.pooled ? out.residual_quantile_s : sortedQuantile(v, options_.quantile);
      bin.window_s = bin.quantile_s + out.fwhm_s;
    }
    for (std::uint32_t pi = 0; pi < np; ++pi)
      if (std::isfinite(out.centre_s[pi])) out.window_s[pi] = static_cast<float>(out.bins[binOf(sources[pi])].window_s);
    return out;
  }

  TransferSelection selectTransfers(const AnalysisLibrary& lib, const std::vector<RunWindow>& windows, const CrossRunRT& cross, double q)
  {
    const std::size_t np = lib.precursors.size();
    TransferSelection out;
    out.transferred.assign(np, 0);
    out.take.assign(np, 0);
    std::vector<char> before(np, 0);
    for (const auto& w : windows)
      if (w.precursor < np && w.q_value <= q) before[w.precursor] = 1;
    const auto searchable = [&](std::size_t i) { return lib.precursors[i].has_library_rt && std::isfinite(lib.precursors[i].library_rt); };
    for (std::size_t t = 0; t < np && t < cross.centre_s.size(); ++t)
    {
      const auto& p = lib.precursors[t];
      if (p.decoy || p.decoy_partner >= np || !std::isfinite(cross.centre_s[t]) || before[t]) continue;
      // Without a library RT the search applies no centre: the pass would search that member without an RT filter.
      if (!searchable(t) || !searchable(p.decoy_partner)) continue;
      out.transferred[t] = out.take[t] = out.take[p.decoy_partner] = 1;
      ++out.pairs;
    }
    return out;
  }

  std::size_t applyTransferQ(const AnalysisLibrary& lib, std::vector<RunWindow>& windows, const std::vector<char>& transferred, double q)
  {
    const std::size_t np = lib.precursors.size();
    // Best window (lowest q, then highest score) per precursor. Windows the scorer did not keep (NOT_KEPT) have no q of
    // their own: they cannot make a pair winner.
    std::vector<std::uint32_t> best(np, UINT32_MAX);
    const auto better = [&](std::uint32_t a, std::uint32_t b)
    { return windows[a].q_value < windows[b].q_value || (windows[a].q_value == windows[b].q_value && windows[a].score > windows[b].score); };
    for (std::uint32_t i = 0; i < windows.size(); ++i)
    {
      const std::uint32_t p = windows[i].precursor;
      if (windows[i].score == CrossFitScorer::NOT_KEPT || !std::isfinite(windows[i].score)) continue;
      if (p < np && (best[p] == UINT32_MAX || better(i, best[p]))) best[p] = i;
    }
    // Pair winners of the transferred pairs: (window, target of the pair).
    std::vector<std::pair<std::uint32_t, std::uint32_t>> winners;
    for (std::uint32_t t = 0; t < np; ++t)
    {
      const auto& p = lib.precursors[t];
      const std::uint32_t d = p.decoy_partner;
      if (p.decoy || d >= np || t >= transferred.size() || !transferred[t]) continue;
      const std::uint32_t bt = best[t], bd = best[d];
      if (bt == UINT32_MAX && bd == UINT32_MAX) continue;
      winners.emplace_back(bt == UINT32_MAX || (bd != UINT32_MAX && !better(bt, bd)) ? bd : bt, t);
    }
    std::sort(winners.begin(), winners.end(), [&](const auto& a, const auto& b)
    {
      if (better(a.first, b.first) != better(b.first, a.first)) return better(a.first, b.first);
      return lib.precursors[windows[a.first].precursor].decoy > lib.precursors[windows[b.first].precursor].decoy;
    });
    std::vector<double> subset_q(winners.size());
    double targets = 0.0, decoys = 0.0;
    for (std::size_t i = 0; i < winners.size(); ++i)
    {
      (lib.precursors[windows[winners[i].first].precursor].decoy ? decoys : targets) += 1.0;
      subset_q[i] = std::min(1.0, (decoys + 1.0) / std::max(targets, 1.0));
    }
    for (std::size_t i = subset_q.size(); i-- > 1;) subset_q[i - 1] = std::min(subset_q[i - 1], subset_q[i]);
    // Per transferred target: its pair's subset q (1 when the decoy won).
    std::vector<double> floor_q(np, 0.0);
    std::size_t passed = 0;
    for (std::size_t i = 0; i < winners.size(); ++i)
    {
      const bool target_won = windows[winners[i].first].precursor == winners[i].second;
      floor_q[winners[i].second] = target_won ? subset_q[i] : 1.0;
      passed += target_won && subset_q[i] <= q && windows[winners[i].first].q_value <= q;
    }
    for (auto& w : windows)
      if (w.precursor < np) w.q_value = std::max(w.q_value, floor_q[w.precursor]);
    return passed;
  }

  void mergeTransferred(std::vector<RunWindow>& windows, std::vector<float>& features, const std::vector<std::string>& names,
                        const std::vector<RunWindow>& old_windows, const std::vector<float>& old_features,
                        const std::vector<std::string>& old_names, const std::vector<char>& take,
                        std::vector<RunWindow>* superseded)
  {
    if (superseded) superseded->clear();
    const std::size_t d = names.size(), d_old = old_names.size();
    std::vector<std::size_t> from(d, SIZE_MAX);
    for (std::size_t j = 0; j < d; ++j)
      for (std::size_t k = 0; k < d_old; ++k)
        if (names[j] == old_names[k]) from[j] = k;
    std::vector<RunWindow> w;
    std::vector<float> f;
    w.reserve(windows.size() + old_windows.size());
    f.reserve((windows.size() + old_windows.size()) * d);
    for (std::size_t i = 0; i < windows.size(); ++i)
    {
      if (windows[i].precursor >= take.size() || !take[windows[i].precursor]) continue;
      w.push_back(windows[i]);
      w.back().transferred = true;
      f.insert(f.end(), features.begin() + i * d, features.begin() + (i + 1) * d);
    }
    for (std::size_t i = 0; i < old_windows.size(); ++i)
    {
      if (old_windows[i].precursor < take.size() && take[old_windows[i].precursor])
      {
        if (superseded) superseded->push_back(old_windows[i]);
        continue;
      }
      w.push_back(old_windows[i]);
      for (std::size_t j = 0; j < d; ++j) f.push_back(from[j] == SIZE_MAX ? NaN32 : old_features[i * d_old + from[j]]);
    }
    windows = std::move(w);
    features = std::move(f);
  }
}
