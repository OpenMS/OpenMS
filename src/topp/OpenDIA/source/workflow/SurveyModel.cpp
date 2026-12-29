// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
#include <workflow/SurveyModel.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <string>

namespace OpenMS::OpenDIA::SurveyModel
{
  PeakEvidence peakEvidence(const AnalysisLibrary& lib, std::uint32_t pi, const SearchCandidate& c)
  {
    PeakEvidence e;
    std::vector<std::pair<double, double>> f;  // (m/z, library intensity) in slot order
    for (std::uint64_t i = lib.fragment_offset[pi]; i < lib.fragment_offset[pi + 1]; ++i)
      f.emplace_back(lib.fragments[i].product_mz, lib.fragments[i].library_intensity);
    std::stable_sort(f.begin(), f.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    e.fragments = std::min<std::size_t>(f.size(), c.fragment_apex.size());
    double ll = 0, aa = 0, la = 0, rr = 0, lr = 0;
    for (std::size_t k = 0; k < e.fragments; ++k)
    {
      const double l = std::sqrt(std::max(0.0, f[k].second)), a = std::sqrt(double(c.fragment_apex[k])), r = std::sqrt(double(c.fragment_area[k]));
      ll += l * l; aa += a * a; la += l * a; rr += r * r; lr += l * r;
    }
    e.cos_apex = ll > 0 && aa > 0 ? la / std::sqrt(ll * aa) : 0.0;
    e.cos_area = ll > 0 && rr > 0 ? lr / std::sqrt(ll * rr) : 0.0;
    std::vector<std::size_t> order(e.fragments);
    for (std::size_t k = 0; k < order.size(); ++k) order[k] = k;
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return f[a].second > f[b].second; });
    for (std::size_t j = 0; j < std::min<std::size_t>(3, order.size()); ++j)
      if (c.fragment_apex[order[j]] > 0) { e.top3_apex += 1; if (j == 0) e.top1_apex = 1; }
    return e;
  }

  std::vector<float> stage2Features(const AnalysisLibrary& lib, std::uint32_t pi, const SearchPeak& s1, const SearchCandidate& s2,
                                    double rt_tolerance_s, double pair_mass)
  {
    const PeakEvidence e = peakEvidence(lib, pi, s2);
    const auto nan0 = [](double v, double fallback) { return std::isfinite(v) ? v : fallback; };
    std::vector<float> x;
    x.push_back(static_cast<float>(s2.coelution));
    x.push_back(static_cast<float>(double(s2.transition_support) / std::max<double>(e.fragments, 1.0)));
    x.push_back(static_cast<float>(std::log1p(double(s2.matched_scans))));
    x.push_back(static_cast<float>(std::min(nan0(std::abs(s1.apex_rt_error_seconds + s2.apex_rt_error_seconds) / rt_tolerance_s, 3.0), 3.0)));
    x.push_back(static_cast<float>(std::log1p(std::max(nan0(s2.fwhm_seconds, 0.0), 0.0))));
    x.push_back(static_cast<float>(std::log1p(double(s2.peaks_in_window))));
    x.push_back(static_cast<float>(nan0(e.cos_apex, 0.0)));
    x.push_back(static_cast<float>(nan0(e.cos_area, 0.0)));
    x.push_back(static_cast<float>(e.top3_apex / 3.0));
    x.push_back(static_cast<float>(e.top1_apex));
    x.push_back(static_cast<float>(nan0(std::min(std::abs(double(s2.im_error)), 0.05) / 0.05, 1.0)));
    // MS1: M0..M2 areas, the M0 apex, the M0 correlation with the fragment trace, the isotope shape.
    const double m0 = std::max(nan0(s2.ms1_area[0], 0.0), 0.0), m1 = std::max(nan0(s2.ms1_area[1], 0.0), 0.0), m2 = std::max(nan0(s2.ms1_area[2], 0.0), 0.0);
    x.push_back(static_cast<float>(std::log1p(m0)));
    x.push_back(static_cast<float>(std::log1p(std::max(nan0(s2.ms1_apex, 0.0), 0.0))));
    x.push_back(static_cast<float>(nan0(s2.ms1_correlation, 0.0)));
    // Cosine of M0..M2 with the averagine-like Poisson shape of the pair mass.
    const double lam = pair_mass / 1800.0, e0 = 1.0, e1 = lam, e2 = lam * lam / 2.0;
    const double num = m0 * e0 + m1 * e1 + m2 * e2, den = std::sqrt((m0 * m0 + m1 * m1 + m2 * m2) * (e0 * e0 + e1 * e1 + e2 * e2));
    x.push_back(static_cast<float>(den > 0.0 ? num / den : 0.0));
    return x;
  }

  std::vector<double> fitLogistic(const std::vector<double>& x, const std::vector<double>& y, std::size_t d, double l2, int steps)
  {
    // Sums over blocks of a fixed size, added in block order: the result does not depend on the thread count.
    constexpr std::size_t BLOCK = 4096;
    const std::size_t n = y.size(), m = d + 1, blocks = (n + BLOCK - 1) / BLOCK;
    // Per block: gradient (m), Hessian (m x m) and the current row (m). The gap keeps the blocks on separate cache lines.
    const std::size_t stride = m * (m + 2) + 16;
    std::vector<double> b(m, 0.0);
    for (int step = 0; step < steps; ++step)
    {
      // Allocated before the loop: an exception must not leave an OpenMP loop.
      std::vector<double> sums(blocks * stride, 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
      for (std::ptrdiff_t t = 0; t < static_cast<std::ptrdiff_t>(blocks); ++t)
      {
        const std::size_t first = BLOCK * static_cast<std::size_t>(t), last = std::min(n, first + BLOCK);
        double* gt = &sums[static_cast<std::size_t>(t) * stride];
        double* ht = gt + m;
        double* row = ht + m * m;
        for (std::size_t i = first; i < last; ++i)
        {
          row[0] = 1.0;
          for (std::size_t j = 0; j < d; ++j) row[j + 1] = x[i * d + j];
          double z = 0.0;
          for (std::size_t j = 0; j < m; ++j) z += row[j] * b[j];
          const double p = 1.0 / (1.0 + std::exp(-std::clamp(z, -30.0, 30.0))), w = p * (1.0 - p), r = p - y[i];
          for (std::size_t j = 0; j < m; ++j)
          {
            gt[j] += row[j] * r;
            for (std::size_t k = 0; k <= j; ++k) ht[j * m + k] += row[j] * row[k] * w;
          }
        }
      }
      std::vector<double> g(m, 0.0), h(m * m, 0.0);
      for (std::size_t t = 0; t < blocks; ++t)
        for (std::size_t j = 0; j < m * m; ++j) { h[j] += sums[t * stride + m + j]; if (j < m) g[j] += sums[t * stride + j]; }
      for (std::size_t j = 0; j < m; ++j)
      {
        g[j] = g[j] / double(n) + (j > 0 ? l2 * b[j] : 0.0);
        for (std::size_t k = 0; k <= j; ++k) h[j * m + k] = h[k * m + j] = h[j * m + k] / double(n) + (j == k && j > 0 ? l2 : 0.0);
      }
      // Solve h s = g (Gaussian elimination with partial pivoting).
      std::vector<double> a = h, s = g;
      for (std::size_t c = 0; c < m; ++c)
      {
        std::size_t pivot = c;
        for (std::size_t r = c + 1; r < m; ++r) if (std::abs(a[r * m + c]) > std::abs(a[pivot * m + c])) pivot = r;
        if (a[pivot * m + c] == 0.0) continue;
        if (pivot != c) { for (std::size_t k = 0; k < m; ++k) std::swap(a[c * m + k], a[pivot * m + k]); std::swap(s[c], s[pivot]); }
        for (std::size_t r = c + 1; r < m; ++r)
        {
          const double f = a[r * m + c] / a[c * m + c];
          for (std::size_t k = c; k < m; ++k) a[r * m + k] -= f * a[c * m + k];
          s[r] -= f * s[c];
        }
      }
      for (std::size_t c = m; c-- > 0;)
      {
        if (a[c * m + c] == 0.0) { s[c] = 0.0; continue; }
        for (std::size_t k = c + 1; k < m; ++k) s[c] -= a[c * m + k] * s[k];
        s[c] /= a[c * m + c];
      }
      double largest = 0.0;
      for (std::size_t j = 0; j < m; ++j) { b[j] -= s[j]; largest = std::max(largest, std::abs(s[j])); }
      if (largest < 1e-6) break;
    }
    return b;
  }

  std::vector<double> pairMasses(const AnalysisLibrary& lib, const std::vector<std::size_t>& pair_of, std::size_t pairs)
  {
    std::vector<double> mass(pairs, 0.0);
    for (std::size_t i = 0; i < lib.precursors.size(); ++i)
      if (!lib.precursors[i].decoy) mass[pair_of[i]] = (lib.precursors[i].mz - 1.007276) * lib.precursors[i].charge;
    return mass;
  }

  std::vector<double> pairQ(const std::vector<double>& target, const std::vector<double>& decoy)
  {
    const std::size_t n = target.size();
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return std::max(target[a], decoy[a]) > std::max(target[b], decoy[b]); });
    std::vector<double> ratio(n), q(n, 1.0);
    double t = 0, d = 0;
    for (std::size_t i = 0; i < n; ++i)
    {
      if (target[order[i]] > decoy[order[i]]) ++t; else ++d;
      ratio[i] = d / std::max(t, 1.0);
    }
    double low = std::numeric_limits<double>::infinity();
    for (std::size_t i = n; i-- > 0;) { low = std::min(low, ratio[i]); q[order[i]] = low; }
    return q;
  }

  std::vector<double> learnedSurvey(const AnalysisLibrary& lib, const std::vector<std::size_t>& pair_of, std::size_t pairs,
                                    const std::vector<std::uint32_t>& precursor, const std::vector<float>& x, const std::vector<float>& s1,
                                    const std::function<void(const std::string&)>& say, std::vector<double>* row_score)
  {
    const std::size_t d = STAGE2_FEATURES;
    const std::size_t np = lib.precursors.size(), n = precursor.size();
    std::vector<double> stat(np, 0.0);
    std::vector<std::size_t> best_row(np, SIZE_MAX);
    const auto reduce = [&](const std::vector<double>& score)
    {
      std::fill(stat.begin(), stat.end(), 0.0);
      std::fill(best_row.begin(), best_row.end(), SIZE_MAX);
      for (std::size_t r = 0; r < n; ++r)
      {
        const std::uint32_t p = precursor[r];
        if (best_row[p] == SIZE_MAX || score[r] >= stat[p]) stat[p] = std::max(stat[p], score[r]), best_row[p] = r;
      }
    };
    std::vector<double> score(s1.begin(), s1.end());
    if (row_score) *row_score = score;
    reduce(score);
    std::vector<double> coef;
    for (int round = 0; round < 2; ++round)
    {
      std::vector<double> target(pairs, 0.0), decoy(pairs, 0.0);
      for (std::size_t i = 0; i < np; ++i) (lib.precursors[i].decoy ? decoy : target)[pair_of[i]] = stat[i];
      const std::vector<double> q = pairQ(target, decoy);
      std::vector<double> next(n, 0.0);
      std::size_t positives_total = 0;
      // Training rows of each fold: the best rows of the other two folds.
      std::array<std::vector<std::size_t>, 3> fold_pos, fold_neg;
      for (std::size_t fold = 0; fold < 3; ++fold)
      {
        std::vector<std::size_t>& pos = fold_pos[fold];
        std::vector<std::size_t>& neg = fold_neg[fold];
        for (std::size_t i = 0; i < np; ++i)
        {
          if (pair_of[i] % 3 == fold || !(stat[i] > 0.0) || best_row[i] == SIZE_MAX) continue;
          if (lib.precursors[i].decoy) neg.push_back(best_row[i]);
          else if (q[pair_of[i]] <= 0.01) pos.push_back(best_row[i]);
        }
        const std::size_t keep = std::min(neg.size(), std::max<std::size_t>(3 * pos.size(), 200000));
        std::mt19937_64 rng(fold);
        for (std::size_t k = 0; k < keep; ++k) std::swap(neg[k], neg[k + std::uniform_int_distribution<std::size_t>(0, neg.size() - 1 - k)(rng)]);
        neg.resize(keep);
        positives_total += pos.size();
      }
      // A fold without training rows has no model: keep the statistic of the previous round (stage 1 before the
      // first round) for every pair, so that all pairs stay on one scale.
      bool trainable = true;
      for (std::size_t fold = 0; fold < 3; ++fold) trainable = trainable && !fold_pos[fold].empty() && !fold_neg[fold].empty();
      if (!trainable)
      {
        say("FASTA survey: learned round " + std::to_string(round + 1) + " skipped, a fold has no training rows");
        break;
      }
      for (std::size_t fold = 0; fold < 3; ++fold)
      {
        const std::vector<std::size_t>& pos = fold_pos[fold];
        const std::vector<std::size_t>& neg = fold_neg[fold];
        const std::size_t m = pos.size() + neg.size();
        std::vector<double> mu(d, 0.0), sd(d, 0.0), xs(m * d), y(m, 0.0);
        for (std::size_t k = 0; k < m; ++k)
        {
          const std::size_t r = k < pos.size() ? pos[k] : neg[k - pos.size()];
          y[k] = k < pos.size() ? 1.0 : 0.0;
          for (std::size_t j = 0; j < d; ++j) mu[j] += x[r * d + j];
        }
        for (std::size_t j = 0; j < d; ++j) mu[j] /= std::max<double>(double(m), 1.0);
        for (std::size_t k = 0; k < m; ++k)
        {
          const std::size_t r = k < pos.size() ? pos[k] : neg[k - pos.size()];
          for (std::size_t j = 0; j < d; ++j) sd[j] += (x[r * d + j] - mu[j]) * (x[r * d + j] - mu[j]);
        }
        for (std::size_t j = 0; j < d; ++j) sd[j] = std::sqrt(sd[j] / std::max<double>(double(m), 1.0)) + 1e-9;
        for (std::size_t k = 0; k < m; ++k)
        {
          const std::size_t r = k < pos.size() ? pos[k] : neg[k - pos.size()];
          for (std::size_t j = 0; j < d; ++j) xs[k * d + j] = (x[r * d + j] - mu[j]) / sd[j];
        }
        coef = fitLogistic(xs, y, d);
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 65536)
#endif
        for (std::ptrdiff_t r = 0; r < static_cast<std::ptrdiff_t>(n); ++r)
        {
          const std::size_t row = static_cast<std::size_t>(r);
          if (pair_of[precursor[row]] % 3 != fold) continue;
          double z = coef[0];
          for (std::size_t j = 0; j < d; ++j) z += coef[j + 1] * (x[row * d + j] - mu[j]) / sd[j];
          next[row] = 1.0 / (1.0 + std::exp(-std::clamp(z, -30.0, 30.0)));
        }
      }
      reduce(next);
      if (row_score) *row_score = next;
      say("FASTA survey: learned round " + std::to_string(round + 1) + " rows=" + std::to_string(n) + " positives=" + std::to_string(positives_total));
    }
    std::string text;
    for (const double c : coef) text += " " + std::to_string(c);
    say("FASTA survey: learned coefficients (last fold):" + text);
    return stat;
  }
}
