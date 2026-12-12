// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <ipf/Inference.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/MATH/STATISTICS/MultipleTesting.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <stdexcept>

namespace OpenMS::OpenDIA::IPF
{
  namespace
  {
    using Math::MultipleTesting;

    // As EntityInference: PyProphet's np.arange(0.1, 0.5, 0.05) in binary64, probit lfdr adj 1.5, eps 1e-8.
    const std::vector<double> PI0_LAMBDA{0.1, 0.15000000000000002, 0.20000000000000004, 0.25000000000000006,
                                         0.30000000000000004, 0.3500000000000001, 0.40000000000000013, 0.45000000000000007};
    constexpr double LFDR_ADJ = 1.5;
    constexpr double LFDR_EPS = 1e-8;
    constexpr double SD_MIN = 1e-12;

    [[noreturn]] void invalid(const char* message)
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, message);
    }

    double value(const Profile& p, std::size_t i) { return std::isfinite(p[i]) ? std::max(0.0, static_cast<double>(p[i])) : 0.0; }

    /// Pearson correlation of a[i] and b[i + lag] for i in [lo, hi); 0 if either is constant or fewer than 2 bins.
    double pearson(const Profile& a, const Profile& b, std::ptrdiff_t lo, std::ptrdiff_t hi, std::ptrdiff_t lag)
    {
      if (hi - lo < 2) return 0.0;
      double ma = 0.0, mb = 0.0;
      for (auto i = lo; i < hi; ++i) ma += value(a, i), mb += value(b, i + lag);
      ma /= hi - lo;
      mb /= hi - lo;
      double sab = 0.0, saa = 0.0, sbb = 0.0;
      for (auto i = lo; i < hi; ++i)
      {
        const double da = value(a, i) - ma, db = value(b, i + lag) - mb;
        sab += da * db, saa += da * da, sbb += db * db;
      }
      return saa > 0.0 && sbb > 0.0 ? sab / std::sqrt(saa * sbb) : 0.0;
    }
  }

  const std::array<const char*, ION_FEATURES>& ionFeatureNames()
  {
    static const std::array<const char*, ION_FEATURES> names{"coelution", "shape", "apex_shift", "log_area", "area_ratio", "sn", "ppm", "points"};
    return names;
  }

  IonFeatures ionFeatures(const Profile& ion, const Profile& detection, std::size_t begin, std::size_t end,
                          double detection_fragment_area, double ppm_weighted_sum, double ppm_weight, std::size_t bins)
  {
    if (!(begin < end && end <= bins && bins <= PROFILE_BINS)) invalid("ionFeatures: need begin < end <= bins <= PROFILE_BINS");
    const auto b = static_cast<std::ptrdiff_t>(begin), e = static_cast<std::ptrdiff_t>(end), n = static_cast<std::ptrdiff_t>(bins);
    IonFeatures f{};
    f[0] = static_cast<float>(pearson(ion, detection, b, e, 0));
    // shape: ion bins i in [b, e) against detection bins i + lag, both inside the boundaries and the valid bins. The
    // largest correlation over the lags, so -1 when every lag is anti-correlated (lag 0 is one of them).
    double shape = -1.0;
    for (std::ptrdiff_t lag = -2; lag <= 2; ++lag)
      shape = std::max(shape, pearson(ion, detection, std::max(b, b - lag), std::min({e, e - lag, n - lag}), lag));
    f[1] = static_cast<float>(shape);
    double area = 0.0, ion_max = 0.0, det_max = 0.0;
    std::size_t ion_at = begin, det_at = begin, points = 0;
    for (std::size_t i = begin; i < end; ++i)
    {
      const double x = value(ion, i), y = value(detection, i);
      area += x;
      if (x > 0.0) ++points;
      if (x > ion_max) ion_max = x, ion_at = i;
      if (y > det_max) det_max = y, det_at = i;
    }
    double outside = 0.0;
    for (std::size_t i = 0; i < bins; ++i)
      if (i < begin || i >= end) outside += value(ion, i);
    const std::size_t n_out = bins - (end - begin);
    const double detection_area = std::isfinite(detection_fragment_area) ? std::max(0.0, detection_fragment_area) : 0.0;
    f[2] = ion_max > 0.0 ? static_cast<float>(ion_at > det_at ? ion_at - det_at : det_at - ion_at) : static_cast<float>(PROFILE_BINS);
    f[3] = static_cast<float>(std::log10(area + 1.0));
    f[4] = static_cast<float>(std::log10((area + 1.0) / (detection_area + 1.0)));
    f[5] = static_cast<float>(std::log10((area / static_cast<double>(end - begin) + 1.0) / ((n_out ? outside / n_out : 0.0) + 1.0)));
    f[6] = ppm_weight > 0.0 && std::isfinite(ppm_weighted_sum / ppm_weight) ? static_cast<float>(std::abs(ppm_weighted_sum / ppm_weight)) : 0.0f;
    f[7] = static_cast<float>(points);
    return f;
  }

  std::vector<double> crossFitIonScores(const std::vector<float>& features, const std::vector<std::uint8_t>& labels,
                                        const std::vector<bool>& train, const std::vector<std::uint8_t>& fold,
                                        std::size_t folds, double l2)
  {
    constexpr std::size_t D = ION_FEATURES;
    const std::size_t n = labels.size();
    if (features.size() != n * D || train.size() != n || fold.size() != n) invalid("crossFitIonScores: inconsistent sizes");
    if (folds < 2) invalid("crossFitIonScores: folds must be >= 2");
    if (!(l2 >= 0.0)) invalid("crossFitIonScores: l2 must be >= 0");
    for (auto f : fold)
      if (f >= folds) invalid("crossFitIonScores: fold index >= folds");
    const auto x = [&](std::size_t row, std::size_t j)
    {
      const double v = features[row * D + j];
      return std::isfinite(v) ? v : 0.0;
    };

    std::vector<double> out(n, 0.0);
    for (std::size_t test = 0; test < folds; ++test)
    {
      std::vector<std::size_t> rows;
      bool pos = false, neg = false;
      for (std::size_t i = 0; i < n; ++i)
        if (train[i] && fold[i] != test) rows.push_back(i), (labels[i] ? pos : neg) = true;
      if (!pos || !neg) continue;  // rows of this fold keep score 0

      std::array<double, D> mean{}, sd{};
      for (std::size_t i : rows)
        for (std::size_t j = 0; j < D; ++j) mean[j] += x(i, j);
      for (auto& m : mean) m /= static_cast<double>(rows.size());
      for (std::size_t i : rows)
        for (std::size_t j = 0; j < D; ++j) sd[j] += (x(i, j) - mean[j]) * (x(i, j) - mean[j]);
      for (auto& s : sd) s = std::sqrt(s / static_cast<double>(rows.size()));
      const auto z = [&](std::size_t i, std::size_t j) { return sd[j] > SD_MIN ? (x(i, j) - mean[j]) / sd[j] : 0.0; };

      // Newton (IRLS) on the full Hessian; ridge on the weights only. Solved by Gaussian elimination (D + 1 small).
      constexpr std::size_t K = D + 1;
      std::array<double, K> w{};
      for (int iter = 0; iter < 50; ++iter)
      {
        std::array<double, K> grad{};
        std::array<std::array<double, K>, K> hess{};
        for (std::size_t i : rows)
        {
          std::array<double, K> v{};
          v[0] = 1.0;
          for (std::size_t j = 0; j < D; ++j) v[j + 1] = z(i, j);
          double eta = 0.0;
          for (std::size_t k = 0; k < K; ++k) eta += w[k] * v[k];
          const double p = 1.0 / (1.0 + std::exp(-std::clamp(eta, -40.0, 40.0)));
          const double r = (labels[i] ? 1.0 : 0.0) - p, q = std::max(p * (1.0 - p), 1e-10);
          for (std::size_t a = 0; a < K; ++a)
          {
            grad[a] += r * v[a];
            for (std::size_t c = 0; c < K; ++c) hess[a][c] += q * v[a] * v[c];
          }
        }
        for (std::size_t k = 1; k < K; ++k)
        {
          grad[k] -= l2 * w[k];
          hess[k][k] += l2;
        }
        for (std::size_t k = 0; k < K; ++k) hess[k][k] += 1e-9;  // features ignored (sd 0) keep a solvable system
        // Solve hess * step = grad (partial pivoting).
        std::array<double, K> step = grad;
        auto m = hess;
        for (std::size_t c = 0; c < K; ++c)
        {
          std::size_t piv = c;
          for (std::size_t r = c + 1; r < K; ++r)
            if (std::abs(m[r][c]) > std::abs(m[piv][c])) piv = r;
          std::swap(m[c], m[piv]);
          std::swap(step[c], step[piv]);
          if (std::abs(m[c][c]) < 1e-300) continue;
          for (std::size_t r = c + 1; r < K; ++r)
          {
            const double factor = m[r][c] / m[c][c];
            for (std::size_t k = c; k < K; ++k) m[r][k] -= factor * m[c][k];
            step[r] -= factor * step[c];
          }
        }
        for (std::size_t c = K; c-- > 0;)
        {
          double s = step[c];
          for (std::size_t k = c + 1; k < K; ++k) s -= m[c][k] * step[k];
          step[c] = std::abs(m[c][c]) < 1e-300 ? 0.0 : s / m[c][c];
        }
        double largest = 0.0;
        for (std::size_t k = 0; k < K; ++k) w[k] += step[k], largest = std::max(largest, std::abs(step[k]));
        if (largest < 1e-8) break;
      }
      for (std::size_t i = 0; i < n; ++i)
      {
        if (fold[i] != test) continue;
        double eta = w[0];
        for (std::size_t j = 0; j < D; ++j) eta += w[j + 1] * z(i, j);
        out[i] = eta;
      }
    }
    return out;
  }

  std::vector<double> posteriorErrorProbabilities(const std::vector<double>& scores, const std::vector<double>& null)
  {
    std::vector<double> out(scores.size(), 1.0);
    std::vector<double> sorted, sorted_null;
    for (double s : scores)
      if (std::isfinite(s)) sorted.push_back(s);
    for (double s : null)
      if (std::isfinite(s)) sorted_null.push_back(s);
    // The probit local-FDR density needs a bandwidth, so at least two scores (as EntityInference).
    if (sorted.size() < 2 || sorted_null.empty()) return out;
    std::sort(sorted.begin(), sorted.end());
    std::sort(sorted_null.begin(), sorted_null.end());
    std::vector<double> pep;
    try
    {
      const std::vector<double> p = MultipleTesting::pEmp(sorted, sorted_null);
      const double pi0 = MultipleTesting::pi0Est(p, PI0_LAMBDA, MultipleTesting::Pi0Method::Bootstrap, 3, false, 0.001, true).pi0;
      if (!(pi0 > 0.0)) return out;
      pep = MultipleTesting::lfdr(p, pi0, true, true, MultipleTesting::LfdrTransform::Probit, LFDR_ADJ, LFDR_EPS);
    }
    catch (const std::invalid_argument&)
    {
      return out;  // not estimable (e.g. all scores tied)
    }
    for (std::size_t i = 0; i < scores.size(); ++i)
    {
      if (!std::isfinite(scores[i])) continue;
      const auto at = static_cast<std::size_t>(std::lower_bound(sorted.begin(), sorted.end(), scores[i]) - sorted.begin());
      const double v = pep[at];
      out[i] = std::isfinite(v) ? std::clamp(v, 0.0, 1.0) : 1.0;
    }
    return out;
  }

  std::vector<double> posteriors(double peakgroup_pep, std::size_t hypotheses, const std::vector<IonEvidence>& ions)
  {
    if (hypotheses == 0 || hypotheses > 64) invalid("posteriors: the number of hypotheses must be 1..64");
    const std::size_t H = hypotheses;
    const double pg = std::clamp(std::isfinite(peakgroup_pep) ? peakgroup_pep : 1.0, 1e-6, 1.0 - 1e-6);
    std::vector<double> log_post(H + 1, std::log((1.0 - pg) / static_cast<double>(H)));
    log_post[H] = std::log(pg);
    for (const IonEvidence& ion : ions)
    {
      const double p = std::clamp(std::isfinite(ion.pep) ? ion.pep : 1.0, 1e-6, 1.0 - 1e-6);
      const double present = std::log(1.0 - p), absent = std::log(p);
      for (std::size_t h = 0; h < H; ++h) log_post[h] += (ion.support >> h & 1u) ? present : absent;
      log_post[H] += absent;
    }
    const double top = *std::max_element(log_post.begin(), log_post.end());
    double sum = 0.0;
    for (double& v : log_post) sum += (v = std::exp(v - top));
    for (double& v : log_post) v /= sum;
    return log_post;
  }

  std::vector<double> qValuesFromPEP(const std::vector<double>& pep)
  {
    std::vector<std::size_t> order(pep.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return pep[a] < pep[b]; });
    std::vector<double> sorted_q(pep.size());
    double sum = 0.0;
    for (std::size_t k = 0; k < order.size(); ++k) sorted_q[k] = (sum += pep[order[k]]) / static_cast<double>(k + 1);
    for (std::size_t k = sorted_q.size(); k-- > 1;) sorted_q[k - 1] = std::min(sorted_q[k - 1], sorted_q[k]);
    std::vector<double> q(pep.size());
    for (std::size_t k = 0; k < order.size(); ++k) q[order[k]] = sorted_q[k];
    return q;
  }

  std::vector<std::pair<std::uint16_t, double>> siteProbabilities(const std::vector<double>& post,
                                                                  const std::vector<std::vector<std::uint16_t>>& sites)
  {
    std::map<std::uint16_t, double> probability;
    // The non-null mass as the sum of the stored hypothesis posteriors (not 1 - h0: the posteriors are float).
    double denom = 0.0;
    for (std::size_t h = 0; h + 1 < post.size(); ++h) denom += post[h];
    for (std::size_t h = 0; h < sites.size() && h + 1 < post.size(); ++h)
      for (std::uint16_t position : sites[h]) probability[position] += denom > 0.0 ? post[h] / denom : 0.0;
    return {probability.begin(), probability.end()};
  }
}
