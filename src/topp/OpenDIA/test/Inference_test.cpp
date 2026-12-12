// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <ipf/Inference.h>

#include <OpenMS/CONCEPT/Exception.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using namespace OpenMS::OpenDIA::IPF;

namespace
{
  void require(bool condition, const std::string& message)
  {
    if (!condition) throw std::runtime_error(message);
  }
  bool near(double a, double b, double tol) { return std::abs(a - b) <= tol; }
  template <class F> bool throws(F f)
  {
    try { f(); }
    catch (const OpenMS::Exception::InvalidParameter&) { return true; }
    return false;
  }
  /// Portable standard normal (Box-Muller on mt19937 words).
  double normal(std::mt19937& rng)
  {
    const double u = (rng() + 0.5) / 4294967296.0, v = (rng() + 0.5) / 4294967296.0;
    return std::sqrt(-2.0 * std::log(u)) * std::cos(6.283185307179586 * v);
  }
  double mean(const std::vector<double>& v) { return std::accumulate(v.begin(), v.end(), 0.0) / static_cast<double>(v.size()); }
}

int main()
{
  try
  {
    // Posteriors.
    const auto p = posteriors(0.2, 2, {{0b01, 0.01}});
    require(near(p[0] + p[1] + p[2], 1.0, 1e-12), "posteriors sum to 1");
    require(p[0] > 0.9 && p[0] > p[1] && p[0] > p[2], "a confident unique ion moves the posterior to its hypothesis");
    const auto none = posteriors(0.2, 2, {});
    require(near(none[2], 0.2, 1e-12) && near(none[0], 0.4, 1e-12) && near(none[1], 0.4, 1e-12), "no ions: the priors");
    const auto shared = posteriors(0.2, 2, {{0b11, 0.01}});
    require(near(shared[0], shared[1], 1e-12) && shared[2] < 0.01, "an ion of all hypotheses only lowers h0");
    const auto absent = posteriors(0.2, 2, {{0b01, 0.999}});
    require(absent[1] > absent[0], "a missing unique ion moves the posterior away from its hypothesis");
    require(posteriors(1.0, 3, {{0b001, 0.5}})[3] > 0.999, "peak-group PEP 1: h0");
    require(throws([] { posteriors(0.5, 0, {}); }) && throws([] { posteriors(0.5, 65, {}); }), "H bounds");
    const auto top = posteriors(0.5, 64, {{std::uint64_t{1} << 63, 0.01}});
    require(near(top[63] / top[0], 99.0, 1e-9), "hypothesis 63 uses the top bit");

    // q-values: sorted PEPs 0.1, 0.2, 0.4 -> running means 0.1, 0.15, 0.2333.
    const auto q = qValuesFromPEP({0.2, 0.1, 0.4});
    require(near(q[0], 0.15, 1e-12) && near(q[1], 0.1, 1e-12) && near(q[2], 0.7 / 3, 1e-12), "q-values");
    require(qValuesFromPEP({}).empty(), "empty q-values");

    // Site probabilities: hypotheses {1}, {1, 2}, {3}; posteriors 0.2, 0.3, 0.1, h0 0.4.
    const auto sites = siteProbabilities({0.2, 0.3, 0.1, 0.4}, {{1}, {1, 2}, {3}});
    require(sites.size() == 3 && sites[0].first == 1 && near(sites[0].second, 0.5 / 0.6, 1e-12), "site 1");
    require(sites[1].first == 2 && near(sites[1].second, 0.3 / 0.6, 1e-12), "site 2");
    require(sites[2].first == 3 && near(sites[2].second, 0.1 / 0.6, 1e-12), "site 3");
    // The denominator is the stored hypothesis mass, not 1 - h0 (float posteriors need not sum to 1).
    const auto unnormalised = siteProbabilities({0.2, 0.2, 0.5}, {{1}, {2}});
    require(near(unnormalised[0].second, 0.5, 1e-12) && near(unnormalised[1].second, 0.5, 1e-12), "site probabilities sum to 1");

    // Ion features.
    Profile det{};
    for (std::size_t i = 0; i < PROFILE_BINS; ++i) det[i] = static_cast<float>(100.0 * std::exp(-0.5 * std::pow((double(i) - 15.0) / 2.5, 2)));
    const auto same = ionFeatures(det, det, 10, 21, 500.0, 2.0 * 7.0, 7.0);
    require(near(same[0], 1.0, 1e-6) && near(same[1], 1.0, 1e-6) && same[2] == 0.0f, "perfect co-elution");
    require(same[7] == 11.0f && near(same[6], 2.0, 1e-6), "points and ppm");
    const auto zero = ionFeatures(Profile{}, det, 10, 21, 500.0, 0.0, 0.0);
    require(zero[0] == 0.0f && zero[2] == float(PROFILE_BINS) && zero[7] == 0.0f && zero[3] == 0.0f, "an ion without signal");
    Profile lagged{};
    for (std::size_t i = 2; i < PROFILE_BINS; ++i) lagged[i] = det[i - 2];
    const auto lag = ionFeatures(lagged, det, 10, 21, 500.0, 0.0, 0.0);
    require(lag[1] > 0.99 && lag[0] < lag[1] && lag[2] == 2.0f, "a 2-bin lag is found by shape");
    // Anti-correlated at every lag: shape keeps -1.
    Profile rising{}, falling{};
    for (std::size_t i = 0; i < 4; ++i) rising[i] = static_cast<float>(i + 1), falling[i] = static_cast<float>(4 - i);
    require(near(ionFeatures(rising, falling, 0, 4, 0.0, 0.0, 0.0, 4)[1], -1.0, 1e-6), "negative shape");
    Profile padded_ion = det, padded_det = det;
    for (std::size_t i = 25; i < PROFILE_BINS; ++i) padded_ion[i] = padded_det[i] = 1e6f;
    require(ionFeatures(padded_ion, padded_det, 10, 21, 500.0, 0.0, 0.0, 25) == ionFeatures(det, det, 10, 21, 500.0, 0.0, 0.0, 25),
            "padding after the valid bins is ignored");
    require(throws([&] { ionFeatures(det, det, 5, 5, 0, 0, 0); }) && throws([&] { ionFeatures(det, det, 0, 26, 0, 0, 0, 25); }),
            "invalid ranges throw");

    // Cross-fitted ion model: two Gaussian clouds, three folds.
    std::mt19937 rng(7);
    const std::size_t rows = 900;
    std::vector<float> x;
    std::vector<std::uint8_t> y, fold;
    for (std::size_t i = 0; i < rows; ++i)
    {
      const bool target = i % 2 == 0;
      for (std::size_t j = 0; j < ION_FEATURES; ++j) x.push_back(static_cast<float>(normal(rng) + (target && j < 3 ? 1.5 : 0.0)));
      y.push_back(target ? 1 : 0);
      fold.push_back(static_cast<std::uint8_t>(i % 3));
    }
    const std::vector<bool> train(rows, true);
    const auto scores = crossFitIonScores(x, y, train, fold, 3, 1.0);
    for (std::uint8_t f = 0; f < 3; ++f)
    {
      std::vector<double> t, n;
      for (std::size_t i = 0; i < rows; ++i)
        if (fold[i] == f) (y[i] ? t : n).push_back(scores[i]);
      require(mean(t) > mean(n) + 1.0, "target ions score above null ions in fold " + std::to_string(f));
    }
    require(crossFitIonScores(x, y, train, fold, 3, 1.0) == scores, "deterministic");
    // Separable data stays finite.
    std::vector<float> sx;
    std::vector<std::uint8_t> sy, sf;
    for (std::size_t i = 0; i < 60; ++i)
    {
      for (std::size_t j = 0; j < ION_FEATURES; ++j) sx.push_back(j == 0 ? (i % 2 ? 5.0f : -5.0f) + 0.01f * float(i) : 0.0f);
      sy.push_back(i % 2);
      sf.push_back(static_cast<std::uint8_t>(i % 2 == 0 ? (i / 2) % 2 : (i / 2) % 2));
    }
    const auto sep = crossFitIonScores(sx, sy, std::vector<bool>(60, true), sf, 2, 1.0);
    for (std::size_t i = 0; i < 60; ++i) require(std::isfinite(sep[i]) && (sy[i] ? sep[i] > 0 : sep[i] < 0), "separable data");
    // A fold whose training rows have one label scores 0.
    const std::vector<std::uint8_t> one_label_fold{0, 0, 1, 1};
    std::vector<float> fx(4 * ION_FEATURES, 0.0f);
    fx[0] = 1.0f, fx[ION_FEATURES] = -1.0f, fx[2 * ION_FEATURES] = 1.0f, fx[3 * ION_FEATURES] = 1.0f;
    const auto one = crossFitIonScores(fx, {1, 0, 1, 1}, std::vector<bool>(4, true), one_label_fold, 2, 1.0);
    require(one[0] == 0.0 && one[1] == 0.0, "rows whose model has one label score 0");
    require(throws([&] { crossFitIonScores(fx, {1, 0, 1}, std::vector<bool>(4, true), one_label_fold, 2); }), "size mismatch throws");
    require(throws([&] { crossFitIonScores(fx, {1, 0, 1, 1}, std::vector<bool>(4, true), {0, 0, 2, 1}, 2); }), "fold index throws");

    // Ion PEPs: half the scores like the null, half far right.
    std::vector<double> null_scores, target_scores;
    for (int i = 0; i < 2000; ++i) null_scores.push_back(normal(rng));
    for (int i = 0; i < 1000; ++i) target_scores.push_back(normal(rng));
    for (int i = 0; i < 1000; ++i) target_scores.push_back(6.0 + normal(rng));
    const auto pep = posteriorErrorProbabilities(target_scores, null_scores);
    std::vector<double> low, high;
    for (int i = 0; i < 1000; ++i) low.push_back(pep[i]), high.push_back(pep[1000 + i]);
    require(mean(low) > 0.8, "null-like scores get a PEP near 1: " + std::to_string(mean(low)));
    require(mean(high) < 0.05, "far-right scores get a PEP near 0: " + std::to_string(mean(high)));
    require(std::all_of(pep.begin(), pep.end(), [](double v) { return v >= 0.0 && v <= 1.0; }), "PEPs in [0, 1]");
    for (std::size_t i = 0; i < target_scores.size(); ++i)
      for (std::size_t j : {std::size_t{0}, std::size_t{1500}})
        if (target_scores[i] > target_scores[j]) require(pep[i] <= pep[j] + 1e-12, "PEP is monotone in the score");
    const auto no_null = posteriorErrorProbabilities(target_scores, {});
    require(std::all_of(no_null.begin(), no_null.end(), [](double v) { return v == 1.0; }), "empty null: PEP 1");
    require(posteriorErrorProbabilities({}, null_scores).empty(), "empty scores");
  }
  catch (const std::exception& e)
  {
    std::cerr << "FAILED: " << e.what() << '\n';
    return 1;
  }
  std::cout << "OpenDIAInference_test passed\n";
  return 0;
}
