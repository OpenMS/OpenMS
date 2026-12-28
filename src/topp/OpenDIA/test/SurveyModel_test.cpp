// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
// The learned FASTA survey statistic: pair q-values, the logistic fit, the stage-2 features and the learned statistic.

#include <workflow/SurveyModel.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace OpenMS::OpenDIA;
namespace SM = OpenMS::OpenDIA::SurveyModel;

namespace
{
  void require(bool condition, const std::string& message)
  {
    if (!condition)
    {
      std::fprintf(stderr, "FAILED: %s\n", message.c_str());
      throw std::runtime_error(message);
    }
  }

  bool near(double a, double b, double tolerance = 1e-6) { return std::abs(a - b) <= tolerance; }

  /// A library of @p n precursors (no fragments), alternately target and decoy: pair k is precursors 2k and 2k + 1.
  AnalysisLibrary pairLibrary(std::size_t n)
  {
    AnalysisLibrary lib;
    lib.fragment_offset.assign(n + 1, 0);
    for (std::size_t i = 0; i < n; ++i)
    {
      AnalysisLibrary::Precursor p;
      p.decoy = i % 2 == 1;
      p.pair = static_cast<std::uint32_t>(i / 2);
      lib.precursors.push_back(p);
    }
    return lib;
  }
}

int main()
{
  // pairQ: the winner of each pair by decreasing max(target, decoy). A tie goes to the decoy. q is made monotone.
  {
    const auto q = SM::pairQ({5.0, 4.0, 3.0, 2.0, 1.0}, {0.0, 0.0, 3.5, 0.0, 0.0});
    require(q.size() == 5 && q[0] == 0.0 && q[1] == 0.0 && near(q[2], 0.25) && near(q[3], 0.25) && near(q[4], 0.25), "pairQ values");
    const auto tie = SM::pairQ({1.0, 2.0}, {1.0, 0.0});
    require(tie[1] == 0.0 && near(tie[0], 1.0), "pairQ: a tie is a decoy win");
    require(SM::pairQ({}, {}).empty(), "pairQ of no pairs");
  }

  // fitLogistic on a small separable set: every point on its side, a positive slope, a negative slope for a reversed
  // feature and no effect of a constant feature.
  {
    std::vector<double> x, y;
    for (int i = -10; i <= 10; ++i)
    {
      if (i == 0) continue;
      x.push_back(0.1 * i);
      x.push_back(-0.1 * i);
      x.push_back(1.0);
      y.push_back(i > 0 ? 1.0 : 0.0);
    }
    const auto b = SM::fitLogistic(x, y, 3);
    require(b.size() == 4 && b[1] > 0.0 && b[2] < 0.0 && near(b[1], -b[2], 1e-6), "fitLogistic slopes");
    for (std::size_t i = 0; i < y.size(); ++i)
    {
      const double z = b[0] + b[1] * x[3 * i] + b[2] * x[3 * i + 1] + b[3] * x[3 * i + 2];
      require((z > 0.0) == (y[i] > 0.5), "fitLogistic separates the set");
    }
    // An unseparable balanced set: probability 0.5 everywhere (intercept and slope 0).
    const auto flat = SM::fitLogistic({1.0, 1.0, 2.0, 2.0}, {0.0, 1.0, 0.0, 1.0}, 1);
    require(near(flat[0], 0.0, 1e-6) && near(flat[1], 0.0, 1e-6), "fitLogistic of a balanced set");
  }

#ifdef _OPENMP
  // fitLogistic does not depend on the thread count, also for more rows than one block of its sums.
  {
    constexpr std::size_t rows = 20000, d = 5;
    std::mt19937_64 random(7);
    std::vector<double> x, y;
    for (std::size_t i = 0; i < rows; ++i)
    {
      double sum = 0.0;
      for (std::size_t j = 0; j < d; ++j)
      {
        x.push_back(static_cast<double>(random() % 100000) / 25000.0 - 2.0);
        sum += x.back();
      }
      y.push_back(sum + static_cast<double>(random() % 1000) / 250.0 - 2.0 > 0.0 ? 1.0 : 0.0);
    }
    const int original = omp_get_max_threads();
    omp_set_num_threads(1);
    const auto one = SM::fitLogistic(x, y, d);
    for (const int threads : {2, 3, 4, 7})
    {
      omp_set_num_threads(threads);
      require(SM::fitLogistic(x, y, d) == one, "fitLogistic with " + std::to_string(threads) + " threads equals one thread");
    }
    omp_set_num_threads(original);
  }
#endif

  // stage2Features of a synthetic candidate.
  {
    AnalysisLibrary lib;
    AnalysisLibrary::Precursor p;
    lib.precursors.push_back(p);
    // Library order is not m/z order: the slots are by ascending m/z (400, 500, 600, 700 with intensities 4, 9, 1, 0).
    lib.fragments = {{600.0, 1.0, 1}, {400.0, 4.0, 2}, {700.0, 0.0, 3}, {500.0, 9.0, 4}};
    lib.fragment_offset = {0, 4};
    SearchCandidate s1, s2;
    s1.apex_rt_error_seconds = 2.0;
    s1.coelution = 0.7;
    s2.apex_rt_error_seconds = 1.0;
    s2.coelution = 0.8;
    s2.transition_support = 3;
    s2.matched_scans = 9;
    s2.fwhm_seconds = std::exp(1.0) - 1.0;
    s2.peaks_in_window = 1;
    s2.fragment_apex = {16.0f, 36.0f, 4.0f, 0.0f};
    s2.fragment_area = {4.0f, 9.0f, 1.0f, 0.0f};
    s2.im_error = -0.01f;
    s2.ms1_area = {100.0f, 50.0f, 0.0f};
    s2.ms1_apex = 20.0f;
    s2.ms1_correlation = 0.9f;
    const double pair_mass = 1800.0;
    const auto x = SM::stage2Features(lib, 0, s1, s2, 6.0, pair_mass);
    require(x.size() == SM::STAGE2_FEATURES, "15 stage-2 features");
    require(near(x[0], 0.8) && near(x[1], 0.75) && near(x[2], std::log(10.0)) && near(x[3], 0.5) && near(x[4], 1.0) &&
            near(x[5], std::log(2.0)), "peak features");
    require(near(x[6], 1.0) && near(x[7], 1.0) && near(x[8], 1.0) && near(x[9], 1.0), "library fit features");
    require(near(x[10], 0.2), "1/K0 error feature");
    // Isotope shape for lambda 1: (1, 1, 0.5) against (100, 50, 0).
    const double shape = 150.0 / std::sqrt(12500.0 * 2.25);
    require(near(x[11], std::log1p(100.0), 1e-5) && near(x[12], std::log1p(20.0), 1e-5) && near(x[13], 0.9) && near(x[14], shape), "MS1 features");
    // Missing evidence: NaN 1/K0 error is the largest error, NaN MS1 correlation is 0, an RT error past 3 tolerances is 3.
    SearchCandidate empty;
    s1.apex_rt_error_seconds = 100.0;
    const auto none = SM::stage2Features(lib, 0, s1, empty, 6.0, pair_mass);
    require(near(none[3], 3.0) && near(none[10], 1.0) && none[13] == 0.0f && none[14] == 0.0f && none[6] == 0.0f, "features without evidence");
  }

  // learnedSurvey: targets with stage-2 evidence score above decoys and targets without it, every value is a probability,
  // precursors without a stage-2 row get 0.
  {
    const std::size_t pairs = 3000;
    const AnalysisLibrary lib = pairLibrary(2 * pairs);
    std::vector<std::size_t> pair_of(2 * pairs);
    for (std::size_t i = 0; i < pair_of.size(); ++i) pair_of[i] = i / 2;
    std::mt19937_64 rng(3);
    std::normal_distribution<double> noise(0.0, 1.0);
    std::vector<std::uint32_t> precursor;
    std::vector<float> x, s1;
    // Two runs. Pairs below 1500 have a true target, the last 100 pairs have no rows.
    for (int run = 0; run < 2; ++run)
    {
      for (std::uint32_t i = 0; i < 2 * (pairs - 100); ++i)
      {
        const bool real = !lib.precursors[i].decoy && i / 2 < 1500;
        precursor.push_back(i);
        for (std::size_t j = 0; j < SM::STAGE2_FEATURES; ++j) x.push_back(static_cast<float>(noise(rng) + (real && j < 3 ? 2.5 : 0.0)));
        s1.push_back(static_cast<float>((real ? 0.6 : 0.2) + 0.1 * noise(rng)));
      }
    }
    const auto stat = SM::learnedSurvey(lib, pair_of, pairs, precursor, x, s1, [](const std::string&) {});
    require(stat.size() == lib.precursors.size(), "one statistic per precursor");
    double real_mean = 0.0, decoy_mean = 0.0;
    for (std::size_t i = 0; i < stat.size(); ++i)
    {
      require(stat[i] >= 0.0 && stat[i] <= 1.0, "a learned statistic is a probability");
      if (i / 2 >= pairs - 100) require(stat[i] == 0.0, "no rows, statistic 0");
      else if (lib.precursors[i].decoy) decoy_mean += stat[i];
      else if (i / 2 < 1500) real_mean += stat[i];
    }
    real_mean /= 1500.0;
    decoy_mean /= double(pairs - 100);
    require(real_mean > 0.9 && decoy_mean < 0.1, "learned statistic separates targets with evidence from decoys");
    // The same input gives the same statistic.
    require(SM::learnedSurvey(lib, pair_of, pairs, precursor, x, s1, [](const std::string&) {}) == stat, "learnedSurvey is deterministic");
  }
  // An empirical library uses the same survey model. It does not need FASTA preparation.
  {
    const AnalysisLibrary lib = pairLibrary(20);
    std::vector<std::size_t> pair_of(20);
    std::vector<std::uint32_t> precursor;
    std::vector<float> x, s1;
    for (std::size_t i = 0; i < 20; ++i)
    {
      pair_of[i] = i / 2;
      precursor.push_back(static_cast<std::uint32_t>(i));
      x.insert(x.end(), SM::STAGE2_FEATURES, 1.0f);
      s1.push_back(lib.precursors[i].decoy ? 0.1f : 0.9f);
    }
    const auto stat = SM::learnedSurvey(lib, pair_of, 10, precursor, x, s1, [](const std::string&) {});
    require(stat.size() == 20 && std::all_of(stat.begin(), stat.end(), [](double value) { return value >= 0.0 && value <= 1.0; }),
            "empirical library survey scoring");
  }

  return 0;
}
