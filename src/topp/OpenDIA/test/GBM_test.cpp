// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include "TestHelpers.h"

#include <scoring/GBM.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <exception>
#include <iostream>
#include <numeric>
#include <random>

using namespace OpenMS::OpenDIA;

namespace
{
  using OpenMS::OpenDIA::Test::check;
  using OpenMS::OpenDIA::Test::failures;

  double auc(const std::vector<double>& s, const std::vector<std::uint8_t>& y)
  {
    std::vector<std::size_t> o(s.size());
    std::iota(o.begin(), o.end(), 0);
    std::sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return s[a] < s[b]; });
    double rank_sum = 0.0, np = 0.0;
    for (std::size_t i = 0; i < o.size(); ++i)
      if (y[o[i]])
      {
        rank_sum += static_cast<double>(i + 1);
        np += 1.0;
      }
    const double nn = static_cast<double>(s.size()) - np;
    return (rank_sum - np * (np + 1.0) / 2.0) / (np * nn);
  }

  float nextNoise(std::mt19937_64& rng)
  {
    constexpr double scale = 1.0 / 9007199254740992.0; // 2^53
    return static_cast<float>(2.0 * static_cast<double>(rng() >> 11) * scale - 1.0);
  }

  struct Problem
  {
    std::size_t d = 0;
    std::vector<float> x;
    std::vector<std::uint8_t> y;
    std::vector<double> w;
  };

  // Nonlinear separable problem: y = 1 iff x0 * x1 > 0 or x2 > 1.5, plus noise features.
  Problem makeProblem(std::size_t n, std::size_t d, unsigned seed)
  {
    Problem p;
    p.d = d;
    p.x.resize(n * d);
    p.y.resize(n);
    p.w.assign(n, 1.0);
    std::mt19937_64 rng(seed);
    for (std::size_t i = 0; i < n; ++i)
    {
      for (std::size_t j = 0; j < d; ++j) p.x[i * d + j] = nextNoise(rng);
      p.y[i] = (p.x[i * d] * p.x[i * d + 1] > 0.0f) || p.x[i * d + 2] > 1.5f;
    }
    return p;
  }
}

int main()
{
  // (a) Separable synthetic problem.
  {
    const std::size_t n = 20000;
    auto p = makeProblem(n, 8, 1);
    std::vector<std::uint32_t> tr, va, te;
    for (std::uint32_t i = 0; i < n; ++i) (i % 10 < 7 ? tr : i % 10 < 8 ? va : te).push_back(i);
    HistGBM m;
    HistGBM::Options o;
    o.threads = 2;
    m.fit(p.x.data(), p.d, tr, va, p.y, p.w, o);
    std::vector<double> s;
    std::vector<std::uint8_t> y;
    for (auto i : te)
    {
      s.push_back(m.predict(p.x.data() + i * p.d));
      y.push_back(p.y[i]);
    }
    const double a = auc(s, y);
    std::cout << "separable AUC " << a << " trees " << m.trees().size() << '\n';
    check(a > 0.99, "separable AUC > 0.99");
  }

  // (b) Thread-count independence.
  {
    const std::size_t n = 30000;
    auto p = makeProblem(n, 12, 2);
    for (std::size_t i = 0; i < n; ++i) p.w[i] = p.y[i] ? 2.5 : 1.0;
    std::vector<std::uint32_t> tr, va;
    for (std::uint32_t i = 0; i < n; ++i) (i % 10 ? tr : va).push_back(i);
    HistGBM a, b;
    HistGBM::Options o;
    o.max_iter = 60;
    o.threads = 1;
    a.fit(p.x.data(), p.d, tr, va, p.y, p.w, o);
    o.threads = 4;
    b.fit(p.x.data(), p.d, tr, va, p.y, p.w, o);
    bool same = a.trees().size() == b.trees().size() && a.init == b.init;
    for (std::size_t t = 0; same && t < a.trees().size(); ++t)
    {
      same = a.trees()[t].size() == b.trees()[t].size();
      for (std::size_t k = 0; same && k < a.trees()[t].size(); ++k)
      {
        const auto& x = a.trees()[t][k];
        const auto& y = b.trees()[t][k];
        same = x.feature == y.feature && x.threshold == y.threshold && x.left == y.left && x.right == y.right && x.value == y.value;
      }
    }
    check(same, "identical tree nodes for threads 1 and 4");
    // Class weights (label 1: 2.5, label 0: 1.0) give the model of the equal weight vector.
    HistGBM c;
    o.threads = 3;
    c.fit(p.x.data(), p.d, tr, va, p.y, 2.5, 1.0, o);
    same = a.trees().size() == c.trees().size() && a.init == c.init;
    for (std::size_t t = 0; same && t < a.trees().size(); ++t)
    {
      same = a.trees()[t].size() == c.trees()[t].size();
      for (std::size_t k = 0; same && k < a.trees()[t].size(); ++k)
      {
        const auto& x = a.trees()[t][k];
        const auto& y = c.trees()[t][k];
        same = x.feature == y.feature && x.threshold == y.threshold && x.left == y.left && x.right == y.right && x.value == y.value;
      }
    }
    check(same, "class weights give the tree nodes of the equal weight vector");
    for (std::size_t i = 0; same && i < n; i += 97)
      same = a.predict(p.x.data() + i * p.d) == c.predict(p.x.data() + i * p.d);
    check(same, "class weights give the margins of the equal weight vector");
  }

  // (c) End-to-end gbmRescore on synthetic windows.
  {
    CrossFitScorer::Input in;
    const std::size_t pairs = 3000, wpp = 4, d = 6;
    in.dimension = d;
    std::mt19937_64 rng(7);
    std::vector<float> weak;
    for (std::uint32_t pr = 0; pr < pairs; ++pr)
      for (int dec = 0; dec < 2; ++dec)
        for (std::size_t w = 0; w < wpp; ++w)
        {
          const bool signal = !dec && w == 0 && pr % 2 == 0;  // half the targets are present
          for (std::size_t j = 0; j < d; ++j) in.features.push_back(nextNoise(rng));
          if (signal)
          {
            in.features[in.features.size() - d] += 3.0f;
            in.features[in.features.size() - d + 1] += 2.0f;
          }
          in.precursor.push_back(2 * pr + dec);
          in.pair.push_back(pr);
          in.decoy.push_back(static_cast<std::uint8_t>(dec));
          in.fold.push_back(static_cast<std::uint8_t>(pr % 3));
          in.pair_hash.push_back(CrossFitScorer::fnv1a("p" + std::to_string(pr)));
          // Weakly informative incoming score: a noisy view of feature 0.
          weak.push_back(in.features[in.features.size() - d] + 0.7f * nextNoise(rng));
        }
    const auto count = [&](const std::vector<double>& q)
    {
      std::size_t c = 0;
      for (std::size_t r = 0; r < q.size(); ++r) c += !in.decoy[r] && q[r] <= 0.01;
      return c;
    };
    std::vector<std::uint32_t> all(in.rows());
    std::iota(all.begin(), all.end(), 0u);
    const auto comp = CrossFitScorer::pooledPairedTDC(in, weak, all);
    std::vector<double> q0(in.rows(), 1.0);
    for (std::size_t i = 0; i < comp.ranked.size(); ++i) q0[comp.ranked[i]] = comp.q[i];
    std::vector<float> flat(in.rows());
    for (auto& v : flat) v = nextNoise(rng);
    const auto compf = CrossFitScorer::pooledPairedTDC(in, flat, all);
    std::vector<double> qf(in.rows(), 1.0);
    for (std::size_t i = 0; i < compf.ranked.size(); ++i) qf[compf.ranked[i]] = compf.q[i];
    for (double frac : {0.02, 0.0})
    {
      const auto res = gbmRescore(in, weak, frac, 1, 2, [](const std::string& l) { std::cout << l << '\n'; });
      const std::size_t c = count(res.q_value);
      std::cout << "gbmRescore frac " << frac << ": targets at q<=0.01 " << c << " (weak input " << count(q0) << ", uninformative "
                << count(qf) << ")\n";
      if (frac > 0.0)
        check(c > count(q0) && c > count(qf), "gbmRescore gains targets");
      else
        check(c >= count(q0), "gbmRescore retains weak-score targets");
      std::size_t kept = 0;
      for (float v : res.score) kept += v > -1e29f;
      check(kept == 2 * pairs, "one kept window per precursor");
    }
    // The folds train at the same time on a share of the threads: every thread count gives the same scores, q-values and
    // log lines (also fewer threads than folds, and a count that the folds do not divide).
    {
      std::vector<std::string> base_log;
      const auto base = gbmRescore(in, weak, 0.02, 1, 1, [&](const std::string& l) { base_log.push_back(l); });
      for (int t : {2, 3, 7})
      {
        std::vector<std::string> log;
        const auto res = gbmRescore(in, weak, 0.02, 1, t, [&](const std::string& l) { log.push_back(l); });
        bool same = log == base_log && res.score.size() == base.score.size() && res.q_value == base.q_value;
        for (std::size_t r = 0; same && r < res.score.size(); ++r) same = res.score[r] == base.score[r] || (std::isnan(res.score[r]) && std::isnan(base.score[r]));
        check(same, "gbmRescore with " + std::to_string(t) + " threads gives the result of 1 thread");
      }
    }
  }

  // (d) hardNegatives selects inside each fold: 100 decoy winners per fold, hard_fraction 0.02 gives 2 per fold. A
  // shift of one fold's scores (fold models are not on one scale) leaves the selection unchanged.
  {
    CrossFitScorer::Input in;
    in.dimension = 1;
    std::vector<float> s, t;
    std::vector<std::uint32_t> winners;
    for (std::uint32_t p = 0; p < 300; ++p)
    {
      const std::uint8_t fold = static_cast<std::uint8_t>(p % 3);
      const float base = static_cast<float>((p * 2654435761u) % 1000u) / 100.0f;
      for (int decoy = 0; decoy < 2; ++decoy)
      {
        // Two windows per precursor: the first is the winner.
        for (int w = 0; w < 2; ++w)
        {
          const std::uint32_t row = static_cast<std::uint32_t>(in.precursor.size());
          in.features.push_back(0.0f);
          in.precursor.push_back(2 * p + decoy);
          in.pair.push_back(p);
          in.decoy.push_back(static_cast<std::uint8_t>(decoy));
          in.fold.push_back(fold);
          in.pair_hash.push_back(p);
          const float v = base - (decoy ? 1.0f : 0.0f) - static_cast<float>(w);
          s.push_back(v);
          t.push_back(fold == 0 ? v + 10.0f : v);
          if (w == 0) winners.push_back(row);
        }
      }
    }
    std::size_t na = 0, nb = 0;
    const auto a = hardNegatives(in, winners, s, 0.02, &na);
    const auto b = hardNegatives(in, winners, t, 0.02, &nb);
    check(a == b && na == nb, "hardNegatives is unchanged by a shift of one fold");
    std::size_t per_fold[3] = {0, 0, 0};
    for (std::uint32_t r : b) per_fold[in.fold[r]] += 1;
    // 2 precursors per fold, 2 windows each.
    check(nb == 6 && per_fold[0] == 4 && per_fold[1] == 4 && per_fold[2] == 4, "hardNegatives takes 2 decoy precursors in each fold");
    check(std::is_sorted(b.begin(), b.end()), "hardNegatives returns rows in row order");
    std::size_t nall = 0;
    const auto all = hardNegatives(in, winners, t, 0.0, &nall);
    check(all.size() == 300 && nall == 300, "hardNegatives with fraction 0 returns every decoy winner");
  }

  // (d2) foldsWithoutPassingTargets: every q of a fold is at least 1 / T_f. Fold 0 has 150 winning targets (smallest q
  // 1/150), fold 1 has 50 (smallest q 1/50 = 0.02), fold 2 has none, fold 3 has 120 targets and no decoy (it does not
  // compete). Fold 4 has 600 pairs, and the decoy wins every second pair: 300 target pair winners, but no target
  // separates from the decoys. Folds 1 and 4 are reported as competing (with T_f), fold 3 as not competing.
  {
    CrossFitScorer::Input in;
    in.dimension = 1;
    std::vector<float> s;
    const std::uint32_t per_fold[5] = {150, 50, 0, 120, 600};
    std::uint32_t p = 0;
    for (std::uint8_t fold = 0; fold < 5; ++fold)
    {
      for (std::uint32_t i = 0; i < per_fold[fold]; ++i, ++p)
      {
        for (int decoy = 0; decoy < (fold == 3 ? 1 : 2); ++decoy)
        {
          in.features.push_back(0.0f);
          in.precursor.push_back(2 * p + decoy);
          in.pair.push_back(p);
          in.decoy.push_back(static_cast<std::uint8_t>(decoy));
          in.fold.push_back(fold);
          in.pair_hash.push_back(p);
          if (fold == 4) // interleaved: pair i has the score 1000 - i, and the decoy wins every second pair
            s.push_back(1000.0f - static_cast<float>(i) - ((i % 2 == 0) == (decoy == 1) ? 0.0f : 0.5f));
          else
            s.push_back(decoy ? -1.0f - static_cast<float>(i) : 1000.0f - static_cast<float>(i));
        }
      }
    }
    const auto comp = CrossFitScorer::perFoldCompetition(in, s);
    const auto at1 = foldsWithoutPassingTargets(in, comp, 0.01);
    check(at1.size() == 3 && at1[0].fold == 1 && at1[0].competed && at1[0].target_pair_winners == 50 &&
          at1[1].fold == 3 && !at1[1].competed && at1[1].target_pair_winners == 0 &&
          at1[2].fold == 4 && at1[2].competed && at1[2].target_pair_winners == 300,
          "foldsWithoutPassingTargets reports the small fold, the fold without decoys and the fold without separation");
    const auto at5 = foldsWithoutPassingTargets(in, comp, 0.05);
    check(at5.size() == 2 && at5[0].fold == 3 && !at5[0].competed && at5[1].fold == 4,
          "foldsWithoutPassingTargets at q 0.05: the fold without decoys and the fold without separation");
  }

  // (e) gbmRescore with a fold without decoy windows (fold 2): that fold is not calibrated and gets no accepted q.
  // No row with a NOT_KEPT score has q < 1, and the other folds still pass targets.
  {
    CrossFitScorer::Input in;
    const std::size_t pairs = 3000, wpp = 2, d = 6;
    in.dimension = d;
    std::mt19937_64 rng(11);
    std::vector<float> weak;
    for (std::uint32_t pr = 0; pr < pairs; ++pr)
      for (int dec = 0; dec < 2; ++dec)
      {
        if (dec && pr % 3 == 2) continue;  // fold 2: targets only
        for (std::size_t w = 0; w < wpp; ++w)
        {
          const bool signal = !dec && w == 0 && pr % 2 == 0;
          for (std::size_t j = 0; j < d; ++j) in.features.push_back(nextNoise(rng));
          if (signal) in.features[in.features.size() - d] += 3.0f;
          in.precursor.push_back(2 * pr + dec);
          in.pair.push_back(pr);
          in.decoy.push_back(static_cast<std::uint8_t>(dec));
          in.fold.push_back(static_cast<std::uint8_t>(pr % 3));
          in.pair_hash.push_back(CrossFitScorer::fnv1a("f" + std::to_string(pr)));
          weak.push_back(in.features[in.features.size() - d] + 0.7f * nextNoise(rng));
        }
      }
    bool threw = false;
    CrossFitScorer::Result res;
    try { res = gbmRescore(in, weak, 0.02, 1, 2); } catch (const std::exception&) { threw = true; }
    check(!threw, "gbmRescore runs with a fold without decoy windows");
    if (!threw)
    {
      bool consistent = true;
      std::size_t passing = 0, fold2 = 0;
      for (std::size_t r = 0; r < in.rows(); ++r)
      {
        if (!(res.score[r] > -1e29f) && res.q_value[r] < 1.0) consistent = false;
        fold2 += in.fold[r] == 2 && res.q_value[r] < 1.0;
        passing += !in.decoy[r] && res.q_value[r] <= 0.01;
      }
      check(consistent, "gbmRescore gives no NOT_KEPT row an accepted q-value");
      check(fold2 == 0, "gbmRescore gives the fold without decoys no q-value");
      check(passing > 0, "gbmRescore passes targets in the other folds");
    }
  }

  // (g) The number of rounds is fixed: the chain runs every round even if a round loses targets, and the last round
  // gives the score. A fold whose held-out rows all have the same features gets one score from a model with splits:
  // that round is discarded.
  {
    CrossFitScorer::Input in;
    const std::size_t pairs = 1500, d = 4;
    in.dimension = d;
    std::mt19937_64 rng(17);
    std::vector<float> start;
    for (std::uint32_t pr = 0; pr < pairs; ++pr)
      for (int dec = 0; dec < 2; ++dec)
      {
        const bool signal = !dec && pr % 2 == 0;
        for (std::size_t j = 0; j < d; ++j) in.features.push_back(nextNoise(rng) + (signal && j == 0 ? 3.0f : 0.0f));
        in.precursor.push_back(2 * pr + dec);
        in.pair.push_back(pr);
        in.decoy.push_back(static_cast<std::uint8_t>(dec));
        in.fold.push_back(static_cast<std::uint8_t>(pr % 3));
        in.pair_hash.push_back(CrossFitScorer::fnv1a("g" + std::to_string(pr)));
        start.push_back(in.features[in.features.size() - d] + 0.7f * nextNoise(rng));
      }
    std::vector<std::string> lines;
    gbmRescore(in, start, 0.02, 1, 2, [&](const std::string& l) { lines.push_back(l); }, 3);
    std::size_t trained = 0;
    for (const auto& l : lines) trained += l.find("GBM rescore r") == 0;
    check(trained == 3, "gbmRescore runs the fixed number of rounds (" + std::to_string(trained) + " of 3)");
    check(!lines.empty() && lines.back() == "GBM rescore: score of round 3 of 3", "gbmRescore uses the last round");
    // Fold 2: one feature vector for every row.
    auto flat = in;
    for (std::size_t r = 0; r < flat.rows(); ++r)
      if (flat.fold[r] == 2)
        for (std::size_t j = 0; j < d; ++j) flat.features[r * d + j] = 0.5f;
    bool one_score = false;
    gbmRescore(flat, start, 0.02, 1, 2, [&](const std::string& l) { one_score = one_score || l.find("fold 2 (one held-out score)") != std::string::npos; }, 3);
    check(one_score, "gbmRescore discards a round whose fold gets one held-out score");
  }

  // (f) gbmRescore with constant features: no fold model can split, so the first round is discarded.
  {
    CrossFitScorer::Input in;
    const std::size_t pairs = 600, d = 3;
    in.dimension = d;
    std::mt19937_64 rng(13);
    std::vector<float> start;
    for (std::uint32_t pr = 0; pr < pairs; ++pr)
      for (int dec = 0; dec < 2; ++dec)
      {
        for (std::size_t j = 0; j < d; ++j) in.features.push_back(1.0f);
        in.precursor.push_back(2 * pr + dec);
        in.pair.push_back(pr);
        in.decoy.push_back(static_cast<std::uint8_t>(dec));
        in.fold.push_back(static_cast<std::uint8_t>(pr % 3));
        in.pair_hash.push_back(CrossFitScorer::fnv1a("c" + std::to_string(pr)));
        start.push_back((dec ? 0.0f : (pr % 2 ? 3.0f : 0.0f)) + nextNoise(rng));
      }
    bool discarded = false;
    gbmRescore(in, start, 0.02, 1, 2, [&](const std::string& l) { discarded = discarded || l.find("constant model in fold") != std::string::npos; });
    check(discarded, "gbmRescore discards a round whose fold model has no split");
  }

  // Optional timing run: OPENDIA_GBM_BENCH_ROWS=<rows> (49 features, OPENDIA_GBM_BENCH_THREADS threads, default 8).
  if (const char* env = std::getenv("OPENDIA_GBM_BENCH_ROWS"))
  {
    const std::size_t n = std::strtoull(env, nullptr, 10);
    const char* te = std::getenv("OPENDIA_GBM_BENCH_THREADS");
    auto p = makeProblem(n, 49, 3);
    std::mt19937_64 rng(9);
    for (auto& v : p.x) v += 0.8f * nextNoise(rng);  // label noise via feature noise, so boosting runs long
    std::vector<std::uint32_t> tr, va;
    for (std::uint32_t i = 0; i < n; ++i) (i % 10 ? tr : va).push_back(i);
    HistGBM m;
    HistGBM::Options o;
    o.threads = te ? std::atoi(te) : 8;
    const auto t0 = std::chrono::steady_clock::now();
    m.fit(p.x.data(), p.d, tr, va, p.y, p.w, o);
    const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "bench " << tr.size() << " x 49 threads " << o.threads << ": " << m.trees().size() << " trees in " << sec << " s\n";
  }

  // Compact prediction must match the reference tree walk, including NaNs.
  {
    const std::size_t n = 4000, d = 9;
    auto p = makeProblem(n, d, 31);
    for (std::size_t i = 0; i < n; i += 37) p.x[i * d + 3] = std::numeric_limits<float>::quiet_NaN();
    std::vector<std::uint32_t> rows(n);
    std::iota(rows.begin(), rows.end(), 0u);
    HistGBM m;
    HistGBM::Options o;
    // 43 trees: 5 blocks of 8 and 3 more, so the loop over the trees after the last block runs too.
    o.max_iter = 43;
    o.patience = 1000;
    o.threads = 2;
    std::vector<std::uint32_t> valid(rows.begin(), rows.begin() + 400);
    for (std::size_t i = 0; i < valid.size(); ++i) p.x[static_cast<std::size_t>(valid[i]) * d + 3] = std::numeric_limits<float>::quiet_NaN();
    m.fit(p.x.data(), d, rows, valid, p.y, p.w, o);
    for (std::size_t i = 0; i < n; ++i)
    {
      double reference = m.init;
      for (const auto& tree : m.trees())
      {
        int k = 0;
        while (tree[k].feature >= 0)
          k = p.x[i * d + static_cast<std::size_t>(tree[k].feature)] < tree[k].threshold ? tree[k].left : tree[k].right;
        reference += tree[k].value;
      }
      check(m.predict(p.x.data() + i * d) == reference, "compact prediction is bit-identical to reference tree walk");
    }
    check(m.trees().size() % 8 != 0, "the test model has trees after the last block of eight");

    // A failed refit leaves no trees: predict() gives init, not the margin of the earlier model.
    bool threw = false;
    try
    {
      m.fit(p.x.data(), d, {}, valid, p.y, p.w, o);
    }
    catch (const std::exception&)
    {
      threw = true;
    }
    check(threw && m.trees().empty(), "a fit without training rows throws and leaves no trees");
    check(m.predict(p.x.data()) == m.init, "after a failed refit predict() gives init");
  }

  // Trees that do not fit the compact nodes (more than 65536 nodes, or a depth above 255) use the plain tree walk.
  {
    const auto oversized = [&](std::size_t nx, std::size_t ny, std::size_t nz, int leaves, bool deep)
    {
      const std::size_t d = 3, n = nx * ny * nz;
      std::vector<float> x(n * d);
      std::vector<std::uint8_t> y(n);
      std::vector<double> w(n, 1.0);
      for (std::size_t i = 0; i < nx; ++i)
        for (std::size_t j = 0; j < ny; ++j)
          for (std::size_t k = 0; k < nz; ++k)
          {
            const std::size_t r = (i * ny + j) * nz + k;
            x[r * d] = static_cast<float>(i);
            x[r * d + 1] = static_cast<float>(j);
            x[r * d + 2] = static_cast<float>(k);
            y[r] = static_cast<std::uint8_t>((i + j + k) % 2);
          }
      std::vector<std::uint32_t> rows(n);
      std::iota(rows.begin(), rows.end(), 0u);
      HistGBM m;
      HistGBM::Options o;
      o.max_iter = 1;
      o.max_leaf_nodes = leaves;
      o.min_samples_leaf = 1;
      o.threads = 4;
      m.fit(x.data(), d, rows, {}, y, w, o);
      const auto& tree = m.trees().front();
      std::vector<int> depth(tree.size(), 0);
      int max_depth = 0;
      for (std::size_t k = 0; k < tree.size(); ++k)
        if (tree[k].feature >= 0)
        {
          depth[static_cast<std::size_t>(tree[k].left)] = depth[static_cast<std::size_t>(tree[k].right)] = depth[k] + 1;
          max_depth = std::max(max_depth, depth[k] + 1);
        }
      if (deep) check(max_depth > 255 && tree.size() <= 65536, "the deep test tree is deeper than 255 and has at most 65536 nodes");
      else check(tree.size() > 65536, "the large test tree has more than 65536 nodes");
      std::size_t differ = 0;
      for (std::size_t r = 0; r < n; ++r)
      {
        int k = 0;
        while (tree[k].feature >= 0)
          k = x[r * d + static_cast<std::size_t>(tree[k].feature)] < tree[k].threshold ? tree[k].left : tree[k].right;
        if (m.predict(x.data() + r * d) != m.init + tree[k].value) ++differ;
      }
      check(differ == 0, deep ? "a tree deeper than 255 predicts as the tree walk" : "a tree with more than 65536 nodes predicts as the tree walk");
    };
    oversized(183, 181, 1, 25000, true);
    oversized(33, 33, 33, 33000, false);
  }

  // More than 256 features: fit() works, the model has no compact copy, and predict() walks the trees.
  {
    const std::size_t n = 400, d = 257;
    std::vector<float> x(n * d, 0.0f);
    std::vector<std::uint8_t> y(n);
    std::vector<double> w(n, 1.0);
    for (std::size_t i = 0; i < n; ++i)
    {
      y[i] = static_cast<std::uint8_t>(i % 2);
      x[i * d + d - 1] = static_cast<float>(y[i]) + 0.001f * static_cast<float>(i);
    }
    std::vector<std::uint32_t> rows(n);
    std::iota(rows.begin(), rows.end(), 0u);
    HistGBM m;
    HistGBM::Options o;
    o.max_iter = 5;
    bool threw = false;
    try
    {
      m.fit(x.data(), d, rows, {}, y, w, o);
    }
    catch (const std::exception&)
    {
      threw = true;
    }
    bool last_feature = false;
    for (const auto& tree : m.trees())
      for (const auto& node : tree) last_feature = last_feature || node.feature == static_cast<int>(d - 1);
    check(!threw && last_feature, "a model with 257 features fits and splits on feature 256");
    std::size_t differ = 0;
    for (std::size_t r = 0; r < n; ++r)
    {
      double reference = m.init;
      for (const auto& tree : m.trees())
      {
        int k = 0;
        while (tree[k].feature >= 0)
          k = x[r * d + static_cast<std::size_t>(tree[k].feature)] < tree[k].threshold ? tree[k].left : tree[k].right;
        reference += tree[k].value;
      }
      if (m.predict(x.data() + r * d) != reference) ++differ;
    }
    check(differ == 0, "a model with 257 features predicts as the tree walk");
  }

  if (failures) std::cerr << failures << " failure(s)\n";
  else std::cout << "all OpenDIAGBM tests passed\n";
  return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
