// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <scoring/Scorer.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <random>
#include <stdexcept>

using namespace OpenMS::OpenDIA;

namespace
{
  int failures = 0;
  void check(bool ok, const std::string& what)
  {
    if (!ok)
    {
      ++failures;
      std::cerr << "FAIL: " << what << '\n';
    }
  }

  /// Synthetic population: `pairs` target-decoy pairs, `windows` windows per precursor, 3 folds. Targets have one true
  /// window (feature mean shift `effect` in the first two columns) if `present`; all other windows are noise.
  CrossFitScorer::Input synthetic(std::size_t pairs, std::size_t windows, double effect, std::uint32_t seed, std::vector<bool>& truth)
  {
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> noise(0.0, 1.0);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    CrossFitScorer::Input in;
    in.dimension = 4;
    for (std::uint32_t p = 0; p < pairs; ++p)
    {
      const bool present = u(rng) < 0.5;
      for (int decoy = 0; decoy < 2; ++decoy)
      {
        for (std::size_t w = 0; w < windows; ++w)
        {
          const bool real = !decoy && present && w == 0;
          for (std::size_t j = 0; j < 4; ++j) in.features.push_back(static_cast<float>(noise(rng) + (real && j < 2 ? effect : 0.0)));
          in.precursor.push_back(2 * p + decoy);
          in.pair.push_back(p);
          in.decoy.push_back(static_cast<std::uint8_t>(decoy));
          in.fold.push_back(static_cast<std::uint8_t>(p % 3));
          in.pair_hash.push_back(CrossFitScorer::fnv1a("v" + std::to_string(p)));
          truth.push_back(real);
          const std::uint32_t row = static_cast<std::uint32_t>(in.precursor.size() - 1);
          // Seeds: a fifth of the real windows as positives, decoy windows as negatives.
          if (real && p % 5 == 0) in.seeds.push_back({row, true, CrossFitScorer::fnv1a("v" + std::to_string(p))});
          if (decoy && w == 0 && p % 2 == 0) in.seeds.push_back({row, false, CrossFitScorer::fnv1a("v" + std::to_string(p))});
        }
      }
    }
    return in;
  }
}

int main()
{
  // 0. The published FNV-1a 64 values: validation split, seeds and IPF folds depend on them.
  check(CrossFitScorer::fnv1a("") == 0xcbf29ce484222325ULL && CrossFitScorer::fnv1a("a") == 0xaf63dc4c8601ec8cULL &&
        CrossFitScorer::fnv1a("foobar") == 0x85944171f73967e8ULL, "FNV-1a 64 reference values");

  // 1. Gradient of the readout objective against central finite differences.
  {
    WhitenedNetwork net(5, 7, 3, 11);
    std::mt19937_64 rng(3);
    std::normal_distribution<float> nd(0.0f, 1.0f);
    std::vector<float> data(40 * 5);
    for (auto& v : data) v = nd(rng);
    for (std::size_t i = 0; i < 10 * 5; ++i) data[i] += 0.8f;
    std::vector<const float*> pos, neg;
    for (std::size_t r = 0; r < 10; ++r) pos.push_back(data.data() + r * 5);
    for (std::size_t r = 10; r < 40; ++r) neg.push_back(data.data() + r * 5);
    std::vector<double> g;
    net.objective(pos, neg, 1e-2, &g, 1);
    double worst = 0.0;
    for (std::size_t p = 0; p < net.parameters().size(); ++p)
    {
      const double keep = net.parameters()[p], h = 1e-6;
      net.parameters()[p] = keep + h;
      const double up = net.objective(pos, neg, 1e-2, nullptr, 1);
      net.parameters()[p] = keep - h;
      const double down = net.objective(pos, neg, 1e-2, nullptr, 1);
      net.parameters()[p] = keep;
      const double fd = (up - down) / (2 * h);
      worst = std::max(worst, std::abs(fd - g[p]) / std::max(1.0, std::abs(fd)));
    }
    check(worst < 1e-5, "gradient matches finite differences (worst rel err " + std::to_string(worst) + ")");
    std::vector<double> g4;
    net.objective(pos, neg, 1e-2, &g4, 4);
    check(g4 == g, "gradient independent of thread count");

    // The transposed (vectorised) forward pass is bit-identical to the plain one.
    bool same = true;
    for (const auto& [d, hid, emb] : std::vector<std::tuple<std::size_t, std::size_t, std::size_t>>{{5, 7, 3}, {45, 64, 16}, {49, 33, 17}, {3, 300, 5}})
    {
      WhitenedNetwork big(d, hid, emb, 17 + d);
      std::vector<float> x(d);
      for (int rep = 0; rep < 20; ++rep)
      {
        for (auto& v : x) v = nd(rng);
        std::vector<double> plain(big.outputs()), fast(big.outputs()), act(hid), u(emb);
        big.embed(x.data(), plain.data());
        big.embed(big.transposed(), x.data(), fast.data(), act.data(), u.data());
        same = same && plain == fast;
      }
    }
    check(same, "transposed forward pass bit-identical");

    // Pairing straddles the positive/negative split and leaves an odd final row. Compare both paths
    // to scalar embeddings, and reduce multiple gradient chunks in serial and with three workers.
    for (std::size_t hidden : {64, 80, 65})
    {
      WhitenedNetwork m(49, hidden, 16, 51);
      std::vector<float> input(101 * 49);
      for (float& x : input) x = nd(rng);
      std::vector<const float*> p, n;
      std::vector<double> hp(33 * m.outputs()), hn(68 * m.outputs());
      for (std::size_t r = 0; r < 101; ++r)
      {
        const auto* x = input.data() + r * 49;
        (r < 33 ? p : n).push_back(x);
        m.embed(x, r < 33 ? hp.data() + r * m.outputs() : hn.data() + (r - 33) * m.outputs());
      }
      double expected = 0.0;
      WhitenedNetwork::readout(hp, hn, m.outputs(), 1e-2, expected);
      std::vector<double> serial, parallel;
      check(m.objective(p, n, 1e-2, nullptr, 1) == expected, "paired validation and scalar objective differ");
      check(m.objective(p, n, 1e-2, &serial, 1) == expected, "paired training and scalar objective differ");
      check(m.objective(p, n, 1e-2, &parallel, 3) == expected && serial == parallel, "gradient chunk reuse changed the result");
    }

    // The readout (decoy covariance) does not depend on the thread count, also above the parallel threshold.
    {
      const std::size_t k = 21, rows_n = 5003;
      std::vector<double> hp(37 * k), hn(rows_n * k);
      for (auto& v : hp) v = nd(rng) + 0.5;
      for (auto& v : hn) v = nd(rng);
      double o1 = 0.0, o4 = 0.0;
      const auto w1 = WhitenedNetwork::readout(hp, hn, k, 1e-2, o1, 1);
      const auto w4 = WhitenedNetwork::readout(hp, hn, k, 1e-2, o4, 4);
      check(w1 == w4 && o1 == o4, "readout independent of thread count");
      // Also above the 1-thread case with more threads than entry rows per thread.
      double o1b = 0.0;
      const auto w1b = WhitenedNetwork::readout(hp, hn, k, 1e-2, o1b, 16);
      check(w1b == w1 && o1b == o1, "readout identical for 1 and 16 threads");
    }
  }

  // 2. Readout in one dimension: w = (mu+ - mu-) / (var- + lambda).
  {
    const std::vector<double> p = {3.0, 5.0}, n = {0.0, 1.0, 2.0};
    double obj = 0.0;
    const auto w = WhitenedNetwork::readout(p, n, 1, 0.5, obj);
    check(std::abs(w[0] - 3.0 / 1.5) < 1e-12 && std::abs(obj - 9.0 / 1.5) < 1e-12, "1-d readout closed form");
  }

  // 3. Pooled paired TDC on a hand example: one fold, decoy winners at 0, 4, 1, 2.
  {
    CrossFitScorer::Input in;
    in.dimension = 1;
    // pair 0: target 5 vs decoy 0; pair 1: target 3 (two windows, 3 and -1) vs decoy 4; pair 2: target 1.5 vs decoy 1;
    // pair 3: decoy 2 only.
    const std::vector<std::tuple<std::uint32_t, std::uint32_t, int, float>> rows = {
      {0, 0, 0, 5.0f}, {1, 0, 1, 0.0f}, {2, 1, 0, 3.0f}, {2, 1, 0, -1.0f}, {3, 1, 1, 4.0f}, {4, 2, 0, 1.5f}, {5, 2, 1, 1.0f}, {6, 3, 1, 2.0f}};
    std::vector<float> score;
    for (const auto& [pre, pair, dec, s] : rows)
    {
      in.precursor.push_back(pre);
      in.pair.push_back(pair);
      in.decoy.push_back(static_cast<std::uint8_t>(dec));
      in.fold.push_back(0);
      in.pair_hash.push_back(0);
      in.features.push_back(0.0f);
      score.push_back(s);
    }
    const auto c = CrossFitScorer::pooledPairedTDC(in, score, {0, 1, 2, 3, 4, 5, 6, 7});
    check(c.winners.size() == 7, "one winner per precursor");
    // Ranked: target 5 (T1), decoy 4 (D1), decoy 2 (D2), target 1.5 (T2).
    check(c.ranked == std::vector<std::uint32_t>({0, 4, 7, 5}), "paired competition order");
    // raw q: 1/1, 2/1 -> 1, 3/1 -> 1, 3/2 -> 1 ; reverse min -> 1, 1, 1, 1; first is min(1, 1) = 1.
    check(std::abs(c.q[0] - 1.0) < 1e-12 && std::abs(c.q[3] - 1.0) < 1e-12, "q values with (D + 1) / T");

    // An unpaired target (pair 4, no decoy in the library) with the top score never enters the ranking.
    in.precursor.push_back(7);
    in.pair.push_back(4);
    in.decoy.push_back(0);
    in.fold.push_back(0);
    in.pair_hash.push_back(0);
    in.features.push_back(0.0f);
    score.push_back(10.0f);
    in.unpaired.assign(in.rows(), 0);
    in.unpaired.back() = 1;
    const auto u = CrossFitScorer::pooledPairedTDC(in, score, {0, 1, 2, 3, 4, 5, 6, 7, 8});
    check(u.winners.size() == 8, "unpaired target is still a precursor winner");
    check(u.ranked == std::vector<std::uint32_t>({0, 4, 7, 5}), "unpaired target does not compete");
    in.unpaired.clear();
    const auto w = CrossFitScorer::pooledPairedTDC(in, score, {0, 1, 2, 3, 4, 5, 6, 7, 8});
    check(!w.ranked.empty() && w.ranked[0] == 8, "without the flag the decoy-less target wins its pair");
    // A NOT_KEPT row is not eligible: as the only row of its precursor it neither wins nor enters the ranking.
    score.back() = CrossFitScorer::NOT_KEPT;
    const auto k = CrossFitScorer::pooledPairedTDC(in, score, {0, 1, 2, 3, 4, 5, 6, 7, 8});
    check(k.winners.size() == 7 && k.ranked == std::vector<std::uint32_t>({0, 4, 7, 5}), "NOT_KEPT rows do not compete");
  }

  // 4. Tail calibration is monotone within a fold and keeps NOT_KEPT rows.
  {
    std::vector<bool> truth;
    auto in = synthetic(900, 1, 0.0, 5, truth);
    std::vector<float> s(in.rows());
    std::mt19937_64 rng(9);
    std::normal_distribution<float> nd(0.0f, 1.0f);
    for (auto& v : s) v = nd(rng);
    s[0] = CrossFitScorer::NOT_KEPT;
    const auto c = CrossFitScorer::calibrateTail(in, s);
    check(c[0] == CrossFitScorer::NOT_KEPT, "NOT_KEPT stays");
    bool monotone = true;
    for (std::size_t a = 1; a < s.size(); ++a)
      for (std::size_t b = 1; b < s.size(); b += 37)
        if (in.fold[a] == in.fold[b] && s[a] < s[b] && c[a] > c[b] + 1e-6f) monotone = false;
    check(monotone, "tail calibration is monotone within a fold");
  }

  // 5. End to end on a separable synthetic population: finds the true windows, keeps decoy q honest, thread independent.
  {
    std::vector<bool> truth;
    const auto in = synthetic(3000, 3, 3.0, 21, truth);
    CrossFitScorer::Options o;
    o.max_epochs = 6;
    o.steps_per_epoch = 20;
    o.batch_positive = 64;
    o.batch_negative = 256;
    o.hidden = 16;
    o.embed = 4;
    o.seed = 3;
    o.threads = 1;
    const auto a = CrossFitScorer::run(in, o);
    o.threads = 4;
    const auto b = CrossFitScorer::run(in, o);
    check(a.score == b.score && a.q_value == b.q_value && a.raw_score == b.raw_score && a.linear == b.linear && a.log == b.log,
          "run independent of thread count");
    std::size_t real = 0, passing = 0, false_hits = 0;
    for (std::size_t r = 0; r < in.rows(); ++r)
    {
      real += truth[r];
      if (!in.decoy[r] && a.q_value[r] <= 0.01)
      {
        ++passing;
        false_hits += !truth[r];
      }
    }
    std::cerr << "synthetic: real " << real << " passing " << passing << " false " << false_hits << '\n';
    check(passing > real * 8 / 10, "finds most true windows at q <= 0.01");
    check(false_hits <= passing / 50 + 2, "false share at q <= 0.01 near the nominal level");
  }

  // 5b. The compact fit table preserves selection order and multiplicity. A repeated seed and a second
  // window with identical features and the same split key must produce exactly the same fit.
  {
    std::vector<bool> truth;
    auto in = synthetic(1200, 3, 3.0, 21, truth);
    const auto count = in.seeds.size();
    for (std::size_t i = 0; i < count; ++i)
    {
      const auto seed = in.seeds[i]; // the first window of this precursor
      auto* features = in.features.data() + seed.row * in.dimension;
      std::copy_n(features, in.dimension, features + in.dimension);
      in.seeds.push_back(seed);
    }
    for (std::size_t r = 0; r < in.rows(); ++r) in.features[r * in.dimension + 3] = 4.0f; // constant column
    CrossFitScorer::Options o;
    o.self_q.clear();
    o.max_epochs = 1;
    o.steps_per_epoch = 2;
    o.hidden = 33;
    o.embed = 17;
    const auto a = CrossFitScorer::run(in, o);
    for (std::size_t i = count; i < in.seeds.size(); ++i) ++in.seeds[i].row;
    const auto b = CrossFitScorer::run(in, o);
    check(a.raw_score == b.raw_score && a.linear == b.linear && a.log == b.log, "repeated seeds keep their weight");
  }

  // 5c. tailCompetition with most decoy scores tied (tree-model scores). pooledPairedTDC rejects the
  // zero decoy spread, tailCompetition ranks the targets above the decoy tail first.
  {
    std::vector<bool> truth;
    const auto in = synthetic(600, 1, 3.0, 5, truth);
    std::vector<float> s(in.rows(), -2.0f);
    std::size_t real = 0;
    for (std::size_t r = 0; r < in.rows(); ++r)
    {
      if (truth[r]) { s[r] = 5.0f + 0.001f * static_cast<float>(r); ++real; }
      else if (in.decoy[r] && r % 40 == 1) s[r] = 1.0f + 0.01f * static_cast<float>(r % 7);
    }
    std::vector<std::uint32_t> all(in.rows());
    for (std::uint32_t r = 0; r < all.size(); ++r) all[r] = r;
    bool threw = false;
    try { CrossFitScorer::pooledPairedTDC(in, s, all); } catch (const std::exception&) { threw = true; }
    check(threw, "pooledPairedTDC rejects tied decoy scores");
    std::vector<float> c;
    const auto comp = CrossFitScorer::tailCompetition(in, s, &c);
    std::size_t passing = 0;
    for (std::size_t i = 0; i < comp.ranked.size(); ++i) passing += comp.q[i] <= 0.01 && !in.decoy[comp.ranked[i]];
    check(passing == real, "tailCompetition passes the targets above all decoys (" + std::to_string(passing) + " of " + std::to_string(real) + ")");
    bool order = true;
    for (std::size_t a = 0; a < in.rows(); ++a)
      for (std::size_t b = 0; b < in.rows(); b += 13)
        if (c[a] > -1e29f && c[b] > -1e29f && in.fold[a] == in.fold[b] && s[a] < s[b] && c[a] > c[b]) order = false;
    check(order, "tailCompetition keeps the score order within a fold");
  }

  // 5d. perFoldCompetition does not compare folds. A shift of one fold's scores leaves every q unchanged,
  // and every fold keeps its targets.
  {
    std::vector<bool> truth;
    const auto in = synthetic(3000, 1, 0.0, 9, truth);
    std::vector<float> s(in.rows()), t(in.rows());
    for (std::uint32_t r = 0; r < in.rows(); ++r)
    {
      const float base = static_cast<float>((in.pair[r] * 2654435761u) % 1000u) / 100.0f;
      s[r] = in.decoy[r] ? (in.pair[r] % 4 == 0 && base < 3.0f ? base + 1.0f : base - 2.0f) : base;
      t[r] = in.fold[r] == 1 ? s[r] + 100.0f : s[r];
    }
    const auto a = CrossFitScorer::perFoldCompetition(in, s);
    const auto b = CrossFitScorer::perFoldCompetition(in, t);
    check(a.ranked == b.ranked && a.q == b.q, "perFoldCompetition is unchanged by a shift of one fold");
    std::size_t fold_targets[3] = {0, 0, 0};
    for (std::size_t i = 0; i < b.ranked.size(); ++i)
      fold_targets[in.fold[b.ranked[i]]] += b.q[i] <= 0.01 && !in.decoy[b.ranked[i]];
    check(fold_targets[0] > 0 && fold_targets[1] > 0 && fold_targets[2] > 0, "perFoldCompetition passes targets in every fold");
  }

  // 5e. perFoldCompetition q-values by hand: fold 0 has 50 target pair winners, fold 1 has 150, no decoy wins a pair.
  // q = (0 + 1) / T per fold: 1/50 in fold 0 and 1/150 in fold 1, so at q <= 0.01 only fold 1 passes.
  {
    CrossFitScorer::Input in;
    in.dimension = 1;
    const auto add = [&](std::uint32_t pair, std::uint8_t fold, bool decoy)
    {
      in.features.push_back(0.0f);
      in.precursor.push_back(2 * pair + decoy);
      in.pair.push_back(pair);
      in.decoy.push_back(decoy);
      in.fold.push_back(fold);
      in.pair_hash.push_back(pair);
    };
    std::vector<float> s;
    for (std::uint32_t p = 0; p < 200; ++p)
    {
      const std::uint8_t fold = p < 50 ? 0 : 1;
      add(p, fold, false);
      s.push_back(10.0f + static_cast<float>(p));
      add(p, fold, true);
      s.push_back(0.0f);
    }
    const auto comp = CrossFitScorer::perFoldCompetition(in, s);
    bool exact = comp.ranked.size() == 200;
    std::size_t passing[2] = {0, 0};
    for (std::size_t i = 0; i < comp.ranked.size(); ++i)
    {
      const std::uint32_t r = comp.ranked[i];
      exact = exact && !in.decoy[r] && std::abs(comp.q[i] - (in.fold[r] == 0 ? 1.0 / 50.0 : 1.0 / 150.0)) < 1e-12;
      passing[in.fold[r]] += comp.q[i] <= 0.01;
    }
    check(exact, "perFoldCompetition gives q = 1/50 in fold 0 and q = 1/150 in fold 1");
    check(passing[0] == 0 && passing[1] == 150, "perFoldCompetition at q <= 0.01 passes fold 1 only");
  }

  // 5f. tailCompetition skips a fold without decoy winners (as calibrateTail): no error, and that fold stays NOT_KEPT.
  {
    std::vector<bool> truth;
    const auto in = synthetic(3000, 1, 0.0, 9, truth);
    std::vector<float> s(in.rows());
    for (std::uint32_t r = 0; r < in.rows(); ++r)
    {
      const float base = static_cast<float>((in.pair[r] * 2654435761u) % 1000u) / 100.0f;
      s[r] = in.decoy[r] ? (in.fold[r] == 2 ? CrossFitScorer::NOT_KEPT : base - 2.0f) : base;
    }
    bool threw = false;
    std::vector<float> c;
    try { CrossFitScorer::tailCompetition(in, s, &c); } catch (const std::exception&) { threw = true; }
    check(!threw, "tailCompetition accepts a fold without decoy winners");
    bool skipped = !threw;
    for (std::uint32_t r = 0; r < in.rows() && skipped; ++r)
      if (in.fold[r] == 2 && c[r] > -1e29f) skipped = false;
    check(skipped, "tailCompetition leaves a fold without decoy winners at NOT_KEPT");
    bool absent = true;
    if (!threw)
    {
      const auto tail = CrossFitScorer::tailCompetition(in, s);
      for (std::uint32_t r : tail.ranked) absent = absent && in.fold[r] != 2;
    }
    const auto per = CrossFitScorer::perFoldCompetition(in, s);
    for (std::uint32_t r : per.ranked) absent = absent && in.fold[r] != 2;
    check(absent, "a fold without decoy winners competes in neither tailCompetition nor perFoldCompetition");
  }

  // 5g. No signal: the seeds are noise, so a self-training round finds no positives. Each fold keeps its current model
  // and the run returns scores (a weak run reports few IDs instead of failing).
  {
    std::vector<bool> truth;
    const auto in = synthetic(3000, 3, 0.0, 33, truth);
    CrossFitScorer::Options o;
    o.max_epochs = 4;
    o.steps_per_epoch = 10;
    o.batch_positive = 64;
    o.batch_negative = 256;
    o.hidden = 8;
    o.embed = 2;
    o.seed = 5;
    o.threads = 2;
    bool threw = false;
    CrossFitScorer::Result res;
    try { res = CrossFitScorer::run(in, o); } catch (const std::exception& e) { threw = true; std::cerr << e.what() << '\n'; }
    check(!threw && res.q_value.size() == in.rows(), "a run without signal keeps its current models and returns scores");
    std::size_t passing = 0;
    for (std::size_t r = 0; r < res.q_value.size(); ++r) passing += !in.decoy[r] && res.q_value[r] <= 0.01;
    check(passing <= 10, "a run without signal passes almost no target at q <= 0.01 (" + std::to_string(passing) + ")");
  }

  // 6. Input validation.
  {
    std::vector<bool> truth;
    auto in = synthetic(30, 1, 1.0, 1, truth);
    in.fold[1] = (in.fold[0] + 1) % 3; // decoy of pair 0 in another fold
    bool threw = false;
    try { CrossFitScorer::run(in, {}); } catch (const std::invalid_argument&) { threw = true; }
    check(threw, "rejects a pair spanning two folds");
  }

  if (failures) return EXIT_FAILURE;
  std::cerr << "OpenDIAScorer_test passed\n";
  return EXIT_SUCCESS;
}
