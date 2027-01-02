// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include "TestHelpers.h"

#include <features/Interference.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

using namespace OpenMS;
using namespace OpenMS::OpenDIA;

namespace
{
  using OpenMS::OpenDIA::Test::require;
  bool near(double a, double b, double tol = 1e-5) { return std::abs(a - b) <= tol * std::max(1.0, std::abs(b)); }

  constexpr std::size_t K = InterferenceResolver::FRAGMENTS;
  constexpr std::size_t NB = InterferenceResolver::BINS;

  std::array<double, NB> gaussian(double centre_bin, double sigma)
  {
    std::array<double, NB> p{};
    for (std::size_t b = 0; b < NB; ++b) p[b] = std::exp(-0.5 * std::pow((b - centre_bin) / sigma, 2));
    return p;
  }

  /// Window with the profile prof x abundance x lib per fragment.
  InterferenceResolver::Window window(std::uint32_t precursor, const InterferenceResolver::Precursor& p, double abundance,
                                      const std::array<double, NB>& prof, double apex = 100.0)
  {
    InterferenceResolver::Window w;
    w.precursor = precursor;
    w.rt_apex = apex;
    w.rt_start = apex - 3.0;
    w.rt_end = apex + 3.0;
    for (std::size_t b = 0; b < NB; ++b)
    {
      for (std::size_t s = 0; s < K; ++s)
      {
        const double v = abundance * p.library[s] * prof[b];
        w.profile[b] += v;
        if (b >= InterferenceResolver::CORE_BEGIN && b < InterferenceResolver::CORE_END) w.core_area[s] += v;
      }
    }
    return w;
  }

  InterferenceResolver::Precursor precursor(double base, std::int32_t iso)
  {
    InterferenceResolver::Precursor p;
    p.isolation = iso;
    for (std::size_t s = 0; s < K; ++s)
    {
      p.fragment_mz[s] = base + 17.3 * s;
      p.library[s] = 1.0 - 0.06 * s;
    }
    return p;
  }

  /// The analytic case of features_I.py's synthetic test: a carries only b's signal on its shared fragment 0.
  void testExplainedShare()
  {
    auto pb = precursor(300.0, 0), pa = precursor(1300.0, 0), pc = precursor(2300.0, 1);
    pb.fragment_mz[0] = pa.fragment_mz[0] = 500.0;
    const auto prof = gaussian(15.5, 2.0);
    auto b = window(0, pb, 100.0, prof), a = window(1, pa, 10.0, prof), c = window(2, pc, 10.0, prof);
    // a's fragment 0 holds only b's signal: abundance 100 x lib_b[0].
    a.profile.fill(0.0);
    a.core_area.fill(0.0);
    for (std::size_t bin = 0; bin < NB; ++bin)
    {
      for (std::size_t s = 0; s < K; ++s)
      {
        const double v = (s == 0 ? 100.0 * pb.library[0] : 10.0 * pa.library[s]) * prof[bin];
        a.profile[bin] += v;
        if (bin >= InterferenceResolver::CORE_BEGIN && bin < InterferenceResolver::CORE_END) a.core_area[s] += v;
      }
    }
    const std::vector<InterferenceResolver::Precursor> precursors{pb, pa, pc};
    const std::vector<InterferenceResolver::Window> windows{b, a, c};
    InterferenceResolver::Statistics stats;
    const auto f = InterferenceResolver::compute(precursors, windows, 7.0, 30.0 / 32, 1, &stats);
    double area = 0.0;
    for (double v : a.core_area) area += v;
    // b's scale from its unshared fragments is 100 (exact), frac = 1 (same apex), so a's fragment 0 is fully explained.
    const double expected_share = a.core_area[0] / area;
    require(near(f[4 + 0], expected_share), "explained share of a");
    require(f[4 + 2] > 0.0f, "residual library cosine of a rises");
    require(near(f[4 + 3], std::log1p(1.0)), "one claimant for a");
    // b is explained by a at a's abundance (10), a smaller share.
    require(f[0] > 0.0f && f[0] < f[4], "claimant b gets a smaller explained share");
    // c is alone in its isolation window.
    require(f[8 + 0] == 0.0f && f[8 + 3] == 0.0f && f[8 + 2] == 0.0f, "other isolation window untouched");
    require(stats.links == 2 && stats.used_links == 2 && stats.windows_with_claimant == 2, "link statistics");
  }

  void testNoOverlapNoSharedNoUnshared()
  {
    auto pb = precursor(300.0, 0), pa = precursor(1300.0, 0);
    pb.fragment_mz[0] = pa.fragment_mz[0] = 500.0;
    const auto prof = gaussian(15.5, 2.0);
    auto b = window(0, pb, 100.0, prof, 200.0), a = window(1, pa, 10.0, prof, 100.0);
    auto f = InterferenceResolver::compute({pb, pa}, {b, a}, 7.0, 30.0 / 32);
    require(f[4] == 0.0f && f[7] == 0.0f, "no RT overlap: no link");
    // Same RT, no shared fragment m/z within 7 ppm.
    pb.fragment_mz[0] = 500.01;
    b = window(0, pb, 100.0, prof, 100.0);
    f = InterferenceResolver::compute({pb, pa}, {b, a}, 7.0, 30.0 / 32);
    require(f[4] == 0.0f && f[7] == 0.0f, "no shared fragment: no link");
    // Shared, but the claimant has no unshared fragment with signal: it explains nothing.
    pb.fragment_mz[0] = 500.0;
    for (std::size_t s = 1; s < K; ++s) pb.fragment_mz[s] = 0.0, pb.library[s] = 0.0;
    b = window(0, pb, 100.0, prof, 100.0);
    f = InterferenceResolver::compute({pb, pa}, {b, a}, 7.0, 30.0 / 32);
    require(f[4] == 0.0f && f[7] == 0.0f, "claimant without unshared signal explains nothing");
    // Same precursor's own windows never claim each other.
    auto a2 = window(1, pa, 10.0, prof, 101.0);
    f = InterferenceResolver::compute({pa}, {window(0, pa, 10.0, prof), [&] { auto w = a2; w.precursor = 0; return w; }()}, 7.0, 30.0 / 32);
    require(f[0] == 0.0f && f[3] == 0.0f, "own windows are not claimants");
    // Mobility: the same pair links only when the 1/K0 difference is within the link width (or a 1/K0 is unknown).
    {
      auto mb = precursor(300.0, 0), ma = precursor(1300.0, 0);
      mb.fragment_mz[0] = ma.fragment_mz[0] = 500.0;
      const auto bw = window(0, mb, 100.0, prof), aw = window(1, ma, 10.0, prof);
      mb.im = 0.80;
      ma.im = 1.00;
      const auto apart = InterferenceResolver::compute({mb, ma}, {bw, aw}, 7.0, 30.0 / 32, 1, nullptr, 0.06);
      require(apart[4] == 0.0f && apart[7] == 0.0f, "different 1/K0: no link");
      const auto m_only = InterferenceResolver::compute({mb, ma}, {bw, aw}, 7.0, 30.0 / 32, 1, nullptr, 0.0);
      require(m_only[4] > 0.0f, "link width 0: m/z-only link as before");
      ma.im = 0.83;
      const auto close = InterferenceResolver::compute({mb, ma}, {bw, aw}, 7.0, 30.0 / 32, 1, nullptr, 0.06);
      require(close[4] == m_only[4], "1/K0 within the link width: same link");
      ma.im = 0.0;
      const auto unknown = InterferenceResolver::compute({mb, ma}, {bw, aw}, 7.0, 30.0 / 32, 1, nullptr, 0.06);
      require(unknown[4] == m_only[4], "unknown 1/K0: m/z-only link");
    }
  }

  /// Claim filter: only ranked windows claim, only from lower-ranked windows of other families.
  void testClaimFilter()
  {
    auto pb = precursor(300.0, 0), pa = precursor(1300.0, 0);
    pb.fragment_mz[0] = pa.fragment_mz[0] = 500.0;
    const auto prof = gaussian(15.5, 2.0);
    const auto b = window(0, pb, 100.0, prof), a = window(1, pa, 10.0, prof);
    const auto plain = InterferenceResolver::compute({pb, pa}, {b, a}, 7.0, 30.0 / 32);
    require(plain[4] > 0.0f && plain[0] > 0.0f, "unfiltered: b and a claim each other");
    const double nan = std::numeric_limits<double>::quiet_NaN();
    // b ranks above a: b claims a, a does not claim b (lower rank); identical numbers to the unfiltered claim on a.
    std::vector<double> rank{2.0, 1.0}, own{2.0, 1.0};
    std::vector<std::uint64_t> family{10, 20};
    InterferenceResolver::ClaimFilter cf{&rank, &own, &family};
    auto f = InterferenceResolver::compute({pb, pa}, {b, a}, 7.0, 30.0 / 32, 1, nullptr, 0.0, &cf);
    require(f[4] == plain[4] && f[7] == plain[7], "higher-ranked claimant: same claim as unfiltered");
    require(f[0] == 0.0f && f[3] == 0.0f, "lower-ranked window does not claim");
    // b not a claimant (NaN rank): nothing claims.
    rank = {nan, 1.0};
    f = InterferenceResolver::compute({pb, pa}, {b, a}, 7.0, 30.0 / 32, 1, nullptr, 0.0, &cf);
    require(f[4] == 0.0f && f[0] == 0.0f, "non-claimant claims nothing");
    // Same family (e.g. the pair partner or a charge sibling): no claim even with a higher rank.
    rank = {2.0, 1.0};
    family = {10, 10};
    f = InterferenceResolver::compute({pb, pa}, {b, a}, 7.0, 30.0 / 32, 1, nullptr, 0.0, &cf);
    require(f[4] == 0.0f, "same family never claims");
    // Label-blind: swapping which window is called target or decoy cannot matter (the filter has no labels); the
    // result depends only on ranks, families and data. Equal ranks: neither claims.
    family = {10, 20};
    rank = {1.0, 1.0};
    own = {1.0, 1.0};
    f = InterferenceResolver::compute({pb, pa}, {b, a}, 7.0, 30.0 / 32, 1, nullptr, 0.0, &cf);
    require(f[4] == 0.0f && f[0] == 0.0f, "equal rank: no claim");
    // Thread independence with a filter.
    rank = {2.0, 1.0};
    own = {2.0, 1.0};
    const auto one = InterferenceResolver::compute({pb, pa}, {b, a}, 7.0, 30.0 / 32, 1, nullptr, 0.0, &cf);
    const auto four = InterferenceResolver::compute({pb, pa}, {b, a}, 7.0, 30.0 / 32, 4, nullptr, 0.0, &cf);
    require(one == four, "filtered result independent of thread count");
    // Bad filter sizes throw.
    std::vector<double> short_rank{1.0};
    InterferenceResolver::ClaimFilter bad{&short_rank, &own, &family};
    bool threw = false;
    try { InterferenceResolver::compute({pb, pa}, {b, a}, 7.0, 30.0 / 32, 1, nullptr, 0.0, &bad); } catch (const std::invalid_argument&) { threw = true; }
    require(threw, "mis-sized filter throws");
  }

  /// Index edge cases: an unused precursor with a very large isolation index, a very small tolerance (64-bit bin keys and
  /// wider index bins), and a rank of +infinity (not a claimant, as in the filtered-only search).
  void testIndexEdgeCases()
  {
    auto pb = precursor(300.0, 0), pa = precursor(1300.0, 0);
    pb.fragment_mz[0] = pa.fragment_mz[0] = 500.0;
    const auto prof = gaussian(15.5, 2.0);
    const auto b = window(0, pb, 100.0, prof), a = window(1, pa, 10.0, prof);
    const auto ref = InterferenceResolver::compute({pb, pa}, {b, a}, 7.0, 30.0 / 32);
    require(ref[4] > 0.0f, "reference: b claims a");
    const auto unused = precursor(2300.0, 1000000000);
    require(InterferenceResolver::compute({pb, pa, unused}, {b, a}, 7.0, 30.0 / 32) == ref, "unused sparse isolation index: same result");
    InterferenceResolver::Statistics stats;
    require(InterferenceResolver::compute({pb, pa}, {b, a}, 0.001, 30.0 / 32, 2, &stats) == ref, "0.001 ppm: the exact match links");
    require(stats.links == 2, "0.001 ppm: both directions link");
    // All fragments at one m/z (log span 0) and 1e-13 ppm: the bin keys stay in range, and the exact match links.
    InterferenceResolver::Precursor p1, p2;
    p1.isolation = p2.isolation = 0;
    p1.fragment_mz[0] = p2.fragment_mz[0] = 500.0;
    p1.library[0] = p2.library[0] = 1.0;
    const auto w1 = window(0, p1, 100.0, prof), w2 = window(1, p2, 10.0, prof);
    InterferenceResolver::Statistics tiny;
    InterferenceResolver::compute({p1, p2}, {w1, w2}, 1e-13, 30.0 / 32, 1, &tiny);
    require(tiny.links == 2, "1e-13 ppm, one m/z: both directions link");
    p1.isolation = -1;
    const auto alone = InterferenceResolver::compute({p1}, {w1}, 1e-13, 30.0 / 32);
    require(alone[0] == 0.0f && alone[3] == 0.0f, "1e-13 ppm, no isolation window: default features");
    // A tolerance of 10^6 ppm or more is not a relative tolerance.
    bool threw = false;
    try { InterferenceResolver::compute({pb, pa}, {b, a}, 1e6, 30.0 / 32); } catch (const std::invalid_argument&) { threw = true; }
    require(threw, "10^6 ppm throws");
    // A subnormal m/z at 750000 ppm: tol x m rounds to m, so |m - 0| <= tol x m. The unused positions of b (m/z 0) must
    // still not match. b's slot 0 is absent, its slot 1 matches a's fragment, and its slot 2 gives the scale.
    {
      const double sub = std::numeric_limits<double>::denorm_min();
      InterferenceResolver::Precursor qa, qb;
      qa.isolation = qb.isolation = 0;
      qa.fragment_mz[0] = sub;
      qa.library[0] = 1.0;
      qb.fragment_mz[1] = sub;
      qb.fragment_mz[2] = 500.0;
      qb.library[1] = qb.library[2] = 1.0;
      const auto wb = window(0, qb, 100.0, prof), wa = window(1, qa, 10.0, prof);
      const auto f = InterferenceResolver::compute({qb, qa}, {wb, wa}, 750000.0, 30.0 / 32);
      require(f[4] > 0.0f, "subnormal m/z: b explains a through its slot 1, not an unused position");
    }

    // +infinity rank: not a claimant, in the filtered-only search and in the combined search.
    std::vector<double> rank{std::numeric_limits<double>::infinity(), 1.0}, own{0.0, 0.0};
    std::vector<std::uint64_t> family{10, 20};
    const InterferenceResolver::ClaimFilter cf{&rank, &own, &family};
    const auto filtered = InterferenceResolver::compute({pb, pa}, {b, a}, 7.0, 30.0 / 32, 1, nullptr, 0.0, &cf);
    require(filtered[4] == 0.0f, "+infinity rank does not claim");
    std::vector<float> claims;
    InterferenceResolver::computeWithClaims({pb, pa}, {b, a}, 7.0, 30.0 / 32, 1, nullptr, 0.0, cf, claims);
    require(claims == filtered, "+infinity rank: combined search equals the filtered search");
  }

  /// Brute-force reference (all pairs) against the sweep, on random data; also thread independence.
  void testRandomAgainstBruteForce()
  {
    std::mt19937_64 rng(7);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    const std::size_t np = 300;
    std::vector<InterferenceResolver::Precursor> precursors(np);
    std::vector<double> pool;
    for (int i = 0; i < 60; ++i) pool.push_back(200.0 + 1000.0 * u(rng));
    for (auto& p : precursors)
    {
      p.isolation = static_cast<std::int32_t>(u(rng) * 3);
      for (std::size_t s = 0; s < K; ++s)
      {
        if (u(rng) < 0.1) continue;
        p.fragment_mz[s] = u(rng) < 0.3 ? pool[static_cast<std::size_t>(u(rng) * pool.size())] * (1.0 + (u(rng) - 0.5) * 8e-6)
                                        : 200.0 + 1500.0 * u(rng);
        p.library[s] = 0.05 + u(rng);
      }
    }
    std::vector<InterferenceResolver::Window> windows;
    for (std::uint32_t p = 0; p < np; ++p)
    {
      for (int k = 0; k < 3; ++k)
      {
        InterferenceResolver::Window w;
        w.precursor = p;
        w.rt_apex = 100.0 + 200.0 * u(rng);
        w.rt_start = w.rt_apex - 1.0 - 4.0 * u(rng);
        w.rt_end = w.rt_apex + 1.0 + 4.0 * u(rng);
        for (auto& v : w.profile) v = u(rng) < 0.3 ? 0.0 : 1000.0 * u(rng);
        for (std::size_t s = 0; s < K; ++s) w.core_area[s] = precursors[p].fragment_mz[s] > 0.0 && u(rng) > 0.2 ? 1000.0 * u(rng) : 0.0;
        windows.push_back(w);
      }
    }
    const auto one = InterferenceResolver::compute(precursors, windows, 7.0, 30.0 / 32, 1);
    const auto four = InterferenceResolver::compute(precursors, windows, 7.0, 30.0 / 32, 4);
    require(one == four, "result independent of thread count");

    // One search for both feature sets equals the two separate calls, for any thread count and with mobility links.
    {
      for (std::size_t p = 0; p < np; ++p) precursors[p].im = u(rng) < 0.2 ? 0.0 : 0.8 + 0.1 * u(rng);
      std::vector<double> rank(windows.size()), own(windows.size());
      std::vector<std::uint64_t> family(windows.size());
      for (std::size_t i = 0; i < windows.size(); ++i)
      {
        const double r = u(rng);
        rank[i] = r < 0.2 ? std::numeric_limits<double>::quiet_NaN()
                  : r < 0.25 ? std::numeric_limits<double>::infinity()
                  : r < 0.3  ? -std::numeric_limits<double>::infinity()
                             : u(rng);
        own[i] = u(rng);
        family[i] = windows[i].precursor / 4;
      }
      const InterferenceResolver::ClaimFilter cf{&rank, &own, &family};
      InterferenceResolver::Statistics s_plain, s_both;
      const auto plain = InterferenceResolver::compute(precursors, windows, 7.0, 30.0 / 32, 2, &s_plain, 0.05);
      const auto claim = InterferenceResolver::compute(precursors, windows, 7.0, 30.0 / 32, 2, nullptr, 0.05, &cf);
      for (int threads : {1, 3})
      {
        std::vector<float> claim_both;
        const auto plain_both = InterferenceResolver::computeWithClaims(precursors, windows, 7.0, 30.0 / 32, threads, &s_both, 0.05, cf, claim_both);
        require(plain_both == plain && claim_both == claim, "one search gives both feature sets");
        require(s_both.pairs_tested == s_plain.pairs_tested && s_both.links == s_plain.links && s_both.used_links == s_plain.used_links &&
                  s_both.windows_with_claimant == s_plain.windows_with_claimant && s_both.entries_scanned == s_plain.entries_scanned,
                "statistics describe the plain set");
      }
      require(s_plain.entries_scanned >= s_plain.entries_accepted && s_plain.entries_accepted >= s_plain.pairs_tested,
              "scanned >= accepted >= distinct partner windows");
      require(claim != plain, "the filter changes some features");
    }
    // Brute force: every pair, without the sweep. The tolerances cover the three index paths: 7 ppm (scan cursors),
    // 2 ppm (more than 2^20 index bins: no cursors) and 0.5 ppm (more than 2^22 bins: wider index bins). With a claim
    // filter, only windows that pass it are candidates.
    const auto brute = [&](double ppm, const InterferenceResolver::ClaimFilter* cf, const std::vector<float>& got)
    {
    const double tol = ppm * 1e-6;
    for (std::size_t ai = 0; ai < windows.size(); ++ai)
    {
      const auto& a = windows[ai];
      const auto& pa = precursors[a.precursor];
      std::array<double, K> contribution{};
      std::size_t claimants = 0;
      // nearest claimant window per precursor
      std::vector<long> best(np, -1);
      for (std::size_t bi = 0; bi < windows.size(); ++bi)
      {
        const auto& b = windows[bi];
        if (b.precursor == a.precursor || precursors[b.precursor].isolation != pa.isolation) continue;
        if (b.rt_start > a.rt_end || b.rt_end < a.rt_start) continue;
        if (cf && !(std::isfinite((*cf->rank)[bi]) && (*cf->rank)[bi] > (*cf->own)[ai] && (*cf->family)[bi] != (*cf->family)[ai])) continue;
        bool shared = false;
        for (std::size_t i = 0; i < K && !shared; ++i)
          for (std::size_t j = 0; j < K && !shared; ++j)
            shared = pa.fragment_mz[i] > 0.0 && precursors[b.precursor].fragment_mz[j] > 0.0 &&
                     std::abs(pa.fragment_mz[i] - precursors[b.precursor].fragment_mz[j]) <= tol * pa.fragment_mz[i];
        if (!shared) continue;
        auto& cur = best[b.precursor];
        if (cur < 0 || std::abs(a.rt_apex - b.rt_apex) < std::abs(a.rt_apex - windows[cur].rt_apex)) cur = static_cast<long>(bi);
      }
      for (std::size_t q = 0; q < np; ++q)
      {
        if (best[q] < 0) continue;
        const auto& b = windows[best[q]];
        const auto& pb = precursors[q];
        std::array<int, K> a_to_b, b_to_a;
        a_to_b.fill(-1);
        b_to_a.fill(-1);
        for (std::size_t i = 0; i < K; ++i)
          for (std::size_t j = 0; j < K; ++j)
            if (pa.fragment_mz[i] > 0.0 && pb.fragment_mz[j] > 0.0 && std::abs(pa.fragment_mz[i] - pb.fragment_mz[j]) <= tol * pa.fragment_mz[i])
            {
              if (a_to_b[i] < 0) a_to_b[i] = static_cast<int>(j);
              if (b_to_a[j] < 0) b_to_a[j] = static_cast<int>(i);
            }
        std::vector<double> r;
        for (std::size_t g = 0; g < K; ++g)
          if (b_to_a[g] < 0 && pb.library[g] > 0.0 && b.core_area[g] > 0.0) r.push_back(b.core_area[g] / pb.library[g]);
        if (r.empty()) continue;
        std::sort(r.begin(), r.end());
        const double scale = r.size() % 2 ? r[r.size() / 2] : 0.5 * (r[r.size() / 2 - 1] + r[r.size() / 2]);
        const long shift = static_cast<long>(std::nearbyint((a.rt_apex - b.rt_apex) / (30.0 / 32)));
        const long lo = std::clamp(12L + shift, 0L, 32L), hi = std::clamp(20L + shift, 0L, 32L);
        double own = 0.0, in = 0.0;
        for (long k = 12; k < 20; ++k) own += b.profile[k];
        for (long k = lo; k < hi; ++k) in += b.profile[k];
        const double frac = own > 0.0 ? in / own : 0.0;
        double total = 0.0;
        for (std::size_t f = 0; f < K; ++f)
          if (a_to_b[f] >= 0)
          {
            contribution[f] += scale * pb.library[a_to_b[f]] * frac;
            total += scale * pb.library[a_to_b[f]] * frac;
          }
        if (total > 0.0) ++claimants;
      }
      double observed = 0.0, explained = 0.0;
      for (std::size_t f = 0; f < K; ++f)
      {
        observed += a.core_area[f];
        explained += std::min(a.core_area[f], contribution[f]);
      }
      const double share = observed > 0.0 ? explained / observed : 0.0;
      require(near(got[ai * 4 + 0], share, 1e-4), "explained share equals brute force");
      require(near(got[ai * 4 + 3], std::log1p(static_cast<double>(claimants)), 1e-5), "claimant count equals brute force");
    }
    };
    for (double ppm : {7.0, 2.0, 0.5})
    {
      std::vector<double> rank(windows.size()), own(windows.size());
      std::vector<std::uint64_t> family(windows.size());
      for (std::size_t i = 0; i < windows.size(); ++i)
      {
        const double r = u(rng);
        rank[i] = r < 0.2 ? std::numeric_limits<double>::quiet_NaN() : r < 0.25 ? std::numeric_limits<double>::infinity() : u(rng);
        own[i] = u(rng);
        family[i] = windows[i].precursor / 4;
      }
      const InterferenceResolver::ClaimFilter cf{&rank, &own, &family};
      std::vector<float> claims;
      const auto plain = InterferenceResolver::computeWithClaims(precursors, windows, ppm, 30.0 / 32, 2, nullptr, 0.0, cf, claims);
      require(plain == InterferenceResolver::compute(precursors, windows, ppm, 30.0 / 32, 3), "combined plain set equals compute");
      require(claims == InterferenceResolver::compute(precursors, windows, ppm, 30.0 / 32, 1, nullptr, 0.0, &cf), "combined claim set equals compute");
      brute(ppm, nullptr, plain);
      brute(ppm, &cf, claims);
    }
    require(one == InterferenceResolver::compute(precursors, windows, 7.0, 30.0 / 32, 2, nullptr, 0.0), "mobility values without links change nothing");
  }

  /// 128 nearer candidates of the fragment index that share no fragment (10 ppm off) and one farther claimant that
  /// shares fragment 0. The limit counts only candidates that share a fragment, so the claimant keeps its place.
  void testLimitAfterFragmentTest()
  {
    auto pa = precursor(1300.0, 0), pb = precursor(300.0, 0);
    pa.fragment_mz[0] = pb.fragment_mz[0] = 500.0;
    const auto prof = gaussian(15.5, 2.0);
    std::vector<InterferenceResolver::Precursor> precursors{pa, pb};
    std::vector<InterferenceResolver::Window> windows{window(0, pa, 10.0, prof, 100.0), window(1, pb, 100.0, prof, 101.0)};
    const auto alone = InterferenceResolver::compute(precursors, windows, 7.0, 30.0 / 32);
    require(alone[0] > 0.0f && near(alone[3], std::log1p(1.0)), "the claimant explains a part of a");
    for (std::size_t i = 0; i < 128; ++i)
    {
      auto pc = precursor(5000.0 + 250.0 * static_cast<double>(i), 0);
      pc.fragment_mz[0] = 500.005;
      precursors.push_back(pc);
      windows.push_back(window(static_cast<std::uint32_t>(2 + i), pc, 100.0, prof, 100.5));
    }
    const auto limited = InterferenceResolver::compute(precursors, windows, 7.0, 30.0 / 32);
    require(std::equal(alone.begin(), alone.begin() + 4, limited.begin()), "the claimant keeps its place");
  }

  /// More than 128 claimant precursors: only the nearest 128 count, for any window order and thread count.
  void testNearestClaimants()
  {
    const std::size_t n = 300;
    std::vector<InterferenceResolver::Precursor> precursors;
    std::vector<InterferenceResolver::Window> windows;
    for (std::size_t i = 0; i <= n; ++i)
    {
      // Every precursor shares only fragment 0. Window 0 is the target, the apex of claimant i is 0.01 s x i away.
      auto p = precursor(600.0 + 0.1 * static_cast<double>(i), 0);
      p.fragment_mz[0] = 500.0;
      precursors.push_back(p);
      const double apex = 100.0 + (i % 2 ? 1.0 : -1.0) * 0.01 * static_cast<double>(i);
      windows.push_back(window(static_cast<std::uint32_t>(i), p, i == 0 ? 1e6 : 1.0, gaussian(15.5, 2.0), apex));
      windows.back().rt_start = 90.0;
      windows.back().rt_end = 110.0;
    }
    const auto all = InterferenceResolver::compute(precursors, windows, 7.0, 30.0 / 32);
    require(near(all[3], std::log1p(128.0)), "128 claimants count");
    const auto nearest = InterferenceResolver::compute({precursors.begin(), precursors.begin() + 129}, {windows.begin(), windows.begin() + 129}, 7.0, 30.0 / 32);
    require(std::equal(nearest.begin(), nearest.begin() + 4, all.begin()), "the nearest claimants count, not any 128");
    std::mt19937_64 rng(3);
    std::vector<std::size_t> order(n + 1);
    for (std::size_t i = 0; i <= n; ++i) order[i] = i;
    for (int threads : {1, 2, 4})
    {
      std::shuffle(order.begin(), order.end(), rng);
      std::vector<InterferenceResolver::Window> shuffled;
      for (const auto i : order) shuffled.push_back(windows[i]);
      const auto got = InterferenceResolver::compute(precursors, shuffled, 7.0, 30.0 / 32, threads);
      for (std::size_t j = 0; j <= n; ++j)
        require(std::equal(got.begin() + 4 * j, got.begin() + 4 * j + 4, all.begin() + 4 * order[j]), "independent of window order and threads");
    }
  }

  /// 127 near claimants, then 3000 candidates that share no fragment (10 ppm off), then two farther claimants. The
  /// nearer of the two takes the last place, the farther one does not count. This pattern makes many small steps if
  /// each step holds only one candidate for each free place.
  void testManyCandidatesWithoutSharedFragment()
  {
    const auto prof = gaussian(15.5, 2.0);
    std::vector<InterferenceResolver::Precursor> precursors;
    std::vector<InterferenceResolver::Window> windows;
    const auto add = [&](double base, double mz0, double abundance, double apex)
    {
      auto p = precursor(base, 0);
      p.fragment_mz[0] = mz0;
      windows.push_back(window(static_cast<std::uint32_t>(precursors.size()), p, abundance, prof, apex));
      precursors.push_back(p);
    };
    add(1300.0, 500.0, 1e6, 100.0);
    for (std::size_t i = 0; i < 127; ++i) add(100000.0 + 250.0 * static_cast<double>(i), 500.0, 100.0, 100.0 + 0.001 * static_cast<double>(i + 1));
    add(200000.0, 500.0, 100.0, 101.0);
    add(200250.0, 500.0, 100.0, 101.5);
    const std::size_t kept = precursors.size() - 1;  // the target, the 127 near claimants and the nearer far claimant
    for (std::size_t i = 0; i < 3000; ++i) add(300000.0 + 250.0 * static_cast<double>(i), 500.005, 100.0, 100.5);
    const auto all = InterferenceResolver::compute(precursors, windows, 7.0, 30.0 / 32);
    require(near(all[3], std::log1p(128.0)), "128 claimants count");
    const auto expected = InterferenceResolver::compute({precursors.begin(), precursors.begin() + static_cast<std::ptrdiff_t>(kept)},
                                                        {windows.begin(), windows.begin() + static_cast<std::ptrdiff_t>(kept)}, 7.0, 30.0 / 32);
    require(std::equal(expected.begin(), expected.begin() + 4, all.begin()), "the nearer far claimant takes the last place");
  }
}

int main()
{
  try
  {
    testExplainedShare();
    testNoOverlapNoSharedNoUnshared();
    testClaimFilter();
    testIndexEdgeCases();
    testRandomAgainstBruteForce();
    testLimitAfterFragmentTest();
    testNearestClaimants();
    testManyCandidatesWithoutSharedFragment();
  }
  catch (const std::exception& error)
  {
    std::cerr << "OpenDIAInterference_test failed: " << error.what() << '\n';
    return 1;
  }
  std::cout << "OpenDIAInterference_test passed\n";
  return 0;
}
