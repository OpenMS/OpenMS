// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <features/Interference.h>

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace OpenMS::OpenDIA
{
  namespace
  {
    using Resolver = InterferenceResolver;
    constexpr std::size_t K = Resolver::FRAGMENTS;
    constexpr std::size_t C0 = Resolver::CORE_BEGIN;
    constexpr std::size_t C1 = Resolver::CORE_END;
    constexpr long NB = static_cast<long>(Resolver::BINS);
    /// Upper limit of fragment index bins over the m/z span of the fragments (16 MiB per bin table).
    constexpr double MAX_INDEX_BINS = 1 << 22;
    /// Lower limit of the index bin width in log(m/z) (about 0.001 ppm). |log(m/z)| <= 745 for a positive finite double,
    /// so every bin key is below 10^12 in magnitude.
    constexpr double MIN_INDEX_BIN_WIDTH = 1e-9;
    /// Upper limit of bins for the per-thread scan cursors (4 MiB per thread). Above it, each search starts at the bin start.
    constexpr std::size_t MAX_CURSOR_BINS = 1 << 20;

    /// Fragments of one precursor sorted by m/z, with their slots, for the binary-search shared-fragment test.
    struct SortedFragments
    {
      std::array<double, K> mz{};
      std::array<std::uint8_t, K> slot{};
      std::uint8_t count = 0;
    };

    SortedFragments sortFragments(const Resolver::Precursor& p)
    {
      SortedFragments s;
      std::array<std::uint8_t, K> order{};
      for (std::size_t k = 0; k < K; ++k)
      {
        // Absent fragments (m/z 0) and m/z values that are not finite match nothing, so they are left out.
        if (std::isfinite(p.fragment_mz[k]) && p.fragment_mz[k] > 0.0) order[s.count++] = static_cast<std::uint8_t>(k);
      }
      std::stable_sort(order.begin(), order.begin() + s.count,
                       [&](std::uint8_t x, std::uint8_t y) { return p.fragment_mz[x] < p.fragment_mz[y]; });
      for (std::size_t i = 0; i < s.count; ++i)
      {
        s.mz[i] = p.fragment_mz[order[i]];
        s.slot[i] = order[i];
      }
      return s;
    }

    /**
      Shared-fragment maps of the ordered pair (a, b), as features_I.py: a_to_b[i] is the lowest slot of b within
      tol x mz_a[i] of a's fragment i, b_to_a[j] the lowest slot of a whose window contains b's fragment j (-1 none).
      The tolerance is always relative to a's fragment m/z. Returns whether any fragment is shared.
      Every fragment of a is tested against the sb.count sorted fragments of b without branches (a test on sorted lists
      mispredicts too often, and at most 12 x 12 pairs is cheap). The maps take minima, so the visiting order does not
      change them.
    */
    bool sharedFragments(const SortedFragments& sa, const SortedFragments& sb, double tol, std::array<std::int8_t, K>& a_to_b,
                         std::array<std::int8_t, K>& b_to_a)
    {
      a_to_b.fill(-1);
      b_to_a.fill(-1);
      bool any = false;
      // Only the sb.count sorted positions take part. Unused positions hold m/z 0, which can pass the test when tol x m
      // rounds to m (a subnormal m), so the mask drops them.
      const std::uint32_t valid = (1U << sb.count) - 1U;
      for (std::size_t ia = 0; ia < sa.count; ++ia)
      {
        const double m = sa.mz[ia];
        const double half = tol * m;
        std::uint8_t hit[K];
        for (std::size_t p = 0; p < K; ++p) hit[p] = std::abs(m - sb.mz[p]) <= half;  // exact form of the reference test
        std::uint32_t mask = 0;
        for (std::size_t p = 0; p < K; ++p) mask |= static_cast<std::uint32_t>(hit[p]) << p;
        mask &= valid;
        if (mask == 0) continue;
        any = true;
        const auto i = static_cast<std::int8_t>(sa.slot[ia]);
        for (; mask != 0; mask &= mask - 1)
        {
          const auto j = static_cast<std::int8_t>(sb.slot[static_cast<std::size_t>(std::countr_zero(mask))]);
          if (a_to_b[i] < 0 || j < a_to_b[i]) a_to_b[i] = j;
          if (b_to_a[j] < 0 || i < b_to_a[j]) b_to_a[j] = i;
        }
      }
      return any;
    }

    /**
      First entry in [e0, e1) of a non-decreasing reach with reach >= x (std::lower_bound), searched from a previous
      answer c in [e0, e1]: backwards by binary search when x is below it, else forward by doubling steps.
    */
    std::size_t scanStart(const std::vector<double>& reach, std::size_t e0, std::size_t e1, std::size_t c, double x)
    {
      const auto at = [&](std::size_t lo, std::size_t hi)
      { return static_cast<std::size_t>(std::lower_bound(reach.begin() + lo, reach.begin() + hi, x) - reach.begin()); };
      if (c > e0 && reach[c - 1] >= x) return at(e0, c);
      std::size_t lo = c, step = 1;
      while (lo + step < e1 && reach[lo + step - 1] < x)
      {
        lo += step;
        step *= 2;
      }
      return at(lo, std::min(lo + step, e1));
    }

    /// Median of at most K values (insertion sort; n is small).
    double medianInPlace(double* v, std::size_t n)
    {
      for (std::size_t i = 1; i < n; ++i)
      {
        const double x = v[i];
        std::size_t j = i;
        for (; j > 0 && v[j - 1] > x; --j) v[j] = v[j - 1];
        v[j] = x;
      }
      return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
    }

    double sqrtCosine(const std::array<double, K>& x, const std::array<double, K>& lib)
    {
      double dot = 0.0, xs = 0.0, ls = 0.0;
      for (std::size_t k = 0; k < K; ++k)
      {
        dot += std::sqrt(x[k]) * std::sqrt(lib[k]);
        xs += x[k];
        ls += lib[k];
      }
      return dot / std::sqrt(xs * ls + 1e-12);
    }

    /// What a claimant window contributes, copied in group order (by rt_start) so that the claimants of a window, which
    /// all overlap it in RT, are read from a few nearby megabytes instead of the whole run's window and precursor arrays.
    struct Packed
    {
      SortedFragments fragments;                          ///< Fragments of the window's precursor, sorted by m/z.
      std::array<double, K> library;                      ///< Library intensities of the window's precursor.
      std::array<double, K> core_area;
      double rt_apex;
      std::array<double, Resolver::BINS + 1> cumulative;  ///< Cumulative summed profile.
    };

    /// Hint that the claimant data at p (fragments, library, core areas and apex: the first 320 bytes) will be read soon.
    /// No effect where the compiler offers no prefetch.
    inline void prefetchClaimant([[maybe_unused]] const Packed* p)
    {
#if defined(__GNUC__) || defined(__clang__)
      const char* c = reinterpret_cast<const char*>(p);
      for (int line = 0; line < 5; ++line) __builtin_prefetch(c + 64 * line);
#endif
    }

    struct Claim
    {
      std::uint32_t precursor;  ///< The claimant precursor.
      std::uint32_t pos;  ///< Position of the claimant window in the isolation group (index into the packed data).
      std::array<std::int8_t, K> a_to_b;
      std::array<std::int8_t, K> b_to_a;
    };

    /// Partner windows of one claimant precursor of a: the nearest window (ties by window index) and their count.
    struct Candidate
    {
      std::uint32_t precursor;
      std::uint32_t window;
      double distance;
      std::uint32_t pos;
      std::uint32_t windows;  ///< Distinct partner windows of this precursor.
    };

    /**
      Partner windows of a, reduced on the fly to the nearest window per claimant precursor (ties by window index),
      which is what sorting all partner windows by (precursor, distance, window) and taking each precursor's first
      gave. slot[local precursor] holds the index into `best` (-1 none).
    */
    struct Reduction
    {
      std::vector<Candidate> best;
      std::vector<std::int32_t> slot;

      void add(std::uint32_t local_precursor, const Candidate& cand)
      {
        if (slot[local_precursor] < 0)
        {
          slot[local_precursor] = static_cast<std::int32_t>(best.size());
          best.push_back(cand);
          return;
        }
        Candidate& b = best[static_cast<std::size_t>(slot[local_precursor])];
        ++b.windows;
        if (cand.distance < b.distance || (cand.distance == b.distance && cand.window < b.window))
        {
          b.window = cand.window;
          b.distance = cand.distance;
          b.pos = cand.pos;
        }
      }

      void clear(const std::vector<std::uint32_t>& local_pid)
      {
        for (const auto& b : best) slot[local_pid[b.pos]] = -1;
        best.clear();
      }
    };

    struct Counts
    {
      std::size_t pairs = 0, links = 0, used = 0, with_claimant = 0;
    };

    /// Claimant precursors that take part in the features of one window: the nearest ones (by distance, then window,
    /// then precursor) that share a fragment with the window. Candidates of the fragment index that share no fragment
    /// take no place. Measured on PXD046444 (Exploris, Astral), PXD049412 (low FAIMS) and PXD028735 (diaPASEF), 6 runs
    /// each, precursors per run at entrapment FDP 1 %:
    /// - A limit before the fragment test, against no limit: the nearest 64 candidates lost 1.8 % (Exploris) and 4.4 %
    ///   (low FAIMS). The nearest 128 lost 0.7 % and 2.4 %. Astral changed by less than 0.2 %. With 128 the low FAIMS
    ///   run stage took 2108 s instead of 2669 s.
    /// - This limit, against the nearest 128 candidates: 128 gave +1.2 % (Exploris), +2.1 % (low FAIMS), -0.2 % (Astral)
    ///   and -0.1 % (diaPASEF). In two measurements each, the run stage took 4 to 20 % longer on Exploris and 10 to 11 %
    ///   longer on low FAIMS. 64 and 96 changed the precursors by less than 1 % on each set. No limit gave +0.7 %,
    ///   +2.5 %, -0.1 % and -0.2 %, and the low FAIMS run stage took 2663 s.
    constexpr std::size_t MAX_CLAIMANTS = 128;

    /**
      The four features of window a from its reduced partners: the MAX_CLAIMANTS nearest that share a fragment with a,
      sorted here by claimant precursor (the order of the former sort, which fixes the summation order). Writes nothing
      when no partner shares a fragment, so the row keeps its default (zeros and the plain library cosine).
    */
    void resolveWindow(std::vector<Candidate>& best, const Resolver::Window& a, const Resolver::Precursor& pa, const SortedFragments& sa,
                       const std::vector<Packed>& packed, double tol, double rt_bin_seconds, std::vector<Claim>& claims, float* o, Counts& n)
    {
      claims.clear();
      // (distance, window, precursor) is a total order, so the nearest set does not depend on the input order.
      const auto nearer = [](const Candidate& x, const Candidate& y)
      {
        if (x.distance != y.distance) return x.distance < y.distance;
        if (x.window != y.window) return x.window < y.window;
        return x.precursor < y.precursor;
      };
      // In steps, the nearest untested candidates go to the front. The loop tests them in the order of nearer and stops
      // at MAX_CLAIMANTS claims. Thus the claims are the sharing candidates of the shortest nearest prefix that holds
      // MAX_CLAIMANTS of them. The first step holds one candidate for each free place. A later step holds at least the
      // number of tested candidates, so the partitions take O(n log n) also when few candidates share a fragment. The
      // loop sorts a step that holds more candidates than free places. Fragment sharing depends
      // only on the two precursors, so the loop tests it once per claimant precursor. That precursor's nearest window
      // is its claimant window. best keeps all its entries: Reduction::clear() resets the slot of each.
      std::size_t tested = 0;
      while (claims.size() < MAX_CLAIMANTS && tested < best.size())
      {
        const std::size_t free_places = MAX_CLAIMANTS - claims.size();
        const std::size_t end = std::min(best.size(), tested + std::max(free_places, tested));
        const auto first = best.begin() + static_cast<std::ptrdiff_t>(tested);
        const auto last = best.begin() + static_cast<std::ptrdiff_t>(end);
        if (end < best.size()) std::nth_element(first, last - 1, best.end(), nearer);
        if (end - tested > free_places) std::sort(first, last, nearer);
        for (; tested < end && claims.size() < MAX_CLAIMANTS; ++tested)
        {
          const Candidate& b = best[tested];
          n.pairs += b.windows;
          Claim claim;
          if (!sharedFragments(sa, packed[b.pos].fragments, tol, claim.a_to_b, claim.b_to_a)) continue;
          n.links += b.windows;
          claim.precursor = b.precursor;
          claim.pos = b.pos;
          claims.push_back(claim);
        }
      }
      if (claims.empty()) return;
      std::sort(claims.begin(), claims.end(), [](const Claim& x, const Claim& y) { return x.precursor < y.precursor; });
      ++n.with_claimant;
      std::array<double, K> contribution{};
      std::size_t claimants = 0;
      double ratios[K];
      for (const Claim& claim : claims)
      {
        ++n.used;
        const Packed& b = packed[claim.pos];
        std::size_t count = 0;
        for (std::size_t g = 0; g < K; ++g)
        {
          if (claim.b_to_a[g] < 0 && b.library[g] > 0.0 && b.core_area[g] > 0.0) ratios[count++] = b.core_area[g] / std::max(b.library[g], 1e-12);
        }
        if (count == 0) continue;
        const double scale = medianInPlace(ratios, count);
        const long shift = static_cast<long>(std::nearbyint((a.rt_apex - b.rt_apex) / rt_bin_seconds));
        const long lo = std::clamp(static_cast<long>(C0) + shift, 0L, NB);
        const long hi = std::clamp(static_cast<long>(C1) + shift, 0L, NB);
        const auto& cb = b.cumulative;
        const double own = cb[C1] - cb[C0];
        const double frac = own > 0.0 ? (cb[hi] - cb[lo]) / std::max(own, 1e-12) : 0.0;
        double total = 0.0;
        for (std::size_t f = 0; f < K; ++f)
        {
          if (claim.a_to_b[f] < 0) continue;
          const double e = scale * b.library[static_cast<std::size_t>(claim.a_to_b[f])] * frac;
          contribution[f] += e;
          total += e;
        }
        if (total > 0.0) ++claimants;
      }
      std::array<double, K> residual{};
      double observed = 0.0, explained = 0.0;
      for (std::size_t f = 0; f < K; ++f)
      {
        const double e = std::min(a.core_area[f], contribution[f]);
        residual[f] = a.core_area[f] - e;
        observed += a.core_area[f];
        explained += e;
      }
      const double c_res = sqrtCosine(residual, pa.library);
      const double c_obs = sqrtCosine(a.core_area, pa.library);
      o[0] = static_cast<float>(observed > 0.0 ? explained / std::max(observed, 1e-12) : 0.0);
      o[1] = static_cast<float>(c_res);
      o[2] = static_cast<float>(c_res - c_obs);
      o[3] = static_cast<float>(std::log1p(static_cast<double>(claimants)));
    }

    /**
      One partner search over all windows, feeding up to two feature sets: `plain` (every window claims) and `filtered`
      (only claims that pass the claim filter). Either output may be null. With only `filtered`, the index holds only
      claimant windows, as a filtered search always did.
    */
    void resolve(const std::vector<Resolver::Precursor>& precursors, const std::vector<Resolver::Window>& windows, double fragment_tolerance_ppm,
                 double rt_bin_seconds, int threads, Resolver::Statistics* stats, double im_link_width, const Resolver::ClaimFilter* claims,
                 std::vector<float>* plain, std::vector<float>* filtered)
    {
      using Window = Resolver::Window;
      using Precursor = Resolver::Precursor;
      if (!std::isfinite(fragment_tolerance_ppm) || !(fragment_tolerance_ppm > 0.0) || !(fragment_tolerance_ppm < 1e6) ||
          !std::isfinite(rt_bin_seconds) || !(rt_bin_seconds > 0.0) || threads < 1 || !std::isfinite(im_link_width) || im_link_width < 0.0)
      {
        throw std::invalid_argument("InterferenceResolver: the fragment tolerance must be in (0, 10^6) ppm, and the bin width and thread count "
                                    "must be positive.");
      }
      const double tol = fragment_tolerance_ppm * 1e-6;
      const std::size_t n = windows.size();
      if (filtered && (!claims || !claims->rank || !claims->own || !claims->family || claims->rank->size() != n || claims->own->size() != n ||
                       claims->family->size() != n))
      {
        throw std::invalid_argument("InterferenceResolver: the claim filter needs rank, own and family sized like the windows.");
      }
      // A claimant b may claim from a (claim competition) when rank[b] > own[a] and family[b] != family[a]; the scan reads
      // these per window (see w_rank, w_family).
      const auto claimant = [&](std::uint32_t b) { return std::isfinite((*claims->rank)[b]); };
      // Only a filtered set: index the claimants only.
      const bool claimants_only = filtered && !plain;
      for (const auto& w : windows)
      {
        if (w.precursor >= precursors.size()) throw std::invalid_argument("InterferenceResolver: window precursor index out of range.");
      }
      const double lo_shift = std::log1p(-tol), hi_shift = std::log1p(tol);
      const auto np = static_cast<std::ptrdiff_t>(precursors.size());
      // Fragments of each precursor sorted by m/z, and the log(m/z) index bin of each sorted fragment.
      std::vector<SortedFragments> sorted(precursors.size());
      std::vector<std::array<std::int64_t, K>> fragment_bin(precursors.size());
#pragma omp parallel for num_threads(threads) schedule(static)
      for (std::ptrdiff_t p = 0; p < np; ++p) sorted[p] = sortFragments(precursors[p]);
      // Only precursors of windows in an isolation window go into the index and need bin keys.
      std::vector<std::uint8_t> indexed(precursors.size(), 0);
      for (const auto& w : windows)
      {
        if (precursors[w.precursor].isolation >= 0) indexed[w.precursor] = 1;
      }
      // Index bin width: the tolerance, but at least the log(m/z) span / MAX_INDEX_BINS and MIN_INDEX_BIN_WIDTH. Thus the
      // bin tables stay small and the 64-bit keys stay in range for any tolerance. A wider bin only adds index entries that
      // the shared-fragment test then rejects, so the features do not change. Only the search counters (pairs_tested,
      // entries_scanned, entries_accepted) can change.
      double log_min = std::numeric_limits<double>::infinity(), log_max = -std::numeric_limits<double>::infinity();
      for (std::size_t p = 0; p < precursors.size(); ++p)
      {
        if (!indexed[p] || sorted[p].count == 0) continue;
        log_min = std::min(log_min, std::log(sorted[p].mz[0]));
        log_max = std::max(log_max, std::log(sorted[p].mz[sorted[p].count - 1]));
      }
      double bin_width = std::max(std::log1p(tol), MIN_INDEX_BIN_WIDTH);
      if (log_max > log_min) bin_width = std::max(bin_width, (log_max - log_min) / MAX_INDEX_BINS);
#pragma omp parallel for num_threads(threads) schedule(static)
      for (std::ptrdiff_t p = 0; p < np; ++p)
      {
        if (!indexed[p]) continue;
        for (std::size_t k = 0; k < sorted[p].count; ++k)
          fragment_bin[p][k] = static_cast<std::int64_t>(std::floor(std::log(sorted[p].mz[k]) / bin_width));
      }

      // Windows of linked isolation windows sorted by rt_start (groups of one isolation window). Each window computes its
      // own features from its partners, so results are written by exactly one iteration and do not depend on the thread
      // count or schedule. The windows are bucketed by isolation window (in window order), then each bucket is sorted by
      // (rt_start, window index): the order of one sort by (isolation window, rt_start, window index). The buckets are the
      // isolation windows that the windows use, in ascending order, so sparse isolation indices cost no memory.
      std::vector<std::int32_t> isolations;
      for (const auto& w : windows)
      {
        if (precursors[w.precursor].isolation >= 0) isolations.push_back(precursors[w.precursor].isolation);
      }
      std::sort(isolations.begin(), isolations.end());
      isolations.erase(std::unique(isolations.begin(), isolations.end()), isolations.end());
      std::vector<std::int32_t> bucket_of(n, -1);
      std::vector<std::uint32_t> bucket_start(isolations.size() + 1, 0);
      for (std::size_t i = 0; i < n; ++i)
      {
        const auto iso = precursors[windows[i].precursor].isolation;
        if (iso < 0) continue;
        bucket_of[i] = static_cast<std::int32_t>(std::lower_bound(isolations.begin(), isolations.end(), iso) - isolations.begin());
        ++bucket_start[static_cast<std::size_t>(bucket_of[i]) + 1];
      }
      for (std::size_t b = 0; b + 1 < bucket_start.size(); ++b) bucket_start[b + 1] += bucket_start[b];
      const std::size_t m = bucket_start.back();
      std::vector<std::uint32_t> order(m);
      {
        std::vector<std::uint32_t> fill(bucket_start.begin(), bucket_start.end() - 1);
        for (std::uint32_t i = 0; i < n; ++i)
        {
          if (bucket_of[i] >= 0) order[fill[static_cast<std::size_t>(bucket_of[i])]++] = i;
        }
      }
      const auto n_buckets = static_cast<std::ptrdiff_t>(bucket_start.size()) - 1;
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
      for (std::ptrdiff_t b = 0; b < n_buckets; ++b)
      {
        std::sort(order.begin() + bucket_start[b], order.begin() + bucket_start[b + 1], [&](std::uint32_t x, std::uint32_t y)
        {
          if (windows[x].rt_start != windows[y].rt_start) return windows[x].rt_start < windows[y].rt_start;
          return x < y;
        });
      }

      // Windows without an isolation window, or without a claimant, keep zeros and the plain library cosine.
      for (std::vector<float>* out : {plain, filtered})
      {
        if (!out) continue;
        out->assign(n * Resolver::FEATURES, 0.0f);
        float* o = out->data();
#pragma omp parallel for num_threads(threads) schedule(static)
        for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(n); ++i)
          o[i * Resolver::FEATURES + 1] = static_cast<float>(sqrtCosine(windows[i].core_area, precursors[windows[i].precursor].library));
      }
      Counts total;
      std::size_t scanned_total = 0, accepted_total = 0;

      // Partners are looked up through a fragment index of one isolation window at a time: every window is entered once
      // per fragment under the log(m/z) bin of width log(1 + tol), sorted by (bin, rt_start). A partner b of a must share
      // a fragment (|m_a - m_b| <= tol x m_a, so ln m_b lies within ln m_a + [ln(1 - tol), ln(1 + tol)]), and its range
      // must overlap a's. The lookup returns a superset of the linked windows (one spare bin on each side). The window
      // tests (other precursor, RT overlap, 1/K0) are applied to the index entries; the fragment test depends only on the
      // two precursors, so it runs once per claimant precursor, and each claimant precursor's nearest-apex window is its
      // claimant window (ties by window index). pairs_tested and links count windows, as when every window pair was tested.
      //
      // Within a bin the scan starts at the first entry whose running maximum of rt_end reaches a.rt_start: every entry
      // before it ends before a starts and fails the overlap test. It never starts before rt_start = a.rt_start - widest
      // range, where the scan started before, so the visited entries that pass are the same. The index is kept as
      // separate arrays so that the scan reads only rt_start, rt_end and the precursor of entries that fail. The apex
      // and the claim filter's rank and family are read only for an entry that passes these tests, so the index keeps
      // them once per window (by group position), not once per fragment entry. It keeps the 1/K0 of an entry only when
      // links test it.
      std::vector<std::uint32_t> cursor;
      std::vector<double> e_rt_start, e_rt_end, e_reach, e_im, w_apex, w_rank;
      std::vector<std::uint64_t> w_family;
      std::vector<std::uint32_t> e_pos, e_precursor;
      std::vector<Packed> packed;
      std::vector<std::int32_t> pid_map(precursors.size(), -1);
      std::vector<std::uint32_t> local_pid, local_to_global;
      // Entries of bin b are [bin_offset[b - bin_min], bin_offset[b - bin_min + 1]): a direct table over the group's bin
      // range, so a lookup costs two loads instead of a binary search over all bins.
      std::vector<std::uint32_t> bin_offset;
      for (std::size_t g = 0; g < m;)
      {
        const auto iso = precursors[windows[order[g]].precursor].isolation;
        std::size_t h = g;
        while (h < m && precursors[windows[order[h]].precursor].isolation == iso) ++h;

        // Widest indexed range: the scan start of the former search (all windows, or claimants for a filtered set).
        double widest_all = 0.0, widest_claimants = 0.0;
        std::int64_t bin_min = std::numeric_limits<std::int64_t>::max(), bin_max = std::numeric_limits<std::int64_t>::min();
        // The indexed windows: all, or the claimants only for a filtered set.
        const auto indexed_window = [&](std::size_t q) { return !claimants_only || claimant(order[q]); };
        std::size_t ne = 0;
        for (std::size_t q = g; q < h; ++q)
        {
          if (!indexed_window(q)) continue;
          const Window& b = windows[order[q]];
          widest_all = std::max(widest_all, b.rt_end - b.rt_start);
          if (filtered && claimant(order[q])) widest_claimants = std::max(widest_claimants, b.rt_end - b.rt_start);
          const SortedFragments& sb = sorted[b.precursor];
          for (std::size_t k = 0; k < sb.count; ++k)
          {
            const std::int64_t bin = fragment_bin[b.precursor][k];
            bin_min = std::min(bin_min, bin);
            bin_max = std::max(bin_max, bin);
          }
          ne += sb.count;
        }
        // Counting sort by bin. Two passes count and then place the entries in group order, which is (rt_start, window
        // index). Thus each bin's entries come out sorted by (rt_start, position), the order of the former comparison sort.
        if (ne == 0)
        {
          bin_min = 0;
          bin_max = -1;
        }
        const std::size_t n_bins = static_cast<std::size_t>(bin_max - bin_min + 1);
        bin_offset.assign(n_bins + 1, 0);
        for (std::size_t q = g; q < h; ++q)
        {
          if (!indexed_window(q)) continue;
          const std::uint32_t p = windows[order[q]].precursor;
          for (std::size_t k = 0; k < sorted[p].count; ++k) ++bin_offset[static_cast<std::size_t>(fragment_bin[p][k] - bin_min) + 1];
        }
        for (std::size_t k = 0; k < n_bins; ++k) bin_offset[k + 1] += bin_offset[k];
        cursor.assign(bin_offset.begin(), bin_offset.end() - 1);
        e_rt_start.resize(ne);
        e_rt_end.resize(ne);
        e_reach.resize(ne);
        e_im.resize(im_link_width > 0.0 ? ne : 0);
        e_pos.resize(ne);
        e_precursor.resize(ne);
        for (std::size_t q = g; q < h; ++q)
        {
          if (!indexed_window(q)) continue;
          const Window& b = windows[order[q]];
          for (std::size_t k = 0; k < sorted[b.precursor].count; ++k)
          {
            const std::uint32_t e = cursor[static_cast<std::size_t>(fragment_bin[b.precursor][k] - bin_min)]++;
            e_rt_start[e] = b.rt_start;
            e_rt_end[e] = b.rt_end;
            if (im_link_width > 0.0) e_im[e] = precursors[b.precursor].im;
            e_pos[e] = static_cast<std::uint32_t>(q);
            e_precursor[e] = b.precursor;
          }
        }
        // Per group position: the apex, and the claim filter's rank and family, read in group order instead of by window id.
        w_apex.resize(h - g);
        w_rank.resize(filtered ? h - g : 0);
        w_family.resize(filtered ? h - g : 0);
        for (std::size_t q = g; q < h; ++q)
        {
          w_apex[q - g] = windows[order[q]].rt_apex;
          if (filtered)
          {
            // A window with a rank that is not finite is not a claimant: NaN fails every claim test below.
            const double r = (*claims->rank)[order[q]];
            w_rank[q - g] = std::isfinite(r) ? r : std::numeric_limits<double>::quiet_NaN();
            w_family[q - g] = (*claims->family)[order[q]];
          }
        }
        for (std::size_t k = 0; k < n_bins; ++k)
        {
          double reach = -std::numeric_limits<double>::infinity();
          for (std::uint32_t e = bin_offset[k]; e < bin_offset[k + 1]; ++e) e_reach[e] = reach = std::max(reach, e_rt_end[e]);
        }
        packed.resize(h - g);
        // Group-local precursor ids of the group's windows (dense, first-seen order), for the per-precursor claimant slots.
        local_pid.resize(h - g);
        local_to_global.clear();
        for (std::size_t q = g; q < h; ++q)
        {
          const std::uint32_t p = windows[order[q]].precursor;
          if (pid_map[p] < 0)
          {
            pid_map[p] = static_cast<std::int32_t>(local_to_global.size());
            local_to_global.push_back(p);
          }
          local_pid[q - g] = static_cast<std::uint32_t>(pid_map[p]);
        }
#pragma omp parallel for num_threads(threads) schedule(static)
        for (std::ptrdiff_t q = static_cast<std::ptrdiff_t>(g); q < static_cast<std::ptrdiff_t>(h); ++q)
        {
          const Window& b = windows[order[q]];
          Packed& pk = packed[static_cast<std::size_t>(q) - g];
          pk.cumulative[0] = 0.0;
          for (std::size_t k = 0; k < Resolver::BINS; ++k) pk.cumulative[k + 1] = pk.cumulative[k] + b.profile[k];
          pk.core_area = b.core_area;
          pk.library = precursors[b.precursor].library;
          pk.fragments = sorted[b.precursor];
          pk.rt_apex = b.rt_apex;
        }
        std::size_t pairs_total = 0, links_total = 0, used_total = 0, with_claimant = 0, scanned = 0, accepted = 0;
#pragma omp parallel num_threads(threads) reduction(+ : pairs_total, links_total, used_total, with_claimant, scanned, accepted)
        {
          Reduction red_plain, red_filtered;
          red_plain.slot.assign(local_to_global.size(), -1);
          red_filtered.slot.assign(local_to_global.size(), -1);
          std::vector<std::uint32_t> seen_window;  ///< Windows (group positions) already counted for a, to skip repeats.
          std::vector<std::uint8_t> seen(h - g, 0);
          std::vector<Claim> claim_buffer;
          // Per bin, this thread's last scan start. Its windows come in rising rt_start, so a bin's start (the first entry
          // whose running-max rt_end reaches a.rt_start) usually only moves forward: a gallop from the last start replaces
          // the binary search over the whole bin. Any start it returns is the lower_bound, whatever the order. Above
          // MAX_CURSOR_BINS bins there are no cursors, and each search gallops from the bin start.
          const bool use_cursor = n_bins <= MAX_CURSOR_BINS;
          std::vector<std::uint32_t> bin_cursor;
          if (use_cursor) bin_cursor.assign(bin_offset.begin(), bin_offset.end() - 1);
          Counts counts, ignored;
#pragma omp for schedule(dynamic, 512)
          for (std::ptrdiff_t pos = static_cast<std::ptrdiff_t>(g); pos < static_cast<std::ptrdiff_t>(h); ++pos)
          {
            const std::uint32_t ai = order[pos];
            const Window& a = windows[ai];
            const Precursor& pa = precursors[a.precursor];
            seen_window.clear();
            const double rt_from_all = a.rt_start - widest_all;
            const double rt_from_claimants = a.rt_start - widest_claimants;
            // An entry passes when its window is of another precursor, its peak range overlaps a's and (with mobility)
            // its 1/K0 is within the link width: exactly the window tests of a link.
            const bool test_im = im_link_width > 0.0 && pa.im > 0.0;
            // Claim filter of a: b claims when rank[b] > own[a] and family[b] != family[a].
            const double own_a = filtered ? (*claims->own)[ai] : 0.0;
            const std::uint64_t family_a = filtered ? (*claims->family)[ai] : 0;
            for (std::size_t f = 0; f < K; ++f)
            {
              const double mz = pa.fragment_mz[f];
              if (!(mz > 0.0) || !std::isfinite(mz)) continue;  // absent, or matches nothing (see sortFragments)
              const double l = std::log(mz);
              const auto first_bin = static_cast<std::int64_t>(std::floor((l + lo_shift) / bin_width)) - 1;
              const auto last_bin = static_cast<std::int64_t>(std::floor((l + hi_shift) / bin_width)) + 1;
              for (std::int64_t bin = std::max(first_bin, bin_min); bin <= std::min(last_bin, bin_max); ++bin)
              {
                const std::size_t e0 = bin_offset[static_cast<std::size_t>(bin - bin_min)];
                const std::size_t e1 = bin_offset[static_cast<std::size_t>(bin - bin_min) + 1];
                if (e0 == e1) continue;
                const std::size_t slot = static_cast<std::size_t>(bin - bin_min);
                std::size_t e = scanStart(e_reach, e0, e1, use_cursor ? bin_cursor[slot] : e0, a.rt_start);
                if (use_cursor) bin_cursor[slot] = static_cast<std::uint32_t>(e);
                for (; e < e1 && e_rt_start[e] <= a.rt_end; ++e)
                {
                  ++scanned;
                  if (e_precursor[e] == a.precursor || e_rt_end[e] < a.rt_start || e_rt_start[e] < rt_from_all) continue;
                  if (test_im && e_im[e] > 0.0 && std::abs(pa.im - e_im[e]) > im_link_width) continue;
                  const std::uint32_t q = e_pos[e] - static_cast<std::uint32_t>(g);
                  if (seen[q]) continue;  // the same window found through another fragment
                  ++accepted;
                  seen[q] = 1;
                  seen_window.push_back(q);
                  prefetchClaimant(&packed[q]);
                  const std::uint32_t lp = local_pid[q];
                  const Candidate cand{e_precursor[e], order[e_pos[e]], std::abs(a.rt_apex - w_apex[q]), q, 1};
                  if (plain) red_plain.add(lp, cand);
                  if (filtered && e_rt_start[e] >= rt_from_claimants && w_rank[q] > own_a && w_family[q] != family_a) red_filtered.add(lp, cand);
                }
              }
            }
            for (const std::uint32_t q : seen_window) seen[q] = 0;
            if (plain)
            {
              resolveWindow(red_plain.best, a, pa, sorted[a.precursor], packed, tol, rt_bin_seconds, claim_buffer,
                            plain->data() + static_cast<std::size_t>(ai) * Resolver::FEATURES, counts);
              red_plain.clear(local_pid);
            }
            if (filtered)
            {
              resolveWindow(red_filtered.best, a, pa, sorted[a.precursor], packed, tol, rt_bin_seconds, claim_buffer,
                            filtered->data() + static_cast<std::size_t>(ai) * Resolver::FEATURES, plain ? ignored : counts);
              red_filtered.clear(local_pid);
            }
          }
          pairs_total += counts.pairs;
          links_total += counts.links;
          used_total += counts.used;
          with_claimant += counts.with_claimant;
        }
        total.pairs += pairs_total;
        total.links += links_total;
        total.used += used_total;
        total.with_claimant += with_claimant;
        scanned_total += scanned;
        accepted_total += accepted;
        for (const std::uint32_t p : local_to_global) pid_map[p] = -1;
        g = h;
      }
      if (stats)
      {
        stats->pairs_tested = total.pairs;
        stats->links = total.links;
        stats->used_links = total.used;
        stats->windows_with_claimant = total.with_claimant;
        stats->entries_scanned = scanned_total;
        stats->entries_accepted = accepted_total;
      }
    }
  }

  const std::array<const char*, InterferenceResolver::FEATURES>& InterferenceResolver::featureNames()
  {
    static const std::array<const char*, FEATURES> names = {"i_explained", "i_libcos_resid", "i_dlibcos", "i_nclaim"};
    return names;
  }

  const std::array<const char*, InterferenceResolver::FEATURES>& InterferenceResolver::claimFeatureNames()
  {
    static const std::array<const char*, FEATURES> names = {"cc_explained", "cc_libcos_resid", "cc_dlibcos", "cc_nclaim"};
    return names;
  }

  std::vector<float> InterferenceResolver::compute(const std::vector<Precursor>& precursors, const std::vector<Window>& windows,
                                                   double fragment_tolerance_ppm, double rt_bin_seconds, int threads, Statistics* stats,
                                                   double im_link_width, const ClaimFilter* claims)
  {
    std::vector<float> out;
    if (claims) resolve(precursors, windows, fragment_tolerance_ppm, rt_bin_seconds, threads, stats, im_link_width, claims, nullptr, &out);
    else resolve(precursors, windows, fragment_tolerance_ppm, rt_bin_seconds, threads, stats, im_link_width, nullptr, &out, nullptr);
    return out;
  }

  std::vector<float> InterferenceResolver::computeWithClaims(const std::vector<Precursor>& precursors, const std::vector<Window>& windows,
                                                             double fragment_tolerance_ppm, double rt_bin_seconds, int threads, Statistics* stats,
                                                             double im_link_width, const ClaimFilter& claims, std::vector<float>& claim_features)
  {
    std::vector<float> out;
    resolve(precursors, windows, fragment_tolerance_ppm, rt_bin_seconds, threads, stats, im_link_width, &claims, &out, &claim_features);
    return out;
  }
}
