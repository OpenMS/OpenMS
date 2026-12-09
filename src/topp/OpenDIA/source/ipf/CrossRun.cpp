// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <ipf/CrossRun.h>

#include <ipf/Inference.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>

namespace OpenMS::OpenDIA::IPF
{
  namespace
  {
    /// An ion is evidence when measured (PEP below 1, the missing value) and at or below the PEP threshold.
    bool isEvidence(float pep, double max_ion_pep) { return pep < 1.0f && pep <= max_ion_pep; }
  }
  std::vector<float> windowPosteriors(float peakgroup_pep, const IsomerClass& cls, const std::vector<float>& ion_pep, double max_ion_pep)
  {
    std::vector<IonEvidence> evidence;
    for (std::size_t i = 0; i < ion_pep.size() && i < cls.ions.size(); ++i)
      if (isEvidence(ion_pep[i], max_ion_pep)) evidence.push_back({cls.ions[i].support, ion_pep[i]});
    const auto post = posteriors(peakgroup_pep, cls.hypotheses.size(), evidence);
    return {post.begin(), post.end()};
  }

  std::uint32_t evidenceCount(const std::vector<float>& ion_pep, double max_ion_pep)
  {
    std::uint32_t n = 0;
    for (float p : ion_pep) n += isEvidence(p, max_ion_pep);
    return n;
  }

  CrossRunSummary transferAcrossRuns(std::vector<RunInference*>& runs, const std::unordered_map<std::string, IsomerClass>& classes,
                                     const Options& options)
  {
    CrossRunSummary summary;
    for (auto* run : runs)
      for (auto& wi : run->windows) wi.posterior_xrun.clear();  // filled again below (no result of an earlier call stays)
    // Windows per class key: (run, window).
    std::map<std::string, std::vector<std::pair<std::size_t, std::size_t>>> by_class;
    for (std::size_t r = 0; r < runs.size(); ++r)
      for (std::size_t w = 0; w < runs[r]->windows.size(); ++w)
        by_class[runs[r]->class_keys[runs[r]->windows[w].isomer_class]].emplace_back(r, w);
    const auto window = [&](const std::pair<std::size_t, std::size_t>& rw) -> WindowInference& { return runs[rw.first]->windows[rw.second]; };

    // Tolerance from confident windows of classes seen in two runs or more.
    // Options::propagate off: no links, each window's evidence set is itself (same model, no transfer).
    double tolerance = options.propagate ? options.align_tolerance : 0.0;
    if (options.propagate && !(tolerance > 0.0))
    {
      std::vector<double> deviations;
      for (const auto& [key, members] : by_class)
      {
        std::map<std::size_t, double> best_rt, best_pep;  // per run, its most confident window
        for (const auto& rw : members)
        {
          const auto& wi = window(rw);
          if (!(wi.peakgroup_pep <= 0.01f)) continue;
          if (!best_pep.count(rw.first) || wi.peakgroup_pep < best_pep[rw.first]) best_pep[rw.first] = wi.peakgroup_pep, best_rt[rw.first] = wi.library_rt;
        }
        if (best_rt.size() < 2) continue;
        std::vector<double> rts;
        for (const auto& [r, rt] : best_rt) rts.push_back(rt);
        std::sort(rts.begin(), rts.end());
        const double median = rts.size() % 2 ? rts[rts.size() / 2] : 0.5 * (rts[rts.size() / 2 - 1] + rts[rts.size() / 2]);
        for (double rt : rts) deviations.push_back(std::abs(rt - median));
      }
      summary.tolerance_pairs = deviations.size();
      if (deviations.size() < 20)
      {
        tolerance = 0.0;
      }
      else
      {
        std::sort(deviations.begin(), deviations.end());
        tolerance = deviations[std::min(deviations.size() - 1, static_cast<std::size_t>(std::ceil(0.99 * deviations.size())) - 1)];
      }
    }
    summary.tolerance = tolerance;

    // Per window its evidence set: itself (if measured) and the linked measured windows of other runs with a
    // peak-group PEP <= transfer_pep. Combined z per ion: Stouffer, sum of z over the set / sqrt(set size).
    struct Combined
    {
      std::pair<std::size_t, std::size_t> rw;
      const IsomerClass* cls = nullptr;
      std::vector<float> site, null;
    };
    std::vector<Combined> combined;
    for (const auto& [key, members] : by_class)
    {
      const auto cls = classes.find(key);
      if (cls == classes.end()) continue;
      std::map<std::size_t, std::vector<std::size_t>> of_run;  // run -> member indices
      if (tolerance > 0.0)
        for (std::size_t m = 0; m < members.size(); ++m) of_run[members[m].first].push_back(m);
      for (const auto& rw : members)
      {
        WindowInference& wi = window(rw);
        if (wi.ion_pep.empty()) continue;  // no site-determining ions: nothing to combine
        std::vector<const WindowInference*> set;
        if (wi.measured && !wi.site_z.empty()) set.push_back(&wi);
        if (tolerance > 0.0)
        {
          std::map<std::size_t, std::vector<std::size_t>> near;  // run -> member indices within the tolerance
          for (std::size_t m = 0; m < members.size(); ++m)
            if (members[m].first != rw.first && std::abs(window(members[m]).library_rt - wi.library_rt) <= tolerance)
              near[members[m].first].push_back(m);
          for (const auto& [run, candidates] : near)
          {
            if (candidates.size() != 1) continue;  // ambiguous in that run
            const WindowInference& other = window(members[candidates[0]]);
            std::size_t back = 0;  // mutual: one window of this run near the other window
            for (const std::size_t m : of_run[rw.first])
              if (std::abs(window(members[m]).library_rt - other.library_rt) <= tolerance) ++back;
            if (back != 1) continue;
            if (rw.first < run) ++summary.links;
            if (other.measured && other.site_z.size() == wi.ion_pep.size() && other.peakgroup_pep <= options.transfer_pep)
              set.push_back(&other);
          }
        }
        if (set.empty()) continue;
        if (set.size() > 1 || set.front() != &wi) ++summary.windows_with_transfer;
        Combined c;
        c.rw = rw;
        c.cls = &cls->second;
        const auto stouffer = [&](bool site, std::size_t n)
        {
          std::vector<float> z(n, 0.0f);
          for (std::size_t i = 0; i < n; ++i)
          {
            double sum = 0.0;
            std::size_t k = 0;
            for (const WindowInference* s : set)
            {
              const auto& v = site ? s->site_z : s->null_z;
              if (i < v.size() && std::isfinite(v[i])) sum += v[i], ++k;
            }
            z[i] = k ? static_cast<float>(sum / std::sqrt(static_cast<double>(k))) : std::numeric_limits<float>::quiet_NaN();
          }
          return z;
        };
        c.site = stouffer(true, wi.ion_pep.size());
        std::size_t nulls = 0;
        for (const WindowInference* s : set) nulls = std::max(nulls, s->null_z.size());
        c.null = stouffer(false, nulls);
        combined.push_back(std::move(c));
      }
    }

    // One experiment-level PEP fit: combined site z against combined null z (both drawn from the same evidence sets,
    // so reproducible interference across runs is in the null as well). Fitted on at most FIT values each (evenly
    // spaced in sorted order), then read off for every ion by its z.
    constexpr std::size_t FIT = 2000000;
    std::vector<double> site_all, null_all;
    for (const auto& c : combined)
    {
      for (float z : c.site) if (std::isfinite(z)) site_all.push_back(z);
      for (float z : c.null) if (std::isfinite(z)) null_all.push_back(z);
    }
    std::sort(site_all.begin(), site_all.end());
    std::sort(null_all.begin(), null_all.end());
    const auto thin = [&](const std::vector<double>& v)
    {
      if (v.size() <= FIT) return v;
      std::vector<double> t;
      t.reserve(FIT);
      for (std::size_t k = 0; k < FIT; ++k) t.push_back(v[k * v.size() / FIT]);
      return t;
    };
    const std::vector<double> fit_site = thin(site_all), fit_null = thin(null_all);
    std::vector<double>().swap(site_all);
    std::vector<double>().swap(null_all);
    const std::vector<double> fit_pep = posteriorErrorProbabilities(fit_site, fit_null);  // fit_site is sorted
    summary.fit_site = fit_site.size();
    summary.fit_null = fit_null.size();
    const auto pep_of = [&](float z) -> float
    {
      if (!std::isfinite(z) || fit_site.empty()) return 1.0f;
      const auto at = std::upper_bound(fit_site.begin(), fit_site.end(), static_cast<double>(z)) - fit_site.begin();
      return static_cast<float>(fit_pep[at == 0 ? 0 : static_cast<std::size_t>(at) - 1]);
    };

    for (const auto& c : combined)
    {
      WindowInference& wi = window(c.rw);
      std::vector<float> pep(c.site.size());
      for (std::size_t i = 0; i < pep.size(); ++i)
      {
        pep[i] = pep_of(c.site[i]);
        if (options.keep_native && wi.measured) pep[i] = std::min(pep[i], wi.ion_pep[i]);  // native evidence is kept
        if (pep[i] <= options.max_ion_pep && !(wi.ion_pep[i] <= options.max_ion_pep)) ++summary.transferred_ions;
      }
      wi.posterior_xrun = windowPosteriors(wi.peakgroup_pep, *c.cls, pep, options.max_ion_pep);
      wi.ions_used_xrun = evidenceCount(pep, options.max_ion_pep);
    }
    // Windows without evidence (no site-determining ions, or nothing measured) keep their within-run posteriors.
    for (auto* run : runs)
      for (auto& wi : run->windows)
        if (wi.posterior_xrun.empty()) wi.posterior_xrun = wi.posterior, wi.ions_used_xrun = evidenceCount(wi.ion_pep, options.max_ion_pep);
    return summary;
  }
}
