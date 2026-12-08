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
#include <map>

namespace OpenMS::OpenDIA::IPF
{
  std::vector<float> windowPosteriors(float peakgroup_pep, const IsomerClass& cls, const std::vector<float>& ion_pep, double max_ion_pep)
  {
    std::vector<IonEvidence> evidence;
    for (std::size_t i = 0; i < ion_pep.size() && i < cls.ions.size(); ++i)
      if (ion_pep[i] <= max_ion_pep) evidence.push_back({cls.ions[i].support, ion_pep[i]});
    const auto post = posteriors(peakgroup_pep, cls.hypotheses.size(), evidence);
    return {post.begin(), post.end()};
  }

  CrossRunSummary transferAcrossRuns(std::vector<RunInference*>& runs, const std::unordered_map<std::string, IsomerClass>& classes,
                                     const Options& options)
  {
    CrossRunSummary summary;
    // Windows per class key: (run, window).
    std::map<std::string, std::vector<std::pair<std::size_t, std::size_t>>> by_class;
    for (std::size_t r = 0; r < runs.size(); ++r)
      for (std::size_t w = 0; w < runs[r]->windows.size(); ++w)
        by_class[runs[r]->class_keys[runs[r]->windows[w].isomer_class]].emplace_back(r, w);
    const auto window = [&](const std::pair<std::size_t, std::size_t>& rw) -> WindowInference& { return runs[rw.first]->windows[rw.second]; };

    // Tolerance from confident windows of classes seen in two runs or more.
    double tolerance = options.align_tolerance;
    if (!(tolerance > 0.0))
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

    for (const auto& [key, members] : by_class)
    {
      const auto cls = classes.find(key);
      if (cls == classes.end()) continue;
      for (const auto& rw : members)
      {
        WindowInference& wi = window(rw);
        std::vector<float> pep = wi.ion_pep;
        bool any = false;
        if (tolerance > 0.0)
        {
          // Candidates per other run within the tolerance.
          std::map<std::size_t, std::vector<std::size_t>> near;  // run -> member indices
          for (std::size_t m = 0; m < members.size(); ++m)
            if (members[m].first != rw.first && std::abs(window(members[m]).library_rt - wi.library_rt) <= tolerance)
              near[members[m].first].push_back(m);
          for (const auto& [run, candidates] : near)
          {
            if (candidates.size() != 1) continue;  // ambiguous in that run
            const WindowInference& other = window(members[candidates[0]]);
            // Mutual: this run has exactly one window of the class near the other window.
            std::size_t back = 0;
            for (const auto& m : members)
              if (m.first == rw.first && std::abs(window(m).library_rt - other.library_rt) <= tolerance) ++back;
            if (back != 1) continue;
            if (rw.first < run) ++summary.links;
            for (std::size_t i = 0; i < pep.size() && i < other.ion_pep.size(); ++i)
              if (other.ion_pep[i] <= options.transfer_pep && other.ion_pep[i] < pep[i])
              {
                if (pep[i] == wi.ion_pep[i]) ++summary.transferred_ions;
                pep[i] = other.ion_pep[i];
                any = true;
              }
          }
        }
        if (any) ++summary.windows_with_transfer;
        wi.posterior_xrun = any ? windowPosteriors(wi.peakgroup_pep, cls->second, pep, options.max_ion_pep) : wi.posterior;
      }
    }
    return summary;
  }
}
