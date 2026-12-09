// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <ipf/RunInference.h>

#include <extraction/IonGrid.h>
#include <ipf/CrossRun.h>
#include <ipf/Inference.h>

#include <boost/math/special_functions/erf.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <numeric>
#include <unordered_map>

namespace OpenMS::OpenDIA::IPF
{
  bool extractionIntervalsOverlap(const double a, const double b, const double ppm)
  {
    // The same endpoints as IonGridCollector (centre -+ centre * ppm * 1e-6, both inclusive), so that a rounded endpoint
    // that the collector shares is also an overlap here.
    const double ta = a * ppm * 1e-6, tb = b * ppm * 1e-6;
    return a - ta <= b + tb && b - tb <= a + ta;
  }

  namespace
  {
    std::uint64_t fnv1a(const std::string& s)
    {
      std::uint64_t h = 1469598103934665603ull;
      for (unsigned char c : s) h = (h ^ c) * 1099511628211ull;
      return h;
    }

    double median(std::vector<double> v)
    {
      if (v.empty()) return 0.0;
      const std::size_t m = v.size() / 2;
      std::nth_element(v.begin(), v.begin() + static_cast<std::ptrdiff_t>(m), v.end());
      if (v.size() % 2) return v[m];
      const double hi = v[m];
      return 0.5 * (*std::max_element(v.begin(), v.begin() + static_cast<std::ptrdiff_t>(m)) + hi);
    }

    /// Role of an extracted ion of one window.
    enum class Role : std::uint8_t { DETECTION, SITE, NULL_ION };

    struct Planned
    {
      std::uint32_t precursor = 0, window = 0, isomer_class = 0;
      double peakgroup_pep = 1.0;
      IsomerClass cls;
      std::vector<double> null_mz;
    };
  }

  double libraryRT(const RTMap& map, double run_rt, double lo, double hi)
  {
    if (!(lo < hi)) return lo;
    for (int i = 0; i < 80; ++i)
    {
      const double mid = 0.5 * (lo + hi);
      if (map(mid) < run_rt) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
  }

  std::vector<double> peakGroupPEPs(const AnalysisLibrary& library, const RunResult& result, std::size_t* rejected_transfers)
  {
    const std::size_t np = library.precursors.size();
    std::vector<std::uint32_t> best(np, UINT32_MAX);
    for (std::uint32_t i = 0; i < result.windows.size(); ++i)
    {
      const RunWindow& w = result.windows[i];
      if (w.score == CrossFitScorer::NOT_KEPT || !std::isfinite(w.score)) continue;
      auto& b = best[w.precursor];
      if (b == UINT32_MAX || w.score > result.windows[b].score) b = i;
    }
    // Targets of the cross-run RT pass (transfers) and their decoy partners were scored in that pass: a fit of their own.
    std::vector<std::uint8_t> group(np, 0);  // 1: a transfer or its decoy partner
    for (std::uint32_t t = 0; t < np && t < result.transferred.size(); ++t)
      if (result.transferred[t])
      {
        group[t] = 1;
        if (library.precursors[t].decoy_partner < np) group[library.precursors[t].decoy_partner] = 1;
      }
    std::vector<double> target_scores[2], decoy_scores[2];
    std::vector<std::uint32_t> group_targets[2];
    for (std::uint32_t p = 0; p < np; ++p)
    {
      if (best[p] == UINT32_MAX) continue;
      const std::size_t g = group[p];
      if (library.precursors[p].decoy) decoy_scores[g].push_back(result.windows[best[p]].score);
      else target_scores[g].push_back(result.windows[best[p]].score), group_targets[g].push_back(p);
    }
    std::vector<double> pep_of(np, std::numeric_limits<double>::quiet_NaN());
    for (std::size_t g = 0; g < 2; ++g)
    {
      const std::vector<double> pep = posteriorErrorProbabilities(target_scores[g], decoy_scores[g]);
      for (std::size_t k = 0; k < pep.size(); ++k) pep_of[group_targets[g][k]] = pep[k];
    }
    // A transfer whose decoy partner scores at least as high (the transfer TDC rejects it) is not inferred.
    std::size_t rejected = 0;
    for (const std::uint32_t p : group_targets[1])
    {
      const std::uint32_t d = library.precursors[p].decoy_partner;
      if (d < np && best[d] != UINT32_MAX && result.windows[best[d]].score >= result.windows[best[p]].score)
        pep_of[p] = std::numeric_limits<double>::quiet_NaN(), ++rejected;
    }
    if (rejected_transfers) *rejected_transfers = rejected;
    return pep_of;
  }

  RunInference inferRun(const AnalysisLibrary& library, const RunResult& result, const PeptidoformEnumerator& enumerator,
                        const Options& options, const SpectrumReplay& replay, const std::function<void(const std::string&)>& say)
  {
    const auto t0 = std::chrono::steady_clock::now();
    RunInference out;
    const std::size_t np = library.precursors.size();

    // 1. Peak-group PEP of the best window per target precursor (peakGroupPEPs(): transfers apart, rejected transfers
    // not inferred, so they cannot give a peptidoform or donate ion evidence to other runs).
    std::size_t rejected_transfers = 0;
    const std::vector<double> pg_pep_of = peakGroupPEPs(library, result, &rejected_transfers);
    std::vector<std::uint32_t> best(np, UINT32_MAX);
    for (std::uint32_t i = 0; i < result.windows.size(); ++i)
    {
      const RunWindow& w = result.windows[i];
      if (w.score == CrossFitScorer::NOT_KEPT || !std::isfinite(w.score)) continue;
      auto& b = best[w.precursor];
      if (b == UINT32_MAX || w.score > result.windows[b].score) b = i;
    }

    // 2. Gate and isomer classes.
    std::unordered_map<std::string, std::uint32_t> class_index;
    std::vector<Planned> planned;
    std::size_t gated = 0, not_inferable = 0, unambiguous = 0, above_cap = 0;
    for (std::uint32_t p = 0; p < np; ++p)
    {
      if (library.precursors[p].decoy || !(pg_pep_of[p] <= options.max_peakgroup_pep)) continue;
      const auto& prec = library.precursors[p];
      ++gated;
      IsomerClass cls;
      try { cls = enumerator.build(prec.sequence, prec.charge); }
      catch (const Exception::BaseException&) { ++not_inferable; continue; }
      // Reported: classes with at least one inferable modification and at most max_alternatives placements. A class
      // with one placement (or without site-determining ions) gets its posteriors from the peak-group PEP alone.
      if (cls.hypotheses.empty() && cls.placements > enumerator.options().max_alternatives) { ++above_cap; continue; }
      if (cls.hypotheses.empty() || cls.hypotheses.front().sites.empty()) { ++not_inferable; continue; }
      if (!cls.inferable) ++unambiguous;
      auto [it, inserted] = class_index.emplace(cls.key, static_cast<std::uint32_t>(out.class_keys.size()));
      if (inserted)
      {
        out.class_keys.push_back(cls.key);
        out.class_precursor.push_back(p);
      }
      Planned pl;
      pl.precursor = p;
      pl.window = best[p];
      pl.isomer_class = it->second;
      pl.peakgroup_pep = pg_pep_of[p];
      pl.cls = std::move(cls);
      planned.push_back(std::move(pl));
    }
    // One window per peak and class: the window with the lower peak-group PEP wins (comparable across the passes, which
    // have their own scorers; within a pass the PEP is monotone in the score), then the better score.
    std::stable_sort(planned.begin(), planned.end(), [&](const Planned& a, const Planned& b)
    {
      if (a.isomer_class != b.isomer_class) return a.isomer_class < b.isomer_class;
      if (a.peakgroup_pep != b.peakgroup_pep) return a.peakgroup_pep < b.peakgroup_pep;
      return result.windows[a.window].score > result.windows[b.window].score;
    });
    {
      std::vector<Planned> kept;
      for (auto& pl : planned)
      {
        const double apex = result.windows[pl.window].peak.rt_apex;
        bool duplicate = false;
        for (auto it = kept.rbegin(); it != kept.rend() && it->isomer_class == pl.isomer_class; ++it)
        {
          const auto& peak = result.windows[it->window].peak;
          if (apex >= peak.rt_start && apex <= peak.rt_end) { duplicate = true; break; }
        }
        if (!duplicate) kept.push_back(std::move(pl));
      }
      planned = std::move(kept);
    }

    // 3. Extraction plan.
    const CalibrationRT& cal = result.calibration;
    const double factor = cal.has_ms2 ? 1.0 + cal.ms2_offset_ppm * 1e-6 : 1.0;
    const double ppm = options.extraction_ppm > 0 ? options.extraction_ppm : (cal.has_ms2 && cal.ms2_tolerance_ppm > 0 ? cal.ms2_tolerance_ppm : 10.0);
    std::vector<IonGridCollector::Window> grid_windows;
    std::vector<double> ion_mz;
    std::vector<std::pair<Role, std::uint32_t>> ion_role;  // per extracted ion: role, index in its list
    std::size_t without_null = 0;  // inferable windows whose class has no null ions (parse failure or none left)
    for (auto& pl : planned)
    {
      const auto& prec = library.precursors[pl.precursor];
      const auto& peak = result.windows[pl.window].peak;
      std::vector<double> detection;
      if (pl.cls.inferable)
        for (std::size_t f = 0; f < prec.scoring_count && f < prec.scoring_mz.size(); ++f)
          if (prec.scoring_mz[f] > 0) detection.push_back(prec.scoring_mz[f]);
      if (pl.cls.inferable)
      {
        // The class's own null ions (the same in every run, so that the cross-run step can combine them too).
        try { pl.null_mz = enumerator.classNullIons(pl.cls, prec.charge); }
        catch (const Exception::BaseException&) { pl.null_mz.clear(); }
        if (pl.null_mz.empty()) ++without_null;
      }
      IonGridCollector::Window gw;
      gw.precursor_mz = prec.mz;
      gw.apex = peak.rt_apex;
      // Centred on the apex: wide enough for both boundaries of an asymmetric peak.
      gw.half = std::max({options.grid_half_width_s, 0.75 * (peak.rt_end - peak.rt_start), peak.rt_apex - peak.rt_start, peak.rt_end - peak.rt_apex});
      gw.rt_start = peak.rt_start;
      gw.rt_end = peak.rt_end;
      gw.im = cal.has_im && prec.library_im > 0 ? cal.im_intercept + cal.im_slope * prec.library_im : 0.0;
      gw.ion_begin = static_cast<std::uint32_t>(ion_mz.size());
      std::vector<std::pair<double, std::pair<Role, std::uint32_t>>> ions;
      for (std::uint32_t i = 0; i < detection.size(); ++i) ions.push_back({detection[i] * factor, {Role::DETECTION, i}});
      for (std::uint32_t i = 0; i < pl.cls.ions.size(); ++i) ions.push_back({pl.cls.ions[i].mz * factor, {Role::SITE, i}});
      for (std::uint32_t i = 0; i < pl.null_mz.size(); ++i) ions.push_back({pl.null_mz[i] * factor, {Role::NULL_ION, i}});
      std::stable_sort(ions.begin(), ions.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
      for (const auto& [mz, role] : ions) ion_mz.push_back(mz), ion_role.push_back(role);
      gw.ion_end = static_cast<std::uint32_t>(ion_mz.size());
      grid_windows.push_back(gw);
    }
    if (planned.empty())
    {
      say("IPF: gated=" + std::to_string(gated) + " not_inferable=" + std::to_string(not_inferable) + " windows=0");
      return out;
    }
    IonGridCollector grid(std::move(grid_windows), std::move(ion_mz), ppm,
                          cal.has_im ? cal.im_tolerance : 0.0);
    grid.setImArrayAsVssc(options.im_array_as_vssc);
    replay(grid, {2});

    // 4. Features of site and null ions.
    std::vector<float> features;
    std::vector<std::uint8_t> labels, folds;
    std::vector<std::uint32_t> row_window, row_ion;  // row -> planned index, class ion (site rows) or UINT32_MAX
    for (std::uint32_t w = 0; w < planned.size(); ++w)
    {
      const auto& gw = grid.windows()[w];
      const std::uint32_t mask = grid.sampled(w);
      std::vector<std::size_t> bins;
      for (std::size_t b = 0; b < IonGridCollector::BINS; ++b)
        if (mask >> b & 1u) bins.push_back(b);
      const std::size_t lo = grid.bin(w, gw.rt_start), hi = grid.bin(w, gw.rt_end);
      std::size_t begin = SIZE_MAX, end = 0;
      for (std::size_t k = 0; k < bins.size(); ++k)
        if (bins[k] >= lo && bins[k] <= hi) begin = std::min(begin, k), end = k + 1;
      if (bins.size() < 3 || begin == SIZE_MAX) continue;
      const auto compact = [&](const IonGridCollector::Profile& p)
      {
        Profile c{};
        for (std::size_t k = 0; k < bins.size(); ++k) c[k] = p[bins[k]];
        return c;
      };
      Profile detection{};
      std::vector<Profile> detection_profile;
      std::vector<double> detection_area;
      std::vector<std::uint32_t> detection_ion;  // extracted ion of each detection area
      for (std::uint32_t i = gw.ion_begin; i < gw.ion_end; ++i)
      {
        if (ion_role[i].first != Role::DETECTION) continue;
        const Profile c = compact(grid.profile(i));
        double area = 0.0;
        for (std::size_t k = 0; k < bins.size(); ++k) detection[k] += c[k];
        for (std::size_t k = begin; k < end; ++k) area += c[k];
        detection_profile.push_back(c);
        detection_area.push_back(area);
        detection_ion.push_back(i);
      }
      const double det_area = median(detection_area);
      const std::uint8_t fold = static_cast<std::uint8_t>(fnv1a(out.class_keys[planned[w].isomer_class]) % options.folds);
      for (std::uint32_t i = gw.ion_begin; i < gw.ion_end; ++i)
      {
        if (ion_role[i].first == Role::DETECTION) continue;
        // A site or null ion that overlaps a detection fragment's extraction interval is scored against the
        // detection profile without that fragment, so no ion contributes its own signal to its reference. That
        // profile is the sum of the other detection profiles (not the full sum minus the excluded ones, which can
        // cancel in float).
        Profile reference{};
        std::vector<double> reference_area;
        std::vector<char> kept(detection_ion.size(), 0);
        for (std::size_t d = 0; d < detection_ion.size(); ++d)
          if (!extractionIntervalsOverlap(grid.mz(detection_ion[d]), grid.mz(i), ppm)) kept[d] = 1, reference_area.push_back(detection_area[d]);
        const bool own = reference_area.size() < detection_area.size();
        if (own)
          for (std::size_t d = 0; d < detection_ion.size(); ++d)
            if (kept[d])
              for (std::size_t k = 0; k < bins.size(); ++k) reference[k] += detection_profile[d][k];
        const IonFeatures f = ionFeatures(compact(grid.profile(i)), own ? reference : detection, begin, end,
                                          own ? median(reference_area) : det_area, grid.ppmSum(i), grid.ppmWeight(i), bins.size());
        features.insert(features.end(), f.begin(), f.end());
        const bool site = ion_role[i].first == Role::SITE;
        labels.push_back(site ? 1 : 0);
        folds.push_back(fold);
        row_window.push_back(w);
        row_ion.push_back(ion_role[i].second);
      }
    }
    const std::vector<bool> train(labels.size(), true);
    const std::vector<double> scores = labels.empty() ? std::vector<double>{} :
      crossFitIonScores(features, labels, train, folds, options.folds, options.l2);
    std::vector<double> site_scores, null_scores;
    std::vector<std::size_t> site_rows;
    for (std::size_t r = 0; r < labels.size(); ++r)
    {
      if (labels[r]) site_scores.push_back(scores[r]), site_rows.push_back(r);
      else null_scores.push_back(scores[r]);
    }
    const std::vector<double> ion_pep = posteriorErrorProbabilities(site_scores, null_scores);
    out.target_ions = site_scores.size();
    out.null_ions = null_scores.size();
    // Per ion its z-score against this run's null ions (z of the empirical p-value): comparable across runs for the
    // cross-run step, whatever the scale of this run's ion model.
    std::vector<double> sorted_null = null_scores;
    std::sort(sorted_null.begin(), sorted_null.end());
    const auto z_of = [&](double score)
    {
      const auto above = static_cast<double>(sorted_null.end() - std::upper_bound(sorted_null.begin(), sorted_null.end(), score));
      const double p = (above + 1.0) / (static_cast<double>(sorted_null.size()) + 1.0);
      return static_cast<float>(std::sqrt(2.0) * boost::math::erfc_inv(2.0 * std::min(p, 1.0 - 1e-12)));
    };

    // 5. Posteriors.
    double lib_lo = std::numeric_limits<double>::infinity(), lib_hi = -lib_lo;
    for (const auto& p : library.precursors)
      if (p.has_library_rt) lib_lo = std::min(lib_lo, p.library_rt), lib_hi = std::max(lib_hi, p.library_rt);
    const double span = std::isfinite(lib_lo) ? lib_hi - lib_lo : 0.0;
    out.windows.resize(planned.size());
    for (std::uint32_t w = 0; w < planned.size(); ++w)
    {
      auto& wi = out.windows[w];
      const auto& pl = planned[w];
      wi.precursor = pl.precursor;
      wi.window = pl.window;
      wi.isomer_class = pl.isomer_class;
      wi.peakgroup_pep = static_cast<float>(pl.peakgroup_pep);
      wi.rt_apex = static_cast<float>(result.windows[pl.window].peak.rt_apex);
      wi.library_rt = span > 0 ? static_cast<float>(libraryRT(cal.map, wi.rt_apex, lib_lo - 0.5 * span, lib_hi + 0.5 * span)) : 0.0f;
      wi.ion_pep.assign(pl.cls.ions.size(), 1.0f);
    }
    const float missing = std::numeric_limits<float>::quiet_NaN();
    for (std::size_t r = 0; r < labels.size(); ++r)
    {
      auto& wi = out.windows[row_window[r]];
      if (wi.site_z.empty()) wi.site_z.assign(planned[row_window[r]].cls.ions.size(), missing), wi.null_z.assign(planned[row_window[r]].null_mz.size(), missing);
      auto& z = labels[r] ? wi.site_z[row_ion[r]] : wi.null_z[row_ion[r]];
      const float v = z_of(scores[r]);
      if (!(z >= v)) z = v;  // an ion listed twice keeps its best evidence
    }
    for (std::size_t k = 0; k < site_rows.size(); ++k)
    {
      const std::size_t r = site_rows[k];
      out.windows[row_window[r]].measured = true;
      auto& pep = out.windows[row_window[r]].ion_pep[row_ion[r]];
      pep = std::min(pep, static_cast<float>(ion_pep[k]));  // an ion listed twice keeps its best evidence
    }
    std::size_t confident = 0;
    for (std::uint32_t w = 0; w < planned.size(); ++w)
    {
      auto& wi = out.windows[w];
      wi.posterior = windowPosteriors(wi.peakgroup_pep, planned[w].cls, wi.ion_pep, options.max_ion_pep);
      if (*std::max_element(wi.posterior.begin(), wi.posterior.end() - 1) >= 0.99f) ++confident;
    }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    say("IPF: gated=" + std::to_string(gated) + " rejected_transfers=" + std::to_string(rejected_transfers) + " unmodified=" +
        std::to_string(not_inferable) + " above_cap=" + std::to_string(above_cap) + " unambiguous=" +
        std::to_string(unambiguous) + " windows=" +
        std::to_string(out.windows.size()) + " classes=" + std::to_string(out.class_keys.size()) + " site_ions=" +
        std::to_string(out.target_ions) + " null_ions=" + std::to_string(out.null_ions) + " windows_without_null_ions=" +
        std::to_string(without_null) + " posterior>=0.99=" +
        std::to_string(confident) + " ppm=" + std::to_string(ppm) + " seconds=" + std::to_string(secs));
    return out;
  }
}
