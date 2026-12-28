// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <workflow/Workflow.h>
#include <workflow/CrossRunRT.h>
#include <workflow/RunPool.h>
#include <workflow/SurveyModel.h>

#include <extraction/FragmentGrid.h>
#include <extraction/ParallelSort.h>
#include <scoring/GBM.h>
#include <features/Interference.h>
#include <calibration/RTRefine.h>
#include <library/preparation/FastaLibrary.h>
#include <features/PeakFeatures.h>
#include <io/SpectrumCache.h>
#include <ipf/RunInference.h>
#include <io/PeakMapExport.h>
#include <extraction/Traces.h>

#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/FORMAT/OPTIONS/PeakFileOptions.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <OpenMS/SYSTEM/SysInfo.h>

#include <algorithm>
#include <atomic>
#include <charconv>
#include <chrono>
#include <cmath>
#include <exception>
#include <filesystem>
#include <limits>
#include <fstream>
#include <map>
#include <condition_variable>
#include <deque>
#include <mutex>
#include <numeric>
#include <optional>
#include <set>
#include <sstream>
#include <thread>
#include <unordered_set>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace OpenMS::OpenDIA
{
  namespace WindowPrune
  {
    namespace
    {
      constexpr std::size_t N_FEATURES = 7;
      // Search-only window features. All are the same for target and decoy windows.
      std::array<double, N_FEATURES> features(const Candidate& c, double rt_tolerance_s)
      {
        const auto finite = [](double x) { return std::isfinite(x) ? x : 0.0; };
        const double rt = rt_tolerance_s > 0.0 ? std::abs(finite(c.peak.apex_rt_error_seconds)) / rt_tolerance_s : 0.0;
        return {finite(c.peak.coelution), finite(c.peak.transition_support), std::log1p(std::max(0.0, finite(c.peak.matched_scans))),
                std::log1p(std::max(0.0, finite(c.peak.area))), std::log1p(std::max(0.0, finite(c.peak.apex_intensity))),
                std::log1p(static_cast<double>(c.peak.peaks_in_window)), rt};
      }

      double score(const Candidate& c, double rt_tolerance_s, const std::array<double, N_FEATURES>& w)
      {
        const auto f = features(c, rt_tolerance_s);
        double x = 0.0;
        for (std::size_t i = 0; i < N_FEATURES; ++i) x += w[i] * f[i];
        return x;
      }

      double surveyApex(const std::vector<double>& claim_rank, std::uint32_t precursor)
      {
        const std::size_t i = 2 * std::size_t(precursor) + 1;
        return i < claim_rank.size() ? claim_rank[i] : std::numeric_limits<double>::quiet_NaN();
      }
    }

    Fit fitLda(const std::vector<Candidate>& candidates, const std::vector<double>& claim_rank, double rt_tolerance_s)
    {
      // Labels from the run survey only: a window of a target survey claimant is a right peak when the survey apex is
      // inside the window boundaries, a wrong peak otherwise. The decoy class is not a label.
      Fit out;
      std::vector<std::array<double, N_FEATURES>> pos, neg;
      std::unordered_map<std::uint32_t, std::pair<bool, bool>> claimant_labels;
      for (const auto& c : candidates)
      {
        if (c.decoy) continue;
        const double apex = surveyApex(claim_rank, c.precursor);
        if (!std::isfinite(apex)) continue;
        const bool right = apex >= c.peak.rt_start && apex <= c.peak.rt_end;
        (right ? pos : neg).push_back(features(c, rt_tolerance_s));
        auto& labels = claimant_labels[c.precursor];
        labels.first = labels.first || right;
        labels.second = labels.second || !right;
      }
      out.positives = pos.size();
      out.negatives = neg.size();
      // With too few rows there is no fit, and keep() keeps all windows.
      if (pos.size() < 2 || neg.size() < 2) return out;
      if (std::none_of(claimant_labels.begin(), claimant_labels.end(),
                       [](const auto& item) { return item.second.first && item.second.second; }))
        return out;
      // Standardize each feature by its pooled standard deviation, so the shrinkage target (a multiple of I) does not
      // depend on the feature units.
      const double n = double(pos.size() + neg.size());
      std::array<double, N_FEATURES> mp {}, mn {}, sd {};
      for (const auto& f : pos) for (std::size_t i = 0; i < N_FEATURES; ++i) mp[i] += f[i] / pos.size();
      for (const auto& f : neg) for (std::size_t i = 0; i < N_FEATURES; ++i) mn[i] += f[i] / neg.size();
      for (const auto& f : pos) for (std::size_t i = 0; i < N_FEATURES; ++i) sd[i] += std::pow(f[i] - mp[i], 2) / n;
      for (const auto& f : neg) for (std::size_t i = 0; i < N_FEATURES; ++i) sd[i] += std::pow(f[i] - mn[i], 2) / n;
      for (auto& s : sd) s = s > 0.0 ? std::sqrt(s) : 1.0;
      // Ledoit-Wolf (2004) shrinkage of the pooled within-class covariance: the shrinkage intensity comes from the data.
      double s[N_FEATURES][N_FEATURES] {};
      double sum_x4 = 0.0;
      const auto accumulate = [&](const auto& rows, const auto& mean)
      {
        for (const auto& f : rows)
        {
          std::array<double, N_FEATURES> x {};
          double norm2 = 0.0;
          for (std::size_t i = 0; i < N_FEATURES; ++i) x[i] = (f[i] - mean[i]) / sd[i], norm2 += x[i] * x[i];
          sum_x4 += norm2 * norm2;
          for (std::size_t i = 0; i < N_FEATURES; ++i)
            for (std::size_t j = 0; j < N_FEATURES; ++j) s[i][j] += x[i] * x[j] / n;
        }
      };
      accumulate(pos, mp);
      accumulate(neg, mn);
      double mu = 0.0, s_norm2 = 0.0, delta2 = 0.0;
      for (std::size_t i = 0; i < N_FEATURES; ++i) mu += s[i][i] / N_FEATURES;
      for (std::size_t i = 0; i < N_FEATURES; ++i)
        for (std::size_t j = 0; j < N_FEATURES; ++j)
        {
          s_norm2 += s[i][j] * s[i][j];
          delta2 += std::pow(s[i][j] - (i == j ? mu : 0.0), 2);
        }
      const double beta2 = std::min(delta2, (sum_x4 / n - s_norm2) / n);
      out.shrinkage = delta2 > 0.0 ? std::max(0.0, beta2) / delta2 : 1.0;
      // LDA direction: solve the shrunk covariance against the class mean difference (Gauss-Jordan, partial pivoting).
      double a[N_FEATURES][N_FEATURES + 1] {};
      for (std::size_t i = 0; i < N_FEATURES; ++i)
      {
        for (std::size_t j = 0; j < N_FEATURES; ++j) a[i][j] = (1.0 - out.shrinkage) * s[i][j] + (i == j ? out.shrinkage * mu : 0.0);
        a[i][N_FEATURES] = (mp[i] - mn[i]) / sd[i];
      }
      for (std::size_t col = 0; col < N_FEATURES; ++col)
      {
        std::size_t pivot = col;
        for (std::size_t r = col + 1; r < N_FEATURES; ++r) if (std::abs(a[r][col]) > std::abs(a[pivot][col])) pivot = r;
        if (a[pivot][col] == 0.0) return out;
        for (std::size_t j = 0; j <= N_FEATURES; ++j) std::swap(a[col][j], a[pivot][j]);
        for (std::size_t r = 0; r < N_FEATURES; ++r)
        {
          if (r == col) continue;
          const double factor = a[r][col] / a[col][col];
          for (std::size_t j = col; j <= N_FEATURES; ++j) a[r][j] -= factor * a[col][j];
        }
      }
      for (std::size_t i = 0; i < N_FEATURES; ++i) out.weights[i] = a[i][N_FEATURES] / a[i][i] / sd[i];
      out.valid = true;
      return out;
    }

    Fit fit(const std::vector<Candidate>& candidates, const std::vector<double>& claim_rank, double rt_tolerance_s)
    {
      Fit out;
      const auto lda = fitLda(candidates, claim_rank, rt_tolerance_s);
      if (!lda.valid) return out;
      std::uint32_t max_precursor = 0;
      for (const auto& c : candidates) max_precursor = std::max(max_precursor, c.precursor);
      std::vector<std::int64_t> best(std::size_t(max_precursor) + 1, -1);
      std::vector<double> best_score(std::size_t(max_precursor) + 1, -std::numeric_limits<double>::infinity());
      for (std::size_t i = 0; i < candidates.size(); ++i)
      {
        const auto& c = candidates[i];
        const double apex = surveyApex(claim_rank, c.precursor);
        if (c.decoy || !std::isfinite(apex)) continue;
        const double s = score(c, rt_tolerance_s, lda.weights);
        if (s > best_score[c.precursor]) best_score[c.precursor] = s, best[c.precursor] = static_cast<std::int64_t>(i);
      }
      constexpr std::array<std::size_t, 3> COLS {0, 3, 6};
      constexpr std::size_t P = COLS.size() + 1;
      std::vector<std::array<double, P>> x;
      std::vector<double> y;
      std::array<double, COLS.size()> mean {}, sd {};
      for (std::size_t i = 0; i < candidates.size(); ++i)
      {
        const auto& c = candidates[i];
        if (c.decoy || best[c.precursor] < 0) continue;
        const auto f = features(c, rt_tolerance_s);
        std::array<double, P> row {};
        for (std::size_t j = 0; j < COLS.size(); ++j) row[j] = f[COLS[j]], mean[j] += f[COLS[j]];
        row[COLS.size()] = 1.0;
        x.push_back(row);
        y.push_back(best[c.precursor] == static_cast<std::int64_t>(i) ? 1.0 : 0.0);
        (y.back() > 0.0 ? out.positives : out.negatives) += 1;
      }
      if (out.positives < 2 || out.negatives < 2) return Fit {};
      const double n = static_cast<double>(x.size());
      for (auto& m : mean) m /= n;
      for (const auto& row : x) for (std::size_t j = 0; j < COLS.size(); ++j) sd[j] += std::pow(row[j] - mean[j], 2) / n;
      for (auto& s : sd) s = s > 0.0 ? std::sqrt(s) : 1.0;
      for (auto& row : x) for (std::size_t j = 0; j < COLS.size(); ++j) row[j] = (row[j] - mean[j]) / sd[j];
      std::array<double, P> w {};
      const auto loss = [&](const std::array<double, P>& weights)
      {
        double value = 0.0;
        for (std::size_t r = 0; r < x.size(); ++r)
        {
          double eta = 0.0;
          for (std::size_t j = 0; j < P; ++j) eta += weights[j] * x[r][j];
          if (!std::isfinite(eta)) return std::numeric_limits<double>::infinity();
          value += std::max(eta, 0.0) - y[r] * eta + std::log1p(std::exp(-std::abs(eta)));
        }
        for (std::size_t j = 0; j + 1 < P; ++j) value += 0.5e-6 * weights[j] * weights[j];
        return value;
      };
      bool converged = false;
      for (std::size_t iteration = 1; iteration <= 50; ++iteration)
      {
        double g[P] {}, h[P][P + 1] {};
        for (std::size_t r = 0; r < x.size(); ++r)
        {
          double eta = 0.0;
          for (std::size_t j = 0; j < P; ++j) eta += w[j] * x[r][j];
          const double q = 1.0 / (1.0 + std::exp(-std::clamp(eta, -30.0, 30.0)));
          for (std::size_t j = 0; j < P; ++j)
          {
            g[j] += (q - y[r]) * x[r][j];
            for (std::size_t k = 0; k < P; ++k) h[j][k] += q * (1.0 - q) * x[r][j] * x[r][k];
          }
        }
        for (std::size_t j = 0; j < P; ++j) h[j][j] += 1e-6, h[j][P] = g[j] + (j + 1 < P ? 1e-6 * w[j] : 0.0);
        for (std::size_t col = 0; col < P; ++col)
        {
          std::size_t pivot = col;
          for (std::size_t r = col + 1; r < P; ++r) if (std::abs(h[r][col]) > std::abs(h[pivot][col])) pivot = r;
          if (h[pivot][col] == 0.0) return Fit {};
          for (std::size_t j = 0; j <= P; ++j) std::swap(h[col][j], h[pivot][j]);
          for (std::size_t r = 0; r < P; ++r)
          {
            if (r == col) continue;
            const double factor = h[r][col] / h[col][col];
            for (std::size_t j = col; j <= P; ++j) h[r][j] -= factor * h[col][j];
          }
        }
        std::array<double, P> step_values {};
        double step_inf = 0.0;
        for (std::size_t j = 0; j < P; ++j)
        {
          step_values[j] = h[j][P] / h[j][j];
          if (!std::isfinite(step_values[j])) return Fit {};
          step_inf = std::max(step_inf, std::abs(step_values[j]));
        }
        // A negligible Newton step means the optimum is reached.
        if (step_inf < 1e-8)
        {
          converged = true;
          break;
        }
        const double current_loss = loss(w);
        bool accepted = false;
        std::array<double, P> candidate {};
        double accepted_scale = 0.0;
        for (std::size_t halving = 0; halving <= 30; ++halving)
        {
          const double scale = std::ldexp(1.0, -static_cast<int>(halving));
          for (std::size_t j = 0; j < P; ++j) candidate[j] = w[j] - scale * step_values[j];
          if (std::all_of(candidate.begin(), candidate.end(), [](double value) { return std::isfinite(value); })
              && loss(candidate) < current_loss)
          {
            accepted = true;
            accepted_scale = scale;
            break;
          }
        }
        // The Newton direction decreases this strictly convex objective whenever the gradient is not zero, and every
        // earlier step decreased the loss. When no scaled step decreases it further, the limit of double precision is
        // reached: the current weights are the numerical optimum.
        if (!accepted)
        {
          converged = true;
          break;
        }
        w = candidate;
        double accepted_step_max = 0.0;
        for (const double step : step_values) accepted_step_max = std::max(accepted_step_max, std::abs(accepted_scale * step));
        if (accepted_step_max < 1e-8)
        {
          converged = true;
          break;
        }
      }
      if (!converged) return Fit {};
      for (std::size_t j = 0; j < COLS.size(); ++j) out.weights[COLS[j]] = w[j] / sd[j];
      out.valid = true;
      return out;
    }

    std::vector<std::size_t> keep(const std::vector<Candidate>& candidates, std::size_t k, const Fit& fit, double rt_tolerance_s)
    {
      // Without a fitted pre-score there is no ranking: keep all windows.
      std::vector<char> kept(candidates.size(), 1);
      if (fit.valid)
      {
        std::vector<std::size_t> begin;
        for (std::size_t i = 0; i < candidates.size(); ++i)
          if (i == 0 || candidates[i].precursor != candidates[i - 1].precursor) begin.push_back(i);
        const std::ptrdiff_t groups = static_cast<std::ptrdiff_t>(begin.size());
        begin.push_back(candidates.size());
#pragma omp parallel num_threads(SysInfo::ompThreadsOfThisThread())
        {
          std::vector<std::pair<double, std::size_t>> ranked;
#pragma omp for schedule(static)
          for (std::ptrdiff_t g = 0; g < groups; ++g)
          {
            if (begin[g + 1] - begin[g] <= k) continue;
            ranked.clear();
            for (std::size_t i = begin[g]; i < begin[g + 1]; ++i)
              ranked.emplace_back(-score(candidates[i], rt_tolerance_s, fit.weights), i);
            std::nth_element(ranked.begin(), ranked.begin() + k, ranked.end());
            for (std::size_t j = k; j < ranked.size(); ++j) kept[ranked[j].second] = 0;
          }
        }
      }
      std::vector<std::size_t> result;
      for (std::size_t i = 0; i < kept.size(); ++i) if (kept[i]) result.push_back(i);
      return result;
    }
  }
  namespace
  {
    constexpr std::size_t K12 = FragmentGrid::FRAGMENTS;

    [[noreturn]] void invalid(const std::string& message, const std::string& value)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, message, value);
    }

    /// A PQP transition ID as an integer; only canonical decimals (to_string gives the ID back) are accepted, so
    /// comparing the formatted integers compares the IDs.
    std::int64_t transitionNumber(std::string_view id)
    {
      std::int64_t v = 0;
      const auto [end, error] = std::from_chars(id.data(), id.data() + id.size(), v);
      if (error != std::errc() || end != id.data() + id.size() || std::to_string(v) != id)
        invalid("Transition IDs must be decimal integers", std::string(id));
      return v;
    }

    /// The transition IDs @p a < @p b as strings.
    bool transitionIdLess(std::int64_t a, std::int64_t b)
    {
      char x[24], y[24];
      const auto ex = std::to_chars(x, x + sizeof(x), a).ptr;
      const auto ey = std::to_chars(y, y + sizeof(y), b).ptr;
      return std::string_view(x, static_cast<std::size_t>(ex - x)) < std::string_view(y, static_cast<std::size_t>(ey - y));
    }

    bool safeText(std::string_view text) { return !text.empty() && text.find_first_of("\t\r\n") == std::string_view::npos; }

    bool sameValue(double a, double b) { return a == b || (std::isnan(a) && std::isnan(b)); }

    /// " rss_mb=<current> peak_mb=<peak>" for stage log lines (diagnostic only).
    std::string memoryNote()
    {
      std::size_t now = 0, peak = 0;
      SysInfo::getProcessMemoryConsumption(now);
      SysInfo::getProcessPeakMemoryConsumption(peak);
      return " rss_mb=" + std::to_string(now / 1024) + " peak_mb=" + std::to_string(peak / 1024);
    }

    std::string unmodified(const std::string& sequence)
    {
      try
      {
        return AASequence::fromString(sequence).toUnmodifiedString();
      }
      catch (const Exception::BaseException&)
      {
        std::string out;
        int depth = 0;
        for (char c : sequence)
        {
          if (c == '(' || c == '[') ++depth;
          else if (c == ')' || c == ']') --depth;
          else if (depth == 0 && c >= 'A' && c <= 'Z') out += c;
        }
        return out;
      }
    }

    double seconds(std::chrono::steady_clock::time_point since)
    {
      return std::chrono::duration<double>(std::chrono::steady_clock::now() - since).count();
    }

    double calibrationR2(const CalibrationResult& calibration)
    {
      double mean = 0.0;
      std::size_t count = 0;
      for (const auto& anchor : calibration.anchors)
      {
        if (!anchor.used || !std::isfinite(anchor.run_rt)) continue;
        mean += anchor.run_rt;
        ++count;
      }
      if (count < 2) return std::numeric_limits<double>::quiet_NaN();
      mean /= static_cast<double>(count);
      double total = 0.0;
      double residual = 0.0;
      for (const auto& anchor : calibration.anchors)
      {
        if (!anchor.used || !std::isfinite(anchor.run_rt)) continue;
        const double predicted = calibration.runRT(anchor.library_rt);
        total += (anchor.run_rt - mean) * (anchor.run_rt - mean);
        residual += (anchor.run_rt - predicted) * (anchor.run_rt - predicted);
      }
      return total > 0.0 ? 1.0 - residual / total : 1.0;
    }

  }  // namespace

  std::size_t adaptiveMaxPeaks(const std::vector<std::size_t>& counts, std::size_t k, double q, std::size_t cap)
  {
    if (k == 0 || counts.size() < k) return k;
    double n = 0.0;
    for (std::size_t r = 0; r < k; ++r) n += static_cast<double>(counts[r]);
    if (!(n > 0.0) || !(q > 0.0)) return k;
    // True winners per rank: the count less the false winners' even share. Log-linear fit over ranks k/2 .. k-1.
    const double floor = q * n / static_cast<double>(k);
    std::vector<double> x, y;
    for (std::size_t r = k / 2; r < k; ++r)
    {
      const double c = static_cast<double>(counts[r]) - floor;
      if (c > 0.0) x.push_back(static_cast<double>(r)), y.push_back(std::log(c));
    }
    if (x.size() < 2) return k;
    const double mx = std::accumulate(x.begin(), x.end(), 0.0) / x.size(), my = std::accumulate(y.begin(), y.end(), 0.0) / y.size();
    double sxy = 0.0, sxx = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) sxy += (x[i] - mx) * (y[i] - my), sxx += (x[i] - mx) * (x[i] - mx);
    const std::size_t most = std::max(k, cap);
    const double slope = sxy / sxx, rho = std::exp(slope);
    if (!(rho < 1.0)) return most;
    // Expected true winners at ranks >= k: the fitted count at rank k - 1 times rho / (1 - rho); each extra rank
    // multiplies that by rho.
    const double tail = std::exp(my + slope * (static_cast<double>(k - 1) - mx)) * rho / (1.0 - rho);
    const double allowed = q * n;
    if (tail <= allowed) return k;
    const double extra = std::ceil(std::log(allowed / tail) / std::log(rho));
    return std::min(most, k + static_cast<std::size_t>(extra));
  }

  SearchLibrary makeSearchLibrary(const AnalysisLibrary& lib, const CalibrationRT& cal, const std::vector<double>& rt_correction,
                                const std::vector<double>* fixed_rt, int threads,
                                const std::vector<double>& rt_window, const std::vector<char>* population)
  {
    const std::size_t np = lib.precursors.size();
    const double factor = 1.0 + cal.ms2_offset_ppm * 1e-6;
    const auto product = [&](std::uint64_t f) { double mz = lib.fragments[f].product_mz; mz *= factor; return mz; };
    const auto usable = [](double mz) { return std::isfinite(mz) && mz > 0.0; };
    const bool by_transition = fixed_rt == nullptr;
    // Fragment order within a precursor.
    const auto fragment_less = [&](std::uint64_t l, std::uint64_t r)
    {
      const double a = product(l), b = product(r);
      if (a != b) return a < b;
      if (by_transition && lib.fragments[l].transition != lib.fragments[r].transition)
        return transitionIdLess(lib.fragments[l].transition, lib.fragments[r].transition);
      return l < r;
    };
    std::vector<SearchPrecursor> all(np);
    std::vector<std::uint32_t> counts(np, 0);
    std::vector<std::uint64_t> lead(np, 0);  // leading fragment (first in fragment order)
    const auto signed_np = static_cast<std::ptrdiff_t>(np);
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 4096) num_threads(SysInfo::ompThreadsOfThisThread())
#endif
    for (std::ptrdiff_t i = 0; i < signed_np; ++i)
    {
      const std::size_t pi = static_cast<std::size_t>(i);
      if (population != nullptr && !(*population)[pi]) continue;  // No query: counts[pi] stays 0.
      const auto& p = lib.precursors[pi];
      double rt = p.library_rt, im = p.library_im;
      if (std::isfinite(rt)) rt = cal.map(rt);
      if (!rt_correction.empty() && std::isfinite(rt)) rt += rt_correction[pi];
      if (cal.has_im && std::isfinite(im) && im > 0.0) im = cal.im_intercept + cal.im_slope * im;
      bool has_rt = std::isfinite(rt);
      if (fixed_rt != nullptr) rt = (*fixed_rt)[pi], has_rt = std::isfinite(rt);
      if ((fixed_rt != nullptr && !has_rt) || p.id.empty() || !usable(p.mz)) continue;
      std::uint32_t count = 0;
      for (std::uint64_t f = lib.fragment_offset[pi]; f < lib.fragment_offset[pi + 1]; ++f)
      {
        if (!usable(product(f))) continue;
        if (count == 0 || fragment_less(f, lead[pi])) lead[pi] = f;
        ++count;
      }
      counts[pi] = count;
      SearchPrecursor& sp = all[pi];
      sp.precursor_mz = p.mz;
      sp.library_rt = rt;
      sp.has_library_rt = has_rt;
      sp.precursor_im = im;
      sp.has_precursor_im = std::isfinite(im) && im > 0.0;
      sp.is_decoy = p.decoy;
      sp.charge = p.charge;
      sp.key = static_cast<std::uint32_t>(pi);
      sp.rt_window_seconds = rt_window.empty() ? 0.0 : rt_window[pi];
    }
    std::vector<std::uint32_t> order;
    order.reserve(np);
    for (std::uint32_t pi = 0; pi < np; ++pi)
      if (counts[pi] > 0) order.push_back(pi);
    if (fixed_rt == nullptr)
    {
      struct Key
      {
        double precursor_mz, product_mz, seconds;
        bool has_rt;
        std::uint32_t precursor;
      };
      std::vector<Key> keys(order.size());
      for (std::size_t k = 0; k < order.size(); ++k)
      {
        const SearchPrecursor& sp = all[order[k]];
        keys[k] = {sp.precursor_mz, product(lead[order[k]]), sp.has_library_rt ? sp.library_rt : 0.0, sp.has_library_rt, order[k]};
      }
      parallelSort(keys, [&](const Key& l, const Key& r)
      {
        if (l.precursor_mz != r.precursor_mz) return l.precursor_mz < r.precursor_mz;
        if (l.product_mz != r.product_mz) return l.product_mz < r.product_mz;
        if (l.has_rt != r.has_rt) return !l.has_rt;
        if (l.has_rt && l.seconds != r.seconds) return l.seconds < r.seconds;
        const std::int64_t a = lib.fragments[lead[l.precursor]].transition, b = lib.fragments[lead[r.precursor]].transition;
        if (a != b) return transitionIdLess(a, b);
        const std::string_view x = lib.precursors[l.precursor].id, y = lib.precursors[r.precursor].id;
        if (x != y) return x < y;
        return l.precursor < r.precursor;
      }, threads > 0 ? static_cast<std::size_t>(threads) : 0);
      for (std::size_t k = 0; k < order.size(); ++k) order[k] = keys[k].precursor;
    }
    SearchLibrary out;
    out.precursors.resize(order.size());
    out.fragment_offsets.assign(order.size() + 1, 0);
    for (std::size_t k = 0; k < order.size(); ++k) out.fragment_offsets[k + 1] = out.fragment_offsets[k] + counts[order[k]];
    out.fragment_mz.resize(out.fragment_offsets.back());
    std::uint64_t max_fragments_used = 0;
    for (const std::uint32_t pi : order)
      max_fragments_used = std::max(max_fragments_used, lib.fragment_offset[pi + 1] - lib.fragment_offset[pi]);
#ifdef _OPENMP
    std::vector<std::vector<std::uint64_t>> fragment_buffers(static_cast<std::size_t>(omp_get_max_threads()));
#else
    std::vector<std::vector<std::uint64_t>> fragment_buffers(1);
#endif
    for (auto& buffer : fragment_buffers) buffer.reserve(static_cast<std::size_t>(max_fragments_used));
    const auto signed_count = static_cast<std::ptrdiff_t>(order.size());
#ifdef _OPENMP
#pragma omp parallel num_threads(SysInfo::ompThreadsOfThisThread())
#endif
    {
#ifdef _OPENMP
      auto& fragments = fragment_buffers[static_cast<std::size_t>(omp_get_thread_num())];
#else
      auto& fragments = fragment_buffers[0];
#endif
#ifdef _OPENMP
#pragma omp for schedule(static, 4096)
#endif
      for (std::ptrdiff_t k = 0; k < signed_count; ++k)
      {
        const std::uint32_t pi = order[static_cast<std::size_t>(k)];
        out.precursors[static_cast<std::size_t>(k)] = all[pi];
        fragments.clear();
        for (std::uint64_t f = lib.fragment_offset[pi]; f < lib.fragment_offset[pi + 1]; ++f)
          if (usable(product(f))) fragments.push_back(f);
        std::sort(fragments.begin(), fragments.end(), fragment_less);
        std::size_t o = out.fragment_offsets[static_cast<std::size_t>(k)];
        for (const std::uint64_t f : fragments) out.fragment_mz[o++] = product(f);
      }
    }
    return out;
  }

  namespace
  {
    /// Up to @p N fragments of precursor @p pi, most intense first (ties: lower m/z, then library order), with m/z
    /// multiplied by @p factor first (1 = library m/z).
    template<std::size_t N>
    std::size_t topFragments(const AnalysisLibrary& lib, std::uint32_t pi, double factor, std::array<double, N>& mz, std::array<double, N>& intensity)
    {
      const std::uint64_t begin = lib.fragment_offset[pi], end = lib.fragment_offset[pi + 1];
      std::vector<std::pair<double, double>> f;  // (m/z, intensity)
      f.reserve(end - begin);
      for (std::uint64_t i = begin; i < end; ++i)
      {
        double product = lib.fragments[i].product_mz;
        if (factor != 1.0) product *= factor;
        f.emplace_back(product, lib.fragments[i].library_intensity);
      }
      std::stable_sort(f.begin(), f.end(), [](const auto& a, const auto& b)
      {
        return a.second != b.second ? a.second > b.second : a.first < b.first;
      });
      mz.fill(0.0);
      intensity.fill(0.0);
      for (std::size_t k = 0; k < std::min(N, f.size()); ++k)
      {
        mz[k] = f[k].first;
        intensity[k] = f[k].second;
      }
      return f.size();
    }

    /// Forwards spectra and accumulates the time spent inside the wrapped consumer (the rest of a pass is reading).
    struct TimedConsumer final : Interfaces::IMSDataConsumer
    {
      explicit TimedConsumer(Interfaces::IMSDataConsumer& c) : inner(c) {}
      void consumeSpectrum(MSSpectrum& s) override
      {
        const auto t = std::chrono::steady_clock::now();
        inner.consumeSpectrum(s);
        consume_s += std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
        ++spectra;
        peaks += s.size();
      }
      void consumeChromatogram(MSChromatogram& c) override { inner.consumeChromatogram(c); }
      void setExpectedSize(Size s, Size c) override { inner.setExpectedSize(s, c); }
      void setExperimentalSettings(const ExperimentalSettings& e) override { inner.setExperimentalSettings(e); }
      Interfaces::IMSDataConsumer& inner;
      double consume_s = 0.0;
      std::size_t spectra = 0, peaks = 0;
    };

    /// Forward every spectrum to two consumers in order.
    struct TeeConsumer final : Interfaces::IMSDataConsumer
    {
      TeeConsumer(Interfaces::IMSDataConsumer& a, Interfaces::IMSDataConsumer& b) : first(a), second(b) {}
      void consumeSpectrum(MSSpectrum& s) override { first.consumeSpectrum(s); second.consumeSpectrum(s); }
      void consumeChromatogram(MSChromatogram& c) override { first.consumeChromatogram(c); second.consumeChromatogram(c); }
      void setExpectedSize(Size s, Size c) override { first.setExpectedSize(s, c); second.setExpectedSize(s, c); }
      void setExperimentalSettings(const ExperimentalSettings& e) override { first.setExperimentalSettings(e); second.setExperimentalSettings(e); }
      Interfaces::IMSDataConsumer& first;
      Interfaces::IMSDataConsumer& second;
    };

    /// Runs @p inner on its own thread behind a bounded queue of spectrum copies, so the raw reader decodes the next
    /// spectra while @p inner works. Order is kept. Call finish() after the read; it rethrows an error of @p inner.
    struct AsyncConsumer final : Interfaces::IMSDataConsumer
    {
      AsyncConsumer(Interfaces::IMSDataConsumer& c, std::size_t capacity, int threads) :
        inner(c), capacity(capacity), threads(threads), worker([this] { run(); }) {}
      ~AsyncConsumer() override { stop(); }
      void consumeSpectrum(MSSpectrum& s) override
      {
        std::unique_lock<std::mutex> lock(mutex);
        space.wait(lock, [this] { return queue.size() < capacity || error; });
        if (error) std::rethrow_exception(error);
        queue.push_back(s);
        ready.notify_one();
      }
      // Not spectra: after the queued spectra, on the reader thread.
      void consumeChromatogram(MSChromatogram& c) override { drain(); inner.consumeChromatogram(c); }
      void setExpectedSize(Size s, Size c) override { drain(); inner.setExpectedSize(s, c); }
      void setExperimentalSettings(const ExperimentalSettings& e) override { drain(); inner.setExperimentalSettings(e); }
      void finish()
      {
        drain();
        stop();
        if (error) std::rethrow_exception(error);
      }

    private:
      void drain()
      {
        std::unique_lock<std::mutex> lock(mutex);
        space.wait(lock, [this] { return (queue.empty() && !busy) || error; });
        if (error) std::rethrow_exception(error);
      }
      void stop()
      {
        {
          std::lock_guard<std::mutex> lock(mutex);
          done = true;
        }
        ready.notify_all();
        if (worker.joinable()) worker.join();
      }
      void run()
      {
        if (threads > 0) SysInfo::setOmpThreadsOfThisThread(threads);
#ifdef _OPENMP
        const int previous_omp_threads = threads > 0 && !SysInfo::ompThreadCountIsGlobal() ? omp_get_max_threads() : 0;
        if (previous_omp_threads > 0) omp_set_num_threads(threads);
#endif
        for (;;)
        {
          MSSpectrum s;
          {
            std::unique_lock<std::mutex> lock(mutex);
            ready.wait(lock, [this] { return !queue.empty() || done; });
            if (queue.empty() || error) break;
            s = std::move(queue.front());
            queue.pop_front();
            busy = true;
          }
          space.notify_all();
          try
          {
            inner.consumeSpectrum(s);
          }
          catch (...)
          {
            std::lock_guard<std::mutex> lock(mutex);
            error = std::current_exception();
          }
          {
            std::lock_guard<std::mutex> lock(mutex);
            busy = false;
          }
          space.notify_all();
        }
#ifdef _OPENMP
        if (previous_omp_threads > 0) omp_set_num_threads(previous_omp_threads);
#endif
        if (threads > 0) SysInfo::setOmpThreadsOfThisThread(0);
      }
      Interfaces::IMSDataConsumer& inner;
      std::size_t capacity;
      int threads;
      std::mutex mutex;
      std::condition_variable ready, space;
      std::deque<MSSpectrum> queue;
      bool busy = false, done = false;
      std::exception_ptr error;
      std::thread worker;  // last: starts after the other members exist
    };

    /// Stream a run into @p consumer; returns " read_s=.. consume_s=.. spectra=.. peaks=.." for the stage log.
    /// With a spectrum cache, the first call reads MS1 and MS2 from the run once and writes them to the cache (spectra
    /// of the other levels are not passed on); later calls replay the cache. Both deliver the same spectra in the same
    /// order as a direct read of @p levels.
    std::string readSpectra(const std::string& path, Interfaces::IMSDataConsumer& consumer, std::vector<Int> levels,
                            SpectrumCache* cache = nullptr, std::function<void(const std::string&)> log = {}, int threads = 0)
    {
      const auto t = std::chrono::steady_clock::now();
      TimedConsumer timed(consumer);
      std::string source = "";
      if (cache != nullptr && cache->complete())
      {
        cache->replay(timed, std::vector<int>(levels.begin(), levels.end()));
        source = " source=cache";
      }
      else
      {
        FileHandler reader;
        PeakFileOptions options;
        // The consumer runs on its own thread, so that the reader decodes the next spectra meanwhile (as the cache
        // replay does). timsTOF D1 and D8a: calibration read 166 s and 182 s, 248-1868 s without (same input, other
        // nodes: the consume time depends on the node load).
        AsyncConsumer async(timed, 64, threads);
        Interfaces::IMSDataConsumer& sink = async;
        if (cache != nullptr && cache->usable())
        {
          // Write-through: every MS1/MS2 spectrum is cached as read; only the requested levels reach the consumer.
          struct WriteThrough final : Interfaces::IMSDataConsumer
          {
            WriteThrough(SpectrumCache& c, Interfaces::IMSDataConsumer& i, std::vector<Int> l) : cache(c), inner(i), levels(std::move(l)) {}
            void consumeSpectrum(MSSpectrum& s) override
            {
              // A cache write error (for example a full disk) must not stop the run: drop the cache, keep streaming.
              if (cache.usable())
              {
                try
                {
                  cache.append(s);
                }
                catch (const std::runtime_error& e)
                {
                  failure = e.what();
                  cache.discard();
                }
              }
              if (std::find(levels.begin(), levels.end(), static_cast<Int>(s.getMSLevel())) != levels.end()) inner.consumeSpectrum(s);
            }
            void consumeChromatogram(MSChromatogram& c) override { inner.consumeChromatogram(c); }
            void setExpectedSize(Size s, Size c) override { inner.setExpectedSize(s, c); }
            void setExperimentalSettings(const ExperimentalSettings& e) override { inner.setExperimentalSettings(e); }
            SpectrumCache& cache;
            Interfaces::IMSDataConsumer& inner;
            std::vector<Int> levels;
            std::string failure;
          } through(*cache, sink, levels);
          options.setMSLevels({1, 2});
          reader.setOptions(options);
          try
          {
            reader.transformExperiment(path, &through, {}, ProgressLogger::NONE);
            async.finish();
            if (cache->usable())
            {
              try
              {
                cache->finishWriting();
              }
              catch (const std::runtime_error& e)
              {
                through.failure = e.what();
                if (log) log("WARNING: spectrum cache write failed (" + through.failure + "). Passes read the raw file.");
                cache->discard();
              }
            }
          }
          catch (...)
          {
            cache->discard();
            throw;
          }
          if (cache->usable())
          {
            source = " source=raw+cache_write cache_mb=" + std::to_string(cache->bytes() >> 20);
          }
          else
          {
            // In the stage line of the run (runs can be analysed at the same time, so a run logs only through its log).
            source = " source=raw cache_write_failed (spectrum cache disabled after a write error: " + through.failure +
                     "; later passes read the raw file)";
          }
        }
        else
        {
          options.setMSLevels(levels);
          reader.setOptions(options);
          reader.transformExperiment(path, &sink, {}, ProgressLogger::NONE);
          async.finish();
        }
      }
      const double total = std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
      return " wall_s=" + std::to_string(total) + " read_s=" + std::to_string(total - timed.consume_s) + " consume_s=" + std::to_string(timed.consume_s) +
             " spectra=" + std::to_string(timed.spectra) + " peaks=" + std::to_string(timed.peaks) + source;
    }

    /// Key of a fragment annotation. A recognized fragment type is normalised as the PQP reader does ("y3^1"). Any
    /// other type, also from a Parquet library, gets the prefix "unknown:" (AnalysisLibrary::annotation() is empty for
    /// it), and different unrecognized types keep different keys.
    std::string annotationKey(std::string_view type, std::int16_t ordinal, std::int8_t charge)
    {
      const std::string normal = normaliseFragmentType(std::string(type));
      if (normal != "unknown") return fragmentAnnotation(normal, ordinal, charge);
      return "unknown:" + fragmentAnnotation(type, ordinal, charge);
    }
  }

  /// Mobility half width (1/K0) of the trace tensor; also tells the matched filter the tensor's mobility bin width.
  constexpr double TRACE_IM_HALF_WIDTH = 0.03;

  std::vector<std::string> runFeatureNames()
  {
    std::vector<std::string> n;
    for (const auto& s : searchFeatureNames()) n.push_back(s);
    for (const auto& s : boundaryFeatureNames()) n.push_back(s);
    for (const auto& s : byIonFeatureNames()) n.push_back(s);
    for (const char* s : FragmentGrid::evidenceNames()) n.emplace_back(s);
    for (const char* s : FragmentGrid::deficitNames()) n.emplace_back(s);
    for (const char* s : InterferenceResolver::featureNames()) n.emplace_back(s);
    for (const auto& s : evidenceFeatureNames()) n.push_back(s);
    for (const auto& s : matchedFilterFeatureNames()) n.push_back(s);
    return n;
  }

  // ------------------------------------------------------------------------------------------------ library

  AnalysisLibrary AnalysisLibrary::read(const std::string& search_pqp, const std::string& scoring_pqp,
                                        const std::function<void(const std::string&)>& log)
  {
    AnalysisLibrary lib;
    // The annotation vocabulary is small. Intern it while streaming, and discard it once the scoring fragments
    // have been matched. No transition or precursor identity string is repeated per fragment.
    std::unordered_map<std::string, std::uint32_t> annotation_ids;
    std::vector<std::uint32_t> search_annotations;
    struct SearchReader final : LibraryVisitor
    {
      AnalysisLibrary& lib;
      std::unordered_map<std::string, std::uint32_t>& annotations;
      std::vector<std::uint32_t>& annotation_of;
      std::unordered_map<std::string, std::uint32_t> proteins;
      std::vector<std::uint32_t> precursor_of;

      SearchReader(AnalysisLibrary& l, std::unordered_map<std::string, std::uint32_t>& a, std::vector<std::uint32_t>& f) :
        lib(l), annotations(a), annotation_of(f) {}
      void expect(std::size_t n) override
      {
        lib.fragments.reserve(n);
        precursor_of.reserve(n);
        annotation_of.reserve(n);
        lib.precursors.reserve(n / 6 + 1);
        lib.index.reserve(n / 6 + 1);
      }
      void reset() override
      {
        lib = AnalysisLibrary();
        annotations.clear();
        annotation_of.clear();
        precursor_of.clear();
        proteins.clear();
      }
      void fragment(const FragmentView& f, const PrecursorView& c) override
      {
        auto it = lib.index.find(c.id);
        if (it == lib.index.end())
        {
          if (lib.precursors.size() >= UINT32_MAX) invalid("Too many library precursors", std::string(c.id));
          it = lib.index.emplace(std::string(c.id), static_cast<std::uint32_t>(lib.precursors.size())).first;
          Precursor p;
          p.id = it->first;
          p.sequence = c.sequence;
          p.charge = c.charge;
          p.library_rt = c.rt;
          p.library_im = c.drift_time;
          p.has_library_rt = std::isfinite(c.rt);
          p.mz = f.precursor_mz;
          p.decoy = f.decoy;
          std::string joined;
          for (const auto s : *c.proteins) { if (!joined.empty()) joined += ';'; joined += s; }
          auto [protein, inserted] = proteins.try_emplace(joined, static_cast<std::uint32_t>(proteins.size()));
          if (inserted) lib.protein_sets.push_back(std::move(joined));
          p.proteins = protein->second;
          lib.precursors.push_back(std::move(p));
        }
        const auto& p = lib.precursors[it->second];
        if (!sameValue(p.mz, f.precursor_mz) || p.decoy != f.decoy)
          invalid("Invalid or inconsistent library fragment", std::string(p.id));
        lib.fragments.push_back({f.product_mz, f.library_intensity, transitionNumber(f.transition_id)});
        precursor_of.push_back(it->second);
        const std::string a = annotationKey(f.fragment_type, f.fragment_nr, f.fragment_charge);
        annotation_of.push_back(annotations.try_emplace(a, static_cast<std::uint32_t>(annotations.size())).first->second);
      }
      void finish()
      {
        lib.fragment_offset.assign(lib.precursors.size() + 1, 0);
        for (const auto pi : precursor_of) ++lib.fragment_offset[pi + 1];
        std::partial_sum(lib.fragment_offset.begin(), lib.fragment_offset.end(), lib.fragment_offset.begin());
        // Preserve the relative file order within each precursor, even for interleaved fragments.
        if (!std::is_sorted(precursor_of.begin(), precursor_of.end()))
        {
          std::vector<Fragment> sorted(lib.fragments.size());
          std::vector<std::uint32_t> sorted_annotations(annotation_of.size());
          auto next = lib.fragment_offset;
          for (std::size_t i = 0; i < lib.fragments.size(); ++i)
          {
            const auto at = next[precursor_of[i]]++;
            sorted[at] = lib.fragments[i];
            sorted_annotations[at] = annotation_of[i];
          }
          lib.fragments.swap(sorted);
          annotation_of.swap(sorted_annotations);
        }
        std::vector<std::uint32_t>().swap(precursor_of);
        proteins.clear();
      }
    };
    auto traml_ids = [&]()
    {
      SearchReader reader(lib, annotation_ids, search_annotations);
      auto ids = visitAnyLibrary(search_pqp, reader, log);
      reader.finish();
      return ids;
    }();
    {
      // Keep the original map insertion and iteration order: duplicate TRAML names are resolved just as they were
      // when readPrecursorTraMLIDs fed the workflow and CalibrationCollector.
      const auto traml = traMLIDMap(traml_ids);
      std::vector<std::pair<std::string, std::string>>().swap(traml_ids);
      std::unordered_map<std::string, std::uint32_t> by_name;
      for (const auto& [id, name] : traml) by_name.emplace(name, lib.find(id));
      std::unordered_map<std::string_view, std::uint32_t> seed_partner;
      std::unordered_map<std::string, std::uint32_t> pair_index, sibling_index;
      for (std::uint32_t pi = 0; pi < lib.precursors.size(); ++pi)
      {
        const auto t = traml.find(std::string(lib.precursors[pi].id));
        if (t == traml.end()) invalid("Precursor without TRAML_ID", std::string(lib.precursors[pi].id));
        seed_partner.emplace(t->second, pi);
      }
      for (std::uint32_t pi = 0; pi < lib.precursors.size(); ++pi)
      {
        auto& p = lib.precursors[pi];
        const auto& name = traml.at(std::string(p.id));
        std::string key = name;
        if (p.decoy)
        {
          if (name.rfind("DECOY_", 0) != 0) invalid("Decoy TRAML_ID must be DECOY_<target TRAML_ID>", name);
          key = name.substr(6);
        }
        const std::string* sequence = &p.sequence;
        if (p.decoy)
        {
          const auto target = by_name.find(key);
          if (target != by_name.end() && target->second != UINT32_MAX) sequence = &lib.precursors[target->second].sequence;
        }
        const std::string family = unmodified(*sequence);
        const auto hash = CrossFitScorer::fnv1a(family);
        p.fold = static_cast<std::uint8_t>(hash % 3);
        p.rt_fold = static_cast<std::uint8_t>(hash % 5);
        p.family_seed = CrossFitScorer::fnv1a("v" + family);
        p.pair_seed = CrossFitScorer::fnv1a("v" + key);
        p.trace_safe = safeText(p.id) && safeText(family);
        p.pair = pair_index.try_emplace(key, static_cast<std::uint32_t>(pair_index.size())).first->second;
        const auto partner = seed_partner.find("DECOY_" + name);
        if (partner != seed_partner.end()) p.decoy_partner = partner->second;
        if (name.rfind("DECOY_", 0) != 0)
        {
          const auto decoy = by_name.find("DECOY_" + name);
          if (decoy != by_name.end()) lib.calibration_pairs.emplace_back(pi, decoy->second);
        }
        p.sibling_group = sibling_index.try_emplace((p.decoy ? "D" : "T") + p.sequence,
                                                   static_cast<std::uint32_t>(sibling_index.size())).first->second;
        if (p.sibling_group == lib.sibling_group_sizes.size()) lib.sibling_group_sizes.push_back(0);
        ++lib.sibling_group_sizes[p.sibling_group];
      }
      lib.pairs = pair_index.size();
      std::vector<int> pair_fold(lib.pairs, -1);
      for (const auto& p : lib.precursors) if (!p.decoy) pair_fold[p.pair] = p.fold;
      for (auto& p : lib.precursors) if (pair_fold[p.pair] >= 0) p.fold = static_cast<std::uint8_t>(pair_fold[p.pair]);
      // Targets without a decoy have no opponent in the paired competition. Flag them so they do not compete.
      std::vector<std::uint8_t> pair_has_decoy(lib.pairs, 0);
      for (const auto& p : lib.precursors) if (p.decoy) pair_has_decoy[p.pair] = 1;
      std::size_t n_targets = 0;
      for (auto& p : lib.precursors)
      {
        if (p.decoy) continue;
        ++n_targets;
        p.unpaired = !pair_has_decoy[p.pair];
        if (p.unpaired) ++lib.unpaired_targets;
      }
      if (lib.unpaired_targets > 0 && log)
      {
        log("Warning: " + std::to_string(lib.unpaired_targets) + " of " + std::to_string(n_targets) +
            " library targets (" + std::to_string(100.0 * lib.unpaired_targets / n_targets) +
            " %) have no decoy. They are excluded from the target-decoy competition and get q-value 1.");
      }
    }
    if (scoring_pqp.empty())
    {
      for (std::uint32_t pi = 0; pi < lib.precursors.size(); ++pi)
      {
        std::vector<std::uint64_t> list;
        for (auto f = lib.fragment_offset[pi]; f < lib.fragment_offset[pi + 1]; ++f) list.push_back(f);
        std::sort(list.begin(), list.end(), [&](auto a, auto b) { return lib.fragments[a].transition < lib.fragments[b].transition; });
        auto& p = lib.precursors[pi];
        p.scoring_count = static_cast<std::uint8_t>(std::min(K12, list.size()));
        for (std::size_t s = 0; s < p.scoring_count; ++s)
        {
          p.scoring_mz[s] = lib.fragments[list[s]].product_mz;
          p.scoring_library[s] = lib.fragments[list[s]].library_intensity;
          p.scoring_in_search[s] = true;
        }
      }
    }
    else
    {
      struct ScoringReader final : LibraryVisitor
      {
        AnalysisLibrary& lib;
        const std::unordered_map<std::string, std::uint32_t>& annotation_ids;
        const std::vector<std::uint32_t>& search_annotations;
        // Only the smallest twelve transition IDs are retained per precursor, never the scoring Library.
        std::vector<std::array<std::int64_t, K12>> ids;
        ScoringReader(AnalysisLibrary& l, const std::unordered_map<std::string, std::uint32_t>& a, const std::vector<std::uint32_t>& f) :
          lib(l), annotation_ids(a), search_annotations(f), ids(l.precursors.size()) {}
        void reset() override
        {
          for (auto& p : lib.precursors)
          {
            p.scoring_count = 0;
            p.scoring_mz.fill(0.0);
            p.scoring_library.fill(0.0);
            p.scoring_in_search.fill(false);
          }
        }
        void fragment(const FragmentView& f, const PrecursorView&) override
        {
          const auto pi = lib.find(f.precursor_id);
          if (pi == UINT32_MAX) return;
          auto& p = lib.precursors[pi];
          const auto id = transitionNumber(f.transition_id);
          std::size_t at = 0;
          while (at < p.scoring_count && ids[pi][at] <= id) ++at;
          if (at == K12) return;
          const auto count = std::min(K12, static_cast<std::size_t>(p.scoring_count) + 1);
          for (std::size_t s = count - 1; s > at; --s)
          {
            ids[pi][s] = ids[pi][s - 1];
            p.scoring_mz[s] = p.scoring_mz[s - 1];
            p.scoring_library[s] = p.scoring_library[s - 1];
            p.scoring_in_search[s] = p.scoring_in_search[s - 1];
          }
          ids[pi][at] = id;
          p.scoring_count = static_cast<std::uint8_t>(count);
          p.scoring_mz[at] = f.product_mz;
          p.scoring_library[at] = f.library_intensity;
          const auto a = annotation_ids.find(annotationKey(f.fragment_type, f.fragment_nr, f.fragment_charge));
          p.scoring_in_search[at] = a != annotation_ids.end() &&
            std::find(search_annotations.begin() + lib.fragment_offset[pi], search_annotations.begin() + lib.fragment_offset[pi + 1], a->second)
             != search_annotations.begin() + lib.fragment_offset[pi + 1];
        }
      };
      ScoringReader reader(lib, annotation_ids, search_annotations);
      visitAnyLibrary(scoring_pqp, reader, log);
    }
    for (auto& p : lib.precursors)
    {
      double maximum = 0.0;
      for (std::size_t s = 0; s < p.scoring_count; ++s) maximum = std::max(maximum, p.scoring_library[s]);
      for (std::size_t s = 0; s < p.scoring_count; ++s) p.scoring_library[s] /= std::max(maximum, 1e-12);
    }
    // Keep the (small) annotation vocabulary for the peak-map export: one 4-byte index per fragment.
    lib.annotation_names.assign(annotation_ids.size(), {});
    for (auto& [name, id] : annotation_ids) lib.annotation_names[id] = name;
    lib.fragment_annotation = std::move(search_annotations);
    return lib;
  }

  // ------------------------------------------------------------------------------------------------ run

  RunAnalysis::RunAnalysis(const AnalysisLibrary& library, RunOptions options, Log log) :
    library_(library), options_(std::move(options)), log_(std::move(log))
  {
  }

  void RunAnalysis::openCache_(const std::string& path, const Log& say)
  {
    if (options_.cache_store && (cache_ = options_.cache_store->take(path)))
    {
      say("Spectrum cache: " + cache_->directory() + " (kept from an earlier stage)");
      return;
    }
    if (!options_.spectrum_cache_dir.empty())
    {
      const std::string dir = options_.spectrum_cache_dir + "/opendia_cache_" + File::getUniqueName(false);
      try
      {
        cache_ = std::make_unique<SpectrumCache>(dir);
        say("Spectrum cache: " + dir);
      }
      catch (const std::runtime_error& e)
      {
        // The cache is optional: without it every pass reads the raw file.
        say(std::string("Warning: spectrum cache disabled (") + e.what() + "). Passes read the raw file.");
      }
    }
  }

  void RunAnalysis::closeCache_(const std::string& path)
  {
    // Called from a destructor: an error only loses the kept cache.
    if (options_.keep_cache && options_.cache_store && cache_ && cache_->complete())
    {
      try
      {
        const std::string dir = cache_->directory();
        const bool kept = options_.cache_store->put(path, std::move(cache_));
        if (log_) log_("Spectrum cache: " + dir + (kept ? " kept for a later stage" : " removed (the disk has no room to keep it)"));
      }
      catch (...)
      {
      }
    }
    cache_.reset();
  }

  bool RunAnalysis::describe_(std::uint32_t pi, CalibrationPrecursor& out) const
  {
    const auto& lib = library_;
    if (pi == UINT32_MAX || pi >= lib.precursors.size()) return false;
    const auto& p = lib.precursors[pi];
    out.id = p.id;
    out.precursor_mz = p.mz;
    out.library_rt = p.library_rt;
    out.library_im = p.library_im;
    out.is_decoy = p.decoy;
    out.fragments = topFragments(lib, pi, 1.0, out.fragment_mz, out.library_intensity);
    return out.fragments != 0;
  }

  PanelSearch RunAnalysis::panelSearch_(const std::string& path, const CalibrationOptions& options, const Log& say, bool sample,
                                        const CalibrationRT* cal, const PanelSearch::Pairs* pool_override)
  {
    const auto t0 = std::chrono::steady_clock::now();
    const auto& lib = library_;
    const auto& pool = pool_override != nullptr ? *pool_override : (lib.search_pairs.empty() ? lib.calibration_pairs : lib.search_pairs);
    PanelSearch::Pairs eligible;
    const auto eligible_member = [&](std::uint32_t pi)
    {
      if (cal == nullptr) return lib.calibrates(pi, options);
      return pi < lib.precursors.size() && lib.fragment_offset[pi + 1] - lib.fragment_offset[pi] >= PanelSearch::MIN_MATCHES;
    };
    for (const auto& [target, decoy] : pool)
      if (eligible_member(target) && eligible_member(decoy)) eligible.emplace_back(target, decoy);
    // An even sample of search_pool pairs (in pool order).
    std::size_t search_pool = sample ? options.search_pool : 0;
    if (search_pool > 0 && eligible.size() > search_pool)
    {
      PanelSearch::Pairs sample(search_pool);
      for (std::size_t i = 0; i < search_pool; ++i) sample[i] = eligible[i * eligible.size() / search_pool];
      eligible = std::move(sample);
    }
    const bool im = cal != nullptr && cal->has_im;
    // Calibrated: the library (predicted) fragments, which rank the precursors better than every b and y ion (D3, D7,
    // D8b: 0.4-2.0 % more DIA-NN precursors in the top 1.6M pairs). Uncalibrated: every b and y ion, so that the search
    // needs no fragment prediction.
    const bool predicted = cal != nullptr;
    const auto fragments = [&lib, cal, im, predicted](std::uint32_t pi, double& precursor_mz, double& precursor_im, std::vector<double>& out)
    {
      const auto& p = lib.precursors[pi];
      if (predicted)
      {
        for (std::uint64_t i = lib.fragment_offset[pi]; i < lib.fragment_offset[pi + 1]; ++i) out.push_back(lib.fragments[i].product_mz);
        precursor_mz = p.mz;
        precursor_im = im && std::isfinite(p.library_im) && p.library_im > 0.0 ? cal->im_intercept + cal->im_slope * p.library_im : p.library_im;
        return !out.empty();
      }
      if (p.sequence.empty()) return false;
      AASequence sequence;
      try
      {
        sequence = AASequence::fromString(p.sequence);
      }
      catch (const Exception::BaseException&)
      {
        return false;
      }
      const Preparation::IonLadder ladder(sequence);
      for (int z = 1; z <= std::max(1, std::min(2, p.charge - 1)); ++z)
        for (const char type : {'y', 'b'})
          for (std::size_t ordinal = 2; ordinal < ladder.size(); ++ordinal) out.push_back(ladder.ion(type, ordinal, z));
      precursor_mz = p.mz;
      precursor_im = im && std::isfinite(p.library_im) && p.library_im > 0.0 ? cal->im_intercept + cal->im_slope * p.library_im : p.library_im;
      return true;
    };
    const double ppm = cal != nullptr && cal->has_ms2 ? cal->ms2_tolerance_ppm : options.search_ppm;
    PanelSearch search(std::move(eligible), fragments, ppm, options.search_im_slice, im ? cal->im_tolerance : options.search_im,
                       options_.threads, options.search_peaks, options_.im_array_as_vssc);
    if (cal != nullptr)
    {
      // Each member in its calibrated RT window; a member without a library RT in every spectrum.
      const auto& pairs = search.pairs();
      std::vector<float> lower(2 * pairs.size(), -std::numeric_limits<float>::infinity());
      std::vector<float> upper(2 * pairs.size(), std::numeric_limits<float>::infinity());
      for (std::size_t k = 0; k < pairs.size(); ++k)
        for (std::size_t side = 0; side < 2; ++side)
        {
          const auto& p = lib.precursors[side == 0 ? pairs[k].first : pairs[k].second];
          if (!p.has_library_rt) continue;
          const double center = cal->map(p.library_rt);
          lower[2 * k + side] = static_cast<float>(center - cal->tolerance_s);
          upper[2 * k + side] = static_cast<float>(center + cal->tolerance_s);
        }
      search.calibrate(std::move(lower), std::move(upper), cal->has_ms2 ? cal->ms2_offset_ppm : 0.0);
    }
    const std::string io = readSpectra(path, search, {2}, cache_.get(), [&](const std::string& line) { say(line); }, options_.threads);
    search.finish();
    const auto& w = search.stats();
    say("Spectrum search: scored " + std::to_string(search.scoredPairs()) + " of " + std::to_string(search.pairs().size()) +
        " pairs seconds=" + std::to_string(std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()) + io +
        " windows=" + std::to_string(w.windows) + " bands=" + std::to_string(w.bands) + " index_entries=" +
        std::to_string(w.index_entries) + " pseudo_spectra=" + std::to_string(w.pseudo_spectra) + " clusters=" +
        std::to_string(w.clusters) + " entries=" + std::to_string(w.entries) + " matched_members=" + std::to_string(w.members) +
        " split_s=" + std::to_string(w.split_seconds) + " index_s=" + std::to_string(w.index_seconds) + " match_s=" +
        std::to_string(w.match_seconds));
    return search;
  }

  std::vector<std::pair<std::string, double>> RunAnalysis::calibrate_(const std::string& path, RunResult& result, const Log& say,
                                                                      std::chrono::steady_clock::time_point t_run)
  {
    auto& lib = library_;
    // 1. Calibration (uncalibrated library).
    const auto describe = [this](std::uint32_t pi, CalibrationPrecursor& out) { return describe_(pi, out); };
    std::vector<std::pair<std::string, double>> anchors;  // used anchors: precursor id, run RT
    double rt_r2 = std::numeric_limits<double>::quiet_NaN();
    {
      CalibrationOptions copt = options_.calibration;
      std::optional<CalibrationResult> calibrated;
      std::optional<CalibrationWindow> window;
      std::size_t passes = 0;
      const auto* panel = &lib.calibration_pairs;
      PanelSearch::Pairs searched;  // panel of the spectrum search: first (panel_search_first) or once the library panel failed
      bool sampled = false;         // the search panel came from a sample of the pool
      // The search chooses only from a pool larger than the panel. Otherwise its panel is the library panel without the
      // pairs it did not score, which narrows the RT spread fit (0010R: 130 s instead of 182 s tolerance, -30% IDs).
      const auto& pool = lib.search_pairs.empty() ? lib.calibration_pairs : lib.search_pairs;
      if (options_.panel_search_first && pool.size() <= copt.panel_targets)
        say("Calibration: library panel, the search pool (" + std::to_string(pool.size()) + " pairs) fits in the panel");
      else if (options_.panel_search_first)
      {
        // A sample of the pool first (fast); the whole pool if its panel fails (a weak run has few found pairs).
        sampled = copt.search_pool > 0 && pool.size() > copt.search_pool;
        searched = panelSearch_(path, copt, say, true).panel(copt.panel_targets);
        say("Calibration: spectrum search panel=" + std::to_string(searched.size()) + " pairs");
        if (searched.size() >= CalibrationCollector::MIN_PAIRS) panel = &searched;
        else if (sampled)
        {
          say("Calibration: spectrum search sample has too few pairs; searching the whole pool");
          sampled = false;
          searched = panelSearch_(path, copt, say, false).panel(copt.panel_targets);
          say("Calibration: spectrum search panel=" + std::to_string(searched.size()) + " pairs");
          if (searched.size() >= CalibrationCollector::MIN_PAIRS) panel = &searched;
        }
      }
      while (!calibrated)
      {
        CalibrationCollector collector(*panel, describe, copt, window);
        collector.setThreads(options_.threads);
        collector.setIonMobilityArrayAsVSSC(options_.im_array_as_vssc);
        const std::string io = readSpectra(path, collector, {1, 2}, cache_.get(), [&](const std::string& line) { say(line); }, options_.threads);
        ++passes;
        say("Calibration: pass " + std::to_string(passes) + " collected panel=" + std::to_string(collector.panelSize()) + io);
        std::optional<CalibrationWindow> retry_window;
        try
        {
          calibrated = collector.calibrate(options_.window_panel_targets ? &retry_window : nullptr);
        }
        catch (const std::runtime_error& error)
        {
          if (!window && options_.window_panel_targets > copt.panel_targets && retry_window)
          {
            say(std::string("Calibration: whole-run pass failed (") + error.what() + "); windowed pass with up to " +
                std::to_string(options_.window_panel_targets) + " targets.");
            window = retry_window;
            copt.panel_targets = options_.window_panel_targets;
            continue;
          }
          // The library panel failed, also in its windowed pass (too few of its members in this run): a panel from the
          // run's own evidence, once, calibrated from the start.
          if (searched.empty() && options_.panel_search && dynamic_cast<const RunDataError*>(&error) != nullptr)
          {
            say(std::string("Calibration: library panel failed (") + error.what() + "); spectrum search for a panel.");
            window.reset();
            copt = options_.calibration;
            searched = panelSearch_(path, copt, say).panel(copt.panel_targets);
            say("Calibration: spectrum search panel=" + std::to_string(searched.size()) + " pairs");
            if (searched.size() >= CalibrationCollector::MIN_PAIRS)
            {
              panel = &searched;
              continue;
            }
          }
          // A sampled search panel can be too small to calibrate, which leaves the library panel selected. Search the
          // whole pool before retrying the library panel in that case.
          if (sampled && dynamic_cast<const RunDataError*>(&error) != nullptr)
          {
            say(std::string("Calibration: spectrum search panel of the pool sample failed (") + error.what() + "); spectrum search of the whole pool.");
            window.reset();
            copt = options_.calibration;
            sampled = false;
            searched = panelSearch_(path, copt, say).panel(copt.panel_targets);
            say("Calibration: spectrum search panel=" + std::to_string(searched.size()) + " pairs");
            if (searched.size() >= CalibrationCollector::MIN_PAIRS)
            {
              panel = &searched;
              continue;
            }
          }
          if (panel == &searched && dynamic_cast<const RunDataError*>(&error) != nullptr)
          {
            say(std::string("Calibration: spectrum search panel failed (") + error.what() + "); library panel.");
            window.reset();
            copt = options_.calibration;
            panel = &lib.calibration_pairs;
            continue;
          }
          throw;
        }
      }
      std::ostringstream json;
      writeCalibrationJSON(*calibrated, copt, json);
      result.calibration_json = json.str();
      rt_r2 = calibrationR2(*calibrated);
      std::istringstream in(result.calibration_json);
      result.calibration = readCalibrationRT(in, path);
      for (const auto& a : calibrated->anchors)
        if (a.used) anchors.emplace_back(a.precursor_id, a.run_rt);
      say("Calibration: passes=" + std::to_string(passes) + " used anchors=" + std::to_string(anchors.size()));
      // A windowed pass reports the first pass's stage-1 values; n/a if its window did not carry them.
      const auto stage1 = [&](const auto& value) { return calibrated->stage1_diagnostics ? std::to_string(value) : std::string("n/a"); };
      say("Calibration: stage1 anchors=" + stage1(calibrated->stage1_targets) + " map_excess=" +
          stage1(calibrated->stage1_path_excess) + " stage1_spread_s=" + stage1(calibrated->stage1_excess_sigma_s) +
          " stage3_spread_s=" + std::to_string(calibrated->stage1_sigma_s) + " stage3_half_window_s=" +
          std::to_string(calibrated->stage3_half_window_s) + " stage3_anchors=" + std::to_string(calibrated->anchor_targets) +
          " rt_spread_s=" + std::to_string(calibrated->rt_spread_s) + " rt_spread_share=" + std::to_string(calibrated->rt_spread_share) +
          " rt_spread_points=" + std::to_string(calibrated->rt_spread_points) + " rt_map_sigma_s=" + std::to_string(calibrated->rt_map.sigma));
      if (calibrated->rt_tolerance_run_share > CalibrationResult::WIDE_RT_TOLERANCE_SHARE)
      {
        say("WARNING: run " + path + ": the RT tolerance (" + std::to_string(calibrated->rt_tolerance_s) + " s) is " +
            std::to_string(100.0 * calibrated->rt_tolerance_run_share) + " % of the run span. The RT evidence is weak and " +
            "fewer precursors are likely to pass. Check that the library matches the sample.");
      }
      result.calibration_result = std::move(*calibrated);
    }
    if (options_.im_tolerance_scale != 1.0 && result.calibration.has_im)
      result.calibration.im_tolerance *= options_.im_tolerance_scale;
    const CalibrationRT& cal = result.calibration;
    if (!cal.has_ms2) throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Calibration has no fragment mass model", path);
    say("Calibration fit: anchors=" + std::to_string(anchors.size()) + " rt_r2=" + std::to_string(rt_r2) +
        " rt_tolerance_s=" + std::to_string(cal.tolerance_s) + " ms2_offset_ppm=" + std::to_string(cal.ms2_offset_ppm) +
        " ms2_tolerance_ppm=" + std::to_string(cal.ms2_tolerance_ppm) + " ms1_offset_ppm=" + std::to_string(cal.ms1_offset_ppm) +
        " ms1_tolerance_ppm=" + std::to_string(cal.ms1_tolerance_ppm) + " ms1_points=" + std::to_string(cal.ms1_points) + " im_tolerance=" +
        (cal.has_im ? std::to_string(cal.im_tolerance) : "NA") + " boundary_half_widths=" + std::to_string(cal.boundary_half_widths) +
        " seconds=" + std::to_string(seconds(t_run)));
    if (!cal.has_ms1)
      say("Calibration: no precursor mass model (ms1_points=" + std::to_string(cal.ms1_points) + ", 50 needed). The MS1 evidence uses " +
          "the library precursor m/z and " + std::to_string(CalibrationRT::FALLBACK_MS1_PPM) + " ppm.");
    else if (cal.ms1_window_limited)
      say("Calibration: the precursor m/z offset (" + std::to_string(cal.ms1_offset_ppm) + " ppm) and half width (" +
          std::to_string(cal.ms1_tolerance_ppm) + " ppm) reach the edge of the measurement window (" +
          std::to_string(options_.calibration.search_ppm) + " ppm around the library m/z): the edge sets the half width.");
    return anchors;
  }

  void RunAnalysis::search_(const std::string& path, const CalibrationRT& cal, const std::vector<double>& rt_correction,
                            double rt_tolerance_s, const Log& say, const StreamSearch::CandidateSink& consume,
                            std::string_view pass, const std::vector<double>* fixed_rt, bool ms1,
                            const std::vector<double>& rt_window, std::size_t max_peaks, const std::vector<char>* population)
  {
    auto& lib = library_;
    const auto t_search = std::chrono::steady_clock::now();
    std::size_t count = 0;
    std::string search_io;
    {
      SearchOptions so;
      so.rt_window_seconds = rt_tolerance_s;
      so.fragment_tolerance_ppm = cal.ms2_tolerance_ppm;
      if (cal.has_im) so.ion_mobility_tolerance_vssc = cal.im_tolerance;
      so.ion_mobility_array_as_vssc = options_.im_array_as_vssc;
      so.picker.max_peaks = max_peaks > 0 ? max_peaks : options_.max_peaks > 0 ? options_.max_peaks : AUTO_INITIAL_PEAKS;
      so.picker.valley_fraction = options_.search_valley_fraction;
      so.picker.boundary_half_widths = cal.boundary_half_widths;
      so.min_transitions = options_.min_transitions;
      so.ms1_evidence = ms1;
      so.ms1_tolerance_ppm = cal.ms1Tolerance();
      so.ms1_offset_ppm = cal.ms1Offset();
      // Only the second survey stage uses per-fragment, mobility and MS1 evidence.
      so.fragment_evidence = ms1;
      const auto t_q = std::chrono::steady_clock::now();
      SearchLibrary search_library = makeSearchLibrary(lib, cal, rt_correction, fixed_rt, options_.threads, rt_window, population);
      const double queries_s = seconds(t_q);
      const std::size_t query_count = search_library.fragment_mz.size();
      if (query_count == 0)
      {
        say("Search: pass=" + std::string(pass) + " candidates=0 (no precursor to search)");
        return;
      }
      const auto t_c = std::chrono::steady_clock::now();
      StreamSearch search(std::move(search_library), so, [&](std::uint32_t pi, std::span<const SearchCandidate> peaks)
      {
        count += peaks.size();
        consume(pi, peaks);
      });
      search_io = " queries=" + std::to_string(query_count) + " queries_s=" + std::to_string(queries_s) + " construct_s=" + std::to_string(seconds(t_c));
      search_io += readSpectra(path, search, so.ms1_evidence ? std::vector<Int>{1, 2} : std::vector<Int>{2}, cache_.get(), {}, options_.threads);
      const auto t_finish = std::chrono::steady_clock::now();
      search.finish();
      search_io += " finish_s=" + std::to_string(seconds(t_finish)) + search.timing();
    }
    say("Search: pass=" + std::string(pass) + " candidates=" + std::to_string(count) + " seconds=" +
        std::to_string(seconds(t_search)) + search_io);
  }

  RunAnalysis::Survey RunAnalysis::survey(const std::string& path)
  {
    RunResult result;
    result.run = path;
    const auto say = [&](const std::string& line)
    {
      result.log.push_back(line + memoryNote());
      if (log_) log_(result.log.back());
    };
    struct CacheScope { RunAnalysis& analysis; const std::string& path; ~CacheScope() { analysis.closeCache_(path); } } cache_scope{*this, path};
    openCache_(path, say);
    calibrate_(path, result, say, std::chrono::steady_clock::now());
    auto surveyed = surveySearch_(path, result, say, false);
    surveyed.calibration_json = std::move(result.calibration_json);
    surveyed.log = std::move(result.log);
    return surveyed;
  }

  RunAnalysis::Survey RunAnalysis::surveySearch_(const std::string& path, const RunResult& result, const Log& say, bool all_pairs)
  {
    Survey survey;
    const std::size_t np = library_.precursors.size();
    SearchPeak none;
    none.precursor = UINT32_MAX;
    survey.coelution.assign(np, 0.0);
    survey.best.assign(np, none);
    survey.rt_tolerance_s = result.calibration.tolerance_s;
    {
      // Stage 1: the calibrated spectrum search. The best spectrum of a precursor gives its apex.
      const CalibrationRT& cal = result.calibration;
      // The FASTA survey library sets search_pairs to every pair. In the run stage, the survey searches every
      // target-decoy pair of the library (search_pairs or calibration_pairs can hold fewer).
      PanelSearch::Pairs every_pair;
      if (all_pairs)
      {
        constexpr auto none_pi = std::numeric_limits<std::uint32_t>::max();
        std::vector<std::pair<std::uint32_t, std::uint32_t>> members(library_.pairs, {none_pi, none_pi});
        for (std::uint32_t i = 0; i < np; ++i)
        {
          const auto& p = library_.precursors[i];
          if (p.pair >= members.size()) continue;
          (p.decoy ? members[p.pair].second : members[p.pair].first) = i;
        }
        for (const auto& m : members)
          if (m.first != none_pi && m.second != none_pi) every_pair.push_back(m);
      }
      const PanelSearch search = panelSearch_(path, options_.calibration, say, false, &cal, every_pair.empty() ? nullptr : &every_pair);
      for (std::size_t k = 0; k < search.pairs().size(); ++k)
        for (std::size_t side = 0; side < 2; ++side)
        {
          const float score = search.score(k, side), rt = search.bestRT(k, side);
          if (!(score > 0.0f) || !std::isfinite(rt)) continue;
          const std::uint32_t i = side == 0 ? search.pairs()[k].first : search.pairs()[k].second;
          auto& best = survey.best[i];
          best.precursor = i;
          best.coelution = score;
          best.rt_apex = best.rt_start = best.rt_end = rt;
          best.apex_rt_error_seconds = library_.precursors[i].has_library_rt ? rt - cal.map(library_.precursors[i].library_rt) : 0.0;
          survey.coelution[i] = score;
        }
    }
    // Stage 2: every fragment and the MS1 isotopes, only around the apex of the best stage-1 peak (spectrum cache).
    std::vector<double> apex(np, std::numeric_limits<double>::quiet_NaN());
    for (std::size_t i = 0; i < np; ++i)
      if (survey.best[i].precursor != UINT32_MAX) apex[i] = survey.best[i].rt_apex;
    if (options_.survey_stage2_pairs > 0)
    {
      // Only the top pairs of the stage-1 ranking (ties: lower pair).
      std::size_t pairs = 0;
      for (const auto& p : library_.precursors) pairs = std::max<std::size_t>(pairs, p.pair + 1);
      std::vector<double> stat(pairs, 0.0);
      for (std::size_t i = 0; i < np; ++i)
        if (survey.best[i].precursor != UINT32_MAX) stat[library_.precursors[i].pair] = std::max(stat[library_.precursors[i].pair], survey.best[i].coelution);
      std::vector<std::uint32_t> order(pairs);
      std::iota(order.begin(), order.end(), 0u);
      const std::size_t keep = std::min(pairs, options_.survey_stage2_pairs);
      // Only membership is used. Pair index breaks ties, so a partition selects exactly the sorted prefix.
      if (keep < pairs)
      {
        std::nth_element(order.begin(), order.begin() + static_cast<std::ptrdiff_t>(keep), order.end(),
                         [&](std::uint32_t a, std::uint32_t b) { return stat[a] != stat[b] ? stat[a] > stat[b] : a < b; });
      }
      std::vector<char> kept(pairs, 0);
      for (std::size_t k = 0; k < keep; ++k) kept[order[k]] = 1;
      for (std::size_t i = 0; i < np; ++i)
        if (!kept[library_.precursors[i].pair]) apex[i] = std::numeric_limits<double>::quiet_NaN();
    }
    survey.stage2_index.assign(np, UINT32_MAX);
    const auto selected = std::count_if(apex.begin(), apex.end(), [](double rt) { return std::isfinite(rt); });
    if (selected > 0)
    {
      survey.stage2.reserve(static_cast<std::size_t>(selected));
      const auto keep_nearest = [&](std::uint32_t i, std::span<const SearchCandidate> peaks)
      {
        // Keep the first peak in search order on ties, as for the stage-1 maximum.
        const auto nearest = std::min_element(peaks.begin(), peaks.end(), [](const auto& a, const auto& b)
        {
          return std::abs(a.apex_rt_error_seconds) < std::abs(b.apex_rt_error_seconds);
        });
        survey.stage2_index[i] = static_cast<std::uint32_t>(survey.stage2.size());
        survey.stage2.push_back(*nearest);
        survey.stage2.back().precursor = i;
      };
      search_(path, result.calibration, {}, options_.survey_stage2_window_s, say, keep_nearest, "survey2", &apex, true);
    }
    return survey;
  }

  RunResult RunAnalysis::run(const std::string& path)
  {
    RunResult result;
    result.run = path;
    const auto say = [&](const std::string& line)
    {
      result.log.push_back(line + memoryNote());
      if (log_) log_(result.log.back());
    };
    const auto t_run = std::chrono::steady_clock::now();
    struct CacheScope
    {
      RunAnalysis& analysis;
      const std::string& path;
      ~CacheScope() { analysis.closeCache_(path); }
    } cache_scope{*this, path};
    openCache_(path, say);
    const auto anchors = calibrate_(path, result, say, t_run);
    result.anchors = anchors;
    const auto survey_start = std::chrono::steady_clock::now();
    const auto survey = surveySearch_(path, result, say, true);
    const double survey_seconds = seconds(survey_start);
    const auto& lib = library_;
    std::vector<std::size_t> pair_of(lib.precursors.size());
    std::size_t pairs = 0;
    for (std::size_t i = 0; i < lib.precursors.size(); ++i)
    {
      pair_of[i] = lib.precursors[i].pair;
      pairs = std::max(pairs, pair_of[i] + 1);
    }
    std::vector<double> pair_mass(pairs, 0.0);
    for (std::size_t i = 0; i < lib.precursors.size(); ++i)
      if (!lib.precursors[i].decoy) pair_mass[pair_of[i]] = (lib.precursors[i].mz - 1.007276) * lib.precursors[i].charge;
    std::vector<std::uint32_t> precursor;
    std::vector<float> x, s1;
    std::vector<double> apex;
    for (std::size_t i = 0; i < lib.precursors.size(); ++i)
    {
      const auto* second = survey.secondPeak(i);
      if (!second || survey.best[i].precursor == UINT32_MAX) continue;
      const auto features = SurveyModel::stage2Features(lib, static_cast<std::uint32_t>(i), survey.best[i], *second,
                                                        survey.rt_tolerance_s, pair_mass[pair_of[i]]);
      precursor.push_back(static_cast<std::uint32_t>(i));
      x.insert(x.end(), features.begin(), features.end());
      s1.push_back(static_cast<float>(survey.best[i].coelution));
      apex.push_back(second->rt_apex);
    }
    std::vector<double> row_score;
    const auto stat = SurveyModel::learnedSurvey(lib, pair_of, pairs, precursor, x, s1, say, &row_score);
    std::vector<double> target(pairs, 0.0), decoy(pairs, 0.0);
    std::vector<std::size_t> target_row(pairs, SIZE_MAX), decoy_row(pairs, SIZE_MAX);
    for (std::size_t r = 0; r < precursor.size(); ++r)
    {
      const auto pi = precursor[r];
      auto& values = lib.precursors[pi].decoy ? decoy : target;
      auto& rows = lib.precursors[pi].decoy ? decoy_row : target_row;
      if (row_score[r] >= values[pair_of[pi]]) values[pair_of[pi]] = row_score[r], rows[pair_of[pi]] = r;
    }
    const auto q = SurveyModel::pairQ(target, decoy);
    std::vector<std::size_t> train;
    std::vector<double> y;
    std::vector<std::uint32_t> folds;
    std::vector<double> claim_rank(2 * lib.precursors.size(), std::numeric_limits<double>::quiet_NaN());
    std::size_t target_hits = 0, decoy_hits = 0;
    const std::size_t stage1_precursors = std::count_if(survey.best.begin(), survey.best.end(), [](const auto& peak) { return peak.precursor != UINT32_MAX; });
    for (std::size_t k = 0; k < pairs; ++k)
    {
      const auto tr = target_row[k], dr = decoy_row[k];
      const bool target_wins = tr != SIZE_MAX && (dr == SIZE_MAX || target[k] > decoy[k]);
      const auto row = target_wins ? tr : dr;
      if (row == SIZE_MAX || q[k] > SURVEY_CLAIM_Q) continue;
      const auto pi = precursor[row];
      claim_rank[2 * pi] = row_score[row];
      claim_rank[2 * pi + 1] = apex[row];
      if (q[k] > 0.01) continue;
      if (!lib.precursors[pi].decoy && lib.precursors[pi].has_library_rt && std::isfinite(lib.precursors[pi].library_rt))
      {
        train.push_back(pi);
        y.push_back(apex[row] - result.calibration.map(lib.precursors[pi].library_rt));
        folds.push_back(lib.precursors[pi].rt_fold);
      }
      (lib.precursors[pi].decoy ? decoy_hits : target_hits) += 1;
    }
    say("Run survey: stage1_precursors=" + std::to_string(stage1_precursors) + " stage2_rows=" + std::to_string(precursor.size()) +
        " stage2_pairs=" + std::to_string(pairs) + " hits_target=" + std::to_string(target_hits) + " hits_decoy=" + std::to_string(decoy_hits) +
        " training_ids=" + std::to_string(train.size()) + " survey_seconds=" + std::to_string(survey_seconds));
    // One full search. The survey hits give the RT refinement (if there are sufficient hits) and the claim competition.
    std::pair<std::vector<double>, double> refined{{}, result.calibration.tolerance_s};
    if (options_.rt_refine && train.size() >= options_.rt_refine_min_ids)
      refined = refineRT_(train, y, folds, result.calibration.tolerance_s, "RT refine (run survey)", say);
    if (refined.first.empty())
    {
      refined.second = result.calibration.tolerance_s;
      say("RT refinement is not available. Search with the calibration RT map.");
    }
    result.max_peaks = options_.max_peaks == 0 ? SURVEY_REFINE_PEAKS : options_.max_peaks;
    say("Candidate peaks: " + std::to_string(result.max_peaks));
    result.rt_correction = refined.first;
    result.rt_tolerance_s = refined.second;
    searchAndScore_(path, result, anchors, refined.first, refined.second, say, t_run, &claim_rank, refined.first.empty() ? "calibrated" : "rt_refined");
    finishRun_(path, result, say);
    return result;
  }

  void RunAnalysis::rebalanceThreads_(const std::string& stage, const Log& say)
  {
    // A run left alone at the end takes every thread from its next stage on (the results do not depend on the threads).
    const int budget = RunPool::threadBudget(options_.threads);
    if (budget <= options_.threads) return;
    if (admitted_threads_ == 0) admitted_threads_ = options_.threads;
    options_.threads = budget;
    SysInfo::setOmpThreadsOfThisThread(budget);
#ifdef _OPENMP
    if (!SysInfo::ompThreadCountIsGlobal()) omp_set_num_threads(budget);
#endif
    say("Threads: " + std::to_string(budget) + " from the " + stage + " (no run waiting)");
  }

  void RunAnalysis::finishRun_(const std::string& path, RunResult& result, const Log& say)
  {
    if (options_.ipf.enabled)
    {
      const IPF::PeptidoformEnumerator enumerator(options_.ipf.peptidoforms);
      IPF::Options ipf_options = options_.ipf;
      ipf_options.im_array_as_vssc = options_.im_array_as_vssc;
      result.ipf = IPF::inferRun(library_, result, enumerator, ipf_options,
                                 [&](Interfaces::IMSDataConsumer& consumer, const std::vector<int>& levels)
                                 { readSpectra(path, consumer, levels, cache_.get(), {}, options_.threads); }, say);
    }
    exportMaps_(path, result, say);
  }

  void RunAnalysis::exportMaps_(const std::string& path, const RunResult& result, const Log& say)
  {
    // Visualization is separate from scoring and runs only once, on the final result, while the cache is alive.
    if (options_.peakmaps_path.empty()) return;
    PeakMapExportOptions export_options;
    export_options.path = options_.peakmaps_path;
    export_options.q_value = options_.peakmaps_q;
    export_options.rt_padding_s = options_.peakmaps_rt_padding_s;
    export_options.include_decoys = options_.peakmaps_include_decoys;
    export_options.im_array_as_vssc = options_.im_array_as_vssc;
    export_options.run_id = options_.peakmaps_run_id;
    const auto start = std::chrono::steady_clock::now();
    // The peak-map export is an optional side output. A failure must not stop the analysis of this or later runs.
    try
    {
      exportPeakMaps(library_, result, export_options, [&](Interfaces::IMSDataConsumer& consumer, const std::vector<int>& levels)
      {
        readSpectra(path, consumer, levels, cache_.get(), {}, options_.threads);
      });
    }
    catch (const std::exception& e)
    {
      // exportPeakMaps removes its temporary file and replaces the target only after success. An existing map at the
      // target path stays as it was.
      say(std::string("Warning: peak map export failed (") + e.what() + "). No new peak maps for " + path + ".");
      return;
    }
    say("Peak maps: " + options_.peakmaps_path + " seconds=" + std::to_string(seconds(start)));
  }

  std::vector<double> RunAnalysis::claimRanks_(const RunResult& result, const Log& say) const
  {
    const auto& lib = library_;
    std::vector<std::uint32_t> best(lib.precursors.size(), UINT32_MAX);
    for (std::uint32_t i = 0; i < result.windows.size(); ++i)
    {
      const auto& w = result.windows[i];
      auto& b = best[w.precursor];
      if (b == UINT32_MAX || w.score > result.windows[b].score) b = i;
    }
    // Claim competition: per library precursor, the earlier pass's pooled paired TDC pair winners at
    // q <= CLAIM_Q (targets and decoys by the same rule) rank by their earlier-pass score; every other precursor gets NaN
    // (no claimant). The later pass adds the four cc_* features; without a later pass they are not added.
    constexpr double CLAIM_Q = 0.01;
    std::vector<double> claim_rank;
    {
      // Two values per precursor: [2 pi] the rank, [2 pi + 1] the earlier-pass apex (run seconds) of the claiming peak.
      claim_rank.assign(2 * lib.precursors.size(), std::numeric_limits<double>::quiet_NaN());
      std::size_t claim_t = 0, claim_d = 0;
      for (std::uint32_t pi = 0; pi < lib.precursors.size(); ++pi)
      {
        if (best[pi] == UINT32_MAX) continue;
        const auto& w = result.windows[best[pi]];
        if (!(w.q_value <= CLAIM_Q)) continue;
        claim_rank[2 * pi] = w.score;
        claim_rank[2 * pi + 1] = w.peak.rt_apex;
        (lib.precursors[pi].decoy ? claim_d : claim_t) += 1;
      }
      say("Claim competition: first-pass claimants target=" + std::to_string(claim_t) + " decoy=" + std::to_string(claim_d) +
          " at q <= " + std::to_string(CLAIM_Q));
    }
    return claim_rank;
  }

  bool RunAnalysis::crossRunPass(const std::string& path, RunResult& result, const CrossRunRT& cross)
  {
    const auto& lib = library_;
    const auto say = [&](const std::string& line)
    {
      result.log.push_back(line + memoryNote());
      if (log_) log_(result.log.back());
    };
    const auto t_run = std::chrono::steady_clock::now();
    struct CacheScope
    {
      RunAnalysis& analysis;
      const std::string& path;
      ~CacheScope() { analysis.closeCache_(path); }
    } cache_scope{*this, path};
    if (cross.targets == 0)
    {
      // The earlier result is kept: its final steps (deferred by the first pass) run on it now.
      if (!options_.peakmaps_path.empty() || options_.ipf.enabled)
      {
        openCache_(path, say);
        finishRun_(path, result, say);
      }
      return false;
    }
    openCache_(path, say);
    const CalibrationRT& cal = result.calibration;
    // A centre replaces the search RT (as a correction to the calibrated library RT) and gets its own window, at most the
    // window of the pass that gave result. The other precursors keep the RTs and window of that pass.
    std::vector<double> correction(lib.precursors.size(), 0.0), window(lib.precursors.size(), 0.0);
    std::size_t moved = 0, capped = 0;
    for (std::size_t i = 0; i < lib.precursors.size(); ++i)
    {
      const auto& p = lib.precursors[i];
      if (!result.rt_correction.empty()) correction[i] = result.rt_correction[i];
      if (i < cross.centre_s.size() && std::isfinite(cross.centre_s[i]) && p.has_library_rt && std::isfinite(p.library_rt))
      {
        correction[i] = cross.centre_s[i] - cal.map(p.library_rt);
        window[i] = std::min(static_cast<double>(cross.window_s[i]), result.rt_tolerance_s);
        if (window[i] < cross.window_s[i]) ++capped;
        ++moved;
      }
    }
    say("Cross-run RT: precursors=" + std::to_string(moved) + " capped=" + std::to_string(capped) +
        " other_window_s=" + std::to_string(result.rt_tolerance_s));
    // Transferred pairs: a target with a centre that was not confident before this pass, and its decoy. Only they take
    // the result of this pass; every other precursor keeps its earlier windows, so rescoring cannot swap borderline IDs.
    const TransferSelection selection = selectTransfers(lib, result.windows, cross);
    const auto& take = selection.take;
    if (selection.pairs == 0)
    {
      // No pair can take the result of this pass: it would only be discarded. The earlier result gets its deferred
      // final steps.
      say("Cross-run q: transferred pairs=0, the earlier result is kept");
      finishRun_(path, result, say);
      return false;
    }
    const std::vector<double> claim_rank = claimRanks_(result, say);
    // Population of the cross-run pass: the transferred pairs, the anchors (scorer seeds) and every pair confident in
    // the earlier pass.
    std::vector<char> population = take;
    {
      const auto add_pair = [&](std::uint32_t pi)
      {
        population[pi] = 1;
        const auto partner = lib.precursors[pi].decoy_partner;
        if (partner < population.size()) population[partner] = 1;
      };
      for (const auto& [id, rt] : result.anchors)
      {
        const auto it = lib.index.find(id);
        if (it != lib.index.end()) add_pair(it->second);
      }
      for (const auto& w : result.windows)
        if (w.q_value <= 0.01 && !lib.precursors[w.precursor].decoy) add_pair(w.precursor);
      say("Cross-run population: precursors=" +
          std::to_string(std::count(population.begin(), population.end(), char(1))) + " of " + std::to_string(population.size()));
    }
    std::vector<RunWindow> old_windows = std::move(result.windows);
    std::vector<float> old_features = std::move(result.features);
    std::vector<std::string> old_names = std::move(result.feature_names);
    result.windows.clear();
    result.features.clear();
    result.feature_names.clear();
    try
    {
      searchAndScore_(path, result, result.anchors, correction, result.rt_tolerance_s, say, t_run, &claim_rank, "cross_run", window,
                      population.empty() ? nullptr : &population);
    }
    catch (const RunDataError& e)
    {
      // The population of this pass can fail where the earlier one did not (for example a fold without a validation
      // seed). The run keeps its earlier result, which passed.
      result.windows = std::move(old_windows);
      result.features = std::move(old_features);
      result.feature_names = std::move(old_names);
      say(std::string("WARNING: Cross-run RT pass failed, the earlier result is kept: ") + e.what());
      finishRun_(path, result, say);
      return false;
    }
    const std::size_t passed = applyTransferQ(lib, result.windows, selection.transferred);
    mergeTransferred(result.windows, result.features, result.feature_names, old_windows, old_features, old_names, take,
                     &result.superseded);
    for (std::size_t i = 0; i < lib.precursors.size(); ++i)
      if (!take[i]) correction[i] = result.rt_correction.empty() ? 0.0 : result.rt_correction[i];
    std::size_t at1 = 0;
    for (const auto& w : result.windows) at1 += !lib.precursors[w.precursor].decoy && w.q_value <= 0.01;
    say("Cross-run q: transferred pairs=" + std::to_string(selection.pairs) + " targets at subset q <= 0.01: " + std::to_string(passed) +
        "; target windows at q <= 0.01 after the merge: " + std::to_string(at1));
    result.rt_correction = std::move(correction);
    result.transferred = selection.transferred;
    finishRun_(path, result, say);
    return true;
  }

  std::pair<std::vector<double>, double> RunAnalysis::refineRT_(const std::vector<std::size_t>& train, const std::vector<double>& y,
                                                                const std::vector<std::uint32_t>& folds, double tolerance_s,
                                                                const std::string& label, const Log& say)
  {
    auto& lib = library_;
    if (train.size() < options_.rt_refine_min_ids)
    {
      say(label + ": skipped (" + std::to_string(train.size()) + " training IDs)");
      return {};
    }
    const RTRefineModel model(lib.precursors.size(), [&lib](std::size_t i) -> const std::string& { return lib.precursors[i].sequence; });
    const std::size_t dim = model.dimension();
    std::vector<double> x;
    x.reserve(train.size() * dim);
    std::vector<std::size_t> dense_train;
    dense_train.reserve(train.size());
    // Keep training order unchanged so every floating-point accumulation is identical.
    for (const auto i : train)
    {
      const auto& p = lib.precursors[i];
      const auto f = model.features(p.sequence, p.charge, p.mz);
      x.insert(x.end(), f.begin(), f.end());
      dense_train.push_back(dense_train.size());
    }
    auto refine = fitRTRefine(x, dim, dense_train, y, folds);
    std::vector<double>().swap(x);
    // Predict the full library with only one feature row resident at a time.
    refine.correction.resize(lib.precursors.size());
    for (std::size_t i = 0; i < lib.precursors.size(); ++i)
    {
      const auto& p = lib.precursors[i];
      const auto f = model.features(p.sequence, p.charge, p.mz);
      refine.correction[i] = refine.fit.predict(f.data());
    }
    // Training targets get their cross-fitted prediction, so their own survey apex does not shift their RT. All
    // other precursors get the final model, which never saw them either (paired decoys of training targets excepted).
    for (std::size_t k = 0; k < train.size(); ++k) refine.correction[train[k]] = refine.out_of_fold[k];
    // The paired decoy of a training target gets the held-out model of that target's fold. The final model saw the
    // target's apex, so it would treat the two members of the pair differently.
    {
      constexpr std::size_t NONE = std::numeric_limits<std::size_t>::max();
      std::vector<std::size_t> trained_pair(lib.pairs, NONE);
      for (std::size_t k = 0; k < train.size(); ++k) trained_pair[lib.precursors[train[k]].pair] = k;
      for (std::size_t i = 0; i < lib.precursors.size(); ++i)
      {
        const auto& p = lib.precursors[i];
        if (!p.decoy || trained_pair[p.pair] == NONE) continue;
        const auto f = model.features(p.sequence, p.charge, p.mz);
        refine.correction[i] = refine.fold_fits.at(folds[trained_pair[p.pair]]).predict(f.data());
      }
    }
    const auto p95 = [](std::vector<double> v)
    {
      for (auto& e : v) e = std::abs(e);
      std::sort(v.begin(), v.end());
      // Linear interpolation between order statistics (numpy's default quantile).
      const double pos = 0.95 * static_cast<double>(v.size() - 1);
      const std::size_t lo = static_cast<std::size_t>(pos);
      const std::size_t hi = std::min(lo + 1, v.size() - 1);
      return v[lo] + (pos - static_cast<double>(lo)) * (v[hi] - v[lo]);
    };
    std::vector<double> residual(y.size());
    for (std::size_t r = 0; r < y.size(); ++r) residual[r] = y[r] - refine.out_of_fold[r];
    const double base = p95(y), refined = p95(residual);
    const double ratio = base > 0.0 ? std::clamp(refined / base, 0.3, 1.0) : 1.0;
    const double new_tol = tolerance_s * ratio;
    say(label + ": training IDs=" + std::to_string(train.size()) + ", alpha=" + std::to_string(refine.alpha) + ", p95 |residual| base=" +
        std::to_string(base) + " s refined=" + std::to_string(refined) + " s, rt_tolerance_s " + std::to_string(tolerance_s) + " -> " +
        std::to_string(new_tol));
    return {std::move(refine.correction), new_tol};
  }

  void RunAnalysis::searchAndScore_(const std::string& path, RunResult& result,
                                    const std::vector<std::pair<std::string, double>>& anchors, const std::vector<double>& rt_correction,
                                    double rt_tolerance_s, const Log& say, std::chrono::steady_clock::time_point t_run,
                                    const std::vector<double>* claim_rank, std::string_view pass, const std::vector<double>& rt_window,
                                    const std::vector<char>* population)
  {
    auto& lib = library_;
    const CalibrationRT& cal = result.calibration;
    rebalanceThreads_("pass " + std::string(pass), say);

    // 2. Search with the calibrated library (RTs shifted by the per-precursor correction when given).
    {
      struct IndexedPeak
      {
        std::uint32_t precursor;  // Library index. The peak itself keeps its search index.
        SearchPeak peak;
      };
      std::vector<IndexedPeak> candidates;
      std::vector<std::uint32_t> pair_support(lib.pairs, 0);
      const auto collect = [&](std::uint32_t pi, std::span<const SearchCandidate> peaks)
      {
        // A restricted population (cross-run pass) drops the other precursors before extraction and scoring.
        if (population != nullptr && !(*population)[pi]) return;
        auto& support = pair_support[lib.precursors[pi].pair];
        for (const auto& c : peaks)
        {
          support = std::max(support, c.transition_support);
          candidates.push_back({pi, c});
        }
      };
      // A restricted population (cross-run pass) is applied to the queries, so the search reads only these precursors.
      search_(path, cal, rt_correction, rt_tolerance_s, say, collect, pass, nullptr, false, rt_window, result.max_peaks, population);

      // 3. Population: keep every peak of a supported pair, including its original row number.
      const auto supported = [&](const IndexedPeak& c)
      {
        return pair_support[lib.precursors[c.precursor].pair] >= options_.population_min_support;
      };
      result.windows.reserve(static_cast<std::size_t>(std::count_if(candidates.begin(), candidates.end(), supported)));
      for (std::size_t row = 0; row < candidates.size(); ++row)
      {
        const auto& c = candidates[row];
        if (!supported(c)) continue;
        auto& w = result.windows.emplace_back();
        w.precursor = c.precursor;
        w.candidate = static_cast<std::uint32_t>(row);
        w.peak = c.peak;
      }
    }
    // Window pruning: with a run survey, keep the K best windows of each precursor under a pre-score that is fitted on
    // the survey claimants of this run (WindowPrune::fit). Without a valid fit, the run keeps all windows.
    if (claim_rank != nullptr && options_.max_peaks == 0 && !result.windows.empty())
    {
      std::vector<WindowPrune::Candidate> candidates;
      candidates.reserve(result.windows.size());
      for (const auto& w : result.windows) candidates.push_back({w.precursor, w.peak, lib.precursors[w.precursor].decoy});
      const auto fit = WindowPrune::fit(candidates, *claim_rank, rt_tolerance_s);
      const auto kept = WindowPrune::keep(candidates, WINDOW_PRUNE_K, fit, rt_tolerance_s);
      std::size_t precursor_count = 0;
      for (std::size_t i = 0; i < candidates.size(); ++i)
        if (i == 0 || candidates[i].precursor != candidates[i - 1].precursor) ++precursor_count;
      const std::size_t before = result.windows.size();
      if (kept.size() < before)
      {
        std::vector<RunWindow> reduced;
        reduced.reserve(kept.size());
        for (const auto i : kept) reduced.push_back(std::move(result.windows[i]));
        result.windows = std::move(reduced);
      }
      say("Window prune fit: " + std::string(fit.valid ? "fitted weights" : "too few rows, all windows kept") +
          " positives=" + std::to_string(fit.positives) + " negatives=" + std::to_string(fit.negatives));
      say("Window prune: k=" + std::to_string(WINDOW_PRUNE_K) + " windows_before=" + std::to_string(before) +
          " windows_after=" + std::to_string(result.windows.size()) + " precursors=" + std::to_string(precursor_count) +
          " train_pos=" + std::to_string(fit.positives) + " train_neg=" + std::to_string(fit.negatives));
    }
    auto& windows = result.windows;
    const std::size_t n = windows.size();
    if (n == 0)
    {
      // No candidate passed the population filter. The scorer needs folds, so return an empty result with the normal
      // feature columns (sibling columns included). The result tables are still written.
      result.feature_names = runFeatureNames();
      if (claim_rank != nullptr)
        for (const char* s : InterferenceResolver::claimFeatureNames()) result.feature_names.emplace_back(s);
      for (const char* nm : {"s_n", "s_co", "s_best", "s_best_d"}) result.feature_names.emplace_back(nm);
      result.features.clear();
      say("Scoring: pass=" + std::string(pass) + " no candidates passed the population filter; run total seconds=" +
          std::to_string(seconds(t_run)));
      return;
    }

    // 4. One pass: 6-fragment traces + b/y ions (TraceCollector) and the 12-fragment grid (FragmentGridCollector).
    const auto t_extract = std::chrono::steady_clock::now();
    std::vector<std::uint32_t> local_of(lib.precursors.size(), UINT32_MAX);
    std::vector<std::uint32_t> local_precursors;
    for (const auto& w : windows)
    {
      if (local_of[w.precursor] == UINT32_MAX)
      {
        local_of[w.precursor] = static_cast<std::uint32_t>(local_precursors.size());
        local_precursors.push_back(w.precursor);
      }
    }
    // Per window, only the 12-fragment central areas outlive its extraction group (fragment deficit and noise floor);
    // the grid profile is used by the interference features, computed inside the group.
    std::vector<FragmentGrid::Values> core_areas(n);
    std::vector<float> interference(n * InterferenceResolver::FEATURES, 0.0f);
    // Claim competition: per window its precursor's claimant rank from the survey or the earlier pass (NaN = not a claimant)
    // and peptide family. A precursor's own rank is also the bar a claimant must beat.
    const bool claims_on = claim_rank != nullptr;
    std::vector<float> claim_block(claims_on ? n * InterferenceResolver::FEATURES : 0, 0.0f);
    std::vector<double> window_rank, window_own;
    std::vector<std::uint64_t> window_family;
    if (claims_on)
    {
      window_rank.resize(n);
      window_family.resize(n);
      window_own.resize(n);
      std::size_t claim_windows = 0;
      for (std::size_t i = 0; i < n; ++i)
      {
        const auto pi = windows[i].precursor;
        const double rank = (*claim_rank)[2 * pi], apex = (*claim_rank)[2 * pi + 1];
        // A precursor's own rank bars weaker claimants on all its windows; only its window at the claiming apex
        // (within anchor_apex_s) claims. Non-claimants have own rank -inf, so any claimant outranks them.
        window_own[i] = std::isfinite(rank) ? rank : -std::numeric_limits<double>::infinity();
        window_rank[i] = std::isfinite(rank) && std::abs(windows[i].peak.rt_apex - apex) <= options_.anchor_apex_s
                           ? rank : std::numeric_limits<double>::quiet_NaN();
        claim_windows += std::isfinite(window_rank[i]);
        window_family[i] = lib.precursors[pi].family_seed;
      }
      say("Claim competition: claimant windows=" + std::to_string(claim_windows) + " of " + std::to_string(n));
    }
    // Validate in input order before dispatch. Build the three extraction views only in the group that uses them.
    const double factor = 1.0 + cal.ms2_offset_ppm * 1e-6;
    for (const auto pi : local_precursors)
    {
      const auto& p = lib.precursors[pi];
      if (!p.trace_safe) invalid("Invalid candidate identity or group", std::string(p.id));
      for (auto f = lib.fragment_offset[pi]; f < lib.fragment_offset[pi + 1]; ++f)
      {
        const auto& fragment = lib.fragments[f];
        const double mz = fragment.product_mz * factor;
        if (!std::isfinite(mz) || mz <= 0.0 || !std::isfinite(p.mz) || p.mz <= 0.0 ||
            !std::isfinite(fragment.library_intensity) || fragment.library_intensity < 0.0)
          invalid("Invalid or inconsistent library fragment", std::string(p.id));
      }
    }
    // Streaming tensors: a window's 6-fragment tensor is held only while its RT range is being read. The tensor-derived
    // features are computed when the window closes and the tensor is released, so tensor memory follows the windows
    // co-eluting at one time.
    PeakFeatureOptions feature_options;
    feature_options.rt_half_width = options_.grid_half_width_s;
    feature_options.core_half_width = options_.core_half_width_s;
    feature_options.im_half_width = TRACE_IM_HALF_WIDTH;
    std::vector<float> boundary(n * BOUNDARY_FEATURES, 0.0f);
    std::vector<float> evidence_block(n * EVIDENCE_FEATURES, 0.0f);
    std::vector<float> mf_block(n * MATCHED_FILTER_FEATURES, 0.0f);
    std::vector<std::array<std::uint16_t, 2>> byions(n);
    std::vector<std::array<float, FragmentGrid::EVIDENCE>> grid_evidence(n);
    const int threads = options_.threads;

    // Extraction groups: precursors contiguous in m/z with about equal window counts. Every per-window value depends only
    // on the spectra whose isolation windows contain the window's precursor m/z (traces, MS1 evidence, b/y ions and the
    // 12-fragment grid), so a group that receives all MS1 spectra and every MS2 spectrum with an isolation window
    // overlapping its m/z range computes exactly the values of a single pass, and several groups run concurrently.
    // Collector memory follows the groups in flight. Groups need the cache (one replay each); without it, one group.
    const bool partition = cache_ && cache_->complete();
    // Isolation windows of the run, as the 12-fragment grid keys them: every valid isolation window of a non-empty MS2
    // spectrum with a finite RT. With the cache they are known before extraction (from its index); otherwise the single
    // group's collector reports them.
    std::vector<std::pair<double, double>> isolation_keys;
    std::vector<std::int32_t> isolation_of(local_precursors.size(), -1);
    if (partition)
    {
      std::set<std::pair<double, double>> keys;
      const auto& isolation = cache_->precursors();
      for (const auto& e : cache_->index())
      {
        if (e.level != 2 || e.peaks == 0 || !std::isfinite(e.rt)) continue;
        for (std::size_t k = e.precursor_begin; k < std::size_t{e.precursor_begin} + e.precursor_count; ++k)
        {
          std::pair<double, double> key;
          if (FragmentGridCollector::isolationKey(isolation[k][0], isolation[k][1], isolation[k][2], key)) keys.insert(key);
        }
      }
      isolation_keys.assign(keys.begin(), keys.end());
      std::vector<double> mz(local_precursors.size());
      for (std::size_t l = 0; l < local_precursors.size(); ++l) mz[l] = lib.precursors[local_precursors[l]].mz;
      isolation_of = FragmentGridCollector::isolationIndices(isolation_keys, mz);
    }
    std::size_t group_count = partition ? (options_.extraction_groups == 0 ? 16 : options_.extraction_groups) : 1;
    group_count = std::clamp<std::size_t>(group_count, 1, std::max<std::size_t>(1, local_precursors.size()));
    std::vector<std::vector<std::uint32_t>> group_members;      // global window indices, ascending
    std::vector<std::pair<double, double>> group_mz;            // precursor m/z range of each group
    {
      std::vector<std::uint32_t> by_mz(local_precursors.size());
      std::iota(by_mz.begin(), by_mz.end(), 0u);
      std::sort(by_mz.begin(), by_mz.end(), [&](std::uint32_t x, std::uint32_t y)
      {
        const double mx = lib.precursors[local_precursors[x]].mz, my = lib.precursors[local_precursors[y]].mz;
        return mx != my ? mx < my : x < y;
      });
      std::vector<std::uint32_t> windows_of(local_precursors.size(), 0);
      for (const auto& w : windows) ++windows_of[local_of[w.precursor]];
      std::vector<std::uint32_t> group_of(local_precursors.size(), 0);
      std::size_t acc = 0, g = 0;
      // Groups hold whole isolation windows, so the interference features, which link windows of one isolation window
      // only, are computed inside the group. The isolation index is nondecreasing in m/z unless windows nest, so a cut
      // also needs every isolation window seen so far to end before it (last_at: last m/z rank of each index).
      std::vector<std::size_t> last_at;
      for (std::size_t r = 0; r < by_mz.size(); ++r)
      {
        const std::int32_t iso = isolation_of[by_mz[r]];
        if (iso < 0) continue;
        if (last_at.size() <= static_cast<std::size_t>(iso)) last_at.resize(static_cast<std::size_t>(iso) + 1, 0);
        last_at[static_cast<std::size_t>(iso)] = r;
      }
      std::int32_t last_isolation = -1;
      std::size_t reach = 0;  // largest last_at of the isolation indices before the current rank
      bool any_isolation = false;
      for (std::size_t r = 0; r < by_mz.size(); ++r)
      {
        const std::uint32_t l = by_mz[r];
        const std::int32_t iso = isolation_of[l];
        const bool may_cut = iso >= 0 && iso != last_isolation && (!any_isolation || reach < r);
        if (may_cut && g + 1 < group_count && acc * group_count >= (g + 1) * n) ++g;
        if (iso >= 0)
        {
          last_isolation = iso;
          reach = std::max(reach, last_at[static_cast<std::size_t>(iso)]);
          any_isolation = true;
        }
        group_of[l] = static_cast<std::uint32_t>(g);
        acc += windows_of[l];
      }
      group_count = local_precursors.empty() ? 1 : g + 1;
      group_members.assign(group_count, {});
      group_mz.assign(group_count, {std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()});
      for (std::uint32_t i = 0; i < n; ++i)
      {
        const auto l = local_of[windows[i].precursor];
        group_members[group_of[l]].push_back(i);
        auto& r = group_mz[group_of[l]];
        r.first = std::min(r.first, lib.precursors[local_precursors[l]].mz);
        r.second = std::max(r.second, lib.precursors[local_precursors[l]].mz);
      }
    }
    std::size_t parallel = 1;
    if (partition)
    {
      // The automatic group count comes from the admitted thread share. More threads after rebalanceThreads_ go to the
      // groups, not to more groups: each group holds its own collectors, and the run pool measured the admitted share.
      const int admitted = admitted_threads_ > 0 ? admitted_threads_ : threads;
      parallel = options_.extraction_parallel == 0 ? static_cast<std::size_t>(std::max(1, admitted / 2)) : options_.extraction_parallel;
      parallel = std::clamp<std::size_t>(parallel, 1, group_count);
    }
    const int group_threads = std::max(1, threads / static_cast<int>(parallel));
    const std::size_t group_tensor_bytes = (options_.trace_tensor_gb << 30) / parallel;

    struct GroupStats
    {
      std::size_t peak_open = 0, peak_held = 0, spectra = 0, peaks = 0;
      double consume_s = 0.0, interference_s = 0.0;
      InterferenceResolver::Statistics interference;
      std::string io;
      std::vector<std::pair<double, double>> isolation;  ///< Isolation windows seen (single group only).
    };
    std::vector<GroupStats> group_stats(group_count);
    std::mutex byion_setup;
    const auto extract_group = [&](std::size_t gi, GroupStats& st)
    {
      const auto& members = group_members[gi];
      // Group-local precursors, first seen in window order.
      std::vector<std::uint32_t> group_local(local_precursors.size(), UINT32_MAX), group_precursors;
      for (const auto i : members)
      {
        const auto l = local_of[windows[i].precursor];
        if (group_local[l] == UINT32_MAX)
        {
          group_local[l] = static_cast<std::uint32_t>(group_precursors.size());
          group_precursors.push_back(l);
        }
      }
      std::vector<FragmentGridCollector::Precursor> gp(group_precursors.size());
      std::vector<TracePrecursor> tp(group_precursors.size());
      std::vector<InterferenceResolver::Precursor> rp(group_precursors.size());
      for (std::size_t k = 0; k < group_precursors.size(); ++k)
      {
        const auto l = group_precursors[k];
        const auto pi = local_precursors[l];
        const auto& p = lib.precursors[pi];
        auto& g = gp[k];
        g.mz = p.mz;
        g.library = p.scoring_library;
        g.search = p.scoring_in_search;
        for (std::size_t s = 0; s < K12; ++s)
          g.extraction_mz[s] = p.scoring_mz[s] > 0.0 ? p.scoring_mz[s] * factor : 0.0;

        auto& t = tp[k];
        t.precursor_mz = p.mz;
        t.charge = p.charge;
        t.is_decoy = p.decoy;
        topFragments(lib, pi, factor, t.fragment_mz, t.library_intensity);
        // Traces keep the library mobility without calibration. The grid and interference then pool all points.
        t.precursor_im = p.library_im;
        if (cal.has_im && std::isfinite(p.library_im) && p.library_im > 0.0)
        {
          g.im = cal.im_intercept + cal.im_slope * p.library_im;
          t.precursor_im = g.im;
        }
        rp[k].im = g.im;
        rp[k].isolation = isolation_of[l];
        rp[k].fragment_mz = p.scoring_mz;
        rp[k].library = p.scoring_library;
      }
      std::vector<InterferenceResolver::Window> gw(members.size());
      std::vector<double> apex(members.size());
      std::vector<std::uint32_t> precursor_of(members.size());
      for (std::size_t j = 0; j < members.size(); ++j)
      {
        const auto& src = windows[members[j]].peak;
        gw[j].precursor = group_local[local_of[windows[members[j]].precursor]];
        gw[j].rt_start = src.rt_start;
        gw[j].rt_apex = src.rt_apex;
        gw[j].rt_end = src.rt_end;
        apex[j] = src.rt_apex;
        precursor_of[j] = gw[j].precursor;
      }
      std::vector<std::uint32_t>().swap(group_local);
      FragmentGridCollector grids(gp, gw, options_.grid_half_width_s, options_.grid_extraction_ppm);
      // With a mobility calibration the 12-fragment grid (and with it the interference inputs) is extracted within the
      // calibrated 1/K0 tolerance of each precursor, as the search is; without one it pools all points.
      if (cal.has_im && cal.im_tolerance > 0.0) grids.enableIonMobility(cal.im_tolerance, options_.im_array_as_vssc);
      grids.setThreads(group_threads);
      TraceCollector::CloseCallback on_close = [&, group_threads](const std::vector<std::uint32_t>& closed, const TraceCollector& tc)
      {
#pragma omp parallel num_threads(group_threads)
        {
          std::array<float, TraceCollector::SAMPLE_SIZE> view;
#pragma omp for schedule(dynamic, 256)
          for (std::ptrdiff_t c = 0; c < static_cast<std::ptrdiff_t>(closed.size()); ++c)
          {
            const std::size_t j = closed[static_cast<std::size_t>(c)];
            const std::size_t i = members[j];
            const float* tensor = tc.windowTensor(j, view);
            const auto b = boundaryFeatures(tensor, tc.libraryIntensities(j), tc.fragmentMZ(j), tc.evidence(j), feature_options);
            for (std::size_t k = 0; k < BOUNDARY_FEATURES; ++k) boundary[i * BOUNDARY_FEATURES + k] = static_cast<float>(b[k]);
            const auto x = evidenceFeatures(tensor, tc.libraryIntensities(j), tc.fragmentMZ(j), tc.evidence(j), feature_options);
            for (std::size_t k = 0; k < EVIDENCE_FEATURES; ++k) evidence_block[i * EVIDENCE_FEATURES + k] = static_cast<float>(x[k]);
            const auto m = matchedFilterFeatures(tensor, tc.libraryIntensities(j), tc.fragmentMZ(j), tc.evidence(j), feature_options);
            for (std::size_t k = 0; k < MATCHED_FILTER_FEATURES; ++k) mf_block[i * MATCHED_FILTER_FEATURES + k] = static_cast<float>(m[k]);
          }
        }
      };
      TraceCollector traces(apex, precursor_of, tp, 0.02, options_.grid_half_width_s, TRACE_IM_HALF_WIDTH, members.size(),
                            group_tensor_bytes, on_close);
      std::vector<double>().swap(apex);
      std::vector<std::uint32_t>().swap(precursor_of);
      std::vector<TracePrecursor>().swap(tp);
      traces.setIonMobilityArrayAsVSSC(options_.im_array_as_vssc);
      traces.setFragmentTolerancePpm(options_.trace_tolerance_ppm);
      traces.setThreads(group_threads);
      traces.enableEvidence(cal.ms1Tolerance(), options_.core_half_width_s, cal.ms1Offset());
      {
        // Sequence parsing reaches the shared residue and modification databases; set up one group at a time.
        std::lock_guard<std::mutex> lock(byion_setup);
        traces.enableByIonCounts([&](std::size_t j) -> const std::string& { return lib.precursors[windows[members[j]].precursor].sequence; },
                                 [&](std::size_t j) -> std::uint64_t { return windows[members[j]].precursor; },
                                 options_.byion_ppm);
      }
      {
        TeeConsumer both(grids, traces);
        if (partition)
        {
          // MS1 always; MS2 when one of its isolation windows (as the trace and grid collectors test them) overlaps
          // the group's precursor m/z range.
          const double lo = group_mz[gi].first, hi = group_mz[gi].second;
          const auto& isolation = cache_->precursors();
          TimedConsumer timed(both);
          cache_->replay(timed, {1, 2}, 64, [&](const SpectrumCache::Entry& e)
          {
            if (e.level != 2) return true;
            for (std::size_t k = e.precursor_begin; k < std::size_t{e.precursor_begin} + e.precursor_count; ++k)
            {
              const auto& v = isolation[k];
              if (!(v[1] >= 0.0 && v[2] >= 0.0 && v[1] + v[2] > 0.0)) continue;
              if (v[0] - v[1] <= hi && v[0] + v[2] >= lo) return true;
            }
            return false;
          });
          st.consume_s = timed.consume_s;
          st.spectra = timed.spectra;
          st.peaks = timed.peaks;
        }
        else
        {
          st.io = readSpectra(path, both, {1, 2}, cache_.get(), {}, options_.threads);
        }
      }
      traces.finish();
      grids.finish();
      for (std::size_t j = 0; j < members.size(); ++j)
      {
        const std::size_t i = members[j];
        core_areas[i] = gw[j].core_area;
        grid_evidence[i] = grids.evidence()[j];
        byions[i] = traces.byIonCounts(j);
      }
      st.peak_open = grids.peakOpenGrids();
      st.peak_held = traces.peakHeldTensors();
      if (!partition)
      {
        // Single group: it saw every spectrum, so its collector knows the run's isolation windows.
        st.isolation = grids.isolationKeys();
        const auto isolation = grids.isolationIndices();
        for (std::size_t k = 0; k < rp.size(); ++k) rp[k].isolation = isolation[k];
      }
      // Interference within the group: every window's partners share its isolation window, which lies in this group.
      // Window and precursor order are those of the run restricted to the group, so the features are unchanged. With claim
      // competition both feature sets come from one partner search.
      const auto t_i = std::chrono::steady_clock::now();
      const double rt_bin_seconds = 2.0 * options_.grid_half_width_s / InterferenceResolver::BINS;
      const double im_link_width = cal.has_im ? 2.0 * cal.im_tolerance : 0.0;
      std::vector<float> group_interference, group_claims;
      if (claims_on)
      {
        std::vector<double> gr(members.size()), go(members.size());
        std::vector<std::uint64_t> gf(members.size());
        for (std::size_t j = 0; j < members.size(); ++j)
        {
          gr[j] = window_rank[members[j]];
          go[j] = window_own[members[j]];
          gf[j] = window_family[members[j]];
        }
        const InterferenceResolver::ClaimFilter cf{&gr, &go, &gf};
        group_interference = InterferenceResolver::computeWithClaims(rp, gw, cal.ms2_tolerance_ppm, rt_bin_seconds, group_threads, &st.interference,
                                                                     im_link_width, cf, group_claims);
        for (std::size_t j = 0; j < members.size(); ++j)
          for (std::size_t k = 0; k < InterferenceResolver::FEATURES; ++k)
            claim_block[members[j] * InterferenceResolver::FEATURES + k] = group_claims[j * InterferenceResolver::FEATURES + k];
      }
      else
      {
        group_interference = InterferenceResolver::compute(rp, gw, cal.ms2_tolerance_ppm, rt_bin_seconds, group_threads, &st.interference,
                                                           im_link_width);
      }
      for (std::size_t j = 0; j < members.size(); ++j)
        for (std::size_t k = 0; k < InterferenceResolver::FEATURES; ++k)
          interference[members[j] * InterferenceResolver::FEATURES + k] = group_interference[j * InterferenceResolver::FEATURES + k];
      st.interference_s = seconds(t_i);
    };
    {
      std::vector<std::exception_ptr> errors(group_count);
      std::atomic<std::size_t> next{0};
      std::atomic<bool> failed{false};
      const auto worker = [&]()
      {
        for (std::size_t g; !failed && (g = next++) < group_count;)
        {
          try
          {
            extract_group(g, group_stats[g]);
          }
          catch (...)
          {
            errors[g] = std::current_exception();
            failed = true;
          }
        }
      };
      if (parallel == 1)
      {
        worker();
      }
      else
      {
        // If a later worker fails to start, the started workers stop at their next group (failed) and are joined
        // before the state they reference goes away. The startup error then propagates. std::thread, not std::jthread:
        // Apple libc++ does not provide std::jthread.
        std::vector<std::thread> pool;
        try
        {
          for (std::size_t t = 0; t < parallel; ++t) pool.emplace_back(worker);
        }
        catch (...)
        {
          failed = true;
          for (auto& t : pool) t.join();
          throw;
        }
        for (auto& t : pool) t.join();
      }
      for (const auto& e : errors)
        if (e) std::rethrow_exception(e);
    }
    if (!partition) isolation_keys = std::move(group_stats[0].isolation);
    std::string extract_io;
    std::size_t peak_open = 0, peak_held = 0;
    for (const auto& st : group_stats)
    {
      peak_open = std::max(peak_open, st.peak_open);
      peak_held = std::max(peak_held, st.peak_held);
    }
    if (partition)
    {
      double consume_s = 0.0;
      std::size_t spectra = 0, peaks = 0;
      for (const auto& st : group_stats)
      {
        consume_s += st.consume_s;
        spectra += st.spectra;
        peaks += st.peaks;
      }
      extract_io = " groups=" + std::to_string(group_count) + " parallel=" + std::to_string(parallel) + " group_threads=" +
                   std::to_string(group_threads) + " consume_s_sum=" + std::to_string(consume_s) + " spectra_sum=" + std::to_string(spectra) +
                   " peaks_sum=" + std::to_string(peaks) + " source=cache";
    }
    else
    {
      extract_io = group_stats[0].io;
    }
    say("Extraction: windows=" + std::to_string(n) + " precursors=" + std::to_string(local_precursors.size()) +
        " isolation_windows=" + std::to_string(isolation_keys.size()) + " peak_open_grids=" + std::to_string(peak_open) +
        " peak_held_tensors=" + std::to_string(peak_held) + " (max per group)" +
        " seconds=" + std::to_string(seconds(t_extract)) + extract_io);

    // 5. Features.
    const auto t_features = std::chrono::steady_clock::now();
    auto names = runFeatureNames();
    if (claims_on)
      for (const char* s : InterferenceResolver::claimFeatureNames()) names.emplace_back(s);
    const std::size_t d = names.size();
    result.feature_names = names;
    // Capacity for the sibling columns added after the first scorer pass, so widening never reallocates (untouched
    // capacity is not resident).
    result.features.reserve(n * (d + SIBLING_FEATURES));
    result.features.assign(n * d, 0.0f);
    double noise = 1.0;
    {
      // Median of the nonzero central areas of library fragments over all windows (FragmentGrid::noiseLevel()).
      std::vector<double> v;
      for (std::size_t i = 0; i < n; ++i)
      {
        const auto& lib12 = lib.precursors[windows[i].precursor].scoring_library;
        for (std::size_t f = 0; f < K12; ++f)
          if (core_areas[i][f] > 0.0 && lib12[f] > 0.0) v.push_back(core_areas[i][f]);
      }
      noise = FragmentGrid::noiseLevel(v);
    }
    double interference_s = 0.0;
    InterferenceResolver::Statistics interference_stats;
    for (const auto& st : group_stats)
    {
      interference_s += st.interference_s;
      interference_stats.entries_scanned += st.interference.entries_scanned;
      interference_stats.entries_accepted += st.interference.entries_accepted;
      interference_stats.links += st.interference.links;
      interference_stats.windows_with_claimant += st.interference.windows_with_claimant;
    }
#pragma omp parallel num_threads(options_.threads)
    {
#pragma omp for schedule(dynamic, 1024)
      for (std::ptrdiff_t ii = 0; ii < static_cast<std::ptrdiff_t>(n); ++ii)
      {
        const std::size_t i = static_cast<std::size_t>(ii);
        const auto& w = windows[i];
        float* f = result.features.data() + i * d;
        std::size_t o = 0;
        SearchPeakFeatures peak;
        peak.transition_support = w.peak.transition_support;
        peak.matched_scans = w.peak.matched_scans;
        peak.peak_width_seconds = w.peak.rt_end - w.peak.rt_start;
        peak.abs_rt_error_seconds = lib.precursors[w.precursor].has_library_rt ? std::abs(w.peak.apex_rt_error_seconds) : 0.0;
        peak.peak_rank = w.peak.peak_rank;
        peak.peaks_in_window = w.peak.peaks_in_window;
        for (double v : searchFeatures(peak)) f[o++] = static_cast<float>(v);
        for (std::size_t k = 0; k < BOUNDARY_FEATURES; ++k) f[o++] = boundary[i * BOUNDARY_FEATURES + k];
        for (const auto v : byions[i]) f[o++] = static_cast<float>(static_cast<double>(v));
        for (float v : grid_evidence[i]) f[o++] = v;
        const auto& p = lib.precursors[w.precursor];
        for (float v : FragmentGrid::deficit(core_areas[i], p.scoring_library, p.scoring_in_search, noise)) f[o++] = v;
        for (std::size_t k = 0; k < InterferenceResolver::FEATURES; ++k) f[o++] = interference[i * InterferenceResolver::FEATURES + k];
        for (std::size_t k = 0; k < EVIDENCE_FEATURES; ++k) f[o++] = evidence_block[i * EVIDENCE_FEATURES + k];
        for (std::size_t k = 0; k < MATCHED_FILTER_FEATURES; ++k) f[o++] = mf_block[i * MATCHED_FILTER_FEATURES + k];
        if (claims_on)
          for (std::size_t k = 0; k < InterferenceResolver::FEATURES; ++k) f[o++] = claim_block[i * InterferenceResolver::FEATURES + k];
      }
    }
    say("Features: " + std::to_string(d) + " per window, noise=" + std::to_string(noise) + " seconds=" + std::to_string(seconds(t_features)) +
        " interference_seconds_sum=" + std::to_string(interference_s) + " interference_entries_scanned=" +
        std::to_string(interference_stats.entries_scanned) + " interference_partner_windows=" + std::to_string(interference_stats.entries_accepted) +
        " interference_links=" + std::to_string(interference_stats.links) + " windows_with_claimant=" +
        std::to_string(interference_stats.windows_with_claimant));
    // Everything below reads only result.features, windows and the library. Release the extraction state now (about
    // 240 bytes per window) instead of holding it through scoring.
    std::vector<std::array<std::uint16_t, 2>>().swap(byions);
    std::vector<std::array<float, FragmentGrid::EVIDENCE>>().swap(grid_evidence);
    std::vector<FragmentGrid::Values>().swap(core_areas);
    std::vector<float>().swap(interference);
    std::vector<float>().swap(claim_block);
    std::vector<std::vector<std::uint32_t>>().swap(group_members);
    std::vector<std::uint32_t>().swap(local_of);
    std::vector<std::uint32_t>().swap(local_precursors);
    std::vector<std::int32_t>().swap(isolation_of);
    std::vector<double>().swap(window_rank);
    std::vector<double>().swap(window_own);
    std::vector<std::uint64_t>().swap(window_family);
    std::vector<float>().swap(boundary);
    std::vector<float>().swap(evidence_block);
    std::vector<float>().swap(mf_block);

    // 6. Scorer.
    rebalanceThreads_("scoring of pass " + std::string(pass), say);
    const auto t_score = std::chrono::steady_clock::now();
    CrossFitScorer::Input input;
    input.dimension = d;
    // The scorer input owns the feature table during scoring; result.features is restored when scoring ends.
    input.features = std::move(result.features);
    std::vector<std::uint32_t> dense_precursor(lib.precursors.size(), UINT32_MAX), dense_pair(lib.pairs, UINT32_MAX);
    std::uint32_t np = 0, npair = 0;
    for (const auto& w : windows)
    {
      const auto& p = lib.precursors[w.precursor];
      if (dense_precursor[w.precursor] == UINT32_MAX) dense_precursor[w.precursor] = np++;
      if (dense_pair[p.pair] == UINT32_MAX) dense_pair[p.pair] = npair++;
      input.precursor.push_back(dense_precursor[w.precursor]);
      input.pair.push_back(dense_pair[p.pair]);
      input.decoy.push_back(p.decoy);
      input.fold.push_back(p.fold);
      input.pair_hash.push_back(p.pair_seed);
      input.unpaired.push_back(p.unpaired);
    }
    // Seeds: the window nearest each used anchor (|apex - anchor run RT| <= anchor_apex_s) is positive; the decoy partner's
    // best search window (most supporting fragments, then most scans, then lowest row) and a sample of other decoy windows
    // are negative.
    std::unordered_map<std::uint32_t, double> anchor_rt;
    for (const auto& [id, rt] : anchors)
    {
      const auto it = lib.index.find(id);
      if (it != lib.index.end()) anchor_rt.emplace(it->second, rt);
    }
    std::vector<std::uint32_t> best_of(lib.precursors.size(), UINT32_MAX), anchor_window(lib.precursors.size(), UINT32_MAX);
    for (std::uint32_t i = 0; i < n; ++i)
    {
      const auto& w = windows[i];
      auto& b = best_of[w.precursor];
      if (b == UINT32_MAX || w.peak.transition_support > windows[b].peak.transition_support ||
          (w.peak.transition_support == windows[b].peak.transition_support && w.peak.matched_scans > windows[b].peak.matched_scans))
      {
        b = i;
      }
      const auto a = anchor_rt.find(w.precursor);
      if (a == anchor_rt.end()) continue;
      const double dt = std::abs(w.peak.rt_apex - a->second);
      auto& aw = anchor_window[w.precursor];
      if (dt <= options_.anchor_apex_s && (aw == UINT32_MAX || dt < std::abs(windows[aw].peak.rt_apex - a->second))) aw = i;
    }
    std::unordered_set<std::uint32_t> negative_rows;
    std::size_t positives = 0;
    for (std::uint32_t pi = 0; pi < lib.precursors.size(); ++pi)
    {
      if (anchor_window[pi] == UINT32_MAX) continue;
      const auto& p = lib.precursors[pi];
      input.seeds.push_back({anchor_window[pi], true, p.family_seed});
      ++positives;
      const auto partner = p.decoy_partner;
      if (partner != UINT32_MAX && best_of[partner] != UINT32_MAX && negative_rows.insert(best_of[partner]).second)
      {
        input.seeds.push_back({best_of[partner], false, lib.precursors[partner].family_seed});
      }
    }
    {
      std::vector<std::uint32_t> decoys;
      for (std::uint32_t i = 0; i < n; ++i)
        if (lib.precursors[windows[i].precursor].decoy && !negative_rows.contains(i)) decoys.push_back(i);
      // Deterministic sample (splitmix64 partial shuffle).
      std::uint64_t state = options_.seed + 13;
      const auto next = [&state]()
      {
        std::uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
      };
      const std::size_t take = std::min(options_.decoy_seeds, decoys.size());
      for (std::size_t k = 0; k < take; ++k)
      {
        std::swap(decoys[k], decoys[k + next() % (decoys.size() - k)]);
        const auto& p = lib.precursors[windows[decoys[k]].precursor];
        input.seeds.push_back({decoys[k], false, p.family_seed});
      }
    }
    say("Seeds: positives=" + std::to_string(positives) + " negatives=" + std::to_string(input.seeds.size() - positives));
    // The scorer needs a second fold. A small population (for example of the narrow cross-run windows) can lack one: this
    // is a property of the run's data, not an invalid call, so the run fails (or keeps its earlier result) alone.
    if (std::none_of(input.fold.begin(), input.fold.end(), [](std::uint8_t f) { return f > 0; }))
      throw RunDataError("Scoring: the population of pass " + std::string(pass) + " has candidates in fewer than 2 scoring folds.");
    CrossFitScorer::Options so;
    so.seed = options_.seed;
    so.threads = options_.threads;
    auto scored = CrossFitScorer::run(input, so, [&](const std::string& l) { say("Scorer " + l); });
    {
      // Charge-state sibling rescoring: siblings share the family fold, so first-pass scores are out-of-fold for each other.
      std::vector<std::uint32_t> group(n), prec(n);
      std::vector<double> rt(n);
      for (std::size_t i = 0; i < n; ++i)
      {
        prec[i] = windows[i].precursor;
        group[i] = lib.precursors[prec[i]].sibling_group;
        rt[i] = windows[i].peak.rt_apex;
      }
      const auto sib = siblingFeatures(group, prec, rt, scored.score, lib.sibling_group_sizes, CrossFitScorer::NOT_KEPT);
      std::vector<std::uint32_t>().swap(group);
      std::vector<double>().swap(rt);
      constexpr std::size_t S = SIBLING_FEATURES;
      const std::size_t d2 = d + S;
      // Widen in place, last row first: row i moves from i * d to i * d2 >= i * d, so no unread value is overwritten.
      auto& f = input.features;
      f.resize(n * d2);
      std::size_t co_t = 0, co_d = 0;
      for (std::size_t i = n; i-- > 0;)
      {
        if (i != 0) std::copy_backward(f.data() + i * d, f.data() + i * d + d, f.data() + i * d2 + d);
        std::copy_n(sib.data() + i * S, S, f.data() + i * d2 + d);
        if (sib[i * S + 1] > 0.0f) (lib.precursors[prec[i]].decoy ? co_d : co_t) += 1;
      }
      for (const char* nm : {"s_n", "s_co", "s_best", "s_best_d"}) result.feature_names.emplace_back(nm);
      input.dimension = d2;
      // The rescoring starts from the first run: its seed positives are the first run's target winners at the GBM
      // positive q (out-of-fold scores, as the GBM positives), not the anchors. On a weak run (few anchors) a model that
      // starts again from the anchors can stay in a low state with the sibling features.
      std::erase_if(input.seeds, [](const CrossFitScorer::Seed& s) { return s.positive; });
      std::vector<float> best_decoy(lib.pairs, CrossFitScorer::NOT_KEPT);
      for (std::uint32_t i = 0; i < n; ++i)
      {
        const auto& p = lib.precursors[prec[i]];
        if (p.decoy) best_decoy[p.pair] = std::max(best_decoy[p.pair], scored.score[i]);
      }
      for (std::uint32_t i = 0; i < n; ++i)
        if (!lib.precursors[prec[i]].decoy && !lib.precursors[prec[i]].unpaired && scored.score[i] > best_decoy[lib.precursors[prec[i]].pair] &&
            scored.q_value[i] <= options_.gbm_positive_q)
          input.seeds.push_back({i, true, lib.precursors[prec[i]].family_seed});
      auto previous = std::move(scored);
      bool rescored = false;
      try
      {
        scored = CrossFitScorer::run(input, so, [&](const std::string& l) { say("Scorer " + l); });
        rescored = true;
      }
      catch (const RunDataError& error)
      {
        scored = std::move(previous);
        say(std::string("Sibling rescoring skipped: ") + error.what());
      }
      say("Sibling features: windows with a co-eluting sibling target=" + std::to_string(co_t) + " decoy=" + std::to_string(co_d) +
          (rescored ? "; rescored" : "; first scores kept"));
    }
    {
      // Hard-negative GBM rescoring on the hardest 2 % of decoy precursors.
      for (std::size_t i = 0; i < n; ++i)
      {
        windows[i].network_score = scored.score[i];
        windows[i].network_q_value = scored.q_value[i];
      }
      auto gbm = gbmRescore(input, scored.score, 0.02, options_.seed, options_.threads, say, options_.gbm_rounds, options_.gbm_positive_q);
      scored.score = std::move(gbm.score);
      scored.q_value = std::move(gbm.q_value);
    }
    result.features = std::move(input.features);
    for (std::size_t i = 0; i < n; ++i)
    {
      windows[i].score = scored.score[i];
      windows[i].q_value = scored.q_value[i];
    }
    std::size_t at1 = 0;
    for (std::size_t i = 0; i < n; ++i) at1 += !lib.precursors[windows[i].precursor].decoy && windows[i].q_value <= 0.01;
    say("Scoring: pass=" + std::string(pass) + " target precursors at q <= 0.01: " + std::to_string(at1) + " seconds=" +
        std::to_string(seconds(t_score)) +
        "; run total seconds=" + std::to_string(seconds(t_run)));
  }
}
