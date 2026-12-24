// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause

#include <OpenMS/config.h>

#ifdef WITH_OPENTIMS

#include <OpenMS/FORMAT/BrukerTimsFile.h>
#include <OpenMS/FORMAT/BrukerTimsFrameIO.h>
#include <OpenMS/FORMAT/DATAACCESS/SwathFileConsumer.h>
#include <OpenMS/FORMAT/FileTypes.h>
#include <OpenMS/FORMAT/HANDLERS/PASEFHillCentroider.h>
#include <OpenMS/FORMAT/ZipArchiveFile.h>
#include <OpenMS/FORMAT/ZstdCompression.h>
#include <OpenMS/IONMOBILITY/IMDataConverter.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/METADATA/Precursor.h>
#include <OpenMS/METADATA/ScanWindow.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/DateTime.h>
#include <OpenMS/FORMAT/ControlledVocabulary.h>
#include <OpenMS/METADATA/Instrument.h>
#include <OpenMS/METADATA/SourceFile.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <OpenMS/SYSTEM/TempFiles.h>

// Default visibility for bruker_api_mutex() (OpenMS compiles with hidden visibility), so that OpenMS and a shared opentims
// lock one mutex and not one copy each. The Windows builds link opentims statically. This must be the first inclusion
// of bruker_api.h: the opentims headers below include it as well.
#ifdef __GNUC__
#pragma GCC visibility push(default)
#endif
#include <opentims++/bruker_api.h>
#ifdef __GNUC__
#pragma GCC visibility pop
#endif
#include <opentims++/opentims.h>
#include <opentims++/tof2mz_converter.h>
#include <opentims++/scan2inv_ion_mobility_converter.h>
#include <OpenMS/FORMAT/MzCalibrationTof2MzConverter.h>
#include <OpenMS/FORMAT/RationalScan2ImConverter.h>
#include <SQLiteCpp/SQLiteCpp.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include <atomic>
#include <exception>
#include <memory>
#include <mutex>
#include <new>
#include <algorithm>
#include <array>
#include <filesystem>
#include <fstream>
#include <numeric>
#include <vector>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <map>
#include <set>
#include <unordered_map>
#include <optional>
#include <stdexcept>

// Open-addressing flat hash map (Boost 1.81+). Used in FrameAggregator's
// hot path because it eliminates per-node allocations and pointer chasing,
// giving 2-3x faster lookup/insert vs std::unordered_map for small values.
#include <boost/unordered/unordered_flat_map.hpp>

namespace OpenMS
{

  // --------------------------------------------------------------------------
  // TOF-domain spectrum processing (ported from timsrust)
  //
  // Pipeline: raw peaks → sum per TOF bin → smooth → centroid
  // All processing in sparse TOF-index space (integers), before m/z conversion.
  // --------------------------------------------------------------------------

  /// Sparse symmetric neighbor intensity sharing.
  /// For each pair within `window` TOF units, add each other's original intensity.
  /// Reads from original intensities, writes to output (no cascading).
  static void smoothTofSpectrum(const std::vector<uint32_t>& tofs,
                                std::vector<uint64_t>& intensities,
                                uint32_t window)
  {
    if (window == 0 || tofs.size() <= 1) return;
    std::vector<uint64_t> smoothed(intensities); // copy original
    for (size_t i = 0; i < tofs.size(); ++i)
    {
      for (size_t j = i + 1; j < tofs.size(); ++j)
      {
        if (tofs[j] - tofs[i] <= window)
        {
          smoothed[i] += intensities[j];
          smoothed[j] += intensities[i];
        }
        else
        {
          break; // sorted, no more neighbors
        }
      }
    }
    intensities = std::move(smoothed);
  }

  /// Sparse local maximum apex picking.
  /// For each pair within `window` TOF units, suppress the lower-intensity one.
  /// Returns a boolean mask (true = keep).
  static std::vector<bool> findSparseLocalMaxima(const std::vector<uint32_t>& tofs,
                                                  const std::vector<uint64_t>& intensities,
                                                  uint32_t window)
  {
    std::vector<bool> keep(tofs.size(), true);
    if (window == 0) return keep;
    for (size_t i = 0; i < tofs.size(); ++i)
    {
      for (size_t j = i + 1; j < tofs.size(); ++j)
      {
        if (tofs[j] - tofs[i] <= window)
        {
          if (intensities[i] < intensities[j])
            keep[i] = false;
          else
            keep[j] = false;
        }
        else
        {
          break;
        }
      }
    }
    return keep;
  }

  // --------------------------------------------------------------------------

  // IM-aware peak for centroiding. Adapted from Sage's ImsPeak.
  struct ImsPeak
  {
    float mz;
    float intensity;
    float im;
  };

  // Per-frame parallel buffers that travel together through the
  // centroiding pipeline: m/z, intensity, IM (1/K0), and TIMS scan index.
  // All four vectors stay in lockstep (same size, same ordering).
  // Downstream centroiders consume them via .data() pointers; the SoA
  // layout is what PASEFHillCentroider / FrameCentroider / PeakPickerIM
  // already expect.
  struct FrameBuffers
  {
    std::vector<double>   mz;
    std::vector<double>   intensity;
    std::vector<double>   im;
    std::vector<uint32_t> scan_ids;

    size_t size() const { return mz.size(); }
    bool   empty() const { return mz.empty(); }

    void clear()
    {
      mz.clear(); intensity.clear(); im.clear(); scan_ids.clear();
    }
    void resize(size_t n)
    {
      mz.resize(n); intensity.resize(n); im.resize(n); scan_ids.resize(n);
    }
    void reserve(size_t n)
    {
      mz.reserve(n); intensity.reserve(n); im.reserve(n); scan_ids.reserve(n);
    }

    // Compact in place to the entries where keep(i) returns true. The
    // ordering of survivors is preserved.
    template <class Keep>
    void filter(Keep keep)
    {
      const size_t n = mz.size();
      size_t w = 0;
      for (size_t r = 0; r < n; ++r)
      {
        if (!keep(r)) continue;
        if (w != r)
        {
          mz[w]        = mz[r];
          intensity[w] = intensity[r];
          im[w]        = im[r];
          scan_ids[w]  = scan_ids[r];
        }
        ++w;
      }
      resize(w);
    }
  };

  // Sort the four buffers in lockstep by m/z ascending. The downstream
  // centroiders all re-sort internally if they need a specific order,
  // so the only caller that strictly needs a sort is the isotopic
  // prefilter (which binary-searches m/z windows).
  static void sortFrameBuffersByMz(FrameBuffers& buf)
  {
    const size_t n = buf.size();
    if (n <= 1) return;
    std::vector<size_t> idx(n);
    std::iota(idx.begin(), idx.end(), size_t(0));
    std::sort(idx.begin(), idx.end(),
              [&buf](size_t a, size_t b) { return buf.mz[a] < buf.mz[b]; });
    // Build a permuted copy then move back; cheaper than in-place
    // permutation for typical PASEF frame sizes (10^4–10^5 peaks).
    FrameBuffers tmp;
    tmp.resize(n);
    for (size_t i = 0; i < n; ++i)
    {
      tmp.mz[i]        = buf.mz[idx[i]];
      tmp.intensity[i] = buf.intensity[idx[i]];
      tmp.im[i]        = buf.im[idx[i]];
      tmp.scan_ids[i]  = buf.scan_ids[idx[i]];
    }
    buf = std::move(tmp);
  }

  // Isotopic-partner prefilter. Drops peaks lacking at least one
  // isotopic partner at m/z ± C13C12_MASSDIFF_U/q (for q in {1..5})
  // within ±tol_ppm (mass-relative) AND |Δscan_id| <= 1. m/z lookup uses
  // binary search, so the buffer is sorted by m/z first (in lockstep).
  // Returns the number of dropped peaks. Output buffers are m/z-sorted.
  //
  // Charges 1..5 cover essentially all peptide MS1 / DIA-MS2 precursors;
  // tol_ppm is intentionally broad (default 50 ppm from the Config) to
  // tolerate per-scan m/z calibration jitter at the prefilter stage.
  // No intensity-ratio check is applied — pure existence test.
  static size_t isotopicPrefilter(FrameBuffers& buf, double tol_ppm)
  {
    if (buf.empty()) return 0;

    sortFrameBuffersByMz(buf);

    const size_t n = buf.size();
    std::vector<bool> keep(n, false);
    static constexpr std::array<int, 5> CHARGES = {1, 2, 3, 4, 5};

    for (size_t i = 0; i < n; ++i)
    {
      if (keep[i]) continue;  // already validated as partner of another
      bool found = false;
      for (int q : CHARGES)
      {
        const double dmz = Constants::C13C12_MASSDIFF_U / static_cast<double>(q);
        for (double sign : {-1.0, 1.0})
        {
          const double target = buf.mz[i] + sign * dmz;
          // Convert ppm tolerance to absolute Da at the target m/z.
          const double tol_da = target * tol_ppm * 1e-6;
          auto it_lo = std::lower_bound(buf.mz.begin(), buf.mz.end(), target - tol_da);
          auto it_hi = std::upper_bound(buf.mz.begin(), buf.mz.end(), target + tol_da);
          for (auto it = it_lo; it != it_hi; ++it)
          {
            const size_t j = static_cast<size_t>(it - buf.mz.begin());
            if (j == i) continue;
            const int64_t ds = static_cast<int64_t>(buf.scan_ids[j])
                             - static_cast<int64_t>(buf.scan_ids[i]);
            if (std::abs(ds) <= 1)
            {
              keep[i] = true;
              keep[j] = true;   // mutual confirmation; saves later work
              found = true;
              break;
            }
          }
          if (found) break;
        }
        if (found) break;
      }
    }

    const size_t before = n;
    buf.filter([&keep](size_t i) { return keep[i]; });
    return before - buf.size();
  }

  // Default cap on the number of centroided peaks per frame. Overridable via
  // BrukerTimsFile::Config::ms1_centroid_max_peaks. For per-frame MS1 (~200k
  // peaks) the 10k default covers the top-intensity peaks well; for aggregated
  // MS1 where the frame-stacked grid can exceed 600k peaks, users should raise
  // this (100k is the new CLI default).
  static constexpr size_t DEFAULT_CENTROID_MAX_PEAKS = 10000;

  // Reusable buffer for IM-dimension centroiding of a single frame.
  // Translated from Sage's PeakBuffer (Lazear 2023, doi:10.1021/acs.jproteome.3c00486).
  // Buffers persist across frames within a single load() call for memory reuse.
  struct FrameCentroider
  {
    std::vector<ImsPeak> peaks;
    std::vector<size_t> order;       // indices sorted by descending intensity
    std::vector<ImsPeak> agg_buff;   // centroided output

    // Cap-hit tracking across frames within one load() call. Emitted as a
    // single summary line at the end of the load via reportCapSummary().
    size_t cap_hits_ = 0;
    size_t total_calls_ = 0;
    float  max_dropped_intensity_ = 0.0f;

    void clear()
    {
      peaks.clear();
      order.clear();
      agg_buff.clear();
    }

    // Load already-converted frame data into the buffer: m/z, intensity and inverse ion
    // mobility per peak. Intensities are doubles, as sums across aggregated frames
    // (FrameAggregator::finalize()) can exceed the uint32_t range.
    void loadFrame(const double* mz_values, const double* intensities,
                   const double* im_values, uint32_t count)
    {
      clear();
      peaks.reserve(count);
      for (uint32_t i = 0; i < count; ++i)
      {
        peaks.push_back({static_cast<float>(mz_values[i]),
                         static_cast<float>(intensities[i]),
                         static_cast<float>(im_values[i])});
      }

      std::sort(peaks.begin(), peaks.end(),
                [](const ImsPeak& a, const ImsPeak& b) { return a.mz < b.mz; });

      order.resize(count);
      std::iota(order.begin(), order.end(), size_t(0));
      std::sort(order.begin(), order.end(),
                [this](size_t a, size_t b)
                {
                  return peaks[b].intensity < peaks[a].intensity;
                });
    }

    // Centroid the loaded frame by collapsing the IM dimension.
    // Iterates peaks in descending intensity order. For each apex peak, aggregates
    // all unconsumed neighbors within m/z (ppm) and IM (percent) tolerances.
    // Output is capped at max_peaks entries (dropped peaks logged at WARN level
    // when high-intensity, at DEBUG otherwise).
    void centroid(float mz_ppm, float im_pct,
                  std::vector<double>& out_mz,
                  std::vector<double>& out_intensity,
                  std::vector<float>& out_im,
                  size_t max_peaks = DEFAULT_CENTROID_MAX_PEAKS)
    {
      agg_buff.clear();
      agg_buff.reserve(std::min(peaks.size(), max_peaks));
      ++total_calls_;

      const float utol = mz_ppm / 1e6f;
      const float im_tol_frac = im_pct / 100.0f;
      size_t global_consumed = 0;

      for (size_t idx : order)
      {
        if (peaks[idx].intensity <= 0.0f) continue;  // already consumed

        if (agg_buff.size() >= max_peaks)
        {
          // Only count as a "real" cap hit if the next dropped peak is above
          // the noise floor (~200 counts on timsTOF). Dropping noise-floor
          // peaks is the expected behavior of the cap and not worth reporting.
          if (peaks[idx].intensity > 200.0f)
          {
            ++cap_hits_;
            if (peaks[idx].intensity > max_dropped_intensity_)
              max_dropped_intensity_ = peaks[idx].intensity;
          }
          break;
        }

        const float mz = peaks[idx].mz;
        const float im = peaks[idx].im;
        const float da_tol = mz * utol;
        const float left_mz = mz - da_tol;
        const float right_mz = mz + da_tol;

        // Binary search for m/z neighbor range
        auto it_start = std::lower_bound(peaks.begin(), peaks.end(), left_mz,
                          [](const ImsPeak& p, float val) { return p.mz < val; });
        auto it_end = std::upper_bound(peaks.begin(), peaks.end(), right_mz,
                          [](float val, const ImsPeak& p) { return val < p.mz; });

        const float abs_im_tol = im * im_tol_frac;
        const float left_im = im - abs_im_tol;
        const float right_im = im + abs_im_tol;

        float curr_intensity = 0.0f;
        size_t num_consumed = 0;

        for (auto it = it_start; it != it_end; ++it)
        {
          if (it->intensity <= 0.0f) continue;  // already consumed by earlier apex
          if (it->im >= left_im && it->im <= right_im)
          {
            curr_intensity += it->intensity;
            it->intensity = -1.0f;  // mark consumed
            ++num_consumed;
          }
        }

        agg_buff.push_back({mz, curr_intensity, im});
        global_consumed += num_consumed;

        if (global_consumed == peaks.size()) break;  // all peaks assigned
      }

      // Sort output by m/z
      std::sort(agg_buff.begin(), agg_buff.end(),
                [](const ImsPeak& a, const ImsPeak& b) { return a.mz < b.mz; });

      // Write to output vectors
      out_mz.resize(agg_buff.size());
      out_intensity.resize(agg_buff.size());
      out_im.resize(agg_buff.size());
      for (size_t i = 0; i < agg_buff.size(); ++i)
      {
        out_mz[i] = static_cast<double>(agg_buff[i].mz);
        out_intensity[i] = static_cast<double>(agg_buff[i].intensity);
        out_im[i] = agg_buff[i].im;
      }
    }

    // Emit one summary WARN if the cap fired on any frames during this load()
    // call. Called by each top-level load path (loadDIA_, loadDDA_,
    // loadDIAStreaming, loadFrames_) after all centroiding is done.
    void reportCapSummary(size_t max_peaks)
    {
      if (cap_hits_ == 0) return;
      OPENMS_LOG_WARN << "Warning: MS1 centroiding hit ms1_centroid_max_peaks (="
                      << max_peaks << ") on " << cap_hits_ << " of "
                      << total_calls_ << " spectra; highest dropped-peak "
                      << "intensity was " << max_dropped_intensity_
                      << ". Consider raising -bruker:ms1_centroid_max_peaks "
                      << "to retain more peaks." << std::endl;
      // Reset so successive load() calls on the same instance don't carry
      // state forward.
      cap_hits_ = 0;
      total_calls_ = 0;
      max_dropped_intensity_ = 0.0f;
    }
  };

  // Resolve the effective MS1 centroiding algorithm, taking the legacy
  // (mz_ppm, im_pct) field combination as an implicit Greedy2D selection
  // when ms1_centroid_algo == Off. @p emit_warnings controls whether
  // partial-config warnings are logged; pass true at most once per
  // top-level load() call to avoid log spam.
  static BrukerTimsFile::Config::CentroidAlgo
  effectiveMS1Algo(const BrukerTimsFile::Config& config, bool emit_warnings)
  {
    using CA = BrukerTimsFile::Config::CentroidAlgo;
    if (config.ms1_centroid_algo != CA::OFF)
    {
      if (config.ms1_centroid_mz_ppm <= 0.0f)
      {
        if (emit_warnings)
          OPENMS_LOG_WARN << "Warning: ms1_centroid_algo selected but "
                          << "ms1_centroid_mz_ppm <= 0; MS1 centroiding disabled."
                          << std::endl;
        return CA::OFF;
      }
      if (config.ms1_centroid_algo == CA::GREEDY2D &&
          config.ms1_centroid_im_pct <= 0.0f)
      {
        if (emit_warnings)
          OPENMS_LOG_WARN << "Warning: Greedy2D MS1 centroiding requires "
                          << "ms1_centroid_im_pct > 0; centroiding disabled."
                          << std::endl;
        return CA::OFF;
      }
      return config.ms1_centroid_algo;
    }
    // Back-compat: legacy auto-enable when both mz/im fields are set > 0.
    // ms1_centroid_mz_ppm alone (its default is > 0, as HillBased uses it) selects nothing.
    const bool has_mz = config.ms1_centroid_mz_ppm > 0.0f;
    const bool has_im = config.ms1_centroid_im_pct > 0.0f;
    if (has_im && !has_mz)
    {
      if (emit_warnings)
        OPENMS_LOG_WARN << "Warning: ms1_centroid_im_pct > 0 but "
                        << "ms1_centroid_mz_ppm <= 0; MS1 centroiding disabled."
                        << std::endl;
      return CA::OFF;
    }
    return (has_mz && has_im) ? CA::GREEDY2D : CA::OFF;
  }

  // Resolve the effective DIA-MS2 centroiding algorithm. The legacy
  // boolean dia_ms2_centroid is treated as an implicit Greedy2D selection
  // (Gaussian smoothing + local maxima in finalizeCentroided). HillBased
  // requires ms2_centroid_mz_ppm > 0; warns and falls back to Off otherwise.
  static BrukerTimsFile::Config::CentroidAlgo
  effectiveMS2Algo(const BrukerTimsFile::Config& config, bool emit_warnings)
  {
    using CA = BrukerTimsFile::Config::CentroidAlgo;
    if (config.ms2_centroid_algo != CA::OFF)
    {
      if (config.ms2_centroid_algo == CA::HILL_BASED &&
          config.ms2_centroid_mz_ppm <= 0.0f)
      {
        if (emit_warnings)
          OPENMS_LOG_WARN << "Warning: HillBased DIA-MS2 centroiding requires "
                          << "ms2_centroid_mz_ppm > 0; centroiding disabled."
                          << std::endl;
        return CA::OFF;
      }
      return config.ms2_centroid_algo;
    }
    // Back-compat: dia_ms2_centroid=true implies Greedy2D.
    return config.dia_ms2_centroid ? CA::GREEDY2D : CA::OFF;
  }

  // Convenience wrapper preserving the old call-site semantics.
  static bool isCentroidingEnabled(const BrukerTimsFile::Config& config)
  {
    return effectiveMS1Algo(config, /*emit_warnings=*/false) !=
           BrukerTimsFile::Config::CentroidAlgo::OFF;
  }

  // Run the selected MS1 centroiding algorithm on parallel (mz, intensity, im)
  // arrays. Output arrays are sorted by m/z ascending and parallel to each
  // other. The Greedy2D path uses the existing FrameCentroider; the HillBased
  // path uses PASEFHillCentroider. The caller must already have resolved the
  // algorithm via effectiveMS1Algo() and confirmed it is not Off.
  // Bounding box arrays for hill-based centroiding output. When non-null,
  // populated parallel to the (mz, intensity, im) outputs and exposed as
  // extra FloatDataArrays via expose_hill_bounds. Greedy2D is not a hill
  // algorithm, so these are only populated for the HillBased branch.
  struct HillBoundsOut
  {
    std::vector<float>* im_lower;
    std::vector<float>* im_upper;
    std::vector<float>* mz_lower;
    std::vector<float>* mz_upper;
  };

  static void fillHillBounds(
      const std::vector<Internal::PASEFHillCentroider::Centroid>& centroids,
      const HillBoundsOut& b)
  {
    if (!b.im_lower) return;
    b.im_lower->resize(centroids.size());
    b.im_upper->resize(centroids.size());
    b.mz_lower->resize(centroids.size());
    b.mz_upper->resize(centroids.size());
    for (std::size_t i = 0; i < centroids.size(); ++i)
    {
      (*b.im_lower)[i] = static_cast<float>(centroids[i].im_lower);
      (*b.im_upper)[i] = static_cast<float>(centroids[i].im_upper);
      (*b.mz_lower)[i] = static_cast<float>(centroids[i].mz_lower);
      (*b.mz_upper)[i] = static_cast<float>(centroids[i].mz_upper);
    }
  }

  static void runMS1Centroider(
      BrukerTimsFile::Config::CentroidAlgo algo,
      const BrukerTimsFile::Config& config,
      FrameCentroider& greedy,
      const double* in_mz,
      const double* in_intensity,
      const double* in_im,
      uint32_t n,
      std::vector<double>& out_mz,
      std::vector<double>& out_intensity,
      std::vector<float>& out_im,
      const std::uint32_t* in_scan_ids = nullptr,
      const HillBoundsOut& bounds = HillBoundsOut{nullptr,nullptr,nullptr,nullptr})
  {
    using CA = BrukerTimsFile::Config::CentroidAlgo;
    if (algo == CA::HILL_BASED)
    {
      Internal::PASEFHillCentroider::Params p;
      p.mz_tol_ppm        = static_cast<double>(config.ms1_centroid_mz_ppm);
      p.valley_factor     = config.centroid_valley_factor;
      p.min_hill_length   = config.ms1_centroid_min_hill_length;
      p.max_scan_gap      = config.centroid_max_scan_gap;
      auto centroids = Internal::PASEFHillCentroider::centroidFrame(
          in_mz, in_intensity, in_im, static_cast<std::size_t>(n), p,
          in_scan_ids);
      out_mz.resize(centroids.size());
      out_intensity.resize(centroids.size());
      out_im.resize(centroids.size());
      for (std::size_t i = 0; i < centroids.size(); ++i)
      {
        out_mz[i]        = centroids[i].mz;
        out_intensity[i] = centroids[i].intensity;
        out_im[i]        = static_cast<float>(centroids[i].im_apex);
      }
      fillHillBounds(centroids, bounds);
      return;
    }
    // Greedy2D path: matches the legacy behavior bit-for-bit.
    greedy.loadFrame(in_mz, in_intensity, in_im, n);
    greedy.centroid(config.ms1_centroid_mz_ppm, config.ms1_centroid_im_pct,
                    out_mz, out_intensity, out_im,
                    static_cast<std::size_t>(config.ms1_centroid_max_peaks));
  }

  // Run hill-based centroiding on a DIA-MS2 window's aggregated peaks. The
  // Greedy2D MS2 path is handled inline via FrameAggregator::finalizeCentroided
  // (Gaussian smoothing + local maxima); only the HillBased path needs this
  // helper. Returns true if centroids were produced; false if the input was
  // empty or the helper rejected all hills.
  static bool runMS2HillCentroider(
      const BrukerTimsFile::Config& config,
      const double* in_mz,
      const double* in_intensity,
      const double* in_im,
      std::size_t n,
      std::vector<double>& out_mz,
      std::vector<double>& out_intensity,
      std::vector<float>& out_im,
      const std::uint32_t* in_scan_ids = nullptr,
      const HillBoundsOut& bounds = HillBoundsOut{nullptr,nullptr,nullptr,nullptr})
  {
    Internal::PASEFHillCentroider::Params p;
    p.mz_tol_ppm        = static_cast<double>(config.ms2_centroid_mz_ppm);
    p.valley_factor     = config.centroid_valley_factor;
    p.min_hill_length   = config.ms2_centroid_min_hill_length;
    p.max_scan_gap      = config.centroid_max_scan_gap;
    auto centroids = Internal::PASEFHillCentroider::centroidFrame(
        in_mz, in_intensity, in_im, n, p, in_scan_ids);
    out_mz.resize(centroids.size());
    out_intensity.resize(centroids.size());
    out_im.resize(centroids.size());
    for (std::size_t i = 0; i < centroids.size(); ++i)
    {
      out_mz[i]        = centroids[i].mz;
      out_intensity[i] = centroids[i].intensity;
      out_im[i]        = static_cast<float>(centroids[i].im_apex);
    }
    fillHillBounds(centroids, bounds);
    return !centroids.empty();
  }

  // Helper to attach the four hill-bounds FloatDataArrays to a spectrum.
  // Centralized so emission sites remain uniform.
  static void attachHillBoundsArrays(
      MSSpectrum& spec,
      const std::vector<float>& im_lower,
      const std::vector<float>& im_upper,
      const std::vector<float>& mz_lower,
      const std::vector<float>& mz_upper)
  {
    auto make = [](const std::vector<float>& src, const std::string& name) {
      DataArrays::FloatDataArray a;
      a.setName(name);
      a.assign(src.begin(), src.end());
      return a;
    };
    spec.getFloatDataArrays().push_back(make(im_lower, "im lower bound"));
    spec.getFloatDataArrays().push_back(make(im_upper, "im upper bound"));
    spec.getFloatDataArrays().push_back(make(mz_lower, "m/z lower bound"));
    spec.getFloatDataArrays().push_back(make(mz_upper, "m/z upper bound"));
  }

  // Predicate for the Config::frame_id_min/frame_id_max filter. A default
  // Config (0, UINT32_MAX) trivially matches every frame, so callers can
  // gate every frame iteration on this without branching for the no-filter
  // case.
  static inline bool frameInRange(uint32_t fid, const BrukerTimsFile::Config& config)
  {
    return fid >= config.frame_id_min && fid <= config.frame_id_max;
  }

  // Config::rt_selects_spectra with a retention time range: the loaders select the spectra by their retention time
  // (see trimToRTRange() and the precursor selection of loadDDA_()), and load() and transform() leave out the ones
  // outside the range that are read for aggregation only.
  static bool selectsSpectraByRT(const BrukerTimsFile::Config& config)
  {
    return config.rt_selects_spectra && (config.rt_min_sec > 0.0 || std::isfinite(config.rt_max_sec));
  }

  static inline bool rtInRange(double rt, const BrukerTimsFile::Config& config)
  {
    return rt >= config.rt_min_sec && rt <= config.rt_max_sec;
  }

  // Config::rt_selects_spectra: trims @p frame_ids (in order of frame id) to the frames in the retention time range
  // and the @p n_neighbors frames on either side of them, which aggregation over n_neighbors frames of the list needs
  // for the spectra in the range. Without a retention time range, or for another mode, nothing is trimmed.
  static void trimToRTRange(std::vector<uint32_t>& frame_ids, TimsDataHandle& handle, const BrukerTimsFile::Config& config,
                            int n_neighbors)
  {
    if (!selectsSpectraByRT(config)) return;
    size_t first = frame_ids.size(), last = 0;
    for (size_t i = 0; i < frame_ids.size(); ++i)
    {
      if (!handle.has_frame(frame_ids[i]) || !rtInRange(handle.get_frame(frame_ids[i]).time, config)) continue;
      first = std::min(first, i);
      last = i;
    }
    if (first == frame_ids.size())
    {
      frame_ids.clear();
      return;
    }
    const size_t n = static_cast<size_t>(std::max(n_neighbors, 0));
    const size_t lo = first >= n ? first - n : 0;
    const size_t hi = std::min(last + n, frame_ids.size() - 1);
    frame_ids = std::vector<uint32_t>(frame_ids.begin() + lo, frame_ids.begin() + hi + 1);
  }

  // A NaN bound counts as set: no ion mobility lies in such a range, as in one with im_min > im_max.
  static bool imRangeSet(const BrukerTimsFile::Config& config)
  {
    return !(config.im_min <= 0.0) || !(config.im_max == std::numeric_limits<double>::infinity());
  }

  // Config::im_min/im_max applied to a spectrum the loaders emit: removes the peaks outside the range from a spectrum
  // with an ion mobility per peak. Returns false for a spectrum with a single ion mobility outside it (DDA MS2).
  static bool applyIMRange(MSSpectrum& spec, const BrukerTimsFile::Config& config)
  {
    const auto in_range = [&config](double im) { return im >= config.im_min && im <= config.im_max; };
    if (spec.containsIMData())
    {
      const auto& im = spec.getFloatDataArrays()[spec.getIMData().first];
      std::vector<Size> kept;
      kept.reserve(spec.size());
      for (Size i = 0; i < spec.size() && i < im.size(); ++i)
      {
        if (in_range(im[i])) kept.push_back(i);
      }
      if (kept.size() != spec.size()) spec.select(kept); // keeps the data arrays aligned with the peaks
      return true;
    }
    if (spec.getDriftTime() != IMTypes::DRIFTTIME_NOT_SET) return in_range(spec.getDriftTime());
    return true;
  }

  // load() and transform(): passes the spectra of the loaders on to @p sink, without those that Config::rt_selects_spectra
  // (spectra read for the aggregation of the ones in the range) and Config::im_min/im_max leave out
  static std::function<void(MSSpectrum&)> selectingSink(const BrukerTimsFile::Config& eff, std::function<void(MSSpectrum&)> sink)
  {
    const bool select_rt = selectsSpectraByRT(eff);
    const bool select_im = imRangeSet(eff);
    if (select_im && !(eff.im_min <= eff.im_max))
    {
      OPENMS_LOG_WARN << "Warning: BrukerTimsFile::Config ion mobility range [" << eff.im_min << ", " << eff.im_max
                      << "] is empty. No peaks will be loaded." << std::endl;
    }
    if (!select_rt && !select_im) return sink;
    return [&eff, select_rt, select_im, sink = std::move(sink)](MSSpectrum& spec)
    {
      if (select_rt && !rtInRange(spec.getRT(), eff)) return;
      if (select_im && !applyIMRange(spec, eff)) return;
      sink(spec);
    };
  }

  // Config::rt_selects_spectra: the loaders select by the retention time range themselves (trimToRTRange(), loadDDA_()),
  // so they get the frame_id range of the user, not the one narrowed to the retention time range by resolveEffectiveConfig()
  static void keepFrameRangeOfUser(BrukerTimsFile::Config& eff, const BrukerTimsFile::Config& config)
  {
    if (!selectsSpectraByRT(config)) return;
    eff.frame_id_min = config.frame_id_min;
    eff.frame_id_max = config.frame_id_max;
  }

  // The instrument settings that every spectrum gets, from analysis.tdf or analysis.tsf (@p tdf_path):
  // - the polarity of the frames (Frames.Polarity, '+' or '-'): that of the frame its native ID names ("frame=<Id> ...",
  //   as all loaders write it). A run of one polarity, as nearly all are, needs no lookup.
  // - the scan window: the m/z range of the acquisition (GlobalMetadata MzAcqRangeLower and MzAcqRangeUpper), the same
  //   for all frames of a run, MS1 and MS2. mzML has it as the scan window of each spectrum (MS:1000501, MS:1000500),
  //   which some tools need. Without these keys, or with values that are not a range of m/z, there is no scan window.
  class FrameInstrumentSettings
  {
  public:
    explicit FrameInstrumentSettings(const std::string& tdf_path)
    {
      readPolarities_(tdf_path);
      readScanWindow_(tdf_path);
    }

    void apply(MSSpectrum& spec) const
    {
      IonSource::Polarity polarity = run_;
      if (mixed_)
      {
        polarity = IonSource::Polarity::POLNULL;
        const std::string& id = spec.getNativeID();
        if (id.compare(0, 6, "frame=") == 0)
        {
          const auto it = by_frame_.find(static_cast<uint32_t>(std::strtoul(id.c_str() + 6, nullptr, 10)));
          if (it != by_frame_.end()) polarity = it->second;
        }
      }
      InstrumentSettings& settings = spec.getInstrumentSettings();
      settings.setPolarity(polarity);
      settings.setScanWindows(scan_windows_); // assigned, not added to: a spectrum may come here more than once
    }

  private:
    void readScanWindow_(const std::string& tdf_path)
    {
      std::optional<double> lower, upper;
      try
      {
        SQLite::Database db(tdf_path, SQLite::OPEN_READONLY);
        SQLite::Statement query(db, "SELECT Key, Value FROM GlobalMetadata WHERE Key IN ('MzAcqRangeLower', 'MzAcqRangeUpper')");
        while (query.executeStep())
        {
          // the values are text, e.g. "100.000000"; StringUtils::toDouble() does not depend on the locale
          const double value = StringUtils::toDouble(query.getColumn(1).getString());
          (query.getColumn(0).getString() == "MzAcqRangeLower" ? lower : upper) = value;
        }
      }
      catch (const SQLite::Exception&)
      {
        return; // no GlobalMetadata table: no scan window
      }
      catch (const Exception::BaseException&)
      {
        return; // a value that is not a number: no scan window
      }
      if (!lower || !upper || !std::isfinite(*lower) || !std::isfinite(*upper) || *lower < 0.0 || *upper <= *lower) return;
      ScanWindow window;
      window.begin = *lower;
      window.end = *upper;
      scan_windows_.push_back(window);
    }

    void readPolarities_(const std::string& tdf_path)
    {
      try
      {
        SQLite::Database db(tdf_path, SQLite::OPEN_READONLY);
        SQLite::Statement query(db, "SELECT Id, Polarity FROM Frames");
        bool first = true;
        while (query.executeStep())
        {
          const std::string text = query.getColumn(1).getString();
          const IonSource::Polarity polarity = text == "+" ? IonSource::Polarity::POSITIVE
                                               : text == "-" ? IonSource::Polarity::NEGATIVE
                                                             : IonSource::Polarity::POLNULL;
          by_frame_[static_cast<uint32_t>(query.getColumn(0).getInt64())] = polarity;
          if (first) run_ = polarity;
          else if (polarity != run_) mixed_ = true;
          first = false;
        }
      }
      catch (const SQLite::Exception&)
      {
        // no Polarity column: the polarity stays unknown
      }
      if (!mixed_) by_frame_.clear();
    }

    IonSource::Polarity run_ = IonSource::Polarity::POLNULL;
    bool mixed_ = false;
    std::unordered_map<uint32_t, IonSource::Polarity> by_frame_;
    std::vector<ScanWindow> scan_windows_; // none or one
  };

  // The MALDI spot of the frames (MaldiFrameInfo.SpotName, in analysis.tdf and analysis.tsf), which a spectrum gets as
  // the MetaValue "maldi_spot_id" (the spotID attribute in mzML and imzML): that of the frame its native ID names, as
  // for FrameInstrumentSettings. Data without MALDI frames gives no spot names.
  class FrameSpotNames
  {
  public:
    explicit FrameSpotNames(const std::string& db_path)
    {
      try
      {
        SQLite::Database db(db_path, SQLite::OPEN_READONLY);
        if (!db.tableExists("MaldiFrameInfo")) return;
        SQLite::Statement query(db, "SELECT Frame, SpotName FROM MaldiFrameInfo");
        while (query.executeStep())
        {
          if (query.getColumn(1).isNull()) continue;
          std::string name = query.getColumn(1).getString();
          if (!name.empty()) by_frame_[static_cast<uint32_t>(query.getColumn(0).getInt64())] = std::move(name);
        }
      }
      catch (const SQLite::Exception&)
      {
        // no SpotName column: the spectra get no spot name
      }
    }

    void apply(MSSpectrum& spec) const
    {
      if (by_frame_.empty()) return;
      const std::string& id = spec.getNativeID();
      if (id.compare(0, 6, "frame=") != 0) return;
      const auto it = by_frame_.find(static_cast<uint32_t>(std::strtoul(id.c_str() + 6, nullptr, 10)));
      if (it != by_frame_.end()) spec.setMetaValue("maldi_spot_id", it->second);
    }

  private:
    std::unordered_map<uint32_t, std::string> by_frame_;
  };

  // One-shot validation of the frame_id and RT ranges against the file's
  // actual frame bounds + RT resolution. Called from each top-level public
  // entry point. Returns an effective Config in which frame_id_min/max have
  // been narrowed to the intersection of:
  //   - the user-supplied frame_id range
  //   - the frame_id range derived from the user-supplied RT range
  //     (SELECT MIN/MAX Id FROM Frames WHERE Time IN [rt_min, rt_max])
  // so downstream code only needs to honor frame_id_min/frame_id_max.
  // Emits warnings for inverted or fully-out-of-bounds ranges.
  static BrukerTimsFile::Config resolveEffectiveConfig(
      SQLite::Database& db,
      const BrukerTimsFile::Config& config,
      uint32_t file_min, uint32_t file_max)
  {
    BrukerTimsFile::Config eff = config;

    // --- 1) Validate frame_id range ---
    const bool fid_set = (config.frame_id_min != 0) ||
                         (config.frame_id_max != std::numeric_limits<uint32_t>::max());
    if (fid_set)
    {
      if (config.frame_id_min > config.frame_id_max)
      {
        OPENMS_LOG_WARN << "Warning: BrukerTimsFile::Config::frame_id_min ("
                        << config.frame_id_min << ") > frame_id_max ("
                        << config.frame_id_max
                        << "). No frames will be loaded." << std::endl;
      }
      else if (config.frame_id_max < file_min || config.frame_id_min > file_max)
      {
        OPENMS_LOG_WARN << "Warning: BrukerTimsFile::Config frame range ["
                        << config.frame_id_min << ", " << config.frame_id_max
                        << "] does not intersect file frame range ["
                        << file_min << ", " << file_max
                        << "]. No frames will be loaded." << std::endl;
      }
    }

    // --- 2) Validate and resolve RT range ---
    const bool rt_set = (config.rt_min_sec > 0.0) ||
                        std::isfinite(config.rt_max_sec);
    if (!rt_set) return eff;

    if (config.rt_min_sec > config.rt_max_sec)
    {
      OPENMS_LOG_WARN << "Warning: BrukerTimsFile::Config::rt_min_sec ("
                      << config.rt_min_sec << ") > rt_max_sec ("
                      << config.rt_max_sec
                      << "). No frames will be loaded." << std::endl;
      // Force the effective frame_id range empty so downstream loops produce 0 spectra.
      eff.frame_id_min = 1;
      eff.frame_id_max = 0;
      return eff;
    }

    try
    {
      // TIMS frame IDs are monotonic in acquisition time, so the matching
      // (MIN Id, MAX Id) is a contiguous range. Use an inclusive
      // Time filter; if the user's max is +inf, the comparison still works
      // (SQLite stores doubles natively).
      SQLite::Statement q(db,
        "SELECT MIN(Id), MAX(Id) FROM Frames WHERE Time >= ? AND Time <= ?");
      q.bind(1, config.rt_min_sec);
      q.bind(2, std::isfinite(config.rt_max_sec)
                  ? config.rt_max_sec
                  : std::numeric_limits<double>::max());

      if (q.executeStep() && !q.getColumn(0).isNull())
      {
        const uint32_t rt_fid_min = static_cast<uint32_t>(q.getColumn(0).getInt());
        const uint32_t rt_fid_max = static_cast<uint32_t>(q.getColumn(1).getInt());
        // Save pre-intersection values to detect disjoint ranges
        const uint32_t pre_min = eff.frame_id_min;
        const uint32_t pre_max = eff.frame_id_max;
        eff.frame_id_min = std::max(eff.frame_id_min, rt_fid_min);
        eff.frame_id_max = std::min(eff.frame_id_max, rt_fid_max);
        // Check if the intersection resulted in an empty range
        if (pre_min <= pre_max && eff.frame_id_min > eff.frame_id_max)
        {
          OPENMS_LOG_WARN << "Warning: BrukerTimsFile::Config frame_id range ["
                          << pre_min << ", " << pre_max
                          << "] and RT range [" << config.rt_min_sec << ", "
                          << config.rt_max_sec << "] s do not intersect. "
                          << "No frames will be loaded." << std::endl;
        }
      }
      else
      {
        // No frame's Time falls in the user's RT range — produce empty output.
        OPENMS_LOG_WARN << "Warning: BrukerTimsFile::Config RT range ["
                        << config.rt_min_sec << ", " << config.rt_max_sec
                        << "] s does not intersect any frame's acquisition "
                        << "time. No frames will be loaded." << std::endl;
        eff.frame_id_min = 1;
        eff.frame_id_max = 0;
      }
    }
    catch (const SQLite::Exception& ex)
    {
      OPENMS_LOG_WARN << "Warning: failed to resolve RT range via SQL: "
                      << ex.what() << ". RT filter will be ignored." << std::endl;
    }

    return eff;
  }

  // Emit one-shot partial-config warnings for the MS1 aggregation knobs.
  // Called once per top-level load path, after ms1_frame_ids is populated.
  static void warnPartialMS1AggregationConfig(const BrukerTimsFile::Config& config,
                                               size_t ms1_frame_count)
  {
    if (config.ms1_min_support > 0 && config.ms1_n_neighbors == 0)
    {
      OPENMS_LOG_WARN << "Warning: ms1_min_support (=" << config.ms1_min_support
                      << ") ignored: ms1_n_neighbors=0 disables aggregation." << std::endl;
    }
    if (config.ms1_max_rt_distance_sec > 0.0 && config.ms1_n_neighbors == 0)
    {
      OPENMS_LOG_WARN << "Warning: ms1_max_rt_distance_sec (="
                      << config.ms1_max_rt_distance_sec
                      << ") ignored: ms1_n_neighbors=0 disables aggregation." << std::endl;
    }
    if (config.ms1_n_neighbors > 0 && ms1_frame_count > 0 &&
        static_cast<size_t>(2 * config.ms1_n_neighbors + 1) > ms1_frame_count)
    {
      OPENMS_LOG_WARN << "Warning: ms1_n_neighbors (=" << config.ms1_n_neighbors
                      << ") exceeds half the run's MS1 frame count (="
                      << ms1_frame_count << "); effective window will be clamped "
                      << "at run edges." << std::endl;
    }
    if (!config.load_ms1 && config.ms1_n_neighbors > 0)
    {
      OPENMS_LOG_WARN << "Warning: ms1_n_neighbors (=" << config.ms1_n_neighbors
                      << ") ignored: load_ms1=false disables MS1 loading entirely."
                      << std::endl;
    }

    // One-shot validation of the centroiding config: emits warnings for
    // partial/inconsistent inputs but does not change behavior. Per-spectrum
    // dispatch later calls effectiveMS{1,2}Algo with emit_warnings=false.
    // Both DDA-MS2 and DIA-MS2 HillBased work without any frame aggregation
    // (the hill centroider operates within a single PASEF frame across its
    // own IM scans); dia_ms2_n_neighbors only controls cross-RT summing.
    (void)effectiveMS1Algo(config, /*emit_warnings=*/true);
    (void)effectiveMS2Algo(config, /*emit_warnings=*/true);
  }

  // =====================================================================
  // TdfMetadataReader: private helper functions for SQL-based metadata
  // =====================================================================
  namespace
  {

    // Check if the dataset is DIA by looking for SWATH window tables with data
    bool isDIA(SQLite::Database& db)
    {
      // Try DiaFrameMsMsWindows first (newer format)
      try
      {
        SQLite::Statement q(db, "SELECT COUNT(*) FROM DiaFrameMsMsWindows");
        if (q.executeStep() && q.getColumn(0).getInt() > 0)
          return true;
      }
      catch (const SQLite::Exception&)
      {
        // Table does not exist, try fallback
      }

      // Fallback: DiaFrameMsMsInfo (older format)
      try
      {
        SQLite::Statement q(db, "SELECT COUNT(*) FROM DiaFrameMsMsInfo");
        if (q.executeStep() && q.getColumn(0).getInt() > 0)
          return true;
      }
      catch (const SQLite::Exception&)
      {
        // Table does not exist either
      }

      return false;
    }

    /// Grid-based aggregator for stacking peaks from adjacent frames into a sparse
    /// (mz_bin, scan_id) grid, with optional 3x3 spatial denoising. Used by both
    /// DIA MS2 aggregation and MS1 aggregation (with different bin widths).
    class FrameAggregator
    {
    public:
      explicit FrameAggregator(double mz_bin_width = 0.02)
        : mz_bin_width_(mz_bin_width) {}

      struct OutputPeak
      {
        double mz;        // intensity-weighted mean m/z
        double intensity;  // summed intensity
        uint32_t scan_id;  // native scan index (for IM conversion)
      };

      /// Returns the grid key of the neighbor cell at signed (dm, ds) offset.
      /// Returns std::nullopt when the offset would wrap past 0 on either axis.
      static inline std::optional<uint64_t>
      neighborKey(uint32_t mz_bin, uint32_t scan_id, int dm, int ds)
      {
        if (dm < 0 && mz_bin < static_cast<uint32_t>(-dm)) return std::nullopt;
        if (ds < 0 && scan_id < static_cast<uint32_t>(-ds)) return std::nullopt;
        uint32_t new_mz = mz_bin + static_cast<uint32_t>(dm);
        uint32_t new_scan = scan_id + static_cast<uint32_t>(ds);
        return (static_cast<uint64_t>(new_mz) << 32) | new_scan;
      }

      /// Add a peak to the grid. Call for every peak from every neighbor frame.
      void addPeak(double mz, uint32_t intensity, uint32_t scan_id)
      {
        int64_t mz_bin = static_cast<int64_t>(std::round(mz / mz_bin_width_));
        uint64_t key = (static_cast<uint64_t>(static_cast<uint32_t>(mz_bin)) << 32) | scan_id;

        auto& cell = grid_[key];
        double int_d = static_cast<double>(intensity);
        cell.intensity_sum += int_d;
        cell.mz_weighted_sum += mz * int_d;
      }

      /// Apply spatial denoising and return surviving peaks.
      /// min_support: minimum occupied neighbors in 3x3 grid (center excluded).
      /// If skip_denoise is true (e.g., only 1 frame), return all peaks without filtering.
      std::vector<OutputPeak> finalize(int min_support, bool skip_denoise) const
      {
        std::vector<OutputPeak> result;
        result.reserve(grid_.size());

        for (const auto& [key, cell] : grid_)
        {
          if (!skip_denoise)
          {
            int neighbors = 0;
            uint32_t scan_id = static_cast<uint32_t>(key & 0xFFFFFFFF);
            uint32_t mz_bin = static_cast<uint32_t>(key >> 32);

            // Check 3x3 neighborhood (center excluded)
            for (int dm = -1; dm <= 1; ++dm)
            {
              for (int ds = -1; ds <= 1; ++ds)
              {
                if (dm == 0 && ds == 0) continue;
                if (auto nkey = neighborKey(mz_bin, scan_id, dm, ds))
                {
                  if (grid_.contains(*nkey)) ++neighbors;
                }
              }
            }

            if (neighbors < min_support) continue;
          }

          uint32_t scan_id = static_cast<uint32_t>(key & 0xFFFFFFFF);
          double mz = cell.mz_weighted_sum / cell.intensity_sum;

          result.push_back({mz, cell.intensity_sum, scan_id});
        }

        // Sort by m/z for spectrum output
        std::sort(result.begin(), result.end(),
          [](const OutputPeak& a, const OutputPeak& b) { return a.mz < b.mz; });

        return result;
      }

      /// Apply 2D Gaussian smoothing + local maxima peak picking to the denoised grid.
      /// Returns centroided peaks with sub-bin (m/z, scan_id) precision.
      std::vector<OutputPeak> finalizeCentroided(int min_support, bool skip_denoise) const
      {
        // Step 1: Denoise (same as finalize)
        boost::unordered_flat_map<uint64_t, Cell> denoised;
        denoised.reserve(grid_.size());
        for (const auto& [key, cell] : grid_)
        {
          if (!skip_denoise)
          {
            int neighbors = 0;
            uint32_t scan_id = static_cast<uint32_t>(key & 0xFFFFFFFF);
            uint32_t mz_bin = static_cast<uint32_t>(key >> 32);
            for (int dm = -1; dm <= 1; ++dm)
            {
              for (int ds = -1; ds <= 1; ++ds)
              {
                if (dm == 0 && ds == 0) continue;
                if (auto nkey = neighborKey(mz_bin, scan_id, dm, ds))
                {
                  if (grid_.contains(*nkey)) ++neighbors;
                }
              }
            }
            if (neighbors < min_support) continue;
          }
          denoised[key] = cell;
        }

        // Step 2: Gaussian smooth (sigma=1 bin, 5x5 support)
        static const double kernel[5][5] = {
          {0.003, 0.013, 0.022, 0.013, 0.003},
          {0.013, 0.059, 0.097, 0.059, 0.013},
          {0.022, 0.097, 0.159, 0.097, 0.022},
          {0.013, 0.059, 0.097, 0.059, 0.013},
          {0.003, 0.013, 0.022, 0.013, 0.003}
        };

        boost::unordered_flat_map<uint64_t, double> smoothed;
        smoothed.reserve(denoised.size());
        for (const auto& [key, cell] : denoised)
        {
          uint32_t scan_id = static_cast<uint32_t>(key & 0xFFFFFFFF);
          uint32_t mz_bin = static_cast<uint32_t>(key >> 32);
          double weighted_sum = 0.0;
          for (int dm = -2; dm <= 2; ++dm)
          {
            for (int ds = -2; ds <= 2; ++ds)
            {
              if (auto nkey = neighborKey(mz_bin, scan_id, dm, ds))
              {
                auto it = denoised.find(*nkey);
                if (it != denoised.end())
                {
                  weighted_sum += it->second.intensity_sum * kernel[dm + 2][ds + 2];
                }
              }
            }
          }
          smoothed[key] = weighted_sum;
        }

        // Step 3: Find local maxima in smoothed grid
        std::vector<uint64_t> maxima;
        for (const auto& [key, val] : smoothed)
        {
          uint32_t scan_id = static_cast<uint32_t>(key & 0xFFFFFFFF);
          uint32_t mz_bin = static_cast<uint32_t>(key >> 32);
          bool is_max = true;
          for (int dm = -1; dm <= 1 && is_max; ++dm)
          {
            for (int ds = -1; ds <= 1 && is_max; ++ds)
            {
              if (dm == 0 && ds == 0) continue;
              if (auto nkey = neighborKey(mz_bin, scan_id, dm, ds))
              {
                auto it = smoothed.find(*nkey);
                if (it != smoothed.end() && it->second > val) is_max = false;
              }
            }
          }
          if (is_max) maxima.push_back(key);
        }

        // Step 4: Centroid each maximum from original denoised cells within ±2 radius
        std::vector<OutputPeak> result;
        result.reserve(maxima.size());
        for (uint64_t max_key : maxima)
        {
          uint32_t center_scan = static_cast<uint32_t>(max_key & 0xFFFFFFFF);
          uint32_t center_mz_bin = static_cast<uint32_t>(max_key >> 32);

          double total_intensity = 0.0;
          double mz_weighted = 0.0;
          double scan_weighted = 0.0;

          for (int dm = -2; dm <= 2; ++dm)
          {
            for (int ds = -2; ds <= 2; ++ds)
            {
              if (auto nkey = neighborKey(center_mz_bin, center_scan, dm, ds))
              {
                auto it = denoised.find(*nkey);
                if (it != denoised.end())
                {
                  double int_val = it->second.intensity_sum;
                  double mz_val = it->second.mz_weighted_sum / it->second.intensity_sum;
                  total_intensity += int_val;
                  mz_weighted += mz_val * int_val;
                  scan_weighted += static_cast<double>(static_cast<uint32_t>(*nkey & 0xFFFFFFFF)) * int_val;
                }
              }
            }
          }

          double centroid_mz = mz_weighted / total_intensity;
          uint32_t centroid_scan = static_cast<uint32_t>(std::round(scan_weighted / total_intensity));
          result.push_back({centroid_mz, total_intensity, centroid_scan});
        }

        std::sort(result.begin(), result.end(),
          [](const OutputPeak& a, const OutputPeak& b) { return a.mz < b.mz; });
        return result;
      }

      /// Clear grid for reuse
      void clear() { grid_.clear(); }

      /// Pre-reserve bucket space for N cells. Call once before a hot loop
      /// to avoid rehash cascades. Safe to over-allocate — clear() preserves
      /// the bucket array across center frames.
      void reserve(size_t n) { grid_.reserve(n); }

    private:
      double mz_bin_width_;
      struct Cell
      {
        double intensity_sum = 0.0;
        double mz_weighted_sum = 0.0;
      };
      boost::unordered_flat_map<uint64_t, Cell> grid_;
    };

    // Fill a FrameBuffers struct from FrameAggregator output peaks. Converts
    // each peak's scan_id to inverse ion mobility (1/K0) via the handle's
    // converter using @p center_frame_id as the calibration reference. Used
    // by the sites that consume aggregator output: loadAggregatedMS1Spectrum
    // and the DIA-MS2 aggregated hill path.
    static void aggregatorPeaksToBuffers(
        const std::vector<FrameAggregator::OutputPeak>& peaks,
        TimsDataHandle& handle,
        uint32_t center_frame_id,
        FrameBuffers& out)
    {
      const size_t n = peaks.size();
      out.resize(n);
      for (size_t i = 0; i < n; ++i)
      {
        out.mz[i]        = peaks[i].mz;
        out.intensity[i] = peaks[i].intensity;
        double im_val = 0.0;
        handle.scan2inv_ion_mobility_converter->convert(
          center_frame_id, &im_val, &peaks[i].scan_id, 1);
        out.im[i]        = im_val;
        out.scan_ids[i]  = peaks[i].scan_id;
      }
    }

    // SWATH window descriptor
    struct DIAWindow
    {
      int window_group;
      double mz_center;
      double mz_width;
      double im_lower;  // 1/K0 lower bound
      double im_upper;  // 1/K0 upper bound
      uint32_t scan_begin;  // raw scan index lower bound (for grid-based IM filtering)
      uint32_t scan_end;    // raw scan index upper bound
    };

    // Read DIA SWATH windows from SQL, converting scan bounds to IM
    std::vector<DIAWindow> readDIAWindows(SQLite::Database& db,
                                          Scan2InvIonMobilityConverter& im_converter)
    {
      std::vector<DIAWindow> windows;

      // Try newer DiaFrameMsMsWindows table first
      bool use_new_table = false;
      try
      {
        SQLite::Statement check(db, "SELECT COUNT(*) FROM DiaFrameMsMsWindows");
        if (check.executeStep() && check.getColumn(0).getInt() > 0)
          use_new_table = true;
      }
      catch (const SQLite::Exception&) {}

      if (use_new_table)
      {
        SQLite::Statement q(db,
          "SELECT WindowGroup, ScanNumBegin, ScanNumEnd, IsolationMz, IsolationWidth "
          "FROM DiaFrameMsMsWindows ORDER BY WindowGroup, ScanNumBegin");

        while (q.executeStep())
        {
          DIAWindow w;
          w.window_group = q.getColumn(0).getInt();
          uint32_t scan_begin = static_cast<uint32_t>(q.getColumn(1).getInt());
          uint32_t scan_end   = static_cast<uint32_t>(q.getColumn(2).getInt());
          w.scan_begin = scan_begin;
          w.scan_end = scan_end;
          w.mz_center = q.getColumn(3).getDouble();
          w.mz_width  = q.getColumn(4).getDouble();

          // Convert scan bounds to 1/K0 (frame_id=1 is used as reference; linear model is frame-independent)
          double im_begin = 0.0, im_end = 0.0;
          im_converter.convert(1, &im_begin, &scan_begin, 1);
          im_converter.convert(1, &im_end, &scan_end, 1);
          w.im_lower = std::min(im_begin, im_end);
          w.im_upper = std::max(im_begin, im_end);

          windows.push_back(w);
        }
      }
      else
      {
        // Fallback: DiaFrameMsMsInfo (older format, may have per-frame entries)
        // Deduplicate by (IsolationMz, IsolationWidth, ScanNumBegin, ScanNumEnd)
        SQLite::Statement q(db,
          "SELECT DISTINCT ScanNumBegin, ScanNumEnd, IsolationMz, IsolationWidth "
          "FROM DiaFrameMsMsInfo ORDER BY IsolationMz, ScanNumBegin");

        int group_id = 0;
        while (q.executeStep())
        {
          DIAWindow w;
          w.window_group = group_id++;
          uint32_t scan_begin = static_cast<uint32_t>(q.getColumn(0).getInt());
          uint32_t scan_end   = static_cast<uint32_t>(q.getColumn(1).getInt());
          w.scan_begin = scan_begin;
          w.scan_end = scan_end;
          w.mz_center = q.getColumn(2).getDouble();
          w.mz_width  = q.getColumn(3).getDouble();

          double im_begin = 0.0, im_end = 0.0;
          im_converter.convert(1, &im_begin, &scan_begin, 1);
          im_converter.convert(1, &im_end, &scan_end, 1);
          w.im_lower = std::min(im_begin, im_end);
          w.im_upper = std::max(im_begin, im_end);

          windows.push_back(w);
        }
      }

      return windows;
    }

    // Synchro-PASEF (diagonal-PASEF) moves the quadrupole along with the ion mobility scan, so analysis.tdf lists an
    // isolation window for every scan step (927 windows of one scan per frame in PXD037766). The DIA loaders make
    // every window an MS2 spectrum of its own, which is right for diaPASEF, whose windows span dozens to hundreds of
    // scans, but gives a flood of spectra with a few peaks each here.
    void warnIfSynchroPASEF(const std::vector<DIAWindow>& windows)
    {
      constexpr uint32_t min_scans = 10;
      const Size narrow = std::count_if(windows.begin(), windows.end(), [](const DIAWindow& w)
        { return w.scan_end < w.scan_begin + min_scans; });
      if (narrow * 2 <= windows.size()) return;
      OPENMS_LOG_WARN << "Warning: " << narrow << " of the " << windows.size() << " DIA isolation windows span fewer than "
                      << min_scans << " scans: the quadrupole moves along with the ion mobility scan, as in synchro-PASEF "
                      << "(diagonal-PASEF). This acquisition type is not supported. Every window becomes an MS2 spectrum "
                      << "of its own, so the MS2 data is split into very many spectra of a few peaks each." << std::endl;
    }

    // Build frame_id -> WindowGroup mapping from SQL.
    // Returns map<window_group, vector<frame_id>> sorted by frame_id within each group.
    // Frames that DiaFrameMsMsInfo lists but the Frames table lacks (an incomplete or edited analysis.tdf) are left
    // out with a warning, as the DDA loader skips the PASEF entries of missing frames.
    std::map<int, std::vector<uint32_t>> readFrameToWindowGroupMapping(
      SQLite::Database& db,
      const std::vector<DIAWindow>& windows,
      const TimsDataHandle& handle)
    {
      std::map<int, std::vector<uint32_t>> mapping;
      std::set<uint32_t> missing_frames;

      // Try DiaFrameMsMsInfo with WindowGroup column first (newer format)
      bool has_window_group_column = false;
      try
      {
        SQLite::Statement check(db,
          "SELECT WindowGroup FROM DiaFrameMsMsInfo LIMIT 1");
        if (check.executeStep()) has_window_group_column = true;
      }
      catch (const SQLite::Exception&) {}

      if (has_window_group_column)
      {
        SQLite::Statement q(db,
          "SELECT DISTINCT Frame, WindowGroup FROM DiaFrameMsMsInfo ORDER BY Frame");
        while (q.executeStep())
        {
          uint32_t frame_id = static_cast<uint32_t>(q.getColumn(0).getInt());
          int group = q.getColumn(1).getInt();
          if (!handle.has_frame(frame_id))
          {
            missing_frames.insert(frame_id);
            continue;
          }
          mapping[group].push_back(frame_id);
        }
      }
      else
      {
        // Older format: DiaFrameMsMsInfo has (Frame, ScanNumBegin, ScanNumEnd, IsolationMz, IsolationWidth)
        // but no WindowGroup column. Match each frame's geometry to the synthetic group IDs
        // assigned by readDIAWindows().
        struct WindowKey
        {
          double mz; double width; uint32_t sb; uint32_t se;
          bool operator<(const WindowKey& o) const
          {
            if (mz != o.mz) return mz < o.mz;
            if (width != o.width) return width < o.width;
            if (sb != o.sb) return sb < o.sb;
            return se < o.se;
          }
        };
        std::map<WindowKey, int> key_to_group;
        for (const auto& w : windows)
        {
          key_to_group[{w.mz_center, w.mz_width, w.scan_begin, w.scan_end}] = w.window_group;
        }

        SQLite::Statement q(db,
          "SELECT Frame, IsolationMz, IsolationWidth, ScanNumBegin, ScanNumEnd "
          "FROM DiaFrameMsMsInfo ORDER BY Frame");
        while (q.executeStep())
        {
          uint32_t frame_id = static_cast<uint32_t>(q.getColumn(0).getInt());
          if (!handle.has_frame(frame_id))
          {
            missing_frames.insert(frame_id);
            continue;
          }
          WindowKey key{
            q.getColumn(1).getDouble(),
            q.getColumn(2).getDouble(),
            static_cast<uint32_t>(q.getColumn(3).getInt()),
            static_cast<uint32_t>(q.getColumn(4).getInt())
          };
          auto it = key_to_group.find(key);
          if (it != key_to_group.end())
          {
            auto& frames = mapping[it->second];
            if (frames.empty() || frames.back() != frame_id)
            {
              frames.push_back(frame_id);
            }
          }
        }
      }

      if (!missing_frames.empty())
      {
        OPENMS_LOG_WARN << "Warning: DiaFrameMsMsInfo lists " << missing_frames.size() << " frame(s) that the Frames table of "
                        << "analysis.tdf lacks (e.g. frame " << *missing_frames.begin() << "); they are skipped" << std::endl;
      }
      return mapping;
    }

    // DDA precursor info (joined from Precursors + PasefFrameMsMsInfo), or a PASEF window without a precursor
    struct DDAPrecursorInfo
    {
      int precursor_id;       // Precursors.Id, or for a window without a precursor a negative id of its own
      bool has_precursor = true; // false: a PasefFrameMsMsInfo row whose Precursor is NULL (see readDDAPrecursors())
      double monoisotopic_mz; // NaN if the acquisition software determined none (NULL), see selectedMZ()
      double largest_peak_mz; // m/z of the most intense peak of the precursor's isotope pattern (NaN if NULL)
      double scan_number;     // precursor position on the mobility axis, a fractional scan number (NaN if NULL)
      int parent_frame;       // the MS1 frame the precursor was selected in (-1 if NULL)
      int charge;
      double intensity;      // precursor intensity (may be NaN/NULL)
      uint32_t frame_id;
      uint32_t scan_begin;
      uint32_t scan_end;
      double isolation_mz;
      double isolation_width;
      double collision_energy; // eV, as stored (negative in negative mode)

      /// The selected ion m/z: the monoisotopic m/z, or for a precursor without one (its charge state could not be
      /// determined, so Charge is NULL as well) the m/z of its most intense peak, as Bruker's own and other readers
      /// (timsrust, alphatims) report it. 0 if neither is known. A window without a precursor has only its
      /// isolation m/z, the target of the acquisition list. (For a precursor, the isolation m/z is the centre of
      /// the quadrupole window, up to a few isotopes above the monoisotopic m/z, and is not used.)
      double selectedMZ() const
      {
        if (!has_precursor) return isolation_mz;
        if (std::isfinite(monoisotopic_mz) && monoisotopic_mz > 0.0) return monoisotopic_mz;
        if (std::isfinite(largest_peak_mz) && largest_peak_mz > 0.0) return largest_peak_mz;
        return 0.0;
      }
    };

    // The fragmentation mode of the run's PASEF MS/MS frames, if they record it: the property
    // MSMSAuto_FragmentationMode, whose values are "0:CID;1:ETD" (PropertyDefinitions.DisplayValueText). A frame has
    // the value of its FrameProperties, else that of its property group.
    // None if a frame has no value or the frames have more than one value.
    std::optional<Precursor::ActivationMethod> readFragmentationMode(SQLite::Database& db)
    {
      if (!db.tableExists("PasefFrameMsMsInfo") || !db.tableExists("PropertyDefinitions") || !db.tableExists("GroupProperties"))
      {
        return std::nullopt;
      }
      const std::string property = "(SELECT Id FROM PropertyDefinitions WHERE PermanentName = 'MSMSAuto_FragmentationMode')";
      const bool frame_properties = db.tableExists("FrameProperties");
      std::string sql = std::string("SELECT DISTINCT ") + (frame_properties ? "COALESCE(fp.Value, gp.Value)" : "gp.Value")
                        + " FROM (SELECT DISTINCT Frame FROM PasefFrameMsMsInfo) pasef"
                        " JOIN Frames f ON f.Id = pasef.Frame"
                        " LEFT JOIN GroupProperties gp ON gp.PropertyGroup = f.PropertyGroup AND gp.Property = " + property;
      if (frame_properties) sql += " LEFT JOIN FrameProperties fp ON fp.Frame = f.Id AND fp.Property = " + property;
      SQLite::Statement q(db, sql);
      std::optional<Precursor::ActivationMethod> mode;
      while (q.executeStep())
      {
        if (mode || !q.getColumn(0).isInteger()) return std::nullopt;
        switch (q.getColumn(0).getInt())
        {
          case 0: mode = Precursor::ActivationMethod::CID; break;
          case 1: mode = Precursor::ActivationMethod::ETD; break;
          default: return std::nullopt;
        }
      }
      return mode;
    }

    // Read the DDA precursors and the PASEF windows without a precursor from SQL. TDF data without PASEF MS/MS
    // frames, such as MS1-only MALDI runs, has no PasefFrameMsMsInfo table and gives none.
    //
    // Acquisitions of a fixed target list (SIMSEF, iprm-PASEF) leave the Precursors table empty: the Precursor of
    // their PasefFrameMsMsInfo rows is NULL. Each such row is a window of its own and becomes one MS2 spectrum: it
    // gets a negative precursor_id (-n, ..., -1 in the order of frame and scan), which no precursor has.
    std::vector<DDAPrecursorInfo> readDDAPrecursors(SQLite::Database& db)
    {
      std::vector<DDAPrecursorInfo> precursors;
      if (!db.tableExists("PasefFrameMsMsInfo")) return precursors;

      if (db.tableExists("Precursors"))
      {
        SQLite::Statement q(db,
          "SELECT p.Id, p.MonoisotopicMz, p.Charge, p.Intensity, "
          "       pfm.Frame, pfm.ScanNumBegin, pfm.ScanNumEnd, "
          "       pfm.IsolationMz, pfm.IsolationWidth, "
          "       p.LargestPeakMz, p.ScanNumber, p.Parent, pfm.CollisionEnergy "
          "FROM Precursors p "
          "JOIN PasefFrameMsMsInfo pfm ON p.Id = pfm.Precursor "
          "ORDER BY p.Id, pfm.Frame, pfm.ScanNumBegin");

        while (q.executeStep())
        {
          DDAPrecursorInfo info;
          info.precursor_id   = q.getColumn(0).getInt();
          // NULL columns read as 0 with getDouble(), which would become a precursor m/z of 0
          const auto nullable = [&q](int column) {
            return q.getColumn(column).isNull() ? std::numeric_limits<double>::quiet_NaN() : q.getColumn(column).getDouble();
          };
          info.monoisotopic_mz = nullable(1);
          info.charge          = q.getColumn(2).isNull() ? 0 : q.getColumn(2).getInt();
          info.intensity       = q.getColumn(3).isNull() ? std::numeric_limits<double>::quiet_NaN() : q.getColumn(3).getDouble();
          info.frame_id        = static_cast<uint32_t>(q.getColumn(4).getInt());
          info.scan_begin      = static_cast<uint32_t>(q.getColumn(5).getInt());
          info.scan_end        = static_cast<uint32_t>(q.getColumn(6).getInt());
          info.isolation_mz    = q.getColumn(7).getDouble();
          info.isolation_width = q.getColumn(8).getDouble();
          info.largest_peak_mz = nullable(9);
          info.scan_number     = nullable(10);
          info.parent_frame    = q.getColumn(11).isNull() ? -1 : q.getColumn(11).getInt();
          info.collision_energy = q.getColumn(12).getDouble();
          precursors.push_back(info);
        }
      }

      // The windows without a precursor: the precursor m/z is the isolation m/z (see selectedMZ()), the ion
      // mobility that of the isolated scans (see loadDDA_()). Nothing else is known about the precursor.
      SQLite::Statement targets(db,
        "SELECT Frame, ScanNumBegin, ScanNumEnd, IsolationMz, IsolationWidth, CollisionEnergy "
        "FROM PasefFrameMsMsInfo WHERE Precursor IS NULL "
        "ORDER BY Frame, ScanNumBegin");
      const size_t first_target = precursors.size();
      while (targets.executeStep())
      {
        DDAPrecursorInfo info;
        info.has_precursor   = false;
        info.monoisotopic_mz = std::numeric_limits<double>::quiet_NaN();
        info.largest_peak_mz = std::numeric_limits<double>::quiet_NaN();
        info.scan_number     = std::numeric_limits<double>::quiet_NaN();
        info.parent_frame    = -1;
        info.charge          = 0;
        info.intensity       = std::numeric_limits<double>::quiet_NaN();
        info.frame_id        = static_cast<uint32_t>(targets.getColumn(0).getInt());
        info.scan_begin      = static_cast<uint32_t>(targets.getColumn(1).getInt());
        info.scan_end        = static_cast<uint32_t>(targets.getColumn(2).getInt());
        info.isolation_mz    = targets.getColumn(3).getDouble();
        info.isolation_width = targets.getColumn(4).getDouble();
        info.collision_energy = targets.getColumn(5).getDouble();
        precursors.push_back(info);
      }
      const int num_targets = static_cast<int>(precursors.size() - first_target);
      for (int i = 0; i < num_targets; ++i)
      {
        precursors[first_target + i].precursor_id = i - num_targets;
      }

      return precursors;
    }

    // Moves the m/z the acquisition software measured for each DDA precursor (MonoisotopicMz, LargestPeakMz) from the
    // acquisition calibration @p acquisition into the calibration @p state of the peaks (Config::calibration_state_precursors):
    // m/z * state(t) / acquisition(t) at its TOF index t in its Parent frame (else the first PASEF frame of the precursor
    // that the handle has, for all its rows; a precursor without any is left alone, as the loader drops it). The
    // ratio changes slowly with t, so the integer index of inverse_convert() is enough (rounding error about 1e-3 ppm at
    // most up to m/z 2500, also where a state extrapolates steeply, and 0.02 ppm at m/z 100 with a state that moves
    // m/z 100 by 1,200 ppm); converting the index back
    // instead would round the m/z to the TOF grid (several ppm). The isolation m/z, a setting of the quadrupole, and
    // the windows without a precursor keep their stored values.
    void moveIntoCalibrationState(std::vector<DDAPrecursorInfo>& precursors, Tof2MzConverter& acquisition, TimsDataHandle& handle)
    {
      Tof2MzConverter& state = *handle.tof2mz_converter;
      // the first PASEF frame of each precursor that the handle has (readDDAPrecursors() orders the rows by frame)
      std::map<int, uint32_t> first_frame;
      for (const DDAPrecursorInfo& precursor : precursors)
      {
        if (precursor.has_precursor && handle.has_frame(precursor.frame_id)) first_frame.emplace(precursor.precursor_id, precursor.frame_id);
      }
      for (DDAPrecursorInfo& precursor : precursors)
      {
        if (!precursor.has_precursor) continue;
        uint32_t frame = 0;
        if (precursor.parent_frame > 0 && handle.has_frame(static_cast<uint32_t>(precursor.parent_frame)))
        {
          frame = static_cast<uint32_t>(precursor.parent_frame);
        }
        else if (const auto first = first_frame.find(precursor.precursor_id); first != first_frame.end())
        {
          frame = first->second;
        }
        else
        {
          continue;
        }
        for (double* mz : {&precursor.monoisotopic_mz, &precursor.largest_peak_mz})
        {
          if (!(std::isfinite(*mz) && *mz > 0.0)) continue;
          uint32_t tof = 0;
          acquisition.inverse_convert(frame, &tof, mz, 1);
          double acquisition_mz = 0.0, state_mz = 0.0;
          acquisition.convert(frame, &acquisition_mz, &tof, 1);
          state.convert(frame, &state_mz, &tof, 1);
          *mz *= state_mz / acquisition_mz;
        }
      }
    }

    // Frame count info for progress reporting
    struct FrameCounts
    {
      uint32_t total = 0;
      uint32_t ms1 = 0;
      uint32_t ms2 = 0;
    };

    FrameCounts readFrameCounts(SQLite::Database& db,
                                const BrukerTimsFile::Config& config)
    {
      FrameCounts counts;

      const std::string range_clause =
        " WHERE Id >= " + std::to_string(config.frame_id_min) +
        " AND Id <= " + std::to_string(config.frame_id_max);

      SQLite::Statement q_total(db, "SELECT COUNT(*) FROM Frames" + range_clause);
      if (q_total.executeStep())
        counts.total = static_cast<uint32_t>(q_total.getColumn(0).getInt());

      SQLite::Statement q_ms1(db,
        "SELECT COUNT(*) FROM Frames" + range_clause + " AND MsMsType = 0");
      if (q_ms1.executeStep())
        counts.ms1 = static_cast<uint32_t>(q_ms1.getColumn(0).getInt());

      // MS2 = everything that is not MS1 (MsMsType != 0)
      SQLite::Statement q_ms2(db,
        "SELECT COUNT(*) FROM Frames" + range_clause + " AND MsMsType != 0");
      if (q_ms2.executeStep())
        counts.ms2 = static_cast<uint32_t>(q_ms2.getColumn(0).getInt());

      return counts;
    }

    // Count MS2 spectra that loadDDA_ will emit under the active frame range:
    // one spectrum per distinct precursor that still has at least one
    // PasefFrameMsMsInfo row pointing at an in-range MS2 frame. With the
    // default range [0, UINT32_MAX] this reduces to "every distinct
    // precursor", matching the legacy behavior.
    uint32_t countDDAPrecursors(SQLite::Database& db,
                                const BrukerTimsFile::Config& config)
    {
      try
      {
        SQLite::Statement q(db,
          // each window without a precursor (Precursor NULL) is a spectrum of its own, see readDDAPrecursors()
          "SELECT COUNT(DISTINCT Precursor) + COUNT(*) - COUNT(Precursor) FROM PasefFrameMsMsInfo"
          " WHERE Frame >= " + std::to_string(config.frame_id_min) +
          " AND Frame <= " + std::to_string(config.frame_id_max));
        if (q.executeStep())
          return static_cast<uint32_t>(q.getColumn(0).getInt());
      }
      catch (const SQLite::Exception&) {}
      return 0;
    }

    // Config::rt_selects_spectra: the precursors in the frame_id range of @p config whose spectra lie in its retention
    // time range (the mean time of their frames, as loadDDA_() computes it), counted with a margin for rounding
    uint32_t countDDAPrecursorsInRTRange(SQLite::Database& db,
                                         const BrukerTimsFile::Config& config)
    {
      try
      {
        const double margin = 1e-6;
        SQLite::Statement q(db,
          "SELECT COUNT(*) FROM (SELECT SUM(f.Time) / COUNT(*) AS rt FROM PasefFrameMsMsInfo pfm"
          " LEFT JOIN Frames f ON f.Id = pfm.Frame"
          " WHERE pfm.Frame >= ? AND pfm.Frame <= ?"
          // each window without a precursor (Precursor NULL) is a spectrum of its own, see readDDAPrecursors()
          " GROUP BY pfm.Precursor, CASE WHEN pfm.Precursor IS NULL THEN pfm.Frame END,"
          " CASE WHEN pfm.Precursor IS NULL THEN pfm.ScanNumBegin END)"
          " WHERE rt >= ? AND rt <= ?");
        q.bind(1, static_cast<int64_t>(config.frame_id_min));
        q.bind(2, static_cast<int64_t>(config.frame_id_max));
        q.bind(3, config.rt_min_sec - margin);
        q.bind(4, std::isfinite(config.rt_max_sec) ? config.rt_max_sec + margin : std::numeric_limits<double>::max());
        if (q.executeStep())
          return static_cast<uint32_t>(q.getColumn(0).getInt());
      }
      catch (const SQLite::Exception&) {}
      return countDDAPrecursors(db, config);
    }

  } // anonymous namespace

  // Map OpenMS PressureCompensation enum to opentims pressure_compensation_strategy
  static pressure_compensation_strategy mapPressureCompensation(
    BrukerTimsFile::Config::PressureCompensation pc)
  {
    switch (pc)
    {
      case BrukerTimsFile::Config::PressureCompensation::GLOBAL:
        return AnalyisGlobalPressureCompensation;
      case BrukerTimsFile::Config::PressureCompensation::PER_FRAME:
        return PerFramePressureCompensationWithMissingReference;
      default:
        return NoPressureCompensation;
    }
  }

  // =====================================================================
  // Zipped .d directories ('.d.zip')
  // =====================================================================
  // opentims only opens directories, so a '.d.zip' archive is unpacked into a temporary
  // directory that exists as long as this struct.
  BrukerTimsFile::DataFormat BrukerTimsFile::detectFormat(const std::string& path)
  {
    bool tdf = false, tsf = false, baf = false;
    const auto note = [&](const std::string& file_name)
    {
      if (file_name == "analysis.tdf" || file_name == "analysis.tdf_bin") tdf = true;
      else if (file_name == "analysis.tsf" || file_name == "analysis.tsf_bin") tsf = true;
      else if (file_name == "analysis.baf") baf = true;
    };

    // The error_code overloads: a directory that cannot be searched, or a stale network mount, is no Bruker
    // data that can be read, and FileHandler::getType() relies on this not throwing
    std::error_code ec;
    const std::filesystem::path fs_path = to_path(path);
    if (std::filesystem::is_directory(fs_path, ec))
    {
      for (const char* file_name : {"analysis.tdf", "analysis.tdf_bin", "analysis.tsf", "analysis.tsf_bin", "analysis.baf"})
      {
        if (std::filesystem::exists(fs_path / file_name, ec)) note(file_name);
      }
    }
    else if (std::filesystem::exists(fs_path, ec) && StringUtils::hasSuffix(StringUtils::toLowered(path), ".zip"))
    {
      std::vector<std::string> entries;
      if (!ZipArchiveFile::listEntries(path, entries)) return DataFormat::UNREADABLE_ARCHIVE;
      // As unpack_() finds the data after extraction: files of a directory '*.d', nothing below '__MACOSX'
      for (const std::string& entry : entries)
      {
        const std::filesystem::path entry_path = to_path(entry);
        if (entry_path.parent_path().extension() != ".d") continue;
        if (std::find(entry_path.begin(), entry_path.end(), std::filesystem::path("__MACOSX")) != entry_path.end()) continue;
        note(from_path(entry_path.filename()));
      }
    }
    // TDF takes precedence over TSF, as in tryCreateMzCalibrationConverter() (keep the two in sync)
    return tdf ? DataFormat::TDF : tsf ? DataFormat::TSF : baf ? DataFormat::BAF : DataFormat::NONE;
  }

  // Throws for the formats that are recognized but cannot be read
  static void checkDataFormat(BrukerTimsFile::DataFormat format, const std::string& path)
  {
    if (format != BrukerTimsFile::DataFormat::BAF) return;
    throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path,
      "Bruker BAF data (analysis.baf) is not supported. Only Bruker timsTOF data can be read: a .d directory with "
      "analysis.tdf and analysis.tdf_bin (TDF, with ion mobility) or with analysis.tsf and analysis.tsf_bin (TSF, "
      "without ion mobility). Convert the run to mzML with another tool first");
  }

  // The name of the SQLite file of data in @p format: analysis.tsf for TSF data, analysis.tdf otherwise
  static std::string analysisDatabaseName(BrukerTimsFile::DataFormat format)
  {
    using DataFormat = BrukerTimsFile::DataFormat;
    switch (format) // every format listed (no default): -Wswitch flags a new one here
    {
      case DataFormat::TSF:
        return "analysis.tsf";
      case DataFormat::TDF:
      case DataFormat::BAF:                // not read yet (checkDataFormat() rejects it): its file goes here then
      case DataFormat::NONE:               // the callers report the missing analysis.tdf
      case DataFormat::UNREADABLE_ARCHIVE:
        return "analysis.tdf";
    }
    throw Exception::NotImplemented(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION); // a format not listed above
  }

  // The SQLite file of the .d directory @p d_path (see analysisDatabaseName())
  static std::string analysisDatabase(const std::string& d_path)
  {
    return d_path + "/" + analysisDatabaseName(BrukerTimsFile::detectFormat(d_path));
  }

  void BrukerTimsFile::checkDataFormat(const std::string& path)
  {
    OpenMS::checkDataFormat(detectFormat(path), path);
  }

  // opentims decodes zstd-compressed frames only. Its own error for other data ends up as "the file ... is not
  // readable for the current user", so this is checked before it gets the directory.
  static void checkCompression(const std::string& d_path)
  {
    std::string compression;
    try
    {
      SQLite::Database db(d_path + "/analysis.tdf", SQLite::OPEN_READONLY);
      SQLite::Statement query(db, "SELECT Value FROM GlobalMetadata WHERE Key = 'TimsCompressionType'");
      if (query.executeStep()) compression = query.getColumn(0).getString();
    }
    catch (const std::exception&)
    {
      return; // no analysis.tdf that can be queried: opentims reports that
    }
    if (compression.empty() || std::atoi(compression.c_str()) == 2) return;
    throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, d_path,
      "Bruker TDF data with TimsCompressionType " + compression + " is not supported. Only zstd-compressed frames "
      "(TimsCompressionType 2) can be read, which timsTOF acquisition software has written since 2018");
  }

  // opentims reads every frame at its offset into analysis.tdf_bin (Frames.TimsId) without comparing it with the size of
  // the file, so a frame that lies (partly) beyond the end of the file crashes the program. That happens with a file that
  // was not completely copied or uploaded, or that the acquisition is still writing. The frames are stored one after the
  // other, so the file is complete if the frame with the largest offset ends in it; the first number of the header of a
  // frame is its size in bytes (header included). Checked before opentims gets the directory. The same holds for the
  // frames of TSF data in analysis.tsf_bin, which are checked before the first is read.
  static void checkFrameOffsets(const std::string& d_path)
  {
    const std::string db_path = analysisDatabase(d_path);
    const std::string bin_path = db_path + "_bin";
    const std::string db_name = File::basename(db_path), bin_name = db_name + "_bin";
    std::error_code ec;
    const std::uintmax_t bin_size = std::filesystem::file_size(to_path(bin_path), ec);
    if (ec) return; // no analysis.tdf_bin: opentims reports that

    int64_t first_frame = 0, first_offset = 0, last_frame = 0, last_offset = 0;
    try
    {
      SQLite::Database db(db_path, SQLite::OPEN_READONLY);
      SQLite::Statement first(db, "SELECT Id, TimsId FROM Frames WHERE TimsId IS NOT NULL ORDER BY TimsId LIMIT 1");
      if (!first.executeStep()) return; // no frames
      first_frame = first.getColumn(0).getInt64();
      first_offset = first.getColumn(1).getInt64();
      SQLite::Statement last(db, "SELECT Id, TimsId FROM Frames WHERE TimsId IS NOT NULL ORDER BY TimsId DESC LIMIT 1");
      last.executeStep();
      last_frame = last.getColumn(0).getInt64();
      last_offset = last.getColumn(1).getInt64();
    }
    catch (const std::exception&)
    {
      return; // no analysis.tdf or Frames table that can be queried: opentims reports that
    }

    if (first_offset < 0)
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, d_path,
        db_name + " is corrupt: frame " + std::to_string(first_frame) + " has a negative offset ("
        + std::to_string(first_offset) + ") into " + bin_name);
    }

    const uint64_t header_size = 8; // frame size and number of scans (TSF: line spectrum size), two little-endian uint32
    uint64_t last_end = static_cast<uint64_t>(last_offset) + header_size;
    if (last_end <= bin_size)
    {
      std::ifstream bin(to_path(bin_path), std::ios::binary);
      unsigned char size_bytes[4] = {0, 0, 0, 0};
      bin.seekg(static_cast<std::streamoff>(last_offset));
      bin.read(reinterpret_cast<char*>(size_bytes), sizeof(size_bytes));
      if (!bin) return; // could not be read here: opentims reports that
      const uint32_t frame_size = static_cast<uint32_t>(size_bytes[0]) | (static_cast<uint32_t>(size_bytes[1]) << 8)
                                  | (static_cast<uint32_t>(size_bytes[2]) << 16) | (static_cast<uint32_t>(size_bytes[3]) << 24);
      if (frame_size < header_size)
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, d_path,
          bin_name + " is corrupt: frame " + std::to_string(last_frame) + " at byte " + std::to_string(last_offset)
          + " has a size of " + std::to_string(frame_size) + " bytes, less than its header");
      }
      last_end = static_cast<uint64_t>(last_offset) + frame_size;
    }
    if (last_end <= bin_size) return;
    throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, d_path,
      bin_name + " is incomplete: it has " + std::to_string(bin_size) + " bytes, but frame " + std::to_string(last_frame)
      + " takes bytes " + std::to_string(last_offset) + " to " + std::to_string(last_end) + ". The file was not completely "
      "copied or uploaded, or the acquisition was still writing it");
  }

  // Rejects a Frames table that has an id not stored as an integer or an id in more than one row, which is possible
  // only for a table created without Bruker's "Id INTEGER PRIMARY KEY": the loaders read an id as an integer (text
  // '1' and '01' both as 1), and opentims keeps one row per id, so spectra and table rows would not match. Also rejects
  // an id that is negative or above INT_MAX, as BrukerTimsImagingReader does: opentims and TSFRun read the ids as
  // unsigned 32-bit numbers, and the frame loops run from the smallest to the largest id. Called by the loaders and by
  // BrukerTimsImagingReader before they read frames. If Id is the rowid of Frames (the only primary-key column, with no
  // primary-key index, as for "Id INTEGER PRIMARY KEY"), its values are unique integers and only its smallest and largest
  // value are looked up in the key, without a scan of the table. @p path is the path named in the message: for TSF data
  // the path the caller gave, for TDF data the directory that openTimsDataHandle() opens (for a '.d.zip' the temporary
  // directory it was unpacked into), as in the messages of checkFrameOffsets() and checkCompression().
  static void checkDistinctFrameIds(const std::string& path, const std::string& d_path)
  {
    int64_t extra_rows = 0, not_integer = 0, min_id = 0, max_id = 0;
    try
    {
      SQLite::Database db(analysisDatabase(d_path), SQLite::OPEN_READONLY);
      SQLite::Statement id_is_rowid(db,
        "SELECT (SELECT MAX(pk) = 1 AND SUM(pk = 1 AND name = 'Id') = 1 FROM pragma_table_info('Frames')) "
        "AND NOT EXISTS (SELECT 1 FROM pragma_index_list('Frames') WHERE origin = 'pk')");
      const bool rowid = id_is_rowid.executeStep() && id_is_rowid.getColumn(0).getInt() == 1;
      // one MIN or MAX per SELECT: SQLite looks up only such a query in the key
      SQLite::Statement query(db, rowid ? "SELECT (SELECT MIN(Id) FROM Frames), (SELECT MAX(Id) FROM Frames), 0, 0"
        : "SELECT MIN(Id), MAX(Id), COUNT(Id) - COUNT(DISTINCT Id), SUM(typeof(Id) <> 'integer') FROM Frames");
      if (query.executeStep())
      {
        min_id = query.getColumn(0).getInt64(); // 0 for no frames
        max_id = query.getColumn(1).getInt64();
        extra_rows = query.getColumn(2).getInt64();
        not_integer = query.getColumn(3).getInt64();
      }
    }
    catch (const std::exception&)
    {
      return; // no analysis database or Frames table that can be queried: reported where the data is opened
    }
    if (not_integer > 0)
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path,
        "a Frames.Id is not stored as an integer (number of such rows: " + std::to_string(not_integer) + ")");
    }
    if (min_id < 0 || max_id > std::numeric_limits<Int>::max())
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path,
        "Frames.Id ranges from " + std::to_string(min_id) + " to " + std::to_string(max_id) + ", outside the supported range 0 to "
        + std::to_string(std::numeric_limits<Int>::max()));
    }
    if (extra_rows == 0) return;
    throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path,
      "Frames.Id has duplicate values (number of rows beyond the distinct ids: " + std::to_string(extra_rows) + ")");
  }

  // MALDI imaging runs (GlobalMetadata MaldiApplicationType "Imaging") are read by BrukerTimsImagingFile, which keeps
  // the pixel position of every frame. Read as DDA or DIA data here, they would lose them (and an MS1-only run would
  // pass for an LC run without precursors), so they are rejected; export mode FRAME, which BrukerTimsImagingFile uses,
  // reads them as frames. @p path is the path the caller gave, @p d_path the .d directory (unpacked from a .d.zip).
  static void rejectMaldiImaging(const std::string& path, const std::string& d_path)
  {
    std::string application_type;
    try
    {
      SQLite::Database db(analysisDatabase(d_path), SQLite::OPEN_READONLY);
      if (!db.tableExists("GlobalMetadata")) return;
      SQLite::Statement query(db, "SELECT Value FROM GlobalMetadata WHERE Key = 'MaldiApplicationType'");
      if (query.executeStep()) application_type = query.getColumn(0).getString();
    }
    catch (const std::exception&)
    {
      return; // no analysis.tdf that can be queried: opentims reports that
    }
    if (application_type != "Imaging") return;
    throw Exception::InvalidFileType(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path,
      "Bruker MALDI imaging .d is a mass spectrometry imaging format: read as DDA or DIA data, its spectra would lose "
      "their pixel positions. Load it with BrukerTimsImagingFile (FileHandler::loadImagingExperiment) into an "
      "MSImagingExperiment, or read its frames with export mode FRAME");
  }

  // An exception that the consumer of transform() or loadDIAStreaming() threw, on its way through the reader to the
  // public read function, which rethrows it as it was (see rethrowAsParseError())
  struct ConsumerError
  {
    std::exception_ptr error;
  };

  // Runs a call of the consumer of transform() or loadDIAStreaming(). Its exceptions leave the reader as they are: they
  // tell what went wrong in the consumer (e.g. a Python callback that raised), not in the data.
  template <typename Call>
  static void callConsumer(Call&& call)
  {
    try
    {
      call();
    }
    catch (...)
    {
      throw ConsumerError{std::current_exception()};
    }
  }

  // Runs one of the public read functions on @p path. Errors in the data leave the reader as OpenMS exceptions (the
  // TOPP tools catch those only, so any other exception would end the program): an analysis.tdf that lacks a table or
  // column a query needs, and frames that opentims cannot decode (e.g. corrupt zstd data in analysis.tdf_bin), are
  // reported as ParseError of @p path. Exceptions of the consumer (callConsumer()) and running out of memory say
  // nothing about the data and leave as they are.
  template <typename Function>
  static auto rethrowAsParseError(const std::string& path, Function&& function)
  {
    try
    {
      return function();
    }
    catch (const Exception::BaseException&)
    {
      throw;
    }
    catch (const ConsumerError& e)
    {
      std::rethrow_exception(e.error);
    }
    catch (const std::bad_alloc&)
    {
      throw;
    }
    catch (const SQLite::Exception& e)
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path,
        std::string("Cannot read analysis.tdf or analysis.tsf (SQLite: ") + e.what() + ")");
    }
    catch (const std::exception& e)
    {
      const bool tsf = BrukerTimsFile::detectFormat(path) == BrukerTimsFile::DataFormat::TSF;
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path,
        std::string(tsf ? "Cannot read the Bruker TSF data: " : "Cannot read the Bruker TDF data: ") + e.what());
    }
  }

  struct BrukerTimsFile::UnpackedArchive
  {
    std::string archive;          ///< the archive path as the caller gave it
    std::unique_ptr<TempDir> dir; ///< owns the extracted files
    std::string d_path;           ///< the (possibly nested) .d directory inside dir
  };

  std::shared_ptr<BrukerTimsFile::UnpackedArchive> BrukerTimsFile::unpack_(const std::string& path)
  {
    if (File::isDirectory(path) || !StringUtils::hasSuffix(StringUtils::toLowered(path), ".zip"))
    {
      return nullptr;
    }
    // Nothing is extracted if the list of entries shows that there is nothing to read. (An archive whose
    // entries cannot be listed goes on to unzipDirectory(), which says what is wrong with it.)
    const DataFormat format = detectFormat(path);
    OpenMS::checkDataFormat(format, path);
    if (format == DataFormat::NONE && File::exists(path))
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        path, "ZIP archive does not contain a .d directory with analysis.tdf or analysis.tsf");
    }
    auto unpacked = std::make_shared<UnpackedArchive>();
    unpacked->archive = path;
    const std::string root = ZipArchiveFile::unzipDirectory(path, unpacked->dir);
    // Find the .d directory inside the extracted archive. It may be nested. The iteration order
    // is unspecified, and archives made on macOS also hold a __MACOSX/<name>.d with AppleDouble
    // files only, so take the shallowest .d that holds analysis.tdf or analysis.tdf_bin (as
    // FileHandler::getType() requires of a directory), and the first by name among equals.
    // For TSF data (no TDF data in the archive, see detectFormat()) the same with analysis.tsf or analysis.tsf_bin.
    const std::string db_name = analysisDatabaseName(format);
    std::filesystem::path found;
    int found_depth = std::numeric_limits<int>::max();
    for (auto it = std::filesystem::recursive_directory_iterator(to_path(root));
         it != std::filesystem::recursive_directory_iterator(); ++it)
    {
      if (!it->is_directory())
      {
        continue;
      }
      const std::filesystem::path& dir = it->path();
      if (dir.filename() == "__MACOSX")
      {
        it.disable_recursion_pending();
        continue;
      }
      std::error_code ec;
      if (dir.extension() == ".d"
          && (std::filesystem::exists(dir / to_path(db_name), ec) || std::filesystem::exists(dir / to_path(db_name + "_bin"), ec)))
      {
        it.disable_recursion_pending();
        if (it.depth() < found_depth || (it.depth() == found_depth && dir < found))
        {
          found = dir;
          found_depth = it.depth();
        }
      }
    }
    if (found.empty())
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        path, "ZIP archive does not contain a .d directory with analysis.tdf or analysis.tsf");
    }
    unpacked->d_path = from_path(found);
    return unpacked;
  }

  std::shared_ptr<BrukerTimsFile::UnpackedArchive> BrukerTimsFile::takeUnpacked_(const std::string& path)
  {
    std::shared_ptr<UnpackedArchive> kept;
    kept.swap(unpacked_);
    if (kept && kept->archive == path)
    {
      return kept;
    }
    kept.reset(); // free its disk space before unpacking another archive
    return unpack_(path);
  }

  // =====================================================================
  // Helper: open TimsDataHandle with tiered calibration strategy
  // =====================================================================
  using Config = BrukerTimsFile::Config;

  /// Bruker attribution required by the TDF-SDK licence (section 4.4) wherever the SDK is used.
  static const char* const BRUKER_SDK_ATTRIBUTION =
    "This software uses Software software. Copyright \xC2\xA9 2019 by Bruker Daltonik GmbH. All rights reserved.";

  /// The calibration state of calibration.sqlite to apply (Config::calibration_state) and whether the Bruker SDK, which
  /// applies the latest state, gives the same calibration
  struct CalibrationStateChoice
  {
    uint32_t id = 0;            ///< CalibrationState Id; 0: the acquisition calibration
    bool sdk_gives_it = true;   ///< false: the SDK must not be used
    std::string description;    ///< what was requested, for the log
    bool explicit_id = false;   ///< the Id was requested explicitly (N > 0): no fallback to the acquisition calibration
    std::string source;         ///< CalibrationState.Source of the state (id > 0), e.g. "timsTOF" (online lock mass)
    std::string label;          ///< the state applied (id > 0), e.g. "calibration state 2 (DataAnalysis)", for the output
    std::string sdk_label = "Bruker SDK (acquisition calibration)"; ///< what the SDK applies, for the output
  };

  /// Records the calibration of m/z (@p mz) and 1/K0 (@p im) as the meta values bruker_mz_calibration and
  /// bruker_im_calibration of @p settings (mzML keeps them as userParams of its run). An empty @p im (TSF data) removes
  /// the 1/K0 value that settings of another run may hold; so is bruker_precursor_mz_calibration, which load() and
  /// transform() set for data read as DDA data.
  static void recordCalibration(ExperimentalSettings& settings, const std::string& mz, const std::string& im)
  {
    settings.removeMetaValue("bruker_precursor_mz_calibration");
    settings.setMetaValue("bruker_mz_calibration", mz);
    if (im.empty())
    {
      settings.removeMetaValue("bruker_im_calibration");
    }
    else
    {
      settings.setMetaValue("bruker_im_calibration", im);
    }
  }

  /// Resolves Config::calibration_state @p requested for the .d directory @p d_path and logs the states of the run.
  /// With @p requested = 0, calibration.sqlite is read only to tell whether the Bruker SDK, which applies the latest
  /// state, gives the acquisition calibration as well (a run without states). @p requested is -1, 0 or an Id: the
  /// overload for a Config below, the only caller, rejects other values.
  /// @throws Exception::InvalidParameter for a state @p requested > 0 that cannot be applied: the run does not have it,
  /// it has no frame calibrations, calibration.sqlite cannot be read, or calibration.sqlite-wal holds changes
  static CalibrationStateChoice chooseCalibrationState(const std::string& d_path, int requested)
  {
    // an explicitly requested state that cannot be applied is an error, not a silent fallback
    const auto not_applicable = [&d_path, requested](const std::string& reason)
    {
      return Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "calibration_state " + std::to_string(requested) + " requested, but " + reason
        + " (calibration_state 0 selects the acquisition calibration)");
    };
    CalibrationStateChoice choice;
    choice.explicit_id = requested > 0;
    choice.description = requested == 0 ? "the acquisition calibration"
                                        : requested == -1 ? "the latest calibration state"
                                                          : "calibration state " + std::to_string(requested);
    const std::filesystem::path file = to_path(d_path) / "calibration.sqlite";
    std::error_code ec;
    if (!std::filesystem::is_regular_file(file, ec))
    {
      if (requested > 0) throw not_applicable("'" + d_path + "' has no calibration.sqlite");
      return choice; // no states: the SDK gives the acquisition calibration as well
    }
    // until the states are read: the SDK applies the latest state, which may differ from what is requested
    choice.sdk_gives_it = requested == -1;

    // Changes in calibration.sqlite-wal cannot be read without writing to the .d directory: they could hold the latest state
    if (calibrationSqliteWalNotEmpty(d_path))
    {
      const std::string reason = "calibration.sqlite-wal of '" + d_path + "' holds changes that are not merged into "
                                 "calibration.sqlite, which cannot be read without writing to the .d directory (opening "
                                 "and closing the run in Bruker software merges them)";
      if (requested > 0) throw not_applicable(reason);
      if (requested == -1)
      {
        OPENMS_LOG_WARN << "Calibration states: " << reason << "; using the acquisition calibration, unless the Bruker "
                           "SDK is used, which applies the latest calibration state itself" << std::endl;
      }
      choice.sdk_label = "Bruker SDK (latest calibration state, if any)";
      return choice; // 0: whether the run has states cannot be told either, so the SDK stays unused
    }

    struct State
    {
      uint32_t id;
      std::string source, date_time;
      bool has_frame_calibrators;
    };
    std::vector<State> states;
    try
    {
      SQLite::Database db(calibrationSqliteUri(d_path), SQLite::OPEN_READONLY | SQLite::OPEN_URI);
      SQLite::Statement q(db, "SELECT Id, Source, DateTime, HasFrameCalibrators FROM CalibrationState ORDER BY Id");
      while (q.executeStep())
      {
        states.push_back({static_cast<uint32_t>(q.getColumn(0).getInt()), q.getColumn(1).getString(),
                          q.getColumn(2).getString(), q.getColumn(3).getInt() != 0});
      }
    }
    catch (const SQLite::Exception& e)
    {
      const std::string reason = "calibration.sqlite of '" + d_path + "' cannot be read (" + e.what() + ")";
      if (requested > 0) throw not_applicable(reason);
      if (requested == -1)
      {
        OPENMS_LOG_WARN << "Calibration states: " << reason << "; using the acquisition calibration, unless the Bruker "
                           "SDK is used, which applies the latest calibration state itself" << std::endl;
      }
      choice.sdk_label = "Bruker SDK (latest calibration state, if any)";
      return choice;
    }

    std::string listed;
    for (const State& state : states)
    {
      listed += (listed.empty() ? "" : ", ") + std::to_string(state.id) + " (" + state.source + ", " + state.date_time + ")";
    }
    if (states.empty())
    {
      if (requested > 0) throw not_applicable("the calibration.sqlite of '" + d_path + "' has no calibration states");
      choice.sdk_gives_it = true; // the SDK gives the acquisition calibration as well
      return choice;
    }
    OPENMS_LOG_INFO << "Calibration states in calibration.sqlite: " << listed << std::endl;
    const auto label = [](const State& state)
    {
      return "calibration state " + std::to_string(state.id) + " (" + state.source + ")";
    };
    choice.sdk_label = "Bruker SDK (latest " + label(states.back()) + ")";
    if (requested == 0) return choice; // the run has states: the SDK would apply the latest one

    const uint32_t latest = states.back().id;
    const uint32_t id = requested == -1 ? latest : static_cast<uint32_t>(requested);
    const auto chosen = std::find_if(states.begin(), states.end(), [id](const State& s) { return s.id == id; });
    if (chosen == states.end())
    {
      throw not_applicable("the calibration states of '" + d_path + "' are: " + listed);
    }
    choice.sdk_gives_it = id == latest;
    if (!chosen->has_frame_calibrators)
    {
      if (requested > 0)
      {
        throw not_applicable("calibration state " + std::to_string(id) + " has no frame calibrations "
                             "(HasFrameCalibrators = 0), which OpenMS does not support");
      }
      OPENMS_LOG_WARN << "Calibration state " << id << " has no frame calibrations (HasFrameCalibrators = 0), which "
                      << "OpenMS does not support; using the acquisition calibration (the Bruker SDK, if used, applies "
                      << "this state)" << std::endl;
      return choice;
    }
    choice.id = id;
    choice.source = chosen->source;
    choice.label = label(*chosen);
    return choice;
  }

  /// chooseCalibrationState() for the tims_calibration_strategy of @p config: LINEAR reads no calibration state.
  /// @throws Exception::InvalidParameter for a value below -1 or an explicit Id (N > 0) with LINEAR, and as
  /// chooseCalibrationState()
  static CalibrationStateChoice chooseCalibrationState(const std::string& d_path, const Config& config)
  {
    if (config.calibration_state < -1)
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "calibration_state must be -1 (latest), 0 (acquisition calibration) or a CalibrationState Id, not "
        + std::to_string(config.calibration_state));
    }
    if (config.tims_calibration_strategy != Config::TimsCalibrationStrategy::LINEAR)
    {
      return chooseCalibrationState(d_path, config.calibration_state);
    }
    if (config.calibration_state > 0)
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "calibration_state " + std::to_string(config.calibration_state) + " has no effect with tims_calibration_strategy "
        "LINEAR");
    }
    return CalibrationStateChoice();
  }

  /// The error for an explicitly requested calibration state @p state that cannot be used for @p axis ("m/z" or "1/K0"):
  /// the warning of the converter factory before it gives the reason
  static Exception::InvalidParameter stateNotUsable(const CalibrationStateChoice& state, const std::string& axis)
  {
    return Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
      "calibration_state " + std::to_string(state.id) + " requested, but calibration state " + std::to_string(state.id)
      + " cannot be used for " + axis + " (the warning above gives the reason; calibration_state 0 selects the "
      "acquisition calibration)");
  }

  /// Opens the TDF data in @p path with the converters @p config selects, and records the calibration of each axis in
  /// @p settings, if given (recordCalibration()). @p mz_state_source, if given: set to the CalibrationState.Source of the
  /// calibration state m/z uses, through OpenMS's model or the Bruker SDK ("unknown" if the SDK applies the latest state
  /// of states that could not be read), else to "" (see precursorAcquisitionMz())
  static std::unique_ptr<TimsDataHandle> openTimsDataHandle(
    const std::string& path, const Config& config = Config(), ExperimentalSettings* settings = nullptr,
    std::string* mz_state_source = nullptr)
  {
    BrukerTimsFile::checkDataFormat(path);
    // load() and transform() read TSF data without opentims; the functions that get here for it read DIA-PASEF data
    if (BrukerTimsFile::detectFormat(path) == BrukerTimsFile::DataFormat::TSF)
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path,
        "Bruker TSF data (timsTOF without ion mobility) holds no DIA-PASEF data: read it with load() or transform()");
    }
    checkCompression(path);
    checkFrameOffsets(path);
    checkDistinctFrameIds(path, path);

    std::string path_string = path;

    // 1. Always create handle with linear converters (safe baseline)
    auto& tof_factory = OpenSourceTof2MzConverterFactory::instance();
    auto& im_factory = OpenSourceScan2ImConverterFactory::instance();

    // the file that opentims could not open, if it is missing (opentims maps analysis.tdf_bin first), else the folder
    const auto failed = [&path]()
    {
      for (const char* name : {"/analysis.tdf_bin", "/analysis.tdf"})
      {
        std::error_code ec; // a file that cannot be looked at is not called missing
        if (!std::filesystem::exists(to_path(path + name), ec) && !ec) return path + name;
      }
      return path;
    };
    std::unique_ptr<TimsDataHandle> handle;
    try
    {
      handle = std::make_unique<TimsDataHandle>(
        path_string, NoPressureCompensation, &tof_factory, &im_factory);
    }
    catch (const std::exception& e)
    {
      throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        failed() + " (opentims: " + std::string(e.what()) + ")");
    }
    catch (...)
    {
      throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        failed() + " (opentims: unknown error)");
    }

    using Strategy = Config::TimsCalibrationStrategy;
    auto strategy = config.tims_calibration_strategy;

    // Warn if pressure compensation requested without SDK strategy
    if (config.pressure_compensation != Config::PressureCompensation::NONE
        && strategy != Strategy::BRUKER_SDK
        && strategy != Strategy::AUTO)
    {
      OPENMS_LOG_WARN << "Pressure compensation requires BRUKER_SDK strategy, ignoring"
                      << std::endl;
    }

    // the calibration state of calibration.sqlite that replaces the calibration tables of analysis.tdf
    const CalibrationStateChoice state = chooseCalibrationState(path_string, config);
    // the calibration of each axis, for the output: set where a converter replaces the linear one of step 1
    const std::string linear = "acquisition (linear, GlobalMetadata)";
    std::string mz_calibration = linear, im_calibration = linear;
    const auto record = [&]
    {
      if (settings) recordCalibration(*settings, mz_calibration, im_calibration);
    };
    const auto set_mz_state_source = [mz_state_source](const std::string& source)
    {
      if (mz_state_source) *mz_state_source = source;
    };
    set_mz_state_source("");

    // m/z: use the MzCalibration table with per-frame temperature correction unless the
    // linear GlobalMetadata model was requested. An optional Bruker SDK (below) replaces it.
    bool mz_state_unusable = false; // the state cannot be used for m/z
    if (strategy != Strategy::LINEAR)
    {
      std::unique_ptr<Tof2MzConverter> mz_converter;
      if (state.id != 0)
      {
        mz_converter = tryCreateMzCalibrationConverter(path_string, state.id);
        mz_state_unusable = !mz_converter;
      }
      if (mz_converter)
      {
        mz_calibration = state.label;
        set_mz_state_source(state.source.empty() ? "unknown" : state.source);
      }
      else if ((mz_converter = tryCreateMzCalibrationConverter(path_string)))
      {
        mz_calibration = "acquisition (MzCalibration table)";
      }
      if (mz_converter)
      {
        handle->tof2mz_converter = std::move(mz_converter);
      }
      else
      {
        OPENMS_LOG_WARN << "TIMS m/z calibration: MzCalibration table not usable, using the linear "
                           "approximation from GlobalMetadata (errors of tens of ppm are possible)"
                        << std::endl;
      }
    }

    // 2. Try Bruker SDK (AUTO or BRUKER_SDK)
    if (strategy == Strategy::AUTO || strategy == Strategy::BRUKER_SDK)
    {
      std::string sdk_path = config.bruker_sdk_path;
      if (sdk_path.empty())
      {
        // as UTF-8: std::getenv() returns the ANSI code page on Windows
        if (const std::optional<std::string> env = PathUtils::getEnv("OPENMS_BRUKER_SDK_PATH")) sdk_path = *env;
      }

      if (!sdk_path.empty() && !state.sdk_gives_it)
      {
        if (strategy == Strategy::BRUKER_SDK)
        {
          throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
            "OpenMS opens the Bruker SDK with its latest calibration state only (through opentims, use_recalibrated_state "
            "= 1), but calibration_state requests " + state.description + " (use the AUTO strategy, or calibration_state -1)");
        }
        const std::string not_used = "Bruker SDK not used: calibration_state requests " + state.description
                                     + ", but the Bruker SDK applies only the latest calibration state or, opened without "
                                     "it, the acquisition calibration, never an older state, and OpenMS opens it with the "
                                     "latest state (through opentims, use_recalibrated_state = 1); m/z and 1/K0 come from "
                                     "OpenMS's calibration models instead";
        if (config.pressure_compensation != Config::PressureCompensation::NONE)
        {
          // checked on four MALDI runs: the TimsCalibration rows of their online lock mass states (Source timsTOF) equal
          // the acquisition calibration with the SDK's per-frame pressure compensation
          OPENMS_LOG_WARN << not_used << "; pressure compensation, which only the SDK applies, is not applied"
                          << (state.source == "timsTOF" ? " (calibration state " + std::to_string(state.id) + ", an online "
                              "lock mass state of timsControl, already contains the per-frame pressure compensation of 1/K0)"
                              : std::string()) << std::endl;
        }
        else
        {
          OPENMS_LOG_WARN << not_used << std::endl;
        }
      }
      else if (!sdk_path.empty())
      {
        try
        {
          auto pcs = mapPressureCompensation(config.pressure_compensation);
          // the SDK is the vendor reference for both m/z and 1/K0; only switch once both work
          auto tof2mz = BrukerTof2MzConverterFactory::instance(sdk_path).produce(*handle, pcs);
          auto scan2im = BrukerScan2InvIonMobilityConverterFactory::instance(sdk_path).produce(*handle, pcs);
          handle->tof2mz_converter = std::move(tof2mz);
          handle->scan2inv_ion_mobility_converter = std::move(scan2im);
          OPENMS_LOG_INFO << "TIMS calibration: Bruker SDK (m/z + 1/K0)"
                          << (pcs != NoPressureCompensation ? " (pressure_comp=on)" : "")
                          << " [" << sdk_path << "]" << std::endl;
          OPENMS_LOG_INFO << BRUKER_SDK_ATTRIBUTION << std::endl;
          mz_calibration = im_calibration = state.sdk_label;
          // the SDK applies the latest calibration state of a run that has (or may have) one
          if (state.sdk_label == CalibrationStateChoice().sdk_label) set_mz_state_source("");
          else set_mz_state_source(state.id != 0 && !state.source.empty() ? state.source : "unknown");
          record();
          return handle;
        }
        catch (const std::exception& e)
        {
          if (strategy == Strategy::BRUKER_SDK)
          {
            throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
              std::string("Bruker SDK failed: ") + e.what());
          }
          // the SDK is optional: say so visibly, then continue without it
          OPENMS_LOG_WARN << "Bruker SDK '" << sdk_path << "' could not be used (" << e.what()
                          << "); continuing without it (m/z and 1/K0 from OpenMS's calibration models)"
                          << std::endl;
        }
      }
      else if (strategy == Strategy::BRUKER_SDK)
      {
        throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "Bruker SDK path not set (use OPENMS_BRUKER_SDK_PATH or Config::bruker_sdk_path)");
      }
    }

    // an explicitly requested state that cannot be used for m/z is an error (the SDK, which applies it, returned above);
    // with -1, m/z falls back to the acquisition calibration
    if (mz_state_unusable)
    {
      if (state.explicit_id) throw stateNotUsable(state, "m/z");
      OPENMS_LOG_WARN << "Calibration state " << state.id << " cannot be used for m/z (the warning above gives the "
                      << "reason); m/z uses the acquisition calibration" << std::endl;
    }

    // 3. Try rational model from TimsCalibration table (AUTO or RATIONAL)
    if (strategy == Strategy::AUTO || strategy == Strategy::RATIONAL)
    {
      std::unique_ptr<Scan2InvIonMobilityConverter> converter;
      if (state.id != 0)
      {
        converter = tryCreateRationalConverter(path_string, state.id);
        if (!converter)
        {
          if (state.explicit_id) throw stateNotUsable(state, "1/K0");
          OPENMS_LOG_WARN << "Calibration state " << state.id << " cannot be used for 1/K0 (the warning above gives the "
                          << "reason); 1/K0 uses the acquisition calibration" << std::endl;
        }
      }
      if (converter)
      {
        im_calibration = state.label;
      }
      else if ((converter = tryCreateRationalConverter(path_string)))
      {
        im_calibration = "acquisition (TimsCalibration table)";
      }
      if (converter)
      {
        handle->scan2inv_ion_mobility_converter = std::move(converter);
        record();
        return handle;
      }
      else if (strategy == Strategy::RATIONAL)
      {
        throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "TimsCalibration table not found or unsupported in " + path);
      }
    }

    // 4. 1/K0 keeps the linear model of the handle (m/z was decided in step 1)
    if (strategy == Strategy::LINEAR)
    {
      OPENMS_LOG_INFO << "TIMS calibration: linear m/z and 1/K0 (GlobalMetadata)" << std::endl;
    }
    else
    {
      // The m/z axis logs its own fallback (step 1). With the usual calibration lines at debug level, name the axis.
      OPENMS_LOG_WARN << "TIMS 1/K0 calibration: TimsCalibration table not usable, using the linear model of "
                         "GlobalMetadata" << std::endl;
    }
    record();
    return handle;
  }

  /// The m/z converter of the acquisition calibration of @p d_path, with which loadDDA_() moves the DDA precursor m/z into
  /// the calibration of the peaks (Config::calibration_state_precursors), if m/z uses a calibration state (@p mz_state_source,
  /// see openTimsDataHandle()) and the run is read by loadDDA_() (@p dda); else nullptr. Also without MS2 spectra
  /// (load_ms2): the meta value bruker_precursor_mz_calibration describes the run, whatever MS levels are read.
  /// Not for an online lock mass state of timsControl (Source "timsTOF"), written during the acquisition: whether
  /// timsControl stored the precursor m/z in the acquisition calibration or already in that state is not known.
  static std::unique_ptr<Tof2MzConverter> precursorAcquisitionMz(const std::string& d_path, const Config& config,
                                                                 const std::string& mz_state_source, bool dda)
  {
    if (mz_state_source.empty() || !dda || !config.calibration_state_precursors) return nullptr;
    if (mz_state_source == "timsTOF")
    {
      OPENMS_LOG_INFO << "DDA precursor m/z keep their stored values: m/z uses an online lock mass state of timsControl "
                         "(Source timsTOF), and whether timsControl stored the precursor m/z in it is not known" << std::endl;
      return nullptr;
    }
    std::unique_ptr<Tof2MzConverter> converter = tryCreateMzCalibrationConverter(d_path);
    if (!converter)
    {
      OPENMS_LOG_WARN << "DDA precursor m/z keep the acquisition calibration: its MzCalibration table is not usable "
                         "(the warning above gives the reason)" << std::endl;
    }
    return converter;
  }

  // =====================================================================
  // Helper: convert a single opentims frame to MSSpectrum
  // =====================================================================
  // Fills @p order with the indices 0..n-1 sorted by @p keys, equal keys in index order (LSD radix sort)
  static void stableOrderByKey(const uint32_t* keys, uint32_t n, std::vector<uint32_t>& order, std::vector<uint32_t>& scratch)
  {
    constexpr unsigned BITS = 11;
    constexpr uint32_t BUCKETS = 1u << BITS;
    order.resize(n);
    scratch.resize(n);
    std::iota(order.begin(), order.end(), 0u);
    uint32_t max_key = 0;
    for (uint32_t i = 0; i < n; ++i) max_key = std::max(max_key, keys[i]);
    std::array<uint32_t, BUCKETS + 1> first; // first[b]: position of the first index whose digit is b
    for (unsigned shift = 0; shift < 32 && (max_key >> shift) != 0; shift += BITS)
    {
      first.fill(0);
      for (uint32_t i = 0; i < n; ++i) ++first[((keys[i] >> shift) & (BUCKETS - 1)) + 1];
      for (uint32_t b = 0; b < BUCKETS; ++b) first[b + 1] += first[b];
      for (uint32_t i = 0; i < n; ++i)
      {
        const uint32_t index = order[i];
        scratch[first[(keys[index] >> shift) & (BUCKETS - 1)]++] = index;
      }
      order.swap(scratch);
    }
  }

  // The peaks of one frame. A loader keeps one object and decodes frame after frame into it, so that
  // the buffers are not allocated for every frame.
  struct DecodedFrame
  {
    // per peak, in the order of the frame (scan by scan, ascending TOF index within a scan)
    std::vector<uint32_t> scan_ids;
    std::vector<uint32_t> tofs;
    std::vector<uint32_t> intensities;
    std::vector<double> mzs;
    /// Inverse ion mobility of each scan: it is the same for all peaks of a scan
    std::vector<double> scan_im;
    /// The peak indices in the order to emit them: ascending m/z, peaks of equal m/z in scan order. That
    /// is the order a stable sort of the spectrum by m/z gives, which every spectrum needs in the end.
    std::vector<uint32_t> mz_order;

    /// Decodes @p frame (which must have peaks). @p order_by_mz: also fill mz_order.
    /// With a decompression context and a buffer of handle.get_decomp_buffer_size() bytes that only the
    /// calling thread uses, frames of one handle can be decoded by several threads at the same time (not
    /// the same frame, and not with the converters of the Bruker SDK); without them the ones of the
    /// handle are used.
    void decode(TimsDataHandle& handle, TimsFrame& frame, bool order_by_mz, ZSTD_DCtx* context = nullptr, char* buffer = nullptr)
    {
      const uint32_t n = frame.num_peaks;
      scan_ids.resize(n);
      tofs.resize(n);
      intensities.resize(n);
      mzs.resize(n);
      if (context != nullptr && buffer != nullptr)
      {
        frame.decompress(buffer, context);
        frame.save_to_buffs(nullptr, scan_ids.data(), tofs.data(), intensities.data(), mzs.data(), nullptr, nullptr, context);
        frame.close();
      }
      else
      {
        frame.save_to_buffs(nullptr, scan_ids.data(), tofs.data(), intensities.data(), mzs.data(), nullptr, nullptr);
      }
      convertAndOrder_(handle, frame, order_by_mz, true);
    }

    /// As decode() with @p order_by_mz, with the const TimsFrame::save_to_buffs() of opentims, which does not modify
    /// @p frame and uses only @p context and @p buffer (at least frame.data_size_bytes() bytes, owned by the calling
    /// thread): several threads can decode at the same time, also the same frame (with the converters of the Bruker SDK
    /// as well: they hold opentims' bruker_api_mutex() around each call into the SDK).
    /// @p with_mobility false: scan_ids and scan_im are not filled.
    /// The m/z are computed once per TOF index of the frame, in m/z order, into run_mzs (with mz_by_run set), not per
    /// peak into mzs; when m/z does not grow strictly with the TOF index, mzs and mz_order are filled as decode() fills them.
    void decodeConst(TimsDataHandle& handle, const TimsFrame& frame, bool with_mobility, ZSTD_DCtx* context, char* buffer)
    {
      const uint32_t n = frame.num_peaks;
      if (with_mobility) scan_ids.resize(n);
      tofs.resize(n);
      intensities.resize(n);
      frame.save_to_buffs(nullptr, with_mobility ? scan_ids.data() : nullptr, tofs.data(), intensities.data(), nullptr, nullptr,
                          nullptr, buffer, context);
      // m/z grows with the TOF index, so the order by m/z is the order by (TOF index, scan)
      stableOrderByKey(tofs.data(), n, mz_order, scratch_);
      // the scratch buffer of the sort (n entries) is free now and takes the TOF indices of the runs
      run_tofs.swap(scratch_);
      run_tofs.clear();
      for (uint32_t i = 0; i < n; ++i)
      {
        const uint32_t tof = tofs[mz_order[i]];
        if (run_tofs.empty() || run_tofs.back() != tof) run_tofs.push_back(tof);
      }
      run_mzs.resize(run_tofs.size());
      handle.tof2mz_converter->convert(frame.id, run_mzs.data(), run_tofs.data(), static_cast<uint32_t>(run_tofs.size()));
      if (with_mobility) convertScans_(handle, frame); // after the m/z, as in decode()
      mz_by_run = true;
      for (size_t r = 1; r < run_mzs.size(); ++r)
      {
        if (run_mzs[r - 1] < run_mzs[r]) continue;
        // as convertAndOrder_(): the m/z of every peak, and the order of the frame
        mzs.resize(n);
        size_t run = 0;
        for (uint32_t i = 0; i < n; ++i)
        {
          if (i > 0 && tofs[mz_order[i]] != tofs[mz_order[i - 1]]) ++run;
          mzs[mz_order[i]] = run_mzs[run];
        }
        std::iota(mz_order.begin(), mz_order.end(), 0u);
        mz_by_run = false;
        break;
      }
    }

    /// set by decodeConst(), cleared by decode() (in convertAndOrder_()): the m/z of the peaks are in run_mzs, one per
    /// TOF index (run_tofs) in m/z order, not in mzs
    bool mz_by_run = false;
    std::vector<uint32_t> run_tofs;
    std::vector<double> run_mzs;

  private:
    /// The 1/K0 of the scans into scan_im
    void convertScans_(TimsDataHandle& handle, const TimsFrame& frame)
    {
      const uint32_t n_scans = std::max(frame.num_scans, *std::max_element(scan_ids.begin(), scan_ids.end()) + 1);
      for (uint32_t scan = static_cast<uint32_t>(scan_numbers_.size()); scan < n_scans; ++scan) scan_numbers_.push_back(scan);
      scan_im.resize(n_scans);
      handle.scan2inv_ion_mobility_converter->convert(frame.id, scan_im.data(), scan_numbers_.data(), n_scans);
    }

    /// The part of decode() after the peaks are read: the 1/K0 of the scans (@p with_mobility) and mz_order
    void convertAndOrder_(TimsDataHandle& handle, const TimsFrame& frame, bool order_by_mz, bool with_mobility)
    {
      const uint32_t n = frame.num_peaks;
      mz_by_run = false;
      if (with_mobility) convertScans_(handle, frame);

      if (!order_by_mz) return;
      // m/z grows with the TOF index, so the order by m/z is the order by (TOF index, scan)
      stableOrderByKey(tofs.data(), n, mz_order, scratch_);
      for (uint32_t i = 1; i < n; ++i)
      {
        const uint32_t before = mz_order[i - 1], peak = mz_order[i];
        if (mzs[before] < mzs[peak] || tofs[before] == tofs[peak]) continue;
        // m/z does not grow strictly with the TOF index here (a calibration with a step): keep the order of
        // the frame. The spectrum is then sorted with all others at the end of the load.
        std::iota(mz_order.begin(), mz_order.end(), 0u);
        break;
      }
    }

    std::vector<uint32_t> scan_numbers_; // 0, 1, 2, ...
    std::vector<uint32_t> scratch_;
  };

  // The metadata of the spectrum of a frame, as every loader sets it: RT, MS level, spectrum type and native ID. The
  // drift-time unit is set by the callers for TDF data only.
  static void initFrameSpectrum(MSSpectrum& spec, uint32_t frame_id, double time, int ms_level)
  {
    spec.clear(true);
    spec.setRT(time);
    spec.setMSLevel(ms_level);
    // TDF peaks are detector-centroided in m/z (peak-list format); label as
    // centroid so downstream tools (e.g. CometAdapter) don't reject as profile.
    spec.setType(SpectrumSettings::SpectrumType::CENTROID);
    spec.setNativeID("frame=" + StringUtils::toStr(frame_id));
  }

  // Fills @p spec with the @p num_peaks peaks of @p decoded in m/z order and, with @p with_mobility, the IM float data
  // array. The IM peak type is IM_PROFILE either way: it describes the frame, not the arrays delivered.
  static void fillFrameSpectrum(MSSpectrum& spec, uint32_t num_peaks, const DecodedFrame& decoded, bool with_mobility)
  {
    spec.resize(num_peaks);
    if (decoded.mz_by_run)
    {
      // the m/z of the peaks in m/z order: one per run of equal TOF indices
      size_t run = 0;
      uint32_t tof = decoded.run_tofs.empty() ? 0 : decoded.run_tofs[0];
      for (uint32_t i = 0; i < num_peaks; ++i)
      {
        const uint32_t peak = decoded.mz_order[i];
        if (decoded.tofs[peak] != tof) tof = decoded.run_tofs[++run];
        spec[i].setMZ(decoded.run_mzs[run]);
        spec[i].setIntensity(static_cast<double>(decoded.intensities[peak]));
      }
    }
    else
    {
      for (uint32_t i = 0; i < num_peaks; ++i)
      {
        const uint32_t peak = decoded.mz_order[i];
        spec[i].setMZ(decoded.mzs[peak]);
        spec[i].setIntensity(static_cast<double>(decoded.intensities[peak]));
      }
    }
    if (with_mobility)
    {
      DataArrays::FloatDataArray im_array;
      im_array.resize(num_peaks);
      for (uint32_t i = 0; i < num_peaks; ++i)
      {
        const uint32_t peak = decoded.mz_order[i];
        im_array[i] = static_cast<float>(decoded.scan_im[decoded.scan_ids[peak]]);
      }
      // Set IM float data array with correct CV term
      IMDataConverter::setIMUnit(im_array, DriftTimeUnit::VSSC);
      spec.getFloatDataArrays().push_back(std::move(im_array));
    }
    spec.setIMPeakType(IMPeakType::IM_PROFILE);
  }

  static void frameToSpectrum(TimsDataHandle& handle, TimsFrame& frame, MSSpectrum& spec, int ms_level,
                              DecodedFrame& decoded, ZSTD_DCtx* context = nullptr, char* buffer = nullptr)
  {
    initFrameSpectrum(spec, frame.id, frame.time, ms_level);
    spec.setDriftTimeUnit(DriftTimeUnit::VSSC);

    if (frame.num_peaks == 0) return;

    decoded.decode(handle, frame, /*order_by_mz=*/true, context, buffer);
    fillFrameSpectrum(spec, frame.num_peaks, decoded, /*with_mobility=*/true);
  }

  // =====================================================================
  // Helper: centroid a single MS1 frame
  // =====================================================================
  static void centroidMS1Frame(TimsFrame& frame, MSSpectrum& spec,
                               const BrukerTimsFile::Config& config,
                               FrameCentroider& centroider)
  {
    spec.clear(true);
    spec.setRT(frame.time);
    spec.setMSLevel(1);
    spec.setDriftTimeUnit(DriftTimeUnit::VSSC);
    spec.setType(SpectrumSettings::SpectrumType::CENTROID);
    spec.setNativeID("frame=" + StringUtils::toStr(frame.id));

    if (frame.num_peaks == 0) return;

    // Extract frame data into FrameBuffers. save_to_buffs writes uint32
    // intensities; we widen to double for the unified centroider dispatch
    // (PASEFHillCentroider + FrameCentroider double overloads + PeakPickerIM).
    FrameBuffers buf;
    buf.resize(frame.num_peaks);
    std::vector<uint32_t> raw_intensities(frame.num_peaks);
    frame.save_to_buffs(nullptr, buf.scan_ids.data(), nullptr,
                        raw_intensities.data(),
                        buf.mz.data(), buf.im.data(), nullptr);
    for (uint32_t i = 0; i < frame.num_peaks; ++i)
      buf.intensity[i] = static_cast<double>(raw_intensities[i]);

    if (config.isotopic_prefilter)
    {
      const size_t before = buf.size();
      const size_t dropped = isotopicPrefilter(buf, config.isotopic_prefilter_tol_ppm);
      OPENMS_LOG_INFO << "Isotopic prefilter (MS1, frame=" << frame.id
                      << "): dropped " << dropped << " / " << before
                      << " peaks ("
                      << (100.0 * dropped / std::max<size_t>(1, before)) << "%)"
                      << std::endl;
      if (buf.empty()) return;
    }

    const auto algo = effectiveMS1Algo(config, /*emit_warnings=*/false);
    std::vector<double> cent_mz, cent_intensity;
    std::vector<float> cent_im;
    std::vector<float> b_im_lo, b_im_hi, b_mz_lo, b_mz_hi;
    const bool want_bounds = config.expose_hill_bounds &&
        algo == BrukerTimsFile::Config::CentroidAlgo::HILL_BASED;
    HillBoundsOut bounds = want_bounds
        ? HillBoundsOut{&b_im_lo, &b_im_hi, &b_mz_lo, &b_mz_hi}
        : HillBoundsOut{nullptr, nullptr, nullptr, nullptr};
    runMS1Centroider(algo, config, centroider,
                     buf.mz.data(), buf.intensity.data(),
                     buf.im.data(),
                     static_cast<uint32_t>(buf.size()),
                     cent_mz, cent_intensity, cent_im,
                     buf.scan_ids.data(), bounds);

    // Build MSSpectrum from centroided output
    spec.reserve(cent_mz.size());
    for (size_t i = 0; i < cent_mz.size(); ++i)
    {
      Peak1D peak;
      peak.setMZ(cent_mz[i]);
      peak.setIntensity(cent_intensity[i]);
      spec.push_back(peak);
    }

    // Set IM float data array
    DataArrays::FloatDataArray im_array;
    im_array.assign(cent_im.begin(), cent_im.end());
    IMDataConverter::setIMUnit(im_array, DriftTimeUnit::VSSC);
    spec.getFloatDataArrays().push_back(std::move(im_array));
    if (want_bounds)
      attachHillBoundsArrays(spec, b_im_lo, b_im_hi, b_mz_lo, b_mz_hi);
    spec.setIMPeakType(IMPeakType::IM_CENTROIDED);
  }

  // =====================================================================
  // Helper: build one MS1 spectrum from a frame, with optional IM centroiding
  // =====================================================================
  static void loadMS1Spectrum(TimsDataHandle& handle, TimsFrame& frame, MSSpectrum& spec,
                              const BrukerTimsFile::Config& config,
                              FrameCentroider& centroider, DecodedFrame& decoded)
  {
    if (isCentroidingEnabled(config))
      centroidMS1Frame(frame, spec, config, centroider);
    else
      frameToSpectrum(handle, frame, spec, 1, decoded);
  }

  // Turns raw frames into spectra (frameToSpectrum()), several at a time: the frames are given up front in
  // the order in which their spectra are asked for, and the next ones are decoded in parallel, each by a
  // thread with its own decompression context and buffers. The spectra are those frameToSpectrum() gives
  // one by one. A batch holds one large frame (an MS1 frame) per thread and the small frames between
  // them, so the spectra held at a time stay few.
  class RawFrameReader
  {
  public:
    /// @param[in] frames frame id and MS level of the frames, in the order of the next() calls
    /// @param[in] max_threads threads that decode ahead; 0: up to MAX_THREADS
    RawFrameReader(TimsDataHandle& handle, std::vector<std::pair<uint32_t, int>> frames, int max_threads = 0) :
      handle_(handle),
      frames_(std::move(frames))
    {
      // The converters of OpenMS and the linear ones of opentims only read their tables; those of the
      // Bruker SDK are called by one thread at a time
      const bool sdk = dynamic_cast< ::BrukerTof2MzConverter*>(handle.tof2mz_converter.get()) != nullptr
                    || dynamic_cast< ::BrukerScan2InvIonMobilityConverter*>(handle.scan2inv_ion_mobility_converter.get()) != nullptr;
      // More than a few threads do not help: what is left of a load is serial (handing the spectra on, the
      // passes over the loaded experiment), and waiting threads get in its way. Measured on two 5.6 min
      // runs with 1 / 2 / 4 / 8 / 20 threads: 9.0 / 5.5 / 4.0 / 3.5 / 3.3 s (DDA), 8.5 / 6.1 / 4.9 / 6.5 / 5.7 s (DIA).
      constexpr int MAX_THREADS = 4;
      int n_threads = 1;
#ifdef _OPENMP
      if (!sdk) n_threads = max_threads > 0 ? max_threads : std::min(MAX_THREADS, std::max(1, omp_get_max_threads()));
#endif
      n_threads = static_cast<int>(std::min<size_t>(static_cast<size_t>(n_threads), std::max<size_t>(1, frames_.size())));
      workers_.resize(static_cast<size_t>(n_threads));
      if (n_threads > 1)
      {
        for (Worker& worker : workers_)
        {
          worker.context.reset(ZSTD_createDCtx());
          worker.buffer.resize(handle.get_decomp_buffer_size());
        }
      }
    }

    /// The spectrum of the next frame, which has to be @p frame_id
    void next(uint32_t frame_id, MSSpectrum& spec)
    {
      if (next_in_batch_ == batch_.size()) decodeBatch_();
      const size_t index = n_decoded_ - batch_.size() + next_in_batch_;
      if (frames_[index].first != frame_id)
      {
        throw Exception::Precondition(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "RawFrameReader: frames are asked for in the order given");
      }
      spec = std::move(batch_[next_in_batch_++]);
    }

  private:
    struct Worker
    {
      struct FreeContext
      {
        void operator()(ZSTD_DCtx* context) const { ZSTD_freeDCtx(context); }
      };
      std::unique_ptr<ZSTD_DCtx, FreeContext> context;
      std::vector<char> buffer;
      DecodedFrame decoded;
    };

    void decodeBatch_()
    {
      if (n_decoded_ == frames_.size())
      {
        throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, n_decoded_, frames_.size());
      }
      // The next frames, up to one large frame per thread. Small frames (MS2 frames of a few thousand
      // peaks) are not worth a thread of their own; a batch without two large frames is decoded serially.
      constexpr uint32_t LARGE_FRAME = 20000; // peaks
      // at most 256 frames (64 per thread of the default 4): a batch of small frames is decoded serially and held whole
      const size_t max_frames = std::min<size_t>(256, 64 * workers_.size());
      size_t n = 0, n_large = 0;
      while (n_decoded_ + n < frames_.size() && n < max_frames && n_large < workers_.size())
      {
        if (handle_.get_frame(frames_[n_decoded_ + n].first).num_peaks >= LARGE_FRAME) ++n_large;
        ++n;
      }
      batch_.clear();
      batch_.resize(n);
      next_in_batch_ = 0;
      if (workers_.size() == 1 || n_large < 2)
      {
        for (size_t i = 0; i < n; ++i) decodeFrame_(n_decoded_ + i, batch_[i], workers_[0]);
      }
      else
      {
        // every thread has its own worker; exceptions must not leave the parallel region
        std::exception_ptr error = nullptr;
#pragma omp parallel for schedule(dynamic, 1) num_threads(static_cast<int>(workers_.size()))
        for (SignedSize i = 0; i < static_cast<SignedSize>(n); ++i)
        {
          try
          {
            int thread = 0;
#ifdef _OPENMP
            thread = omp_get_thread_num();
#endif
            decodeFrame_(n_decoded_ + static_cast<size_t>(i), batch_[static_cast<size_t>(i)], workers_[static_cast<size_t>(thread)]);
          }
          catch (...)
          {
#pragma omp critical (BrukerTimsFile_RawFrameReader)
            {
              if (!error) error = std::current_exception();
            }
          }
        }
        if (error) std::rethrow_exception(error);
      }
      n_decoded_ += n;
    }

    void decodeFrame_(size_t index, MSSpectrum& spec, Worker& worker)
    {
      TimsFrame& frame = handle_.get_frame(frames_[index].first);
      frameToSpectrum(handle_, frame, spec, frames_[index].second, worker.decoded, worker.context.get(),
                      worker.buffer.empty() ? nullptr : worker.buffer.data());
    }

    TimsDataHandle& handle_;
    std::vector<std::pair<uint32_t, int>> frames_;
    std::vector<Worker> workers_;
    std::vector<MSSpectrum> batch_; ///< the spectra of the frames decoded last
    size_t next_in_batch_ = 0;
    size_t n_decoded_ = 0;
  };

  // =====================================================================
  // Helper: build one aggregated MS1 spectrum from a sliding window of
  // adjacent MS1 frames. Composes with within-frame IM centroiding
  // (FrameCentroider) when ms1_centroid_mz_ppm/pct are set.
  //
  // Pre: center_idx is the output-emitting frame; N and RT cap come from
  // config. Post: spec is populated with center-frame metadata and
  // per-peak IM data. IMPeakType is IM_PROFILE or IM_CENTROIDED based on
  // isCentroidingEnabled(config).
  // =====================================================================
  static void loadAggregatedMS1Spectrum(
      TimsDataHandle& handle,
      const std::vector<uint32_t>& ms1_frame_ids,
      size_t center_idx,
      const BrukerTimsFile::Config& config,
      FrameAggregator& aggregator,
      FrameCentroider& centroider,
      MSSpectrum& spec)
  {
    const int N = config.ms1_n_neighbors;
    const size_t size = ms1_frame_ids.size();
    const size_t lo = (static_cast<size_t>(N) > center_idx) ? 0 : center_idx - N;
    const size_t hi = std::min(center_idx + static_cast<size_t>(N), size - 1);

    TimsFrame& center_frame = handle.get_frame(ms1_frame_ids[center_idx]);

    aggregator.clear();
    size_t contributing_frames = 0;

    for (size_t ni = lo; ni <= hi; ++ni)
    {
      TimsFrame& nframe = handle.get_frame(ms1_frame_ids[ni]);

      // Center is always included regardless of RT cap; neighbors are capped.
      const bool is_center = (ni == center_idx);
      if (!is_center && config.ms1_max_rt_distance_sec > 0.0 &&
          std::abs(nframe.time - center_frame.time) > config.ms1_max_rt_distance_sec)
      {
        continue;
      }

      if (nframe.num_peaks == 0) continue;

      std::vector<uint32_t> scan_ids(nframe.num_peaks);
      std::vector<uint32_t> intensities(nframe.num_peaks);
      std::vector<double> mzs(nframe.num_peaks);

      nframe.save_to_buffs(nullptr, scan_ids.data(), nullptr, intensities.data(),
                           mzs.data(), nullptr, nullptr);

      bool frame_contributed = false;
      for (uint32_t p = 0; p < nframe.num_peaks; ++p)
      {
        aggregator.addPeak(mzs[p], intensities[p], scan_ids[p]);
        frame_contributed = true;
      }
      if (frame_contributed) ++contributing_frames;
    }

    const bool skip_denoise = (contributing_frames <= 1) || (config.ms1_min_support <= 0);
    auto peaks = aggregator.finalize(config.ms1_min_support, skip_denoise);

    // Populate center-frame metadata regardless of whether peaks is empty —
    // preserves the per-center-frame cadence invariant for streaming consumers.
    spec.clear(true);
    spec.setRT(center_frame.time);
    spec.setMSLevel(1);
    spec.setDriftTimeUnit(DriftTimeUnit::VSSC);
    spec.setNativeID("frame=" + StringUtils::toStr(center_frame.id));

    DataArrays::FloatDataArray im_array;
    IMDataConverter::setIMUnit(im_array, DriftTimeUnit::VSSC);

    if (peaks.empty())
    {
      spec.getFloatDataArrays().push_back(std::move(im_array));
      spec.setIMPeakType(IMPeakType::IM_PROFILE);
      return;
    }

    // Build FrameBuffers once for all algos (including OFF). scan_ids are
    // needed by HillBased (max_scan_gap) and the isotopic prefilter; for
    // OFF they're unused but cheap.
    FrameBuffers buf;
    aggregatorPeaksToBuffers(peaks, handle, center_frame.id, buf);

    if (config.isotopic_prefilter)
    {
      const size_t before = buf.size();
      const size_t dropped = isotopicPrefilter(buf, config.isotopic_prefilter_tol_ppm);
      OPENMS_LOG_INFO << "Isotopic prefilter (MS1 aggregated, frame="
                      << center_frame.id << "): dropped " << dropped << " / "
                      << before << " peaks ("
                      << (100.0 * dropped / std::max<size_t>(1, before)) << "%)"
                      << std::endl;
      if (buf.empty())
      {
        spec.getFloatDataArrays().push_back(std::move(im_array));
        spec.setIMPeakType(IMPeakType::IM_PROFILE);
        return;
      }
    }

    const auto algo = effectiveMS1Algo(config, /*emit_warnings=*/false);
    if (algo != BrukerTimsFile::Config::CentroidAlgo::OFF)
    {
      std::vector<double> out_mz, out_intensity;
      std::vector<float> out_im;
      std::vector<float> b_im_lo, b_im_hi, b_mz_lo, b_mz_hi;
      const bool want_bounds = config.expose_hill_bounds &&
          algo == BrukerTimsFile::Config::CentroidAlgo::HILL_BASED;
      HillBoundsOut bounds = want_bounds
          ? HillBoundsOut{&b_im_lo, &b_im_hi, &b_mz_lo, &b_mz_hi}
          : HillBoundsOut{nullptr, nullptr, nullptr, nullptr};
      runMS1Centroider(algo, config, centroider,
                       buf.mz.data(), buf.intensity.data(),
                       buf.im.data(),
                       static_cast<uint32_t>(buf.size()),
                       out_mz, out_intensity, out_im,
                       buf.scan_ids.data(), bounds);

      spec.reserve(out_mz.size());
      for (size_t i = 0; i < out_mz.size(); ++i)
      {
        Peak1D peak;
        peak.setMZ(out_mz[i]);
        peak.setIntensity(static_cast<float>(out_intensity[i]));
        spec.push_back(peak);
      }
      im_array.assign(out_im.begin(), out_im.end());
      spec.setType(SpectrumSettings::SpectrumType::CENTROID);
      spec.setIMPeakType(IMPeakType::IM_CENTROIDED);
      spec.getFloatDataArrays().push_back(std::move(im_array));
      if (want_bounds)
        attachHillBoundsArrays(spec, b_im_lo, b_im_hi, b_mz_lo, b_mz_hi);
      return;
    }
    // Off path — emit from prefiltered (or raw) buf.
    spec.reserve(buf.size());
    im_array.reserve(buf.size());
    for (size_t i = 0; i < buf.size(); ++i)
    {
      spec.emplace_back(buf.mz[i], static_cast<float>(buf.intensity[i]));
      im_array.push_back(static_cast<float>(buf.im[i]));
    }
    spec.setIMPeakType(IMPeakType::IM_PROFILE);
    spec.getFloatDataArrays().push_back(std::move(im_array));
  }

  // =====================================================================
  // loadExperimentalSettings_: populate SourceFile, run and instrument metadata
  // =====================================================================
  void BrukerTimsFile::loadExperimentalSettings_(const std::string& path, const std::string& d_path, ExperimentalSettings& settings)
  {
    const bool tsf = detectFormat(d_path) == DataFormat::TSF;
    SourceFile sf;
    sf.setNameOfFile(File::basename(path));
    sf.setPathToFile(File::path(path));
    // the CV term names: "Bruker TDF format" (FileTypes::BRUKER_TDF), "Bruker TSF format" (the same file type in OpenMS)
    sf.setFileType(tsf ? std::string("Bruker TSF format") : FileTypes::typeToMZML(FileTypes::BRUKER_TDF));
    sf.setNativeIDType(tsf ? "Bruker TSF nativeID format" : "Bruker TDF nativeID format");
    sf.setNativeIDTypeAccession(tsf ? "MS:1003283" : "MS:1002818");
    settings.setSourceFiles({sf});

    // start of the acquisition and the instrument, from the GlobalMetadata table (as msconvert reads them). The settings
    // may hold the values of another run, so values this run does not provide are reset.
    std::map<std::string, std::string> global;
    try
    {
      SQLite::Database db(analysisDatabase(d_path), SQLite::OPEN_READONLY);
      SQLite::Statement query(db, "SELECT Key, Value FROM GlobalMetadata");
      while (query.executeStep())
      {
        global[query.getColumn(0).getString()] = query.getColumn(1).getString();
      }
    }
    catch (const std::exception& e)
    {
      OPENMS_LOG_WARN << "Warning: could not read the acquisition metadata of '" << path << "': " << e.what() << std::endl;
    }
    auto value = [&global](const std::string& key)
    {
      const auto it = global.find(key);
      return it == global.end() ? std::string() : it->second;
    };

    settings.setDateTime(DateTime());
    settings.removeMetaValue("mzml_start_time_stamp");
    const std::string date = value("AcquisitionDateTime"); // ISO 8601 with time zone, e.g. "2023-09-19T13:29:04.090-04:00"
    if (date.size() >= 19)
    {
      try
      {
        // DateTime only resolves seconds; the full timestamp is kept for the mzML startTimeStamp (as for Thermo .raw)
        settings.setDateTime(DateTime::fromString(date.substr(0, 19), "yyyy-MM-ddThh:mm:ss"));
        settings.setMetaValue("mzml_start_time_stamp", date);
      }
      catch (const Exception::BaseException&)
      {
        OPENMS_LOG_WARN << "Warning: could not parse the acquisition date '" << date << "' of '" << path << "'" << std::endl;
      }
    }

    Instrument& instrument = settings.getInstrument();
    instrument.setVendor(value("InstrumentVendor"));
    // The instrument name is the model's PSI-MS name for current instruments (e.g. 'timsTOF Pro 2'), but not for all
    // (e.g. 'impacTEM-pt'). Otherwise the timsTOF series is reported, as msconvert does for every timsTOF (instrument
    // family 9). The mzML writer knows a model only by its PSI-MS name.
    const std::string name = value("InstrumentName");
    instrument.setModel(name);
    const ControlledVocabulary& cv = ControlledVocabulary::getPSIMSCV();
    const ControlledVocabulary::CVTerm* model = cv.checkAndGetTermByName(name);
    if (model != nullptr && cv.isChildOf(model->id, "MS:1000031"))
    {
      instrument.setName(model->name);
    }
    else if (value("InstrumentFamily") == "9" && cv.exists("MS:1003123"))
    {
      instrument.setName(cv.getTerm("MS:1003123").name); // Bruker Daltonics timsTOF series
    }
    else
    {
      instrument.setName(name);
    }
    const std::string serial_number = value("InstrumentSerialNumber");
    if (serial_number.empty())
    {
      instrument.removeMetaValue("instrument serial number");
    }
    else
    {
      instrument.setMetaValue("instrument serial number", serial_number);
    }
  }

  // =====================================================================
  // readDIAMetadata: SQL-only boundary and count extraction
  // =====================================================================
  BrukerTimsFile::DIAStreamingMetadata BrukerTimsFile::readDIAMetadata(
      const std::string& path, ExperimentalSettings& exp_settings)
  {
    return readDIAMetadata(path, exp_settings, Config());
  }

  BrukerTimsFile::DIAStreamingMetadata BrukerTimsFile::readDIAMetadata(
      const std::string& path, ExperimentalSettings& exp_settings, const Config& config)
  {
    return rethrowAsParseError(path, [&] { return readDIAMetadata_(path, exp_settings, config); });
  }

  BrukerTimsFile::DIAStreamingMetadata BrukerTimsFile::readDIAMetadata_(
      const std::string& path, ExperimentalSettings& exp_settings, const Config& config)
  {
    // Keep the extraction for the call that follows, typically loadDIAStreaming(): the consumer
    // is sized from this metadata, so its spectra must come from the same files.
    unpacked_ = takeUnpacked_(path);
    const std::string d_path = unpacked_ ? unpacked_->d_path : path;
    rejectMaldiImaging(path, d_path);
    ExperimentalSettings calibration; // the calibration of each axis, for exp_settings once the run is known to be DIA
    auto handle = openTimsDataHandle(d_path, config, &calibration);
    std::string tdf_path = d_path + "/analysis.tdf";
    SQLite::Database db(std::string(tdf_path), SQLite::OPEN_READONLY);

    if (!isDIA(db))
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "readDIAMetadata() requires a DIA dataset, but '" + path + "' appears to be DDA.");
    }
    recordCalibration(exp_settings, calibration.getMetaValue("bruker_mz_calibration").toString(),
                      calibration.getMetaValue("bruker_im_calibration").toString());

    loadExperimentalSettings_(path, d_path, exp_settings);

    // Read DIA windows (with IM conversion via handle's calibration)
    auto windows = readDIAWindows(db, *handle->scan2inv_ion_mobility_converter);

    DIAStreamingMetadata meta;
    if (windows.empty())
    {
      OPENMS_LOG_WARN << "Warning: DIA dataset detected but no SWATH windows found in '" << path << "'" << std::endl;
      return meta;
    }

    // Build SwathMap boundaries from DIAWindow structs
    meta.boundaries.reserve(windows.size());
    for (const auto& w : windows)
    {
      meta.boundaries.emplace_back(
        w.mz_center - w.mz_width / 2.0,  // lower
        w.mz_center + w.mz_width / 2.0,  // upper
        w.mz_center,                       // center
        w.im_lower,                        // imLower
        w.im_upper,                        // imUpper
        false);                            // ms1 = false
    }

    const auto eff = resolveEffectiveConfig(db, config,
                                             handle->min_frame_id(),
                                             handle->max_frame_id());

    // Count MS1 frames
    for (uint32_t fid = handle->min_frame_id(); fid <= handle->max_frame_id(); ++fid)
    {
      if (!frameInRange(fid, eff)) continue;
      if (eff.load_ms1 && handle->has_frame(fid) && handle->get_frame(fid).msms_type == 0)
        ++meta.nr_ms1_spectra;
    }

    // Count MS2 spectra per window (= frames per WindowGroup).
    // Apply the frame range filter so counts match what loadDIAStreaming
    // will actually emit (CachedSwathFileConsumer sizing depends on it).
    auto group_to_frames = readFrameToWindowGroupMapping(db, windows, *handle);
    for (auto& [group, frame_ids] : group_to_frames)
    {
      frame_ids.erase(
        std::remove_if(frame_ids.begin(), frame_ids.end(),
                       [&eff](uint32_t fid) { return !frameInRange(fid, eff); }),
        frame_ids.end());
    }
    meta.nr_ms2_spectra.reserve(windows.size());
    for (const auto& w : windows)
    {
      auto it = group_to_frames.find(w.window_group);
      meta.nr_ms2_spectra.push_back(
        (eff.load_ms2 && it != group_to_frames.end()) ? static_cast<int>(it->second.size()) : 0);
    }

    return meta;
  }

  // =====================================================================
  // The MS1 spectra of the DDA and DIA loaders
  // =====================================================================
  // Turns the MS1 frames ms1_frame_ids[i] into spectra: aggregated with neighbouring frames, centroided, or as
  // they are. Frames that become spectra as they are are decoded ahead, in parallel (RawFrameReader), in the
  // order announced with readInOrder(); without it they are decoded one by one.
  class MS1SpectrumReader
  {
  public:
    MS1SpectrumReader(TimsDataHandle& handle, const std::vector<uint32_t>& ms1_frame_ids, const BrukerTimsFile::Config& config) :
      handle_(handle),
      ms1_frame_ids_(ms1_frame_ids),
      config_(config),
      as_is_(config.ms1_n_neighbors <= 0 && !isCentroidingEnabled(config))
    {
      if (config.load_ms1 && config.ms1_n_neighbors > 0) aggregator_.reserve(300'000);
    }

    /// The frames (indices into ms1_frame_ids) in the order in which read() will be called for them
    void readInOrder(const std::vector<size_t>& indices)
    {
      if (!as_is_) return;
      std::vector<std::pair<uint32_t, int>> frames;
      frames.reserve(indices.size());
      for (const size_t i : indices) frames.emplace_back(ms1_frame_ids_[i], 1);
      raw_ = std::make_unique<RawFrameReader>(handle_, std::move(frames), config_.ms1_decode_threads);
    }

    /// readInOrder() for the first @p n frames, in the order of ms1_frame_ids
    void readFirst(size_t n)
    {
      std::vector<size_t> indices(n);
      std::iota(indices.begin(), indices.end(), size_t{0});
      readInOrder(indices);
    }

    /// The spectrum of frame ms1_frame_ids[@p i]
    void read(size_t i, MSSpectrum& spec)
    {
      if (raw_)
      {
        raw_->next(ms1_frame_ids_[i], spec);
      }
      else if (config_.ms1_n_neighbors > 0)
      {
        loadAggregatedMS1Spectrum(handle_, ms1_frame_ids_, i, config_, aggregator_, centroider_, spec);
      }
      else
      {
        loadMS1Spectrum(handle_, handle_.get_frame(ms1_frame_ids_[i]), spec, config_, centroider_, decoded_);
      }
    }

    /// Frees the frames decoded ahead
    void finish() { raw_.reset(); }

    /// Logs once if centroiding cut spectra at ms1_centroid_max_peaks
    void reportCapSummary() { centroider_.reportCapSummary(static_cast<size_t>(config_.ms1_centroid_max_peaks)); }

  private:
    TimsDataHandle& handle_;
    const std::vector<uint32_t>& ms1_frame_ids_;
    const BrukerTimsFile::Config& config_;
    const bool as_is_; ///< no aggregation, no centroiding
    FrameCentroider centroider_;
    FrameAggregator aggregator_{0.01}; // finer bin for MS1
    DecodedFrame decoded_;
    std::unique_ptr<RawFrameReader> raw_;
  };

  // =====================================================================
  // The spectra of the SWATH windows of a diaPASEF MS2 frame
  // =====================================================================
  // The spectrum of window @p win in @p frame, without peaks: retention time, MS level, native ID, precursor
  // (the isolation window) and the ion mobility limits of the window. load(), transform() and
  // loadDIAStreaming() give the same, with and without aggregation over retention time.
  static void initDIAWindowSpectrum(const TimsFrame& frame, const DIAWindow& win, MSSpectrum& spec)
  {
    spec.setRT(frame.time);
    spec.setMSLevel(2);
    spec.setDriftTimeUnit(DriftTimeUnit::VSSC);
    spec.setType(SpectrumSettings::SpectrumType::CENTROID);
    spec.setNativeID("frame=" + StringUtils::toStr(frame.id) + " windowGroup=" + StringUtils::toStr(win.window_group) + " scan=" + StringUtils::toStr(win.scan_begin));

    Precursor prec;
    prec.setMZ(win.mz_center);
    prec.setIsolationWindowLowerOffset(win.mz_width / 2.0);
    prec.setIsolationWindowUpperOffset(win.mz_width / 2.0);
    spec.setPrecursors({prec});

    spec.setMetaValue("ion mobility lower limit", win.im_lower);
    spec.setMetaValue("ion mobility upper limit", win.im_upper);
  }

  // Per scan of a decoded frame: whether it lies within the scans of @p win, as in the aggregated path. The scan index
  // decides, not the 1/K0 limits of the window, which are converted with frame 1's calibration: frames with another
  // TimsCalibration row give the same scan another 1/K0. The limits are inclusive, so a scan on the boundary of two
  // windows belongs to both.
  static void markScansInWindow(const DecodedFrame& decoded, const DIAWindow& win, std::vector<char>& in_window)
  {
    in_window.resize(decoded.scan_im.size());
    for (size_t scan = 0; scan < decoded.scan_im.size(); ++scan)
    {
      in_window[scan] = scan >= win.scan_begin && scan <= win.scan_end;
    }
  }

  // Appends the peaks of a frame decoded with order_by_mz that lie in the scans marked by markScansInWindow(),
  // in m/z order, to @p spec, and their ion mobilities to @p im_array
  static void addWindowPeaksByMZ(const DecodedFrame& decoded, const std::vector<char>& in_window,
                                 MSSpectrum& spec, DataArrays::FloatDataArray& im_array)
  {
    for (const uint32_t p : decoded.mz_order)
    {
      const uint32_t scan = decoded.scan_ids[p];
      if (!in_window[scan]) continue;
      spec.emplace_back(decoded.mzs[p], static_cast<float>(decoded.intensities[p]));
      im_array.push_back(static_cast<float>(decoded.scan_im[scan]));
    }
  }

  // =====================================================================
  // loadDIAStreaming: stream DIA spectra to consumer one-at-a-time
  // =====================================================================
  void BrukerTimsFile::loadDIAStreaming(const std::string& path, FullSwathFileConsumer& consumer)
  {
    loadDIAStreaming(path, consumer, Config());
  }

  void BrukerTimsFile::loadDIAStreaming(
      const std::string& path, FullSwathFileConsumer& consumer, const Config& config)
  {
    rethrowAsParseError(path, [&] { loadDIAStreaming_(path, consumer, config); });
  }

  void BrukerTimsFile::loadDIAStreaming_(
      const std::string& path, FullSwathFileConsumer& consumer, const Config& config)
  {
    const auto unpacked = takeUnpacked_(path); // the files readDIAMetadata() read, if it read path
    const std::string d_path = unpacked ? unpacked->d_path : path;
    rejectMaldiImaging(path, d_path);
    auto handle = openTimsDataHandle(d_path, config);
    std::string tdf_path = handle->get_tims_dir_path() + "/analysis.tdf";
    SQLite::Database db(std::string(tdf_path), SQLite::OPEN_READONLY);

    const auto eff = resolveEffectiveConfig(db, config,
                                             handle->min_frame_id(),
                                             handle->max_frame_id());
    const FrameInstrumentSettings instrument_settings(tdf_path);

    // --- MS1 frames ---
    std::vector<uint32_t> ms1_frame_ids;
    for (uint32_t fid = handle->min_frame_id(); fid <= handle->max_frame_id(); ++fid)
    {
      if (!frameInRange(fid, eff)) continue;
      if (handle->has_frame(fid) && handle->get_frame(fid).msms_type == 0)
        ms1_frame_ids.push_back(fid);
    }
    warnPartialMS1AggregationConfig(eff, ms1_frame_ids.size());

    const size_t ms1_to_emit = eff.load_ms1 ? ms1_frame_ids.size() : 0;
    MS1SpectrumReader ms1_reader(*handle, ms1_frame_ids, eff);
    ms1_reader.readFirst(ms1_to_emit);
    startProgress(0, ms1_to_emit, "Streaming DIA-PASEF MS1 frames");
    for (size_t i = 0; i < ms1_to_emit; ++i)
    {
      MSSpectrum spec;
      ms1_reader.read(i, spec);
      // Sort peaks by m/z (and the associated IM float data array alongside).
      // TIMS save_to_buffs returns peaks in (scan_id, m/z-within-scan) order,
      // which is NOT globally m/z-sorted. Downstream consumers
      // (OpenSwath's chromatogram extraction) assume sorted m/z for lower_bound /
      // upper_bound range queries; without this sort, queries silently miss
      // peaks, producing empty chromatograms and breaking iRT calibration.
      // The non-streaming load() path gets this sort for free via exp.sortSpectra(true).
      spec.sortByPosition();
      instrument_settings.apply(spec);
      callConsumer([&] { consumer.consumeSpectrum(spec); });
      setProgress(i);
    }
    endProgress();
    ms1_reader.finish();
    ms1_reader.reportCapSummary();

    if (!eff.load_ms2) return; // MS1 only: no MS2 frame is decoded

    // --- MS2 frames: raw per-WindowGroup iteration (no aggregation) ---
    auto windows = readDIAWindows(db, *handle->scan2inv_ion_mobility_converter);
    if (windows.empty())
    {
      OPENMS_LOG_WARN << "Warning: DIA dataset detected but no SWATH windows found" << std::endl;
      return;
    }
    warnIfSynchroPASEF(windows);

    auto group_to_frames = readFrameToWindowGroupMapping(db, windows, *handle);
    for (auto& [group, frame_ids] : group_to_frames)
    {
      frame_ids.erase(
        std::remove_if(frame_ids.begin(), frame_ids.end(),
                       [&eff](uint32_t fid) { return !frameInRange(fid, eff); }),
        frame_ids.end());
    }

    std::map<int, std::vector<const DIAWindow*>> group_to_windows;
    for (const auto& w : windows)
      group_to_windows[w.window_group].push_back(&w);

    Size total_work = 0;
    for (const auto& [group, frames] : group_to_frames)
    {
      auto wit = group_to_windows.find(group);
      if (wit != group_to_windows.end())
        total_work += frames.size() * wit->second.size();
    }

    startProgress(0, total_work, "Streaming DIA-PASEF MS2 frames");
    Size progress_count = 0;

    // A batch of frames is decoded and sliced into the spectra of their windows in parallel, each thread with its
    // own decompression context, buffer and scan mask (as RawFrameReader does for the other loaders); the spectra
    // are handed to the consumer afterwards, one by one in (frame, window) order: the spectra and their order are
    // those of doing one frame after the other. Not with the converters of the Bruker SDK, which are called by one
    // thread at a time. A batch holds the spectra of up to BATCH frames, whatever the number of threads, so the
    // memory it takes grows with the number of peaks per frame, not with the length of the run.
    const bool sdk = dynamic_cast< ::BrukerTof2MzConverter*>(handle->tof2mz_converter.get()) != nullptr
                  || dynamic_cast< ::BrukerScan2InvIonMobilityConverter*>(handle->scan2inv_ion_mobility_converter.get()) != nullptr;
    constexpr size_t BATCH = 256; // frames; a frame gives one spectrum per window of its group
    [[maybe_unused]] size_t max_group_frames = 0;
    for (const auto& [group, group_frames] : group_to_frames)
    {
      if (group_to_windows.count(group) > 0) max_group_frames = std::max(max_group_frames, group_frames.size());
    }
    // the caller's parallel for (dia_ms2_parallel_for), else a team of our own; from within a parallel region the
    // own team would be nested (a single thread with the default OpenMP settings, too many threads otherwise), so
    // the frames are decoded serially there
    const bool caller_for = !sdk && static_cast<bool>(eff.dia_ms2_parallel_for);
    int n_dec = 1;
    if (caller_for)
    {
      n_dec = std::max(1, eff.dia_ms2_parallel_for_slots);
    }
#ifdef _OPENMP
    else if (!sdk && !omp_in_parallel())
    {
      n_dec = eff.dia_ms2_decode_threads > 0 ? eff.dia_ms2_decode_threads : std::min(4, std::max(1, omp_get_max_threads()));
      n_dec = static_cast<int>(std::min({static_cast<size_t>(n_dec), BATCH, std::max<size_t>(1, max_group_frames)}));
    }
#endif
    struct DecodeSlot
    {
      struct FreeContext
      {
        void operator()(ZSTD_DCtx* context) const { ZSTD_freeDCtx(context); }
      };
      std::unique_ptr<ZSTD_DCtx, FreeContext> context;
      std::vector<char> buffer;
      DecodedFrame decoded;
      std::vector<char> in_window; // per scan of the frame: within the ion mobility limits of the window?
    };
    std::vector<DecodeSlot> slots(static_cast<size_t>(n_dec));
    // With one slot, decode() uses the decompression context and buffer of the handle. With more, every slot gets
    // its own when it decodes its first frame, so slots that a caller's loop never uses take no memory.
    const bool own_contexts = n_dec > 1 || caller_for;

    for (const auto& [group, frame_ids] : group_to_frames)
    {
      auto wit = group_to_windows.find(group);
      if (wit == group_to_windows.end()) continue;
      const auto& dia_windows = wit->second;
      const auto& ids = frame_ids;   // OpenMP cannot capture a structured binding
      const size_t batch = (n_dec > 1 || caller_for) ? BATCH : 1;
      std::vector<std::vector<MSSpectrum>> out(batch); // per frame of the batch: the spectrum of each window (empty = none)

      // Every frame is decoded once and split into the windows of its group. Each window still gets
      // its spectra in the order of the frames.
      for (size_t b0 = 0; b0 < ids.size(); b0 += batch)
      {
        const size_t b1 = std::min(b0 + batch, ids.size());
        auto sliceFrame = [&](size_t i, DecodeSlot& s)
        {
          TimsFrame& frame = handle->get_frame(ids[i]);
          std::vector<MSSpectrum>& specs = out[i - b0];
          specs.clear();
          if (frame.num_peaks == 0) return;
          if (own_contexts && !s.context)
          {
            s.context.reset(ZSTD_createDCtx());
            if (!s.context) throw std::bad_alloc();
            s.buffer.resize(handle->get_decomp_buffer_size());
          }
          s.decoded.decode(*handle, frame, /*order_by_mz=*/true, s.context.get(), s.buffer.empty() ? nullptr : s.buffer.data());
          specs.resize(dia_windows.size());
          for (size_t w = 0; w < dia_windows.size(); ++w)
          {
            MSSpectrum& spec = specs[w];
            initDIAWindowSpectrum(frame, *dia_windows[w], spec);
            DataArrays::FloatDataArray im_array;
            IMDataConverter::setIMUnit(im_array, DriftTimeUnit::VSSC);
            markScansInWindow(s.decoded, *dia_windows[w], s.in_window);
            addWindowPeaksByMZ(s.decoded, s.in_window, spec, im_array);
            if (!spec.empty())
            {
              spec.getFloatDataArrays().push_back(std::move(im_array));
              spec.setIMPeakType(IMPeakType::IM_PROFILE);
              // OpenSwath's chromatogram extraction assumes m/z-sorted input (see the matching comment
              // in the MS1 loop above). The peaks were added in m/z order; this only sorts if the frame
              // could not be ordered when it was decoded.
              spec.sortByPosition();
              instrument_settings.apply(spec);
            }
          }
        };
        if (caller_for)
        {
          // The caller's loop runs the body on its threads: an exception must not leave the body (in an OpenMP
          // construct that calls std::terminate), so it is kept and rethrown once the loop has returned; of several,
          // the one of the first frame, as the serial loop would report it. A slot out of range or in use by another
          // call, an index called twice and an index the loop leaves out are the caller's errors and reported as such.
          const long n = static_cast<long>(b1 - b0);
          std::vector<std::atomic<bool>> done(b1 - b0);
          std::vector<std::atomic<bool>> busy(slots.size());
          std::exception_ptr error = nullptr;
          long error_index = n;
          std::mutex error_mutex;
          const auto callerError = [&](const std::string& message)
          {
            return Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "dia_ms2_parallel_for: " + message);
          };
          const std::function<void(long, int)> body = [&](long k, int slot)
          {
            try
            {
              if (k < 0 || k >= n || slot < 0 || static_cast<size_t>(slot) >= slots.size())
              {
                throw callerError("body called with index " + std::to_string(k) + " and slot " + std::to_string(slot)
                  + ", but the index must be less than " + std::to_string(n) + " and the slot less than "
                  + std::to_string(slots.size()) + " (dia_ms2_parallel_for_slots)");
              }
              if (done[static_cast<size_t>(k)].exchange(true)) throw callerError("body called twice with index " + std::to_string(k));
              if (busy[static_cast<size_t>(slot)].exchange(true))
              {
                throw callerError("body called with slot " + std::to_string(slot) + " while another call was using it");
              }
              struct Release
              {
                std::atomic<bool>& flag;
                ~Release() { flag = false; }
              } release{busy[static_cast<size_t>(slot)]};
              sliceFrame(b0 + static_cast<size_t>(k), slots[static_cast<size_t>(slot)]);
            }
            catch (...)
            {
              const long index = (k >= 0 && k < n) ? k : -1;
              std::lock_guard<std::mutex> lock(error_mutex);
              if (!error || index < error_index)
              {
                error = std::current_exception();
                error_index = index;
              }
            }
          };
          callConsumer([&] { eff.dia_ms2_parallel_for(n, body); });
          if (error) std::rethrow_exception(error);
          const auto missing = std::find_if(done.begin(), done.end(), [](const std::atomic<bool>& d) { return !d.load(); });
          if (missing != done.end())
          {
            throw callerError("returned without calling its body for index " + std::to_string(missing - done.begin())
              + " of " + std::to_string(n));
          }
        }
        else if (n_dec > 1)
        {
          // every thread has its own slot; exceptions must not leave the parallel region. Of several, the one of the
          // first frame is reported, as the serial loop would.
          std::exception_ptr error = nullptr;
          SignedSize error_index = static_cast<SignedSize>(b1);
#pragma omp parallel for schedule(dynamic, 1) num_threads(n_dec)
          for (SignedSize k = static_cast<SignedSize>(b0); k < static_cast<SignedSize>(b1); ++k)
          {
            try
            {
              int thread = 0;
#ifdef _OPENMP
              thread = omp_get_thread_num();
#endif
              sliceFrame(static_cast<size_t>(k), slots[static_cast<size_t>(thread)]);
            }
            catch (...)
            {
#pragma omp critical (BrukerTimsFile_DIAStreamingDecode)
              {
                if (!error || k < error_index)
                {
                  error = std::current_exception();
                  error_index = k;
                }
              }
            }
          }
          if (error) std::rethrow_exception(error);
        }
        else
        {
          sliceFrame(b0, slots[0]);
        }
        for (size_t i = b0; i < b1; ++i)
        {
          std::vector<MSSpectrum>& specs = out[i - b0];
          for (size_t w = 0; w < dia_windows.size(); ++w)
          {
            setProgress(progress_count++);
            if (w < specs.size() && !specs[w].empty())
            {
              MSSpectrum& spec = specs[w];
              callConsumer([&] { consumer.consumeSpectrum(spec); });
            }
          }
          std::vector<MSSpectrum>().swap(specs);
        }
      }
    }
    endProgress();
  }

  // The number of spectra the loaders emit for a configuration (frames, precursors and frames x windows of
  // analysis.tdf, under the active frame_id range and the load_ms1/load_ms2 knobs). An upper bound: a DDA
  // precursor or a DIA window of a frame that ends up without peaks gives no spectrum.
  // @p eff: the effective configuration, with the frame_id range narrowed to the retention time range. With
  // Config::rt_selects_spectra, @p config (that of the user) counts the DDA precursors by their retention time.
  static size_t expectedSpectra(SQLite::Database& db, TimsDataHandle& handle, const BrukerTimsFile::Config& eff, bool is_dia,
                                const BrukerTimsFile::Config* config = nullptr)
  {
    using Config = BrukerTimsFile::Config;
    const Config::ExportMode mode = eff.export_mode;
    FrameCounts counts = readFrameCounts(db, eff);
    const size_t ms1_emitted = eff.load_ms1 ? counts.ms1 : 0;
    size_t expected = 0;
    if (!eff.load_ms2)
    {
      expected = ms1_emitted;
    }
    else if (mode == Config::FRAME)
    {
      expected = ms1_emitted + counts.ms2;
    }
    else if (is_dia && mode != Config::SPECTRUM)
    {
      // DIA: each MS2 frame belongs to exactly ONE WindowGroup and only
      // produces spectra for that group's windows. So the emit count is
      //   Σ_group (frames_in_group × windows_in_group)
      // — NOT frames × all_windows. Mirrors the total_work computation in
      // loadDIA_.
      auto windows = readDIAWindows(db, *handle.scan2inv_ion_mobility_converter);
      auto group_to_frames = readFrameToWindowGroupMapping(db, windows, handle);
      for (auto& [group, frame_ids] : group_to_frames)
      {
        frame_ids.erase(
          std::remove_if(frame_ids.begin(), frame_ids.end(),
                         [&eff](uint32_t fid) { return !frameInRange(fid, eff); }),
          frame_ids.end());
      }
      std::map<int, size_t> group_window_count;
      for (const auto& w : windows) ++group_window_count[w.window_group];
      size_t dia_ms2_spectra = 0;
      for (const auto& [group, frames] : group_to_frames)
      {
        auto wit = group_window_count.find(group);
        if (wit != group_window_count.end())
          dia_ms2_spectra += frames.size() * wit->second;
      }
      expected = ms1_emitted + dia_ms2_spectra;
    }
    else
    {
      // DDA: MS1 frames + per-precursor MS2 spectra
      uint32_t num_precursors = (config != nullptr && selectsSpectraByRT(*config)) ? countDDAPrecursorsInRTRange(db, *config)
                                                                                    : countDDAPrecursors(db, eff);
      expected = ms1_emitted + num_precursors;
    }

    return expected;
  }

  // Whether the loader of a configuration emits its spectra in order of retention time (see transform())
  static bool emitsInRTOrder(TimsDataHandle& handle, const BrukerTimsFile::Config& eff, bool is_dia)
  {
    using Config = BrukerTimsFile::Config;
    if (eff.export_mode == Config::FRAME) return true;
    if (is_dia && eff.export_mode != Config::SPECTRUM)
    {
      // MS2 frames aggregated over retention time are read window by window
      return !(eff.load_ms2 && eff.dia_ms2_n_neighbors > 0);
    }
    // DDA with OLS recalibration: the MS1 frames are read with the calibration of the file, then the model
    // is fitted to the precursors, then the MS2 spectra are read with it
    return !(eff.load_ms2 && eff.calibrate && dynamic_cast< ::OpenSourceTof2MzConverter*>(handle.tof2mz_converter.get()) != nullptr);
  }

  // Whether the retention times of the frames in the active range do not decrease with their ids. Some loaders
  // emit in order of frame ids (MS1 only, DIA without SWATH windows, FRAME), which is the order of retention
  // time only then. Acquisitions write frames in order of time, so this holds for all real data.
  static bool frameTimesAscending(TimsDataHandle& handle, const BrukerTimsFile::Config& eff)
  {
    double last_time = -std::numeric_limits<double>::infinity();
    for (uint32_t fid = handle.min_frame_id(); fid <= handle.max_frame_id(); ++fid)
    {
      if (!frameInRange(fid, eff) || !handle.has_frame(fid)) continue;
      const double time = handle.get_frame(fid).time;
      if (time < last_time) return false;
      last_time = time;
    }
    return true;
  }

  // =====================================================================
  // TSF data: timsTOF without ion mobility (analysis.tsf, analysis.tsf_bin)
  // =====================================================================
  // analysis.tsf has the tables of analysis.tdf that do not concern ion mobility (Frames, MzCalibration, GlobalMetadata,
  // FrameMsMsInfo, MaldiFrameInfo). analysis.tsf_bin holds a block per frame, at the byte offset Frames.TimsId: the size
  // of the block (uint32), the size of the line spectrum (uint32), the line spectrum as one zstd frame (NumPeaks
  // fractional TOF indices as double, then their NumPeaks intensities as float, little-endian), then the profile
  // spectrum, which is not read. Checked against the Bruker SDK (TIMSCONVERT 2.0.0) on a MALDI spot, a MALDI imaging and
  // an LC-MS run (MassIVE MSV000088438, MSV000095813): the same peaks, and m/z within 1e-9 ppm.

  // Throws for the options of Config that concern ion mobility or DDA-PASEF precursors, which TSF data does not have.
  // Every such option of Config is listed here (a new one has to be added).
  static void rejectIonMobilityOptions(const std::string& path, const Config& config)
  {
    using Strategy = Config::TimsCalibrationStrategy;
    const Config defaults;
    std::string names;
    const auto check = [&names](bool set, const char* name) { if (set) names += (names.empty() ? "" : ", ") + std::string(name); };
    check(imRangeSet(config), "im_min/im_max");
    check(config.ms1_centroid_algo != defaults.ms1_centroid_algo, "ms1_centroid_algo");
    check(config.ms2_centroid_algo != defaults.ms2_centroid_algo, "ms2_centroid_algo");
    check(config.ms1_centroid_mz_ppm != defaults.ms1_centroid_mz_ppm, "ms1_centroid_mz_ppm");
    check(config.ms1_centroid_im_pct != defaults.ms1_centroid_im_pct, "ms1_centroid_im_pct");
    check(config.ms1_centroid_max_peaks != defaults.ms1_centroid_max_peaks, "ms1_centroid_max_peaks");
    check(config.ms2_centroid_mz_ppm != defaults.ms2_centroid_mz_ppm, "ms2_centroid_mz_ppm");
    check(config.centroid_valley_factor != defaults.centroid_valley_factor, "centroid_valley_factor");
    check(config.ms1_centroid_min_hill_length != defaults.ms1_centroid_min_hill_length, "ms1_centroid_min_hill_length");
    check(config.ms2_centroid_min_hill_length != defaults.ms2_centroid_min_hill_length, "ms2_centroid_min_hill_length");
    check(config.centroid_max_scan_gap != defaults.centroid_max_scan_gap, "centroid_max_scan_gap");
    check(config.expose_hill_bounds != defaults.expose_hill_bounds, "expose_hill_bounds");
    check(config.isotopic_prefilter != defaults.isotopic_prefilter, "isotopic_prefilter");
    check(config.isotopic_prefilter_tol_ppm != defaults.isotopic_prefilter_tol_ppm, "isotopic_prefilter_tol_ppm");
    check(config.dia_ms2_n_neighbors != defaults.dia_ms2_n_neighbors, "dia_ms2_n_neighbors");
    check(config.dia_ms2_min_support != defaults.dia_ms2_min_support, "dia_ms2_min_support");
    check(config.dia_ms2_centroid != defaults.dia_ms2_centroid, "dia_ms2_centroid");
    check(config.ms1_n_neighbors != defaults.ms1_n_neighbors, "ms1_n_neighbors");
    check(config.ms1_min_support != defaults.ms1_min_support, "ms1_min_support");
    check(config.ms1_max_rt_distance_sec != defaults.ms1_max_rt_distance_sec, "ms1_max_rt_distance_sec");
    check(config.pressure_compensation != defaults.pressure_compensation, "pressure_compensation");
    check(config.tims_calibration_strategy == Strategy::RATIONAL, "tims_calibration_strategy RATIONAL");
    check(config.calibrate != defaults.calibrate, "calibrate");
    check(config.calibration_tolerance != defaults.calibration_tolerance, "calibration_tolerance");
    if (names.empty()) return;
    throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
      "'" + path + "' holds Bruker TSF data (timsTOF without ion mobility), to which these BrukerTimsFile options do not "
      "apply (they concern ion mobility or DDA-PASEF precursors): " + names + ". Leave them at their defaults");
  }

  // m/z of TSF data from the Bruker SDK (timsdata.dll / libtimsdata.so), whose TSF functions open the .d directory. Every
  // call into the SDK holds opentims' bruker_api_mutex(), which opentims holds around its own calls into the SDK
  class TsfSdkTof2MzConverter final : public Tof2MzConverter
  {
  public:
    /// @throws std::runtime_error if the library or one of its TSF functions cannot be loaded, or tsf_open() fails
    TsfSdkTof2MzConverter(const std::string& lib_path, const std::string& d_path) :
      lib_(lib_path), d_path_(d_path)
    {
      tsf_open_ = lib_.symbol_lookup<OpenFunction>("tsf_open");
      tsf_close_ = lib_.symbol_lookup<CloseFunction>("tsf_close");
      tsf_get_last_error_string_ = lib_.symbol_lookup<ErrorFunction>("tsf_get_last_error_string");
      tsf_index_to_mz_ = lib_.symbol_lookup<ConvertFunction>("tsf_index_to_mz");
      tsf_mz_to_index_ = lib_.symbol_lookup<ConvertFunction>("tsf_mz_to_index");
      std::lock_guard<std::mutex> lock(bruker_api_mutex());
      handle_ = tsf_open_(d_path.c_str(), 1); // the recalibrated state, as BrukerTof2MzConverter opens TDF data
      if (handle_ == 0) throw std::runtime_error("tsf_open(" + d_path + ") failed: " + lastError_());
    }

    ~TsfSdkTof2MzConverter() override
    {
      std::lock_guard<std::mutex> lock(bruker_api_mutex());
      if (handle_ != 0) tsf_close_(handle_);
    }

    void convert(uint32_t frame_id, double* mzs, const double* tofs, uint32_t size) override
    {
      std::lock_guard<std::mutex> lock(bruker_api_mutex()); // until the error of this call is read
      if (size > 0 && tsf_index_to_mz_(handle_, frame_id, tofs, mzs, size) == 0)
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, d_path_,
          "frame " + std::to_string(frame_id) + ": Bruker SDK tsf_index_to_mz(): " + lastError_());
      }
    }

    void convert(uint32_t frame_id, double* mzs, const uint32_t* tofs, uint32_t size) override
    {
      const std::vector<double> indices(tofs, tofs + size);
      convert(frame_id, mzs, indices.data(), size);
    }

    void inverse_convert(uint32_t frame_id, uint32_t* tofs, const double* mzs, uint32_t size) override
    {
      std::vector<double> indices(size);
      std::lock_guard<std::mutex> lock(bruker_api_mutex()); // until the error of this call is read
      if (size > 0 && tsf_mz_to_index_(handle_, frame_id, mzs, indices.data(), size) == 0)
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, d_path_,
          "frame " + std::to_string(frame_id) + ": Bruker SDK tsf_mz_to_index(): " + lastError_());
      }
      for (uint32_t i = 0; i < size; ++i) tofs[i] = indices[i] > 0.0 ? static_cast<uint32_t>(indices[i] + 0.5) : 0;
    }

    std::string description() override
    {
      return "Bruker SDK (TSF)";
    }

  private:
    using OpenFunction = uint64_t(const char*, uint32_t);
    using CloseFunction = void(uint64_t);
    using ErrorFunction = uint32_t(char*, uint32_t);
    using ConvertFunction = uint32_t(uint64_t, int64_t, const double*, double*, uint32_t);

    /// Call with bruker_api_mutex() held: the error belongs to the preceding call into the SDK
    std::string lastError_() const
    {
      std::array<char, 1024> buffer{};
      tsf_get_last_error_string_(buffer.data(), static_cast<uint32_t>(buffer.size()));
      buffer.back() = '\0';
      return buffer.data();
    }

    LoadedLibraryHandle lib_;
    std::string d_path_; ///< the .d directory, for the errors of convert() and inverse_convert()
    OpenFunction* tsf_open_ = nullptr;
    CloseFunction* tsf_close_ = nullptr;
    ErrorFunction* tsf_get_last_error_string_ = nullptr;
    ConvertFunction* tsf_index_to_mz_ = nullptr;
    ConvertFunction* tsf_mz_to_index_ = nullptr;
    uint64_t handle_ = 0;
  };

  // The m/z converter for the TSF data in @p d_path, by the rules of openTimsDataHandle() for TDF data: the MzCalibration
  // table (unless LINEAR), else the linear model of GlobalMetadata; replaced by the Bruker SDK if one is given (AUTO,
  // BRUKER_SDK). @p global: the GlobalMetadata table. With an MzCalibration table that OpenMS cannot use (e.g. another
  // ModelType) and no linear model, only the SDK gives m/z (the SDK needs the MzCalibration table as well).
  /// @p calibration: set to the calibration applied (as for openTimsDataHandle()).
  static std::unique_ptr<Tof2MzConverter> openTSFMzConverter(const std::string& d_path, const Config& config,
                                                             const std::map<std::string, std::string>& global,
                                                             std::string& calibration)
  {
    using Strategy = Config::TimsCalibrationStrategy;
    const Strategy strategy = config.tims_calibration_strategy;
    const CalibrationStateChoice state = chooseCalibrationState(d_path, config);
    std::unique_ptr<Tof2MzConverter> converter;
    bool state_unusable = false; // the state cannot be used for m/z
    if (strategy != Strategy::LINEAR && state.id != 0)
    {
      converter = tryCreateMzCalibrationConverter(d_path, state.id);
      state_unusable = !converter;
    }
    if (converter) calibration = state.label;
    if (strategy != Strategy::LINEAR && !converter && (converter = tryCreateMzCalibrationConverter(d_path)))
    {
      calibration = "acquisition (MzCalibration table)";
    }
    if (!converter)
    {
      // linear in sqrt(m/z) over the acquisition range, as opentims' OpenSourceTof2MzConverterFactory for TDF data
      const auto value = [&global](const std::string& key)
      {
        const auto it = global.find(key);
        return it == global.end() ? 0.0 : std::atof(it->second.c_str());
      };
      const double mz_min = value("MzAcqRangeLower"), mz_max = value("MzAcqRangeUpper");
      const double num_samples = value("DigitizerNumSamples");
      if (mz_min > 0.0 && mz_max > mz_min && num_samples >= 1.0)
      {
        if (strategy != Strategy::LINEAR)
        {
          OPENMS_LOG_WARN << "TSF m/z calibration: MzCalibration table not usable, using the linear "
                             "approximation from GlobalMetadata (errors of tens of ppm are possible)" << std::endl;
        }
        const auto software = global.find("AcquisitionSoftware");
        const bool otof_control = software != global.end() && software->second == "Bruker otofControl";
        converter = std::make_unique<OpenSourceTof2MzConverter>(mz_min, mz_max, static_cast<uint32_t>(num_samples), otof_control);
        calibration = "acquisition (linear, GlobalMetadata)";
      }
    }

    if (strategy == Strategy::AUTO || strategy == Strategy::BRUKER_SDK)
    {
      std::string sdk_path = config.bruker_sdk_path;
      if (sdk_path.empty())
      {
        // as UTF-8: std::getenv() returns the ANSI code page on Windows
        if (const std::optional<std::string> env = PathUtils::getEnv("OPENMS_BRUKER_SDK_PATH")) sdk_path = *env;
      }
      if (!sdk_path.empty() && !state.sdk_gives_it)
      {
        if (strategy == Strategy::BRUKER_SDK)
        {
          throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
            "OpenMS opens the Bruker SDK's TSF functions with the latest calibration state only (use_recalibrated_state "
            "= 1), but calibration_state requests " + state.description + " (use the AUTO strategy, or calibration_state -1)");
        }
        OPENMS_LOG_WARN << "Bruker SDK not used: calibration_state requests " << state.description << ", but the Bruker "
                        << "SDK applies only the latest calibration state or, opened without it, the acquisition "
                        << "calibration, never an older state, and OpenMS opens its TSF functions with the latest state "
                        << "(use_recalibrated_state = 1); m/z comes from OpenMS's calibration model instead" << std::endl;
      }
      else if (!sdk_path.empty())
      {
        try
        {
          converter = std::make_unique<TsfSdkTof2MzConverter>(sdk_path, d_path);
          state_unusable = false; // the SDK applies the state
          calibration = state.sdk_label;
          OPENMS_LOG_INFO << "TSF calibration: Bruker SDK (m/z) [" << sdk_path << "]" << std::endl;
          OPENMS_LOG_INFO << BRUKER_SDK_ATTRIBUTION << std::endl;
        }
        catch (const std::exception& e)
        {
          if (strategy == Strategy::BRUKER_SDK)
          {
            throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
              std::string("Bruker SDK failed: ") + e.what());
          }
          // the SDK is optional: say so visibly, then continue without it
          OPENMS_LOG_WARN << "Bruker SDK '" << sdk_path << "' could not be used (" << e.what()
                          << "); continuing without it (m/z from OpenMS's calibration models)" << std::endl;
        }
      }
      else if (strategy == Strategy::BRUKER_SDK)
      {
        throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "Bruker SDK path not set (use OPENMS_BRUKER_SDK_PATH or Config::bruker_sdk_path)");
      }
    }
    if (state_unusable)
    {
      if (state.explicit_id) throw stateNotUsable(state, "m/z");
      OPENMS_LOG_WARN << "Calibration state " << state.id << " cannot be used for m/z (the warning above gives the "
                      << "reason); m/z uses the acquisition calibration" << std::endl;
    }
    if (!converter)
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, d_path,
        "analysis.tsf has no usable m/z calibration: neither an MzCalibration table nor MzAcqRangeLower, MzAcqRangeUpper "
        "and DigitizerNumSamples in GlobalMetadata, and no usable Bruker SDK");
    }
    return converter;
  }

  struct BrukerTimsFile::TSFRun
  {
    struct Frame
    {
      uint32_t id = 0;
      double time = 0.0;      ///< Frames.Time (s)
      int ms_level = 1;       ///< 1 for MsMsType 0, else 2
      uint32_t num_peaks = 0; ///< of the line spectrum
      uint64_t offset = 0;    ///< of the frame's block in analysis.tsf_bin (Frames.TimsId)
    };

    std::string d_path;
    std::vector<Frame> frames; ///< the frames to read, by retention time (MS1 first among equal times)
    std::unordered_map<uint32_t, Precursor> precursors;   ///< of MS/MS frames (FrameMsMsInfo)
    std::unique_ptr<Tof2MzConverter> mz_converter;
    std::string mz_calibration; ///< the calibration of mz_converter, for the output (recordCalibration())

    /// Reads the metadata of the TSF data in the .d directory @p d_path (given by the caller as @p path)
    TSFRun(const std::string& path, const std::string& d_path, const Config& config);
  };

  BrukerTimsFile::TSFRun::TSFRun(const std::string& path, const std::string& d_path, const Config& config) :
    d_path(d_path)
  {
    rejectIonMobilityOptions(path, config);
    SQLite::Database db(d_path + "/analysis.tsf", SQLite::OPEN_READONLY);

    std::map<std::string, std::string> global;
    {
      SQLite::Statement query(db, "SELECT Key, Value FROM GlobalMetadata");
      while (query.executeStep()) global[query.getColumn(0).getString()] = query.getColumn(1).getString();
    }
    // The line spectra of all TSF data checked are zstd-compressed with TimsCompressionType 3
    const auto compression = global.find("TimsCompressionType");
    if (compression != global.end() && std::atoi(compression->second.c_str()) != 3)
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path,
        "Bruker TSF data with TimsCompressionType " + compression->second + " is not supported. Only TimsCompressionType 3 "
        "(zstd-compressed line spectra) can be read");
    }
    checkFrameOffsets(d_path); // before the first spectrum goes to a consumer
    checkDistinctFrameIds(path, d_path);
    // before the consumer gets anything, as for TDF data (opentims in openTimsDataHandle())
    if (!File::readable(d_path + "/analysis.tsf_bin"))
    {
      throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, d_path + "/analysis.tsf_bin");
    }
    mz_converter = openTSFMzConverter(d_path, config, global, mz_calibration);

    std::vector<Frame> all;
    {
      SQLite::Statement query(db, "SELECT Id, Time, MsMsType, NumPeaks, TimsId FROM Frames ORDER BY Id");
      while (query.executeStep())
      {
        Frame frame;
        frame.id = static_cast<uint32_t>(query.getColumn(0).getInt64());
        frame.time = query.getColumn(1).getDouble();
        frame.ms_level = query.getColumn(2).getInt() == 0 ? 1 : 2;
        frame.num_peaks = static_cast<uint32_t>(query.getColumn(3).getInt64());
        // a frame without a block (TimsId NULL) can have no peaks: 0 would be the offset of the first frame's block
        if (query.getColumn(4).isNull() && frame.num_peaks > 0)
        {
          throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path,
            "analysis.tsf is corrupt: frame " + std::to_string(frame.id) + " has " + std::to_string(frame.num_peaks)
            + " peaks, but no offset into analysis.tsf_bin (TimsId NULL)");
        }
        frame.offset = static_cast<uint64_t>(query.getColumn(4).getInt64());
        all.push_back(frame);
      }
    }
    if (all.empty()) return;

    // The frame_id and retention time ranges (one spectrum per frame: selecting frames selects spectra)
    const Config eff = resolveEffectiveConfig(db, config, all.front().id, all.back().id);
    const bool rt_set = config.rt_min_sec > 0.0 || std::isfinite(config.rt_max_sec);
    for (int level = 1; level <= 2; ++level)
    {
      if ((level == 1 && !config.load_ms1) || (level == 2 && !config.load_ms2)) continue;
      for (const Frame& frame : all)
      {
        if (frame.ms_level != level || !frameInRange(frame.id, eff) || (rt_set && !rtInRange(frame.time, config))) continue;
        frames.push_back(frame);
      }
    }
    std::stable_sort(frames.begin(), frames.end(), [](const Frame& a, const Frame& b) { return a.time < b.time; });

    if (config.load_ms2 && db.tableExists("FrameMsMsInfo"))
    {
      SQLite::Statement query(db, "SELECT Frame, TriggerMass, IsolationWidth, PrecursorCharge, CollisionEnergy FROM FrameMsMsInfo");
      while (query.executeStep())
      {
        Precursor precursor;
        precursor.setMZ(query.getColumn(1).getDouble());
        const double width = query.getColumn(2).isNull() ? 0.0 : query.getColumn(2).getDouble();
        precursor.setIsolationWindowLowerOffset(width / 2.0);
        precursor.setIsolationWindowUpperOffset(width / 2.0);
        if (!query.getColumn(3).isNull()) precursor.setCharge(query.getColumn(3).getInt());
        precursor.setActivationMethods({Precursor::ActivationMethod::CID});
        if (!query.getColumn(4).isNull())
        {
          // the meta value "collision energy" in eV (MS:1000045 in mzML), as for DDA-PASEF precursors of TDF data
          DataValue collision_energy(query.getColumn(4).getDouble());
          collision_energy.setUnitType(DataValue::UnitType::UNIT_ONTOLOGY);
          collision_energy.setUnit(266); // UO:0000266 electronvolt
          precursor.setMetaValue("collision energy", collision_energy);
        }
        precursors[static_cast<uint32_t>(query.getColumn(0).getInt64())] = std::move(precursor);
      }
    }
  }

  // The scratch buffers of readTsfPeaks(), kept from frame to frame
  struct TsfPeakBuffers
  {
    std::string compressed, line;
    std::vector<double> indices, mzs;
    std::vector<float> intensities;
  };

  // Reads the @p num_peaks (> 0) peaks of the line spectrum of TSF frame @p frame_id at byte @p offset of @p bin (the
  // analysis.tsf_bin @p bin_path of @p bin_size bytes) into @p spec, with m/z from @p converter.
  static void readTsfPeaks(std::ifstream& bin, const std::string& bin_path, std::uintmax_t bin_size, uint64_t offset,
                           uint32_t frame_id, uint32_t num_peaks, Tof2MzConverter& converter, TsfPeakBuffers& buffers,
                           MSSpectrum& spec)
  {
    const auto corrupt = [&bin_path, frame_id](const std::string& what)
    {
      return Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, bin_path,
                                   "frame " + std::to_string(frame_id) + ": " + what + " (does not match analysis.tsf)");
    };
    const uint32_t n = num_peaks;
    uint32_t header[2] = {0, 0}; // block size, line spectrum size
    bin.seekg(static_cast<std::streamoff>(offset));
    bin.read(reinterpret_cast<char*>(header), sizeof(header));
    if (!bin || header[1] == 0 || header[0] < sizeof(header) || header[1] > header[0] - sizeof(header))
    {
      throw corrupt("no line spectrum block at offset " + std::to_string(offset));
    }
    // the block lies in the file: a corrupt size cannot take more memory than the file has
    if (header[0] > bin_size - offset)
    {
      throw corrupt("a block of " + std::to_string(header[0]) + " bytes at offset " + std::to_string(offset)
                              + " ends behind the end of the file (" + std::to_string(bin_size) + " bytes)");
    }
    buffers.compressed.resize(header[1]);
    bin.read(buffers.compressed.data(), header[1]);
    if (!bin) throw corrupt("truncated line spectrum block");
    const size_t expected = static_cast<size_t>(n) * (sizeof(double) + sizeof(float));
    try
    {
      // at most the size of NumPeaks peaks: a corrupt block cannot take more memory
      ZstdCompression::uncompressData(buffers.compressed.data(), buffers.compressed.size(), buffers.line, expected, expected);
    }
    catch (const Exception::ConversionError& e)
    {
      throw corrupt(std::string("line spectrum for ") + std::to_string(n) + " peaks: " + e.what());
    }
    if (buffers.line.size() != expected)
    {
      throw corrupt("line spectrum of " + std::to_string(buffers.line.size()) + " bytes for " + std::to_string(n) + " peaks");
    }
    buffers.indices.resize(n);
    buffers.intensities.resize(n);
    buffers.mzs.resize(n);
    std::memcpy(buffers.indices.data(), buffers.line.data(), n * sizeof(double));
    std::memcpy(buffers.intensities.data(), buffers.line.data() + n * sizeof(double), n * sizeof(float));
    converter.convert(frame_id, buffers.mzs.data(), buffers.indices.data(), n);
    spec.resize(n);
    for (uint32_t k = 0; k < n; ++k)
    {
      spec[k].setMZ(buffers.mzs[k]);
      spec[k].setIntensity(buffers.intensities[k]);
    }
  }

  void BrukerTimsFile::loadTSF_(TSFRun& run, const SpectrumSink& sink)
  {
    const std::string bin_path = run.d_path + "/analysis.tsf_bin";
    std::ifstream bin(to_path(bin_path), std::ios::binary);
    if (!bin)
    {
      throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, bin_path);
    }
    std::error_code ec;
    const std::uintmax_t bin_size = std::filesystem::file_size(to_path(bin_path), ec);
    if (ec)
    {
      throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, bin_path);
    }
    TsfPeakBuffers buffers;
    const FrameInstrumentSettings instrument_settings(run.d_path + "/analysis.tsf"); // the same tables as in analysis.tdf
    const FrameSpotNames spot_names(run.d_path + "/analysis.tsf");

    startProgress(0, run.frames.size(), "Loading frames");
    for (size_t i = 0; i < run.frames.size(); ++i)
    {
      const TSFRun::Frame& frame = run.frames[i];
      MSSpectrum spec;
      spec.setRT(frame.time);
      spec.setMSLevel(frame.ms_level);
      spec.setType(SpectrumSettings::SpectrumType::CENTROID); // line spectra: centroided by the acquisition
      spec.setNativeID("frame=" + StringUtils::toStr(frame.id));
      instrument_settings.apply(spec);
      if (frame.ms_level == 2)
      {
        const auto precursor = run.precursors.find(frame.id);
        if (precursor != run.precursors.end()) spec.setPrecursors({precursor->second});
      }
      spot_names.apply(spec);

      if (frame.num_peaks > 0)
      {
        readTsfPeaks(bin, bin_path, bin_size, frame.offset, frame.id, frame.num_peaks, *run.mz_converter, buffers, spec);
      }
      sink(spec);
      setProgress(i);
    }
    endProgress();
  }

  // =====================================================================
  // load() overloads
  // =====================================================================
  void BrukerTimsFile::load(const std::string& path, MSExperiment& exp)
  {
    load(path, exp, Config());
  }

  void BrukerTimsFile::load(const std::string& path, MSExperiment& exp, const Config& config)
  {
    rethrowAsParseError(path, [&] { load_(path, exp, config); });
  }

  void BrukerTimsFile::load_(const std::string& path, MSExperiment& exp, const Config& config)
  {
    exp.clear(true);
    const auto unpacked = takeUnpacked_(path); // holds an unpacked .d.zip for this call
    const std::string d_path = unpacked ? unpacked->d_path : path;
    if (config.export_mode != Config::FRAME) rejectMaldiImaging(path, d_path);
    if (detectFormat(d_path) == DataFormat::TSF)
    {
      TSFRun run(path, d_path, config);
      exp.reserveSpaceSpectra(run.frames.size());
      loadTSF_(run, [&exp](MSSpectrum& spec) { exp.addSpectrum(std::move(spec)); });
      loadExperimentalSettings_(path, d_path, exp);
      recordCalibration(exp, run.mz_calibration, "");
      exp.sortSpectra(true); // by RT already; sorts the peaks by m/z
      exp.updateRanges();
      return;
    }
    std::string mz_state_source;
    auto handle = openTimsDataHandle(d_path, config, &exp, &mz_state_source);

    std::string tdf_path = d_path + "/analysis.tdf";

    // Resolve RT range (if any) to an effective frame_id range; also
    // validates the user-supplied frame_id/rt ranges and emits warnings.
    Config eff;
    bool is_dia = false;
    {
      SQLite::Database db(std::string(tdf_path), SQLite::OPEN_READONLY);
      eff = resolveEffectiveConfig(db, config,
                                    handle->min_frame_id(),
                                    handle->max_frame_id());
      is_dia = isDIA(db);
      exp.reserveSpaceSpectra(static_cast<unsigned int>(expectedSpectra(db, *handle, eff, is_dia, &config)));
    }
    keepFrameRangeOfUser(eff, config);

    const FrameInstrumentSettings instrument_settings(tdf_path);
    const FrameSpotNames spot_names(tdf_path);
    const SpectrumSink to_experiment = selectingSink(eff, [&exp, &instrument_settings, &spot_names](MSSpectrum& spec)
    {
      instrument_settings.apply(spec);
      spot_names.apply(spec);
      exp.addSpectrum(std::move(spec));
    });
    Config::ExportMode mode = eff.export_mode;

    if (mode == Config::FRAME)
    {
      loadFrames_(*handle, to_experiment, eff);
    }
    else if (mode == Config::SPECTRUM || (mode == Config::AUTO && !is_dia))
    {
      bool ols_applied = false;
      const std::unique_ptr<Tof2MzConverter> acquisition_mz = precursorAcquisitionMz(d_path, eff, mz_state_source, true);
      loadDDA_(*handle, to_experiment, eff, &ols_applied, acquisition_mz.get());
      exp.setMetaValue("bruker_precursor_mz_calibration", acquisition_mz ? exp.getMetaValue("bruker_mz_calibration").toString()
                                                                         : std::string("acquisition (Precursors table)"));
      if (ols_applied) // the m/z of the MS2 spectra come from the OLS fit
      {
        exp.setMetaValue("bruker_mz_calibration", exp.getMetaValue("bruker_mz_calibration").toString()
                         + "; MS2 spectra OLS-recalibrated from DDA precursors");
      }
    }
    else // AUTO + DIA
    {
      loadDIA_(*handle, to_experiment, eff);
    }

    loadExperimentalSettings_(path, d_path, exp);

    // Sort by RT, interleaved across MS levels, and the peaks of every spectrum by m/z. The loaders emit
    // in that order where they can (see transform()), so there is little left to do here.
    exp.sortSpectra(true);
    exp.updateRanges();
  }

  // =====================================================================
  // transform() overloads
  // =====================================================================
  void BrukerTimsFile::transform(const std::string& path, Interfaces::IMSDataConsumer* consumer)
  {
    transform(path, consumer, Config());
  }

  void BrukerTimsFile::transform(const std::string& path, Interfaces::IMSDataConsumer* consumer, const Config& config)
  {
    rethrowAsParseError(path, [&] { transform_(path, consumer, config); });
  }

  void BrukerTimsFile::transform_(const std::string& path, Interfaces::IMSDataConsumer* consumer, const Config& config)
  {
    const auto unpacked = takeUnpacked_(path); // holds an unpacked .d.zip for this call
    const std::string d_path = unpacked ? unpacked->d_path : path;
    if (config.export_mode != Config::FRAME) rejectMaldiImaging(path, d_path);
    if (detectFormat(d_path) == DataFormat::TSF)
    {
      // One spectrum per frame, read in order of retention time
      TSFRun run(path, d_path, config);
      callConsumer([&] { consumer->setExpectedSize(run.frames.size(), 0); });
      ExperimentalSettings settings;
      loadExperimentalSettings_(path, d_path, settings);
      recordCalibration(settings, run.mz_calibration, "");
      callConsumer([&] { consumer->setExperimentalSettings(settings); });
      loadTSF_(run, [consumer](MSSpectrum& spec)
      {
        spec.sortByPosition(); // by m/z, as load() returns them
        callConsumer([&] { consumer->consumeSpectrum(spec); });
      });
      return;
    }
    ExperimentalSettings settings;
    std::string mz_state_source;
    auto handle = openTimsDataHandle(d_path, config, &settings, &mz_state_source);

    std::string tdf_path = d_path + "/analysis.tdf";
    SQLite::Database db(std::string(tdf_path), SQLite::OPEN_READONLY);

    Config eff = resolveEffectiveConfig(db, config,
                                        handle->min_frame_id(),
                                        handle->max_frame_id());

    bool is_dia = isDIA(db);
    Config::ExportMode mode = eff.export_mode;

    const size_t expected = expectedSpectra(db, *handle, eff, is_dia, &config);
    callConsumer([&] { consumer->setExpectedSize(expected, 0); });
    keepFrameRangeOfUser(eff, config);

    // Populate source file metadata (same as load())
    loadExperimentalSettings_(path, d_path, settings);
    // The consumer gets the settings before the DDA loader fits the OLS recalibration (Config::calibrate) of the linear
    // m/z model, which load() records only when it was applied: say that it was requested
    if (mode != Config::FRAME && !(is_dia && mode != Config::SPECTRUM) && eff.load_ms2 && eff.calibrate
        && dynamic_cast< ::OpenSourceTof2MzConverter*>(handle->tof2mz_converter.get()) != nullptr)
    {
      settings.setMetaValue("bruker_mz_calibration", settings.getMetaValue("bruker_mz_calibration").toString()
                            + "; OLS recalibration of the MS2 spectra from DDA precursors requested");
    }
    // loadDDA_() reads the run below, as in load()
    const bool dda = mode != Config::FRAME && !(is_dia && mode != Config::SPECTRUM);
    const std::unique_ptr<Tof2MzConverter> acquisition_mz = precursorAcquisitionMz(d_path, eff, mz_state_source, dda);
    if (dda)
    {
      settings.setMetaValue("bruker_precursor_mz_calibration", acquisition_mz ? settings.getMetaValue("bruker_mz_calibration").toString()
                                                                              : std::string("acquisition (Precursors table)"));
    }
    callConsumer([&] { consumer->setExperimentalSettings(settings); });

    const FrameInstrumentSettings instrument_settings(tdf_path);
    const FrameSpotNames spot_names(tdf_path);
    const auto run_loader = [&](const SpectrumSink& emit)
    {
      const SpectrumSink sink = selectingSink(eff, [&emit, &instrument_settings, &spot_names](MSSpectrum& spec)
      {
        instrument_settings.apply(spec);
        spot_names.apply(spec);
        emit(spec);
      });
      if (mode == Config::FRAME)
        loadFrames_(*handle, sink, eff);
      else if (is_dia && mode != Config::SPECTRUM)
        loadDIA_(*handle, sink, eff);
      else
        loadDDA_(*handle, sink, eff, nullptr, acquisition_mz.get());
    };

    // Checked before the first spectrum goes to the consumer: a writer that has started cannot take it back
    if (emitsInRTOrder(*handle, eff, is_dia) && frameTimesAscending(*handle, eff))
    {
      // The spectra go to the consumer as they are read, in the order and form load() returns them
      double last_rt = -std::numeric_limits<double>::infinity();
      run_loader([&](MSSpectrum& spec)
      {
        if (spec.getRT() < last_rt)
        {
          // cannot happen after the checks above, unless a loader and emitsInRTOrder() disagree
          throw Exception::Postcondition(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                         "BrukerTimsFile::transform(): spectra are read in order of retention time");
        }
        last_rt = spec.getRT();
        spec.sortByPosition(); // by m/z; all but a few arrive sorted
        callConsumer([&] { consumer->consumeSpectrum(spec); });
      });
    }
    else
    {
      // Not read in order of retention time: the whole run is loaded and put in order first
      OPENMS_LOG_INFO << "BrukerTimsFile::transform(): this configuration needs the whole run in memory" << std::endl;
      MSExperiment exp;
      run_loader([&exp](MSSpectrum& spec) { exp.addSpectrum(std::move(spec)); });
      exp.sortSpectra(true);
      for (auto& spec : exp)
      {
        callConsumer([&] { consumer->consumeSpectrum(spec); });
      }
    }
  }

  // =====================================================================
  // loadDDA_: MS1 frames (IM_PEAK) + MS2 spectra (scalar IM)
  // =====================================================================
  void BrukerTimsFile::loadDDA_(TimsDataHandle& handle, const SpectrumSink& sink, const Config& config, bool* ols_applied,
                                Tof2MzConverter* acquisition_mz)
  {
    if (ols_applied) *ols_applied = false;
    std::string tdf_path = handle.get_tims_dir_path() + "/analysis.tdf";
    SQLite::Database db(std::string(tdf_path), SQLite::OPEN_READONLY);

    // Collect the MS1 frame IDs (the MS2 frames are referenced by the precursors below)
    std::vector<uint32_t> ms1_frame_ids;
    size_t ms2_frame_count = 0;

    for (uint32_t fid = handle.min_frame_id(); fid <= handle.max_frame_id(); ++fid)
    {
      if (!frameInRange(fid, config)) continue;
      if (!handle.has_frame(fid)) continue;
      TimsFrame& frame = handle.get_frame(fid);
      if (frame.msms_type == 0)
        ms1_frame_ids.push_back(fid);
      else
        ++ms2_frame_count;
    }
    trimToRTRange(ms1_frame_ids, handle, config, config.ms1_n_neighbors);
    warnPartialMS1AggregationConfig(config, ms1_frame_ids.size());

    // Read DDA precursors from SQL. Drop entries whose MS2 frame is outside
    // the active range; the existing has_frame() safety checks in the loops
    // downstream silently skip any orphans, but stripping them here keeps
    // progress counts and the precursor_groups loop honest.
    std::vector<DDAPrecursorInfo> precursor_entries;
    std::optional<Precursor::ActivationMethod> fragmentation_mode;
    if (config.load_ms2)
    {
      precursor_entries = readDDAPrecursors(db);
      if (acquisition_mz != nullptr) moveIntoCalibrationState(precursor_entries, *acquisition_mz, handle);
      fragmentation_mode = readFragmentationMode(db);
      // Without PASEF precursors or windows, the MS1 frames are all there is to read as DDA data
      if (ms2_frame_count > 0 && precursor_entries.empty())
      {
        OPENMS_LOG_WARN << "Warning: the run has " << ms2_frame_count << " MS2 frame(s) but analysis.tdf lists no "
                        << "DDA-PASEF precursors or isolation windows for them (table PasefFrameMsMsInfo), so only its "
                        << "MS1 frames are read as DDA data. "
                        << "Export mode FRAME reads every frame." << std::endl;
      }
    }
    const bool range_active =
      (config.frame_id_min != 0) ||
      (config.frame_id_max != std::numeric_limits<uint32_t>::max());
    if (range_active)
    {
      // Tally how many distinct precursors had at least one source MS2 frame
      // dropped by the range filter (= partial reconstruction). One-shot
      // warning at the end so the user knows the reconstruction is partial
      // at the range boundaries.
      std::map<int, std::pair<size_t, size_t>> per_pid_kept_dropped;  // pid -> (kept, dropped)
      for (const auto& e : precursor_entries)
      {
        auto& kd = per_pid_kept_dropped[e.precursor_id];
        if (frameInRange(e.frame_id, config)) ++kd.first;
        else                                   ++kd.second;
      }
      size_t partial = 0;
      size_t fully_dropped = 0;
      for (const auto& [pid, kd] : per_pid_kept_dropped)
      {
        if (kd.first == 0)                      ++fully_dropped;
        else if (kd.second > 0)                 ++partial;
      }
      if (partial > 0)
      {
        OPENMS_LOG_WARN << "Warning: " << partial
                        << " DDA precursor(s) had source MS2 frames outside the active "
                        << "frame range [" << config.frame_id_min << ", "
                        << config.frame_id_max << "]; their MS2 spectra will be "
                        << "reconstructed from the in-range subset only (partial "
                        << "spectra). Widen the range to avoid this." << std::endl;
      }
      if (fully_dropped > 0)
      {
        OPENMS_LOG_INFO << fully_dropped
                        << " DDA precursor(s) fully outside the active frame range "
                        << "were skipped." << std::endl;
      }
    }
    precursor_entries.erase(
      std::remove_if(precursor_entries.begin(), precursor_entries.end(),
                     [&config](const DDAPrecursorInfo& e) {
                       return !frameInRange(e.frame_id, config);
                     }),
      precursor_entries.end());

    // The ion mobility of a precursor: its position in the Precursors table (ScanNumber, a fractional scan number,
    // converted with the mobility calibration of its parent MS1 frame), as Bruker's software and other readers
    // (timsrust, alphatims) report it. A precursor without a position gets @p fragment_im, the intensity-weighted
    // mean ion mobility of its fragment peaks (which this reader reported for every precursor before).
    // A window without a precursor gets the ion mobility of the middle of its isolated scans [scan_begin, scan_end):
    // the mean of its few fragment peaks would scatter.
    const auto hasOwnIonMobility = [](const DDAPrecursorInfo& e)
    {
      return !e.has_precursor || (std::isfinite(e.scan_number) && e.scan_number >= 0.0);
    };
    const auto precursorIonMobility = [&handle, &hasOwnIonMobility](const DDAPrecursorInfo& e, double fragment_im)
    {
      if (!hasOwnIonMobility(e)) return fragment_im;
      if (!e.has_precursor)
      {
        const double middle = e.scan_end > e.scan_begin ? (e.scan_begin + e.scan_end - 1) / 2.0 : e.scan_begin;
        double im = 0.0;
        handle.scan2inv_ion_mobility_converter->convert(e.frame_id, &im, &middle, 1);
        return im;
      }
      const uint32_t frame = (e.parent_frame > 0 && handle.has_frame(static_cast<uint32_t>(e.parent_frame)))
                               ? static_cast<uint32_t>(e.parent_frame) : e.frame_id;
      // the converter takes the fractional scan number directly (no interpolation between integer scans)
      double im = 0.0;
      handle.scan2inv_ion_mobility_converter->convert(frame, &im, &e.scan_number, 1);
      return im;
    };

    // Config::rt_selects_spectra: keep the precursors whose spectra lie in the retention time range, with all of their
    // frames. A precursor spectrum gets the mean time of its frames, summed in the same order as emit_precursor does.
    // Config::im_min/im_max: leave out the precursors whose ion mobility (precursorIonMobility()) lies outside the ion
    // mobility range. A precursor without a position in the Precursors table gets the mean ion mobility of its fragment
    // peaks, which lies in its isolated scans: it is left out if they all lie outside the range.
    const bool select_rt = selectsSpectraByRT(config);
    const bool select_im = config.load_ms2 && imRangeSet(config);
    if (select_rt || select_im)
    {
      struct Selection
      {
        double rt_sum = 0.0;
        size_t entries = 0;
        double im_lo = std::numeric_limits<double>::infinity();
        double im_hi = -std::numeric_limits<double>::infinity();
      };
      std::map<int, Selection> per_precursor;
      for (const auto& e : precursor_entries)
      {
        Selection& sel = per_precursor[e.precursor_id];
        ++sel.entries;
        if (!handle.has_frame(e.frame_id)) continue;
        sel.rt_sum += handle.get_frame(e.frame_id).time;
        if (select_im && hasOwnIonMobility(e))
        {
          // the ion mobility the spectrum gets (the same for all entries of the precursor)
          const double im = precursorIonMobility(e, 0.0);
          sel.im_lo = std::min(sel.im_lo, im);
          sel.im_hi = std::max(sel.im_hi, im);
        }
        else if (select_im && e.scan_end > e.scan_begin)
        {
          // the peaks are taken from the scans [scan_begin, scan_end)
          const uint32_t scans[2] = {e.scan_begin, e.scan_end - 1};
          double ims[2] = {0.0, 0.0};
          handle.scan2inv_ion_mobility_converter->convert(e.frame_id, ims, scans, 2);
          sel.im_lo = std::min({sel.im_lo, ims[0], ims[1]});
          sel.im_hi = std::max({sel.im_hi, ims[0], ims[1]});
        }
      }
      // a margin for the rounding of the mean ion mobility of a spectrum, relative to the finite bounds
      const double im_scale = std::max(std::isfinite(config.im_max) ? std::abs(config.im_max) : 0.0, std::abs(config.im_min));
      const double im_margin = 1e-9 * std::max(1.0, im_scale);
      precursor_entries.erase(
        std::remove_if(precursor_entries.begin(), precursor_entries.end(),
                       [&](const DDAPrecursorInfo& e) {
                         const Selection& sel = per_precursor[e.precursor_id];
                         if (select_rt && !rtInRange(sel.rt_sum / static_cast<double>(sel.entries), config)) return true;
                         return select_im && sel.im_lo <= sel.im_hi &&
                                (sel.im_hi < config.im_min - im_margin || sel.im_lo > config.im_max + im_margin);
                       }),
        precursor_entries.end());
    }

    // Group by precursor ID
    std::map<int, std::vector<const DDAPrecursorInfo*>> precursor_groups;
    for (const auto& entry : precursor_entries)
    {
      precursor_groups[entry.precursor_id].push_back(&entry);
    }

    uint32_t num_ms2 = static_cast<uint32_t>(precursor_groups.size());
    const size_t ms1_to_emit = config.load_ms1 ? ms1_frame_ids.size() : 0;

    startProgress(0, ms1_to_emit + num_ms2, "Loading DDA-PASEF data");
    Size progress_count = 0;

    // --- MS1 frames ---
    MS1SpectrumReader ms1_reader(handle, ms1_frame_ids, config);
    const auto emit_ms1 = [&](size_t i)
    {
      MSSpectrum spec;
      ms1_reader.read(i, spec);
      sink(spec);
      setProgress(++progress_count);
    };

    // The spectra are emitted in order of retention time, MS1 frames and precursors interleaved. With OLS
    // recalibration all MS1 frames come first instead: they are read with the calibration of the file,
    // the MS2 spectra with the one fitted below.
    const bool in_rt_order = emitsInRTOrder(handle, config, /*is_dia=*/false);
    if (!config.load_ms2 || !in_rt_order)
    {
      ms1_reader.readFirst(ms1_to_emit);
      for (size_t i = 0; i < ms1_to_emit; ++i) emit_ms1(i);
      ms1_reader.finish();
    }

    if (!config.load_ms2)
    {
      // MS1 only: no MS2 frame is decoded. The OLS recalibration below is fitted on MS2
      // frames and applied after the MS1 frames were read, so it would not change the result.
      endProgress();
      ms1_reader.reportCapSummary();
      return;
    }

    // --- MS2 spectra (one per precursor, reconstructed from frames) ---
    // Pre-extract frame data for all MS2 frames that are referenced by precursors.
    // Cache: frame_id -> (scan_ids, intensities, mzs, inv_ion_mobilities)
    struct FrameData
    {
      std::vector<uint32_t> scan_ids;
      std::vector<uint32_t> tofs;
      std::vector<uint32_t> intensities;
      std::vector<double> mzs;
      std::vector<double> inv_ion_mobilities;
      std::vector<uint32_t> scan_offsets; // scan_offsets[s] = first peak index for scan s; size = num_scans + 1
      double rt = 0.0;

      // Get peak index range [begin, end) for scans in [scan_begin, scan_end)
      std::pair<uint32_t, uint32_t> peakRangeForScans(uint32_t scan_begin, uint32_t scan_end) const
      {
        if (scan_offsets.empty() || scan_begin >= scan_offsets.size() - 1) return {0, 0};
        scan_end = std::min(scan_end, static_cast<uint32_t>(scan_offsets.size() - 1));
        return {scan_offsets[scan_begin], scan_offsets[scan_end]};
      }
    };

    // Extract data for needed frames (lazy, on demand per precursor group)
    // We cache extracted frame data to avoid re-extraction when multiple
    // precursors share the same frame. A frame leaves the cache with the last
    // precursor entry that needs it, so the cache holds a few frames, not the run.
    std::unordered_map<uint32_t, FrameData> frame_cache;
    std::unordered_map<uint32_t, uint32_t> frame_uses; // precursor entries that still need the frame
    for (const auto& entry : precursor_entries)
    {
      if (handle.has_frame(entry.frame_id)) ++frame_uses[entry.frame_id];
    }

    auto getFrameData = [&](uint32_t frame_id) -> const FrameData&
    {
      auto it = frame_cache.find(frame_id);
      if (it != frame_cache.end()) return it->second;

      TimsFrame& frame = handle.get_frame(frame_id);
      FrameData fd;
      fd.rt = frame.time;

      if (frame.num_peaks > 0)
      {
        fd.scan_ids.resize(frame.num_peaks);
        fd.tofs.resize(frame.num_peaks);
        fd.intensities.resize(frame.num_peaks);
        fd.mzs.resize(frame.num_peaks);
        fd.inv_ion_mobilities.resize(frame.num_peaks);

        frame.save_to_buffs(nullptr, fd.scan_ids.data(), fd.tofs.data(),
                            fd.intensities.data(), fd.mzs.data(),
                            fd.inv_ion_mobilities.data(), nullptr);

        // Build scan_offsets for O(1) scan-range lookups.
        // Peaks are ordered by scan (opentims fills scan_ids monotonically).
        fd.scan_offsets.resize(frame.num_scans + 1, frame.num_peaks);
        uint32_t current_scan = 0;
        fd.scan_offsets[0] = 0;
        for (uint32_t p = 0; p < frame.num_peaks; ++p)
        {
          while (current_scan < fd.scan_ids[p])
          {
            ++current_scan;
            fd.scan_offsets[current_scan] = p;
          }
        }
        // Fill remaining scans that have no peaks
        for (uint32_t s = current_scan + 1; s <= frame.num_scans; ++s)
        {
          fd.scan_offsets[s] = frame.num_peaks;
        }
      }

      auto result = frame_cache.emplace(frame_id, std::move(fd));
      return result.first->second;
    };

    // OLS recalibration for DDA (when config.calibrate == true)
    const double cal_tol = (config.calibration_tolerance > 0.0) ? config.calibration_tolerance : 0.1;
    const bool open_source_mz = dynamic_cast< ::OpenSourceTof2MzConverter*>(handle.tof2mz_converter.get()) != nullptr;
    if (config.calibrate && !open_source_mz)
    {
      // The OLS fit is linear in sqrt(m/z); it would replace a more accurate stored calibration
      OPENMS_LOG_INFO << "OLS m/z recalibration skipped: m/z comes from "
                      << handle.tof2mz_converter->description() << "." << std::endl;
    }
    if (config.calibrate && open_source_mz)
    {
      // Collect (tof_index, sqrt(monoisotopic_mz)) pairs for regression
      std::vector<double> tof_vals;
      std::vector<double> sqrt_mz_vals;

      auto fit_uses = frame_uses; // this pass goes through all entries once, as the one below does
      for (const auto& entry : precursor_entries)
      {
        if (!handle.has_frame(entry.frame_id)) continue;
        const bool last_use = (--fit_uses[entry.frame_id] == 0);
        if (!(std::isnan(entry.monoisotopic_mz) || entry.monoisotopic_mz <= 0.0))
        {
          const FrameData& fd = getFrameData(entry.frame_id);

          // Find the highest-intensity peak in the scan range [scan_begin, scan_end)
          auto [p_begin, p_end] = fd.peakRangeForScans(entry.scan_begin, entry.scan_end);
          double best_intensity = -1.0;
          uint32_t best_tof = 0;
          double best_mz = 0.0;

          for (uint32_t p = p_begin; p < p_end; ++p)
          {
            if (static_cast<double>(fd.intensities[p]) > best_intensity)
            {
              best_intensity = static_cast<double>(fd.intensities[p]);
              best_tof = fd.tofs[p];
              best_mz = fd.mzs[p];
            }
          }

          if (best_intensity > 0.0 &&
              std::abs(best_mz - entry.monoisotopic_mz) < cal_tol)
          {
            tof_vals.push_back(static_cast<double>(best_tof));
            sqrt_mz_vals.push_back(std::sqrt(entry.monoisotopic_mz));
          }
        }
        if (last_use) frame_cache.erase(entry.frame_id);
      }

      if (tof_vals.size() >= 2)
      {
        // Simple OLS regression: sqrt(mz) = intercept + slope * tof
        double n = static_cast<double>(tof_vals.size());
        double sum_x = 0, sum_y = 0, sum_xy = 0, sum_xx = 0;
        for (size_t i = 0; i < tof_vals.size(); ++i)
        {
          sum_x += tof_vals[i];
          sum_y += sqrt_mz_vals[i];
          sum_xy += tof_vals[i] * sqrt_mz_vals[i];
          sum_xx += tof_vals[i] * tof_vals[i];
        }
        double denom = n * sum_xx - sum_x * sum_x;
        if (std::abs(denom) > 1e-15)
        {
          double new_slope = (n * sum_xy - sum_x * sum_y) / denom;
          double new_intercept = (sum_y - new_slope * sum_x) / n;

          OPENMS_LOG_INFO << "OLS recalibration: " << tof_vals.size() << " calibration points, "
                          << "new intercept=" << new_intercept << ", slope=" << new_slope << std::endl;

          // Update the converter
          auto* converter = dynamic_cast< ::OpenSourceTof2MzConverter*>(handle.tof2mz_converter.get());
          if (converter)
          {
            converter->updateCalibration(new_intercept, new_slope);
            if (ols_applied) *ols_applied = true;
            // Clear the frame cache so frames are re-extracted with new calibration
            frame_cache.clear();
          }
          else
          {
            OPENMS_LOG_WARN << "Warning: OLS recalibration requested but converter type is not OpenSourceTof2MzConverter" << std::endl;
          }
        }
      }
      else
      {
        OPENMS_LOG_WARN << "Warning: OLS recalibration requested but only "
                        << tof_vals.size() << " calibration points found (need >= 2)" << std::endl;
      }
    }

    // Build one MS2 spectrum per precursor
    // TOF-domain smoothing and centroiding windows (matching timsrust defaults)
    constexpr uint32_t SMOOTH_WINDOW = 1;
    constexpr uint32_t CENTROID_WINDOW = 1;

    // The native ID of the spectrum of precursor @p prec_id, whose first entry is @p first_entry (see the comment in
    // emit_precursor)
    const auto setSpectrumID = [](MSSpectrum& spec, const DDAPrecursorInfo& first_entry, const int prec_id)
    {
      const std::string frame_scan = "frame=" + StringUtils::toStr(first_entry.frame_id)
                                     + " scan=" + StringUtils::toStr(first_entry.scan_begin);
      if (!first_entry.has_precursor)
      {
        spec.setNativeID(frame_scan);
        return;
      }
      spec.setNativeID(frame_scan + " precursor=" + StringUtils::toStr(prec_id));
      spec.setMetaValue("bruker_precursor_id", prec_id);
    };

    // The activation of the precursor with the PasefFrameMsMsInfo rows @p entries: their collision energy as the meta
    // value "collision energy" in eV (MS:1000045 in mzML), as the Thermo reader sets it (left out if the rows have
    // different ones), and the fragmentation mode of the run, if it records one (see readFragmentationMode())
    const auto setActivation = [&fragmentation_mode](Precursor& prec, const std::vector<const DDAPrecursorInfo*>& entries)
    {
      const double energy = entries.front()->collision_energy;
      if (std::all_of(entries.begin(), entries.end(), [energy](const DDAPrecursorInfo* e) { return e->collision_energy == energy; }))
      {
        DataValue collision_energy(energy);
        collision_energy.setUnitType(DataValue::UnitType::UNIT_ONTOLOGY);
        collision_energy.setUnit(266); // UO:0000266 electronvolt
        prec.setMetaValue("collision energy", collision_energy);
      }
      if (fragmentation_mode) prec.setActivationMethods({*fragmentation_mode});
    };

    // Builds the MS2 spectrum of one precursor and emits it; nothing is emitted if no peak is left
    const auto emit_precursor = [&](const int prec_id, const std::vector<const DDAPrecursorInfo*>& entries)
    {
      // Collect raw peaks (TOF space) from all frames for this precursor
      std::vector<uint32_t> all_tofs;
      std::vector<uint64_t> all_intensities;
      std::vector<double> all_im;
      // m/z of each raw peak as converted for its own frame (exact per-frame calibration)
      std::vector<double> all_frame_mz;
      double rt_sum = 0.0;
      // Valid frame used to convert merged TOF centroids back to m/z. The Bruker SDK
      // calibrates per frame and rejects frame id 0, so it must be a real frame.
      uint32_t ref_frame_id = 0;

      for (const DDAPrecursorInfo* entry : entries)
      {
        if (!handle.has_frame(entry->frame_id)) continue;
        if (ref_frame_id == 0) ref_frame_id = entry->frame_id;

        const FrameData& fd = getFrameData(entry->frame_id);
        rt_sum += fd.rt;

        // Extract peaks in the scan range [scan_begin, scan_end) via precomputed offsets
        auto [p_begin, p_end] = fd.peakRangeForScans(entry->scan_begin, entry->scan_end);
        for (uint32_t p = p_begin; p < p_end; ++p)
        {
          all_tofs.push_back(fd.tofs[p]);
          all_intensities.push_back(static_cast<uint64_t>(fd.intensities[p]));
          all_im.push_back(fd.inv_ion_mobilities[p]);
          all_frame_mz.push_back(fd.mzs[p]);
        }
        if (--frame_uses[entry->frame_id] == 0) frame_cache.erase(entry->frame_id); // fd is gone
      }

      if (all_tofs.empty())
      {
        return;
      }

      // Branch: HillBased DDA-MS2 centroiding bypasses the TOF-domain pipeline
      // entirely. It converts each raw peak's TOF to m/z, then runs IM-axis
      // hill detection on the resulting (m/z, intensity, IM) triples. Output
      // schema is unchanged: scalar drift_time per spectrum (no per-peak IM
      // array). For DDA-MS2, peaks come from possibly several PASEF frames
      // covering one precursor; per-frame IM-calibration jitter is absorbed
      // by the linker (it chains across IM-sorted scans by m/z proximity, not
      // IM proximity). Greedy/Off paths fall through to the existing TOF
      // pipeline below.
      const auto dda_ms2_algo = effectiveMS2Algo(config, /*emit_warnings=*/false);
      if (dda_ms2_algo == BrukerTimsFile::Config::CentroidAlgo::HILL_BASED)
      {
        std::vector<double> hb_mz = std::move(all_frame_mz);
        std::vector<double> hb_int(all_tofs.size());
        for (std::size_t i = 0; i < all_tofs.size(); ++i)
        {
          hb_int[i] = static_cast<double>(all_intensities[i]);
        }
        Internal::PASEFHillCentroider::Params p;
        p.mz_tol_ppm        = static_cast<double>(config.ms2_centroid_mz_ppm);
        p.valley_factor     = config.centroid_valley_factor;
        p.min_hill_length   = config.ms2_centroid_min_hill_length;
        auto centroids = Internal::PASEFHillCentroider::centroidFrame(
            hb_mz.data(), hb_int.data(), all_im.data(),
            all_tofs.size(), p);

        if (centroids.empty())
        {
          return;
        }

        std::vector<double> all_mz, all_intensity_d;
        std::vector<double> kept_im;
        all_mz.reserve(centroids.size());
        all_intensity_d.reserve(centroids.size());
        kept_im.reserve(centroids.size());
        for (const auto& c : centroids)
        {
          all_mz.push_back(c.mz);
          all_intensity_d.push_back(c.intensity);
          kept_im.push_back(c.im_apex);
        }

        std::vector<size_t> sort_idx(all_mz.size());
        std::iota(sort_idx.begin(), sort_idx.end(), 0u);
        std::sort(sort_idx.begin(), sort_idx.end(),
                  [&all_mz](size_t a, size_t b) { return all_mz[a] < all_mz[b]; });

        double im_weighted_sum = 0.0;
        double intensity_sum = 0.0;
        for (std::size_t i = 0; i < all_mz.size(); ++i)
        {
          im_weighted_sum += kept_im[i] * all_intensity_d[i];
          intensity_sum   += all_intensity_d[i];
        }
        double scalar_im = (intensity_sum > 0.0) ? (im_weighted_sum / intensity_sum) : 0.0;

        const DDAPrecursorInfo* first_entry = entries.front();
        double avg_rt = rt_sum / static_cast<double>(entries.size());
        const double precursor_im = precursorIonMobility(*first_entry, scalar_im);
        const double precursor_mz = first_entry->selectedMZ();

        MSSpectrum spec;
        spec.setRT(avg_rt);
        spec.setMSLevel(2);
        spec.setDriftTime(precursor_im);
        spec.setDriftTimeUnit(DriftTimeUnit::VSSC);
        spec.setType(SpectrumSettings::SpectrumType::CENTROID);
        setSpectrumID(spec, *first_entry, prec_id);

        spec.reserve(all_mz.size());
        for (size_t idx : sort_idx)
        {
          Peak1D peak;
          peak.setMZ(all_mz[idx]);
          peak.setIntensity(all_intensity_d[idx]);
          spec.push_back(peak);
        }

        Precursor prec;
        prec.setMZ(precursor_mz);
        prec.setCharge(first_entry->charge);
        if (!std::isnan(first_entry->intensity))
          prec.setIntensity(static_cast<float>(first_entry->intensity));
        prec.setDriftTime(precursor_im);
        prec.setDriftTimeUnit(DriftTimeUnit::VSSC);
        setActivation(prec, entries);
        double iso_offset_lower = first_entry->isolation_width / 2.0 +
                                  (precursor_mz - first_entry->isolation_mz);
        double iso_offset_upper = first_entry->isolation_width / 2.0 -
                                  (precursor_mz - first_entry->isolation_mz);
        prec.setIsolationWindowLowerOffset(std::max(0.0, iso_offset_lower));
        prec.setIsolationWindowUpperOffset(std::max(0.0, iso_offset_upper));
        std::vector<Precursor> precursors;
        precursors.push_back(std::move(prec));
        spec.setPrecursors(std::move(precursors));

        sink(spec);
        return;
      }

      // --- TOF-domain processing pipeline (ported from timsrust) ---
      // Step 1: group_and_sum — sort by TOF, merge duplicates
      // We need to co-sort IM values with the TOF/intensity arrays.
      // Build a sort order, apply it, then group.
      {
        std::vector<size_t> order(all_tofs.size());
        std::iota(order.begin(), order.end(), size_t(0));
        std::sort(order.begin(), order.end(),
                  [&all_tofs](size_t a, size_t b) { return all_tofs[a] < all_tofs[b]; });

        std::vector<uint32_t> sorted_tofs(all_tofs.size());
        std::vector<uint64_t> sorted_int(all_intensities.size());
        std::vector<double> sorted_im(all_im.size());
        for (size_t i = 0; i < order.size(); ++i)
        {
          sorted_tofs[i] = all_tofs[order[i]];
          sorted_int[i] = all_intensities[order[i]];
          sorted_im[i] = all_im[order[i]];
        }

        // Merge consecutive entries with same TOF index (intensity-weighted IM merge)
        size_t write = 0;
        for (size_t read = 0; read < sorted_tofs.size(); ++read)
        {
          if (write > 0 && sorted_tofs[read] == all_tofs[write - 1])
          {
            // Weighted IM update: new_im = (old_im * old_int + new_im * new_int) / total_int
            double total = static_cast<double>(all_intensities[write - 1] + sorted_int[read]);
            if (total > 0)
              all_im[write - 1] = (all_im[write - 1] * static_cast<double>(all_intensities[write - 1])
                                   + sorted_im[read] * static_cast<double>(sorted_int[read])) / total;
            all_intensities[write - 1] += sorted_int[read];
          }
          else
          {
            all_tofs[write] = sorted_tofs[read];
            all_intensities[write] = sorted_int[read];
            all_im[write] = sorted_im[read];
            ++write;
          }
        }
        all_tofs.resize(write);
        all_intensities.resize(write);
        all_im.resize(write);
      }

      // Step 2: smooth — symmetric neighbor intensity sharing in TOF space
      smoothTofSpectrum(all_tofs, all_intensities, SMOOTH_WINDOW);

      // Step 3: centroid — sparse local maximum apex picking in TOF space
      std::vector<bool> keep = findSparseLocalMaxima(all_tofs, all_intensities, CENTROID_WINDOW);

      // Apply centroid mask and convert TOF to m/z
      std::vector<double> all_mz;
      std::vector<double> all_intensity_d;
      std::vector<double> kept_im;
      all_mz.reserve(all_tofs.size());
      all_intensity_d.reserve(all_tofs.size());
      kept_im.reserve(all_tofs.size());

      std::vector<uint32_t> kept_tofs;
      kept_tofs.reserve(all_tofs.size());
      for (size_t i = 0; i < all_tofs.size(); ++i)
      {
        if (keep[i])
        {
          kept_tofs.push_back(all_tofs[i]);
          all_intensity_d.push_back(static_cast<double>(all_intensities[i]));
          kept_im.push_back(all_im[i]);
        }
      }
      // Convert TOF to m/z with the registered converter, in one batch
      all_mz.resize(kept_tofs.size());
      if (!kept_tofs.empty())
      {
        handle.tof2mz_converter->convert(ref_frame_id, all_mz.data(), kept_tofs.data(),
                                         static_cast<uint32_t>(kept_tofs.size()));
      }

      if (all_mz.empty())
      {
        return;
      }

      // Sort by m/z
      std::vector<size_t> sort_idx(all_mz.size());
      std::iota(sort_idx.begin(), sort_idx.end(), 0u);
      std::sort(sort_idx.begin(), sort_idx.end(),
                [&all_mz](size_t a, size_t b) { return all_mz[a] < all_mz[b]; });

      // Compute intensity-weighted mean IM (scalar drift time for DDA MS2)
      double im_weighted_sum = 0.0;
      double intensity_sum = 0.0;
      for (size_t i = 0; i < all_mz.size(); ++i)
      {
        im_weighted_sum += kept_im[i] * all_intensity_d[i];
        intensity_sum += all_intensity_d[i];
      }
      double scalar_im = (intensity_sum > 0.0) ? (im_weighted_sum / intensity_sum) : 0.0;

      // Use the first entry's metadata for the precursor info
      const DDAPrecursorInfo* first_entry = entries.front();
      double avg_rt = rt_sum / static_cast<double>(entries.size());
      const double precursor_im = precursorIonMobility(*first_entry, scalar_im);
      const double precursor_mz = first_entry->selectedMZ();

      MSSpectrum spec;
      spec.setRT(avg_rt);
      spec.setMSLevel(2);
      spec.setDriftTime(precursor_im);
      spec.setDriftTimeUnit(DriftTimeUnit::VSSC);
      spec.setType(SpectrumSettings::SpectrumType::CENTROID);
      // Native ID: "frame=<F> scan=<S> precursor=<P>".
      //
      // This extends the PSI-MS MS:1002818 "Bruker TDF nativeID format"
      // pattern ("frame=<FRAME_ID> scan=<SCAN_ID>") with a trailing
      // "precursor=<Precursors.Id>" token. The extension is REQUIRED for
      // uniqueness under OpenMS's per-precursor aggregation:
      //
      //   - Unlike pwiz/msconvert (which emits one MS2 spectrum per
      //     Bruker PASEF mobility-scan row, where (frame, scan_begin) is
      //     inherently unique), this reader ports timsrust's strategy of
      //     merging all PasefFrameMsMsInfo entries sharing the same
      //     Precursors.Id (potentially across multiple frames) into ONE
      //     aggregated MS2 spectrum — see the loop above and commit
      //     41ce6cfeb (PR #8975). first_entry->(frame_id, scan_begin) is
      //     just the min-ordered row of that group and is NOT guaranteed
      //     unique across distinct precursors (PASEF can co-isolate
      //     multiple precursors in the same (Frame, ScanNumBegin) mobility
      //     window differing only by IsolationMz; multi-cycle precursors
      //     can also collide on their first entry).
      //
      //   - Strict MS:1002818 validators may flag the trailing token, but
      //     the ecosystem convention (pwiz combined mode uses
      //     "merged=N frame=F scanStart=A scanEnd=B" under the SAME
      //     MS:1002818 accession; our own DIA path emits
      //     "frame=F windowGroup=G scan=S") is that vendor-specific
      //     disambiguators are added while keeping MS:1002818. Comet and
      //     Sage dispatch on nativeID content, not the CV accession, so
      //     compatibility is preserved in practice.
      //
      //   - Bruker Precursors.Id is also duplicated as a typed MetaValue
      //     "bruker_precursor_id" for direct programmatic lookup without
      //     parsing the nativeID string.
      //
      //   - A window without a precursor is one PasefFrameMsMsInfo row, so it
      //     gets the plain "frame=<F> scan=<S>" of MS:1002818, and no
      //     "bruker_precursor_id".
      setSpectrumID(spec, *first_entry, prec_id);

      // Copy sorted peak data
      spec.reserve(all_mz.size());
      for (size_t idx : sort_idx)
      {
        Peak1D peak;
        peak.setMZ(all_mz[idx]);
        peak.setIntensity(all_intensity_d[idx]);
        spec.push_back(peak);
      }

      // Precursor metadata
      Precursor prec;
      prec.setMZ(precursor_mz);  // selected ion m/z (monoisotopic, see selectedMZ())
      prec.setCharge(first_entry->charge);
      if (!std::isnan(first_entry->intensity))
        prec.setIntensity(static_cast<float>(first_entry->intensity));
      prec.setDriftTime(precursor_im);
      prec.setDriftTimeUnit(DriftTimeUnit::VSSC);
      setActivation(prec, entries);

      // Isolation window offsets relative to the selected ion m/z
      double iso_offset_lower = first_entry->isolation_width / 2.0 +
                                (precursor_mz - first_entry->isolation_mz);
      double iso_offset_upper = first_entry->isolation_width / 2.0 -
                                (precursor_mz - first_entry->isolation_mz);
      prec.setIsolationWindowLowerOffset(std::max(0.0, iso_offset_lower));
      prec.setIsolationWindowUpperOffset(std::max(0.0, iso_offset_upper));

      std::vector<Precursor> precursors;
      precursors.push_back(std::move(prec));
      spec.setPrecursors(std::move(precursors));

      sink(spec);
    };

    if (!in_rt_order)
    {
      for (const auto& [prec_id, entries] : precursor_groups)
      {
        emit_precursor(prec_id, entries);
        setProgress(++progress_count);
      }
    }
    else
    {
      // MS1 frames and precursors by retention time. A precursor spectrum gets the mean time of its frames
      // (avg_rt above, computed here the same way). Equal times keep MS1 frames first and precursors in
      // the order of their ids, as a stable sort of all spectra by retention time would.
      struct Event
      {
        double rt;
        size_t ms1_index;                                    // of an MS1 frame
        const std::vector<const DDAPrecursorInfo*>* entries; // of a precursor, else nullptr
        int prec_id;
      };
      std::vector<Event> events;
      events.reserve(ms1_to_emit + precursor_groups.size());
      for (size_t i = 0; i < ms1_to_emit; ++i)
      {
        events.push_back({handle.get_frame(ms1_frame_ids[i]).time, i, nullptr, 0});
      }
      for (const auto& [prec_id, entries] : precursor_groups)
      {
        double rt_sum = 0.0;
        for (const DDAPrecursorInfo* entry : entries)
        {
          if (!handle.has_frame(entry->frame_id)) continue;
          rt_sum += handle.get_frame(entry->frame_id).time;
        }
        events.push_back({rt_sum / static_cast<double>(entries.size()), 0, &entries, prec_id});
      }
      std::stable_sort(events.begin(), events.end(), [](const Event& a, const Event& b) { return a.rt < b.rt; });
      std::vector<size_t> ms1_order;
      for (const Event& event : events)
      {
        if (event.entries == nullptr) ms1_order.push_back(event.ms1_index);
      }
      ms1_reader.readInOrder(ms1_order);
      for (const Event& event : events)
      {
        if (event.entries == nullptr)
        {
          emit_ms1(event.ms1_index); // counts progress itself
        }
        else
        {
          emit_precursor(event.prec_id, *event.entries);
          setProgress(++progress_count);
        }
      }
    }
    endProgress();
    ms1_reader.finish();
    ms1_reader.reportCapSummary();
  }


  // =====================================================================
  // loadDIA_: MS1 frames + MS2 frames split by SWATH window
  // =====================================================================
  void BrukerTimsFile::loadDIA_(TimsDataHandle& handle, const SpectrumSink& sink, const Config& config)
  {
    std::string tdf_path = handle.get_tims_dir_path() + "/analysis.tdf";
    SQLite::Database db(std::string(tdf_path), SQLite::OPEN_READONLY);

    // Collect MS1 frame IDs (MS2 frames are mapped via DiaFrameMsMsInfo below)
    std::vector<uint32_t> ms1_frame_ids;

    for (uint32_t fid = handle.min_frame_id(); fid <= handle.max_frame_id(); ++fid)
    {
      if (!frameInRange(fid, config)) continue;
      if (!handle.has_frame(fid)) continue;
      TimsFrame& frame = handle.get_frame(fid);
      if (frame.msms_type == 0)
        ms1_frame_ids.push_back(fid);
    }
    trimToRTRange(ms1_frame_ids, handle, config, config.ms1_n_neighbors);
    warnPartialMS1AggregationConfig(config, ms1_frame_ids.size());

    // --- MS1 frames ---
    const size_t ms1_to_emit = config.load_ms1 ? ms1_frame_ids.size() : 0;
    MS1SpectrumReader ms1_reader(handle, ms1_frame_ids, config);
    const auto emit_ms1 = [&](size_t i)
    {
      MSSpectrum spec;
      ms1_reader.read(i, spec);
      sink(spec);
    };
    // All MS1 frames in a row, for the cases in which they are not interleaved with MS2 spectra
    const auto emit_all_ms1 = [&]()
    {
      ms1_reader.readFirst(ms1_to_emit);
      startProgress(0, ms1_to_emit, "Loading DIA-PASEF MS1 frames");
      for (size_t i = 0; i < ms1_to_emit; ++i)
      {
        emit_ms1(i);
        setProgress(i);
      }
      endProgress();
      ms1_reader.finish();
      if (config.load_ms1) ms1_reader.reportCapSummary();
    };

    if (!config.load_ms2)
    {
      emit_all_ms1(); // MS1 only: no MS2 frame is decoded
      return;
    }

    // --- SWATH windows ---
    std::vector<DIAWindow> windows = readDIAWindows(db, *handle.scan2inv_ion_mobility_converter);

    if (windows.empty())
    {
      emit_all_ms1();
      OPENMS_LOG_WARN << "Warning: DIA dataset detected but no SWATH windows found" << std::endl;
      return;
    }
    warnIfSynchroPASEF(windows);

    // --- MS2 frames (split by SWATH window) ---
    // Use per-WindowGroup iteration for both paths: each diaPASEF frame belongs
    // to exactly one WindowGroup, so we only produce spectra for valid
    // frame/window combinations (not the brute-force frames × all_windows).
    auto group_to_frames = readFrameToWindowGroupMapping(db, windows, handle);
    for (auto& [group, frame_ids] : group_to_frames)
    {
      frame_ids.erase(
        std::remove_if(frame_ids.begin(), frame_ids.end(),
                       [&config](uint32_t fid) { return !frameInRange(fid, config); }),
        frame_ids.end());
      // aggregation over retention time takes the neighbors among the frames of the window group
      trimToRTRange(frame_ids, handle, config, config.dia_ms2_n_neighbors);
    }

    // Group DIAWindows by window_group
    std::map<int, std::vector<const DIAWindow*>> group_to_windows;
    for (const auto& w : windows)
    {
      group_to_windows[w.window_group].push_back(&w);
    }

    // Count total work units for progress (frames * windows-per-group)
    Size total_work = 0;
    for (const auto& [group, frames] : group_to_frames)
    {
      auto wit = group_to_windows.find(group);
      if (wit != group_to_windows.end())
        total_work += frames.size() * wit->second.size();
    }

    const bool do_aggregate = config.dia_ms2_n_neighbors > 0;

    if (do_aggregate)
    {
      // === Aggregated path: per-WindowGroup iteration with RT-neighbor summing ===
      // (window by window, so not in order of retention time: all MS1 frames come first)
      emit_all_ms1();
      startProgress(0, total_work, "Loading DIA-PASEF MS2 frames (aggregated)");
      Size progress_count = 0;

      const int N = config.dia_ms2_n_neighbors;
      FrameAggregator aggregator;

      for (const auto& [group, frame_ids] : group_to_frames)
      {
        auto wit = group_to_windows.find(group);
        if (wit == group_to_windows.end()) continue;
        const auto& dia_windows = wit->second;

        for (const DIAWindow* win : dia_windows)
        {
          for (size_t i = 0; i < frame_ids.size(); ++i)
          {
            setProgress(progress_count++);
            aggregator.clear();
            size_t contributing_frames = 0;

            // Determine neighbor range
            size_t lo = (i >= static_cast<size_t>(N)) ? i - N : 0;
            size_t hi = std::min(i + N, frame_ids.size() - 1);

            // Aggregate peaks from all neighbor frames
            for (size_t ni = lo; ni <= hi; ++ni)
            {
              TimsFrame& nframe = handle.get_frame(frame_ids[ni]);
              if (nframe.num_peaks == 0) continue;

              std::vector<uint32_t> scan_ids(nframe.num_peaks);
              std::vector<uint32_t> intensities(nframe.num_peaks);
              std::vector<double> mzs(nframe.num_peaks);

              nframe.save_to_buffs(nullptr, scan_ids.data(), nullptr, intensities.data(),
                                   mzs.data(), nullptr, nullptr);

              bool frame_contributed = false;
              for (uint32_t p = 0; p < nframe.num_peaks; ++p)
              {
                // Filter by scan bounds (integer comparison, no IM conversion needed)
                if (scan_ids[p] >= win->scan_begin && scan_ids[p] <= win->scan_end)
                {
                  aggregator.addPeak(mzs[p], intensities[p], scan_ids[p]);
                  frame_contributed = true;
                }
              }
              if (frame_contributed) ++contributing_frames;
            }

            // Denoise skipped when the grid was populated from a single frame (or none),
            // because spatial denoising requires neighbor context that only cross-frame
            // aggregation provides. Also skipped when min_support <= 0 (user explicitly
            // disabled the filter).
            bool skip_denoise = (contributing_frames <= 1) || config.dia_ms2_min_support <= 0;
            using CA = BrukerTimsFile::Config::CentroidAlgo;
            const auto ms2_algo = effectiveMS2Algo(config, /*emit_warnings=*/false);
            // For HillBased we keep the unprocessed aggregator output (denoised
            // only) and run the hill helper after; for Greedy2D we delegate to
            // finalizeCentroided which combines smoothing+local-maxima inline.
            auto peaks = (ms2_algo == CA::GREEDY2D)
              ? aggregator.finalizeCentroided(config.dia_ms2_min_support, skip_denoise)
              : aggregator.finalize(config.dia_ms2_min_support, skip_denoise);

            if (peaks.empty()) continue;

            // Build spectrum from center frame metadata
            TimsFrame& center_frame = handle.get_frame(frame_ids[i]);
            MSSpectrum spec;
            initDIAWindowSpectrum(center_frame, *win, spec);

            DataArrays::FloatDataArray im_array;
            IMDataConverter::setIMUnit(im_array, DriftTimeUnit::VSSC);

            // Convert aggregator output to FrameBuffers once for all algos
            // (HILL/PPIM consume the buffers; GREEDY2D/OFF emit from them).
            // This also enables the isotopic prefilter to run before dispatch.
            FrameBuffers buf;
            aggregatorPeaksToBuffers(peaks, handle, center_frame.id, buf);

            if (config.isotopic_prefilter)
            {
              const size_t before = buf.size();
              const size_t dropped = isotopicPrefilter(buf, config.isotopic_prefilter_tol_ppm);
              OPENMS_LOG_INFO << "Isotopic prefilter (DIA-MS2 aggregated, frame="
                              << center_frame.id << " window=" << win->window_group
                              << "): dropped " << dropped << " / " << before
                              << " peaks ("
                              << (100.0 * dropped / std::max<size_t>(1, before))
                              << "%)" << std::endl;
              if (buf.empty()) continue;
            }

            std::vector<float> b_im_lo, b_im_hi, b_mz_lo, b_mz_hi;
            bool wrote_hill_bounds = false;
            if (ms2_algo == CA::HILL_BASED)
            {
              std::vector<double> out_mz, out_int;
              std::vector<float>  out_im;
              const bool want_bounds = config.expose_hill_bounds;
              HillBoundsOut bounds = want_bounds
                  ? HillBoundsOut{&b_im_lo, &b_im_hi, &b_mz_lo, &b_mz_hi}
                  : HillBoundsOut{nullptr, nullptr, nullptr, nullptr};
              const bool produced = runMS2HillCentroider(
                  config, buf.mz.data(), buf.intensity.data(), buf.im.data(),
                  buf.size(), out_mz, out_int, out_im,
                  buf.scan_ids.data(), bounds);
              if (!produced) continue;
              for (size_t k = 0; k < out_mz.size(); ++k)
              {
                spec.emplace_back(out_mz[k], static_cast<float>(out_int[k]));
                im_array.push_back(out_im[k]);
              }
              spec.setIMPeakType(IMPeakType::IM_CENTROIDED);
              wrote_hill_bounds = want_bounds;
            }
            else
            {
              // GREEDY2D (finalizeCentroided already produced centroids) and OFF
              // (raw passthrough). Emit straight from buf.
              for (size_t k = 0; k < buf.size(); ++k)
              {
                spec.emplace_back(buf.mz[k], static_cast<float>(buf.intensity[k]));
                im_array.push_back(static_cast<float>(buf.im[k]));
              }
              spec.setIMPeakType(ms2_algo == CA::GREEDY2D ? IMPeakType::IM_CENTROIDED
                                                          : IMPeakType::IM_PROFILE);
            }

            spec.getFloatDataArrays().push_back(std::move(im_array));
            if (wrote_hill_bounds)
              attachHillBoundsArrays(spec, b_im_lo, b_im_hi, b_mz_lo, b_mz_hi);
            sink(spec);
          }
        }
      }
      endProgress();
    }
    else
    {
      // === Raw path: per-WindowGroup iteration (no RT aggregation) ===
      // HillBased centroiding can still run here — it operates on the single
      // frame's peaks across IM scans, independent of cross-RT summing.
      using CA = BrukerTimsFile::Config::CentroidAlgo;
      const auto ms2_algo_raw = effectiveMS2Algo(config, /*emit_warnings=*/false);
      const bool do_hill_raw = (ms2_algo_raw == CA::HILL_BASED);
      startProgress(0, ms1_to_emit + total_work, do_hill_raw
                    ? "Loading DIA-PASEF frames (hill, no RT aggregation)"
                    : "Loading DIA-PASEF frames");
      Size progress_count = 0;

      // Without centroiding and prefilter the peaks of a window are emitted as they are, in m/z order.
      // The prefilter and the centroider get them in the order of the frame.
      const bool emit_as_is = !do_hill_raw && !config.isotopic_prefilter;
      std::vector<char> in_window; // per scan of the frame: within the ion mobility limits of the window?

      // All frames by retention time: an MS1 frame gives one spectrum, an MS2 frame one per window of its
      // group, in the order of the windows. Frames of equal time keep MS1 first, then the order of the
      // groups, as a stable sort of all spectra by retention time would.
      struct Event
      {
        double time;
        size_t ms1_index;                            // of an MS1 frame
        uint32_t frame_id;                           // of an MS2 frame
        const std::vector<const DIAWindow*>* windows; // of an MS2 frame, else nullptr
      };
      std::vector<Event> events;
      for (size_t i = 0; i < ms1_to_emit; ++i)
      {
        events.push_back({handle.get_frame(ms1_frame_ids[i]).time, i, 0, nullptr});
      }
      for (const auto& [group, frame_ids] : group_to_frames)
      {
        auto wit = group_to_windows.find(group);
        if (wit == group_to_windows.end()) continue;
        for (const uint32_t frame_id : frame_ids)
        {
          events.push_back({handle.get_frame(frame_id).time, 0, frame_id, &wit->second});
        }
      }
      std::stable_sort(events.begin(), events.end(), [](const Event& a, const Event& b) { return a.time < b.time; });
      std::vector<size_t> ms1_order;
      for (const Event& event : events)
      {
        if (event.windows == nullptr) ms1_order.push_back(event.ms1_index);
      }
      ms1_reader.readInOrder(ms1_order);
      DecodedFrame decoded;

      for (const Event& event : events)
      {
        if (event.windows == nullptr)
        {
          emit_ms1(event.ms1_index);
          setProgress(progress_count++);
          continue;
        }
        const auto& dia_windows = *event.windows;

        // Every frame is decoded once and split into the windows of its group
        {
          TimsFrame& frame = handle.get_frame(event.frame_id);
          if (frame.num_peaks > 0) decoded.decode(handle, frame, /*order_by_mz=*/emit_as_is);

          for (const DIAWindow* win : dia_windows)
          {
            setProgress(progress_count++);
            if (frame.num_peaks == 0) continue;

            MSSpectrum spec;
            initDIAWindowSpectrum(frame, *win, spec);
            DataArrays::FloatDataArray im_array;
            IMDataConverter::setIMUnit(im_array, DriftTimeUnit::VSSC);
            markScansInWindow(decoded, *win, in_window);

            if (emit_as_is)
            {
              addWindowPeaksByMZ(decoded, in_window, spec, im_array);
              if (spec.empty()) continue;
              spec.setIMPeakType(IMPeakType::IM_PROFILE);
              spec.getFloatDataArrays().push_back(std::move(im_array));
              sink(spec);
              continue;
            }

            // Window-filter into FrameBuffers for the prefilter and HillBased. scan_ids carried
            // through for HillBased max_scan_gap and the isotopic prefilter.
            FrameBuffers buf;
            for (uint32_t p = 0; p < frame.num_peaks; ++p)
            {
              const uint32_t scan = decoded.scan_ids[p];
              if (in_window[scan])
              {
                buf.mz.push_back(decoded.mzs[p]);
                buf.intensity.push_back(static_cast<double>(decoded.intensities[p]));
                buf.im.push_back(decoded.scan_im[scan]);
                buf.scan_ids.push_back(scan);
              }
            }
            if (buf.empty()) continue;

            if (config.isotopic_prefilter)
            {
              const size_t before = buf.size();
              const size_t dropped = isotopicPrefilter(buf, config.isotopic_prefilter_tol_ppm);
              OPENMS_LOG_INFO << "Isotopic prefilter (DIA-MS2 raw, frame="
                              << frame.id << " window=" << win->window_group
                              << "): dropped " << dropped << " / " << before
                              << " peaks ("
                              << (100.0 * dropped / std::max<size_t>(1, before))
                              << "%)" << std::endl;
              if (buf.empty()) continue;
            }

            std::vector<float> b_im_lo, b_im_hi, b_mz_lo, b_mz_hi;
            bool wrote_hill_bounds = false;
            if (do_hill_raw)
            {
              std::vector<double> out_mz, out_int;
              std::vector<float>  out_im;
              const bool want_bounds = config.expose_hill_bounds;
              HillBoundsOut bounds = want_bounds
                  ? HillBoundsOut{&b_im_lo, &b_im_hi, &b_mz_lo, &b_mz_hi}
                  : HillBoundsOut{nullptr, nullptr, nullptr, nullptr};
              const bool produced = runMS2HillCentroider(
                  config, buf.mz.data(), buf.intensity.data(), buf.im.data(),
                  buf.size(), out_mz, out_int, out_im,
                  buf.scan_ids.data(), bounds);
              if (!produced) continue;
              for (size_t k = 0; k < out_mz.size(); ++k)
              {
                spec.emplace_back(out_mz[k], static_cast<float>(out_int[k]));
                im_array.push_back(out_im[k]);
              }
              spec.setIMPeakType(IMPeakType::IM_CENTROIDED);
              wrote_hill_bounds = want_bounds;
            }
            else
            {
              // OFF (or Greedy2D in raw mode — falls through here per
              // effectiveDIAMS2Algo: Greedy2D requires aggregation).
              for (size_t k = 0; k < buf.size(); ++k)
              {
                spec.emplace_back(buf.mz[k], static_cast<float>(buf.intensity[k]));
                im_array.push_back(static_cast<float>(buf.im[k]));
              }
              spec.setIMPeakType(IMPeakType::IM_PROFILE);
            }

            if (!spec.empty())
            {
              spec.getFloatDataArrays().push_back(std::move(im_array));
              if (wrote_hill_bounds)
                attachHillBoundsArrays(spec, b_im_lo, b_im_hi, b_mz_lo, b_mz_hi);
              sink(spec);
            }
          }
        }
      }
      endProgress();
      ms1_reader.finish();
      if (config.load_ms1) ms1_reader.reportCapSummary();
    }
  }

  // =====================================================================
  // loadFrames_: raw frames without precursor grouping or SWATH splitting
  // =====================================================================
  void BrukerTimsFile::loadFrames_(TimsDataHandle& handle, const SpectrumSink& sink, const Config& config)
  {
    // FRAME mode returns raw per-frame spectra; MS1 aggregation would break that
    // contract, so warn and ignore the knob.
    if (config.ms1_n_neighbors > 0)
    {
      OPENMS_LOG_WARN << "Warning: ms1_n_neighbors (=" << config.ms1_n_neighbors
                      << ") is ignored when export_mode=FRAME because FRAME mode returns "
                      << "raw frames. Set export_mode=AUTO or SPECTRUM to enable MS1 "
                      << "frame aggregation." << std::endl;
    }

    // The frames of the MS levels that are loaded (load_ms1 / load_ms2), by retention time. Frames of
    // equal time keep MS1 first, as a stable sort of all spectra by retention time would.
    struct FrameRef
    {
      double time;
      int level;
      uint32_t id;
    };
    std::vector<FrameRef> frames;
    Size n_ms2 = 0;
    for (int level = 1; level <= 2; ++level)
    {
      if (level == 1 && !config.load_ms1) continue;
      if (level == 2 && !config.load_ms2) continue;
      for (uint32_t fid = handle.min_frame_id(); fid <= handle.max_frame_id(); ++fid)
      {
        if (!frameInRange(fid, config)) continue;
        if (!handle.has_frame(fid)) continue;
        TimsFrame& frame = handle.get_frame(fid);
        if ((level == 1) != (frame.msms_type == 0)) continue;
        if (selectsSpectraByRT(config) && !rtInRange(frame.time, config)) continue; // a spectrum per frame
        frames.push_back({frame.time, level, fid});
        if (level == 2) ++n_ms2;
      }
    }
    if (config.load_ms2 && n_ms2 == 0)
    {
      OPENMS_LOG_WARN << "Warning: no MS2 frames found (skipping)" << std::endl;
    }
    std::stable_sort(frames.begin(), frames.end(), [](const FrameRef& a, const FrameRef& b) { return a.time < b.time; });

    FrameCentroider centroider;
    DecodedFrame decoded;
    // the frames that become spectra as they are (all but MS1 frames that are centroided) are decoded in parallel
    const bool centroid_ms1 = isCentroidingEnabled(config);
    std::vector<std::pair<uint32_t, int>> raw_frames;
    for (const FrameRef& frame : frames)
    {
      if (frame.level != 1 || !centroid_ms1) raw_frames.emplace_back(frame.id, frame.level);
    }
    RawFrameReader raw_reader(handle, std::move(raw_frames));

    startProgress(0, frames.size(), "Loading frames");
    for (size_t i = 0; i < frames.size(); ++i)
    {
      MSSpectrum spec;
      if (frames[i].level == 1 && centroid_ms1)
        loadMS1Spectrum(handle, handle.get_frame(frames[i].id), spec, config, centroider, decoded);
      else
        raw_reader.next(frames[i].id, spec);
      sink(spec);
      setProgress(i);
    }
    endProgress();
    if (config.load_ms1 && frames.size() > n_ms2)
      centroider.reportCapSummary(static_cast<size_t>(config.ms1_centroid_max_peaks));
  }

  // =====================================================================
  // Internal::BrukerFrameSource: frame-by-frame reads for BrukerTimsImagingReader
  // =====================================================================
  namespace Internal
  {
    // Rejects a frame id (Frames.Id of the SQLite file @p db_path of the data in @p path) that is negative or above
    // INT_MAX, as BrukerTimsImagingFile::load() does: opentims and TSFRun read the ids as unsigned 32-bit numbers, and
    // FrameInfo::id is an Int. Also rejects an id not stored as an integer: MIN and MAX order text after numbers, so the
    // range check would not see it. Also rejects a MsMsType outside the Int range, as BrukerTimsImagingFile::load() does
    // (the cast reads it in 64 bits, as load() does). Duplicate ids are rejected by checkDistinctFrameIds()
    static void checkFrameIds(const std::string& path, const std::string& db_path)
    {
      SQLite::Database db(db_path, SQLite::OPEN_READONLY);
      SQLite::Statement query(db, "SELECT MIN(Id), MAX(Id), SUM(typeof(Id) <> 'integer'), "
                                  "MIN(CAST(MsMsType AS INTEGER)), MAX(CAST(MsMsType AS INTEGER)) FROM Frames");
      if (!query.executeStep()) return;
      if (query.getColumn(2).getInt64() > 0)
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path,
          "a Frames.Id is not stored as an integer (number of such rows: " + std::to_string(query.getColumn(2).getInt64())
          + ")");
      }
      if (query.getColumn(0).isNull()) return; // no frames
      const int64_t min_type = query.getColumn(3).getInt64(), max_type = query.getColumn(4).getInt64();
      if (min_type < std::numeric_limits<Int>::min() || max_type > std::numeric_limits<Int>::max())
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path,
          "Frames.MsMsType ranges from " + std::to_string(min_type) + " to " + std::to_string(max_type)
          + ", outside the supported range " + std::to_string(std::numeric_limits<Int>::min()) + " to "
          + std::to_string(std::numeric_limits<Int>::max()));
      }
      const int64_t min_id = query.getColumn(0).getInt64(), max_id = query.getColumn(1).getInt64();
      if (min_id >= 0 && max_id <= std::numeric_limits<Int>::max()) return;
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, path,
        "Frames.Id ranges from " + std::to_string(min_id) + " to " + std::to_string(max_id) + ", outside the supported range 0 to "
        + std::to_string(std::numeric_limits<Int>::max()));
    }

    struct FreeZstdContext
    {
      void operator()(ZSTD_DCtx* context) const { ZSTD_freeDCtx(context); }
    };

    struct BrukerFrameSource::State
    {
      // TDF: the decompression context and buffer of the const decode, and the decoded peaks
      std::unique_ptr<ZSTD_DCtx, FreeZstdContext> context;
      std::vector<char> buffer;
      DecodedFrame decoded;
      // TSF: a stream on analysis.tsf_bin, opened at the first read of a frame with peaks, and scratch buffers
      std::ifstream bin;
      TsfPeakBuffers tsf;
    };

    struct BrukerFrameSource::Impl
    {
      std::string path;   ///< the path given, made absolute, for the errors of read()
      std::string d_path; ///< the absolute .d directory (the unpacked one of a '.d.zip')
      bool tsf = false;
      Config config;      ///< as given; read() applies its ion-mobility range
      bool im_range = false;
      BrukerTimsFile file;   ///< for loadExperimentalSettings_()
      std::shared_ptr<BrukerTimsFile::UnpackedArchive> unpacked; ///< a '.d.zip', unpacked while the object lives
      std::unique_ptr<TimsDataHandle> handle;                    ///< TDF
      std::unique_ptr<BrukerTimsFile::TSFRun> tsf_run;           ///< TSF: every frame, the converter, the precursors
      std::vector<BrukerTimsFile::TSFRun::Frame> tsf_frames;     ///< TSF: the frames of tsf_run in frame-id order
      std::string bin_path;      ///< TSF: analysis.tsf_bin
      std::uintmax_t bin_size = 0; ///< TSF: its size at construction
      std::vector<FrameInfo> frames; ///< in frame-id order
      std::optional<FrameInstrumentSettings> instrument_settings;
      std::optional<FrameSpotNames> spot_names;
      ExperimentalSettings settings;
    };

    BrukerFrameSource::BrukerFrameSource(const std::string& path, const BrukerTimsFile::Config& config,
                                         const std::function<void(const std::string& d_path)>& check_unpacked) :
      impl_(std::make_unique<Impl>())
    {
      Impl& d = *impl_;
      rethrowAsParseError(path, [&] {
        d.path = File::absolutePath(path);
        d.config = config;
        d.unpacked = BrukerTimsFile::unpack_(path); // checks the data format of an archive
        if (!d.unpacked) BrukerTimsFile::checkDataFormat(path);
        // absolute: a TSF read opens analysis.tsf_bin per state, also after a change of the working directory
        d.d_path = from_path_generic(std::filesystem::absolute(to_path(d.unpacked ? d.unpacked->d_path : path)));
        if (d.unpacked && check_unpacked) check_unpacked(d.d_path);
        d.tsf = BrukerTimsFile::detectFormat(d.d_path) == BrukerTimsFile::DataFormat::TSF;
        const std::string db_path = analysisDatabase(d.d_path);
        if (File::exists(db_path)) checkFrameIds(path, db_path); // without it, opening the data below reports the error
        if (d.tsf)
        {
          // TSFRun holds every frame with its offset and number of peaks: the ranges are decided below, as TSFRun decides them
          Config all_frames = config;
          all_frames.frame_id_min = Config().frame_id_min;
          all_frames.frame_id_max = Config().frame_id_max;
          all_frames.rt_min_sec = Config().rt_min_sec;
          all_frames.rt_max_sec = Config().rt_max_sec;
          all_frames.load_ms1 = true;
          all_frames.load_ms2 = true;
          d.tsf_run = std::make_unique<BrukerTimsFile::TSFRun>(path, d.d_path, all_frames);
          d.file.loadExperimentalSettings_(path, d.d_path, d.settings);
          recordCalibration(d.settings, d.tsf_run->mz_calibration, "");
          // TSFRun orders the frames by time
          d.tsf_frames = d.tsf_run->frames;
          std::stable_sort(d.tsf_frames.begin(), d.tsf_frames.end(),
                           [](const BrukerTimsFile::TSFRun::Frame& a, const BrukerTimsFile::TSFRun::Frame& b) { return a.id < b.id; });
          Config eff = config;
          if (!d.tsf_frames.empty())
          {
            SQLite::Database db(db_path, SQLite::OPEN_READONLY);
            eff = resolveEffectiveConfig(db, config, d.tsf_frames.front().id, d.tsf_frames.back().id);
          }
          const bool rt_set = config.rt_min_sec > 0.0 || std::isfinite(config.rt_max_sec);
          for (const BrukerTimsFile::TSFRun::Frame& frame : d.tsf_frames)
          {
            // the ids were checked by checkFrameIds()
            d.frames.push_back({static_cast<Int>(frame.id), frame.time, frame.ms_level,
                                frameInRange(frame.id, eff) && (!rt_set || rtInRange(frame.time, config))});
          }
          d.bin_path = d.d_path + "/analysis.tsf_bin";
          std::error_code ec;
          d.bin_size = std::filesystem::file_size(to_path(d.bin_path), ec);
          if (ec) throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, d.bin_path);
        }
        else
        {
          d.handle = openTimsDataHandle(d.d_path, config, &d.settings);
          d.file.loadExperimentalSettings_(path, d.d_path, d.settings);
          d.im_range = imRangeSet(config);
          SQLite::Database db(db_path, SQLite::OPEN_READONLY);
          const Config eff = resolveEffectiveConfig(db, config, d.handle->min_frame_id(), d.handle->max_frame_id());
          SQLite::Statement query(db, "SELECT Id, Time, MsMsType FROM Frames ORDER BY Id");
          while (query.executeStep())
          {
            // the ids were checked by checkFrameIds()
            const Int id = static_cast<Int>(query.getColumn(0).getInt64());
            d.frames.push_back({id, query.getColumn(1).getDouble(), query.getColumn(2).getInt64() == 0 ? 1 : 2,
                                frameInRange(static_cast<uint32_t>(id), eff)});
          }
        }
        d.instrument_settings.emplace(db_path);
        d.spot_names.emplace(db_path);
        if (imRangeSet(config) && !(config.im_min <= config.im_max)) // as selectingSink() in load()
        {
          OPENMS_LOG_WARN << "Warning: BrukerTimsFile::Config ion mobility range [" << config.im_min << ", " << config.im_max
                          << "] is empty. No peaks will be loaded." << std::endl;
        }
      });
    }

    BrukerFrameSource::~BrukerFrameSource() = default;

    Size BrukerFrameSource::frameCount() const
    {
      return impl_->frames.size();
    }

    const std::string& BrukerFrameSource::dPath() const
    {
      return impl_->d_path;
    }

    const BrukerFrameSource::FrameInfo& BrukerFrameSource::frame(Size k) const
    {
      return impl_->frames[k];
    }

    const ExperimentalSettings& BrukerFrameSource::settings() const
    {
      return impl_->settings;
    }

    std::shared_ptr<BrukerFrameSource::State> BrukerFrameSource::makeState() const
    {
      auto state = std::make_shared<State>();
      if (!impl_->tsf)
      {
        state->context.reset(ZSTD_createDCtx());
      }
      return state;
    }

    void BrukerFrameSource::read(Size k, bool with_mobility, State& state, MSSpectrum& out) const
    {
      const Impl& d = *impl_;
      const FrameInfo& info = d.frames[k];
      rethrowAsParseError(d.path, [&] {
        initFrameSpectrum(out, static_cast<uint32_t>(info.id), info.time, info.ms_level);
        if (!info.in_range) return; // not decoded, and without the metadata below, as the imaging loader keeps such a frame
        if (!d.tsf) out.setDriftTimeUnit(DriftTimeUnit::VSSC);
        d.instrument_settings->apply(out);
        if (d.tsf && info.ms_level == 2)
        {
          const auto precursor = d.tsf_run->precursors.find(static_cast<uint32_t>(info.id));
          if (precursor != d.tsf_run->precursors.end()) out.setPrecursors({precursor->second});
        }
        d.spot_names->apply(out);
        if (d.tsf)
        {
          const BrukerTimsFile::TSFRun::Frame& frame = d.tsf_frames[k];
          if (frame.num_peaks == 0) return;
          if (!state.bin.is_open())
          {
            state.bin.open(to_path(d.bin_path), std::ios::binary);
            if (!state.bin) throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, d.bin_path);
          }
          state.bin.clear(); // a read that failed before leaves the stream failed
          readTsfPeaks(state.bin, d.bin_path, d.bin_size, frame.offset, frame.id, frame.num_peaks, *d.tsf_run->mz_converter,
                       state.tsf, out);
        }
        else
        {
          const TimsFrame& frame = d.handle->get_frame(static_cast<uint32_t>(info.id));
          if (frame.num_peaks == 0) return;
          // an ion-mobility range needs the 1/K0 of the peaks, whatever the caller asked for
          const bool decode_im = with_mobility || d.im_range;
          // grown to the frame's decompressed size, as opentims sizes its own buffer per frame; never shrunk
          if (state.buffer.size() < frame.data_size_bytes()) state.buffer.resize(frame.data_size_bytes());
          state.decoded.decodeConst(*d.handle, frame, decode_im, state.context.get(),
                                    state.buffer.empty() ? nullptr : state.buffer.data());
          fillFrameSpectrum(out, frame.num_peaks, state.decoded, decode_im);
          if (d.im_range)
          {
            applyIMRange(out, d.config);
            if (!with_mobility) out.getFloatDataArrays().clear();
          }
          // in m/z order (sortByPosition() would find it sorted), unless the calibration has a step
          if (state.decoded.mz_by_run) return;
        }
        // the loaders sort every spectrum at the end of a load; a frame is not sorted when the calibration has a step
        out.sortByPosition();
      });
    }
  } // namespace Internal

} // namespace OpenMS

#endif // WITH_OPENTIMS
