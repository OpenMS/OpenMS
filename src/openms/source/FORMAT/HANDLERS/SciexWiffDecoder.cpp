// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/HANDLERS/SciexWiffDecoder.h>

#ifdef WITH_SCIEX_WIFF

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/FORMAT/CompoundFileReader.h>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstring>
#include <limits>
#include <tuple>

// Port of andes crates/input/src/sciex/{wiff,scan}.rs (https://github.com/bigbio/andes, PR 627, Apache-2.0).
// Function by function the same logic, constants and error texts; comments name the andes function.

namespace OpenMS
{
  namespace Internal
  {
    namespace
    {
      const std::string IDX_PATH = "/SampleSubtree/Sample1/Idx";
      const std::string TDC_PATH = "/SampleSubtree/Sample1/TDCInfo";
      const std::string TOF_PATH = "/SampleSubtree/Sample1/TOFCalibrationData";
      const std::string SWATH_PATH = "/MethodSubtree/Method1/DeviceMethod0/SWATHMethod";
      const std::string PERIOD_PATH = "/MethodSubtree/Method1/DeviceMethod0/Period0";

      // little-endian readers; the caller guarantees the bounds
      std::uint16_t readU16(const std::uint8_t* p)
      {
        return static_cast<std::uint16_t>(p[0] | (p[1] << 8));
      }

      std::uint32_t readU32(const std::uint8_t* p)
      {
        return static_cast<std::uint32_t>(p[0]) | (static_cast<std::uint32_t>(p[1]) << 8) |
               (static_cast<std::uint32_t>(p[2]) << 16) | (static_cast<std::uint32_t>(p[3]) << 24);
      }

      std::uint64_t readU64(const std::uint8_t* p)
      {
        std::uint64_t v = 0;
        for (int k = 7; k >= 0; --k) v = (v << 8) | p[k];
        return v;
      }

      double readF64(const std::uint8_t* p)
      {
        const std::uint64_t bits = readU64(p);
        double d;
        std::memcpy(&d, &bits, sizeof(d));
        return d;
      }

      float readF32(const std::uint8_t* p)
      {
        const std::uint32_t bits = readU32(p);
        float f;
        std::memcpy(&f, &bits, sizeof(f));
        return f;
      }

      [[noreturn]] void fail(const std::string& stream, const std::string& message)
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, stream, message);
      }

      /// andes scan.rs tick_at: tick of time step @p cur_t after @p init_tick, or std::nullopt beyond the uint32 range
      std::optional<std::uint32_t> tickAt(std::uint64_t init_tick, std::uint64_t cur_t)
      {
        constexpr std::uint64_t max_u64 = std::numeric_limits<std::uint64_t>::max();
        if (cur_t > max_u64 / SciexWiffDecoder::TICKS_PER_STEP) return std::nullopt;
        const std::uint64_t d = cur_t * SciexWiffDecoder::TICKS_PER_STEP;
        if (d > max_u64 - init_tick) return std::nullopt;
        const std::uint64_t t = d + init_tick;
        if (t > std::numeric_limits<std::uint32_t>::max()) return std::nullopt;
        return static_cast<std::uint32_t>(t);
      }

      /// andes scan.rs read_wide_value: the value after wide token @p token at block[i] (width 1 << (token & 3)),
      /// saturated to uint32, and the bytes consumed including the token; std::nullopt if the block ends inside it
      std::optional<std::pair<std::uint32_t, std::size_t>> readWideValue(std::span<const std::uint8_t> block, std::size_t i, std::uint8_t token)
      {
        const std::size_t width = std::size_t(1) << (token & 0x03);
        if (i + 1 + width > block.size()) return std::nullopt;
        std::uint64_t value = 0;
        for (std::size_t k = width; k > 0; --k) value = (value << 8) | block[i + k];
        const std::uint32_t v = value > std::numeric_limits<std::uint32_t>::max() ? std::numeric_limits<std::uint32_t>::max() : static_cast<std::uint32_t>(value);
        return std::make_pair(v, 1 + width);
      }

      /// grid index (1-based, with a zero slot at either end) of @p tick in a grid starting at @p x0
      std::size_t gridIndex(std::uint32_t tick, std::uint32_t x0)
      {
        return static_cast<std::size_t>((tick - x0) / SciexWiffDecoder::TICKS_PER_STEP) + 1;
      }

      /// andes scan.rs count_points_in_span
      std::size_t countPointsInSpan(std::span<const SciexWiffDecoder::RawTofPoint> cluster, std::uint32_t x0, std::size_t l, std::size_t r)
      {
        std::size_t n = 0;
        for (const auto& p : cluster)
        {
          const std::size_t g = gridIndex(p.tick, x0);
          if (g >= l && g <= r) ++n;
        }
        return n;
      }

      /// f64 -> f32 as Rust's 'as f32' (out of range gives +/-inf)
      float toFloat(double v)
      {
        if (std::isnan(v)) return std::numeric_limits<float>::quiet_NaN();
        if (v > static_cast<double>(std::numeric_limits<float>::max()) || v < -static_cast<double>(std::numeric_limits<float>::max()))
        {
          // values that round to FLT_MAX are not distinguished; irrelevant for the area intensities here
          return v > 0 ? std::numeric_limits<float>::infinity() : -std::numeric_limits<float>::infinity();
        }
        return static_cast<float>(v);
      }

      /// andes scan.rs centroid_cluster
      void centroidCluster(std::span<const SciexWiffDecoder::RawTofPoint> cluster, const SciexWiffDecoder::TofCalibration& cal,
                           std::vector<SciexWiffDecoder::Centroid>& out)
      {
        const double step_f = static_cast<double>(SciexWiffDecoder::TICKS_PER_STEP);
        if (cluster.size() == 2)
        {
          const double y0 = cluster[0].count;
          const double y1 = cluster[1].count;
          const double sum_y = y0 + y1;
          if (sum_y > 0.0)
          {
            const std::uint32_t dt = cluster[1].tick >= cluster[0].tick ? cluster[1].tick - cluster[0].tick : 0;
            const double dt_steps = static_cast<double>(dt) / step_f;
            const double area_raw = 0.5 * sum_y * dt_steps;
            const double x_c = (static_cast<double>(cluster[0].tick) * y0 + static_cast<double>(cluster[1].tick) * y1) / sum_y;
            const double mz = cal.mz(x_c);
            out.emplace_back(mz, toFloat(area_raw * cal.dmPerStep(mz)));
          }
          return;
        }

        const std::uint32_t x0 = cluster.front().tick;
        const std::uint32_t x1 = cluster.back().tick;
        const std::size_t inner_len = SciexWiffDecoder::spanSteps(x0, x1);
        if (inner_len > SciexWiffDecoder::MAX_CLUSTER_STEPS) return;
        const std::size_t grid_len = inner_len + 2;
        std::vector<double> ys(grid_len, 0.0);
        for (const auto& p : cluster)
        {
          const std::size_t idx = gridIndex(p.tick, x0);
          if (idx < grid_len) ys[idx] += static_cast<double>(p.count);
        }

        std::vector<double> smoothed = ys;
        for (std::size_t j = 1; j + 1 < grid_len; ++j)
        {
          smoothed[j] = 0.25 * ys[j - 1] + 0.5 * ys[j] + 0.25 * ys[j + 1];
        }

        // peak spans (left, apex, right) on the grid
        std::vector<std::tuple<std::size_t, std::size_t, std::size_t>> spans;
        std::size_t i = 1;
        while (i + 1 < grid_len)
        {
          if (smoothed[i] > 0.0 && smoothed[i] >= smoothed[i - 1] && smoothed[i] > smoothed[i + 1])
          {
            const std::size_t prev_end = spans.empty() ? 0 : std::get<2>(spans.back()) + 1;
            std::size_t l = i;
            while (l > prev_end && smoothed[l - 1] <= smoothed[l] && smoothed[l - 1] > 0.0) --l;
            std::size_t r = i;
            while (r + 1 < grid_len && smoothed[r + 1] <= smoothed[r] && smoothed[r + 1] > 0.0) ++r;
            const std::size_t n_pts = countPointsInSpan(cluster, x0, l, r);
            if (!spans.empty())
            {
              auto& last = spans.back();
              double valley = std::numeric_limits<double>::infinity();
              for (std::size_t k = std::get<2>(last); k <= l; ++k) valley = std::min(valley, smoothed[k]);
              const double smaller_apex = std::min(smoothed[std::get<1>(last)], smoothed[i]);
              const std::size_t prev_pts = countPointsInSpan(cluster, x0, std::get<0>(last), std::get<2>(last));
              if (valley > SciexWiffDecoder::MAX_VALLEY_RATIO * smaller_apex
                  || n_pts < SciexWiffDecoder::MIN_CLUSTER_POINTS
                  || prev_pts < SciexWiffDecoder::MIN_CLUSTER_POINTS)
              {
                // merge into the previous peak
                if (smoothed[i] > smoothed[std::get<1>(last)]) std::get<1>(last) = i;
                std::get<2>(last) = r;
                i = r + 1;
                continue;
              }
            }
            spans.emplace_back(l, i, r);
            i = r + 1;
          }
          else
          {
            ++i;
          }
        }

        for (const auto& [l, apex, r] : spans)
        {
          const double thresh = SciexWiffDecoder::APEX_CENTROID_FRACTION * smoothed[apex];
          double num = 0.0;
          double den = 0.0;
          std::vector<std::pair<std::uint32_t, double>> span_pts;
          for (const auto& p : cluster)
          {
            const std::size_t g = gridIndex(p.tick, x0);
            if (g >= l && g <= r)
            {
              const double raw = p.count;
              if (raw > 0.0)
              {
                span_pts.emplace_back(p.tick, raw);
                if (smoothed[g] >= thresh)
                {
                  num += static_cast<double>(p.tick) * raw;
                  den += raw;
                }
              }
            }
          }
          if (den == 0.0)
          {
            for (const auto& [tick, raw] : span_pts)
            {
              num += static_cast<double>(tick) * raw;
              den += raw;
            }
          }
          double area_raw = 0.0;
          if (span_pts.size() >= 2)
          {
            for (std::size_t k = 0; k + 1 < span_pts.size(); ++k)
            {
              const std::uint32_t dt = span_pts[k + 1].first >= span_pts[k].first ? span_pts[k + 1].first - span_pts[k].first : 0;
              const double dt_steps = static_cast<double>(dt) / step_f;
              area_raw += 0.5 * (span_pts[k].second + span_pts[k + 1].second) * dt_steps;
            }
          }
          else if (!span_pts.empty())
          {
            area_raw = span_pts.front().second;
          }
          if (den > 0.0 && area_raw > 0.0)
          {
            const double mz = cal.mz(num / den);
            out.emplace_back(mz, toFloat(area_raw * cal.dmPerStep(mz)));
          }
        }
      }

      /// andes scan.rs grid_pieces: splits a cluster into consecutive pieces spanning at most MAX_CLUSTER_STEPS.
      /// Each piece of a too long cluster ends at the lowest-count sample (the latest on ties) in the second half
      /// of the longest prefix that fits.
      std::vector<std::span<const SciexWiffDecoder::RawTofPoint>> gridPieces(std::span<const SciexWiffDecoder::RawTofPoint> cluster)
      {
        std::vector<std::span<const SciexWiffDecoder::RawTofPoint>> pieces;
        std::span<const SciexWiffDecoder::RawTofPoint> rest = cluster;
        while (!rest.empty())
        {
          const std::uint32_t first = rest.front().tick;
          std::size_t fits = rest.size();
          for (std::size_t k = 0; k < rest.size(); ++k)
          {
            if (SciexWiffDecoder::spanSteps(first, rest[k].tick) > SciexWiffDecoder::MAX_CLUSTER_STEPS)
            {
              fits = k;
              break;
            }
          }
          std::size_t cut = fits;
          if (fits != rest.size())
          {
            const std::size_t lo = fits / 2;
            // Rust: rest[lo..fits].iter().enumerate().rev().min_by_key(count) -> first minimum in reverse order,
            // i.e. the latest index holding the minimum count
            std::size_t best = fits - 1;
            for (std::size_t k = fits; k-- > lo;)
            {
              if (rest[k].count < rest[best].count) best = k;
            }
            cut = best + 1;
          }
          pieces.push_back(rest.first(cut));
          rest = rest.subspan(cut);
        }
        return pieces;
      }
    } // namespace

    // ---------------------------------------------------------------------------------------------
    // TofCalibration / Metadata (andes wiff.rs TofCalParams, WiffMetadata)
    // ---------------------------------------------------------------------------------------------

    double SciexWiffDecoder::TofCalibration::mz(double x) const
    {
      const double root = a * (x * dt_bin - b);
      if (std::isfinite(root) && root > 0.0) return root * root;
      return 0.0;
    }

    double SciexWiffDecoder::TofCalibration::dmPerStep(double mz) const
    {
      if (mz > 0.0 && std::isfinite(mz)) return 2.0 * a * std::sqrt(mz) * 4.0 * dt_bin;
      return 0.0;
    }

    SciexWiffDecoder::TofCalibration SciexWiffDecoder::Metadata::calForScan(std::size_t scan_idx) const
    {
      if (scan_idx < scan_cals.size())
      {
        const auto [a, b] = scan_cals[scan_idx];
        if (std::isfinite(a) && a > 0.0 && std::isfinite(b)) return TofCalibration{a, b, default_cal.dt_bin};
      }
      return default_cal;
    }

    SciexWiffDecoder::ScanExperiment SciexWiffDecoder::Metadata::scanExperiment(std::size_t scan_idx) const
    {
      const std::size_t n_exp = std::max<std::size_t>(experiments.size(), 1);
      const std::size_t exp_idx = scan_idx % n_exp;
      ScanExperiment res;
      res.cycle = scan_idx / n_exp + 1;
      res.experiment = exp_idx + 1;
      if (exp_idx < experiments.size())
      {
        res.meta = experiments[exp_idx];
      }
      else
      {
        res.meta.ms_level = exp_idx == 0 ? 1 : 2;
      }
      return res;
    }

    // ---------------------------------------------------------------------------------------------
    // .wiff stream parsers (andes wiff.rs)
    // ---------------------------------------------------------------------------------------------

    std::string SciexWiffDecoder::formatDouble(double value)
    {
      if (std::isnan(value)) return "NaN";
      if (std::isinf(value)) return value > 0 ? "inf" : "-inf";
      // fixed notation without precision: shortest representation that round-trips, as Rust's Display
      char buf[400];
      const auto res = std::to_chars(buf, buf + sizeof(buf), value, std::chars_format::fixed);
      if (res.ec != std::errc()) return std::to_string(value);
      return std::string(buf, res.ptr);
    }

    std::vector<SciexWiffDecoder::IdxRecord> SciexWiffDecoder::parseIdx(std::span<const std::uint8_t> data)
    {
      if (data.size() < IDX_HEADER_BYTES) fail(IDX_PATH, "Idx stream shorter than 32-byte header");
      const std::span<const std::uint8_t> body = data.subspan(IDX_HEADER_BYTES);
      const std::size_t n = body.size() / IDX_RECORD_BYTES;
      std::vector<IdxRecord> out;
      out.reserve(n);
      for (std::size_t k = 0; k < n; ++k)
      {
        const std::uint8_t* chunk = body.data() + k * IDX_RECORD_BYTES;
        IdxRecord rec;
        rec.scan_offset = readU32(chunk);
        rec.scan_size = readU32(chunk + 4);
        rec.rt_ms = readF64(chunk + 8);
        rec.tic = readF64(chunk + 18);
        out.push_back(rec);
      }
      return out;
    }

    void SciexWiffDecoder::checkScanLayout(const std::vector<IdxRecord>& idx, std::uint64_t scan_file_header_bytes, std::uint64_t scan_file_len)
    {
      constexpr std::uint64_t max_u64 = std::numeric_limits<std::uint64_t>::max();
      auto saturatingAdd = [](std::uint64_t a, std::uint64_t b) { return a > max_u64 - b ? max_u64 : a + b; };

      std::optional<std::size_t> last;
      for (std::size_t k = idx.size(); k-- > 0;)
      {
        if (idx[k].scan_size > 0)
        {
          last = k;
          break;
        }
      }
      std::uint64_t prev_offset = 0;
      const std::string len_str = std::to_string(scan_file_len);
      for (std::size_t k = 0; k < idx.size(); ++k)
      {
        const IdxRecord& rec = idx[k];
        if (rec.scan_size == 0) continue;
        if (rec.scan_offset < prev_offset)
        {
          fail(IDX_PATH, "scan " + std::to_string(k + 1) + " starts at block offset " + std::to_string(rec.scan_offset) +
                         " before the previous scan's offset " + std::to_string(prev_offset) +
                         "; the scan index does not match the file layout");
        }
        const std::uint64_t start = saturatingAdd(scan_file_header_bytes, rec.scan_offset);
        if (start >= scan_file_len)
        {
          fail(IDX_PATH, "scan " + std::to_string(k + 1) + " starts at byte " + std::to_string(start) + ", past the end of the " +
                         len_str + "-byte .wiff.scan file; the scan index does not match the file");
        }
        const std::uint64_t end = saturatingAdd(start, rec.scan_size);
        if (end > scan_file_len && last != k)
        {
          fail(IDX_PATH, "scan " + std::to_string(k + 1) + " ends at byte " + std::to_string(end) + ", past the end of the " +
                         len_str + "-byte .wiff.scan file; the scan index does not match the file");
        }
        prev_offset = rec.scan_offset;
      }
    }

    double SciexWiffDecoder::parseTdcBinNs(std::span<const std::uint8_t> data)
    {
      if (data.size() < 40)
      {
        fail(TDC_PATH, "TDCInfo stream is " + std::to_string(data.size()) + " bytes, too short to hold the TDC bin width");
      }
      const double v = readF64(data.data() + 32);
      if (std::isfinite(v) && v > 0.0 && v < MAX_TDC_BIN_NS) return v;
      fail(TDC_PATH, "TDCInfo holds an implausible TDC bin width of " + formatDouble(v) + " ns (expected above 0 and below " +
                     formatDouble(MAX_TDC_BIN_NS) + " ns); the run's m/z cannot be calibrated");
    }

    std::optional<std::pair<SciexWiffDecoder::TofCalibration, std::vector<std::pair<double, double>>>>
    SciexWiffDecoder::parseTofCalibration(std::span<const std::uint8_t> data, double dt_bin)
    {
      if (data.size() < 48) return std::nullopt;
      const double a0 = readF64(data.data() + 32);
      const double b0 = readF64(data.data() + 40);
      if (!std::isfinite(a0) || a0 <= 0.0 || !std::isfinite(b0)) return std::nullopt;
      const TofCalibration default_cal{a0, b0, dt_bin};
      std::vector<std::pair<double, double>> scan_cals;
      if (data.size() >= TOF_HEADER_BYTES)
      {
        const std::span<const std::uint8_t> table = data.subspan(TOF_HEADER_BYTES);
        const std::size_t n = table.size() / TOF_RECORD_BYTES;
        scan_cals.reserve(n);
        for (std::size_t k = 0; k < n; ++k)
        {
          const std::uint8_t* rec = table.data() + k * TOF_RECORD_BYTES;
          scan_cals.emplace_back(readF64(rec), readF64(rec + 8));
        }
      }
      return std::make_pair(default_cal, std::move(scan_cals));
    }

    std::vector<std::pair<double, double>> SciexWiffDecoder::parseSwathWindows(std::span<const std::uint8_t> data)
    {
      std::vector<std::pair<double, double>> out;
      if (data.size() < 40) return out;
      const std::size_t n_windows = readU16(data.data() + 38);
      const std::size_t n_records = std::min(n_windows, (data.size() - 40) / 20);
      out.reserve(n_records);
      for (std::size_t k = 0; k < n_records; ++k)
      {
        const std::uint8_t* rec = data.data() + 40 + 20 * k;
        const double lo = readF64(rec);
        const double hi = readF64(rec + 8);
        if (!(std::isfinite(lo) && std::isfinite(hi) && hi > lo))
        {
          fail(SWATH_PATH, "SWATH window " + std::to_string(k + 1) + " of " + std::to_string(n_windows) +
                           " in the method has an invalid m/z range (" + formatDouble(lo) + " to " + formatDouble(hi) +
                           "); the isolation windows of this run cannot be assigned");
        }
        out.emplace_back(lo, hi);
      }
      if (out.size() < n_windows)
      {
        fail(SWATH_PATH, "the SWATH method declares " + std::to_string(n_windows) + " isolation windows but holds " +
                         std::to_string(out.size()) + "; the isolation windows of this run cannot be assigned");
      }
      return out;
    }

    std::optional<int> SciexWiffDecoder::parseExperimentMsLevel(std::span<const std::uint8_t> header)
    {
      if (header.size() < 0xB4) return std::nullopt;
      const std::uint32_t v = readU32(header.data() + 0xB0);
      if (v == 1 || v == 2) return static_cast<int>(v);
      return std::nullopt;
    }

    std::optional<std::pair<double, double>> SciexWiffDecoder::parseExperimentScanWindow(std::span<const std::uint8_t> header_ex)
    {
      if (header_ex.size() < 0x4A) return std::nullopt;
      const double lo = readF64(header_ex.data() + 0x3A);
      const double hi = readF64(header_ex.data() + 0x42);
      if (std::isfinite(lo) && std::isfinite(hi) && hi > lo && hi <= 10000.0) return std::make_pair(lo, hi);
      return std::nullopt;
    }

    std::optional<double> SciexWiffDecoder::parseMassRangeCollisionEnergy(std::span<const std::uint8_t> mass_range)
    {
      static constexpr std::uint8_t key[6] = {0x04, 0x00, 'C', 0x00, 'E', 0x00};
      const auto it = std::search(mass_range.begin(), mass_range.end(), std::begin(key), std::end(key));
      if (it == mass_range.end()) return std::nullopt;
      const std::size_t pos = static_cast<std::size_t>(it - mass_range.begin()) + sizeof(key);
      if (pos + 4 > mass_range.size()) return std::nullopt;
      const double ce = static_cast<double>(readF32(mass_range.data() + pos));
      if (std::isfinite(ce) && ce > 0.0 && ce < 500.0) return ce;
      return std::nullopt;
    }

    std::size_t SciexWiffDecoder::countPeriodExperiments(const CompoundFileReader& cfb)
    {
      if (const auto ps = cfb.tryReadStream(PERIOD_PATH + "/PeriodStream"); ps && ps->size() >= 0x4E)
      {
        const std::uint32_t n = readU32(ps->data() + 0x4A);
        if (n >= 1 && n <= 4096) return n;
      }
      std::size_t n = 0;
      while (cfb.hasStream(PERIOD_PATH + "/Experiment" + std::to_string(n) + "/ExperimentHeader")) ++n;
      return n;
    }

    SciexWiffDecoder::Metadata SciexWiffDecoder::loadMetadata(const CompoundFileReader& cfb)
    {
      Metadata meta;
      const auto idx_bytes = cfb.tryReadStream(IDX_PATH);
      if (!idx_bytes) fail(IDX_PATH, "missing /SampleSubtree/Sample1/Idx stream");
      meta.idx = parseIdx(*idx_bytes);

      std::optional<double> tdc_bin;
      if (const auto tdc = cfb.tryReadStream(TDC_PATH)) tdc_bin = parseTdcBinNs(*tdc);
      meta.tdc_bin_defaulted = !tdc_bin.has_value();
      const double dt_bin = tdc_bin.value_or(DEFAULT_TDC_BIN_NS);

      std::optional<std::pair<TofCalibration, std::vector<std::pair<double, double>>>> tof;
      if (const auto tof_bytes = cfb.tryReadStream(TOF_PATH)) tof = parseTofCalibration(*tof_bytes, dt_bin);
      if (!tof) fail(TOF_PATH, "missing or empty TripleTOF TOFCalibrationData stream");
      meta.default_cal = tof->first;
      meta.scan_cals = std::move(tof->second);
      meta.has_tof_data = true;

      std::vector<std::pair<double, double>> swath_windows;
      if (const auto sw = cfb.tryReadStream(SWATH_PATH)) swath_windows = parseSwathWindows(*sw);

      const std::size_t n_exp = std::max(countPeriodExperiments(cfb), swath_windows.empty() ? std::size_t(1) : swath_windows.size() + 1);

      meta.experiments.reserve(n_exp);
      std::size_t ms2_ordinal = 0;
      for (std::size_t e = 0; e < n_exp; ++e)
      {
        const std::string base = PERIOD_PATH + "/Experiment" + std::to_string(e);
        const auto header = cfb.tryReadStream(base + "/ExperimentHeader");
        const auto header_ex = cfb.tryReadStream(base + "/ExperimentHeaderEx");
        const auto mass_range = cfb.tryReadStream(base + "/MassRangeEx/MassRangeEx");

        ExperimentMeta em;
        std::optional<int> level;
        if (header) level = parseExperimentMsLevel(*header);
        em.ms_level = level.value_or(e == 0 ? 1 : 2);
        if (header_ex) em.scan_window = parseExperimentScanWindow(*header_ex);
        if (mass_range) em.collision_energy = parseMassRangeCollisionEnergy(*mass_range);

        if (em.ms_level == 2)
        {
          const std::size_t ordinal = ms2_ordinal++;
          if (ordinal >= swath_windows.size())
          {
            fail(SWATH_PATH, "experiment " + std::to_string(e + 1) + " is an MS2 experiment without a SWATH isolation window (" +
                             std::to_string(swath_windows.size()) + " windows in the method); the native .wiff reader supports SWATH "
                             "(DIA) acquisitions only, convert other .wiff files to mzML");
          }
          const auto [lo, hi] = swath_windows[ordinal];
          const double half = 0.5 * (hi - lo);
          em.isolation_target_mz = 0.5 * (lo + hi);
          em.isolation_lower_offset = half;
          em.isolation_upper_offset = half;
        }
        meta.experiments.push_back(em);
      }
      return meta;
    }

    // ---------------------------------------------------------------------------------------------
    // .wiff.scan decoding and centroiding (andes scan.rs)
    // ---------------------------------------------------------------------------------------------

    std::vector<SciexWiffDecoder::RawTofPoint> SciexWiffDecoder::decodeScanBlock(std::span<const std::uint8_t> block)
    {
      std::vector<RawTofPoint> points;
      if (block.size() < 4) return points;
      const std::uint64_t init_tick = readU32(block.data());
      std::uint64_t cur_t = 0;
      std::size_t i = 4;
      while (i < block.size())
      {
        const std::uint8_t b = block[i];
        if (b == 0xff && i + 3 < block.size() && block[i + 1] == 0xff && block[i + 2] == 0xff && block[i + 3] == 0xff) break;
        if (b < 0x80)
        {
          // intensity token
          std::uint32_t count;
          std::size_t step;
          if (b <= 0x7b)
          {
            count = b;
            step = 1;
          }
          else
          {
            const auto v = readWideValue(block, i, b);
            if (!v) break;
            std::tie(count, step) = *v;
          }
          const auto tick = tickAt(init_tick, cur_t);
          if (!tick) break;
          if (count > 0) points.push_back(RawTofPoint{*tick, count});
          cur_t += 1;
          i += step;
        }
        else
        {
          // time-bin gap token
          std::uint32_t dt;
          std::size_t step;
          if (b <= 0xfb)
          {
            dt = b & 0x7f;
            step = 1;
          }
          else
          {
            const auto v = readWideValue(block, i, b);
            if (!v) break;
            std::tie(dt, step) = *v;
          }
          if (cur_t > std::numeric_limits<std::uint64_t>::max() - dt) break;
          const std::uint64_t next = cur_t + dt;
          if (!tickAt(init_tick, next)) break;
          cur_t = next;
          i += step;
        }
      }
      return points;
    }

    std::size_t SciexWiffDecoder::spanSteps(std::uint32_t x0, std::uint32_t x1)
    {
      return static_cast<std::size_t>((x1 >= x0 ? x1 - x0 : 0) / TICKS_PER_STEP) + 1;
    }

    std::vector<SciexWiffDecoder::Centroid> SciexWiffDecoder::centroidTofPoints(const std::vector<RawTofPoint>& points, const TofCalibration& cal)
    {
      std::vector<Centroid> out;
      if (points.size() < MIN_CLUSTER_POINTS) return out;
      const std::span<const RawTofPoint> all(points);
      std::size_t start = 0;
      while (start < points.size())
      {
        std::size_t end = start + 1;
        // a falling tick or a gap of more than CLUSTER_GAP_TICKS ends the cluster
        while (end < points.size() && points[end].tick >= points[end - 1].tick && points[end].tick - points[end - 1].tick <= CLUSTER_GAP_TICKS) ++end;
        for (const auto& piece : gridPieces(all.subspan(start, end - start)))
        {
          if (piece.size() >= MIN_CLUSTER_POINTS) centroidCluster(piece, cal, out);
        }
        start = end;
      }
      out.erase(std::remove_if(out.begin(), out.end(),
                               [](const Centroid& c) { return !(std::isfinite(c.first) && c.first > 0.0 && std::isfinite(c.second) && c.second > 0.0f); }),
                out.end());
      if (!std::is_sorted(out.begin(), out.end(), [](const Centroid& x, const Centroid& y) { return x.first < y.first; }))
      {
        std::stable_sort(out.begin(), out.end(), [](const Centroid& x, const Centroid& y) { return x.first < y.first; });
      }
      return out;
    }

  } // namespace Internal
} // namespace OpenMS

#endif // WITH_SCIEX_WIFF
