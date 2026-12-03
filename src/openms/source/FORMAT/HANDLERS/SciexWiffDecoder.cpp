// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause AND Apache-2.0
// Contains code ported from andes (https://github.com/bigbio/andes, Copyright 2026 The andes authors),
// licensed under the Apache License 2.0; see cmake/third_party_licenses/andes. Modified for OpenMS.
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#include <OpenMS/FORMAT/HANDLERS/SciexWiffDecoder.h>

#ifdef WITH_SCIEX_WIFF

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/FORMAT/CompoundFileReader.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <limits>
#include <tuple>
#include <utility>

// Port of andes crates/input/src/sciex/{wiff,scan}.rs (https://github.com/bigbio/andes, PR 627, Apache-2.0).
// Function by function the same logic and constants, and the andes error texts where andes has the check; comments
// name the andes function. The deliberate deviations are listed in the class documentation (SciexWiffDecoder.h).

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

      /// @p value for messages (shortest round-trip representation)
      std::string fmt(double value)
      {
        return StringUtils::toStr(value);
      }

      /// Scan types of an ExperimentHeader for messages (SCIEX/Analyst numbering; the names of the types seen on real
      /// files, the number otherwise)
      std::string scanTypeText(std::uint32_t scan_type)
      {
        switch (scan_type)
        {
          case 1: return "scan type 1 (Q1 multiple ion, SIM)";
          case 4: return "scan type 4 (MRM)";
          case SciexWiffDecoder::SCAN_TYPE_TOF_MS: return "scan type 8 (TOF MS)";
          case SciexWiffDecoder::SCAN_TYPE_TOF_PRODUCT_ION: return "scan type 9 (TOF product ion)";
          default: return "scan type " + std::to_string(scan_type);
        }
      }

      /// Median of @p v (upper median for an even size; @p v is reordered); 0 for an empty vector
      double median(std::vector<double>& v)
      {
        if (v.empty()) return 0.0;
        const auto mid = v.begin() + static_cast<std::ptrdiff_t>(v.size() / 2);
        std::nth_element(v.begin(), mid, v.end());
        return *mid;
      }

      /// ASCII lower case of @p s (CFB names compare case-insensitively)
      std::string toLowerAscii(std::string s)
      {
        for (char& c : s)
        {
          if (c >= 'A' && c <= 'Z') c = static_cast<char>(c - 'A' + 'a');
        }
        return s;
      }

      /// true if @p name is @p prefix (case-insensitive) followed by one or more decimal digits and nothing else
      bool isNumberedStorage(const std::string& name, const std::string& prefix)
      {
        if (name.size() <= prefix.size() || toLowerAscii(name.substr(0, prefix.size())) != prefix) return false;
        return std::all_of(name.begin() + static_cast<std::ptrdiff_t>(prefix.size()), name.end(), [](char c) { return c >= '0' && c <= '9'; });
      }

      /// Comma-separated list of the numbered storage names @p names (same prefix, any case) in numeric order of their suffixes
      std::string listNames(std::vector<std::string> names)
      {
        std::sort(names.begin(), names.end(), [](const std::string& a, const std::string& b)
                  { return std::make_tuple(a.size(), toLowerAscii(a), a) < std::make_tuple(b.size(), toLowerAscii(b), b); });
        std::string out;
        for (const std::string& n : names)
        {
          if (!out.empty()) out += ", ";
          out += n;
        }
        return out;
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

      /// andes scan.rs centroid_cluster; the grid and peak buffers live in @p scratch (contents are overwritten)
      void centroidCluster(std::span<const SciexWiffDecoder::RawTofPoint> cluster, const SciexWiffDecoder::TofCalibration& cal,
                           std::vector<SciexWiffDecoder::Centroid>& out, SciexWiffDecoder::CentroidScratch& scratch)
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
        std::vector<double>& ys = scratch.ys;
        ys.assign(grid_len, 0.0);
        // Ticks of a cluster piece do not decrease, so neither do their grid indices (all below grid_len - 1, as
        // gridIndex(x1) == inner_len): the samples on grid slots l..r are cluster[first_pt[l] .. first_pt[r + 1]).
        // This replaces andes' count_points_in_span and per-span scans of the whole piece (quadratic in the number of
        // peaks) by one table, with the same samples visited in the same order (bit-identical results).
        std::vector<std::size_t>& first_pt = scratch.first_pt;
        first_pt.resize(grid_len + 1);
        {
          std::size_t g = 0;
          for (std::size_t k = 0; k < cluster.size(); ++k)
          {
            const std::size_t idx = gridIndex(cluster[k].tick, x0);
            ys[idx] += static_cast<double>(cluster[k].count);
            while (g <= idx) first_pt[g++] = k;
          }
          while (g <= grid_len) first_pt[g++] = cluster.size();
        }
        // number of samples on grid slots l..r (andes scan.rs count_points_in_span)
        auto countPointsInSpan = [&first_pt](std::size_t l, std::size_t r) { return first_pt[r + 1] - first_pt[l]; };

        std::vector<double>& smoothed = scratch.smoothed;
        smoothed.assign(ys.begin(), ys.end());
        for (std::size_t j = 1; j + 1 < grid_len; ++j)
        {
          smoothed[j] = 0.25 * ys[j - 1] + 0.5 * ys[j] + 0.25 * ys[j + 1];
        }

        // peak spans (left, apex, right) on the grid
        auto& spans = scratch.spans;
        spans.clear();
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
            const std::size_t n_pts = countPointsInSpan(l, r);
            if (!spans.empty())
            {
              auto& last = spans.back();
              double valley = std::numeric_limits<double>::infinity();
              for (std::size_t k = std::get<2>(last); k <= l; ++k) valley = std::min(valley, smoothed[k]);
              const double smaller_apex = std::min(smoothed[std::get<1>(last)], smoothed[i]);
              const std::size_t prev_pts = countPointsInSpan(std::get<0>(last), std::get<2>(last));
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
          auto& span_pts = scratch.span_pts;
          span_pts.clear();
          for (std::size_t k = first_pt[l]; k < first_pt[r + 1]; ++k)
          {
            const auto& p = cluster[k];
            const double raw = p.count;
            if (raw > 0.0)
            {
              span_pts.emplace_back(p.tick, raw);
              if (smoothed[gridIndex(p.tick, x0)] >= thresh)
              {
                num += static_cast<double>(p.tick) * raw;
                den += raw;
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

      /// andes scan.rs grid_pieces: calls @p f for each of the consecutive pieces of @p cluster spanning at most
      /// MAX_CLUSTER_STEPS. Each piece of a too long cluster ends at the lowest-count sample (the latest on ties) in the
      /// second half of the longest prefix that fits. Ticks of a cluster do not decrease, so a cluster whose first and
      /// last ticks fit is a single piece (the common case, without a scan of the samples).
      template <typename F>
      void forEachGridPiece(std::span<const SciexWiffDecoder::RawTofPoint> cluster, F&& f)
      {
        if (cluster.empty()) return;
        if (SciexWiffDecoder::spanSteps(cluster.front().tick, cluster.back().tick) <= SciexWiffDecoder::MAX_CLUSTER_STEPS)
        {
          f(cluster);
          return;
        }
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
          f(rest.first(cut));
          rest = rest.subspan(cut);
        }
      }
    } // namespace

    // ---------------------------------------------------------------------------------------------
    // TofCalibration / Metadata (andes wiff.rs TofCalParams, WiffMetadata)
    // ---------------------------------------------------------------------------------------------

    SciexWiffDecoder::TofCalibration SciexWiffDecoder::Metadata::calForScan(std::size_t scan_idx) const
    {
      if (scan_idx < scan_cals.size())
      {
        const auto [a, b] = scan_cals[scan_idx];
        // andes uses every record with a finite a > 0 and a finite b; this port also falls back to the default for a
        // record that is implausible as a TOF calibration (all 165069 records of PXD030304 007L9 are plausible)
        if (isPlausibleTofCalibration(a, b)) return TofCalibration{a, b, default_cal.dt_bin};
      }
      return default_cal;
    }

    bool SciexWiffDecoder::isPlausibleTofCalibration(double a, double b)
    {
      if (!(std::isfinite(a) && a > 0.0 && std::isfinite(b) && std::abs(b) <= MAX_TOF_OFFSET_NS)) return false;
      const double root = a * (REFERENCE_FLIGHT_TIME_NS - b);
      const double mz = root * root;
      return std::isfinite(mz) && mz > MIN_PLAUSIBLE_MZ && mz < MAX_PLAUSIBLE_MZ;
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

      // The non-empty blocks tile the file: on PXD030304 run 190115_9131_004HL_007L9 (165068 non-empty blocks) and on
      // the QSTAR Elite and QTRAP files of ProteoWizard, every block starts where the previous one ends, the first at
      // block offset 0, and the last one ends exactly at the end of the file. andes only requires each block to start
      // inside the file; every further check here is not in andes.
      const std::string len_str = std::to_string(scan_file_len);
      // also if every record is empty: a file shorter than its header is truncated, not an empty run
      if (scan_file_len < scan_file_header_bytes)
      {
        fail(IDX_PATH, "the .wiff.scan file has " + len_str + " bytes, fewer than its " + std::to_string(scan_file_header_bytes) +
                       "-byte header; the file is truncated or not a .wiff.scan file");
      }
      std::uint64_t prev_offset = 0;
      std::uint64_t prev_end = scan_file_header_bytes; // end byte of the previous non-empty block (or of the header)
      std::optional<std::size_t> prev_k;               // previous non-empty record
      for (std::size_t k = 0; k < idx.size(); ++k)
      {
        const IdxRecord& rec = idx[k];
        if (rec.scan_size == 0) continue;
        // a non-empty block holds at least its 4-byte marker and its 4-byte base tick; a shorter one cannot be decoded
        if (rec.scan_size < SciexWiffDecoder::MIN_SCAN_BLOCK_BYTES)
        {
          fail(IDX_PATH, "scan " + std::to_string(k + 1) + " has a " + std::to_string(rec.scan_size) + "-byte block, shorter than the " +
                         std::to_string(SciexWiffDecoder::MIN_SCAN_BLOCK_BYTES) +
                         " bytes of its block marker and base tick; the scan index does not match the file");
        }
        // the blocks are padded to whole 4-byte words: all 165068 non-empty blocks of PXD030304 007L9 and all
        // non-empty records of the QSTAR Elite and QTRAP files of ProteoWizard have a size divisible by 4
        if (rec.scan_size % SCAN_BLOCK_ALIGNMENT_BYTES != 0)
        {
          fail(IDX_PATH, "scan " + std::to_string(k + 1) + " has a " + std::to_string(rec.scan_size) + "-byte block, not a multiple of " +
                         std::to_string(SCAN_BLOCK_ALIGNMENT_BYTES) + " bytes as the padded scan blocks are; the scan index does not "
                         "match the file");
        }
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
        // overlapping blocks: e.g. a corrupt scan_size covering most of the file would make the reader read, and
        // decode, the same bytes again for each such scan
        if (start < prev_end)
        {
          fail(IDX_PATH, "scan " + std::to_string(k + 1) + " starts at byte " + std::to_string(start) +
                         (prev_k ? ", inside the block of scan " + std::to_string(*prev_k + 1) + ", which ends at byte " + std::to_string(prev_end)
                                 : ", inside the " + std::to_string(scan_file_header_bytes) + "-byte file header") +
                         "; the scan index does not match the file layout");
        }
        // a gap: unindexed scan data, e.g. the block of a missing Idx record, after which every scan would be
        // assigned to the wrong experiment
        if (start > prev_end)
        {
          fail(IDX_PATH, "scan " + std::to_string(k + 1) + " starts at byte " + std::to_string(start) + ", " +
                         std::to_string(start - prev_end) + " bytes after the end of " +
                         (prev_k ? "the block of scan " + std::to_string(*prev_k + 1) : "the " + std::to_string(scan_file_header_bytes) + "-byte file header") +
                         " (byte " + std::to_string(prev_end) + "); the scan index does not reference these bytes, so a scan index "
                         "record may be missing and the scans after it would be assigned to the wrong SWATH window");
        }
        const std::uint64_t end = saturatingAdd(start, rec.scan_size);
        if (end > scan_file_len)
        {
          fail(IDX_PATH, "scan " + std::to_string(k + 1) + " ends at byte " + std::to_string(end) + ", past the end of the " +
                         len_str + "-byte .wiff.scan file; the scan index does not match the file");
        }
        prev_offset = rec.scan_offset;
        prev_end = end;
        prev_k = k;
      }

      // data after the last indexed block are not referenced by this scan index, e.g. the blocks of the further samples
      // of a concatenated run, which would be dropped silently. Without a non-empty record, the indexed data end with
      // the file header.
      if (scan_file_len > prev_end)
      {
        const std::string anchor = prev_k ? "the end of its last indexed scan (scan " + std::to_string(*prev_k + 1) + ", ending at byte " +
                                              std::to_string(prev_end) + ")"
                                          : "its " + std::to_string(scan_file_header_bytes) + "-byte header (every scan index record is empty)";
        fail(IDX_PATH, "the " + len_str + "-byte .wiff.scan file holds " + std::to_string(scan_file_len - prev_end) +
                       " bytes after " + anchor + " that the Sample1 scan index does not reference; the file may hold further "
                       "samples or runs, which this reader would silently drop. Convert it to mzML with msconvert first");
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
      fail(TDC_PATH, "TDCInfo holds an implausible TDC bin width of " + fmt(v) + " ns (expected above 0 and below " +
                     fmt(MAX_TDC_BIN_NS) + " ns); the run's m/z cannot be calibrated");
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
      // Not in andes (which gives no windows): a SWATHMethod stream that exists but is too short for its header is
      // corrupt and fails like any other corrupt optional stream (see the class documentation)
      if (data.size() < 40)
      {
        fail(SWATH_PATH, "SWATHMethod stream is " + std::to_string(data.size()) + " bytes, too short to hold the isolation window table");
      }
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
                           " in the method has an invalid m/z range (" + fmt(lo) + " to " + fmt(hi) +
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

    std::optional<std::uint32_t> SciexWiffDecoder::parseExperimentScanType(std::span<const std::uint8_t> header)
    {
      // Not as andes, which reads the u32 at 0xB0 (the number of mass ranges) as the MS level. Layout identified on
      // the TripleTOF 6600 run of PXD030304 and the QSTAR Elite and QTRAP files of ProteoWizard (all with the default
      // name "New experiment": u16 28 at 0x5A, ff ff at 0x78, scan type at 0x7A).
      constexpr std::size_t name_len_pos = 0x5A;
      if (header.size() < name_len_pos + 2) return std::nullopt;
      const std::size_t pos = name_len_pos + 2 + readU16(header.data() + name_len_pos); // after the name
      if (header.size() < pos + 6 || header[pos] != 0xff || header[pos + 1] != 0xff) return std::nullopt;
      return readU32(header.data() + pos + 2);
    }

    std::optional<std::pair<double, double>> SciexWiffDecoder::parseExperimentScanWindow(std::span<const std::uint8_t> header_ex)
    {
      // Not as andes, which reads 0x3A / 0x42: on the TripleTOF 6600 run 190115_9131_004HL_007L9_M06_S_1 (PXD030304)
      // 0x3A holds the bytes 00 00 0f 00 00 00 00 00 (a denormal of about 3.2e-313 as f64) and 0x42 the lower limit.
      // The range is the f64 pair at 0x42 / 0x4A there: 350 / 1250 for the MS1 experiment and 100 / 2000 for all 100
      // MS2 experiments, matching the m/z range of the acquired data (MS1 350.00 to 1249.99, MS2 100.02 to 2000.00).
      if (header_ex.size() < 0x52) return std::nullopt;
      const double lo = readF64(header_ex.data() + 0x42);
      const double hi = readF64(header_ex.data() + 0x4A);
      if (std::isfinite(lo) && std::isfinite(hi) && lo >= 1.0 && hi > lo && hi <= 10000.0) return std::make_pair(lo, hi);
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

    void SciexWiffDecoder::checkSingleAcquisition(const std::vector<std::string>& stream_paths)
    {
      // storage names (original case) of the samples, methods and periods of Method1/DeviceMethod0
      std::vector<std::string> samples, methods, periods;
      auto addUnique = [](std::vector<std::string>& v, const std::string& name)
      {
        const std::string key = toLowerAscii(name);
        if (std::none_of(v.begin(), v.end(), [&key](const std::string& n) { return toLowerAscii(n) == key; })) v.push_back(name);
      };
      for (const std::string& path : stream_paths)
      {
        std::vector<std::string> parts;
        std::size_t pos = 0;
        while (pos <= path.size())
        {
          const std::size_t next = std::min(path.find('/', pos), path.size());
          if (next > pos) parts.push_back(path.substr(pos, next - pos));
          pos = next + 1;
        }
        // only storages count: a stream needs at least one more path component below the numbered name
        if (parts.size() < 3) continue;
        const std::string top = toLowerAscii(parts[0]);
        if (top == "samplesubtree" && isNumberedStorage(parts[1], "sample"))
        {
          addUnique(samples, parts[1]);
        }
        else if (top == "methodsubtree" && isNumberedStorage(parts[1], "method"))
        {
          addUnique(methods, parts[1]);
          if (parts.size() >= 5 && toLowerAscii(parts[1]) == "method1" && toLowerAscii(parts[2]) == "devicemethod0" &&
              isNumberedStorage(parts[3], "period"))
          {
            addUnique(periods, parts[3]);
          }
        }
      }
      auto onlyIs = [](const std::vector<std::string>& v, const std::string& name)
      {
        return std::all_of(v.begin(), v.end(), [&name](const std::string& n) { return toLowerAscii(n) == name; });
      };
      const std::string split_hint = "Convert it to mzML with msconvert first, which writes each sample to its own mzML file";
      if (!onlyIs(samples, "sample1"))
      {
        fail("/SampleSubtree", "the .wiff file holds " + std::to_string(samples.size()) + " samples (" + listNames(samples) +
                               "); this reader supports single-sample SCIEX .wiff files only (it reads Sample1) and would silently "
                               "drop the other samples. " + split_hint);
      }
      if (!onlyIs(methods, "method1"))
      {
        fail("/MethodSubtree", "the .wiff file holds " + std::to_string(methods.size()) + " acquisition methods (" + listNames(methods) +
                               "); this reader supports single-sample SCIEX .wiff files with one method only (it reads Method1). " +
                               split_hint);
      }
      if (!onlyIs(periods, "period0"))
      {
        fail("/MethodSubtree/Method1/DeviceMethod0", "the acquisition method holds " + std::to_string(periods.size()) + " periods (" +
                                                     listNames(periods) + "); multi-period acquisitions are not supported: this reader "
                                                     "reads Period0 only and would mislabel or drop the scans of the other periods. "
                                                     "Convert the file to mzML with msconvert first");
      }
    }

    void SciexWiffDecoder::checkCyclePattern(const std::vector<IdxRecord>& idx, std::size_t n_exp)
    {
      if (n_exp < 3 || idx.size() < 2 * n_exp + 1) return; // no MS2 slot besides the cycle ends, or fewer than two cycles of steps
      auto differs = [](double x, double ref) { return std::fabs(x - ref) > std::max(MIN_CYCLE_STEP_DIFF_MS, MIN_CYCLE_STEP_DIFF_FRACTION * std::fabs(ref)); };
      // step k: retention time from scan k to scan k + 1, in slot k % n_exp
      auto step = [&idx](std::size_t k) { return idx[k + 1].rt_ms - idx[k].rt_ms; };
      std::vector<double> slot_median(n_exp, 0.0);
      {
        std::vector<std::vector<double>> by_slot(n_exp);
        for (std::size_t k = 0; k + 1 < idx.size(); ++k)
        {
          if (std::isfinite(step(k))) by_slot[k % n_exp].push_back(step(k));
        }
        for (std::size_t p = 0; p < n_exp; ++p) slot_median[p] = median(by_slot[p]);
      }
      std::vector<double> ms2_medians(slot_median.begin() + 1, slot_median.end() - 1);
      const double ms2_median = median(ms2_medians);
      std::optional<std::size_t> distinct_slot;
      for (std::size_t p = 0; p < n_exp && !distinct_slot; ++p)
      {
        if (differs(slot_median[p], ms2_median)) distinct_slot = p;
      }
      if (!distinct_slot) return; // no timing signature: a shift cannot be seen
      const std::string why = "; an Idx record may be missing, so the scans after it would be assigned to the wrong experiment and SWATH "
                              "window. Convert the run to mzML with msconvert";
      if (*distinct_slot != 0)
      {
        fail(IDX_PATH, "the retention-time pattern of the scan index does not repeat every " + std::to_string(n_exp) +
                       " scans as the method requires: the median step after experiment " + std::to_string(*distinct_slot + 1) + " (" +
                       fmt(slot_median[*distinct_slot]) + " ms) differs from that between MS2 scans (" + fmt(ms2_median) +
                       " ms), but the step after the MS1 scan (" + fmt(slot_median[0]) + " ms) does not" + why);
      }
      // A record missing in the run shifts the steps before and after the MS1 scan in every later cycle: both differ
      // from the medians of their slots (n_exp - 1 and 0). An acquisition pause lengthens one step, so it cannot make
      // both steps around an MS1 scan differ.
      for (std::size_t k = n_exp - 1; k + 2 < idx.size(); k += n_exp)
      {
        if (std::isfinite(step(k)) && std::isfinite(step(k + 1)) && differs(step(k), slot_median[n_exp - 1]) &&
            differs(step(k + 1), slot_median[0]))
        {
          fail(IDX_PATH, "the retention-time pattern of the scan index does not repeat every " + std::to_string(n_exp) + " scans at scan " +
                         std::to_string(k + 2) + ": the steps before (" + fmt(step(k)) + " ms) and after (" + fmt(step(k + 1)) +
                         " ms) this MS1 scan differ from the medians of the run (" + fmt(slot_median[n_exp - 1]) + " and " +
                         fmt(slot_median[0]) + " ms)" + why);
        }
      }
    }

    SciexWiffDecoder::Metadata SciexWiffDecoder::loadMetadata(const CompoundFileReader& cfb)
    {
      checkSingleAcquisition(cfb.listStreams());
      Metadata meta;
      const auto idx_bytes = cfb.tryReadStream(IDX_PATH);
      if (!idx_bytes) fail(IDX_PATH, "missing /SampleSubtree/Sample1/Idx stream");
      meta.idx = parseIdx(*idx_bytes);

      std::optional<double> tdc_bin;
      if (const auto tdc = cfb.tryReadStream(TDC_PATH)) tdc_bin = parseTdcBinNs(*tdc);
      meta.tdc_bin_defaulted = !tdc_bin.has_value();
      const double dt_bin = tdc_bin.value_or(DEFAULT_TDC_BIN_NS);

      std::optional<std::pair<TofCalibration, std::vector<std::pair<double, double>>>> tof;
      std::uint32_t tof_record_count = 0; // number of per-scan records declared in the TOFCalibrationData header
      if (const auto tof_bytes = cfb.tryReadStream(TOF_PATH))
      {
        tof = parseTofCalibration(*tof_bytes, dt_bin);
        if (tof_bytes->size() >= TOF_HEADER_BYTES) tof_record_count = readU32(tof_bytes->data() + TOF_RECORD_COUNT_POS);
      }
      if (!tof)
      {
        fail(TOF_PATH, "missing or empty TripleTOF TOFCalibrationData stream; the native .wiff reader supports TripleTOF SWATH "
                       "runs only (QTRAP and triple-quadrupole runs have no TOF calibration), convert other .wiff files to mzML "
                       "with msconvert");
      }
      // Not in andes: quadrupole instruments (e.g. the 4000 QTRAP) write a TOFCalibrationData stream holding the
      // placeholders a = b = 1.7e+307, which pass the andes check (finite, a > 0) and would label their (non-TOF)
      // scans as empty TOF spectra
      if (!isPlausibleTofCalibration(tof->first.a, tof->first.b))
      {
        fail(TOF_PATH, "TripleTOF TOFCalibrationData stream: its default calibration (a = " +
                       fmt(tof->first.a) + ", b = " + fmt(tof->first.b) +
                       ") is implausible for a TOF instrument, as the placeholder written by quadrupole instruments such as "
                       "the QTRAP. The native .wiff reader supports TripleTOF SWATH runs only, convert other .wiff files to "
                       "mzML with msconvert");
      }
      meta.default_cal = tof->first;
      meta.scan_cals = std::move(tof->second);
      // Not in andes: TOFCalibrationData holds one record per scan (PXD030304 007L9: 165069 records, declared at 0x34,
      // for 165069 Idx records). A missing Idx record would shift every later scan to the wrong experiment; this
      // catches it as long as the calibration table is intact. Files without per-scan records (count 0, e.g. the
      // QSTAR Elite) use the default calibration and are not checked: in them, a missing empty record (a missing
      // non-empty one leaves a gap, checkScanLayout()) is only seen through the timing (checkCyclePattern()) and can go
      // undetected, e.g. with fewer than 5 experiments
      if ((tof_record_count > 0 || !meta.scan_cals.empty()) &&
          (tof_record_count != meta.scan_cals.size() || meta.scan_cals.size() != meta.idx.size()))
      {
        fail(TOF_PATH, "the TOFCalibrationData stream declares " + std::to_string(tof_record_count) + " per-scan calibration records and holds " +
                       std::to_string(meta.scan_cals.size()) + ", but the scan index has " + std::to_string(meta.idx.size()) +
                       " records; the scan index and the TOF calibration table disagree (an Idx record may be missing), so the "
                       "scans cannot be assigned to their experiments");
      }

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
        // Not as andes, which takes the MS level from the u32 at 0xB0 if it is 1 or 2 (that field is the number of mass
        // ranges, 1 and 2 on TripleTOF SWATH runs) and by position otherwise: the MS level comes from the scan type, TOF
        // MS (8) for MS1 and TOF product ion (9) for MS2. Any other scan type (e.g. 4 MRM of the QTRAPs, 1 SIM of the
        // 4000 QTRAP) or an unexpected header layout is refused; only a missing ExperimentHeader falls back by position
        // (MS1 for the first experiment, MS2 for the others).
        if (header)
        {
          const std::optional<std::uint32_t> scan_type = parseExperimentScanType(*header);
          if (!scan_type || (*scan_type != SCAN_TYPE_TOF_MS && *scan_type != SCAN_TYPE_TOF_PRODUCT_ION))
          {
            fail(base + "/ExperimentHeader",
                 "experiment " + std::to_string(e + 1) +
                 (scan_type ? " has " + scanTypeText(*scan_type)
                            : " has a " + std::to_string(header->size()) + "-byte ExperimentHeader of unexpected layout (no scan type after "
                              "the experiment name)") +
                 "; the native .wiff reader supports TripleTOF SWATH runs (TOF MS scan type 8 and TOF product ion scan type 9) only, "
                 "convert other .wiff files to mzML with msconvert");
          }
          em.ms_level = *scan_type == SCAN_TYPE_TOF_MS ? 1 : 2;
        }
        else
        {
          em.ms_level = e == 0 ? 1 : 2;
        }
        if (header_ex) em.scan_window = parseExperimentScanWindow(*header_ex);
        if (mass_range) em.collision_energy = parseMassRangeCollisionEnergy(*mass_range);

        if (em.ms_level == 2)
        {
          // Not in andes: the SWATH layout is an MS1 experiment followed by the MS2 experiments of the windows
          if (e == 0)
          {
            fail(SWATH_PATH, "the first experiment is an MS2 experiment; the native .wiff reader supports SWATH (DIA) "
                             "acquisitions of an MS1 experiment followed by MS2 experiments only, convert other .wiff files to mzML");
          }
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
        else if (e > 0)
        {
          // Not in andes, which reads an MS1 experiment anywhere in the cycle: the SWATH layout has one MS1 experiment,
          // the first. A further MS1 experiment would also leave a SWATH window without its MS2 experiment.
          fail(base + "/ExperimentHeader", "experiment " + std::to_string(e + 1) + " is a further MS1 experiment; the native .wiff "
                                           "reader supports SWATH (DIA) acquisitions of an MS1 experiment followed by MS2 experiments "
                                           "only, convert other .wiff files to mzML");
        }
        meta.experiments.push_back(em);
      }
      // Not in andes, which reads such a run (e.g. TOF MS1 only) as MS1 spectra. Checked after the experiments, so a
      // data-dependent run without SWATHMethod fails above with the andes message naming its first MS2 experiment.
      // With windows, every window has its MS2 experiment: n_exp is at least the number of windows plus one, every
      // experiment after the first is MS2, and an MS2 experiment beyond the windows fails above.
      if (swath_windows.empty())
      {
        fail(SWATH_PATH, "the method has no SWATH isolation windows (missing or empty SWATHMethod stream); the native .wiff "
                         "reader supports SWATH (DIA) acquisitions only, convert other .wiff files to mzML");
      }
      checkCyclePattern(meta.idx, n_exp);
      return meta;
    }

    // ---------------------------------------------------------------------------------------------
    // .wiff.scan decoding and centroiding (andes scan.rs)
    // ---------------------------------------------------------------------------------------------

    std::vector<SciexWiffDecoder::RawTofPoint> SciexWiffDecoder::decodeScanBlock(std::span<const std::uint8_t> block)
    {
      std::vector<RawTofPoint> points;
      decodeScanBlock(block, points);
      return points;
    }

    SciexWiffDecoder::ScanBlockEnd SciexWiffDecoder::decodeScanBlock(std::span<const std::uint8_t> block, std::vector<RawTofPoint>& points)
    {
      points.clear();
      if (block.size() < 4) return ScanBlockEnd::TRUNCATED_TOKEN; // no base tick
      // Every sample takes at least one byte of the block, so this avoids reallocations for blocks up to 1 MiB (TripleTOF
      // scans take some kB). Capped: the block size comes from the scan index, and decoding may stop early (e.g. at a
      // corrupt token), so a corrupt huge size must not reserve 8 bytes per block byte up front.
      points.reserve(std::min<std::size_t>(block.size() - 4, std::size_t(1) << 20));
      const std::uint64_t init_tick = readU32(block.data());
      std::uint64_t cur_t = 0;
      std::size_t i = 4;
      while (i < block.size())
      {
        const std::uint8_t b = block[i];
        // Not as andes, which stops at ff ff ff ff anywhere (its block includes the marker of the next block, as it
        // reads 4 bytes after the true start): the block ends in 1 to 4 bytes of 0xFF padding. A truncated 0xff gap
        // token would need 9 bytes, so the padding cannot be mistaken for a token.
        if (b == 0xff && block.size() - i <= MAX_SCAN_BLOCK_PADDING_BYTES &&
            std::all_of(block.begin() + static_cast<std::ptrdiff_t>(i), block.end(), [](std::uint8_t x) { return x == 0xff; }))
        {
          return ScanBlockEnd::PADDING;
        }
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
            if (!v) return ScanBlockEnd::TRUNCATED_TOKEN;
            std::tie(count, step) = *v;
          }
          const auto tick = tickAt(init_tick, cur_t);
          if (!tick) return ScanBlockEnd::TICK_LIMIT;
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
            if (!v) return ScanBlockEnd::TRUNCATED_TOKEN;
            std::tie(dt, step) = *v;
          }
          if (cur_t > std::numeric_limits<std::uint64_t>::max() - dt) return ScanBlockEnd::TICK_LIMIT;
          const std::uint64_t next = cur_t + dt;
          if (!tickAt(init_tick, next)) return ScanBlockEnd::TICK_LIMIT;
          cur_t = next;
          i += step;
        }
      }
      return ScanBlockEnd::END_OF_BLOCK;
    }

    std::vector<SciexWiffDecoder::Centroid> SciexWiffDecoder::centroidTofPoints(const std::vector<RawTofPoint>& points, const TofCalibration& cal)
    {
      std::vector<Centroid> out;
      CentroidScratch scratch;
      centroidTofPoints(points, cal, out, scratch);
      return out;
    }

    void SciexWiffDecoder::centroidTofPoints(const std::vector<RawTofPoint>& points, const TofCalibration& cal, std::vector<Centroid>& out,
                                             CentroidScratch& scratch)
    {
      out.clear();
      if (points.size() < MIN_CLUSTER_POINTS) return;
      // about one centroid per six samples on TripleTOF data
      out.reserve(points.size() / 4);
      const std::span<const RawTofPoint> all(points);
      std::size_t start = 0;
      while (start < points.size())
      {
        std::size_t end = start + 1;
        // a falling tick or a gap of more than CLUSTER_GAP_TICKS ends the cluster
        while (end < points.size() && points[end].tick >= points[end - 1].tick && points[end].tick - points[end - 1].tick <= CLUSTER_GAP_TICKS) ++end;
        forEachGridPiece(all.subspan(start, end - start), [&](std::span<const RawTofPoint> piece)
        {
          if (piece.size() >= MIN_CLUSTER_POINTS) centroidCluster(piece, cal, out, scratch);
        });
        start = end;
      }
      out.erase(std::remove_if(out.begin(), out.end(),
                               [](const Centroid& c) { return !(std::isfinite(c.first) && c.first > 0.0 && std::isfinite(c.second) && c.second > 0.0f); }),
                out.end());
      if (!std::is_sorted(out.begin(), out.end(), [](const Centroid& x, const Centroid& y) { return x.first < y.first; }))
      {
        std::stable_sort(out.begin(), out.end(), [](const Centroid& x, const Centroid& y) { return x.first < y.first; });
      }
    }

  } // namespace Internal
} // namespace OpenMS

#endif // WITH_SCIEX_WIFF
