// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause AND Apache-2.0
// Contains code ported from andes (https://github.com/bigbio/andes, Copyright 2026 The andes authors),
// licensed under the Apache License 2.0; see cmake/third_party_licenses/andes. Modified for OpenMS.
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#pragma once

// Test-only synthetic SCIEX .wiff/.wiff.scan fixtures (ported from the andes tests), shared by the class tests of
// SciexWiffFile and SwathFile. Header-only; requires WITH_SCIEX_WIFF.

#include <OpenMS/config.h>

#ifdef WITH_SCIEX_WIFF

#include <OpenMS/CompoundFileTestWriter.h>
#include <OpenMS/FORMAT/HANDLERS/SciexWiffDecoder.h>

#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <system_error>
#include <initializer_list>
#include <string>
#include <utility>
#include <vector>

namespace OpenMS
{
  namespace Test
  {
    namespace SciexWiffFixture
    {
      using OpenMS::Internal::SciexWiffDecoder;

      using Bytes = std::vector<std::uint8_t>;
      using Streams = std::vector<std::pair<std::string, Bytes>>;

      inline void putU16(Bytes& b, std::size_t at, std::uint16_t v)
      {
        for (int k = 0; k < 2; ++k) b.at(at + k) = static_cast<std::uint8_t>(v >> (8 * k));
      }

      inline void putU32(Bytes& b, std::size_t at, std::uint32_t v)
      {
        for (int k = 0; k < 4; ++k) b.at(at + k) = static_cast<std::uint8_t>(v >> (8 * k));
      }

      inline void putF64(Bytes& b, std::size_t at, double d)
      {
        std::uint64_t v;
        std::memcpy(&v, &d, sizeof(v));
        for (int k = 0; k < 8; ++k) b.at(at + k) = static_cast<std::uint8_t>(v >> (8 * k));
      }

      inline void putF32(Bytes& b, std::size_t at, float f)
      {
        std::uint32_t v;
        std::memcpy(&v, &f, sizeof(v));
        putU32(b, at, v);
      }

      inline void append(Bytes& b, std::initializer_list<std::uint8_t> bytes)
      {
        b.insert(b.end(), bytes.begin(), bytes.end());
      }

      inline void appendU32(Bytes& b, std::uint32_t v)
      {
        b.resize(b.size() + 4);
        putU32(b, b.size() - 4, v);
      }

      inline void appendF32(Bytes& b, float f)
      {
        b.resize(b.size() + 4);
        putF32(b, b.size() - 4, f);
      }

      /// Byte position of the scan type in experimentHeader() (after the default experiment name)
      constexpr std::size_t EXPERIMENT_SCAN_TYPE_POS = 0x7A;
      /// Byte position of the number of mass ranges in experimentHeader() (its last u32)
      constexpr std::size_t EXPERIMENT_MASS_RANGES_POS = 0xB0;

      /// A 180-byte ExperimentHeader as on the TripleTOF 6600 run of PXD030304: the default experiment name "New
      /// experiment" (u16 byte length 28 at 0x5A, UTF-16 text from 0x5C), ff ff, the scan type (u32 at 0x7A; 8 TOF MS,
      /// 9 TOF product ion) and, as the last u32 (0xB0), the number of mass ranges (1 for MS1, 2 for SWATH MS2)
      inline Bytes experimentHeader(std::uint32_t scan_type, std::uint32_t mass_ranges)
      {
        Bytes eh(180, 0);
        const std::string name = "New experiment";
        putU16(eh, 0x5A, static_cast<std::uint16_t>(2 * name.size()));
        for (std::size_t k = 0; k < name.size(); ++k) eh[0x5C + 2 * k] = static_cast<std::uint8_t>(name[k]);
        eh[0x78] = 0xff;
        eh[0x79] = 0xff;
        putU32(eh, EXPERIMENT_SCAN_TYPE_POS, scan_type);
        putU32(eh, EXPERIMENT_MASS_RANGES_POS, mass_ranges);
        return eh;
      }

      /// The 44-byte header of a .wiff.scan file (the same in every file seen: TripleTOF 6600, QSTAR Elite, QTRAPs)
      inline Bytes scanFileHeader()
      {
        Bytes h(SciexWiffDecoder::SCAN_FILE_HEADER_BYTES, 0);
        putU32(h, 0, 0x582);
        putU32(h, 20, 0x11111111);
        putU32(h, 24, 0x582);
        putU32(h, 28, 1);
        return h;
      }

      /// A .wiff.scan block: the ff ff ff ff marker, the base tick @p init_tick, the token bytes @p tokens and 1 to 4
      /// bytes of 0xff padding up to a multiple of 4 bytes
      inline Bytes scanBlock(std::uint32_t init_tick, std::initializer_list<std::uint8_t> tokens)
      {
        Bytes blk{0xff, 0xff, 0xff, 0xff};
        appendU32(blk, init_tick);
        blk.insert(blk.end(), tokens.begin(), tokens.end());
        do blk.push_back(0xff); while (blk.size() % 4 != 0);
        return blk;
      }

      /// Writes a compound file holding @p streams to @p path
      inline void writeCompoundFile(const std::string& path, const Streams& streams, unsigned version = 3)
      {
        Test::CompoundFileTestWriter w(version);
        for (const auto& [p, data] : streams) w.addStream(p, data);
        w.write(path);
      }

      /// Variants of the synthetic run written by writeSyntheticWiffPair()
      struct WiffPairOptions
      {
        unsigned cfb_version = 3;        ///< CFB major version of the .wiff container
        bool with_scan_file = true;      ///< write the .wiff.scan file
        bool add_sample2 = false;        ///< append a second sample (Sample2 with its own Idx and Method2) whose blocks follow Sample1's
        bool add_period1 = false;        ///< add a second period (Period1) to Method1/DeviceMethod0
        Streams extra_streams;           ///< further streams of the container (e.g. other device methods or sample tables)
        std::size_t trailing_scan_bytes = 0; ///< bytes (0xff) appended to the .wiff.scan file after the last indexed block
        /// SWATH windows (lower, upper m/z) of the method, one MS2 experiment and one MS2 scan (the peak of the default
        /// MS2 scan) per window in the cycle; empty for the default single window 399.5-406.5
        std::vector<std::pair<double, double>> swath_windows;
      };

      /// andes tests/sciex_wiff.rs write_synthetic_wiff_pair: one cycle of a SWATH run, an MS1 scan (one peak) and an MS2
      /// scan (one peak) with a 399.5-406.5 isolation window and collision energy 22.05 eV. Returns the .wiff path.
      inline std::string writeSyntheticWiffPair(const std::string& dir, const WiffPairOptions& opt)
      {
        const unsigned cfb_version = opt.cfb_version;
        const bool with_scan_file = opt.with_scan_file;
        const std::string wiff_path = dir + "/synthetic.wiff";
        const std::string scan_path = dir + "/synthetic.wiff.scan";

        const double a = 0.0007018860047;
        const double b = -14.661869181;
        const double dt_bin = 0.025;
        const std::vector<std::pair<double, double>> windows =
          opt.swath_windows.empty() ? std::vector<std::pair<double, double>>{{399.5, 406.5}} : opt.swath_windows;
        const std::size_t n_ms2 = windows.size();

        // 24 bytes: marker, base tick, five 3-byte tokens, 1 byte padding
        const Bytes blk0 = scanBlock(1201760, {0x7d, 0xe8, 0x03, 0x7d, 0xb8, 0x0b, 0x7d, 0xcc, 0x10, 0x7d, 0xb8, 0x0b, 0x7d, 0xe8, 0x03});
        // 20 bytes: marker, base tick, three 3-byte tokens, 3 bytes padding
        const Bytes blk1 = scanBlock(774716, {0x7d, 0x20, 0x03, 0x7d, 0x84, 0x03, 0x7d, 0x20, 0x03});

        if (with_scan_file)
        {
          Bytes scan_bytes = scanFileHeader();
          for (int s = 0; s < (opt.add_sample2 ? 2 : 1); ++s) // the second sample's blocks follow the first sample's
          {
            scan_bytes.insert(scan_bytes.end(), blk0.begin(), blk0.end());
            for (std::size_t k = 0; k < n_ms2; ++k) scan_bytes.insert(scan_bytes.end(), blk1.begin(), blk1.end());
          }
          scan_bytes.insert(scan_bytes.end(), opt.trailing_scan_bytes, 0xff);
          std::ofstream os(scan_path, std::ios::binary | std::ios::trunc);
          os.write(reinterpret_cast<const char*>(scan_bytes.data()), static_cast<std::streamsize>(scan_bytes.size()));
        }

        // Idx of a sample whose blocks (MS1, then one MS2 block per window) start at block offset @p base
        auto makeIdx = [&blk0, &blk1, n_ms2](std::uint32_t base)
        {
          struct Rec { std::uint32_t off, sz; double rt_ms, tic; };
          std::vector<Rec> recs{{base, static_cast<std::uint32_t>(blk0.size()), 174.0, 12300.0}};
          for (std::size_t k = 0; k < n_ms2; ++k)
          {
            recs.push_back({base + static_cast<std::uint32_t>(blk0.size() + k * blk1.size()), static_cast<std::uint32_t>(blk1.size()),
                            231.0 + 57.0 * static_cast<double>(k), 2500.0});
          }
          Bytes idx(32 + recs.size() * 54, 0);
          putU32(idx, 4, 4);
          for (std::size_t k = 0; k < recs.size(); ++k)
          {
            const std::size_t r = 32 + k * 54;
            putU32(idx, r, recs[k].off);
            putU32(idx, r + 4, recs[k].sz);
            putF64(idx, r + 8, recs[k].rt_ms);
            putF64(idx, r + 18, recs[k].tic);
          }
          return idx;
        };
        const Bytes idx = makeIdx(0);

        Bytes tdc(72, 0);
        putF64(tdc, 32, dt_bin);

        // one calibration record per scan (Idx record), their number at 0x34
        const std::size_t n_scans = 1 + n_ms2;
        Bytes tof(56 + n_scans * 20, 0);
        putF64(tof, 32, a);
        putF64(tof, 40, b);
        putU32(tof, 52, static_cast<std::uint32_t>(n_scans));
        for (std::size_t k = 0; k < n_scans; ++k)
        {
          putF64(tof, 56 + k * 20, a);
          putF64(tof, 56 + k * 20 + 8, b);
        }

        Bytes ps(78, 0);
        putU32(ps, 0x4A, 2);

        Bytes sw(40 + 20 * n_ms2, 0);
        putU16(sw, 36, 1);
        putU16(sw, 38, static_cast<std::uint16_t>(n_ms2));
        for (std::size_t k = 0; k < n_ms2; ++k)
        {
          putF64(sw, 40 + 20 * k, windows[k].first);
          putF64(sw, 48 + 20 * k, windows[k].second);
          putF32(sw, 56 + 20 * k, 5.0f);
        }

        const Bytes eh0 = experimentHeader(SciexWiffDecoder::SCAN_TYPE_TOF_MS, 1);
        const Bytes eh1 = experimentHeader(SciexWiffDecoder::SCAN_TYPE_TOF_PRODUCT_ION, 2);

        Bytes mr1;
        append(mr1, {0x04, 0x00, 'C', 0, 'E', 0});
        appendF32(mr1, 22.05f);

        // the streams of one sample and of its method
        auto sampleStreams = [&](const std::string& sample, const std::string& method, const Bytes& sample_idx)
        {
          return Streams{
            {"/SampleSubtree/" + sample + "/Idx", sample_idx},
            {"/SampleSubtree/" + sample + "/TDCInfo", tdc},
            {"/SampleSubtree/" + sample + "/TOFCalibrationData", tof},
            {"/MethodSubtree/" + method + "/DeviceMethod0/SWATHMethod", sw},
            {"/MethodSubtree/" + method + "/DeviceMethod0/Period0/PeriodStream", ps},
            {"/MethodSubtree/" + method + "/DeviceMethod0/Period0/Experiment0/ExperimentHeader", eh0},
            {"/MethodSubtree/" + method + "/DeviceMethod0/Period0/Experiment1/ExperimentHeader", eh1},
            {"/MethodSubtree/" + method + "/DeviceMethod0/Period0/Experiment1/MassRangeEx/MassRangeEx", mr1},
          };
        };
        Streams streams = sampleStreams("Sample1", "Method1", idx);
        if (opt.add_sample2)
        {
          const Streams s2 = sampleStreams("Sample2", "Method2", makeIdx(static_cast<std::uint32_t>(blk0.size() + n_ms2 * blk1.size())));
          streams.insert(streams.end(), s2.begin(), s2.end());
        }
        if (opt.add_period1)
        {
          streams.emplace_back("/MethodSubtree/Method1/DeviceMethod0/Period1/PeriodStream", ps);
          streams.emplace_back("/MethodSubtree/Method1/DeviceMethod0/Period1/Experiment0/ExperimentHeader", eh0);
          streams.emplace_back("/MethodSubtree/Method1/DeviceMethod0/Period1/Experiment1/ExperimentHeader", eh1);
        }
        streams.insert(streams.end(), opt.extra_streams.begin(), opt.extra_streams.end());
        writeCompoundFile(wiff_path, streams, cfb_version);
        return wiff_path;
      }

      /// writeSyntheticWiffPair() of the default single-sample run
      inline std::string writeSyntheticWiffPair(const std::string& dir, unsigned cfb_version = 3, bool with_scan_file = true)
      {
        WiffPairOptions opt;
        opt.cfb_version = cfb_version;
        opt.with_scan_file = with_scan_file;
        return writeSyntheticWiffPair(dir, opt);
      }

      /**
        Truncates the .wiff.scan file of @p wiff_path to its header, i.e. removes all scan blocks. Meant to be called
        from a consumer while SciexWiffFile reads the run (e.g. in setExperimentalSettings(), which comes after the
        files were opened and their layout was checked, but before any block is read): every block read after it
        fails, so a reader that decodes peaks throws Exception::ParseError while a metadata-only reader succeeds.
        Returns false if the file could not be truncated (e.g. on a platform that refuses to resize an open file).
      */
      inline bool truncateScanBlocks(const std::string& wiff_path)
      {
        std::error_code ec;
        std::filesystem::resize_file(wiff_path + ".scan", SciexWiffDecoder::SCAN_FILE_HEADER_BYTES, ec);
        return !ec;
      }
    } // namespace SciexWiffFixture
  } // namespace Test
} // namespace OpenMS

#endif // WITH_SCIEX_WIFF
