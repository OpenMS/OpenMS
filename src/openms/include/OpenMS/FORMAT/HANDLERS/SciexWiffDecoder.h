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

#include <OpenMS/config.h>

#ifdef WITH_SCIEX_WIFF

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace OpenMS
{
  namespace Internal
  {
    class CompoundFileReader;

    /**
      @brief Decoding of SCIEX TripleTOF .wiff metadata streams and .wiff.scan spectrum blocks (internal).

      Building blocks of SciexWiffFile, exposed for unit testing only; not part of the public API.

      A SCIEX TripleTOF run consists of two files:
      - the .wiff file, a Compound File Binary (CFB / OLE2) container read with CompoundFileReader. It holds
        the scan index (<tt>/SampleSubtree/Sample1/Idx</tt>), the TOF calibration
        (<tt>TOFCalibrationData</tt>), the TDC bin width (<tt>TDCInfo</tt>) and the acquisition method
        (<tt>/MethodSubtree/Method1/DeviceMethod0/...</tt>: <tt>PeriodStream</tt>, <tt>SWATHMethod</tt> and
        per experiment <tt>ExperimentHeader</tt>, <tt>ExperimentHeaderEx</tt>, <tt>MassRangeEx/MassRangeEx</tt>);
      - the paired .wiff.scan file: a 44-byte header followed by one block per scan, located by the
        Idx records (offsets count from the end of the header). The blocks are contiguous: each non-empty block
        starts where the previous one ends, and the last one ends at the end of the file.

      Every non-empty block starts with the marker <tt>ff ff ff ff</tt> and a little-endian @c uint32 base tick
      @c init, followed by an opcode byte stream up to the end of the block, then 1 to 4 bytes of 0xFF padding (the
      block size is a multiple of 4):
      - <tt>0x00..0x7f</tt>: intensity token (<tt><= 0x7b</tt>: literal value; <tt>0x7c</tt>, <tt>0x7d</tt>,
        <tt>0x7e</tt>, <tt>0x7f</tt> precede a 1-, 2-, 4- or 8-byte little-endian value). It gives the sample
        <tt>(init + 4 * t, value)</tt> if the value is non-zero and advances the time step @c t by one.
      - <tt>0x80..0xff</tt>: time-bin gap token (<tt><= 0xfb</tt>: <tt>b & 0x7f</tt>; <tt>0xfc..0xff</tt>
        precede a value of the same widths) adding to @c t.

      Decoding stops at the padding (or the end of the block), at a truncated wide value, and where a tick would
      pass the @c uint32 range; the last two mean the block is corrupt. Ticks convert to m/z with the quadratic calibration <tt>m/z = (a * (tick * dt_bin - b))^2</tt>.

      The decoded profile is centroided by centroidTofPoints(): samples at most 5 steps apart form a cluster,
      a [0.25, 0.5, 0.25]-smoothed grid is split into peaks at local maxima (merging two peaks whose valley is above
      55 % of the smaller apex, or that have fewer than 2 samples), the peak m/z is the intensity-weighted mean
      tick of the samples whose smoothed value is at least 30 % of the apex, and the peak intensity is the
      trapezoid area of the raw samples (in steps) times the m/z width of one step. These intensities are profile
      areas and differ from the centroid intensities written by the SCIEX converters (Pearson r of the log
      intensities about 0.91 on PXD030304). A cluster of a single sample (an isolated TDC bin with no other sample
      within CLUSTER_GAP_TICKS, mostly a single ion hit) gives no centroid (MIN_CLUSTER_POINTS, as andes): on
      PXD030304 run 190115_9131_004HL_007L9 these hold about 42 % of the MS2 and 5 % of the MS1 detector counts.

      This is a C++ port of the native SCIEX reader of andes (https://github.com/bigbio/andes, PR 627,
      crates/input/src/sciex/{wiff,scan}.rs, Apache-2.0), with the same algorithm and constants: on the real run
      190115_9131_004HL_007L9_M06_S_1 (PXD030304) the centroided peak lists are bit-identical to andes.
      andes in turn follows the container, index and self-synchronizing scan-block framing documented by
      Sigilweaver's OpenSXRaw project (Apache-2.0), extended with binary observations on TripleTOF SWATH data.
      andes (and OpenSXRaw) place a block at 48 + offset as <tt>[base tick][tokens][ff ff ff ff]</tt>; this port
      reads it at 44 + offset as <tt>[ff ff ff ff][base tick][tokens][0xFF padding]</tt>. Both decode the same
      tokens from a well-formed file (all 165068 non-empty blocks of 007L9 and all 2902 of a QSTAR Elite file); the
      corrected framing makes the end of a block exact, so an incomplete or misplaced block is detected.

      Errors are reported as Exception::ParseError. Where andes has the same check, the message contains the andes
      error text; the checks added by this port (below) have their own messages.

      Deliberate deviations from andes (all other behaviour follows andes):
      - Corrupt optional streams: andes reads every optional .wiff stream (TDCInfo, SWATHMethod, PeriodStream,
        ExperimentHeader, ExperimentHeaderEx, MassRangeEx) with a read that yields "absent" on any error, so a stream
        that exists but cannot be read (a broken sector or mini-sector chain of the container) silently falls back to
        the default (default TDC bin width, MS level by position, no scan window or collision energy). This port
        treats only a stream that does not exist as absent (CompoundFileReader::tryReadStream()); a stream that
        exists but cannot be read raises Exception::ParseError, because a silent fallback, e.g. to the default TDC
        bin width, could mis-calibrate every m/z of the run.
      - Further samples, methods or periods: the reader decodes only the first sample (<tt>Sample1</tt>,
        <tt>Method1</tt>, <tt>Period0</tt>), as andes does, but a .wiff file holding more of them
        (checkSingleAcquisition()) is refused instead of being converted silently incomplete.
      - Scan layout (checkScanLayout()): the blocks must tile the .wiff.scan file: a scan index whose blocks overlap,
        leave a gap (e.g. a missing Idx record), run past the end of the file or leave data after the last block (or,
        if every Idx record is empty, after the header) is refused (andes reads a block cut short by the end of the
        file up to there and ignores unindexed data).
      - Scan blocks smaller than MIN_SCAN_BLOCK_BYTES (block marker plus base tick) are refused by checkScanLayout()
        (andes decodes them as empty spectra), as are blocks whose size is not a multiple of
        SCAN_BLOCK_ALIGNMENT_BYTES and a .wiff.scan file shorter than its header; a block that does not start with
        its <tt>ff ff ff ff</tt> marker is refused by SciexWiffFile.
      - Scan index guard (loadMetadata()): the Idx records carry no experiment or cycle number, so scan k belongs to
        experiment k modulo the number of experiments, and a missing record would shift every later scan to the
        wrong SWATH window. A TOFCalibrationData table whose record count (u32 at 0x34) differs from its records or
        from the number of Idx records, and a retention-time pattern that does not repeat with the cycle
        (checkCyclePattern()), are refused. Not in andes. A missing empty (size 0) record of a run without per-scan
        calibration records (record count 0) is only seen through the timing and can go undetected, e.g. with fewer
        than 5 experiments or after the last MS1 scan (see checkCyclePattern()).
      - Acquisition type (loadMetadata()): a run without SWATH isolation windows (e.g. a TOF MS1-only run, which
        andes reads as MS1 spectra), whose first experiment is an MS2 experiment, with an MS1 experiment after the
        first, or whose number of MS2 experiments differs from the number of windows is refused, so the reader only
        returns the SWATH layout it documents (an MS1 experiment followed by one MS2 experiment per window).
      - Non-TripleTOF runs (loadMetadata()): an experiment whose ExperimentHeader scan type
        (parseExperimentScanType()) is not TOF MS (8, MS1) or TOF product ion (9, MS2), or whose ExperimentHeader does
        not have the expected layout, is refused; andes takes the MS level from the u32 at 0xB0 (1 or 2), which is the
        number of mass ranges of the experiment, not its scan type, and otherwise by position. Only a missing
        ExperimentHeader falls back by position. A TOFCalibrationData default calibration that is not
        isPlausibleTofCalibration() (the 1.7e+307 placeholder of the 4000 QTRAP) is refused like a missing one
        (andes accepts any finite a > 0 and reads such a QTRAP MRM run as empty MS1 spectra), and a per-scan record
        that is not plausible falls back to the default calibration (andes uses any finite record with a > 0; all
        records of PXD030304 007L9 are plausible, so its output is unchanged).
      - Incomplete or corrupt scan blocks: a block that ends inside the value of a wide intensity or gap token
        (decodeScanBlock() returns ScanBlockEnd::TRUNCATED_TOKEN) or whose ticks pass the @c uint32 range
        (ScanBlockEnd::TICK_LIMIT) raises Exception::ParseError in SciexWiffFile, where andes emits the samples
        decoded before it as the spectrum. On PXD030304 run 190115_9131_004HL_007L9_M06_S_1 every one of the 165068
        non-empty blocks decodes up to its 1 to 4 bytes of padding.
      - A SWATHMethod stream too short for its 40-byte header raises Exception::ParseError, where andes gives no
        isolation windows (parseSwathWindows()).
      - The scan window is read from ExperimentHeaderEx at bytes 0x42 / 0x4A, not at 0x3A / 0x42 as in andes
        (parseExperimentScanWindow()), so the scan window metadata differ from andes output.
      - Implementation only, same results: the scan decoder and centroider reuse caller-provided buffers, and the
        centroider counts the samples of a peak with a per-grid-slot index table instead of the scans of the whole
        cluster in andes (which are quadratic in the number of peaks of a cluster).

      @ingroup FileIO
    */
    class OPENMS_DLLAPI SciexWiffDecoder
    {
    public:
      /// Size in bytes of the .wiff.scan file header; block offsets in Idx count from its end
      static constexpr std::uint64_t SCAN_FILE_HEADER_BYTES = 44;
      /// Size in bytes of the <tt>ff ff ff ff</tt> marker at the start of every non-empty scan block
      static constexpr std::uint64_t SCAN_BLOCK_MARKER_BYTES = 4;
      /// Largest number of 0xFF padding bytes after the last token of a scan block (the block size is a multiple of 4)
      static constexpr std::size_t MAX_SCAN_BLOCK_PADDING_BYTES = 4;
      /// Size in bytes of the header preceding the records of the Idx stream
      static constexpr std::size_t IDX_HEADER_BYTES = 32;
      /// Size in bytes of one Idx record (block offset, block size, RT, TIC)
      static constexpr std::size_t IDX_RECORD_BYTES = 54;
      /// Size in bytes of the TOFCalibrationData header (default a, b at bytes 32..48)
      static constexpr std::size_t TOF_HEADER_BYTES = 56;
      /// Byte position of the u32 number of per-scan records in the TOFCalibrationData header
      static constexpr std::size_t TOF_RECORD_COUNT_POS = 0x34;
      /// Size in bytes of one per-scan record of TOFCalibrationData (a, b as double, 4 bytes not read)
      static constexpr std::size_t TOF_RECORD_BYTES = 20;
      /// TDC bin width (ns) used when the TDCInfo stream is missing: 25 ps, the TripleTOF 6600 bin
      static constexpr double DEFAULT_TDC_BIN_NS = 0.025;
      /// Exclusive upper bound (ns) of a plausible TDC bin width
      static constexpr double MAX_TDC_BIN_NS = 10.0;
      /// Raw TOF ticks per decoder time step
      static constexpr std::uint32_t TICKS_PER_STEP = 4;
      /// Largest tick distance between consecutive samples of one cluster (5 steps)
      static constexpr std::uint32_t CLUSTER_GAP_TICKS = 20;
      /// Fewest samples a cluster or a split peak needs to give a centroid. Isolated single samples (mostly single ion
      /// hits) are dropped: about 42 % of the MS2 and 5 % of the MS1 counts on PXD030304 007L9 (as in andes)
      static constexpr std::size_t MIN_CLUSTER_POINTS = 2;
      /// Fraction of the smoothed apex above which samples enter the centroid m/z
      static constexpr double APEX_CENTROID_FRACTION = 0.3;
      /// Largest valley (fraction of the smaller apex) at which two apexes are split into separate peaks
      static constexpr double MAX_VALLEY_RATIO = 0.55;
      /// Largest span (in time steps) of the samples centroided on one smoothing grid
      static constexpr std::size_t MAX_CLUSTER_STEPS = 16384;
      /// Smallest size in bytes of a non-empty scan block: its 4-byte marker plus its 4-byte base tick
      static constexpr std::uint64_t MIN_SCAN_BLOCK_BYTES = 8;
      /// The size of every non-empty scan block is a multiple of this: the blocks are padded to whole 4-byte words
      static constexpr std::uint64_t SCAN_BLOCK_ALIGNMENT_BYTES = 4;
      /// Scan type (ExperimentHeader) of a TOF MS experiment: the MS1 experiment of a SWATH cycle
      static constexpr std::uint32_t SCAN_TYPE_TOF_MS = 8;
      /// Scan type (ExperimentHeader) of a TOF product ion experiment: an MS2 (SWATH window) experiment
      static constexpr std::uint32_t SCAN_TYPE_TOF_PRODUCT_ION = 9;
      /// Smallest retention-time difference (ms) that checkCyclePattern() treats as a different scan timing
      static constexpr double MIN_CYCLE_STEP_DIFF_MS = 3.0;
      /// Smallest relative retention-time difference that checkCyclePattern() treats as a different scan timing
      static constexpr double MIN_CYCLE_STEP_DIFF_FRACTION = 0.1;
      /// Largest |b| (ns) of a plausible TOF calibration (isPlausibleTofCalibration()); real runs have about -15 ns
      static constexpr double MAX_TOF_OFFSET_NS = 1000.0;
      /// Flight time (ns) at which isPlausibleTofCalibration() evaluates a calibration: 100 us, beyond the flight times of
      /// TripleTOF and QSTAR spectra (m/z 2000 at about 64 us on the TripleTOF 6600)
      static constexpr double REFERENCE_FLIGHT_TIME_NS = 100000.0;
      /// Exclusive lower bound of the m/z a plausible calibration gives at REFERENCE_FLIGHT_TIME_NS
      static constexpr double MIN_PLAUSIBLE_MZ = 1.0;
      /// Exclusive upper bound of the m/z a plausible calibration gives at REFERENCE_FLIGHT_TIME_NS
      static constexpr double MAX_PLAUSIBLE_MZ = 100000.0;

      /// How decodeScanBlock() stopped
      enum class ScanBlockEnd
      {
        PADDING,         ///< at the 1 to MAX_SCAN_BLOCK_PADDING_BYTES 0xFF padding bytes that end the block (complete)
        END_OF_BLOCK,    ///< at the end of the block, after a complete token (complete, without padding)
        TICK_LIMIT,      ///< at a token whose tick would leave the uint32 range (as andes; earlier samples are kept): corrupt
        TRUNCATED_TOKEN  ///< the block ends inside the value of a wide token (or before its base tick): incomplete
      };

      /// Quadratic TOF calibration: m/z = (a * (x * dt_bin - b))^2
      struct OPENMS_DLLAPI TofCalibration
      {
        double a = 0.0;      ///< calibration slope
        double b = 0.0;      ///< calibration offset (ns)
        double dt_bin = 0.0; ///< TDC bin width (ns)

        // defined inline (as spanSteps()): called for every centroid, an out-of-line call into the shared library
        // cannot be inlined and measurably slows down centroidTofPoints()

        /// m/z of raw tick position @p x (0 if the root is not finite and positive)
        double mz(double x) const
        {
          const double root = a * (x * dt_bin - b);
          if (std::isfinite(root) && root > 0.0) return root * root;
          return 0.0;
        }

        /// Approximate m/z width of one time step (4 ticks) at @p mz (0 for a non-positive or non-finite m/z)
        double dmPerStep(double mz) const
        {
          if (mz > 0.0 && std::isfinite(mz)) return 2.0 * a * std::sqrt(mz) * 4.0 * dt_bin;
          return 0.0;
        }
      };

      /// One record of the Idx stream
      struct IdxRecord
      {
        std::uint64_t scan_offset = 0; ///< block offset in .wiff.scan, relative to the end of its 44-byte header
        std::uint64_t scan_size = 0;   ///< block size in bytes
        double rt_ms = 0.0;            ///< retention time in milliseconds
        double tic = 0.0;              ///< total ion current
      };

      /// Acquisition metadata of one experiment of the method (one scan per experiment and cycle)
      struct ExperimentMeta
      {
        int ms_level = 1;                                      ///< 1 or 2
        std::optional<double> isolation_target_mz;             ///< MS2: centre of the SWATH window
        std::optional<double> isolation_lower_offset;          ///< MS2: half the window width
        std::optional<double> isolation_upper_offset;          ///< MS2: half the window width
        std::optional<std::pair<double, double>> scan_window;  ///< scan range from ExperimentHeaderEx
        std::optional<double> collision_energy;                ///< collision energy (eV) from MassRangeEx
      };

      /// The experiment of a scan (see Metadata::scanExperiment())
      struct ScanExperiment
      {
        std::size_t cycle = 1;      ///< 1-based cycle
        std::size_t experiment = 1; ///< 1-based experiment
        ExperimentMeta meta;        ///< experiment metadata
      };

      /// Everything read from the .wiff file that is needed to decode the .wiff.scan file
      struct OPENMS_DLLAPI Metadata
      {
        std::vector<IdxRecord> idx;                        ///< scan index, one record per scan
        TofCalibration default_cal;                        ///< default calibration (TOFCalibrationData header)
        std::vector<std::pair<double, double>> scan_cals;  ///< per-scan (a, b)
        std::vector<ExperimentMeta> experiments;           ///< one per experiment of the method (at least one)
        bool tdc_bin_defaulted = false;                    ///< no TDCInfo stream: dt_bin is DEFAULT_TDC_BIN_NS

        /// Calibration of 0-based scan @p scan_idx: its own record if isPlausibleTofCalibration() (andes: if a is finite
        /// and positive and b finite), the default otherwise
        TofCalibration calForScan(std::size_t scan_idx) const;
        /// 1-based cycle and experiment and the experiment metadata of 0-based scan @p scan_idx
        ScanExperiment scanExperiment(std::size_t scan_idx) const;
      };

      /// One decoded non-zero TOF bin sample
      struct RawTofPoint
      {
        std::uint32_t tick = 0;  ///< raw tick position
        std::uint32_t count = 0; ///< raw count

        bool operator==(const RawTofPoint& rhs) const = default;
      };

      /// A centroid: m/z and (trapezoid area) intensity
      using Centroid = std::pair<double, float>;

      /// Working buffers of centroidTofPoints(); reusing one object across scans avoids allocations per cluster and scan
      struct CentroidScratch
      {
        std::vector<double> ys;                                             ///< raw counts on the step grid
        std::vector<double> smoothed;                                       ///< smoothed grid
        std::vector<std::tuple<std::size_t, std::size_t, std::size_t>> spans; ///< peak spans (left, apex, right)
        std::vector<std::pair<std::uint32_t, double>> span_pts;             ///< (tick, count) of the samples of one peak
        std::vector<std::size_t> first_pt;                                  ///< index of the first sample at or after each grid slot
      };

      /// @name .wiff stream parsers
      //@{
      /**
        @brief Parses the Idx stream into scan records (trailing partial records are ignored).
        @exception Exception::ParseError if the stream is shorter than its 32-byte header
      */
      static std::vector<IdxRecord> parseIdx(std::span<const std::uint8_t> data);

      /**
        @brief Checks that the Idx records describe the .wiff.scan layout of @p scan_file_len bytes.

        The blocks of the non-empty records must tile the file: the first starts right after the
        @p scan_file_header_bytes header (block offset 0), each further one where the previous non-empty block ends,
        and the last one ends at the end of the file (if every record is empty, the file is just the header). Records
        of size 0 hold no block and are not checked. andes only requires each block to start inside the file (and
        reads a block cut short by the end of the file up to there); not in andes:
        - a block overlapping the previous one (e.g. a corrupt scan_size covering most of the file),
        - a gap before a block (e.g. a missing Idx record, which would shift every later scan to the wrong
          experiment),
        - a block running past the end of the file, data after the last block (e.g. the blocks of further samples of
          a concatenated run, which would be dropped silently),
        - a non-empty record smaller than MIN_SCAN_BLOCK_BYTES (no room for the block marker and the base tick),
        - a non-empty record whose size is not a multiple of SCAN_BLOCK_ALIGNMENT_BYTES (the blocks are padded to
          whole 4-byte words),
        - a file shorter than @p scan_file_header_bytes, also if every record is empty.

        @exception Exception::ParseError naming the 1-based scan, or the number of unindexed trailing bytes, otherwise
      */
      static void checkScanLayout(const std::vector<IdxRecord>& idx, std::uint64_t scan_file_header_bytes, std::uint64_t scan_file_len);

      /**
        @brief Parses the TDC bin width (ns) at byte 0x20 of the TDCInfo stream.
        @exception Exception::ParseError if the stream is too short or the value is not in (0, MAX_TDC_BIN_NS)
      */
      static double parseTdcBinNs(std::span<const std::uint8_t> data);

      /**
        @brief Parses TOFCalibrationData into the default calibration (with @p dt_bin) and the per-scan (a, b).
        @return std::nullopt if the stream is shorter than 48 bytes or the default a, b are invalid
      */
      static std::optional<std::pair<TofCalibration, std::vector<std::pair<double, double>>>> parseTofCalibration(std::span<const std::uint8_t> data, double dt_bin);

      /**
        @brief Whether (@p a, @p b) is plausible as a TOF calibration <tt>m/z = (a * (t - b))^2</tt> (t in ns).

        Requires finite values, a > 0, |b| <= MAX_TOF_OFFSET_NS and an m/z within (MIN_PLAUSIBLE_MZ, MAX_PLAUSIBLE_MZ)
        at the flight time REFERENCE_FLIGHT_TIME_NS. Real calibrations give about m/z 4900 there (TripleTOF 6600:
        a = 7.0e-4, b = -14.8; QSTAR Elite: a = 3.6e-4, b = -3.2 give m/z 1300); the placeholder a = b = 1.7e+307 that
        quadrupole instruments (e.g. the 4000 QTRAP) write into TOFCalibrationData does not pass. Not in andes, which
        only requires finite values and a > 0.
      */
      static bool isPlausibleTofCalibration(double a, double b);

      /**
        @brief Parses the SWATH isolation windows (start, end) of the SWATHMethod stream.

        Called only for a SWATHMethod stream that exists (an absent stream gives no windows in loadMetadata()).
        Deliberate deviation from andes, which gives no windows for a stream shorter than its 40-byte header: such a
        stream is corrupt and raises Exception::ParseError, consistent with the handling of corrupt optional streams
        (see the class documentation).

        @exception Exception::ParseError if the stream is shorter than 40 bytes, for a window with a non-finite or
                   empty range, or fewer records than declared
      */
      static std::vector<std::pair<double, double>> parseSwathWindows(std::span<const std::uint8_t> data);

      /**
        @brief Scan type of an ExperimentHeader stream.

        The header holds the experiment name as a length-prefixed UTF-16 string (u16 byte length at 0x5A, the text
        from 0x5C), then the bytes <tt>ff ff</tt> and the scan type as u32. With the default name "New experiment"
        (28 bytes) the scan type is at 0x7A. Observed values (SCIEX/Analyst numbering): 8 TOF MS and 9 TOF product
        ion (TripleTOF 6600 SWATH, QSTAR Elite IDA), 4 MRM (4000 QTRAP, QTRAP 6500), 1 Q1 multiple ion (SIM, 4000
        QTRAP). The last u32 of the header (0xB0 with the default name) is the number of mass ranges of the experiment
        (1 for TOF MS1, 2 for the SWATH MS2 of PXD030304, 5 / 6 / 33 for QSTAR product ion, SIM and MRM experiments),
        which andes reads as the MS level.

        @return std::nullopt if the header does not have this layout (too short, or no <tt>ff ff</tt> after the name)
      */
      static std::optional<std::uint32_t> parseExperimentScanType(std::span<const std::uint8_t> header);

      /**
        @brief Scan window (lo, hi): the f64 pair at bytes 0x42 and 0x4A of an ExperimentHeaderEx stream.

        Returns std::nullopt for a stream shorter than 0x52 bytes or unless both values are finite, lo >= 1, hi > lo
        and hi <= 10000.

        Deliberate deviation from andes, which reads the pair at 0x3A / 0x42 and so reports a denormal lower limit
        (about 3.2e-313) and the true lower limit as the upper one. The offsets here were identified on the TripleTOF
        6600 run 190115_9131_004HL_007L9_M06_S_1 of PXD030304: 350 / 1250 for its MS1 experiment and 100 / 2000 for
        all 100 MS2 experiments, matching the m/z range of the acquired spectra.
      */
      static std::optional<std::pair<double, double>> parseExperimentScanWindow(std::span<const std::uint8_t> header_ex);

      /// Collision energy: the float after the first length-prefixed UTF-16 key "CE" of a MassRangeEx stream, if in (0, 500)
      static std::optional<double> parseMassRangeCollisionEnergy(std::span<const std::uint8_t> mass_range);

      /// Number of experiments per cycle: PeriodStream value at 0x4A if in 1..4096, else the number of consecutive ExperimentN/ExperimentHeader streams
      static std::size_t countPeriodExperiments(const CompoundFileReader& cfb);

      /**
        @brief Checks that the .wiff container holds a single acquisition that loadMetadata() reads completely.

        @p stream_paths are the stream paths of the container (CompoundFileReader::listStreams()). Path components
        are compared case-insensitively. A storage <tt>/SampleSubtree/Sample</tt><i>N</i> (@e N decimal digits; e.g.
        @c SampleTable, @c SampleIdxTable or @c DabsInfo are not samples) other than @c Sample1, a storage
        <tt>/MethodSubtree/Method</tt><i>N</i> other than @c Method1, or a storage
        <tt>/MethodSubtree/Method1/DeviceMethod0/Period</tt><i>N</i> other than @c Period0 makes the file a
        multi-sample, multi-method or multi-period acquisition, of which this reader would silently convert only
        the first sample / period. Further device methods (<tt>DeviceMethod1</tt>, ... of the LC and ADC devices)
        are normal and accepted.

        @exception Exception::ParseError listing the samples, methods or periods found, with how to convert such a file
      */
      static void checkSingleAcquisition(const std::vector<std::string>& stream_paths);

      /**
        @brief Checks that the retention times of the scan index repeat with the cycle of @p n_exp experiments.

        The Idx records hold no experiment or cycle number: scan k is assigned to experiment k modulo @p n_exp. A
        missing record (e.g. of an empty scan, which checkScanLayout() cannot see) would shift every later scan to
        the wrong experiment, i.e. SWATH window and MS level. The retention-time step after a scan depends on its
        experiment (on PXD030304 007L9: 57 ms after the MS1 scan, 31 to 32 ms between MS2 scans, 179 ms from the last
        MS2 scan to the next MS1 scan), which gives the cycle a timing signature. With the median step m[p] of each
        experiment slot p and the median M2 of the MS2 slots 1 to n_exp - 2, a step differs if it is more than
        max(MIN_CYCLE_STEP_DIFF_MS, MIN_CYCLE_STEP_DIFF_FRACTION * reference) away from the reference. Refused are:
        - a slot median that differs from M2 while that of slot 0 (the MS1 scan) does not: the MS1 slot is not where
          the method puts it (e.g. the first record is missing),
        - an MS1 scan (slot 0) whose steps before (slot n_exp - 1) and after (slot 0) both differ from the medians of
          their slots: a record missing in the run shifts both at every later MS1 scan, while an acquisition pause
          lengthens a single step.
        Skipped for fewer than 3 experiments, fewer than two cycles of steps, or a cycle without timing signature (no
        slot median differs from M2). Not in andes.

        Limits: the records carry no cycle position, so a missing record is only seen through the timing. On the
        real Idx of PXD030304 007L9 (101 experiments), 477 of 480 simulated single-record deletions, including that
        of the first record, were refused; the 3 missed ones lie after the last MS1 scan of the run, where no later
        MS1 scan shows the shift. On simulated runs, deletions were refused with 5 or more experiments, but with 3 or 4
        experiments (two or three SWATH windows) a shifted cycle can look like an intact one: with the 007L9 steps
        (57, 31 and 179 ms after the MS1 scan, between MS2 scans and back to MS1) a missing first record was not
        detected, and with the steps 110, 80 and 100 ms no deletion was. Telling these apart would need an assumption
        about which step is the longest, which one run does not support. As the TOFCalibrationData record count (loadMetadata()) and checkScanLayout()
        catch any missing record of a run with per-scan calibration records and any missing non-empty record, only a
        missing empty (size 0) record of a run without per-scan calibration records can go undetected this way.

        @exception Exception::ParseError naming the first scan whose step does not fit
      */
      static void checkCyclePattern(const std::vector<IdxRecord>& idx, std::size_t n_exp);

      /**
        @brief Reads all .wiff streams needed to decode the .wiff.scan file.

        @exception Exception::ParseError if the file holds more than one sample, method or period
                   (checkSingleAcquisition(); such files are refused rather than truncated), Idx or TOFCalibrationData
                   is missing or invalid, TDCInfo or SWATHMethod is invalid, an MS2 experiment has no SWATH window
                   (non-SWATH / DDA acquisitions are not supported), the method has no SWATH isolation window at all
                   (e.g. an MS1-only run; not checked by andes) or its first experiment is an MS2 experiment (not
                   checked by andes). Also not checked by andes: the default calibration of TOFCalibrationData is not
                   isPlausibleTofCalibration() (e.g. the placeholder of a QTRAP), an existing ExperimentHeader has a scan
                   type other than TOF MS (8) or TOF product ion (9) or an unexpected layout (parseExperimentScanType();
                   e.g. QTRAP MRM or SIM), an experiment after the first is an MS1 experiment, the TOFCalibrationData
                   record count disagrees with its records or the scan index, or the scan index fails
                   checkCyclePattern().
                   Unlike andes, a corrupt optional stream (one that exists but whose container chain cannot be
                   read) raises this exception instead of being treated as absent (see the class documentation).
      */
      static Metadata loadMetadata(const CompoundFileReader& cfb);
      //@}

      /// @name .wiff.scan decoding and centroiding
      //@{
      /// Decodes one .wiff.scan block (after its <tt>ff ff ff ff</tt> marker, i.e. starting with its base tick) into
      /// non-zero samples with strictly increasing ticks. As andes, returns the samples decoded before decoding
      /// stopped, whatever the reason (see the overload below).
      static std::vector<RawTofPoint> decodeScanBlock(std::span<const std::uint8_t> block);

      /**
        @brief As decodeScanBlock(std::span<const std::uint8_t>), but into @p points (cleared first), whose capacity is
        reused when the same vector is passed for every block of a run.

        Decodes the tokens up to the end of @p block. Where 1 to MAX_SCAN_BLOCK_PADDING_BYTES bytes remain that are all
        0xFF (which as a token would be a truncated 8-byte gap), they are the padding that ends the block. Unlike
        andes, an <tt>ff ff ff ff</tt> inside the block is not an end marker: it decodes as a gap token.

        @return How decoding stopped. ScanBlockEnd::PADDING and ScanBlockEnd::END_OF_BLOCK mean the block was decoded
                completely; ScanBlockEnd::TRUNCATED_TOKEN (incomplete block) and ScanBlockEnd::TICK_LIMIT (corrupt
                block) keep the partial samples as andes, and SciexWiffFile refuses such a scan.
      */
      static ScanBlockEnd decodeScanBlock(std::span<const std::uint8_t> block, std::vector<RawTofPoint>& points);

      /// Converts the decoded samples of one block into calibrated centroids (m/z ascending)
      static std::vector<Centroid> centroidTofPoints(const std::vector<RawTofPoint>& points, const TofCalibration& cal);

      /// As centroidTofPoints(const std::vector<RawTofPoint>&, const TofCalibration&), but into @p out (cleared first),
      /// using the working buffers of @p scratch; pass the same @p out and @p scratch for every scan to avoid allocations
      static void centroidTofPoints(const std::vector<RawTofPoint>& points, const TofCalibration& cal, std::vector<Centroid>& out,
                                    CentroidScratch& scratch);

      /// Number of grid steps from tick @p x0 through tick @p x1 (both included); inline, as it is called per sample
      static std::size_t spanSteps(std::uint32_t x0, std::uint32_t x1)
      {
        return static_cast<std::size_t>((x1 >= x0 ? x1 - x0 : 0) / TICKS_PER_STEP) + 1;
      }
      //@}
    };
  } // namespace Internal
} // namespace OpenMS

#endif // WITH_SCIEX_WIFF
