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
      - the paired .wiff.scan file: a 48-byte header followed by one block per scan, located by the
        Idx records (offsets count from the end of the header).

      Every non-empty block starts with a little-endian @c uint32 base tick @c init, followed by an opcode
      byte stream that ends at <tt>ff ff ff ff</tt>:
      - <tt>0x00..0x7f</tt>: intensity token (<tt><= 0x7b</tt>: literal value; <tt>0x7c</tt>, <tt>0x7d</tt>,
        <tt>0x7e</tt>, <tt>0x7f</tt> precede a 1-, 2-, 4- or 8-byte little-endian value). It gives the sample
        <tt>(init + 4 * t, value)</tt> if the value is non-zero and advances the time step @c t by one.
      - <tt>0x80..0xff</tt>: time-bin gap token (<tt><= 0xfb</tt>: <tt>b & 0x7f</tt>; <tt>0xfc..0xff</tt>
        precede a value of the same widths) adding to @c t.

      Decoding stops at the end marker, at a truncated wide value, and where a tick would pass the @c uint32
      range. Ticks convert to m/z with the quadratic calibration <tt>m/z = (a * (tick * dt_bin - b))^2</tt>.

      The decoded profile is centroided by centroidTofPoints(): samples less than 5 steps apart form a cluster,
      a [0.25, 0.5, 0.25]-smoothed grid is split into peaks at local maxima (merging two peaks whose valley is above
      55 % of the smaller apex, or that have fewer than 2 samples), the peak m/z is the intensity-weighted mean
      tick of the samples whose smoothed value is at least 30 % of the apex, and the peak intensity is the
      trapezoid area of the raw samples (in steps) times the m/z width of one step. These intensities are profile
      areas and differ from the centroid intensities written by the SCIEX converters (Pearson r of the log
      intensities about 0.91 on PXD030304).

      This is a C++ port of the native SCIEX reader of andes (https://github.com/bigbio/andes, PR 627,
      crates/input/src/sciex/{wiff,scan}.rs, Apache-2.0), with the same algorithm and constants: on the real run
      190115_9131_004HL_007L9_M06_S_1 (PXD030304) the centroided peak lists are bit-identical to andes.
      andes in turn follows the container, index and self-synchronizing scan-block framing documented by
      Sigilweaver's OpenSXRaw project (Apache-2.0), extended with binary observations on TripleTOF SWATH data.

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
      - Scan layout (checkScanLayout()): a .wiff.scan file with data after its last indexed block (or, if every
        Idx record is empty, after its header), a scan index whose blocks overlap, or a last block cut short by
        more than its 4-byte end marker is refused (andes reads any cut-short last block up to the end of the file).
      - Scan blocks smaller than MIN_SCAN_BLOCK_BYTES (base tick plus end marker) are refused by checkScanLayout()
        (andes decodes them as empty spectra).
      - Acquisition type (loadMetadata()): a run without SWATH isolation windows (e.g. a TOF MS1-only run, which
        andes reads as MS1 spectra), whose first experiment is an MS2 experiment, with an MS1 experiment after the
        first, or whose number of MS2 experiments differs from the number of windows is refused, so the reader only
        returns the SWATH layout it documents (an MS1 experiment followed by one MS2 experiment per window).
      - Non-TripleTOF runs (loadMetadata()): an ExperimentHeader with a scan type at 0xB0 other than 1 (MS1) or 2
        (SWATH MS2), or too short to hold one, is refused (andes assigns the MS level by position); only a missing
        ExperimentHeader falls back by position. A TOFCalibrationData default calibration that is not
        isPlausibleTofCalibration() (the 1.7e+307 placeholder of the 4000 QTRAP) is refused like a missing one
        (andes accepts any finite a > 0 and reads such a QTRAP MRM run as empty MS1 spectra), and a per-scan record
        that is not plausible falls back to the default calibration (andes uses any finite record with a > 0; all
        records of PXD030304 007L9 are plausible, so its output is unchanged).
      - Incomplete scan blocks: a block that ends inside the value of a wide intensity or gap token
        (decodeScanBlock() returns ScanBlockEnd::TRUNCATED_TOKEN) raises Exception::ParseError in SciexWiffFile,
        where andes emits the samples decoded before it as the spectrum. A block that ends in up to three 0xFF
        bytes is a block whose end marker was cut short and is complete. On PXD030304 run
        190115_9131_004HL_007L9_M06_S_1 every one of the 165068 non-empty blocks ends at its end marker.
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
      static constexpr std::uint64_t SCAN_FILE_HEADER_BYTES = 48;
      /// Size in bytes of the header preceding the records of the Idx stream
      static constexpr std::size_t IDX_HEADER_BYTES = 32;
      /// Size in bytes of one Idx record (block offset, block size, RT, TIC)
      static constexpr std::size_t IDX_RECORD_BYTES = 54;
      /// Size in bytes of the TOFCalibrationData header (default a, b at bytes 32..48)
      static constexpr std::size_t TOF_HEADER_BYTES = 56;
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
      /// Fewest samples a cluster or a split peak needs to give a centroid
      static constexpr std::size_t MIN_CLUSTER_POINTS = 2;
      /// Fraction of the smoothed apex above which samples enter the centroid m/z
      static constexpr double APEX_CENTROID_FRACTION = 0.3;
      /// Largest valley (fraction of the smaller apex) at which two apexes are split into separate peaks
      static constexpr double MAX_VALLEY_RATIO = 0.55;
      /// Largest span (in time steps) of the samples centroided on one smoothing grid
      static constexpr std::size_t MAX_CLUSTER_STEPS = 16384;
      /// Smallest size in bytes of a non-empty scan block: its 4-byte base tick plus its 4-byte end marker
      static constexpr std::uint64_t MIN_SCAN_BLOCK_BYTES = 8;
      /// Largest number of .wiff.scan bytes after the last indexed block that checkScanLayout() tolerates: fewer than
      /// the MIN_SCAN_BLOCK_BYTES of the smallest scan block, so they cannot hold a scan
      static constexpr std::uint64_t MAX_UNINDEXED_TRAILING_BYTES = MIN_SCAN_BLOCK_BYTES - 1;
      /// Largest number of bytes by which checkScanLayout() lets the last indexed block run past the end of the
      /// .wiff.scan file: the 4-byte end marker (or padding) that real files cut short
      static constexpr std::uint64_t MAX_LAST_BLOCK_SHORTFALL_BYTES = 4;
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
        END_MARKER,      ///< at the 0xFFFFFFFF end marker, or at up to three trailing 0xFF bytes (a cut-short end marker)
        END_OF_BLOCK,    ///< at the end of the block, after a complete token (block without end marker)
        TICK_LIMIT,      ///< at a token whose tick would leave the uint32 range (as andes; earlier samples are kept)
        TRUNCATED_TOKEN  ///< the block ends inside the value of a wide token: the block is incomplete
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
        std::uint64_t scan_offset = 0; ///< block offset in .wiff.scan, relative to the end of its 48-byte header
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
        bool has_tof_data = false;                         ///< TOFCalibrationData present and valid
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
        @brief Checks that the Idx records describe a plausible .wiff.scan layout of @p scan_file_len bytes.

        Blocks of non-empty records must start at non-decreasing offsets inside the file, must not overlap (each
        starts at or after the end of the previous non-empty block; not checked by andes), and every block but the
        last must end within it. The last block may run past the end of the file by at most
        MAX_LAST_BLOCK_SHORTFALL_BYTES bytes (real files cut its trailing end marker short; the block reader clamps
        that read). andes accepts any shortfall of the last block; a larger one would drop profile data silently.
        Records of size 0 hold no block and are not checked; unlike andes, a non-empty record smaller than
        MIN_SCAN_BLOCK_BYTES (no room for the base tick and the end marker) is refused, so a last block cut short by its
        end marker still holds its base tick.

        Unlike andes, the file must also end within MAX_UNINDEXED_TRAILING_BYTES bytes after the end of the last
        non-empty block (after the end of the @p scan_file_header_bytes header if every record is empty): more data
        after it is not referenced by the scan index (e.g. the blocks of further samples of a concatenated run) and
        would be dropped silently.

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

      /// MS level (1 or 2) at byte 0xB0 of an ExperimentHeader stream; std::nullopt for other values or a short stream
      static std::optional<int> parseExperimentMsLevel(std::span<const std::uint8_t> header);

      /// Scan type (u32 at byte 0xB0) of an ExperimentHeader stream; std::nullopt for a stream shorter than 0xB4 bytes.
      /// TripleTOF SWATH runs have 1 (MS1) and 2 (SWATH MS2); other instruments write e.g. 5 (QSTAR product ion,
      /// 4000 QTRAP SIM), 6 (4000 QTRAP MRM) or 33 (QTRAP 6500).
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
        @brief Reads all .wiff streams needed to decode the .wiff.scan file.

        @exception Exception::ParseError if the file holds more than one sample, method or period
                   (checkSingleAcquisition(); such files are refused rather than truncated), Idx or TOFCalibrationData
                   is missing or invalid, TDCInfo or SWATHMethod is invalid, an MS2 experiment has no SWATH window
                   (non-SWATH / DDA acquisitions are not supported), the method has no SWATH isolation window at all
                   (e.g. an MS1-only run; not checked by andes) or its first experiment is an MS2 experiment (not
                   checked by andes). Also not checked by andes: the default calibration of TOFCalibrationData is not
                   isPlausibleTofCalibration() (e.g. the placeholder of a QTRAP), an existing ExperimentHeader has a scan
                   type other than 1 or 2 (parseExperimentScanType(); e.g. QTRAP MRM or SIM, QSTAR product ion scans),
                   an experiment after the first is an MS1 experiment, or the number of MS2 experiments differs from
                   the number of SWATH windows.
                   Unlike andes, a corrupt optional stream (one that exists but whose container chain cannot be
                   read) raises this exception instead of being treated as absent (see the class documentation).
      */
      static Metadata loadMetadata(const CompoundFileReader& cfb);
      //@}

      /// @name .wiff.scan decoding and centroiding
      //@{
      /// Decodes one .wiff.scan block (starting with its base tick) into non-zero samples with strictly increasing ticks.
      /// As andes, returns the samples decoded before decoding stopped, whatever the reason (see the overload below).
      static std::vector<RawTofPoint> decodeScanBlock(std::span<const std::uint8_t> block);

      /**
        @brief As decodeScanBlock(std::span<const std::uint8_t>), but into @p points (cleared first), whose capacity is
        reused when the same vector is passed for every block of a run.

        @return How decoding stopped. ScanBlockEnd::TRUNCATED_TOKEN means the block is incomplete (andes keeps its
                partial samples; SciexWiffFile refuses the scan). Trailing 0xFF bytes shorter than an end marker
                (a cut-short last block) count as ScanBlockEnd::END_MARKER.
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

      /// Formats @p value like Rust's f64 Display (shortest round-trip, fixed notation, no trailing ".0"), for messages
      static std::string formatDouble(double value);
    };
  } // namespace Internal
} // namespace OpenMS

#endif // WITH_SCIEX_WIFF
