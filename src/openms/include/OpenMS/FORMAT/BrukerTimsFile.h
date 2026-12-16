// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause

#pragma once

#include <OpenMS/config.h>

#ifdef WITH_OPENTIMS

#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/CONCEPT/ProgressLogger.h>
#include <OpenMS/INTERFACES/IMSDataConsumer.h>
#include <OpenMS/OPENSWATHALGO/DATAACCESS/SwathMap.h>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <string>

class TimsDataHandle;
class Tof2MzConverter;

namespace OpenMS
{
  class FullSwathFileConsumer;

  namespace Internal
  {
    class BrukerFrameSource;
  }

  /**
   * @brief Reader for Bruker TimsTOF .d directories via opentims.
   *
   * Supports DDA-PASEF, DIA-PASEF, and raw frame-level 4D access.
   * Ion mobility data is stored in VSSC (1/K0) units using IM_PEAK format
   * for MS1 and DIA MS2, and scalar drift times for DDA MS2.
   *
   * Synchro-PASEF (diagonal-PASEF), where the quadrupole moves along with the ion mobility scan,
   * is not supported: its isolation windows are one scan step wide, so the DIA loaders split its
   * MS2 frames into very many spectra of a few peaks each. They warn when most windows span fewer
   * than 10 scans. Export mode FRAME reads such runs frame by frame.
   *
   * Every method taking a path also accepts a zipped .d directory ('.d.zip'), which is
   * unpacked into a temporary directory for the duration of the call. The .d directory may be
   * nested in the archive: the shallowest one holding analysis.tdf is read, and __MACOSX
   * folders are skipped. readDIAMetadata() keeps its extraction until the next call on the same
   * object: if that call reads the same archive, it reads the kept files instead of unpacking
   * the archive again, so a consumer sized from the metadata receives the spectra of the same
   * files. Any call other than readDIAMetadata() removes the kept files, as does destroying the
   * object.
   *
   * MALDI imaging runs (GlobalMetadata MaldiApplicationType "Imaging") are read by
   * BrukerTimsImagingFile, which keeps the pixel position of every frame. This class reads them in
   * export mode FRAME only (as BrukerTimsImagingFile does); the other modes and the DIA streaming
   * functions throw Exception::InvalidFileType for them.
   *
   * The spectra of MALDI runs (TDF and TSF data) get the spot name of MaldiFrameInfo (SpotName) as the
   * MetaValue "maldi_spot_id", which the mzML and imzML writers write as the spotID attribute of the
   * spectrum (and the mzML reader reads back). A spectrum gets the spot of the frame its native ID names. A DDA MS2
   * spectrum can combine precursor evidence from several frames, so its native ID names the first frame of its
   * precursor. This first-frame interpretation is specific to DDA. The DIA streaming API does not attach MALDI spot
   * metadata. For frame-aggregated DIA spectra from load() or transform(), the output is associated with the frame
   * named by its native ID; no DIA MALDI data is known, so this mapping is unvalidated.
   *
   * In FRAME export mode, raw TOF indices and intensities are returned without
   * any signal processing. TOF-to-m/z and scan-to-IM conversions are applied,
   * but no smoothing or centroiding is performed.
   *
   * @section export_modes Export modes
   *
   * - **AUTO** (default): detects DDA vs DIA by querying for SWATH windows.
   *   DDA uses per-precursor MS2 spectra with scalar drift times; DIA uses
   *   per-frame MS2 spectra split by SWATH isolation window with per-peak IM.
   *   The precursor of a DDA MS2 spectrum has the CollisionEnergy of its
   *   PasefFrameMsMsInfo rows as the meta value "collision energy" (eV, with
   *   the sign stored in the file: negative in negative mode; none if the
   *   rows differ) and, if the PASEF frames record it (property
   *   MSMSAuto_FragmentationMode), the activation method (CID or ETD). PASEF
   *   runs that isolate a fixed list of targets (such as SIMSEF) have
   *   isolation windows without a precursor (PasefFrameMsMsInfo rows whose
   *   Precursor is NULL). Each such window becomes one MS2 spectrum (none if
   *   it has no peaks, as for a precursor), with the isolation m/z as
   *   precursor m/z (charge 0), the 1/K0 of the middle of its scans as drift
   *   time, and the native ID "frame=<F> scan=<S>".
   * - **SPECTRUM**: forces the DDA (per-precursor) path regardless of
   *   acquisition type.
   * - **FRAME**: returns raw 4D frames as IM_PEAK spectra (per-peak IM
   *   in FloatDataArray) for both MS1 and MS2, without precursor grouping or
   *   SWATH splitting. MS2 frame-level access may not be available for all
   *   acquisition types.
   *
   * @section tsf TSF data (timsTOF without ion mobility)
   *
   * load() and transform() also read TSF data (analysis.tsf, analysis.tsf_bin; see detectFormat()), which
   * timsTOF instruments write without TIMS separation: most MALDI imaging runs (read by BrukerTimsImagingFile),
   * MALDI spot runs and LC-MS runs with TIMS off. Every frame gives one spectrum, in every export mode: its line
   * spectrum, which the acquisition stored centroided, without ion mobility. The spectra of MS/MS frames (any
   * MsMsType but 0) are MS2 spectra with the precursor of FrameMsMsInfo (trigger m/z, isolation width, charge; the
   * collision energy as the meta value "collision energy" in eV, as for DDA-PASEF; CID). Spectra of MALDI runs get
   * their spot name as for TDF data (see above). The native IDs are "frame=<id>" (Bruker TSF nativeID format). m/z
   * comes from the same calibrations as for TDF data (see tims_calibration_strategy).
   *
   * The ion mobility options do not apply to TSF data: load() and transform() throw Exception::InvalidParameter if
   * any of them differs from its default (im_min/im_max, the centroiding, isotopic prefilter and frame aggregation
   * options, pressure_compensation, the RATIONAL strategy) and if calibrate or calibration_tolerance is set (the
   * recalibration from DDA-PASEF precursors). readDIAMetadata() and loadDIAStreaming() read DIA-PASEF data only and
   * throw Exception::ParseError for TSF data.
   */
  class OPENMS_DLLAPI BrukerTimsFile : public ProgressLogger
  {
  public:
    /// Processing and export configuration. An option for ion mobility or DDA-PASEF precursors has to be added to
    /// rejectIonMobilityOptions() (BrukerTimsFile.cpp) as well, which rejects such options for TSF data.
    struct Config
    {
      double calibration_tolerance = 0.0;  ///< m/z recalibration tolerance in Da (0 = default 0.1 Da)
      bool calibrate = false;              ///< Enable DDA OLS m/z recalibration (off by default; may fail on some datasets).
                                           ///< Only applies to the linear m/z model: skipped when m/z comes from the
                                           ///< MzCalibration table (see tims_calibration_strategy).

      bool load_ms1 = true;                ///< Load MS1 spectra. Disable (false) for MS2-only workflows
                                           ///< (peptide database search) where MS1 surveys are not needed —
                                           ///< cuts memory and time substantially. Affects all export modes.

      bool load_ms2 = true;                ///< Load MS2 spectra. Disable (false) for MS1-only workflows
                                           ///< (feature detection, quantification): the MS2 frames are then
                                           ///< not decoded and, for DDA, the precursor table is not read.
                                           ///< Affects all export modes.

      /// Threads that decode the DIA-PASEF MS2 frames of loadDIAStreaming() ahead, in parallel (each with its
      /// own decompression context). 0: up to 4, as the other parallel loaders; 1: serial. An explicit value is
      /// used as it is, beyond 4 and omp_get_max_threads() (at most 256, the frames of a batch). The spectra and
      /// their order do not depend on it. Called from within a parallel region, the frames are decoded serially;
      /// dia_ms2_parallel_for lets the threads of the caller do the work instead.
      int dia_ms2_decode_threads = 0;

      /// Threads that decode ahead, in parallel, the MS1 frames that become spectra as they are (not aggregated
      /// with neighbours, not centroided) in the spectrum export modes of load() and transform() and in
      /// loadDIAStreaming(). 0: up to 4; 1: serial; an explicit value is used as it is, beyond 4 and
      /// omp_get_max_threads(). The spectra and their order do not depend on it. Export mode FRAME decodes its MS1
      /// and MS2 frames together with up to 4 threads.
      int ms1_decode_threads = 0;

      /// Instead of a team of its own: loadDIAStreaming() calls it once per batch of up to 256 MS2 frames, and it
      /// has to call body(i, slot) exactly once for every i in [0, n), in parallel as the caller sees fit, and
      /// return only after every call of body has returned. slot has to be less than dia_ms2_parallel_for_slots
      /// (at least 1) and unique among the calls running at the same time (e.g. the caller's thread number). For
      /// a caller already in a parallel region whose threads should do the work rather than a nested team. body
      /// does not throw: an error in the data is reported once the loop has returned (that of the first frame, as
      /// without threads), as are the errors of the loop (Exception::InvalidParameter): a slot out of range or in
      /// use by another call, and an index called twice or left out. An exception of the function itself leaves
      /// loadDIAStreaming() as it is. Ignored with the converters of the Bruker SDK, which decode serially.
      std::function<void(long n, const std::function<void(long i, int slot)>& body)> dia_ms2_parallel_for;
      int dia_ms2_parallel_for_slots = 0; ///< number of slots of dia_ms2_parallel_for; 0 counts as 1

      /// Frame ID range filter (inclusive). Only frames with
      /// frame_id_min <= Id <= frame_id_max are read; all peak data for frames
      /// outside the range is skipped, so memory and I/O scale with the range,
      /// not the file size. TIMS frame IDs are 1-based and dense; set
      /// frame_id_min == frame_id_max to load a single frame. Defaults
      /// (0, UINT32_MAX) load the full file. Honored by load(), transform(),
      /// loadDIAStreaming(), and readDIAMetadata() in all export modes.
      ///
      /// Combine with rt_min_sec/rt_max_sec to constrain by retention time
      /// instead of (or in addition to) raw frame index — the RT range is
      /// resolved to a frame_id range via SQL at load time and intersected
      /// with frame_id_min/frame_id_max.
      ///
      /// Interplay with other knobs (all unchanged at default range):
      /// - Frame aggregation (ms1_n_neighbors, dia_ms2_n_neighbors) sees only
      ///   in-range frames, so the neighbor window clamps at the range
      ///   boundaries the same way it clamps at the file boundaries.
      ///   Aggregated frames near a boundary therefore use an asymmetric /
      ///   truncated neighborhood. Widen the range by n_neighbors on each
      ///   side if you need unbiased aggregation throughout.
      /// - Centroiding (ms1_centroid_algo, ms2_centroid_algo) is per-frame
      ///   and has no inter-frame coupling, so it is unaffected beyond
      ///   processing fewer frames.
      /// - DDA: a precursor whose source MS2 frames straddle the range
      ///   boundary is reconstructed from the in-range subset only — the
      ///   resulting MS2 spectrum is partial. A one-shot warning reports
      ///   how many precursors were affected.
      /// - DDA OLS m/z recalibration (calibrate=true) is fit only from
      ///   in-range precursors. If too few survive (<2), the fit is skipped
      ///   and the default calibration is used.
      uint32_t frame_id_min = 0;
      uint32_t frame_id_max = std::numeric_limits<uint32_t>::max();

      /// Retention time range filter (inclusive, in seconds). Resolved to a
      /// frame_id range at load time via SQL (frames whose Frames.Time falls
      /// within [rt_min_sec, rt_max_sec]) and intersected with
      /// frame_id_min/frame_id_max. TIMS frame IDs are monotonic in
      /// acquisition time, so an RT range maps to a contiguous frame_id
      /// sub-range. Defaults (0.0, +inf) impose no RT filter. All other
      /// interplay caveats listed on frame_id_min apply identically, unless
      /// rt_selects_spectra is set.
      double rt_min_sec = 0.0;
      double rt_max_sec = std::numeric_limits<double>::infinity();

      /// What the retention time range selects. false (default): frames, as
      /// described above. true: spectra. load() and transform() then return
      /// the spectra of a load without the range whose retention time lies in
      /// [rt_min_sec, rt_max_sec], in the same form. A DDA MS2 spectrum (whose
      /// retention time is the mean time of its frames) is built from all of
      /// its frames, and aggregation over retention time (ms1_n_neighbors,
      /// dia_ms2_n_neighbors) reads the neighboring frames outside the range
      /// that the spectra in it need. Nothing is reconstructed partially.
      /// frame_id_min/frame_id_max still select frames. With calibrate = true,
      /// the OLS fit uses the selected precursors only. readDIAMetadata() and
      /// loadDIAStreaming() select frames either way.
      bool rt_selects_spectra = false;

      /// Ion mobility range filter (inclusive, 1/K0 in V·s/cm²). load() and
      /// transform() return the spectra of a load without it, filtered: the
      /// peaks outside the range are removed from the spectra with an ion
      /// mobility per peak (MS1, DIA MS2, FRAME mode), and a DDA MS2 spectrum,
      /// which has a single ion mobility, is left out if that lies outside.
      /// DDA precursors isolated entirely outside the range are skipped before
      /// their frames are decoded; with calibrate = true, the OLS fit uses the
      /// precursors isolated at least partly inside it. Defaults (0.0, +inf)
      /// impose no filter; a NaN bound, like im_min > im_max, leaves no peaks.
      /// readDIAMetadata() and loadDIAStreaming() ignore it.
      double im_min = 0.0;
      double im_max = std::numeric_limits<double>::infinity();

      /// Centroiding algorithms for IM-PASEF frames.
      ///   - Off:       no IM-axis centroiding (raw detector peaks pass through).
      ///   - Greedy2D:  2D greedy clustering in (m/z, IM) using
      ///                ms1_centroid_mz_ppm + ms1_centroid_im_pct (the legacy path,
      ///                adapted from Sage; Lazear 2023 doi:10.1021/acs.jproteome.3c00486).
      ///   - HillBased: IM-axis hill detection (peaks linked across consecutive
      ///                IM scans within a frame, with valley splitting); modeled on
      ///                Biosaur2's hill detection but applied to the IM axis. Uses
      ///                ms1_centroid_mz_ppm as the m/z tolerance and
      ///                centroid_valley_factor / centroid_min_hill_length as the
      ///                hill-specific knobs.
      enum class CentroidAlgo { OFF, GREEDY2D, HILL_BASED };

      /// MS1 centroiding algorithm. Default Off. If left at Off but the legacy
      /// fields ms1_centroid_mz_ppm and ms1_centroid_im_pct are both > 0, the
      /// loader treats that as an implicit Greedy2D selection (back-compat).
      CentroidAlgo ms1_centroid_algo = CentroidAlgo::OFF;

      /// MS2 centroiding algorithm for both DIA-PASEF and DDA-PASEF.
      ///
      /// DIA-MS2: Off / Greedy2D / HillBased. Greedy2D maps to the legacy
      /// 2D Gaussian + local-maxima path (equivalent to dia_ms2_centroid=true)
      /// and requires RT-neighbor aggregation. HillBased operates across IM scans
      /// within each DIA-PASEF frame and can run with dia_ms2_n_neighbors == 0;
      /// positive neighbor counts additionally aggregate frames across RT first.
      /// Takes precedence over the legacy dia_ms2_centroid boolean.
      ///
      /// DDA-MS2: Off / HillBased. HillBased replaces the default TOF-domain
      /// processing pipeline (sort/group/smooth/local-max in TOF space) with
      /// IM-axis hill detection on per-precursor (m/z, intensity, IM) triples.
      /// Output schema is unchanged — DDA-MS2 still emits a single scalar
      /// drift_time per spectrum (no per-peak IM array). 'Greedy2D' on DDA-MS2
      /// falls through to the default TOF pipeline (DDA has no Greedy2D-style
      /// box clustering equivalent).
      CentroidAlgo ms2_centroid_algo = CentroidAlgo::OFF;

      float ms1_centroid_mz_ppm = 10.0f; ///< MS1 centroiding m/z tolerance in ppm (used by Greedy2D and HillBased). Default 10 ppm is tuned for HillBased TIMS-PASEF MS1: detector-centroided peaks drift up to ~10 ppm in m/z between IM scans of the same ion, so 5 ppm under-links real multi-scan hills (only ~4% of MS1 hills end up multi-scan at 5 ppm vs ~9% at 10 ppm on bundled DIA fixture). Greedy2D still requires ms1_centroid_im_pct > 0 in addition. Set to 0 to disable MS1 centroiding outright.
      float ms1_centroid_im_pct = 0.0f;  ///< Greedy2D-only: MS1 ion-mobility tolerance in percent (0 = disabled, suggested: 3.0). Ignored by HillBased.
      int   ms1_centroid_max_peaks = 100000; ///< Greedy2D-only: upper bound on centroided peaks per MS1 spectrum. Caps retention at the top-intensity peaks; low-intensity tail is dropped when the limit is hit (a warning is emitted at that point). Sized for aggregated MS1 where frame-stacked grids commonly exceed 200k peaks; per-frame MS1 rarely hits even 10k.

      float  ms2_centroid_mz_ppm        = 20.0f; ///< HillBased MS2 m/z tolerance in ppm. 20 ppm is the DIA-PASEF-tuned default. Set to 0 to refuse to run HillBased MS2 centroiding (the algo helper falls back to Off and warns).
      double centroid_valley_factor     = 1.3;  ///< HillBased: hill valley factor (hvf). Both (left_max/valley) and (right_max/valley) must exceed this to split a hill at a valley. Smaller = more aggressive splitting. Shared between MS1 and MS2.
      Size   ms1_centroid_min_hill_length = 1;  ///< HillBased MS1: minimum number of IM scans a hill must span. Default 1 keeps single-IM-scan ions (common on detector-centroided TIMS-PASEF MS1: ~75% of peaks have no same-m/z partner in the previous IM scan within 100 ppm).
      Size   ms2_centroid_min_hill_length = 2;  ///< HillBased MS2: minimum number of IM scans a hill must span. Default 2 is the DIA-PASEF-tuned value (rejects single-scan singletons; ~33% of unfiltered hill output survives, bringing volume close to the legacy Gaussian-smooth + local-maxima path). DDA-PASEF users should override to 1: precursors span a narrow IM range so most fragments are seen in only one IM scan, and min=2 drops ~93% of peaks there.
      Size   centroid_max_scan_gap        = 0;  ///< HillBased (MS1 + MS2): maximum number of consecutive empty IM scans a hill may bridge while linking. 0 = strict consecutive-scan linking (Biosaur2 default). 1 = a single empty scan at the hill's m/z is tolerated. Useful on detector-centroided TIMS-PASEF where an ion may occasionally fail to register in one IM scan. Note: hill length counts only the scans where the ion was actually observed, not the bridged gap.
      bool   expose_hill_bounds           = false; ///< HillBased (MS1 + DIA-MS2): when true, attach four extra FloatDataArrays per centroided spectrum ("im lower bound", "im upper bound", "m/z lower bound", "m/z upper bound") giving each centroid's source-hill bounding box. Useful for visual QC of the centroider; bloats the mzML by roughly +25% on centroided spectra. Has no effect on DDA-MS2 hill (scalar drift_time schema).

      /// MS1 + DIA-MS2 isotopic-partner prefilter (off by default).
      /// Applied after aggregation (or after raw extraction when aggregation
      /// is disabled), before the centroider dispatch. Drops peaks that lack
      /// at least one isotopic partner at m/z ± C13C12_MASSDIFF_U / q (q in
      /// {1, 2, 3, 4, 5}) within ±isotopic_prefilter_tol_ppm (mass-relative)
      /// AND |Δscan_id| <= 1. Cleans up isolated detector-noise singletons;
      /// preserves both the monoisotopic peak and the isotopologue (mutual
      /// evidence). Pure existence check — no intensity-ratio or averagine
      /// model. Not applied to DDA-MS2 (which has no per-peak IM array).
      bool   isotopic_prefilter         = false;
      double isotopic_prefilter_tol_ppm = 50.0;  ///< ppm tolerance for isotopic-partner matching (broad by design — survives per-scan calibration jitter; 50 ppm @ m/z 1000 = 0.05 Da).

      int dia_ms2_n_neighbors = 0;  ///< DIA MS2 frame aggregation: number of adjacent frames on each side (0 = no RT aggregation, 1 = 3-frame sum, 2 = 5-frame sum). Kept at 0 by default so no cross-RT summing occurs. HillBased MS2 centroiding can still run at 0 using the IM scans within each frame; positive values aggregate neighboring frames before optional denoising/centroiding. Set to 1/2 with algo=off for raw RT-summed export.
      int dia_ms2_min_support = 1;  ///< DIA MS2 denoising: minimum occupied neighbors in 3x3 (mz x IM) grid to retain a point (center excluded)
      bool dia_ms2_centroid = false; ///< DIA MS2 2D peak picking: apply Gaussian smoothing + local maxima detection to produce IM_CENTROIDED spectra

      int    ms1_n_neighbors         = 0;    ///< MS1 frame aggregation: adjacent MS1 frames on each side
                                             ///< (0 = disabled, 1 = 3-frame sum, 2 = 5-frame sum). Applies
                                             ///< to both DIA and DDA; ignored in FRAME export mode.
      int    ms1_min_support         = 0;    ///< MS1 denoising after aggregation: min occupied 3x3 neighbors
                                             ///< (0 = disabled). Only effective when ms1_n_neighbors > 0.
                                             ///< Differs from dia_ms2_min_support (default 1) to preserve
                                             ///< zero-change defaults for the MS1 path.
      double ms1_max_rt_distance_sec = 0.0;  ///< Advanced: cap the RT distance (seconds) between a neighbor
                                             ///< MS1 frame and the center frame during aggregation
                                             ///< (0.0 = no cap). The center frame is always included
                                             ///< regardless of this cap. Recommended for DDA where MS1
                                             ///< frame cadence is irregular.

      enum ExportMode { AUTO, SPECTRUM, FRAME };
      ExportMode export_mode = AUTO;       ///< AUTO detects DDA vs DIA; SPECTRUM forces per-precursor; FRAME returns raw 4D frames

      /**
        @brief Strategy for converting TIMS scan indices to 1/K0 values, and TOF indices to m/z.

        1/K0 — AUTO (default): tries Bruker SDK → rational (TimsCalibration table) → linear.

        m/z — every strategy except LINEAR uses the MzCalibration table of analysis.tdf with the
        per-frame temperature correction (MzCalibrationTof2MzConverter): exact for ModelType 1;
        for ModelType 2 with usable correction columns (C5 to C(7+n), n = C7) exact inside the calibrant range
        and within a few ppm of the Bruker SDK just outside it (without them, the base curve is
        used, which is within a few ppm everywhere). If the table is missing or
        unsupported, and always with LINEAR, m/z comes from the linear approximation in
        sqrt(m/z) over the acquisition range (GlobalMetadata), which can be off by tens of ppm.

        Bruker SDK (optional, never required except by BRUKER_SDK): with AUTO or BRUKER_SDK and an
        SDK given by bruker_sdk_path or OPENMS_BRUKER_SDK_PATH, both m/z and 1/K0 come from the SDK
        (logged as "TIMS calibration: Bruker SDK (m/z + 1/K0)"). If it cannot be loaded, AUTO logs a
        warning and continues with the calibration tables above; BRUKER_SDK throws. The SDK exists
        only for x86-64 Linux and Windows.

        TSF data (no ion mobility): m/z only, by the same rules from the tables of analysis.tsf, or from
        the SDK's TSF functions (logged as "TSF calibration: Bruker SDK (m/z)"). RATIONAL, a 1/K0 model,
        does not apply to it.

        A calibration state (calibration_state) replaces the calibration tables above for every strategy
        except LINEAR.
      */
      enum class TimsCalibrationStrategy { AUTO, BRUKER_SDK, RATIONAL, LINEAR };
      TimsCalibrationStrategy tims_calibration_strategy = TimsCalibrationStrategy::AUTO;

      /// Pressure compensation strategy (only effective with BRUKER_SDK calibration).
      /// Corrects for ambient gas pressure drift during acquisition.
      /// Ignored when using RATIONAL or LINEAR strategies; a warning is logged.
      enum class PressureCompensation { NONE, GLOBAL, PER_FRAME };
      PressureCompensation pressure_compensation = PressureCompensation::NONE;

      /// Path to Bruker SDK library (timsdata.dll / libtimsdata.so).
      /// Empty string (default): discover from OPENMS_BRUKER_SDK_PATH env var; neither set = no SDK.
      std::string bruker_sdk_path;

      /**
        @brief The calibration state of calibration.sqlite to apply instead of the acquisition calibration.

        A calibration state is a recalibration of the run stored in calibration.sqlite in the .d directory:
        written by timsControl during acquisition (online lock mass calibration) or later by DataAnalysis,
        MetaboScape or TASQ, which can add further states. analysis.tdf and analysis.tsf keep the
        acquisition calibration. (Unrelated to calibrate, the OLS fit to DDA precursors.)

        - -1 (default): the latest state (highest CalibrationState Id), as the Bruker SDK applies it; the
          acquisition calibration if the run has none.
        - 0: the acquisition calibration; calibration.sqlite is read only to tell whether the run has states
          (see the Bruker SDK below).
        - N > 0: the state with CalibrationState Id N. A state that cannot be applied throws
          Exception::InvalidParameter: an Id the file does not have (the log lists the Ids), a state without
          frame calibrations (HasFrameCalibrators = 0), a calibration.sqlite that is missing, cannot be read or
          has changes in calibration.sqlite-wal (below), a state that cannot be used for m/z or 1/K0 (below), or
          tims_calibration_strategy LINEAR.

        m/z and 1/K0 of a frame come from its rows of the state (FrameMzCalibration, TimsCalibration) with
        the models of the calibration tables above, without temperature correction (the state is fitted per
        frame); the digitizer timebase and delay come from the frame's MzCalibration row (a state whose own values,
        DigitizerConstants, differ cannot be used for m/z). If the state cannot be used for m/z or 1/K0 (e.g. another
        ModelType, a frame without a row, or non-finite coefficients), a warning gives the reason; with
        -1 that axis falls back to the acquisition calibration on its own, an explicitly requested state (N > 0)
        throws Exception::InvalidParameter. The log names the source of each, and the experiment (load(), and
        the ExperimentalSettings that transform() and readDIAMetadata() give) records it in the meta values
        bruker_mz_calibration and bruker_im_calibration (TSF data: m/z only), which mzML keeps as userParams of
        its run: "calibration state N (Source)", "acquisition (MzCalibration table)" or "acquisition
        (TimsCalibration table)", "acquisition (linear, GlobalMetadata)", or "Bruker SDK (...)" with what the
        SDK applies (the acquisition calibration, or the latest calibration state). With calibrate, the OLS fit
        of the linear m/z model to DDA precursors, load() adds "; MS2 spectra OLS-recalibrated from DDA
        precursors" to the m/z value when the fit was applied, and transform(), whose consumer gets the settings
        before the fit, "; OLS recalibration of the MS2 spectra from DDA precursors requested".

        calibration.sqlite is opened without writing to the .d directory (it is an SQLite database in WAL mode,
        whose readers otherwise create calibration.sqlite-wal and -shm next to it). If calibration.sqlite-wal
        holds data, which only Bruker software can merge, -1 uses the acquisition calibration, with a warning
        (unless the Bruker SDK is used, which reads the states itself, see below), and N > 0 throws.

        The Bruker SDK applies the latest state: OpenMS opens it with use_recalibrated_state = 1 (for TDF data
        through opentims), which gives no other state. If it is to be used (tims_calibration_strategy AUTO or
        BRUKER_SDK, and an SDK given) and another state is requested (0 for a run that has states, or N other
        than the latest), AUTO does not use the SDK (a warning says so and why, and that pressure_compensation, which
        only the SDK applies, is not applied if requested) and BRUKER_SDK throws Exception::InvalidParameter. For a run
        without states, the SDK gives the acquisition calibration, so 0 keeps it. With 0 the SDK is also not
        used if the states cannot be read (calibration.sqlite unreadable, or calibration.sqlite-wal holding
        data); with -1 it is used then as well, and applies the latest state itself. For a latest state without
        frame calibrations (HasFrameCalibrators = 0), -1 uses the acquisition calibration with a warning, while the
        SDK applies that state.

        An online lock mass state (timsControl, Source "timsTOF") already contains the per-frame pressure
        compensation of 1/K0: on the MALDI runs checked, its TimsCalibration rows equal the acquisition
        calibration with the Bruker SDK's per-frame pressure compensation.

        LINEAR reads no calibration state and does not use the SDK: -1 and 0 give the linear models, N > 0
        throws Exception::InvalidParameter.

        The m/z of DDA precursors follow the state as well: see calibration_state_precursors.
      */
      int calibration_state = -1;

      /**
        @brief Whether the m/z of DDA-PASEF precursors follow the calibration state applied to m/z (calibration_state).

        The acquisition software stores the precursor m/z (Precursors table: MonoisotopicMz, else LargestPeakMz) in
        the acquisition calibration, and the Bruker SDK leaves them so. With true (default), each one is moved into the
        calibration of the peaks whenever m/z uses a calibration state (also through the Bruker SDK): its m/z times
        state(t) / acquisition(t), where t is its TOF index in its parent MS1 frame (Precursors.Parent; else its first
        PASEF frame) under the acquisition calibration. Precursor and MS1 peaks then agree as with the acquisition
        calibration. The isolation window (PasefFrameMsMsInfo.IsolationMz and IsolationWidth) keeps its stored limits,
        a setting of the quadrupole; so do the windows of PASEF rows without a precursor and of DIA-PASEF and TSF data.
        Not moved for an online lock mass state of timsControl (Source "timsTOF"), written during the acquisition:
        whether timsControl stored the precursor m/z in the acquisition calibration or already in that state is not
        known (the log says so). With the Bruker SDK and states that cannot be read (see calibration_state), the source
        of the state the SDK applies is not known, and the precursor m/z are moved.
        The experiment records the choice in the meta value bruker_precursor_mz_calibration (mzML: a userParam of the
        run): the calibration of the precursor m/z, or "acquisition (Precursors table)". false keeps the stored values.
      */
      bool calibration_state_precursors = true;
    };

    /// The Bruker data format of a .d directory, as told by the names of its files
    enum class DataFormat
    {
      NONE,              ///< no Bruker data: none of the files below, or not a directory or ZIP archive at all
      TDF,               ///< timsTOF data with ion mobility (analysis.tdf, analysis.tdf_bin)
      TSF,               ///< timsTOF data without ion mobility (analysis.tsf, analysis.tsf_bin): read by load() and transform()
      BAF,               ///< QTOF data (analysis.baf): cannot be read
      UNREADABLE_ARCHIVE ///< a ZIP archive whose list of entries could not be read
    };

    /**
      @brief Which Bruker data format the .d directory or '.d.zip' archive @p path holds

      Only file names are looked at, in an archive its list of entries (nothing is extracted), so the
      call is cheap and does not throw. In an archive the files have to be in a directory named '*.d',
      as load() requires; '__MACOSX' directories are ignored. TDF takes precedence over TSF, and TSF
      over BAF, if the files of several formats are present.
    */
    static DataFormat detectFormat(const std::string& path);

    /**
      @brief Checks that @p path does not hold Bruker data in a format that cannot be read

      load() and the other read functions call this, so there is no need to call it before them.

      @throws Exception::ParseError if detectFormat() finds BAF data
    */
    static void checkDataFormat(const std::string& path);

    /// Metadata for constructing a FullSwathFileConsumer for DIA streaming.
    struct DIAStreamingMetadata
    {
      std::vector<OpenSwath::SwathMap> boundaries;  ///< one SwathMap per DIAWindow (MS2 only)
      int nr_ms1_spectra = 0;                       ///< number of MS1 frames
      std::vector<int> nr_ms2_spectra;              ///< per-window spectrum counts (parallel to boundaries)
    };

    /// Read DIA SWATH boundaries and spectrum counts from a .d directory (SQL only, no peak data).
    /// Also populates exp_settings with source file metadata, the start of the acquisition and the instrument.
    DIAStreamingMetadata readDIAMetadata(const std::string& path, ExperimentalSettings& exp_settings);
    /// @overload with explicit configuration
    DIAStreamingMetadata readDIAMetadata(const std::string& path, ExperimentalSettings& exp_settings,
                                         const Config& config);

    /// Stream DIA spectra to a consumer one at a time, without accumulating the run.
    /// With more than one decoding thread (Config::dia_ms2_decode_threads, Config::dia_ms2_parallel_for), the MS2
    /// spectra of up to 256 frames of a window group are held at a time, so memory grows with the number of peaks
    /// per frame (sample load), not with the length of the run.
    /// MS2 spectra are always raw (no aggregation/denoising/centroiding).
    /// MS1 centroiding respects the Config settings.
    void loadDIAStreaming(const std::string& path, FullSwathFileConsumer& consumer);
    /// @overload with explicit configuration
    void loadDIAStreaming(const std::string& path, FullSwathFileConsumer& consumer,
                          const Config& config);

    /// Load entire .d directory into MSExperiment
    /// @throws Exception::ParseError for Bruker data that cannot be read: BAF data (see detectFormat()), TDF data
    ///         that is not zstd-compressed (TimsCompressionType other than 2), TSF data with a TimsCompressionType
    ///         other than 3 or frame data that does not match analysis.tsf, a '.d.zip' archive without a .d
    ///         directory, an analysis.tdf (analysis.tsf) that lacks a table or column the reader needs, a Frames.Id
    ///         that is not stored as an integer, is negative or above INT_MAX, or occurs in more than one row, an
    ///         analysis.tdf_bin that ends before the last of its frames (e.g. not completely copied), or frames that
    ///         cannot be decoded. The other read
    ///         functions throw the same; readDIAMetadata() and loadDIAStreaming() also for TSF data.
    /// @throws Exception::InvalidFileType for a MALDI imaging run, unless the export mode is FRAME (see above), as
    ///         do transform() and, in every export mode, readDIAMetadata() and loadDIAStreaming()
    /// @throws Exception::InvalidParameter for TSF data and an option that does not apply to it (see above), as
    ///         does transform()
    /// @throws Exception::FileNotReadable if opentims cannot open the directory, or the Bruker SDK required by
    ///         TimsCalibrationStrategy::BRUKER_SDK cannot be used
    void load(const std::string& path, MSExperiment& exp);
    /// @overload with explicit configuration
    void load(const std::string& path, MSExperiment& exp, const Config& config);

    /**
      @brief Feeds the spectra of a .d directory to a consumer, without keeping them

      The consumer gets what load() returns with the same configuration: the same spectra in the same
      order (by retention time), each with its peaks in m/z order. They are handed over as they are
      read, so the memory needed does not grow with the run. Two configurations are an exception and
      are loaded completely before the first spectrum is handed over, as their spectra are not read in
      order of retention time: DIA data with MS2 aggregation over retention time (dia_ms2_n_neighbors
      > 0), and DDA data with calibrate = true while m/z comes from the linear model.

      The consumer is told the experimental settings and the expected number of spectra before the
      first spectrum. That number is an upper bound: a DDA precursor or a DIA window of a frame that
      ends up without peaks gives no spectrum.
    */
    void transform(const std::string& path, Interfaces::IMSDataConsumer* consumer);
    /// @overload with explicit configuration
    void transform(const std::string& path, Interfaces::IMSDataConsumer* consumer, const Config& config);

  private:
    // reads frame by frame (BrukerTimsFrameIO.h) with unpack_(), UnpackedArchive, TSFRun and loadExperimentalSettings_()
    friend class Internal::BrukerFrameSource;

    /// Receives the spectra a loader emits, one after the other. It may move from the spectrum.
    using SpectrumSink = std::function<void(MSSpectrum&)>;

    // The public read functions of the same names run these and report SQLite and decoding errors as Exception::ParseError
    DIAStreamingMetadata readDIAMetadata_(const std::string& path, ExperimentalSettings& exp_settings, const Config& config);
    void loadDIAStreaming_(const std::string& path, FullSwathFileConsumer& consumer, const Config& config);
    void load_(const std::string& path, MSExperiment& exp, const Config& config);
    void transform_(const std::string& path, Interfaces::IMSDataConsumer* consumer, const Config& config);

    // The loaders emit their spectra in order of retention time, spectra of equal retention time MS1
    // first, unless the configuration is one of the two that transform() names.

    /// Load DDA-PASEF data: MS1 frames (IM_PEAK) + MS2 spectra (scalar IM). @p ols_applied, if given: set to whether the
    /// OLS recalibration (Config::calibrate) was applied to the MS2 spectra. @p acquisition_mz, if given: the m/z
    /// converter of the acquisition calibration, with which the precursor m/z are moved into the calibration of the
    /// handle (Config::calibration_state_precursors)
    void loadDDA_(TimsDataHandle& handle, const SpectrumSink& sink, const Config& config, bool* ols_applied = nullptr,
                  Tof2MzConverter* acquisition_mz = nullptr);

    /// Load DIA-PASEF data: MS1 frames (IM_PEAK) + MS2 frames split by SWATH window
    void loadDIA_(TimsDataHandle& handle, const SpectrumSink& sink, const Config& config);

    /// Load raw frames without precursor grouping or SWATH splitting
    void loadFrames_(TimsDataHandle& handle, const SpectrumSink& sink, const Config& config);

    /// The frames to read from TSF data and how (defined in the .cpp)
    struct TSFRun;

    /// Load TSF data: one spectrum per frame of @p run, in its order (by retention time)
    void loadTSF_(TSFRun& run, const SpectrumSink& sink);

    /// Populate SourceFile metadata from the input @p path and the run and instrument metadata from the analysis.tdf
    /// (analysis.tsf for TSF data) of the .d directory @p d_path (the unpacked directory for a .d.zip; no peak data read)
    void loadExperimentalSettings_(const std::string& path, const std::string& d_path, ExperimentalSettings& settings);

    /// A '.d.zip' archive unpacked into a temporary directory (defined in the .cpp)
    struct UnpackedArchive;

    /// Unpack @p path if it is a '.d.zip' archive; returns nullptr for a .d directory
    static std::shared_ptr<UnpackedArchive> unpack_(const std::string& path);

    /// The files to read @p path from: those kept by readDIAMetadata() if it unpacked the same
    /// path, else a new extraction (nullptr for a .d directory). Nothing stays kept afterwards.
    std::shared_ptr<UnpackedArchive> takeUnpacked_(const std::string& path);

    /// The archive the last readDIAMetadata() unpacked, kept for the call that follows
    std::shared_ptr<UnpackedArchive> unpacked_;
  };

} // namespace OpenMS

#endif // WITH_OPENTIMS
