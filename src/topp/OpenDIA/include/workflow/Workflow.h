// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <calibration/Calibration.h>
#include <calibration/PanelSearch.h>
#include <scoring/Scorer.h>
#include <extraction/Search.h>

#include <library/Library.h>
#include <io/SpectrumCache.h>
#include <ipf/Evidence.h>
#include <workflow/RunDataError.h>

#include <array>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace OpenMS::OpenDIA
{
  namespace WindowPrune
  {
    struct Candidate
    {
      std::uint32_t precursor = 0;
      SearchPeak peak;
      bool decoy = false;
    };

    /**
      @brief Per-run window pre-score and its scale, fitted on the survey claimants of the run.

      Labels: a window of a target survey claimant is a right peak when the survey apex is inside its boundaries. The
      pre-score is a three-feature logistic fit trained on LDA-top survey-claimant windows. keep() keeps the top K windows per precursor.
    */
    struct Fit
    {
      bool valid = false;  ///< False when the run has too few labelled windows or claimants: keep all windows.
      std::array<double, 7> weights {};
      std::size_t positives = 0, negatives = 0, target_claimants = 0;
      double shrinkage = 0.0;
    };

    /// claim_rank: survey score and apex RT of precursor p at 2p and 2p + 1 (NaN when p is not a survey claimant).
    Fit fit(const std::vector<Candidate>& candidates, const std::vector<double>& claim_rank, double rt_tolerance_s);

    /// Indices (ascending) of the kept windows: the top @p k windows per precursor by pre-score, all windows if @p fit is not valid.
    std::vector<std::size_t> keep(const std::vector<Candidate>& candidates, std::size_t k, const Fit& fit, double rt_tolerance_s);
  }

  /**
    @brief The library of one OpenDIA analysis: precursors with their target-decoy pairing, peptide family, fold, the
    search fragments (up to 6) and the scoring fragments (up to 12).

    Decoys are named DECOY_<target TRAML_ID>. A precursor's family is its parent target's unmodified sequence; the fold
    is FNV-1a 64 of the family mod 3, so a target, its decoy and all charge states and modified forms of one peptide
    share a fold.
  */
  struct AnalysisLibrary
  {
    struct Precursor
    {
      std::string_view id;     ///< PQP precursor ID (views the key in index).
      std::string sequence;    ///< Modified sequence.
      std::uint32_t proteins = 0;  ///< Index into protein_sets.
      int charge = 0;
      double mz = 0.0;
      double library_rt = 0.0;
      double library_im = -1.0;  ///< Library 1/K0 (uncalibrated), -1 if absent.
      bool has_library_rt = false;
      bool decoy = false;
      bool unpaired = false;     ///< Target without a decoy in the library (excluded from the paired competition).
      bool trace_safe = false;   ///< ID and family are non-empty and free of tabs and line breaks.
      std::uint8_t fold = 0;     ///< FNV-1a of the family mod 3 (the target's fold for a pair).
      std::uint8_t rt_fold = 0;  ///< FNV-1a of the family mod 5 (RT refinement folds).
      std::uint32_t pair = 0;    ///< Dense pair index.
      std::uint32_t decoy_partner = UINT32_MAX;  ///< First precursor named DECOY_<TRAML_ID>, UINT32_MAX if none.
      std::uint32_t sibling_group = 0;           ///< Same decoy flag and modified sequence.
      std::uint64_t family_seed = 0;             ///< FNV-1a of "v" + family.
      std::uint64_t pair_seed = 0;               ///< FNV-1a of "v" + pair key (the target's TRAML_ID).
      std::array<double, 12> scoring_mz{};        ///< Library m/z of the scoring fragments (0 = absent).
      std::array<double, 12> scoring_library{};   ///< Relative to the precursor's most intense scoring fragment.
      std::array<bool, 12> scoring_in_search{};   ///< Also one of the search fragments (same annotation).
      std::uint8_t scoring_count = 0;
    };

    /// One search fragment (library m/z and intensity, PQP transition ID).
    struct Fragment
    {
      double product_mz = 0.0;
      double library_intensity = 0.0;
      std::int64_t transition = 0;
    };

    /// Hash of IDs for heterogeneous (std::string_view) lookup.
    struct IdHash
    {
      using is_transparent = void;
      std::size_t operator()(std::string_view s) const noexcept { return std::hash<std::string_view>{}(s); }
    };

    std::vector<Precursor> precursors;
    /// Search fragments of precursor i: fragments[fragment_offset[i], fragment_offset[i + 1]), in library order.
    std::vector<Fragment> fragments;
    std::vector<std::uint64_t> fragment_offset;
    /// Fragment ion annotations ("y7^1"): fragment_annotation[f] indexes annotation_names, UINT32_MAX if unknown.
    /// Parallel to fragments when filled; empty for libraries built without them.
    std::vector<std::string> annotation_names;
    std::vector<std::uint32_t> fragment_annotation;
    /// Annotation of fragment @p f, rebuilt from the library's fragment type, ordinal and charge (not copied from a PQP
    /// ANNOTATION column). Empty if unknown, also for fragment types OpenDIA does not recognize.
    std::string_view annotation(std::size_t f) const
    {
      if (f >= fragment_annotation.size() || fragment_annotation[f] >= annotation_names.size()) return {};
      const std::string_view name = annotation_names[fragment_annotation[f]];
      return name.starts_with("unknown") ? std::string_view{} : name;
    }
    /// Distinct protein columns of precursors.tsv (references joined by ';').
    std::vector<std::string> protein_sets;
    /// PQP precursor ID -> index. Owns the IDs (nodes are stable, so Precursor::id stays valid when moved).
    std::unordered_map<std::string, std::uint32_t, IdHash, std::equal_to<>> index;
    /// Calibration candidates: (target, DECOY_ partner or UINT32_MAX) in precursor order, as CalibrationCollector pairs them.
    std::vector<std::pair<std::uint32_t, std::uint32_t>> calibration_pairs;
    /// The pairs a spectrum search may choose a calibration panel from (RunOptions::panel_search); empty: calibration_pairs.
    std::vector<std::pair<std::uint32_t, std::uint32_t>> search_pairs;
    std::vector<std::uint32_t> sibling_group_sizes;
    std::size_t pairs = 0;
    std::size_t unpaired_targets = 0;  ///< Targets without a decoy (Precursor::unpaired).

    AnalysisLibrary() = default;
    AnalysisLibrary(AnalysisLibrary&&) = default;
    AnalysisLibrary& operator=(AnalysisLibrary&&) = default;
    AnalysisLibrary(const AnalysisLibrary&) = delete;  ///< Precursor::id views index.
    AnalysisLibrary& operator=(const AnalysisLibrary&) = delete;

    /// Index of precursor @p id, UINT32_MAX if unknown.
    std::uint32_t find(std::string_view id) const
    {
      const auto it = index.find(id);
      return it == index.end() ? UINT32_MAX : it->second;
    }

    /// True if precursor @p i can be a calibration panel member under @p options: the rule of CalibrationCollector
    /// (a finite library RT and at least strict_min_fragments of its top CalibrationCollector::FRAGMENTS fragments).
    bool calibrates(std::uint32_t i, const CalibrationOptions& options) const
    {
      if (i >= precursors.size() || !std::isfinite(precursors[i].library_rt)) return false;
      const std::uint64_t count = fragment_offset[i + 1] - fragment_offset[i];
      return count != 0 && std::min<std::uint64_t>(count, CalibrationCollector::FRAGMENTS) >= options.strict_min_fragments;
    }

    /**
      @brief Read the search library and, if given, the scoring library (same precursor IDs; up to 12 fragments each,
      in transition ID order). Without a scoring library the search fragments are the scoring fragments.

      Either may be a PQP or an OpenDIA Parquet library; a PQP is converted to Parquet once (visitAnyLibrary), and
      @p log receives what was read or written. Parquet inputs and valid caches are streamed into this table, with no
      resident Library. The first PQP read still materializes a Library while writing its automatic cache.
      @throws Exception::InvalidValue On a decoy TRAML_ID without the DECOY_ prefix, a transition ID that is not a
      canonical decimal integer, or fragments of one precursor with different precursor m/z or decoy flags.
    */
    static AnalysisLibrary read(const std::string& search_pqp, const std::string& scoring_pqp = "",
                                const std::function<void(const std::string&)>& log = {});
  };

  /// Settings of one run.
  struct RunOptions
  {
    CalibrationOptions calibration;
    std::size_t window_panel_targets = 300000;  ///< Windowed second calibration pass (0 disables).
    /// If the calibration on the library panel fails (RunDataError), also in its windowed pass, choose a new panel by a
    /// spectrum-centric search of the run (PanelSearch) over AnalysisLibrary::search_pairs and calibrate again.
    bool panel_search = true;
    /// Calibrate on the spectrum-search panel from the start (the library panel is the fallback, once), if the search
    /// pool has more pairs than the panel takes.
    bool panel_search_first = false;
    /// Candidate peaks per precursor. 0 = automatic: AUTO_INITIAL_PEAKS in the survey, SURVEY_REFINE_PEAKS in the full
    /// search and the cross-run pass (with or without RT refinement).
    std::size_t max_peaks = 0;
    double search_valley_fraction = 0.5;        ///< XicPickerOptions::valley_fraction of the candidate search.
    /// Multiplies the calibrated 1/K0 half width used by the search, the grid, the trace tensor and the interference
    /// resolver (default 0.6; 1 = as calibrated). The written calibration JSON keeps the calibrated value.
    double im_tolerance_scale = 0.6;
    double trace_tolerance_ppm = 10.0;  ///< Trace-tensor fragment half width in ppm (default 10). Must be positive.
    int gbm_rounds = 3;                 ///< GBM rescore rounds (default 3, fixed; only a degenerate round stops the chain early).
    double gbm_positive_q = 0.01;       ///< GBM positives, and the seed positives of the sibling rescoring: target winners at this per-fold q (default 0.01).
    std::size_t min_transitions = 1;
    std::size_t population_min_support = 3;     ///< Pairs whose best candidate has fewer supporting fragments are dropped.
    double grid_half_width_s = 15.0;
    double grid_extraction_ppm = 17.5;
    double byion_ppm = 10.0;
    double core_half_width_s = 4.0;
    double anchor_apex_s = 5.0;                 ///< An anchor labels the window of its precursor with apex within this.
    std::size_t decoy_seeds = 6000;
    std::uint64_t seed = 0;
    int threads = 1;
    bool im_array_as_vssc = false;
    std::size_t trace_tensor_gb = 64;  ///< Hard cap on the 6-fragment trace tensor (raw floats), in GiB.
    /// Per-run ridge RT correction and narrower RT window of the full search, fitted from the run survey
    /// (-calibration:no_rt_refine turns it off: the full search then uses the calibration RT map).
    bool rt_refine = true;
    std::size_t rt_refine_min_ids = 500;  ///< Fewer training IDs skip the refinement.
    /// Cross-run RT pass with two or more runs (CrossRunAligner, RunAnalysis::crossRunPass; -calibration:no_cross_run_rt
    /// turns it off).
    bool cross_run_rt = true;
    /// Parent directory of a run-local spectrum cache: the first raw read writes MS1/MS2 there and the later passes
    /// replay it (same spectra, same order; outputs unchanged). Removed after the run unless keep_cache passes it to
    /// cache_store. Empty = read the raw file each pass.
    std::string spectrum_cache_dir;
    /// Spectrum caches kept between the stages of the job (null: none). A run takes its kept cache instead of writing a
    /// new one.
    std::shared_ptr<SpectrumCacheStore> cache_store;
    /// Give the run's complete cache to cache_store at the end, for a later stage that reads the run again.
    bool keep_cache = false;
    /// run() calls this function once, after the extraction of the windows (the peak memory of the run is then over).
    /// The run pool uses it to start the spectrum cache of the next run (RunAnalysis::cacheRun). The argument is the
    /// size of the run's own spectrum cache in bytes (0: no cache), an estimate of the next cache. Empty: no call.
    std::function<void(std::uint64_t)> after_extraction;
    /// Extraction with a spectrum cache runs per group of precursors (contiguous in m/z, about equal windows each); each
    /// group replays only the cached spectra that can isolate its precursors. Per-window results are unchanged, and
    /// extraction memory follows the groups in flight. 0 = auto (4 per group in flight: 16 with 8 threads). Without a cache
    /// extraction is one group.
    std::size_t extraction_groups = 0;
    /// Groups extracted concurrently, each with threads / this many threads. 0 = auto (threads / 2, at least 1). With
    /// 16 threads on Astral runs, two threads per group extract about 20 % faster than four. One thread per group is not
    /// faster (extraction is then memory bound) and holds more memory.
    std::size_t extraction_parallel = 0;
    /// Optional native .xipm visualization export, after the final scoring pass. Empty disables all export work.
    std::string peakmaps_path;
    double peakmaps_q = 0.01;
    double peakmaps_rt_padding_s = 15.0;
    bool peakmaps_include_decoys = false;
    std::uint64_t peakmaps_run_id = 0;
    /// Two-stage survey (RunAnalysis::survey): stage 1 is the calibrated spectrum-centric search. Stage 2 searches every
    /// library fragment and the MS1 isotopes M0..M2, only in +-survey_stage2_window_s around the RT of the best stage-1
    /// spectrum, from the spectrum cache.
    double survey_stage2_window_s = 10.0;
    /// Stage 2 only for the top pairs of the run's stage-1 ranking (max of target and decoy best search score), 0 = all.
    std::size_t survey_stage2_pairs = 0;
    /// Inference of peptidoforms after the final scoring pass (IPF::inferRun); off unless ipf.enabled.
    IPF::Options ipf;
  };

  /// StreamSearch input from the library calibrated by @p cal (RTs shifted by @p rt_correction when given). The key of
  /// each search precursor is its library index. @p fixed_rt: run RT per precursor that replaces the calibrated library RT (NaN: the precursor is not
  /// searched). Precursors with an empty ID, a non-positive m/z or no positive fragment m/z are not searched.
  /// Order (the search numbers precursors in this order): with @p fixed_rt, library order. Else the order of first
  /// appearance in the former query sort (precursor m/z, product m/z, untimed first, RT, transition ID, precursor ID),
  /// that is by the leading fragment of each precursor. Fragments: product m/z, then (without @p fixed_rt) transition
  /// ID, then library order.
  /// @p rt_window: per precursor RT window half width in seconds (empty or 0: SearchOptions::rt_window_seconds).
  /// @p population: if given, only the precursors with a nonzero entry get a query. The keys stay the library indices.
  SearchLibrary makeSearchLibrary(const AnalysisLibrary& lib, const CalibrationRT& cal, const std::vector<double>& rt_correction,
                                  const std::vector<double>* fixed_rt = nullptr,
                                  int threads = 0, const std::vector<double>& rt_window = {},
                                  const std::vector<char>* population = nullptr);

  /// q-value (run q including the transferred-subset q) at which the cross-run RT pass accepts a transferred target.
  /// Fixed, so the peptide and protein statistics (quantify) do not depend on the reporting cuts (ReportingOptions).
  inline constexpr double TRANSFER_Q = 0.01;
  /// Run survey: pair winners up to this q are the claimants of the claim competition in the full search. The RT
  /// refinement trains only on the winners at q <= 0.01. A survey finds fewer IDs than a full pass: at 100-250 pg the
  /// claimants at q <= 0.01 alone lost 2.6% of the precursors (PXD046357, PXD049412).
  inline constexpr double SURVEY_CLAIM_Q = 0.2;

  /// Candidate peaks per precursor of the survey with RunOptions::max_peaks = 0.
  inline constexpr std::size_t AUTO_INITIAL_PEAKS = 10;
  /// Candidate peaks of the full search and the cross-run pass with RunOptions::max_peaks = 0.
  inline constexpr std::size_t SURVEY_REFINE_PEAKS = 28;

  /**
    @brief K is the run-stage window budget.

    Smallest K that held precursors within 1 % at equal entrapment FDP on the hardest benchmark set (diaPASEF PXD028735); measured across 5 datasets.
  */
  inline constexpr std::size_t WINDOW_PRUNE_K = 16;

  /**
    @brief Candidate peaks per precursor estimated from the co-elution ranks of an earlier pass.

    RunAnalysis does not use it: its automatic counts are fixed (AUTO_INITIAL_PEAKS, SURVEY_REFINE_PEAKS).

    @p counts[r] is the number of target winners of the earlier pass at q <= @p q whose peak had co-elution rank r, for
    r < @p k (that pass kept @p k peaks). About q x n of the n winners are false, spread evenly over the k ranks
    (a false winner is a noise peak at any rank): that floor is subtracted. A geometric tail rho^r is fitted (least
    squares of the log counts) over the ranks k / 2 to k - 1 that stay positive. The result is the smallest K >= k
    whose expected true winners at ranks >= K are at most q x n (the cut loses no more IDs than the false ones the
    q-value admits), at most max(k, @p cap). With fewer than two positive ranks, or no winners, the result is k.
  */
  std::size_t adaptiveMaxPeaks(const std::vector<std::size_t>& counts, std::size_t k, double q, std::size_t cap);

  /// One scored candidate window of the run (the population), with its features and result.
  struct RunWindow
  {
    std::uint32_t precursor = 0;  ///< AnalysisLibrary::precursors index.
    std::uint32_t candidate = 0;  ///< Search candidate row.
    SearchPeak peak;
    float score = CrossFitScorer::NOT_KEPT;
    /// Result of the cross-run RT pass for a transferred pair (target or decoy, mergeTransferred). Its q_value includes
    /// the transferred-subset q (applyTransferQ). The peptide and protein statistics use such a window only for an
    /// accepted target (q <= TRANSFER_Q); otherwise they use the pair's earlier windows (RunResult::superseded, quantify).
    bool transferred = false;
    double q_value = 1.0;
    float network_score = CrossFitScorer::NOT_KEPT;  ///< Calibrated network score before the GBM rescore (diagnostic).
    double network_q_value = 1.0;                     ///< Pooled paired TDC q of network_score (diagnostic).
  };

  struct RunResult
  {
    std::string run;
    CalibrationRT calibration;
    CalibrationResult calibration_result;
    std::string calibration_json;  ///< Written calibration.
    std::vector<RunWindow> windows;
    /// Earlier-pass windows of the precursors whose cross-run result replaced them (mergeTransferred). Only the peptide
    /// and protein statistics read them (quantify); every output of the precursors uses windows.
    std::vector<RunWindow> superseded;
    std::vector<std::string> feature_names;
    std::vector<float> features;  ///< windows x feature_names, row-major.
    std::vector<std::string> log;
    std::vector<std::pair<std::string, double>> anchors;  ///< Used calibration anchors (precursor ID, run RT).
    /// Search RTs of the pass that gave windows: per precursor seconds added to the calibrated library RT (empty =
    /// none), and the RT window half width of the precursors without their own window.
    std::vector<double> rt_correction;
    double rt_tolerance_s = 0.0;
    /// Candidate peaks per precursor of the next search pass (0: RunOptions::max_peaks, or AUTO_INITIAL_PEAKS).
    std::size_t max_peaks = 0;
    /// Per precursor 1 for a target whose windows come from the cross-run RT pass (a transfer, with its decoy partner
    /// scored in the same pass); empty without that pass. IPF fits their peak-group PEPs apart from the other windows.
    std::vector<char> transferred;
    IPF::RunInference ipf;        ///< Empty unless RunOptions::ipf.enabled.
  };

  struct CrossRunRT;

  /**
    @brief The OpenDIA analysis of one DIA run, from raw spectra to scored precursors.

    1. Calibration (OpenDIACalibration): library RT, fragment m/z and 1/K0 to run coordinates and tolerances,
       identification-free; with the windowed second pass when the whole-run pass finds too few anchors.
    2. Candidate search (StreamSearch) with the calibrated library: up to max_peaks peaks per precursor.
    3. Population: every candidate of every pair whose best candidate has >= population_min_support fragments.
    4. One pass over the MS2 spectra collects, per population window, the 6-fragment trace tensor and the apex b/y ion
       counts (TraceCollector) and the 12-fragment grid (FragmentGridCollector).
    5. Features (55): search (6), boundary (5), b/y ions (2), 12-fragment evidence (6), fragment deficit (3), shared-signal
       interference (4), evidence block (12), matched filter (9), charge-state siblings (4), claim competition (4).
    6. CrossFitScorer: three folds, seeds = calibration anchor windows (positives), their decoys' best windows and a
       random sample of decoy windows (negatives); q-values by pooled paired target-decoy competition.

    Between steps 1 and 2, run() surveys the run with the calibrated library: a spectrum-centric search of every
    target-decoy pair, then a fragment and MS1 search around the best spectrum of each pair, scored by
    SurveyModel::learnedSurvey. Its pair winners at q <= 0.01 train the RT refinement of step 2 (RunOptions::rt_refine),
    and those at q <= SURVEY_CLAIM_Q are the claimants of the claim competition. Steps 2-6 run once per run, and once
    more in crossRunPass().

    Steps 1, 2 and 4 each read the spectra once (calibration may take up to three passes).
  */
  class RunAnalysis
  {
  public:
    using Log = std::function<void(const std::string&)>;
    RunAnalysis(const AnalysisLibrary& library, RunOptions options, Log log = {});

    /// Analyse one run (raw, mzML, ...). The library is calibrated for each run on the fly (it is not changed).
    RunResult run(const std::string& path);

    /**
      @brief Read the run @p path into a new complete spectrum cache under @p cache_dir. The first raw read of run() writes
      the same cache (the same spectra in the same order). Returns null if the cache cannot be made or written (run() then
      reads the raw file).
      @param[in] path Run file
      @param[in] cache_dir Parent directory of the cache (RunOptions::spectrum_cache_dir)
      @param[in] threads Threads of the reader
    */
    static std::unique_ptr<SpectrumCache> cacheRun(const std::string& path, const std::string& cache_dir, int threads);

    /**
      @brief Cross-run RT pass: search, extract and score the run of @p result again (same calibration).

      Precursors with a finite centre in @p cross are searched within their own window around it (capped at the RT
      window of the pass that gave @p result). Only the transferred pairs, the pairs confident in @p result (run q <=
      0.01) and the calibration anchors are searched. Those without a centre keep the RTs and window of the earlier pass.
      The claimants of the claim competition are the pair winners of @p result at run q <= 0.01, not those of the survey
      as in run(). The pass keeps @p result (no new search, or its result
      discarded) without centres (CrossRunRT::targets == 0), without a transferable pair, or when the new search cannot
      be scored (RunDataError). In these cases the deferred final steps (IPF, peak maps) still run on @p result.

      @param[in] path Run file of @p result
      @param[in,out] result The run's final result before this pass, replaced by the result of this pass
      @param[in] cross Centres and windows of this run (CrossRunAligner::forRun)
      @return true if the result of the new search replaced @p result's windows. false: @p result keeps its windows,
              but its final steps can still have changed it (RunResult::ipf).
    */
    bool crossRunPass(const std::string& path, RunResult& result, const CrossRunRT& cross);

    /// What survey() measured in one run.
    struct Survey
    {
      std::vector<double> coelution;  ///< Per library precursor: its stage-1 spectrum search score, 0 without one.
      /// Per library precursor, the best stage-1 peak (precursor = library index, UINT32_MAX without one).
      std::vector<SearchPeak> best;
      /// Only the selected pairs enter stage 2. Store the complete evidence only for precursors with a peak.
      std::vector<std::uint32_t> stage2_index;
      std::vector<SearchCandidate> stage2;
      /// Stage-2 peak nearest the stage-1 apex of library precursor @p i, if any.
      const SearchCandidate* secondPeak(std::size_t i) const
      {
        return stage2_index[i] == UINT32_MAX ? nullptr : &stage2[stage2_index[i]];
      }
      double rt_tolerance_s = 0.0;  ///< The run's calibrated RT tolerance half width (CalibrationRT::tolerance_s).
      std::string calibration_json;
      std::vector<std::string> log;
    };

    /**
      @brief Steps 1 and 2 only (the FASTA library prefilter): the unchanged calibration and a two-stage search with the
      calibrated tolerances. No extraction, no scoring.
      Stage 1 is the calibrated spectrum-centric search (PanelSearch) of every search pair: the calibrated fragment m/z
      offset and tolerance, the calibrated 1/K0 and its tolerance, and each member scored only inside its calibrated RT
      window. Its best score is the stage-1 statistic and the RT of its best spectrum the apex. Stage 2 searches every
      fragment and the MS1 isotopes near that apex for the top RunOptions::survey_stage2_pairs pairs.
    */
    Survey survey(const std::string& path);

  private:
    /// Step 1 into @p result: calibration and the run's RT, m/z and 1/K0 tolerances. Returns the used anchors
    /// (precursor ID, run RT).
    std::vector<std::pair<std::string, double>> calibrate_(const std::string& path, RunResult& result, const Log& say,
                                                           std::chrono::steady_clock::time_point t_run);
    /// Stages 1 and 2 of the survey with the open spectrum cache and the calibration of @p calibrated. @p all_pairs:
    /// stage 1 searches every target-decoy pair of the library (run stage); else AnalysisLibrary::search_pairs.
    Survey surveySearch_(const std::string& path, const RunResult& calibrated, const Log& say, bool all_pairs);
    /// The survey of the run stage (@p result: calibration set). Its hits train the RT refinement and claim fragments.
    /// Returns the RT correction per precursor (empty: no refinement) and the RT tolerance of the full search.
    /// @p claim_rank gets the claim score and the apex RT of each precursor with a hit (2 values per precursor, else NaN).
    std::pair<std::vector<double>, double> surveyRun_(const std::string& path, const RunResult& result, const Log& say,
                                                      std::vector<double>& claim_rank);
    /// The library side of precursor @p pi for the calibration; false without fragments.
    bool describe_(std::uint32_t pi, CalibrationPrecursor& out) const;
    /// The finished spectrum-centric search (PanelSearch) of the run over the library's search pairs (both members
    /// calibrate), with all b and y ions of each sequence. With @p sample, over an even sample of
    /// CalibrationOptions::search_pool of them.
    /// With @p cal: the calibrated search of the survey (survey()), with the library fragments.
    /// With @p pool: search these pairs instead of AnalysisLibrary::search_pairs (or calibration_pairs).
    PanelSearch panelSearch_(const std::string& path, const CalibrationOptions& options, const Log& say, bool sample = false,
                             const CalibrationRT* cal = nullptr, const PanelSearch::Pairs* pool = nullptr);
    /// Step 2: deliver each library precursor's candidates when its RT window closes. @p max_peaks: candidate peaks
    /// per precursor (0: RunOptions::max_peaks, else AUTO_INITIAL_PEAKS). @p population: see makeSearchLibrary().
    void search_(const std::string& path, const CalibrationRT& cal, const std::vector<double>& rt_correction,
                 double rt_tolerance_s, const Log& say, const StreamSearch::CandidateSink& consume,
                 std::string_view pass = "initial", const std::vector<double>* fixed_rt = nullptr,
                 bool ms1 = false, const std::vector<double>& rt_window = {}, std::size_t max_peaks = 0,
                 const std::vector<char>* population = nullptr);
    /// Opens the run-local spectrum cache when RunOptions::spectrum_cache_dir is set: the cache of @p path kept by an
    /// earlier stage (RunOptions::cache_store), else a new one.
    void openCache_(const std::string& path, const Log& say);
    /// Ends the cache: kept for a later stage (RunOptions::keep_cache) or removed.
    void closeCache_(const std::string& path);
    /// Calls closeCache_() at the end of its scope.
    struct CacheScope
    {
      RunAnalysis& analysis;
      const std::string& path;
      ~CacheScope() { analysis.closeCache_(path); }
    };
    /// A log that adds each line to the log of @p result and passes it on.
    Log logTo_(RunResult& result) const;
    /// Steps 2-6 into @p result (calibration set). @p rt_correction (seconds per precursor, empty = none) is added to
    /// the calibrated library RT. @p rt_window (seconds per precursor, empty or 0 = @p rt_tolerance_s) is the RT window
    /// half width. @p population: search, extract and score only the precursors with a nonzero entry (null: all).
    void searchAndScore_(const std::string& path, RunResult& result,
                         const std::vector<std::pair<std::string, double>>& anchors, const std::vector<double>& rt_correction,
                         double rt_tolerance_s, const Log& say, std::chrono::steady_clock::time_point t_run,
                         const std::vector<double>* claim_rank = nullptr, std::string_view pass = "initial",
                         const std::vector<double>& rt_window = {}, const std::vector<char>* population = nullptr);
    /// Claim competition input of the cross-run pass from @p result's windows. Two values per precursor: its rank (score)
    /// and the apex RT of the claiming peak in run seconds, both NaN for a precursor that is not a claimant.
    std::vector<double> claimRanks_(const RunResult& result, const Log& say) const;
    /// Optional peak-map export (RunOptions::peakmaps_path) of the final @p result, while the cache is open.
    void exportMaps_(const std::string& path, const RunResult& result, const Log& say);
    /// Steps on the final @p result of a run, while the cache is open: the inference of peptidoforms
    /// (RunOptions::ipf.enabled, one more replay), then exportMaps_.
    void finishRun_(const std::string& path, RunResult& result, const Log& say);
    /// Takes the larger thread budget of the run pool (RunPool::threadBudget) before @p stage, if any.
    void rebalanceThreads_(const std::string& stage, const Log& say);
    /// Fit the ridge RT correction on @p train (library precursor indices, targets @p y in seconds, CV folds @p folds).
    /// Returns the per-precursor correction and the narrowed RT tolerance.
    std::pair<std::vector<double>, double> refineRT_(const std::vector<std::size_t>& train, const std::vector<double>& y,
                                                     const std::vector<std::uint32_t>& folds, double tolerance_s,
                                                     const std::string& label, const Log& say);

    const AnalysisLibrary& library_;
    RunOptions options_;
    /// Threads of the run when the run pool admitted it (0: rebalanceThreads_ did not change them). The run pool sized
    /// its memory for this share, so the extraction keeps the number of parallel groups of this share.
    int admitted_threads_ = 0;
    Log log_;
    std::unique_ptr<SpectrumCache> cache_; ///< Only during run().
  };

  /// Feature names of RunAnalysis before the sibling block, in column order.
  std::vector<std::string> runFeatureNames();

}
