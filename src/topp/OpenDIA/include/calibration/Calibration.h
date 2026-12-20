// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <calibration/RTMap.h>
#include <extraction/PeakPicker.h>

#include <OpenMS/INTERFACES/IMSDataConsumer.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <library/Library.h>
#include <extraction/MzIndex.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iosfwd>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace OpenMS::OpenDIA
{
  /**
    @brief Stage-1 map and windows of a calibration whose stage 3 had too few anchors.

    Used for the windowed second pass: a larger panel is collected only inside these
    windows around the stage-1 map, and stage 3 and 4 are repeated on it unchanged.
  */
  struct CalibrationWindow
  {
    RTMap map; ///< Stage-1 library RT to run RT map.
    double half_window_s = 0.0; ///< Stage-3 RT half window.
    std::size_t half_window_spectra = 0; ///< Co-elution half window in spectra.
    std::size_t stage1_kept = 0;
    double stage1_sigma_s = 0.0;
    double peak_fwhm_s = 0.0;
    /// Library RT range of the stage-1 anchors behind @p map. Outside it the map only extrapolates, so the windowed
    /// pass collects and searches those members from their window to the run edge instead of around the map.
    double support_low = -std::numeric_limits<double>::infinity();
    double support_high = std::numeric_limits<double>::infinity();
    /// Measured in the first pass (memory sizing only): median spectrum spacing per precursor and the MS2 RT range.
    double cycle_s = 0.0;
    double run_first_rt = 0.0, run_last_rt = 0.0;
    /// Stage-1 diagnostics of the first pass, reported again by the windowed pass (which skips stage 1). Without them
    /// (has_stage1_diagnostics false) the windowed result marks them unavailable instead of reporting zeros.
    bool has_stage1_diagnostics = false;
    std::size_t stage1_targets = 0, stage1_decoys = 0;
    std::vector<double> stage1_path_library, stage1_path_run;
    double stage1_path_excess = 0.0, stage1_window_s = 0.0, stage1_excess_offset_s = 0.0, stage1_excess_sigma_s = 0.0;
  };

  /** @brief Fixed settings of the identification-free run calibration. */
  struct CalibrationOptions
  {
    std::size_t panel_targets = 10000; ///< Targets sampled evenly over library RT; each brings its DECOY_ partner.
    double search_ppm = 15.0; ///< Uncalibrated fragment search half width.
    /// The precursor window is marked as limited (CalibrationResult::ms1_window_limited) when |offset| + half width is
    /// within this of search_ppm: the edge of the measurement window then sets the half width.
    static constexpr double MS1_EDGE_MARGIN_PPM = 0.5;
    double search_im = 0.05; ///< Uncalibrated 1/K0 search half width around the library mobility.
    /// Mobility slice step (1/K0, about one mobility peak width) of the spectrum search (PanelSearch) of a run with ion
    /// mobility; the slices are twice as wide and overlap by half.
    double search_im_slice = 0.015;
    /// Peak clusters (one fragment ion each) kept per pseudo-spectrum of the spectrum search: the most intense. The others
    /// mostly add chance matches and search time. 0: all.
    std::size_t search_peaks = 300;
    /// Candidate pairs of the spectrum search (PanelSearch), an even sample of the pool: the search time grows with the
    /// pairs, and the panel needs a few thousand found pairs only. 0: all.
    std::size_t search_pool = 400000;
    std::size_t candidates = 10; ///< Local maxima of the summed trace evaluated per precursor.
    std::size_t seed_half_window = 4; ///< Co-elution half window (spectra) before the peak width is measured.
    // Stage 1: the whole-run RT map from the pooled excess of target over paired-decoy candidates (no per-precursor
    // decision, no RT information), its selection-free RT spread, then anchors by paired target-decoy competition
    // within rt_sigma_multiple x spread of that map.
    std::size_t strict_min_fragments = 5; ///< Library fragments a panel precursor needs.
    double stage1_fdr = 0.05; ///< Paired target-decoy q-value cut for the stage-1 anchors.
    std::size_t map_library_bins = 24; ///< Library-RT bins (quantiles of the panel targets) of the pooled excess map.
    std::size_t map_run_bins = 120; ///< Run-RT bins of the pooled excess map.
    // Stage 2: identification-free latent peak/no-peak mixture.
    double presence_prior = 0.3; ///< Fixed presence prior pi (v0.13).
    double em_sigma_fraction = 0.07; ///< Fixed Gaussian RT width as a fraction of the run duration (v0.13).
    double score_beta = 0.8; ///< Weight of the clipped within-precursor score contrast.
    std::size_t em_knots = 11;
    std::size_t em_max_iterations = 200;
    // Stage 3: target-decoy controlled anchors inside the stage-2 window.
    std::size_t min_fragments = 4;
    double min_window_s = 30.0;
    /// Paired target-decoy q-value cut for the anchors. As at stage 1, 5 %: the fits on the anchors (monotone RT map with
    /// cross-validated rejection, mass and 1/K0 models with a background term) tolerate that share of chance anchors.
    /// At 1 % the (decoys + 1) / targets estimate needs at least 100 x (d + 1) target winners at a cutoff with d winning
    /// decoys (targets ranked below a decoy count too: the q-value is the minimum over deeper cutoffs), so at least 100
    /// before any anchor counts, a floor the panel does not reach on low-load or short-gradient runs that have hundreds
    /// of anchors at 2-5 %.
    double anchor_fdr = 0.05;
    // Tolerance multiples of the robust error widths.
    double rt_sigma_multiple = 4.0;
    double ms2_sigma_multiple = 5.0; ///< Unused since the mass tolerance is fitted (MassToleranceFit); kept for the JSON options record.
    double im_sigma_multiple = 4.0;
  };

  /// The library side of one precursor, as CalibrationCollector's index-based constructor reads it.
  struct CalibrationPrecursor
  {
    std::string_view id;  ///< Valid until the constructor returns.
    double precursor_mz = 0.0;
    double library_rt = std::numeric_limits<double>::quiet_NaN();
    double library_im = -1.0;   ///< Library 1/K0; not finite or not positive = none.
    bool is_decoy = false;
    std::size_t fragments = 0;  ///< All library fragments of the precursor.
    /// The six most intense fragments (ties: lower m/z first, then library order); 0 past @p fragments.
    std::array<double, 6> fragment_mz{};
    std::array<double, 6> library_intensity{};
  };

  /** @brief One confident anchor: a panel target accepted at the anchor FDR. */
  struct CalibrationAnchor
  {
    std::string precursor_id;
    double library_rt = 0.0;
    double run_rt = 0.0;
    double library_im = 0.0;
    double observed_im = 0.0; ///< Median 1/K0 of the apex fragment centroids; 0 without mobility data.
    double correlation = 0.0;
    double cosine = 0.0;
    double q_value = 1.0;
    std::size_t fragments = 0;
    bool used = false; ///< Survived RT outlier rejection.
    // Raw-scan fragment traces around the anchor apex, input of the peak-boundary cap estimate.
    std::size_t anchor_scan = 0; ///< Index of the calibration apex in trace_rt.
    std::vector<double> trace_rt; ///< Spectrum RTs of the stored trace slice (at most +-64 spectra around the apex).
    std::vector<std::array<float, 6>> trace; ///< Fragment intensities per stored spectrum (unused fragments are 0).
  };

  struct CalibrationMemberRecord
  {
    std::string precursor_id;
    std::string partner_precursor_id;
    double precursor_mz = 0.0;
    double library_rt = 0.0;
    double library_im = 0.0;
    bool is_decoy = false;
    bool present = false;
    double candidate_rt = 0.0;
    double candidate_im = 0.0; ///< Median 1/K0 of the best candidate's apex fragment centroids; 0 without mobility data.
    double candidate_score = 0.0;
    double candidate_correlation = 0.0;
    double candidate_cosine = 0.0;
    std::size_t candidate_fragments = 0;
    double anchor_q = 1.0;
    bool is_anchor = false;
    bool anchor_used = false;
    double rt_residual_s = 0.0;
    std::vector<float> ms1_intensity, ms1_ppm;
    std::vector<std::int32_t> ms1_scan_offset;
    std::vector<float> ms2_ppm, ms2_intensity;
    std::vector<std::int32_t> ms2_fragment, ms2_scan_offset;
  };

  /** @brief Data-driven fragment mass tolerance: signal (two-Gaussian scale mixture) plus uniform background, in ppm. */
  struct MassToleranceFit
  {
    double centre = 0.0;                  ///< Common centre of the signal components (the mass offset).
    std::array<double, 2> weights{};      ///< Shares of the narrow and the wide signal component.
    std::array<double, 2> sigmas{};       ///< Widths of the narrow and the wide signal component.
    double background_share = 0.0;        ///< Share of errors that are uniform background over the search window.
    double half_width = 0.0;              ///< Distance from the centre where signal density equals background density.
  };

  /** @brief Calibrated library-to-run coordinates and extraction tolerances. */
  struct CalibrationResult
  {
    // Panel and stage counts.
    std::size_t panel_targets = 0, panel_decoys = 0, pairs = 0;
    std::size_t stage1_targets = 0, stage1_decoys = 0, stage1_kept = 0;
    double stage1_sigma_s = 0.0;
    double cycle_s = 0.0; ///< Median spectrum spacing of the panel traces: the RT resolution of an apex.
    /// Pooled excess map (stage 1): knots, total excess on the path, and the window and RT spread of the anchor search.
    std::vector<double> stage1_path_library, stage1_path_run;
    double stage1_path_excess = 0.0, stage1_window_s = 0.0, stage1_excess_offset_s = 0.0, stage1_excess_sigma_s = 0.0;
    /// False only for a windowed pass whose window did not carry the first pass's stage-1 diagnostics: the stage-1
    /// counts, pooled map and spread above are then unavailable (null in the calibration JSON), not measured zeros.
    bool stage1_diagnostics = true;
    std::size_t em_iterations = 0;
    bool em_converged = false;
    double em_sigma_s = 0.0; ///< Fixed model width in seconds (em_sigma_fraction x run duration).
    double em_presence = 0.0; ///< Mean peak responsibility per hypothesis at convergence (diagnostic).
    std::vector<double> em_knots_library, em_knots_run;
    double stage3_half_window_s = 0.0;
    std::size_t stage3_extended_targets = 0; ///< Windowed pass: targets searched to the run edge (outside the stage-1 support).
    bool windowed = false; ///< Windowed second pass: stages 1 and 2 were skipped, stage 3 centred on the stage-1 map.
    std::size_t half_window_spectra = 0;
    double peak_fwhm_s = 0.0;
    std::size_t anchor_targets = 0, anchor_decoys = 0;
    // Final models.
    RTMap rt_map;
    double rt_p50_s = 0.0, rt_p95_s = 0.0, rt_p99_s = 0.0;
    /// RT error of an arbitrary precursor: the Gaussian width of a signal-plus-background fit to the residuals of the
    /// stage-3 target winners inside the map's support whose score reaches the decoy winners' SPREAD_DECOY_QUANTILE and
    /// whose residual is within the stage-3 half window. A target's residual is taken to rt_map, an anchor's to the
    /// held-out map of the other folds where available (the isotonic map interpolates its own anchors). The background
    /// shape comes from the decoy winners inside the support (their residuals to the stage-3 search centre).
    /// Selected on score, not for small residuals, unlike the anchors behind rt_map.sigma. Equals rt_map.sigma when the
    /// fit is not possible.
    double rt_spread_s = 0.0;
    double rt_spread_offset_s = 0.0; ///< Offset of that Gaussian from rt_map (0 when not fitted).
    double rt_spread_share = 0.0; ///< Share of the target winners in the Gaussian (0 when not fitted).
    std::size_t rt_spread_points = 0; ///< Target winners in the fit (0 when not fitted).
    double rt_tolerance_s = 0.0; ///< Half width, rt_sigma_multiple x rt_spread_s.
    double run_span_s = 0.0; ///< RT span of the run's MS2 spectra.
    /// rt_tolerance_s / run_span_s. Above WIDE_RT_TOLERANCE_SHARE the RT window is wide and depth is likely lower.
    double rt_tolerance_run_share = 0.0;
    static constexpr double WIDE_RT_TOLERANCE_SHARE = 0.25;
    /// Precursor (MS1 monoisotope) mass model of the used anchors, fitted as the fragment model. has_ms1 is false
    /// without MS1 spectra or with fewer than 50 errors.
    double ms1_offset_ppm = 0.0, ms1_sigma_ppm = 0.0, ms1_tolerance_ppm = 0.0;
    MassToleranceFit ms1_fit;
    std::size_t ms1_points = 0;
    bool has_ms1 = false;
    /// |offset| + half width reaches the edge of the +-search_ppm measurement window around the library m/z: the edge,
    /// not the data, sets the half width (a precursor offset cuts one side of the signal).
    bool ms1_window_limited = false;
    double ms2_offset_ppm = 0.0, ms2_sigma_ppm = 0.0, ms2_tolerance_ppm = 0.0;
    MassToleranceFit ms2_fit; ///< Model behind ms2_tolerance_ppm.
    std::size_t ms2_points = 0;
    BoundaryHalfWidthFit boundary_fit; ///< Peak boundary cap in half widths, estimated on the used anchors.
    bool has_im = false;
    double im_intercept = 0.0, im_slope = 1.0; ///< observed 1/K0 = intercept + slope x library 1/K0.
    double im_sigma = 0.0, im_tolerance = 0.0;
    std::size_t im_points = 0;
    std::vector<CalibrationAnchor> anchors;
    std::vector<CalibrationMemberRecord> members;

    /// Library RT to run RT in seconds.
    double runRT(double library_rt) const { return rt_map(library_rt); }
    /// Library 1/K0 to calibrated run 1/K0.
    double runIM(double library_im) const { return im_intercept + im_slope * library_im; }
  };

  /**
    @brief Identification-free calibration of RT, fragment m/z and 1/K0 from the run itself.

    A panel of library targets, stratified over library RT, and their paired decoys
    is extracted across the whole run in one streaming pass: per MS2 spectrum that
    isolates the precursor, the most intense centroid within the wide m/z and 1/K0
    search windows of each of the top six library fragments. No identifications,
    iRT peptides or external RTs are used.

    Stage 1: the RT map from the pooled excess of target over paired-decoy
    co-elution candidates (fragment Pearson correlation x library cosine) in
    (library RT, run RT) bins, a monotone path found by dynamic programming with no
    per-precursor decision. The RT spread of the true peaks about it is fitted on
    score-selected targets against the decoys as background. Anchors by paired
    competition within rt_sigma_multiple x spread of the path give the initial map.
    Stage 2 (identification-free concept): a latent
    peak-versus-no-peak mixture over all candidate peaks of all panel targets,
    weighted by within-precursor score contrast and a Gaussian RT term around the
    current monotone map, gives a smooth map that the JSON records (diagnostic).
    Stage 3: targets and their paired decoys are rescored inside
    max(rt_sigma_multiple x RT spread, min_window) of the initial map; paired
    target-decoy competition selects anchors at anchor_fdr,
    ranking each member by the evidence of its co-elution score (-log of its
    upper-tail p-value among the panel's decoy scores) plus the log-likelihood
    ratio of its apex RT residual under a Gaussian of the RT spread (the stage-1 fit
    again, about the initial map) against a
    uniform over the window. The score alone stops separating targets from decoys
    when decoys match background as often as targets do (predicted decoys); a
    chance peak's RT is uniform over the window, a target's is near the map.
    Stage 4: the final RT map, fragment mass offset and 1/K0 model are fitted on
    the anchors, with tolerances as fixed multiples of their robust widths.

    The collector keeps the panel's traces in memory (panel x spectra x 6 x 12 bytes).

    @note This is a heuristic calibration, not an identification
    or FDR-controlled result. Anchor q-values only control the anchor set.
  */
  class CalibrationCollector final : public Interfaces::IMSDataConsumer
  {
  public:
    static constexpr std::size_t FRAGMENTS = 6;
    /// Fewest eligible target-decoy pairs the panel needs (the constructors throw below it).
    static constexpr std::size_t MIN_PAIRS = 50;

    /**
      @brief Select the panel from @p library.
      @param[in] library Prepared library with library RT and DECOY_ naming available through @p traml_ids.
      @param[in] traml_ids PQP precursor ID to TRAML_ID map, used to pair decoys with targets.
      @param[in] options Fixed calibration settings.
      @param[in] window If set, collect each member only inside its stage-3 window around this stage-1 map
                        (plus a 30 s margin), and let calibrate() skip stages 1 and 2.
      @throws std::invalid_argument If no eligible target-decoy pairs exist or options are invalid.
    */
    CalibrationCollector(const OpenDIA::Library& library,
                         const std::vector<std::pair<std::string, std::string>>& traml_ids,
                         CalibrationOptions options = {}, std::optional<CalibrationWindow> window = std::nullopt);

    /**
      @brief Select the panel from candidate (target, decoy) precursor pairs without a Library: the same panel as the
      Library constructor when @p pairs lists, in compound order, every target with a TRAML_ID not starting with DECOY_
      and the precursor named DECOY_\<its TRAML_ID\>.
      @param[in] pairs Candidate (target, decoy) precursor index pairs.
      @param[in] describe Fills the library side of a precursor; false if it has no fragments.
      @param[in] options Fixed calibration settings.
      @param[in] window If set, collect each member only inside its stage-3 window around this stage-1 map
                        (plus a 30 s margin), and let calibrate() skip stages 1 and 2.
    */
    CalibrationCollector(const std::vector<std::pair<std::uint32_t, std::uint32_t>>& pairs,
                         const std::function<bool(std::uint32_t, CalibrationPrecursor&)>& describe,
                         CalibrationOptions options = {}, std::optional<CalibrationWindow> window = std::nullopt);

    void consumeSpectrum(MSSpectrum& spectrum) override;
    void consumeChromatogram(MSChromatogram&) override {}
    void setExpectedSize(std::size_t, std::size_t) override {}
    void setExperimentalSettings(const ExperimentalSettings&) override {}

    /// Treat a spectrum ion-mobility array with a non-CCS unit as 1/K0 (VSSC).
    void setIonMobilityArrayAsVSSC(bool value) { ion_mobility_array_as_vssc_ = value; }
    /// Worker threads for the per-spectrum trace collection (results do not depend on it). Default 1.
    void setThreads(int threads) { threads_ = threads < 1 ? 1 : threads; }

    /**
      @brief Run stages 1-4 on the collected traces.
      @param[out] retry_window Optional: set when stage 1 succeeded but stage 3 found too few anchors (seed for a
                  windowed second pass); left unchanged otherwise.
      @throws std::runtime_error If a stage has too few anchors to fit.
    */
    CalibrationResult calibrate(std::optional<CalibrationWindow>* retry_window = nullptr) const;

    /// Number of panel precursors (targets plus decoys).
    std::size_t panelSize() const { return panel_.size(); }

  private:
    struct Member
    {
      std::string id;
      double precursor_mz = 0.0;
      double library_rt = 0.0;
      double library_im = 0.0;
      bool is_decoy = false;
      std::size_t partner = 0; ///< Index of the paired decoy/target.
      std::size_t fragment_count = 0;
      double window_low = -std::numeric_limits<double>::infinity(); ///< Collected run RT range (windowed pass only).
      double window_high = std::numeric_limits<double>::infinity();
      std::size_t expected = 0; ///< Windowed pass: trace capacity reserved at the first collected spectrum (0 none).
      std::array<double, FRAGMENTS> fragment_mz{};
      std::array<double, FRAGMENTS> library_intensity{};
      // One entry per isolating spectrum, in RT order. im is empty when the member has no library 1/K0.
      std::vector<double> rt;
      std::vector<std::array<float, FRAGMENTS>> intensity, ppm, im; ///< ppm: error of the strongest centroid.
      // Targets only: one entry per MS1 spectrum inside the collection range, in RT order (the RT of entry k is
      // ms1_rt_[ms1_first + k]): summed precursor intensity and the error of the strongest centroid.
      std::size_t ms1_first = 0;
      std::vector<float> ms1_intensity, ms1_ppm;
      bool closed = false; ///< Past window_high: traces complete and trimmed.
    };

    struct Candidate
    {
      std::size_t member = 0;
      std::size_t apex = 0; ///< Index into the member's spectra.
      double rt = 0.0;
      double correlation = 0.0;
      double cosine = 0.0;
      double score = -1.0;
      std::size_t fragments = 0;
    };

    void validate_() const;
    void select_(const std::vector<std::pair<std::uint32_t, std::uint32_t>>& pairs,
                 const std::function<bool(std::uint32_t, CalibrationPrecursor&)>& describe);

    std::vector<Candidate> candidates_(std::size_t member, std::size_t half_window, double rt_low, double rt_high,
                                       std::size_t max_candidates, std::size_t min_fragments) const;

    /// Stage-3 search range of member @p m: around @p centre (from its target's library RT), to the run edge outside
    /// [support_low, support_high].
    void stage3Range_(std::size_t m, double centre, double half_window_s, double support_low, double support_high, double& low,
                      double& high) const;
    /// Stage-3 best candidate of member @p m (strongest score, first on ties); false if it has none.
    bool stage3Best_(std::size_t m, double low, double high, std::size_t half_window, Candidate& best) const;
    /// Windowed pass: stage 3 of the members that closed since the last call, in parallel. Their best candidate is
    /// kept and their traces are cut to what stage 4 reads (the +-64 spectrum anchor slice around the best apex),
    /// so trace memory follows the members still open. Stage 4 sees the same values as without the cut.
    void settleClosed_();

    /// Stages 3 and 4 around @p centre (library RT to run RT); throws if too few anchors. Targets whose library RT
    /// is below @p support_low (above @p support_high) and their decoys are searched from the run start (to the run end).
    void finish_(CalibrationResult& result, const std::function<double(double)>& centre, std::size_t half_window,
                 double support_low = -std::numeric_limits<double>::infinity(),
                 double support_high = std::numeric_limits<double>::infinity()) const;

    CalibrationOptions options_;
    std::optional<CalibrationWindow> window_;
    std::vector<Member> panel_;
    std::vector<std::size_t> by_mz_;
    /// Per by_mz_ position: precursor m/z, the member's collection range and its closed flag, so spectra skip
    /// members outside their range without touching the (large) Member.
    struct Slot
    {
      double mz, low, high;
      bool closed;
    };
    std::vector<Slot> slots_;
    /// The targets for the MS1 spectra: precursor m/z, library 1/K0, collection range and member, so an MS1 spectrum
    /// skips members outside their range without touching the Member (the windowed pass has up to 300,000 targets).
    struct Ms1Slot
    {
      double mz, im, low, high;
      std::size_t member;
    };
    std::vector<Ms1Slot> ms1_slots_;
    std::vector<double> ms1_rt_; ///< Distinct RTs of the MS1 spectra, in order (shared by the members).
    /// Last collected RT per member (NaN while empty), so the per-spectrum order check needs no load from the trace vector.
    std::vector<double> member_last_rt_;
    std::vector<std::size_t> active_; ///< Scratch: members of the current isolation window inside their range.
    std::vector<std::size_t> closing_; ///< Windowed pass: members closed and not yet settled.
    std::vector<std::uint8_t> settled_; ///< Windowed pass: stage 3 done at close (settled_best_ holds the result).
    std::vector<std::uint8_t> settled_present_;
    std::vector<Candidate> settled_best_;
    bool ion_mobility_array_as_vssc_ = false;
    bool saw_im_ = false;
    int threads_ = 1;
    SpectrumMzIndex mz_index_;
    double first_rt_ = 0.0, last_rt_ = 0.0;
    bool saw_spectrum_ = false;
  };

  /// Write @p result as JSON (units in keys) to @p out.
  void writeCalibrationJSON(const CalibrationResult& result, const CalibrationOptions& options, std::ostream& out);

  /// Write one row per panel member of @p result to the Parquet file @p path, with @p calibration_json (the output of
  /// writeCalibrationJSON() for the options of the successful pass) in the footer.
  void writeCalibrationParquet(const CalibrationResult& result, const std::string& calibration_json,
                               const std::string& run_file_name, const std::string& path);

  /** @brief Models read back from a calibration JSON written by writeCalibrationJSON(). */
  struct CalibrationRT
  {
    RTMap map; ///< Library RT to run RT (s).
    double tolerance_s = 0.0; ///< Half width of the RT window.
    double ms1_offset_ppm = 0.0; ///< Run precursor m/z = library m/z x (1 + offset x 1e-6).
    bool has_ms1 = false; ///< False without MS1 spectra or when too few precursor errors were measured.
    double ms1_tolerance_ppm = 0.0; ///< Half width around the calibrated precursor m/z.
    std::size_t ms1_points = 0; ///< Precursor mass errors measured.
    bool ms1_window_limited = false; ///< |offset| + half width reached the edge of the measurement window.
    /// Without a precursor mass model the MS1 evidence uses the library precursor m/z and this half width.
    static constexpr double FALLBACK_MS1_PPM = 20.0;
    double ms1Tolerance() const { return has_ms1 ? ms1_tolerance_ppm : FALLBACK_MS1_PPM; }
    double ms1Offset() const { return has_ms1 ? ms1_offset_ppm : 0.0; }
    double ms2_offset_ppm = 0.0; ///< Run fragment m/z = library m/z x (1 + offset x 1e-6).
    bool has_ms2 = false; ///< False when too few fragment errors were measured.
    double ms2_tolerance_ppm = 0.0; ///< Half width around the calibrated fragment m/z.
    bool has_im = false; ///< False without mobility data or too few anchors.
    double im_intercept = 0.0, im_slope = 1.0; ///< Run 1/K0 = intercept + slope x library 1/K0.
    double im_tolerance = 0.0; ///< Half width around the calibrated 1/K0.
    double boundary_half_widths = 0.0; ///< Peak boundary cap per side in half widths; 0 when absent (older files).
  };

  /**
    @brief Read the RT map and tolerance from a calibration JSON written by writeCalibrationJSON().
    @param[in] in Stream with the calibration JSON.
    @param[in] name Used in error messages.
    @throws std::invalid_argument If the JSON is not version 1, or the map or tolerance is invalid.
  */
  CalibrationRT readCalibrationRT(std::istream& in, const std::string& name);
}
