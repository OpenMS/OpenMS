// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <workflow/Workflow.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace OpenMS::OpenDIA
{
  /**
    @brief Nondecreasing least-squares fit of y on x (pool adjacent violators).

    Prediction interpolates linearly between the fitted points and is clipped to the first and last fitted value outside
    the fitted x range (as scikit-learn IsotonicRegression with out_of_bounds="clip"). Equal x values are pooled first.
  */
  class IsotonicMap
  {
  public:
    IsotonicMap() = default;
    /**
      @brief Fit on (x, y) points. Non-finite points are ignored. With no finite point the map is empty.

      @param[in] xy The points (any order)
    */
    explicit IsotonicMap(std::vector<std::pair<double, double>> xy);
    bool empty() const { return x_.empty(); }
    /**
      @brief Predicted y at @p x.

      @param[in] x The x value
      @return The prediction, NaN for an empty map or a non-finite @p x
    */
    double operator()(double x) const;

  private:
    std::vector<double> x_, y_;
  };

  /// Settings of CrossRunAligner.
  struct CrossRunOptions
  {
    double q = 0.01;              ///< Run q-value of the confident hits.
    std::size_t min_shared = 50;  ///< Fewest targets confident in two runs to fit their map.
    std::size_t min_bin = 100;    ///< Fewest residuals for a window of its own per source-count bin.
    double quantile = 0.99;       ///< Residual quantile of the window.
    std::size_t folds = 5;        ///< Cross-fitting folds (AnalysisLibrary::Precursor::rt_fold mod folds).
    double min_correlation = 0.5; ///< Fewest Spearman correlation of the shared targets' areas for a pair to transfer.
  };

  /// Centres and windows of one run (CrossRunAligner::forRun).
  struct CrossRunRT
  {
    /// Source-count bins of the window: 1, 2-3, 4-7 and 8 or more other runs with the precursor confident.
    static constexpr std::array<std::size_t, 4> BIN_LOW{1, 2, 4, 8};
    struct Bin
    {
      std::size_t residuals = 0;    ///< Targets confident here with a centre from this many sources.
      double p50_s = 0.0, quantile_s = 0.0;
      double window_s = 0.0;        ///< Half width of the bin (own residuals or the pooled ones, plus fwhm_s).
      bool pooled = false;          ///< Too few residuals: the pooled quantile was used.
    };
    std::vector<double> centre_s;   ///< Per library precursor, NaN without a centre.
    std::vector<float> window_s;    ///< Per library precursor, half width (0 without a centre).
    std::size_t targets = 0;        ///< Targets with their own centre.
    std::size_t decoys = 0;         ///< Decoys with their own centre.
    std::size_t partners = 0;       ///< Pair members with their partner's centre.
    std::size_t sources = 0;        ///< Other runs with a map to this run.
    std::size_t rejected = 0;       ///< Other runs with enough shared targets but an area correlation below the minimum.
    double min_correlation = 1.0;   ///< Lowest area correlation over the runs with enough shared targets (1 without).
    double map_mad_s = 0.0;         ///< Median over the maps of the cross-fitted residual MAD (x 1.4826).
    std::size_t residual_points = 0;
    double residual_p50_s = 0.0, residual_quantile_s = 0.0, fwhm_s = 0.0;
    std::array<Bin, 4> bins{};
  };

  /// Precursors that the cross-run pass may change (selectTransfers).
  struct TransferSelection
  {
    std::vector<char> transferred;  ///< Per precursor 1 for a transferred target.
    std::vector<char> take;         ///< Per precursor 1 for both members of a transferred pair.
    std::size_t pairs = 0;          ///< Transferred pairs.
  };

  /**
    @brief The transferred pairs of a run: a target with a cross-run centre that was not confident before, and its decoy.

    A pair is transferred only if both members have a library RT: the search applies a centre only to such a precursor.
    Every other precursor keeps the result of the earlier pass.

    @param[in] lib The analysis library
    @param[in] windows The windows of the earlier pass (confident: any window at q <= @p q)
    @param[in] cross Centres of this run (CrossRunAligner::forRun)
    @param[in] q Run q-value of a confident hit
    @return The transferred targets and the precursors that take the cross-run result
  */
  TransferSelection selectTransfers(const AnalysisLibrary& lib, const std::vector<RunWindow>& windows, const CrossRunRT& cross,
                                    double q = 0.01);

  /**
    @brief Separate q-values for the hits that depend on the cross-run RT: q = max(q, transferred-subset q).

    Transferred pairs: each target marked in @p transferred (a cross-run centre, not confident in the pass before) and
    its decoy partner. Each pair's winner is its member with the lowest q (ties: higher score, then the decoy). Winners
    are ranked by that q and score; subset q = (decoys + 1) / targets, made monotone. Every window of a transferred
    target gets the larger of its q and its pair's subset q (1 when the decoy won).

    @param[in] lib The analysis library
    @param[in,out] windows The windows of the cross-run pass
    @param[in] transferred Per precursor 1 for a transferred target
    @param[in] q Threshold of the returned count
    @return Transferred targets at pooled and subset q <= @p q
  */
  std::size_t applyTransferQ(const AnalysisLibrary& lib, std::vector<RunWindow>& windows, const std::vector<char>& transferred,
                             double q = TRANSFER_Q);

  /**
    @brief Result of the cross-run pass: its windows of the precursors in @p take, the earlier windows of all others.

    Feature rows of the earlier windows are mapped onto @p names by name (NaN for a name the earlier pass lacks). The
    windows of the cross-run pass are marked RunWindow::transferred. The earlier windows of the precursors in @p take go
    to @p superseded (when given).

    @param[in,out] windows Windows of the cross-run pass; on return the merged windows
    @param[in,out] features Their feature rows (windows x names); on return the merged rows
    @param[in] names Feature names of the cross-run pass
    @param[in] old_windows Windows of the earlier pass
    @param[in] old_features Their feature rows (old_windows x old_names)
    @param[in] old_names Feature names of the earlier pass
    @param[in] take Per precursor 1 if it takes the cross-run result
    @param[out] superseded If not null: the earlier windows of the precursors in @p take (replaced)
  */
  void mergeTransferred(std::vector<RunWindow>& windows, std::vector<float>& features, const std::vector<std::string>& names,
                        const std::vector<RunWindow>& old_windows, const std::vector<float>& old_features,
                        const std::vector<std::string>& old_names, const std::vector<char>& take,
                        std::vector<RunWindow>* superseded = nullptr);

  /**
    @brief Run-to-run RT alignment from the confident hits of all runs: per precursor an expected apex RT in each run.

    Confident hits of a run: each precursor's best-scored window at run q <= CrossRunOptions::q, targets and decoys by
    the same rule. For each ordered run pair (s, r) with at least min_shared targets confident in both, an IsotonicMap
    from run s apex RT to run r apex RT is fitted on those targets, cross-fitted: the map that predicts a precursor is
    fitted without its fold (AnalysisLibrary::Precursor::rt_fold). The run's own apex never enters its own centre.

    A pair whose shared targets' areas have a Spearman correlation below min_correlation gives no map: the runs differ
    in content (a dilution keeps the ranks, another sample does not), so a precursor confident there need not be here.

    The centre of a precursor (target or decoy) confident in at least one other run is the weighted median of its mapped
    apex RTs, with weight 1 / max(MAD_sr, 0.1 s)^2 (MAD_sr: cross-fitted residual MAD of the map, a run similarity).
    A pair member without its own centre gets its partner's centre and window, so the pair competes in one RT range.
    Decoys are transferred like targets: a false target hit often comes from a signal that is in every run, and a
    confident decoy hit is the same kind of chance match. So when both members have their own centre, each keeps it: a
    decoy is searched where it recurs, as a false target is.

    Window: per source-count bin (CrossRunRT::BIN_LOW), the CrossRunOptions::quantile of |apex - centre| over the targets
    confident in this run, plus the median FWHM of the run's confident targets (the peak must fit). A bin with fewer than
    min_bin residuals uses the quantile over all residuals. A run with fewer than min_shared residuals gets no centres.
  */
  class CrossRunAligner
  {
  public:
    /**
      @brief Collects the confident hits of every run.

      @param[in] lib The analysis library (kept by reference: it must outlive the aligner)
      @param[in] runs The first results of all runs, nullptr for a failed run (skipped)
      @param[in] options Settings

      @throws std::invalid_argument if CrossRunOptions::quantile is not in [0, 1]
    */
    CrossRunAligner(const AnalysisLibrary& lib, const std::vector<const RunResult*>& runs, CrossRunOptions options = {});
    /**
      @brief Centres and windows of one run.

      @param[in] r Index of the run in the runs given to the constructor
      @return Per-precursor centres and windows; no centres without another run or with too few residuals
    */
    CrossRunRT forRun(std::size_t r) const;

  private:
    struct Hit
    {
      std::uint32_t precursor = 0;
      double apex = 0.0;
      double fwhm = 0.0;
      double area = 0.0;
    };
    const AnalysisLibrary& lib_;
    CrossRunOptions options_;
    std::vector<std::vector<Hit>> hits_;  ///< Per run, by precursor index.
  };
}
