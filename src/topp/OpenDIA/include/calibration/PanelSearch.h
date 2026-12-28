// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <calibration/Calibration.h>

#include <OpenMS/INTERFACES/IMSDataConsumer.h>
#include <OpenMS/KERNEL/MSSpectrum.h>

#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <utility>
#include <vector>

namespace OpenMS::OpenDIA
{
  /**
    @brief Spectrum-centric search of a run for its candidate (target, decoy) pairs, without calibration or with the
    run's RT windows and fragment m/z offset (calibrate()).

    Every MS2 spectrum is split into pseudo-spectra: one per isolation window, and with ion mobility (diaPASEF) only the
    peaks inside the window's mobility range, in overlapping mobility slices of 2 x im_slice at a step of im_slice.
    Peaks whose match windows overlap form a cluster; with a 1/K0 value per peak, clusters of one peak (single ion
    events) are dropped. Optionally only the most intense clusters of a pseudo-spectrum are kept.
    Per isolation window, an index of the fragments of each member (target and decoy) whose precursor m/z is inside the
    window; every pseudo-spectrum is matched once against the index of its window. Per member and pseudo-spectrum,
    k = matched fragments within @p search_ppm (each fragment counted once), n = the member's fragments inside the m/z
    range of the pseudo-spectrum, and the score
    -log10 P(X >= k) for X ~ Binomial(n, p), with p the chance that a fragment matches some peak (the m/z share of the
    pseudo-spectrum covered by the match windows of its peaks). The score counts if k >= MIN_MATCHES. A member keeps
    its best score over the run (score()), and its best score over the pseudo-spectra where it scores highest of all
    members (top score, for panel()). The binomial score does not grow with the number of fragments or the peak
    density, so all theoretical fragments of a member can be searched.

    Uses: the calibration panel of a run whose library panel fails (panel(): the pairs ranked by the larger score of
    target and decoy, so both are chosen alike and the paired target-decoy competition of the calibration stays fair),
    and the FASTA library prefilter (score()).

    Spectra are matched in batches on @p threads threads; call finish() after the last spectrum. Spectra may arrive in
    any order.
  */
  class PanelSearch final : public Interfaces::IMSDataConsumer
  {
  public:
    using Pairs = std::vector<std::pair<std::uint32_t, std::uint32_t>>;
    /// Fills the precursor m/z, the library 1/K0 (negative if none) and the fragment m/z of a precursor; false if it has
    /// no fragments. Called on several threads.
    using Fragments = std::function<bool(std::uint32_t, double&, double&, std::vector<double>&)>;

    /// Matched fragments a member needs in one pseudo-spectrum to be scored.
    static constexpr std::size_t MIN_MATCHES = 3;
    /// Fragments of a member used by the search (the first ones given).
    static constexpr std::size_t MAX_FRAGMENTS = 128;

    /**
      @param[in] pairs Candidate (target, decoy) precursor index pairs.
      @param[in] fragments The fragments of a precursor (at most MAX_FRAGMENTS are used).
      @param[in] search_ppm Fragment match half width (uncalibrated).
      @param[in] im_slice Mobility slice step in 1/K0 (0: no slices; spectra without mobility are not sliced).
      @param[in] im_tolerance 1/K0 half width around the library mobility: a mobility slice is matched only against the
      members whose library 1/K0 is within this of the slice (to the step of im_slice). 0, no im_slice or no library
      1/K0: all members of the window.
      @param[in] threads Threads of the fragment build and the matching.
      @param[in] max_clusters Peak clusters kept per pseudo-spectrum: the most intense (summed peak intensity). 0: all.
      @param[in] im_array_as_vssc Treat a non-CCS ion-mobility array as 1/K0 when true.
      @throws std::invalid_argument If @p search_ppm is not positive, @p im_slice is not finite or negative, @p im_tolerance
      is negative, or there are too many pairs.
    */
    PanelSearch(Pairs pairs, const Fragments& fragments, double search_ppm, double im_slice = 0.0, double im_tolerance = 0.0,
                int threads = 1, std::size_t max_clusters = 0, bool im_array_as_vssc = false);

    void consumeSpectrum(MSSpectrum& spectrum) override;
    void consumeChromatogram(MSChromatogram&) override {}
    void setExpectedSize(std::size_t, std::size_t) override {}
    void setExperimentalSettings(const ExperimentalSettings&) override {}

    /**
      @brief Calibrated search: each member is scored only in the spectra inside its RT window, and the peak m/z are
      corrected by the fragment m/z offset of the run. Call before the first spectrum.
      @param[in] rt_lower Per member (2 x pair + side): lowest spectrum RT (s) that scores it.
      @param[in] rt_upper Per member: highest spectrum RT (s) that scores it.
      @param[in] ms2_offset_ppm Run fragment m/z = library m/z x (1 + offset x 1e-6); the peaks are divided by that factor.
      @throws std::invalid_argument If a window vector does not have one value per member.
    */
    void calibrate(std::vector<float> rt_lower, std::vector<float> rt_upper, double ms2_offset_ppm);

    /// Calibrated search: RT (s) of the spectrum of the best score of the target (@p side 0) or decoy (@p side 1) of
    /// pair @p pair (the larger RT on equal scores); NaN if none or without calibrate().
    float bestRT(std::size_t pair, std::size_t side) const;

    /// Matches the spectra still in the batch. Call after the last spectrum and before the results.
    void finish();

    const Pairs& pairs() const { return pairs_; }

    /// Best score of the target (@p side 0) or decoy (@p side 1) of pair @p pair; -infinity if none.
    float score(std::size_t pair, std::size_t side) const { return best_[2 * pair + side]; }

    /// -log10 P(X >= k) for X ~ Binomial(n, p) (p is rounded to one of 512 log-spaced values in [1e-7, 0.5]).
    static float binomialScore(std::size_t n, std::size_t k, double p);

    /// The (at most) @p count pairs with the highest max(target, decoy) top score, in the order of the input pairs.
    /// Pairs without a top score are not chosen. Ties: the earlier pair.
    Pairs panel(std::size_t count) const;

    /// Pairs with at least one member with a top score.
    std::size_t scoredPairs() const;

    /// Work of the search so far (for the log).
    struct Stats
    {
      std::uint64_t windows = 0, pseudo_spectra = 0, clusters = 0;
      std::uint64_t index_entries = 0, bands = 0;  ///< Fragment entries and library 1/K0 bands of the window indexes
      std::uint64_t entries = 0;  ///< Index entries within a cluster's match range
      std::uint64_t members = 0;  ///< Members with a match, summed over the pseudo-spectra
      double split_seconds = 0.0, index_seconds = 0.0, match_seconds = 0.0;
    };
    const Stats& stats() const { return stats_; }

  private:
    /// Fragment index of the window members of one library 1/K0 band: fragment m/z ascending, each with its window
    /// member and fragment slot.
    struct Band
    {
      long key = ANY_BAND;                 ///< floor(library 1/K0 / im_slice), ANY_BAND: all members without a band
      std::vector<float> mz;
      std::vector<std::uint32_t> entry;    ///< window member << SLOT_BITS | fragment slot
      double base = 0.0;                   ///< Lowest fragment m/z
      std::vector<std::uint32_t> bucket;   ///< First entry at or above base + b x BUCKET_DA
    };
    /// Index of one isolation window.
    struct Window
    {
      std::vector<std::uint32_t> members;  ///< window member -> member (2 x pair + side)
      std::vector<Band> bands;             ///< Ascending key, non-empty only
    };
    static constexpr long ANY_BAND = std::numeric_limits<long>::min();
    static constexpr std::uint32_t SLOT_BITS = 7;  // MAX_FRAGMENTS
    static constexpr std::size_t BATCH = 1024;  ///< Spectra matched together
    static constexpr double BUCKET_DA = 0.05;   ///< m/z width of the index buckets (the match scan starts at the bucket)

    void build_(Window& window, double lower, double upper) const;

    Pairs pairs_;
    std::vector<std::pair<double, std::uint32_t>> by_mz_;  ///< (precursor m/z, member), ascending
    std::vector<std::uint64_t> offset_;                    ///< Per member: its fragments are fragment_mz_[offset_[m], offset_[m + 1])
    std::vector<float> fragment_mz_;                       ///< Per member ascending
    std::map<std::pair<double, double>, Window> windows_;
    double search_ppm_;
    double im_slice_;
    double im_tolerance_;
    std::vector<float> rt_lower_, rt_upper_;  ///< Per member RT window (calibrate()); empty: every spectrum
    double mz_factor_ = 1.0;                  ///< Peak m/z are divided by this (calibrate())
    std::vector<float> member_im_;  ///< Per member: library 1/K0, negative if none
    int threads_ = 1;
    std::size_t max_clusters_ = 0;
    bool im_array_as_vssc_ = false;
    /// A pseudo-spectrum waiting in the batch: its isolation window, peak clusters and match chance.
    struct Pending
    {
      std::pair<double, double> window;
      double rt = 0.0;  ///< Spectrum RT (s)
      std::vector<double> lo, hi;  ///< Per cluster of peaks with overlapping match windows: the matching m/z range, ascending
      double low = 0.0, high = 0.0;  ///< m/z range of the peaks, widened by the match half width
      /// 1/K0 range of the mobility slice (all mobilities without one).
      double im_lower = -std::numeric_limits<double>::infinity(), im_upper = std::numeric_limits<double>::infinity();
      double p = 0.0;
    };
    std::vector<Pending> batch_;
    /// One isolation window of a spectrum and its mobility range (all mobilities without one).
    struct Region
    {
      std::pair<double, double> window;
      double im_lower = -std::numeric_limits<double>::infinity(), im_upper = std::numeric_limits<double>::infinity();
    };
    /// A spectrum waiting in the batch: its windows and usable peaks (1/K0 per peak or a scalar value).
    struct Raw
    {
      double rt = 0.0;
      std::vector<Region> regions;
      std::vector<double> mz;
      std::vector<float> intensity;
      std::vector<float> im;
      bool profile = false;
      bool per_peak_im = false;
    };
    std::vector<Raw> raw_;
    /// The pseudo-spectra of @p raw (per window and mobility slice) into @p out.
    void split_(const Raw& raw, std::vector<Pending>& out) const;
    std::vector<float> best_;      ///< Per member: best score, -inf if none
    std::vector<float> best_top_;  ///< Per member: best score where it is the top member, -inf if none
    /// Calibrated: per member the best score (high 32 bits, an order-preserving float key) and its spectrum
    /// RT (low 32 bits), 0 if none.
    std::vector<std::uint64_t> best_at_;
    Stats stats_;
  };
}
