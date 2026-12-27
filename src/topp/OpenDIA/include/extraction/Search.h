// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/INTERFACES/IMSDataConsumer.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/KERNEL/MSSpectrum.h>

#include <extraction/PeakPicker.h>

#include <cstddef>
#include <array>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <span>
#include <type_traits>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace OpenMS::OpenDIA
{
  struct TransitionQuery
  {
    std::string_view precursor_id;
    double precursor_mz = 0.0;
    double fragment_mz = 0.0;
    double library_rt = 0.0;
    bool has_library_rt = false;
    /// Library precursor mobility in inverse reduced mobility (1/K0).
    double precursor_im = 0.0;
    bool has_precursor_im = false;
    bool is_decoy = false;
    int charge = 0;  ///< Precursor charge for the MS1 isotope queries (0 = no MS1 queries).
    /// Half width of this precursor's RT window around library_rt (seconds). 0: SearchOptions::rt_window_seconds.
    double rt_window_seconds = 0.0;
  };

  /// One precursor of a SearchLibrary.
  struct SearchPrecursor
  {
    double precursor_mz = 0.0;
    double library_rt = 0.0;
    bool has_library_rt = false;
    /// Library precursor mobility in inverse reduced mobility (1/K0).
    double precursor_im = 0.0;
    bool has_precursor_im = false;
    bool is_decoy = false;
    int charge = 0;  ///< Precursor charge for the MS1 isotope queries (0 = no MS1 queries).
    std::uint32_t key = 0;  ///< Caller value, returned by StreamSearch::precursorKey (for example a library index).
    /// Half width of this precursor's RT window around library_rt (seconds). 0: SearchOptions::rt_window_seconds.
    double rt_window_seconds = 0.0;
  };

  /// Search input grouped by precursor: the fragments of precursor p are fragment_mz[fragment_offsets[p],
  /// fragment_offsets[p + 1]), m/z ascending. Every precursor has at least one fragment.
  struct SearchLibrary
  {
    std::vector<SearchPrecursor> precursors;
    std::vector<std::size_t> fragment_offsets{0};
    std::vector<double> fragment_mz;
  };

  /// Peak summary used by the regular search and the first FASTA survey stage.
  struct SearchPeak
  {
    std::uint32_t precursor = 0;    ///< Index of the precursor in the StreamSearch order (SearchLibrary order, or first appearance).
    std::uint16_t peak_rank = 0;
    std::uint16_t peaks_in_window = 0;
    double rt_start = 0.0;
    double rt_apex = 0.0;
    double rt_end = 0.0;
    double area = 0.0;
    double apex_intensity = 0.0;
    std::uint32_t transition_support = 0;
    std::uint32_t matched_scans = 0;
    double apex_rt_error_seconds = 0.0; ///< apex - (calibrated) library RT; 0 without a library RT.
    double fwhm_seconds = 0.0;
    double coelution = 0.0;
  };

  /// A picked peak with the additional evidence used by the second FASTA survey stage.
  struct SearchCandidate : SearchPeak
  {
    /// Per search fragment slot (ascending fragment m/z), the largest value at the apex scan or next to it,
    /// and the sum over the peak. Slots past 12 are not kept.
    std::array<float, 12> fragment_apex{};
    std::array<float, 12> fragment_area{};
    /// Intensity-weighted mean fragment 1/K0 minus the query 1/K0 at the apex scan or next to it (NaN: none).
    float im_error = std::numeric_limits<float>::quiet_NaN();
    /// MS1 evidence (SearchOptions::ms1_evidence): isotope M0..M2 sums over the peak, M0 at the MS1 scan
    /// nearest the apex, the Pearson correlation of the M0 trace with the summed fragment trace (NaN under 3 scans).
    std::array<float, 3> ms1_area{};
    float ms1_apex = 0.0f;
    float ms1_correlation = std::numeric_limits<float>::quiet_NaN();
    std::uint16_t ms1_scans = 0;
  };

  struct SearchOptions
  {
    double fragment_tolerance_da = 0.02;
    /// When > 0, the fragment half width is this many ppm of each fragment m/z, replacing fragment_tolerance_da.
    double fragment_tolerance_ppm = 0.0;
    double ion_mobility_tolerance_vssc = 0.03;
    /// Half width of each precursor's RT window around its (calibrated) library RT; must be > 0. Precursors
    /// without a library RT are searched over the whole run.
    double rt_window_seconds = 0.0;
    /// Peaks with fewer supporting fragments (signal at or next to the apex) are not reported.
    std::size_t min_transitions = 1;
    /// Treat a spectrum ion-mobility array with a non-CCS unit as 1/K0 (VSSC).
    /// For mzML files whose unitless "Ion Mobility" array actually stores 1/K0.
    bool ion_mobility_array_as_vssc = false;
    /// Also match the M0..M2 precursor isotopes in MS1 spectra (needs TransitionQuery::charge).
    /// The isotopes use 3 of the 65535 trace slots of a precursor, so a precursor then has at most 65532 fragments.
    bool ms1_evidence = false;
    double ms1_tolerance_ppm = 20.0;
    double ms1_offset_ppm = 0.0;
    /// Peak picker settings.
    XicPickerOptions picker;
    /// Also compute per-fragment apex and area and the apex mobility error. MS1 evidence always includes these.
    bool fragment_evidence = true;
  };

  /**
    @brief Stream DIA spectra and find the elution peaks of every library precursor.

    MS2 spectra are packed into bounded m/z-sorted batches by isolation-window lane. Precursors are grouped into
    blocks of nearby library RT; for each scan only the blocks whose RT window contains it are matched, in parallel,
    and every open precursor stores, for each fragment, the summed intensity of the points in its m/z and 1/K0 window. Once the stream has passed a precursor's
    RT window, its native-scan fragment traces (every scan that isolated it, zeros where nothing matched) are picked
    with pickXicPeaks, the peaks are kept as SearchCandidate and the buffer is released. Candidates are kept in order
    of RT-window end, independent of the thread count.
  */
  class StreamSearch final : public Interfaces::IMSDataConsumer
  {
  public:
    /// Precursors are numbered by first appearance. Queries with an empty id or a non-positive m/z are skipped.
    /// @throws Exception::InvalidParameter for non-positive tolerances or RT window, or a library without fragments
    /// @throws Exception::InvalidValue if transitions of one precursor disagree on the decoy label
    StreamSearch(std::vector<TransitionQuery> queries, SearchOptions options);
    /// Called once per precursor with peaks, on the consuming thread in candidate order. The key is
    /// SearchPrecursor::key. The span is valid only for the duration of the call.
    using CandidateSink = std::function<void(std::uint32_t, std::span<const SearchCandidate>)>;

    /// Precursors are numbered in library order. With a sink, deliver peaks as they close and leave candidates() empty.
    /// @throws Exception::InvalidParameter for non-positive tolerances or RT window, an empty library, a precursor
    /// without fragments, a non-positive m/z or fragments out of m/z order
    StreamSearch(SearchLibrary library, SearchOptions options, CandidateSink sink = {});

    void consumeSpectrum(MSSpectrum& spectrum) override;
    void consumeChromatogram(MSChromatogram&) override;
    void setExpectedSize(std::size_t, std::size_t) override;
    void setExperimentalSettings(const ExperimentalSettings&) override;

    /// Pick every precursor still open at end of input.
    void finish();

    /// Found candidates, in order of RT-window end.
    const std::vector<SearchCandidate>& candidates() const { return kept_; }
    /// Moves the found candidates out (candidates() is empty afterwards).
    std::vector<SearchCandidate> takeCandidates() { return std::move(kept_); }
    /// Wall seconds of the search steps so far, as " points_s=.. match_s=.. merge_s=.. pick_s=..": copying the peaks,
    /// sorting each scan by m/z, matching the fragments, storing the matches, picking the peaks.
    std::string timing() const;
    std::size_t precursorCount() const { return candidates_.size(); }
    /// SearchPrecursor::key of precursor @p p (SearchCandidate::precursor). From TransitionQuery input: @p p.
    std::uint32_t precursorKey(std::size_t p) const { return candidates_[p].key; }
    /// Precursor id of @p p; only for a search built from TransitionQuery (empty otherwise).
    const std::string& precursorId(std::size_t p) const;

  private:
    struct Candidate
    {
      double precursor_mz = 0.0;
      double library_rt = 0.0;
      double rt_window = 0.0;  ///< RT window half width (seconds).
      double precursor_im = 0.0;
      std::uint32_t key = 0;
      int charge = 0;
      bool has_library_rt = false;
      bool has_precursor_im = false;
    };

    /// Shared by all fragments of a precursor in one chunk.
    struct LaneMember
    {
      double first_rt, last_rt;
      double im;  ///< 0 without a mobility constraint.
      std::uint32_t candidate;
    };

    /// A query reads the member only if a scan point falls inside its m/z window.
    struct LaneQuery
    {
      double low_mz = 0.0;
      double high_mz = 0.0;
      std::uint16_t member = 0;
      std::uint16_t slot = 0;
    };

    /// One matched fragment intensity (the sum of the points of the scan in the m/z and 1/K0 window).
    struct Entry
    {
      std::uint32_t cell = 0;
      std::uint16_t slot = 0;
      std::int16_t im_offset = INT16_MIN;  ///< Intensity-weighted mean point 1/K0 minus query 1/K0, in 1e-4 (INT16_MIN: none).
      float intensity = 0.0f;
    };

    /// A match found by a worker, appended in cell order to entries_.
    struct Match
    {
      std::uint32_t candidate = 0;
      Entry entry;
    };

    /// CANDIDATES_PER_CHUNK candidates of one lane, adjacent in library RT: the unit of parallel matching.
    struct Chunk
    {
      double first_rt = 0.0;  ///< Earliest RT at which a candidate of the chunk is open (conservative).
      double last_rt = 0.0;   ///< Latest such RT.
      /// Timed chunks: max of last_rt over this and all earlier timed chunks, min of first_rt over this and all later
      /// timed chunks. Both are nondecreasing in chunk order, also when the members' RT windows differ.
      double reach_last_rt = 0.0, reach_first_rt = 0.0;
      std::vector<LaneMember> members;
      std::vector<LaneQuery> queries; ///< low_mz ascending.
    };

    /// Trivial, so a resize of grid_points_ does not write the points before the parallel copy does.
    struct GridPoint
    {
      double mz;
      Peak1D::IntensityType intensity;  ///< Keep the input precision. Accumulate in double.
      float ion_mobility;  ///< -1: none.
    };

    /// Allocator that default-initializes (no write for trivial types) instead of value-initializing.
    template<class T>
    struct DefaultInitAllocator : std::allocator<T>
    {
      template<class U> struct rebind { using other = DefaultInitAllocator<U>; };
      DefaultInitAllocator() = default;
      template<class U> DefaultInitAllocator(const DefaultInitAllocator<U>&) noexcept {}
      template<class U> void construct(U* p) noexcept(std::is_nothrow_default_constructible_v<U>) { ::new (static_cast<void*>(p)) U; }
      template<class U, class... Args> void construct(U* p, Args&&... args) { ::new (static_cast<void*>(p)) U(std::forward<Args>(args)...); }
    };

    struct GridCell
    {
      double rt = 0.0;
      double scalar_im = 0.0;
      std::size_t lane = 0;
      std::uint32_t id = 0;
      std::size_t point_begin = 0;
      std::size_t point_end = 0;
      bool has_per_peak_im = false;
      bool has_scalar_im = false;
    };

    struct GridLane
    {
      std::vector<std::pair<double, double>> isolation_windows;
      /// Chunks of candidates with a library RT (by RT), then the others.
      std::vector<Chunk> chunks;
      std::size_t timed_chunks = 0;
      std::vector<double> cell_rts;          ///< RT of every cell of the lane, acquisition order.
      std::vector<std::uint32_t> cell_ids;   ///< Global id of every cell of the lane.
    };

    static constexpr std::size_t CANDIDATES_PER_CHUNK = 256;
    static_assert(CANDIDATES_PER_CHUNK - 1 <= UINT16_MAX);
    static constexpr std::size_t MAX_BATCH_CELLS = 32;
    static constexpr std::size_t MAX_BATCH_POINTS = 1'000'000;

    void init_(SearchLibrary library);
    void consumeSpectrum_(const MSSpectrum& spectrum);
    /// @p ms1: the MS1 lane (every candidate, isotope queries at slots fragments + 0..2; candidate_lanes_ unchanged).
    void prepareLane_(GridLane& lane, std::uint32_t lane_index, bool ms1 = false);
    void flushBatch_();
    void matchIndependentChunks_();
    void matchSharedChunks_();
    void matchChunk_(const GridCell& cell, const Chunk& chunk, std::vector<Match>& matches) const;
    /// Picks close_order_[close_cursor_, end).
    void closeCandidates_(std::size_t end);
    /// Picks one candidate and appends its peaks to @p kept.
    void pickCandidate_(std::size_t candidate_index, std::vector<float>& matrix, std::vector<double>& scratch,
                        std::vector<SearchCandidate>& kept) const;
    /// Scans (global cell id, RT) of every lane isolating the candidate inside its RT window, by cell id.
    std::vector<std::pair<std::uint32_t, double>> candidateCells_(std::size_t candidate_index) const;
    double halfWidth_(double mz) const;

    SearchOptions options_;
    CandidateSink sink_;
    std::vector<Candidate> candidates_;
    std::vector<std::string> ids_;  ///< TransitionQuery input only: id by candidate.
    /// Fragments of candidate c: fragment_mz_[candidate_query_offsets_[c], candidate_query_offsets_[c + 1]), m/z
    /// ascending; the position within the candidate is the trace column (slot).
    std::vector<double> fragment_mz_;
    std::vector<std::size_t> candidate_query_offsets_;
    std::vector<std::size_t> candidates_by_mz_;
    std::vector<GridCell> batch_cells_;
    std::vector<std::pair<std::size_t, std::size_t>> units_;  ///< (batch cell, lane chunk) work units of a batch.
    std::vector<std::vector<Match>> unit_matches_;  ///< Per unit, grouped by merge bucket (blocks of adjacent candidates).
    std::vector<std::vector<std::uint32_t>> unit_bucket_begin_;  ///< Per unit, start of every bucket in unit_matches_ (buckets + 1).
    std::vector<GridPoint, DefaultInitAllocator<GridPoint>> grid_points_;
    std::vector<GridLane> grid_lanes_;
    std::map<std::vector<std::pair<double, double>>, std::size_t> lane_indices_;
    std::vector<std::vector<Entry>> entries_;
    std::vector<std::vector<std::uint32_t>> candidate_lanes_;
    std::vector<std::size_t> close_order_;  ///< Candidates by RT-window end; no library RT last.
    std::size_t close_cursor_ = 0;
    double last_consumed_rt_ = -std::numeric_limits<double>::infinity();
    std::size_t ms1_lane_ = SIZE_MAX;  ///< Index of the MS1 lane in grid_lanes_, SIZE_MAX before the first MS1 spectrum.
    std::uint32_t next_cell_id_ = 0;
    bool shared_precursors_ = false;  ///< A precursor may receive matches from more than one lane.
    bool finished_ = false;
    std::vector<std::vector<SearchCandidate>> picked_;  ///< Reused staging buffers, in closing order.
    std::vector<SearchCandidate> kept_;
    double lanes_s_ = 0.0, points_s_ = 0.0, sort_s_ = 0.0, match_s_ = 0.0, merge_s_ = 0.0, pick_s_ = 0.0;
  };
}
