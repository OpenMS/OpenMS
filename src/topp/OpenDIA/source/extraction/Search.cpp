// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <extraction/Search.h>
#include <extraction/ParallelSort.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/KERNEL/MSChromatogram.h>
#include <OpenMS/METADATA/Precursor.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <utility>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace OpenMS::OpenDIA
{
  namespace
  {
    struct PrecursorKeyHash
    {
      std::size_t operator()(const std::pair<std::string_view, double>& key) const
      {
        return std::hash<std::string_view>{}(key.first) ^ (std::hash<double>{}(key.second) * 0x9e3779b97f4a7c15ULL);
      }
    };

    /// MS1 isotope queries per precursor (M0..M2). They use the trace slots after the fragment slots.
    constexpr std::uint32_t MS1_ISOTOPES = 3;
    static_assert(std::tuple_size_v<decltype(SearchCandidate::ms1_area)> == MS1_ISOTOPES, "one MS1 area per isotope query");
  }

  namespace
  {
    void checkOptions(const SearchOptions& options)
    {
      const XicPickerOptions& picker = options.picker;
      if (!std::isfinite(options.fragment_tolerance_da) || !(options.fragment_tolerance_da > 0.0) ||
          !std::isfinite(options.fragment_tolerance_ppm) || options.fragment_tolerance_ppm < 0.0 ||
          !std::isfinite(options.ion_mobility_tolerance_vssc) || !(options.ion_mobility_tolerance_vssc > 0.0) ||
          !std::isfinite(options.rt_window_seconds) || !(options.rt_window_seconds > 0.0) || options.min_transitions == 0 ||
          (options.ms1_evidence && (!std::isfinite(options.ms1_tolerance_ppm) || !(options.ms1_tolerance_ppm > 0.0))) ||
          !std::isfinite(picker.valley_fraction) || !(picker.valley_fraction > 0.0) || picker.valley_fraction > 1.0 ||
          !std::isfinite(picker.boundary_fraction) || picker.boundary_fraction < 0.0 || !(picker.boundary_fraction < 1.0) ||
          picker.max_peaks == 0 || !std::isfinite(picker.boundary_half_widths) || picker.boundary_half_widths < 0.0)
      {
        throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                          "Search tolerances, the RT window and the minimum transition count must be positive.");
      }
    }
  }

  StreamSearch::StreamSearch(std::vector<TransitionQuery> queries, SearchOptions options) :
    options_(options)
  {
    checkOptions(options_);
    // Group the queries by precursor; precursors are numbered by first appearance.
    std::unordered_map<std::pair<std::string_view, double>, std::size_t, PrecursorKeyHash> candidate_indices;
    candidate_indices.reserve(queries.size() / 4 + 1);
    SearchLibrary library;
    std::vector<std::pair<std::size_t, double>> fragments;  // (precursor, fragment m/z), input order
    fragments.reserve(queries.size());
    std::string_view last_id;
    double last_mz = 0.0;
    std::size_t last_index = SIZE_MAX;
    for (auto& query : queries)
    {
      if (query.precursor_id.empty() || !std::isfinite(query.precursor_mz) || !(query.precursor_mz > 0.0) ||
          !std::isfinite(query.fragment_mz) || !(query.fragment_mz > 0.0))
      {
        continue;
      }
      // Queries of one precursor usually come together: skip the hash lookup for a repeat of the previous key.
      bool inserted = false;
      std::size_t candidate_index = last_index;
      if (last_index == SIZE_MAX || query.precursor_mz != last_mz || query.precursor_id != last_id)
      {
        const auto [candidate_it, was_inserted] = candidate_indices.try_emplace({query.precursor_id, query.precursor_mz}, library.precursors.size());
        candidate_index = candidate_it->second;
        inserted = was_inserted;
        last_id = query.precursor_id;
        last_mz = query.precursor_mz;
        last_index = candidate_index;
      }
      if (inserted)
      {
        SearchPrecursor precursor;
        precursor.precursor_mz = query.precursor_mz;
        precursor.library_rt = query.library_rt;
        precursor.has_library_rt = query.has_library_rt;
        precursor.precursor_im = query.precursor_im;
        precursor.has_precursor_im = query.has_precursor_im;
        precursor.is_decoy = query.is_decoy;
        precursor.charge = query.charge;
        precursor.key = static_cast<std::uint32_t>(candidate_index);
        precursor.rt_window_seconds = query.rt_window_seconds;
        library.precursors.push_back(precursor);
        ids_.emplace_back(query.precursor_id);
      }
      else if (library.precursors[candidate_index].is_decoy != query.is_decoy)
      {
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                      "Transitions grouped under one precursor have inconsistent target/decoy labels.",
                                      ids_[candidate_index]);
      }
      fragments.emplace_back(candidate_index, query.fragment_mz);
    }
    if (fragments.empty())
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                        "The transition library contains no usable fragment queries.");
    }
    // Each precursor's fragments, m/z ascending (ties in input order).
    library.fragment_offsets.assign(library.precursors.size() + 1, 0);
    for (const auto& fragment : fragments) ++library.fragment_offsets[fragment.first + 1];
    std::partial_sum(library.fragment_offsets.begin(), library.fragment_offsets.end(), library.fragment_offsets.begin());
    library.fragment_mz.resize(fragments.size());
    {
      std::vector<std::size_t> next(library.fragment_offsets.begin(), library.fragment_offsets.end() - 1);
      for (const auto& fragment : fragments) library.fragment_mz[next[fragment.first]++] = fragment.second;
    }
    for (std::size_t c = 0; c < library.precursors.size(); ++c)
    {
      std::stable_sort(library.fragment_mz.begin() + static_cast<std::ptrdiff_t>(library.fragment_offsets[c]),
                       library.fragment_mz.begin() + static_cast<std::ptrdiff_t>(library.fragment_offsets[c + 1]));
    }
    init_(std::move(library));
  }

  StreamSearch::StreamSearch(SearchLibrary library, SearchOptions options, CandidateSink sink) :
    options_(options), sink_(std::move(sink))
  {
    checkOptions(options_);
    init_(std::move(library));
  }

  const std::string& StreamSearch::precursorId(std::size_t p) const
  {
    static const std::string none;
    return ids_.empty() ? none : ids_[candidates_[p].key];
  }

  void StreamSearch::init_(SearchLibrary library)
  {
    const std::size_t count = library.precursors.size();
    if (count == 0 || library.fragment_mz.empty())
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                        "The transition library contains no usable fragment queries.");
    }
    if (library.fragment_offsets.size() != count + 1 || library.fragment_offsets.front() != 0 ||
        library.fragment_offsets.back() != library.fragment_mz.size() || count > std::numeric_limits<std::uint32_t>::max())
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Search library offsets do not match its fragments.");
    }
    candidates_.resize(count);
    // Entry::slot (16 bit) numbers the fragment slots and, with MS1 evidence, the MS1 isotope slots after them.
    // A precursor has at most 65535 slots.
    const std::size_t ms1_slots = options_.ms1_evidence ? MS1_ISOTOPES : 0;
    const std::size_t max_fragments = std::numeric_limits<std::uint16_t>::max() - ms1_slots;
    bool valid = true;
    const auto signed_count = static_cast<std::ptrdiff_t>(count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 4096) reduction(&& : valid)
#endif
    for (std::ptrdiff_t c = 0; c < signed_count; ++c)
    {
      const SearchPrecursor& p = library.precursors[static_cast<std::size_t>(c)];
      const std::size_t first = library.fragment_offsets[static_cast<std::size_t>(c)], last = library.fragment_offsets[static_cast<std::size_t>(c) + 1];
      bool ok = last > first && last <= library.fragment_mz.size() && last - first <= max_fragments &&
                std::isfinite(p.precursor_mz) && p.precursor_mz > 0.0 && std::isfinite(p.rt_window_seconds) && p.rt_window_seconds >= 0.0;
      for (std::size_t f = first; ok && f < last; ++f)
      {
        const double mz = library.fragment_mz[f];
        ok = std::isfinite(mz) && mz > 0.0 && (f == first || library.fragment_mz[f - 1] <= mz);
      }
      valid = valid && ok;
      Candidate& candidate = candidates_[static_cast<std::size_t>(c)];
      candidate.key = p.key;
      candidate.precursor_mz = p.precursor_mz;
      candidate.library_rt = p.library_rt;
      candidate.has_library_rt = p.has_library_rt;
      candidate.rt_window = p.rt_window_seconds > 0.0 ? p.rt_window_seconds : options_.rt_window_seconds;
      candidate.precursor_im = p.precursor_im;
      candidate.has_precursor_im = p.has_precursor_im && std::isfinite(p.precursor_im) && p.precursor_im > 0.0;
      candidate.charge = p.charge;
    }
    if (!valid)
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                        "Every search precursor needs a positive m/z, a finite RT window >= 0 and 1 to " + std::to_string(max_fragments) +
                                          " positive fragment m/z in ascending order (65535 slots less " + std::to_string(ms1_slots) +
                                          " MS1 isotope slots).");
    }
    fragment_mz_ = std::move(library.fragment_mz);
    candidate_query_offsets_ = std::move(library.fragment_offsets);
    std::vector<SearchPrecursor>().swap(library.precursors);

    // By precursor m/z (std::sort of the indices: the same order as before the SearchLibrary input).
    {
      std::vector<std::pair<double, std::size_t>> by_mz(count);
      for (std::size_t c = 0; c < count; ++c) by_mz[c] = {candidates_[c].precursor_mz, c};
      std::sort(by_mz.begin(), by_mz.end(), [](const auto& lhs, const auto& rhs) { return lhs.first < rhs.first; });
      candidates_by_mz_.resize(count);
      for (std::size_t c = 0; c < count; ++c) candidates_by_mz_[c] = by_mz[c].second;
    }

    batch_cells_.reserve(MAX_BATCH_CELLS);
    grid_points_.reserve(65536);
    entries_.resize(count);
    candidate_lanes_.resize(count);
    // Close schedule: a candidate is complete once the stream has passed the end of its RT window (ties by index).
    {
      std::vector<std::pair<double, std::size_t>> by_end(count);
      for (std::size_t c = 0; c < count; ++c)
        by_end[c] = {candidates_[c].has_library_rt ? candidates_[c].library_rt + candidates_[c].rt_window : std::numeric_limits<double>::infinity(), c};
      parallelSort(by_end, [](const auto& lhs, const auto& rhs) { return lhs < rhs; });
      close_order_.resize(count);
      for (std::size_t c = 0; c < count; ++c) close_order_[c] = by_end[c].second;
    }
  }

  void StreamSearch::consumeSpectrum(MSSpectrum& spectrum)
  {
    if (!finished_)
    {
      consumeSpectrum_(spectrum);
    }
  }

  void StreamSearch::consumeChromatogram(MSChromatogram&)
  {
  }

  void StreamSearch::setExpectedSize(std::size_t, std::size_t)
  {
  }

  void StreamSearch::setExperimentalSettings(const ExperimentalSettings&)
  {
  }

  double StreamSearch::halfWidth_(double mz) const
  {
    return options_.fragment_tolerance_ppm > 0.0 ? mz * options_.fragment_tolerance_ppm * 1e-6 : options_.fragment_tolerance_da;
  }

  void StreamSearch::consumeSpectrum_(const MSSpectrum& spectrum)
  {
    const bool ms1 = options_.ms1_evidence && spectrum.getMSLevel() == 1;
    // An empty MS2 scan carries no match but is still a native trace point (a zero).
    if (!ms1 && (spectrum.getMSLevel() != 2 || spectrum.getPrecursors().empty()))
    {
      return;
    }
    const double rt = spectrum.getRT();
    if (!std::isfinite(rt))
    {
      return;
    }
    if (rt < last_consumed_rt_)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                    "Input spectra must be delivered in non-decreasing retention-time order.",
                                    std::to_string(rt));
    }
    last_consumed_rt_ = rt;

    std::vector<std::pair<double, double>> isolation_windows;
    for (const Precursor& precursor : spectrum.getPrecursors())
    {
      const double center = precursor.getMZ();
      const double lower_offset = precursor.getIsolationWindowLowerOffset();
      const double upper_offset = precursor.getIsolationWindowUpperOffset();
      if (!std::isfinite(center) || !(center > 0.0) || !std::isfinite(lower_offset) || lower_offset < 0.0 ||
          !std::isfinite(upper_offset) || upper_offset < 0.0 || lower_offset + upper_offset <= 0.0)
      {
        continue;
      }
      isolation_windows.emplace_back(center - lower_offset, center + upper_offset);
    }
    if (!ms1 && isolation_windows.empty())
    {
      return;
    }
    // Merge overlapping isolation windows so a candidate is counted once per scan.
    if (isolation_windows.size() > 1)
    {
      std::sort(isolation_windows.begin(), isolation_windows.end());
      std::size_t merged_count = 0;
      for (std::size_t i = 1; i < isolation_windows.size(); ++i)
      {
        if (isolation_windows[i].first <= isolation_windows[merged_count].second)
        {
          isolation_windows[merged_count].second = std::max(isolation_windows[merged_count].second, isolation_windows[i].second);
        }
        else
        {
          isolation_windows[++merged_count] = isolation_windows[i];
        }
      }
      isolation_windows.resize(merged_count + 1);
    }

    // Bruker TDF exposes one calibrated VSSC mobility value per peak. Other compatible OpenMS readers may expose a
    // scalar VSSC drift time per spectrum. Unsupported or missing units keep m/z-only matching.
    const DataArrays::FloatDataArray* im_values = nullptr;
    double scalar_im = 0.0;
    bool has_scalar_im = false;
    if (spectrum.containsIMData())
    {
      const auto [im_index, im_unit] = spectrum.getIMData();
      const auto& arrays = spectrum.getFloatDataArrays();
      if (im_index < arrays.size() && arrays[im_index].size() == spectrum.size() &&
          (im_unit == DriftTimeUnit::VSSC || (options_.ion_mobility_array_as_vssc && im_unit != DriftTimeUnit::CCS)))
      {
        im_values = &arrays[im_index];
      }
    }
    if (im_values == nullptr && spectrum.getDriftTime() != IMTypes::DRIFTTIME_NOT_SET &&
        spectrum.getDriftTimeUnit() == DriftTimeUnit::VSSC)
    {
      scalar_im = spectrum.getDriftTime();
      has_scalar_im = std::isfinite(scalar_im) && scalar_im > 0.0;
    }
    // TDF spectra commonly repeat one mobility value for every centroid: store it once per cell.
    bool uniform_per_peak_im = im_values != nullptr && !im_values->empty() && std::isfinite((*im_values)[0]) && (*im_values)[0] > 0.0f;
    if (uniform_per_peak_im)
    {
      const float first_im = (*im_values)[0];
      uniform_per_peak_im = std::all_of(im_values->begin(), im_values->end(), [first_im](float value) { return value == first_im; });
      if (uniform_per_peak_im)
      {
        scalar_im = first_im;
        has_scalar_im = true;
      }
    }

    std::size_t lane_index = ms1_lane_;
    if (ms1 && ms1_lane_ == SIZE_MAX)
    {
      const auto t_lane = std::chrono::steady_clock::now();
      lane_index = ms1_lane_ = grid_lanes_.size();
      grid_lanes_.push_back({{}, {}, 0, {}, {}});
      prepareLane_(grid_lanes_.back(), static_cast<std::uint32_t>(lane_index), true);
      lanes_s_ += std::chrono::duration<double>(std::chrono::steady_clock::now() - t_lane).count();
    }
    else if (!ms1)
    {
      const auto [lane_it, inserted] = lane_indices_.try_emplace(isolation_windows, grid_lanes_.size());
      lane_index = lane_it->second;
      if (inserted)
      {
        const auto t_lane = std::chrono::steady_clock::now();
        grid_lanes_.push_back({std::move(isolation_windows), {}, 0, {}, {}});
        prepareLane_(grid_lanes_.back(), static_cast<std::uint32_t>(lane_index));
        lanes_s_ += std::chrono::duration<double>(std::chrono::steady_clock::now() - t_lane).count();
      }
    }

    GridCell cell;
    cell.rt = rt;
    cell.scalar_im = scalar_im;
    cell.lane = lane_index;
    cell.has_per_peak_im = im_values != nullptr && !uniform_per_peak_im;
    cell.has_scalar_im = has_scalar_im;
    cell.id = next_cell_id_++;
    grid_lanes_[lane_index].cell_rts.push_back(rt);
    grid_lanes_[lane_index].cell_ids.push_back(cell.id);

    // Pack m/z-sorted cells into a bounded batch so one worker team handles several scans.
    if (!batch_cells_.empty() && (batch_cells_.size() >= MAX_BATCH_CELLS || grid_points_.size() >= MAX_BATCH_POINTS))
    {
      flushBatch_();
    }
    const auto t_points = std::chrono::steady_clock::now();
    cell.point_begin = grid_points_.size();
    // Copy in parallel by peak index (a diaPASEF frame has millions of points), then drop the rare unusable points.
    {
      const std::size_t count = spectrum.size();
      if (grid_points_.capacity() < cell.point_begin + count) grid_points_.reserve(std::max(2 * grid_points_.capacity(), cell.point_begin + count));
      grid_points_.resize(cell.point_begin + count);
      GridPoint* out = grid_points_.data() + cell.point_begin;
      const bool per_peak_im = cell.has_per_peak_im;
      std::size_t unusable = 0;
      const auto signed_count = static_cast<std::ptrdiff_t>(count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+ : unusable) if(count >= 65536)
#endif
      for (std::ptrdiff_t i = 0; i < signed_count; ++i)
      {
        const auto& peak = spectrum[static_cast<std::size_t>(i)];
        const double peak_mz = peak.getMZ();
        const auto peak_intensity = peak.getIntensity();
        const float peak_im = per_peak_im ? (*im_values)[static_cast<std::size_t>(i)] : -1.0f;
        out[i] = {peak_mz, peak_intensity, peak_im};
        if (!std::isfinite(peak_mz) || peak_mz < 0.0 || !std::isfinite(peak_intensity)) ++unusable;
      }
      if (unusable > 0)
      {
        const auto end = std::remove_if(grid_points_.begin() + static_cast<std::ptrdiff_t>(cell.point_begin), grid_points_.end(), [](const GridPoint& p)
        {
          return !std::isfinite(p.mz) || p.mz < 0.0 || !std::isfinite(p.intensity);
        });
        grid_points_.erase(end, grid_points_.end());
      }
    }
    cell.point_end = grid_points_.size();
    points_s_ += std::chrono::duration<double>(std::chrono::steady_clock::now() - t_points).count();
    // The points are sorted by m/z per cell in flushBatch_, cells in parallel.
    batch_cells_.push_back(cell);
    if (batch_cells_.size() >= MAX_BATCH_CELLS || grid_points_.size() >= MAX_BATCH_POINTS)
    {
      flushBatch_();
    }
  }

  void StreamSearch::prepareLane_(GridLane& lane, std::uint32_t lane_index, bool ms1)
  {
    // The lane's candidates (precursor m/z inside an isolation window, inclusive), by library RT.
    std::vector<std::size_t> members;
    if (ms1)
    {
      for (std::size_t c = 0; c < candidates_.size(); ++c)
        if (candidates_[c].charge > 0) members.push_back(c);
    }
    for (const auto& [low_mz, high_mz] : lane.isolation_windows)
    {
      auto candidate = std::lower_bound(candidates_by_mz_.begin(), candidates_by_mz_.end(), low_mz,
                                        [this](std::size_t index, double mz) { return candidates_[index].precursor_mz < mz; });
      for (; candidate != candidates_by_mz_.end() && candidates_[*candidate].precursor_mz <= high_mz; ++candidate)
      {
        members.push_back(*candidate);
        if (!candidate_lanes_[*candidate].empty()) shared_precursors_ = true;
        candidate_lanes_[*candidate].push_back(lane_index);
      }
    }
    // Timed candidates by library RT, then the untimed ones; ties keep the member order.
    {
      std::vector<std::tuple<bool, double, std::size_t>> order(members.size());  // (untimed, RT, member position)
      for (std::size_t m = 0; m < members.size(); ++m)
      {
        const Candidate& candidate = candidates_[members[m]];
        order[m] = {!candidate.has_library_rt, candidate.has_library_rt ? candidate.library_rt : 0.0, m};
      }
      parallelSort(order, [](const auto& lhs, const auto& rhs) { return lhs < rhs; });
      std::vector<std::size_t> sorted(members.size());
      for (std::size_t m = 0; m < members.size(); ++m) sorted[m] = members[std::get<2>(order[m])];
      members.swap(sorted);
    }
    const auto timed_end = std::find_if(members.begin(), members.end(), [this](std::size_t c) { return !candidates_[c].has_library_rt; });
    const std::size_t timed = static_cast<std::size_t>(timed_end - members.begin());

    // Chunks of CANDIDATES_PER_CHUNK consecutive candidates; timed and untimed candidates never share a chunk.
    const std::size_t timed_chunks = (timed + CANDIDATES_PER_CHUNK - 1) / CANDIDATES_PER_CHUNK;
    const std::size_t chunk_count = timed_chunks + (members.size() - timed + CANDIDATES_PER_CHUNK - 1) / CANDIDATES_PER_CHUNK;
    const std::size_t first_chunk = lane.chunks.size();
    lane.chunks.resize(first_chunk + chunk_count);
    lane.timed_chunks = first_chunk + timed_chunks;
    for (std::size_t index = 0; index < chunk_count; ++index)
    {
      const bool is_timed = index < timed_chunks;
      const std::size_t first = is_timed ? index * CANDIDATES_PER_CHUNK : timed + (index - timed_chunks) * CANDIDATES_PER_CHUNK;
      const std::size_t last = std::min(is_timed ? timed : members.size(), first + CANDIDATES_PER_CHUNK);
      std::size_t query_count = 0;
      for (std::size_t m = first; m < last; ++m)
        query_count += ms1 ? 3 : candidate_query_offsets_[members[m] + 1] - candidate_query_offsets_[members[m]];
      lane.chunks[first_chunk + index].queries.reserve(query_count);
    }
    const auto signed_chunks = static_cast<std::ptrdiff_t>(chunk_count);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16)
#endif
    for (std::ptrdiff_t k = 0; k < signed_chunks; ++k)
    {
      const std::size_t index = static_cast<std::size_t>(k);
      const bool is_timed = index < timed_chunks;
      const std::size_t first = is_timed ? index * CANDIDATES_PER_CHUNK : timed + (index - timed_chunks) * CANDIDATES_PER_CHUNK;
      const std::size_t last = std::min(is_timed ? timed : members.size(), first + CANDIDATES_PER_CHUNK);
      Chunk& chunk = lane.chunks[first_chunk + index];
      constexpr double inf = std::numeric_limits<double>::infinity();
      chunk.first_rt = inf;
      chunk.last_rt = -inf;
      chunk.members.reserve(last - first);
      for (std::size_t m = first; m < last; ++m)
      {
        const std::size_t c = members[m];
        const Candidate& candidate = candidates_[c];
        const double from = is_timed ? candidate.library_rt - candidate.rt_window : -inf;
        const double to = is_timed ? candidate.library_rt + candidate.rt_window : inf;
        // Keep the 1 ms margin for chunk selection only. Members use the exact inclusive bounds.
        chunk.first_rt = std::min(chunk.first_rt, from - 1e-3);
        chunk.last_rt = std::max(chunk.last_rt, to + 1e-3);
        chunk.members.push_back({from, to, candidate.has_precursor_im ? candidate.precursor_im : 0.0, static_cast<std::uint32_t>(c)});
        LaneQuery lane_query;
        lane_query.member = static_cast<std::uint16_t>(m - first);
        const std::size_t begin = candidate_query_offsets_[c], end = candidate_query_offsets_[c + 1];
        if (ms1)
        {
          const std::uint32_t fragments = static_cast<std::uint32_t>(end - begin);
          for (std::uint32_t k2 = 0; k2 < MS1_ISOTOPES; ++k2)
          {
            const double mz = (candidate.precursor_mz * (1.0 + options_.ms1_offset_ppm * 1e-6)) + k2 * 1.0033548 / candidate.charge,
                             half = mz * options_.ms1_tolerance_ppm * 1e-6;
            lane_query.low_mz = mz - half;
            lane_query.high_mz = mz + half;
            lane_query.slot = static_cast<std::uint16_t>(fragments + k2);
            chunk.queries.push_back(lane_query);
          }
          continue;
        }
        for (std::size_t q = begin; q < end; ++q)
        {
          const double mz = fragment_mz_[q];
          lane_query.low_mz = mz - halfWidth_(mz);
          lane_query.high_mz = mz + halfWidth_(mz);
          lane_query.slot = static_cast<std::uint16_t>(q - begin);
          chunk.queries.push_back(lane_query);
        }
      }
      // The point cursor of a chunk only moves forward, so its queries are walked by lower bound.
      std::stable_sort(chunk.queries.begin(), chunk.queries.end(), [](const LaneQuery& lhs, const LaneQuery& rhs) { return lhs.low_mz < rhs.low_mz; });
    }
    // Per-precursor RT windows can differ, so first_rt and last_rt need not be monotone over the timed chunks. The
    // running max of last_rt and the running min of first_rt from the end are.
    for (std::size_t c = first_chunk; c < lane.timed_chunks; ++c)
      lane.chunks[c].reach_last_rt = c == first_chunk ? lane.chunks[c].last_rt : std::max(lane.chunks[c - 1].reach_last_rt, lane.chunks[c].last_rt);
    for (std::size_t c = lane.timed_chunks; c-- > first_chunk;)
      lane.chunks[c].reach_first_rt =
        c + 1 == lane.timed_chunks ? lane.chunks[c].first_rt : std::min(lane.chunks[c + 1].reach_first_rt, lane.chunks[c].first_rt);
  }

  void StreamSearch::matchChunk_(const GridCell& cell, const Chunk& chunk, std::vector<Match>& matches) const
  {
    const double tolerance_im = options_.ion_mobility_tolerance_vssc;
    const bool has_peak_im = cell.has_per_peak_im || cell.has_scalar_im;
    const auto points_begin = grid_points_.begin() + static_cast<std::ptrdiff_t>(cell.point_begin);
    const auto points_end = grid_points_.begin() + static_cast<std::ptrdiff_t>(cell.point_end);
    auto cursor = std::lower_bound(points_begin, points_end, chunk.queries.front().low_mz,
                                   [](const GridPoint& point, double mz) { return point.mz < mz; });
    for (const LaneQuery& query : chunk.queries)
    {
      // For adjacent points a single increment usually suffices. Gallop only across longer gaps.
      if (cursor != points_end && cursor->mz < query.low_mz) ++cursor;
      // Galloping search: a chunk's queries can be sparse against a dense spectrum (MS1, timsTOF frames).
      if (cursor != points_end && cursor->mz < query.low_mz)
      {
        std::ptrdiff_t step = 1;
        auto low = cursor;
        while (points_end - low > step && (low + step)->mz < query.low_mz)
        {
          low += step;
          step *= 2;
        }
        const auto high = points_end - low > step ? low + step + 1 : points_end;
        cursor = std::lower_bound(low, high, query.low_mz, [](const GridPoint& point, double mz) { return point.mz < mz; });
      }
      if (cursor == points_end)
      {
        break;
      }
      if (cursor->mz > query.high_mz) continue;
      const LaneMember& member = chunk.members[query.member];
      if (cell.rt < member.first_rt || cell.rt > member.last_rt)
      {
        continue;
      }
      // The sum over all points inside the m/z (and, when both sides have it, 1/K0) window, in m/z order. A diaPASEF
      // frame has one fragment as many points (mobility scans and TOF bins); the extraction grid and the calibration
      // also sum them. A centroided spectrum usually has one point in the window.
      double intensity = 0.0, im_sum = 0.0;
      bool matched = false, has_im = false;
      for (auto point = cursor; point != points_end && point->mz <= query.high_mz; ++point)
      {
        if (member.im > 0.0 && has_peak_im)
        {
          const double peak_im = cell.has_per_peak_im ? point->ion_mobility : cell.scalar_im;
          if (!std::isfinite(peak_im) || std::abs(peak_im - member.im) > tolerance_im)
          {
            continue;
          }
          if (options_.fragment_evidence || options_.ms1_evidence)
          {
            im_sum += point->intensity * (peak_im - member.im);
            has_im = true;
          }
        }
        intensity += point->intensity;
        matched = true;
      }
      if (matched)
      {
        const std::int16_t im_offset = has_im && intensity > 0.0
          ? static_cast<std::int16_t>(std::clamp(std::lround(im_sum / intensity * 1e4), -32767L, 32767L)) : std::int16_t(INT16_MIN);
        matches.push_back({member.candidate, {cell.id, query.slot, im_offset, static_cast<float>(intensity)}});
      }
    }
  }

  void StreamSearch::flushBatch_()
  {
    if (batch_cells_.empty())
    {
      return;
    }
    auto t = std::chrono::steady_clock::now();
    const auto lap = [&t](double& total)
    {
      const auto now = std::chrono::steady_clock::now();
      total += std::chrono::duration<double>(now - t).count();
      t = now;
    };
    // Each cell's points by m/z. Stable, so equal-m/z points keep their spectrum order (the sums do not depend on threads).
    const std::ptrdiff_t cell_count = static_cast<std::ptrdiff_t>(batch_cells_.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) if(cell_count > 1)
#endif
    for (std::ptrdiff_t c = 0; c < cell_count; ++c)
    {
      const GridCell& cell = batch_cells_[static_cast<std::size_t>(c)];
      const auto points_begin = grid_points_.begin() + static_cast<std::ptrdiff_t>(cell.point_begin);
      const auto points_end = grid_points_.begin() + static_cast<std::ptrdiff_t>(cell.point_end);
      const auto by_mz = [](const GridPoint& lhs, const GridPoint& rhs) { return lhs.mz < rhs.mz; };
      if (!std::is_sorted(points_begin, points_end, by_mz)) std::stable_sort(points_begin, points_end, by_mz);
    }
    lap(sort_s_);
    // Work units: (cell, chunk) pairs whose chunk has a candidate open at the cell's RT.
    units_.clear();
    for (std::size_t cell_order = 0; cell_order < batch_cells_.size(); ++cell_order)
    {
      const GridCell& cell = batch_cells_[cell_order];
      const GridLane& lane = grid_lanes_[cell.lane];
      if (cell.point_begin == cell.point_end)
      {
        continue;
      }
      // A timed chunk with last_rt >= rt lies at or after the first chunk whose running max reaches rt. One with
      // first_rt <= rt lies before the first chunk whose running min from the end exceeds rt.
      const auto timed_end = lane.chunks.begin() + static_cast<std::ptrdiff_t>(lane.timed_chunks);
      auto chunk = std::lower_bound(lane.chunks.begin(), timed_end, cell.rt, [](const Chunk& c, double rt) { return c.reach_last_rt < rt; });
      for (; chunk != timed_end && chunk->reach_first_rt <= cell.rt; ++chunk)
      {
        if (chunk->first_rt <= cell.rt && cell.rt <= chunk->last_rt)
          units_.emplace_back(cell_order, static_cast<std::size_t>(chunk - lane.chunks.begin()));
      }
      for (std::size_t c = lane.timed_chunks; c < lane.chunks.size(); ++c)
      {
        units_.emplace_back(cell_order, c);
      }
    }
    if (!shared_precursors_ && ms1_lane_ == SIZE_MAX)
    {
      matchIndependentChunks_();
    }
    else
    {
      matchSharedChunks_();
    }
    lap(match_s_);

    // Spectra arrive in RT order: no later cell can match a candidate whose RT window ended before this one.
    const double last_rt = batch_cells_.back().rt;
    batch_cells_.clear();
    grid_points_.clear();
    std::size_t end = close_cursor_;
    while (end < close_order_.size())
    {
      const Candidate& candidate = candidates_[close_order_[end]];
      if (!(candidate.has_library_rt && candidate.library_rt + candidate.rt_window < last_rt))
      {
        break;
      }
      ++end;
    }
    closeCandidates_(end);
  }

  void StreamSearch::matchIndependentChunks_()
  {
    // Each precursor belongs to a single chunk. Process its cells in acquisition order on one worker.
    // No other worker can append to the same trace, even across repeated cycles in a batch.
    const auto key = [&](const auto& unit) { return std::pair{batch_cells_[unit.first].lane, unit.second}; };
    std::stable_sort(units_.begin(), units_.end(), [&](const auto& a, const auto& b) { return key(a) < key(b); });
    const auto count = static_cast<std::ptrdiff_t>(units_.size());
#ifdef _OPENMP
#pragma omp parallel if(count > 1)
#endif
    {
      std::vector<Match> matches;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
      for (std::ptrdiff_t i = 0; i < count; ++i)
      {
        const auto group = key(units_[i]);
        if (i > 0 && key(units_[i - 1]) == group) continue;
        const Chunk& chunk = grid_lanes_[group.first].chunks[group.second];
        for (auto j = i; j < count && key(units_[j]) == group; ++j)
        {
          matches.clear();
          matchChunk_(batch_cells_[units_[j].first], chunk, matches);
          for (const Match& match : matches) entries_[match.candidate].push_back(match.entry);
        }
      }
    }
  }

  void StreamSearch::matchSharedChunks_()
  {
    if (unit_matches_.size() < units_.size())
    {
      unit_matches_.resize(units_.size());
      unit_bucket_begin_.resize(units_.size());
    }
    const std::ptrdiff_t unit_count = static_cast<std::ptrdiff_t>(units_.size());
    // Merge buckets: blocks of adjacent candidates. Avoid false sharing of neighbouring trace vectors. Each unit groups its matches by bucket (stable), so the merge thread of a
    // bucket reads only the matches of its own candidates.
#ifdef _OPENMP
    const std::uint32_t buckets = static_cast<std::uint32_t>(std::max(1, omp_get_max_threads()));
#else
    const std::uint32_t buckets = 1;
#endif
#ifdef _OPENMP
#pragma omp parallel if(unit_count > 1)
#endif
    {
      std::vector<Match> scratch;
      std::vector<std::uint32_t> next;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
      for (std::ptrdiff_t u = 0; u < unit_count; ++u)
      {
        const auto [cell_order, chunk] = units_[static_cast<std::size_t>(u)];
        std::vector<Match>& matches = unit_matches_[static_cast<std::size_t>(u)];
        std::vector<std::uint32_t>& begin = unit_bucket_begin_[static_cast<std::size_t>(u)];
        matches.clear();
        const GridCell& cell = batch_cells_[cell_order];
        matchChunk_(cell, grid_lanes_[cell.lane].chunks[chunk], matches);
        begin.assign(buckets + 1, 0);
        if (buckets == 1)
        {
          begin[1] = static_cast<std::uint32_t>(matches.size());
          continue;
        }
        // Counting sort by bucket, stable: the matches of a candidate keep their order.
        for (const Match& match : matches) ++begin[(match.candidate / 16) % buckets + 1];
        for (std::uint32_t b = 0; b < buckets; ++b) begin[b + 1] += begin[b];
        scratch.resize(matches.size());
        next.assign(begin.begin(), begin.end() - 1);
        for (const Match& match : matches) scratch[next[(match.candidate / 16) % buckets]++] = match;
        matches.swap(scratch);
      }
    }
    const auto merged = std::chrono::steady_clock::now();
    // Merge in unit order, one bucket per iteration: every candidate gets its matches in unit order, as in a serial
    // merge, and a thread reads only the matches of its bucket. A (cell, fragment) has at most one match, so the order
    // within a candidate does not change any result anyway.
    const std::ptrdiff_t bucket_count = static_cast<std::ptrdiff_t>(buckets);
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) if(unit_count > 1 && bucket_count > 1)
#endif
    for (std::ptrdiff_t b = 0; b < bucket_count; ++b)
    {
      for (std::size_t u = 0; u < units_.size(); ++u)
      {
        const std::vector<Match>& matches = unit_matches_[u];
        const std::vector<std::uint32_t>& begin = unit_bucket_begin_[u];
        for (std::uint32_t m = begin[static_cast<std::size_t>(b)]; m < begin[static_cast<std::size_t>(b) + 1]; ++m)
        {
          entries_[matches[m].candidate].push_back(matches[m].entry);
        }
      }
    }
    merge_s_ += std::chrono::duration<double>(std::chrono::steady_clock::now() - merged).count();
  }

  std::string StreamSearch::timing() const
  {
    return " points_s=" + std::to_string(points_s_) + " sort_s=" + std::to_string(sort_s_) + " match_s=" + std::to_string(match_s_ - merge_s_) +
           " merge_s=" + std::to_string(merge_s_) + " pick_s=" + std::to_string(pick_s_) + " lanes_s=" + std::to_string(lanes_s_);
  }

  void StreamSearch::closeCandidates_(std::size_t end)
  {
    if (end <= close_cursor_)
    {
      return;
    }
    // Picking is timed here, so pick_s also has the candidates that finish() closes (those without a library RT).
    const auto start = std::chrono::steady_clock::now();
    // At finish() every untimed precursor closes at once. Bound the scratch space even in that case.
    constexpr std::size_t batch_size = 8192;
    while (close_cursor_ < end)
    {
      const std::size_t count = std::min(batch_size, end - close_cursor_);
      if (picked_.size() < count) picked_.resize(count);
#ifdef _OPENMP
#pragma omp parallel if(count >= 64)
#endif
      {
        std::vector<float> matrix;
        std::vector<double> scratch;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 32)
#endif
        for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(count); ++i)
        {
          const std::size_t candidate_index = close_order_[close_cursor_ + static_cast<std::size_t>(i)];
          auto& peaks = picked_[static_cast<std::size_t>(i)];
          peaks.clear();
          pickCandidate_(candidate_index, matrix, scratch, peaks);
          std::vector<Entry>().swap(entries_[candidate_index]);
        }
      }
      for (std::size_t i = 0; i < count; ++i)
      {
        const auto& peaks = picked_[i];
        if (peaks.empty()) continue;
        if (sink_) sink_(precursorKey(peaks.front().precursor), peaks);
        else kept_.insert(kept_.end(), peaks.begin(), peaks.end());
      }
      close_cursor_ += count;
    }
    pick_s_ += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  }

  void StreamSearch::pickCandidate_(std::size_t candidate_index, std::vector<float>& matrix, std::vector<double>& scratch,
                                    std::vector<SearchCandidate>& kept) const
  {
    const std::vector<Entry>& entries = entries_[candidate_index];
    if (entries.empty())
    {
      return;
    }
    // Every scan that isolated the precursor inside its RT window, zero filled where nothing matched.
    const std::vector<std::pair<std::uint32_t, double>> cells = candidateCells_(candidate_index);
    const std::size_t fragments = candidate_query_offsets_[candidate_index + 1] - candidate_query_offsets_[candidate_index];
    if (cells.empty() || fragments == 0)
    {
      return;
    }
    matrix.assign(cells.size() * fragments, 0.0f);
    std::vector<double> rts(cells.size());
    for (std::size_t s = 0; s < cells.size(); ++s)
    {
      rts[s] = cells[s].second;
    }
    // The stable merge appends matches in cell order. Walk the isolated cells once for all fragment slots.
    auto row = cells.begin();
    for (const Entry& entry : entries)
    {
      if (entry.slot >= fragments) continue;  // MS1 isotope
      while (row != cells.end() && row->first < entry.cell) ++row;
      if (row != cells.end() && row->first == entry.cell)
      {
        float& value = matrix[static_cast<std::size_t>(row - cells.begin()) * fragments + entry.slot];
        value = std::max(value, entry.intensity);
      }
    }
    std::size_t peaks_found = 0;
    std::vector<XicPeak> peaks = pickXicPeaks(matrix.data(), cells.size(), fragments, rts.data(), options_.picker, peaks_found, scratch);
    const Candidate& candidate = candidates_[candidate_index];
    for (std::size_t rank = 0; rank < peaks.size(); ++rank)
    {
      const XicPeak& peak = peaks[rank];
      if (peak.support < options_.min_transitions)
      {
        continue;
      }
      const double start_rt = rts[peak.left], apex_rt = rts[peak.apex], end_rt = rts[peak.right];
      SearchCandidate c;
      c.precursor = static_cast<std::uint32_t>(candidate_index);
      c.rt_start = start_rt;
      c.rt_apex = apex_rt;
      c.rt_end = end_rt;
      c.area = peak.area;
      c.apex_intensity = peak.apex_height;
      c.transition_support = static_cast<std::uint32_t>(peak.support);
      c.matched_scans = static_cast<std::uint32_t>(peak.signal_scans);
      c.apex_rt_error_seconds = candidate.has_library_rt ? apex_rt - candidate.library_rt : 0.0;
      c.fwhm_seconds = peak.fwhm;
      c.coelution = peak.coelution;
      c.peak_rank = static_cast<std::uint16_t>(rank);
      c.peaks_in_window = static_cast<std::uint16_t>(peaks_found);
      if (!options_.fragment_evidence && !options_.ms1_evidence)
      {
        kept.push_back(c);
        continue;
      }
      for (std::size_t k = 0; k < std::min<std::size_t>(fragments, c.fragment_apex.size()); ++k)
      {
        float apex = 0.0f, area = 0.0f;
        for (std::size_t s = peak.apex == 0 ? 0 : peak.apex - 1; s <= std::min(peak.apex + 1, cells.size() - 1); ++s)
          apex = std::max(apex, std::max(0.0f, matrix[s * fragments + k]));
        for (std::size_t s = peak.left; s <= peak.right; ++s) area += std::max(0.0f, matrix[s * fragments + k]);
        c.fragment_apex[k] = apex;
        c.fragment_area[k] = area;
      }
      // 1/K0 error: fragment matches at the apex scan or next to it.
      {
        const std::size_t lo = peak.apex == 0 ? 0 : peak.apex - 1, hi = std::min(peak.apex + 1, cells.size() - 1);
        double w = 0.0, sum = 0.0;
        for (const Entry& entry : entries)
        {
          if (entry.slot >= fragments || entry.im_offset == INT16_MIN || entry.cell < cells[lo].first || entry.cell > cells[hi].first) continue;
          w += entry.intensity;
          sum += entry.intensity * entry.im_offset * 1e-4;
        }
        if (w > 0.0) c.im_error = static_cast<float>(sum / w);
      }
      if (ms1_lane_ != SIZE_MAX)
      {
        // MS1 scans inside the peak, with the summed fragment trace at the nearest MS2 scan.
        const GridLane& lane = grid_lanes_[ms1_lane_];
        std::vector<std::pair<double, std::array<float, 3>>> scans;  // (RT, M0..M2), by RT
        const auto first = std::lower_bound(lane.cell_rts.begin(), lane.cell_rts.end(), start_rt);
        const auto last = std::upper_bound(first, lane.cell_rts.end(), end_rt);
        for (auto it = first; it != last; ++it) scans.push_back({*it, {0.0f, 0.0f, 0.0f}});
        if (!scans.empty())
        {
          const std::uint32_t first_id = lane.cell_ids[static_cast<std::size_t>(first - lane.cell_rts.begin())];
          for (const Entry& entry : entries)
          {
            if (entry.slot < fragments) continue;
            const auto id = std::lower_bound(lane.cell_ids.begin(), lane.cell_ids.end(), entry.cell);
            if (id == lane.cell_ids.end() || *id != entry.cell || entry.cell < first_id) continue;
            const std::size_t s = static_cast<std::size_t>(id - lane.cell_ids.begin()) - static_cast<std::size_t>(first - lane.cell_rts.begin());
            if (s < scans.size()) scans[s].second[entry.slot - fragments] += entry.intensity;
          }
          double best = std::numeric_limits<double>::infinity();
          std::vector<double> x, y;
          for (const auto& [rt, iso] : scans)
          {
            for (std::size_t k = 0; k < MS1_ISOTOPES; ++k) c.ms1_area[k] += iso[k];
            if (std::abs(rt - apex_rt) < best) { best = std::abs(rt - apex_rt); c.ms1_apex = iso[0]; }
            const auto near = std::lower_bound(rts.begin() + static_cast<std::ptrdiff_t>(peak.left), rts.begin() + static_cast<std::ptrdiff_t>(peak.right) + 1, rt);
            std::size_t row = static_cast<std::size_t>(near - rts.begin());
            if (row > peak.right || (row > peak.left && rt - rts[row - 1] < rts[row] - rt)) row -= 1;
            double frag = 0.0;
            for (std::size_t k = 0; k < fragments; ++k) frag += std::max(0.0f, matrix[row * fragments + k]);
            x.push_back(iso[0]);
            y.push_back(frag);
          }
          c.ms1_scans = static_cast<std::uint16_t>(std::min<std::size_t>(scans.size(), 65535));
          if (x.size() >= 3)
          {
            const double mx = std::accumulate(x.begin(), x.end(), 0.0) / x.size(), my = std::accumulate(y.begin(), y.end(), 0.0) / y.size();
            double sxy = 0, sxx = 0, syy = 0;
            for (std::size_t i = 0; i < x.size(); ++i) { sxy += (x[i] - mx) * (y[i] - my); sxx += (x[i] - mx) * (x[i] - mx); syy += (y[i] - my) * (y[i] - my); }
            if (sxx > 0 && syy > 0) c.ms1_correlation = static_cast<float>(sxy / std::sqrt(sxx * syy));
          }
        }
      }
      kept.push_back(c);
    }
  }

  std::vector<std::pair<std::uint32_t, double>> StreamSearch::candidateCells_(std::size_t candidate_index) const
  {
    const Candidate& candidate = candidates_[candidate_index];
    std::vector<std::pair<std::uint32_t, double>> cells;
    for (const std::uint32_t lane_index : candidate_lanes_[candidate_index])
    {
      const GridLane& lane = grid_lanes_[lane_index];
      auto first = lane.cell_rts.begin();
      auto last = lane.cell_rts.end();
      if (candidate.has_library_rt)
      {
        first = std::lower_bound(lane.cell_rts.begin(), lane.cell_rts.end(), candidate.library_rt - candidate.rt_window);
        last = std::upper_bound(first, lane.cell_rts.end(), candidate.library_rt + candidate.rt_window);
      }
      if (cells.empty()) cells.reserve(static_cast<std::size_t>(last - first));
      for (auto it = first; it != last; ++it)
      {
        cells.emplace_back(lane.cell_ids[static_cast<std::size_t>(it - lane.cell_rts.begin())], *it);
      }
    }
    if (candidate_lanes_[candidate_index].size() > 1) std::sort(cells.begin(), cells.end());
    return cells;
  }

  void StreamSearch::finish()
  {
    if (finished_)
    {
      return;
    }
    flushBatch_();
    // Every remaining candidate, including those without a library RT (open for the whole run).
    closeCandidates_(close_order_.size());
    finished_ = true;
  }

}
