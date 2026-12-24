// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
#include <extraction/Traces.h>

#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/KERNEL/MSSpectrum.h>

#include <algorithm>
#include <bit>
#include <cmath>
#include <exception>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <unordered_map>

namespace OpenMS::OpenDIA
{
  namespace
  {
    void require(bool valid, const std::string& message)
    {
      if (!valid)
      {
        throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, message);
      }
    }

    bool safeText(const std::string& text)
    {
      return !text.empty() && text.find_first_of("\t\r\n") == std::string::npos;
    }
  }

  TraceCollector::TraceCollector(std::vector<TraceWindow> windows, const OpenDIA::Library& library,
                                 double mz_tolerance, double rt_half_width, double im_half_width,
                                 std::size_t max_samples, std::size_t max_tensor_bytes, CloseCallback on_close) :
    mz_tolerance_(mz_tolerance), rt_half_width_(rt_half_width), im_half_width_(im_half_width), on_close_(std::move(on_close))
  {
    require(std::isfinite(mz_tolerance_) && mz_tolerance_ > 0.0 &&
            std::isfinite(rt_half_width_) && rt_half_width_ > 0.0 &&
            std::isfinite(im_half_width_) && im_half_width_ > 0.0, "Trace tolerances must be finite and positive.");
    // ponytail: sampled tensors are retained under an explicit byte budget.
    // Disk-backed tiled accumulation is only needed if a run cannot fit in RAM.
    require(!windows.empty() && windows.size() <= max_samples, "Trace sample count is empty or exceeds max_samples.");
    std::map<std::string, std::vector<const OpenDIA::LibraryTransition*>> transitions;
    std::map<std::string, double> mobilities;
    std::map<std::string, int> charges;
    for (const auto& compound : library.getCompounds())
    {
      mobilities[compound.id] = compound.drift_time;
      charges[compound.id] = compound.charge;
    }
    for (const auto& transition : library.getTransitions())
    {
      transitions[transition.peptide_ref].push_back(&transition);
    }
    std::set<std::string> ids;
    for (auto& window : windows)
    {
      require(safeText(window.sample_id) && safeText(window.precursor_id) && safeText(window.group_id) &&
              ids.insert(window.sample_id).second && std::isfinite(window.apex_rt) && window.apex_rt >= 0.0 &&
              window.label >= -1 && window.label <= 1, "Invalid/duplicate candidate sample, group, label or RT.");
      const auto found = transitions.find(window.precursor_id);
      require(found != transitions.end() && !found->second.empty(), "Unknown precursor: " + window.precursor_id);
      auto& fragments = found->second;
      for (const auto* fragment : fragments)
      {
        require(std::isfinite(fragment->product_mz) && fragment->product_mz > 0.0 &&
                std::isfinite(fragment->precursor_mz) && fragment->precursor_mz > 0.0 &&
                std::isfinite(fragment->library_intensity) && fragment->library_intensity >= 0.0 &&
                fragment->precursor_mz == fragments.front()->precursor_mz &&
                fragment->getDecoy() == fragments.front()->getDecoy(), "Invalid or inconsistent library fragment.");
      }
      std::stable_sort(fragments.begin(), fragments.end(), [](const auto* a, const auto* b)
      {
        if (a->library_intensity != b->library_intensity)
        {
          return a->library_intensity > b->library_intensity;
        }
        return a->product_mz < b->product_mz;
      });
      Sample sample;
      sample.apex_rt = window.apex_rt;
      sample.precursor_mz = fragments.front()->precursor_mz;
      sample.is_decoy = fragments.front()->getDecoy();
      require(!sample.is_decoy || window.label != 1, "A decoy cannot be a positive seed.");
      const auto mobility = mobilities.find(window.precursor_id);
      if (mobility != mobilities.end() && std::isfinite(mobility->second) && mobility->second > 0.0)
      {
        sample.precursor_im = mobility->second;
      }
      const auto charge = charges.find(window.precursor_id);
      sample.precursor_charge = charge != charges.end() ? charge->second : 0;
      for (std::size_t i = 0; i < std::min(FRAGMENTS, fragments.size()); ++i)
      {
        sample.fragment_mz[i] = fragments[i]->product_mz;
        sample.library_intensity[i] = fragments[i]->library_intensity;
      }
      samples_.push_back(std::move(sample));
    }
    windows_ = std::move(windows);
    setup_(max_samples, max_tensor_bytes);
  }

  TraceCollector::TraceCollector(const std::vector<double>& apex_rt, const std::vector<std::uint32_t>& precursor_of,
                                 const std::vector<TracePrecursor>& precursors, double mz_tolerance, double rt_half_width,
                                 double im_half_width, std::size_t max_samples, std::size_t max_tensor_bytes, CloseCallback on_close) :
    mz_tolerance_(mz_tolerance), rt_half_width_(rt_half_width), im_half_width_(im_half_width), on_close_(std::move(on_close))
  {
    require(std::isfinite(mz_tolerance_) && mz_tolerance_ > 0.0 &&
            std::isfinite(rt_half_width_) && rt_half_width_ > 0.0 &&
            std::isfinite(im_half_width_) && im_half_width_ > 0.0, "Trace tolerances must be finite and positive.");
    require(!apex_rt.empty() && apex_rt.size() <= max_samples && apex_rt.size() == precursor_of.size(),
            "Trace sample count is empty or exceeds max_samples.");
    samples_.reserve(apex_rt.size());
    for (std::size_t w = 0; w < apex_rt.size(); ++w)
    {
      require(std::isfinite(apex_rt[w]) && apex_rt[w] >= 0.0 && precursor_of[w] < precursors.size(), "Invalid candidate RT or precursor.");
      const auto& p = precursors[precursor_of[w]];
      Sample sample;
      sample.apex_rt = apex_rt[w];
      sample.precursor_mz = p.precursor_mz;
      sample.is_decoy = p.is_decoy;
      if (std::isfinite(p.precursor_im) && p.precursor_im > 0.0) sample.precursor_im = p.precursor_im;
      sample.precursor_charge = p.charge;
      sample.fragment_mz = p.fragment_mz;
      sample.library_intensity = p.library_intensity;
      samples_.push_back(sample);
    }
    setup_(max_samples, max_tensor_bytes);
  }

  void TraceCollector::setup_(std::size_t, std::size_t max_tensor_bytes)
  {
    // Without any library mobility every point lands in the central mobility bin (compatible_im is never true in
    // consumeSpectrum), so storing only that bin gives the same tensor at 1/8 of the memory.
    im_bins_ = std::any_of(samples_.begin(), samples_.end(), [](const Sample& s) { return s.precursor_im > 0.0; }) ? IM_BINS : 1;
    const std::size_t stored = SAMPLE_SIZE / IM_BINS * im_bins_;
    stride_ = stored;
    if (on_close_)
    {
      // Streaming: tensors live in reusable slots between a window's first spectrum and its closing.
      max_held_ = max_tensor_bytes / (stored * sizeof(float));
      require(max_held_ > 0, "Trace tensor budget holds no window.");
      slot_of_.assign(samples_.size(), NO_SLOT);
      closed_.assign(samples_.size(), 0);
    }
    else
    {
      require(samples_.size() <= max_tensor_bytes / (stored * sizeof(float)), "Trace sample count exceeds the raw tensor byte budget.");
      intensities_.resize(samples_.size() * stored, 0.0f);
    }
    by_rt_.resize(samples_.size());
    std::iota(by_rt_.begin(), by_rt_.end(), 0);
    std::stable_sort(by_rt_.begin(), by_rt_.end(), [this](std::size_t a, std::size_t b)
    { return samples_[a].apex_rt < samples_[b].apex_rt; });
    // MS2 isolation lookup: a spectrum only visits the buckets its isolation windows overlap (see consumeSpectrum).
    double low = std::numeric_limits<double>::infinity(), high = -low;
    for (const auto& s : samples_) { low = std::min(low, s.precursor_mz); high = std::max(high, s.precursor_mz); }
    require(std::isfinite(low) && std::isfinite(high), "Trace precursor m/z must be finite.");
    require(samples_.size() <= std::numeric_limits<std::uint32_t>::max(), "Trace sample count exceeds 32-bit indices.");
    mz_bucket_origin_ = std::floor(low);
    by_mz_rt_.assign(static_cast<std::size_t>(std::floor((high - mz_bucket_origin_) / MZ_BUCKET_TH)) + 1, {});
    by_mz_rt_apex_.assign(by_mz_rt_.size(), {});
    by_mz_rt_mz_.assign(by_mz_rt_.size(), {});
    by_rt_apex_.resize(by_rt_.size());
    for (std::size_t k = 0; k < by_rt_.size(); ++k) by_rt_apex_[k] = samples_[by_rt_[k]].apex_rt;
    for (const std::size_t i : by_rt_)
    {
      const auto bucket = static_cast<std::size_t>(std::floor((samples_[i].precursor_mz - mz_bucket_origin_) / MZ_BUCKET_TH));
      by_mz_rt_[bucket].push_back(static_cast<std::uint32_t>(i));
      by_mz_rt_apex_[bucket].push_back(samples_[i].apex_rt);
      by_mz_rt_mz_[bucket].push_back(samples_[i].precursor_mz);
    }
  }

  void TraceCollector::enableEvidence(double ms1_ppm, double core_half_width_s, double ms1_offset_ppm)
  {
    require(std::isfinite(ms1_ppm) && ms1_ppm >= 0.0 && std::isfinite(ms1_offset_ppm) && std::isfinite(core_half_width_s) &&
            core_half_width_s > 0.0, "Evidence tolerances must be finite, the MS1 one not negative and the core one positive.");
    ms1_ppm_ = ms1_ppm;
    ms1_offset_ppm_ = ms1_offset_ppm;
    core_half_width_ = core_half_width_s;
    evidence_on_ = true;
    if (on_close_)
    {
      // Streaming: evidence lives in slots while a window is open, like its tensor; only the b/y counts outlive it.
      evidence_slot_of_.assign(samples_.size(), NO_SLOT);
      byion_closed_.assign(samples_.size(), {0, 0});
    }
    else
    {
      evidence_.assign(samples_.size(), TraceEvidence{});
    }
  }

  std::size_t TraceCollector::rtBin_(double rt, double apex_rt) const
  {
    return std::min(RT_BINS - 1, static_cast<std::size_t>(
      std::max(0.0, (rt - apex_rt + rt_half_width_) / (2.0 * rt_half_width_)) * RT_BINS));
  }

  void TraceCollector::setFragmentTolerancePpm(double ppm)
  {
    require(std::isfinite(ppm) && ppm >= 0.0, "Fragment ppm tolerance must be finite and non-negative.");
    require(chunks_.empty() && held_ == 0, "setFragmentTolerancePpm() after the first spectrum.");
    fragment_ppm_ = ppm;
  }

  void TraceCollector::ionRange_(const std::string& sequence, const std::string& id, std::array<std::uint32_t, 3>& range)
  {
    require(!sequence.empty(), "No library sequence for precursor: " + id);
    AASequence peptide;
    try
    {
      peptide = AASequence::fromString(sequence);
    }
    catch (const Exception::BaseException&)
    {
      require(false, "Could not parse library sequence: " + sequence);
    }
    // Singly charged b_k and y_k for k = 1..n-1, kept inside the scan range used for the design study.
    for (int series = 0; series < 2; ++series)
    {
      range[series] = static_cast<std::uint32_t>(byion_mz_.size());
      for (Size k = 1; k < peptide.size(); ++k)
      {
        const double mz = series == 0 ? peptide.getPrefix(k).getMonoWeight(Residue::BIon, 1)
                                      : peptide.getSuffix(k).getMonoWeight(Residue::YIon, 1);
        if (mz >= 150.06 && mz <= 2000.0) { byion_mz_.push_back(static_cast<float>(mz)); }
      }
    }
    range[2] = static_cast<std::uint32_t>(byion_mz_.size());
  }

  void TraceCollector::enableByIonCounts(const OpenDIA::Library& library, double ppm)
  {
    require(windows_.size() == samples_.size(), "Indexed traces require the sequence callback overload for b/y ion counts.");
    require(evidence_on_, "b/y ion counts require enableEvidence() first.");
    require(std::isfinite(ppm) && ppm > 0.0, "b/y ion tolerance must be positive.");
    byion_ppm_ = ppm;
    std::map<std::string, const std::string*> sequences;
    for (const auto& compound : library.getCompounds())
    {
      sequences[compound.id] = &compound.sequence;
    }
    // Ions are generated once per precursor; windows of the same precursor share the range.
    std::map<std::string, std::array<std::uint32_t, 3>> ranges;
    byion_mz_.clear();
    byion_range_.assign(samples_.size(), {0, 0, 0});
    for (std::size_t i = 0; i < samples_.size(); ++i)
    {
      const std::string& id = windows_[i].precursor_id;
      auto found = ranges.find(id);
      if (found == ranges.end())
      {
        const auto sequence = sequences.find(id);
        require(sequence != sequences.end(), "No library sequence for precursor: " + id);
        std::array<std::uint32_t, 3> range{};
        ionRange_(*sequence->second, id, range);
        found = ranges.emplace(id, range).first;
      }
      byion_range_[i] = found->second;
    }
  }

  void TraceCollector::enableByIonCounts(const std::function<const std::string&(std::size_t)>& sequence,
                                         const std::function<std::uint64_t(std::size_t)>& precursor_key, double ppm)
  {
    require(evidence_on_, "b/y ion counts require enableEvidence() first.");
    require(std::isfinite(ppm) && ppm > 0.0, "b/y ion tolerance must be positive.");
    byion_ppm_ = ppm;
    // Ions are generated once per precursor, in window order (the pooled m/z do not depend on the order).
    std::unordered_map<std::uint64_t, std::array<std::uint32_t, 3>> ranges;
    byion_mz_.clear();
    byion_range_.assign(samples_.size(), {0, 0, 0});
    for (std::size_t i = 0; i < samples_.size(); ++i)
    {
      const auto key = precursor_key(i);
      auto [found, inserted] = ranges.try_emplace(key);
      if (inserted) ionRange_(sequence(i), std::to_string(key), found->second);
      byion_range_[i] = found->second;
    }
  }

  void TraceCollector::countByIons_(const MSSpectrum& spectrum, std::size_t index, double dt)
  {
    TraceEvidence& evidence = evidence_at_(index);
    // Spectra arrive in RT order, so the nearest isolating spectrum to the apex replaces any earlier one.
    if (!(dt < evidence.byion_apex_dt)) { return; }
    const auto& range = byion_range_[index];
    std::uint16_t counts[2] = {0, 0};
    for (std::uint32_t t = range[0]; t < range[2]; ++t)
    {
      const double mz = byion_mz_[t];
      const double half = mz * byion_ppm_ * 1e-6;
      double best = std::numeric_limits<double>::infinity();
      double best_intensity = 0.0;
      for (auto point = mz_index_.lowerBound(mz - half); point != spectrum.end() && point->getMZ() <= mz + half; ++point)
      {
        const double distance = std::abs(point->getMZ() - mz);
        if (distance < best)
        {
          best = distance;
          best_intensity = point->getIntensity();
        }
      }
      if (std::isfinite(best) && best_intensity > byion_floor_) { ++counts[t >= range[1] ? 1 : 0]; }
    }
    evidence.byion_apex_dt = static_cast<float>(dt);
    evidence.byion_b = counts[0];
    evidence.byion_y = counts[1];
  }

  void TraceCollector::consumeMS1_(MSSpectrum& spectrum)
  {
    const double rt = spectrum.getRT();
    const std::size_t first = static_cast<std::size_t>(std::lower_bound(by_rt_apex_.begin(), by_rt_apex_.end(), rt - rt_half_width_) - by_rt_apex_.begin());
    if (first == by_rt_.size() || by_rt_apex_[first] > rt + rt_half_width_)
    {
      return;
    }
    if (!spectrum.isSorted())
    {
      spectrum.sortByPosition();
    }
    mz_index_.build(spectrum);
    // MS1 points are summed over ion mobility; the precursor m/z window is narrow enough for that on DIA data.
    const auto sum_window = [&](double target, double& ppm_sum, double& weight)
    {
      target *= 1.0 + ms1_offset_ppm_ * 1e-6;
      const double half = target * ms1_ppm_ * 1e-6;
      double total = 0.0;
      for (auto point = mz_index_.lowerBound(target - half); point != spectrum.end() && point->getMZ() <= target + half; ++point)
      {
        const double intensity = point->getIntensity();
        if (!std::isfinite(intensity) || intensity <= 0.0) continue;
        total += intensity;
        ppm_sum += intensity * (point->getMZ() - target) / target * 1e6;
        weight += intensity;
      }
      return total;
    };
    ms1_hits_.clear();
    ms1_evidence_.clear();
    std::vector<std::size_t>& ms1_hits = ms1_hits_;
    std::vector<TraceEvidence*>& ms1_evidence = ms1_evidence_;
    for (std::size_t k = first; k < by_rt_.size() && by_rt_apex_[k] <= rt + rt_half_width_; ++k)
    {
      ms1_hits.push_back(by_rt_[k]);
      ms1_evidence.push_back(openEvidence_(by_rt_[k]));
    }
    // Each sample writes only its own evidence, so the samples are independent (thread-count invariant).
#pragma omp parallel for schedule(dynamic, 256) num_threads(threads_) if (threads_ > 1 && ms1_hits.size() >= 1024)
    for (std::ptrdiff_t h = 0; h < static_cast<std::ptrdiff_t>(ms1_hits.size()); ++h)
    {
      const std::size_t index = ms1_hits[static_cast<std::size_t>(h)];
      const Sample& sample = samples_[index];
      TraceEvidence& evidence = *ms1_evidence[static_cast<std::size_t>(h)];
      const std::size_t bin = rtBin_(rt, sample.apex_rt);
      evidence.ms1_mask |= std::uint32_t{1} << bin;
      const bool core = std::abs(rt - sample.apex_rt) <= core_half_width_;
      double ppm_sum = 0.0, weight = 0.0;
      const double mono = sum_window(sample.precursor_mz, ppm_sum, weight);
      evidence.ms1[bin] += static_cast<float>(mono);
      if (core)
      {
        evidence.ms1_ppm_sum += ppm_sum;
        evidence.ms1_weight += weight;
        // First isotope (M+1) at the precursor charge, summed over the core window.
        if (sample.precursor_charge > 0)
        {
          double unused_sum = 0.0, unused_weight = 0.0;
          evidence.ms1_isotope += static_cast<float>(sum_window(sample.precursor_mz + 1.0033548 / sample.precursor_charge, unused_sum, unused_weight));
        }
      }
    }
  }

  void TraceCollector::consumeSpectrum(MSSpectrum& spectrum)
  {
    if (on_close_ && std::isfinite(spectrum.getRT()) && (spectrum.getMSLevel() == 1 || spectrum.getMSLevel() == 2)) close_(spectrum.getRT());
    if (spectrum.getMSLevel() == 1)
    {
      if (evidence_on_ && ms1_ppm_ > 0.0 && !spectrum.empty() && std::isfinite(spectrum.getRT())) consumeMS1_(spectrum);
      return;
    }
    if (spectrum.getMSLevel() != 2 || spectrum.empty() || spectrum.getPrecursors().empty() ||
        !std::isfinite(spectrum.getRT()))
    {
      return;
    }
    const double rt = spectrum.getRT();
    {
      const auto first = std::lower_bound(by_rt_apex_.begin(), by_rt_apex_.end(), rt - rt_half_width_);
      if (first == by_rt_apex_.end() || *first > rt + rt_half_width_)
      {
        return;
      }
    }
    if (!spectrum.isSorted())
    {
      spectrum.sortByPosition();
    }
    mz_index_.build(spectrum);

    const DataArrays::FloatDataArray* mobilities = nullptr;
    if (spectrum.containsIMData())
    {
      const auto [index, unit] = spectrum.getIMData();
      if (spectrum.getFloatDataArrays()[index].size() == spectrum.size() &&
          (unit == DriftTimeUnit::VSSC || (ion_mobility_array_as_vssc_ && unit != DriftTimeUnit::CCS)))
      {
        mobilities = &spectrum.getFloatDataArrays()[index];
      }
    }
    const double scalar_im = spectrum.getDriftTime();
    const bool scalar_valid = spectrum.getDriftTimeUnit() == DriftTimeUnit::VSSC &&
                               std::isfinite(scalar_im) && scalar_im > 0.0;
    // Isolation windows of this spectrum (same tests as per sample before; a NaN bound never isolates).
    std::vector<std::pair<double, double>>& isolation = isolation_;
    isolation.clear();
    double lowest = std::numeric_limits<double>::infinity(), highest = -lowest;
    for (const auto& precursor : spectrum.getPrecursors())
    {
      const double lower = precursor.getIsolationWindowLowerOffset(), upper = precursor.getIsolationWindowUpperOffset();
      if (!(lower >= 0.0 && upper >= 0.0 && lower + upper > 0.0)) continue;
      const double from = precursor.getMZ() - lower, to = precursor.getMZ() + upper;
      if (std::isnan(from) || std::isnan(to)) continue;
      isolation.emplace_back(from, to);
      lowest = std::min(lowest, from);
      highest = std::max(highest, to);
    }
    if (isolation.empty()) return;
    const double last_bucket = static_cast<double>(by_mz_rt_.size() - 1);
    const double bucket_low = std::clamp(std::floor((lowest - mz_bucket_origin_) / MZ_BUCKET_TH), 0.0, last_bucket + 1.0);
    const double bucket_high = std::clamp(std::floor((highest - mz_bucket_origin_) / MZ_BUCKET_TH), -1.0, last_bucket);
    if (bucket_high < bucket_low) return;
    const std::size_t bucket_first = static_cast<std::size_t>(bucket_low);
    const std::size_t bucket_last = static_cast<std::size_t>(bucket_high);
    // Each sample sits in one bucket, so it is visited at most once per spectrum; per-sample state is independent of
    // the visiting order, so the result equals the former scan over all samples in by_rt_ order. The isolated samples
    // are collected (and their tensors assigned) serially, then filled in parallel: a sample's work writes only its
    // own tensor and evidence, in the same order as before, so the result does not depend on the thread count.
    hits_.clear();
    for (std::size_t bucket = bucket_first; bucket <= bucket_last; ++bucket)
    {
      const auto& in_bucket = by_mz_rt_[bucket];
      const auto& apex = by_mz_rt_apex_[bucket];
      const auto& mzs = by_mz_rt_mz_[bucket];
      for (std::size_t k = static_cast<std::size_t>(std::lower_bound(apex.begin(), apex.end(), rt - rt_half_width_) - apex.begin());
           k < apex.size() && apex[k] <= rt + rt_half_width_; ++k)
      {
        const double precursor_mz = mzs[k];
        const std::uint32_t active = in_bucket[k];
        for (const auto& [from, to] : isolation)
        {
          if (from <= precursor_mz && to >= precursor_mz)
          {
            hits_.push_back(active);
            hit_tensor_.resize(hits_.size());
            hit_tensor_.back() = tensor_(active);
            if (evidence_on_) openEvidence_(active);
            break;
          }
        }
      }
    }
    std::exception_ptr error = nullptr;
    if (!byion_range_.empty() && !hits_.empty())
    {
      // b/y ion floor: the median peak intensity of this spectrum (upper median for an even count).
      byion_intensities_.clear();
      for (const auto& point : spectrum) byion_intensities_.push_back(point.getIntensity());
      const auto mid = byion_intensities_.begin() + static_cast<std::ptrdiff_t>(byion_intensities_.size() / 2);
      if (byion_intensities_.empty()) byion_floor_ = 0.0;
      else { std::nth_element(byion_intensities_.begin(), mid, byion_intensities_.end()); byion_floor_ = *mid; }
    }
#pragma omp parallel for schedule(dynamic, 64) num_threads(threads_) if (threads_ > 1 && hits_.size() >= 256)
    for (std::ptrdiff_t h = 0; h < static_cast<std::ptrdiff_t>(hits_.size()); ++h)
    {
    try
    {
      const std::size_t index = hits_[static_cast<std::size_t>(h)];
      Sample& sample = samples_[index];
      const bool compatible_im = sample.precursor_im > 0.0 && (mobilities != nullptr || scalar_valid);
      float* const tensor = hit_tensor_[static_cast<std::size_t>(h)];
      // Mixed availability cannot be represented by one sample mask. Collapse
      // such a sample to an XIC instead of inventing an IM position for missing data.
      if (!compatible_im && !sample.saw_missing_im && im_bins_ == IM_BINS)
      {
        for (std::size_t offset = 0; offset < SAMPLE_SIZE; offset += IM_BINS)
        {
          const double sum = std::accumulate(tensor + offset, tensor + offset + IM_BINS, 0.0);
          require(sum <= std::numeric_limits<float>::max(), "Collapsed trace intensity overflow.");
          std::fill_n(tensor + offset, IM_BINS, 0.0f);
          tensor[offset + IM_BINS / 2] = static_cast<float>(sum);
        }
        sample.saw_missing_im = true;
        sample.has_im = false;
      }
      if (compatible_im && !sample.saw_missing_im)
      {
        sample.has_im = true;
      }
      const auto rt_bin = std::min(RT_BINS - 1, static_cast<std::size_t>(
        std::max(0.0, (rt - sample.apex_rt + rt_half_width_) / (2.0 * rt_half_width_)) * RT_BINS));
      TraceEvidence* evidence = evidence_on_ ? &evidence_at_(index) : nullptr;
      const bool core = evidence != nullptr && std::abs(rt - sample.apex_rt) <= core_half_width_;
      if (evidence != nullptr)
      {
        evidence->ms2_mask |= std::uint32_t{1} << rt_bin;
        if (core && !byion_range_.empty()) { countByIons_(spectrum, index, std::abs(rt - sample.apex_rt)); }
      }
      for (std::size_t fragment = 0; fragment < FRAGMENTS; ++fragment)
      {
        const double mz = sample.fragment_mz[fragment];
        if (mz == 0.0)
        {
          continue;
        }
        const double tolerance = fragment_ppm_ > 0.0 ? mz * fragment_ppm_ * 1e-6 : mz_tolerance_;
        for (auto point = mz_index_.lowerBound(mz - tolerance);
             point != spectrum.end() && point->getMZ() <= mz + tolerance; ++point)
        {
          const double intensity = point->getIntensity();
          if (!std::isfinite(intensity) || intensity <= 0.0)
          {
            continue;
          }
          std::size_t im_bin = IM_BINS / 2;
          if (compatible_im)
          {
            const double im = mobilities != nullptr ? (*mobilities)[point - spectrum.begin()] : scalar_im;
            if (!std::isfinite(im) || im <= 0.0 || std::abs(im - sample.precursor_im) > im_half_width_)
            {
              continue;
            }
            if (!sample.saw_missing_im)
            {
              im_bin = std::min(IM_BINS - 1, static_cast<std::size_t>(
                std::max(0.0, (im - sample.precursor_im + im_half_width_) / (2.0 * im_half_width_)) * IM_BINS));
            }
          }
          float& value = im_bins_ == IM_BINS ? tensor[(fragment * RT_BINS + rt_bin) * IM_BINS + im_bin]
                                             : tensor[fragment * RT_BINS + rt_bin];
          require(intensity <= std::numeric_limits<float>::max() - static_cast<double>(value), "Trace intensity overflow.");
          value += static_cast<float>(intensity);
          if (core)
          {
            evidence->ms2_ppm_sum += intensity * (point->getMZ() - mz) / mz * 1e6;
            evidence->ms2_weight += intensity;
          }
        }
      }
    }
    catch (...)
    {
#pragma omp critical (OpenDIA_TraceCollector_error)
      {
        if (!error) error = std::current_exception();
      }
    }
    }
    if (error) std::rethrow_exception(error);
  }

  float* TraceCollector::tensor_(std::size_t index)
  {
    if (!on_close_) return intensities_.data() + index * stride_;
    require(!closed_[index], "TraceCollector: spectrum out of RT order reaches a closed window.");
    std::uint32_t& slot = slot_of_[index];
    if (slot == NO_SLOT)
    {
      require(held_ < max_held_, "Trace windows held at one time exceed the raw tensor byte budget.");
      if (free_slots_.empty())
      {
        const std::size_t base = chunks_.size() * SLOT_CHUNK;
        chunks_.emplace_back(new float[SLOT_CHUNK * stride_]());
        for (std::size_t s = SLOT_CHUNK; s-- > 0;) free_slots_.push_back(static_cast<std::uint32_t>(base + s));
      }
      slot = free_slots_.back();
      free_slots_.pop_back();
      peak_held_ = std::max(peak_held_, ++held_);
    }
    return chunks_[slot / SLOT_CHUNK].get() + (slot % SLOT_CHUNK) * stride_;
  }

  TraceEvidence* TraceCollector::openEvidence_(std::size_t index)
  {
    if (!on_close_) return &evidence_[index];
    std::uint32_t& slot = evidence_slot_of_[index];
    if (slot == NO_SLOT)
    {
      if (evidence_free_.empty())
      {
        const std::size_t base = evidence_chunks_.size() * EVIDENCE_CHUNK;
        evidence_chunks_.emplace_back(new TraceEvidence[EVIDENCE_CHUNK]());
        for (std::size_t s = EVIDENCE_CHUNK; s-- > 0;) evidence_free_.push_back(static_cast<std::uint32_t>(base + s));
      }
      slot = evidence_free_.back();
      evidence_free_.pop_back();
    }
    return &evidence_chunks_[slot / EVIDENCE_CHUNK][slot % EVIDENCE_CHUNK];
  }

  TraceEvidence& TraceCollector::evidence_at_(std::size_t index)
  {
    if (!on_close_) return evidence_[index];
    const std::uint32_t slot = evidence_slot_of_[index];
    return evidence_chunks_[slot / EVIDENCE_CHUNK][slot % EVIDENCE_CHUNK];
  }

  const TraceEvidence& TraceCollector::evidence(std::size_t i) const
  {
    require(evidence_on_ && i < samples_.size(), "Evidence is not enabled or the window index is out of range.");
    if (!on_close_) return evidence_[i];
    static const TraceEvidence none{};
    if (evidence_slot_of_.empty()) return none;
    const std::uint32_t slot = evidence_slot_of_[i];
    return slot == NO_SLOT ? none : evidence_chunks_[slot / EVIDENCE_CHUNK][slot % EVIDENCE_CHUNK];
  }

  std::array<std::uint16_t, 2> TraceCollector::byIonCounts(std::size_t i) const
  {
    require(evidence_on_ && i < samples_.size(), "Evidence is not enabled or the window index is out of range.");
    if (!on_close_) return {evidence_[i].byion_b, evidence_[i].byion_y};
    // finish() releases the slot table; every window is closed and flushed by then.
    if (!evidence_slot_of_.empty() && evidence_slot_of_[i] != NO_SLOT)
    {
      const auto& e = evidence(i);
      return {e.byion_b, e.byion_y};
    }
    return byion_closed_[i];
  }

  const float* TraceCollector::storedTensor_(std::size_t index) const
  {
    if (!on_close_) return intensities_.data() + index * stride_;
    const std::uint32_t slot = slot_of_[index];
    return slot == NO_SLOT ? nullptr : chunks_[slot / SLOT_CHUNK].get() + (slot % SLOT_CHUNK) * stride_;
  }

  void TraceCollector::close_(double rt)
  {
    // A window receives spectra with RT in [apex - half, apex + half]; once rt passes apex + half it is complete.
    while (close_cursor_ < by_rt_.size() && by_rt_apex_[close_cursor_] < rt - rt_half_width_)
    {
      const auto index = static_cast<std::uint32_t>(by_rt_[close_cursor_++]);
      closed_[index] = 1;
      pending_.push_back(index);
    }
    if (pending_.size() >= CLOSE_BATCH) flush_();
  }

  void TraceCollector::flush_()
  {
    if (pending_.empty()) return;
    on_close_(pending_, *this);
    for (const std::uint32_t index : pending_)
    {
      if (evidence_on_)
      {
        std::uint32_t& eslot = evidence_slot_of_[index];
        if (eslot != NO_SLOT)
        {
          TraceEvidence& e = evidence_chunks_[eslot / EVIDENCE_CHUNK][eslot % EVIDENCE_CHUNK];
          byion_closed_[index] = {e.byion_b, e.byion_y};
          e = TraceEvidence{};
          evidence_free_.push_back(eslot);
          eslot = NO_SLOT;
        }
      }
      std::uint32_t& slot = slot_of_[index];
      if (slot == NO_SLOT) continue;
      std::fill_n(chunks_[slot / SLOT_CHUNK].get() + (slot % SLOT_CHUNK) * stride_, stride_, 0.0f);
      free_slots_.push_back(slot);
      slot = NO_SLOT;
      --held_;
    }
    pending_.clear();
  }

  void TraceCollector::finish()
  {
    if (!on_close_) return;
    close_(std::numeric_limits<double>::infinity());
    flush_();
    std::vector<std::unique_ptr<float[]>>().swap(chunks_);
    std::vector<std::uint32_t>().swap(free_slots_);
    std::vector<std::unique_ptr<TraceEvidence[]>>().swap(evidence_chunks_);
    std::vector<std::uint32_t>().swap(evidence_free_);
    std::vector<std::uint32_t>().swap(evidence_slot_of_);
  }

  const float* TraceCollector::windowTensor(std::size_t i, std::array<float, SAMPLE_SIZE>& buffer) const
  {
    require(i < samples_.size(), "Window index out of range.");
    const float* stored = storedTensor_(i);
    if (stored == nullptr)
    {
      buffer.fill(0.0f);
      return buffer.data();
    }
    if (im_bins_ == IM_BINS) { return stored; }
    buffer.fill(0.0f);
    for (std::size_t k = 0; k < FRAGMENTS * RT_BINS; ++k) { buffer[k * IM_BINS + IM_BINS / 2] = stored[k]; }
    return buffer.data();
  }

  void TraceCollector::consumeChromatogram(MSChromatogram&) {}
  void TraceCollector::setExpectedSize(std::size_t, std::size_t) {}
  void TraceCollector::setExperimentalSettings(const ExperimentalSettings&) {}
}
