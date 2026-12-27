// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Kyowon Jeong $
// $Authors: Kyowon Jeong $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHGappedTaggerAlgorithm.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHTaggerAlgorithm.h>
#include <OpenMS/CHEMISTRY/Residue.h>
#include <OpenMS/CHEMISTRY/ResidueDB.h>
#include <roaring/roaring.hh>
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <map>
#include <memory>
#include <numeric>
#include <type_traits>
#include <unordered_map>
#include <utility>
#ifdef _OPENMP
  #include <omp.h>
#endif

namespace OpenMS
{
namespace
{
const char standard_residues[] = "ACDEFGHIKLMNPQRSTVWY";
/// glycine, the lightest residue: no gap is lighter
constexpr double min_residue_mass = 57.02146;
/// residue masses are rounded to the 0.1 mDa grid of the plausibility set; their sum over up to max_gap_mass / 57 residues can be off by
/// this much (35 x 0.05 mDa), so a plausibility window is widened by it
constexpr double plausible_margin = 0.002;

/// an allocator whose value-less construction leaves the element uninitialized (resize without zero-filling), for buffers that are
/// written in full before they are read
template<class T>
struct DefaultInitAllocator : std::allocator<T>
{
  template<class U>
  struct rebind
  {
    using other = DefaultInitAllocator<U>;
  };
  DefaultInitAllocator() noexcept = default;
  template<class U>
  DefaultInitAllocator(const DefaultInitAllocator<U>&) noexcept
  {
  }
  template<class U>
  void construct(U* p) noexcept(std::is_nothrow_default_constructible<U>::value)
  {
    ::new (static_cast<void*>(p)) U;
  }
  template<class U, class... Args>
  void construct(U* p, Args&&... args)
  {
    ::new (static_cast<void*>(p)) U(std::forward<Args>(args)...);
  }
};

/// dst |= src << shift (bits) in the words [begin, end) of dst, both of the same length and distinct
void orShifted(std::vector<std::uint64_t>& dst, const std::vector<std::uint64_t>& src, std::int64_t shift, Size begin, Size end)
{
  const Size word_shift = (Size)(shift >> 6);
  const int bit_shift = (int)(shift & 63);
  for (Size i = std::max(begin, word_shift); i < end; ++i)
  {
    const Size j = i - word_shift;
    std::uint64_t v = src[j] << bit_shift;
    if (bit_shift != 0 && j > 0) v |= src[j - 1] >> (64 - bit_shift);
    dst[i] |= v;
  }
}
} // namespace

struct FLASHGappedTaggerAlgorithm::BinBitmaps
{
  std::vector<roaring::Roaring> bitmaps; ///< per slot
  /// per position, the end (exclusive) of its run of standard residues in its protein: a window starting there ends at most there
  std::vector<std::uint32_t> stretch_end;
  /// every standard residue weighs more than 0 (with its fixed modifications): the windows from a position then ascend in mass
  bool increasing = true;
  /// per class (positions whose windows fall into the same bins) its positions, ascending, at [class_start[c], class_start[c + 1]) of
  /// class_positions; the bitmaps hold the classes
  std::vector<std::uint32_t> class_start, class_positions;
  /// whether the bitmaps hold classes; else positions (the classes are then not kept: they would save little, and cost the search time)
  bool by_class = false;
};

FLASHGappedTaggerAlgorithm::FLASHGappedTaggerAlgorithm() : DefaultParamHandler("FLASHGappedTaggerAlgorithm")
{
  defaults_.setValue("max_gap_mass", 5000.0,
                     "Largest residue mass a gapped tag spans, from its lowest to its highest mass (Da); the protein windows are indexed up "
                     "to this mass. Fragments of native top-down spectra are often 8-20 residues apart, so a tag of min_tag_size masses "
                     "needs several kDa.");
  defaults_.setMinFloat("max_gap_mass", 100.0);
  defaults_.setValue("min_tag_size", 4,
                     "Smallest number of masses in a gapped tag. Gaps of many residues are sums of residues almost always, so a short tag "
                     "lands on a decoy about as often as on the right protein (with 3, nearly always; with 4, often in crowded spectra). In "
                     "FLASHTnT's search cascade (search_cascade, the default) gapped tags search only the spectra the other sources did not "
                     "identify, so their chance landings take no candidate place of another source, and 4 identifies the most (Eclip_1480: "
                     "1431 proteoforms vs 1418 with 5-7, B. theta entrapment 10 vs 10).");
  defaults_.setMinInt("min_tag_size", 3);
  defaults_.setValue("max_tag_size", 4,
                     "Largest number of masses in a gapped tag. Tags of more masses than min_tag_size are searched first, larger first; with "
                     "min_tag_size 4 they added no identification on Eclip_1480 (4-7: the same proteoforms as 4 alone) and only time.");
  defaults_.setMinInt("max_tag_size", 3);
  defaults_.setValue("beam_width", 1000, "Number of gapped tags of each size proposed per spectrum, highest summed Qscore first.");
  defaults_.setMinInt("beam_width", 1);
  defaults_.setValue("top_n", 400, "Number of masses per spectrum (highest Qscore) used for gapped tags.");
  defaults_.setMinInt("top_n", 3);
  defaults_.setValue("stop_at_first_size", "false",
                     "Use only the largest tag size that lands anywhere (as in GappedFiltration); false: every size, and the protein score ranks "
                     "the candidates.");
  defaults_.setValidStrings("stop_at_first_size", {"true", "false"});
  defaults_.setValue("skip_consecutive", "true",
                     "Drop the gapped tags whose every gap is one residue and no sum of two (a sequence tag of the same masses lands there), so "
                     "that the beam holds tags with longer gaps. A gap that is also a sum of two residues (GG = N, GA = Q, GV ~ R, GE ~ W) is "
                     "kept: a sequence tag reads it as the single residue only.");
  defaults_.setValidStrings("skip_consecutive", {"true", "false"});
  defaults_.setValue("bin_width", 0.1, "Mass bin width of the protein window index (Da). A tolerance window is looked up in every bin it touches.");
  defaults_.setMinFloat("bin_width", 0.001);
  defaults_.addTag("bin_width", "advanced");
  defaultsToParam_();
}

void FLASHGappedTaggerAlgorithm::updateMembers_()
{
  max_gap_mass_ = param_.getValue("max_gap_mass");
  min_tag_size_ = param_.getValue("min_tag_size");
  max_tag_size_ = std::max(min_tag_size_, (int)param_.getValue("max_tag_size"));
  beam_width_ = param_.getValue("beam_width");
  top_n_ = param_.getValue("top_n");
  stop_at_first_size_ = param_.getValue("stop_at_first_size").toString() == "true";
  skip_consecutive_ = param_.getValue("skip_consecutive").toString() == "true";
  bin_width_ = param_.getValue("bin_width");
}

Size FLASHGappedTaggerAlgorithm::getIndexBytes() const
{
  Size bitmap_bytes = 0;
  if (bins_)
  {
    for (const auto& b : bins_->bitmaps) bitmap_bytes += b.getSizeInBytes(false);
    bitmap_bytes += (bins_->class_start.size() + bins_->class_positions.size() + bins_->stretch_end.size()) * sizeof(std::uint32_t);
  }
  return bitmap_bytes + slot_count_.size() * sizeof(std::uint64_t) + slot_.size() * sizeof(std::uint32_t) + cum_mass_.size() * sizeof(double) + valid_.size() + plausible_bits_.size() * sizeof(std::uint64_t)
         + plausible_rank_.size() * sizeof(std::uint32_t);
}

void FLASHGappedTaggerAlgorithm::buildIndex(const std::vector<std::string>& protein_seqs, const std::vector<std::vector<std::pair<int, double>>>* fixed)
{
  double aa_mass[128] = {0};
  for (const char* c = standard_residues; *c; ++c)
  {
    aa_mass[(int)*c] = ResidueDB::getInstance()->getResidue(*c)->getMonoWeight(Residue::Internal);
  }

  // residues concatenated
  Size total = 0;
  for (const auto& s : protein_seqs) total += s.size();
  // positions, classes and postings are 32-bit numbers (also in the bitmaps), and the largest one marks a position without a class
  if (total >= (Size)std::numeric_limits<std::uint32_t>::max())
  {
    throw Exception::InvalidSize(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, total,
                                 "the gapped tag index holds fewer than 4294967295 residues; search a smaller database or without gapped tags");
  }
  cum_mass_.assign(total + 1, 0);
  valid_.assign(total, 0);
  offsets_.assign(1, 0);
  offsets_.reserve(protein_seqs.size() + 1);
  Size pos = 0;
  for (Size k = 0; k < protein_seqs.size(); k++)
  {
    const auto& s = protein_seqs[k];
    const Size first = pos;
    for (char ch : s)
    {
      const int c = std::toupper((unsigned char)ch);
      const double m = c < 128 ? aa_mass[c] : 0;
      valid_[pos] = m > 0;
      cum_mass_[pos + 1] = cum_mass_[pos] + m;
      ++pos;
    }
    // fixed modifications: added to the residue sums from their residue on (a non-standard residue keeps none)
    if (fixed != nullptr && k < fixed->size() && ! (*fixed)[k].empty())
    {
      std::vector<double> extra(s.size(), 0.0);
      for (const auto& [p, mass] : (*fixed)[k])
      {
        if (p >= 0 && p < (int)s.size() && valid_[first + p]) extra[p] += mass;
      }
      double added = 0;
      for (Size i = 0; i < s.size(); i++)
      {
        added += extra[i];
        cum_mass_[first + i + 1] += added;
      }
    }
    offsets_.push_back(pos);
  }

  // every window of 1 .. max_length residues, binned by mass; a non-standard residue ends the windows containing it, and windows
  // never cross proteins
  key_min_ = 0;
  key_max_ = key_(max_gap_mass_);
  const int max_length = (int)(max_gap_mass_ / min_residue_mass);
  const Size n_bins = (Size)key_max_ + 1, n_proteins = offsets_.size() - 1;
  int threads = 1;
#ifdef _OPENMP
  if (! omp_in_parallel()) threads = std::max(1, omp_get_max_threads());
#endif
  auto bins = std::make_shared<BinBitmaps>();
  bins->stretch_end.assign(total, 0);
  for (Size k = 0; k < n_proteins; ++k)
  {
    Size end = offsets_[k + 1];
    for (Size i = end; i-- > offsets_[k];)
    {
      if (! valid_[i]) end = i;
      bins->stretch_end[i] = (std::uint32_t)end;
      bins->increasing = bins->increasing && (! valid_[i] || cum_mass_[i + 1] > cum_mass_[i]);
    }
  }
  const auto& stretch_end = bins->stretch_end;
  // the bins of the windows starting at a (standard) position, in window order: they end within its run of standard residues and at most
  // max_length residues on, the last at or below the heaviest bin
  auto forEachKey = [&](Size start, auto&& f) {
    const Size last = std::min<Size>(stretch_end[start], start + (Size)max_length);
    const double base = cum_mass_[start];
    for (Size stop = start + 1; stop <= last; ++stop)
    {
      const std::int64_t key = key_(cum_mass_[stop] - base);
      if (key > key_max_) break;
      if (key < key_min_) continue; // a window made lighter than the first bin by negative fixed masses has no bin
      f(key);
    }
  };

  // Positions whose windows fall into the same bins are one class (a database of proteoforms repeats its proteins, with a fixed
  // modification or a variant elsewhere: human UniProtKB XML, 223302 entries, has 28.6 million classes of 172.6 million positions). The bins
  // hold the classes, numbered by their first position; a class stands for all its positions, so every set of positions the search reads
  // from the bins is that of the original positions. Classes are found by a hash of the bins of each position and confirmed bin by bin.
  // per position, its class (max: none, a non-standard residue)
  std::vector<std::uint32_t> class_of(total, std::numeric_limits<std::uint32_t>::max());
  {
    std::vector<std::uint64_t> hash(total, 0);
#pragma omp parallel for schedule(dynamic, 4096) if (threads > 1)
    for (long p = 0; p < (long)total; ++p)
    {
      if (! valid_[p]) continue;
      std::uint64_t h = 0x9E3779B97F4A7C15ULL;
      forEachKey((Size)p, [&h](std::int64_t key) {
        std::uint64_t x = h ^ (std::uint64_t)key;
        x ^= x >> 33;
        x *= 0xFF51AFD7ED558CCDULL;
        x ^= x >> 33;
        x *= 0xC4CEB9FE1A85EC53ULL;
        h = x ^ (x >> 33);
      });
      hash[p] = h;
    }
    // positions grouped by the top bits of their hash, ascending in each group (counted per block of positions, then placed)
    constexpr int group_bits = 12;
    const Size n_groups = Size(1) << group_bits, block = Size(1) << 20, n_blocks = (total + block - 1) / block;
    auto groupOf = [&](Size p) { return (Size)(hash[p] >> (64 - group_bits)); };
    std::vector<std::uint64_t> cursor(n_blocks * n_groups, 0);
#pragma omp parallel for schedule(dynamic, 1) if (threads > 1)
    for (long b = 0; b < (long)n_blocks; ++b)
    {
      for (Size p = (Size)b * block; p < std::min(total, (Size)(b + 1) * block); ++p)
      {
        if (valid_[p]) ++cursor[(Size)b * n_groups + groupOf(p)];
      }
    }
    std::vector<std::uint64_t> group_start(n_groups + 1, 0);
    std::uint64_t placed = 0;
    for (Size g = 0; g < n_groups; ++g)
    {
      group_start[g] = placed;
      for (Size b = 0; b < n_blocks; ++b)
      {
        const std::uint64_t count = cursor[b * n_groups + g];
        cursor[b * n_groups + g] = placed;
        placed += count;
      }
    }
    group_start[n_groups] = placed;
    std::vector<std::uint32_t> grouped(placed);
#pragma omp parallel for schedule(dynamic, 1) if (threads > 1)
    for (long b = 0; b < (long)n_blocks; ++b)
    {
      for (Size p = (Size)b * block; p < std::min(total, (Size)(b + 1) * block); ++p)
      {
        if (valid_[p]) grouped[cursor[(Size)b * n_groups + groupOf(p)]++] = (std::uint32_t)p;
      }
    }
    cursor.clear();
    cursor.shrink_to_fit();
    // in each group, by hash (stably: ascending positions within a hash); a position joins the first earlier class of its hash whose
    // first position has the same bins, else it starts a class (class_of: the first position of its class, for now)
    auto sameKeys = [&](Size a, Size b) {
      const Size last_a = std::min<Size>(stretch_end[a], a + (Size)max_length), last_b = std::min<Size>(stretch_end[b], b + (Size)max_length);
      Size sa = a + 1, sb = b + 1;
      for (;; ++sa, ++sb)
      {
        const bool more_a = sa <= last_a, more_b = sb <= last_b;
        const std::int64_t ka = more_a ? key_(cum_mass_[sa] - cum_mass_[a]) : key_max_ + 1;
        const std::int64_t kb = more_b ? key_(cum_mass_[sb] - cum_mass_[b]) : key_max_ + 1;
        const bool end_a = ka > key_max_, end_b = kb > key_max_;
        if (end_a || end_b) return end_a && end_b;
        if (ka != kb) return false;
      }
    };
#pragma omp parallel for schedule(dynamic, 8) if (threads > 1)
    for (long g = 0; g < (long)n_groups; ++g)
    {
      auto first = grouped.begin() + (std::ptrdiff_t)group_start[g], last = grouped.begin() + (std::ptrdiff_t)group_start[g + 1];
      std::stable_sort(first, last, [&](std::uint32_t a, std::uint32_t b) { return hash[a] < hash[b]; });
      std::vector<std::uint32_t> firsts; // the classes of the current hash, by their first positions
      for (auto it = first; it != last;)
      {
        auto run_end = it;
        while (run_end != last && hash[*run_end] == hash[*it]) ++run_end;
        firsts.clear();
        for (; it != run_end; ++it)
        {
          const std::uint32_t p = *it;
          std::uint32_t joined = p;
          for (std::uint32_t f : firsts)
          {
            if (sameKeys(f, p))
            {
              joined = f;
              break;
            }
          }
          if (joined == p) firsts.push_back(p);
          class_of[p] = joined;
        }
      }
    }
  }
  // classes numbered by their first positions; their positions ascending in each
  std::uint32_t n_classes = 0;
  for (Size p = 0; p < total; ++p)
  {
    auto& c = class_of[p];
    if (c == std::numeric_limits<std::uint32_t>::max()) continue;
    c = c == (std::uint32_t)p ? n_classes++ : class_of[c];
  }
  bins->class_start.assign((Size)n_classes + 1, 0);
  for (Size p = 0; p < total; ++p)
  {
    if (class_of[p] != std::numeric_limits<std::uint32_t>::max()) ++bins->class_start[class_of[p] + 1];
  }
  for (Size c = 0; c < n_classes; ++c) bins->class_start[c + 1] += bins->class_start[c];
  bins->class_positions.resize(bins->class_start[n_classes]);
  {
    std::vector<std::uint32_t> fill(bins->class_start.begin(), bins->class_start.end() - 1);
    for (Size p = 0; p < total; ++p)
    {
      if (class_of[p] != std::numeric_limits<std::uint32_t>::max()) bins->class_positions[fill[class_of[p]]++] = (std::uint32_t)p;
    }
  }
  std::vector<std::uint32_t>().swap(class_of);
  // classes when they are at most 80% of the positions (human UniProtKB XML: 17%; human FASTA: 98%)
  bins->by_class = (Size)n_classes * 5 <= bins->class_positions.size() * 4;
  if (! bins->by_class)
  {
    std::vector<std::uint32_t>().swap(bins->class_start);
    std::vector<std::uint32_t>().swap(bins->class_positions);
  }
  const bool by_class = bins->by_class;
  const auto& class_start = bins->class_start;
  const auto& class_positions = bins->class_positions;

  // the classes (positions) in chunks of equal numbers, counted and filled in parallel: a bin receives the classes of the chunks in chunk
  // order, so they stay ascending
  const int n_chunks = threads;
  const Size n_items = by_class ? (Size)n_classes : total;
  std::vector<Size> chunk_begin(n_chunks + 1, n_items);
  for (int c = 0; c < n_chunks; ++c) chunk_begin[c] = n_items * c / n_chunks;
  // per chunk and bin the number of windows, then where the next window goes in the classes of the bin
  std::vector<std::vector<std::uint64_t>> counts(n_chunks, std::vector<std::uint64_t>(n_bins, 0));
  // the classes of the windows grouped by bin, ascending in each (staged for the bitmaps)
  std::vector<std::uint64_t> post_offsets;
  std::vector<std::uint32_t, DefaultInitAllocator<std::uint32_t>> postings; // written in full by the second pass before any read
  // first pass counts the windows per bin, the second fills the classes
  auto enumerate = [&](int chunk, bool fill) {
    auto& cursor = counts[chunk];
    for (Size c = chunk_begin[chunk]; c < chunk_begin[chunk + 1]; ++c)
    {
      if (! by_class && ! valid_[c]) continue;
      forEachKey(by_class ? (Size)class_positions[class_start[c]] : c, [&](std::int64_t key) {
        if (fill) { postings[cursor[(Size)key]++] = (std::uint32_t)c; }
        else { ++cursor[(Size)key]; }
      });
    }
  };
#pragma omp parallel for schedule(dynamic, 1) if (threads > 1)
  for (int c = 0; c < n_chunks; ++c) enumerate(c, false);
  slot_.assign(n_bins, std::numeric_limits<std::uint32_t>::max());
  post_offsets.assign(1, 0);
  for (Size key = 0; key < n_bins; ++key)
  {
    std::uint64_t cursor = post_offsets.back();
    for (auto& chunk_counts : counts)
    {
      const std::uint64_t count = chunk_counts[key];
      chunk_counts[key] = cursor;
      cursor += count;
    }
    if (cursor == post_offsets.back()) continue;
    slot_[key] = (std::uint32_t)(post_offsets.size() - 1);
    post_offsets.push_back(cursor);
  }
  // not zero-filled: the second pass writes every element (it enumerates the windows the first pass counted), and its threads touch the
  // pages first
  postings.clear();
  postings.resize(post_offsets.back());
#pragma omp parallel for schedule(dynamic, 1) if (threads > 1)
  for (int c = 0; c < n_chunks; ++c) enumerate(c, true);
  counts.clear();

  // the classes of each bin as a Roaring bitmap (run containers where they are smaller); its number of positions, those of its classes
  const Size n_slots = post_offsets.size() - 1;
  bins->bitmaps.resize(n_slots);
  slot_count_.assign(n_slots, 0);
#pragma omp parallel for schedule(dynamic, 64) if (threads > 1)
  for (long s = 0; s < (long)n_slots; ++s)
  {
    auto& bitmap = bins->bitmaps[s];
    std::uint64_t positions = 0;
    if (! by_class) positions = post_offsets[s + 1] - post_offsets[s];
    else
    {
      for (std::uint64_t i = post_offsets[s]; i < post_offsets[s + 1]; ++i) positions += class_start[postings[i] + 1] - class_start[postings[i]];
    }
    slot_count_[s] = positions;
    bitmap.addMany((size_t)(post_offsets[s + 1] - post_offsets[s]), postings.data() + post_offsets[s]);
    bitmap.runOptimize();
    bitmap.shrinkToFit();
  }
  bins_ = std::move(bins);

  // sums of 1 .. max_length residues on a 0.1 mDa grid (subset sum by shifted bit sets), with the set bits counted before each word
  plausible_units_ = (std::int64_t)std::llround(max_gap_mass_ * plausible_scale_);
  const Size words = (Size)((plausible_units_ + 1 + 63) / 64);
  std::vector<std::int64_t> units;
  for (const char* c = standard_residues; *c; ++c)
  {
    units.push_back((std::int64_t)std::llround(aa_mass[(int)*c] * plausible_scale_));
  }
  std::sort(units.begin(), units.end());
  units.erase(std::unique(units.begin(), units.end()), units.end());
  std::vector<std::uint64_t> current(words, 0), next(words, 0);
  plausible_bits_.assign(words, 0);
  current[0] = 1;
  const Size tail = (Size)((plausible_units_ + 1) & 63);
  // the words in blocks, in parallel (bits ORed, in any order)
  const Size block_words = 4096;
  const int n_blocks = (int)((words + block_words - 1) / block_words);
  for (int len = 1; len <= max_length; ++len)
  {
    bool any = false;
#pragma omp parallel for schedule(static) reduction(|| : any) if (threads > 1)
    for (int b = 0; b < n_blocks; ++b)
    {
      const Size begin = (Size)b * block_words, end = std::min(words, begin + block_words);
      std::fill(next.begin() + (std::ptrdiff_t)begin, next.begin() + (std::ptrdiff_t)end, 0);
      for (auto u : units) orShifted(next, current, u, begin, end);
      if (tail && end == words) next.back() &= (1ULL << tail) - 1;
      for (Size i = begin; i < end; ++i)
      {
        plausible_bits_[i] |= next[i];
        any = any || next[i] != 0;
      }
    }
    current.swap(next);
    if (! any) break;
  }
  plausible_rank_.assign(words + 1, 0);
  for (Size i = 0; i < words; ++i)
  {
    plausible_rank_[i + 1] = plausible_rank_[i] + (std::uint32_t)std::popcount(plausible_bits_[i]);
  }
}

bool FLASHGappedTaggerAlgorithm::plausible_(double lo, double hi) const
{
  std::int64_t lo_u = (std::int64_t)std::ceil(lo * plausible_scale_), hi_u = (std::int64_t)std::floor(hi * plausible_scale_);
  lo_u = std::max<std::int64_t>(lo_u, 0);
  hi_u = std::min(hi_u, plausible_units_);
  if (hi_u < lo_u) return false;
  // set bits before index i
  auto rank = [this](std::int64_t i) -> std::uint32_t {
    const Size w = (Size)(i >> 6);
    if (w >= plausible_bits_.size()) return plausible_rank_.back();
    const int b = (int)(i & 63);
    const std::uint64_t mask = b == 0 ? 0 : (~0ULL >> (64 - b));
    return plausible_rank_[w] + (std::uint32_t)std::popcount(plausible_bits_[w] & mask);
  };
  return rank(hi_u + 1) > rank(lo_u);
}

void FLASHGappedTaggerAlgorithm::search(const DeconvolvedSpectrum& dspec, double ppm, std::vector<Landing>& landings) const
{
  landings.clear();
  if (! bins_ || slot_count_.empty()) return;
  const double tol = ppm * 1e-6;

  // masses with the highest Qscore, ascending in mass
  struct Node
  {
    double mass;
    double qscore;
    int score;
  };
  std::vector<Node> nodes;
  nodes.reserve(dspec.size());
  for (const auto& pg : dspec)
  {
    nodes.push_back({pg.getMonoMass(), pg.getQscore(), FLASHTaggerAlgorithm::getNodeScore(pg)});
  }
  if ((int)nodes.size() > top_n_)
  {
    std::nth_element(nodes.begin(), nodes.begin() + top_n_, nodes.end(),
                     [](const Node& a, const Node& b) { return a.qscore != b.qscore ? a.qscore > b.qscore : a.mass < b.mass; });
    nodes.resize(top_n_);
  }
  std::sort(nodes.begin(), nodes.end(), [](const Node& a, const Node& b) { return a.mass < b.mass; });
  const int M = (int)nodes.size();
  if (M < min_tag_size_) return;

  // gaps of one residue and of no sum of two (skip_consecutive): the residue masses and the sums of two, ascending. A sum of three or more
  // residues weighs at least 171.07 Da (GGG), where no residue lies within a tolerance, so two suffice.
  std::vector<double> residue_masses, dipeptide_masses;
  if (skip_consecutive_)
  {
    for (const char* c = standard_residues; *c; ++c) residue_masses.push_back(ResidueDB::getInstance()->getResidue(*c)->getMonoWeight(Residue::Internal));
    std::sort(residue_masses.begin(), residue_masses.end());
    for (double a : residue_masses)
    {
      for (double b : residue_masses) dipeptide_masses.push_back(a + b);
    }
    std::sort(dipeptide_masses.begin(), dipeptide_masses.end());
  }
  auto near = [](const std::vector<double>& sorted, double v, double d) {
    const auto it = std::lower_bound(sorted.begin(), sorted.end(), v - d);
    return it != sorted.end() && *it <= v + d;
  };
  // the gap between masses a < b is one residue only (a sequence tag reads it)
  auto oneResidueOnly = [&](double a, double b) {
    const double gap = b - a, d = tol * (a + b);
    return near(residue_masses, gap, d) && ! near(dipeptide_masses, gap, d);
  };

  // mass graph: an edge i -> j when the difference is a sum of residues within the tolerance of both masses
  std::vector<std::vector<int>> fwd(M);
  for (int i = 0; i < M; ++i)
  {
    for (int j = i + 1; j < M; ++j)
    {
      const double gap = nodes[j].mass - nodes[i].mass;
      const double d = tol * (nodes[i].mass + nodes[j].mass);
      if (gap + d < min_residue_mass) continue;
      if (gap - d > max_gap_mass_) break;
      if (! plausible_(gap - d - plausible_margin, gap + d + plausible_margin)) continue;
      fwd[i].push_back(j);
    }
  }
  // longest path (in edges) from each mass: a tag of n masses can start at i only if it is at least n - 1
  std::vector<int> fdepth(M, 0);
  for (int i = M - 1; i >= 0; --i)
  {
    int best = -1;
    for (int j : fwd[i]) best = std::max(best, fdepth[j]);
    fdepth[i] = best + 1;
  }

  // landing per (global start position, series): the largest tag, then the highest Qscore sum
  std::unordered_map<std::uint64_t, Landing> best_landing;
  std::vector<std::uint32_t> result;
  std::vector<int> rows, cand_rows, order, kept;
  std::vector<double> score, cand_score;
  std::vector<std::pair<std::int64_t, std::int64_t>> ranges;
  std::vector<Size> sizes, idx;

  // keep the `width` best rows (score, then row order) of a row-major block, preserving row order
  std::vector<std::uint8_t> consecutive, cand_consecutive; // per beam row: every gap so far is one residue only (skip_consecutive)
  auto keepTop = [&](std::vector<int>& block, std::vector<double>& sc, int cols) {
    const int n_rows = (int)sc.size();
    if (n_rows <= beam_width_) return;
    order.resize(n_rows);
    std::iota(order.begin(), order.end(), 0);
    std::nth_element(order.begin(), order.begin() + beam_width_, order.end(),
                     [&](int a, int b) { return sc[a] != sc[b] ? sc[a] > sc[b] : a < b; });
    order.resize(beam_width_);
    std::sort(order.begin(), order.end());
    for (int r = 0; r < beam_width_; ++r)
    {
      if (order[r] == r) continue;
      std::copy(block.begin() + (std::ptrdiff_t)order[r] * cols, block.begin() + (std::ptrdiff_t)(order[r] + 1) * cols,
                block.begin() + (std::ptrdiff_t)r * cols);
      sc[r] = sc[order[r]];
      if (skip_consecutive_) consecutive[r] = consecutive[order[r]];
    }
    block.resize((Size)beam_width_ * cols);
    sc.resize(beam_width_);
    if (skip_consecutive_) consecutive.resize(beam_width_);
  };

  // Positions (global, ascending) where windows start with a mass in every key range, from the Roaring bitmaps of the bins (a range of
  // a tolerance window touches a few bins; it is narrower than the lightest residue, so it holds a start position at most once): the two
  // ranges of the fewest positions are intersected bitmap by bitmap (the union of the ANDs of their bins), and the positions left are
  // looked up in the bins of the other ranges, from the fewest positions on. The tags of a spectrum share masses (beam rows), so the same
  // two and three smallest ranges recur: their positions are kept per spectrum, keyed by the ranges, up to a number of positions.
  const auto& bitmaps = bins_->bitmaps;
  std::vector<std::vector<std::uint32_t>> range_slots;
  std::map<std::array<std::int64_t, 4>, std::vector<std::uint32_t>> pair_cache;
  std::map<std::array<std::int64_t, 6>, std::vector<std::uint32_t>> triple_cache;
  Size cached = 0; // positions kept in both
  const Size max_cached = Size(1) << 20;
  // at most this many positions in the smallest range are tested on the residue sums instead of intersecting bitmaps (Eclip_1480, gapped
  // tags of 4 masses: stage 2 of the search cascade took 17.6 s with bitmaps only, 16.7 s with 256, 17.4 s with 1024, 24.6 s with 4096)
  constexpr Size direct_max_positions = 256;
  roaring::Roaring both;
  std::vector<const roaring::Roaring*> union_inputs;
  // the bitmaps hold classes of positions (buildIndex): @p classes (ascending) to their positions, ascending
  const auto& class_start = bins_->class_start;
  const auto& class_positions = bins_->class_positions;
  const bool by_class = bins_->by_class;
  std::vector<std::uint32_t> expanded;
  auto toPositions = [&](std::vector<std::uint32_t>& classes) {
    if (! by_class) return;
    expanded.clear();
    for (std::uint32_t c : classes)
      expanded.insert(expanded.end(), class_positions.begin() + class_start[c], class_positions.begin() + class_start[c + 1]);
    if (! std::is_sorted(expanded.begin(), expanded.end())) std::sort(expanded.begin(), expanded.end());
    classes.swap(expanded);
  };
  // the classes (positions) of @p positions in a bin of range k, in place
  auto keepInRange = [&](std::vector<std::uint32_t>& positions, Size k) {
    const auto& bin_slots = range_slots[k];
    Size kept = 0;
    for (std::uint32_t p : positions)
    {
      for (std::uint32_t s : bin_slots)
      {
        if (! bitmaps[s].contains(p)) continue;
        positions[kept++] = p;
        break;
      }
    }
    positions.resize(kept);
  };
  // Whether a window starting at position p (a start in a bin of another range) has its key in range k, as the index decides it: the
  // windows from p end within its run of standard residues and at most max_length residues on, and ascend in mass, so the first with a
  // key at or above the range's low end is found by bisection.
  const int max_length = (int)(max_gap_mass_ / min_residue_mass);
  const auto& stretch_end = bins_->stretch_end;
  auto startsWindowIn = [&](std::uint32_t p, Size k) {
    const std::int64_t lo = std::max(ranges[k].first, key_min_), hi = std::min(ranges[k].second, key_max_);
    const Size last = std::min<Size>(stretch_end[p], (Size)p + (Size)max_length);
    const double base = cum_mass_[p];
    Size a = (Size)p + 1, b = last + 1;
    while (a < b)
    {
      const Size mid = a + (b - a) / 2;
      if (key_(cum_mass_[mid] - base) < lo) a = mid + 1;
      else b = mid;
    }
    return a <= last && key_(cum_mass_[a] - base) <= hi;
  };
  auto intersectRanges = [&]() {
    result.clear();
    range_slots.resize(ranges.size());
    sizes.resize(ranges.size());
    for (Size k = 0; k < ranges.size(); ++k)
    {
      auto& bin_slots = range_slots[k];
      bin_slots.clear();
      sizes[k] = 0;
      for (std::int64_t key = std::max(ranges[k].first, key_min_); key <= std::min(ranges[k].second, key_max_); ++key)
      {
        const auto s = slot_[(Size)key];
        if (s == std::numeric_limits<std::uint32_t>::max()) continue;
        bin_slots.push_back(s);
        sizes[k] += slot_count_[s];
      }
      if (sizes[k] == 0) return;
    }
    idx.resize(ranges.size());
    std::iota(idx.begin(), idx.end(), 0);
    std::stable_sort(idx.begin(), idx.end(), [&](Size a, Size b) { return sizes[a] < sizes[b]; });
    // Few positions in the smallest range: each of them is tested against the other ranges on the residue sums (startsWindowIn), the same
    // positions as the ANDs of the bitmaps, without them. Intersected bin by bin, an AND walks every container of the two bitmaps, and a
    // tag of n masses at 10 ppm takes up to 25 ANDs: they were 65% of the gapped-tag search of Eclip_1480.
    if (idx.size() > 1 && bins_->increasing && sizes[idx[0]] <= direct_max_positions)
    {
      for (std::uint32_t s : range_slots[idx[0]])
      {
        const Size old = result.size();
        result.resize(old + (Size)bitmaps[s].cardinality());
        bitmaps[s].toUint32Array(result.data() + old);
      }
      // a range is narrower than the lightest residue, so a position is in one of its bins at most
      if (by_class) toPositions(result);
      else if (range_slots[idx[0]].size() > 1) std::sort(result.begin(), result.end());
      Size kept = 0;
      for (std::uint32_t p : result)
      {
        bool in_all = true;
        for (Size t = 1; t < idx.size() && in_all; ++t) in_all = startsWindowIn(p, idx[t]);
        if (in_all) result[kept++] = p;
      }
      result.resize(kept);
      return;
    }
    if (idx.size() == 1)
    {
      union_inputs.clear();
      for (std::uint32_t s : range_slots[idx[0]]) union_inputs.push_back(&bitmaps[s]);
      both = roaring::Roaring::fastunion(union_inputs.size(), union_inputs.data());
      result.resize((Size)both.cardinality());
      both.toUint32Array(result.data());
      toPositions(result);
      return;
    }
    const auto [lo0, hi0] = ranges[idx[0]];
    const auto [lo1, hi1] = ranges[idx[1]];
    const std::array<std::int64_t, 4> pair_key {lo0, hi0, lo1, hi1};
    if (const auto it = pair_cache.find(pair_key); it != pair_cache.end()) result = it->second;
    else
    {
      bool first = true;
      for (std::uint32_t a : range_slots[idx[0]])
      {
        for (std::uint32_t b : range_slots[idx[1]])
        {
          if (first) both = bitmaps[a] & bitmaps[b];
          else both |= bitmaps[a] & bitmaps[b];
          first = false;
        }
      }
      result.resize((Size)both.cardinality());
      both.toUint32Array(result.data());
      if (cached + result.size() <= max_cached)
      {
        cached += result.size();
        pair_cache.emplace(pair_key, result);
      }
    }
    Size k = 2;
    if (k < idx.size() && ! result.empty())
    {
      const auto [lo2, hi2] = ranges[idx[2]];
      const std::array<std::int64_t, 6> triple_key {lo0, hi0, lo1, hi1, lo2, hi2};
      if (const auto it = triple_cache.find(triple_key); it != triple_cache.end()) result = it->second;
      else
      {
        keepInRange(result, idx[2]);
        if (cached + result.size() <= max_cached)
        {
          cached += result.size();
          triple_cache.emplace(triple_key, result);
        }
      }
      k = 3;
    }
    for (; k < idx.size() && ! result.empty(); ++k) keepInRange(result, idx[k]);
    toPositions(result);
  };

  for (int n = std::min(max_tag_size_, M); n >= min_tag_size_; --n)
  {
    // beam over paths of n masses, highest summed Qscore first; a path spans at most max_gap_mass
    rows.clear();
    score.clear();
    consecutive.clear();
    for (int i = 0; i < M; ++i)
    {
      if (fdepth[i] < n - 1) continue;
      rows.push_back(i);
      score.push_back(nodes[i].qscore);
      if (skip_consecutive_) consecutive.push_back(1);
    }
    if (rows.empty()) continue;
    keepTop(rows, score, 1);
    for (int k = 2; k <= n && ! score.empty(); ++k)
    {
      const int cols = k - 1;
      cand_rows.clear();
      cand_score.clear();
      cand_consecutive.clear();
      for (Size r = 0; r < score.size(); ++r)
      {
        const int first = rows[r * cols], last = rows[r * cols + cols - 1];
        for (int child : fwd[last])
        {
          const double span = nodes[child].mass - nodes[first].mass;
          if (span - tol * (nodes[child].mass + nodes[first].mass) > max_gap_mass_) break;
          if (fdepth[child] < n - k) continue;
          const bool all_one = skip_consecutive_ && consecutive[r] && oneResidueOnly(nodes[last].mass, nodes[child].mass);
          if (all_one && k == n) continue; // a complete tag of one-residue gaps: a sequence tag
          cand_rows.insert(cand_rows.end(), rows.begin() + (std::ptrdiff_t)r * cols, rows.begin() + (std::ptrdiff_t)(r + 1) * cols);
          cand_rows.push_back(child);
          cand_score.push_back(score[r] + nodes[child].qscore);
          if (skip_consecutive_) cand_consecutive.push_back(all_one ? 1 : 0);
        }
      }
      rows.swap(cand_rows);
      score.swap(cand_score);
      consecutive.swap(cand_consecutive);
      keepTop(rows, score, k);
    }
    if (score.empty()) continue;

    bool landed = false;
    for (Size r = 0; r < score.size(); ++r)
    {
      const int* path = rows.data() + r * n;
      const double base = nodes[path[0]].mass, top = nodes[path[n - 1]].mass;
      for (int series = 0; series < 2; ++series)
      {
        const bool prefix = series == 0;
        // offsets of the masses from the lowest (prefix) or the highest (suffix); every offset is a window starting at one position
        ranges.clear();
        for (int j = 1; j < n; ++j)
        {
          const double m = prefix ? nodes[path[j]].mass : nodes[path[n - 1 - j]].mass;
          const double off = prefix ? m - base : top - m;
          const double d = tol * (m + (prefix ? base : top));
          ranges.emplace_back(key_(off - d), key_(off + d));
        }
        intersectRanges();
        if (result.empty()) continue;
        for (std::uint32_t p : result)
        {
          const Size protein = (Size)(std::upper_bound(offsets_.begin(), offsets_.end(), (Size)p) - offsets_.begin()) - 1;
          const Size protein_end = offsets_[protein + 1];
          // The index bins widen the tolerance of an offset by up to half a bin; the extension places the tag masses within the tolerance
          // itself, and finds no path through a mass outside it. So every offset is checked against the windows starting at p with the
          // exact tolerance, the masses that match are kept (the base always), and the landing is kept if min_tag_size of them remain.
          // The offsets ascend, so the window matching the next one is not shorter.
          kept.clear();
          kept.push_back(prefix ? 0 : n - 1);
          int length = 0;
          for (int j = 1, len = 1; j < n; ++j)
          {
            const int k = prefix ? j : n - 1 - j;
            const double m = nodes[path[k]].mass;
            const double off = prefix ? m - base : top - m;
            const double d = tol * (m + (prefix ? base : top));
            while (len <= max_length && p + len <= protein_end && valid_[p + len - 1] && cum_mass_[p + len] - cum_mass_[p] < off - d) ++len;
            if (len > max_length || p + len > protein_end || ! valid_[p + len - 1]) break;
            if (cum_mass_[p + len] - cum_mass_[p] > off + d) continue;
            kept.push_back(k);
            length = len;
          }
          if ((int)kept.size() < min_tag_size_) continue;
          std::sort(kept.begin(), kept.end()); // ascending in mass, as the path
          const int kn = (int)kept.size();
          double qsum = 0;
          for (int k : kept) qsum += nodes[path[k]].qscore;
          const std::uint64_t id = ((std::uint64_t)p << 1) | (prefix ? 1 : 0);
          auto it = best_landing.find(id);
          if (it != best_landing.end()
              && ((int)it->second.masses.size() > kn || ((int)it->second.masses.size() == kn && it->second.qscore_sum >= qsum)))
          {
            continue;
          }
          Landing l;
          l.protein = protein;
          l.start = (int)(p - offsets_[protein]);
          l.end = l.start + length;
          l.prefix = prefix;
          l.flank_mass = prefix ? cum_mass_[p] - cum_mass_[offsets_[protein]] : cum_mass_[protein_end] - cum_mass_[p + length];
          l.masses.reserve(kn);
          l.scores.reserve(kn);
          for (int k : kept)
          {
            l.masses.push_back(nodes[path[k]].mass);
            l.scores.push_back(nodes[path[k]].score);
          }
          l.qscore_sum = qsum;
          if (it != best_landing.end()) { it->second = std::move(l); }
          else { best_landing.emplace(id, std::move(l)); }
          landed = true;
        }
      }
    }
    if (landed && stop_at_first_size_) break;
  }

  landings.reserve(best_landing.size());
  for (auto& [id, l] : best_landing) landings.push_back(std::move(l));
  std::sort(landings.begin(), landings.end(), [](const Landing& a, const Landing& b) {
    return a.protein != b.protein ? a.protein < b.protein : (a.start != b.start ? a.start < b.start : a.prefix > b.prefix);
  });
}
} // namespace OpenMS
