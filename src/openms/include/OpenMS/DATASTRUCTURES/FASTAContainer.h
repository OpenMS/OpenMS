// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Chris Bielow $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/FORMAT/FASTAFile.h>

#include <functional>
#include <fstream>
#include <unordered_map>
#include <memory>
#include <optional>
#include <utility>
#include <vector>

#include <OpenMS/DATASTRUCTURES/RegularExpression.h>

namespace OpenMS
{

  struct TFI_File; ///< template parameter for file-based FASTA access
  struct TFI_Vector; ///< template parameter for vector-based FASTA access

  /**
  @brief This class allows for a chunk-wise single linear read over a (large) FASTA file, 
         with spurious (since potentially slow) access to earlier entries which are currently
         not in the active chunk.
  
  Internally uses FASTAFile class to read single sequences.

  FASTAContainer supports two template specializations FASTAContainer<TFI_File> and FASTAContainer<TFI_Vector>.
  
  FASTAContainer<TFI_File> will make FASTA entries available chunk-wise from start to end by loading it from a FASTA file.
  This avoids having to load the full file into memory. While loading, the container will
  memorize the file offsets of each entry, allowing to read an arbitrary i'th entry again from disk.
  If possible, only entries from the currently cached chunk should be queried, otherwise access will be slow.
  
  FASTAContainer<TFI_Vector> simply takes an existing vector of FASTAEntries and provides the same interface
  (with a potentially huge speed benefit over FASTAContainer<TFI_File> since it does not need disk access, but at the cost of memory).

  If an algorithm searches through a FASTA file linearly, you can use FASTAContainer<TFI_File> to pre-load a small chunk
  and start working, while loading the next chunk in a background thread and swap it in when the active chunk 
  was processed.

  */
template<typename TBackend>
class FASTAContainer; // prototype

/**
  @brief FASTAContainer<TFI_File> will make FASTA entries available chunk-wise from start to end by loading it from a FASTA file.
  This avoids having to load the full file into memory. While loading, the container will
  memorize the file offsets of each entry, allowing to read an arbitrary i'th entry again from disk.
  If possible, only entries from the currently cached chunk should be queried, otherwise access will be slow.

  Internally uses FASTAFile class to read single sequences.
*/
template<>
class FASTAContainer<TFI_File>
{
public:
  FASTAContainer() = delete;

  /// C'tor with FASTA filename
  FASTAContainer(const std::string& FASTA_file)
    : filename_(FASTA_file)
  {
    f_.readStart(FASTA_file);
  }

  /// how many entries were read and got swapped out already
  size_t getChunkOffset() const
  {
    return chunk_offset_;
  }

  /** @brief Swaps in the background cache of entries, read previously via @p cacheChunk()
      
      If you call this function without a prior call to @p cacheChunk(), the cache will be empty.
      @return true if cache contains data; false if empty
      @note Should be invoked by a single thread, followed by a barrier to sync access of subsequent calls to chunkAt()
  */
  bool activateCache()
  {
    chunk_offset_ += data_fg_.size();
    data_fg_.swap(data_bg_);
    data_bg_.clear(); // just in case someone calls activateCache() multiple times...
    return !data_fg_.empty();
  }

  /** @brief Prefetch a new cache in the background, with up to @p suggested_size entries (or fewer upon reaching end-of-file)

     Call @p activateCache() afterwards to make the data available via @p chunkAt() or @p readAt().
     @param[in] suggested_size Number of FASTA entries to read from disk
     @return true if new data is available; false if background data is empty
  */
  bool cacheChunk(int suggested_size)
  {
    data_bg_.clear();
    data_bg_.reserve(suggested_size);
    FASTAFile::FASTAEntry p;
    for (int i = 0; i < suggested_size; ++i)
    {
      std::streampos spos = f_.position();
      if (!f_.readNext(p)) break;
      data_bg_.push_back(std::move(p));
      offsets_.push_back(spos);
    }
    return !data_bg_.empty();
  }

  /// number of entries in active cache
  size_t chunkSize() const
  {
    return data_fg_.size();
  }

  /** @brief Retrieve a FASTA entry at cache position @p pos (fast)
      
      Requires prior call to activateCache().
      Index @p pos must be smaller than chunkSize().

      @note: can be used by multiple threads at a time (until activateCache() is called)
  */
  const FASTAFile::FASTAEntry& chunkAt(size_t pos) const
  {
    return data_fg_[pos];
  }

  /** @brief Retrieve a FASTA entry at global position @p pos (must not be behind the currently active chunk, but can be smaller)

    This query is fast, if @p pos contains the currently active chunk, and slow (read from disk) for
    earlier entries. Can be used before reaching the end of the file,
    since it will reset the file position after its done reading (if reading from disk is required), but
    must not be used for entries beyond the active chunk (unseen data).

    @param[out] protein Return value
    @param[in] pos Absolute entry number in FASTA file
    @return true if reading was successful; false otherwise (e.g. EOF)
    @throw Exception::IndexOverflow if @p pos is beyond active chunk
    @note: not multi-threading safe (use chunkAt())!
  */
  bool readAt(FASTAFile::FASTAEntry& protein, size_t pos)
  {
    // check if position is currently cached...
    if (chunk_offset_ <= pos && pos < chunk_offset_ + chunkSize())
    {
      protein = data_fg_[pos - chunk_offset_];
      return true;
    }
    // read anew from disk...
    if (pos >= offsets_.size())
    {
      throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, pos, offsets_.size());
    }
    std::streampos spos = f_.position(); // save old position
    if (!f_.setPosition(offsets_[pos])) return false;
    bool r = f_.readNext(protein);
    f_.setPosition(spos); // restore old position
    return r;
  }

  /// is the FASTA file empty?
  bool empty()
  { // trusting the FASTA file can be read...
    return f_.atEnd() && offsets_.empty();
  }

  /// resets reading of the FASTA file, enables fresh reading of the FASTA from the beginning
  void reset()
  {
    offsets_.clear();
    data_fg_.clear();
    data_bg_.clear();
    chunk_offset_ = 0;
    f_.readStart(filename_);
  }


  /** @brief NOT the number of entries in the FASTA file, but merely the number of already read entries (since we do not know how many are still to come)

      @note Data in the background cache is included here, i.e. access to size()-1 using readAt() might be slow 
            if activateCache() was not called yet.
  */
  size_t size() const
  {
    return offsets_.size();
  }

private:
  FASTAFile f_; ///< FASTA file connection
  std::vector<std::streampos> offsets_; ///< internal byte offsets into FASTA file for random access reading of previous entries.
  std::vector<FASTAFile::FASTAEntry> data_fg_; ///< active (foreground) data
  std::vector<FASTAFile::FASTAEntry> data_bg_; ///< prefetched (background) data; will become the next active data
  size_t chunk_offset_ = 0; ///< number of entries before the current chunk
  std::string filename_;///< FASTA file name
};

/**
@brief 
FASTAContainer<TFI_Vector> simply takes an existing vector of FASTAEntries and provides the same interface
with a potentially huge speed benefit over FASTAContainer<TFI_File> since it does not need disk access, but at the cost of memory.

*/
template<>
class FASTAContainer<TFI_Vector>
{
public:
  FASTAContainer() = delete;

  /** @brief C'tor for already existing data (by reference). 
  
   An internal reference will be kept. Make sure the data is not deleted during the lifetime of FASTAContainer

  */
  FASTAContainer(const std::vector<FASTAFile::FASTAEntry>& data)
    : data_(data)
  {
  }

  /// always 0, since this specialization requires/supports no chunking
  size_t getChunkOffset() const
  {
    return 0;
  }

  /** @brief no-op (since data is already fully available as vector)

     @return true only on the first call; false on subsequent calls
  */
  bool activateCache()
  {
    return !std::exchange(activated_, true);
  }

  /** @brief no-op (since data is already fully available as vector)
     @return true only on the first call; false on subsequent calls
  */
  bool cacheChunk(int /*suggested_size*/)
  {
    return !std::exchange(cached_, true);
  }

  /** @brief active data spans the full range, i.e. size of container
      
      @return the size of the underlying vector
  */
  size_t chunkSize() const
  {
    return data_.size();
  }

  /// fast access to chunked (i.e. all) entries
  const FASTAFile::FASTAEntry& chunkAt(size_t pos) const
  {
    return data_[pos];
  }

  /// fast access to an entry
  bool readAt(FASTAFile::FASTAEntry& protein, size_t pos) const
  {
    protein = data_[pos];
    return true;
  }

  /// calls empty() on underlying vector
  bool empty() const
  {
    return data_.empty();
  }

  /// calls size() on underlying vector
  size_t size() const
  {
    return data_.size();
  }

  /// required for template parameters!
  void reset()
  {
    activated_ = false;
    cached_ = false;
  }

private:
  const std::vector<FASTAFile::FASTAEntry>& data_; ///< reference to existing data
  bool activated_ = false; ///< has activateCache() been called (since the last reset())?
  bool cached_ = false; ///< has cacheChunk() been called (since the last reset())?
};

/**
  @brief Helper class for calculations on decoy proteins
*/
class DecoyHelper
{
public:
  struct Result
  {
    bool success; ///< did more than 40% of proteins have the *same* prefix or suffix
    std::string name; ///< on success, what was the decoy string?
    bool is_prefix; ///< on success, was it a prefix or suffix

    bool operator==(const Result& rhs) const = default;
  };

  /**
    @brief struct for intermediate results needed for calculations on decoy proteins
  */
  struct DecoyStatistics
  {
    std::unordered_map<std::string, std::pair<Size, Size>> decoy_count; ///< map decoys to counts of occurrences as prefix/suffix
    std::unordered_map<std::string, std::string> decoy_case_sensitive; ///< map case insensitive strings back to original case (as used in fasta)
    Size all_prefix_occur{0}; ///< number of proteins with found decoy_prefix
    Size all_suffix_occur{0}; ///< number of proteins with found decoy_suffix
    Size all_proteins_count{0}; ///< number of all checked proteins

    bool operator==(const DecoyStatistics& rhs) const = default;
  };

  // decoy strings
  inline static const std::vector<std::string> affixes = { "decoy", "dec", "reverse", "rev", "reversed", "__id_decoy", "xxx", "shuffled", "shuffle", "pseudo", "random" };

  // setup prefix- and suffix regex strings
  inline static const std::string regexstr_prefix = std::string("^(") + ListUtils::concatenate<std::string>(affixes, "_*|") + "_*)";
  inline static const std::string regexstr_suffix = std::string("(_") + ListUtils::concatenate<std::string>(affixes, "*|_") + ")$";

  /**
    @brief Heuristic to determine the decoy string given a set of protein names

    For tested decoy strings see DecoyHelper::affixes.
    Both prefix and suffix is tested and if one of the candidates above is found in at least 40% of all proteins,
    it is returned as the winner (see DecoyHelper::Result).

    @param[in,out] proteins The protein accessions to inspect.
    @param[in] quiet If true, suppress the ERROR/WARN log messages emitted when no
                 decoy string can be determined. Useful for callers that treat a
                 negative result as a normal outcome (e.g. a target-only database)
                 and handle it themselves.
  */
  template<typename T>
  static Result findDecoyString(FASTAContainer<T>& proteins, bool quiet = false)
  {
    // calls function to search for decoys in input data
    DecoyStatistics decoy_stats = countDecoys(proteins);

    // DEBUG ONLY: print counts of found decoys
    for (const auto &a : decoy_stats.decoy_count)
    {
      OPENMS_LOG_DEBUG << a.first << "\t" << a.second.first << "\t" << a.second.second << std::endl;
    }

    // less than 40% of proteins are decoys -> won't be able to determine a decoy string and its position
    // return default values
    if (static_cast<double>(decoy_stats.all_prefix_occur + decoy_stats.all_suffix_occur) < 0.4 * static_cast<double>(decoy_stats.all_proteins_count))
    {
      if (!quiet) OPENMS_LOG_ERROR << "Unable to determine decoy string (not enough occurrences; <40%)!" << std::endl;
      return {false, "?", true};
    }

    if (decoy_stats.all_prefix_occur == decoy_stats.all_suffix_occur)
    {
      if (!quiet) OPENMS_LOG_ERROR << "Unable to determine decoy string (prefix and suffix occur equally often)!" << std::endl;
      return {false, "?", true};
    }

    // Decoy affix occurred at least 80% of all prefixes (suffixes) + observed in at least 40% of all proteins -> set it as decoy prefix (suffix)
    const auto find_affix = [&](bool is_prefix) -> std::optional<Result>
    {
      const Size all_affix_occur = is_prefix ? decoy_stats.all_prefix_occur : decoy_stats.all_suffix_occur;
      const char* affix_type = is_prefix ? "prefix" : "suffix";
      for (const auto& [case_insensitive_decoy_string, prefix_suffix_counts] : decoy_stats.decoy_count)
      {
        const Size affix_occur = is_prefix ? prefix_suffix_counts.first : prefix_suffix_counts.second;
        double freq_affix = static_cast<double>(affix_occur) / static_cast<double>(all_affix_occur);
        double freq_affix_in_proteins = static_cast<double>(affix_occur) / static_cast<double>(decoy_stats.all_proteins_count);

        if (freq_affix >= 0.8 && freq_affix_in_proteins >= 0.4)
        {
          if (!quiet && affix_occur != all_affix_occur)
          {
            OPENMS_LOG_WARN << "More than one decoy " << affix_type << " observed!" << std::endl;
            OPENMS_LOG_WARN << "Using most frequent decoy " << affix_type << " (" << (int)(freq_affix * 100) << "%)" << std::endl;
          }
          return Result{true, decoy_stats.decoy_case_sensitive[case_insensitive_decoy_string], is_prefix};
        }
      }
      return std::nullopt;
    };
    if (auto result = find_affix(true)) { return *result; }
    if (auto result = find_affix(false)) { return *result; }

    if (!quiet) OPENMS_LOG_ERROR << "Unable to determine decoy string and its position. Please provide a decoy string and its position as parameters." << std::endl;
    return {false, "?", true};
  }

  /**
  @brief Function to count the occurrences of decoy strings in a given set of protein names

  For tested decoy strings see DecoyHelper::affixes.
  Returns all data needed for interpretation (see DecoyHelper::DecoyStatistics).
  */
  template<typename T>
  static DecoyStatistics countDecoys(FASTAContainer<T>& proteins)
  {
    // common decoy strings in FASTA files
    // note: decoy prefixes/suffices must be provided in lower case

    DecoyStatistics ds;

    // setup regexes
    const RegularExpression pattern_prefix(regexstr_prefix);
    const RegularExpression pattern_suffix(regexstr_suffix);

    constexpr size_t PROTEIN_CACHE_SIZE = 4e5;

    while (true)
    {
      proteins.cacheChunk(PROTEIN_CACHE_SIZE);
      if (!proteins.activateCache()) break;

      auto prot_count = (SignedSize)proteins.chunkSize();
      ds.all_proteins_count += prot_count;

      std::string sm;
      for (SignedSize i = 0; i < prot_count; ++i)
      {
        const std::string& seq = proteins.chunkAt(i).identifier;
        const std::string seq_lower = StringUtils::toLowered(seq);

        // search for prefix; count it and store observed (case sensitive and with special characters)
        if (pattern_prefix.search(seq_lower, &sm))
        {
          ++ds.all_prefix_occur;
          ++ds.decoy_count[sm].first;
          ds.decoy_case_sensitive[sm] = StringUtils::prefix(seq, sm.length());
        }

        // search for suffix; count it and store observed (case sensitive and with special characters)
        if (pattern_suffix.search(seq_lower, &sm))
        {
          ++ds.all_suffix_occur;
          ++ds.decoy_count[sm].second;
          ds.decoy_case_sensitive[sm] = StringUtils::suffix(seq, sm.length());
        }
      }
    }
    return ds;
  }
};

} // namespace OpenMS

