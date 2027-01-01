// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/INTERFACES/IMSDataConsumer.h>
#include <OpenMS/KERNEL/MSSpectrum.h>

#include <array>
#include <condition_variable>
#include <cstdint>
#include <fstream>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <string>
#include <vector>

namespace OpenMS::OpenDIA
{
  /**
    @brief Run-local spectrum cache: the first raw read writes every MS1 and MS2 spectrum to one flat binary file, later
    passes replay it instead of decoding the raw file again.

    Only the fields the OpenDIA collectors read are kept, at their in-memory precision: RT, MS level, precursor m/z,
    isolation offsets, precursor mobility rectangles (drift time, unit, and lower/upper offsets), peaks
    (m/z double, intensity float), spectrum drift time and its unit, and the first ion-mobility float
    array with its exact name (the name carries the unit). Records are written in arrival order, so a replay delivers
    the same spectra in the same order. An in-memory index (level, RT, isolation window, file offset) allows reading
    the records of selected isolation windows only.

    Replay decodes records on a prefetch thread into a bounded queue while the consumer runs.
    The cache directory is created on construction and removed (with its files) on destruction.
  */
  class SpectrumCache
  {
  public:
    struct Entry
    {
      std::uint64_t offset = 0;      ///< Byte offset of the record in the cache file.
      double rt = 0.0;
      double isolation_low = 0.0;    ///< Lowest isolation window bound over the precursors (MS2; 0 for MS1).
      double isolation_high = 0.0;   ///< Highest isolation window bound over the precursors (MS2; 0 for MS1).
      std::uint32_t peaks = 0;
      std::uint32_t precursor_begin = 0; ///< First entry in precursors() of this record.
      std::uint16_t precursor_count = 0;
      std::uint8_t level = 0;
    };
    /// Precursor m/z and isolation window lower/upper offsets, as stored for one record.
    using Isolation = std::array<double, 3>;

    /// Creates @p directory (and parents). @throws std::runtime_error if it cannot be created or the file not opened.
    explicit SpectrumCache(std::string directory);
    ~SpectrumCache();
    SpectrumCache(const SpectrumCache&) = delete;
    SpectrumCache& operator=(const SpectrumCache&) = delete;

    /// Append one spectrum while writing. @throws std::runtime_error on a write error (the cache is then unusable).
    void append(const MSSpectrum& spectrum);
    /// End writing; the cache becomes replayable. @throws std::runtime_error on a write error.
    void finishWriting();
    /// Mark the cache unusable (e.g. the writing pass was interrupted); its file is removed.
    void discard();

    bool complete() const { return complete_; }
    bool usable() const { return !discarded_; }
    const std::vector<Entry>& index() const { return index_; }
    /// Precursors of all records (Entry::precursor_begin / precursor_count).
    const std::vector<Isolation>& precursors() const { return precursors_; }
    std::uint64_t bytes() const { return bytes_; }
    std::uint64_t peaks() const { return peaks_; }
    const std::string& directory() const { return directory_; }

    /**
      @brief Feed the cached spectra whose MS level is in @p levels to @p consumer, in their original order.
      @param[in,out] consumer Receives the replayed spectra.
      @param[in] levels MS levels to replay.
      @param[in] prefetch Records decoded ahead on a separate thread (0 decodes on the calling thread).
      @param[in] keep If set, only records for which it returns true are fed (the order is kept).
      @throws std::logic_error if the cache is not complete; consumer exceptions are rethrown.
    */
    void replay(Interfaces::IMSDataConsumer& consumer, const std::vector<int>& levels, std::size_t prefetch = 64,
                const std::function<bool(const Entry&)>& keep = {}) const;

  private:
    /// Peak arrays of a record, reused between records.
    struct PeakBuffers
    {
      std::vector<double> mz;
      std::vector<float> intensity;
    };
    void read_(std::ifstream& in, const Entry& entry, PeakBuffers& buffers, MSSpectrum& out) const;

    std::string directory_, file_;
    std::unique_ptr<std::ofstream> out_;
    std::vector<char> out_buffer_;
    std::vector<Entry> index_;
    std::vector<Isolation> precursors_;
    std::vector<std::string> im_names_;
    std::vector<double> scratch_mz_;
    std::vector<float> scratch_intensity_;
    std::uint64_t bytes_ = 0, peaks_ = 0;
    bool complete_ = false, discarded_ = false;
  };

  /**
    @brief Complete spectrum caches kept between the stages of one job (FASTA survey, run, cross-run pass), so that a
    later stage of a run replays its cache instead of reading the raw file again. One cache per run file.

    A cache is kept only while its disk keeps free space for @p reserve more caches of its size (the caches that the
    runs at the same time can write), otherwise it is removed. The kept caches are removed with the store.
    A cache can also be prepared for a run before the run starts (reserve(), then fulfil()): take() for that run waits
    until the preparation ends.
    Thread-safe.
  */
  class SpectrumCacheStore
  {
  public:
    explicit SpectrumCacheStore(std::size_t reserve = 1) : reserve_(reserve) {}
    /// The kept cache of @p run, or null. The store gives it up. While a cache of @p run is in preparation, waits for it.
    std::unique_ptr<SpectrumCache> take(const std::string& run);
    /// Keep @p cache of @p run if it is complete and its disk has the free space (see the class). Returns true if kept;
    /// otherwise the cache is removed.
    bool put(const std::string& run, std::unique_ptr<SpectrumCache> cache);
    /// Start the preparation of a cache of @p run. Returns false (and nothing starts) if the store keeps a cache of
    /// @p run or one is in preparation. Each true return needs one fulfil() call for the same run.
    bool reserve(const std::string& run);
    /// True if the disk of @p directory has free space for one more cache of @p bytes, plus the room that put() keeps
    /// after it. A prepared cache is checked before its disk writes start. False for 0 bytes (no estimate).
    bool roomForAnother(const std::string& directory, std::uint64_t bytes) const;
    /// End the preparation of @p run: keep @p cache as put() does (null keeps nothing). Wakes a take() that waits.
    bool fulfil(const std::string& run, std::unique_ptr<SpectrumCache> cache);
    std::size_t size() const;

  private:
    std::size_t reserve_;
    mutable std::mutex mutex_;
    std::condition_variable prepared_;
    std::map<std::string, std::unique_ptr<SpectrumCache>> caches_;
    std::set<std::string> preparing_;
  };
}
