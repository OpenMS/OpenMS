// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Hendrik Weisser $
// $Authors: Marc Sturm, Hendrik Weisser $
// -------------------------------------------------------------------------

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <mutex>
#include <shared_mutex>
#include <sstream>

#include <OpenMS/METADATA/MetaInfoRegistry.h>

using namespace std;

namespace OpenMS
{

  namespace
  {
    /// Guards the members of all registries (in practice only MetaInfo's global one). Lookups that miss the
    /// thread's cache (see LookupCache) share the lock, so that concurrent readers do not block each other. Kept
    /// out of the header, which nearly every OpenMS file includes, and never destroyed, so that registries stay
    /// usable while objects with static storage duration are destroyed.
    std::shared_mutex& registryMutex()
    {
      static std::shared_mutex* mutex = new std::shared_mutex();
      return *mutex;
    }

    /// The versions a thread's cached lookups are valid for, each on a cache line of its own (read by every lookup,
    /// written rarely). Constant-initialized: usable before and after any dynamic initialization or destruction.
    struct alignas(64) Version
    {
      std::atomic<std::uint64_t> value{1};
    };
    /// Changes whenever a registry is constructed, assigned or destroyed. A registry numbers its names anew only in
    /// operator=, and a registry at the address of a destroyed one is another registry; with any other change the
    /// index of a registered name stays what it is (a registry only adds names).
    Version layout_version;
    /// Changes whenever a name is registered (in any registry, under the unique lock): a name looked up and not
    /// found may be registered since.
    Version names_version;

    /// A thread's cache of the name lookups of one registry (registerName() of a registered name, getIndex()),
    /// which then take no lock and write no shared cache line. Holding @p layout (layout_version when it was
    /// filled), it is valid as long as layout_version still has that value: a cached index is then the one the
    /// registry holds. A name that was not found is cached with names_version, and is valid only as long as that
    /// is unchanged.
    struct LookupCache
    {
      struct Entry
      {
        UInt index;          ///< UInt(-1): not registered at version @p names
        std::uint64_t names; ///< names_version when an unregistered name was looked up
      };
      const MetaInfoRegistry* registry = nullptr;
      std::uint64_t layout = 0;
      std::unordered_map<std::string, Entry> entries;
    };

    /// A cache holds at most this many names (and starts anew when full), which bounds the memory of a thread that
    /// looks up many names that are never registered
    constexpr std::size_t MAX_CACHED_NAMES = 4096;

    // The cache of the calling thread: trivially destructible handles, so that they stay readable while the
    // thread's other thread-local objects are destroyed (a lookup then takes the lock)
    thread_local LookupCache* thread_cache = nullptr;
    thread_local bool thread_cache_ended = false;

    /// Deletes the thread's cache when the thread ends
    struct LookupCacheEnd
    {
      ~LookupCacheEnd()
      {
        delete thread_cache;
        thread_cache = nullptr;
        thread_cache_ended = true;
      }
    };

    /// The calling thread's cache; nullptr once its thread-local objects are being destroyed
    LookupCache* lookupCache()
    {
      if (thread_cache != nullptr) { return thread_cache; }
      if (thread_cache_ended) { return nullptr; }
      thread_local LookupCacheEnd end; // (constructed once, on this first use: deletes the cache when the thread ends)
      thread_cache = new LookupCache();
      return thread_cache;
    }

    /// The index of @p name in @p registry from the calling thread's cache, without a lock: true if it was cached
    /// and is still valid (@p index set; UInt(-1) for a name not registered), false if it has to be looked up
    bool cachedIndex(const MetaInfoRegistry* registry, const std::string& name, UInt& index)
    {
      const LookupCache* cache = lookupCache();
      if (cache == nullptr || cache->registry != registry || cache->layout != layout_version.value.load(std::memory_order_acquire))
      {
        return false;
      }
      const auto it = cache->entries.find(name);
      if (it == cache->entries.end()) { return false; }
      if (it->second.index == UInt(-1) && it->second.names != names_version.value.load(std::memory_order_acquire)) { return false; }
      index = it->second.index;
      return true;
    }

    /// Caches the index of @p name in @p registry (UInt(-1): not registered) for the calling thread. Called under the
    /// registry lock (shared or unique), so the versions read here are those of the state the index was read from.
    /// Best effort: a cache that cannot grow is left as it is.
    void remember(const MetaInfoRegistry* registry, const std::string& name, UInt index) noexcept
    {
      try
      {
        LookupCache* cache = lookupCache();
        if (cache == nullptr) { return; }
        const std::uint64_t layout = layout_version.value.load(std::memory_order_relaxed);
        if (cache->registry != registry || cache->layout != layout || cache->entries.size() >= MAX_CACHED_NAMES)
        {
          cache->entries.clear();
          cache->registry = registry;
          cache->layout = layout;
        }
        cache->entries.insert_or_assign(name, LookupCache::Entry{index, names_version.value.load(std::memory_order_relaxed)});
      }
      catch (...)
      {
      }
    }
  }

  MetaInfoRegistry::MetaInfoRegistry() :
    next_index_(1024), 
    name_to_index_(), 
    index_to_name_(), 
    index_to_description_(), 
    index_to_unit_()
  {
    name_to_index_["isotopic_range"] = 1;
    index_to_name_[1] = "isotopic_range";
    index_to_description_[1] = "consecutive numbering of the peaks in an isotope pattern. 0 is the monoisotopic peak";
    index_to_unit_[1] = "";

    name_to_index_["cluster_id"] = 2;
    index_to_name_[2] = "cluster_id";
    index_to_description_[2] = "consecutive numbering of isotope clusters in a spectrum";
    index_to_unit_[2] = "";

    name_to_index_["label"] = 3;
    index_to_name_[3] = "label";
    index_to_description_[3] = "label e.g. shown in visualization";
    index_to_unit_[3] = "";

    name_to_index_["icon"] = 4;
    index_to_name_[4] = "icon";
    index_to_description_[4] = "icon shown in visualization";
    index_to_unit_[4] = "";

    name_to_index_["color"] = 5;
    index_to_name_[5] = "color";
    index_to_description_[5] = "color used for visualization e.g. #FF00FF for purple";
    index_to_unit_[5] = "";

    name_to_index_["RT"] = 6;
    index_to_name_[6] = "RT";
    index_to_description_[6] = "the retention time of an identification";
    index_to_unit_[6] = "";

    name_to_index_["MZ"] = 7;
    index_to_name_[7] = "MZ";
    index_to_description_[7] = "the MZ of an identification";
    index_to_unit_[7] = "";

    name_to_index_["predicted_RT"] = 8;
    index_to_name_[8] = "predicted_RT";
    index_to_description_[8] = "the predicted retention time of a peptide hit";
    index_to_unit_[8] = "";

    name_to_index_["predicted_RT_p_value"] = 9;
    index_to_name_[9] = "predicted_RT_p_value";
    index_to_description_[9] = "the predicted RT p-value of a peptide hit";
    index_to_unit_[9] = "";

    name_to_index_["spectrum_reference"] = 10;
    index_to_name_[10] = "spectrum_reference";
    index_to_description_[10] = "Reference to a spectrum or feature number";
    index_to_unit_[10] = "";

    name_to_index_["ID"] = 11;
    index_to_name_[11] = "ID";
    index_to_description_[11] = "Some type of identifier";
    index_to_unit_[11] = "";

    name_to_index_["low_quality"] = 12;
    index_to_name_[12] = "low_quality";
    index_to_description_[12] = "Flag which indicates that some entity has a low quality (e.g. a feature pair)";
    index_to_unit_[12] = "";

    name_to_index_["charge"] = 13;
    index_to_name_[13] = "charge";
    index_to_description_[13] = "Charge of a feature or peak";
    index_to_unit_[13] = "";
    layout_version.value.fetch_add(1, std::memory_order_acq_rel); // (perhaps at the address of a destroyed registry)
  }

  MetaInfoRegistry::MetaInfoRegistry(const MetaInfoRegistry& rhs)
  {
    *this = rhs;
  }

  MetaInfoRegistry::~MetaInfoRegistry()
  {
    layout_version.value.fetch_add(1, std::memory_order_acq_rel); // (the caches of this registry are void)
  }

  MetaInfoRegistry& MetaInfoRegistry::operator=(const MetaInfoRegistry& rhs)
  {
    if (this == &rhs)
    {
      return *this;
    }
    std::unique_lock<std::shared_mutex> lock(registryMutex()); // guards rhs as well
    // (the names are numbered anew; first, so that a copy that fails half-way leaves no cached index: no lookup fills
    // a cache while the lock is held)
    layout_version.value.fetch_add(1, std::memory_order_acq_rel);
    next_index_ = rhs.next_index_;
    name_to_index_ = rhs.name_to_index_;
    index_to_name_ = rhs.index_to_name_;
    index_to_description_ = rhs.index_to_description_;
    index_to_unit_ = rhs.index_to_unit_;
    return *this;
  }

  UInt MetaInfoRegistry::registerName(const std::string& name, const std::string& description, const std::string& unit)
  {
    // Nearly all calls are for names that are registered already: those come from the thread's cache, or are
    // looked up under the shared lock.
    UInt cached;
    if (cachedIndex(this, name, cached) && cached != UInt(-1))
    {
      return cached;
    }
    {
      std::shared_lock<std::shared_mutex> lock(registryMutex());
      MapString2IndexType::const_iterator it = name_to_index_.find(name);
      if (it != name_to_index_.end())
      {
        remember(this, name, it->second);
        return it->second;
      }
    }
    // A new name. Every meta value name passes here before it is used, so this is the one place where
    // names are checked: they are written to files unchanged (e.g. as attributes of XML documents that
    // are declared as ISO-8859-1), so only ASCII is allowed.
    if (std::any_of(name.begin(), name.end(), [](unsigned char c) { return c >= 0x80; }))
    {
      throw Exception::InvalidMetaValueName(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name);
    }
    std::unique_lock<std::shared_mutex> lock(registryMutex());
    // another thread may have registered the name in between
    const auto [it, inserted] = name_to_index_.try_emplace(name, next_index_);
    if (!inserted)
    {
      return it->second;
    }
    try
    {
      index_to_name_[next_index_] = name;
      index_to_description_[next_index_] = description;
      index_to_unit_[next_index_] = unit;
    }
    catch (...)
    {
      // (a name half registered would keep next_index_, which the next new name would get as well, and other threads'
      // cached misses would stay valid)
      name_to_index_.erase(it);
      index_to_name_.erase(next_index_);
      index_to_description_.erase(next_index_);
      index_to_unit_.erase(next_index_);
      throw;
    }
    names_version.value.fetch_add(1, std::memory_order_acq_rel); // (the caches' unregistered names are void)
    remember(this, name, next_index_);
    return next_index_++;
  }

  void MetaInfoRegistry::setDescription(UInt index, const std::string& description)
  {
    std::unique_lock<std::shared_mutex> lock(registryMutex());
    MapIndex2StringType::iterator pos = index_to_description_.find(index);
    if (pos == index_to_description_.end())
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Unregistered index!",StringUtils::toStr(index));
    }
    pos->second = description;
  }

  void MetaInfoRegistry::setDescription(const std::string& name, const std::string& description)
  {
    std::unique_lock<std::shared_mutex> lock(registryMutex());
    MapString2IndexType::iterator pos = name_to_index_.find(name);
    if (pos == name_to_index_.end())
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Unregistered name!", name);
    }
    index_to_description_[pos->second] = description;
  }

  void MetaInfoRegistry::setUnit(UInt index, const std::string& unit)
  {
    std::unique_lock<std::shared_mutex> lock(registryMutex());
    MapIndex2StringType::iterator pos = index_to_unit_.find(index);
    if (pos == index_to_unit_.end())
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Unregistered index!",StringUtils::toStr(index));
    }
    pos->second = unit;
  }

  void MetaInfoRegistry::setUnit(const std::string& name, const std::string& unit)
  {
    std::unique_lock<std::shared_mutex> lock(registryMutex());
    MapString2IndexType::iterator pos = name_to_index_.find(name);
    if (pos == name_to_index_.end())
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Unregistered name!", name);
    }
    index_to_unit_[pos->second] = unit;
  }

  UInt MetaInfoRegistry::getIndex(const std::string& name) const
  {
    UInt index;
    if (cachedIndex(this, name, index))
    {
      return index;
    }
    std::shared_lock<std::shared_mutex> lock(registryMutex());
    MapString2IndexType::const_iterator it = name_to_index_.find(name);
    index = it != name_to_index_.end() ? it->second : UInt(-1);
    remember(this, name, index);
    return index;
  }

  std::string MetaInfoRegistry::getDescription(UInt index) const
  {
    std::shared_lock<std::shared_mutex> lock(registryMutex());
    MapIndex2StringType::const_iterator it = index_to_description_.find(index);
    if (it == index_to_description_.end())
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Unregistered index!",StringUtils::toStr(index));
    }
    return it->second;
  }

  std::string MetaInfoRegistry::getDescription(const std::string& name) const
  {
    std::shared_lock<std::shared_mutex> lock(registryMutex());
    MapString2IndexType::const_iterator it = name_to_index_.find(name);
    if (it == name_to_index_.end())
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Unregistered Name!", name);
    }
    return index_to_description_.find(it->second)->second;
  }

  std::string MetaInfoRegistry::getUnit(UInt index) const
  {
    std::shared_lock<std::shared_mutex> lock(registryMutex());
    MapIndex2StringType::const_iterator it = index_to_unit_.find(index);
    if (it == index_to_unit_.end())
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Unregistered index!",StringUtils::toStr(index));
    }
    return it->second;
  }

  std::string MetaInfoRegistry::getUnit(const std::string& name) const
  {
    std::shared_lock<std::shared_mutex> lock(registryMutex());
    MapString2IndexType::const_iterator it = name_to_index_.find(name);
    if (it == name_to_index_.end())
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Unregistered Name!", name);
    }
    return index_to_unit_.find(it->second)->second;
  }

  std::string MetaInfoRegistry::getName(UInt index) const
  {
    std::shared_lock<std::shared_mutex> lock(registryMutex());
    MapIndex2StringType::const_iterator it = index_to_name_.find(index);
    if (it == index_to_name_.end())
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Unregistered index!",StringUtils::toStr(index));
    }
    return it->second;
  }

} //namespace

