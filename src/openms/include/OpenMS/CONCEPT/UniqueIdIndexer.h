// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Clemens Groepl $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/UniqueIdInterface.h>
#include <OpenMS/CONCEPT/Exception.h>

#include <unordered_map>
#include <sstream>


namespace OpenMS
{

/**@brief A base class for containers with elements derived from UniqueIdInterface.
 * This adds functionality to convert a unique id into an index into the container.
 * 
 * This is classical CRTP with the additional requirement that the derived class needs to declare a .getData() member function,
 * which returns the container holding the actual elements derived from UniqueIdInterface.
 *
 * See FeatureMap and ConsensusMap for living examples.
 * The RandomAccessContainer returned by .getData() must support operator[], at(), and size().
 */
  template<typename T>
  class UniqueIdIndexer
  {
public:
    typedef std::unordered_map<UInt64, Size> UniqueIdMap;

    /**
     @brief Returns the index of the feature with the given unique id, or Size(-1) if none exists in this random access container.

     The complexity is expected constant upon success, linear upon failure.

     The lookup actually performs the following steps:
     - consult the internal hash map (i.e., uniqueid_to_index_)
     - if an index is found and that element indeed has this unique id, then return the index
     - if no index is found or the unique ids do not match, then update the hash map (using updateUniqueIdToIndex()) and lookup the index again
     - if an index is found this time, return it, otherwise return Size(-1)
     .

     @note that subordinate elements are not considered here.

     */
    Size
    uniqueIdToIndex(UInt64 unique_id) const
    {
      const auto& base = getBase_();
      auto it = uniqueid_to_index_.find(unique_id);
      if (it != uniqueid_to_index_.end() && it->second < base.size() && base[it->second].getUniqueId() == unique_id)
      {
        return it->second;
      }
      updateUniqueIdToIndex();
      it = uniqueid_to_index_.find(unique_id);
      return it == uniqueid_to_index_.end() ? Size(-1) : it->second; // Size(-1) means: invalid
    }

    /**@brief Updates the hash map from unique id to index.

     @sa uniqueIdToIndex()
     */
    void
    updateUniqueIdToIndex() const
    {
      const auto& base = getBase_();
      Size num_valid_unique_id = 0;
      // add or update unique id of existing features
      // (incremental on purpose: clearing and refilling the map would re-allocate every node, which is much slower)
      for (Size index = 0; index < base.size(); ++index)
      {
        UInt64 unique_id = base[index].getUniqueId();
        if (UniqueIdInterface::isValid(unique_id))
        {
          uniqueid_to_index_[unique_id] = index;
          ++num_valid_unique_id;
        }
      }
      // remove invalid or outdated entries
      std::erase_if(uniqueid_to_index_, [&base](const auto& entry)
      {
        return !UniqueIdInterface::isValid(entry.first) || entry.second >= base.size() || base[entry.second].getUniqueId() != entry.first;
      });
      if (uniqueid_to_index_.size() != num_valid_unique_id)
      {
        std::stringstream ss;
        ss << "Duplicate valid unique ids detected!   RandomAccessContainer has size()==" << base.size();
        ss << ", num_valid_unique_id==" << num_valid_unique_id;
        ss << ", uniqueid_to_index_.size()==" << uniqueid_to_index_.size();
        throw Exception::Postcondition(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, ss.str());
      }
    }

    /**
              @brief Assign new UID's to doubly occurring UID's

              Assign new UID's to non-unique UID's. This usually occurs in merging of
              'old' feature files, which have sequentially increasing UID's.
              Conflicting entries receive a new UID, such that all UID's are unique in the container.

              @note Subordinate features are not checked and may remain non-unique. However,
              they are associated to their parent which makes identification 'unique'.

              @return The number of invalid (=replaced) elements

    */
    Size
    resolveUniqueIdConflicts()
    {
      auto& base = getBase_();
      Size invalid_uids(0);
      uniqueid_to_index_.clear();
      // add unique id of existing features
      for (Size index = 0; index < base.size(); ++index)
      {
        auto& element = base[index];
        element.ensureUniqueId();
        // on a double entry, assign a new UID until it is unique
        while (!uniqueid_to_index_.try_emplace(element.getUniqueId(), index).second)
        {
          element.setUniqueId();
          ++invalid_uids;
        }
      }
      return invalid_uids;
    }

    /**@brief Swap.
     *
     *  @note obviously we can swap only with indices for the same type.
     */
    void
    swap(UniqueIdIndexer & rhs)
    {
      uniqueid_to_index_.swap(rhs.uniqueid_to_index_);
    }

protected:

    /**@brief A little helper to get access to the RandomAccessContainer of the derived class (via getData()).
     */
    const auto& getBase_() const
    {
      const T& derived = static_cast<const T&>(*this);  // using CRTP
      return derived.getData();
    }

    /**@brief A little helper to get access to the RandomAccessContainer of the derived class (via getData()).
     */
    auto& getBase_()
    {
      T& derived = static_cast<T&>(*this);  // using CRTP
      return derived.getData();
    }

    /**@brief hash map from unique id to index of features
     *
     * This is mutable because the hash map is updated on demand, even if the underlying container is const.
     */
    mutable UniqueIdMap uniqueid_to_index_;

  };

} //namespace OpenMS

