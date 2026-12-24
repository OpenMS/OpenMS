// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: $
// --------------------------------------------------------------------------

#include <OpenMS/KERNEL/ConsensusFeature.h>

#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/METADATA/PeptideIdentification.h>

#include <algorithm>
#include <cstdlib>
#include <map>

namespace OpenMS
{
  namespace
  {
    /// Throws if inserting a feature handle failed because @p existing already has its key.
    void throwIfNotInserted(bool inserted, const FeatureHandle& existing)
    {
      if (!inserted)
      {
        std::string key = std::string("map") + existing.getMapIndex() + "/feature" + existing.getUniqueId();
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "The set already contained an element with this key.", key);
      }
    }

    /// Majority vote on the charge states: the most frequent charge wins, ties prefer the smaller absolute charge.
    struct ChargeVote
    {
      void add(Int charge)
      {
        const UInt occ = ++occurrences[charge];
        if (occ > winner_occ)
        {
          winner_occ = occ;
          winner = charge;
        }
        else if (occ == winner_occ && std::abs(charge) < std::abs(winner))
        {
          winner = charge;
        }
      }

      std::map<Int, UInt> occurrences;
      Int winner = 0;
      UInt winner_occ = 0;
    };
  }

  ConsensusFeature::ConsensusFeature() = default;

  ConsensusFeature::ConsensusFeature(const BaseFeature& feature) :
    BaseFeature(feature)
  {
  }

  ConsensusFeature::ConsensusFeature(UInt64 map_index, const Peak2D& element, UInt64 element_index) :
    BaseFeature(element)
  {
    insert(map_index, element, element_index);
  }

  ConsensusFeature::ConsensusFeature(UInt64 map_index, const BaseFeature& element) :
    BaseFeature(element, map_index)
  {
    insert(FeatureHandle(map_index, element));
  }

  ConsensusFeature::~ConsensusFeature() = default;

  void ConsensusFeature::insert(const ConsensusFeature& cf)
  {
    handles_.insert(cf.handles_.begin(), cf.handles_.end());
    peptides_.insert(peptides_.end(), cf.getPeptideIdentifications().begin(), cf.getPeptideIdentifications().end());
    id_queries_.insert(cf.id_queries_.begin(), cf.id_queries_.end());
    id_matches_.insert(cf.id_matches_.begin(), cf.id_matches_.end());
  }

  void ConsensusFeature::insert(ConsensusFeature&& cf)
  {
    handles_.merge(cf.handles_); // relinks the nodes; handles already present stay in cf
    peptides_.insert(peptides_.end(), make_move_iterator(cf.getPeptideIdentifications().begin()), make_move_iterator(cf.getPeptideIdentifications().end()));
    id_queries_.merge(cf.id_queries_);
    id_matches_.merge(cf.id_matches_);
  }

  void ConsensusFeature::insert(const FeatureHandle& handle)
  {
    const auto [pos, inserted] = handles_.insert(handle);
    throwIfNotInserted(inserted, *pos);
  }

  void ConsensusFeature::insert(FeatureHandle&& handle)
  {
    const auto [pos, inserted] = handles_.insert(std::move(handle));
    throwIfNotInserted(inserted, *pos);
  }

  void ConsensusFeature::insert(const HandleSetType& handle_set)
  {
    for (const auto& handle : handle_set)
    {
      insert(handle);
    }
  }

  void ConsensusFeature::insert(HandleSetType&& handle_set)
  {
    // set elements are const, so move them over node by node instead of copying them.
    // Check for a duplicate key before extracting, so a rejected handle stays in @p handle_set.
    while (!handle_set.empty())
    {
      const auto next = handle_set.begin();
      const auto existing = handles_.find(*next);
      if (existing != handles_.end())
      {
        throwIfNotInserted(false, *existing);
      }
      handles_.insert(handle_set.extract(next));
    }
  }

  void ConsensusFeature::insert(UInt64 map_index, const Peak2D& element, UInt64 element_index)
  {
    insert(FeatureHandle(map_index, element, element_index));
  }

  void ConsensusFeature::insert(UInt64 map_index, const BaseFeature& element)
  {
    insert(FeatureHandle(map_index, element));
    // annotate map index to peptide identification; copy first so that @p element may be *this
    PeptideIdentificationList ids(element.getPeptideIdentifications());
    for (PeptideIdentification& id : ids)
    {
      id.setMetaValue("map_index", map_index);
    }
    peptides_.insert(peptides_.end(), std::make_move_iterator(ids.begin()), std::make_move_iterator(ids.end()));
    // links to native identifications (their map index is set where the identification data is merged)
    id_queries_.insert(element.getIDQueries().begin(), element.getIDQueries().end());
    id_matches_.insert(element.getIDMatches().begin(), element.getIDMatches().end());
  }

  void ConsensusFeature::setFeatures(HandleSetType h)
  {
    handles_ = std::move(h);
  }

  const ConsensusFeature::HandleSetType& ConsensusFeature::getFeatures() const
  {
    return handles_;
  }

  std::vector<FeatureHandle> ConsensusFeature::getFeatureList() const
  {
    return {handles_.begin(), handles_.end()};
  }

  DRange<2> ConsensusFeature::getPositionRange() const
  {
    DPosition<2> min = DPosition<2>::maxPositive();
    DPosition<2> max = DPosition<2>::minNegative();
    for (const FeatureHandle& handle : handles_)
    {
      min[0] = std::min(min[0], handle.getRT());
      max[0] = std::max(max[0], handle.getRT());
      min[1] = std::min(min[1], handle.getMZ());
      max[1] = std::max(max[1], handle.getMZ());
    }
    return DRange<2>(min, max);
  }

  DRange<1> ConsensusFeature::getIntensityRange() const
  {
    DPosition<1> min = DPosition<1>::maxPositive();
    DPosition<1> max = DPosition<1>::minNegative();
    for (const FeatureHandle& handle : handles_)
    {
      min[0] = std::min(min[0], double(handle.getIntensity()));
      max[0] = std::max(max[0], double(handle.getIntensity()));
    }
    return DRange<1>(min, max);
  }

  void ConsensusFeature::computeConsensus()
  {
    // for computing average position and intensity
    double rt = 0.0;
    double mz = 0.0;
    double intensity = 0.0;
    ChargeVote charge_vote;

    for (const FeatureHandle& handle : handles_)
    {
      rt += handle.getRT();
      mz += handle.getMZ();
      intensity += handle.getIntensity();
      charge_vote.add(handle.getCharge());
    }

    // compute the average position and intensity
    setRT(rt / size());
    setMZ(mz / size());
    setIntensity(intensity / size());
    setCharge(charge_vote.winner);
  }

  void ConsensusFeature::computeMonoisotopicConsensus()
  {
    // for computing average rt position, minimal m/z position and intensity
    double rt = 0.0;
    double mz = std::numeric_limits<double>::max();
    double intensity = 0.0;
    ChargeVote charge_vote;

    for (const FeatureHandle& handle : handles_)
    {
      rt += handle.getRT();
      mz = std::min(mz, handle.getMZ());
      intensity += handle.getIntensity();
      charge_vote.add(handle.getCharge());
    }

    // compute the position and intensity
    setRT(rt / size());
    setMZ(mz);
    setIntensity(intensity / size());
    setCharge(charge_vote.winner);
  }

  void ConsensusFeature::computeDechargeConsensus(const FeatureMap& fm, bool intensity_weighted_averaging)
  {
    // for computing average position and intensity
    double rt = 0.0;
    double m = 0.0;
    double intensity = 0.0;

    // intensity sum (for weighting)
    for (const FeatureHandle& handle : handles_)
    {
      intensity += handle.getIntensity();
    }

    // unweighted averaging by default
    // TODO: add outlier removal
    // TODO: split cluster for each channel (in FD.C)
    double weighting_factor = 1.0 / size();

    // RT and Mass
    for (const FeatureHandle& handle : handles_)
    {
      const Int q = handle.getCharge();
      if (q == 0)
      {
        OPENMS_LOG_WARN << "ConsensusFeature::computeDechargeConsensus() WARNING: Feature's charge is 0! This will lead to M=0!\n";
      }
      const Size index = fm.uniqueIdToIndex(handle.getUniqueId());
      if (index > fm.size())
      {
        throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, index, fm.size());
      }
      const Feature& feature = fm[index];
      const double adduct_mass = feature.metaValueExists("dc_charge_adduct_mass")
                                   ? (double)feature.getMetaValue("dc_charge_adduct_mass")
                                   : q * Constants::PROTON_MASS_U;

      if (intensity_weighted_averaging)
      {
        weighting_factor = handle.getIntensity() / intensity;
      }
      rt += handle.getRT() * weighting_factor;
      m += (handle.getMZ() * abs(q) - adduct_mass) * weighting_factor;
    }

    // compute the average position and intensity
    setRT(rt);
    setMZ(m);
    setIntensity(intensity);
    setCharge(0);
  }

  void ConsensusFeature::addRatio(const ConsensusFeature::Ratio& r)
  {
    ratios_.push_back(r);
  }

  void ConsensusFeature::setRatios(std::vector<ConsensusFeature::Ratio>& rs)
  {
    ratios_ = rs;
  }

  std::vector<ConsensusFeature::Ratio>& ConsensusFeature::getRatios()
  {
    return ratios_;
  }

  const std::vector<ConsensusFeature::Ratio>& ConsensusFeature::getRatios() const
  {
    return ratios_;
  }

  Size ConsensusFeature::size() const
  {
    return handles_.size();
  }

  ConsensusFeature::const_iterator ConsensusFeature::begin() const
  {
    return handles_.begin();
  }

  ConsensusFeature::iterator ConsensusFeature::begin()
  {
    return handles_.begin();
  }

  ConsensusFeature::const_iterator ConsensusFeature::end() const
  {
    return handles_.end();
  }

  ConsensusFeature::iterator ConsensusFeature::end()
  {
    return handles_.end();
  }

  ConsensusFeature::const_reverse_iterator ConsensusFeature::rbegin() const
  {
    return handles_.rbegin();
  }

  ConsensusFeature::reverse_iterator ConsensusFeature::rbegin()
  {
    return handles_.rbegin();
  }

  ConsensusFeature::const_reverse_iterator ConsensusFeature::rend() const
  {
    return handles_.rend();
  }

  ConsensusFeature::reverse_iterator ConsensusFeature::rend()
  {
    return handles_.rend();
  }

  void ConsensusFeature::clear()
  {
    handles_.clear();
  }

  bool ConsensusFeature::empty() const
  {
    return handles_.empty();
  }

  std::ostream& operator<<(std::ostream& os, const ConsensusFeature& cons)
  {
    os << "---------- CONSENSUS ELEMENT BEGIN -----------------\n";
    os << "Position: " << cons.getPosition() << '\n';
    os << "Intensity " << precisionWrapper(cons.getIntensity()) << '\n';
    os << "Quality " << precisionWrapper(cons.getQuality()) << '\n';
    os << "Grouped features: \n";

    for (const FeatureHandle& handle : cons)
    {
      os << " - Map index: " << handle.getMapIndex() << '\n'
         << "   Feature id: " << handle.getUniqueId() << '\n'
         << "   RT: " << precisionWrapper(handle.getRT()) << '\n'
         << "   m/z: " << precisionWrapper(handle.getMZ()) << '\n'
         << "   Intensity: " << precisionWrapper(handle.getIntensity()) << '\n';
    }

    os << "Meta information: \n";
    std::vector<std::string> keys;
    cons.getKeys(keys);
    for (const std::string& it : keys)
    {
      os << "   " << (it) << ": " << cons.getMetaValue(it) << '\n';
    }
    os << "---------- CONSENSUS ELEMENT END ----------------- \n";

    return os;
  }

}
