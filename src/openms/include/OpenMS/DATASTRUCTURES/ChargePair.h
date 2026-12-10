// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/HashUtils.h>
#include <OpenMS/DATASTRUCTURES/Compomer.h>
#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/OpenMSConfig.h>

#include <functional>
#include <iosfwd>
#include <vector>

namespace OpenMS
{

  /**
    @brief Representation of a (putative) link between two Features, which stem from the same compound
      but have different charge (including different adduct ions (H+, Na+, ..)

    A ChargePair represents an edge between two Features and specifies their respective charge and adducts,
    so that when decharged they can be explained as stemming from the same compound.


    @ingroup Datastructures
  */
  class OPENMS_DLLAPI ChargePair
  {

public:
    ///@name Constructors and destructor
    //@{
    /// Default constructor
    ChargePair();

    /// Constructor from map index, element index and Feature
    ChargePair(const Size& index0,
               const Size& index1,
               const Int& charge0,
               const Int& charge1,
               const Compomer& compomer,
               const double& mass_diff,
               const bool active);

    /// Copy constructor
    ChargePair(const ChargePair& rhs);

    /// Assignment operator
    ChargePair& operator=(const ChargePair& rhs);

    /// Move constructor
    ChargePair(ChargePair&&) noexcept = default;

    /// Move assignment operator
    ChargePair& operator=(ChargePair&&) noexcept = default;

    /// Destructor
    virtual ~ChargePair() = default;

    //@}

    //@name Accessors
    //@{
    /// Returns the charge (for element 0 or 1)
    Int getCharge(UInt pairID) const;

    /// Set the charge (for element 0 or 1)
    void setCharge(UInt pairID, Int e);

    /// Returns the element index (for element 0 or 1)
    Size getElementIndex(UInt pairID) const;

    /// Set the element index (for element 0 or 1)
    void setElementIndex(UInt pairID, Size e);

    /// Returns the Id of the compomer that explains the mass difference
    const Compomer& getCompomer() const;

    /// Set the compomer id
    void setCompomer(const Compomer& compomer);

    /// Returns the mass difference
    double getMassDiff() const;

    /// Sets the mass difference
    void setMassDiff(double mass_diff);

    /// Returns the ILP edge score
    double getEdgeScore() const;

    /// Sets the ILP edge score
    void setEdgeScore(double score);

    /// is this pair realized?
    bool isActive() const;

    void setActive(const bool active);

    /// Returns the molecular multiplier (for element 0 or 1). Default is 1 (monomer).
    Int getMolMultiplier(UInt pairID) const;

    /// Set the molecular multiplier (for element 0 or 1). 1=monomer, 2=dimer, etc.
    void setMolMultiplier(UInt pairID, Int m);

    //@}

    /// Equality operator
    virtual bool operator==(const ChargePair& i) const;

    /// Equality operator
    virtual bool operator!=(const ChargePair& i) const;

protected:

    /// Int of the first element within the FeatureMap
    Size feature0_index_ = 0;
    /// Int of the second element within the FeatureMap
    Size feature1_index_ = 0;
    /// Assumed charge of the first feature
    Int feature0_charge_ = 0;
    /// Assumed charge of the second feature
    Int feature1_charge_ = 0;
    /// Compomer that explains the mass difference
    Compomer compomer_;
    /// mass difference (after explanation by compomer)
    double mass_diff_ = 0;
    /// Score of this edge used in ILP
    double score_ = 1;
    /// was this pair realized by ILP?
    bool is_active_ = false;
    /// Molecular multiplier for first feature (1=monomer, 2=dimer, etc.)
    Int feature0_mol_multiplier_ = 1;
    /// Molecular multiplier for second feature
    Int feature1_mol_multiplier_ = 1;
  };

  ///Print the contents of a ChargePair to a stream.
  OPENMS_DLLAPI std::ostream& operator<<(std::ostream& os, const ChargePair& cons);

} // namespace OpenMS

// Hash function specialization for ChargePair
// Note: Only hash fields used in operator== (feature0_index_, feature1_index_,
// feature0_charge_, feature1_charge_, compomer_, mass_diff_, is_active_,
// feature0_mol_multiplier_, feature1_mol_multiplier_)
// Do NOT hash score_ as it is not compared in operator==
namespace std
{
  template<>
  struct hash<OpenMS::ChargePair>
  {
    std::size_t operator()(const OpenMS::ChargePair& cp) const noexcept
    {
      std::size_t seed = OpenMS::hash_int(cp.getElementIndex(0));
      OpenMS::hash_combine(seed, OpenMS::hash_int(cp.getElementIndex(1)));
      OpenMS::hash_combine(seed, OpenMS::hash_int(cp.getCharge(0)));
      OpenMS::hash_combine(seed, OpenMS::hash_int(cp.getCharge(1)));
      OpenMS::hash_combine(seed, std::hash<OpenMS::Compomer>{}(cp.getCompomer()));
      OpenMS::hash_combine(seed, OpenMS::hash_float(cp.getMassDiff()));
      OpenMS::hash_combine(seed, OpenMS::hash_int(static_cast<int>(cp.isActive())));
      OpenMS::hash_combine(seed, OpenMS::hash_int(cp.getMolMultiplier(0)));
      OpenMS::hash_combine(seed, OpenMS::hash_int(cp.getMolMultiplier(1)));
      return seed;
    }
  };
} // namespace std

