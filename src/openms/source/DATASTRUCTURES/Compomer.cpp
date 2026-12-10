// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/DATASTRUCTURES/Compomer.h>

#include <OpenMS/CHEMISTRY/EmpiricalFormula.h>

#include <iostream>

namespace OpenMS
{

  /// Default Constructor
  Compomer::Compomer() = default;

  /// Constructor with net-charge and mass
  Compomer::Compomer(Int net_charge, double mass, double log_p) :
    net_charge_(net_charge),
    mass_(mass),
    log_p_(log_p)
  {
  }

  /// Copy C'tor
  Compomer::Compomer(const Compomer& p) = default;

  /// Assignment Operator
  Compomer& Compomer::operator=(const Compomer& source) = default;

  /// Add a.amount of Adduct @param[in] a to Compomer's @param side and update its properties
  void Compomer::add(const Adduct& a, UInt side)
  {
    if (side >= BOTH)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Compomer::add() does not support this value for 'side'!",StringUtils::toStr(side));
    }
    if (a.getAmount() < 0)
    {
      std::cerr << "Compomer::add() was given adduct with negative amount! Are you sure this is what you want?!\n";
    }

    auto [it, inserted] = cmp_[side].try_emplace(a.getFormula(), a);
    if (!inserted)
    {
      it->second += a; //update adducts amount
    }
    int mult[] = {-1, 1};
    const Int charge = a.getAmount() * a.getCharge() * mult[side];
    net_charge_ += charge;
    mass_ += a.getAmount() * a.getSingleMass() * mult[side];
    pos_charges_ += std::max(charge, 0);
    neg_charges_ -= std::min(charge, 0);
    log_p_ += std::fabs((float)a.getAmount()) * a.getLogProb();
    rt_shift_ += a.getAmount() * a.getRTShift() * mult[side];
  }

  /**
   *  indicates if these two compomers can coexist for one feature
   * @param[in] cmp The other Compomer we compare to
   * @param[in] side_this Indicates which "side"(negative or positive adducts) we are looking at. Negative adducts belong to the left side of the ChargePair.
   * @param[in] side_other See above.
   */
  bool Compomer::isConflicting(const Compomer& cmp, UInt side_this, UInt side_other) const
  {
    if (side_this  >= BOTH)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Compomer::isConflicting() does not support this value for 'side_this'!",StringUtils::toStr(side_this));
    }
    if (side_other >= BOTH)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Compomer::isConflicting() does not support this value for 'side_other'!",StringUtils::toStr(side_other));
    }
    const CompomerSide& mine = cmp_[side_this];
    const CompomerSide& other = cmp.cmp_[side_other];
    if (mine.size() != other.size())
    {
      return true;
    }
    for (const auto& [formula, adduct] : mine)
    {
      // is it there at all?! if yes: has it the same amount?!
      auto it = other.find(formula);
      if (it == other.end() || it->second.getAmount() != adduct.getAmount())
      {
        return true;
      }
    }
    return false;
  }

  /// set an Id which allows unique identification of a compomer
  void Compomer::setID(const Size& id)
  {
    id_ = id;
  }

  /// return Id which allows unique identification of this compomer
  const Size& Compomer::getID() const
  {
    return id_;
  }

  const Compomer::CompomerComponents& Compomer::getComponent() const
  {
    return cmp_;
  }

  /// net charge of compomer (i.e. difference between left and right side of compomer)
  const Int& Compomer::getNetCharge() const
  {
    return net_charge_;
  }

  /// mass of all contained adducts
  const double& Compomer::getMass() const
  {
    return mass_;
  }

  /// summed positive charges of contained adducts
  const Int& Compomer::getPositiveCharges() const
  {
    return pos_charges_;
  }

  /// summed negative charges of contained adducts
  const Int& Compomer::getNegativeCharges() const
  {
    return neg_charges_;
  }

  /// return log probability
  const double& Compomer::getLogP() const
  {
    return log_p_;
  }

  /// return RT shift induced by this compomer
  const double& Compomer::getRTShift() const
  {
    return rt_shift_;
  }

  std::string Compomer::getAdductsAsString() const
  {
    return "(" + getAdductsAsString(LEFT) + ") --> (" + getAdductsAsString(RIGHT) + ")";
  }

  std::string Compomer::getAdductsAsString(UInt side) const
  {
    if (side >= BOTH)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Compomer::getAdductsAsString() does not support this value for 'side'!",StringUtils::toStr(side));
    }
    std::string r;
    for (const auto& [formula, adduct] : cmp_[side])
    {
      if (StringUtils::has(formula, '+'))
      {
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "An Adduct contains implicit charge. This is not allowed!", formula);
      }
      r += (EmpiricalFormula(formula) * adduct.getAmount()).toString();
    }

    return r;
  }

  bool Compomer::isSingleAdduct(Adduct& a, const UInt side) const
  {
    if (side >= BOTH)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Compomer::isSimpleAdduct() does not support this value for 'side'!",StringUtils::toStr(side));
    }
    return cmp_[side].size() == 1 && cmp_[side].contains(a.getFormula());
  }

  Compomer Compomer::removeAdduct(const Adduct& a) const
  {
    return removeAdduct(a, LEFT).removeAdduct(a, RIGHT);
  }

  Compomer Compomer::removeAdduct(const Adduct& a, const UInt side) const
  {
    if (side >= BOTH)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Compomer::removeAdduct() does not support this value for 'side'!",StringUtils::toStr(side));
    }
    Compomer tmp(*this);
    auto it = tmp.cmp_[side].find(a.getFormula());
    if (it != tmp.cmp_[side].end())
    {
      // how many instances does this side contain?
      Int amount = it->second.getAmount();
      int mult[] = {-1, 1};
      const Int charge = amount * a.getCharge() * mult[side];
      tmp.net_charge_ -= charge;
      tmp.mass_ -= amount * a.getSingleMass() * mult[side];
      tmp.pos_charges_ -= std::max(charge, 0);
      tmp.neg_charges_ += std::min(charge, 0);
      tmp.log_p_ -= std::fabs((float)amount) * a.getLogProb();
      tmp.rt_shift_ -= amount * a.getRTShift() * mult[side];
      // remove entry from map
      tmp.cmp_[side].erase(it);
    }

    return tmp;
  }

  StringList Compomer::getLabels(const UInt side) const
  {
    if (side >= BOTH)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Compomer::getLabels() does not support this value for 'side'!",StringUtils::toStr(side));
    }
    StringList tmp;

    for (const auto& [formula, adduct] : cmp_[side])
    {
      if (!adduct.getLabel().empty())
      {
        tmp.push_back(adduct.getLabel());
      }
    }

    return tmp;
  }

  double Compomer::getSideMass(const UInt side) const
  {
    if (side >= BOTH)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "Compomer::getSideMass() only supports LEFT (0) or RIGHT (1), not: ",StringUtils::toStr(side));
    }
    double mass = 0.0;
    for (const auto& [formula, adduct] : cmp_[side])
    {
      mass += adduct.getAmount() * adduct.getSingleMass();
    }
    return mass;
  }

  /// Adds @p add_side to this compomer.
  void Compomer::add(const CompomerSide& add_side, UInt side)
  {
    for (const auto& [formula, adduct] : add_side)
    {
      add(adduct, side);
    }
  }

  /// Sort compomer by (in order of importance): net-charge, mass, probability
  OPENMS_DLLAPI bool operator<(const Compomer& c1, const Compomer& c2)
  {
    // by net-charge, then mass, then log probability (most probable compomers first!)
    // Explicit '<'/'>' comparisons on purpose: a std::tie comparison would go through operator<=> in C++20,
    // which stops at an unordered (NaN) mass instead of falling through to the log probability.
    if (c1.net_charge_ < c2.net_charge_) return true;
    if (c1.net_charge_ > c2.net_charge_) return false;
    if (c1.mass_ < c2.mass_) return true;
    if (c1.mass_ > c2.mass_) return false;
    return c1.log_p_ > c2.log_p_;
  }

  /// Print the contents of a Compomer to a stream.
  OPENMS_DLLAPI std::ostream& operator<<(std::ostream& os, const Compomer& cmp)
  {
    os << "Compomer: ";
    os << "Da " << cmp.mass_ << "; q_net " << cmp.net_charge_  << "; logP " << cmp.log_p_ << "[[ ";
    os << cmp.getAdductsAsString();
    os << " ]]\n";
    return os;
  }

  bool operator==(const Compomer& a, const  Compomer& b)
  {
    return a.cmp_ == b.cmp_
           && a.net_charge_ == b.net_charge_
           && a.mass_ == b.mass_
           && a.pos_charges_ == b.pos_charges_
           && a.neg_charges_ == b.neg_charges_
           && a.log_p_ == b.log_p_
           && a.id_ == b.id_;

  }

}
