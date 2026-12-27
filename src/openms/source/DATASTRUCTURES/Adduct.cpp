// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: $
// --------------------------------------------------------------------------

#include <OpenMS/DATASTRUCTURES/Adduct.h>

#include <OpenMS/CHEMISTRY/EmpiricalFormula.h>

#include <iostream>

namespace OpenMS
{
  namespace
  {
    /// Validate and canonicalise @p formula. Warns on empty, charged, or
    /// ambiguous single-element inputs. Returns the canonical form.
    std::string checkFormula(const std::string& formula)
    {
      EmpiricalFormula ef(formula);
      if (ef.getCharge() != 0)
      {
        std::cerr << "Warning: Adduct contains explicit charge (alternating mass)! (" << formula << ")\n";
      }
      if (ef.isEmpty())
      {
        std::cerr << "Warning: Adduct was given empty formula! (" << formula << ")\n";
      }
      if ((ef.getNumberOfAtoms() > 1) && (std::distance(ef.begin(), ef.end()) == 1))
      {
        std::cerr << "Warning: Adduct was given only a single element but with an abundance>1. This might lead to errors! (" << formula << ")\n";
      }

      return ef.toString();
    }
  }

  Adduct::Adduct() = default;

  Adduct::Adduct(Int charge) :
    charge_(charge)
  {
  }

  Adduct::Adduct(Int charge, Int amount, double singleMass, const std::string& formula, double log_prob, double rt_shift, const std::string& label) :
    charge_(charge),
    amount_(amount),
    singleMass_(singleMass),
    log_prob_(log_prob),
    rt_shift_(rt_shift),
    label_(label)
  {
    if (amount < 0)
    {
      std::cerr << "Attention: Adduct received negative amount! (" << amount << ")\n";
    }
    formula_ = checkFormula(formula);
  }

  Adduct Adduct::operator*(const Int m) const
  {
    Adduct a = *this;
    a.amount_ *= m;
    return a;
  }

  Adduct Adduct::operator+(const Adduct& rhs)
  {
    if (formula_ != rhs.formula_)
    {
      throw "Adduct::Operator +()  tried to add incompatible adduct!";
    }
    Adduct a = *this;
    a.amount_ += rhs.amount_;
    return a;
  }

  void Adduct::operator+=(const Adduct& rhs)
  {
    if (formula_ != rhs.formula_)
    {
      throw "Adduct::Operator +=()  tried to add incompatible adduct!";
    }
    amount_ += rhs.amount_;
  }

  //@{ Accessors
  const Int& Adduct::getCharge() const
  {
    return charge_;
  }

  void Adduct::setCharge(const Int& charge)
  {
    charge_ = charge;
  }

  const Int& Adduct::getAmount() const
  {
    return amount_;
  }

  void Adduct::setAmount(const Int& amount)
  {
    if (amount < 0)
    {
      std::cerr << "Warning: Adduct received negative amount! (" << amount << ")\n";
    }
    amount_ = amount;
  }

  const double& Adduct::getSingleMass() const
  {
    return singleMass_;
  }

  void Adduct::setSingleMass(const double& singleMass)
  {
    singleMass_ = singleMass;
  }

  const double& Adduct::getLogProb() const
  {
    return log_prob_;
  }

  void Adduct::setLogProb(const double& log_prob)
  {
    log_prob_ = log_prob;
  }

  const std::string& Adduct::getFormula() const
  {
    return formula_;
  }

  void Adduct::setFormula(const std::string& formula)
  {
    formula_ = checkFormula(formula);
  }

  const double& Adduct::getRTShift() const
  {
    return rt_shift_;
  }

  const std::string& Adduct::getLabel() const
  {
    return label_;
  }
  
  std::string Adduct::toAdductString(const std::string& ion_string, const Int& charge)
  {
    return toAdductString(ion_string, charge, 1);
  }

  std::string Adduct::toAdductString(const std::string& ion_string, const Int& charge, Int mol_multiplier)
  {
    std::string s("[");
    if (mol_multiplier > 1)
    {
      s += StringUtils::toStr(mol_multiplier);
    }
    s += "M";

    // elements sorted canonically (by symbol)
    for (const auto& [symbol, count] : EmpiricalFormula(ion_string).toMap())
    {
      s += count > 0 ? '+' : '-';
      if (std::abs(count) > 1)
      {
        s += StringUtils::toStr(std::abs(count));
      }
      s += symbol;
    }
    s += ']';
    if (std::abs(charge) > 1)
    {
      s += StringUtils::toStr(std::abs(charge));
    }
    s += charge >= 0 ? '+' : '-';

    return s;
  }

  ///Print the contents of an Adduct to a stream.
  OPENMS_DLLAPI std::ostream& operator<<(std::ostream& os, const Adduct& a)
  {
    os << "---------- Adduct -----------------\n";
    os << "Charge: " << a.charge_ << '\n';
    os << "Amount: " << a.amount_ << '\n';
    os << "MassSingle: " << a.singleMass_ << '\n';
    os << "Formula: " << a.formula_ << '\n';
    os << "log P: " << a.log_prob_ << '\n';
    return os;
  }

  OPENMS_DLLAPI bool operator==(const Adduct& a, const  Adduct& b)
  {
    return a.charge_ == b.charge_
           && a.amount_ == b.amount_
           && a.singleMass_ == b.singleMass_
           && a.log_prob_ == b.log_prob_
           && a.formula_ == b.formula_;

  }

}
