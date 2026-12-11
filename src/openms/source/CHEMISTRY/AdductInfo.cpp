// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Erhan Kenar, Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/CHEMISTRY/AdductInfo.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>

#include <algorithm>
#include <cstdlib>

namespace OpenMS
{
  AdductInfo::AdductInfo(const std::string& name, const EmpiricalFormula& adduct, int charge, UInt mol_multiplier)
    :
    name_(name),
    ef_(adduct),
    charge_(charge),
    mol_multiplier_(mol_multiplier)
  {
    if (charge_ == 0)
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Charge of 0 is not allowed for an adduct (" + ef_.toString() + ")");
    }
    if (adduct.getCharge() != 0)
    { // EmpiricalFormula adds/subtracts protons to make up the charge;
      // we just use the uncharged formula and take care of charge ourselves
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "EmpiricalFormula must not have a charge (" + ef_.toString() + "), since the internal weight computation of EF is unsuitable for adducts.");
    }
    if (mol_multiplier_ == 0)
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Mol. multiplier of 0 is not allowed for an adduct (" + ef_.toString() + ")");
    }
    mass_ = ef_.getMonoWeight();
  }

  double AdductInfo::getNeutralMass(double observed_mz) const
  {
    // decharge and remove adduct (charge is guaranteed != 0; see C'tor)
    double mass = observed_mz * std::abs(charge_) - mass_;

    // correct for electron masses
    // (positive charge means there are electrons missing!)
    // (negative charge requires increasing the mass by X electrons)
    // --> looking at observed m/z, we thus need to decharge to get equal protons and electrons
    mass += charge_ * Constants::ELECTRON_MASS_U;

    // the Mol multiplier determines if we assume to be looking at dimers or higher
    // Currently, we just want the monomer, to compare its mass to a DB entry
    mass /= mol_multiplier_;

    return mass;
  }

  double AdductInfo::getMZ(double neutral_mass) const
  {
    // this is the inverse of getNeutralMass()
    double neutral_nmer_mass_with_adduct = (neutral_mass * mol_multiplier_ + mass_);  // [nM+adduct]

    // correct for electron masses
    // (positive charge means there are electrons missing!)
    // (negative charge requires increasing the mass by X electrons)
    neutral_nmer_mass_with_adduct -= charge_ * Constants::ELECTRON_MASS_U;

    return neutral_nmer_mass_with_adduct / std::abs(charge_);
  }

  double AdductInfo::getMassShift(bool use_avg_mass) const
  {
    double mass = use_avg_mass ? ef_.getAverageWeight() : mass_;
    // intrinsic adduct charge comes from additional/missing electrons, but for
    // mass shift must be compensated by adding/removing hydrogens:
    return mass - charge_ * (Constants::PROTON_MASS_U + Constants::ELECTRON_MASS_U);
  }

  bool AdductInfo::isCompatible(const EmpiricalFormula& db_entry) const
  {
    // equivalent to db_entry.contains(ef_ * -1), without building the negated formula (hot path in AccurateMassSearchEngine);
    // zero counts are skipped, as operator* removes them (a programmatically built ef_ may contain some)
    return std::all_of(ef_.begin(), ef_.end(),
                       [&db_entry](const auto& elem) { return elem.second == 0 || db_entry.getNumberOf(elem.first) >= -elem.second; });
  }

  int AdductInfo::getCharge() const
  {
    return charge_;
  }

  const std::string& AdductInfo::getName() const
  {
    return name_;
  }

  const EmpiricalFormula& AdductInfo::getEmpiricalFormula() const
  {
    return ef_;
  }

  UInt AdductInfo::getMolMultiplier() const
  {
    return mol_multiplier_;
  }

  bool AdductInfo::operator==(const AdductInfo& other) const
  {
    return (name_ == other.name_) && (ef_ == other.ef_) &&
      (charge_ == other.charge_) && (mol_multiplier_ == other.mol_multiplier_);
  }

  AdductInfo AdductInfo::parseAdductString(const std::string& adduct)
  {
    // adduct string looks like this:
    // M+2K-H;1+   or
    // 2M+CH3CN+Na;1+  (i.e. multimers are supported)

    // retrieve adduct and charge
    std::string cp_str(adduct);
    StringUtils::removeWhitespaces(cp_str);
    StringList list;
    StringUtils::split(cp_str, ";", list);
    // split term into formula and charge, e.g. "M-H" and "1-"
    if (list.size() != 2)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Could not detect molecular ion; charge in '" + cp_str + "'. Got semicolon right?", cp_str);
    }
    const std::string mol_formula = std::move(list[0]);
    const std::string charge_str = std::move(list[1]);

    // check if charge string is formatted correctly
    if ((!StringUtils::hasSuffix(charge_str, "+")) && (!StringUtils::hasSuffix(charge_str, "-")))
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Charge sign +/- in the end of the string is missing! ", charge_str);
    }

    // get charge and sign (throws ConversionError if not an integer)
    int charge = StringUtils::toInt32(StringUtils::substr(charge_str, 0, charge_str.size() - 1));

    // the trailing sign determines the polarity; flip only if the number disagrees with it
    // (not via std::abs, which is undefined for INT_MIN)
    if ((charge_str.back() == '-') != (charge < 0))
    {
      charge = -charge;
    }

    // not allowing double ++ or -- or +- or -+
    const std::string ops_only_plus = StringUtils::substituted(mol_formula, '-', '+');
    if (StringUtils::hasSubstring(ops_only_plus, "++") || StringUtils::hasSuffix(ops_only_plus, "+") || StringUtils::hasPrefix(ops_only_plus, "+"))
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "+/- operator must be surrounded by a chemical formula. Offending string: ", mol_formula);
    }

    // split by + and -
    if (StringUtils::has(mol_formula, '%'))
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Character '%' not allowed within chemical formula. Offending string: ", mol_formula);
    }
    // ... we want to keep the - and +, so we add extra chars around, which we use as splitter later
    std::string op_str = StringUtils::substituted(mol_formula, "-", "%-%");
    StringUtils::substitute(op_str, "+", "%+%");
    // split while keeping + and - as separate entries
    StringUtils::split(op_str, "%", list);

    // some further sanity check if adduct formula is correct
    const std::string& m_part = list[0];

    if (!StringUtils::hasSuffix(m_part, "M"))
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "First term of adduct string must contain the molecular entity 'M', optionally prefixed by a multiplier (e.g. '2M'); not found in ", m_part);
    }

    int mol_multiplier(1);
    // check if M has a multiplier in front
    if (m_part.length() > 1)
    { // will throw conversion error of not a number
      mol_multiplier = StringUtils::toInt32(StringUtils::prefix(m_part, m_part.length() - 1));
    }

    // evaluate the adduct string ...
    // ... add/subtract each adduct compound
    bool op_plus(false);
    EmpiricalFormula ef; // will remain empty if there are no explicit adducts (e.g. 'M;+1')
    for (Size part_idx = 1 /* omit 0 index, since its 'M' */; part_idx < list.size(); ++part_idx)
    {
      std::string& formula_str = list[part_idx];
      if (formula_str == "+" || formula_str == "-")
      {
        op_plus = (formula_str == "+");
        continue;
      }

      // check if formula has got a stoichiometry factor in front
      int stoichio_factor(1);
      Size idx(0);
      while (isdigit(formula_str[idx])) ++idx;
      if (idx > 0)
      {
        stoichio_factor = StringUtils::toInt32(formula_str.substr(0, idx));
        formula_str.erase(0, idx);
      }

      EmpiricalFormula ef_part(formula_str);
      OPENMS_LOG_DEBUG << "Adducts: " << stoichio_factor << "*" << formula_str << " == " << stoichio_factor * ef_part.getMonoWeight() << std::endl;

      ef += ef_part * (op_plus ? stoichio_factor : -stoichio_factor);
    }

    return AdductInfo(cp_str, ef, charge, mol_multiplier);
  }
} // closing namespace OpenMS
