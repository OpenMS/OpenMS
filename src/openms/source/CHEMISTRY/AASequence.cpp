// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Andreas Bertsch $
// --------------------------------------------------------------------------

#include <OpenMS/CHEMISTRY/ResidueModification.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include "SatelliteIonHelpers.h"

#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CHEMISTRY/ResidueDB.h>
#include <OpenMS/CHEMISTRY/ModificationsDB.h>

#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/CONCEPT/Macros.h>
#include <OpenMS/CONCEPT/PrecisionWrapper.h>

#include <cmath>
#include <algorithm>
#include <map>
#include <optional>

using namespace std;

namespace OpenMS
{

namespace
{
  // Look up a terminal modification, trying each specificity in turn (e.g.
  // peptide terminus first, then protein terminus); throws if none matches.
  const ResidueModification* lookupTerminalMod_(const std::string& str,
      const std::string& mod,
      const std::string& res,
      std::initializer_list<ResidueModification::TermSpecificity> specificities)
  {
    const ModificationsDB* mod_db = ModificationsDB::getInstance();
    for (const auto spec : specificities)
    {
      try
      {
        return mod_db->getModification(mod, res, spec);
      }
      catch (...) {}
    }
    throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, str,
        "Cannot convert string to peptide modification. No terminal modification matches to term specificity and origin.");
  }

  // Residue code embedded in a modification name ending in "(...X)", e.g. "Acetyl (N-term C)" -> "C"
  std::string residueFromModName_(const std::string& modification)
  {
    std::string residue;
    if (modification.size() > 3 && StringUtils::hasSuffix(modification, ")"))
    {
      char last_char_no_parentheses = modification[modification.length() - 2];
      if (isupper(last_char_no_parentheses))
      {
        residue = last_char_no_parentheses;
      }
    }
    return residue;
  }

  // Resolve a terminal modification by name. Since the setters are called without further
  // specification we look for both the general and the protein terminus; for backwards
  // compatibility the general terminus is tried first (unless the name says "Protein X-term").
  const ResidueModification* terminalModByName_(const std::string& modification,
      const std::string& protein_term_tag,
      ResidueModification::TermSpecificity term_spec,
      ResidueModification::TermSpecificity protein_term_spec)
  {
    const std::string residue = residueFromModName_(modification);
    const ModificationsDB* mod_db = ModificationsDB::getInstance();
    if (!StringUtils::hasSubstring(modification, protein_term_tag))
    {
      // getModification unfortunately throws if nothing is found
      try
      {
        return mod_db->getModification(modification, residue, term_spec);
      }
      catch (...) {}
    }
    return mod_db->getModification(modification, residue, protein_term_spec);
  }

  // Resolve a terminal modification by its monoisotopic mass difference, creating an unknown
  // modification if nothing matches. @p fast_prefix is ".n" or ".c".
  const ResidueModification* terminalModByDiffMonoMass_(double diffMonoMass,
      const std::string& fast_prefix,
      ResidueModification::TermSpecificity term)
  {
    const double tol = 0.002;
    const ModificationsDB* mod_db = ModificationsDB::getInstance();
    bool multimatch = false;
    // quickly check for user-defined modification added by createUnknownFromMassString (e.g. M[+12321])
    const std::string diffMonoMassStr = ResidueModification::getDiffMonoMassWithBracket(diffMonoMass);
    // TODO make a distinction in the FullID about protein vs peptide term??
    const ResidueModification* mod = mod_db->searchModificationsFast(fast_prefix + diffMonoMassStr, multimatch);
    if (mod == nullptr)
    {
      mod = mod_db->getBestModificationByDiffMonoMass(diffMonoMass, tol, "", term);
    }
    if (mod == nullptr)
    {
      OPENMS_LOG_WARN << "Modification with monoisotopic mass diff. of " << diffMonoMassStr << " not found in databases with tolerance " << tol << ". Adding unknown modification.\n";
      mod = ResidueModification::createUnknownFromMassString(ResidueModification::getDiffMonoMassString(diffMonoMass),
                                                             diffMonoMass,
                                                             true,
                                                             term);
    }
    return mod;
  }

  // does the given ion/residue type include the N-/C-terminus (and thus its modification)?
  bool includesNTerm_(Residue::ResidueType type)
  {
    return type == Residue::Full || type == Residue::AIon ||
           type == Residue::BIon || type == Residue::CIon ||
           type == Residue::DIon ||
           type == Residue::NTerminal;
  }

  bool includesCTerm_(Residue::ResidueType type)
  {
    return type == Residue::Full || type == Residue::XIon ||
           type == Residue::YIon || type == Residue::ZIon ||
           type == Residue::Zp1Ion || type == Residue::Zp2Ion ||
           type == Residue::VIon || type == Residue::WIon ||
           type == Residue::CTerminal;
  }

  // Formula to add to an internal fragment to obtain the given (non-satellite) type,
  // or nullptr for Internal and the satellite ions (D/V/W) and unknown types.
  const EmpiricalFormula* internalToType_(Residue::ResidueType type)
  {
    switch (type)
    {
      case Residue::Full:      return &Residue::getInternalToFull();
      case Residue::NTerminal: return &Residue::getInternalToNTerm();
      case Residue::CTerminal: return &Residue::getInternalToCTerm();
      case Residue::AIon:      return &Residue::getInternalToAIon();
      case Residue::BIon:      return &Residue::getInternalToBIon();
      case Residue::CIon:      return &Residue::getInternalToCIon();
      case Residue::XIon:      return &Residue::getInternalToXIon();
      case Residue::YIon:      return &Residue::getInternalToYIon();
      case Residue::ZIon:      return &Residue::getInternalToZIon();
      case Residue::Zp1Ion:    return &Residue::getInternalToZp1Ion();
      case Residue::Zp2Ion:    return &Residue::getInternalToZp2Ion();
      default:                 return nullptr;
    }
  }

  // While PEPTIX[123]DE makes sense and represents an unknown mass of 123.0 Da, the
  // sequence PEPTIXDE does not, as the mass of a single, unknown residue is undefined.
  void throwIfUnknownResidue_(const Residue* r, const AASequence& seq, const char* message)
  {
    static const Residue* const rx = ResidueDB::getInstance()->getResidue("X");
    if (r == rx)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, message, seq.toString());
    }
  }

  const EmpiricalFormula& hydrogen_()
  {
    static const EmpiricalFormula h("H");
    return h;
  }
}

  AASequence::AASequence(const std::string& s)
  {
    parseString_(s, *this, true);
  }

  AASequence::AASequence(const char* s)
  {
    parseString_(s, *this, true);
  }

  AASequence::AASequence(const std::string& s, bool permissive)
  {
    parseString_(s, *this, permissive);
  }

  AASequence::AASequence(const char* s, bool permissive)
  {
    parseString_(s, *this, permissive);
  }

  const Residue& AASequence::getResidue(Size index) const
  {
    if (index >= peptide_.size())
    {
      throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, index, peptide_.size());
    }
    return *peptide_[index];
  }

  std::string AASequence::toString() const
  {
    std::stringstream ss;
    // a stream hides a std::bad_alloc of its buffer by default: the sequence would be returned cut off
    ss.exceptions(std::ios::badbit);
    ss << *this;
    return ss.str();
  }

  std::string AASequence::toUnmodifiedString() const
  {
    std::string tmp;
    for (ConstIterator it = begin(); it != end(); ++it)
    {
      tmp += it->getOneLetterCode();
    }
    return tmp;
  }

  std::string AASequence::toUniModString() const
  {
    std::string bs;
    if (empty()) return bs;

    // terminal modification: UniMod accession if available, otherwise the terminal mass
    auto append_terminal = [&bs](const ResidueModification& mod, const EmpiricalFormula& internal_to_term)
    {
      if (mod.getUniModRecordId() > -1)
      {
        bs += ".(" + mod.getUniModAccession() + ")";
      }
      else
      {
        bs += ".[" + StringUtils::toStr(internal_to_term.getMonoWeight() + mod.getDiffMonoMass()) + "]";
      }
    };

    if (hasNTerminalModification())
    {
      append_terminal(*n_term_mod_, Residue::getInternalToNTerm());
    }

    for (const Residue* r : peptide_)
    {
      const std::string& aa = r->getOneLetterCode();
      if (r->isModified())
      {
        const ResidueModification& mod = *(r->getModification());
        if (mod.getUniModRecordId() > -1)
        {
          bs += aa + "(" + mod.getUniModAccession() + ")";
        }
        else
        {
          bs += aa + "[" + StringUtils::toStr(r->getMonoWeight(Residue::Internal)) + "]";
        }
      }
      else  // amino acid not modified
      {
        bs += aa;
      }
    }

    if (hasCTerminalModification())
    {
      append_terminal(*c_term_mod_, Residue::getInternalToCTerm());
    }
    return bs;
  }

  std::string AASequence::toBracketString(bool integer_mass, bool mass_delta, const vector<std::string> & fixed_modifications) const
  {
    std::string bs;
    if (empty())
    {
      return bs;
    }

    auto is_fixed = [&fixed_modifications](const ResidueModification& mod)
    {
      return std::find(fixed_modifications.begin(), fixed_modifications.end(), mod.getFullId()) != fixed_modifications.end();
    };

    // "[<sign><mass>]"; the '-' will be printed automatically by conversion to string
    auto mass_tag = [integer_mass](const std::string& sign, double mass)
    {
      if (integer_mass)
      {
        return std::string("[") + sign + static_cast<int>(std::round(mass)) + "]";
      }
      return "[" + sign + StringUtils::toStr(mass) + "]";
    };

    // terminal modification (e.g. "Acetyl (N-term)"), only added to string if not a fixed modification
    auto append_terminal = [&](char prefix, const ResidueModification& mod, const EmpiricalFormula& internal_to_term)
    {
      if (is_fixed(mod)) return;
      double nominal_mass = mod.getDiffMonoMass();
      if (!mass_delta)
      {
        nominal_mass += internal_to_term.getMonoWeight();
      }
      bs += prefix + mass_tag((mass_delta && nominal_mass > 0) ? "+" : "", nominal_mass);
    };

    if (hasNTerminalModification())
    {
      append_terminal('n', *n_term_mod_, Residue::getInternalToNTerm());
    }

    for (const Residue* r : peptide_)
    {
      const std::string aa = !r->getOneLetterCode().empty() ? r->getOneLetterCode() : "X";
      bs += aa;
      if (!r->isModified() || is_fixed(*r->getModification()))
      {
        continue; // don't print fixed modification
      }

      if (aa == "X" || !mass_delta) // cannot have delta mass for X
      {
        bs += mass_tag("", r->getMonoWeight(Residue::Internal));
      }
      else
      {
        const double nominal_mass = r->getModification()->getDiffMonoMass();
        bs += mass_tag(nominal_mass > 0 ? "+" : "", nominal_mass);
      }
    }

    if (hasCTerminalModification())
    {
      append_terminal('c', *c_term_mod_, Residue::getInternalToCTerm());
    }
    return bs;
  }

  bool AASequence::operator<(const AASequence& rhs) const
  {
    // check size
    if (peptide_.size() != rhs.peptide_.size())
    {
      return (peptide_.size() < rhs.peptide_.size());
    }

    // compare modifications by content, because addresses change from run to run and ids are not unique:
    // "no mod" is less than "any mod"; std::nullopt if identical (also at different addresses: the rest decides then)
    auto mod_less = [](const ResidueModification* a, const ResidueModification* b) -> std::optional<bool>
    {
      if (a == b) return std::nullopt;
      if (a == nullptr) return true;
      if (b == nullptr) return false;
      if (*a < *b) return true;
      if (*b < *a) return false;
      return std::nullopt;
    };

    if (const auto less = mod_less(n_term_mod_, rhs.n_term_mod_))
    {
      return *less;
    }

    // check one letter codes
    for (ConstIterator a = begin(), b = rhs.begin(); a != end(); ++a, ++b)
    {
      if (a->getOneLetterCode() != b->getOneLetterCode())
      {
        return (a->getOneLetterCode() < b->getOneLetterCode());
      }
      if (const auto less = mod_less(a->getModification(), b->getModification()))
      {
        return *less;
      }
    }

    // c-term
    return mod_less(c_term_mod_, rhs.c_term_mod_).value_or(false);
  }

  void AASequence::validateSatelliteIon_(Residue::ResidueType type) const
  {
    if (peptide_.empty() || (type != Residue::DIon && type != Residue::WIon && type != Residue::VIon)) return;
    const Residue& residue = type == Residue::DIon ? *peptide_.back() : *peptide_.front();
    const bool has_loss = type == Residue::VIon ? residue.hasVLoss() : residue.hasSatelliteLoss();
    if (!has_loss || !Internal::supportsSatelliteTerminus(*this, type, size()))
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "Cannot calculate " + Residue::getResidueTypeName(type) + " for unsupported or modified cleavage residue.", toString());
    }
  }

  EmpiricalFormula AASequence::getFormula(Residue::ResidueType type, Int charge) const
  {
    validateSatelliteIon_(type);
    if (peptide_.empty())
    {
      OPENMS_LOG_ERROR << "AASequence::getFormula: Formula for ResidueType " << type << " not defined for sequences of length 0.\n";
      return EmpiricalFormula("");
    }

    // Initialize with the missing/additional protons
    EmpiricalFormula ef;
    ef.setCharge(charge);

    // terminal modifications
    if (n_term_mod_ != nullptr && includesNTerm_(type))
    {
      ef += n_term_mod_->getDiffFormula();
    }
    if (c_term_mod_ != nullptr && includesCTerm_(type))
    {
      ef += c_term_mod_->getDiffFormula();
    }

    for (auto const& e : peptide_)
    {
      throwIfUnknownResidue_(e, *this, "Cannot get EF of sequence with unknown AA 'X'.");
      ef += e->getFormula(Residue::Internal);
    }

    // add the missing formula part
    if (const EmpiricalFormula* to_type = internalToType_(type))
    {
      return ef + *to_type;
    }
    switch (type)
    {
      case Residue::Internal:
        return ef;
      case Residue::DIon:
        return ef + Residue::getInternalToAIon() + hydrogen_() - peptide_.back()->getSatelliteLossFormula();
      case Residue::VIon:
        return ef + Residue::getInternalToYIon() - peptide_.front()->getVLossFormula();
      case Residue::WIon:
        return ef + Residue::getInternalToZp1Ion() - peptide_.front()->getSatelliteLossFormula();
      default:
        OPENMS_LOG_ERROR << "AASequence::getFormula: unknown ResidueType\n";
        return ef;
    }
  }

  double AASequence::getAverageWeight(Residue::ResidueType type, Int charge) const
  {
    // check whether tags are present
    double tag_offset(0);
    for (auto const& e : peptide_)
    {
      throwIfUnknownResidue_(e, *this, "Cannot get weight of sequence with unknown AA 'X' with unknown mass.");
      if (e->getOneLetterCode().empty())
      {
        tag_offset += e->getAverageWeight(Residue::Internal);
      }
    }
    // TODO inefficient, if averageWeight is already set in the Residue
    return tag_offset + getFormula(type, charge).getAverageWeight();
  }

  double AASequence::getMZ(Int charge, Residue::ResidueType type) const
  {
    if (charge == 0)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Can't calculate mass-to-charge ratio for charge=0.", toString());
    }
    return getMonoWeight(type, charge) / charge;
  }

  double AASequence::getMonoWeight(Residue::ResidueType type, Int charge) const
  {
    validateSatelliteIon_(type);
    if (peptide_.empty())
    {
      OPENMS_LOG_ERROR << "AASequence::getMonoWeight: Mass for ResidueType " << type << " not defined for sequences of length 0.\n";
      return 0.0;
    }

    double mono_weight(Constants::PROTON_MASS_U * charge);

    // terminal modifications
    if (n_term_mod_ != nullptr && includesNTerm_(type))
    {
      mono_weight += n_term_mod_->getDiffMonoMass();
    }
    if (c_term_mod_ != nullptr && includesCTerm_(type))
    {
      mono_weight += c_term_mod_->getDiffMonoMass();
    }

    for (auto const& e : peptide_)
    {
      throwIfUnknownResidue_(e, *this, "Cannot get weight of sequence with unknown AA 'X' with unknown mass.");
      mono_weight += e->getMonoWeight(Residue::Internal);
    }

    // add the missing formula part
    if (const EmpiricalFormula* to_type = internalToType_(type))
    {
      return mono_weight + to_type->getMonoWeight();
    }
    switch (type)
    {
      case Residue::Internal:
        return mono_weight;
      case Residue::DIon:
        return mono_weight + Residue::getInternalToAIon().getMonoWeight() + hydrogen_().getMonoWeight() - peptide_.back()->getSatelliteLossFormula().getMonoWeight();
      case Residue::VIon:
        return mono_weight + Residue::getInternalToYIon().getMonoWeight() - peptide_.front()->getVLossFormula().getMonoWeight();
      case Residue::WIon:
        return mono_weight + Residue::getInternalToZp1Ion().getMonoWeight() - peptide_.front()->getSatelliteLossFormula().getMonoWeight();
      default:
        OPENMS_LOG_ERROR << "AASequence::getMonoWeight: unknown ResidueType\n";
        return mono_weight;
    }
  }

  const Residue& AASequence::operator[](Size index) const
  {
    return getResidue(index);
  }

  AASequence& AASequence::operator+=(const AASequence& sequence)
  {
    peptide_.insert(peptide_.end(), sequence.peptide_.begin(), sequence.peptide_.end());
    return *this;
  }

  AASequence AASequence::operator+(const AASequence& sequence) const
  {
    AASequence seq;
    seq.peptide_.reserve(peptide_.size() + sequence.peptide_.size());
    seq.peptide_.assign(peptide_.begin(), peptide_.end());
    seq.peptide_.insert(seq.peptide_.end(), sequence.peptide_.begin(), sequence.peptide_.end());
    return seq;
  }

  AASequence AASequence::operator+(const Residue* residue) const
  {
    if (!ResidueDB::getInstance()->hasResidue(residue))
    {
      throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "given residue");
    }
    AASequence seq = *this;
    seq.peptide_.push_back(residue); // already validated above
    return seq;
  }

  AASequence AASequence::fromResidues(std::vector<const Residue*>&& residues)
  {
    AASequence aas;
    aas.peptide_ = std::move(residues);
    return aas;
  }

  AASequence& AASequence::operator+=(const Residue* residue)
  {
    if (!ResidueDB::getInstance()->hasResidue(residue))
    {
      throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "given residue");
    }
    peptide_.push_back(residue);
    return *this;
  }

  Size AASequence::size() const
  {
    return peptide_.size();
  }

  AASequence AASequence::getPrefix(Size index) const
  {
    if (index > size())
    {
      throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, index, size());
    }
    if (index == size())
    {
      return *this;
    }

    AASequence seq;
    seq.n_term_mod_ = n_term_mod_;
    seq.peptide_.reserve(index);
    seq.peptide_.insert(seq.peptide_.end(), peptide_.begin(), peptide_.begin() + index);
    return seq;
  }

  AASequence AASequence::getSuffix(Size index) const
  {
    if (index > size())
    {
      throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, index, size());
    }

    if (index == size())
    {
      return *this;
    }

    AASequence seq;
    seq.c_term_mod_ = c_term_mod_;
    seq.peptide_.reserve(size() - index);
    seq.peptide_.insert(seq.peptide_.end(), peptide_.begin() + (size() - index), peptide_.end());
    return seq;
  }

  AASequence AASequence::getSubsequence(Size index, UInt num) const
  {
    if (index >= size())
    {
      throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, index, size());
    }
    if (index + num > size())
    {
      throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, index + num, size());
    }

    AASequence seq;
    if (index == 0)
    {
      seq.n_term_mod_ = n_term_mod_;
    }
    if (index + num == this->size())
    {
      seq.c_term_mod_ = c_term_mod_;
    }
    seq.peptide_.reserve(num);
    seq.peptide_.insert(seq.peptide_.end(), peptide_.begin() + index, peptide_.begin() + index + num);

    return seq;
  }

  bool AASequence::has(const Residue& residue) const
  {
    return std::any_of(peptide_.begin(), peptide_.end(), [&residue](const Residue* rp) { return *rp == residue; });
  }

  bool AASequence::hasSubsequence(const AASequence& sub) const
  {
    if (sub.empty())
    {
      return true;
    }
    return std::search(peptide_.begin(), peptide_.end(), sub.peptide_.begin(), sub.peptide_.end()) != peptide_.end();
  }

  bool AASequence::hasPrefix(const AASequence& sequence) const
  {
    if (sequence.empty())
    {
      return true;
    }
    if (sequence.size() > peptide_.size())
    {
      return false;
    }
    if (sequence.n_term_mod_ != n_term_mod_)
    {
      return false;
    }
    if (sequence.size() == peptide_.size() && sequence.c_term_mod_ != c_term_mod_)
    {
      return false;
    }

    return std::equal(sequence.peptide_.begin(), sequence.peptide_.end(), peptide_.begin());
  }

  bool AASequence::hasSuffix(const AASequence& sequence) const
  {
    if (sequence.empty())
    {
      return true;
    }
    if (sequence.size() > peptide_.size())
    {
      return false;
    }
    if (sequence.c_term_mod_ != c_term_mod_)
    {
      return false;
    }
    if (sequence.size() == peptide_.size() && sequence.n_term_mod_ != n_term_mod_)
    {
      return false;
    }

    return std::equal(sequence.peptide_.rbegin(), sequence.peptide_.rend(), peptide_.rbegin());
  }

  bool AASequence::operator==(const AASequence& peptide) const
  {
    // identical Residue pointers imply identical (modified) residues
    return peptide_ == peptide.peptide_ &&
           n_term_mod_ == peptide.n_term_mod_ &&
           c_term_mod_ == peptide.c_term_mod_;
  }

  bool AASequence::operator!=(const AASequence& peptide) const
  {
    return !(*this == peptide);
  }

  bool AASequence::empty() const
  {
    return peptide_.empty();
  }

  bool AASequence::isModified() const
  {
    if (n_term_mod_ != nullptr || c_term_mod_ != nullptr)
    {
      return true;
    }

    return std::any_of(peptide_.begin(), peptide_.end(), [](const Residue* r) { return r->isModified(); });
  }

  std::ostream& operator<<(std::ostream& os, const AASequence& peptide)
  {
    // this is basically the implementation of toString

    // deal with N-terminal modifications first
    if (peptide.n_term_mod_ != nullptr)
    {
      os << peptide.n_term_mod_->toString();
    }

    for (const auto& aa : peptide)
    {
      os << aa.toString();
    }

    // deal with C-terminal modifications
    if (peptide.c_term_mod_ != nullptr)
    {
      os << peptide.c_term_mod_->toString();
    }

    return os;
  }

  std::string::const_iterator AASequence::parseModRoundBrackets_(const std::string::const_iterator str_it,
                                                           const std::string& str,
                                                           AASequence& aas,
                                                           const ResidueModification::TermSpecificity& specificity)
  {
    OPENMS_PRECONDITION(*str_it == '(', "Modification must start with '('.");

    std::string::const_iterator mod_start = str_it;
    std::string::const_iterator mod_end = ++mod_start;
    Size open_brackets = 1;

    while (mod_end != str.end())
    {
      if (*mod_end == ')')
      {
        --open_brackets;
      }
      else if (*mod_end == '(')
      {
        ++open_brackets;
      }

      if (!open_brackets)
      {
        break;
      }
      ++mod_end;
    }

    // Extract the actual modification as string
    std::string mod(mod_start, mod_end);
    if (mod_end == str.end())
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, str,
          "Cannot convert string to peptide modification: missing ')'");
    }

    // First search for N or C terminal modifications (start of peptide indicates N-terminal modification as well)
    if (aas.peptide_.empty() || specificity == ResidueModification::N_TERM ||
                                specificity == ResidueModification::PROTEIN_N_TERM)
    {
      // Advance iterator one or two positions (we may or may not have a dot
      // after the closing bracket) to point to the first AA of the peptide.
      std::string::const_iterator next_aa = mod_end;
      ++next_aa;
      if (*next_aa == '.') ++next_aa;

      const std::string res(1, *next_aa);
      if (specificity == ResidueModification::PROTEIN_N_TERM)
      {
        aas.n_term_mod_ = lookupTerminalMod_(str, mod, res, {ResidueModification::PROTEIN_N_TERM});
      }
      else
      {
        //TODO why are we allowing Protein Term here?
        aas.n_term_mod_ = lookupTerminalMod_(str, mod, res, {ResidueModification::N_TERM, ResidueModification::PROTEIN_N_TERM});
      }
      return mod_end;
    }

    // get one letter code of unmodified version
    const std::string& res = aas.peptide_.back()->getOneLetterCode();
    if (specificity == ResidueModification::PROTEIN_C_TERM)
    {
      aas.c_term_mod_ = lookupTerminalMod_(str, mod, res, {ResidueModification::PROTEIN_C_TERM});
      return mod_end;
    }
    else if (specificity == ResidueModification::C_TERM)
    {
      //TODO why are we allowing Protein Term here?
      aas.c_term_mod_ = lookupTerminalMod_(str, mod, res, {ResidueModification::C_TERM, ResidueModification::PROTEIN_C_TERM});
      return mod_end;
    }

    try
    {
      const Residue* internal = ResidueDB::getInstance()->getModifiedResidue(aas.peptide_.back(), mod);
      aas.peptide_.back() = internal;
    }
    catch(...)  // no internal mod for this residue
    {
      // TODO: get rid of this code path, its deprecated and is only a hack for
      // C/N-terminal modifications that don't use the dot notation
      if (std::distance(str_it, str.begin()) == -1)
      {
        // old ambiguous notation: Modification might be at first amino acid or at N-terminus
        aas.n_term_mod_ = lookupTerminalMod_(str, mod, res, {ResidueModification::N_TERM, ResidueModification::PROTEIN_N_TERM});
      }
      else if (std::distance(mod_end, str.end()) == 1) // potentially a C-terminal mod without explicitly declaring it using dot notation?
      {
        // old ambiguous notation: Modification might be at last amino acid or at C-terminus
        aas.c_term_mod_ = lookupTerminalMod_(str, mod, res, {ResidueModification::C_TERM, ResidueModification::PROTEIN_C_TERM});
      }
      else
      {
        // neither internal nor terminal modification matches to our database
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "Cannot convert string to peptide modification. No modification matches in our database.", mod);
      }
    }
    return mod_end;
  }

  std::string::const_iterator AASequence::parseModSquareBrackets_(const std::string::const_iterator str_it,
                                                            const std::string& str,
                                                            AASequence& aas,
                                                            const ResidueModification::TermSpecificity& specificity)
  {
    OPENMS_PRECONDITION(*str_it == '[', "Modification must start with '['.");

    std::string::const_iterator mod_start = str_it;
    std::string::const_iterator mod_end = ++mod_start;
    while ((mod_end != str.end()) && (*mod_end != ']')) {++mod_end;}

    // Extract the actual modification as string
    std::string mod(mod_start, mod_end);
    if (mod_end == str.end())
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, str,
          "Cannot convert string to peptide modification: missing ']'");
    }

    double mass = StringUtils::toDouble(mod);
    size_t decimal_pos = mod.find('.');
    bool integer_mass = (decimal_pos == std::string::npos);
    double tolerance = 0.5; // for integer mass values
    if (!integer_mass) // float mass values -> adapt tolerance to decimal precision
    {
      // number of digits written after the decimal point (a leading '+'/'-' does not affect it)
      size_t n_decimals = mod.size() - decimal_pos - 1;
      // match with the precision the mass was written with, i.e. allow one unit in the last
      // written digit. Note that this used to under-count the decimals by one, so e.g. "[-0.5]"
      // was matched with a tolerance of 1.0 Da and could pick up an arbitrary modification.
      tolerance = std::pow(10.0, -int(n_decimals));
    }
    bool delta_mass = (mod[0] == '+') || (mod[0] == '-');
    const ModificationsDB* mod_db = ModificationsDB::getInstance();

    const Residue* residue = nullptr;

    // look up a terminal modification for @p res: for non-integer masses pick the closest one
    // inside the tolerance, for integer masses take the first one inside the tolerance
    // (absolute masses are converted to mass differences using @p internal_to_term)
    auto findTerminalMod = [&](const std::string& res, const EmpiricalFormula& internal_to_term,
                               ResidueModification::TermSpecificity term) -> const ResidueModification*
    {
      const double mod_mass = delta_mass ? mass : mass - internal_to_term.getMonoWeight();
      if (!integer_mass)
      {
        return mod_db->getBestModificationByDiffMonoMass(mod_mass, tolerance, res, term);
      }
      std::vector<std::string> term_mods;
      mod_db->searchModificationsByDiffMonoMass(term_mods, mod_mass, tolerance, res, term);
      return term_mods.empty() ? nullptr : mod_db->getModification(term_mods[0], res, term);
    };

    // handle N-term modification
    if (specificity == ResidueModification::N_TERM)
    {
      // Advance iterator one or two positions (we may or may not have a dot
      // after the closing bracket) to point to the first AA of the peptide.
      std::string::const_iterator next_aa = mod_end;
      ++next_aa;
      if (*next_aa == '.') ++next_aa;
      if (const ResidueModification* term_mod = findTerminalMod(std::string(1, *next_aa), Residue::getInternalToNTerm(), ResidueModification::N_TERM))
      {
        aas.n_term_mod_ = term_mod;
        return mod_end;
      }

      OPENMS_LOG_WARN << "Warning: unknown N-terminal modification '" + mod + "' - adding it to the database\n";
    }
    else if (specificity == ResidueModification::ANYWHERE) // internal (not exclusively terminal) modification
    {
      residue = aas.peptide_.back();
      if (delta_mass && (residue->getMonoWeight() <= 0.0)) // not allowed
      {
        throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, str,
            "Using a mass difference to specify a modification on a residue of unknown mass is not supported in '" + \
            residue->getOneLetterCode() + "[" + mod +  "]'");
      }

      if (!delta_mass) // compute delta mass based on residue mass
      {
        // we expect that all masses are relative to the full mass of the
        // residue, not its "internal" mass in the peptide (loss of H2O)!
        mass -= residue->getMonoWeight(Residue::Internal);
        delta_mass = true; // in case we need to create a new residue below
      }

      const std::string& res = residue->getOneLetterCode();
      if (integer_mass) // use first modification that matches approximately
      {
        std::vector<std::string> res_mods;
        mod_db->searchModificationsByDiffMonoMass(res_mods, mass, tolerance, res, ResidueModification::ANYWHERE);
        if (!res_mods.empty())
        {
          aas.peptide_.back() = ResidueDB::getInstance()->getModifiedResidue(residue, res_mods[0]);
          return mod_end;
        }
      }
      else // float mass -> use best-matching modification
      {
        const ResidueModification* res_mod = mod_db->getBestModificationByDiffMonoMass(mass, tolerance, res, ResidueModification::ANYWHERE);
        if (res_mod)
        {
          std::string id = res_mod->getId();
          if (id.empty()) id = res_mod->getFullId();
          aas.peptide_.back() = ResidueDB::getInstance()->getModifiedResidue(residue, id);
          return mod_end;
        }
      }

      // no internal modification found: try terminal ones (delta_mass is set, so the terminal offsets are not used)
      if (aas.size() == 1) // N-terminal mod.?
      {
        if (const ResidueModification* term_mod = findTerminalMod(res, Residue::getInternalToNTerm(), ResidueModification::N_TERM))
        {
          aas.n_term_mod_ = term_mod;
          return mod_end;
        }
      }
      else if (std::distance(mod_end, str.end()) == 1) // C-terminal mod.?
      {
        if (const ResidueModification* term_mod = findTerminalMod(res, Residue::getInternalToCTerm(), ResidueModification::C_TERM))
        {
          aas.c_term_mod_ = term_mod;
          return mod_end;
        }
      }
      if (residue->getOneLetterCode() != "X") // don't warn for mass tags
      {
        OPENMS_LOG_WARN << "Warning: unknown modification '" + mod + "' of residue '" +
            residue->getOneLetterCode() + "' - adding it to the database\n";
      }
    }
    else if (specificity == ResidueModification::C_TERM)
    {
      residue = aas.peptide_.back();
      if (const ResidueModification* term_mod = findTerminalMod(residue->getOneLetterCode(), Residue::getInternalToCTerm(), ResidueModification::C_TERM))
      {
        aas.c_term_mod_ = term_mod;
        return mod_end;
      }

      OPENMS_LOG_WARN << "Warning: unknown C-terminal modification '" + mod + "' - adding it to the database\n";
    }

    // -----------------------------------
    // Dealing with an unknown modification
    // -----------------------------------

    const ResidueModification* new_mod = ResidueModification::createUnknownFromMassString(mod,
                                                                                          mass,
                                                                                          delta_mass,
                                                                                          specificity,
                                                                                          residue);

    // Notes on mass calculation: AASequence::getMonoWeight uses DiffMonoMass
    // for its calculation of C/N-terminal modification mass and it uses
    // getMonoWeight(Residue::Internal) for each Residue. The Residue weight is
    // set when adding a modification using setModification_
    if (specificity == ResidueModification::N_TERM)
    {
      aas.n_term_mod_ = new_mod;
      return mod_end;
    }
    else if (specificity == ResidueModification::C_TERM)
    {
      aas.c_term_mod_ = new_mod;
      return mod_end;
    }
    else
    {
      // Note: this calls setModification_ on a new Residue which changes its
      // weight to the weight of the modification (set above)
      aas.peptide_.back() = ResidueDB::getInstance()->
        getModifiedResidue(residue, new_mod->getFullId());
      return mod_end;
    }
  }

  void AASequence::parseString_(const std::string& pep, AASequence& aas,
                                bool permissive)
  {
    // Reserving space, populate it and then shrink again (since we probably
    // over-allocate due to modifications). This substantially speeds up the
    // function for unmodified sequences (3x speedup).
    aas.peptide_.clear();

    std::string peptide(pep);
    StringUtils::trim(peptide);
    aas.peptide_.reserve(peptide.size());

    if (peptide.empty()) return;

    // remove optional n and c at start and end of string
    if (peptide[0] == 'n')
    {
      peptide.erase(0,1);
    }
    if (peptide.empty())
    {
      return;
    }
    if (peptide.back() == 'c')
    {
      peptide.pop_back();
    }

    if (peptide.empty()) return;

    // detect if this is the new dot notation containing dots for termini and
    // track if last char denoted a terminus
    bool dot_terminal(false), dot_notation(false);

    static const ResidueDB* rdb = ResidueDB::getInstance();

    for (std::string::const_iterator str_it = peptide.begin();
         str_it != peptide.end(); ++str_it)
    {
      // skip (optional) terminal delimiters, but remember that last character was a terminal one
      if (*str_it == '.')
      {
        dot_notation = true;
        dot_terminal = true;
        continue;
      }

      // 1. default case: add unmodified, standard residue
      const Residue* r = rdb->getResidue(*str_it); // "isalpha" check not needed
      if (r)
      {
        dot_terminal = false; // since we found an AA, we are not at a terminal position any more
        aas.peptide_.push_back(r);
        continue;
      }

      // 2. modification:
      //   determine specificity:
      //     - at termini we first assume we are dealing with a N- or C-terminal modifications
      //       and fall back to (internal) modifications if there is none in our DB
      //     - otherwise we can be sure we are dealing with an internal modification
      ResidueModification::TermSpecificity specificity = ResidueModification::ANYWHERE;

      if (str_it == peptide.begin() || (dot_notation && dot_terminal && aas.peptide_.empty()) )
      {
        specificity = ResidueModification::N_TERM;
      }
      else if (*str_it == 'c')
      {
        // note that still c[...] type substring remains as only single c have been erased before
        // skip 'c', record that we are dealing with a C-terminal
        ++str_it;
        specificity = ResidueModification::C_TERM;
      }
      else if (dot_notation && dot_terminal && !aas.peptide_.empty())
      {
        specificity = ResidueModification::C_TERM;
      }

      if (*str_it == '(')
      {
        str_it = parseModRoundBrackets_(str_it, peptide, aas, specificity);
      }
      else if (*str_it == '[')
      {
        str_it = parseModSquareBrackets_(str_it, peptide, aas, specificity);
      }
      else
      {
        if (permissive && ((*str_it == '*') || (*str_it == '#') ||
                           (*str_it == '+')))
        { // stop codons
          aas.peptide_.push_back(rdb->getResidue('X'));
        }
        else if (permissive && (*str_it == ' '))
        { // skip, i.e. do nothing here
        }
        else
        {
          throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, peptide,
              "Cannot convert string to amino acid sequence: unexpected character '" + StringUtils::toStr(*str_it) + "'");
        }
      }

      dot_terminal = false; // previous char was no dot
    }

    // We do NOT deal with a single, unmodified X residue here,
    // since the user might just want to represent the sequence (including modifications on other AA's),
    // e.g. when digesting a peptide
    // We check for 'weightless' X in places where a mass is needed, e.g. during getMonoMass()

    aas.peptide_.shrink_to_fit();
  }

  void AASequence::getAAFrequencies(std::map<std::string, Size>& frequency_table) const
  {
    frequency_table.clear();
    for (std::vector<const Residue*>::const_iterator it = peptide_.begin(); it != peptide_.end(); ++it)
    {
      ++frequency_table[(*it)->getOneLetterCode()];
    }
  }

  void AASequence::setModification(Size index, const std::string& modification)
  {
    if (index >= peptide_.size())
    {
      throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, index, peptide_.size());
    }

    if (!modification.empty())
    {
      peptide_[index] = ResidueDB::getInstance()->getModifiedResidue(peptide_[index], modification);
    }
    else // remove modification
    {
      peptide_[index] = ResidueDB::getInstance()->getResidue(peptide_[index]->getOneLetterCode());
    }
  }

  void AASequence::setModification(Size index, const ResidueModification* modindb)
  {
    if (index >= peptide_.size())
    {
      throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, index, peptide_.size());
    }
    peptide_[index] = ResidueDB::getInstance()->getModifiedResidue(peptide_[index], modindb);
  }

  void AASequence::setModification(Size index, const ResidueModification& modification)
  {
    if (index >= peptide_.size())
    {
      throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, index, peptide_.size());
    }
    peptide_[index] = ResidueDB::getInstance()->getModifiedResidue(peptide_[index], findOrAddModification_(modification));
  }

  void AASequence::setModificationByDiffMonoMass(Size index, double diffMonoMass)
  {
    if (index >= peptide_.size())
    {
      throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, index, peptide_.size());
    }

    const ResidueDB* residue_db = ResidueDB::getInstance();
    const Residue* base_residue = residue_db->getResidue(peptide_[index]->getOneLetterCode());
    const bool has_existing_modification = peptide_[index]->isModified();
    const double combined_diff_mono_mass =
      diffMonoMass + (has_existing_modification ? peptide_[index]->getMonoWeight() - base_residue->getMonoWeight() : 0.0);

    const ModificationsDB* mod_db = ModificationsDB::getInstance();
    bool multimatch = false;
    // quickly check for user-defined modification added by createUnknownFromMassString (e.g. M[+12321])
    const std::string diff_mono_mass_str = ResidueModification::getDiffMonoMassWithBracket(combined_diff_mono_mass);
    const ResidueModification* mod = mod_db->searchModificationsFast(base_residue->getOneLetterCode() + diff_mono_mass_str, multimatch);
    const double tol = 0.002;
    if (mod == nullptr && !has_existing_modification)
    {
      mod = mod_db->getBestModificationByDiffMonoMass(combined_diff_mono_mass, tol, base_residue->getOneLetterCode(), ResidueModification::ANYWHERE);
    }
    if (mod == nullptr)
    {
      OPENMS_LOG_WARN << "Modification with monoisotopic mass diff. of " << diff_mono_mass_str << " not found in databases with tolerance " << tol
                      << ". Adding unknown modification.\n";
      mod = ResidueModification::createUnknownFromMassString(
        ResidueModification::getDiffMonoMassString(combined_diff_mono_mass),
        combined_diff_mono_mass,
        true,
        ResidueModification::ANYWHERE,
        base_residue);
    }
    peptide_[index] = residue_db->getModifiedResidue(base_residue, mod);
  }

  void AASequence::setModification(Size index, const Residue* modification)
  {
    peptide_[index] = modification;
  }

  void AASequence::setNTerminalModification(const std::string& modification)
  {
    n_term_mod_ = modification.empty() ? nullptr :
      terminalModByName_(modification, "Protein N-term", ResidueModification::N_TERM, ResidueModification::PROTEIN_N_TERM);
  }

  void AASequence::setCTerminalModification(const std::string& modification)
  {
    c_term_mod_ = modification.empty() ? nullptr :
      terminalModByName_(modification, "Protein C-term", ResidueModification::C_TERM, ResidueModification::PROTEIN_C_TERM);
  }

  void AASequence::setCTerminalModification(const ResidueModification& mod)
  {
    c_term_mod_ = findOrAddModification_(mod);
  }

  void AASequence::setNTerminalModification(const ResidueModification& mod)
  {
    n_term_mod_ = findOrAddModification_(mod);
  }

  const ResidueModification* AASequence::findOrAddModification_(const ResidueModification& mod)
  {
    const ModificationsDB* mod_db = ModificationsDB::getInstance();
    //TODO think again. Most functions here or in ModificationsDB only check for fullID
    const ResidueModification* modindb = mod_db->searchModification(mod);
    return modindb != nullptr ? modindb : mod_db->addNewModification_(mod);
  }

  void AASequence::setCTerminalModification(const ResidueModification* modification)
  {
    c_term_mod_ = modification;
  }

  void AASequence::setNTerminalModification(const ResidueModification* modification)
  {
    n_term_mod_ = modification;
  }

  void AASequence::setCTerminalModificationByDiffMonoMass(double diffMonoMass, bool protein_term)
  {
    c_term_mod_ = terminalModByDiffMonoMass_(diffMonoMass, ".c",
      protein_term ? ResidueModification::PROTEIN_C_TERM : ResidueModification::C_TERM);
  }

  void AASequence::setNTerminalModificationByDiffMonoMass(double diffMonoMass, bool protein_term)
  {
    n_term_mod_ = terminalModByDiffMonoMass_(diffMonoMass, ".n",
      protein_term ? ResidueModification::PROTEIN_N_TERM : ResidueModification::N_TERM);
  }

  const std::string& AASequence::getNTerminalModificationName() const
  {
    static const std::string EMPTY;
    if (n_term_mod_ == nullptr) return EMPTY;
    return n_term_mod_->getId();
  }

  const ResidueModification* AASequence::getNTerminalModification() const
  {
    return n_term_mod_;
  }

  const ResidueModification* AASequence::getCTerminalModification() const
  {
    return c_term_mod_;
  }

  const std::string& AASequence::getCTerminalModificationName() const
  {
    static const std::string EMPTY;
    if (c_term_mod_ == nullptr) return EMPTY;
    return c_term_mod_->getId();
  }

  bool AASequence::hasNTerminalModification() const
  {
    return n_term_mod_ != nullptr;
  }

  bool AASequence::hasCTerminalModification() const
  {
    return c_term_mod_ != nullptr;
  }

  AASequence AASequence::fromString(const std::string& s, bool permissive)
  {
    AASequence aas;
    parseString_(s, aas, permissive);
    return aas;
  }

  AASequence AASequence::fromString(const char* s, bool permissive)
  {
    AASequence aas;
    parseString_(std::string(s), aas, permissive);
    return aas;
  }

}
