// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Samuel Wein $
// $Authors: Samuel Wein, Timo Sachsenberg, Hendrik Weisser $
// --------------------------------------------------------------------------

#include <OpenMS/CHEMISTRY/NASequence.h>
#include <OpenMS/CHEMISTRY/RibonucleotideDB.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/CONCEPT/Macros.h>
#include <algorithm>
#include <iterator>
#include <string>
#include <utility>

using namespace std;

namespace OpenMS
{
  namespace
  {
    /// Does the linkage following @p r (i.e. its 3' phosphate) carry a sulfur (phosphorothioate)?
    bool hasThiolLinkage(const Ribonucleotide* r)
    {
      return r->getCode().back() == '*';
    }

    /// 5' end of a subsequence of @p seq that starts at @p start: a phosphorothioate if the linkage before @p start is thiolated (necessary for calculating X and W ions), otherwise @p default_five_prime
    const RibonucleotideChainEnd* fivePrimeAfterCut(const vector<const Ribonucleotide*>& seq, Size start, const RibonucleotideChainEnd* default_five_prime)
    {
      if (start > 0 && hasThiolLinkage(seq[start - 1]))
      {
        static const RibonucleotideChainEnd* thiol_five_prime = RibonucleotideDB::getInstance()->getRibonucleotide("5'-p*");
        return thiol_five_prime;
      }
      return default_five_prime;
    }
  }

  NASequence::NASequence(vector<const Ribonucleotide*> seq, const RibonucleotideChainEnd* five_prime, const RibonucleotideChainEnd* three_prime)
  {
    seq_ = std::move(seq);
    five_prime_ = five_prime;
    three_prime_ = three_prime;
  }

  bool NASequence::operator==(const NASequence& rhs) const
  {
    return (tie(seq_, five_prime_, three_prime_) == tie(rhs.seq_, rhs.five_prime_, rhs.three_prime_));
  }

  bool NASequence::operator!=(const NASequence& rhs) const
  {
    return !(operator==(rhs));
  }

  bool NASequence::operator<(const NASequence& rhs) const
  {
    // can't use std::tie here as we might prefer sorting by string instead of pointer address

    // compare 5' mod
    if (five_prime_ != rhs.five_prime_)
    {
      return (five_prime_ < rhs.five_prime_);
    }
    // compare sequence length
    if (seq_.size() != rhs.seq_.size())
    {
      return (seq_.size() < rhs.seq_.size());
    }
    // compare pointers. If different, we compare the more expensive code (string)
    for (size_t i = 0; i != seq_.size(); ++i)
    {
      if (seq_[i] != rhs.seq_[i])
      {
        return (seq_[i]->getCode() < rhs.seq_[i]->getCode());
      }
    }

    // compare 3' mod
    if (three_prime_ != rhs.three_prime_)
    {
      return (three_prime_ < rhs.three_prime_);
    }

    // exactly equal
    return false;
  }

  void NASequence::setSequence(const vector<const Ribonucleotide*>& seq)
  {
    seq_ = seq;
  }

  bool NASequence::empty() const
  {
    return seq_.empty();
  }

  NASequence NASequence::getPrefix(Size length) const
  {
    if (length >= seq_.size())
    {
      throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, length, seq_.size() - 1);
    }
    return NASequence({seq_.begin(), seq_.begin() + length}, five_prime_, nullptr);
  }

  NASequence NASequence::getSuffix(Size length) const
  {
    if (length >= seq_.size())
    {
      throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, length, seq_.size() - 1);
    }
    const RibonucleotideChainEnd* five_prime = fivePrimeAfterCut(seq_, seq_.size() - length, nullptr);
    return NASequence({seq_.end() - length, seq_.end()}, five_prime, three_prime_);
  }

  NASequence NASequence::getSubsequence(Size start, Size length) const
  {
    if (start >= size())
    {
      throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, start, size());
    }
    if (length > size() - start)
      length = size() - start;

    const RibonucleotideChainEnd* five_prime = fivePrimeAfterCut(seq_, start, ((start == 0) ? five_prime_ : nullptr));
    const RibonucleotideChainEnd* three_prime = ((start + length == size()) ? three_prime_ : nullptr);
    vector<const Ribonucleotide*>::const_iterator it = seq_.begin() + start;
    return NASequence({it, it + length}, five_prime, three_prime);
  }

  float NASequence::getSequenceIdentity(const NASequence& other) const
  {
    if (seq_.size() != other.seq_.size())
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "Cannot compare two NASequences of unequal length");
    }

    if (seq_.empty())
    {
      return 1.0f;
    }

    int matching = 0;
    for (size_t i = 0; i < seq_.size(); ++i)
    {
      if (seq_[i] == other.seq_[i])
      {
        ++matching;
      }
    }
    return static_cast<float>(matching) / static_cast<float>(seq_.size());
  }

  EmpiricalFormula NASequence::getFormula(NASFragmentType type, Int charge) const
  {
    static const EmpiricalFormula H_form = EmpiricalFormula::hydrogen();
    static const EmpiricalFormula phosphate_form = EmpiricalFormula("HPO3");
    static const EmpiricalFormula thiophosphate_form = EmpiricalFormula("HPO2S1");
    static const EmpiricalFormula internal_to_full = EmpiricalFormula::water();
    static const EmpiricalFormula linkage_form = phosphate_form - internal_to_full;
    static const EmpiricalFormula thio_linkage_form = thiophosphate_form - internal_to_full;
    static const EmpiricalFormula thio_correction = EmpiricalFormula("SO-1");
    // 3' ions mirror the 5' ions: w ~ d, x ~ c, y ~ b, z ~ a
    static const EmpiricalFormula a_ion_to_full = EmpiricalFormula::water(-1);
    static const EmpiricalFormula b_ion_to_full = EmpiricalFormula();
    static const EmpiricalFormula c_ion_to_full = EmpiricalFormula("H-1PO2");
    static const EmpiricalFormula d_ion_to_full = phosphate_form;
    static const EmpiricalFormula aminusB_ion_to_full = EmpiricalFormula::water(-2);

    if (seq_.empty())
      return EmpiricalFormula();

    EmpiricalFormula our_form;
    // Add all the ribonucleotide masses
    for (const auto& i : seq_)
    {
      our_form += i->getFormula();
      // Add the phosphate (or thiophosphate) per linkage
      if (&i != &seq_.back()) // no linkage at last base
      {
        our_form += hasThiolLinkage(i) ? thio_linkage_form : linkage_form;
      }
    }

    EmpiricalFormula local_three_prime, local_five_prime;

    // Make local copies of the formulas for the terminal mods so we don't get into trouble dereferencing null ptrs
    if (three_prime_ != nullptr)
    {
      local_three_prime = three_prime_->getFormula() - H_form;
    }
    if (five_prime_ != nullptr)
    {
      local_five_prime = five_prime_->getFormula() - H_form;
    }

    const EmpiricalFormula charged_form = our_form + (H_form * charge);
    // phosphorothioate corrections, evaluated only for the ion types that need them:
    // c/d ions: thiolated linkage after the last nucleotide; w/x ions: thiolated 5' end
    const auto five_prime_thio = [&]() { return hasThiolLinkage(seq_.back()) ? thio_correction : EmpiricalFormula(); };
    const auto three_prime_thio = [&]() { return (local_five_prime == thiophosphate_form) ? thio_correction : EmpiricalFormula(); };

    switch (type)
    {
      case Full:
        return charged_form + local_five_prime + local_three_prime;

      case AminusB:
        return charged_form + local_five_prime + aminusB_ion_to_full - seq_.back()->getFormula() + seq_.back()->getBaselossFormula();

      case AIon:
        return charged_form + local_five_prime + a_ion_to_full;

      case BIon:
        return charged_form + local_five_prime + b_ion_to_full;

      case CIon:
        return charged_form + local_five_prime + c_ion_to_full + five_prime_thio();

      case DIon:
        return charged_form + local_five_prime + d_ion_to_full + five_prime_thio();

      case WIon:
        return charged_form + local_three_prime + d_ion_to_full + three_prime_thio();

      case XIon:
        return charged_form + local_three_prime + c_ion_to_full + three_prime_thio();

      case YIon:
        return charged_form + local_three_prime + b_ion_to_full;

      case ZIon:
        return charged_form + local_three_prime + a_ion_to_full;

      default:
        OPENMS_LOG_ERROR << "NASequence::getFormula: unsupported NASFragmentType" << endl;
    }

    return our_form;
  }

  void NASequence::set(size_t index, const Ribonucleotide* r)
  {
    seq_[index] = r;
  }

  bool NASequence::hasFivePrimeMod() const
  {
    return (five_prime_ != nullptr);
  }

  void NASequence::setFivePrimeMod(const RibonucleotideChainEnd* r)
  {
    five_prime_ = r;
  }

  const RibonucleotideChainEnd* NASequence::getFivePrimeMod() const
  {
    return five_prime_;
  }

  bool NASequence::hasThreePrimeMod() const
  {
    return (three_prime_ != nullptr);
  }

  void NASequence::setThreePrimeMod(const RibonucleotideChainEnd* r)
  {
    three_prime_ = r;
  }

  const RibonucleotideChainEnd* NASequence::getThreePrimeMod() const
  {
    return three_prime_;
  }

  double NASequence::getMonoWeight(NASFragmentType type, Int charge) const
  {
    //getFormula adds (or subtracts in negative mode) Hydrogens, not protons, so we need to subtract (or add in negative mode) the electrons
    return getFormula(type, charge).getMonoWeight() - charge * Constants::ELECTRON_MASS_U;
  }

  double NASequence::getAverageWeight(NASFragmentType type, Int charge) const
  {
    //getFormula adds (or subtracts in negative mode) Hydrogens, not protons, so we need to subtract (or add in negative mode) the electrons
    return getFormula(type, charge).getAverageWeight() - charge * Constants::ELECTRON_MASS_U;
  }

  size_t NASequence::size() const
  {
    return seq_.size();
  }

  NASequence NASequence::fromString(const char* s)
  {
    return fromString(std::string(s));
  }

  NASequence NASequence::fromString(const std::string& s)
  {
    NASequence nas;
    parseString_(s, nas);
    return nas;
  }

  string NASequence::toString() const
  {
    string s;
    if (five_prime_)
    {
      const std::string& code = five_prime_->getCode();
      if (code == "5'-p")
      {
        s = "p";
      }
      else if (code == "5'-p*")
      {
        s = "*";
      }
      else
      {
        s = "[" + code + "]";
      }
    }

    for (const auto& r : seq_)
    {
      const std::string& code = r->getCode();
      if (code.size() == 1)
      {
        s += code;
      }
      else
      {
        s += "[" + code + "]"; // add brackets around non-standard ribos
      }
    }

    if (three_prime_)
    {
      const std::string& code = three_prime_->getCode();
      if (code == "3'-p")
      {
        s += "p";
      }
      else if (code == "3'-c")
      {
        s += "c";
      }
      else
      {
        s += "[" + code + "]";
      }
    }
    return s;
  }

  void NASequence::clear()
  {
    seq_.clear();
    three_prime_ = nullptr;
    five_prime_ = nullptr;
  }

  void NASequence::parseString_(const std::string& s, NASequence& nas)
  {
    nas.clear();

    if (s.empty())
      return;

    static const RibonucleotideDB* rdb = RibonucleotideDB::getInstance();

    std::string::const_iterator str_it = s.begin();
    if (*str_it == 'p') // special case for 5' phosphate
    {
      nas.setFivePrimeMod(rdb->getRibonucleotide("5'-p"));
      ++str_it;
    }
    else if (*str_it == '*') // special case for 5' phosphorothioate
    {
      nas.setFivePrimeMod(rdb->getRibonucleotide("5'-p*"));
      ++str_it;
    }
    std::string::const_iterator stop = s.end();
    if ((s.size() > 1) && (s.back() == 'p')) // special case for 3' phosphate
    {
      nas.setThreePrimeMod(rdb->getRibonucleotide("3'-p"));
      --stop;
    }
    else if ((s.size() > 1) && (s.back() == 'c')) // special case for 3' cyclo-phosphate
    {
      nas.setThreePrimeMod(rdb->getRibonucleotide("3'-c"));
      --stop;
    }
    for (; str_it != stop; ++str_it)
    {
      // skip spaces
      if (*str_it == ' ')
        continue;

      // default case: add unmodified, standard ribonucleotide
      if (*str_it != '[')
      {
        try
        {
          ConstRibonucleotidePtr r = rdb->getRibonucleotide(string(1, *str_it));
          nas.seq_.push_back(r);
        }
        catch (Exception::ElementNotFound&)
        {
          std::string msg = "Cannot convert string to nucleic acid sequence: invalid character '" + StringUtils::toStr(*str_it) + "'";
          throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, s, msg);
        }
      }
      else // if (*str_it == '[') // non-standard ribonucleotide
      {
        // parse modified ribonucleotide and add it to the sequence:
        str_it = parseMod_(str_it, s, nas);
      }
    }
  }

  std::string::const_iterator NASequence::parseMod_(const std::string::const_iterator str_it, const std::string& str, NASequence& nas)
  {
    static const RibonucleotideDB* rdb = RibonucleotideDB::getInstance();
    OPENMS_PRECONDITION(*str_it == '[', "Modification must start with '['.");
    const std::string::const_iterator mod_start = std::next(str_it);
    const std::string::const_iterator mod_end = std::find(mod_start, str.end(), ']');
    string mod(mod_start, mod_end);
    if (mod_end == str.end())
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, str, "Cannot convert string to modified ribonucleotide: missing ']'");
    }
    ConstRibonucleotidePtr r = rdb->getRibonucleotide(mod);
    // @TODO: check if position is actually 5'/3' and there's no mod already
    if (r->getTermSpecificity() == Ribonucleotide::FIVE_PRIME)
    {
      nas.setFivePrimeMod(r);
    }
    else if (r->getTermSpecificity() == Ribonucleotide::THREE_PRIME)
    {
      nas.setThreePrimeMod(r);
    }
    else
    {
      nas.seq_.push_back(r);
    }
    return mod_end;
  }

  OPENMS_DLLAPI ostream& operator<<(ostream& os, const NASequence& seq)
  {
    return (os << seq.toString());
  }

} // namespace OpenMS
