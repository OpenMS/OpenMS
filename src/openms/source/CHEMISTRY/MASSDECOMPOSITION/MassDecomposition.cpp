// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Andreas Bertsch $
// --------------------------------------------------------------------------

#include <OpenMS/CHEMISTRY/MASSDECOMPOSITION/MassDecomposition.h>

#include <OpenMS/DATASTRUCTURES/StringUtils.h>

#include <algorithm>
#include <iostream>

using namespace std;

namespace OpenMS
{
  MassDecomposition::MassDecomposition() = default;

  MassDecomposition::MassDecomposition(const std::string& deco)
  {
    std::string tmp = deco;

    // some more info per line
    Size pos = tmp.find('(');
    if (pos != std::string::npos)
    {
      tmp.erase(pos);
      StringUtils::trim(tmp);
    }

    vector<std::string> split;
    StringUtils::split(tmp, ' ', split);
    for (const std::string& token : split)
    {
      char aa = token[0];
      std::string s = token;
      s.erase(0, 1);
      Size n = (Size)StringUtils::toInt32(s);
      number_of_max_aa_ = std::max(number_of_max_aa_, n);
      decomp_[aa] = n;
    }
  }

  MassDecomposition::MassDecomposition(const MassDecomposition& rhs) = default;

  MassDecomposition& MassDecomposition::operator=(const MassDecomposition& rhs) = default;

  MassDecomposition& MassDecomposition::operator+=(const MassDecomposition& d)
  {
    for (const auto& [aa, n] : d.decomp_)
    {
      Size& count = decomp_[aa];
      count += n;
      number_of_max_aa_ = std::max(number_of_max_aa_, count);
    }
    return *this;
  }

  bool MassDecomposition::operator<(const MassDecomposition& rhs) const
  {
    return decomp_ < rhs.decomp_;
  }

  bool MassDecomposition::operator==(const std::string& deco) const
  {
    MassDecomposition md(deco);

    return decomp_ == md.decomp_ && number_of_max_aa_ == md.number_of_max_aa_;
  }

  std::string MassDecomposition::toString() const
  {
    std::string s;
    for (const auto& [aa, n] : decomp_)
    {
      s += aa;
      s += StringUtils::toStr(n);
      s += ' ';
    }
    return StringUtils::trim(s);
  }

  std::string MassDecomposition::toExpandedString() const
  {
    std::string s;
    for (const auto& [aa, n] : decomp_)
    {
      s.append(n, aa);
    }
    return s;
  }

  bool MassDecomposition::containsTag(const std::string& tag) const
  {
    map<char, Size> tag_counts;
    for (char aa : tag)
    {
      map<char, Size>::const_iterator it = decomp_.find(aa);
      if (it == decomp_.end() || ++tag_counts[aa] > it->second)
      {
        return false;
      }
    }
    return true;
  }

  bool MassDecomposition::compatible(const MassDecomposition& deco) const
  {
    for (const auto& [aa, n] : deco.decomp_)
    {
      map<char, Size>::const_iterator it = decomp_.find(aa);
      if (it == decomp_.end() || it->second < n)
      {
        cerr << aa << " " << n << endl;
        return false;
      }
    }
    return true;
  }

  MassDecomposition MassDecomposition::operator+(const MassDecomposition& rhs) const
  {
    MassDecomposition d(*this);
    for (const auto& [aa, n] : rhs.decomp_)
    {
      auto [it, inserted] = d.decomp_.insert({aa, n});
      if (inserted)
      {
        // NOTE: compares against this->number_of_max_aa_ (not d's running maximum), unlike operator+=.
        // Kept as is to preserve existing behaviour.
        if (n > number_of_max_aa_)
        {
          d.number_of_max_aa_ = n;
        }
      }
      else
      {
        it->second += n;
        d.number_of_max_aa_ = std::max(d.number_of_max_aa_, it->second);
      }
    }
    return d;
  }

  Size MassDecomposition::getNumberOfMaxAA() const
  {
    return number_of_max_aa_;
  }

} // namespace OpenMS
