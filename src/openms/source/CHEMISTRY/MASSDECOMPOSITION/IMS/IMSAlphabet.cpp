// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Anton Pervukhin <Anton.Pervukhin@CeBiTec.Uni-Bielefeld.DE> $
// --------------------------------------------------------------------------
//

#include <algorithm>

#include <OpenMS/CHEMISTRY/MASSDECOMPOSITION/IMS/IMSAlphabet.h>
#include <OpenMS/CHEMISTRY/MASSDECOMPOSITION/IMS/IMSAlphabetTextParser.h>

namespace OpenMS::ims
{
    namespace
    {
      // first element named @p name (const or mutable iterator, depending on @p elements).
      // Plain loop on purpose: std::find_if (libstdc++'s unrolled version) measured
      // ~30% slower for these short string compares (getElement/setElement, PR #11142).
      template <typename Container>
      auto findByName(Container & elements, const IMSAlphabet::name_type & name)
      {
        auto it = elements.begin();
        while (it != elements.end() && it->getName() != name)
        {
          ++it;
        }
        return it;
      }
    }

    const IMSAlphabet::name_type & IMSAlphabet::getName(size_type index) const
    {
      return getElement(index).getName();
    }

    IMSAlphabet::mass_type IMSAlphabet::getMass(size_type index) const
    {
      return getElement(index).getMass();
    }

    IMSAlphabet::mass_type IMSAlphabet::getMass(const name_type & name) const
    {
      return getElement(name).getMass();
    }

    bool IMSAlphabet::hasName(const name_type & name) const
    {
      return findByName(elements_, name) != elements_.end();
    }

    const IMSAlphabet::element_type & IMSAlphabet::getElement(const name_type & name) const
    {
      auto it = findByName(elements_, name);
      if (it != elements_.end())
      {
        return *it;
      }
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, name + " was not found in IMSAlphabet!",std::string(name));
    }

    void IMSAlphabet::setElement(const name_type & name, mass_type mass, bool forced)
    {
      auto it = findByName(elements_, name);
      if (it != elements_.end())
      {
        *it = element_type(name, mass);
      }
      else if (forced)
      {
        push_back(name, mass);
      }
    }

    bool IMSAlphabet::erase(const name_type & name)
    {
      auto it = findByName(elements_, name);
      if (it == elements_.end())
      {
        return false;
      }
      elements_.erase(it);
      return true;
    }

    IMSAlphabet::masses_type IMSAlphabet::getMasses(size_type index) const
    {
      masses_type masses;
      masses.reserve(elements_.size());
      for (const IMSElement& cit : elements_)
      {
        masses.push_back(cit.getMass(index));
      }
      return masses;
    }

    IMSAlphabet::masses_type IMSAlphabet::getAverageMasses() const
    {
      masses_type masses;
      masses.reserve(elements_.size());
      for (const IMSElement& cit : elements_)
      {
        masses.push_back(cit.getAverageMass());
      }
      return masses;
    }

    void IMSAlphabet::sortByNames()
    {
      std::sort(elements_.begin(), elements_.end(),
                [](const element_type& a, const element_type& b)
                { return a.getName() < b.getName(); });
    }

    void IMSAlphabet::sortByValues()
    {
      std::sort(elements_.begin(), elements_.end(),
                [](const element_type& a, const element_type& b)
                { return a.getMass() < b.getMass(); });
    }

    void IMSAlphabet::load(const std::string & fname)
    {
      IMSAlphabetTextParser parser;
      this->load(fname, parser);
    }

    void IMSAlphabet::load(const std::string & fname, IMSAlphabetParser<> & parser)
    {
      parser.load(fname);
      this->clear();
      for (const auto & pos : parser.getElements())
      {
        this->push_back(pos.first, pos.second);
      }
      this->sortByValues();
    }

    std::ostream & operator<<(std::ostream & os, const IMSAlphabet & alphabet)
    {
      for (IMSAlphabet::size_type i = 0; i < alphabet.size(); ++i)
      {
        os << alphabet.getElement(i) << '\n';
      }
      return os;
    }

} // namespace OpenMS // namespace ims
