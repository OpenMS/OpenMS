// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Mathias Walzer $
// $Authors: Andreas Bertsch, Mathias Walzer $
// --------------------------------------------------------------------------

#include <OpenMS/METADATA/CVTermList.h>


using namespace std;

namespace OpenMS
{

  CVTermList::~CVTermList() = default;

  CVTermList::CVTermList(CVTermList&&) noexcept = default;

  void CVTermList::addCVTerm(const CVTerm& cv_term)
  {
    // TODO exception if empty
    cv_terms_[cv_term.getAccession()].push_back(cv_term);
  }

  void CVTermList::setCVTerms(const vector<CVTerm>& cv_terms)
  {
    for (const CVTerm& tr : cv_terms)
    {
      addCVTerm(tr);
    }
  }

  void CVTermList::replaceCVTerm(const CVTerm& cv_term)
  {
    // copy first: cv_term may refer to an element of the vector being replaced
    std::vector<CVTerm> tmp(1, cv_term);
    cv_terms_[cv_term.getAccession()] = std::move(tmp);
  }

  void CVTermList::replaceCVTerms(const vector<CVTerm>& cv_terms, const std::string& accession)
  {
    cv_terms_[accession] = cv_terms;
  }

  void CVTermList::replaceCVTerms(const std::map<std::string, vector<CVTerm> >& cv_term_map)
  {
    cv_terms_ = cv_term_map;
  }

  void CVTermList::consumeCVTerms(const std::map<std::string, vector<CVTerm> >& cv_term_map)
  {
    if (&cv_term_map == &cv_terms_)
    {
      // consuming our own map: vector::insert must not get iterators into the target vector
      const std::map<std::string, vector<CVTerm> > copy = cv_term_map;
      consumeCVTerms(copy);
      return;
    }
    for (const auto& [accession, terms] : cv_term_map)
    {
      std::vector<CVTerm>& target = cv_terms_[accession];
      target.insert(target.end(), terms.begin(), terms.end());
    }
  }

  const std::map<std::string, vector<CVTerm> >& CVTermList::getCVTerms() const
  {
    return cv_terms_;
  }

  bool CVTermList::hasCVTerm(const std::string& accession) const
  {
    return cv_terms_.contains(accession);
  }

  bool CVTermList::operator==(const CVTermList& cv_term_list) const
  {
    return MetaInfoInterface::operator==(cv_term_list) && cv_terms_ == cv_term_list.cv_terms_;
  }

  bool CVTermList::operator!=(const CVTermList& cv_term_list) const
  {
    return !(*this == cv_term_list);
  }

  bool CVTermList::empty() const
  {
    return cv_terms_.empty();
  }

} // namespace OpenMS
