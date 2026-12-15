// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Hannes Roest $
// $Authors: Hannes Roest $
// --------------------------------------------------------------------------

#include <OpenMS/METADATA/CVTermListInterface.h>

#include <OpenMS/METADATA/CVTermList.h>
#include <OpenMS/CONCEPT/Helpers.h>

namespace OpenMS
{

  static const std::map<std::string, std::vector<CVTerm> > empty_cvterm_map;

  // all special members are defined here (not in the header) since CVTermList
  // is only forward-declared there (required for std::unique_ptr on MSVC)
  CVTermListInterface::CVTermListInterface() = default;

  CVTermListInterface::CVTermListInterface(const CVTermListInterface & rhs) :
    MetaInfoInterface(rhs),
    cvt_ptr_(rhs.cvt_ptr_ ? std::make_unique<CVTermList>(*rhs.cvt_ptr_) : nullptr)
  {
  }

  CVTermListInterface::CVTermListInterface(CVTermListInterface&&) noexcept = default;

  CVTermListInterface::~CVTermListInterface() = default;

  CVTermListInterface & CVTermListInterface::operator=(const CVTermListInterface & rhs)
  {
    if (this != &rhs)
    {
      MetaInfoInterface::operator=(rhs);

      if (!rhs.cvt_ptr_)
      {
        cvt_ptr_.reset();
      }
      else if (cvt_ptr_)
      {
        *cvt_ptr_ = *rhs.cvt_ptr_; // reuse existing allocation
      }
      else
      {
        cvt_ptr_ = std::make_unique<CVTermList>(*rhs.cvt_ptr_);
      }
    }
    return *this;
  }

  CVTermListInterface& CVTermListInterface::operator=(CVTermListInterface&&) noexcept = default;

  bool CVTermListInterface::operator==(const CVTermListInterface& rhs) const
  {
    // a null list and an allocated but empty list compare unequal
    return MetaInfoInterface::operator==(rhs) &&
           Helpers::cmpPtrSafe(cvt_ptr_, rhs.cvt_ptr_);
  }

  bool CVTermListInterface::operator!=(const CVTermListInterface& rhs) const
  {
    return !(*this == rhs);
  }

  CVTermList& CVTermListInterface::list_()
  {
    if (!cvt_ptr_)
    {
      cvt_ptr_ = std::make_unique<CVTermList>();
    }
    return *cvt_ptr_;
  }

  void CVTermListInterface::replaceCVTerms(std::map<std::string, std::vector<CVTerm> > & cv_terms)
  {
    list_().replaceCVTerms(cv_terms);
  }

  bool CVTermListInterface::empty() const
  {
    // check the pointer directly: going through getCVTerms() is measurably slower
    return cvt_ptr_ == nullptr || cvt_ptr_->empty();
  }

  void CVTermListInterface::setCVTerms(const std::vector<CVTerm>& terms)
  {
    list_().setCVTerms(terms);
  }

  void CVTermListInterface::replaceCVTerm(const CVTerm& cv_term)
  {
    list_().replaceCVTerm(cv_term);
  }

  void CVTermListInterface::replaceCVTerms(const std::vector<CVTerm>& cv_terms, const std::string& accession)
  {
    list_().replaceCVTerms(cv_terms, accession);
  }

  void CVTermListInterface::replaceCVTerms(const std::map<std::string, std::vector<CVTerm> >& cv_term_map)
  {
    list_().replaceCVTerms(cv_term_map);
  }

  void CVTermListInterface::consumeCVTerms(const std::map<std::string, std::vector<CVTerm> >& cv_term_map)
  {
    list_().consumeCVTerms(cv_term_map);
  }

  const std::map<std::string, std::vector<CVTerm> >& CVTermListInterface::getCVTerms() const
  {
    return cvt_ptr_ ? cvt_ptr_->getCVTerms() : empty_cvterm_map;
  }

  /// adds a CV term
  void CVTermListInterface::addCVTerm(const CVTerm& term)
  {
    list_().addCVTerm(term);
  }

  /// checks whether at least one CV term with the given accession is stored
  bool CVTermListInterface::hasCVTerm(const std::string& accession) const
  {
    return cvt_ptr_ && cvt_ptr_->hasCVTerm(accession);
  }

}
