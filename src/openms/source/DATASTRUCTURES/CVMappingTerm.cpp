// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Andreas Bertsch $
// --------------------------------------------------------------------------

#include <OpenMS/DATASTRUCTURES/CVMappingTerm.h>

using namespace std;

namespace OpenMS
{
  // CV term implementation
  CVMappingTerm::CVMappingTerm() = default;

  CVMappingTerm::CVMappingTerm(const CVMappingTerm& rhs) = default;

  CVMappingTerm::~CVMappingTerm() = default;

  CVMappingTerm& CVMappingTerm::operator=(const CVMappingTerm& rhs) = default;

  bool CVMappingTerm::operator==(const CVMappingTerm& rhs) const = default;

  bool CVMappingTerm::operator!=(const CVMappingTerm& rhs) const
  {
    return !(*this == rhs);
  }

  void CVMappingTerm::setAccession(const std::string& accession)
  {
    accession_ = accession;
  }

  const std::string& CVMappingTerm::getAccession() const
  {
    return accession_;
  }

  void CVMappingTerm::setUseTermName(bool use_term_name)
  {
    use_term_name_ = use_term_name;
  }

  bool CVMappingTerm::getUseTermName() const
  {
    return use_term_name_;
  }

  void CVMappingTerm::setUseTerm(bool use_term)
  {
    use_term_ = use_term;
  }

  bool CVMappingTerm::getUseTerm() const
  {
    return use_term_;
  }

  void CVMappingTerm::setTermName(const std::string& term_name)
  {
    term_name_ = term_name;
  }

  const std::string& CVMappingTerm::getTermName() const
  {
    return term_name_;
  }

  void CVMappingTerm::setIsRepeatable(bool is_repeatable)
  {
    is_repeatable_ = is_repeatable;
  }

  bool CVMappingTerm::getIsRepeatable() const
  {
    return is_repeatable_;
  }

  void CVMappingTerm::setAllowChildren(bool allow_children)
  {
    allow_children_ = allow_children;
  }

  bool CVMappingTerm::getAllowChildren() const
  {
    return allow_children_;
  }

  void CVMappingTerm::setCVIdentifierRef(const std::string& cv_identifier_ref)
  {
    cv_identifier_ref_ = cv_identifier_ref;
  }

  const std::string& CVMappingTerm::getCVIdentifierRef() const
  {
    return cv_identifier_ref_;
  }

} // namespace OpenMS
