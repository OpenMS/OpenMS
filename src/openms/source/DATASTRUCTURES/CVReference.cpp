// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Andreas Bertsch $
// --------------------------------------------------------------------------

#include <OpenMS/DATASTRUCTURES/CVReference.h>

namespace OpenMS
{
  // CV reference implementation
  CVReference::CVReference() = default;

  CVReference::~CVReference() = default;

  CVReference::CVReference(const CVReference& rhs) = default;

  CVReference& CVReference::operator=(const CVReference& rhs) = default;

  bool CVReference::operator==(const CVReference& rhs) const = default;

  bool CVReference::operator!=(const CVReference& rhs) const
  {
    return !(*this == rhs);
  }

  void CVReference::setName(const std::string& name)
  {
    name_ = name;
  }

  const std::string& CVReference::getName() const
  {
    return name_;
  }

  void CVReference::setIdentifier(const std::string& identifier)
  {
    identifier_ = identifier;
  }

  const std::string& CVReference::getIdentifier() const
  {
    return identifier_;
  }

} // namespace OpenMS
