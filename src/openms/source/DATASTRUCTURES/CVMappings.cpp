// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Andreas Bertsch $
// --------------------------------------------------------------------------

#include <OpenMS/DATASTRUCTURES/CVMappings.h>
#include <OpenMS/DATASTRUCTURES/CVMappingRule.h>
#include <OpenMS/DATASTRUCTURES/CVReference.h>

#include <iostream>

using namespace std;

namespace OpenMS
{
  CVMappings::CVMappings() = default;

  CVMappings::CVMappings(const CVMappings& rhs) = default;

  CVMappings::~CVMappings() = default;

  CVMappings& CVMappings::operator=(const CVMappings& rhs) = default;

  bool CVMappings::operator==(const CVMappings& rhs) const = default;

  bool CVMappings::operator!=(const CVMappings& rhs) const
  {
    return !(*this == rhs);
  }

  void CVMappings::setMappingRules(const vector<CVMappingRule>& cv_mapping_rules)
  {
    mapping_rules_ = cv_mapping_rules;
  }

  const vector<CVMappingRule>& CVMappings::getMappingRules() const
  {
    return mapping_rules_;
  }

  void CVMappings::addMappingRule(const CVMappingRule& cv_mapping_rule)
  {
    mapping_rules_.push_back(cv_mapping_rule);
  }

  void CVMappings::setCVReferences(const vector<CVReference>& cv_references)
  {
    for (const CVReference& ref : cv_references)
    {
      cv_references_.insert_or_assign(ref.getIdentifier(), ref);
      cv_references_vector_.push_back(ref);
    }
  }

  const vector<CVReference>& CVMappings::getCVReferences() const
  {
    return cv_references_vector_;
  }

  void CVMappings::addCVReference(const CVReference& cv_reference)
  {
    if (!cv_references_.emplace(cv_reference.getIdentifier(), cv_reference).second)
    {
      cerr << "CVMappings: Warning: CV reference with identifier '" << cv_reference.getIdentifier() << "' already existing, ignoring it!" << endl;
      return;
    }
    cv_references_vector_.push_back(cv_reference);
  }

  bool CVMappings::hasCVReference(const std::string& identifier)
  {
    return cv_references_.contains(identifier);
  }

} // namespace OpenMS
