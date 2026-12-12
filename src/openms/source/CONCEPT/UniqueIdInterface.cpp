// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/UniqueIdInterface.h>

#include <OpenMS/CONCEPT/UniqueIdGenerator.h>

#include <string_view>


namespace OpenMS
{
  Size UniqueIdInterface::setUniqueId()
  {
    unique_id_ = UniqueIdGenerator::getUniqueId();
    return 1;
  }

  Size UniqueIdInterface::ensureUniqueId()
  {
    return hasValidUniqueId() ? 0 : setUniqueId();
  }

  void UniqueIdInterface::setUniqueId(const std::string & rhs)
  {
    // only the part after the last underscore (if any) is parsed
    std::string_view digits(rhs);
    if (const auto last_underscore = digits.rfind('_'); last_underscore != std::string_view::npos)
    {
      digits.remove_prefix(last_underscore + 1);
    }

    UInt64 id = INVALID;
    for (const char c : digits)
    {
      if (c < '0' || c > '9')
      {
        unique_id_ = INVALID;
        return;
      }
      id = 10 * id + (c - '0');
    }
    unique_id_ = id;
  }

}
