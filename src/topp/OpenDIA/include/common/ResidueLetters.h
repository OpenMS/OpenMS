// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <string>

namespace OpenMS::OpenDIA
{
  /**
    @brief Residue letters of a modified sequence in OpenMS notation (modifications and terminal marks removed).

    This does not parse the sequence, so it also works if a modification is unknown.
  */
  inline std::string residueLetters(const std::string& sequence)
  {
    std::string out;
    int depth = 0;
    for (char c : sequence)
    {
      if (c == '(' || c == '[') ++depth;
      else if (c == ')' || c == ']') --depth;
      else if (depth == 0 && c >= 'A' && c <= 'Z') out.push_back(c);
    }
    return out;
  }
}
