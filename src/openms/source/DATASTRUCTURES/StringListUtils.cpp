// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg$
// $Authors: Marc Sturm $
// --------------------------------------------------------------------------

#include <OpenMS/DATASTRUCTURES/StringListUtils.h>

#include <algorithm>

namespace OpenMS
{
  namespace
  {
    /// Returns the first line in [start, end) for which @p match(line, text) holds.
    /// If @p trim is set, both @p text and each line are trimmed before matching.
    template <typename It, typename Match>
    It findMatch(It start, It end, std::string text, bool trim, Match match)
    {
      if (!trim)
      {
        return std::find_if(start, end, [&](const std::string& line) { return match(line, text); });
      }
      StringUtils::trim(text);
      return std::find_if(start, end, [&](const std::string& line) { return match(StringUtils::trimmed(line), text); });
    }

    bool hasPrefix(const std::string& line, const std::string& text) { return StringUtils::hasPrefix(line, text); }
    bool hasSuffix(const std::string& line, const std::string& text) { return StringUtils::hasSuffix(line, text); }
  } // namespace

  void StringListUtils::toUpper(StringList& sl)
  {
    for (auto& s : sl) StringUtils::toUpper(s);
  }

  void StringListUtils::toLower(StringList& sl)
  {
    for (auto& s : sl) StringUtils::toLower(s);
  }

  StringListUtils::Iterator StringListUtils::searchPrefix(const Iterator& start, const Iterator& end, const std::string& text, bool trim)
  {
    return findMatch(start, end, text, trim, hasPrefix);
  }

  StringListUtils::ConstIterator StringListUtils::searchPrefix(const ConstIterator& start, const ConstIterator& end, const std::string& text, bool trim)
  {
    return findMatch(start, end, text, trim, hasPrefix);
  }

  StringListUtils::ConstIterator StringListUtils::searchPrefix(const StringList& container, const std::string& text, bool trim)
  {
    return searchPrefix(container.begin(), container.end(), text, trim);
  }

  StringListUtils::Iterator StringListUtils::searchPrefix(StringList& container, const std::string& text, bool trim)
  {
    return searchPrefix(container.begin(), container.end(), text, trim);
  }

  StringListUtils::Iterator StringListUtils::searchSuffix(const Iterator& start, const Iterator& end, const std::string& text, bool trim)
  {
    return findMatch(start, end, text, trim, hasSuffix);
  }

  StringListUtils::ConstIterator StringListUtils::searchSuffix(const ConstIterator& start, const ConstIterator& end, const std::string& text, bool trim)
  {
    return findMatch(start, end, text, trim, hasSuffix);
  }

  StringListUtils::ConstIterator StringListUtils::searchSuffix(const StringList& container, const std::string& text, bool trim)
  {
    return searchSuffix(container.begin(), container.end(), text, trim);
  }

  StringListUtils::Iterator StringListUtils::searchSuffix(StringList& container, const std::string& text, bool trim)
  {
    return searchSuffix(container.begin(), container.end(), text, trim);
  }

} // namespace OpenMS
