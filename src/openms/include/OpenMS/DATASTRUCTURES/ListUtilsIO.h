// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Stephan Aiche $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/DATASTRUCTURES/StringUtils.h>

#include <iterator>
#include <ostream>
#include <vector>

// This header collects io relevant parts of ListUtils. Separating the from the
// rest avoids inclusion of ostream headers in a lot of classes.

namespace OpenMS
{
  namespace detail
  {
    /// Writes @p v as "[a, b, c]" to @p os, converting each element with @p to_str
    template <typename T, typename ToStr>
    inline std::ostream& writeVector(std::ostream& os, const std::vector<T>& v, ToStr to_str)
    {
      os << "[";
      const char* sep = "";
      for (const T& elem : v)
      { // convert to std::string manually, since this is much faster than ostream's built-in conversion
        os << sep << to_str(elem);
        sep = ", ";
      }
      return os << "]";
    }
  }

  /**
    @brief Output stream operator for std::vectors.

    @param[in,out] os The target stream.
    @param[in] v The vector to write to stream.
  */
  template <typename T>
  inline std::ostream& operator<<(std::ostream& os, const std::vector<T>& v)
  {
    return detail::writeVector(os, v, [](const T& elem) { return StringUtils::toStr(elem); });
  }

  template<typename T>
  struct VecLowPrecision
  {
    const std::vector<T>& value;
    VecLowPrecision(const std::vector<T>& v) : value(v) {}
  };
  /// modified version of the stream operator (works for vectors of float, double, long double) which prints only
  /// three fractional digits; usage 'os << VecLowPrecision(my_vec);'
  template <typename T>
  inline std::ostream& operator<<(std::ostream& os, const VecLowPrecision<T>& val)
  {
    return detail::writeVector(os, val.value, [](const T& elem) { return StringUtils::toStr(elem, false); });
  }

  /// Operator for appending entries with less code
  template <typename TString>
  inline std::vector<std::string>& operator<<(std::vector<std::string>& sl, const TString& string)
  {
    sl.emplace_back(string);
    return sl;
  }

}

