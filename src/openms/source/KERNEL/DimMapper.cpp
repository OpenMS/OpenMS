// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/KERNEL/DimMapper.h>

#include <algorithm>
#include <charconv>
#include <cmath>

using namespace std;


namespace OpenMS
{
  namespace
  {
    /// Format a double with fixed precision and comma group separators (matching QLocale::c().toString(value, 'f', precision))
    std::string formatWithGroupSeparators(double value, int precision)
    {
      // Match QLocale::c().toString behavior for special floating-point values
      if (std::isnan(value))
        return "nan";
      if (std::isinf(value))
        return value < 0 ? "-inf" : "inf";

      char buf[512]; // large enough for any fixed-format double (DBL_MAX ~ 309 digits + precision)
      auto [ptr, ec] = std::to_chars(buf, buf + sizeof(buf), value, std::chars_format::fixed, precision);
      if (ec != std::errc{})
        return std::to_string(value); // fallback (should not happen with 512-byte buffer)
      std::string result(buf, ptr);

      // Insert comma group separators every 3 digits of the integer part (C locale convention),
      // walking from the decimal point (or the end) towards the optional leading '-'
      const size_t int_begin = (result[0] == '-') ? 1 : 0;
      const size_t int_end = std::min(result.find('.'), result.size());
      for (size_t pos = int_end; pos > int_begin + 3; pos -= 3)
      {
        result.insert(pos - 3, 1, ',');
      }
      return result;
    }
  }

  std::string DimBase::formattedValue(const ValueType value) const
  {
    return std::string(this->getDimNameShort()) + ": " + formatWithGroupSeparators(value, valuePrecision());
  }

  std::string DimBase::formattedValue(const ValueType value, const std::string& prefix) const
  {
    return prefix + formattedValue(value);
  }

  int DimBase::valuePrecision() const
  {
    // decide on precision depending on unit; add more units if you have some intuition
    switch (this->getUnit())
    {
      case DIM_UNIT::RT:
      case DIM_UNIT::INT:
        return 2;
      case DIM_UNIT::MZ:
        return 8;
      default:
        return 4;
    }
  }
} // namespace OpenMS
