// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>

/// Checks and fixtures that several OpenDIA test executables share.
namespace OpenMS::OpenDIA::Test
{
  /// Stop the test with @p message unless @p condition holds.
  inline void require(bool condition, std::string_view message)
  {
    if (!condition) throw std::runtime_error(std::string(message));
  }

  /// Number of failed check() calls; main() returns a failure if it is not 0.
  inline int failures = 0;

  /// Count and report a failure unless @p condition holds, and go on with the test.
  inline void check(bool condition, std::string_view message)
  {
    if (condition) return;
    ++failures;
    std::cerr << "FAIL: " << message << '\n';
  }

  /// Equal, or both NaN.
  inline bool same(double a, double b)
  {
    return a == b || (std::isnan(a) && std::isnan(b));
  }

  /// Standard normal deviate (Box-Muller), the same on every platform for a given seed.
  inline double normal(std::mt19937& rng)
  {
    const double u = (rng() + 0.5) / 4294967296.0, v = (rng() + 0.5) / 4294967296.0;
    return std::sqrt(-2.0 * std::log(u)) * std::cos(6.283185307179586 * v);
  }
}
