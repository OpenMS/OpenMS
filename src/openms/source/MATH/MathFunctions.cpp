// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Marc Sturm, Timo Sachsenberg $
// --------------------------------------------------------------------------

#include <OpenMS/MATH/MathFunctions.h>
#include <boost/random/uniform_int.hpp>
#include <boost/math/special_functions/gamma.hpp>
#include <boost/math/distributions/binomial.hpp>
#include <boost/math/distributions/complement.hpp>

namespace OpenMS::Math
{
std::ptrdiff_t RandomShuffler::randomIndex_(std::ptrdiff_t upper)
{
  // Boost's distribution, not the standard library's: how a draw is reduced to the index
  // range is implementation-defined for std::uniform_int_distribution, so only this one
  // gives the same sequence on every platform. It works with the standard engine.
  boost::uniform_int<std::ptrdiff_t> distribution(0, upper);
  return distribution(rng_);
}

double log_binomial_coef(unsigned n, unsigned k)
{
  // Handle edge cases for improved numerical stability
  if (k > n) { throw std::invalid_argument("k cannot be greater than n in binomial coefficient"); }

  if (k == 0 || k == n)
  {
    return 0.0; // log(1) = 0
  }

  // Symmetry C(n,k) = C(n,n-k): the same three lgamma calls either way, but keep the swap,
  // since it fixes the order of the subtractions and thus the last bit of the result
  if (k > n / 2) { k = n - k; }

  return boost::math::lgamma(n + 1.0) - boost::math::lgamma(k + 1.0) - boost::math::lgamma(n - k + 1.0);
}

double binomial_cdf_complement(unsigned N, unsigned n, double p)
{
  // Positive test on purpose: every comparison against a NaN p is false, so the
  // negated form would wave it through to Boost's domain_error policy.
  if (! (p >= 0.0 && p <= 1.0)) { throw std::invalid_argument("Probability p must be between 0 and 1"); }
  if (n > N) { throw std::invalid_argument("n cannot be greater than N"); }

  if (n == 0) return 1.0; // P(X ≥ 0) = 1
  if (p == 0.0) return 0.0; // n > 0 here
  if (p == 1.0) return 1.0; // all mass at N

  const boost::math::binomial_distribution<double> dist(N, p);
  return boost::math::cdf(boost::math::complement(dist, n - 1));
}
} // namespace OpenMS::Math
