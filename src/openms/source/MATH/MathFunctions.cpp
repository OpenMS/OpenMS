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

#include <array>
#include <cstdint>
#include <limits>
#include <random>

namespace OpenMS::Math
{
namespace
{
  // Boost's uniform_int with a 64-bit engine (engine range [0, 2^64-1]) maps a draw x to x / bucket_size and
  // rejects results above the requested range (boost/random/uniform_int_distribution.hpp, case brange > range).
  // This is that bucket size; it depends only on the range.
  constexpr std::uint64_t bucketSize(std::uint64_t range)
  {
    constexpr std::uint64_t brange = std::numeric_limits<std::uint64_t>::max();
    std::uint64_t bucket_size = brange / (range + 1);
    if (brange % (range + 1) == range) ++bucket_size;
    return bucket_size;
  }

  // x / bucket_size, exactly: shuffling calls this once per element, and a 64-bit division is its main cost
  inline std::uint64_t bucketOf(std::uint64_t x, std::uint64_t range, std::uint64_t bucket_size)
  {
#if defined(__SIZEOF_INT128__)
    // bucket_size is within range+1 of 2^64 / (range+1), so x * (range+1) / 2^64 is the quotient or off by one
    using u128 = unsigned __int128;
    std::uint64_t q = static_cast<std::uint64_t>((static_cast<u128>(x) * (range + 1)) >> 64);
    if (static_cast<u128>(q) * bucket_size > x) --q;
    else if (static_cast<u128>(q + 1) * bucket_size <= x) ++q;
    return q;
#else
    (void)range;
    return x / bucket_size;
#endif
  }

  // A uniform index in [0, upper], exactly as boost::uniform_int<std::ptrdiff_t>(0, upper) draws it
  // from rng (same draws, same rejections, same result) for small ranges, and by Boost itself otherwise.
  inline std::ptrdiff_t drawIndex(std::mt19937_64& rng, std::ptrdiff_t upper)
  {
    static_assert(std::mt19937_64::min() == 0 && std::mt19937_64::max() == std::numeric_limits<std::uint64_t>::max());
    constexpr std::ptrdiff_t table_size = 1024;
    if (upper <= 0 || upper >= table_size)
    {
      boost::uniform_int<std::ptrdiff_t> distribution(0, upper);
      return distribution(rng);
    }
    static const auto bucket_sizes = []
    {
      std::array<std::uint64_t, table_size> sizes{};
      for (std::ptrdiff_t r = 1; r < table_size; ++r) sizes[r] = bucketSize(r);
      return sizes;
    }();
    const auto range = static_cast<std::uint64_t>(upper);
    for (;;)
    {
      const std::uint64_t result = bucketOf(rng(), range, bucket_sizes[upper]);
      if (result <= range) return static_cast<std::ptrdiff_t>(result);
    }
  }
}

std::ptrdiff_t RandomShuffler::randomIndex_(std::ptrdiff_t upper)
{
  // Boost's distribution, not the standard library's: how a draw is reduced to the index
  // range is implementation-defined for std::uniform_int_distribution, so only this one
  // gives the same sequence on every platform.
  return drawIndex(rng_, upper);
}

void RandomShuffler::portable_random_shuffle(std::string::iterator first, std::string::iterator last)
{
  // the same algorithm as the template
  for (auto i = last - first; i > 1; --i)
  {
    std::iter_swap(first + i - 1, first + drawIndex(rng_, i - 1));
  }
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
