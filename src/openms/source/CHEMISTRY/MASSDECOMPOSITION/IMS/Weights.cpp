// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Anton Pervukhin <Anton.Pervukhin@CeBiTec.Uni-Bielefeld.DE> $
// --------------------------------------------------------------------------
//

#include <OpenMS/CONCEPT/Exception.h>

#include <OpenMS/MATH/MathFunctions.h>
#include <OpenMS/CHEMISTRY/MASSDECOMPOSITION/IMS/Weights.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>

#include <cmath>
#include <numeric>
#include <ostream>
#include <utility>

namespace OpenMS::ims
{
  namespace
  {
    // relative error introduced by representing @p mass as @p weight * @p precision
    Weights::alphabet_mass_type relativeRoundingError(Weights::alphabet_mass_type precision, Weights::weight_type weight,
                                                      Weights::alphabet_mass_type mass)
    {
      return (precision * static_cast<Weights::alphabet_mass_type>(weight) - mass) / mass;
    }
  }

  Weights & Weights::operator=(const Weights & other) = default;

  void Weights::setPrecision(Weights::alphabet_mass_type precision)
  {
    precision_ = precision;
    weights_.clear();
    // convert alphabet masses (double) to integer masses (weights) with the given precision
    for (alphabet_masses_type::size_type i = 0; i < alphabet_masses_.size(); ++i)
    {
      weights_.push_back(static_cast<weight_type>(floor((alphabet_masses_[i] / precision) + 0.5)));
    }
  }

  void Weights::throwIndexOverflow_(size_type i) const
  {
    throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, static_cast<SignedSize>(i), weights_.size());
  }

  void Weights::swap(size_type index1, size_type index2)
  {
    checkIndex_(index1);
    checkIndex_(index2);
    std::swap(weights_[index1], weights_[index2]);
    std::swap(alphabet_masses_[index1], alphabet_masses_[index2]);
  }

  Weights::alphabet_mass_type Weights::getParentMass(const std::vector<unsigned int> & decomposition) const
  {
    // checker whether the passed decomposition is applicable
    if (alphabet_masses_.size() != decomposition.size())
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,"The passed decomposition has the wrong size. Expected " + StringUtils::toStr(alphabet_masses_.size()) + std::string(" but got ") + StringUtils::toStr(decomposition.size()) + std::string("."));
    }

    // sequential left-to-right accumulation (same summation order as a plain loop)
    return std::inner_product(alphabet_masses_.begin(), alphabet_masses_.end(), decomposition.begin(), alphabet_mass_type(0));
  }

  bool Weights::divideByGCD()
  {
    if (weights_.size() < 2)
    {
      return false;
    }
    weight_type d = Math::gcd(weights_[0], weights_[1]);
    for (weights_type::size_type i = 2; i < weights_.size() && d != 1; ++i)
    {
      d = Math::gcd(d, weights_[i]);
    }
    // gcd 1: nothing to divide (also for exactly two weights); gcd 0: all weights are 0
    if (d <= 1)
    {
      return false;
    }
    precision_ *= d;

    // rescales the integer weights. Don't use setPrecision() here since
    // the result could be different due to rounding errors.
    for (weights_type::size_type i = 0; i < weights_.size(); ++i)
    {
      weights_[i] /= d;
    }
    return true;
  }

  Weights::alphabet_mass_type Weights::getMinRoundingError() const
  {
    alphabet_mass_type min_error = 0;
    for (size_type i = 0; i < weights_.size(); ++i)
    {
      // min_error <= 0, so this only accepts negative errors (and never NaN)
      const alphabet_mass_type error = relativeRoundingError(precision_, weights_[i], alphabet_masses_[i]);
      if (error < min_error)
      {
        min_error = error;
      }
    }
    return min_error;
  }

  Weights::alphabet_mass_type Weights::getMaxRoundingError() const
  {
    alphabet_mass_type max_error = 0;
    for (size_type i = 0; i < weights_.size(); ++i)
    {
      // max_error >= 0, so this only accepts positive errors (and never NaN)
      const alphabet_mass_type error = relativeRoundingError(precision_, weights_[i], alphabet_masses_[i]);
      if (error > max_error)
      {
        max_error = error;
      }
    }
    return max_error;
  }

  std::ostream & operator<<(std::ostream & os, const Weights & weights)
  {
    for (Weights::size_type i = 0; i < weights.size(); ++i)
    {
      os << weights.getWeight(i) << std::endl;
    }
    return os;
  }

} // namespace OpenMS // namespace ims
