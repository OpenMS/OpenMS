// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Anton Pervukhin <Anton.Pervukhin@CeBiTec.Uni-Bielefeld.DE> $
// --------------------------------------------------------------------------
//

#include <OpenMS/CHEMISTRY/MASSDECOMPOSITION/IMS/RealMassDecomposer.h>

#include <algorithm>
#include <cmath>
#include <memory>

namespace OpenMS::ims
{
  namespace
  {
    using integer_value_type = RealMassDecomposer::integer_value_type;

    // first integer mass of the window that brackets [mass - error, mass + error]
    integer_value_type startIntegerMass(double mass, double error, double min_rounding_error, double precision)
    {
      return static_cast<integer_value_type>(std::ceil((1 + min_rounding_error) * (mass - error) / precision));
    }

    // end (exclusive) integer mass of the window that brackets [mass - error, mass + error]
    integer_value_type endIntegerMass(double mass, double error, double max_rounding_error, double precision)
    {
      return static_cast<integer_value_type>(std::floor((1 + max_rounding_error) * (mass + error) / precision));
    }
  }

  RealMassDecomposer::RealMassDecomposer(const Weights & weights) :
    weights_(weights),
    rounding_errors_(weights.getMinRoundingError(), weights.getMaxRoundingError()),
    precision_(weights.getPrecision()),
    decomposer_(std::make_shared<integer_decomposer_type>(weights))
  {
  }

  RealMassDecomposer::decompositions_type RealMassDecomposer::getDecompositions(double mass, double error)
  {
    return getDecompositions(mass, error, constraints_type());
  }

  RealMassDecomposer::decompositions_type RealMassDecomposer::getDecompositions(double mass, double error,
                                                                                const constraints_type & constraints)
  {
    const integer_value_type start_integer_mass = startIntegerMass(mass, error, rounding_errors_.first, precision_);
    const integer_value_type end_integer_mass = endIntegerMass(mass, error, rounding_errors_.second, precision_);

    const auto violates_constraints = [&constraints](const decompositions_type::value_type & decomposition)
    {
      return std::any_of(constraints.begin(), constraints.end(), [&decomposition](const constraints_type::value_type & c)
      {
        // constraints on alphabet indices outside the decomposition are skipped (as documented)
        return c.first < decomposition.size() &&
               (decomposition[c.first] < c.second.first || decomposition[c.first] > c.second.second);
      });
    };

    decompositions_type all_decompositions_from_range;

    // finds decompositions for every integer mass and keeps those whose real mass
    // lies in the allowed error interval [mass-error; mass+error] and that satisfy all constraints
    for (integer_value_type integer_mass = start_integer_mass; integer_mass < end_integer_mass; ++integer_mass)
    {
      for (auto & decomposition : decomposer_->getAllDecompositions(integer_mass))
      {
        if (std::fabs(weights_.getParentMass(decomposition) - mass) > error || violates_constraints(decomposition))
        {
          continue;
        }
        all_decompositions_from_range.push_back(std::move(decomposition));
      }
    }
    return all_decompositions_from_range;
  }

  RealMassDecomposer::number_of_decompositions_type RealMassDecomposer::getNumberOfDecompositions(double mass, double error)
  {
    const integer_value_type start_integer_mass =
      (mass - error > 0) ? startIntegerMass(mass, error, rounding_errors_.first, precision_) : 1;
    const integer_value_type end_integer_mass = endIntegerMass(mass, error, rounding_errors_.second, precision_);

    number_of_decompositions_type number_of_decompositions = 0;

    // counts decompositions of every integer mass whose real mass
    // lies in the allowed error interval [mass-error; mass+error]
    for (integer_value_type integer_mass = start_integer_mass; integer_mass < end_integer_mass; ++integer_mass)
    {
      for (const auto & decomposition : decomposer_->getAllDecompositions(integer_mass))
      {
        if (std::fabs(weights_.getParentMass(decomposition) - mass) <= error)
        {
          ++number_of_decompositions;
        }
      }
    }
    return number_of_decompositions;
  }

} // namespace OpenMS  // namespace ims
