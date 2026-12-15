// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Nikos Patikos $
// $Authors: Nikos Patikos $
// --------------------------------------------------------------------------
//

#include <OpenMS/CHEMISTRY/ISOTOPEDISTRIBUTION/IsotopePatternGenerator.h>

namespace OpenMS
{
  IsotopePatternGenerator::IsotopePatternGenerator(double probability_cutoff) :
    min_prob_(probability_cutoff)
  {
  }

  IsotopePatternGenerator::IsotopePatternGenerator() :
    IsotopePatternGenerator(1e-15)
  {
  }
  
  IsotopePatternGenerator::~IsotopePatternGenerator() = default;

}
