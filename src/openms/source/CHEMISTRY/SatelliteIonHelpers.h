// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/ResidueModification.h>

#include <algorithm>

namespace OpenMS::Internal
{
  inline bool hasNegativeElementCount(const EmpiricalFormula& formula)
  {
    return std::any_of(formula.begin(), formula.end(), [](const auto& element) { return element.second < 0; });
  }

  // AASequence stores terminal modifications separately from the residue. Only
  // d1, v1 and w1 lose a side chain from the modified end itself. A specific
  // origin (e.g. Q for pyro-Glu) makes the unmodified loss unreliable even
  // when subtracting it would leave non-negative atom counts.
  // Call only for residues with a supported loss. Generic terminal changes
  // (origin X) are allowed if the requested product has a valid composition.
  inline bool supportsSatelliteTerminus(const AASequence& sequence, Residue::ResidueType type, Size ordinal, char subtype = '\0')
  {
    if (ordinal != 1) return true;
    const bool prefix = type == Residue::DIon;
    const auto* mod = prefix ? sequence.getNTerminalModification() : sequence.getCTerminalModification();
    if (mod == nullptr) return true;
    if (mod->getOrigin() != 'X') return false;
    if (!hasNegativeElementCount(mod->getDiffFormula())) return true;

    const Residue& residue = sequence[prefix ? 0 : sequence.size() - 1];
    EmpiricalFormula formula = residue.getFormula(type) + mod->getDiffFormula();
    if (type != Residue::VIon && subtype == 'b')
    {
      // Residue::getFormula() already subtracted the default (a) loss.
      formula += residue.getSatelliteLossFormula('a') - residue.getSatelliteLossFormula('b');
    }
    return !hasNegativeElementCount(formula);
  }
}
