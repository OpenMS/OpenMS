// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: OpenMS Development Team $
// $Authors: Srikanth K N $
// --------------------------------------------------------------------------

#include <OpenMS/CHEMISTRY/SequenceCoverage.h>

#include <algorithm>
#include <vector>

namespace OpenMS
{

  double SequenceCoverage::getCoverage(
    const AASequence& protein,
    const std::vector<AASequence>& peptides)
  {
    const std::string protein_str = protein.toUnmodifiedString();
    const Size protein_length = protein.size();

    if (protein_length == 0 || peptides.empty())
    {
      return 0.0;
    }

    std::vector<bool> covered(protein_length, false);

    for (const auto& pep : peptides)
    {
      const std::string peptide_str = pep.toUnmodifiedString();

      if (peptide_str.empty())
      {
        continue;
      }

      Size pos = protein_str.find(peptide_str);

      while (pos != std::string::npos)
      {
        std::fill_n(covered.begin() + pos, peptide_str.size(), true);
        pos = protein_str.find(peptide_str, pos + 1);
      }
    }

    const auto covered_count = std::count(covered.begin(), covered.end(), true);
    return static_cast<double>(covered_count) * 100.0 / protein_length;
  }

} // namespace OpenMS
