// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow, Xiao Liang $
// $Authors: Marc Sturm, Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/CHEMISTRY/ProteaseDigestion.h>
#include <OpenMS/CHEMISTRY/ProteaseDB.h>

#include <algorithm>
#include <iterator>
#include <limits>

using namespace std;

namespace OpenMS
{
  void ProteaseDigestion::setEnzyme(const std::string& enzyme_name)
  {
    EnzymaticDigestion::setEnzyme(ProteaseDB::getInstance()->getEnzyme(enzyme_name));
  }

  bool ProteaseDigestion::isValidProduct(const std::string& protein,
                                          int pos,
                                          int length,
                                          bool ignore_missed_cleavages,
                                          bool allow_nterm_protein_cleavage,
                                          bool allow_random_asp_pro_cleavage) const
  {
    return isValidProduct_(protein, pos, length, ignore_missed_cleavages, allow_nterm_protein_cleavage, allow_random_asp_pro_cleavage);
  }

  bool ProteaseDigestion::isValidProduct(const AASequence& protein,
                                         int pep_pos,
                                         int pep_length,
                                         bool ignore_missed_cleavages,
                                         bool allow_nterm_protein_cleavage,
                                         bool allow_random_asp_pro_cleavage) const
  {
    return isValidProduct_(protein.toUnmodifiedString(), pep_pos, pep_length, ignore_missed_cleavages, allow_nterm_protein_cleavage, allow_random_asp_pro_cleavage);
  }

  Size ProteaseDigestion::peptideCount(const AASequence& protein)
  {
    // For unspecific cleavage every cutting position may be skipped. Thus, we get (n + 1) \choose 2 products.
    if (enzyme_->getName() == UnspecificCleavage) 
    {
      return (protein.size() + 1) * protein.size() / 2;
    }

    const Size count = tokenize_(protein.toUnmodifiedString()).size();
    Size sum = count;
    for (Size i = 1; i < count && i <= missed_cleavages_; ++i) // missed cleavages
    {
      sum += count - i;
    }
    return sum;
  }

  Size ProteaseDigestion::digest(const AASequence& protein, vector<AASequence>& output, Size min_length, Size max_length) const
  {
    output.clear();
    std::vector<std::pair<size_t,size_t>> idcs; // small overhead filling intermediate vector first and iterating again
    Size wrong_size = digest(protein, idcs, min_length, max_length);
    output.reserve(idcs.size());
    std::transform(idcs.begin(), idcs.end(), std::back_inserter(output),
      [&protein](const std::pair<size_t, size_t>& start_end)
      {
        return protein.getSubsequence(start_end.first, UInt(start_end.second - start_end.first));
      }
    );
    return wrong_size;
  }

  Size ProteaseDigestion::digest(const AASequence& protein, vector<std::pair<size_t,size_t>>& output, Size min_length, Size max_length) const
  {
    output.clear();

    // verify if currently set specificity is supported
    if (! (specificity_ == Specificity::SPEC_FULL ||
           specificity_ == Specificity::SPEC_SEMI))
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        std::string("Specificity value set on current ProteaseDigestion object is not supported by ProteaseDigestion::digest()."),StringUtils::toStr(specificity_));
    }

    // disable max length filter by setting to maximum length
    if (max_length == 0 || max_length > protein.size())
    {
      max_length = protein.size();
    }

    Size mc = (enzyme_->getName() == UnspecificCleavage) ? std::numeric_limits<Size>::max() : missed_cleavages_;
    Size wrong_size(0);

    // naive cleavage sites
    std::vector<int> pep_positions = tokenize_(protein.toUnmodifiedString());
    pep_positions.push_back(protein.size()); // positions now contains 0, x1, ... xn, end
    const Size count = pep_positions.size();

    // products with 0, 1, ... missed cleavages
    for (Size mcs = 0; mcs <= mc && mcs + 1 < count; ++mcs)
    {
      for (Size j = 0; j + mcs + 1 < count; ++j)
      {
        const Size begin = pep_positions[j], end = pep_positions[j + mcs + 1];
        if (end - begin >= min_length && end - begin <= max_length)
        {
          output.emplace_back(begin, end);
        }
        else
        {
          ++wrong_size;
        }
      }
    }

    // semi-specific variants
    if (specificity_ == SPEC_SEMI)
    {
      wrong_size += semiSpecificDigestion_(pep_positions, output, min_length, max_length);
    }

    return wrong_size;
  }

} //namespace OpenMS

