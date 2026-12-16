// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: $
// $Authors: Markus Apel, Nora Heese $
// --------------------------------------------------------------------------
 
#include <OpenMS/CHEMISTRY/HydrophobicityProfile.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/LogStream.h>

#include <cmath>

namespace OpenMS
{
  namespace
  {
    // Validates the input of the windowed computations and returns the window size clamped to the sequence length
    Size checkAndClampWindow(const AASequence& seq, const Size window_size)
    {
      if (seq.empty())
      {
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Can not compute profile of an empty sequence", "");
      }
      if (window_size == 0)
      {
        throw Exception::InvalidSize(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,window_size,"window size can not be 0");
      }
      if (window_size > seq.size())
      {
        OPENMS_LOG_WARN << "Warning: window size (" << window_size << ") is larger than sequence length. Window size clamped to sequence length: " << seq.size() << "\n";
        return seq.size();
      }
      return window_size;
    }
  }

  double HydrophobicityProfile::computeGRAVY(const AASequence& seq) const
  {
    if (seq.empty())
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Can not compute GRAVY score of an empty sequence", "");
    }  
    double sum = 0;
    for (const auto& residue : seq)
    {     
      sum += residue.getHydrophobicity(HydrophobicityScaleMethod::KYTE_DOOLITTLE);
    }
    return sum / seq.size(); 
  }

  std::vector<double> HydrophobicityProfile::computeProfile
  (
    const AASequence& seq, 
    const HydrophobicityScaleMethod scale
  )
  const
  {
    if (seq.empty())
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Can not compute profile of an empty sequence", "");
    }
    std::vector<double> profile;
    profile.reserve(seq.size());
    for (const auto& residue : seq) 
    {  
      profile.push_back(residue.getHydrophobicity(scale));
    }
    return profile;
  }

  std::vector<double> HydrophobicityProfile::computeWindowedProfile
  (
    const AASequence& seq,
    const Size window_size,
    const HydrophobicityScaleMethod scale
  )
  const
  {
    const Size effective_window = checkAndClampWindow(seq, window_size);
    std::vector<double> profile;
    profile.reserve(seq.size() - effective_window + 1);
    double sum = 0;
    for (Size i = 0; i < effective_window; ++i) // calculate score for first window
    {
      sum += seq[i].getHydrophobicity(scale);
    }
    profile.push_back(sum / effective_window);
    for (Size i = effective_window; i < seq.size(); ++i) // window slides by one amino acid in each iteration
    {
      sum -= seq[i - effective_window].getHydrophobicity(scale); // value for amino acid that leaves the window
      sum += seq[i].getHydrophobicity(scale); // value for new amino acid gets added
      profile.push_back(sum / effective_window);
    }
    return profile;
  }

  std::vector<double> HydrophobicityProfile::computeHydrophobicMoment
  (
    const AASequence& seq,
    const Size window_size,
    const double angle  
  )
  const
  {
    const Size effective_window = checkAndClampWindow(seq, window_size);
    const double angle_rad = angle * Constants::PI / 180;
    // the angular weights depend only on the position in the window, so compute them once
    std::vector<double> sin_weights(effective_window);
    std::vector<double> cos_weights(effective_window);
    for (Size pos = 0; pos < effective_window; ++pos)
    {
      sin_weights[pos] = std::sin(angle_rad * pos);
      cos_weights[pos] = std::cos(angle_rad * pos);
    }
    std::vector<double> profile;
    profile.reserve(seq.size() - effective_window + 1);
    for (Size i = 0; i + effective_window <= seq.size(); ++i) // window slides by one amino acid in each iteration
    {
      double sum_sin = 0;
      double sum_cos = 0;
      for (Size pos = 0; pos < effective_window; ++pos) // sum the values in the window; pos = position in window
      {
        const double hydrophobicity = seq[i + pos].getHydrophobicity(HydrophobicityScaleMethod::EISENBERG);
        sum_sin += hydrophobicity * sin_weights[pos];
        sum_cos += hydrophobicity * cos_weights[pos];
      }
      profile.push_back(std::sqrt(sum_sin * sum_sin + sum_cos * sum_cos) / effective_window);
    }
    return profile;
  }
} // namespace OpenMS