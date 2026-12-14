// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Anton Pervukhin <Anton.Pervukhin@CeBiTec.Uni-Bielefeld.DE> $
// --------------------------------------------------------------------------
//

#include <OpenMS/CHEMISTRY/MASSDECOMPOSITION/IMS/IMSIsotopeDistribution.h>

#include <ostream>
#include <cmath>

namespace OpenMS::ims
{

  IMSIsotopeDistribution::size_type IMSIsotopeDistribution::SIZE;
  IMSIsotopeDistribution::abundance_type IMSIsotopeDistribution::ABUNDANCES_SUM_ERROR;

  IMSIsotopeDistribution & IMSIsotopeDistribution::operator=(const IMSIsotopeDistribution & distribution) = default;

  bool IMSIsotopeDistribution::operator==(const IMSIsotopeDistribution & distribution) const
  {
    return this == &distribution ||
           (peaks_ == distribution.peaks_ &&
            nominal_mass_ == distribution.nominal_mass_);
  }

  bool IMSIsotopeDistribution::operator!=(const IMSIsotopeDistribution & distribution) const
  {
    return !(*this == distribution);
  }

  IMSIsotopeDistribution & IMSIsotopeDistribution::operator*=(const IMSIsotopeDistribution & distribution)
  {

    if (distribution.empty())
    {
      return *this;
    }
    if (this->empty())
    {
      return *this = distribution;
    }
    // creates a temporary destination container to store peaks
    // (abundances and masses)
    peaks_container dest(SIZE);
    // checks if the size of abundances and masses containers coincides with
    // the static variable SIZE (meant to be set by client for distribution)
    setMinimumSize_();
    // pads the argument as well; this visibly resizes it (kept for unchanged behaviour)
    const_cast<IMSIsotopeDistribution &>(distribution).setMinimumSize_();

    // sets up different iterators for an efficient folding:
    // it2_dest - iterator on a destination container,
    // it2_begin, it2_end - iterators on begin and end of the second
    //                      source container (function parameter)
    // it1 - iterator on the first source container
    // it2 - iterator on the second source container
    const_peaks_iterator it2_begin = distribution.peaks_.begin();
    const_peaks_iterator it1, it2, it2_end = it2_begin;
    peaks_iterator it_dest = dest.begin();
    abundance_type abundances_sum, masses_mult_abundances_sum;

    for (; it_dest != dest.end(); ++it_dest, ++it2_end)
    {
      abundances_sum = 0;
      masses_mult_abundances_sum = 0;
      it1 = peaks_.begin();
      it2 = it2_end;

       for (; it2 != it2_begin; ++it1, --it2)
       {
        abundances_sum += it1->abundance * it2->abundance;
        masses_mult_abundances_sum +=
          it1->abundance * it2->abundance * (it1->mass + it2->mass);
      }
      // adds last element
      abundances_sum += it1->abundance * it2->abundance;
      masses_mult_abundances_sum += it1->abundance * it2->abundance * (it1->mass + it2->mass);
      // assigns results to containers through iterators
      it_dest->abundance = abundances_sum;
      it_dest->mass = (abundances_sum != 0) ?
                      masses_mult_abundances_sum / abundances_sum : 0;
    }

    nominal_mass_ += distribution.nominal_mass_;
    peaks_.swap(dest);

    this->normalize();
    return *this;
  }

  /**
    Folds the distribution with itself @c power times. Implements
    Russian Multiplication Scheme by this reducing the number of
    folding operations. For the sake of performance folding is
    implemented iteratively, not recursively.
  
    @return The distribution folded with itself @c power times.
  */
  IMSIsotopeDistribution & IMSIsotopeDistribution::operator*=(unsigned int power)
  {
    if (power <= 1)
    {
      return *this;
    }

    // Russian multiplication: walk the bits of power from least to most
    // significant, squaring this_power_two_index at every step and folding it
    // into result wherever the bit is set.
    IMSIsotopeDistribution this_power_two_index(*this);
    IMSIsotopeDistribution result;
    if (power & 1)
    {
      result = this_power_two_index;
    }
    while (power >>= 1)
    {
      this_power_two_index *= this_power_two_index;
      if (power & 1)
      {
        result *= this_power_two_index;
      }
    }

    peaks_.swap(result.peaks_);
    nominal_mass_ = result.nominal_mass_;
    return *this;
  }

  IMSIsotopeDistribution::mass_type IMSIsotopeDistribution::getAverageMass() const
  {
    mass_type average_mass = 0.0;
    for (size_type i = 0; i < peaks_.size(); ++i)
    {
      average_mass += this->getMass(i) * this->getAbundance(i);
    }
    return average_mass;
  }

  IMSIsotopeDistribution::abundances_container IMSIsotopeDistribution::getAbundances() const
  {
    abundances_container _abundances;
    _abundances.reserve(size());
    for (size_type i = 0; i < size(); ++i)
    {
      _abundances.push_back(this->getAbundance(i));
    }
    return _abundances;
  }

  IMSIsotopeDistribution::masses_container IMSIsotopeDistribution::getMasses() const
  {
    masses_container _masses;
    _masses.reserve(size());
    for (size_type i = 0; i < size(); ++i)
    {
      _masses.push_back(this->getMass(i));
    }
    return _masses;
  }

  void IMSIsotopeDistribution::normalize()
  {
    abundance_type sum = 0.0;
    for (const peak_type & peak : peaks_)
    {
      sum += peak.abundance;
    }
    if (sum > 0 && std::fabs(sum - 1) > ABUNDANCES_SUM_ERROR)
    {
      abundance_type scale = 1 / sum;
      for (peak_type & peak : peaks_)
      {
        peak.abundance *= scale;
      }
    }
  }

  void IMSIsotopeDistribution::setMinimumSize_()
  {
    if (peaks_.size() < SIZE)
    {
      peaks_.resize(SIZE);
    }
  }

  std::ostream & operator<<(std::ostream & os, const IMSIsotopeDistribution & distribution)
  {
    for (IMSIsotopeDistribution::size_type i = 0; i < distribution.size(); ++i)
    {
      os  << distribution.getMass(i) << ' '
      << distribution.getAbundance(i)     << '\n';
    }
    return os;
  }
} // namespace OpenMS  // namespace ims
