// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Clemens Groepl, Andreas Bertsch, Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/CHEMISTRY/ISOTOPEDISTRIBUTION/IsotopeDistribution.h>

#include <OpenMS/CONCEPT/Exception.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <numeric>
#include <utility>

using namespace std;

namespace OpenMS
{
  
  IsotopeDistribution::IsotopeDistribution()
  {
    distribution_.emplace_back(0, 1);
  }

  // defined out of line so that the symbols stay exported from the library
  IsotopeDistribution& IsotopeDistribution::operator=(const IsotopeDistribution&) = default;

  IsotopeDistribution& IsotopeDistribution::operator=(IsotopeDistribution&&) noexcept = default;

  void IsotopeDistribution::set(const ContainerType & distribution)
  {
    distribution_ = distribution;
  }

  void IsotopeDistribution::set(ContainerType && distribution)
  {
    distribution_ = std::move(distribution);
  }

  const IsotopeDistribution::ContainerType& IsotopeDistribution::getContainer() const
  {
    return distribution_;
  }

  Peak1D::CoordinateType IsotopeDistribution::getMax() const
  {
    if (distribution_.empty())
    {
      return 0;
    }
    return std::max_element(begin(), end(), MassAbundance::MZLess())->getMZ();
  }

  Peak1D::CoordinateType IsotopeDistribution::getMin() const
  {
    if (distribution_.empty())
    {
      return 0;
    }
    return std::min_element(begin(), end(), MassAbundance::MZLess())->getMZ();
  }

  Peak1D IsotopeDistribution::getMostAbundant() const
  {
    if (distribution_.empty())
    {
        return Peak1D(0, 1);
    }
    return *std::max_element(begin(), end(), MassAbundance::IntensityLess());
  }

  Size IsotopeDistribution::size() const
  {
    return distribution_.size();
  }

  void IsotopeDistribution::clear()
  {
    distribution_.clear();
  }

  void IsotopeDistribution::resize(UInt new_size)
  {
    distribution_.resize(new_size);
  }

  void IsotopeDistribution::trimIntensities(double cutoff)
  {
    erase_if(distribution_, [cutoff](const MassAbundance& sample) { return sample.getIntensity() < cutoff; });
  }

  void IsotopeDistribution::sort_(
    function<bool(const MassAbundance& p1, const MassAbundance& p2)> sorter)
  {
    sort(distribution_.begin(), distribution_.end(), std::move(sorter));
  }

  void IsotopeDistribution::transform_(function<void(MassAbundance&)> lambda)
  {
    for_each(distribution_.begin(), distribution_.end(), std::move(lambda));
  }

  void IsotopeDistribution::sortByIntensity()
  {
    sort(distribution_.begin(), distribution_.end(), [](const MassAbundance& p1, const MassAbundance& p2)
    {
      return p1.getIntensity() > p2.getIntensity();
    });
  }

  void IsotopeDistribution::sortByMass()
  {
    sort(distribution_.begin(), distribution_.end(), MassAbundance::MZLess());
  }

  bool IsotopeDistribution::operator==(const IsotopeDistribution & isotope_distribution) const
  {
    return distribution_ == isotope_distribution.distribution_;
  }

  bool IsotopeDistribution::operator<(const IsotopeDistribution & rhs) const
  {
    if (distribution_.size() != rhs.distribution_.size()) 
    { 
      return distribution_.size() < rhs.distribution_.size(); 
    }

    // both vectors have same size: compare (m/z, intensity) of the first differing isotope
    const auto [it, rhs_it] = mismatch(distribution_.begin(), distribution_.end(), rhs.distribution_.begin());
    if (it == distribution_.end())
    {
      return false;
    }
    return make_pair(it->getMZ(), it->getIntensity()) < make_pair(rhs_it->getMZ(), rhs_it->getIntensity());
  }

  bool IsotopeDistribution::operator!=(const IsotopeDistribution & isotope_distribution) const
  {
    return !(isotope_distribution == *this);
  }

  void IsotopeDistribution::renormalize()
  {
    // sum backwards as most distributions contain a lot of small values at the end
    const double sum = accumulate(distribution_.rbegin(), distribution_.rend(), 0.0,
                                  [](double total, const MassAbundance& p) { return total + p.getIntensity(); });
    for (auto& p : distribution_)
    {
      p.setIntensity(p.getIntensity() / sum);
    }
  }

  void IsotopeDistribution::trimRight(double cutoff)
  {
    // search from right to left for the first entry at or above the cutoff and drop everything after it
    auto riter = find_if(distribution_.rbegin(), distribution_.rend(),
                         [cutoff](const MassAbundance& p) { return p.getIntensity() >= cutoff; });
    distribution_.erase(riter.base(), distribution_.end());
  }

  void IsotopeDistribution::trimLeft(double cutoff)
  {
    // if no entry reaches the cutoff, the distribution is left untouched
    auto iter = find_if(distribution_.begin(), distribution_.end(),
                        [cutoff](const MassAbundance& p) { return p.getIntensity() >= cutoff; });
    if (iter != distribution_.end())
    {
      distribution_.erase(distribution_.begin(), iter);
    }
  }

  double IsotopeDistribution::averageMass() const
  {
    double prob_sum = accumulate(distribution_.begin(),
                                 distribution_.end(), 
                                 0.0,
                                 [](double total_prob, const Peak1D& iso)
                                 {
                                   return  total_prob + iso.getIntensity();
                                 });

    return accumulate(distribution_.begin(), distribution_.end(), 0.0,
                      [&prob_sum](double average_mass, const Peak1D& iso)
                      {
                        return average_mass + 
                          iso.getMZ() * (iso.getIntensity() / prob_sum);
                      });
  }

  void IsotopeDistribution::merge(double resolution, double min_prob)
  {
    // Sort by mass and trim the tails of the container
    sortByMass();
    trimLeft(min_prob);
    trimRight(min_prob);
    
    const double min_mz = distribution_.front().getMZ();
    const double mass_range = distribution_.back().getMZ() - min_mz;
    const UInt output_size = ceil(mass_range / resolution);
    if (output_size > distribution_.size())
    {
      throw Exception::IllegalArgument(__FILE__,
                                       __LINE__,
                                       OPENMS_PRETTY_FUNCTION,
                                       "New Isotope Distribution "
                                       "has more points than the old one.");
    }

    ContainerType distribution(output_size, Peak1D(0, 0));
    const double delta = mass_range / output_size;

    for (const auto& p : distribution_)
    {
      UInt index = round((p.getMZ() - min_mz) / resolution);
      if (index >= distribution.size()) {continue;}
      distribution[index].setMZ(min_mz + (index * delta));
      distribution[index].setIntensity(distribution[index].getIntensity() + p.getIntensity());
    }
    distribution_ = std::move(distribution);
    trimIntensities(min_prob);
  }


} // namespace OpenMS

