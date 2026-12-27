// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/KERNEL/RangeManager.h>

#include <ostream>

namespace OpenMS
{
  std::ostream& operator<<(std::ostream& out, const RangeBase& b)
  {
    if (!b.isEmpty())
    {
      out << "[" << b.getMin() << ", " << b.getMax() << "]";
    }
    else // empty range
    {
      out << "[, ]";
    }
    
    return out;
  }
  
  namespace
  {
    /// print a single dimension, preceded by its @p prefix (e.g. "rt: ").
    /// The prefix is inserted as a single value, so a caller-set field width applies to all of it.
    std::ostream& printDim(std::ostream& out, const char* prefix, const RangeBase& range)
    {
      return out << prefix << range << "\n";
    }

    /// convert a RangeBase into one of its derived dimension types
    template<typename RangeDim>
    RangeDim convertTo(const RangeBase& range)
    {
      RangeDim out;
      out.RangeBase::operator=(range);
      return out;
    }
  } // namespace

  std::ostream& operator<<(std::ostream& out, const RangeRT& range)
  {
    return printDim(out, "rt: ", range);
  }

  std::ostream& operator<<(std::ostream& out, const RangeMZ& range)
  {
    return printDim(out, "mz: ", range);
  }

  std::ostream& operator<<(std::ostream& out, const RangeIntensity& range)
  {
    return printDim(out, "intensity: ", range);
  }

  std::ostream& operator<<(std::ostream& out, const RangeMobility& range)
  {
    return printDim(out, "mobility: ", range);
  }

  RangeBase::operator RangeRT() const
  {
    return convertTo<RangeRT>(*this);
  }
  RangeBase::operator RangeMZ() const
  {
    return convertTo<RangeMZ>(*this);
  }
  RangeBase::operator RangeIntensity() const
  {
    return convertTo<RangeIntensity>(*this);
  }
  RangeBase::operator RangeMobility() const
  {
    return convertTo<RangeMobility>(*this);
  }
} // namespace OpenMS
