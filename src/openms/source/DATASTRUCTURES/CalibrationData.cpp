// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Chris Bielow $
// --------------------------------------------------------------------------


#include <OpenMS/DATASTRUCTURES/CalibrationData.h>

#include <OpenMS/MATH/MathFunctions.h>
#include <OpenMS/MATH/StatisticFunctions.h>

#include <map>

namespace OpenMS
{
  namespace
  {
    // meta value keys of a calibration point
    constexpr const char* MZ_REF = "mz_ref";
    constexpr const char* PPM_ERROR = "ppm_error";
    constexpr const char* WEIGHT = "weight";
    constexpr const char* PEAKGROUP = "peakgroup";
  }

  CalibrationData::CalibrationData() :
    use_ppm_(true)
  {
  }

  CalibrationData::CalDataType::CoordinateType CalibrationData::getMZ( Size i ) const
  {
    return data_[i].getMZ();
  }

  CalibrationData::CalDataType::CoordinateType CalibrationData::getRT( Size i ) const
  {
    return data_[i].getRT();
  }

  CalibrationData::CalDataType::CoordinateType CalibrationData::getIntensity( Size i ) const
  {
    return data_[i].getIntensity();
  }

  OpenMS::CalibrationData::const_iterator CalibrationData::begin() const
  {
    return data_.begin();
  }

  OpenMS::CalibrationData::const_iterator CalibrationData::end() const
  {
    return data_.end();
  }

  Size CalibrationData::size() const
  {
    return data_.size();
  }

  bool CalibrationData::empty() const
  {
    return data_.empty();
  }

  void CalibrationData::clear()
  {
    data_.clear();
    groups_.clear();
  }

  void CalibrationData::setUsePPM( bool usePPM )
  {
    use_ppm_ = usePPM;
  }

  bool CalibrationData::usePPM() const
  {
    return use_ppm_;
  }

  void CalibrationData::insertCalibrationPoint( CalDataType::CoordinateType rt,
                                                CalDataType::CoordinateType mz_obs,
                                                CalDataType::IntensityType intensity,
                                                CalDataType::CoordinateType mz_ref,
                                                double weight,
                                                int group /*= -1*/ )
  {
    RichPeak2D p(Peak2D::PositionType(rt, mz_obs), intensity);
    p.setMetaValue(MZ_REF, mz_ref);
    p.setMetaValue(PPM_ERROR, Math::getPPM(mz_obs, mz_ref));
    p.setMetaValue(WEIGHT, weight);

    if (group >= 0)
    {
      p.setMetaValue(PEAKGROUP, group);
      groups_.insert(group);
    }
    data_.push_back(std::move(p));
  }

  Size CalibrationData::getNrOfGroups() const
  {
    return groups_.size();
  }

  CalibrationData::CalDataType::CoordinateType CalibrationData::getError( Size i ) const
  {
    if (use_ppm_)
    {
      return data_[i].getMetaValue(PPM_ERROR);
    }
    return data_[i].getMZ() - getRefMZ(i);
  }

  CalibrationData::CalDataType::CoordinateType CalibrationData::getRefMZ( Size i ) const
  {
    if (!data_[i].metaValueExists(MZ_REF))
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                        "getRefMz() received invalid point without meta data!");
    }

    return data_[i].getMetaValue(MZ_REF);
  }

  CalibrationData::CalDataType::CoordinateType CalibrationData::getWeight( Size i ) const
  {
    if (!data_[i].metaValueExists(WEIGHT))
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                        "getWeight() received invalid point without meta data!");
    }
    return data_[i].getMetaValue(WEIGHT);
  }

  int CalibrationData::getGroup( Size i ) const
  {
    return data_[i].getMetaValue(PEAKGROUP, -1);
  }

  OpenMS::StringList CalibrationData::getMetaValues()
  {
    return {MZ_REF, PPM_ERROR, WEIGHT};
  }

  OpenMS::CalibrationData CalibrationData::median( double rt_left, double rt_right ) const
  {
    CalibrationData cd;
    cd.setUsePPM(use_ppm_);

    Size i = std::distance(data_.begin(), lower_bound(data_.begin(), data_.end(), rt_left, RichPeak2D::PositionLess()));
    Size ie = std::distance(data_.begin(), upper_bound(data_.begin(), data_.end(), rt_right, RichPeak2D::PositionLess()));
    if (i == ie)
    {
      return cd;
    }

    // collect the points of each peak group in the RT range (in ascending group order, like groups_)
    struct GroupPoints
    {
      std::vector<double> mzs, ints;
      double mz_ref = 0;
    };
    std::map<int, GroupPoints> points_per_group;
    for (Size j = i; j < ie; ++j)
    {
      const int group = getGroup(j);
      if (group < 0)
      {
        continue; // not part of any peak group
      }
      GroupPoints& gp = points_per_group[group];
      gp.mzs.push_back(data_[j].getMZ());
      gp.ints.push_back(data_[j].getIntensity());
      gp.mz_ref = getRefMZ(j);
    }

    const double rt = (rt_left + rt_right) / 2;
    for (auto& [group, gp] : points_per_group)
    {
      const double int_median = Math::median(gp.ints.begin(), gp.ints.end());
      cd.insertCalibrationPoint(rt, Math::median(gp.mzs.begin(), gp.mzs.end()), int_median, gp.mz_ref, log(int_median));
    }
    return cd;
  }

  void CalibrationData::sortByRT()
  {
    std::sort(data_.begin(), data_.end(), RichPeak2D::PositionLess());
  }

} // namespace OpenMS
