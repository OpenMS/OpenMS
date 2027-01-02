// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: $
// --------------------------------------------------------------------------

#include <OpenMS/KERNEL/Feature.h>

#include <algorithm>

namespace OpenMS
{
  Feature::Feature() :
    qualities_{},
    convex_hulls_modified_(true)
  {
  }

  Feature::Feature(const BaseFeature& base) :
    BaseFeature(base),
    qualities_{}
  {
  }

  Feature::Feature(const Feature& feature) = default;

  Feature::Feature(Feature&& feature) noexcept = default;

  Feature::~Feature() = default;

  Feature::QualityType Feature::getOverallQuality() const
  {
    return quality_;
  }

  void Feature::setOverallQuality(Feature::QualityType q)
  {
    quality_ = q;
  }

  Feature::QualityType Feature::getQuality(Size index) const
  {
    OPENMS_PRECONDITION(index < 2, "Feature::getQuality(Size): index overflow!");
    return qualities_[index];
  }

  void Feature::setQuality(Size index, Feature::QualityType q)
  {
    OPENMS_PRECONDITION(index < 2, "Feature::setQuality(Size): index overflow!");
    qualities_[index] = q;
  }

  const std::vector<ConvexHull2D>& Feature::getConvexHulls() const
  {
    return convex_hulls_;
  }

  std::vector<ConvexHull2D>& Feature::getConvexHulls()
  {
    convex_hulls_modified_ = true;
    return convex_hulls_;
  }

  void Feature::setConvexHulls(const std::vector<ConvexHull2D>& hulls)
  {
    convex_hulls_modified_ = true;
    convex_hulls_ = hulls;
  }

  ConvexHull2D& Feature::getConvexHull() const
  {
    //recalculate convex hull if necessary
    if (convex_hulls_modified_)
    {
      //only one mass trace convex hull => use it as overall convex hull
      if (convex_hulls_.size() == 1)
      {
        convex_hull_ = convex_hulls_[0];
      }
      else
      {
        convex_hull_.clear();
        if (!convex_hulls_.empty())
        {
          // Merging the hull points of the mass traces does not work with our current approach of "non-convex" hull
          // computation, as the mass traces of features cannot be combined meaningfully.
          // We thus use only the bounding box of the traces (for now).
          for (const ConvexHull2D& hull : convex_hulls_)
          {
            const DBoundingBox<2> hull_box = hull.getBoundingBox();
            // An empty hull has an inverted box (min > max), which would stretch the overall hull to the full numeric
            // range. DBoundingBox::isEmpty() is too strict here: it also rejects point and line hulls (min == max).
            if (hull_box.minX() > hull_box.maxX() || hull_box.minY() > hull_box.maxY())
            {
              continue;
            }
            convex_hull_.addPoint(hull_box.minPosition());
            convex_hull_.addPoint(hull_box.maxPosition());
          }
          // expanding an empty hull would also yield the full numeric range
          if (!convex_hull_.getHullPoints().empty())
          {
            convex_hull_.expandToBoundingBox();
          }
        }
      }

      convex_hulls_modified_ = false;
    }

    return convex_hull_;
  }

  bool Feature::encloses(double rt, double mz) const
  {
    ConvexHull2D::PointType tmp(rt, mz);

    for (const ConvexHull2D& hull : convex_hulls_)
    {
      if (hull.encloses(tmp))
      {
        return true;
      }
    }
    return false;
  }

  Feature& Feature::operator=(const Feature& rhs) = default;

  Feature& Feature::operator=(Feature&& rhs) & noexcept
  {
    if (this == &rhs)
    {
      return *this;
    }

    BaseFeature::operator=(std::move(rhs));
    std::copy(rhs.qualities_, rhs.qualities_ + 2, qualities_);
    convex_hulls_           = std::move(rhs.convex_hulls_);
    convex_hulls_modified_  = rhs.convex_hulls_modified_;
    convex_hull_            = std::move(rhs.convex_hull_);
    subordinates_           = std::move(rhs.subordinates_);

    return *this;
  }

  bool Feature::operator==(const Feature& rhs) const
  {
    return BaseFeature::operator==(rhs)
           && std::ranges::equal(qualities_, rhs.qualities_)
           && (convex_hulls_ == rhs.convex_hulls_)
           && (subordinates_  == rhs.subordinates_);
  }

  const std::vector<Feature>& Feature::getSubordinates() const
  {
    return subordinates_;
  }

  std::vector<Feature>& Feature::getSubordinates()
  {
    return subordinates_;
  }

  void Feature::setSubordinates(const std::vector<Feature>& rhs)
  {
    subordinates_ = rhs;
  }

  void Feature::updateAllIDReferences(const IdentificationData::RefTranslator& trans)
  {
    updateIDReferences(trans); // update the feature itself (via BaseFeature method)
    for (Feature& sub : subordinates_) // recursively update subordinate features
    {
      sub.updateAllIDReferences(trans);
    }
  }

}
