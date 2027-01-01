// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg$
// $Authors: Marc Sturm, Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/DATASTRUCTURES/ConvexHull2D.h>

#include <cmath>

namespace OpenMS
{

  ConvexHull2D::ConvexHull2D() = default;

  bool ConvexHull2D::operator==(const ConvexHull2D& rhs) const
  {
    return map_points_ == rhs.map_points_ && outer_points_ == rhs.outer_points_;
  }

  void ConvexHull2D::clear()
  {
    map_points_.clear();
    outer_points_.clear();
  }

  const ConvexHull2D::PointArrayType& ConvexHull2D::getHullPoints() const
  {
    // construct outer hull if required
    if (outer_points_.empty() && !map_points_.empty())
    {
      // walk the outer hull
      outer_points_.reserve(map_points_.size() * 2);

      // traverse lower m/z's of RT scans
      for (const auto& [rt, mz_range] : map_points_)
      {
        outer_points_.emplace_back(rt, mz_range.minPosition()[0]);
      }

      // traverse higher m/z's of RT scans
      for (auto it = map_points_.rbegin(); it != map_points_.rend(); ++it)
      {
        // do not list the last scan (turning point) or the first scan twice if it is only a single point
        if (it->second.width() == 0 && (it == map_points_.rbegin() || std::next(it) == map_points_.rend()))
        {
          continue;
        }
        outer_points_.emplace_back(it->first, it->second.maxPosition()[0]);
      }
    }
    return outer_points_;
  }

  void ConvexHull2D::setHullPoints(const ConvexHull2D::PointArrayType& points)
  {
    map_points_.clear();
    outer_points_ = points;
  }

  void ConvexHull2D::expandToBoundingBox()
  {
    const DBoundingBox<2> bb(getBoundingBox());
    clear();
    addPoint(bb.minPosition());
    addPoint(PointType(bb.minPosition()[0], bb.maxPosition()[1]));
    addPoint(PointType(bb.maxPosition()[0], bb.minPosition()[1]));
    addPoint(bb.maxPosition());
  }

  DBoundingBox<2> ConvexHull2D::getBoundingBox() const
  {
    DBoundingBox<2> bb;

    // the internal structure might not be defined, but we try it first
    if (!map_points_.empty())
    {
      for (const auto& [rt, mz_range] : map_points_)
      {
        bb.enlarge(rt, mz_range.minPosition()[0]);
        bb.enlarge(rt, mz_range.maxPosition()[0]);
      }
    }
    else
    {
      for (const auto& point : outer_points_)
      {
        // enlarge() ignores the NaN itself, but would still use the m/z of the point
        if (std::isnan(point[0]))
        {
          continue;
        }
        bb.enlarge(point);
      }
    }

    return bb;
  }

  bool ConvexHull2D::addPoint(const PointType& point)
  {
    // NaN has no place in the order of map_points_: it would be merged with the m/z range of an unrelated scan
    if (std::isnan(point[0]))
    {
      return false;
    }

    outer_points_.clear();

    auto [it, inserted] = map_points_.try_emplace(point[0], DBoundingBox<1>(point[1], point[1]));
    if (!inserted)
    {
      if (it->second.encloses(point[1]))
      {
        return false;
      }
      it->second.enlarge(point[1]);
    }
    return true;
  }

  void ConvexHull2D::addPoints(const PointArrayType& points)
  {
    for (const auto& point : points)
    {
      addPoint(point);
    }
  }

  Size ConvexHull2D::compress()
  {
    // iterate over rt scans and check if the m/z span is always the same in consecutive scans
    // keep the min&max scan only
    //
    if (map_points_.size() < 3)
    {
      return 0; // we need at least one "middle" scan
    }
    HullPointType compressed_map;
    compressed_map.emplace_hint(compressed_map.end(), *map_points_.begin()); // keep the first scan
    // keep a middle scan only if its m/z range differs from one of its neighbours
    for (auto pred = map_points_.begin(), middle = std::next(pred), succ = std::next(middle); succ != map_points_.end(); ++pred, ++middle, ++succ)
    {
      if (!(pred->second == middle->second && middle->second == succ->second))
      {
        compressed_map.emplace_hint(compressed_map.end(), *middle);
      }
    }
    compressed_map.emplace_hint(compressed_map.end(), *map_points_.rbegin()); // keep the last scan

    const Size saved_points = map_points_.size() - compressed_map.size();
    map_points_ = std::move(compressed_map);
    return saved_points;
  }

  bool ConvexHull2D::encloses(const PointType& point) const
  {
    if ((map_points_.empty()) && !outer_points_.empty()) // we cannot answer the query as we lack the internal data structure
    { // (if you need this you need to augment encloses() to work on outer_points_ only)
      throw Exception::NotImplemented(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION);
    }

    if (auto it = map_points_.find(point[0]); it != map_points_.end() && it->second.encloses(point[1]))
    {
      return true;
    }

    // find the two RT scans surrounding the point (keys are sorted by ascending RT)
    const auto it_upper = map_points_.upper_bound(point[0]); // first scan with RT > point
    const auto it_not_below = map_points_.lower_bound(point[0]); // first scan with RT >= point
    // point is not between two scans
    if (it_not_below == map_points_.begin() || it_upper == map_points_.end())
    {
      return false;
    }
    const auto it_lower = std::prev(it_not_below); // last scan with RT < point

    // check if point is within bounds, interpolating the m/z ranges linearly in RT
    const double factor = (point[0] - it_lower->first) / (it_upper->first - it_lower->first); // (0-1)
    const double mz_low = it_lower->second.minPosition()[0] + factor * (it_upper->second.minPosition()[0] - it_lower->second.minPosition()[0]);
    const double mz_high = it_lower->second.maxPosition()[0] + factor * (it_upper->second.maxPosition()[0] - it_lower->second.maxPosition()[0]);

    DBoundingBox<1> range(mz_low, mz_high);
    return range.encloses(point[1]);
  }

} // namespace OpenMS
