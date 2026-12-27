// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann$
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/IMAGING/MSImagingRegion.h>
#include <algorithm>
#include <limits>

namespace OpenMS
{
MSImagingRegion MSImagingRegion::rectangle(Size id, const std::string& name, UInt min_x, UInt min_y, UInt max_x, UInt max_y,
                                           std::optional<RasterStamp> stamp)
{
  if (max_x < min_x || max_y < min_y)
  {
    throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Coordinate maximum is less than minimum",
                                  "min=(" + StringUtils::toStr(min_x) + "," + StringUtils::toStr(min_y) + ") max=(" + StringUtils::toStr(max_x) + "," + StringUtils::toStr(max_y) + ")");
  }

  MSImagingRegion reg;
  reg.id_ = id;
  reg.name_ = name;
  reg.min_x_ = min_x;
  reg.min_y_ = min_y;
  reg.max_x_ = max_x;
  reg.max_y_ = max_y;
  reg.shape_ = Shape::Rectangle;
  reg.stamp_ = stamp;

  return reg;
}

MSImagingRegion MSImagingRegion::fromMask(Size id, const std::string& name, UInt origin_x, UInt origin_y, UInt width, UInt height, std::vector<bool> mask,
                                          std::optional<RasterStamp> stamp)
{
  if (width == 0 || height == 0)
  {
    throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "width or height are 0",
                                  "(w,h): (" + StringUtils::toStr(width) + "," + StringUtils::toStr(height) + ")");
  }
  if (mask.size() != size_t(width) * height || std::none_of(mask.begin(), mask.end(), [](bool b) { return b; }))
  {
    throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "invalid mask",
                                  "(w,h): (" + StringUtils::toStr(width) + "," + StringUtils::toStr(height) + ")");
  }
  // the last column and row must be representable as UInt, or max_x_ / max_y_ would wrap below the origin
  const Size last_x = static_cast<Size>(origin_x) + width - 1;
  const Size last_y = static_cast<Size>(origin_y) + height - 1;
  if (last_x > std::numeric_limits<UInt>::max() || last_y > std::numeric_limits<UInt>::max())
  {
    throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "The bounding box ends beyond the range of UInt",
                                  "origin (" + StringUtils::toStr(origin_x) + "," + StringUtils::toStr(origin_y) + "), (w,h): (" + StringUtils::toStr(width) + ","
                                    + StringUtils::toStr(height) + ")");
  }
  MSImagingRegion reg;
  reg.id_ = id;
  reg.name_ = name;
  reg.min_x_ = origin_x;
  reg.min_y_ = origin_y;
  reg.max_x_ = static_cast<UInt>(last_x);
  reg.max_y_ = static_cast<UInt>(last_y);
  reg.mask_ = std::move(mask);
  reg.shape_ = Shape::Mask;
  reg.stamp_ = stamp;

  return reg;
}

const std::string& MSImagingRegion::getName() const
{ return name_; }


MSImagingRegion::Shape MSImagingRegion::getShape() const
{ return shape_; }

Size MSImagingRegion::getId() const
{ return id_; }

UInt MSImagingRegion::getMinX() const
{ return min_x_; }

UInt MSImagingRegion::getMinY() const
{ return min_y_; }

UInt MSImagingRegion::getMaxX() const
{ return max_x_; }

UInt MSImagingRegion::getMaxY() const
{ return max_y_; }

Size MSImagingRegion::getBBoxWidth() const
{ return static_cast<Size>(max_x_) - min_x_ + 1; }

Size MSImagingRegion::getBBoxHeight() const
{ return static_cast<Size>(max_y_) - min_y_ + 1; }

const std::vector<bool>& MSImagingRegion::getMask() const
{ return mask_; }

Size MSImagingRegion::area() const
{
  if (shape_ == Shape::Rectangle)
  {
    // width and height are at most 2^32; only 2^32 x 2^32 = 2^64 does not fit Size
    const Size w = getBBoxWidth();
    const Size h = getBBoxHeight();
    if (h != 0 && w > std::numeric_limits<Size>::max() / h)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "The area of the rectangle is not representable as Size",
                                    StringUtils::toStr(w) + " x " + StringUtils::toStr(h));
    }
    return w * h;
  }
  return static_cast<Size>(std::count(mask_.begin(), mask_.end(), true));
}

std::optional<RasterStamp> MSImagingRegion::getRasterStamp() const
{ return stamp_; }

bool MSImagingRegion::contains(UInt x, UInt y) const
{
  if (x < min_x_ || x > max_x_ || y < min_y_ || y > max_y_) { return false; }

  if (shape_ == Shape::Rectangle) { return true; }

  // row major indexing, convert to within bbox coordinates
  const Size idx = static_cast<Size>(y - min_y_) * getBBoxWidth() + (x - min_x_); // in 64 bit: at most (2^32 - 1) * 2^32 + 2^32 - 1
  return mask_[idx];
}
bool MSImagingRegion::intersects(const MSImagingRegion& other) const
{
  if (max_x_ < other.min_x_|| max_y_ < other.min_y_ || min_x_ > other.max_x_ || min_y_ > other.max_y_)
  {
    return false; // boxes do not touch, early return
  }
  if (shape_ == Shape::Rectangle && other.shape_ == Shape::Rectangle)
  {
    return true; //no further validation needed on rectangle
  }
  // only the intersection of the two bounding boxes is visited. At least one region is a mask, so the
  // intersection lies inside that mask's bounding box: at most mask_.size() cells of the smaller mask.
  // The counters are 64 bit, so a bound at UINT_MAX does not make them wrap.
  const Size lo_x = std::max(min_x_, other.min_x_);
  const Size hi_x = std::min(max_x_, other.max_x_);
  const Size lo_y = std::max(min_y_, other.min_y_);
  const Size hi_y = std::min(max_y_, other.max_y_);
  for (Size y = lo_y; y <= hi_y; ++y)
  {
    for (Size x = lo_x; x <= hi_x; ++x)
    {
      if (contains(static_cast<UInt>(x), static_cast<UInt>(y)) && other.contains(static_cast<UInt>(x), static_cast<UInt>(y))) return true;
    }
  }
  return false;
}
} // namespace OpenMS