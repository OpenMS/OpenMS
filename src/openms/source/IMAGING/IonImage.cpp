// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg, Patrick Boschmann $
// --------------------------------------------------------------------------

#include <OpenMS/IMAGING/IonImage.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>

#include <algorithm>
#include <utility>

namespace OpenMS
{

  IonImage::IonImage(std::shared_ptr<const Internal::IonImageBlock> block, Size image) : block_(std::move(block)), image_(image)
  {
  }

  IonImage IonImage::fromData(UInt width, UInt height, std::span<const double> values, std::span<const bool> mask, PeakWindow window)
  {
    const Size n = static_cast<Size>(width) * static_cast<Size>(height);
    if (values.size() != n || mask.size() != n)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "values and mask must have width * height elements",
                                    "width=" + StringUtils::toStr(width) + ", height=" + StringUtils::toStr(height) + ", values="
                                      + StringUtils::toStr(values.size()) + ", mask=" + StringUtils::toStr(mask.size()));
    }
    auto block = std::make_shared<Internal::IonImageBlock>();
    block->width = width;
    block->height = height;
    block->windows = {window};
    block->values.assign(values.begin(), values.end());
    block->mask = std::make_unique<bool[]>(n);
    std::ranges::copy(mask, block->mask.get());
    return IonImage(std::move(block), 0);
  }

  UInt IonImage::getWidth() const
  {
    return block_ ? block_->width : 0;
  }

  UInt IonImage::getHeight() const
  {
    return block_ ? block_->height : 0;
  }

  bool IonImage::hasPixel(UInt x, UInt y) const
  {
    if (x >= getWidth() || y >= getHeight()) return false;
    return getMask()[linearIndex_(x, y)];
  }

  double IonImage::getIntensity(UInt x, UInt y) const
  {
    return getData()[linearIndex_(x, y)];
  }

  PeakWindow IonImage::getWindow() const
  {
    return block_ ? block_->windows[image_] : PeakWindow {};
  }

  std::span<const double> IonImage::getData() const&
  {
    if (! block_) return {};
    const Size n = static_cast<Size>(block_->width) * block_->height;
    return std::span<const double>(block_->values).subspan(image_ * n, n);
  }

  std::span<const bool> IonImage::getMask() const&
  {
    if (! block_) return {};
    return std::span<const bool>(block_->mask.get(), static_cast<Size>(block_->width) * block_->height);
  }

  Size IonImage::linearIndex_(UInt x, UInt y) const
  {
    const UInt width = getWidth();
    if (x >= width || y >= getHeight())
    {
      const Size attempted = static_cast<Size>(y) * static_cast<Size>(width ? width : 1) + static_cast<Size>(x);
      throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, static_cast<SignedSize>(attempted),
                                     static_cast<Size>(width) * getHeight());
    }
    return static_cast<Size>(y) * static_cast<Size>(width) + static_cast<Size>(x);
  }

} // namespace OpenMS
