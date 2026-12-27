// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

#include <OpenMS/IMAGING/IonImageStack.h>

#include <OpenMS/CONCEPT/Exception.h>

#include <limits>
#include <utility>

namespace OpenMS
{
  IonImageStack::IonImageStack(UInt width, UInt height, std::vector<PeakWindow> windows) : block_(std::make_shared<Internal::IonImageBlock>())
  {
    const Size cells = static_cast<Size>(width) * static_cast<Size>(height); // at most (2^32 - 1)^2 < 2^64
    if (cells != 0 && windows.size() > std::numeric_limits<Size>::max() / cells)
    {
      throw Exception::OutOfMemory(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, std::numeric_limits<Size>::max()); // n * h * w is not a Size
    }
    block_->width = width;
    block_->height = height;
    block_->values.assign(windows.size() * cells, 0.0);
    block_->windows = std::move(windows);
    block_->mask = std::make_unique<bool[]>(cells); // value-initialized: all false
  }

  Size IonImageStack::size() const
  {
    return block_->windows.size();
  }

  UInt IonImageStack::getWidth() const
  {
    return block_->width;
  }

  UInt IonImageStack::getHeight() const
  {
    return block_->height;
  }

  std::span<const PeakWindow> IonImageStack::getWindows() const&
  {
    return block_->windows;
  }

  IonImage IonImageStack::image(Size i) const
  {
    if (i >= size())
    {
      throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, static_cast<SignedSize>(i), size());
    }
    return IonImage(block_, i);
  }

  std::span<const double> IonImageStack::getData() const&
  {
    return block_->values;
  }

  std::span<const bool> IonImageStack::getMask() const&
  {
    return std::span<const bool>(block_->mask.get(), static_cast<Size>(block_->width) * block_->height);
  }
} // namespace OpenMS
