// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/IMAGING/IonImage.h>
#include <OpenMS/IMAGING/MSImagingTypes.h>

#include <memory>
#include <span>
#include <vector>

namespace OpenMS
{
  class IMSImagingExperiment;
  class MSImagingRegion;

  /**
    @brief Ion images of one raster: one block of shape (n, h, w) and one mask of shape (h, w).

    The block is reference-counted: an image taken with image() shares it and stays valid after
    the stack is destroyed. Image @p i is at offset i * h * w of getData(), each image row-major
    (index y * w + x). The mask is true at the acquired cells and is the same for every image.
    Returned by extractIonImages().
  */
  class OPENMS_DLLAPI IonImageStack final
  {
  public:
    /**
      @brief Allocates a zeroed block of n x @p height x @p width values and an all-false mask.
      @param[in] width   Number of columns.
      @param[in] height  Number of rows.
      @param[in] windows One window per image (moved in); n is its size.
      @throws Exception::OutOfMemory if n * @p height * @p width is not representable as Size.
      @throws std::bad_alloc, std::length_error if the allocation fails (as std::vector and std::make_unique throw them).
    */
    IonImageStack(UInt width, UInt height, std::vector<PeakWindow> windows);

    /// @brief Shares the block. There are no move operations: a move copies, so the source stays valid.
    IonImageStack(const IonImageStack&) = default;
    IonImageStack& operator=(const IonImageStack&) = default;
    ~IonImageStack() = default;

    /// @brief Number of images.
    /// @return n.
    Size size() const;

    /// @brief Image width.
    /// @return Number of columns.
    UInt getWidth() const;

    /// @brief Image height.
    /// @return Number of rows.
    UInt getHeight() const;

    /// @brief The window of each image; cannot be called on a temporary stack.
    /// @return One window per image.
    std::span<const PeakWindow> getWindows() const&;
    std::span<const PeakWindow> getWindows() const&& = delete;

    /**
      @brief Image @p i; it shares the block.
      @param[in] i Image number.
      @return The image.
      @throws Exception::IndexOverflow if @p i is not below size().
    */
    IonImage image(Size i) const;

    /// @brief The whole block, n * h * w values; cannot be called on a temporary stack.
    /// @return A span into the block.
    std::span<const double> getData() const&;
    std::span<const double> getData() const&& = delete;

    /// @brief The mask, h * w values, true at the acquired cells; cannot be called on a temporary stack.
    /// @return A span into the block.
    std::span<const bool> getMask() const&;
    std::span<const bool> getMask() const&& = delete;

  private:
    friend OPENMS_DLLAPI IonImage extractIonImage(const IMSImagingExperiment& experiment, PeakWindow window);
    friend OPENMS_DLLAPI IonImage extractIonImage(const IMSImagingExperiment& experiment, const MSImagingRegion& region, PeakWindow window);
    friend OPENMS_DLLAPI IonImageStack extractIonImages(const IMSImagingExperiment& experiment, std::span<const PeakWindow> windows);
    friend OPENMS_DLLAPI IonImageStack extractIonImages(const IMSImagingExperiment& experiment, const MSImagingRegion& region,
                                                        std::span<const PeakWindow> windows);

    std::shared_ptr<Internal::IonImageBlock> block_;
  };
} // namespace OpenMS
