// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg, Patrick Boschmann $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/IMAGING/MSImagingTypes.h>

#include <memory>
#include <span>
#include <vector>

namespace OpenMS
{
  class IonImageStack;

  namespace Internal
  {
    /**
      @brief The memory of an image stack: n images of h x w values and one mask of h x w.

      @p values holds image @p i at offset i * h * w, each row-major (index y * w + x). @p mask is
      true at the acquired cells.
    */
    struct IonImageBlock
    {
      UInt width = 0;
      UInt height = 0;
      std::vector<PeakWindow> windows;
      std::vector<double> values;
      std::unique_ptr<bool[]> mask;
    };
  } // namespace Internal

  /**
    @brief Read-only handle to one image of a reference-counted block, with its window.

    Storage is row-major: index = y * W + x. The image shares ownership of its block, so it
    cannot outlive its memory; an image taken from an IonImageStack keeps the whole block alive.
    The mask is true at the acquired cells. The window the image was extracted with is stored
    with it.

    3D MSI is intentionally not modeled here. Serial-section experiments
    are a stack of independent 2D acquisitions and should be handled as a
    collection of IonImage objects (one per section), matching the OpenMS
    "vector of units" idiom.
  */
  class OPENMS_DLLAPI IonImage final
  {
  public:
    /// @brief An empty 0 x 0 image.
    IonImage() = default;

    /**
      @brief Builds an image from caller data.
      @param[in] width  Number of columns.
      @param[in] height Number of rows.
      @param[in] values Row-major intensities (copied), @p width * @p height elements.
      @param[in] mask   Row-major mask (copied), @p width * @p height elements.
      @param[in] window The window of the image.
      @return The image, the only holder of its block.
      @throws Exception::InvalidValue if @p values or @p mask does not have @p width * @p height elements.
    */
    static IonImage fromData(UInt width, UInt height, std::span<const double> values, std::span<const bool> mask, PeakWindow window);

    /// @brief Image width.
    /// @return Number of columns.
    UInt getWidth() const;

    /// @brief Image height.
    /// @return Number of rows.
    UInt getHeight() const;

    /**
      @brief True if the mask entry of (@p x, @p y) is true: for an image from extractIonImage() or extractIonImages(), the
             cell has a pixel and, for an extraction with a region, lies inside the region; for an image from fromData(), the
             mask entry passed in.
      @param[in] x Column index.
      @param[in] y Row index.
      @return false for out-of-bounds coordinates and for cells whose mask entry is false (no pixel, or outside the region of
              the extraction).
    */
    bool hasPixel(UInt x, UInt y) const;

    /**
      @brief Intensity at (@p x, @p y): the stored value, read without looking at the mask.

      An image from extractIonImage() or extractIonImages() stores 0.0 in every cell whose mask
      entry is false: a cell without a pixel and, for an extraction with a region, a cell outside
      the region. An image from fromData() stores the values passed in. hasPixel() reads the mask.

      @param[in] x Column index.
      @param[in] y Row index.
      @return Stored intensity.
      @throws Exception::IndexOverflow on out-of-bounds access.
    */
    double getIntensity(UInt x, UInt y) const;

    /// @brief The window the image was extracted with.
    /// @return The window; a value-initialized window for the empty image.
    PeakWindow getWindow() const;

    /// @brief Row-major intensities; cannot be called on a temporary image.
    /// @return A span of width * height values into the block.
    std::span<const double> getData() const&;
    std::span<const double> getData() const&& = delete;

    /// @brief Row-major mask (same indexing as getData()), true at the acquired cells; cannot be called on a temporary image.
    /// @return A span of width * height values into the block.
    std::span<const bool> getMask() const&;
    std::span<const bool> getMask() const&& = delete;

  private:
    friend class IonImageStack;

    /// @brief Image number @p image of @p block.
    IonImage(std::shared_ptr<const Internal::IonImageBlock> block, Size image);

    std::shared_ptr<const Internal::IonImageBlock> block_;
    Size image_ = 0;

    Size linearIndex_(UInt x, UInt y) const;
  };

} // namespace OpenMS
