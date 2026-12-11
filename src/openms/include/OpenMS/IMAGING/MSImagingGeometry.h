// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg, Patrick Boschmann $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/IMAGING/MSImagingRegion.h>
#include <OpenMS/IMAGING/MSImagingTypes.h>

#include <cstddef>
#include <limits>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace OpenMS
{
/**
  @brief Pixel grid metadata and (x, y) -> spectrum_index lookup for MSI data.

  An immutable value: it is built with fromCoordinates() or fromPixels() and has no
  mutator besides copy and move. Coordinates are zero-based. The imaging loaders build
  the geometry with fromCoordinates(), which maps the minimum file coordinate of the
  lowest z plane to pixel (0, 0). The lookup is a dense raster of width x height cells.

  3D MSI is intentionally not modeled here. Serial-section experiments
  should be handled as a collection of MSImagingExperiment objects (one
  per section).
*/
class OPENMS_DLLAPI MSImagingGeometry final
{
public:
  /// @brief A pixel in the imaging grid, linked to one spectrum in the experiment.
  struct Pixel
  {
    UInt x = 0;                    ///< Column index (zero-based).
    UInt y = 0;                    ///< Row index (zero-based).
    SpectrumIndex spectrum_index; ///< Index of the spectrum in the experiment.
  };

  /**
    @brief Builds a geometry from the file coordinates of the spectra.

    The only place where file coordinates become raster coordinates. The lowest z plane
    present is mapped, with one warning when the records span more than one plane. Pixel
    (0, 0) is the minimum x and y in that plane, width and height are the bounding box of
    the coordinates in that plane, and y keeps the file's direction. A record flagged
    @p filtered counts for the raster extent but owns no pixel. A second spectrum at an
    occupied coordinate is left out, with one warning. The pixels are stored in ascending
    spectrum index.

    @param[in] records One record per spectrum that has a coordinate.
    @param[in] options The pixel size to record.
    @return The geometry.
    @throws Exception::InvalidValue if the records are not in strictly ascending spectrum index, or if the
            extent of the mapped plane along x or y (maximum - minimum + 1) is not representable as UInt.
  */
  static MSImagingGeometry fromCoordinates(std::span<const CoordinateRecord> records, const BuildOptions& options);

  /**
    @brief Builds a geometry from pixels given in raster coordinates.

    The pixels are stored in ascending spectrum index.

    @param[in] pixels      The pixels, in any order.
    @param[in] pixel_size  The pixel size to record.
    @param[in] raster_size Width (x) and height (y) of the raster; without it, the bounding box of the pixels from (0, 0).
    @param[in] file_origin File coordinate of pixel (0, 0); its z is the z plane.
    @return The geometry.
    @throws Exception::InvalidValue on a duplicate pixel, a pixel outside the raster, or two pixels with one spectrum;
            if the inferred raster extent along x or y is not representable as UInt; or if, along an axis of
            nonzero extent, the file coordinate of the last cell (origin + extent - 1) is not representable as Int.
  */
  static MSImagingGeometry fromPixels(std::span<const Pixel> pixels, const PixelSize& pixel_size,
                                      std::optional<PixelCoord> raster_size = std::nullopt,
                                      FileCoord file_origin = {1, 1, 1});

  /**
    @brief A copy of this geometry with another pixel size.
    @param[in] x    Pixel size along x.
    @param[in] y    Pixel size along y.
    @param[in] unit Length unit, e.g. "micrometer".
    @return The copy.
  */
  MSImagingGeometry withPixelSize(double x, double y, const std::string& unit) const;

  /**
    @brief The spectrum acquired at a raster cell.
    @param[in] pixel Raster cell.
    @return The spectrum index, or nothing for a cell without a pixel or outside the raster.
  */
  std::optional<SpectrumIndex> find(PixelCoord pixel) const noexcept;

  /**
    @brief The raster cell of a spectrum.
    @param[in] spectrum_index Spectrum index.
    @return The cell, or nothing if the spectrum has no pixel.
  */
  std::optional<PixelCoord> getPixelOfSpectrum(SpectrumIndex spectrum_index) const noexcept;

  /**
    @brief The raster cell of a file coordinate.
    @param[in] coord File coordinate.
    @return The cell, or nothing if the coordinate is not in the z plane or outside the raster.
  */
  std::optional<PixelCoord> toPixel(FileCoord coord) const noexcept;

  /**
    @brief The file coordinate of a raster cell, for writing imzML back.
    @param[in] pixel Raster cell. Precondition: the cell is inside the raster, x < getWidth() and y < getHeight(); the builders guarantee that the file coordinate of such a cell fits Int.
    @return The file coordinate, with the z plane of the geometry. For a cell outside the raster the result is unspecified and can wrap.
  */
  FileCoord toFile(PixelCoord pixel) const noexcept;

  /**
    @brief The raster this geometry describes: width, height, file origin and z plane.
    @return The stamp.
  */
  RasterStamp getRasterStamp() const noexcept;

  /// @brief Image width.
  /// @return Number of columns.
  UInt getWidth() const;

  /// @brief Image height.
  /// @return Number of rows.
  UInt getHeight() const;

  /// @brief Physical pixel size along x.
  /// @return Stored x pixel size. -1 if unknown.
  double getPixelSizeX() const;

  /// @brief Physical pixel size along y.
  /// @return Stored y pixel size. -1 if unknown.
  double getPixelSizeY() const;

  /// @brief Unit for the pixel size.
  /// @return Reference to the unit string.
  const std::string& getPixelSizeUnit() const;

  /// @brief The pixels, in ascending spectrum index.
  /// @return A span over the internal pixel list.
  std::span<const Pixel> getPixels() const noexcept;

  /// @brief Total number of pixels with a bound spectrum.
  /// @return Size of the pixel list.
  Size getNumberOfPixels() const;

  /**
    @brief A mask region of the pixels of the listed spectra, stamped with this geometry's raster.

    The region's bounding box is the bounding box of those pixels. A listed spectrum without a
    pixel is ignored, whatever its index, since a geometry does not hold the number of spectra.

    @param[in] spectra The spectra whose pixels form the region.
    @param[in] id      Region identifier.
    @param[in] name    Region name.
    @return The region.
    @throws Exception::InvalidValue if no listed spectrum has a pixel.
  */
  MSImagingRegion makeRegion(std::span<const SpectrumIndex> spectra, Size id = 0, const std::string& name = "") const;

  private:
    /// marks a raster cell without a pixel in raster_
    static constexpr Size NO_PIXEL_ = std::numeric_limits<Size>::max();

    UInt width_ = 0;
    UInt height_ = 0;
    double pixel_size_x_ = -1.0;
    double pixel_size_y_ = -1.0;
    std::string pixel_size_unit_ = "unknown";
    std::vector<Pixel> pixels_; ///< ascending spectrum index
    std::vector<Size> raster_;  ///< width_ * height_ cells, row-major: the spectrum index of the cell's pixel, or NO_PIXEL_
    Int file_origin_x_ = 1; ///< file x coordinate of pixel column 0
    Int file_origin_y_ = 1; ///< file y coordinate of pixel row 0
    Int z_plane_ = 1;       ///< the file's z plane that the raster maps

    /// Allocates raster_ for width_ x height_ cells, all without a pixel.
    void allocateRaster_();
};

namespace Internal
{
  /// The layout MSImagingGeometry::Pixel had with a Size spectrum index; the binding exposes the pixels as a NumPy struct array of it.
  struct PixelWithSizeIndex
  {
    UInt x, y;
    Size spectrum_index;
  };
} // namespace Internal

static_assert(sizeof(MSImagingGeometry::Pixel) == sizeof(Internal::PixelWithSizeIndex)
                && alignof(MSImagingGeometry::Pixel) == alignof(Internal::PixelWithSizeIndex)
                && offsetof(MSImagingGeometry::Pixel, x) == offsetof(Internal::PixelWithSizeIndex, x)
                && offsetof(MSImagingGeometry::Pixel, y) == offsetof(Internal::PixelWithSizeIndex, y)
                && offsetof(MSImagingGeometry::Pixel, spectrum_index) == offsetof(Internal::PixelWithSizeIndex, spectrum_index),
              "MSImagingGeometry::Pixel must keep the size and field offsets it has with a Size spectrum index");

} // namespace OpenMS
