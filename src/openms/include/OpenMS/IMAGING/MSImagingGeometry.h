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

#include <limits>
#include <optional>
#include <span>
#include <unordered_map>
#include <vector>

namespace OpenMS
{
/**
  @brief Pixel grid metadata and (x, y) -> spectrum_index lookup for MSI data.

  Coordinates are zero-based. The imaging loaders build the geometry with
  fromCoordinates(), which maps the minimum file coordinate of the lowest z plane
  to pixel (0, 0).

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
    UInt x = 0;              ///< Column index (zero-based).
    UInt y = 0;              ///< Row index (zero-based).
    Size spectrum_index = 0; ///< Index into the bound MSExperiment.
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

  /**
    @brief Sets the image dimensions.
    @param[in] width  Number of columns.
    @param[in] height Number of rows.
  */
  void setDimensions(UInt width, UInt height);

  /// @brief Image width.
  /// @return Number of columns.
  UInt getWidth() const;

  /// @brief Image height.
  /// @return Number of rows.
  UInt getHeight() const;

    /**
      @brief Records the physical pixel size and its unit.
      @param[in] x    Pixel size along x.
      @param[in] y    Pixel size along y.
      @param[in] unit Length unit, e.g. "micrometer".
    */
    void setPixelSize(double x, double y, const std::string& unit);

  /// @brief Physical pixel size along x.
  /// @return Stored x pixel size. -1 if unknown.
  double getPixelSizeX() const;

  /// @brief Physical pixel size along y.
  /// @return Stored y pixel size. -1 if unknown.
  double getPixelSizeY() const;

    /// @brief Unit for the pixel size.
    /// @return Reference to the unit string.
    const std::string& getPixelSizeUnit() const;

  /**
    @brief Adds a pixel at (@p x, @p y) bound to @p spectrum_index.
    @param[in] x              Column index (zero-based).
    @param[in] y              Row index (zero-based).
    @param[in] spectrum_index Index into the bound MSExperiment.
    @throws Exception::InvalidValue on duplicate coordinates, or if
            dimensions have been set and (@p x, @p y) is outside
            [0, width) x [0, height).
  */
  void addPixel(UInt x, UInt y, Size spectrum_index);

  /**
    @brief Tests pixel presence at (@p x, @p y).
    @param[in] x Column index.
    @param[in] y Row index.
    @return true if a pixel was inserted at that coordinate.
  */
  bool hasPixel(UInt x, UInt y) const;

  /**
    @brief Looks up the spectrum index at (@p x, @p y).
    @param[in] x Column index.
    @param[in] y Row index.
    @return spectrum_index recorded for that pixel.
    @throws Exception::ElementNotFound if no pixel exists at that coordinate.
  */
  Size getSpectrumIndex(UInt x, UInt y) const;

  /// @brief Pixels in ascending spectrum index for a geometry made by fromCoordinates() or
  /// fromPixels(); in insertion order for a geometry filled with the setters.
  /// @return Reference to the internal pixel list.
  const std::vector<Pixel>& getPixels() const;

  /// @brief Total number of pixels with a bound spectrum.
  /// @return Size of the pixel list.
  Size getNumberOfPixels() const;

  /// @brief Resets all state (dimensions, pixel size, pixels, lookup, regions).
  void clear();

  /// @brief Sentinel returned by regionOf() when a coordinate belongs to no region.
  static constexpr Size NO_REGION = std::numeric_limits<Size>::max();

  /**
    @brief Adds a region to the geometry as a decoupled overlay.

    Membership of acquired pixels in the region is derived on demand via
    MSImagingRegion::contains(); no per-pixel region state is stored.

    @param[in] region Region footprint to add (copied in).
    @throws Exception::InvalidValue if the id equals NO_REGION, the id is
            already present, or the footprint geometrically overlaps an
            existing region.
  */
  void addRegion(const MSImagingRegion& region);

  /**
    @brief Removes the region with the given id.
    @param[in] id Region id to remove.
    @throws Exception::ElementNotFound if no region with that id exists.
  */
  void removeRegion(Size id);

  /// @brief Removes all regions; acquired pixels are left untouched.
  void clearRegions();

  /// @brief All regions in insertion order.
  /// @return Reference to the internal region list.
  const std::vector<MSImagingRegion>& getRegions() const;

  /**
    @brief Returns the region with the given id.
    @param[in] id Region id to look up.
    @return Reference to the stored region.
    @throws Exception::ElementNotFound if no region with that id exists.
  */
  const MSImagingRegion& getRegion(Size id) const;

  /// @brief Number of regions in the overlay.
  /// @return Size of the region list.
  Size getNumberOfRegions() const;

  /**
    @brief Returns the id of the region owning the acquired pixel at (@p x, @p y).
    @param[in] x Column index.
    @param[in] y Row index.
    @return The owning region's id, or NO_REGION if (@p x, @p y) is not an
            acquired pixel or belongs to no region.
  */
  Size regionOf(UInt x, UInt y) const;

  /**
    @brief Acquired pixels belonging to a region, as indices into getPixels().
    @param[in] id Region id.
    @return Positions in getPixels() of the member pixels (use to index getPixels()).
    @throws Exception::ElementNotFound if no region with that id exists.
  */
  std::vector<Size> getRegionPixels(Size id) const;

  /**
    @brief Spectrum indices of the acquired pixels belonging to a region.
    @param[in] id Region id.
    @return The spectrum_index values of the member pixels (use to index the bound MSExperiment).
    @throws Exception::ElementNotFound if no region with that id exists.
  */
  std::vector<Size> getRegionSpectrumIndices(Size id) const;

  private:
    UInt width_ = 0;
    UInt height_ = 0;
    double pixel_size_x_ = -1.0;
    double pixel_size_y_ = -1.0;
    std::string pixel_size_unit_ = "unknown";
    std::vector<Pixel> pixels_;
    std::unordered_map<UInt64, Size> lookup_;
    Int file_origin_x_ = 1; ///< file x coordinate of pixel column 0
    Int file_origin_y_ = 1; ///< file y coordinate of pixel row 0
    Int z_plane_ = 1;       ///< the file's z plane that the raster maps

  static UInt64 packKey_(UInt x, UInt y);
  std::vector<MSImagingRegion> regions_;
  std::unordered_map<Size, Size> region_id_to_index_;
};

} // namespace OpenMS
