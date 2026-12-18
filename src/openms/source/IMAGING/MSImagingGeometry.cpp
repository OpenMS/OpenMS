// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg, Patrick Boschmann $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/IMAGING/MSImagingGeometry.h>
#include <algorithm>
#include <tuple>
#include <utility>

namespace OpenMS
{

UInt MSImagingGeometry::getWidth() const
{ return width_; }

UInt MSImagingGeometry::getHeight() const
{ return height_; }

double MSImagingGeometry::getPixelSizeX() const
{ return pixel_size_x_; }

double MSImagingGeometry::getPixelSizeY() const
{ return pixel_size_y_; }

const std::string& MSImagingGeometry::getPixelSizeUnit() const
{ return pixel_size_unit_; }

std::span<const MSImagingGeometry::Pixel> MSImagingGeometry::getPixels() const noexcept
{ return pixels_; }

Size MSImagingGeometry::getNumberOfPixels() const
{ return pixels_.size(); }

void MSImagingGeometry::allocateRaster_(Size n_pixels)
{
  // in Size (64 bits), so that width * height cannot wrap
  const Size cells = static_cast<Size>(width_) * static_cast<Size>(height_);
  if (cells > SPARSE_MIN_CELLS_ && n_pixels * SPARSE_CELLS_PER_PIXEL_ < cells) // n_pixels counts records in memory, so the product cannot wrap
  {
    sparse_raster_.reserve(n_pixels);
    return;
  }
  raster_.assign(cells, NO_PIXEL_);
}

bool MSImagingGeometry::setCell_(Size cell, Size spectrum_index)
{
  if (raster_.empty()) return sparse_raster_.try_emplace(cell, spectrum_index).second;
  if (raster_[cell] != NO_PIXEL_) return false;
  raster_[cell] = spectrum_index;
  return true;
}

MSImagingGeometry MSImagingGeometry::fromCoordinates(std::span<const CoordinateRecord> records, const BuildOptions& options)
{
  for (Size i = 1; i < records.size(); ++i)
  {
    if (records[i].spectrum_index <= records[i - 1].spectrum_index)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                    "Coordinate records are not in strictly ascending spectrum index",
                                    StringUtils::toStr(records[i].spectrum_index.value()));
    }
  }
  // the records are in ascending spectrum index, so only the last one can carry the marker
  if (! records.empty() && records.back().spectrum_index.value() == NO_PIXEL_)
  {
    throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Spectrum index is reserved for a raster cell without a pixel",
                                  StringUtils::toStr(NO_PIXEL_));
  }

  MSImagingGeometry geometry;
  geometry.pixel_size_x_ = options.pixel_size.x;
  geometry.pixel_size_y_ = options.pixel_size.y;
  geometry.pixel_size_unit_ = options.pixel_size.unit;
  if (records.empty()) return geometry;

  // the lowest z plane is mapped; every record of it, filtered or not, counts for the raster extent
  const Int z = std::ranges::min(records, {}, [](const CoordinateRecord& r) { return r.coord.z; }).coord.z;
  Int min_x = std::numeric_limits<Int>::max();
  Int min_y = std::numeric_limits<Int>::max();
  Int max_x = std::numeric_limits<Int>::min();
  Int max_y = std::numeric_limits<Int>::min();
  bool several_planes = false;
  Size n_pixels = 0; // an upper bound: a duplicate coordinate is counted
  for (const auto& r : records)
  {
    if (r.coord.z != z)
    {
      several_planes = true;
      continue;
    }
    if (! r.filtered) ++n_pixels;
    min_x = std::min(min_x, r.coord.x);
    min_y = std::min(min_y, r.coord.y);
    max_x = std::max(max_x, r.coord.x);
    max_y = std::max(max_y, r.coord.y);
  }
  if (several_planes)
  {
    OPENMS_LOG_WARN << "Imaging coordinates span more than one z plane; mapping plane z = " << z
                    << ", spectra of the other planes get no pixel." << std::endl;
  }
  // the extent max - min + 1 reaches 2^32 for INT_MIN and INT_MAX on one axis; origin + extent - 1 is max, an Int
  const auto extent = [](const char* axis, Int min, Int max) -> UInt
  {
    const Int64 size = static_cast<Int64>(max) - min + 1;
    if (size > std::numeric_limits<UInt>::max())
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                    std::string("Raster extent along ") + axis + " is not representable as UInt",
                                    std::string(axis) + " from " + StringUtils::toStr(min) + " to " + StringUtils::toStr(max));
    }
    return static_cast<UInt>(size);
  };
  geometry.width_ = extent("x", min_x, max_x);
  geometry.height_ = extent("y", min_y, max_y);
  geometry.file_origin_x_ = min_x;
  geometry.file_origin_y_ = min_y;
  geometry.z_plane_ = z;

  geometry.allocateRaster_(n_pixels);
  bool duplicates = false;
  for (const auto& r : records)
  {
    if (r.filtered || r.coord.z != z) continue;
    const UInt x = static_cast<UInt>(static_cast<Int64>(r.coord.x) - min_x);
    const UInt y = static_cast<UInt>(static_cast<Int64>(r.coord.y) - min_y);
    if (! geometry.setCell_(static_cast<Size>(y) * geometry.width_ + x, r.spectrum_index.value()))
    {
      duplicates = true; // the first spectrum at a coordinate keeps the pixel
      continue;
    }
    geometry.pixels_.push_back(Pixel {x, y, r.spectrum_index}); // records are in ascending spectrum index
  }
  if (duplicates)
  {
    OPENMS_LOG_WARN << "Several spectra share an imaging coordinate; the first of them keeps the pixel, the others get none." << std::endl;
  }
  return geometry;
}

MSImagingGeometry MSImagingGeometry::fromPixels(std::span<const Pixel> pixels, const PixelSize& pixel_size,
                                                std::optional<PixelCoord> raster_size, FileCoord file_origin)
{
  MSImagingGeometry geometry;
  geometry.pixel_size_x_ = pixel_size.x;
  geometry.pixel_size_y_ = pixel_size.y;
  geometry.pixel_size_unit_ = pixel_size.unit;
  geometry.file_origin_x_ = file_origin.x;
  geometry.file_origin_y_ = file_origin.y;
  geometry.z_plane_ = file_origin.z;
  if (raster_size)
  {
    geometry.width_ = raster_size->x;
    geometry.height_ = raster_size->y;
  }
  else
  {
    Int64 width = 0; // in 64 bits, so that x + 1 cannot wrap
    Int64 height = 0;
    for (const auto& p : pixels)
    {
      width = std::max(width, static_cast<Int64>(p.x) + 1);
      height = std::max(height, static_cast<Int64>(p.y) + 1);
    }
    for (const auto& [axis, size] : {std::pair {"x", width}, std::pair {"y", height}})
    {
      if (size > std::numeric_limits<UInt>::max())
      {
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                      std::string("Raster extent along ") + axis + " is not representable as UInt",
                                      std::string(axis) + " extent " + StringUtils::toStr(size));
      }
    }
    geometry.width_ = static_cast<UInt>(width);
    geometry.height_ = static_cast<UInt>(height);
  }
  // toFile() of every cell must be an Int
  for (const auto& [axis, origin, size] : {std::tuple {"x", file_origin.x, geometry.width_}, std::tuple {"y", file_origin.y, geometry.height_}})
  {
    if (size != 0 && static_cast<Int64>(origin) + size - 1 > std::numeric_limits<Int>::max())
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                    std::string("File coordinate of the last raster cell along ") + axis + " is not representable as Int",
                                    std::string(axis) + " origin " + StringUtils::toStr(origin) + ", extent " + StringUtils::toStr(size));
    }
  }

  std::vector<Pixel> sorted(pixels.begin(), pixels.end());
  std::ranges::sort(sorted, {}, &Pixel::spectrum_index);
  if (! sorted.empty() && sorted.back().spectrum_index.value() == NO_PIXEL_)
  {
    throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Spectrum index is reserved for a raster cell without a pixel",
                                  StringUtils::toStr(NO_PIXEL_));
  }
  geometry.allocateRaster_(sorted.size());
  for (Size i = 0; i < sorted.size(); ++i)
  {
    const Pixel& p = sorted[i];
    const std::string position = StringUtils::toStr(p.x) + "," + StringUtils::toStr(p.y);
    if (p.x >= geometry.width_ || p.y >= geometry.height_)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Pixel outside the raster", position);
    }
    if (i > 0 && p.spectrum_index == sorted[i - 1].spectrum_index)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Two pixels with one spectrum",
                                    StringUtils::toStr(p.spectrum_index.value()));
    }
    if (! geometry.setCell_(static_cast<Size>(p.y) * geometry.width_ + p.x, p.spectrum_index.value()))
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Duplicate pixel coordinate", position);
    }
  }
  geometry.pixels_ = std::move(sorted);
  return geometry;
}

MSImagingGeometry MSImagingGeometry::withPixelSize(double x, double y, const std::string& unit) const
{
  MSImagingGeometry geometry(*this);
  geometry.pixel_size_x_ = x;
  geometry.pixel_size_y_ = y;
  geometry.pixel_size_unit_ = unit;
  return geometry;
}

std::optional<SpectrumIndex> MSImagingGeometry::find(PixelCoord pixel) const noexcept
{
  if (pixel.x >= width_ || pixel.y >= height_) return std::nullopt;
  const Size cell = static_cast<Size>(pixel.y) * width_ + pixel.x;
  if (raster_.empty())
  {
    const auto it = sparse_raster_.find(cell);
    if (it == sparse_raster_.end()) return std::nullopt;
    return SpectrumIndex(it->second);
  }
  if (raster_[cell] == NO_PIXEL_) return std::nullopt;
  return SpectrumIndex(raster_[cell]);
}

std::optional<PixelCoord> MSImagingGeometry::getPixelOfSpectrum(SpectrumIndex spectrum_index) const noexcept
{
  // the pixels are in ascending spectrum index
  const auto it = std::ranges::lower_bound(pixels_, spectrum_index, {}, &Pixel::spectrum_index);
  if (it == pixels_.end() || it->spectrum_index != spectrum_index) return std::nullopt;
  return PixelCoord {it->x, it->y};
}

std::optional<PixelCoord> MSImagingGeometry::toPixel(FileCoord coord) const noexcept
{
  if (coord.z != z_plane_) return std::nullopt;
  const Int64 x = static_cast<Int64>(coord.x) - file_origin_x_;
  const Int64 y = static_cast<Int64>(coord.y) - file_origin_y_;
  if (x < 0 || y < 0 || x >= width_ || y >= height_) return std::nullopt;
  return PixelCoord {static_cast<UInt>(x), static_cast<UInt>(y)};
}

FileCoord MSImagingGeometry::toFile(PixelCoord pixel) const noexcept
{
  return FileCoord {static_cast<Int>(static_cast<Int64>(pixel.x) + file_origin_x_),
                    static_cast<Int>(static_cast<Int64>(pixel.y) + file_origin_y_), z_plane_};
}

RasterStamp MSImagingGeometry::getRasterStamp() const noexcept
{
  return RasterStamp {width_, height_, file_origin_x_, file_origin_y_, z_plane_};
}

MSImagingRegion MSImagingGeometry::makeRegion(std::span<const SpectrumIndex> spectra, Size id, const std::string& name) const
{
  std::vector<PixelCoord> cells;
  for (const SpectrumIndex k : spectra)
  {
    if (const auto p = getPixelOfSpectrum(k)) cells.push_back(*p); // a spectrum without a pixel is ignored
  }
  if (cells.empty())
  {
    throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "None of the listed spectra has a pixel",
                                  StringUtils::toStr(spectra.size()) + " spectra listed");
  }
  UInt min_x = std::numeric_limits<UInt>::max();
  UInt min_y = std::numeric_limits<UInt>::max();
  UInt max_x = 0;
  UInt max_y = 0;
  for (const PixelCoord& c : cells)
  {
    min_x = std::min(min_x, c.x);
    min_y = std::min(min_y, c.y);
    max_x = std::max(max_x, c.x);
    max_y = std::max(max_y, c.y);
  }
  const UInt box_width = max_x - min_x + 1; // inside the raster, whose extent is a UInt
  const UInt box_height = max_y - min_y + 1;
  std::vector<bool> mask(static_cast<Size>(box_width) * box_height, false);
  for (const PixelCoord& c : cells)
  {
    mask[static_cast<Size>(c.y - min_y) * box_width + (c.x - min_x)] = true;
  }
  return MSImagingRegion::fromMask(id, name, min_x, min_y, box_width, box_height, std::move(mask), getRasterStamp());
}

} // namespace OpenMS
