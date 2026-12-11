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

namespace OpenMS
{

void MSImagingGeometry::setDimensions(UInt width, UInt height)
{
  width_ = width;
  height_ = height;
}

UInt MSImagingGeometry::getWidth() const
{ return width_; }

UInt MSImagingGeometry::getHeight() const
{ return height_; }

  void MSImagingGeometry::setPixelSize(double x, double y, const std::string& unit)
  {
    pixel_size_x_ = x;
    pixel_size_y_ = y;
    pixel_size_unit_ = unit;
  }

double MSImagingGeometry::getPixelSizeX() const
{ return pixel_size_x_; }

double MSImagingGeometry::getPixelSizeY() const
{ return pixel_size_y_; }

  const std::string& MSImagingGeometry::getPixelSizeUnit() const
  {
    return pixel_size_unit_;
  }

  void MSImagingGeometry::addPixel(UInt x, UInt y, Size spectrum_index)
  {
    if (width_ > 0 && height_ > 0 && (x >= width_ || y >= height_))
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                    "Pixel coordinate outside configured geometry bounds",
                                    StringUtils::toStr(x) + "," + StringUtils::toStr(y));
    }

    const UInt64 key = packKey_(x, y);
    if (lookup_.contains(key))
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                    "Duplicate pixel coordinate",
                                    StringUtils::toStr(x) + "," + StringUtils::toStr(y));
    }

  lookup_.emplace(key, pixels_.size());
  pixels_.push_back(Pixel {x, y, spectrum_index});
}

bool MSImagingGeometry::hasPixel(UInt x, UInt y) const
{ return lookup_.contains(packKey_(x, y)); }

  Size MSImagingGeometry::getSpectrumIndex(UInt x, UInt y) const
  {
    auto it = lookup_.find(packKey_(x, y));
    if (it == lookup_.end())
    {
      throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                       StringUtils::toStr(x) + "," + StringUtils::toStr(y));
    }
    return pixels_[it->second].spectrum_index;
  }

const std::vector<MSImagingGeometry::Pixel>& MSImagingGeometry::getPixels() const
{ return pixels_; }

Size MSImagingGeometry::getNumberOfPixels() const
{ return pixels_.size(); }

Size MSImagingGeometry::getNumberOfRegions() const
{ return regions_.size(); }

Size MSImagingGeometry::regionOf(UInt x, UInt y) const
{
  if (! hasPixel(x, y)) return NO_REGION;
  const auto& regions = getRegions();
  for (const auto& region : regions)
  {
    if (region.contains(x, y)) return region.getId();
  }
  return NO_REGION;
}

std::vector<Size> MSImagingGeometry::getRegionPixels(Size id) const
{
  std::vector<Size> result;
  const auto& region = getRegion(id);
  const auto& pixels = getPixels();
  for (Size i = 0; i < pixels.size(); ++i)
  {
    if (region.contains(pixels[i].x, pixels[i].y)) { result.push_back(i); }
  }
  return result;
}

std::vector<Size> MSImagingGeometry::getRegionSpectrumIndices(Size id) const
{
  std::vector<Size> result;
  const auto& region = getRegion(id);
  const auto& pixels = getPixels();
  for (const auto& pixel : pixels)
  {
    if (region.contains(pixel.x, pixel.y)) { result.push_back(pixel.spectrum_index); }
  }
  return result;
}

const std::vector<MSImagingRegion>& MSImagingGeometry::getRegions() const
{ return regions_; }

const MSImagingRegion& MSImagingGeometry::getRegion(Size id) const
{
  auto it = region_id_to_index_.find(id);
  if (it == region_id_to_index_.end()) { throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, StringUtils::toStr(id)); }
  return regions_[it->second];
}

void MSImagingGeometry::clearRegions()
{
  regions_.clear();
  region_id_to_index_.clear();
}

void MSImagingGeometry::clear()
{
  width_ = 0;
  height_ = 0;
  pixel_size_x_ = -1.0;
  pixel_size_y_ = -1.0;
  pixel_size_unit_ = "unknown";
  pixels_.clear();
  lookup_.clear();
  file_origin_x_ = 1;
  file_origin_y_ = 1;
  z_plane_ = 1;
  clearRegions();
}

void MSImagingGeometry::addRegion(const MSImagingRegion& region)
{
  if (region.getId() == NO_REGION)
  {
    throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "NO_REGION sentinel is not a valid region id", StringUtils::toStr(NO_REGION));
  }
  if (region_id_to_index_.contains(region.getId()))
  {
    throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Duplicate region ID", StringUtils::toStr(region.getId()));
  }
  if (std::any_of(regions_.begin(), regions_.end(), [&region](const MSImagingRegion& existing) -> bool {return existing.intersects(region);}))
  {
    throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Regions must be disjoint", StringUtils::toStr(region.getId()));
  }
  region_id_to_index_[region.getId()] = regions_.size();
  regions_.push_back(region);
}

void MSImagingGeometry::removeRegion(Size id)
{
  auto it = region_id_to_index_.find(id);
  if (it == region_id_to_index_.end()) { throw Exception::ElementNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, StringUtils::toStr(id)); }
  const Size region_index = it->second;
  regions_.erase(std::next(regions_.begin(), static_cast<ptrdiff_t>(region_index)));
  region_id_to_index_.clear();
  for (Size i = 0; i < regions_.size(); ++i)
  {
    region_id_to_index_[regions_[i].getId()] = i;
  }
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
  for (const auto& r : records)
  {
    if (r.coord.z != z)
    {
      several_planes = true;
      continue;
    }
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
  geometry.width_ = static_cast<UInt>(static_cast<Int64>(max_x) - min_x + 1);
  geometry.height_ = static_cast<UInt>(static_cast<Int64>(max_y) - min_y + 1);
  geometry.file_origin_x_ = min_x;
  geometry.file_origin_y_ = min_y;
  geometry.z_plane_ = z;

  bool duplicates = false;
  for (const auto& r : records)
  {
    if (r.filtered || r.coord.z != z) continue;
    const UInt x = static_cast<UInt>(static_cast<Int64>(r.coord.x) - min_x);
    const UInt y = static_cast<UInt>(static_cast<Int64>(r.coord.y) - min_y);
    if (! geometry.lookup_.emplace(packKey_(x, y), geometry.pixels_.size()).second)
    {
      duplicates = true; // the first spectrum at a coordinate keeps the pixel
      continue;
    }
    geometry.pixels_.push_back(Pixel {x, y, r.spectrum_index.value()});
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
    for (const auto& p : pixels)
    {
      geometry.width_ = std::max(geometry.width_, p.x + 1);
      geometry.height_ = std::max(geometry.height_, p.y + 1);
    }
  }

  std::vector<Pixel> sorted(pixels.begin(), pixels.end());
  std::ranges::sort(sorted, {}, &Pixel::spectrum_index);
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
                                    StringUtils::toStr(p.spectrum_index));
    }
    if (! geometry.lookup_.emplace(packKey_(p.x, p.y), i).second)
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
  const auto it = lookup_.find(packKey_(pixel.x, pixel.y));
  if (it == lookup_.end()) return std::nullopt;
  return SpectrumIndex(pixels_[it->second].spectrum_index);
}

std::optional<PixelCoord> MSImagingGeometry::getPixelOfSpectrum(SpectrumIndex spectrum_index) const noexcept
{
  // ponytail: linear scan, since a geometry made with addPixel() is in insertion order; the dense raster of step 3 replaces it
  const auto it = std::ranges::find(pixels_, spectrum_index.value(), &Pixel::spectrum_index);
  if (it == pixels_.end()) return std::nullopt;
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

UInt64 MSImagingGeometry::packKey_(UInt x, UInt y)
{ return (static_cast<UInt64>(y) << 32) | static_cast<UInt64>(x); }

constexpr Size MSImagingGeometry::NO_REGION; // define const out of line for nanobind compat

} // namespace OpenMS
