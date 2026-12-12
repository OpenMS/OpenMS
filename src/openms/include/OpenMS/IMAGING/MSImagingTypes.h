// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Types.h>

#include <compare>
#include <cstddef>
#include <string>
#include <type_traits>

namespace OpenMS
{
  /**
    @brief Index of a spectrum in an imaging experiment.

    A wrapper around Size that keeps spectrum indices apart from other integers at
    compile time: it is constructed explicitly from a Size and read back with value().
    There is no implicit conversion in either direction. Default-constructed, it is 0.
  */
  struct SpectrumIndex
  {
    constexpr SpectrumIndex() = default;

    /// @brief Constructs the index @p value.
    explicit constexpr SpectrumIndex(Size value) noexcept : value_(value) {}

    /// @brief The index as a Size.
    constexpr Size value() const noexcept { return value_; }

    constexpr auto operator<=>(const SpectrumIndex&) const = default;

    /// @brief Moves to the next index.
    constexpr SpectrumIndex& operator++() noexcept
    {
      ++value_;
      return *this;
    }

    /// @brief The index @p offset positions away. Precondition: value() + offset is not negative; the result is not checked.
    constexpr SpectrumIndex operator+(std::ptrdiff_t offset) const noexcept
    {
      return SpectrumIndex(value_ + static_cast<Size>(offset));
    }

    /// @brief The signed distance from @p other to this index. Exact when the true difference fits std::ptrdiff_t; otherwise it wraps modulo 2^64.
    constexpr std::ptrdiff_t operator-(SpectrumIndex other) const noexcept
    {
      return static_cast<std::ptrdiff_t>(value_ - other.value_);
    }

  private:
    Size value_ = 0;
  };

  static_assert(sizeof(SpectrumIndex) == sizeof(Size) && alignof(SpectrumIndex) == alignof(Size)
                  && std::is_trivially_copyable_v<SpectrumIndex>,
                "SpectrumIndex must have the size and alignment of Size and be trivially copyable");

  /// @brief A raster cell, 0-based.
  struct PixelCoord
  {
    UInt x, y;
  };

  /// @brief A coordinate as the file declares it.
  struct FileCoord
  {
    Int x, y, z;
  };

  /// @brief The file coordinate of one spectrum that has a coordinate.
  struct CoordinateRecord
  {
    FileCoord coord;
    SpectrumIndex spectrum_index;
    bool filtered = false; ///< emptied by a load option: counts for the raster extent, owns no pixel
  };

  /// @brief Physical pixel size per axis with its unit; -1 and "unknown" when the file states none.
  struct PixelSize
  {
    double x = -1.0;
    double y = -1.0;
    std::string unit = "unknown";
  };

  /// @brief Options of MSImagingGeometry::fromCoordinates.
  struct BuildOptions
  {
    PixelSize pixel_size;
  };

  /// @brief The raster a region was made for: size, file origin and z plane.
  struct RasterStamp
  {
    UInt width, height;
    Int origin_x, origin_y, z;
    bool operator==(const RasterStamp&) const = default;
  };
} // namespace OpenMS
