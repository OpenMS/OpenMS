// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

#include <OpenMS/IMAGING/IMSImagingExperiment.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/IMAGING/SumWindows.h>

namespace OpenMS
{
  namespace
  {
    /// Throws InvalidValue if the geometry index @p k is not below @p n_spectra: the interface precondition is broken.
    void checkGeometryIndex(SpectrumIndex k, Size n_spectra, const char* function)
    {
      if (k.value() >= n_spectra)
      {
        throw Exception::InvalidValue(__FILE__, __LINE__, function,
                                      "Geometry spectrum index is not below the number of spectra " + StringUtils::toStr(n_spectra),
                                      StringUtils::toStr(k.value()));
      }
    }
  } // namespace

  MSSpectrum IMSImagingExperiment::getSpectrum(SpectrumIndex k) const
  {
    const Size n = getNrSpectra();
    if (k.value() >= n)
    {
      throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, static_cast<SignedSize>(k.value()), n);
    }
    return getSpectrum_(k);
  }

  std::optional<MSSpectrum> IMSImagingExperiment::getSpectrum(PixelCoord pixel) const
  {
    const MSImagingGeometry& geometry = getGeometry();
    if (pixel.x >= geometry.getWidth())
    {
      throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, static_cast<SignedSize>(pixel.x), geometry.getWidth());
    }
    if (pixel.y >= geometry.getHeight())
    {
      throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, static_cast<SignedSize>(pixel.y), geometry.getHeight());
    }
    const std::optional<SpectrumIndex> k = geometry.find(pixel);
    if (! k) return std::nullopt;
    checkGeometryIndex(*k, getNrSpectra(), OPENMS_PRETTY_FUNCTION);
    return getSpectrum_(*k);
  }

  SpectrumCursor IMSImagingExperiment::openCursor(SpectrumContent content) const&
  {
    return SpectrumCursor(makeCursorBackend_(content), getNrSpectra());
  }

  SpectrumRange IMSImagingExperiment::spectra(SpectrumContent content) const&
  {
    return SpectrumRange(openCursor(content));
  }

  std::vector<SpectrumIndex> IMSImagingExperiment::getSpectrumIndices(const MSImagingRegion& region) const
  {
    const MSImagingGeometry& geometry = getGeometry();
    const std::optional<RasterStamp> stamp = region.getRasterStamp();
    if (stamp && ! (*stamp == geometry.getRasterStamp()))
    {
      const RasterStamp r = geometry.getRasterStamp();
      const auto str = [](const RasterStamp& s)
      {
        return StringUtils::toStr(s.width) + " x " + StringUtils::toStr(s.height) + ", origin (" + StringUtils::toStr(s.origin_x) + ", "
               + StringUtils::toStr(s.origin_y) + "), z " + StringUtils::toStr(s.z);
      };
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                    "The region was made for another raster than the experiment's (" + str(r) + ")", str(*stamp));
    }
    const Size n = getNrSpectra();
    std::vector<SpectrumIndex> result;
    for (const MSImagingGeometry::Pixel& p : geometry.getPixels())
    {
      if (! region.contains(p.x, p.y)) continue;
      checkGeometryIndex(p.spectrum_index, n, OPENMS_PRETTY_FUNCTION);
      result.push_back(p.spectrum_index);
    }
    return result;
  }

  void IMSImagingExperiment::sumWindows(std::span<const SpectrumIndex> spectra, std::span<const Size> rows, std::span<const PeakWindow> windows,
                                        std::span<double> out) const
  {
    Internal::checkSumWindowsArguments(getNrSpectra(), spectra, rows, windows, out);
    if (windows.empty()) return;
    sumWindows_(spectra, rows, windows, out);
  }

  void IMSImagingExperiment::sumWindows_(std::span<const SpectrumIndex> spectra, std::span<const Size> rows, std::span<const PeakWindow> windows,
                                         std::span<double> out) const
  {
    const std::unique_ptr<SpectrumCursor::Backend> backend = makeCursorBackend_(Internal::contentForWindows(windows));
    if (! backend)
    {
      throw Exception::NullPointer(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION);
    }
    Internal::sumWindowsDefault(*backend, spectra, rows, windows, out);
  }

  void validate(const IMSImagingExperiment& experiment)
  {
    const MSImagingGeometry& geometry = experiment.getGeometry();
    const Size n = experiment.getNrSpectra();
    for (const MSImagingGeometry::Pixel& p : geometry.getPixels())
    {
      checkGeometryIndex(p.spectrum_index, n, OPENMS_PRETTY_FUNCTION);
    }
    // both lists are in ascending spectrum index
    const std::vector<CoordinateRecord> records = experiment.getCoordinates();
    auto record = records.begin();
    for (const MSImagingGeometry::Pixel& p : geometry.getPixels())
    {
      while (record != records.end() && record->spectrum_index < p.spectrum_index) ++record;
      if (record == records.end()) break;
      if (record->spectrum_index != p.spectrum_index) continue; // no coordinate record: skipped
      const FileCoord pixel_coord = geometry.toFile(PixelCoord {p.x, p.y});
      const FileCoord& c = record->coord;
      if (pixel_coord.x != c.x || pixel_coord.y != c.y || pixel_coord.z != c.z)
      {
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                      "the file coordinate of the pixel of spectrum " + StringUtils::toStr(p.spectrum_index.value()) + " is ("
                                        + StringUtils::toStr(pixel_coord.x) + ", " + StringUtils::toStr(pixel_coord.y) + ", "
                                        + StringUtils::toStr(pixel_coord.z) + "); the quoted value is what its coordinate record says",
                                      "(" + StringUtils::toStr(c.x) + ", " + StringUtils::toStr(c.y) + ", " + StringUtils::toStr(c.z) + ")");
      }
    }
  }
} // namespace OpenMS
