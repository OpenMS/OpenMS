// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg, Patrick Boschmann $
// --------------------------------------------------------------------------

#include <OpenMS/IMAGING/MSImagingExperiment.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/IMAGING/IonImageExtraction.h>
#include <OpenMS/IMAGING/MSImagingKeys.h>
#include <OpenMS/IMAGING/SumWindows.h>

#include <limits>
#include <utility>

namespace OpenMS
{

namespace
{
  /// The coordinate key @p key of spectrum @p i; throws ConversionError for a non-integer value, InvalidValue outside the range of Int.
  Int coordinateKey(const MSSpectrum& s, Size i, const std::string& key)
  {
    const Int64 value = static_cast<Int64>(s.getMetaValue(key));
    if (value < std::numeric_limits<Int>::min() || value > std::numeric_limits<Int>::max())
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                    "The coordinate key " + key + " of spectrum " + StringUtils::toStr(i) + " is outside the range of a 32-bit integer",
                                    StringUtils::toStr(value));
    }
    return static_cast<Int>(value);
  }

  /// The coordinate records of the spectra of @p exp, read from the coordinate keys.
  std::vector<CoordinateRecord> coordinatesOf(const MSExperiment& exp)
  {
    std::vector<CoordinateRecord> records;
    for (Size i = 0; i < exp.getNrSpectra(); ++i)
    {
      const MSSpectrum& s = exp[i];
      if (! s.metaValueExists(MSImagingKeys::COORDINATE_X) || ! s.metaValueExists(MSImagingKeys::COORDINATE_Y)) continue;
      const Int z = s.metaValueExists(MSImagingKeys::COORDINATE_Z) ? coordinateKey(s, i, MSImagingKeys::COORDINATE_Z) : 1;
      records.push_back(CoordinateRecord {FileCoord {coordinateKey(s, i, MSImagingKeys::COORDINATE_X), coordinateKey(s, i, MSImagingKeys::COORDINATE_Y), z},
                                          SpectrumIndex(i), s.metaValueExists(MSImagingKeys::FILTERED_BY_LOAD_OPTION)});
    }
    return records;
  }

  /// The geometry of @p exp built from its coordinate keys, with the pixel size of its imzml:pixel_size_* meta values.
  MSImagingGeometry geometryOf(const MSExperiment& exp)
  {
    PixelSize pixel_size;
    // each axis separately: a missing meta value is an unknown axis (-1)
    if (exp.metaValueExists("imzml:pixel_size_x") || exp.metaValueExists("imzml:pixel_size_y"))
    {
      pixel_size.x = static_cast<double>(exp.getMetaValue("imzml:pixel_size_x", -1.0));
      pixel_size.y = static_cast<double>(exp.getMetaValue("imzml:pixel_size_y", -1.0));
      if (exp.metaValueExists("imzml:pixel_size_unit"))
      {
        pixel_size.unit = exp.getMetaValue("imzml:pixel_size_unit").toString();
      }
      else
      {
        OPENMS_LOG_WARN << "imzML: pixel size without imzml:pixel_size_unit; assuming micrometer." << std::endl;
        pixel_size.unit = "micrometer";
      }
    }
    return MSImagingGeometry::fromCoordinates(coordinatesOf(exp), BuildOptions {pixel_size});
  }

  /// Throws InvalidValue if a spectrum index of @p geometry is not below @p n_spectra.
  void checkIndexRange(const MSImagingGeometry& geometry, Size n_spectra, const char* function)
  {
    for (const MSImagingGeometry::Pixel& p : geometry.getPixels())
    {
      if (p.spectrum_index.value() >= n_spectra)
      {
        throw Exception::InvalidValue(__FILE__, __LINE__, function,
                                      "Geometry spectrum index is not below the number of spectra " + StringUtils::toStr(n_spectra),
                                      StringUtils::toStr(p.spectrum_index.value()));
      }
    }
  }

  /// Writes the file coordinate @p c onto @p s.
  void setCoordinateKeys(MSSpectrum& s, const FileCoord& c)
  {
    s.setMetaValue(MSImagingKeys::COORDINATE_X, c.x);
    s.setMetaValue(MSImagingKeys::COORDINATE_Y, c.y);
    s.setMetaValue(MSImagingKeys::COORDINATE_Z, c.z);
  }

  /// One shared empty 0 x 0 geometry, for default-constructed and moved-from experiments; copying it cannot throw.
  /// No call allocates (an empty geometry holds empty vectors and a short string), so a noexcept move can call it.
  const std::shared_ptr<const MSImagingGeometry>& emptyGeometry()
  {
    static const MSImagingGeometry geometry;
    static const std::shared_ptr<const MSImagingGeometry> empty(std::shared_ptr<const MSImagingGeometry>(), &geometry); // no control block
    return empty;
  }

  /// A cursor backend that returns references into the stored spectra.
  class InMemoryBackend final : public SpectrumCursor::Backend
  {
  public:
    explicit InMemoryBackend(const MSExperiment& exp) : exp_(exp) {}
    const MSSpectrum& read(SpectrumIndex k) override { return exp_[k.value()]; }

  private:
    const MSExperiment& exp_;
  };
} // namespace

MSImagingExperiment::MSImagingExperiment() : geometry_(emptyGeometry())
{
}

MSImagingExperiment::MSImagingExperiment(MSImagingExperiment&& other) noexcept(std::is_nothrow_move_constructible_v<MSExperiment>) :
  IMSImagingExperiment(std::move(other)), experiment_(std::move(other.experiment_)), geometry_(std::exchange(other.geometry_, emptyGeometry()))
{
}

MSImagingExperiment& MSImagingExperiment::operator=(MSImagingExperiment&& other) noexcept(std::is_nothrow_move_assignable_v<MSExperiment>)
{
  if (this != &other)
  {
    experiment_ = std::move(other.experiment_);
    geometry_ = std::exchange(other.geometry_, emptyGeometry());
  }
  return *this;
}

MSImagingExperiment::MSImagingExperiment(MSExperiment exp) :
  experiment_(std::move(exp)), geometry_(std::make_shared<const MSImagingGeometry>(geometryOf(experiment_)))
{
}

MSImagingExperiment::MSImagingExperiment(MSExperiment exp, MSImagingGeometry geometry) :
  experiment_(std::move(exp)), geometry_(std::make_shared<const MSImagingGeometry>(std::move(geometry)))
{
  checkIndexRange(*geometry_, experiment_.getNrSpectra(), OPENMS_PRETTY_FUNCTION);
}

MSImagingExperiment& MSImagingExperiment::operator=(MSExperiment exp)
{
  auto geometry = std::make_shared<const MSImagingGeometry>(geometryOf(exp));
  experiment_ = std::move(exp);
  geometry_ = std::move(geometry);
  return *this;
}

MSExperiment& MSImagingExperiment::getMSExperiment()
{ return experiment_; }

const MSExperiment& MSImagingExperiment::getMSExperiment() const
{ return experiment_; }

void MSImagingExperiment::setMSExperiment(MSExperiment exp)
{
  checkIndexRange(*geometry_, exp.getNrSpectra(), OPENMS_PRETTY_FUNCTION);
  experiment_ = std::move(exp);
}

const MSImagingGeometry& MSImagingExperiment::getGeometry() const
{ return *geometry_; }

void MSImagingExperiment::setGeometry(MSImagingGeometry geom)
{
  checkIndexRange(geom, experiment_.getNrSpectra(), OPENMS_PRETTY_FUNCTION);
  geometry_ = std::make_shared<const MSImagingGeometry>(std::move(geom));
}

std::shared_ptr<const MSImagingGeometry> MSImagingExperiment::getGeometryPtr_() const
{ return geometry_; }

Size MSImagingExperiment::getNrSpectra() const
{ return experiment_.getNrSpectra(); }

std::vector<CoordinateRecord> MSImagingExperiment::getCoordinates() const
{ return coordinatesOf(experiment_); }

const ExperimentalSettings& MSImagingExperiment::getExperimentalSettings() const
{ return experiment_; }

void MSImagingExperiment::setSpectrum(PixelCoord pixel, MSSpectrum spectrum)
{
  if (pixel.x >= geometry_->getWidth())
  {
    throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, static_cast<SignedSize>(pixel.x), geometry_->getWidth());
  }
  if (pixel.y >= geometry_->getHeight())
  {
    throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, static_cast<SignedSize>(pixel.y), geometry_->getHeight());
  }
  const std::optional<SpectrumIndex> k = geometry_->find(pixel);
  if (! k)
  {
    throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "No pixel at this raster cell",
                                  StringUtils::toStr(pixel.x) + "," + StringUtils::toStr(pixel.y));
  }
  if (k->value() >= experiment_.getNrSpectra()) // the precondition was broken through getMSExperiment()
  {
    throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                  "Geometry spectrum index is not below the number of spectra " + StringUtils::toStr(experiment_.getNrSpectra()),
                                  StringUtils::toStr(k->value()));
  }
  spectrum.sortByPosition();
  setCoordinateKeys(spectrum, geometry_->toFile(pixel));
  if (! spectrum.empty())
  {
    spectrum.removeMetaValue(MSImagingKeys::FILTERED_BY_LOAD_OPTION); // a spectrum with peaks is not one a load option emptied
  }
  experiment_[k->value()] = std::move(spectrum);
}

void MSImagingExperiment::setSpectrum(SpectrumIndex k, MSSpectrum spectrum)
{
  const Size n = experiment_.getNrSpectra();
  if (k.value() >= n)
  {
    throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, static_cast<SignedSize>(k.value()), n);
  }
  spectrum.sortByPosition();
  if (const std::optional<PixelCoord> pixel = geometry_->getPixelOfSpectrum(k))
  {
    setCoordinateKeys(spectrum, geometry_->toFile(*pixel));
  }
  else if (const MSSpectrum& old = experiment_[k.value()];
           old.metaValueExists(MSImagingKeys::COORDINATE_X) && old.metaValueExists(MSImagingKeys::COORDINATE_Y))
  {
    // no pixel: the replaced spectrum's position stays (a missing coordinate_z is 1, as in getCoordinates())
    spectrum.setMetaValue(MSImagingKeys::COORDINATE_X, old.getMetaValue(MSImagingKeys::COORDINATE_X));
    spectrum.setMetaValue(MSImagingKeys::COORDINATE_Y, old.getMetaValue(MSImagingKeys::COORDINATE_Y));
    spectrum.setMetaValue(MSImagingKeys::COORDINATE_Z, old.getMetaValue(MSImagingKeys::COORDINATE_Z, 1));
  }
  if (! spectrum.empty())
  {
    spectrum.removeMetaValue(MSImagingKeys::FILTERED_BY_LOAD_OPTION); // a spectrum with peaks is not one a load option emptied
  }
  experiment_[k.value()] = std::move(spectrum);
}

MSImagingExperiment MSImagingExperiment::fromExperiment(const IMSImagingExperiment& experiment)
{
  MSExperiment out;
  static_cast<ExperimentalSettings&>(out) = experiment.getExperimentalSettings();
  out.reserveSpaceSpectra(experiment.getNrSpectra());
  for (const SpectrumRange::Entry& e : experiment.spectra())
  {
    out.addSpectrum(e.spectrum);
  }
  return MSImagingExperiment(std::move(out), experiment.getGeometry());
}

MSImagingExperiment MSImagingExperiment::fromExperiment(const IMSImagingExperiment& experiment, const MSImagingRegion& region)
{
  const std::vector<SpectrumIndex> indices = experiment.getSpectrumIndices(region);
  const MSImagingGeometry& source = experiment.getGeometry();
  MSExperiment out;
  static_cast<ExperimentalSettings&>(out) = experiment.getExperimentalSettings();
  out.reserveSpaceSpectra(indices.size());
  std::vector<MSImagingGeometry::Pixel> pixels;
  pixels.reserve(indices.size());
  SpectrumCursor cursor = experiment.openCursor();
  for (Size i = 0; i < indices.size(); ++i)
  {
    out.addSpectrum(cursor.read(indices[i]));
    const PixelCoord p = *source.getPixelOfSpectrum(indices[i]);
    pixels.push_back(MSImagingGeometry::Pixel {p.x, p.y, SpectrumIndex(i)});
  }
  const RasterStamp stamp = source.getRasterStamp();
  MSImagingGeometry geometry = MSImagingGeometry::fromPixels(
    pixels, PixelSize {source.getPixelSizeX(), source.getPixelSizeY(), source.getPixelSizeUnit()}, PixelCoord {stamp.width, stamp.height},
    FileCoord {stamp.origin_x, stamp.origin_y, stamp.z});
  return MSImagingExperiment(std::move(out), std::move(geometry));
}

IonImage MSImagingExperiment::extractIonImage(double mz, double tolerance_ppm) const
{
  return OpenMS::extractIonImage(*this, PeakWindow::fromPpm(mz, tolerance_ppm));
}

void MSImagingExperiment::validate() const
{
  OpenMS::validate(*this);
}

MSSpectrum MSImagingExperiment::getSpectrum_(SpectrumIndex k) const
{
  return experiment_[k.value()];
}

std::unique_ptr<SpectrumCursor::Backend> MSImagingExperiment::makeCursorBackend_(SpectrumContent /* content */) const
{
  return std::make_unique<InMemoryBackend>(experiment_); // nothing is skipped in memory
}

void MSImagingExperiment::sumWindows_(std::span<const SpectrumIndex> spectra, std::span<const Size> rows, std::span<const PeakWindow> windows,
                                      std::span<double> out) const
{
  InMemoryBackend backend(experiment_);
  Internal::sumWindowsDefault(backend, spectra, rows, windows, out);
}

} // namespace OpenMS
