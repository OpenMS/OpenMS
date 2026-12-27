// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

#include <OpenMS/IMAGING/OnDiscMSImagingExperiment.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>

#include <utility>

namespace OpenMS
{

namespace
{
  /**
    The backend of an on-disc cursor: the reader's backend plus a share of the reader, so that a
    cursor stays valid after the experiment it came from is destroyed. reader_ is declared first,
    so it is destroyed after the backend that borrows it.
  */
  class ReaderSharingBackend final : public SpectrumCursor::Backend
  {
  public:
    ReaderSharingBackend(std::shared_ptr<const IMSImagingReader> reader, std::unique_ptr<SpectrumCursor::Backend> backend) :
      reader_(std::move(reader)), backend_(std::move(backend))
    {
    }

    const MSSpectrum& read(SpectrumIndex k) override { return backend_->read(k); }

  private:
    std::shared_ptr<const IMSImagingReader> reader_;
    std::unique_ptr<SpectrumCursor::Backend> backend_;
  };

  /// The geometry of @p reader; throws NullPointer for a null reader and InvalidValue for a record index out of range.
  std::shared_ptr<const MSImagingGeometry> geometryOf(const IMSImagingReader* reader)
  {
    if (reader == nullptr)
    {
      throw Exception::NullPointer(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION);
    }
    const Size n = reader->getNrSpectra();
    const std::vector<CoordinateRecord> records = reader->getCoordinates();
    for (const CoordinateRecord& r : records)
    {
      if (r.spectrum_index.value() >= n)
      {
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                      "A coordinate record of the reader has a spectrum index that is not below its number of spectra "
                                        + StringUtils::toStr(n),
                                      StringUtils::toStr(r.spectrum_index.value()));
      }
    }
    return std::make_shared<const MSImagingGeometry>(MSImagingGeometry::fromCoordinates(records, BuildOptions {reader->getPixelSize()}));
  }
} // namespace

OnDiscMSImagingExperiment::OnDiscMSImagingExperiment(std::shared_ptr<const IMSImagingReader> reader) :
  geometry_(geometryOf(reader.get()))
{
  reader_ = std::move(reader);
}

std::shared_ptr<const MSImagingGeometry> OnDiscMSImagingExperiment::getGeometryPtr_() const
{
  return geometry_;
}

Size OnDiscMSImagingExperiment::getNrSpectra() const
{
  return reader_->getNrSpectra();
}

std::vector<CoordinateRecord> OnDiscMSImagingExperiment::getCoordinates() const
{
  return reader_->getCoordinates();
}

const MSImagingGeometry& OnDiscMSImagingExperiment::getGeometry() const
{
  return *geometry_;
}

const ExperimentalSettings& OnDiscMSImagingExperiment::getExperimentalSettings() const
{
  return reader_->getExperimentalSettings();
}

MSSpectrum OnDiscMSImagingExperiment::getSpectrum_(SpectrumIndex k) const
{
  return reader_->getSpectrum(k);
}

std::unique_ptr<SpectrumCursor::Backend> OnDiscMSImagingExperiment::makeCursorBackend_(SpectrumContent content) const
{
  std::unique_ptr<SpectrumCursor::Backend> backend = reader_->makeCursorBackend(content);
  if (! backend) return nullptr; // openCursor() throws NullPointer for it
  return std::make_unique<ReaderSharingBackend>(reader_, std::move(backend));
}

void OnDiscMSImagingExperiment::sumWindows_(std::span<const SpectrumIndex> spectra, std::span<const Size> rows, std::span<const PeakWindow> windows,
                                            std::span<double> out) const
{
  reader_->sumWindows(spectra, rows, windows, out);
}

} // namespace OpenMS
