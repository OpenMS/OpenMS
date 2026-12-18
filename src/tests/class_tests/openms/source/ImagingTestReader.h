// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

// A reader for the imaging tests (IMSImagingReader_test, OnDiscMSImagingExperiment_test): it implements
// IMSImagingReader over spectra and coordinate records that the test supplies, as they are, so that a test
// can hand out records out of order or with an index out of range.

#pragma once

#include <OpenMS/IMAGING/IMSImagingReader.h>

#include <atomic>
#include <memory>
#include <utility>
#include <vector>

namespace OpenMS
{
  class ImagingTestReader final : public IMSImagingReader
  {
  public:
    ImagingTestReader(std::vector<MSSpectrum> spectra, std::vector<CoordinateRecord> records, PixelSize pixel_size = PixelSize()) :
      spectra_(std::move(spectra)), records_(std::move(records)), pixel_size_(std::move(pixel_size))
    {
      settings_.setComment("ImagingTestReader");
    }

    Size getNrSpectra() const override { return spectra_.size(); }
    std::vector<CoordinateRecord> getCoordinates() const override { return records_; }
    PixelSize getPixelSize() const override { return pixel_size_; }
    const ExperimentalSettings& getExperimentalSettings() const override { return settings_; }

    std::unique_ptr<SpectrumCursor::Backend> makeCursorBackend(SpectrumContent content) const override
    {
      ++backends_made;
      last_content = static_cast<unsigned>(content);
      if (null_backends) return nullptr;
      return std::make_unique<Backend>(spectra_);
    }

    void sumWindows_(std::span<const SpectrumIndex> spectra, std::span<const Size> rows, std::span<const PeakWindow> windows,
                     std::span<double> out) const override
    {
      ++sum_windows_calls;
      IMSImagingReader::sumWindows_(spectra, rows, windows, out);
    }

    /// Number of backends handed out; atomic, since threads with one cursor each call makeCursorBackend() at once.
    mutable std::atomic<Size> backends_made {0};
    /// The content value of the last makeCursorBackend() call.
    mutable std::atomic<unsigned> last_content {0};
    /// Number of calls of sumWindows_().
    mutable std::atomic<Size> sum_windows_calls {0};
    /// If set, makeCursorBackend() returns null; set it before the reader is shared.
    bool null_backends = false;

  private:
    /// Copies the stored spectrum into its own buffer and returns that, as a decoding backend does; two
    /// cursors that shared one backend would overwrite each other's spectrum.
    struct Backend final : SpectrumCursor::Backend
    {
      explicit Backend(const std::vector<MSSpectrum>& s) : spectra(s) {}
      const MSSpectrum& read(SpectrumIndex k) override
      {
        spectrum = spectra[k.value()];
        return spectrum;
      }
      const std::vector<MSSpectrum>& spectra;
      MSSpectrum spectrum;
    };

    std::vector<MSSpectrum> spectra_;
    std::vector<CoordinateRecord> records_;
    PixelSize pixel_size_;
    ExperimentalSettings settings_;
  };
} // namespace OpenMS
