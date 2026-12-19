// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg, Patrick Boschmann, Aditya Sarna $
// --------------------------------------------------------------------------

#include <OpenMS/IMAGING/IonImageExtraction.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/IMAGING/SumWindows.h>

#include <utility>
#include <vector>

namespace OpenMS
{
  namespace
  {
    /**
      Fills the values and the mask of a block of the experiment's raster: takes the spectra of a
      region (from getSpectrumIndices()) or, without them, of every pixel, turns them into flat cell
      numbers y * width + x, sets the mask at those cells, and sums the windows into @p values.
    */
    void fill(const IMSImagingExperiment& experiment, std::vector<SpectrumIndex>* region_spectra, std::span<const PeakWindow> windows,
              std::span<double> values, bool* mask)
    {
      const MSImagingGeometry& geometry = experiment.getGeometry();
      std::vector<SpectrumIndex> spectra;
      std::vector<Size> rows;
      if (region_spectra != nullptr)
      {
        spectra = std::move(*region_spectra);
        rows.reserve(spectra.size());
        for (const SpectrumIndex k : spectra)
        {
          const PixelCoord p = *geometry.getPixelOfSpectrum(k);
          rows.push_back(static_cast<Size>(p.y) * geometry.getWidth() + p.x);
        }
      }
      else
      {
        const Size n = experiment.getNrSpectra();
        spectra.reserve(geometry.getNumberOfPixels());
        rows.reserve(geometry.getNumberOfPixels());
        for (const MSImagingGeometry::Pixel& p : geometry.getPixels())
        {
          if (p.spectrum_index.value() >= n)
          {
            throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                          "Geometry spectrum index is not below the number of spectra " + StringUtils::toStr(n),
                                          StringUtils::toStr(p.spectrum_index.value()));
          }
          spectra.push_back(p.spectrum_index);
          rows.push_back(static_cast<Size>(p.y) * geometry.getWidth() + p.x);
        }
      }
      for (const Size r : rows) mask[r] = true;
      experiment.sumWindows(spectra, rows, windows, values);
    }
  } // namespace

  IonImage extractIonImage(const IMSImagingExperiment& experiment, PeakWindow window)
  {
    Internal::checkSumWindowsArguments(0, {}, {}, {&window, 1}, {}); // checks the window before the image is allocated
    const MSImagingGeometry& geometry = experiment.getGeometry();
    IonImageStack stack(geometry.getWidth(), geometry.getHeight(), {window});
    fill(experiment, nullptr, stack.block_->windows, stack.block_->values, stack.block_->mask.get());
    return stack.image(0);
  }

  IonImage extractIonImage(const IMSImagingExperiment& experiment, const MSImagingRegion& region, PeakWindow window)
  {
    std::vector<SpectrumIndex> spectra = experiment.getSpectrumIndices(region); // checks the stamp before the image is allocated
    Internal::checkSumWindowsArguments(0, {}, {}, {&window, 1}, {}); // checks the window before the image is allocated
    const MSImagingGeometry& geometry = experiment.getGeometry();
    IonImageStack stack(geometry.getWidth(), geometry.getHeight(), {window});
    fill(experiment, &spectra, stack.block_->windows, stack.block_->values, stack.block_->mask.get());
    return stack.image(0);
  }

  IonImageStack extractIonImages(const IMSImagingExperiment& experiment, std::span<const PeakWindow> windows)
  {
    Internal::checkSumWindowsArguments(0, {}, {}, windows, {}); // checks the windows before the stack is allocated
    const MSImagingGeometry& geometry = experiment.getGeometry();
    IonImageStack stack(geometry.getWidth(), geometry.getHeight(), std::vector<PeakWindow>(windows.begin(), windows.end()));
    fill(experiment, nullptr, stack.block_->windows, stack.block_->values, stack.block_->mask.get());
    return stack;
  }

  IonImageStack extractIonImages(const IMSImagingExperiment& experiment, const MSImagingRegion& region, std::span<const PeakWindow> windows)
  {
    std::vector<SpectrumIndex> spectra = experiment.getSpectrumIndices(region); // checks the stamp before the stack is allocated
    Internal::checkSumWindowsArguments(0, {}, {}, windows, {}); // checks the windows before the stack is allocated
    const MSImagingGeometry& geometry = experiment.getGeometry();
    IonImageStack stack(geometry.getWidth(), geometry.getHeight(), std::vector<PeakWindow>(windows.begin(), windows.end()));
    fill(experiment, &spectra, stack.block_->windows, stack.block_->values, stack.block_->mask.get());
    return stack;
  }
} // namespace OpenMS
