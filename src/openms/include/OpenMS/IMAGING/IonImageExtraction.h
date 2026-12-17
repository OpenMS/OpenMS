// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg, Patrick Boschmann, Aditya Sarna $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/IMAGING/IMSImagingExperiment.h>
#include <OpenMS/IMAGING/IonImage.h>
#include <OpenMS/IMAGING/IonImageStack.h>
#include <OpenMS/IMAGING/MSImagingRegion.h>
#include <OpenMS/IMAGING/MSImagingTypes.h>

#include <span>

namespace OpenMS
{
  /**
    @name Ion-image extraction

    Each image sums, for every acquired pixel, the peak intensities of its spectrum inside a
    closed window (IMSImagingExperiment::sumWindows()). The images have the width and height of
    the experiment's raster. A cell without a pixel is 0.0 and not set in the mask; a pixel whose
    spectrum has no peak in the window is 0.0 and set in the mask.

    With a region, only the region's spectra are read: the image is 0.0 outside the region, and its
    mask is set only at acquired cells inside the region. A region stamped for another raster is
    rejected.

    The spectra must be sorted by m/z (MSSpectrum::sortByPosition()); an unsorted spectrum gives a
    wrong sum without an error. A window from an m/z value and a ppm tolerance is made with
    PeakWindow::fromPpm().
  */
  //@{

  /**
    @brief One ion image over the whole raster.
    @param[in] experiment The experiment.
    @param[in] window     The window.
    @return The image, the only holder of its block.
    @throws Exception::InvalidParameter if the window is invalid, or if the window bounds the mobility and a
            spectrum has peaks but no mobility array or a mobility array of another length than its peaks
            (see IMSImagingExperiment::sumWindows()).
    @throws Exception::InvalidValue if a geometry index is not below the number of spectra.
  */
  OPENMS_DLLAPI IonImage extractIonImage(const IMSImagingExperiment& experiment, PeakWindow window);

  /**
    @brief One ion image of a region.
    @param[in] experiment The experiment.
    @param[in] region     The region.
    @param[in] window     The window.
    @return The image, the only holder of its block.
    @throws Exception::InvalidParameter if the window is invalid, or if the window bounds the mobility and a
            spectrum has peaks but no mobility array or a mobility array of another length than its peaks
            (see IMSImagingExperiment::sumWindows()).
    @throws Exception::InvalidValue if the region's raster stamp differs from the experiment's raster, or if
            a geometry index is not below the number of spectra.
  */
  OPENMS_DLLAPI IonImage extractIonImage(const IMSImagingExperiment& experiment, const MSImagingRegion& region, PeakWindow window);

  /**
    @brief One ion image per window over the whole raster, in one block of shape (n, h, w).
    @param[in] experiment The experiment.
    @param[in] windows    The windows.
    @return The stack.
    @throws Exception::InvalidParameter if a window is invalid, or if a window bounds the mobility and a
            spectrum has peaks but no mobility array or a mobility array of another length than its peaks
            (see IMSImagingExperiment::sumWindows()).
    @throws Exception::InvalidValue if a geometry index is not below the number of spectra.
  */
  OPENMS_DLLAPI IonImageStack extractIonImages(const IMSImagingExperiment& experiment, std::span<const PeakWindow> windows);

  /**
    @brief One ion image per window of a region, in one block of shape (n, h, w).
    @param[in] experiment The experiment.
    @param[in] region     The region.
    @param[in] windows    The windows.
    @return The stack.
    @throws Exception::InvalidParameter if a window is invalid, or if a window bounds the mobility and a
            spectrum has peaks but no mobility array or a mobility array of another length than its peaks
            (see IMSImagingExperiment::sumWindows()).
    @throws Exception::InvalidValue if the region's raster stamp differs from the experiment's raster, or if
            a geometry index is not below the number of spectra.
  */
  OPENMS_DLLAPI IonImageStack extractIonImages(const IMSImagingExperiment& experiment, const MSImagingRegion& region,
                                               std::span<const PeakWindow> windows);

  //@}
} // namespace OpenMS
