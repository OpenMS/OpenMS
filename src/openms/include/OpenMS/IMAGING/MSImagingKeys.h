// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer:  Timo Sachsenberg$
// $Authors: Patrick Boschmann$
// --------------------------------------------------------------------------

#pragma once

namespace OpenMS
{
  /**
    @brief Names of the per-spectrum MetaValues of an imaging spectrum.

    Every imaging loader writes them and every imaging writer reads them. The
    header includes nothing from OpenMS, so that the format handlers and writers
    use the names without including the imaging experiment.
  */
  namespace MSImagingKeys
  {
    inline constexpr const char* COORDINATE_X = "coordinate_x";                       ///< x coordinate of the spectrum as the file states it (Int)
    inline constexpr const char* COORDINATE_Y = "coordinate_y";                       ///< y coordinate of the spectrum as the file states it (Int)
    inline constexpr const char* COORDINATE_Z = "coordinate_z";                       ///< z coordinate of the spectrum as the file states it (Int)
    inline constexpr const char* SCAN_START_TIME = "scan_start_time";                 ///< acquisition time of the pixel in seconds (double)
    inline constexpr const char* FILTERED_BY_LOAD_OPTION = "filtered_by_load_option"; ///< set by a loader on a spectrum it emptied
  } // namespace MSImagingKeys
} // namespace OpenMS
