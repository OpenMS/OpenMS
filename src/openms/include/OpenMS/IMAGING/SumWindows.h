// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/IMAGING/MSImagingTypes.h>
#include <OpenMS/IMAGING/SpectrumCursor.h>

#include <span>

namespace OpenMS
{
  namespace Internal
  {
    /**
      @brief The argument checks of @p sumWindows, shared by every interface that has it.

      Checks that @p spectra and @p rows have the same length, that every spectrum index is below
      @p n_spectra, and that every window has finite m/z bounds and lo <= hi on both axes. With at
      least one window, also that @p out.size() is a multiple of @p windows.size(), that every row
      is below n_rows = out.size() / windows.size(), and that @p rows has no duplicates.

      @param[in] n_spectra Number of spectra of the source.
      @param[in] spectra   The spectra to read.
      @param[in] rows      The output row of each spectrum.
      @param[in] windows   The windows.
      @param[in] out       The output, one block of n_rows values per window.
      @throws Exception::InvalidParameter if a check fails.
    */
    OPENMS_DLLAPI void checkSumWindowsArguments(Size n_spectra, std::span<const SpectrumIndex> spectra, std::span<const Size> rows,
                                                std::span<const PeakWindow> windows, std::span<const double> out);

    /**
      @brief The default body of @p sumWindows: sums the intensities inside each window, for each listed spectrum.

      Reads each spectrum through @p backend and assigns the sum of window @p j for @p spectra[i] to
      @p out[j * n_rows + rows[i]], with n_rows = out.size() / windows.size(). Intensities are added in
      ascending m/z order in double precision; the spectra must be sorted by m/z, and an unsorted
      spectrum gives a wrong sum without an error. Rows that are not listed are left untouched. A
      window with a bounded mobility range selects the peaks whose value in the spectrum's mobility
      array lies inside it; a spectrum without peaks contributes zero.
      The arguments must have passed checkSumWindowsArguments(); returns at once for no windows.
      When it throws, the contents of @p out are unspecified.

      @param[in]  backend The backend that reads the spectra.
      @param[in]  spectra The spectra to read.
      @param[in]  rows    The output row of each spectrum.
      @param[in]  windows The windows.
      @param[out] out     The output.
      @throws Exception::InvalidParameter if a window bounds the mobility and a spectrum has peaks but no mobility array,
              or a mobility array whose length differs from its number of peaks.
    */
    OPENMS_DLLAPI void sumWindowsDefault(SpectrumCursor::Backend& backend, std::span<const SpectrumIndex> spectra, std::span<const Size> rows,
                                         std::span<const PeakWindow> windows, std::span<double> out);

    /**
      @brief The content value that summing @p windows needs.
      @param[in] windows The windows.
      @return @p Peaks when no window bounds the mobility, @p Peaks | @p IonMobility otherwise.
    */
    OPENMS_DLLAPI SpectrumContent contentForWindows(std::span<const PeakWindow> windows);
  } // namespace Internal
} // namespace OpenMS
