// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

#include <OpenMS/IMAGING/IMSImagingReader.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/IMAGING/SumWindows.h>

namespace OpenMS
{
  MSSpectrum IMSImagingReader::getSpectrum(SpectrumIndex k) const
  {
    const Size n = getNrSpectra();
    if (k.value() >= n)
    {
      throw Exception::IndexOverflow(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, static_cast<SignedSize>(k.value()), n);
    }
    return getSpectrum_(k);
  }

  MSSpectrum IMSImagingReader::getSpectrum_(SpectrumIndex k) const
  {
    const std::unique_ptr<SpectrumCursor::Backend> backend = makeCursorBackend(SpectrumContent::Full);
    if (! backend)
    {
      throw Exception::NullPointer(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION);
    }
    return backend->read(k);
  }

  void IMSImagingReader::sumWindows(std::span<const SpectrumIndex> spectra, std::span<const Size> rows, std::span<const PeakWindow> windows,
                                    std::span<double> out) const
  {
    Internal::checkSumWindowsArguments(getNrSpectra(), spectra, rows, windows, out);
    if (windows.empty()) return;
    sumWindows_(spectra, rows, windows, out);
  }

  void IMSImagingReader::sumWindows_(std::span<const SpectrumIndex> spectra, std::span<const Size> rows, std::span<const PeakWindow> windows,
                                     std::span<double> out) const
  {
    const std::unique_ptr<SpectrumCursor::Backend> backend = makeCursorBackend(Internal::contentForWindows(windows));
    if (! backend)
    {
      throw Exception::NullPointer(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION);
    }
    Internal::sumWindowsDefault(*backend, spectra, rows, windows, out);
  }
} // namespace OpenMS
