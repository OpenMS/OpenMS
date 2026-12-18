// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

#include <OpenMS/IMAGING/SumWindows.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/MATH/MathFunctions.h>

#include <algorithm>
#include <cmath>
#include <vector>

namespace OpenMS
{
  PeakWindow PeakWindow::fromPpm(double mz, double tolerance_ppm, double im_lo, double im_hi)
  {
    if (! std::isfinite(mz) || ! std::isfinite(tolerance_ppm) || mz < 0.0 || tolerance_ppm < 0.0)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "mz and tolerance_ppm must be finite and non-negative",
                                    "mz=" + StringUtils::toStr(mz) + ", tolerance_ppm=" + StringUtils::toStr(tolerance_ppm));
    }
    const double dm = Math::ppmToMass(tolerance_ppm, mz);
    return PeakWindow {mz - dm, mz + dm, im_lo, im_hi};
  }

  namespace Internal
  {
    namespace
    {
      bool boundsMobility(const PeakWindow& w)
      {
        return w.im_lo != -std::numeric_limits<double>::infinity() || w.im_hi != std::numeric_limits<double>::infinity();
      }

      [[noreturn]] void invalid(const char* function, const std::string& message)
      {
        throw Exception::InvalidParameter(__FILE__, __LINE__, function, message);
      }
    } // namespace

    void checkSumWindowsArguments(Size n_spectra, std::span<const SpectrumIndex> spectra, std::span<const Size> rows,
                                  std::span<const PeakWindow> windows, std::span<const double> out)
    {
      if (spectra.size() != rows.size())
      {
        invalid(OPENMS_PRETTY_FUNCTION, "spectra and rows differ in length: " + StringUtils::toStr(spectra.size()) + " and " + StringUtils::toStr(rows.size()));
      }
      for (const SpectrumIndex k : spectra)
      {
        if (k.value() >= n_spectra)
        {
          invalid(OPENMS_PRETTY_FUNCTION, "spectrum index " + StringUtils::toStr(k.value()) + " is not below the number of spectra " + StringUtils::toStr(n_spectra));
        }
      }
      for (const PeakWindow& w : windows)
      {
        if (! std::isfinite(w.mz_lo) || ! std::isfinite(w.mz_hi) || ! (w.mz_lo <= w.mz_hi) || ! (w.im_lo <= w.im_hi))
        {
          invalid(OPENMS_PRETTY_FUNCTION, "invalid window (the m/z bounds must be finite with lower <= upper, and the ion mobility bounds must satisfy lower <= "
                                          "upper, which a NaN bound does not): m/z [" + StringUtils::toStr(w.mz_lo) + ", " + StringUtils::toStr(w.mz_hi) + "], ion mobility ["
                                            + StringUtils::toStr(w.im_lo) + ", " + StringUtils::toStr(w.im_hi) + "]");
        }
      }
      if (windows.empty()) return; // n_rows is not defined without a window
      if (out.size() % windows.size() != 0)
      {
        invalid(OPENMS_PRETTY_FUNCTION, "output size " + StringUtils::toStr(out.size()) + " is not a multiple of the number of windows " + StringUtils::toStr(windows.size()));
      }
      const Size n_rows = out.size() / windows.size();
      std::vector<bool> used(n_rows, false);
      for (const Size r : rows)
      {
        if (r >= n_rows)
        {
          invalid(OPENMS_PRETTY_FUNCTION, "row " + StringUtils::toStr(r) + " is not below the number of rows " + StringUtils::toStr(n_rows));
        }
        if (used[r])
        {
          invalid(OPENMS_PRETTY_FUNCTION, "row " + StringUtils::toStr(r) + " is listed twice");
        }
        used[r] = true;
      }
    }

    void sumWindowsDefault(SpectrumCursor::Backend& backend, std::span<const SpectrumIndex> spectra, std::span<const Size> rows,
                           std::span<const PeakWindow> windows, std::span<double> out)
    {
      if (windows.empty()) return;
      const Size n_rows = out.size() / windows.size();
      for (Size i = 0; i < spectra.size(); ++i)
      {
        const MSSpectrum& s = backend.read(spectra[i]);
        for (Size j = 0; j < windows.size(); ++j)
        {
          const PeakWindow& w = windows[j];
          double sum = 0.0;
          const auto end = s.MZEnd(w.mz_hi);
          if (! boundsMobility(w))
          {
            for (auto it = s.MZBegin(w.mz_lo); it != end; ++it)
            {
              sum += static_cast<double>(it->getIntensity());
            }
          }
          else if (! s.empty())
          {
            if (! s.containsIMData())
            {
              invalid(OPENMS_PRETTY_FUNCTION, "a window bounds the ion mobility, but spectrum " + StringUtils::toStr(spectra[i].value())
                                                + " has peaks and no ion mobility array");
            }
            const auto& im = s.getFloatDataArrays()[s.getIMData().first];
            if (im.size() != s.size())
            {
              invalid(OPENMS_PRETTY_FUNCTION, "spectrum " + StringUtils::toStr(spectra[i].value()) + " has " + StringUtils::toStr(s.size())
                                                + " peaks and an ion mobility array of " + StringUtils::toStr(im.size()) + " values");
            }
            for (auto it = s.MZBegin(w.mz_lo); it != end; ++it)
            {
              const double mobility = im[static_cast<Size>(it - s.begin())];
              if (w.im_lo <= mobility && mobility <= w.im_hi) sum += static_cast<double>(it->getIntensity());
            }
          }
          out[j * n_rows + rows[i]] = sum;
        }
      }
    }

    SpectrumContent contentForWindows(std::span<const PeakWindow> windows)
    {
      return std::ranges::any_of(windows, boundsMobility) ? SpectrumContent::Peaks | SpectrumContent::IonMobility : SpectrumContent::Peaks;
    }
  } // namespace Internal
} // namespace OpenMS
