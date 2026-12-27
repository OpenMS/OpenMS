// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Patrick Boschmann $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/IMAGING/SumWindows.h>
///////////////////////////

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/IONMOBILITY/IMDataArrayUtils.h>
#include <OpenMS/MATH/MathFunctions.h>

#include <cmath>
#include <limits>
#include <vector>

using namespace OpenMS;
using namespace std;

namespace
{
  /// Reads from a vector of spectra and counts the reads.
  struct VectorBackend : SpectrumCursor::Backend
  {
    explicit VectorBackend(const vector<MSSpectrum>& s) : spectra(s) {}
    const MSSpectrum& read(SpectrumIndex k) override
    {
      ++reads;
      return spectra[k.value()];
    }
    const vector<MSSpectrum>& spectra;
    Size reads = 0;
  };

  MSSpectrum makeSpec(const vector<pair<double, double>>& peaks)
  {
    MSSpectrum s;
    for (const auto& [mz, intensity] : peaks) s.emplace_back(mz, intensity);
    return s;
  }

  /// A spectrum with an ion mobility array (1/K0).
  MSSpectrum makeIMSpec(const vector<pair<double, double>>& peaks, const vector<float>& mobility)
  {
    MSSpectrum s = makeSpec(peaks);
    s.getFloatDataArrays().resize(1);
    s.getFloatDataArrays()[0].assign(mobility.begin(), mobility.end());
    IMDataArrayUtils::setIMUnit(s.getFloatDataArrays()[0], DriftTimeUnit::VSSC);
    return s;
  }

  const double inf = numeric_limits<double>::infinity();
  const double nan_value = numeric_limits<double>::quiet_NaN();
} // namespace

START_TEST(SumWindows, "$Id$")

/////////////////////////////////////////////////////////////

const vector<MSSpectrum> spectra {makeSpec({{100.0, 1.0}, {100.5, 2.0}, {101.0, 4.0}, {200.0, 8.0}}),
                                  makeSpec({{99.0, 16.0}, {150.0, 32.0}}),
                                  makeSpec({{100.0, 64.0}, {200.0, 128.0}})};

START_SECTION((void sumWindowsDefault(SpectrumCursor::Backend& backend, std::span<const SpectrumIndex> spectra, std::span<const Size> rows, std::span<const PeakWindow> windows, std::span<double> out)))
{
  VectorBackend backend(spectra);
  // windows closed on both ends: [100, 101] and [150, 200]
  const vector<PeakWindow> windows {{100.0, 101.0}, {150.0, 200.0}};
  // spectrum 2 -> row 0, spectrum 0 -> row 3, spectrum 1 -> row 1; row 2 is not listed
  const vector<SpectrumIndex> listed {SpectrumIndex(2), SpectrumIndex(0), SpectrumIndex(1)};
  const vector<Size> rows {0, 3, 1};
  vector<double> out(2 * 4, -1.0);
  Internal::sumWindowsDefault(backend, listed, rows, windows, out);
  // out[j * n_rows + r] is the sum of window j for the spectrum with row r
  TEST_REAL_SIMILAR(out[0 * 4 + 0], 64.0)
  TEST_REAL_SIMILAR(out[0 * 4 + 3], 7.0) // 1 + 2 + 4
  TEST_REAL_SIMILAR(out[0 * 4 + 1], 0.0)
  TEST_REAL_SIMILAR(out[1 * 4 + 0], 128.0)
  TEST_REAL_SIMILAR(out[1 * 4 + 3], 8.0)
  TEST_REAL_SIMILAR(out[1 * 4 + 1], 32.0)
  // the unlisted row keeps its previous value
  TEST_REAL_SIMILAR(out[0 * 4 + 2], -1.0)
  TEST_REAL_SIMILAR(out[1 * 4 + 2], -1.0)
  TEST_EQUAL(backend.reads, 3u)

  // an empty window list returns without reading
  VectorBackend unread(spectra);
  vector<double> nothing;
  Internal::sumWindowsDefault(unread, listed, rows, vector<PeakWindow> {}, nothing);
  TEST_EQUAL(unread.reads, 0u)
}
END_SECTION

START_SECTION((sumWindowsDefault with a bounded mobility range))
{
  const vector<MSSpectrum> im_spectra {makeIMSpec({{100.0, 1.0}, {100.2, 2.0}, {100.4, 4.0}}, {0.75f, 0.875f, 1.0f}),
                                       makeSpec({{100.0, 8.0}}), // peaks, no mobility array
                                       MSSpectrum()};           // no peaks
  VectorBackend backend(im_spectra);
  const vector<PeakWindow> bounded {{99.0, 101.0, 0.8, 0.9}};
  const vector<Size> row0 {0};
  vector<double> out(1, -1.0);

  // a spectrum with a mobility array sums only the peaks inside the range
  Internal::sumWindowsDefault(backend, vector<SpectrumIndex> {SpectrumIndex(0)}, row0, bounded, out);
  TEST_REAL_SIMILAR(out[0], 2.0)
  // closed on both ends (the values are exact in float)
  const vector<PeakWindow> closed {{99.0, 101.0, 0.875, 1.0}};
  Internal::sumWindowsDefault(backend, vector<SpectrumIndex> {SpectrumIndex(0)}, row0, closed, out);
  TEST_REAL_SIMILAR(out[0], 6.0)

  // closed on both ends with lo == hi
  const vector<PeakWindow> point {{99.0, 101.0, 0.875, 0.875}};
  Internal::sumWindowsDefault(backend, vector<SpectrumIndex> {SpectrumIndex(0)}, row0, point, out);
  TEST_REAL_SIMILAR(out[0], 2.0)

  // a spectrum with peaks and no mobility array throws
  TEST_EXCEPTION(Exception::InvalidParameter, Internal::sumWindowsDefault(backend, vector<SpectrumIndex> {SpectrumIndex(1)}, row0, bounded, out))

  // a mobility array with fewer or more values than peaks throws instead of being read out of bounds
  const vector<MSSpectrum> mismatched {makeIMSpec({{100.0, 1.0}, {100.2, 2.0}, {100.4, 4.0}}, {0.75f, 0.875f}),
                                       makeIMSpec({{100.0, 1.0}, {100.2, 2.0}}, {0.75f, 0.875f, 1.0f})};
  VectorBackend mismatched_backend(mismatched);
  TEST_EXCEPTION(Exception::InvalidParameter, Internal::sumWindowsDefault(mismatched_backend, vector<SpectrumIndex> {SpectrumIndex(0)}, row0, bounded, out))
  TEST_EXCEPTION(Exception::InvalidParameter, Internal::sumWindowsDefault(mismatched_backend, vector<SpectrumIndex> {SpectrumIndex(1)}, row0, bounded, out))
  // an unbounded range does not look at the mobility array
  Internal::sumWindowsDefault(mismatched_backend, vector<SpectrumIndex> {SpectrumIndex(0)}, row0, vector<PeakWindow> {{0.0, 1000.0}}, out);
  TEST_REAL_SIMILAR(out[0], 7.0)

  // a spectrum without peaks contributes zero
  out[0] = -1.0;
  Internal::sumWindowsDefault(backend, vector<SpectrumIndex> {SpectrumIndex(2)}, row0, bounded, out);
  TEST_REAL_SIMILAR(out[0], 0.0)

  // an unbounded range selects every peak, with or without a mobility array
  const vector<PeakWindow> unbounded {{99.0, 101.0}};
  Internal::sumWindowsDefault(backend, vector<SpectrumIndex> {SpectrumIndex(1)}, row0, unbounded, out);
  TEST_REAL_SIMILAR(out[0], 8.0)
  Internal::sumWindowsDefault(backend, vector<SpectrumIndex> {SpectrumIndex(0)}, row0, unbounded, out);
  TEST_REAL_SIMILAR(out[0], 7.0)
}
END_SECTION

START_SECTION((sumWindowsDefault: closed m/z window with lo == hi, double precision, ascending m/z order))
{
  const vector<Size> row0 {0};
  vector<double> out(1, -1.0);

  // lo == hi on a peak selects that peak
  VectorBackend backend(spectra);
  Internal::sumWindowsDefault(backend, vector<SpectrumIndex> {SpectrumIndex(0)}, row0, vector<PeakWindow> {{100.5, 100.5}}, out);
  TEST_REAL_SIMILAR(out[0], 2.0)

  // double precision: 2^24 + 1 + 1 + 1 = 16777219 is not representable as float, every intensity is;
  // a float accumulator stays at 2^24
  const vector<MSSpectrum> precision {makeSpec({{100.0, 16777216.0}, {100.1, 1.0}, {100.2, 1.0}, {100.3, 1.0}})};
  VectorBackend precision_backend(precision);
  Internal::sumWindowsDefault(precision_backend, vector<SpectrumIndex> {SpectrumIndex(0)}, row0, vector<PeakWindow> {{99.0, 101.0}}, out);
  TEST_EQUAL(out[0] == 16777219.0, true)

  // ascending m/z order: 2^53 first, then 1 and 1; each 2^53 + 1 rounds back to 2^53 in double.
  // Summing in another order (e.g. 1 + 1 first, or pairwise) gives 2^53 + 2.
  const vector<MSSpectrum> order {makeSpec({{100.0, 9007199254740992.0}, {100.1, 1.0}, {100.2, 1.0}})};
  VectorBackend order_backend(order);
  Internal::sumWindowsDefault(order_backend, vector<SpectrumIndex> {SpectrumIndex(0)}, row0, vector<PeakWindow> {{99.0, 101.0}}, out);
  TEST_EQUAL(out[0] == 9007199254740992.0, true)
}
END_SECTION

START_SECTION((void checkSumWindowsArguments(Size n_spectra, std::span<const SpectrumIndex> spectra, std::span<const Size> rows, std::span<const PeakWindow> windows, std::span<const double> out)))
{
  const vector<SpectrumIndex> two {SpectrumIndex(0), SpectrumIndex(1)};
  const vector<Size> rows {0, 1};
  const vector<PeakWindow> windows {{100.0, 101.0}};
  const vector<double> out(2);
  Internal::checkSumWindowsArguments(2, two, rows, windows, out); // valid

  // spectra and rows differ in length
  TEST_EXCEPTION(Exception::InvalidParameter, Internal::checkSumWindowsArguments(2, two, vector<Size> {0}, windows, out))
  // a spectrum index not below the number of spectra
  TEST_EXCEPTION(Exception::InvalidParameter, Internal::checkSumWindowsArguments(1, two, rows, windows, out))
  // a window with a non-finite m/z bound, or lo > hi on an axis
  for (const PeakWindow& w : {PeakWindow {nan_value, 101.0}, PeakWindow {100.0, inf}, PeakWindow {-inf, 101.0}, PeakWindow {101.0, 100.0},
                              PeakWindow {100.0, 101.0, 1.0, 0.5}, PeakWindow {100.0, 101.0, nan_value, 1.0}, PeakWindow {100.0, 101.0, 0.5, nan_value}})
  {
    TEST_EXCEPTION(Exception::InvalidParameter, Internal::checkSumWindowsArguments(2, two, rows, vector<PeakWindow> {w}, out))
  }
  // out.size() not a multiple of windows.size()
  const vector<PeakWindow> two_windows {{100.0, 101.0}, {200.0, 201.0}};
  TEST_EXCEPTION(Exception::InvalidParameter, Internal::checkSumWindowsArguments(2, two, rows, two_windows, vector<double>(3)))
  // a row not below n_rows
  TEST_EXCEPTION(Exception::InvalidParameter, Internal::checkSumWindowsArguments(2, two, vector<Size> {0, 2}, windows, out))
  // a row listed twice
  TEST_EXCEPTION(Exception::InvalidParameter, Internal::checkSumWindowsArguments(2, two, vector<Size> {1, 1}, windows, out))
  // an empty window list: the checks that need n_rows are skipped
  Internal::checkSumWindowsArguments(2, two, rows, vector<PeakWindow> {}, vector<double>(3));
}
END_SECTION

START_SECTION((SpectrumContent contentForWindows(std::span<const PeakWindow> windows)))
{
  TEST_EQUAL(Internal::contentForWindows(vector<PeakWindow> {}) == SpectrumContent::Peaks, true)
  TEST_EQUAL(Internal::contentForWindows(vector<PeakWindow> {{1.0, 2.0}, {3.0, 4.0}}) == SpectrumContent::Peaks, true)
  TEST_EQUAL(Internal::contentForWindows(vector<PeakWindow> {{1.0, 2.0}, {3.0, 4.0, 0.5, inf}})
               == (SpectrumContent::Peaks | SpectrumContent::IonMobility), true)
  TEST_EQUAL(Internal::contentForWindows(vector<PeakWindow> {{1.0, 2.0, -inf, 1.0}}) == (SpectrumContent::Peaks | SpectrumContent::IonMobility), true)
}
END_SECTION

START_SECTION((SpectrumContent operator|, operator&))
{
  TEST_EQUAL(static_cast<unsigned>(SpectrumContent::Peaks | SpectrumContent::IonMobility), 3u)
  TEST_EQUAL((SpectrumContent::Full & SpectrumContent::IonMobility) == SpectrumContent::IonMobility, true)
  TEST_EQUAL(static_cast<unsigned>(SpectrumContent::Peaks & SpectrumContent::IonMobility), 0u)
}
END_SECTION

START_SECTION((static PeakWindow PeakWindow::fromPpm(double mz, double tolerance_ppm, double im_lo, double im_hi)))
{
  // 200 ppm at 500 => dm = 0.1
  const PeakWindow w = PeakWindow::fromPpm(500.0, 200.0);
  TEST_REAL_SIMILAR(w.mz_lo, 499.9)
  TEST_REAL_SIMILAR(w.mz_hi, 500.1)
  TEST_EQUAL(w.im_lo, -inf)
  TEST_EQUAL(w.im_hi, inf)
  const PeakWindow im = PeakWindow::fromPpm(500.0, 0.0, 0.8, 0.9);
  TEST_REAL_SIMILAR(im.mz_lo, 500.0)
  TEST_REAL_SIMILAR(im.mz_hi, 500.0)
  TEST_REAL_SIMILAR(im.im_lo, 0.8)
  TEST_REAL_SIMILAR(im.im_hi, 0.9)
  // the half width is Math::ppmToMass(); for this input, both bounds differ by one ulp from those of mz * tolerance_ppm * 1e-6
  const double mz = 713.1951603957988;
  const PeakWindow exact = PeakWindow::fromPpm(mz, 50.0);
  TEST_EQUAL(exact.mz_lo == mz - Math::ppmToMass(50.0, mz), true)
  TEST_EQUAL(exact.mz_hi == mz + Math::ppmToMass(50.0, mz), true)

  TEST_EXCEPTION(Exception::InvalidValue, PeakWindow::fromPpm(-1.0, 10.0))
  TEST_EXCEPTION(Exception::InvalidValue, PeakWindow::fromPpm(500.0, -1.0))
  TEST_EXCEPTION(Exception::InvalidValue, PeakWindow::fromPpm(nan_value, 10.0))
  TEST_EXCEPTION(Exception::InvalidValue, PeakWindow::fromPpm(500.0, inf))
  TEST_EXCEPTION(Exception::InvalidValue, PeakWindow::fromPpm(inf, 10.0))
}
END_SECTION

/////////////////////////////////////////////////////////////
END_TEST
