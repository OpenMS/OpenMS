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
#include <OpenMS/IMAGING/IMSImagingReader.h>
///////////////////////////

#include "ImagingTestReader.h"

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/IONMOBILITY/IMDataArrayUtils.h>

#include <limits>
#include <vector>

using namespace OpenMS;
using namespace std;

namespace
{
  MSSpectrum makeSpec(const vector<pair<double, double>>& peaks)
  {
    MSSpectrum s;
    for (const auto& [mz, intensity] : peaks) s.emplace_back(mz, intensity);
    return s;
  }

  // spectrum 0: peaks without mobility; spectrum 1: empty; spectrum 2: peaks with an ion mobility array (1/K0)
  ImagingTestReader makeReader()
  {
    MSSpectrum with_im = makeSpec({{100.0, 8.0}, {101.0, 16.0}});
    with_im.getFloatDataArrays().resize(1);
    with_im.getFloatDataArrays()[0].assign({0.5f, 1.5f});
    IMDataArrayUtils::setIMUnit(with_im.getFloatDataArrays()[0], DriftTimeUnit::VSSC);
    vector<MSSpectrum> spectra {makeSpec({{100.0, 1.0}, {101.0, 2.0}, {102.0, 4.0}}), MSSpectrum(), with_im};
    return ImagingTestReader(std::move(spectra), {});
  }

  const double inf = numeric_limits<double>::infinity();
} // namespace

START_TEST(IMSImagingReader, "$Id$")

/////////////////////////////////////////////////////////////

START_SECTION((MSSpectrum getSpectrum(SpectrumIndex k) const))
{
  // the default body reads through one temporary backend with every array
  const ImagingTestReader reader = makeReader();
  const MSSpectrum s = reader.getSpectrum(SpectrumIndex(2));
  TEST_EQUAL(s.size(), 2)
  TEST_REAL_SIMILAR(s[1].getMZ(), 101.0)
  TEST_EQUAL(s.getFloatDataArrays().size(), 1)
  TEST_EQUAL(reader.backends_made.load(), 1)
  TEST_EQUAL(reader.last_content.load(), static_cast<unsigned>(SpectrumContent::Full))
  TEST_EQUAL(reader.getSpectrum(SpectrumIndex(1)).empty(), true)
  TEST_EQUAL(reader.backends_made.load(), 2)

  // a reader whose makeCursorBackend() returns null
  ImagingTestReader no_backend = makeReader();
  no_backend.null_backends = true;
  TEST_EXCEPTION(Exception::NullPointer, no_backend.getSpectrum(SpectrumIndex(0)))
}
END_SECTION

START_SECTION(([EXTRA] getSpectrum with an index not below getNrSpectra() throws IndexOverflow before any read))
{
  const ImagingTestReader reader = makeReader(); // three spectra
  TEST_EXCEPTION(Exception::IndexOverflow, reader.getSpectrum(SpectrumIndex(3)))
  TEST_EXCEPTION(Exception::IndexOverflow, reader.getSpectrum(SpectrumIndex(4)))
  TEST_EQUAL(reader.backends_made.load(), 0)
}
END_SECTION

START_SECTION((void sumWindows(std::span<const SpectrumIndex> spectra, std::span<const Size> rows, std::span<const PeakWindow> windows, std::span<double> out) const))
{
  const ImagingTestReader reader = makeReader();

  // two windows, three rows; spectrum 0 -> row 2, spectrum 2 -> row 0; row 1 is not listed and stays untouched
  {
    const vector<SpectrumIndex> spectra {SpectrumIndex(0), SpectrumIndex(2)};
    const vector<Size> rows {2, 0};
    const vector<PeakWindow> windows {PeakWindow {100.0, 101.0}, PeakWindow {101.5, 200.0}};
    vector<double> out(6, -1.0);
    reader.sumWindows(spectra, rows, windows, out);
    TEST_REAL_SIMILAR(out[0], 24.0) // window 0, row 0 (spectrum 2)
    TEST_REAL_SIMILAR(out[1], -1.0)
    TEST_REAL_SIMILAR(out[2], 3.0)  // window 0, row 2 (spectrum 0)
    TEST_REAL_SIMILAR(out[3], 0.0)  // window 1, row 0
    TEST_REAL_SIMILAR(out[4], -1.0)
    TEST_REAL_SIMILAR(out[5], 4.0)  // window 1, row 2
    // the default sumWindows_: one backend for Peaks, as no window bounds the mobility
    TEST_EQUAL(reader.sum_windows_calls.load(), 1)
    TEST_EQUAL(reader.backends_made.load(), 1)
    TEST_EQUAL(reader.last_content.load(), static_cast<unsigned>(SpectrumContent::Peaks))
  }

  // a bounded mobility range: the backend is asked for the mobility array; an empty spectrum contributes zero
  {
    const vector<SpectrumIndex> spectra {SpectrumIndex(1), SpectrumIndex(2)};
    const vector<Size> rows {0, 1};
    const vector<PeakWindow> windows {PeakWindow {0.0, 1000.0, 1.0, 2.0}};
    vector<double> out(2, -1.0);
    reader.sumWindows(spectra, rows, windows, out);
    TEST_REAL_SIMILAR(out[0], 0.0)
    TEST_REAL_SIMILAR(out[1], 16.0)
    TEST_EQUAL(reader.last_content.load(), static_cast<unsigned>(SpectrumContent::Peaks | SpectrumContent::IonMobility))
    // a spectrum with peaks but no mobility array cannot answer a bounded mobility range
    const vector<SpectrumIndex> no_im {SpectrumIndex(0)};
    const vector<Size> row0 {0};
    TEST_EXCEPTION(Exception::InvalidParameter, reader.sumWindows(no_im, row0, windows, out))
  }

  // an empty window list returns at once: no sumWindows_, no backend
  {
    const Size calls = reader.sum_windows_calls.load();
    const Size made = reader.backends_made.load();
    const vector<SpectrumIndex> spectra {SpectrumIndex(0)};
    const vector<Size> rows {0};
    vector<double> out;
    reader.sumWindows(spectra, rows, {}, out);
    TEST_EQUAL(reader.sum_windows_calls.load(), calls)
    TEST_EQUAL(reader.backends_made.load(), made)
  }

  // the default sumWindows_ with a reader whose makeCursorBackend() returns null
  {
    ImagingTestReader no_backend = makeReader();
    no_backend.null_backends = true;
    const vector<SpectrumIndex> spectra {SpectrumIndex(0)};
    const vector<Size> rows {0};
    const vector<PeakWindow> windows {PeakWindow {100.0, 101.0}};
    vector<double> out(1);
    TEST_EXCEPTION(Exception::NullPointer, no_backend.sumWindows(spectra, rows, windows, out))
  }
}
END_SECTION

START_SECTION(([EXTRA] sumWindows checks its arguments before any read))
{
  const ImagingTestReader reader = makeReader();
  const vector<PeakWindow> one {PeakWindow {100.0, 101.0}};
  const vector<SpectrumIndex> s01 {SpectrumIndex(0), SpectrumIndex(1)};
  const vector<Size> r01 {0, 1};
  vector<double> out2(2), out3(3);

  // spectra and rows of different length
  TEST_EXCEPTION(Exception::InvalidParameter, reader.sumWindows(s01, vector<Size> {0}, one, out2))
  // a spectrum index not below getNrSpectra()
  TEST_EXCEPTION(Exception::InvalidParameter, reader.sumWindows(vector<SpectrumIndex> {SpectrumIndex(3)}, vector<Size> {0}, one, out2))
  // non-finite m/z bound, lo > hi on either axis
  TEST_EXCEPTION(Exception::InvalidParameter, reader.sumWindows(s01, r01, vector<PeakWindow> {PeakWindow {100.0, inf}}, out2))
  TEST_EXCEPTION(Exception::InvalidParameter, reader.sumWindows(s01, r01, vector<PeakWindow> {PeakWindow {101.0, 100.0}}, out2))
  TEST_EXCEPTION(Exception::InvalidParameter, reader.sumWindows(s01, r01, vector<PeakWindow> {PeakWindow {100.0, 101.0, 2.0, 1.0}}, out2))
  // out.size() not a multiple of windows.size()
  TEST_EXCEPTION(Exception::InvalidParameter, reader.sumWindows(s01, r01, vector<PeakWindow> {one[0], one[0]}, out3))
  // a row not below n_rows, a row listed twice
  TEST_EXCEPTION(Exception::InvalidParameter, reader.sumWindows(s01, vector<Size> {0, 2}, one, out2))
  TEST_EXCEPTION(Exception::InvalidParameter, reader.sumWindows(s01, vector<Size> {1, 1}, one, out2))

  // nothing was read
  TEST_EQUAL(reader.sum_windows_calls.load(), 0)
  TEST_EQUAL(reader.backends_made.load(), 0)
}
END_SECTION

/////////////////////////////////////////////////////////////
END_TEST
