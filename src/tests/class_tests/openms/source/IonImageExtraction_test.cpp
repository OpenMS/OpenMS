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
#include <OpenMS/IMAGING/IonImageExtraction.h>
///////////////////////////

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/IMAGING/MSImagingExperiment.h>
#include <OpenMS/IONMOBILITY/IMDataArrayUtils.h>

#include <cmath>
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

  // 3 x 2 raster, file origin (1, 1, 1); pixels (0, 0) -> 0, (2, 0) -> 1, (1, 1) -> 2, (2, 1) -> 3; (1, 0) and (0, 1) not acquired
  MSImagingExperiment makeFixture()
  {
    MSExperiment exp;
    exp.addSpectrum(makeSpec({{100.0, 1.0}, {100.001, 2.0}, {300.0, 4.0}}));
    exp.addSpectrum(makeSpec({{99.0, 8.0}, {200.0, 16.0}}));
    exp.addSpectrum(makeSpec({{100.0, 32.0}, {200.0, 64.0}, {300.0, 128.0}}));
    exp.addSpectrum(makeSpec({}));
    const vector<MSImagingGeometry::Pixel> pixels {{0, 0, SpectrumIndex(0)}, {2, 0, SpectrumIndex(1)}, {1, 1, SpectrumIndex(2)}, {2, 1, SpectrumIndex(3)}};
    return MSImagingExperiment(std::move(exp), MSImagingGeometry::fromPixels(pixels, PixelSize {}, PixelCoord {3, 2}));
  }
} // namespace

START_TEST(IonImageExtraction, "$Id$")

/////////////////////////////////////////////////////////////

const MSImagingExperiment mie = makeFixture();
const PeakWindow w100 {99.999, 100.002};
const PeakWindow w200 {199.0, 201.0};

START_SECTION((IonImage extractIonImage(const IMSImagingExperiment& experiment, PeakWindow window)))
{
  const IonImage img = extractIonImage(mie, w100);
  TEST_EQUAL(img.getWidth(), 3u)
  TEST_EQUAL(img.getHeight(), 2u)
  // values computed by hand
  TEST_REAL_SIMILAR(img.getIntensity(0, 0), 3.0)
  TEST_REAL_SIMILAR(img.getIntensity(2, 0), 0.0)
  TEST_REAL_SIMILAR(img.getIntensity(1, 1), 32.0)
  TEST_REAL_SIMILAR(img.getIntensity(2, 1), 0.0)
  TEST_REAL_SIMILAR(img.getIntensity(1, 0), 0.0)
  // the mask is the acquired cells, including those with no peak in the window
  TEST_EQUAL(img.hasPixel(0, 0), true)
  TEST_EQUAL(img.hasPixel(2, 0), true)
  TEST_EQUAL(img.hasPixel(2, 1), true)
  TEST_EQUAL(img.hasPixel(1, 0), false)
  TEST_EQUAL(img.hasPixel(0, 1), false)
  TEST_REAL_SIMILAR(img.getWindow().mz_lo, 99.999)

  // an invalid window
  TEST_EXCEPTION(Exception::InvalidParameter, extractIonImage(mie, PeakWindow {2.0, 1.0}))
  // a geometry index out of range: the precondition is broken
  MSImagingExperiment broken = mie;
  broken.getMSExperiment().getSpectra().pop_back();
  TEST_EXCEPTION(Exception::InvalidValue, extractIonImage(broken, w100))
}
END_SECTION

START_SECTION((IonImageStack extractIonImages(const IMSImagingExperiment& experiment, std::span<const PeakWindow> windows)))
{
  const vector<PeakWindow> windows {w100, w200};
  const IonImageStack stack = extractIonImages(mie, windows);
  TEST_EQUAL(stack.size(), 2u)
  const vector<double> expected {3.0, 0.0, 0.0, 0.0, 32.0, 0.0,  // window [99.999, 100.002]
                                 0.0, 0.0, 16.0, 0.0, 64.0, 0.0}; // window [199, 201]
  TEST_EQUAL(stack.getData().size(), expected.size())
  for (Size i = 0; i < expected.size(); ++i) TEST_REAL_SIMILAR(stack.getData()[i], expected[i])
  // each image equals the single extraction
  for (Size i = 0; i < windows.size(); ++i)
  {
    const IonImage single = extractIonImage(mie, windows[i]);
    const IonImage from_stack = stack.image(i);
    for (Size c = 0; c < 6; ++c) TEST_EQUAL(from_stack.getData()[c], single.getData()[c])
  }
  // no windows: an empty stack of the raster's size
  const IonImageStack none = extractIonImages(mie, vector<PeakWindow> {});
  TEST_EQUAL(none.size(), 0u)
  TEST_EQUAL(none.getWidth(), 3u)
}
END_SECTION

START_SECTION((IonImage extractIonImage(const IMSImagingExperiment& experiment, const MSImagingRegion& region, PeakWindow window)))
{
  // column 1 and 2 of row 1, and (1, 0), which is not acquired
  const MSImagingRegion region = MSImagingRegion::rectangle(0, "r", 1, 0, 2, 1);
  const IonImage img = extractIonImage(mie, region, w200);
  // the width and height of the full raster
  TEST_EQUAL(img.getWidth(), 3u)
  TEST_EQUAL(img.getHeight(), 2u)
  // zero outside the region; the mask only at acquired cells inside it
  TEST_REAL_SIMILAR(img.getIntensity(2, 0), 16.0)
  TEST_REAL_SIMILAR(img.getIntensity(1, 1), 64.0)
  TEST_REAL_SIMILAR(img.getIntensity(0, 0), 0.0)
  TEST_EQUAL(img.hasPixel(0, 0), false) // acquired, outside the region
  TEST_EQUAL(img.hasPixel(1, 0), false) // inside, not acquired
  TEST_EQUAL(img.hasPixel(2, 0), true)
  TEST_EQUAL(img.hasPixel(1, 1), true)
  TEST_EQUAL(img.hasPixel(2, 1), true)

  // a region stamped for another raster
  RasterStamp other = mie.getGeometry().getRasterStamp();
  other.width = 4;
  TEST_EXCEPTION(Exception::InvalidValue, extractIonImage(mie, MSImagingRegion::rectangle(0, "r", 0, 0, 1, 1, other), w200))
  // a region far outside the raster: a valid empty result
  const UInt umax = numeric_limits<UInt>::max();
  const IonImage outside = extractIonImage(mie, MSImagingRegion::rectangle(0, "r", umax - 1, umax - 1, umax, umax), w200);
  for (const bool m : outside.getMask()) TEST_EQUAL(m, false)
  for (const double v : outside.getData()) TEST_REAL_SIMILAR(v, 0.0)
}
END_SECTION

START_SECTION((IonImageStack extractIonImages(const IMSImagingExperiment& experiment, const MSImagingRegion& region, std::span<const PeakWindow> windows)))
{
  // a mask region from the geometry, stamped: spectra 0 and 2
  const vector<SpectrumIndex> selected {SpectrumIndex(0), SpectrumIndex(2)};
  const MSImagingRegion region = mie.getGeometry().makeRegion(selected);
  const vector<PeakWindow> windows {w100, w200};
  const IonImageStack stack = extractIonImages(mie, region, windows);
  const vector<double> expected {3.0, 0.0, 0.0, 0.0, 32.0, 0.0,
                                 0.0, 0.0, 0.0, 0.0, 64.0, 0.0};
  for (Size i = 0; i < expected.size(); ++i) TEST_REAL_SIMILAR(stack.getData()[i], expected[i])
  const vector<bool> mask {true, false, false, false, true, false};
  for (Size i = 0; i < mask.size(); ++i) TEST_EQUAL(stack.getMask()[i], mask[i])
}
END_SECTION

START_SECTION((a window that bounds the ion mobility))
{
  // one pixel: m/z 100, 100, 200 with intensities 1, 2, 4 and mobility 0.8, 1.2, 1.0 (1/K0)
  MSSpectrum s = makeSpec({{100.0, 1.0}, {100.0, 2.0}, {200.0, 4.0}});
  s.getFloatDataArrays().resize(1);
  s.getFloatDataArrays()[0].assign({0.8f, 1.2f, 1.0f});
  IMDataArrayUtils::setIMUnit(s.getFloatDataArrays()[0], DriftTimeUnit::VSSC);
  MSExperiment one;
  one.addSpectrum(s);
  const vector<MSImagingGeometry::Pixel> pixel {{0, 0, SpectrumIndex(0)}};
  const MSImagingExperiment im_exp(std::move(one), MSImagingGeometry::fromPixels(pixel, PixelSize {}));
  // unbounded, bounded, and m/z 99 to 201 split at the stored mobility 1.0: the upper half starts at the next double
  const double inf = numeric_limits<double>::infinity();
  const double m = 1.0f;
  const vector<PeakWindow> windows {{99.0, 101.0}, {99.0, 101.0, 0.7, 0.9}, {99.0, 201.0, -inf, m}, {99.0, 201.0, std::nextafter(m, inf), inf}};
  const vector<double> expected {3.0, 1.0, 5.0, 2.0};
  const IonImageStack stack = extractIonImages(im_exp, windows);
  for (Size j = 0; j < windows.size(); ++j)
  {
    TEST_REAL_SIMILAR(stack.image(j).getIntensity(0, 0), expected[j])
    TEST_REAL_SIMILAR(extractIonImage(im_exp, windows[j]).getIntensity(0, 0), expected[j])
  }
}
END_SECTION

/////////////////////////////////////////////////////////////
END_TEST
