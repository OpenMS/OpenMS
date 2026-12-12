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
#include <OpenMS/IMAGING/IonImageStack.h>
///////////////////////////

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/IMAGING/IonImageExtraction.h>
#include <OpenMS/IMAGING/MSImagingExperiment.h>

#include <limits>
#include <optional>
#include <type_traits>
#include <utility>
#include <vector>

using namespace OpenMS;
using namespace std;

namespace
{
  // 3 x 2 raster; pixels (0, 0) -> 0, (2, 0) -> 1, (1, 1) -> 2
  MSImagingExperiment makeFixture()
  {
    MSExperiment exp;
    for (int i = 0; i < 3; ++i)
    {
      MSSpectrum s;
      s.emplace_back(100.0, 1.0 + i);
      s.emplace_back(200.0, 10.0 * (i + 1));
      exp.addSpectrum(s);
    }
    const vector<MSImagingGeometry::Pixel> pixels {{0, 0, SpectrumIndex(0)}, {2, 0, SpectrumIndex(1)}, {1, 1, SpectrumIndex(2)}};
    return MSImagingExperiment(std::move(exp), MSImagingGeometry::fromPixels(pixels, PixelSize {}, PixelCoord {3, 2}));
  }

  template <class T>
  concept CanGetData = requires(T&& t) { std::forward<T>(t).getData(); };

  template <class T>
  concept CanGetMask = requires(T&& t) { std::forward<T>(t).getMask(); };

  template <class T>
  concept CanGetWindows = requires(T&& t) { std::forward<T>(t).getWindows(); };
} // namespace

START_TEST(IonImageStack, "$Id$")

/////////////////////////////////////////////////////////////

START_SECTION((IonImageStack(UInt width, UInt height, std::vector<PeakWindow> windows)))
{
  const IonImageStack stack(3, 2, {PeakWindow {1.0, 2.0}, PeakWindow {3.0, 4.0}});
  TEST_EQUAL(stack.size(), 2u)
  TEST_EQUAL(stack.getWidth(), 3u)
  TEST_EQUAL(stack.getHeight(), 2u)
  TEST_EQUAL(stack.getData().size(), 12u)
  TEST_EQUAL(stack.getMask().size(), 6u)
  for (const double v : stack.getData()) TEST_REAL_SIMILAR(v, 0.0)
  for (const bool m : stack.getMask()) TEST_EQUAL(m, false)
  TEST_EQUAL(stack.getWindows().size(), 2u)
  TEST_REAL_SIMILAR(stack.getWindows()[1].mz_lo, 3.0)

  // n * h * w beyond the range of Size
  const UInt umax = numeric_limits<UInt>::max();
  TEST_EXCEPTION(Exception::OutOfMemory, IonImageStack(umax, umax, vector<PeakWindow>(2, PeakWindow {1.0, 2.0})))
}
END_SECTION

START_SECTION((std::span<const double> getData() const&))
{
  const MSImagingExperiment mie = makeFixture();
  const vector<PeakWindow> windows {{99.0, 101.0}, {199.0, 201.0}};
  const IonImageStack stack = extractIonImages(mie, windows);
  const Size cells = 3 * 2;
  // n * h * w elements, image i at offset i * h * w
  TEST_EQUAL(stack.getData().size(), 2 * cells)
  for (Size i = 0; i < 2; ++i)
  {
    const IonImage img = stack.image(i);
    TEST_EQUAL(img.getData().data(), stack.getData().data() + i * cells)
  }
  TEST_REAL_SIMILAR(stack.getData()[0 * cells + 0 * 3 + 2], 2.0)  // image 0, (2, 0): spectrum 1
  TEST_REAL_SIMILAR(stack.getData()[1 * cells + 1 * 3 + 1], 30.0) // image 1, (1, 1): spectrum 2
}
END_SECTION

START_SECTION((IonImage image(Size i) const))
{
  const MSImagingExperiment mie = makeFixture();
  const vector<PeakWindow> windows {{99.0, 101.0}, {199.0, 201.0}};
  std::optional<IonImageStack> stack = extractIonImages(mie, windows);
  const IonImage second = stack->image(1);
  TEST_EXCEPTION(Exception::IndexOverflow, stack->image(2))
  // the image still reads its values after the stack is destroyed
  stack.reset();
  TEST_EQUAL(second.getWidth(), 3u)
  TEST_EQUAL(second.getHeight(), 2u)
  TEST_REAL_SIMILAR(second.getIntensity(0, 0), 10.0)
  TEST_REAL_SIMILAR(second.getIntensity(2, 0), 20.0)
  TEST_REAL_SIMILAR(second.getIntensity(1, 1), 30.0)
  TEST_REAL_SIMILAR(second.getWindow().mz_lo, 199.0)
}
END_SECTION

START_SECTION((std::span<const bool> getMask() const&))
{
  const MSImagingExperiment mie = makeFixture();
  const IonImageStack stack = extractIonImages(mie, vector<PeakWindow> {{99.0, 101.0}});
  // true exactly at the acquired cells
  const vector<bool> expected {true, false, true, false, true, false};
  TEST_EQUAL(stack.getMask().size(), expected.size())
  for (Size i = 0; i < expected.size(); ++i) TEST_EQUAL(stack.getMask()[i], expected[i])
}
END_SECTION

START_SECTION((spans on a temporary stack))
{
  // getData(), getMask() and getWindows() return views into the stack: on a temporary stack they are ill-formed
  static_assert(CanGetData<const IonImageStack&>);
  static_assert(! CanGetData<IonImageStack>);
  static_assert(! CanGetData<const IonImageStack&&>);
  static_assert(CanGetMask<const IonImageStack&>);
  static_assert(! CanGetMask<IonImageStack>);
  static_assert(! CanGetMask<const IonImageStack&&>);
  static_assert(CanGetWindows<const IonImageStack&>);
  static_assert(! CanGetWindows<IonImageStack>);
  static_assert(! CanGetWindows<const IonImageStack&&>);

  // the ordinary use: a named stack
  const MSImagingExperiment mie = makeFixture();
  const IonImageStack stack = extractIonImages(mie, vector<PeakWindow> {{99.0, 101.0}});
  TEST_EQUAL(stack.getData().size(), 6u)
}
END_SECTION

START_SECTION((moved-from IonImageStack))
{
  // no move operations: a move copies the handle, so the source stays valid and shares the block
  IonImageStack source(3, 2, {PeakWindow {1.0, 2.0}});
  const IonImageStack target = std::move(source);
  TEST_EQUAL(source.size(), 1u)
  TEST_EQUAL(source.getWidth(), 3u)
  TEST_EQUAL(source.getHeight(), 2u)
  TEST_EQUAL(source.getData().size(), 6u)
  TEST_EQUAL(source.getMask().size(), 6u)
  TEST_EQUAL(source.getWindows().size(), 1u)
  TEST_EQUAL(source.image(0).getWidth(), 3u)
  TEST_EQUAL(source.getData().data(), target.getData().data())
  IonImageStack assigned(1, 1, {});
  assigned = std::move(source);
  TEST_EQUAL(source.size(), 1u)
  TEST_EQUAL(assigned.getData().data(), target.getData().data())
}
END_SECTION

START_SECTION((Size size() const)) {NOT_TESTABLE} END_SECTION
START_SECTION((UInt getWidth() const)) {NOT_TESTABLE} END_SECTION
START_SECTION((UInt getHeight() const)) {NOT_TESTABLE} END_SECTION
START_SECTION((std::span<const PeakWindow> getWindows() const&)) {NOT_TESTABLE} END_SECTION

/////////////////////////////////////////////////////////////
END_TEST
