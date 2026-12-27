// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg, Patrick Boschmann $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/IMAGING/IonImage.h>
///////////////////////////

#include <OpenMS/CONCEPT/Exception.h>

#include <utility>
#include <vector>

using namespace OpenMS;
using namespace std;

namespace
{
  template <class T>
  concept CanGetData = requires(T&& t) { std::forward<T>(t).getData(); };

  template <class T>
  concept CanGetMask = requires(T&& t) { std::forward<T>(t).getMask(); };
} // namespace

START_TEST(IonImage, "$Id$")

/////////////////////////////////////////////////////////////

IonImage* ptr = nullptr;
IonImage* null_ptr = nullptr;

START_SECTION((IonImage()))
{
  ptr = new IonImage();
  TEST_NOT_EQUAL(ptr, null_ptr)
  TEST_EQUAL(ptr->getWidth(), 0u)
  TEST_EQUAL(ptr->getHeight(), 0u)
  TEST_EQUAL(ptr->hasPixel(0, 0), false)
  TEST_EQUAL(ptr->getData().size(), 0u)
  TEST_EQUAL(ptr->getMask().size(), 0u)
}
END_SECTION

START_SECTION((~IonImage()))
{
  delete ptr;
}
END_SECTION

START_SECTION((static IonImage fromData(UInt width, UInt height, std::span<const double> values, std::span<const bool> mask, PeakWindow window)))
{
  const vector<double> values {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
  const bool mask[6] = {true, false, true, false, false, true};
  const PeakWindow window {99.5, 100.5, 0.8, 0.9};
  const IonImage img = IonImage::fromData(3, 2, values, mask, window);
  TEST_EQUAL(img.getWidth(), 3u)
  TEST_EQUAL(img.getHeight(), 2u)
  TEST_EQUAL(img.getData().size(), 6u)
  TEST_EQUAL(img.getMask().size(), 6u)
  for (Size i = 0; i < 6; ++i)
  {
    TEST_REAL_SIMILAR(img.getData()[i], values[i])
    TEST_EQUAL(img.getMask()[i], mask[i])
  }
  // index = y * W + x = 1 * 3 + 2 = 5
  TEST_REAL_SIMILAR(img.getIntensity(2, 1), 6.0)
  TEST_EQUAL(img.hasPixel(2, 1), true)
  TEST_EQUAL(img.hasPixel(1, 0), false)
  TEST_REAL_SIMILAR(img.getWindow().mz_lo, 99.5)
  TEST_REAL_SIMILAR(img.getWindow().mz_hi, 100.5)
  TEST_REAL_SIMILAR(img.getWindow().im_lo, 0.8)
  TEST_REAL_SIMILAR(img.getWindow().im_hi, 0.9)

  // a span of the wrong size
  const vector<double> five(5, 0.0);
  TEST_EXCEPTION(Exception::InvalidValue, IonImage::fromData(3, 2, five, mask, window))
  const bool mask7[7] = {};
  TEST_EXCEPTION(Exception::InvalidValue, IonImage::fromData(3, 2, values, mask7, window))
}
END_SECTION

START_SECTION((double getIntensity(UInt x, UInt y) const))
{
  const bool no_cells[6] = {};
  const IonImage img = IonImage::fromData(3, 2, vector<double>(6, 0.0), no_cells, PeakWindow {0.0, 1.0});
  TEST_EXCEPTION(Exception::IndexOverflow, img.getIntensity(5, 0))
  TEST_EXCEPTION(Exception::IndexOverflow, img.getIntensity(0, 5))
}
END_SECTION

START_SECTION((bool hasPixel(UInt x, UInt y) const))
{
  const bool no_cells[6] = {};
  const IonImage img = IonImage::fromData(3, 2, vector<double>(6, 0.0), no_cells, PeakWindow {0.0, 1.0});
  TEST_EQUAL(img.hasPixel(5, 0), false) // OOB returns false without throwing
  TEST_EQUAL(img.hasPixel(0, 5), false)
}
END_SECTION

START_SECTION((UInt getWidth() const))
{
  NOT_TESTABLE
}
END_SECTION

START_SECTION((UInt getHeight() const))
{
  NOT_TESTABLE
}
END_SECTION

START_SECTION((std::span<const double> getData() const&))
{
  // values covered by fromData; a span into a temporary image is ill-formed
  static_assert(CanGetData<const IonImage&>);
  static_assert(! CanGetData<IonImage>);
  static_assert(! CanGetData<const IonImage&&>);
}
END_SECTION

START_SECTION((std::span<const bool> getMask() const&))
{
  // values covered by fromData; a span into a temporary image is ill-formed
  static_assert(CanGetMask<const IonImage&>);
  static_assert(! CanGetMask<IonImage>);
  static_assert(! CanGetMask<const IonImage&&>);
}
END_SECTION

START_SECTION((PeakWindow getWindow() const))
{
  NOT_TESTABLE // covered by fromData
}
END_SECTION

/////////////////////////////////////////////////////////////
END_TEST
