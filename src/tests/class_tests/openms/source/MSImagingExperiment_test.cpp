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
#include <OpenMS/IMAGING/MSImagingExperiment.h>
#include <OpenMS/IMAGING/MSImagingRegion.h>
///////////////////////////

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <cmath>

using namespace OpenMS;
using namespace std;

namespace
{
MSSpectrum makeSpec(std::initializer_list<std::pair<double, double>> peaks)
{
  MSSpectrum s;
  for (const auto& p : peaks)
  {
    s.emplace_back(p.first, p.second);
  }
  return s;
}

// 2x2 grid; pixel (1,1) intentionally missing.
MSImagingExperiment makeFixture()
{
  MSExperiment exp;
  exp.addSpectrum(makeSpec({{499.95, 10.0}, {500.05, 20.0}}));
  exp.addSpectrum(makeSpec({{490.0, 5.0}}));
  exp.addSpectrum(makeSpec({{500.0, 100.0}}));

  MSImagingGeometry geom;
  geom.setDimensions(2, 2);
  geom.addPixel(0, 0, 0);
  geom.addPixel(1, 0, 1);
  geom.addPixel(0, 1, 2);

  MSImagingExperiment mie;
  mie.setMSExperiment(std::move(exp));
  mie.setGeometry(std::move(geom));
  return mie;
}
} // namespace

START_TEST(MSImagingExperiment, "$Id$")

/////////////////////////////////////////////////////////////

MSImagingExperiment* ptr = nullptr;
MSImagingExperiment* null_ptr = nullptr;

START_SECTION((MSImagingExperiment()))
{
  ptr = new MSImagingExperiment();
  TEST_NOT_EQUAL(ptr, null_ptr)
  TEST_EQUAL(ptr->getNumberOfPixels(), 0u)
  TEST_EQUAL(ptr->getNumberOfSpectra(), 0u)
}
END_SECTION

START_SECTION((~MSImagingExperiment()))
{ delete ptr; }
END_SECTION

START_SECTION((explicit MSImagingExperiment(MSExperiment exp)))
{
  MSExperiment exp;
  exp.addSpectrum(MSSpectrum());
  exp.addSpectrum(MSSpectrum());

  MSImagingExperiment mie(std::move(exp));
  TEST_EQUAL(mie.getNumberOfSpectra(), 2u)
  TEST_EQUAL(mie.getNumberOfPixels(), 0u)
}
END_SECTION

START_SECTION((MSImagingExperiment(MSExperiment exp, MSImagingGeometry geometry)))
{
  MSExperiment exp;
  exp.addSpectrum(makeSpec({{500.0, 1.0}}));
  exp.addSpectrum(makeSpec({{500.0, 2.0}}));
  const vector<MSImagingGeometry::Pixel> pixels {{0, 0, 0}, {1, 0, 1}};
  const MSImagingGeometry geom = MSImagingGeometry::fromPixels(pixels, PixelSize {});

  MSImagingExperiment mie(exp, geom);
  TEST_EQUAL(mie.getMSExperiment().getNrSpectra(), 2u)
  TEST_EQUAL(mie.getGeometry().find({1, 0}) == SpectrumIndex(1), true)

  const vector<MSImagingGeometry::Pixel> out_of_range {{0, 0, 0}, {1, 0, 2}};
  TEST_EXCEPTION(Exception::InvalidValue,
                 MSImagingExperiment(exp, MSImagingGeometry::fromPixels(out_of_range, PixelSize {})))
}
END_SECTION

START_SECTION((MSImagingExperiment & operator=(MSExperiment exp)))
{
  MSImagingExperiment mie = makeFixture();
  TEST_EQUAL(mie.getNumberOfSpectra(), 3u)
  TEST_EQUAL(mie.getNumberOfPixels(), 3u)

  // assignment from a new MSExperiment resets the geometry
  MSExperiment fresh;
  fresh.addSpectrum(MSSpectrum());
  mie = std::move(fresh);
  TEST_EQUAL(mie.getNumberOfSpectra(), 1u)
  TEST_EQUAL(mie.getNumberOfPixels(), 0u)
  TEST_EQUAL(mie.getGeometry().getWidth(), 0u)
}
END_SECTION

START_SECTION((void setMSExperiment(MSExperiment exp)))
{
  MSExperiment exp;
  exp.addSpectrum(MSSpectrum());
  exp.addSpectrum(MSSpectrum());

  MSImagingExperiment mie;
  mie.setMSExperiment(std::move(exp));
  TEST_EQUAL(mie.getNumberOfSpectra(), 2u)
}
END_SECTION

START_SECTION((MSExperiment & getMSExperiment()))
{
  MSImagingExperiment mie;
  mie.getMSExperiment().addSpectrum(MSSpectrum());
  TEST_EQUAL(mie.getNumberOfSpectra(), 1u)
}
END_SECTION

START_SECTION((const MSExperiment& getMSExperiment() const)) {NOT_TESTABLE} END_SECTION

  START_SECTION((void setGeometry(MSImagingGeometry geom)))
{
  MSImagingGeometry g;
  g.setDimensions(3, 2);
  g.addPixel(0, 0, 0);
  MSImagingExperiment mie;
  mie.setGeometry(std::move(g));
  TEST_EQUAL(mie.getGeometry().getWidth(), 3u)
  TEST_EQUAL(mie.getNumberOfPixels(), 1u)
}
END_SECTION

START_SECTION((MSImagingGeometry & getGeometry()))
{
  MSImagingExperiment mie;
  mie.getGeometry().setDimensions(4, 4);
  TEST_EQUAL(mie.getGeometry().getWidth(), 4u)
}
END_SECTION

START_SECTION((const MSImagingGeometry& getGeometry() const)) {NOT_TESTABLE} END_SECTION

  START_SECTION((Size getNumberOfPixels() const)) {NOT_TESTABLE} END_SECTION

  START_SECTION((Size getNumberOfSpectra() const)) {NOT_TESTABLE} END_SECTION

START_SECTION((Size size() const))
{
  TEST_EQUAL(MSImagingExperiment().size(), 0)
  // counts pixels, not spectra: spectrum 0 is not bound to a pixel
  MSImagingExperiment mie = makeFixture();
  mie.getGeometry().clear();
  mie.getGeometry().setDimensions(2, 1);
  mie.getGeometry().addPixel(0, 0, 2);
  mie.getGeometry().addPixel(1, 0, 1);
  TEST_EQUAL(mie.getNumberOfSpectra(), 3)
  TEST_EQUAL(mie.size(), 2)
  TEST_EQUAL(mie.size(), mie.getNumberOfPixels())
}
END_SECTION

START_SECTION((MSSpectrum& operator[](Size n)))
{
  // pixel order differs from spectrum order: pixel 0 -> spectrum 2, pixel 1 -> spectrum 1
  MSImagingExperiment mie = makeFixture();
  mie.getGeometry().clear();
  mie.getGeometry().setDimensions(2, 1);
  mie.getGeometry().addPixel(0, 0, 2);
  mie.getGeometry().addPixel(1, 0, 1);
  TEST_REAL_SIMILAR(mie[0][0].getMZ(), 500.0)
  TEST_REAL_SIMILAR(mie[1][0].getMZ(), 490.0)
  mie[0].setRT(42.0);
  TEST_REAL_SIMILAR(mie.getMSExperiment()[2].getRT(), 42.0)

  // stale spectrum_index -> InvalidValue (not UB)
  mie.getGeometry().setDimensions(3, 1);
  mie.getGeometry().addPixel(2, 0, 999);
  TEST_EXCEPTION(Exception::InvalidValue, mie[2])
}
END_SECTION

START_SECTION((const MSSpectrum& operator[](Size n) const))
{
  const MSImagingExperiment mie = makeFixture();
  TEST_EQUAL(mie[0].size(), 2u)
  TEST_REAL_SIMILAR(mie[2][0].getMZ(), 500.0) // pixel (0,1)
  TEST_REAL_SIMILAR(mie[2].getRT(), mie.getSpectrum(0, 1).getRT())
}
END_SECTION

  START_SECTION((bool hasPixel(UInt x, UInt y) const))
{
  MSImagingExperiment mie = makeFixture();
  TEST_EQUAL(mie.hasPixel(0, 0), true)
  TEST_EQUAL(mie.hasPixel(1, 0), true)
  TEST_EQUAL(mie.hasPixel(0, 1), true)
  TEST_EQUAL(mie.hasPixel(1, 1), false)
}
END_SECTION

START_SECTION((MSSpectrum & getSpectrum(UInt x, UInt y)))
{
  MSImagingExperiment mie = makeFixture();
  TEST_EQUAL(mie.getSpectrum(0, 1).size(), 1u)
  TEST_REAL_SIMILAR(mie.getSpectrum(0, 1)[0].getMZ(), 500.0)
  TEST_EXCEPTION(Exception::ElementNotFound, mie.getSpectrum(1, 1))

  // stale spectrum_index -> InvalidValue (not UB)
  mie.getGeometry().addPixel(1, 1, 999);
  TEST_EXCEPTION(Exception::InvalidValue, mie.getSpectrum(1, 1))
}
END_SECTION

START_SECTION((const MSSpectrum& getSpectrum(UInt x, UInt y) const))
{
  const MSImagingExperiment mie = makeFixture();
  TEST_EQUAL(mie.getSpectrum(0, 0).size(), 2u)
  TEST_EXCEPTION(Exception::ElementNotFound, mie.getSpectrum(1, 1))
}
END_SECTION

START_SECTION((IonImage extractIonImage(double mz, double tolerance_ppm) const))
{
  MSImagingExperiment mie = makeFixture();
  // 200 ppm @ 500 Da => dm = 0.1 => window [499.9, 500.1]
  IonImage img = mie.extractIonImage(500.0, 200.0);

  TEST_EQUAL(img.getWidth(), 2u)
  TEST_EQUAL(img.getHeight(), 2u)

  TEST_EQUAL(img.hasPixel(0, 0), true)
  TEST_REAL_SIMILAR(img.getIntensity(0, 0), 30.0) // 10 + 20

  TEST_EQUAL(img.hasPixel(1, 0), true)
  TEST_REAL_SIMILAR(img.getIntensity(1, 0), 0.0) // 490 outside window

  TEST_EQUAL(img.hasPixel(0, 1), true)
  TEST_REAL_SIMILAR(img.getIntensity(0, 1), 100.0)

  TEST_EQUAL(img.hasPixel(1, 1), false)

  TEST_REAL_SIMILAR(img.getMzRange().getMinMZ(), 499.9)
  TEST_REAL_SIMILAR(img.getMzRange().getMaxMZ(), 500.1)

  // invalid parameters
  TEST_EXCEPTION(Exception::InvalidValue, mie.extractIonImage(-1.0, 100.0))
  TEST_EXCEPTION(Exception::InvalidValue, mie.extractIonImage(500.0, -1.0))
  TEST_EXCEPTION(Exception::InvalidValue, mie.extractIonImage(std::nan(""), 100.0))

  // m/z window outside any peak -> all present pixels intensity 0
  IonImage far = mie.extractIonImage(1000.0, 100.0);
  TEST_EQUAL(far.hasPixel(0, 0), true)
  TEST_REAL_SIMILAR(far.getIntensity(0, 0), 0.0)
  TEST_EQUAL(far.hasPixel(0, 1), true)
  TEST_REAL_SIMILAR(far.getIntensity(0, 1), 0.0)

  // empty experiment -> empty image, no pixels visited
  MSImagingExperiment empty;
  IonImage empty_img = empty.extractIonImage(500.0, 100.0);
  TEST_EQUAL(empty_img.getWidth(), 0u)
  TEST_EQUAL(empty_img.getHeight(), 0u)
  TEST_REAL_SIMILAR(empty_img.getMzRange().getMinMZ(), 499.95)
  TEST_REAL_SIMILAR(empty_img.getMzRange().getMaxMZ(), 500.05)
}
END_SECTION

START_SECTION((void validate() const))
{
  // consistent fixture passes
  MSImagingExperiment mie = makeFixture();
  mie.validate();
  TEST_EQUAL(mie.getNumberOfPixels(), 3u)

  // append a 4th pixel that maps to a non-existent spectrum -> throws
  mie.getGeometry().addPixel(1, 1, 999);
  TEST_EXCEPTION(Exception::InvalidValue, mie.validate())
}
END_SECTION

START_SECTION((std::vector<Size> getRegionSpectrumIndices(Size region_id) const))
{
  MSImagingExperiment mie = makeFixture();
  // region covering (0,0) and (0,1) -> spectrum indices 0 and 2
  mie.getGeometry().addRegion(MSImagingRegion::rectangle(1, "col0", 0, 0, 0, 1));
  auto spec = mie.getRegionSpectrumIndices(1);
  TEST_EQUAL(spec.size(), 2u)
  TEST_EQUAL(spec[0], 0u) // pixel (0,0) -> spectrum 0
  TEST_EQUAL(spec[1], 2u) // pixel (0,1) -> spectrum 2
  TEST_EXCEPTION(Exception::ElementNotFound, mie.getRegionSpectrumIndices(99))
}
END_SECTION


START_SECTION((IonImage extractIonImage(double mz, double tolerance_ppm, Size region_id) const))
{
  MSImagingExperiment mie = makeFixture();
  mie.getGeometry().addRegion(MSImagingRegion::rectangle(1, "col0", 0, 0, 0, 1)); // (0,0) and (0,1) only
  IonImage img = mie.extractIonImage(500.0, 200.0, 1);

  // global dims preserved
  TEST_EQUAL(img.getWidth(), 2u)
  TEST_EQUAL(img.getHeight(), 2u)

  // region pixels populated, same values as whole-image
  TEST_EQUAL(img.hasPixel(0, 0), true)
  TEST_REAL_SIMILAR(img.getIntensity(0, 0), 30.0)
  TEST_EQUAL(img.hasPixel(0, 1), true)
  TEST_REAL_SIMILAR(img.getIntensity(0, 1), 100.0)

  // THE KEY ASSERT: (1,0) is acquired but OUTSIDE the region -> must stay masked/invalid
  TEST_EQUAL(img.hasPixel(1, 0), false)

  // unknown region id
  TEST_EXCEPTION(Exception::ElementNotFound, mie.extractIonImage(500.0, 200.0, 99))
}
END_SECTION
/////////////////////////////////////////////////////////////
END_TEST
