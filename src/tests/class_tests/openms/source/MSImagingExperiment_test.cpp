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
#include <OpenMS/IMAGING/IonImageExtraction.h>
#include <OpenMS/IMAGING/MSImagingKeys.h>
#include <OpenMS/IONMOBILITY/IMDataArrayUtils.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <cmath>
#include <limits>
#include <type_traits>
#include <vector>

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

  const vector<MSImagingGeometry::Pixel> pixels {{0, 0, SpectrumIndex(0)}, {1, 0, SpectrumIndex(1)}, {0, 1, SpectrumIndex(2)}};
  return MSImagingExperiment(std::move(exp), MSImagingGeometry::fromPixels(pixels, PixelSize {}, PixelCoord {2, 2}));
}

// the review's example: m/z 300, 100, 200 with intensities 1, 5, 7; the window around 100 sums 5 only if the peaks are sorted
MSSpectrum makeUnsorted()
{
  return makeSpec({{300.0, 1.0}, {100.0, 5.0}, {200.0, 7.0}});
}

// the same with an ion mobility array 3, 1, 2 (1/K0), one value per peak
MSSpectrum makeUnsortedIM()
{
  MSSpectrum s = makeUnsorted();
  s.getFloatDataArrays().resize(1);
  s.getFloatDataArrays()[0].assign({3.0f, 1.0f, 2.0f});
  IMDataArrayUtils::setIMUnit(s.getFloatDataArrays()[0], DriftTimeUnit::VSSC);
  return s;
}

const PeakWindow around_100 {99.9, 100.1};

MSSpectrum withCoordinate(MSSpectrum s, Int x, Int y)
{
  s.setMetaValue(MSImagingKeys::COORDINATE_X, x);
  s.setMetaValue(MSImagingKeys::COORDINATE_Y, y);
  return s;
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
  TEST_EQUAL(ptr->getGeometry().getNumberOfPixels(), 0u)
  TEST_EQUAL(ptr->getGeometry().getWidth(), 0u)
  TEST_EQUAL(ptr->getGeometry().getHeight(), 0u)
  TEST_EQUAL(ptr->getNrSpectra(), 0u)
}
END_SECTION

START_SECTION((~MSImagingExperiment()))
{ delete ptr; }
END_SECTION

START_SECTION((MSImagingExperiment(MSImagingExperiment&& other) noexcept(std::is_nothrow_move_constructible_v<MSExperiment>)))
{
  // a moved-from experiment has an empty 0 x 0 geometry and stays usable
  MSImagingExperiment source = makeFixture();
  MSImagingExperiment target(std::move(source));
  TEST_EQUAL(target.getGeometry().getNumberOfPixels(), 3u)
  TEST_EQUAL(source.getGeometry().getNumberOfPixels(), 0u)
  TEST_EQUAL(source.getGeometry().getWidth(), 0u)
  TEST_EQUAL(source.getGeometry().getHeight(), 0u)
  source.validate();
  TEST_EQUAL(source.getGeometry().find({0, 0}).has_value(), false)

  // the same after move assignment; the moved-from object can be assigned again
  MSImagingExperiment assigned;
  assigned = std::move(target);
  TEST_EQUAL(assigned.getGeometry().getNumberOfPixels(), 3u)
  TEST_EQUAL(target.getGeometry().getNumberOfPixels(), 0u)
  target.validate();
  target = makeFixture();
  TEST_EQUAL(target.getGeometry().getNumberOfPixels(), 3u)

  // the moves are noexcept exactly when those of MSExperiment are (true with libstdc++, false with MSVC's library)
  static_assert(std::is_nothrow_move_constructible_v<MSImagingExperiment> == std::is_nothrow_move_constructible_v<MSExperiment>);
  static_assert(std::is_nothrow_move_assignable_v<MSImagingExperiment> == std::is_nothrow_move_assignable_v<MSExperiment>);

  // a growing vector moves its elements if the move constructor is noexcept and copies them otherwise
  std::vector<MSImagingExperiment> v(1);
  v[0].getMSExperiment().addSpectrum(MSSpectrum());
  const MSSpectrum* before = &v[0].getMSExperiment()[0];
  v.reserve(v.capacity() + 1);
  TEST_EQUAL(before == &v[0].getMSExperiment()[0], std::is_nothrow_move_constructible_v<MSExperiment>)
}
END_SECTION

START_SECTION((explicit MSImagingExperiment(MSExperiment exp)))
{
  // without coordinate keys: an empty 0 x 0 geometry
  {
    MSExperiment exp;
    exp.addSpectrum(MSSpectrum());
    exp.addSpectrum(MSSpectrum());
    MSImagingExperiment mie(std::move(exp));
    TEST_EQUAL(mie.getNrSpectra(), 2u)
    TEST_EQUAL(mie.getGeometry().getNumberOfPixels(), 0u)
    TEST_EQUAL(mie.getGeometry().getWidth(), 0u)
    TEST_EQUAL(mie.getGeometry().getHeight(), 0u)
  }
  // with coordinate keys: the geometry is built from them, the pixel size from the meta values
  {
    MSExperiment exp;
    exp.addSpectrum(withCoordinate(MSSpectrum(), 3, 4));
    exp.addSpectrum(MSSpectrum()); // no coordinate keys: no pixel
    exp.addSpectrum(withCoordinate(MSSpectrum(), 5, 4));
    exp.setMetaValue("imzml:pixel_size_x", 20.0);
    exp.setMetaValue("imzml:pixel_size_y", 30.0);
    exp.setMetaValue("imzml:pixel_size_unit", "micrometer");
    MSImagingExperiment mie(std::move(exp));
    TEST_EQUAL(mie.getGeometry().getRasterStamp() == (RasterStamp {3, 1, 3, 4, 1}), true)
    TEST_EQUAL(mie.getGeometry().getNumberOfPixels(), 2u)
    TEST_EQUAL(mie.getGeometry().find({0, 0}) == SpectrumIndex(0), true)
    TEST_EQUAL(mie.getGeometry().find({2, 0}) == SpectrumIndex(2), true)
    TEST_REAL_SIMILAR(mie.getGeometry().getPixelSizeX(), 20.0)
    TEST_REAL_SIMILAR(mie.getGeometry().getPixelSizeY(), 30.0)
    TEST_EQUAL(mie.getGeometry().getPixelSizeUnit(), "micrometer")
  }
  // without pixel size meta values the pixel size is unknown
  {
    MSExperiment exp;
    exp.addSpectrum(withCoordinate(MSSpectrum(), 1, 1));
    MSImagingExperiment mie(std::move(exp));
    TEST_REAL_SIMILAR(mie.getGeometry().getPixelSizeX(), -1.0)
    TEST_REAL_SIMILAR(mie.getGeometry().getPixelSizeY(), -1.0)
    TEST_EQUAL(mie.getGeometry().getPixelSizeUnit(), "unknown")
  }
}
END_SECTION

START_SECTION((MSImagingExperiment(MSExperiment exp, MSImagingGeometry geometry)))
{
  MSExperiment exp;
  exp.addSpectrum(makeSpec({{500.0, 1.0}}));
  exp.addSpectrum(makeSpec({{500.0, 2.0}}));
  const vector<MSImagingGeometry::Pixel> pixels {{0, 0, SpectrumIndex(0)}, {1, 0, SpectrumIndex(1)}};
  const MSImagingGeometry geom = MSImagingGeometry::fromPixels(pixels, PixelSize {});

  MSImagingExperiment mie(exp, geom);
  TEST_EQUAL(mie.getMSExperiment().getNrSpectra(), 2u)
  TEST_EQUAL(mie.getGeometry().find({1, 0}) == SpectrumIndex(1), true)

  // the message names the number of spectra the index was checked against
  const vector<MSImagingGeometry::Pixel> out_of_range {{0, 0, SpectrumIndex(0)}, {1, 0, SpectrumIndex(2)}};
  TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidValue, MSImagingExperiment(exp, MSImagingGeometry::fromPixels(out_of_range, PixelSize {})),
                              "the value '2' was used but is not valid; Geometry spectrum index is not below the number of spectra 2")

  // only the index range is checked: a pixel whose spectrum carries other coordinates is accepted
  MSExperiment keyed;
  keyed.addSpectrum(withCoordinate(MSSpectrum(), 9, 9));
  const vector<MSImagingGeometry::Pixel> one {{0, 0, SpectrumIndex(0)}};
  MSImagingExperiment mismatched(keyed, MSImagingGeometry::fromPixels(one, PixelSize {}));
  TEST_EQUAL(mismatched.getGeometry().getNumberOfPixels(), 1u)
  TEST_EXCEPTION(Exception::InvalidValue, mismatched.validate())
}
END_SECTION

START_SECTION((MSImagingExperiment & operator=(MSExperiment exp)))
{
  MSImagingExperiment mie = makeFixture();
  TEST_EQUAL(mie.getNrSpectra(), 3u)
  TEST_EQUAL(mie.getGeometry().getNumberOfPixels(), 3u)

  // assignment from an MSExperiment without coordinate keys leaves an empty geometry
  MSExperiment fresh;
  fresh.addSpectrum(MSSpectrum());
  mie = std::move(fresh);
  TEST_EQUAL(mie.getNrSpectra(), 1u)
  TEST_EQUAL(mie.getGeometry().getNumberOfPixels(), 0u)
  TEST_EQUAL(mie.getGeometry().getWidth(), 0u)

  // assignment rebuilds the geometry from the coordinate keys; a filtered spectrum gets no pixel
  // but counts for the raster extent
  MSExperiment keyed;
  keyed.addSpectrum(withCoordinate(MSSpectrum(), 1, 1));
  MSSpectrum filtered = withCoordinate(MSSpectrum(), 2, 1);
  filtered.setMetaValue(MSImagingKeys::FILTERED_BY_LOAD_OPTION, true);
  keyed.addSpectrum(filtered);
  mie = std::move(keyed);
  TEST_EQUAL(mie.getNrSpectra(), 2u)
  TEST_EQUAL(mie.getGeometry().getWidth(), 2u)
  TEST_EQUAL(mie.getGeometry().getNumberOfPixels(), 1u)
  TEST_EQUAL(mie.getGeometry().find({0, 0}) == SpectrumIndex(0), true)
  TEST_EQUAL(mie.getGeometry().find({1, 0}).has_value(), false)
  TEST_EQUAL(mie.getGeometry().getPixelOfSpectrum(SpectrumIndex(1)).has_value(), false)

  // when the geometry cannot be built, *this is unchanged: x = INT_MIN and INT_MAX give an extent of 2^32
  MSImagingExperiment kept = makeFixture();
  MSExperiment too_wide;
  too_wide.addSpectrum(withCoordinate(MSSpectrum(), numeric_limits<Int>::min(), 1));
  too_wide.addSpectrum(withCoordinate(MSSpectrum(), numeric_limits<Int>::max(), 1));
  TEST_EXCEPTION(Exception::InvalidValue, kept = std::move(too_wide))
  TEST_EQUAL(kept.getNrSpectra(), 3u)
  TEST_EQUAL(kept.getGeometry().getNumberOfPixels(), 3u)
  TEST_EQUAL(kept.getGeometry().getWidth(), 2u)
  // the same for a coordinate key that is not an integer
  MSExperiment non_integer;
  MSSpectrum s = withCoordinate(MSSpectrum(), 1, 1);
  s.setMetaValue(MSImagingKeys::COORDINATE_X, 3.0);
  non_integer.addSpectrum(s);
  TEST_EXCEPTION(Exception::ConversionError, kept = std::move(non_integer))
  TEST_EQUAL(kept.getNrSpectra(), 3u)
  TEST_EQUAL(kept.getGeometry().getNumberOfPixels(), 3u)
}
END_SECTION

START_SECTION((void setMSExperiment(MSExperiment exp)))
{
  MSExperiment exp;
  exp.addSpectrum(MSSpectrum());
  exp.addSpectrum(MSSpectrum());

  MSImagingExperiment mie;
  mie.setMSExperiment(std::move(exp));
  TEST_EQUAL(mie.getNrSpectra(), 2u)

  // the geometry is kept
  MSImagingExperiment fixture = makeFixture();
  MSExperiment three;
  for (int i = 0; i < 3; ++i) three.addSpectrum(makeSpec({{100.0 + i, 1.0}}));
  fixture.setMSExperiment(three);
  TEST_EQUAL(fixture.getGeometry().getNumberOfPixels(), 3u)
  TEST_REAL_SIMILAR(fixture.getMSExperiment()[2][0].getMZ(), 102.0)

  // a geometry index left out of range throws, and nothing is changed
  MSExperiment two;
  two.addSpectrum(MSSpectrum());
  two.addSpectrum(MSSpectrum());
  TEST_EXCEPTION(Exception::InvalidValue, fixture.setMSExperiment(two))
  TEST_EQUAL(fixture.getNrSpectra(), 3u)
}
END_SECTION

START_SECTION((MSExperiment & getMSExperiment()))
{
  MSImagingExperiment mie;
  mie.getMSExperiment().addSpectrum(MSSpectrum());
  TEST_EQUAL(mie.getNrSpectra(), 1u)
}
END_SECTION

START_SECTION((const MSExperiment& getMSExperiment() const)) {NOT_TESTABLE} END_SECTION

START_SECTION((void setGeometry(MSImagingGeometry geom)))
{
  MSImagingExperiment mie = makeFixture();
  const vector<MSImagingGeometry::Pixel> pixels {{2, 0, SpectrumIndex(0)}};
  mie.setGeometry(MSImagingGeometry::fromPixels(pixels, PixelSize {}, PixelCoord {3, 2}));
  TEST_EQUAL(mie.getGeometry().getWidth(), 3u)
  TEST_EQUAL(mie.getGeometry().getNumberOfPixels(), 1u)

  // a geometry index not below the number of spectra throws, and the geometry is kept
  const vector<MSImagingGeometry::Pixel> stale {{0, 0, SpectrumIndex(0)}, {1, 0, SpectrumIndex(999)}};
  TEST_EXCEPTION(Exception::InvalidValue, mie.setGeometry(MSImagingGeometry::fromPixels(stale, PixelSize {})))
  TEST_EQUAL(mie.getGeometry().getWidth(), 3u)
  TEST_EQUAL(mie.getGeometry().getNumberOfPixels(), 1u)
  MSImagingExperiment empty;
  const vector<MSImagingGeometry::Pixel> one {{0, 0, SpectrumIndex(0)}};
  TEST_EXCEPTION(Exception::InvalidValue, empty.setGeometry(MSImagingGeometry::fromPixels(one, PixelSize {})))
}
END_SECTION

START_SECTION((const MSImagingGeometry& getGeometry() const)) {NOT_TESTABLE} END_SECTION

START_SECTION((Size getNrSpectra() const)) {NOT_TESTABLE} END_SECTION

START_SECTION((std::vector<CoordinateRecord> getCoordinates() const))
{
  MSExperiment exp;
  MSSpectrum s0 = withCoordinate(MSSpectrum(), 4, 5);
  s0.setMetaValue(MSImagingKeys::COORDINATE_Z, 2);
  exp.addSpectrum(s0);
  exp.addSpectrum(MSSpectrum()); // no coordinate keys: no record
  MSSpectrum s2 = withCoordinate(MSSpectrum(), 6, 7); // no coordinate_z: counts as 1
  s2.setMetaValue(MSImagingKeys::FILTERED_BY_LOAD_OPTION, true);
  exp.addSpectrum(s2);
  MSImagingExperiment mie;
  mie.setMSExperiment(exp);
  const vector<CoordinateRecord> records = mie.getCoordinates();
  TEST_EQUAL(records.size(), 2u)
  ABORT_IF(records.size() != 2)
  TEST_EQUAL(records[0].spectrum_index.value(), 0u)
  TEST_EQUAL(records[0].coord.x, 4)
  TEST_EQUAL(records[0].coord.y, 5)
  TEST_EQUAL(records[0].coord.z, 2)
  TEST_EQUAL(records[0].filtered, false)
  TEST_EQUAL(records[1].spectrum_index.value(), 2u)
  TEST_EQUAL(records[1].coord.x, 6)
  TEST_EQUAL(records[1].coord.y, 7)
  TEST_EQUAL(records[1].coord.z, 1)
  TEST_EQUAL(records[1].filtered, true)

  // keys are read in 64 bit: the ends of the Int range are kept, a value beyond them throws InvalidValue
  {
    MSImagingExperiment ends;
    MSExperiment& e = ends.getMSExperiment();
    MSSpectrum lo = withCoordinate(MSSpectrum(), numeric_limits<Int>::min(), numeric_limits<Int>::max());
    lo.setMetaValue(MSImagingKeys::COORDINATE_Z, numeric_limits<Int>::min());
    e.addSpectrum(lo);
    const vector<CoordinateRecord> r = ends.getCoordinates();
    TEST_EQUAL(r.size(), 1u)
    ABORT_IF(r.size() != 1)
    TEST_EQUAL(r[0].coord.x, numeric_limits<Int>::min())
    TEST_EQUAL(r[0].coord.y, numeric_limits<Int>::max())
    TEST_EQUAL(r[0].coord.z, numeric_limits<Int>::min())
    for (const char* key : {MSImagingKeys::COORDINATE_X, MSImagingKeys::COORDINATE_Y, MSImagingKeys::COORDINATE_Z})
    {
      for (const Int64 beyond : {static_cast<Int64>(numeric_limits<Int>::max()) + 1, static_cast<Int64>(numeric_limits<Int>::min()) - 1})
      {
        MSImagingExperiment out_of_range;
        MSSpectrum k = withCoordinate(MSSpectrum(), 1, 1);
        k.setMetaValue(key, beyond);
        out_of_range.getMSExperiment().addSpectrum(k);
        TEST_EXCEPTION(Exception::InvalidValue, out_of_range.getCoordinates())
        MSExperiment from;
        from.addSpectrum(k);
        TEST_EXCEPTION(Exception::InvalidValue, MSImagingExperiment {from})
      }
    }
  }
  // a key that is not an integer throws ConversionError
  {
    MSImagingExperiment non_integer;
    MSSpectrum k = withCoordinate(MSSpectrum(), 1, 1);
    k.setMetaValue(MSImagingKeys::COORDINATE_Y, "3");
    non_integer.getMSExperiment().addSpectrum(k);
    TEST_EXCEPTION(Exception::ConversionError, non_integer.getCoordinates())
    TEST_EXCEPTION(Exception::ConversionError, MSImagingExperiment {non_integer.getMSExperiment()})
  }
}
END_SECTION

START_SECTION((a geometry index past the end of the spectrum list))
{
  // the spectrum list is shrunk through getMSExperiment(): pixel (0, 1) keeps index 2, two spectra are left
  MSImagingExperiment mie = makeFixture();
  mie.getMSExperiment().getSpectra().pop_back();
  TEST_EQUAL(mie.getNrSpectra(), 2u)
  const PixelCoord stale {0, 1};
  const MSImagingRegion region = MSImagingRegion::rectangle(0, "r", 0, 1, 0, 1);
  const PeakWindow window {499.0, 501.0};

  // geometry index out of range: InvalidValue
  TEST_EXCEPTION(Exception::InvalidValue, mie.setSpectrum(stale, makeSpec({{1.0, 1.0}})))
  TEST_EQUAL(mie.getNrSpectra(), 2u)
  TEST_EXCEPTION(Exception::InvalidValue, mie.getSpectrum(stale))
  TEST_EXCEPTION(Exception::InvalidValue, mie.getSpectrumIndices(region))
  TEST_EXCEPTION(Exception::InvalidValue, mie.extractIonImage(500.0, 200.0))
  TEST_EXCEPTION(Exception::InvalidValue, extractIonImage(mie, window))
  TEST_EXCEPTION(Exception::InvalidValue, extractIonImage(mie, region, window))
  TEST_EXCEPTION(Exception::InvalidValue, extractIonImages(mie, vector<PeakWindow> {window}))
  TEST_EXCEPTION(Exception::InvalidValue, extractIonImages(mie, region, vector<PeakWindow> {window}))
  TEST_EXCEPTION(Exception::InvalidValue, MSImagingExperiment::fromExperiment(mie))
  TEST_EXCEPTION(Exception::InvalidValue, MSImagingExperiment::fromExperiment(mie, region))
  TEST_EXCEPTION(Exception::InvalidValue, mie.validate())

  // the same index passed by the caller: IndexOverflow, or InvalidParameter from sumWindows
  TEST_EXCEPTION(Exception::IndexOverflow, mie.setSpectrum(SpectrumIndex(2), MSSpectrum()))
  TEST_EXCEPTION(Exception::IndexOverflow, mie.getSpectrum(SpectrumIndex(2)))
  TEST_EXCEPTION(Exception::IndexOverflow, mie.transformSpectra(vector<SpectrumIndex> {SpectrumIndex(2)}, [](SpectrumIndex, MSSpectrum&) {}))
  SpectrumCursor cursor = mie.openCursor();
  TEST_EXCEPTION(Exception::IndexOverflow, cursor.read(SpectrumIndex(2)))
  vector<double> out(4);
  TEST_EXCEPTION(Exception::InvalidParameter, mie.sumWindows(vector<SpectrumIndex> {SpectrumIndex(2)}, vector<Size> {0}, vector<PeakWindow> {window}, out))

  // pixels whose index is in range still work
  mie.setSpectrum(PixelCoord {0, 0}, makeSpec({{1.0, 1.0}}));
  TEST_REAL_SIMILAR(mie.getMSExperiment()[0][0].getMZ(), 1.0)
}
END_SECTION

START_SECTION((const ExperimentalSettings& getExperimentalSettings() const))
{
  MSImagingExperiment mie = makeFixture();
  mie.getMSExperiment().setComment("settings");
  TEST_EQUAL(mie.getExperimentalSettings().getComment(), "settings")
  TEST_EQUAL(&mie.getExperimentalSettings(), static_cast<const ExperimentalSettings*>(&mie.getMSExperiment()))
}
END_SECTION

START_SECTION((template <typename Fn> void transformSpectra(std::span<const SpectrumIndex> indices, Fn&& fn)))
{
  MSImagingExperiment mie = makeFixture();
  const vector<SpectrumIndex> indices {SpectrumIndex(2), SpectrumIndex(0)};
  vector<Size> seen;
  mie.transformSpectra(indices, [&seen](SpectrumIndex k, MSSpectrum& s)
  {
    seen.push_back(k.value());
    s.setRT(static_cast<double>(k.value()) + 0.5);
  });
  // each listed index with its spectrum, in list order
  TEST_EQUAL(seen.size(), 2u)
  TEST_EQUAL(seen[0], 2u)
  TEST_EQUAL(seen[1], 0u)
  TEST_REAL_SIMILAR(mie.getMSExperiment()[2].getRT(), 2.5)
  TEST_REAL_SIMILAR(mie.getMSExperiment()[0].getRT(), 0.5)
  TEST_NOT_EQUAL(mie.getMSExperiment()[1].getRT(), 1.5)

  // an index out of range throws before any call
  const vector<SpectrumIndex> bad {SpectrumIndex(1), SpectrumIndex(3)};
  Size calls = 0;
  TEST_EXCEPTION(Exception::IndexOverflow, mie.transformSpectra(bad, [&calls](SpectrumIndex, MSSpectrum&) { ++calls; }))
  TEST_EQUAL(calls, 0u)

  // a spectrum that fn leaves unsorted is stored sorted, with its ion mobility array aligned
  const vector<SpectrumIndex> first {SpectrumIndex(0)};
  mie.transformSpectra(first, [](SpectrumIndex, MSSpectrum& s) { s = makeUnsorted(); });
  TEST_EQUAL(mie.getMSExperiment()[0].isSorted(), true)
  TEST_REAL_SIMILAR(extractIonImage(mie, around_100).getIntensity(0, 0), 5.0)
  mie.transformSpectra(first, [](SpectrumIndex, MSSpectrum& s) { s = makeUnsortedIM(); });
  TEST_REAL_SIMILAR(mie.getMSExperiment()[0].getFloatDataArrays()[0][0], 1.0) // the value of m/z 100
}
END_SECTION

START_SECTION((void setSpectrum(PixelCoord pixel, MSSpectrum spectrum)))
{
  // file origin (5, 6, 1)
  MSExperiment exp;
  exp.addSpectrum(makeSpec({{100.0, 1.0}}));
  exp.addSpectrum(makeSpec({{200.0, 1.0}}));
  const vector<MSImagingGeometry::Pixel> pixels {{0, 0, SpectrumIndex(0)}, {1, 1, SpectrumIndex(1)}};
  MSImagingExperiment mie(exp, MSImagingGeometry::fromPixels(pixels, PixelSize {}, PixelCoord {2, 2}, FileCoord {5, 6, 1}));

  mie.setSpectrum(PixelCoord {1, 1}, makeSpec({{300.0, 7.0}}));
  const MSSpectrum& s = mie.getMSExperiment()[1];
  TEST_REAL_SIMILAR(s[0].getMZ(), 300.0)
  TEST_EQUAL(static_cast<Int>(s.getMetaValue(MSImagingKeys::COORDINATE_X)), 6)
  TEST_EQUAL(static_cast<Int>(s.getMetaValue(MSImagingKeys::COORDINATE_Y)), 7)
  TEST_EQUAL(static_cast<Int>(s.getMetaValue(MSImagingKeys::COORDINATE_Z)), 1)
  mie.validate();

  TEST_EXCEPTION(Exception::IndexOverflow, mie.setSpectrum(PixelCoord {2, 0}, MSSpectrum()))
  TEST_EXCEPTION(Exception::IndexOverflow, mie.setSpectrum(PixelCoord {0, 2}, MSSpectrum()))
  TEST_EXCEPTION(Exception::InvalidValue, mie.setSpectrum(PixelCoord {1, 0}, MSSpectrum())) // no pixel

  // a new spectrum with peaks loses filtered_by_load_option; one without peaks keeps it
  MSSpectrum flagged = makeSpec({{400.0, 2.0}});
  flagged.setMetaValue(MSImagingKeys::FILTERED_BY_LOAD_OPTION, true);
  mie.setSpectrum(PixelCoord {1, 1}, flagged);
  TEST_FALSE(mie.getMSExperiment()[1].metaValueExists(MSImagingKeys::FILTERED_BY_LOAD_OPTION))
  flagged.clear(false);
  mie.setSpectrum(PixelCoord {1, 1}, flagged);
  TEST_TRUE(mie.getMSExperiment()[1].metaValueExists(MSImagingKeys::FILTERED_BY_LOAD_OPTION))

  // an unsorted spectrum is stored sorted, with its ion mobility array aligned
  mie.setSpectrum(PixelCoord {0, 0}, makeUnsorted());
  TEST_EQUAL(mie.getMSExperiment()[0].isSorted(), true)
  TEST_REAL_SIMILAR(extractIonImage(mie, around_100).getIntensity(0, 0), 5.0)
  mie.setSpectrum(PixelCoord {0, 0}, makeUnsortedIM());
  TEST_REAL_SIMILAR(mie.getMSExperiment()[0].getFloatDataArrays()[0][0], 1.0) // the value of m/z 100
}
END_SECTION

START_SECTION((void setSpectrum(SpectrumIndex k, MSSpectrum spectrum)))
{
  MSImagingExperiment mie = makeFixture(); // file origin (1, 1, 1)
  mie.setSpectrum(SpectrumIndex(2), makeSpec({{300.0, 7.0}}));
  const MSSpectrum& s = mie.getMSExperiment()[2];
  TEST_REAL_SIMILAR(s[0].getMZ(), 300.0)
  TEST_EQUAL(static_cast<Int>(s.getMetaValue(MSImagingKeys::COORDINATE_X)), 1) // pixel (0, 1)
  TEST_EQUAL(static_cast<Int>(s.getMetaValue(MSImagingKeys::COORDINATE_Y)), 2)

  TEST_EXCEPTION(Exception::IndexOverflow, mie.setSpectrum(SpectrumIndex(3), MSSpectrum()))

  // an unsorted spectrum is stored sorted, with its ion mobility array aligned
  mie.setSpectrum(SpectrumIndex(0), makeUnsorted());
  TEST_EQUAL(mie.getMSExperiment()[0].isSorted(), true)
  TEST_REAL_SIMILAR(extractIonImage(mie, around_100).getIntensity(0, 0), 5.0)
  mie.setSpectrum(SpectrumIndex(0), makeUnsortedIM());
  TEST_REAL_SIMILAR(mie.getMSExperiment()[0].getFloatDataArrays()[0][0], 1.0) // the value of m/z 100

  // spectra without a pixel: 1 was emptied by a load option (coordinate keys without z), 2 has no coordinate keys
  MSExperiment exp;
  exp.addSpectrum(withCoordinate(makeSpec({{100.0, 1.0}}), 1, 1));
  MSSpectrum emptied = withCoordinate(MSSpectrum(), 2, 1);
  emptied.setMetaValue(MSImagingKeys::FILTERED_BY_LOAD_OPTION, true);
  exp.addSpectrum(emptied);
  exp.addSpectrum(makeSpec({{100.0, 1.0}}));
  MSImagingExperiment no_pixel(exp);
  TEST_FALSE(no_pixel.getGeometry().getPixelOfSpectrum(SpectrumIndex(1)).has_value())

  // a new spectrum without keys gets the position of the replaced one; with peaks it loses filtered_by_load_option
  no_pixel.setSpectrum(SpectrumIndex(1), makeSpec({{500.0, 3.0}}));
  const MSSpectrum& filled = no_pixel.getMSExperiment()[1];
  TEST_EQUAL(static_cast<Int>(filled.getMetaValue(MSImagingKeys::COORDINATE_X)), 2)
  TEST_EQUAL(static_cast<Int>(filled.getMetaValue(MSImagingKeys::COORDINATE_Y)), 1)
  TEST_EQUAL(static_cast<Int>(filled.getMetaValue(MSImagingKeys::COORDINATE_Z)), 1)
  TEST_FALSE(filled.metaValueExists(MSImagingKeys::FILTERED_BY_LOAD_OPTION))
  TEST_FALSE(no_pixel.getGeometry().getPixelOfSpectrum(SpectrumIndex(1)).has_value()) // the geometry is not changed

  // keys a new spectrum brings are replaced by those of the replaced spectrum; one without peaks keeps the flag
  no_pixel.setSpectrum(SpectrumIndex(1), withCoordinate(emptied, 7, 7));
  TEST_EQUAL(static_cast<Int>(no_pixel.getMSExperiment()[1].getMetaValue(MSImagingKeys::COORDINATE_X)), 2)
  TEST_TRUE(no_pixel.getMSExperiment()[1].metaValueExists(MSImagingKeys::FILTERED_BY_LOAD_OPTION))

  // the replaced spectrum has no coordinate keys: the new one keeps its own
  no_pixel.setSpectrum(SpectrumIndex(2), withCoordinate(makeSpec({{100.0, 1.0}}), 5, 5));
  TEST_EQUAL(static_cast<Int>(no_pixel.getMSExperiment()[2].getMetaValue(MSImagingKeys::COORDINATE_X)), 5)
  TEST_FALSE(no_pixel.getMSExperiment()[2].metaValueExists(MSImagingKeys::COORDINATE_Z))
}
END_SECTION

START_SECTION((static MSImagingExperiment fromExperiment(const IMSImagingExperiment& experiment)))
{
  MSImagingExperiment source = makeFixture();
  source.getMSExperiment().setComment("source");
  const MSImagingExperiment copy = MSImagingExperiment::fromExperiment(source);
  // the indices are kept
  TEST_EQUAL(copy.getNrSpectra(), 3u)
  for (Size i = 0; i < 3; ++i)
  {
    TEST_EQUAL(copy.getMSExperiment()[i] == source.getMSExperiment()[i], true)
  }
  TEST_EQUAL(copy.getGeometry().getRasterStamp() == source.getGeometry().getRasterStamp(), true)
  TEST_EQUAL(copy.getGeometry().find({0, 1}) == SpectrumIndex(2), true)
  TEST_EQUAL(copy.getExperimentalSettings().getComment(), "source")
}
END_SECTION

START_SECTION((static MSImagingExperiment fromExperiment(const IMSImagingExperiment& experiment, const MSImagingRegion& region)))
{
  const MSImagingExperiment source = makeFixture();
  // a region stamped on the source: pixels (1, 0) and (0, 1), spectra 1 and 2
  const vector<SpectrumIndex> selected {SpectrumIndex(2), SpectrumIndex(1)};
  const MSImagingRegion region = source.getGeometry().makeRegion(selected);
  const vector<SpectrumIndex> order = source.getSpectrumIndices(region);
  TEST_EQUAL(order.size(), 2u)

  const MSImagingExperiment copy = MSImagingExperiment::fromExperiment(source, region);
  // spectrum i of the copy is the source spectrum at entry i of getSpectrumIndices(region)
  TEST_EQUAL(copy.getNrSpectra(), order.size())
  for (Size i = 0; i < order.size(); ++i)
  {
    TEST_EQUAL(copy.getMSExperiment()[i] == source.getMSExperiment()[order[i].value()], true)
    TEST_EQUAL(copy.getGeometry().find(*source.getGeometry().getPixelOfSpectrum(order[i])) == SpectrumIndex(i), true)
  }
  // the raster is kept, so the region stamped on the source is accepted on the copy
  TEST_EQUAL(copy.getGeometry().getRasterStamp() == source.getGeometry().getRasterStamp(), true)
  TEST_EQUAL(copy.getGeometry().getNumberOfPixels(), 2u)
  TEST_EQUAL(copy.getSpectrumIndices(region).size(), 2u)
  TEST_EQUAL(copy.getGeometry().find({0, 0}).has_value(), false)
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

  TEST_REAL_SIMILAR(img.getWindow().mz_lo, 499.9)
  TEST_REAL_SIMILAR(img.getWindow().mz_hi, 500.1)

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
  TEST_REAL_SIMILAR(empty_img.getWindow().mz_lo, 499.95)
  TEST_REAL_SIMILAR(empty_img.getWindow().mz_hi, 500.05)
}
END_SECTION

START_SECTION((void validate() const))
{
  // consistent fixture passes
  MSImagingExperiment mie = makeFixture();
  mie.validate();
  TEST_EQUAL(mie.getGeometry().getNumberOfPixels(), 3u)

  // a spectrum removed through getMSExperiment() leaves a geometry index out of range
  mie.getMSExperiment().getSpectra().pop_back();
  TEST_EXCEPTION(Exception::InvalidValue, mie.validate())
}
END_SECTION

/////////////////////////////////////////////////////////////
END_TEST
