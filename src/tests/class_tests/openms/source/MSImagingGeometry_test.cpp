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
#include <OpenMS/IMAGING/MSImagingGeometry.h>
///////////////////////////

#include <OpenMS/CONCEPT/Exception.h>

#include <type_traits>
#include <vector>

using namespace OpenMS;
using namespace std;

namespace
{
CoordinateRecord rec(Int x, Int y, Int z, Size k, bool filtered = false)
{
  return CoordinateRecord {FileCoord {x, y, z}, SpectrumIndex(k), filtered};
}

MSImagingGeometry::Pixel px(UInt x, UInt y, Size k)
{
  return MSImagingGeometry::Pixel {x, y, k};
}
} // namespace

START_TEST(MSImagingGeometry, "$Id$")

/////////////////////////////////////////////////////////////

MSImagingGeometry* ptr = nullptr;
MSImagingGeometry* null_ptr = nullptr;

START_SECTION((MSImagingGeometry()))
{
  ptr = new MSImagingGeometry();
  TEST_NOT_EQUAL(ptr, null_ptr)
  TEST_EQUAL(ptr->getWidth(), 0u)
  TEST_EQUAL(ptr->getHeight(), 0u)
  TEST_EQUAL(ptr->getNumberOfPixels(), 0u)
  TEST_REAL_SIMILAR(ptr->getPixelSizeX(), -1.0)
  TEST_REAL_SIMILAR(ptr->getPixelSizeY(), -1.0)
  TEST_EQUAL(ptr->getPixelSizeUnit(), "unknown")
}
END_SECTION

START_SECTION((~MSImagingGeometry()))
{ delete ptr; }
END_SECTION

START_SECTION((void setDimensions(UInt width, UInt height)))
{
  MSImagingGeometry g;
  g.setDimensions(10, 8);
  TEST_EQUAL(g.getWidth(), 10u)
  TEST_EQUAL(g.getHeight(), 8u)
}
END_SECTION

START_SECTION((void setPixelSize(double x, double y, const std::string& unit)))
{
  MSImagingGeometry g;
  g.setPixelSize(25.0, 25.0, "micrometer");
  TEST_REAL_SIMILAR(g.getPixelSizeX(), 25.0)
  TEST_REAL_SIMILAR(g.getPixelSizeY(), 25.0)
  TEST_EQUAL(g.getPixelSizeUnit(), "micrometer")
  g.setPixelSize(50.0, 75.0, "nanometer");
  TEST_REAL_SIMILAR(g.getPixelSizeX(), 50.0)
  TEST_REAL_SIMILAR(g.getPixelSizeY(), 75.0)
  TEST_EQUAL(g.getPixelSizeUnit(), "nanometer")
}
END_SECTION

START_SECTION((void addPixel(UInt x, UInt y, Size spectrum_index)))
{
  MSImagingGeometry g;
  g.addPixel(0, 0, 42);
  g.addPixel(1, 0, 7);
  TEST_EQUAL(g.getNumberOfPixels(), 2u)
  TEST_EQUAL(g.hasPixel(0, 0), true)
  TEST_EQUAL(g.hasPixel(1, 0), true)
  TEST_EQUAL(g.hasPixel(2, 0), false)
  TEST_EQUAL(g.getSpectrumIndex(0, 0), 42u)
  TEST_EQUAL(g.getSpectrumIndex(1, 0), 7u)

  // duplicate insertion
  TEST_EXCEPTION(Exception::InvalidValue, g.addPixel(0, 0, 99))

  // when dimensions are set, out-of-grid pixels are rejected
  MSImagingGeometry g2;
  g2.setDimensions(3, 2);
  g2.addPixel(2, 1, 5); // in-bounds corner
  TEST_EXCEPTION(Exception::InvalidValue, g2.addPixel(3, 0, 6))
  TEST_EXCEPTION(Exception::InvalidValue, g2.addPixel(0, 2, 7))
}
END_SECTION

START_SECTION((bool hasPixel(UInt x, UInt y) const))
{
  MSImagingGeometry g;
  g.addPixel(5, 9, 100);
  TEST_EQUAL(g.hasPixel(5, 9), true)
  TEST_EQUAL(g.hasPixel(0, 0), false)
}
END_SECTION

START_SECTION((Size getSpectrumIndex(UInt x, UInt y) const))
{
  MSImagingGeometry g;
  g.addPixel(2, 3, 17);
  TEST_EQUAL(g.getSpectrumIndex(2, 3), 17u)
  TEST_EXCEPTION(Exception::ElementNotFound, g.getSpectrumIndex(0, 0))
}
END_SECTION

START_SECTION((const std::vector<Pixel>& getPixels() const))
{
  MSImagingGeometry g;
  g.addPixel(2, 0, 10);
  g.addPixel(0, 1, 20);
  g.addPixel(1, 1, 30);
  const auto& pixels = g.getPixels();
  TEST_EQUAL(pixels.size(), 3u)
  TEST_EQUAL(pixels[0].x, 2u);
  TEST_EQUAL(pixels[0].y, 0u);
  TEST_EQUAL(pixels[0].spectrum_index, 10u)
  TEST_EQUAL(pixels[1].x, 0u);
  TEST_EQUAL(pixels[1].y, 1u);
  TEST_EQUAL(pixels[1].spectrum_index, 20u)
  TEST_EQUAL(pixels[2].x, 1u);
  TEST_EQUAL(pixels[2].y, 1u);
  TEST_EQUAL(pixels[2].spectrum_index, 30u)
}
END_SECTION

START_SECTION((Size getNumberOfPixels() const)) {NOT_TESTABLE} END_SECTION

START_SECTION((void clear()))
{
  MSImagingGeometry g;
  g.setDimensions(4, 4);
  g.setPixelSize(10, 10, "micrometer");
  g.addPixel(0, 0, 1);
  g.addPixel(1, 1, 2);
  g.clear();
  TEST_EQUAL(g.getWidth(), 0u)
  TEST_EQUAL(g.getHeight(), 0u)
  TEST_EQUAL(g.getNumberOfPixels(), 0u)
  TEST_EQUAL(g.hasPixel(0, 0), false)
  TEST_REAL_SIMILAR(g.getPixelSizeX(), -1.0)
  TEST_REAL_SIMILAR(g.getPixelSizeY(), -1.0)
  TEST_EQUAL(g.getPixelSizeUnit(), "unknown")
}
END_SECTION

START_SECTION((UInt getWidth() const)) {NOT_TESTABLE} END_SECTION

  START_SECTION((UInt getHeight() const)) {NOT_TESTABLE} END_SECTION

  START_SECTION((double getPixelSizeX() const)) {NOT_TESTABLE} END_SECTION

  START_SECTION((double getPixelSizeY() const)) {NOT_TESTABLE} END_SECTION

  START_SECTION((const std::string& getPixelSizeUnit() const)) {NOT_TESTABLE} END_SECTION

  START_SECTION((addRegion()))
{
  MSImagingGeometry g;
  g.setDimensions(6, 6);
  g.addPixel(0, 0, 1);
  g.addPixel(1, 0, 2);
  g.addPixel(5, 5, 3); // outside of region
  g.addRegion(MSImagingRegion::rectangle(1, "name", 0, 0, 1, 0));
  TEST_EQUAL(g.getNumberOfRegions(), 1u);

  auto spec_idx = g.getRegionSpectrumIndices(1);
  TEST_EQUAL(spec_idx.size(), 2u);
  TEST_EQUAL(spec_idx[0], 1u);
  TEST_EQUAL(spec_idx[1], 2u);

  TEST_EXCEPTION(Exception::InvalidValue, g.addRegion(MSImagingRegion::rectangle(2, "collision", 0, 0, 10, 10)));
  TEST_EQUAL(g.getNumberOfRegions(), 1u); // ensure region was not added

  TEST_EXCEPTION(Exception::InvalidValue, g.addRegion(MSImagingRegion::rectangle(1, "dup", 5, 5, 6, 6))); // duplicate id
  TEST_EXCEPTION(Exception::InvalidValue,
                 g.addRegion(MSImagingRegion::rectangle(MSImagingGeometry::NO_REGION, "bad id", 5, 5, 6, 6))); // do not set sentinel id

  g.addRegion(MSImagingRegion::rectangle(2, "far away", 100, 100, 100, 100));
  TEST_EQUAL(g.getNumberOfRegions(), 2u);
  TEST_EQUAL(g.getRegionPixels(2).size(), 0u);
}
END_SECTION

START_SECTION((regionOf()))
{
  MSImagingGeometry g;
  g.addPixel(0, 0, 0);
  g.addPixel(5, 5, 1);
  g.addRegion(MSImagingRegion::rectangle(1, "name", 0, 0, 1, 0));

  TEST_EQUAL(g.regionOf(0, 0), 1u);
  TEST_EQUAL(g.regionOf(5, 5), MSImagingGeometry::NO_REGION);   // exists but not owned
  TEST_EQUAL(g.regionOf(10, 10), MSImagingGeometry::NO_REGION); // never acquired
}
END_SECTION

START_SECTION((getRegionPixels()))
{
  MSImagingGeometry g;

  g.addPixel(0, 0, 1);
  g.addPixel(1, 0, 2);
  g.addRegion(MSImagingRegion::rectangle(1, "name", 0, 0, 1, 0));

  auto pixel_idx = g.getRegionPixels(1);
  TEST_EQUAL(pixel_idx[0], 0u); // pixel (0,0) is at position 0 in getPixels()
  TEST_EQUAL(pixel_idx[1], 1u); // pixel (1,0) is at position 1
}
END_SECTION

START_SECTION((getRegionSpectrumIndices()))
{
  MSImagingGeometry g;

  g.addPixel(0, 0, 1);
  g.addPixel(1, 0, 2);
  g.addRegion(MSImagingRegion::rectangle(1, "name", 0, 0, 1, 0));

  auto spec_idx = g.getRegionSpectrumIndices(1);
  TEST_EQUAL(spec_idx.size(), 2u);
  TEST_EQUAL(spec_idx[0], 1u);
  TEST_EQUAL(spec_idx[1], 2u);
}
END_SECTION


START_SECTION((region overlay : Mask region))
{
  MSImagingGeometry g;
  g.addPixel(10, 20, 1); // mask bit 0 (true)
  g.addPixel(11, 20, 2); // mask bit 1 (false) exists but unowned
  g.addPixel(11, 21, 3); // mask bit 3 (true)
  // 2x2 mask, origin (10,20): {true,false,false,true}
  g.addRegion(MSImagingRegion::fromMask(1, "m", 10, 20, 2, 2, std::vector<bool> {true, false, false, true}));
  TEST_EQUAL(g.regionOf(10, 20), 1u)                           // set bit -> owned
  TEST_EQUAL(g.regionOf(11, 20), MSImagingGeometry::NO_REGION) // the unowned pixel
  TEST_EQUAL(g.regionOf(11, 21), 1u)
  TEST_EQUAL(g.getRegionSpectrumIndices(1).size(), 2u) // region is 2x2 but only 2 spectra are set
}
END_SECTION

START_SECTION((removeRegion()))
{
  MSImagingGeometry g;
  g.addPixel(0, 0, 1);
  g.addPixel(5, 5, 2);
  g.addRegion(MSImagingRegion::rectangle(1, "A", 0, 0, 0, 0));
  g.addRegion(MSImagingRegion::rectangle(2, "B", 5, 5, 5, 5));
  g.removeRegion(1);
  TEST_EQUAL(g.getNumberOfRegions(), 1u);
  TEST_EQUAL(g.regionOf(0, 0), MSImagingGeometry::NO_REGION);
  TEST_EQUAL(g.regionOf(5, 5), 2u);
  TEST_EQUAL(g.getNumberOfPixels(), 2u); // removed region but NOT pixel
}
END_SECTION

START_SECTION((clearRegions()))
{
  MSImagingGeometry g;
  g.addPixel(0, 0, 1);
  g.addRegion(MSImagingRegion::rectangle(1, "A", 0, 0, 0, 0));
  g.clearRegions();
  TEST_EQUAL(g.getNumberOfRegions(), 0u);
  TEST_EQUAL(g.regionOf(0, 0), MSImagingGeometry::NO_REGION);
  TEST_EQUAL(g.getNumberOfPixels(), 1u);
}
END_SECTION

START_SECTION((getRegion()))
{
  MSImagingGeometry g;
  g.addRegion(MSImagingRegion::rectangle(1, "A", 0, 0, 1, 1));
  TEST_EQUAL(g.getRegion(1).getId(), 1u)
  TEST_EXCEPTION(Exception::ElementNotFound, g.getRegion(99))
  TEST_EXCEPTION(Exception::ElementNotFound, g.getRegionPixels(99))
  TEST_EXCEPTION(Exception::ElementNotFound, g.removeRegion(99))
}
END_SECTION

START_SECTION((membership staleness test))
{
  // we add a pixel after the region to ensure that state is live and not dependent on order of operations
  MSImagingGeometry g;
  g.addRegion(MSImagingRegion::rectangle(1, "A", 0, 0, 0, 0));
  g.addPixel(0, 0, 1);
  TEST_EQUAL(g.regionOf(0, 0), 1u);
  TEST_EQUAL(g.getRegionSpectrumIndices(1).size(), 1u);
}
END_SECTION

START_SECTION((addRegion rejects geometrically overlapping footprints regardless of pixels))
{
  MSImagingGeometry g;
  // NO pixels added at all
  g.addRegion(MSImagingRegion::rectangle(1, "A", 0, 0, 5, 5));
  TEST_EXCEPTION(Exception::InvalidValue,
                 g.addRegion(MSImagingRegion::rectangle(2, "B", 3, 3, 8, 8)));  // footprints overlap
  TEST_EQUAL(g.getNumberOfRegions(), 1u);   // B not added

  // a non-overlapping footprint is acceptable
  g.addRegion(MSImagingRegion::rectangle(3, "C", 100, 100, 110, 110));
  TEST_EQUAL(g.getNumberOfRegions(), 2u);
}
END_SECTION
START_SECTION((static MSImagingGeometry fromCoordinates(std::span<const CoordinateRecord> records, const BuildOptions& options)))
{
  // lowest z plane is mapped, origin is the minimum, raster is the bounding box
  {
    const vector<CoordinateRecord> records {rec(3, 5, 2, 0), rec(4, 5, 1, 1), rec(6, 7, 1, 2), rec(2, 9, 2, 3)};
    const MSImagingGeometry g = MSImagingGeometry::fromCoordinates(records, BuildOptions {PixelSize {10.0, 20.0, "micrometer"}});
    TEST_EQUAL(g.getRasterStamp() == (RasterStamp {3, 3, 4, 5, 1}), true)
    TEST_EQUAL(g.getWidth(), 3u)
    TEST_EQUAL(g.getHeight(), 3u)
    TEST_EQUAL(g.getNumberOfPixels(), 2u)
    TEST_EQUAL(g.find({0, 0}) == SpectrumIndex(1), true)
    TEST_EQUAL(g.find({2, 2}) == SpectrumIndex(2), true)
    TEST_EQUAL(g.getPixelOfSpectrum(SpectrumIndex(0)).has_value(), false)
    TEST_EQUAL(g.getPixelOfSpectrum(SpectrumIndex(3)).has_value(), false)
    TEST_REAL_SIMILAR(g.getPixelSizeX(), 10.0)
    TEST_REAL_SIMILAR(g.getPixelSizeY(), 20.0)
    TEST_EQUAL(g.getPixelSizeUnit(), "micrometer")
  }
  // coordinates below 1 become pixels
  {
    const vector<CoordinateRecord> records {rec(0, -2, 1, 0), rec(2, 1, 1, 1)};
    const MSImagingGeometry g = MSImagingGeometry::fromCoordinates(records, BuildOptions {});
    TEST_EQUAL(g.getRasterStamp() == (RasterStamp {3, 4, 0, -2, 1}), true)
    TEST_EQUAL(g.getPixelOfSpectrum(SpectrumIndex(0)).value().x, 0u)
    TEST_EQUAL(g.getPixelOfSpectrum(SpectrumIndex(0)).value().y, 0u)
    TEST_EQUAL(g.getPixelOfSpectrum(SpectrumIndex(1)).value().x, 2u)
    TEST_EQUAL(g.getPixelOfSpectrum(SpectrumIndex(1)).value().y, 3u)
    TEST_REAL_SIMILAR(g.getPixelSizeX(), -1.0)
    TEST_EQUAL(g.getPixelSizeUnit(), "unknown")
  }
  // a coordinate far from the others becomes a pixel, and the raster is the bounding box
  // (the rule for a grid declared by the file is tested with the loader in step 2b)
  {
    const vector<CoordinateRecord> records {rec(1, 1, 1, 0), rec(12, 1, 1, 1)};
    const MSImagingGeometry g = MSImagingGeometry::fromCoordinates(records, BuildOptions {});
    TEST_EQUAL(g.getWidth(), 12u)
    TEST_EQUAL(g.find({11, 0}) == SpectrumIndex(1), true)
  }
  // the first of two spectra at one coordinate keeps the pixel
  {
    const vector<CoordinateRecord> records {rec(1, 1, 1, 0), rec(1, 1, 1, 1)};
    const MSImagingGeometry g = MSImagingGeometry::fromCoordinates(records, BuildOptions {});
    TEST_EQUAL(g.getNumberOfPixels(), 1u)
    TEST_EQUAL(g.find({0, 0}) == SpectrumIndex(0), true)
    TEST_EQUAL(g.getPixelOfSpectrum(SpectrumIndex(1)).has_value(), false)
  }
  // a filtered record counts for the extent and gets no pixel
  {
    const vector<CoordinateRecord> records {rec(1, 1, 1, 0), rec(5, 3, 1, 1, true)};
    const MSImagingGeometry g = MSImagingGeometry::fromCoordinates(records, BuildOptions {});
    TEST_EQUAL(g.getWidth(), 5u)
    TEST_EQUAL(g.getHeight(), 3u)
    TEST_EQUAL(g.getNumberOfPixels(), 1u)
    TEST_EQUAL(g.find({4, 2}).has_value(), false)
    TEST_EQUAL(g.getPixelOfSpectrum(SpectrumIndex(1)).has_value(), false)
  }
  // a filtered record does not block a later spectrum at the same coordinate: that spectrum owns the pixel
  {
    const vector<CoordinateRecord> records {rec(1, 1, 1, 0, true), rec(1, 1, 1, 1)};
    const MSImagingGeometry g = MSImagingGeometry::fromCoordinates(records, BuildOptions {});
    TEST_EQUAL(g.getNumberOfPixels(), 1u)
    TEST_EQUAL(g.find({0, 0}) == SpectrumIndex(1), true)
    TEST_EQUAL(g.getPixelOfSpectrum(SpectrumIndex(0)).has_value(), false)
  }
  // records not in strictly ascending spectrum index
  {
    const vector<CoordinateRecord> unsorted {rec(1, 1, 1, 1), rec(2, 1, 1, 0)};
    TEST_EXCEPTION(Exception::InvalidValue, MSImagingGeometry::fromCoordinates(unsorted, BuildOptions {}))
    const vector<CoordinateRecord> repeated {rec(1, 1, 1, 0), rec(2, 1, 1, 0)};
    TEST_EXCEPTION(Exception::InvalidValue, MSImagingGeometry::fromCoordinates(repeated, BuildOptions {}))
  }
  // an extent of 2^32 is not representable as UInt
  {
    const Int lo = numeric_limits<Int>::min();
    const Int hi = numeric_limits<Int>::max();
    const vector<CoordinateRecord> span_x {rec(lo, 1, 1, 0), rec(hi, 1, 1, 1)};
    TEST_EXCEPTION(Exception::InvalidValue, MSImagingGeometry::fromCoordinates(span_x, BuildOptions {}))
    const vector<CoordinateRecord> span_y {rec(1, lo, 1, 0), rec(1, hi, 1, 1)};
    TEST_EXCEPTION(Exception::InvalidValue, MSImagingGeometry::fromCoordinates(span_y, BuildOptions {}))
  }
  // coordinates up to the largest Int round-trip
  {
    const Int hi = numeric_limits<Int>::max();
    const vector<CoordinateRecord> records {rec(hi - 1, 1, 1, 0), rec(hi, 1, 1, 1)};
    const MSImagingGeometry g = MSImagingGeometry::fromCoordinates(records, BuildOptions {});
    TEST_EQUAL(g.getWidth(), 2u)
    TEST_EQUAL(g.find({1, 0}) == SpectrumIndex(1), true)
    const FileCoord f = g.toFile(PixelCoord {1, 0});
    TEST_EQUAL(f.x, hi)
    const PixelCoord p = g.toPixel(f).value();
    TEST_EQUAL(p.x, 1u)
    TEST_EQUAL(p.y, 0u)
  }
  // extremes on a plane that is not mapped do not count for the raster
  {
    const Int lo = numeric_limits<Int>::min();
    const Int hi = numeric_limits<Int>::max();
    const vector<CoordinateRecord> records {rec(lo, 1, 2, 0), rec(3, 5, 1, 1), rec(6, 7, 1, 2), rec(hi, 1, 2, 3)};
    const MSImagingGeometry g = MSImagingGeometry::fromCoordinates(records, BuildOptions {});
    TEST_EQUAL(g.getRasterStamp() == (RasterStamp {4, 3, 3, 5, 1}), true)
  }
  // coordinates from the smallest Int round-trip
  {
    const Int lo = numeric_limits<Int>::min();
    const vector<CoordinateRecord> records {rec(lo, 1, 1, 0), rec(lo + 1, 1, 1, 1)};
    const MSImagingGeometry g = MSImagingGeometry::fromCoordinates(records, BuildOptions {});
    TEST_EQUAL(g.getWidth(), 2u)
    const FileCoord f0 = g.toFile(PixelCoord {0, 0});
    TEST_EQUAL(f0.x, lo)
    const PixelCoord p0 = g.toPixel(f0).value();
    TEST_EQUAL(p0.x, 0u)
    TEST_EQUAL(p0.y, 0u)
    const PixelCoord p1 = g.toPixel(FileCoord {lo + 1, 1, 1}).value();
    TEST_EQUAL(p1.x, 1u)
    TEST_EQUAL(p1.y, 0u)
  }
}
END_SECTION

START_SECTION((static MSImagingGeometry fromPixels(std::span<const Pixel> pixels, const PixelSize& pixel_size, std::optional<PixelCoord> raster_size, FileCoord file_origin)))
{
  const vector<MSImagingGeometry::Pixel> pixels {px(2, 1, 5), px(0, 3, 4)};
  const MSImagingGeometry g = MSImagingGeometry::fromPixels(pixels, PixelSize {});
  // raster is the bounding box from (0, 0); file origin (1, 1, 1) by default
  TEST_EQUAL(g.getRasterStamp() == (RasterStamp {3, 4, 1, 1, 1}), true)
  TEST_EQUAL(g.find({2, 1}) == SpectrumIndex(5), true)
  TEST_EQUAL(g.find({0, 3}) == SpectrumIndex(4), true)

  const MSImagingGeometry sized = MSImagingGeometry::fromPixels(pixels, PixelSize {}, PixelCoord {8, 6}, FileCoord {0, -1, 3});
  TEST_EQUAL(sized.getRasterStamp() == (RasterStamp {8, 6, 0, -1, 3}), true)

  const vector<MSImagingGeometry::Pixel> duplicate {px(1, 1, 0), px(1, 1, 1)};
  TEST_EXCEPTION(Exception::InvalidValue, MSImagingGeometry::fromPixels(duplicate, PixelSize {}))
  const vector<MSImagingGeometry::Pixel> outside {px(2, 0, 0)};
  TEST_EXCEPTION(Exception::InvalidValue, MSImagingGeometry::fromPixels(outside, PixelSize {}, PixelCoord {2, 2}))
  const vector<MSImagingGeometry::Pixel> one_spectrum {px(0, 0, 3), px(1, 0, 3)};
  TEST_EXCEPTION(Exception::InvalidValue, MSImagingGeometry::fromPixels(one_spectrum, PixelSize {}))

  // the file coordinate of the last cell, origin + extent - 1, must be an Int
  const Int hi = numeric_limits<Int>::max();
  const vector<MSImagingGeometry::Pixel> at_x1 {px(1, 0, 0)};
  TEST_EXCEPTION(Exception::InvalidValue, MSImagingGeometry::fromPixels(at_x1, PixelSize {}, nullopt, FileCoord {hi, 1, 1}))
  const vector<MSImagingGeometry::Pixel> at_y1 {px(0, 1, 0)};
  TEST_EXCEPTION(Exception::InvalidValue, MSImagingGeometry::fromPixels(at_y1, PixelSize {}, nullopt, FileCoord {1, hi, 1}))
  {
    const MSImagingGeometry gx = MSImagingGeometry::fromPixels(at_x1, PixelSize {}, nullopt, FileCoord {hi - 1, 1, 1});
    const FileCoord f = gx.toFile(PixelCoord {1, 0});
    TEST_EQUAL(f.x, hi)
    const PixelCoord p = gx.toPixel(f).value();
    TEST_EQUAL(p.x, 1u)
    TEST_EQUAL(p.y, 0u)
  }
  {
    const MSImagingGeometry gy = MSImagingGeometry::fromPixels(at_y1, PixelSize {}, nullopt, FileCoord {1, hi - 1, 1});
    const FileCoord f = gy.toFile(PixelCoord {0, 1});
    TEST_EQUAL(f.y, hi)
    const PixelCoord p = gy.toPixel(f).value();
    TEST_EQUAL(p.x, 0u)
    TEST_EQUAL(p.y, 1u)
  }
  // an axis of extent 0 has no last cell: any origin is accepted
  const vector<MSImagingGeometry::Pixel> none;
  TEST_EQUAL(MSImagingGeometry::fromPixels(none, PixelSize {}, nullopt, FileCoord {hi, hi, 1}).getWidth(), 0u)
  // with a given raster size, the last cell of each axis must be an Int too
  TEST_EXCEPTION(Exception::InvalidValue, MSImagingGeometry::fromPixels(none, PixelSize {}, PixelCoord {2, 1}, FileCoord {hi, 1, 1}))
  TEST_EXCEPTION(Exception::InvalidValue, MSImagingGeometry::fromPixels(none, PixelSize {}, PixelCoord {1, 2}, FileCoord {1, hi, 1}))
  TEST_EQUAL(MSImagingGeometry::fromPixels(none, PixelSize {}, PixelCoord {2, 1}, FileCoord {hi - 1, 1, 1}).toFile(PixelCoord {1, 0}).x, hi)
  // a pixel at the largest UInt infers an extent of 2^32, which is not representable as UInt
  const UInt umax = numeric_limits<UInt>::max();
  const vector<MSImagingGeometry::Pixel> wrap_x {px(umax, 0, 0)};
  TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidValue, MSImagingGeometry::fromPixels(wrap_x, PixelSize {}),
                              "the value 'x extent 4294967296' was used but is not valid; Raster extent along x is not representable as UInt")
  const vector<MSImagingGeometry::Pixel> wrap_y {px(0, umax, 0)};
  TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidValue, MSImagingGeometry::fromPixels(wrap_y, PixelSize {}),
                              "the value 'y extent 4294967296' was used but is not valid; Raster extent along y is not representable as UInt")
}
END_SECTION

START_SECTION((std::optional<SpectrumIndex> find(PixelCoord pixel) const noexcept))
{
  const vector<MSImagingGeometry::Pixel> pixels {px(0, 0, 0), px(1, 1, 1)};
  const MSImagingGeometry g = MSImagingGeometry::fromPixels(pixels, PixelSize {});
  TEST_EQUAL(g.find({1, 1}) == SpectrumIndex(1), true)
  TEST_EQUAL(g.find({1, 0}).has_value(), false) // empty cell
  TEST_EQUAL(g.find({5, 0}).has_value(), false) // outside the raster
}
END_SECTION

START_SECTION((std::optional<PixelCoord> getPixelOfSpectrum(SpectrumIndex spectrum_index) const noexcept))
{
  const vector<MSImagingGeometry::Pixel> pixels {px(2, 0, 7), px(0, 1, 3)};
  const MSImagingGeometry g = MSImagingGeometry::fromPixels(pixels, PixelSize {});
  for (const SpectrumIndex k : {SpectrumIndex(7), SpectrumIndex(3)})
  {
    TEST_EQUAL(g.find(g.getPixelOfSpectrum(k).value()) == k, true)
  }
  TEST_EQUAL(g.getPixelOfSpectrum(SpectrumIndex(0)).has_value(), false)
}
END_SECTION

START_SECTION((std::optional<PixelCoord> toPixel(FileCoord coord) const noexcept))
{
  const vector<CoordinateRecord> records {rec(4, 5, 2, 0), rec(6, 7, 2, 1)};
  const MSImagingGeometry g = MSImagingGeometry::fromCoordinates(records, BuildOptions {});
  const PixelCoord p = g.toPixel(FileCoord {5, 7, 2}).value();
  TEST_EQUAL(p.x, 1u)
  TEST_EQUAL(p.y, 2u)
  const FileCoord f = g.toFile(p);
  TEST_EQUAL(f.x, 5)
  TEST_EQUAL(f.y, 7)
  TEST_EQUAL(f.z, 2)
  TEST_EQUAL(g.toPixel(FileCoord {5, 7, 1}).has_value(), false) // other z plane
  TEST_EQUAL(g.toPixel(FileCoord {3, 5, 2}).has_value(), false) // outside the raster
  TEST_EQUAL(g.toPixel(FileCoord {7, 5, 2}).has_value(), false)
}
END_SECTION

START_SECTION((FileCoord toFile(PixelCoord pixel) const noexcept))
{
  const vector<MSImagingGeometry::Pixel> pixels {px(0, 0, 0)};
  const MSImagingGeometry g = MSImagingGeometry::fromPixels(pixels, PixelSize {}, PixelCoord {4, 3}, FileCoord {0, -2, 1});
  const FileCoord f = g.toFile(PixelCoord {3, 2});
  TEST_EQUAL(f.x, 3)
  TEST_EQUAL(f.y, 0)
  TEST_EQUAL(f.z, 1)
  const PixelCoord p = g.toPixel(f).value();
  TEST_EQUAL(p.x, 3u)
  TEST_EQUAL(p.y, 2u)
  // a cell inside the raster maps to an Int, up to the largest one
  const vector<MSImagingGeometry::Pixel> two {px(0, 0, 0), px(1, 0, 1)};
  const Int hi = numeric_limits<Int>::max();
  TEST_EQUAL(MSImagingGeometry::fromPixels(two, PixelSize {}, nullopt, FileCoord {hi - 1, 1, 1}).toFile(PixelCoord {1, 0}).x, hi)
}
END_SECTION

START_SECTION((MSImagingGeometry withPixelSize(double x, double y, const std::string& unit) const))
{
  const vector<MSImagingGeometry::Pixel> pixels {px(1, 0, 2)};
  const MSImagingGeometry g = MSImagingGeometry::fromPixels(pixels, PixelSize {}, PixelCoord {3, 2}, FileCoord {5, 6, 1});
  const MSImagingGeometry sized = g.withPixelSize(25.0, 30.0, "micrometer");
  TEST_REAL_SIMILAR(sized.getPixelSizeX(), 25.0)
  TEST_REAL_SIMILAR(sized.getPixelSizeY(), 30.0)
  TEST_EQUAL(sized.getPixelSizeUnit(), "micrometer")
  TEST_EQUAL(sized.getRasterStamp() == g.getRasterStamp(), true)
  TEST_EQUAL(sized.getNumberOfPixels(), 1u)
  TEST_EQUAL(sized.find({1, 0}) == SpectrumIndex(2), true)
  TEST_REAL_SIMILAR(g.getPixelSizeX(), -1.0) // the original is unchanged
}
END_SECTION

START_SECTION((RasterStamp getRasterStamp() const noexcept)) {NOT_TESTABLE} END_SECTION

START_SECTION((SpectrumIndex))
{
  static_assert(! std::is_convertible_v<Size, SpectrumIndex>);
  static_assert(! std::is_convertible_v<SpectrumIndex, Size>);
  TEST_EQUAL(SpectrumIndex().value(), 0u)
  SpectrumIndex k(4);
  TEST_EQUAL(k.value(), 4u)
  TEST_EQUAL(k == SpectrumIndex(4), true)
  TEST_EQUAL(k != SpectrumIndex(5), true)
  TEST_EQUAL(k < SpectrumIndex(5), true)
  TEST_EQUAL(k > SpectrumIndex(3), true)
  ++k;
  TEST_EQUAL(k.value(), 5u)
  TEST_EQUAL((k + 3).value(), 8u)
  TEST_EQUAL((k + (-2)).value(), 3u)
  TEST_EQUAL(SpectrumIndex(2) - SpectrumIndex(7), -5)
  TEST_EQUAL(SpectrumIndex(7) - SpectrumIndex(2), 5)
  TEST_EQUAL(SpectrumIndex(3) - SpectrumIndex(5), -2)
  TEST_EQUAL(SpectrumIndex(5) - SpectrumIndex(3), 2)
  // differences that do not fit std::ptrdiff_t wrap modulo 2^64
  TEST_EQUAL(SpectrumIndex(0) - SpectrumIndex(Size(1) << 63), numeric_limits<std::ptrdiff_t>::min())
  TEST_EQUAL(SpectrumIndex(numeric_limits<Size>::max()) - SpectrumIndex(0), -1)
}
END_SECTION

START_SECTION((RasterStamp::operator==))
{
  const RasterStamp a {3, 4, 1, 1, 1};
  TEST_EQUAL(a == (RasterStamp {3, 4, 1, 1, 1}), true)
  TEST_EQUAL(a == (RasterStamp {4, 4, 1, 1, 1}), false)
  TEST_EQUAL(a == (RasterStamp {3, 5, 1, 1, 1}), false)
  TEST_EQUAL(a == (RasterStamp {3, 4, 0, 1, 1}), false)
  TEST_EQUAL(a == (RasterStamp {3, 4, 1, 0, 1}), false)
  TEST_EQUAL(a == (RasterStamp {3, 4, 1, 1, 2}), false)
}
END_SECTION

/////////////////////////////////////////////////////////////
END_TEST
