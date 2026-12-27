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
#include <OpenMS/IMAGING/IMSImagingExperiment.h>
///////////////////////////

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/FORMAT/ImzMLFile.h>
#include <OpenMS/IMAGING/IonImageExtraction.h>
#include <OpenMS/IMAGING/MSImagingExperiment.h>
#include <OpenMS/IMAGING/MSImagingKeys.h>

#include <memory>
#include <utility>
#include <vector>

using namespace OpenMS;
using namespace std;

namespace
{
  // 3 x 2 raster, file origin (1, 1, 1); pixels (0, 0) -> 0, (2, 0) -> 1, (1, 1) -> 2; spectrum 3 has no pixel
  MSImagingExperiment makeFixture()
  {
    MSExperiment exp;
    for (int i = 0; i < 4; ++i)
    {
      MSSpectrum s;
      s.emplace_back(100.0 + i, 10.0 * (i + 1));
      exp.addSpectrum(s);
    }
    const vector<MSImagingGeometry::Pixel> pixels {{0, 0, SpectrumIndex(0)}, {2, 0, SpectrumIndex(1)}, {1, 1, SpectrumIndex(2)}};
    return MSImagingExperiment(std::move(exp), MSImagingGeometry::fromPixels(pixels, PixelSize {}, PixelCoord {3, 2}));
  }

  /// A test implementation of the interface over a vector of spectra that counts the spectra it reads and the calls of sumWindows_().
  class CountingExperiment final : public IMSImagingExperiment
  {
  public:
    explicit CountingExperiment(vector<MSSpectrum> spectra, MSImagingGeometry geometry = {})
      : spectra_(std::move(spectra)), geometry_(std::move(geometry)) {}
    Size getNrSpectra() const override { return spectra_.size(); }
    vector<CoordinateRecord> getCoordinates() const override { return {}; }
    const MSImagingGeometry& getGeometry() const override { return geometry_; }
    const ExperimentalSettings& getExperimentalSettings() const override { return settings_; }
    mutable Size reads = 0;
    mutable Size sum_calls = 0;

  protected:
    MSSpectrum getSpectrum_(SpectrumIndex k) const override
    {
      ++reads;
      return spectra_[k.value()];
    }
    unique_ptr<SpectrumCursor::Backend> makeCursorBackend_(SpectrumContent) const override { return make_unique<Backend>(*this); }
    void sumWindows_(std::span<const SpectrumIndex> spectra, std::span<const Size> rows, std::span<const PeakWindow> windows,
                     std::span<double> out) const override
    {
      ++sum_calls;
      IMSImagingExperiment::sumWindows_(spectra, rows, windows, out);
    }

  private:
    struct Backend : SpectrumCursor::Backend
    {
      explicit Backend(const CountingExperiment& e) : exp(e) {}
      const MSSpectrum& read(SpectrumIndex k) override
      {
        ++exp.reads;
        return exp.spectra_[k.value()];
      }
      const CountingExperiment& exp;
    };

    vector<MSSpectrum> spectra_;
    MSImagingGeometry geometry_;
    ExperimentalSettings settings_;
  };

  template <class E>
  concept CanOpenCursor = requires(E&& e) { std::forward<E>(e).openCursor(); };

  template <class E>
  concept CanStream = requires(E&& e) { std::forward<E>(e).spectra(); };
} // namespace

START_TEST(IMSImagingExperiment, "$Id$")

/////////////////////////////////////////////////////////////

const MSImagingExperiment fixture = makeFixture();
const IMSImagingExperiment& exp = fixture;

START_SECTION((MSSpectrum getSpectrum(SpectrumIndex k) const))
{
  MSSpectrum s = exp.getSpectrum(SpectrumIndex(3));
  TEST_REAL_SIMILAR(s[0].getMZ(), 103.0)
  // a copy: changing it leaves the experiment unchanged
  s[0].setMZ(1.0);
  TEST_REAL_SIMILAR(fixture.getMSExperiment()[3][0].getMZ(), 103.0)
  TEST_EXCEPTION(Exception::IndexOverflow, exp.getSpectrum(SpectrumIndex(4)))
}
END_SECTION

START_SECTION((std::optional<MSSpectrum> getSpectrum(PixelCoord pixel) const))
{
  const std::optional<MSSpectrum> acquired = exp.getSpectrum(PixelCoord {1, 1});
  TEST_EQUAL(acquired.has_value(), true)
  TEST_REAL_SIMILAR(acquired->front().getMZ(), 102.0)
  TEST_EQUAL(exp.getSpectrum(PixelCoord {1, 0}).has_value(), false) // not acquired
  TEST_EXCEPTION(Exception::IndexOverflow, exp.getSpectrum(PixelCoord {3, 0}))
  TEST_EXCEPTION(Exception::IndexOverflow, exp.getSpectrum(PixelCoord {0, 2}))
}
END_SECTION

START_SECTION((SpectrumCursor openCursor(SpectrumContent content) const&))
{
  SpectrumCursor cursor = exp.openCursor(SpectrumContent::Peaks);
  // opened over getNrSpectra() spectra
  TEST_EXCEPTION(Exception::IndexOverflow, cursor.read(SpectrumIndex(4)))
  // in memory the cursor returns a reference into storage
  TEST_EQUAL(&cursor.read(SpectrumIndex(2)), &fixture.getMSExperiment()[2])

  // opening a cursor on a temporary experiment is ill-formed
  static_assert(CanOpenCursor<const MSImagingExperiment&>);
  static_assert(CanOpenCursor<MSImagingExperiment&>);
  static_assert(! CanOpenCursor<MSImagingExperiment>);
  static_assert(! CanOpenCursor<const MSImagingExperiment&&>);
}
END_SECTION

START_SECTION((SpectrumRange spectra(SpectrumContent content) const&))
{
  // streaming over a temporary experiment is ill-formed
  static_assert(CanStream<const MSImagingExperiment&>);
  static_assert(! CanStream<MSImagingExperiment>);
  static_assert(! CanStream<const MSImagingExperiment&&>);

  Size count = 0;
  for (const SpectrumRange::Entry& e : exp.spectra())
  {
    TEST_EQUAL(e.index.value(), count)
    TEST_EQUAL(&e.spectrum, &fixture.getMSExperiment()[count])
    ++count;
  }
  TEST_EQUAL(count, 4u)
}
END_SECTION

START_SECTION((std::vector<SpectrumIndex> getSpectrumIndices(const MSImagingRegion& region) const))
{
  // a stamp of another raster: each of the five fields is compared
  for (int field = 0; field < 5; ++field)
  {
    RasterStamp other = exp.getGeometry().getRasterStamp();
    if (field == 0) other.width += 1;
    if (field == 1) other.height += 1;
    if (field == 2) other.origin_x = 0;
    if (field == 3) other.origin_y = 0;
    if (field == 4) other.z = 2;
    TEST_EXCEPTION(Exception::InvalidValue, exp.getSpectrumIndices(MSImagingRegion::rectangle(0, "r", 0, 0, 0, 0, other)))
  }
  // the matching stamp is accepted
  TEST_EQUAL(exp.getSpectrumIndices(MSImagingRegion::rectangle(0, "r", 0, 0, 0, 0, exp.getGeometry().getRasterStamp())).size(), 1u)

  // a region partly outside the raster: only the spectra inside, in pixel order
  const vector<SpectrumIndex> partly = exp.getSpectrumIndices(MSImagingRegion::rectangle(0, "r", 1, 0, 100, 100));
  TEST_EQUAL(partly.size(), 2u)
  ABORT_IF(partly.size() != 2)
  TEST_EQUAL(partly[0].value(), 1u)
  TEST_EQUAL(partly[1].value(), 2u)
  // bounds at the end of the UInt range
  const UInt umax = numeric_limits<UInt>::max();
  TEST_EQUAL(exp.getSpectrumIndices(MSImagingRegion::rectangle(0, "r", 0, 0, umax, umax)).size(), 3u)
  TEST_EQUAL(exp.getSpectrumIndices(MSImagingRegion::rectangle(0, "r", umax, umax, umax, umax)).size(), 0u)
  TEST_EQUAL(exp.getSpectrumIndices(MSImagingRegion::rectangle(0, "r", 1, 0, umax, 0)).size(), 1u) // (2, 0) only
  TEST_EQUAL(exp.getSpectrumIndices(MSImagingRegion::fromMask(0, "m", umax - 1, umax - 1, 2, 2, vector<bool>(4, true))).size(), 0u)
  // a mask partly outside the raster: bits at (1, 1) and (4, 3); only the first is a raster cell
  vector<bool> partly_mask(4 * 3, false);
  partly_mask.front() = true;
  partly_mask.back() = true;
  const vector<SpectrumIndex> clipped = exp.getSpectrumIndices(MSImagingRegion::fromMask(0, "m", 1, 1, 4, 3, std::move(partly_mask)));
  TEST_EQUAL(clipped.size(), 1u)
  ABORT_IF(clipped.size() != 1)
  TEST_EQUAL(clipped[0].value(), 2u) // pixel (1, 1)

  // a region without an acquired pixel: an empty list
  TEST_EQUAL(exp.getSpectrumIndices(MSImagingRegion::rectangle(0, "r", 1, 0, 1, 0)).size(), 0u)
  TEST_EQUAL(exp.getSpectrumIndices(MSImagingRegion::rectangle(0, "r", 10, 10, 20, 20)).size(), 0u)

  // an extraction with a region reads only the region's spectra: pixel (2, 0) holds spectrum 1 (m/z 101, intensity 20)
  const CountingExperiment counting(fixture.getMSExperiment().getSpectra(), fixture.getGeometry());
  const MSImagingRegion one_pixel = MSImagingRegion::rectangle(0, "r", 2, 0, 2, 0, fixture.getGeometry().getRasterStamp());
  const IonImageStack stack = extractIonImages(counting, one_pixel, vector<PeakWindow> {{99.5, 103.5}});
  TEST_EQUAL(counting.reads, 1u)
  TEST_REAL_SIMILAR(stack.image(0).getIntensity(2, 0), 20.0)
  TEST_REAL_SIMILAR(stack.image(0).getIntensity(0, 0), 0.0)
}
END_SECTION

START_SECTION((void sumWindows(std::span<const SpectrumIndex> spectra, std::span<const Size> rows, std::span<const PeakWindow> windows, std::span<double> out) const))
{
  const vector<SpectrumIndex> spectra {SpectrumIndex(3), SpectrumIndex(0)};
  const vector<Size> rows {0, 1};
  const vector<PeakWindow> windows {{99.5, 103.5}, {102.5, 103.5}};
  vector<double> out(4, -1.0);
  exp.sumWindows(spectra, rows, windows, out);
  TEST_REAL_SIMILAR(out[0], 40.0)
  TEST_REAL_SIMILAR(out[1], 10.0)
  TEST_REAL_SIMILAR(out[2], 40.0)
  TEST_REAL_SIMILAR(out[3], 0.0)
  TEST_EXCEPTION(Exception::InvalidParameter, exp.sumWindows(vector<SpectrumIndex> {SpectrumIndex(4)}, vector<Size> {0}, windows, out))
  TEST_EXCEPTION(Exception::InvalidParameter, exp.sumWindows(spectra, vector<Size> {0, 0}, windows, out))

  // the checks run before any read, and an empty window list reads nothing: an implementation that counts its reads
  const CountingExperiment counting(fixture.getMSExperiment().getSpectra());
  vector<double> counted(4, -1.0);
  counting.sumWindows(spectra, rows, windows, counted); // the default sumWindows_() reads through a cursor backend
  TEST_EQUAL(counting.reads, 2u)
  TEST_REAL_SIMILAR(counted[0], 40.0)
  counting.reads = 0;
  // the second spectrum is out of range: a version that read the first spectrum before checking would count 1
  TEST_EXCEPTION(Exception::InvalidParameter, counting.sumWindows(vector<SpectrumIndex> {SpectrumIndex(0), SpectrumIndex(4)}, rows, windows, counted))
  TEST_EXCEPTION(Exception::InvalidParameter, counting.sumWindows(spectra, vector<Size> {0, 0}, windows, counted))
  TEST_EXCEPTION(Exception::InvalidParameter, counting.sumWindows(spectra, rows, vector<PeakWindow> {{101.0, 100.0}}, counted))
  TEST_EQUAL(counting.reads, 0u)
  // the helper behind the default sumWindows_() also returns early for no window, so the test counts the calls of sumWindows_()
  counting.sum_calls = 0;
  counting.sumWindows(spectra, rows, vector<PeakWindow> {}, counted);
  TEST_EQUAL(counting.reads, 0u)
  TEST_EQUAL(counting.sum_calls, 0u)
}
END_SECTION

START_SECTION((void validate(const IMSImagingExperiment& experiment)))
{
  // passes on a loaded experiment
  MSImagingExperiment loaded;
  ImzMLFile().load(OPENMS_GET_TEST_DATA_PATH("ImzMLFile_1_Example_Continuous.imzML"), loaded);
  validate(loaded);

  // throws after a spectrum was removed through getMSExperiment()
  {
    MSImagingExperiment removed = loaded;
    removed.getMSExperiment().getSpectra().pop_back();
    TEST_EXCEPTION(Exception::InvalidValue, validate(removed))
  }
  // throws after a coordinate key was edited
  {
    MSImagingExperiment edited = loaded;
    edited.getMSExperiment()[4].setMetaValue(MSImagingKeys::COORDINATE_X, 100);
    TEST_EXCEPTION(Exception::InvalidValue, validate(edited))
  }
  // throws after spectra were reordered: every index stays in range
  {
    MSImagingExperiment reordered = loaded;
    std::swap(reordered.getMSExperiment()[0], reordered.getMSExperiment()[1]);
    TEST_EXCEPTION(Exception::InvalidValue, validate(reordered))
  }
  // skips a pixel whose spectrum has no coordinate keys
  {
    MSImagingExperiment unkeyed = loaded;
    MSSpectrum& s = unkeyed.getMSExperiment()[4];
    s.removeMetaValue(MSImagingKeys::COORDINATE_X);
    s.removeMetaValue(MSImagingKeys::COORDINATE_Y);
    s.removeMetaValue(MSImagingKeys::COORDINATE_Z);
    validate(unkeyed);
  }
  // an experiment built by hand, without coordinate keys
  validate(exp);
}
END_SECTION

/////////////////////////////////////////////////////////////
END_TEST
