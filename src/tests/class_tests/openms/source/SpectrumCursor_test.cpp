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
#include <OpenMS/IMAGING/SpectrumCursor.h>
///////////////////////////

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/IMAGING/IMSImagingExperiment.h>
#include <OpenMS/IMAGING/MSImagingExperiment.h>

#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

using namespace OpenMS;
using namespace std;

namespace
{
  /// A backend that decodes into one buffer, as an on-disc backend does: each read overwrites the previous spectrum.
  /// Counts its reads in @p reads and throws std::runtime_error when asked for index @p throw_at.
  struct BufferBackend : SpectrumCursor::Backend
  {
    explicit BufferBackend(Size& reads, Size throw_at = numeric_limits<Size>::max()) : reads_(reads), throw_at_(throw_at) {}
    const MSSpectrum& read(SpectrumIndex k) override
    {
      ++reads_;
      if (k.value() == throw_at_) throw runtime_error("read failed");
      buffer.clear(true);
      buffer.setRT(static_cast<double>(k.value()));
      return buffer;
    }
    MSSpectrum buffer;
    Size& reads_;
    Size throw_at_;
  };

  /// A test implementation of the interface: n spectra, an empty geometry, and a cursor backend made by @p make.
  class FakeExperiment final : public IMSImagingExperiment
  {
  public:
    FakeExperiment(Size n, function<unique_ptr<SpectrumCursor::Backend>()> make) : n_(n), make_(std::move(make)) {}
    Size getNrSpectra() const override { return n_; }
    vector<CoordinateRecord> getCoordinates() const override { return {}; }
    const MSImagingGeometry& getGeometry() const override { return geometry_; }
    const ExperimentalSettings& getExperimentalSettings() const override { return settings_; }

  protected:
    MSSpectrum getSpectrum_(SpectrumIndex) const override { return MSSpectrum(); }
    unique_ptr<SpectrumCursor::Backend> makeCursorBackend_(SpectrumContent) const override { return make_(); }

  private:
    Size n_;
    function<unique_ptr<SpectrumCursor::Backend>()> make_;
    MSImagingGeometry geometry_;
    ExperimentalSettings settings_;
  };

  template <class C>
  concept CanRead = requires(C&& c) { std::forward<C>(c).read(SpectrumIndex(0)); };

  template <class R>
  concept CanBegin = requires(R&& r) { std::forward<R>(r).begin(); };

  template <class C>
  concept CanCountSpectra = requires(const C& c) { c.getNrSpectra(); };

  MSImagingExperiment makeExperiment(Size n)
  {
    MSExperiment exp;
    for (Size i = 0; i < n; ++i)
    {
      MSSpectrum s;
      s.setRT(static_cast<double>(i));
      exp.addSpectrum(s);
    }
    return MSImagingExperiment(std::move(exp), MSImagingGeometry());
  }
} // namespace

START_TEST(SpectrumCursor, "$Id$")

/////////////////////////////////////////////////////////////

START_SECTION((SpectrumCursor IMSImagingExperiment::openCursor(SpectrumContent content) const&))
{
  // the constructor, the count and the range constructor are not public: a cursor comes from openCursor()
  static_assert(! std::is_constructible_v<SpectrumCursor, unique_ptr<SpectrumCursor::Backend>, Size>);
  static_assert(! CanCountSpectra<SpectrumCursor>);
  static_assert(! std::is_constructible_v<SpectrumRange, SpectrumCursor>);

  // a null backend throws
  const FakeExperiment null_backend(3, [] { return unique_ptr<SpectrumCursor::Backend>(); });
  TEST_EXCEPTION(Exception::NullPointer, (void)null_backend.openCursor())

  // the cursor is opened over getNrSpectra() spectra
  Size reads = 0;
  const FakeExperiment fake(3, [&reads] { return make_unique<BufferBackend>(reads); });
  SpectrumCursor cursor = fake.openCursor();
  const MSSpectrum& last = cursor.read(SpectrumIndex(2)); // outside the test macros, which evaluate their arguments more than once
  TEST_REAL_SIMILAR(last.getRT(), 2.0)
  TEST_EXCEPTION(Exception::IndexOverflow, cursor.read(SpectrumIndex(3)))
  TEST_EQUAL(reads, 1u)
}
END_SECTION

START_SECTION((const MSSpectrum& read(SpectrumIndex k) &))
{
  // reading from a temporary cursor is ill-formed
  static_assert(CanRead<SpectrumCursor&>);
  static_assert(! CanRead<SpectrumCursor>);
  static_assert(! CanRead<SpectrumCursor&&>);
  static_assert(! std::is_copy_constructible_v<SpectrumCursor>);
  static_assert(std::is_move_constructible_v<SpectrumCursor>);

  Size reads = 0;
  const FakeExperiment fake(3, [&reads] { return make_unique<BufferBackend>(reads); });
  SpectrumCursor cursor = fake.openCursor();
  // the reference is valid until the next read: it refers to the reused buffer
  const MSSpectrum& first = cursor.read(SpectrumIndex(1));
  TEST_REAL_SIMILAR(first.getRT(), 1.0)
  const MSSpectrum& second = cursor.read(SpectrumIndex(2));
  TEST_REAL_SIMILAR(second.getRT(), 2.0)
  TEST_EQUAL(&first, &second)

  // an index out of range throws before the backend is called
  TEST_EXCEPTION(Exception::IndexOverflow, cursor.read(SpectrumIndex(3)))
  TEST_EQUAL(reads, 2u)

  // a moved cursor keeps reading; the moved-from cursor throws NullPointer instead of reading
  SpectrumCursor moved = std::move(cursor);
  const MSSpectrum& after_move = moved.read(SpectrumIndex(0));
  TEST_REAL_SIMILAR(after_move.getRT(), 0.0)
  TEST_EXCEPTION(Exception::NullPointer, cursor.read(SpectrumIndex(0)))
  TEST_EQUAL(reads, 3u)
}
END_SECTION

START_SECTION((SpectrumRange))
{
  // the range visits every index once, in ascending order
  const MSImagingExperiment mie = makeExperiment(4);
  vector<Size> seen;
  for (const SpectrumRange::Entry& e : mie.spectra())
  {
    TEST_REAL_SIMILAR(e.spectrum.getRT(), static_cast<double>(e.index.value()))
    seen.push_back(e.index.value());
  }
  TEST_EQUAL(seen.size(), 4u)
  for (Size i = 0; i < seen.size(); ++i) TEST_EQUAL(seen[i], i)

  // through a buffer backend
  Size reads = 0;
  const FakeExperiment fake(3, [&reads] { return make_unique<BufferBackend>(reads); });
  {
    SpectrumRange range = fake.spectra();
    Size count = 0;
    for (auto it = range.begin(); it != range.end(); ++it)
    {
      TEST_EQUAL((*it).index.value(), count)
      TEST_REAL_SIMILAR((*it).spectrum.getRT(), static_cast<double>(count))
      ++count;
    }
    TEST_EQUAL(count, 3u)
    TEST_EQUAL(reads, 3u)
  }

  // begin() twice continues from the current position and does not read again; post-increment reads the next spectrum
  {
    reads = 0;
    SpectrumRange range = fake.spectra();
    auto it = range.begin();
    TEST_EQUAL((*it).index.value(), 0u)
    it++;
    TEST_EQUAL((*it).index.value(), 1u)
    TEST_REAL_SIMILAR((*it).spectrum.getRT(), 1.0)
    auto again = range.begin();
    TEST_EQUAL((*again).index.value(), 1u)
    TEST_EQUAL(reads, 2u)
  }

  // a read that throws leaves the range at its end, not with index and entry out of step
  {
    Size failing_reads = 0;
    const FakeExperiment failing(4, [&failing_reads] { return make_unique<BufferBackend>(failing_reads, 2); });
    SpectrumRange range = failing.spectra();
    auto it = range.begin();
    ++it;
    TEST_EQUAL((*it).index.value(), 1u)
    TEST_EXCEPTION(runtime_error, ++it)
    TEST_EQUAL(it == range.end(), true)
    TEST_EQUAL(failing_reads, 3u)

    // also when the first read throws
    const FakeExperiment failing_first(2, [&failing_reads] { return make_unique<BufferBackend>(failing_reads, 0); });
    SpectrumRange first = failing_first.spectra();
    TEST_EXCEPTION(runtime_error, first.begin())
    TEST_EQUAL(first.begin() == first.end(), true)
  }

  // no spectra: an empty range
  const MSImagingExperiment empty = makeExperiment(0);
  Size none = 0;
  for (const SpectrumRange::Entry& e : empty.spectra())
  {
    (void)e;
    ++none;
  }
  TEST_EQUAL(none, 0u)

  static_assert(std::input_iterator<SpectrumRange::iterator>);
  // the iterator points into the range: begin() on a temporary range is ill-formed, and the range is neither copied nor moved
  static_assert(CanBegin<SpectrumRange&>);
  static_assert(! CanBegin<SpectrumRange>);
  static_assert(! std::is_copy_constructible_v<SpectrumRange>);
  static_assert(! std::is_move_constructible_v<SpectrumRange>);
  static_assert(! std::is_move_assignable_v<SpectrumRange>);
}
END_SECTION

/////////////////////////////////////////////////////////////
END_TEST
