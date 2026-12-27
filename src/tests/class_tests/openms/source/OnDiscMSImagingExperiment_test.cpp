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
#include <OpenMS/IMAGING/OnDiscMSImagingExperiment.h>
///////////////////////////

#include "ImagingTestReader.h"

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/IMAGING/IonImageExtraction.h>
#include <OpenMS/IMAGING/IonImageStack.h>

#include <atomic>
#include <memory>
#include <set>
#include <thread>
#include <vector>

using namespace OpenMS;
using namespace std;

namespace
{
  vector<MSSpectrum> makeSpectra()
  {
    vector<MSSpectrum> spectra;
    for (int i = 0; i < 4; ++i)
    {
      MSSpectrum s;
      s.emplace_back(100.0 + i, 10.0 * (i + 1));
      s.emplace_back(200.0 + i, 1.0);
      s.setNativeID("spectrum=" + to_string(i));
      spectra.push_back(s);
    }
    return spectra;
  }

  // file coordinates (1, 1, 1) -> 0, (3, 1, 1) -> 1, (2, 2, 1) -> 2; spectrum 3 has no coordinate:
  // a 3 x 2 raster with origin (1, 1), pixels (0, 0) -> 0, (2, 0) -> 1, (1, 1) -> 2
  vector<CoordinateRecord> makeRecords()
  {
    return {{FileCoord {1, 1, 1}, SpectrumIndex(0)}, {FileCoord {3, 1, 1}, SpectrumIndex(1)}, {FileCoord {2, 2, 1}, SpectrumIndex(2)}};
  }

  shared_ptr<const ImagingTestReader> makeReader()
  {
    return make_shared<const ImagingTestReader>(makeSpectra(), makeRecords(), PixelSize {10.0, 20.0, "micrometer"});
  }
} // namespace

START_TEST(OnDiscMSImagingExperiment, "$Id$")

/////////////////////////////////////////////////////////////

START_SECTION((explicit OnDiscMSImagingExperiment(std::shared_ptr<const IMSImagingReader> reader)))
{
  const OnDiscMSImagingExperiment exp(makeReader());
  const MSImagingGeometry& g = exp.getGeometry();
  TEST_EQUAL(g.getWidth(), 3)
  TEST_EQUAL(g.getHeight(), 2)
  TEST_EQUAL(g.getNumberOfPixels(), 3)
  TEST_EQUAL(g.find(PixelCoord {0, 0})->value(), 0)
  TEST_EQUAL(g.find(PixelCoord {2, 0})->value(), 1)
  TEST_EQUAL(g.find(PixelCoord {1, 1})->value(), 2)
  TEST_EQUAL(g.find(PixelCoord {1, 0}).has_value(), false)
  TEST_REAL_SIMILAR(g.getPixelSizeX(), 10.0)
  TEST_REAL_SIMILAR(g.getPixelSizeY(), 20.0)
  TEST_EQUAL(g.getPixelSizeUnit(), "micrometer")
  TEST_EQUAL(g.getRasterStamp().origin_x, 1)
  TEST_EQUAL(g.getRasterStamp().origin_y, 1)
  TEST_EQUAL(g.getRasterStamp().z, 1)

  // a null reader
  TEST_EXCEPTION(Exception::NullPointer, OnDiscMSImagingExperiment {shared_ptr<const IMSImagingReader>()})

  // a record whose spectrum index is not below the reader's number of spectra
  vector<CoordinateRecord> out_of_range = makeRecords();
  out_of_range.push_back({FileCoord {3, 2, 1}, SpectrumIndex(4)});
  TEST_EXCEPTION(Exception::InvalidValue, OnDiscMSImagingExperiment(make_shared<const ImagingTestReader>(makeSpectra(), out_of_range)))

  // records out of order (rejected by MSImagingGeometry::fromCoordinates)
  vector<CoordinateRecord> out_of_order = makeRecords();
  swap(out_of_order[0], out_of_order[1]);
  TEST_EXCEPTION(Exception::InvalidValue, OnDiscMSImagingExperiment(make_shared<const ImagingTestReader>(makeSpectra(), out_of_order)))
}
END_SECTION

START_SECTION((OnDiscMSImagingExperiment(const OnDiscMSImagingExperiment&)))
{
  const OnDiscMSImagingExperiment exp(makeReader());
  const OnDiscMSImagingExperiment copy(exp);
  // copies share the geometry object
  TEST_EQUAL(&copy.getGeometry() == &exp.getGeometry(), true)
  TEST_EQUAL(&copy.getExperimentalSettings() == &exp.getExperimentalSettings(), true)
  TEST_EQUAL(copy.getNrSpectra(), 4)
  for (Size i = 0; i < 4; ++i)
  {
    TEST_EQUAL(copy.getSpectrum(SpectrumIndex(i)) == exp.getSpectrum(SpectrumIndex(i)), true)
  }
  // a move is a copy: the class has no move constructor, so std::move selects the copy constructor and
  // the source stays valid; the read of the source after the move is intended
  OnDiscMSImagingExperiment source(exp);
  const OnDiscMSImagingExperiment moved(std::move(source));
  TEST_EQUAL(&moved.getGeometry() == &exp.getGeometry(), true)
  TEST_EQUAL(source.getNrSpectra(), 4)
}
END_SECTION

START_SECTION((Size getNrSpectra() const))
{
  TEST_EQUAL(OnDiscMSImagingExperiment(makeReader()).getNrSpectra(), 4)
}
END_SECTION

START_SECTION((std::vector<CoordinateRecord> getCoordinates() const))
{
  const vector<CoordinateRecord> records = OnDiscMSImagingExperiment(makeReader()).getCoordinates();
  const vector<CoordinateRecord> expected = makeRecords();
  TEST_EQUAL(records.size(), expected.size())
  for (Size i = 0; i < expected.size(); ++i)
  {
    TEST_EQUAL(records[i].coord.x, expected[i].coord.x)
    TEST_EQUAL(records[i].coord.y, expected[i].coord.y)
    TEST_EQUAL(records[i].coord.z, expected[i].coord.z)
    TEST_EQUAL(records[i].spectrum_index.value(), expected[i].spectrum_index.value())
    TEST_EQUAL(records[i].filtered, false)
  }
}
END_SECTION

START_SECTION((const MSImagingGeometry& getGeometry() const))
{
  // tested in the constructor section
  const OnDiscMSImagingExperiment exp(makeReader());
  validate(exp); // the geometry was built from the reader's records
}
END_SECTION

START_SECTION((const ExperimentalSettings& getExperimentalSettings() const))
{
  const shared_ptr<const ImagingTestReader> reader = makeReader();
  const OnDiscMSImagingExperiment exp(reader);
  TEST_EQUAL(&exp.getExperimentalSettings() == &reader->getExperimentalSettings(), true)
  TEST_EQUAL(exp.getExperimentalSettings().getComment(), "ImagingTestReader")
}
END_SECTION

START_SECTION(([EXTRA] spectra, cursors and window sums come from the reader))
{
  const shared_ptr<const ImagingTestReader> reader = makeReader();
  const OnDiscMSImagingExperiment exp(reader);
  const vector<MSSpectrum> spectra = makeSpectra();
  TEST_EQUAL(exp.getSpectrum(SpectrumIndex(3)) == spectra[3], true)
  TEST_EXCEPTION(Exception::IndexOverflow, exp.getSpectrum(SpectrumIndex(4)))
  TEST_EQUAL(exp.getSpectrum(PixelCoord {1, 1}) == spectra[2], true)
  TEST_EQUAL(exp.getSpectrum(PixelCoord {1, 0}).has_value(), false)

  SpectrumCursor cursor = exp.openCursor(SpectrumContent::Peaks);
  TEST_EQUAL(reader->last_content.load(), static_cast<unsigned>(SpectrumContent::Peaks))
  TEST_EQUAL(cursor.read(SpectrumIndex(1)) == spectra[1], true)
  TEST_EXCEPTION(Exception::IndexOverflow, cursor.read(SpectrumIndex(4)))
  // a reader whose makeCursorBackend() returns null
  const shared_ptr<ImagingTestReader> no_backend = make_shared<ImagingTestReader>(makeSpectra(), makeRecords());
  no_backend->null_backends = true;
  const OnDiscMSImagingExperiment no_backend_exp(no_backend);
  TEST_EXCEPTION(Exception::NullPointer, (void)no_backend_exp.openCursor())

  Size visited = 0;
  for (auto [k, s] : exp.spectra())
  {
    TEST_EQUAL(s == spectra[k.value()], true)
    ++visited;
  }
  TEST_EQUAL(visited, 4)

  // sumWindows is passed through to the reader
  const vector<PeakWindow> windows {PeakWindow {99.0, 103.5}};
  const IonImageStack stack = extractIonImages(exp, windows);
  TEST_EQUAL(reader->sum_windows_calls.load(), 1)
  TEST_REAL_SIMILAR(stack.getData()[0], 10.0)     // (0, 0): spectrum 0
  TEST_REAL_SIMILAR(stack.getData()[2], 20.0)     // (2, 0): spectrum 1
  TEST_REAL_SIMILAR(stack.getData()[3 + 1], 30.0) // (1, 1): spectrum 2
  TEST_EQUAL(stack.getMask()[1], false)
}
END_SECTION

START_SECTION(([EXTRA] two experiments built from one reader return the same spectra))
{
  const shared_ptr<const ImagingTestReader> reader = makeReader();
  const OnDiscMSImagingExperiment a(reader);
  const OnDiscMSImagingExperiment b(reader);
  for (Size i = 0; i < a.getNrSpectra(); ++i)
  {
    TEST_EQUAL(a.getSpectrum(SpectrumIndex(i)) == b.getSpectrum(SpectrumIndex(i)), true)
  }
  TEST_EQUAL(a.getGeometry().getRasterStamp() == b.getGeometry().getRasterStamp(), true)
}
END_SECTION

START_SECTION(([EXTRA] a cursor still reads after the experiment it came from is destroyed))
{
  shared_ptr<const ImagingTestReader> reader = makeReader();
  const weak_ptr<const ImagingTestReader> watch = reader;
  unique_ptr<OnDiscMSImagingExperiment> exp = make_unique<OnDiscMSImagingExperiment>(std::move(reader));
  SpectrumCursor cursor = exp->openCursor();
  exp.reset();
  TEST_EQUAL(watch.expired(), false) // the cursor holds the last share of the reader
  TEST_EQUAL(cursor.read(SpectrumIndex(2)) == makeSpectra()[2], true)
  {
    SpectrumCursor last = std::move(cursor);
  }
  TEST_EQUAL(watch.expired(), true)
}
END_SECTION

START_SECTION(([EXTRA] several threads with one cursor each return the spectra of a serial read))
{
  const OnDiscMSImagingExperiment exp(makeReader());
  vector<MSSpectrum> serial;
  for (auto [k, s] : exp.spectra()) serial.push_back(s);

  constexpr Size n_threads = 8, n_rounds = 200;
  vector<vector<MSSpectrum>> results(n_threads);
  vector<int> failed(n_threads, 0);
  // the address of the spectrum each thread's cursor returns: the buffer of the test backend, one per backend
  vector<const MSSpectrum*> buffers(n_threads, nullptr);
  atomic<Size> finished {0};
  vector<thread> threads;
  for (Size t = 0; t < n_threads; ++t)
  {
    threads.emplace_back([&exp, &results, &failed, &buffers, &finished, t]() {
      try
      {
        SpectrumCursor cursor = exp.openCursor();
        const Size n = exp.getNrSpectra();
        for (Size r = 0; r < n_rounds; ++r)
        {
          // each thread starts at another spectrum
          for (Size j = 0; j < n; ++j)
          {
            const Size k = (j + t) % n;
            const MSSpectrum& s = cursor.read(SpectrumIndex(k));
            if (r == 0 && j == 0) buffers[t] = &s;
            if (r == 0) results[t].push_back(s);
            else if (! (s == results[t][j])) failed[t] = 1;
          }
        }
        // keep the cursor until every thread has read, so that no two cursors' backends can share an address
        ++finished;
        while (finished.load() < n_threads) this_thread::yield();
      }
      catch (...)
      {
        failed[t] = 1;
        ++finished;
      }
    });
  }
  for (thread& th : threads) th.join();
  // every cursor had its own backend
  TEST_EQUAL(set<const MSSpectrum*>(buffers.begin(), buffers.end()).size(), n_threads)
  for (Size t = 0; t < n_threads; ++t)
  {
    TEST_EQUAL(failed[t], 0)
    TEST_EQUAL(results[t].size(), serial.size())
    for (Size j = 0; j < results[t].size(); ++j)
    {
      TEST_EQUAL(results[t][j] == serial[(j + t) % serial.size()], true)
    }
  }
}
END_SECTION

/////////////////////////////////////////////////////////////
END_TEST
