// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <extraction/IonGrid.h>
#include <ipf/RunInference.h>

#include <OpenMS/METADATA/Precursor.h>

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace OpenMS;
using namespace OpenMS::OpenDIA;

namespace
{
  void require(bool condition, const std::string& message)
  {
    if (!condition) throw std::runtime_error(message);
  }
  MSSpectrum ms2(double rt, double centre, double half, const std::vector<std::pair<double, float>>& peaks)
  {
    MSSpectrum s;
    s.setMSLevel(2);
    s.setRT(rt);
    Precursor p;
    p.setMZ(centre);
    p.setIsolationWindowLowerOffset(half);
    p.setIsolationWindowUpperOffset(half);
    s.setPrecursors({p});
    for (const auto& [mz, intensity] : peaks) s.push_back(Peak1D(mz, intensity));
    return s;
  }
}

int main()
{
  try
  {
    // Window 0: precursor 500, apex 100 s, +-16 s grid (1 s bins), boundaries 95..105, ions 300 and 400.
    // Window 1: precursor 700 (other isolation window), same RT, ion 300.
    IonGridCollector::Window w0;
    w0.precursor_mz = 500.0, w0.apex = 100.0, w0.half = 16.0, w0.rt_start = 95.0, w0.rt_end = 105.0, w0.ion_begin = 0, w0.ion_end = 2;
    IonGridCollector::Window w1 = w0;
    w1.precursor_mz = 700.0, w1.ion_begin = 2, w1.ion_end = 3;
    IonGridCollector grid({w0, w1}, {300.0, 400.0, 300.0}, 10.0);

    const double off = 300.0 * (1 + 2e-6);  // +2 ppm
    for (double rt : {80.0, 90.5, 100.2, 104.0, 117.0})
    {
      MSSpectrum s = ms2(rt, 500.0, 12.5, {{299.99, 50.0f}, {off, 1000.0f}, {400.0, 10.0f}, {400.01, 99.0f}});
      grid.consumeSpectrum(s);
      MSSpectrum other = ms2(rt + 0.1, 700.0, 12.5, {{300.0, 7.0f}});
      grid.consumeSpectrum(other);
    }
    // RT 80 is before the grid (84..116), RT 117 after it.
    require(grid.bin(0, 100.2) == 16 && grid.bin(0, 90.5) == 6 && grid.bin(0, 104.0) == 20, "bins");
    require(grid.sampled(0) == ((1u << 6) | (1u << 16) | (1u << 20)), "sampled bins of window 0");
    const auto& p300 = grid.profile(0);
    require(p300[16] == 1000.0f && p300[6] == 1000.0f && p300[20] == 1000.0f, "ion 300 intensity per bin (299.99 is outside 10 ppm)");
    float total = 0.0f;
    for (float v : p300) total += v;
    require(total == 3000.0f, "nothing outside the grid");
    require(grid.profile(1)[16] == 10.0f, "ion 400 (400.01 is outside 10 ppm)");
    // ppm sums only inside 95..105: two spectra.
    require(std::abs(grid.ppmSum(0) / grid.ppmWeight(0) - 2.0) < 1e-6 && grid.ppmWeight(0) == 2000.0, "ppm sums");
    // Window 1 only sees its own isolation window.
    require(grid.profile(2)[16] == 7.0f && grid.sampled(1) == ((1u << 6) | (1u << 16) | (1u << 20)), "window 1");

    // An isolating MS2 scan without peaks is sampled (its bin is a measured zero).
    {
      IonGridCollector empty_scan({w0}, {300.0, 400.0}, 10.0);
      MSSpectrum s = ms2(100.2, 500.0, 12.5, {});
      empty_scan.consumeSpectrum(s);
      require(empty_scan.sampled(0) == (1u << 16) && empty_scan.profile(0)[16] == 0.0f, "an empty scan marks its bin sampled");
    }

    MSSpectrum late = ms2(50.0, 500.0, 12.5, {});
    bool threw = false;
    try { grid.consumeSpectrum(late); }
    catch (const std::runtime_error&) { threw = true; }
    require(threw, "spectra out of RT order throw");

    threw = false;
    try { IonGridCollector bad({w0}, {400.0, 300.0}, 10.0); }
    catch (const std::invalid_argument&) { threw = true; }
    require(threw, "unsorted ions of a window throw");

    // A centroid midway between two ion centres 15 ppm apart is inside both inclusive 10 ppm extraction windows.
    // This is the near-isobaric case that the leave-one-out reference must exclude.
    const double a = 818.369563;
    const double b = a * (1.0 + 15e-6);
    const double shared = (a + b) / 2.0;
    IonGridCollector::Window overlap_window;
    overlap_window.precursor_mz = 500.0;
    overlap_window.apex = 100.0;
    overlap_window.half = 5.0;
    overlap_window.rt_start = 95.0;
    overlap_window.rt_end = 105.0;
    overlap_window.ion_begin = 0;
    overlap_window.ion_end = 2;
    IonGridCollector overlap_grid({overlap_window}, {a, b}, 10.0);
    for (double rt : {99.0, 100.0, 101.0})
    {
      MSSpectrum s = ms2(rt, 500.0, 12.5, {{shared, static_cast<float>(std::exp(-0.5 * (rt - 100.0) * (rt - 100.0)))}});
      overlap_grid.consumeSpectrum(s);
    }
    float overlap_a = 0.0f, overlap_b = 0.0f;
    for (std::size_t bin = 0; bin < IonGridCollector::BINS; ++bin)
    {
      overlap_a += overlap_grid.profile(0)[bin];
      overlap_b += overlap_grid.profile(1)[bin];
    }
    require(overlap_a > 0.0f && overlap_a == overlap_b, "one shared centroid is extracted into both overlapping ion profiles");
    require(OpenMS::OpenDIA::IPF::extractionIntervalsOverlap(a, b, 10.0), "overlapping extraction intervals are detected");

    // At 25 ppm separation, the midpoint is outside both 10 ppm windows.
    const double c = a * (1.0 + 25e-6);
    const double disjoint_midpoint = (a + c) / 2.0;
    IonGridCollector disjoint_grid({overlap_window}, {a, c}, 10.0);
    for (double rt : {99.0, 100.0, 101.0})
    {
      MSSpectrum s = ms2(rt, 500.0, 12.5, {{disjoint_midpoint, 1.0f}});
      disjoint_grid.consumeSpectrum(s);
    }
    float disjoint_a = 0.0f, disjoint_c = 0.0f;
    for (std::size_t bin = 0; bin < IonGridCollector::BINS; ++bin)
    {
      disjoint_a += disjoint_grid.profile(0)[bin];
      disjoint_c += disjoint_grid.profile(1)[bin];
    }
    require(disjoint_a == 0.0f && disjoint_c == 0.0f && !OpenMS::OpenDIA::IPF::extractionIntervalsOverlap(a, c, 10.0),
            "disjoint extraction intervals do not extract their midpoint");

    // Facing endpoints that round to the same value (400.004): the collector extracts a centroid there into both
    // profiles, so the guard has to report an overlap (|a - b| <= (a + b) ppm rounds the other way).
    const double e = 400.0, f = 400.00800008000084;
    IonGridCollector edge_grid({overlap_window}, {e, f}, 10.0);
    for (double rt : {99.0, 100.0, 101.0})
    {
      MSSpectrum s = ms2(rt, 500.0, 12.5, {{e + e * 10.0 * 1e-6, 1.0f}});
      edge_grid.consumeSpectrum(s);
    }
    float edge_e = 0.0f, edge_f = 0.0f;
    for (std::size_t bin = 0; bin < IonGridCollector::BINS; ++bin)
    {
      edge_e += edge_grid.profile(0)[bin];
      edge_f += edge_grid.profile(1)[bin];
    }
    require(edge_e > 0.0f && edge_f > 0.0f && OpenMS::OpenDIA::IPF::extractionIntervalsOverlap(e, f, 10.0),
            "a shared rounded endpoint counts as an overlap");
  }
  catch (const std::exception& e)
  {
    std::cerr << "FAILED: " << e.what() << '\n';
    return 1;
  }
  std::cout << "OpenDIAIonGrid_test passed\n";
  return 0;
}
