// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
#include <calibration/PanelSearch.h>

#include <OpenMS/IONMOBILITY/IMDataConverter.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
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
  void require(bool value, const std::string& message)
  {
    if (!value) throw std::runtime_error("OpenDIAPanelSearch test failed: " + message);
  }

  /// Precursor i: m/z 500 + i (all in the window 495-560 except the last), six fragments 300 + 50 f + 0.1 i.
  struct SyntheticLibrary
  {
    std::size_t n;
    std::vector<double> im = {};  ///< Library 1/K0 per precursor (none if empty)
    bool operator()(std::uint32_t i, double& precursor_mz, double& precursor_im, std::vector<double>& mz) const
    {
      if (i >= n) return false;
      precursor_mz = i + 1 == n ? 700.0 : 500.0 + i;
      precursor_im = im.empty() ? -1.0 : im[i];
      for (std::size_t f = 6; f-- > 0;) mz.push_back(300.0 + 50.0 * f + 0.1 * i);  // unsorted on purpose
      return true;
    }
  };

  MSSpectrum spectrum(double rt, const std::vector<std::pair<double, double>>& peaks, double lower = 495.0, double upper = 560.0)
  {
    MSSpectrum s;
    s.setMSLevel(2);
    s.setRT(rt);
    Precursor p;
    p.setMZ(0.5 * (lower + upper));
    p.setIsolationWindowLowerOffset(0.5 * (upper - lower));
    p.setIsolationWindowUpperOffset(0.5 * (upper - lower));
    s.setPrecursors({p});
    for (const auto& [mz, intensity] : peaks) s.emplace_back(mz, intensity);
    s.sortByPosition();
    return s;
  }

  /// A spectrum of the window 495-560 at mobility 1.0 +- 0.05, with a 1/K0 value per peak.
  MSSpectrum spectrumWithIM(const std::vector<std::pair<double, float>>& peaks)
  {
    MSSpectrum s;
    s.setMSLevel(2);
    s.setType(SpectrumSettings::SpectrumType::PROFILE);
    s.setIMPeakType(IMPeakType::IM_PROFILE);
    s.setRT(100.0);
    Precursor p;
    p.setMZ(527.5);
    p.setIsolationWindowLowerOffset(32.5);
    p.setIsolationWindowUpperOffset(32.5);
    p.setDriftTime(1.0);
    p.setDriftTimeWindowLowerOffset(0.05);
    p.setDriftTimeWindowUpperOffset(0.05);
    s.setPrecursors({p});
    DataArrays::FloatDataArray im;
    IMDataConverter::setIMUnit(im, DriftTimeUnit::VSSC);
    for (const auto& [mz, mobility] : peaks)
    {
      s.emplace_back(mz, 100.0);
      im.push_back(mobility);
    }
    s.getFloatDataArrays().push_back(std::move(im));
    return s;
  }

  /// Peaks at the first @p k fragments of precursor @p i, shifted by @p ppm.
  std::vector<std::pair<double, double>> fragments(std::uint32_t i, std::size_t k, double intensity, double ppm = 0.0)
  {
    std::vector<std::pair<double, double>> out;
    for (std::size_t f = 0; f < k; ++f)
    {
      const double mz = 300.0 + 50.0 * f + 0.1 * i;
      out.emplace_back(mz * (1.0 + ppm * 1e-6), intensity);
    }
    return out;
  }
}

int main()
{
  // Ten pairs: (0, 1), (2, 3), ..., (18, 19); precursor 19 is outside the window.
  const std::size_t n = 20;
  PanelSearch::Pairs pairs;
  for (std::uint32_t k = 0; k < n / 2; ++k) pairs.emplace_back(2 * k, 2 * k + 1);

  {
    PanelSearch search(pairs, SyntheticLibrary{n}, 15.0);
    // Pair 1: its target matches 6 fragments (the top member). Pair 3: its decoy matches 5. Pair 5: its target matches
    // only 2 (below MIN_MATCHES). Pair 9: the decoy (outside the window) matches 6, the target nothing.
    auto a = fragments(2, 6, 1000.0, 5.0);
    for (const auto& p : fragments(7, 5, 100.0, -5.0)) a.push_back(p);
    for (const auto& p : fragments(10, 2, 1e6)) a.push_back(p);
    for (const auto& p : fragments(19, 6, 1e6)) a.push_back(p);
    MSSpectrum s = spectrum(100.0, a);
    search.consumeSpectrum(s);
    // A second spectrum of the same window: pair 3's decoy matches 4 and is the top member there.
    MSSpectrum t = spectrum(101.0, fragments(7, 4, 10.0));
    search.consumeSpectrum(t);
    // An MS1 spectrum and a spectrum without a window are ignored.
    MSSpectrum ms1 = spectrum(102.0, fragments(0, 6, 1e6));
    ms1.setMSLevel(1);
    search.consumeSpectrum(ms1);
    MSSpectrum none = spectrum(103.0, fragments(0, 6, 1e6));
    none.setPrecursors({});
    search.consumeSpectrum(none);
    search.finish();

    require(search.scoredPairs() == 2, "scored pairs " + std::to_string(search.scoredPairs()));
    require(std::isfinite(search.score(1, 0)) && std::isfinite(search.score(3, 1)), "scored members");
    require(!std::isfinite(search.score(5, 0)) && !std::isfinite(search.score(9, 1)), "2 matches or outside the window scored");
    const auto panel = search.panel(10);
    require(panel.size() == 2 && panel[0] == pairs[1] && panel[1] == pairs[3], "panel of all scored pairs, input order");
    const auto top = search.panel(1);
    require(top.size() == 1 && top[0] == pairs[1], "top pair by score");
  }

  {
    // The binomial score: -log10 P(X >= k), X ~ Binomial(n, p).
    require(std::fabs(PanelSearch::binomialScore(1, 1, 0.01) - 2.0) < 0.01, "binomial n=1 k=1");
    require(std::fabs(PanelSearch::binomialScore(2, 2, 0.1) - 2.0) < 0.01, "binomial n=2 k=2");
    require(std::fabs(PanelSearch::binomialScore(3, 1, 0.5) + std::log10(0.875)) < 0.005, "binomial n=3 k=1");
    require(PanelSearch::binomialScore(10, 5, 0.01) > PanelSearch::binomialScore(10, 4, 0.01), "score grows with k");
    require(PanelSearch::binomialScore(10, 4, 0.01) > PanelSearch::binomialScore(20, 4, 0.01), "score falls with n");
    require(PanelSearch::binomialScore(10, 4, 0.01) > PanelSearch::binomialScore(10, 4, 0.02), "score falls with p");
  }

  {
    // n counts the fragments inside the m/z range of the spectrum: 3 of 6 fragments of precursor 4 at 300.4-400.4.
    PanelSearch search(pairs, SyntheticLibrary{n}, 15.0);
    MSSpectrum s = spectrum(100.0, fragments(4, 3, 100.0));
    search.consumeSpectrum(s);
    search.finish();
    const double p = 3.0 * 2.0 * 15.0e-6 * 0.5 * (300.4 + 400.4) / 100.0;
    require(search.score(2, 0) == PanelSearch::binomialScore(3, 3, p), "n is not the fragments in the m/z range");
    // A second peak 1 ppm from each peak (the same ion in another scan) joins its cluster: p grows by 1/30 only.
    PanelSearch twice(pairs, SyntheticLibrary{n}, 15.0);
    auto a = fragments(4, 3, 100.0);
    for (const auto& peak : fragments(4, 3, 100.0, 1.0)) a.push_back(peak);
    MSSpectrum t = spectrum(100.0, a);
    twice.consumeSpectrum(t);
    twice.finish();
    require(twice.score(2, 0) == PanelSearch::binomialScore(3, 3, p * 31.0 / 30.0), "close peaks counted apart in p");
  }

  {
    // Only the top member of a spectrum enters the panel: pair 2's target (6 matches) and pair 4's target (4 matches)
    // are both scored, but pair 4 is not in the panel.
    PanelSearch search(pairs, SyntheticLibrary{n}, 15.0);
    auto a = fragments(4, 6, 100.0);
    for (const auto& p : fragments(8, 4, 100.0)) a.push_back(p);
    MSSpectrum s = spectrum(100.0, a);
    search.consumeSpectrum(s);
    search.finish();
    require(std::isfinite(search.score(2, 0)) && std::isfinite(search.score(4, 0)), "both members scored");
    require(search.score(2, 0) > search.score(4, 0), "6 matches below 4 matches");
    require(search.scoredPairs() == 1, "a member that is not on top counted");
    const auto panel = search.panel(10);
    require(panel.size() == 1 && panel[0] == pairs[2], "panel not of the top members");
  }

  {
    // Ion mobility (each ion in two scans 0.002 apart): the window keeps the peaks inside 1.0 +- 0.05, with or without
    // slices. Precursor 2 at 1.0 is found, precursor 4 at 1.2 is outside the window. In slices of 0.015, the 4 ions of
    // precursor 6 at 0.96 and precursor 8 at 1.04 are in different slices, so each is the top member of its slice;
    // without slices one spectrum has one top member. Precursor 10 has single-scan peaks only (ion events, dropped).
    std::vector<std::pair<double, float>> peaks;
    const auto ion = [&](std::uint32_t precursor, std::size_t count, float mobility)
    {
      for (const auto& [mz, intensity] : fragments(precursor, count, 1.0))
      {
        peaks.emplace_back(mz, mobility);
        peaks.emplace_back(mz, mobility + 0.002f);
      }
    };
    ion(2, 6, 1.0f);
    ion(4, 6, 1.2f);
    ion(6, 4, 0.96f);
    ion(8, 4, 1.04f);
    for (const auto& [mz, intensity] : fragments(10, 6, 1.0)) peaks.emplace_back(mz, 0.99f);
    PanelSearch sliced(pairs, SyntheticLibrary{n}, 15.0, 0.015), whole(pairs, SyntheticLibrary{n}, 15.0);
    MSSpectrum s = spectrumWithIM(peaks), t = spectrumWithIM(peaks);
    sliced.consumeSpectrum(s);
    whole.consumeSpectrum(t);
    sliced.finish();
    whole.finish();
    require(!std::isfinite(sliced.score(2, 0)) && !std::isfinite(whole.score(2, 0)), "peaks outside the window mobility used");
    require(std::isfinite(sliced.score(1, 0)) && std::isfinite(whole.score(1, 0)), "precursor in the window mobility not found");
    require(!std::isfinite(sliced.score(5, 0)) && !std::isfinite(whole.score(5, 0)), "single-scan peaks matched");
    const auto panel = sliced.panel(10);
    require(panel.size() == 3 && panel[0] == pairs[1] && panel[1] == pairs[3] && panel[2] == pairs[4], "slices not searched alone");
    require(whole.panel(10).size() == 1, "a spectrum without slices has more than one top member");

    // A scalar VSSC value must constrain matching without triggering per-peak singleton filtering.
    std::vector<double> scalar_library_im(n, -1.0);
    scalar_library_im[2] = 1.0;
    scalar_library_im[4] = 1.2;
    PanelSearch scalar(pairs, SyntheticLibrary{n, scalar_library_im}, 15.0, 0.015, 0.02);
    MSSpectrum scalar_spectrum = spectrumWithIM(peaks);
    scalar_spectrum.getFloatDataArrays().clear();
    scalar_spectrum.setDriftTime(1.0);
    scalar_spectrum.setDriftTimeUnit(DriftTimeUnit::VSSC);
    scalar.consumeSpectrum(scalar_spectrum);
    scalar.finish();
    require(std::isfinite(scalar.score(1, 0)), "scalar VSSC mobility not matched");
    require(!std::isfinite(scalar.score(2, 0)), "scalar VSSC mobility did not filter the precursor");

    MSSpectrum invalid_rt = spectrum(104.0, fragments(2, 6, 100.0));
    invalid_rt.setRT(std::numeric_limits<double>::quiet_NaN());
    PanelSearch no_invalid_rt(pairs, SyntheticLibrary{n}, 15.0);
    no_invalid_rt.consumeSpectrum(invalid_rt);
    no_invalid_rt.finish();
    require(no_invalid_rt.scoredPairs() == 0, "nonfinite RT entered the search");

    bool rejected_infinite_slice = false;
    try
    {
      PanelSearch{pairs, SyntheticLibrary{n}, 15.0, std::numeric_limits<double>::infinity()};
    }
    catch (const std::invalid_argument&)
    {
      rejected_infinite_slice = true;
    }
    require(rejected_infinite_slice, "infinite mobility slice accepted");

    PanelSearch centroid(pairs, SyntheticLibrary{n}, 15.0, 0.015);
    MSSpectrum centroid_spectrum = spectrumWithIM([&]
    {
      std::vector<std::pair<double, float>> single_scan;
      for (const auto& [mz, intensity] : fragments(10, 6, 1.0)) single_scan.emplace_back(mz, 0.99f);
      return single_scan;
    }());
    centroid_spectrum.setType(SpectrumSettings::SpectrumType::CENTROID);
    centroid_spectrum.setIMPeakType(IMPeakType::IM_CENTROIDED);
    centroid.consumeSpectrum(centroid_spectrum);
    centroid.finish();
    require(std::isfinite(centroid.score(5, 0)), "centroided singleton mobility clusters retained");

    // Library 1/K0 with a tolerance of 0.02: precursor 6 (ions at 0.96) has library 1.04 and precursor 8 (ions at 1.04)
    // has library 0.96, so the slices of their ions miss them. Precursor 2 (ions and library at 1.0) is found. With a
    // tolerance of 0.2 all three are found.
    std::vector<double> im(n, -1.0);
    im[2] = 1.0;
    im[6] = 1.04;
    im[8] = 0.96;
    PanelSearch banded(pairs, SyntheticLibrary{n, im}, 15.0, 0.015, 0.02);
    MSSpectrum u = spectrumWithIM(peaks);
    banded.consumeSpectrum(u);
    banded.finish();
    require(std::isfinite(banded.score(1, 0)), "precursor at its library mobility not found");
    require(!std::isfinite(banded.score(3, 0)) && !std::isfinite(banded.score(4, 0)), "slice matched far from the library mobility");
    PanelSearch loose(pairs, SyntheticLibrary{n, im}, 15.0, 0.015, 0.2);
    MSSpectrum v = spectrumWithIM(peaks);
    loose.consumeSpectrum(v);
    loose.finish();
    require(std::isfinite(loose.score(3, 0)) && std::isfinite(loose.score(4, 0)), "wide mobility tolerance missed a member");
  }

  {
    // max_clusters keeps the most intense clusters: 6 intense fragments of precursor 4 and the 4 weak fragments of
    // precursor 8. With 6 clusters kept, precursor 8 is not matched and p is smaller, so precursor 4 scores higher.
    auto a = fragments(4, 6, 1000.0);
    for (const auto& p : fragments(8, 4, 1.0)) a.push_back(p);
    PanelSearch all(pairs, SyntheticLibrary{n}, 15.0), top(pairs, SyntheticLibrary{n}, 15.0, 0.0, 0.0, 1, 6);
    MSSpectrum s = spectrum(100.0, a), t = spectrum(100.0, a);
    all.consumeSpectrum(s);
    top.consumeSpectrum(t);
    all.finish();
    top.finish();
    require(std::isfinite(all.score(4, 0)) && !std::isfinite(top.score(4, 0)), "weak clusters kept");
    require(top.score(2, 0) > all.score(2, 0), "fewer clusters did not lower p");
  }

  {
    // Out of tolerance (20 ppm at 15 ppm) is no match.
    PanelSearch search(pairs, SyntheticLibrary{n}, 15.0);
    MSSpectrum s = spectrum(100.0, fragments(4, 6, 1000.0, 20.0));
    search.consumeSpectrum(s);
    search.finish();
    require(search.scoredPairs() == 0, "20 ppm matched at 15 ppm");
  }

  {
    // A fragment matched by two peaks counts once: 2 fragments with duplicates stay below MIN_MATCHES.
    PanelSearch search(pairs, SyntheticLibrary{n}, 15.0);
    auto a = fragments(4, 2, 1000.0, 3.0);
    for (const auto& p : fragments(4, 2, 1000.0, -3.0)) a.push_back(p);
    MSSpectrum s = spectrum(100.0, a);
    search.consumeSpectrum(s);
    search.finish();
    require(search.scoredPairs() == 0, "duplicate peaks counted twice");
  }

  {
    // Ties: the earlier pair.
    PanelSearch search(pairs, SyntheticLibrary{n}, 15.0);
    auto a = fragments(6, 4, 100.0);
    for (const auto& p : fragments(8, 4, 100.0)) a.push_back(p);
    MSSpectrum s = spectrum(100.0, a);
    search.consumeSpectrum(s);
    search.finish();
    const auto top = search.panel(1);
    require(top.size() == 1 && top[0] == pairs[3], "tie to the earlier pair");
  }

  {
    // More spectra than one batch, on 4 threads: the same scores as on one thread, and finish() is required.
    std::vector<MSSpectrum> spectra;
    for (std::size_t i = 0; i < 3000; ++i)
      spectra.push_back(spectrum(static_cast<double>(i), fragments(static_cast<std::uint32_t>(i % 19), 3 + i % 4, 1.0 + static_cast<double>(i))));
    PanelSearch one(pairs, SyntheticLibrary{n}, 15.0), four(pairs, SyntheticLibrary{n}, 15.0, 0.0, 0.0, 4);
    for (auto s : spectra) one.consumeSpectrum(s);
    for (auto s : spectra) four.consumeSpectrum(s);
    bool unfinished = false;
    try
    {
      (void)four.panel(1);
    }
    catch (const std::logic_error&)
    {
      unfinished = true;
    }
    require(unfinished, "panel() before finish() accepted");
    one.finish();
    four.finish();
    for (std::size_t k = 0; k < pairs.size(); ++k)
      for (std::size_t side = 0; side < 2; ++side)
        require(one.score(k, side) == four.score(k, side), "thread count changed a score");
    require(one.scoredPairs() == 10, "scored pairs over the batches " + std::to_string(one.scoredPairs()));
  }

  bool threw = false;
  try
  {
    PanelSearch bad(pairs, SyntheticLibrary{n}, 0.0);
  }
  catch (const std::invalid_argument&)
  {
    threw = true;
  }
  require(threw, "non-positive search_ppm accepted");
  threw = false;
  try
  {
    PanelSearch bad(pairs, SyntheticLibrary{n}, 15.0, -0.01);
  }
  catch (const std::invalid_argument&)
  {
    threw = true;
  }
  require(threw, "negative im_slice accepted");
  threw = false;
  try
  {
    PanelSearch bad(pairs, SyntheticLibrary{n}, 15.0, 0.015, -0.01);
  }
  catch (const std::invalid_argument&)
  {
    threw = true;
  }
  require(threw, "negative im_tolerance accepted");

  {
    // calibrate(): pair 2's target (precursor 4) is scored only in spectra inside its RT window [90, 110]; a 20 ppm
    // fragment offset is removed before a 5 ppm match.
    std::vector<float> lower(n, -1e9f), upper(n, 1e9f);
    lower[4] = 90.0f;
    upper[4] = 110.0f;
    PanelSearch outside(pairs, SyntheticLibrary{n}, 5.0);
    outside.calibrate(lower, upper, 20.0);
    MSSpectrum s = spectrum(150.0, fragments(4, 6, 100.0, 20.0));
    outside.consumeSpectrum(s);
    outside.finish();
    require(!std::isfinite(outside.score(2, 0)), "member scored outside its RT window");
    PanelSearch inside(pairs, SyntheticLibrary{n}, 5.0);
    inside.calibrate(lower, upper, 20.0);
    MSSpectrum t = spectrum(100.0, fragments(4, 6, 100.0, 20.0));
    inside.consumeSpectrum(t);
    inside.finish();
    require(std::isfinite(inside.score(2, 0)), "member not scored inside its RT window with the offset removed");
    PanelSearch uncorrected(pairs, SyntheticLibrary{n}, 5.0);
    MSSpectrum u = spectrum(100.0, fragments(4, 6, 100.0, 20.0));
    uncorrected.consumeSpectrum(u);
    uncorrected.finish();
    require(!std::isfinite(uncorrected.score(2, 0)), "20 ppm off matched at 5 ppm without the offset");
    threw = false;
    try
    {
      PanelSearch bad(pairs, SyntheticLibrary{n}, 5.0);
      bad.calibrate({1.0f}, {2.0f}, 0.0);
    }
    catch (const std::invalid_argument&)
    {
      threw = true;
    }
    require(threw, "RT windows of the wrong size accepted");
  }

  std::cout << "OpenDIAPanelSearch test passed" << std::endl;
  return 0;
}
