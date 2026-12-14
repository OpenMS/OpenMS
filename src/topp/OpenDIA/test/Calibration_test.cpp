// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
#include <calibration/Calibration.h>

#include <OpenMS/FORMAT/ArrowIOHelpers.h>
#include <OpenMS/IONMOBILITY/IMDataConverter.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/METADATA/Precursor.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <iterator>
#include <random>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <string>

using namespace OpenMS;

namespace
{
  void require(bool value, const std::string& message)
  {
    if (!value)
    {
      throw std::runtime_error("OpenDIACalibration test failed: " + message);
    }
  }

  /// Uniform and normal draws from the raw std::mt19937 output, which the C++ standard fixes. The standard library
  /// distributions are implementation-defined (libc++ and libstdc++ give other values), and std::normal_distribution
  /// keeps a cached variate that a second engine would read. With this source, simulate() gives the same run on every
  /// platform, and the MS1 stream does not change the MS2 stream.
  struct PortableRandom
  {
    explicit PortableRandom(unsigned seed) : engine(seed) {}
    double uniform() { return (static_cast<double>(engine()) + 0.5) / 4294967296.0; }
    double normal()
    {
      const double u1 = uniform(), u2 = uniform();
      return std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    }
    std::mt19937 engine;
  };

  // Known truth: run RT = 300 + 5 x library RT + 0.02 x library RT^2 (s), fragments +4 ppm, 1/K0 +0.02.
  double trueRT(double library_rt) { return 300.0 + 5.0 * library_rt + 0.02 * library_rt * library_rt; }
  constexpr double PPM_SHIFT = 4.0;
  constexpr double IM_SHIFT = 0.02;

  /// A synthetic run: @p pairs target-decoy pairs (80 % of the targets present), run RT = trueRT + N(0, rt_scatter_s),
  /// Gaussian peaks of sigma 4 s, fragment intensities x @p signal_scale over @p interference random peaks per spectrum
  /// (intensity up to 50). Spectra every second from 250 to 1050 s.
  /// MS1 (with_ms1): per present target, its precursor at library m/z x (1 + N(ms1_offset, ms1_sigma) x 1e-6), intensity
  /// 1000 x a log-normal factor per target x the peak shape; and per target and spectrum ms1_background peaks uniform
  /// within +-30 ppm of its m/z, intensity up to 300 (so weak precursors lose the strongest-centroid test at times).
  struct Ms1Simulation
  {
    double offset = 3.0, sigma = 1.5;
    int background = 0;
  };
  OpenDIA::CalibrationResult simulate(std::size_t pairs, double rt_scatter_s, double signal_scale, int interference, unsigned seed,
                                      bool with_ms1 = false, Ms1Simulation ms1_sim = {})
  {
    PortableRandom rng(seed);
    PortableRandom ms1_rng(seed + 1000); // MS1 draws: the MS2 values stay those of the run without MS1
    struct Target
    {
      double library_rt, run_rt, precursor_mz, ms1_scale;
      std::array<double, 6> fragments, intensities;
      bool present;
    };
    std::vector<Target> targets;
    std::vector<std::string> ids;
    std::vector<std::pair<std::uint32_t, std::uint32_t>> indexed_pairs;
    for (std::size_t p = 0; p < pairs; ++p)
    {
      Target t;
      t.library_rt = 100.0 * static_cast<double>(p) / pairs;
      t.run_rt = trueRT(t.library_rt) + rt_scatter_s * rng.normal();
      t.precursor_mz = 450.0 + 100.0 * rng.uniform();
      t.present = p % 5 != 0;
      t.ms1_scale = std::exp(1.2 * ms1_rng.normal());
      for (std::size_t f = 0; f < 6; ++f)
      {
        t.fragments[f] = 200.0 + 700.0 * rng.uniform();
        t.intensities[f] = 100.0 * (6.0 - static_cast<double>(f));
      }
      targets.push_back(t);
      ids.push_back(std::to_string(2 * p));
      ids.push_back(std::to_string(2 * p + 1));
      indexed_pairs.emplace_back(2 * p, 2 * p + 1);
    }
    const auto describe = [&](std::uint32_t index, OpenDIA::CalibrationPrecursor& out)
    {
      if (index >= 2 * targets.size()) return false;
      const Target& t = targets[index / 2];
      out.id = ids[index];
      out.precursor_mz = t.precursor_mz;
      out.library_rt = t.library_rt;
      out.is_decoy = index % 2 == 1;
      out.fragments = 6;
      for (std::size_t f = 0; f < 6; ++f)
      {
        // Decoy fragments are shifted and do not co-elute.
        out.fragment_mz[f] = t.fragments[f] + (out.is_decoy ? 7.3 : 0.0);
        out.library_intensity[f] = t.intensities[f];
      }
      return true;
    };
    OpenDIA::CalibrationOptions options;
    options.panel_targets = pairs;
    OpenDIA::CalibrationCollector collector(indexed_pairs, describe, options);
    for (double rt = 250.0; rt <= 1050.0; rt += 1.0)
    {
      MSSpectrum spectrum;
      spectrum.setMSLevel(2);
      spectrum.setRT(rt);
      Precursor precursor;
      precursor.setMZ(500.0);
      precursor.setIsolationWindowLowerOffset(60.0);
      precursor.setIsolationWindowUpperOffset(60.0);
      spectrum.setPrecursors({precursor});
      for (const auto& t : targets)
      {
        if (!t.present) continue;
        const double shape = std::exp(-0.5 * std::pow((rt - t.run_rt) / 4.0, 2));
        if (shape < 1e-3) continue;
        for (std::size_t f = 0; f < 6; ++f)
        {
          const double intensity = signal_scale * t.intensities[f] * shape * (1.0 + 0.05 * rng.normal());
          spectrum.emplace_back(t.fragments[f] * (1.0 + (PPM_SHIFT + rng.normal()) * 1e-6), static_cast<float>(intensity));
        }
      }
      for (int k = 0; k < interference; ++k)
      {
        const float intensity = static_cast<float>(50.0 * rng.uniform());
        spectrum.emplace_back(200.0 + 710.0 * rng.uniform(), intensity);
      }
      spectrum.sortByPosition();
      collector.consumeSpectrum(spectrum);
      if (with_ms1)
      {
        MSSpectrum ms1;
        ms1.setMSLevel(1);
        ms1.setRT(rt);
        for (const auto& t : targets)
        {
          if (!t.present) continue;
          const double shape = std::exp(-0.5 * std::pow((rt - t.run_rt) / 4.0, 2));
          if (shape >= 1e-3)
            ms1.emplace_back(t.precursor_mz * (1.0 + (ms1_sim.offset + ms1_sim.sigma * ms1_rng.normal()) * 1e-6), static_cast<float>(1000.0 * t.ms1_scale * shape));
        }
        for (const auto& t : targets)
          for (int k = 0; k < ms1_sim.background; ++k)
          {
            const float intensity = static_cast<float>(300.0 * ms1_rng.uniform());
            ms1.emplace_back(t.precursor_mz * (1.0 + 60.0 * (ms1_rng.uniform() - 0.5) * 1e-6), intensity);
          }
        ms1.sortByPosition();
        collector.consumeSpectrum(ms1);
      }
    }
    return collector.calibrate();
  }
}

int main()
{
  // Low signal: weak fragments (x 0.1) under 10000 random peaks per spectrum. No single precursor stands out over the
  // whole run (the calibration before the pooled map found 0 whole-run stage-1 anchors here and stopped). The pooled
  // target-minus-decoy map still finds the RT curve, and the anchors hold the 5 % anchor FDR.
  {
    const auto r = simulate(400, 5.0, 0.1, 10000, 1);
    for (double library_rt : {10.0, 50.0, 90.0})
      require(std::fabs(r.runRT(library_rt) - trueRT(library_rt)) < 10.0, "low signal: RT map at " + std::to_string(library_rt));
    require(r.anchor_targets >= 100 && r.anchor_decoys * 10 <= r.anchor_targets,
            "low signal: anchors " + std::to_string(r.anchor_targets) + " decoys " + std::to_string(r.anchor_decoys));
  }
  {
    // Precursor mass model without MS1 background: the fit has no background, the half width is the window edge.
    const auto r = simulate(400, 5.0, 1.0, 400, 2, true);
    require(r.has_ms1, "synthetic MS1 model is available");
    require(std::fabs(r.ms1_offset_ppm - 3.0) < 0.5, "synthetic MS1 offset " + std::to_string(r.ms1_offset_ppm));
    require(r.ms1_points == [&] { std::size_t n = 0; for (const auto& m : r.members) n += m.ms1_ppm.size(); return n; }(), "synthetic MS1 point count");
    std::cout << "Synthetic MS1 fit: offset=" << r.ms1_offset_ppm << " sigma=" << r.ms1_sigma_ppm << " tolerance=" << r.ms1_tolerance_ppm << " points=" << r.ms1_points << '\n';
    // JSON round trip: the search reads the precursor mass model back from the JSON.
    std::ostringstream json;
    OpenDIA::writeCalibrationJSON(r, OpenDIA::CalibrationOptions{}, json);
    std::istringstream in(json.str());
    const OpenDIA::CalibrationRT read = OpenDIA::readCalibrationRT(in, "ms1");
    const auto near = [](double a, double b) { return std::fabs(a - b) <= 1e-6 * std::max(1.0, std::fabs(b)); };
    require(read.has_ms1 && near(read.ms1_offset_ppm, r.ms1_offset_ppm) && near(read.ms1_tolerance_ppm, r.ms1_tolerance_ppm) &&
            read.ms1_points == r.ms1_points && read.ms1_window_limited == r.ms1_window_limited, "JSON round trip of the precursor mass model");
    require(near(read.ms1Tolerance(), r.ms1_tolerance_ppm) && near(read.ms1Offset(), r.ms1_offset_ppm), "the search uses the model");
  }
  {
    // With MS1 background the half width is where the signal density meets the background density. The signal is one
    // Gaussian (sigma 2 ppm); the background is uniform over the +-search_ppm measurement window.
    const double sigma = 2.0, window = 2.0 * OpenDIA::CalibrationOptions{}.search_ppm;
    for (const double offset : {0.0, 3.0})
    {
      const auto r = simulate(400, 5.0, 1.0, 400, 3, true, {offset, sigma, 2});
      const double b = r.ms1_fit.background_share;
      const double expected = sigma * std::sqrt(2.0 * std::log((1.0 - b) * window / (b * sigma * std::sqrt(2.0 * 3.141592653589793))));
      std::cout << "Synthetic MS1 fit with background: true offset=" << offset << " offset=" << r.ms1_offset_ppm << " tolerance=" << r.ms1_tolerance_ppm
                << " background_share=" << b << " expected tolerance=" << expected << " points=" << r.ms1_points << '\n';
      require(r.has_ms1 && std::fabs(r.ms1_offset_ppm - offset) < 0.5, "MS1 offset with background " + std::to_string(r.ms1_offset_ppm));
      require(b > 0.02 && b < 0.6, "MS1 background share " + std::to_string(b));
      // The expected value is the crossing of one Gaussian with the true sigma. fitMassTolerance_ fits two Gaussians, and
      // the second can absorb background near the centre, which moves the crossing out: in a Monte Carlo of 1000 random
      // streams per offset (review of #11072), the fitted half width was 0.93 to 1.64 x this value (99th percentile 1.36),
      // never below 2.7 sigma.
      require(r.ms1_tolerance_ppm > 0.8 * expected && r.ms1_tolerance_ppm < 1.7 * expected && r.ms1_tolerance_ppm >= 2.5 * sigma,
              "MS1 tolerance " + std::to_string(r.ms1_tolerance_ppm) + " vs the signal-background crossing " + std::to_string(expected));
      require(!r.ms1_window_limited, "MS1 window not limited at offset " + std::to_string(offset));
    }
    // An offset of 12 ppm: the edge of the +-15 ppm measurement window sets the half width, and the result says so.
    const auto far = simulate(400, 5.0, 1.0, 400, 3, true, {12.0, sigma, 2});
    std::cout << "Synthetic MS1 fit at 12 ppm: offset=" << far.ms1_offset_ppm << " tolerance=" << far.ms1_tolerance_ppm << '\n';
    require(far.has_ms1 && far.ms1_window_limited, "MS1 window limited at 12 ppm");
  }
  // Wide RT scatter: run RT = trueRT + N(0, sigma). The pooled map's excess width and the final RT spread recover sigma
  // (before, the stage-3 window came from a spread truncated by the stage-1 window).
  for (const double sigma : {30.0, 60.0})
  {
    const auto r = simulate(400, sigma, 1.0, 400, 1);
    require(r.stage1_excess_sigma_s > 0.8 * sigma && r.stage1_excess_sigma_s < 1.25 * sigma,
            "wide scatter " + std::to_string(sigma) + ": stage-1 excess sigma " + std::to_string(r.stage1_excess_sigma_s));
    require(r.rt_spread_s > 0.8 * sigma && r.rt_spread_s < 1.25 * sigma,
            "wide scatter " + std::to_string(sigma) + ": RT spread " + std::to_string(r.rt_spread_s));
    require(std::fabs(r.rt_tolerance_run_share - r.rt_tolerance_s / 800.0) < 1e-3, "RT tolerance share of the run span");
  }
  // Near-threshold RT maps: with exactly 20 anchors, rejecting one outlier leaves 19. Both fits throw
  // std::runtime_error (a data-dependent failure that the windowed retry catches), not std::invalid_argument.
  for (int monotone = 0; monotone < 2; ++monotone)
  {
    std::vector<std::pair<double, double>> anchors;
    for (int i = 0; i < 20; ++i)
    {
      anchors.emplace_back(10.0 * i, 100.0 + 20.0 * i + (i % 3) * 0.5);
    }
    anchors.back().second += 2000.0;
    bool runtime = false;
    try
    {
      if (monotone) OpenDIA::fitMonotoneRTMap(anchors);
      else OpenDIA::fitRTMap(anchors, 4);
    }
    catch (const std::runtime_error&)
    {
      runtime = true;
    }
    require(runtime, "near-threshold RT map rejection throws std::runtime_error");
    // With 22 anchors the same outlier is dropped and the fit succeeds.
    anchors.back().second -= 2000.0;
    anchors.emplace_back(200.0, 500.0);
    anchors.emplace_back(210.0, 9000.0);
    const auto map = monotone ? OpenDIA::fitMonotoneRTMap(anchors) : OpenDIA::fitRTMap(anchors, 4);
    require(map.anchors >= 20 && map.anchors < 22, "RT map with 22 anchors drops the outlier");
  }
  {
    // Held-out isotonic RT: the in-sample residual of an anchor is 0 (the map interpolates it), the held-out one is not.
    std::vector<std::pair<double, double>> anchors;
    std::mt19937 noise_rng(3);
    std::normal_distribution<double> noise(0.0, 10.0);
    for (int i = 0; i < 60; ++i) anchors.emplace_back(static_cast<double>(i), 100.0 + 20.0 * i + noise(noise_rng));
    const auto held = OpenDIA::heldOutMonotoneRT(anchors);
    const auto map = OpenDIA::fitMonotoneRTMap(anchors);
    double held_abs = 0.0, in_abs = 0.0;
    for (std::size_t i = 0; i < anchors.size(); ++i)
    {
      require(std::isfinite(held[i]), "held-out prediction is finite");
      held_abs += std::fabs(anchors[i].second - held[i]);
      in_abs += std::fabs(anchors[i].second - map(anchors[i].first));
    }
    require(held_abs > in_abs, "held-out residuals exceed in-sample residuals");
    require(held_abs / anchors.size() > 4.0 && held_abs / anchors.size() < 20.0, "held-out residual near the noise level");
    anchors.resize(19);
    require(std::isnan(OpenDIA::heldOutMonotoneRT(anchors).front()), "fewer than 20 anchors give NaN");
  }
  const std::size_t pairs = 300;
  std::mt19937 rng(7);
  std::uniform_real_distribution<double> uniform(0.0, 1.0);
  std::normal_distribution<double> noise(0.0, 1.0);

  OpenDIA::Library library;
  std::vector<std::pair<std::string, std::string>> traml_ids;
  struct Truth
  {
    double library_rt, run_rt, precursor_mz, im;
    std::vector<double> fragments, intensities;
    bool present;
  };
  std::vector<Truth> truth;
  for (std::size_t p = 0; p < pairs; ++p)
  {
    Truth t;
    t.library_rt = 100.0 * static_cast<double>(p) / pairs;
    t.run_rt = trueRT(t.library_rt) + 2.0 * noise(rng);
    t.precursor_mz = 450.0 + 100.0 * uniform(rng);
    t.im = 0.8 + 0.5 * uniform(rng);
    t.present = p % 5 != 0; // 20% of targets are absent.
    for (std::size_t f = 0; f < 6; ++f)
    {
      t.fragments.push_back(200.0 + 700.0 * uniform(rng));
      t.intensities.push_back(100.0 * (6.0 - static_cast<double>(f)));
    }
    for (int decoy = 0; decoy < 2; ++decoy)
    {
      const std::string id = std::to_string(2 * p + decoy);
      OpenDIA::LibraryCompound compound;
      compound.id = id;
      compound.rt = t.library_rt;
      compound.drift_time = t.im;
      library.compounds.push_back(compound);
      traml_ids.emplace_back(id, (decoy ? "DECOY_pep" : "pep") + std::to_string(p));
      for (std::size_t f = 0; f < 6; ++f)
      {
        OpenDIA::LibraryTransition transition;
        transition.peptide_ref = id;
        transition.precursor_mz = t.precursor_mz;
        // Decoy fragments are shifted and do not co-elute.
        transition.product_mz = t.fragments[f] + (decoy ? 7.3 : 0.0);
        transition.library_intensity = t.intensities[f];
        transition.setDecoy(decoy == 1);
        library.transitions.push_back(transition);
      }
    }
    truth.push_back(std::move(t));
  }

  // More than six, deliberately unsorted fragments exercise top-six selection and m/z tie breaking.
  for (std::size_t c = 0; c < library.compounds.size(); ++c)
  {
    auto extra = library.transitions[6 * c];
    extra.product_mz = 1900.0;
    extra.library_intensity = 100.0;
    library.transitions.push_back(extra);
    extra.product_mz = 1950.0;
    extra.library_intensity = 1.0;
    library.transitions.push_back(extra);
  }
  std::reverse(library.transitions.begin(), library.transitions.end());
  std::vector<std::pair<std::uint32_t, std::uint32_t>> indexed_pairs;
  for (std::uint32_t p = 0; p < pairs; ++p)
  {
    indexed_pairs.emplace_back(2 * p, 2 * p + 1);
  }
  const auto describe = [&](std::uint32_t index, OpenDIA::CalibrationPrecursor& out)
  {
    if (index >= library.compounds.size()) { return false; }
    const auto& compound = library.compounds[index];
    std::vector<const OpenDIA::LibraryTransition*> fragments;
    for (const auto& transition : library.transitions)
    {
      if (transition.peptide_ref == compound.id) { fragments.push_back(&transition); }
    }
    std::stable_sort(fragments.begin(), fragments.end(), [](const auto* a, const auto* b)
    {
      return a->library_intensity != b->library_intensity ? a->library_intensity > b->library_intensity : a->product_mz < b->product_mz;
    });
    if (fragments.empty()) { return false; }
    out.id = compound.id;
    out.precursor_mz = fragments.front()->precursor_mz;
    out.library_rt = compound.rt;
    out.library_im = compound.drift_time;
    out.is_decoy = fragments.front()->getDecoy();
    out.fragments = fragments.size();
    for (std::size_t f = 0; f < std::min<std::size_t>(6, fragments.size()); ++f)
    {
      out.fragment_mz[f] = fragments[f]->product_mz;
      out.library_intensity[f] = fragments[f]->library_intensity;
    }
    return true;
  };
  OpenDIA::CalibrationOptions options;
  options.panel_targets = pairs;
  OpenDIA::CalibrationCollector indexed(indexed_pairs, describe, options);
  OpenDIA::CalibrationCollector collector(library, traml_ids, options);
  require(collector.panelSize() == 2 * pairs, "panel size");

  // Spectra every 1 s over the run; one isolation window covering all precursors.
  const double run_start = 250.0, run_end = 300.0 + 500.0 + 200.0 + 50.0;
  for (double rt = run_start; rt <= run_end; rt += 1.0)
  {
    MSSpectrum spectrum;
    spectrum.setMSLevel(2);
    spectrum.setRT(rt);
    Precursor precursor;
    precursor.setMZ(500.0);
    precursor.setIsolationWindowLowerOffset(60.0);
    precursor.setIsolationWindowUpperOffset(60.0);
    spectrum.setPrecursors({precursor});
    DataArrays::FloatDataArray mobility;
    IMDataConverter::setIMUnit(mobility, DriftTimeUnit::VSSC);
    for (const auto& t : truth)
    {
      if (!t.present)
      {
        continue;
      }
      const double shape = std::exp(-0.5 * std::pow((rt - t.run_rt) / 4.0, 2));
      if (shape < 1e-3)
      {
        continue;
      }
      for (std::size_t f = 0; f < 6; ++f)
      {
        const double mz = t.fragments[f] * (1.0 + (PPM_SHIFT + noise(rng)) * 1e-6);
        spectrum.emplace_back(mz, static_cast<float>(t.intensities[f] * shape * (1.0 + 0.05 * noise(rng))));
        mobility.push_back(static_cast<float>(t.im + IM_SHIFT + 0.003 * noise(rng)));
      }
    }
    // Random interference.
    for (int k = 0; k < 400; ++k)
    {
      spectrum.emplace_back(200.0 + 710.0 * uniform(rng), static_cast<float>(50.0 * uniform(rng)));
      mobility.push_back(static_cast<float>(0.8 + 0.5 * uniform(rng)));
    }
    spectrum.getFloatDataArrays().push_back(std::move(mobility));
    auto indexed_spectrum = spectrum;
    indexed.consumeSpectrum(indexed_spectrum);
    collector.consumeSpectrum(spectrum);
  }

  const auto result = collector.calibrate();
  const auto indexed_result = indexed.calibrate();
  require(indexed.panelSize() == collector.panelSize(), "indexed panel size");
  std::ostringstream legacy_json, indexed_json;
  OpenDIA::writeCalibrationJSON(result, options, legacy_json);
  OpenDIA::writeCalibrationJSON(indexed_result, options, indexed_json);
  require(legacy_json.str() == indexed_json.str(), "indexed calibration differs from Library constructor");
  require(result.anchors.size() == indexed_result.anchors.size(), "indexed anchor count");
  for (std::size_t i = 0; i < result.anchors.size(); ++i)
  {
    const auto& a = result.anchors[i];
    const auto& b = indexed_result.anchors[i];
    require(a.precursor_id == b.precursor_id && a.library_rt == b.library_rt && a.run_rt == b.run_rt &&
            a.library_im == b.library_im && a.observed_im == b.observed_im && a.correlation == b.correlation &&
            a.cosine == b.cosine && a.q_value == b.q_value && a.fragments == b.fragments && a.used == b.used &&
            a.anchor_scan == b.anchor_scan && a.trace_rt == b.trace_rt && a.trace == b.trace,
            "indexed anchor identity, order or fragment trace differs");
  }
  require(result.em_converged, "EM converged");
  require(result.anchor_targets >= 150, "anchor count " + std::to_string(result.anchor_targets));
  require(result.anchor_decoys <= 3, "decoy anchors " + std::to_string(result.anchor_decoys));
  for (double library_rt : {10.0, 50.0, 90.0})
  {
    require(std::fabs(result.runRT(library_rt) - trueRT(library_rt)) < 5.0,
            "RT map at " + std::to_string(library_rt) + ": " + std::to_string(result.runRT(library_rt)));
  }
  require(result.rt_map.sigma > 0.5 && result.rt_map.sigma < 5.0, "RT sigma " + std::to_string(result.rt_map.sigma));
  require(std::fabs(result.ms2_offset_ppm - PPM_SHIFT) < 0.5, "ppm offset " + std::to_string(result.ms2_offset_ppm));
  require(result.ms2_sigma_ppm > 0.3 && result.ms2_sigma_ppm < 3.0, "ppm sigma " + std::to_string(result.ms2_sigma_ppm));
  // Fragments scatter N(0, 1 ppm) over an almost empty background: the fitted half width keeps the whole signal
  // (beyond 3 sigma) and stays inside the search window about the offset.
  require(result.ms2_tolerance_ppm > 3.0 && result.ms2_tolerance_ppm <= options.search_ppm - std::fabs(result.ms2_offset_ppm) + 1e-9,
          "fitted ppm tolerance " + std::to_string(result.ms2_tolerance_ppm));
  require(result.ms2_fit.background_share < 0.2, "fitted background share " + std::to_string(result.ms2_fit.background_share));
  require(result.has_im, "IM model");
  require(std::fabs(result.runIM(1.0) - (1.0 + IM_SHIFT)) < 0.005, "IM offset " + std::to_string(result.runIM(1.0)));
  require(result.im_sigma < 0.01, "IM sigma " + std::to_string(result.im_sigma));
  for (const auto& anchor : result.anchors)
  {
    require(std::stoul(anchor.precursor_id) % 2 == 0, "decoy reported as anchor");
    require(std::stoul(anchor.precursor_id) / 2 % 5 != 0, "absent target reported as anchor");
  }
  std::ostringstream json;
  OpenDIA::writeCalibrationJSON(result, options, json);
  require(json.str().find("\"offset_ppm\"") != std::string::npos, "JSON output");
  require(json.str().find("\"version\": 2,") != std::string::npos, "JSON version 2");

  // The JSON reads back to the models used for extraction.
  {
    std::istringstream in(json.str());
    const OpenDIA::CalibrationRT read = OpenDIA::readCalibrationRT(in, "test");
    const auto near = [](double a, double b) { return std::fabs(a - b) <= 1e-6 * std::max(1.0, std::fabs(b)); };
    require(read.has_ms2 && near(read.ms2_offset_ppm, result.ms2_offset_ppm) && near(read.ms2_tolerance_ppm, result.ms2_tolerance_ppm),
            "JSON round trip of the fragment model");
    require(read.has_im && near(read.im_tolerance, result.im_tolerance) && near(read.tolerance_s, result.rt_tolerance_s),
            "JSON round trip of the RT and IM tolerances");
    for (double library_rt : {10.0, 50.0, 90.0})
      require(near(read.map(library_rt), result.runRT(library_rt)), "JSON round trip of the RT map");
  }

  // The Parquet sidecar has one row per panel member, the model JSON in the footer, and the same bytes for the same input.
  {
    const std::string path = "OpenDIACalibration_test.calibration.parquet";
    const auto bytes = [](const std::string& file) {
      std::ifstream in(file, std::ios::binary);
      return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
    };
    OpenDIA::writeCalibrationParquet(result, json.str(), "synthetic.mzML", path);
    const std::string first = bytes(path);
    OpenDIA::writeCalibrationParquet(result, json.str(), "synthetic.mzML", path);
    require(!first.empty() && bytes(path) == first, "calibration Parquet is deterministic");

    const OpenMS::ArrowIOHelpers::ParquetColumnReader reader(path);
    const std::size_t rows = reader.rows();
    require(rows == 2 * pairs && rows == result.members.size() && reader.fieldIndex("ms2_ppm").has_value(),
            "one Parquet row per panel member");
    require(reader.fieldIndex("candidate_im_vssc").has_value(), "column candidate_im_vssc");
    std::vector<OpenMS::Size> wanted;
    for (const char* name : {"precursor_id", "partner_precursor_id", "is_decoy", "is_anchor", "anchor_used"})
    {
      require(reader.fieldIndex(name).has_value(), std::string("column ") + name);
      wanted.push_back(*reader.fieldIndex(name));
    }
    std::vector<std::string> ids, partners;
    std::vector<OpenMS::Int64> decoy, is_anchor, used;
    for (OpenMS::Size group = 0; group < reader.rowGroups(); ++group)
    {
      const auto columns = reader.readRowGroup(group, wanted);
      for (std::size_t i = 0; i < columns[0].string_offsets.size() - 1; ++i)
      {
        ids.emplace_back(columns[0].string(i));
        partners.emplace_back(columns[1].string(i));
      }
      decoy.insert(decoy.end(), columns[2].int64_values.begin(), columns[2].int64_values.end());
      is_anchor.insert(is_anchor.end(), columns[3].int64_values.begin(), columns[3].int64_values.end());
      used.insert(used.end(), columns[4].int64_values.begin(), columns[4].int64_values.end());
    }
    std::unordered_map<std::string, std::size_t> row_of;
    for (std::size_t i = 0; i < ids.size(); ++i)
      require(row_of.emplace(ids[i], i).second && std::stoul(ids[i]) < 2 * pairs, "panel member " + ids[i] + " once");
    std::size_t anchors = 0, anchors_used = 0, points = 0;
    for (std::size_t i = 0; i < rows; ++i)
    {
      const auto partner = row_of.find(partners[i]);
      require(partner != row_of.end() && partners[partner->second] == ids[i] && decoy[partner->second] != decoy[i] &&
              std::stoul(ids[i]) / 2 == std::stoul(partners[i]) / 2, "target-decoy partners are mutual");
      require(!used[i] || is_anchor[i], "only anchors are used");
      anchors += is_anchor[i] != 0;
      anchors_used += used[i] != 0;
      points += result.members[i].ms2_ppm.size();
      require(result.members[i].ms2_ppm.size() == result.members[i].ms2_fragment.size(), "fragment mass error lists align");
    }
    std::unordered_map<std::string, double> anchor_im;
    for (const auto& anchor : result.anchors) anchor_im.emplace(anchor.precursor_id, anchor.observed_im);
    for (const auto& member : result.members)
    {
      const auto anchor = anchor_im.find(member.precursor_id);
      require(anchor == anchor_im.end() || (member.candidate_im > 0.0 && member.candidate_im == anchor->second),
              "anchor 1/K0 is the member's candidate 1/K0");
    }
    require(anchors == result.anchor_targets, "anchor rows " + std::to_string(anchors));
    require(anchors_used == result.rt_map.anchors, "used anchor rows " + std::to_string(anchors_used));
    require(points == result.ms2_points, "fragment mass error points " + std::to_string(points));

    const auto metadata = reader.metadata();
    require(metadata.at("opendia_calibration_version") == "2", "footer version");
    require(metadata.at("opendia_run_file_name") == "synthetic.mzML", "footer run file name");
    std::istringstream footer(metadata.at("opendia_calibration"));
    const OpenDIA::CalibrationRT read = OpenDIA::readCalibrationRT(footer, "footer");
    const auto near = [](double a, double b) { return std::fabs(a - b) <= 1e-6 * std::max(1.0, std::fabs(b)); };
    require(read.has_ms2 && near(read.ms2_offset_ppm, result.ms2_offset_ppm) && near(read.ms2_tolerance_ppm, result.ms2_tolerance_ppm) &&
            read.has_im && near(read.im_tolerance, result.im_tolerance) && near(read.tolerance_s, result.rt_tolerance_s),
            "footer models equal the fitted models");
    for (double library_rt : {10.0, 50.0, 90.0})
      require(near(read.map(library_rt), result.runRT(library_rt)), "footer RT map equals the fitted map");
  }

  // A single-knot RT map (all anchors pooled into one isotonic block) reads back. Empty and mismatched knots fail.
  {
    const auto file = [](const std::string& knots_x, const std::string& knots_y) {
      return std::string("{\"version\":1,\"rt\":{\"knots_library_rt\":") + knots_x + ",\"knots_run_rt_s\":" + knots_y +
             ",\"sigma_s\":1.0,\"anchors_used\":120,\"tolerance_half_width_s\":3.0},"
             "\"ms2_mz\":{\"offset_ppm\":0.0,\"tolerance_half_width_ppm\":10.0},"
             "\"im\":{\"available\":false,\"intercept_vssc\":0.0,\"slope\":0.0,\"tolerance_half_width_vssc\":0.0}}";
    };
    std::istringstream one(file("[59.5]", "[99.4]"));
    const OpenDIA::CalibrationRT read = OpenDIA::readCalibrationRT(one, "single knot");
    require(read.map.library_rt.size() == 1 && std::fabs(read.map(10.0) - 99.4) < 1e-9, "single-knot RT map reads back");
    require(!read.has_ms1, "a file without a precursor mass model reads without one");
    require(read.ms1Tolerance() == OpenDIA::CalibrationRT::FALLBACK_MS1_PPM && read.ms1Offset() == 0.0,
            "without a precursor mass model the MS1 evidence uses the library m/z and the fallback width");
    const std::vector<std::pair<std::string, std::string>> bad_knots{{"[]", "[]"}, {"[1.0]", "[1.0,2.0]"}};
    for (const auto& [kx, ky] : bad_knots)
    {
      std::istringstream bad(file(kx, ky));
      bool threw = false;
      try
      {
        OpenDIA::readCalibrationRT(bad, "bad knots");
      }
      catch (const std::invalid_argument&)
      {
        threw = true;
      }
      require(threw, "empty or mismatched RT knots are rejected");
    }
    for (const std::string version : {"2", "2.5", "3"})
    {
      std::string text = file("[59.5]", "[99.4]");
      text.replace(text.find("1"), 1, version);
      std::istringstream in(text);
      bool threw = false;
      try
      {
        OpenDIA::readCalibrationRT(in, "version");
      }
      catch (const std::invalid_argument&)
      {
        threw = true;
      }
      require(threw == (version != "2"), "calibration version " + version);
    }
  }

  // Windowed second pass: collect only inside +-60 s of a supplied stage-1 map, skip stages 1 and 2.
  // MS1 spectra too: a member's MS1 entries then start at its window (ms1_first > 0). Each MS1 spectrum has the
  // precursor at +3 ppm and 2 weaker background peaks per target within +-15 ppm, so MS1 entries read away from the
  // apex would lose the offset. Every 10th RT has a second, stronger MS1 spectrum at the same RT (the merge branch).
  {
    constexpr double MS1_SHIFT = 3.0;
    OpenDIA::CalibrationWindow window;
    for (double library_rt = 0.0; library_rt <= 100.0; library_rt += 2.0)
    {
      window.map.library_rt.push_back(library_rt);
      window.map.run_rt.push_back(trueRT(library_rt));
    }
    window.half_window_s = 60.0;
    window.half_window_spectra = result.half_window_spectra;
    window.stage1_kept = result.stage1_kept;
    window.stage1_sigma_s = result.stage1_sigma_s;
    window.peak_fwhm_s = result.peak_fwhm_s;
    OpenDIA::CalibrationCollector windowed(library, traml_ids, options, window);
    std::mt19937 rng2(11);
    PortableRandom ms1_rng(12);
    std::size_t ms1_index = 0;
    for (double rt = run_start; rt <= run_end; rt += 1.0)
    {
      MSSpectrum spectrum;
      spectrum.setMSLevel(2);
      spectrum.setRT(rt);
      Precursor precursor;
      precursor.setMZ(500.0);
      precursor.setIsolationWindowLowerOffset(60.0);
      precursor.setIsolationWindowUpperOffset(60.0);
      spectrum.setPrecursors({precursor});
      for (const auto& t : truth)
      {
        const double shape = std::exp(-0.5 * std::pow((rt - t.run_rt) / 4.0, 2));
        if (!t.present || shape < 1e-3)
        {
          continue;
        }
        for (std::size_t f = 0; f < 6; ++f)
        {
          spectrum.emplace_back(t.fragments[f] * (1.0 + PPM_SHIFT * 1e-6), static_cast<float>(t.intensities[f] * shape));
        }
      }
      for (int k = 0; k < 400; ++k)
      {
        spectrum.emplace_back(200.0 + 710.0 * uniform(rng2), static_cast<float>(50.0 * uniform(rng2)));
      }
      spectrum.sortByPosition();
      windowed.consumeSpectrum(spectrum);
      for (int copy = 0; copy < (ms1_index % 10 == 0 ? 2 : 1); ++copy)
      {
        MSSpectrum ms1;
        ms1.setMSLevel(1);
        ms1.setRT(rt);
        for (const auto& t : truth)
        {
          const double shape = std::exp(-0.5 * std::pow((rt - t.run_rt) / 4.0, 2));
          if (t.present && shape >= 1e-3)
          {
            const double ppm = MS1_SHIFT + 0.5 * ms1_rng.normal();
            ms1.emplace_back(t.precursor_mz * (1.0 + ppm * 1e-6), static_cast<float>((copy + 1) * 1000.0 * shape));
          }
          for (int k = 0; k < 2; ++k)
          {
            const double where = ms1_rng.uniform(), height = ms1_rng.uniform();
            ms1.emplace_back(t.precursor_mz * (1.0 + 30.0 * (where - 0.5) * 1e-6), static_cast<float>(100.0 * height));
          }
        }
        ms1.sortByPosition();
        windowed.consumeSpectrum(ms1);
      }
      ++ms1_index;
    }
    const auto windowed_result = windowed.calibrate();
    require(windowed_result.windowed, "windowed flag");
    require(windowed_result.has_ms1 && std::fabs(windowed_result.ms1_offset_ppm - MS1_SHIFT) < 0.5,
            "windowed MS1 offset " + std::to_string(windowed_result.ms1_offset_ppm));
    {
      // Every MS1 point is the precursor at the apex (+-1 spectrum), not background: with a wrong ms1_first, most points
      // come from spectra away from the apex (a 30-spectrum shift gave 195 of 720 near the offset).
      std::size_t points = 0, near = 0;
      for (const auto& m : windowed_result.members)
        for (const float ppm : m.ms1_ppm)
        {
          ++points;
          near += std::fabs(ppm - MS1_SHIFT) < 2.0;
        }
      require(windowed_result.ms1_points == points, "windowed MS1 point count");
      require(points > 0 && near >= 0.95 * static_cast<double>(points),
              "windowed MS1 points at the apex: " + std::to_string(near) + " of " + std::to_string(points));
    }
    require(windowed_result.anchor_targets >= 150, "windowed anchor count " + std::to_string(windowed_result.anchor_targets));
    require(windowed_result.anchor_decoys <= 3, "windowed decoy anchors " + std::to_string(windowed_result.anchor_decoys));
    for (double library_rt : {10.0, 50.0, 90.0})
    {
      require(std::fabs(windowed_result.runRT(library_rt) - trueRT(library_rt)) < 5.0,
              "windowed RT map at " + std::to_string(library_rt) + ": " + std::to_string(windowed_result.runRT(library_rt)) + " vs " +
                std::to_string(trueRT(library_rt)) + " (window map " + std::to_string(window.map(library_rt)) + ", anchors " +
                std::to_string(windowed_result.anchor_targets) + ")");
    }
    std::ostringstream windowed_json;
    OpenDIA::writeCalibrationJSON(windowed_result, options, windowed_json);
    require(windowed_json.str().find("\"windowed_second_pass\": true") != std::string::npos, "windowed JSON marker");
    require(json.str().find("windowed_second_pass") == std::string::npos, "default JSON has no windowed marker");
  }

  // Windowed pass whose stage-1 map is supported only for library RT >= 40 and is 150 s late below it (like an
  // extrapolation past the stage-1 anchors). Members below the support are collected and searched to the run start,
  // so anchors and the final map recover the true early RT.
  {
    OpenDIA::CalibrationWindow window;
    for (double library_rt = 0.0; library_rt <= 100.0; library_rt += 2.0)
    {
      window.map.library_rt.push_back(library_rt);
      window.map.run_rt.push_back(trueRT(library_rt) + (library_rt < 40.0 ? 150.0 * (40.0 - library_rt) / 40.0 : 0.0));
    }
    window.half_window_s = 60.0;
    window.half_window_spectra = result.half_window_spectra;
    window.stage1_kept = result.stage1_kept;
    window.stage1_sigma_s = result.stage1_sigma_s;
    window.peak_fwhm_s = result.peak_fwhm_s;
    const auto run_windowed = [&](const OpenDIA::CalibrationWindow& w)
    {
      OpenDIA::CalibrationCollector windowed(library, traml_ids, options, w);
      std::mt19937 rng3(13);
      for (double rt = run_start; rt <= run_end; rt += 1.0)
      {
        MSSpectrum spectrum;
        spectrum.setMSLevel(2);
        spectrum.setRT(rt);
        Precursor precursor;
        precursor.setMZ(500.0);
        precursor.setIsolationWindowLowerOffset(60.0);
        precursor.setIsolationWindowUpperOffset(60.0);
        spectrum.setPrecursors({precursor});
        for (const auto& t : truth)
        {
          const double shape = std::exp(-0.5 * std::pow((rt - t.run_rt) / 4.0, 2));
          if (!t.present || shape < 1e-3)
          {
            continue;
          }
          for (std::size_t f = 0; f < 6; ++f)
          {
            spectrum.emplace_back(t.fragments[f] * (1.0 + PPM_SHIFT * 1e-6), static_cast<float>(t.intensities[f] * shape));
          }
        }
        for (int k = 0; k < 400; ++k)
        {
          spectrum.emplace_back(200.0 + 710.0 * uniform(rng3), static_cast<float>(50.0 * uniform(rng3)));
        }
        spectrum.sortByPosition();
        windowed.consumeSpectrum(spectrum);
      }
      return windowed.calibrate();
    };
    // Without a support range the late early-gradient centres hide those precursors (the old behaviour).
    const auto unsupported = run_windowed(window);
    std::size_t early_unsupported = 0;
    for (const auto& anchor : unsupported.anchors)
    {
      early_unsupported += anchor.used && anchor.library_rt < 20.0;
    }
    // A window without the first pass's stage-1 diagnostics reports them as unavailable (null), not as zeros.
    {
      require(!unsupported.stage1_diagnostics, "windowed pass without stage-1 diagnostics marked available");
      std::ostringstream json;
      OpenDIA::writeCalibrationJSON(unsupported, options, json);
      require(json.str().find("\"stage1\": {\"targets\": null") != std::string::npos &&
              json.str().find("\"map_excess\": null") != std::string::npos, "unavailable stage-1 diagnostics not null in JSON");
      std::istringstream in(json.str());
      OpenDIA::readCalibrationRT(in, "windowed");
    }
    window.support_low = 40.0;
    // The first pass's stage-1 diagnostics are carried into the windowed result (they do not change the search).
    window.has_stage1_diagnostics = true;
    window.stage1_targets = 123;
    window.stage1_path_excess = 4.5;
    window.stage1_excess_sigma_s = 6.5;
    window.stage1_path_library = {0.0, 100.0};
    window.stage1_path_run = {run_start, run_end};
    const auto supported = run_windowed(window);
    require(supported.stage1_diagnostics && supported.stage1_targets == 123 && supported.stage1_path_excess == 4.5 &&
            supported.stage1_excess_sigma_s == 6.5 && supported.stage1_path_run.size() == 2,
            "windowed pass did not keep the first pass's stage-1 diagnostics");
    std::size_t early_supported = 0;
    for (const auto& anchor : supported.anchors)
    {
      early_supported += anchor.used && anchor.library_rt < 20.0;
    }
    require(supported.stage3_extended_targets > 0, "no target extended beyond the support");
    require(early_supported >= 30 && early_supported > early_unsupported + 20,
            "early anchors with support " + std::to_string(early_supported) + " vs without " + std::to_string(early_unsupported));
    require(supported.anchor_decoys <= 3, "decoy anchors with extended windows " + std::to_string(supported.anchor_decoys));
    require(std::fabs(supported.runRT(5.0) - trueRT(5.0)) < 5.0,
            "early RT map with support " + std::to_string(supported.runRT(5.0)) + " vs " + std::to_string(trueRT(5.0)));
  }

  // One-pass calibration on a gradient that bends at the start (run RT rises 1.6x faster below library RT 20; HeLa's
  // stage-1 anchors bend by about this much). Stage 3 is centred on the stage-1 map, which follows
  // its anchors, so the final map is right at the start (the smooth stage-2 EM map must not set the window).
  {
    const auto bentRT = [](double library_rt) { return library_rt < 20.0 ? 200.0 + 8.0 * library_rt : 360.0 + 5.0 * (library_rt - 20.0); };
    std::vector<Truth> bent = truth;
    std::mt19937 rng4(17);
    for (auto& t : bent) t.run_rt = bentRT(t.library_rt) + 2.0 * noise(rng4);
    OpenDIA::CalibrationCollector one_pass(library, traml_ids, options);
    for (double rt = 50.0; rt <= 1050.0; rt += 1.0)
    {
      MSSpectrum spectrum;
      spectrum.setMSLevel(2);
      spectrum.setRT(rt);
      Precursor precursor;
      precursor.setMZ(500.0);
      precursor.setIsolationWindowLowerOffset(60.0);
      precursor.setIsolationWindowUpperOffset(60.0);
      spectrum.setPrecursors({precursor});
      for (const auto& t : bent)
      {
        const double shape = std::exp(-0.5 * std::pow((rt - t.run_rt) / 4.0, 2));
        if (!t.present || shape < 1e-3) continue;
        for (std::size_t f = 0; f < 6; ++f) spectrum.emplace_back(t.fragments[f] * (1.0 + PPM_SHIFT * 1e-6), static_cast<float>(t.intensities[f] * shape));
      }
      for (int k = 0; k < 400; ++k) spectrum.emplace_back(200.0 + 710.0 * uniform(rng4), static_cast<float>(50.0 * uniform(rng4)));
      spectrum.sortByPosition();
      one_pass.consumeSpectrum(spectrum);
    }
    const auto bent_result = one_pass.calibrate();
    require(!bent_result.windowed, "bent gradient calibrates in one pass");
    std::size_t early = 0;
    for (const auto& anchor : bent_result.anchors) early += anchor.used && anchor.library_rt < 10.0;
    require(early >= 15, "early anchors on a bent gradient " + std::to_string(early));
    for (double library_rt : {3.0, 8.0, 50.0})
    {
      require(std::fabs(bent_result.runRT(library_rt) - bentRT(library_rt)) < 6.0,
              "bent RT map at " + std::to_string(library_rt) + ": " + std::to_string(bent_result.runRT(library_rt)) + " vs " +
                std::to_string(bentRT(library_rt)));
    }
  }

  // Out-of-order spectra are rejected rather than silently mis-ordered.
  OpenDIA::CalibrationCollector unordered(library, traml_ids, options);
  bool threw = false;
  for (double rt : {20.0, 10.0})
  {
    MSSpectrum spectrum;
    spectrum.setMSLevel(2);
    spectrum.setRT(rt);
    Precursor precursor;
    precursor.setMZ(500.0);
    precursor.setIsolationWindowLowerOffset(60.0);
    precursor.setIsolationWindowUpperOffset(60.0);
    spectrum.setPrecursors({precursor});
    try
    {
      unordered.consumeSpectrum(spectrum);
    }
    catch (const std::runtime_error&)
    {
      threw = true;
    }
  }
  require(threw, "out-of-order rejection");
  std::cout << "OpenDIACalibration tests passed: anchors=" << result.anchor_targets << " rt_sigma=" << result.rt_map.sigma
            << " ppm=" << result.ms2_offset_ppm << " im=" << result.runIM(1.0) - 1.0 << '\n';
  return 0;
}
