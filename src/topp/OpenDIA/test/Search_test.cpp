// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <extraction/ParallelSort.h>
#include <extraction/Search.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/IONMOBILITY/IMDataConverter.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/KERNEL/Peak1D.h>
#include <OpenMS/METADATA/Precursor.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <functional>
#include <random>
#include <initializer_list>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace OpenMS;

namespace
{
  void require(bool condition, const char* message)
  {
    if (!condition)
    {
      std::fprintf(stderr, "FAILED: %s\n", message);
      throw std::runtime_error(message);
    }
  }

  MSSpectrum spectrum(double rt, double isolation_mz, std::vector<Peak1D> peaks, double half_width = 50.0)
  {
    MSSpectrum result;
    result.setMSLevel(2);
    result.setRT(rt);
    Precursor precursor;
    precursor.setMZ(isolation_mz);
    precursor.setIsolationWindowLowerOffset(half_width);
    precursor.setIsolationWindowUpperOffset(half_width);
    result.setPrecursors({precursor});
    for (const auto& peak : peaks)
    {
      result.push_back(peak);
    }
    return result;
  }

  MSSpectrum spectrumWithIM(double rt, double isolation_mz, std::vector<Peak1D> peaks, std::initializer_list<float> mobilities)
  {
    MSSpectrum result = spectrum(rt, isolation_mz, std::move(peaks));
    require(result.size() == mobilities.size(), "test spectrum peak and IM array lengths differ");
    DataArrays::FloatDataArray im_array;
    IMDataConverter::setIMUnit(im_array, DriftTimeUnit::VSSC);
    im_array.assign(mobilities.begin(), mobilities.end());
    result.getFloatDataArrays().push_back(std::move(im_array));
    return result;
  }

  /// A found candidate with its precursor id; score is the area, or the apex height without an area.
  struct Row
  {
    std::string id;
    double start = 0.0, apex = 0.0, end = 0.0, score = 0.0, fwhm = 0.0, apex_rt_error = 0.0;
    std::size_t support = 0, scans = 0;
    bool operator==(const Row&) const = default;
  };

  std::size_t count(const std::vector<Row>& rows, const std::string& id)
  {
    return static_cast<std::size_t>(std::count_if(rows.begin(), rows.end(), [&id](const Row& row) { return row.id == id; }));
  }

  OpenDIA::SearchOptions defaults()
  {
    OpenDIA::SearchOptions options;
    options.fragment_tolerance_da = 0.01;
    options.rt_window_seconds = 1000.0;
    return options;
  }

  /// Runs a search over @p spectra and returns its candidates in search order.
  std::vector<Row> run(const std::vector<OpenDIA::TransitionQuery>& queries, const OpenDIA::SearchOptions& options,
                       std::vector<MSSpectrum> spectra)
  {
    OpenDIA::StreamSearch search(queries, options);
    for (auto& s : spectra)
    {
      search.consumeSpectrum(s);
    }
    search.finish();
    std::vector<Row> rows;
    for (const auto& c : search.candidates())
    {
      rows.push_back({search.precursorId(c.precursor), c.rt_start, c.rt_apex, c.rt_end, c.area > 0.0 ? c.area : c.apex_intensity,
                      c.fwhm_seconds, c.apex_rt_error_seconds, c.transition_support, c.matched_scans});
    }
    return rows;
  }

  template <typename Action> bool throws(Action action)
  {
    try
    {
      action();
    }
    catch (const Exception::BaseException&)
    {
      return true;
    }
    return false;
  }

  double bell(double rt, double centre, double height = 1000.0)
  {
    return height * std::exp(-0.5 * (rt - centre) * (rt - centre) / 4.0);
  }

  /// Every field of a candidate (precursor as given), for exact comparisons.
  std::vector<double> fields(const OpenDIA::SearchCandidate& c, double precursor)
  {
    std::vector<double> v{precursor, c.rt_start, c.rt_apex, c.rt_end, c.area, c.apex_intensity, double(c.transition_support), double(c.matched_scans),
                          c.apex_rt_error_seconds, c.fwhm_seconds, c.coelution, double(c.peak_rank), double(c.peaks_in_window), double(c.im_error),
                          double(c.ms1_apex), double(c.ms1_correlation), double(c.ms1_scans)};
    for (std::size_t k = 0; k < c.fragment_apex.size(); ++k) v.push_back(c.fragment_apex[k]), v.push_back(c.fragment_area[k]);
    for (const float a : c.ms1_area) v.push_back(a);
    for (double& x : v) if (std::isnan(x)) x = -12345.0;  // NaN == NaN
    return v;
  }

  /// Candidates of a search over @p spectra (each row: fields() with the precursor id from @p id).
  template <typename Search, typename Id>
  std::vector<std::vector<double>> consume(Search& search, std::vector<MSSpectrum> spectra, Id id)
  {
    for (auto& s : spectra) search.consumeSpectrum(s);
    search.finish();
    std::vector<std::vector<double>> rows;
    for (const auto& c : search.candidates()) rows.push_back(fields(c, id(c.precursor)));
    return rows;
  }

  MSSpectrum ms1Spectrum(double rt, std::vector<Peak1D> peaks)
  {
    MSSpectrum result;
    result.setMSLevel(1);
    result.setRT(rt);
    for (const auto& peak : peaks) result.push_back(peak);
    return result;
  }
}

int main()
{
  // One eluting precursor inside the isolation window and one outside it.
  {
    const std::vector<OpenDIA::TransitionQuery> queries = {
      {"analyte", 500.0, 100.0, 20.0, true}, {"analyte", 500.0, 200.0, 20.0, true}, {"other", 700.0, 300.0, 20.0, true}};
    OpenDIA::SearchOptions options = defaults();
    options.min_transitions = 2;
    std::vector<MSSpectrum> spectra;
    for (int i = 0; i < 20; ++i)
    {
      const double rt = 10.0 + i;
      spectra.push_back(spectrum(rt, 500.0, {Peak1D(100.0, bell(rt, 20.0)), Peak1D(200.0, 0.5 * bell(rt, 20.0)), Peak1D(300.0, 999.0)}));
    }
    const auto rows = run(queries, options, spectra);
    require(rows.size() == 1 && rows[0].id == "analyte", "expected one peak of the isolated precursor only");
    require(rows[0].apex == 20.0 && rows[0].support == 2 && rows[0].start < 20.0 && rows[0].end > 20.0, "apex, support or boundaries off");
  }

  // Transitions of one precursor must agree on the decoy label.
  require(throws([] {
            OpenDIA::StreamSearch search({{"mixed", 500.0, 100.0, 0.0, true, 0.0, false, false}, {"mixed", 500.0, 101.0, 0.0, true, 0.0, false, true}},
                                         defaults());
          }),
          "transitions with inconsistent target/decoy labels were accepted");

  // Invalid settings.
  {
    const std::vector<OpenDIA::TransitionQuery> queries = {{"analyte", 500.0, 100.0, 0.0, true}};
    for (const auto& change : std::vector<std::function<void(OpenDIA::SearchOptions&)>>{
           [](auto& o) { o.fragment_tolerance_da = 0.0; }, [](auto& o) { o.ion_mobility_tolerance_vssc = 0.0; },
           [](auto& o) { o.rt_window_seconds = 0.0; }, [](auto& o) { o.min_transitions = 0; }, [](auto& o) { o.picker.max_peaks = 0; }})
    {
      OpenDIA::SearchOptions options = defaults();
      change(options);
      require(throws([&] { OpenDIA::StreamSearch search(queries, options); }), "invalid search option accepted");
    }
  }

  // Isolation metadata: no width is ignored, several and overlapping windows count once, edges are inclusive.
  {
    const std::vector<OpenDIA::TransitionQuery> queries = {{"analyte", 500.0, 100.0, 0.0, false}};
    MSSpectrum no_width = spectrum(10.0, 500.0, {Peak1D(100.0, 10.0)});
    no_width.getPrecursors().front().setIsolationWindowLowerOffset(0.0);
    no_width.getPrecursors().front().setIsolationWindowUpperOffset(0.0);
    require(run(queries, defaults(), {no_width}).empty(), "spectrum with no isolation-width metadata was matched");

    MSSpectrum multi = spectrum(10.0, 500.0, {Peak1D(300.0, 9.0)});
    for (const double centre : {700.0, 710.0})
    {
      Precursor window;
      window.setMZ(centre);
      window.setIsolationWindowLowerOffset(50.0);
      window.setIsolationWindowUpperOffset(50.0);
      multi.getPrecursors().push_back(window);
    }
    const auto multi_rows = run({{"other", 700.0, 300.0, 0.0, false}}, defaults(), {multi});
    require(multi_rows.size() == 1 && multi_rows[0].apex == 10.0 && multi_rows[0].scans == 1, "multiple or overlapping isolation windows were not one scan");

    const std::vector<OpenDIA::TransitionQuery> edges = {
      {"lower_edge", 450.0, 100.0, 0.0, false}, {"upper_edge", 550.0, 101.0, 0.0, false},
      {"below_edge", 449.999, 102.0, 0.0, false}, {"above_edge", 550.001, 103.0, 0.0, false}};
    const auto edge_rows = run(edges, defaults(), {spectrum(10.0, 500.0, {Peak1D(100.0, 10.0), Peak1D(101.0, 10.0), Peak1D(102.0, 10.0), Peak1D(103.0, 10.0)})});
    require(count(edge_rows, "lower_edge") == 1 && count(edge_rows, "upper_edge") == 1, "inclusive isolation-window edge candidates were lost");
    require(count(edge_rows, "below_edge") == 0 && count(edge_rows, "above_edge") == 0, "candidate outside the isolation window was reported");
  }

  // Interleaved lanes: each precursor's trace holds only the scans that isolated it.
  {
    const std::vector<OpenDIA::TransitionQuery> queries = {{"lane_a", 500.0, 100.0, 0.0, false}, {"lane_b", 700.0, 100.0, 0.0, false}};
    const auto rows = run(queries, defaults(), {spectrum(10.0, 500.0, {Peak1D(100.0, 2.0)}), spectrum(20.0, 700.0, {Peak1D(100.0, 5.0)}),
                                                      spectrum(30.0, 500.0, {Peak1D(100.0, 4.0)})});
    require(rows.size() == 2, "expected one peak per lane");
    for (const Row& row : rows)
    {
      if (row.id == "lane_a")
      {
        require(row.apex == 30.0 && row.scans == 2 && row.start == 10.0 && row.end == 30.0, "lane_a trace mixed lanes");
      }
      else
      {
        require(row.apex == 20.0 && row.scans == 1, "lane_b trace mixed lanes");
      }
    }
  }

  // RT window: a scan outside a precursor's window never enters its trace; precursors without a library RT are
  // searched over the whole run and written at the end.
  {
    OpenDIA::SearchOptions options = defaults();
    options.rt_window_seconds = 10.0;
    const std::vector<OpenDIA::TransitionQuery> queries = {{"early", 500.0, 100.0, 20.0, true}, {"untimed", 500.0, 100.0, 0.0, false}};
    std::vector<MSSpectrum> spectra;
    for (int i = 0; i < 100; ++i)
    {
      const double rt = 1.0 + i;
      spectra.push_back(spectrum(rt, 500.0, {Peak1D(100.0, bell(rt, 20.0) + bell(rt, 80.0, 3000.0))}));
    }
    const auto rows = run(queries, options, spectra);
    require(count(rows, "early") == 1 && count(rows, "untimed") == 2, "RT window gating or untimed search changed");
    for (const Row& row : rows)
    {
      if (row.id == "early")
      {
        require(row.apex == 20.0 && row.start >= 10.0 && row.end <= 30.0, "scan outside the RT window entered a trace");
      }
    }
    require(rows.front().id == "early", "candidates must be kept in order of RT-window end, untimed precursors last");
  }

  // Per-precursor RT window: a precursor with its own narrow window sees only its peak. Neighbours in the same lane and
  // chunk keep the search window, also when the narrow window sits between wide ones (chunk ranges not monotone).
  {
    OpenDIA::SearchOptions options = defaults();
    options.rt_window_seconds = 40.0;
    std::vector<OpenDIA::TransitionQuery> queries = {{"wide_a", 500.0, 100.0, 45.0, true}, {"narrow", 500.0, 100.0, 50.0, true},
                                                     {"wide_b", 500.0, 100.0, 55.0, true}};
    queries[1].rt_window_seconds = 8.0;
    std::vector<MSSpectrum> spectra;
    for (int i = 0; i < 100; ++i)
    {
      const double rt = 1.0 + i;
      spectra.push_back(spectrum(rt, 500.0, {Peak1D(100.0, bell(rt, 30.0) + bell(rt, 50.0, 3000.0) + bell(rt, 75.0))}));
    }
    const auto rows = run(queries, options, spectra);
    require(count(rows, "narrow") == 1, "the narrow window holds one peak");
    for (const Row& row : rows)
    {
      if (row.id == "narrow") require(row.apex == 50.0 && row.start >= 42.0 && row.end <= 58.0, "scan outside the narrow window entered a trace");
    }
    require(count(rows, "wide_a") == 3 && count(rows, "wide_b") == 3, "the search window of the other precursors changed");
    // Equal own windows give the same candidates as the search window.
    std::vector<OpenDIA::TransitionQuery> same = queries;
    for (auto& q : same) q.rt_window_seconds = 40.0;
    queries[1].rt_window_seconds = 0.0;
    require(run(same, options, spectra) == run(queries, options, spectra), "an own window equal to the search window changed the candidates");
    // A non-finite or negative own window is rejected.
    for (const double bad : {std::numeric_limits<double>::infinity(), -1.0})
    {
      queries[1].rt_window_seconds = bad;
      bool thrown = false;
      try
      {
        run(queries, options, spectra);
      }
      catch (const Exception::InvalidParameter&)
      {
        thrown = true;
      }
      require(thrown, "an invalid precursor RT window is rejected");
    }
  }

  // RT window endpoints are inclusive in matching as in the trace range: scans at exactly library RT -+ window (100.0
  // -+ 0.2, where |100.2 - 100.0| rounds above 0.2) count, so the candidate equals that of a slightly wider window.
  {
    OpenDIA::SearchOptions options = defaults();
    options.rt_window_seconds = 40.0;
    std::vector<OpenDIA::TransitionQuery> queries = {{"edge", 500.0, 100.0, 100.0, true}, {"edge", 500.0, 200.0, 100.0, true}};
    std::vector<MSSpectrum> spectra;
    for (const double rt : {99.8, 99.9, 100.0, 100.1, 100.2})
    {
      const double h = 10.0 - std::abs(rt - 100.0) * 20.0;
      spectra.push_back(spectrum(rt, 500.0, {Peak1D(100.0, h), Peak1D(200.0, h)}));
    }
    for (auto& q : queries) q.rt_window_seconds = 0.2;
    const auto exact = run(queries, options, spectra);
    for (auto& q : queries) q.rt_window_seconds = 0.25;
    const auto wider = run(queries, options, spectra);
    require(!exact.empty() && exact == wider && exact.front().start == 99.8 && exact.front().end == 100.2,
            "scans at the RT window endpoints are matched");
  }

  // Per-precursor RT windows across chunks (CANDIDATES_PER_CHUNK = 256) of one lane, ordered by library RT: chunk 1
  // (RT 50 +- 40) and chunk 3 (RT 60 +- 40) contain the peak at 50 s, chunk 2 between them (own window 55 +- 1) does
  // not. The chunk lookup must not stop at chunk 2.
  {
    OpenDIA::SearchOptions options = defaults();
    options.rt_window_seconds = 40.0;
    std::vector<OpenDIA::TransitionQuery> queries;
    std::vector<std::string> ids;  // TransitionQuery::precursor_id is a view: the IDs must outlive the search.
    ids.reserve(3 * 256);
    for (const auto& [prefix, rt, own] : {std::tuple{"a", 50.0, 0.0}, std::tuple{"b", 55.0, 1.0}, std::tuple{"c", 60.0, 0.0}})
    {
      for (int i = 0; i < 256; ++i)
      {
        ids.push_back(std::string(prefix) + std::to_string(i));
        queries.push_back({ids.back(), 500.0, 100.0, rt, true});
        queries.back().rt_window_seconds = own;
      }
    }
    std::vector<MSSpectrum> spectra;
    for (int i = 0; i < 100; ++i)
    {
      const double rt = 1.0 + i;
      spectra.push_back(spectrum(rt, 500.0, {Peak1D(100.0, bell(rt, 50.0, 3000.0))}));
    }
    const auto rows = run(queries, options, spectra);
    std::size_t a = 0, b = 0, c = 0;
    for (const Row& row : rows)
    {
      (row.id[0] == 'a' ? a : row.id[0] == 'b' ? b : c) += row.apex == 50.0;
    }
    require(a == 256 && b == 0 && c == 256, "chunks after a chunk without the scan RT were skipped");
  }

  // Ion mobility: applied only when both the library and the spectrum provide 1/K0.
  {
    const std::vector<OpenDIA::TransitionQuery> queries = {{"target", 500.0, 100.0, 0.0, false, 0.80, true}, {"interferer", 500.0, 100.0, 0.0, false, 0.95, true}};
    OpenDIA::SearchOptions options = defaults();
    options.ion_mobility_tolerance_vssc = 0.02;
    auto rows = run(queries, options, {spectrumWithIM(10.0, 500.0, {Peak1D(100.0, 10.0)}, {0.801f}), spectrumWithIM(20.0, 500.0, {Peak1D(100.0, 20.0)}, {0.799f})});
    require(count(rows, "target") == 1 && count(rows, "interferer") == 0, "mobility did not separate target and interferer");

    // Sorting a cell by m/z keeps each mobility with its centroid.
    rows = run(queries, options, {spectrumWithIM(10.0, 500.0, {Peak1D(100.005, 50.0), Peak1D(100.0, 10.0)}, {0.95f, 0.80f})});
    require(rows.size() == 2, "both mobility-separated candidates should match one centroid each");
    for (const Row& row : rows)
    {
      require(row.score == (row.id == "target" ? 10.0 : 50.0), "m/z sorting detached a mobility from its centroid");
    }

    // diaPASEF: one fragment is several points of one frame (mobility scans, TOF bins). The match is the sum of the
    // points inside the m/z and 1/K0 window. The point outside the 1/K0 window does not count.
    rows = run({queries[0]}, options,
               {spectrumWithIM(10.0, 500.0, {Peak1D(99.999, 4.0), Peak1D(100.0, 7.0), Peak1D(100.002, 5.0), Peak1D(100.001, 90.0)},
                               {0.795f, 0.80f, 0.81f, 0.90f})});
    require(rows.size() == 1 && rows[0].score == 16.0, "the points of one fragment in the m/z and 1/K0 window were not summed");

    // The same TOF bin in two mobility scans has the same m/z: both count. A point inside the 1/K0 window but outside
    // the m/z window (0.01 Da) does not.
    rows = run({queries[0]}, options,
               {spectrumWithIM(10.0, 500.0, {Peak1D(100.0, 3.0), Peak1D(100.0, 6.0), Peak1D(100.02, 500.0)}, {0.79f, 0.81f, 0.80f})});
    require(rows.size() == 1 && rows[0].score == 9.0, "equal-m/z points were not summed, or a point outside the m/z window counted");

    // Without a 1/K0 array, every point inside the m/z window counts.
    rows = run({queries[0]}, options, {spectrum(10.0, 500.0, {Peak1D(99.995, 2.0), Peak1D(100.005, 3.0), Peak1D(100.02, 500.0)})});
    require(rows.size() == 1 && rows[0].score == 5.0, "the points of one fragment were not summed without 1/K0");

    // A unitless "Ion Mobility" array parses as milliseconds: ignored by default, 1/K0 only with the opt-in.
    for (const bool opt_in : {false, true})
    {
      MSSpectrum unitless = spectrum(10.0, 500.0, {Peak1D(100.0, 10.0)});
      DataArrays::FloatDataArray im_array;
      im_array.setName("Ion Mobility");
      im_array.push_back(0.80f);
      unitless.getFloatDataArrays().push_back(std::move(im_array));
      require(unitless.getIMData().second == DriftTimeUnit::MILLISECOND, "unitless Ion Mobility array no longer parses as ms");
      OpenDIA::SearchOptions unitless_options = options;
      unitless_options.ion_mobility_array_as_vssc = opt_in;
      rows = run(queries, unitless_options, {unitless});
      require(rows.size() == (opt_in ? 1u : 2u) && (count(rows, "interferer") == 0) == opt_in, "unitless IM opt-in did not control filtering");
    }

    rows = run(queries, options, {spectrum(10.0, 500.0, {Peak1D(100.0, 10.0)})});
    require(rows.size() == 2, "m/z-only fallback changed without raw mobility");
    rows = run({{"unannotated", 500.0, 100.0, 0.0, false}}, options, {spectrumWithIM(10.0, 500.0, {Peak1D(100.0, 10.0)}, {0.95f})});
    require(rows.size() == 1, "m/z-only fallback changed without library mobility");

    MSSpectrum scalar = spectrum(10.0, 500.0, {Peak1D(100.0, 10.0)});
    scalar.setDriftTime(0.95);
    scalar.setDriftTimeUnit(DriftTimeUnit::VSSC);
    rows = run(queries, options, {scalar});
    require(count(rows, "interferer") == 1 && count(rows, "target") == 0, "scalar VSSC mobility did not select the matching candidate");
  }

  // A ppm fragment tolerance scales with m/z: 10 ppm keeps a 0.008 Da error at 1000 but rejects it at 100.
  {
    OpenDIA::SearchOptions options = defaults();
    options.fragment_tolerance_ppm = 10.0;
    const auto rows = run({{"low_mz", 500.0, 100.0, 0.0, false}, {"high_mz", 500.0, 1000.0, 0.0, false}}, options,
                                {spectrum(10.0, 500.0, {Peak1D(100.008, 10.0), Peak1D(1000.008, 10.0)})});
    require(count(rows, "high_mz") == 1 && count(rows, "low_mz") == 0, "ppm tolerance wrong");
  }

  // Two elutions of one precursor separated by a silent gap, plus a second precursor.
  {
    const std::vector<OpenDIA::TransitionQuery> queries = {
      {"twice", 500.0, 100.0, 200.0, true}, {"twice", 500.0, 200.0, 200.0, true},
      {"late", 520.0, 300.0, 400.0, true, 0.0, false, true}, {"late", 520.0, 310.0, 400.0, true, 0.0, false, true}};
    OpenDIA::SearchOptions options = defaults();
    options.rt_window_seconds = 120.0;
    options.min_transitions = 2;
    std::vector<MSSpectrum> spectra;
    for (int i = 0; i < 300; ++i)
    {
      const double rt = 100.0 + 1.5 * i;
      const double a = rt < 210.0 ? bell(rt, 170.0) : 0.4 * bell(rt, 250.0);
      const double b = 2.0 * bell(rt, 400.0);
      std::vector<Peak1D> peaks;
      if (a > 1.0) { peaks.emplace_back(100.0, a); peaks.emplace_back(200.0, 0.5 * a); }
      if (b > 1.0) { peaks.emplace_back(300.0, b); peaks.emplace_back(310.0, 0.7 * b); }
      spectra.push_back(spectrum(rt, 510.0, peaks, 20.0));
    }
    const auto rows = run(queries, options, spectra);
    require(rows.size() == 3, "expected two peaks of 'twice' and one of 'late'");
    std::vector<double> twice_apexes;
    for (const Row& row : rows)
    {
      require(row.end - row.start < 30.0, "boundaries should follow the elution profile, not the RT window");
      if (row.id == "twice") { twice_apexes.push_back(row.apex); }
      else { require(std::abs(row.apex - 400.0) < 1.6, "apex of 'late' is off"); }
    }
    std::sort(twice_apexes.begin(), twice_apexes.end());
    require(twice_apexes.size() == 2 && std::abs(twice_apexes[0] - 170.0) < 1.6 && std::abs(twice_apexes[1] - 250.0) < 1.6,
            "the two elutions of 'twice' were not separated");

    for (const Row& row : rows)
    {
      require(row.fwhm > 3.0 && row.fwhm < 8.0, "FWHM of a sigma-2 s peak should be about 4.7 s");
      require(std::abs(row.apex_rt_error - (row.apex - (row.id == "late" ? 400.0 : 200.0))) < 1e-9, "apex RT error wrong");
    }
  }

  // SearchLibrary input: the same candidates as the TransitionQuery input with the precursors in first-appearance
  // order and each precursor's fragments m/z ascending. The fragments come unsorted and interleaved in the queries.
  {
    std::vector<std::string> ids;
    for (std::size_t c = 0; c < 60; ++c) ids.push_back("q" + std::to_string(c));
    std::vector<OpenDIA::TransitionQuery> queries;
    for (std::size_t t = 0; t < 4; ++t)
    {
      for (std::size_t c = 0; c < ids.size(); ++c)
      {
        const double fragment = 300.0 + static_cast<double>(c) * 0.1 - static_cast<double>(t) * 50.0;
        queries.push_back({ids[c], 450.0 + static_cast<double>(c % 5), fragment, 20.0 + static_cast<double>(c % 7), c % 4 != 0, 0.0, false, c % 2 == 1, 2});
      }
    }
    OpenDIA::SearchLibrary library;
    for (std::size_t c = 0; c < ids.size(); ++c)
    {
      OpenDIA::SearchPrecursor p;
      p.precursor_mz = 450.0 + static_cast<double>(c % 5);
      p.library_rt = 20.0 + static_cast<double>(c % 7);
      p.has_library_rt = c % 4 != 0;
      p.is_decoy = c % 2 == 1;
      p.charge = 2;
      p.key = static_cast<std::uint32_t>(1000 + c);
      library.precursors.push_back(p);
      for (std::size_t t = 4; t-- > 0;) library.fragment_mz.push_back(300.0 + static_cast<double>(c) * 0.1 - static_cast<double>(t) * 50.0);
      library.fragment_offsets.push_back(library.fragment_mz.size());
    }
    std::vector<MSSpectrum> spectra;
    for (std::size_t scan = 0; scan < 40; ++scan)
    {
      const double rt = 10.0 + static_cast<double>(scan);
      std::vector<Peak1D> peaks;
      for (std::size_t c = 0; c < ids.size(); ++c)
        for (std::size_t t = 0; t < 4; ++t)
          peaks.emplace_back(300.0 + static_cast<double>(c) * 0.1 - static_cast<double>(t) * 50.0, bell(rt, 20.0 + static_cast<double>(c % 7), 100.0 + static_cast<double>(t)));
      std::sort(peaks.begin(), peaks.end(), [](const Peak1D& a, const Peak1D& b) { return a.getMZ() < b.getMZ(); });
      spectra.push_back(spectrum(rt, 452.0, peaks));
      // MS1 isotopes M0..M2 of every precursor (charge 2).
      std::vector<Peak1D> ms1;
      for (std::size_t c = 0; c < 5; ++c)
        for (std::size_t k = 0; k < 3; ++k) ms1.emplace_back(450.0 + static_cast<double>(c) + static_cast<double>(k) * 1.0033548 / 2.0, bell(rt, 20.0, 500.0) + 1.0);
      std::sort(ms1.begin(), ms1.end(), [](const Peak1D& a, const Peak1D& b) { return a.getMZ() < b.getMZ(); });
      spectra.push_back(ms1Spectrum(rt + 0.5, ms1));
    }
    OpenDIA::SearchOptions options = defaults();
    options.rt_window_seconds = 15.0;
    options.ms1_evidence = true;
    OpenDIA::StreamSearch by_query(queries, options);
    const auto a = consume(by_query, spectra, [&](std::uint32_t p) { return std::stod(by_query.precursorId(p).substr(1)); });
    OpenDIA::StreamSearch by_library(library, options);
    require(by_library.precursorId(0).empty(), "a SearchLibrary search has no precursor ids");
    const auto b = consume(by_library, spectra, [&](std::uint32_t p) { return double(by_library.precursorKey(p) - 1000); });
    require(!a.empty() && a == b, "SearchLibrary and TransitionQuery input give other candidates");
    bool ms1_seen = false;
    for (const auto& c : by_library.candidates())
    {
      require(c.transition_support <= 4 && c.fragment_apex[4] == 0.0f, "fragment slots past the precursor's fragments");
      ms1_seen = ms1_seen || (c.ms1_area[0] > 0.0f && c.ms1_area[1] > 0.0f && c.ms1_area[2] > 0.0f && c.ms1_scans > 0 && c.ms1_apex > 0.0f);
    }
    require(ms1_seen, "MS1 isotope evidence missing");
    // The survey sink must receive complete evidence in closing order, including the original library keys.
    std::vector<std::vector<double>> delivered;
    std::vector<bool> received(ids.size(), false);
    auto streamed_options = options;
    streamed_options.fragment_evidence = false;  // MS1 still requires all evidence
    OpenDIA::StreamSearch streamed(library, streamed_options, [&](std::uint32_t key, std::span<const OpenDIA::SearchCandidate> peaks)
    {
      require(!peaks.empty() && key >= 1000 && key - 1000 < ids.size(), "invalid candidate batch");
      require(!received[key - 1000], "one precursor delivered twice");
      received[key - 1000] = true;
      for (const auto& c : peaks)
      {
        require(key == 1000 + c.precursor, "wrong precursor key");
        delivered.push_back(fields(c, key - 1000));
      }
    });
    for (auto& s : spectra) streamed.consumeSpectrum(s);
    streamed.finish();
    streamed.finish();
    require(streamed.candidates().empty() && delivered == b, "streaming changed candidate order or evidence");
    const auto taken = by_library.takeCandidates();
    require(taken.size() == b.size() && by_library.candidates().empty(), "takeCandidates moves the candidates out");

    // Without MS1 evidence the MS1 spectra are ignored and the MS1 fields stay empty.
    options.ms1_evidence = false;
    OpenDIA::StreamSearch no_ms1(library, options);
    consume(no_ms1, spectra, [](std::uint32_t p) { return double(p); });
    for (const auto& c : no_ms1.candidates()) require(c.ms1_scans == 0 && c.ms1_area[0] == 0.0f, "MS1 evidence without ms1_evidence");

    // The precursor m/z offset moves the MS1 windows: with the MS1 peaks at +10 ppm, a 2 ppm window finds them with
    // an offset of 10 ppm and not with 0.
    {
      std::vector<MSSpectrum> shifted = spectra;
      for (auto& s : shifted)
        if (s.getMSLevel() == 1)
          for (auto& peak : s) peak.setMZ(peak.getMZ() * (1.0 + 10e-6));
      const auto ms1_found = [&](double offset_ppm)
      {
        OpenDIA::SearchOptions o = defaults();
        o.rt_window_seconds = 15.0;
        o.ms1_evidence = true;
        o.ms1_tolerance_ppm = 2.0;
        o.ms1_offset_ppm = offset_ppm;
        OpenDIA::StreamSearch search(library, o);
        consume(search, shifted, [](std::uint32_t p) { return double(p); });
        bool found = false;
        for (const auto& c : search.candidates()) found = found || (c.ms1_area[0] > 0.0f && c.ms1_scans > 0);
        return found;
      };
      require(ms1_found(10.0), "MS1 peaks at +10 ppm found with an offset of 10 ppm");
      require(!ms1_found(0.0), "MS1 peaks at +10 ppm outside a 2 ppm window without offset");
    }

    // Invalid SearchLibrary input.
    OpenDIA::SearchLibrary unsorted = library;
    std::swap(unsorted.fragment_mz[0], unsorted.fragment_mz[1]);
    require(throws([&] { OpenDIA::StreamSearch search(unsorted, options); }), "fragments out of m/z order accepted");
    OpenDIA::SearchLibrary bad_offsets = library;
    bad_offsets.fragment_offsets.back() += 1;
    require(throws([&] { OpenDIA::StreamSearch search(bad_offsets, options); }), "offsets past the fragments accepted");
    require(throws([&] { OpenDIA::StreamSearch search(OpenDIA::SearchLibrary{}, options); }), "empty SearchLibrary accepted");

    // Fragment limit: 65535 trace slots per precursor. MS1 evidence uses 3 of them for the isotopes.
    const auto wide = [&](std::size_t fragments)
    {
      OpenDIA::SearchLibrary one;
      one.precursors.push_back(library.precursors.front());
      for (std::size_t f = 0; f < fragments; ++f) one.fragment_mz.push_back(200.0 + 0.001 * static_cast<double>(f));
      one.fragment_offsets = {0, fragments};
      return one;
    };
    options.ms1_evidence = false;
    { OpenDIA::StreamSearch search(wide(65535), options); }
    require(throws([&] { OpenDIA::StreamSearch search(wide(65536), options); }), "65536 fragments accepted");
    options.ms1_evidence = true;
    { OpenDIA::StreamSearch search(wide(65532), options); }
    require(throws([&] { OpenDIA::StreamSearch search(wide(65533), options); }), "MS1 isotope slots past the 16-bit slot range accepted");
  }

  // Untimed precursors all close at finish(), over more than one picking batch. Check the compact path
  // against the full peak including mobility filtering, overlapping lanes and a missing scan.
  {
    OpenDIA::SearchLibrary library;
    OpenDIA::SearchPrecursor p;
    p.precursor_mz = 500.0;
    p.has_precursor_im = true;
    p.precursor_im = 1.0;
    for (std::uint32_t i = 0; i < 8201; ++i)
    {
      p.key = i + 71;
      library.precursors.push_back(p);
      library.fragment_mz.insert(library.fragment_mz.end(), {100.0, 200.0});
      library.fragment_offsets.push_back(library.fragment_mz.size());
    }
    std::vector<MSSpectrum> spectra;
    for (int i = 0; i < 15; ++i)
    {
      const auto y = static_cast<float>(bell(i, 7.0));
      const double centre = i % 2 == 0 ? 490.0 : 510.0;
      if (i == 1) spectra.push_back(spectrum(i, centre, {}));
      else spectra.push_back(spectrumWithIM(i, centre, {{200.0, y}, {100.0, y}, {100.0, 1e6f}}, {1.01f, 0.99f, 1.1f}));
    }
    auto options = defaults();
    OpenDIA::StreamSearch reference(library, options);
    for (auto& s : spectra) reference.consumeSpectrum(s);
    reference.finish();
    const auto& expected = reference.candidates();
    require(expected.size() == library.precursors.size() && std::isfinite(expected[0].im_error), "missing reference peaks or mobility");
    std::size_t next = 0;
    options.fragment_evidence = false;
    OpenDIA::StreamSearch compact(library, options, [&](std::uint32_t key, std::span<const OpenDIA::SearchCandidate> peaks)
    {
      require(next < expected.size() && peaks.size() == 1 && key == next + 71, "wrong order across picking batches");
      OpenDIA::SearchCandidate summary;
      static_cast<OpenDIA::SearchPeak&>(summary) = expected[next];
      require(fields(peaks[0], peaks[0].precursor) == fields(summary, summary.precursor), "compact peak or omitted evidence differs");
      ++next;
    });
    for (auto& s : spectra) compact.consumeSpectrum(s);
    require(next == 0, "untimed precursor closed before finish");
    compact.finish();
    require(next == expected.size() && compact.candidates().empty(), "compact search lost or retained candidates");
  }

  // parallelSort: equals std::sort for a total order, with any thread count, also on blocks of unequal size.
  {
    std::mt19937_64 rng(7);
    std::vector<std::pair<int, std::uint32_t>> values(200003);
    for (std::uint32_t i = 0; i < values.size(); ++i) values[i] = {static_cast<int>(rng() % 1000), i};
    std::vector<std::pair<int, std::uint32_t>> expected = values;
    std::sort(expected.begin(), expected.end());
    for (const int threads : {1, 3, 4, 8})
    {
#ifdef _OPENMP
      const int original = omp_get_max_threads();
      omp_set_num_threads(threads);
#endif
      std::vector<std::pair<int, std::uint32_t>> sorted = values;
      OpenDIA::parallelSort(sorted, [](const auto& l, const auto& r) { return l < r; });
#ifdef _OPENMP
      omp_set_num_threads(original);
#endif
      require(sorted == expected, "parallelSort differs from std::sort");
      (void)threads;
    }
    std::vector<int> small{3, 1, 2};
    OpenDIA::parallelSort(small, [](int l, int r) { return l < r; });
    require(small == std::vector<int>({1, 2, 3}), "parallelSort of a small vector");
  }

#ifdef _OPENMP
  // More than one chunk per lane, several lanes and several batches: output must not depend on the thread count.
  {
    std::vector<std::string> ids;
    for (std::size_t c = 0; c < 900; ++c) { ids.push_back("p" + std::to_string(c)); }
    std::vector<OpenDIA::TransitionQuery> queries;
    for (std::size_t c = 0; c < ids.size(); ++c)
    {
      const double precursor_mz = (c % 3 == 0 ? 450.0 : 650.0) + static_cast<double>(c) * 0.01;
      const double library_rt = 20.0 + static_cast<double>(c % 97);
      for (std::size_t t = 0; t < 3; ++t)
      {
        queries.push_back({ids[c], precursor_mz, 100.0 + static_cast<double>(c % 256) * 0.02 + static_cast<double>(t) * 0.005, library_rt, c % 7 != 0});
      }
    }
    std::vector<MSSpectrum> spectra;
    for (std::size_t scan = 0; scan < 240; ++scan)
    {
      const double rt = 1.0 + 0.5 * static_cast<double>(scan);
      std::vector<Peak1D> peaks;
      for (std::size_t c = 0; c < 256; ++c)
      {
        const double fragment_mz = 100.0 + static_cast<double>(c) * 0.02;
        const double height = 100.0 + static_cast<double>(c);
        for (std::size_t t = 0; t < 3; ++t) { peaks.emplace_back(fragment_mz + static_cast<double>(t) * 0.005, bell(rt, 20.0 + static_cast<double>(c % 97), height) + 1.0); }
      }
      spectra.push_back(spectrum(rt, scan % 2 == 0 ? 500.0 : 700.0, peaks));
    }
    OpenDIA::SearchOptions options = defaults();
    options.rt_window_seconds = 15.0;
    const int original = omp_get_max_threads();
    omp_set_num_threads(1);
    const auto serial = run(queries, options, spectra);
    omp_set_num_threads(4);
    const auto parallel = run(queries, options, spectra);
    // An odd worker count exercises a different assignment of chunks.
    omp_set_num_threads(3);
    const auto odd = run(queries, options, spectra);
    // timsTOF frames are not sorted by m/z: the same scans in reverse peak order go through the per-cell sort of
    // flushBatch_ (cells in parallel) and must give the same candidates.
    std::vector<MSSpectrum> reversed = spectra;
    for (MSSpectrum& s : reversed) { std::reverse(s.begin(), s.end()); }
    require(!reversed.front().isSorted(), "the reversed scans are not sorted by m/z");
    omp_set_num_threads(4);
    const auto unsorted = run(queries, options, reversed);
    // Change the isolation boundaries after three batches without changing which precursors each scan
    // isolates. A second lane now shares precursors with the first. Compare the entire peak evidence
    // across the switch from exclusive chunk ownership to the shared merge, also on an odd worker count.
    OpenDIA::StreamSearch direct(queries, options);
    const auto id = [](std::uint32_t i) { return i; };
    const auto direct_peaks = consume(direct, spectra, id);
    for (std::size_t scan = 96; scan < spectra.size(); scan += 4)
      spectra[scan].getPrecursors().front().setIsolationWindowLowerOffset(51.0);
    omp_set_num_threads(3);
    OpenDIA::StreamSearch shared(queries, options);
    require(direct_peaks == consume(shared, spectra, id), "overlapping lanes changed the ordered peak evidence");
    omp_set_num_threads(original);
    require(serial == parallel, "candidates changed with the thread count");
    require(serial == odd, "candidates changed with 3 threads");
    require(serial == unsorted, "candidates changed with unsorted scans");
    require(serial.size() >= ids.size(), "expected at least one peak per precursor");
  }
#endif
  return 0;
}
