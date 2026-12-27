// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
#include <workflow/Workflow.h>
#include <workflow/CrossRunRT.h>
#include <workflow/RunPool.h>
#include <workflow/RunLog.h>
#include <workflow/RunDataError.h>

#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/METADATA/Precursor.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <mutex>
#include <thread>
#include <charconv>
#include <cstdint>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <numeric>
#include <set>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace OpenMS::OpenDIA;
namespace fs = std::filesystem;

namespace
{
void require(bool condition, const std::string& message)
{
  if (! condition) throw std::runtime_error(message);
}

bool same(double a, double b)
{
  return a == b || (std::isnan(a) && std::isnan(b));
}

// Independent, materialized oracle: group by precursor in first-fragment order, then sort the complete
// scoring list by numeric transition ID before truncation. This is deliberately not a bounded insertion list.
void compareLegacy(const AnalysisLibrary& actual, const Library& search, const Library& scoring)
{
  std::vector<std::string> order;
  std::unordered_map<std::string, std::vector<const LibraryTransition*>> search_groups, scoring_groups;
  for (const auto& t : search.transitions)
  {
    if (! search_groups.count(t.peptide_ref)) order.push_back(t.peptide_ref);
    search_groups[t.peptide_ref].push_back(&t);
  }
  for (const auto& t : scoring.transitions)
    scoring_groups[t.peptide_ref].push_back(&t);
  require(actual.precursors.size() == order.size(), "legacy precursor count");
  require(actual.fragment_offset.size() == order.size() + 1 && actual.fragment_offset.front() == 0
            && actual.fragment_offset.back() == search.transitions.size(),
          "legacy CSR extent");
  for (std::size_t i = 0; i < order.size(); ++i)
  {
    const auto& id = order[i];
    const auto& p = actual.precursors[i];
    require(p.id == id && actual.find(id) == i, "first-fragment precursor order and index");
    const auto c = std::find_if(search.compounds.begin(), search.compounds.end(), [&](const auto& x) { return x.id == id; });
    require(c != search.compounds.end(), "oracle missing compound");
    std::string proteins;
    for (const auto& protein : c->protein_refs)
    {
      if (! proteins.empty()) proteins += ';';
      proteins += protein;
    }
    require(p.sequence == c->sequence && p.charge == c->charge && same(p.library_rt, c->rt) && same(p.library_im, c->drift_time)
              && p.has_library_rt == std::isfinite(c->rt) && actual.protein_sets.at(p.proteins) == proteins,
            "legacy precursor metadata");
    const auto& fragments = search_groups.at(id);
    require(p.mz == fragments.front()->precursor_mz && p.decoy == fragments.front()->decoy, "legacy precursor identity");
    require(actual.fragment_offset[i + 1] - actual.fragment_offset[i] == fragments.size(), "legacy CSR group size");
    for (std::size_t f = 0; f < fragments.size(); ++f)
    {
      const auto& got = actual.fragments[actual.fragment_offset[i] + f];
      const auto& expected = *fragments[f];
      require(got.transition == std::stoll(expected.transition_name) && got.product_mz == expected.product_mz
                && got.library_intensity == expected.library_intensity,
              "stable interleaved fragment grouping");
    }
    auto list = scoring_groups[id];
    std::stable_sort(list.begin(), list.end(),
                     [](const auto* a, const auto* b) { return std::stoll(a->transition_name) < std::stoll(b->transition_name); });
    list.resize(std::min<std::size_t>(12, list.size()));
    require(p.scoring_count == list.size(), "legacy top12 count");
    double maximum = 1e-12;
    for (const auto* t : list)
      maximum = std::max(maximum, t->library_intensity);
    for (std::size_t s = 0; s < list.size(); ++s)
    {
      const bool in_search
        = std::any_of(fragments.begin(), fragments.end(), [&](const auto* t) { return t->getAnnotation() == list[s]->getAnnotation(); });
      require(p.scoring_mz[s] == list[s]->product_mz && p.scoring_library[s] == list[s]->library_intensity / maximum
                && p.scoring_in_search[s] == in_search,
              "legacy top12 numeric order, normalization and annotation membership");
    }
    for (std::size_t s = list.size(); s < 12; ++s)
    {
      require(p.scoring_mz[s] == 0.0 && p.scoring_library[s] == 0.0 && ! p.scoring_in_search[s], "unused scoring slots cleared");
    }
  }
  require(actual.find("not-a-precursor") == UINT32_MAX, "unknown precursor lookup");
}

std::uint64_t fnv(const std::string& text)
{
  std::uint64_t hash = 14695981039346656037ULL;
  for (const unsigned char c : text)
    hash = (hash ^ c) * 1099511628211ULL;
  return hash;
}

Library synthetic(bool scoring, unsigned seed)
{
  Library library;
  const std::vector<std::string> ids = {"101", "201", "102", "202", "103", "203", "104"};
  const std::vector<std::string> sequences = {"PEPTIDE", "EDITPEP", "PEPTIDE", "EDITPEP", "PEPT(UniMod:21)IDE", "EDITPEP", "OTHER"};
  const std::vector<std::string> names = {"pep_z2", "DECOY_pep_z2", "pep_z3", "DECOY_pep_z3", "pep_mod", "DECOY_pep_mod", "alone"};
  for (std::size_t i = 0; i < ids.size(); ++i)
  {
    LibraryCompound c;
    c.id = ids[i];
    c.sequence = sequences[i];
    c.charge = i == 2 || i == 3 ? 3 : 2;
    c.rt = i == 6 ? std::nan("") : 10.0 + i;
    c.drift_time = i == 6 ? -1.0 : 0.8 + i * 0.01;
    if (i < 4) c.protein_refs = {"P1", "P2"};
    else if (i < 6)
      c.protein_refs = {"P2", "P1"};
    library.compounds.push_back(c);
    library.traml_ids.emplace_back(ids[i], names[i]);
    const int count = scoring ? (i == 6 ? 0 : 19) : (i == 6 ? 2 : 6);
    for (int f = 0; f < count; ++f)
    {
      LibraryTransition t;
      t.transition_name = std::to_string(1000 * f + i + 1);
      t.peptide_ref = ids[i];
      t.product_mz = 200.0 + 20 * i + f;
      t.precursor_mz = 500.0 + i;
      t.precursor_im = c.drift_time;
      // Maximum intensity is outside the top12. It must not enter the retained-fragment normalization.
      t.library_intensity = f == 18 ? 100000.0 : (i == 5 ? 0.0 : f + 1.0);
      t.fragment_type = f % 2 ? "b" : "y";
      t.fragment_nr = static_cast<std::int16_t>(f + 1);
      t.fragment_charge = f % 3 == 0 ? 2 : 1;
      t.decoy = i % 2 == 1;
      library.transitions.push_back(t);
    }
  }
  // Compounds without fragments must not become compact precursors.
  LibraryCompound empty;
  empty.id = "999";
  library.compounds.push_back(empty);
  library.traml_ids.emplace_back("999", "empty");
  std::mt19937 random(seed);
  std::shuffle(library.transitions.begin(), library.transitions.end(), random);
  // Make traversal order explicitly unlike compound and numeric transition order.
  return library;
}

void checkIdentity(const AnalysisLibrary& library)
{
  require(library.pairs == 4, "dense target-decoy pair count");
  require(library.protein_sets.size() == 3, "protein columns interned including empty and reordered references");
  require(library.calibration_pairs.size() == 3, "calibration target-decoy pairs");
  for (const auto& [target, decoy] : library.calibration_pairs)
  {
    require(! library.precursors[target].decoy && library.precursors[decoy].decoy && library.precursors[target].decoy_partner == decoy,
            "calibration partner indices");
  }
  for (const auto& [target_id, decoy_id, key] :
       std::vector<std::tuple<std::string, std::string, std::string>> {{"101", "201", "pep_z2"}, {"102", "202", "pep_z3"}, {"103", "203", "pep_mod"}})
  {
    const auto target = library.find(target_id), decoy = library.find(decoy_id);
    const auto& t = library.precursors[target];
    const auto& d = library.precursors[decoy];
    require(t.pair == d.pair && t.decoy_partner == decoy && d.decoy_partner == UINT32_MAX, "pair and partner identity");
    for (const auto index : {target, decoy})
    {
      const auto& p = library.precursors[index];
      require(p.fold == fnv("PEPTIDE") % 3 && p.rt_fold == fnv("PEPTIDE") % 5 && p.family_seed == fnv("vPEPTIDE") && p.pair_seed == fnv("v" + key)
                && p.trace_safe,
              "unmodified target family hashes, folds and seeds");
    }
  }
  const auto& a = library.precursors[library.find("101")];
  const auto& b = library.precursors[library.find("102")];
  const auto& mod = library.precursors[library.find("103")];
  require(a.sibling_group == b.sibling_group && a.sibling_group != mod.sibling_group && library.sibling_group_sizes.at(a.sibling_group) == 2
            && library.sibling_group_sizes.at(mod.sibling_group) == 1,
          "siblings share modified sequence, not unmodified family");
  require(library.sibling_group_sizes.at(library.precursors[library.find("201")].sibling_group) == 3, "decoy sibling group size");
  require(a.proteins == b.proteins && a.proteins != mod.proteins, "protein reference order and interning");
  require(library.find("999") == UINT32_MAX, "fragmentless precursor omitted");
}
} // namespace

namespace
{
bool transitionLess(std::int64_t a, std::int64_t b)
{
  return std::to_string(a) < std::to_string(b);
}

/// The search queries in the order of the former query list: every fragment, sorted by precursor m/z, product m/z,
/// untimed first, RT, transition ID (as text), precursor ID (stable).
std::vector<TransitionQuery> formerQueries(const AnalysisLibrary& lib, const CalibrationRT& cal)
{
  struct Key
  {
    double precursor_mz, product_mz, seconds;
    std::uint32_t precursor;
    bool has_rt;
    std::uint64_t fragment;
  };
  const double factor = 1.0 + cal.ms2_offset_ppm * 1e-6;
  std::vector<Key> keys;
  for (std::uint32_t pi = 0; pi < lib.precursors.size(); ++pi)
  {
    double rt = lib.precursors[pi].library_rt;
    if (std::isfinite(rt)) rt = cal.map(rt);
    for (std::uint64_t f = lib.fragment_offset[pi]; f < lib.fragment_offset[pi + 1]; ++f)
    {
      double product = lib.fragments[f].product_mz;
      product *= factor;
      keys.push_back({lib.precursors[pi].mz, product, std::isfinite(rt) ? rt : 0.0, pi, std::isfinite(rt), f});
    }
  }
  std::stable_sort(keys.begin(), keys.end(), [&lib](const Key& l, const Key& r)
  {
    if (l.precursor_mz != r.precursor_mz) return l.precursor_mz < r.precursor_mz;
    if (l.product_mz != r.product_mz) return l.product_mz < r.product_mz;
    if (l.has_rt != r.has_rt) return !l.has_rt;
    if (l.has_rt && l.seconds != r.seconds) return l.seconds < r.seconds;
    const std::int64_t a = lib.fragments[l.fragment].transition, b = lib.fragments[r.fragment].transition;
    if (a != b) return transitionLess(a, b);
    return lib.precursors[l.precursor].id < lib.precursors[r.precursor].id;
  });
  std::vector<TransitionQuery> queries;
  for (const Key& k : keys)
  {
    const auto& p = lib.precursors[k.precursor];
    double im = p.library_im;
    if (cal.has_im && std::isfinite(im) && im > 0.0) im = cal.im_intercept + cal.im_slope * im;
    queries.push_back({p.id, k.precursor_mz, k.product_mz, k.seconds, k.has_rt, im, std::isfinite(im) && im > 0.0, p.decoy, p.charge});
  }
  return queries;
}

/// A library with ties in precursor m/z, product m/z and RT, untimed precursors and repeated fragment m/z.
AnalysisLibrary searchOrderLibrary()
{
  AnalysisLibrary lib;
  std::mt19937 random(11);
  lib.fragment_offset.push_back(0);
  for (std::uint32_t i = 0; i < 120; ++i)
  {
    const std::string id = std::to_string(5000 - 7 * i);
    lib.index.emplace(id, i);
    AnalysisLibrary::Precursor p;
    p.id = lib.index.find(id)->first;
    p.charge = 2 + static_cast<int>(i % 2);
    p.mz = 500.0 + static_cast<double>(random() % 6);
    p.library_rt = i % 9 == 0 ? std::nan("") : 20.0 + static_cast<double>(random() % 5);
    p.has_library_rt = std::isfinite(p.library_rt);
    p.library_im = 0.9;
    p.decoy = i % 2 == 1;
    p.pair = i / 2;
    lib.precursors.push_back(p);
    const std::size_t count = 3 + random() % 5;
    for (std::size_t f = 0; f < count; ++f)
    {
      const double mz = 300.0 + static_cast<double>(random() % 40) * 2.5;
      lib.fragments.push_back({mz, 1.0 + static_cast<double>(f), static_cast<std::int64_t>(random() % 1000)});
    }
    lib.fragment_offset.push_back(lib.fragments.size());
  }
  return lib;
}

/// Candidate rows with the library precursor ID, for exact comparisons.
template <typename Id>
std::vector<std::tuple<std::string, double, double, double, double, std::uint32_t, std::uint32_t, double>> searchRows(StreamSearch& search, Id id)
{
  std::vector<OpenMS::MSSpectrum> spectra;
  for (std::size_t scan = 0; scan < 60; ++scan)
  {
    OpenMS::MSSpectrum s;
    s.setMSLevel(2);
    s.setRT(5.0 + static_cast<double>(scan));
    OpenMS::Precursor window;
    window.setMZ(503.0);
    window.setIsolationWindowLowerOffset(10.0);
    window.setIsolationWindowUpperOffset(10.0);
    s.setPrecursors({window});
    for (std::size_t k = 0; k < 40; ++k)
    {
      const double rt = s.getRT(), centre = 20.0 + static_cast<double>(k % 5);
      s.push_back(OpenMS::Peak1D(300.0 + static_cast<double>(k) * 2.5, 1.0 + 1000.0 * std::exp(-0.5 * (rt - centre) * (rt - centre) / 4.0)));
    }
    spectra.push_back(std::move(s));
  }
  for (auto& s : spectra) search.consumeSpectrum(s);
  search.finish();
  std::vector<std::tuple<std::string, double, double, double, double, std::uint32_t, std::uint32_t, double>> rows;
  for (const auto& c : search.candidates())
    rows.emplace_back(id(c.precursor), c.rt_start, c.rt_apex, c.rt_end, c.area, c.transition_support, c.matched_scans, c.coelution);
  return rows;
}

void searchLibraryTests()
{
  const AnalysisLibrary lib = searchOrderLibrary();
  CalibrationRT cal;
  cal.map.library_rt = {0.0, 100.0};
  cal.map.run_rt = {0.0, 100.0};
  cal.map.low_slope = cal.map.high_slope = 1.0;
  cal.ms2_offset_ppm = 3.0;
  cal.has_im = true;
  cal.im_intercept = 0.01;
  SearchOptions options;
  options.fragment_tolerance_da = 0.01;
  options.rt_window_seconds = 10.0;
  options.ion_mobility_tolerance_vssc = 0.05;

  // The SearchLibrary of makeSearchLibrary numbers the precursors and orders their fragments as the former query list.
  const std::vector<TransitionQuery> queries = formerQueries(lib, cal);
  const SearchLibrary library = makeSearchLibrary(lib, cal, {});
  std::vector<std::string_view> order;
  std::unordered_map<std::string_view, std::vector<double>> fragments;
  for (const auto& q : queries)
  {
    if (!fragments.count(q.precursor_id)) order.push_back(q.precursor_id);
    fragments[q.precursor_id].push_back(q.fragment_mz);
  }
  require(order.size() == library.precursors.size(), "makeSearchLibrary keeps every precursor");
  for (std::size_t k = 0; k < order.size(); ++k)
  {
    const auto& p = library.precursors[k];
    require(lib.precursors[p.key].id == order[k], "makeSearchLibrary precursor order");
    auto expected = fragments[order[k]];
    std::stable_sort(expected.begin(), expected.end());
    const std::vector<double> actual(library.fragment_mz.begin() + static_cast<std::ptrdiff_t>(library.fragment_offsets[k]),
                                     library.fragment_mz.begin() + static_cast<std::ptrdiff_t>(library.fragment_offsets[k + 1]));
    require(actual == expected, "makeSearchLibrary fragment m/z");
    require(p.charge == lib.precursors[p.key].charge && p.is_decoy == lib.precursors[p.key].decoy && same(p.precursor_im, 0.91),
            "makeSearchLibrary precursor fields");
  }
  // The same candidates as the TransitionQuery input.
  StreamSearch by_query(queries, options);
  const auto a = searchRows(by_query, [&](std::uint32_t p) { return by_query.precursorId(p); });
  StreamSearch by_library(library, options);
  const auto b = searchRows(by_library, [&](std::uint32_t p) { return std::string(lib.precursors[by_library.precursorKey(p)].id); });
  require(!a.empty() && a == b, "SearchLibrary from makeSearchLibrary and the former query list give other candidates");

  // population: only the selected precursors get a query (library keys), with the same candidates as in the full search.
  {
    std::vector<char> population(lib.precursors.size(), 0);
    std::set<std::string> selected;
    for (std::size_t pi = 0; pi < lib.precursors.size(); pi += 2) population[pi] = 1, selected.insert(std::string(lib.precursors[pi].id));
    const SearchLibrary part = makeSearchLibrary(lib, cal, {}, nullptr, 0, {}, &population);
    bool keys = !part.precursors.empty();
    for (const auto& p : part.precursors) keys = keys && population[p.key] == 1;
    require(keys, "makeSearchLibrary population: only selected precursors, library keys");
    StreamSearch by_part(part, options);
    const auto c = searchRows(by_part, [&](std::uint32_t p) { return std::string(lib.precursors[by_part.precursorKey(p)].id); });
    std::remove_const_t<decltype(c)> expected;
    for (const auto& row : b)
      if (selected.count(std::get<0>(row))) expected.push_back(row);
    require(!c.empty() && c == expected, "makeSearchLibrary population: same candidates as the full search for the selected precursors");
    const std::vector<char> none(lib.precursors.size(), 0);
    require(makeSearchLibrary(lib, cal, {}, nullptr, 0, {}, &none).precursors.empty(), "makeSearchLibrary population: empty selection");
  }

  // fixed_rt keeps library order and skips NaN.
  std::vector<double> fixed(lib.precursors.size(), std::nan(""));
  fixed[3] = 40.0;
  fixed[1] = 30.0;
  const SearchLibrary stage2 = makeSearchLibrary(lib, cal, {}, &fixed);
  require(stage2.precursors.size() == 2 && stage2.precursors[0].key == 1 && stage2.precursors[1].key == 3 &&
          stage2.precursors[0].library_rt == 30.0 && stage2.precursors[1].has_library_rt, "fixed_rt");
}

void crossRunTests()
{
  {
    // IsotonicMap: pooled violators, pooled ties, linear interpolation, clipped outside.
    const IsotonicMap map({{1.0, 1.0}, {2.0, 3.0}, {3.0, 2.0}, {4.0, 4.0}});
    require(map(0.0) == 1.0 && map(5.0) == 4.0 && map(2.0) == 2.5 && map(3.0) == 2.5 && std::fabs(map(3.5) - 3.25) < 1e-12,
            "isotonic map: violators pooled, interpolated, clipped");
    const IsotonicMap ties({{1.0, 0.0}, {1.0, 2.0}, {2.0, 5.0}, {std::numeric_limits<double>::quiet_NaN(), 9.0}});
    require(ties(1.0) == 1.0 && ties(2.0) == 5.0, "isotonic map: equal x pooled, non-finite points ignored");
    require(IsotonicMap().empty() && std::isnan(IsotonicMap()(1.0)) && std::isnan(map(std::numeric_limits<double>::infinity())),
            "isotonic map: empty map and non-finite x give NaN");
  }
  {
    // CrossRunAligner: 600 pairs, four runs. A centre is one source's mapped apex (its jitter plus the map error), so
    // the bounds allow 7.5 s (over 5,000 seeds the largest error inside the RT range was 5.8 s). Run RT of target k:
    // base_k in run 0, base + 30 in run 1, a
    // monotone nonlinear warp of it in run 2, base + 10 in run 3, plus +-2 s jitter (+-30 s in run 3, a poor run that
    // the map MAD down-weights). Targets 0-499 are confident (run q 0.001) in all runs. Targets 500-549 only in run 0
    // (no centre in run 0: its own apex never makes its centre). Targets 550-599 only in runs 1 and 2. Decoys of pairs
    // 0-99 are confident hits at the RT of target k + 40 in every run: they get their own centre. Other decoys of pairs
    // with a target centre get it as partners.
    AnalysisLibrary lib;
    const std::size_t pairs = 600;
    lib.precursors.resize(2 * pairs);
    for (std::size_t k = 0; k < pairs; ++k)
    {
      lib.precursors[2 * k].decoy = false;
      lib.precursors[2 * k].decoy_partner = static_cast<std::uint32_t>(2 * k + 1);
      lib.precursors[2 * k + 1].decoy = true;
      lib.precursors[2 * k].rt_fold = lib.precursors[2 * k + 1].rt_fold = static_cast<std::uint8_t>(k % 5);
    }
    std::mt19937 rng(3);
    std::uniform_real_distribution<double> jitter(-2.0, 2.0), noisy(-30.0, 30.0);
    // Targets 500-599 lie between targets 0-499 (inside the range the maps are fitted on; outside it a map is clipped).
    const auto rt = [](std::size_t run, std::size_t k)
    {
      const double base = k < 500 ? 100.0 + 5.0 * static_cast<double>(k) : 102.5 + 25.0 * static_cast<double>(k - 500);
      if (run == 0) return base;
      if (run == 1) return base + 30.0;
      if (run == 2) return 1.1 * base + 15.0 * std::sin(base / 400.0);
      return base + 10.0;
    };
    std::vector<RunResult> runs(4);
    for (std::size_t r = 0; r < runs.size(); ++r)
    {
      for (std::size_t k = 0; k < pairs; ++k)
      {
        const bool confident = k < 500 || (k < 550 ? r == 0 : (r == 1 || r == 2));
        RunWindow w;
        w.precursor = static_cast<std::uint32_t>(2 * k);
        w.peak.rt_apex = rt(r, k) + (r == 3 ? noisy(rng) : jitter(rng));
        w.peak.fwhm_seconds = 6.0;
        w.peak.area = 1000.0 + static_cast<double>(k);  // same area ranks in every run
        w.score = 5.0f;
        w.q_value = confident ? 0.001 : 0.5;
        runs[r].windows.push_back(w);
        // A weaker window of the same target elsewhere does not count.
        RunWindow weak = w;
        weak.peak.rt_apex += 400.0;
        weak.score = 1.0f;
        runs[r].windows.push_back(weak);
        RunWindow decoy = w;
        decoy.precursor = static_cast<std::uint32_t>(2 * k + 1);
        if (k < 100) decoy.peak.rt_apex = rt(r, k + 40) + (r == 3 ? noisy(rng) : jitter(rng));
        decoy.q_value = k < 100 ? 0.001 : 0.5;
        runs[r].windows.push_back(decoy);
      }
    }
    const CrossRunAligner aligner(lib, {&runs[0], &runs[1], &runs[2], &runs[3]});
    const CrossRunRT cross = aligner.forRun(0);
    require(cross.sources == 3 && cross.targets == 500 + 50 && cross.decoys == 100 && cross.partners == 450,
            "cross-run RT: sources " + std::to_string(cross.sources) + " targets " + std::to_string(cross.targets) + " decoys " +
              std::to_string(cross.decoys) + " partners " + std::to_string(cross.partners));
    for (std::size_t k = 0; k < pairs; ++k)
    {
      const double c = cross.centre_s[2 * k];
      if (k >= 500 && k < 550)
      {
        require(std::isnan(c) && std::isnan(cross.centre_s[2 * k + 1]) && cross.window_s[2 * k] == 0.0f,
                "cross-run RT: a run's own apex never makes its centre");
        continue;
      }
      // At both ends of the RT range the map is clipped to its outermost fitted point (one fold is held out): looser.
      const double bound = (k < 5 || (k >= 495 && k < 500)) ? 15.0 : 7.5;
      require(std::fabs(c - rt(0, k)) < bound, "cross-run RT: centre of target " + std::to_string(k) + " " + std::to_string(c));
      if (k < 100)
        require(std::fabs(cross.centre_s[2 * k + 1] - rt(0, k + 40)) < 7.5, "cross-run RT: a confident decoy gets its own centre");
      else
        require(cross.centre_s[2 * k + 1] == c && cross.window_s[2 * k + 1] == cross.window_s[2 * k],
                "cross-run RT: the paired decoy gets the target's centre and window");
    }
    // Targets 0-499 have three sources (bin 2-3), targets 550-599 two (same bin, not confident here: no residual).
    require(cross.residual_points == 500 && cross.bins[1].residuals == 500 && !cross.bins[1].pooled && cross.bins[0].pooled &&
              cross.bins[0].residuals == 0, "cross-run RT: residuals by source-count bin");
    require(cross.fwhm_s == 6.0 && cross.bins[1].window_s > 6.0 && cross.bins[1].window_s < 6.0 + 7.0 &&
              cross.window_s[0] == static_cast<float>(cross.bins[1].window_s),
            "cross-run RT: window " + std::to_string(cross.bins[1].window_s));
    // An empty bin uses the pooled quantile also when any non-empty bin may stand alone (min_bin 0).
    {
      CrossRunOptions any_bin;
      any_bin.min_bin = 0;
      const CrossRunRT zero = CrossRunAligner(lib, {&runs[0], &runs[1], &runs[2], &runs[3]}, any_bin).forRun(0);
      require(zero.bins[0].pooled && !zero.bins[1].pooled && std::isfinite(zero.bins[0].window_s) &&
                std::all_of(zero.window_s.begin(), zero.window_s.end(), [](float v) { return std::isfinite(v); }),
              "cross-run RT: an empty bin is pooled with min_bin 0");
    }
    require(cross.map_mad_s > 0.5 && cross.map_mad_s < 5.0, "cross-run RT: median map MAD " + std::to_string(cross.map_mad_s));
    // A failed run (nullptr) is skipped. With no other run there is no centre.
    const CrossRunRT alone = CrossRunAligner(lib, {&runs[0], nullptr}).forRun(0);
    require(alone.targets == 0 && alone.sources == 0 &&
              std::all_of(alone.centre_s.begin(), alone.centre_s.end(), [](double v) { return std::isnan(v); }),
            "cross-run RT: no centre without another run");
    require(cross.rejected == 0 && cross.min_correlation > 0.99, "cross-run RT: equal area ranks pass the pair gate");
    // A run of different content (reversed area ranks) gives no map.
    std::vector<RunResult> other = runs;
    for (auto& w : other[1].windows) w.peak.area = 5000.0 - w.peak.area;
    const CrossRunRT gated = CrossRunAligner(lib, {&other[0], &other[1], &other[2], &other[3]}).forRun(0);
    require(gated.sources == 2 && gated.rejected == 1 && gated.min_correlation < -0.99,
            "cross-run RT: an anti-correlated run is rejected, sources " + std::to_string(gated.sources));
    // A quantile outside [0, 1] would index past the residuals.
    for (const double quantile : {-0.1, 1.5, std::numeric_limits<double>::quiet_NaN()})
    {
      CrossRunOptions bad;
      bad.quantile = quantile;
      bool thrown = false;
      try
      {
        (void)CrossRunAligner(lib, {&runs[0], &runs[1]}, bad);
      }
      catch (const std::invalid_argument&)
      {
        thrown = true;
      }
      require(thrown, "cross-run RT: quantile " + std::to_string(quantile) + " is rejected");
    }
  }
  {
    // Held-out fit: two runs, the identity map at 10 s steps. Target 100 has its apex 4 s late in run 1, between its
    // neighbours. A map fitted with target 100 would reproduce 1004 s (isotonic, in sample). Its fold is held out, so
    // its centre in run 1 follows its neighbours (990 and 1010 s): 1000 s.
    AnalysisLibrary lib;
    const std::size_t pairs = 200;
    lib.precursors.resize(2 * pairs);
    std::vector<RunResult> runs(2);
    for (std::size_t k = 0; k < pairs; ++k)
    {
      lib.precursors[2 * k].decoy_partner = static_cast<std::uint32_t>(2 * k + 1);
      lib.precursors[2 * k + 1].decoy = true;
      lib.precursors[2 * k].rt_fold = lib.precursors[2 * k + 1].rt_fold = static_cast<std::uint8_t>(k % 5);
      for (std::size_t r = 0; r < 2; ++r)
      {
        RunWindow w;
        w.precursor = static_cast<std::uint32_t>(2 * k);
        w.peak.rt_apex = 10.0 * static_cast<double>(k) + (r == 1 && k == 100 ? 4.0 : 0.0);
        w.peak.fwhm_seconds = 6.0;
        w.peak.area = 1000.0 + static_cast<double>(k);
        w.score = 5.0f;
        w.q_value = 0.001;
        runs[r].windows.push_back(w);
      }
    }
    const CrossRunRT cross = CrossRunAligner(lib, {&runs[0], &runs[1]}).forRun(1);
    require(std::fabs(cross.centre_s[2 * 100] - 1000.0) < 1e-9 && std::fabs(cross.centre_s[2 * 50] - 500.0) < 1e-9,
            "cross-run RT: the map that predicts a target is fitted without its fold, centre " + std::to_string(cross.centre_s[2 * 100]));
  }
  {
    // selectTransfers: pair 0 has a centre and was not confident (transferred), pair 1 was confident (kept), pair 2 has
    // no centre, pair 3 has a centre but its decoy has no library RT, pair 4 has a centre but its target no library RT.
    AnalysisLibrary lib;
    lib.precursors.resize(10);
    CrossRunRT cross;
    cross.centre_s.assign(10, std::numeric_limits<double>::quiet_NaN());
    std::vector<RunWindow> windows;
    for (std::uint32_t k = 0; k < 5; ++k)
    {
      auto& t = lib.precursors[2 * k];
      auto& d = lib.precursors[2 * k + 1];
      t.decoy_partner = 2 * k + 1;
      d.decoy = true;
      t.has_library_rt = d.has_library_rt = true;
      t.library_rt = d.library_rt = 100.0 * k;
      if (k != 2) cross.centre_s[2 * k] = cross.centre_s[2 * k + 1] = 100.0 * k;
      RunWindow w;
      w.precursor = 2 * k;
      w.q_value = k == 1 ? 0.001 : 0.5;
      windows.push_back(w);
    }
    lib.precursors[7].has_library_rt = false;
    lib.precursors[8].library_rt = std::numeric_limits<double>::quiet_NaN();
    const TransferSelection s = selectTransfers(lib, windows, cross);
    require(s.pairs == 1 && s.transferred == std::vector<char>{1, 0, 0, 0, 0, 0, 0, 0, 0, 0} &&
              s.take == std::vector<char>{1, 1, 0, 0, 0, 0, 0, 0, 0, 0},
            "select transfers: only a pair with a centre, not confident before, and library RTs on both members");
  }
  {
    // applyTransferQ: 302 pairs. Pairs 0 and 301 are not transferred: they keep their q. Pairs 1-199:
    // target wins (pooled q <= 0.002); 200-209: decoy wins; 210-300: target wins at pooled q 0.05. Subset q of the first
    // 199 = (0 + 1) / 199 (made monotone), of the last 91 = (10 + 1) / 290.
    AnalysisLibrary lib;
    const std::size_t pairs = 302;
    lib.precursors.resize(2 * pairs);
    std::vector<char> transferred(2 * pairs, 0);
    for (std::size_t k = 1; k < 301; ++k) transferred[2 * k] = 1;
    std::vector<RunWindow> windows;
    for (std::size_t k = 0; k < pairs; ++k)
    {
      lib.precursors[2 * k].decoy_partner = static_cast<std::uint32_t>(2 * k + 1);
      lib.precursors[2 * k + 1].decoy = true;
      const bool decoy_wins = k >= 200 && k < 210;
      RunWindow t, d;
      t.precursor = static_cast<std::uint32_t>(2 * k), d.precursor = static_cast<std::uint32_t>(2 * k + 1);
      t.score = 5.0f, d.score = 1.0f;
      t.q_value = decoy_wins ? 1.0 : (k < 200 || k == 301 ? 0.00001 * static_cast<double>(k) : 0.05);
      d.q_value = decoy_wins ? 0.03 : 1.0;
      windows.push_back(t);
      windows.push_back(d);
    }
    const std::size_t passed = applyTransferQ(lib, windows, transferred);
    require(passed == 199, "transfer q: subset targets passing " + std::to_string(passed));
    require(windows[0].q_value == 0.0 && std::fabs(windows[2 * 301].q_value - 0.00301) < 1e-12, "transfer q: untransferred pairs keep their q");
    require(windows[2 * 1].q_value == 1.0 / 199.0 && windows[2 * 199].q_value == 1.0 / 199.0, "transfer q: subset q of early targets");
    require(windows[2 * 205].q_value == 1.0, "transfer q: a target whose decoy won gets q 1");
    require(std::fabs(windows[2 * 250].q_value - 0.05) < 1e-12, "transfer q: the larger of pooled and subset q");
  }
  {
    // applyTransferQ: 99 transferred targets win without a decoy window (best subset q 1 / 99). A 100th transferred
    // target with only a window the scorer did not keep (NOT_KEPT, q 1) is no pair winner, so it cannot lower the subset
    // q of the others to 1 / 100 and let them pass q 0.01.
    AnalysisLibrary lib;
    const std::size_t pairs = 100;
    lib.precursors.resize(2 * pairs);
    std::vector<char> transferred(2 * pairs, 0);
    std::vector<RunWindow> windows;
    for (std::size_t k = 0; k < pairs; ++k)
    {
      lib.precursors[2 * k].decoy_partner = static_cast<std::uint32_t>(2 * k + 1);
      lib.precursors[2 * k + 1].decoy = true;
      transferred[2 * k] = 1;
      RunWindow t;
      t.precursor = static_cast<std::uint32_t>(2 * k);
      if (k < 99) t.score = 5.0f, t.q_value = 0.001;
      windows.push_back(t);  // k == 99: NOT_KEPT, q 1
    }
    const std::size_t passed = applyTransferQ(lib, windows, transferred);
    require(passed == 0 && windows[0].q_value == 1.0 / 99.0, "transfer q: an unscored window is no pair winner");
  }
  {
    // mergeTransferred: precursor 0 takes the new pass, precursor 1 keeps its old window; old rows map by feature name.
    std::vector<RunWindow> now(2), old(2);
    now[0].precursor = old[0].precursor = 0;
    now[1].precursor = old[1].precursor = 1;
    now[0].score = 10.0f, now[1].score = 11.0f, old[0].score = 20.0f, old[1].score = 21.0f;
    std::vector<float> f_now{1, 2, 3, 4}, f_old{7, 8, 9, 10, 11, 12};
    std::vector<RunWindow> superseded;
    mergeTransferred(now, f_now, {"a", "b"}, old, f_old, {"c", "b", "x"}, {1, 0}, &superseded);
    require(superseded.size() == 1 && superseded[0].score == 20.0f, "merge: the earlier window of a taken precursor is kept as superseded");
    require(now.size() == 2 && now[0].score == 10.0f && now[1].score == 21.0f, "merge: new window of a taken precursor, old of the other");
    require(now[0].transferred && !now[1].transferred, "merge: the windows of the cross-run pass are marked transferred");
    require(f_now.size() == 4 && f_now[0] == 1 && f_now[1] == 2 && std::isnan(f_now[2]) && f_now[3] == 11,
            "merge: old feature rows mapped by name");
  }
}

void runPoolTests()
{
  // One run at a time: input order. A RunDataError skips its run and the loop goes on. Any other error stops it.
  RunPool::Options one;
  one.threads = 4;
  one.parallel_runs = 1;
  {
    std::vector<std::size_t> done;
    std::vector<int> threads;
    const auto failures = RunPool::run({1, 3, 2}, one, [&](std::size_t r, int t, bool alone)
    {
      require(alone, "RunPool: one run at a time runs alone");
      if (r == 1) throw RunDataError("too few anchors");
      done.push_back(r);
      threads.push_back(t);
    });
    require(done == std::vector<std::size_t>{0, 2}, "RunPool analyzes the runs after a failed run, in input order");
    require(threads == std::vector<int>{4, 4}, "RunPool gives one run at a time all threads");
    require(failures.size() == 1 && failures[0].run == 1 && failures[0].reason == "too few anchors",
            "RunPool returns the failed run and its reason");
  }
  for (const bool program_error : {false, true})
  {
    std::vector<std::size_t> done;
    bool stopped = false;
    try
    {
      RunPool::run({1, 1, 1}, one, [&](std::size_t r, int, bool)
      {
        if (r == 1)
        {
          if (program_error) throw std::out_of_range("bug");
          throw std::runtime_error("unreadable input");
        }
        done.push_back(r);
      });
    }
    catch (const std::exception&)
    {
      stopped = true;
    }
    require(stopped && done == std::vector<std::size_t>{0}, "RunPool stops on an error that is not a RunDataError");
  }
  {
    RunPool::Options no_openmp = one;
    no_openmp.parallel_runs = 3;
    no_openmp.openmp_synchronization = false;
    std::atomic<int> active{0};
    std::atomic<int> most{0};
    std::vector<std::size_t> order;
    RunPool::run({1, 3, 2}, no_openmp, [&](std::size_t r, int, bool alone)
    {
      require(alone, "RunPool disables concurrent runs without OpenMP synchronization");
      order.push_back(r);
      const int count = ++active;
      most = std::max(most.load(), count);
      std::this_thread::sleep_for(std::chrono::milliseconds(5));
      --active;
    });
    require(most == 1, "RunPool runs one run without OpenMP synchronization");
    require(order == std::vector<std::size_t>{0, 1, 2}, "RunPool keeps input order without OpenMP synchronization");
  }
  {
    // Two runs at the same time (2 threads each of 4). Outside a run the budget is the given number. While a run waits
    // or both run, a run keeps its share; once run 0 ended and none waits, run 1 may take all 4 threads.
    require(RunPool::threadBudget(3) == 3, "RunPool::threadBudget outside a pool keeps the threads");
    RunPool::Options two = one;
    two.parallel_runs = 2;
    two.openmp_synchronization = true;
    std::atomic<bool> first_done{false};
    std::atomic<bool> both_started{false};
    std::atomic<int> started{0};
    int shared_budget = 0, lone_budget = 0;
    RunPool::run({1, 1}, two, [&](std::size_t r, int t, bool)
    {
      if (++started == 2) both_started = true;
      while (!both_started) std::this_thread::sleep_for(std::chrono::milliseconds(1));
      if (r == 0)
      {
        shared_budget = RunPool::threadBudget(t);
        first_done = true;
        return;
      }
      while (!first_done) std::this_thread::sleep_for(std::chrono::milliseconds(1));
      // Run 0 counts as running until its worker leaves the analysis.
      for (int i = 0; i < 2000 && RunPool::threadBudget(t) == t; ++i) std::this_thread::sleep_for(std::chrono::milliseconds(1));
      lone_budget = RunPool::threadBudget(t);
    });
    require(shared_budget == 2, "RunPool::threadBudget keeps the share while runs share the threads");
    require(lone_budget == 4, "RunPool::threadBudget gives a lone last run every thread");
  }
  {
    constexpr std::size_t GB = 1024 * 1024;
    std::atomic<int> running{0}, most{0};
    std::atomic<std::size_t> memory{4 * GB};
    RunPool::Options automatic;
    automatic.threads = 64;
    automatic.cores = [] { return 64; };
    automatic.openmp_synchronization = true;
    // The first query sizes the pool (25 GB: more than one run). Every later query is a worker gate (5 GB: less than
    // one 10 GB peak). The answer does not depend on when a callback starts.
    std::atomic<int> queries{0};
    std::atomic<bool> low_seen{false};
    automatic.available_memory_kb = [&](std::size_t& kb, std::string& source)
    {
      const bool sizing = queries++ == 0;
      kb = sizing ? 25 * GB : 5 * GB;
      if (!sizing) low_seen = true;
      source = "test";
      return true;
    };
    // The measured (first) run holds its 10 GB peak until the sampler has read it, so the test does not depend on the
    // sampler interval. Later runs are not sampled.
    std::atomic<int> reads{0};
    automatic.process_memory_kb = [&] { ++reads; return memory.load(); };
    std::atomic<bool> first{true}, held{false};
    RunPool::run({10, 30, 20}, automatic, [&](std::size_t, int, bool)
    {
      const int now = ++running;
      most = std::max(most.load(), now);
      memory = 14 * GB;
      if (first.exchange(false))
      {
        const int seen = reads.load();
        const auto until = std::chrono::steady_clock::now() + std::chrono::seconds(10);
        while (reads.load() < seen + 2 && std::chrono::steady_clock::now() < until) std::this_thread::sleep_for(std::chrono::milliseconds(5));
      }
      else if (!held.exchange(true))
      {
        // The first run after the measured run stays active until the other worker has asked the gate for memory, so
        // the gate must decide while a run is active. A gate that does not ask ends the wait after 10 s and fails.
        const auto until = std::chrono::steady_clock::now() + std::chrono::seconds(10);
        while (!low_seen.load() && std::chrono::steady_clock::now() < until) std::this_thread::sleep_for(std::chrono::milliseconds(5));
      }
      std::this_thread::sleep_for(std::chrono::milliseconds(20));
      memory = 4 * GB;
      --running;
    });
    require(low_seen, "RunPool asks the gate for memory before a second run starts");
    require(most == 1, "RunPool waits when memory cannot hold another peak");
  }
  {
    RunPool::Options automatic;
    automatic.threads = 64;
    automatic.cores = [] { return 64; };
    automatic.openmp_synchronization = true;
    automatic.process_memory_kb = [] { return std::size_t{4} * 1024 * 1024; };
    automatic.available_memory_kb = [](std::size_t& kb, std::string& source)
    {
      kb = 100 * 1024 * 1024;
      source = "test";
      return true;
    };
    std::atomic<int> most{0}, running{0};
    RunPool::run({1, 2, 3}, automatic, [&](std::size_t, int, bool)
    {
      most = std::max(most.load(), ++running);
      std::this_thread::sleep_for(std::chrono::milliseconds(5));
      --running;
    });
    require(most == 1, "RunPool uses one run when sizing samples no peak");
  }
  {
    // A measurement of an earlier call: with room for several peaks no run is measured alone (every run starts with
    // others), and without room a run is measured alone as before.
    constexpr std::size_t GB = 1024 * 1024;
    for (const bool room : {true, false})
    {
      RunPool::Options automatic;
      automatic.threads = 16;
      automatic.cores = [] { return 16; };
      automatic.openmp_synchronization = true;
      automatic.process_memory_kb = [] { return std::size_t{4} * GB; };
      automatic.available_memory_kb = [room](std::size_t& kb, std::string& source)
      {
        kb = (room ? 100 : 15) * GB;
        source = "test";
        return true;
      };
      RunPool::Options::Measurement measurement{10.0 * GB, 0.0, 8};
      automatic.measurement = &measurement;
      std::atomic<int> alone_runs{0};
      std::vector<int> threads_of_run(3, 0);
      RunPool::run({1, 2, 3}, automatic, [&](std::size_t r, int threads, bool alone)
      {
        alone_runs += alone;
        threads_of_run[r] = threads;
      });
      if (room)
      {
        require(alone_runs == 0, "RunPool measures no run alone with an earlier measurement and room for two peaks");
        require(threads_of_run == std::vector<int>{8, 8, 8}, "RunPool gives the measured thread share with an earlier measurement");
      }
      else
      {
        require(alone_runs >= 1, "RunPool measures a run alone when the earlier measurement leaves room for one peak only");
      }
    }
  }
  {
    // No sampled peak, but the measured run keeps memory, and the memory cannot hold the kept part of the other runs.
    // Only the calling thread (the measured run and its reads before and after) sees the kept memory, so the sampler
    // thread never sees a peak.
    constexpr std::size_t GB = 1024 * 1024;
    const auto caller = std::this_thread::get_id();
    std::atomic<bool> measured{false};
    RunPool::Options automatic;
    automatic.threads = 64;
    automatic.cores = [] { return 64; };
    automatic.openmp_synchronization = true;
    automatic.process_memory_kb = [&]
    {
      return std::this_thread::get_id() == caller && measured.load() ? 5 * GB : 4 * GB;
    };
    automatic.available_memory_kb = [](std::size_t& kb, std::string& source)
    {
      kb = 1 * GB;
      source = "test";
      return true;
    };
    std::atomic<int> most{0}, running{0};
    std::vector<int> threads_of_run(3, 0);
    RunPool::run({1, 2, 3}, automatic, [&](std::size_t r, int threads, bool)
    {
      most = std::max(most.load(), ++running);
      threads_of_run[r] = threads;
      std::this_thread::sleep_for(std::chrono::milliseconds(5));
      --running;
      measured = true;
    });
    require(most == 1, "RunPool uses one run when sizing samples no peak and memory is tight");
    require(threads_of_run[0] == 64 && threads_of_run[1] == 64,
            "RunPool gives all threads to the runs after the measured run when they run one at a time");
  }
  {
    RunPool::Options automatic;
    automatic.threads = 64;
    automatic.cores = [] { return 64; };
    automatic.process_memory_kb = [] { return std::size_t{4} * 1024 * 1024; };
    automatic.available_memory_kb = [](std::size_t& kb, std::string& source) { kb = 100 * 1024 * 1024; source = "test"; return true; };
    std::vector<std::size_t> order;
    std::mutex order_mutex;
    const auto failures = RunPool::run({5, 9, 7, 1}, automatic, [&](std::size_t r, int, bool)
    {
      std::lock_guard<std::mutex> lock(order_mutex);
      order.push_back(r);
      if (r == 1) throw RunDataError("too few anchors");
    });
    require(failures.size() == 1 && failures[0].run == 1 && order[0] == 1 && order[1] == 2,
            "RunPool measures the next largest run after a failed measured run");
  }
  {
    RunPool::Options automatic;
    automatic.threads = 8;
    automatic.cores = [] { return 8; };
    automatic.openmp_synchronization = true;
    std::vector<std::size_t> order;
    RunPool::run({1, 3, 2}, automatic, [&](std::size_t r, int, bool) { order.push_back(r); });
    require(order == std::vector<std::size_t>{0, 1, 2}, "RunPool automatic one-run mode keeps input order");
  }

  // Three runs at a time: every run once, each with a third of the threads, never more than three at the same time.
  {
    RunPool::Options three;
    three.threads = 12;
    three.parallel_runs = 3;
    three.openmp_synchronization = true;
    std::mutex mutex;
    std::vector<int> count(7, 0);
    std::atomic<int> now{0}, most{0};
    bool shares = true, never_alone = true;
    const auto failures = RunPool::run({5, 1, 7, 3, 2, 6, 4}, three, [&](std::size_t r, int t, bool alone)
    {
      const int running = ++now;
      int seen = most.load();
      while (running > seen && !most.compare_exchange_weak(seen, running)) {}
      std::this_thread::sleep_for(std::chrono::milliseconds(30));
      --now;
      std::lock_guard<std::mutex> lock(mutex);
      ++count[r];
      shares = shares && t == 4;
      never_alone = never_alone && !alone;
    });
    require(failures.empty() && count == std::vector<int>(7, 1), "RunPool analyzes every run once");
    require(most.load() > 1 && most.load() <= 3, "RunPool runs at most -parallel_runs runs at the same time");
    require(shares && never_alone, "RunPool gives each of three runs a third of the threads");
  }
  {
    // An error that is not a RunDataError propagates, also from a worker.
    RunPool::Options three;
    three.threads = 3;
    three.parallel_runs = 3;
    bool stopped = false;
    try
    {
      RunPool::run({1, 1, 1, 1, 1, 1}, three, [&](std::size_t r, int, bool) { if (r == 2) throw std::runtime_error("bad"); });
    }
    catch (const std::runtime_error&)
    {
      stopped = true;
    }
    require(stopped, "RunPool propagates an error of a worker");
  }

  // Automatic: 64 cores / THREADS_PER_RUN threads per run = 8 runs by the cores. The largest run runs first and alone. It peaks
  // 10 GB above the memory before it and keeps 1 GB. With 25 GB available, the 5 other runs keep 5 GB, and 20 GB hold
  // 2 transient peaks: 2 runs at the same time.
  {
    constexpr std::size_t GB = 1024 * 1024; // in KB
    std::atomic<std::size_t> memory{4 * GB};
    RunPool::Options automatic;
    automatic.threads = 64;
    automatic.cores = [] { return 64; };
    automatic.openmp_synchronization = true;
    automatic.process_memory_kb = [&] { return memory.load(); };
    automatic.available_memory_kb = [](std::size_t& kb, std::string& source)
    {
      kb = 25 * GB;
      source = "test";
      return true;
    };
    std::vector<std::size_t> order;
    std::vector<int> threads;
    std::vector<bool> alone_flags;
    std::mutex mutex;
    std::vector<std::string> log;
    RunPool::run({10, 30, 20, 10, 10, 10}, automatic, [&](std::size_t r, int t, bool alone)
    {
      {
        std::lock_guard<std::mutex> lock(mutex);
        order.push_back(r);
        threads.push_back(t);
        alone_flags.push_back(alone);
      }
      bool first = false;
      {
        std::lock_guard<std::mutex> lock(mutex);
        first = order.size() == 1;
      }
      if (first)
      {
        memory = 14 * GB;
        std::this_thread::sleep_for(std::chrono::milliseconds(300));
        memory = 5 * GB;
      }
    }, [&](const std::string& line) { log.push_back(line); });
    require(!order.empty() && order[0] == 1 && alone_flags[0] && threads[0] == RunPool::THREADS_PER_RUN,
            "RunPool measures the largest run first, alone, with the share of the cores");
    const bool two = std::any_of(log.begin(), log.end(), [](const std::string& l) { return l.rfind("Parallel runs: 2 (", 0) == 0; });
    require(two, "RunPool sets 2 runs from the cores (8) and the measured memory (2)");
    require(order.size() == 6 && std::all_of(threads.begin() + 1, threads.end(), [](int t) { return t == RunPool::THREADS_PER_RUN; }),
            "RunPool gives each run the measured thread share");
  }
  require(RunPool::inputSize("/nonexistent/opendia/run.d") == 0, "RunPool::inputSize of a missing input is 0");
}
} // namespace

// adaptiveMaxPeaks: a fast-falling rank tail keeps k; a slow tail grows to the expected-loss bound or the cap.
void adaptivePeakTests()
{
  using OpenMS::OpenDIA::adaptiveMaxPeaks;
  // Steep tail (rho 0.5): the true winners past rank 9 are far below 1 % of the IDs.
  std::vector<std::size_t> steep(10);
  for (std::size_t r = 0; r < 10; ++r) steep[r] = static_cast<std::size_t>(100000.0 * std::pow(0.5, r));
  require(adaptiveMaxPeaks(steep, 10, 0.01, 50) == 10, "steep rank tail keeps k");
  // Slow tail (rho 0.9 over a 1 % false floor): more peaks, within the cap.
  std::vector<std::size_t> slow(10);
  double n = 0.0;
  for (std::size_t r = 0; r < 10; ++r) n += (r == 0 ? 50000.0 : 2000.0 * std::pow(0.9, r));
  for (std::size_t r = 0; r < 10; ++r) slow[r] = static_cast<std::size_t>((r == 0 ? 50000.0 : 2000.0 * std::pow(0.9, r)) + 0.01 * n / 10.0);
  const std::size_t grown = adaptiveMaxPeaks(slow, 10, 0.01, 100);
  require(grown > 10 && grown < 100, "slow rank tail grows k below the cap");
  // The expected true winners past the result are at most 1 % of the IDs; one rank fewer, above it.
  const auto past = [](std::size_t k) { return 2000.0 * std::pow(0.9, static_cast<double>(k)) / (1.0 - 0.9); };
  require(past(grown) <= 0.01 * n * 1.05 && past(grown - 1) > 0.01 * n * 0.95, "grown k is the smallest within the expected-loss bound");
  require(adaptiveMaxPeaks(slow, 10, 0.01, 12) == 12, "cap bounds the growth");
  // A rising tail (no decay) gives the cap; no winners or under two positive ranks give k.
  std::vector<std::size_t> rising = {1000, 10, 10, 10, 10, 20, 30, 40, 50, 60};
  require(adaptiveMaxPeaks(rising, 10, 0.01, 25) == 25, "rising tail gives the cap");
  require(adaptiveMaxPeaks(std::vector<std::size_t>(10, 0), 10, 0.01, 25) == 10, "no winners keeps k");
  std::vector<std::size_t> sparse = {1000, 5, 0, 0, 0, 0, 0, 0, 0, 3};
  require(adaptiveMaxPeaks(sparse, 10, 0.01, 25) == 10, "one positive tail rank keeps k");
}

void runLogTests()
{
  const auto count = [](const std::string& text, const std::string& part)
  {
    std::size_t n = 0;
    for (std::size_t at = text.find(part); at != std::string::npos; at = text.find(part, at + 1)) ++n;
    return n;
  };
  std::ostringstream out, err;
  OpenMS::getGlobalLogInfo().insert(out);
  OpenMS::getGlobalLogWarn().insert(err);
  {
    RunLogCapture capture(out, err);
    std::vector<RunLogLine> block;
    {
      RunLogCaptureScope scope(block);
      OPENMS_LOG_INFO << "runlog test info" << std::endl;
      OPENMS_LOG_WARN << "runlog test warning" << std::endl;
      {
        // A progress line of a captured run: printed now, once, and not in the block.
        const SuspendRunLogCapture live;
        OPENMS_LOG_INFO << "runlog test started" << std::endl;
      }
      require(count(out.str(), "runlog test started") == 1, "a live line reaches the console before the run ends, once");
      require(count(out.str(), "runlog test info") == 0 && count(err.str(), "runlog test warning") == 0,
              "captured lines wait for the block");
      // A thread without a capture scope writes to the console at once.
      std::thread([] { OPENMS_LOG_WARN << "runlog test other thread" << std::endl; }).join();
      require(count(err.str(), "runlog test other thread") == 1, "lines of other threads are not captured");
    }
    require(block.size() == 2, "the block holds the captured lines only");
    if (block.size() == 2)
    {
      require(block[0].level == RunLogLine::Level::INFO && block[0].text.find("runlog test info") != std::string::npos,
              "captured info line with its level");
      require(block[1].level == RunLogLine::Level::WARN && block[1].text.find("runlog test warning") != std::string::npos,
              "captured warning keeps its level");
    }
  }
  OPENMS_LOG_INFO << "runlog test after capture" << std::endl;
  require(count(out.str(), "runlog test after capture") == 1, "the console sink is back after the capture");
  OpenMS::getGlobalLogInfo().remove(out);
  OpenMS::getGlobalLogWarn().remove(err);

  // Blocks print in start order: a later-started run that ends first waits for the earlier one.
  OrderedRunBlocks ordered;
  const std::size_t first = ordered.start(), second = ordered.start();
  std::vector<std::string> printed;
  const auto print = [&](const std::vector<RunLogLine>& lines) { for (const auto& line : lines) printed.push_back(line.text); };
  ordered.finish(second, {{RunLogLine::Level::INFO, "second"}}, print);
  require(printed.empty(), "a block waits for the blocks of runs that started earlier");
  ordered.finish(first, {{RunLogLine::Level::INFO, "first"}}, print);
  require(printed == std::vector<std::string>{"first", "second"}, "blocks print in start order");
}

void windowPruneTests()
{
  std::vector<WindowPrune::Candidate> c;
  std::vector<double> claim;
  for (std::uint32_t p = 0; p < 20; ++p)
  {
    claim.push_back(1.0);
    claim.push_back(100.0);
    for (int j = 0; j < 12; ++j)
    {
      WindowPrune::Candidate x;
      x.precursor = p;
      x.peak.rt_apex = j == 0 ? 100.5 : 100.0 + 20.0 * j;
      x.peak.rt_start = x.peak.rt_apex - 2.0;
      x.peak.rt_end = x.peak.rt_apex + 2.0;
      x.peak.coelution = (j == 0 ? 0.9 : 0.3) + 0.001 * (p % 7) + 0.01 * j;
      x.peak.transition_support = 3 + (p + j) % 3;
      c.push_back(x);
    }
  }
  const auto fit = WindowPrune::fit(c, claim, 5.0);
  require(fit.valid && fit.weights[0] > 0.0, "fit learns that coelution marks the right peak");
  const auto kept = WindowPrune::keep(c, 10, fit, 5.0);
  require(kept.size() == 200 && std::is_sorted(kept.begin(), kept.end()), "keep returns the top K windows in input order");
  for (std::size_t p = 0; p < 20; ++p)
    require(std::count_if(kept.begin(), kept.end(), [&](std::size_t i) { return c[i].precursor == p; }) == 10,
            "each precursor keeps exactly the top K windows");
  std::vector<WindowPrune::Candidate> decoys = c;
  for (auto& x : decoys) x.decoy = true;
  require(WindowPrune::keep(decoys, 10, fit, 5.0) == kept, "decoy windows with the same features keep the same windows");
  const auto decoy_fit = WindowPrune::fit(decoys, claim, 5.0);
  require(!decoy_fit.valid && decoy_fit.positives == 0 && decoy_fit.negatives == 0, "decoys are not training labels");
  std::vector<WindowPrune::Candidate> small(c.begin(), c.begin() + 4);
  for (auto& x : small) x.precursor = 100;
  require(WindowPrune::keep(small, 10, fit, 5.0).size() == 4, "a precursor with at most K windows keeps all windows");
  std::vector<WindowPrune::Candidate> few(c.begin(), c.begin() + 3);
  const auto fixed_fit = WindowPrune::fit(few, claim, 5.0);
  require(!fixed_fit.valid && WindowPrune::keep(few, 2, fixed_fit, 5.0).size() == 3,
          "too few training rows give no fit, and all windows are kept");
}

int main(int argc, char** argv)
{
  if (argc < 2) return 2;
  searchLibraryTests();
  crossRunTests();
  runPoolTests();
  runLogTests();
  adaptivePeakTests();
  windowPruneTests();
  const fs::path dir = fs::path(argv[1]) / "OpenDIAWorkflow_test";
  fs::remove_all(dir);
  fs::create_directories(dir);
  for (unsigned seed : {7U, 29U, 101U})
  {
    const auto search = synthetic(false, seed), scoring = synthetic(true, seed + 1);
    const auto search_path = (dir / "search.parquet").string(), scoring_path = (dir / "scoring.parquet").string();
    writeParquetLibrary(search, search_path);
    writeParquetLibrary(scoring, scoring_path);
    auto compact = AnalysisLibrary::read(search_path, scoring_path);
    compareLegacy(compact, search, scoring);
    checkIdentity(compact);
    auto search_only = AnalysisLibrary::read(search_path);
    compareLegacy(search_only, search, search);
    checkIdentity(search_only);
    // Move construction and assignment must keep every string_view attached to its owning index node.
    const char* id_address = compact.precursors.front().id.data();
    AnalysisLibrary moved(std::move(compact));
    require(moved.precursors.front().id.data() == id_address, "move construction retains ID allocation");
    search_only = std::move(moved);
    compact = AnalysisLibrary();
    moved = AnalysisLibrary();
    require(search_only.precursors.front().id.data() == id_address, "move assignment retains ID allocation");
    compareLegacy(search_only, search, scoring);
    checkIdentity(search_only);
    for (const auto& p : search_only.precursors)
    {
      require(p.id.data() == search_only.index.find(p.id)->first.data(), "ID views own index after source destruction/reset");
    }
  }
  {
    // A Parquet library can hold any fragment type. A recognized type is normalised, and another type has no annotation.
    auto types = synthetic(false, 7);
    for (auto& t : types.transitions)
    {
      if (t.transition_name == "1") t.fragment_type = "foo";
      if (t.transition_name == "1001") t.fragment_type = "b-H20";
    }
    const auto path = (dir / "types.parquet").string();
    writeParquetLibrary(types, path);
    const auto lib = AnalysisLibrary::read(path);
    const auto annotation = [&](std::int64_t transition)
    {
      const auto f = std::find_if(lib.fragments.begin(), lib.fragments.end(), [&](const auto& x) { return x.transition == transition; });
      require(f != lib.fragments.end(), "fragment of the library");
      return lib.annotation(static_cast<std::size_t>(f - lib.fragments.begin()));
    };
    // Transitions 1, 1001 and 2001: fragments 0 (y1^2), 1 (b2^1) and 2 (y3^1) of precursor 101.
    require(annotation(1).empty() && annotation(1001) == "b-H2O2^1" && annotation(2001) == "y3^1",
            "fragment annotations of a Parquet library with an unrecognized type");
  }
  if (argc > 2)
  {
    // IPF library (OpenSwathAssayGenerator -enable_ipf): 19 target precursors, 114 detecting and 2326 identifying
    // transitions. Only detecting transitions are read, and no target has a decoy partner.
    const auto ipf = fs::path(argv[2]).parent_path() / "OpenSwathAssayGenerator_output_4.pqp";
    if (fs::exists(ipf))
    {
      const auto ipf_copy = (dir / "ipf.pqp").string();
      fs::copy_file(ipf, ipf_copy);
      const auto ipf_library = readLibrary(ipf_copy);
      require(ipf_library.transitions.size() == 114 && ipf_library.compounds.size() == 19, "IPF PQP reads only detecting transitions");
      require(std::none_of(ipf_library.transitions.begin(), ipf_library.transitions.end(), [](const auto& t) { return t.decoy; }),
              "IPF PQP decoy flag comes from the precursor");
      std::size_t warnings = 0;
      const auto ipf_analysis = AnalysisLibrary::read(ipf_copy, "", [&](const std::string& m)
      {
        warnings += m.find("have no decoy") != std::string::npos;
      });
      require(ipf_analysis.unpaired_targets == 19 && warnings == 1, "targets without decoys are counted and reported");
      require(std::all_of(ipf_analysis.precursors.begin(), ipf_analysis.precursors.end(), [](const auto& p) { return p.unpaired; }),
              "targets without decoys are flagged unpaired");
    }
    const auto pqp = (dir / "fixture.pqp").string();
    fs::copy_file(argv[2], pqp);
    const auto legacy = readLibrary(pqp);
    const auto parquet = (dir / "fixture.parquet").string();
    writeParquetLibrary(legacy, parquet);
    compareLegacy(AnalysisLibrary::read(pqp), legacy, legacy);
    compareLegacy(AnalysisLibrary::read(parquet), legacy, legacy);
    compareLegacy(AnalysisLibrary::read(pqp, parquet), legacy, legacy);
    // Obtain genuine cache metadata, then make the last transition fail after earlier fragments were accepted.
    // AnalysisLibrary must reset both search and scoring visitor state before retrying from the original PQP.
    readAnyLibrary(pqp, {}, 0);
    const auto cache = parquetCachePath(pqp);
    const auto metadata = readParquetLibraryMetadata(cache);
    // A Codon experiment can link immutable baseline PQPs into its own directory. Automatic conversion must write
    // beside the link, not beside the resolved baseline source. Symlink creation needs extra privileges on Windows.
    const auto linked = (dir / "linked.pqp").string();
    std::error_code symlink_error;
    fs::create_symlink(pqp, linked, symlink_error);
    if (!symlink_error)
    {
      const auto original_cache_time = fs::last_write_time(cache);
      const auto linked_library = readAnyLibrary(linked, {}, 0);
      require(fs::exists(parquetCachePath(linked)), "automatic cache must be adjacent to the PQP symlink");
      require(fs::last_write_time(cache) == original_cache_time, "symlink conversion must not rewrite the baseline cache");
      require(fs::equivalent(pqp, linked) && linked_library.transitions.size() == legacy.transitions.size(), "linked PQP parity");
      compareLegacy(AnalysisLibrary::read(linked), legacy, legacy);
    }
    std::vector<std::pair<std::string, std::string>> entries(metadata.begin(), metadata.end());
    auto damaged = legacy;
    require(damaged.transitions.size() > 1, "PQP fixture needs multiple transitions for partial fallback");
    damaged.transitions.back().transition_name = "not-an-integer";
    for (const bool scoring_failure : {false, true})
    {
      writeParquetLibrary(damaged, cache, entries);
      std::vector<std::string> messages;
      const auto log = [&](const std::string& line) { messages.push_back(line); };
      auto compact = scoring_failure ? AnalysisLibrary::read(parquet, pqp, log) : AnalysisLibrary::read(pqp, "", log);
      compareLegacy(compact, legacy, legacy);
      require(std::any_of(messages.begin(), messages.end(), [](const auto& line) { return line.find("cannot read") != std::string::npos; }),
              "partial visitor failure did not take PQP fallback");
    }
  }
  fs::remove_all(dir);
  std::cout << "OpenDIAWorkflow_test passed\n";
  return 0;
}
