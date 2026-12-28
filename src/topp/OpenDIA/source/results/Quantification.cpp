// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <results/EntityInference.h>
#include <results/Quantification.h>
#include <set>
#include <stdexcept>

namespace OpenMS::OpenDIA
{
namespace
{
  constexpr auto missing = UINT32_MAX;
  const double na = std::numeric_limits<double>::quiet_NaN();
  const double absent = -std::numeric_limits<double>::infinity();

  std::set<std::string> proteins(const std::string& text)
  {
    std::set<std::string> result;
    std::size_t begin = 0;
    while (begin < text.size())
    {
      const auto end = text.find(';', begin);
      auto name = text.substr(begin, end == std::string::npos ? end : end - begin);
      if (! name.empty() && name != "NA" && name != "N/A") result.insert(std::move(name));
      if (end == std::string::npos) break;
      begin = end + 1;
    }
    return result;
  }

  std::set<std::string> baseProteins(const std::string& text, bool strip_decoy)
  {
    std::set<std::string> result;
    for (auto name : proteins(text))
    {
      if (strip_decoy && name.rfind("DECOY_", 0) == 0) name.erase(0, 6);
      result.insert(std::move(name));
    }
    return result;
  }

  std::string joined(const std::set<std::string>& names)
  {
    std::string result;
    for (const auto& name : names)
    {
      if (! result.empty()) result += ';';
      result += name;
    }
    return result;
  }

  std::string mirror(const std::string& name, bool decoy)
  {
    return decoy ? "DECOY_" + name : name;
  }

  void evidence(QuantifiedEntity& entity, std::size_t run, double score)
  {
    if (entity.runs.empty() || entity.runs.back().run != run) entity.runs.push_back({run, score, na, 0, false});
    else
      entity.runs.back().score = std::max(entity.runs.back().score, score);
  }

  /// Row of an entity for run r. evidence() appends rows in increasing run order, so binary search applies.
  EntityRun* findRow(QuantifiedEntity& entity, std::size_t run)
  {
    auto it = std::lower_bound(entity.runs.begin(), entity.runs.end(), run, [](const EntityRun& x, std::size_t r) { return x.run < r; });
    return it == entity.runs.end() || it->run != run ? nullptr : &*it;
  }
} // namespace

Quantification quantify(const AnalysisLibrary& library, const std::vector<RunResult>& runs, const ReportingOptions& options)
{
  for (auto cut : {options.peakgroup_fdr, options.peptide_fdr, options.protein_fdr})
    if (! std::isfinite(cut) || cut < 0 || cut > 1) throw std::invalid_argument("Reporting FDR must be finite and in [0,1]");
  if (options.inference_context != "run-specific" && options.inference_context != "experiment-wide" && options.inference_context != "global")
    throw std::invalid_argument("Inference context must be run-specific, experiment-wide or global");
  Quantification out;
  const auto n = library.precursors.size();
  out.precursor_peptide.assign(n, missing);
  out.precursor_protein_group.assign(n, missing);
  std::map<std::pair<bool, std::string>, std::uint32_t> families;
  std::vector<std::set<std::string>> family_proteins;
  std::vector<std::set<std::string>> family_target_proteins;
  // decoy_partner points from a target to its decoy. Invert it, so a decoy finds the protein mapping of its target.
  std::vector<std::uint32_t> target_of(n, missing);
  for (std::uint32_t p = 0; p < n; ++p)
  {
    const auto partner = library.precursors[p].decoy_partner;
    if (! library.precursors[p].decoy && partner < n && library.precursors[partner].decoy) target_of[partner] = p;
  }
  for (std::uint32_t p = 0; p < n; ++p)
  {
    const auto& precursor = library.precursors[p];
    if (precursor.pair >= library.pairs) throw std::invalid_argument("Precursor pair outside library");
    std::string sequence;
    try
    {
      sequence = AASequence::fromString(precursor.sequence).toString();
    }
    catch (const Exception::BaseException&)
    {
      // Non-peptide library entries retain precursor-level reporting, but cannot define peptide families.
      continue;
    }
    if (sequence.empty()) continue;
    auto [it, added] = families.emplace(std::make_pair(precursor.decoy, sequence), static_cast<std::uint32_t>(out.peptides.size()));
    if (added)
    {
      out.peptides.push_back({sequence, {}, precursor.decoy, na, {}});
      family_proteins.emplace_back();
      family_target_proteins.emplace_back();
    }
    out.precursor_peptide[p] = it->second;
    if (precursor.proteins >= library.protein_sets.size()) throw std::invalid_argument("Protein set outside library");
    const auto names = proteins(library.protein_sets[precursor.proteins]);
    family_proteins[it->second].insert(names.begin(), names.end());
    if (precursor.decoy && target_of[p] != missing)
    {
      const auto target_names = proteins(library.protein_sets[library.precursors[target_of[p]].proteins]);
      family_target_proteins[it->second].insert(target_names.begin(), target_names.end());
    }
  }
  // Build indistinguishable groups from all target library mappings.
  std::map<std::string, std::set<std::string>> protein_peptides;
  for (std::uint32_t p = 0; p < n; ++p)
  {
    const auto& precursor = library.precursors[p];
    if (precursor.decoy || out.precursor_peptide[p] == missing) continue;
    const auto names = baseProteins(library.protein_sets[precursor.proteins], false);
    for (const auto& name : names) protein_peptides[name].insert(out.peptides[out.precursor_peptide[p]].id);
  }
  std::map<std::set<std::string>, std::set<std::string>> members_by_peptides;
  std::map<std::string, std::string> group_of_protein;
  std::map<std::string, std::size_t> group_size;
  for (const auto& [protein, peptide_set] : protein_peptides)
    members_by_peptides[peptide_set].insert(protein);
  std::map<std::string, std::set<std::string>> members_by_group;
  for (const auto& [peptide_set, members] : members_by_peptides)
  {
    const auto group = joined(members);
    members_by_group[group] = members;
    group_size[group] = peptide_set.size();
    for (const auto& protein : members) group_of_protein[protein] = group;
  }
  // Candidate groups are collected first. Razor assignment happens after peptide inference below.
  std::map<std::pair<bool, std::string>, std::uint32_t> protein_ids;
  std::vector<std::uint32_t> family_group(family_proteins.size(), missing);
  std::vector<std::set<std::string>> family_candidates(family_proteins.size());
  for (std::size_t f = 0; f < family_proteins.size(); ++f)
  {
    out.peptides[f].proteins.assign(family_proteins[f].begin(), family_proteins[f].end());
    const auto& source_names = out.peptides[f].decoy && !family_target_proteins[f].empty() ? family_target_proteins[f] : family_proteins[f];
    for (const auto& name : source_names)
    {
      const auto base = out.peptides[f].decoy && name.rfind("DECOY_", 0) == 0 ? name.substr(6) : name;
      const auto it = group_of_protein.find(base);
      if (it != group_of_protein.end()) family_candidates[f].insert(it->second);
      else if (out.peptides[f].decoy) family_candidates[f].insert(base);
    }
  }
  // Public IDs must remain unique even for a literal accession/sequence in both classes.
  // Reserve all actual names first so generated IDs cannot steal a real accession.
  auto unique_ids = [](auto& entities) {
    std::set<std::string> reserved, used;
    for (const auto& entity : entities)
      reserved.insert(entity.id);
    for (auto& entity : entities)
    {
      if (! entity.decoy) used.insert(entity.id);
    }
    for (auto& entity : entities)
    {
      if (! entity.decoy) continue;
      if (used.count(entity.id))
      {
        std::string id = "DECOY_" + entity.id;
        while (reserved.count(id) || used.count(id))
          id = "DECOY_" + id;
        entity.id = std::move(id);
      }
      used.insert(entity.id);
    }
  };
  unique_ids(out.peptides);
  std::vector<double> best(n, absent);
  std::vector<std::map<std::uint32_t, const RunWindow*>> winners(runs.size());
  // Area windows: per run and precursor the best window of RunResult::windows, the window the precursor report writes.
  std::vector<std::map<std::uint32_t, const RunWindow*>> area_windows(runs.size());
  std::vector<char> accepted;
  {
    const auto keep = [](std::map<std::uint32_t, const RunWindow*>& into, const RunWindow& w)
    {
      auto [it, added] = into.emplace(w.precursor, &w);
      // A repeated candidate never contributes area twice. Equal scores retain the first input row.
      if (! added && w.score > it->second->score) it->second = &w;
    };
    const auto valid = [&](const RunWindow& w)
    {
      if (w.precursor >= n || ! std::isfinite(w.score) || ! std::isfinite(w.q_value) || w.q_value < 0 || w.q_value > 1 || ! std::isfinite(w.peak.area)
          || w.peak.area < 0)
        throw std::invalid_argument("Invalid quantification window index, score, q-value or area");
      return w.score > CrossFitScorer::NOT_KEPT;
    };
    const auto add = [&](std::size_t r, const RunWindow& w)
    {
      if (! valid(w)) return;
      best[w.precursor] = std::max(best[w.precursor], static_cast<double>(w.score));
      keep(winners[r], w);
    };
    // A transferred pair (cross-run RT pass) passed its own subset q, not the population's. For the statistics below,
    // both members keep their earlier-pass windows (RunResult::superseded), so the target-decoy population is the one
    // of that pass. Only an accepted transferred target replaces its earlier windows by its cross-run windows. Acceptance
    // uses the fixed TRANSFER_Q, not the reporting cut: the estimates must not change with -report:q. The areas below use
    // the reported windows instead (area_windows), so they match the precursor report at any cut.
    const auto accepts = [&](const RunWindow& w)
    { return w.precursor < n && ! library.precursors[w.precursor].decoy && w.q_value <= TRANSFER_Q; };
    for (std::size_t r = 0; r < runs.size(); ++r)
    {
      accepted.assign(n, 0);
      for (const auto& w : runs[r].windows)
      {
        if (valid(w)) keep(area_windows[r], w);
        if (w.transferred && accepts(w)) accepted[w.precursor] = 1;
      }
      for (const auto& w : runs[r].windows)
        if (! w.transferred || (w.precursor < n && accepted[w.precursor])) add(r, w);
      for (const auto& w : runs[r].superseded)
        if (w.precursor >= n || ! accepted[w.precursor]) add(r, w);
    }
  }

  // Preserve the existing CLI global_precursor_q algorithm and its ordering exactly.
  out.global_precursor_q.assign(n, 1.0);
  {
    std::vector<std::int64_t> pair_winner(library.pairs, -1);
    for (std::uint32_t p = 0; p < library.precursors.size(); ++p)
    {
      // Unpaired targets have no decoy partner, so they would win their pair unopposed. They do not compete
      // (as in the scorer) and keep global q = 1.
      if (! std::isfinite(best[p]) || library.precursors[p].unpaired) continue;
      auto& w = pair_winner[library.precursors[p].pair];
      if (w < 0 || best[p] > best[w] || (best[p] == best[w] && library.precursors[p].decoy)) w = p;
    }
    std::vector<std::uint32_t> ranked;
    for (auto w : pair_winner)
      if (w >= 0) ranked.push_back(static_cast<std::uint32_t>(w));
    std::sort(ranked.begin(), ranked.end(), [&](std::uint32_t a, std::uint32_t b) {
      if (best[a] != best[b]) return best[a] > best[b];
      if (library.precursors[a].decoy != library.precursors[b].decoy) return library.precursors[a].decoy;
      return a < b;
    });
    std::vector<double> q(ranked.size());
    double t = 0.0, d = 0.0;
    for (std::size_t i = 0; i < ranked.size(); ++i)
    {
      (library.precursors[ranked[i]].decoy ? d : t) += 1.0;
      q[i] = std::min(1.0, (d + 1.0) / std::max(t, 1.0));
    }
    for (std::size_t i = q.size(); i-- > 1;)
      q[i - 1] = std::min(q[i - 1], q[i]);
    for (std::size_t i = 0; i < ranked.size(); ++i)
      out.global_precursor_q[ranked[i]] = q[i];
  }
  // Run q over the confident library. The global cut already controls the search over the whole library, so as in
  // DIA-NN's match-between-runs pass each run estimates its FDR only among the pairs whose target passes that cut. Per
  // run, the reported windows (area_windows) of each such pair compete as in the global q: the higher score wins, a tie
  // goes to the decoy, and an absent window loses.
  out.library_target.assign(n, missing);
  std::vector<std::uint32_t> confident;
  for (std::uint32_t p = 0; p < n; ++p)
  {
    const auto& precursor = library.precursors[p];
    if (precursor.decoy || precursor.unpaired || precursor.decoy_partner >= n || out.global_precursor_q[p] > options.peakgroup_fdr) continue;
    out.library_target[p] = static_cast<std::uint32_t>(confident.size());
    confident.push_back(p);
  }
  std::vector<std::vector<std::uint32_t>> decoys_of_pair(library.pairs);
  for (std::uint32_t p = 0; p < n; ++p)
    if (library.precursors[p].decoy && library.precursors[p].pair < decoys_of_pair.size())
      decoys_of_pair[library.precursors[p].pair].push_back(p);
  out.library_run_q.assign(runs.size(), std::vector<double>(confident.size(), 1.0));
  for (std::size_t r = 0; r < runs.size(); ++r)
  {
    const auto score = [&](std::uint32_t p) {
      const auto it = area_windows[r].find(p);
      return it == area_windows[r].end() ? absent : static_cast<double>(it->second->score);
    };
    struct Winner { double score; std::uint32_t target; bool decoy; };
    std::vector<Winner> ranked;
    for (std::uint32_t i = 0; i < confident.size(); ++i)
    {
      const double t = score(confident[i]);
      double d = absent;
      for (const auto decoy : decoys_of_pair[library.precursors[confident[i]].pair]) d = std::max(d, score(decoy));
      if (std::isfinite(t) || std::isfinite(d)) ranked.push_back({std::max(t, d), i, d >= t});
    }
    std::sort(ranked.begin(), ranked.end(), [](const Winner& a, const Winner& b) {
      if (a.score != b.score) return a.score > b.score;
      if (a.decoy != b.decoy) return a.decoy;
      return a.target < b.target;
    });
    std::vector<double> q(ranked.size());
    double t = 0.0, d = 0.0;
    for (std::size_t i = 0; i < ranked.size(); ++i)
    {
      (ranked[i].decoy ? d : t) += 1.0;
      q[i] = std::min(1.0, (d + 1.0) / std::max(t, 1.0));
    }
    for (std::size_t i = q.size(); i-- > 1;)
      q[i - 1] = std::min(q[i - 1], q[i]);
    for (std::size_t i = 0; i < ranked.size(); ++i)
      if (! ranked[i].decoy) out.library_run_q[r][ranked[i].target] = q[i];
  }
  std::vector<std::map<std::uint32_t, double>> group_best(runs.size()); // best precursor score per run and group
  for (std::size_t r = 0; r < runs.size(); ++r)
    for (const auto& [p, w] : winners[r])
    {
      const auto e = out.precursor_peptide[p];
      if (e != missing) evidence(out.peptides[e], r, w->score);
    }
  EntityInference::estimate(out.peptides, runs.size(), "peptide", out.inference_warnings);
  // Assignment uses global peptide evidence, so the result can change when the set of runs changes.
  std::map<std::pair<bool, std::string>, std::vector<double>> observed_terms;
  for (std::size_t f = 0; f < family_candidates.size(); ++f)
  {
    const double pep = out.peptides[f].global_pep;
    if (! std::isfinite(pep) || pep >= 0.5) continue;
    const double lo = std::log10((1.0 - pep) / std::max(pep, std::numeric_limits<double>::min()));
    for (const auto& g : family_candidates[f]) observed_terms[{out.peptides[f].decoy, g}].push_back(lo);
  }
  std::map<std::pair<bool, std::string>, double> observed;
  for (auto& [key, terms] : observed_terms)
  {
    std::sort(terms.begin(), terms.end()); // Equal multisets then give equal sums, so the library size breaks the tie.
    observed[key] = std::accumulate(terms.begin(), terms.end(), 0.0);
  }
  const auto seen = [&](bool decoy, const std::string& g) {
    const auto it = observed.find({decoy, g});
    return it == observed.end() ? 0.0 : it->second;
  };
  for (std::size_t f = 0; f < family_candidates.size(); ++f)
  {
    const auto& candidates = family_candidates[f];
    if (candidates.empty()) continue;
    const auto chosen = *std::min_element(candidates.begin(), candidates.end(), [&](const auto& a, const auto& b) {
      const double x = seen(out.peptides[f].decoy, a), y = seen(out.peptides[f].decoy, b);
      if (x != y) return x > y;
      if (group_size[a] != group_size[b]) return group_size[a] > group_size[b];
      return a < b;
    });
    const auto name = mirror(chosen, out.peptides[f].decoy);
    auto [it, added] = protein_ids.emplace(std::make_pair(out.peptides[f].decoy, name), static_cast<std::uint32_t>(out.protein_groups.size()));
    if (added)
    {
      auto base_members = members_by_group[chosen];
      if (base_members.empty()) base_members.insert(chosen);
      std::vector<std::string> members;
      for (const auto& member : base_members) members.push_back(mirror(member, out.peptides[f].decoy));
      out.protein_groups.push_back({name, std::move(members), out.peptides[f].decoy, na, {}});
    }
    family_group[f] = it->second;
  }
  unique_ids(out.protein_groups);
  for (std::size_t p = 0; p < n; ++p)
  {
    const auto e = out.precursor_peptide[p];
    if (e != missing) out.precursor_protein_group[p] = family_group[e];
  }
  for (std::size_t r = 0; r < runs.size(); ++r)
    for (const auto& [p, w] : winners[r])
      if (const auto g = out.precursor_protein_group[p]; g != missing)
      {
        auto [it, added] = group_best[r].try_emplace(g, static_cast<double>(w->score));
        it->second = std::max(it->second, static_cast<double>(w->score));
      }
  // Protein score per run from the peptide log-odds lo = log10((1 - PEP) / PEP) of the group: the sum of the
  // positive lo (peptides more likely true than false, PEP < 0.5), or, when the group has no such peptide, its
  // largest lo. No number of peptides is chosen, and a group with one peptide keeps that peptide's order. PEP is
  // kept inside the open interval (0, 1) only for the logarithm. A peptide without an estimable PEP counts as
  // PEP = 1. The group keeps its evidence row.
  // Many peptides have PEP = 1, so many groups tie. EntityInference uses only the score order (empirical p-values),
  // so ties are broken by the best precursor score as a second key: score = primary + gap * F(best), with F the
  // empirical distribution of the best precursor scores of the run (in [0, 1)) and gap half the distance from the
  // primary value to the next larger one in the run. This keeps the primary order in the run, needs no weight, and
  // uses only data of the run, so a run analysed alone gets the same scores.
  const double pep_low = std::numeric_limits<double>::min(), pep_high = std::nextafter(1.0, 0.0);
  std::vector<std::map<std::uint32_t, double>> primary(runs.size());
  for (std::size_t r = 0; r < runs.size(); ++r)
  {
    std::map<std::uint32_t, std::pair<std::vector<double>, double>> group_score;
    for (std::size_t f = 0; f < out.peptides.size(); ++f)
    {
      const auto g = family_group[f];
      if (g == missing) continue;
      if (g >= out.protein_groups.size()) throw std::logic_error("Peptide family maps outside protein groups");
      const auto* row = findRow(out.peptides[f], r);
      if (row == nullptr) continue;
      const double pep = std::isfinite(row->pep) ? std::clamp(row->pep, pep_low, pep_high) : pep_high;
      const double lo = std::log10((1.0 - pep) / pep);
      auto [it, added] = group_score.try_emplace(g, std::vector<double>{}, -std::numeric_limits<double>::infinity());
      auto& values = it->second;
      if (lo > 0.0) values.first.push_back(lo);
      values.second = std::max(values.second, lo);
    }
    for (auto& [g, values] : group_score)
    {
      std::sort(values.first.begin(), values.first.end()); // Identical multisets then have identical sums, avoiding an ulp tie-break.
      primary[r][g] = values.first.empty() ? values.second : std::accumulate(values.first.begin(), values.first.end(), 0.0);
    }
  }
  for (std::size_t r = 0; r < runs.size(); ++r)
  {
    std::vector<double> levels, bests;
    for (const auto& [g, x] : primary[r]) levels.push_back(x);
    for (const auto& [g, b] : group_best[r]) bests.push_back(b);
    std::sort(levels.begin(), levels.end());
    levels.erase(std::unique(levels.begin(), levels.end()), levels.end());
    std::sort(bests.begin(), bests.end());
    for (const auto& [g, x] : primary[r])
    {
      // Half the gap to the next larger primary value of the run (the largest value uses the gap below it).
      const auto next = std::upper_bound(levels.begin(), levels.end(), x);
      const double gap = next != levels.end() ? (*next - x) / 2.0 : levels.size() > 1 ? (x - levels[levels.size() - 2]) / 2.0 : 1.0;
      const auto it = group_best[r].find(g);
      const double f = it == group_best[r].end()
                         ? 0.0
                         : double(std::lower_bound(bests.begin(), bests.end(), it->second) - bests.begin()) / double(bests.size());
      evidence(out.protein_groups[g], r, x + gap * f);
    }
  }
  EntityInference::estimate(out.protein_groups, runs.size(), "protein", out.inference_warnings);
  // Areas of the reported windows (area_windows), at the reporting cut. A reported window that is not evidence (a
  // transferred target below TRANSFER_Q without an earlier window) has no entity row in its run, so no entity area.
  for (std::size_t r = 0; r < runs.size(); ++r)
    for (const auto& [p, w] : area_windows[r])
    {
      if (out.runQ(r, p, w->q_value) > options.peakgroup_fdr || out.global_precursor_q[p] > options.peakgroup_fdr) continue;
      const auto e = out.precursor_peptide[p], g = out.precursor_protein_group[p];
      if (e == missing) continue;
      if (auto* pr = findRow(out.peptides[e], r))
      {
        pr->area += w->peak.area;
        if (! std::isfinite(pr->area)) throw std::invalid_argument("Peptide area overflow");
        pr->has_area = true;
      }
      // Protein and peptide reporting cuts are independent. Writers apply each entity's own q cuts.
      if (g == missing) continue;
      if (auto* gr = findRow(out.protein_groups[g], r))
      {
        gr->area += w->peak.area;
        if (! std::isfinite(gr->area)) throw std::invalid_argument("Protein area overflow");
        gr->has_area = true;
      }
    }
  return out;
}
} // namespace OpenMS::OpenDIA
