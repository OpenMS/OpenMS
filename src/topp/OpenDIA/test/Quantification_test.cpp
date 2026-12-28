// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <results/Quantification.h>
#include <set>
#include <stdexcept>

using namespace OpenMS;
using namespace OpenMS::OpenDIA;

namespace
{
int failures = 0;
void check(bool condition, const std::string& message)
{
  if (! condition)
  {
    ++failures;
    std::cerr << "FAIL: " << message << '\n';
  }
}
void near(double actual, double expected, const std::string& message)
{
  check(std::isfinite(actual) && std::isfinite(expected) && std::abs(actual - expected) < 1e-12, message);
}
template<typename F>
void invalid(F action, const std::string& message)
{
  try
  {
    action();
    check(false, message);
  }
  catch (const std::invalid_argument&)
  {
  }
}
void pair(AnalysisLibrary& lib,
          const std::string& sequence,
          const std::string& proteins,
          const std::string& decoy_sequence = "EDITPEP",
          const std::string& decoy_proteins = "rev_P")
{
  const auto p = static_cast<std::uint32_t>(lib.precursors.size());
  for (int d = 0; d < 2; ++d)
  {
    AnalysisLibrary::Precursor precursor;
    precursor.sequence = d ? decoy_sequence : sequence;
    precursor.proteins = static_cast<std::uint32_t>(lib.protein_sets.size());
    lib.protein_sets.push_back(d ? decoy_proteins : proteins);
    precursor.decoy = d;
    precursor.charge = 2;
    precursor.pair = static_cast<std::uint32_t>(lib.pairs);
    precursor.decoy_partner = d ? UINT32_MAX : p + 1;
    lib.precursors.push_back(precursor);
  }
  ++lib.pairs;
}
void hit(RunResult& run, std::uint32_t p, float score, double area = 1, double q = 0)
{
  RunWindow w;
  w.precursor = p;
  w.score = score;
  w.q_value = q;
  w.peak.area = area;
  run.windows.push_back(w);
}
const QuantifiedEntity& peptide(const Quantification& result, std::size_t p)
{
  return result.peptides.at(result.precursor_peptide.at(p));
}
const QuantifiedEntity& protein(const Quantification& result, std::size_t p)
{
  const auto group = result.precursor_protein_group.at(p);
  if (group == UINT32_MAX) throw std::runtime_error("missing protein group for precursor " + std::to_string(p));
  return result.protein_groups.at(group);
}
bool hasRun(const QuantifiedEntity& entity, std::size_t run)
{
  return std::any_of(entity.runs.begin(), entity.runs.end(), [run](const auto& row) { return row.run == run; });
}
std::string sequence(std::size_t i)
{
  std::string result = "PEPTIDE";
  for (int digit = 0; digit < 4; ++digit)
  {
    result += "ACDEFGHIKLMNPQRSTVWY"[i % 20];
    i /= 20;
  }
  return result;
}
} // namespace

int main()
{
  const ReportingOptions permissive {1, 1, 1};
  AnalysisLibrary stable;
  std::vector<RunResult> runs(3);
  for (std::uint32_t i = 0; i < 160; ++i)
  {
    pair(stable, sequence(i), "P" + std::to_string(i), sequence(i + 1000), "rev_P" + std::to_string(i));
    for (std::size_t r = 0; r < 2; ++r)
    {
      if (i != 1) hit(runs[r], 2 * i, static_cast<float>(i * .09 + r * ((i % 7) * .03)), 10 + i);
      if (i != 0) hit(runs[r], 2 * i + 1, static_cast<float>(i * .075 + r * ((i % 11) * .02)), 20 + i);
    }
  }
  // A target-only run must not discard either estimable run or pooled/global estimates.
  hit(runs[2], 0, 20, 0);
  auto result = quantify(stable, runs, permissive);
  check(result.peptides.size() == 320 && result.protein_groups.size() == 320, "actual target and decoy entities independent");
  // OpenDIAEntityInferenceParity_test separates the run-specific, experiment-wide and global contexts.
  // The pinned PyProphet reference below is single-run, so all three contexts coincide there.
  {
    // Fixed reference from pinned PyProphet 4344e2b error_statistics with its defaults and
    // lookup_values_from_error_table: 20 targets and 20 decoys in one run (pi0 = 1/11).
    const float targets[20] = {4, 3.75, 3.5, 3.25, 3, 2.75, 2.5, 2.25, 2, 1.75, 1, .75, .5, .25, 0, -.25, -.5, -.75, -1, -1.25};
    AnalysisLibrary reference;
    std::vector<RunResult> one(1);
    for (std::uint32_t i = 0; i < 20; ++i)
    {
      pair(reference, sequence(i), "P" + std::to_string(i), sequence(i + 1000), "rev_P" + std::to_string(i));
      hit(one[0], 2 * i, targets[i]);
      hit(one[0], 2 * i + 1, 1.25f - .25f * static_cast<float>(i));
    }
    const auto stats = quantify(reference, one, permissive);
    check(stats.inference_warnings.empty(), "PyProphet reference fixture is estimable");
    struct Expected { std::uint32_t precursor; double p, q, pep; };
    for (const auto& e : {Expected{0, .05, 0.008264462809917357, 0.01712648449152709},
                          Expected{24, .15, 0.020979020979020983, 0.05174042156663776},
                          Expected{36, .45, 0.04306220095693781, 0.1510006430249648},
                          Expected{39, .5, 0.04545454545454546, 0.1778696613075938}})
    {
      // One run: run-specific, experiment-wide and global are the same distribution. A protein here has one
      // peptide: its score is that peptide's log-odds plus a tie-break below the next score level, so it keeps the
      // peptide order and the same statistics.
      const double pep = peptide(stats, e.precursor).runs.at(0).pep;
      const double lo = std::log10((1.0 - pep) / pep);
      check(protein(stats, e.precursor).runs.at(0).score >= lo - 1e-12, "single-peptide protein score starts at the peptide log-odds");
      for (const auto* entity : {&peptide(stats, e.precursor), &protein(stats, e.precursor)})
      {
        const auto& run = entity->runs.at(0);
        near(run.p_value, e.p, "PyProphet run p");
        near(run.q_value, e.q, "PyProphet run q");
        near(run.pep, e.pep, "PyProphet run PEP");
        near(run.experiment_q_value, e.q, "PyProphet experiment q");
        near(run.experiment_pep, e.pep, "PyProphet experiment PEP");
        near(entity->global_p_value, e.p, "PyProphet global p");
        near(entity->global_q_value, e.q, "PyProphet global q");
        near(entity->global_pep, e.pep, "PyProphet global PEP");
      }
    }
  }
  check(std::isfinite(peptide(result, 0).runs[0].q_value), "missing paired decoy does not exclude target from estimable distribution");
  check(std::isfinite(peptide(result, 3).runs[0].q_value), "missing paired target does not exclude decoy from estimable distribution");
  check(std::isnan(peptide(result, 0).runs.back().q_value) && std::isnan(peptide(result, 0).runs.back().p_value)
          && std::isnan(peptide(result, 0).runs.back().pep),
        "unestimable run has NA statistics");
  check(result.inference_warnings.size() == 2, "one explicit warning per unestimable level/run");
  check(result.inference_warnings.front().find("run-specific run 2") != std::string::npos, "warning identifies failed context and run");
  check(peptide(result, 1).runs.empty() && std::isnan(peptide(result, 1).global_q_value), "unobserved entity stays sparse and NA");
  auto selected = quantify(stable, runs, {1, 1, 1, "experiment-wide"});
  near(peptide(selected, 0).runs[0].q_value, peptide(result, 0).runs[0].q_value, "selection does not redefine run q");
  auto filtered = quantify(stable, runs, {0, 0, 0});
  near(peptide(filtered, 0).global_p_value, peptide(result, 0).global_p_value, "all inference precedes reporting cuts");
  near(peptide(filtered, 0).runs[0].score, peptide(result, 0).runs[0].score, "entity scorer winner remains before q cuts");
  check(! peptide(filtered, 0).runs[0].has_area, "precursor cut suppresses area only");

  AnalysisLibrary mapping;
  pair(mapping, "MPEPTIDE", "A", "EDITPEPM", "actual_decoy_A");
  pair(mapping, "M(Oxidation)PEPTIDE", "B", "EDITPEPK", "actual_decoy_B");
  pair(mapping, "MPEPTIDE", "A", "EDITPEPM", "actual_decoy_A");
  mapping.precursors[4].charge = 3;
  pair(mapping, "PEPTIDK", "A;C", "EDITPEPR", "actual_decoy_C");
  pair(mapping, "PEPTIDK", "A", "EDITPEPA", "actual_decoy_D");
  pair(mapping, "PEPTIDR", "NA", "EDITPEPG", "");
  std::vector<RunResult> mapped(1);
  for (std::uint32_t p = 0; p < mapping.precursors.size(); ++p)
    hit(mapped[0], p, 10 + p, 2);
  hit(mapped[0], 0, 9, 500);
  hit(mapped[0], 0, 10, 700);
  result = quantify(mapping, mapped, permissive);
  check(result.precursor_peptide[0] != result.precursor_peptide[2], "modified peptides remain separate");
  check(result.precursor_peptide[0] == result.precursor_peptide[4], "charge states collapse within modified peptide");
  check(result.precursor_peptide[1] == result.precursor_peptide[5], "decoys aggregate by actual modified decoy sequence");
  check(result.precursor_peptide[1] != result.precursor_peptide[3], "distinct actual decoy sequences do not mirror target families");
  check(peptide(result, 0).proteins == std::vector<std::string> {"A"}, "actual target mapping");
  check(peptide(result, 1).proteins == std::vector<std::string> {"actual_decoy_A"}, "actual decoy mapping, not target mirror");
  check(result.precursor_protein_group[6] != UINT32_MAX && result.precursor_protein_group[8] != UINT32_MAX,
        "shared peptide maps to a razor protein group");
  check(result.precursor_protein_group[7] != UINT32_MAX, "unique actual decoy mapping independently eligible");
  check(result.precursor_protein_group[10] == UINT32_MAX && result.precursor_protein_group[11] == UINT32_MAX, "absent mappings ineligible");
  check(! protein(result, 0).decoy && ! protein(result, 0).proteins.empty() && protein(result, 1).decoy && ! protein(result, 1).proteins.empty(),
        "protein groups retain target and decoy classes");
  near(peptide(result, 0).runs[0].score, 14, "entity winner across charge states before q cuts");
  near(peptide(result, 0).runs[0].area, 4, "sum raw eligible areas with repeated candidates counted once");
  check(result.precursor_protein_group[6] == result.precursor_protein_group[0], "shared peptide goes to the razor group with more library peptides");
  near(protein(result, 0).runs[0].area, 8, "protein area includes its razor peptide");
  near(protein(result, 2).runs[0].area, 2, "modified sequence independently maps to protein");
  auto strict = quantify(mapping, mapped, {1, 0, 0});
  near(protein(strict, 0).runs[0].area, 8, "entity q cuts do not alter raw area eligibility");
  auto run_filtered = mapped;
  for (auto& w : run_filtered[0].windows)
    w.q_value = .9;
  auto run_cut = quantify(mapping, run_filtered, {.5, 1, 1});
  check(! peptide(run_cut, 0).runs[0].has_area && ! protein(run_cut, 0).runs[0].has_area,
        "run precursor cutoff suppresses raw area independently of entity inference");
  near(peptide(run_cut, 0).runs[0].score, peptide(result, 0).runs[0].score, "run cut never changes entity scorer winner");
  // A non-observed library entry still changes peptide uniqueness.
  mapping.protein_sets[mapping.precursors[4].proteins] = "Z";
  mapped[0].windows.erase(std::remove_if(mapped[0].windows.begin(), mapped[0].windows.end(), [](const auto& w) { return w.precursor == 4; }),
                          mapped[0].windows.end());
  auto union_mapping = quantify(mapping, mapped, permissive);
  check(union_mapping.precursor_protein_group[0] != UINT32_MAX, "all library mappings determine razor assignment before observed hits");

  AnalysisLibrary canonical;
  pair(canonical, "M(Oxidation)PEPTIDE", "P1", "EDITPEPM", "rev_P1");
  pair(canonical, "M(UniMod:35)PEPTIDE", "P1", "EDITPEPK", "rev_P2");
  const auto canonical_result = quantify(canonical, {}, permissive);
  check(canonical_result.precursor_peptide[0] == canonical_result.precursor_peptide[2],
        "equivalent modification spellings share canonical modified sequence");

  AnalysisLibrary collisions;
  pair(collisions, "PEPTIDE", "A", "PEPTIDE", "A");
  pair(collisions, "PEPTIDK", "DECOY_A", "EDITPEPK", "rev_B");
  result = quantify(collisions, {}, permissive);
  for (const auto* entities : {&result.peptides, &result.protein_groups})
  {
    std::set<std::string> ids;
    for (const auto& entity : *entities)
      ids.insert(entity.id);
    check(ids.size() == entities->size(), "class IDs remain collision-safe even when accession/sequence is shared");
  }
  check(result.precursor_peptide[0] != result.precursor_peptide[1], "same sequence in opposite classes remains independent");
  check(protein(result, 0).id == "A" && protein(result, 2).id == "DECOY_A", "actual target accession IDs reserved before collision escaping");
  check(protein(result, 1).proteins == std::vector<std::string> {"DECOY_A"}, "public ID escaping preserves mirrored decoy accession");

  // Protein groups are indistinguishable by their complete target library peptide sets.
  AnalysisLibrary razor;
  pair(razor, "MPEPTIDE", "A", "EDITPEPM", "DECOY_A");
  pair(razor, "MPEPTIDE", "B", "EDITPEPK", "DECOY_B");
  pair(razor, "PEPTIDK", "C", "EDITPEPR", "DECOY_C");
  pair(razor, "PEPTIDR", "C", "EDITPEPS", "DECOY_C");
  pair(razor, "PEPTIDS", "D", "EDITPEPT", "DECOY_D");
  pair(razor, "PEPTIDEK", "C;D", "EDITPEPV", "DECOY_C;DECOY_D");
  pair(razor, "PEPTIDEM", "E", "EDITPEPW", "DECOY_E");
  pair(razor, "PEPTIDEN", "F", "EDITPEPY", "DECOY_F");
  pair(razor, "PEPTIDEO", "E;F", "EDITPEPZ", "DECOY_E;DECOY_F");
  pair(razor, "PEPTIDEP", "X;C", "EDITPEPQ", "DECOY_X;DECOY_C");
  const auto razor_result = quantify(razor, {}, permissive);
  auto group_index = [&](std::uint32_t p) { return razor_result.precursor_protein_group.at(p); };
  check(razor_result.protein_groups.at(group_index(0)).id == "A;B", "indistinguishable proteins merge");
  check(razor_result.protein_groups.at(group_index(10)).id == "C", "razor chooses group with more library peptides");
  check(razor_result.protein_groups.at(group_index(16)).id == "E", "razor tie chooses lexicographically smaller group");
  check(razor_result.protein_groups.at(group_index(18)).id == "C", "shared-only protein disappears into razor group");
  const auto& decoy_group = razor_result.protein_groups.at(group_index(1));
  check(decoy_group.decoy && decoy_group.proteins == std::vector<std::string> {"DECOY_A", "DECOY_B"},
        "decoy mirrors indistinguishable structure");

  // Protein score sums all positive peptide log-odds, not only the best or top two.
  {
    AnalysisLibrary lib;
    std::vector<RunResult> one(1);
    const float targets[20] = {4, 3.75, 3.5, 3.25, 3, 2.75, 2.5, 2.25, 2, 1.75, 1, .75, .5, .25, 0, -.25, -.5, -.75, -1, -1.25};
    for (std::uint32_t i = 0; i < 20; ++i)
    {
      pair(lib, sequence(i), i < 3 ? "P0" : "P" + std::to_string(i), sequence(i + 1000), "DECOY_P" + std::to_string(i));
      hit(one[0], 2 * i, targets[i]);
      hit(one[0], 2 * i + 1, 1.25f - .25f * static_cast<float>(i));
    }
    const auto result_sum = quantify(lib, one, permissive);
    double sum = 0.0;
    for (std::uint32_t p : {0u, 2u, 4u})
    {
      const double pep = peptide(result_sum, p).runs.at(0).pep;
      check(pep < 0.5, "sum fixture peptide is positive evidence");
      sum += std::log10((1.0 - pep) / pep);
    }
    check(protein(result_sum, 0).runs.at(0).score >= sum - 1e-12, "protein score uses the sum of positive log-odds");
  }

  // A shared peptide follows observed evidence, not library peptide count.
  {
    AnalysisLibrary lib;
    std::vector<RunResult> one(1);
    pair(lib, sequence(0), "ABSENT;PRESENT", sequence(1000), "DECOY_ABSENT;DECOY_PRESENT");
    pair(lib, sequence(1), "PRESENT", sequence(1001), "DECOY_PRESENT");
    hit(one[0], 0, 4.f);
    hit(one[0], 2, 3.75f);
    for (std::uint32_t i = 2; i < 5; ++i) pair(lib, sequence(i), "ABSENT", sequence(i + 1000), "DECOY_ABSENT");
    for (std::uint32_t i = 5; i < 25; ++i)
    {
      pair(lib, sequence(i), "P" + std::to_string(i), sequence(i + 1000), "DECOY_P" + std::to_string(i));
      hit(one[0], 2 * i, 3.5f - .25f * static_cast<float>(i - 5));
      hit(one[0], 2 * i + 1, 1.25f - .25f * static_cast<float>(i - 5));
    }
    check(protein(quantify(lib, one, permissive), 0).id == "PRESENT", "razor follows observed evidence");
  }

  // Matched rev_ decoys mirror one indistinguishable target group.
  {
    AnalysisLibrary lib;
    std::vector<RunResult> one(1);
    pair(lib, sequence(0), "A;B", sequence(1000), "rev_A;rev_B");
    pair(lib, sequence(1), "A;B", sequence(1001), "rev_A;rev_B");
    hit(one[0], 0, 4.f);
    hit(one[0], 2, 3.f);
    const auto result_rev = quantify(lib, one, permissive);
    std::vector<const QuantifiedEntity*> decoy_groups;
    for (const auto& group : result_rev.protein_groups)
      if (group.decoy) decoy_groups.push_back(&group);
    check(decoy_groups.size() == 1, "rev_ decoys form one mirrored group");
    check(decoy_groups.size() == 1 && decoy_groups[0]->proteins == std::vector<std::string>{"DECOY_A", "DECOY_B"},
          "rev_ decoy group mirrors the target members A and B");
  }

  // Exact unchanged precursor oracle, including legacy rank order and tie behavior.
  AnalysisLibrary legacy;
  std::vector<RunResult> legacy_runs(1);
  const float targets[] = {10, 9, 1, 7, 6};
  const float decoys[] = {0, 0, 8, 0, 0};
  for (std::uint32_t i = 0; i < 5; ++i)
  {
    pair(legacy, sequence(i), "P", sequence(i + 50), "rev_P");
    hit(legacy_runs[0], 2 * i, targets[i]);
    hit(legacy_runs[0], 2 * i + 1, decoys[i]);
  }
  auto baseline = quantify(legacy, legacy_runs, permissive);
  for (std::size_t i = 0; i < 5; ++i)
  {
    near(baseline.global_precursor_q[2 * i + (i == 2)], .5, "unchanged legacy precursor winner q");
    near(baseline.global_precursor_q[2 * i + (i != 2)], 1, "unchanged legacy precursor loser q");
  }
  legacy.precursors[0].sequence = "not-a-peptide!";
  legacy.precursors[2].sequence.clear();
  result = quantify(legacy, legacy_runs, permissive);
  check(result.precursor_peptide[0] == UINT32_MAX && result.precursor_peptide[2] == UINT32_MAX, "invalid/empty sequences excluded");
  check(result.precursor_peptide[1] != UINT32_MAX && result.precursor_peptide[3] != UINT32_MAX,
        "valid decoys never depend on paired target validity");
  check(std::memcmp(result.global_precursor_q.data(), baseline.global_precursor_q.data(), baseline.global_precursor_q.size() * sizeof(double)) == 0,
        "mapping changes preserve precursor q bytes exactly");

  // An unpaired target has no decoy partner. It does not compete in the global precursor q,
  // keeps q = 1, and does not change the q of the paired precursors.
  {
    AnalysisLibrary with_unpaired;
    std::vector<RunResult> unpaired_runs(1);
    for (std::uint32_t i = 0; i < 5; ++i)
    {
      pair(with_unpaired, sequence(i), "P", sequence(i + 50), "rev_P");
      hit(unpaired_runs[0], 2 * i, targets[i]);
      hit(unpaired_runs[0], 2 * i + 1, decoys[i]);
    }
    AnalysisLibrary::Precursor lone;
    lone.sequence = sequence(99);
    lone.proteins = static_cast<std::uint32_t>(with_unpaired.protein_sets.size());
    with_unpaired.protein_sets.push_back("P");
    lone.charge = 2;
    lone.pair = static_cast<std::uint32_t>(with_unpaired.pairs++);
    lone.decoy_partner = UINT32_MAX;
    lone.unpaired = true;
    const auto lone_index = static_cast<std::uint32_t>(with_unpaired.precursors.size());
    with_unpaired.precursors.push_back(lone);
    hit(unpaired_runs[0], lone_index, 100);
    const auto unpaired_result = quantify(with_unpaired, unpaired_runs, permissive);
    near(unpaired_result.global_precursor_q[lone_index], 1, "unpaired target excluded from global competition");
    check(std::memcmp(unpaired_result.global_precursor_q.data(), baseline.global_precursor_q.data(), baseline.global_precursor_q.size() * sizeof(double)) == 0,
          "unpaired target does not change paired precursor q");
  }

  // Windows of transferred pairs (cross-run RT pass): the statistics keep the pair's earlier windows
  // (RunResult::superseded); only an accepted transferred target uses its cross-run window. So a run equals the run
  // made of the earlier windows, with the accepted target's window instead of its earlier one.
  {
    std::vector<RunResult> with_transfers = legacy_runs, expected = legacy_runs;
    with_transfers.emplace_back();
    expected.emplace_back();
    hit(with_transfers[1], 1, 100, 1, 0.001);  // decoy of a transferred pair
    hit(with_transfers[1], 6, 100, 1, 1.0);    // rejected transferred target
    hit(with_transfers[1], 8, 5, 1, 0.001);    // accepted transferred target
    for (auto& w : with_transfers[1].windows) w.transferred = true;
    for (const std::uint32_t p : {1u, 6u, 8u})
    {
      RunWindow earlier;
      earlier.precursor = p;
      earlier.score = 0.5f;
      earlier.q_value = 0.9;
      earlier.peak.area = 1;
      with_transfers[1].superseded.push_back(earlier);
      if (p != 8) expected[1].windows.push_back(earlier);
    }
    hit(expected[1], 8, 5, 1, 0.001);
    const ReportingOptions cut {0.01, 1, 1};
    const auto transfers = quantify(legacy, with_transfers, cut);
    const auto reference = quantify(legacy, expected, cut);
    check(std::memcmp(transfers.global_precursor_q.data(), reference.global_precursor_q.data(), reference.global_precursor_q.size() * sizeof(double)) == 0,
          "transferred pairs: precursor q as with the earlier windows and the accepted target");
    for (const std::uint32_t p : {1u, 6u, 8u})
    {
      const auto& a = peptide(transfers, p).runs;
      const auto& b = peptide(reference, p).runs;
      check(a.size() == b.size() && a.back().score == b.back().score, "transferred pairs: entity evidence as with the earlier windows");
    }
  }

  // The estimates do not depend on the reporting cut. 199 ordinary pairs (target 10, decoy 0) and one transferred pair
  // whose earlier decoy outscores its earlier target, while its transferred target (run q 0.008) outscores both. A
  // report cut that decided acceptance would let the target win at 0.01 and the decoy at 0.005, and so change the
  // global q of the 199 unchanged targets.
  {
    AnalysisLibrary lib;
    std::vector<RunResult> runs(1);
    for (std::uint32_t i = 0; i < 200; ++i)
    {
      pair(lib, sequence(i), "T" + std::to_string(i), sequence(i + 10000), "rev_T" + std::to_string(i));
      if (i == 199) continue;
      hit(runs[0], 2 * i, 10, 1, 0.001);
      hit(runs[0], 2 * i + 1, 0, 1, 1.0);
    }
    hit(runs[0], 398, 20, 1, 0.008);  // transferred target
    hit(runs[0], 399, 1, 1, 1.0);     // transferred decoy
    for (std::size_t k = runs[0].windows.size() - 2; k < runs[0].windows.size(); ++k) runs[0].windows[k].transferred = true;
    const std::pair<std::uint32_t, float> earlier_scores[] = {{398, 0.0f}, {399, 15.0f}};
    for (const auto& [p, score] : earlier_scores)
    {
      RunWindow earlier;
      earlier.precursor = p;
      earlier.score = score;
      earlier.q_value = 1.0;
      earlier.peak.area = 1;
      runs[0].superseded.push_back(earlier);
    }
    const auto at = [&](double cut) { return quantify(lib, runs, ReportingOptions {cut, cut, cut}); };
    const auto strict = at(0.004), standard = at(0.01), loose = at(0.05);
    for (const auto* other : {&strict, &loose})
    {
      check(std::memcmp(other->global_precursor_q.data(), standard.global_precursor_q.data(), standard.global_precursor_q.size() * sizeof(double)) == 0,
            "report cut: global precursor q unchanged");
      for (const std::uint32_t p : {0u, 2u, 398u})
      {
        const auto& a = peptide(*other, p);
        const auto& b = peptide(standard, p);
        check(std::memcmp(&a.global_q_value, &b.global_q_value, sizeof(double)) == 0 && a.runs.size() == b.runs.size() &&
                std::memcmp(&a.runs[0].q_value, &b.runs[0].q_value, sizeof(double)) == 0,
              "report cut: peptide q unchanged");
        check(std::memcmp(&protein(*other, p).global_q_value, &protein(standard, p).global_q_value, sizeof(double)) == 0,
              "report cut: protein-group q unchanged");
      }
    }
    near(standard.global_precursor_q[0], 0.005, "report cut: the accepted transferred target wins its pair");
    check(peptide(standard, 398).runs[0].has_area && ! peptide(strict, 398).runs[0].has_area,
          "report cut: area eligibility still follows the cut");
  }

  // Areas follow the reported windows. A transferred target above TRANSFER_Q (run q 0.02, not accepted) whose earlier
  // window (q 0.5) still wins its pair in the statistics: at -report:q 0.05 the precursor report writes the transferred
  // window, so its area is also the peptide and protein-group area. The precursor passes the global cut, so its run q is
  // that of the confident library (1 / 200), not its window q: it also has an area at 0.01, and none at 0.004.
  {
    AnalysisLibrary lib;
    std::vector<RunResult> runs(1);
    for (std::uint32_t i = 0; i < 200; ++i)
    {
      pair(lib, sequence(i), "T" + std::to_string(i), sequence(i + 10000), "rev_T" + std::to_string(i));
      if (i == 199) continue;
      hit(runs[0], 2 * i, 10, 1, 0.001);
      hit(runs[0], 2 * i + 1, 0, 1, 1.0);
    }
    hit(runs[0], 398, 20, 7, 0.02);  // transferred target, not accepted
    hit(runs[0], 399, 1, 1, 1.0);    // transferred decoy
    for (std::size_t k = runs[0].windows.size() - 2; k < runs[0].windows.size(); ++k) runs[0].windows[k].transferred = true;
    const std::pair<std::uint32_t, float> earlier_scores[] = {{398, 5.0f}, {399, 1.0f}};
    for (const auto& [p, score] : earlier_scores)
    {
      RunWindow earlier;
      earlier.precursor = p;
      earlier.score = score;
      earlier.q_value = 0.5;
      earlier.peak.area = 3;
      runs[0].superseded.push_back(earlier);
    }
    const auto loose = quantify(lib, runs, ReportingOptions {0.05, 0.05, 0.05});
    const auto standard = quantify(lib, runs, ReportingOptions {0.01, 0.01, 0.01});
    const auto strict = quantify(lib, runs, ReportingOptions {0.004, 0.004, 0.004});
    near(loose.global_precursor_q[398], 0.005, "area window: the earlier target wins its pair in the statistics");
    check(peptide(loose, 398).runs[0].has_area && peptide(loose, 398).runs[0].area == 7
            && protein(loose, 398).runs[0].area == 7,
          "area window: the reported transferred window gives the entity area");
    check(std::memcmp(&peptide(loose, 398).runs[0].q_value, &peptide(standard, 398).runs[0].q_value, sizeof(double)) == 0,
          "area window: entity q unchanged by the cut");
    check(std::abs(standard.runQ(0, 398, 1.0) - 1.0 / 200) < 1e-7, "area window: run q of the confident library");
    check(peptide(standard, 398).runs[0].area == 7, "area window: area at the cut");
    check(! peptide(strict, 398).runs[0].has_area, "area window: no area above the cut");
  }

  // Missing decoy distribution is explicitly unavailable, never a tuned fallback.
  std::vector<RunResult> tiny(1);
  hit(tiny[0], 0, 10, 0);
  result = quantify(collisions, tiny, permissive);
  check(std::isnan(peptide(result, 0).global_q_value) && std::isnan(peptide(result, 0).global_p_value) && std::isnan(peptide(result, 0).global_pep),
        "unestimable global fields all NA");
  check(std::isnan(peptide(result, 0).runs[0].experiment_q_value), "unestimable experiment fields NA");
  check(result.inference_warnings.size() == 6, "tiny target-only input warns for every failed level/context");
  check(peptide(result, 0).runs[0].has_area && peptide(result, 0).runs[0].area == 0, "zero raw area present despite inference unavailable");

  hit(tiny[0], 1, 0);
  const auto singleton = quantify(collisions, tiny, permissive);
  check(singleton.inference_warnings.size() == 6 && std::isnan(peptide(singleton, 0).runs[0].q_value),
        "one target and one decoy are unestimable for local-FDR KDE, not a crash or fallback");
  check(singleton.inference_warnings.front().find("fewer than two target scores") != std::string::npos,
        "singleton warning explains KDE prerequisite");

  AnalysisLibrary ties;
  std::vector<RunResult> tie_runs(1);
  for (std::uint32_t i = 0; i < 20; ++i)
  {
    pair(ties, sequence(i), "T" + std::to_string(i), sequence(i + 500), "rev_T" + std::to_string(i));
    hit(tie_runs[0], 2 * i, 5);
    hit(tie_runs[0], 2 * i + 1, 5);
  }
  const auto tied = quantify(ties, tie_runs, permissive);
  check(tied.inference_warnings.size() == 6, "all-tie scores warn in every level/context like upstream pi0 <= 0 error");
  check(! tied.inference_warnings.empty() && tied.inference_warnings.front().find("pi0 <= 0") != std::string::npos,
        "all-tie warning names pi0 failure");
  check(std::isnan(peptide(tied, 0).global_q_value) && std::isnan(peptide(tied, 0).global_pep) && std::isnan(peptide(tied, 0).runs[0].q_value)
          && std::isnan(peptide(tied, 0).runs[0].experiment_pep)
          && std::isnan(protein(tied, 1).runs[0].p_value),
        "all-tie statistics remain NA, not zero");
  const double lowest = std::log10((1.0 - std::nextafter(1.0, 0.0)) / std::nextafter(1.0, 0.0));
  check(std::isnan(peptide(tied, 0).runs[0].pep) && protein(tied, 0).runs.size() == 1
          && protein(tied, 0).runs[0].score >= lowest && protein(tied, 0).runs[0].score < 0.0,
        "peptide without run PEP counts as PEP = 1 (lowest score level) and the protein keeps its run row");

  for (double bad : {-0.1, 1.1, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()})
  {
    invalid([&] { quantify(collisions, {}, {bad, 1, 1}); }, "invalid precursor cutoff rejected");
    invalid([&] { quantify(collisions, {}, {1, bad, 1}); }, "invalid peptide cutoff rejected");
    invalid([&] { quantify(collisions, {}, {1, 1, bad}); }, "invalid protein cutoff rejected");
  }
  invalid([&] { quantify(collisions, {}, {1, 1, 1, "bogus"}); }, "unsupported matrix context rejected");
  RunResult bad;
  hit(bad, 0, 10);
  for (double area : {-1.0, std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()})
  {
    bad.windows[0].peak.area = area;
    invalid([&] { quantify(collisions, {bad}, permissive); }, "invalid numeric area rejected");
  }
  bad.windows[0].peak.area = 1;
  bad.windows[0].score = std::numeric_limits<float>::quiet_NaN();
  invalid([&] { quantify(collisions, {bad}, permissive); }, "NaN score rejected");
  bad.windows[0].score = 10;
  bad.windows[0].q_value = -1;
  invalid([&] { quantify(collisions, {bad}, permissive); }, "invalid run q rejected");
  bad.windows[0].q_value = 0;
  bad.windows[0].precursor = UINT32_MAX;
  invalid([&] { quantify(collisions, {bad}, permissive); }, "invalid precursor index rejected");
  bad.windows[0].precursor = 0;
  bad.windows[0].score = CrossFitScorer::NOT_KEPT;
  result = quantify(collisions, {bad}, permissive);
  check(peptide(result, 0).runs.empty(), "not-retained windows excluded");
  check(quantify(AnalysisLibrary {}, {}).peptides.empty(), "empty input supported");
  std::cout << "Quantification checks: " << failures << " failures\n";
  return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
