// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <results/Quantification.h>
#include <algorithm>
#include <cmath>
#include <array>
#include <map>
#include <iostream>
#include <limits>
#include <stdexcept>

using namespace OpenMS::OpenDIA;

namespace
{
std::string sequence(unsigned n)
{
  const std::string alphabet = "ACDEFGHIKLNPQRSTVWY";
  std::string s = "M";
  for (unsigned j = 0; j < 4; ++j)
  {
    s += alphabet[n % alphabet.size()];
    n /= alphabet.size();
  }
  return s + "PEPTK";
}
void require(bool pass, const char* message)
{
  if (!pass) throw std::runtime_error(message);
}

// Same value, or both NaN.
bool same(double a, double b)
{
  return (std::isnan(a) && std::isnan(b)) || a == b;
}

/// Entity statistics keyed by class and id, so two quantify() calls can be compared.
using Keyed = std::map<std::pair<bool, std::string>, const QuantifiedEntity*>;
Keyed keyed(const std::vector<QuantifiedEntity>& entities)
{
  Keyed out;
  for (const auto& e : entities) out[{e.decoy, e.id}] = &e;
  return out;
}
}

int main()
{
  try
  {
    // Three runs with heterogeneous score shifts, so run-specific, experiment-wide and global
    // distributions differ. The checks below separate the three contexts without reference values:
    //  - run-specific statistics of run r equal a single-run analysis of run r alone;
    //  - global statistics equal a single-run analysis of all windows merged (max over runs);
    //  - experiment-wide statistics pool all runs, so they depend on the score only, and differ
    //    from the run-specific values.
    AnalysisLibrary library;
    std::vector<RunResult> runs(3);
    for (unsigned i = 0; i < 480; ++i)
    {
      for (unsigned d = 0; d < 2; ++d)
      {
        for (unsigned charge = 2; charge <= (i % 9 == 0 ? 3U : 2U); ++charge)
        {
          AnalysisLibrary::Precursor p;
          // Identical strings in opposite classes deliberately test class-qualified identity.
          p.sequence = sequence(i / 2);
          if (i % 2 == 1) p.sequence.insert(1, "(Oxidation)");
          p.decoy = d;
          p.charge = charge;
          p.pair = static_cast<std::uint32_t>(library.pairs++);
          p.decoy_partner = UINT32_MAX; // Inference must not require paired counterparts.
          // Some accessions collide across classes too. Class must remain part of identity.
          const std::string prefix = d && i % 17 != 0 ? "DECOY_" : "";
          std::string protein = prefix + "P" + std::to_string(i / 2);
          if (i % 23 == 0) protein += ";" + (d ? std::string("DECOY_") : std::string()) + "SHARED";
          p.proteins = static_cast<std::uint32_t>(library.protein_sets.size());
          library.protein_sets.push_back(protein);
          const auto index = static_cast<std::uint32_t>(library.precursors.size());
          library.precursors.push_back(p);
          for (unsigned r = 0; r < runs.size(); ++r)
          {
            if ((i + r * 3) % 31 == 0 || (i == 479 && d == 1)) continue;
            // Reproducible heterogeneous distributions with explicit tied score blocks.
            double z = 0;
            for (unsigned k = 0; k < 6; ++k)
              z += ((i * (37 + 12 * k) + r * (53 + k * 8) + d * 71 + charge * 11) % 367) / 367.0;
            const float score = static_cast<float>(std::round((z - 3 + (d ? 0 : 0.65 + .10 * r) + .2 * r) * 16) / 16 + 5);
            for (unsigned candidate = 0; candidate < 2; ++candidate)
            {
              RunWindow w;
              w.precursor = index;
              w.score = score - candidate * .5f;
              w.q_value = 0;
              w.peak.area = 10 + i + charge + candidate * 10000;
              runs[r].windows.push_back(w);
            }
          }
        }
      }
    }
    const auto result = quantify(library, runs, {1, 1, 1});
    std::vector<Quantification> single;
    for (const auto& run : runs) single.push_back(quantify(library, {run}, {1, 1, 1}));
    RunResult merged;
    for (const auto& run : runs) merged.windows.insert(merged.windows.end(), run.windows.begin(), run.windows.end());
    const auto pooled = quantify(library, {merged}, {1, 1, 1});
    require(result.inference_warnings.empty(), "Fixture contexts must be estimable");
    std::size_t compared = 0, differs = 0;
    for (unsigned level = 0; level < 2; ++level)
    {
      const auto& entities = level ? result.protein_groups : result.peptides;
      std::vector<Keyed> alone;
      for (const auto& s : single) alone.push_back(keyed(level ? s.protein_groups : s.peptides));
      const auto all = keyed(level ? pooled.protein_groups : pooled.peptides);
      std::map<double, std::array<double, 3>> experiment_by_score;
      for (const auto& entity : entities)
      {
        double global_score = -std::numeric_limits<double>::infinity();
        for (const auto& run : entity.runs)
        {
          global_score = std::max(global_score, run.score);
          const auto* other = alone[run.run].at({entity.decoy, entity.id});
          require(other->runs.size() == 1 && other->runs[0].score == run.score, "Single-run analysis keeps the entity score");
          const auto& o = other->runs[0];
          require(same(run.p_value, o.p_value) && same(run.q_value, o.q_value) && same(run.pep, o.pep),
                  "Run-specific statistics must use that run only");
          require(std::isfinite(run.experiment_p_value) && std::isfinite(run.experiment_q_value) && std::isfinite(run.experiment_pep),
                  "Experiment-wide statistics must be estimated");
          const std::array<double, 3> stats {run.experiment_p_value, run.experiment_q_value, run.experiment_pep};
          auto [it, added] = experiment_by_score.emplace(run.score, stats);
          require(it->second == stats, "Experiment-wide statistics must depend on the pooled score only");
          if (!same(run.p_value, run.experiment_p_value)) ++differs;
          ++compared;
        }
        if (entity.runs.empty()) continue;
        // A protein score is the sum of its best peptide run PEPs. A merged run gives other PEPs, so the merged
        // analysis is a reference for peptides only.
        if (level == 1) continue;
        const auto* other = all.at({entity.decoy, entity.id});
        require(other->runs.size() == 1 && other->runs[0].score == global_score, "Global score is the maximum over runs");
        require(same(entity.global_p_value, other->global_p_value) && same(entity.global_q_value, other->global_q_value)
                  && same(entity.global_pep, other->global_pep),
                "Global statistics must use the best run per entity");
        require(same(entity.global_p_value, other->runs[0].p_value), "One-run global and run-specific contexts agree");
      }
    }
    require(compared > 1000 && differs > 0, "Experiment-wide and run-specific contexts must be told apart");
    // Degenerate input must fail closed with warnings, rather than inventing estimates.
    for (auto& run : runs) for (auto& w : run.windows) w.score = 1;
    const auto degenerate = quantify(library, runs, {1, 1, 1});
    require(!degenerate.inference_warnings.empty(), "Unestimable contexts must warn");
    for (const auto& entity : degenerate.peptides)
    {
      require(std::isnan(entity.global_q_value), "Unestimable global q must be NA");
      for (const auto& run : entity.runs)
        require(std::isnan(run.q_value) && std::isnan(run.p_value) && std::isnan(run.pep), "Unestimable run metrics must be NA");
    }
    std::cout << "Entity inference contexts checked\n";
    return 0;
  }
  catch (const std::exception& e)
  {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
