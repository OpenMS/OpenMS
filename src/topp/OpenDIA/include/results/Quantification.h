// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <utility>
#include <vector>
#include <workflow/Workflow.h>

namespace OpenMS::OpenDIA
{
/// Reporting cuts only. They never change calibration, extraction, precursor scoring or the estimated q-values (quantify).
struct ReportingOptions
{
  double peakgroup_fdr {0.01};
  double peptide_fdr {0.01};
  double protein_fdr {0.01};
  std::string inference_context {"run-specific"};
};

/// Sparse, run-specific entity evidence. Area is the sum of eligible raw MS2 precursor areas, not LFQ.
struct EntityRun
{
  std::size_t run {};
  double score {};
  double q_value {std::numeric_limits<double>::quiet_NaN()}; ///< Run-specific q-value, NaN when inference is unavailable.
  double area {};
  bool has_area {false}; ///< Distinguishes an absent/ineligible quantity from a measured zero.
  double p_value {std::numeric_limits<double>::quiet_NaN()};
  double pep {std::numeric_limits<double>::quiet_NaN()};
  double experiment_q_value {std::numeric_limits<double>::quiet_NaN()};
  double experiment_p_value {std::numeric_limits<double>::quiet_NaN()};
  double experiment_pep {std::numeric_limits<double>::quiet_NaN()};
};

struct QuantifiedEntity
{
  std::string id;
  std::vector<std::string> proteins;
  bool decoy {false};
  double global_q_value {1.0};
  std::vector<EntityRun> runs; ///< By increasing EntityRun::run, one entry per run with evidence.
  double global_p_value {std::numeric_limits<double>::quiet_NaN()};
  double global_pep {std::numeric_limits<double>::quiet_NaN()};

  /// The evidence in run @p run, nullptr if there is none.
  const EntityRun* findRun(std::size_t run) const
  {
    const auto it = std::lower_bound(runs.begin(), runs.end(), run, [](const EntityRun& x, std::size_t r) { return x.run < r; });
    return it == runs.end() || it->run != run ? nullptr : &*it;
  }
  EntityRun* findRun(std::size_t run) { return const_cast<EntityRun*>(std::as_const(*this).findRun(run)); }
};

struct Quantification
{
  std::vector<double> global_precursor_q;
  /// Run q-values over the confident library: the pairs whose target passes the global precursor cut (as the second,
  /// match-between-runs pass of DIA-NN). library_target[p] is the dense index of such a target p, UINT32_MAX otherwise.
  std::vector<std::uint32_t> library_target;
  std::vector<std::vector<double>> library_run_q; ///< [run][library_target]; 1 for a target without a window or whose decoy won.
  /// Run q of the precursor cut: library_run_q for a target of the confident library, else @p fallback (the window q).
  double runQ(std::size_t run, std::uint32_t precursor, double fallback) const
  {
    return precursor < library_target.size() && library_target[precursor] != UINT32_MAX && run < library_run_q.size()
             ? library_run_q[run][library_target[precursor]] : fallback;
  }
  std::vector<QuantifiedEntity> peptides;
  std::vector<QuantifiedEntity> protein_groups;
  std::vector<std::uint32_t> precursor_peptide; ///< UINT32_MAX for unmappable peptide sequences.
  /// Shared mappings receive their assigned group index. UINT32_MAX is reserved for peptides with no mapping.
  std::vector<std::uint32_t> precursor_protein_group;
  std::vector<std::string> inference_warnings;

  /// Peptide of precursor @p precursor, nullptr if it has none.
  const QuantifiedEntity* peptide(std::size_t precursor) const { return entity_(peptides, precursor_peptide, precursor); }
  /// Protein group of precursor @p precursor, nullptr if it has none.
  const QuantifiedEntity* proteinGroup(std::size_t precursor) const { return entity_(protein_groups, precursor_protein_group, precursor); }

private:
  static const QuantifiedEntity* entity_(const std::vector<QuantifiedEntity>& entities, const std::vector<std::uint32_t>& mapping, std::size_t precursor)
  {
    return precursor < mapping.size() && mapping[precursor] < entities.size() ? &entities[mapping[precursor]] : nullptr;
  }
};

/// PyProphet level/context inference (OpenDIA EntityInference), before report filtering.
/// Modified sequences collapse charge states. Shared peptides use deterministic razor assignment to protein groups.
/// Entity areas require precursor cuts. Each matrix additionally applies only its corresponding level cuts.
Quantification quantify(const AnalysisLibrary& library, const std::vector<RunResult>& runs, const ReportingOptions& options = {});
} // namespace OpenMS::OpenDIA
