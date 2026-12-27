// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
#pragma once
#include <results/QpxExport.h>

namespace OpenMS::OpenDIA
{
  /**
    @brief Check that the run names give nonempty, unique report stems that do not collide with matrix metadata columns.

    @param[in] runs Run names as stored in RunResult::run (input file paths or names).
    @throws std::invalid_argument for an empty, duplicate or reserved stem (e.g. "genes").
    Call this before analysis so that an unsupported name fails before any run is scored. writeReports() calls it too.
  */
  void validateReportRunNames(const std::vector<std::string>& runs);

  /// The reports' pass flag of a peptide or protein group in one run: a target whose q-value in the selected
  /// inference context (run-specific or experiment-wide; global: the global q-value alone) and whose global q-value are both finite and at most
  /// @p threshold. The run summaries count with the same rule.
  bool entityRunPasses(const QuantifiedEntity& entity, const EntityRun& run, double threshold, const ReportingOptions& options);

  /// Full winner table (including decoys and pass flags) plus target-only, level-filtered raw MS2 area matrices.
  /// format is tsv, parquet, or both. Matrix missing values are null/NA, never imputed zeros.
  void writeReports(const std::string& directory, const AnalysisLibrary& library,
                    const std::vector<RunResult>& runs, const Quantification& quantification,
                    const GeneAnnotations& genes, const ReportingOptions& options,
                    const std::string& format = "tsv");
}
