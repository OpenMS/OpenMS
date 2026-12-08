// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <ipf/CrossRun.h>
#include <workflow/Workflow.h>

#include <functional>
#include <string>
#include <vector>

namespace OpenMS::OpenDIA::IPF
{
  struct ReportSummary
  {
    CrossRunSummary cross_run;
    std::size_t rows = 0;               ///< Rows of peptidoforms.tsv.
    std::size_t run_ids = 0;            ///< Target placements at run q <= q (all runs).
    std::size_t decoy_run_ids = 0;      ///< Decoy placements at run q <= q (all runs).
    std::size_t global_ids = 0;         ///< Distinct target peptidoforms at global q <= q.
  };

  /**
    @brief Experiment-level IPF: the experiment-level ion model with the cross-run transfer (Options::propagate, two
    runs or more), the peptidoform q-values and the tables.

    Peptidoform PEP = 1 - posterior (after transfer when it ran). Run q: qValuesFromPEP() over every (window, hypothesis)
    of the run. Global q: per peptidoform (sequence and charge) its smallest PEP over runs, then qValuesFromPEP().

    Writes @p directory/peptidoforms.tsv: one row per window and hypothesis with PEP <= Options::max_report_pep (at most
    one per window with the default 0.4; columns: run, peptidoform, decoy, charge, precursor_id, rt, area,
    peakgroup_pep, posterior, run_q, global_q, posterior_run_only, hypotheses, site_ions, ions_used,
    site_probabilities), and
    @p directory/peptidoform_matrix.tsv: target peptidoforms with global q <= @p q, the area per run of windows with run
    q <= @p q.
    With @p format "parquet" or "both" (-report:output_format) the same tables are also (or only) written as
    `.parquet` (ZSTD, reals as float32).
    @throws Exception::UnableToCreateFile If a table cannot be written.
  */
  ReportSummary writePeptidoforms(const std::string& directory, const AnalysisLibrary& library, std::vector<RunResult>& results,
                                  const Options& options, double q, const std::string& format,
                                  const std::function<void(const std::string&)>& say);
}
