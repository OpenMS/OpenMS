// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
#pragma once

#include <library/preparation/FastaLibrary.h>
#include <workflow/Workflow.h>

#include <cstddef>
#include <functional>
#include <string>
#include <vector>

namespace OpenMS::OpenDIA
{
  /// Default FastaLibraryOptions::survey_runs (0 = every run). A subset is opt-in: on small run sets every subset tested lost identifications.
  constexpr std::size_t SURVEY_RUNS_DEFAULT = 0;

  /// Settings of a FASTA library.
  struct FastaLibraryOptions
  {
    std::string fasta;
    std::string cache_dir;                         ///< Where the cached libraries go.
    Preparation::CandidateOptions candidates;
    Preparation::PredictionSettings prediction;
    Preparation::FragmentOptions fragments;
    std::size_t prefilter_pairs = 0;               ///< K: pairs kept by the survey (0 = no prefilter).
    std::size_t panel_pairs = 40000;               ///< Calibration panel pairs of the survey library.
    bool survey_only = false;                      ///< Stop after the survey statistics (design stage).
    /// Runs the survey searches, in surveyOrder() (0 = every run). A run that cannot be surveyed is replaced by the next.
    std::size_t survey_runs = SURVEY_RUNS_DEFAULT;
    /// Also write a survey-features TSV file with the survey stem, containing the best survey candidate's features per precursor and run.
    bool survey_features = false;
  };

  /**
    @brief The order in which the survey takes @p runs: by FNV-1a of the file name (a fixed pseudo-random order that
    does not depend on the input order or the directory), ties by input position. Returns input positions.
  */
  std::vector<std::size_t> surveyOrder(const std::vector<std::string>& runs);

  /**
    @brief Calls @p survey(r) for the runs in surveyOrder() until min(@p survey_runs, runs) calls returned (0 = every run).
    A call that throws RunDataError is reported to @p failed and the next run replaces it. If no run could be surveyed,
    the last RunDataError is rethrown. Other exceptions pass through. Returns the number of surveyed runs.
  */
  std::size_t surveyRuns(const std::vector<std::string>& runs, std::size_t survey_runs, const std::function<void(std::size_t)>& survey,
                         const std::function<void(std::size_t, const RunDataError&)>& failed);

  /**
    @brief Add the fragments of the side file of the survey library @p survey (Preparation::surveyExtraPath, the
    fragments past the SEARCH_FRAGMENTS the survey library holds) to @p lib: each precursor keeps its own fragments
    first, then come its side-file fragments in file order.

    The precursor IDs of @p lib are the precursor numbers of the side file (as in a survey library); side-file fragments
    of other precursors are skipped. The added fragments get transition IDs from 2^50 on, in file order, and the
    annotation of their type, ordinal and charge. The library's own fragments keep their annotation (UINT32_MAX if
    the library has none).

    The side file is read twice (count, then fill), so that the fragments are in one allocation of their final size.

    @throws Exception::InvalidValue if a precursor ID is not a precursor number, or if the side file changes between
            the two reads; std::invalid_argument if a precursor ID is not a number
  */
  void addSurveyExtraFragments(AnalysisLibrary& lib, const std::string& survey);

  struct FastaLibraryPaths
  {
    std::string candidates;   ///< Survey library: every pair, top surveyFragments() predicted fragments (may be absent with K = 0).
    std::string survey;       ///< Survey statistics TSV (empty without prefilter).
    std::string library;      ///< Final library (N fragments), empty with survey_only.
    std::string search;       ///< Final search library (top 6), empty with survey_only.
    std::string runs_key;     ///< Size and mtime of every run file in the survey key (empty without survey).
  };

  /**
    @brief Build (or reuse from FastaLibraryOptions::cache_dir) the fixed library of a FASTA for @p runs.

    1. With K > 0 (or survey_only), the candidates parquet file contains candidates with PeptDeep RT (and 1/K0) and survey fragments.
       With K = 0 the survey library is not needed: the final library is written from the candidates directly (an
       existing survey library with a matching key is reused instead; both routes keep the same pairs).
    2. With K > 0, the survey TSV contains per-pair largest search co-elution of target and decoy over all runs
       (RunAnalysis::survey with @p run_options, calibration restricted to the panel pairs).
    3. The final library parquet and final search-library parquet contain predicted MS2 for the selected pairs.
    Each file has a .key next to it (inputs, settings, model and OpenMS versions); a file whose key matches is reused.
  */
  FastaLibraryPaths buildFastaLibrary(const FastaLibraryOptions& options, const std::vector<std::string>& runs,
                                      const RunOptions& run_options, const std::function<void(const std::string&)>& log = {});

  /**
    @brief Check that @p runs still have the size and mtime that buildFastaLibrary keyed in FastaLibraryPaths::runs_key.

    Call it just before the search reads the runs. A library selected by the survey of a replaced run must not search
    the replacement. Nothing is checked when @p paths has no runs_key (no survey).

    @throws Exception::InvalidValue if a run changed
  */
  void checkFastaRuns(const FastaLibraryOptions& options, const std::vector<std::string>& runs, const FastaLibraryPaths& paths);
}
