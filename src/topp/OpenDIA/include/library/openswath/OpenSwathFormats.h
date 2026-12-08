// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
// The OpenSWATH file-format boundary of OpenDIA (OpenSWATH TSV and the PQP reader/writer). Only library/openswath/ uses
// OpenSWATH code, and only TransitionTSVFile, TransitionPQPFile and OpenSwathLibraryIDNormalizer (no_openswath.cmake).
// This header exposes OpenDIA records only.
#pragma once

#include <library/Library.h>
#include <library/preparation/Assay.h>

#include <cstddef>
#include <functional>
#include <string>

namespace OpenMS::OpenDIA
{
  /**
    @brief Read an OpenSWATH TSV library into the Library that readLibrary returns for the PQP which TargetedFileConverter
    writes from the same TSV: canonical decimal IDs (source precursor IDs as TRAML IDs), detecting fragments only, the
    decoy flag of the first transition of a precursor, the PQP reader's fragment order. Up to @p stable_order_limit
    fragments that is its ORDER BY. Above it, readLibrary has no ORDER BY and SQLite returns a TargetedFileConverter PQP
    in TRANSITION.ID order (the canonical transition ID), so that order is used.
    @param[in] tsv The OpenSWATH TSV library.
    @param[in] stable_order_limit The PQP reader's ORDER BY limit (a parameter for tests only).
  */
  Library readTSVLibrary(const std::string& tsv, std::size_t stable_order_limit = PQP_STABLE_ORDER_LIMIT);

  /// Reader version stored with the Parquet copies of TSV libraries. Change it when readTSVLibrary returns something else.
  inline constexpr const char* TSV_READER_VERSION = "tsv-1";

  /**
    @brief The OpenDIA Parquet library for the OpenSWATH TSV @p tsv, with the copy contract of the PQP (readAnyLibrary).

    The copy is \<tsv\>.opendia.parquet next to the TSV, or \<fallback_dir\>/\<file name\>.opendia.parquet if that
    directory is not writable. A copy is used only while it is current (isCurrentParquetCopy: the size and modification
    time of the TSV, TSV_READER_VERSION, a readable footer). Otherwise the TSV is read and the copy is written again
    (atomically, as writeParquetLibrary). @p log receives one line per decision.
    @param[in] tsv The OpenSWATH TSV library.
    @param[in] fallback_dir A writable directory (the output directory).
    @param[in] log Log callback.
    @return The path of the current Parquet copy.
    @throws Exception::FileNotWritable If no copy can be written.
  */
  std::string tsvParquetLibrary(const std::string& tsv, const std::string& fallback_dir, const std::function<void(const std::string&)>& log = {});

  /// The target assays of a PQP and the counts of its target and decoy precursors (readPQPTargets).
  struct PQPTargets
  {
    Preparation::Assays assays;
    std::size_t target_precursors = 0;
    std::size_t decoys_dropped = 0;
  };

  /**
    @brief The targets of the PQP @p pqp (decoy precursors and their transitions dropped, only proteins of targets kept)
    as OpenDIA assay records. The targets are written to @p scratch_pqp and read back, so they get the canonical IDs and
    the numeric round trip of the PQP writer (the caller removes @p scratch_pqp).
    @param[in] pqp The input PQP.
    @param[in] scratch_pqp A temporary PQP path.
  */
  PQPTargets readPQPTargets(const std::string& pqp, const std::string& scratch_pqp);

  /**
    @brief Write @p assays as the PQP @p pqp (TransitionPQPFile).
    @param[in] assays The assays (moved from).
    @param[in] pqp The output PQP.
  */
  void writePQPAssays(Preparation::Assays&& assays, const std::string& pqp);
} // namespace OpenMS::OpenDIA
