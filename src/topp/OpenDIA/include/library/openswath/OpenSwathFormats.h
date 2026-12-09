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
    writes from the same TSV, as that writer and reader do: canonical decimal IDs (source precursor IDs as TRAML IDs),
    detecting fragments only, per precursor the precursor m/z of its first transition and the decoy flag of its first
    detecting transition, the first character of the fragment type, the sorted proteins of the peptide (modified
    sequence), no peptides without proteins. The fragment order is the PQP reader's: up to @p stable_order_limit
    fragments its ORDER BY (library RT NULL first). Above it the reader has no ORDER BY, and SQLite returns a
    TargetedFileConverter PQP by modified sequence, precursor ID and transition ID (non-peptide compounds last), so that
    order is used. Gene names are not kept (readGeneAnnotations reads them from a PQP only).
    @param[in] tsv The OpenSWATH TSV library.
    @param[in] stable_order_limit The PQP reader's ORDER BY limit (a parameter for tests only).
    @param[out] gene_precursors If not null, the number of precursors with a gene name other than NA (not kept).
  */
  Library readTSVLibrary(const std::string& tsv, std::size_t stable_order_limit = PQP_STABLE_ORDER_LIMIT, std::size_t* gene_precursors = nullptr);

  /// Reader version stored with the Parquet copies of TSV libraries. Change it when readTSVLibrary returns something else.
  inline constexpr const char* TSV_READER_VERSION = "tsv-3";

  /**
    @brief The OpenDIA Parquet library for the OpenSWATH TSV @p tsv, with the copy contract of the PQP (readAnyLibrary).

    The copy is \<tsv\>.opendia.parquet next to the TSV, or \<fallback_dir\>/tsv.\<hash of the resolved TSV path\>.opendia.parquet
    if that directory is not writable (TSVs with the same file name do not share it, and the name is short for any TSV
    name). A copy is used only while it is current (isCurrentParquetCopy: the size and modification time of the TSV,
    TSV_READER_VERSION, a readable footer).
    Otherwise the TSV is read and the copy is written again (atomically, as writeParquetLibrary). @p log receives one line
    per decision.
    @param[in] tsv The OpenSWATH TSV library.
    @param[in] fallback_dir A writable directory (the output directory).
    @param[in] log Log callback.
    @param[in] rebuild Write the copy again also if it is current (the caller could not read it).
    @return The path of the current Parquet copy.
    @throws Exception::FileNotWritable If no copy can be written.
  */
  std::string tsvParquetLibrary(const std::string& tsv, const std::string& fallback_dir, const std::function<void(const std::string&)>& log = {},
                                bool rebuild = false);

  /// The target assays of a library and the counts of its target and decoy precursors (readLibraryTargets).
  struct LibraryTargets
  {
    Preparation::Assays assays;
    std::size_t target_precursors = 0;
    std::size_t decoys_dropped = 0;
  };

  /**
    @brief The targets of the PQP or OpenSWATH TSV @p library as OpenDIA assay records (-library:decoys predict). A
    precursor with a decoy detecting transition is a decoy and is dropped. Of the other precursors only target
    transitions are kept (IPF libraries hold non-detecting decoy transitions on target precursors), and only proteins of
    targets. The targets are written to @p scratch_pqp and read back, so they get the canonical IDs and the numeric round
    trip of the PQP writer (a TSV gets the canonical IDs of TargetedFileConverter, the caller removes @p scratch_pqp).
    @param[in] library The input PQP or TSV.
    @param[in] scratch_pqp A temporary PQP path.
  */
  LibraryTargets readLibraryTargets(const std::string& library, const std::string& scratch_pqp);

  /**
    @brief Write @p assays as the PQP @p pqp (TransitionPQPFile).
    @param[in] assays The assays (moved from).
    @param[in] pqp The output PQP.
  */
  void writePQPAssays(Preparation::Assays&& assays, const std::string& pqp);
} // namespace OpenMS::OpenDIA
