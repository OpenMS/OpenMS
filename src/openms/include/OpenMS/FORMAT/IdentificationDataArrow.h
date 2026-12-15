// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------
#pragma once

#include <OpenMS/FORMAT/IdentificationDataFile.h>
#include <OpenMS/METADATA/ID/IdentificationData.h>
#include <map>
#include <memory>

struct ArrowArrayStream;

namespace arrow
{
class RecordBatchReader;
class Table;
} // namespace arrow

namespace OpenMS
{
/**
  @brief Bulk access to the matches of an IdentificationData as an Arrow table, and edits as patches

  matchTable() returns one row per match with the columns of matches.parquet in a native bundle
  (IdentificationDataFile): match_id, query_id, the molecule, evidence, annotation and metadata columns, one
  typed column per frequent scalar metadata value (meta_<name>), one score column per score definition
  (score_q_value, ...), and run_uuid last (a dictionary-encoded string). Runs follow each other, and the
  matches of a run follow their queries. The schema metadata describes the table: "openms:score_definitions",
  "openms:metadata_columns" (the descriptors of the meta_ columns) and "openms:metadata_descriptors" (those
  that the metadata column refers to by index; JSON, as in the manifest of a bundle), "openms:primary_score"
  (index or null) and "openms:revisions" (JSON object: run UUID -> Run::getRevision()). A projection
  (IdentificationDataFile::Projection) selects columns; only those are built. Without the metadata column, the table
  has no meta_ columns, and "openms:metadata_columns" and "openms:metadata_descriptors" are empty lists.

  applyPatch() edits matches from a table keyed by run_uuid and match_id: score columns (named as in
  matchTable(); null removes a supplementary value) and target_decoy. The patch is read batch by batch (a table chunk
  by chunk): the keys and values of each row are checked, and its edits are made in a copy of its run. The copies are
  swapped in after the last batch, so all edits are applied, or none (also if a later batch is invalid). A patch can add
  score definitions (PatchOptions::add_scores) to fill new columns, e.g. after rescoring, and can require the
  revisions of the runs it was computed from (PatchOptions::expected_revisions; not checked by default, since
  tables rebuilt elsewhere, e.g. by pandas or polars, lose the schema metadata of matchTable()).

  Applying a patch replaces the data of the patched runs, like other structural edits: references to their queries
  and matches are invalidated, and score views bound before are rejected (see IdentificationData::ScoreView). The
  runs themselves stay in place. Queries, the molecules of matches and their other fields are not patched.

  matchStream() reads the same table from a native bundle without loading it, as a stream of record batches, and
  filter() writes the subset of a bundle with the matches of a table of keys (e.g. matches selected from that stream
  by a query engine such as DuckDB or polars), or keeps those matches of an in-memory dataset.
  @ingroup FileIO
*/
class OPENMS_DLLAPI IdentificationDataArrow
{
public:
  struct OPENMS_DLLAPI PatchOptions
  {
    /// Score definitions added to every run of the score schema (runs with score definitions or matches,
    /// not sequence catalogs) before the patch is applied; definitions that already exist are reused.
    std::vector<IdentificationData::ScoreDefinition> add_scores;
    /// Revision (Run::getRevision()) that a run must still have, by run UUID; runs not listed are not checked.
    std::map<std::string, UInt64> expected_revisions;
  };
  struct OPENMS_DLLAPI PatchResult
  {
    Size rows = 0;                     ///< Matches edited (one per patch row)
    std::vector<std::string> columns;  ///< Patched columns, in patch order
    std::vector<std::string> added;    ///< Score columns added by PatchOptions::add_scores
  };

  /// One row per match, with the columns of matches.parquet (see the class description).
  static std::shared_ptr<arrow::Table> matchTable(const IdentificationData& data);
  /// Only the columns of @p projection (the key columns match_id, query_id and run_uuid always), in the order of the
  /// full table; the other columns are not built.
  /// @throw Exception::InvalidValue for a score ID of the projection that is not in the score schema
  static std::shared_ptr<arrow::Table> matchTable(const IdentificationData& data, const IdentificationDataFile::Projection& projection);
  /// The names of the score columns of matchTable() and of patches (e.g. score_q_value), in the order of
  /// IdentificationData::getScoreDefinitions(); the score ID of a projection is the index of its column here.
  static std::vector<std::string> scoreColumns(const IdentificationData& data);

  /**
    @brief The matches of a native bundle (IdentificationDataFile) as a stream of record batches, read batch by batch.

    The batches have the columns of matchTable(), selected by ScanOptions::projection, and hold the matches of the runs
    of ScanOptions::runs (every run if empty) in stored order, at most ScanOptions::buffering.batch_rows rows each (fewer
    for large rows, see IdentificationDataFile::Options::batch_bytes). The schema metadata is that of matchTable(), but
    without "openms:revisions" (stored runs have no revision); "openms:metadata_descriptors" lists the descriptors of the
    selected runs. If the projection leaves out the metadata column (the only column that refers to them),
    "openms:metadata_descriptors" and "openms:metadata_columns" are empty lists, as for matchTable(). The
    dictionary of run_uuid lists the UUIDs of the selected runs.

    The manifest is checked first. The tables are checked as they are read: their schema, the run that owns the rows,
    the match and query IDs (unique match IDs with ScanOptions::validate_unique_ids) and the primary score. Unlike
    IdentificationDataFile::scan(), the matches are not checked against the queries of their run. A table error
    ends the stream: RecordBatchReader::ReadNext() returns it.

    The tables are opened as they are read. At the end of the stream, after an error and on RecordBatchReader::Close(),
    the reader closes them, so that the bundle can be removed or replaced while the reader is kept.

    @throw Exception::InvalidValue for an invalid manifest, run selection or projection
  */
  static std::shared_ptr<arrow::RecordBatchReader> matchStream(const std::string& path, const IdentificationDataFile::ScanOptions& options);
  /// The same as an Arrow C stream (e.g. for another Arrow runtime such as pyarrow, polars or DuckDB), exported into
  /// @p out; the consumer releases it.
  /// @throw Exception::ConversionError if the stream cannot be exported
  static void matchStream(const std::string& path, const IdentificationDataFile::ScanOptions& options, ::ArrowArrayStream* out);

  /**
    @brief Writes the subset of a native bundle with the matches listed in @p keys, like IdentificationDataFile::filter().

    @p keys has the columns run_uuid (string or dictionary-encoded) and match_id (integer), e.g. rows of matchStream()
    or matchTable() selected by a query engine; other columns are ignored. Queries keep their selected match only if it
    is kept; queries without kept matches are dropped unless @p keep_empty_queries. Inference results are kept or
    dropped as @p inference_policy says. The keys use memory, not the matches of the bundle.

    @throw Exception::InvalidParameter if a key names an unknown run or match, or appears more than once; the
    destination is unchanged then.
  */
  static void filter(const std::string& input, const std::string& output, const arrow::Table& keys,
                     IdentificationData::InferencePolicy inference_policy);
  static void filter(const std::string& input, const std::string& output, const arrow::Table& keys,
                     IdentificationData::InferencePolicy inference_policy, bool keep_empty_queries, const IdentificationDataFile::Options& options);
  /// The same for a stream of record batches; the keys are read first.
  static void filter(const std::string& input, const std::string& output, arrow::RecordBatchReader& keys,
                     IdentificationData::InferencePolicy inference_policy, bool keep_empty_queries, const IdentificationDataFile::Options& options);
  /// The same for an Arrow C stream, which is consumed (not its storage), also when the keys are rejected.
  /// @throw Exception::ConversionError if the stream is already consumed or cannot be read
  static void filter(const std::string& input, const std::string& output, ::ArrowArrayStream* keys,
                     IdentificationData::InferencePolicy inference_policy, bool keep_empty_queries, const IdentificationDataFile::Options& options);
  /// Keeps the matches of an in-memory dataset that are listed in @p keys (as above) and removes the others, like
  /// IdentificationData::retainMatches(). @throw Exception::InvalidParameter if a key names an unknown run or match, or
  /// appears more than once; nothing changes then.
  static void filter(IdentificationData& data, const arrow::Table& keys, IdentificationData::InferencePolicy inference_policy,
                     bool keep_empty_queries = false);
  static void filter(IdentificationData& data, arrow::RecordBatchReader& keys, IdentificationData::InferencePolicy inference_policy,
                     bool keep_empty_queries = false);
  /// The same for an Arrow C stream, which is consumed (not its storage), also when the keys are rejected.
  /// @throw Exception::ConversionError if the stream is already consumed or cannot be read
  static void filter(IdentificationData& data, ::ArrowArrayStream* keys, IdentificationData::InferencePolicy inference_policy,
                     bool keep_empty_queries = false);

  /// @throw Exception::InvalidParameter for an invalid patch (unknown column, run, match or a repeated key; a value
  /// that is not finite; a missing primary score; a target_decoy out of range; a changed revision). Nothing changes then.
  static PatchResult applyPatch(IdentificationData& data, const arrow::Table& patch);
  static PatchResult applyPatch(IdentificationData& data, const arrow::Table& patch, const PatchOptions& options);
  /// The same for a stream of record batches (e.g. from the Arrow C stream interface), read batch by batch: only the
  /// current batch of the patch is held. Keys are unique across batches.
  static PatchResult applyPatch(IdentificationData& data, arrow::RecordBatchReader& patch, const PatchOptions& options);
  /// The same for an Arrow C stream (e.g. from another Arrow runtime such as pyarrow, pandas or polars). The stream is
  /// consumed (not its storage), also when the patch is rejected.
  /// @throw Exception::ConversionError if the stream is already consumed or cannot be read
  static PatchResult applyPatch(IdentificationData& data, ::ArrowArrayStream* patch, const PatchOptions& options);
};
} // namespace OpenMS
