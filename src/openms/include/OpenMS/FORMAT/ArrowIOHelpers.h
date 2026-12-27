// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/config.h>
#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/FORMAT/MSExperimentArrowExport.h>  // for ParquetWriteConfig

#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <unordered_set>
#include <vector>

// Forward declarations
namespace arrow
{
  class Array;
  class KeyValueMetadata;
  class Schema;
  class Table;
}

namespace OpenMS
{
class ConsensusMap;
class DataValue;
class MetaInfoInterface;
namespace MS1LabelState { struct Keys; }

/**
  @brief Public helpers for writing and concatenating Arrow tables to Parquet files

  TOPP tools link against libOpenMS (which exports these helpers) but not directly
  against Arrow/Parquet. These wrappers keep all Arrow/Parquet API calls inside
  libOpenMS so downstream binaries don't need to import Arrow symbols.

  @ingroup FileIO
*/
namespace ArrowIOHelpers
{
  /**
    @brief Generate a lowercase hyphenated RFC 4122 version-4 UUID string

    Used by QPX Parquet exporters when attaching file metadata.

    @return UUID string, e.g. "550e8400-e29b-41d4-a716-446655440000"
  */
  OPENMS_DLLAPI std::string generateUuidV4();

  /**
    @brief Number of rows in an Arrow table, or 0 when it is null.

    Exists so that a TOPP tool can ask "did this table come out empty?" without calling an
    Arrow member function itself. Arrow is deliberately confined to libOpenMS' implementation
    (see the note on ParquetTableComparator), and on Windows its symbols are @c dllimport, so a
    tool that calls @c arrow::Table::num_rows() directly fails to link there while building
    fine on Linux.

    @param[in] table the table to measure; may be null
    @return the row count, or 0 for a null table
  */
  OPENMS_DLLAPI Size tableRowCount(const std::shared_ptr<arrow::Table>& table);

  /**
    @brief Write an Arrow table to a Parquet file

    @param[in] table The Arrow table to write (must not be null)
    @param[in] filename Output file path
    @param[in] config Parquet writer configuration (compression, row group size, ...)
    @return true on success, false on error (errors are logged)
  */
  OPENMS_DLLAPI bool writeTableToParquet(
    const std::shared_ptr<arrow::Table>& table,
    const std::string& filename,
    const ParquetWriteConfig& config = ParquetWriteConfig{});

  /**
    @brief One column for withColumns(), built without Arrow types

    Only the vector of the column's @c type is used; it holds one entry per row. Any column can have null rows.
  */
  struct OPENMS_DLLAPI ParquetColumn
  {
    /// An entry of a SCORE_LIST row: the struct of the QPX @c additional_scores (QPXPSMSchema::additionalScoresType())
    struct Score
    {
      std::string name;
      double value = 0.0;
      std::optional<bool> higher_better; ///< none: unknown (null)
    };
    /// int8, int16, int32, int64, bool, float32, float64, utf8, binary, list<float32>, list<int32>, list<int64>,
    /// list<utf8>, the list of QPX @c additional_scores structs, or a list of structs of the fields @c struct_fields
    enum class Type { INT16, INT64, UTF8, FLOAT_LIST, UTF8_LIST, SCORE_LIST, INT32, BOOL, DOUBLE, STRUCT_LIST, FLOAT, INT32_LIST,
                      INT8, INT64_LIST, BINARY };
    /// A field of the struct of a STRUCT_LIST column: of type UTF8, INT32, BOOL, FLOAT (float32, from a double
    /// value), DOUBLE, or STRUCT_LIST (a list of structs of its own @c fields)
    struct StructField
    {
      StructField() = default;
      StructField(std::string field_name, Type field_type, bool field_nullable = true, std::vector<StructField> struct_fields = {}) :
        name(std::move(field_name)), type(field_type), nullable(field_nullable), fields(std::move(struct_fields)) {}
      std::string name;
      Type type = Type::UTF8;
      bool nullable = true;
      std::vector<StructField> fields; ///< STRUCT_LIST: the fields of its struct
    };
    struct StructValue;
    /// An entry of a STRUCT_LIST: one value per field
    using StructEntry = std::vector<StructValue>;
    /// The value of a field of a STRUCT_LIST entry, of the field's type: none (null), a string (UTF8), an integer
    /// (INT32), a bool (BOOL), a double (DOUBLE, FLOAT), or the entries of a nested list (STRUCT_LIST)
    struct OPENMS_DLLAPI StructValue
    {
      std::variant<std::monostate, std::string, Int32, bool, double, std::vector<StructEntry>> value;
      StructValue() = default; ///< null
      StructValue(std::string v) : value(std::move(v)) {}
      StructValue(const char* v) : value(std::string(v)) {} ///< (not a bool)
      StructValue(Int32 v) : value(v) {}
      StructValue(bool v) : value(v) {}
      StructValue(double v) : value(v) {}
      StructValue(std::vector<StructEntry> v) : value(std::move(v)) {}
      template <typename T> StructValue(const std::optional<T>& v) { if (v) { *this = StructValue(*v); } }
    };
    std::string name;
    Type type = Type::INT64;
    /// false: the field is non-null (a null row is then an error)
    bool nullable = true;
    std::vector<Int64> int64_values;                              ///< INT8, INT16 and INT32 (narrowed, range-checked), INT64, BOOL (0: false)
    std::vector<double> double_values;                            ///< DOUBLE, FLOAT (narrowed)
    std::vector<std::string> utf8_values;                         ///< UTF8, BINARY (the bytes)
    std::vector<std::vector<float>> float_lists;                  ///< FLOAT_LIST
    std::vector<std::vector<Int32>> int32_lists;                  ///< INT32_LIST
    std::vector<std::vector<Int64>> int64_lists;                  ///< INT64_LIST
    std::vector<std::vector<std::string>> utf8_lists;             ///< UTF8_LIST
    std::vector<std::vector<Score>> score_lists;                  ///< SCORE_LIST
    std::vector<StructField> struct_fields;                       ///< STRUCT_LIST: the fields of its struct
    std::vector<std::vector<StructEntry>> struct_lists;           ///< STRUCT_LIST: per row its entries
    std::vector<bool> null_rows;                                  ///< true marks a null row (empty: no null row)
  };

  /**
    @brief The table with @p columns added: a column of the name of an existing one replaces it (in its place), any
    other is appended. The schema metadata of @p table is kept.

    For callers outside libOpenMS that cannot use Arrow themselves (TOPP tools), e.g. to add optional columns to a QPX
    view before writing it.

    @param[in] table The table (must not be null)
    @param[in] columns The columns, each with one entry per row of @p table
    @return the new table, or null on an Arrow error (logged)
    @throws Exception::IllegalArgument if a column has another number of rows than @p table
  */
  OPENMS_DLLAPI std::shared_ptr<arrow::Table> withColumns(
    const std::shared_ptr<arrow::Table>& table,
    const std::vector<ParquetColumn>& columns);

  /**
    @brief A table of @p columns (in their order, without schema metadata), for callers outside libOpenMS that cannot
    use Arrow themselves (TOPP tools), e.g. a QPX metadata view (run, provenance)

    @param[in] columns The columns, each with @p rows entries
    @param[in] rows The number of rows
    @param[in] threads The columns are built in parallel on this number of threads (OpenMP)
    @return the table, or null on an Arrow error, e.g. a UTF8 value that is not valid UTF-8 (logged)
    @throws Exception::IllegalArgument if a column has another number of rows
  */
  OPENMS_DLLAPI std::shared_ptr<arrow::Table> tableOfColumns(
    const std::vector<ParquetColumn>& columns,
    Size rows,
    int threads = 1);

  /**
    @brief A table with the fields of @p schema (in their order), then the other @p columns (in their order), without
    schema metadata, for callers outside libOpenMS that cannot use Arrow themselves (TOPP tools), e.g. a QPX view with
    the columns a producer has and nulls for the others

    A field of @p schema with a column of its name is that column (the nullability of the column, which can differ from
    the field's). A field without a column is null in all rows (the field of @p schema).

    @param[in] schema The fields (e.g. QPXFeatureSchema::schema(); must not be null)
    @param[in] columns The columns, each with @p rows entries, each name once
    @param[in] rows The number of rows
    @param[in] threads The columns are built in parallel on this number of threads (OpenMP)
    @return the table, or null on an Arrow error, e.g. a UTF8 value that is not valid UTF-8 (logged)
    @throws Exception::IllegalArgument if a column has another number of rows, a name is twice in @p columns, a
            non-nullable field of @p schema has no column, or a column has another type than its field (apart from the
            nullability of nested fields)
  */
  OPENMS_DLLAPI std::shared_ptr<arrow::Table> tableOfColumns(
    const std::shared_ptr<arrow::Schema>& schema,
    const std::vector<ParquetColumn>& columns,
    Size rows,
    int threads = 1);

  /**
    @brief Schema key-value metadata of @p keys (in their order), e.g. the footer of a ParquetTableStream of a file
    that is not a QPX view (for a QPX view use qpxFileMetadata())
  */
  OPENMS_DLLAPI std::shared_ptr<const arrow::KeyValueMetadata> keyValueMetadata(
    const std::vector<std::pair<std::string, std::string>>& keys);

  /**
    @brief Concatenate a vector of Arrow tables and write the result to a Parquet file

    All tables must share the same schema. An empty input vector is a no-op
    (returns true without writing).

    @param[in] tables Vector of Arrow tables to concatenate (must share schema)
    @param[in] filename Output file path
    @param[in] config Parquet writer configuration
    @param[in] metadata Schema key-value metadata for the merged file. Concatenation
               otherwise inherits the first input's metadata, i.e. that table's identity;
               pass a fresh one (see qpxFileMetadata()) so the merged file is its own.
               @c nullptr keeps whatever the concatenation produced.
    @return true on success (or if @p tables is empty), false on error
  */
  OPENMS_DLLAPI bool concatenateAndWriteToParquet(
    const std::vector<std::shared_ptr<arrow::Table>>& tables,
    const std::string& filename,
    const ParquetWriteConfig& config = ParquetWriteConfig{},
    const std::shared_ptr<const arrow::KeyValueMetadata>& metadata = nullptr);

  /**
    @brief The QPX value validation of writeTableToParquet() alone (QPXValueValidation of the view the table's
    @c file_type metadata names; a table without QPX metadata passes)

    For a table that is written more than once (a run's own file and the merged file of a single run): validated
    here once, with @c config.threads, then written with @c config.validated set. A refused table is logged as by
    the write.

    @param[in] table The table (must not be null)
    @param[in] filename The file it is for (in the log)
    @param[in] config @c qpx_extra_columns and @c threads
    @param[in] metadata The footer the table is written with (concatenateAndWriteToParquet()): it names the view
               (@c file_type); a table built by an exporter carries none itself, so without it nothing is checked
    @return true if the table may be written
  */
  OPENMS_DLLAPI bool validateQPXTable(
    const std::shared_ptr<arrow::Table>& table,
    const std::string& filename,
    const ParquetWriteConfig& config = ParquetWriteConfig{},
    const std::shared_ptr<const arrow::KeyValueMetadata>& metadata = nullptr);

  /**
    @brief A Parquet file written table by table: the merged QPX psm file of a multi-file search, appended run by run
    while the next run is searched

    append() opens the file at the first table, with that table's schema and @p metadata as its footer (built once,
    e.g. by qpxFileMetadata()), and writes the rows of every table into the row groups writeTableToParquet() would cut
    for the concatenation of the tables (@c row_group_size rows per group, a group continued across tables), the
    columns of a group encoded in parallel (as writeTableToParquet() with threads > 1, on a pool of the stream whose
    size follows the threads of each append()). The later tables must have the schema of the first (metadata aside).
    A QPX table (the @p metadata names the view) is validated per table by one QPXValueValidation, which keeps the
    primary keys of the tables before: a key twice across tables is refused as it is in the concatenated table.
    close() adds @p keys to the footer (keys known only after the last table, e.g. @c scan_format) and ends the
    file. A failed append() or close() removes the file, logged; the stream is then done (failed()). Without an
    append(), close() writes nothing (append a table without rows for a file without rows). The destructor removes an
    unfinished file. One thread at a time. With @c config.validated, no table is validated.
  */
  class OPENMS_DLLAPI ParquetTableStream
  {
  public:
    /// The file, the writer configuration (@c threads: of the validation and encoding until an append() says otherwise)
    /// and the footer (the schema metadata of the first table is replaced by it; null: the first table's own)
    ParquetTableStream(std::string filename, const ParquetWriteConfig& config,
                       std::shared_ptr<const arrow::KeyValueMetadata> metadata);
    ~ParquetTableStream();
    ParquetTableStream(const ParquetTableStream&) = delete;
    ParquetTableStream& operator=(const ParquetTableStream&) = delete;

    /// Appends the rows of @p table (validated, encoded with @p threads; 0: the threads of the configuration).
    /// False (logged) if refused, null, or the write failed (also by an exception, caught here): the file is removed,
    /// the stream has failed.
    bool append(const std::shared_ptr<arrow::Table>& table, int threads = 0);
    /// Ends the file with @p keys added to its footer. False (logged) if that failed (file removed, stream failed).
    bool close(const std::map<std::string, std::string>& keys = {});
    /// Ends the current row group: the rows of the next append() start a new one. For a caller that bounds the
    /// memory of a row group itself (e.g. by the bytes of its binary values) and sets a large @c row_group_size.
    void endRowGroup();
    /// Ends an unfinished stream as failed and removes its file (nothing after close())
    void abandon();
    /// The rows appended so far
    Size rows() const;
    /// A write was refused or failed (the file is gone)
    bool failed() const;
    /// The file is written (close() succeeded)
    bool closed() const;
    /// The file
    const std::string& filename() const;

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
  };

  /**
    @brief The values of one column of a row group, read by ParquetColumnReader without Arrow types

    The reverse of a ParquetColumn, with all strings of the column in one buffer: a reader can take a
    @c std::string_view of each string without a copy per value.
  */
  struct OPENMS_DLLAPI ParquetColumnValues
  {
    std::string name;
    ParquetColumn::Type type = ParquetColumn::Type::INT64;
    std::vector<Int64> int64_values;   ///< INT8, INT16, INT32, INT64, BOOL (0: false): one per row (0 for a null row)
    std::vector<double> double_values; ///< FLOAT, DOUBLE: one per row (0 for a null row)
    std::string bytes;                 ///< UTF8, BINARY, UTF8_LIST: the bytes of all strings, one after the other
    /// UTF8, BINARY, UTF8_LIST: string i is bytes[string_offsets[i], string_offsets[i + 1]) (one entry more than
    /// strings). UTF8 and BINARY have one string per row (empty for a null row).
    std::vector<Int64> string_offsets;
    /// UTF8_LIST: row r has the strings [list_offsets[r], list_offsets[r + 1]) (one entry more than rows, no string
    /// for a null row, an empty string for a null element)
    std::vector<Int64> list_offsets;
    std::vector<bool> null_rows;       ///< true marks a null row (empty: no null row)

    /// Whether row @p row is null
    bool isNull(Size row) const { return !null_rows.empty() && null_rows[row]; }
    /// String @p i (a row of UTF8 or BINARY, an element of UTF8_LIST)
    std::string_view string(Size i) const
    {
      return std::string_view(bytes).substr(static_cast<Size>(string_offsets[i]),
                                            static_cast<Size>(string_offsets[i + 1] - string_offsets[i]));
    }
  };

  /**
    @brief The columns of a Parquet file, read row group by row group without Arrow types, for callers outside
    libOpenMS that cannot use Arrow themselves (TOPP tools): the reverse of tableOfColumns() and ParquetTableStream

    Reads columns of type INT8, INT16, INT32, INT64, BOOL, FLOAT, DOUBLE, UTF8, BINARY and UTF8_LIST. A file can
    have columns of other types: fields() shows them without a type, and readRowGroup() does not read them.
  */
  class OPENMS_DLLAPI ParquetColumnReader
  {
  public:
    /// A column of the file
    struct Field
    {
      std::string name;
      std::optional<ParquetColumn::Type> type; ///< none: a type readRowGroup() does not read
      bool nullable = true;
    };

    /// Opens @p filename. With @p threads, Arrow decodes the columns of a row group on its threads (faster, but each
    /// thread keeps its own memory).
    /// @throws Exception::FileNotFound if the file does not exist
    /// @throws Exception::FileNotReadable if it is not a readable Parquet file
    explicit ParquetColumnReader(const std::string& filename, bool threads = false);
    /// Closes the file and gives the unused memory of Arrow's pool back to the system
    ~ParquetColumnReader();
    ParquetColumnReader(const ParquetColumnReader&) = delete;
    ParquetColumnReader& operator=(const ParquetColumnReader&) = delete;

    /// The key-value metadata of the file's schema
    std::map<std::string, std::string> metadata() const;
    /// The columns of the file, in their order
    const std::vector<Field>& fields() const;
    /// The position of the column @p name in fields(), or none
    std::optional<Size> fieldIndex(const std::string& name) const;
    /// The number of row groups
    Size rowGroups() const;
    /// The number of rows (of all row groups)
    Size rows() const;

    /**
      @brief The values of the columns @p columns (positions in fields()) in row group @p group, in the order of
      @p columns

      @throws Exception::IndexOverflow if @p group or a column is out of range
      @throws Exception::IllegalArgument if a column has a type this reader does not read
      @throws Exception::FileNotReadable if the row group cannot be read
    */
    std::vector<ParquetColumnValues> readRowGroup(Size group, const std::vector<Size>& columns) const;

    /**
      @brief The values of the columns @p columns in row group @p group as readRowGroup(group, columns), but in batches of
      at most @p batch_rows rows in row order: @p batch is called with each

      Only one batch is decoded and copied at a time, and the file is read through a buffer of fixed size, so the
      memory does not grow with the size of the row group. @p batch can call readRowGroup(group, columns) of this
      reader, but not this batched readRowGroup().

      @throws Exception::IndexOverflow if @p group or a column is out of range
      @throws Exception::IllegalArgument if a column has a type this reader does not read, @p batch_rows is 0, or
              @p batch calls this function of the same reader
      @throws Exception::FileNotReadable if the row group cannot be read
    */
    void readRowGroup(Size group, const std::vector<Size>& columns, Size batch_rows,
                      const std::function<void(std::vector<ParquetColumnValues>&)>& batch) const;

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
  };

  // ---------------------------------------------------------------------------
  // QPX file metadata
  // ---------------------------------------------------------------------------

  /**
    @brief Build the canonical QPX file-level key-value metadata

    Writes the keys defined by the QPX serialization spec: @c qpx_version,
    @c file_type, @c creator, @c software_provider, @c creation_date (ISO 8601),
    @c compression_format and @c uuid, plus any @p extra keys.

    Build this <b>once per output file</b> and reuse the returned object for both the
    writer schema and every batch — each call mints a fresh @c uuid and
    @c creation_date, so calling it per batch would produce mismatched schemas.

    For a known @p file_type it also stamps @c primary_key and @c identity_composite, the
    declaration a reader needs to re-derive the view's opaque row ids (see QPXIdentity). Done
    here rather than per exporter so that a producer cannot emit ids without saying what they
    were derived from.

    @param[in] file_type QPX view token: @c "psm_file", @c "feature_file" or @c "pg_file"
    @param[in] config Write configuration; supplies @c compression_format and further keys (@c qpx_metadata, which
               @p extra overrides for a key both have)
    @param[in] extra Additional keys, e.g. <tt>{{"scan_format", "scan"}}</tt>. An @c identity_composite replaces
               the generated value in place (a producer that supplies its own ids). Another key of the ones above
               must have the generated value. The other keys follow the keys above.
    @return The metadata, or @c nullptr if @p config selects a compression QPX does not
            define (LZ4) or @p extra gives another value for a generated key than @c identity_composite (e.g. a
            @c file_type of another view). Callers must treat @c nullptr as a write failure.
  */
  OPENMS_DLLAPI std::shared_ptr<const arrow::KeyValueMetadata> qpxFileMetadata(
    const std::string& file_type,
    const ParquetWriteConfig& config = ParquetWriteConfig{},
    const std::map<std::string, std::string>& extra = {});

  /**
    @brief Classify a spectrum native ID into a QPX @c scan_format token

    @param[in] native_id A spectrum native ID (e.g. <tt>controllerType=0 ... scan=1234</tt>)
    @return @c "index" for @c index= IDs, @c "nativeId" for IDs of several numbers (Bruker timsTOF, Waters, SCIEX; see
            qpxScanComponents()), @c "scan" for other recognized native IDs,
            or @c "" when the convention cannot be determined.

    @see qpxScanFormat(const std::vector<std::string>&)
  */
  OPENMS_DLLAPI std::string qpxScanFormat(const std::string& native_id);

  /**
    @brief Derive a single QPX @c scan_format token for a set of native IDs

    Unrecognized IDs are ignored. Returns @c "" when no ID is recognized, or when the
    inputs disagree — mixed conventions are reported once via the log rather than
    guessed at, so an ambiguous export omits @c scan_format instead of mislabeling it.
  */
  OPENMS_DLLAPI std::string qpxScanFormat(const std::vector<std::string>& native_ids);

  /// qpxScanFormat(native_ids) checking the IDs in @p threads ranges in parallel (OpenMP; 1: serial): the same result
  /// and the same warning (the first pair of conventions in ID order)
  OPENMS_DLLAPI std::string qpxScanFormat(const std::vector<std::string>& native_ids, int threads);

  /**
    @brief Reduce an MS run path to the QPX @c run_file_name form

    QPX defines @c run_file_name as the raw data file name *without* extension, and uses it
    as a primary-key component in the psm, feature and pg views (and to join them against
    @c run.parquet). The full name with extension belongs in @c run.file_name.

    @param[in] ms_run_path Source path, e.g. <tt>/data/proj/S1_Frontal_1.mzML</tt>
    @return The stem, e.g. <tt>S1_Frontal_1</tt>; empty input yields an empty result.
  */
  OPENMS_DLLAPI std::string qpxRunFileName(const std::string& ms_run_path);

  /**
    @brief The QPX @c scan column value for one spectrum reference

    QPX stores @c scan as a list of integer components. OpenMS derives it from the spectrum's
    native ID, whose format is auto-detected: all numbers of an ID made of several <tt>key=number</tt> terms, in their
    order (<tt>frame=120 scan=475 precursor=3</tt> gives 120, 475, 3), and the scan number or index of the others,
    including Thermo's <tt>controllerType=0 controllerNumber=1 scan=N</tt>.

    Shared by the psm and feature views on purpose. @c scan is part of both views'
    identity composites, so the id linking a PSM to its feature is only reproducible while both
    extract the same number from the same reference -- two verbatim copies of this would be one
    edit away from a collection whose cross-references silently stop resolving.

    @param[in] spectrum_reference Native ID, e.g. <tt>controllerType=0 controllerNumber=1 scan=2075</tt>
    @return The components, in order; empty when the reference is empty or carries no
            recognizable scan number (which is a legitimate value, e.g. for an unidentified
            feature)
  */
  OPENMS_DLLAPI std::vector<Int32> qpxScanComponents(const std::string& spectrum_reference);

  /// The scan number (or index) alone, for columns that hold one number per spectrum: 475 for
  /// <tt>frame=120 scan=475 precursor=3</tt>. Nothing if @p spectrum_reference has none.
  OPENMS_DLLAPI std::optional<Int32> scanNumber(const std::string& spectrum_reference);

  /**
    @brief MetaInfo indices qpxPsmRunFileName() consults, resolved once

    Construct one per export, outside the row loop. Resolving a metavalue key by name takes the
    MetaInfoRegistry's @c omp @c critical lock, which is why the exporters resolve every key they
    use up front rather than per row.
  */
  struct OPENMS_DLLAPI QPXRunFileNameKeys
  {
    /// Resolve the keys against the current registry
    QPXRunFileNameKeys();
    /// Index of @c reference_file_name, or @c UInt(-1) when it is not registered
    UInt reference_file_name;
    /// Index of @c run_file_name, or @c UInt(-1) when it is not registered
    UInt run_file_name;
  };

  /**
    @brief The QPX @c run_file_name the psm view writes for one identification and hit

    Prefers a per-hit or per-identification file reference over the identification run's
    resolved path, then reduces it with qpxRunFileName().

    Shared with the feature view for the same reason as qpxScanComponents(): the feature view
    has to reproduce this exactly to decide which of its rows a given PSM belongs to.

    The metavalue keys are passed as pre-resolved MetaInfoRegistry indices rather than looked up
    by name: MetaInfoRegistry::getIndex() takes an @c omp @c critical lock, and this runs once per
    row inside the exporters' parallel batch build, where a per-row lock would serialize it.
    Resolve them once outside the row loop with QPXRunFileNameKeys.

    @param[in] hit The PSM's hit; consulted for @c reference_file_name / @c run_file_name
    @param[in] identification The PSM; consulted for @c reference_file_name
    @param[in] resolved_run_file Fallback path from IdentifierMSRunMapper::getPrimaryMSRunPath()
    @param[in] keys Pre-resolved metavalue indices
    @return The bare run name, or empty when no source could be resolved at all
  */
  OPENMS_DLLAPI std::string qpxPsmRunFileName(const MetaInfoInterface& hit,
                                              const MetaInfoInterface& identification,
                                              const std::string& resolved_run_file,
                                              const QPXRunFileNameKeys& keys);

  /**
    @brief Warn once per export about source files that collapse onto one @c run_file_name

    QPX defines the column as the file name without path or extension, so two distinct paths
    sharing a stem (@c /a/run1.mzML and @c /b/run1.mzML) become indistinguishable as a join
    and partition key. Same-named files in different directories are a legitimate layout and
    the origin is known -- only the spec's representation cannot express it -- so this warns
    rather than failing, matching the policy the PSM exporter already applies.

    @param[in] context Caller name for the log line
    @param[in] ms_run_paths Source paths participating in one QPX collection
    @return true if every distinct path yields a distinct run name
  */
  OPENMS_DLLAPI bool qpxWarnOnRunNameCollisions(
    const std::string& context,
    const std::vector<std::string>& ms_run_paths);


  /**
    @brief QPX @c intensities[].label for a ConsensusMap column header

    The label is a join key: QPX matches @c intensities[].label against the unnested
    @c run.samples[].label of @c run.parquet (docs/spec/views.md), so it must be a
    canonical channel token, not a channel index or a file name.

    Isobaric channels resolve to the reporter name prefixed by the method family, using OpenMS'
    own channel names — @c "TMT126", @c "TMT131" (TMT10-plex channel 10), @c "ITRAQ114".
    Label-free maps resolve to @c "LFQ". Recognizable SILAC modification labels resolve by mass
    class; callers that have a whole ConsensusMap should prefer qpxIntensityLabels(), which can
    distinguish a two-plex second channel (heavy by role) from a three-plex medium channel.

    @param[in] column_label ConsensusMap::ColumnHeader::label. IsobaricChannelExtractor
               writes @c "&lt;methodname&gt;_&lt;channelname&gt;" (e.g. @c "tmt10plex_126");
               ProteomicsLFQ writes @c "label-free".
    @param[in] channel_name The header's @c channel_name meta value (e.g. @c "126"); when it is
               absent from an isobaric header, the validated @c column_label suffix is used.
    @return The label, or @c "" when the isobaric method, non-isobaric vocabulary token, or
            SILAC role cannot be identified — writing a guessed token into a join key is worse
            than writing none, so callers must handle the empty result.
  */
  OPENMS_DLLAPI std::string qpxIntensityLabel(
    const std::string& column_label,
    const std::string& channel_name);

  /**
    @brief Derive canonical QPX intensity labels for every ConsensusMap column

    Unlike the scalar overload, this sees all columns of one source run. It recognizes the
    FeatureFinderMultiplex SILAC shapes and maps them to the active SDRF/QPX vocabulary:
    @c "SILAC light" / @c "SILAC heavy" for two-plex and
    @c "SILAC light" / @c "SILAC medium" / @c "SILAC heavy" for three-plex. The mapping is by
    channel role, so a two-plex @c Arg6 channel is correctly called heavy even though the same
    modification is the medium channel in the standard three-plex.

    @param[in] cmap ConsensusMap whose column headers are labelled
    @return Map index to canonical label. An unrepresentable header maps to @c "" and is logged;
            exporters must refuse it.
  */
  OPENMS_DLLAPI std::map<std::uint64_t, std::string> qpxIntensityLabels(
    const ConsensusMap& cmap);

  /**
    @brief Test whether a string is in the canonical SDRF/QPX intensity-label vocabulary

    Covers every isobaric method supported by OpenMS plus the QPX LFQ, SILAC, mTRAQ, and dimethyl
    plex labels. Intended for write-time value validation, after producer-specific labels have
    been normalized.

    @param[in] label Candidate label
    @return true if @p label is a canonical QPX channel token
  */
  OPENMS_DLLAPI bool qpxIsCanonicalIntensityLabel(const std::string& label);

  /**
    @brief The meta values of an identification that QPX carries as @c cv_params

    QPX reserves @c cv_params, a list of {cv_name, cv_value} pairs, on the feature and psm views for
    annotations outside the fixed schema. OpenMS uses it for the label state of an MS1-labeled
    identification, i.e. the MS1LabelState meta values @c MS1Label:labeled_sequence, @c MS1Label:removed_labels and
    @c MS1Label:channel that MS1LabeledWorkflow records on the PeptideHit.

    Only these keys are exported, so identifications without a label state (label-free, isobaric)
    keep a null @c cv_params, as before.

    @param[in] hit The PeptideHit (or any MetaInfoInterface) to read the keys from
    @return (cv_name, cv_value) pairs in the order above, only for the keys present; empty if none is
  */
  OPENMS_DLLAPI std::vector<std::pair<std::string, std::string>> qpxCvParams(const MetaInfoInterface& hit);

  /// qpxCvParams() with the registry indices resolved once (MS1LabelState::Keys), for a loop over many hits
  OPENMS_DLLAPI std::vector<std::pair<std::string, std::string>> qpxCvParams(const MetaInfoInterface& hit,
                                                                              const MS1LabelState::Keys& keys);

  // ---------------------------------------------------------------------------
  // Read helpers
  // ---------------------------------------------------------------------------

  /**
    @brief Fetch a named column from a table, combining chunks if needed

    Returns nullptr if the column is missing or contains no chunks. When
    @p required is true, missing columns are logged as errors. @p context (e.g. the calling
    class) prefixes the log messages.
  */
  OPENMS_DLLAPI std::shared_ptr<arrow::Array> getColumn(
    const std::shared_ptr<arrow::Table>& table,
    const std::string& name,
    bool required,
    const char* context);

  /// getColumn() with "ArrowIOHelpers" as the log context
  OPENMS_DLLAPI std::shared_ptr<arrow::Array> getColumn(
    const std::shared_ptr<arrow::Table>& table,
    const std::string& name,
    bool required = true);

  /// Read a string at @p row, or "" if null/out-of-bounds
  OPENMS_DLLAPI std::string getStringValue(
    const std::shared_ptr<arrow::Array>& array,
    int64_t row);

  /// Read a double at @p row, or @p default_val if null
  OPENMS_DLLAPI double getDoubleValue(
    const std::shared_ptr<arrow::Array>& array,
    int64_t row,
    double default_val = 0.0);

  /// Read a float at @p row, or @p default_val if null
  OPENMS_DLLAPI float getFloatValue(
    const std::shared_ptr<arrow::Array>& array,
    int64_t row,
    float default_val = 0.0f);

  /// Read an int32 at @p row, or @p default_val if null
  OPENMS_DLLAPI int32_t getInt32Value(
    const std::shared_ptr<arrow::Array>& array,
    int64_t row,
    int32_t default_val = 0);

  /// Read an int64 at @p row, or @p default_val if null
  OPENMS_DLLAPI int64_t getInt64Value(
    const std::shared_ptr<arrow::Array>& array,
    int64_t row,
    int64_t default_val = 0);

  /// Read a bool at @p row, or @p default_val if null
  OPENMS_DLLAPI bool getBoolValue(
    const std::shared_ptr<arrow::Array>& array,
    int64_t row,
    bool default_val = false);

  /// Whether @p array is null at @p row (or unset)
  OPENMS_DLLAPI bool isNull(
    const std::shared_ptr<arrow::Array>& array,
    int64_t row);

  /**
    @brief The text a metavalue is written as in a list<struct{name,value,value_type}> column

    The same as DataValue::toString(), except for doubles (also in lists): they are written in their shortest
    form that reads back as the same double, so that readMetaValues() restores them exactly. DataValue::toString()
    rounds values between 0.01 and 10000 to 15 decimals, which loses the last digits of e.g. 1.2345678901234567.
  */
  OPENMS_DLLAPI std::string metaValueString(const DataValue& value);

  /**
    @brief Read metavalues from a list<struct{name,value,value_type}> column

    Decodes typed entries (int, double/float, *_list, string) and assigns
    them to @p target. Keys in @p excluded_keys are skipped.
  */
  OPENMS_DLLAPI void readMetaValues(
    const std::shared_ptr<arrow::Array>& array,
    int64_t row,
    MetaInfoInterface& target,
    const std::unordered_set<std::string>& excluded_keys = {});
}

} // namespace OpenMS
