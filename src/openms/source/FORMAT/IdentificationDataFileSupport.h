// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// $Maintainer: Timo Sachsenberg $
#pragma once

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/FORMAT/IdentificationDataFile.h>
#include <array>
#include <arrow/api.h>
#include <arrow/io/file.h>
#include <arrow/util/thread_pool.h>
#include <filesystem>
#include <limits>
#include <map>
#include <nlohmann/json.hpp>
#include <parquet/arrow/reader.h>
#include <parquet/arrow/writer.h>
#include <set>
#include <string>
#include <system_error>
#include <tuple>
#include <type_traits>

namespace OpenMS::Internal::IdentificationDataIO
{
using ID = IdentificationData;
using Json = nlohmann::ordered_json;
class WritePool;
class ReadPool;
class MetadataColumns;
struct Options : IdentificationDataFile::Options
{
  Options() = default;
  Options(const IdentificationDataFile::Options& options);
  // Shared across tables of one operation; declared first so readers/writers die first.
  std::shared_ptr<arrow::internal::ThreadPool> executor;
  std::shared_ptr<WritePool> output;
  std::shared_ptr<ReadPool> input;
  /// Owner of the rows written next to a shared table: a run UUID or an inference result identifier.
  std::string partition;
  /// Names of the score columns of the shared matches table, in score schema order.
  std::vector<std::string> score_columns;
  /// Typed metadata columns of the shared queries and matches tables.
  std::shared_ptr<const MetadataColumns> query_metadata, match_metadata;
};
[[noreturn]] void invalid(const std::string& message);
/// Inline: called for every appended value, and almost always with an OK status.
inline void check(const arrow::Status& status)
{
  if (! status.ok()) [[unlikely]] invalid(status.ToString());
}
template<class T>
T value(arrow::Result<T> result)
{
  if (! result.ok()) invalid(result.status().ToString());
  return std::move(result).ValueOrDie();
}
/// JSON numeric conversions otherwise silently narrow or accept fractional values.
template<class T>
T integer(const Json& input)
{
  static_assert(std::is_integral_v<T>);
  if (input.is_number_unsigned())
  {
    const auto v = input.get<uint64_t>();
    if (v > static_cast<uint64_t>(std::numeric_limits<T>::max())) invalid("Integer outside the declared range");
    return static_cast<T>(v);
  }
  if (input.is_number_integer())
  {
    const auto v = input.get<int64_t>();
    if constexpr (std::is_unsigned_v<T>)
    {
      if (v < 0 || static_cast<uint64_t>(v) > std::numeric_limits<T>::max()) invalid("Integer outside the declared range");
    }
    else if (v < std::numeric_limits<T>::min() || v > std::numeric_limits<T>::max())
      invalid("Integer outside the declared range");
    return static_cast<T>(v);
  }
  invalid("Expected an integer, not a floating-point or other JSON value");
}
void validateText(const std::string& text);
/// Validates every string and object key of @p json as UTF-8. Iterative, so nesting depth cannot exhaust the stack.
void validateJsonText(const Json& json);
void validateOptions(const IdentificationDataFile::Options& options);
std::filesystem::path tablePath(const std::filesystem::path& root, const std::string& relative);

/// The files of a native bundle (all in its directory)
extern const std::set<std::string> BUNDLE_FILES;
/// Renames, retrying briefly: on Windows a scanner or indexer may still hold a handle.
std::error_code renameWithRetry(const std::filesystem::path& from, const std::filesystem::path& to);
/**
  Deletes the @p files of @p previous, a bundle that was moved aside when the new one at @p current was published.
  Other entries, e.g. notes a user keeps beside the tables, are moved into @p current. What cannot be moved stays in
  @p previous, which is then kept and named in a warning.
*/
void discardPreviousBundle(const std::filesystem::path& previous, const std::filesystem::path& current, const std::set<std::string>& files);

template<class B, class T>
void append(arrow::ArrayBuilder& builder, const T& item)
{ check(static_cast<B&>(builder).Append(item)); }
void appendText(arrow::ArrayBuilder& builder, const std::string& text);
/// Run UUIDs and other keys are dictionary-encoded strings (one dictionary entry per distinct key).
std::shared_ptr<arrow::DataType> keyType();
/// A plain string or a dictionary of strings with any index width, as other writers may produce.
bool isKeyType(const arrow::DataType& type);
void appendKey(arrow::ArrayBuilder& builder, const std::string& key);
/// Column that records the owner of each row in a shared table: run_uuid (queries, matches, parents)
/// or inference_identifier (inputs, proteins, groups).
std::string partitionColumn(const std::string& table);
template<class A>
typename A::value_type number(const arrow::Array& array, int64_t row)
{
  if (array.IsNull(row)) invalid("Unexpected null in required column");
  return static_cast<const A&>(array).Value(row);
}
/// Text of a string or dictionary-encoded string column.
std::string text(const arrow::Array& array, int64_t row);
template<class A>
std::optional<typename A::value_type> optionalNumber(const arrow::Array& array, int64_t row)
{
  if (array.IsNull(row)) return std::nullopt;
  return number<A>(array, row);
}

// Descriptor ID identifies name, DataValue type and unit; row cells hold typed values only.
class Dictionary
{
public:
  UInt32 add(UInt registry_index, const DataValue& item);
  UInt32 find(UInt registry_index, const DataValue& item) const;
  void collect(const MetaInfoInterface& metadata);
  Json toJson() const;
  void load(const Json& descriptors);
  struct Descriptor
  {
    std::string name;
    DataValue::DataType type;
    DataValue::UnitType unit_type;
    Int32 unit;
    UInt registry_index = 0;
  };
  /// A checked descriptor of a manifest, without registering its name (registry_index stays 0).
  static Descriptor parse(const Json& descriptor);
  static Json toJson(const Descriptor& descriptor);
  const Descriptor& at(UInt32 index) const;
  /// The descriptor with this name, value type and unit, if any.
  const Descriptor* find(const std::string& name, DataValue::DataType type, DataValue::UnitType unit_type, Int32 unit) const;

private:
  using Key = std::tuple<UInt, unsigned, unsigned, Int32>;
  std::map<Key, UInt32> ids_;
  std::vector<Descriptor> values_;
};
std::shared_ptr<arrow::DataType> metadataType();
/// Returns the payload bytes of the appended entries, as metadataBytes() counts them.
Size appendMetadata(arrow::ArrayBuilder& builder, const MetaInfoInterface& metadata, const Dictionary& dictionary);

/**
  Frequent scalar metadata of the queries or the matches of a dataset, stored in typed columns (as scores are):
  one column per descriptor (name, string/integer/floating-point type and unit) that at least a tenth of the
  records have, at most 256 (the most frequent). Columns are named "meta_" plus the name as for score columns
  (scoreColumns(); "MS:1002252" -> meta_ms_1002252), ordered by name. A null cell: the record has no such value.
  Other entries stay in the generic metadata list column. The Dictionary of a run lists every descriptor of its
  values, typed or not, in the order of first occurrence: loading registers the names in that order, as before
  typed columns existed (the order of meta values follows the registry, e.g. that of idXML UserParams).
*/
class MetadataColumns
{
public:
  static constexpr Size npos = std::numeric_limits<Size>::max();
  /// Counts the entries of one record; choose() then selects the columns.
  void count(const MetaInfoInterface& metadata);
  void choose();
  Json toJson() const;
  /// Columns described by a manifest or table (toJson()), without registering their names (see resolve()).
  void load(const Json& columns);
  /// The columns with the registry indices of the descriptors of a run; values of a column whose descriptor the
  /// run does not list are rejected when read. Columns that are counted and chosen are resolved already.
  MetadataColumns resolve(const Dictionary& run) const;
  Size size() const
  { return columns_.size(); }
  const std::string& name(Size column) const
  { return columns_[column].name; }
  const Dictionary::Descriptor& descriptor(Size column) const
  { return columns_[column].descriptor; }
  /// The column of an entry, or npos if it stays in the generic list (only for resolved columns).
  Size find(UInt registry_index, const DataValue& value) const;
  /// Whether the descriptor of @p column has a registry index (see resolve()).
  bool resolved(Size column) const
  { return columns_[column].resolved; }
  /// Nullable typed fields, in column order.
  std::vector<std::shared_ptr<arrow::Field>> fields() const;

private:
  using Key = std::tuple<UInt, unsigned, unsigned, Int32>;
  struct Column
  {
    std::string name;
    Dictionary::Descriptor descriptor;
    bool resolved = false;
  };
  void index_();
  std::vector<Column> columns_;
  /// (key, column), sorted by key
  std::vector<std::pair<Key, Size>> index_entries_;
  std::map<Key, Size> counts_;
  Size records_ = 0;
};

/// Writes the metadata of records: typed columns (MetadataColumns) and the generic list, whose descriptors are
/// added to the dictionary of the run as they occur.
class MetadataWriter
{
public:
  /// @p typed: the builders of the columns of @p columns, in column order
  MetadataWriter(arrow::ArrayBuilder& list, std::vector<arrow::ArrayBuilder*> typed, const MetadataColumns& columns, Dictionary& dictionary);
  /// Appends the metadata of one record; returns its payload bytes, as metadataBytes() counts them.
  Size append(const MetaInfoInterface& metadata);
  Size typedColumns() const
  { return typed_.size(); }

private:
  arrow::ArrayBuilder* list_;
  std::vector<arrow::ArrayBuilder*> typed_;
  const MetadataColumns* columns_;
  Dictionary* dictionary_;
  std::vector<const DataValue*> slots_;
  /// Whether the descriptor of a typed column is in the dictionary already
  std::vector<char> listed_;
};

/// Reads the metadata of many rows: the child arrays are looked up once, not per row
/// (StructArray::field() loads a shared pointer atomically on every call).
class MetadataReader
{
public:
  MetadataReader() = default;
  /// @p typed: the arrays of the columns of @p columns, in column order (null: not read)
  explicit MetadataReader(const arrow::Array& list, std::vector<const arrow::Array*> typed = {}, const MetadataColumns* columns = nullptr);
  /// Adds the entries of @p row to @p metadata; returns their payload bytes, as metadataBytes() counts them.
  Size read(int64_t row, MetaInfoInterface& metadata, const Dictionary& dictionary) const;

private:
  const arrow::ListArray* list_ = nullptr;
  std::array<const arrow::Array*, 7> fields_ {};
  /// Items of the string, integer and floating-point list fields
  std::array<const arrow::Array*, 3> items_ {};
  std::vector<const arrow::Array*> typed_;
  const MetadataColumns* columns_ = nullptr;
};
void readMetadata(const arrow::Array& array, int64_t row, MetaInfoInterface& metadata, const Dictionary& dictionary);
/// Estimated payload: 32 bytes per entry (descriptor ID, offsets and validity) plus its strings and list items.
Size metadataBytes(const MetaInfoInterface& metadata);
Json metadataJson(const MetaInfoInterface& metadata);
void readMetadataJson(const Json& json, MetaInfoInterface& metadata);
Json scoreJson(const ID::ScoreDefinition& score);
ID::ScoreDefinition readScoreJson(const Json& json);
/// Column names for an ordered score schema: "score_" plus the definition name in lower case, with
/// every other character than ASCII letters and digits replaced by '_' (e.g. "q-value" -> score_q_value).
/// Definitions that share a name get their producer appended (score_pep_percolator), then a number.
std::vector<std::string> scoreColumns(const std::vector<ID::ScoreDefinition>& scores);

// Record builders are reused until either the byte target or row limit is reached.
class TableWriter
{
public:
  TableWriter(const std::filesystem::path& path, std::shared_ptr<arrow::Schema> schema, const Options& options);
  ~TableWriter();
  arrow::ArrayBuilder& column(Size index)
  { return delegate_ ? delegate_->column(index) : *builders_.at(index); }
  /// Number of columns of this (logical) table, without the partition column of a shared table.
  Size columns() const
  { return static_cast<Size>(schema_->num_fields()); }
  void finishRow(Size bytes);
  void close();
  Json reference() const;
  UInt64 rows() const
  { return total_; }

private:
  friend class WritePool;
  TableWriter* delegate_ = nullptr;
  std::string physical_path_;
  UInt64 start_ = 0;
  std::string partition_;
  bool logical_closed_ = false;
  void flush_();
  std::shared_ptr<arrow::Schema> schema_;
  Options options_;
  std::shared_ptr<arrow::io::FileOutputStream> sink_;
  std::unique_ptr<parquet::arrow::FileWriter> writer_;
  std::vector<std::unique_ptr<arrow::ArrayBuilder>> builders_;
  Size buffered_ = 0;
  Size bytes_ = 0;
  UInt64 total_ = 0;
};

// One physical writer per table, with small runs sharing row groups.
class WritePool
{
public:
  explicit WritePool(std::filesystem::path root): root_(std::move(root)) {}
  TableWriter& acquire(const std::filesystem::path& logical, const std::shared_ptr<arrow::Schema>& schema, const Options& options);
  void close();
private:
  std::filesystem::path root_;
  std::map<std::string, std::unique_ptr<TableWriter>> writers_;
};

// File handles and one projected row group per physical table are reused between slices.
class ReadPool
{
public:
  struct Entry
  {
    Entry() = default;
    Entry(const Entry&) = delete;
    Entry& operator=(const Entry&) = delete;
    /// Closes the file: Arrow reads on its own threads, whose finished tasks can hold the file a moment longer than
    /// the reader, and Windows refuses to remove or replace open files.
    ~Entry();
    std::shared_ptr<arrow::io::ReadableFile> source;
    std::shared_ptr<parquet::arrow::FileReader> reader;
    std::shared_ptr<arrow::Schema> schema;
    std::vector<UInt64> starts;
    int cached_group = -1;
    std::vector<int> cached_leaves;
    std::shared_ptr<arrow::Table> cached_table;
  };
  std::shared_ptr<Entry> open(const std::filesystem::path& path);
private:
  std::map<std::string, std::shared_ptr<Entry>> files_;
};
class TableReader
{
public:
  TableReader(const std::filesystem::path& root, const Json& reference,
              const std::shared_ptr<arrow::Schema>& expected, const Options& options,
              const std::vector<std::string>& columns = {});
  bool next();
  /// Advances to the next batch, skipping the remaining rows of the current one; false at the end of the slice.
  bool nextBatch();
  /// The current batch: the projected columns and the partition column, in the order of the table.
  const std::shared_ptr<arrow::RecordBatch>& currentBatch() const
  { return batch_; }
  const arrow::Array& column(const std::string& name) const;
  /// Index in the expected schema, independent of the physical projection order.
  const arrow::Array& column(Size index) const;
  bool hasColumn(Size index) const
  { return columns_.at(index) != nullptr; }
  /// Field @p field of the struct column @p index, or of the struct items of a list column, looked up once per batch.
  const arrow::Array& child(Size index, Size field) const
  { return *children_[index][field]; }
  /// Changes with every batch, so callers can bind further arrays (e.g. a MetadataReader) once per batch.
  UInt64 batch() const { return batch_count_; }
  int64_t row() const { return row_; }
  UInt64 rows() const { return total_rows_; }
  bool hasColumn(const std::string& name) const;
private:
  std::shared_ptr<ReadPool::Entry> entry_;
  std::vector<int> leaves_;
  std::vector<int> groups_;
  Size next_group_ = 0;
  Options options_;
  UInt64 start_ = 0, end_ = 0;
  std::string partition_;
  std::string id_column_;
  std::unique_ptr<arrow::TableBatchReader> batches_;
  std::shared_ptr<arrow::Table> table_;
  std::shared_ptr<arrow::RecordBatch> batch_;
  std::shared_ptr<arrow::Schema> expected_;
  std::vector<const arrow::Array*> columns_;
  std::vector<std::vector<const arrow::Array*>> children_;
  UInt64 batch_count_ = 0;
  void bindColumns_();
  int64_t row_ = -1;
  UInt64 total_rows_ = 0;
};

/// The metadata columns of a TableReader (a generic list column, then the typed columns of a MetadataColumns),
/// bound once per batch of the reader.
class BoundMetadata
{
public:
  explicit BoundMetadata(Size column, const MetadataColumns* typed = nullptr): column_(column), typed_(typed) {}
  /// Reads the metadata of the reader's row into @p metadata, if projected; returns its bytes (metadataBytes()).
  Size read(const TableReader& reader, MetaInfoInterface& metadata, const Dictionary& dictionary);

private:
  Size column_;
  const MetadataColumns* typed_;
  UInt64 batch_ = 0; // TableReader counts its batches from 1
  MetadataReader reader_;
};

// Configuration JSON excludes hits/groups. Per-record protein values are typed tables.
Json processingJson(const ProteinIdentification& processing);
ProteinIdentification readProcessingJson(const Json& json);
Json settingsJson(const IdentificationData::RunSettings& settings);
IdentificationData::RunSettings readSettingsJson(const Json& json);
Json writeInference(const std::filesystem::path& directory, const ID::InferenceResult& result, const Options& options);
ID::InferenceResult readInference(const std::filesystem::path& directory, const Json& descriptor, const Options& options);
void validateInferenceTables(const std::filesystem::path& directory, const Json& descriptor, const Options& options);
void validateDatabaseSequences(const std::filesystem::path& root, const Json& reference, Size databases, const Dictionary& dictionary, const Options& options);
Json writeDatabaseSequences(const std::filesystem::path& path, const std::vector<ID::DatabaseSequence>& sequences, Dictionary& dictionary, const Options& options);
std::vector<ID::DatabaseSequence> readDatabaseSequences(const std::filesystem::path& root, const Json& reference, const Dictionary& dictionary, const Options& options);

/// The matches of the selected runs of a bundle as record batches (IdentificationDataArrow::matchStream()).
/// Errors of the bundle are thrown here (manifest) or returned by ReadNext() (tables).
std::shared_ptr<arrow::RecordBatchReader> matchBatches(const std::string& path, const IdentificationDataFile::ScanOptions& options);
/// IdentificationDataFile::filter(), with @p check called after the subset is written and before it is published:
/// an exception from it leaves the destination unchanged.
void filterBundle(const std::string& input, const std::string& output, const IdentificationDataFile::MatchPredicate& keep,
                  ID::InferencePolicy policy, bool keep_empty_queries, const IdentificationDataFile::Options& options,
                  const std::function<void()>& check);
} // namespace OpenMS::Internal::IdentificationDataIO
