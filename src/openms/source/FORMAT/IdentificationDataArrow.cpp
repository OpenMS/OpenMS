// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------
#include "IdentificationDataMatchTable.h"

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/FORMAT/IdentificationDataArrow.h>
#include <arrow/c/abi.h>
#include <arrow/c/bridge.h>
#include <arrow/record_batch.h>
#include <arrow/table.h>
#include <algorithm>
#include <cmath>
#include <set>
#include <unordered_set>

namespace OpenMS
{
namespace
{
  namespace IO = Internal::IdentificationDataIO;
  using ID = IdentificationData;
  using Arrow = IdentificationDataArrow;

  /// @p input: what the keys belong to ("patch" or "filter")
  [[noreturn]] void invalidPatch(const std::string& message, const char* input = "patch")
  { throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, std::string("Identification data ") + input + ": " + message); }

  /// The reader of an Arrow C stream; importing moves the stream out of the caller's storage, and the reader releases it.
  std::shared_ptr<arrow::RecordBatchReader> importStream(::ArrowArrayStream* stream)
  {
    if (stream == nullptr || stream->release == nullptr)
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Expected an unconsumed Arrow C stream");
    auto reader = arrow::ImportRecordBatchReader(stream);
    if (! reader.ok())
      throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Failed to import Arrow stream: " + reader.status().ToString());
    return *reader;
  }

  /// Builds the selected columns of a schema; the writer interface of IO::writeMatch(), which skips the other columns.
  class BatchWriter
  {
  public:
    /// @p selected: indices of columns of @p schema
    BatchWriter(const arrow::Schema& schema, const std::vector<int>& selected): builders_(static_cast<Size>(schema.num_fields()))
    {
      for (int i : selected)
        builders_[i] = IO::value(arrow::MakeBuilder(schema.field(i)->type(), arrow::default_memory_pool()));
    }
    arrow::ArrayBuilder& column(Size index)
    { return *builders_[index]; }
    bool writes(Size index) const
    { return builders_[index] != nullptr; }
    Size columns() const
    { return builders_.size(); }
    void finishRow(Size)
    {}
    /// The selected columns, in schema order.
    std::vector<std::shared_ptr<arrow::Array>> finish()
    {
      std::vector<std::shared_ptr<arrow::Array>> arrays;
      for (const auto& builder : builders_)
        if (builder) arrays.push_back(IO::value(builder->Finish()));
      return arrays;
    }

  private:
    std::vector<std::unique_ptr<arrow::ArrayBuilder>> builders_;
  };

  bool isCatalog(const ID::Run& run)
  {
    const auto& settings = run.getSettings();
    return settings.metaValueExists("identification:catalog") && settings.getMetaValue("identification:catalog").toString() == "true";
  }
  /// Runs of the score schema: those with score definitions or matches, except sequence catalogs.
  bool scored(const ID::Run& run)
  { return ! isCatalog(run) && (! run.getScoreDefinitions().empty() || run.getNumberOfMatches() > 0); }

  /// A run UUID of a key column: a string (large, view) or a dictionary of strings.
  std::string keyText(const arrow::Array& array, int64_t row, const char* input = "patch")
  {
    if (array.IsNull(row)) invalidPatch("run_uuid must not be null", input);
    switch (array.type_id())
    {
      case arrow::Type::STRING:
        return static_cast<const arrow::StringArray&>(array).GetString(row);
      case arrow::Type::LARGE_STRING:
        return static_cast<const arrow::LargeStringArray&>(array).GetString(row);
      case arrow::Type::STRING_VIEW: // e.g. from polars
        return std::string(static_cast<const arrow::StringViewArray&>(array).GetView(row));
      case arrow::Type::DICTIONARY:
      {
        const auto& dictionary = static_cast<const arrow::DictionaryArray&>(array);
        return keyText(*dictionary.dictionary(), dictionary.GetValueIndex(row), input);
      }
      default:
        invalidPatch("run_uuid must be a string column", input);
    }
  }
  /// A non-negative integer of a key or value column.
  UInt64 unsignedValue(const arrow::Array& array, int64_t row, const std::string& column, const char* input = "patch")
  {
    if (array.IsNull(row)) invalidPatch(column + " must not be null", input);
    Int64 value = 0;
    switch (array.type_id())
    {
      case arrow::Type::UINT64:
        return static_cast<const arrow::UInt64Array&>(array).Value(row);
      case arrow::Type::UINT32:
        return static_cast<const arrow::UInt32Array&>(array).Value(row);
      case arrow::Type::UINT16:
        return static_cast<const arrow::UInt16Array&>(array).Value(row);
      case arrow::Type::UINT8:
        return static_cast<const arrow::UInt8Array&>(array).Value(row);
      case arrow::Type::INT64:
        value = static_cast<const arrow::Int64Array&>(array).Value(row);
        break;
      case arrow::Type::INT32:
        value = static_cast<const arrow::Int32Array&>(array).Value(row);
        break;
      case arrow::Type::INT16:
        value = static_cast<const arrow::Int16Array&>(array).Value(row);
        break;
      case arrow::Type::INT8:
        value = static_cast<const arrow::Int8Array&>(array).Value(row);
        break;
      default:
        invalidPatch(column + " must be an integer column", input);
    }
    if (value < 0) invalidPatch(column + " must not be negative", input);
    return static_cast<UInt64>(value);
  }
  /// A score value: null or NaN is a missing value.
  std::optional<double> scoreValue(const arrow::Array& array, int64_t row, const std::string& column)
  {
    if (array.IsNull(row)) return std::nullopt;
    double value = 0;
    switch (array.type_id())
    {
      case arrow::Type::DOUBLE:
        value = static_cast<const arrow::DoubleArray&>(array).Value(row);
        break;
      case arrow::Type::FLOAT:
        value = static_cast<const arrow::FloatArray&>(array).Value(row);
        break;
      default:
        invalidPatch("score column " + column + " must be a floating-point column");
    }
    if (std::isnan(value)) return std::nullopt;
    if (! std::isfinite(value)) invalidPatch("score column " + column + " has a value that is not finite");
    return value;
  }
} // namespace

std::shared_ptr<arrow::Table> IdentificationDataArrow::matchTable(const ID& data)
{ return matchTable(data, IdentificationDataFile::Projection {}); }

std::shared_ptr<arrow::Table> IdentificationDataArrow::matchTable(const ID& data, const IdentificationDataFile::Projection& projection)
{
  data.validate();
  const auto& definitions = data.getScoreDefinitions();
  const auto score_columns = IO::scoreColumns(definitions);
  // Frequent scalar metadata in typed columns, as in a bundle. One dictionary of metadata descriptors for the
  // whole table, which the generic metadata column refers to. Both only if the metadata is projected.
  IO::MetadataColumns layout;
  if (projection.metadata)
  {
    for (const auto& run : data.getRuns())
      for (const auto& source : run.getSources())
        for (const auto& query : source.identifications)
          for (const auto& match : query.getMatches())
            layout.count(match);
    layout.choose();
  }
  IO::Dictionary dictionary;
  const auto schema = IO::matchSchema(score_columns, layout);
  // The projection selects columns as IdentificationDataFile::scan() reads them; the keys always stay. Only these
  // columns are built.
  std::vector<int> selected;
  for (const auto& name : IO::projectedMatchColumns(projection, score_columns, layout))
    selected.push_back(schema->GetFieldIndex(name));
  BatchWriter writer(*schema, selected);
  std::optional<IO::MetadataWriter> metadata_writer;
  if (projection.metadata) metadata_writer.emplace(IO::matchMetadataWriter(writer, layout, dictionary));
  const Size first_score = IO::MATCH_FIXED_COLUMNS + layout.size();
  arrow::Int32Builder run_rows;
  arrow::StringBuilder run_uuids;
  IO::Json revisions = IO::Json::object();
  for (Size r = 0; r < data.getRuns().size(); ++r)
  {
    const auto& run = data.getRuns()[r];
    IO::check(run_uuids.Append(run.getUuid()));
    revisions[run.getUuid()] = run.getRevision();
    // The projected scores, by index
    std::vector<std::pair<UInt32, ID::ScoreView>> views;
    for (UInt32 i = 0; i < run.getScoreDefinitions().size(); ++i)
      if (writer.writes(first_score + i)) views.emplace_back(i, run.bindScore(run.getScoreId(i)));
    std::vector<std::optional<double>> scores(run.getScoreDefinitions().size());
    for (const auto& source : run.getSources())
      for (const auto& query : source.identifications)
        for (const auto& match : query.getMatches())
        {
          for (const auto& [i, view] : views)
            scores[i] = view(match);
          IO::writeMatch(writer, IO::MatchView {match.getId().value, query.getId().value, match.getData(), scores},
                         metadata_writer ? &*metadata_writer : nullptr);
          IO::check(run_rows.Append(static_cast<int32_t>(r)));
        }
  }
  auto columns = writer.finish();
  const auto run_uuid = IO::value(arrow::DictionaryArray::FromArrays(IO::keyType(), IO::value(run_rows.Finish()), IO::value(run_uuids.Finish())));
  IO::Json scores = IO::Json::array();
  for (const auto& definition : definitions)
    scores.push_back(IO::scoreJson(definition));
  IO::Json primary = nullptr;
  if (const auto definition = data.getPrimaryScoreDefinition())
    primary = static_cast<UInt64>(std::find(definitions.begin(), definitions.end(), *definition) - definitions.begin());
  const auto metadata = IO::matchTableMetadata(scores, dictionary.toJson(), layout.toJson(), primary, &revisions);
  std::vector<std::shared_ptr<arrow::Field>> fields;
  for (int i = 0; i < schema->num_fields(); ++i)
    if (writer.writes(i)) fields.push_back(schema->field(i));
  fields.push_back(arrow::field(IO::partitionColumn("matches"), IO::keyType(), false));
  columns.push_back(run_uuid);
  return arrow::Table::Make(arrow::schema(fields, metadata), columns, run_uuid->length());
}

std::vector<std::string> IdentificationDataArrow::scoreColumns(const ID& data)
{ return IO::scoreColumns(data.getScoreDefinitions()); }

std::shared_ptr<arrow::RecordBatchReader> IdentificationDataArrow::matchStream(const std::string& path, const IdentificationDataFile::ScanOptions& options)
{ return IO::matchBatches(path, options); }

void IdentificationDataArrow::matchStream(const std::string& path, const IdentificationDataFile::ScanOptions& options, ::ArrowArrayStream* out)
{
  if (out == nullptr) throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Expected storage for an Arrow C stream");
  const auto status = arrow::ExportRecordBatchReader(matchStream(path, options), out);
  if (! status.ok()) throw Exception::ConversionError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Failed to export Arrow stream: " + status.ToString());
}

void IdentificationDataArrow::filter(const std::string& input, const std::string& output, const arrow::Table& keys, ID::InferencePolicy inference_policy)
{ filter(input, output, keys, inference_policy, false, IdentificationDataFile::Options {}); }

void IdentificationDataArrow::filter(const std::string& input, const std::string& output, const arrow::Table& keys, ID::InferencePolicy inference_policy,
                                     bool keep_empty_queries, const IdentificationDataFile::Options& options)
{
  arrow::TableBatchReader reader(keys);
  filter(input, output, reader, inference_policy, keep_empty_queries, options);
}

void IdentificationDataArrow::filter(const std::string& input, const std::string& output, arrow::RecordBatchReader& keys, ID::InferencePolicy inference_policy,
                                     bool keep_empty_queries, const IdentificationDataFile::Options& options)
{
  const auto* context = "filter";
  // The match IDs to keep by run UUID; kept matches are removed, so the IDs that remain name no match.
  struct Selection
  {
    std::string identifier;
    std::unordered_set<UInt64> ids;
  };
  std::map<std::string, Selection> runs;
  for (const auto& run : IdentificationDataFile::inspect(input))
    runs[run.uuid].identifier = run.identifier;
  const auto& schema = *keys.schema();
  const int uuid_column = schema.GetFieldIndex(IO::partitionColumn("matches")), id_column = schema.GetFieldIndex("match_id");
  if (uuid_column < 0 || id_column < 0) invalidPatch("the keys need one run_uuid and one match_id column", context);
  // Batch by batch, so that only the keys stay in memory.
  while (true)
  {
    std::shared_ptr<arrow::RecordBatch> batch;
    IO::check(keys.ReadNext(&batch));
    if (! batch) break;
    for (int64_t row = 0; row < batch->num_rows(); ++row)
    {
      const auto uuid = keyText(*batch->column(uuid_column), row, context);
      const auto run = runs.find(uuid);
      if (run == runs.end()) invalidPatch("unknown run " + uuid, context);
      const auto match = unsignedValue(*batch->column(id_column), row, "match_id", context);
      if (! run->second.ids.insert(match).second)
        invalidPatch("match " + std::to_string(match) + " of run " + run->second.identifier + " appears more than once", context);
    }
  }
  IO::filterBundle(
    input, output,
    [&](const std::string& uuid, const IdentificationDataFile::MatchRecord& match) { return runs.at(uuid).ids.erase(match.match_id) > 0; },
    inference_policy, keep_empty_queries, options, [&] {
      for (const auto& [uuid, run] : runs)
        if (! run.ids.empty()) invalidPatch("run " + run.identifier + " has no match " + std::to_string(*run.ids.begin()), context);
    });
}

void IdentificationDataArrow::filter(const std::string& input, const std::string& output, ::ArrowArrayStream* keys, ID::InferencePolicy inference_policy,
                                     bool keep_empty_queries, const IdentificationDataFile::Options& options)
{ filter(input, output, *importStream(keys), inference_policy, keep_empty_queries, options); }

void IdentificationDataArrow::filter(ID& data, const arrow::Table& keys, ID::InferencePolicy inference_policy, bool keep_empty_queries)
{
  arrow::TableBatchReader reader(keys);
  filter(data, reader, inference_policy, keep_empty_queries);
}

void IdentificationDataArrow::filter(ID& data, arrow::RecordBatchReader& keys, ID::InferencePolicy inference_policy, bool keep_empty_queries)
{
  const auto* context = "filter";
  std::map<std::string, const ID::Run*> runs;
  for (const auto& run : data.getRuns())
    runs.emplace(run.getUuid(), &run);
  const auto schema = keys.schema();
  const int uuid_column = schema->GetFieldIndex(IO::partitionColumn("matches")), id_column = schema->GetFieldIndex("match_id");
  if (uuid_column < 0 || id_column < 0) invalidPatch("the keys need one run_uuid and one match_id column", context);
  std::set<ID::MatchReference> selected;
  while (true)
  {
    std::shared_ptr<arrow::RecordBatch> batch;
    IO::check(keys.ReadNext(&batch));
    if (! batch) break;
    for (int64_t row = 0; row < batch->num_rows(); ++row)
    {
      auto uuid = keyText(*batch->column(uuid_column), row, context);
      const auto run = runs.find(uuid);
      if (run == runs.end()) invalidPatch("unknown run " + uuid, context);
      const ID::MatchId match {unsignedValue(*batch->column(id_column), row, "match_id", context)};
      if (! run->second->findMatch(match)) invalidPatch("run " + run->second->getIdentifier() + " has no match " + std::to_string(match.value), context);
      if (! selected.insert({std::move(uuid), match}).second)
        invalidPatch("match " + std::to_string(match.value) + " of run " + run->second->getIdentifier() + " appears more than once", context);
    }
  }
  data.retainMatches(selected, inference_policy, keep_empty_queries);
}

void IdentificationDataArrow::filter(ID& data, ::ArrowArrayStream* keys, ID::InferencePolicy inference_policy, bool keep_empty_queries)
{ filter(data, *importStream(keys), inference_policy, keep_empty_queries); }

IdentificationDataArrow::PatchResult IdentificationDataArrow::applyPatch(ID& data, const arrow::Table& patch)
{ return applyPatch(data, patch, PatchOptions {}); }

IdentificationDataArrow::PatchResult IdentificationDataArrow::applyPatch(ID& data, const arrow::Table& patch, const PatchOptions& options)
{
  arrow::TableBatchReader reader(patch);
  return applyPatch(data, reader, options);
}

IdentificationDataArrow::PatchResult IdentificationDataArrow::applyPatch(ID& data, ::ArrowArrayStream* patch, const PatchOptions& options)
{ return applyPatch(data, *importStream(patch), options); }

IdentificationDataArrow::PatchResult IdentificationDataArrow::applyPatch(ID& data, arrow::RecordBatchReader& patch, const PatchOptions& options)
{
  for (const auto& run : data.getRuns())
    run.checkMutation_();
  data.validate();
  PatchResult result;
  // The score schema after the additions, and the names of its columns.
  auto definitions = data.getScoreDefinitions();
  std::vector<ID::ScoreDefinition> added;
  for (const auto& definition : options.add_scores)
  {
    if (definition.name.empty()) invalidPatch("an added score definition needs a name");
    if (std::find(definitions.begin(), definitions.end(), definition) != definitions.end()) continue;
    definitions.push_back(definition);
    added.push_back(definition);
  }
  if (! added.empty() && std::none_of(data.getRuns().begin(), data.getRuns().end(), scored))
    invalidPatch("there is no run to add score definitions to");
  const auto names = IO::scoreColumns(definitions);
  for (Size i = definitions.size() - added.size(); i < definitions.size(); ++i)
    result.added.push_back(names[i]);
  std::optional<UInt32> primary;
  if (const auto definition = data.getPrimaryScoreDefinition())
    primary = static_cast<UInt32>(std::find(definitions.begin(), definitions.end(), *definition) - definitions.begin());

  // Columns: the keys, score columns by name, target_decoy (the batches have the schema of the reader).
  const auto schema_pointer = patch.schema();
  const auto& schema = *schema_pointer;
  int uuid_column = -1, id_column = -1, target_decoy_column = -1;
  std::vector<std::pair<int, UInt32>> score_columns;
  std::set<std::string> seen_columns;
  for (int i = 0; i < schema.num_fields(); ++i)
  {
    const auto& name = schema.field(i)->name();
    if (! seen_columns.insert(name).second) invalidPatch("repeated column " + name);
    if (name == IO::partitionColumn("matches")) uuid_column = i;
    else if (name == "match_id")
      id_column = i;
    else if (name == "target_decoy")
      target_decoy_column = i;
    else
    {
      const auto found = std::find(names.begin(), names.end(), name);
      if (found == names.end())
        invalidPatch("unknown column " + name + "; a patch has the key columns run_uuid and match_id, score columns (" + ListUtils::concatenate(names, ", ")
                     + ") and target_decoy");
      score_columns.emplace_back(i, static_cast<UInt32>(found - names.begin()));
    }
    if (name != IO::partitionColumn("matches") && name != "match_id") result.columns.push_back(name);
  }
  if (uuid_column < 0 || id_column < 0) invalidPatch("a patch needs the key columns run_uuid and match_id");

  for (const auto& [uuid, revision] : options.expected_revisions)
  {
    const auto* run = data.findRunByUuid(uuid);
    if (! run) invalidPatch("expected revision of an unknown run " + uuid);
    if (run->getRevision() != revision)
      invalidPatch("run " + run->getIdentifier() + " changed since the patch was made (revision " + std::to_string(run->getRevision()) + ", expected "
                   + std::to_string(revision) + ")");
  }

  // Batch by batch, so that only one batch of the patch is held: the keys and values of each row are checked, then its
  // edits are made in a copy of its run. The copies are swapped in after the last batch, so an invalid row in any batch
  // changes nothing. If scores are added, every run of the score schema changes; a patch of keys only changes nothing.
  std::map<std::string, Size> runs;
  for (Size r = 0; r < data.getRuns().size(); ++r)
    runs.emplace(data.getRuns()[r].getUuid(), r);
  std::vector<std::set<UInt64>> keys(data.getRuns().size());
  std::map<Size, ID::Run> staged;
  if (! added.empty())
    for (Size r = 0; r < data.getRuns().size(); ++r)
      if (scored(data.getRuns()[r]))
      {
        auto& run = staged.emplace(r, data.getRuns()[r]).first->second;
        for (const auto& definition : added)
          run.addScore(definition);
      }
  const bool values = ! score_columns.empty() || target_decoy_column >= 0;
  std::vector<std::pair<UInt32, std::optional<double>>> scores; // of a row: score index in the schema, value
  while (true)
  {
    std::shared_ptr<arrow::RecordBatch> batch;
    IO::check(patch.ReadNext(&batch));
    if (! batch) break;
    for (int64_t row = 0; row < batch->num_rows(); ++row)
    {
      const auto uuid = keyText(*batch->column(uuid_column), row);
      const auto run = runs.find(uuid);
      if (run == runs.end()) invalidPatch("unknown run " + uuid);
      const auto& target = data.getRuns()[run->second];
      const ID::MatchId match {unsignedValue(*batch->column(id_column), row, "match_id")};
      if (! target.findMatch(match)) invalidPatch("run " + target.getIdentifier() + " has no match " + std::to_string(match.value));
      if (! keys[run->second].insert(match.value).second)
        invalidPatch("match " + std::to_string(match.value) + " of run " + target.getIdentifier() + " appears more than once");
      scores.clear();
      for (const auto& [column, score] : score_columns)
      {
        if (! scored(target)) invalidPatch("run " + target.getIdentifier() + " is a sequence catalog without scores");
        const auto value = scoreValue(*batch->column(column), row, names[score]);
        if (! value && primary == score) invalidPatch("the primary score " + names[score] + " cannot be removed");
        scores.emplace_back(score, value);
      }
      std::optional<ID::TargetDecoy> target_decoy;
      if (target_decoy_column >= 0)
      {
        const auto value = unsignedValue(*batch->column(target_decoy_column), row, "target_decoy");
        if (value > static_cast<UInt64>(ID::TargetDecoy::BOTH)) invalidPatch("target_decoy " + std::to_string(value) + " is out of range (0 unknown, 1 target, 2 decoy, 3 both)");
        target_decoy = static_cast<ID::TargetDecoy>(value);
      }
      ++result.rows;
      if (! values) continue;
      auto copy = staged.find(run->second);
      if (copy == staged.end()) copy = staged.emplace(run->second, target).first;
      auto& edited = copy->second;
      for (const auto& [score, value] : scores)
        edited.setScore(match, edited.getScoreId(score), value);
      if (target_decoy && edited.getMatch(match).target_decoy != *target_decoy)
      {
        auto payload = edited.getMatch(match).getData();
        payload.target_decoy = *target_decoy;
        edited.replaceMatch(match, payload);
      }
    }
  }
  for (const auto& [index, run] : staged)
    run.validate();
  // Commit: swapping run data cannot throw.
  for (auto& [index, run] : staged)
    data.findRunByUuid(run.getUuid())->swapData_(run);
  return result;
}
} // namespace OpenMS
