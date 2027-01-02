// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// $Maintainer: Timo Sachsenberg $
#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/FORMAT/IdentificationDataArrow.h>
#include <arrow/api.h>
#include <arrow/c/abi.h>
#include <arrow/c/bridge.h>
#include <arrow/io/file.h>
#include <filesystem>
#include <parquet/arrow/reader.h>

using namespace OpenMS;
using ID = IdentificationData;
using Arrow = IdentificationDataArrow;

namespace
{
/// Two searches with the same score schema and a scoreless sequence catalog.
struct Fixture
{
  ID data;
  std::vector<ID::MatchId> a, b;
  Fixture()
  {
    ID::ScoreDefinition score;
    score.name = "score";
    ID::ScoreDefinition qvalue;
    qvalue.name = "q-value";
    qvalue.higher_better = false;
    for (const std::string name : {"A", "catalog", "B"})
    {
      auto& run = data.addRun(name);
      const bool catalog = name == "catalog";
      if (catalog)
      {
        ID::RunSettings settings;
        settings.setMetaValue("identification:catalog", "true");
        run.setSettings(settings);
      }
      else
      {
        run.setPrimaryScore(run.addScore(score));
        run.addScore(qvalue);
      }
      const auto source = run.addSource({});
      ID::Database database;
      database.path = "db.fasta";
      const auto db = run.addDatabase(database);
      for (Size i = 0; i < 3; ++i)
      {
        ID::Observation observation;
        observation.data_id = "scan=" + std::to_string(i);
        observation.rt = 10.0 * double(i);
        const auto query = run.addIdentification(source, observation);
        ID::MatchData match;
        match.representation = i == 1 ? "PEPTIDEK" : "PEPTIDER";
        match.charge = 2;
        match.target_decoy = i == 2 ? ID::TargetDecoy::DECOY : ID::TargetDecoy::TARGET;
        match.sequence_evidence = {{db, "P" + std::to_string(i), 3, 10, 'K', 'A'}};
        match.setMetaValue("rank", int(i));
        if (catalog) run.addMatch(query, match);
        else
        {
          const auto id = run.addMatch(query, match, {double(i), i == 0 ? std::nullopt : std::optional<double>(0.01 * double(i))});
          (name == "A" ? a : b).push_back(id);
        }
      }
    }
  }
  const ID::Run& run(const std::string& name) const
  { return data.getRun(name); }
};

std::shared_ptr<arrow::Array> finish(arrow::ArrayBuilder& builder)
{
  std::shared_ptr<arrow::Array> array;
  if (! builder.Finish(&array).ok()) throw std::runtime_error("cannot build test column");
  return array;
}
std::shared_ptr<arrow::Array> strings(const std::vector<std::string>& values)
{
  arrow::StringBuilder builder;
  for (const auto& value : values)
    (void) builder.Append(value);
  return finish(builder);
}
template<class Builder, class T>
std::shared_ptr<arrow::Array> numbers(const std::vector<std::optional<T>>& values)
{
  Builder builder;
  for (const auto& value : values)
    (void) (value ? builder.Append(*value) : builder.AppendNull());
  return finish(builder);
}
std::shared_ptr<arrow::Array> doubles(const std::vector<std::optional<double>>& values)
{ return numbers<arrow::DoubleBuilder>(values); }

/// A patch table: run_uuid and match_id keys, then the given columns.
std::shared_ptr<arrow::Table> patch(const std::vector<std::string>& runs, const std::vector<ID::MatchId>& matches,
                                    const std::vector<std::pair<std::string, std::shared_ptr<arrow::Array>>>& columns = {})
{
  std::vector<std::optional<UInt64>> ids;
  for (const auto& match : matches)
    ids.push_back(match.value);
  std::vector<std::shared_ptr<arrow::Field>> fields {arrow::field("run_uuid", arrow::utf8()), arrow::field("match_id", arrow::uint64())};
  std::vector<std::shared_ptr<arrow::Array>> arrays {strings(runs), numbers<arrow::UInt64Builder>(ids)};
  for (const auto& [name, array] : columns)
  {
    fields.push_back(arrow::field(name, array->type()));
    arrays.push_back(array);
  }
  return arrow::Table::Make(arrow::schema(fields), arrays);
}

/// The run UUIDs of a dictionary-encoded key column.
std::vector<std::string> keys(const arrow::ChunkedArray& column)
{
  std::vector<std::string> values;
  for (const auto& chunk : column.chunks())
  {
    const auto& encoded = static_cast<const arrow::DictionaryArray&>(*chunk);
    for (int64_t row = 0; row < encoded.length(); ++row)
      values.push_back(static_cast<const arrow::StringArray&>(*encoded.dictionary()).GetString(encoded.GetValueIndex(row)));
  }
  return values;
}
Arrow::PatchOptions adding(const ID::ScoreDefinition& definition)
{
  Arrow::PatchOptions options;
  options.add_scores = {definition};
  return options;
}
Arrow::PatchOptions expecting(const std::string& run, UInt64 revision)
{
  Arrow::PatchOptions options;
  options.expected_revisions[run] = revision;
  return options;
}
std::optional<double> score(const ID::Run& run, ID::MatchId match, UInt32 index)
{ return run.getScore(match, run.getScoreId(index)); }
/// A bundle of the fixture whose runs have generic metadata entries (lists) with different descriptors, so that
/// the descriptor indices of run B differ from those of a table of the whole dataset.
std::string storedFixture(Fixture& fixture)
{
  fixture.data.getRun("A").transformMatches([](ID::MatchData& match) { match.setMetaValue("labels", StringList {"x", "y"}); });
  fixture.data.getRun("B").transformMatches([](ID::MatchData& match) { match.setMetaValue("counts", IntList {1, 2}); });
  std::string path;
  NEW_TMP_FILE(path)
  IdentificationDataFile::store(path, fixture.data);
  return path;
}
} // namespace

START_TEST(IdentificationDataArrow, "$Id$")

START_SECTION((static std::shared_ptr<arrow::Table> matchTable(const IdentificationData&)))
{
  Fixture fixture;
  const auto table = Arrow::matchTable(fixture.data);
  TEST_EQUAL(table->num_rows(), 9)
  // The columns of matches.parquet in a bundle, with the same values (apart from the metadata column, whose
  // descriptor indices refer to the descriptors of the table instead of the bundle manifest).
  std::string path;
  NEW_TMP_FILE(path)
  IdentificationDataFile::store(path, fixture.data);
  std::shared_ptr<arrow::Table> stored;
  {
    auto source = arrow::io::ReadableFile::Open(path + "/matches.parquet").ValueOrDie();
    stored = parquet::arrow::OpenFile(source, arrow::default_memory_pool()).ValueOrDie()->ReadTable().ValueOrDie();
    // Arrow's reading threads can hold the file a moment longer, and Windows does not remove open files.
    TEST_TRUE(source->Close().ok())
  }
  std::filesystem::remove_all(path);
  TEST_EQUAL(table->num_columns(), stored->num_columns())
  for (int i = 0; i < table->num_columns(); ++i)
  {
    const auto& name = table->schema()->field(i)->name();
    TEST_EQUAL(name, stored->schema()->field(i)->name())
    TEST_TRUE(table->schema()->field(i)->type()->Equals(*stored->schema()->field(i)->type()))
    if (name == "run_uuid") TEST_TRUE(keys(*table->column(i)) == keys(*stored->column(i)))
    else if (name != "metadata")
      TEST_TRUE(table->column(i)->Equals(*stored->column(i)))
  }
  const std::vector<std::string> uuids {fixture.run("A").getUuid(), fixture.run("A").getUuid(), fixture.run("A").getUuid(),
                                        fixture.run("catalog").getUuid(), fixture.run("catalog").getUuid(), fixture.run("catalog").getUuid(),
                                        fixture.run("B").getUuid(), fixture.run("B").getUuid(), fixture.run("B").getUuid()};
  TEST_TRUE(keys(*table->GetColumnByName("run_uuid")) == uuids)
  const auto qvalues = std::static_pointer_cast<arrow::DoubleArray>(table->GetColumnByName("score_q_value")->chunk(0));
  TEST_TRUE(qvalues->IsNull(0))
  TEST_REAL_SIMILAR(qvalues->Value(2), 0.02)
  TEST_TRUE(qvalues->IsNull(4)) // the catalog has no scores

  // The schema metadata describes the score columns, the metadata descriptors and the revisions of the runs.
  // (JSON, as in the manifest of a bundle.)
  const auto& metadata = *table->schema()->metadata();
  const auto contains = [&](const std::string& key, const std::string& text) { return metadata.Get(key).ValueOrDie().find(text) != std::string::npos; };
  TEST_TRUE(contains("openms:score_definitions", "{\"name\":\"score\""))
  TEST_TRUE(contains("openms:score_definitions", "{\"name\":\"q-value\""))
  TEST_EQUAL(metadata.Get("openms:primary_score").ValueOrDie(), "0")
  // Frequent scalar metadata has typed columns, as in a bundle; the metadata column keeps the other entries.
  // The descriptors list every metadata descriptor, typed or not.
  TEST_TRUE(contains("openms:metadata_columns", "[{\"column\":\"meta_rank\",\"name\":\"rank\",\"type\":1"))
  TEST_TRUE(contains("openms:metadata_descriptors", "[{\"name\":\"rank\""))
  const auto ranks = std::static_pointer_cast<arrow::Int64Array>(table->GetColumnByName("meta_rank")->chunk(0));
  TEST_EQUAL(ranks->Value(2), 2)
  for (const auto& run : fixture.data.getRuns())
    TEST_TRUE(contains("openms:revisions", "\"" + run.getUuid() + "\":" + std::to_string(run.getRevision())))

  // An empty dataset has the fixed columns and no rows.
  const auto empty = Arrow::matchTable(ID {});
  TEST_EQUAL(empty->num_rows(), 0)
  TEST_EQUAL(empty->num_columns(), 15)
  TEST_EQUAL(empty->schema()->metadata()->Get("openms:primary_score").ValueOrDie(), "null")
}
END_SECTION

START_SECTION((static std::shared_ptr<arrow::Table> matchTable(const IdentificationData&, const IdentificationDataFile::Projection&)))
{
  Fixture fixture;
  IdentificationDataFile::Projection projection;
  projection.molecule = projection.evidence = projection.annotations = projection.metadata = projection.all_scores = false;
  projection.score_ids = {1};
  const auto table = Arrow::matchTable(fixture.data, projection);
  TEST_TRUE(table->schema()->field_names() == (std::vector<std::string> {"match_id", "query_id", "score_q_value", "run_uuid"}))
  TEST_EQUAL(table->num_rows(), 9)
  TEST_TRUE(table->schema()->metadata()->Contains("openms:revisions"))
  projection.score_ids = {2};
  TEST_EXCEPTION(Exception::InvalidValue, Arrow::matchTable(fixture.data, projection))

  // Only the projected columns are built: they are the columns of the full table that the projection selects, in the
  // order of the full table, with the same values. Without the metadata column, the table has no metadata columns
  // and describes none (as matchStream()); with it, the same descriptors as the full table.
  fixture.data.getRun("B").transformMatches([](ID::MatchData& match) { match.setMetaValue("counts", IntList {1, 2}); });
  const auto full = Arrow::matchTable(fixture.data);
  const auto& described = *full->schema()->metadata();
  TEST_EQUAL(described.Get("openms:metadata_descriptors").ValueOrDie().find("counts") != std::string::npos, true)
  const auto select = [&](const std::vector<std::string>& names) {
    std::vector<std::string> selected;
    for (const auto& name : full->schema()->field_names())
      if (name == "match_id" || name == "query_id" || name == "run_uuid" || std::find(names.begin(), names.end(), name) != names.end())
        selected.push_back(name);
    return selected;
  };
  const std::vector<std::string> molecule {"representation", "encoding", "charge", "calculated_mz", "target_decoy", "name", "formula", "identifiers", "adduct"};
  for (int group = 0; group < 6; ++group)
  {
    IdentificationDataFile::Projection only;
    only.molecule = group == 0;
    only.evidence = group == 1;
    only.annotations = group == 2;
    only.metadata = group == 3;
    only.all_scores = group == 4;
    if (group == 5) only.score_ids = {1, 0}; // in schema order
    const auto projected = Arrow::matchTable(fixture.data, only);
    std::vector<std::string> names;
    if (group == 0) names = molecule;
    else if (group == 1) names = {"sequence_evidence"};
    else if (group == 2) names = {"peak_annotations"};
    else if (group == 3) names = {"metadata", "meta_rank"};
    else names = {"score_score", "score_q_value"};
    TEST_TRUE(projected->schema()->field_names() == select(names))
    TEST_EQUAL(projected->num_rows(), 9)
    for (const auto& name : projected->schema()->field_names())
    {
      TEST_TRUE(projected->schema()->GetFieldByName(name)->Equals(*full->schema()->GetFieldByName(name)))
      TEST_TRUE(projected->GetColumnByName(name)->Equals(*full->GetColumnByName(name)))
    }
    const auto& metadata = *projected->schema()->metadata();
    for (const auto* key : {"openms:score_definitions", "openms:primary_score", "openms:revisions"})
      TEST_EQUAL(metadata.Get(key).ValueOrDie(), described.Get(key).ValueOrDie())
    for (const auto* key : {"openms:metadata_descriptors", "openms:metadata_columns"})
      TEST_EQUAL(metadata.Get(key).ValueOrDie(), only.metadata ? described.Get(key).ValueOrDie() : "[]")
  }
  // The names of the score columns, by score ID.
  TEST_TRUE(Arrow::scoreColumns(fixture.data) == (std::vector<std::string> {"score_score", "score_q_value"}))
  TEST_TRUE(Arrow::scoreColumns(ID {}).empty())
}
END_SECTION

START_SECTION((static std::shared_ptr<arrow::RecordBatchReader> matchStream(const std::string&, const IdentificationDataFile::ScanOptions&)))
{
  Fixture fixture;
  const auto path = storedFixture(fixture);
  IdentificationDataFile::ScanOptions options;
  options.buffering.batch_rows = 2;
  const auto stream = Arrow::matchStream(path, options);
  const auto read = stream->ToRecordBatches();
  TEST_TRUE(read.ok())
  const auto batches = read.ok() ? *read : arrow::RecordBatchVector {};
  // Batches of at most two rows, within a run.
  TEST_EQUAL(batches.size(), 6)
  for (const auto& batch : batches)
    TEST_TRUE(batch->num_rows() <= 2)
  // The table of the dataset: the same columns, values and schema metadata, apart from the revisions. The
  // metadata column of run B refers to the descriptors of the stream, not to those of its run in the bundle.
  const auto streamed = arrow::Table::FromRecordBatches(stream->schema(), batches).ValueOrDie();
  const auto table = Arrow::matchTable(fixture.data);
  TEST_TRUE(streamed->schema()->Equals(*table->schema(), false))
  for (int i = 0; i < table->num_columns(); ++i)
    TEST_TRUE(streamed->column(i)->Equals(*table->column(i)))
  for (const auto* key : {"openms:score_definitions", "openms:metadata_descriptors", "openms:metadata_columns", "openms:primary_score"})
    TEST_EQUAL(stream->schema()->metadata()->Get(key).ValueOrDie(), table->schema()->metadata()->Get(key).ValueOrDie())
  TEST_EQUAL(stream->schema()->metadata()->Contains("openms:revisions"), false)

  // Projected columns of selected runs: run_uuid lists the selected runs.
  options.runs = {"B"};
  options.projection.molecule = options.projection.evidence = options.projection.annotations = options.projection.metadata = false;
  options.projection.all_scores = false;
  options.projection.score_ids = {1};
  const auto projected = Arrow::matchStream(path, options)->ToTable().ValueOrDie();
  TEST_TRUE(projected->schema()->field_names() == (std::vector<std::string> {"match_id", "query_id", "score_q_value", "run_uuid"}))
  TEST_TRUE(keys(*projected->column(3)) == std::vector<std::string>(3, fixture.run("B").getUuid()))
  const auto ids = std::static_pointer_cast<arrow::UInt64Array>(projected->column(0)->chunk(0));
  for (Size i = 0; i < 3; ++i)
    TEST_EQUAL(ids->Value(i), fixture.b[i].value)
  const auto& uuids = static_cast<const arrow::DictionaryArray&>(*projected->column(3)->chunk(0));
  TEST_EQUAL(uuids.dictionary()->length(), 1)
  // Only the metadata column refers to the metadata descriptors. Without it, the stream has the same values and
  // no descriptors; with it, the descriptors of both runs and the mapped metadata column, as above.
  options.runs.clear();
  options.projection.all_scores = true;
  options.projection.score_ids.clear();
  const auto scores_only = Arrow::matchStream(path, options);
  const auto scored = scores_only->ToTable().ValueOrDie();
  TEST_TRUE(scored->schema()->field_names() == (std::vector<std::string> {"match_id", "query_id", "score_score", "score_q_value", "run_uuid"}))
  for (const auto& name : scored->schema()->field_names())
    TEST_TRUE(scored->GetColumnByName(name)->Equals(*streamed->GetColumnByName(name)))
  TEST_EQUAL(scores_only->schema()->metadata()->Get("openms:metadata_descriptors").ValueOrDie(), "[]")
  TEST_EQUAL(scores_only->schema()->metadata()->Get("openms:metadata_columns").ValueOrDie(), "[]")
  options.projection.metadata = true;
  const auto with_metadata = Arrow::matchStream(path, options);
  const auto described = with_metadata->ToTable().ValueOrDie();
  TEST_TRUE(described->schema()->field_names()
            == (std::vector<std::string> {"match_id", "query_id", "metadata", "meta_rank", "score_score", "score_q_value", "run_uuid"}))
  for (const auto& name : described->schema()->field_names())
    TEST_TRUE(described->GetColumnByName(name)->Equals(*streamed->GetColumnByName(name)))
  for (const auto* key : {"openms:metadata_descriptors", "openms:metadata_columns"})
    TEST_EQUAL(with_metadata->schema()->metadata()->Get(key).ValueOrDie(), stream->schema()->metadata()->Get(key).ValueOrDie())
  options.projection.metadata = options.projection.all_scores = false;

  // The manifest, the run selection and the projection are checked first.
  options.runs = {"missing"};
  TEST_EXCEPTION(Exception::InvalidValue, Arrow::matchStream(path, options))
  options.runs.clear();
  options.projection.score_ids = {2};
  TEST_EXCEPTION(Exception::InvalidValue, Arrow::matchStream(path, options))
  options.projection.score_ids.clear();
  // A stream read to its end or closed keeps no file of the bundle open, so that the bundle can be removed or
  // replaced while the reader is kept (Windows refuses to remove open files; `stream` above is still alive).
  const auto closed = Arrow::matchStream(path, options);
  std::shared_ptr<arrow::RecordBatch> batch;
  TEST_TRUE(closed->ReadNext(&batch).ok() && batch)
  TEST_TRUE(closed->Close().ok())
  TEST_TRUE(closed->ReadNext(&batch).ok() && ! batch)
  // A table error ends the stream with an error status.
  const auto broken = Arrow::matchStream(path, options);
  std::filesystem::remove(path + "/matches.parquet");
  TEST_EQUAL(broken->ToRecordBatches().ok(), false)
  TEST_EQUAL(broken->ReadNext(&batch).ok(), false)
  std::filesystem::remove_all(path);
}
END_SECTION

START_SECTION((static void matchStream(const std::string&, const IdentificationDataFile::ScanOptions&, ::ArrowArrayStream*)))
{
  Fixture fixture;
  const auto path = storedFixture(fixture);
  ArrowArrayStream exported {};
  Arrow::matchStream(path, IdentificationDataFile::ScanOptions {}, &exported);
  const auto imported = arrow::ImportRecordBatchReader(&exported).ValueOrDie()->ToTable().ValueOrDie();
  TEST_TRUE(imported->Equals(*Arrow::matchStream(path, IdentificationDataFile::ScanOptions {})->ToTable().ValueOrDie(), true))
  TEST_EQUAL(imported->num_rows(), 9)
  TEST_EXCEPTION(Exception::ConversionError, Arrow::matchStream(path, IdentificationDataFile::ScanOptions {}, nullptr))
  std::filesystem::remove_all(path);
}
END_SECTION

START_SECTION((static void filter(const std::string&, const std::string&, const arrow::Table&, IdentificationData::InferencePolicy)))
{
  Fixture fixture;
  const auto path = storedFixture(fixture);
  const auto a = fixture.run("A").getUuid(), b = fixture.run("B").getUuid();
  std::string by_keys, by_predicate;
  NEW_TMP_FILE(by_keys)
  NEW_TMP_FILE(by_predicate)
  // The subset of the listed matches is the subset that IdentificationDataFile::filter() writes for them.
  Arrow::filter(path, by_keys, *patch({a, a, b}, {fixture.a[0], fixture.a[2], fixture.b[1]}), ID::InferencePolicy::DISCARD);
  const std::map<std::string, std::set<UInt64>> listed {{a, {fixture.a[0].value, fixture.a[2].value}}, {b, {fixture.b[1].value}}};
  IdentificationDataFile::filter(
    path, by_predicate,
    [&](const std::string& run, const IdentificationDataFile::MatchRecord& match) { return listed.contains(run) && listed.at(run).contains(match.match_id); },
    ID::InferencePolicy::DISCARD);
  ID subset, expected;
  IdentificationDataFile::load(by_keys, subset);
  IdentificationDataFile::load(by_predicate, expected);
  TEST_TRUE(subset == expected)
  TEST_EQUAL(subset.getRun("A").getNumberOfMatches(), 2)
  TEST_EQUAL(subset.getRun("B").getNumberOfMatches(), 1)
  TEST_EQUAL(subset.getRun("catalog").getNumberOfIdentifications(), 0)

  // Keys from a stream of the bundle (dictionary-encoded run UUIDs, other columns ignored): every match.
  std::filesystem::remove_all(by_keys);
  Arrow::filter(path, by_keys, *Arrow::matchStream(path, {})->ToTable().ValueOrDie(), ID::InferencePolicy::PRESERVE);
  ID all, original;
  IdentificationDataFile::load(by_keys, all);
  IdentificationDataFile::load(path, original);
  TEST_TRUE(all == original)

  // Invalid keys leave the destination unchanged.
  std::filesystem::remove_all(by_keys);
  TEST_EXCEPTION(Exception::InvalidParameter, Arrow::filter(path, by_keys, *patch({"missing"}, {fixture.a[0]}), ID::InferencePolicy::DISCARD))
  TEST_EXCEPTION(Exception::InvalidParameter, Arrow::filter(path, by_keys, *patch({a}, {ID::MatchId {999}}), ID::InferencePolicy::DISCARD))
  TEST_EXCEPTION(Exception::InvalidParameter, Arrow::filter(path, by_keys, *patch({a, a}, {fixture.a[0], fixture.a[0]}), ID::InferencePolicy::DISCARD))
  const auto unkeyed = arrow::Table::Make(arrow::schema({arrow::field("match_id", arrow::uint64())}), {numbers<arrow::UInt64Builder, UInt64>({UInt64 {1}})});
  TEST_EXCEPTION(Exception::InvalidParameter, Arrow::filter(path, by_keys, *unkeyed, ID::InferencePolicy::DISCARD))
  TEST_EQUAL(std::filesystem::exists(by_keys), false)
  std::filesystem::remove_all(path);
  std::filesystem::remove_all(by_predicate);
}
END_SECTION

START_SECTION((static void filter(const std::string&, const std::string&, ::ArrowArrayStream*, IdentificationData::InferencePolicy, bool, const IdentificationDataFile::Options&)))
{
  Fixture fixture;
  const auto path = storedFixture(fixture);
  std::string output;
  NEW_TMP_FILE(output)
  // Empty queries stay with keep_empty_queries.
  ArrowArrayStream keys {};
  TEST_TRUE(arrow::ExportRecordBatchReader(std::make_shared<arrow::TableBatchReader>(patch({fixture.run("B").getUuid()}, {fixture.b[0]})), &keys).ok())
  Arrow::filter(path, output, &keys, ID::InferencePolicy::DISCARD, true, {});
  TEST_TRUE(keys.release == nullptr) // consumed
  ID subset;
  IdentificationDataFile::load(output, subset);
  TEST_EQUAL(subset.getRun("B").getNumberOfMatches(), 1)
  TEST_EQUAL(subset.getRun("B").getNumberOfIdentifications(), 3)
  TEST_EQUAL(subset.getRun("A").getNumberOfIdentifications(), 3)
  TEST_EXCEPTION(Exception::ConversionError, Arrow::filter(path, output, &keys, ID::InferencePolicy::DISCARD, true, {}))
  std::filesystem::remove_all(path);
  std::filesystem::remove_all(output);
}
END_SECTION

START_SECTION((static void filter(IdentificationData&, const arrow::Table&, IdentificationData::InferencePolicy, bool keep_empty_queries = false)))
{
  // The in-memory variant keeps what the bundle variant writes for the same keys.
  Fixture fixture;
  const auto path = storedFixture(fixture);
  const auto a = fixture.run("A").getUuid(), b = fixture.run("B").getUuid();
  const auto keys = patch({b, a}, {fixture.b[1], fixture.a[1]});
  std::string output;
  NEW_TMP_FILE(output)
  Arrow::filter(path, output, *keys, ID::InferencePolicy::DISCARD);
  ID expected, data(fixture.data);
  IdentificationDataFile::load(output, expected);
  Arrow::filter(data, *keys, ID::InferencePolicy::DISCARD);
  TEST_TRUE(data == expected)
  TEST_EQUAL(data.getRun("A").getNumberOfMatches(), 1)
  // The same match ID in another run is kept only if listed.
  TEST_TRUE(fixture.a[1] == fixture.b[1])
  TEST_TRUE(data.getRun("A").findMatch(fixture.a[0]) == nullptr)

  // Keys as a C stream, with empty queries kept.
  data = fixture.data;
  ArrowArrayStream stream {};
  TEST_TRUE(arrow::ExportRecordBatchReader(std::make_shared<arrow::TableBatchReader>(patch({b}, {fixture.b[0]})), &stream).ok())
  Arrow::filter(data, &stream, ID::InferencePolicy::PRESERVE, true);
  TEST_TRUE(stream.release == nullptr) // consumed
  TEST_EQUAL(data.getRun("B").getNumberOfMatches(), 1)
  TEST_EQUAL(data.getRun("A").getNumberOfMatches(), 0)
  TEST_EQUAL(data.getRun("A").getNumberOfIdentifications(), 3)
  TEST_EXCEPTION(Exception::ConversionError, Arrow::filter(data, &stream, ID::InferencePolicy::PRESERVE))

  // Unknown runs or matches and repeated keys are rejected; nothing changes then.
  data = fixture.data;
  TEST_EXCEPTION(Exception::InvalidParameter, Arrow::filter(data, *patch({"missing"}, {fixture.a[0]}), ID::InferencePolicy::DISCARD))
  TEST_EXCEPTION(Exception::InvalidParameter, Arrow::filter(data, *patch({a}, {ID::MatchId {999}}), ID::InferencePolicy::DISCARD))
  TEST_EXCEPTION(Exception::InvalidParameter, Arrow::filter(data, *patch({a, b, a}, {fixture.a[0], fixture.b[0], fixture.a[0]}), ID::InferencePolicy::DISCARD))
  TEST_TRUE(data == fixture.data)
  std::filesystem::remove_all(path);
  std::filesystem::remove_all(output);
}
END_SECTION

START_SECTION((static PatchResult applyPatch(IdentificationData&, const arrow::Table&)))
{
  Fixture fixture;
  const auto a = fixture.run("A").getUuid(), b = fixture.run("B").getUuid();
  auto& run_b = fixture.data.getRun("B");
  const auto view = run_b.bindScore(run_b.getScoreId(1));
  const auto revision = run_b.getRevision();
  const auto result = Arrow::applyPatch(fixture.data, *patch({a, b, b}, {fixture.a[0], fixture.b[1], fixture.b[2]},
                                                              {{"score_q_value", doubles({0.5, std::nullopt, 0.25})},
                                                               {"target_decoy", numbers<arrow::Int32Builder, int>({2, 0, 1})}}));
  TEST_EQUAL(result.rows, 3)
  TEST_TRUE(result.columns == (std::vector<std::string> {"score_q_value", "target_decoy"}))
  TEST_TRUE(result.added.empty())
  const auto& run_a = fixture.run("A");
  TEST_REAL_SIMILAR(*score(run_a, fixture.a[0], 1), 0.5)
  TEST_REAL_SIMILAR(*score(run_a, fixture.a[0], 0), 0.0) // the primary score stays
  TEST_TRUE(run_a.getMatch(fixture.a[0]).target_decoy == ID::TargetDecoy::DECOY)
  TEST_TRUE(! score(run_b, fixture.b[1], 1)) // null removes a supplementary value
  TEST_REAL_SIMILAR(*score(run_b, fixture.b[2], 1), 0.25)
  TEST_TRUE(run_b.getMatch(fixture.b[2]).target_decoy == ID::TargetDecoy::TARGET)
  TEST_TRUE(run_b.getMatch(fixture.b[1]).target_decoy == ID::TargetDecoy::UNKNOWN)
  TEST_TRUE(! score(run_b, fixture.b[0], 1)) // untouched rows keep their values
  TEST_REAL_SIMILAR(*score(run_a, fixture.a[2], 1), 0.02)
  TEST_TRUE(run_b.getRevision() > revision)
  // The patched run is a new state: score views bound before are rejected, new views read the patched values.
  TEST_EXCEPTION(Exception::InvalidValue, view(run_b.getMatch(fixture.b[2])))
  TEST_REAL_SIMILAR(*run_b.bindScore(run_b.getScoreId(1))(run_b.getMatch(fixture.b[2])), 0.25)
  fixture.data.validate();
  // The catalog was not touched.
  TEST_EQUAL(fixture.run("catalog").getScoreDefinitions().size(), 0)

  // A table of the dataset is a patch of its own score columns that changes no value; dictionary keys are accepted.
  const auto before = fixture.data;
  const auto table = Arrow::matchTable(fixture.data);
  const auto own = table->SelectColumns({table->num_columns() - 1, 0, table->num_columns() - 3, table->num_columns() - 2}).ValueOrDie();
  TEST_TRUE(own->schema()->field_names() == (std::vector<std::string> {"run_uuid", "match_id", "score_score", "score_q_value"}))
  // The catalog rows have no scores to patch.
  TEST_EXCEPTION(Exception::InvalidParameter, Arrow::applyPatch(fixture.data, *own))
  const auto searches = arrow::ConcatenateTables({own->Slice(0, 3), own->Slice(6, 3)}).ValueOrDie();
  TEST_EQUAL(Arrow::applyPatch(fixture.data, *searches).rows, 6)
  TEST_TRUE(fixture.data == before)
}
END_SECTION

START_SECTION((static PatchResult applyPatch(IdentificationData&, const arrow::Table&, const PatchOptions&)))
{
  Fixture fixture;
  const auto a = fixture.run("A").getUuid(), b = fixture.run("B").getUuid();
  Arrow::PatchOptions options;
  ID::ScoreDefinition rescored;
  rescored.name = "PEP";
  rescored.software = "rescorer";
  rescored.higher_better = false;
  options.add_scores = {rescored, rescored};
  options.expected_revisions[b] = fixture.run("B").getRevision();
  const auto result = Arrow::applyPatch(fixture.data, *patch({b, b}, {fixture.b[0], fixture.b[2]}, {{"score_pep", doubles({0.1, std::nullopt})}}), options);
  TEST_EQUAL(result.rows, 2)
  TEST_TRUE(result.added == std::vector<std::string> {"score_pep"})
  TEST_TRUE(result.columns == std::vector<std::string> {"score_pep"})
  // The definition is added to every run of the score schema (once), so the dataset keeps one schema.
  TEST_EQUAL(fixture.data.getScoreDefinitions().size(), 3)
  TEST_TRUE(fixture.data.getScoreDefinitions()[2] == rescored)
  TEST_EQUAL(fixture.run("A").getScoreDefinitions().size(), 3)
  TEST_EQUAL(fixture.run("catalog").getScoreDefinitions().size(), 0)
  TEST_TRUE(! score(fixture.run("A"), fixture.a[0], 2))
  TEST_REAL_SIMILAR(*score(fixture.run("B"), fixture.b[0], 2), 0.1)
  TEST_TRUE(! score(fixture.run("B"), fixture.b[1], 2))
  fixture.data.validate();
  // An existing definition is reused.
  TEST_TRUE(Arrow::applyPatch(fixture.data, *patch({a}, {fixture.a[1]}, {{"score_pep", doubles({0.2})}}), adding(rescored)).added.empty())
  TEST_REAL_SIMILAR(*score(fixture.run("A"), fixture.a[1], 2), 0.2)

  // Invalid patches change nothing.
  const auto before = fixture.data;
  const auto rejected = [&](const std::shared_ptr<arrow::Table>& table, const Arrow::PatchOptions& with = {}) {
    try
    {
      Arrow::applyPatch(fixture.data, *table, with);
      return false;
    }
    catch (const Exception::InvalidParameter&)
    {
      return fixture.data == before;
    }
  };
  const auto valid = doubles({0.3, 0.4});
  // Every row is checked before anything changes: the first row is valid, the second not.
  TEST_TRUE(rejected(patch({a, a}, {fixture.a[0], ID::MatchId {999}}, {{"score_q_value", valid}})))
  TEST_TRUE(rejected(patch({a, "unknown"}, {fixture.a[0], fixture.a[1]}, {{"score_q_value", valid}})))
  TEST_TRUE(rejected(patch({a, a}, {fixture.a[0], fixture.a[0]}, {{"score_q_value", valid}})))
  TEST_TRUE(rejected(patch({a, a}, {fixture.a[0], fixture.a[1]}, {{"score_unknown", valid}})))
  TEST_TRUE(rejected(patch({a, a}, {fixture.a[0], fixture.a[1]}, {{"charge", numbers<arrow::Int32Builder, int>({1, 2})}})))
  TEST_TRUE(rejected(patch({a, a}, {fixture.a[0], fixture.a[1]}, {{"score_score", doubles({1.0, std::nullopt})}}))) // the primary score
  TEST_TRUE(rejected(patch({a, a}, {fixture.a[0], fixture.a[1]}, {{"score_q_value", doubles({0.1, std::numeric_limits<double>::infinity()})}})))
  TEST_TRUE(rejected(patch({a, a}, {fixture.a[0], fixture.a[1]}, {{"score_q_value", strings({"0.1", "0.2"})}})))
  TEST_TRUE(rejected(patch({a, a}, {fixture.a[0], fixture.a[1]}, {{"target_decoy", numbers<arrow::Int32Builder, int>({1, 4})}})))
  TEST_TRUE(rejected(patch({a, a}, {fixture.a[0], fixture.a[1]}, {{"target_decoy", numbers<arrow::Int32Builder, int>({1, -1})}})))
  TEST_TRUE(rejected(patch({a, a}, {fixture.a[0], fixture.a[1]}, {{"score_q_value", valid}, {"score_q_value", valid}})))
  TEST_TRUE(rejected(arrow::Table::Make(arrow::schema({arrow::field("match_id", arrow::uint64())}), {numbers<arrow::UInt64Builder, UInt64>({1})})))
  // A score definition added by a rejected patch is not added either.
  ID::ScoreDefinition other;
  other.name = "other";
  TEST_TRUE(rejected(patch({a}, {ID::MatchId {999}}, {{"score_other", doubles({0.5})}}), adding(other)))
  // A run that changed since the patch was computed.
  TEST_TRUE(rejected(patch({a}, {fixture.a[0]}, {{"score_q_value", doubles({0.5})}}),
                     expecting(a, fixture.run("A").getRevision() + 1)))
  TEST_TRUE(rejected(patch({a}, {fixture.a[0]}), expecting("unknown", 0)))
  // A patch of keys only checks them, and edits nothing: score views stay valid.
  const auto& run_a = fixture.run("A");
  const auto view = run_a.bindScore(run_a.getScoreId(1));
  TEST_EQUAL(Arrow::applyPatch(fixture.data, *patch({a}, {fixture.a[0]})).rows, 1)
  TEST_TRUE(fixture.data == before)
  TEST_REAL_SIMILAR(*view(run_a.getMatch(fixture.a[2])), 0.02)
}
END_SECTION

START_SECTION((static PatchResult applyPatch(IdentificationData&, arrow::RecordBatchReader&, const PatchOptions&)))
{
  Fixture fixture;
  const auto a = fixture.run("A").getUuid();
  const auto table = patch({a, a}, {fixture.a[0], fixture.a[2]}, {{"score_q_value", doubles({0.125, 0.5})}});
  arrow::TableBatchReader reader(*table);
  reader.set_chunksize(1);
  TEST_EQUAL(Arrow::applyPatch(fixture.data, reader, {}).rows, 2)
  TEST_REAL_SIMILAR(*score(fixture.run("A"), fixture.a[0], 1), 0.125)
  TEST_REAL_SIMILAR(*score(fixture.run("A"), fixture.a[2], 1), 0.5)
  // Keys as other libraries write them: large strings and string views (polars), signed integers (pandas).
  for (const auto& type : {arrow::large_utf8(), arrow::utf8_view()})
  {
    arrow::StringViewBuilder views;
    arrow::LargeStringBuilder large;
    arrow::ArrayBuilder& builder = type->id() == arrow::Type::STRING_VIEW ? static_cast<arrow::ArrayBuilder&>(views) : large;
    TEST_TRUE((type->id() == arrow::Type::STRING_VIEW ? views.Append(a) : large.Append(a)).ok())
    const auto keys = arrow::Table::Make(arrow::schema({arrow::field("run_uuid", type), arrow::field("match_id", arrow::int64()),
                                                        arrow::field("score_q_value", arrow::float32())}),
                                         {finish(builder), numbers<arrow::Int64Builder, Int64>({Int64(fixture.a[1].value)}), numbers<arrow::FloatBuilder, float>({0.25f})});
    TEST_EQUAL(Arrow::applyPatch(fixture.data, *keys).rows, 1)
    TEST_REAL_SIMILAR(*score(fixture.run("A"), fixture.a[1], 1), 0.25)
  }

  // The patch is applied batch by batch: the same rows as one table or as batches of one row give the same dataset.
  Fixture fresh;
  const auto b = fresh.run("B").getUuid();
  const auto run_a = fresh.run("A").getUuid();
  const auto keyed = patch({run_a, b, b}, {fresh.a[0], fresh.b[1], fresh.b[2]},
                           {{"score_q_value", doubles({0.5, std::nullopt, 0.25})}, {"target_decoy", numbers<arrow::Int32Builder, int>({2, 0, 1})}});
  ID as_table(fresh.data), as_batches(fresh.data);
  TEST_EQUAL(Arrow::applyPatch(as_table, *keyed).rows, 3)
  arrow::TableBatchReader single_rows(*keyed);
  single_rows.set_chunksize(1);
  TEST_EQUAL(Arrow::applyPatch(as_batches, single_rows, {}).rows, 3)
  TEST_TRUE(as_batches == as_table)
  TEST_TRUE(! (as_batches == fresh.data))
  TEST_REAL_SIMILAR(*score(as_batches.getRun("B"), fresh.b[2], 1), 0.25)
  TEST_TRUE(as_batches.getRun("A").getMatch(fresh.a[0]).target_decoy == ID::TargetDecoy::DECOY)
  // An invalid value in the last batch, or a key repeated in a later batch, changes nothing: not the edits of the
  // batches before, nor added score definitions.
  ID::ScoreDefinition rescored;
  rescored.name = "rescored";
  const auto unchanged = [&](const std::shared_ptr<arrow::Table>& table) {
    ID data(fresh.data);
    arrow::TableBatchReader reader(*table);
    reader.set_chunksize(1);
    try
    {
      Arrow::applyPatch(data, reader, adding(rescored));
      return false;
    }
    catch (const Exception::InvalidParameter&)
    {
      return data == fresh.data && data.getRun("A").getRevision() == fresh.run("A").getRevision();
    }
  };
  TEST_TRUE(unchanged(patch({run_a, b, b}, {fresh.a[0], fresh.b[1], fresh.b[2]},
                            {{"score_rescored", doubles({0.5, 0.25, std::numeric_limits<double>::infinity()})}})))
  TEST_TRUE(unchanged(patch({run_a, b, run_a}, {fresh.a[0], fresh.b[1], fresh.a[0]}, {{"score_rescored", doubles({0.5, 0.25, 0.75})}})))
  TEST_TRUE(unchanged(patch({run_a, b, b}, {fresh.a[0], fresh.b[1], ID::MatchId {999}}, {{"score_rescored", doubles({0.5, 0.25, 0.75})}})))
}
END_SECTION


START_SECTION(([EXTRA] a patch that expects the revision of a run is rejected on a copy that was changed differently))
{
  Fixture fixture;
  const auto a = fixture.run("A").getUuid();
  // Two copies, each with a different score changed once.
  ID first(fixture.data), second(fixture.data);
  TEST_EQUAL(first.getRun("A").getRevision(), fixture.run("A").getRevision()) // an exact copy keeps the revision
  auto& first_run = first.getRun("A");
  first_run.setScore(fixture.a[1], first_run.getScoreId(1), 0.5);
  auto& second_run = second.getRun("A");
  second_run.setScore(fixture.a[2], second_run.getScoreId(1), 0.75);
  TEST_NOT_EQUAL(first.getRun("A").getRevision(), second.getRun("A").getRevision())
  // A patch computed from the first copy is rejected on the second, which stays unchanged, and accepted on an exact copy.
  const auto table = patch({a}, {fixture.a[0]}, {{"score_q_value", doubles({0.25})}});
  const auto expected = expecting(a, first.getRun("A").getRevision());
  const ID unchanged(second);
  TEST_EXCEPTION(Exception::InvalidParameter, Arrow::applyPatch(second, *table, expected))
  TEST_TRUE(second == unchanged)
  ID copy(first);
  TEST_EQUAL(Arrow::applyPatch(copy, *table, expected).rows, 1)
  TEST_REAL_SIMILAR(*score(copy.getRun("A"), fixture.a[0], 1), 0.25)
  // Two loads of the same bundle are separate states.
  std::string path;
  NEW_TMP_FILE(path)
  IdentificationDataFile::store(path, fixture.data);
  ID loaded, reloaded;
  IdentificationDataFile::load(path, loaded);
  IdentificationDataFile::load(path, reloaded);
  std::filesystem::remove_all(path);
  TEST_TRUE(loaded == reloaded)
  TEST_NOT_EQUAL(loaded.getRun("A").getRevision(), reloaded.getRun("A").getRevision())
}
END_SECTION

END_TEST
