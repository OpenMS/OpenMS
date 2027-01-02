// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// $Maintainer: Timo Sachsenberg $
#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/FORMAT/IdentificationDataArrow.h>
#include <OpenMS/FORMAT/IdentificationDataFile.h>
#include <OpenMS/METADATA/MetaInfoRegistry.h>
#include <arrow/api.h>
#include <arrow/io/file.h>
#include <arrow/util/thread_pool.h>
#include <bit>
#include <filesystem>
#include <fstream>
#include <functional>
#include <future>
#include <limits>
#include <map>
#include <parquet/arrow/reader.h>
#include <parquet/arrow/writer.h>
#include <parquet/file_reader.h>
#include <stdexcept>

using namespace OpenMS;
using ID = IdentificationData;
using Native = IdentificationDataFile;
namespace fs = std::filesystem;

namespace
{
struct Fixture
{
  ID data;
  std::string uuid;
  ID::QueryId query, empty;
  ID::MatchId first, selected, last;
  Fixture()
  {
    auto& run = data.addRun("search-one");
    uuid = run.getUuid();
    ID::ScoreDefinition raw;
    raw.name = "engine score";
    raw.software = "engine";
    raw.aggregation = "PSM";
    raw.parameters.setMetaValue("threshold", -0.0);
    auto score = run.addScore(raw);
    ID::ScoreDefinition qvalue;
    qvalue.name = "q-value";
    qvalue.higher_better = false;
    run.addScore(qvalue);
    ID::SourceFile source;
    source.identifier = "raw-source";
    source.path = "/exact path/ä/sample.raw";
    source.setMetaValue("run", IntList {1, 2});
    auto source_id = run.addSource(source);
    ID::Database database;
    database.path = "db";
    database.version = "2026-10";
    database.setMetaValue("checksum", "abc");
    const auto db = run.addDatabase(database);
    database = ID::Database {};
    database.path = "other";
    const auto other_db = run.addDatabase(database);
    ID::Observation observation;
    observation.data_id = "controllerType=0 scan=1";
    observation.rt = 1.25;
    observation.mz = 345.67;
    observation.setMetaValue("zero", 0);
    observation.setMetaValue("empty", DataValue {});
    query = run.addIdentification(source_id, observation);
    observation.data_id = "empty-observation";
    empty = run.addIdentification(source_id, observation);
    ID::MatchData match;
    match.representation = "PEP(Custom definition deliberately not registered)TIDE";
    match.charge = 2;
    match.calculated_mz = 345.66;
    match.target_decoy = ID::TargetDecoy::BOTH;
    auto& details = match.details.emplace();
    details.name = "candidate";
    details.formula = "C2H4";
    details.identifiers = {{"db", "molecule"}, {"other", "molecule"}};
    details.adduct.emplace("original adduct name", EmpiricalFormula("H2"), 2, 1);
    match.sequence_evidence = {{db, "P1", std::nullopt, 7, '-', 'K'}, {other_db, "P1", 2, std::nullopt, 'R', 0}};
    PeptideHit::PeakAnnotation annotation;
    annotation.annotation = "y7-H2O";
    annotation.charge = 1;
    annotation.mz = 700.5;
    annotation.intensity = 0.25;
    match.peak_annotations.push_back(annotation);
    DataValue units(DoubleList {0.0, -0.0, std::bit_cast<double>(UInt64 {0x7ff8000000000042}), std::numeric_limits<double>::infinity()});
    units.setUnitType(DataValue::MS_ONTOLOGY);
    units.setUnit(1000001);
    match.setMetaValue("double-list", units);
    match.setMetaValue("empty-string", "");
    match.setMetaValue("empty-list", StringList {});
    match.setMetaValue("empty", DataValue {});
    match.setMetaValue("integer", static_cast<long long>(9223372036854775807LL));
    match.setMetaValue("integers", IntList {-2, 0, 3});
    match.setMetaValue("strings", StringList {"", "α", "comma,value"});
    match.setMetaValue("nan", std::bit_cast<double>(UInt64 {0x7ff8000000000031}));
    first = run.addMatch(query, match, {10.0, std::nullopt});
    selected = run.addMatch(query, match, {20.0, 0.0});
    match.details->adduct.reset();
    match.details->formula.reset();
    last = run.addMatch(query, match, {30.0, 0.01});
    run.setSelectedMatch(query, selected);
    run.setPrimaryScore(score);
    ID::DatabaseSequence parent;
    parent.database = db;
    parent.accession = "P1";
    parent.sequence = "PEPTIDE";
    parent.description = "parent description";
    parent.target_decoy = ID::TargetDecoy::TARGET;
    parent.setMetaValue("parent-int", IntList {});
    run.setDatabaseSequences(std::vector<ID::DatabaseSequence> {parent});
    ID::InferenceResult inference;
    inference.identifier = "pooled";
    ProteinHit protein(0.99, 1, "P1", "PEPTIDE");
    protein.setMetaValue("integer", 7);
    inference.proteins.setHits({protein});
    inference.qualified_accessions["P1"] = {"db", "P1"};
    ID::InferenceInput input;
    input.run_identifier = run.getIdentifier();
    input.run_uuid = uuid;
    input.score = raw;
    input.selection = "all candidates";
    inference.inputs.push_back(input);
    ID::InferenceInput absent;
    absent.run_identifier = "not-in-export";
    absent.run_uuid = "11111111-1111-4111-8111-111111111111";
    inference.inputs.push_back(absent);
    data.addInferenceResult(inference);
    auto& other = data.addRun("empty-compounds", ID::MoleculeKind::COMPOUND);
    other.setDatabaseSequences(std::vector<ID::DatabaseSequence> {});
  }
};
Native::Options tiny()
{
  Native::Options options;
  options.batch_rows = 1;
  options.row_group_rows = 1;
  options.batch_bytes = 64;
  options.row_group_bytes = 128;
  return options;
}
void replaceText(const fs::path& path, const std::string& from, const std::string& to)
{
  std::ifstream in(path, std::ios::binary);
  std::string content((std::istreambuf_iterator<char>(in)), {});
  in.close();
  auto offset = content.find(from);
  if (offset == std::string::npos) throw std::runtime_error("test replacement not found");
  content.replace(offset, from.size(), to);
  std::ofstream out(path, std::ios::binary);
  out << content;
}
} // namespace

START_TEST(IdentificationDataFile, "$Id$")

START_SECTION((threaded operations preserve values and do not change the global Arrow pool))
{
  Fixture fixture;
  const int global_workers = arrow::GetCpuThreadPoolCapacity();
  std::string first, second;
  NEW_TMP_FILE(first)
  NEW_TMP_FILE(second)
  auto roundtrip = [&](const std::string& path, Size writers, Size readers) {
    auto options = tiny();
    options.threads = writers;
    Native::store(path, fixture.data, options);
    options.threads = readers;
    ID loaded;
    Native::load(path, loaded, options);
    const auto& run = loaded.getRun("search-one");
    const auto& match = run.getMatch(fixture.first);
    if (run.getNumberOfMatches() != 3 || run.getIdentification(fixture.query).getSelectedMatch() != fixture.selected
        || match.representation != fixture.data.getRun("search-one").getMatch(fixture.first).representation || match.sequence_evidence.size() != 2
        || match.peak_annotations.size() != 1 || ! match.details || ! match.details->adduct || match.getMetaValue("strings") != DataValue(StringList {"", "α", "comma,value"})
        || std::bit_cast<UInt64>(static_cast<double>(match.getMetaValue("nan"))) != UInt64 {0x7ff8000000000031}
        || loaded.getInferenceResults()[0].inputs.size() != 2)
      throw std::runtime_error("Threaded roundtrip changed values");
    return run.getNumberOfMatches();
  };
  auto a = std::async(std::launch::async, roundtrip, first, 4, 1);
  auto b = std::async(std::launch::async, roundtrip, second, 1, 4);
  TEST_EQUAL(a.get(), 3)
  TEST_EQUAL(b.get(), 3)
  TEST_EQUAL(arrow::GetCpuThreadPoolCapacity(), global_workers)
  auto options = tiny();
  options.threads = 4;
  ID destination = fixture.data;
  const auto matches_path = (fs::path(first) / "matches.parquet").string();
  {
    // Preserve the footer/schema but corrupt an encoded column page: failure must
    // propagate from parallel decoding and leave the destination unchanged.
    auto reader = parquet::ParquetFileReader::OpenFile(matches_path);
    const auto column = reader->metadata()->RowGroup(0)->ColumnChunk(2);
    const auto offset = column->has_dictionary_page() ? column->dictionary_page_offset() : column->data_page_offset();
    reader->Close();
    std::fstream file(matches_path, std::ios::binary | std::ios::in | std::ios::out);
    file.seekp(offset);
    const std::string invalid_header(16, char(0xff));
    file.write(invalid_header.data(), static_cast<std::streamsize>(invalid_header.size()));
  }
  TEST_EXCEPTION(Exception::InvalidValue, Native::load(first, destination, options))
  TEST_EQUAL(destination.getRun("search-one").getNumberOfMatches(), 3)
  TEST_EQUAL(destination.getRun("search-one").getUuid(), fixture.uuid)
  TEST_EQUAL(arrow::GetCpuThreadPoolCapacity(), global_workers)
  fs::remove_all(first);
  fs::remove_all(second);
  options.threads = 0;
  TEST_EXCEPTION(Exception::InvalidValue, Native::store(first, fixture.data, options))
  TEST_FALSE(fs::exists(first))
}
END_SECTION

START_SECTION((shared row groups preserve run boundaries, metadata and nullable supplementary scores))
{
  ID data;
  ID::ScoreDefinition primary;
  primary.name = "common";
  for (Size index = 0; index < 4; ++index)
  {
    auto& run = data.addRun("run" + std::to_string(index));
    auto score = run.addScore(primary);
    auto additional = primary;
    additional.name = "extra";
    run.addScore(additional);
    run.setPrimaryScore(score);
    auto source = run.addSource({});
    for (Size i = 0; i < 3; ++i)
    {
      ID::Observation observation;
      observation.data_id = "scan=" + std::to_string(i);
      auto query = run.addIdentification(source, observation);
      ID::MatchData match;
      match.representation = "PEPTIDE";
      match.setMetaValue("run" + std::to_string(index), static_cast<int>(index));
      std::vector<std::optional<double>> values {double(index * 10 + i)};
      values.push_back(index == 3 ? std::nullopt : std::optional<double>(100 + i));
      run.addMatch(query, match, values);
    }
  }
  Native::Options options;
  options.row_group_rows = 5; // boundaries cross runs, and runs cross row groups
  options.batch_rows = 2;
  options.threads = 4;
  std::string path, filtered;
  NEW_TMP_FILE(path)
  NEW_TMP_FILE(filtered)
  Native::store(path, data, options);
  TEST_EQUAL(std::distance(fs::directory_iterator(path), fs::directory_iterator()), 3)
  TEST_TRUE(fs::exists(fs::path(path) / "queries.parquet"))
  TEST_TRUE(fs::exists(fs::path(path) / "matches.parquet"))
  TEST_FALSE(fs::exists(fs::path(path) / "matches-1.parquet"))
  TEST_FALSE(fs::exists(fs::path(path) / "runs"))
  ID loaded;
  Native::load(path, loaded, options);
  TEST_EQUAL(loaded.getRuns().size(), 4)
  for (Size index = 0; index < 4; ++index)
  {
    const auto& run = loaded.getRuns()[index];
    TEST_EQUAL(run.getNumberOfMatches(), 3)
    const auto& match = run.getSources()[0].identifications[0].getMatches()[0];
    TEST_EQUAL(match.getMetaValue("run" + std::to_string(index)), static_cast<int>(index))
    TEST_REAL_SIMILAR(*run.getScore(match.getId(), *run.getPrimaryScore()), index * 10)
    TEST_EQUAL(run.getScoreDefinitions().size(), 2)
    TEST_EQUAL(run.getScore(match.getId(), run.getScoreId(1)).has_value(), index != 3)
    if (index != 3) TEST_REAL_SIMILAR(*run.getScore(match.getId(), run.getScoreId(1)), 100)
  }
  // With 4 threads, the runs are read concurrently: the dataset equals a sequential read.
  {
    auto serial_options = options;
    serial_options.threads = 1;
    ID serial;
    Native::load(path, serial, serial_options);
    TEST_TRUE(serial == loaded)
  }
  auto selected = Native::loadRun(path, "run1", options);
  TEST_EQUAL(selected.getNumberOfMatches(), 3)
  Native::filter(path, filtered, [](const auto&, const Native::MatchRecord& match) { return *match.scores[0] >= 20; },
                 ID::InferencePolicy::DISCARD, false, options);
  Native::load(filtered, loaded, options);
  TEST_EQUAL(loaded.getRuns()[0].getNumberOfMatches(), 0)
  TEST_EQUAL(loaded.getRuns()[2].getNumberOfMatches(), 3)
  TEST_EQUAL(loaded.getRuns()[3].getNumberOfMatches(), 3)
  // A slice must be declared by the run that owns its rows.
  const auto first = data.getRuns()[0].getUuid();
  replaceText(fs::path(path) / "manifest.json", "\"partition\": \"" + first + "\"", "\"partition\": \"" + data.getRuns()[1].getUuid() + "\"");
  TEST_EXCEPTION(Exception::InvalidValue, Native::scan(path, {}, {}, {}))
  // The error of a run read by another thread reaches the caller.
  TEST_EXCEPTION(Exception::InvalidValue, Native::load(path, loaded, options))
  fs::remove_all(path);
  fs::remove_all(filtered);
}
END_SECTION

START_SECTION([EXTRA] a concurrent load registers metadata names in the order of a sequential load)
{
  // The registry order of names orders the UserParams of idXML output, so it must not depend on which
  // thread reads its run first.
  ID data;
  ID::ScoreDefinition primary;
  primary.name = "score";
  for (Size index = 0; index < 3; ++index)
  {
    auto& run = data.addRun("ordered" + std::to_string(index));
    run.setPrimaryScore(run.addScore(primary));
    auto source = run.addSource({});
    ID::Observation observation;
    observation.data_id = "scan=1";
    auto query = run.addIdentification(source, observation);
    ID::MatchData match;
    match.representation = "PEPTIDE";
    match.setMetaValue("registry_order_stored_" + std::to_string(index), static_cast<int>(index));
    run.addMatch(query, match, {1.0});
  }
  std::string path;
  NEW_TMP_FILE(path)
  Native::Options options;
  options.threads = 3;
  Native::store(path, data, options);
  // Names that this process has not registered yet: every occurrence, in typed column declarations and descriptors.
  for (Size index = 0; index < 3; ++index)
  {
    const auto stored = "registry_order_stored_" + std::to_string(index), fresh = "registry_order_loaded_" + std::to_string(index);
    const auto manifest = fs::path(path) / "manifest.json";
    while (true)
    {
      try
      {
        replaceText(manifest, "\"" + stored + "\"", "\"" + fresh + "\"");
      }
      catch (const std::runtime_error&)
      {
        break;
      }
    }
  }
  ID loaded;
  Native::load(path, loaded, options);
  const auto& registry = MetaInfoInterface::metaRegistry();
  TEST_TRUE(registry.getIndex("registry_order_loaded_0") < registry.getIndex("registry_order_loaded_1"))
  TEST_TRUE(registry.getIndex("registry_order_loaded_1") < registry.getIndex("registry_order_loaded_2"))
  TEST_EQUAL(loaded.getRuns()[2].getSources()[0].identifications[0].getMatches()[0].getMetaValue("registry_order_loaded_2"), 2)
  fs::remove_all(path);
}
END_SECTION

START_SECTION([EXTRA] frequent scalar metadata is stored in typed columns and other metadata in the metadata list)
{
  ID data;
  ID::ScoreDefinition score;
  score.name = "score";
  auto& run = data.addRun("typed");
  run.setPrimaryScore(run.addScore(score));
  const auto source = run.addSource({});
  for (Size i = 0; i < 20; ++i)
  {
    ID::Observation observation;
    observation.data_id = "scan=" + std::to_string(i);
    observation.setMetaValue("charge state", static_cast<int>(i % 3));
    const auto query = run.addIdentification(source, observation);
    ID::MatchData match;
    match.representation = "PEPTIDE";
    DataValue error(0.5 * double(i));
    error.setUnitType(DataValue::UNIT_ONTOLOGY);
    error.setUnit(169);
    match.setMetaValue("MS:1001975", error);              // every match, with a unit
    if (i % 2 == 0) match.setMetaValue("label", "even"); // half of the matches
    if (i == 7) match.setMetaValue("rare", "once");      // too rare for a column
    if (i < 5) match.setMetaValue("mixed", 1);           // one name, two value types: two columns
    else if (i < 10) match.setMetaValue("mixed", "one");
    match.setMetaValue("list", IntList {1, 2});          // lists stay in the metadata list
    run.addMatch(query, match, {double(i)});
  }
  std::string path, filtered;
  NEW_TMP_FILE(path)
  NEW_TMP_FILE(filtered)
  Native::store(path, data);
  const auto read = [&](const std::string& bundle, const std::string& table) {
    // Scoped, so the file is closed again: Windows cannot remove an open file with the bundle.
    auto source = arrow::io::ReadableFile::Open(bundle + "/" + table).ValueOrDie();
    auto content = parquet::arrow::OpenFile(source, arrow::default_memory_pool()).ValueOrDie()->ReadTable().ValueOrDie()->CombineChunks().ValueOrDie();
    TEST_TRUE(source->Close().ok())
    return content;
  };
  const auto matches = read(path, "matches.parquet");
  // "meta_" plus the name as for score columns, ordered by name and then value type; before the score columns
  const std::vector<std::string> match_columns {"metadata", "meta_ms_1001975", "meta_label", "meta_mixed", "meta_mixed_2", "score_score", "run_uuid"};
  const auto names = matches->schema()->field_names();
  TEST_TRUE(std::vector<std::string>(names.end() - 7, names.end()) == match_columns)
  TEST_TRUE(matches->GetColumnByName("meta_ms_1001975")->type()->Equals(*arrow::float64()))
  TEST_TRUE(matches->GetColumnByName("meta_label")->type()->Equals(*arrow::utf8()))
  TEST_TRUE(matches->GetColumnByName("meta_mixed")->type()->Equals(*arrow::utf8()))
  TEST_TRUE(matches->GetColumnByName("meta_mixed_2")->type()->Equals(*arrow::int64()))
  const auto& errors = static_cast<const arrow::DoubleArray&>(*matches->GetColumnByName("meta_ms_1001975")->chunk(0));
  TEST_REAL_SIMILAR(errors.Value(3), 1.5)
  const auto& labels = static_cast<const arrow::StringArray&>(*matches->GetColumnByName("meta_label")->chunk(0));
  TEST_EQUAL(labels.GetString(0), "even")
  TEST_TRUE(labels.IsNull(1))
  TEST_EQUAL(matches->GetColumnByName("meta_mixed_2")->null_count(), 15)
  const auto queries = read(path, "queries.parquet");
  TEST_EQUAL(queries->schema()->field(queries->num_columns() - 2)->name(), "meta_charge_state")
  // The manifest describes the columns (name, value type and unit); the descriptors of a run list every descriptor.
  std::ifstream in(fs::path(path) / "manifest.json", std::ios::binary);
  const std::string manifest((std::istreambuf_iterator<char>(in)), {});
  in.close();
  TEST_TRUE(manifest.find("\"column\": \"meta_ms_1001975\",\n        \"name\": \"MS:1001975\",\n        \"type\": 2,\n        \"unit_type\": 0,\n        \"unit\": 169")
            != std::string::npos)
  TEST_TRUE(manifest.find("\"name\": \"rare\"") != std::string::npos)
  TEST_TRUE(manifest.find("\"name\": \"label\"") != manifest.rfind("\"name\": \"label\"")) // as a column and as a descriptor
  // Loading restores every entry with its type and unit.
  ID loaded;
  Native::load(path, loaded);
  const auto& original = data.getRun("typed").getSources()[0].identifications;
  const auto& restored = loaded.getRun("typed").getSources()[0].identifications;
  TEST_EQUAL(restored.size(), 20)
  for (Size i = 0; i < 20; ++i)
  {
    TEST_TRUE(static_cast<const MetaInfoInterface&>(restored[i]) == static_cast<const MetaInfoInterface&>(original[i]))
    TEST_TRUE(static_cast<const MetaInfoInterface&>(restored[i].getMatches()[0]) == static_cast<const MetaInfoInterface&>(original[i].getMatches()[0]))
  }
  TEST_EQUAL(restored[3].getMatches()[0].getMetaValue("MS:1001975").getUnit(), 169)
  // A scan without metadata reads neither the list nor the typed columns.
  Native::ScanOptions options;
  options.projection.metadata = false;
  Size with_metadata = 0;
  Native::scan(path, options, [&](const auto&, const auto& batch) { for (const auto& q : batch) with_metadata += ! q.data.isMetaEmpty(); },
               [&](const auto&, const auto& batch) { for (const auto& m : batch) with_metadata += ! m.data.isMetaEmpty(); });
  TEST_EQUAL(with_metadata, 0)
  // A subset keeps the columns of its input, also where no kept match has a value.
  Native::filter(path, filtered, [](const auto&, const Native::MatchRecord& m) { return m.data.metaValueExists("rare"); }, ID::InferencePolicy::DISCARD);
  TEST_TRUE(read(filtered, "matches.parquet")->schema()->Equals(*matches->schema(), false))
  Native::load(filtered, loaded);
  TEST_EQUAL(loaded.getRun("typed").getNumberOfMatches(), 1)
  TEST_TRUE(static_cast<const MetaInfoInterface&>(loaded.getRun("typed").getSources()[0].identifications[0].getMatches()[0])
            == static_cast<const MetaInfoInterface&>(original[7].getMatches()[0]))
  // A typed value needs a descriptor of its run.
  replaceText(fs::path(path) / "manifest.json", "\"name\": \"label\",\n          \"type\": 0", "\"name\": \"label\",\n          \"type\": 3");
  TEST_EXCEPTION(Exception::InvalidValue, Native::load(path, loaded))
  replaceText(fs::path(path) / "manifest.json", "\"name\": \"label\",\n          \"type\": 3", "\"name\": \"label\",\n          \"type\": 0");
  // The manifest must declare the columns of the tables.
  replaceText(fs::path(path) / "manifest.json", "\"column\": \"meta_label\"", "\"column\": \"meta_other\"");
  TEST_EXCEPTION(Exception::InvalidValue, Native::load(path, loaded))
  replaceText(fs::path(path) / "manifest.json", "\"column\": \"meta_other\",\n        \"name\": \"label\",\n        \"type\": 0",
              "\"column\": \"meta_label\",\n        \"name\": \"label\",\n        \"type\": 3");
  TEST_EXCEPTION(Exception::InvalidValue, Native::inspect(path))
  fs::remove_all(path);
  fs::remove_all(filtered);
  // Without typed columns (as written before they existed), the declaration may be missing.
  ID plain;
  auto& other = plain.addRun("plain");
  other.setPrimaryScore(other.addScore(score));
  ID::MatchData match;
  match.representation = "PEPTIDE";
  other.addMatch(other.addIdentification(other.addSource({}), {}), match, {1.0});
  Native::store(path, plain);
  replaceText(fs::path(path) / "manifest.json", "\"metadata_columns\": {\n    \"queries\": [],\n    \"matches\": []\n  },\n  ", "");
  Native::load(path, loaded);
  TEST_EQUAL(loaded.getRun("plain").getNumberOfMatches(), 1)
  fs::remove_all(path);
}
END_SECTION

START_SECTION([EXTRA] shared tables record the owning run UUID and inference identifier as dictionary-encoded strings)
{
  ID data;
  ID::ScoreDefinition score;
  score.name = "score";
  for (const auto* name : {"A", "B"})
  {
    auto& run = data.addRun(name);
    run.setPrimaryScore(run.addScore(score));
    const auto query = run.addIdentification(run.addSource({}), {});
    ID::MatchData match;
    match.representation = "PEPTIDE";
    run.addMatch(query, match, {1.0});
  }
  const auto a = data.getRun("A").getUuid(), b = data.getRun("B").getUuid();
  ID::InferenceResult result;
  result.identifier = "pooled";
  ID::InferenceInput input;
  input.run_identifier = "A";
  input.run_uuid = a;
  result.inputs.push_back(input);
  data.addInferenceResult(result);
  std::string path;
  NEW_TMP_FILE(path)
  Native::store(path, data);
  const auto read = [](const std::string& file) {
    auto source = arrow::io::ReadableFile::Open(file).ValueOrDie();
    auto content = parquet::arrow::OpenFile(source, arrow::default_memory_pool()).ValueOrDie()->ReadTable().ValueOrDie();
    TEST_TRUE(source->Close().ok())
    return content;
  };
  const auto keys = [](const arrow::ChunkedArray& column) {
    std::vector<std::string> values;
    for (const auto& chunk : column.chunks())
    {
      const auto& encoded = static_cast<const arrow::DictionaryArray&>(*chunk);
      for (int64_t row = 0; row < encoded.length(); ++row)
        values.push_back(static_cast<const arrow::StringArray&>(*encoded.dictionary()).GetString(encoded.GetValueIndex(row)));
    }
    return values;
  };
  const auto key_type = arrow::dictionary(arrow::int32(), arrow::utf8());
  const auto matches = read(path + "/matches.parquet");
  const auto owner = matches->schema()->field(matches->num_columns() - 1);
  TEST_EQUAL(owner->name(), "run_uuid")
  TEST_TRUE(owner->type()->Equals(*key_type))
  TEST_TRUE(keys(*matches->column(matches->num_columns() - 1)) == (std::vector<std::string> {a, b}))
  const auto inputs = read(path + "/inputs.parquet");
  TEST_EQUAL(inputs->schema()->field(inputs->num_columns() - 1)->name(), "inference_identifier")
  TEST_TRUE(keys(*inputs->GetColumnByName("inference_identifier")) == std::vector<std::string> {"pooled"})
  TEST_TRUE(inputs->schema()->GetFieldByName("run_uuid")->type()->Equals(*key_type))
  TEST_TRUE(keys(*inputs->GetColumnByName("run_uuid")) == std::vector<std::string> {a})

  // Plain string keys, as other writers may produce them, are accepted; rows of another run are not.
  const auto rewrite = [&](const std::vector<std::string>& owners) {
    arrow::StringBuilder builder;
    for (const auto& value : owners)
      TEST_TRUE(builder.Append(value).ok())
    std::shared_ptr<arrow::Array> column;
    TEST_TRUE(builder.Finish(&column).ok())
    const auto index = matches->num_columns() - 1;
    const auto table = matches->SetColumn(index, arrow::field("run_uuid", arrow::utf8(), false), std::make_shared<arrow::ChunkedArray>(column)).ValueOrDie();
    auto sink = arrow::io::FileOutputStream::Open(path + "/matches.parquet").ValueOrDie();
    TEST_TRUE(parquet::arrow::WriteTable(*table, arrow::default_memory_pool(), sink, table->num_rows(), parquet::default_writer_properties(),
                                         parquet::ArrowWriterProperties::Builder().store_schema()->build())
                .ok())
    TEST_TRUE(sink->Close().ok())
  };
  rewrite({a, b});
  ID loaded;
  Native::load(path, loaded);
  TEST_TRUE(loaded == data)
  rewrite({a, a});
  TEST_EXCEPTION(Exception::InvalidValue, Native::load(path, loaded))
  fs::remove_all(path);
}
END_SECTION

START_SECTION([EXTRA] score columns are named after their definitions)
{
  ID data;
  auto& run = data.addRun("A");
  const std::vector<std::pair<std::string, std::string>> definitions {{"PEP", "IDPosteriorErrorProbability"},
                                                                      {"PEP", "Percolator"},
                                                                      {"q-value", "Percolator"},
                                                                      {"q value", "Percolator"},
                                                                      {"MS:1002252", "Comet"},
                                                                      {"Posterior Error Probability", ""},
                                                                      {"%%", ""}};
  for (const auto& [name, software] : definitions)
  {
    ID::ScoreDefinition definition;
    definition.name = name;
    definition.software = software;
    run.addScore(definition);
  }
  run.setPrimaryScore(run.getScoreId(0));
  ID::MatchData match;
  match.representation = "PEPTIDE";
  run.addMatch(run.addIdentification(run.addSource({}), {}), match, {0.1, 0.2, 0.01, 0.02, 2.5, 0.3, 1.0});
  std::string path;
  NEW_TMP_FILE(path)
  Native::store(path, data);
  // Lower case, ASCII letters and digits; shared names get the producer, then a number.
  const std::vector<std::string> expected {"score_pep_idposteriorerrorprobability", "score_pep_percolator", "score_q_value_percolator",
                                           "score_q_value_percolator_2", "score_ms_1002252", "score_posterior_error_probability", "score"};
  TEST_TRUE(Native::inspect(path)[0].score_columns == expected)
  std::shared_ptr<arrow::Schema> schema;
  {
    // Scoped, so the file is closed again: Windows cannot remove an open file with the bundle.
    auto source = arrow::io::ReadableFile::Open(path + "/matches.parquet").ValueOrDie();
    schema = parquet::arrow::OpenFile(source, arrow::default_memory_pool()).ValueOrDie()->ReadTable().ValueOrDie()->schema();
    TEST_TRUE(source->Close().ok())
  }
  for (Size i = 0; i < expected.size(); ++i)
    TEST_EQUAL(schema->field(static_cast<int>(14 + i))->name(), expected[i])
  // A projected scan reads a score by its definition, wherever its column is.
  Native::ScanOptions options;
  options.projection.all_scores = false;
  options.projection.score_ids = {4};
  std::optional<double> projected;
  Native::scan(path, options, {}, [&](const std::string&, const std::vector<Native::MatchRecord>& matches) { projected = matches[0].scores[4]; });
  TEST_REAL_SIMILAR(*projected, 2.5)
  // Recorded names must be unique and must not hide a fixed column.
  replaceText(fs::path(path) / "manifest.json", "\"score_ms_1002252\"", "\"charge\"");
  TEST_EXCEPTION(Exception::InvalidValue, Native::inspect(path))
  fs::remove_all(path);
}
END_SECTION

START_SECTION((the score schema is declared once per bundle and checked before writing and scanning))
{
  ID data;
  ID::ScoreDefinition score;
  score.name = "common";
  auto extra = score;
  extra.name = "extra";
  ID::MatchData match;
  match.representation = "PEPTIDE";
  // A scored run with a match, a scoreless catalog with a match, an empty run with the score definitions and an
  // empty run without them.
  auto& a = data.addRun("A");
  a.setPrimaryScore(a.addScore(score));
  a.addScore(extra);
  a.addMatch(a.addIdentification(a.addSource({}), {}), match, {1.0, 2.0});
  auto& catalog = data.addRun("catalog");
  ID::RunSettings settings;
  settings.setMetaValue("identification:catalog", "true");
  catalog.setSettings(settings);
  catalog.addMatch(catalog.addIdentification(catalog.addSource({}), {}), match);
  auto& b = data.addRun("B");
  b.setPrimaryScore(b.addScore(score));
  b.addScore(extra);
  data.addRun("unconfigured");
  std::string directory, filtered;
  NEW_TMP_FILE(directory)
  NEW_TMP_FILE(filtered)
  Native::store(directory, data);
  const auto manifest = fs::path(directory) / "manifest.json";
  const auto read = [](const fs::path& path) {
    std::ifstream in(path, std::ios::binary);
    return std::string((std::istreambuf_iterator<char>(in)), {});
  };
  // The "scored" flags of the runs of a manifest, in order.
  const auto flags = [&](const fs::path& path) {
    const auto text = read(path);
    std::vector<bool> result;
    for (auto at = text.find("\"scored\": "); at != std::string::npos; at = text.find("\"scored\": ", at + 1))
      result.push_back(text.compare(at + 10, 4, "true") == 0);
    return result;
  };
  const std::string original = read(manifest);
  // The manifest declares the schema once, each definition with its column, and the primary score; each run says
  // whether it declares the schema.
  TEST_EQUAL(original.find("\"score_columns\""), std::string::npos)
  TEST_TRUE(original.find("\"scores\": [\n    {\n      \"column\": \"score_common\",\n      \"definition\": {\n        \"name\": \"common\",")
            != std::string::npos)
  TEST_TRUE(original.find("\"primary_score\": 0,") != std::string::npos)
  TEST_TRUE(flags(manifest) == std::vector<bool>({true, false, true, false}))
  ID loaded;
  Native::load(directory, loaded);
  TEST_TRUE(loaded == data)
  const auto descriptors = Native::inspect(directory);
  TEST_EQUAL(descriptors.size(), 4)
  for (Size i = 0; i < descriptors.size(); ++i)
  {
    const bool scored = i == 0 || i == 2;
    TEST_TRUE(descriptors[i].scores == (scored ? a.getScoreDefinitions() : std::vector<ID::ScoreDefinition> {}))
    TEST_TRUE(descriptors[i].score_columns == (scored ? std::vector<std::string> {"score_common", "score_extra"} : std::vector<std::string> {}))
    TEST_EQUAL(descriptors[i].primary_score.has_value(), scored)
  }
  // A subset keeps the flags: run A stays scored without its match.
  Native::filter(directory, filtered, [](const auto&, const auto&) { return false; }, ID::InferencePolicy::DISCARD);
  TEST_TRUE(flags(fs::path(filtered) / "manifest.json") == std::vector<bool>({true, false, true, false}))
  Native::load(filtered, loaded);
  TEST_EQUAL(loaded.getRun("A").getNumberOfMatches(), 0)
  TEST_TRUE(loaded.getRun("A").getScoreDefinitions() == a.getScoreDefinitions())
  TEST_TRUE(loaded.getRun("catalog").getScoreDefinitions().empty())
  fs::remove_all(filtered);
  // A manifest that breaks the score contract fails before any table is read (manifest_only; inspect() fails too),
  // one that does not match the tables when they are read; load() leaves the destination unchanged.
  const auto rejected = [&](const std::string& text, bool manifest_only) {
    {
      std::ofstream out(manifest, std::ios::binary);
      out << text;
    }
    if (manifest_only)
    {
      TEST_EXCEPTION(Exception::InvalidValue, Native::inspect(directory))
    }
    else
    {
      TEST_FALSE(Native::inspect(directory).empty())
    }
    TEST_EXCEPTION(Exception::InvalidValue, Native::scan(directory, {}, {}, {}))
    ID destination;
    destination.addRun("preserved");
    TEST_EXCEPTION(Exception::InvalidValue, Native::load(directory, destination))
    TEST_EQUAL(destination.getRuns().front().getIdentifier(), "preserved")
    TEST_EXCEPTION(Exception::InvalidValue,
                   Native::filter(directory, filtered, [](const auto&, const auto&) { return true; }, ID::InferencePolicy::DISCARD))
    TEST_FALSE(fs::exists(filtered))
  };
  const auto replaced = [](std::string text, const std::string& from, const std::string& to) {
    const auto at = text.find(from);
    if (at == std::string::npos) throw std::runtime_error("test replacement not found");
    return text.replace(at, from.size(), to);
  };
  rejected(replaced(original, "\"scored\": false", "\"scored\": true"), true);  // a scored catalog
  rejected(replaced(original, "\"scored\": true", "\"scored\": false"), true);  // run A with a match, unscored
  rejected(replaced(original, "\"scored\": true", "\"scored\": 1"), true);      // not a flag
  rejected(replaced(original, "\"primary_score\": 0", "\"primary_score\": 2"), true); // outside the schema
  rejected(replaced(original, "\"primary_score\": 0", "\"primary_score\": null"), true); // a schema without primary score
  rejected(replaced(original, "\"name\": \"extra\"", "\"name\": \"common\""), true);  // a definition twice
  rejected(replaced(original, "\"column\": \"score_extra\"", "\"column\": \"score_common\""), true); // a column twice
  // Readers find the score columns of matches.parquet by the names in the manifest.
  rejected(replaced(original, "\"column\": \"score_extra\"", "\"column\": \"score_other\""), false);
  {
    // The manifest without the second score: matches.parquet has a score column more.
    auto text = original;
    const auto entry = text.find("{\n      \"column\": \"score_extra\"");
    const auto begin = text.rfind(',', entry);
    text.erase(begin, text.find("\n    }", entry) + 6 - begin);
    rejected(text, false);
  }
  {
    std::ofstream out(manifest, std::ios::binary);
    out << original;
  }
  Native::load(directory, loaded);
  TEST_TRUE(loaded == data)
  fs::remove_all(directory);
  // A schema needs a scored run, and a primary score needs a schema.
  ID planned;
  auto& empty = planned.addRun("planned");
  empty.setPrimaryScore(empty.addScore(score));
  Native::store(directory, planned);
  TEST_TRUE(flags(manifest) == std::vector<bool>({true}))
  rejected(replaced(read(manifest), "\"scored\": true", "\"scored\": false"), true);
  fs::remove_all(directory);
  ID unscored;
  unscored.addRun("unconfigured");
  Native::store(directory, unscored);
  TEST_TRUE(flags(manifest) == std::vector<bool>({false}))
  rejected(replaced(read(manifest), "\"primary_score\": null", "\"primary_score\": 0"), true);
  fs::remove_all(directory);
  // The runs of a dataset have one score schema.
  score.name = "other";
  score.higher_better = false;
  b.addScore(score);
  TEST_EXCEPTION(Exception::InvalidValue, Native::store(directory, data))
  TEST_FALSE(fs::exists(directory))
}
END_SECTION

START_SECTION((static void store(const std::string&, const IdentificationData&, const Options&)))
{
  Fixture fixture;
  std::string directory;
  NEW_TMP_FILE(directory);
  fs::remove_all(directory);
  Native::store(directory, fixture.data, tiny());
  TEST_TRUE(Native::isNativeFile(directory))
  TEST_TRUE(fs::exists(fs::path(directory) / "queries.parquet"))
  TEST_TRUE(fs::exists(fs::path(directory) / "matches.parquet"))
  TEST_TRUE(fs::exists(fs::path(directory) / "inputs.parquet"))
  TEST_FALSE(fs::exists(fs::path(directory) / "input_members.parquet"))
  TEST_FALSE(fs::exists(fs::path(directory) / "inference.json"))
  ID loaded;
  Native::load(directory, loaded, tiny());
  const auto& run = loaded.getRun("search-one");
  TEST_EQUAL(run.getUuid(), fixture.uuid)
  TEST_EQUAL(run.getNextMatchId(), fixture.data.getRun("search-one").getNextMatchId())
  TEST_EQUAL(run.getNumberOfIdentifications(), 2)
  TEST_EQUAL(run.getNumberOfMatches(), 3)
  TEST_EQUAL(run.getIdentification(fixture.empty).getMatches().size(), 0)
  TEST_EQUAL(run.getIdentification(fixture.query).getSelectedMatch()->value, fixture.selected.value)
  TEST_EQUAL(run.getSources()[0].file.path, "/exact path/ä/sample.raw")
  TEST_EQUAL(run.getSources()[0].file.identifier, "raw-source")
  TEST_EQUAL(run.getSources()[0].file.getMetaValue("run").toIntList().size(), 2)
  TEST_TRUE(run.getScoreDefinitions() == fixture.data.getRun("search-one").getScoreDefinitions())
  const auto& match = run.getMatch(fixture.first);
  TEST_EQUAL(match.representation, fixture.data.getRun("search-one").getMatch(fixture.first).representation)
  TEST_TRUE(match.details == fixture.data.getRun("search-one").getMatch(fixture.first).details)
  TEST_TRUE(match.details->adduct.has_value())
  TEST_FALSE(run.getMatch(fixture.last).details->adduct.has_value())
  TEST_FALSE(run.getMatch(fixture.last).details->formula.has_value())
  TEST_EQUAL(run.getMatch(fixture.last).details->name, "candidate")
  TEST_TRUE(match.sequence_evidence == fixture.data.getRun("search-one").getMatch(fixture.first).sequence_evidence)
  // The databases of the run, with their metadata, in their order (the evidence refers to them by index).
  TEST_TRUE(run.getDatabases() == fixture.data.getRun("search-one").getDatabases())
  TEST_EQUAL(run.getDatabases().at(0).getMetaValue("checksum"), "abc")
  TEST_EQUAL(run.qualify(match.sequence_evidence[1].database, "P1").database, "other")
  TEST_EQUAL(match.peak_annotations[0].annotation, "y7-H2O")
  TEST_FALSE(run.getScores(match)[1].has_value())
  TEST_EQUAL(*run.getScores(fixture.selected)[1], 0.0)
  // A flank that is not known is stored as an empty string and read back as 0.
  TEST_EQUAL(match.sequence_evidence[1].after, 0)
  TEST_TRUE(match.metaValueExists("empty"))
  TEST_EQUAL(match.getMetaValue("empty").valueType(), DataValue::EMPTY_VALUE)
  TEST_EQUAL(match.getMetaValue("empty-list").valueType(), DataValue::STRING_LIST)
  TEST_EQUAL(match.getMetaValue("empty-list").toStringList().size(), 0)
  TEST_EQUAL(static_cast<long long>(match.getMetaValue("integer")), 9223372036854775807LL)
  TEST_EQUAL(std::bit_cast<UInt64>(static_cast<double>(match.getMetaValue("nan"))), UInt64 {0x7ff8000000000031})
  const auto values = match.getMetaValue("double-list").toDoubleList();
  TEST_EQUAL(std::bit_cast<UInt64>(values[0]), UInt64 {0})
  TEST_EQUAL(std::bit_cast<UInt64>(values[1]), UInt64 {0x8000000000000000})
  TEST_EQUAL(std::bit_cast<UInt64>(values[2]), UInt64 {0x7ff8000000000042})
  TEST_EQUAL(match.getMetaValue("double-list").getUnit(), 1000001)
  TEST_EQUAL(match.getMetaValue("double-list").getUnitType(), DataValue::MS_ONTOLOGY)
  TEST_EQUAL(run.getDatabaseSequences()->at(0).description, "parent description")
  TEST_TRUE(loaded.getRun("empty-compounds").getDatabaseSequences().has_value())
  TEST_EQUAL(loaded.getRun("empty-compounds").getDatabaseSequences()->size(), 0)
  TEST_EQUAL(loaded.getInferenceResults()[0].inputs[0].run_uuid, fixture.uuid)
  TEST_EQUAL(loaded.getInferenceResults()[0].inputs[0].selection, "all candidates")
  TEST_EQUAL(loaded.getInferenceResults()[0].inputs[1].run_uuid, "11111111-1111-4111-8111-111111111111")
  TEST_EXCEPTION(Exception::InvalidValue, Native::store(directory, fixture.data))
  fs::remove_all(directory);
}
END_SECTION

START_SECTION((static ScanStatistics scan(const std::string&, const ScanOptions&, const QueryCallback&, const MatchCallback&)))
{
  Fixture fixture;
  std::string directory;
  NEW_TMP_FILE(directory);
  fs::remove_all(directory);
  Native::store(directory, fixture.data, tiny());
  const auto headers = Native::inspect(directory);
  TEST_EQUAL(headers.size(), 2)
  TEST_EQUAL(headers[0].query_count, 2)
  TEST_EQUAL(headers[0].match_count, 3)
  auto single = Native::loadRun(directory, fixture.uuid, tiny());
  TEST_EQUAL(single.getNumberOfMatches(), 3)
  Native::ScanOptions scan;
  scan.buffering = tiny();
  scan.runs = {fixture.uuid};
  scan.validate_unique_ids = true;
  scan.projection.molecule = false;
  scan.projection.evidence = false;
  scan.projection.annotations = false;
  scan.projection.metadata = false;
  scan.projection.all_scores = false;
  scan.projection.score_ids = {1};
  Size query_count = 0, match_count = 0;
  double sum = 0;
  auto statistics = Native::scan(
    directory, scan,
    [&](const std::string& uuid, const std::vector<Native::QueryRecord>& records) {
      TEST_EQUAL(uuid, fixture.uuid) TEST_EQUAL(records.size(), 1) query_count += records.size();
    },
    [&](const std::string& uuid, const std::vector<Native::MatchRecord>& records) {
      TEST_EQUAL(uuid, fixture.uuid) TEST_EQUAL(records.size(), 1) for (const auto& m : records)
      {
        ++match_count;
        TEST_TRUE(m.data.representation.empty())
        TEST_TRUE(m.data.sequence_evidence.empty()) TEST_FALSE(m.scores[0].has_value()) if (m.scores[1]) sum += *m.scores[1];
      }
    });
  TEST_EQUAL(query_count, 2)
  TEST_EQUAL(match_count, 3)
  TEST_REAL_SIMILAR(sum, 0.01)
  TEST_EQUAL(statistics.queries, 2)
  TEST_EQUAL(statistics.matches, 3)
  TEST_TRUE(statistics.descriptor_bytes > 0)
  scan.runs.clear(); // The same projection also applies to empty, unconfigured runs.
  auto all_runs = Native::scan(directory, scan, {}, {});
  TEST_EQUAL(all_runs.matches, 3)
  // Even empty, unconfigured runs share the physical match table.
  auto placeholder = Native::loadRun(directory, "empty-compounds", tiny());
  TEST_TRUE(placeholder.getScoreDefinitions().empty())
  TEST_FALSE(placeholder.getPrimaryScore().has_value())
  fs::remove(fs::path(directory) / "matches.parquet");
  ID old;
  old.addRun("destination");
  TEST_EXCEPTION(Exception::InvalidValue, Native::load(directory, old, tiny()))
  TEST_EQUAL(old.getRuns().front().getIdentifier(), "destination")
  fs::remove_all(directory);
}
END_SECTION

START_SECTION(
  (static void filter(const std::string&, const std::string&, const MatchPredicate&, IdentificationData::InferencePolicy, bool, const Options&)))
{
  Fixture fixture;
  std::string input, preserved, discarded, selected;
  NEW_TMP_FILE(input);
  fs::remove_all(input);
  NEW_TMP_FILE(preserved);
  fs::remove_all(preserved);
  NEW_TMP_FILE(discarded);
  fs::remove_all(discarded);
  NEW_TMP_FILE(selected);
  fs::remove_all(selected);
  Native::store(input, fixture.data, tiny());
  Native::MatchPredicate keep_first = [&](const std::string&, const Native::MatchRecord& m) { return m.match_id == fixture.first.value; };
  Native::filter(input, preserved, keep_first, ID::InferencePolicy::PRESERVE, false, tiny());
  ID reduced;
  Native::load(preserved, reduced, tiny());
  auto& run = reduced.getRun("search-one");
  TEST_EQUAL(run.getUuid(), fixture.uuid)
  TEST_EQUAL(run.getNumberOfIdentifications(), 1)
  TEST_EQUAL(run.getNumberOfMatches(), 1)
  TEST_EQUAL(run.getMatch(fixture.first).getId().value, fixture.first.value)
  TEST_FALSE(run.getIdentification(fixture.query).getSelectedMatch().has_value())
  TEST_TRUE(run.findMatch(fixture.selected) == nullptr)
  TEST_EQUAL(reduced.getInferenceResults()[0].inputs[0].run_uuid, fixture.uuid)
  TEST_EQUAL(reduced.getInferenceResults()[0].inputs[0].selection, "all candidates")
  auto appended = run.addMatch(fixture.query, run.getMatch(fixture.first).getData(), {40.0, 0.02});
  TEST_TRUE(appended.value > fixture.last.value)
  Native::filter(input, discarded, keep_first, ID::InferencePolicy::DISCARD, true, tiny());
  Native::load(discarded, reduced, tiny());
  TEST_EQUAL(reduced.getInferenceResults().size(), 0)
  TEST_EQUAL(reduced.getRun("search-one").getNumberOfIdentifications(), 2)
  TEST_FALSE(fs::exists(fs::path(discarded) / "inference"))
  Native::MatchPredicate keep_selected = [&](const std::string&, const Native::MatchRecord& m) { return m.match_id == fixture.selected.value; };
  Native::filter(input, selected, keep_selected, ID::InferencePolicy::PRESERVE, true, tiny());
  Native::load(selected, reduced, tiny());
  TEST_EQUAL(reduced.getRun("search-one").getIdentification(fixture.query).getSelectedMatch()->value, fixture.selected.value)
  for (const auto& path : {input, preserved, discarded, selected})
    fs::remove_all(path);
}
END_SECTION

START_SECTION((write failures and callback exceptions never publish a dataset))
{
  Fixture fixture;
  std::string input, callback_output, text_output, size_output;
  NEW_TMP_FILE(input);
  fs::remove_all(input);
  NEW_TMP_FILE(callback_output);
  fs::remove_all(callback_output);
  NEW_TMP_FILE(text_output);
  fs::remove_all(text_output);
  NEW_TMP_FILE(size_output);
  fs::remove_all(size_output);
  Native::store(input, fixture.data, tiny());
  Native::MatchPredicate throwing = [](const std::string&, const Native::MatchRecord&) -> bool { throw std::runtime_error("callback"); };
  TEST_EXCEPTION(std::runtime_error, Native::filter(input, callback_output, throwing, ID::InferencePolicy::PRESERVE, false, tiny()))
  TEST_FALSE(fs::exists(callback_output))
  Native::ScanOptions options;
  options.buffering = tiny();
  Native::MatchCallback throwing_scan = [](const std::string&, const std::vector<Native::MatchRecord>&) { throw std::runtime_error("callback"); };
  TEST_EXCEPTION(std::runtime_error, Native::scan(input, options, {}, throwing_scan))
  ID bad;
  auto& run = bad.addRun("bad");
  ID::ScoreDefinition score;
  score.name = "score";
  run.setPrimaryScore(run.addScore(score));
  auto source = run.addSource(ID::SourceFile {});
  auto query = run.addIdentification(source, ID::Observation {});
  ID::MatchData bytes;
  bytes.representation = std::string("invalid\xc0\x80", 9);
  run.addMatch(query, bytes, {1.0});
  TEST_EXCEPTION(Exception::InvalidValue, Native::store(text_output, bad, tiny()))
  TEST_FALSE(fs::exists(text_output))
  auto small = tiny();
  small.max_record_bytes = 8;
  TEST_EXCEPTION(Exception::InvalidValue, Native::store(size_output, fixture.data, small))
  TEST_FALSE(fs::exists(size_output))
  fs::remove_all(input);
}
END_SECTION

START_SECTION((invalid descriptors fail transactionally))
{
  Fixture fixture;
  std::string directory;
  NEW_TMP_FILE(directory);
  fs::remove_all(directory);
  Native::store(directory, fixture.data, tiny());
  ID destination;
  destination.addRun("original");
  const auto original_uuid = destination.getRuns().front().getUuid();
  replaceText(fs::path(directory) / "manifest.json", "\"next_match_id\": 4", "\"next_match_id\": 2");
  TEST_EXCEPTION(Exception::InvalidValue, Native::load(directory, destination, tiny()))
  TEST_EQUAL(destination.getRuns().front().getUuid(), original_uuid)
  replaceText(fs::path(directory) / "manifest.json", "\"next_match_id\": 2", "\"next_match_id\": 4");
  replaceText(fs::path(directory) / "manifest.json", "\"unit_type\": 2", "\"unit_type\": 4294967298");
  TEST_EXCEPTION(Exception::InvalidValue, Native::load(directory, destination, tiny()))
  TEST_EQUAL(destination.getRuns().front().getUuid(), original_uuid)
  fs::remove_all(directory);
}
END_SECTION

START_SECTION((scoreless catalog runs share the score columns of scored runs))
{
  ID data;
  ID::ScoreDefinition definition;
  definition.name = "hyperscore";
  // Write the catalog first and last, so it opens and appends to the shared tables.
  for (const std::string name : {"catalog-before", "search", "catalog-after"})
  {
    auto& run = data.addRun(name, ID::MoleculeKind::OLIGONUCLEOTIDE);
    const bool catalog = name != "search";
    if (catalog)
    {
      ID::RunSettings settings;
      settings.setMetaValue("identification:catalog", "true");
      run.setSettings(settings);
    }
    else
      run.setPrimaryScore(run.addScore(definition));
    const auto source = run.addSource({});
    for (Size i = 0; i < 3; ++i)
    {
      ID::Observation observation;
      observation.data_id = "item=" + std::to_string(i);
      const auto query = run.addIdentification(source, observation);
      ID::MatchData match;
      match.encoding = ID::Encoding::NA_SEQUENCE;
      match.representation = "AUGC";
      if (catalog) run.addMatch(query, match);
      else
        run.addMatch(query, match, {double(i)});
    }
  }
  for (const auto& options : {Native::Options {}, tiny()})
  {
    std::string path;
    NEW_TMP_FILE(path)
    Native::store(path, data, options);
    ID loaded;
    Native::load(path, loaded, options);
    TEST_EQUAL(loaded.getRuns().size(), 3)
    for (const auto& run : loaded.getRuns())
    {
      TEST_EQUAL(run.getNumberOfMatches(), 3)
      const bool catalog = run.getIdentifier() != "search";
      TEST_EQUAL(run.getScoreDefinitions().size(), catalog ? 0 : 1)
      if (! catalog)
      {
        const auto& match = run.getSources()[0].identifications[2].getMatches()[0];
        TEST_REAL_SIMILAR(*run.getScore(match.getId(), *run.getPrimaryScore()), 2.0)
      }
    }
    Size matches = 0;
    const auto statistics = Native::scan(path, {}, {}, [&](const std::string&, const std::vector<Native::MatchRecord>& records) {
      matches += records.size();
    });
    TEST_EQUAL(matches, 9)
    TEST_EQUAL(statistics.matches, 9)
    fs::remove_all(path);
  }

  // A run without score definitions leaves the shared score columns null. Every reader rejects a bundle whose
  // catalog row has a score value, also with a projection without scores.
  std::string path, filtered;
  NEW_TMP_FILE(path)
  NEW_TMP_FILE(filtered)
  Native::store(path, data);
  {
    auto source = arrow::io::ReadableFile::Open(path + "/matches.parquet").ValueOrDie();
    auto table = parquet::arrow::OpenFile(source, arrow::default_memory_pool()).ValueOrDie()->ReadTable().ValueOrDie();
    TEST_TRUE(source->Close().ok())
    const int index = table->schema()->GetFieldIndex("score_hyperscore");
    const auto scores = arrow::Concatenate(table->column(index)->chunks()).ValueOrDie();
    const auto& values = static_cast<const arrow::DoubleArray&>(*scores);
    arrow::DoubleBuilder builder;
    for (int64_t row = 0; row < values.length(); ++row)
      TEST_TRUE((row + 1 == values.length() ? builder.Append(1.0) : values.IsNull(row) ? builder.AppendNull() : builder.Append(values.Value(row))).ok())
    TEST_TRUE(values.IsNull(values.length() - 1)) // the last row of catalog-after
    std::shared_ptr<arrow::Array> tampered;
    TEST_TRUE(builder.Finish(&tampered).ok())
    table = table->SetColumn(index, table->schema()->field(index), std::make_shared<arrow::ChunkedArray>(tampered)).ValueOrDie();
    auto sink = arrow::io::FileOutputStream::Open(path + "/matches.parquet").ValueOrDie();
    TEST_TRUE(parquet::arrow::WriteTable(*table, arrow::default_memory_pool(), sink, table->num_rows(), parquet::default_writer_properties(),
                                         parquet::ArrowWriterProperties::Builder().store_schema()->build())
                .ok())
    TEST_TRUE(sink->Close().ok())
  }
  Native::ScanOptions keys;
  keys.projection.molecule = keys.projection.evidence = keys.projection.annotations = keys.projection.metadata = false;
  keys.projection.all_scores = false;
  ID loaded;
  TEST_EXCEPTION(Exception::InvalidValue, Native::load(path, loaded))
  TEST_EXCEPTION(Exception::InvalidValue, Native::loadRun(path, "catalog-after"))
  TEST_EXCEPTION(Exception::InvalidValue, Native::scan(path, {}, {}, {}))
  TEST_EXCEPTION(Exception::InvalidValue, Native::scan(path, keys, {}, {}))
  TEST_EXCEPTION(Exception::InvalidValue, Native::filter(path, filtered, [](const auto&, const auto&) { return true; }, ID::InferencePolicy::DISCARD))
  TEST_FALSE(fs::exists(filtered))
  for (const auto& options : {Native::ScanOptions {}, keys})
  {
    const auto stream = IdentificationDataArrow::matchStream(path, options)->ToTable();
    TEST_FALSE(stream.ok())
    TEST_TRUE(stream.status().message().find("Score value in run catalog-after, which has no score definitions") != std::string::npos)
  }
  // The other runs are read as before.
  TEST_EQUAL(Native::loadRun(path, "search").getNumberOfMatches(), 3)
  keys.runs = {"catalog-before", "search"};
  TEST_EQUAL(Native::scan(path, keys, {}, {}).matches, 6)
  TEST_EQUAL(IdentificationDataArrow::matchStream(path, keys)->ToTable().ValueOrDie()->num_rows(), 6)
  fs::remove_all(path);
}
END_SECTION

START_SECTION((empty datasets and absent database sequences remain distinct))
{
  ID empty;
  std::string directory;
  NEW_TMP_FILE(directory);
  fs::remove_all(directory);
  Native::store(directory, empty, tiny());
  ID loaded;
  loaded.addRun("replace");
  Native::load(directory, loaded);
  TEST_TRUE(loaded.getRuns().empty())
  TEST_TRUE(loaded.getInferenceResults().empty())
  TEST_TRUE(Native::inspect(directory).empty())
  Native::ScanOptions scan;
  const auto statistics = Native::scan(directory, scan, {}, {});
  TEST_EQUAL(statistics.queries, 0)
  fs::remove_all(directory);
}
END_SECTION

START_SECTION(([EXTRA] Writer: records of scan() written run by run give the stored dataset))
{
  Fixture fixture;
  std::string stored, written;
  NEW_TMP_FILE(stored)
  NEW_TMP_FILE(written)
  Native::store(stored, fixture.data);
  std::map<std::string, std::vector<Native::QueryRecord>> queries;
  std::map<std::string, std::vector<Native::MatchRecord>> matches;
  Native::scan(
    stored, {}, [&](const std::string& uuid, const std::vector<Native::QueryRecord>& batch) { queries[uuid].insert(queries[uuid].end(), batch.begin(), batch.end()); },
    [&](const std::string& uuid, const std::vector<Native::MatchRecord>& batch) { matches[uuid].insert(matches[uuid].end(), batch.begin(), batch.end()); });
  {
    Native::Writer writer(written, fixture.data.getScoreDefinitions(), tiny());
    for (const auto& run : fixture.data.getRuns())
    {
      auto shell = run;
      shell.eraseIdentifications([](const ID::Identification&) { return true; });
      writer.beginRun(shell);
      for (const auto& query : queries[run.getUuid()])
      {
        std::vector<Native::MatchRecord> candidates;
        for (const auto& match : matches[run.getUuid()])
          if (match.query_id == query.query_id) candidates.push_back(match);
        writer.add(query, candidates);
      }
      writer.endRun();
    }
    for (const auto& result : fixture.data.getInferenceResults())
      writer.addInferenceResult(result);
    writer.close();
    TEST_EXCEPTION(Exception::InvalidValue, writer.endRun())
  }
  ID loaded;
  Native::load(written, loaded);
  // DataValue never compares NaN as equal, so the NaN metadata of the fixture is compared bit by bit, and the
  // datasets without it by value.
  Size checked = 0;
  for (const auto& source : loaded.getRun("search-one").getSources())
    for (const auto& query : source.identifications)
      for (const auto& match : query.getMatches())
      {
        ++checked;
        TEST_EQUAL(std::bit_cast<UInt64>(static_cast<double>(match.getMetaValue("nan"))), UInt64 {0x7ff8000000000031})
        const auto values = match.getMetaValue("double-list").toDoubleList();
        TEST_EQUAL(values.size(), 4)
        TEST_EQUAL(std::bit_cast<UInt64>(values[1]), UInt64 {0x8000000000000000})
        TEST_EQUAL(std::bit_cast<UInt64>(values[2]), UInt64 {0x7ff8000000000042})
        TEST_EQUAL(match.getMetaValue("double-list").getUnit(), 1000001)
      }
  TEST_EQUAL(checked, 3)
  const auto withoutNaN = [](ID data) {
    data.getRun("search-one").transformMatches([](ID::MatchData& match) {
      match.removeMetaValue("nan");
      match.removeMetaValue("double-list");
    });
    return data;
  };
  TEST_TRUE(withoutNaN(loaded) == withoutNaN(fixture.data))
  fs::remove_all(stored);
  fs::remove_all(written);
}
END_SECTION

START_SECTION(([EXTRA] Writer: invalid records and runs are rejected and leave no bundle))
{
  Fixture fixture;
  auto shell = fixture.data.getRun("search-one");
  shell.eraseIdentifications([](const ID::Identification&) { return true; });
  const auto scores = fixture.data.getScoreDefinitions();
  const auto query = [](UInt64 id, std::optional<UInt64> selected = std::nullopt) {
    Native::QueryRecord q;
    q.query_id = id;
    q.data.data_id = "scan=" + std::to_string(id);
    q.selected_match_id = selected;
    return q;
  };
  const auto match = [](UInt64 id, UInt64 query_id) {
    Native::MatchRecord m;
    m.match_id = id;
    m.query_id = query_id;
    m.data.representation = "PEPTIDE";
    m.scores = {1.0, std::nullopt};
    return m;
  };
  std::string path;
  NEW_TMP_FILE(path)
  const auto rejected = [&](const std::function<void(Native::Writer&)>& steps, const Native::Options& options = Native::Options {}) {
    {
      Native::Writer writer(path, scores, options);
      TEST_EXCEPTION(Exception::InvalidValue, steps(writer))
      // After an error the writer accepts nothing more.
      TEST_EXCEPTION(Exception::InvalidValue, writer.close())
    }
    TEST_FALSE(fs::exists(path))
  };
  rejected([&](Native::Writer& w) { w.add(query(1), {}); });                          // no run
  rejected([&](Native::Writer& w) { w.beginRun(fixture.data.getRun("search-one")); }); // a run with identifications
  rejected([&](Native::Writer& w) {
    auto other = shell;
    ID::ScoreDefinition extra;
    extra.name = "extra score";
    other.addScore(extra);
    w.beginRun(other); // score definitions differ from the schema of the writer
  });
  rejected([&](Native::Writer& w) {
    // The first scored run selects the primary score of the bundle.
    ID::Run other("other search");
    for (const auto& definition : scores)
      other.addScore(definition);
    other.setPrimaryScore(other.getScoreId(1));
    w.beginRun(shell);
    w.beginRun(other);
  });
  rejected([&](Native::Writer& w) {
    w.beginRun(ID::Run("planned")); // no run declares the score schema of the writer
    w.close();
  });
  rejected([&](Native::Writer& w) {
    w.beginRun(shell);
    w.add(query(1, 2), {match(1, 1)}); // selected match not among the matches
  });
  rejected([&](Native::Writer& w) {
    w.beginRun(shell);
    w.add(query(1), {match(1, 2)}); // match of another query
  });
  rejected([&](Native::Writer& w) {
    w.beginRun(shell);
    auto q = query(1);
    q.source_id = 7;
    w.add(q, {});
  });
  rejected([&](Native::Writer& w) {
    w.beginRun(shell);
    auto m = match(1, 1);
    m.scores = {std::nullopt, 1.0}; // no primary score
    w.add(query(1), {m});
  });
  rejected([&](Native::Writer& w) {
    w.beginRun(shell);
    w.add(query(1), {match(1, 1)});
    w.add(query(2), {match(1, 2)});
    w.endRun(); // duplicate match ID
  });
  // A bundle stores the queries of a run in the order of their sources, so a source after a later one is rejected:
  // while the first row group is buffered, and after the layout is chosen.
  auto two_sources = shell;
  ID::SourceFile second;
  second.identifier = "second-source";
  two_sources.addSource(second);
  const auto decreasing = [&](Native::Writer& w) {
    w.beginRun(two_sources);
    auto q = query(1);
    q.source_id = 1;
    w.add(q, {match(1, 1)});
    w.add(query(2), {match(2, 2)}); // source 0 after source 1
  };
  Native::Options streaming;
  streaming.row_group_rows = 1; // the layout is chosen with the first query
  rejected(decreasing);
  rejected(decreasing, streaming);
  // Nor does it replace an existing bundle.
  Native::store(path, fixture.data);
  {
    streaming.replace_existing = true;
    Native::Writer writer(path, scores, streaming);
    TEST_EXCEPTION(Exception::InvalidValue, decreasing(writer))
  }
  TEST_EQUAL(Native::loadRun(path, "search-one").getNumberOfIdentifications(), fixture.data.getRun("search-one").getNumberOfIdentifications())
  fs::remove_all(path);
  // Destroyed before close(): no bundle.
  {
    Native::Writer writer(path, scores);
    writer.beginRun(shell);
    writer.add(query(1), {match(1, 1)});
  }
  TEST_FALSE(fs::exists(path))
  // Counters are raised above the written IDs.
  {
    Native::Writer writer(path, scores);
    writer.beginRun(shell);
    writer.add(query(40), {match(50, 40)});
    writer.close();
  }
  const auto run = Native::loadRun(path, "search-one");
  TEST_EQUAL(run.getNextQueryId(), 41)
  TEST_EQUAL(run.getNextMatchId(), 51)
  fs::remove_all(path);
}
END_SECTION

START_SECTION(([EXTRA] Writer: typed metadata columns are chosen from the first row group))
{
  ID::ScoreDefinition definition;
  definition.name = "score";
  ID::Run shell("layout", ID::MoleculeKind::PEPTIDE);
  shell.setPrimaryScore(shell.addScore(definition));
  shell.addSource({});
  Native::Options options;
  options.row_group_rows = 10;
  std::string path;
  NEW_TMP_FILE(path)
  {
    Native::Writer writer(path, {definition}, options);
    writer.beginRun(shell);
    for (UInt64 i = 1; i <= 30; ++i)
    {
      Native::QueryRecord q;
      q.query_id = i;
      q.data.data_id = "scan=" + std::to_string(i);
      Native::MatchRecord m;
      m.match_id = i;
      m.query_id = i;
      m.data.representation = "PEPTIDE";
      m.data.setMetaValue(i <= 10 ? "writer_early" : "writer_late", static_cast<int>(i));
      m.scores = {double(i)};
      writer.add(q, {m});
    }
    writer.close();
  }
  {
    auto source = arrow::io::ReadableFile::Open(path + "/matches.parquet").ValueOrDie();
    const auto schema = parquet::arrow::OpenFile(source, arrow::default_memory_pool()).ValueOrDie()->ReadTable().ValueOrDie()->schema();
    TEST_TRUE(source->Close().ok())
    TEST_EQUAL(schema->GetFieldIndex("meta_writer_early") >= 0, true)
    TEST_EQUAL(schema->GetFieldIndex("meta_writer_late"), -1)
  }
  const auto run = Native::loadRun(path, "layout");
  TEST_EQUAL(run.getNumberOfMatches(), 30)
  TEST_EQUAL(run.getMatch(ID::MatchId {3}).getMetaValue("writer_early"), 3)
  TEST_EQUAL(run.getMatch(ID::MatchId {25}).getMetaValue("writer_late"), 25)
  fs::remove_all(path);
}
END_SECTION

START_SECTION(([EXTRA] an existing bundle is replaced in place; files of the user are kept, parent directories created))
{
  Fixture fixture;
  std::string base;
  NEW_TMP_FILE(base)
  base += "_dir";
  const std::string path = base + "/new/parent/x.idparquet";
  Native::store(path, fixture.data); // creates the parent directories
  std::ofstream(path + "/notes.txt") << "user data";
  fs::create_directories(path + "/plots");
  std::ofstream(path + "/plots/plot.txt") << "plot";
  TEST_EXCEPTION(Exception::InvalidValue, Native::store(path, fixture.data))
  Native::Options replace;
  replace.replace_existing = true;
  Native::store(path, fixture.data, replace);
  const auto kept = [&]() {
    // one directory: neither a staging directory nor the previous bundle is left beside it
    return std::distance(fs::directory_iterator(base + "/new/parent"), fs::directory_iterator()) == 1 && fs::exists(path + "/notes.txt")
           && fs::exists(path + "/plots/plot.txt");
  };
  TEST_TRUE(kept())
  // Filter with the input as output: its files must be closed before the directory is replaced (Windows).
  for (const Size threads : {1, 2})
  {
    replace.threads = threads;
    Native::filter(path, path, [](const auto&, const Native::MatchRecord&) { return true; }, ID::InferencePolicy::PRESERVE, true, replace);
    ID loaded;
    Native::load(path, loaded);
    // (the metadata of the fixture has NaN values, so the datasets do not compare equal)
    TEST_EQUAL(loaded.getRun("search-one").getNumberOfMatches(), fixture.data.getRun("search-one").getNumberOfMatches())
    TEST_EQUAL(loaded.getRun("search-one").getNumberOfIdentifications(), fixture.data.getRun("search-one").getNumberOfIdentifications())
    TEST_EQUAL(loaded.getInferenceResults().size(), fixture.data.getInferenceResults().size())
    TEST_TRUE(kept())
  }
  Native::filter(path, path, [](const auto&, const Native::MatchRecord&) { return false; }, ID::InferencePolicy::DISCARD, false, replace);
  TEST_EQUAL(Native::loadRun(path, "search-one").getNumberOfMatches(), 0)
  TEST_TRUE(kept())
  fs::remove_all(base);
}
END_SECTION

END_TEST
