// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// $Maintainer: Timo Sachsenberg $
#include "IdentificationDataMatchTable.h"

#include <OpenMS/CONCEPT/UniqueIdGenerator.h>
#include <OpenMS/FORMAT/IdentificationDataFile.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <deque>
#include <exception>
#include <fstream>
#include <future>
#include <limits>
#include <optional>
#include <set>
#include <system_error>
#include <thread>
#include <unordered_set>

namespace OpenMS
{
namespace
{
  namespace IO = Internal::IdentificationDataIO;
  namespace fs = std::filesystem;
  using ID = IdentificationData;
  using File = IdentificationDataFile;
  using IO::append;
  using IO::appendText;
  using IO::check;
  using IO::invalid;
  using IO::Json;
  using IO::number;
  using IO::optionalNumber;
  using IO::text;
  using IO::appendOptional;
  using IO::flank;
  using IO::matchBytes;
  using IO::matchSchema;
  using IO::MatchView;
  using IO::projectedMatchColumns;
  using IO::writeMatch;
  const std::string FORMAT = "OpenMS.IdentificationData";

  [[noreturn]] void fileError(const fs::path& path, const std::string& message)
  { throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, from_path(path), message); }

  bool replaceableBundle(const fs::path& path)
  {
    try
    {
      return File::isNativeFile(from_path(path));
    }
    catch (const Exception::BaseException&)
    {
      return false; // a malformed manifest is not ours to delete
    }
  }

  /// Renames, retrying briefly: on Windows a scanner or indexer may still hold a handle.
  std::error_code renameWithRetry(const fs::path& from, const fs::path& to)
  {
    std::error_code ec;
    for (int attempt = 0; attempt < 5; ++attempt)
    {
      fs::rename(from, to, ec);
      if (! ec) return ec;
      std::this_thread::sleep_for(std::chrono::milliseconds(50 * (attempt + 1)));
    }
    return ec;
  }

  // All outputs remain private until every table is closed and the manifest is written.
  class StagedDirectory
  {
  public:
    StagedDirectory(const std::string& target, bool replace_existing): target_(to_path(target)), replace_(replace_existing)
    {
      if (! target_.empty() && ! target_.has_filename()) target_ = target_.parent_path(); // "out.idparquet/"
      if (target_.empty()) invalid("Output destination is empty");
      std::error_code ec;
      const bool exists = fs::exists(target_, ec);
      if (ec) fileError(target_, ec.message());
      if (exists && ! (replace_ && replaceableBundle(target_)))
        invalid(replace_ ? "Output destination exists and is not a native identification bundle" : "Output destination already exists");
      fs::path parent = target_.parent_path();
      if (parent.empty()) parent = ".";
      if (! fs::is_directory(parent, ec)) fileError(parent, "Output parent directory does not exist");
      // A previous interrupted process may leave a private staging directory.
      // Reserve a fresh name atomically without modifying another writer's data.
      for (Size attempt = 0; attempt < 100; ++attempt)
      {
        path = sibling(".tmp-");
        if (fs::create_directory(path, ec)) return;
        if (ec) fileError(path, ec.message());
      }
      invalid("Cannot create staging directory");
    }
    ~StagedDirectory()
    {
      if (! published_)
      {
        std::error_code ec;
        fs::remove_all(path, ec);
      }
    }
    void publish()
    {
      std::error_code ec;
      const bool exists = fs::exists(target_, ec);
      if (ec) fileError(target_, ec.message());
      if (! exists)
      {
        ec = renameWithRetry(path, target_);
        if (ec) fileError(target_, ec.message());
        published_ = true;
        return;
      }
      if (! replace_ || ! replaceableBundle(target_)) invalid("Output destination appeared while writing");
      // Move the previous bundle aside, publish, then delete it. If publication fails, restore it.
      const fs::path previous = sibling(".old-");
      ec = renameWithRetry(target_, previous);
      if (ec) fileError(target_, "Cannot replace the existing bundle: " + ec.message());
      ec = renameWithRetry(path, target_);
      if (ec)
      {
        std::error_code restore;
        fs::rename(previous, target_, restore);
        fileError(target_, ec.message());
      }
      published_ = true;
      fs::remove_all(previous, ec); // best effort; the new bundle is already published
    }
    fs::path path;

  private:
    fs::path sibling(const std::string& infix) const
    {
      fs::path parent = target_.parent_path();
      if (parent.empty()) parent = ".";
      return parent / to_path(from_path(target_.filename()) + infix + std::to_string(UniqueIdGenerator::getUniqueId()));
    }
    fs::path target_;
    bool replace_ = false;
    bool published_ = false;
  };
  /// Columns of queries.parquet before the typed metadata columns.
  constexpr Size QUERY_FIXED_COLUMNS = 7;
  /// The columns of queries.parquet: fixed columns, then typed metadata columns (the run_uuid column of a shared table follows).
  std::shared_ptr<arrow::Schema> querySchema(const IO::MetadataColumns& metadata)
  {
    std::vector<std::shared_ptr<arrow::Field>> fields {
      arrow::field("query_id", arrow::uint64(), false), arrow::field("source_id", arrow::uint32(), false), arrow::field("data_id", arrow::utf8(), false),
      arrow::field("rt", arrow::float64()),           arrow::field("mz", arrow::float64()),              arrow::field("selected_match_id", arrow::uint64()),
      arrow::field("metadata", IO::metadataType(), false)};
    for (const auto& field : metadata.fields())
      fields.push_back(field);
    return arrow::schema(fields);
  }
  /// The typed metadata columns of a table ("queries" or "matches") that a manifest declares.
  std::shared_ptr<const IO::MetadataColumns> metadataColumns(const Json& manifest, const char* table)
  {
    auto columns = std::make_shared<IO::MetadataColumns>();
    if (manifest.contains("metadata_columns")) columns->load(manifest.at("metadata_columns").at(table));
    return columns;
  }
  /// The score schema of a bundle (manifest "scores" and "primary_score"): the ordered score definitions that every
  /// scored run declares, the names of their columns in matches.parquet and the primary score.
  struct ScoreSchema
  {
    std::vector<ID::ScoreDefinition> definitions;
    std::vector<std::string> columns;
    std::optional<UInt32> primary;
  };
  /// The score schema of a manifest. A schema has a primary score, and only a schema does.
  ScoreSchema scoreSchema(const Json& manifest)
  {
    const auto& scores = manifest.at("scores");
    if (! scores.is_array()) invalid("The PSM score schema must be an array");
    ScoreSchema schema;
    for (const auto& score : scores)
    {
      schema.columns.push_back(score.at("column").get<std::string>());
      auto definition = IO::readScoreJson(score.at("definition"));
      // A run holds each definition once (Run::addScore() returns an equal one), so it could not declare the schema.
      if (std::find(schema.definitions.begin(), schema.definitions.end(), definition) != schema.definitions.end())
        invalid("Duplicate PSM score definition '" + definition.name + "'");
      schema.definitions.push_back(std::move(definition));
    }
    const auto& primary = manifest.at("primary_score");
    if (! primary.is_null()) schema.primary = IO::integer<UInt32>(primary);
    if (schema.primary.has_value() == schema.definitions.empty())
      invalid(schema.primary ? "A primary PSM score needs a score schema" : "A PSM score schema must select a primary score");
    if (schema.primary && *schema.primary >= schema.definitions.size()) invalid("Primary PSM score is outside the declared schema");
    return schema;
  }
  /// Reader options with the layout of the shared tables of a manifest; returns its score schema.
  ScoreSchema readLayout(const Json& manifest, IO::Options& io);
  using IO::validateJsonText;
  Json readManifest(const std::string& path)
  try
  {
    std::ifstream in(to_path(path) / "manifest.json", std::ios::binary);
    if (! in) invalid("Cannot open manifest.json");
    Json manifest;
    try
    {
      in >> manifest;
    }
    catch (const Json::exception& e)
    {
      invalid(e.what());
    }
    validateJsonText(manifest);
    if (manifest.at("format") != FORMAT || IO::integer<unsigned>(manifest.at("schema_version")) != 1)
      invalid("Unsupported native identification format");
    if (! manifest.at("runs").is_array() || ! manifest.at("inference").is_array()) invalid("Malformed run/result descriptors");
    std::map<std::string, std::vector<std::pair<UInt64, UInt64>>> ranges;
    std::set<std::pair<std::string, std::string>> partitions;
    // A slice belongs to the run (UUID) or inference result (identifier) that declares it.
    const auto claim = [&](const Json& entry, const std::string& partition, const std::string& table) {
      const auto name = IO::tablePath({}, entry.at("path").get<std::string>()).generic_string();
      if (name != table + ".parquet") invalid("Expected a single named Parquet file per table");
      const auto start = IO::integer<UInt64>(entry.at("start"));
      const auto count = IO::integer<UInt64>(entry.at("count"));
      if (start > std::numeric_limits<UInt64>::max() - count) invalid("Overflowing table range");
      if (entry.at("partition").get<std::string>() != partition || !partitions.emplace(name, partition).second)
        invalid("Invalid or duplicate table partition");
      if (count) ranges[name].emplace_back(start, start + count);
    };
    for (const auto& run : manifest.at("runs"))
    {
      const auto& tables = run.at("tables");
      if (!tables.is_object() || !tables.contains("queries") || !tables.contains("matches")
          || tables.size() != (tables.contains("database_sequences") ? 3u : 2u)) invalid("Invalid run table declarations");
      for (auto table = tables.begin(); table != tables.end(); ++table)
        claim(table.value(), run.at("uuid").get<std::string>(), table.key());
    }
    for (const auto& result : manifest.at("inference"))
    {
      const auto& tables = result.at("tables");
      if (! tables.is_object() || tables.size() != 3) invalid("Inference requires three typed tables");
      for (const auto* name : {"inputs", "proteins", "groups"})
        claim(tables.at(name), result.at("identifier").get<std::string>(), name);
    }
    for (auto& [name, slices] : ranges)
    {
      std::sort(slices.begin(), slices.end());
      for (Size i = 1; i < slices.size(); ++i)
        if (slices[i].first < slices[i - 1].second) invalid("Overlapping table slices");
    }
    // The score contract of IdentificationData: the scored runs declare the score schema of the bundle. A scoreless
    // sequence catalog is not scored, a run with matches that is not a catalog is, and a run without matches is
    // scored if it has the score definitions. The schema is empty if (and only if) no run is scored.
    const auto scores = scoreSchema(manifest);
    bool scored_runs = false;
    for (const auto& run : manifest.at("runs"))
    {
      if (! run.at("scored").is_boolean()) invalid("Run descriptors must state whether the run is scored");
      const bool scored = run.at("scored").get<bool>();
      const auto settings = IO::readSettingsJson(run.at("settings"));
      const bool catalog
        = settings.metaValueExists("identification:catalog") && settings.getMetaValue("identification:catalog").toString() == "true";
      if (scored && catalog) invalid("A sequence catalog cannot declare PSM scores");
      if (! scored && ! catalog && IO::integer<UInt64>(run.at("match_count")) != 0)
        invalid("Run '" + run.at("identifier").get<std::string>() + "' has matches and must declare the PSM score schema");
      scored_runs = scored_runs || scored;
    }
    if (scored_runs == scores.definitions.empty())
      invalid(scored_runs ? "Scored runs need a PSM score schema" : "A PSM score schema needs a scored run");
    // Typed metadata columns are optional (none: every entry is in the generic metadata list).
    if (manifest.contains("metadata_columns"))
    {
      const auto& typed = manifest.at("metadata_columns");
      if (! typed.is_object() || typed.size() != 2 || ! typed.contains("queries") || ! typed.contains("matches"))
        invalid("Typed metadata columns must be declared for queries and matches");
    }
    // Readers find the score columns by the names in the manifest, which must not be empty or repeat another column.
    for (const auto& [table, schema] : {std::pair {"queries", querySchema(*metadataColumns(manifest, "queries"))},
                                        std::pair {"matches", matchSchema(scores.columns, *metadataColumns(manifest, "matches"))}})
    {
      std::set<std::string> names {IO::partitionColumn(table)};
      for (const auto& field : schema->fields())
        if (field->name().empty() || ! names.insert(field->name()).second) invalid(std::string("Empty or duplicate column name in ") + table + ": " + field->name());
    }
    std::set<std::string> uuids, identifiers;
    for (const auto& run : manifest.at("runs"))
    {
      if (! uuids.insert(run.at("uuid").get<std::string>()).second || ! identifiers.insert(run.at("identifier").get<std::string>()).second)
        invalid("Duplicate run UUID or identifier");
    }
    return manifest;
  }
  catch (const Json::exception& error)
  {
    invalid(error.what());
  }
  ScoreSchema readLayout(const Json& manifest, IO::Options& io)
  {
    auto scores = scoreSchema(manifest);
    io.score_columns = scores.columns;
    io.query_metadata = metadataColumns(manifest, "queries");
    io.match_metadata = metadataColumns(manifest, "matches");
    return scores;
  }
  void writeManifest(const fs::path& directory, const Json& manifest)
  {
    validateJsonText(manifest);
    std::ofstream out(directory / "manifest.json", std::ios::binary);
    if (! out) invalid("Cannot write manifest");
    out << manifest.dump(2) << '\n';
    out.close();
    if (! out) invalid("Failed to close manifest");
  }
  struct QueryView
  {
    UInt64 query_id;
    UInt32 source_id;
    const ID::Observation& data;
    std::optional<UInt64> selected_match_id;
  };
  char readFlank(const std::string& text)
  {
    if (text.size() > 1) invalid("A flanking residue of sequence evidence must be one character");
    return text.empty() ? 0 : text.front();
  }
  std::optional<UInt32> readPosition(const std::optional<UInt64>& position)
  {
    if (position && *position > std::numeric_limits<UInt32>::max()) invalid("Sequence evidence position exceeds the supported range");
    return position ? std::optional<UInt32>(static_cast<UInt32>(*position)) : std::nullopt;
  }
  /// Estimated bytes of a query, given those of its metadata (see IO::metadataBytes()).
  Size queryBytes(const ID::Observation& data, Size metadata_bytes)
  { return 64 + data.data_id.size() + metadata_bytes; }
  /// The writer of the metadata columns of queries.parquet.
  IO::MetadataWriter queryMetadataWriter(IO::TableWriter& writer, const IO::MetadataColumns& columns, IO::Dictionary& dictionary)
  {
    std::vector<arrow::ArrayBuilder*> typed;
    for (Size i = 0; i < columns.size(); ++i)
      typed.push_back(&writer.column(QUERY_FIXED_COLUMNS + i));
    return IO::MetadataWriter(writer.column(QUERY_FIXED_COLUMNS - 1), std::move(typed), columns, dictionary);
  }
  template<class Query>
  void writeQuery(IO::TableWriter& writer, const Query& q, IO::MetadataWriter& metadata)
  {
    append<arrow::UInt64Builder>(writer.column(0), q.query_id);
    append<arrow::UInt32Builder>(writer.column(1), q.source_id);
    appendText(writer.column(2), q.data.data_id);
    appendOptional<arrow::DoubleBuilder>(writer.column(3), q.data.rt);
    appendOptional<arrow::DoubleBuilder>(writer.column(4), q.data.mz);
    appendOptional<arrow::UInt64Builder>(writer.column(5), q.selected_match_id);
    const Size metadata_bytes = metadata.append(q.data);
    writer.finishRow(queryBytes(q.data, metadata_bytes));
  }
  /// Number of items of a list cell, to reserve the container it is read into.
  Size listLength(const arrow::Array& array, int64_t row)
  { return array.IsNull(row) ? 0 : static_cast<Size>(static_cast<const arrow::ListArray&>(array).value_length(row)); }
  /// Calls @p callback with the position of every item of a list cell; the item fields are bound by TableReader.
  template<class Callback>
  void readList(const arrow::Array& array, int64_t row, const Callback& callback)
  {
    if (array.IsNull(row)) invalid("Null required list");
    const auto& list = static_cast<const arrow::ListArray&>(array);
    const auto& entries = *list.values();
    for (int64_t i = list.value_offset(row), end = i + list.value_length(row); i < end; ++i)
    {
      if (entries.IsNull(i)) invalid("Null list item");
      callback(i);
    }
  }
  /// Reads the query at the reader's row; returns its estimated bytes.
  Size readQuery(const IO::TableReader& reader, IO::BoundMetadata& metadata, const IO::Dictionary& dictionary, File::QueryRecord& q)
  {
    const auto row = reader.row();
    q = File::QueryRecord {};
    q.query_id = number<arrow::UInt64Array>(reader.column(Size {0}), row);
    q.source_id = number<arrow::UInt32Array>(reader.column(Size {1}), row);
    q.data.data_id = text(reader.column(Size {2}), row);
    q.data.rt = optionalNumber<arrow::DoubleArray>(reader.column(Size {3}), row);
    q.data.mz = optionalNumber<arrow::DoubleArray>(reader.column(Size {4}), row);
    q.selected_match_id = optionalNumber<arrow::UInt64Array>(reader.column(Size {5}), row);
    const Size metadata_bytes = metadata.read(reader, q.data, dictionary);
    if ((q.data.rt && ! std::isfinite(*q.data.rt)) || (q.data.mz && ! std::isfinite(*q.data.mz))) invalid("Nonfinite observation coordinate");
    return queryBytes(q.data, metadata_bytes);
  }
  /// Reads the match at the reader's row into @p m, reusing its score buffer; returns its estimated bytes.
  Size readMatch(const IO::TableReader& reader, IO::BoundMetadata& metadata, const IO::Dictionary& dictionary, Size first_score, Size score_count,
                 File::MatchRecord& m)
  {
    const auto row = reader.row();
    m.match_id = number<arrow::UInt64Array>(reader.column(Size {0}), row);
    m.query_id = number<arrow::UInt64Array>(reader.column(Size {1}), row);
    m.data = ID::MatchData {};
    auto& d = m.data;
    if (reader.hasColumn(Size {2}))
    {
      d.representation = text(reader.column(Size {2}), row);
      auto encoding = number<arrow::UInt8Array>(reader.column(Size {3}), row);
      if (encoding > static_cast<unsigned>(ID::Encoding::DATABASE_ID)) invalid("Unknown molecular encoding");
      d.encoding = static_cast<ID::Encoding>(encoding);
      d.charge = number<arrow::Int32Array>(reader.column(Size {4}), row);
      d.calculated_mz = optionalNumber<arrow::DoubleArray>(reader.column(Size {5}), row);
      if (d.calculated_mz && ! std::isfinite(*d.calculated_mz)) invalid("Nonfinite calculated m/z");
      auto target_decoy = number<arrow::UInt8Array>(reader.column(Size {6}), row);
      if (target_decoy > static_cast<unsigned>(ID::TargetDecoy::BOTH)) invalid("Unknown target/decoy state");
      d.target_decoy = static_cast<ID::TargetDecoy>(target_decoy);
      // Most candidates have no details; they are stored only if there are any.
      ID::MoleculeDetails details;
      details.name = text(reader.column(Size {7}), row);
      if (! reader.column(Size {8}).IsNull(row)) details.formula = text(reader.column(Size {8}), row);
      details.identifiers.reserve(listLength(reader.column(Size {9}), row));
      readList(reader.column(Size {9}), row,
               [&](int64_t i) { details.identifiers.push_back({text(reader.child(9, 0), i), text(reader.child(9, 1), i)}); });
      if (! reader.column(Size {10}).IsNull(row))
      {
        details.adduct.emplace(text(reader.child(10, 0), row), EmpiricalFormula(text(reader.child(10, 1), row)),
                               number<arrow::Int32Array>(reader.child(10, 2), row), number<arrow::UInt32Array>(reader.child(10, 3), row));
        if (details.adduct->getCharge() != d.charge) invalid("Adduct and molecular charge disagree");
      }
      if (! details.empty()) d.details = std::move(details);
    }
    if (reader.hasColumn(Size {11})) d.sequence_evidence.reserve(listLength(reader.column(Size {11}), row));
    if (reader.hasColumn(Size {11}))
      readList(reader.column(Size {11}), row, [&](int64_t i) {
        ID::SequenceEvidence e;
        e.database = {number<arrow::UInt32Array>(reader.child(11, 0), i)};
        e.accession = text(reader.child(11, 1), i);
        e.start = readPosition(optionalNumber<arrow::UInt64Array>(reader.child(11, 2), i));
        e.end = readPosition(optionalNumber<arrow::UInt64Array>(reader.child(11, 3), i));
        if (e.start && e.end && *e.start > *e.end) invalid("Reversed sequence evidence positions");
        e.before = readFlank(text(reader.child(11, 4), i));
        e.after = readFlank(text(reader.child(11, 5), i));
        d.sequence_evidence.push_back(std::move(e));
      });
    if (reader.hasColumn(Size {12})) d.peak_annotations.reserve(listLength(reader.column(Size {12}), row));
    if (reader.hasColumn(Size {12}))
      readList(reader.column(Size {12}), row, [&](int64_t i) {
        PeptideHit::PeakAnnotation item;
        item.annotation = text(reader.child(12, 0), i);
        item.charge = number<arrow::Int32Array>(reader.child(12, 1), i);
        item.mz = number<arrow::DoubleArray>(reader.child(12, 2), i);
        item.intensity = number<arrow::DoubleArray>(reader.child(12, 3), i);
        d.peak_annotations.push_back(std::move(item));
      });
    const Size metadata_bytes = metadata.read(reader, d, dictionary);
    m.scores.assign(score_count, std::nullopt);
    for (Size i = 0; i < score_count; ++i)
    {
      if (reader.hasColumn(first_score + i))
      {
        m.scores[i] = optionalNumber<arrow::DoubleArray>(reader.column(first_score + i), row);
        if (m.scores[i] && ! std::isfinite(*m.scores[i])) invalid("Nonfinite score");
      }
    }
    return matchBytes(m, metadata_bytes);
  }
  Json sourceJson(const ID::SourceFile& source)
  {
    return {{"identifier", source.identifier}, {"path", source.path}, {"metadata", IO::metadataJson(source)}};
  }
  Json databaseJson(const ID::Database& database)
  {
    return {{"path", database.path}, {"version", database.version}, {"taxonomy", database.taxonomy}, {"metadata", IO::metadataJson(database)}};
  }
  ID::Database readDatabaseJson(const Json& j)
  {
    ID::Database database;
    database.path = j.at("path").get<std::string>();
    database.version = j.at("version").get<std::string>();
    database.taxonomy = j.at("taxonomy").get<std::string>();
    IO::readMetadataJson(j.at("metadata"), database);
    return database;
  }
  ID::SourceFile readSourceJson(const Json& j)
  {
    ID::SourceFile source;
    source.identifier = j.at("identifier").get<std::string>();
    source.path = j.at("path").get<std::string>();
    IO::readMetadataJson(j.at("metadata"), source);
    return source;
  }
  /// The descriptor of a run; the score definitions of a scored run are the score schema of the bundle (manifestJson()).
  Json runJson(const ID::Run& run)
  {
    Json sources = Json::array();
    for (const auto& s : run.getSources())
      sources.push_back(sourceJson(s.file));
    Json databases = Json::array();
    for (const auto& database : run.getDatabases())
      databases.push_back(databaseJson(database));
    return {{"identifier", run.getIdentifier()},
            {"uuid", run.getUuid()},
            {"molecule_kind", run.getMoleculeKind()},
            {"settings", IO::settingsJson(run.getSettings())},
            {"scored", ! run.getScoreDefinitions().empty()},
            {"sources", std::move(sources)},
            {"databases", std::move(databases)},
            {"next_query_id", run.getNextQueryId()},
            {"next_match_id", run.getNextMatchId()},
            {"query_count", run.getNumberOfIdentifications()},
            {"match_count", run.getNumberOfMatches()}};
  }
  /// The run of a descriptor without its identifications; a scored run gets the score schema @p scores of the bundle.
  ID::Run runShell(const Json& j, const ScoreSchema& scores)
  {
    unsigned kind = IO::integer<unsigned>(j.at("molecule_kind"));
    if (kind > static_cast<unsigned>(ID::MoleculeKind::COMPOUND)) invalid("Unknown molecule kind");
    ID::Run run(j.at("identifier").get<std::string>(), static_cast<ID::MoleculeKind>(kind));
    run.setSettings(IO::readSettingsJson(j.at("settings")));
    if (! j.at("sources").is_array() || ! j.at("databases").is_array()) invalid("Run descriptors must be arrays");
    const bool scored = j.at("scored").get<bool>();
    if (scored)
      for (const auto& definition : scores.definitions)
        run.addScore(definition);
    for (const auto& s : j.at("sources"))
      run.addSource(readSourceJson(s));
    for (const auto& database : j.at("databases"))
      if (run.addDatabase(readDatabaseJson(database)).value != run.getDatabases().size() - 1) invalid("Duplicate database of a run");
    if (scored && scores.primary) run.setPrimaryScore(run.getScoreId(*scores.primary));
    return run;
  }
  File::RunDescriptor descriptor(const Json& j, const ScoreSchema& scores)
  {
    auto shell = runShell(j, scores);
    shell.restoreIdentity(j.at("uuid").get<std::string>(), IO::integer<UInt64>(j.at("next_query_id")), IO::integer<UInt64>(j.at("next_match_id")));
    File::RunDescriptor d;
    d.identifier = shell.getIdentifier();
    d.uuid = shell.getUuid();
    d.molecule_kind = shell.getMoleculeKind();
    d.scores = shell.getScoreDefinitions();
    if (! d.scores.empty()) d.score_columns = scores.columns;
    for (const auto& source : shell.getSources())
      d.sources.push_back(source.file);
    d.databases = shell.getDatabases();
    if (shell.getPrimaryScore()) d.primary_score = shell.getPrimaryScore()->value;
    d.next_query_id = shell.getNextQueryId();
    d.next_match_id = shell.getNextMatchId();
    d.query_count = IO::integer<UInt64>(j.at("query_count"));
    d.match_count = IO::integer<UInt64>(j.at("match_count"));
    return d;
  }
  std::vector<const Json*> selectRuns(const Json& manifest, const std::vector<std::string>& selection)
  {
    std::set<std::string> selected;
    for (const auto& key : selection)
    {
      Size found = 0;
      for (const auto& j : manifest.at("runs"))
        if (j.at("identifier") == key || j.at("uuid") == key)
        {
          selected.insert(j.at("uuid").get<std::string>());
          ++found;
        }
      if (found != 1) invalid("Unknown or ambiguous run selection: " + key);
    }
    std::vector<const Json*> runs;
    for (const auto& j : manifest.at("runs"))
      if (selection.empty() || selected.contains(j.at("uuid").get<std::string>())) runs.push_back(&j);
    return runs;
  }
  // Both tables retain scientific ordering. A single match row is sufficient lookahead.
  // begin and consume receive a record and its estimated bytes; consume may move the record.
  template<class Begin, class Match, class End>
  void walkRun(const fs::path& root, const Json& j, const ScoreSchema& scores, const File::ScanOptions& options, const Begin& begin, const Match& consume,
               const End& end, const IO::Options& io)
  {
    const auto d = descriptor(j, scores);
    IO::Dictionary dictionary;
    dictionary.load(j.at("metadata_descriptors"));
    const auto& tables = j.at("tables");
    std::vector<std::string> query_columns {"query_id", "source_id", "data_id", "rt", "mz", "selected_match_id"};
    if (options.projection.metadata) query_columns.emplace_back("metadata");
    // Typed metadata columns with the registry indices of the descriptors of this run.
    const auto query_layout = io.query_metadata->resolve(dictionary);
    const auto match_layout = io.match_metadata->resolve(dictionary);
    if (options.projection.metadata)
      for (Size i = 0; i < query_layout.size(); ++i)
        query_columns.push_back(query_layout.name(i));
    IO::TableReader queries(root, tables.at("queries"), querySchema(query_layout), io, query_columns);
    // The score columns are shared by the runs of the bundle. A run without score definitions must leave them
    // null, so they are read for its rows also if the projection omits them, and checked batch by batch.
    const bool scored = ! d.scores.empty();
    auto match_columns = projectedMatchColumns(options.projection, io.score_columns, match_layout);
    if (! scored) match_columns.insert(match_columns.end(), io.score_columns.begin(), io.score_columns.end());
    IO::TableReader matches(root, tables.at("matches"), matchSchema(io.score_columns, match_layout), io, match_columns);
    const Size first_score = IO::MATCH_FIXED_COLUMNS + match_layout.size();
    if (queries.rows() != d.query_count || matches.rows() != d.match_count) invalid("Manifest and table row counts disagree");
    std::set<UInt64> query_ids, match_ids;
    IO::BoundMetadata query_metadata(QUERY_FIXED_COLUMNS - 1, &query_layout), match_metadata(IO::MATCH_FIXED_COLUMNS - 1, &match_layout);
    File::MatchRecord pending;
    UInt64 checked_batch = 0;
    const auto read = [&] {
      if (! scored && matches.batch() != checked_batch)
      {
        checked_batch = matches.batch();
        for (Size i = 0; i < io.score_columns.size(); ++i)
        {
          const auto& column = matches.column(first_score + i);
          if (column.null_count() != column.length()) invalid("Score value in run " + d.identifier + ", which has no score definitions");
        }
      }
      return readMatch(matches, match_metadata, dictionary, first_score, d.scores.size(), pending);
    };
    bool has_match = matches.next();
    Size pending_bytes = 0;
    if (has_match) pending_bytes = read();
    UInt64 seen_queries = 0, seen_matches = 0;
    UInt32 prior_source = 0;
    File::QueryRecord q;
    while (queries.next())
    {
      const Size query_bytes = readQuery(queries, query_metadata, dictionary, q);
      ++seen_queries;
      if (! q.query_id || q.query_id >= d.next_query_id || q.source_id >= d.sources.size() || q.source_id < prior_source)
        invalid("Invalid query ID, source or source ordering");
      prior_source = q.source_id;
      if (q.selected_match_id && (! *q.selected_match_id || *q.selected_match_id >= d.next_match_id)) invalid("Invalid selected match ID");
      if (query_bytes > options.buffering.max_record_bytes) invalid("Query exceeds max_record_bytes");
      if (options.validate_unique_ids && ! query_ids.insert(q.query_id).second) invalid("Duplicate query ID");
      // begin may move the record
      const auto query_id = q.query_id;
      const auto selected_match_id = q.selected_match_id;
      begin(q, query_bytes);
      bool found_selected = ! selected_match_id;
      while (has_match && pending.query_id == query_id)
      {
        if (! pending.match_id || pending.match_id >= d.next_match_id) invalid("Invalid match ID or allocation counter");
        if (options.projection.molecule)
        {
          const auto encoding = pending.data.encoding;
          const bool compatible
            = encoding == ID::Encoding::DATABASE_ID || (d.molecule_kind == ID::MoleculeKind::PEPTIDE && encoding == ID::Encoding::AA_SEQUENCE)
              || (d.molecule_kind == ID::MoleculeKind::OLIGONUCLEOTIDE && encoding == ID::Encoding::NA_SEQUENCE)
              || (d.molecule_kind == ID::MoleculeKind::COMPOUND && (encoding == ID::Encoding::SMILES || encoding == ID::Encoding::INCHI));
          if (pending.data.representation.empty() || ! compatible) invalid("Empty or incompatible molecular representation");
        }
        if (d.molecule_kind == ID::MoleculeKind::COMPOUND && ! pending.data.sequence_evidence.empty())
          invalid("Compound candidate has sequence evidence");
        for (const auto& evidence : pending.data.sequence_evidence)
          if (evidence.database.value >= d.databases.size()) invalid("Sequence evidence refers to an unknown database of its run");
        if (pending_bytes > options.buffering.max_record_bytes) invalid("Match exceeds max_record_bytes");
        if (options.validate_unique_ids && ! match_ids.insert(pending.match_id).second) invalid("Duplicate match ID");
        if (d.primary_score)
        {
          if (matches.hasColumn(first_score + *d.primary_score) && ! pending.scores[*d.primary_score]) invalid("Primary score is missing");
        }
        found_selected = found_selected || selected_match_id == pending.match_id;
        consume(pending, pending_bytes);
        ++seen_matches;
        has_match = matches.next();
        if (has_match) pending_bytes = read();
      }
      if (! found_selected) invalid("Selected match does not belong to its query");
      end(q);
    }
    if (has_match || seen_queries != d.query_count || seen_matches != d.match_count) invalid("Unmatched or out-of-order match rows");
  }
  /// Gives the memory of the decoded (and now released) row groups back to the system: Arrow's allocator
  /// (mimalloc or jemalloc) otherwise keeps it, about a quarter of the size of a loaded dataset.
  void releaseDecodedTables()
  { arrow::default_memory_pool()->ReleaseUnused(); }
  ID::Run readRun(const fs::path& root, const Json& j, const ScoreSchema& scores, const IO::Options& options)
  {
    auto run = runShell(j, scores);
    File::ScanOptions scan;
    scan.buffering = options;
    walkRun(
      root, j, scores, scan,
      [&](File::QueryRecord& q, Size) { run.importIdentification(run.getSourceId(q.source_id), ID::QueryId {q.query_id}, std::move(q.data)); },
      [&](File::MatchRecord& m, Size) { run.importMatch(ID::QueryId {m.query_id}, ID::MatchId {m.match_id}, std::move(m.data), m.scores); },
      [&](const File::QueryRecord& q) {
        if (q.selected_match_id) run.setSelectedMatch(ID::QueryId {q.query_id}, ID::MatchId {*q.selected_match_id});
      },
      options);
    const auto& tables = j.at("tables");
    if (tables.contains("database_sequences"))
    {
      IO::Dictionary dictionary;
      dictionary.load(j.at("metadata_descriptors"));
      run.setDatabaseSequences(IO::readDatabaseSequences(root, tables.at("database_sequences"), dictionary, options));
    }
    // Queries and candidates were appended one by one.
    run.shrinkToFit();
    run.restoreIdentity(j.at("uuid").get<std::string>(), IO::integer<UInt64>(j.at("next_query_id")), IO::integer<UInt64>(j.at("next_match_id")));
    return run;
  }
  /// Reads the runs of a manifest in order; with several threads, runs are read concurrently, each by one thread.
  std::vector<ID::Run> readRuns(const fs::path& root, const Json& runs, const ScoreSchema& scores, const IO::Options& io)
  {
    const Size count = runs.size(), workers = std::min(io.threads, count);
    std::vector<ID::Run> result;
    result.reserve(count);
    if (workers <= 1)
    {
      for (const auto& j : runs)
        result.push_back(readRun(root, j, scores, io));
      return result;
    }
    // Names get their registry indices in the order of a sequential read, which orders the UserParams of
    // idXML output; reading a run then only looks them up.
    for (const auto& j : runs)
    {
      runShell(j, scores);
      IO::Dictionary dictionary;
      dictionary.load(j.at("metadata_descriptors"));
    }
    std::vector<std::optional<ID::Run>> loaded(count);
    std::vector<std::exception_ptr> errors(count);
    // Threads claim blocks of consecutive runs, which mostly share their row groups, so a decoded row group is
    // mostly read by one thread. A reader caches its decoded row group, so each thread opens its own files.
    const Size block = std::max<Size>(1, count / (workers * 4));
    std::atomic<Size> next {0};
    const auto work = [&] {
      auto options = io;
      options.input = std::make_shared<IO::ReadPool>();
      for (Size first; (first = next.fetch_add(block)) < count;)
        for (Size i = first; i < std::min(first + block, count); ++i)
        {
          try
          {
            loaded[i].emplace(readRun(root, runs[i], scores, options));
          }
          catch (...)
          {
            errors[i] = std::current_exception();
            next = count;
            break;
          }
        }
    };
    {
      // The future of std::async waits for its task when it is destroyed, also if launching another task fails.
      std::vector<std::future<void>> tasks;
      for (Size w = 1; w < workers; ++w)
        tasks.push_back(std::async(std::launch::async, work));
      work();
      for (auto& task : tasks)
        task.get();
    }
    // The blocks before a failed run were all claimed and are read completely, so the first error is the one
    // that a sequential read reports.
    for (const auto& error : errors)
      if (error) std::rethrow_exception(error);
    for (auto& run : loaded)
      result.push_back(std::move(*run));
    return result;
  }
  /// The slices of one run in the shared queries and matches tables (layout of @p io), with the descriptors of
  /// their metadata, added as records are written. Holds pointers to its members, so it is neither copied nor moved.
  class RunTables
  {
  public:
    RunTables(const fs::path& root, const IO::Options& io):
        queries_(root / "queries.parquet", querySchema(*io.query_metadata), io),
        matches_(root / "matches.parquet", matchSchema(io.score_columns, *io.match_metadata), io),
        query_metadata_(queryMetadataWriter(queries_, *io.query_metadata, dictionary_)),
        match_metadata_(IO::matchMetadataWriter(matches_, *io.match_metadata, dictionary_))
    {
    }
    RunTables(const RunTables&) = delete;
    RunTables& operator=(const RunTables&) = delete;
    template<class Query>
    void query(const Query& q)
    { writeQuery(queries_, q, query_metadata_); }
    template<class Match>
    void match(const Match& m)
    { writeMatch(matches_, m, &match_metadata_); }
    /// Closes the slices, writes the database sequences of @p run and completes its descriptor @p j.
    void finish(const fs::path& root, const ID::Run& run, const IO::Options& io, Json& j)
    {
      queries_.close();
      matches_.close();
      Json tables {{"queries", queries_.reference()}, {"matches", matches_.reference()}};
      if (run.getDatabaseSequences())
        tables["database_sequences"] = IO::writeDatabaseSequences(root / "database_sequences.parquet", *run.getDatabaseSequences(), dictionary_, io);
      j["metadata_descriptors"] = dictionary_.toJson();
      j["tables"] = std::move(tables);
    }

  private:
    IO::Dictionary dictionary_;
    IO::TableWriter queries_, matches_;
    IO::MetadataWriter query_metadata_, match_metadata_;
  };
  /// The manifest of a bundle with the score schema @p scores (columns io.score_columns) and its primary score.
  Json manifestJson(const IO::Options& io, const std::vector<ID::ScoreDefinition>& scores, std::optional<UInt32> primary, Json runs, Json inference)
  {
    Json schema = Json::array();
    for (Size i = 0; i < scores.size(); ++i)
      schema.push_back(Json {{"column", io.score_columns.at(i)}, {"definition", IO::scoreJson(scores[i])}});
    return {{"format", FORMAT},
            {"schema_version", 1},
            {"scores", std::move(schema)},
            {"primary_score", primary ? Json(*primary) : Json()},
            {"metadata_columns", {{"queries", io.query_metadata->toJson()}, {"matches", io.match_metadata->toJson()}}},
            {"runs", std::move(runs)},
            {"inference", std::move(inference)}};
  }
} // namespace

bool File::isNativeFile(const std::string& path)
{
  const auto manifest = to_path(path) / "manifest.json";
  std::error_code ec;
  if (! fs::is_regular_file(manifest, ec)) return false;
  std::ifstream in(manifest, std::ios::binary);
  if (! in) invalid("Cannot open manifest.json");
  Json j;
  try
  {
    in >> j;
  }
  catch (const Json::exception& e)
  {
    invalid(e.what());
  }
  return j.contains("format") && j.at("format") == FORMAT;
}
std::vector<File::RunDescriptor> File::inspect(const std::string& path)
try
{
  const Json manifest = readManifest(path);
  const auto scores = scoreSchema(manifest);
  std::vector<RunDescriptor> result;
  for (const auto& j : manifest.at("runs"))
    result.push_back(descriptor(j, scores));
  return result;
}
catch (const Json::exception& error)
{
  invalid(error.what());
}
void File::store(const std::string& path, const ID& data)
{ store(path, data, Options {}); }
void File::store(const std::string& path, const ID& data, const Options& options)
{
  IO::validateOptions(options);
  data.validate();
  StagedDirectory output(path, options.replace_existing);
  IO::Options io(options);
  io.output = std::make_shared<IO::WritePool>(output.path);
  // The score schema of the scored runs, which select the same primary score (see validate()).
  const auto& schema = data.getScoreDefinitions();
  io.score_columns = IO::scoreColumns(schema);
  std::optional<UInt32> primary;
  for (const auto& run : data.getRuns())
    if (! run.getScoreDefinitions().empty())
    {
      primary = run.getPrimaryScore()->value;
      break;
    }
  // Frequent scalar metadata of the queries and matches of all runs get typed columns.
  auto query_layout = std::make_shared<IO::MetadataColumns>(), match_layout = std::make_shared<IO::MetadataColumns>();
  for (const auto& run : data.getRuns())
    for (const auto& source : run.getSources())
      for (const auto& query : source.identifications)
      {
        query_layout->count(query);
        for (const auto& match : query.getMatches())
          match_layout->count(match);
      }
  query_layout->choose();
  match_layout->choose();
  io.query_metadata = query_layout;
  io.match_metadata = match_layout;
  Json runs = Json::array(), inference = Json::array();
  for (const auto& run : data.getRuns())
  {
    io.partition = run.getUuid();
    Json j = runJson(run);
    RunTables tables(output.path, io);
    // The scores of a match are read from the run's columns through bound views, into one reused buffer.
    std::vector<ID::ScoreView> views;
    for (UInt32 i = 0; i < run.getScoreDefinitions().size(); ++i)
      views.push_back(run.bindScore(run.getScoreId(i)));
    std::vector<std::optional<double>> scores(views.size());
    for (const auto& source : run.getSources())
      for (const auto& query : source.identifications)
      {
        QueryView q {query.getId().value, source.id.value, query.getObservation(), std::nullopt};
        if (query.getSelectedMatch()) q.selected_match_id = query.getSelectedMatch()->value;
        tables.query(q);
        for (const auto& match : query.getMatches())
        {
          for (Size i = 0; i < views.size(); ++i)
            scores[i] = views[i](match);
          tables.match(MatchView {match.getId().value, query.getId().value, match.getData(), scores});
        }
      }
    tables.finish(output.path, run, io, j);
    runs.push_back(std::move(j));
  }
  for (const auto& result : data.getInferenceResults())
  {
    io.partition = result.identifier;
    inference.push_back(IO::writeInference(output.path, result, io));
  }
  const auto manifest = manifestJson(io, schema, primary, std::move(runs), std::move(inference));
  io.output->close();
  writeManifest(output.path, manifest);
  output.publish();
}
void File::load(const std::string& path, ID& data)
{ load(path, data, Options {}); }
void File::load(const std::string& path, ID& data, const Options& options)
try
{
  IO::validateOptions(options);
  const auto manifest = readManifest(path);
  ID temporary;
  {
    IO::Options io(options);
    io.input = std::make_shared<IO::ReadPool>();
    const auto scores = readLayout(manifest, io);
    for (auto& run : readRuns(to_path(path), manifest.at("runs"), scores, io))
      temporary.addRun(std::move(run));
    for (const auto& j : manifest.at("inference"))
    {
      auto result = IO::readInference(to_path(path), j, io);
      temporary.addInferenceResult(std::move(result));
    }
  }
  releaseDecodedTables();
  // addRun validates each run and the dataset score/identity contract; adding
  // inference validates its provenance without changing those runs. Do not repeat
  // the full per-record validation after these checked construction boundaries.
  data.swap(temporary);
}
catch (const Json::exception& error)
{
  invalid(error.what());
}
ID::Run File::loadRun(const std::string& path, const std::string& run)
{ return loadRun(path, run, Options {}); }
ID::Run File::loadRun(const std::string& path, const std::string& run, const Options& options)
try
{
  IO::validateOptions(options);
  const auto manifest = readManifest(path);
  const auto selected = selectRuns(manifest, {run});
  auto result = [&] {
    IO::Options io(options);
    io.input = std::make_shared<IO::ReadPool>();
    const auto scores = readLayout(manifest, io);
    return readRun(to_path(path), *selected.front(), scores, io);
  }();
  releaseDecodedTables();
  result.validate();
  return result;
}
catch (const Json::exception& error)
{
  invalid(error.what());
}
File::ScanStatistics File::scan(const std::string& path, const ScanOptions& options, const QueryCallback& on_queries, const MatchCallback& on_matches)
try
{
  IO::validateOptions(options.buffering);
  const auto manifest = readManifest(path);
  IO::Options io(options.buffering);
  io.input = std::make_shared<IO::ReadPool>();
  const auto scores = readLayout(manifest, io);
  ScanStatistics statistics;
  std::error_code size_error;
  statistics.descriptor_bytes = fs::file_size(to_path(path) / "manifest.json", size_error);
  if (size_error) invalid("Cannot read manifest.json: " + size_error.message());
  for (const auto* j : selectRuns(manifest, options.runs))
  {
    const std::string uuid = j->at("uuid").get<std::string>();
    std::vector<QueryRecord> queries;
    std::vector<MatchRecord> matches;
    Size query_bytes = 0, match_bytes = 0;
    auto flush_queries = [&]() {
      if (! queries.empty() && on_queries) on_queries(uuid, queries);
      queries.clear();
      query_bytes = 0;
    };
    auto flush_matches = [&]() {
      if (! matches.empty() && on_matches) on_matches(uuid, matches);
      matches.clear();
      match_bytes = 0;
    };
    walkRun(
      to_path(path), *j, scores, options,
      [&](QueryRecord& q, Size bytes) {
        ++statistics.queries;
        if (on_queries)
        {
          query_bytes += bytes;
          queries.push_back(std::move(q));
          if (queries.size() >= options.buffering.batch_rows || query_bytes >= options.buffering.batch_bytes) flush_queries();
        }
      },
      [&](MatchRecord& m, Size bytes) {
        ++statistics.matches;
        if (on_matches)
        {
          match_bytes += bytes;
          matches.push_back(std::move(m));
          if (matches.size() >= options.buffering.batch_rows || match_bytes >= options.buffering.batch_bytes) flush_matches();
        }
      },
      [](const QueryRecord&) {}, io);
    flush_queries();
    flush_matches();
  }
  return statistics;
}
catch (const Json::exception& error)
{
  invalid(error.what());
}
void File::filter(const std::string& input,
                  const std::string& output,
                  const MatchPredicate& keep,
                  ID::InferencePolicy policy,
                  bool keep_empty_queries)
{ filter(input, output, keep, policy, keep_empty_queries, Options {}); }
void File::filter(const std::string& input,
                  const std::string& output,
                  const MatchPredicate& keep,
                  ID::InferencePolicy policy,
                  bool keep_empty_queries,
                  const Options& options)
{ IO::filterBundle(input, output, keep, policy, keep_empty_queries, options, {}); }
void IO::filterBundle(const std::string& input, const std::string& output, const File::MatchPredicate& keep, ID::InferencePolicy policy,
                      bool keep_empty_queries, const File::Options& options, const std::function<void()>& check)
try
{
  IO::validateOptions(options);
  if (! keep) invalid("Filter requires a predicate");
  if (policy != ID::InferencePolicy::PRESERVE && policy != ID::InferencePolicy::DISCARD) invalid("Unknown inference policy");
  auto manifest = readManifest(input);
  StagedDirectory staged(output, options.replace_existing);
  IO::Options io(options);
  io.input = std::make_shared<IO::ReadPool>();
  // The subset keeps the score schema and the scored flags of the input: a scored run without matches stays scored.
  const auto scores = readLayout(manifest, io);
  io.output = std::make_shared<IO::WritePool>(staged.path);
  const auto copyTable = [&](const Json& reference) {
    const auto name = reference.at("path").get<std::string>();
    auto dest = IO::tablePath(staged.path, name);
    std::error_code ec;
    if (! fs::exists(dest, ec))
    {
      fs::create_directories(dest.parent_path(), ec);
      if (! ec) fs::copy_file(IO::tablePath(to_path(input), name), dest, ec);
      if (ec) fileError(dest, ec.message());
    }
  };
  for (auto& j : manifest["runs"])
  {
    const std::string uuid = j.at("uuid").get<std::string>();
    io.partition = uuid;
    IO::Dictionary dictionary;
    dictionary.load(j.at("metadata_descriptors"));
    // The subset keeps the layout of the input, so each entry stays in its typed column or the generic list.
    const auto query_layout = io.query_metadata->resolve(dictionary);
    const auto match_layout = io.match_metadata->resolve(dictionary);
    IO::TableWriter queries(staged.path / "queries.parquet", querySchema(query_layout), io);
    IO::TableWriter matches(staged.path / "matches.parquet", matchSchema(io.score_columns, match_layout), io);
    auto query_metadata = queryMetadataWriter(queries, query_layout, dictionary);
    auto match_metadata = IO::matchMetadataWriter(matches, match_layout, dictionary);
    File::ScanOptions scan;
    scan.buffering = options;
    bool kept_any = false, kept_selection = false;
    std::optional<UInt64> selected;
    walkRun(
      to_path(input), j, scores, scan,
      [&](const File::QueryRecord& q, Size) {
        kept_any = false;
        kept_selection = false;
        selected = q.selected_match_id;
      },
      [&](const File::MatchRecord& m, Size) {
        if (keep(uuid, m))
        {
          writeMatch(matches, m, &match_metadata);
          kept_any = true;
          if (selected == m.match_id) kept_selection = true;
        }
      },
      [&](const File::QueryRecord& original) {
        File::QueryRecord q = original;
        if (q.selected_match_id && !kept_selection) q.selected_match_id.reset();
        if (kept_any || keep_empty_queries) writeQuery(queries, q, query_metadata);
      }, io);
    queries.close();
    matches.close();
    j["query_count"] = queries.rows();
    j["match_count"] = matches.rows();
    j["tables"]["queries"] = queries.reference();
    j["tables"]["matches"] = matches.reference();
    j["metadata_descriptors"] = dictionary.toJson();
    if (j.at("tables").contains("database_sequences"))
    {
      const auto& reference = j.at("tables").at("database_sequences");
      IO::validateDatabaseSequences(to_path(input), reference, j.at("databases").size(), dictionary, io);
      copyTable(reference);
    }
  }
  if (policy == ID::InferencePolicy::DISCARD) manifest["inference"] = Json::array();
  else
    for (const auto& result : manifest.at("inference"))
    {
      IO::validateInferenceTables(to_path(input), result, io);
      for (const auto& reference : result.at("tables")) copyTable(reference);
    }
  io.output->close();
  writeManifest(staged.path, manifest);
  if (check) check();
  staged.publish();
}
catch (const Json::exception& error)
{
  invalid(error.what());
}

struct File::Writer::Impl
{
  /// A run that is not in the manifest yet: its records are buffered until the layout is chosen, then written.
  struct RunState
  {
    explicit RunState(const ID::Run& run): shell(run)
    {
    }
    ID::Run shell;
    std::unique_ptr<RunTables> tables;
    std::vector<std::pair<QueryRecord, std::vector<MatchRecord>>> buffer;
    std::vector<UInt64> query_ids, match_ids;
    /// Source of the last query; a bundle stores the queries of a run in the order of their sources.
    UInt32 last_source = 0;
    bool ended = false;
  };

  Impl(const std::string& path, const std::vector<ID::ScoreDefinition>& definitions, const Options& options):
      output(path, options.replace_existing),
      io(options),
      scores(definitions)
  {
    io.output = std::make_shared<IO::WritePool>(output.path);
    io.score_columns = IO::scoreColumns(scores);
  }

  // Declared first, so it removes an unpublished staging directory after every table is closed.
  StagedDirectory output;
  IO::Options io;
  /// The score schema of the bundle, which the scored runs declare.
  std::vector<ID::ScoreDefinition> scores;
  /// Primary score of the scored runs, selected by the first one.
  std::optional<UInt32> primary;
  /// Runs not in the manifest yet, in order; only the last one can be open.
  std::deque<RunState> runs;
  Json manifest_runs = Json::array(), inference = Json::array();
  std::set<std::string> uuids, identifiers, inference_identifiers;
  Size buffered_queries = 0, buffered_matches = 0, buffered_bytes = 0;
  bool laid_out = false, closed = false, failed = false;

  /// Runs @p operation; after an error the writer accepts nothing more and publishes nothing.
  template<class Operation>
  void guarded(const Operation& operation)
  {
    if (failed) invalid("The bundle writer stopped after an error");
    if (closed) invalid("The bundle writer is closed");
    try
    {
      operation();
    }
    catch (const Json::exception& error)
    {
      failed = true;
      invalid(error.what());
    }
    catch (...)
    {
      failed = true;
      throw;
    }
  }
  RunState* current()
  { return ! runs.empty() && ! runs.back().ended ? &runs.back() : nullptr; }
  void beginRun(const ID::Run& run)
  {
    if (current()) endRun();
    if (run.getNumberOfIdentifications()) invalid("A run to begin must not hold identifications; add them with add()");
    run.validate();
    if (! uuids.insert(run.getUuid()).second || ! identifiers.insert(run.getIdentifier()).second) invalid("Duplicate run UUID or display identifier");
    // The score contract of IdentificationData; close() checks the runs without scores (see load()).
    if (! run.getScoreDefinitions().empty() || run.getPrimaryScore())
    {
      if (run.getScoreDefinitions() != scores) invalid("The score definitions of run '" + run.getIdentifier() + "' differ from the score schema of the writer");
      if (! run.getPrimaryScore()) invalid("Run '" + run.getIdentifier() + "' must select a primary PSM score");
      if (primary && *primary != run.getPrimaryScore()->value) invalid("Primary PSM score selection differs between runs");
      primary = run.getPrimaryScore()->value;
    }
    runs.emplace_back(run);
    if (laid_out) openTables(runs.back());
  }
  void add(const QueryRecord& query, const std::vector<MatchRecord>& matches)
  {
    auto* run = current();
    if (! run) invalid("No run is open; call beginRun() first");
    const auto& shell = run->shell;
    if (query.source_id >= shell.getSources().size()) invalid("Query refers to an unknown source of its run");
    if (query.source_id < run->last_source)
      invalid("Queries of a run must be added in the order of their sources (source " + std::to_string(query.source_id) + " after source "
              + std::to_string(run->last_source) + ")");
    shell.checkIdentification(ID::QueryId {query.query_id}, query.data);
    bool selected = ! query.selected_match_id;
    for (const auto& match : matches)
    {
      if (match.query_id != query.query_id) invalid("A match does not belong to the query it is added with");
      shell.checkMatch(ID::MatchId {match.match_id}, match.data, match.scores);
      selected = selected || *query.selected_match_id == match.match_id;
    }
    if (! selected) invalid("Selected match does not belong to its query");
    run->last_source = query.source_id;
    run->query_ids.push_back(query.query_id);
    for (const auto& match : matches)
      run->match_ids.push_back(match.match_id);
    if (laid_out)
    {
      write(*run, query, matches);
      return;
    }
    run->buffer.emplace_back(query, matches);
    ++buffered_queries;
    buffered_matches += matches.size();
    buffered_bytes += queryBytes(query.data, IO::metadataBytes(query.data));
    for (const auto& match : matches)
      buffered_bytes += matchBytes(match, IO::metadataBytes(match.data));
    if (buffered_queries >= io.row_group_rows || buffered_matches >= io.row_group_rows || buffered_bytes >= io.row_group_bytes) layOut();
  }
  void endRun()
  {
    auto* run = current();
    if (! run) invalid("No run is open");
    for (auto* ids : {&run->query_ids, &run->match_ids})
    {
      if (! std::is_sorted(ids->begin(), ids->end())) std::sort(ids->begin(), ids->end());
      if (std::adjacent_find(ids->begin(), ids->end()) != ids->end()) invalid("Duplicate query or match ID in run '" + run->shell.getIdentifier() + "'");
    }
    run->ended = true;
    if (laid_out)
    {
      finish(*run);
      runs.pop_back();
    }
  }
  void addInferenceResult(const ID::InferenceResult& result)
  {
    if (! inference_identifiers.insert(result.identifier).second) invalid("Duplicate inference result identifier");
    {
      ID provenance; // checks the result as IdentificationData::addInferenceResult() does
      provenance.addInferenceResult(result);
    }
    io.partition = result.identifier;
    inference.push_back(IO::writeInference(output.path, result, io));
  }
  void close()
  {
    if (current()) endRun();
    // The score columns of matches.parquet were laid out for the score schema of the writer.
    if (! scores.empty() && ! primary) invalid("No run declares the score schema of the writer; for runs without scores, the schema is empty");
    if (! laid_out) layOut();
    io.output->close();
    writeManifest(output.path, manifestJson(io, scores, primary, std::move(manifest_runs), std::move(inference)));
    // The checks of load() on the manifest, e.g. of the score contract for runs without scores.
    readManifest(from_path(output.path));
    output.publish();
    closed = true;
  }
  /// Chooses the typed metadata columns from the buffered records, then writes them.
  void layOut()
  {
    auto query_layout = std::make_shared<IO::MetadataColumns>(), match_layout = std::make_shared<IO::MetadataColumns>();
    for (const auto& run : runs)
      for (const auto& [query, matches] : run.buffer)
      {
        query_layout->count(query.data);
        for (const auto& match : matches)
          match_layout->count(match.data);
      }
    query_layout->choose();
    match_layout->choose();
    io.query_metadata = query_layout;
    io.match_metadata = match_layout;
    laid_out = true;
    while (! runs.empty())
    {
      auto& run = runs.front();
      openTables(run);
      for (const auto& [query, matches] : run.buffer)
        write(run, query, matches);
      run.buffer = {};
      if (! run.ended) break;
      finish(run);
      runs.pop_front();
    }
  }
  void openTables(RunState& run)
  {
    io.partition = run.shell.getUuid();
    run.tables = std::make_unique<RunTables>(output.path, io);
  }
  static void write(RunState& run, const QueryRecord& query, const std::vector<MatchRecord>& matches)
  {
    run.tables->query(query);
    for (const auto& match : matches)
      run.tables->match(match);
  }
  /// Writes the end of an ended run and its descriptor; its ID counters exceed its IDs (sorted by endRun()).
  void finish(RunState& run)
  {
    Json j = runJson(run.shell);
    const auto following = [](UInt64 counter, const std::vector<UInt64>& ids) { return ids.empty() ? counter : std::max(counter, ids.back() + 1); };
    j["next_query_id"] = following(run.shell.getNextQueryId(), run.query_ids);
    j["next_match_id"] = following(run.shell.getNextMatchId(), run.match_ids);
    j["query_count"] = run.query_ids.size();
    j["match_count"] = run.match_ids.size();
    io.partition = run.shell.getUuid();
    run.tables->finish(output.path, run.shell, io, j);
    manifest_runs.push_back(std::move(j));
  }
};

File::Writer::Writer(const std::string& path, const std::vector<ID::ScoreDefinition>& scores): Writer(path, scores, Options {})
{
}
File::Writer::Writer(const std::string& path, const std::vector<ID::ScoreDefinition>& scores, const Options& options)
{
  IO::validateOptions(options);
  impl_ = std::make_unique<Impl>(path, scores, options);
}
File::Writer::~Writer() = default;
void File::Writer::beginRun(const ID::Run& run)
{ impl_->guarded([&] { impl_->beginRun(run); }); }
void File::Writer::add(const QueryRecord& query, const std::vector<MatchRecord>& matches)
{ impl_->guarded([&] { impl_->add(query, matches); }); }
void File::Writer::endRun()
{ impl_->guarded([&] { impl_->endRun(); }); }
void File::Writer::addInferenceResult(const ID::InferenceResult& result)
{ impl_->guarded([&] { impl_->addInferenceResult(result); }); }
void File::Writer::close()
{ impl_->guarded([&] { impl_->close(); }); }
namespace
{
  /// The matches of the selected runs of a bundle, read batch by batch from the shared matches table (see
  /// IdentificationDataArrow::matchStream()). The rows are passed on as stored, with the descriptor indices of the
  /// generic metadata column mapped from the dictionary of their run to one dictionary for the stream.
  class MatchBatchReader : public arrow::RecordBatchReader
  {
  public:
    MatchBatchReader(const std::string& path, const File::ScanOptions& options):
        root_(to_path(path)), validate_unique_ids_(options.validate_unique_ids), io_(options.buffering)
    {
      const auto manifest = readManifest(path);
      io_.input = std::make_shared<IO::ReadPool>();
      const auto scores = readLayout(manifest, io_);
      stored_ = IO::matchSchema(io_.score_columns, *io_.match_metadata);
      columns_ = IO::projectedMatchColumns(options.projection, io_.score_columns, *io_.match_metadata);
      // Runs without score definitions must leave the shared score columns null: they are read for such a run, as
      // in walkRun(), checked and removed if not projected.
      unscored_columns_ = columns_;
      unscored_columns_.insert(unscored_columns_.end(), io_.score_columns.begin(), io_.score_columns.end());
      // The score schema of the dataset, as the manifest declares it once for the scored runs.
      Json definitions = Json::array();
      for (const auto& score : manifest.at("scores"))
        definitions.push_back(score.at("definition"));
      std::vector<std::shared_ptr<arrow::Field>> fields;
      for (const auto& name : columns_)
        fields.push_back(stored_->GetFieldByName(name));
      fields.push_back(arrow::field(IO::partitionColumn("matches"), IO::keyType(), false));
      const auto projected = arrow::schema(fields);
      metadata_column_ = projected->GetFieldIndex("metadata"); // -1 if not projected
      // One dictionary of metadata descriptors for the stream, in the order of the runs. Only the metadata column
      // refers to it, so it is built only if that column is read.
      std::map<std::tuple<std::string, unsigned, unsigned, Int32>, UInt32> ids;
      Json descriptors = Json::array();
      arrow::StringBuilder uuids;
      for (const auto* j : selectRuns(manifest, options.runs))
      {
        const auto d = descriptor(*j, scores);
        Run run {j->at("tables").at("matches"), d.identifier, ! d.scores.empty(), d.next_query_id, d.next_match_id, d.match_count, -1, {}, true};
        if (d.primary_score) run.primary_column = projected->GetFieldIndex(io_.score_columns.at(*d.primary_score));
        if (metadata_column_ >= 0)
        {
          if (! j->at("metadata_descriptors").is_array()) invalid("Metadata dictionary must be an array");
          std::set<UInt32> listed;
          for (const auto& entry : j->at("metadata_descriptors"))
          {
            const auto desc = IO::Dictionary::parse(entry);
            if (descriptors.size() >= std::numeric_limits<UInt32>::max()) invalid("Too many metadata descriptors");
            const auto [found, added] = ids.emplace(
              std::make_tuple(desc.name, static_cast<unsigned>(desc.type), static_cast<unsigned>(desc.unit_type), desc.unit), static_cast<UInt32>(descriptors.size()));
            if (added) descriptors.push_back(IO::Dictionary::toJson(desc));
            if (! listed.insert(found->second).second) invalid("Duplicate metadata descriptor");
            run.identity = run.identity && found->second == run.descriptors.size();
            run.descriptors.push_back(found->second);
          }
        }
        IO::check(uuids.Append(d.uuid));
        runs_.push_back(std::move(run));
      }
      uuids_ = IO::value(uuids.Finish());
      // The typed metadata columns are described only if they are read, as in IdentificationDataArrow::matchTable().
      const Json typed = metadata_column_ >= 0 ? io_.match_metadata->toJson() : Json::array();
      schema_ = projected->WithMetadata(IO::matchTableMetadata(definitions, descriptors, typed, manifest.at("primary_score")));
    }
    std::shared_ptr<arrow::Schema> schema() const override
    { return schema_; }
    arrow::Status ReadNext(std::shared_ptr<arrow::RecordBatch>* batch) override
    {
      batch->reset();
      if (! error_.ok()) return error_;
      try
      {
        while (next_ < runs_.size())
        {
          if (! reader_)
          {
            reader_ = std::make_unique<IO::TableReader>(root_, runs_[next_].matches, stored_, io_, runs_[next_].scored ? columns_ : unscored_columns_);
            if (reader_->rows() != runs_[next_].match_count) invalid("Manifest and table row counts disagree");
            rows_ = 0;
            match_ids_.clear();
            run_indices_.reset();
          }
          if (reader_->nextBatch())
          {
            const auto& run = runs_[next_];
            *batch = convert_(run.scored ? *reader_->currentBatch() : *withoutScores_(reader_->currentBatch(), run), run);
            return arrow::Status::OK();
          }
          if (rows_ != reader_->rows()) invalid("Manifest and table row counts disagree");
          reader_.reset();
          ++next_;
        }
        release_();
      }
      catch (const std::exception& e) // also Json::exception
      {
        error_ = arrow::Status::Invalid(e.what());
        release_();
      }
      return error_;
    }
    arrow::Status Close() override
    {
      next_ = runs_.size();
      release_();
      return arrow::Status::OK();
    }

  private:
    /// Closes the files of the bundle at the end of the stream, after an error and on Close(), so that a reader
    /// kept after reading does not keep the bundle open (Windows refuses to remove or replace open files).
    void release_()
    {
      reader_.reset();
      io_.input.reset();
    }
    struct Run
    {
      /// The slice of the run in matches.parquet
      Json matches;
      std::string identifier;
      /// Whether the run has score definitions
      bool scored;
      UInt64 next_query_id, next_match_id, match_count;
      /// The primary score column in the stream, or -1
      int primary_column;
      /// Stream descriptor of each descriptor of the run
      std::vector<UInt32> descriptors;
      /// Whether the descriptors keep their indices
      bool identity;
    };
    std::shared_ptr<arrow::RecordBatch> convert_(const arrow::RecordBatch& stored, const Run& run)
    {
      const int count = schema_->num_fields() - 1; // without run_uuid
      if (stored.num_columns() != count + 1) invalid("Unexpected projected match columns");
      std::vector<std::shared_ptr<arrow::Array>> columns;
      for (int i = 0; i < count; ++i)
      {
        if (stored.schema()->field(i)->name() != schema_->field(i)->name() || ! stored.column(i)->type()->Equals(*schema_->field(i)->type()))
          invalid("Unexpected projected match columns");
        columns.push_back(stored.column(i));
      }
      const auto rows = stored.num_rows();
      rows_ += static_cast<UInt64>(rows);
      // match_id and query_id come first in every projection.
      const auto& match_ids = static_cast<const arrow::UInt64Array&>(*columns[0]);
      const auto& query_ids = static_cast<const arrow::UInt64Array&>(*columns[1]);
      if (match_ids.null_count() || query_ids.null_count()) invalid("Unexpected null in required column");
      for (int64_t row = 0; row < rows; ++row)
      {
        const auto match = match_ids.Value(row), query = query_ids.Value(row);
        if (! match || match >= run.next_match_id) invalid("Invalid match ID or allocation counter");
        if (! query || query >= run.next_query_id) invalid("Invalid query ID");
        if (validate_unique_ids_ && ! match_ids_.insert(match).second) invalid("Duplicate match ID");
      }
      if (run.primary_column >= 0 && columns[run.primary_column]->null_count()) invalid("Primary score is missing");
      if (metadata_column_ >= 0) columns[metadata_column_] = mapDescriptors_(*columns[metadata_column_], run);
      // The dictionary indices of the run, shared by its batches.
      if (! run_indices_ || run_indices_->length() < rows)
        run_indices_ = IO::value(arrow::MakeArrayFromScalar(arrow::Int32Scalar(static_cast<int32_t>(&run - runs_.data())), rows));
      columns.push_back(std::make_shared<arrow::DictionaryArray>(IO::keyType(), run_indices_->Slice(0, rows), uuids_));
      return arrow::RecordBatch::Make(schema_, rows, std::move(columns));
    }
    /// A batch of a run without score definitions, whose score columns must be null, without those not projected.
    std::shared_ptr<arrow::RecordBatch> withoutScores_(std::shared_ptr<arrow::RecordBatch> stored, const Run& run) const
    {
      for (const auto& name : io_.score_columns)
      {
        const int index = stored->schema()->GetFieldIndex(name);
        if (index < 0) invalid("Unexpected projected match columns");
        const auto& column = *stored->column(index);
        if (column.null_count() != column.length()) invalid("Score value in run " + run.identifier + ", which has no score definitions");
        if (std::find(columns_.begin(), columns_.end(), name) == columns_.end()) stored = IO::value(stored->RemoveColumn(index));
      }
      return stored;
    }
    /// The metadata list column with the descriptor indices of the stream (the column itself if they are the same).
    std::shared_ptr<arrow::Array> mapDescriptors_(const arrow::Array& column, const Run& run) const
    {
      const auto& list = static_cast<const arrow::ListArray&>(column);
      if (list.null_count()) invalid("Null required list");
      const auto begin = list.value_offset(0), end = list.value_offset(list.length());
      const auto entries = std::static_pointer_cast<arrow::StructArray>(list.values()->Slice(begin, end - begin));
      if (entries->null_count()) invalid("Null list item");
      const auto& indices = static_cast<const arrow::UInt32Array&>(*entries->field(0));
      if (indices.null_count()) invalid("Unexpected null in required column");
      for (int64_t i = 0; i < indices.length(); ++i)
        if (indices.Value(i) >= run.descriptors.size()) invalid("Unknown metadata descriptor");
      if (run.identity) return list.Slice(0); // a shallow copy that shares the buffers
      arrow::UInt32Builder mapped;
      IO::check(mapped.Reserve(indices.length()));
      for (int64_t i = 0; i < indices.length(); ++i)
        mapped.UnsafeAppend(run.descriptors[indices.Value(i)]);
      auto children = entries->fields();
      children[0] = IO::value(mapped.Finish());
      const auto items = IO::value(arrow::StructArray::Make(children, entries->struct_type()->fields()));
      arrow::Int32Builder offsets;
      IO::check(offsets.Reserve(list.length() + 1));
      for (int64_t i = 0; i <= list.length(); ++i)
        offsets.UnsafeAppend(list.value_offset(i) - begin);
      const auto relative = std::static_pointer_cast<arrow::Int32Array>(IO::value(offsets.Finish()));
      return std::make_shared<arrow::ListArray>(list.type(), list.length(), relative->values(), items);
    }

    fs::path root_;
    bool validate_unique_ids_;
    IO::Options io_;
    std::vector<std::string> columns_, unscored_columns_;
    /// The columns of matches.parquet, and those of the stream
    std::shared_ptr<arrow::Schema> stored_, schema_;
    std::vector<Run> runs_;
    std::shared_ptr<arrow::Array> uuids_;
    int metadata_column_ = -1;
    Size next_ = 0;
    std::unique_ptr<IO::TableReader> reader_;
    UInt64 rows_ = 0;
    std::unordered_set<UInt64> match_ids_;
    std::shared_ptr<arrow::Array> run_indices_;
    arrow::Status error_;
  };
} // namespace

std::shared_ptr<arrow::RecordBatchReader> IO::matchBatches(const std::string& path, const File::ScanOptions& options)
try
{
  return std::make_shared<MatchBatchReader>(path, options);
}
catch (const Json::exception& error)
{
  invalid(error.what());
}
} // namespace OpenMS
