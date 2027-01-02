// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

// Reading bundles with many runs: inspect(), the manifest, matchStream() with and without the generic metadata
// column, loadRun() and load(). Driven by run_many_runs.py; each operation runs in its own process.

#include "arrow_c_stream.h"

#include <OpenMS/FORMAT/ArrowTableStream.h>
#include <OpenMS/FORMAT/IdentificationDataArrow.h>
#include <OpenMS/FORMAT/IdentificationDataFile.h>
#include <OpenMS/METADATA/ID/IdentificationData.h>
#include <chrono>
#include <filesystem>
#include <iomanip>
#include <iostream>

using namespace OpenMS;
using Clock = std::chrono::steady_clock;
using ID = IdentificationData;
using IO = IdentificationDataFile;

namespace
{
void timing(const std::string& phase, Clock::time_point start)
{ std::cout << "TIME\t" << phase << '\t' << std::setprecision(12) << std::chrono::duration<double>(Clock::now() - start).count() << std::endl; }
void count(const std::string& name, UInt64 value)
{ std::cout << "COUNT\t" << name << '\t' << value << '\n'; }
/// Rows and the sum of the primary (first) score, compared by the driver between operations.
void digest(UInt64 rows, double checksum)
{ std::cout << "DIGEST\t" << rows << '\t' << std::setprecision(17) << checksum << '\n'; }

std::vector<ID::ScoreDefinition> scoreSchema()
{
  ID::ScoreDefinition raw;
  raw.name = "search score";
  raw.software = "benchmark engine";
  raw.software_version = "1.0";
  ID::ScoreDefinition pep;
  pep.name = "Posterior Error Probability";
  pep.higher_better = false;
  return {raw, pep};
}

/**
  Writes @p runs runs of @p matches_per_run queries with one match each, with the IdentificationDataFile::Writer
  (as a producer of many runs would, without an owning dataset). Every other match has one value in the generic
  metadata list (each key is rare, in under 10% of the matches, so no typed meta_ column is chosen):
  - "0": none
  - a number N: N distinct keys in the bundle, shared by the runs (consecutive keys, so a run uses up to
    matches_per_run / 2 of them)
  - "own": every run has its own keys, one per value (matches_per_run / 2 per run), as converter traces had
*/
void write(const std::string& path, UInt64 runs, UInt64 matches_per_run, const std::string& keys)
{
  const bool own = keys == "own";
  const UInt64 shared = own ? 0 : std::stoull(keys);
  const auto schema = scoreSchema();
  ID::RunSettings settings;
  settings.software = "benchmark engine";
  settings.software_version = "1.0";
  settings.search.charges = "2:4";
  settings.search.fixed_modifications = {"Carbamidomethyl (C)"};
  settings.search.variable_modifications = {"Oxidation (M)"};
  settings.search.missed_cleavages = 2;
  settings.search.precursor_mass_tolerance = 10;
  settings.search.precursor_mass_tolerance_ppm = true;
  settings.search.fragment_mass_tolerance = 0.02;
  UInt64 rows = 0, values = 0;
  double checksum = 0;
  const auto start = Clock::now();
  IO::Writer writer(path, schema);
  for (UInt64 r = 0; r < runs; ++r)
  {
    ID::Run run("search-" + std::to_string(r));
    run.setSettings(settings);
    ID::SourceFile file;
    file.path = "/data/run-" + std::to_string(r) + ".mzML";
    run.addSource(file);
    ID::Database database;
    database.path = "benchmark.fasta";
    const auto database_id = run.addDatabase(database);
    for (const auto& definition : schema)
      run.addScore(definition);
    run.setPrimaryScore(run.getScoreId(0));
    writer.beginRun(run);
    for (UInt64 i = 0; i < matches_per_run; ++i, ++rows)
    {
      IO::QueryRecord query;
      query.query_id = i + 1;
      query.data.data_id = "scan=" + std::to_string(i + 1);
      query.data.rt = i * 0.5;
      query.data.mz = 400.0 + (rows % 1000) / 2.0;
      IO::MatchRecord match;
      match.match_id = i + 1;
      match.query_id = query.query_id;
      match.data.representation = rows % 3 ? "PEPTIDEK" : "PEPTM(Oxidation)IDER";
      match.data.charge = 2 + rows % 3;
      match.data.target_decoy = rows % 10 ? ID::TargetDecoy::TARGET : ID::TargetDecoy::DECOY;
      match.data.sequence_evidence.push_back({database_id, "P" + std::to_string(rows % 5000), 10, 18, 'K', 'A'});
      const double score = 10.0 + rows % 100;
      match.scores = {score, (rows % 100) / 128.0};
      checksum += score;
      if (i % 2 && (own || shared))
      {
        const auto key = own ? "bench_r" + std::to_string(r) + "_" + std::to_string(i / 2) : "bench_" + std::to_string(values % shared);
        match.data.setMetaValue(key, static_cast<Int>(i));
        ++values;
      }
      writer.add(query, {match});
    }
    writer.endRun();
  }
  writer.close();
  timing("write", start);
  digest(rows, checksum);
  UInt64 bytes = 0;
  for (const auto& entry : std::filesystem::recursive_directory_iterator(path))
    if (entry.is_regular_file()) bytes += entry.file_size();
  count("bundle_bytes", bytes);
  count("manifest_bytes", std::filesystem::file_size(std::filesystem::path(path) / "manifest.json"));
  count("metadata_values", values);
}

/// The stream of all matches: score columns only, or scores and the metadata columns.
void stream(const std::string& path, bool metadata)
{
  IO::ScanOptions options;
  options.projection.molecule = false;
  options.projection.evidence = false;
  options.projection.annotations = false;
  options.projection.metadata = metadata;
  const auto start = Clock::now();
  auto stream = ArrowTableStream::allocate();
  IdentificationDataArrow::matchStream(path, options, stream.get());
  timing("open", start);
  ArrowC::Schema schema;
  ArrowC::schema(*stream, schema);
  const auto score = ArrowC::column(schema.value, "score_search_score");
  ArrowC::requireFormat(schema.value, score, "g");
  UInt64 rows = 0, batches = 0;
  double checksum = 0;
  ArrowC::Batch batch;
  while (ArrowC::next(*stream, batch))
  {
    if (! batches++) timing("first_batch", start);
    const auto& column = *batch.value.children[score];
    for (int64_t row = 0; row < batch.value.length; ++row)
      if (ArrowC::valid(batch.value, column, row)) checksum += ArrowC::value<double>(batch.value, column, row);
    rows += batch.value.length;
  }
  timing("end", start);
  digest(rows, checksum);
  count("batches", batches);
  count("columns", schema.value.n_children);
  // The descriptors of the generic metadata column for the whole stream (JSON in the schema metadata).
  count("stream_descriptor_bytes", ArrowC::metadata(schema.value, "openms:metadata_descriptors").size());
}

double primarySum(const ID::Run& run, UInt64& rows)
{
  double checksum = 0;
  const auto primary = run.bindScore(*run.getPrimaryScore());
  for (const auto& source : run.getSources())
    for (const auto& query : source.identifications)
      for (const auto& match : query.getMatches())
      {
        checksum += *primary(match);
        ++rows;
      }
  return checksum;
}
} // namespace

int main(int argc, char** argv)
{
  try
  {
    if (argc < 3)
    {
      std::cerr << "Usage: IdentificationDataManyRunsBenchmark write BUNDLE RUNS MATCHES_PER_RUN KEYS (0, a number of keys or 'own')\n"
                   "       IdentificationDataManyRunsBenchmark inspect|stream-scores|stream-metadata|load-run|load BUNDLE\n";
      return 2;
    }
    const std::string mode = argv[1], path = argv[2];
    if (mode == "write")
    {
      if (argc != 6) throw std::invalid_argument("write needs BUNDLE RUNS MATCHES_PER_RUN KEYS");
      if (std::filesystem::exists(path)) throw std::invalid_argument("Existing output");
      write(path, std::stoull(argv[3]), std::stoull(argv[4]), argv[5]);
      return 0;
    }
    if (argc != 3) throw std::invalid_argument(mode + " needs BUNDLE");
    if (mode == "inspect")
    {
      const auto start = Clock::now();
      const auto runs = IO::inspect(path);
      timing("inspect", start);
      UInt64 rows = 0;
      for (const auto& run : runs)
        rows += run.match_count;
      count("runs", runs.size());
      count("rows", rows);
    }
    else if (mode == "stream-scores" || mode == "stream-metadata")
      stream(path, mode == "stream-metadata");
    else if (mode == "load-run")
    {
      // The last run: the manifest is searched for it.
      const auto runs = IO::inspect(path);
      const auto start = Clock::now();
      const auto run = IO::loadRun(path, runs.back().identifier);
      timing("load_run", start);
      UInt64 rows = 0;
      const double checksum = primarySum(run, rows);
      if (rows != runs.back().match_count) throw std::runtime_error("Loaded run row count differs");
      count("rows", rows);
      count("checksum", static_cast<UInt64>(checksum));
    }
    else if (mode == "load")
    {
      const auto start = Clock::now();
      ID data;
      IO::load(path, data);
      timing("load", start);
      UInt64 rows = 0;
      double checksum = 0;
      for (const auto& run : data.getRuns())
        checksum += primarySum(run, rows);
      digest(rows, checksum);
    }
    else
      throw std::invalid_argument("Unknown operation " + mode);
    return 0;
  }
  catch (const std::exception& error)
  {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
