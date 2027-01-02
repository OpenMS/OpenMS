// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

// A multirun workflow on the owning model, step by step with the peak RSS of each step: loading per-run bundles and
// merging them as IDMerger does, Arrow extraction of the score columns, a rescoring patch that adds a score, FDR,
// best-match and q-value filtering, pooled protein inference, storing the bundle and exporting idXML.

#include "arrow_c_stream.h"

#include <OpenMS/ANALYSIS/ID/FalseDiscoveryRate.h>
#include <OpenMS/ANALYSIS/ID/IdentificationDataInference.h>
#include <OpenMS/FORMAT/ArrowTableStream.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/FORMAT/IdXMLFile.h>
#include <OpenMS/FORMAT/IdentificationDataArrow.h>
#include <OpenMS/FORMAT/IdentificationDataFile.h>
#include <OpenMS/METADATA/ID/IdentificationData.h>
#include <OpenMS/METADATA/ID/IdentificationDataAdapter.h>
#include <OpenMS/PROCESSING/ID/IDFilter.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <unordered_map>

using namespace OpenMS;
using Clock = std::chrono::steady_clock;
using ID = IdentificationData;
namespace fs = std::filesystem;

namespace
{
double seconds(Clock::time_point start)
{ return std::chrono::duration<double>(Clock::now() - start).count(); }

/// VmRSS or VmHWM of this process in KiB (Linux).
UInt64 status(const std::string& key)
{
  std::ifstream file("/proc/self/status");
  for (std::string line; std::getline(file, line);)
    if (line.rfind(key + ":", 0) == 0) return std::stoull(line.substr(key.size() + 1));
  throw std::runtime_error("No " + key + " in /proc/self/status");
}

/// Runs each step with its own peak RSS: the peak (VmHWM) is reset to the current RSS before the step (Linux 4.0 or
/// later), so it includes what earlier steps left resident.
template<class Work, class Rows>
void step(const std::string& name, const Work& work, const Rows& rows)
{
  {
    std::ofstream reset("/proc/self/clear_refs");
    reset << "5";
    if (! reset.flush()) throw std::runtime_error("Cannot reset the peak RSS");
  }
  const auto before = status("VmRSS");
  const auto start = Clock::now();
  work();
  const double elapsed = seconds(start);
  const auto peak = status("VmHWM");
  const auto after = status("VmRSS");
  std::cout << "STEP\t" << name << '\t' << std::setprecision(6) << elapsed << '\t' << before << '\t' << peak << '\t' << after << '\t' << rows()
            << std::endl;
}
void info(const std::string& key, const std::string& value)
{ std::cout << "INFO\t" << key << '\t' << value << std::endl; }

UInt64 matches(const ID& data)
{
  UInt64 n = 0;
  for (const auto& run : data.getRuns())
    n += run.getNumberOfMatches();
  return n;
}
UInt64 bytes(const fs::path& path)
{
  if (! fs::is_directory(path)) return fs::file_size(path);
  UInt64 n = 0;
  for (const auto& entry : fs::recursive_directory_iterator(path))
    if (entry.is_regular_file()) n += entry.file_size();
  return n;
}

ID::ScoreDefinition searchScore()
{
  ID::ScoreDefinition score;
  score.name = "search score";
  score.software = "benchmark engine";
  score.software_version = "1.0";
  return score;
}
ID::ScoreDefinition pepScore()
{
  ID::ScoreDefinition score;
  score.name = "Posterior Error Probability";
  score.higher_better = false;
  return score;
}
ID::ScoreDefinition rescoredScore()
{
  ID::ScoreDefinition score;
  score.name = "rescored score";
  score.software = "benchmark rescorer";
  return score;
}

/// Target peptide k (20,000) of protein P<k/5> (4,000 proteins; every 7th peptide is shared with the next protein),
/// and its decoy of DECOY_P<k/5>. The same peptide maps to the same proteins in every run, as inference requires.
constexpr UInt64 PEPTIDES = 20000;
std::string peptide(UInt64 k, bool decoy)
{
  constexpr char alphabet[] = "ACDEFGHIKLNPQRSTVWY";
  std::string core;
  for (UInt64 n = k, i = 0; i < 4; ++i, n /= 19)
    core += alphabet[n % 19];
  if (decoy) return "SEQ" + std::string(core.rbegin(), core.rend()) + "MSR";
  return "PEP" + core + (k % 5 == 0 ? "M(Oxidation)SK" : "MSK");
}
void evidence(ID::MatchData& match, ID::DatabaseId database, UInt64 k, bool decoy)
{
  const auto protein = k / 5;
  const UInt32 start = 10 * (k % 5);
  match.sequence_evidence.push_back({database, (decoy ? "DECOY_P" : "P") + std::to_string(protein), start, start + 11, 'K', 'A'});
  if (! decoy && k % 7 == 0)
    match.sequence_evidence.push_back({database, "P" + std::to_string((protein + 1) % (PEPTIDES / 5)), start + 100, start + 111, 'R', 'G'});
}

/// One bundle per run, as a search engine adapter writes them: @p matches_per_run matches, two candidates per spectrum
/// (60% of the first candidates are correct targets, the others are targets or decoys of lower scores), a search
/// score (primary) and a posterior error probability, and two metadata values per match (typed meta_ columns).
void generate(const fs::path& directory, UInt64 runs, UInt64 matches_per_run)
{
  if (matches_per_run % 2) throw std::invalid_argument("Matches per run must be even (two candidates per spectrum)");
  if (fs::exists(directory)) throw std::invalid_argument("Existing output directory");
  fs::create_directories(directory);
  ID::RunSettings settings;
  settings.software = "benchmark engine";
  settings.software_version = "1.0";
  settings.search.charges = "2:4";
  settings.search.variable_modifications = {"Oxidation (M)"};
  settings.search.missed_cleavages = 2;
  settings.search.precursor_mass_tolerance = 10;
  settings.search.precursor_mass_tolerance_ppm = true;
  settings.search.fragment_mass_tolerance = 0.02;
  const auto start = Clock::now();
  for (UInt64 r = 0; r < runs; ++r)
  {
    std::mt19937_64 random(1000 + r);
    std::uniform_int_distribution<UInt64> any_peptide(0, PEPTIDES - 1);
    std::uniform_real_distribution<double> uniform(0, 1);
    std::normal_distribution<double> correct(32, 6), wrong(16, 5), second(14, 5);
    ID data;
    auto& run = data.addRun("search-" + std::to_string(r));
    run.setSettings(settings);
    ID::SourceFile file;
    file.path = "/data/sample-" + std::to_string(r) + ".mzML";
    const auto source = run.addSource(file);
    ID::Database database;
    database.path = "benchmark.fasta";
    const auto database_id = run.addDatabase(database);
    const auto raw = run.addScore(searchScore());
    run.addScore(pepScore());
    run.setPrimaryScore(raw);
    for (UInt64 q = 0; q < matches_per_run / 2; ++q)
    {
      ID::Observation spectrum;
      spectrum.data_id = "scan=" + std::to_string(2 * q + 1);
      spectrum.rt = q * 0.1;
      spectrum.mz = 400.0 + 1200.0 * uniform(random);
      const auto query = run.addIdentification(source, spectrum);
      for (int rank = 1; rank <= 2; ++rank)
      {
        const bool right = rank == 1 && uniform(random) < 0.6;
        const bool decoy = ! right && uniform(random) < 0.5;
        const auto k = any_peptide(random);
        const double score = right ? correct(random) : (rank == 1 ? wrong(random) : second(random));
        ID::MatchData match;
        match.representation = peptide(k, decoy);
        match.charge = 2 + static_cast<Int>(q % 3);
        match.target_decoy = decoy ? ID::TargetDecoy::DECOY : ID::TargetDecoy::TARGET;
        evidence(match, database_id, k, decoy);
        match.setMetaValue("matched_peaks", static_cast<Int>(score));
        match.setMetaValue("delta_mass_ppm", 10 * uniform(random) - 5);
        run.addMatch(query, match, {score, 1.0 / (1.0 + std::exp((score - 22.0) / 2.5))});
      }
    }
    auto number = std::to_string(r); // zero-padded, so that the inputs sort in run order
    number.insert(0, number.size() < 5 ? 5 - number.size() : 0, '0');
    IdentificationDataFile::store((directory / ("run-" + number + ".idparquet")).string(), data);
  }
  std::cout << "INFO\tgenerate_s\t" << seconds(start) << '\n';
}

void workflow(const fs::path& directory, const fs::path& output)
{
  std::vector<fs::path> inputs;
  for (const auto& entry : fs::directory_iterator(directory))
    if (entry.path().extension() == ".idparquet") inputs.push_back(entry.path());
  std::sort(inputs.begin(), inputs.end());
  if (inputs.empty()) throw std::invalid_argument("No .idparquet inputs");
  if (fs::exists(output)) throw std::invalid_argument("Existing output directory");
  fs::create_directories(output);
  info("inputs", std::to_string(inputs.size()));
  info("baseline_rss_kib", std::to_string(status("VmRSS")));

  // IDMerger: the first input is loaded into the result, every further one into a dataset that is merged.
  ID data;
  double load_s = 0, merge_s = 0;
  std::vector<double> merges;
  step(
    "load + merge",
    [&] {
      for (Size i = 0; i < inputs.size(); ++i)
      {
        ID more;
        auto start = Clock::now();
        FileHandler().loadIdentifications(inputs[i].string(), i ? more : data, {FileTypes::IDPARQUET});
        load_s += seconds(start);
        if (! i) continue;
        start = Clock::now();
        data.merge(more);
        merges.push_back(seconds(start));
        merge_s += merges.back();
      }
    },
    [&] { return matches(data); });
  info("load_s", std::to_string(load_s));
  info("merge_s", std::to_string(merge_s));
  if (! merges.empty())
  {
    info("first_merge_s", std::to_string(merges.front()));
    info("last_merge_s", std::to_string(merges.back()));
  }

  // Arrow extraction of the score columns (and the keys) through the C stream interface, read into columns.
  ArrowC::KeyedValues patch;
  patch.value_column = "score_rescored_score"; // the column name of rescoredScore() (checked by applyPatch() below)
  std::vector<double> search, pep;
  step(
    "Arrow extraction",
    [&] {
      IdentificationDataFile::Projection projection;
      projection.molecule = false;
      projection.evidence = false;
      projection.annotations = false;
      projection.metadata = false;
      auto stream = ArrowTableStream::exportMatches(data, projection);
      ArrowC::Schema schema;
      ArrowC::schema(*stream, schema);
      const auto uuid = ArrowC::column(schema.value, "run_uuid"), id = ArrowC::column(schema.value, "match_id");
      const auto raw = ArrowC::column(schema.value, "score_search_score"), probability = ArrowC::column(schema.value, "score_posterior_error_probability");
      ArrowC::requireFormat(schema.value, id, "L");
      ArrowC::requireFormat(schema.value, raw, "g");
      ArrowC::requireFormat(schema.value, probability, "g");
      std::unordered_map<std::string, int32_t> runs;
      ArrowC::Batch batch;
      while (ArrowC::next(*stream, batch))
      {
        const auto& b = batch.value;
        for (int64_t row = 0; row < b.length; ++row)
        {
          auto key = ArrowC::dictionaryText(*schema.value.children[uuid], b, *b.children[uuid], row);
          const auto [found, added] = runs.emplace(std::move(key), static_cast<int32_t>(patch.dictionary.size()));
          if (added) patch.dictionary.push_back(found->first);
          patch.runs.push_back(found->second);
          patch.match_ids.push_back(ArrowC::value<uint64_t>(b, *b.children[id], row));
          if (! ArrowC::valid(b, *b.children[raw], row) || ! ArrowC::valid(b, *b.children[probability], row))
            throw std::runtime_error("Missing score");
          search.push_back(ArrowC::value<double>(b, *b.children[raw], row));
          pep.push_back(ArrowC::value<double>(b, *b.children[probability], row));
        }
      }
    },
    [&] { return patch.runs.size(); });
  if (patch.runs.size() != matches(data)) throw std::runtime_error("Extracted row count differs");

  // Rescoring: a new score from the extracted columns, added to the dataset with a patch.
  patch.values.resize(search.size());
  for (Size i = 0; i < search.size(); ++i)
    patch.values[i] = search[i] * (1.0 - pep[i]);
  std::vector<double>().swap(search);
  std::vector<double>().swap(pep);
  const auto rows = patch.runs.size();
  step(
    "apply patch (add score)",
    [&] {
      auto stream = ArrowTableStream::allocate();
      ArrowC::exportStream(std::move(patch), 65536, stream.get());
      IdentificationDataArrow::PatchOptions options;
      options.add_scores = {rescoredScore()};
      const auto result = IdentificationDataArrow::applyPatch(data, stream.get(), options);
      if (result.rows != rows || result.added != std::vector<std::string> {"score_rescored_score"}) throw std::runtime_error("Unexpected patch result");
    },
    [&] { return rows; });

  ID::ScoreDefinition q_value;
  step(
    "FDR",
    [&] { q_value = FalseDiscoveryRate().applyToObservationMatches(data, rescoredScore()); },
    [&] {
      UInt64 n = 0;
      for (const auto& run : data.getRuns())
      {
        const auto view = run.bindScore(run.findScore(q_value));
        for (const auto& source : run.getSources())
          for (const auto& query : source.identifications)
            for (const auto& match : query.getMatches())
              n += view(match).has_value();
      }
      return n;
    });
  step("best match per spectrum", [&] { IDFilter::keepBestMatchPerObservation(data, rescoredScore()); }, [&] { return matches(data); });
  step("q-value <= 0.01", [&] { IDFilter::filterObservationMatchesByScore(data, q_value, 0.01); }, [&] { return matches(data); });

  ID::InferenceResult inference;
  step(
    "protein inference",
    [&] {
      std::vector<IdentificationDataInference::Input> inference_inputs;
      for (const auto& run : data.getRuns())
        inference_inputs.push_back({run.getUuid(), run.findScore(pepScore())});
      inference = IdentificationDataInference::infer(data, inference_inputs, "pooled");
      data.addInferenceResult(inference);
    },
    [&] { return inference.proteins.getHits().size(); });

  const auto bundle = output / "merged.idparquet";
  step("store .idparquet", [&] { IdentificationDataFile::store(bundle.string(), data); }, [&] { return matches(data); });
  info("idparquet_bytes", std::to_string(bytes(bundle)));

  IdentificationDataAdapter::LegacyResult legacy;
  step(
    "legacy export (toLegacy)",
    [&] {
      IdentificationDataAdapter::ExportOptions options;
      options.loss_policy = IdentificationDataAdapter::LossPolicy::ALLOW; // the rescored score and q-value are secondary scores
      legacy = IdentificationDataAdapter::toLegacy(data, options);
    },
    [&] {
      UInt64 n = 0;
      for (const auto& query : legacy.peptides)
        n += query.getHits().size();
      return n;
    });
  info("legacy_losses", std::to_string(legacy.losses.size()));
  const auto idxml = output / "merged.idXML";
  step("store idXML", [&] { IdXMLFile().store(idxml.string(), legacy.proteins, legacy.peptides); }, [&] { return legacy.peptides.size(); });
  info("idxml_bytes", std::to_string(bytes(idxml)));
}
} // namespace

int main(int argc, char** argv)
{
  try
  {
    const std::string mode = argc > 1 ? argv[1] : "";
    if (mode == "generate" && argc == 5) generate(argv[2], std::stoull(argv[3]), std::stoull(argv[4]));
    else if (mode == "run" && argc == 4)
      workflow(argv[2], argv[3]);
    else
    {
      std::cerr << "Usage: IdentificationDataWorkflowBenchmark generate INPUT_DIRECTORY RUNS MATCHES_PER_RUN\n"
                   "       IdentificationDataWorkflowBenchmark run INPUT_DIRECTORY OUTPUT_DIRECTORY\n";
      return 2;
    }
    return 0;
  }
  catch (const std::exception& error)
  {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
