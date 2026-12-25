// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
#include <OpenMS/FORMAT/QPXIdentity.h>
#include <arrow/api.h>
#include <arrow/io/api.h>
#include <chrono>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <parquet/arrow/reader.h>
#include <parquet/file_reader.h>
#include <results/QpxExport.h>
#include <stdexcept>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace OpenMS;
using namespace OpenMS::OpenDIA;
namespace fs = std::filesystem;
namespace
{
void require(bool condition, const std::string& message)
{
  if (! condition) throw std::runtime_error(message);
}
template<typename T>
T take(arrow::Result<T> result)
{
  if (! result.ok()) throw std::runtime_error(result.status().ToString());
  return std::move(result).ValueOrDie();
}
std::shared_ptr<arrow::Table> read(const fs::path& path)
{
  auto input = take(arrow::io::ReadableFile::Open(path.string()));
  auto reader = take(parquet::arrow::OpenFile(input, arrow::default_memory_pool()));
  std::shared_ptr<arrow::Table> table;
  auto status = reader->ReadTable(&table);
  require(status.ok(), status.ToString());
  require(table->ValidateFull().ok(), "invalid linked-reader table");
  return take(table->CombineChunks());
}
/// Whole file content, to show that a rejected write left the previous file untouched.
std::string bytes(const fs::path& path)
{
  std::ifstream in(path, std::ios::binary);
  require(in.good(), "cannot read " + path.string());
  return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}
template<typename Array>
std::shared_ptr<Array> column(const std::shared_ptr<arrow::Table>& table, const std::string& name)
{
  auto col = table->GetColumnByName(name);
  require(col && col->num_chunks() == 1, "missing column " + name);
  return std::static_pointer_cast<Array>(col->chunk(0));
}
double extensionNumber(const std::shared_ptr<arrow::Table>& table, const std::string& name, std::int64_t row)
{ return std::stod(column<arrow::StringArray>(table, "x_opendia_" + name)->GetString(row)); }
std::shared_ptr<arrow::FloatArray> intensities(const std::shared_ptr<arrow::Table>& table)
{
  auto values = std::static_pointer_cast<arrow::StructArray>(column<arrow::ListArray>(table, "intensities")->values());
  return std::static_pointer_cast<arrow::FloatArray>(values->field(1));
}
bool exact(double a, double b)
{ return std::memcmp(&a, &b, sizeof(double)) == 0; }
AnalysisLibrary library()
{
  AnalysisLibrary lib;
  lib.index.emplace("original_42", 0);
  lib.index.emplace("DECOY_original_42", 1);
  for (const auto& id : {"original_42", "DECOY_original_42"})
  {
    AnalysisLibrary::Precursor p;
    p.id = lib.index.find(id)->first;
    p.sequence = "PEPM(Oxidation)IDEK";
    p.charge = 2;
    p.mz = 512.1234567890123;
    p.has_library_rt = true;
    p.library_rt = 17.123456789;
    p.decoy = lib.precursors.size() == 1;
    lib.precursors.push_back(p);
  }
  return lib;
}
RunResult run()
{
  RunResult result;
  result.run = "/raw/acquisition.mzML";
  result.calibration_json = "{\"rt\":1.23456789012345}";
  result.feature_names = {"scorer_a", "scorer_b"};
  for (std::uint32_t i = 0; i < 3; ++i)
  {
    RunWindow w;
    w.precursor = i == 2 ? 1 : 0;
    w.candidate = i;
    w.peak.rt_apex = 1000.123456789 + static_cast<double>(i) * 1e-8;
    w.peak.rt_start = 998.123456789;
    w.peak.rt_end = 1002.987654321;
    w.peak.area = i == 0 ? 0.0 : 123456789.12345679;
    w.score = i == 1 ? 10.0f : 2.0f;
    w.q_value = 0.003 + i * 0.001;
    w.network_score = 1.2345678f + i;
    w.network_q_value = 0.023 + i * 0.001;
    result.windows.push_back(w);
    result.features.push_back(std::nextafter(0.1234567f, 1.0f));
    result.features.push_back(-2.345678f - i);
  }
  return result;
}
} // namespace

int main(int argc, char** argv)
{
  try
  {
    require(argc > 1, "test needs an output directory");
    // Use a fresh workspace per invocation. CTest reuses argv[1], so a .partial. file left by an
    // interrupted earlier run must not fail the partial-file check at the end of this run.
    const fs::path output = fs::path(argv[1]) / ("run_" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    fs::remove_all(output);
    fs::create_directories(output);
    auto lib = library();
    auto sample = run();
    require(outputFeatureId(sample.run, "original_42", 0)
              == QPXIdentity::deriveId(
                {QPXIdentity::Value {std::string("acquisition")}, QPXIdentity::Value {std::string("original_42")}, QPXIdentity::Value {Int64 {0}}}),
            "identity composite");
    require(outputFeatureId(sample.run, "original_42", 0) != outputFeatureId(sample.run, "original_42", 1), "candidate identity collision");
    writeCandidateEvidence(output.string(), lib, sample);
    const auto candidate_path = output / "opendia/acquisition.candidates.parquet";
    auto candidates = read(candidate_path);
    require(candidates->num_rows() == 3, "all candidate rows retained");
    require(candidates->schema()->GetFieldByName("scorer_a")->type()->id() == arrow::Type::FLOAT, "scorer float32 schema");
    for (int i = 0; i < 3; ++i)
    {
      require(column<arrow::FloatArray>(candidates, "scorer_a")->Value(i) == sample.features[i * 2], "scorer float bits");
      require(exact(column<arrow::DoubleArray>(candidates, "opendia_area")->Value(i), sample.windows[i].peak.area), "candidate area precision");
      require(exact(column<arrow::DoubleArray>(candidates, "opendia_rt_apex")->Value(i), sample.windows[i].peak.rt_apex), "candidate RT precision");
    }
    require(! column<arrow::BooleanArray>(candidates, "opendia_winner")->Value(0)
              && column<arrow::BooleanArray>(candidates, "opendia_winner")->Value(1),
            "winner flag");
    auto footer = candidates->schema()->metadata();
    require(take(footer->Get("identity_composite")) == "run_file_name,opendia_precursor_id,opendia_candidate_row", "identity metadata");
    require(take(footer->Get("opendia_calibration_json")) == sample.calibration_json, "calibration metadata");
    require(footer->FindKey("opendia_peakgroup_fdr") < 0 && footer->FindKey("opendia_entity_inference_context") < 0,
            "unfiltered candidates record no reporting options");

    Quantification quant;
    quant.global_precursor_q = {0.123, 0.234};
    quant.precursor_peptide = {0, UINT32_MAX};
    quant.precursor_protein_group = {0, UINT32_MAX};
    QuantifiedEntity peptide;
    peptide.id = "PEPMIDEK";
    peptide.global_q_value = 0.345;
    peptide.runs.push_back({0, 10, 0.456, 0, false});
    peptide.global_p_value = 0.123456789012345;
    peptide.global_pep = 0.234567890123456;
    peptide.runs[0].p_value = 0.345678901234567;
    peptide.runs[0].pep = 0.456789012345678;
    peptide.runs[0].experiment_q_value = 0.567890123456789;
    peptide.runs[0].experiment_p_value = 0.678901234567890;
    peptide.runs[0].experiment_pep = 0.789012345678901;
    quant.peptides.push_back(peptide);
    QuantifiedEntity group;
    group.id = "P1;P2";
    group.proteins = {"P1", "P2"};
    group.global_q_value = 0.567;
    group.runs.push_back({0, 10, 0.678, 0, false});
    quant.protein_groups.push_back(group);
    GeneAnnotations genes {{"original_42", "GENE1; GENE2;GENE1;"}};
    writeQpxDataset(output.string(), lib, {sample}, quant, genes, {});
    auto features = read(output / "opendia.feature.parquet");
    auto feature_footer = features->schema()->metadata();
    require(take(feature_footer->Get("identity_source")) == "supplied", "canonical producer supplied identity");
    require(take(feature_footer->Get("opendia_identity_composite")) == "run_file_name,opendia_precursor_id,opendia_candidate_row",
            "producer identity retained");
    require(features->schema()->GetFieldByName("x_opendia_area")->type()->id() == arrow::Type::STRING,
            "canonical extensions are standard nullable strings");
    require(exact(extensionNumber(features, "area", 1), sample.windows[1].peak.area), "canonical string area exact double");
    require(exact(extensionNumber(features, "rt_apex", 1), sample.windows[1].peak.rt_apex), "canonical string apex exact double");
    require(features->num_rows() == 3, "canonical all candidates including decoys");
    require(column<arrow::BooleanArray>(features, "is_decoy")->Value(2), "decoy retained");
    require(column<arrow::Int64Array>(features, "feature_id")->Value(0) != column<arrow::Int64Array>(features, "feature_id")->Value(1),
            "rounded RT no collision");
    require(column<arrow::FloatArray>(features, "rt")->Value(0) == column<arrow::FloatArray>(features, "rt")->Value(1), "fixture RT rounds together");
    require(intensities(features)->IsNull(0) && ! intensities(features)->IsNull(1), "nonwinner intensity null");
    require(column<arrow::FloatArray>(features, "observed_mz")->null_count() == 3, "no fabricated observed m/z");
    require(column<arrow::DoubleArray>(features, "posterior_error_probability")->null_count() == 3, "no fabricated PEP");
    require(column<arrow::StringArray>(features, "sequence")->GetString(0) == "PEPMIDEK", "unmodified sequence");
    require(column<arrow::StringArray>(features, "peptidoform")->GetString(0).find("UNIMOD:35") != std::string::npos, "canonical ProForma");
    require(column<arrow::ListArray>(features, "pg_accessions")->IsNull(2), "unresolved group does not use ambiguous union");
    require(column<arrow::ListArray>(features, "gg_names")->IsNull(2), "gene map keyed by precursor ID");
    require(column<arrow::ListArray>(features, "gg_names")->value_length(0) == 2, "gene annotations split and deduplicated");
    require(column<arrow::FloatArray>(features, "predicted_rt")->null_count() == 3, "source iRT is not predicted seconds");
    require(exact(extensionNumber(features, "library_rt", 0), lib.precursors[0].library_rt), "raw library RT preserved");
    require(column<arrow::DoubleArray>(features, "global_qvalue")->Value(0) == 0.123, "global precursor q independent");
    require(column<arrow::DoubleArray>(features, "precursor_qvalue")->Value(0) == sample.windows[0].q_value, "run precursor q independent");
    require(column<arrow::DoubleArray>(features, "peptide_qvalue")->Value(0) == 0.456, "peptide q independent");
    require(extensionNumber(features, "pg_qvalue", 0) == 0.678, "protein q independent");
    require(exact(extensionNumber(features, "mz", 0), lib.precursors[0].mz), "mz exact double");
    require(exact(extensionNumber(features, "rt_start", 0), sample.windows[0].peak.rt_start), "boundary exact double");
    require(exact(extensionNumber(features, "rt_end", 0), sample.windows[0].peak.rt_end), "end exact double");
    require(extensionNumber(features, "peptide_experiment_qvalue", 0) == peptide.runs[0].experiment_q_value,
            "experiment-wide peptide q is distinct from run q");
    // QPX unique: true only if every source accession of the peptide is in the assigned group.
    for (const auto& [sources, expected] : std::vector<std::pair<std::vector<std::string>, bool>> {{{"P1", "P2"}, true}, {{"P1", "P3"}, false}})
    {
      auto shared = quant;
      shared.peptides[0].proteins = sources;
      const auto dir = output / ("unique_" + std::to_string(expected));
      fs::create_directories(dir);
      writeQpxDataset(dir.string(), lib, {sample}, shared, genes, {});
      require(column<arrow::BooleanArray>(read(dir / "opendia.feature.parquet"), "unique")->Value(0) == expected,
              "QPX unique uses the source accessions of the peptide");
    }
    auto inference = read(output / "opendia/inference.parquet");
    require(inference->num_rows() == 6, "two entity levels, three contexts each");
    const auto contexts = column<arrow::StringArray>(inference, "context");
    require(contexts->GetString(0) == "run-specific" && contexts->GetString(1) == "experiment-wide"
              && contexts->GetString(2) == "global", "explicit context identities");
    require(column<arrow::StringArray>(inference, "run_file_name")->IsNull(2), "global inference has no run");
    require(exact(column<arrow::DoubleArray>(inference, "p_value")->Value(0), peptide.runs[0].p_value), "inference run p-value exact");
    require(exact(column<arrow::DoubleArray>(inference, "pep")->Value(1), peptide.runs[0].experiment_pep), "inference experiment PEP exact");
    require(exact(column<arrow::DoubleArray>(inference, "p_value")->Value(2), peptide.global_p_value), "inference global p-value exact");
    require(column<arrow::DoubleArray>(inference, "p_value")->IsNull(3), "unavailable inference is null");
    require(take(feature_footer->Get("opendia_entity_inference_reference")) == "10.1038/nmeth.4398", "published method metadata");
    auto pg = read(output / "opendia.pg.parquet");
    require(pg->num_rows() == 1 && column<arrow::FloatArray>(pg, "intensity")->IsNull(0), "PG missing area is null");
    require(column<arrow::DoubleArray>(pg, "global_qvalue")->Value(0) == 0.567 && column<arrow::DoubleArray>(pg, "pg_qvalue")->Value(0) == 0.678,
            "PG global/run q");
    auto run_view = read(output / "opendia.run.parquet");
    require(column<arrow::StringArray>(run_view, "x_opendia_calibration_json")->GetString(0) == sample.calibration_json, "run calibration");
    auto sample_view = read(output / "opendia.sample.parquet");
    require(sample_view->num_rows() == 1 && column<arrow::StringArray>(sample_view, "sample_accession")->GetString(0) == "opendia_run:acquisition",
            "technical sample mapping");
    require(column<arrow::ListArray>(run_view, "samples")->value_length(0) == 1, "run maps one LFQ sample");
    require(column<arrow::StringArray>(run_view, "instrument")->IsNull(0), "unavailable instrument remains null");
    require(fs::exists(output / "opendia.provenance.parquet") && ! fs::exists(output / "opendia.psm.parquet")
              && ! fs::exists(output / "opendia.mz.parquet"),
            "honest dataset views");

    // Target and decoy entities legitimately share resolved protein accessions.
    auto paired = quant;
    auto decoy_group = group;
    decoy_group.id = "DECOY_" + group.id;
    decoy_group.decoy = true;
    decoy_group.global_q_value = std::numeric_limits<double>::quiet_NaN();
    decoy_group.runs[0].q_value = std::numeric_limits<double>::quiet_NaN();
    paired.protein_groups.push_back(decoy_group);
    paired.precursor_protein_group[1] = 1;
    QuantifiedEntity prefix_collision;
    prefix_collision.id = "DECOY_P1";
    prefix_collision.proteins = {"DECOY_P1"};
    paired.protein_groups.push_back(prefix_collision);
    writeQpxDataset((output / "paired").string(), lib, {sample}, paired, {}, {});
    auto paired_pg = read(output / "paired/opendia.pg.parquet");
    require(paired_pg->num_rows() == 2, "target and decoy PG retained");
    require(column<arrow::Int64Array>(paired_pg, "pg_id")->Value(0) != column<arrow::Int64Array>(paired_pg, "pg_id")->Value(1),
            "decoy-aware protein identity");
    require(column<arrow::StringArray>(paired_pg, "anchor_protein")->GetString(1) == "DECOY_DECOY_P1",
            "derived decoy accession avoids real target collision");
    auto paired_features = read(output / "paired/opendia.feature.parquet");
    require(column<arrow::StringArray>(paired_features, "anchor_protein")->GetString(2) == "DECOY_DECOY_P1", "feature decoy membership matches PG");
    require(column<arrow::DoubleArray>(paired_pg, "global_qvalue")->IsNull(1) && column<arrow::DoubleArray>(paired_pg, "pg_qvalue")->IsNull(1),
            "unestimable q values are null, not NaN");

    // Actual source decoy accessions are not prefixed a second time.
    auto source_decoys = paired;
    source_decoys.protein_groups[1].proteins = {"DECOY_REAL"};
    writeQpxDataset((output / "source_decoys").string(), lib, {sample}, source_decoys, {}, {});
    auto source_pg = read(output / "source_decoys/opendia.pg.parquet");
    require(column<arrow::StringArray>(source_pg, "anchor_protein")->GetString(1) == "DECOY_REAL", "actual decoy accession preserved");

    // A positive-quantity, fully resolved target/decoy fixture for the unmodified Python conformance gate.
    auto conformant = paired;
    conformant.protein_groups.pop_back();
    for (auto& entity : conformant.protein_groups)
    {
      entity.global_q_value = 0.01;
      entity.runs[0].q_value = 0.01;
      entity.runs[0].area = 123456789.12345679;
      entity.runs[0].has_area = true;
    }
    writeQpxDataset((output / "conformance").string(), lib, {sample}, conformant, {}, {});

    // Zero is a measured area, not a missing value.
    quant.protein_groups[0].runs[0].has_area = true;
    writeQpxDataset((output / "zero").string(), lib, {sample}, quant, {}, {});
    auto zero_pg = read(output / "zero/opendia.pg.parquet");
    require(! column<arrow::FloatArray>(zero_pg, "intensity")->IsNull(0) && column<arrow::FloatArray>(zero_pg, "intensity")->Value(0) == 0,
            "zero PG area retained");

    RunResult empty;
    empty.run = "empty.mzML";
    writeCandidateEvidence((output / "empty").string(), lib, empty);
    writeQpxDataset((output / "empty").string(), lib, {empty}, {}, {}, {});
    require(read(output / "empty/opendia.feature.parquet")->num_rows() == 0, "empty canonical schema");
    require(read(output / "empty/opendia.pg.parquet")->num_rows() == 0, "empty PG schema");
    require(read(output / "empty/opendia/inference.parquet")->num_rows() == 0, "empty inference schema");
    require(read(output / "empty/opendia/empty.candidates.parquet")->num_rows() == 0, "empty scorer schema");

    writeQpxDataset((output / "no_runs").string(), lib, {}, {}, {}, {});
    require(read(output / "no_runs/opendia.feature.parquet")->num_rows() == 0, "no-run feature schema");
    require(read(output / "no_runs/opendia.run.parquet")->num_rows() == 0, "no-run metadata schema");

    // An unknown modification on one precursor does not abort the export. The other precursor keeps
    // its canonical fields. The unparsed one keeps source text, identity and scores, with null calculated_mz.
    auto unparsed_lib = library();
    unparsed_lib.precursors[1].sequence = "PEPM(NotARealModification)IDEK";
    writeQpxDataset((output / "unparsed").string(), unparsed_lib, {sample}, quant, {}, {});
    auto unparsed = read(output / "unparsed/opendia.feature.parquet");
    auto reference = read(output / "zero/opendia.feature.parquet");
    require(unparsed->num_rows() == 3, "unparsed sequence keeps all feature rows");
    auto unparsed_sequence = column<arrow::StringArray>(unparsed, "sequence");
    auto unparsed_mz = column<arrow::FloatArray>(unparsed, "calculated_mz");
    for (std::int64_t i = 0; i < unparsed->num_rows(); ++i)
    {
      require(column<arrow::Int64Array>(unparsed, "feature_id")->Value(i) == column<arrow::Int64Array>(reference, "feature_id")->Value(i),
              "unparsed sequence keeps feature identity");
      if (i == 2)
        require(unparsed_sequence->GetString(i) == "PEPM(NotARealModification)IDEK" && unparsed_mz->IsNull(i), "unparsed sequence keeps source text, null m/z");
      else
        require(unparsed_sequence->GetString(i) == "PEPMIDEK" && ! unparsed_mz->IsNull(i), "parsed sequence keeps canonical fields");
    }

    // A score excluded from competition cannot receive a canonical intensity.
    auto excluded = sample;
    for (auto& window : excluded.windows)
      window.score = CrossFitScorer::NOT_KEPT;
    writeCandidateEvidence((output / "excluded").string(), lib, excluded);
    writeQpxDataset((output / "excluded").string(), lib, {excluded}, quant, {}, {});
    auto excluded_features = read(output / "excluded/opendia.feature.parquet");
    require(excluded_features->num_rows() == 0, "unscored candidates are omitted from the canonical feature view");
    auto excluded_candidates = read(output / "excluded/opendia/acquisition.candidates.parquet");
    require(excluded_candidates->num_rows() == static_cast<std::int64_t>(excluded.windows.size()),
            "unscored candidates remain in the diagnostic view");

    // Cross the configured Parquet row-group boundary, not merely a conversion batch boundary.
    auto row_group_boundary = sample;
    row_group_boundary.windows.clear();
    row_group_boundary.features.clear();
    constexpr std::uint32_t row_group_rows = 256 * 4096 + 1;
    row_group_boundary.windows.reserve(row_group_rows);
    row_group_boundary.features.reserve(static_cast<std::size_t>(row_group_rows) * 2);
    for (std::uint32_t i = 0; i < row_group_rows; ++i)
    {
      auto w = sample.windows[0];
      w.candidate = i;
      row_group_boundary.windows.push_back(w);
      row_group_boundary.features.insert(row_group_boundary.features.end(), {0.25f, -0.5f});
    }
    writeCandidateEvidence((output / "row_group_boundary").string(), lib, row_group_boundary);
    {
      auto parquet_reader = parquet::ParquetFileReader::OpenFile(
        (output / "row_group_boundary/opendia/acquisition.candidates.parquet").string());
      require(parquet_reader->metadata()->num_rows() == row_group_rows && parquet_reader->metadata()->num_row_groups() == 2,
              "rows crossing row-group boundary retained");
      auto boundary_table = read(output / "row_group_boundary/opendia/acquisition.candidates.parquet");
      require(column<arrow::Int64Array>(boundary_table, "opendia_candidate_row")->Value(0) == 0
                && column<arrow::Int64Array>(boundary_table, "opendia_candidate_row")->Value(row_group_rows - 1) == row_group_rows - 1,
              "row-group boundary preserves first and last candidate identities");
    }

    // Batches continue one row group: batch boundaries must not change values or drop rows.
    // Kept and omitted rows interleaved across a chunk boundary retain their separate identities.
    auto mixed = sample;
    mixed.windows.clear();
    mixed.features.clear();
    constexpr std::uint32_t mixed_rows = 2 * 256 * 4096 + 3;
    for (std::uint32_t i = 0; i < mixed_rows; ++i)
    {
      auto w = sample.windows[0];
      w.candidate = i;
      w.score = (i % 3 == 1) ? CrossFitScorer::NOT_KEPT : 10.0f + static_cast<float>(i);
      mixed.windows.push_back(w);
      mixed.features.insert(mixed.features.end(), {0.25f, -0.5f});
    }
    writeCandidateEvidence((output / "mixed").string(), lib, mixed);
    writeQpxDataset((output / "mixed").string(), lib, {mixed}, {}, {}, {});
    auto mixed_candidates = read(output / "mixed/opendia/acquisition.candidates.parquet");
    auto mixed_features = read(output / "mixed/opendia.feature.parquet");
    const auto expected_kept = static_cast<std::int64_t>(mixed_rows - ((mixed_rows + 1) / 3));
    require(mixed_candidates->num_rows() == mixed_rows && mixed_features->num_rows() == expected_kept,
            "mixed omission preserves diagnostic rows and omits only unkept canonical rows");
    const auto mixed_candidate_ids = column<arrow::Int64Array>(mixed_candidates, "opendia_candidate_row");
    const auto mixed_feature_ids = column<arrow::Int64Array>(mixed_features, "feature_id");
    for (std::int64_t i = 0, kept = 0; i < mixed_rows; ++i)
    {
      require(mixed_candidate_ids->Value(i) == i, "diagnostic candidate IDs remain canonical");
      if (i % 3 != 1)
      {
        require(mixed_feature_ids->Value(kept) == outputFeatureId(mixed.run, "original_42", static_cast<std::uint32_t>(i)),
                "canonical IDs skip only omitted rows");
        ++kept;
      }
    }

    auto large = sample;
    large.windows.clear();
    large.features.clear();
    for (std::uint32_t i = 0; i < 8201; ++i)
    {
      auto w = sample.windows[0];
      w.candidate = i;
      large.windows.push_back(w);
      large.features.insert(large.features.end(), {0.25f, -0.5f});
    }
    writeCandidateEvidence((output / "large").string(), lib, large);
    {
      // Scoped: Windows cannot remove the workspace at the end while this reader holds the file open.
      auto parquet_reader = parquet::ParquetFileReader::OpenFile((output / "large/opendia/acquisition.candidates.parquet").string());
      require(parquet_reader->metadata()->num_rows() == 8201 && parquet_reader->metadata()->num_row_groups() == 1, "batches in one row group");
    }
#ifdef _OPENMP
    // The wave hand-off must preserve rows and row groups at every thread count.
    const int default_threads = omp_get_max_threads();
    std::shared_ptr<arrow::Table> wave_reference;
    for (const int thread_count : {default_threads, 1, 2})
    {
      omp_set_num_threads(thread_count);
      const auto directory = output / ("waves_" + std::to_string(thread_count));
      writeCandidateEvidence(directory.string(), lib, large);
      const auto path = directory / "opendia/acquisition.candidates.parquet";
      auto wave_reader = parquet::ParquetFileReader::OpenFile(path.string());
      require(wave_reader->metadata()->num_row_groups() == 1, "row groups independent of thread count");
      const auto table = read(path);
      if (! wave_reference) wave_reference = table;
      require(table->Equals(*wave_reference), "candidate rows independent of thread count");
    }

    // A conversion error in a later wave must not replace the previous complete dataset.
    omp_set_num_threads(1);
    auto overflow = large;
    overflow.windows[5000].peak.rt_apex = 1e300;
    const auto feature_before_overflow = bytes(output / "opendia.feature.parquet");
    bool overflow_rejected = false;
    try { writeQpxDataset(output.string(), lib, {overflow}, quant, {}, {}); }
    catch (const std::runtime_error&) { overflow_rejected = true; }
    omp_set_num_threads(default_threads);
    require(overflow_rejected && bytes(output / "opendia.feature.parquet") == feature_before_overflow,
            "later-wave error preserves previous complete view");
#endif
    const auto original_charge = lib.precursors[0].charge;
    const auto feature_before = bytes(output / "opendia.feature.parquet");
    const auto pg_before = bytes(output / "opendia.pg.parquet");
    for (const int unsupported_charge : {0, 32768})
    {
      lib.precursors[0].charge = unsupported_charge;
      bool charge_rejected = false;
      try { writeQpxDataset(output.string(), lib, {sample}, quant, {}, {}); }
      catch (const std::runtime_error&) { charge_rejected = true; }
      require(charge_rejected, "unsupported charge rejected before canonical int16 narrowing");
      require(bytes(output / "opendia.feature.parquet") == feature_before && bytes(output / "opendia.pg.parquet") == pg_before,
              "invalid charge preserves previous complete view");
    }
    lib.precursors[0].charge = original_charge;

    auto duplicate = sample;
    duplicate.windows[1].candidate = duplicate.windows[0].candidate;
    const auto duplicate_directory = output / "duplicate";
    writeCandidateEvidence(duplicate_directory.string(), lib, sample);
    const auto candidates_before = bytes(duplicate_directory / "opendia/acquisition.candidates.parquet");
    bool rejected = false;
    try
    {
      writeCandidateEvidence(duplicate_directory.string(), lib, duplicate);
    }
    catch (const std::runtime_error&)
    {
      rejected = true;
    }
    require(rejected, "duplicate identity rejected rather than dropping row");
    require(bytes(duplicate_directory / "opendia/acquisition.candidates.parquet") == candidates_before,
            "failed replacement preserves previous complete output");
    // A library id that is not valid UTF-8 cannot reach a string column: the export stops before it writes the table.
    AnalysisLibrary invalid_lib;
    invalid_lib.index.emplace("bad_\xE9", 0);
    invalid_lib.index.emplace("DECOY_bad", 1);
    for (const auto& id : {"bad_\xE9", "DECOY_bad"})
    {
      AnalysisLibrary::Precursor p = lib.precursors[invalid_lib.precursors.size()];
      p.id = invalid_lib.index.find(id)->first;
      invalid_lib.precursors.push_back(p);
    }
    const auto invalid_directory = output / "invalid_utf8";
    bool invalid_rejected = false;
    try
    {
      writeCandidateEvidence(invalid_directory.string(), invalid_lib, sample);
    }
    catch (const std::runtime_error&)
    {
      invalid_rejected = true;
    }
    require(invalid_rejected && ! fs::exists(invalid_directory / "opendia/acquisition.candidates.parquet"),
            "invalid UTF-8 id rejected before the candidate file is written");
    // The file is complete, but its rename fails (the destination is a directory): no partial file stays.
    const auto blocked_directory = output / "blocked";
    fs::create_directories(blocked_directory / "opendia/acquisition.candidates.parquet/blocker");
    bool rename_failed = false;
    try
    {
      writeCandidateEvidence(blocked_directory.string(), lib, sample);
    }
    catch (const fs::filesystem_error&)
    {
      rename_failed = true;
    }
    require(rename_failed, "candidates written onto a directory");
    for (const auto& file : fs::recursive_directory_iterator(output))
      require(file.path().filename().string().find(".partial.") == std::string::npos, "failed export leaves no partial file");
    fs::remove_all(output);
    return 0;
  }
  catch (const std::exception& error)
  {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
