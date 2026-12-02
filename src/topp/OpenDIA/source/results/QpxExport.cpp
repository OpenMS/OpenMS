// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/ProForma.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/CONCEPT/VersionInfo.h>
#include <OpenMS/FORMAT/ArrowIOHelpers.h>
#include <OpenMS/FORMAT/ArrowSchemaRegistry.h>
#include <OpenMS/FORMAT/QPXDatasetExport.h>
#include <OpenMS/FORMAT/QPXIdentity.h>
#include <algorithm>
#include <arrow/api.h>
#include <arrow/io/api.h>
#include <atomic>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <limits>
#include <optional>
#include <parquet/arrow/writer.h>
#include <results/QpxExport.h>
#include <set>
#include <stdexcept>
#include <type_traits>
#include <unordered_set>

namespace OpenMS::OpenDIA
{
namespace
{
  constexpr std::size_t BATCH_SIZE = 4096;
  constexpr const char* IDENTITY = "run_file_name,opendia_precursor_id,opendia_candidate_row";
  using Scalar = std::shared_ptr<arrow::Scalar>;
  using Row = std::map<std::string, Scalar>;

  void check(const arrow::Status& status)
  {
    if (! status.ok()) throw std::runtime_error("OpenDIA QPX: " + status.ToString());
  }
  template<typename T>
  T unwrap(arrow::Result<T> value)
  {
    if (! value.ok()) throw std::runtime_error("OpenDIA QPX: " + value.status().ToString());
    return std::move(value).ValueOrDie();
  }
  Scalar text(const std::string& value)
  { return std::make_shared<arrow::StringScalar>(value); }
  Scalar real(double value)
  { return std::isfinite(value) ? std::make_shared<arrow::DoubleScalar>(value) : arrow::MakeNullScalar(arrow::float64()); }
  Scalar single(double value)
  {
    const float narrowed = static_cast<float>(value);
    if (std::isfinite(value) && !std::isfinite(narrowed))
      throw std::runtime_error("OpenDIA QPX: finite numeric value exceeds the float32 range");
    return std::make_shared<arrow::FloatScalar>(narrowed);
  }
  Scalar boolean(bool value)
  { return std::make_shared<arrow::BooleanScalar>(value); }
  Scalar integer(std::int64_t value)
  { return std::make_shared<arrow::Int64Scalar>(value); }

  Scalar canonicalExtension(const Scalar& value)
  {
    if (! value->is_valid) return arrow::MakeNullScalar(arrow::utf8());
    if (value->type->id() == arrow::Type::DOUBLE) return text(QPXDatasetExport::formatNumber(static_cast<const arrow::DoubleScalar&>(*value).value));
    if (value->type->id() == arrow::Type::FLOAT) return text(QPXDatasetExport::formatNumber(static_cast<const arrow::FloatScalar&>(*value).value));
    return text(value->ToString());
  }
  Row canonicalRow(const Row& source)
  {
    Row row;
    for (const auto& [name, value] : source)
    {
      if (name.starts_with("opendia_")) row.emplace("x_" + name, canonicalExtension(value));
      else
        row.emplace(name, value);
    }
    return row;
  }
  std::shared_ptr<arrow::DataType> featureIntensitiesType()
  { return arrow::list(arrow::struct_({arrow::field("label", arrow::utf8(), false), arrow::field("intensity", arrow::float32(), true)})); }
  Scalar list(const std::shared_ptr<arrow::DataType>& type, const std::vector<Scalar>& values)
  {
    auto builder = unwrap(arrow::MakeBuilder(type->field(0)->type(), arrow::default_memory_pool()));
    for (const auto& value : values)
      check(builder->AppendScalar(*value));
    return std::make_shared<arrow::ListScalar>(unwrap(builder->Finish()), type);
  }
  Scalar strings(const std::vector<std::string>& values)
  {
    std::vector<Scalar> items;
    for (const auto& value : values)
      items.push_back(text(value));
    return list(arrow::list(arrow::utf8()), items);
  }
  std::string runName(const std::string& run)
  { return ArrowIOHelpers::qpxRunFileName(run); }
  std::vector<std::size_t> winners(const AnalysisLibrary& library, const RunResult& run)
  {
    std::vector<std::size_t> result(library.precursors.size(), std::numeric_limits<std::size_t>::max());
    for (std::size_t i = 0; i < run.windows.size(); ++i)
    {
      const auto& w = run.windows[i];
      if (w.precursor >= result.size()) throw std::runtime_error("OpenDIA QPX: precursor index out of range");
      if (! std::isfinite(w.score) || w.score <= CrossFitScorer::NOT_KEPT) continue;
      auto& best = result[w.precursor];
      if (best == std::numeric_limits<std::size_t>::max() || w.score > run.windows[best].score) best = i;
    }
    return result;
  }

  std::map<std::string, std::string> metadata(const ReportingOptions& options, const std::string& view)
  {
    return {
      {"qpx_view", view},
      {"opendia_schema_version", "1"},
      {"opendia_algorithm", "OpenDIA precursor scoring; pooled paired precursor competition; OpenDIA PyProphet-method level-context inference"},
      {"opendia_peakgroup_fdr", QPXDatasetExport::formatNumber(options.peakgroup_fdr)},
      {"opendia_peptide_fdr", QPXDatasetExport::formatNumber(options.peptide_fdr)},
      {"opendia_protein_fdr", QPXDatasetExport::formatNumber(options.protein_fdr)},
      {"opendia_rt_unit", "second"},
      {"opendia_library_rt_unit", "source_library_scale"},
      {"opendia_masked_score_sentinel", QPXDatasetExport::formatNumber(CrossFitScorer::NOT_KEPT)},
      {"opendia_openms_version", VersionInfo::getVersion()},
      {"opendia_openms_revision", VersionInfo::getRevision()},
      {"opendia_canonical_extension_encoding",
       "nullable x_opendia_* strings; shortest round-trip decimals preserve source binary64; typed candidate companion retains scorer binary32"},
      {"opendia_entity_estimator_status", "OpenDIA EntityInference (PyProphet method and defaults); empirical calibration remains dataset-dependent"},
      {"opendia_entity_inference_reference", "10.1038/nmeth.4398"},
      {"opendia_entity_inference_context", options.inference_context},
      {"opendia_entity_inference_contexts", "run-specific,experiment-wide,global"},
      {"opendia_peptide_identity", "canonical modified sequence and target/decoy class; charge collapsed"},
      {"opendia_protein_identity", "supplied accession and target/decoy class; only uniquely mapped modified peptides"},
      {"opendia_entity_error_model", "empirical p-values; bootstrap pi0; lambda=0.1,0.15,0.2,0.25,0.3,0.35,0.4,0.45; FDR; probit local FDR adj=1.5 eps=1e-8"},
      {"opendia_area_semantics", "raw MS2 precursor area; not LFQ"}};
  }

  /**
    Linked files published together. Each finished file waits as its temporary until commit(). commit()
    moves existing final files aside, renames all temporaries and, if any rename fails, restores the
    previous files. The switch is a sequence of renames: it is not atomic for concurrent readers.
  */
  class Generation
  {
  public:
    Generation() = default;
    Generation(const Generation&) = delete;
    Generation& operator=(const Generation&) = delete;
    ~Generation()
    {
      std::error_code error;
      for (const auto& [temporary, final_path] : staged_)
        std::filesystem::remove(temporary, error);
    }
    void stage(const std::filesystem::path& temporary, const std::filesystem::path& final_path)
    { staged_.emplace_back(temporary, final_path); }
    void commit()
    {
      std::vector<std::pair<std::filesystem::path, std::filesystem::path>> backups; // final, previous
      std::vector<std::filesystem::path> published;
      try
      {
        for (const auto& [temporary, final_path] : staged_)
        {
          if (std::filesystem::exists(final_path))
          {
            // Only an earlier dataset file is moved aside. Any other entry (for example a directory) is an error.
            if (!std::filesystem::is_regular_file(final_path))
              throw std::filesystem::filesystem_error("QPX destination is not a regular file", final_path,
                                                      std::make_error_code(std::errc::file_exists));
            auto previous = temporary;
            previous += ".previous";
            std::filesystem::rename(final_path, previous);
            backups.emplace_back(final_path, previous);
          }
          std::filesystem::rename(temporary, final_path);
          published.push_back(final_path);
        }
      }
      catch (...)
      {
        // Restore the previous linked dataset: drop new files, then move the old ones back.
        std::error_code error;
        for (const auto& final_path : published)
          std::filesystem::remove(final_path, error);
        for (auto it = backups.rbegin(); it != backups.rend(); ++it)
          std::filesystem::rename(it->second, it->first, error);
        throw;
      }
      staged_.clear();
      std::error_code error;
      for (const auto& backup : backups)
        std::filesystem::remove(backup.second, error);
    }

  private:
    std::vector<std::pair<std::filesystem::path, std::filesystem::path>> staged_;
  };

  // Only one row group is resident. We deliberately do not use the older native value validator:
  // current QPX permits null observed m/z and a producer-declared candidate identity composite.
  class Writer
  {
  public:
    Writer(const std::filesystem::path& path,
           std::shared_ptr<arrow::Schema> schema,
           const std::string& view,
           const std::map<std::string, std::string>& extra,
           Generation* generation = nullptr):
        path_(path),
        schema_(std::move(schema)),
        generation_(generation)
    {
      static std::atomic<std::uint64_t> serial {0};
      temporary_ = path_;
      temporary_
        += ".partial." + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + "." + std::to_string(serial.fetch_add(1));
      std::filesystem::create_directories(path.parent_path());
      auto footer = ArrowIOHelpers::qpxFileMetadata(view + "_file", {}, extra);
      if (! footer) throw std::runtime_error("OpenDIA QPX: cannot create metadata");
      auto mutable_footer = footer->Copy();
      if (view == "feature")
      {
        check(mutable_footer->Set("identity_source", "supplied"));
        check(mutable_footer->Set("identity_composite", "run_file_name,cv_params"));
        check(mutable_footer->Set("opendia_identity_composite", IDENTITY));
      }
      else if (view == "candidates")
      {
        check(mutable_footer->Set("identity_composite", IDENTITY));
        check(mutable_footer->Set("primary_key", "feature_id"));
      }
      else if (view == "pg")
        check(mutable_footer->Set("identity_composite", "pg_accessions,grouped_runs,label"));
      schema_ = schema_->WithMetadata(mutable_footer);
      try
      {
        output_ = unwrap(arrow::io::FileOutputStream::Open(temporary_.string()));
        parquet::WriterProperties::Builder properties;
        properties.compression(parquet::Compression::ZSTD);
        parquet::ArrowWriterProperties::Builder arrow_properties;
        arrow_properties.store_schema();
        writer_
          = unwrap(parquet::arrow::FileWriter::Open(*schema_, arrow::default_memory_pool(), output_, properties.build(), arrow_properties.build()));
        reset();
      }
      catch (...)
      {
        writer_.reset();
        if (output_) (void)output_->Close();
        std::error_code error;
        std::filesystem::remove(temporary_, error);
        throw;
      }
    }
    ~Writer()
    {
      if (! closed_)
      {
        writer_.reset();
        if (output_) (void)output_->Close();
        std::error_code error;
        std::filesystem::remove(temporary_, error);
      }
    }
    void append(const Row& row)
    {
      for (int i = 0; i < schema_->num_fields(); ++i)
      {
        const auto it = row.find(schema_->field(i)->name());
        if (it == row.end()) check(builders_[i]->AppendNull());
        else
          check(builders_[i]->AppendScalar(*it->second));
      }
      if (++rows_ == BATCH_SIZE) flush();
    }
    /// Filler of one column for rows [begin, end) of the current chunk.
    using Fill = std::function<void(arrow::ArrayBuilder&, std::size_t begin, std::size_t end)>;

    /**
      Append @p rows rows column by column: column i is filled by fills.at(name of field i), or null when it has no
      filler. Row groups have BATCH_SIZE rows as with append(). The columns of a row group are filled in parallel.
    */
    void appendColumns(std::size_t rows, const std::map<std::string, Fill>& fills)
    {
      std::vector<const Fill*> by_column(schema_->num_fields(), nullptr);
      std::size_t found = 0;
      for (int i = 0; i < schema_->num_fields(); ++i)
      {
        const auto it = fills.find(schema_->field(i)->name());
        if (it != fills.end()) by_column[i] = &it->second, ++found;
      }
      if (found != fills.size()) throw std::logic_error("OpenDIA QPX: a column filler names no schema field");
      const auto columns = static_cast<int>(by_column.size());
      for (std::size_t begin = 0; begin < rows;)
      {
        const std::size_t end = std::min(rows, begin + (BATCH_SIZE - rows_));
        std::exception_ptr error;
#pragma omp parallel for schedule(dynamic, 1)
        for (int i = 0; i < columns; ++i)
        {
          try
          {
            if (by_column[i]) (*by_column[i])(*builders_[i], begin, end);
            else
              check(builders_[i]->AppendNulls(static_cast<std::int64_t>(end - begin)));
            if (builders_[i]->length() != static_cast<std::int64_t>(rows_ + end - begin))
              throw std::logic_error("OpenDIA QPX: column filler appended a wrong number of values");
          }
          catch (...)
          {
#pragma omp critical(OpenDIA_QpxWriter_error)
            if (!error) error = std::current_exception();
          }
        }
        if (error) std::rethrow_exception(error);
        rows_ += end - begin;
        begin = end;
        if (rows_ == BATCH_SIZE) flush();
      }
    }
    void close()
    {
      // An empty dataset must still contain a typed, readable Parquet file.
      if (rows_ || ! written_) flush();
      check(writer_->Close());
      check(output_->Close());
      if (generation_) generation_->stage(temporary_, path_);
      else
        std::filesystem::rename(temporary_, path_);
      closed_ = true;
    }
    void appendTable(const std::shared_ptr<arrow::Table>& table)
    {
      if (! table) throw std::runtime_error("OpenDIA QPX: null native view");
      for (std::int64_t i = 0; i < table->num_rows(); ++i)
      {
        Row row;
        for (int j = 0; j < table->num_columns(); ++j)
          row.emplace(table->field(j)->name(), unwrap(table->column(j)->GetScalar(i)));
        append(row);
      }
    }

  private:
    void reset()
    {
      builders_.clear();
      for (const auto& field : schema_->fields())
        builders_.push_back(unwrap(arrow::MakeBuilder(field->type(), arrow::default_memory_pool())));
    }
    void flush()
    {
      std::vector<std::shared_ptr<arrow::Array>> arrays;
      for (auto& builder : builders_)
        arrays.push_back(unwrap(builder->Finish()));
      auto table = arrow::Table::Make(schema_, arrays, static_cast<std::int64_t>(rows_));
      check(table->ValidateFull());
      check(writer_->WriteTable(*table, BATCH_SIZE));
      written_ = true;
      rows_ = 0;
      reset();
    }
    std::filesystem::path path_;
    std::filesystem::path temporary_;
    std::shared_ptr<arrow::Schema> schema_;
    Generation* generation_ {nullptr};
    std::shared_ptr<arrow::io::FileOutputStream> output_;
    std::unique_ptr<parquet::arrow::FileWriter> writer_;
    std::vector<std::unique_ptr<arrow::ArrayBuilder>> builders_;
    std::size_t rows_ {};
    bool written_ {false};
    bool closed_ {false};
  };

  std::vector<std::shared_ptr<arrow::Field>> extensions()
  {
    return {arrow::field("opendia_precursor_id", arrow::utf8(), false),
            arrow::field("opendia_candidate_row", arrow::int64(), false),
            arrow::field("opendia_rt_apex", arrow::float64(), false),
            arrow::field("opendia_rt_start", arrow::float64(), false),
            arrow::field("opendia_rt_end", arrow::float64(), false),
            arrow::field("opendia_area", arrow::float64(), false),
            arrow::field("opendia_mz", arrow::float64(), false),
            arrow::field("opendia_library_rt", arrow::float64()),
            arrow::field("opendia_score_kept", arrow::boolean(), false),
            arrow::field("opendia_network_score_kept", arrow::boolean(), false),
            arrow::field("opendia_score", arrow::float32(), false),
            arrow::field("opendia_qvalue", arrow::float64(), false),
            arrow::field("opendia_network_score", arrow::float32(), false),
            arrow::field("opendia_network_qvalue", arrow::float64(), false),
            arrow::field("opendia_winner", arrow::boolean(), false)};
  }
  /// Windows are written in chunks of this many: feature IDs are derived in parallel per chunk.
  constexpr std::size_t CHUNK_SIZE = 8 * BATCH_SIZE;

  /// Feature IDs of windows [begin, end) of @p run (derived in parallel), each checked for uniqueness in window order.
  std::vector<std::int64_t> featureIds(const AnalysisLibrary& library, const RunResult& run, std::size_t begin, std::size_t end,
                                       std::unordered_set<std::int64_t>& ids)
  {
    std::vector<std::int64_t> out(end - begin);
    std::exception_ptr error;
#pragma omp parallel for schedule(static)
    for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(out.size()); ++i)
    {
      try
      {
        const auto& w = run.windows[begin + i];
        out[i] = outputFeatureId(run.run, std::string(library.precursors.at(w.precursor).id), w.candidate);
      }
      catch (...)
      {
#pragma omp critical(OpenDIA_QpxIds_error)
        if (!error) error = std::current_exception();
      }
    }
    if (error) std::rethrow_exception(error);
    for (const auto id : out)
      if (! ids.insert(id).second) throw std::runtime_error("OpenDIA QPX: duplicate/colliding candidate feature_id " + std::to_string(id));
    return out;
  }

  // Typed column fillers. Each gives the value of row k of the chunk and appends rows [begin, end) with the same
  // value and null semantics as the scalar helpers above (real: null unless finite; single: never null).
  // The builders come from the Arrow library. Check the Arrow type id, not the C++ type: on macOS a dynamic_cast to
  // an Arrow builder class fails across shared libraries. StringBuilder derives from BinaryBuilder, thus its
  // TypeClass is BinaryType and not the type of the builder.
  template<typename B> constexpr arrow::Type::type builderTypeId()
  {
    if constexpr (std::is_same_v<B, arrow::StringBuilder>) return arrow::Type::STRING;
    else if constexpr (std::is_same_v<B, arrow::StructBuilder>) return arrow::Type::STRUCT;
    else return B::TypeClass::type_id;
  }
  template<typename B> B& as(arrow::ArrayBuilder& builder)
  {
    if (builder.type()->id() != builderTypeId<B>()) throw std::logic_error("OpenDIA QPX: column builder type mismatch");
    return static_cast<B&>(builder);
  }
  float narrow(double value)
  {
    const float narrowed = static_cast<float>(value);
    if (std::isfinite(value) && !std::isfinite(narrowed))
      throw std::runtime_error("OpenDIA QPX: finite numeric value exceeds the float32 range");
    return narrowed;
  }
  /// Canonical x_opendia_* text of a number (null unless finite), as canonicalExtension() of real().
  std::optional<std::string> extensionReal(double value)
  {
    if (! std::isfinite(value)) return std::nullopt;
    return QPXDatasetExport::formatNumber(value);
  }
  using Fill = std::function<void(arrow::ArrayBuilder&, std::size_t, std::size_t)>;
  template<typename F> Fill realColumn(F value)
  {
    return [value](arrow::ArrayBuilder& builder, std::size_t begin, std::size_t end) {
      auto& b = as<arrow::DoubleBuilder>(builder);
      for (std::size_t k = begin; k < end; ++k)
      {
        const double v = value(k);
        check(std::isfinite(v) ? b.Append(v) : b.AppendNull());
      }
    };
  }
  /// value(k) is std::optional<double>: nullopt is null, a value is narrowed like single().
  template<typename F> Fill singleColumn(F value)
  {
    return [value](arrow::ArrayBuilder& builder, std::size_t begin, std::size_t end) {
      auto& b = as<arrow::FloatBuilder>(builder);
      for (std::size_t k = begin; k < end; ++k)
      {
        const std::optional<double> v = value(k);
        check(v ? b.Append(narrow(*v)) : b.AppendNull());
      }
    };
  }
  template<typename F> Fill boolColumn(F value)
  {
    return [value](arrow::ArrayBuilder& builder, std::size_t begin, std::size_t end) {
      auto& b = as<arrow::BooleanBuilder>(builder);
      for (std::size_t k = begin; k < end; ++k) check(b.Append(static_cast<bool>(value(k))));
    };
  }
  template<typename F> Fill int64Column(F value)
  {
    return [value](arrow::ArrayBuilder& builder, std::size_t begin, std::size_t end) {
      auto& b = as<arrow::Int64Builder>(builder);
      for (std::size_t k = begin; k < end; ++k) check(b.Append(static_cast<std::int64_t>(value(k))));
    };
  }
  /// value(k) is a pointer to the text or nullptr for null (std::string or std::optional<std::string> also work).
  template<typename F> Fill textColumn(F value)
  {
    return [value](arrow::ArrayBuilder& builder, std::size_t begin, std::size_t end) {
      auto& b = as<arrow::StringBuilder>(builder);
      for (std::size_t k = begin; k < end; ++k)
      {
        const auto v = value(k);
        if constexpr (std::is_pointer_v<decltype(v)>) check(v ? b.Append(*v) : b.AppendNull());
        else if constexpr (std::is_same_v<std::decay_t<decltype(v)>, std::optional<std::string>>) check(v ? b.Append(*v) : b.AppendNull());
        else
          check(b.Append(v));
      }
    };
  }
  std::string extensionBool(bool value) { return value ? "true" : "false"; }
  std::string extensionSingle(float value) { return QPXDatasetExport::formatNumber(static_cast<double>(value)); }

  /// The struct builder of a list<struct> builder.
  arrow::StructBuilder& structOf(arrow::ListBuilder& list)
  { return as<arrow::StructBuilder>(*list.value_builder()); }
  std::string decoyPrefix(const Quantification& quant)
  {
    std::set<std::string> targets, reserved;
    for (const auto& group : quant.protein_groups)
    {
      reserved.insert(group.proteins.begin(), group.proteins.end());
      if (! group.decoy) targets.insert(group.proteins.begin(), group.proteins.end());
    }
    std::string prefix = "DECOY_";
    for (;;)
    {
      bool collision = false;
      for (const auto& group : quant.protein_groups)
        if (group.decoy)
          for (const auto& protein : group.proteins)
            if (targets.contains(protein) && reserved.contains(prefix + protein)) collision = true;
      if (! collision) return prefix;
      prefix += "DECOY_";
    }
  }
  std::vector<std::string> groupAccessions(const QuantifiedEntity& group, const std::string& prefix,
                                         const std::set<std::string>& targets)
  {
    auto proteins = group.proteins;
    if (group.decoy)
      for (auto& protein : proteins)
        if (targets.contains(protein)) protein = prefix + protein;
    return proteins;
  }
  std::vector<std::string> geneNames(const std::string& raw)
  {
    std::vector<std::string> names;
    std::size_t begin = 0;
    while (begin <= raw.size())
    {
      const auto end = raw.find(';', begin);
      const auto token = raw.substr(begin, end == std::string::npos ? end : end - begin);
      const auto first = token.find_first_not_of(" \t\r\n");
      if (first != std::string::npos)
      {
        const auto name = token.substr(first, token.find_last_not_of(" \t\r\n") - first + 1);
        if (std::find(names.begin(), names.end(), name) == names.end()) names.push_back(name);
      }
      if (end == std::string::npos) break;
      begin = end + 1;
    }
    return names;
  }
  const EntityRun* entityRun(const QuantifiedEntity& entity, std::size_t run)
  {
    for (const auto& evidence : entity.runs)
      if (evidence.run == run) return &evidence;
    return nullptr;
  }
} // namespace

std::int64_t outputFeatureId(const std::string& run, const std::string& precursor, std::uint32_t candidate)
{
  return QPXIdentity::deriveId(
    {QPXIdentity::Value {runName(run)}, QPXIdentity::Value {precursor}, QPXIdentity::Value {static_cast<Int64>(candidate)}});
}

void writeCandidateEvidence(const std::string& directory, const AnalysisLibrary& library, const RunResult& run)
{
  if (run.features.size() != run.windows.size() * run.feature_names.size())
    throw std::runtime_error("OpenDIA QPX: scorer feature matrix shape mismatch");
  auto fields = extensions();
  fields.insert(fields.begin(), {arrow::field("feature_id", arrow::int64(), false), arrow::field("run_file_name", arrow::utf8(), false),
                                 arrow::field("is_decoy", arrow::boolean(), false)});
  std::set<std::string> names;
  for (const auto& field : fields)
    names.insert(field->name());
  for (const auto& name : run.feature_names)
  {
    if (! names.insert(name).second) throw std::runtime_error("OpenDIA QPX: duplicate/reserved scorer feature name " + name);
    fields.push_back(arrow::field(name, arrow::float32(), false));
  }
  auto meta = metadata({}, "opendia_candidates");
  // Per-run candidates are written before the reporting gates apply and are not filtered by them,
  // so do not record (default) reporting options here. The canonical dataset records the actual ones.
  for (const auto* key : {"opendia_peakgroup_fdr", "opendia_peptide_fdr", "opendia_protein_fdr", "opendia_entity_inference_context"})
    meta.erase(key);
  meta["opendia_calibration_json"] = run.calibration_json.empty() ? "null" : run.calibration_json;
  Writer writer(std::filesystem::path(directory) / "opendia" / (runName(run.run) + ".candidates.parquet"), arrow::schema(fields), "candidates", meta);
  const auto best = winners(library, run);
  const std::string run_file_name = runName(run.run);
  std::unordered_set<std::int64_t> ids;
  for (std::size_t chunk = 0; chunk < run.windows.size(); chunk += CHUNK_SIZE)
  {
    const std::size_t chunk_end = std::min(run.windows.size(), chunk + CHUNK_SIZE);
    const auto chunk_ids = featureIds(library, run, chunk, chunk_end, ids);
    const auto window = [&](std::size_t k) -> const RunWindow& { return run.windows[chunk + k]; };
    const auto precursor = [&](std::size_t k) -> const AnalysisLibrary::Precursor& { return library.precursors[window(k).precursor]; };
    std::map<std::string, Fill> fills{
      {"feature_id", int64Column([&](std::size_t k) { return chunk_ids[k]; })},
      {"run_file_name", textColumn([&](std::size_t) { return &run_file_name; })},
      {"is_decoy", boolColumn([&](std::size_t k) { return precursor(k).decoy; })},
      {"opendia_precursor_id", textColumn([&](std::size_t k) { return std::optional<std::string>(std::string(precursor(k).id)); })},
      {"opendia_candidate_row", int64Column([&](std::size_t k) { return window(k).candidate; })},
      {"opendia_rt_apex", realColumn([&](std::size_t k) { return window(k).peak.rt_apex; })},
      {"opendia_rt_start", realColumn([&](std::size_t k) { return window(k).peak.rt_start; })},
      {"opendia_rt_end", realColumn([&](std::size_t k) { return window(k).peak.rt_end; })},
      {"opendia_area", realColumn([&](std::size_t k) { return window(k).peak.area; })},
      {"opendia_mz", realColumn([&](std::size_t k) { return precursor(k).mz; })},
      {"opendia_library_rt", realColumn([&](std::size_t k) {
         return precursor(k).has_library_rt ? precursor(k).library_rt : std::numeric_limits<double>::quiet_NaN(); })},
      {"opendia_score_kept", boolColumn([&](std::size_t k) { return std::isfinite(window(k).score) && window(k).score > CrossFitScorer::NOT_KEPT; })},
      {"opendia_network_score_kept", boolColumn([&](std::size_t k) {
         return std::isfinite(window(k).network_score) && window(k).network_score > CrossFitScorer::NOT_KEPT; })},
      {"opendia_score", singleColumn([&](std::size_t k) { return std::optional<double>(window(k).score); })},
      {"opendia_qvalue", realColumn([&](std::size_t k) { return window(k).q_value; })},
      {"opendia_network_score", singleColumn([&](std::size_t k) { return std::optional<double>(window(k).network_score); })},
      {"opendia_network_qvalue", realColumn([&](std::size_t k) { return window(k).network_q_value; })},
      {"opendia_winner", boolColumn([&](std::size_t k) { return best[window(k).precursor] == chunk + k; })}};
    const std::size_t feature_count = run.feature_names.size();
    for (std::size_t j = 0; j < feature_count; ++j)
      fills.emplace(run.feature_names[j], singleColumn([&, j](std::size_t k) {
                      return std::optional<double>(run.features[(chunk + k) * feature_count + j]); }));
    writer.appendColumns(chunk_end - chunk, fills);
  }
  writer.close();
}

void writeQpxDataset(const std::string& directory,
                     const AnalysisLibrary& library,
                     const std::vector<RunResult>& runs,
                     const Quantification& quant,
                     const GeneAnnotations& genes,
                     const ReportingOptions& options)
{
  std::set<std::string> target_accessions;
  for (const auto& group : quant.protein_groups)
    if (!group.decoy) target_accessions.insert(group.proteins.begin(), group.proteins.end());
  const auto datasetMetadata = [&](const std::string& view) {
    auto result = metadata(options, view);
    std::string warnings;
    for (const auto& warning : quant.inference_warnings)
    {
      if (!warnings.empty()) warnings += "\n";
      warnings += warning;
    }
    result["opendia_entity_inference_warnings"] = warnings;
    result["opendia_decoy_accession_policy"] = "source accessions preserved; target/decoy collisions only are prefixed";
    return result;
  };
  auto fields = QPXFeatureSchema::schema()->fields();
  for (auto& field : fields)
  {
    if (field->name() == "observed_mz" || field->name() == "calculated_mz") field = field->WithNullable(true);
    else if (field->name() == "intensities")
      field = arrow::field("intensities", featureIntensitiesType());
  }
  for (const auto& field : extensions())
    fields.push_back(arrow::field("x_" + field->name(), arrow::utf8()));
  for (const auto& name : {"global_qvalue", "precursor_qvalue", "peptide_qvalue"})
    fields.push_back(arrow::field(name, arrow::float64()));
  fields.push_back(arrow::field("x_opendia_peptide_global_qvalue", arrow::utf8()));
  fields.push_back(arrow::field("x_opendia_pg_qvalue", arrow::utf8()));
  fields.push_back(arrow::field("x_opendia_peptide_experiment_qvalue", arrow::utf8()));
  fields.push_back(arrow::field("x_opendia_pg_experiment_qvalue", arrow::utf8()));
  fields.push_back(arrow::field("pg_ids", arrow::list(arrow::int64())));
  const auto decoy_prefix = decoyPrefix(quant);
  auto feature_metadata = datasetMetadata("feature");
  feature_metadata["opendia_decoy_accession_prefix"] = decoy_prefix;
  Generation generation;
  Writer feature(std::filesystem::path(directory) / "opendia.feature.parquet", arrow::schema(fields), "feature", feature_metadata, &generation);
  // Per precursor and per protein group values, derived once (in parallel) instead of once per window.
  struct PrecursorValues
  {
    std::string sequence, peptidoform;
    std::optional<double> calculated_mz;
    std::optional<std::vector<std::string>> gene_names;
    bool parsed = false;
  };
  // Parsed values only for precursors with a window: a compact slot per used precursor, not a record per library entry.
  constexpr std::uint32_t NO_SLOT = std::numeric_limits<std::uint32_t>::max();
  std::vector<std::uint32_t> slot(library.precursors.size(), NO_SLOT);
  std::vector<std::uint32_t> used_precursors;
  for (const auto& run : runs)
    for (const auto& w : run.windows)
    {
      if (w.precursor >= library.precursors.size()) throw std::out_of_range("OpenDIA QPX: precursor index out of range");
      if (slot[w.precursor] != NO_SLOT) continue;
      slot[w.precursor] = static_cast<std::uint32_t>(used_precursors.size());
      used_precursors.push_back(w.precursor);
    }
  std::vector<PrecursorValues> precursor_values(used_precursors.size());
  {
    std::exception_ptr error;
#pragma omp parallel for schedule(dynamic, 1024)
    for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(used_precursors.size()); ++i)
    {
      try
      {
        const auto& p = library.precursors[used_precursors[i]];
        auto& v = precursor_values[i];
        // A sequence with an unknown modification must not abort the export. QPX requires sequence and
        // peptidoform, so they keep the source text for such a precursor. calculated_mz is nullable here
        // and stays null because no mass can be derived. Identity, scores and coordinates are unchanged.
        std::optional<AASequence> sequence;
        try
        {
          sequence = AASequence::fromString(p.sequence);
          v.sequence = sequence->toUnmodifiedString();
          v.peptidoform = ProForma::toString(ProForma::fromAASequence(*sequence), ProForma::WriteMode::CANONICAL);
          v.parsed = true;
        }
        catch (const OpenMS::Exception::BaseException&)
        {
          sequence.reset();
          v.sequence = p.sequence;
          v.peptidoform = p.sequence;
        }
        if (p.charge <= 0 || p.charge > std::numeric_limits<std::int16_t>::max())
          throw std::runtime_error("OpenDIA QPX: precursor charge is outside the positive int16 range");
        if (sequence) v.calculated_mz = sequence->getMZ(p.charge);
        const auto gene = genes.find(std::string(p.id));
        if (gene != genes.end() && ! gene->second.empty()) v.gene_names = geneNames(gene->second);
      }
      catch (...)
      {
#pragma omp critical(OpenDIA_QpxPrecursor_error)
        if (! error) error = std::current_exception();
      }
    }
    if (error) std::rethrow_exception(error);
  }
  std::vector<std::vector<std::string>> group_accessions(quant.protein_groups.size());
#pragma omp parallel for schedule(dynamic, 256)
  for (std::ptrdiff_t g = 0; g < static_cast<std::ptrdiff_t>(quant.protein_groups.size()); ++g)
    group_accessions[g] = groupAccessions(quant.protein_groups[g], decoy_prefix, target_accessions);
  const auto kept = [](float score) { return std::isfinite(score) && score > CrossFitScorer::NOT_KEPT; };
  // Protein groups with evidence per run (sparse, from the groups' run evidence), so a run visits only its own groups.
  std::vector<std::vector<std::uint32_t>> run_groups(runs.size());
  for (std::size_t g = 0; g < quant.protein_groups.size(); ++g)
    for (const auto& evidence : quant.protein_groups[g].runs)
    {
      if (evidence.run >= runs.size()) throw std::out_of_range("OpenDIA QPX: protein group run index out of range");
      auto& groups = run_groups[evidence.run];
      if (groups.empty() || groups.back() != g) groups.push_back(static_cast<std::uint32_t>(g)); // once per group and run
    }
  // pg_id of a group in the current run; pg_id_run[g] names the run it was computed for (no evidence there otherwise).
  std::vector<std::int64_t> pg_ids(quant.protein_groups.size(), 0);
  std::vector<std::size_t> pg_id_run(quant.protein_groups.size(), std::numeric_limits<std::size_t>::max());
  std::unordered_set<std::int64_t> ids;
  std::set<std::string> run_names;
  for (std::size_t r = 0; r < runs.size(); ++r)
  {
    const auto& run = runs[r];
    if (! run_names.insert(runName(run.run)).second) throw std::runtime_error("OpenDIA QPX: duplicate run_file_name " + runName(run.run));
    const auto best = winners(library, run);
    const std::string run_file_name = runName(run.run);
    {
      const auto& groups = run_groups[r];
#pragma omp parallel for schedule(dynamic, 256)
      for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(groups.size()); ++i)
      {
        const std::uint32_t g = groups[i];
        pg_ids[g] = QPXIdentity::pgId(group_accessions[g], {run_file_name}, std::string("LFQ"));
        pg_id_run[g] = r;
      }
    }
    for (std::size_t chunk = 0; chunk < run.windows.size(); chunk += CHUNK_SIZE)
    {
      const std::size_t chunk_end = std::min(run.windows.size(), chunk + CHUNK_SIZE);
      const auto chunk_ids = featureIds(library, run, chunk, chunk_end, ids);
      const auto window = [&](std::size_t k) -> const RunWindow& { return run.windows[chunk + k]; };
      const auto precursor = [&](std::size_t k) -> const AnalysisLibrary::Precursor& { return library.precursors[window(k).precursor]; };
      const auto values = [&](std::size_t k) -> const PrecursorValues& { return precursor_values[slot[window(k).precursor]]; };
      const auto winner = [&](std::size_t k) { return best[window(k).precursor] == chunk + k; };
      const auto peptide = [&](std::size_t k) -> const QuantifiedEntity* {
        const auto p = window(k).precursor;
        return p < quant.precursor_peptide.size() && quant.precursor_peptide[p] < quant.peptides.size() ? &quant.peptides[quant.precursor_peptide[p]] : nullptr;
      };
      const auto group_index = [&](std::size_t k) -> std::size_t {
        const auto p = window(k).precursor;
        return p < quant.precursor_protein_group.size() && quant.precursor_protein_group[p] < quant.protein_groups.size()
                 ? quant.precursor_protein_group[p] : std::numeric_limits<std::size_t>::max();
      };
      const auto group = [&](std::size_t k) -> const QuantifiedEntity* {
        const auto g = group_index(k);
        return g == std::numeric_limits<std::size_t>::max() ? nullptr : &quant.protein_groups[g];
      };
      const auto nan = std::numeric_limits<double>::quiet_NaN();
      // x_opendia_* text of an extension value; real() values are null unless finite.
      const auto xreal = [&](auto value) { return textColumn([value](std::size_t k) { return extensionReal(value(k)); }); };
      std::map<std::string, Fill> fills{
        {"feature_id", int64Column([&](std::size_t k) { return chunk_ids[k]; })},
        {"sequence", textColumn([&](std::size_t k) { return &values(k).sequence; })},
        {"peptidoform", textColumn([&](std::size_t k) { return &values(k).peptidoform; })},
        {"charge", [&](arrow::ArrayBuilder& builder, std::size_t begin, std::size_t end) {
           auto& b = as<arrow::Int16Builder>(builder);
           for (std::size_t k = begin; k < end; ++k) check(b.Append(static_cast<std::int16_t>(precursor(k).charge)));
         }},
        {"is_decoy", boolColumn([&](std::size_t k) { return precursor(k).decoy; })},
        {"calculated_mz", singleColumn([&](std::size_t k) { return values(k).calculated_mz; })},
        {"additional_scores", [&](arrow::ArrayBuilder& builder, std::size_t begin, std::size_t end) {
           auto& list = as<arrow::ListBuilder>(builder);
           auto& item = structOf(list);
           auto& name = as<arrow::StringBuilder>(*item.field_builder(0));
           auto& value = as<arrow::DoubleBuilder>(*item.field_builder(1));
           auto& higher = as<arrow::BooleanBuilder>(*item.field_builder(2));
           const auto add = [&](const char* score, double v, bool higher_better) {
             if (! std::isfinite(v)) return;
             check(item.Append());
             check(name.Append(score));
             check(value.Append(v));
             check(higher.Append(higher_better));
           };
           for (std::size_t k = begin; k < end; ++k)
           {
             const auto& w = window(k);
             check(list.Append());
             if (w.score > CrossFitScorer::NOT_KEPT) add("opendia_score", w.score, true);
             if (w.score > CrossFitScorer::NOT_KEPT) add("opendia_qvalue", w.q_value, false);
             if (w.network_score > CrossFitScorer::NOT_KEPT) add("opendia_network_score", w.network_score, true);
             if (w.network_score > CrossFitScorer::NOT_KEPT) add("opendia_network_qvalue", w.network_q_value, false);
             add("opendia_winner", winner(k) ? 1.0 : 0.0, true);
             add("opendia_score_kept", kept(w.score) ? 1.0 : 0.0, true);
           }
         }},
        {"run_file_name", textColumn([&](std::size_t) { return &run_file_name; })},
        {"cv_params", [&](arrow::ArrayBuilder& builder, std::size_t begin, std::size_t end) {
           auto& list = as<arrow::ListBuilder>(builder);
           auto& item = structOf(list);
           auto& name = as<arrow::StringBuilder>(*item.field_builder(0));
           auto& value = as<arrow::StringBuilder>(*item.field_builder(1));
           for (std::size_t k = begin; k < end; ++k)
           {
             check(list.Append());
             check(item.Append());
             check(name.Append("opendia_precursor_id"));
             check(value.Append(precursor(k).id.data(), static_cast<std::int32_t>(precursor(k).id.size())));
             check(item.Append());
             check(name.Append("opendia_candidate_row"));
             check(value.Append(std::to_string(window(k).candidate)));
           }
         }},
        {"scan", [&](arrow::ArrayBuilder& builder, std::size_t begin, std::size_t end) {
           auto& list = as<arrow::ListBuilder>(builder);
           for (std::size_t k = begin; k < end; ++k) check(list.Append());
         }},
        {"rt", singleColumn([&](std::size_t k) { return std::optional<double>(window(k).peak.rt_apex); })},
        {"rt_start", singleColumn([&](std::size_t k) { return std::optional<double>(window(k).peak.rt_start); })},
        {"rt_stop", singleColumn([&](std::size_t k) { return std::optional<double>(window(k).peak.rt_end); })},
        // Keep the known LFQ channel even without a quantity. Current QPX permits null nested intensity.
        {"intensities", [&](arrow::ArrayBuilder& builder, std::size_t begin, std::size_t end) {
           auto& list = as<arrow::ListBuilder>(builder);
           auto& item = structOf(list);
           auto& label = as<arrow::StringBuilder>(*item.field_builder(0));
           auto& intensity = as<arrow::FloatBuilder>(*item.field_builder(1));
           for (std::size_t k = begin; k < end; ++k)
           {
             check(list.Append());
             check(item.Append());
             check(label.Append("LFQ"));
             check(winner(k) ? intensity.Append(narrow(window(k).peak.area)) : intensity.AppendNull());
           }
         }},
        {"pg_accessions", [&](arrow::ArrayBuilder& builder, std::size_t begin, std::size_t end) {
           auto& list = as<arrow::ListBuilder>(builder);
           auto& item = structOf(list);
           auto& accession = as<arrow::StringBuilder>(*item.field_builder(0));
           for (std::size_t k = begin; k < end; ++k)
           {
             const auto g = group_index(k);
             if (g == std::numeric_limits<std::size_t>::max())
             {
               check(list.AppendNull());
               continue;
             }
             check(list.Append());
             for (const auto& protein : group_accessions[g])
             {
               check(item.Append());
               check(accession.Append(protein));
               for (int f = 1; f < 5; ++f) check(item.field_builder(f)->AppendNull());
             }
           }
         }},
        {"anchor_protein", textColumn([&](std::size_t k) -> const std::string* {
           const auto g = group_index(k);
           return g == std::numeric_limits<std::size_t>::max() || group_accessions[g].empty() ? nullptr : &group_accessions[g].front();
         })},
        {"unique", [&](arrow::ArrayBuilder& builder, std::size_t begin, std::size_t end) {
           auto& b = as<arrow::BooleanBuilder>(builder);
           for (std::size_t k = begin; k < end; ++k)
           {
             const auto* g = group(k);
             check(g ? b.Append(g->proteins.size() == 1) : b.AppendNull());
           }
         }},
        {"pg_global_qvalue", realColumn([&](std::size_t k) { return group(k) ? group(k)->global_q_value : nan; })},
        {"gg_names", [&](arrow::ArrayBuilder& builder, std::size_t begin, std::size_t end) {
           auto& list = as<arrow::ListBuilder>(builder);
           auto& name = as<arrow::StringBuilder>(*list.value_builder());
           for (std::size_t k = begin; k < end; ++k)
           {
             const auto& names = values(k).gene_names;
             if (! names)
             {
               check(list.AppendNull());
               continue;
             }
             check(list.Append());
             for (const auto& n : *names) check(name.Append(n));
           }
         }},
        {"x_opendia_precursor_id", textColumn([&](std::size_t k) { return std::optional<std::string>(std::string(precursor(k).id)); })},
        {"x_opendia_candidate_row", textColumn([&](std::size_t k) { return std::optional<std::string>(std::to_string(window(k).candidate)); })},
        {"x_opendia_rt_apex", xreal([&](std::size_t k) { return window(k).peak.rt_apex; })},
        {"x_opendia_rt_start", xreal([&](std::size_t k) { return window(k).peak.rt_start; })},
        {"x_opendia_rt_end", xreal([&](std::size_t k) { return window(k).peak.rt_end; })},
        {"x_opendia_area", xreal([&](std::size_t k) { return window(k).peak.area; })},
        {"x_opendia_mz", xreal([&](std::size_t k) { return precursor(k).mz; })},
        {"x_opendia_library_rt", xreal([&](std::size_t k) { return precursor(k).has_library_rt ? precursor(k).library_rt : nan; })},
        {"x_opendia_score_kept", textColumn([&](std::size_t k) { return std::optional<std::string>(extensionBool(kept(window(k).score))); })},
        {"x_opendia_network_score_kept", textColumn([&](std::size_t k) {
           return std::optional<std::string>(extensionBool(kept(window(k).network_score))); })},
        {"x_opendia_score", textColumn([&](std::size_t k) { return std::optional<std::string>(extensionSingle(window(k).score)); })},
        {"x_opendia_qvalue", xreal([&](std::size_t k) { return window(k).q_value; })},
        {"x_opendia_network_score", textColumn([&](std::size_t k) { return std::optional<std::string>(extensionSingle(window(k).network_score)); })},
        {"x_opendia_network_qvalue", xreal([&](std::size_t k) { return window(k).network_q_value; })},
        {"x_opendia_winner", textColumn([&](std::size_t k) { return std::optional<std::string>(extensionBool(winner(k))); })},
        {"global_qvalue", realColumn([&](std::size_t k) {
           return window(k).precursor < quant.global_precursor_q.size() ? quant.global_precursor_q[window(k).precursor] : nan; })},
        {"precursor_qvalue", realColumn([&](std::size_t k) { return kept(window(k).score) ? window(k).q_value : nan; })},
        {"peptide_qvalue", realColumn([&](std::size_t k) {
           const auto* e = peptide(k) ? entityRun(*peptide(k), r) : nullptr;
           return e ? e->q_value : nan;
         })},
        {"x_opendia_peptide_global_qvalue", xreal([&](std::size_t k) { return peptide(k) ? peptide(k)->global_q_value : nan; })},
        {"x_opendia_pg_qvalue", xreal([&](std::size_t k) {
           const auto* e = group(k) ? entityRun(*group(k), r) : nullptr;
           return e ? e->q_value : nan;
         })},
        {"x_opendia_peptide_experiment_qvalue", xreal([&](std::size_t k) {
           const auto* e = peptide(k) ? entityRun(*peptide(k), r) : nullptr;
           return e ? e->experiment_q_value : nan;
         })},
        {"x_opendia_pg_experiment_qvalue", xreal([&](std::size_t k) {
           const auto* e = group(k) ? entityRun(*group(k), r) : nullptr;
           return e ? e->experiment_q_value : nan;
         })},
        {"pg_ids", [&](arrow::ArrayBuilder& builder, std::size_t begin, std::size_t end) {
           auto& list = as<arrow::ListBuilder>(builder);
           auto& id = as<arrow::Int64Builder>(*list.value_builder());
           for (std::size_t k = begin; k < end; ++k)
           {
             const auto g = group_index(k);
             if (g == std::numeric_limits<std::size_t>::max() || pg_id_run[g] != r)
             {
               check(list.AppendNull());
               continue;
             }
             check(list.Append());
             check(id.Append(pg_ids[g]));
           }
         }}};
      feature.appendColumns(chunk_end - chunk, fills);
    }
  }
  std::size_t unparsed_precursors = 0;
  for (const auto& v : precursor_values) unparsed_precursors += ! v.parsed;
  std::vector<PrecursorValues>().swap(precursor_values);
  feature.close();
  if (unparsed_precursors != 0)
    OPENMS_LOG_WARN << "OpenDIA QPX: " << unparsed_precursors
                    << " precursor sequence(s) could not be parsed. Their sequence and peptidoform keep the source text, and calculated_mz is null.\n";

  auto pg_fields = QPXPgSchema::schema()->fields();
  pg_fields.push_back(arrow::field("x_opendia_decoy_class", arrow::utf8()));
  pg_fields.push_back(arrow::field("x_opendia_area", arrow::utf8()));
  pg_fields.push_back(arrow::field("x_opendia_score", arrow::utf8()));
  pg_fields.push_back(arrow::field("x_opendia_experiment_qvalue", arrow::utf8()));
  auto pg_metadata = datasetMetadata("pg");
  pg_metadata["opendia_decoy_accession_prefix"] = decoy_prefix;
  Writer pg(std::filesystem::path(directory) / "opendia.pg.parquet", arrow::schema(pg_fields), "pg", pg_metadata, &generation);
  ids.clear();
  for (const auto& group : quant.protein_groups)
  {
    if (group.proteins.empty()) throw std::runtime_error("OpenDIA QPX: resolved protein group has no accession");
    for (const auto& evidence : group.runs)
    {
      if (evidence.run >= runs.size()) throw std::runtime_error("OpenDIA QPX: protein group run index out of range");
      const std::vector<std::string> grouped_runs {runName(runs[evidence.run].run)};
      const std::string decoy_class = group.decoy ? "decoy" : "target";
      const auto proteins = groupAccessions(group, decoy_prefix, target_accessions);
      const auto id = QPXIdentity::pgId(proteins, grouped_runs, std::string("LFQ"));
      if (! ids.insert(id).second) throw std::runtime_error("OpenDIA QPX: duplicate/colliding pg_id");
      Row row {{"pg_id", integer(id)},
               {"opendia_decoy_class", text(decoy_class)},
               {"pg_accessions", strings(proteins)},
               {"anchor_protein", text(proteins.front())},
               {"grouped_runs", strings(grouped_runs)},
               {"global_qvalue", real(group.global_q_value)},
               {"pg_qvalue", real(evidence.q_value)},
               {"label", text("LFQ")},
               {"is_decoy", boolean(group.decoy)},
               {"opendia_score", real(evidence.score)},
               {"opendia_experiment_qvalue", real(evidence.experiment_q_value)},
               {"peptides", list(QPXPgSchema::peptidesType(), {})}};
      if (evidence.has_area)
      {
        row["intensity"] = single(evidence.area);
        row["opendia_area"] = real(evidence.area);
      }
      pg.append(canonicalRow(row));
    }
  }
  pg.close();

  // Producer companion keeps every context's full-precision statistics without duplicating
  // them across millions of candidate features. A null run denotes the global context.
  Writer inference(std::filesystem::path(directory) / "opendia" / "inference.parquet",
                   arrow::schema({arrow::field("level", arrow::utf8(), false),
                                  arrow::field("entity_id", arrow::utf8(), false),
                                  arrow::field("is_decoy", arrow::boolean(), false),
                                  arrow::field("run_file_name", arrow::utf8()),
                                  arrow::field("context", arrow::utf8(), false),
                                  arrow::field("score", arrow::float64()),
                                  arrow::field("p_value", arrow::float64()),
                                  arrow::field("q_value", arrow::float64()),
                                  arrow::field("pep", arrow::float64())}),
                   "inference", datasetMetadata("opendia_inference"), &generation);
  const auto appendInference = [&](const std::vector<QuantifiedEntity>& entities, const std::string& level) {
    for (const auto& entity : entities)
    {
      double best = -std::numeric_limits<double>::infinity();
      for (const auto& evidence : entity.runs)
      {
        if (evidence.run >= runs.size()) throw std::runtime_error("OpenDIA QPX: entity run index out of range");
        best = std::max(best, evidence.score);
        const Row base{{"level", text(level)}, {"entity_id", text(entity.id)}, {"is_decoy", boolean(entity.decoy)},
                       {"run_file_name", text(runName(runs[evidence.run].run))}, {"score", real(evidence.score)}};
        auto row = base;
        row["context"] = text("run-specific");
        row["p_value"] = real(evidence.p_value);
        row["q_value"] = real(evidence.q_value);
        row["pep"] = real(evidence.pep);
        inference.append(row);
        row = base;
        row["context"] = text("experiment-wide");
        row["p_value"] = real(evidence.experiment_p_value);
        row["q_value"] = real(evidence.experiment_q_value);
        row["pep"] = real(evidence.experiment_pep);
        inference.append(row);
      }
      if (!entity.runs.empty())
        inference.append({{"level", text(level)}, {"entity_id", text(entity.id)}, {"is_decoy", boolean(entity.decoy)},
                          {"context", text("global")}, {"score", real(best)}, {"p_value", real(entity.global_p_value)},
                          {"q_value", real(entity.global_q_value)}, {"pep", real(entity.global_pep)}});
    }
  };
  appendInference(quant.peptides, "peptide");
  appendInference(quant.protein_groups, "protein");
  inference.close();

  std::vector<QPXDatasetExport::Run> run_rows;
  std::vector<QPXDatasetExport::Sample> sample_rows;
  std::vector<Scalar> calibration;
  for (const auto& run : runs)
  {
    QPXDatasetExport::Run row;
    row.accession = runName(run.run);
    row.run_file_name = runName(run.run);
    row.file_name = std::filesystem::path(run.run).filename().string();
    row.acquisition_method = "DIA";
    const std::string sample_accession = "opendia_run:" + runName(run.run);
    QPXDatasetExport::RunSample sample;
    sample.accession = sample_accession;
    sample.label = "LFQ";
    row.samples.push_back(std::move(sample));
    QPXDatasetExport::Sample technical_sample;
    technical_sample.accession = sample_accession;
    sample_rows.push_back(std::move(technical_sample));
    run_rows.push_back(std::move(row));
    calibration.push_back(run.calibration_json.empty() ? arrow::MakeNullScalar(arrow::utf8()) : text(run.calibration_json));
  }
  auto run_table = QPXDatasetExport::runView(run_rows);
  if (! run_table) throw std::runtime_error("OpenDIA QPX: cannot create run view");
  auto calibration_builder = unwrap(arrow::MakeBuilder(arrow::utf8(), arrow::default_memory_pool()));
  for (const auto& value : calibration)
    check(calibration_builder->AppendScalar(*value));
  run_table = unwrap(run_table->AddColumn(run_table->num_columns(), arrow::field("x_opendia_calibration_json", arrow::utf8()),
                                          std::make_shared<arrow::ChunkedArray>(unwrap(calibration_builder->Finish()))));
  QPXDatasetExport::ProvenanceStep step;
  step.category = "quantification";
  step.name = "opendia";
  step.tool = "OpenDIA";
  step.output_views = {"feature", "pg", "run", "sample"};
  for (const auto& [key, value] : datasetMetadata("provenance"))
    step.parameters.emplace_back(key, value);
  auto run_metadata = datasetMetadata("run");
  run_metadata["opendia_sample_accession_source"] = "producer-generated technical run identifier; biological sample unknown";
  Writer run_writer(std::filesystem::path(directory) / "opendia.run.parquet", run_table->schema(), "run", run_metadata, &generation);
  run_writer.appendTable(run_table);
  run_writer.close();
  auto sample_table = QPXDatasetExport::sampleView(sample_rows);
  if (! sample_table) throw std::runtime_error("OpenDIA QPX: cannot create sample view");
  auto sample_metadata = datasetMetadata("sample");
  sample_metadata["opendia_sample_accession_source"] = "producer-generated technical run identifier; biological sample unknown";
  Writer sample_writer(std::filesystem::path(directory) / "opendia.sample.parquet", sample_table->schema(), "sample", sample_metadata, &generation);
  sample_writer.appendTable(sample_table);
  sample_writer.close();
  auto provenance_table = QPXDatasetExport::provenanceView({step});
  if (! provenance_table) throw std::runtime_error("OpenDIA QPX: cannot create provenance view");
  Writer provenance_writer(std::filesystem::path(directory) / "opendia.provenance.parquet", provenance_table->schema(), "provenance",
                           datasetMetadata("provenance"), &generation);
  provenance_writer.appendTable(provenance_table);
  provenance_writer.close();
  // Publish the linked views only after every writer closed successfully.
  generation.commit();
}
} // namespace OpenMS::OpenDIA
