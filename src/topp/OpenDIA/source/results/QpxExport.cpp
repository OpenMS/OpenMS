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
#include <OpenMS/SYSTEM/PathUtils.h>
#include <OpenMS/SYSTEM/SysInfo.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <exception>
#include <filesystem>
#include <functional>
#include <limits>
#include <optional>
#include <results/QpxExport.h>
#include <set>
#include <stdexcept>
#include <thread>
#include <unordered_set>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace OpenMS::OpenDIA
{
namespace
{
  using ArrowIOHelpers::ParquetColumn;
  using Type = ParquetColumn::Type;

  /// Rows of a batch that one thread fills and converts (Writer::appendColumns()).
  constexpr std::size_t BATCH_SIZE = 4096;
  /// Rows of a row group of the QPX files (the default maximum of Parquet). The footer has about 10 kB per row group
  /// (74 feature columns with statistics), and Parquet cannot write a footer of 4 GiB or more: row groups of
  /// BATCH_SIZE rows reached it at about 1.8 billion windows (84 Orbitrap Astral runs).
  constexpr std::size_t ROW_GROUP_SIZE = 256 * BATCH_SIZE;
  constexpr const char* IDENTITY = "run_file_name,opendia_precursor_id,opendia_candidate_row";

  /// The thread share of this run (RunPool sets it per worker; without a share: the OpenMP maximum).
  int threads()
  {
    return SysInfo::ompThreadsOfThisThread();
  }

  /// A column of @p name without values.
  ParquetColumn column(const std::string& name, Type type, bool nullable = true, std::vector<ParquetColumn::StructField> fields = {})
  {
    ParquetColumn c;
    c.name = name;
    c.type = type;
    c.nullable = nullable;
    c.struct_fields = std::move(fields);
    return c;
  }

  /// The column @p c with @p rows null rows.
  void nullRows(ParquetColumn& c, std::size_t rows)
  {
    switch (c.type)
    {
      case Type::DOUBLE:
      case Type::FLOAT:       c.double_values.assign(rows, 0.0); break;
      case Type::UTF8:
      case Type::BINARY:      c.utf8_values.assign(rows, {}); break;
      case Type::FLOAT_LIST:  c.float_lists.assign(rows, {}); break;
      case Type::INT32_LIST:  c.int32_lists.assign(rows, {}); break;
      case Type::INT64_LIST:  c.int64_lists.assign(rows, {}); break;
      case Type::UTF8_LIST:   c.utf8_lists.assign(rows, {}); break;
      case Type::SCORE_LIST:  c.score_lists.assign(rows, {}); break;
      case Type::STRUCT_LIST: c.struct_lists.assign(rows, {}); break;
      default:                c.int64_values.assign(rows, 0); break;
    }
    c.null_rows.assign(rows, true);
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
      {"opendia_protein_identity", "inferred protein group and target/decoy class; shared modified peptides use razor assignment"},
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

  /**
    A Parquet file of a view, written through libOpenMS (ArrowIOHelpers::ParquetTableStream) to its temporary until
    close(). The columns are those given to the constructor (OpenDIA's own), after the fields of @p base, if any (a
    registry view whose other fields are null). We deliberately do not use the native QPX value validation: current
    QPX permits null observed m/z and a producer-declared candidate identity composite, which it does not know.
  */
  class Writer
  {
  public:
    /// Values of rows [begin, end) of an appendColumns() call: value k goes to entry k - begin of the column (the column
    /// has its name and type and no values).
    using Fill = std::function<void(ParquetColumn&, std::size_t begin, std::size_t end)>;

    Writer(const std::filesystem::path& path,
           std::vector<ParquetColumn> columns,
           const std::string& view,
           std::map<std::string, std::string> extra,
           Generation* generation = nullptr,
           std::shared_ptr<arrow::Schema> base = nullptr):
        path_(path),
        columns_(std::move(columns)),
        base_(std::move(base)),
        generation_(generation)
    {
      static std::atomic<std::uint64_t> serial {0};
      temporary_ = path_;
      temporary_
        += ".partial." + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + "." + std::to_string(serial.fetch_add(1));
      std::filesystem::create_directories(path.parent_path());
      if (view == "feature")
      {
        extra["identity_source"] = "supplied";
        extra["identity_composite"] = "run_file_name,cv_params";
        extra["opendia_identity_composite"] = IDENTITY;
      }
      else if (view == "candidates")
      {
        extra["identity_composite"] = IDENTITY;
        extra["primary_key"] = "feature_id";
      }
      else if (view == "pg")
        extra["identity_composite"] = "pg_accessions,grouped_runs,label";
      const auto footer = ArrowIOHelpers::qpxFileMetadata(view + "_file", {}, extra);
      if (! footer) throw std::runtime_error("OpenDIA QPX: cannot create metadata");
      ParquetWriteConfig config;
      config.compression = ParquetWriteConfig::Compression::ZSTD;
      config.row_group_size = static_cast<int64_t>(ROW_GROUP_SIZE);
      config.threads = threads();
      config.validated = true; // (see the class documentation)
      stream_.emplace(from_path(temporary_), config, footer);
    }
    ~Writer()
    {
      // Until the temporary is renamed or staged, this writer owns it: also a complete file whose rename or staging failed.
      if (closed_) return;
      stream_->abandon();
      std::error_code ignored;
      std::filesystem::remove(temporary_, ignored);
    }
    Writer(const Writer&) = delete;
    Writer& operator=(const Writer&) = delete;

    /**
      Append @p rows rows column by column: a column is filled by fills.at(its name), or null when it has no
      filler. The rows are filled and written in batches of at most BATCH_SIZE rows (the memory of one batch).

      One thread fills and converts a whole batch (all its columns): one column of one batch is too little work for
      a thread, so the threads would mostly wait. Up to threads() batches (a wave) are made at the same time. Writing
      a batch (Parquet encoding and compression, mostly on one thread) is the slow part, so one wave is written on a
      second thread while the next wave is made. The batches are written in their order, so the file does not depend
      on the number of threads. The first failing batch (in row order) throws, after the batches before it are
      written.
    */
    void appendColumns(std::size_t rows, const std::map<std::string, Fill>& fills)
    {
      std::vector<const Fill*> by_column;
      std::size_t found = 0;
      for (const auto& skeleton : columns_)
      {
        const auto it = fills.find(skeleton.name);
        by_column.push_back(it == fills.end() ? nullptr : &it->second);
        found += it != fills.end();
      }
      if (found != fills.size()) throw std::logic_error("OpenDIA QPX: a column filler names no column");
      // The threads of the calling thread: the writing thread has OpenMP's default number, not the caller's.
      const int thread_count = threads();
      // At least one batch: an empty call writes a typed empty table (see close()).
      const std::size_t batches = std::max<std::size_t>(1, (rows + BATCH_SIZE - 1) / BATCH_SIZE);
      const std::size_t wave = std::min<std::size_t>(batches, static_cast<std::size_t>(thread_count));
      std::vector<std::shared_ptr<arrow::Table>> made(wave), writing(wave);
      std::vector<std::exception_ptr> errors(wave);
      std::exception_ptr write_error;
      struct Joined // the writing thread ends before this call returns or throws
      {
        std::thread thread;
        ~Joined() { if (thread.joinable()) thread.join(); }
      } writer;
      const auto waitForWriter = [&] {
        if (writer.thread.joinable()) writer.thread.join();
        if (write_error) std::rethrow_exception(write_error);
      };
      for (std::size_t first = 0; first < batches; first += wave)
      {
        const std::size_t count = std::min(wave, batches - first);
        std::fill(errors.begin(), errors.end(), nullptr);
#pragma omp parallel for schedule(dynamic, 1) num_threads(thread_count)
        for (std::ptrdiff_t b = 0; b < static_cast<std::ptrdiff_t>(count); ++b)
        {
          const std::size_t begin = (first + b) * BATCH_SIZE;
          try
          {
            made[b] = batch(by_column, begin, std::min(rows, begin + BATCH_SIZE));
          }
          catch (...)
          {
            errors[b] = std::current_exception();
          }
        }
        waitForWriter(); // the previous wave is written
        const std::size_t good = static_cast<std::size_t>(std::find_if(errors.begin(), errors.begin() + count,
                                                                       [](const auto& e) { return e != nullptr; }) - errors.begin());
        made.swap(writing);
        const auto write = [&, good] {
          try
          {
            for (std::size_t b = 0; b < good; ++b)
            {
              append(writing[b], thread_count);
              writing[b].reset();
            }
          }
          catch (...)
          {
            write_error = std::current_exception();
          }
        };
        if (thread_count == 1) write();
        else writer.thread = std::thread(write);
        if (good < count)
        {
          waitForWriter();
          std::rethrow_exception(errors[good]);
        }
      }
      waitForWriter();
    }
    /// Append the rows of @p table (a view built by libOpenMS).
    void appendTable(const std::shared_ptr<arrow::Table>& table)
    {
      if (! table) throw std::runtime_error("OpenDIA QPX: null native view");
      append(table);
    }
    void close()
    {
      // An empty dataset must still contain a typed, readable Parquet file.
      if (! appended_) appendColumns(0, {});
      if (! stream_->close()) throw std::runtime_error("OpenDIA QPX: cannot write " + from_path(path_));
      if (generation_) generation_->stage(temporary_, path_);
      else
        std::filesystem::rename(temporary_, path_);
      closed_ = true;
    }

  private:
    /// The Arrow table of rows [begin, end) of an appendColumns() call, made on the calling thread.
    std::shared_ptr<arrow::Table> batch(const std::vector<const Fill*>& by_column, std::size_t begin, std::size_t end) const
    {
      std::vector<ParquetColumn> columns;
      columns.reserve(columns_.size());
      for (std::size_t i = 0; i < columns_.size(); ++i)
      {
        const auto& skeleton = columns_[i];
        columns.push_back(column(skeleton.name, skeleton.type, skeleton.nullable, skeleton.struct_fields));
        if (by_column[i]) (*by_column[i])(columns.back(), begin, end);
        else
          nullRows(columns.back(), end - begin);
      }
      auto table = base_ ? ArrowIOHelpers::tableOfColumns(base_, columns, end - begin, 1)
                         : ArrowIOHelpers::tableOfColumns(columns, end - begin, 1);
      if (! table) throw std::runtime_error("OpenDIA QPX: cannot write " + from_path(path_));
      return table;
    }
    void append(const std::shared_ptr<arrow::Table>& table, int thread_count = threads())
    {
      if (! table || ! stream_->append(table, thread_count)) throw std::runtime_error("OpenDIA QPX: cannot write " + from_path(path_));
      appended_ = true;
    }
    std::filesystem::path path_;
    std::filesystem::path temporary_;
    std::vector<ParquetColumn> columns_;
    std::shared_ptr<arrow::Schema> base_;
    Generation* generation_ {nullptr};
    std::optional<ArrowIOHelpers::ParquetTableStream> stream_;
    bool appended_ {false};
    bool closed_ {false};
  };

  std::vector<ParquetColumn> extensions()
  {
    return {column("opendia_precursor_id", Type::UTF8, false),
            column("opendia_candidate_row", Type::INT64, false),
            column("opendia_rt_apex", Type::DOUBLE, false),
            column("opendia_rt_start", Type::DOUBLE, false),
            column("opendia_rt_end", Type::DOUBLE, false),
            column("opendia_area", Type::DOUBLE, false),
            column("opendia_mz", Type::DOUBLE, false),
            column("opendia_library_rt", Type::DOUBLE),
            column("opendia_score_kept", Type::BOOL, false),
            column("opendia_network_score_kept", Type::BOOL, false),
            column("opendia_score", Type::FLOAT, false),
            column("opendia_qvalue", Type::DOUBLE, false),
            column("opendia_network_score", Type::FLOAT, false),
            column("opendia_network_qvalue", Type::DOUBLE, false),
            column("opendia_winner", Type::BOOL, false)};
  }

  /// Windows are written in chunks of this many: feature IDs are derived in parallel per chunk, and a chunk has enough
  /// batches for every thread (Writer::appendColumns()).
  constexpr std::size_t CHUNK_SIZE = 256 * BATCH_SIZE;

  /// Feature IDs of windows [begin, end) of @p run (derived in parallel), each checked for uniqueness in window order.
  std::vector<std::int64_t> featureIds(const AnalysisLibrary& library, const RunResult& run, std::size_t begin, std::size_t end,
                                       std::unordered_set<std::int64_t>& ids)
  {
    std::vector<std::int64_t> out(end - begin);
    std::exception_ptr error;
#pragma omp parallel for schedule(static) num_threads(SysInfo::ompThreadsOfThisThread())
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

  /// Feature IDs of selected windows [begin, end) in the order they will be written.
  std::vector<std::int64_t> featureIds(const AnalysisLibrary& library, const RunResult& run,
                                       const std::vector<std::size_t>& selected, std::size_t begin, std::size_t end,
                                       std::unordered_set<std::int64_t>& ids)
  {
    std::vector<std::int64_t> out(end - begin);
    std::exception_ptr error;
#pragma omp parallel for schedule(static) num_threads(SysInfo::ompThreadsOfThisThread())
    for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(out.size()); ++i)
    {
      try
      {
        const auto& w = run.windows[selected[begin + static_cast<std::size_t>(i)]];
        out[static_cast<std::size_t>(i)] = outputFeatureId(run.run, std::string(library.precursors.at(w.precursor).id), w.candidate);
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

  // Typed column fillers. Each gives the value of row k of the appendColumns() call and fills rows [begin, end)
  // (real: null unless finite; single: a value is narrowed to float32, never silently out of range).
  using Fill = Writer::Fill;
  float narrow(double value)
  {
    const float narrowed = static_cast<float>(value);
    if (std::isfinite(value) && !std::isfinite(narrowed))
      throw std::runtime_error("OpenDIA QPX: finite numeric value exceeds the float32 range");
    return narrowed;
  }
  /// Canonical x_opendia_* text of a number (null unless finite).
  std::optional<std::string> extensionReal(double value)
  {
    if (! std::isfinite(value)) return std::nullopt;
    return QPXDatasetExport::formatNumber(value);
  }
  /// Marks entry @p i of the @p rows entries of @p c null (the null flags are created at the first null row).
  void setNull(ParquetColumn& c, std::size_t i, std::size_t rows)
  {
    if (c.null_rows.empty()) c.null_rows.assign(rows, false);
    c.null_rows[i] = true;
  }
  /// A filler of the entries of @p values (a member of ParquetColumn): set(c, entry, k) fills the entry of row k.
  template<typename Values, typename Set> Fill rowsColumn(Values values, Set set)
  {
    return [values, set](ParquetColumn& c, std::size_t begin, std::size_t end) {
      (c.*values).resize(end - begin);
      for (std::size_t k = begin; k < end; ++k) set(c, k - begin, k);
    };
  }
  template<typename F> Fill realColumn(F value)
  {
    return [value](ParquetColumn& c, std::size_t begin, std::size_t end) {
      c.double_values.resize(end - begin);
      for (std::size_t k = begin; k < end; ++k)
      {
        const double v = value(k);
        if (std::isfinite(v)) c.double_values[k - begin] = v;
        else
          setNull(c, k - begin, end - begin);
      }
    };
  }
  /// value(k) is std::optional<double>: nullopt is null, a value is narrowed.
  template<typename F> Fill singleColumn(F value)
  {
    return [value](ParquetColumn& c, std::size_t begin, std::size_t end) {
      c.double_values.resize(end - begin);
      for (std::size_t k = begin; k < end; ++k)
      {
        const std::optional<double> v = value(k);
        if (v) c.double_values[k - begin] = narrow(*v);
        else
          setNull(c, k - begin, end - begin);
      }
    };
  }
  template<typename F> Fill boolColumn(F value)
  {
    return [value](ParquetColumn& c, std::size_t begin, std::size_t end) {
      c.int64_values.resize(end - begin);
      for (std::size_t k = begin; k < end; ++k) c.int64_values[k - begin] = static_cast<bool>(value(k));
    };
  }
  template<typename F> Fill int64Column(F value)
  {
    return [value](ParquetColumn& c, std::size_t begin, std::size_t end) {
      c.int64_values.resize(end - begin);
      for (std::size_t k = begin; k < end; ++k) c.int64_values[k - begin] = static_cast<std::int64_t>(value(k));
    };
  }
  /// value(k) is a pointer to the text or nullptr for null (std::string or std::optional<std::string> also work).
  template<typename F> Fill textColumn(F value)
  {
    return [value](ParquetColumn& c, std::size_t begin, std::size_t end) {
      c.utf8_values.resize(end - begin);
      for (std::size_t k = begin; k < end; ++k)
      {
        auto v = value(k);
        if constexpr (std::is_pointer_v<decltype(v)>)
        {
          if (v) c.utf8_values[k - begin] = *v;
          else
            setNull(c, k - begin, end - begin);
        }
        else if constexpr (std::is_same_v<std::decay_t<decltype(v)>, std::optional<std::string>>)
        {
          if (v) c.utf8_values[k - begin] = std::move(*v);
          else
            setNull(c, k - begin, end - begin);
        }
        else
          c.utf8_values[k - begin] = std::move(v);
      }
    };
  }
  std::string extensionBool(bool value) { return value ? "true" : "false"; }
  std::string extensionSingle(float value) { return QPXDatasetExport::formatNumber(static_cast<double>(value)); }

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
  fields.insert(fields.begin(), {column("feature_id", Type::INT64, false), column("run_file_name", Type::UTF8, false),
                                 column("is_decoy", Type::BOOL, false)});
  std::set<std::string> names;
  for (const auto& field : fields)
    names.insert(field.name);
  for (const auto& name : run.feature_names)
  {
    if (! names.insert(name).second) throw std::runtime_error("OpenDIA QPX: duplicate/reserved scorer feature name " + name);
    fields.push_back(column(name, Type::FLOAT, false));
  }
  auto meta = metadata({}, "opendia_candidates");
  // Per-run candidates are written before the reporting gates apply and are not filtered by them,
  // so do not record (default) reporting options here. The canonical dataset records the actual ones.
  for (const auto* key : {"opendia_peakgroup_fdr", "opendia_peptide_fdr", "opendia_protein_fdr", "opendia_entity_inference_context"})
    meta.erase(key);
  meta["opendia_calibration_json"] = run.calibration_json.empty() ? "null" : run.calibration_json;
  Writer writer(to_path(directory) / "opendia" / to_path(runName(run.run) + ".candidates.parquet"), std::move(fields), "candidates", meta);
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
    result["opendia_decoy_accession_policy"] = "decoy groups are DECOY_ plus the target-space group name; matched decoys take their candidate groups from the target precursor; peptide mappings keep the source decoy accessions";
    return result;
  };
  // OpenDIA's columns of the feature view: those it has of QPXFeatureSchema (the other fields are null), then its own.
  // calculated_mz and observed_mz are nullable (current QPX), and the intensity of the LFQ channel can be null.
  std::vector<ParquetColumn> fields{
    column("feature_id", Type::INT64, false),
    column("sequence", Type::UTF8, false),
    column("peptidoform", Type::UTF8, false),
    column("charge", Type::INT16, false),
    column("is_decoy", Type::BOOL, false),
    column("calculated_mz", Type::FLOAT),
    column("observed_mz", Type::FLOAT),
    column("additional_scores", Type::SCORE_LIST),
    column("run_file_name", Type::UTF8, false),
    column("cv_params", Type::STRUCT_LIST, true, {{"cv_name", Type::UTF8, false}, {"cv_value", Type::UTF8, false}}),
    column("scan", Type::INT32_LIST, false),
    column("rt", Type::FLOAT),
    column("intensities", Type::STRUCT_LIST, true, {{"label", Type::UTF8, false}, {"intensity", Type::FLOAT, true}}),
    column("pg_accessions", Type::STRUCT_LIST, true,
           {{"accession", Type::UTF8, false}, {"start", Type::INT32}, {"end", Type::INT32}, {"pre", Type::UTF8}, {"post", Type::UTF8}}),
    column("anchor_protein", Type::UTF8),
    column("unique", Type::BOOL),
    column("pg_global_qvalue", Type::DOUBLE),
    column("gg_names", Type::UTF8_LIST),
    column("rt_start", Type::FLOAT),
    column("rt_stop", Type::FLOAT)};
  for (const auto& field : extensions())
    fields.push_back(column("x_" + field.name, Type::UTF8));
  for (const auto& name : {"global_qvalue", "precursor_qvalue", "peptide_qvalue"})
    fields.push_back(column(name, Type::DOUBLE));
  for (const auto& name : {"x_opendia_peptide_global_qvalue", "x_opendia_pg_qvalue", "x_opendia_peptide_experiment_qvalue", "x_opendia_pg_experiment_qvalue"})
    fields.push_back(column(name, Type::UTF8));
  fields.push_back(column("pg_ids", Type::INT64_LIST));
  const auto decoy_prefix = decoyPrefix(quant);
  auto feature_metadata = datasetMetadata("feature");
  feature_metadata["opendia_decoy_accession_prefix"] = decoy_prefix;
  feature_metadata["opendia_unscored_windows_omitted"] = "true";
  Generation generation;
  Writer feature(to_path(directory) / "opendia.feature.parquet", std::move(fields), "feature", feature_metadata, &generation,
                 QPXFeatureSchema::schema());
  // Per precursor and per protein group values, derived once (in parallel) instead of once per window.
  struct PrecursorValues
  {
    std::string sequence, peptidoform;
    std::optional<double> calculated_mz;
    std::optional<std::vector<std::string>> gene_names;
    bool parsed = false;
  };
  const auto kept = [](float score) { return std::isfinite(score) && score > CrossFitScorer::NOT_KEPT; };
  // The canonical feature view contains only windows with a final scorer score. The diagnostic candidates view above
  // retains every candidate, including windows with NOT_KEPT, so no scorer evidence is lost.
  for (const auto& run : runs)
  {
    for (const auto& w : run.windows)
      if (w.precursor >= library.precursors.size()) throw std::out_of_range("OpenDIA QPX: precursor index out of range");
  }

  // Parsed values only for precursors with a canonical feature row: a compact slot per used precursor, not a record per library entry.
  constexpr std::uint32_t NO_SLOT = std::numeric_limits<std::uint32_t>::max();
  std::vector<std::uint32_t> slot(library.precursors.size(), NO_SLOT);
  std::vector<std::uint32_t> used_precursors;
  for (const auto& run : runs)
    for (const auto& w : run.windows)
    {
      if (!kept(w.score)) continue;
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
  {
    std::exception_ptr error;
#pragma omp parallel for schedule(dynamic, 256)
    for (std::ptrdiff_t g = 0; g < static_cast<std::ptrdiff_t>(quant.protein_groups.size()); ++g)
    {
      try
      {
        group_accessions[g] = groupAccessions(quant.protein_groups[g], decoy_prefix, target_accessions);
      }
      catch (...)
      {
#pragma omp critical(OpenDIA_QpxGroup_error)
        if (! error) error = std::current_exception();
      }
    }
    if (error) std::rethrow_exception(error);
  }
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
      std::exception_ptr error;
#pragma omp parallel for schedule(dynamic, 256)
      for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(groups.size()); ++i)
      {
        try
        {
          const std::uint32_t g = groups[i];
          pg_ids[g] = QPXIdentity::pgId(group_accessions[g], {run_file_name}, std::string("LFQ"));
          pg_id_run[g] = r;
        }
        catch (...)
        {
#pragma omp critical(OpenDIA_QpxGroup_error)
          if (! error) error = std::current_exception();
        }
      }
      if (error) std::rethrow_exception(error);
    }
    for (std::size_t raw_chunk = 0; raw_chunk < run.windows.size(); raw_chunk += CHUNK_SIZE)
    {
      const std::size_t raw_end = std::min(run.windows.size(), raw_chunk + CHUNK_SIZE);
      std::vector<std::size_t> selected;
      selected.reserve(raw_end - raw_chunk);
      for (std::size_t i = raw_chunk; i < raw_end; ++i)
        if (kept(run.windows[i].score)) selected.push_back(i);
      if (selected.empty()) continue;
      const auto chunk_ids = featureIds(library, run, selected, 0, selected.size(), ids);
      const auto window = [&](std::size_t k) -> const RunWindow& { return run.windows[selected[k]]; };
      const auto window_index = [&](std::size_t k) { return selected[k]; };
      const auto precursor = [&](std::size_t k) -> const AnalysisLibrary::Precursor& { return library.precursors[window(k).precursor]; };
      const auto values = [&](std::size_t k) -> const PrecursorValues& { return precursor_values[slot[window(k).precursor]]; };
      const auto winner = [&](std::size_t k) { return best[window(k).precursor] == window_index(k); };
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
        {"charge", int64Column([&](std::size_t k) { return static_cast<std::int16_t>(precursor(k).charge); })},
        {"is_decoy", boolColumn([&](std::size_t k) { return precursor(k).decoy; })},
        {"calculated_mz", singleColumn([&](std::size_t k) { return values(k).calculated_mz; })},
        {"additional_scores", rowsColumn(&ParquetColumn::score_lists, [&](ParquetColumn& c, std::size_t i, std::size_t k) {
           auto& scores = c.score_lists[i];
           const auto add = [&](const char* score, double v, bool higher_better) {
             if (std::isfinite(v)) scores.push_back({score, v, higher_better});
           };
           const auto& w = window(k);
           if (w.score > CrossFitScorer::NOT_KEPT) add("opendia_score", w.score, true);
           if (w.score > CrossFitScorer::NOT_KEPT) add("opendia_qvalue", w.q_value, false);
           if (w.network_score > CrossFitScorer::NOT_KEPT) add("opendia_network_score", w.network_score, true);
           if (w.network_score > CrossFitScorer::NOT_KEPT) add("opendia_network_qvalue", w.network_q_value, false);
           add("opendia_winner", winner(k) ? 1.0 : 0.0, true);
           add("opendia_score_kept", kept(w.score) ? 1.0 : 0.0, true);
         })},
        {"run_file_name", textColumn([&](std::size_t) { return &run_file_name; })},
        {"cv_params", rowsColumn(&ParquetColumn::struct_lists, [&](ParquetColumn& c, std::size_t i, std::size_t k) {
           c.struct_lists[i] = {{"opendia_precursor_id", std::string(precursor(k).id)},
                                {"opendia_candidate_row", std::to_string(window(k).candidate)}};
         })},
        {"scan", rowsColumn(&ParquetColumn::int32_lists, [](ParquetColumn&, std::size_t, std::size_t) {})},
        {"rt", singleColumn([&](std::size_t k) { return std::optional<double>(window(k).peak.rt_apex); })},
        {"rt_start", singleColumn([&](std::size_t k) { return std::optional<double>(window(k).peak.rt_start); })},
        {"rt_stop", singleColumn([&](std::size_t k) { return std::optional<double>(window(k).peak.rt_end); })},
        // Keep the known LFQ channel even without a quantity. Current QPX permits null nested intensity.
        {"intensities", rowsColumn(&ParquetColumn::struct_lists, [&](ParquetColumn& c, std::size_t i, std::size_t k) {
           c.struct_lists[i] = {{"LFQ", winner(k) ? ParquetColumn::StructValue(static_cast<double>(narrow(window(k).peak.area)))
                                                  : ParquetColumn::StructValue()}};
         })},
        {"pg_accessions", rowsColumn(&ParquetColumn::struct_lists, [&](ParquetColumn& c, std::size_t i, std::size_t k) {
           const auto g = group_index(k);
           if (g == std::numeric_limits<std::size_t>::max())
           {
             setNull(c, i, c.struct_lists.size());
             return;
           }
           for (const auto& protein : group_accessions[g])
             c.struct_lists[i].push_back({protein, {}, {}, {}, {}});
         })},
        {"anchor_protein", textColumn([&](std::size_t k) -> const std::string* {
           const auto g = group_index(k);
           return g == std::numeric_limits<std::size_t>::max() || group_accessions[g].empty() ? nullptr : &group_accessions[g].front();
         })},
        {"unique", rowsColumn(&ParquetColumn::int64_values, [&](ParquetColumn& c, std::size_t i, std::size_t k) {
           const auto* g = group(k);
           const auto* e = peptide(k);
           if (g && e)
           {
             const auto& original = e->proteins;
             c.int64_values[i] = std::all_of(original.begin(), original.end(), [&](const auto& accession) {
               return std::find(g->proteins.begin(), g->proteins.end(), accession) != g->proteins.end();
             });
           }
           else
             setNull(c, i, c.int64_values.size());
         })},
        {"pg_global_qvalue", realColumn([&](std::size_t k) { return group(k) ? group(k)->global_q_value : nan; })},
        {"gg_names", rowsColumn(&ParquetColumn::utf8_lists, [&](ParquetColumn& c, std::size_t i, std::size_t k) {
           const auto& names = values(k).gene_names;
           if (names) c.utf8_lists[i] = *names;
           else
             setNull(c, i, c.utf8_lists.size());
         })},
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
        {"precursor_qvalue", realColumn([&](std::size_t k) {
           if (! kept(window(k).score)) return nan;
           return winner(k) ? quant.runQ(r, window(k).precursor, window(k).q_value) : window(k).q_value; })},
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
        {"pg_ids", rowsColumn(&ParquetColumn::int64_lists, [&](ParquetColumn& c, std::size_t i, std::size_t k) {
           const auto g = group_index(k);
           if (g == std::numeric_limits<std::size_t>::max() || pg_id_run[g] != r) setNull(c, i, c.int64_lists.size());
           else
             c.int64_lists[i] = {pg_ids[g]};
         })}};
      feature.appendColumns(selected.size(), fills);
    }
  }
  std::size_t unparsed_precursors = 0;
  for (const auto& v : precursor_values) unparsed_precursors += ! v.parsed;
  std::vector<PrecursorValues>().swap(precursor_values);
  feature.close();
  if (unparsed_precursors != 0)
    OPENMS_LOG_WARN << "OpenDIA QPX: " << unparsed_precursors
                    << " precursor sequence(s) could not be parsed. Their sequence and peptidoform keep the source text, and calculated_mz is null.\n";

  // The pg view: the columns OpenDIA has of QPXPgSchema (the other fields are null), then its own.
  std::vector<ParquetColumn> pg_fields{
    column("pg_id", Type::INT64, false),
    column("pg_accessions", Type::UTF8_LIST, false),
    column("anchor_protein", Type::UTF8, false),
    column("grouped_runs", Type::UTF8_LIST, false),
    column("global_qvalue", Type::DOUBLE),
    column("pg_qvalue", Type::DOUBLE),
    column("label", Type::UTF8),
    column("intensity", Type::FLOAT),
    column("is_decoy", Type::BOOL, false),
    column("peptides", Type::STRUCT_LIST, false, {{"protein_name", Type::UTF8, false}, {"peptide_count", Type::INT32, false}}),
    column("x_opendia_decoy_class", Type::UTF8),
    column("x_opendia_area", Type::UTF8),
    column("x_opendia_score", Type::UTF8),
    column("x_opendia_experiment_qvalue", Type::UTF8)};
  auto pg_metadata = datasetMetadata("pg");
  pg_metadata["opendia_decoy_accession_prefix"] = decoy_prefix;
  Writer pg(to_path(directory) / "opendia.pg.parquet", std::move(pg_fields), "pg", pg_metadata, &generation,
            QPXPgSchema::schema());
  struct PgRow
  {
    std::int64_t id;
    std::vector<std::string> proteins, grouped_runs;
    const QuantifiedEntity* group;
    const EntityRun* evidence;
  };
  // The rows are collected and written in chunks of CHUNK_SIZE, so they are never all in memory.
  std::vector<PgRow> pg_rows;
  const std::string lfq = "LFQ";
  const auto writePgRows = [&] {
    const auto row = [&](std::size_t k) -> const PgRow& { return pg_rows[k]; };
    pg.appendColumns(pg_rows.size(), {
      {"pg_id", int64Column([&](std::size_t k) { return row(k).id; })},
      {"pg_accessions", rowsColumn(&ParquetColumn::utf8_lists, [&](ParquetColumn& c, std::size_t i, std::size_t k) {
         c.utf8_lists[i] = row(k).proteins;
       })},
      {"anchor_protein", textColumn([&](std::size_t k) { return &row(k).proteins.front(); })},
      {"grouped_runs", rowsColumn(&ParquetColumn::utf8_lists, [&](ParquetColumn& c, std::size_t i, std::size_t k) {
         c.utf8_lists[i] = row(k).grouped_runs;
       })},
      {"global_qvalue", realColumn([&](std::size_t k) { return row(k).group->global_q_value; })},
      {"pg_qvalue", realColumn([&](std::size_t k) { return row(k).evidence->q_value; })},
      {"label", textColumn([&](std::size_t) { return &lfq; })},
      {"intensity", singleColumn([&](std::size_t k) {
         return row(k).evidence->has_area ? std::optional<double>(row(k).evidence->area) : std::nullopt; })},
      {"is_decoy", boolColumn([&](std::size_t k) { return row(k).group->decoy; })},
      {"peptides", rowsColumn(&ParquetColumn::struct_lists, [](ParquetColumn&, std::size_t, std::size_t) {})},
      {"x_opendia_decoy_class", textColumn([&](std::size_t k) { return std::string(row(k).group->decoy ? "decoy" : "target"); })},
      {"x_opendia_area", textColumn([&](std::size_t k) {
         return row(k).evidence->has_area ? extensionReal(row(k).evidence->area) : std::nullopt; })},
      {"x_opendia_score", textColumn([&](std::size_t k) { return extensionReal(row(k).evidence->score); })},
      {"x_opendia_experiment_qvalue", textColumn([&](std::size_t k) { return extensionReal(row(k).evidence->experiment_q_value); })}});
    pg_rows.clear();
  };
  ids.clear();
  for (const auto& group : quant.protein_groups)
  {
    if (group.proteins.empty()) throw std::runtime_error("OpenDIA QPX: resolved protein group has no accession");
    for (const auto& evidence : group.runs)
    {
      if (evidence.run >= runs.size()) throw std::runtime_error("OpenDIA QPX: protein group run index out of range");
      std::vector<std::string> grouped_runs {runName(runs[evidence.run].run)};
      auto proteins = groupAccessions(group, decoy_prefix, target_accessions);
      const auto id = QPXIdentity::pgId(proteins, grouped_runs, std::string("LFQ"));
      if (! ids.insert(id).second) throw std::runtime_error("OpenDIA QPX: duplicate/colliding pg_id");
      pg_rows.push_back({id, std::move(proteins), std::move(grouped_runs), &group, &evidence});
      if (pg_rows.size() == CHUNK_SIZE) writePgRows();
    }
  }
  if (! pg_rows.empty()) writePgRows();
  pg.close();

  // Producer companion keeps every context's full-precision statistics without duplicating
  // them across millions of candidate features. A null run denotes the global context.
  Writer inference(to_path(directory) / "opendia" / "inference.parquet",
                   {column("level", Type::UTF8, false),
                    column("entity_id", Type::UTF8, false),
                    column("is_decoy", Type::BOOL, false),
                    column("run_file_name", Type::UTF8),
                    column("context", Type::UTF8, false),
                    column("score", Type::DOUBLE),
                    column("p_value", Type::DOUBLE),
                    column("q_value", Type::DOUBLE),
                    column("pep", Type::DOUBLE)},
                   "inference", datasetMetadata("opendia_inference"), &generation);
  // One row per entity, run and context: the values are read from the entity when the rows are written.
  enum class Context : std::uint8_t { RUN, EXPERIMENT, GLOBAL };
  struct InferenceRow
  {
    const QuantifiedEntity* entity;
    const EntityRun* evidence; ///< null for the global context
    Context context;
    bool protein;
  };
  std::vector<InferenceRow> inference_rows;
  const std::string peptide_level = "peptide", protein_level = "protein";
  const std::array<std::string, 3> contexts {"run-specific", "experiment-wide", "global"};
  std::vector<std::string> run_file_names;
  for (const auto& run : runs) run_file_names.push_back(runName(run.run));
  // The rows are collected and written in chunks of about CHUNK_SIZE, so they are never all in memory.
  const auto writeInferenceRows = [&] {
    const auto row = [&](std::size_t k) -> const InferenceRow& { return inference_rows[k]; };
    // run-specific, experiment-wide and global statistics of row k
    const auto statistic = [&](std::size_t k, double EntityRun::*run, double EntityRun::*experiment, double QuantifiedEntity::*global) {
      const auto& r = row(k);
      return r.context == Context::RUN ? r.evidence->*run : r.context == Context::EXPERIMENT ? r.evidence->*experiment : r.entity->*global;
    };
    inference.appendColumns(inference_rows.size(), {
      {"level", textColumn([&](std::size_t k) { return row(k).protein ? &protein_level : &peptide_level; })},
      {"entity_id", textColumn([&](std::size_t k) { return &row(k).entity->id; })},
      {"is_decoy", boolColumn([&](std::size_t k) { return row(k).entity->decoy; })},
      {"run_file_name", textColumn([&](std::size_t k) { return row(k).evidence ? &run_file_names[row(k).evidence->run] : nullptr; })},
      {"context", textColumn([&](std::size_t k) { return &contexts[static_cast<std::size_t>(row(k).context)]; })},
      {"score", realColumn([&](std::size_t k) {
         if (row(k).evidence) return row(k).evidence->score;
         double best = -std::numeric_limits<double>::infinity();
         for (const auto& evidence : row(k).entity->runs) best = std::max(best, evidence.score);
         return best;
       })},
      {"p_value", realColumn([&](std::size_t k) { return statistic(k, &EntityRun::p_value, &EntityRun::experiment_p_value, &QuantifiedEntity::global_p_value); })},
      {"q_value", realColumn([&](std::size_t k) { return statistic(k, &EntityRun::q_value, &EntityRun::experiment_q_value, &QuantifiedEntity::global_q_value); })},
      {"pep", realColumn([&](std::size_t k) { return statistic(k, &EntityRun::pep, &EntityRun::experiment_pep, &QuantifiedEntity::global_pep); })}});
    inference_rows.clear();
  };
  const auto collectInference = [&](const std::vector<QuantifiedEntity>& entities, bool protein) {
    for (const auto& entity : entities)
    {
      for (const auto& evidence : entity.runs)
      {
        if (evidence.run >= runs.size()) throw std::runtime_error("OpenDIA QPX: entity run index out of range");
        inference_rows.push_back({&entity, &evidence, Context::RUN, protein});
        inference_rows.push_back({&entity, &evidence, Context::EXPERIMENT, protein});
      }
      if (!entity.runs.empty()) inference_rows.push_back({&entity, nullptr, Context::GLOBAL, protein});
      if (inference_rows.size() >= CHUNK_SIZE) writeInferenceRows();
    }
  };
  collectInference(quant.peptides, false);
  collectInference(quant.protein_groups, true);
  if (! inference_rows.empty()) writeInferenceRows();
  inference.close();

  std::vector<QPXDatasetExport::Run> run_rows;
  std::vector<QPXDatasetExport::Sample> sample_rows;
  ParquetColumn calibration = column("x_opendia_calibration_json", Type::UTF8);
  for (const auto& run : runs)
  {
    QPXDatasetExport::Run row;
    row.accession = runName(run.run);
    row.run_file_name = runName(run.run);
    row.file_name = from_path(to_path(run.run).filename());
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
    calibration.utf8_values.push_back(run.calibration_json);
    calibration.null_rows.push_back(run.calibration_json.empty());
  }
  auto run_table = QPXDatasetExport::runView(run_rows);
  if (! run_table) throw std::runtime_error("OpenDIA QPX: cannot create run view");
  run_table = ArrowIOHelpers::withColumns(run_table, {calibration});
  if (! run_table) throw std::runtime_error("OpenDIA QPX: cannot add the calibration to the run view");
  QPXDatasetExport::ProvenanceStep step;
  step.category = "quantification";
  step.name = "opendia";
  step.tool = "OpenDIA";
  step.output_views = {"feature", "pg", "run", "sample"};
  for (const auto& [key, value] : datasetMetadata("provenance"))
    step.parameters.emplace_back(key, value);
  auto run_metadata = datasetMetadata("run");
  run_metadata["opendia_sample_accession_source"] = "producer-generated technical run identifier; biological sample unknown";
  Writer run_writer(to_path(directory) / "opendia.run.parquet", {}, "run", run_metadata, &generation);
  run_writer.appendTable(run_table);
  run_writer.close();
  auto sample_table = QPXDatasetExport::sampleView(sample_rows);
  if (! sample_table) throw std::runtime_error("OpenDIA QPX: cannot create sample view");
  auto sample_metadata = datasetMetadata("sample");
  sample_metadata["opendia_sample_accession_source"] = "producer-generated technical run identifier; biological sample unknown";
  Writer sample_writer(to_path(directory) / "opendia.sample.parquet", {}, "sample", sample_metadata, &generation);
  sample_writer.appendTable(sample_table);
  sample_writer.close();
  auto provenance_table = QPXDatasetExport::provenanceView({step});
  if (! provenance_table) throw std::runtime_error("OpenDIA QPX: cannot create provenance view");
  Writer provenance_writer(to_path(directory) / "opendia.provenance.parquet", {}, "provenance",
                           datasetMetadata("provenance"), &generation);
  provenance_writer.appendTable(provenance_table);
  provenance_writer.close();
  // Publish the linked views only after every writer closed successfully.
  generation.commit();
}
} // namespace OpenMS::OpenDIA
