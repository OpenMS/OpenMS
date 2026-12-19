// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <results/ReportExport.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/FORMAT/ArrowIOHelpers.h>
#include <OpenMS/SYSTEM/PathUtils.h>


#include <algorithm>
#include <atomic>
#include <cctype>
#include <charconv>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <map>
#include <memory>
#include <stdexcept>
#include <unordered_set>
#include <variant>

namespace OpenMS::OpenDIA
{
  namespace
  {
    namespace fs = std::filesystem;
    using Cell = std::variant<std::monostate, std::string, double, std::int64_t, bool>;
    using Row = std::vector<Cell>;
    const double na = std::numeric_limits<double>::quiet_NaN();

    using ArrowIOHelpers::ParquetColumn;

    Cell number(double value)
    {
      return std::isfinite(value) ? Cell(value) : Cell{};
    }

    std::string escaped(const std::string& text)
    {
      if (text != "NA" && text.find_first_of("\t\r\n\"") == std::string::npos) return text;
      std::string result = "\"";
      for (const char c : text)
      {
        result += c;
        if (c == '"') result += '"';
      }
      return result + '"';
    }

    // Files become visible only after all writers have closed successfully. Every failure removes
    // its unique partial files, including failures during Arrow initialization or final close.
    // publish() moves existing reports aside first and restores them if a later rename fails, so a
    // failed rerun leaves the previous report set. It is a rename sequence, not atomic for concurrent readers.
    struct Publication
    {
      std::vector<std::pair<fs::path, fs::path>> paths;
      ~Publication()
      {
        for (const auto& path : paths)
        {
          std::error_code error;
          fs::remove(path.first, error);
        }
      }
      fs::path add(const fs::path& destination)
      {
        static std::atomic<unsigned long long> serial{0};
        auto partial = destination;
        partial += ".partial." + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count())
                 + "." + std::to_string(serial++);
        paths.emplace_back(partial, destination);
        return partial;
      }
      void publish()
      {
        std::vector<std::pair<fs::path, fs::path>> backups; // final, previous
        std::vector<fs::path> published;
        try
        {
          for (const auto& [partial, destination] : paths)
          {
            if (fs::exists(destination))
            {
              // Only an earlier report file is moved aside. Any other entry (for example a directory) is an error.
              if (!fs::is_regular_file(destination))
                throw fs::filesystem_error("Report destination is not a regular file", destination,
                                           std::make_error_code(std::errc::file_exists));
              auto previous = partial;
              previous += ".previous";
              fs::rename(destination, previous);
              backups.emplace_back(destination, previous);
            }
            fs::rename(partial, destination);
            published.push_back(destination);
          }
        }
        catch (...)
        {
          std::error_code error;
          for (const auto& destination : published) fs::remove(destination, error);
          for (auto it = backups.rbegin(); it != backups.rend(); ++it) fs::rename(it->second, it->first, error);
          throw;
        }
        paths.clear();
        std::error_code error;
        for (const auto& backup : backups) fs::remove(backup.second, error);
      }
    };

    class Table
    {
    public:
      Table(Publication& publication, const fs::path& base, std::vector<ParquetColumn> fields,
            bool tsv, bool parquet) : columns_(std::move(fields))
      {
        // A wide matrix still has bounded buffering, not a run-count times 4096 allocation floor.
        batch_limit_ = std::max<std::size_t>(1, std::min<std::size_t>(4096, 1048576 / columns_.size()));
        if (tsv)
        {
          text_.exceptions(std::ios::badbit | std::ios::failbit);
          text_.open(publication.add(to_path(from_path(base) + ".tsv")), std::ios::binary);
          text_.imbue(std::locale::classic());
          text_ << std::setprecision(std::numeric_limits<double>::max_digits10);
          for (std::size_t i = 0; i < columns_.size(); ++i)
          {
            if (i) text_ << '\t';
            text_ << escaped(columns_[i].name);
          }
          text_ << '\n';
        }
        if (parquet)
        {
          ParquetWriteConfig config;
          config.compression = ParquetWriteConfig::Compression::ZSTD;
          config.row_group_size = static_cast<int64_t>(batch_limit_);
          stream_.emplace(from_path(publication.add(to_path(from_path(base) + ".parquet"))), config, nullptr);
        }
      }

      void append(const Row& row)
      {
        if (row.size() != columns_.size()) throw std::logic_error("Report column count mismatch");
        for (std::size_t i = 0; i < row.size(); ++i)
        {
          const auto& cell = row[i];
          if (text_.is_open())
          {
            if (i) text_ << '\t';
            if (std::holds_alternative<std::monostate>(cell)) text_ << "NA";
            else if (const auto* s = std::get_if<std::string>(&cell)) text_ << escaped(*s);
            else if (const auto* d = std::get_if<double>(&cell))
            {
              // printf %.17g, the same text as the stream at max_digits10 precision without the stream's per-value cost.
              char buffer[64];
              const auto end = std::to_chars(buffer, buffer + sizeof(buffer), *d, std::chars_format::general,
                                             std::numeric_limits<double>::max_digits10).ptr;
              text_.write(buffer, end - buffer);
            }
            else if (const auto* n = std::get_if<std::int64_t>(&cell)) text_ << *n;
            else text_ << (std::get<bool>(cell) ? "true" : "false");
          }
          if (stream_)
          {
            auto& column = columns_[i];
            const bool null = std::holds_alternative<std::monostate>(cell);
            if (null && column.null_rows.empty()) column.null_rows.assign(buffered_ + 1, false);
            if (!column.null_rows.empty()) column.null_rows.resize(buffered_ + 1, false);
            if (null) column.null_rows[buffered_] = true;
            switch (column.type)
            {
              case ParquetColumn::Type::UTF8:
                column.utf8_values.push_back(null ? std::string() : std::get<std::string>(cell));
                break;
              case ParquetColumn::Type::DOUBLE:
                column.double_values.push_back(null ? 0.0 : std::get<double>(cell));
                break;
              case ParquetColumn::Type::INT64:
                column.int64_values.push_back(null ? 0 : std::get<std::int64_t>(cell));
                break;
              default: // BOOL
                column.int64_values.push_back(null ? 0 : std::get<bool>(cell));
                break;
            }
          }
        }
        if (text_.is_open()) text_ << '\n';
        if (++buffered_ >= batch_limit_) flush();
      }

      void close()
      {
        // A report without rows is still a typed, readable Parquet file.
        if (stream_ && (buffered_ || stream_->rows() == 0)) flush(true);
        if (stream_ && !stream_->close()) throw std::runtime_error("OpenDIA report: cannot write " + stream_->filename());
        if (text_.is_open()) text_.close();
      }

    private:
      void flush(bool empty = false)
      {
        if (stream_ && (buffered_ || empty))
        {
          const auto table = ArrowIOHelpers::tableOfColumns(columns_, buffered_);
          if (!table || !stream_->append(table)) throw std::runtime_error("OpenDIA report: cannot write " + stream_->filename());
          for (auto& column : columns_)
          {
            column.utf8_values.clear();
            column.double_values.clear();
            column.int64_values.clear();
            column.null_rows.clear();
          }
        }
        buffered_ = 0;
      }
      std::vector<ParquetColumn> columns_;
      std::ofstream text_;
      std::optional<ArrowIOHelpers::ParquetTableStream> stream_;
      std::size_t buffered_ = 0, batch_limit_ = 4096;
    };

    ParquetColumn field(const std::string& name, ParquetColumn::Type type)
    {
      ParquetColumn c;
      c.name = name;
      c.type = type;
      return c;
    }
    auto textField(const std::string& name) { return field(name, ParquetColumn::Type::UTF8); }
    auto realField(const std::string& name) { return field(name, ParquetColumn::Type::DOUBLE); }
    auto intField(const std::string& name) { return field(name, ParquetColumn::Type::INT64); }
    auto boolField(const std::string& name) { return field(name, ParquetColumn::Type::BOOL); }

    bool passes(double run_q, double global_q, double threshold)
    {
      return std::isfinite(run_q) && std::isfinite(global_q) && run_q >= 0 && global_q >= 0
          && run_q <= threshold && global_q <= threshold;
    }

    const QuantifiedEntity* entity(const std::vector<QuantifiedEntity>& entities,
                                  const std::vector<std::uint32_t>& mapping, std::size_t precursor)
    {
      return precursor < mapping.size() && mapping[precursor] < entities.size() ? &entities[mapping[precursor]] : nullptr;
    }

    const EntityRun* evidence(const QuantifiedEntity* e, std::size_t run)
    {
      if (e) for (const auto& r : e->runs) if (r.run == run) return &r;
      return nullptr;
    }

    double selectedQ(const QuantifiedEntity& entity, const EntityRun& run, const ReportingOptions& options)
    {
      if (options.inference_context == "global") return entity.global_q_value;
      return options.inference_context == "experiment-wide" ? run.experiment_q_value : run.q_value;
    }

    void appendStatistics(Row& row, const QuantifiedEntity* entity, const EntityRun* run)
    {
      for (double value : {run ? run->q_value : na, run ? run->p_value : na, run ? run->pep : na,
                           run ? run->experiment_q_value : na, run ? run->experiment_p_value : na,
                           run ? run->experiment_pep : na, entity ? entity->global_q_value : na,
                           entity ? entity->global_p_value : na, entity ? entity->global_pep : na})
      {
        row.push_back(number(value));
      }
    }

    void appendStatisticFields(std::vector<ParquetColumn>& fields, const std::string& prefix)
    {
      for (const std::string context : {"run", "experiment", "global"})
      {
        for (const std::string statistic : {"q_value", "p_value", "pep"})
        {
          fields.push_back(realField(prefix + context + "_" + statistic));
        }
      }
    }

    std::string membership(const std::vector<std::string>& proteins)
    {
      std::string result;
      for (const auto& protein : proteins)
      {
        if (!result.empty()) result += ';';
        result += protein;
      }
      return result;
    }

    Row precursorMetadata(const AnalysisLibrary& library, std::size_t p, const GeneAnnotations& genes)
    {
      const auto& precursor = library.precursors[p];
      Cell sequence;
      // Preserve source text even when its modification syntax cannot be interpreted. Unknown
      // normalized metadata is null, never guessed from an unrelated entity or stripped by regex.
      try
      {
        const auto parsed = OpenMS::AASequence::fromString(precursor.sequence).toUnmodifiedString();
        if (!parsed.empty()) sequence = parsed;
      }
      catch (const OpenMS::Exception::BaseException&)
      {
      }
      const auto gene = genes.find(std::string(precursor.id));
      return {std::string(precursor.id), precursor.sequence, sequence, std::int64_t(precursor.charge),
              precursor.proteins < library.protein_sets.size() ? Cell(library.protein_sets[precursor.proteins]) : Cell{},
              gene != genes.end() && !gene->second.empty() ? Cell(gene->second) : Cell{}};
    }
  }

  bool entityRunPasses(const QuantifiedEntity& entity, const EntityRun& run, double threshold, const ReportingOptions& options)
  {
    return !entity.decoy && passes(selectedQ(entity, run, options), entity.global_q_value, threshold);
  }

  void validateReportRunNames(const std::vector<std::string>& runs)
  {
    // Stems are compared after ASCII case folding: on a case-insensitive output filesystem,
    // "Sample" and "sample" would publish to the same per-run candidate file.
    std::vector<std::string> run_names;
    for (const auto& run : runs)
    {
      const auto name = ArrowIOHelpers::qpxRunFileName(run);
      std::string folded = name;
      std::transform(folded.begin(), folded.end(), folded.begin(),
                     [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
      if (name.empty() || std::find(run_names.begin(), run_names.end(), folded) != run_names.end())
        throw std::invalid_argument("Report run stems must be nonempty and unique (compared case-insensitively)");
      for (const char* reserved : {"precursor_id", "sequence", "unmodified_sequence", "charge", "proteins", "genes", "protein_group", "modified_sequence"})
      {
        if (name == reserved)
          throw std::invalid_argument("Report run stem collides with matrix metadata column: " + name + ". Rename the input file.");
      }
      run_names.push_back(folded);
    }
  }

  void writeReports(const std::string& directory, const AnalysisLibrary& library,
                    const std::vector<RunResult>& runs, const Quantification& quantification,
                    const GeneAnnotations& genes, const ReportingOptions& options, const std::string& format)
  {
    if (format != "tsv" && format != "parquet" && format != "both") throw std::invalid_argument("Report format must be tsv, parquet, or both");
    for (const double threshold : {options.peakgroup_fdr, options.peptide_fdr, options.protein_fdr})
      if (!std::isfinite(threshold) || threshold < 0 || threshold > 1) throw std::invalid_argument("Report FDR thresholds must be in [0,1]");
    if (options.inference_context != "run-specific" && options.inference_context != "experiment-wide" && options.inference_context != "global")
      throw std::invalid_argument("Report inference context must be run-specific, experiment-wide or global");
    validateReportRunNames([&] {
      std::vector<std::string> names;
      for (const auto& run : runs) names.push_back(run.run);
      return names;
    }());
    std::vector<std::string> run_names;
    for (const auto& run : runs) run_names.push_back(ArrowIOHelpers::qpxRunFileName(run.run));

    // Index only observed retained winners, never the library by run Cartesian product.
    std::map<std::uint32_t, std::map<std::size_t, const RunWindow*>> winners;
    for (std::size_t r = 0; r < runs.size(); ++r)
      for (const auto& window : runs[r].windows)
      {
        if (window.precursor >= library.precursors.size()) throw std::out_of_range("Report precursor index");
        if (!std::isfinite(window.score) || window.score <= CrossFitScorer::NOT_KEPT) continue;
        auto& winner = winners[window.precursor][r];
        if (!winner || window.score > winner->score) winner = &window;
      }
    fs::create_directories(to_path(directory));
    Publication publication;
    const bool tsv = format != "parquet", parquet = format != "tsv";
    std::vector<ParquetColumn> metadata{
      textField("precursor_id"), textField("sequence"), textField("unmodified_sequence"),
      intField("charge"), textField("proteins"), textField("genes")};
    auto long_fields = metadata;
    long_fields.insert(long_fields.begin(), {intField("feature_id"), textField("run")});
    const std::vector<ParquetColumn> tail{
      realField("rt_apex"), realField("rt_start"), realField("rt_end"), realField("area"), textField("quantity_type"),
      realField("discriminant_score"), realField("run_q_value"), realField("global_q_value"), boolField("decoy"),
      textField("inference_context")};
    long_fields.insert(long_fields.end(), tail.begin(), tail.end());
    appendStatisticFields(long_fields, "peptide_");
    appendStatisticFields(long_fields, "protein_group_");
    long_fields.insert(long_fields.end(), {boolField("pass_peakgroup"), boolField("pass_peptide"), boolField("pass_protein_group")});
    Table precursors(publication, to_path(directory) / "precursors", long_fields, tsv, parquet);
    auto matrix_fields = metadata;
    for (const auto& name : run_names) matrix_fields.push_back(realField(name));
    Table precursor_matrix(publication, to_path(directory) / "precursor_matrix", matrix_fields, tsv, parquet);
    std::unordered_set<std::int64_t> feature_ids;
    for (const auto& [p, observed] : winners)
    {
      const auto& precursor = library.precursors[p];
      const auto* peptide = entity(quantification.peptides, quantification.precursor_peptide, p);
      const auto* group = entity(quantification.protein_groups, quantification.precursor_protein_group, p);
      const double global = p < quantification.global_precursor_q.size() ? quantification.global_precursor_q[p] : na;
      const auto values = precursorMetadata(library, p, genes);
      auto matrix = values;
      matrix.resize(metadata.size() + runs.size());
      bool eligible = false;
      for (const auto& [r, window] : observed)
      {
        const auto* pe = evidence(peptide, r);
        const auto* pg = evidence(group, r);
        const double run_q = quantification.runQ(r, p, window->q_value);
        const bool pass_peak = !precursor.decoy && passes(run_q, global, options.peakgroup_fdr);
        const bool pass_peptide = pass_peak && peptide && !peptide->decoy && pe
                               && passes(selectedQ(*peptide, *pe, options), peptide->global_q_value, options.peptide_fdr);
        const bool pass_group = pass_peak && group && !group->decoy && pg
                             && passes(selectedQ(*group, *pg, options), group->global_q_value, options.protein_fdr);
        const auto feature_id = outputFeatureId(runs[r].run, std::string(precursor.id), window->candidate);
        if (!feature_ids.insert(feature_id).second)
        {
          throw std::runtime_error("OpenDIA report: duplicate/colliding feature_id " + std::to_string(feature_id));
        }
        Row row{feature_id, run_names[r]};
        row.insert(row.end(), values.begin(), values.end());
        const Row rest{number(window->peak.rt_apex), number(window->peak.rt_start), number(window->peak.rt_end),
                       number(window->peak.area), std::string("raw_ms2_area"), number(window->score), number(run_q),
                       number(global), precursor.decoy, options.inference_context};
        row.insert(row.end(), rest.begin(), rest.end());
        // Preserve every context's statistics even when another context supplies the gate.
        appendStatistics(row, peptide, pe);
        appendStatistics(row, group, pg);
        row.insert(row.end(), {pass_peak, pass_peptide, pass_group});
        precursors.append(row);
        if (pass_peak && std::isfinite(window->peak.area))
        {
          matrix[metadata.size() + r] = window->peak.area;
          eligible = true;
        }
      }
      if (eligible) precursor_matrix.append(matrix);
    }
    precursors.close();
    precursor_matrix.close();

    // Quantification supplies areas after precursor run/global cuts. Apply only the selected
    // entity context and global entity cuts here, without cross-gating peptide and protein levels.
    const auto write_entities = [&](const std::vector<QuantifiedEntity>& entities, const std::string& stem,
                                    const std::string& id_column, double threshold)
    {
      std::vector<ParquetColumn> fields{textField(id_column), textField("proteins")};
      auto wide_fields = fields;
      for (const auto& name : run_names) wide_fields.push_back(realField(name));
      fields.insert(fields.end(), {textField("run"), realField("discriminant_score")});
      appendStatisticFields(fields, "");
      fields.insert(fields.end(), {boolField("decoy"), realField("area"),
                                  textField("quantity_type"), textField("inference_context"), boolField("pass")});
      Table long_table(publication, to_path(directory) / (stem == "peptide" ? "peptides" : "protein_groups"), fields, tsv, parquet);
      Table matrix(publication, to_path(directory) / (stem + "_matrix"), wide_fields, tsv, parquet);
      for (const auto& e : entities)
      {
        const std::string proteins = membership(e.proteins);
        Row wide{stem == "protein_group" && !proteins.empty() ? proteins : e.id, proteins};
        wide.resize(2 + runs.size());
        bool eligible = false;
        for (const auto& r : e.runs)
        {
          if (r.run >= runs.size()) throw std::out_of_range("Report entity run index");
          const bool pass = entityRunPasses(e, r, threshold, options);
          const Cell area = r.has_area ? number(r.area) : Cell{};
          Row row{e.id, proteins, run_names[r.run], number(r.score)};
          appendStatistics(row, &e, &r);
          row.insert(row.end(), {e.decoy, area, std::string("raw_ms2_area"), options.inference_context, pass});
          long_table.append(row);
          if (pass && !std::holds_alternative<std::monostate>(area))
          {
            wide[2 + r.run] = area;
            eligible = true;
          }
        }
        if (eligible) matrix.append(wide);
      }
      long_table.close();
      matrix.close();
    };
    write_entities(quantification.peptides, "peptide", "modified_sequence", options.peptide_fdr);
    write_entities(quantification.protein_groups, "protein_group", "protein_group", options.protein_fdr);
    publication.publish();
  }
}
