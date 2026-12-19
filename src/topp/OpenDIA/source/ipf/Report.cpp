// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <ipf/Report.h>

#include <ipf/Inference.h>

#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/FORMAT/ArrowIOHelpers.h>
#include <OpenMS/SYSTEM/File.h>

#include <algorithm>
#include <charconv>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <map>
#include <optional>
#include <set>
#include <unordered_map>
#include <variant>

namespace OpenMS::OpenDIA::IPF
{
  namespace
  {
    /// Residue letters of a modified sequence in OpenMS notation (modifications and terminal marks removed).
    std::string residues(const std::string& sequence)
    {
      std::string out;
      int depth = 0;
      for (char c : sequence)
      {
        if (c == '(' || c == '[') ++depth;
        else if (c == ')' || c == ']') --depth;
        else if (depth == 0 && c >= 'A' && c <= 'Z') out.push_back(c);
      }
      return out;
    }

    std::string number(double v)
    {
      char buffer[32];
      // Six significant digits: enough for RT, areas and probabilities, and a third of the shortest-round-trip size.
      const auto r = std::to_chars(buffer, buffer + sizeof(buffer), v, std::chars_format::general, 6);
      return std::string(buffer, r.ptr);
    }

    using ArrowIOHelpers::ParquetColumn;
    using Cell = std::variant<std::monostate, std::string, double, std::int64_t>;

    /// A table written as TSV (reals with six significant digits, an empty cell for a missing value) and/or as Parquet
    /// (ZSTD; reals as float32, the precision of the inference).
    class TableOut
    {
    public:
      TableOut(const std::string& base, const std::vector<std::pair<std::string, ParquetColumn::Type>>& columns, bool tsv, bool parquet)
      {
        for (const auto& [name, type] : columns)
        {
          ParquetColumn c;
          c.name = name;
          c.type = type;
          columns_.push_back(std::move(c));
        }
        if (tsv)
        {
          tsv_path_ = base + ".tsv";
          text_.open(tsv_path_, std::ios::binary);
          if (!text_) throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, tsv_path_);
          for (std::size_t i = 0; i < columns_.size(); ++i) text_ << (i ? "\t" : "") << columns_[i].name;
          text_ << '\n';
        }
        if (parquet)
        {
          ParquetWriteConfig config;
          config.compression = ParquetWriteConfig::Compression::ZSTD;
          config.row_group_size = BATCH;
          stream_.emplace(base + ".parquet", config, nullptr);
        }
      }

      void append(const std::vector<Cell>& row)
      {
        for (std::size_t i = 0; i < row.size(); ++i)
        {
          const Cell& cell = row[i];
          if (text_.is_open())
          {
            if (i) text_ << '\t';
            if (const auto* t = std::get_if<std::string>(&cell)) text_ << *t;
            else if (const auto* d = std::get_if<double>(&cell)) text_ << number(*d);
            else if (const auto* n = std::get_if<std::int64_t>(&cell)) text_ << *n;
          }
          if (!stream_) continue;
          auto& c = columns_[i];
          const bool null = std::holds_alternative<std::monostate>(cell);
          if (null && c.null_rows.empty()) c.null_rows.assign(buffered_, false);  // the rows before the first missing value
          if (null || !c.null_rows.empty()) c.null_rows.push_back(null);
          if (c.type == ParquetColumn::Type::UTF8) c.utf8_values.push_back(null ? std::string() : std::get<std::string>(cell));
          else if (c.type == ParquetColumn::Type::FLOAT) c.double_values.push_back(null ? 0.0 : std::get<double>(cell));
          else c.int64_values.push_back(null ? 0 : std::get<std::int64_t>(cell));
        }
        if (text_.is_open()) text_ << '\n';
        if (stream_ && ++buffered_ >= BATCH) flush();  // only Parquet rows are buffered
      }

      void close()
      {
        if (stream_)
        {
          if (buffered_ || stream_->rows() == 0) flush();  // a table without rows is still a typed file
          if (!stream_->close()) throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, stream_->filename());
        }
        if (text_.is_open())
        {
          text_.close();
          if (!text_) throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, tsv_path_);
        }
      }

    private:
      static constexpr std::size_t BATCH = 65536;
      void flush()
      {
        const auto table = ArrowIOHelpers::tableOfColumns(columns_, buffered_);
        if (!table || !stream_->append(table)) throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, stream_->filename());
        for (auto& c : columns_) c.utf8_values.clear(), c.double_values.clear(), c.int64_values.clear(), c.null_rows.clear();
        buffered_ = 0;
      }
      std::vector<ParquetColumn> columns_;
      std::string tsv_path_;
      std::ofstream text_;
      std::optional<ArrowIOHelpers::ParquetTableStream> stream_;
      std::size_t buffered_ = 0;
    };

    struct Row
    {
      std::size_t run = 0, window = 0, hypothesis = 0;
      double pep = 1.0, run_q = 1.0, global_q = 1.0;
    };
  }

  ReportSummary writePeptidoforms(const std::string& directory, const AnalysisLibrary& library, std::vector<RunResult>& results,
                                  const Options& options, double q, const std::string& format,
                                  const std::function<void(const std::string&)>& say)
  {
    const auto t0 = std::chrono::steady_clock::now();
    ReportSummary summary;
    // Isomer classes of every run, built once per key.
    const PeptidoformEnumerator enumerator(options.peptidoforms);
    std::unordered_map<std::string, IsomerClass> classes;
    for (const auto& result : results)
      for (std::size_t c = 0; c < result.ipf.class_keys.size(); ++c)
        if (!classes.count(result.ipf.class_keys[c]))
        {
          const auto& precursor = library.precursors[result.ipf.class_precursor[c]];
          classes.emplace(result.ipf.class_keys[c], enumerator.build(precursor.sequence, precursor.charge));
        }
    std::vector<RunInference*> runs;
    for (auto& result : results) runs.push_back(&result.ipf);
    // The experiment-level ion model runs with and without transfer (Options::propagate only controls the links).
    const bool transfer = options.propagate && results.size() > 1;
    summary.cross_run = transferAcrossRuns(runs, classes, options);
    const auto posterior = [&](const WindowInference& wi) -> const std::vector<float>&
    { return !wi.posterior_xrun.empty() ? wi.posterior_xrun : wi.posterior; };

    // Rows: every (window, hypothesis); run q over all of them.
    std::vector<Row> rows;
    std::map<std::pair<std::string, int>, double> best_pep;  // peptidoform, charge -> smallest PEP
    std::vector<std::pair<std::string, int>> row_key;
    for (std::size_t r = 0; r < results.size(); ++r)
    {
      const std::size_t first = rows.size();
      for (std::size_t w = 0; w < results[r].ipf.windows.size(); ++w)
      {
        const auto& wi = results[r].ipf.windows[w];
        const auto& post = posterior(wi);
        for (std::size_t h = 0; h + 1 < post.size(); ++h) rows.push_back({r, w, h, 1.0 - post[h], 1.0, 1.0});
      }
      std::vector<double> pep;
      for (std::size_t i = first; i < rows.size(); ++i) pep.push_back(rows[i].pep);
      const auto run_q = qValuesFromPEP(pep);
      for (std::size_t i = first; i < rows.size(); ++i) rows[i].run_q = run_q[i - first];
    }
    std::set<std::pair<std::string, int>> decoy_keys;
    for (const Row& row : rows)
    {
      const auto& wi = results[row.run].ipf.windows[row.window];
      const auto& cls = classes.at(results[row.run].ipf.class_keys[wi.isomer_class]);
      row_key.emplace_back(cls.hypotheses[row.hypothesis].sequence, library.precursors[wi.precursor].charge);
      if (cls.hypotheses[row.hypothesis].decoy) decoy_keys.insert(row_key.back());
      auto [it, inserted] = best_pep.emplace(row_key.back(), row.pep);
      if (!inserted) it->second = std::min(it->second, row.pep);
    }
    {
      std::vector<double> pep;
      for (const auto& [key, p] : best_pep) pep.push_back(p);
      const auto global_q = qValuesFromPEP(pep);
      std::size_t k = 0;
      for (auto& [key, p] : best_pep) p = global_q[k++];  // now holds the global q
    }
    for (const auto& [key, global_q] : best_pep)
    {
      if (global_q <= q) ++(decoy_keys.contains(key) ? summary.global_decoy_ids : summary.global_ids);
    }
    for (std::size_t i = 0; i < rows.size(); ++i) rows[i].global_q = best_pep.at(row_key[i]);

    std::vector<std::string> run_names;
    for (const auto& result : results) run_names.push_back(File::stemName(result.run));

    // peptidoforms
    using T = ParquetColumn::Type;
    const bool tsv = format != "parquet", parquet = format != "tsv";
    TableOut out(directory + "/peptidoforms",
                 {{"run", T::UTF8}, {"peptidoform", T::UTF8}, {"decoy", T::INT64}, {"charge", T::INT64}, {"precursor_id", T::UTF8},
                  {"rt", T::FLOAT}, {"area", T::FLOAT}, {"peakgroup_pep", T::FLOAT}, {"posterior", T::FLOAT}, {"run_q", T::FLOAT},
                  {"global_q", T::FLOAT}, {"posterior_run_only", T::FLOAT}, {"hypotheses", T::INT64}, {"site_ions", T::INT64},
                  {"ions_used", T::INT64}, {"site_probabilities", T::UTF8}},
                 tsv, parquet);
    std::map<std::pair<std::string, int>, std::vector<std::pair<double, double>>> matrix;  // -> per run (pep, area)
    for (std::size_t i = 0; i < rows.size(); ++i)
    {
      const Row& row = rows[i];
      const auto& wi = results[row.run].ipf.windows[row.window];
      const auto& cls = classes.at(results[row.run].ipf.class_keys[wi.isomer_class]);
      const auto& hyp = cls.hypotheses[row.hypothesis];
      const auto& peak = results[row.run].windows[wi.window].peak;
      if (row.run_q <= q)
      {
        (hyp.decoy ? summary.decoy_run_ids : summary.run_ids) += 1;
        if (!hyp.decoy)
        {
          auto& cells = matrix[row_key[i]];
          cells.resize(results.size(), {2.0, 0.0});
          if (row.pep < cells[row.run].first) cells[row.run] = {row.pep, peak.area};
        }
      }
      const auto& post = posterior(wi);
      if (!(row.pep <= options.max_report_pep)) continue;
      const std::size_t used = &post == &wi.posterior_xrun ? wi.ions_used_xrun : evidenceCount(wi.ion_pep, options.max_ion_pep);
      std::string sites;
      const std::string letters = residues(hyp.sequence);
      std::vector<std::vector<std::uint16_t>> all_sites;
      for (const auto& h : cls.hypotheses) all_sites.push_back(h.sites);
      const std::vector<double> post_d(post.begin(), post.end());
      const auto probabilities = siteProbabilities(post_d, all_sites);
      for (const auto& [position, probability] : probabilities)
      {
        if (!sites.empty()) sites += ';';
        sites += (position < letters.size() ? std::string(1, letters[position]) : std::string("?")) + std::to_string(position + 1) + ":" +
                 number(std::round(probability * 1000.0) / 1000.0);
      }
      const auto& precursor = library.precursors[wi.precursor];
      out.append({std::string(run_names[row.run]), std::string(hyp.sequence), std::int64_t{hyp.decoy ? 1 : 0},
                  static_cast<std::int64_t>(precursor.charge), std::string(precursor.id),
                  double(peak.rt_apex), double(peak.area), double(wi.peakgroup_pep), double(post[row.hypothesis]), row.run_q, row.global_q,
                  double(wi.posterior[row.hypothesis]), std::int64_t(cls.hypotheses.size()), std::int64_t(cls.ions.size()),
                  std::int64_t(used), sites});
      ++summary.rows;
    }
    out.close();

    // peptidoform_matrix
    std::vector<std::pair<std::string, T>> matrix_columns{{"peptidoform", T::UTF8}, {"charge", T::INT64}, {"global_q", T::FLOAT}};
    for (const auto& name : run_names) matrix_columns.emplace_back(name, T::FLOAT);
    TableOut mx(directory + "/peptidoform_matrix", matrix_columns, tsv, parquet);
    for (const auto& [key, cells] : matrix)
    {
      const double global_q = best_pep.at(key);
      if (!(global_q <= q)) continue;
      std::vector<Cell> row{std::string(key.first), static_cast<std::int64_t>(key.second), global_q};
      for (std::size_t r = 0; r < results.size(); ++r)
        row.push_back(r < cells.size() && cells[r].first <= 1.0 ? Cell(double(cells[r].second)) : Cell{});
      mx.append(row);
    }
    mx.close();

    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    say("IPF report: classes=" + std::to_string(classes.size()) + " transfer=" + (transfer ? "on" : "off") + " tolerance=" +
        number(summary.cross_run.tolerance) + " tolerance_values=" + std::to_string(summary.cross_run.tolerance_pairs) + " links=" +
        std::to_string(summary.cross_run.links) + " windows_with_transfer=" + std::to_string(summary.cross_run.windows_with_transfer) +
        " transferred_ions=" + std::to_string(summary.cross_run.transferred_ions) + " fit_site=" +
        std::to_string(summary.cross_run.fit_site) + " fit_null=" + std::to_string(summary.cross_run.fit_null) + " rows=" + std::to_string(summary.rows) +
        " run_ids=" + std::to_string(summary.run_ids) + " decoy_run_ids=" + std::to_string(summary.decoy_run_ids) +
        " global_ids=" + std::to_string(summary.global_ids) + " global_decoy_ids=" + std::to_string(summary.global_decoy_ids) +
        " seconds=" + number(secs));
    return summary;
  }
}
