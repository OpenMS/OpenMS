// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
// writePeptidoforms: run and global q-values on a hand-computed case, matrix rows (global q) and cells (run q), a
// missing cell in the first matrix row (TSV empty, Parquet null), decoy placements at the global level, and tables of
// more than 65,536 rows in each format. Windows are not measured, so they keep the posteriors set here. Writes only
// below argv[1].
#include <ipf/Report.h>

#include <OpenMS/FORMAT/ArrowIOHelpers.h>

#include <cmath>
#include <deque>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace OpenMS::OpenDIA;
using namespace OpenMS::OpenDIA::IPF;
namespace fs = std::filesystem;

namespace
{
  void require(bool condition, const std::string& message)
  {
    if (!condition)
    {
      std::cerr << "OpenDIAIPFReport_test failed: " << message << '\n';
      throw std::runtime_error(message);
    }
  }

  std::vector<std::vector<std::string>> readTSV(const fs::path& path)
  {
    std::vector<std::vector<std::string>> rows;
    std::ifstream in(path);
    for (std::string line; std::getline(in, line);)
    {
      std::vector<std::string> cells;
      std::stringstream s(line);
      for (std::string cell; std::getline(s, cell, '\t');) cells.push_back(cell);
      if (!line.empty() && line.back() == '\t') cells.emplace_back();
      rows.push_back(cells);
    }
    return rows;
  }

  std::size_t column(const std::vector<std::string>& header, const std::string& name)
  {
    for (std::size_t i = 0; i < header.size(); ++i)
      if (header[i] == name) return i;
    throw std::runtime_error("missing column " + name);
  }

  /// One Parquet column as (null, value) per row.
  std::vector<std::pair<bool, double>> parquetColumn(const fs::path& path, const std::string& name)
  {
    const OpenMS::ArrowIOHelpers::ParquetColumnReader reader(path.string());
    const auto index = reader.fieldIndex(name);
    require(index.has_value(), "Parquet column " + name);
    std::vector<std::pair<bool, double>> out;
    for (std::size_t group = 0; group < reader.rowGroups(); ++group)
    {
      const auto c = reader.readRowGroup(group, {*index})[0];
      for (std::size_t row = 0; row < c.double_values.size(); ++row) out.emplace_back(c.isNull(row), c.double_values[row]);
    }
    return out;
  }

  struct Experiment
  {
    AnalysisLibrary library;
    std::vector<RunResult> results;
    PeptidoformEnumerator enumerator;
    std::deque<std::string> ids;       // the strings that AnalysisLibrary::Precursor::id views
    std::vector<IsomerClass> classes;  // per precursor

    explicit Experiment(const PeptidoformOptions& options, std::size_t runs) : enumerator(options)
    {
      results.resize(runs);
      for (std::size_t r = 0; r < runs; ++r) results[r].run = "run" + std::to_string(r) + ".mzML";
    }

    std::uint32_t precursor(const std::string& sequence, int charge)
    {
      ids.push_back("p" + std::to_string(library.precursors.size()));
      AnalysisLibrary::Precursor p;
      p.id = ids.back();
      p.sequence = sequence;
      p.charge = charge;
      library.precursors.push_back(p);
      classes.push_back(enumerator.build(sequence, charge));
      return static_cast<std::uint32_t>(library.precursors.size() - 1);
    }

    /// A window of @p precursor in @p run whose hypothesis with sequence @p sequence has PEP @p pep (the other
    /// hypotheses share the rest, h0 gets nothing).
    void window(std::size_t run, std::uint32_t precursor, const std::string& sequence, double pep, double area)
    {
      RunResult& result = results[run];
      const IsomerClass& cls = classes[precursor];
      std::uint32_t class_index = 0;
      while (class_index < result.ipf.class_keys.size() && result.ipf.class_keys[class_index] != cls.key) ++class_index;
      if (class_index == result.ipf.class_keys.size())
      {
        result.ipf.class_keys.push_back(cls.key);
        result.ipf.class_precursor.push_back(precursor);
      }
      RunWindow rw;
      rw.precursor = precursor;
      rw.peak.rt_apex = 100.0;
      rw.peak.area = area;
      result.windows.push_back(rw);
      WindowInference wi;
      wi.precursor = precursor;
      wi.window = static_cast<std::uint32_t>(result.windows.size() - 1);
      wi.isomer_class = class_index;
      wi.peakgroup_pep = 0.0f;
      wi.ion_pep.assign(cls.ions.size(), 1.0f);
      wi.posterior.assign(cls.hypotheses.size() + 1, 0.0f);
      std::size_t h = 0;
      while (h < cls.hypotheses.size() && cls.hypotheses[h].sequence != sequence) ++h;
      require(h < cls.hypotheses.size(), "no hypothesis " + sequence);
      const auto others = static_cast<float>(pep / static_cast<double>(cls.hypotheses.size() - 1));
      for (std::size_t k = 0; k < cls.hypotheses.size(); ++k) wi.posterior[k] = k == h ? static_cast<float>(1.0 - pep) : others;
      result.ipf.windows.push_back(wi);
    }
  };
}

int main(int argc, char** argv)
{
  if (argc < 2)
  {
    std::cerr << "usage: OpenDIAIPFReport_test <scratch dir>\n";
    return 2;
  }
  const fs::path dir = fs::path(argv[1]) / "OpenDIAIPFReport_test";
  fs::remove_all(dir);
  fs::create_directories(dir);
  const auto quiet = [](const std::string&) {};
  try
  {
    Options options;
    options.propagate = false;

    // Hand-computed q-values. Run 0: A PEP 0.001, X PEP 0.02. Run 1: B PEP 0.001, X PEP 0.02. Run q of X:
    // (0.001 + 0.02) / 2 = 0.0105 in both runs. Global q of X (best PEP per peptidoform): (0.001 + 0.001 + 0.02) / 3 =
    // 0.00733. At q 0.01 X passes globally but in no run: counted in global_ids, no matrix row. B (first matrix row)
    // has no cell in run 0.
    {
      Experiment e(options.peptidoforms, 2);
      const std::string A = "PEPS(UniMod:21)TIDEK", X = "LLS(UniMod:21)TPEK", B = "GGS(UniMod:21)TPEK";
      const auto pa = e.precursor(A, 2), px = e.precursor(X, 2), pb = e.precursor(B, 2);
      e.window(0, pa, A, 0.001, 1000.0);
      e.window(0, px, X, 0.02, 2000.0);
      e.window(1, pb, B, 0.001, 3000.0);
      e.window(1, px, X, 0.02, 4000.0);
      const fs::path out = dir / "q";
      fs::create_directories(out);
      const ReportSummary summary = writePeptidoforms(out.string(), e.library, e.results, options, 0.01, "both", quiet);
      require(summary.global_ids == 3 && summary.global_decoy_ids == 0, "global ids count X: " + std::to_string(summary.global_ids));
      require(summary.run_ids == 2 && summary.decoy_run_ids == 0, "run ids");
      const auto rows = readTSV(out / "peptidoforms.tsv");
      require(rows.size() == 5, "four peptidoform rows (PEP <= 0.4)");
      const std::size_t pf = column(rows[0], "peptidoform"), rq = column(rows[0], "run_q"), gq = column(rows[0], "global_q");
      std::map<std::string, std::pair<double, double>> q;
      for (std::size_t i = 1; i < rows.size(); ++i) q[rows[i][pf] + "@" + rows[i][0]] = {std::stod(rows[i][rq]), std::stod(rows[i][gq])};
      require(std::abs(q.at(X + "@run0").first - 0.0105) < 1e-6 && std::abs(q.at(X + "@run1").first - 0.0105) < 1e-6, "run q of X");
      require(std::abs(q.at(X + "@run0").second - 0.022 / 3.0) < 1e-6, "global q of X");
      require(std::abs(q.at(A + "@run0").first - 0.001) < 1e-6 && std::abs(q.at(B + "@run1").second - 0.001) < 1e-6, "q of A and B");
      const auto matrix = readTSV(out / "peptidoform_matrix.tsv");
      require(matrix.size() == 3 && matrix[1][0] == B && matrix[2][0] == A, "matrix rows: B and A, not X");
      const std::size_t run0 = column(matrix[0], "run0"), run1 = column(matrix[0], "run1");
      require(matrix[1][run0].empty() && std::stod(matrix[1][run1]) == 3000.0, "B: no cell in run 0 (TSV)");
      const auto cells = parquetColumn(out / "peptidoform_matrix.parquet", "run0");
      require(cells.size() == 2 && cells[0].first && !cells[1].first && cells[1].second == 1000.0, "first matrix row: Parquet null");
    }

    // Decoy placements (-ipf:decoy_residues A) count at the global level.
    {
      Options decoy = options;
      decoy.peptidoforms.decoy_residues = "A";
      Experiment e(decoy.peptidoforms, 1);
      const std::string T = "PAS(UniMod:21)GK";
      const auto p = e.precursor(T, 2);
      const IsomerClass cls = e.enumerator.build(T, 2);
      std::string decoy_sequence;
      for (const auto& h : cls.hypotheses)
        if (h.decoy) decoy_sequence = h.sequence;
      require(!decoy_sequence.empty(), "a decoy placement");
      e.window(0, p, decoy_sequence, 0.001, 10.0);
      const fs::path out = dir / "decoy";
      fs::create_directories(out);
      const ReportSummary summary = writePeptidoforms(out.string(), e.library, e.results, decoy, 0.01, "tsv", quiet);
      require(summary.global_decoy_ids == 1 && summary.global_ids == 0 && summary.decoy_run_ids == 1, "decoy at the global level");
    }

    // More than 65,536 rows in every format.
    for (const std::string format : {"tsv", "parquet", "both"})
    {
      Experiment e(options.peptidoforms, 1);
      const std::string A = "PEPS(UniMod:21)TIDEK";
      const auto p = e.precursor(A, 2);
      const std::size_t n = 70000;
      for (std::size_t i = 0; i < n; ++i) e.window(0, p, A, 0.01, static_cast<double>(i));
      const fs::path out = dir / ("large_" + format);
      fs::create_directories(out);
      const ReportSummary summary = writePeptidoforms(out.string(), e.library, e.results, options, 0.01, format, quiet);
      require(summary.rows == n, "rows " + format);
      if (format != "parquet") require(readTSV(out / "peptidoforms.tsv").size() == n + 1, "TSV rows " + format);
      else require(!fs::exists(out / "peptidoforms.tsv"), "no TSV in parquet format");
      if (format != "tsv") require(parquetColumn(out / "peptidoforms.parquet", "area").size() == n, "Parquet rows " + format);
      else require(!fs::exists(out / "peptidoforms.parquet"), "no Parquet in tsv format");
    }
  }
  catch (const std::exception& e)
  {
    std::cerr << "FAILED: " << e.what() << '\n';
    return 1;
  }
  fs::remove_all(dir);
  std::cout << "OpenDIAIPFReport_test passed\n";
  return 0;
}
