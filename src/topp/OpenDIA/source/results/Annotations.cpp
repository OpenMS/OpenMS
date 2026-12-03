// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
#include <OpenMS/FORMAT/ArrowIOHelpers.h>
#include <OpenMS/FORMAT/SqliteConnector.h>
#include <library/Library.h>
#include <results/Annotations.h>
#include <set>
#include <stdexcept>

namespace OpenMS::OpenDIA
{
namespace
{
  void add(std::map<std::string, std::set<std::string>>& values, const std::string& id, const std::string& gene)
  {
    if (id.empty() || gene.empty() || gene == "NA") return;
    std::size_t begin = 0;
    while (begin < gene.size())
    {
      const auto end = gene.find(';', begin);
      const auto name = gene.substr(begin, end == std::string::npos ? end : end - begin);
      if (! name.empty() && name != "NA") values[id].insert(name);
      if (end == std::string::npos) break;
      begin = end + 1;
    }
  }
} // namespace

GeneAnnotations readGeneAnnotations(const std::string& path)
{
  std::map<std::string, std::set<std::string>> values;
  if (isParquetLibrary(path))
  {
    ArrowIOHelpers::ParquetColumnReader reader(path);
    const auto id_column = reader.fieldIndex("precursor_id");
    auto gene_column = reader.fieldIndex("gene_name");
    if (! gene_column) gene_column = reader.fieldIndex("genes");
    // Existing version-1 library caches did not retain genes. Do not invent an annotation.
    if (! id_column || ! gene_column) return {};
    for (const Size column : {*id_column, *gene_column})
      if (reader.fields()[column].type != ArrowIOHelpers::ParquetColumn::Type::UTF8)
        throw std::runtime_error("Library output annotation columns must be strings");
    // Read in batches, so the memory does not grow with the size of a row group. values merges across batches.
    constexpr Size batch_rows = 65536;
    for (Size group = 0; group < reader.rowGroups(); ++group)
    {
      reader.readRowGroup(group, {*id_column, *gene_column}, batch_rows, [&](std::vector<ArrowIOHelpers::ParquetColumnValues>& columns) {
        const auto& ids = columns[0];
        const auto& genes = columns[1];
        for (Size i = 0; i + 1 < ids.string_offsets.size(); ++i)
          if (! ids.isNull(i) && ! genes.isNull(i)) add(values, std::string(ids.string(i)), std::string(genes.string(i)));
      });
    }
  }
  else
  {
    SqliteConnector db(path, SqliteConnector::SqlOpenMode::READ_ONLY);
    // GENE and PEPTIDE_GENE_MAPPING in any letter case, as SQLite matches table names
    SqliteQuery tables(db, "SELECT COUNT(*) FROM sqlite_master WHERE type='table' AND name COLLATE NOCASE IN ('GENE','PEPTIDE_GENE_MAPPING')");
    if (! tables.next()) throw std::runtime_error("Cannot read library output annotations: no table count");
    if (tables.getInt64(0) != 2) return {};
    // Keep PQP PRECURSOR_ID, the producer key used by AnalysisLibrary. TRAML_ID is a
    // pairing alias and must not replace the output precursor identifier.
    SqliteQuery rows(db, "SELECT CAST(M.PRECURSOR_ID AS TEXT), G.GENE_NAME FROM PRECURSOR_PEPTIDE_MAPPING M "
                         "JOIN PEPTIDE_GENE_MAPPING P ON M.PEPTIDE_ID=P.PEPTIDE_ID JOIN GENE G ON P.GENE_ID=G.ID "
                         "ORDER BY M.PRECURSOR_ID, G.GENE_NAME");
    while (rows.next())
    {
      if (rows.isNull(0) || rows.isNull(1)) continue;
      add(values, std::string(rows.getText(0)), std::string(rows.getText(1)));
    }
  }
  GeneAnnotations result;
  for (const auto& [id, names] : values)
  {
    auto& text = result[id];
    for (const auto& name : names)
    {
      if (! text.empty()) text += ';';
      text += name;
    }
  }
  return result;
}
} // namespace OpenMS::OpenDIA
