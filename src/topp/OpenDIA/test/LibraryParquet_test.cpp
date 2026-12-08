// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
// OpenDIA Parquet library: PQP round trip, the automatic Parquet copy of a PQP (reuse, staleness, size threshold),
// precursors without fragments, repeated precursor IDs and rejected inputs. Writes only below argv[1].
#include <library/Library.h>
#include <library/openswath/OpenSwathFormats.h>

#include <OpenMS/ANALYSIS/OPENSWATH/OpenSwathLibraryIDNormalizer.h>
#include <OpenMS/ANALYSIS/OPENSWATH/TransitionPQPFile.h>
#include <OpenMS/ANALYSIS/OPENSWATH/TransitionTSVFile.h>
#include <OpenMS/CONCEPT/Exception.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_set>

using namespace OpenMS;
using namespace OpenMS::OpenDIA;
namespace fs = std::filesystem;

namespace
{
  void require(bool value, const std::string& message)
  {
    if (!value) throw std::runtime_error(message);
  }

  bool same(double a, double b) { return std::memcmp(&a, &b, sizeof(double)) == 0; }

  void requireEqual(const Library& a, const Library& b, const std::string& what)
  {
    require(a.transitions.size() == b.transitions.size(), what + ": transition count");
    require(a.compounds.size() == b.compounds.size(), what + ": compound count");
    require(a.traml_ids == b.traml_ids, what + ": TRAML_IDs");
    for (std::size_t i = 0; i < a.transitions.size(); ++i)
    {
      const auto& x = a.transitions[i];
      const auto& y = b.transitions[i];
      require(x.transition_name == y.transition_name && x.peptide_ref == y.peptide_ref && same(x.library_intensity, y.library_intensity) &&
                same(x.product_mz, y.product_mz) && same(x.precursor_mz, y.precursor_mz) && same(x.precursor_im, y.precursor_im) &&
                x.fragment_charge == y.fragment_charge && x.fragment_nr == y.fragment_nr && x.fragment_type == y.fragment_type &&
                x.decoy == y.decoy,
              what + ": transition " + std::to_string(i));
    }
    for (std::size_t i = 0; i < a.compounds.size(); ++i)
    {
      const auto& x = a.compounds[i];
      const auto& y = b.compounds[i];
      require(x.id == y.id && same(x.rt, y.rt) && same(x.drift_time, y.drift_time) && x.charge == y.charge && x.sequence == y.sequence &&
                x.protein_refs == y.protein_refs,
              what + ": compound " + std::to_string(i));
    }
  }

  template <typename Action> void rejects(Action action, const std::string& what)
  {
    bool rejected = false;
    try
    {
      action();
    }
    catch (const Exception::BaseException&)
    {
      rejected = true;
    }
    require(rejected, what + " was accepted");
  }

  /// Requires that @p action throws an add() precondition error (not only some other OpenMS exception).
  template <typename Action> void rejectsAdd(Action action, const std::string& what)
  {
    bool rejected = false;
    try
    {
      action();
    }
    catch (const Exception::Precondition&)
    {
      rejected = true;
    }
    require(rejected, what + " did not throw Exception::Precondition");
  }

  LibraryTransition fragment(const std::string& id, const std::string& precursor, double mz, double intensity, bool decoy = false)
  {
    LibraryTransition t;
    t.transition_name = id;
    t.peptide_ref = precursor;
    t.product_mz = mz;
    t.library_intensity = intensity;
    t.precursor_mz = 500.25;
    t.precursor_im = -1.0;
    t.fragment_type = "y";
    t.fragment_nr = 3;
    t.fragment_charge = 1;
    t.decoy = decoy;
    return t;
  }

  /// Two precursors with fragments (one decoy, two proteins, a NaN RT), one without fragments, a repeated PRECURSOR ID.
  Library synthetic()
  {
    Library lib;
    LibraryCompound a;
    a.id = "1";
    a.rt = 12.5;
    a.charge = 2;
    a.sequence = "PEPT(UniMod:21)IDE";
    a.protein_refs = {"P1", "P2"};
    LibraryCompound d;
    d.id = "2";
    d.rt = std::nan("");
    d.drift_time = 0.9;
    d.charge = 3;
    d.sequence = "EDITPEP";
    lib.compounds = {a, d};
    lib.transitions = {fragment("10", "1", 300.1, 5.0), fragment("11", "1", 400.2, 9.0), fragment("20", "2", 350.0, 1.0, true),
                       fragment("12", "1", 410.0, 9.0)};
    lib.transitions[2].precursor_im = 0.9;
    lib.transitions[2].fragment_type = "";
    lib.transitions[2].fragment_nr = -1;
    lib.traml_ids = {{"1", "pep_1"}, {"3", "pep_without_fragments"}, {"2", "DECOY_pep_1"}, {"1", "pep_1_again"}};
    return lib;
  }
}

int main(int argc, char** argv)
{
  if (argc < 3)
  {
    std::cerr << "usage: OpenDIALibraryParquet_test <scratch dir> <PQP fixture>\n";
    return 2;
  }
  const fs::path dir = fs::path(argv[1]) / "OpenDIALibraryParquet_test";
  fs::remove_all(dir);
  fs::create_directories(dir);

  // Synthetic library: everything survives, including precursors without fragments and a repeated precursor ID.
  {
    const Library lib = synthetic();
    const std::string path = (dir / "synthetic.parquet").string();
    writeParquetLibrary(lib, path, {{"note", "synthetic"}});
    require(fs::exists(path), "synthetic library not written");
    require(isParquetLibrary(path) && isParquetLibrary("X.PARQUET") && !isParquetLibrary("x.pqp"), "isParquetLibrary");
    for (const auto& entry : fs::directory_iterator(dir)) require(entry.path().extension() != ".tmp", "temporary file left behind");
    const Library back = readParquetLibrary(path);
    requireEqual(lib, back, "synthetic");
    // The TRAML map keeps the first entry of a repeated precursor ID, like readPrecursorTraMLIDs.
    const auto map = traMLIDMap(back.traml_ids);
    require(map.size() == 3 && map.at("1") == "pep_1" && map.at("3") == "pep_without_fragments", "TRAML map");
    const auto metadata = readParquetLibraryMetadata(path);
    require(metadata.at("note") == "synthetic" && metadata.at("opendia.library.schema_version") == "1" &&
              metadata.at("opendia.library.fragments") == "4",
            "metadata");
    require(readParquetLibraryMetadata((dir / "missing.parquet").string()).empty(), "metadata of a missing file");
    // readAnyLibrary reads a .parquet directly.
    requireEqual(lib, readAnyLibrary(path), "readAnyLibrary(.parquet)");
  }

  // An empty library is a typed file of 0 rows, from writeParquetLibrary and from a streaming writer without add().
  {
    const std::string path = (dir / "empty.parquet").string();
    writeParquetLibrary(Library{}, path);
    requireEqual(Library{}, readParquetLibrary(path), "empty library");
    require(readParquetLibraryMetadata(path).at("opendia.library.schema_version") == "1", "empty library metadata");
    const std::string streamed = (dir / "empty_streamed.parquet").string();
    ParquetLibraryWriter writer(streamed);
    writer.close();
    requireEqual(Library{}, readParquetLibrary(streamed), "empty streamed library");
  }

  // A missing library is FileNotReadable. A writer rejects add() after close().
  {
    bool not_readable = false;
    try
    {
      readParquetLibrary((dir / "missing.parquet").string());
    }
    catch (const Exception::FileNotReadable&)
    {
      not_readable = true;
    }
    require(not_readable, "missing library not FileNotReadable");
    ParquetLibraryWriter writer((dir / "closed.parquet").string());
    writer.close();
    const auto precursor = ParquetLibraryWriter::Precursor{};
    rejectsAdd([&] { writer.add(precursor, {ParquetLibraryWriter::Fragment{}}); }, "library add() after close()");
    FragmentStoreWriter store((dir / "closed_store.parquet").string());
    store.close();
    rejectsAdd([&] { store.add(StoredFragment{}); }, "store add() after close()");
    require(store.fragments() == 0, "store counted a fragment after close()");
  }

  // An empty fragment store whose rename failed (the destination is a directory) is published by a second close().
  {
    const fs::path path = dir / "retry_store.parquet";
    fs::create_directories(path / "blocker");
    FragmentStoreWriter store(path.string());
    bool rename_failed = false;
    try
    {
      store.close();
    }
    catch (const fs::filesystem_error&)
    {
      rename_failed = true;
    }
    require(rename_failed, "close() onto a directory was accepted");
    rejectsAdd([&] { store.add(StoredFragment{}); }, "store add() after a failed rename");
    require(store.fragments() == 0, "store counted a fragment after a failed rename");
    fs::remove_all(path);
    store.close();
    std::size_t visited = 0;
    visitFragmentStore(path.string(), [&](const StoredFragment&) { ++visited; });
    require(fs::is_regular_file(path) && visited == 0, "empty store not published by the second close()");
  }

  // An empty library whose rename failed is published by a second close(), and add() between them is rejected.
  {
    const fs::path path = dir / "retry_library.parquet";
    fs::create_directories(path / "blocker");
    ParquetLibraryWriter writer(path.string());
    bool rename_failed = false;
    try
    {
      writer.close();
    }
    catch (const fs::filesystem_error&)
    {
      rename_failed = true;
    }
    require(rename_failed, "library close() onto a directory was accepted");
    const auto precursor = ParquetLibraryWriter::Precursor{};
    rejectsAdd([&] { writer.add(precursor, {ParquetLibraryWriter::Fragment{}}); }, "library add() after a failed rename");
    fs::remove_all(path);
    writer.close();
    requireEqual(Library{}, readParquetLibrary(path.string()), "empty library not published by the second close()");
  }

  // A row group is read in batches of 65536 rows: precursors and their protein lists across a batch boundary.
  {
    Library lib;
    for (int p = 0; p < 7000; ++p)
    {
      LibraryCompound c;
      c.id = std::to_string(p);
      c.rt = p;
      c.charge = 2 + p % 3;
      c.sequence = "PEPTIDE" + std::to_string(p);
      c.protein_refs = {"P" + std::to_string(p), "Q" + std::to_string(p / 7)};
      lib.compounds.push_back(c);
      lib.traml_ids.emplace_back(c.id, "pep_" + c.id);
      for (int k = 0; k < 10; ++k) lib.transitions.push_back(fragment(c.id + "_" + std::to_string(k), c.id, 200.0 + k + p * 1e-3, 1.0 + k));
    }
    const std::string path = (dir / "batches.parquet").string();
    writeParquetLibrary(lib, path);
    requireEqual(lib, readParquetLibrary(path), "library of more than one read batch");
  }

  // Rejected inputs: a fragment of an unknown precursor, a non-OpenDIA Parquet file, a non-Parquet file.
  {
    Library bad = synthetic();
    bad.transitions[0].peptide_ref = "unknown";
    const std::string path = (dir / "bad.parquet").string();
    rejects([&] { writeParquetLibrary(bad, path); }, "fragment of an unknown precursor");
    require(!fs::exists(path), "rejected library was written");
    const std::string text = (dir / "text.parquet").string();
    std::ofstream(text) << "not parquet";
    rejects([&] { readParquetLibrary(text); }, "a text file");
  }

  // PQP fixture: the Parquet copy holds exactly what the PQP reader returns.
  const fs::path pqp = dir / "library.pqp";
  fs::copy_file(argv[2], pqp);
  const Library reference = readLibrary(pqp.string());
  require(!reference.transitions.empty(), "empty fixture");
  {
    const auto map = readPrecursorTraMLIDs(pqp.string());
    const auto rebuilt = traMLIDMap(reference.traml_ids);
    require(map == rebuilt, "TRAML map differs from readPrecursorTraMLIDs");
    auto a = map.begin();
    auto b = rebuilt.begin();
    for (; a != map.end(); ++a, ++b) require(a->first == b->first, "TRAML map iteration order differs");
  }
  const std::string cache = parquetCachePath(pqp.string());
  require(cache == (dir / "library.opendia.parquet").string(), "cache path");

  // Below the size threshold nothing is written.
  std::vector<std::string> log;
  const auto record = [&](const std::string& line) { log.push_back(line); };
  requireEqual(reference, readAnyLibrary(pqp.string(), record), "small PQP");
  require(!fs::exists(cache), "Parquet copy of a small library written");

  // First read writes the copy, second read uses it.
  log.clear();
  requireEqual(reference, readAnyLibrary(pqp.string(), record, 0), "PQP, writing the copy");
  require(fs::exists(cache) && log.size() == 1 && log[0].find("wrote Parquet copy") != std::string::npos, "copy not written");
  requireEqual(reference, readParquetLibrary(cache), "Parquet copy");
  const auto written = fs::last_write_time(cache);
  log.clear();
  requireEqual(reference, readAnyLibrary(pqp.string(), record, 0), "PQP, reusing the copy");
  require(log.size() == 1 && log[0].find("reading " + cache) != std::string::npos && fs::last_write_time(cache) == written, "copy not reused");

  // A changed PQP (new modification time) makes the copy stale: it is rewritten.
  fs::last_write_time(pqp, fs::last_write_time(pqp) + std::chrono::seconds(5));
  log.clear();
  requireEqual(reference, readAnyLibrary(pqp.string(), record, 0), "touched PQP");
  require(log.size() == 1 && log[0].find("wrote Parquet copy") != std::string::npos, "stale copy reused");

  // A damaged copy is ignored and replaced.
  std::ofstream(cache, std::ios::trunc) << "damaged";
  log.clear();
  requireEqual(reference, readAnyLibrary(pqp.string(), record, 0), "damaged copy");
  require(log.size() == 1 && log[0].find("wrote Parquet copy") != std::string::npos, "damaged copy not replaced");
  requireEqual(reference, readParquetLibrary(cache), "replaced copy");

  // An OpenSWATH TSV (the fixture as TargetedFileConverter writes it, rows reversed) reads into the Library of the PQP
  // that TargetedFileConverter writes from that TSV, and survives the Parquet copy the command line writes.
  {
    const fs::path tsv = dir / "library_tsv.tsv";
    {
      OpenSwath::LightTargetedExperiment exp;
      TransitionPQPFile().convertPQPToTargetedExperiment(pqp.string().c_str(), exp, true);
      TransitionTSVFile().convertLightTargetedExperimentToTSV(tsv.string().c_str(), exp);
      std::ifstream in(tsv);
      std::vector<std::string> rows;
      for (std::string row; std::getline(in, row);) rows.push_back(row);
      in.close();
      std::reverse(rows.begin() + 1, rows.end());
      std::ofstream out(tsv, std::ios::trunc);
      for (const auto& row : rows) out << row << '\n';
    }
    const fs::path from_tsv = dir / "library_from_tsv.pqp";
    {
      OpenSwath::LightTargetedExperiment exp;
      TransitionTSVFile().convertTSVToTargetedExperiment(tsv.string().c_str(), FileTypes::TSV, exp);
      const auto source_ids = OpenSwathLibraryIDNormalizer::normalizeSourceIDs(exp);
      TransitionPQPFile().convertLightTargetedExperimentToPQP(from_tsv.string().c_str(), exp, &source_ids);
    }
    const Library expected = readLibrary(from_tsv.string());
    require(expected.transitions.size() == reference.transitions.size(), "TSV round trip keeps the fragments");
    const Library from_text = readTSVLibrary(tsv.string());
    requireEqual(expected, from_text, "TSV");
    // Above the ORDER BY limit: TRANSITION.ID order (as SQLite returns a TargetedFileConverter PQP), the same content.
    {
      const Library large = readTSVLibrary(tsv.string(), 0);
      const auto by_id = [](const LibraryTransition& a, const LibraryTransition& b) { return std::stoll(a.transition_name) < std::stoll(b.transition_name); };
      require(std::is_sorted(large.transitions.begin(), large.transitions.end(), by_id), "TSV above the limit in TRANSITION.ID order");
      Library sorted = from_text;
      std::stable_sort(sorted.transitions.begin(), sorted.transitions.end(), by_id);
      require(sorted.transitions.size() == large.transitions.size(), "TSV above the limit keeps the fragments");
      for (std::size_t i = 0; i < sorted.transitions.size(); ++i)
      {
        const auto& a = sorted.transitions[i];
        const auto& b = large.transitions[i];
        require(a.transition_name == b.transition_name && a.peptide_ref == b.peptide_ref && a.product_mz == b.product_mz &&
                  a.library_intensity == b.library_intensity && a.decoy == b.decoy, "TSV above the limit content");
      }
      require(large.compounds.size() == from_text.compounds.size() && large.traml_ids == from_text.traml_ids, "TSV above the limit compounds");
    }
    // The command line's Parquet copy: the copy contract of the PQP.
    const fs::path out = dir / "out";
    fs::create_directories(out);
    const std::string copy = tsv.string() + ".opendia.parquet";
    log.clear();
    require(tsvParquetLibrary(tsv.string(), out.string(), record) == copy && log.size() == 1 && log[0].find("wrote Parquet copy") != std::string::npos,
            "TSV copy not written");
    requireEqual(expected, readParquetLibrary(copy), "Parquet copy of the TSV");
    const auto written = fs::last_write_time(copy);
    log.clear();
    require(tsvParquetLibrary(tsv.string(), out.string(), record) == copy && log.size() == 1 && log[0].find("reading " + copy) != std::string::npos &&
              fs::last_write_time(copy) == written,
            "TSV copy not reused");
    // A different TSV with an older modification time (cp -p, rsync -t): the copy is rewritten from it.
    const fs::path other = dir / "other.tsv";
    {
      std::ifstream in(tsv);
      std::ofstream half(other, std::ios::trunc);
      std::vector<std::string> rows;
      for (std::string row; std::getline(in, row);) rows.push_back(row);
      for (std::size_t i = 0; i <= rows.size() / 2; ++i) half << rows[i] << '\n';
    }
    fs::rename(other, tsv);
    fs::last_write_time(tsv, written - std::chrono::hours(1));
    const Library smaller = readTSVLibrary(tsv.string());
    require(smaller.transitions.size() < expected.transitions.size(), "different TSV");
    log.clear();
    require(tsvParquetLibrary(tsv.string(), out.string(), record) == copy && log.size() == 1 && log[0].find("wrote Parquet copy") != std::string::npos,
            "older replaced TSV reused the copy");
    requireEqual(smaller, readParquetLibrary(copy), "copy of the replaced TSV");
    // A damaged copy is replaced.
    std::ofstream(copy, std::ios::trunc) << "damaged";
    log.clear();
    require(tsvParquetLibrary(tsv.string(), out.string(), record) == copy && log.size() == 1 && log[0].find("wrote Parquet copy") != std::string::npos,
            "damaged TSV copy not replaced");
    requireEqual(smaller, readParquetLibrary(copy), "replaced TSV copy");
    // A read-only directory: the copy goes to the fallback directory and is reused from there.
    const fs::path locked = dir / "locked_tsv";
    fs::create_directories(locked);
    fs::copy_file(tsv, locked / "library.tsv");
    fs::permissions(locked, fs::perms::owner_read | fs::perms::owner_exec);
    if (!std::ofstream((locked / "probe").string()).good())
    {
      const std::string fallback = (out / "library.tsv.opendia.parquet").string();
      log.clear();
      require(tsvParquetLibrary((locked / "library.tsv").string(), out.string(), record) == fallback && fs::exists(fallback) &&
                !fs::exists(locked / "library.tsv.opendia.parquet"),
              "TSV copy not in the fallback directory");
      require(log.size() == 2 && log[0].find("no Parquet copy written") != std::string::npos, "read-only TSV directory not reported");
      requireEqual(smaller, readParquetLibrary(fallback), "fallback TSV copy");
      log.clear();
      require(tsvParquetLibrary((locked / "library.tsv").string(), out.string(), record) == fallback && log.size() == 1 &&
                log[0].find("reading " + fallback) != std::string::npos,
              "fallback TSV copy not reused");
    }
    fs::permissions(locked, fs::perms::owner_all);
  }

  // The PQP boundary of -library:decoys predict: targets only (canonical IDs), and a round trip through writePQPAssays.
  {
    // The fixture has no decoys: mark the transitions of the first precursor as decoy.
    const fs::path with_decoys = dir / "with_decoys.pqp";
    {
      OpenSwath::LightTargetedExperiment exp;
      TransitionPQPFile().convertPQPToTargetedExperiment(pqp.string().c_str(), exp);
      for (auto& t : exp.transitions)
      {
        if (t.peptide_ref == exp.compounds.front().id) t.setDecoy(true);
      }
      TransitionPQPFile().convertLightTargetedExperimentToPQP(with_decoys.string().c_str(), exp);
    }
    const auto targets = readPQPTargets(with_decoys.string(), (dir / "targets_scratch.pqp").string());
    OpenSwath::LightTargetedExperiment oracle;
    TransitionPQPFile().convertPQPToTargetedExperiment(with_decoys.string().c_str(), oracle);
    std::unordered_set<std::string> decoy_ids;
    for (const auto& t : oracle.transitions)
    {
      if (t.getDecoy()) decoy_ids.insert(t.peptide_ref);
    }
    const auto oracle_targets = static_cast<std::size_t>(
      std::count_if(oracle.compounds.begin(), oracle.compounds.end(), [&](const auto& c) { return !decoy_ids.contains(c.id); }));
    require(targets.decoys_dropped == decoy_ids.size() && !decoy_ids.empty() && targets.target_precursors == oracle_targets &&
              targets.assays.compounds.size() == oracle_targets,
            "PQP targets");
    require(std::none_of(targets.assays.transitions.begin(), targets.assays.transitions.end(), [](const auto& t) { return t.decoy; }),
            "PQP targets hold decoys");
    const std::size_t transitions = targets.assays.transitions.size();
    const std::size_t compounds = targets.assays.compounds.size();
    auto assays = targets.assays;
    writePQPAssays(std::move(assays), (dir / "targets_written.pqp").string());
    const auto again = readPQPTargets((dir / "targets_written.pqp").string(), (dir / "targets_scratch2.pqp").string());
    require(again.decoys_dropped == 0 && again.assays.compounds.size() == compounds && again.assays.transitions.size() == transitions,
            "writePQPAssays round trip");
  }

  // An unwritable directory: the PQP is read, no copy is made.
  {
    const fs::path locked = dir / "locked";
    fs::create_directories(locked);
    fs::copy_file(pqp, locked / "library.pqp");
    fs::permissions(locked, fs::perms::owner_read | fs::perms::owner_exec);
    const bool writable = std::ofstream((locked / "probe").string()).good();
    if (!writable)
    {
      log.clear();
      requireEqual(reference, readAnyLibrary((locked / "library.pqp").string(), record, 0), "read-only directory");
      require(log.size() == 1 && log[0].find("no Parquet copy written") != std::string::npos, "read-only directory not reported");
      require(!fs::exists(locked / "library.opendia.parquet"), "copy in a read-only directory");
    }
    fs::permissions(locked, fs::perms::owner_all);
  }

  fs::remove_all(dir);
  std::cout << "OpenDIALibraryParquet_test passed\n";
  return 0;
}
