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
#include <limits>
#include <random>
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
    if (!value)
    {
      std::cerr << "OpenDIALibraryParquet_test failed: " << message << '\n';
      throw std::runtime_error(message);
    }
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

  /**
    Write @p tsv from the PQP @p fixture with the cases where a TSV and its PQP differ, check that readTSVLibrary gives
    readLibrary of the PQP that TargetedFileConverter writes from @p tsv (below and above the ORDER BY limit), and
    return that Library. The cases: shuffled rows, an IPF decoy identifying row (non-detecting) as the first row of a
    target precursor, another precursor m/z and neutral-loss types on later rows, a precursor without library RT. With
    peptides also: one peptide (modified sequence) on two precursors with other proteins, a peptide without proteins.
  */
  Library tsvParity(const fs::path& fixture, const fs::path& tsv)
  {
    std::size_t fixture_precursors = 0;
    bool peptides = false;
    {
      OpenSwath::LightTargetedExperiment exp;
      TransitionPQPFile().convertPQPToTargetedExperiment(fixture.string().c_str(), exp, true);
      auto& c = exp.compounds;
      require(c.size() >= 4, "fixture too small for the TSV cases");
      fixture_precursors = c.size();
      peptides = c.front().isPeptide();
      std::mt19937 random(11079);
      std::shuffle(exp.transitions.begin(), exp.transitions.end(), random);
      const auto rows = [&](const std::string& id) {
        std::vector<OpenSwath::LightTransition*> out;
        for (auto& t : exp.transitions)
        {
          if (t.peptide_ref == id) out.push_back(&t);
        }
        return out;
      };
      // Later detecting rows of a precursor: another precursor m/z, neutral-loss types.
      const auto detecting = [&](const std::string& id) {
        auto out = rows(id);
        std::erase_if(out, [](const auto* t) { return !t->isDetectingTransition(); });
        return out;
      };
      const auto changed = std::find_if(c.begin(), c.end(), [&](const auto& x) { return detecting(x.id).size() >= 3; });
      require(changed != c.end(), "fixture precursor with fewer than three detecting rows");
      const auto later = detecting(changed->id);
      later[1]->precursor_mz += 0.001;
      later[1]->setFragmentType("b-H2O");
      later[2]->setFragmentType("y-NH3");
      // Missing values the PQP stores as NULL: a library intensity and a drift time.
      later[0]->library_intensity = std::numeric_limits<double>::quiet_NaN();
      changed->drift_time = std::numeric_limits<double>::quiet_NaN();
      // IPF: a non-detecting decoy row as the first row of a target precursor.
      auto ipf = *rows(c[0].id).front();
      ipf.transition_name = "ipf_decoy_row";
      ipf.product_mz += 1.0;
      ipf.setDecoy(true);
      ipf.setDetectingTransition(false);
      ipf.setIdentifyingTransition(true);
      exp.transitions.insert(exp.transitions.begin(), ipf);
      c[1].rt = std::numeric_limits<double>::quiet_NaN();
      if (peptides)
      {
        require(exp.proteins.size() >= 2, "peptide fixture with fewer than two proteins");
        const auto count = [&](const std::string& sequence) {
          return std::count_if(c.begin(), c.end(), [&](const auto& x) { return x.sequence == sequence; });
        };
        // Precursor 2 joins the peptide of precursor 3, with another protein.
        require(c[2].sequence != c[3].sequence, "fixture precursors 2 and 3 share the peptide");
        c[2].sequence = c[3].sequence;
        c[2].protein_refs = {exp.proteins[1].id};
        c[3].protein_refs = {exp.proteins[0].id};
        // A peptide on one precursor without proteins: it is dropped.
        const auto lone = std::find_if(c.begin() + 4, c.end(), [&](const auto& x) { return count(x.sequence) == 1; });
        require(lone != c.end(), "fixture without a peptide on one precursor");
        lone->protein_refs.clear();
      }
      TransitionTSVFile().convertLightTargetedExperimentToTSV(tsv.string().c_str(), exp);
    }
    const fs::path from_tsv = tsv.string() + ".pqp";
    std::size_t detecting = 0;
    {
      OpenSwath::LightTargetedExperiment exp;
      TransitionTSVFile().convertTSVToTargetedExperiment(tsv.string().c_str(), FileTypes::TSV, exp);
      require(std::any_of(exp.transitions.begin(), exp.transitions.end(), [](const auto& t) { return t.getFragmentType().size() > 1; }),
              "neutral-loss type not in the TSV");
      require(std::any_of(exp.transitions.begin(), exp.transitions.end(), [](const auto& t) { return std::isnan(t.library_intensity); }) &&
                std::any_of(exp.compounds.begin(), exp.compounds.end(), [](const auto& c) { return std::isnan(c.drift_time); }),
              "NaN library intensity or drift time not in the TSV");
      detecting = static_cast<std::size_t>(std::count_if(exp.transitions.begin(), exp.transitions.end(), [](const auto& t) { return t.isDetectingTransition(); }));
      const auto source_ids = OpenSwathLibraryIDNormalizer::normalizeSourceIDs(exp);
      TransitionPQPFile().convertLightTargetedExperimentToPQP(from_tsv.string().c_str(), exp, &source_ids);
    }
    const Library expected = readLibrary(from_tsv.string());
    require(expected.compounds.size() + (peptides ? 1 : 0) == fixture_precursors, tsv.string() + ": precursor count");
    require(std::none_of(expected.transitions.begin(), expected.transitions.end(), [](const auto& t) { return t.decoy; }),
            tsv.string() + ": IPF decoy row makes a target a decoy");
    require(std::any_of(expected.compounds.begin(), expected.compounds.end(), [](const auto& x) { return std::isnan(x.rt); }),
            tsv.string() + ": no precursor without library RT");
    requireEqual(expected, readTSVLibrary(tsv.string()), tsv.string());
    requireEqual(readLibrary(from_tsv.string(), 0), readTSVLibrary(tsv.string(), 0), tsv.string() + " above the limit");
    // The limit counts every detecting transition, also those of the peptide without proteins (dropped from the rows).
    requireEqual(readLibrary(from_tsv.string(), detecting - 1), readTSVLibrary(tsv.string(), detecting - 1),
                 tsv.string() + " just above the limit");
    if (peptides) require(expected.transitions.size() < detecting, tsv.string() + ": no detecting rows dropped");
    return expected;
  }
}

int main(int argc, char** argv)
{
  if (argc < 4)
  {
    std::cerr << "usage: OpenDIALibraryParquet_test <scratch dir> <PQP fixture> <IPF peptide PQP fixture>\n";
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
    writer.close(); // no effect: the file is complete and has its name
    requireEqual(Library{}, readParquetLibrary((dir / "closed.parquet").string()), "library changed by a second close()");
    const auto precursor = ParquetLibraryWriter::Precursor{};
    rejectsAdd([&] { writer.add(precursor, {ParquetLibraryWriter::Fragment{}}); }, "library add() after close()");
    FragmentStoreWriter store((dir / "closed_store.parquet").string());
    store.close();
    store.close(); // no effect
    require(fs::is_regular_file(dir / "closed_store.parquet"), "store lost by a second close()");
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

  // An OpenSWATH TSV reads into the Library of the PQP that TargetedFileConverter writes from that TSV, below and above
  // the ORDER BY limit (compound fixture and IPF peptide fixture), and survives the Parquet copy the command line writes.
  tsvParity(pqp, dir / "compounds.tsv");
  {
    const fs::path tsv = dir / "library_tsv.tsv";
    const Library expected = tsvParity(argv[3], tsv);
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
      log.clear();
      const std::string fallback = tsvParquetLibrary((locked / "library.tsv").string(), out.string(), record);
      const std::string name = fs::path(fallback).filename().string();
      require(fs::path(fallback).parent_path() == out && name.starts_with("tsv.") && name.ends_with(".opendia.parquet") &&
                fs::exists(fallback) && !fs::exists(locked / "library.tsv.opendia.parquet"),
              "TSV copy not in the fallback directory");
      require(log.size() == 2 && log[0].find("no Parquet copy written") != std::string::npos, "read-only TSV directory not reported");
      requireEqual(smaller, readParquetLibrary(fallback), "fallback TSV copy");
      log.clear();
      require(tsvParquetLibrary((locked / "library.tsv").string(), out.string(), record) == fallback && log.size() == 1 &&
                log[0].find("reading " + fallback) != std::string::npos,
              "fallback TSV copy not reused");
      // A TSV with the same file name, size and modification time in another read-only directory gets its own fallback
      // copy. The copy of the first TSV stays and is reused.
      const fs::path locked2 = dir / "locked_tsv2";
      fs::create_directories(locked2);
      fs::copy_file(locked / "library.tsv", locked2 / "library.tsv");
      fs::last_write_time(locked2 / "library.tsv", fs::last_write_time(locked / "library.tsv"));
      fs::permissions(locked2, fs::perms::owner_read | fs::perms::owner_exec);
      log.clear();
      const std::string fallback2 = tsvParquetLibrary((locked2 / "library.tsv").string(), out.string(), record);
      require(fallback2 != fallback && fs::path(fallback2).parent_path() == out && log.size() == 2 &&
                log[1].find("wrote Parquet copy") != std::string::npos,
              "fallback copy of another TSV reused");
      log.clear();
      require(tsvParquetLibrary((locked / "library.tsv").string(), out.string(), record) == fallback && log.size() == 1 &&
                log[0].find("reading " + fallback) != std::string::npos,
              "fallback copy replaced by the copy of another TSV");
      // The same TSV through a symlinked directory: the same fallback copy (the hash takes the resolved path).
      std::error_code link_error;
      fs::create_directory_symlink(locked, dir / "alias", link_error);
      if (!link_error)
      {
        log.clear();
        require(tsvParquetLibrary((dir / "alias" / "library.tsv").string(), out.string(), record) == fallback &&
                  log.size() == 1 && log[0].find("reading " + fallback) != std::string::npos,
                "fallback copy not reused through a symlink");
      }
      // A TSV name of 240 bytes: the fallback name stays short, so the fallback copy is written.
      const std::string long_name = std::string(236, 'n') + ".tsv";
      fs::permissions(locked2, fs::perms::owner_all);
      fs::copy_file(locked2 / "library.tsv", locked2 / long_name);
      fs::permissions(locked2, fs::perms::owner_read | fs::perms::owner_exec);
      log.clear();
      const std::string long_copy = tsvParquetLibrary((locked2 / long_name).string(), out.string(), record);
      require(fs::path(long_copy).parent_path() == out && fs::exists(long_copy), "no fallback copy for a long TSV name");
      fs::permissions(locked2, fs::perms::owner_all);
    }
    fs::permissions(locked, fs::perms::owner_all);
    // rebuild (the caller could not read the copy): a current copy is written again.
    log.clear();
    require(tsvParquetLibrary(tsv.string(), out.string(), record) == copy && log.size() == 1 && log[0].find("reading " + copy) != std::string::npos,
            "TSV copy not current before the rebuild");
    log.clear();
    require(tsvParquetLibrary(tsv.string(), out.string(), record, true) == copy && log.size() == 1 &&
              log[0].find("wrote Parquet copy") != std::string::npos,
            "current TSV copy not rebuilt");
    requireEqual(smaller, readParquetLibrary(copy), "rebuilt TSV copy");
  }

  // The boundary of -library:decoys predict: targets only (canonical IDs), the same from a PQP and from its TSV, and a
  // round trip through writePQPAssays.
  {
    // The fixture has no decoys: mark the transitions of the first precursor as decoy. The second precursor gets an IPF
    // decoy identifying row (non-detecting) as its first row: it stays a target without that row.
    const fs::path with_decoys = dir / "with_decoys.pqp";
    const fs::path with_decoys_tsv = dir / "with_decoys.tsv";
    std::string ipf_target;
    {
      OpenSwath::LightTargetedExperiment exp;
      TransitionPQPFile().convertPQPToTargetedExperiment(argv[3], exp, true);
      for (auto& t : exp.transitions)
      {
        if (t.peptide_ref == exp.compounds.front().id) t.setDecoy(true);
      }
      ipf_target = exp.compounds[1].id;
      auto ipf = *std::find_if(exp.transitions.begin(), exp.transitions.end(), [&](const auto& t) { return t.peptide_ref == ipf_target; });
      ipf.transition_name = "ipf_decoy_row";
      ipf.product_mz += 1.0;
      ipf.setDecoy(true);
      ipf.setDetectingTransition(false);
      ipf.setIdentifyingTransition(true);
      exp.transitions.insert(exp.transitions.begin(), ipf);
      TransitionTSVFile().convertLightTargetedExperimentToTSV(with_decoys_tsv.string().c_str(), exp);
      // The PQP that TargetedFileConverter writes from the TSV.
      OpenSwath::LightTargetedExperiment from_tsv;
      TransitionTSVFile().convertTSVToTargetedExperiment(with_decoys_tsv.string().c_str(), FileTypes::TSV, from_tsv);
      const auto source_ids = OpenSwathLibraryIDNormalizer::normalizeSourceIDs(from_tsv);
      TransitionPQPFile().convertLightTargetedExperimentToPQP(with_decoys.string().c_str(), from_tsv, &source_ids);
    }
    const auto targets = readLibraryTargets(with_decoys.string(), (dir / "targets_scratch.pqp").string());
    OpenSwath::LightTargetedExperiment oracle;
    TransitionPQPFile().convertPQPToTargetedExperiment(with_decoys.string().c_str(), oracle);
    require(targets.decoys_dropped == 1 && targets.target_precursors + 1 == oracle.compounds.size() &&
              targets.assays.compounds.size() == targets.target_precursors,
            "PQP targets");
    require(std::none_of(targets.assays.transitions.begin(), targets.assays.transitions.end(), [](const auto& t) { return t.decoy; }),
            "PQP targets hold decoys");
    const auto oracle_target_transitions = static_cast<std::size_t>(std::count_if(oracle.transitions.begin(), oracle.transitions.end(), [&](const auto& t) {
      return !t.getDecoy() && t.peptide_ref != oracle.compounds.front().id;
    }));
    require(targets.assays.transitions.size() == oracle_target_transitions, "PQP target transitions");
    // The TSV gives the same targets with the same IDs.
    const auto from_text = readLibraryTargets(with_decoys_tsv.string(), (dir / "targets_scratch_tsv.pqp").string());
    require(from_text.decoys_dropped == targets.decoys_dropped && from_text.target_precursors == targets.target_precursors &&
              from_text.assays.compounds.size() == targets.assays.compounds.size() &&
              from_text.assays.transitions.size() == targets.assays.transitions.size() &&
              from_text.assays.proteins.size() == targets.assays.proteins.size(),
            "TSV targets");
    for (std::size_t i = 0; i < targets.assays.compounds.size(); ++i)
    {
      const auto& a = targets.assays.compounds[i];
      const auto& b = from_text.assays.compounds[i];
      require(a.id == b.id && a.sequence == b.sequence && a.charge == b.charge && a.protein_refs == b.protein_refs, "TSV target compound " + std::to_string(i));
    }
    for (std::size_t i = 0; i < targets.assays.transitions.size(); ++i)
    {
      const auto& a = targets.assays.transitions[i];
      const auto& b = from_text.assays.transitions[i];
      require(a.transition_name == b.transition_name && a.peptide_ref == b.peptide_ref && same(a.product_mz, b.product_mz) &&
                same(a.library_intensity, b.library_intensity) && a.detecting == b.detecting,
              "TSV target transition " + std::to_string(i));
    }
    const std::size_t transitions = targets.assays.transitions.size();
    const std::size_t compounds = targets.assays.compounds.size();
    auto assays = targets.assays;
    writePQPAssays(std::move(assays), (dir / "targets_written.pqp").string());
    const auto again = readLibraryTargets((dir / "targets_written.pqp").string(), (dir / "targets_scratch2.pqp").string());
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
