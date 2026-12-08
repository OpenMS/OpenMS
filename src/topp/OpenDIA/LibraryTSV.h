// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------
// OpenSWATH TSV libraries at the command-line format edge: the OpenDIA core (include/, source/) uses no OpenSWATH code.
#pragma once

#include <library/Library.h>

#include <OpenMS/ANALYSIS/OPENSWATH/OpenSwathLibraryIDNormalizer.h>
#include <OpenMS/ANALYSIS/OPENSWATH/TransitionTSVFile.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <algorithm>
#include <array>
#include <exception>
#include <functional>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace OpenMS::OpenDIA
{
  /**
    @brief Read an OpenSWATH TSV library into the Library that readLibrary returns for the PQP which TargetedFileConverter
    writes from the same TSV: canonical decimal IDs (source precursor IDs as TRAML IDs), detecting fragments only, the
    decoy flag of the first transition of a precursor, the PQP reader's fragment order. Up to @p stable_order_limit
    fragments that is its ORDER BY. Above it, readLibrary has no ORDER BY and SQLite returns a TargetedFileConverter PQP
    in TRANSITION.ID order (the canonical transition ID), so that order is used.
    @param[in] tsv The OpenSWATH TSV library.
    @param[in] stable_order_limit The PQP reader's ORDER BY limit (a parameter for tests only).
  */
  inline Library readTSVLibrary(const std::string& tsv, std::size_t stable_order_limit = PQP_STABLE_ORDER_LIMIT)
  {
    OpenSwath::LightTargetedExperiment exp;
    TransitionTSVFile().convertTSVToTargetedExperiment(tsv.c_str(), FileTypes::TSV, exp);
    const auto source = OpenSwathLibraryIDNormalizer::normalizeSourceIDs(exp);
    std::unordered_map<std::string, const OpenSwath::LightCompound*> compound_of;
    for (const auto& c : exp.compounds) compound_of.emplace(c.id, &c);
    std::unordered_map<std::string, bool> decoy_of;
    for (const auto& t : exp.transitions) decoy_of.emplace(t.peptide_ref, t.getDecoy());
    Library lib;
    for (const auto& t : exp.transitions)
    {
      if (!t.isDetectingTransition()) continue;
      LibraryTransition out;
      out.transition_name = t.transition_name;
      out.peptide_ref = t.peptide_ref;
      out.library_intensity = t.library_intensity;
      out.product_mz = t.product_mz;
      out.precursor_mz = t.precursor_mz;
      out.precursor_im = compound_of.at(t.peptide_ref)->drift_time;
      out.fragment_charge = t.fragment_charge;
      out.fragment_nr = t.fragment_nr;
      out.fragment_type = normaliseFragmentType(t.getFragmentType());
      out.decoy = decoy_of.at(t.peptide_ref);
      lib.transitions.push_back(std::move(out));
    }
    // The PQP reader's order: up to the limit its ORDER BY (precursor m/z, product m/z, library RT, transition ID,
    // precursor ID, integers in the PQP), above it TRANSITION.ID.
    const bool stable = lib.transitions.size() <= stable_order_limit;
    using Key = std::tuple<double, double, double, long long, long long>;
    std::vector<std::pair<Key, std::size_t>> order;
    order.reserve(lib.transitions.size());
    for (std::size_t i = 0; i < lib.transitions.size(); ++i)
    {
      const auto& t = lib.transitions[i];
      const long long id = std::stoll(t.transition_name);
      order.emplace_back(stable ? Key{t.precursor_mz, t.product_mz, compound_of.at(t.peptide_ref)->rt, id, std::stoll(t.peptide_ref)} : Key{0.0, 0.0, 0.0, id, 0}, i);
    }
    std::sort(order.begin(), order.end());
    std::vector<LibraryTransition> sorted;
    sorted.reserve(order.size());
    for (const auto& entry : order) sorted.push_back(std::move(lib.transitions[entry.second]));
    lib.transitions = std::move(sorted);
    // Compounds in the order of their first fragment, TRAML IDs in PRECURSOR (canonical ID) order, as the PQP reader gives them.
    std::unordered_set<std::string> seen;
    for (const auto& t : lib.transitions)
    {
      if (!seen.insert(t.peptide_ref).second) continue;
      const auto& c = *compound_of.at(t.peptide_ref);
      LibraryCompound out;
      out.id = c.id;
      out.rt = c.rt;
      out.drift_time = c.drift_time;
      out.charge = c.charge;
      out.sequence = c.sequence;
      out.protein_refs = c.protein_refs;
      lib.compounds.push_back(std::move(out));
    }
    for (const auto& c : exp.compounds) lib.traml_ids.emplace_back(c.id, source.precursor_canonical_to_source.at(c.id));
    return lib;
  }

  /// Reader version stored with the Parquet copies of TSV libraries. Change it when readTSVLibrary returns something else.
  inline constexpr const char* TSV_READER_VERSION = "tsv-1";

  /**
    @brief The OpenDIA Parquet library for the OpenSWATH TSV @p tsv, with the copy contract of the PQP (readAnyLibrary).

    The copy is \<tsv\>.opendia.parquet next to the TSV, or \<fallback_dir\>/\<file name\>.opendia.parquet if that
    directory is not writable. A copy is used only while it is current (isCurrentParquetCopy: the size and modification
    time of the TSV, TSV_READER_VERSION, a readable footer). Otherwise the TSV is read and the copy is written again
    (atomically, as writeParquetLibrary). @p log receives one line per decision.
    @param[in] tsv The OpenSWATH TSV library.
    @param[in] fallback_dir A writable directory (the output directory).
    @param[in] log Log callback.
    @return The path of the current Parquet copy.
    @throws Exception::FileNotWritable If no copy can be written.
  */
  inline std::string tsvParquetLibrary(const std::string& tsv, const std::string& fallback_dir, const std::function<void(const std::string&)>& log = {})
  {
    const auto say = [&](const std::string& line) { if (log) log(line); };
    const std::array<std::string, 2> copies{tsv + ".opendia.parquet",
                                            from_path(to_path(fallback_dir) / to_path(from_path(to_path(tsv).filename()) + ".opendia.parquet"))};
    const LibrarySourceKey key = librarySourceKey(tsv);
    for (const auto& copy : copies)
    {
      if (!isCurrentParquetCopy(copy, key, TSV_READER_VERSION)) continue;
      say("Library: reading " + copy + " (Parquet copy of " + tsv + ")");
      return copy;
    }
    const Library lib = readTSVLibrary(tsv);
    for (const auto& copy : copies)
    {
      try
      {
        writeParquetCopy(lib, copy, tsv, key, TSV_READER_VERSION);
        say("Library: wrote Parquet copy " + copy + " of " + tsv + "; later runs read it while the TSV keeps its size and modification time");
        return copy;
      }
      catch (const std::exception& e)
      {
        say("Library: no Parquet copy written to " + copy + " (" + e.what() + ")");
      }
    }
    throw Exception::FileNotWritable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, copies.back());
  }
} // namespace OpenMS::OpenDIA
