// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <library/openswath/OpenSwathFormats.h>
#include <scoring/Scorer.h>

#include <OpenMS/ANALYSIS/OPENSWATH/OpenSwathLibraryIDNormalizer.h>
#include <OpenMS/ANALYSIS/OPENSWATH/TransitionPQPFile.h>
#include <OpenMS/ANALYSIS/OPENSWATH/TransitionTSVFile.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/FORMAT/FileTypes.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <filesystem>
#include <optional>
#include <set>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace OpenMS::OpenDIA
{
  namespace
  {
    // The PQP reader/writer records and the OpenDIA assay records have the same fields.
    template <typename To, typename From>
    void moveCompoundMetadata(To& to, From& from)
    {
      to.id = std::move(from.id);
      to.sequence = std::move(from.sequence);
      to.charge = from.charge;
      to.rt = from.rt;
      to.rt_start = from.rt_start;
      to.rt_end = from.rt_end;
      to.drift_time = from.drift_time;
      to.protein_refs = std::move(from.protein_refs);
      to.peptide_group_label = std::move(from.peptide_group_label);
      to.gene_name = std::move(from.gene_name);
      to.sum_formula = std::move(from.sum_formula);
      to.compound_name = std::move(from.compound_name);
      to.label_type = std::move(from.label_type);
      to.smiles = std::move(from.smiles);
      to.adducts = std::move(from.adducts);
      to.modifications.reserve(from.modifications.size());
      for (const auto& mod : from.modifications) to.modifications.push_back({mod.location, mod.unimod_id});
    }

    template <typename To, typename From>
    void moveTransitionMetadata(To& to, From& from)
    {
      to.transition_name = std::move(from.transition_name);
      to.peptide_ref = std::move(from.peptide_ref);
      to.library_intensity = from.library_intensity;
      to.product_mz = from.product_mz;
      to.precursor_mz = from.precursor_mz;
      to.precursor_im = from.precursor_im;
      to.fragment_charge = from.fragment_charge;
      to.fragment_nr = from.fragment_nr;
      to.peptidoforms = std::move(from.peptidoforms);
    }

    Preparation::Assays fromPQP(OpenSwath::LightTargetedExperiment&& source)
    {
      Preparation::Assays result;
      result.compounds.reserve(source.compounds.size());
      result.transitions.reserve(source.transitions.size());
      result.proteins.reserve(source.proteins.size());
      for (auto& c : source.compounds)
      {
        Preparation::Compound compound;
        moveCompoundMetadata(compound, c);
        result.compounds.push_back(std::move(compound));
      }
      for (auto& t : source.transitions)
      {
        Preparation::Transition transition;
        moveTransitionMetadata(transition, t);
        transition.fragment_type = t.getFragmentType();
        transition.decoy = t.getDecoy();
        transition.detecting = t.isDetectingTransition();
        transition.quantifying = t.isQuantifyingTransition();
        transition.identifying = t.isIdentifyingTransition();
        result.transitions.push_back(std::move(transition));
      }
      for (auto& p : source.proteins)
        result.proteins.push_back({std::move(p.id), std::move(p.sequence), std::move(p.uniprot_id)});
      return result;
    }

    OpenSwath::LightTargetedExperiment toPQP(Preparation::Assays&& source)
    {
      OpenSwath::LightTargetedExperiment result;
      result.compounds.reserve(source.compounds.size());
      result.transitions.reserve(source.transitions.size());
      result.proteins.reserve(source.proteins.size());
      for (auto& c : source.compounds)
      {
        OpenSwath::LightCompound compound;
        moveCompoundMetadata(compound, c);
        result.compounds.push_back(std::move(compound));
      }
      for (auto& t : source.transitions)
      {
        OpenSwath::LightTransition transition;
        moveTransitionMetadata(transition, t);
        transition.setFragmentType(t.fragment_type);
        transition.setDecoy(t.decoy);
        transition.setDetectingTransition(t.detecting);
        transition.setQuantifyingTransition(t.quantifying);
        transition.setIdentifyingTransition(t.identifying);
        result.transitions.push_back(std::move(transition));
      }
      for (auto& p : source.proteins)
      {
        OpenSwath::LightProtein protein;
        protein.id = std::move(p.id);
        protein.sequence = std::move(p.sequence);
        protein.uniprot_id = std::move(p.uniprot_id);
        result.proteins.push_back(std::move(protein));
      }
      return result;
    }

    /// A double as a sort key in SQLite's ascending order: NULL (NaN) first, then the numbers. A strict weak order also
    /// with NaN.
    std::pair<bool, double> sqliteKey(double value)
    {
      return std::isnan(value) ? std::pair<bool, double>{false, 0.0} : std::pair<bool, double>{true, value};
    }

    /// A double as the PQP reader returns it: SQLite stores NaN as NULL, and the reader keeps its default for NULL.
    double pqpValue(double value, double null_value) { return std::isnan(value) ? null_value : value; }
  } // namespace

  Library readTSVLibrary(const std::string& tsv, std::size_t stable_order_limit, std::size_t* gene_precursors)
  {
    OpenSwath::LightTargetedExperiment exp;
    TransitionTSVFile().convertTSVToTargetedExperiment(tsv.c_str(), FileTypes::TSV, exp);
    const auto source = OpenSwathLibraryIDNormalizer::normalizeSourceIDs(exp);
    if (gene_precursors != nullptr)
    {
      *gene_precursors = static_cast<std::size_t>(std::count_if(exp.compounds.begin(), exp.compounds.end(), [](const auto& c) {
        return !c.gene_name.empty() && c.gene_name != "NA";
      }));
    }
    std::unordered_map<std::string, const OpenSwath::LightCompound*> compound_of;
    for (const auto& c : exp.compounds) compound_of.emplace(c.id, &c);
    // As the PQP writer: per precursor the precursor m/z of its first transition and the decoy flag of its first
    // detecting transition (IPF libraries hold non-detecting decoy transitions on target precursors).
    std::unordered_map<std::string, double> precursor_mz_of;
    std::unordered_map<std::string, bool> decoy_of;
    for (const auto& t : exp.transitions)
    {
      precursor_mz_of.emplace(t.peptide_ref, t.precursor_mz);
      if (t.isDetectingTransition()) decoy_of.emplace(t.peptide_ref, t.getDecoy());
    }
    // As the PQP writer and reader: the proteins of a peptide (modified sequence) are those of all its precursors that
    // the library lists, sorted and unique. A peptide without proteins has no rows (the reader's protein INNER JOIN).
    std::unordered_set<std::string> listed;
    for (const auto& p : exp.proteins) listed.insert(p.id);
    std::unordered_map<std::string, std::vector<std::string>> proteins_of;
    for (const auto& c : exp.compounds)
    {
      if (!c.isPeptide()) continue;
      auto& proteins = proteins_of[c.sequence];
      for (const auto& p : c.protein_refs)
      {
        if (listed.contains(p)) proteins.push_back(p);
      }
    }
    for (auto& [sequence, proteins] : proteins_of)
    {
      std::sort(proteins.begin(), proteins.end());
      proteins.erase(std::unique(proteins.begin(), proteins.end()), proteins.end());
    }
    const auto included = [&](const OpenSwath::LightCompound& c) { return !c.isPeptide() || !proteins_of.at(c.sequence).empty(); };
    Library lib;
    for (const auto& t : exp.transitions)
    {
      if (!t.isDetectingTransition() || !included(*compound_of.at(t.peptide_ref))) continue;
      LibraryTransition out;
      out.transition_name = t.transition_name;
      out.peptide_ref = t.peptide_ref;
      out.library_intensity = pqpValue(t.library_intensity, 0.0);
      out.product_mz = t.product_mz;
      out.precursor_mz = precursor_mz_of.at(t.peptide_ref);
      out.precursor_im = pqpValue(compound_of.at(t.peptide_ref)->drift_time, -1.0);
      out.fragment_charge = t.fragment_charge;
      out.fragment_nr = t.fragment_nr;
      // The PQP writer stores the first character of the type ("b-H2O" becomes "b").
      const std::string type = t.getFragmentType();
      out.fragment_type = normaliseFragmentType(type.substr(0, 1));
      out.decoy = decoy_of.at(t.peptide_ref);
      lib.transitions.push_back(std::move(out));
    }
    // The PQP reader's order. Up to the limit its ORDER BY: precursor m/z, product m/z, library RT (NULL first),
    // transition ID, precursor ID (integers in the PQP). Above it the reader has no ORDER BY. On a TargetedFileConverter
    // PQP (it always writes GENE rows) SQLite then returns the peptide rows by PEPTIDE.ID (the rank of the modified
    // sequence), precursor ID and transition ID, and the rows of non-peptide compounds after them (UNION ALL) in
    // TRANSITION_PRECURSOR_MAPPING order, which is the transition ID order.
    // The PQP reader counts every detecting transition of the PQP, also those of peptides without proteins.
    const auto detecting = static_cast<std::size_t>(
      std::count_if(exp.transitions.begin(), exp.transitions.end(), [](const auto& t) { return t.isDetectingTransition(); }));
    const bool stable = detecting <= stable_order_limit;
    using Key = std::tuple<std::pair<bool, double>, std::pair<bool, double>, std::pair<bool, double>, long long, long long>;
    using Grouped = std::tuple<bool, std::string_view, long long, long long>;
    std::vector<std::pair<Key, std::size_t>> order;
    std::vector<std::pair<Grouped, std::size_t>> grouped;
    if (stable)
      order.reserve(lib.transitions.size());
    else
      grouped.reserve(lib.transitions.size());
    for (std::size_t i = 0; i < lib.transitions.size(); ++i)
    {
      const auto& t = lib.transitions[i];
      const auto& c = *compound_of.at(t.peptide_ref);
      const long long id = std::stoll(t.transition_name);
      if (stable)
        order.emplace_back(Key{sqliteKey(t.precursor_mz), sqliteKey(t.product_mz), sqliteKey(c.rt), id, std::stoll(t.peptide_ref)}, i);
      else
      {
        const bool peptide = c.isPeptide();
        grouped.emplace_back(Grouped{!peptide, peptide ? std::string_view(c.sequence) : std::string_view(), peptide ? std::stoll(t.peptide_ref) : 0, id}, i);
      }
    }
    std::vector<LibraryTransition> sorted;
    sorted.reserve(lib.transitions.size());
    if (stable)
    {
      std::sort(order.begin(), order.end());
      for (const auto& entry : order) sorted.push_back(std::move(lib.transitions[entry.second]));
    }
    else
    {
      std::sort(grouped.begin(), grouped.end());
      for (const auto& entry : grouped) sorted.push_back(std::move(lib.transitions[entry.second]));
    }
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
      out.drift_time = pqpValue(c.drift_time, -1.0);
      out.charge = c.charge;
      out.sequence = c.sequence;
      if (c.isPeptide()) out.protein_refs = proteins_of.at(c.sequence);
      lib.compounds.push_back(std::move(out));
    }
    for (const auto& c : exp.compounds) lib.traml_ids.emplace_back(c.id, source.precursor_canonical_to_source.at(c.id));
    return lib;
  }

  std::string tsvParquetLibrary(const std::string& tsv, const std::string& fallback_dir, const std::function<void(const std::string&)>& log, bool rebuild)
  {
    const auto say = [&](const std::string& line) { if (log) log(line); };
    // The fallback copy is named by a hash of the resolved TSV path only: TSVs with the same file name never share it,
    // and the name stays short for any TSV name (the temporary name of the write adds a suffix).
    std::error_code resolve_error;
    std::filesystem::path resolved = std::filesystem::weakly_canonical(std::filesystem::absolute(to_path(tsv)), resolve_error);
    if (resolve_error) resolved = std::filesystem::absolute(to_path(tsv)).lexically_normal();
    const std::array<std::string, 2> copies{
      tsv + ".opendia.parquet",
      from_path(to_path(fallback_dir) / to_path("tsv." + std::to_string(CrossFitScorer::fnv1a(from_path(resolved))) + ".opendia.parquet"))};
    const LibrarySourceKey key = librarySourceKey(tsv);
    for (const auto& copy : copies)
    {
      if (rebuild || !isCurrentParquetCopy(copy, key, TSV_READER_VERSION)) continue;
      say("Library: reading " + copy + " (Parquet copy of " + tsv + ")");
      return copy;
    }
    std::size_t gene_precursors = 0;
    const Library lib = readTSVLibrary(tsv, PQP_STABLE_ORDER_LIMIT, &gene_precursors);
    if (gene_precursors > 0)
    {
      OPENMS_LOG_WARN << "Library: " << tsv << " has gene names (" << gene_precursors
                      << " precursors). OpenDIA reads gene names from a PQP only: the reports have no genes. Convert the TSV with "
                         "TargetedFileConverter for gene-level output.\n";
    }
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

  LibraryTargets readLibraryTargets(const std::string& library, const std::string& scratch_pqp)
  {
    LibraryTargets result;
    OpenSwath::LightTargetedExperiment targets;
    const bool tsv = FileHandler::getTypeByFileName(library) == FileTypes::TSV;
    // A TSV gets the canonical IDs that TargetedFileConverter gives it (the source precursor IDs become TRAML IDs).
    std::optional<OpenSwathLibraryIDNormalizer::SourceIDMapping> source_ids;
    {
      OpenSwath::LightTargetedExperiment all;
      if (tsv)
      {
        TransitionTSVFile().convertTSVToTargetedExperiment(library.c_str(), FileTypes::TSV, all);
        source_ids = OpenSwathLibraryIDNormalizer::normalizeSourceIDs(all);
      }
      else
      {
        TransitionPQPFile().convertPQPToTargetedExperiment(library.c_str(), all);
      }
      // A decoy precursor has a decoy detecting transition (IPF libraries hold non-detecting decoy transitions on target
      // precursors). Only target transitions are kept.
      std::set<std::string> decoy_ids;
      for (const auto& t : all.transitions)
      {
        if (t.getDecoy() && t.isDetectingTransition()) decoy_ids.insert(t.peptide_ref);
      }
      for (auto& c : all.compounds)
      {
        if (!decoy_ids.contains(c.id)) targets.compounds.push_back(std::move(c));
      }
      for (auto& t : all.transitions)
      {
        if (!t.getDecoy() && !decoy_ids.contains(t.peptide_ref)) targets.transitions.push_back(std::move(t));
      }
      std::set<std::string> used;
      for (const auto& c : targets.compounds) used.insert(c.protein_refs.begin(), c.protein_refs.end());
      for (auto& p : all.proteins)
      {
        if (used.contains(p.id)) targets.proteins.push_back(std::move(p));
      }
      result.decoys_dropped = decoy_ids.size();
      result.target_precursors = targets.compounds.size();
    }
    TransitionPQPFile().convertLightTargetedExperimentToPQP(scratch_pqp.c_str(), targets, source_ids ? &*source_ids : nullptr);
    targets = OpenSwath::LightTargetedExperiment();
    // Preserve the canonical-ID and numeric round trip of the previous preparation path.
    TransitionPQPFile().convertPQPToTargetedExperiment(scratch_pqp.c_str(), targets);
    result.assays = fromPQP(std::move(targets));
    return result;
  }

  void writePQPAssays(Preparation::Assays&& assays, const std::string& pqp)
  {
    auto experiment = toPQP(std::move(assays));
    TransitionPQPFile().convertLightTargetedExperimentToPQP(pqp.c_str(), experiment);
  }
} // namespace OpenMS::OpenDIA
